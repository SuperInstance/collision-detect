//! Expanding Polytope Algorithm (EPA) for penetration depth computation.
#![allow(clippy::needless_range_loop)] // the maths reads better with indices

use crate::gjk::{cross3, dot3, negate3, solve, sub3, SupportFunction};

/// Result of EPA penetration computation.
///
/// Moving shape B by `normal * penetration_depth` separates the shapes (they
/// are left touching). `normal` points from A towards B.
#[derive(Debug, Clone)]
pub struct EpaResult {
    pub penetration_depth: f64,
    pub normal: [f64; 3],
    /// A point midway between the two surfaces.
    pub point: [f64; 3],
    /// How far `penetration_depth` may be above the true minimum.
    pub error_bound: f64,
    /// True when `error_bound` is within the requested tolerance.
    pub converged: bool,
}

/// The largest iteration count honoured; it bounds time and memory.
const MAX_ITERATIONS: usize = 2000;

#[derive(Clone, Copy)]
struct Vertex {
    /// Point of the Minkowski difference A - B.
    w: [f64; 3],
    /// The point of A it came from.
    a: [f64; 3],
}

struct Face {
    v: [usize; 3],
    normal: [f64; 3],
    dist: f64,
}

/// Face through three vertices, its normal pointing away from `inside`.
fn face(p: &[Vertex], mut v: [usize; 3], inside: [f64; 3]) -> Option<Face> {
    let edge1 = sub3(p[v[1]].w, p[v[0]].w);
    let edge2 = sub3(p[v[2]].w, p[v[0]].w);
    let n = cross3(edge1, edge2);
    let len = dot3(n, n).sqrt();
    if len <= 1e-12 * (dot3(edge1, edge1) * dot3(edge2, edge2)).sqrt() {
        return None;
    }
    let mut normal = n.map(|x| x / len);
    if dot3(normal, sub3(p[v[0]].w, inside)) < 0.0 {
        normal = negate3(normal);
        v.swap(1, 2);
    }
    let dist = dot3(normal, p[v[0]].w);
    Some(Face { v, normal, dist })
}

/// Four support points that enclose some volume.
fn tetrahedron(support: &impl Fn([f64; 3]) -> Vertex) -> Option<Vec<Vertex>> {
    let mut all = Vec::with_capacity(26);
    for x in [-1.0, 0.0, 1.0] {
        for y in [-1.0, 0.0, 1.0] {
            for z in [-1.0, 0.0, 1.0] {
                if x != 0.0 || y != 0.0 || z != 0.0 {
                    all.push(support([x, y, z]));
                }
            }
        }
    }
    let farthest = |score: &dyn Fn([f64; 3]) -> f64| {
        all.iter()
            .copied()
            .max_by(|a, b| score(a.w).total_cmp(&score(b.w)))
    };
    let p0 = all[0];
    let p1 = farthest(&|w| dot3(sub3(w, p0.w), sub3(w, p0.w)))?;
    let e1 = sub3(p1.w, p0.w);
    let size = dot3(e1, e1).sqrt();
    let area = |w: [f64; 3]| {
        let c = cross3(e1, sub3(w, p0.w));
        dot3(c, c).sqrt()
    };
    let p2 = farthest(&area)?;
    if area(p2.w) <= 1e-9 * size * size {
        return None;
    }
    let n = cross3(e1, sub3(p2.w, p0.w));
    let volume = |w: [f64; 3]| dot3(n, sub3(w, p0.w)).abs();
    let p3 = farthest(&volume)?;
    if volume(p3.w) <= 1e-9 * size * size * size {
        return None;
    }
    Some(vec![p0, p1, p2, p3])
}

/// Contact point from the barycentric coordinates of the origin's projection.
fn contact_point(p: &[Vertex], f: &Face, depth: f64) -> [f64; 3] {
    let [i, j, k] = f.v;
    let e1 = sub3(p[j].w, p[i].w);
    let e2 = sub3(p[k].w, p[i].w);
    let q = sub3(f.normal.map(|x| x * f.dist), p[i].w);
    let m = [
        [dot3(e1, e1), dot3(e1, e2), 0.0, dot3(e1, q)],
        [dot3(e1, e2), dot3(e2, e2), 0.0, dot3(e2, q)],
        [0.0; 4],
    ];
    let t = solve(m, 2).unwrap_or([1.0 / 3.0; 3]);
    // Clamp onto the triangle.
    let (u, v) = (t[0].clamp(0.0, 1.0), t[1].clamp(0.0, 1.0));
    let total = (u + v).max(1.0);
    let (u, v) = (u / total, v / total);
    let mut point = [0.0; 3];
    for c in 0..3 {
        let on_a = (1.0 - u - v) * p[i].a[c] + u * p[j].a[c] + v * p[k].a[c];
        point[c] = on_a - 0.5 * depth * f.normal[c];
    }
    point
}

/// Penetration depth and contact normal of two overlapping convex shapes.
///
/// Returns `None` when there is no answer: the shapes do not overlap, their
/// difference has no volume (both are flat in one plane), or a support point
/// was not finite. At most 2000 iterations are run.
pub fn epa<A: SupportFunction, B: SupportFunction>(
    shape_a: &A,
    shape_b: &B,
    max_iterations: usize,
    tolerance: f64,
) -> Option<EpaResult> {
    let support = |d: [f64; 3]| {
        let a = shape_a.support(d);
        let w = sub3(a, shape_b.support(negate3(d)));
        Vertex { w, a }
    };
    let mut p = tetrahedron(&support)?;
    if p.iter().any(|v| !dot3(v.w, v.w).is_finite()) {
        return None;
    }
    let mut inside = [0.0; 3];
    for v in &p {
        for c in 0..3 {
            inside[c] += 0.25 * v.w[c];
        }
    }
    let mut faces = Vec::new();
    for v in [[0, 1, 2], [0, 1, 3], [0, 2, 3], [1, 2, 3]] {
        faces.push(face(&p, v, inside)?);
    }

    // The smallest support distance seen: a depth that surely separates.
    let mut best: Option<EpaResult> = None;
    for _ in 0..max_iterations.clamp(1, MAX_ITERATIONS) {
        let nearest = faces.iter().min_by(|a, b| a.dist.total_cmp(&b.dist))?;
        let new = support(nearest.normal);
        let reach = dot3(new.w, nearest.normal);
        if !reach.is_finite() {
            return None;
        }
        if reach < -tolerance {
            // A plane separates the origin from A - B.
            return None;
        }
        let depth = reach.max(0.0);
        if best.as_ref().is_none_or(|b| depth < b.penetration_depth) {
            best = Some(EpaResult {
                penetration_depth: depth,
                normal: nearest.normal,
                point: contact_point(&p, nearest, nearest.dist),
                error_bound: f64::INFINITY,
                converged: false,
            });
        }
        let lower = nearest.dist.max(0.0);
        let b = best.as_mut()?;
        b.error_bound = (b.penetration_depth - lower).max(0.0);
        if b.error_bound <= tolerance {
            b.converged = true;
            break;
        }
        if reach - nearest.dist <= 1e-12 * reach.abs().max(1.0) {
            break; // no further progress is possible
        }

        // Add the point: remove the faces it can see and close the hole.
        let n = p.len();
        p.push(new);
        let mut rim: Vec<(usize, usize)> = Vec::new();
        faces.retain(|f| {
            if dot3(f.normal, sub3(new.w, p[f.v[0]].w)) <= 1e-12 * f.dist.abs().max(1.0) {
                return true;
            }
            for (from, to) in [(f.v[0], f.v[1]), (f.v[1], f.v[2]), (f.v[2], f.v[0])] {
                // An edge shared by two removed faces is not on the rim.
                match rim.iter().position(|&e| e == (to, from)) {
                    Some(at) => {
                        rim.swap_remove(at);
                    }
                    None => rim.push((from, to)),
                }
            }
            false
        });
        for (from, to) in rim {
            if let Some(f) = face(&p, [from, to, n], inside) {
                faces.push(f);
            }
        }
    }
    best
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::gjk::Sphere;

    #[test]
    fn separated_shapes_have_no_depth() {
        let a = Sphere {
            center: [0.0; 3],
            radius: 1.0,
        };
        let b = Sphere {
            center: [5.0, 0.0, 0.0],
            radius: 1.0,
        };
        assert!(epa(&a, &b, 500, 1e-6).is_none());
    }

    #[test]
    fn a_tiny_budget_is_reported_as_not_converged() {
        let a = Sphere {
            center: [0.0; 3],
            radius: 1.0,
        };
        let r = epa(&a, &a, 1, 1e-9).unwrap();
        assert!(!r.converged && r.error_bound > 1e-9);
    }
}
