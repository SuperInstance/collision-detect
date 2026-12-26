//! Gilbert–Johnson–Keerthi (GJK) algorithm for convex shape distance/collision.

/// Support function trait for convex shapes.
pub trait SupportFunction {
    fn support(&self, direction: [f64; 3]) -> [f64; 3];
}

/// The points GJK held when it stopped, at most 4 of them.
#[derive(Debug, Clone, Default)]
pub struct Simplex {
    pub vertices: Vec<[f64; 3]>,
}

impl Simplex {
    pub fn new() -> Self {
        Self {
            vertices: Vec::with_capacity(4),
        }
    }

    /// Add a point, dropping the oldest once there are more than 4.
    pub fn push(&mut self, v: [f64; 3]) {
        self.vertices.push(v);
        if self.vertices.len() > 4 {
            self.vertices.remove(0);
        }
    }
}

/// Result of a GJK query.
#[derive(Debug, Clone)]
pub struct GjkResult {
    /// The shapes overlap or touch. Meaningful when `converged` is true, or
    /// when `false` came with a positive `distance`.
    pub colliding: bool,
    pub simplex: Simplex,
    /// Distance between the shapes (0 when colliding, NaN when not known).
    pub distance: f64,
    /// False when the iteration limit was reached first, or a support point
    /// was not finite. The answer is then not to be trusted.
    pub converged: bool,
}

pub(crate) fn dot3(a: [f64; 3], b: [f64; 3]) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

pub(crate) fn sub3(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
}

pub(crate) fn cross3(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}

pub(crate) fn negate3(v: [f64; 3]) -> [f64; 3] {
    [-v[0], -v[1], -v[2]]
}

/// Solve a system of up to 3 equations. `None` if it is (near) singular.
pub(crate) fn solve(mut m: [[f64; 4]; 3], n: usize) -> Option<[f64; 3]> {
    let scale = (0..n).fold(0.0_f64, |s, i| s.max(m[i][i].abs()));
    for col in 0..n {
        let pivot = (col..n).max_by(|&a, &b| m[a][col].abs().total_cmp(&m[b][col].abs()))?;
        if m[pivot][col].abs() <= 1e-12 * scale {
            return None;
        }
        m.swap(col, pivot);
        for row in 0..n {
            if row != col {
                let f = m[row][col] / m[col][col];
                let lead = m[col];
                for (x, l) in m[row].iter_mut().zip(lead) {
                    *x -= f * l;
                }
            }
        }
    }
    let mut x = [0.0; 3];
    for i in 0..n {
        x[i] = m[i][3] / m[i][i];
    }
    Some(x)
}

/// Point of the convex hull of `p` (at most 4 points) nearest the origin, and
/// the indices of the points that span it. Every subset is tried: slower than
/// the usual Voronoi walk, but there is nothing to get backwards.
fn nearest(p: &[[f64; 3]]) -> ([f64; 3], Vec<usize>) {
    let mut best = (p[0], vec![0]);
    let mut best_d = f64::INFINITY;
    for mask in 1u32..(1 << p.len()) {
        let idx: Vec<usize> = (0..p.len()).filter(|i| mask & (1 << i) != 0).collect();
        let base = p[idx[0]];
        let n = idx.len() - 1;
        let mut edges = [[0.0; 3]; 3];
        for i in 0..n {
            edges[i] = sub3(p[idx[i + 1]], base);
        }
        let mut m = [[0.0; 4]; 3];
        for i in 0..n {
            for j in 0..n {
                m[i][j] = dot3(edges[i], edges[j]);
            }
            m[i][3] = -dot3(edges[i], base);
        }
        let Some(t) = solve(m, n) else { continue };
        let first = 1.0 - t[..n].iter().sum::<f64>();
        if first < -1e-12 || t[..n].iter().any(|&w| w < -1e-12) {
            continue;
        }
        let mut q = base;
        for i in 0..n {
            for k in 0..3 {
                q[k] += t[i] * edges[i][k];
            }
        }
        let d = dot3(q, q);
        if d < best_d {
            best_d = d;
            best = (q, idx);
        }
    }
    best
}

/// Run GJK between two convex shapes.
pub fn gjk<A: SupportFunction, B: SupportFunction>(
    shape_a: &A,
    shape_b: &B,
    max_iterations: usize,
) -> GjkResult {
    let support = |d: [f64; 3]| sub3(shape_a.support(d), shape_b.support(negate3(d)));
    let finite = |v: [f64; 3]| dot3(v, v).is_finite();
    let mut simplex = Simplex::new();
    let done = |colliding, simplex, distance, converged| GjkResult {
        colliding,
        simplex,
        distance,
        converged,
    };

    let first = support([1.0, 0.0, 0.0]);
    if !finite(first) {
        return done(false, simplex, f64::NAN, false);
    }
    simplex.push(first);
    let mut v = first;
    let mut scale = dot3(first, first).sqrt();
    // Best proven lower bound on the distance.
    let mut lower = 0.0_f64;

    for _ in 0..max_iterations {
        let len = dot3(v, v).sqrt();
        if len <= 1e-10 * scale {
            return done(true, simplex, 0.0, true);
        }
        let w = support(negate3(v));
        if !finite(w) {
            return done(false, simplex, f64::NAN, false);
        }
        scale = scale.max(dot3(w, w).sqrt());
        lower = lower.max(dot3(v, w) / len);
        if len - lower <= 1e-9 * len || simplex.vertices.contains(&w) {
            // No support point is closer: `len` is the distance.
            return done(false, simplex, len, true);
        }
        let mut points = simplex.vertices.clone();
        points.push(w);
        let (q, idx) = nearest(&points);
        simplex.vertices = idx.iter().map(|&i| points[i]).collect();
        if idx.len() == 4 {
            return done(true, simplex, 0.0, true);
        }
        v = q;
    }
    // Out of iterations. A positive lower bound still proves separation.
    let distance = if lower > 0.0 {
        dot3(v, v).sqrt()
    } else {
        f64::NAN
    };
    done(false, simplex, distance, false)
}

/// Simple sphere support function for testing.
pub struct Sphere {
    pub center: [f64; 3],
    pub radius: f64,
}

impl SupportFunction for Sphere {
    fn support(&self, direction: [f64; 3]) -> [f64; 3] {
        // Scale by the largest component first, so that very small and very
        // large directions keep their length.
        let m = direction.iter().fold(0.0_f64, |m, x| m.max(x.abs()));
        if m == 0.0 {
            return self.center;
        }
        let d = direction.map(|x| x / m);
        let len = dot3(d, d).sqrt();
        [
            self.center[0] + self.radius * d[0] / len,
            self.center[1] + self.radius * d[1] / len,
            self.center[2] + self.radius * d[2] / len,
        ]
    }
}

/// Box support function.
pub struct BoxShape {
    pub center: [f64; 3],
    pub half_extents: [f64; 3],
}

impl SupportFunction for BoxShape {
    fn support(&self, direction: [f64; 3]) -> [f64; 3] {
        [
            self.center[0] + self.half_extents[0] * direction[0].signum(),
            self.center[1] + self.half_extents[1] * direction[1].signum(),
            self.center[2] + self.half_extents[2] * direction[2].signum(),
        ]
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn overlapping_spheres() {
        let a = Sphere {
            center: [0.0, 0.0, 0.0],
            radius: 1.0,
        };
        let b = Sphere {
            center: [0.5, 0.0, 0.0],
            radius: 1.0,
        };
        let result = gjk(&a, &b, 64);
        assert!(result.colliding);
    }

    #[test]
    fn separated_spheres() {
        let a = Sphere {
            center: [0.0, 0.0, 0.0],
            radius: 1.0,
        };
        let b = Sphere {
            center: [5.0, 0.0, 0.0],
            radius: 1.0,
        };
        let result = gjk(&a, &b, 64);
        assert!(!result.colliding);
    }

    #[test]
    fn overlapping_boxes() {
        let a = BoxShape {
            center: [0.0, 0.0, 0.0],
            half_extents: [1.0, 1.0, 1.0],
        };
        let b = BoxShape {
            center: [0.5, 0.5, 0.5],
            half_extents: [1.0, 1.0, 1.0],
        };
        let result = gjk(&a, &b, 64);
        assert!(result.colliding);
    }

    #[test]
    fn separated_boxes() {
        let a = BoxShape {
            center: [0.0, 0.0, 0.0],
            half_extents: [0.5, 0.5, 0.5],
        };
        let b = BoxShape {
            center: [5.0, 5.0, 5.0],
            half_extents: [0.5, 0.5, 0.5],
        };
        let result = gjk(&a, &b, 64);
        assert!(!result.colliding);
    }

    #[test]
    fn sphere_support_direction() {
        let s = Sphere {
            center: [0.0, 0.0, 0.0],
            radius: 1.0,
        };
        let p = s.support([0.0, 1.0, 0.0]);
        assert!((p[1] - 1.0).abs() < 1e-10);
    }

    #[test]
    fn box_support_corner() {
        let b = BoxShape {
            center: [0.0, 0.0, 0.0],
            half_extents: [1.0, 2.0, 3.0],
        };
        let p = b.support([1.0, 1.0, 1.0]);
        assert_eq!(p[0], 1.0);
        assert_eq!(p[1], 2.0);
        assert_eq!(p[2], 3.0);
    }
}
