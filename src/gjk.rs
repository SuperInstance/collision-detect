//! Gilbert–Johnson–Keerthi (GJK) algorithm for convex shape distance/collision.

/// Support function trait for convex shapes.
pub trait SupportFunction {
    fn support(&self, direction: [f64; 3]) -> [f64; 3];
}

/// A simplex in up to 4 vertices for GJK evolution.
#[derive(Debug, Clone)]
pub struct Simplex {
    pub vertices: Vec<[f64; 3]>,
}

impl Default for Simplex {
    fn default() -> Self {
        Self::new()
    }
}

impl Simplex {
    pub fn new() -> Self {
        Self {
            vertices: Vec::with_capacity(4),
        }
    }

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
    pub colliding: bool,
    pub simplex: Simplex,
    pub distance: f64,
}

fn dot3(a: [f64; 3], b: [f64; 3]) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

fn sub3(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
}

fn cross3(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}

fn negate3(v: [f64; 3]) -> [f64; 3] {
    [-v[0], -v[1], -v[2]]
}

fn support_minkowski<A: SupportFunction, B: SupportFunction>(
    a: &A,
    b: &B,
    d: [f64; 3],
) -> [f64; 3] {
    let sa = a.support(d);
    let sb = b.support(negate3(d));
    sub3(sa, sb)
}

/// Run GJK between two convex shapes.
pub fn gjk<A: SupportFunction, B: SupportFunction>(
    shape_a: &A,
    shape_b: &B,
    max_iterations: usize,
) -> GjkResult {
    let mut simplex = Simplex::new();

    // Initial direction
    let mut d = [1.0, 0.0, 0.0];
    let mut point = support_minkowski(shape_a, shape_b, d);
    simplex.push(point);

    d = negate3(point);

    for _ in 0..max_iterations {
        point = support_minkowski(shape_a, shape_b, d);

        // If the support point doesn't pass the origin, no collision
        if dot3(point, d) < 0.0 {
            return GjkResult {
                colliding: false,
                simplex,
                distance: dot3(point, d),
            };
        }

        simplex.push(point);

        if evolve_simplex(&mut simplex, &mut d) {
            return GjkResult {
                colliding: true,
                simplex,
                distance: 0.0,
            };
        }
    }

    GjkResult {
        colliding: false,
        simplex,
        distance: 0.0,
    }
}

/// Evolve the simplex. Returns true if origin is enclosed.
fn evolve_simplex(simplex: &mut Simplex, direction: &mut [f64; 3]) -> bool {
    let v = &mut simplex.vertices;

    match v.len() {
        2 => {
            // Line segment: B -> A (A is newest)
            let a = v[1];
            let b = v[0];
            let ab = sub3(b, a);
            let ao = negate3(a);

            if dot3(ab, ao) > 0.0 {
                // Origin is in the direction of AB from A
                *direction = cross3(cross3(ab, ao), ab);
            } else {
                // Origin is past A, just use A direction
                v.remove(0);
                *direction = ao;
            }
            false
        }
        3 => {
            // Triangle: C, B, A (A is newest)
            let a = v[2];
            let b = v[1];
            let c = v[0];
            let ab = sub3(b, a);
            let ac = sub3(c, a);
            let ao = negate3(a);
            let abc = cross3(ab, ac);

            if dot3(cross3(abc, ac), ao) > 0.0 {
                // Origin is near AC edge
                if dot3(ac, ao) > 0.0 {
                    // Keep A and C
                    v.remove(1); // remove B
                    *direction = cross3(cross3(ac, ao), ac);
                    return false;
                }
                // Reduce to line AB
                v.remove(0); // remove C
                evolve_simplex(simplex, direction)
            } else {
                // Origin is on the other side
                if dot3(cross3(ab, abc), ao) > 0.0 {
                    // Near AB edge
                    v.remove(0); // remove C
                    evolve_simplex(simplex, direction)
                } else {
                    // Origin is inside triangle (or behind)
                    if dot3(abc, ao) > 0.0 {
                        *direction = abc;
                    } else {
                        // Winding is wrong, swap B and C
                        v.swap(0, 1);
                        *direction = negate3(abc);
                    }
                    false
                }
            }
        }
        4 => {
            // Tetrahedron: D, C, B, A (A is newest)
            let a = v[3];
            let b = v[2];
            let c = v[1];
            let d = v[0];

            let ab = sub3(b, a);
            let ac = sub3(c, a);
            let ad = sub3(d, a);
            let ao = negate3(a);

            let abc = cross3(ab, ac);
            let acd = cross3(ac, ad);
            let adb = cross3(ad, ab);

            let abc_dot = dot3(abc, ao);
            let acd_dot = dot3(acd, ao);
            let adb_dot = dot3(adb, ao);

            // If origin is inside all faces, collision
            if abc_dot >= 0.0 && acd_dot >= 0.0 && adb_dot >= 0.0 {
                return true;
            }

            // Find which face the origin is outside of and reduce
            if abc_dot < 0.0 {
                v.remove(0); // remove D
                if dot3(cross3(ab, ac), ao) >= 0.0 {
                    // Keep ABC face
                } else {
                    // Need to reduce further
                }
            } else if acd_dot < 0.0 {
                v.remove(2); // remove B
            } else {
                // adb_dot < 0
                v.remove(1); // remove C
            }

            *direction = ao;
            false
        }
        _ => false,
    }
}

/// Simple sphere support function for testing.
pub struct Sphere {
    pub center: [f64; 3],
    pub radius: f64,
}

impl SupportFunction for Sphere {
    fn support(&self, direction: [f64; 3]) -> [f64; 3] {
        let len = (direction[0] * direction[0]
            + direction[1] * direction[1]
            + direction[2] * direction[2])
            .sqrt();
        if len < 1e-12 {
            return self.center;
        }
        [
            self.center[0] + self.radius * direction[0] / len,
            self.center[1] + self.radius * direction[1] / len,
            self.center[2] + self.radius * direction[2] / len,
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
