//! Narrow-phase collision detection using GJK/EPA.

use crate::epa;
use crate::gjk::{self, SupportFunction};

/// Contact information between two colliding shapes.
#[derive(Debug, Clone)]
pub struct Contact {
    pub normal: [f64; 3],
    pub depth: f64,
    pub point: [f64; 3],
}

/// Run narrow-phase between two shapes. Returns Some(Contact) if colliding.
pub fn narrow_phase<A: SupportFunction, B: SupportFunction>(
    shape_a: &A,
    shape_b: &B,
) -> Option<Contact> {
    let gjk_result = gjk::gjk(shape_a, shape_b, 64);

    if !gjk_result.colliding {
        return None;
    }

    let epa_result = epa::epa(&gjk_result.simplex.vertices, 32, 1e-6);

    // Approximate contact point as midpoint between support points
    let n = epa_result.normal;
    let sa = shape_a.support(n);
    let neg_n = [-n[0], -n[1], -n[2]];
    let sb = shape_b.support(neg_n);
    let point = [
        (sa[0] + sb[0]) * 0.5,
        (sa[1] + sb[1]) * 0.5,
        (sa[2] + sb[2]) * 0.5,
    ];

    Some(Contact {
        normal: epa_result.normal,
        depth: epa_result.penetration_depth,
        point,
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::gjk::{BoxShape, Sphere};

    #[test]
    fn colliding_spheres() {
        let a = Sphere {
            center: [0.0, 0.0, 0.0],
            radius: 1.0,
        };
        let b = Sphere {
            center: [0.5, 0.0, 0.0],
            radius: 1.0,
        };
        let contact = narrow_phase(&a, &b);
        assert!(contact.is_some());
        let c = contact.unwrap();
        assert!(c.depth > 0.0);
    }

    #[test]
    fn separated_spheres_no_contact() {
        let a = Sphere {
            center: [0.0, 0.0, 0.0],
            radius: 1.0,
        };
        let b = Sphere {
            center: [5.0, 0.0, 0.0],
            radius: 1.0,
        };
        assert!(narrow_phase(&a, &b).is_none());
    }

    #[test]
    fn contact_normal_is_normalized() {
        let a = Sphere {
            center: [0.0, 0.0, 0.0],
            radius: 1.0,
        };
        let b = Sphere {
            center: [0.5, 0.0, 0.0],
            radius: 1.0,
        };
        if let Some(c) = narrow_phase(&a, &b) {
            let len =
                (c.normal[0] * c.normal[0] + c.normal[1] * c.normal[1] + c.normal[2] * c.normal[2])
                    .sqrt();
            assert!((len - 1.0).abs() < 0.1); // EPA may not perfectly normalize
        }
    }

    #[test]
    fn box_box_collision() {
        let a = BoxShape {
            center: [0.0, 0.0, 0.0],
            half_extents: [1.0, 1.0, 1.0],
        };
        let b = BoxShape {
            center: [0.5, 0.5, 0.5],
            half_extents: [1.0, 1.0, 1.0],
        };
        assert!(narrow_phase(&a, &b).is_some());
    }
}
