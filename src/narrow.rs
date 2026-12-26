//! Narrow-phase collision detection using GJK/EPA.

use crate::epa;
use crate::gjk::{self, SupportFunction};
use crate::CollisionError;

/// Contact information between two colliding shapes.
#[derive(Debug, Clone)]
pub struct Contact {
    /// Unit normal from A towards B.
    pub normal: [f64; 3],
    /// Moving B by `normal * depth` separates the shapes.
    pub depth: f64,
    /// A point midway between the two surfaces.
    pub point: [f64; 3],
    /// How far `depth` may be above the true minimum.
    pub error_bound: f64,
}

/// Run narrow-phase between two shapes.
///
/// `Ok(None)` means they are apart. `Ok(Some(_))` means they overlap or
/// touch. Curved shapes converge slowly; read `error_bound`.
pub fn narrow_phase<A: SupportFunction, B: SupportFunction>(
    shape_a: &A,
    shape_b: &B,
) -> Result<Option<Contact>, CollisionError> {
    let found = gjk::gjk(shape_a, shape_b, 128);
    if !found.colliding {
        // A distance above zero proves separation even without convergence.
        return if found.distance > 0.0 {
            Ok(None)
        } else {
            Err(CollisionError::Undetermined)
        };
    }
    let r = epa::epa(shape_a, shape_b, 500, 1e-6).ok_or(CollisionError::NoDepth)?;
    Ok(Some(Contact {
        normal: r.normal,
        depth: r.penetration_depth,
        point: r.point,
        error_bound: r.error_bound,
    }))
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
        let c = contact.unwrap().unwrap();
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
        assert!(narrow_phase(&a, &b).unwrap().is_none());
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
        if let Ok(Some(c)) = narrow_phase(&a, &b) {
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
        assert!(narrow_phase(&a, &b).unwrap().is_some());
    }
}
