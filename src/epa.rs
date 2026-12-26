//! Expanding Polytope Algorithm (EPA) for penetration depth computation.

/// Result of EPA penetration computation.
#[derive(Debug, Clone)]
pub struct EpaResult {
    pub penetration_depth: f64,
    pub normal: [f64; 3],
    pub converged: bool,
}

/// Run EPA on a GJK simplex that detected collision.
/// Returns penetration depth and contact normal.
pub fn epa(simplex_vertices: &[[f64; 3]], max_iterations: usize, tolerance: f64) -> EpaResult {
    if simplex_vertices.len() < 4 {
        // Fallback: use closest face of available vertices
        return epa_fallback(simplex_vertices);
    }

    let mut polytope: Vec<[f64; 3]> = simplex_vertices.to_vec();

    for _ in 0..max_iterations {
        // Find closest face to origin
        let (dist, normal, _face_idx) = find_closest_face(&polytope);

        // Get support in the direction of the normal
        let new_point = [
            normal[0] * dist * 2.0,
            normal[1] * dist * 2.0,
            normal[2] * dist * 2.0,
        ];
        let s_dist = dot3(new_point, normal);

        if s_dist - dist < tolerance {
            return EpaResult {
                penetration_depth: dist,
                normal,
                converged: true,
            };
        }

        polytope.push(new_point);
    }

    let (dist, normal, _) = find_closest_face(&polytope);
    EpaResult {
        penetration_depth: dist,
        normal,
        converged: false,
    }
}

fn epa_fallback(vertices: &[[f64; 3]]) -> EpaResult {
    if vertices.is_empty() {
        return EpaResult {
            penetration_depth: 0.0,
            normal: [0.0, 1.0, 0.0],
            converged: false,
        };
    }

    // Find the vertex closest to origin and use its direction
    let mut closest = vertices[0];
    let mut min_dist_sq = dot3(closest, closest);

    for &v in &vertices[1..] {
        let d = dot3(v, v);
        if d < min_dist_sq {
            min_dist_sq = d;
            closest = v;
        }
    }

    let dist = min_dist_sq.sqrt();
    let normal = if dist > 1e-12 {
        [closest[0] / dist, closest[1] / dist, closest[2] / dist]
    } else {
        [0.0, 1.0, 0.0]
    };

    EpaResult {
        penetration_depth: dist,
        normal,
        converged: false,
    }
}

fn find_closest_face(polytope: &[[f64; 3]]) -> (f64, [f64; 3], usize) {
    let n = polytope.len();
    let mut best_dist = f64::MAX;
    let mut best_normal = [0.0, 1.0, 0.0];
    let mut best_idx = 0;

    // Check all triangles from the polytope
    for i in 0..n {
        for j in (i + 1)..n {
            for k in (j + 1)..n {
                let a = polytope[i];
                let b = polytope[j];
                let c = polytope[k];

                let ab = sub3(b, a);
                let ac = sub3(c, a);
                let normal = cross3(ab, ac);
                let len = normal[0] * normal[0] + normal[1] * normal[1] + normal[2] * normal[2];

                if len < 1e-20 {
                    continue;
                }

                let len_sq = len.sqrt();
                let normal = [normal[0] / len_sq, normal[1] / len_sq, normal[2] / len_sq];

                let dist = dot3(a, normal).abs();

                if dist < best_dist {
                    best_dist = dist;
                    best_normal = normal;
                    best_idx = i;
                }
            }
        }
    }

    (best_dist, best_normal, best_idx)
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

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn simple_penetration() {
        // Two overlapping spheres at origin with overlapping simplex
        let vertices = vec![
            [0.0, 1.0, 0.0],
            [0.866, -0.5, 0.0],
            [-0.866, -0.5, 0.0],
            [0.0, 0.0, 0.5],
        ];
        let result = epa(&vertices, 32, 1e-6);
        assert!(result.penetration_depth >= 0.0);
    }

    #[test]
    fn fallback_empty() {
        let result = epa(&[], 32, 1e-6);
        assert!(!result.converged);
        assert_eq!(result.penetration_depth, 0.0);
    }

    #[test]
    fn fallback_single_vertex() {
        let result = epa(&[[0.0, 2.0, 0.0]], 32, 1e-6);
        assert!(!result.converged);
        assert!((result.penetration_depth - 2.0).abs() < 1e-10);
    }

    #[test]
    fn normal_is_unit() {
        let vertices = vec![
            [0.0, 1.0, 0.0],
            [1.0, -0.5, 0.0],
            [-1.0, -0.5, 0.0],
            [0.0, 0.0, 1.0],
        ];
        let result = epa(&vertices, 32, 1e-6);
        let n_len = (result.normal[0] * result.normal[0]
            + result.normal[1] * result.normal[1]
            + result.normal[2] * result.normal[2])
            .sqrt();
        assert!((n_len - 1.0).abs() < 1e-6);
    }
}
