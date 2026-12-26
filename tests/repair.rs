//! Checks against closed forms and a slow hull computation, fixed seed.
use collision_detect::epa::epa;
use collision_detect::gjk::{gjk, BoxShape, Sphere, SupportFunction};
use collision_detect::narrow::narrow_phase;
use collision_detect::{Aabb, BroadPhase, CollisionError};

struct Rng(u64);
impl Rng {
    fn f(&mut self, lo: f64, hi: f64) -> f64 {
        self.0 ^= self.0 << 13;
        self.0 ^= self.0 >> 7;
        self.0 ^= self.0 << 17;
        lo + (hi - lo) * (self.0 % 1_000_000) as f64 / 1e6
    }
    fn v(&mut self, lo: f64, hi: f64) -> [f64; 3] {
        [self.f(lo, hi), self.f(lo, hi), self.f(lo, hi)]
    }
}
fn sub(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
}
fn dot(a: [f64; 3], b: [f64; 3]) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

#[test]
fn boxes_match_interval_arithmetic() {
    let mut r = Rng(7);
    for _ in 0..3000 {
        let (h1, h2, c) = (r.v(0.1, 2.0), r.v(0.1, 2.0), r.v(-4.0, 4.0));
        let a = BoxShape {
            center: [0.0; 3],
            half_extents: h1,
        };
        let b = BoxShape {
            center: c,
            half_extents: h2,
        };
        let over: Vec<f64> = (0..3).map(|i| h1[i] + h2[i] - c[i].abs()).collect();
        let least = over.iter().copied().fold(f64::INFINITY, f64::min);
        let found = gjk(&a, &b, 128);
        assert!(found.converged);
        assert_eq!(found.colliding, least >= 0.0, "{h1:?} {h2:?} {c:?}");
        if least > 1e-6 {
            let k = narrow_phase(&a, &b).unwrap().unwrap();
            assert!((k.depth - least).abs() < 1e-6, "{least} {k:?}");
            assert!((dot(k.normal, k.normal) - 1.0).abs() < 1e-9);
            // Moving B along the normal by the depth separates the boxes.
            let moved: Vec<f64> = (0..3)
                .map(|i| h1[i] + h2[i] - (c[i] + k.normal[i] * (k.depth + 1e-5)).abs())
                .collect();
            assert!(moved.iter().any(|&o| o < 0.0));
        } else if least < 0.0 {
            let gap: f64 = over.iter().map(|o| (-o).max(0.0).powi(2)).sum();
            assert!(
                (found.distance - gap.sqrt()).abs() < 1e-6,
                "{}",
                found.distance
            );
        }
    }
}

#[test]
fn spheres_match_centre_distance() {
    let mut r = Rng(11);
    for _ in 0..300 {
        let (ra, rb) = (r.f(0.3, 2.0), r.f(0.3, 2.0));
        let c = r.v(-2.5, 2.5);
        let a = Sphere {
            center: [0.0; 3],
            radius: ra,
        };
        let b = Sphere {
            center: c,
            radius: rb,
        };
        let d = dot(c, c).sqrt();
        match narrow_phase(&a, &b).unwrap() {
            None => assert!(d > ra + rb - 1e-6),
            Some(k) => {
                let want = ra + rb - d;
                assert!(want > -1e-6);
                // The depth is never short, and no further above than it says.
                assert!(k.depth >= want - 1e-9, "{want} {k:?}");
                assert!(k.depth - want <= k.error_bound + 1e-9, "{want} {k:?}");
                assert!(k.error_bound < 0.03 * (ra + rb), "{k:?}");
            }
        }
    }
    let a = Sphere {
        center: [0.0; 3],
        radius: 1.0,
    };
    let b = Sphere {
        center: [1.5, 0.0, 0.0],
        radius: 1.0,
    };
    let k = narrow_phase(&a, &b).unwrap().unwrap();
    assert!((k.depth - 0.5).abs() < 1e-4 && k.normal[0] > 0.999, "{k:?}");
    assert!((k.point[0] - 0.75).abs() < 1e-2, "{k:?}");
}

struct Cloud(Vec<[f64; 3]>);
impl SupportFunction for Cloud {
    fn support(&self, d: [f64; 3]) -> [f64; 3] {
        *self
            .0
            .iter()
            .max_by(|a, b| dot(**a, d).total_cmp(&dot(**b, d)))
            .unwrap()
    }
}

/// Depth by trying every plane through three points of A - B.
fn slow_depth(a: &Cloud, b: &Cloud) -> Option<f64> {
    let p: Vec<[f64; 3]> =
        a.0.iter()
            .flat_map(|&x| b.0.iter().map(move |&y| sub(x, y)))
            .collect();
    let mut best = f64::INFINITY;
    for i in 0..p.len() {
        for j in i + 1..p.len() {
            for k in j + 1..p.len() {
                let (u, v) = (sub(p[j], p[i]), sub(p[k], p[i]));
                let n = [
                    u[1] * v[2] - u[2] * v[1],
                    u[2] * v[0] - u[0] * v[2],
                    u[0] * v[1] - u[1] * v[0],
                ];
                let len = dot(n, n).sqrt();
                if len < 1e-9 {
                    continue;
                }
                for s in [1.0 / len, -1.0 / len] {
                    let m = [n[0] * s, n[1] * s, n[2] * s];
                    let off = dot(m, p[i]);
                    if p.iter().all(|&q| dot(m, q) <= off + 1e-9) {
                        if off < 0.0 {
                            return None;
                        }
                        best = best.min(off);
                    }
                }
            }
        }
    }
    Some(best)
}

#[test]
fn point_clouds_match_every_plane_search() {
    let mut r = Rng(5);
    let (mut hit, mut miss) = (0, 0);
    for _ in 0..250 {
        let shift = r.v(-1.5, 1.5);
        let a = Cloud((0..6).map(|_| r.v(-1.0, 1.0)).collect());
        let b = Cloud(
            (0..6)
                .map(|_| {
                    let q = r.v(-1.0, 1.0);
                    [q[0] + shift[0], q[1] + shift[1], q[2] + shift[2]]
                })
                .collect(),
        );
        let found = gjk(&a, &b, 128);
        assert!(found.converged);
        match slow_depth(&a, &b) {
            Some(want) => {
                hit += 1;
                assert!(found.colliding);
                let got = epa(&a, &b, 500, 1e-9).unwrap();
                assert!(got.converged, "{got:?}");
                assert!(
                    (got.penetration_depth - want).abs() < 1e-7,
                    "{want} {got:?}"
                );
            }
            None => {
                miss += 1;
                assert!(!found.colliding);
                assert!(epa(&a, &b, 500, 1e-9).is_none());
            }
        }
    }
    assert!(hit > 30 && miss > 30, "{hit} {miss}");
}

#[test]
fn impossible_input_is_an_error() {
    let a = Sphere {
        center: [f64::NAN, 0.0, 0.0],
        radius: 1.0,
    };
    assert_eq!(
        narrow_phase(&a, &a).unwrap_err(),
        CollisionError::Undetermined
    );
    let flat = BoxShape {
        center: [0.0; 3],
        half_extents: [1.0, 1.0, 0.0],
    };
    assert_eq!(
        narrow_phase(&flat, &flat).unwrap_err(),
        CollisionError::NoDepth
    );
    let mut bp = BroadPhase::new();
    let nan = Aabb::new([f64::NAN; 3], [1.0; 3]);
    assert_eq!(bp.insert(1, nan), Err(CollisionError::InvalidAabb));
    let unit = Aabb::new([0.0; 3], [1.0; 3]);
    assert_eq!(bp.update(9, unit), Err(CollisionError::UnknownId));
    bp.insert(1, unit).unwrap();
    bp.insert(1, unit).unwrap();
    assert_eq!(bp.len(), 1);
}
