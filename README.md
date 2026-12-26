# collision-detect

Broad-phase and narrow-phase collision detection in pure Rust.

## Features

- **AABB** — Axis-aligned bounding boxes with overlap, merge, containment queries
- **GJK** — Gilbert–Johnson–Keerthi algorithm for convex shape collision detection
- **EPA** — Expanding Polytope Algorithm for penetration depth computation
- **Broad-phase** — Brute-force broad phase with AABB pair finding
- **Narrow-phase** — Full GJK + EPA pipeline producing contact information
- **Zero dependencies** — Pure `std` implementation

## Modules

| Module | Description |
|--------|-------------|
| `aabb` | Axis-aligned bounding boxes |
| `gjk` | GJK collision detection |
| `epa` | EPA penetration depth |
| `broad` | Broad-phase pair finding |
| `narrow` | Narrow-phase contact computation |

## Quick Start

```rust
use collision_detect::{Aabb, BroadPhase};

let mut bp = BroadPhase::new();
bp.insert(0, Aabb::from_center_extents([0.0, 0.0, 0.0], [1.0, 1.0, 1.0])).unwrap();
bp.insert(1, Aabb::from_center_extents([0.5, 0.5, 0.5], [1.0, 1.0, 1.0])).unwrap();

let pairs = bp.find_pairs();
assert_eq!(pairs.len(), 1);
```

## Contacts and accuracy

```rust
use collision_detect::gjk::Sphere;
use collision_detect::narrow::narrow_phase;

let a = Sphere { center: [0.0, 0.0, 0.0], radius: 1.0 };
let b = Sphere { center: [1.5, 0.0, 0.0], radius: 1.0 };
let c = narrow_phase(&a, &b).unwrap().expect("they overlap");
assert!((c.depth - 0.5).abs() < 1e-4);
assert!(c.normal[0] > 0.999); // from A towards B
```

Moving B by `normal * depth` separates the shapes. For boxes and other
polytopes the depth is exact to rounding. Curved shapes converge slowly:
`depth` may be above the true minimum by at most `error_bound`.

## License

MIT
