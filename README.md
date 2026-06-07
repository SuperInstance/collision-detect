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
bp.insert(0, Aabb::from_center_extents([0.0, 0.0, 0.0], [1.0, 1.0, 1.0]));
bp.insert(1, Aabb::from_center_extents([0.5, 0.5, 0.5], [1.0, 1.0, 1.0]));

let pairs = bp.find_pairs();
assert_eq!(pairs.len(), 1);
```

## License

MIT OR Apache-2.0
