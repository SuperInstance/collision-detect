# Changelog

## [0.2.0]

### Fixed
- GJK answered some box pairs wrongly (54 of 2000 random pairs).
- EPA never queried the shapes, so depth and normal were meaningless.

### Changed (breaking)
- `epa` now takes the two shapes and returns `Option<EpaResult>`.
- `narrow_phase` returns `Result<Option<Contact>, CollisionError>`; `Contact` has `error_bound`.
- `GjkResult` has `converged`; `distance` is now the true separation.
- `BroadPhase::insert`/`update` return `Result`, `remove` returns `bool`; a repeated id replaces the box.
- Licence is MIT.
