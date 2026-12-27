// Compile-verified copy of the CONTRACT.md example.
fn main() {
    use collision_detect::{Aabb, BroadPhase};
    let mut bp = BroadPhase::new();
    bp.insert(1, Aabb::new([0.0, 0.0, 0.0], [1.0, 1.0, 1.0])).unwrap();
    bp.insert(2, Aabb::new([0.5, 0.5, 0.5], [2.0, 2.0, 2.0])).unwrap();
    bp.insert(3, Aabb::new([5.0, 5.0, 5.0], [6.0, 6.0, 6.0])).unwrap();
    assert_eq!(bp.find_pairs(), vec![(1, 2)]);
}
