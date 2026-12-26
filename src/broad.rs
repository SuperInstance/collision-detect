//! Broad-phase collision detection using spatial partitioning.

use crate::aabb::Aabb;
use crate::CollisionError;

/// Simple brute-force broad phase that finds all overlapping AABB pairs.
pub struct BroadPhase {
    items: Vec<(usize, Aabb)>,
}

impl BroadPhase {
    pub fn new() -> Self {
        Self { items: Vec::new() }
    }

    /// Insert an item with its AABB. An id already present gets the new box.
    pub fn insert(&mut self, id: usize, aabb: Aabb) -> Result<(), CollisionError> {
        if !aabb.is_valid() {
            return Err(CollisionError::InvalidAabb);
        }
        match self.items.iter_mut().find(|(i, _)| *i == id) {
            Some(item) => item.1 = aabb,
            None => self.items.push((id, aabb)),
        }
        Ok(())
    }

    /// Remove an item by id. Returns false if there was none.
    pub fn remove(&mut self, id: usize) -> bool {
        let before = self.items.len();
        self.items.retain(|(i, _)| *i != id);
        self.items.len() < before
    }

    /// Update an item's AABB.
    pub fn update(&mut self, id: usize, new_aabb: Aabb) -> Result<(), CollisionError> {
        if !self.items.iter().any(|(i, _)| *i == id) {
            return Err(CollisionError::UnknownId);
        }
        self.insert(id, new_aabb)
    }

    /// Find all overlapping pairs. Returns (id_a, id_b) pairs where id_a < id_b.
    pub fn find_pairs(&self) -> Vec<(usize, usize)> {
        let mut pairs = Vec::new();
        for i in 0..self.items.len() {
            for j in (i + 1)..self.items.len() {
                if self.items[i].1.overlaps(&self.items[j].1) {
                    let (a, b) = if self.items[i].0 < self.items[j].0 {
                        (self.items[i].0, self.items[j].0)
                    } else {
                        (self.items[j].0, self.items[i].0)
                    };
                    pairs.push((a, b));
                }
            }
        }
        pairs
    }

    /// Number of items.
    pub fn len(&self) -> usize {
        self.items.len()
    }

    /// Whether empty.
    pub fn is_empty(&self) -> bool {
        self.items.is_empty()
    }

    /// Query all items whose AABB overlaps the given AABB.
    pub fn query(&self, aabb: &Aabb) -> Vec<usize> {
        self.items
            .iter()
            .filter(|(_, a)| a.overlaps(aabb))
            .map(|(id, _)| *id)
            .collect()
    }
}

impl Default for BroadPhase {
    fn default() -> Self {
        Self::new()
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn no_pairs_when_empty() {
        let bp = BroadPhase::new();
        assert!(bp.find_pairs().is_empty());
    }

    #[test]
    fn single_item_no_pairs() {
        let mut bp = BroadPhase::new();
        bp.insert(0, Aabb::new([0.0, 0.0, 0.0], [1.0, 1.0, 1.0]))
            .unwrap();
        assert!(bp.find_pairs().is_empty());
    }

    #[test]
    fn two_overlapping() {
        let mut bp = BroadPhase::new();
        bp.insert(0, Aabb::new([0.0, 0.0, 0.0], [2.0, 2.0, 2.0]))
            .unwrap();
        bp.insert(1, Aabb::new([1.0, 1.0, 1.0], [3.0, 3.0, 3.0]))
            .unwrap();
        let pairs = bp.find_pairs();
        assert_eq!(pairs.len(), 1);
        assert_eq!(pairs[0], (0, 1));
    }

    #[test]
    fn two_separated() {
        let mut bp = BroadPhase::new();
        bp.insert(0, Aabb::new([0.0, 0.0, 0.0], [1.0, 1.0, 1.0]))
            .unwrap();
        bp.insert(1, Aabb::new([5.0, 5.0, 5.0], [6.0, 6.0, 6.0]))
            .unwrap();
        assert!(bp.find_pairs().is_empty());
    }

    #[test]
    fn remove_item() {
        let mut bp = BroadPhase::new();
        bp.insert(0, Aabb::new([0.0, 0.0, 0.0], [1.0, 1.0, 1.0]))
            .unwrap();
        bp.remove(0);
        assert!(bp.is_empty());
    }

    #[test]
    fn update_aabb() {
        let mut bp = BroadPhase::new();
        bp.insert(0, Aabb::new([0.0, 0.0, 0.0], [1.0, 1.0, 1.0]))
            .unwrap();
        bp.insert(1, Aabb::new([5.0, 5.0, 5.0], [6.0, 6.0, 6.0]))
            .unwrap();
        // Initially no overlap
        assert!(bp.find_pairs().is_empty());
        // Move item 1 to overlap
        bp.update(1, Aabb::new([0.5, 0.5, 0.5], [1.5, 1.5, 1.5]))
            .unwrap();
        assert_eq!(bp.find_pairs().len(), 1);
    }
}
