#![forbid(unsafe_code)]
//! Broad-phase and narrow-phase collision detection with AABB, GJK, and EPA algorithms.

pub mod aabb;
pub mod broad;
pub mod epa;
pub mod gjk;
pub mod narrow;

pub use aabb::Aabb;
pub use broad::BroadPhase;
pub use epa::EpaResult;
pub use gjk::GjkResult;

/// Why a query could not be answered.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum CollisionError {
    /// GJK could not decide whether the shapes overlap (non-finite support
    /// points, or no convergence).
    Undetermined,
    /// The shapes overlap but no penetration depth could be computed, for
    /// example two flat shapes in one plane.
    NoDepth,
    /// A box with a NaN or infinite bound, or with `min > max`.
    InvalidAabb,
    /// No item has this id.
    UnknownId,
}

impl std::fmt::Display for CollisionError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.write_str(match self {
            Self::Undetermined => "could not decide whether the shapes overlap",
            Self::NoDepth => "no penetration depth for these shapes",
            Self::InvalidAabb => "invalid bounding box",
            Self::UnknownId => "unknown id",
        })
    }
}

impl std::error::Error for CollisionError {}
