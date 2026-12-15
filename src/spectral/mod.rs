//! Chebyshev spectral numerics.
//!
//! # Theory
//!
//! [`differentiation_matrix_into`] builds the dense `N×N` matrix `D`
//! such that `D · f` approximates `f'` at the Lobatto collocation nodes
//! returned by [`collocation_points`]. Convergence is spectral
//! (faster than any inverse power of the node count in exact arithmetic)
//! for analytic functions. Finite precision limits accuracy at high degree.
//!
//! # Features
//!
//! `spectral-core` provides caller-buffer routines. `spectral` adds owned matrices.
//!
//! # Performance
//!
//! Matrix construction is `O(N²)`. A subsequent multiply against a sample
//! vector is also `O(N²)` and dominates the cost.

pub mod collocation;
pub mod differentiation;
#[cfg(feature = "spectral")]
pub mod matrices;

pub use collocation::collocation_points;
#[cfg(feature = "spectral")]
pub use differentiation::chebyshev_differentiation_matrix;
pub use differentiation::{differentiation_matrix_into, MatrixShapeError};
#[cfg(feature = "spectral")]
pub use matrices::Matrix;
