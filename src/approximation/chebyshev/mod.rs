//! First-kind Chebyshev approximation on bounded intervals.
//!
//! # Theory
//!
//! This family represents functions as finite expansions
//! `f(x) ≈ Σ aₖ Tₖ(τ)` over a normalised parameter `τ ∈ [-1, 1]`.
//! [`Domain`] handles the affine map between user coordinates and `τ`,
//! [`nodes()`] returns Chebyshev abscissae (`Roots` or `Lobatto`),
//! [`evaluate`] uses Clenshaw's recurrence, and [`ChebySeries`] /
//! [`ChebySeriesOn`] hold coefficients with optional unit safety via
//! [`ChebyScalar`].
//!
//! # Features
//!
//! Always available; `no_std` and allocation-free. Enable `alloc` for
//! the dynamic `ChebySeriesDyn` type.
//!
//! # Performance
//!
//! Evaluation and node generation take `O(N)` time for `N` coefficients or
//! nodes. Fixed-size series store their coefficients inline.

#[cfg(feature = "adaptive")]
pub mod adaptive;
#[cfg(feature = "calculus")]
pub mod calculus;
#[cfg(feature = "approx")]
pub mod error_estimation;
#[cfg(feature = "approx")]
pub mod fit;
#[cfg(feature = "minimax")]
pub mod minimax;
#[cfg(feature = "piecewise")]
pub mod piecewise;

#[cfg(feature = "approx")]
mod interpolation;

pub mod basis;
pub mod domain;
pub mod error;
pub mod eval;
pub mod nodes;
pub mod scalar;
pub mod series;

#[cfg(feature = "alloc")]
pub mod roots;

pub use domain::Domain;
pub use error::ChebyError;
pub use eval::{evaluate, evaluate_both};
pub use nodes::{nodes, nodes_mapped, NodeKind};
pub use scalar::{ChebyScalar, ChebyTime, DifferentiateWith, IntegrateWith};
pub use series::{ChebySeries, ChebySeriesOn};

#[cfg(feature = "alloc")]
pub use series::{ChebySeriesDyn, ChebySeriesDynOn};

#[cfg(feature = "alloc")]
pub use roots::RootOptions;
