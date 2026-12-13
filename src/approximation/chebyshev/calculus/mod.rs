//! Chebyshev calculus.
//!
//! # Theory
//!
//! Differentiation maps `Σ aₖ Tₖ` to `Σ a'ₖ Tₖ` via the standard upward
//! recurrence; integration runs the same recurrence in reverse and adds
//! a chosen constant. Both operators are exact on the polynomial space
//! up to floating-point rounding when the result fits the available
//! coefficient storage.
//!
//! # Features
//!
//! `calculus` (default), `no_std`, allocation-free.
//!
//! # Performance
//!
//! `O(N)` per series, in place, on the const-generic coefficient array.

pub mod derivative;
pub mod integral;
pub mod operators;
