//! Chebyshev-related quadrature.
//!
//! # Theory
//!
//! [`clenshaw_curtis`] integrates over `[-1, 1]` with weights derived from
//! the discrete cosine transform on Chebyshev-Lobatto nodes; it is exact
//! on polynomials of degree up to `N - 1`. [`gauss_chebyshev`] integrates
//! against the weight `1/√(1−x²)` using the closed-form Chebyshev nodes
//! and uniform weight `π/N`.
//!
//! # Features
//!
//! `quadrature`, `no_std`, allocation-free.
//!
//! # Performance
//!
//! Clenshaw–Curtis weights take `O(N²)` time to build. Gauss–Chebyshev
//! uses a common weight. Both rules evaluate the integrand at `N` nodes.

pub mod clenshaw_curtis;
pub mod gauss_chebyshev;
