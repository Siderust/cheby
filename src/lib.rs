// SPDX-License-Identifier: AGPL-3.0-or-later
// Copyright (C) 2026 Vallés Puig, Ramon

#![forbid(unsafe_code)]
#![warn(missing_docs)]
#![cfg_attr(not(feature = "std"), no_std)]
#![doc = include_str!("../README.md")]

#[cfg(feature = "alloc")]
extern crate alloc;

pub mod approximation;
pub mod events;
#[cfg(feature = "nonlinear")]
pub mod nonlinear;
#[cfg(any(feature = "ode", feature = "nonlinear"))]
pub mod numerics;
#[cfg(feature = "ode")]
pub mod ode;

#[cfg(feature = "approx")]
pub mod interpolation;
#[cfg(any(feature = "serde", feature = "binary"))]
pub mod io;
#[cfg(feature = "quadrature")]
pub mod quadrature;
#[cfg(feature = "spectral-core")]
pub mod spectral;

use approximation::chebyshev;

pub use chebyshev::{
    basis, evaluate, evaluate_both, ChebyError, ChebyScalar, ChebySeries, ChebySeriesOn, ChebyTime,
    Domain, NodeKind,
};

#[cfg(feature = "alloc")]
pub use chebyshev::{ChebySeriesDyn, ChebySeriesDynOn, RootOptions};

#[cfg(feature = "approx")]
pub use chebyshev::fit::{fit_coeffs, fit_coeffs_into, FitError};

#[cfg(all(feature = "approx", feature = "alloc"))]
pub use chebyshev::fit::{fit_coeffs_dyn, fit_dyn_from_fn};

#[cfg(feature = "piecewise")]
pub use chebyshev::piecewise::{ChebySegment, ChebySegmentTable};

/// Evaluate the derivative with respect to the normalized coordinate.
///
/// This returns `df/dtau`, where `tau` is the normalized coordinate in
/// `[-1, 1]`. Domain-aware derivatives with physical units are available on
/// [`ChebySeriesOn`] and `ChebySegment` (with the `piecewise` feature).
#[inline]
pub fn evaluate_derivative<T: ChebyScalar>(coeffs: &[T], tau: f64) -> T {
    chebyshev::eval::evaluate_derivative(coeffs, tau)
}

/// Return the roots of `T_N` on `[-1, 1]`.
#[inline]
pub fn chebyshev_roots<const N: usize>() -> [f64; N] {
    chebyshev::nodes::nodes(NodeKind::Roots)
}

/// Return the first-kind Chebyshev root nodes.
#[inline]
pub fn nodes<const N: usize>() -> [f64; N] {
    chebyshev::nodes::nodes(NodeKind::Roots)
}

/// Return the first-kind Chebyshev root nodes mapped to a scalar interval.
#[inline]
pub fn nodes_mapped<const N: usize>(start: f64, end: f64) -> [f64; N] {
    let domain = Domain::new(start, end);
    chebyshev::nodes::nodes_mapped(domain, NodeKind::Roots)
}

/// Return the Chebyshev root nodes for the given scalar interval.
#[inline]
pub fn nodes_mapped_interval<const N: usize>(start: f64, end: f64) -> [f64; N] {
    let domain = Domain::new(start, end);
    chebyshev::nodes::nodes_mapped(domain, NodeKind::Roots)
}

/// Return the Chebyshev root nodes for the given typed interval.
#[inline]
pub fn nodes_mapped_t<Tt: ChebyTime, const N: usize>(start: Tt, end: Tt) -> [Tt; N] {
    let domain = Domain::new(start, end);
    chebyshev::nodes::nodes_mapped(domain, NodeKind::Roots)
}

/// Return the first-kind Chebyshev root nodes.
#[inline]
pub fn nodes_roots<const N: usize>() -> [f64; N] {
    chebyshev::nodes::nodes(NodeKind::Roots)
}

/// Fit Chebyshev coefficients to a function over a scalar interval.
#[cfg(feature = "approx")]
#[inline]
pub fn fit_from_fn<T: ChebyScalar, const N: usize>(
    f: impl Fn(f64) -> T,
    start: f64,
    end: f64,
) -> [T; N] {
    chebyshev::fit::fit_from_fn_on(Domain::new(start, end), f).into_coeffs()
}

/// Fit Chebyshev coefficients to a function over a typed interval.
#[cfg(feature = "approx")]
#[inline]
pub fn fit_from_fn_t<T: ChebyScalar, X: ChebyTime, const N: usize>(
    f: impl Fn(X) -> T,
    start: X,
    end: X,
) -> [T; N] {
    chebyshev::fit::fit_from_fn_on(Domain::new(start, end), f).into_coeffs()
}
