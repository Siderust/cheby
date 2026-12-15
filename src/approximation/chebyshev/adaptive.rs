//! Adaptive Chebyshev fitting.

use super::{fit::accumulate_coeffs, nodes::root_node};
use alloc::vec;
use alloc::vec::Vec;

use crate::approximation::chebyshev::error_estimation;
use crate::approximation::chebyshev::{ChebyError, ChebyScalar, ChebySeriesDyn, ChebyTime, Domain};

/// Metadata returned by adaptive fitting.
#[derive(Debug, Clone, Copy, PartialEq)]
#[cfg_attr(feature = "serde", derive(serde::Serialize, serde::Deserialize))]
pub struct FitReport {
    /// Number of coefficients in the returned series.
    pub degree: usize,
    /// Tail-based error estimate.
    pub estimated_error: f64,
    /// Whether tolerance criteria were satisfied.
    pub converged: bool,
}

/// Result of an adaptive fit.
#[derive(Debug, Clone, PartialEq)]
pub struct AdaptiveFitResult<T> {
    /// Fitted dynamic series.
    pub series: ChebySeriesDyn<T>,
    /// Fit metadata.
    pub report: FitReport,
}

/// Builder for adaptive fitting.
pub struct AdaptiveFit<F, X> {
    domain: Domain<X>,
    f: F,
    max_degree: usize,
    abs_tol: f64,
    rel_tol: f64,
}

impl<F, X> AdaptiveFit<F, X> {
    /// Start an adaptive fit builder.
    pub fn new(domain: Domain<X>, f: F) -> Self {
        Self {
            domain,
            f,
            max_degree: 64,
            abs_tol: 1e-12,
            rel_tol: 1e-12,
        }
    }

    /// Set maximum coefficient count.
    pub fn max_degree(mut self, max_degree: usize) -> Self {
        self.max_degree = max_degree;
        self
    }

    /// Set absolute tolerance.
    pub fn absolute_tolerance(mut self, tol: f64) -> Self {
        self.abs_tol = tol;
        self
    }

    /// Set relative tolerance.
    pub fn relative_tolerance(mut self, tol: f64) -> Self {
        self.rel_tol = tol;
        self
    }
}

impl<F, X> AdaptiveFit<F, X>
where
    X: ChebyTime,
{
    /// Build the adaptive fit.
    pub fn build<T>(self) -> Result<AdaptiveFitResult<T>, ChebyError>
    where
        T: ChebyScalar,
        F: Fn(X) -> T,
    {
        if self.max_degree < 2 {
            return Err(ChebyError::InvalidDegree);
        }
        if !(self.abs_tol.is_finite()
            && self.abs_tol >= 0.0
            && self.rel_tol.is_finite()
            && self.rel_tol >= 0.0)
        {
            return Err(ChebyError::NonFiniteInput);
        }

        let degrees = degree_schedule(self.max_degree);
        for n in degrees {
            let coeffs = fit_dyn_from_fn_on::<T, X, F>(self.domain, n, &self.f);
            let err = error_estimation::estimated_truncation_error(&coeffs);
            let converged = error_estimation::is_converged(&coeffs, self.abs_tol, self.rel_tol);
            if converged || n == self.max_degree {
                return Ok(AdaptiveFitResult {
                    series: ChebySeriesDyn::new(coeffs)?,
                    report: FitReport {
                        degree: n,
                        estimated_error: err,
                        converged,
                    },
                });
            }
        }
        Err(ChebyError::InvalidDegree)
    }
}

fn degree_schedule(max_degree: usize) -> Vec<usize> {
    if max_degree < 8 {
        return vec![max_degree];
    }

    let mut degrees = Vec::new();
    let mut n = 8_usize;
    while n < max_degree {
        degrees.push(n);
        match n.checked_mul(2) {
            Some(next) => n = next,
            None => break,
        }
    }
    if degrees.last().copied() != Some(max_degree) {
        degrees.push(max_degree);
    }
    degrees
}

fn fit_dyn_from_fn_on<T, X, F>(domain: Domain<X>, n: usize, f: &F) -> Vec<T>
where
    T: ChebyScalar,
    X: ChebyTime,
    F: Fn(X) -> T,
{
    let mut coeffs = vec![T::zero(); n];
    let samples = (0..n).map(|k| {
        let x = root_node(k, n);
        (f(domain.denormalize(x)), x)
    });
    accumulate_coeffs(samples, &mut coeffs);
    coeffs
}
