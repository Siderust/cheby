//! Coefficient fitting from samples and functions.
//!
//! The fixed-size fitter samples at roots of `T_N` and applies the direct
//! discrete-cosine coefficient formula. With `T_j(x_k) = cos(j θ_k)` evaluated
//! by Chebyshev recurrence in `j`, the work is `O(N²)` multiplies-and-adds
//! and only `O(N)` calls to `cos` (one per streamed node).

use super::nodes::root_node;
use super::{ChebyScalar, ChebySeries, ChebySeriesOn, Domain};

#[cfg(feature = "alloc")]
use crate::approximation::chebyshev::{ChebyError, ChebySeriesDyn};
#[cfg(feature = "alloc")]
use alloc::vec::Vec;

/// Failure of caller-buffer coefficient fitting.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum FitError {
    /// At least one sample is required.
    EmptySamples,
    /// The output length must equal the sample count.
    OutputLength,
    /// A sample is NaN or infinite.
    NonFiniteSample,
    /// A coefficient became non-finite during fitting.
    NonFiniteCoefficient,
}

impl core::fmt::Display for FitError {
    fn fmt(&self, f: &mut core::fmt::Formatter<'_>) -> core::fmt::Result {
        f.write_str(match self {
            Self::EmptySamples => "no fitting samples",
            Self::OutputLength => "coefficient buffer length must match sample count",
            Self::NonFiniteSample => "non-finite fitting sample",
            Self::NonFiniteCoefficient => "non-finite fitted coefficient",
        })
    }
}

impl core::error::Error for FitError {}

/// Fit coefficients into a caller-provided slice from values at the roots of
/// `T_N`, in the order returned by [`crate::chebyshev_roots`].
///
/// Both slices must have the same nonzero length `N`. The output is ordered
/// from `T_0` to `T_{N-1}` and preserves the sample units. The transform
/// takes O(N²) work, O(N) cosine calls and O(1) additional storage. Samples
/// and intermediate sums must fit the scalar's representable range.
/// Input errors leave the output untouched. On coefficient overflow the
/// output is unspecified and may be reused on the next call.
pub fn fit_coeffs_into<T: ChebyScalar>(values: &[T], coeffs: &mut [T]) -> Result<(), FitError> {
    if values.is_empty() {
        return Err(FitError::EmptySamples);
    }
    if values.len() != coeffs.len() {
        return Err(FitError::OutputLength);
    }
    if values.iter().any(|value| !value.magnitude().is_finite()) {
        return Err(FitError::NonFiniteSample);
    }
    accumulate_coeffs(
        values
            .iter()
            .copied()
            .zip((0..values.len()).map(|k| root_node(k, values.len()))),
        coeffs,
    );
    if coeffs.iter().any(|value| !value.magnitude().is_finite()) {
        return Err(FitError::NonFiniteCoefficient);
    }
    Ok(())
}

/// Compute Chebyshev coefficients from values sampled at roots of `T_N`.
///
/// Uses the Chebyshev three-term recurrence to generate `T_j(x_k)` for each
/// sample `k` in a single pass over `j`, avoiding `N²` cosine calls.
#[inline]
pub fn fit_coeffs<T: ChebyScalar, const N: usize>(values: &[T; N]) -> [T; N] {
    let mut coeffs = [T::zero(); N];
    accumulate_coeffs(
        values.iter().copied().zip((0..N).map(|k| root_node(k, N))),
        &mut coeffs,
    );
    coeffs
}

/// Compute dynamic Chebyshev coefficients from samples at supplied unit nodes.
#[cfg(feature = "alloc")]
pub fn fit_coeffs_dyn(values: &[f64], unit_nodes: &[f64]) -> Vec<f64> {
    debug_assert!(values.is_empty() || values.len() == unit_nodes.len());
    let mut coeffs = alloc::vec![0.0_f64; values.len()];
    let samples = values
        .iter()
        .copied()
        .enumerate()
        .map(|(k, value)| (value, unit_nodes[k]));
    accumulate_coeffs(samples, &mut coeffs);
    coeffs
}

pub(super) fn accumulate_coeffs<T: ChebyScalar>(
    samples: impl Iterator<Item = (T, f64)>,
    coeffs: &mut [T],
) {
    let n = coeffs.len();
    if n == 0 {
        return;
    }

    for coeff in coeffs.iter_mut() {
        *coeff = T::zero();
    }

    for (v, x) in samples {
        coeffs[0] = coeffs[0] + v;
        if n > 1 {
            coeffs[1] = coeffs[1] + v * x;
            let two_x = 2.0 * x;
            let mut tkm1 = 1.0_f64;
            let mut tk = x;
            for coeff in coeffs.iter_mut().take(n).skip(2) {
                let tkp1 = two_x * tk - tkm1;
                *coeff = *coeff + v * tkp1;
                tkm1 = tk;
                tk = tkp1;
            }
        }
    }

    let nf = n as f64;
    coeffs[0] = coeffs[0] / nf;
    let scale = 2.0 / nf;
    for coeff in coeffs.iter_mut().skip(1) {
        *coeff = *coeff * scale;
    }
}

/// Fit a Chebyshev series on normalized `[-1, 1]`.
#[inline]
pub fn fit_from_fn<T: ChebyScalar, const N: usize>(f: impl Fn(f64) -> T) -> ChebySeries<T, N> {
    let mut coeffs = [T::zero(); N];
    let samples = (0..N).map(|k| {
        let x = root_node(k, N);
        (f(x), x)
    });
    accumulate_coeffs(samples, &mut coeffs);
    ChebySeries::new(coeffs)
}

/// Fit a dynamic Chebyshev series of polynomial `degree` on normalized `[-1, 1]`.
///
/// The returned series has `degree + 1` coefficients (`T_0` through `T_degree`).
/// `degree = 0` yields a constant (single-coefficient) fit sampled at `τ = 0`.
#[cfg(feature = "alloc")]
pub fn fit_dyn_from_fn(
    degree: usize,
    mut f: impl FnMut(f64) -> f64,
) -> Result<ChebySeriesDyn<f64>, ChebyError> {
    let n = degree.saturating_add(1);
    let mut coeffs = alloc::vec![0.0; n];
    let samples = (0..n).map(|k| {
        let x = root_node(k, n);
        (f(x), x)
    });
    accumulate_coeffs(samples, &mut coeffs);
    ChebySeriesDyn::new(coeffs)
}

/// Fit a Chebyshev series on a physical domain.
#[inline]
pub fn fit_from_fn_on<T, X, const N: usize>(
    domain: Domain<X>,
    f: impl Fn(X) -> T,
) -> ChebySeriesOn<T, X, N>
where
    T: ChebyScalar,
    X: crate::approximation::chebyshev::ChebyTime,
{
    ChebySeriesOn::new(domain, fit_from_fn(|x| f(domain.denormalize(x))))
}
