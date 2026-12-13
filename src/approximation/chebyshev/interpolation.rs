//! Closed-form barycentric weights for Chebyshev node families.

use super::{nodes, ChebyError, ChebyScalar, ChebyTime, Domain, NodeKind};
use crate::interpolation::BarycentricInterpolator;

#[cfg(not(feature = "std"))]
use qtty::Transcendental;

impl<T, X, const N: usize> BarycentricInterpolator<T, X, N>
where
    T: ChebyScalar,
    X: ChebyTime,
{
    /// Build a barycentric interpolant on Chebyshev roots of `T_N` mapped
    /// into `domain`, using the closed-form weights
    /// `w_k = (-1)^k sin((2k+1)π / (2N))`.
    ///
    /// Setup is `O(N)` and avoids the `O(N²)` weight product chain. The
    /// scaling cancels in the barycentric formula, so absolute magnitudes do
    /// not matter.
    pub fn on_chebyshev_roots(domain: Domain<X>, values: [T; N]) -> Result<Self, ChebyError> {
        if N == 0 {
            return Err(ChebyError::InvalidDegree);
        }
        let xs = nodes::<N>(NodeKind::Roots);
        let mapped: [X; N] = core::array::from_fn(|k| domain.denormalize(xs[k]));
        if N == 1 {
            return Ok(Self::from_weights(mapped, values, [1.0; N], X::zero()));
        }
        let mut weights = [0.0; N];
        let mut sign = 1.0_f64;
        for (k, w) in weights.iter_mut().enumerate() {
            let theta = core::f64::consts::PI * (2.0 * k as f64 + 1.0) / (2.0 * N as f64);
            *w = sign * theta.sin();
            sign = -sign;
        }
        let scale = mapped[0] - mapped[N - 1];
        Ok(Self::from_weights(mapped, values, weights, scale))
    }

    /// Build a barycentric interpolant on Chebyshev-Lobatto nodes of order
    /// `N - 1` mapped into `domain`, using the closed-form weights
    /// `w_0 = 1/2, w_{N-1} = (-1)^{N-1}/2`, interior `w_k = (-1)^k`.
    ///
    /// Setup is `O(N)`.
    pub fn on_lobatto_nodes(domain: Domain<X>, values: [T; N]) -> Result<Self, ChebyError> {
        if N == 0 {
            return Err(ChebyError::InvalidDegree);
        }
        let xs = nodes::<N>(NodeKind::Lobatto);
        let mapped: [X; N] = core::array::from_fn(|k| domain.denormalize(xs[k]));
        if N == 1 {
            return Ok(Self::from_weights(mapped, values, [1.0; N], X::zero()));
        }
        let mut weights = [0.0; N];
        let mut sign = 1.0_f64;
        for w in weights.iter_mut() {
            *w = sign;
            sign = -sign;
        }
        weights[0] *= 0.5;
        weights[N - 1] *= 0.5;
        let scale = mapped[0] - mapped[N - 1];
        Ok(Self::from_weights(mapped, values, weights, scale))
    }
}
