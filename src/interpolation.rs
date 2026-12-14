//! Polynomial interpolation from sampled nodes and values.

use crate::approximation::chebyshev::{ChebyError, ChebyScalar, ChebyTime};

/// Barycentric interpolator over supplied nodes and values.
///
/// For `N == 1`, the interpolant is the constant `values[0]` and `scale` is
/// unused; for `N > 1` `scale = nodes[0] - nodes[N-1]` and must be non-zero.
#[derive(Debug, Clone, PartialEq)]
pub struct BarycentricInterpolator<T, X, const N: usize> {
    nodes: [X; N],
    values: [T; N],
    weights: [f64; N],
    scale: X,
}

impl<T, X, const N: usize> BarycentricInterpolator<T, X, N>
where
    T: ChebyScalar,
    X: ChebyTime,
{
    /// Create an interpolator. Nodes must be distinct.
    ///
    /// Generic O(N²) weight construction. For Chebyshev roots or Lobatto
    /// nodes prefer [`Self::on_chebyshev_roots`] or [`Self::on_lobatto_nodes`],
    /// which use the closed-form weights and are both faster and numerically
    /// more stable.
    pub fn new(nodes: [X; N], values: [T; N]) -> Result<Self, ChebyError> {
        if N == 0 {
            return Err(ChebyError::InvalidDegree);
        }
        if N == 1 {
            return Ok(Self {
                nodes,
                values,
                weights: [1.0; N],
                scale: X::zero(),
            });
        }
        let scale = nodes[0] - nodes[N - 1];
        if scale == X::zero() {
            return Err(ChebyError::InvalidDomain);
        }
        let mut weights = [0.0; N];
        for j in 0..N {
            let mut product = 1.0;
            for k in 0..N {
                if j != k {
                    let d = (nodes[j] - nodes[k]).ratio(scale);
                    if d == 0.0 {
                        return Err(ChebyError::InvalidDomain);
                    }
                    product *= d;
                }
            }
            weights[j] = 1.0 / product;
        }
        Ok(Self {
            nodes,
            values,
            weights,
            scale,
        })
    }

    // Node families that supply closed-form weights share the same evaluator.
    pub(crate) fn from_weights(nodes: [X; N], values: [T; N], weights: [f64; N], scale: X) -> Self {
        Self {
            nodes,
            values,
            weights,
            scale,
        }
    }

    /// Evaluate the interpolant at `x`.
    pub fn evaluate(&self, x: X) -> Result<T, ChebyError> {
        if N == 1 {
            return Ok(self.values[0]);
        }
        let mut numerator = T::zero();
        let mut denominator = 0.0;
        for k in 0..N {
            let d = (x - self.nodes[k]).ratio(self.scale);
            if d.abs() <= 8.0 * f64::EPSILON {
                return Ok(self.values[k]);
            }
            let term = self.weights[k] / d;
            numerator = numerator + self.values[k] * term;
            denominator += term;
        }
        Ok(numerator / denominator)
    }
}
