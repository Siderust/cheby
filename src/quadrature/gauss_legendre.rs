//! Fixed-order Gauss–Legendre quadrature for unweighted finite integrals.
//!
//! The rule integrates polynomials through degree `2N − 1` in exact
//! arithmetic. Floating-point error depends on the interval, integrand,
//! and conditioning. The rule provides no a posteriori error estimate.
//!
//! Nodes are the roots of the Legendre polynomial `P_N`. Construction
//! uses symmetric roots, cosine seeds and bounded Newton iteration with
//! a three-term recurrence. Compared with coefficient tables, this covers
//! all supported orders with constant source size. Construction costs
//! O(N²) time and the cached arrays use O(N) space. Each integration takes
//! N evaluations and uses O(N) temporary stack space to rescale extreme
//! samples before weighting. No allocation or `std` is required.
//!
//! See [DLMF §3.5](https://dlmf.nist.gov/3.5) for Gaussian rules and weights.
//!
//! ```
//! use sinum::quadrature::gauss_legendre::GaussLegendreRule;
//!
//! let rule = GaussLegendreRule::<3>::new()?;
//! let integral = rule.integrate(0.0, 2.0, |x: f64| x.powi(4))?;
//! assert!((integral - 6.4).abs() < 1e-13);
//! # Ok::<(), sinum::quadrature::QuadratureError>(())
//! ```

#[cfg(not(feature = "std"))]
use qtty::Transcendental;

use super::{normalize_samples, orientation, Interval, QuadratureError, Sum};
use crate::approximation::chebyshev::{ChebyScalar, ChebyTime, Domain, IntegrateWith};

/// A reusable `N`-point rule on `[-1, 1]`.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct GaussLegendreRule<const N: usize> {
    nodes: [f64; N],
    weights: [f64; N],
}

impl<const N: usize> GaussLegendreRule<N> {
    /// Construct a rule for orders 1 through 256.
    ///
    /// Returns an error for unsupported orders or if a root does not converge
    /// within 32 Newton steps.
    pub fn new() -> Result<Self, QuadratureError> {
        if !(1..=256).contains(&N) {
            return Err(QuadratureError::InvalidOrder);
        }
        let mut nodes = [0.0; N];
        let mut weights = [0.0; N];
        for i in 0..N.div_ceil(2) {
            let mirror = N - 1 - i;
            let root = if i == mirror {
                0.0
            } else {
                let seed = (core::f64::consts::PI * (i as f64 + 0.75) / (N as f64 + 0.5)).cos();
                legendre_root(N, seed)?
            };
            let (_, derivative) = legendre(N, root);
            let weight = 2.0 / ((1.0 - root) * (1.0 + root) * derivative * derivative);
            if !weight.is_finite() || weight <= 0.0 || (i > 0 && -root <= nodes[i - 1]) {
                return Err(QuadratureError::RuleConstruction);
            }
            nodes[i] = -root;
            nodes[mirror] = root;
            weights[i] = weight;
            weights[mirror] = weight;
        }
        Ok(Self { nodes, weights })
    }

    /// Canonical nodes in ascending order.
    pub fn nodes(&self) -> &[f64; N] {
        &self.nodes
    }

    /// Canonical weights, with sum approximately two.
    pub fn weights(&self) -> &[f64; N] {
        &self.weights
    }

    /// Integrate over finite bounds using the cached rule.
    ///
    /// The result uses the units of `T × X` via [`IntegrateWith`].
    /// Reversing the bounds negates the result. Equal bounds return zero
    /// without sampling. At machine-scale widths, mapped nodes can round
    /// to the same coordinate or to an endpoint. Invalid bounds and
    /// non-finite samples, unsupported sample ranges, and unrepresentable
    /// estimates return an error.
    pub fn integrate<T, X>(
        &self,
        start: X,
        end: X,
        mut f: impl FnMut(X) -> T,
    ) -> Result<T::Integral, QuadratureError>
    where
        T: ChebyScalar + IntegrateWith<X>,
        T::Integral: ChebyScalar,
        X: ChebyTime,
    {
        let sign = orientation(start, end)?;
        if start == end {
            return Ok(T::Integral::zero());
        }
        let interval = if sign > 0.0 {
            Interval::new(start, end)
        } else {
            Interval::new(end, start)
        };
        let mut samples = [T::zero(); N];
        for (&node, sample) in self.nodes.iter().zip(&mut samples) {
            *sample = f(interval.node(node));
            if !sample.magnitude().is_finite() {
                return Err(QuadratureError::NonFiniteIntegrand);
            }
        }
        let restore = normalize_samples(&mut samples)?;
        let mut mean = Sum::new();
        for (sample, &weight) in samples.into_iter().zip(&self.weights) {
            mean.add(sample * (0.5 * weight));
        }
        let mean = mean.value();
        let value = interval.scale(mean, restore) * sign;
        if !value.magnitude().is_finite() || (value.magnitude() == 0.0 && mean.magnitude() > 0.0) {
            return Err(QuadratureError::NonFiniteEstimate);
        }
        Ok(value)
    }

    /// Integrate over an existing Chebyshev domain, using its endpoints.
    pub fn integrate_domain<T, X>(
        &self,
        domain: Domain<X>,
        f: impl FnMut(X) -> T,
    ) -> Result<T::Integral, QuadratureError>
    where
        T: ChebyScalar + IntegrateWith<X>,
        T::Integral: ChebyScalar,
        X: ChebyTime,
    {
        self.integrate(domain.start(), domain.end(), f)
    }
}

fn legendre_root(order: usize, mut root: f64) -> Result<f64, QuadratureError> {
    for _ in 0..32 {
        let (p, derivative) = legendre(order, root);
        let step = p / derivative;
        root -= step;
        if !(0.0..1.0).contains(&root) {
            break;
        }
        if step.abs() <= 2.0 * f64::EPSILON {
            return Ok(root);
        }
    }
    Err(QuadratureError::RuleConstruction)
}

fn legendre(order: usize, x: f64) -> (f64, f64) {
    let (mut previous, mut current) = (1.0, x);
    for k in 2..=order {
        let k = k as f64;
        (previous, current) = (
            current,
            ((2.0 * k - 1.0) * x * current - (k - 1.0) * previous) / k,
        );
    }
    let derivative = order as f64 * (previous - x * current) / ((1.0 - x) * (1.0 + x));
    (current, derivative)
}
