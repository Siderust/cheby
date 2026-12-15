//! Finite-interval numerical integration.
//!
//! Use [Gauss–Legendre](gauss_legendre) for repeated unweighted integrals
//! with a known rule order, or [adaptive Gauss–Kronrod](adaptive) when the
//! order and subintervals needed for a tolerance are unknown. Use
//! [Clenshaw–Curtis](clenshaw_curtis) for unweighted integration on
//! Chebyshev–Lobatto nodes, including the endpoints. [Gauss–Chebyshev](gauss_chebyshev)
//! instead integrates with the weight `1/√(1−x²)` on `[-1, 1]`.
//!
//! Enable the `quadrature` feature. All four methods support `no_std`
//! without `alloc`.

pub mod adaptive;
pub mod clenshaw_curtis;
pub mod gauss_chebyshev;
pub mod gauss_legendre;

use crate::approximation::chebyshev::{ChebyScalar, ChebyTime, IntegrateWith};

/// A quadrature operation could not produce its requested result.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
#[non_exhaustive]
pub enum QuadratureError {
    /// The fixed rule order is outside the supported range.
    InvalidOrder,
    /// The Legendre root iteration failed to construct a valid rule.
    RuleConstruction,
    /// An endpoint is non-finite or the bounds are unordered.
    InvalidInterval,
    /// A breakpoint is non-finite, outside the interval, or out of sequence.
    InvalidBreakpoint,
    /// Tolerances must be finite and nonnegative, with at least one positive.
    InvalidTolerance,
    /// The callback returned a non-finite value.
    NonFiniteIntegrand,
    /// Quadrature arithmetic produced a non-finite value.
    NonFiniteEstimate,
    /// The remaining evaluation budget cannot complete the next operation.
    EvaluationLimit,
    /// The configured cap on adaptive bisections was reached.
    SubdivisionLimit,
    /// The workspace cannot hold the next active partition.
    WorkspaceLimit,
    /// Floating-point spacing prevents further useful subdivision.
    ResolutionLimit,
}

impl core::fmt::Display for QuadratureError {
    fn fmt(&self, f: &mut core::fmt::Formatter<'_>) -> core::fmt::Result {
        f.write_str(match self {
            Self::InvalidOrder => "unsupported quadrature order",
            Self::RuleConstruction => "quadrature rule construction failed",
            Self::InvalidInterval => "invalid quadrature interval",
            Self::InvalidBreakpoint => "invalid or unordered quadrature breakpoint",
            Self::InvalidTolerance => "invalid quadrature tolerance",
            Self::NonFiniteIntegrand => "non-finite integrand sample",
            Self::NonFiniteEstimate => "non-finite quadrature estimate",
            Self::EvaluationLimit => "quadrature evaluation limit reached",
            Self::SubdivisionLimit => "quadrature subdivision limit reached",
            Self::WorkspaceLimit => "quadrature workspace capacity reached",
            Self::ResolutionLimit => "quadrature interval resolution reached",
        })
    }
}

impl core::error::Error for QuadratureError {}

#[derive(Clone, Copy)]
struct Interval<X> {
    lo: X,
    hi: X,
    // Use the full width when possible, preserving subnormal widths.
    width: X,
    doubled: bool,
}

impl<X: ChebyTime> Interval<X> {
    fn new(lo: X, hi: X) -> Self {
        let width = hi - lo;
        let doubled = !width.is_finite();
        let width = if doubled { hi * 0.5 - lo * 0.5 } else { width };
        Self {
            lo,
            hi,
            width,
            doubled,
        }
    }

    fn node(self, canonical: f64) -> X {
        // Work from the nearer endpoint to avoid cancellation near that end.
        let factor = if self.doubled { 1.0 } else { 0.5 };
        let offset = self.width * ((1.0 - canonical.abs()) * factor);
        if canonical <= 0.0 {
            self.lo + offset
        } else {
            self.hi - offset
        }
    }

    fn midpoint(self) -> Option<X> {
        let mid = self.node(0.0);
        (self.lo < mid && mid < self.hi).then_some(mid)
    }

    fn scale<T>(self, mean: T) -> T::Integral
    where
        T: IntegrateWith<X>,
        T::Integral: ChebyScalar,
    {
        let result = mean.scale_integral(self.width);
        if self.doubled {
            result * 2.0
        } else {
            result
        }
    }
}

fn orientation<X: ChebyTime>(start: X, end: X) -> Result<f64, QuadratureError> {
    if !start.is_finite() || !end.is_finite() {
        return Err(QuadratureError::InvalidInterval);
    }
    match start.partial_cmp(&end) {
        Some(core::cmp::Ordering::Greater) => Ok(-1.0),
        Some(_) => Ok(1.0),
        None => Err(QuadratureError::InvalidInterval),
    }
}

// Neumaier summation retains small terms even if a later contribution
// cancels the running sum.
struct Sum<T> {
    total: T,
    correction: T,
}

impl<T: ChebyScalar> Sum<T> {
    fn new() -> Self {
        Self {
            total: T::zero(),
            correction: T::zero(),
        }
    }

    fn add(&mut self, value: T) {
        let next = self.total + value;
        let residual = if self.total.magnitude() >= value.magnitude() {
            (self.total - next) + value
        } else {
            (value - next) + self.total
        };
        self.correction = self.correction + residual;
        self.total = next;
    }

    fn value(self) -> T {
        self.total + self.correction
    }
}
