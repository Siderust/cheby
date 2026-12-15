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
    /// An endpoint is non-finite or the endpoints are incomparable.
    /// Finite reversed bounds are valid and negate the integral.
    InvalidInterval,
    /// A breakpoint is non-finite, outside the interval, or out of sequence.
    InvalidBreakpoint,
    /// Tolerances must be finite and nonnegative, with at least one positive.
    InvalidTolerance,
    /// The callback returned a non-finite value.
    NonFiniteIntegrand,
    /// Quadrature arithmetic produced a non-finite value or could not
    /// retain a nonzero magnitude at the available precision.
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
            Self::NonFiniteEstimate => "unrepresentable quadrature estimate",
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

    fn scale<T>(self, mean: T, restore: f64) -> T::Integral
    where
        T: IntegrateWith<X>,
        T::Integral: ChebyScalar,
    {
        // Move the inverse sample scaling onto the width when that
        // operation is exact. This avoids overflow of a boosted mean and
        // avoids underflow of a reduced mean before restoring its scale.
        let restore = if self.doubled { restore * 2.0 } else { restore };
        let width = self.width * restore;
        if width.is_finite() && width * (1.0 / restore) == self.width {
            mean.scale_integral(width)
        } else {
            mean.scale_integral(self.width) * restore
        }
    }
}

// Keep enough headroom above the normal range for small weights and
// the roundoff floor. Use a power of two so scaling preserves significands.
const SMALL: f64 = f64::MIN_POSITIVE * (1_u128 << 64) as f64;

fn normalize_samples<T: ChebyScalar>(samples: &mut [T]) -> Result<f64, QuadratureError> {
    let mut smallest = f64::INFINITY;
    let mut largest = 0.0_f64;
    for sample in samples.iter() {
        let magnitude = sample.magnitude();
        if magnitude > 0.0 {
            smallest = smallest.min(magnitude);
            largest = largest.max(magnitude);
        }
    }

    let factor = if smallest < SMALL {
        // Lift subnormals into the normal range before reading the
        // exponent. Use only the shift needed to reach SMALL.
        let lifted = smallest * (1_u128 << 64) as f64;
        let shift = (SMALL.to_bits() >> 52) + 64 - (lifted.to_bits() >> 52);
        let factor = f64::from_bits((1023 + shift) << 52);
        if largest > (f64::MAX * 0.25) / factor {
            return Err(QuadratureError::NonFiniteEstimate);
        }
        factor
    } else if largest > f64::MAX * 0.25 {
        0.25
    } else {
        1.0
    };
    if smallest * factor < SMALL {
        return Err(QuadratureError::NonFiniteEstimate);
    }
    if factor != 1.0 {
        for sample in samples {
            *sample = *sample * factor;
        }
    }
    Ok(1.0 / factor)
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
