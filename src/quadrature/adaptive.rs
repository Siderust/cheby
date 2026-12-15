//! Globally adaptive, unweighted integration on finite intervals.
//!
//! The 15-point Kronrod rule shares seven samples with a Gauss–Legendre rule.
//! Both use unit weight and interior nodes mapped from `[-1, 1]`. Their
//! polynomial exactness degrees are 23 and 13 respectively, in exact
//! arithmetic.
//! The embedded discrepancy is scaled by the estimated mean absolute
//! deviation, with a roundoff floor based on the integrated absolute
//! magnitude. See [QUADPACK's DQK15](https://www.netlib.org/quadpack/dqk15.f).
//! The resulting absolute error is a heuristic. Narrow peaks or oscillations
//! between sampled nodes can make it underestimate the true error. Supply
//! breakpoints for known discontinuities or localized features. Singular
//! integrands and unresolved oscillations have no convergence guarantee.
//!
//! The workspace estimates every initial panel, then bisects the refinable
//! panel with the largest estimated error. All panels share one tolerance
//! test on the summed errors and signed integral. This is important for
//! cancellation between pieces. With P active panels each iteration scans
//! O(P) storage and takes 30 new evaluations. No allocation, recursion or
//! `std` is required. Choose workspace capacity for the expected number of
//! initial panels plus bisections.
//!
//! ```
//! use sinum::quadrature::adaptive::{AdaptiveOptions, AdaptiveWorkspace};
//!
//! let mut workspace = AdaptiveWorkspace::<_, _, 32>::new();
//! let result = workspace.integrate(
//!     0.0, 1.0, AdaptiveOptions::new(1e-12, 1e-10), f64::exp,
//! )?;
//! assert!((result.value - (core::f64::consts::E - 1.0)).abs() < 1e-12);
//! # Ok::<(), sinum::quadrature::adaptive::AdaptiveFailure<f64>>(())
//! ```

use super::{normalize_samples, orientation, Interval, QuadratureError, Sum};
use crate::approximation::chebyshev::{ChebyScalar, ChebyTime, IntegrateWith};
use qtty::Real;

const SAMPLES: usize = 15;

// DQK15 nonnegative abscissae and weights, rounded to binary64.
const NODES: [f64; 8] = [
    0.991_455_371_120_812_6,
    0.949_107_912_342_758_5,
    0.864_864_423_359_769_1,
    0.741_531_185_599_394_5,
    0.586_087_235_467_691_1,
    0.405_845_151_377_397_2,
    0.207_784_955_007_898_48,
    0.0,
];
const KRONROD: [f64; 8] = [
    0.022_935_322_010_529_224,
    0.063_092_092_629_978_55,
    0.104_790_010_322_250_18,
    0.140_653_259_715_525_92,
    0.169_004_726_639_267_9,
    0.190_350_578_064_785_42,
    0.204_432_940_075_298_89,
    0.209_482_141_084_727_82,
];
const GAUSS: [f64; 4] = [
    0.129_484_966_168_869_7,
    0.279_705_391_489_276_64,
    0.381_830_050_505_118_9,
    0.417_959_183_673_469_4,
];

/// Global tolerance and work limits for all panels in one invocation.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct AdaptiveOptions<R> {
    /// Nonnegative absolute tolerance in the integral's result units.
    pub abs_tolerance: R,
    /// Nonnegative, dimensionless relative tolerance.
    pub rel_tolerance: f64,
    /// Maximum callback invocations, including initial panels.
    pub max_evaluations: usize,
    /// Maximum completed bisections after initializing the partition.
    pub max_subdivisions: usize,
}

impl<R> AdaptiveOptions<R> {
    /// Set tolerances with limits of 10,000 evaluations and 256 bisections.
    /// Tolerances are validated when integration begins. The finite work
    /// defaults allow repeated refinement while bounding callback cost.
    /// Workspace capacity can impose an earlier limit.
    pub const fn new(abs_tolerance: R, rel_tolerance: f64) -> Self {
        Self {
            abs_tolerance,
            rel_tolerance,
            max_evaluations: 10_000,
            max_subdivisions: 256,
        }
    }
}

/// A complete partition's estimate, returned in `Ok` only on convergence.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct AdaptiveEstimate<R> {
    /// Signed estimate in the integral's result units.
    pub value: R,
    /// Sum of nonnegative panel error estimates in the same units as `value`.
    pub abs_error: R,
    /// Number of callback invocations used to compute this estimate.
    pub evaluations: usize,
    /// Number of completed bisections used to compute this estimate.
    pub subdivisions: usize,
}

/// Failure to obtain a converged integral.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct AdaptiveFailure<R> {
    /// Reason for termination.
    pub reason: QuadratureError,
    /// Total callback invocations, including any failed refinement.
    pub evaluations: usize,
    /// Most recent finite estimate covering the whole domain, when available.
    pub partial: Option<AdaptiveEstimate<R>>,
}

impl<R> core::fmt::Display for AdaptiveFailure<R> {
    fn fmt(&self, f: &mut core::fmt::Formatter<'_>) -> core::fmt::Result {
        write!(f, "{} after {} evaluations", self.reason, self.evaluations)
    }
}

impl<R: core::fmt::Debug> core::error::Error for AdaptiveFailure<R> {
    fn source(&self) -> Option<&(dyn core::error::Error + 'static)> {
        Some(&self.reason)
    }
}

#[derive(Clone, Copy)]
struct Panel<X, R> {
    interval: Interval<X>,
    value: R,
    error: R,
}

/// Reusable storage for at most `N` active panels, including initial splits.
pub struct AdaptiveWorkspace<X, R, const N: usize> {
    panels: [Option<Panel<X, R>>; N],
}

impl<X, R, const N: usize> Default for AdaptiveWorkspace<X, R, N> {
    fn default() -> Self {
        Self::new()
    }
}

impl<X, R, const N: usize> AdaptiveWorkspace<X, R, N> {
    /// Create an empty, allocation-free workspace.
    pub const fn new() -> Self {
        Self {
            panels: [const { None }; N],
        }
    }
}

impl<X: ChebyTime, R: ChebyScalar + PartialOrd, const N: usize> AdaptiveWorkspace<X, R, N> {
    /// Adaptively integrate over one interval. See [Self::integrate_split].
    pub fn integrate<T>(
        &mut self,
        start: X,
        end: X,
        options: AdaptiveOptions<R>,
        f: impl FnMut(X) -> T,
    ) -> Result<AdaptiveEstimate<R>, AdaptiveFailure<R>>
    where
        T: ChebyScalar + PartialOrd + IntegrateWith<X, Integral = R>,
    {
        self.integrate_split(start, end, &[], options, f)
    }

    /// Adaptively integrate with strictly interior breakpoints in traversal order.
    ///
    /// Reversing the bounds and breakpoint order negates the integral and
    /// preserves the absolute error. Equal bounds with no breakpoints return
    /// zero without evaluations. Callbacks should return a consistent value
    /// for each coordinate. Sampling order is unspecified.
    ///
    /// Convergence requires `abs_error <= max(abs_tolerance,
    /// rel_tolerance * magnitude(value))`. The two sides are compared in
    /// the stored units of `R`, which is the integrand type multiplied by
    /// `X` through [`IntegrateWith`]. Limits and tolerances apply globally.
    /// Invalid inputs, non-finite arithmetic or samples, insufficient
    /// resources, and unavailable representable midpoints return an error.
    /// Samples are rescaled before weighting at extreme magnitudes. An
    /// unsupported sample range or a nonzero panel whose value and error both
    /// round to zero returns [`QuadratureError::NonFiniteEstimate`].
    /// The error estimate can round to zero for a representable subnormal
    /// integral.
    ///
    /// An absolute tolerance in integrand units is a type error.
    ///
    /// ```compile_fail
    /// use qtty::{Kilometer, Second};
    /// use sinum::quadrature::adaptive::{AdaptiveOptions, AdaptiveWorkspace};
    /// type Velocity = qtty::velocity::Velocity<qtty::unit::Kilometer, qtty::unit::Second>;
    /// let mut workspace = AdaptiveWorkspace::<Second, Kilometer, 16>::new();
    /// let wrong_tolerance = AdaptiveOptions::new(Velocity::new(1e-9), 0.0);
    /// let _ = workspace.integrate(Second::new(0.0), Second::new(1.0),
    ///     wrong_tolerance, |_| Velocity::new(1.0));
    /// ```
    pub fn integrate_split<T>(
        &mut self,
        start: X,
        end: X,
        breakpoints: &[X],
        options: AdaptiveOptions<R>,
        mut f: impl FnMut(X) -> T,
    ) -> Result<AdaptiveEstimate<R>, AdaptiveFailure<R>>
    where
        T: ChebyScalar + PartialOrd + IntegrateWith<X, Integral = R>,
    {
        let mut progress = Progress {
            evaluations: 0,
            partial: None,
        };
        self.run(start, end, breakpoints, options, &mut f, &mut progress)
            .map_err(|reason| AdaptiveFailure {
                reason,
                evaluations: progress.evaluations,
                partial: progress.partial,
            })
    }

    fn run<T>(
        &mut self,
        start: X,
        end: X,
        breakpoints: &[X],
        options: AdaptiveOptions<R>,
        f: &mut impl FnMut(X) -> T,
        progress: &mut Progress<R>,
    ) -> Result<AdaptiveEstimate<R>, QuadratureError>
    where
        T: ChebyScalar + PartialOrd + IntegrateWith<X, Integral = R>,
    {
        let sign = orientation(start, end)?;
        let absolute = options.abs_tolerance;
        let relative = options.rel_tolerance;
        if !absolute.magnitude().is_finite()
            || absolute < R::zero()
            || !relative.is_finite()
            || relative < 0.0
            || (absolute == R::zero() && relative == 0.0)
        {
            return Err(QuadratureError::InvalidTolerance);
        }
        let mut last = start;
        for &point in breakpoints {
            let ordered = if sign > 0.0 {
                last < point && point < end
            } else {
                end < point && point < last
            };
            if !point.is_finite() || !ordered {
                return Err(QuadratureError::InvalidBreakpoint);
            }
            last = point;
        }
        if start == end {
            return Ok(AdaptiveEstimate {
                value: R::zero(),
                abs_error: R::zero(),
                evaluations: 0,
                subdivisions: 0,
            });
        }

        let mut count = breakpoints.len() + 1;
        if count > N {
            return Err(QuadratureError::WorkspaceLimit);
        }
        if count > options.max_evaluations / SAMPLES {
            return Err(QuadratureError::EvaluationLimit);
        }

        // Always traverse in increasing order for consistent reversed estimates.
        let (lo, hi) = if sign > 0.0 {
            (start, end)
        } else {
            (end, start)
        };
        let mut left = lo;
        for index in 0..count {
            let right = if index == breakpoints.len() {
                hi
            } else if sign > 0.0 {
                breakpoints[index]
            } else {
                breakpoints[breakpoints.len() - 1 - index]
            };
            self.panels[index] = Some(evaluate(
                Interval::new(left, right),
                f,
                &mut progress.evaluations,
            )?);
            left = right;
        }

        for subdivisions in 0..=options.max_subdivisions {
            let mut value = Sum::new();
            let mut error = Sum::new();
            let mut worst = None;
            let mut worst_error = -1.0;
            for (index, panel) in self.panels[..count].iter().enumerate() {
                let panel = panel.expect("active panel");
                value.add(panel.value);
                error.add(panel.error);
                if panel.error.magnitude() > worst_error {
                    if let Some(children) = split(panel.interval) {
                        worst = Some((index, children));
                        worst_error = panel.error.magnitude();
                    }
                }
            }

            let estimate = AdaptiveEstimate {
                value: value.value() * sign,
                abs_error: error.value(),
                evaluations: progress.evaluations,
                subdivisions,
            };
            if !estimate.value.magnitude().is_finite()
                || !estimate.abs_error.magnitude().is_finite()
            {
                return Err(QuadratureError::NonFiniteEstimate);
            }
            let tolerance = absolute
                .magnitude()
                .max(relative * estimate.value.magnitude());
            if estimate.abs_error.magnitude() <= tolerance {
                return Ok(estimate);
            }
            progress.partial = Some(estimate);

            let (index, (left, right)) = worst.ok_or(QuadratureError::ResolutionLimit)?;
            if subdivisions == options.max_subdivisions {
                return Err(QuadratureError::SubdivisionLimit);
            }
            if options.max_evaluations - progress.evaluations < 2 * SAMPLES {
                return Err(QuadratureError::EvaluationLimit);
            }
            if count == N {
                return Err(QuadratureError::WorkspaceLimit);
            }
            let left = evaluate(left, f, &mut progress.evaluations)?;
            let right = evaluate(right, f, &mut progress.evaluations)?;
            self.panels[index] = Some(left);
            self.panels[count] = Some(right);
            count += 1;
        }
        unreachable!("last iteration terminates at the subdivision limit")
    }
}

struct Progress<R> {
    evaluations: usize,
    partial: Option<AdaptiveEstimate<R>>,
}

fn split<X: ChebyTime>(interval: Interval<X>) -> Option<(Interval<X>, Interval<X>)> {
    let mid = interval.midpoint()?;
    let left = Interval::new(interval.lo, mid);
    let right = Interval::new(mid, interval.hi);
    left.midpoint()?;
    right.midpoint()?;
    Some((left, right))
}

fn absolute<T: ChebyScalar + PartialOrd>(value: T) -> T {
    if value < T::zero() {
        value * -1.0
    } else {
        value
    }
}

fn evaluate<T, X, R>(
    interval: Interval<X>,
    f: &mut impl FnMut(X) -> T,
    evaluations: &mut usize,
) -> Result<Panel<X, R>, QuadratureError>
where
    T: ChebyScalar + PartialOrd + IntegrateWith<X, Integral = R>,
    X: ChebyTime,
    R: ChebyScalar,
{
    let mid = interval
        .midpoint()
        .ok_or(QuadratureError::ResolutionLimit)?;
    let mut sample = |x| {
        *evaluations += 1;
        let value = f(x);
        if value.magnitude().is_finite() {
            Ok(value)
        } else {
            Err(QuadratureError::NonFiniteIntegrand)
        }
    };

    let mut samples = [T::zero(); SAMPLES];
    samples[0] = sample(mid)?;
    for (i, &node) in NODES[..7].iter().enumerate() {
        samples[2 * i + 1] = sample(interval.node(-node))?;
        samples[2 * i + 2] = sample(interval.node(node))?;
    }
    let restore = normalize_samples(&mut samples)?;

    let weights = core::iter::once(KRONROD[7])
        .chain(KRONROD[..7].iter().flat_map(|&weight| [weight, weight]))
        .map(|weight| weight * 0.5);
    let mut gauss = Sum::new();
    gauss.add(samples[0] * (GAUSS[3] * 0.5));
    for (i, &weight) in GAUSS[..3].iter().enumerate() {
        gauss.add(samples[4 * i + 3] * (weight * 0.5));
        gauss.add(samples[4 * i + 4] * (weight * 0.5));
    }

    let mut kronrod = Sum::new();
    let mut abs_mean = Sum::new();
    for (&value, weight) in samples.iter().zip(weights.clone()) {
        kronrod.add(value * weight);
        abs_mean.add(absolute(value) * weight);
    }
    let mean = kronrod.value();
    let mut deviation = Sum::new();
    for (value, weight) in samples.into_iter().zip(weights) {
        deviation.add(absolute(value * weight - mean * weight));
    }
    let delta = absolute(mean * 0.5 - gauss.value() * 0.5);
    let spread = deviation.value();
    let weighted_error = if spread.magnitude() > 0.0 && delta.magnitude() > 0.0 {
        let ratio = (delta.magnitude() / spread.magnitude() * 400.0).min(1.0);
        spread * (ratio * Real::sqrt(ratio))
    } else {
        delta * 2.0
    };

    let value = interval.scale(mean, restore);
    let integrated_error = interval.scale(weighted_error, restore);
    let abs_mean = abs_mean.value();
    let floor = interval.scale(abs_mean * (50.0 * f64::EPSILON), restore);
    let error = if floor.magnitude() > integrated_error.magnitude() {
        floor
    } else {
        integrated_error
    };
    if !value.magnitude().is_finite()
        || !integrated_error.magnitude().is_finite()
        || !floor.magnitude().is_finite()
        || (value.magnitude() == 0.0 && error.magnitude() == 0.0 && abs_mean.magnitude() > 0.0)
    {
        return Err(QuadratureError::NonFiniteEstimate);
    }
    Ok(Panel {
        interval,
        value,
        error,
    })
}
