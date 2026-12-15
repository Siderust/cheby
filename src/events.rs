// SPDX-License-Identifier: AGPL-3.0-only
// Copyright (C) 2026 Vallés Puig, Ramon

//! Fixed-step scalar event detection with bracketed boundary refinement.
//!
//! The activity predicate is the selected [ActiveSign] of the scalar signal.
//! Both signed zeros are active. A window is a positive-width part of an
//! active run in the closed query domain. The scanner samples both domain
//! endpoints. On a singleton domain it evaluates once and emits nothing.
//!
//! # Boundary accuracy
//!
//! Opposite activity states start a strictly ordered bracket. Bisection keeps
//! one sample of each state and returns the active endpoint. If the bracket
//! contains a single predicate switch, the returned coordinate is on the
//! active side and its coordinate error is at most the exact final bracket
//! width, bounded by the initial width and the requested tolerance. A boundary
//! clipped by the domain has zero coordinate error relative to that domain.
//! With multiple switches in the initial bracket, refinement encloses some
//! boundary between the final opposite states. The tolerance supplies no
//! bound relative to a particular switch in the initial bracket.
//!
//! The width comparison accounts for rounding of subtraction, including when
//! the rounded result equals the limit. It assumes binary round-to-nearest
//! arithmetic with gradual underflow. Overflow exceeds any finite limit.
//! Rounded midpoints must make strict interior progress. If a midpoint
//! rounds to an endpoint above the tolerance, refinement reports stagnation.
//!
//! A predicate boundary can be a sign-changing root (including odd repeated
//! roots), a zero plateau edge, or a discontinuous jump with no scalar root.
//! An even repeated root that leaves the predicate unchanged creates no
//! boundary. An isolated active contact, such as a zero in an otherwise
//! inactive region, has zero width and is outside the conditional window
//! model. Neither a small function residual nor a narrow bracket bounds error
//! relative to a different underlying model. The evaluation contract requires
//! the correct activity state at every queried coordinate. Numerical
//! uncertainty is acceptable only when it preserves that state, including
//! the treatment of zero. Model error needs separate sign or conditioning
//! evidence. Evaluations may occur out of order. The scanner neither rechecks
//! inconsistent callbacks nor independently verifies signs.
//!
//! # Detection limits
//!
//! [scan_windows] and [the collecting interface](#collecting) are best effort
//! unless a conditional entry point is used. A successful best-effort search
//! has processed its samples and brackets. A short active run or oscillation
//! can still be missed, regardless of refinement tolerance. An unresolved
//! inactive gap can join distinct active runs, or even connect two sampled
//! isolated tangencies into a false window. An unsampled isolated contact
//! leaves no record. If two inward estimates coincide, best effort drops the
//! collapsed window.
//!
//! # Conditional completeness and soundness
//!
//! [scan_windows_conditionally] takes caller-supplied lower bounds on the
//! widths of **all** maximal active and inactive runs after clipping to the
//! query domain. A run is a maximal interval with constant activity, and its
//! width is the difference of its supremum and infimum regardless of endpoint
//! ownership. Singleton runs (including endpoint-only contacts and isolated
//! holes) violate the positive-width assumptions. A singleton query is
//! handled separately because it has no positive-width events.
//!
//! The scanner checks that every actual gap between adjacent scan coordinates
//! is **strictly** smaller than both lower bounds. A requested increment is
//! insufficient evidence because advancing or clipping can change the gap.
//! Every run then has an interior scan sample. If two transitions could fit
//! between adjacent samples, the intervening run would have width at most
//! that gap, contradicting its lower bound. Thus opposite samples isolate one
//! switch and consecutive active samples belong to the same run.
//!
//! A completed conditional scan returns one window for every active run
//! (completeness). Each returned closed window lies entirely within its own
//! active run, including for discontinuities and open run boundaries
//! (soundness). Its two inward boundary errors satisfy the bounds above.
//! When refinement collapses a window the conditional search fails explicitly.
//! A sufficient condition to avoid collapse is that twice the tolerance is
//! strictly smaller than the minimum active width, since each side can lose
//! at most one tolerance. A looser tolerance can still succeed if every window
//! stays positive in width.
//!
//! These conclusions depend on the caller's run-width and evaluator assumptions.
//! A successful conditional scan supplies no independent evidence for them.
//! Certified detection would require independent evidence over the full domain,
//! such as validated enclosures combined with transition isolation. A bound on
//! signal variation alone need not exclude short near-zero excursions. This
//! module has no certified mode.
//!
//! # Cost and representations
//!
//! Both modes use constant auxiliary space and one evaluation per scan sample.
//! Detected transitions reuse both endpoint values and add up to one evaluation
//! per bisection. With exact arithmetic a bracket of width `w > tolerance`
//! needs at most `ceil(log2(w / tolerance))` midpoint evaluations. Floating-point
//! runs obey the configured evaluation and refinement budgets. Conditional
//! detection adds constant arithmetic per sample gap and no evaluator calls.
//!
//! Coordinates and values may use independent types. Built-in implementations
//! support `f32`, `f64`, and [Quantity] with either representation, with
//! steps, minimum widths and tolerances in the coordinate type. For affine
//! instants with a separate increment type, scan offsets from an origin and
//! map the windows back at the application boundary.
//!
//! Integer and exact-rational coordinates have different midpoint or overflow
//! behavior and are outside the built-in contract. The value-side trait only
//! requires finite, ordered sign comparisons.
//!
//! ## Collecting
//!
//! With the `alloc` feature, `find_windows` and `find_windows_conditionally`
//! collect the corresponding stream and store one record per window.
//!
//! ```
//! use core::convert::Infallible;
//! use sinum::events::{scan_windows, ActiveSign, SearchOptions, Window};
//!
//! let mut found = None;
//! scan_windows(
//!     0.0..=2.0,
//!     ActiveSign::NonNegative,
//!     SearchOptions::new(0.25, 1e-8),
//!     |x| Ok::<_, Infallible>(x - 1.0),
//!     |window| found = Some(window),
//! ).unwrap();
//! assert_eq!(found, Some(Window { start: 1.0, end: 2.0 }));
//! ```
//!
//! Steps and tolerances use the same units as the domain.
//!
//! ```compile_fail,E0308
//! use core::convert::Infallible;
//! use qtty::{Meter, Second};
//! use sinum::events::{scan_windows, ActiveSign, SearchOptions};
//!
//! scan_windows(
//!     Second::new(0.0)..=Second::new(2.0),
//!     ActiveSign::NonNegative,
//!     SearchOptions::new(Second::new(0.25), Meter::new(0.001)),
//!     |_| Ok::<_, Infallible>(Meter::new(1.0)),
//!     |_| {},
//! ).unwrap();
//! ```

use core::cmp::Ordering;
use core::fmt;
use core::ops::{Add, RangeInclusive, Sub};

use qtty::{Quantity, Real, Unit};

/// A finite, ordered scalar value that can be compared to zero.
///
/// All finite values must be totally ordered. Each implementation defines
/// zero in its own representation and units.
pub trait EventValue: Copy + PartialOrd {
    /// The zero of this value type.
    fn zero() -> Self;

    /// Whether this value can participate in sign comparisons.
    fn is_finite(self) -> bool;
}

/// An event coordinate with same-type differences and an overflow-safe midpoint.
///
/// Finite coordinates and increments must share an ordered linear scale.
/// Addition and subtraction must use binary round-to-nearest semantics,
/// with gradual underflow and signed overflow. Built-in implementations use
/// `f32`, `f64`, and Qtty quantities with either representation.
pub trait EventCoordinate: EventValue + Add<Output = Self> + Sub<Output = Self> {
    /// The rounded midpoint of two finite coordinates, without overflow.
    fn midpoint(self, other: Self) -> Self;
}

macro_rules! float_coordinate {
    ($float:ty) => {
        impl EventValue for $float {
            fn zero() -> Self {
                0.0
            }

            fn is_finite(self) -> bool {
                <$float>::is_finite(self)
            }
        }

        impl EventCoordinate for $float {
            fn midpoint(self, other: Self) -> Self {
                <$float>::midpoint(self, other)
            }
        }
    };
}

float_coordinate!(f32);
float_coordinate!(f64);

impl<U: Unit, S: Real> EventValue for Quantity<U, S> {
    fn zero() -> Self {
        Quantity::zero()
    }

    fn is_finite(self) -> bool {
        Quantity::is_finite(self)
    }
}

impl<U: Unit, S: Real> EventCoordinate for Quantity<U, S> {
    fn midpoint(self, other: Self) -> Self {
        self.mean(other)
    }
}

/// Determines which function values are active.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum ActiveSign {
    /// A finite value greater than or equal to zero is active.
    NonNegative,
    /// A finite value less than or equal to zero is active.
    NonPositive,
}

impl ActiveSign {
    fn contains<Y: EventValue>(self, value: Y) -> bool {
        match self {
            Self::NonNegative => value >= Y::zero(),
            Self::NonPositive => value <= Y::zero(),
        }
    }
}

/// Configuration for fixed-step window search over coordinates of type X.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct SearchOptions<X> {
    /// Positive, finite scan increment in domain units. The last step is
    /// clipped to the domain end.
    pub step: X,
    /// Positive, finite maximum exact refined bracket width in domain units.
    pub boundary_tolerance: X,
    /// Maximum total function calls, including both scan and refinement.
    pub max_evaluations: usize,
    /// Maximum midpoint evaluations for each transition bracket.
    ///
    /// Zero accepts brackets already within tolerance.
    pub max_refinements: usize,
}

impl<X> SearchOptions<X> {
    /// Set the scan increment and bracket width with default resource limits.
    ///
    /// The defaults allow 1,000,000 total evaluations and 128 midpoint
    /// evaluations per transition. These bound work and can be changed
    /// independently of the scientific tolerances.
    pub const fn new(step: X, boundary_tolerance: X) -> Self {
        Self {
            step,
            boundary_tolerance,
            max_evaluations: 1_000_000,
            max_refinements: 128,
        }
    }
}

/// Caller-supplied lower bounds on run widths in the closed query domain.
///
/// Both bounds must be finite and positive. See the [conditional contract](
/// self#conditional-completeness-and-soundness).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct MinimumRunWidths<X> {
    /// Lower bound on the width of every active run.
    pub active: X,
    /// Lower bound on the width of every inactive run.
    pub inactive: X,
}

/// Completion of a conditional search with its caller-supplied assumptions.
///
/// The whole search met its sampling, refinement and termination checks.
/// Completeness and soundness depend on the caller's assumptions. An
/// incomplete stream has no completion record.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct ConditionalCompletion<X> {
    minimum_widths: MinimumRunWidths<X>,
    boundary_tolerance: X,
}

impl<X: Copy> ConditionalCompletion<X> {
    /// Run-width assumptions used by the search.
    pub fn minimum_widths(&self) -> MinimumRunWidths<X> {
        self.minimum_widths
    }

    /// Maximum coordinate error of each refined boundary under the assumptions.
    pub fn boundary_tolerance(&self) -> X {
        self.boundary_tolerance
    }
}

/// A closed, positive-width estimate of an active interval.
///
/// Unresolved inactive gaps between samples can lie inside an emitted window.
/// See the [module's detection limits](self#detection-limits).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Window<X> {
    /// Included start coordinate.
    pub start: X,
    /// Included end coordinate.
    pub end: X,
}

/// A configuration, evaluation, or termination error from a window search.
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub enum SearchError<X, E> {
    /// The domain has non-finite endpoints or its end precedes its start.
    InvalidDomain,
    /// The scan step is non-finite or non-positive.
    InvalidStep,
    /// The boundary tolerance is non-finite or non-positive.
    InvalidBoundaryTolerance,
    /// The evaluation budget is zero.
    InvalidEvaluationLimit,
    /// A conditional width bound was non-positive or non-finite.
    InvalidMinimumRunWidth,
    /// An actual scan gap was at least the smaller declared run-width bound.
    InsufficientSampling {
        /// Lower sample coordinate.
        start: X,
        /// Upper sample coordinate.
        end: X,
        /// The gap was required to be strictly smaller than this width.
        minimum_width: X,
    },
    /// A sampled active run lost its positive width after inward refinement.
    CollapsedWindow(X),
    /// The function returned a failure at the given coordinate.
    Evaluation {
        /// Coordinate at which the callback failed.
        at: X,
        /// Error returned by the callback.
        source: E,
    },
    /// The function produced a non-finite value at this coordinate.
    NonFiniteValue(X),
    /// The search needed another evaluation at this coordinate.
    EvaluationLimit(X),
    /// The scan could not advance from this coordinate.
    ScanStalled(X),
    /// The transition bracket remained too wide after its refinement budget.
    RefinementLimit {
        /// Lower endpoint of the remaining bracket.
        start: X,
        /// Upper endpoint of the remaining bracket.
        end: X,
    },
    /// The transition bracket remained too wide with no interior midpoint.
    RefinementStalled {
        /// Lower endpoint of the remaining bracket.
        start: X,
        /// Upper endpoint of the remaining bracket.
        end: X,
    },
}

impl<X: fmt::Debug, E: fmt::Display> fmt::Display for SearchError<X, E> {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::InvalidDomain => f.write_str("expected finite, ordered domain endpoints"),
            Self::InvalidStep => f.write_str("expected a positive, finite search step"),
            Self::InvalidBoundaryTolerance => {
                f.write_str("expected a positive, finite boundary tolerance")
            }
            Self::InvalidEvaluationLimit => f.write_str("expected a nonzero evaluation limit"),
            Self::InvalidMinimumRunWidth => f.write_str("expected positive, finite run widths"),
            Self::InsufficientSampling {
                start,
                end,
                minimum_width,
            } => {
                write!(
                    f,
                    "sample gap [{start:?}, {end:?}] must be smaller than {minimum_width:?}"
                )
            }
            Self::CollapsedWindow(at) => write!(f, "active window collapsed at {at:?}"),
            Self::Evaluation { at, source } => write!(f, "evaluation failed at {at:?}: {source}"),
            Self::NonFiniteValue(at) => write!(f, "non-finite function value at {at:?}"),
            Self::EvaluationLimit(at) => write!(f, "evaluation budget exhausted before {at:?}"),
            Self::ScanStalled(at) => write!(f, "search step cannot advance from {at:?}"),
            Self::RefinementLimit { start, end } => {
                write!(f, "refinement budget exhausted in [{start:?}, {end:?}]")
            }
            Self::RefinementStalled { start, end } => {
                write!(
                    f,
                    "no representable refinement midpoint in [{start:?}, {end:?}]"
                )
            }
        }
    }
}

impl<X: fmt::Debug, E: core::error::Error + 'static> core::error::Error for SearchError<X, E> {
    fn source(&self) -> Option<&(dyn core::error::Error + 'static)> {
        match self {
            Self::Evaluation { source, .. } => Some(source),
            _ => None,
        }
    }
}

/// Scan a closed domain and emit estimated active windows in increasing order.
///
/// Consecutive active samples can span an unresolved inactive gap, including
/// the gap between isolated tangencies. A window is emitted only when its
/// estimated endpoints are distinct. See the [module's detection limits](self#detection-limits).
///
/// The scan starts at the lower endpoint, repeatedly adds the step, and
/// samples the upper endpoint exactly. Adjacent samples with different
/// activity states bracket a transition. Bisection preserves those states
/// and selects the active side of the final bracket as the boundary.
/// A finite singleton domain evaluates once and emits no window. The evaluator
/// must return consistent values at each coordinate. Calls during refinement
/// can occur out of coordinate order.
/// Completed windows passed to the sink before an error remain visible.
///
/// # Errors
///
/// Invalid configuration fails before either callback is invoked. Evaluation
/// errors, non-finite values, exhausted budgets, and numerical stagnation
/// terminate the search with the corresponding [SearchError].
pub fn scan_windows<X, Y, E>(
    domain: RangeInclusive<X>,
    sign: ActiveSign,
    options: SearchOptions<X>,
    evaluate: impl FnMut(X) -> Result<Y, E>,
    emit: impl FnMut(Window<X>),
) -> Result<(), SearchError<X, E>>
where
    X: EventCoordinate,
    Y: EventValue,
{
    scan(domain, sign, options, None, evaluate, emit)
}

/// Stream active windows under [explicit run-width assumptions](
/// self#conditional-completeness-and-soundness).
///
/// Treat callback output as provisional until this function returns a
/// [ConditionalCompletion]. Earlier calls to the sink remain visible if the
/// search fails.
///
/// # Errors
///
/// In addition to [scan_windows] errors, rejects invalid run-width bounds
/// before evaluating, stops at any insufficient actual sample gap before
/// evaluating its right endpoint, and fails if a sampled active window
/// collapses. Unobserved violations of the assumptions may be undetectable.
///
/// ```compile_fail,E0308
/// use core::convert::Infallible;
/// use qtty::{Meter, Second};
/// use sinum::events::{scan_windows_conditionally, ActiveSign, MinimumRunWidths, SearchOptions};
///
/// scan_windows_conditionally(
///     Second::new(0.0)..=Second::new(2.0),
///     ActiveSign::NonNegative,
///     SearchOptions::new(Second::new(0.25), Second::new(0.001)),
///     MinimumRunWidths { active: Meter::new(1.0), inactive: Meter::new(1.0) },
///     |_| Ok::<_, Infallible>(1.0),
///     |_| {},
/// ).unwrap();
/// ```
pub fn scan_windows_conditionally<X, Y, E>(
    domain: RangeInclusive<X>,
    sign: ActiveSign,
    options: SearchOptions<X>,
    minimum_widths: MinimumRunWidths<X>,
    evaluate: impl FnMut(X) -> Result<Y, E>,
    emit: impl FnMut(Window<X>),
) -> Result<ConditionalCompletion<X>, SearchError<X, E>>
where
    X: EventCoordinate,
    Y: EventValue,
{
    let MinimumRunWidths { active, inactive } = minimum_widths;
    if !active.is_finite() || active <= X::zero() || !inactive.is_finite() || inactive <= X::zero()
    {
        return Err(SearchError::InvalidMinimumRunWidth);
    }
    let minimum = if active <= inactive { active } else { inactive };
    scan(domain, sign, options, Some(minimum), evaluate, emit)?;
    Ok(ConditionalCompletion {
        minimum_widths,
        boundary_tolerance: options.boundary_tolerance,
    })
}

fn scan<X, Y, E>(
    domain: RangeInclusive<X>,
    sign: ActiveSign,
    options: SearchOptions<X>,
    minimum_width: Option<X>,
    mut evaluate: impl FnMut(X) -> Result<Y, E>,
    mut emit: impl FnMut(Window<X>),
) -> Result<(), SearchError<X, E>>
where
    X: EventCoordinate,
    Y: EventValue,
{
    let (start, end) = domain.into_inner();
    if !start.is_finite() || !end.is_finite() || start > end {
        return Err(SearchError::InvalidDomain);
    }
    if !options.step.is_finite() || options.step <= X::zero() {
        return Err(SearchError::InvalidStep);
    }
    if !options.boundary_tolerance.is_finite() || options.boundary_tolerance <= X::zero() {
        return Err(SearchError::InvalidBoundaryTolerance);
    }
    if options.max_evaluations == 0 {
        return Err(SearchError::InvalidEvaluationLimit);
    }

    let mut remaining = options.max_evaluations;
    let mut active_at = |at| {
        if remaining == 0 {
            return Err(SearchError::EvaluationLimit(at));
        }
        remaining -= 1;
        let value = evaluate(at).map_err(|source| SearchError::Evaluation { at, source })?;
        if !value.is_finite() {
            return Err(SearchError::NonFiniteValue(at));
        }
        Ok(sign.contains(value))
    };

    let mut close_window = |start, end| {
        if start < end {
            emit(Window { start, end });
        } else if minimum_width.is_some() {
            return Err(SearchError::CollapsedWindow(start));
        }
        Ok(())
    };

    let mut active = active_at(start)?;
    if start == end {
        return Ok(());
    }
    let mut window_start = active.then_some(start);

    for gap in sample_gaps(start, end, |x| x + options.step) {
        let (previous, next) = gap.map_err(SearchError::ScanStalled)?;
        if !next.is_finite() {
            return Err(SearchError::ScanStalled(previous));
        }
        if let Some(minimum_width) = minimum_width {
            if compare_width(previous, next, minimum_width) != Ordering::Less {
                return Err(SearchError::InsufficientSampling {
                    start: previous,
                    end: next,
                    minimum_width,
                });
            }
        }
        let next_active = active_at(next)?;
        if active != next_active {
            let boundary = refine_transition(previous, next, active, options, &mut active_at)?;
            if let Some(start) = window_start.take() {
                close_window(start, boundary)?;
            } else {
                window_start = Some(boundary);
            }
        }

        active = next_active;
    }

    if let Some(start) = window_start {
        close_window(start, end)?;
    }
    Ok(())
}

// The shared fixed-spacing grid clips overshoots (including signed overflow)
// and detects an unrepresentable advance before exposing another sample.
pub(crate) fn sample_gaps<X: Copy + PartialOrd>(
    start: X,
    end: X,
    propose: impl Fn(X) -> X,
) -> impl Iterator<Item = Result<(X, X), X>> {
    let advances = move |from, to| if start < end { from < to } else { from > to };
    let mut previous = start;
    core::iter::from_fn(move || {
        if previous == end {
            return None;
        }
        let proposed = propose(previous);
        let next = if advances(end, proposed) {
            end
        } else {
            proposed
        };
        let from = previous;
        if advances(from, next) {
            previous = next;
            Some(Ok((from, next)))
        } else {
            previous = end;
            Some(Err(from))
        }
    })
}

// Compare the exact real difference of represented endpoints with a finite limit.
fn compare_width<X: EventCoordinate>(start: X, end: X, limit: X) -> Ordering {
    let width = end - start;
    if width < limit {
        return Ordering::Less;
    }
    if width > limit {
        return Ordering::Greater;
    }

    // Rounding is monotone, so only a tie needs correction. Apply FastTwoSum
    // to end + (-start). The positive sum means the larger addend also has
    // the larger magnitude. Compare the smaller addend to its rounded part.
    // See Rump, Ogita & Oishi (2008), doi:10.1137/050645671, §2.
    let neg_start = X::zero() - start;
    let (larger, smaller) = if end >= neg_start {
        (end, neg_start)
    } else {
        (neg_start, end)
    };
    let rounded_smaller = width - larger;
    if smaller < rounded_smaller {
        Ordering::Less
    } else if smaller > rounded_smaller {
        Ordering::Greater
    } else {
        Ordering::Equal
    }
}

// The scan supplies a strictly ordered bracket with opposite activity states.
// Halving preserves this invariant even at zero plateaus and sign jumps.
fn refine_transition<X: EventCoordinate, E>(
    start: X,
    end: X,
    start_active: bool,
    options: SearchOptions<X>,
    active_at: &mut impl FnMut(X) -> Result<bool, SearchError<X, E>>,
) -> Result<X, SearchError<X, E>> {
    let (start, end) = refine_bracket(
        start,
        end,
        start_active,
        options.max_refinements,
        |start, end| compare_width(start, end, options.boundary_tolerance) == Ordering::Greater,
        X::midpoint,
        active_at,
    )?;
    Ok(if start_active { start } else { end })
}

// Preserve opposite predicates at the two endpoints, in either traversal direction.
pub(crate) fn refine_bracket<X: Copy + PartialOrd, E>(
    mut start: X,
    mut end: X,
    start_active: bool,
    mut remaining: usize,
    too_wide: impl Fn(X, X) -> bool,
    midpoint: impl Fn(X, X) -> X,
    mut active_at: impl FnMut(X) -> Result<bool, SearchError<X, E>>,
) -> Result<(X, X), SearchError<X, E>> {
    let forward = start < end;
    while too_wide(start, end) {
        let (lower, upper) = if forward { (start, end) } else { (end, start) };
        if remaining == 0 {
            return Err(SearchError::RefinementLimit {
                start: lower,
                end: upper,
            });
        }
        let mid = midpoint(lower, upper);
        if !(lower < mid && mid < upper) {
            return Err(SearchError::RefinementStalled {
                start: lower,
                end: upper,
            });
        }
        if active_at(mid)? == start_active {
            start = mid;
        } else {
            end = mid;
        }
        remaining -= 1;
    }
    Ok((start, end))
}

/// Collect the ordered window estimates produced by [scan_windows].
///
/// Requires the `alloc` feature. An error discards any partially collected
/// result. Evaluation, configuration, and termination errors are the same as
/// for [scan_windows].
#[cfg(feature = "alloc")]
pub fn find_windows<X, Y, E>(
    domain: RangeInclusive<X>,
    sign: ActiveSign,
    options: SearchOptions<X>,
    evaluate: impl FnMut(X) -> Result<Y, E>,
) -> Result<alloc::vec::Vec<Window<X>>, SearchError<X, E>>
where
    X: EventCoordinate,
    Y: EventValue,
{
    let mut windows = alloc::vec::Vec::new();
    scan_windows(domain, sign, options, evaluate, |window| {
        windows.push(window)
    })?;
    Ok(windows)
}

/// Windows and completion evidence from the same conditional search.
#[cfg(feature = "alloc")]
#[derive(Debug, Clone, PartialEq)]
pub struct ConditionalWindows<X> {
    completion: ConditionalCompletion<X>,
    windows: alloc::vec::Vec<Window<X>>,
}

#[cfg(feature = "alloc")]
impl<X> ConditionalWindows<X> {
    /// Completion record for these windows.
    pub fn completion(&self) -> &ConditionalCompletion<X> {
        &self.completion
    }

    /// The ordered active windows under the search assumptions.
    pub fn windows(&self) -> &[Window<X>] {
        &self.windows
    }

    /// Take ownership of the completion record and the windows.
    pub fn into_parts(self) -> (ConditionalCompletion<X>, alloc::vec::Vec<Window<X>>) {
        (self.completion, self.windows)
    }
}

/// Collect windows from a completed [conditional scan](scan_windows_conditionally).
///
/// Requires the allocation feature. An error discards all provisional windows.
/// Guarantees are relative to the supplied assumptions.
#[cfg(feature = "alloc")]
pub fn find_windows_conditionally<X, Y, E>(
    domain: RangeInclusive<X>,
    sign: ActiveSign,
    options: SearchOptions<X>,
    minimum_widths: MinimumRunWidths<X>,
    evaluate: impl FnMut(X) -> Result<Y, E>,
) -> Result<ConditionalWindows<X>, SearchError<X, E>>
where
    X: EventCoordinate,
    Y: EventValue,
{
    let mut windows = alloc::vec::Vec::new();
    let completion =
        scan_windows_conditionally(domain, sign, options, minimum_widths, evaluate, |window| {
            windows.push(window)
        })?;
    Ok(ConditionalWindows {
        completion,
        windows,
    })
}
