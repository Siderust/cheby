// SPDX-License-Identifier: AGPL-3.0-only
// Copyright (C) 2026 Vallés Puig, Ramon

//! Fixed-step scalar event detection with bracketed boundary refinement.
//!
//! The active set consists of coordinates where the signal satisfies
//! [`ActiveSign`]. Both signed zeros count as active, so the active set
//! includes zero plateaus and isolated zeros. This search estimates windows
//! in the active set from sampled values. It emits closed windows with
//! distinct, increasing endpoints within the query domain. An estimated
//! window whose endpoints coincide is discarded.
//!
//! # Sampling and boundary accuracy
//!
//! [`scan_windows`] compares the activity at consecutive scan samples. On
//! seeing different states it bisects the interval, keeping one active and
//! one inactive endpoint. With exact arithmetic the bracket width halves
//! each iteration. For a continuous signal with a single crossover, the
//! bracket encloses a zero. The same procedure locates a single predicate
//! boundary at a zero plateau or at a discontinuity. A sign jump can have
//! a boundary with no zero of the function.
//!
//! Refinement stops when the computed bracket width is at most the domain
//! tolerance. The returned coordinate is the active endpoint, so a resolved
//! boundary lies within that width of it, subject to coordinate roundoff.
//! The stopping rule uses domain width alone. An overflowing width is
//! treated as wider than any finite tolerance, so refinement can continue
//! if a finite interior midpoint exists. If rounding leaves no interior
//! midpoint while the bracket is too wide, refinement reports stagnation.
//! Small residuals can coexist with large coordinate errors for a flat
//! signal. With an approximate evaluator, the result applies to its computed
//! signs. Bounds for the underlying model require independent error and
//! conditioning information.
//!
//! # Detection limits
//!
//! The fixed step controls discovery, independently of the refinement
//! tolerance. When each adjacent pair of scan coordinates encloses at most
//! one activity transition, the scan brackets all transitions that separate
//! an active interior from an inactive interior. A sufficient condition for
//! isolated, alternating transitions is that each intervening active and
//! inactive interval is strictly wider than the largest actual gap between
//! scan samples. Floating-point addition can round the actual gap relative to
//! the requested step. Activity at the domain endpoints is sampled directly.
//!
//! A pair that encloses multiple transitions can hide short active windows
//! or rapid oscillations. An unresolved inactive gap between active samples
//! can join separate active intervals or produce a false positive window.
//! For example, consecutive samples that land on two isolated tangencies
//! can produce a positive-width estimate even though the signal is inactive
//! between them. Conversely, a coarse boundary tolerance can collapse a
//! sampled active interval to a single coordinate, which is discarded.
//!
//! # Cost and representations
//!
//! The streaming search uses constant auxiliary space and one evaluation per
//! scan sample. Each detected transition adds at most one evaluation per
//! bisection iteration and reuses both scan values. In exact arithmetic a
//! bracket of width `w > tolerance` needs at most
//! `ceil(log2(w / tolerance))` midpoint evaluations, subject to the configured
//! budgets. The optional collecting interface stores one record per window.
//!
//! Coordinates and values may use independent types. Built-in implementations
//! support `f32`, `f64`, and [`Quantity`] with either representation, with
//! steps and tolerances in the coordinate type. The scanner uses linear
//! coordinates and allocates no memory. For affine instants with a separate
//! increment type, call it in offsets from an origin and map results back at
//! the application boundary.
//!
//! Integer and exact-rational coordinates have different midpoint or overflow
//! behavior and are outside the built-in contract. The value-side trait only
//! requires finite, ordered sign comparisons, so user-defined value types
//! need no coordinate arithmetic.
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
/// Addition and subtraction must have floating-point semantics, including
/// representable rounding and overflow. Built-in implementations use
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
    /// Positive, finite maximum refined bracket width in domain units.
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

    let mut previous = start;
    let mut active = active_at(start)?;
    let mut window_start = active.then_some(start);

    while previous < end {
        let proposed = previous + options.step;
        // A positive overflow is beyond the finite end and clips there too.
        let next = if proposed > end { end } else { proposed };
        if !next.is_finite() || next <= previous {
            return Err(SearchError::ScanStalled(previous));
        }
        let next_active = active_at(next)?;
        if active != next_active {
            let boundary = refine_transition(previous, next, active, options, &mut active_at)?;
            if let Some(start) = window_start.take() {
                if start < boundary {
                    emit(Window {
                        start,
                        end: boundary,
                    });
                }
            } else {
                window_start = Some(boundary);
            }
        }

        previous = next;
        active = next_active;
    }

    if let Some(start) = window_start {
        if start < end {
            emit(Window { start, end });
        }
    }
    Ok(())
}

// The scan supplies a strictly ordered bracket with opposite activity states.
// Halving preserves this invariant even at zero plateaus and sign jumps.
fn refine_transition<X: EventCoordinate, E>(
    mut start: X,
    mut end: X,
    start_active: bool,
    options: SearchOptions<X>,
    active_at: &mut impl FnMut(X) -> Result<bool, SearchError<X, E>>,
) -> Result<X, SearchError<X, E>> {
    let mut remaining = options.max_refinements;
    while end - start > options.boundary_tolerance {
        if remaining == 0 {
            return Err(SearchError::RefinementLimit { start, end });
        }
        let mid = start.midpoint(end);
        if !(start < mid && mid < end) {
            return Err(SearchError::RefinementStalled { start, end });
        }
        if active_at(mid)? == start_active {
            start = mid;
        } else {
            end = mid;
        }
        remaining -= 1;
    }
    Ok(if start_active { start } else { end })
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
