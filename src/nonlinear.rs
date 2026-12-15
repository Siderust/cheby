// SPDX-License-Identifier: AGPL-3.0-only
// Copyright (C) 2026 Vallés Puig, Ramon

//! Allocation-free Picard iteration for fixed-point equations `x = G(x)`.
//!
//! To use this kernel for an equation `F(x) = 0`, supply a reformulation
//! whose fixed points solve the equation on the intended domain. Any
//! conversion from the map's residual tolerance to a tolerance on `F`
//! depends on that reformulation and its finite-precision behavior.
//!
//! The residual at the returned state is `G(x) - x`. After an update,
//! the step is `x - previous`. The two differences can be normalized with
//! independent policies. A normalized error of at most one passes its
//! test. The residual must pass at every successful exit. If a step policy
//! is configured, the last actual step must also pass after any update.
//! At the initial guess only the residual is tested, since no step was taken.
//!
//! With [`ComponentTolerance`], each component is divided in compatible units
//! by `atol + rtol * max(abs(old), abs(new))`. The two states are `x, G(x)`
//! for the residual and `previous, x` for the step. Use [`MaxComponentwise`]
//! or [`max_error`] to require every component to pass. For affine points
//! use a physically meaningful reference in the normalization policy.
//!
//! A contraction mapping a complete domain into itself converges in exact
//! arithmetic. The solver does not establish that hypothesis or bound the
//! distance to a fixed point. In a fixed norm, a known contraction factor
//! `q < 1` gives the error bound `||G(x) - x|| / (1 - q)`. The normalized
//! errors here are tolerance ratios and may use state-dependent scales.
//! Slowly converging, divergent, and cycling maps may exhaust the budget.
//! Rounding can make the evaluated map identical to the input even when the
//! underlying real-valued residual is nonzero. Below that resolution no
//! computed fixed-point test can certify the original equation.
//!
//! There is one map evaluation per visited state, including the initial
//! state, and constant storage in the number of updates. For `n` updates
//! of an `m`-component state, built-in bookkeeping takes `O((n + 1) * m)`
//! time and `O(m)` storage, excluding the callback.
//!
//! See [Cornell CS 4220, Fixed point iteration and Newton](https://www.cs.cornell.edu/courses/cs4220/2026sp/lec/2026-03-27.html).

use core::fmt;

use crate::numerics::StepSize;
pub use crate::numerics::{ComponentTolerance, ErrorNorm, InvalidTolerance};

/// State operations needed for fixed-point iteration, including affine states.
pub trait FixedPointState {
    /// Difference between two compatible states.
    type Increment;

    /// Whether all state components are finite.
    fn is_finite(&self) -> bool;

    /// Return the increment from `other` to `self`.
    ///
    /// Return `None` if subtraction yields a non-finite difference or cannot
    /// be computed. Preserve the units and meaning of each component.
    fn difference(&self, other: &Self) -> Option<Self::Increment>;
}

impl<V: StepSize> FixedPointState for V {
    type Increment = V;

    fn is_finite(&self) -> bool {
        crate::numerics::Linear::is_finite(self)
    }

    fn difference(&self, other: &Self) -> Option<V> {
        let difference = *self - *other;
        difference.is_finite().then_some(difference)
    }
}

impl<V: StepSize, const N: usize> FixedPointState for [V; N] {
    type Increment = Self;

    fn is_finite(&self) -> bool {
        crate::numerics::Linear::is_finite(self)
    }

    fn difference(&self, other: &Self) -> Option<Self> {
        let difference = core::array::from_fn(|i| self[i] - other[i]);
        difference.is_finite().then_some(difference)
    }
}

/// Maximum of already dimensionless component errors.
///
/// Returns NaN for an empty sequence, a negative component error, or a
/// non-finite component error.
pub fn max_error(errors: impl IntoIterator<Item = f64>) -> f64 {
    let mut maximum = f64::NAN;
    for error in errors {
        if !valid_error(error) {
            return f64::NAN;
        }
        maximum = maximum.max(error);
    }
    maximum
}

/// Per-component tolerances for a homogeneous array, using the maximum error.
#[derive(Clone, Copy, Debug)]
pub struct MaxComponentwise<V, const N: usize>(pub [ComponentTolerance<V>; N]);

impl<V: StepSize, const N: usize> ErrorNorm<[V; N], [V; N]> for MaxComponentwise<V, N> {
    fn is_valid(&self) -> bool {
        N != 0
    }

    fn norm(&self, old: &[V; N], new: &[V; N], difference: &[V; N]) -> f64 {
        max_error((0..N).map(|i| self.0[i].normalized(old[i], new[i], difference[i])))
    }
}

/// Iteration budget and independent error policies.
#[derive(Clone, Copy, Debug)]
pub struct Options<R, T = R> {
    max_iterations: u32,
    residual: R,
    step: Option<T>,
}

impl<R> Options<R> {
    /// Require a residual check and allow at most `max_iterations` updates.
    ///
    /// A zero budget checks only the initial state.
    pub const fn new(max_iterations: u32, residual: R) -> Self {
        Self {
            max_iterations,
            residual,
            step: None,
        }
    }
}

impl<R, T> Options<R, T> {
    /// Also require the preceding step to satisfy its own error policy.
    pub fn with_step<U>(self, step: U) -> Options<R, U> {
        Options {
            max_iterations: self.max_iterations,
            residual: self.residual,
            step: Some(step),
        }
    }
}

/// Work and normalized errors at the final visited state.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct Diagnostics {
    /// Number of updates made after the initial state.
    pub iterations: u32,
    /// Number of calls to the map, including a failed call.
    pub evaluations: u64,
    /// Residual error at the final state, if successfully measured.
    pub residual_error: Option<f64>,
    /// Error of the step into the final state, if configured and measured.
    pub step_error: Option<f64>,
}

/// State and diagnostics for a completed or interrupted iteration.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Solution<S> {
    /// Final visited state. On failure it is only a partial result.
    pub state: S,
    /// Work and available errors for that state.
    pub diagnostics: Diagnostics,
}

/// Why an iteration stopped without satisfying its checks.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
#[non_exhaustive]
pub enum Error<E> {
    /// An error policy failed its configuration check.
    InvalidTolerance,
    /// The initial state is non-finite.
    NonFiniteInitialState,
    /// The callback returned a non-finite state.
    NonFiniteMappedState,
    /// A state difference could not be computed.
    InvalidDifference,
    /// A norm returned a negative or non-finite value.
    InvalidErrorEstimate,
    /// The update budget was exhausted before acceptance.
    IterationLimit,
    /// The original error from the map callback.
    Evaluation(E),
}

/// Unsuccessful iteration with the final visited state and its diagnostics.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Failure<S, E> {
    /// Reason iteration stopped.
    pub error: Error<E>,
    /// Partial result, possibly containing the original invalid input.
    pub last: Solution<S>,
}

impl<S, E: fmt::Display> fmt::Display for Failure<S, E> {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        let detail = match &self.error {
            Error::InvalidTolerance => "invalid error policy",
            Error::NonFiniteInitialState => "non-finite initial state",
            Error::NonFiniteMappedState => "non-finite mapped state",
            Error::InvalidDifference => "invalid state difference",
            Error::InvalidErrorEstimate => "negative or non-finite normalized error",
            Error::IterationLimit => "iteration limit reached",
            Error::Evaluation(source) => return write!(f, "fixed-point map failed: {source}"),
        };
        write!(f, "fixed-point iteration failed: {detail}")
    }
}

impl<S: fmt::Debug, E: core::error::Error + 'static> core::error::Error for Failure<S, E> {
    fn source(&self) -> Option<&(dyn core::error::Error + 'static)> {
        match &self.error {
            Error::Evaluation(source) => Some(source),
            _ => None,
        }
    }
}

/// Iterate `x <- G(x)` and return the visited state that passed the checks.
///
/// The map can borrow context and use mutable scratch storage, but its
/// numerical result must depend only on the argument and fixed parameters.
/// For infallible maps use `Ok::<_, core::convert::Infallible>(...)`.
///
/// Invalid policies and non-finite initial states are rejected before calling
/// the map. At most `max_iterations + 1` evaluations are attempted. Successful
/// checks at the budget boundary take precedence over exhaustion. A small
/// incoming step cannot substitute for a residual check at the new state.
///
/// # Examples
///
/// ```
/// use core::convert::Infallible;
/// use sinum::nonlinear::{fixed_point, ComponentTolerance, Options};
///
/// let options = Options::new(50, ComponentTolerance::new(1e-12, 0.0)?);
/// let solution = fixed_point(|x| Ok::<_, Infallible>(1.0 + 0.5 * x), 0.0, &options)?;
/// assert!((solution.state - 2.0_f64).abs() <= 2e-12);
/// # Ok::<(), Box<dyn std::error::Error>>(())
/// ```
///
/// Absolute tolerances must match the quantity being compared.
///
/// ```compile_fail
/// use core::convert::Infallible;
/// use qtty::{Meter, Second};
/// use sinum::nonlinear::{fixed_point, ComponentTolerance, Options};
///
/// let options = Options::new(10, ComponentTolerance::new(Second::new(0.1), 0.0).unwrap());
/// let _ = fixed_point(
///     |x: &Meter| Ok::<_, Infallible>(*x * 0.5),
///     Meter::new(1.0),
///     &options,
/// );
/// ```
pub fn fixed_point<S, E, R, T>(
    mut map: impl FnMut(&S) -> Result<S, E>,
    initial: S,
    options: &Options<R, T>,
) -> Result<Solution<S>, Failure<S, E>>
where
    S: FixedPointState,
    R: ErrorNorm<S, S::Increment>,
    T: ErrorNorm<S, S::Increment>,
{
    let mut last = Solution {
        state: initial,
        diagnostics: Diagnostics::default(),
    };

    let result = (|| {
        if !options.residual.is_valid()
            || options.step.as_ref().is_some_and(|step| !step.is_valid())
        {
            return Err(Error::InvalidTolerance);
        }
        if !last.state.is_finite() {
            return Err(Error::NonFiniteInitialState);
        }

        loop {
            let diagnostics = &mut last.diagnostics;
            diagnostics.evaluations += 1;
            let next = map(&last.state).map_err(Error::Evaluation)?;
            if !next.is_finite() {
                return Err(Error::NonFiniteMappedState);
            }
            let difference = next
                .difference(&last.state)
                .ok_or(Error::InvalidDifference)?;
            let residual = options.residual.norm(&last.state, &next, &difference);
            if !valid_error(residual) {
                return Err(Error::InvalidErrorEstimate);
            }
            diagnostics.residual_error = Some(residual);
            if residual <= 1.0 && diagnostics.step_error.is_none_or(|step| step <= 1.0) {
                return Ok(());
            }
            if diagnostics.iterations == options.max_iterations {
                return Err(Error::IterationLimit);
            }

            // The outgoing residual increment is also the next incoming step.
            let step = options
                .step
                .as_ref()
                .map(|norm| norm.norm(&last.state, &next, &difference));
            if step.is_some_and(|error| !valid_error(error)) {
                return Err(Error::InvalidErrorEstimate);
            }
            last.state = next;
            diagnostics.iterations += 1;
            diagnostics.residual_error = None;
            diagnostics.step_error = step;
        }
    })();
    match result {
        Ok(()) => Ok(last),
        Err(error) => Err(Failure { error, last }),
    }
}

fn valid_error(error: f64) -> bool {
    error.is_finite() && error >= 0.0
}

#[cfg(test)]
mod tests {
    use super::max_error;

    #[test]
    fn component_aggregation_preserves_invalid_estimates() {
        assert_eq!(max_error([0.25, 2.0, 0.5]), 2.0);
        assert!(max_error([]).is_nan());
        for invalid in [f64::NAN, f64::INFINITY, -0.5] {
            assert!(max_error([1.0, invalid, 0.0]).is_nan());
        }
    }
}
