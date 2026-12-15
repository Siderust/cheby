// SPDX-License-Identifier: AGPL-3.0-only
// Copyright (C) 2026 Vallés Puig, Ramon

//! Explicit Runge–Kutta integration of nonstiff initial-value problems `dy/dx = f(x,y)`.
//!
//! Use [`rk4_step`] or [`rk4_integrate`] for classical fourth-order integration.
//! [`Adaptive`] provides fifth-order Dormand–Prince 5(4) and eighth-order
//! DOP853 8(5,3), with per-step error control, diagnostics, and cubic Hermite
//! dense output. Local tolerances do not bound accumulated global error.
//!
//! DOP853 applies the same error norm to both embedded increments. Its
//! published estimator uses RMS. A custom norm changes acceptance. Automatic
//! step initialization also uses that norm, scaled against the initial state.
//!
//! The derivative closure can borrow a caller's context. It may be called at
//! rejected trial points and at stages that are out of sequence within the
//! trial. The mathematical RHS must depend only on its inputs and fixed
//! model parameters. Mutable scratch storage and counters are supported.
//!
//! This module needs neither `std` nor `alloc`. Its built-in scalar and
//! quantity operations support `f32` and `f64`. Tableau weights and
//! dimensionless errors and controller factors use `f64`. Stage arithmetic
//! and coordinate rounding use the chosen representation. Use [`Coordinate`]
//! and [`OdeState`] for affine points and structured or heterogeneous states.
//!
//! See [Dormand and Prince (1980)](https://doi.org/10.1016/0771-050X(80)90013-3)
//! and Hairer, Nørsett and Wanner, *Solving Ordinary Differential Equations I*,
//! §§II.1, II.4–5 and the [DOPRI5 and DOP853 reference implementations](https://www.unige.ch/~hairer/software.html).

mod adaptive;
mod algebra;
mod dense;
mod error;
#[cfg(feature = "alloc")]
pub mod hybrid;
mod tableau;

pub use crate::numerics::{rms, ComponentTolerance, ErrorNorm, InvalidTolerance, Linear, StepSize};
pub use adaptive::{Adaptive, AdaptiveMethod, AdaptiveOptions, InitialStep};
pub use algebra::{Coordinate, OdeState};
pub use dense::{DenseError, DenseValue, HermiteSegment, HermiteStep};
pub use error::{Diagnostics, Error, Failure};

/// An independent-variable coordinate and its associated state.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Point<X, S> {
    /// Independent variable.
    pub x: X,
    /// State at `x`.
    pub state: S,
}

/// Integration result at the requested endpoint.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Solution<X, S> {
    /// Final coordinate and state.
    pub end: Point<X, S>,
    /// Integration diagnostics.
    pub diagnostics: Diagnostics,
}

/// Execute a classical RK4 step with a signed, finite, nonzero increment.
///
/// The four derivative evaluations use the start, midpoint (twice), and end
/// coordinates. Returns fourth-order endpoint accuracy for smooth nonstiff
/// problems over repeated steps. An invalid increment, stalled coordinate,
/// non-finite arithmetic or failing derivative is reported in [`Failure`].
pub fn rk4_step<X, S, E>(
    mut rhs: impl FnMut(X, &S) -> Result<S::Derivative, E>,
    start: &Point<X, S>,
    step: X::Step,
) -> Result<Solution<X, S>, Failure<E>>
where
    X: Coordinate,
    S: OdeState<X::Step>,
{
    let mut diagnostics = Diagnostics::default();
    let result = (|| {
        validate(start, start.x)?;
        if !step.is_finite() || step == X::Step::zero() {
            return Err(Error::InvalidOptions);
        }
        let end = start.x.shifted(step);
        if !end.is_finite() {
            return Err(Error::InvalidInterval);
        }
        let h = end.difference(start.x);
        if !h.is_finite() || !advances(start.x, end, step > X::Step::zero()) {
            return Err(Error::NoProgress);
        }
        let state = rk4_trial(&mut rhs, &mut diagnostics, start, end, h)?;
        Ok(Point { x: end, state })
    })();
    complete(result, diagnostics)
}

/// Integrate with classical RK4, shortening the last step to hit `end`.
///
/// The step magnitude must be finite and positive, and `max_steps` must be
/// positive. The interval chooses the direction. A valid zero-length interval
/// returns the input state without evaluating the derivative. Returns a
/// [`Failure`] on invalid inputs, stalled progress, an exhausted step budget,
/// non-finite arithmetic or a derivative callback failure.
pub fn rk4_integrate<X, S, E>(
    mut rhs: impl FnMut(X, &S) -> Result<S::Derivative, E>,
    mut start: Point<X, S>,
    end: X,
    step: X::Step,
    max_steps: u32,
) -> Result<Solution<X, S>, Failure<E>>
where
    X: Coordinate,
    S: OdeState<X::Step>,
{
    let mut diagnostics = Diagnostics::default();
    let result = (|| {
        validate(&start, end)?;
        if !step.is_finite() || step <= X::Step::zero() || max_steps == 0 {
            return Err(Error::InvalidOptions);
        }
        while start.x != end {
            if diagnostics.accepted == u64::from(max_steps) {
                return Err(Error::StepLimit);
            }
            let (next, h) = endpoint(start.x, end, step)?;
            let state = rk4_trial(&mut rhs, &mut diagnostics, &start, next, h)?;
            start = Point { x: next, state };
        }
        Ok(start)
    })();
    complete(result, diagnostics)
}

fn complete<X, S, E>(
    result: Result<Point<X, S>, Error<E>>,
    diagnostics: Diagnostics,
) -> Result<Solution<X, S>, Failure<E>> {
    result
        .map(|end| Solution { end, diagnostics })
        .map_err(|error| Failure { error, diagnostics })
}

fn validate<X: Coordinate, S: OdeState<X::Step>, E>(
    start: &Point<X, S>,
    end: X,
) -> Result<(), Error<E>> {
    if !start.x.is_finite() || !end.is_finite() || !end.difference(start.x).is_finite() {
        return Err(Error::InvalidInterval);
    }
    if !start.state.is_finite() {
        return Err(Error::NonFiniteState);
    }
    Ok(())
}

fn advances<X: Coordinate>(start: X, end: X, forward: bool) -> bool {
    if forward {
        end > start
    } else {
        end < start
    }
}

fn absolute<H: StepSize>(step: H) -> H {
    if step < H::zero() {
        step.scaled(-1.0)
    } else {
        step
    }
}

fn bounded<H: StepSize>(step: H, lower: H, upper: H) -> H {
    if step > upper {
        upper
    } else if step < lower {
        lower
    } else {
        step
    }
}

fn endpoint<X: Coordinate, E>(start: X, end: X, step: X::Step) -> Result<(X, X::Step), Error<E>> {
    let remaining = end.difference(start);
    let forward = end > start;
    let next = if step >= absolute(remaining) {
        end
    } else {
        let candidate = start.shifted(if forward { step } else { step.scaled(-1.0) });
        if advances(end, candidate, forward) {
            end
        } else {
            candidate
        }
    };
    let h = next.difference(start);
    if !next.is_finite()
        || !advances(start, next, forward)
        || h == X::Step::zero()
        || !h.is_finite()
    {
        return Err(Error::NoProgress);
    }
    Ok((next, h))
}

fn evaluate<X, S, E>(
    rhs: &mut impl FnMut(X, &S) -> Result<S::Derivative, E>,
    diagnostics: &mut Diagnostics,
    x: X,
    state: &S,
) -> Result<S::Derivative, Error<E>>
where
    X: Coordinate,
    S: OdeState<X::Step>,
{
    diagnostics.evaluations += 1;
    let derivative = rhs(x, state).map_err(Error::Derivative)?;
    if !derivative.is_finite() {
        return Err(Error::NonFiniteDerivative);
    }
    Ok(derivative)
}

fn update<S: OdeState<H>, H, E>(
    state: &S,
    derivative: &S::Derivative,
    h: H,
) -> Result<S, Error<E>> {
    let increment = S::increment(derivative, h);
    if !increment.is_finite() {
        return Err(Error::NonFiniteState);
    }
    let next = state.shifted(&increment);
    if !next.is_finite() {
        return Err(Error::NonFiniteState);
    }
    Ok(next)
}

fn rk4_trial<X, S, E>(
    rhs: &mut impl FnMut(X, &S) -> Result<S::Derivative, E>,
    diagnostics: &mut Diagnostics,
    start: &Point<X, S>,
    end: X,
    h: X::Step,
) -> Result<S, Error<E>>
where
    X: Coordinate,
    S: OdeState<X::Step>,
{
    let first = evaluate(rhs, diagnostics, start.x, &start.state)?;
    let tableau = &tableau::RK4;
    let stages = tableau.stages(rhs, diagnostics, start, end, h, &first)?;
    let derivative = tableau::combine(tableau.weights, &first, &stages);
    let next = update(&start.state, &derivative, h)?;
    diagnostics.accepted += 1;
    Ok(next)
}
