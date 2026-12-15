// SPDX-License-Identifier: AGPL-3.0-only
// Copyright (C) 2026 Vallés Puig, Ramon

use qtty::Real;

use super::{
    absolute, bounded, endpoint, evaluate, tableau, update, validate, Coordinate, Diagnostics,
    Error, ErrorNorm, Failure, HermiteStep, Linear, OdeState, Point, Solution, StepSize,
};

/// Embedded Runge–Kutta method for nonstiff initial-value problems.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
#[non_exhaustive]
pub enum AdaptiveMethod {
    /// Dormand–Prince fifth-order advance, fourth-order embedded formula.
    /// Uses PI control with accepted-error history and reuses endpoint slopes.
    Dopri5,
    /// DOP853 eighth-order advance with a combined fifth- and third-order
    /// estimate. The error-control exponent is 1/8.
    Dop853,
}

impl AdaptiveMethod {
    fn exponent(self) -> f64 {
        match self {
            Self::Dopri5 => 1.0 / 5.0,
            Self::Dop853 => 1.0 / 8.0,
        }
    }

    fn accepted_factor(self, error: f64, previous: f64) -> f64 {
        match self {
            // Hairer's DOPRI5 stabilization parameter beta = 0.04.
            Self::Dopri5 => {
                let alpha = self.exponent() - 0.75 * 0.04;
                (0.9 * Real::powf(error, -alpha) * Real::powf(previous, 0.04)).clamp(0.2, 5.0)
            }
            Self::Dop853 => (0.9 * Real::powf(error, -self.exponent())).clamp(1.0 / 6.0, 6.0),
        }
    }

    fn rejected_factor(self, error: f64) -> f64 {
        let minimum = match self {
            Self::Dopri5 => 0.1,
            Self::Dop853 => 1.0 / 6.0,
        };
        (0.9 * Real::powf(error, -self.exponent())).clamp(minimum, 0.9)
    }
}

/// Choose how to start adaptive integration.
#[derive(Clone, Copy, Debug)]
pub enum InitialStep<H> {
    /// Use a finite positive magnitude, clamped to the configured bounds.
    Given(H),
    /// Use a bounded Euler probe with the chosen norm to estimate a first step.
    ///
    /// The probe starts from at most 1% of the smaller of the remaining
    /// interval and maximum step, raised to the configured minimum if needed.
    /// If this cannot advance the coordinate, the full bounded width is tried.
    /// The estimate accounts for the initial slope and slope change. Probe
    /// evaluations use the same RHS and error handling as regular stages.
    Estimate,
}

/// Adaptive step size bounds and work limits.
#[derive(Clone, Copy, Debug)]
pub struct AdaptiveOptions<H> {
    /// Initial step magnitude or estimation policy.
    pub initial_step: InitialStep<H>,
    /// Finite, nonnegative minimum magnitude. A final step may be shorter.
    /// Zero allows shrinking down to the coordinate's resolution.
    pub min_step: H,
    /// Finite, positive maximum step magnitude, at least `min_step`.
    pub max_step: H,
    /// Maximum accepted steps, which must be positive.
    pub max_steps: u32,
    /// Maximum retries after rejected trials over the whole integration.
    /// A rejected trial that would exceed this budget is counted.
    pub max_rejections: u32,
}

/// Stateful integration over a closed interval with a fixed RHS and error norm.
///
/// Calls to [`Self::advance`] expose one accepted step at a time, including
/// dense output. [`Self::solve`] finishes the interval. Stage slopes are held
/// in bounded stack storage, with no state or derivative cloning required.
/// The right endpoint slope seeds the next advance. Trial rejection preserves
/// both accepted state and coordinate, and reuses the start slope.
pub struct Adaptive<X: Coordinate, S: OdeState<X::Step>, F, N> {
    method: AdaptiveMethod,
    rhs: F,
    norm: N,
    pub(super) point: Point<X, S>,
    end: X,
    options: AdaptiveOptions<X::Step>,
    next: Option<X::Step>,
    slope: Option<S::Derivative>,
    previous: Option<(Point<X, S>, S::Derivative)>,
    previous_error: f64,
    pub(super) diagnostics: Diagnostics,
    stopped: bool,
}

impl<X, S, F, N, E> Adaptive<X, S, F, N>
where
    X: Coordinate,
    S: OdeState<X::Step>,
    F: FnMut(X, &S) -> Result<S::Derivative, E>,
    N: ErrorNorm<S, S::Increment>,
{
    /// Set up adaptive integration. This validates inputs before calling the
    /// RHS. The direction is derived from the interval; all configured
    /// step sizes are magnitudes. A valid zero-length interval is complete.
    pub fn new(
        method: AdaptiveMethod,
        rhs: F,
        norm: N,
        start: Point<X, S>,
        end: X,
        options: AdaptiveOptions<X::Step>,
    ) -> Result<Self, Failure<E>> {
        let diagnostics = Diagnostics::default();
        let next = validate_setup(&start, end, &norm, options)
            .map_err(|error| Failure { error, diagnostics })?;

        Ok(Self {
            method,
            rhs,
            norm,
            point: start,
            end,
            options,
            next,
            slope: None,
            previous: None,
            previous_error: 1.0,
            diagnostics,
            stopped: false,
        })
    }

    /// Last accepted point, including after a failure.
    pub fn current(&self) -> &Point<X, S> {
        &self.point
    }

    /// Proposed next step magnitude, before clipping against the endpoint.
    /// `None` indicates that estimation has yet to run.
    pub fn next_step(&self) -> Option<X::Step> {
        self.next
    }

    /// Work performed since construction.
    pub fn diagnostics(&self) -> Diagnostics {
        self.diagnostics
    }

    /// Advance by one accepted step, returning `None` at the endpoint.
    ///
    /// A step is accepted when the combined dimensionless error is at most
    /// one. Model errors, non-finite values, unrepresentable progress, and
    /// exhausted limits stop the integrator. Later calls return [`Error::Stopped`].
    /// The accepted step is available until the next mutable borrow. Use
    /// [`HermiteStep::to_owned`] to retain it beyond that point.
    pub fn advance(&mut self) -> Result<Option<HermiteStep<'_, X, S>>, Failure<E>> {
        if self.stopped {
            return Err(self.failure(Error::Stopped));
        }
        if self.point.x == self.end {
            return Ok(None);
        }
        if let Err(error) = self.advance_inner() {
            self.stopped = true;
            return Err(self.failure(error));
        }
        let (start, first) = self
            .previous
            .as_ref()
            .expect("an accepted trial records its start");
        Ok(Some(HermiteStep {
            start,
            end: &self.point,
            first,
            last: self
                .slope
                .as_ref()
                .expect("an accepted trial records its end slope"),
        }))
    }

    /// Finish the interval and return the final state and work counts.
    ///
    /// Accepts the same conditions and returns the same failures as
    /// [`Self::advance`]. The progress of a failed solve is reported through
    /// its diagnostics. Drive step by step to retain intermediate states.
    pub fn solve(mut self) -> Result<Solution<X, S>, Failure<E>> {
        while self.advance()?.is_some() {}
        Ok(Solution {
            end: self.point,
            diagnostics: self.diagnostics,
        })
    }

    fn failure(&self, error: Error<E>) -> Failure<E> {
        Failure {
            error,
            diagnostics: self.diagnostics,
        }
    }

    fn advance_inner(&mut self) -> Result<(), Error<E>> {
        if self.diagnostics.accepted == u64::from(self.options.max_steps) {
            return Err(Error::StepLimit);
        }
        let first = match self.slope.take() {
            Some(slope) => slope,
            None => evaluate(
                &mut self.rhs,
                &mut self.diagnostics,
                self.point.x,
                &self.point.state,
            )?,
        };
        let mut step = match self.next {
            Some(step) => step,
            None => self.initial_step(&first)?,
        };
        let remaining = absolute(self.end.difference(self.point.x));
        let floor = bounded(self.options.min_step, X::Step::zero(), remaining);
        let mut rejected = false;

        loop {
            let (x, h) = endpoint(self.point.x, self.end, step)?;
            let trial = self.trial(x, h, &first)?;
            if trial.error <= 1.0 {
                let slope = match trial.slope {
                    Some(slope) => slope,
                    None => evaluate(&mut self.rhs, &mut self.diagnostics, x, &trial.state)?,
                };
                let factor = self
                    .method
                    .accepted_factor(trial.error, self.previous_error);
                let factor = if rejected { factor.min(1.0) } else { factor };
                self.next = Some(bounded(
                    absolute(h).scaled(factor),
                    self.options.min_step,
                    self.options.max_step,
                ));
                self.previous_error = trial.error.max(1e-4);
                let start = core::mem::replace(
                    &mut self.point,
                    Point {
                        x,
                        state: trial.state,
                    },
                );
                self.previous = Some((start, first));
                self.slope = Some(slope);
                self.diagnostics.accepted += 1;
                return Ok(());
            }

            self.diagnostics.rejected += 1;
            if step <= floor || absolute(h) <= floor {
                return Err(Error::AccuracyUnachievable);
            }
            if self.diagnostics.rejected > u64::from(self.options.max_rejections) {
                return Err(Error::RejectionLimit);
            }
            let upper = bounded(step, floor, remaining);
            let next = bounded(
                upper.scaled(self.method.rejected_factor(trial.error)),
                floor,
                upper,
            );
            if next >= upper || next == X::Step::zero() {
                return Err(Error::NoProgress);
            }
            step = next;
            rejected = true;
        }
    }

    fn initial_step(&mut self, first: &S::Derivative) -> Result<X::Step, Error<E>> {
        let remaining = absolute(self.end.difference(self.point.x));
        let reference = bounded(remaining, X::Step::zero(), self.options.max_step);
        let floor = bounded(self.options.min_step, X::Step::zero(), reference);
        let old = &self.point.state;
        let d1 = normalized::<_, _, _, E>(&self.norm, old, old, &S::increment(first, reference))?;
        let fraction = 0.01_f64.min(1.0 / d1);
        let probe = bounded(reference.scaled(fraction), floor, reference);
        let (x, h) = match endpoint(self.point.x, self.end, probe) {
            Ok(valid) => valid,
            // Probe fraction may round to zero even where a full step fits.
            Err(Error::NoProgress) => endpoint(self.point.x, self.end, reference)?,
            Err(error) => return Err(error),
        };
        let state = update(old, first, h)?;
        let second = evaluate(&mut self.rhs, &mut self.diagnostics, x, &state)?;
        let change = second.plus(&first.scaled(-1.0));
        let d2 = normalized::<_, _, _, E>(&self.norm, old, old, &S::increment(&change, reference))?
            / absolute(h).ratio(reference);
        if !d2.is_finite() {
            return Err(Error::InvalidErrorEstimate);
        }
        // Hairer-style bound on the local error in units of the reference width.
        let estimate = Real::powf(0.01 / d1.max(d2), self.method.exponent());
        let next = reference.scaled(estimate.min(1.0).min(100.0 * absolute(h).ratio(reference)));
        // A probe that advanced is also a valid initial trial if resizing stalls.
        let next = bounded(next, floor, reference);
        Ok(if endpoint::<_, E>(self.point.x, self.end, next).is_ok() {
            next
        } else {
            absolute(h)
        })
    }

    fn trial(
        &mut self,
        x: X,
        h: X::Step,
        first: &S::Derivative,
    ) -> Result<Trial<S, S::Derivative>, Error<E>> {
        let old = &self.point.state;
        match self.method {
            AdaptiveMethod::Dopri5 => {
                let method = &tableau::DOPRI5;
                let stages = method.stages(
                    &mut self.rhs,
                    &mut self.diagnostics,
                    &self.point,
                    x,
                    h,
                    first,
                )?;
                let state = update(old, &tableau::combine(method.weights, first, &stages), h)?;
                let slope = evaluate(&mut self.rhs, &mut self.diagnostics, x, &state)?;
                let weights = tableau::DOPRI5_ERROR4;
                let residual =
                    tableau::combine(weights, first, &stages).plus(&slope.scaled(weights[6]));
                let error = normalized(&self.norm, old, &state, &S::increment(&residual, h))?;
                Ok(Trial {
                    state,
                    slope: Some(slope),
                    error,
                })
            }
            AdaptiveMethod::Dop853 => {
                let method = &tableau::DOP853;
                let stages = method.stages(
                    &mut self.rhs,
                    &mut self.diagnostics,
                    &self.point,
                    x,
                    h,
                    first,
                )?;
                let state = update(old, &tableau::combine(method.weights, first, &stages), h)?;
                let norm = |weights| {
                    let residual = tableau::combine(weights, first, &stages);
                    normalized(&self.norm, old, &state, &S::increment(&residual, h))
                };
                let e5 = norm(tableau::DOP853_ERROR5)?;
                let e3 = norm(tableau::DOP853_ERROR3)?;
                // e5² / sqrt(e5² + 0.01 e3²), using scaled ratios to avoid overflow.
                let scale = e5.max(0.1 * e3);
                let error = if scale == 0.0 {
                    0.0
                } else {
                    e5 * ((e5 / scale) / Real::hypot(e5 / scale, 0.1 * e3 / scale))
                };
                Ok(Trial {
                    state,
                    slope: None,
                    error,
                })
            }
        }
    }
}

pub(super) fn validate_setup<X, S, N, E>(
    start: &Point<X, S>,
    end: X,
    norm: &N,
    options: AdaptiveOptions<X::Step>,
) -> Result<Option<X::Step>, Error<E>>
where
    X: Coordinate,
    S: OdeState<X::Step>,
    N: ErrorNorm<S, S::Increment>,
{
    validate(start, end)?;
    if !norm.is_valid() {
        return Err(Error::InvalidTolerance);
    }

    let zero = X::Step::zero();
    let AdaptiveOptions {
        min_step, max_step, ..
    } = options;
    if !min_step.is_finite()
        || min_step < zero
        || !max_step.is_finite()
        || max_step <= zero
        || max_step < min_step
        || options.max_steps == 0
    {
        return Err(Error::InvalidOptions);
    }
    Ok(match options.initial_step {
        InitialStep::Given(step) if step.is_finite() && step > zero => {
            Some(bounded(step, min_step, max_step))
        }
        InitialStep::Given(_) => return Err(Error::InvalidOptions),
        InitialStep::Estimate => None,
    })
}

struct Trial<S, D> {
    state: S,
    slope: Option<D>,
    error: f64,
}

fn normalized<S, I: Linear, N: ErrorNorm<S, I>, E>(
    norm: &N,
    old: &S,
    new: &S,
    increment: &I,
) -> Result<f64, Error<E>> {
    if !increment.is_finite() {
        return Err(Error::NonFiniteState);
    }
    let error = norm.norm(old, new, increment);
    if !error.is_finite() || error < 0.0 {
        return Err(Error::InvalidErrorEstimate);
    }
    Ok(error)
}
