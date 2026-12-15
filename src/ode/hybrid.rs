// SPDX-License-Identifier: AGPL-3.0-only
// Copyright (C) 2026 Vallés Puig, Ramon

//! Event-driven DOPRI5 and DOP853 integration. Available with the ode and
//! alloc features, including without std. Scratch storage scales with the
//! number of registered events. See [solve] for the numerical contract.

use alloc::vec::Vec;
use core::{cmp::Ordering, fmt};

use crate::events::{refine_bracket, sample_gaps, EventValue, SearchError, SearchOptions};

use super::{
    absolute, adaptive::validate_setup, advances, Adaptive, AdaptiveMethod, AdaptiveOptions,
    Coordinate, DenseError, DenseValue, Diagnostics, ErrorNorm, Failure, HermiteStep, Linear,
    OdeState, Point, StepSize,
};

/// Sign direction as the independent coordinate increases.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Direction {
    /// Either direction.
    Any,
    /// Negative to positive, including arrival at a sampled zero.
    Rising,
    /// Positive to negative, including arrival at a sampled zero.
    Falling,
}

impl Direction {
    fn accepts(self, before: Ordering, after: Ordering, forward: bool) -> bool {
        before != Ordering::Equal
            && before != after
            && match self {
                Self::Any => true,
                Self::Rising => (before == Ordering::Less) == forward,
                Self::Falling => (before == Ordering::Greater) == forward,
            }
    }
}

/// Controller configuration and independent event-search and delivery limits.
#[derive(Clone, Copy, Debug)]
pub struct Options<H> {
    /// Adaptive integrator for continuous segments.
    pub method: AdaptiveMethod,
    /// Step bounds and cumulative budgets across all restarts.
    pub adaptive: AdaptiveOptions<H>,
    /// Sampling increment, root bracket tolerance, and search budgets.
    ///
    /// The evaluation budget applies independently to each indicator on each
    /// accepted segment, including bisection. Initial and reset checks are
    /// bounded separately by the number of registered and delivered events.
    pub search: SearchOptions<H>,
    /// Optional caller-supplied minimum separation between consecutive sign
    /// transitions of each indicator. Each actual discovery gap must be
    /// strictly smaller. See [solve] for the assumptions and exclusions.
    pub minimum_separation: Option<H>,
    /// Maximum number of delivered actions over the full solve. Must be positive.
    pub max_events: usize,
}

/// Initial model context and derivative function.
pub struct Model<M, F> {
    /// Initial mode or parameters.
    pub mode: M,
    /// Fallible derivative evaluator receiving the active mode, coordinate and state.
    pub rhs: F,
}

/// Changes made by an event action. All fields are independent.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Action<S, M> {
    /// Replacement state, if supplied.
    pub state: Option<S>,
    /// Replacement derivative mode, if supplied.
    pub mode: Option<M>,
    /// Stop immediately after applying this action and notifying the observer.
    pub terminate: bool,
}

impl<S, M> Default for Action<S, M> {
    fn default() -> Self {
        Self {
            state: None,
            mode: None,
            terminate: false,
        }
    }
}

type Indicator<'a, X, S, M, V, E> = dyn FnMut(X, &S, &M) -> Result<V, E> + 'a;
type Handler<'a, X, S, M, E> = dyn FnMut(X, &S, &M) -> Result<Action<S, M>, E> + 'a;

/// A root indicator or a one-shot scheduled boundary and its action.
///
/// The registration slice defines event IDs and action order. Indicator
/// callbacks share a scalar type implementing [EventValue], such as a
/// floating-point value or a Qtty quantity. Only its sign is consumed.
pub struct Event<'a, X, S, M, V, E> {
    trigger: Trigger<'a, X, S, M, V, E>,
    action: &'a mut Handler<'a, X, S, M, E>,
}

enum Trigger<'a, X, S, M, V, E> {
    Root(Direction, &'a mut Indicator<'a, X, S, M, V, E>),
    Scheduled(X),
}

impl<'a, X, S, M, V, E> Event<'a, X, S, M, V, E> {
    /// Register a fallible indicator and a fallible action.
    pub fn root(
        direction: Direction,
        indicator: &'a mut Indicator<'a, X, S, M, V, E>,
        action: &'a mut Handler<'a, X, S, M, E>,
    ) -> Self {
        Self {
            trigger: Trigger::Root(direction, indicator),
            action,
        }
    }

    /// Register an action at an exact coordinate, without root refinement.
    pub fn scheduled(at: X, action: &'a mut Handler<'a, X, S, M, E>) -> Self {
        Self {
            trigger: Trigger::Scheduled(at),
            action,
        }
    }
}

/// One delivered action, with the states immediately before and after it.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Occurrence<'a, X, S> {
    /// Zero-based index in the event registration slice.
    pub event: usize,
    /// Coordinate where the action was applied.
    pub at: X,
    /// State observed by this action.
    pub before: &'a S,
    /// State after this action.
    pub after: &'a S,
}

/// Successful stopping reason.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Termination {
    /// Reached the requested endpoint and finished its actions.
    Endpoint,
    /// A terminal action ran. The field is its registration index.
    Event(usize),
}

/// Final state, active mode, and work performed.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Outcome<X, S, M> {
    /// Final coordinate and state, after any delivered actions there.
    pub end: Point<X, S>,
    /// Active derivative mode after any terminal action.
    pub mode: M,
    /// Reason integration stopped.
    pub termination: Termination,
    /// Cumulative ODE work, including accepted trials truncated at roots.
    pub diagnostics: Diagnostics,
    /// Number of successfully applied actions.
    pub events: usize,
}

/// Failure returned by an indicator search evaluation.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum EvaluationError<E> {
    /// The user indicator returned an error.
    Indicator(E),
    /// The accepted step could not supply a finite state for the indicator.
    Dense(DenseError),
}

impl<E: fmt::Display> fmt::Display for EvaluationError<E> {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Indicator(source) => write!(f, "indicator: {source}"),
            Self::Dense(source) => source.fmt(f),
        }
    }
}

impl<E: core::error::Error + 'static> core::error::Error for EvaluationError<E> {
    fn source(&self) -> Option<&(dyn core::error::Error + 'static)> {
        match self {
            Self::Indicator(source) => Some(source),
            Self::Dense(source) => Some(source),
        }
    }
}

/// Configuration, integration, or action failure.
#[derive(Clone, Debug, PartialEq)]
#[non_exhaustive]
pub enum Error<X, D, E> {
    /// Invalid event spacing, tolerance, separation or evaluation/delivery limit.
    InvalidOptions,
    /// A scheduled coordinate was non-finite.
    InvalidSchedule {
        /// Registration index.
        event: usize,
        /// Invalid coordinate.
        at: X,
    },
    /// The adaptive solver failed, with cumulative ODE diagnostics.
    Ode(Failure<D>),
    /// An indicator or its bracket search failed.
    Search {
        /// Registration index.
        event: usize,
        /// Cause, with the coordinate or bracket where applicable.
        source: SearchError<X, EvaluationError<E>>,
    },
    /// A sampling gap was at least the declared minimum separation.
    InsufficientSampling {
        /// Registration index.
        event: usize,
        /// Lower bracket endpoint.
        start: X,
        /// Upper bracket endpoint.
        end: X,
    },
    /// Dense output failed when recovering the state for a selected action.
    Dense {
        /// Selected action coordinate.
        at: X,
        /// Interpolation error.
        source: DenseError,
    },
    /// The event action returned an error.
    Action {
        /// Registration index.
        event: usize,
        /// Action coordinate.
        at: X,
        /// Original action error.
        source: E,
    },
    /// The action supplied a non-finite replacement state.
    InvalidReset {
        /// Registration index.
        event: usize,
        /// Action coordinate.
        at: X,
    },
    /// Another event was pending after the action budget was exhausted.
    EventLimit {
        /// Registration index of the pending event.
        event: usize,
        /// Action coordinate.
        at: X,
    },
}

impl<X: fmt::Debug, D: fmt::Display, E: fmt::Display> fmt::Display for Error<X, D, E> {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::InvalidOptions => f.write_str("invalid hybrid event options"),
            Self::InvalidSchedule { event, at } => {
                write!(f, "invalid schedule for event {event} at {at:?}")
            }
            Self::Ode(source) => source.fmt(f),
            Self::Search { event, source } => write!(f, "search for event {event}: {source}"),
            Self::InsufficientSampling { event, start, end } => write!(
                f, "event {event} sample gap [{start:?}, {end:?}] must be shorter than its minimum separation"
            ),
            Self::Dense { at, source } => write!(f, "event state at {at:?}: {source}"),
            Self::Action { event, at, source } => {
                write!(f, "event {event} action at {at:?}: {source}")
            }
            Self::InvalidReset { event, at } => {
                write!(f, "event {event} supplied a non-finite reset at {at:?}")
            }
            Self::EventLimit { event, at } => {
                write!(f, "event limit reached before event {event} at {at:?}")
            }
        }
    }
}

impl<X, D, E> core::error::Error for Error<X, D, E>
where
    X: fmt::Debug + 'static,
    D: core::error::Error + 'static,
    E: core::error::Error + 'static,
{
    fn source(&self) -> Option<&(dyn core::error::Error + 'static)> {
        match self {
            Self::Ode(source) => Some(source),
            Self::Search { source, .. } => Some(source),
            Self::Dense { source, .. } => Some(source),
            Self::Action { source, .. } => Some(source),
            _ => None,
        }
    }
}

struct Slot<X, V> {
    pending: bool,
    last_fired: Option<X>,
    rearm_after: Option<(X, Ordering)>,
    sign: Ordering,
    before: Option<V>,
    approach: Option<V>,
    candidate: Option<X>,
}

impl<X, V> Default for Slot<X, V> {
    fn default() -> Self {
        Self {
            pending: false,
            last_fired: None,
            rearm_after: None,
            sign: Ordering::Equal,
            before: None,
            approach: None,
            candidate: None,
        }
    }
}

struct Run<'e, 'a, X, S, M, V, E> {
    events: &'e mut [Event<'a, X, S, M, V, E>],
    slots: Vec<Slot<X, V>>,
    mode: M,
    delivered: usize,
    max_events: usize,
    forward: bool,
}

struct BorrowedNorm<'a, N>(&'a N);

impl<S, I, N: ErrorNorm<S, I>> ErrorNorm<S, I> for BorrowedNorm<'_, N> {
    fn is_valid(&self) -> bool {
        self.0.is_valid()
    }

    fn norm(&self, old: &S, new: &S, error: &I) -> f64 {
        self.0.norm(old, new, error)
    }
}

/// Integrate a hybrid initial-value problem over the closed interval.
///
/// Scheduled actions are eligible at both endpoints, once per registration.
/// Finite schedules outside the interval are ignored. An initial exact zero
/// is eligible for [Direction::Any], including on a singleton interval.
/// Directional roots require arrival from a nonzero sign. This includes
/// arrival at the final coordinate or a shared accepted-step endpoint.
/// Backward integration reverses traversal order while direction describes
/// increasing coordinates. The supplied action is applied as written in
/// either direction. Supply an inverse reset explicitly if the model needs it.
///
/// The first detected root of each indicator on a segment is considered.
/// Candidates within one boundary tolerance of the earliest candidate are
/// grouped at its coordinate. If that coordinate lies within one boundary
/// tolerance of a scheduled boundary on the segment, the schedule is used
/// as the group coordinate and candidates within tolerance of it join the
/// group. Grouping uses represented coordinate differences within the
/// current accepted segment. Actions run in registration order among pending
/// events. They observe preceding changes and membership is latched. After
/// a reset or mode change, an undelivered root can become pending by arriving
/// at zero or jumping signs. Jump directions use the traversal convention.
/// Newly pending actions join the ordering. Each registration can run at most
/// once at that coordinate. A terminal action applies its changes and stops
/// before any further action.
///
/// After any delivered batch, the continuous solver restarts from the last
/// action's state and mode. The accepted-step remainder, interpolant, slope
/// and controller history are discarded. The observer sees the distinct
/// pre- and post-action states. A zero sample cannot start a crossing.
/// For a refined root, search normally resumes at or beyond the later of
/// its candidate and its group coordinate. At that boundary the indicator
/// must have left the approach sign to arm the next gap. A guard inside a
/// sampling gap becomes an explicit sample, without shifting the coordinate.
/// A batch that changes the indicator at the action coordinate can remove
/// this guard immediately: its new nonzero value must be on the arrival side
/// or farther from zero on the approach side than the final bracket sample.
/// This uses the sampled bracket as evidence on the interpolated trajectory.
/// A small change that stays on the approach side inside that uncertainty
/// region leaves the guard in place. Departure from zero does not fire.
///
/// Discovery is best effort by default. With minimum_separation, the
/// driver checks that actual sampling gaps are strictly shorter than the
/// declared bound. For continuous signals with isolated sign-changing roots,
/// correct sampled signs and the declared separation, each eligible bracket
/// then contains at most one transition and an eligible crossing away from
/// the restart/initial exclusions is detected on the interpolated trajectory.
/// This excludes disarmed gaps, isolated tangencies, zero plateaus and jumps.
/// Short runs can be missed with coarser spacing. Sampled contacts and
/// plateau entries can trigger. A discontinuous indicator can produce a
/// predicate boundary without a root. Bisection controls the represented
/// bracket width. Physical event error also depends on the continuous ODE
/// solution, cubic Hermite interpolation and indicator conditioning.
/// RHS and search evaluations can be speculative and out of order. They
/// must describe the same continuous extension throughout each segment.
///
/// Failed or non-finite evaluations, invalid configuration or reset,
/// unrefinable brackets, stalled steps/scans and exhausted budgets stop the
/// solve. Observer calls for already applied actions remain delivered.
pub fn solve<X, S, M, V, D, E>(
    start: Point<X, S>,
    end: X,
    options: Options<X::Step>,
    model: Model<M, impl FnMut(&M, X, &S) -> Result<S::Derivative, D>>,
    norm: impl ErrorNorm<S, S::Increment>,
    events: &mut [Event<'_, X, S, M, V, E>],
    mut observe: impl FnMut(Occurrence<'_, X, S>),
) -> Result<Outcome<X, S, M>, Error<X, D, E>>
where
    X: Coordinate,
    S: OdeState<X::Step>,
    V: EventValue,
{
    let Model { mode, mut rhs } = model;
    let valid_width = |h: X::Step| h.is_finite() && h > X::Step::zero();
    if !valid_width(options.search.step)
        || !valid_width(options.search.boundary_tolerance)
        || options.minimum_separation.is_some_and(|h| !valid_width(h))
        || options.search.max_evaluations == 0
        || options.max_events == 0
    {
        return Err(Error::InvalidOptions);
    }
    for (event, entry) in events.iter().enumerate() {
        if let Trigger::Scheduled(at) = entry.trigger {
            if !at.is_finite() {
                return Err(Error::InvalidSchedule { event, at });
            }
        }
    }

    let mut run = Run {
        slots: (0..events.len()).map(|_| Slot::default()).collect(),
        events,
        mode,
        delivered: 0,
        max_events: options.max_events,
        forward: end >= start.x,
    };
    let mut diagnostics = Diagnostics::default();
    let mut point = start;
    validate_setup(&point, end, &norm, options.adaptive)
        .map_err(|error| Error::Ode(Failure { error, diagnostics }))?;
    run.prepare(&point, true)?;

    let termination = loop {
        if let Some(event) = run.deliver(&mut point, &mut observe)? {
            break Termination::Event(event);
        }
        if point.x == end {
            break Termination::Endpoint;
        }

        let boundary = run.boundary(point.x, end);
        let mut solver = Adaptive::new(
            options.method,
            |x, state: &S| rhs(&run.mode, x, state),
            BorrowedNorm(&norm),
            point,
            boundary,
            options.adaptive,
        )
        .map_err(|mut failure| {
            failure.diagnostics = diagnostics;
            Error::Ode(failure)
        })?;
        solver.diagnostics = diagnostics;

        let mut interior = None;
        while let Some(step) = solver.advance().map_err(Error::Ode)? {
            let Some(at) = search_step(
                run.events,
                &mut run.slots,
                &run.mode,
                &step,
                options,
                run.forward,
            )?
            else {
                continue;
            };
            if let DenseValue::Interior(state) = step
                .evaluate(at)
                .map_err(|source| Error::Dense { at, source })?
            {
                interior = Some(Point { x: at, state });
            }
            break;
        }
        diagnostics = solver.diagnostics();
        point = interior.unwrap_or(solver.point);
        if run.slots.iter().any(|slot| slot.pending) {
            run.prepare(&point, false)?;
        }
    };

    Ok(Outcome {
        end: point,
        mode: run.mode,
        termination,
        diagnostics,
        events: run.delivered,
    })
}

impl<X, S, M, V, E> Run<'_, '_, X, S, M, V, E>
where
    X: Coordinate,
    S: OdeState<X::Step>,
    V: EventValue,
{
    fn boundary(&self, x: X, end: X) -> X {
        self.events.iter().fold(end, |nearest, event| {
            if let Trigger::Scheduled(at) = event.trigger {
                if advances(x, at, self.forward) && advances(at, nearest, self.forward) {
                    return at;
                }
            }
            nearest
        })
    }

    fn prepare<D>(&mut self, point: &Point<X, S>, initial: bool) -> Result<(), Error<X, D, E>> {
        for (index, (event, slot)) in self.events.iter_mut().zip(&mut self.slots).enumerate() {
            match &mut event.trigger {
                Trigger::Scheduled(at) => slot.pending |= *at == point.x,
                Trigger::Root(direction, indicator) => {
                    let (value, sign) =
                        sign_at(point.x, indicator(point.x, &point.state, &self.mode)).map_err(
                            |source| Error::Search {
                                event: index,
                                source,
                            },
                        )?;
                    slot.before = Some(value);
                    slot.sign = sign;
                    slot.pending |=
                        initial && *direction == Direction::Any && sign == Ordering::Equal;
                }
            }
            if initial {
                slot.candidate = None;
            }
        }
        Ok(())
    }

    fn deliver<D>(
        &mut self,
        point: &mut Point<X, S>,
        observe: &mut impl FnMut(Occurrence<'_, X, S>),
    ) -> Result<Option<usize>, Error<X, D, E>> {
        let at = point.x;
        let mut batch_changed = false;
        while let Some(index) = self.slots.iter().position(|slot| slot.pending) {
            if self.delivered == self.max_events {
                return Err(Error::EventLimit { event: index, at });
            }
            let action =
                (self.events[index].action)(at, &point.state, &self.mode).map_err(|source| {
                    Error::Action {
                        event: index,
                        at,
                        source,
                    }
                })?;
            if action
                .state
                .as_ref()
                .is_some_and(|state| !state.is_finite())
            {
                return Err(Error::InvalidReset { event: index, at });
            }
            let changed = action.state.is_some() || action.mode.is_some();
            observe(Occurrence {
                event: index,
                at,
                before: &point.state,
                after: action.state.as_ref().unwrap_or(&point.state),
            });
            if let Some(state) = action.state {
                point.state = state;
            }
            if let Some(mode) = action.mode {
                self.mode = mode;
            }
            self.delivered += 1;
            let slot = &mut self.slots[index];
            slot.pending = false;
            slot.last_fired = Some(at);
            slot.rearm_after = slot.approach.map(|approach| {
                (
                    slot.candidate
                        .filter(|&candidate| advances(at, candidate, self.forward))
                        .unwrap_or(at),
                    if approach < V::zero() {
                        Ordering::Less
                    } else {
                        Ordering::Greater
                    },
                )
            });
            if action.terminate {
                return Ok(Some(index));
            }
            if changed {
                batch_changed = true;
                self.activate_after_reset(point)?;
            }
        }
        if batch_changed {
            for (index, (event, slot)) in self.events.iter_mut().zip(&mut self.slots).enumerate() {
                if slot.last_fired != Some(at) || slot.rearm_after.is_none() {
                    continue;
                }
                if let Trigger::Root(_, indicator) = &mut event.trigger {
                    let (value, sign) = sign_at(at, indicator(at, &point.state, &self.mode))
                        .map_err(|source| Error::Search {
                            event: index,
                            source,
                        })?;
                    let Some(approach) = slot.approach else {
                        continue;
                    };
                    // The final approach sample bounds the residual on its side
                    // of the sampled bracket. A larger excursion can start a new crossing.
                    let outside_approach = if approach < V::zero() {
                        value < approach || value > V::zero()
                    } else {
                        value > approach || value < V::zero()
                    };
                    if sign != Ordering::Equal && slot.before != Some(value) && outside_approach {
                        slot.rearm_after = None;
                    }
                }
            }
        }
        Ok(None)
    }

    fn activate_after_reset<D>(&mut self, point: &Point<X, S>) -> Result<(), Error<X, D, E>> {
        for (index, (event, slot)) in self.events.iter_mut().zip(&mut self.slots).enumerate() {
            if slot.pending || slot.last_fired == Some(point.x) {
                continue;
            }
            if let Trigger::Root(direction, indicator) = &mut event.trigger {
                let (_, sign) = sign_at(point.x, indicator(point.x, &point.state, &self.mode))
                    .map_err(|source| Error::Search {
                        event: index,
                        source,
                    })?;
                slot.pending = direction.accepts(slot.sign, sign, self.forward);
                slot.sign = sign;
                if slot.pending {
                    slot.candidate = None;
                    slot.approach = None;
                }
            }
        }
        Ok(())
    }
}

fn sign_at<X: Copy, V: EventValue, E>(
    at: X,
    value: Result<V, E>,
) -> Result<(V, Ordering), SearchError<X, EvaluationError<E>>> {
    let source = |source| SearchError::Evaluation {
        at,
        source: EvaluationError::Indicator(source),
    };
    let value = value.map_err(source)?;
    if !value.is_finite() {
        return Err(SearchError::NonFiniteValue(at));
    }
    value
        .partial_cmp(&V::zero())
        .map(|sign| (value, sign))
        .ok_or(SearchError::NonFiniteValue(at))
}

fn search_step<X, S, M, V, D, E>(
    events: &mut [Event<'_, X, S, M, V, E>],
    slots: &mut [Slot<X, V>],
    mode: &M,
    step: &HermiteStep<'_, X, S>,
    options: Options<X::Step>,
    forward: bool,
) -> Result<Option<X>, Error<X, D, E>>
where
    X: Coordinate,
    S: OdeState<X::Step>,
    V: EventValue,
{
    let mut first = None;
    let mut scheduled = None;
    for (index, (event, slot)) in events.iter_mut().zip(slots.iter_mut()).enumerate() {
        slot.approach = None;
        slot.candidate = match &mut event.trigger {
            Trigger::Scheduled(at) => {
                let candidate = (*at == step.end().x).then_some(*at);
                scheduled = scheduled.or(candidate);
                candidate
            }
            Trigger::Root(direction, indicator) => {
                let sign = |at| {
                    let state = step
                        .evaluate(at)
                        .map_err(|source| SearchError::Evaluation {
                            at,
                            source: EvaluationError::Dense(source),
                        })?;
                    sign_at(at, indicator(at, state.as_ref(), mode))
                };
                let crossing = first_crossing(
                    step.start().x,
                    step.end().x,
                    *direction,
                    slot.rearm_after,
                    options,
                    index,
                    sign,
                )?;
                slot.approach = crossing.map(|(_, value)| value);
                crossing.map(|(at, _)| at)
            }
        };
        if let Some(at) = slot.candidate {
            if first.is_none_or(|old| advances(at, old, forward)) {
                first = Some(at);
            }
        }
    }

    let Some(first) = first else {
        return Ok(None);
    };
    let near = |a: X, b: X| absolute(a.difference(b)) <= options.search.boundary_tolerance;
    let at = scheduled.filter(|&s| near(s, first)).unwrap_or(first);
    for slot in slots {
        slot.pending = slot.candidate.is_some_and(|candidate| near(candidate, at));
    }
    Ok(Some(at))
}

fn first_crossing<X, V, D, E>(
    start: X,
    end: X,
    direction: Direction,
    rearm_after: Option<(X, Ordering)>,
    options: Options<X::Step>,
    event: usize,
    mut sign: impl FnMut(X) -> Result<(V, Ordering), SearchError<X, EvaluationError<E>>>,
) -> Result<Option<(X, V)>, Error<X, D, E>>
where
    X: Coordinate,
    V: Copy,
{
    let SearchOptions {
        step,
        boundary_tolerance,
        max_evaluations,
        max_refinements,
    } = options.search;
    let forward = start < end;
    let increment = if forward { step } else { step.scaled(-1.0) };
    let mut remaining = max_evaluations;
    let mut sample = |at| {
        if remaining == 0 {
            return Err(SearchError::EvaluationLimit(at));
        }
        remaining -= 1;
        sign(at)
    };
    let search_error = |source| Error::Search { event, source };
    let (mut previous_value, mut previous_sign) = sample(start).map_err(search_error)?;
    for gap in sample_gaps(start, end, |x| {
        let next = x.shifted(increment);
        if let Some((at, _)) = rearm_after {
            if advances(x, at, forward) && advances(at, next, forward) {
                return at;
            }
        }
        next
    }) {
        let (previous, next) = gap.map_err(|at| search_error(SearchError::ScanStalled(at)))?;
        if !next.is_finite() {
            return Err(search_error(SearchError::ScanStalled(previous)));
        }
        let width = |a: X, b: X| absolute(b.difference(a));
        if let Some(minimum_width) = options.minimum_separation {
            if width(previous, next) >= minimum_width {
                let (start, end) = if forward {
                    (previous, next)
                } else {
                    (next, previous)
                };
                return Err(Error::InsufficientSampling { event, start, end });
            }
        }
        let (next_value, next_sign) = sample(next).map_err(search_error)?;
        let armed = rearm_after.is_none_or(|(at, approach)| {
            advances(at, previous, forward) || (at == previous && previous_sign != approach)
        });
        if armed && direction.accepts(previous_sign, next_sign, forward) {
            let (_, at) = refine_bracket(
                previous,
                next,
                true,
                max_refinements,
                |a, b| width(a, b) > boundary_tolerance,
                |a, b| a.shifted(b.difference(a).scaled(0.5)),
                |x| {
                    let (value, sign) = sample(x)?;
                    if sign == previous_sign {
                        previous_value = value;
                    }
                    Ok(sign == previous_sign)
                },
            )
            .map_err(search_error)?;
            return Ok(Some((at, previous_value)));
        }
        previous_value = next_value;
        previous_sign = next_sign;
    }
    Ok(None)
}
