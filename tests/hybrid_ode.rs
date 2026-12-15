// SPDX-License-Identifier: AGPL-3.0-only
// Copyright (C) 2026 Vallés Puig, Ramon

#![cfg(all(feature = "ode", feature = "alloc"))]

use approx::assert_abs_diff_eq;
use proptest::prelude::*;
use sinum::events::{SearchError, SearchOptions};
use sinum::ode::hybrid::{
    solve, Action, Direction, Error, EvaluationError, Event, Model, Occurrence, Options,
    Termination,
};
use sinum::ode::{
    Adaptive, AdaptiveMethod, AdaptiveOptions, ComponentTolerance, InitialStep, Point,
};
use std::cell::RefCell;

const ROOT_TOL: f64 = 1e-10;
// These fixtures are at most quadratic over each continuous segment. Cubic
// Hermite is exact in real arithmetic. This allowance covers accumulated
// binary64 roundoff on O(1) states and the propagated root bracket errors.
const ERROR: f64 = 2e-8;

fn options(method: AdaptiveMethod) -> Options<f64> {
    Options {
        method,
        adaptive: AdaptiveOptions {
            initial_step: InitialStep::Given(1.0),
            min_step: 0.0,
            max_step: 1.0,
            max_steps: 1_000,
            max_rejections: 100,
        },
        search: SearchOptions::new(0.125, ROOT_TOL),
        minimum_separation: None,
        max_events: 64,
    }
}

fn norm() -> ComponentTolerance<f64> {
    ComponentTolerance::new(1e-11, 1e-11).unwrap()
}

fn run_scalar(
    range: (f64, f64),
    config: Options<f64>,
    events: &mut [Event<'_, f64, f64, (), f64, &'static str>],
    observe: impl FnMut(Occurrence<'_, f64, f64>),
) -> Result<sinum::ode::hybrid::Outcome<f64, f64, ()>, Error<f64, &'static str, &'static str>> {
    solve(
        Point {
            x: range.0,
            state: range.0,
        },
        range.1,
        config,
        Model {
            mode: (),
            rhs: |_: &(), _, _: &f64| Ok(1.0),
        },
        norm(),
        events,
        observe,
    )
}

#[test]
fn analytic_terminal_state_and_crossing_direction() {
    for method in [AdaptiveMethod::Dopri5, AdaptiveMethod::Dop853] {
        let mut ignored = |_, y: &f64, _: &()| Ok(*y - 0.25);
        let mut root = |_, y: &f64, _: &()| Ok(*y - 0.37);
        let mut unexpected = |_, _: &f64, _: &()| panic!("wrong direction");
        let mut stop = |_, _: &f64, _: &()| {
            Ok(Action {
                terminate: true,
                ..Action::default()
            })
        };
        let mut events = [
            Event::root(Direction::Falling, &mut ignored, &mut unexpected),
            Event::root(Direction::Rising, &mut root, &mut stop),
        ];
        let result = run_scalar((0.0, 2.0), options(method), &mut events, |hit| {
            assert_eq!(hit.event, 1);
            assert_abs_diff_eq!(*hit.before, 0.37, epsilon = 2.0 * ROOT_TOL);
            assert_eq!(hit.before, hit.after);
        })
        .unwrap();
        assert_eq!(result.termination, Termination::Event(1));
        assert_eq!(result.events, 1);
        assert_abs_diff_eq!(result.end.x, 0.37, epsilon = 2.0 * ROOT_TOL);
    }
}

#[test]
fn ball_impacts_rearm_and_restart_both_methods() {
    let gravity = 9.81;
    let restitution = 0.8;
    let first = (2.0_f64 / gravity).sqrt();
    for method in [AdaptiveMethod::Dopri5, AdaptiveMethod::Dop853] {
        let mut surface = |_, y: &[f64; 2], _: &()| Ok::<_, &'static str>(y[0]);
        let mut bounce = |_, y: &[f64; 2], _: &()| {
            Ok(Action {
                state: Some([0.0, -restitution * y[1]]),
                ..Action::default()
            })
        };
        let mut config = options(method);
        config.search.step = 0.03125;
        let mut hits = Vec::new();
        let solution = solve(
            Point {
                x: 0.0,
                state: [1.0, 0.0],
            },
            2.0,
            config,
            Model {
                mode: (),
                rhs: |_: &(), _, y: &[f64; 2]| Ok::<_, &'static str>([y[1], -gravity]),
            },
            [norm(), norm()],
            &mut [Event::root(Direction::Falling, &mut surface, &mut bounce)],
            |hit| hits.push((hit.at, *hit.before, *hit.after)),
        )
        .unwrap();
        assert_eq!(solution.termination, Termination::Endpoint);
        assert_eq!(hits.len(), 3);
        let mut at = first;
        let mut incoming = -gravity * first;
        for (x, before, after) in hits {
            assert_abs_diff_eq!(x, at, epsilon = ERROR);
            assert_abs_diff_eq!(before[0], 0.0, epsilon = ERROR);
            assert_abs_diff_eq!(before[1], incoming, epsilon = ERROR);
            assert_eq!(after[0], 0.0);
            assert_abs_diff_eq!(after[1], -restitution * incoming, epsilon = ERROR);
            incoming *= restitution;
            at += -2.0 * incoming / gravity;
        }
    }
}

#[test]
fn scheduled_switch_restarts_rhs_and_dense_output() {
    for method in [AdaptiveMethod::Dopri5, AdaptiveMethod::Dop853] {
        let trace = RefCell::new(Vec::new());
        let mut switch = |_, _: &f64, _: &f64| {
            Ok::<_, &str>(Action {
                state: Some(5.0),
                mode: Some(-2.0),
                terminate: false,
            })
        };
        let mut threshold = |_, y: &f64, _: &f64| Ok(*y - 4.0);
        let mut stop = |_, _: &f64, _: &f64| {
            Ok(Action {
                terminate: true,
                ..Action::default()
            })
        };
        let mut events = [
            Event::scheduled(0.5, &mut switch),
            Event::root(Direction::Falling, &mut threshold, &mut stop),
        ];
        let result = solve(
            Point { x: 0.0, state: 0.0 },
            2.0,
            options(method),
            Model {
                mode: 1.0,
                rhs: |mode: &f64, x, y: &f64| {
                    trace.borrow_mut().push((x, *y, *mode));
                    Ok::<_, &str>(*mode)
                },
            },
            norm(),
            &mut events,
            |hit| {
                if hit.event == 0 {
                    assert_eq!(hit.at, 0.5);
                    assert_abs_diff_eq!(*hit.before, 0.5, epsilon = ERROR);
                    assert_eq!(*hit.after, 5.0);
                }
            },
        )
        .unwrap();
        assert_eq!(result.termination, Termination::Event(1));
        assert_abs_diff_eq!(result.end.x, 1.0, epsilon = ERROR);
        assert_abs_diff_eq!(result.end.state, 4.0, epsilon = ERROR);
        let trace = trace.into_inner();
        let first_new = trace.iter().position(|&(_, _, mode)| mode < 0.0).unwrap();
        assert_eq!(trace[first_new], (0.5, 5.0, -2.0));
        assert!(trace[..first_new].iter().all(|&(x, _, _)| x <= 0.5));
        assert!(trace[first_new..]
            .iter()
            .all(|&(x, _, mode)| x >= 0.5 && mode == -2.0));
    }
}

#[test]
fn simultaneous_actions_latch_and_newly_activated_use_registration_order() {
    let mut activated = |_, y: &f64, _: &()| Ok(*y - 4.0);
    let mut first_root = |x: f64, _: &f64, _: &()| Ok(x - 0.5);
    let mut second_root = |x: f64, _: &f64, _: &()| Ok(x - 0.5 - ROOT_TOL / 4.0);
    let mut increase = |_, y: &f64, _: &()| {
        Ok(Action {
            state: Some(y + 10.0),
            ..Action::default()
        })
    };
    let mut reset = |_, _: &f64, _: &()| {
        Ok(Action {
            state: Some(4.0),
            ..Action::default()
        })
    };
    let mut stop = |_, y: &f64, _: &()| {
        Ok(Action {
            state: Some(2.0 * y),
            terminate: true,
            ..Action::default()
        })
    };
    let mut later = |_, _: &f64, _: &()| panic!("terminal action did not stop delivery");
    let mut events = [
        Event::root(Direction::Rising, &mut activated, &mut increase),
        Event::root(Direction::Rising, &mut first_root, &mut reset),
        Event::root(Direction::Rising, &mut second_root, &mut stop),
        Event::scheduled(0.75, &mut later),
    ];
    let mut hits = Vec::new();
    let result = run_scalar(
        (0.0, 1.0),
        options(AdaptiveMethod::Dopri5),
        &mut events,
        |hit| {
            hits.push((hit.event, hit.at, *hit.before, *hit.after));
        },
    )
    .unwrap();
    assert_eq!(result.termination, Termination::Event(2));
    assert_abs_diff_eq!(hits[0].2, 0.5, epsilon = ERROR);
    assert_eq!((hits[0].0, hits[0].1, hits[0].3), (1, 0.5, 4.0));
    assert_eq!(hits[1..], [(0, 0.5, 4.0, 14.0), (2, 0.5, 14.0, 28.0)]);
}

#[test]
fn coarser_sampling_misses_a_short_run_and_conditional_check_rejects_it() {
    let mut root = |x: f64, _: &f64, _: &()| Ok((x - 0.3) * (0.32 - x));
    let mut stop = |_, _: &f64, _: &()| {
        Ok(Action {
            terminate: true,
            ..Action::default()
        })
    };
    let mut events = [Event::root(Direction::Rising, &mut root, &mut stop)];
    let mut config = options(AdaptiveMethod::Dopri5);
    let coarse = run_scalar((0.0, 1.0), config, &mut events, |_| {}).unwrap();
    assert_eq!(coarse.termination, Termination::Endpoint);
    config.minimum_separation = Some(0.019);
    assert!(matches!(
        run_scalar((0.0, 1.0), config, &mut events, |_| {}),
        Err(Error::InsufficientSampling { event: 0, .. })
    ));
    config.search.step = 0.005;
    let fine = run_scalar((0.0, 1.0), config, &mut events, |_| {}).unwrap();
    assert_eq!(fine.termination, Termination::Event(0));
    assert_abs_diff_eq!(fine.end.x, 0.3, epsilon = 2.0 * ROOT_TOL);
}

#[test]
fn backward_direction_endpoint_and_inverse_resets() {
    let mut mid = |x: f64, _: &f64, _: &()| Ok(x - 0.5);
    let mut final_root = |x: f64, _: &f64, _: &()| Ok(x);
    let mut initial_directional = |x: f64, _: &f64, _: &()| Ok(x - 1.0);
    let mut inverse = |_, y: &f64, _: &()| {
        Ok(Action {
            state: Some(y - 3.0),
            ..Action::default()
        })
    };
    let mut initial = |_, _: &f64, _: &()| Ok(Action::default());
    let mut at_end = initial;
    let mut root_end = initial;
    let mut ignored = |_, _: &f64, _: &()| panic!("directional initial root");
    let mut events = [
        Event::scheduled(0.0, &mut at_end),
        Event::root(Direction::Rising, &mut mid, &mut inverse),
        Event::scheduled(1.0, &mut initial),
        Event::root(Direction::Rising, &mut final_root, &mut root_end),
        Event::root(Direction::Rising, &mut initial_directional, &mut ignored),
    ];
    let mut hits = Vec::new();
    let solution = run_scalar(
        (1.0, 0.0),
        options(AdaptiveMethod::Dop853),
        &mut events,
        |hit| {
            hits.push((hit.event, hit.at));
        },
    )
    .unwrap();
    assert_eq!(hits, [(2, 1.0), (1, 0.5), (0, 0.0), (3, 0.0)]);
    assert_abs_diff_eq!(solution.end.state, -3.0, epsilon = ERROR);
}

#[test]
fn zero_plateau_and_zero_length_interval() {
    for end in [0.0, 2.0] {
        let mut zero = |_, _: &f64, _: &()| Ok(0.0);
        let mut never = zero;
        let mut reset = |_, _: &f64, _: &()| {
            Ok(Action {
                state: Some(4.0),
                ..Action::default()
            })
        };
        let mut fail = |_, _: &f64, _: &()| panic!("plateau is not a directional crossing");
        let mut events = [
            Event::root(Direction::Any, &mut zero, &mut reset),
            Event::root(Direction::Rising, &mut never, &mut fail),
        ];
        let outcome = run_scalar(
            (0.0, end),
            options(AdaptiveMethod::Dopri5),
            &mut events,
            |_| {},
        )
        .unwrap();
        assert_eq!(outcome.events, 1);
        assert_abs_diff_eq!(outcome.end.state, end + 4.0, epsilon = ERROR);
        if end == 0.0 {
            assert_eq!(outcome.diagnostics.evaluations, 0);
        }
    }
}

#[test]
fn search_failures_preserve_coordinate_and_source() {
    let mut config = options(AdaptiveMethod::Dopri5);
    let mut root = |x: f64, _: &f64, _: &()| Ok(x - 0.33);
    let mut action = |_, _: &f64, _: &()| Ok(Action::default());
    config.search.max_refinements = 0;
    assert!(matches!(
        run_scalar(
            (0.0, 1.0),
            config,
            &mut [Event::root(Direction::Any, &mut root, &mut action)],
            |_| {}
        ),
        Err(Error::Search {
            event: 0,
            source: SearchError::RefinementLimit { .. }
        })
    ));
    config.search.max_evaluations = 1;
    assert!(matches!(
        run_scalar(
            (0.0, 1.0),
            config,
            &mut [Event::root(Direction::Any, &mut root, &mut action)],
            |_| {}
        ),
        Err(Error::Search {
            event: 0,
            source: SearchError::EvaluationLimit(0.125)
        })
    ));
    config.search.max_evaluations = 100;
    let mut nonfinite = |x, _: &f64, _: &()| Ok(if x == 0.0 { 1.0 } else { f64::NAN });
    assert!(matches!(
        run_scalar(
            (0.0, 1.0),
            config,
            &mut [Event::root(Direction::Any, &mut nonfinite, &mut action)],
            |_| {}
        ),
        Err(Error::Search {
            event: 0,
            source: SearchError::NonFiniteValue(0.125)
        })
    ));
    let mut failed = |_, _: &f64, _: &()| Err("indicator failed");
    assert!(matches!(
        run_scalar(
            (0.0, 1.0),
            config,
            &mut [Event::root(Direction::Any, &mut failed, &mut action)],
            |_| {}
        ),
        Err(Error::Search {
            event: 0,
            source: SearchError::Evaluation {
                at: 0.0,
                source: EvaluationError::Indicator("indicator failed"),
            }
        })
    ));
}

#[test]
fn action_errors_and_cumulative_limits() {
    let mut config = options(AdaptiveMethod::Dopri5);
    let mut fail = |_, _: &f64, _: &()| Err("reset failed");
    assert!(matches!(
        run_scalar(
            (0.0, 1.0),
            config,
            &mut [Event::scheduled(0.5, &mut fail)],
            |_| {}
        ),
        Err(Error::Action {
            event: 0,
            at: 0.5,
            source: "reset failed"
        })
    ));
    let mut nan = |_, _: &f64, _: &()| {
        Ok(Action {
            state: Some(f64::NAN),
            ..Action::default()
        })
    };
    assert!(matches!(
        run_scalar(
            (0.0, 1.0),
            config,
            &mut [Event::scheduled(0.5, &mut nan)],
            |_| {}
        ),
        Err(Error::InvalidReset { event: 0, at: 0.5 })
    ));
    let mut first = |_, _: &f64, _: &()| Ok(Action::default());
    let mut second = first;
    config.max_events = 1;
    for at in [0.25, 0.5] {
        let mut events = [
            Event::scheduled(0.25, &mut first),
            Event::scheduled(at, &mut second),
        ];
        let mut observed = 0;
        assert!(
            matches!(run_scalar((0.0, 1.0), config, &mut events, |_| observed += 1),
            Err(Error::EventLimit { event: 1, at: limit }) if limit == at)
        );
        assert_eq!(observed, 1);
    }
    config.adaptive.max_steps = 1;
    assert!(
        matches!(run_scalar((0.0, 1.0), config, &mut [Event::scheduled(0.5, &mut first)], |_| {}),
        Err(Error::Ode(failure)) if failure.error == sinum::ode::Error::StepLimit
            && failure.diagnostics.accepted == 1)
    );
}

#[test]
fn invalid_options_stalled_coordinates_and_derivative_failures() {
    use sinum::ode::Error as OdeError;
    let mut config = options(AdaptiveMethod::Dop853);
    let mut action = |_, _: &f64, _: &()| panic!("invalid configuration cannot deliver events");
    assert!(matches!(
        run_scalar(
            (0.0, 1.0),
            config,
            &mut [Event::scheduled(f64::INFINITY, &mut action)],
            |_| {}
        ),
        Err(Error::InvalidSchedule { event: 0, .. })
    ));
    config.search.boundary_tolerance = 0.0;
    assert!(matches!(
        run_scalar((0.0, 1.0), config, &mut [], |_| {}),
        Err(Error::InvalidOptions)
    ));
    config.search.boundary_tolerance = ROOT_TOL;
    let x = 2.0_f64.powi(53);
    assert!(matches!(run_scalar((x, x + 4.0), config, &mut [], |_| {}),
        Err(Error::Ode(failure)) if failure.error == OdeError::NoProgress));
    config.adaptive.initial_step = InitialStep::Given(4.0);
    config.adaptive.max_step = 4.0;
    let mut root = |_, _: &f64, _: &()| Ok(1.0);
    assert!(matches!(run_scalar((x, x + 4.0), config,
        &mut [Event::root(Direction::Any, &mut root, &mut action)], |_| {}),
        Err(Error::Search { source: SearchError::ScanStalled(at), .. }) if at == x));
    let result = solve(
        Point { x: 0.0, state: 0.0 },
        1.0,
        config,
        Model {
            mode: (),
            rhs: |_: &(), _, _: &f64| Err("rhs failed"),
        },
        norm(),
        &mut [] as &mut [Event<'_, f64, f64, (), f64, &str>],
        |_| {},
    );
    assert!(
        matches!(result, Err(Error::Ode(failure)) if failure.error == OdeError::Derivative("rhs failed")
        && failure.diagnostics.evaluations == 1)
    );
}

#[test]
fn event_free_diagnostics_match_the_ordinary_solver() {
    for method in [AdaptiveMethod::Dopri5, AdaptiveMethod::Dop853] {
        let config = options(method);
        let hybrid = run_scalar((0.0, 2.0), config, &mut [], |_| {}).unwrap();
        let ordinary = Adaptive::new(
            method,
            |_, _: &f64| Ok::<_, &str>(1.0),
            norm(),
            Point { x: 0.0, state: 0.0 },
            2.0,
            config.adaptive,
        )
        .unwrap()
        .solve()
        .unwrap();
        assert_eq!(hybrid.end, ordinary.end);
        assert_eq!(hybrid.diagnostics, ordinary.diagnostics);
    }
}

proptest! {
    #[test]
    fn scheduled_resets_are_ordered_deterministic_and_stop(
        first in 0.125_f64..0.375,
        second in 0.625_f64..0.875,
        reset in -10.0_f64..10.0,
        backward in any::<bool>(),
    ) {
        let range = if backward { (1.0, 0.0) } else { (0.0, 1.0) };
        let (early, late) = if backward { (second, first) } else { (first, second) };
        let mut replace = |_, _: &f64, _: &()| Ok(Action { state: Some(reset), ..Action::default() });
        let mut terminate = |_, _: &f64, _: &()| Ok(Action { terminate: true, ..Action::default() });
        let mut at_end = |_, _: &f64, _: &()| panic!("integration ran after termination");
        let mut events = [
            Event::scheduled(late, &mut terminate),
            Event::scheduled(early, &mut replace),
            Event::scheduled(range.1, &mut at_end),
        ];
        let mut histories = Vec::new();
        for _ in 0..2 {
            let mut observed = Vec::new();
            let result = run_scalar(range, options(AdaptiveMethod::Dopri5), &mut events, |hit| {
                observed.push((hit.event, hit.at));
            }).unwrap();
            prop_assert_eq!(&observed, &[(1, early), (0, late)]);
            prop_assert!(observed.iter().all(|&(_, at)| (0.0..=1.0).contains(&at)));
            prop_assert_eq!(result.termination, Termination::Event(0));
            prop_assert_eq!(result.end.x, late);
            prop_assert!((result.end.state - (reset + late - early)).abs() <= ERROR);
            histories.push((result, observed));
        }
        prop_assert_eq!(&histories[0], &histories[1]);
    }
}

#[test]
fn affine_qtty_coordinates_group_schedule_and_root_and_restart() {
    use qtty::{Meter, Second};
    use sinum::ode::Coordinate;

    #[derive(Debug, Clone, Copy, PartialEq, PartialOrd)]
    struct Epoch(Second);
    impl Coordinate for Epoch {
        type Step = Second;
        fn shifted(self, step: Second) -> Self {
            Self(self.0 + step)
        }
        fn difference(self, earlier: Self) -> Second {
            self.0 - earlier.0
        }
        fn is_finite(self) -> bool {
            self.0.is_finite()
        }
    }

    let epoch = |x| Epoch(Second::new(x));
    let boundary = epoch(100.5);
    let mut calibrate = |_, _: &Meter, _: &()| {
        Ok::<_, &str>(Action {
            state: Some(Meter::new(1.0)),
            ..Action::default()
        })
    };
    let mut threshold = |x: Epoch, _: &Meter, _: &()| Ok(x.difference(epoch(100.499_999)));
    let mut root = |_, old: &Meter, _: &()| {
        Ok(Action {
            state: Some(*old + Meter::new(1.0)),
            ..Action::default()
        })
    };
    let mut hits = Vec::new();
    let result = solve(
        Point {
            x: epoch(100.0),
            state: Meter::zero(),
        },
        epoch(101.0),
        Options {
            method: AdaptiveMethod::Dopri5,
            adaptive: AdaptiveOptions {
                initial_step: InitialStep::Given(Second::new(1.0)),
                min_step: Second::zero(),
                max_step: Second::new(1.0),
                max_steps: 10,
                max_rejections: 10,
            },
            search: SearchOptions::new(Second::new(0.125), Second::new(1e-5)),
            minimum_separation: None,
            max_events: 8,
        },
        Model {
            mode: (),
            rhs: |_: &(), _: Epoch, _: &Meter| Ok::<_, &str>(Meter::new(2.0) / Second::new(1.0)),
        },
        ComponentTolerance::new(Meter::new(1e-11), 0.0).unwrap(),
        &mut [
            Event::scheduled(boundary, &mut calibrate),
            Event::root(Direction::Rising, &mut threshold, &mut root),
        ],
        |hit| hits.push((hit.event, hit.at, *hit.after)),
    )
    .unwrap();
    assert_eq!(
        hits,
        [
            (0, boundary, Meter::new(1.0)),
            (1, boundary, Meter::new(2.0))
        ]
    );
    assert_abs_diff_eq!(result.end.state.value(), 3.0, epsilon = ERROR);
}

#[test]
fn same_coordinate_reset_cycle_delivers_each_registration_once() {
    let mut up = |_, y: &f64, _: &()| Ok(*y);
    let mut down = up;
    let mut initial = |_, _: &f64, _: &()| {
        Ok(Action {
            state: Some(1.0),
            ..Action::default()
        })
    };
    let mut negative = |_, _: &f64, _: &()| {
        Ok(Action {
            state: Some(-1.0),
            ..Action::default()
        })
    };
    let mut positive = initial;
    let mut events = [
        Event::scheduled(-1.0, &mut initial),
        Event::root(Direction::Rising, &mut up, &mut negative),
        Event::root(Direction::Falling, &mut down, &mut positive),
    ];
    let mut hits = Vec::new();
    let outcome = run_scalar(
        (-1.0, 0.0),
        options(AdaptiveMethod::Dopri5),
        &mut events,
        |hit| {
            hits.push((hit.event, hit.at));
        },
    )
    .unwrap();
    assert_eq!(hits, [(0, -1.0), (1, -1.0), (2, -1.0)]);
    assert_abs_diff_eq!(outcome.end.state, 2.0, epsilon = ERROR);
}

#[test]
fn repeated_scheduled_resets_and_a_root_at_an_accepted_endpoint() {
    let mut add_two = |_, y: &f64, _: &()| {
        Ok(Action {
            state: Some(y + 2.0),
            ..Action::default()
        })
    };
    let mut add_again = add_two;
    let mut step_endpoint = |x: f64, _: &f64, _: &()| Ok(x - 0.75);
    let mut count_root = |_, _: &f64, _: &()| Ok(Action::default());
    let mut config = options(AdaptiveMethod::Dopri5);
    config.adaptive.initial_step = InitialStep::Given(0.25);
    config.adaptive.max_step = 0.25;
    let mut hits = Vec::new();
    let outcome = run_scalar(
        (0.0, 1.0),
        config,
        &mut [
            Event::scheduled(0.5, &mut add_again),
            Event::root(Direction::Rising, &mut step_endpoint, &mut count_root),
            Event::scheduled(0.25, &mut add_two),
        ],
        |hit| hits.push((hit.event, hit.at, *hit.before, *hit.after)),
    )
    .unwrap();
    let exact = [
        (2, 0.25, 0.25, 2.25),
        (0, 0.5, 2.5, 4.5),
        (1, 0.75, 4.75, 4.75),
    ];
    assert_eq!(hits.len(), exact.len());
    for (observed, expected) in hits.into_iter().zip(exact) {
        assert_eq!((observed.0, observed.1), (expected.0, expected.1));
        assert_abs_diff_eq!(observed.2, expected.2, epsilon = ERROR);
        assert_abs_diff_eq!(observed.3, expected.3, epsilon = ERROR);
    }
    assert_abs_diff_eq!(outcome.end.state, 5.0, epsilon = ERROR);
}

#[test]
fn refinement_reports_when_adjacent_coordinates_have_no_midpoint() {
    let x = 2.0_f64.powi(53);
    let mut config = options(AdaptiveMethod::Dopri5);
    config.adaptive.initial_step = InitialStep::Given(4.0);
    config.adaptive.max_step = 4.0;
    config.search.step = 2.0;
    let mut root = |at: f64, _: &f64, _: &()| Ok((at - x) - 1.0);
    let mut action = |_, _: &f64, _: &()| panic!("unresolved bracket delivered");
    assert!(matches!(
        run_scalar((x, x + 4.0), config,
            &mut [Event::root(Direction::Rising, &mut root, &mut action)], |_| {}),
        Err(Error::Search { source: SearchError::RefinementStalled { start, end }, .. })
            if start == x && end == x + 2.0
    ));
}

#[test]
fn reset_or_mode_change_rearms_inside_first_gap_in_both_directions() {
    for backward in [false, true] {
        for switch_mode in [false, true] {
            let (start, end, offset) = if backward {
                (1.0, 0.0, -0.04)
            } else {
                (0.0, 1.0, 0.04)
            };
            let mut indicator = |_, y: &f64, mode: &f64| Ok::<_, &str>(*y - *mode);
            let mut delivered = 0;
            let mut action = |_, _: &f64, _: &f64| {
                delivered += 1;
                Ok(if delivered == 2 {
                    Action {
                        terminate: true,
                        ..Action::default()
                    }
                } else if switch_mode {
                    Action {
                        mode: Some(0.37 + offset),
                        ..Action::default()
                    }
                } else {
                    Action {
                        state: Some(0.37 - offset),
                        ..Action::default()
                    }
                })
            };
            let mut hits = Vec::new();
            let result = solve(
                Point {
                    x: start,
                    state: start,
                },
                end,
                options(AdaptiveMethod::Dopri5),
                Model {
                    mode: 0.37,
                    rhs: |_: &f64, _, _: &f64| Ok::<_, &str>(1.0),
                },
                norm(),
                &mut [Event::root(Direction::Rising, &mut indicator, &mut action)],
                |hit| hits.push(hit.at),
            )
            .unwrap();
            assert_eq!(result.termination, Termination::Event(0));
            assert_eq!(hits.len(), 2);
            assert_abs_diff_eq!(hits[0], 0.37, epsilon = 2.0 * ROOT_TOL);
            assert_abs_diff_eq!(hits[1], 0.37 + offset, epsilon = 3.0 * ROOT_TOL);
        }
    }
}

#[test]
fn grouped_no_op_does_not_repeat_an_approximate_root() {
    let mut config = options(AdaptiveMethod::Dopri5);
    // Deliberately loose bracket, so the second candidate is later than
    // the selected group coordinate and still has its approach sign there.
    config.search.boundary_tolerance = 0.02;
    let mut first = |x: f64, _: &f64, _: &()| Ok(x - 0.24);
    let mut second = |x: f64, _: &f64, _: &()| Ok(x - 0.26);
    let mut keep = |_, _: &f64, _: &()| Ok(Action::default());
    let mut keep_second = keep;
    let mut schedule = keep;
    let mut hits = Vec::new();
    let result = run_scalar(
        (0.0, 1.0),
        config,
        &mut [
            Event::root(Direction::Any, &mut first, &mut keep),
            Event::scheduled(0.245, &mut schedule),
            Event::root(Direction::Any, &mut second, &mut keep_second),
        ],
        |hit| hits.push((hit.event, hit.at)),
    )
    .unwrap();
    // The schedule precedes the second root, so those two deliveries remain
    // separate. The first root is grouped with the schedule.
    assert_eq!(result.events, 3);
    assert_eq!(&hits[..2], &[(0, 0.245), (1, 0.245)]);
    assert!((0.26..=0.28).contains(&hits[2].1));

    hits.clear();
    let result = run_scalar(
        (0.0, 1.0),
        config,
        &mut [
            Event::root(Direction::Any, &mut first, &mut keep),
            Event::root(Direction::Any, &mut second, &mut keep_second),
        ],
        |hit| hits.push((hit.event, hit.at)),
    )
    .unwrap();
    assert_eq!(result.events, 2);
    assert_eq!(hits, [(0, 0.25), (1, 0.25)]);
}

#[test]
fn isolated_no_op_can_find_another_crossing_in_the_first_gap() {
    let mut root = |x: f64, _: &f64, _: &()| Ok((x - 0.24) * (0.29 - x));
    let mut keep = |_, _: &f64, _: &()| Ok(Action::default());
    let mut hits = Vec::new();
    run_scalar(
        (0.0, 0.32),
        options(AdaptiveMethod::Dopri5),
        &mut [Event::root(Direction::Any, &mut root, &mut keep)],
        |hit| hits.push(hit.at),
    )
    .unwrap();
    assert_eq!(hits.len(), 2);
    assert_abs_diff_eq!(hits[0], 0.24, epsilon = 2.0 * ROOT_TOL);
    assert_abs_diff_eq!(hits[1], 0.29, epsilon = 2.0 * ROOT_TOL);
}
