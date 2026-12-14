// SPDX-License-Identifier: AGPL-3.0-only
// Copyright (C) 2026 Vallés Puig, Ramon

#![cfg(feature = "ode")]

use core::convert::Infallible;
use qtty::{Kilometer, Meter, Quantity, Second, Unit};
use sinum::ode::{
    rk4_integrate, rk4_step, rms, Adaptive, AdaptiveMethod, AdaptiveOptions, ComponentTolerance,
    Coordinate, DenseError, Error, InitialStep, Linear, OdeState, Point,
};

const METHODS: [AdaptiveMethod; 2] = [AdaptiveMethod::Dopri5, AdaptiveMethod::Dop853];

fn options(max_step: f64) -> AdaptiveOptions<f64> {
    AdaptiveOptions {
        initial_step: InitialStep::Given(max_step),
        min_step: 0.0,
        max_step,
        max_steps: 10_000,
        max_rejections: 100,
    }
}

fn exp_rhs(_: f64, y: &f64) -> Result<f64, Infallible> {
    Ok(*y)
}

#[test]
fn rk4_non_autonomous_stage_coordinates_backward_and_partial_step() {
    // y' = 3x², y = x³ + 1. Simpson's equivalent quadrature is exact.
    for (start, end) in [(0.0_f64, 1.0_f64), (1.0, 0.0), (0.0, 1e-12)] {
        let rhs = |x, _: &f64| Ok::<_, Infallible>(3.0 * x * x);
        let y0 = if end == 1e-12 {
            0.0
        } else {
            start.powi(3) + 1.0
        };
        let solved = rk4_integrate(
            rhs,
            Point {
                x: start,
                state: y0,
            },
            end,
            0.3,
            10,
        )
        .unwrap();
        assert_eq!(solved.end.x, end);
        if end == 1e-12 {
            assert!((solved.end.state / 1e-36 - 1.0).abs() < 1e-14);
        } else {
            assert!((solved.end.state - (end.powi(3) + 1.0)).abs() < 1e-14);
            assert_eq!(solved.diagnostics.accepted, 4);
        }
        assert_eq!(
            solved.diagnostics.evaluations,
            4 * solved.diagnostics.accepted
        );
    }
}

#[test]
fn global_convergence_orders_in_smooth_problem() {
    // y'=y, y(0)=1, with exact solution exp(1). Halve an exactly
    // representable step. Use a smaller starting step for DOPRI5 to
    // distinguish its pre-asymptotic behavior from fourth-order RK4.
    let rk4_error = |h| {
        let s = rk4_integrate(exp_rhs, Point { x: 0.0, state: 1.0 }, 1.0, h, 8).unwrap();
        (s.end.state - core::f64::consts::E).abs()
    };
    let ratio = rk4_error(0.5) / rk4_error(0.25);
    assert!((12.0..18.0).contains(&ratio), "RK4 ratio {ratio}");

    for (method, step, band) in [
        (AdaptiveMethod::Dopri5, 0.125, 25.0..35.0),
        (AdaptiveMethod::Dop853, 0.5, 150.0..330.0),
    ] {
        let error = |h| {
            let config = AdaptiveOptions {
                min_step: h,
                ..options(h)
            };
            let s = Adaptive::new(
                method,
                exp_rhs,
                ComponentTolerance::new(1.0, 0.0).unwrap(),
                Point { x: 0.0, state: 1.0 },
                1.0,
                config,
            )
            .unwrap()
            .solve()
            .unwrap();
            assert_eq!(s.diagnostics.rejected, 0);
            (s.end.state - core::f64::consts::E).abs()
        };
        let ratio = error(step) / error(step / 2.0);
        assert!(band.contains(&ratio), "{method:?} ratio {ratio}");
    }
}

#[test]
fn adaptive_tolerance_rejection_recovery_and_slope_reuse() {
    for method in METHODS {
        // Coupled linear system. The first state grows, the
        // small second component decays and is driven by the first.
        // y0 = exp(x), y1 = 1e-9 * (exp(x) + exp(-x)).
        let rhs = |_: f64, y: &[f64; 2]| Ok::<_, Infallible>([y[0], 2e-9 * y[0] - y[1]]);
        let check = |rtol, initial_step| {
            let tol = [
                ComponentTolerance::new(rtol * 0.01, rtol).unwrap(),
                ComponentTolerance::new(rtol * 1e-11, rtol).unwrap(),
            ];
            let result = Adaptive::new(
                method,
                rhs,
                tol,
                Point {
                    x: 0.0,
                    state: [1.0, 2e-9],
                },
                4.0,
                AdaptiveOptions {
                    initial_step,
                    ..options(4.0)
                },
            )
            .unwrap()
            .solve()
            .unwrap();
            assert_eq!(result.end.x, 4.0);
            let d = result.diagnostics;
            let probe = u64::from(matches!(initial_step, InitialStep::Estimate));
            let expected = match method {
                AdaptiveMethod::Dopri5 => 1 + probe + 6 * (d.accepted + d.rejected),
                AdaptiveMethod::Dop853 => 1 + probe + 12 * d.accepted + 11 * d.rejected,
                _ => unreachable!(),
            };
            assert_eq!(d.evaluations, expected);
            let expected = [4.0_f64.exp(), 1e-9 * (4.0_f64.exp() + (-4.0_f64).exp())];
            let error = rms(result
                .end
                .state
                .iter()
                .zip(expected)
                .map(|(value, reference)| value / reference - 1.0));
            (d, error)
        };
        let (loose, loose_error) = check(1e-5, InitialStep::Given(4.0));
        let (tight, tight_error) = check(1e-10, InitialStep::Given(4.0));
        assert!(tight.rejected > 0 && tight.accepted > loose.accepted);
        assert!(tight_error < loose_error * 0.05 && tight_error < 2e-9);
        let (_, auto_error) = check(1e-9, InitialStep::Estimate);
        assert!(auto_error < 2e-8);
    }
}

#[test]
fn harmonic_oscillator_backward_dense_output_and_owned_segment() {
    // y' = (v, -y); exact solution (cos(x), -sin(x)).
    for method in METHODS {
        let tol = [ComponentTolerance::new(1e-11, 1e-10).unwrap(); 2];
        let mut solver = Adaptive::new(
            method,
            |_: f64, y: &[f64; 2]| Ok::<_, Infallible>([y[1], -y[0]]),
            tol,
            Point {
                x: 1.0,
                state: [1.0_f64.cos(), -1.0_f64.sin()],
            },
            0.0,
            options(0.08),
        )
        .unwrap();
        let first = solver.advance().unwrap().unwrap().to_owned();
        let endpoint = first.as_step().end().x;
        let halfway = f64::midpoint(1.0, endpoint);
        assert_eq!(
            first.evaluate(1.0).unwrap().as_ref(),
            &[1.0_f64.cos(), -1.0_f64.sin()]
        );
        assert_eq!(
            first.evaluate(endpoint).unwrap().as_ref(),
            &first.as_step().end().state
        );
        assert_eq!(first.evaluate(1.01), Err(DenseError::OutsideStep));
        assert_eq!(first.evaluate(f64::NAN), Err(DenseError::OutsideStep));
        let sample = first.evaluate(halfway).unwrap();
        assert!((sample.as_ref()[0] - halfway.cos()).abs() < 1e-7);
        let end = solver.solve().unwrap().end;
        assert_eq!(end.x, 0.0);
        assert!((end.state[0] - 1.0).abs() < 1e-9);
        assert!(end.state[1].abs() < 1e-9);
    }
}

#[test]
fn hermite_interpolation_has_fourth_order_local_accuracy() {
    let interpolation_error = |h| {
        let mut solver = Adaptive::new(
            AdaptiveMethod::Dop853,
            exp_rhs,
            ComponentTolerance::new(1.0, 0.0).unwrap(),
            Point { x: 0.0, state: 1.0 },
            h,
            options(h),
        )
        .unwrap();
        let step = solver.advance().unwrap().unwrap();
        let middle = h / 2.0;
        (step.evaluate(middle).unwrap().as_ref() - middle.exp()).abs()
    };
    let ratio = interpolation_error(0.125) / interpolation_error(0.0625);
    assert!((15.0..18.0).contains(&ratio), "Hermite ratio {ratio}");
}

#[derive(Clone, Copy, PartialEq, PartialOrd)]
struct Station(Meter);

impl Coordinate for Station {
    type Step = Meter;

    fn shifted(self, step: Meter) -> Self {
        Self(self.0 + step)
    }

    fn difference(self, earlier: Self) -> Meter {
        self.0 - earlier.0
    }

    fn is_finite(self) -> bool {
        self.0.is_finite()
    }
}

#[test]
fn typed_affine_non_time_coordinate_and_distinct_derivative() {
    // Elapsed time at station x when inverse speed grows linearly.
    let start = Station(Meter::new(20.0));
    let end = Station(Meter::new(30.0));
    let rhs = |x: Station, _: &Second| {
        let traversed = x.difference(start).value();
        Ok::<_, Infallible>(Second::new(0.2 + 0.01 * traversed) / Meter::new(1.0))
    };
    let mut solver = Adaptive::new(
        AdaptiveMethod::Dop853,
        rhs,
        ComponentTolerance::new(Second::new(1e-12), 1e-10).unwrap(),
        Point {
            x: start,
            state: Second::new(0.0),
        },
        end,
        AdaptiveOptions {
            initial_step: InitialStep::Given(Meter::new(10.0)),
            min_step: Meter::zero(),
            max_step: Meter::new(10.0),
            max_steps: 10,
            max_rejections: 10,
        },
    )
    .unwrap();
    let step = solver.advance().unwrap().unwrap();
    let sample = step.evaluate(Station(Meter::new(25.0))).unwrap();
    assert!((sample.as_ref().value() - 1.125).abs() < 2e-14);
    assert!((step.end().state.value() - 2.5).abs() < 2e-14);
    assert_eq!(step.end().x.0, end.0);
}

#[derive(Clone, Copy)]
struct Pair<U: Unit> {
    distance: Quantity<U>,
    time: Second,
}

impl<U: Unit> Linear for Pair<U> {
    fn plus(&self, rhs: &Self) -> Self {
        Self {
            distance: self.distance + rhs.distance,
            time: self.time + rhs.time,
        }
    }

    fn scaled(&self, factor: f64) -> Self {
        Self {
            distance: self.distance * factor,
            time: self.time * factor,
        }
    }

    fn is_finite(&self) -> bool {
        self.distance.is_finite() && self.time.is_finite()
    }
}

impl<U: Unit> OdeState<f64> for Pair<U> {
    type Derivative = Self;
    type Increment = Self;

    fn increment(derivative: &Self, step: f64) -> Self {
        derivative.scaled(step)
    }

    fn shifted(&self, increment: &Self) -> Self {
        self.plus(increment)
    }

    fn difference(&self, other: &Self) -> Self {
        Self {
            distance: self.distance - other.distance,
            time: self.time - other.time,
        }
    }

    fn is_finite(&self) -> bool {
        Linear::is_finite(self)
    }
}

#[test]
fn heterogeneous_error_norm_is_invariant_to_equivalent_units() {
    // d' = -d, t' = t, with respect to a dimensionless parameter.
    fn solve<U: Unit>(method: AdaptiveMethod, meters: Quantity<U>) -> (Pair<U>, u64, u64) {
        let distance_tol = ComponentTolerance::new(meters * 1e-9, 1e-10).unwrap();
        let time_tol = ComponentTolerance::new(Second::new(1e-12), 1e-9).unwrap();
        let norm = |old: &Pair<U>, new: &Pair<U>, error: &Pair<U>| {
            rms([
                distance_tol.normalized(old.distance, new.distance, error.distance),
                time_tol.normalized(old.time, new.time, error.time),
            ])
        };
        let out = Adaptive::new(
            method,
            |_: f64, y: &Pair<U>| {
                Ok::<_, Infallible>(Pair {
                    distance: -y.distance,
                    time: y.time,
                })
            },
            norm,
            Point {
                x: 0.0,
                state: Pair {
                    distance: meters * 2000.0,
                    time: Second::new(0.003),
                },
            },
            2.0,
            AdaptiveOptions {
                initial_step: InitialStep::Estimate,
                ..options(2.0)
            },
        )
        .unwrap()
        .solve()
        .unwrap();
        (
            out.end.state,
            out.diagnostics.accepted,
            out.diagnostics.rejected,
        )
    }

    for method in METHODS {
        let (m, ma, mr) = solve(method, Meter::new(1.0));
        let (km, ka, kr) = solve(method, Kilometer::new(0.001));
        assert_eq!((ma, mr), (ka, kr));
        assert!((m.distance.value() - km.distance.value() * 1000.0).abs() < 1e-11);
        assert!((m.time.value() - km.time.value()).abs() < 1e-14);
        assert!((m.distance.value() - 2000.0 * (-2.0_f64).exp()).abs() < 1e-6);
        assert!((m.time.value() - 0.003 * 2.0_f64.exp()).abs() < 1e-10);
    }
}

#[test]
fn f32_states_and_typed_increments() {
    let rhs = |_: f32, y: &f32| Ok::<_, Infallible>(-*y);
    let s = rk4_integrate(rhs, Point { x: 0.0, state: 1.0 }, 1.0, 0.1, 16).unwrap();
    assert!((s.end.state - (-1.0_f32).exp()).abs() < 8e-7);

    type Seconds32 = Quantity<qtty::unit::Second, f32>;
    type Meters32 = Quantity<qtty::unit::Meter, f32>;
    let rhs =
        |_: Meters32, _: &Seconds32| Ok::<_, Infallible>(Seconds32::new(0.5) / Meters32::new(1.0));
    let step = rk4_step(
        rhs,
        &Point {
            x: Meters32::new(1.0),
            state: Seconds32::new(2.0),
        },
        Meters32::new(-1.0),
    )
    .unwrap();
    assert_eq!(step.end.state, Seconds32::new(1.5));
}

#[test]
fn failure_semantics_and_diagnostics() {
    let start = Point { x: 0.0, state: 1.0 };
    let calls = core::cell::Cell::new(0);
    let failing = |x, _: &f64| {
        calls.set(calls.get() + 1);
        if x > 0.0 {
            Err("model domain")
        } else {
            Ok(1.0)
        }
    };
    let zero = rk4_integrate(failing, start, 0.0, 0.2, 1).unwrap();
    assert_eq!(zero.end, start);
    assert_eq!(calls.get(), 0);

    let failure = rk4_step(failing, &start, 1.0).unwrap_err();
    assert_eq!(failure.error, Error::Derivative("model domain"));
    assert_eq!(failure.diagnostics.evaluations, 2);
    assert_eq!(failure.diagnostics.accepted, 0);

    assert_eq!(
        rk4_step(exp_rhs, &start, 0.0).unwrap_err().error,
        Error::InvalidOptions
    );
    assert_eq!(
        rk4_integrate(exp_rhs, start, 1.0, 0.2, 1)
            .unwrap_err()
            .error,
        Error::StepLimit
    );
    assert_eq!(
        rk4_integrate(exp_rhs, start, f64::NAN, 1.0, 1)
            .unwrap_err()
            .error,
        Error::InvalidInterval
    );
    assert_eq!(
        rk4_step(exp_rhs, &Point { x: 1e20, ..start }, 1.0)
            .unwrap_err()
            .error,
        Error::NoProgress
    );
    assert_eq!(
        rk4_step(|_, _: &f64| Ok::<_, Infallible>(f64::INFINITY), &start, 1.0)
            .unwrap_err()
            .error,
        Error::NonFiniteDerivative,
    );
    assert_eq!(
        rk4_step(|_, _: &f64| Ok::<_, Infallible>(f64::MAX), &start, 10.0)
            .unwrap_err()
            .error,
        Error::NonFiniteState,
    );

    for method in METHODS {
        let tol = ComponentTolerance::new(1e-15, 0.0).unwrap();
        let config = AdaptiveOptions {
            max_rejections: 0,
            ..options(1.0)
        };
        let mut solver = Adaptive::new(method, exp_rhs, tol, start, 1.0, config).unwrap();
        let error = solver.advance().err().unwrap();
        assert_eq!(error.error, Error::RejectionLimit);
        assert_eq!(error.diagnostics.rejected, 1);
        assert_eq!(*solver.current(), start);
        assert_eq!(solver.advance().err().unwrap().error, Error::Stopped);

        let config = AdaptiveOptions {
            min_step: 2.0,
            ..options(2.0)
        };
        let err = Adaptive::new(method, exp_rhs, tol, start, 1.0, config)
            .unwrap()
            .solve()
            .unwrap_err();
        assert_eq!(err.error, Error::AccuracyUnachievable);

        let invalid_norm = |_: &f64, _: &f64, _: &f64| f64::NAN;
        let err = Adaptive::new(method, exp_rhs, invalid_norm, start, 1.0, options(1.0))
            .unwrap()
            .solve()
            .unwrap_err();
        assert_eq!(err.error, Error::InvalidErrorEstimate);

        let config = AdaptiveOptions {
            initial_step: InitialStep::Estimate,
            ..options(1.0)
        };
        let err = Adaptive::new(method, failing, tol, start, 1.0, config)
            .unwrap()
            .solve()
            .unwrap_err();
        assert_eq!(err.error, Error::Derivative("model domain"));
        assert_eq!(err.diagnostics.evaluations, 2);
    }
}

#[test]
fn invalid_tolerances_and_stable_rms() {
    for (a, r) in [
        (0.0, 0.0),
        (-1.0, 0.1),
        (1.0, -0.1),
        (1.0, f64::NAN),
        (f64::INFINITY, 0.0),
    ] {
        assert!(ComponentTolerance::new(a, r).is_err());
    }
    assert!(rms([]).is_nan());
    assert!(rms([f64::NAN]).is_nan());
    assert_eq!(rms([f64::MAX, f64::MAX]), f64::MAX);
    assert_eq!(rms([1e-300, -1e-300]), 1e-300);
    let tolerance = ComponentTolerance::new(1e-300, 1e-3).unwrap();
    assert_eq!(tolerance.normalized(0.0, 1e300, 1e297), 1.0);
    let absolute_only = ComponentTolerance::new(1e-300, 0.0).unwrap();
    assert_eq!(absolute_only.normalized(0.0, 1e300, 1e-300), 1.0);
}

#[test]
fn adaptive_validates_configuration_and_obeys_step_budget() {
    let point = Point { x: 0.0, state: 1.0 };
    let tol = ComponentTolerance::new(1e-6, 1e-6).unwrap();
    let method = AdaptiveMethod::Dopri5;
    for config in [
        AdaptiveOptions {
            initial_step: InitialStep::Given(0.0),
            ..options(1.0)
        },
        AdaptiveOptions {
            min_step: -1.0,
            ..options(1.0)
        },
        AdaptiveOptions {
            min_step: 2.0,
            ..options(1.0)
        },
        AdaptiveOptions {
            max_steps: 0,
            ..options(1.0)
        },
        options(f64::INFINITY),
        options(0.0),
    ] {
        assert_eq!(
            Adaptive::new(method, exp_rhs, tol, point, 1.0, config)
                .err()
                .unwrap()
                .error,
            Error::InvalidOptions
        );
    }

    let empty_rhs = |_: f64, _: &[f64; 0]| Ok::<_, Infallible>([]);
    assert_eq!(
        Adaptive::new(
            method,
            empty_rhs,
            [],
            Point { x: 0.0, state: [] },
            1.0,
            options(0.1)
        )
        .err()
        .unwrap()
        .error,
        Error::InvalidTolerance,
    );
    let invalid = Point {
        state: f64::NAN,
        ..point
    };
    assert_eq!(
        Adaptive::new(method, exp_rhs, tol, invalid, 1.0, options(0.1))
            .err()
            .unwrap()
            .error,
        Error::NonFiniteState,
    );

    let mut solver = Adaptive::new(
        method,
        exp_rhs,
        tol,
        point,
        1.0,
        AdaptiveOptions {
            max_steps: 1,
            ..options(0.125)
        },
    )
    .unwrap();
    assert!(solver.advance().unwrap().is_some());
    let failure = solver.advance().err().unwrap();
    assert_eq!(failure.error, Error::StepLimit);
    assert_eq!(failure.diagnostics.accepted, 1);
    assert_eq!(solver.current().x, 0.125);

    let zero = Adaptive::new(method, exp_rhs, tol, point, 0.0, options(0.1))
        .unwrap()
        .solve()
        .unwrap();
    assert_eq!(zero.end, point);
    assert_eq!(zero.diagnostics.evaluations, 0);
}

#[test]
fn endpoint_clips_below_minimum_in_both_directions() {
    for method in METHODS {
        // A constant RHS keeps the error estimate near roundoff.
        let rhs = |_: f64, _: &f64| Ok::<_, Infallible>(1.0);
        let tolerance = ComponentTolerance::new(1.0, 0.0).unwrap();
        for end in [-0.75, 0.75] {
            let config = AdaptiveOptions {
                min_step: 0.5,
                ..options(0.5)
            };
            let out = Adaptive::new(
                method,
                rhs,
                tolerance,
                Point { x: 0.0, state: 0.0 },
                end,
                config,
            )
            .unwrap()
            .solve()
            .unwrap();
            assert_eq!(out.end.x, end);
            assert!((out.end.state - end).abs() < 5e-14);
            assert_eq!(out.diagnostics.accepted, 2);
        }
    }
}

#[test]
fn principia_one_step_reference_fixture() {
    // Fixture captured using Principia d013d07, TT J2000, two-body GM
    // 398600.4418 km³/s² and 7000 km circular initial radius. State
    // components here are plain benchmark fixture values in km and km/s.
    let mu = 398_600.441_8_f64;
    let r = 7000.0;
    let v = (mu / r).sqrt();
    let initial = Point {
        x: 0.0,
        state: [r, 0.0, 0.0, 0.0, v, 0.0],
    };
    let rhs = |_: f64, y: &[f64; 6]| {
        let factor = -mu / (y[0] * y[0] + y[1] * y[1] + y[2] * y[2]).sqrt().powi(3);
        Ok::<_, Infallible>([
            y[3],
            y[4],
            y[5],
            factor * y[0],
            factor * y[1],
            factor * y[2],
        ])
    };
    let rk4 = rk4_step(rhs, &initial, 60.0).unwrap().end.state;
    let rk4_baseline = [
        6_985.362_635_614_207,
        452.447_503_239_299_75,
        0.0,
        -0.487_741_986_740_812_65,
        7.530_274_099_826_699,
        0.0,
    ];
    let dopri5_baseline = [
        6_985.362_638_346_564,
        452.447_569_635_934_5,
        0.0,
        -0.487_741_925_025_265,
        7.530_274_104_072_019,
        0.0,
    ];
    let dop853_baseline = [
        6_985.362_638_884_363,
        452.447_569_656_804_66,
        0.0,
        -0.487_741_924_515_605_5,
        7.530_274_103_392_511,
        0.0,
    ];
    let dense_baseline = [
        6_996.339_383_876_048_5,
        226.342_128_728_765_1,
        0.0,
        -0.243_998_537_883_349_1,
        7.542_107_118_058_112,
        0.0,
    ];
    let phase = v * 60.0 / r;
    let exact = [
        r * phase.cos(),
        r * phase.sin(),
        0.0,
        -v * phase.sin(),
        v * phase.cos(),
        0.0,
    ];
    let near = |got: &[f64; 6], expected: &[f64; 6], position_tol, velocity_tol| {
        for i in 0..6 {
            let tolerance = if i < 3 { position_tol } else { velocity_tol };
            assert!(
                (got[i] - expected[i]).abs() < tolerance,
                "component {i}: {} vs {}",
                got[i],
                expected[i]
            );
        }
    };
    near(&rk4, &rk4_baseline, 5e-11, 5e-14);
    near(&rk4, &exact, 8e-5, 8e-8);
    let tolerance = core::array::from_fn(|i| {
        ComponentTolerance::new(if i < 3 { 1e-6 } else { 1e-9 }, 1e-4).unwrap()
    });
    for method in METHODS {
        let mut solver =
            Adaptive::new(method, rhs, tolerance, initial, 60.0, options(60.0)).unwrap();
        let step = solver.advance().unwrap().unwrap();
        assert_eq!(step.end().x, 60.0);
        let state = &step.end().state;
        if method == AdaptiveMethod::Dopri5 {
            near(state, &dopri5_baseline, 5e-11, 5e-14);
            near(state, &exact, 8e-7, 8e-10);
        } else {
            // The corrected tableau changes the result slightly. Require
            // tighter agreement with the independent circular solution.
            near(state, &dop853_baseline, 1e-6, 1e-9);
            near(state, &exact, 2e-10, 2e-13);
            near(
                step.evaluate(30.0).unwrap().as_ref(),
                &dense_baseline,
                1e-6,
                1e-9,
            );
        }
    }
}

#[test]
fn scipy_embedded_tableau_reference() {
    // SciPy 1.17.1 RK45 and DOP853; first_step=max_step=0.75, atol=0.01,
    // rtol=0.1. Coupled non-autonomous RHS avoids cancellation of the
    // sensitive stages in DOP853. The reference solvers accept one step.
    for (method, expected) in [
        (
            AdaptiveMethod::Dopri5,
            [1.034_585_189_132_690_5, -0.046_084_132_213_592_48],
        ),
        (
            AdaptiveMethod::Dop853,
            [1.034_555_648_741_207_5, -0.046_062_885_387_812_336],
        ),
    ] {
        let solved = Adaptive::new(
            method,
            |x, y: &[f64; 2]| Ok::<_, Infallible>([y[1], -0.5 * y[0] + x * y[1] + x * x]),
            [ComponentTolerance::new(0.01, 0.1).unwrap(); 2],
            Point {
                x: 0.0,
                state: [1.0, 0.2],
            },
            0.75,
            options(0.75),
        )
        .unwrap()
        .solve()
        .unwrap();
        assert_eq!(solved.diagnostics.accepted, 1);
        assert!(solved
            .end
            .state
            .iter()
            .zip(expected)
            .all(|(got, reference)| (got - reference).abs() < 2e-14));
    }
}

#[test]
fn event_window_search_can_consume_dense_step() {
    use sinum::events::{scan_windows, ActiveSign, SearchOptions};

    // y(x) = x - 0.375; refine the start of the active window to the
    // independent search tolerance on an already accepted interval.
    let mut solver = Adaptive::new(
        AdaptiveMethod::Dop853,
        |_: f64, _: &f64| Ok::<_, Infallible>(1.0),
        ComponentTolerance::new(1e-10, 0.0).unwrap(),
        Point {
            x: 0.0,
            state: -0.375,
        },
        1.0,
        options(1.0),
    )
    .unwrap();
    let step = solver.advance().unwrap().unwrap();
    let mut window = None;
    scan_windows(
        step.start().x..=step.end().x,
        ActiveSign::NonNegative,
        SearchOptions::new(0.2, 1e-9),
        |x| step.evaluate(x).map(|state| *state.as_ref()),
        |found| {
            assert!(window.replace(found).is_none());
        },
    )
    .unwrap();
    let event = window.unwrap();
    assert!((event.start - 0.375).abs() < 1e-9);
    assert_eq!(event.end, 1.0);
}
