// SPDX-License-Identifier: AGPL-3.0-only
// Copyright (C) 2026 Vallés Puig, Ramon

#![cfg(feature = "nonlinear")]

use core::convert::Infallible;
use qtty::{Meter, Second};
use sinum::nonlinear::{
    fixed_point, max_error, ComponentTolerance, Error, FixedPointState, MaxComponentwise, Options,
};

fn scalar(absolute: f64, relative: f64) -> ComponentTolerance<f64> {
    ComponentTolerance::new(absolute, relative).unwrap()
}

#[test]
fn scalar_contraction_matches_analytic_solution() {
    // x* = 2 and x* - x_n = 2(1/2)^n for x_0 = 0.
    let result = fixed_point(
        |x| Ok::<_, Infallible>(1.0 + 0.5 * x),
        0.0,
        &Options::new(12, scalar(1.0 / 4096.0, 0.0)),
    )
    .unwrap();
    assert_eq!(result.state, 2.0 - 2.0 / 4096.0);
    assert_eq!(result.diagnostics.iterations, 12);
    assert_eq!(result.diagnostics.evaluations, 13);
    assert_eq!(result.diagnostics.residual_error, Some(1.0));
    assert_eq!(result.diagnostics.step_error, None);
}

#[test]
fn analytic_coupled_nonlinear_system() {
    // x = (1+y²)/4, y = x/2 on [0,1]². The max-norm contraction factor
    // is <= 1/2. Substitution gives x² - 16x + 4 = 0.
    let tolerance = 1e-12;
    let residual = MaxComponentwise([scalar(tolerance, 0.0); 2]);
    let result = fixed_point(
        |&[x, y]| Ok::<_, Infallible>([(1.0 + y * y) / 4.0, x / 2.0]),
        [0.0, 0.0],
        &Options::new(100, residual).with_step(residual),
    )
    .unwrap();
    let x = 4.0 / (8.0 + 60.0_f64.sqrt());
    assert!((result.state[0] - x).abs() <= 2.0 * tolerance);
    assert!((result.state[1] - x / 2.0).abs() <= 2.0 * tolerance);
    assert!(result.diagnostics.residual_error.unwrap() <= 1.0);
    assert!(result.diagnostics.step_error.unwrap() <= 1.0);
}

#[derive(Debug)]
struct Reading {
    length: Meter,
    elapsed: Second,
}

impl FixedPointState for Reading {
    type Increment = (Meter, Second);

    fn is_finite(&self) -> bool {
        self.length.is_finite() && self.elapsed.is_finite()
    }

    fn difference(&self, other: &Self) -> Option<Self::Increment> {
        Some((
            self.length.difference(&other.length)?,
            self.elapsed.difference(&other.elapsed)?,
        ))
    }
}

#[test]
fn heterogeneous_non_copy_state_with_component_scales() {
    let length = ComponentTolerance::new(Meter::new(1e-6), 1e-10).unwrap();
    let elapsed = ComponentTolerance::new(Second::new(1e-15), 0.0).unwrap();
    let norm =
        |old: &Reading, new: &Reading, &(dl, dt): &<Reading as FixedPointState>::Increment| {
            max_error([
                length.normalized(old.length, new.length, dl),
                elapsed.normalized(old.elapsed, new.elapsed, dt),
            ])
        };

    let target = Reading {
        length: Meter::new(1e9),
        elapsed: Second::new(1e-9),
    };
    let result = fixed_point(
        |x| {
            Ok::<_, Infallible>(Reading {
                length: (x.length + target.length) * 0.5,
                elapsed: (x.elapsed + target.elapsed) * 0.5,
            })
        },
        Reading {
            length: Meter::zero(),
            elapsed: Second::zero(),
        },
        &Options::new(100, norm),
    )
    .unwrap();

    // A factor-1/2 contraction has coordinate error twice its residual.
    assert!((result.state.length - target.length).abs() <= Meter::new(0.200002));
    assert!((result.state.elapsed - target.elapsed).abs() <= Second::new(2e-15));
}

#[test]
fn optional_step_check_has_independent_tolerances() {
    let residual = scalar(0.6, 0.0);
    let solve = |options: &Options<ComponentTolerance<f64>>| {
        fixed_point(|x| Ok::<_, Infallible>(1.0 + 0.5 * x), 0.0, options)
    };

    assert_eq!(
        solve(&Options::new(20, residual))
            .unwrap()
            .diagnostics
            .iterations,
        1
    );
    let strict_step = Options::new(20, residual).with_step(scalar(0.25, 0.0));
    let solution = solve(&strict_step).unwrap();
    assert_eq!(solution.diagnostics.iterations, 3);
    assert_eq!(solution.diagnostics.step_error, Some(1.0));
    assert_eq!(solution.state, 1.75);
}

#[test]
fn tiny_incoming_step_does_not_hide_large_new_residual() {
    let failure = fixed_point(
        |&x| Ok::<_, Infallible>(if x == 0.0 { 1e-8 } else { 1.0 }),
        0.0,
        &Options::new(1, scalar(1e-9, 0.0)).with_step(scalar(1e-6, 0.0)),
    )
    .unwrap_err();
    assert_eq!(failure.error, Error::IterationLimit);
    assert_eq!(failure.last.state, 1e-8);
    assert!(failure.last.diagnostics.step_error.unwrap() < 1.0);
    assert!(failure.last.diagnostics.residual_error.unwrap() > 1.0);
}

#[test]
fn slow_divergent_and_oscillatory_maps_exhaust_budget() {
    for (factor, offset, expected) in [
        (0.99, 0.01, 1.0 - 0.99_f64.powi(5)),
        (2.0, 1.0, 31.0),
        (-1.0, 1.0, 1.0),
    ] {
        let failure = fixed_point(
            |x| Ok::<_, Infallible>(factor * x + offset),
            0.0,
            &Options::new(5, scalar(1e-12, 0.0)),
        )
        .unwrap_err();
        assert!((failure.last.state - expected).abs() < 1e-14);
        assert_eq!(failure.error, Error::IterationLimit);
        assert_eq!(failure.last.diagnostics.iterations, 5);
        assert_eq!(failure.last.diagnostics.evaluations, 6);
        assert!(failure.last.diagnostics.residual_error.unwrap() > 1.0);
    }
}

#[test]
fn zero_budget_checks_initial_state_and_reports_no_step() {
    let options = Options::new(0, scalar(0.01, 0.0)).with_step(scalar(1e-20, 0.0));
    let map = |_: &f64| Ok::<_, Infallible>(2.0);
    let solution = fixed_point(map, 2.005, &options).unwrap();
    assert_eq!(solution.state, 2.005);
    assert_eq!(solution.diagnostics.iterations, 0);
    assert_eq!(solution.diagnostics.evaluations, 1);
    assert_eq!(solution.diagnostics.step_error, None);
    assert!(solution.diagnostics.residual_error.unwrap() <= 1.0);
    let failure = fixed_point(map, 3.0, &options).unwrap_err();
    assert_eq!(failure.error, Error::IterationLimit);
    assert_eq!(failure.last.diagnostics.evaluations, 1);
}

#[test]
fn rounding_can_stall_the_represented_map() {
    let initial = 1.0_f32;
    let result = fixed_point(
        |x| Ok::<_, Infallible>(x + f32::EPSILON / 4.0),
        initial,
        &Options::new(3, ComponentTolerance::new(1e-12_f32, 0.0).unwrap()),
    )
    .unwrap();
    assert_eq!(result.state, initial);
    assert_eq!(result.diagnostics.residual_error, Some(0.0));
    assert_eq!(result.diagnostics.iterations, 0);
}

#[test]
fn rejects_invalid_tolerances_and_empty_component_policy() {
    for absolute in [0.0, -1.0, f64::NAN, f64::INFINITY] {
        assert!(ComponentTolerance::new(absolute, 0.0).is_err());
    }
    for relative in [-1.0, f64::NAN, f64::INFINITY] {
        assert!(ComponentTolerance::new(1.0, relative).is_err());
    }
    let failure = fixed_point(
        |_| -> Result<_, Infallible> { panic!("invalid configuration called the map") },
        [] as [f64; 0],
        &Options::new(1, MaxComponentwise([])),
    )
    .unwrap_err();
    assert_eq!(failure.error, Error::InvalidTolerance);
    assert_eq!(failure.last.diagnostics.evaluations, 0);
}

#[test]
fn rejects_nonfinite_values_differences_and_norms() {
    let options = Options::new(3, scalar(1.0, 0.0));
    for nonfinite in [f64::NAN, f64::INFINITY, f64::NEG_INFINITY] {
        let failure = fixed_point(
            |_| -> Result<_, Infallible> { panic!("invalid initial state called the map") },
            nonfinite,
            &options,
        )
        .unwrap_err();
        assert_eq!(failure.error, Error::NonFiniteInitialState);
        let failure = fixed_point(|_| Ok::<_, Infallible>(nonfinite), 0.0, &options).unwrap_err();
        assert_eq!(failure.error, Error::NonFiniteMappedState);
        assert_eq!(failure.last.diagnostics.evaluations, 1);
    }
    let failure = fixed_point(|_| Ok::<_, Infallible>(f64::MAX), -f64::MAX, &options).unwrap_err();
    assert_eq!(failure.error, Error::InvalidDifference);

    for invalid in [f64::NAN, f64::INFINITY, -1.0] {
        let norm = |_: &f64, _: &f64, _: &f64| invalid;
        let failure = fixed_point(
            |_| Ok::<_, Infallible>(1.0),
            0.0,
            &Options::new(3, scalar(0.1, 0.0)).with_step(norm),
        )
        .unwrap_err();
        assert_eq!(failure.error, Error::InvalidErrorEstimate);
        assert_eq!(failure.last.state, 0.0);
        assert_eq!(failure.last.diagnostics.residual_error, Some(10.0));
    }
}

#[test]
fn preserves_callback_error_and_current_diagnostics() {
    let failure = fixed_point(
        |&x| {
            if x == 0.0 {
                Ok(1.0)
            } else {
                Err("outside map domain")
            }
        },
        0.0,
        &Options::new(3, scalar(0.1, 0.0)).with_step(scalar(0.25, 0.0)),
    )
    .unwrap_err();
    assert_eq!(failure.error, Error::Evaluation("outside map domain"));
    assert_eq!(failure.last.state, 1.0);
    assert_eq!(failure.last.diagnostics.iterations, 1);
    assert_eq!(failure.last.diagnostics.evaluations, 2);
    assert_eq!(failure.last.diagnostics.step_error, Some(4.0));
    assert_eq!(failure.last.diagnostics.residual_error, None);
}

#[test]
fn component_maximum_cannot_mask_one_out_of_tolerance() {
    let options = Options::new(0, MaxComponentwise([scalar(1.0, 0.0); 2]));
    let failure =
        fixed_point(|_| Ok::<_, Infallible>([0.0, 1.25]), [0.0; 2], &options).unwrap_err();
    assert_eq!(failure.error, Error::IterationLimit);
    assert_eq!(failure.last.diagnostics.residual_error, Some(1.25));
}

#[test]
fn relative_scale_uses_larger_endpoint_in_component_units() {
    // At x = 6 m, G(x) = 8 m. The 2 m residual is exactly
    // atol + rtol * max(|x|, |G(x)|) = 1 m + 0.125 * 8 m.
    let atol = Meter::new(1.0);
    let initial = Meter::new(6.0);
    let map = |_: &Meter| Ok::<_, Infallible>(Meter::new(8.0));
    let mixed = Options::new(0, ComponentTolerance::new(atol, 0.125).unwrap());
    assert_eq!(
        fixed_point(map, initial, &mixed)
            .unwrap()
            .diagnostics
            .residual_error,
        Some(1.0)
    );
    let absolute = Options::new(0, ComponentTolerance::new(atol, 0.0).unwrap());
    assert_eq!(
        fixed_point(map, initial, &absolute).unwrap_err().error,
        Error::IterationLimit
    );
}
