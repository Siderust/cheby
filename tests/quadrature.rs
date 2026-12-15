#![cfg(feature = "quadrature")]

use core::f64::consts::PI;
use qtty::{Kilometer, Radian, Second};
use sinum::quadrature::adaptive::{AdaptiveOptions, AdaptiveWorkspace};
use sinum::quadrature::gauss_legendre::GaussLegendreRule;
use sinum::quadrature::QuadratureError::*;
use sinum::Domain;

type Velocity = qtty::velocity::Velocity<qtty::unit::Kilometer, qtty::unit::Second>;

fn close(value: f64, expected: f64, tolerance: f64) {
    assert!(
        (value - expected).abs() <= tolerance,
        "{value:e} differs from {expected:e} by more than {tolerance:e}"
    );
}

fn polynomial_exactness<const N: usize>() {
    let rule = GaussLegendreRule::<N>::new().unwrap();
    assert!(rule.nodes().windows(2).all(|pair| pair[0] < pair[1]));
    assert!(rule.weights().iter().all(|&weight| weight > 0.0));
    for degree in 0..(2 * N) as i32 {
        let expected = if degree % 2 == 0 {
            2.0 / (degree + 1) as f64
        } else {
            0.0
        };
        close(
            rule.integrate(-1.0, 1.0, |x: f64| x.powi(degree)).unwrap(),
            expected,
            3e-14,
        );
        close(
            rule.integrate(0.0, 2.0, |x: f64| (x / 2.0).powi(degree))
                .unwrap(),
            2.0 / (degree + 1) as f64,
            3e-14,
        );
    }
}

#[test]
fn legendre_exactness_canonical_and_transformed() {
    polynomial_exactness::<1>();
    polynomial_exactness::<2>();
    polynomial_exactness::<7>();
    polynomial_exactness::<32>();
    polynomial_exactness::<256>();
    assert_eq!(GaussLegendreRule::<0>::new(), Err(InvalidOrder));
    assert_eq!(GaussLegendreRule::<257>::new(), Err(InvalidOrder));
}

#[test]
fn legendre_cached_typed_and_oriented() {
    let rule = GaussLegendreRule::<5>::new().unwrap();
    let t0 = Second::new(1.0);
    let t1 = Second::new(5.0);
    let velocity = |t: Second| Velocity::new(t.value());
    let first: Kilometer = rule
        .integrate_domain(Domain::new(t0, t1), velocity)
        .unwrap();
    let again: Kilometer = rule.integrate(t0, t1, velocity).unwrap();
    let reversed: Kilometer = rule.integrate(t1, t0, velocity).unwrap();
    close(first.value(), 12.0, 2e-14);
    assert_eq!(first, again);
    assert_eq!(first, -reversed);

    let angle: Radian = rule
        .integrate(Radian::new(0.0), Radian::new(2.0), |_| 1.0)
        .unwrap();
    close(angle.value(), 2.0, 3e-15);
    assert_eq!(
        rule.integrate(1.0, 1.0, |_| -> f64 { panic!("empty interval") }),
        Ok(0.0)
    );
    assert_eq!(
        rule.integrate(0.0, f64::INFINITY, |_| 1.0),
        Err(InvalidInterval)
    );
    assert_eq!(
        rule.integrate(0.0, 1.0, |_| f64::NAN),
        Err(NonFiniteIntegrand)
    );
    assert_eq!(
        rule.integrate(0.0, 2.0, |_| f64::MAX),
        Err(NonFiniteEstimate)
    );
}

#[test]
fn interval_mapping_at_extreme_scales() {
    let rule = GaussLegendreRule::<5>::new().unwrap();
    let mut adaptive = AdaptiveWorkspace::<_, _, 8>::new();
    let lo = 1e16_f64;
    let hi = lo + 1024.0;
    let offset = |x: f64| {
        assert!((lo..=hi).contains(&x));
        x - lo
    };
    close(
        rule.integrate(lo, hi, offset).unwrap(),
        0.5 * 1024.0_f64.powi(2),
        1e-8,
    );
    let large = adaptive
        .integrate(lo, hi, AdaptiveOptions::new(1e-8, 0.0), offset)
        .unwrap();
    close(large.value, 0.5 * 1024.0_f64.powi(2), 1e-8);

    let tiny = f64::from_bits(1);
    assert_eq!(rule.integrate(0.0, tiny, |_| 1.0).unwrap(), tiny);
    let narrow = adaptive
        .integrate(0.0, 32.0 * tiny, AdaptiveOptions::new(tiny, 0.0), |_| 1.0)
        .unwrap();
    assert_eq!(narrow.value, tiny * 32.0);

    let wide = rule.integrate(-f64::MAX, f64::MAX, |_| 0.25).unwrap();
    close(wide / f64::MAX, 0.5, 1e-15);
    let wide = adaptive
        .integrate(
            -f64::MAX,
            f64::MAX,
            AdaptiveOptions::new(0.0, 1e-12),
            |_| 0.25,
        )
        .unwrap();
    close(wide.value / f64::MAX, 0.5, 1e-15);
}

#[test]
fn adaptive_smooth_periodic_and_near_zero() {
    let mut workspace = AdaptiveWorkspace::<_, _, 128>::new();
    let smooth = workspace
        .integrate(0.0, 1.0, AdaptiveOptions::new(0.0, 1e-12), f64::exp)
        .unwrap();
    close(smooth.value, core::f64::consts::E - 1.0, 1e-13);
    assert!(smooth.abs_error <= 1e-12 * smooth.value.abs());

    let periodic = workspace
        .integrate(0.0, 2.0 * PI, AdaptiveOptions::new(1e-10, 0.0), |x| {
            (37.0 * x).sin().powi(2)
        })
        .unwrap();
    close(periodic.value, PI, 1e-11);
    assert!(periodic.subdivisions > 0);
    assert!(periodic.abs_error <= 1e-10);

    let cancelled = workspace
        .integrate(-1.0, 1.0, AdaptiveOptions::new(1e-11, 1e-9), |x| x + 1e-13)
        .unwrap();
    close(cancelled.value, 2e-13, 1e-15);
    assert!(cancelled.abs_error <= 1e-11);
    let empty = workspace
        .integrate(1.0, 1.0, AdaptiveOptions::new(1e-12, 0.0), |_| -> f64 {
            panic!("empty interval")
        })
        .unwrap();
    assert_eq!(
        (empty.value, empty.abs_error, empty.evaluations),
        (0.0, 0.0, 0)
    );
}

#[test]
fn adaptive_resolves_peak_missed_by_low_order_fixed_rule() {
    let peak = |x: f64| 1.0 / (1.0 + ((x - 0.2) / 0.008).powi(2));
    let expected = 0.008 * ((0.8_f64 / 0.008).atan() + (0.2_f64 / 0.008).atan());
    let fixed = GaussLegendreRule::<5>::new()
        .unwrap()
        .integrate(0.0, 1.0, peak)
        .unwrap();
    assert!((fixed - expected).abs() > 1e-3);
    let mut workspace = AdaptiveWorkspace::<_, _, 64>::new();
    let result = workspace
        .integrate(0.0, 1.0, AdaptiveOptions::new(1e-12, 0.0), peak)
        .unwrap();
    close(result.value, expected, 1e-12);
    assert!(result.abs_error <= 1e-12);
    assert_eq!(result.evaluations, 15 + result.subdivisions * 30);
}

#[test]
fn adaptation_limits_preserve_full_partition() {
    let mut workspace = AdaptiveWorkspace::<_, _, 4>::new();
    let mut options = AdaptiveOptions::new(1e-30, 0.0);
    options.max_evaluations = 14;
    let failure = workspace.integrate(0.0, 1.0, options, |_| 1.0).unwrap_err();
    assert_eq!(
        (failure.reason, failure.evaluations, failure.partial),
        (EvaluationLimit, 0, None)
    );

    options.max_evaluations = 44;
    let failure = workspace.integrate(0.0, 1.0, options, |_| 1.0).unwrap_err();
    assert_eq!((failure.reason, failure.evaluations), (EvaluationLimit, 15));
    let partial = failure.partial.unwrap();
    close(partial.value, 1.0, 1e-15);
    assert!(partial.abs_error > options.abs_tolerance);

    options.max_evaluations = 100;
    options.max_subdivisions = 1;
    let failure = workspace.integrate(0.0, 1.0, options, |_| 1.0).unwrap_err();
    assert_eq!(
        (failure.reason, failure.evaluations),
        (SubdivisionLimit, 45)
    );
    assert_eq!(failure.partial.unwrap().subdivisions, 1);

    let mut workspace = AdaptiveWorkspace::<_, _, 1>::new();
    let failure = workspace.integrate(0.0, 1.0, options, |_| 1.0).unwrap_err();
    assert_eq!(failure.reason, WorkspaceLimit);
    assert!(failure.partial.is_some());
}

#[test]
fn adaptive_invalid_inputs_and_numerical_failures() {
    let mut workspace = AdaptiveWorkspace::<_, _, 8>::new();
    for (abs, rel) in [
        (0.0, 0.0),
        (-1.0, 0.1),
        (f64::NAN, 1.0),
        (1.0, f64::INFINITY),
        (1.0, -0.1),
    ] {
        let failure = workspace
            .integrate(0.0, 1.0, AdaptiveOptions::new(abs, rel), |_| 1.0)
            .unwrap_err();
        assert_eq!((failure.reason, failure.evaluations), (InvalidTolerance, 0));
    }

    let options = AdaptiveOptions::new(1e-30, 0.0);
    let failure = workspace
        .integrate(f64::NAN, 1.0, options, |_| 1.0)
        .unwrap_err();
    assert_eq!(failure.reason, InvalidInterval);
    let failure = workspace
        .integrate(0.0, 1.0, options, |_| f64::NAN)
        .unwrap_err();
    assert_eq!(
        (failure.reason, failure.evaluations, failure.partial),
        (NonFiniteIntegrand, 1, None)
    );
    let failure = workspace
        .integrate(0.0, 2.0, options, |_| f64::MAX)
        .unwrap_err();
    assert_eq!(failure.reason, NonFiniteEstimate);
    let failure = workspace
        .integrate(1.0, 1.0_f64.next_up(), options, |_| 1.0)
        .unwrap_err();
    assert_eq!(
        (failure.reason, failure.evaluations, failure.partial),
        (ResolutionLimit, 0, None)
    );
    let failure = workspace
        .integrate(1.0, 1.0_f64.next_up().next_up(), options, |_| 1.0)
        .unwrap_err();
    assert_eq!((failure.reason, failure.evaluations), (ResolutionLimit, 15));
    assert!(failure.partial.is_some());

    let mut calls = 0;
    let failure = workspace
        .integrate(0.0, 1.0, options, |_| {
            calls += 1;
            if calls == 33 {
                f64::INFINITY
            } else {
                1.0
            }
        })
        .unwrap_err();
    assert_eq!(
        (failure.reason, failure.evaluations),
        (NonFiniteIntegrand, 33)
    );
    assert_eq!(failure.partial.unwrap().evaluations, 15);
}

#[test]
fn split_validates_breakpoints_and_preserves_orientation() {
    let mut workspace = AdaptiveWorkspace::<_, _, 8>::new();
    let options = AdaptiveOptions::new(1e-11, 0.0);
    let step = |x| {
        if x < 1.0 {
            1.0
        } else if x < 2.0 {
            2.0
        } else {
            3.0
        }
    };
    let forward = workspace
        .integrate_split(0.0, 4.0, &[1.0, 2.0], options, step)
        .unwrap();
    let reverse = workspace
        .integrate_split(4.0, 0.0, &[2.0, 1.0], options, step)
        .unwrap();
    close(forward.value, 9.0, 1e-14);
    assert_eq!(forward.value, -reverse.value);
    assert_eq!(forward.abs_error, reverse.abs_error);
    assert_eq!(forward.evaluations, 45);
    for points in [
        &[2.0, 1.0][..],
        &[1.0, 1.0],
        &[0.0],
        &[4.0],
        &[5.0],
        &[f64::NAN],
        &[f64::INFINITY],
    ] {
        let failure = workspace
            .integrate_split(0.0, 4.0, points, options, step)
            .unwrap_err();
        assert_eq!(
            (failure.reason, failure.evaluations),
            (InvalidBreakpoint, 0)
        );
    }
    let failure = workspace
        .integrate_split(0.0, 0.0, &[0.0], options, step)
        .unwrap_err();
    assert_eq!(failure.reason, InvalidBreakpoint);
    let mut workspace = AdaptiveWorkspace::<_, _, 2>::new();
    let failure = workspace
        .integrate_split(0.0, 4.0, &[1.0, 2.0], options, step)
        .unwrap_err();
    assert_eq!((failure.reason, failure.evaluations), (WorkspaceLimit, 0));
}

#[test]
fn split_tolerances_and_evaluation_limits_are_global() {
    let mut workspace = AdaptiveWorkspace::<_, _, 8>::new();
    let options = AdaptiveOptions::new(1.5e-14, 0.0);
    let left = workspace.integrate(0.0, 1.0, options, |_| 1.0).unwrap();
    let right = workspace.integrate(1.0, 2.0, options, |_| -1.0).unwrap();
    let constant_by_panel = |x| if x < 1.0 { 1.0 } else { -1.0 };
    let mut limited = options;
    limited.max_evaluations = 29;
    let failure = workspace
        .integrate_split(0.0, 2.0, &[1.0], limited, constant_by_panel)
        .unwrap_err();
    assert_eq!(
        (failure.reason, failure.evaluations, failure.partial),
        (EvaluationLimit, 0, None)
    );

    limited.max_evaluations = 59;
    let failure = workspace
        .integrate_split(0.0, 2.0, &[1.0], limited, constant_by_panel)
        .unwrap_err();
    assert_eq!((failure.reason, failure.evaluations), (EvaluationLimit, 30));
    let combined = failure.partial.unwrap();
    assert_eq!(combined.value, 0.0);
    assert_eq!(combined.abs_error, left.abs_error + right.abs_error);
    assert!(combined.abs_error > options.abs_tolerance);

    let relative = AdaptiveOptions::new(0.0, 1e-10);
    let failure = workspace
        .integrate_split(
            0.0,
            2.0,
            &[1.0],
            AdaptiveOptions {
                max_subdivisions: 0,
                ..relative
            },
            constant_by_panel,
        )
        .unwrap_err();
    assert_eq!(failure.reason, SubdivisionLimit);
}

#[test]
fn split_typed_error_has_integral_dimensions() {
    let mut workspace = AdaptiveWorkspace::<Second, Kilometer, 16>::new();
    let options = AdaptiveOptions::new(Kilometer::new(1e-10), 0.0);
    let result = workspace
        .integrate_split(
            Second::new(0.0),
            Second::new(4.0),
            &[Second::new(1.0)],
            options,
            |t| Velocity::new(if t.value() < 1.0 { 3.0 } else { -2.0 }),
        )
        .unwrap();
    let value: Kilometer = result.value;
    let error: Kilometer = result.abs_error;
    close(value.value(), -3.0, 1e-14);
    assert!(error > Kilometer::new(0.0) && error <= options.abs_tolerance);

    let mut workspace = AdaptiveWorkspace::<_, Radian, 8>::new();
    let result = workspace
        .integrate(
            Radian::new(0.0),
            Radian::new(2.0),
            AdaptiveOptions::new(Radian::new(1e-12), 0.0),
            |_| 1.0,
        )
        .unwrap();
    close(result.value.value(), 2.0, 3e-15);
}

#[test]
fn split_retains_small_contributions_between_cancelling_panels() {
    let mut workspace = AdaptiveWorkspace::<_, _, 3>::new();
    let result = workspace
        .integrate_split(
            0.0,
            3.0,
            &[1.0, 2.0],
            AdaptiveOptions::new(300.0, 0.0),
            |x| {
                if x < 1.0 {
                    1e16
                } else if x < 2.0 {
                    1.0
                } else {
                    -1e16
                }
            },
        )
        .unwrap();
    close(result.value, 1.0, 1e-14);
    assert!(result.abs_error > 200.0);
}

#[test]
fn kronrod_panel_polynomial_exactness() {
    let mut workspace = AdaptiveWorkspace::<_, _, 1>::new();
    // A generous tolerance isolates the first Kronrod estimate from
    // subdivision driven by the lower-order embedded Gauss rule.
    let options = AdaptiveOptions::new(1.0, 0.0);
    for degree in 0..=23 {
        let expected = if degree % 2 == 0 {
            2.0 / (degree + 1) as f64
        } else {
            0.0
        };
        let result = workspace
            .integrate(-1.0, 1.0, options, |x: f64| x.powi(degree))
            .unwrap();
        assert_eq!(result.evaluations, 15);
        close(result.value, expected, 3e-15);
    }
}

#[test]
fn legendre_preserves_subnormal_samples_on_wide_intervals() {
    let tiny = f64::from_bits(1);
    let value = GaussLegendreRule::<5>::new()
        .unwrap()
        .integrate(0.0, 1e308, |_| tiny)
        .unwrap();
    close(value, tiny * 1e308, 1e-30);
}

#[test]
fn adaptive_preserves_subnormal_samples_and_roundoff_on_wide_intervals() {
    let tiny = f64::from_bits(1);
    let expected = tiny * 1e308;
    let mut workspace = AdaptiveWorkspace::<_, _, 8>::new();
    let result = workspace
        .integrate(0.0, 1e308, AdaptiveOptions::new(0.0, 1e-12), |_| tiny)
        .unwrap();
    close(result.value, expected, 1e-30);
    assert!(result.abs_error > 0.0 && result.abs_error <= 1e-12 * expected);
}

#[test]
fn extreme_quadrature_scaling_preserves_large_samples_and_typed_products() {
    let rule = GaussLegendreRule::<5>::new().unwrap();
    let mut workspace = AdaptiveWorkspace::<_, _, 8>::new();

    // Scaling the full-width sample before weighting would overflow here.
    let large = f64::MAX * 0.75;
    let profile = |x: f64| (x / 3.0).powi(2) * large;
    let fixed = rule.integrate(0.0, 3.0, profile).unwrap();
    let adaptive = workspace
        .integrate(0.0, 3.0, AdaptiveOptions::new(0.0, 1e-12), profile)
        .unwrap();
    close(fixed / large, 1.0, 3e-15);
    close(adaptive.value / large, 1.0, 3e-15);

    let tiny = f64::from_bits(1);
    let elapsed = Second::new(1e308);
    let start = Second::new(0.0);
    let velocity = |_| Velocity::new(tiny);
    let fixed: Kilometer = rule.integrate(elapsed, start, velocity).unwrap();
    let mut workspace = AdaptiveWorkspace::<_, _, 8>::new();
    let result = workspace
        .integrate(
            elapsed,
            start,
            AdaptiveOptions::new(Kilometer::new(0.0), 1e-12),
            velocity,
        )
        .unwrap();
    let value: Kilometer = result.value;
    let error: Kilometer = result.abs_error;
    close(fixed.value(), -tiny * elapsed.value(), 1e-30);
    close(value.value(), fixed.value(), 1e-30);
    assert!(error.value() > 0.0);
}

#[test]
fn quadrature_reports_unrepresentable_extreme_estimates() {
    let rule = GaussLegendreRule::<5>::new().unwrap();
    let mut workspace = AdaptiveWorkspace::<_, _, 8>::new();
    let options = AdaptiveOptions::new(0.0, 1e-12);
    let tiny = f64::from_bits(1);
    assert_eq!(rule.integrate(0.0, 0.25, |_| tiny), Err(NonFiniteEstimate));
    assert_eq!(
        workspace
            .integrate(0.0, 0.25, options, |_| tiny)
            .unwrap_err()
            .reason,
        NonFiniteEstimate
    );

    let mixed = |x| if x < 0.5 { tiny } else { f64::MAX };
    assert_eq!(rule.integrate(0.0, 1.0, mixed), Err(NonFiniteEstimate));
    assert_eq!(
        workspace
            .integrate(0.0, 1.0, options, mixed)
            .unwrap_err()
            .reason,
        NonFiniteEstimate
    );

    // A very large sample over a tiny width remains representable.
    let expected = f64::MAX * 1e-308;
    close(
        rule.integrate(0.0, 1e-308, |_| f64::MAX).unwrap(),
        expected,
        3e-15,
    );
    let result = workspace
        .integrate(0.0, 1e-308, options, |_| f64::MAX)
        .unwrap();
    close(result.value, expected, 3e-15);
    assert!(result.abs_error > 0.0);
}
