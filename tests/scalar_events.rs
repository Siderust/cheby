//! Analytic and adversarial validation of fixed-step scalar window search.

use core::convert::Infallible;
use core::f64::consts::PI;
use core::ops::RangeInclusive;

use proptest::prelude::*;
use qtty::{unit, Meter, Quantity, Second};
use sinum::events::{
    scan_windows, ActiveSign, EventCoordinate, EventValue, SearchError, SearchOptions, Window,
};

use ActiveSign::{NonNegative, NonPositive};

fn windows<X: EventCoordinate + core::fmt::Debug, Y: EventValue>(
    domain: RangeInclusive<X>,
    sign: ActiveSign,
    options: SearchOptions<X>,
    mut signal: impl FnMut(X) -> Y,
) -> Vec<Window<X>> {
    let mut out = Vec::new();
    scan_windows(
        domain,
        sign,
        options,
        |x| Ok::<_, Infallible>(signal(x)),
        |window| out.push(window),
    )
    .unwrap();
    out
}

fn assert_inward(window: Window<f64>, start: f64, end: f64, tolerance: f64) {
    assert!(
        window.start >= start && window.start - start <= tolerance,
        "{window:?} start versus {start}"
    );
    assert!(
        window.end <= end && end - window.end <= tolerance,
        "{window:?} end versus {end}"
    );
    assert!(window.start < window.end);
}

#[test]
fn constant_signs_and_signed_zero() {
    let options = SearchOptions::new(0.375, 1e-8);
    let whole = [Window {
        start: 0.0,
        end: 1.0,
    }];
    for (sign, active, inactive) in [(NonNegative, 1.0, -1.0), (NonPositive, -1.0, 1.0)] {
        for value in [active, 0.0, -0.0] {
            let mut sampled = Vec::new();
            let found = windows(0.0..=1.0, sign, options, |x| {
                sampled.push(x);
                value
            });
            assert_eq!(found, whole);
            assert_eq!(sampled, [0.0, 0.375, 0.75, 1.0]);
        }
        assert!(windows(0.0..=1.0, sign, options, |_| inactive).is_empty());
    }
}

#[test]
fn linear_crossing_refines_in_domain_units_at_any_finite_signal_scale() {
    let tolerance = 1e-9;
    let options = SearchOptions::new(0.3, tolerance);
    let root = 0.46;
    for scale in [1.0, 1e-250, 1e250] {
        let signal = |x| (x - root) * scale;
        let found = windows(0.0..=1.0, NonNegative, options, signal);
        assert_eq!(found.len(), 1);
        assert_inward(found[0], root, 1.0, tolerance);
        let found = windows(0.0..=1.0, NonPositive, options, signal);
        assert_eq!(found.len(), 1);
        assert_inward(found[0], 0.0, root, tolerance);
    }
}

#[test]
fn zeros_at_samples_and_query_endpoints() {
    let options = SearchOptions::new(0.25, 1e-8);
    let exact = windows(0.0..=1.0, NonNegative, options, |x| x - 0.5);
    assert_eq!(
        exact,
        [Window {
            start: 0.5,
            end: 1.0
        }]
    );
    let exact = windows(0.0..=1.0, NonPositive, options, |x| x - 0.5);
    assert_eq!(
        exact,
        [Window {
            start: 0.0,
            end: 0.5
        }]
    );

    let endpoints = |x| x * (1.0 - x);
    assert_eq!(
        windows(0.0..=1.0, NonNegative, options, endpoints),
        [Window {
            start: 0.0,
            end: 1.0
        }]
    );
    assert!(windows(0.0..=1.0, NonPositive, options, endpoints).is_empty());
}

#[test]
fn polynomial_windows_are_ordered_and_repeatable() {
    let tolerance = 1e-9;
    let options = SearchOptions::new(0.3, tolerance);
    let polynomial = |x: f64| -(x + 3.0) * (x + 1.0) * (x - 1.0) * (x - 2.0);
    let find = || windows(-4.0..=3.0, NonNegative, options, polynomial);
    let found = find();
    assert_eq!(found, find());
    assert_eq!(found.len(), 2);
    assert_inward(found[0], -3.0, -1.0, tolerance);
    assert_inward(found[1], 1.0, 2.0, tolerance);
    assert!(found[0].end < found[1].start);
}

#[test]
fn periodic_windows_are_clipped_to_both_ends() {
    let tolerance = 1e-8;
    let options = SearchOptions::new(0.35, tolerance);
    let end = 4.0 * PI + 0.2;
    let found = windows(0.2..=end, NonNegative, options, f64::sin);
    assert_eq!(found.len(), 3);
    assert_inward(found[0], 0.2, PI, tolerance);
    assert_inward(found[1], 2.0 * PI, 3.0 * PI, tolerance);
    assert_inward(found[2], 4.0 * PI, end, tolerance);
}

#[test]
fn close_crossings_can_be_hidden_by_coarse_sampling() {
    let tolerance = 1e-10;
    let short_window = |x: f64| (x - 0.501) * (0.502 - x);
    let coarse = windows(
        0.0..=1.0,
        NonNegative,
        SearchOptions::new(0.25, tolerance),
        short_window,
    );
    assert!(coarse.is_empty());

    let fine = windows(
        0.0..=1.0,
        NonNegative,
        SearchOptions::new(0.0007, tolerance),
        short_window,
    );
    assert_eq!(fine.len(), 1);
    assert_inward(fine[0], 0.501, 0.502, tolerance);

    // Reversing the predicate leaves the same closely spaced roots.
    // The coarse scan joins the two active intervals across the unseen gap.
    let joined = windows(
        0.0..=1.0,
        NonPositive,
        SearchOptions::new(0.25, tolerance),
        short_window,
    );
    assert_eq!(
        joined,
        [Window {
            start: 0.0,
            end: 1.0
        }]
    );
}

#[test]
fn a_single_isolated_tangency_does_not_create_or_split_a_window() {
    let tangent = |x: f64| (x - 0.5).powi(2);
    for step in [0.25, 0.3] {
        let options = SearchOptions::new(step, 1e-8);
        assert!(windows(0.0..=1.0, NonPositive, options, tangent).is_empty());
        assert_eq!(
            windows(0.0..=1.0, NonNegative, options, tangent),
            [Window {
                start: 0.0,
                end: 1.0
            }]
        );
    }
}

#[test]
fn consecutive_sampled_tangencies_can_create_a_spurious_window() {
    // The true nonnegative set consists of two isolated points. The scan
    // sees adjacent zero samples and misses the inactive gap between them.
    let signal = |x: f64| -((x - 0.25) * (x - 0.5)).powi(2);
    assert_eq!(signal(0.25), 0.0);
    assert_eq!(signal(0.5), 0.0);
    assert!(signal(0.375) < 0.0);
    assert_eq!(
        windows(
            0.0..=1.0,
            NonNegative,
            SearchOptions::new(0.25, 1e-8),
            signal
        ),
        [Window {
            start: 0.25,
            end: 0.5
        }]
    );
}

#[test]
fn zero_plateau_edges_are_refined_and_sign_jumps_need_no_root() {
    let tolerance = 1e-8;
    let options = SearchOptions::new(0.25, tolerance);
    let plateau = |x: f64| (x - 0.31).min(0.59 - x).min(0.0);
    let found = windows(0.0..=1.0, NonNegative, options, plateau);
    assert_eq!(found.len(), 1);
    assert_inward(found[0], 0.31, 0.59, tolerance);

    let jump = |x| if x < 0.46 { -1.0 } else { 1.0 };
    let found = windows(0.0..=1.0, NonNegative, options, jump);
    assert_eq!(found.len(), 1);
    assert_inward(found[0], 0.46, 1.0, tolerance);
}

#[test]
fn singleton_has_one_evaluation_and_no_window() {
    for value in [-1.0, 0.0, 1.0] {
        let mut calls = Vec::new();
        let found = windows(0.5..=0.5, NonNegative, SearchOptions::new(1.0, 0.1), |x| {
            calls.push(x);
            value
        });
        assert!(found.is_empty());
        assert_eq!(calls, [0.5]);
    }
}

#[test]
fn typed_f32_coordinates_and_independent_signal_types() {
    type Seconds32 = Quantity<unit::Second, f32>;
    let time = Seconds32::new;
    let slope = Quantity::<qtty::Per<unit::Meter, unit::Second>, f32>::new(2.0);
    let found = windows(
        time(0.0)..=time(1.0),
        NonNegative,
        SearchOptions::new(time(0.2), time(1e-5)),
        |x| (x - time(0.42)) * slope,
    );
    assert_eq!(found.len(), 1);
    assert!(found[0].start >= time(0.42));
    assert!(found[0].start - time(0.42) <= time(1e-5));
    assert_eq!(found[0].end, time(1.0));

    let mixed = windows(
        0.0_f32..=1.0,
        NonPositive,
        SearchOptions::new(0.25, 1e-5),
        |x| Meter::new(f64::from(x) - 0.5),
    );
    assert_eq!(
        mixed,
        [Window {
            start: 0.0,
            end: 0.5
        }]
    );

    let mixed = windows(
        Second::new(0.0)..=Second::new(1.0),
        NonNegative,
        SearchOptions::new(Second::new(0.25), Second::new(1e-5)),
        |_| 1.0_f32,
    );
    assert_eq!(
        mixed,
        [Window {
            start: Second::new(0.0),
            end: Second::new(1.0)
        }]
    );
}

#[test]
fn configuration_is_validated_before_callbacks() {
    use SearchError::*;

    let scan = |domain, cfg| {
        scan_windows(
            domain,
            NonNegative,
            cfg,
            |_| -> Result<f64, Infallible> { panic!("invalid search called evaluator") },
            |_| panic!("invalid search emitted a window"),
        )
    };
    let cfg = SearchOptions::new(0.25, 1e-9);
    assert_eq!(scan(RangeInclusive::new(1.0, 0.0), cfg), Err(InvalidDomain));
    assert_eq!(scan(f64::NAN..=2.0, cfg), Err(InvalidDomain));
    assert_eq!(scan(0.0..=f64::INFINITY, cfg), Err(InvalidDomain));
    for invalid in [0.0, -1.0, f64::NAN, f64::INFINITY] {
        assert_eq!(
            scan(
                0.0..=1.0,
                SearchOptions {
                    step: invalid,
                    ..cfg
                }
            ),
            Err(InvalidStep)
        );
        assert_eq!(
            scan(
                0.0..=1.0,
                SearchOptions {
                    boundary_tolerance: invalid,
                    ..cfg
                }
            ),
            Err(InvalidBoundaryTolerance)
        );
    }
    assert_eq!(
        scan(
            0.0..=1.0,
            SearchOptions {
                max_evaluations: 0,
                ..cfg
            }
        ),
        Err(InvalidEvaluationLimit)
    );
}

#[test]
fn evaluations_fail_explicitly_during_scanning_or_refinement() {
    let options = SearchOptions::new(1.0, 1e-6);
    let run = |fail_at| {
        scan_windows(
            0.0..=1.0,
            NonNegative,
            options,
            |x| {
                if x == fail_at {
                    Err("missing sample")
                } else {
                    Ok(x - 0.4)
                }
            },
            |_| panic!("search should fail before emitting a window"),
        )
    };
    for at in [0.0, 1.0, 0.5] {
        assert_eq!(
            run(at),
            Err(SearchError::Evaluation {
                at,
                source: "missing sample"
            })
        );
    }
    for value in [f64::NAN, f64::INFINITY, f64::NEG_INFINITY] {
        let result = scan_windows(
            0.0..=1.0,
            NonNegative,
            options,
            |x| Ok::<_, Infallible>(if x == 0.5 { value } else { x - 0.4 }),
            |_| panic!("non-finite sample produced a window"),
        );
        assert_eq!(result, Err(SearchError::NonFiniteValue(0.5)));
    }
}

#[test]
fn budgets_count_midpoints_and_allow_success_on_last_iteration() {
    let options = SearchOptions {
        max_evaluations: 3,
        max_refinements: 1,
        ..SearchOptions::new(1.0, 0.5)
    };
    let mut sampled = Vec::new();
    let result = windows(0.0..=1.0, NonNegative, options, |x| {
        sampled.push(x);
        x - 0.4
    });
    assert_eq!(sampled, [0.0, 1.0, 0.5]);
    assert_eq!(
        result,
        [Window {
            start: 0.5,
            end: 1.0
        }]
    );

    let run = |cfg| {
        scan_windows(
            0.0..=1.0,
            NonNegative,
            cfg,
            |x| Ok::<_, Infallible>(x - 0.4),
            |_| panic!("limited refinement emitted a window"),
        )
    };
    assert_eq!(
        run(SearchOptions {
            max_evaluations: 2,
            ..options
        }),
        Err(SearchError::EvaluationLimit(0.5))
    );
    assert_eq!(
        run(SearchOptions {
            boundary_tolerance: 0.25,
            ..options
        }),
        Err(SearchError::RefinementLimit {
            start: 0.0,
            end: 0.5
        })
    );
}

#[test]
fn detects_scan_and_refinement_stagnation() {
    let start = 1.0_f32;
    let end = f32::from_bits(start.to_bits() + 1);
    let distance = end - start;
    let run = |step| {
        scan_windows(
            start..=end,
            NonNegative,
            SearchOptions::new(step, distance / 2.0),
            |x| Ok::<_, Infallible>(if x == start { -1.0 } else { 1.0 }),
            |_| panic!("stalled search emitted a window"),
        )
    };
    assert_eq!(run(distance / 2.0), Err(SearchError::ScanStalled(start)));
    assert_eq!(
        run(distance),
        Err(SearchError::RefinementStalled { start, end })
    );
}

#[test]
fn midpoint_and_clipping_handle_extreme_scales() {
    let start = f64::MAX * 0.75;
    let root = f64::MAX * 0.875;
    let found = windows(
        start..=f64::MAX,
        NonNegative,
        SearchOptions::new(f64::MAX, f64::MAX * 1e-10),
        |x| x - root,
    );
    assert_eq!(
        found,
        [Window {
            start: root,
            end: f64::MAX
        }]
    );

    let tiny = f64::from_bits(1);
    let found = windows(
        0.0..=8.0 * tiny,
        NonNegative,
        SearchOptions::new(8.0 * tiny, tiny),
        |x| x - 3.0 * tiny,
    );
    assert_eq!(
        found,
        [Window {
            start: 3.0 * tiny,
            end: 8.0 * tiny
        }]
    );
}

#[test]
fn streaming_preserves_closed_windows_before_a_failure() {
    let options = SearchOptions::new(0.25, 1e-8);
    let signal = |x| {
        if x == 1.0 {
            Err("missing")
        } else {
            Ok(0.5 - x)
        }
    };
    let mut emitted = Vec::new();
    let error = scan_windows(0.0..=1.0, NonNegative, options, signal, |w| emitted.push(w));
    assert_eq!(
        emitted,
        [Window {
            start: 0.0,
            end: 0.5
        }]
    );
    assert_eq!(
        error,
        Err(SearchError::Evaluation {
            at: 1.0,
            source: "missing"
        })
    );

    #[cfg(feature = "alloc")]
    {
        use sinum::events::find_windows;
        assert_eq!(
            find_windows(0.0..=1.0, NonNegative, options, signal),
            error.map(|()| emitted)
        );
        let collected = find_windows(0.0..=1.0, NonNegative, options, |x| {
            Ok::<_, Infallible>(0.5 - x)
        });
        assert_eq!(
            collected,
            Ok(vec![Window {
                start: 0.0,
                end: 0.5
            }])
        );
    }
}

#[test]
fn callback_error_retains_its_source() {
    use core::error::Error;

    let err = scan_windows(
        0.0..=1.0,
        NonNegative,
        SearchOptions::new(0.25, 1e-8),
        |_| Err::<f64, _>(std::io::Error::other("failed")),
        |_| {},
    )
    .unwrap_err();
    assert_eq!(err.source().unwrap().to_string(), "failed");
    assert_eq!(err.to_string(), "evaluation failed at 0.0: failed");
    assert!(SearchError::<f64, Infallible>::InvalidDomain
        .source()
        .is_none());
}

proptest! {
    #[test]
    fn analytic_quadratic_with_separated_roots(
        base in -1000..1000_i32,
        separation in 32..400_i32,
        step in 1..16_i32,
        tolerance_power in 8..32_i32,
    ) {
        // Binary scaling keeps the analytic roots exact. Their separation
        // exceeds the sampling increment for every generated case.
        let left = f64::from(base) / 16.0;
        let right = left + f64::from(separation) / 16.0;
        let tolerance = 2.0_f64.powi(-tolerance_power);
        let found = windows(
            (left - 2.0)..=(right + 2.0),
            NonNegative,
            SearchOptions::new(f64::from(step) / 16.0, tolerance),
            |x| (x - left) * (right - x),
        );
        prop_assert_eq!(found.len(), 1);
        assert_inward(found[0], left, right, tolerance);
    }
}
