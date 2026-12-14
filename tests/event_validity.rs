//! Independent boundary and run references for the conditional window contract.

use core::convert::Infallible;
use core::f64::consts::PI;
use core::ops::RangeInclusive;

use proptest::prelude::*;
use qtty::{unit, Meter, Quantity, Second};
use sinum::events::{
    scan_windows, scan_windows_conditionally, ActiveSign::NonNegative, MinimumRunWidths,
    SearchError, SearchOptions, Window,
};

fn bounds(active: f64, inactive: f64) -> MinimumRunWidths<f64> {
    MinimumRunWidths { active, inactive }
}

fn assert_windows(found: &[Window<f64>], reference: &[(f64, f64)], tolerance: f64) {
    assert_eq!(found.len(), reference.len());
    for (window, &(start, end)) in found.iter().zip(reference) {
        assert!(window.start >= start && window.start - start <= tolerance);
        assert!(window.end <= end && end - window.end <= tolerance);
        assert!(window.start < window.end);
    }
    assert!(found.windows(2).all(|pair| pair[0].end < pair[1].start));
}

fn check(
    domain: RangeInclusive<f64>,
    minimum_widths: MinimumRunWidths<f64>,
    signal: impl Fn(f64) -> f64,
    reference: &[(f64, f64)],
) {
    let options = SearchOptions::new(0.375, 1e-8);
    let mut found = Vec::new();
    let completion = scan_windows_conditionally(
        domain,
        NonNegative,
        options,
        minimum_widths,
        |x| Ok::<_, Infallible>(signal(x)),
        |w| found.push(w),
    )
    .unwrap();
    assert_eq!(completion.minimum_widths(), minimum_widths);
    assert_eq!(completion.boundary_tolerance(), options.boundary_tolerance);
    assert_windows(&found, reference, options.boundary_tolerance);
}

#[test]
fn conditional_analytic_runs_and_clipped_endpoints() {
    check(-2.0..=2.0, bounds(1.0, 1.0), |x| x, &[(0.0, 2.0)]);
    check(
        -2.0..=2.0,
        bounds(1.0, 1.0),
        |x| x.powi(3) * (x - 1.0).powi(2),
        &[(0.0, 2.0)],
    );
    check(
        -4.0..=3.0,
        bounds(1.0, 1.0),
        |x| -(x + 3.0) * (x + 1.0) * (x - 1.0) * (x - 2.0),
        &[(-3.0, -1.0), (1.0, 2.0)],
    );
    check(
        0.5..=(4.0 * PI + 0.5),
        bounds(0.49, 3.0),
        f64::sin,
        &[(0.5, PI), (2.0 * PI, 3.0 * PI), (4.0 * PI, 4.0 * PI + 0.5)],
    );
    check(
        0.0..=3.0,
        bounds(1.0, 1.0),
        |x| (x - 1.0).min(2.0 - x).min(0.0),
        &[(1.0, 2.0)],
    );
    check(
        0.0..=3.0,
        bounds(1.0, 1.0),
        |x| if 1.0 < x && x < 2.0 { 1.0 } else { -1.0 },
        &[(1.0, 2.0)],
    );
    for value in [1.0, 0.0, -0.0] {
        check(0.0..=2.0, bounds(1.0, 1.0), |_| value, &[(0.0, 2.0)]);
    }
    check(0.0..=2.0, bounds(1.0, 1.0), |_| -1.0, &[]);
    check(1.0..=1.0, bounds(1.0, 1.0), |_| 0.0, &[]);
}

#[test]
fn threshold_checks_the_real_gap_even_when_rounded_widths_tie() {
    // All three subtractions round to 1. The exact widths straddle 1.
    let tiny = f64::from_bits(1);
    for start in [-tiny, 0.0, tiny] {
        assert_eq!(1.0 - start, 1.0);
        let mut calls = Vec::new();
        let result = scan_windows_conditionally(
            start..=1.5,
            NonNegative,
            SearchOptions::new(1.0, 0.125),
            bounds(1.0, 2.0),
            |x| {
                calls.push(x);
                Ok::<_, Infallible>(-1.0)
            },
            |_| panic!("constant inactive signal emitted a window"),
        );
        if start > 0.0 {
            assert!(result.is_ok());
            assert_eq!(calls, [start, 1.0, 1.5]);
        } else {
            assert_eq!(
                result,
                Err(SearchError::InsufficientSampling {
                    start,
                    end: 1.0,
                    minimum_width: 1.0
                })
            );
            assert_eq!(calls, [start]);
        }
    }
}

#[test]
fn rounded_coordinate_advance_can_exceed_the_requested_step() {
    // At 2^24, a requested f32 step of 3 rounds upwards to a gap of 4.
    let start = 16_777_216.0_f32;
    let end = start + 8.0;
    let err = scan_windows_conditionally(
        start..=end,
        NonNegative,
        SearchOptions::new(3.0, 1.0),
        MinimumRunWidths {
            active: 3.5,
            inactive: 8.0,
        },
        |_| Ok::<_, Infallible>(-1.0),
        |_| {},
    )
    .unwrap_err();
    assert_eq!(
        err,
        SearchError::InsufficientSampling {
            start,
            end: start + 4.0,
            minimum_width: 3.5,
        }
    );
}

#[test]
fn boundary_tolerance_rejects_a_width_rounded_down_to_the_limit() {
    let start = -f64::from_bits(1);
    let options = SearchOptions {
        max_refinements: 0,
        ..SearchOptions::new(1.0, 1.0)
    };
    let signal = |x| Ok::<_, Infallible>(x - 0.75);
    assert_eq!(
        scan_windows(start..=1.0, NonNegative, options, signal, |_| {}),
        Err(SearchError::RefinementLimit { start, end: 1.0 }),
    );
}

#[test]
fn valid_sampling_can_still_collapse_an_inward_window() {
    // Width 1.5 exceeds the step, yet only one sample lies inside the run.
    let signal = |x: f64| Ok::<_, Infallible>(0.75 - (x - 2.0).abs());
    let widths = bounds(1.5, 1.25);
    let coarse = SearchOptions::new(1.0, 1.0);
    scan_windows(0.0..=4.0, NonNegative, coarse, signal, |_| {
        panic!("collapsed estimate")
    })
    .unwrap();
    let run = |options, emit: &mut Vec<_>| {
        scan_windows_conditionally(0.0..=4.0, NonNegative, options, widths, signal, |w| {
            emit.push(w)
        })
    };
    let mut found = Vec::new();
    assert_eq!(
        run(coarse, &mut found),
        Err(SearchError::CollapsedWindow(2.0))
    );
    assert!(found.is_empty());
    assert!(run(SearchOptions::new(1.0, 0.125), &mut found).is_ok());
    assert_windows(&found, &[(1.25, 2.75)], 0.125);
}

#[test]
fn multiple_crossings_in_one_bracket_do_not_identify_a_specific_root() {
    let signal = |x| Ok::<_, Infallible>((x - 0.125) * (x - 0.25) * (x - 0.75));
    let options = SearchOptions::new(1.0, 1e-9);
    let mut found = Vec::new();
    scan_windows(0.0..=2.0, NonNegative, options, signal, |w| found.push(w)).unwrap();
    assert_windows(&found, &[(0.75, 2.0)], 1e-9);
    assert!(matches!(
        scan_windows_conditionally(
            0.0..=2.0,
            NonNegative,
            options,
            bounds(0.125, 0.125),
            signal,
            |_| {}
        ),
        Err(SearchError::InsufficientSampling { .. }),
    ));
}

#[test]
fn invalid_assumptions_and_partial_streams_have_no_completion() {
    for invalid in [0.0, -1.0, f64::NAN, f64::INFINITY] {
        for widths in [bounds(invalid, 1.0), bounds(1.0, invalid)] {
            assert_eq!(
                scan_windows_conditionally(
                    0.0..=3.0,
                    NonNegative,
                    SearchOptions::new(0.25, 0.01),
                    widths,
                    |_| -> Result<f64, Infallible> {
                        panic!("invalid configuration called evaluator")
                    },
                    |_| {}
                ),
                Err(SearchError::InvalidMinimumRunWidth),
            );
        }
    }

    let mut found = Vec::new();
    let options = SearchOptions {
        max_evaluations: 7,
        ..SearchOptions::new(0.25, 0.25)
    };
    let widths = bounds(1.0, 2.0);
    let signal = |x| Ok::<_, Infallible>(1.0 - x);
    let result = scan_windows_conditionally(0.0..=3.0, NonNegative, options, widths, signal, |w| {
        found.push(w)
    });
    assert_eq!(result, Err(SearchError::EvaluationLimit(1.75)));
    assert_windows(&found, &[(0.0, 1.0)], 0.0);

    #[cfg(feature = "alloc")]
    assert_eq!(
        sinum::events::find_windows_conditionally(0.0..=3.0, NonNegative, options, widths, signal),
        Err(SearchError::EvaluationLimit(1.75)),
    );
}

#[test]
fn typed_conditional_windows_agree_after_coordinate_conversion() {
    type Seconds32 = Quantity<unit::Second, f32>;
    type Milliseconds32 = Quantity<unit::Millisecond, f32>;
    let mut seconds = None;
    let mut milliseconds = None;
    scan_windows_conditionally(
        Seconds32::new(0.0)..=Seconds32::new(4.0),
        NonNegative,
        SearchOptions::new(Seconds32::new(0.5), Seconds32::new(0.125)),
        MinimumRunWidths {
            active: Seconds32::new(1.5),
            inactive: Seconds32::new(1.25),
        },
        |x| {
            Ok::<_, Infallible>(Meter::new(
                if Seconds32::new(1.25) <= x && x <= Seconds32::new(2.75) {
                    1.0
                } else {
                    -1.0
                },
            ))
        },
        |w| seconds = Some(w),
    )
    .unwrap();
    scan_windows_conditionally(
        Milliseconds32::new(0.0)..=Milliseconds32::new(4000.0),
        NonNegative,
        SearchOptions::new(Milliseconds32::new(500.0), Milliseconds32::new(125.0)),
        MinimumRunWidths {
            active: Milliseconds32::new(1500.0),
            inactive: Milliseconds32::new(1250.0),
        },
        |x| {
            Ok::<_, Infallible>(
                if Milliseconds32::new(1250.0) <= x && x <= Milliseconds32::new(2750.0) {
                    1.0
                } else {
                    -1.0
                },
            )
        },
        |w| milliseconds = Some(w),
    )
    .unwrap();
    let seconds = seconds.unwrap();
    let milliseconds = milliseconds.unwrap();
    assert_eq!(seconds.start, Seconds32::new(1.25));
    assert_eq!(seconds.end, Seconds32::new(2.75));
    assert_eq!(seconds.start.to::<unit::Millisecond>(), milliseconds.start);
    assert_eq!(seconds.end.to::<unit::Millisecond>(), milliseconds.end);

    let tiny = Second::new(f64::from_bits(1));
    let one = Second::new(1.0);
    let result = scan_windows_conditionally(
        (Second::zero() - tiny)..=one,
        NonNegative,
        SearchOptions::new(one, tiny),
        MinimumRunWidths {
            active: one,
            inactive: one,
        },
        |_| Ok::<_, Infallible>(-1.0),
        |_| {},
    );
    assert!(matches!(
        result,
        Err(SearchError::InsufficientSampling { .. })
    ));
}

proptest! {
    #[test]
    fn separated_quadratic_runs_are_complete_sound_and_repeatable(
        base in -100..100_i32,
        width in 9..48_i32,
        step in 1..8_i32,
        exponent in 4..20_i32,
    ) {
        // Dyadic input values and exact factor roots give an independent reference.
        let left = f64::from(base) / 8.0;
        let width = f64::from(width) / 8.0;
        let right = left + width;
        let tolerance = 2.0_f64.powi(-exponent);
        let options = SearchOptions::new(f64::from(step) / 8.0, tolerance);
        let domain = (left - 1.0)..=(right + 1.0);
        // Activate the other side of a quadratic to test both clipped windows and the gap.
        let signal = |x| Ok::<_, Infallible>((x - left) * (x - right));
        let widths = bounds(1.0, width);
        let run = || {
            let mut found = Vec::new();
            let completion = scan_windows_conditionally(domain.clone(), NonNegative, options, widths, signal, |w| found.push(w)).unwrap();
            (completion, found)
        };
        let result = run();
        assert_windows(&result.1, &[(left - 1.0, left), (right, right + 1.0)], tolerance);
        prop_assert_eq!(&result, &run());
        #[cfg(feature = "alloc")]
        {
            let collected = sinum::events::find_windows_conditionally(domain, NonNegative, options, widths, signal).unwrap();
            prop_assert_eq!(collected.completion(), &result.0);
            prop_assert_eq!(collected.windows(), result.1.as_slice());
            prop_assert_eq!(collected.into_parts(), result);
        }
    }
}

#[test]
fn high_frequency_runs_can_alias_to_the_same_state_at_every_sample() {
    // Triangle waves shifted down have an active run of width 1/64
    // inside each of the 16 cells, while every grid point is inactive.
    let signal = |x: f64| {
        let phase = (16.0 * x).fract();
        Ok::<_, Infallible>(0.125 - (phase - 0.5).abs())
    };
    let options = SearchOptions::new(1.0 / 16.0, 1e-12);
    scan_windows(0.0..=1.0, NonNegative, options, signal, |_| {
        panic!("no grid samples are active")
    })
    .unwrap();
    assert!(matches!(
        scan_windows_conditionally(
            0.0..=1.0,
            NonNegative,
            options,
            bounds(1.0 / 64.0, 3.0 / 128.0),
            signal,
            |_| {},
        ),
        Err(SearchError::InsufficientSampling { .. }),
    ));
}

#[test]
fn conditional_refinement_reuses_samples_and_propagates_uncertain_signs() {
    // The true switch is between 1.0 and 1.25, with both runs wider
    // than the step. The first midpoint is at 1.125.
    let options = SearchOptions::new(0.25, 0.0625);
    let signal = |x| Ok::<_, Infallible>(x - 1.125);
    let mut best_effort_calls = Vec::new();
    let mut conditional_calls = Vec::new();
    scan_windows(
        0.0..=3.0,
        NonNegative,
        options,
        |x| {
            best_effort_calls.push(x);
            signal(x)
        },
        |_| {},
    )
    .unwrap();
    scan_windows_conditionally(
        0.0..=3.0,
        NonNegative,
        options,
        bounds(1.0, 1.0),
        |x| {
            conditional_calls.push(x);
            signal(x)
        },
        |_| {},
    )
    .unwrap();
    assert_eq!(best_effort_calls, conditional_calls);
    assert_eq!(conditional_calls.len(), 13 + 2);

    let result = scan_windows_conditionally(
        0.0..=3.0,
        NonNegative,
        options,
        bounds(1.0, 1.0),
        |x| {
            if x == 1.125 {
                Err("indeterminate sign")
            } else {
                Ok(x - 1.125)
            }
        },
        |_| panic!("incomplete refinement emitted a window"),
    );
    assert_eq!(
        result,
        Err(SearchError::Evaluation {
            at: 1.125,
            source: "indeterminate sign"
        })
    );

    let result = scan_windows_conditionally(
        0.0..=3.0,
        NonNegative,
        options,
        bounds(1.0, 1.0),
        |x| Ok::<_, Infallible>(if x == 1.125 { f64::NAN } else { x - 1.125 }),
        |_| panic!("nonfinite refinement sample emitted a window"),
    );
    assert_eq!(result, Err(SearchError::NonFiniteValue(1.125)));
}
