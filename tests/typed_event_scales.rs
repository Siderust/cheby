//! IEEE-754 boundary and termination cases for Qtty event coordinates.

use core::convert::Infallible;
use core::fmt::Debug;

use sinum::events::{
    scan_windows, ActiveSign::NonNegative, EventCoordinate, SearchOptions, Window,
};

fn check_single_transition<X: EventCoordinate + Debug>(
    start: X,
    end: X,
    step: X,
    root: X,
    tolerance: X,
) {
    // An analytic linear signal with a unique, exactly representable zero.
    // These cases form one scan bracket, followed by interior refinements.
    let mut samples = Vec::new();
    let mut windows = Vec::new();
    scan_windows(
        start..=end,
        NonNegative,
        SearchOptions {
            max_evaluations: 32,
            ..SearchOptions::new(step, tolerance)
        },
        |x| {
            assert!(x.is_finite());
            samples.push(x);
            Ok::<_, Infallible>(x - root)
        },
        |window| windows.push(window),
    )
    .unwrap();

    let [first, second, refinements @ ..] = samples.as_slice() else {
        panic!("missing scan endpoints: {samples:?}");
    };
    assert_eq!((*first, *second), (start, end));
    assert!(!refinements.is_empty(), "expected at least one midpoint");
    let (mut inactive, mut active) = (start, end);
    for &sample in refinements {
        assert!(
            inactive < sample && sample < active,
            "sample {sample:?} escaped [{inactive:?}, {active:?}]"
        );
        if sample < root {
            inactive = sample;
        } else {
            active = sample;
        }
    }

    assert!(inactive < root && root <= active);
    assert!(active - inactive <= tolerance);
    assert!(active - root <= tolerance);
    assert_eq!(windows, [Window { start: active, end }]);
}

// Instantiate the same analytic cases with each IEEE-754 representation.
// Each unit is retained throughout the search and refinement.
macro_rules! typed_scale_tests {
    ($module:ident, $float:ty) => {
        mod $module {
            use super::*;
            use qtty::{unit::Second, Quantity};
            use sinum::events::SearchError;

            type Coordinate = Quantity<Second, $float>;

            #[test]
            fn large_same_sign_midpoints_and_clipped_scan() {
                let max = <$float>::MAX;
                // The exact power of two immediately above MAX/2.
                let power = (max / 2.0).next_up();
                let start = Coordinate::new(power);
                let end = Coordinate::new(1.75 * power);
                let midpoint = Coordinate::new(1.375 * power);
                let tolerance = Coordinate::new(power / 64.0);

                assert!((start + end).value().is_infinite());
                assert_eq!(start.midpoint(end), midpoint);
                assert_eq!((-end).midpoint(-start), -midpoint);
                // The scan's proposed coordinate overflows, so its second
                // evaluation must use the exact finite upper query bound.
                assert!((start + Coordinate::new(max)).value().is_infinite());
                check_single_transition(start, end, Coordinate::new(max), midpoint, tolerance);
                check_single_transition(-end, -start, Coordinate::new(max), -midpoint, tolerance);
            }

            #[test]
            fn opposite_sign_midpoints_and_overflowing_bracket_width() {
                let max = <$float>::MAX;
                assert_eq!(
                    Coordinate::new(-max).midpoint(Coordinate::new(max)),
                    Coordinate::new(0.0)
                );

                // With a MAX step, the exact sum is halfway between
                // MAX - 2*ulp and MAX - ulp. Ties-to-even rounds upward
                // to MAX - ulp, so the resulting width rounds to infinity.
                let ulp = max - max.next_down();
                let start = Coordinate::new(-1.5 * ulp);
                let end = Coordinate::new(max.next_down());
                let step = Coordinate::new(max);
                assert_eq!(start + step, end);
                assert!((end - start).value().is_infinite());

                let root = Coordinate::new(max / 4.0);
                let tolerance = Coordinate::new(max / 128.0);
                check_single_transition(start, end, step, root, tolerance);
            }

            #[test]
            fn subnormal_midpoints_preserve_an_interior_coordinate() {
                let tiny = <$float>::from_bits(1);
                let start = Coordinate::new(3.0 * tiny);
                let end = Coordinate::new(7.0 * tiny);
                let root = Coordinate::new(4.0 * tiny);
                let step = Coordinate::new(4.0 * tiny);
                let tolerance = Coordinate::new(tiny);

                assert_eq!(start.midpoint(end), Coordinate::new(5.0 * tiny));
                assert_eq!((-end).midpoint(-start), Coordinate::new(-5.0 * tiny));
                check_single_transition(start, end, step, root, tolerance);
                check_single_transition(-end, -start, step, -root, tolerance);
            }

            #[test]
            fn adjacent_coordinates_report_scan_and_refinement_stagnation() {
                let one: $float = 1.0;
                let start = Coordinate::new(one);
                let end = Coordinate::new(one.next_up());
                let distance = end - start;
                let half_distance = distance * 0.5;
                let midpoint = start.midpoint(end);

                assert!(midpoint.is_finite());
                assert!(midpoint == start || midpoint == end);
                let run = |step, expected_samples: &[Coordinate]| {
                    let mut samples = Vec::new();
                    let result = scan_windows(
                        start..=end,
                        NonNegative,
                        SearchOptions::new(step, half_distance),
                        |x| {
                            samples.push(x);
                            Ok::<_, Infallible>(x - end)
                        },
                        |_| panic!("a stalled search emitted a window"),
                    );
                    assert_eq!(samples, expected_samples);
                    result
                };
                assert_eq!(
                    run(half_distance, &[start]),
                    Err(SearchError::ScanStalled(start))
                );
                assert_eq!(
                    run(distance, &[start, end]),
                    Err(SearchError::RefinementStalled { start, end })
                );
            }
        }
    };
}

typed_scale_tests!(f32_coordinates, f32);
typed_scale_tests!(f64_coordinates, f64);
