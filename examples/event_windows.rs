//! Find positive sine lobes with separate sampling and boundary controls.

use core::convert::Infallible;
use core::f64::consts::PI;

use sinum::events::{find_windows, ActiveSign, SearchOptions};

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let end = 4.0 * PI + 0.2;
    let tolerance = 1e-9;
    let windows = find_windows(
        0.2..=end,
        ActiveSign::NonNegative,
        SearchOptions::new(0.25, tolerance),
        |x: f64| Ok::<_, Infallible>(x.sin()),
    )?;

    // Each positive lobe and the intervening inactive gap is wider than 0.25.
    // The first and last windows are clipped by the search domain.
    let expected = [(0.2, PI), (2.0 * PI, 3.0 * PI), (4.0 * PI, end)];
    assert_eq!(windows.len(), expected.len());
    for (window, (start, end)) in windows.iter().zip(expected) {
        assert!((window.start - start).abs() <= tolerance);
        assert!((window.end - end).abs() <= tolerance);
        println!("[{:.9}, {:.9}]", window.start, window.end);
    }
    Ok(())
}
