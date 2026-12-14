//! Estimate when a linearly changing displacement lies inside a tolerance band.
//!
//! The scan step is 0.125 seconds, shorter than the 0.5-second active interval.
//! The boundaries are refined independently of that step.

use core::convert::Infallible;

use qtty::{unit, Meter, Quantity, Second};
use sinum::events::{scan_windows, ActiveSign, SearchOptions};

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let zero_time = Second::new(1.25);
    let rate = Quantity::<qtty::Per<unit::Meter, unit::Second>>::new(2.0);
    let band = Meter::new(0.5);
    let tolerance = Second::new(1e-8);
    let mut found = None;

    scan_windows(
        Second::new(0.0)..=Second::new(2.3),
        ActiveSign::NonNegative,
        SearchOptions::new(Second::new(0.125), tolerance),
        |time| Ok::<_, Infallible>(band - ((time - zero_time) * rate).abs()),
        |window| found = Some(window),
    )?;

    // The meter-valued signal crosses zero 0.25 seconds on each side of zero_time.
    let window = found.expect("one window in the displacement band");
    assert!((window.start - Second::new(1.0)).abs() <= tolerance);
    assert!((window.end - Second::new(1.5)).abs() <= tolerance);
    println!("[{}, {}]", window.start, window.end);
    Ok(())
}
