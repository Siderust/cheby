//! Locate when a linearly changing displacement lies inside a tolerance band.
//!
//! The active run has width 0.5 seconds and both inactive runs are wider.
//! The conditional scan checks the actual sample gaps against those bounds.

use core::convert::Infallible;

use qtty::{unit, Meter, Quantity, Second};
use sinum::events::{scan_windows_conditionally, ActiveSign, MinimumRunWidths, SearchOptions};

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let zero_time = Second::new(1.25);
    let rate = Quantity::<qtty::Per<unit::Meter, unit::Second>>::new(2.0);
    let band = Meter::new(0.5);
    let tolerance = Second::new(1e-8);
    let mut found = None;

    let complete = scan_windows_conditionally(
        Second::new(0.0)..=Second::new(2.3),
        ActiveSign::NonNegative,
        SearchOptions::new(Second::new(0.125), tolerance),
        MinimumRunWidths {
            active: Second::new(0.5),
            inactive: Second::new(0.75),
        },
        |time| Ok::<_, Infallible>(band - ((time - zero_time) * rate).abs()),
        |window| found = Some(window),
    )?;

    // The meter-valued signal crosses zero 0.25 seconds on each side of zero_time.
    let tolerance = complete.boundary_tolerance();
    let window = found.expect("one window in the displacement band");
    assert!((window.start - Second::new(1.0)).abs() <= tolerance);
    assert!((window.end - Second::new(1.5)).abs() <= tolerance);
    println!("[{}, {}]", window.start, window.end);
    Ok(())
}
