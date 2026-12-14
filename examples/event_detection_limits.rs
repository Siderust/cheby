//! Compare discovery and boundary refinement using a quadratic with known roots.
//!
//! The roots are 3/8 and 5/8. The active run has width 1/4, and the
//! two inactive runs in [0, 1] each have width 3/8.

use core::convert::Infallible;
use sinum::events::{
    scan_windows, scan_windows_conditionally, ActiveSign::NonNegative, MinimumRunWidths,
    SearchError, SearchOptions, Window,
};

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let signal = |x| Ok::<_, Infallible>((x - 0.375) * (0.625 - x));
    let coarse = SearchOptions::new(1.0, 1e-12);
    let mut windows = Vec::new();

    scan_windows(0.0..=1.0, NonNegative, coarse, signal, |w| windows.push(w))?;
    assert!(windows.is_empty());
    println!("Coarse best-effort sampling missed the active run.");

    let widths = MinimumRunWidths {
        active: 0.25,
        inactive: 0.375,
    };
    match scan_windows_conditionally(0.0..=1.0, NonNegative, coarse, widths, signal, |_| {}) {
        Err(err @ SearchError::InsufficientSampling { .. }) => println!("{err}"),
        Err(err) => return Err(err.into()),
        Ok(_) => unreachable!("a unit sample gap exceeds the active run width"),
    }

    let fine = SearchOptions::new(0.125, coarse.boundary_tolerance);
    let complete = scan_windows_conditionally(0.0..=1.0, NonNegative, fine, widths, signal, |w| {
        windows.push(w)
    })?;
    assert_eq!(
        windows,
        [Window {
            start: 0.375,
            end: 0.625,
        }]
    );
    println!(
        "{windows:?} at coordinate tolerance {}",
        complete.boundary_tolerance()
    );
    Ok(())
}
