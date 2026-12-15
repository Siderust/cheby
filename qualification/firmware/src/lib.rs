#![no_std]

/// Exercise dynamically owned coefficients in the allocation-enabled probe.
/// The final consumer supplies the allocator for its execution platform.
#[cfg(feature = "alloc")]
pub fn check_alloc() {
    let series = sinum::fit_dyn_from_fn(4, |x| 1.0 + x * x).unwrap();
    core::hint::black_box(&series);
    assert!((series.evaluate(0.25) - 1.0625).abs() <= 2e-14);
}
