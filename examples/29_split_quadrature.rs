use sinum::quadrature::adaptive::{AdaptiveFailure, AdaptiveOptions, AdaptiveWorkspace};

fn main() -> Result<(), AdaptiveFailure<f64>> {
    let mut workspace = AdaptiveWorkspace::<_, _, 32>::new();
    // The function jumps at x = 1. Its two pieces integrate to 1 and 4.
    let result =
        workspace.integrate_split(0.0, 3.0, &[1.0], AdaptiveOptions::new(1e-12, 0.0), |x| {
            if x < 1.0 {
                x * 2.0
            } else {
                2.0
            }
        })?;
    println!(
        "Piecewise integral {:.12}, analytical value 5",
        result.value
    );
    assert!((result.value - 5.0).abs() < 1e-12);
    Ok(())
}
