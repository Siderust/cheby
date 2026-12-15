use sinum::quadrature::adaptive::{AdaptiveFailure, AdaptiveOptions, AdaptiveWorkspace};

fn main() -> Result<(), AdaptiveFailure<f64>> {
    let mut workspace = AdaptiveWorkspace::<_, _, 64>::new();
    let options = AdaptiveOptions::new(1e-11, 1e-11);
    let result = workspace.integrate(0.0, 10.0, options, |x: f64| (-x * x).exp())?;
    println!(
        "Converged after {} evaluations and {} bisections. Integral {:.12} with estimated error {:.2e}.",
        result.evaluations, result.subdivisions, result.value, result.abs_error
    );
    Ok(())
}
