use qtty::{Kilometer, Second};
use sinum::quadrature::adaptive::{AdaptiveFailure, AdaptiveOptions, AdaptiveWorkspace};

type Velocity = qtty::velocity::Velocity<qtty::unit::Kilometer, qtty::unit::Second>;

fn main() -> Result<(), AdaptiveFailure<Kilometer>> {
    let mut workspace = AdaptiveWorkspace::<Second, Kilometer, 32>::new();
    let options = AdaptiveOptions::new(Kilometer::new(1e-10), 0.0);
    let result = workspace.integrate(Second::new(0.0), Second::new(10.0), options, |t| {
        Velocity::new(2.0 + 0.1 * t.value())
    })?;
    let distance: Kilometer = result.value;
    let error: Kilometer = result.abs_error;
    println!(
        "Distance {:.12} km with estimated error {:.2e} km.",
        distance.value(),
        error.value()
    );
    assert!((distance.value() - 25.0).abs() < 1e-10);
    Ok(())
}
