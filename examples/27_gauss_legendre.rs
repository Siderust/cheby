use sinum::quadrature::{gauss_legendre::GaussLegendreRule, QuadratureError};
use sinum::Domain;

fn main() -> Result<(), QuadratureError> {
    let rule = GaussLegendreRule::<3>::new()?;
    let result = rule.integrate_domain(Domain::new(0.0, 2.0), |x: f64| x.powi(4))?;
    println!("Integral {result:.12}, analytical value 6.4");
    assert!((result - 6.4).abs() < 1e-13);
    Ok(())
}
