use core::convert::Infallible;
use qtty::{unit, Meter, Per, Quantity, Second};
use sinum::nonlinear::{fixed_point, ComponentTolerance, Options};
use sinum::ode::{rk4_integrate, Point};
use sinum::quadrature::adaptive::{AdaptiveOptions, AdaptiveWorkspace};
use sinum::quadrature::gauss_legendre::GaussLegendreRule;
use sinum::spectral::differentiation_matrix_into;
use sinum::{chebyshev_roots, evaluate, fit_coeffs_into, FitError};

type Speed = Quantity<Per<unit::Meter, unit::Second>>;

/// Return scalar values in the units shown below. Assert against independent
/// closed forms so the host and firmware exercise the same checks.
pub fn run(scale: f64) -> [f64; 6] {
    let samples = chebyshev_roots::<5>().map(|x| Meter::new(scale + x * x));
    let mut coeffs = [Meter::new(0.0); 5];
    assert_eq!(
        fit_coeffs_into(&samples, &mut coeffs[..4]),
        Err(FitError::OutputLength)
    );
    fit_coeffs_into(&samples, &mut coeffs).unwrap();
    let approximation_m = evaluate(&coeffs, 0.25).value();
    assert!((approximation_m - (scale + 0.0625)).abs() <= 2e-14);

    let gaussian = GaussLegendreRule::<3>::new()
        .unwrap()
        .integrate(0.0, scale, |x| x * x * x * x)
        .unwrap();
    assert!((gaussian - scale * scale * scale * scale * scale / 5.0).abs() <= 2e-14);

    let mut workspace = AdaptiveWorkspace::<Second, Meter, 8>::new();
    let integral_m = workspace
        .integrate(
            Second::new(0.0),
            Second::new(scale),
            AdaptiveOptions::new(Meter::new(1e-12), 0.0),
            |t| Speed::new(t.value() * t.value()),
        )
        .unwrap()
        .value
        .value();
    assert!((integral_m - scale * scale * scale / 3.0).abs() <= 2e-14);

    let tolerance = ComponentTolerance::new(Meter::new(1e-12), 0.0).unwrap();
    let solution = fixed_point(
        |x: &Meter| Ok::<_, Infallible>(Meter::new(scale) + *x * 0.5),
        Meter::new(0.0),
        &Options::new(50, tolerance),
    )
    .unwrap()
    .state
    .value();
    assert!((solution - 2.0 * scale).abs() <= 2e-12);

    let ode = rk4_integrate(
        |x, _: &f64| Ok::<_, Infallible>(3.0 * x * x),
        Point { x: 0.0, state: 0.0 },
        scale,
        0.3,
        10,
    )
    .unwrap()
    .end
    .state;
    assert!((ode - scale * scale * scale).abs() <= 2e-14);
    let mut nodes = [0.0; 5];
    let mut matrix = [0.0; 25];
    differentiation_matrix_into(&mut nodes, &mut matrix).unwrap();
    // Row 0 differentiates x³ at x=1.
    let spectral = matrix[..5]
        .iter()
        .zip(nodes)
        .map(|(d, x)| d * scale * x * x * x)
        .sum::<f64>();
    assert!((spectral - 3.0 * scale).abs() <= 6e-14);

    [
        approximation_m,
        gaussian,
        integral_m,
        solution,
        ode,
        spectral,
    ]
}
