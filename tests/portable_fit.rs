#![cfg(feature = "approx")]

use qtty::Meter;
use sinum::{chebyshev_roots, evaluate, fit_coeffs, fit_coeffs_into, FitError};

#[test]
fn fits_typed_samples_into_reused_storage() {
    // 3 + 2T1 - T3, evaluated independently using T3 = 4x³ - 3x.
    let values = chebyshev_roots::<7>().map(|x| Meter::new(3.0 + 5.0 * x - 4.0 * x * x * x));
    let mut coeffs = [Meter::new(f64::NAN); 7];
    fit_coeffs_into(&values, &mut coeffs).unwrap();
    assert_eq!(fit_coeffs(&values), coeffs);
    for (actual, expected) in coeffs.iter().zip([3.0, 2.0, 0.0, -1.0, 0.0, 0.0, 0.0]) {
        assert!((actual.value() - expected).abs() <= 4e-14);
    }
    fit_coeffs_into(&[Meter::new(-2.0); 7], &mut coeffs).unwrap();
    for x in [-1.0, 0.0, 1.0] {
        assert!((evaluate(&coeffs, x).value() + 2.0).abs() <= 4e-14);
    }
}

#[test]
fn rejects_empty_short_and_nonfinite_and_recovers_after_overflow() {
    let mut coeffs = [42.0; 2];
    assert_eq!(
        fit_coeffs_into(&[], &mut coeffs),
        Err(FitError::EmptySamples)
    );
    assert_eq!(
        fit_coeffs_into(&[0.0], &mut coeffs),
        Err(FitError::OutputLength)
    );
    for bad in [f64::NAN, f64::INFINITY, f64::NEG_INFINITY] {
        assert_eq!(
            fit_coeffs_into(&[0.0, bad], &mut coeffs),
            Err(FitError::NonFiniteSample)
        );
    }
    assert_eq!(coeffs, [42.0; 2]);
    assert_eq!(
        fit_coeffs_into(&[f64::MAX; 2], &mut coeffs),
        Err(FitError::NonFiniteCoefficient)
    );
    fit_coeffs_into(&[6.0; 2], &mut coeffs).unwrap();
    assert!((evaluate(&coeffs, 1.0) - 6.0).abs() <= 4e-14);

    let mut singleton = [0.0];
    fit_coeffs_into(&[7.0], &mut singleton).unwrap();
    assert_eq!(singleton, [7.0]);
}

#[cfg(feature = "alloc")]
#[test]
fn dynamic_and_caller_buffer_wrappers_agree() {
    let nodes = chebyshev_roots::<8>();
    let values = nodes.map(|x| 2.0 * x - x * x);
    let mut coeffs = [0.0; 8];
    fit_coeffs_into(&values, &mut coeffs).unwrap();
    assert_eq!(sinum::fit_coeffs_dyn(&values, &nodes), coeffs);
    let from_fn = sinum::fit_dyn_from_fn(7, |x| 2.0 * x - x * x).unwrap();
    assert_eq!(from_fn.coeffs(), coeffs);
}
