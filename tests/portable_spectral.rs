#![cfg(feature = "spectral-core")]

use sinum::spectral::{differentiation_matrix_into, MatrixShapeError};

#[test]
fn differentiates_polynomial_using_caller_storage() {
    let mut nodes = [f64::NAN; 5];
    let mut matrix = [f64::NAN; 25];
    differentiation_matrix_into(&mut nodes, &mut matrix).unwrap();
    let values = nodes.map(|x| 2.0 * x * x * x - x + 3.0);
    for (x, row) in nodes.into_iter().zip(matrix.chunks_exact(5)) {
        let derivative: f64 = row.iter().zip(values).map(|(d, v)| d * v).sum();
        assert!((derivative - (6.0 * x * x - 1.0)).abs() <= 6e-14);
    }
    #[cfg(feature = "spectral")]
    assert_eq!(
        sinum::spectral::chebyshev_differentiation_matrix(5).data(),
        matrix
    );
}

#[test]
fn validates_shape_and_reuses_storage_for_small_orders() {
    let mut nodes = [42.0; 3];
    let mut matrix = [42.0; 9];
    assert_eq!(
        differentiation_matrix_into(&mut nodes, &mut matrix[..8]),
        Err(MatrixShapeError)
    );
    assert_eq!(nodes, [42.0; 3]);
    assert_eq!(matrix, [42.0; 9]);
    differentiation_matrix_into(&mut nodes[..0], &mut matrix[..0]).unwrap();
    differentiation_matrix_into(&mut nodes[..1], &mut matrix[..1]).unwrap();
    assert_eq!((nodes[0], matrix[0]), (0.0, 0.0));
    differentiation_matrix_into(&mut nodes, &mut matrix).unwrap();
    assert_eq!(nodes, [1.0, 0.0, -1.0]);
    assert_eq!(matrix, [1.5, -2.0, 0.5, 0.5, -0.0, -0.5, -0.5, 2.0, -1.5]);
}
