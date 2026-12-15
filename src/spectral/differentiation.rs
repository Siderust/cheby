//! Chebyshev differentiation matrices.

#[cfg(not(feature = "std"))]
use qtty::Transcendental;

use super::collocation_points;
#[cfg(feature = "spectral")]
use super::Matrix;

/// The matrix length does not match the squared node count.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct MatrixShapeError;

impl core::fmt::Display for MatrixShapeError {
    fn fmt(&self, f: &mut core::fmt::Formatter<'_>) -> core::fmt::Result {
        f.write_str("matrix length must equal the squared node count")
    }
}

impl core::error::Error for MatrixShapeError {}

/// Fill a row-major first differentiation matrix on normalized `[-1, 1]`.
///
/// The length `N` of `nodes` determines the order. The routine writes the
/// Chebyshev–Lobatto nodes in descending order and requires exactly `N²`
/// matrix entries. For zero nodes it accepts an empty matrix. For one node
/// it writes the midpoint and a zero derivative. An invalid shape leaves
/// both slices untouched.
///
/// This uses O(N²) work, O(N) cosine calls and constant scratch in addition
/// to the two slices. At high order, closely spaced rounded nodes amplify
/// roundoff. Physical derivatives require the caller's coordinate scaling.
pub fn differentiation_matrix_into(
    nodes: &mut [f64],
    matrix: &mut [f64],
) -> Result<(), MatrixShapeError> {
    let n = nodes.len();
    if n.checked_mul(n) != Some(matrix.len()) {
        return Err(MatrixShapeError);
    }
    if n <= 1 {
        nodes.fill(0.0);
        matrix.fill(0.0);
        return Ok(());
    }

    match nodes {
        [first, last] => (*first, *last) = (1.0, -1.0),
        [first, middle, last] => (*first, *middle, *last) = (1.0, 0.0, -1.0),
        _ => {
            for (k, node) in nodes.iter_mut().enumerate() {
                *node = (core::f64::consts::PI * k as f64 / (n - 1) as f64).cos();
            }
        }
    }

    let factor = |i| if i == 0 || i == n - 1 { 2.0 } else { 1.0 };
    for (i, row) in matrix.chunks_exact_mut(n).enumerate() {
        let mut sum = 0.0;
        for (j, entry) in row.iter_mut().enumerate() {
            if i != j {
                let sign = if (i + j) % 2 == 0 { 1.0 } else { -1.0 };
                *entry = sign * factor(i) / factor(j) / (nodes[i] - nodes[j]);
                sum += *entry;
            }
        }
        row[i] = -sum;
    }
    Ok(())
}

/// Return the Chebyshev-Lobatto first differentiation matrix.
#[cfg(feature = "spectral")]
pub fn chebyshev_differentiation_matrix(n: usize) -> Matrix {
    let mut matrix = Matrix::zeros(n, n);
    let mut nodes = alloc::vec![0.0; n];
    differentiation_matrix_into(&mut nodes, &mut matrix.data).expect("square matrix");
    matrix
}

/// Fixed-size collocation helper for callers that need arrays.
#[inline]
pub fn fixed_collocation_points<const N: usize>() -> [f64; N] {
    collocation_points::<N>()
}
