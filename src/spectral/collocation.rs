//! Collocation points.

use crate::approximation::chebyshev::NodeKind;

/// Chebyshev-Lobatto collocation points.
#[inline]
pub fn collocation_points<const N: usize>() -> [f64; N] {
    crate::approximation::chebyshev::nodes::nodes(NodeKind::GaussLobatto)
}
