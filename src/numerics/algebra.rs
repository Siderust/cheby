// SPDX-License-Identifier: AGPL-3.0-only
// Copyright (C) 2026 Vallés Puig, Ramon

use core::ops::Sub;
use qtty::{Quantity, Real, Unit};

/// Operations on a linear space of derivatives or state increments.
///
/// Addition and scaling must retain the units and meaning of each component.
pub trait Linear: Sized {
    /// Add compatible values component by component.
    fn plus(&self, rhs: &Self) -> Self;
    /// Multiply each component by a dimensionless coefficient.
    fn scaled(&self, factor: f64) -> Self;
    /// Whether every component is finite.
    fn is_finite(&self) -> bool;
}

/// Finite, ordered, signed coordinate differences.
///
/// Finite values must be totally ordered. Operations should use the
/// representation's normal rounding and propagate non-finite arithmetic.
pub trait StepSize: Linear + Copy + PartialOrd + Sub<Output = Self> {
    /// The zero increment.
    fn zero() -> Self;
    /// Divide like quantities to obtain a dimensionless ratio.
    fn ratio(self, denominator: Self) -> f64;
}

macro_rules! float {
    ($t:ty) => {
        impl Linear for $t {
            fn plus(&self, rhs: &Self) -> Self {
                self + rhs
            }
            fn scaled(&self, factor: f64) -> Self {
                self * <Self as Real>::from_f64(factor)
            }
            fn is_finite(&self) -> bool {
                <$t>::is_finite(*self)
            }
        }

        impl StepSize for $t {
            fn zero() -> Self {
                0.0
            }
            fn ratio(self, denominator: Self) -> f64 {
                <Self as Real>::to_f64(self) / <Self as Real>::to_f64(denominator)
            }
        }
    };
}

float!(f32);
float!(f64);

impl<U: Unit, R: Real> Linear for Quantity<U, R> {
    fn plus(&self, rhs: &Self) -> Self {
        *self + *rhs
    }

    fn scaled(&self, factor: f64) -> Self {
        *self * R::from_f64(factor)
    }

    fn is_finite(&self) -> bool {
        Quantity::is_finite(*self)
    }
}

impl<U: Unit, R: Real> StepSize for Quantity<U, R> {
    fn zero() -> Self {
        Quantity::zero()
    }

    fn ratio(self, denominator: Self) -> f64 {
        // Both operands have the same unit by construction. Widen f32 before
        // dividing so a normalized error can use the full f64 exponent range.
        self.value().to_f64() / denominator.value().to_f64()
    }
}

impl<T: Linear, const N: usize> Linear for [T; N] {
    fn plus(&self, rhs: &Self) -> Self {
        core::array::from_fn(|i| self[i].plus(&rhs[i]))
    }

    fn scaled(&self, factor: f64) -> Self {
        core::array::from_fn(|i| self[i].scaled(factor))
    }

    fn is_finite(&self) -> bool {
        self.iter().all(Linear::is_finite)
    }
}
