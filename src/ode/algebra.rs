// SPDX-License-Identifier: AGPL-3.0-only
// Copyright (C) 2026 Vallés Puig, Ramon

use core::ops::{Div, Mul};
use qtty::{Quantity, Real, Unit};

use crate::numerics::{Linear, StepSize};

/// Independent-variable point in an ordered affine line.
///
/// Implementations must preserve order and use consistent units for
/// translation and subtraction. Linear scalar types implement this trait
/// directly through [`StepSize`]. Affine points can supply their own
/// translation and difference operations.
pub trait Coordinate: Copy + PartialOrd {
    /// Signed difference type, in units of the independent variable.
    type Step: StepSize;
    /// Translate a point by a signed increment.
    fn shifted(self, step: Self::Step) -> Self;
    /// Return the signed increment from `earlier` to `self`.
    fn difference(self, earlier: Self) -> Self::Step;
    /// Whether this point is finite.
    fn is_finite(self) -> bool;
}

impl<H: StepSize> Coordinate for H {
    type Step = H;

    fn shifted(self, step: H) -> Self {
        self.plus(&step)
    }

    fn difference(self, earlier: Self) -> H {
        self - earlier
    }

    fn is_finite(self) -> bool {
        Linear::is_finite(&self)
    }
}

/// State operations for an ODE with independent-variable increment `H`.
///
/// A state may be affine. The derivative times `H` must produce a state
/// increment, and adding or subtracting states and increments must obey
/// the usual affine-space identities. Structured implementations should
/// express these operations with their component types.
pub trait OdeState<H> {
    /// Coordinate derivative, with units of state increment per `H`.
    type Derivative: Linear;
    /// Compatible state difference.
    type Increment: Linear;

    /// Convert a derivative to a state increment by multiplying by `step`.
    fn increment(derivative: &Self::Derivative, step: H) -> Self::Increment;
    /// Translate the state by a compatible increment.
    fn shifted(&self, increment: &Self::Increment) -> Self;
    /// Return the increment from `other` to `self`.
    fn difference(&self, other: &Self) -> Self::Increment;
    /// Whether every state component is finite.
    fn is_finite(&self) -> bool;
}

macro_rules! float {
    ($t:ty) => {
        impl OdeState<$t> for $t {
            type Derivative = Self;
            type Increment = Self;

            fn increment(derivative: &Self, step: Self) -> Self {
                derivative * step
            }
            fn shifted(&self, increment: &Self) -> Self {
                self + increment
            }
            fn difference(&self, other: &Self) -> Self {
                self - other
            }
            fn is_finite(&self) -> bool {
                <$t>::is_finite(*self)
            }
        }
    };
}

float!(f32);
float!(f64);

impl<U: Unit, R: Real, H> OdeState<H> for Quantity<U, R>
where
    Self: Div<H>,
    <Self as Div<H>>::Output: Linear + Copy + Mul<H, Output = Self>,
{
    type Derivative = <Self as Div<H>>::Output;
    type Increment = Self;

    fn increment(derivative: &Self::Derivative, step: H) -> Self {
        *derivative * step
    }

    fn shifted(&self, increment: &Self) -> Self {
        *self + *increment
    }

    fn difference(&self, other: &Self) -> Self {
        *self - *other
    }

    fn is_finite(&self) -> bool {
        Quantity::is_finite(*self)
    }
}

impl<H: Copy, T: OdeState<H>, const N: usize> OdeState<H> for [T; N] {
    type Derivative = [T::Derivative; N];
    type Increment = [T::Increment; N];

    fn increment(derivative: &Self::Derivative, step: H) -> Self::Increment {
        core::array::from_fn(|i| T::increment(&derivative[i], step))
    }

    fn shifted(&self, increment: &Self::Increment) -> Self {
        core::array::from_fn(|i| self[i].shifted(&increment[i]))
    }

    fn difference(&self, other: &Self) -> Self::Increment {
        core::array::from_fn(|i| self[i].difference(&other[i]))
    }

    fn is_finite(&self) -> bool {
        self.iter().all(OdeState::is_finite)
    }
}
