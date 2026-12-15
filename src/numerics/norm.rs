// SPDX-License-Identifier: AGPL-3.0-only
// Copyright (C) 2026 Vallés Puig, Ramon

use super::StepSize;
use core::fmt;
use qtty::Real;

/// Dimensionless magnitude of an error increment relative to the old and new states.
///
/// Implementations must return a finite nonnegative number, with values at
/// most one satisfying the requested local tolerance. A non-finite value
/// signals invalid scaling. The calling algorithm determines the supplied
/// states and increment and how the normalized error is used.
pub trait ErrorNorm<S, I> {
    /// Validate custom tolerance configuration before any model evaluations.
    fn is_valid(&self) -> bool {
        true
    }

    /// Normalize an error already expressed in the units of a state increment.
    fn norm(&self, old: &S, new: &S, error: &I) -> f64;
}

impl<S, I, F: Fn(&S, &S, &I) -> f64> ErrorNorm<S, I> for F {
    fn norm(&self, old: &S, new: &S, error: &I) -> f64 {
        self(old, new, error)
    }
}

/// One component's positive absolute and nonnegative relative tolerances.
///
/// The absolute tolerance, state values and error must use the same type.
/// The relative tolerance is dimensionless.
#[derive(Clone, Copy, Debug)]
pub struct ComponentTolerance<V> {
    absolute: V,
    relative: f64,
}

impl<V: StepSize> ComponentTolerance<V> {
    /// Construct tolerances, rejecting non-finite or invalid values.
    pub fn new(absolute: V, relative: f64) -> Result<Self, InvalidTolerance> {
        if !absolute.is_finite() || absolute <= V::zero() || !relative.is_finite() || relative < 0.0
        {
            return Err(InvalidTolerance);
        }
        Ok(Self { absolute, relative })
    }

    /// Divide an error by `atol + rtol * max(abs(old), abs(new))`.
    ///
    /// The calculation uses ratios to the absolute tolerance to avoid
    /// overflow when forming the scale. If those ratios overflow, the
    /// calculation uses the state magnitude as the reference instead.
    /// Returns a non-finite value when the normalization cannot be evaluated.
    pub fn normalized(&self, old: V, new: V, error: V) -> f64 {
        if !old.is_finite() || !new.is_finite() || !error.is_finite() {
            return f64::NAN;
        }
        let abs = |v: V| if v < V::zero() { v.scaled(-1.0) } else { v };
        let old = abs(old);
        let new = abs(new);
        let magnitude = if old > new { old } else { new };
        if self.relative == 0.0 {
            return error.ratio(self.absolute).abs();
        }
        let magnitude_ratio = magnitude.ratio(self.absolute);
        let scale = 1.0 + self.relative * magnitude_ratio;
        let error_ratio = error.ratio(self.absolute).abs();
        if scale.is_finite() && error_ratio.is_finite() {
            error_ratio / scale
        } else {
            error.ratio(magnitude).abs() / (self.absolute.ratio(magnitude) + self.relative)
        }
    }
}

impl<V: StepSize> ErrorNorm<V, V> for ComponentTolerance<V> {
    fn norm(&self, old: &V, new: &V, error: &V) -> f64 {
        self.normalized(*old, *new, *error)
    }
}

impl<V: StepSize, const N: usize> ErrorNorm<[V; N], [V; N]> for [ComponentTolerance<V>; N] {
    fn is_valid(&self) -> bool {
        N != 0
    }

    fn norm(&self, old: &[V; N], new: &[V; N], error: &[V; N]) -> f64 {
        rms((0..N).map(|i| self[i].normalized(old[i], new[i], error[i])))
    }
}

/// Root mean square of dimensionless component errors.
///
/// Uses a scaled sum to avoid squaring extreme values. Returns NaN for an
/// empty sequence or non-finite input.
pub fn rms(errors: impl IntoIterator<Item = f64>) -> f64 {
    let mut scale = 0.0;
    let mut sum = 0.0;
    let mut count = 0.0;
    for error in errors {
        if !error.is_finite() {
            return f64::NAN;
        }
        count += 1.0;
        let magnitude = error.abs();
        if magnitude > scale {
            let ratio = scale / magnitude;
            sum = 1.0 + sum * ratio * ratio;
            scale = magnitude;
        } else if magnitude > 0.0 {
            let ratio = magnitude / scale;
            sum += ratio * ratio;
        }
    }
    scale * Real::sqrt(sum / count)
}

/// Invalid component tolerance.
///
/// Absolute tolerances must be finite and strictly positive. Relative
/// tolerances may be zero and must be finite and nonnegative.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct InvalidTolerance;

impl fmt::Display for InvalidTolerance {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str("expected finite absolute tolerance > 0 and relative tolerance >= 0")
    }
}

impl core::error::Error for InvalidTolerance {}
