// SPDX-License-Identifier: AGPL-3.0-only
// Copyright (C) 2026 Vallés Puig, Ramon

use core::fmt;

use super::{Coordinate, Linear, OdeState, Point, StepSize};

/// A cubic Hermite query failure.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
#[non_exhaustive]
pub enum DenseError {
    /// The query is non-finite or lies outside the closed accepted interval.
    OutsideStep,
    /// Interpolation produced a non-finite state or increment.
    NonFiniteState,
}

impl fmt::Display for DenseError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(match self {
            Self::OutsideStep => "dense output coordinate is outside the accepted step",
            Self::NonFiniteState => "non-finite dense output state or increment",
        })
    }
}

impl core::error::Error for DenseError {}

/// Borrowed endpoints and derivatives of one accepted adaptive step.
///
/// The cubic Hermite polynomial uses the correct signed step and reproduces
/// both endpoint states. With exact endpoint data and smooth solutions its
/// interpolation error is O(h⁴); integration error adds to this. Adaptive
/// tolerances apply at the accepted step, independently of this polynomial.
pub struct HermiteStep<'a, X: Coordinate, S: OdeState<X::Step>> {
    pub(super) start: &'a Point<X, S>,
    pub(super) end: &'a Point<X, S>,
    pub(super) first: &'a S::Derivative,
    pub(super) last: &'a S::Derivative,
}

impl<'a, X: Coordinate, S: OdeState<X::Step>> HermiteStep<'a, X, S> {
    /// Starting point of the accepted step.
    pub fn start(&self) -> &'a Point<X, S> {
        self.start
    }

    /// Ending point of the accepted step.
    pub fn end(&self) -> &'a Point<X, S> {
        self.end
    }

    /// Starting derivative of the accepted step.
    pub fn start_derivative(&self) -> &'a S::Derivative {
        self.first
    }

    /// Ending derivative of the accepted step.
    pub fn end_derivative(&self) -> &'a S::Derivative {
        self.last
    }

    /// Query the closed interval, in either integration direction.
    ///
    /// Endpoints are borrowed verbatim. Interior states are reconstructed in
    /// the state's increment space, then returned by value.
    pub fn evaluate(&self, x: X) -> Result<DenseValue<'a, S>, DenseError> {
        if x == self.start.x {
            return Ok(DenseValue::Endpoint(&self.start.state));
        }
        if x == self.end.x {
            return Ok(DenseValue::Endpoint(&self.end.state));
        }
        let h = self.end.x.difference(self.start.x);
        let theta = x.difference(self.start.x).ratio(h);
        let within = if self.start.x < self.end.x {
            x > self.start.x && x < self.end.x
        } else {
            x < self.start.x && x > self.end.x
        };
        if !x.is_finite() || !within || !(0.0..=1.0).contains(&theta) {
            return Err(DenseError::OutsideStep);
        }

        // y0 + (3θ² - 2θ³)(y1 - y0) + θ(1-θ)² h f0 - θ²(1-θ) h f1.
        let complement = 1.0 - theta;
        let delta = self.end.state.difference(&self.start.state);
        let left = S::increment(self.first, h.scaled(theta * complement * complement));
        let right = S::increment(self.last, h.scaled(-theta * theta * complement));
        let increment = delta
            .scaled(theta * theta * (3.0 - 2.0 * theta))
            .plus(&left)
            .plus(&right);
        let state = self.start.state.shifted(&increment);
        if !increment.is_finite() || !state.is_finite() {
            return Err(DenseError::NonFiniteState);
        }
        Ok(DenseValue::Interior(state))
    }

    /// Copy the segment into caller-owned storage for later evaluation.
    pub fn to_owned(&self) -> HermiteSegment<X, S>
    where
        S: Clone,
        S::Derivative: Clone,
    {
        HermiteSegment {
            start: self.start.clone(),
            end: self.end.clone(),
            first: self.first.clone(),
            last: self.last.clone(),
        }
    }
}

/// A dense query result that borrows an exact endpoint or owns an interior interpolation.
#[derive(Debug, PartialEq)]
pub enum DenseValue<'a, S> {
    /// Original accepted endpoint state.
    Endpoint(&'a S),
    /// Reconstructed state within the step.
    Interior(S),
}

impl<S> AsRef<S> for DenseValue<'_, S> {
    fn as_ref(&self) -> &S {
        match self {
            Self::Endpoint(state) => state,
            Self::Interior(state) => state,
        }
    }
}

/// An owned cubic Hermite segment. Each segment needs only two points and
/// their derivatives and can be stored in caller-provided arrays or collections.
pub struct HermiteSegment<X: Coordinate, S: OdeState<X::Step>> {
    start: Point<X, S>,
    end: Point<X, S>,
    first: S::Derivative,
    last: S::Derivative,
}

impl<X: Coordinate, S: OdeState<X::Step>> HermiteSegment<X, S> {
    /// Borrow the segment for evaluation.
    pub fn as_step(&self) -> HermiteStep<'_, X, S> {
        HermiteStep {
            start: &self.start,
            end: &self.end,
            first: &self.first,
            last: &self.last,
        }
    }

    /// Evaluate this retained segment. See [`HermiteStep::evaluate`].
    pub fn evaluate(&self, x: X) -> Result<DenseValue<'_, S>, DenseError> {
        self.as_step().evaluate(x)
    }
}
