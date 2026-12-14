// SPDX-License-Identifier: AGPL-3.0-only
// Copyright (C) 2026 Vallés Puig, Ramon

use core::fmt;

/// Numbers of completed steps and attempted model evaluations.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct Diagnostics {
    /// Steps accepted by the integrator.
    pub accepted: u64,
    /// Trials rejected by the error controller.
    pub rejected: u64,
    /// Calls to the derivative function, including failed calls and probes.
    pub evaluations: u64,
}

/// Numerical failure category, or the original derivative callback error.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
#[non_exhaustive]
pub enum Error<E> {
    /// A coordinate or the interval width is non-finite.
    InvalidInterval,
    /// Step sizes, bounds or limits are invalid.
    InvalidOptions,
    /// The norm configuration is invalid.
    InvalidTolerance,
    /// A trial state or increment contains a non-finite component.
    NonFiniteState,
    /// The derivative function returned a non-finite component.
    NonFiniteDerivative,
    /// A norm returned a negative or non-finite value.
    InvalidErrorEstimate,
    /// The coordinate representation cannot advance by the requested step.
    NoProgress,
    /// The trial failed at the applicable minimum step size.
    AccuracyUnachievable,
    /// The total rejected-step budget is exhausted.
    RejectionLimit,
    /// The accepted-step budget is exhausted.
    StepLimit,
    /// Integration was already stopped by a failure.
    Stopped,
    /// The derivative function failed.
    Derivative(E),
}

/// Integration failure with diagnostics accumulated up to the failure.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Failure<E> {
    /// Reason integration stopped.
    pub error: Error<E>,
    /// Work completed or attempted before the failure.
    pub diagnostics: Diagnostics,
}

impl<E: fmt::Display> fmt::Display for Failure<E> {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        let detail = match &self.error {
            Error::InvalidInterval => "invalid interval",
            Error::InvalidOptions => "invalid step options",
            Error::InvalidTolerance => "invalid error tolerance",
            Error::NonFiniteState => "non-finite state or increment",
            Error::NonFiniteDerivative => "non-finite derivative",
            Error::InvalidErrorEstimate => "negative or non-finite normalized error",
            Error::NoProgress => "step cannot advance the coordinate",
            Error::AccuracyUnachievable => "accuracy unachievable at the minimum step",
            Error::RejectionLimit => "rejected step limit reached",
            Error::StepLimit => "accepted step limit reached",
            Error::Stopped => "integration stopped after a failure",
            Error::Derivative(source) => {
                return write!(f, "ODE derivative evaluation failed: {source}")
            }
        };
        write!(f, "ODE integration failed: {detail}")
    }
}

impl<E: core::error::Error + 'static> core::error::Error for Failure<E> {
    fn source(&self) -> Option<&(dyn core::error::Error + 'static)> {
        match &self.error {
            Error::Derivative(source) => Some(source),
            _ => None,
        }
    }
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
