// SPDX-License-Identifier: AGPL-3.0-only
// Copyright (C) 2026 Vallés Puig, Ramon

//! Shared increment algebra and dimensionless error scaling.

mod algebra;
mod norm;

pub use algebra::{Linear, StepSize};
pub use norm::{rms, ComponentTolerance, ErrorNorm, InvalidTolerance};
