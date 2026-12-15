// SPDX-License-Identifier: AGPL-3.0-only
// Copyright (C) 2026 Vallés Puig, Ramon

//! Recover the analytic fixed point of a scalar contraction.

use core::convert::Infallible;
use sinum::nonlinear::{fixed_point, ComponentTolerance, Options};

fn main() -> Result<(), Box<dyn std::error::Error>> {
    // x = 1 + x/2 has solution 2 and contraction factor 1/2.
    let atol = 1e-10;
    let options = Options::new(50, ComponentTolerance::new(atol, 0.0)?);
    let result = fixed_point(|x| Ok::<_, Infallible>(1.0 + 0.5 * x), 0.0, &options)?;
    assert!((result.state - 2.0_f64).abs() <= 2.0 * atol);
    println!(
        "fixed point = {:.10}, {:?}",
        result.state, result.diagnostics
    );
    Ok(())
}
