// SPDX-License-Identifier: AGPL-3.0-only
// Copyright (C) 2026 Vallés Puig, Ramon

//! Use separate residual and step tolerances on a coupled nonlinear system.

use core::convert::Infallible;
use sinum::nonlinear::{fixed_point, ComponentTolerance, MaxComponentwise, Options};

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let residual = MaxComponentwise([
        ComponentTolerance::new(1e-10, 0.0)?,
        ComponentTolerance::new(1e-11, 0.0)?,
    ]);
    let step = MaxComponentwise([ComponentTolerance::new(1e-9, 0.0)?; 2]);
    // The map is a contraction in the max norm on [0, 1]².
    let result = fixed_point(
        |&[x, y]| Ok::<_, Infallible>([(1.0 + y * y) / 4.0, x / 2.0]),
        [0.0, 0.0],
        &Options::new(50, residual).with_step(step),
    )?;
    // Eliminating y gives x² - 16x + 4 = 0. Select the root in [0, 1].
    let x = 4.0 / (8.0 + 60.0_f64.sqrt());
    assert!((result.state[0] - x).abs() <= 2e-10);
    assert!((result.state[1] - x / 2.0).abs() <= 2e-10);
    println!("state = {:?}, {:?}", result.state, result.diagnostics);
    Ok(())
}
