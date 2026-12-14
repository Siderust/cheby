// SPDX-License-Identifier: AGPL-3.0-only
// Copyright (C) 2026 Vallés Puig, Ramon

//! Integrate a non-autonomous polynomial on [0, 1] with fixed steps.
use core::convert::Infallible;
use sinum::ode::{rk4_integrate, Point};

fn main() -> Result<(), Box<dyn std::error::Error>> {
    // y'=3x², y(0)=0, exact solution y=x³. The last step has width 0.1.
    let result = rk4_integrate(
        |x, _: &f64| Ok::<_, Infallible>(3.0 * x * x),
        Point { x: 0.0, state: 0.0 },
        1.0,
        0.3,
        10,
    )?;
    assert_eq!(result.end.x, 1.0);
    assert!((result.end.state - 1.0).abs() < 1e-14);
    println!(
        "y(1) = {:.15}; {} steps",
        result.end.state, result.diagnostics.accepted
    );
    Ok(())
}
