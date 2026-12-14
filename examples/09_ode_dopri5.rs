// SPDX-License-Identifier: AGPL-3.0-only
// Copyright (C) 2026 Vallés Puig, Ramon

//! Solve exponential decay with an oversized initial trial and adaptive control.
use core::convert::Infallible;
use sinum::ode::{
    Adaptive, AdaptiveMethod, AdaptiveOptions, ComponentTolerance, InitialStep, Point,
};

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let decay_rate = 0.5;
    let rhs = |_: f64, y: &f64| Ok::<_, Infallible>(-decay_rate * y);
    let options = AdaptiveOptions {
        initial_step: InitialStep::Given(4.0),
        min_step: 0.0,
        max_step: 4.0,
        max_steps: 1000,
        max_rejections: 100,
    };
    let run = Adaptive::new(
        AdaptiveMethod::Dopri5,
        rhs,
        ComponentTolerance::new(1e-11, 1e-9)?,
        Point { x: 0.0, state: 1.0 },
        4.0,
        options,
    )?
    .solve()?;
    assert!((run.end.state - (-2.0_f64).exp()).abs() < 1e-9);
    assert!(run.diagnostics.rejected > 0);
    println!("y(4) = {:.12}; {:?}", run.end.state, run.diagnostics);
    Ok(())
}
