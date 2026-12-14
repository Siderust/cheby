// SPDX-License-Identifier: AGPL-3.0-only
// Copyright (C) 2026 Vallés Puig, Ramon

//! Integrate a harmonic oscillator and evaluate an interior state for each step.
use core::convert::Infallible;
use sinum::ode::{
    Adaptive, AdaptiveMethod, AdaptiveOptions, ComponentTolerance, InitialStep, Point,
};

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let options = AdaptiveOptions {
        initial_step: InitialStep::Estimate,
        min_step: 0.0,
        max_step: 0.05,
        max_steps: 1000,
        max_rejections: 100,
    };
    let mut solver = Adaptive::new(
        AdaptiveMethod::Dop853,
        |_, y: &[f64; 2]| Ok::<_, Infallible>([y[1], -y[0]]),
        [ComponentTolerance::new(1e-13, 1e-12)?; 2],
        Point {
            x: 0.0,
            state: [1.0, 0.0],
        },
        1.0,
        options,
    )?;
    let mut midpoint_error = 0.0_f64;
    while let Some(step) = solver.advance()? {
        let middle = f64::midpoint(step.start().x, step.end().x);
        let sample = step.evaluate(middle)?;
        midpoint_error = midpoint_error.max((sample.as_ref()[0] - middle.cos()).abs());
    }
    let final_error = (solver.current().state[0] - 1.0_f64.cos()).abs();
    // Endpoint and cubic interpolation errors have different orders.
    assert!(final_error < 1e-12);
    assert!(midpoint_error < 2e-8);
    println!("Endpoint error {final_error:.2e}. Maximum midpoint error {midpoint_error:.2e}.");
    Ok(())
}
