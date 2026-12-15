// SPDX-License-Identifier: AGPL-3.0-only
// Copyright (C) 2026 Vallés Puig, Ramon

//! Locate ground impacts and reset velocity in a constant-gravity model.

use core::convert::Infallible;
use sinum::events::SearchOptions;
use sinum::ode::hybrid::{solve, Action, Direction, Event, Model, Options};
use sinum::ode::{AdaptiveMethod, AdaptiveOptions, ComponentTolerance, InitialStep, Point};

fn main() -> Result<(), Box<dyn std::error::Error>> {
    // SI values for height, velocity and elapsed time. Drag is neglected.
    let g = 9.81;
    let restitution = 0.8;
    let mut ground = |_, y: &[f64; 2], _: &()| Ok::<_, Infallible>(y[0]);
    let mut bounce = |_, y: &[f64; 2], _: &()| {
        Ok(Action {
            state: Some([0.0, -restitution * y[1]]),
            ..Action::default()
        })
    };
    let tolerance = ComponentTolerance::new(1e-10, 0.0)?;
    let mut impacts = Vec::new();
    let outcome = solve(
        Point {
            x: 0.0,
            state: [1.0, 0.0],
        },
        2.0,
        Options {
            method: AdaptiveMethod::Dopri5,
            adaptive: AdaptiveOptions {
                initial_step: InitialStep::Given(0.5),
                min_step: 0.0,
                max_step: 0.5,
                max_steps: 100,
                max_rejections: 100,
            },
            // Resolve the rebounds in this interval. A converging series
            // of arbitrarily short bounces would need a separate model policy.
            search: SearchOptions::new(0.025, 1e-10),
            minimum_separation: None,
            max_events: 12,
        },
        Model {
            mode: (),
            rhs: |_: &(), _, y: &[f64; 2]| Ok::<_, Infallible>([y[1], -g]),
        },
        [tolerance; 2],
        &mut [Event::root(Direction::Falling, &mut ground, &mut bounce)],
        |event| {
            impacts.push(event.at);
            println!(
                "{:.6} s: velocity {:.6} → {:.6} m/s",
                event.at, event.before[1], event.after[1]
            );
        },
    )?;
    assert_eq!(outcome.events, 3);
    let first = (2.0_f64 / g).sqrt();
    let second = first + 2.0 * restitution * first;
    let third = second + 2.0 * restitution * restitution * first;
    for (observed, expected) in impacts.into_iter().zip([first, second, third]) {
        // Quadratic free flight is reproduced by cubic Hermite output in
        // exact arithmetic. Allow for several propagated bracket errors.
        assert!((observed - expected).abs() < 2e-9);
    }
    Ok(())
}
