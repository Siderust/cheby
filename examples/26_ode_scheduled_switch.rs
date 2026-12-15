// SPDX-License-Identifier: AGPL-3.0-only
// Copyright (C) 2026 Vallés Puig, Ramon

//! Reverse a constant flow at a scheduled time and stop at a lower tank limit.

use core::convert::Infallible;
use qtty::{Liter, Second};
use sinum::events::SearchOptions;
use sinum::ode::hybrid::{solve, Action, Direction, Event, Model, Options, Termination};
use sinum::ode::{AdaptiveMethod, AdaptiveOptions, ComponentTolerance, InitialStep, Point};

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let flow = |liters_per_second| Liter::new(liters_per_second) / Second::new(1.0);
    let mut reverse = |_, _: &Liter, _: &_| {
        Ok::<_, Infallible>(Action {
            mode: Some(flow(-0.5)),
            ..Action::default()
        })
    };
    let mut lower_limit = |_, volume: &Liter, _: &_| Ok(*volume - Liter::new(2.0));
    let mut stop = |_, _: &Liter, _: &_| {
        Ok(Action {
            terminate: true,
            ..Action::default()
        })
    };
    let outcome = solve(
        Point {
            x: Second::zero(),
            state: Liter::new(2.0),
        },
        Second::new(10.0),
        Options {
            method: AdaptiveMethod::Dop853,
            adaptive: AdaptiveOptions {
                initial_step: InitialStep::Given(Second::new(2.0)),
                min_step: Second::zero(),
                max_step: Second::new(2.0),
                max_steps: 100,
                max_rejections: 100,
            },
            search: SearchOptions::new(Second::new(0.25), Second::new(1e-8)),
            minimum_separation: None,
            max_events: 4,
        },
        Model {
            mode: flow(1.0),
            rhs: |active: &_, _, _: &Liter| Ok::<_, Infallible>(*active),
        },
        ComponentTolerance::new(Liter::new(1e-9), 0.0)?,
        &mut [
            Event::scheduled(Second::new(2.0), &mut reverse),
            Event::root(Direction::Falling, &mut lower_limit, &mut stop),
        ],
        |event| println!("Event {} at {}: {}", event.event, event.at, event.after),
    )?;
    assert_eq!(outcome.termination, Termination::Event(1));
    // Volume reaches 4 L at 2 s, then takes 4 s to drain 2 L. The
    // interpolation is linear on either side under the constant-flow model.
    assert!((outcome.end.x.value() - 6.0).abs() < 2e-8);
    Ok(())
}
