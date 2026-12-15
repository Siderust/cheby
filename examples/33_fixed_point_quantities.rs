// SPDX-License-Identifier: AGPL-3.0-only
// Copyright (C) 2026 Vallés Puig, Ramon

//! Normalize each component of a typed state in its own physical units.

use core::convert::Infallible;
use qtty::{Meter, Second};
use sinum::nonlinear::{fixed_point, max_error, ComponentTolerance, FixedPointState, Options};

#[derive(Debug)]
struct Reading {
    length: Meter,
    elapsed: Second,
}

impl FixedPointState for Reading {
    type Increment = (Meter, Second);

    fn is_finite(&self) -> bool {
        self.length.is_finite() && self.elapsed.is_finite()
    }

    fn difference(&self, other: &Self) -> Option<Self::Increment> {
        Some((
            self.length.difference(&other.length)?,
            self.elapsed.difference(&other.elapsed)?,
        ))
    }
}

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let distance = ComponentTolerance::new(Meter::new(1e-6), 1e-10)?;
    let duration = ComponentTolerance::new(Second::new(1e-15), 0.0)?;
    let norm = |old: &Reading, new: &Reading, &(dl, dt): &(Meter, Second)| {
        max_error([
            distance.normalized(old.length, new.length, dl),
            duration.normalized(old.elapsed, new.elapsed, dt),
        ])
    };

    // Each update halves the gap to a known pair of measurements.
    let target = Reading {
        length: Meter::new(1e9),
        elapsed: Second::new(1e-9),
    };
    let result = fixed_point(
        |x| {
            Ok::<_, Infallible>(Reading {
                length: (x.length + target.length) * 0.5,
                elapsed: (x.elapsed + target.elapsed) * 0.5,
            })
        },
        Reading {
            length: Meter::zero(),
            elapsed: Second::zero(),
        },
        &Options::new(100, norm),
    )?;

    // The distance to the solution is twice the residual for each component.
    assert!((result.state.length - target.length).abs() <= Meter::new(0.200002));
    assert!((result.state.elapsed - target.elapsed).abs() <= Second::new(2e-15));
    println!("reading = {:?}, {:?}", result.state, result.diagnostics);
    Ok(())
}
