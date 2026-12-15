// SPDX-License-Identifier: AGPL-3.0-only
// Copyright (C) 2026 Vallés Puig, Ramon

//! Inspect an exhausted iteration without treating its last state as a solution.

use core::convert::Infallible;
use sinum::nonlinear::{fixed_point, ComponentTolerance, Error, Options};

fn main() -> Result<(), Box<dyn std::error::Error>> {
    // G(x) = 1 - x has a fixed point at 0.5 but starting at 0 cycles between 0 and 1.
    let options = Options::new(5, ComponentTolerance::new(1e-8, 0.0)?);
    match fixed_point(|x| Ok::<_, Infallible>(1.0 - x), 0.0, &options) {
        Err(failure) if failure.error == Error::IterationLimit => {
            assert_eq!(failure.last.state, 1.0);
            assert_eq!(failure.last.diagnostics.iterations, 5);
            println!("cycle exhausted the budget: {:?}", failure.last.diagnostics);
        }
        Err(failure) => return Err(failure.into()),
        Ok(solution) => panic!("unexpected convergence: {solution:?}"),
    }
    Ok(())
}
