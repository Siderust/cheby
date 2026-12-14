// SPDX-License-Identifier: AGPL-3.0-only
// Copyright (C) 2026 Vallés Puig, Ramon

//! Integrate elapsed time and deposited mass along a path parameterized by distance.
use core::convert::Infallible;
use core::ops::Div;
use qtty::{Kilogram, Meter, Second};
use sinum::ode::{
    rms, Adaptive, AdaptiveMethod, AdaptiveOptions, ComponentTolerance, InitialStep, Linear,
    OdeState, Point,
};

struct Totals {
    duration: Second,
    mass: Kilogram,
}

struct Rates {
    duration: <Second as Div<Meter>>::Output,
    mass: <Kilogram as Div<Meter>>::Output,
}

macro_rules! componentwise_linear {
    ($state:ty) => {
        impl Linear for $state {
            fn plus(&self, rhs: &Self) -> Self {
                Self {
                    duration: self.duration + rhs.duration,
                    mass: self.mass + rhs.mass,
                }
            }

            fn scaled(&self, factor: f64) -> Self {
                Self {
                    duration: self.duration * factor,
                    mass: self.mass * factor,
                }
            }

            fn is_finite(&self) -> bool {
                self.duration.is_finite() && self.mass.is_finite()
            }
        }
    };
}

componentwise_linear!(Totals);
componentwise_linear!(Rates);

impl OdeState<Meter> for Totals {
    type Derivative = Rates;
    type Increment = Self;

    fn increment(rate: &Rates, dx: Meter) -> Self {
        Self {
            duration: rate.duration * dx,
            mass: rate.mass * dx,
        }
    }

    fn shifted(&self, by: &Self) -> Self {
        self.plus(by)
    }

    fn difference(&self, other: &Self) -> Self {
        Self {
            duration: self.duration - other.duration,
            mass: self.mass - other.mass,
        }
    }

    fn is_finite(&self) -> bool {
        Linear::is_finite(self)
    }
}

fn main() -> Result<(), Box<dyn std::error::Error>> {
    // Assume constant speed (2 m/s) and deposition (0.03 kg/m) on [0, 20 m].
    // The expected integrated totals are 10 s and 0.6 kg.
    let rhs = |_: Meter, _: &Totals| {
        Ok::<_, Infallible>(Rates {
            duration: Second::new(0.5) / Meter::new(1.0),
            mass: Kilogram::new(0.03) / Meter::new(1.0),
        })
    };
    let time_tol = ComponentTolerance::new(Second::new(1e-9), 1e-8)?;
    let mass_tol = ComponentTolerance::new(Kilogram::new(1e-10), 1e-8)?;
    let norm = |old: &Totals, new: &Totals, error: &Totals| {
        rms([
            time_tol.normalized(old.duration, new.duration, error.duration),
            mass_tol.normalized(old.mass, new.mass, error.mass),
        ])
    };
    let run = Adaptive::new(
        AdaptiveMethod::Dopri5,
        rhs,
        norm,
        Point {
            x: Meter::zero(),
            state: Totals {
                duration: Second::zero(),
                mass: Kilogram::zero(),
            },
        },
        Meter::new(20.0),
        AdaptiveOptions {
            initial_step: InitialStep::Given(Meter::new(3.0)),
            min_step: Meter::zero(),
            max_step: Meter::new(6.0),
            max_steps: 30,
            max_rejections: 10,
        },
    )?
    .solve()?;
    assert!((run.end.state.duration.value() - 10.0).abs() < 1e-12);
    assert!((run.end.state.mass.value() - 0.6).abs() < 1e-12);
    println!(
        "At {}: {} elapsed, {} deposited",
        run.end.x, run.end.state.duration, run.end.state.mass
    );
    Ok(())
}
