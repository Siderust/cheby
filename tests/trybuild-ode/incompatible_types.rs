use qtty::{Meter, Second};
use sinum::ode::{rk4_step, ComponentTolerance, Point};

fn main() {
    let start = Point {
        x: Second::new(0.0),
        state: Meter::new(0.0),
    };
    let velocity = Meter::new(3.0) / Second::new(1.0);
    let _ = rk4_step(|_, _| Ok::<_, ()>(velocity), &start, Meter::new(0.1));
    let _ = rk4_step(|_, _| Ok::<_, ()>(Second::new(1.0)), &start, Second::new(0.1));
    let tolerance = ComponentTolerance::new(Second::new(0.01), 1e-8).unwrap();
    let _ = tolerance.normalized(start.state, start.state, Meter::new(0.002));
}
