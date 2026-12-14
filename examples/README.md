# sinum examples

All examples are runnable with `cargo run --example <name> [--features ...]`.
Examples whose subsystem requires a Cargo feature have a `required-features`
entry in `Cargo.toml`; the table at the bottom maps each example to the
features it needs.

## Core evaluation and fitting

### `basic_series`
Build a `ChebySeries` by hand and evaluate it.

### `basic_interpolation`
End-to-end interpolation on `[-1, 1]`: nodes, sample, fit, evaluate, error.

### `fit_sin`
Fixed-size fit of `sin` over a typed time domain.

### `typed_quantities`
Fit and evaluate while preserving `qtty::Quantity` units.

## Scalar event windows

### `event_windows`
Collect best-effort sine lobes with independent discovery and refinement controls.
Run with `cargo run --example event_windows --features alloc`.

### `typed_event_windows`
Stream the interval when displacement lies in a prescribed band. The
closed-form crossings give minimum widths in seconds, and the signal is in
meters. Use the completion record to interpret the collected window under
those assumptions. Run with `cargo run --no-default-features --example typed_event_windows`.

### `event_detection_limits`
Use a quadratic with two known crossings to compare a coarse scan that
misses the active interval with a conditional scan that resolves it.
The example also handles a rejected sampling gap.
Run with `cargo run --no-default-features --example event_detection_limits`.

## ODE integration (`ode`)

Run any example below with `cargo run --no-default-features --features ode --example <name>`.

### `ode_rk4`

Integrate a non-autonomous polynomial on a fixed grid with a clipped last step.

### `ode_dopri5`

Resolve exponential decay with a rejected initial trial and inspect the work
counts at the requested endpoint.

### `ode_dop853_dense`

Integrate a harmonic oscillator and check endpoint and midpoint accuracy
against cosine using the adaptive method's cubic Hermite output.

### `ode_typed_distance`

Integrate time and deposited mass over distance. Typed derivative and
component tolerances preserve independent units throughout the integration.

## Derivatives and integrals (`calculus`)

### `derivative_velocity`
Differentiate a position series to recover a typed velocity.

### `integral_position`
Integrate a velocity series to recover a typed position.

## Adaptive and minimax fitting (`adaptive`, `minimax`)

### `adaptive_fit`
Refine a fit until a target tolerance is met (`adaptive` feature).

### `minimax_exp`
Minimise the L∞ error for `exp` using Remez exchange (`minimax` feature).

## Piecewise tables (`piecewise`)

### `segment_table`
Uniform piecewise table over a typed domain with metadata.

### `piecewise_trajectory`
A typed multi-segment trajectory with per-segment evaluation.

### `ephemeris_like_table`
Builds a piecewise table reminiscent of an ephemeris layout.

## Quadrature (`quadrature`)

### `clenshaw_curtis_integral`
Clenshaw-Curtis quadrature of `sin` on `[0, π]`.

### `gauss_chebyshev`
Gauss-Chebyshev recovers `π` and `π·J₀(1)`.

## Spectral differentiation (`spectral`)

### `spectral_differentiation`
Build the Chebyshev differentiation matrix and verify it against
`d/dx sin(x) = cos(x)` at the Lobatto nodes.

## Binary I/O (`binary`)

### `binary_roundtrip`
Encode an `f64` series, decode it, and demonstrate that a flipped byte is
rejected by the checksum.

## Application-flavoured demos

These illustrate downstream usage and rely on default features only:

### `angular_rate`
Differentiate an angle series to recover an angular rate.

### `star_alt_az_approximation`
Toy approximation of an alt/az curve using a piecewise table.

## Feature-to-example map

| Feature       | Examples |
|---------------|----------|
| Core | `basic_series`, `typed_event_windows`, `event_detection_limits` |
| `approx` (default) | `basic_interpolation`, `fit_sin`, `star_alt_az_approximation` |
| `calculus` (default) | `angular_rate`, `integral_position` |
| `approx`, `calculus` (default) | `derivative_velocity` |
| `piecewise` (default) | `segment_table`, `piecewise_trajectory`, `ephemeris_like_table`, `typed_quantities` |
| `alloc`        | `event_windows` |
| `adaptive`     | `adaptive_fit` |
| `minimax`      | `minimax_exp` |
| `ode` | `ode_rk4`, `ode_dopri5`, `ode_dop853_dense`, `ode_typed_distance` |
| `quadrature`   | `clenshaw_curtis_integral`, `gauss_chebyshev` |
| `spectral`     | `spectral_differentiation` |
| `binary`       | `binary_roundtrip` |
