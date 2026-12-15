# sinum examples

Use the full numbered name when running an example, such as
`cargo run --example 01_basic_series`.
Examples whose subsystem requires a Cargo feature have a `required-features`
entry in `Cargo.toml`; the table at the bottom maps each example to the
features it needs.

## Core evaluation and fitting

### `01_basic_series`
Build a `ChebySeries` by hand and evaluate it.

### `02_basic_interpolation`
End-to-end interpolation on `[-1, 1]`: nodes, sample, fit, evaluate, error.

### `03_fit_sin`
Fixed-size fit of `sin` over a typed time domain.

### `04_typed_quantities`
Fit and evaluate while preserving `qtty::Quantity` units.

## Scalar event windows

### `05_event_windows`
Collect best-effort sine lobes with independent discovery and refinement controls.
Run with `cargo run --example 05_event_windows --features alloc`.

### `06_typed_event_windows`
Stream the interval when displacement lies in a prescribed band. The
closed-form crossings give minimum widths in seconds, and the signal is in
meters. Use the completion record to interpret the collected window under
those assumptions. Run with `cargo run --no-default-features --example 06_typed_event_windows`.

### `07_event_detection_limits`
Use a quadratic with two known crossings to compare a coarse scan that
misses the active interval with a conditional scan that resolves it.
The example also handles a rejected sampling gap.
Run with `cargo run --no-default-features --example 07_event_detection_limits`.

## ODE integration (`ode`)

Run any example below with `cargo run --no-default-features --features ode --example <name>`.

### `08_ode_rk4`

Integrate a non-autonomous polynomial on a fixed grid with a clipped last step.

### `09_ode_dopri5`

Resolve exponential decay with a rejected initial trial and inspect the work
counts at the requested endpoint.

### `10_ode_dop853_dense`

Integrate a harmonic oscillator and check endpoint and midpoint accuracy
against cosine using the adaptive method's cubic Hermite output.

### `11_ode_typed_distance`

Integrate time and deposited mass over distance. Typed derivative and
component tolerances preserve independent units throughout the integration.

## Derivatives and integrals (`calculus`)

### `12_derivative_velocity`
Differentiate a position series to recover a typed velocity.

### `13_integral_position`
Integrate a velocity series to recover a typed position.

## Adaptive and minimax fitting (`adaptive`, `minimax`)

### `14_adaptive_fit`
Refine a fit until a target tolerance is met (`adaptive` feature).

### `15_minimax_exp`
Minimise the L∞ error for `exp` using Remez exchange (`minimax` feature).

## Piecewise tables (`piecewise`)

### `16_segment_table`
Uniform piecewise table over a typed domain with metadata.

### `17_piecewise_trajectory`
A typed multi-segment trajectory with per-segment evaluation.

### `18_ephemeris_like_table`
Builds a piecewise table reminiscent of an ephemeris layout.

## Quadrature (`quadrature`)

### `19_clenshaw_curtis_integral`
Clenshaw-Curtis quadrature of `sin` on `[0, π]`.

### `20_gauss_chebyshev`
Gauss-Chebyshev recovers `π` and `π·J₀(1)`.

### `27_gauss_legendre`
Use a cached three-point rule to integrate a fourth-degree polynomial and
compare with its antiderivative.

### `28_adaptive_quadrature`
Integrate a smooth Gaussian profile with explicit tolerances and report
convergence, work and estimated absolute error.

### `29_split_quadrature`
Supply the location of a jump so both smooth pieces share one global tolerance.

### `30_typed_quadrature`
Integrate a velocity profile over seconds. The integral, absolute tolerance,
and estimated absolute error all have distance units.

Run any quadrature example with
`cargo run --no-default-features --features quadrature --example <name>`.

## Spectral differentiation (`spectral`)

### `21_spectral_differentiation`
Build the Chebyshev differentiation matrix and verify it against
`d/dx sin(x) = cos(x)` at the Lobatto nodes.

## Binary I/O (`binary`)

### `22_binary_roundtrip`
Encode an `f64` series, decode it, and demonstrate that a flipped byte is
rejected by the checksum.

## Application-flavoured demos

These illustrate downstream usage and rely on default features only:

### `23_angular_rate`
Differentiate an angle series to recover an angular rate.

### `24_star_alt_az_approximation`
Toy approximation of an alt/az curve using a piecewise table.

## Hybrid ODE integration (`ode` and `alloc`)

### `25_ode_bouncing_ball`

Integrate constant-gravity motion between impacts and apply a restitution
reset to velocity. Compare the first three impact times with the analytic
free-flight solution. The sampling increment resolves the rebounds in the
example's chosen time interval.

### `26_ode_scheduled_switch`

Fill a tank at a constant rate, switch to outflow at a scheduled time, and
stop when the volume reaches a lower limit. Qtty supplies seconds and
liters throughout the solve. The analytic solution is piecewise linear
and the bracket tolerance controls the terminal coordinate on that solution.

Run either example with
`cargo run --no-default-features --features ode,alloc --example <name>`.

## Fixed-point iteration (`nonlinear`)

### `31_fixed_point_scalar`

Recover the analytic solution of a scalar contraction with an absolute residual tolerance.

### `32_fixed_point_system`

Solve a coupled nonlinear system with separate component tolerances for the residual and step.

### `33_fixed_point_quantities`

Solve for a state containing a length and a duration. Normalize each component with a typed tolerance before taking the maximum.

### `34_fixed_point_nonconvergence`

Handle budget exhaustion for a cycling map and inspect its last state and diagnostics.

Run any fixed-point example with
`cargo run --no-default-features --features nonlinear --example <name>`.

## Portable consumer workload

### `35_portable_kernels`

Check typed Chebyshev fitting, Gaussian and adaptive quadrature, fixed-point
iteration, RK4 and spectral differentiation against analytical solutions.
Run the host example with the same core-only Sinum features as the QEMU
firmware. See the [portability matrix](../docs/portability.md) for target commands.

```sh
cargo run --no-default-features --features approx,quadrature,nonlinear,ode,spectral-core \
  --example 35_portable_kernels
```

## Feature-to-example map

| Feature       | Examples |
|---------------|----------|
| Core | `01_basic_series`, `06_typed_event_windows`, `07_event_detection_limits` |
| `approx` (default) | `02_basic_interpolation`, `03_fit_sin`, `24_star_alt_az_approximation` |
| `calculus` (default) | `13_integral_position`, `23_angular_rate` |
| `approx`, `calculus` (default) | `12_derivative_velocity` |
| `piecewise` (default) | `04_typed_quantities`, `16_segment_table`, `17_piecewise_trajectory`, `18_ephemeris_like_table` |
| `alloc`        | `05_event_windows` |
| `adaptive`     | `14_adaptive_fit` |
| `minimax`      | `15_minimax_exp` |
| `ode` | `08_ode_rk4`, `09_ode_dopri5`, `10_ode_dop853_dense`, `11_ode_typed_distance` |
| `nonlinear`    | `31_fixed_point_scalar`, `32_fixed_point_system`, `33_fixed_point_quantities`, `34_fixed_point_nonconvergence` |
| `quadrature`   | `19_clenshaw_curtis_integral`, `20_gauss_chebyshev`, `27_gauss_legendre`, `28_adaptive_quadrature`, `29_split_quadrature`, `30_typed_quadrature` |
| `approx,quadrature,nonlinear,ode,spectral-core` | `35_portable_kernels` |
| `spectral`     | `21_spectral_differentiation` |
| `binary`       | `22_binary_roundtrip` |
| `ode,alloc` | `25_ode_bouncing_ball`, `26_ode_scheduled_switch` |
