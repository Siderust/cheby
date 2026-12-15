# sinum

[![Crates.io](https://img.shields.io/crates/v/sinum)](https://crates.io/crates/sinum)
[![docs.rs](https://img.shields.io/docsrs/sinum)](https://docs.rs/sinum)
[![CI](https://github.com/Siderust/sinum/actions/workflows/ci.yml/badge.svg)](https://github.com/Siderust/sinum/actions/workflows/ci.yml)
[![License: AGPL-3.0-only](https://img.shields.io/badge/license-AGPL--3.0--only-blue)](https://github.com/Siderust/sinum/blob/main/LICENSE)

> Type-safe, dimensionally aware numerical methods for scientific computing in Rust.

Sinum is Siderust's numerical analysis foundation. It owns reusable algorithms
for approximation, interpolation, differentiation, quadrature, ordinary
differential equations, root finding, optimization, and numerical error
control. Implemented methods include first-kind Chebyshev series, barycentric
interpolation, finite-interval quadrature, spectral collocation, scalar event
search, fixed-point iteration, and explicit Runge–Kutta integration.

[qtty](https://github.com/Siderust/qtty) supplies physical quantity and unit
types. Callers supply functions, values, domains, and numerical controls.
Frame and center invariants belong to [affn](https://github.com/Siderust/affn),
mechanical states and forces to [principia](https://github.com/Siderust/principia),
and orbital models to [keplerian](https://github.com/Siderust/keplerian).
Astrometry, ephemeris providers, observation planning, physical constants,
and application workflows stay in the corresponding domain libraries.

[Documentation](https://docs.rs/sinum) · [Examples](https://github.com/Siderust/sinum/blob/main/examples/README.md) · [Contributing](https://github.com/Siderust/sinum/blob/main/CONTRIBUTING.md) · [Architecture decision](https://github.com/Siderust/sinum/blob/main/docs/adr/0001-numerical-analysis-boundary.md)

Upgrading from the published `cheby` 0.4 series? See the [migration guide](https://github.com/Siderust/sinum/blob/main/docs/migration-from-cheby-0.4.md).

## Module organization

| Module | Implemented methods |
| --- | --- |
| `approximation::chebyshev` | Basis, typed domains, nodes, Clenshaw evaluation, coefficient fitting, adaptive and minimax approximation, series roots, calculus, and piecewise tables |
| `events` | Fixed-step search and bisection for sign-defined active windows |
| `interpolation` | Barycentric interpolation of sampled values, with closed-form weights for Chebyshev nodes |
| `ode` | Typed RK4, DOPRI5, DOP853, cubic Hermite dense output, and event-driven integration with allocation |
| `nonlinear` | Typed fixed-point iteration with scaled residual and optional step checks |
| `quadrature` | Fixed and adaptive finite-interval integration, plus weighted Gauss–Chebyshev |
| `spectral` | Chebyshev collocation and differentiation matrices |
| `io` | Feature-gated coefficient serialization and metadata |

Additional approximation bases can live alongside `chebyshev`. Independent
algorithms can define their own operand, configuration, and error contracts
in the relevant numerical discipline.

## Typed Chebyshev series

Fixed-size series and their domains are always available:

```rust
use sinum::{ChebySeries, Domain};

let domain = Domain::new(0.0, 2.0);
let series = ChebySeries::new([1.0, 2.0, 0.5]);
let value = series.evaluate(domain.normalize(1.25));
```

`Domain<X>` maps `start -> -1`, midpoint `-> 0`, and `end -> 1`.
`ChebySeries<T, N>` stores coefficients of `T_0..T_{N-1}`.

## Mathematical model

A Chebyshev series approximates a function on a finite interval `[a, b]` by
first mapping the physical coordinate `x` into a dimensionless coordinate
`tau` on `[-1, 1]`:

```text
mid  = (a + b) / 2
half = (b - a) / 2
tau  = (x - mid) / half
x    = mid + half * tau
```

The approximating polynomial is stored in the first-kind Chebyshev basis:

```text
p(x) = sum_j a_j T_j(tau)
T_0(tau) = 1
T_1(tau) = tau
T_{j+1}(tau) = 2 tau T_j(tau) - T_{j-1}(tau)
```

`fit_coeffs` expects samples at the roots of `T_N`:

```text
tau_k = cos(pi * (2k + 1) / (2N)),  k = 0..N-1
a_0   = (1/N) sum_k f(tau_k)
a_j   = (2/N) sum_k f(tau_k) cos(j pi (2k + 1) / (2N)), j > 0
```

Evaluation uses Clenshaw recurrence, which evaluates the same series without
expanding it into monomials. This is usually more stable and faster than
building powers `tau^j` explicitly.

For a domain-aware series, derivatives and integrals apply the affine scale:

```text
dp/dx = (1 / half) dp/dtau = (2 / (b - a)) dp/dtau
Integral from a to x = half * Integral from -1 to tau of p(s) ds
```

Use this crate when a smooth function on a bounded interval will be evaluated
many times: ephemeris segments, trajectory tables, calibration curves,
spectral collocation, quadrature rules, and compact tabulation of expensive
functions are typical applications.

## Why Chebyshev?

Chebyshev expansions are well conditioned on finite intervals, avoid the worst
Runge behavior of uniform interpolation, and often converge rapidly for smooth
or analytic functions. `sinum` evaluates them with Clenshaw recurrence instead
of unstable monomial expansion.

## Unit safety with qtty

Domain variables and values can be `qtty` quantities. Mixed-unit domains fail
at compile time, and domain-aware calculus returns dimensionally correct types.

```rust
# #[cfg(all(feature = "approx", feature = "calculus"))]
# {
use qtty::{Kilometer, Second};

let domain = sinum::Domain::new(Second::new(0.0), Second::new(10.0));
let height = sinum::approximation::chebyshev::fit::fit_from_fn_on::<Kilometer, Second, 16>(
    domain,
    |t| Kilometer::new(t.value() * t.value()),
);
let velocity = height.evaluate_derivative(Second::new(4.0)).unwrap();
# }
```

The derivative type is `Kilometer / Second`.

## Interpolation

`interpolation::BarycentricInterpolator` preserves value units for supplied
nodes and samples. Use distinct nodes with representable normalized separations
and weights. The evaluator extends the interpolating polynomial outside the
sample interval. Accuracy there depends on node placement and distance from
the samples.

## Approximation

`approximation::chebyshev::fit` fits coefficients from samples or functions. `adaptive` adds a
builder that tries increasing coefficient counts up to the caller's
`max_degree` until coefficient-tail tolerances are met.
`minimax` exposes a Remez-style interface with convergence diagnostics.

## Piecewise tables

`approximation::chebyshev::piecewise::ChebySegment` ties a series to a domain. `ChebySegmentTable`
stores uniform segments with O(1) lookup and explicit out-of-domain errors.

## Derivatives and integrals

Normalized derivatives are available from `approximation::chebyshev::eval`. Domain-aware series
and segments apply the chain rule and use `qtty` multiplication/division so:

- position over time differentiates to velocity,
- velocity over time integrates to position,
- angular rate over time integrates to angle.

## Root finding

With the `alloc` feature, dynamic series support real root finding on the
normalized interval `[-1, 1]`:

```rust
# #[cfg(all(feature = "approx", feature = "alloc"))]
# {
use sinum::{fit_dyn_from_fn, RootOptions};

let series = fit_dyn_from_fn(12, |tau| tau * tau - 0.25).unwrap();
let roots = series.roots(); // normalized tau in [-1, 1]

let opts = RootOptions {
    zero_tol: 1e-10,
    ..RootOptions::default()
};
let refined = series.roots_with(opts);
# }
```

The solver converts the Chebyshev expansion to a monic power polynomial and finds
roots with a **Durand–Kerner** iteration, then verifies residuals on `[-1, 1]`.
When the primary pass misses roots (tangency, repeated roots), a fallback
Chebyshev-node scan uses Brent refinement and minimum search. Constant or
identically-zero series return an empty root list.

`RootOptions` controls bracket width (`unit_tol`), residual tolerance
(`zero_tol`), and deduplication (`dedupe_eps`). Root finding is intended for
moderate polynomial degrees and can be less stable than Clenshaw evaluation at
high degree.

Map normalized roots to a physical domain with `ChebySeriesDynOn::roots`,
or shift the constant term without refitting via
`ChebySeriesDyn::shifted_constant` when searching multiple level sets of the
same fitted signal.

## Scalar event windows

Use `events::scan_windows` to stream closed window estimates over a bounded
domain. It samples a scalar signal at a caller-selected step and bisects
detected transitions to a separate coordinate tolerance. Qtty coordinates and
signal values can use different units and representations.

Coarse sampling can miss short active intervals or bridge inactive gaps.
Boundary tolerance bounds coordinate error for a correctly isolated switch
and does not control which switches are discovered.

Use `events::scan_windows_conditionally` when you can establish positive
minimum widths for both active runs and inactive runs in the query domain.
The algorithm checks actual sample spacing and reports failed refinement or
collapsed windows. A completed search is complete and sound under the
caller's width and evaluator assumptions. Independent certification requires
evidence over the entire domain and is outside this API.

With `alloc`, `find_windows` and `find_windows_conditionally` collect the
corresponding streams. See the [event examples](examples/README.md#scalar-event-windows)
and the [event contract](https://docs.rs/sinum/latest/sinum/events/index.html).

## Ordinary differential equations

Enable `ode` for smooth nonstiff initial-value problems. Use `rk4_step`
for a single signed step, `rk4_integrate` for a fixed-step interval, or
`Adaptive` for tolerance-driven DOPRI5 or DOP853 integration in either
direction. Accepted adaptive steps expose typed cubic Hermite dense output.

Scalars, homogeneous arrays, and Qtty quantities can be used directly where
their arithmetic closes. Implement `OdeState` for heterogeneous states and
`Coordinate` for affine independent variables such as typed epochs. The
solvers run with `default-features = false, features = ["ode"]`. See the
[scientific contract](https://github.com/Siderust/sinum/blob/main/docs/ode.md)
and [executable examples](https://github.com/Siderust/sinum/blob/main/examples/README.md#ode-integration-ode).

### Event-driven integration

Enable `ode` and `alloc` to use `ode::hybrid::solve` with DOPRI5 or DOP853.
Register scheduled boundaries or scalar state indicators. Actions can
replace the state, switch the derivative mode, and stop the solve. The
observer receives the states on both sides of each action. Event discovery
spacing, bracket tolerance, and adaptive step bounds are independent.
A reset ends the continuous segment and discards its pending steps and
interpolation data. The hybrid solver works with `no_std` and an allocator.

See the [hybrid integration contract](docs/ode.md#hybrid-integration) and
[executable examples](examples/README.md#hybrid-ode-integration-ode-and-alloc).

## Quadrature

The `quadrature` feature supports four allocation-free methods.

- **Gauss–Legendre** caches interior nodes and weights for unweighted integrals
  over finite bounds. An order-`N` rule integrates polynomials through degree
  `2N − 1` in exact arithmetic.
- **Adaptive Gauss–Kronrod** uses caller-sized workspace storage, with one
  error estimate and shared work limits across the whole interval. Use
  interior breakpoints for known jumps or local features. Convergence means
  the estimated error meets the tolerance. The estimate can miss unresolved
  peaks and oscillations.
- **Clenshaw–Curtis** uses Chebyshev–Lobatto nodes, including the endpoints.
- **Gauss–Chebyshev** integrates with weight `1/√(1−x²)` on `[-1, 1]`.

Gauss–Legendre and adaptive integration accept typed finite bounds. For
example, velocity integrated over time returns distance. Adaptive absolute
tolerance and estimated error also use distance units in that case.
See the [quadrature examples](examples/README.md#quadrature-quadrature).

## Spectral methods

`spectral` contains collocation points, differentiation matrices, and matrix
storage. It does not include full PDE or physics solvers.

## Fixed-point iteration

Enable `nonlinear` to solve `x = G(x)` for scalar, array, or custom typed
states. Configure a component-scaled residual at the returned state and,
optionally, a separately scaled check on the last step. Both checks can use
absolute and relative tolerances. The API reports exhausted update budgets
and evaluation failures with the last visited state and available diagnostics.

See the [convergence contract](src/nonlinear.rs)
and the [fixed-point examples](examples/README.md#fixed-point-iteration-nonlinear).

## Examples

Application-shaped examples live under `examples/`, including typed derivative,
typed integral, piecewise trajectory-style data, angular-rate integration,
Clenshaw-Curtis integration, and spectral differentiation.

## Feature flags

Default features are `std`, `approx`, `calculus`, and `piecewise`.
Use `default-features = false` for the allocation-free, `no_std` base.

- `std`: standard-library support.
- `approx`: fixed-size coefficient fitting and interpolation. Dynamic fitting also requires `alloc`.
- `calculus`: coefficient-space differentiation and integration.
- `piecewise`: piecewise series and tables. Enables `approx` and `alloc`.

- `alloc`: dynamic series, series roots, and collected event windows. Can be enabled without `std`.
- `adaptive`: adaptive fitting.
- `minimax`: Remez-style approximation.
- `ode`: allocation-free explicit Runge–Kutta integration and step interpolation. Hybrid integration additionally requires `alloc`.
- `quadrature`: fixed and adaptive quadrature without `std` or `alloc`.
- `nonlinear`: fixed-point iteration without `std` or `alloc`.
- `spectral-core`: caller-buffer spectral collocation and differentiation.
- `spectral`: collocation and differentiation matrices.
- `serde`: serde support for supported table/metadata types.
- `binary`: compact binary helpers for coefficient tables.
- `full`: all crate features.

See the [versioned portability matrix](docs/portability.md) for workspace sizing,
consumer configurations, and bare-metal qualification.

No domain-specific feature flags are provided.

## Numerical representation and limits

The Chebyshev recurrence works on coefficient types satisfying `ChebyScalar`,
including `f64` and `qtty::Quantity<U>`. The normalized coordinate, nodes,
weights, and convergence arithmetic use `f64`. Typed calculus applies
division or multiplication by the original coordinate width using qtty
arithmetic. Minimax and series root finding operate on `f64` coefficients.
Event search preserves native `f32` and `f64` precision for scalars and Qtty
quantities and handles signal values using finite sign comparisons.

Use finite increasing domains with representable width and coefficients.
Adaptive tail tests and the Remez grid estimate accuracy on their sampling
sets. Their reports describe estimated convergence. Root extraction checks
candidate residuals and can be ill-conditioned at high polynomial degrees
or near multiple roots. Algorithms document their specific tolerance and
failure behavior.

## Safety guarantees

The crate uses `#![forbid(unsafe_code)]`. Fallible constructors return
`ChebyError`; panicking compatibility helpers are named or documented as such.

## Validation

```bash
cargo fmt --check
cargo clippy --all-targets --all-features -- -D warnings
cargo test --all-targets --all-features
cargo test --doc --all-features
```

Additional release checks include `cargo audit`, `cargo deny`, `cargo llvm-cov`,
and Miri for core functionality when available.
