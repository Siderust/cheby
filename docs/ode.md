# Ordinary differential equation integration

Sinum solves `dy/dx = f(x, y)` with specified `x₀` and `y₀`. The methods
are explicit and intended for nonstiff systems with sufficient solution
smoothness on the intended domain. Their stated asymptotic orders describe
endpoint error under grid refinement in exact arithmetic, assuming a smooth
solution and stable integration over a fixed interval. Choose a sufficiently
small maximum step near fast changes, and split intervals at known
discontinuities. Local error estimates give no bound on global error, and
tight tolerances cannot recover precision lost to roundoff.

| Method | Accepted formula | Error control | Dense output |
| --- | --- | --- | --- |
| RK4 | Classical RK, global order 4 | Caller selects a fixed step magnitude | Endpoint values |
| DOPRI5 | Dormand–Prince, global order 5 | Difference from embedded order 4 | Cubic Hermite |
| DOP853 | Dormand–Prince–Hairer, global order 8 | Combined order 5 and order 3 embedded differences | Cubic Hermite |

## Types and models

`Coordinate::Step` represents a signed difference of independent-variable
points. `OdeState<Step>` relates a state to its derivative and state
increment. Stage arithmetic combines derivatives, applies the typed step,
and translates the state by the resulting increment. Array implementations
preserve their element type and length. Qtty supplies quantities, unit
arithmetic and floating-point operations on `no_std`. The supported
built-in representations are `f32`, `f64`, and Qtty quantities with either
representation where the derivative times the step produces the state unit.
Tableau coefficients, dimensionless error ratios and controller powers are
`f64`. Operations on the state and coordinate retain their native precision.

A model is a fallible closure over the coordinate and state. Capture
caller-owned data or scratch memory in the closure. Evaluations may occur at
rejected stages, and stage coordinates need not be monotone within a trial.
The same input and fixed model must give the same derivative independently of
trial order. Use the coordinate supplied to the model for any
non-autonomous term.

## Error control

For component `i`, use a strictly positive finite absolute tolerance with
the component's units and a nonnegative finite dimensionless relative
tolerance. The default array norm is the RMS over component errors divided
by their own scale,
`atolᵢ + rtolᵢ max(|yᵢ|, |y_newᵢ|)`. A scalar uses its absolute normalized
error. Structured states can normalize each component with
`ComponentTolerance` and combine the dimensionless values with `rms`, or
supply their own norm. With DOP853, changing the norm changes the effective
acceptance policy.

For DOP853, let `e₅` and `e₃` be the RMS magnitudes of the fifth- and
third-order differences after multiplying the derivative residuals by the
signed step and applying the component scales. The controller checks
`e₅² / sqrt(e₅² + 0.01 e₃²)`, with zero returned when both vanish. The
1/8 exponent follows the DOP853 error model. For DOPRI5, the controller uses
the fourth-order embedded difference and exponent `1/5` for rejection.
After acceptance, its PI factor uses
`0.9 * err⁻⁰·¹⁷ * prev_err⁰·⁰⁴`, with previous accepted error floored at
`1e-4` and initially one. After a rejection the accepted trial cannot
increase the next proposal. Step factors are bounded. The start slope is
reused on retry and the accepted end slope seeds the next advance.
DOPRI5 uses six evaluations per trial after the initial slope. DOP853 uses
eleven plus an endpoint evaluation after acceptance.

Set an initial magnitude explicitly, or use one Euler probe. The probe
normalizes the derivative and its change using a bounded reference width
and the starting state's tolerance scale. Its initial fraction is the
smaller of `0.01` and the reciprocal of the scaled slope magnitude, subject
to the minimum and coordinate resolution. The controller then applies a
Hairer-style power estimate to the maximum of the scaled slope and
curvature, with a growth cap of 100 times the probe width. Expressing the
probe in fractions of a typed reference width avoids unit-dependent
hard-coded initial step magnitudes. Probe model failures are returned.

## Interval and dense output contract

A valid zero-length interval returns the initial state with no model calls.
Both interval solvers select the sign from the endpoint ordering. The final
step is clipped to the endpoint, even if it is shorter than the minimum.
The effective width is the difference of the representable endpoints.
Clipping and rounding can change a configured magnitude by the resolution
of the coordinate. Invalid configuration, non-finite arithmetic, stalled
coordinates, failure at the minimum step, exhausted budgets, and model errors
are distinguishable. Work counters include rejected trials and failed RHS
calls. On adaptive failure, the last accepted point remains available through
`current()`.

The cubic Hermite polynomial uses the accepted endpoint states and slopes.
For smooth solutions and exact endpoint data its local interpolation error
is O(h⁴), with the integration error in the endpoint data contributing
separately. DOP853's native seventh-order continuous extension requires
three additional stages. The dense-output accuracy here is that of cubic
Hermite interpolation. Queries reproduce the original states at both ends,
including for backward integration, and return a recoverable error outside
the closed interval or on non-finite arithmetic.

By default, the driver retains only the current point and the previous
accepted point needed for dense output. `HermiteStep::to_owned` supports
retention in user storage, such as a fixed-size buffer or an allocated
trajectory. Event consumers can evaluate their own scalar signal against
a segment using the `events` API. A refined root of the interpolated signal
has separate error contributions from the integrator, interpolation, event
conditioning and search. The event search's discovery and completeness
conditions still apply.

## References and reproduction

- J. R. Dormand and P. J. Prince, *A family of embedded Runge–Kutta formulae*,
  J. Comput. Appl. Math. 6(1), 19–26 (1980). [DOI](https://doi.org/10.1016/0771-050X(80)90013-3)
- E. Hairer, S. P. Nørsett and G. Wanner, *Solving Ordinary Differential
  Equations I: Nonstiff Problems*, second revised edition, §§II.1, II.4–5.
  [Reference software](https://www.unige.ch/~hairer/software.html)
- DOP853 coefficients and both adaptive endpoint fixtures can be checked with
  [SciPy 1.17.1](https://github.com/scipy/scipy/tree/v1.17.1/scipy/integrate/_ivp).
  Run the analytic and reference tests with
  `cargo test --no-default-features --features ode --test ode`. The fixture
  functions record RHS, tolerances, intervals and reference revision.
- Run the local Criterion benchmark with
  `cargo bench --locked --all-features --bench sinum -- ode_harmonic`.
  It uses independent oscillators with 2, 6, and 64 state components and
  checks all endpoint components within `1e-8` of their analytic values
  before measuring. The comparison includes each method's control and
  integration work at that accuracy threshold.

See [the ODE state and coordinate decision](adr/0002-ode-state-and-coordinate.md)
for the scope of the generic interfaces.
