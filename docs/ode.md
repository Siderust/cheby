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

## Hybrid integration

With `ode` and `alloc`, [`hybrid::solve`](https://docs.rs/sinum/latest/sinum/ode/hybrid/fn.solve.html)
runs DOPRI5 or DOP853 over consecutive continuous segments. Scheduled
actions clamp the integration boundary before any new trial. Root actions
sample each accepted segment's cubic Hermite state, refine a sign transition
with the same bracketed bisection used for scalar window searches, and
recover the continuous state at the selected coordinate. The traversal-side
endpoint of the refined bracket is used. Even if an action simply continues,
the next segment starts fresh. Work budgets span the solve, including accepted
trials whose continuation is discarded.

Use `Model::mode` to hold derivative parameters or select a derivative law.
An `Action` may replace the state and mode together and then optionally
terminate. A reset must return a finite state in the original state type.
The next continuous segment uses the resulting state and mode and starts
with fresh stage slopes, dense output, and step-size controller history.
Interpolate only within the continuous trajectory from which a segment was
computed. In particular, a pre-action interpolant cannot describe a reset
state or the subsequent trajectory. The observer receives both states at each
delivered action. It can copy them into caller-owned storage as needed.

Scheduled actions include both interval endpoints. Root brackets are located
in traversal order, with crossing direction defined for increasing coordinate.
At the initial coordinate an exact zero is eligible for an undirected event.
A directional event requires arrival from a nonzero sign. This permits delivery
at accepted-step boundaries and the requested final coordinate. Backward
models supply their own reset maps, including inverses when appropriate.

Grouping compares represented coordinate differences to the root bracket
tolerance within a single accepted step. Actions in the group execute at the
earliest candidate in traversal order, or at an exact scheduled boundary when
it lies within tolerance of that candidate. Actions run in registration order
among pending members and see the state left by earlier actions. Membership is
latched. A reset can add a new member when another indicator arrives at zero
or jumps signs. Each registration can run only once at that coordinate.
The first terminal action applies its changes, reports the resulting state,
and stops further delivery. A refined root's rearming boundary is the later of its group coordinate
and its individual candidate in traversal order. The scanner samples this
boundary if it falls inside a discovery gap. A nonzero sample on the
arrival side arms the next gap at the boundary. If the indicator still has
the approach sign there, rearming requires a later nonzero sample. This
avoids redelivering an unchanged root when the group acts earlier than its
individual candidate.

A state or mode change can arm the restart immediately. The final batch
must change the indicator at the action coordinate to a nonzero value on
the arrival side, or to an approach-side value farther from zero than the
final approach sample of its own refined bracket. The latter establishes
a new excursion beyond the sampled approach-side residual. Smaller changes
on the approach side retain the coordinate guard. This criterion concerns
the sampled trajectory and does not bound the residual of the physical
model. Roots in a guarded gap and excursions between samples can be missed.
A zero plateau can trigger on arrival. Leaving a sampled plateau does not
trigger an action. Finite work budgets and strict grid advance checks bound
repeated processing even on trajectories with accumulating event times.

Use `SearchOptions::step` to resolve the shortest active and inactive runs
of interest, independently of `boundary_tolerance`, `max_refinements` and
the ODE step bounds. `minimum_separation` checks that the actual sample gaps
are strictly shorter than a caller-supplied bound on consecutive transitions
of each indicator. Under that bound, isolated sign-changing roots of a
continuous indicator with correct sampled signs are detected outside the
initial and rearming exclusions. The driver cannot verify the caller's bound,
and the result concerns the interpolated trajectory. Tangencies can be missed
or sampled as a contact, zero plateaus have a predicate edge, and jumps can
produce brackets with no scalar root. Narrower brackets cannot compensate
for interpolation or ODE solution error. Choose the ODE maximum step for
sufficient continuous accuracy as well as a suitable discovery increment.
Multiple crossings can be found within a large accepted step, one event
group at a time, with the remainder recomputed after each group.

An `Outcome` gives the final state, active mode, termination reason and
ODE work counts. Errors preserve a failed action or derivative's original
payload and identify failed indicator evaluations or refinement brackets.
An observer's records for actions delivered before a failure remain valid.
The scalar window API itself remains available without the `ode` feature.
See the [hybrid examples](../examples/README.md#hybrid-ode-integration-ode-and-alloc).
Run the analytic and adversarial hybrid tests with
`cargo test --no-default-features --features ode,alloc --test hybrid_ode`.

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
