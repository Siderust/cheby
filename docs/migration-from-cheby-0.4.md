# Migrating from Cheby 0.4

The v0.4.2 release was published as `cheby`. Switch the Cargo dependency
and Rust imports to `sinum` when adopting the first release under the new
package name. Update direct Qtty dependencies to the 0.9 series wherever you
exchange quantity types with Sinum. Rust treats quantities from different
versions of Qtty as distinct types.

| Cheby 0.4 path | Sinum path |
| --- | --- |
| `cheby::core` | `sinum::approximation::chebyshev` |
| `cheby::approx` fitting, adaptive and minimax modules | `sinum::approximation::chebyshev::{fit, adaptive, minimax}` |
| `cheby::approx::interpolation` | `sinum::interpolation` |
| `cheby::calculus` | `sinum::approximation::chebyshev::calculus` |
| `cheby::piecewise` | `sinum::approximation::chebyshev::piecewise` |

Common root imports such as `Domain`, `ChebySeries`, `ChebySeriesOn`,
`ChebyError`, and `evaluate` remain available after changing the crate name.
For typed domains, check the coordinate and quantity units when calling
calculus APIs. The root `evaluate_derivative` helper returns the derivative
with respect to the normalized coordinate. Custom `ChebyTime` implementations
must implement `ratio(self, denominator: Self) -> f64` to return the
dimensionless quotient in consistent units. The benchmark target is now `sinum`.

The default feature names are unchanged. `piecewise` now enables `approx`
and `alloc`. Use `spectral-core` for caller-owned differentiation buffers,
or retain `spectral` for the allocating API. `ode` enables RK4, DOPRI5 and
DOP853, including dense output where supported. Add `alloc` for event-aware
ODE integration with callbacks and state resets. `nonlinear` enables
fixed-point solvers and `quadrature` includes Gaussian and adaptive
finite-interval rules.

Use the streaming event-window API for core-only builds and enable `alloc`
for collected windows. Review event-detection configuration before relying on
completeness. Sampled searches can miss features between samples, and
refining a detected crossing only controls its localization error. Compare
results and errors again with representative data when upgrading numeric code.

Handle binary reader errors for invalid or corrupt inputs. Recheck stored
files against the current decoder before relying on them in a pipeline.
See the [example index](../examples/README.md) for numbered Cargo targets and
their required features, and [portability profiles](portability.md) for
core-only and embedded configurations.
