# Numerical analysis ownership and public modules

Status: proposed for review.

## Context

Chebyshev approximation, interpolation, and spectral methods share useful
mathematical machinery. Other Siderust components also implement numerical
kernels whose contracts can be expressed independently of their callers'
mechanics, geometry, and astronomy types.

## Decision

Sinum owns general numerical analysis for Siderust within the capability scope
of NUM-001 and NUM-004. Expose approximation families under `approximation`.
Keep the first-kind Chebyshev basis, series, fitting, series-specific
calculus, and piecewise representation in one family. Barycentric interpolation
owns the evaluator and arbitrary-node weight construction. Chebyshev
constructors supply specialized weights to that evaluator. Quadrature and
spectral operations are entry points for their respective disciplines. The
[ODE state and coordinate decision](0002-ode-state-and-coordinate.md)
specifies the initial-value integration boundary.

Use qtty for quantities and dimension arithmetic. Keep normalized Chebyshev
arithmetic at its current precision. Applications supply functions and
parameters and retain their domain-specific validity and error policies.

## Rationale and consequences

A single family namespace would continue to tie the crate's public layout to
one basis. A separate crate per method would add packaging complexity for
methods that can already be enabled independently through Cargo features.
The chosen boundaries allow additional families and algorithms where their
actual contracts justify them. Kernel extraction from other repositories
requires agreement on numerical validity, tolerances, and domain adapters,
with verification before consumers switch.

The Rust module paths change. The numerical recurrences, coefficient meaning,
feature names, and serialized data layouts carry forward. See SYS-003,
SYS-009, SYS-010, SYS-012, SYS-013, NUM-001 through NUM-004, and REL-001.
