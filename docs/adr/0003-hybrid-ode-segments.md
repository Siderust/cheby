# Hybrid ODE segment boundaries

Status: proposed for review.

## Context

A state reset or a derivative switch separates two continuous trajectories.
An accepted trial can enclose an event, and its endpoint slope and dense
output depend on the original derivative law. Reusing these data after
the event would contaminate the restarted trajectory. Adaptive error control
also says nothing about the absence of an indicator sign change inside a step.

## Decision

The hybrid driver uses Adaptive with its existing DOPRI5 and DOP853
tableaux, error control and cubic Hermite segments. Scheduled boundaries
limit trials exactly. Indicator searches reuse the scalar event sampling
grid and bracketed bisection, with Coordinate translations and StepSize
increments to support affine epochs. The driver selects the earliest
detected group in traversal order, retains the state at its selected
coordinate, and discards the continuous solver. Each restart retains
configuration and cumulative budgets with fresh stages and controller
history. Actions and derivative modes belong to the caller. The driver
streams pre- and post-action states and allocates only event-count scratch
storage.

## Alternatives and consequences

Bounding every ODE step by the discovery increment would couple local
truncation error control to the event search scale. Searching the existing
dense segment allows independent controls, with cubic interpolation error
and speculative model calls inside trials. A dedicated restart method that
reused stage history after continuation would need to distinguish changes
in external model context. Starting a fresh segment for every delivered group
keeps that invariant explicit at the cost of a new initial step and slope.

See [the continuous ODE decision](0002-ode-state-and-coordinate.md) and
[the hybrid integration contract](../ode.md#hybrid-integration).
