# Affine coordinates and typed ODE state updates

Status: proposed for review.

## Context

A Runge–Kutta stage requires a derivative-weighted state increment and a
coordinate offset. The independent variable can be an affine epoch or a
linear quantity such as distance. The state can mix dimensions. Requiring
a numerical vector of homogeneous scalars would push dimensional checks
and normalization into each downstream adapter.

## Decision

The `ode` feature defines an ordered affine `Coordinate` with an associated
step type and an `OdeState<Step>` with derivative and increment types.
The model is supplied as a closure. The controller uses an explicit norm
which receives candidate state increments and the adjacent states. This
lets callers establish compatible scales before computing a dimensionless
norm. Built-in implementations cover arrays, floating-point scalars, and
compatible Qtty arithmetic.

The driver borrows accepted endpoints and slopes for cubic Hermite
interpolation. Callers can retain owned segments in their own storage.
Each step uses bounded work arrays whose size depends on the tableau and
state representation. Domain libraries retain force models, frame and
center information, and any event or trajectory policy.

## Alternatives and consequences

A single vector-space state trait would also require states to support
addition and dimensionless scaling. Carrying these operations on the
derivative and increment instead permits affine states. A flat scalar
interface would reduce the number of traits at the cost of checking units
only in callers. Separate typed increments keep the dimensional relation
at the normal integration entry point.

The adaptive control uses binary64 weights and norm values. The user
selects the precision and storage of the state and coordinate. Custom
states must supply consistent affine and linear operations. Caller-owned
storage avoids a mandatory allocator and permits accepted steps to feed
different trajectory or event policies. See NUM-004, SNUM-004, SNUM-010
and SNUM-024 and the [ODE contract](../ode.md).
