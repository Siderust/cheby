# Caller-owned numerical storage

Status: Proposed.

The host API owns dynamic matrices and dynamic series. Embedded consumers may
need to select the same computation with memory sized by the application and
without an allocator. Cargo features are additive, so an allocating feature
cannot expose a profile that excludes its allocator requirements.

Use slice-based kernels for fitting and dense spectral differentiation. A
consumer supplies precisely sized output, and collocation nodes are written
into caller storage. Fixed-size and owned fitting wrappers share the same
Chebyshev recurrence. `spectral-core` selects the slice API and fixed-size
collocation. `spectral` retains its existing owned-matrix entry points and
forwards to `spectral-core`. The workspace shape contracts are public and
checked before computation. No additional allocator or target runtime is
required by these kernels.

Const-generic-only outputs would fix all orders at compile time. Making the
existing owned APIs borrow storage would break host callers. Supplying
alternative embedded implementations would require maintaining two sets of
scientific behavior. Caller-owned slices give runtime sizing with one
implementation. Dense matrices still occupy quadratic space, even with no
heap. The library's owned adaptive tables, collected windows, hybrid event
bookkeeping and serialization continue to use the allocation-enabled profile.

See the [capability matrix](../portability.md) for sizing and verification.
Related requirements are SYS-014, REL-007, and SNUM-027.
