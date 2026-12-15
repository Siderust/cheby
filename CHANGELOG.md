# Changelog

All notable changes to this project will be documented in this file.

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.1.0/),
and this project follows [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## [0.5.1] - 2026-12-15
### Fix
- **license**: align lib.rs SPDX with AGPL-3.0-only (#26)
- **license**: align lib.rs SPDX with AGPL-3.0-only

## [0.5.0] - 2026-12-15
### BREAKING CHANGE
- implement ChebyTime::ratio for custom coordinates and use it to obtain a normalized f64 quotient. Qtty coordinates now use the 0.9 quantity types.
- The Cargo package and Rust crate are now sinum. Import
Chebyshev submodules from sinum::approximation::chebyshev and barycentric
interpolation from sinum::interpolation. The benchmark target is sinum.

### Feat
- **embedded**: qualify portable numerical kernels and bounded workspaces (#22)
- **embedded**: qualify portable numerical kernels and bounded workspaces
- **nonlinear**: add generic iterative and fixed-point solvers (#21)
- **nonlinear**: add generic iterative and fixed-point solvers
- **quadrature**: add Gauss–Legendre and adaptive integration (#20)
- **quadrature**: add Gauss–Legendre and adaptive integration
- **ode**: add event-driven integration and state resets (#19)
- **ode**: add event-driven integration and state resets
- **ode**: introduce generic typed RK4, DOPRI5 and DOP853 integration (#18)
- **ode**: introduce generic typed RK4, DOPRI5 and DOP853 integration
- **events**: formalize event detection accuracy and completeness guarantees (#17)
- **events**: formalize event detection accuracy and completeness guarantees
- generic scalar event detection with Qtty v0.9.0 (#16)
- add generic scalar event window search

### Fix
- **quadrature**: preserve subnormal samples before weighting
- **ode**: rearm roots from post-action indicator evidence
- **ci**: keep compiler diagnostic snapshots on stable
- **deps**: update serde_json to the audited patch release

### Refactor
- establish Sinum as the numerical analysis foundation (#8)
- establish Sinum as the numerical analysis foundation

## [0.4.2] - 2026-09-30

### Fixed

- Fixed `no_std` approximation builds by importing `qtty::Transcendental` in the fitting and interpolation modules where transcendental methods are provided by the trait.

## [0.4.1] - 2026-09-30

### Fixed

- Fixed dynamic fitting and root-finding builds in `no_std` + `alloc` configurations by importing `Vec` from `alloc`.
- Updated crate metadata to advertise `no-std` support.

## [0.4.0] - 2026-06-07

### Added

- `fit_dyn_from_fn` and `fit_coeffs_dyn` for dynamic Chebyshev fitting on normalized `[-1, 1]`.
- `ChebySeriesDyn<f64>::roots`, `roots_with`, and `tail_norm` for root finding on the unit interval via Durand–Kerner iteration with Chebyshev-node fallback for tangency roots.
- `ChebySeriesDyn<f64>::shifted_constant` and `shift_constant_in_place` for level-set root searches without refitting.
- `ChebySeriesDynOn<f64, X>::roots` and `roots_with` for domain-mapped roots.
- `RootOptions` with `validated` and `effective` tolerance sanitization.
- Comprehensive root-finding tests and benchmarks.

### Changed

- Shared fixed-size and dynamic coefficient fitting through a single `accumulate_coeffs` helper.
- Root finding converts Chebyshev coefficients to power basis, applies Durand–Kerner, verifies residuals against `RootOptions::zero_tol`, and falls back to node scanning when needed.
- Constant and identically-zero series return an empty root list.
- `fit_dyn_from_fn(0, …)` now produces a single-coefficient constant fit.

## [0.3.0] - 2026-05-18

### Changed

- update affn dep to v0.7.1

## [0.2.0] - 2026-05-09

### Changed

- The crate has been refactored from a flat source layout into feature-gated
  mathematical modules under `core`, `approx`, `calculus`, `piecewise`,
  `quadrature`, `spectral`, and `io`.
- The public positioning of the crate now centers on unit-safe Chebyshev
  approximation, interpolation, and spectral numerics. Public domain-specific
  APIs for trajectory or ephemeris-style use remain out of scope.
- `Cargo.toml` now exposes modular feature flags:
  `std`, `alloc`, `approx`, `adaptive`, `minimax`, `calculus`, `piecewise`,
  `quadrature`, `spectral`, `serde`, `binary`, `fast-dct`, and `full`.
- The README, examples, benchmarks, and CI configuration were rewritten to
  match the new crate architecture and release posture.
  coefficient fitting, function fitting on normalized and typed domains,
  barycentric interpolation, adaptive fitting with `FitReport`, coefficient-tail
  error estimates, and a Remez-style minimax interface.
- Calculus APIs for normalized derivatives and domain-aware definite integrals.
- Piecewise APIs:
  `ChebySegment`, `ChebySegmentTable`, uniform O(1) lookup, and adaptive
  segment-table construction with per-segment metadata.
- Quadrature APIs:
  Clenshaw-Curtis style weights and integration, plus Gauss-Chebyshev weighted
  integration.
- Spectral APIs:
  collocation points, a lightweight dense `Matrix`, and Chebyshev
  differentiation matrices.
- Optional IO support:
  serde-backed public type serialization, binary encoding helpers for dynamic
  `f64` series, and explicit table-format metadata.
- Property tests with `proptest` covering domain normalization, recurrence,
  interpolation reproduction, series derivative/integral consistency,
  piecewise lookup, and adaptive fitting.
- Compile-fail tests with `trybuild` covering mixed-unit domains and invalid
  derivative/integral assignments under `qtty`.
- New examples:
  `basic_series`, `fit_sin`, `adaptive_fit`, `minimax_exp`,
  `derivative_velocity`, `integral_position`, `piecewise_trajectory`,
  `ephemeris_like_table`, `angular_rate`, `star_alt_az_approximation`,
  `clenshaw_curtis_integral`, and `spectral_differentiation`.
- Criterion benchmarks for evaluation, derivative evaluation, fitting,
  piecewise lookup/evaluation, adaptive fitting, and Clenshaw-Curtis
  integration.
- Release-hardening files:
  `.github/workflows/ci.yml` and `deny.toml`.
- Integration test suite (`tests/coverage_boost.rs`) with 55 targeted tests
  raising line coverage from 75% to 91.65%, exceeding the 90% CI quality gate.

### Fixed

- Domain-aware derivatives are now dimensionally correct with `qtty`. A series
  over `Second` returning `Kilometer` now differentiates to
  `Kilometer / Second` instead of returning `Kilometer` with only a
  documentation caveat.
- Domain-aware integrals are now dimensionally correct with `qtty`. A series
  returning velocity-like quantities now integrates over time to a
  position-like quantity.
- Out-of-domain evaluation now consistently reports `ChebyError::EvaluationOutOfDomain`
  through fallible APIs instead of relying on implicit caller discipline.
- Segment-table construction now validates empty tables, segment lengths, and
  uniformity assumptions through typed errors.

- `Domain::normalize` now uses `(x - start) / half - 1` instead of
  `(x - mid) / half`, eliminating catastrophic cancellation when evaluating
  exactly at stored endpoints. `normalize(start)` and `normalize(end)` are
  now exact in IEEE 754 arithmetic.
- The `domain_normalization_properties` proptest now uses tighter input ranges
  (`|start| ≤ 1e3`, `width ≥ 1e-3`) consistent with the achievable floating-point
  precision of the normalization formula.

### Documentation

- The crate README now describes `cheby` as a unit-safe Chebyshev mathematics
  crate, documents the feature flags, and explicitly keeps application-domain
  use cases in examples or downstream crates.
- The changelog, examples, and CI docs now align with the refactored crate and
  the new dimensional-calculus behavior.

## [0.1.0 - 2026/02/12]

### Added

- GitHub Actions CI workflow at `.github/workflows/ci.yml` with:
  - `cargo check`, `cargo fmt --check`, `cargo clippy -- -D warnings`
  - unit/integration/doc tests
  - nightly `cargo-llvm-cov` coverage reporting and PR summary comments
  - coverage quality gate requiring at least 90% line coverage
- Functional integration tests in `tests/functional_pipeline.rs` covering:
  - full fit/evaluate roundtrip on canonical and mapped intervals
  - value/derivative API consistency
  - `ChebySegmentTable` metadata and boundary behavior
  - construction from precomputed segments and empty-table behavior
- New runnable examples:
  - `examples/basic_interpolation.rs`
  - `examples/segment_table.rs`
  - `examples/typed_quantities.rs`
  - plus documentation index at `examples/README.md`
- Expanded project README with:
  - installation and quick-start snippets
  - segment-table usage example
  - testing and coverage commands
  - CI and quality gate documentation
