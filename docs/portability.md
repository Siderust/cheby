# Sinum portability profiles

This matrix describes the source revision containing this guide. Enable
`default-features = false` on every Sinum dependency edge for portable use.
Cargo unifies features across dependency edges. Inspect the final consumer
graph for the selected target, including downstream Qtty edges.

| Profile | Cargo configuration | Runtime contract |
| --- | --- | --- |
| Host | Default features, plus optional capabilities as needed | Uses `std`. Defaults still select `approx`, `calculus`, and `piecewise`. |
| Allocating embedded | Defaults off, select `alloc` and needed capabilities | The executable supplies a global allocator. Sinum uses neither an OS clock nor filesystem or network I/O. |
| Core-only | Defaults off, select only rows labeled Core | No global allocator. Choose fixed orders, work limits, and buffer sizes for the application. |

`std` forwards `qtty/std`, which also selects `qtty/alloc`. Sinum's
`alloc` gate remains independent of `std` to preserve the feature contract.
`full` selects `std` and all optional capabilities. `full` and any other
configuration enabling `std` require a target with a standard library.
Selecting an allocating capability explicitly forwards `qtty/alloc` through
Sinum's `alloc`. `serde` additionally forwards `qtty/serde` and enables
Serde's allocation support, with default features disabled.

## Minimum feature and memory contracts

In the table, `N` denotes order or coefficient count, `P` active panels,
`D` the configured split depth, and `E` the number of registered events.
Memory covers built-in scalar and fixed-size state types. The callback and any
custom scalar or state implementation are responsible for their own storage and
numerical validity.

| Capability | Features | Minimum profile | Workspace and limits |
| --- | --- | --- | --- |
| Chebyshev basis, nodes, Clenshaw values and slope | Base | Core | Borrowed coefficient slice and constant recurrence storage. Basis and node arrays need O(N) space. Values are conditioned for the normalized interval. |
| Fixed Chebyshev fitting and barycentric interpolation | `approx` | Core | O(N) fixed input/output. Fitting uses O(N²) work and O(N) cosine calls. `fit_coeffs_into` takes equally sized sample and output slices with constant additional space. Interpolators own fixed node, sample and weight arrays. |
| Dynamic series and fitting | `alloc`, plus `approx` for fitting | Alloc | Owned O(N) coefficients. Fixed, dynamic, caller-buffer and adaptive fitting share the coefficient recurrence. |
| Scalar polynomial roots | `alloc` | Alloc | O(N) work vectors, complex root estimates, and collected roots. Iteration and fallback scan options constrain work. Close or multiple roots remain conditioning-sensitive. |
| Differentiation and integration | Base for normalized transforms and domain slope, `calculus` for definite antiderivative helpers | Core | Borrowed slope evaluation uses constant auxiliary space. Fixed coefficient transforms and prepared antiderivatives need O(N) space. Dynamic transforms require `alloc`. Physical coordinate scaling uses `DifferentiateWith` and `IntegrateWith`. |
| Degree-adaptive approximation | `adaptive` → `approx,alloc` | Alloc | O(N) coefficient storage at maximum selected order and a degree schedule. Tail convergence is heuristic. |
| Remez minimax | `minimax` → `approx,alloc` | Alloc | Allocates the dense solve, alternation points and sampled extrema. Workspace depends on degree and grid. Search and exchange limits bound work. Alternation on the sampled grid gives no global error certificate. |
| Uniform and adaptive piecewise series | `piecewise` → `approx,alloc` | Alloc | Uniform tables own their coefficients. Adaptive bisection uses O(D) stack frames, including fixed-order candidate scratch, and can retain up to 2^D segments with metadata and boundaries. Set depth and order for available memory. |
| Clenshaw–Curtis and Gauss–Chebyshev quadrature | `quadrature` | Core | Fixed order on finite domains with fixed node arrays and, for the cached Clenshaw–Curtis rule, O(N) weights. Gauss–Chebyshev uses its native weight. |
| Gauss–Legendre quadrature | `quadrature` | Core | Two O(N) rule arrays, O(N) temporary samples, bounded Newton construction. Supported orders 1–256. No a posteriori estimator. |
| Adaptive Gauss–Kronrod quadrature | `quadrature` | Core | Reusable `AdaptiveWorkspace<X,R,N>` owns `N` panel slots. Each split adds one slot, with 15 temporary samples per panel evaluation and O(P) work to scan active panels. Evaluations and bisections have separate limits. Capacity exhaustion returns `WorkspaceLimit`. Error estimates are heuristic. |
| Spectral collocation and dense derivative | `spectral-core` | Core | `differentiation_matrix_into` uses caller slices of N and N² elements. Row-major output, constant additional space and O(N²) work. Exact shape is checked before writes. Close nodes can amplify roundoff. |
| Owned dense spectral matrix | `spectral` → `spectral-core,calculus,alloc` | Alloc | O(N²) matrix and O(N) node scratch. Uses the caller-buffer kernel. |
| RK4, DOPRI5, DOP853 and dense output | `ode` | Core | Fixed stage count, independent of total steps. O(size of state and derivative) storage for fixed stage count. Dense segments interpolate accepted steps. Streaming observers own any retained history. |
| Scalar event searches | Base for streaming, `alloc` for collecting | Core / Alloc | Streaming uses constant internal storage and independent discovery, bracket and evaluation controls. Finite sampling can miss narrow events. Allocating wrappers collect O(number of windows). |
| Event-aware adaptive ODE with resets | `ode,alloc` | Alloc | One event slot per registration, fixed integrator stage storage, borrowed handlers and streamed delivery. Reinitialize after jumps. Search limits and possible missed roots follow the hybrid contract. |
| Nonlinear fixed-point solving | `nonlinear` | Core | Fixed number of state/increment temporaries and bounded iterations. User-defined maps supply scratch. Convergence depends on the map; errors preserve last diagnostics. |
| Serde integration | `serde` → `alloc` | Alloc | Dynamic representations allocate; serializer/deserializer chosen by consumer. Derive macros execute on the host. |
| Binary coefficient format | `binary` → `alloc` | Alloc | Owned O(N) bytes or coefficients. Length is checked against the actual byte payload before allocation on either pointer width. FNV-1a checks corruption; it provides no authentication. |

The [caller-owned storage decision](adr/0004-caller-owned-numerical-storage.md) describes the API boundary and compatibility trade-offs.
Core algorithms use fixed-size or borrowed storage and iterative loops.
The adaptive piecewise builder is recursive. Planned methods beyond the
implementations listed here have no declared profile and do not enter this
qualification. Follow the same feature and workspace policies when adding
integrators. See [ODE contracts](ode.md) and the [indexed examples](../examples/README.md)
for numerical preconditions and termination behavior.

## Build and qualification

An equivalent standalone core-only consumer manifest entry is

```toml
[dependencies]
sinum = { path = "../sinum", default-features = false, features = [
  "approx", "calculus", "nonlinear", "quadrature", "ode", "spectral-core"
] }
```

For the allocating profile add `alloc` and any allocating capabilities you
need. Use a target platform allocator when linking an allocating executable.
The repository's isolated probes are reproducible from its root.

```sh
rustup target add --toolchain 1.97.1 thumbv7em-none-eabihf riscv32imac-unknown-none-elf
qualification/firmware/check.sh profiles
qualification/firmware/check.sh link
qualification/firmware/check.sh run
cargo +1.97.1 run --locked --no-default-features \
  --features approx,quadrature,nonlinear,ode,spectral-core --example 35_portable_kernels
```

`run` requires GNU `timeout` and `qemu-system-arm` plus `qemu-system-riscv32`.
The two firmware links use a minimal board entry point, a panic status, no
global allocator, and semihosting solely to report the result. The host runner
compares the same kernels across core-only, allocation-enabled and std
feature graphs. Its allocating variants also execute an owned fit.

The analytical workload tests a Chebyshev polynomial, the integral of a
quartic under Gauss–Legendre quadrature, the typed integral of a speed
profile under Gauss–Kronrod, a contraction with a known fixed point, the
cubic solution of a non-autonomous ODE, and the Lobatto derivative of a
cubic. The low-order direct tests use absolute tolerances of 2e-14 in the
respective output units, allowing roughly 90 binary64 spacings at one for
roundoff from the short arithmetic recurrences. The dense derivative uses
6e-14 to allow cancellation in the endpoint row. The length-valued contraction
uses 2e-12 m because the residual tolerance is 1e-12 m and the inverse of
`1 - 0.5` is two. These checks cover the sampled workload and its stated
analytic references.

For a resolved target graph without host proc-macro dependencies, run

```sh
cd qualification/firmware
cargo +1.97.1 tree --locked --target thumbv7em-none-eabihf -e normal,features,no-proc-macro
cargo +1.97.1 tree --locked --target riscv32imac-unknown-none-elf \
  --features portable-alloc -e normal,features,no-proc-macro
```

Core target dependencies are Qtty 0.9 and Qtty Core with typed cross-unit
operations, `libm`, and `typenum`. Qtty Derive and the Serde derive
toolchain run on the host. Sinum uses Qtty's portable transcendental
traits for no-std cosine and other operations as needed. The dependency
graph with allocation enabled adds the requested Serde runtime and derives.

Existing CI runs host and target compilation, isolated core links, and
profile parity. Reusable target qualification is tracked in
[Siderust/DevOps#23](https://github.com/Siderust/DevOps/issues/23).
The local probe also supports QEMU execution. Physical hardware, maximum
stack and heap requirements, target execution time, and device-specific
budgets remain unqualified. The links use QEMU board memory maps. Use the
application's own runtime and linker layout for physical boards.

## Observed target evidence

| Target | Toolchain | Core library / link | Core execution | Allocation-enabled library |
| --- | --- | --- | --- | --- |
| `thumbv7em-none-eabihf`, Cortex-M4 | Rust 1.97.1 | Compiled and linked | QEMU 11.0.3, `mps2-an386`, passed | Compiled |
| `riscv32imac-unknown-none-elf`, RV32 | Rust 1.97.1 | Compiled and linked | QEMU 11.0.3, `virt`, passed | Compiled |
| `xtensa-esp32-none-elf`, ESP32 | Espressif Rust 1.97.0-nightly (8ea53bcd7), `-Z build-std=core` | Library compilation only | Pending | Pending |
| `riscv32imc-unknown-none-elf`, ESP32-C3-compatible ISA | Rust 1.97.1 | Library compilation only | Pending | Pending |

The ESP32 checks build library artifacts with the feature set from the
standalone manifest above. They exercise the named instruction set and target
ABI. Chip-specific firmware linking requires board startup and a vendor
memory map.

```sh
cargo +esp -Z build-std=core build --locked --lib --target xtensa-esp32-none-elf \
  --no-default-features --features approx,calculus,quadrature,ode,nonlinear,spectral-core
rustup target add --toolchain 1.97.1 riscv32imc-unknown-none-elf
cargo +1.97.1 build --locked --lib --target riscv32imc-unknown-none-elf \
  --no-default-features --features approx,calculus,quadrature,ode,nonlinear,spectral-core
```

The release smoke ELF measurements below use x86-64 Ubuntu with the pinned
Rust toolchain, LLVM 22.1.6, LTO, one codegen unit, and panic abort. Run
`size -A`, `readelf -l`, and `wc -c` on each ELF under
`qualification/firmware/target/<target>/release/`.

| ELF | Loadable image bytes | Static writable bytes | ELF file bytes |
| --- | ---: | ---: | ---: |
| Cortex-M4 | 32,264 | 0 | 103,824 |
| RV32 | 31,928 | 0 | 64,624 |

Loadable image bytes come from the ELF load segments, with no board image or
partition packaging. Static writable bytes cover initialized and zeroed
sections. The executable has no global allocator. Stack high-water, physical
flash partitions, and timing are outside these measurements. Determine
workspace size for the chosen types and target with `core::mem::size_of`;
for example the five-node spectral workload supplies 30 binary64 entries
(240 bytes) across its node and matrix buffers.

DevOps v0.2.0 has no shared bare-metal qualification workflow. Sinum runs
the checks above with its local firmware fixture. Shared workflow support is
tracked in [Siderust/DevOps#23](https://github.com/Siderust/DevOps/issues/23).
