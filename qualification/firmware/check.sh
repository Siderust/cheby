#!/usr/bin/env bash
# Run from any directory. Install the two rustup targets before linking.
set -euo pipefail
cd "$(dirname "${BASH_SOURCE[0]}")"
toolchain=${SINUM_RUST_TOOLCHAIN:-1.97.1}
cargo_cmd=(cargo "+$toolchain")
case "${1:-}" in
  profiles)
    # Isolated consumer features, with neither root dev-dependencies nor
    # another workspace member to unify them. The program also independently
    # asserts all six analytical references before printing its results.
    core=$("${cargo_cmd[@]}" run --quiet --locked --release)
    alloc=$("${cargo_cmd[@]}" run --quiet --locked --release --features portable-alloc)
    host=$("${cargo_cmd[@]}" run --quiet --locked --release --features host,portable-alloc)
    python3 - "$core" "$alloc" "$host" <<'PY'
import ast
import math
import sys

core, alloc, host = map(ast.literal_eval, sys.argv[1:])
assert len(core) == len(alloc) == len(host) == 6
for profile, results in (("core", core), ("no_std + alloc", alloc), ("std", host)):
    print(profile, results)
    for result, reference, tolerance in zip(results, host, [2e-14] * 3 + [2e-12, 2e-14, 6e-14]):
        assert math.isclose(result, reference, rel_tol=0.0, abs_tol=tolerance)
PY
    ;;
  link|run)
    export CARGO_TARGET_DIR="${CARGO_TARGET_DIR:-$PWD/target}"
    arm=thumbv7em-none-eabihf
    riscv=riscv32imac-unknown-none-elf
    for target in "$arm" "$riscv"; do
        script=riscv.x
        if [[ "$target" == "$arm" ]]; then script=cortex-m.x; fi
        RUSTFLAGS="-L $PWD -C link-arg=-T$script" "${cargo_cmd[@]}" build --locked --release --target "$target"
        graph=$("${cargo_cmd[@]}" tree --locked --target "$target" -e normal,features,no-proc-macro)
        forbidden='qtty(-core)? feature "(std|alloc)"|serde v[0-9]'
        if [[ "$graph" =~ $forbidden ]]; then
            printf '%s\n' "$graph" >&2
            exit 1
        fi
        graph=$("${cargo_cmd[@]}" tree --locked --target "$target" --features portable-alloc -e normal,features,no-proc-macro)
        forbidden='qtty(-core)? feature "std"|serde(-core)? feature "std"'
        if [[ "$graph" =~ $forbidden ]]; then
            printf '%s\n' "$graph" >&2
            exit 1
        fi
        "${cargo_cmd[@]}" build --lib --locked --target "$target" --features portable-alloc
    done
    if [[ "$1" == run ]]; then
        timeout 30s "${SINUM_QEMU_ARM:-qemu-system-arm}" -M mps2-an386 -nographic \
          -semihosting-config enable=on,target=native -kernel "$CARGO_TARGET_DIR/$arm/release/sinum-firmware-smoke"
        echo "Cortex-M4 workload passed under QEMU"
        timeout 30s "${SINUM_QEMU_RISCV:-qemu-system-riscv32}" -M virt -bios none -nographic \
          -semihosting-config enable=on,target=native -kernel "$CARGO_TARGET_DIR/$riscv/release/sinum-firmware-smoke"
        echo "RV32 workload passed under QEMU"
    fi
    ;;
  *) echo "Usage: $0 {profiles|link|run}" >&2; exit 2 ;;
esac
