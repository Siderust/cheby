#![cfg_attr(target_os = "none", no_std, no_main)]

#[path = "../../../examples/support/portable_workload.rs"]
mod portable_workload;

#[cfg(not(target_os = "none"))]
fn main() {
    #[cfg(feature = "alloc")]
    sinum_firmware_smoke::check_alloc();
    println!("{:?}", portable_workload::run(core::hint::black_box(1.0)));
}

#[cfg(target_os = "none")]
mod firmware {
    use core::arch::{asm, global_asm};

    #[cfg(target_arch = "arm")]
    global_asm!(
        ".section .vectors, \"a\"",
        ".word _stack_top",
        ".word _start",
        ".text",
        ".thumb_func",
        ".global _start",
        "_start:",
        // Enable the Cortex-M4 FPU before running hard-float Rust code.
        "ldr r0, =0xe000ed88",
        "ldr r1, [r0]",
        "orr r1, r1, #(0xf << 20)",
        "str r1, [r0]",
        "dsb",
        "isb",
        "b {run}",
        run = sym run,
    );

    #[cfg(target_arch = "riscv32")]
    global_asm!(
        ".section .text._start",
        ".global _start",
        "_start:",
        "la sp, _stack_top",
        "tail {run}",
        run = sym run,
    );

    extern "C" fn run() -> ! {
        core::hint::black_box(super::portable_workload::run(core::hint::black_box(1.0)));
        exit(0)
    }

    #[panic_handler]
    fn panic(_: &core::panic::PanicInfo<'_>) -> ! {
        exit(1)
    }

    fn exit(status: usize) -> ! {
        // SYS_EXIT_EXTENDED. Both ABIs take a pointer to a two-word block.
        let args = [0x20026_usize, status];
        // SAFETY: the emulator reads the live, aligned block synchronously.
        // This binary is intended for QEMU with semihosting enabled.
        unsafe {
            #[cfg(target_arch = "arm")]
            asm!("bkpt 0xab", inout("r0") 0x20_usize => _, inout("r1") args.as_ptr() => _);
            #[cfg(target_arch = "riscv32")]
            asm!(
                ".option push",
                ".option norvc",
                ".balign 16",
                "slli zero, zero, 0x1f",
                "ebreak",
                "srai zero, zero, 7",
                ".option pop",
                inout("a0") 0x20_usize => _, inout("a1") args.as_ptr() => _,
            );
        }
        loop {
            core::hint::spin_loop();
        }
    }
}
