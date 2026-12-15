/* QEMU mps2-an386 (Cortex-M4) or virt (RV32), selected by target startup. */
ENTRY(_start)
SECTIONS {
  .vectors ORIGIN(IMAGE) : { KEEP(*(.vectors)) } > IMAGE
  .text : { KEEP(*(.text._start)) *(.text .text.*) *(.rodata .rodata.*) } > IMAGE
  .ARM.exidx : { *(.ARM.exidx*) } > IMAGE
  .data : { *(.data .data.* .sdata .sdata.*) } > IMAGE
  .bss (NOLOAD) : { *(.bss .bss.* .sbss .sbss.* COMMON) } > IMAGE
  /DISCARD/ : { *(.eh_frame*) }
}
ASSERT(SIZEOF(.data) == 0 && SIZEOF(.bss) == 0, "smoke startup does not initialize static storage")
