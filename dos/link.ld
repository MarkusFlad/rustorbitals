/* ORBITALS.BIN: a flat image linked at offset 0 (the segments' base is the load address).
   The header (entry.asm) must come first; bss and stack follow the file contents, then
   the heap up to the end of the extended memory block (see dos/src/dos.rs). */
ENTRY(_image_start)
SECTIONS
{
    . = 0;
    .text : { KEEP(*(.text.header)) *(.text .text.*) }
    .rodata : { *(.rodata .rodata.*) *(.gcc_except_table .gcc_except_table.*) }
    .data : { *(.data .data.*) *(.got) *(.got.plt) }
    __file_end = .;
    .bss (NOLOAD) : ALIGN(16) { __bss_start = .; *(.bss .bss.* COMMON) __bss_end = .; }
    .stack (NOLOAD) : ALIGN(16) { . += 0x100000; stack_top = .; }
    __image_end = ALIGN(4096);
    /DISCARD/ : { *(.eh_frame*) *(.comment) *(.note*) }
}
