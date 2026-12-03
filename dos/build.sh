#!/bin/sh
# Builds the DOS edition into dos/out: ORBITALS.COM (loader, stub.asm) and ORBITALS.BIN
# (32-bit image: entry.asm, rt.asm and the Rust code as a static library for i586).
# Needs the Rust target i586-unknown-linux-gnu (rustup target add i586-unknown-linux-gnu),
# nasm and ld.lld.
#   dos/build.sh            build
#   dos/build.sh selftest   also build dos/out/selftest (32-bit Linux harness without
#                           hardware, from selftest.c; needs gcc with -m32 support)
set -e
cd "$(dirname "$0")"
OUT=out
mkdir -p $OUT
# Pentium instruction set and absolute addresses: see .cargo/config.toml
cargo build --release --lib --target i586-unknown-linux-gnu
LIB=target/i586-unknown-linux-gnu/release/liborbitals_dos.a
nasm -f elf32 entry.asm -o $OUT/entry.o
nasm -f elf32 rt.asm -o $OUT/rt.o
ld.lld -m elf_i386 -T link.ld --oformat binary --gc-sections \
    $OUT/entry.o $OUT/rt.o $LIB -o $OUT/ORBITALS.BIN -Map $OUT/orbitals.map
nasm -f bin stub.asm -o $OUT/ORBITALS.COM
if [ "$1" = selftest ]; then
    gcc -m32 -O2 -o $OUT/selftest selftest.c $LIB -lm
fi
# large statics must stay in .bss (zero-initialised), not in the file
if [ $(stat -c %s $OUT/ORBITALS.BIN) -gt 2097152 ]; then
    echo "ORBITALS.BIN is larger than 2 MB: is a large static no longer zero-initialised?" >&2
    exit 1
fi
ls -l $OUT/ORBITALS.COM $OUT/ORBITALS.BIN
