#!/bin/sh
# Build both WebAssembly modules and copy them next to index.html:
#   rustorbitals.wasm       – plain build, runs everywhere
#   rustorbitals_simd.wasm  – same code with 128-bit SIMD (simd128); the page
#                             loads it when the browser supports SIMD
# One-time setup: rustup target add wasm32-unknown-unknown
set -e
cd "$(dirname "$0")"
cargo rustc --release --lib --target wasm32-unknown-unknown --crate-type cdylib
cp target/wasm32-unknown-unknown/release/rustorbitals.wasm www/
RUSTFLAGS="-C target-feature=+simd128" \
  cargo rustc --release --lib --target wasm32-unknown-unknown --crate-type cdylib --target-dir target/simd
cp target/simd/wasm32-unknown-unknown/release/rustorbitals.wasm www/rustorbitals_simd.wasm
echo "Done. Serve the www directory, e.g.: python3 -m http.server -d www 8000"
