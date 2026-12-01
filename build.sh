#!/bin/sh
# Build the WebAssembly module and copy it next to index.html.
# One-time setup: rustup target add wasm32-unknown-unknown
set -e
cd "$(dirname "$0")"
cargo build --release --lib --target wasm32-unknown-unknown
cp target/wasm32-unknown-unknown/release/rustorbitals.wasm www/
echo "Done. Serve the www directory, e.g.: python3 -m http.server -d www 8000"
