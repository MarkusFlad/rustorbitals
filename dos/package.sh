#!/bin/sh
# Packs the built DOS edition (dos/build.sh) as orbitals-dos.zip (ORBITALS.COM,
# ORBITALS.BIN, README.TXT and a DOSBox configuration) into OUTDIR.
#   dos/package.sh OUTDIR
set -e
OUT=$(realpath -m "$1")
cd "$(dirname "$0")"
mkdir -p "$OUT"
TMP=$(mktemp -d)
cp out/ORBITALS.COM out/ORBITALS.BIN web/dosbox.conf "$TMP"/
sed 's/$/\r/' README.TXT > "$TMP"/README.TXT
rm -f "$OUT"/orbitals-dos.zip
(cd "$TMP" && zip -q -9 "$OUT"/orbitals-dos.zip ORBITALS.COM ORBITALS.BIN README.TXT dosbox.conf)
rm -rf "$TMP"
ls -l "$OUT"
