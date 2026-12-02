#!/usr/bin/env python3
"""Regenerate the README screenshots from the native renderer.

Runs `cargo run --release --bin preview` into a temporary directory and
converts the selected frames to PNG in docs/screenshots/.
Needs Pillow (pip install pillow).
Usage: python3 tools/screenshots.py
"""

import pathlib
import subprocess
import sys
import tempfile

from PIL import Image

ROOT = pathlib.Path(__file__).resolve().parent.parent
OUT = ROOT / "docs" / "screenshots"
SIZE = 360

# frame name from src/bin/preview.rs -> file name in docs/screenshots
SELECTION = [
    "H2_density",
    "H2_difference",
    "H2O_homo",
    "NH3_homo",
    "CH4_density",
    "C2H4_homo",
    "H2CO_difference",
    "C6H6_density",
    "C6H6_homo",
    "H2SO4_density",
    "H2SO4_difference",
    "H2SO4_homo",
    "C3H6_difference",
    "B2H6_difference",
    "H2O_dimer_difference",
    "C8H8_density",
    "C4H4S_homo",
    "Glycine_density",
]


def main() -> int:
    OUT.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory() as tmp:
        subprocess.run(
            ["cargo", "run", "--release", "--quiet", "--bin", "preview", tmp],
            cwd=ROOT,
            check=True,
        )
        for name in SELECTION:
            img = Image.open(pathlib.Path(tmp) / f"{name}.ppm")
            img = img.resize((SIZE, SIZE), Image.LANCZOS)
            target = OUT / f"{name.lower()}.png"
            img.save(target, optimize=True)
            print(f"{target.relative_to(ROOT)}  {target.stat().st_size // 1024} KiB")
    return 0


if __name__ == "__main__":
    sys.exit(main())
