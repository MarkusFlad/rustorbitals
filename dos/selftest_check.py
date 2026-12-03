#!/usr/bin/env python3
"""Runs the DOS self-test harness (dos/out/selftest), converts its pictures to PNG
(doubled to 640x400) and checks that every picture shows a molecule: enough pixels
in the picture area must be brighter than the (dithered, dark) background.

    python3 dos/selftest_check.py SELFTEST OUTDIR
"""
import os
import subprocess
import sys

from PIL import Image

exe, out = sys.argv[1], sys.argv[2]
os.makedirs(out, exist_ok=True)
subprocess.run([exe, out], check=True)
bad = []
names = sorted(f[:-4] for f in os.listdir(out) if f.endswith(".ppm"))
for name in names:
    im = Image.open(os.path.join(out, name + ".ppm")).convert("RGB")
    area = im.crop((0, 20, 320, 180))
    lit = sum(1 for y in range(area.height) for x in range(area.width) if sum(area.getpixel((x, y))) > 240)
    print(f"{name}: {lit} pixels of molecule")
    if lit < 500:
        bad.append(name)
    im.resize((640, 400), Image.NEAREST).save(os.path.join(out, name + ".png"))
    os.remove(os.path.join(out, name + ".ppm"))
if len(names) != 17 or bad:
    sys.exit(f"pictures: {len(names)}, empty: {bad}")
