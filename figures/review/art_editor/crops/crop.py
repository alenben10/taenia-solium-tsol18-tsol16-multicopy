#!/usr/bin/env python3
"""Crop helper of the art-editor review. Reads figure PNGs (300 dpi), writes crops only below this directory.
usage: crop.py FIG x0 y0 x1 y1 OUT [scale]   (coordinates in mm from the top-left corner of the figure)
"""
import sys, os
from PIL import Image
HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", "..", ".."))
def find(fig):
    for d in ("final", "draft", "graphical_abstract"):
        p = os.path.join(ROOT, d, fig + ".png")
        if os.path.exists(p):
            return p
    raise SystemExit("no " + fig)
def crop(fig, x0, y0, x1, y1, out, scale=1.0):
    im = Image.open(find(fig)).convert("RGB")
    k = 300 / 25.4
    box = tuple(int(round(v * k)) for v in (x0, y0, x1, y1))
    c = im.crop(box)
    if scale != 1.0:
        c = c.resize((int(c.width * scale), int(c.height * scale)), Image.LANCZOS)
    c.save(os.path.join(HERE, out))
    return c.size
if __name__ == "__main__":
    a = sys.argv
    print(crop(a[1], *map(float, a[2:6]), a[6], float(a[7]) if len(a) > 7 else 1.0))
