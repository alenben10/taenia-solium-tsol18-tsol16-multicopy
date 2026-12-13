#!/usr/bin/env python3
"""Marker ink before and after the size factor per shape (A-001; STYLE_AMENDMENTS 2).

Rasterises the five library marks of the five interpretable libraries at 2,400 dpi, filled (with the 0.5-pt white
edge) and open (0.75-pt ring), at the old nominal size and through fs.library_style (shape factor), and writes
tests/out/marker_ink.png (the marks at 8x, with the ink relative to the circle under each) and marker_ink.tsv.
Not a figure of the paper (no figstyle export).

    python demo_marker_ink.py
"""
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))

import matplotlib  # noqa: E402

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402

import figstyle as fs  # noqa: E402
from figstyle import semantics as S  # noqa: E402

OUT = HERE / "out"
LIBS = ["SRR646564", "SRR522869", "SRR522868", "SRR524725", "SRR650708"]     # circle first: the reference


def ink(style, dpi=2400):
    f = plt.figure(figsize=(0.3, 0.3), dpi=dpi)
    a = f.add_axes([0, 0, 1, 1])
    a.set_axis_off()
    a.set_xlim(-1, 1)
    a.set_ylim(-1, 1)
    st = {k: v for k, v in style.items() if k != "color"}
    open_ = st["markerfacecolor"] == fs.WHITE
    st.update(markerfacecolor=fs.WHITE if open_ else "#000000", markeredgecolor="#000000" if open_ else fs.WHITE)
    a.plot([0], [0], **st)
    f.canvas.draw()
    x = np.asarray(f.canvas.buffer_rgba())[..., 0].astype(float)
    plt.close(f)
    return ((255 - x) / 255).sum()


def main():
    fs.use()
    OUT.mkdir(exist_ok=True)
    rows = []
    fig, ax = plt.subplots(figsize=(6.5, 3.2), dpi=150)
    ax.set_axis_off()
    for r, (filled, version) in enumerate([(True, "old"), (True, "new"), (False, "old"), (False, "new")]):
        ref = None
        for c, acc in enumerate(LIBS):
            st = S.library_style(acc, filled=filled)
            if version == "old":
                st["markersize"] = fs.MS if filled else fs.MS_OPEN
            v = ink(st)
            ref = ref or v
            rows.append((version, "filled" if filled else "open", S.LIBRARY[acc].marker, st["markersize"], v / ref))
            big = dict(st)
            big["markersize"] = st["markersize"] * 8
            big["markeredgewidth"] = st["markeredgewidth"] * 8
            ax.plot([c], [-r], **{k: v_ for k, v_ in big.items() if k != "color"})
            ax.text(c, -r - 0.38, f"{v / ref:.2f}", ha="center", va="top", fontsize=8)
        ax.text(-0.7, -r, f"{version}\n{'filled' if filled else 'open'}", ha="right", va="center", fontsize=8)
    ax.set_xlim(-1.4, 4.6)
    ax.set_ylim(-3.7, 0.6)
    fig.savefig(OUT / "marker_ink.png")
    plt.close(fig)
    with open(OUT / "marker_ink.tsv", "w") as fh:
        fh.write("version\tfill\tmarker\tmarkersize_pt\tink_relative_to_circle\n")
        for v, f_, m, s_, r_ in rows:
            fh.write(f"{v}\t{f_}\t{m}\t{s_:g}\t{r_:.3f}\n")
    return rows


if __name__ == "__main__":
    for row in main():
        print(*row, sep="\t")
