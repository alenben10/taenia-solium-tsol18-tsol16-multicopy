#!/usr/bin/env python3
"""`design`: the collapse schematic (one panel, no letter; 170 x 50 mm). Declutter round (DECLUTTER.md): the
species x evidence matrix and the material listing of the former panels B and C moved whole to `s_material`
(figS_material.py) with their data logic and the Table 1 assertions.

The schematic is drawn from the hand-written specification table fig1_concept_spec (coordinates in mm of the drawing;
not a result): n near-identical copies of a unit on separate stretches of genome, drawn without order or orientation
(one copy with a difference mark; dots: more copies), converging on one locus of the assembly; reads mapped on that
locus reach n x single-copy depth (dashed line: single-copy depth), carry the difference on a minority of reads, and
one read joins the unit end to its start (joined head to tail). Six labels: three row heads and three annotations.
draw_concept() and mm_axes() are also used by graphical_abstract.py (the same drawing function).

Run from workflow/18_figures:  FIG_DRAFT=1 nice -n 10 python -B fig1_design.py
"""
from __future__ import annotations

import re
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent          # workflow/18_figures (no machine path)
sys.path.insert(0, str(HERE))
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from matplotlib.patches import FancyArrowPatch, Rectangle  # noqa: E402

import figio  # noqa: E402
import figstyle as fs  # noqa: E402
from figstyle import budget as FB  # noqa: E402

FIG_KEY = "design"
FIG_ID = figio.product_id(FIG_KEY)
INK, N700, N500, N300, N200, N100, WHITE = fs.INK, fs.N700, fs.N500, fs.N300, fs.N200, fs.N100, fs.WHITE
W_MM, H_MM = 170.0, 50.0


def mm_axes(fig, x0, y0_top, x1, y1_top, *, ylim_down=True):
    """an axes placed in page mm (x from the left, y from the top) whose data units are mm of that box (x to the
    right, y downward)"""
    ax = fig.add_axes([x0 / W_MM_of(fig), 1 - y1_top / H_MM_of(fig), (x1 - x0) / W_MM_of(fig),
                       (y1_top - y0_top) / H_MM_of(fig)])
    ax.set_xlim(0, x1 - x0)
    ax.set_ylim(y1_top - y0_top, 0) if ylim_down else ax.set_ylim(0, y1_top - y0_top)
    return ax


def W_MM_of(fig):
    return fig.get_figwidth() * 25.4


def H_MM_of(fig):
    return fig.get_figheight() * 25.4


def resolve_label(s: str) -> str:
    """spec labels: '\\n' line breaks, {gene:NAME} italic gene names, {ref:key} cross-references (FIGURE_SET_FINAL)"""
    s = str(s).replace("\\n", "\n")
    s = re.sub(r"\{gene:([^}]+)\}", lambda m: fs.gene(m.group(1)), s)
    s = re.sub(r"\{ref:([^}]+)\}", lambda m: fs.text.ref(m.group(1)), s)
    return s


def _box(ax, x0, x1, y, h, zorder=3):
    ax.add_patch(Rectangle((x0, y - h / 2), x1 - x0, h, facecolor=N300, edgecolor=INK, linewidth=fs.LW_AXIS,
                           zorder=zorder))


def _converge(ax, x0, y0, x1, y1):
    ax.add_patch(FancyArrowPatch((x0, y0), (x1, y1), arrowstyle="-|>,head_length=2.6,head_width=1.4",
                                 color=INK, linewidth=fs.LW_AXIS, shrinkA=0, shrinkB=0, mutation_scale=1,
                                 joinstyle="miter", zorder=3))


def draw_concept(ax, spec: pd.DataFrame) -> list[dict]:
    """the schematic from its specification table (mm of the axes, y downward); returns the drawn elements"""
    spec = spec.copy()
    for c in ("x0", "x1", "y", "h"):
        spec[c] = spec[c].astype(float)
    ax.axis("off")
    tick_h = 1.0                                     # height of a difference mark on a read (mm)
    for r in spec.itertuples():
        k = r.kind
        lab = resolve_label(r.label) if str(r.label) else ""
        if k in ("segment", "flank"):
            ax.plot([r.x0, r.x1], [r.y, r.y], color=INK, linewidth=fs.LW_CTX, solid_capstyle="butt", zorder=2)
        elif k in ("copy", "locus"):
            _box(ax, r.x0, r.x1, r.y, r.h)
        elif k == "variant":
            ax.plot([r.x0, r.x0], [r.y - r.h / 2, r.y + r.h / 2], color=INK, linewidth=fs.LW_EMPH,
                    solid_capstyle="butt", zorder=4)
        elif k == "ellipsis":
            for dx in (-1.6, 0.0, 1.6):
                fs.dots(ax, [(r.x0 + r.x1) / 2 + dx], [r.y], colour=INK, size=2.5)
        elif k == "bracket":
            ax.plot([r.x0, r.x0, r.x1, r.x1], [r.y + 0.9, r.y, r.y, r.y + 0.9], color=INK, linewidth=fs.LW_AXIS,
                    solid_joinstyle="miter", zorder=2)
            ax.text((r.x0 + r.x1) / 2, r.y - 0.5, lab, ha="center", va="bottom")
        elif k == "converge":
            _converge(ax, r.x0, r.y, r.x1, r.y + r.h)
        elif k == "depth":
            ax.add_patch(Rectangle((r.x0, r.y - r.h), r.x1 - r.x0, r.h, facecolor=N200, edgecolor="none",
                                   linewidth=0, zorder=1))
        elif k in ("reference", "reference2"):
            ax.plot([r.x0, r.x1], [r.y, r.y], color=N500, linewidth=fs.LW_AXIS,
                    linestyle=(0, (4, 2)) if k == "reference" else (0, (1, 1.5)), zorder=1.6)
            ax.text(r.x1 + 1.2, r.y, lab, ha="left", va="center", color=N700)
        elif k == "read":
            ax.plot([r.x0, r.x1], [r.y, r.y], color=N500, linewidth=fs.LW_CTX, solid_capstyle="butt", zorder=2)
        elif k == "read_variant":
            ax.plot([r.x0, r.x0], [r.y - tick_h / 2, r.y + tick_h / 2], color=INK, linewidth=fs.LW_EMPH,
                    solid_capstyle="butt", zorder=4)
        elif k == "split_read":
            ax.plot([r.x0, r.x1], [r.y, r.y], color=INK, linewidth=fs.LW_DATA, solid_capstyle="butt", zorder=3)
        elif k == "junction_arc":
            a, b = r.x0, r.x1                         # from the end of the unit back to its start
            t = np.linspace(0, np.pi, 60)
            xs = (a + b) / 2 + (a - b) / 2 * np.cos(t)
            ys = r.y + r.h * np.sin(t)
            ax.plot(xs, ys, color=INK, linewidth=fs.LW_CTX, zorder=3)
            ax.text(min(a, b) - 1.5, r.y + r.h * 0.5, lab, ha="right", va="center", linespacing=1.05)
        elif k == "key":
            ax.plot([r.x0, r.x0], [r.y - tick_h / 2, r.y + tick_h / 2], color=INK, linewidth=fs.LW_EMPH,
                    solid_capstyle="butt")
            ax.text(r.x0 + 1.2, r.y, lab, ha="left", va="center")
        elif k == "annotation":
            ax.text(r.x0, r.y, lab, ha="left", va="center", linespacing=1.05)
        elif k == "head":
            ax.text(r.x0, r.y, lab, ha="right", va="center", fontweight="bold", linespacing=1.05)
        elif k == "title":
            ax.text(r.x0, r.y, lab, ha="left", va="center", fontweight="bold")
        else:
            raise ValueError(f"unknown element kind {k!r} in the concept specification")
    # outline of the depth step (one step line over the depth segments)
    dep = spec[spec.kind == "depth"].sort_values("x0")
    if len(dep):
        xs, ys = [], []
        for r in dep.itertuples():
            xs += [r.x0, r.x1]
            ys += [r.y - r.h, r.y - r.h]
        ax.plot(xs, ys, color=INK, linewidth=fs.LW_AXIS, solid_joinstyle="miter", zorder=1.7)
        base = float(dep.y.iloc[0])
        ax.plot([dep.x0.min(), dep.x1.max()], [base, base], color=INK, linewidth=fs.LW_HAIR, zorder=1.7)
    return spec.to_dict("records")



# ================================================================================================== main
def main():
    fs.use()
    spec = figio.load("fig1_concept_spec", keep_default_na=False)
    out = figio.outdir()
    fig, _ = fs.figure(fs.W2, int(H_MM), rows=0)
    fig.set_layout_engine("none")
    ax = mm_axes(fig, 0.0, 0.0, W_MM, H_MM)
    drawn = draw_concept(ax, spec)
    fs.compact(ax, "schematic")
    for t in ax.texts:                       # the three row heads name the tracks (category labels)
        if t.get_fontweight() == "bold":
            FB.category_label(t)
    plotted = pd.DataFrame(drawn).assign(panel="schematic")
    fs.save(fig, FIG_ID, data=plotted, outdir=out, colour_scale="none")
    figio.report(FIG_ID)


if __name__ == "__main__":
    figio.main_guard(main, FIG_ID)
