#!/usr/bin/env python3
"""`s_boundary_grid`: annotated gene models called OAF over the floor x margin grid of the family rule.

One small multiple per gene set (19, canonical species order): gene models called OAF against the score floor of the
rule; ink line = margin 10 bits (the margin used in this study), n300 range = minimum to maximum over margins 0-20
bits; the core range of floors shaded; the rule used in this study (floor 32 bits, margin 10 bits) ringed. Every
count axis starts at 0 (A-056); x tick labels only under the lowest panel of each column; the key stands in the
empty twentieth cell (A-057).

Reads only registry inputs (figio). Run: cd workflow/18_figures && FIG_DRAFT=1 nice -n 10 python -B figS_boundary_grid.py
"""
import sys

from pathlib import Path  # noqa: E402
HERE = Path(__file__).resolve().parent  # workflow/18_figures (CONTRIBUTING 6.1: no machine path)
sys.path.insert(0, str(HERE))
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from matplotlib.gridspec import GridSpec  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402
from matplotlib.patches import Rectangle  # noqa: E402
from matplotlib.ticker import MaxNLocator, NullLocator  # noqa: E402

import figio  # noqa: E402
import figstyle as fs  # noqa: E402
from figstyle import semantics as S  # noqa: E402

FIG_KEY = "s_boundary_grid"
FIG_ID = figio.product_id(FIG_KEY)
FIG = FIG_ID
KEY = "s_boundary_grid"
HEIGHT_MM = 165
QUAL = {"tsol_wbps": "WBPS19", "tsol_gb": "GenBank", "hdim": "GCA", "hdim_wbps": "WBPS19"}
NROW, NCOL = 5, 4
# grid geometry (mm): left edge of the first column, right margin, top, bottom, gaps
G_LEFT, G_RIGHT, G_TOP, G_BOTTOM, G_WSPACE, G_HSPACE = 17.0, 3.0, 7.0, 17.0, 9.0, 9.5
RING = fs.MS_OPEN + 2.5


def data():
    g = figio.load("boundary_grid")
    fp = g[g.frozen_point.astype(str) == "True"]
    floor0, margin0 = float(fp.floor_bits.unique()[0]), float(fp.margin_bits.unique()[0])
    core = g[g.core_band.astype(str) == "True"]
    core_floor = (float(core.floor_bits.min()), float(core.floor_bits.max()))
    tags = list(g.tag.drop_duplicates())
    order = {k: i for i, k in enumerate(fs.SPECIES_ORDER)}
    sub = {"tsol_wbps": 0, "tsol_gb": 1, "hdim": 0, "hdim_wbps": 1}
    tags.sort(key=lambda t: (order[S.species_entry(t).key], sub.get(t, 0)))
    assert len(tags) == NROW * NCOL - 1, len(tags)
    frozen = fp.set_index("tag").n_OAF_genes.astype(int).to_dict()
    assert (fp.delta_genes_vs_frozen == 0).all()          # the rule used reproduces the frozen counts
    rows = []
    for t in tags:
        d = g[g.tag == t]
        for fl, x in d.groupby("floor_bits"):
            m10 = x[x.margin_bits == margin0].n_OAF_genes.iloc[0]
            rows.append(dict(panel="A", tag=t, species=S.species_entry(t).full, gene_set=QUAL.get(t, ""),
                             floor_bits=float(fl), n_OAF_genes_margin_used=int(m10),
                             n_OAF_genes_min_over_margins=int(x.n_OAF_genes.min()),
                             n_OAF_genes_max_over_margins=int(x.n_OAF_genes.max()), count_rule_used=frozen[t]))
    a = pd.DataFrame(rows)
    meta = pd.DataFrame([dict(panel="A", feature="rule used in this study", floor_bits=floor0, margin_bits=margin0),
                         dict(panel="A", feature="core range of floors", floor_bits=core_floor[0],
                              floor_bits_hi=core_floor[1]),
                         dict(panel="A", feature="margins of the grid", margin_bits=float(g.margin_bits.min()),
                              margin_bits_hi=float(g.margin_bits.max()))])
    return a, tags, frozen, floor0, margin0, core_floor, (float(g.margin_bits.min()), float(g.margin_bits.max())), meta


def draw(ax, d, f0, floor0, core_floor, floors):
    fs.band(ax, core_floor[0], core_floor[1], None, orient="v")
    ax.fill_between(d.floor_bits, d.n_OAF_genes_min_over_margins, d.n_OAF_genes_max_over_margins,
                    facecolor=fs.N300, edgecolor="none", linewidth=0, zorder=1)
    ax.plot(d.floor_bits, d.n_OAF_genes_margin_used, color=fs.INK, linewidth=fs.LW_DATA, zorder=3, clip_on=False)
    fs.dots(ax, d.floor_bits, d.n_OAF_genes_margin_used, colour=fs.INK, size=fs.MS_DENSE, zorder=4, clip_on=False)
    fs.dots(ax, [floor0], [f0], colour=fs.INK, filled=False, size=RING, zorder=5, clip_on=False)
    ax.spines["bottom"].set_position(("outward", 4.0))     # zero values stand clear of the x axis
    ax.set_xlim(floors[0] - 1.5, floors[-1] + 1.5)
    top = max(10, int(d.n_OAF_genes_max_over_margins.max()))
    ax.set_ylim(0, top * 1.12)
    ax.yaxis.set_major_locator(MaxNLocator(nbins=3, integer=True, steps=[1, 2, 5, 10]))
    ax.yaxis.set_minor_locator(NullLocator())
    ax.set_xticks([30, 40, 50])
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)
    fs.compact(ax, "small multiples: one gene set per panel (19), shared x axis, every count axis from 0")


def handles(core_floor, floor0, margin0, margins):
    return [Line2D([], [], color=fs.INK, linewidth=fs.LW_DATA, marker="o", markersize=fs.shape_size("o", fs.MS_DENSE),
                   markerfacecolor=fs.INK, markeredgecolor=fs.WHITE, markeredgewidth=0.5,
                   label=f"margin {fs.num(margin0)} bits"),
            Rectangle((0, 0), 1, 1, facecolor=fs.N300, edgecolor="none", linewidth=0,
                      label=f"range over margins\n{fs.rng_text(*margins)} bits"),
            Rectangle((0, 0), 1, 1, facecolor=fs.N100, edgecolor="none", linewidth=0,
                      label=f"core range of floors,\n{fs.rng_text(*core_floor)} bits"),
            Line2D([], [], linestyle="none", marker="o", markersize=fs.shape_size("o", RING, False),
                   markerfacecolor=fs.WHITE, markeredgecolor=fs.INK, markeredgewidth=0.75,
                   label=f"rule used in this study:\nfloor {fs.num(floor0)} bits, margin {fs.num(margin0)} bits")]


def main():
    fs.use()
    a, tags, frozen, floor0, margin0, core_floor, margins, meta = data()
    out = figio.outdir()
    fig, _ = fs.figure(fs.W2, HEIGHT_MM, rows=0)
    fig.set_layout_engine("none")              # a fixed grid: the key fills the twentieth cell
    W, H = 170.0, float(HEIGHT_MM)
    gs = GridSpec(NROW, NCOL, figure=fig, left=G_LEFT / W, right=1 - G_RIGHT / W, top=1 - G_TOP / H,
                  bottom=G_BOTTOM / H, wspace=G_WSPACE / ((W - G_LEFT - G_RIGHT - 3 * G_WSPACE) / NCOL),
                  hspace=G_HSPACE / ((H - G_TOP - G_BOTTOM - 4 * G_HSPACE) / NROW))
    floors = sorted(a.floor_bits.unique())
    axes = []
    for i, t in enumerate(tags):
        r, c = divmod(i, NCOL)
        ax = fig.add_subplot(gs[r, c])
        draw(ax, a[a.tag == t].sort_values("floor_bits"), frozen[t], floor0, core_floor, floors)
        lowest = (r == NROW - 1) or (r == NROW - 2 and c == NCOL - 1)     # nothing under it
        ax.tick_params(axis="x", labelbottom=lowest)
        sp = S.species_entry(t)
        head = fs.species(t, bold=sp.focal, qualifier=QUAL.get(t))
        if t == "hdim_wbps":            # the last column is narrow for this name: qualifier on a second line
            head = fs.species(t) + "\n(" + QUAL[t] + ")"
        h = fs.row_heading(ax, head)
        h.set_fontweight("normal")
        h.set_linespacing(1.05)
        axes.append(ax)
    key_cell = fig.add_subfigure(gs[NROW - 1, NCOL - 1])
    fs.legend(key_cell, handles(core_floor, floor0, margin0, margins), where="lower center", ncol=1)
    fig.supxlabel("Score floor of the rule, bit score (bits)", y=4.0 / H, va="bottom")
    fig.supylabel("Annotated gene models called OAF", x=2.0 / W, ha="left")
    for ax in axes[:1]:
        w, h = fs.axes_size_mm(ax)
        print(f"small multiple: {w:.1f} x {h:.1f} mm", file=sys.stderr)
    plotted = pd.concat([a, meta], ignore_index=True)
    fs.save(fig, FIG, data=plotted, outdir=out, colour_scale="FAMILY")
    figio.report(FIG)


if __name__ == "__main__":
    figio.main_guard(main, FIG)
