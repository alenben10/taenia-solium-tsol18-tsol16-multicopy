#!/usr/bin/env python3
"""FigS2: the family boundary as a sensitivity band.

A  small multiples, one per gene set (canonical order): annotated gene models called OAF against the score floor of
   the rule; ink line = margin 10 bits (the frozen margin), n300 range = minimum to maximum over margins 0-20 bits;
   the core band (floors 28-40 bits) shaded; the frozen point (32 bits, 10 bits) ringed. Every panel spans the same
   number of gene models, so flat and moving counts compare directly.
B  successive removal of the unit that sets the join level: join level of the first non-cestode unit and of the
   first non-taeniid cestode unit at each step; boundary band 28-32 bits; rule floor.

Reads only registry inputs (figio). Run: cd workflow/18_figures && nice -n 10 python -B figS2_boundary_band.py
"""
import sys

from pathlib import Path  # noqa: E402
HERE = Path(__file__).resolve().parent  # workflow/18_figures (CONTRIBUTING 6.1: no machine path)
sys.path.insert(0, str(HERE))
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402
from matplotlib.patches import Rectangle  # noqa: E402
from matplotlib.ticker import MaxNLocator, NullLocator  # noqa: E402

import figio  # noqa: E402
import figstyle as fs  # noqa: E402
from figstyle import semantics as S  # noqa: E402

FIG = "FigS2"
SPAN = 16            # gene models spanned by every panel of A (frozen count - 12 ... + 4); a layout constant
QUAL = {"tsol_wbps": "WBPS19", "tsol_gb": "GenBank", "hdim": "GCA", "hdim_wbps": "WBPS19"}


def data_a():
    g = figio.load("boundary_grid")
    rob = figio.load("boundary_member_robustness")
    fp = g[g.frozen_point.astype(str) == "True"]
    floor0, margin0 = float(fp.floor_bits.unique()[0]), float(fp.margin_bits.unique()[0])
    core = g[g.core_band.astype(str) == "True"]
    core_floor = (float(core.floor_bits.min()), float(core.floor_bits.max()))
    core_margin = (float(core.margin_bits.min()), float(core.margin_bits.max()))
    # gene sets in canonical species order; sub-sets of one species in the order of the qualifier table
    tags = list(g.tag.drop_duplicates())
    order = {k: i for i, k in enumerate(fs.SPECIES_ORDER)}
    sub = {"tsol_wbps": 0, "tsol_gb": 1, "hdim": 0, "hdim_wbps": 1}
    tags.sort(key=lambda t: (order[S.species_entry(t).key], sub.get(t, 0)))
    frozen = fp.set_index("tag").n_OAF_genes.astype(int).to_dict()
    # the frozen point must reproduce the frozen counts (delta 0)
    assert (fp.delta_genes_vs_frozen == 0).all()
    rows = []
    for t in tags:
        d = g[g.tag == t]
        for fl, x in d.groupby("floor_bits"):
            m10 = x[x.margin_bits == margin0].n_OAF_genes.iloc[0]
            rows.append(dict(panel="A", tag=t, species=S.species_entry(t).full, gene_set=QUAL.get(t, ""),
                             floor_bits=float(fl), n_OAF_genes_frozen_margin=int(m10),
                             n_OAF_genes_min_over_margins=int(x.n_OAF_genes.min()),
                             n_OAF_genes_max_over_margins=int(x.n_OAF_genes.max()),
                             frozen_count=frozen[t]))
    a = pd.DataFrame(rows)
    robc = rob.groupby(["tag", "robustness_class"]).size().unstack(fill_value=0)
    return a, tags, frozen, floor0, margin0, core_floor, core_margin, robc, g


def draw_a(axes, a, tags, frozen, floor0, core_floor):
    floors = sorted(a.floor_bits.unique())
    for ax, t in zip(axes, tags):
        d = a[a.tag == t].sort_values("floor_bits")
        f0 = frozen[t]
        lo = max(0, f0 - 12)
        fs.band(ax, core_floor[0], core_floor[1], None, orient="v")
        ax.fill_between(d.floor_bits, d.n_OAF_genes_min_over_margins, d.n_OAF_genes_max_over_margins,
                        facecolor=fs.N300, edgecolor="none", linewidth=0, zorder=1, step=None)
        ax.plot(d.floor_bits, d.n_OAF_genes_frozen_margin, color=fs.INK, linewidth=fs.LW_DATA, zorder=3)
        fs.dots(ax, d.floor_bits, d.n_OAF_genes_frozen_margin, colour=fs.INK, size=fs.MS_DENSE, zorder=4)
        fs.dots(ax, [floor0], [f0], colour=fs.INK, filled=False, size=fs.MS_OPEN + 2.5, zorder=5)
        ax.set_xlim(floors[0] - 1.5, floors[-1] + 1.5)
        ax.set_ylim(lo - 0.8, lo + SPAN)
        ax.yaxis.set_major_locator(MaxNLocator(nbins=3, integer=True, steps=[1, 2, 5, 10]))
        ax.yaxis.set_minor_locator(NullLocator())
        ax.set_xticks([30, 40, 50])
        sp = S.species_entry(t)
        h = fs.row_heading(ax, fs.species(t, bold=sp.focal, qualifier=QUAL.get(t)))
        h.set_fontweight("normal")
        for side in ("top", "right"):
            ax.spines[side].set_visible(False)


def handles_a(core_floor, core_margin, floor0, margin0):
    return [Line2D([], [], color=fs.INK, linewidth=fs.LW_DATA, marker="o", markersize=fs.MS_DENSE,
                   markerfacecolor=fs.INK, markeredgecolor=fs.WHITE, markeredgewidth=0.5,
                   label=f"margin {fs.num(margin0)} bits (frozen margin)"),
            Rectangle((0, 0), 1, 1, facecolor=fs.N300, edgecolor="none", linewidth=0,
                      label="range over margins 0–20 bits"),
            Rectangle((0, 0), 1, 1, facecolor=fs.N100, edgecolor="none", linewidth=0,
                      label=f"core band: floors {fs.rng_text(*core_floor)} bits"),
            Line2D([], [], linestyle="none", marker="o", markersize=fs.MS_OPEN + 2.5, markerfacecolor=fs.WHITE,
                   markeredgecolor=fs.INK, markeredgewidth=0.75,
                   label=f"frozen rule: floor {fs.num(floor0)}, margin {fs.num(margin0)} bits")]


def data_b():
    lo = figio.load("boundary_leave_one_out")
    s = lo[lo.analysis.str.match(r"^successive_removal_step\d+$")].copy()
    s["step"] = s.analysis.str.extract(r"(\d+)$")[0].astype(int)
    s = s.sort_values("step")
    s["noncestode_species"] = [S.species_entry(u.split("|")[0]).full for u in s.first_noncestode_unit]
    s["nontaeniid_cestode_species"] = [S.species_entry(u.split("|")[0]).full for u in s.first_nontaeniid_cestode_unit]
    return s


def draw_b(ax, s, floor0):
    fs.band(ax, 28, floor0, "boundary band", label_loc="upper right")
    fs.ref_line(ax, floor0, "rule\nfloor")
    dx = 0.13
    x = s.step.to_numpy(float)
    fs.class_dots(ax, x - dx, s.L_noncestode_bits.to_numpy(float), "generic", size=fs.MS_OPEN, zorder=4)
    for r in s.itertuples():
        y = float(r.L_nontaeniid_cestode_bits)
        if S.species_entry(r.nontaeniid_cestode_species).key == "mcor":
            fs.class_dots(ax, [r.step + dx], [y], "undecided", zorder=4)
        else:
            fs.dots(ax, [r.step + dx], [y], colour=fs.INK, marker="^", zorder=4)
    ax.set_xlim(-0.5, float(s.step.max()) + 0.5)
    ax.set_ylim(27.4, 32.4)
    ax.set_xticks(list(range(int(s.step.max()) + 1)))
    ax.set_yticks([28, 29, 30, 31, 32])
    ax.set_xlabel("Bridging units removed (successive steps)")
    ax.set_ylabel("Join level of the first\noutside unit (bits)")
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)


def handles_b():
    return [fs.family_marker_handle("generic", size=fs.MS_OPEN),
            Line2D([], [], linestyle="none", marker="^", markersize=fs.MS, markerfacecolor=fs.INK,
                   markeredgecolor=fs.WHITE, markeredgewidth=0.5),
            Line2D([], [], **fs.FAMILY["undecided"].marker_kw())]


def main():
    fs.use()
    a, tags, frozen, floor0, margin0, core_floor, core_margin, robc, g = data_a()
    s = data_b()
    out = figio.outdir()

    ncol = 4
    nrow = int(np.ceil(len(tags) / ncol))
    fig, _ = fs.figure(fs.W2, 190, rows=0)
    top, bot = fs.subfigures(fig, 2, 1, height_ratios=[140, 50])
    axs = top.subplots(nrow, ncol, sharex=True)
    flat = axs.ravel()
    draw_a(flat[:len(tags)], a, tags, frozen, floor0, core_floor)
    for ax in flat[len(tags):]:
        ax.set_visible(False)
    for ax in flat[:len(tags)]:          # tick labels in every row: one row pitch for the whole grid
        ax.tick_params(axis="x", labelbottom=True)
    top.supxlabel("Score floor of the rule, bit score (bits)")
    top.supylabel("Annotated gene models called OAF")
    sb, sk = fs.subfigures(bot, 1, 2, width_ratios=[1, 1.25])
    ax_b = sb.subplots()
    draw_b(ax_b, s, floor0)
    hb = handles_b()
    labels_b = ["first non-cestode unit", fs.species("hmic") + " unit",
                fs.species("mcor") + " unit (undecided group)"]
    for h, lab in zip(hb, labels_b):
        h.set_label(lab)
    fs.legend(sk, handles_a(core_floor, core_margin, floor0, margin0) + hb, ncol=1, where="center left")
    fs.panel_letters([top, ax_b])

    pb = s[["step", "removed_units", "L_noncestode_bits", "L_nontaeniid_cestode_bits", "first_outside_kind",
            "noncestode_species", "nontaeniid_cestode_species"]].assign(panel="B")
    pc = pd.DataFrame([dict(panel="A", feature="frozen rule", floor_bits=floor0, margin_bits=margin0),
                       dict(panel="A", feature="core band floors", floor_bits=core_floor[0], floor_bits_hi=core_floor[1]),
                       dict(panel="A", feature="core band margins", margin_bits=core_margin[0],
                            margin_bits_hi=core_margin[1]),
                       dict(panel="A", feature="margins of the grid", margin_bits=float(g.margin_bits.min()),
                            margin_bits_hi=float(g.margin_bits.max()))])
    pr = robc.reset_index().assign(panel="A", feature="robustness class counts (core band)")
    plotted = pd.concat([a, pc, pr, pb], ignore_index=True)
    fs.save(fig, FIG, data=plotted, outdir=out, colour_scale="FAMILY")
    figio.report(FIG)


if __name__ == "__main__":
    figio.main_guard(main, FIG)
