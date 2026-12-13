#!/usr/bin/env python3
"""`s_longread`: single T. multiceps PacBio molecules over the To18 array; in-silico digest of the unit (W2, FAMILY).

A  segments of the PacBio reads the read team selected for display (the 30 molecules with the longest runs of units,
   then one read per array-end class), each drawn in its own coordinates (kb on the read) and turned so that most of
   its units point right; units as n300 arrows (orientation by the arrow), J segments typed on the read
   (outer J; inner J, arm-2 sequence; J, not decided), other sequence as the read line. Key below.
B  in-silico single-cutter digest of the T. solium unit (40 six-cutters of the read team's table): fragment lengths per
   enzyme that cuts, the enzymes cutting once in one row, the enzymes without a site in one row; fill = share of the
   TSOL18 coding sequence on the fragment; reference line at the unit length. A prediction ('in silico').
Data only through figio; drawing through figstyle.
Run from workflow/18_figures:  FIG_DRAFT=1 nice -n 10 python -B figS_longread.py
"""
from __future__ import annotations

import re
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent      # workflow/18_figures (CONTRIBUTING 6.1: no machine path)
sys.path.insert(0, str(HERE))

import numpy as np                              # noqa: E402
import pandas as pd                             # noqa: E402
from matplotlib.lines import Line2D             # noqa: E402
from matplotlib.patches import Polygon, Rectangle   # noqa: E402

import figio                                    # noqa: E402
import figstyle as fs                           # noqa: E402

FIG_KEY = "s_longread"
FIG_ID = figio.product_id(FIG_KEY)
FIG = FIG_ID
KEY = "s_longread"
SELECTED_TOP = 30          # the read team's display selection: 30 most informative molecules (66_tmul_pacbio_units.py)
J_WORDS = {"J_left": "outer J",
           "J_arm1": "inner J as assembled",
           "J_arm2": "inner J, arm-2 sequence",
           "J_ambiguous": "J, not decided"}
# J segments: the dotted J of the unit figure; the typed sequence by the fill
SEG_STYLE = {"J_left": dict(facecolor=fs.WHITE, edgecolor=fs.INK, hatch="...."),
             "J_arm2": dict(facecolor=fs.N700, edgecolor=fs.N700),
             "J_arm1": dict(facecolor=fs.N500, edgecolor=fs.N500),
             "J_ambiguous": dict(facecolor=fs.N200, edgecolor=fs.INK, hatch="....")}

W_MM, H_MM = 170, 175
XA0, XA1 = 40.0, 166.0
TOP_A, PITCH_A = 6.0, 1.55
XB0 = 40.0
ROW_B = 3.8


def place(ax, left, top, width, height):
    ax.set_position([left / W_MM, 1 - (top + height) / H_MM, width / W_MM, height / H_MM])


def _arrow(ax, x0, x1, y, strand, h, face, *, edge=None, zorder=3, body=0.32):
    hl = min(0.9, (x1 - x0))
    if strand == "+":
        pts = [(x0, y - h * body), (x1 - hl, y - h * body), (x1 - hl, y - h / 2), (x1, y), (x1 - hl, y + h / 2),
               (x1 - hl, y + h * body), (x0, y + h * body)]
    else:
        pts = [(x1, y - h * body), (x0 + hl, y - h * body), (x0 + hl, y - h / 2), (x0, y), (x0 + hl, y + h / 2),
               (x0 + hl, y + h * body), (x1, y + h * body)]
    ax.add_patch(Polygon(pts, closed=True, facecolor=face, edgecolor=edge or fs.INK, linewidth=fs.LW_HAIR,
                         zorder=zorder))


# =============================================================================================== panel A
def data_a(lr: pd.DataFrame) -> pd.DataFrame:
    out = []
    for rank, g in lr.groupby("read_rank", sort=True):
        L = int(g.read_len.iloc[0])
        u = g[g.seg_type.str.startswith("unit")]
        flip = (u.seg_type == "unit-").sum() > (u.seg_type == "unit+").sum()
        for r in g.itertuples():
            a, b = (L - r.seg_end, L - r.seg_start) if flip else (r.seg_start, r.seg_end)
            t = r.seg_type
            if flip and t.startswith("unit"):
                t = "unit+" if t == "unit-" else "unit-"
            out.append(dict(panel="A", element="segment on a selected read", read=r.read, read_rank=int(rank),
                            read_len=L, turned=bool(flip), seg_type=t, start=int(a), end=int(b),
                            group="30 most informative molecules" if rank <= SELECTED_TOP
                            else "one read per array-end class", detail=r.detail))
    return pd.DataFrame(out)


def draw_a(ax, br: pd.DataFrame, rows):
    k = 1e3
    n = int(br.read_rank.max())
    for rank, g in br.groupby("read_rank"):
        y = rank - 1
        L = g.read_len.iloc[0]
        ax.plot([0, L / k], [y, y], color=fs.INK, linewidth=fs.LW_HAIR, zorder=1, solid_capstyle="butt")
        for r in g[g.seg_type.str.startswith("J")].itertuples():
            ax.add_patch(Rectangle((r.start / k, y - 0.3), (r.end - r.start) / k, 0.6, linewidth=fs.LW_HAIR,
                                   zorder=2, **SEG_STYLE[r.seg_type]))
        for r in g[g.seg_type.str.startswith("unit")].itertuples():
            # one fill for every unit, orientation by the arrow (as in the locus and unit figures, where white
            # means a partial unit; QA editor pass)
            _arrow(ax, r.start / k, r.end / k, y, "+" if r.seg_type == "unit+" else "-", 0.95, fs.N300)
    ax.set_ylim(n - 0.4, -0.6)
    xmax = float(np.ceil(br.read_len.max() / 1e4) * 10)
    ax.set_xlim(0, xmax)
    ax.set_xticks(np.arange(0, xmax + 1, 10))
    ax.set_xlabel("Position on the read (kb)")
    ax.spines["left"].set_visible(False)
    ax.set_yticks([])
    # the two groups of the read team's selection: a bracket and a label at the left
    for grp, g in br.groupby("group", sort=False):
        lo, hi = g.read_rank.min() - 1, g.read_rank.max() - 1
        ax.plot([-1.2, -1.2], [lo - 0.3, hi + 0.3], color=fs.N500, linewidth=fs.LW_HAIR, clip_on=False)
        nr = int(g.read_rank.nunique())
        words = "longest runs\nof units" if grp.startswith("30") else "one read per\narray-end class"
        ax.text(-2.4, (lo + hi) / 2, words + "\n" + fs.n_label(nr), ha="right", va="center", linespacing=1.05)
        rows.append(dict(panel="A", element="group of selected reads", group=grp, reads=nr))


def key_a(br: pd.DataFrame):
    hs = [Rectangle((0, 0), 1, 1, facecolor=fs.N300, edgecolor=fs.INK, linewidth=fs.LW_HAIR,
                    label="unit (arrow: orientation)"),
          Line2D([], [], color=fs.INK, linewidth=fs.LW_HAIR, label="other sequence on the read")]
    for j in ("J_left", "J_arm1", "J_arm2", "J_ambiguous"):          # only the J types the reads carry
        if (br.seg_type == j).any():
            hs.append(Rectangle((0, 0), 1, 1, linewidth=fs.LW_HAIR, label=J_WORDS[j], **SEG_STYLE[j]))
    return hs


# =============================================================================================== panel B
def data_b(dg: pd.DataFrame) -> pd.DataFrame:
    t = dg[dg.sequence.str.startswith("tsol_unit")].copy()
    unit_len = int(t.unit_length.iloc[0])
    cds = [int(x) for x in str(t.cds_span.iloc[0]).split("-")] if "cds_span" in t else None
    rows = []
    for r in t.itertuples():
        if int(r.cuts_per_unit) == 0:
            rows.append(dict(panel="B", element="enzyme without a site", enzyme=r.enzyme, cuts=0,
                             fragment_bp=np.nan, cds_bp_on_fragment=np.nan, unit_length=unit_len))
            continue
        frs = [int(x) for x in str(r.tandem_fragment_sizes_bp).split(";")]
        cds_on = {}
        tot = {}
        for m in re.finditer(r"(\d+)\((\d+)/(\d+) CDS-span bp\)", str(r.cds_carrying_fragment_bp)):
            cds_on.setdefault(int(m.group(1)), []).append(int(m.group(2)))
            tot[int(m.group(1))] = int(m.group(3))
        used = {}
        for f in frs:
            lst = cds_on.get(f, [])
            i = used.get(f, 0)
            c = lst[i] if i < len(lst) else 0
            used[f] = i + 1
            rows.append(dict(panel="B", element="fragment", enzyme=r.enzyme, cuts=int(r.cuts_per_unit),
                             fragment_bp=f, cds_bp_on_fragment=c, unit_length=unit_len,
                             array_end_fragment_bp=r.array_end_fragment_bp))
        if sum(frs) != unit_len:
            raise AssertionError(f"digest {r.enzyme}: fragments {frs} do not sum to the unit length {unit_len}")
    out = pd.DataFrame(rows)
    spans = {int(m.group(1)) for s in t.cds_carrying_fragment_bp.astype(str)
             for m in re.finditer(r"\d+\(\d+/(\d+) CDS-span bp\)", s)}
    if len(spans) != 1:
        raise AssertionError(f"coding-sequence span of the unit not unique in the digest table: {spans}")
    out["cds_span_bp"] = spans.pop()
    del cds
    return out


def enzyme_label(name: str) -> str:
    """restriction enzyme in the conventional form: the three letters of the source organism italic, the rest roman"""
    return r"$\mathit{" + name[:3] + "}$" + name[3:]


def draw_b(ax, c: pd.DataFrame, rows):
    k = 1e3
    unit_len = int(c.unit_length.iloc[0])
    once = c[c.cuts == 1]
    multi = c[c.cuts > 1]
    none = c[c.cuts == 0]
    n_once, n_none = int(once.enzyme.nunique()), int(none.enzyme.nunique())
    rows += [dict(panel="B", element="enzymes cutting the unit once", value=n_once),
             dict(panel="B", element="enzymes without a site in the unit", value=n_none),
             dict(panel="B", element="six-base cutters in the digest table", value=int(c.enzyme.nunique()))]
    order = (multi.groupby("enzyme").agg(cuts=("cuts", "first"), big=("fragment_bp", "max"))
             .sort_values(["cuts", "big"], ascending=[True, False]).index.tolist())
    labels = [f"cut once ({n_once} enzymes)"] + [enzyme_label(e) for e in order] + [f"no site ({n_none} enzymes)"]

    def mark(x, y, cds_bp, cds_len):
        if cds_bp >= cds_len:
            fs.dots(ax, [x / k], [y], clip_on=False)
        elif cds_bp > 0:
            fs.dots(ax, [x / k], [y], colour=fs.N500, clip_on=False)
        else:
            fs.dots(ax, [x / k], [y], filled=False, clip_on=False)

    if not (once.fragment_bp == unit_len).all():
        raise AssertionError("an enzyme cutting once must give one fragment of the unit length")
    r0 = once.iloc[0]
    mark(r0.fragment_bp, 0, r0.cds_bp_on_fragment, r0.cds_span_bp)
    for i, e in enumerate(order, start=1):
        for r in multi[multi.enzyme == e].itertuples():
            mark(r.fragment_bp, i, r.cds_bp_on_fragment, r.cds_span_bp)
    yn = len(labels) - 1
    xr = 6.0                                   # right end of the axis: the uncut array is longer than the plot
    fs.dots(ax, [xr], [yn], marker=">", filled=False, clip_on=False)
    ax.annotate("uncut: one fragment of all units", (xr, yn), xytext=(6, 0), textcoords="offset points",
                ha="left", va="center")
    fs.ref_line(ax, unit_len / k, "unit length", orient="v")
    ax.set_ylim(len(labels) - 0.5, -0.5)
    ax.set_yticks(range(len(labels)))
    ax.set_yticklabels(labels)
    ax.tick_params(axis="y", length=0)
    ax.spines["left"].set_visible(False)
    ax.set_xlim(0, xr)
    ax.set_xticks([0, 2, 4, 6])
    ax.set_xlabel("Predicted fragment length, in silico (kb)")
    return len(labels)


def key_b():
    return [Line2D([], [], marker="o", markersize=fs.shape_size("o", fs.MS), markerfacecolor=fs.INK,
                   markeredgecolor=fs.WHITE, markeredgewidth=0.5, linestyle="none",
                   label="whole " + fs.gene("TSOL18").strip() + " coding sequence"),
            Line2D([], [], marker="o", markersize=fs.shape_size("o", fs.MS), markerfacecolor=fs.N500,
                   markeredgecolor=fs.WHITE, markeredgewidth=0.5, linestyle="none", label="part of it"),
            Line2D([], [], marker="o", markersize=fs.shape_size("o", fs.MS_OPEN, False), markerfacecolor=fs.WHITE,
                   markeredgecolor=fs.INK, markeredgewidth=0.75, linestyle="none", label="none of it")]


# =============================================================================================== main
def main():
    figio.require_report("reads_locus")      # read/locus results are provisional until the team report exists
    fs.use()
    lr = figio.load("tmul_array_longreads", comment="#")
    dg = figio.load("tsol18_insilico_digest", comment="#")
    keys = figio.load("key_numbers_tmul_pacbio")
    out = figio.outdir()
    rows = []
    br = data_a(lr)
    kv = keys.set_index("key")["value"]
    if int(br.read_rank.max()) <= SELECTED_TOP:
        raise AssertionError("the selection holds no read per array-end class")
    c = data_b(dg)

    fig, _ = fs.figure(fs.W2, H_MM, rows=0)
    fig.set_layout_engine("none")          # the read stack is placed at a fixed pitch per read
    n = int(br.read_rank.max())
    ax_a = fig.add_axes([0.1, 0.1, 0.8, 0.1])
    draw_a(ax_a, br, rows)
    hA = n * PITCH_A
    place(ax_a, XA0, TOP_A, XA1 - XA0, hA)
    top_key = TOP_A + hA + 9.0
    key_h = 11.0
    ax_b = fig.add_axes([0.1, 0.1, 0.5, 0.1])
    nb = draw_b(ax_b, c, rows)
    top_b = top_key + key_h + 7.0
    hB = nb * ROW_B
    wb = 78.0
    place(ax_b, XB0, top_b, wb, hB)
    sf = fig.subfigures(4, 1, height_ratios=[top_key, key_h, top_b - top_key - key_h, H_MM - top_b], hspace=0,
                        facecolor="none")
    fs.legend(sf[1], key_a(br), where="lower center", ncol=3)
    sfb = sf[3].subfigures(1, 2, width_ratios=[XB0 + wb + 4.0, W_MM - XB0 - wb - 4.0], wspace=0, facecolor="none")
    fs.legend(sfb[1], key_b(), where="right upper", ncol=1)
    letters = fs.panel_letters([ax_a, ax_b])
    x_left = min(t.get_position()[0] for t in letters)          # letters on one vertical line (QA editor pass)
    for t in letters:
        t.set_x(x_left)
    print(f"{FIG_ID}: A {fs.axes_size_mm(ax_a)[1]:.1f} mm for {n} reads; B ends at {top_b + hB + 8:.1f} mm of {H_MM}",
          file=sys.stderr)
    rows.append(dict(panel="A", element="unit-carrying reads (all)", reads=int(float(kv["unit_reads"]))))
    plotted = pd.concat([br, pd.DataFrame(rows), c], ignore_index=True)
    plotted.insert(0, "figure", FIG)
    fs.save(fig, FIG, data=plotted, outdir=out, colour_scale="FAMILY")
    figio.report(FIG)


if __name__ == "__main__":
    figio.main_guard(main, FIG)
