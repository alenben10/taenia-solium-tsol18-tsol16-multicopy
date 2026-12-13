#!/usr/bin/env python3
"""`s_library_gc` - GC response of the libraries and reproducibility of two libraries of one DNA (W2, GENOTYPE).

Old Fig S10 A-C (A-071, A-073, A-075; brief redesign/WP-5.md); cited first by the locus figure for the GA IIx excess.
  A  fitted depth relative to single-copy depth against window GC, one line per interpretable library (genome-wide
     1-kb windows, the read team's GC fit, mode 'all'), drawn only inside each library's fitted GC range; direct labels
     (platform names) at the line ends instead of a key (A-075).
  B  GA IIx / Peruvian genotype 1 paired-end depth in the 500-bp windows of the TSOL18 locus (each library relative to
     its own single-copy baseline, before the GC correction) against window GC; unit windows filled, flank windows
     open; key outside the axes, below (A-071).
  C  same DNA, two libraries (Peruvian genotype 1 mate-pair against paired-end; GC-corrected, all alignments): log2
     ratio per depth class for 1-kb windows, gene coding sequences and family-locus coding sequences, as three small
     panels on one scale (A-073: no shape stands for a data set): 2.5-97.5 % range (n200), inter-quartile range
     (n300), median (1.5-pt ink tick); n per class at the right of each panel; a class with too few items for the
     read team's summary is marked so.
Targets: genome-wide windows (A), the TSOL18 locus windows of the whole contig region (B: unit = the whole unit
1-5,363 of the read team's diagnostic windows; flank = outside it), windows / CDS (C). Not the unit body.
Inputs: gc_bias_curves, gc_diagnostic_windows, library_reproducibility.
"""
from __future__ import annotations

import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))

import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402
from matplotlib.patches import Rectangle  # noqa: E402
from matplotlib.transforms import blended_transform_factory  # noqa: E402

import figio  # noqa: E402
import figstyle as fs  # noqa: E402

FIG_KEY = "s_library_gc"
FIG_ID = figio.product_id(FIG_KEY)
FIG = FIG_ID
KEY = "s_library_gc"
S = fs.semantics
FIVE = list(S.FIVE_INTERPRETABLE)
GAIIX = next(a for a in FIVE if S.LIBRARY[a].note.startswith("GC-linked"))
PE = next(a for a in FIVE if S.LIBRARY[a].genotype == "peru_1" and S.LIBRARY[a].marker == "o")
MP = next(a for a in FIVE if S.LIBRARY[a].genotype == "peru_1" and S.LIBRARY[a].marker == "s")
SETS_C = [("window_1kb", "1-kb windows"), ("wbps_gene_CDS_ge300bp", "Gene coding sequences"),
          ("family_loci_CDS", "Family-locus\ncoding sequences")]
MEDIAN_KW = dict(linestyle="none", marker="|", markersize=9.0, markeredgewidth=fs.LW_EMPH, color=fs.INK)


def line_style(acc: str) -> dict:
    """library colour; of two libraries drawn in one colour the second is dashed (STYLE_GUIDE 5.8)"""
    col = S.LIBRARY[acc].colour
    same = [a for a in FIVE if S.LIBRARY[a].colour == col]
    return dict(color=col, linewidth=fs.LW_DATA, linestyle=(0, (4, 2)) if same.index(acc) > 0 else "solid")


def _bin_order(b) -> float:
    b = str(b)
    return float(b[1:]) + 1e3 if b.startswith(">") else float(b.split("-")[0])


def data() -> pd.DataFrame:
    gc = figio.load("gc_bias_curves")
    gw = figio.load("gc_diagnostic_windows")
    rep = figio.load("library_reproducibility")
    out = []
    a = gc[(gc["mode"] == "all") & (gc.scale == "genome_windows") & gc.sample_id.isin(FIVE)]
    a = a[(a.gc >= a.gc_fit_range_lo) & (a.gc <= a.gc_fit_range_hi)]
    if set(a.sample_id) != set(FIVE):
        raise ValueError(f"gc_bias_curves: libraries {sorted(set(a.sample_id))}")
    out.append(pd.DataFrame(dict(panel="A", library=a.sample_id, platform=a.sample_id.map(lambda x: S.LIBRARY[x].platform_label),
                                 gc_pct=100 * a.gc, fitted_ratio=a.fitted_ratio, n_windows=a.n_units,
                                 gc_fit_range_lo_pct=100 * a.gc_fit_range_lo, gc_fit_range_hi_pct=100 * a.gc_fit_range_hi)))
    t = gw[gw.locus.str.startswith("TSOL18") & gw.region.isin(["unit", "flank"])]
    g = t[t.library == GAIIX].set_index(["start1", "end"])
    p = t[t.library == PE].set_index(["start1", "end"])
    j = g.join(p[["ratio_own_baseline"]].rename(columns={"ratio_own_baseline": "ratio_pe"}), how="inner")
    dropped = j[(j.ratio_own_baseline <= 0) | (j.ratio_pe <= 0)]
    if len(dropped):
        figio.note(f"{FIG} B: {len(dropped)} windows without reads in one library left out")
    j = j[(j.ratio_own_baseline > 0) & (j.ratio_pe > 0)].reset_index()
    out.append(pd.DataFrame(dict(panel="B", contig=j.contig, start1=j.start1, end=j.end, region=j.region,
                                 gc_pct=100 * j.gc, ratio_gaiix=j.ratio_own_baseline, ratio_peru_pe=j.ratio_pe,
                                 gaiix_over_pe=j.ratio_own_baseline / j.ratio_pe)))
    c = rep[(rep.A == MP) & (rep.B == PE) & (rep.ratio_type == "all_gc") & rep.target_set.isin([k for k, _ in SETS_C])]
    if c.empty:
        raise figio.PendingInput("library_reproducibility", f"no rows for {MP} vs {PE}, all_gc")
    out.append(c.assign(panel="C", summarised=c.median_log2.notna())[
        ["panel", "pair", "A", "B", "target_set", "gm_bin", "n", "median_log2", "q2_5", "q25", "q75", "q97_5",
         "summarised"]])
    return pd.concat(out, ignore_index=True)


def draw_a(ax, df) -> None:
    a = df[df.panel == "A"]
    ends = {}
    for acc in FIVE:
        s = a[a.library == acc].sort_values("gc_pct")
        ax.plot(s.gc_pct, s.fitted_ratio, zorder=3, solid_capstyle="butt", **line_style(acc))
        ends[S.LIBRARY[acc].platform_label] = float(s.fitted_ratio.iloc[-1])
    x_end = float(a.gc_pct.max())
    fs.ref_line(ax, 1.0, None)
    ax.set_xlim(float(a.gc_pct.min()) - 0.5, x_end)
    ax.set_ylim(0.5, 1.5)
    ax.set_yticks([0.5, 0.75, 1.0, 1.25, 1.5])
    ax.set_yticklabels(["0.5", "0.75", "1", "1.25", "1.5"])
    ax.set_xticks([36, 40, 44, 48, 52])
    ax.set_xlabel("GC content of the window (%)")
    ax.set_ylabel(fs.names.COPY_AXES["depth"])
    fs.direct_line_labels(ax, x_end, ends)


def draw_b(ax, df) -> None:
    b = df[df.panel == "B"]
    for region, filled in (("flank", False), ("unit", True)):
        s = b[b.region == region]
        fs.dots(ax, s.gc_pct, s.gaiix_over_pe, colour=fs.INK, filled=filled, zorder=4 if filled else 3)
    fs.ref_line(ax, 1.0, None)
    lo, hi = float(b.gc_pct.min()), float(b.gc_pct.max())
    ax.set_xlim(np.floor(lo) - 1, np.ceil(hi) + 1)
    ax.set_xticks([t for t in range(36, 60, 2) if np.floor(lo) - 1 <= t <= np.ceil(hi) + 1])
    ax.set_ylim(0.6, 2.2)
    ax.set_yticks([0.75, 1.0, 1.25, 1.5, 1.75, 2.0])
    ax.set_yticklabels(["0.75", "1", "1.25", "1.5", "1.75", "2"])
    ax.set_xlabel("GC content of the window (%)")
    ax.set_ylabel(f"{S.LIBRARY[GAIIX].platform_label} / {S.LIBRARY[PE].genotype_label}\n"
                  f"{S.LIBRARY[PE].platform_label} depth")


def key_b() -> list:
    kw = dict(linestyle="none", marker="o")
    return [Line2D([], [], label="unit windows", markerfacecolor=fs.INK, markeredgecolor=fs.WHITE, markeredgewidth=0.5,
                   markersize=fs.MS, **kw),
            Line2D([], [], label="flank windows", markerfacecolor=fs.WHITE, markeredgecolor=fs.INK,
                   markeredgewidth=0.75, markersize=fs.MS_OPEN, **kw)]


def draw_c(axes, df) -> None:
    c = df[df.panel == "C"]
    bins = sorted(set(c.gm_bin), key=_bin_order)
    for k, (ax, (ts, head)) in enumerate(zip(axes, SETS_C)):
        tr = blended_transform_factory(ax.transAxes, ax.transData)
        for i, b in enumerate(bins):
            r = c[(c.target_set == ts) & (c.gm_bin == b)]
            if len(r) != 1:
                raise ValueError(f"library_reproducibility {ts} {b}: {len(r)} rows")
            r = r.iloc[0]
            if bool(r.summarised):
                fs.range_bar(ax, i, r.q2_5, r.q97_5, width=0.5, orient="h", colour=fs.N200)
                fs.range_bar(ax, i, r.q25, r.q75, width=0.5, orient="h", colour=fs.N300)
                ax.plot([r.median_log2], [i], zorder=3.5, **MEDIAN_KW)
            else:
                ax.text(0.03, i, "too few", transform=tr, ha="left", va="center", color=fs.N700)
            ax.text(1.04, i, fs.num(int(r.n)), transform=tr, ha="left", va="center")
        ax.text(1.04, -0.9, "n", transform=tr, ha="left", va="center", fontstyle="italic")
        fs.zero_line(ax, orient="v")
        ax.set_xlim(-1.3, 1.3)
        ax.set_xticks([-1, 0, 1])
        ax.set_xticklabels(["−1", "0", "1"])
        ax.set_ylim(len(bins) - 0.5, -0.5)
        ax.set_yticks(range(len(bins)))
        ax.tick_params(axis="y", length=0)
        ax.spines["left"].set_visible(False)
        fs.row_heading(ax, head)
        if k == 0:
            ax.set_yticklabels([b.replace("-", "–") if not b.startswith(">") else "> " + b[1:] for b in bins])
            ax.set_ylabel("Depth class (mean of the\ntwo libraries)")
        else:
            ax.tick_params(axis="y", labelleft=False)
            fs.subpanel(ax, of=axes[0])
        if k == 1:
            ax.set_xlabel(f"log2 {S.LIBRARY[MP].platform_label.split()[-1]} / "
                          f"{S.LIBRARY[PE].platform_label.split()[-1]} depth, {S.LIBRARY[PE].genotype_label}")


def key_c() -> list:
    return [Rectangle((0, 0), 1, 1, facecolor=fs.N200, edgecolor="none", linewidth=0, label="2.5–97.5% range"),
            Rectangle((0, 0), 1, 1, facecolor=fs.N300, edgecolor="none", linewidth=0, label="inter-quartile range"),
            Line2D([], [], label="median", **MEDIAN_KW)]


def main():
    figio.require_report("reads_locus")   # reads results/read_based/ (CONTRIBUTING 6.6)
    fs.use()
    df = data()
    out = figio.outdir()
    fs.declare_number(2.5, source="quantile levels of library_reproducibility (q2_5, q97_5)")
    fs.declare_number(97.5, source="quantile levels of library_reproducibility (q2_5, q97_5)")
    fs.declare_number(1, source="window size (1 kb) of the read team's genome-wide windows")
    fig, _ = fs.figure(fs.W2, 135, rows=0)
    top, bot = fs.subfigures(fig, 2, 1, height_ratios=[68, 67])
    ax_a, ax_b = top.subplots(1, 2)
    draw_a(ax_a, df)
    draw_b(ax_b, df)
    # the key of B under B (right of the row), so that A and B keep one bottom edge
    fs.legend(top, key_b(), where="lower right", ncol=2)
    axes_c = bot.subplots(1, 3, sharey=True)
    draw_c(axes_c, df)
    fs.legend(axes_c[0], key_c(), where="lower center", ncol=3)
    fs.panel_letters([ax_a, ax_b, axes_c[0]])
    fs.save(fig, FIG, data=df, outdir=out, colour_scale="GENOTYPE")
    figio.report(FIG)


if __name__ == "__main__":
    figio.main_guard(main, FIG)
