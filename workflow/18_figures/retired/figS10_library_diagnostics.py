#!/usr/bin/env python3
"""Fig S10 - Library diagnostics and the general collapse of the reference (W2, GENOTYPE scale).

Panels (figure_plan.tsv row FigS10 A-D; FIGURE_PLAN 8.1 for the conditional panels):
  A  GC response of each of the five interpretable libraries: fitted depth ratio against window GC (gc_bias_curves,
     mode 'all', genome-wide 1-kb windows), drawn only inside each library's fitted GC range (no extrapolation).
  B  the GA IIx flag: ratio of GA IIx to Peruvian genotype 1 paired-end depth in the 500-bp windows of the TSOL18
     locus against window GC (gc_diagnostic_windows; ratio to each library's own single-copy baseline, before the
     module's GC correction), unit and flank windows separately (plan: "the GA IIx GC-linked excess at the TSOL18
     locus shown in the GC panel"; drawn as its own panel because the quantity differs from A).
  C  reproducibility of two libraries of the same DNA (Peruvian genotype 1 mate-pair vs paired-end;
     library_reproducibility, ratio_type all_gc): log2 ratio per depth class for 1-kb windows, gene coding sequences
     and family-locus coding sequences: median, inter-quartile range and 2.5-97.5 % range.
  D  window depth relative to single-copy depth (window_ratio_hist, all_gc, all windows), one step line per library,
     with the overflow bin (>= 5) after a marked gap; collapsed share of the assembly (>= 1.5) from collapsed_summary.
  (k-mer spectra: see F; while pending the legend says "mapping-based; not checked against a k-mer spectrum".)
  E  collapsed sequence by annotation class (collapsed_by_class = r2_collapsed_composition, S1-07, delivered 18:38):
     CONDITIONAL branch, drawn when the table exists: per exclusive class, its share of the sequence at >= 1.5 times
     single-copy depth and the fraction of the class at >= 1.5 times, one mark per interpretable library (registry
     mark), range bar across the four interpretable libraries other than GA IIx; class size (Mb) in the row label.
  F  k-mer spectra (kmer_spectrum, S1-03 b, c): CONDITIONAL, omitted while pending (the read team's 21-mer job had not
     finished at 18:41; r2_kmer_spectrum_histo.tsv holds only the assembly spectrum).
The Peruvian genotype 2 library and the Zambian runs are not drawn (not usable for depth).
"""
from __future__ import annotations

import os
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))

import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402
from matplotlib.patches import Rectangle  # noqa: E402

import figio  # noqa: E402
import figstyle as fs  # noqa: E402

FIG = "FigS10"
S = fs.semantics
FIVE = list(S.FIVE_INTERPRETABLE)
GAIIX = next(a for a in FIVE if S.LIBRARY[a].note.startswith("GC-linked"))
PE = "SRR646564"          # Peruvian genotype 1 paired-end: the reference library of the GC diagnostic
MP = "SRR650708"
SAME_DNA_PAIR = (MP, PE)
TARGET_SETS = [("window_1kb", "1-kb windows", "o"), ("wbps_gene_CDS_ge300bp", "gene coding sequences", "s"),
               ("family_loci_CDS", "family-locus coding sequences", "^")]
OVERFLOW = 5.0


def lib_line(acc: str) -> dict:
    """genotype colour; the second library of a genotype dashed (STYLE_GUIDE 5.8: dashing for the second series
    in one hue)"""
    lib = S.LIBRARY[acc]
    same = [a for a in FIVE if S.LIBRARY[a].genotype_label.split()[0] == lib.genotype_label.split()[0]
            and S.LIBRARY[a].colour == lib.colour]
    dashed = same.index(acc) > 0
    return dict(color=lib.colour, linewidth=fs.LW_CTX, linestyle=(0, (4, 2)) if dashed else "solid")


def optional_panel(name: str, what: str):
    try:
        return figio.load(name)
    except figio.PendingInput as e:
        figio.note(f"Fig S10 branch: {what} omitted ({name} pending: {e.reason})")
        print(f"Fig S10: {what} omitted ({name} pending)", file=sys.stderr)
        return None


def data():
    gc = figio.load("gc_bias_curves")
    gw = figio.load("gc_diagnostic_windows")
    rep = figio.load("library_reproducibility")
    hist = figio.load("window_ratio_hist")
    coll = figio.load("collapsed_summary")
    spec = optional_panel("kmer_spectrum", "k-mer spectrum panel")
    bycls = optional_panel("collapsed_by_class", "collapsed-by-class panel")
    out = []
    # A
    a = gc[(gc["mode"] == "all") & (gc.scale == "genome_windows") & gc.sample_id.isin(FIVE)]
    a = a[(a.gc >= a.gc_fit_range_lo) & (a.gc <= a.gc_fit_range_hi)]
    out.append(a.assign(panel="A", library=a.sample_id)[["panel", "library", "gc", "fitted_ratio", "n_units",
                                                         "gc_fit_range_lo", "gc_fit_range_hi"]])
    # B
    t = gw[gw.locus.str.startswith("TSOL18") & gw.region.isin(["unit", "flank"])]
    g = t[t.library == GAIIX].set_index(["start1", "end"])
    p = t[t.library == PE].set_index(["start1", "end"])
    j = g.join(p[["ratio_own_baseline"]].rename(columns={"ratio_own_baseline": "ratio_own_baseline_pe"}), how="inner")
    j = j[(j.ratio_own_baseline > 0) & (j.ratio_own_baseline_pe > 0)].reset_index()
    out.append(pd.DataFrame(dict(panel="B", start1=j.start1, end=j.end, region=j.region, gc=j.gc,
                                 ratio_gaiix=j.ratio_own_baseline, ratio_peru_pe=j.ratio_own_baseline_pe,
                                 gaiix_over_pe=j.ratio_own_baseline / j.ratio_own_baseline_pe)))
    # C
    c = rep[(rep.A == SAME_DNA_PAIR[0]) & (rep.B == SAME_DNA_PAIR[1]) & (rep.ratio_type == "all_gc")]
    c = c[c.target_set.isin([k for k, *_ in TARGET_SETS])].dropna(subset=["median_log2"])
    out.append(c.assign(panel="C")[["panel", "pair", "A", "B", "target_set", "gm_bin", "n", "median_log2", "q2_5",
                                    "q25", "q75", "q97_5"]])
    # D
    h = hist[(hist.ratio_type == "all_gc") & (hist.window_set == "all_windows") & hist.sample_id.isin(FIVE)]
    d = h.assign(panel="D", library=h.sample_id)[["panel", "library", "bin_lo", "bin_hi", "n_windows"]]
    cs = coll.set_index("sample_id")
    fr = pd.DataFrame(dict(panel="D_collapsed", library=FIVE,
                           frac_assembly_ge1_5=[float(cs.loc[x, "frac_assembly_ge1.5"]) for x in FIVE],
                           Mb_ge1_5=[float(cs.loc[x, "Mb_ge1.5"]) for x in FIVE]))
    out += [d, fr]
    return pd.concat(out, ignore_index=True), spec, bycls


def draw_a(ax, df):
    a = df[df.panel == "A"]
    for acc in FIVE:
        s = a[a.library == acc].sort_values("gc")
        ax.plot(100 * s.gc, s.fitted_ratio, zorder=3, **lib_line(acc))
    fs.ref_line(ax, 1.0, None)
    ax.set_xlabel("GC content of the window (%)")
    ax.set_ylabel("Fitted depth relative to\nsingle-copy depth")
    ax.set_ylim(0.4, 1.6)
    ax.set_xticks([36, 40, 44, 48, 52])


def draw_b(ax, df):
    b = df[df.panel == "B"]
    for region, filled in (("unit", True), ("flank", False)):
        s = b[b.region == region]
        fs.dots(ax, 100 * s.gc, s.gaiix_over_pe, colour=fs.INK, filled=filled)
        i = int(np.argmax(s.gc.values))
        fs.direct_label(ax, 100 * s.gc.values[i], s.gaiix_over_pe.values[i],
                        "unit windows" if region == "unit" else "flank windows", dx_pt=5)
    fs.ref_line(ax, 1.0, None)
    ax.set_yscale("log")
    ax.set_ylim(0.7, 2.6)
    fs.text.plain_log_axis(ax.yaxis, ticks=[0.8, 1, 1.5, 2])
    ax.set_xlabel("GC content of the window (%)")
    ax.set_ylabel("GA IIx / Peruvian genotype 1\npaired-end depth")
    lo, hi = 100 * b.gc.min(), 100 * b.gc.max()
    ax.set_xlim(lo - 1, hi + 3.5)
    ax.set_xticks([t for t in range(36, 60, 2) if lo - 1 <= t <= hi + 3.5])


def draw_c(ax, df):
    c = df[df.panel == "C"]
    bins = list(dict.fromkeys(c.sort_values("gm_bin", key=lambda s: s.map(_bin_order)).gm_bin))
    for k, (ts, _lab, marker) in enumerate(TARGET_SETS):
        off = (k - 1) * 0.26
        for i, b in enumerate(bins):
            r = c[(c.target_set == ts) & (c.gm_bin == b)]
            if r.empty:
                continue
            r = r.iloc[0]
            fs.range_bar(ax, i + off, r.q2_5, r.q97_5, width=0.2, colour=fs.N200)
            fs.range_bar(ax, i + off, r.q25, r.q75, width=0.2, colour=fs.N300)
            ax.plot([i + off], [r.median_log2], zorder=4, marker=marker, markersize=fs.MS, markerfacecolor=fs.INK,
                    markeredgecolor=fs.WHITE, markeredgewidth=0.5, linestyle="none")
    fs.zero_line(ax)
    ax.set_xticks(range(len(bins)))
    ax.set_xticklabels([b.replace("-", "–") if not b.startswith(">") else "> " + b[1:] for b in bins])
    ax.tick_params(axis="x", length=0)
    ax.set_xlim(-0.6, len(bins) - 0.4)
    ax.set_xlabel("Depth class (copies; mean of the two libraries)")
    ax.set_ylabel("log2 mate-pair / paired-end\n(Peruvian genotype 1)")
    ax.set_ylim(-1.3, 1.3)


def _bin_order(b):
    b = str(b)
    return float(b[1:]) + 1e3 if b.startswith(">") else float(b.split("-")[0])


def draw_d(ax, df):
    d = df[df.panel == "D"]
    fr = df[df.panel == "D_collapsed"]
    width = None
    for acc in FIVE:
        s = d[d.library == acc].sort_values("bin_lo")
        width = float((s.bin_hi - s.bin_lo).iloc[0])
        body = s[s.bin_hi < OVERFLOW]
        over = s[s.bin_hi >= OVERFLOW]
        if len(over) != 1:
            raise ValueError(f"{acc}: expected one overflow bin ending at {OVERFLOW}")
        xs = np.r_[body.bin_lo.values, body.bin_hi.values[-1]]
        ys = np.r_[body.n_windows.values, body.n_windows.values[-1]]
        ax.step(xs, ys, where="post", zorder=3, **lib_line(acc))
        x0 = OVERFLOW + 0.15
        ax.plot([x0, x0 + 0.35], [over.n_windows.iloc[0]] * 2, zorder=3, **lib_line(acc))
    fs.declare_number(1.5, source="collapse threshold of the study")
    fs.ref_line(ax, 1.5, "collapsed", orient="v", ha="left")
    fs.marks.axis_break(ax, OVERFLOW + 0.12, axis="x")
    ax.set_yscale("log")
    ax.set_ylim(10, None)
    ax.set_xlim(0, OVERFLOW + 0.55)
    ax.set_xticks([0, 1, 2, 3, 4, OVERFLOW + 0.325])
    fs.declare_number(OVERFLOW, source="upper bin edge of the read team's window histogram (last bin = ratio >= 5)")
    ax.set_xticklabels(["0", "1", "2", "3", "4", f"≥ {fs.num(OVERFLOW)}"])
    fs.text.plain_log_axis(ax.yaxis, ticks=[10, 100, 1000, 10000])
    ax.set_xlabel("Window depth relative to single-copy depth")
    ax.set_ylabel("Windows (1 kb)")
    lo, hi = 100 * fr.frac_assembly_ge1_5.min(), 100 * fr.frac_assembly_ge1_5.max()
    ax.text(0.97, 0.62, f"collapsed: {fs.num(lo, 1)}–{fs.num(hi, 1)}% of the\nassembly (five interpretable libraries)", transform=ax.transAxes,
            ha="right", va="top", color=fs.N700)


CLASS_LABEL = {"unannotated": "unannotated", "softmasked_repeat": "soft-masked repeat",
               "genes_OG_2_9": "genes, orthogroups of 2–9", "genes_OG_1": "genes, one-gene orthogroups",
               "genes_OG_ge10": "genes, orthogroups ≥ 10", "genes_no_OG": "genes without orthogroup",
               "OAF_loci": "OAF loci", "oncA_like_loci": "oncA-like loci", "TE_Pfam_genes": "TE-domain genes",
               "mito_like_NUMT": "mitochondrion-like", "rDNA_rRNA_like": "rDNA-like"}


def data_e(bycls: pd.DataFrame) -> pd.DataFrame:
    e = bycls[bycls.sample_id.isin(FIVE) & bycls.exclusive.astype(str).isin(["True", "true"]) &
              bycls.annotation_class.isin(list(CLASS_LABEL))].copy()
    unknown = set(bycls[bycls.exclusive.astype(str).isin(["True", "true"])].annotation_class) - set(CLASS_LABEL) - \
        {"TOTAL (all used windows)"}
    if unknown:
        raise ValueError(f"collapsed_by_class: exclusive classes without a display label: {unknown}")
    e["share_pct"] = 100 * e.share_of_assembly_ge1_5
    e["frac_pct"] = 100 * e.frac_of_class_ge1_5
    rows = [e.assign(panel="E", library=e.sample_id)[["panel", "library", "annotation_class", "Mb_in_class",
                                                      "share_pct", "frac_pct"]]]
    for (cls, ), g in e.groupby(["annotation_class"]):
        nb = g[g.sample_id != GAIIX]
        rows.append(pd.DataFrame([dict(panel="E_range", annotation_class=cls, library=";".join(nb.sample_id),
                                       share_lo=nb.share_pct.min(), share_hi=nb.share_pct.max(),
                                       frac_lo=nb.frac_pct.min(), frac_hi=nb.frac_pct.max())]))
    return pd.concat(rows, ignore_index=True)


def draw_e(axes, e: pd.DataFrame) -> None:
    m = e[e.panel == "E"]
    order = (m.groupby("annotation_class").share_pct.median().sort_values(ascending=False).index.tolist())
    rng = e[e.panel == "E_range"].set_index("annotation_class")
    for ax, col, xlab in ((axes[0], "share", "Share of the collapsed sequence (%)"),
                          (axes[1], "frac", "Class at ≥ 1.5× single-copy depth (%)")):
        for i, cls in enumerate(order):
            fs.range_bar(ax, i, rng.loc[cls, f"{col}_lo"], rng.loc[cls, f"{col}_hi"], width=0.42, orient="h")
            for x in m[m.annotation_class == cls].itertuples():
                ax.plot([getattr(x, f"{col}_pct")], [i], zorder=3, **fs.library_style(x.library, size=fs.MS_DENSE))
        ax.set_xlim(0, 100 if col == "frac" else 65)
        ax.set_xlabel(xlab)
        ax.set_ylim(len(order) - 0.5, -0.5)
        ax.set_yticks(range(len(order)))
        ax.tick_params(axis="y", length=0)
        ax.spines["left"].set_visible(False)
    mb = m.groupby("annotation_class").Mb_in_class.first()
    axes[0].set_yticklabels([f"{CLASS_LABEL[c]} ({fs.num(mb[c], 3 if mb[c] < 1 else 1)} Mb)" for c in order])
    axes[1].tick_params(axis="y", labelleft=False)


def main():
    figio.require_report("reads_locus")   # reads results/read_based/ (CONTRIBUTING 6.6)
    fs.use()
    df, spec, bycls = data()
    if spec is not None:
        # the input exists: this script has no drawing code for its (unknown) schema yet - never draw silently
        figio.mark_draft("kmer_spectrum delivered: add its panel (schema not known when written)")
    e = None
    if bycls is not None:
        e = data_e(bycls)
        df = pd.concat([df, e], ignore_index=True)
        figio.note("Fig S10 branch: collapsed-by-class panel E drawn (collapsed_by_class)")
    out = figio.outdir()
    fs.declare_number(1, source="window size (1 kb) of the read team's genome-wide windows")
    fs.declare_number(2.5, source="quantile levels of library_reproducibility (q2_5, q97_5)")
    fs.declare_number(97.5, source="quantile levels of library_reproducibility (q2_5, q97_5)")
    fig, _ = fs.figure(fs.W2, 150 if e is None else 205, rows=0)
    if e is None:
        top, bot = fs.subfigures(fig, 2, 1)
    else:
        top, bot, low = fs.subfigures(fig, 3, 1, height_ratios=[1, 1, 0.78])
    a, b = top.subplots(1, 2)
    c, d = bot.subplots(1, 2)
    draw_a(a, df)
    draw_b(b, df)
    draw_c(c, df)
    draw_d(d, df)
    letters = [a, b, c, d]
    if e is not None:
        e_axes = low.subplots(1, 2, sharey=True)
        draw_e(e_axes, e)
        letters.append(e_axes[0])
    # one key entry per library: line (A, D) and, with E, its registry mark
    hs = [Line2D([], [], label=S.library_label(x), **lib_line(x),
                 **({k: v for k, v in fs.library_style(x, size=fs.MS_DENSE).items() if k.startswith("marker")}
                    if e is not None else {})) for x in FIVE]
    hs += [Line2D([], [], marker=m, markersize=fs.MS, markerfacecolor=fs.INK, markeredgecolor=fs.WHITE,
                  markeredgewidth=0.5, linestyle="none", label=lab) for _k, lab, m in TARGET_SETS]
    hs += [Rectangle((0, 0), 1, 1, facecolor=fs.N300, edgecolor="none", linewidth=0, label="C: inter-quartile range"),
           Rectangle((0, 0), 1, 1, facecolor=fs.N200, edgecolor="none", linewidth=0, label="C: 2.5–97.5% range")]
    if e is not None:
        hs += [Rectangle((0, 0), 1, 1, facecolor=fs.N300, edgecolor="none", linewidth=0,
                         label="E: range, four interpretable\nlibraries other than GA IIx")]
    fs.legend(fig, hs, where="lower center", ncol=3)
    fs.panel_letters(letters)
    fs.save(fig, FIG, data=df, outdir=out, colour_scale="GENOTYPE",
            strict=os.environ.get("FIG_DEV_SOFT") != "1")   # FIG_DEV_SOFT: coder iterations only
    figio.report(FIG)


if __name__ == "__main__":
    figio.main_guard(main, FIG)
