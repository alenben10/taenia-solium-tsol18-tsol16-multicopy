#!/usr/bin/env python3
"""(s_egg_calibration): how the egg evidence scale was set (data logic of the retired
figS15_egg_evidence_calibration.py; A-085, A-086, A-087).

A  unique exon fragments per WBPS19 gene in egg library 1 against egg library 2 (all genes): 2-D density of the genes
   outside the two replicated spliced classes (hexagon 2.2 mm, vertical colour bar, as in the stage figure), genes of
   the classes 'spliced, both libraries, strong' and 'spliced, both libraries' as points on the EVIDENCE ramp;
   dashed lines at the 99th percentile of the intergenic null of each library (exon-length class 500-999 nt); zero
   after a marked break on both log axes.
B  detection power at egg depth: share of multi-exon genes re-detected (>= 1 unique spliced fragment in at least one
   thinned library) when a cysticercus library (not cultured) is thinned to egg depth, per TPM bin, under two
   definitions of egg mRNA depth (direct labels at the curves); band = analytic Poisson TPM for >= 1 spliced fragment
   with probability 0.95 at 500-1,000 nt in both libraries.
C  the spliced-fragment ladder: genes with >= k unique spliced fragments in both egg libraries, observed and expected
   if the libraries were independent; the chosen k marked.
Inputs (figio): egg_scatter, egg_evidence_genes, egg_null_thresholds, egg_detection_power, egg_spliced_ladder.
"""
import os
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

import figio  # noqa: E402
import figstyle as fs  # noqa: E402
from figstyle import semantics as S  # noqa: E402
import stage_draw as SD  # noqa: E402

FIG_KEY = "s_egg_calibration"
FIG_ID = figio.product_id(FIG_KEY)
FIG = FIG_ID
HEIGHT_MM = 115
POWER_SOURCE = "cyst_noncultured_rep1"
POWER_CRITERION = "class_a_or_b_spliced"
NULL_LENGTH_CLASS = "500-999"
POISSON_P = 0.95
POISSON_LENGTHS = (500.0, 1000.0)
HIGHLIGHT = ["spliced_replicated", "spliced_replicated_strong"]      # drawing order (strongest on top)


def bin_edges(label: str):
    lo, hi = label.strip("[)").split(",")
    return float(lo), float(hi)


def data_a(sc, genes, nul):
    d = sc[["gene_id", "exonic_length", "length_class", "exon_frag_unique_rep1", "exon_frag_unique_rep2"]].merge(
        genes[["gene_id", "egg_rna_evidence"]], on="gene_id", how="left", validate="one_to_one")
    if d.egg_rna_evidence.isna().any():
        raise ValueError("genes of egg_scatter without an egg RNA evidence class")
    d["egg_rna_evidence_label"] = [S.level("EGG_EVIDENCE", v).label if v in S.EGG_EVIDENCE else "not assessable"
                                   for v in d.egg_rna_evidence]
    d["mark"] = np.where(d.egg_rna_evidence.isin(HIGHLIGHT), "point", "hexagon density")
    d["n_class"] = d.egg_rna_evidence.map(d.egg_rna_evidence.value_counts())
    d["n_density"] = int((d["mark"] == "hexagon density").sum())
    t = nul[(nul.null_variant == "primary_2kb") & (nul.length_class == NULL_LENGTH_CLASS) &
            nul.library.isin(["egg_rep1", "egg_rep2"])].set_index("library")
    d["null_q99_rep1"] = float(t.loc["egg_rep1", "q99"])
    d["null_q99_rep2"] = float(t.loc["egg_rep2", "q99"])
    d["panel"] = "A"
    return d


def draw_a(ax, d):
    x = d.exon_frag_unique_rep1.to_numpy(float)
    y = d.exon_frag_unique_rep2.to_numpy(float)
    lo, hi = 1.0, 10 ** np.ceil(np.log10(max(x.max(), y.max()) * 1.2))
    z = lo / 10 ** (0.16 * np.log10(hi / lo))
    xz, yz = np.where(x > 0, x, z), np.where(y > 0, y, z)
    bg = (d["mark"] == "hexagon density").to_numpy()
    pc = fs.density(ax, xz[bg], yz[bg], xscale="log", yscale="log")
    ticks = [t for t in (1, 100, 10000) if t < hi]
    for axis in ("x", "y"):
        (ax.set_xlim if axis == "x" else ax.set_ylim)(lo, hi)
        if not np.isclose(fs.zero_position(ax, axis=axis, ticks=ticks), z):
            raise RuntimeError("zero position differs from the binned coordinates")
    fs.ref_line(ax, float(d.null_q99_rep1.iloc[0]), "intergenic null", orient="v")
    fs.ref_line(ax, float(d.null_q99_rep2.iloc[0]), "intergenic\nnull", orient="h")
    out = []
    for cls in HIGHLIGHT:
        m = (d.egg_rna_evidence == cls).to_numpy()
        lv = S.level("EGG_EVIDENCE", cls)
        fs.dots(ax, xz[m], yz[m], colour=lv.colour, size=fs.MS_DENSE, zorder=3 + HIGHLIGHT.index(cls))
        out.append((lv, int(m.sum())))
    ax.set_xlabel("Egg library 1: unique exon fragments")
    ax.set_ylabel("Egg library 2: unique exon fragments")
    return pc, out[::-1]


def data_b(pw):
    e = pw[(pw.approach == "empirical_thinning") & (pw.source_library == POWER_SOURCE) & (pw.length_class == "all") &
           (pw.library == "both") & (pw.criterion == POWER_CRITERION)].copy()
    if e.empty:
        raise ValueError("no empirical-thinning rows for the detection-power panel")
    e[["tpm_lo", "tpm_hi"]] = [bin_edges(b) for b in e.tpm_bin]
    e["x_plot_tpm"] = [hi_ / 2 if lo_ == 0 else (lo_ * np.sqrt(2) if hi_ > 1e6 else np.sqrt(lo_ * hi_))
                       for lo_, hi_ in zip(e.tpm_lo, e.tpm_hi)]
    e["redetected_pct"] = 100 * e.fraction_detected
    e["series"] = e.depth_definition.map({"spliced_matched": "spliced-matched",
                                          "upper_bound_all_exon_fragments": "upper bound"})
    e["panel"] = "B"
    a = pw[(pw.approach == "analytic_poisson") & (pw.depth_definition == "spliced_matched") &
           (pw.probability == POISSON_P) & pw.library.isin(["egg_rep1", "egg_rep2"]) &
           pw.exonic_length.isin(POISSON_LENGTHS) & pw.criterion.str.startswith(">= 1 unique spliced")].copy()
    if len(a) != 4:
        raise ValueError(f"expected 4 analytic Poisson rows, found {len(a)}")
    a["panel"] = "B, Poisson band"
    return e, a


def draw_b(ax, e, a):
    ax.set_xscale("log")
    series = {}
    for s_, g in e.groupby("series", sort=False):
        series[s_] = g.sort_values("tpm_lo").redetected_pct.to_numpy()
    x = e[e.series == "spliced-matched"].sort_values("tpm_lo").x_plot_tpm.to_numpy()
    fs.band(ax, float(a.tpm_required.min()), float(a.tpm_required.max()), "Poisson bound", orient="v")
    fs.emphasis_lines(ax, x, series, focal="spliced-matched", tier2=["upper bound"], labels=False)
    for s_, ys in series.items():
        fs.dots(ax, x, ys, colour=fs.INK if s_ == "spliced-matched" else fs.N500, size=fs.MS_DENSE)
    ax.set_xlim(0.3, 3000)
    fs.text.plain_log_axis(ax.xaxis, ticks=[1, 10, 100, 1000])
    ax.set_ylim(0, 100)
    ax.set_yticks([0, 25, 50, 75, 100])
    ax.set_xlabel("TPM in a " + S.stage_label("cyst_noncultured", "tsol").replace(", ", " library, "))
    ax.set_ylabel("Re-detected at simulated\negg depth (%)")
    # direct labels at the line ends (A-085), as in C
    fs.direct_line_labels(ax, x[-1], {"spliced-matched": series["spliced-matched"][-1],
                                      "upper bound": series["upper bound"][-1]}, secondary=("upper bound",))
    return x


def draw_c(ax, c):
    ax.set_xscale("log")
    ax.set_yscale("log")
    x = c.k.to_numpy(float)
    obs, exp_ = c.both.to_numpy(float), c.expected_both_if_independent.to_numpy(float)
    fs.emphasis_lines(ax, x, {"observed": obs, "expected if independent": exp_},
                      focal="observed", tier2=["expected if independent"], labels=False)
    fs.dots(ax, x, obs, colour=fs.INK, size=fs.MS_DENSE)
    fs.dots(ax, x, exp_, colour=fs.N500, filled=False, size=fs.MS_DENSE)
    K = float(c.k[c.chosen_K.astype(bool)].iloc[0])
    fs.ref_line(ax, K, fs.ref_label("chosen_k"), orient="v")
    ax.set_xlim(0.8, 70)
    ax.set_ylim(0.1, 500)
    fs.text.plain_log_axis(ax.xaxis, ticks=[1, 10])
    fs.text.plain_log_axis(ax.yaxis, ticks=[0.1, 1, 10, 100])
    fs.direct_line_labels(ax, x[-1], {"observed": obs[-1], "expected if\nindependent": exp_[-1]})
    ax.set_xlabel("Unique spliced fragments per library (k)")
    ax.set_ylabel("Genes with at least k\nin both libraries")


def main():
    fs.use()
    sc = figio.load("egg_scatter")
    genes = figio.load("egg_evidence_genes")
    nul = figio.load("egg_null_thresholds")
    pw = figio.load("egg_detection_power")
    lad = figio.load("egg_spliced_ladder")
    out = figio.outdir()

    a = data_a(sc, genes, nul)
    e, pb = data_b(pw)
    c = lad[["k", "n_denominator", "rep1", "rep2", "both", "expected_both_if_independent", "chosen_K"]].assign(panel="C")

    fig, _ = fs.figure(fs.W2, HEIGHT_MM, rows=0)
    pg = SD.Page(fig, HEIGHT_MM)
    ax_a = pg.axes(19.0, 9.0, 62.0, 62.0)
    pc, classes = draw_a(ax_a, a)
    ax_b = pg.axes(112.0, 9.0, 36.0, 38.0)
    draw_b(ax_b, e, pb)
    ax_c = pg.axes(112.0, 64.0, 36.0, 37.0)
    draw_c(ax_c, c)
    fs.colourbar(fig, ax_a, cmap=pc.get_cmap(), norm=pc.norm, label="Genes per\nhexagon", ticks=[1, 10, 100, 1000],
                 length_mm=15.0, at_mm=(3.5, 7.5), at_from=(1.0, 0.0))
    kax = pg.key_axes(19.0, 84.0, 75.0, 8.0, of=ax_a)
    k = SD.Key(kax)
    for lv, n in classes:
        k.marker(f"{lv.label} ({fs.n_label(n)})", colour=lv.colour, size=fs.MS_DENSE)
    fs.panel_letters([ax_a, ax_b, ax_c])
    plotted = pd.concat([a, e, pb, c], ignore_index=True)
    if os.environ.get("FIG_PREVIEW"):
        fig.savefig(os.environ["FIG_PREVIEW"], dpi=300)
    fs.save(fig, FIG, data=plotted, outdir=out, colour_scale=None)
    figio.report(FIG)


if __name__ == "__main__":
    figio.main_guard(main, FIG)
