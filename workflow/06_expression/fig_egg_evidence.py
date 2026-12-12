#!/usr/bin/env python3
"""Figure for the calibrated egg evidence (brief A). Regenerated from tidy TSVs that this script also writes.

Panel A: unique exon fragments per gene in egg_rep1 vs egg_rep2 (log scale, +1), coloured by egg-evidence class group,
         with the primary-null q99 thresholds of the 500-999 nt length class (dashed) and TSOL18 labelled.
Panel B: detection power (step 18, empirical thinning of the non-cultured cyst library SRR32203151): fraction of genes
         re-detected per cyst TPM bin, for class a (spliced, replicated) and spliced in >= 1 library (a, b1, b2), under the two egg
         mRNA-depth definitions.
Panel C (fix-back wave 2): the recommended spliced-read scale. Unique spliced fragments on annotated introns, egg_rep1 vs
         egg_rep2 (+1, log), for assessable multi-exon genes with >= 1 spliced fragment in either library, coloured by
         egg_rna_evidence; dashed lines = K (egg_spliced_support_ladder.tsv).
Outputs: results/expression/fig_egg_evidence.{png,pdf}, fig_egg_evidence_scatter_data.tsv, fig_egg_evidence_power_data.tsv,
         fig_egg_evidence_spliced_data.tsv
Usage: python3 -I fig_egg_evidence.py
"""
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parents[2]; RES = ROOT / "results/expression"
GROUP = {"a_spliced_replicated": "spliced (a, b1, b2)", "b1_spliced_both_exon_not_above_background": "spliced (a, b1, b2)",
         "b2_spliced_one_library": "spliced (a, b1, b2)", "c1_unspliced_replicated_multiexon": "unspliced, above background (c, d)",
         "c2_unspliced_replicated_singleexon": "unspliced, above background (c, d)", "d_unspliced_one_library": "unspliced, above background (c, d)",
         "e1_coverage_not_above_local_background": "not above background (e1, e)", "e_not_above_background": "not above background (e1, e)",
         "f_not_assessable": "not assessable (f)"}
COLORS = {"spliced (a, b1, b2)": "#257de0", "unspliced, above background (c, d)": "#f47230",
          "not above background (e1, e)": "#b4b4b4", "not assessable (f)": "#6e6e6e"}
ORDER = ["not assessable (f)", "not above background (e1, e)", "unspliced, above background (c, d)", "spliced (a, b1, b2)"]
RNA_COLORS = {"spliced_replicated_strong": "#0b3d91", "spliced_replicated": "#257de0", "spliced_one_library": "#9cc3ef"}


def main():
    g = pd.read_csv(RES / "egg_evidence_genes.tsv", sep="\t")
    sc = g[["gene_id", "exonic_length", "length_class", "exon_frag_unique_rep1", "exon_frag_unique_rep2",
            "spliced_frag_unique_rep1", "spliced_frag_unique_rep2", "egg_evidence_class"]].copy()
    sc["class_group"] = sc.egg_evidence_class.map(GROUP)
    sc.to_csv(RES / "fig_egg_evidence_scatter_data.tsv", sep="\t", index=False)
    thr = pd.read_csv(RES / "egg_null_thresholds.tsv", sep="\t")
    thr = thr[(thr.null_variant == "primary_2kb") & (thr.length_class == "500-999")].set_index("library").q99
    p = pd.read_csv(RES / "egg_detection_power.tsv", sep="\t")
    p = p[(p.approach == "empirical_thinning") & (p.source_library == "cyst_noncultured_rep1") & (p.length_class == "all") &
          p.criterion.isin(["class_a_spliced_replicated", "class_a_or_b_spliced"])].copy()
    p.to_csv(RES / "fig_egg_evidence_power_data.tsv", sep="\t", index=False)

    lad = pd.read_csv(RES / "egg_spliced_support_ladder.tsv", sep="\t"); K = int(lad.k[lad.chosen_K.astype(bool)].iloc[0])
    sp = g[(g.egg_rna_evidence.isin(list(RNA_COLORS))) & (g.egg_spliced_max_unique >= 1)][
        ["gene_id", "exonic_length", "n_introns_annotated", "spliced_frag_unique_rep1", "spliced_frag_unique_rep2", "egg_spliced_min_unique",
         "egg_rna_evidence", "egg_evidence_class"]].copy()
    sp.to_csv(RES / "fig_egg_evidence_spliced_data.tsv", sep="\t", index=False)
    n_nospl = int((g.egg_rna_evidence == "no_spliced_read_multiexon").sum())

    plt.rcParams.update({"font.size": 8, "axes.spines.top": False, "axes.spines.right": False, "axes.edgecolor": "#6e6e6e",
                         "axes.labelcolor": "#222222", "xtick.color": "#444444", "ytick.color": "#444444"})
    fig, ax = plt.subplots(1, 3, figsize=(10.8, 4.6), gridspec_kw={"width_ratios": [1, 1.15, 1]})
    a = ax[0]
    for grp in ORDER:
        d = sc[sc.class_group == grp]
        a.scatter(d.exon_frag_unique_rep1 + 1, d.exon_frag_unique_rep2 + 1, s=8 if grp.startswith("spliced") else 4,
                  c=COLORS[grp], edgecolors="white" if grp.startswith("spliced") else "none", linewidths=0.4,
                  label=f"{grp} (n = {len(d)})", zorder=3 if grp.startswith("spliced") else 2)
    a.set_xscale("log"); a.set_yscale("log")
    a.axvline(thr["egg_rep1"] + 1, ls="--", lw=0.8, c="#6e6e6e"); a.axhline(thr["egg_rep2"] + 1, ls="--", lw=0.8, c="#6e6e6e")
    a.text(thr["egg_rep1"] * 1.15, 3e4, "null q99\n(500-999 nt)", fontsize=6.5, color="#444444")
    t = sc[sc.gene_id == "TsM_000390400"]
    if len(t):
        a.annotate("TSOL18", (t.exon_frag_unique_rep1.iloc[0] + 1, t.exon_frag_unique_rep2.iloc[0] + 1), xytext=(-38, 8),
                   textcoords="offset points", fontsize=7, arrowprops=dict(arrowstyle="-", lw=0.6, color="#444444"))
    a.set_xlabel("egg library 1: unique exon fragments + 1"); a.set_ylabel("egg library 2: unique exon fragments + 1")
    a.set_title("A  WBPS19 genes, egg libraries (n = 2)", loc="left", fontsize=8.5, pad=12)
    a.legend(fontsize=6, frameon=False, loc="upper center", bbox_to_anchor=(0.5, -0.2), ncol=1, markerscale=1.5)
    b = ax[1]
    bins = list(dict.fromkeys(p.tpm_bin))
    x = np.arange(len(bins))
    styles = {("class_a_spliced_replicated", "spliced_matched"): ("#257de0", "-", "class a, spliced-matched depth"),
              ("class_a_spliced_replicated", "upper_bound_all_exon_fragments"): ("#257de0", ":", "class a, upper-bound depth"),
              ("class_a_or_b_spliced", "spliced_matched"): ("#f47230", "-", "spliced in >= 1 library (a, b1, b2), spliced-matched depth"),
              ("class_a_or_b_spliced", "upper_bound_all_exon_fragments"): ("#f47230", ":", "spliced in >= 1 library (a, b1, b2), upper-bound depth")}
    for (cr, dd), (col, ls, lab) in styles.items():
        d = p[(p.criterion == cr) & (p.depth_definition == dd)].set_index("tpm_bin").reindex(bins)
        b.plot(x, d.fraction_detected, ls=ls, lw=2, c=col, marker="o", ms=4, label=lab)
    b.set_xticks(x); b.set_xticklabels([s.replace("[", "").replace(")", "").replace(", ", "-").replace("1000.0-1000000000.0", ">=1000").replace(".0", "") for s in bins],
                                       rotation=45, ha="right")
    b.set_ylim(-0.02, 1.02); b.set_xlabel("TPM in the clean cyst library (bin)"); b.set_ylabel("fraction of genes re-detected")
    b.grid(axis="y", color="#e6e6e6", lw=0.6); b.set_axisbelow(True)
    b.set_title("B  Detection power at egg depth", loc="left", fontsize=8.5, pad=12)
    b.text(0.0, 1.0, "non-cultured cyst SRR32203151 thinned; multi-exon genes", transform=b.transAxes, fontsize=6.5, color="#444444", va="bottom")
    b.legend(fontsize=6, frameon=False, loc="upper center", bbox_to_anchor=(0.5, -0.33), ncol=1)
    c = ax[2]
    for lev in reversed(list(RNA_COLORS)):
        d = sp[sp.egg_rna_evidence == lev]
        c.scatter(d.spliced_frag_unique_rep1 + 1, d.spliced_frag_unique_rep2 + 1, s=9, c=RNA_COLORS[lev], edgecolors="white", linewidths=0.4,
                  label=f"{lev} (n = {len(d)})", zorder=3)
    c.set_xscale("log"); c.set_yscale("log")
    c.axvline(K + 1, ls="--", lw=0.8, c="#6e6e6e"); c.axhline(K + 1, ls="--", lw=0.8, c="#6e6e6e")
    c.text(K + 1.3, 1.05, f"K = {K}", fontsize=6.5, color="#444444")
    t = sp[sp.gene_id == "TsM_000390400"]
    if len(t):
        c.annotate("TSOL18", (t.spliced_frag_unique_rep1.iloc[0] + 1, t.spliced_frag_unique_rep2.iloc[0] + 1), xytext=(-38, 6),
                   textcoords="offset points", fontsize=7, arrowprops=dict(arrowstyle="-", lw=0.6, color="#444444"))
    c.set_xlabel("egg library 1: unique spliced fragments + 1"); c.set_ylabel("egg library 2: unique spliced fragments + 1")
    c.set_title("C  Spliced reads on annotated introns", loc="left", fontsize=8.5, pad=12)
    c.text(0.0, 1.0, f"multi-exon genes; {n_nospl} with no spliced read not shown", transform=c.transAxes, fontsize=6.5, color="#444444", va="bottom")
    c.legend(fontsize=6, frameon=False, loc="upper center", bbox_to_anchor=(0.5, -0.2), ncol=1, markerscale=1.5)
    fig.tight_layout()
    for ext in ("png", "pdf"):
        fig.savefig(RES / f"fig_egg_evidence.{ext}", dpi=300)
    print("written")


if __name__ == "__main__":
    main()
