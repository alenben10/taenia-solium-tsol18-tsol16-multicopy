#!/usr/bin/env python3
"""Module 13, step 9: figure of family-member expression by stage, from the tidy table
results/xspecies_expression/fig_family_stage_data.tsv (+ family_vs_baseline.tsv for the panel titles).
One panel per species; rows = OAF and oncA-like members (H. microstoma: orthogroup co-members) grouped by
subfamily HMM and sorted by descriptive enrichment; columns = stages with n and label verification;
colour = log10(mean TPM + 1) on a single-hue sequential ramp; left strip = subfamily; right column = call
symbol. Stages containing an excluded run are hatched and marked with an asterisk.
Usage: python3 -I 09_figure.py <repo_root>
"""
import sys
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap, BoundaryNorm
from matplotlib.patches import Patch, Rectangle

root = Path(sys.argv[1]) if len(sys.argv) > 1 else Path(__file__).resolve().parents[2]
OUT = root / "results/xspecies_expression"
SUBFAM_ORDER = ["OAF18", "OAF16", "OAF45W", "OAF31", "OAF95", "OAFhtB", "OAFhtA"]
COL = {"OAF18": "#257de0", "OAF16": "#f47230", "OAF45W": "#00b894", "OAF31": "#f2a600", "OAF95": "#ee7fac",
       "OAFhtB": "#008a17", "OAFhtA": "#6a4ce2", "other": "#9c9c9c"}
LAB = {"OAF18": "18-kDa type", "OAF16": "16-kDa type", "OAF45W": "45W type", "OAF31": "Tso31 type", "OAF95": "EG95 type",
       "OAFhtB": "oncB type", "OAFhtA": "oncA-like (separate group)", "other": "H. microstoma HOG co-member"}
SYM = {"oncosphere_enriched": "▲", "oncosphere_expressed_not_enriched": "●", "other_stage_max": "▼", "not_expressed": ""}
SEQ = ["#ffffff", "#cce3fd", "#9dc8f7", "#6aabf1", "#338ced", "#2370cd", "#1757ac", "#0e3d7e"]
TEXT, TEXT2 = "#191919", "#666666"
SPN = {"tmul": "T. multiceps", "emul": "E. multilocularis", "egra": "E. granulosus", "hmic": "H. microstoma"}
STAGE_SHORT = {"oncosphere": "Onc", "protoscolex": "Pro", "cyst_wall": "Cyst", "adult_scolex_neck": "Snp",
               "adult_immature_mature_proglottids": "Imp", "adult_gravid_proglottids": "Grp*egg", "adult_whole": "Adu*egg",
               "oncosphere_nonactivated": "Onc-NA", "oncosphere_activated": "Onc-A", "metacestode_4wk_in_vivo": "Met4wk",
               "metacestode_cultured": "MetCult", "adult": "Adult", "oncosphere_in_egg": "Egg/Onc", "cysticercoid": "Cysticercoid"}


def main():
    d = pd.read_csv(OUT / "fig_family_stage_data.tsv", sep="\t")
    base = pd.read_csv(OUT / "family_vs_baseline.tsv", sep="\t")
    d["sf"] = d.subfamily.where(d.subfamily.isin(SUBFAM_ORDER), "other")
    d["callb"] = d.call.str.replace(r"^other_stage_max:.*", "other_stage_max", regex=True)
    tags = [t for t in ["tmul", "emul", "egra", "hmic"] if t in set(d.species_tag)]
    nrows = {t: d[d.species_tag == t].gene_id.nunique() for t in tags}
    plt.rcParams.update({"font.size": 6.5, "font.family": "DejaVu Sans", "pdf.fonttype": 42, "axes.edgecolor": TEXT2})
    fig = plt.figure(figsize=(12, 0.075 * max(nrows.values()) + 2.4))
    widths = [len(d[d.species_tag == t].stage.unique()) + 2.5 for t in tags]
    gs = fig.add_gridspec(1, len(tags), width_ratios=widths, wspace=0.55, bottom=0.07, top=0.95)
    cmap = LinearSegmentedColormap.from_list("seq", SEQ[1:], N=7); cmap.set_under(SEQ[0]); cmap.set_bad("#e6e6e6")
    bounds = [0.0001, 0.3, 0.6, 1.0, 1.5, 2.0, 3.0, 5.0]; norm = BoundaryNorm(bounds, cmap.N)
    for k, t in enumerate(tags):
        ax = fig.add_subplot(gs[0, k])
        x = d[d.species_tag == t]
        stages = list(dict.fromkeys(x.stage))
        piv = x.pivot(index="gene_id", columns="stage", values="mean_tpm").reindex(columns=stages)
        meta = x.drop_duplicates("gene_id").set_index("gene_id")
        onc_cols = [s for s in stages if s.startswith("oncosphere")]
        enr = meta.reindex(piv.index)["enr"] if "enr" in meta.columns else np.log2((piv[onc_cols].max(axis=1) + 1) / (piv[[s for s in stages if s not in onc_cols]].max(axis=1) + 1))
        meta["ord"] = meta.sf.map({s: i for i, s in enumerate(SUBFAM_ORDER + ["other"])})
        order = meta.assign(e=enr).sort_values(["ord", "e"], ascending=[True, False]).index
        m = np.log10(piv.loc[order].values + 1)
        ax.imshow(np.ma.masked_invalid(np.where(m <= 0, -1, m)), aspect="auto", cmap=cmap, norm=norm, interpolation="nearest")
        n = len(order)
        for j, s in enumerate(stages):
            fl = x[x.stage == s].stage_flag.fillna("").iloc[0]
            if "excluded_run" in fl:
                ax.add_patch(Rectangle((j - 0.5, -0.5), 1, n, fill=False, hatch="////", edgecolor=TEXT2, lw=0))
        # subfamily strip and call symbols
        for i, g in enumerate(order):
            ax.add_patch(Rectangle((-1.45, i - 0.5), 0.6, 1, color=COL[meta.loc[g, "sf"]], clip_on=False, lw=0))
            ax.text(len(stages) - 0.3, i, SYM.get(meta.loc[g, "callb"], ""), va="center", ha="left", fontsize=5, color=TEXT)
        labs = []
        for s in stages:
            r = x[x.stage == s].iloc[0]
            fl = str(r.stage_flag)
            labs.append(f"{STAGE_SHORT.get(s, s)}{'*' if 'excluded_run' in fl else ''}{' (low map)' if 'low_mapping' in fl else ''}\nn={int(r.n)}"
                        f"{'' if r.stage_verified == 'archive' else ' (' + r.stage_verified + ')'}")
        ax.set_xticks(range(len(stages))); ax.set_xticklabels(labs, rotation=90, fontsize=6)
        ax.set_yticks([]); ax.set_xlim(-1.5, len(stages) + 0.6); ax.set_ylim(n - 0.5, -0.5)
        for sp in ("top", "right", "left"):
            ax.spines[sp].set_visible(False)
        fam = base[(base.species_tag == t) & (base.threshold == "2-fold")].set_index("gene_set")
        def line(gs_, lab):
            if gs_ not in fam.index:
                return None
            r = fam.loc[gs_]
            return f"{lab}: {int(r.n_enriched_expressed)}/{int(r.n_expressed)} expr. enriched"
        g_ = fam.loc["genome_expressed_genes"]
        tl = [f"{SPN[t]} ({n} genes)"] + [s for s in (line("OAF_all", "OAF"), line("oncA_like_all", "oncA-like")) if s] + \
             [f"genome: {g_.frac_enriched_of_expressed * 100:.1f} % of {int(g_.n_expressed)} expr."]
        ax.set_title("\n".join(tl), fontsize=6.5, loc="left", color=TEXT)
    # legends
    lh = [Patch(color=COL[s], label=LAB[s]) for s in SUBFAM_ORDER + ["other"] if s in set(d.sf)]
    fig.legend(handles=lh, loc="lower left", bbox_to_anchor=(0.06, -0.02), ncol=4, frameon=False, fontsize=6.5, title="Subfamily (best HMM)")
    sm = plt.cm.ScalarMappable(cmap=cmap, norm=norm)
    cax = fig.add_axes([0.62, 0.005, 0.2, 0.01])
    cb = fig.colorbar(sm, cax=cax, orientation="horizontal", extend="min")
    cb.set_label("log10(mean TPM + 1); white = 0", fontsize=6.5)
    fig.text(0.84, -0.025, "▲ oncosphere-enriched (>= 2-fold, >= 1 TPM)\n● oncosphere-expressed, not enriched\n"
             "▼ max in another stage\nblank: not expressed (< 1 TPM)\n* / hatched: stage contains a run excluded\n  from calls (< 1 M fragments)\n"
             "*egg: library contains eggs\nlow map: salmon mapping rate < 30 %", fontsize=6, va="bottom", color=TEXT)
    for ext in ("png", "pdf"):   # no CreationDate in the PDF, so that re-runs are byte-identical
        fig.savefig(OUT / f"fig_family_stage_heatmap.{ext}", dpi=300, bbox_inches="tight",
                    metadata={"CreationDate": None} if ext == "pdf" else None)
    print("figure written", file=sys.stderr)


if __name__ == "__main__":
    main()
