#!/usr/bin/env python
"""18_fig_copy_number_overview.py - per-locus depth ratios in six libraries, genome-wide context and the
library-to-library reproducibility model (agent B2).

(a) every OAF and oncA-like locus (CDS union; GC-corrected all-alignment ratio), one marker per library,
    grey bar = range over the five interpretable libraries; ordered by tier, then by median ratio.
(b) ECDF of the per-gene CDS ratio (median over the three Illumina libraries) for all WBPS genes, genes in
    T. solium orthogroups with >= 10 members, OAF loci and oncA-like loci.
(c) reproducibility: median and 2.5-97.5 % of log2(ratio_A / ratio_B) over 1-kb windows, by bin of the
    geometric-mean ratio, for the same-genotype Peruvian pair and three cross-library pairs.
Outputs: results/read_based/fig_copy_number_overview.{png,pdf}, fig_copy_number_overview_data.tsv
"""
from __future__ import annotations

import importlib.util
from pathlib import Path

import matplotlib.transforms as mtrans
import numpy as np
import pandas as pd


def _load(name):
    spec = importlib.util.spec_from_file_location(name, Path(__file__).with_name(f"{name}.py"))
    m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    return m


dc = _load("19_depth_common")
st = _load("18_figlib")
RES, DEPTH = dc.RES, dc.DEPTH
SUBORD = {"OAF18": 0, "OAF16": 1, "OAF45W": 2, "OAF31": 3}
YMIN, YMAX = 0.05, 40


def tier(r):
    if r["class"] == "oncA_like":
        return 4, "oncA-like"
    if r["subfamily"] != "divergent":
        return 0, "named\ncore"
    if r["class"] == "OAF_orf_fragment":
        return 3, "ORF-only\nfragments"
    if r["completeness"] == "complete":
        return 1, "other\ncomplete"
    return 2, "other modelled loci,\npartial / incomplete"


def main():
    st.setup()
    plt = st.plt
    X = pd.read_csv(RES / "copy_number_cross_library.tsv", sep="\t")
    F = X[X["class"].isin(["OAF_modelled", "OAF_orf_fragment", "oncA_like"])].copy()
    F[["tier_i", "tier"]] = F.apply(lambda r: pd.Series(tier(r)), axis=1)
    F["sub_i"] = F.subfamily_bestseed.map(SUBORD).fillna(9)
    F = F.sort_values(["tier_i", "sub_i", "median_5"], ascending=[True, True, False]).reset_index(drop=True)
    F["x"] = np.arange(len(F)) + F.tier_i * 1.5
    L = pd.read_csv(RES / "locus_depth_copy_number.tsv", sep="\t", low_memory=False,
                    usecols=["sample_id", "class", "feature_type", "norm_all_gc"])
    bn = L[(L["class"] == "busco10_single") & (L.feature_type == "CDS_union") & L.sample_id.isin(dc.INTERPRETABLE)]
    q = bn.groupby("sample_id").norm_all_gc.quantile([0.025, 0.975]).unstack()
    band = (q[0.025].min(), q[0.975].max())

    fig = plt.figure(figsize=(7.2, 6.4))
    gs = fig.add_gridspec(2, 2, height_ratios=[1.3, 1], hspace=0.55, wspace=0.30, top=0.87, bottom=0.08, left=0.09, right=0.99)
    ax = fig.add_subplot(gs[0, :])
    ax.set_yscale("log")
    ax.axhspan(*band, color=st.NULLBAND, lw=0, zorder=0)
    ax.axhline(1, color=st.TEXT2, lw=0.5, ls=(0, (2, 2)), zorder=1)
    for r in F.itertuples():
        ax.plot([r.x, r.x], [max(r.min_5, YMIN), r.max_5], color="#bdbdbd", lw=1.6, solid_capstyle="round", zorder=2)
    off = dict(zip(st.ORDER, np.linspace(-0.3, 0.3, len(st.ORDER))))
    for run in st.ORDER:
        col, mk, filled, ls, lab = st.LIBSTYLE[run]
        y = np.clip(F[f"ratio_{run}"].values, YMIN, YMAX)
        kw = dict(color=col, mfc=col if filled else "white", mec=col, mew=0.7)
        ax.plot(F.x + off[run], y, ls="none", marker=mk, ms=3.2 if run != "SRR644531" else 2.6, alpha=1 if run != "SRR644531" else 0.6,
                label=lab, zorder=3, **kw)
    # repeat-annotated loci and tier labels
    rep = F.repeat_frac.astype(float) >= 0.5
    trans = mtrans.blended_transform_factory(ax.transData, ax.transAxes)
    ax.plot(F.x[rep], np.full(rep.sum(), -0.035), ls="none", marker="s", ms=2.2, color=st.TEXT, zorder=4, transform=trans,
            clip_on=False, label="locus CDS >= 50 % RepeatMasker-annotated")
    for ti, g in F.groupby("tier_i"):
        ax.text(g.x.mean(), YMAX * 1.1, f"{g.tier.iloc[0]} ({len(g)})", ha="center", va="bottom", fontsize=6.5, color=st.TEXT, linespacing=1.0)
        if ti > 0:
            ax.axvline(g.x.min() - 1.25, color=st.GRID, lw=0.8, zorder=0)
    lab_ = {"tsol_wbps:L050": "TSOL18", "tsol_wbps:L079": "TSOL16", "tsol_wbps:L012": "Tso31", "tsol_wbps:L013": "L013",
            "tsol_wbps:L111": "L111", "tsol_wbps:L011": "L011", "tsol_wbps:L014": "L014", "tsol_wbps:L047": "L047",
            "tsol_wbps:L119": "L119", "tsol_wbps:O185": "O185"}
    nm = F[F.parent.isin(lab_)]
    ax.set_xlim(F.x.min() - 1, F.x.max() + 1)
    ax.set_ylim(YMIN, YMAX)
    ax.set_xticks(nm.x.values)
    ax.set_xticklabels([lab_[p_] for p_ in nm.parent], rotation=90, fontsize=6)
    ax.tick_params(axis="x", length=0, pad=9)
    ax.spines["bottom"].set_visible(False)
    ax.set_yticks([0.1, 0.5, 1, 2, 5, 10, 20])
    ax.set_yticklabels(["0.1", "0.5", "1", "2", "5", "10", "20"])
    ax.set_ylabel("Depth / single-copy depth\n(CDS, GC-corrected)")
    ax.text(1.0, -0.06, f"{len(F)} loci, ordered by tier, then by median ratio", transform=ax.transAxes, ha="right", va="top",
            fontsize=6.5, color=st.TEXT2)
    st.panel_letter(ax, "a", x=-0.06, y=1.07)
    h, l = ax.get_legend_handles_labels()
    fig.legend(h, l, loc="upper center", ncol=3, bbox_to_anchor=(0.53, 1.0), frameon=False, handletextpad=0.3, columnspacing=1.0,
               fontsize=6.5)

    # ---------------- (b) ECDF ----------------
    bx = fig.add_subplot(gs[1, 0])
    G = None
    for run in dc.ILLUMINA:
        g = pd.read_csv(DEPTH / run / "gene_ratios.tsv.gz", sep="\t", usecols=["parent", "norm_all_gc"]).set_index("parent")
        G = g.rename(columns={"norm_all_gc": run}) if G is None else G.join(g.rename(columns={"norm_all_gc": run}))
    G["median_illumina"] = G[dc.ILLUMINA].median(axis=1)
    orth = pd.read_csv(dc.REPO / "results/orthology/tsol_gene_orthology.tsv", sep="\t", usecols=["gene_id", "n_tsol_wbps"]).set_index("gene_id")
    G = G.join(orth)
    sets = [("all WBPS genes", G.median_illumina.values, st.GREY, "-", 1.2),
            ("orthogroups >= 10 genes", G[G.n_tsol_wbps >= 10].median_illumina.values, st.TEXT2, "--", 1.0),
            ("OAF loci", F[F["class"] != "oncA_like"].median_illumina.values, st.TEXT, "-", 1.6),
            ("oncA-like loci", F[F["class"] == "oncA_like"].median_illumina.values, st.TEXT, ":", 1.6)]
    ecdf_rows = []
    bx.axvspan(*band, color=st.NULLBAND, lw=0, zorder=0)
    for lab, v, col, ls, lw in sets:
        v = np.sort(v[np.isfinite(v)])
        y = np.arange(1, len(v) + 1) / len(v)
        bx.step(np.clip(v, 0.05, 100), y, where="post", color=col, ls=ls, lw=lw, label=f"{lab} ({len(v):,})")
        ecdf_rows += [dict(panel="b", set=lab, ratio=a, ecdf=b_) for a, b_ in zip(v, y)]
        bx.text(1.02, 0, "", transform=bx.transAxes)
    bx.set_xscale("log")
    bx.set_xlim(0.2, 50)
    bx.set_xticks([0.25, 0.5, 1, 1.5, 2, 5, 10, 20, 50])
    bx.set_xticklabels(["0.25", "0.5", "1", "1.5", "2", "5", "10", "20", "50"])
    bx.axvline(1.5, color=st.TEXT2, lw=0.5, ls=(0, (2, 2)))
    bx.set_xlabel("Depth / single-copy depth\n(CDS; median of the 3 Illumina libraries)")
    bx.set_ylabel("Cumulative fraction of genes / loci")
    bx.legend(loc="lower right", fontsize=6, handlelength=1.6, handletextpad=0.4, bbox_to_anchor=(1.04, 0.0))
    st.panel_letter(bx, "b", x=-0.16, y=1.04)

    # ---------------- (c) reproducibility ----------------
    cx = fig.add_subplot(gs[1, 1])
    R = pd.read_csv(RES / "library_reproducibility.tsv", sep="\t")
    R = R[(R.target_set == "window_1kb") & (R.ratio_type == "all_gc")]
    pairs = [("SRR650708", "SRR646564", st.ORANGE, "s", True, "Peru1 MP / PE (same genotype)"),
             ("SRR522869", "SRR524725", st.AQUA, "o", True, "Mex 454 Ti / GA IIx"),
             ("SRR522868", "SRR524725", st.AQUA, "^", False, "Mex 454 GS20 pool / GA IIx"),
             ("SRR646564", "SRR524725", st.BLUE, "D", False, "Peru1 PE / Mex GA IIx")]
    bins = ["0.8-1.2", "1.2-1.5", "1.5-2.5", "2.5-5", "5-10", ">10"]
    cx.axhline(0, color=st.TEXT2, lw=0.6)
    rep_rows = []
    for k, (a, b, col, mk, filled, lab) in enumerate(pairs):
        g = R[(R.A == a) & (R.B == b)].set_index("gm_bin").reindex(bins)
        xs = np.arange(len(bins)) + (k - 1.5) * 0.17
        cx.errorbar(xs, g.median_log2, yerr=[g.median_log2 - g.q2_5, g.q97_5 - g.median_log2], fmt=mk, ms=3.5, color=col,
                    mfc=col if filled else "white", mec=col, mew=0.8, elinewidth=0.8, capsize=0, label=lab)
        for bb, r in g.iterrows():
            rep_rows.append(dict(panel="c", pair=lab, A=a, B=b, gm_bin=bb, n=r.n, median_log2=r.median_log2, q2_5=r.q2_5, q97_5=r.q97_5))
    cx.set_xticks(range(len(bins)))
    cx.set_xticklabels(bins)
    cx.set_xlabel("Geometric-mean ratio of the two libraries\n(1-kb windows)")
    cx.set_ylabel("log2(ratio A / ratio B)")
    cx.set_ylim(-2.2, 2.9)
    cx.legend(loc="upper left", fontsize=6, handletextpad=0.3, borderaxespad=0.2, ncol=2, columnspacing=0.8)
    st.panel_letter(cx, "c", x=-0.16, y=1.04)

    # ---------------- data ----------------
    a_rows = []
    for r in F.itertuples():
        for run in dc.USABLE:
            a_rows.append(dict(panel="a", locus=r.parent, x=r.x, tier=r.tier, cls=r._2 if False else F.loc[r.Index, "class"],
                               subfamily=r.subfamily, named_antigen=r.named_antigen if isinstance(r.named_antigen, str) else "",
                               repeat_frac=r.repeat_frac, sample_id=run, ratio=getattr(r, f"ratio_{run}"), min_5=r.min_5, max_5=r.max_5,
                               null_band_lo=band[0], null_band_hi=band[1]))
    pd.concat([pd.DataFrame(a_rows), pd.DataFrame(ecdf_rows), pd.DataFrame(rep_rows)], ignore_index=True).to_csv(
        RES / "fig_copy_number_overview_data.tsv", sep="\t", index=False, float_format="%.4f")
    st.save(fig, str(RES / "fig_copy_number_overview"))
    print("band", band, "loci", len(F), "genes", len(G))


if __name__ == "__main__":
    main()
