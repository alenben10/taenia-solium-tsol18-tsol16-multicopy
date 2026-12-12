#!/usr/bin/env python
"""18_fig_depth_tracks.py - normalised read depth along the TSOL18, TSOL16 and Tso31/TSO45 contigs in
six libraries (agent B2).

Bins: 200 bp (Illumina), 500 bp (454). Ratio = mean depth in the bin / single-copy baseline of the
library (median BUSCO odb10 CDS depth), divided by the library's window-scale GC curve evaluated at the GC
of the 1-kb context centred on the bin (all alignments, duplicates excluded). Unique-only (MAPQ >= 20, own
baseline and GC curve) is drawn only in bins where it differs from all-alignment by > 10 % (and only for
the Illumina libraries). Null band = union over the five interpretable libraries of the 2.5-97.5 %
range of the same binned ratio in single-copy BUSCO odb10 gene spans (at each library's bin size).
Outputs: results/read_based/fig_read_depth_loci.{png,pdf}, fig_read_depth_loci_data.tsv
"""
from __future__ import annotations

import importlib.util
from pathlib import Path

import numpy as np
import pandas as pd


def _load(name):
    spec = importlib.util.spec_from_file_location(name, Path(__file__).with_name(f"{name}.py"))
    m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    return m


dc = _load("19_depth_common")
st = _load("18_figlib")
RES, DEPTH, TGT = dc.RES, dc.DEPTH, dc.TGT
RNG = np.random.default_rng(18)
BIN = {r: (200 if r in dc.ILLUMINA else 500) for r in dc.USABLE}
C18, C16, C794 = "pathogen_TSM_contig_01408", "pathogen_TSM_contig_02541", "pathogen_TSM_contig_00794"


def gc_fac(curves, run, mode, gc):
    cv = curves[(curves.sample_id == run) & (curves["mode"] == mode) & (curves.scale == "window")]
    lo, hi = cv.gc_fit_range_lo.iloc[0], cv.gc_fit_range_hi.iloc[0]
    return np.interp(np.clip(gc, lo, hi), cv.gc.values, cv.fitted_ratio.values)


def binned(arr_cs, gcs, acs, o, L, b):
    """per-bin mean depth and 1-kb-context GC for a contig at offset o, length L, bin b."""
    st_ = np.arange(0, L, b)
    en = np.minimum(st_ + b, L)
    d = (arr_cs[o + en] - arr_cs[o + st_]) / (en - st_)
    mid = (st_ + en) // 2
    a = np.clip(mid - 500, 0, L)
    e = np.clip(mid + 500, 0, L)
    gc = (gcs[o + e] - gcs[o + a]) / np.maximum(1, acs[o + e] - acs[o + a])
    return st_, en, d, gc


def main():
    st.setup()
    base = pd.read_csv(RES / "sample_baselines.tsv", sep="\t").set_index("sample_id")
    curves = pd.read_csv(RES / "gc_bias_curves.tsv", sep="\t")
    T = pd.read_csv(RES / "targets.tsv", sep="\t", low_memory=False)
    fai = pd.read_csv(TGT / "genome_offsets.tsv", sep="\t").set_index("contig")
    codes, _ = dc.load_concat(dc.REF)
    gcs = dc.prefix(((codes == 2) | (codes == 3)).astype(np.int8))
    acs = dc.prefix((codes > 0).astype(np.int8))
    del codes
    bs = T[(T["class"] == "busco10_single") & (T.feature_type == "gene_span")]
    bs = bs.iloc[RNG.choice(len(bs), 400, replace=False)]
    rows, nullrows = [], []
    for run in dc.USABLE:
        b = BIN[run]
        q0 = np.load(DEPTH / run / "q0.depth.npy", mmap_mode="r")
        q20 = np.load(DEPTH / run / "q20.depth.npy", mmap_mode="r")
        cs0 = dc.prefix(np.asarray(q0, dtype=np.int64))
        cs20 = dc.prefix(np.asarray(q20, dtype=np.int64))
        B0, B20 = base.loc[run, "baseline_all"], base.loc[run, "baseline_unique"]
        for c in (C18, C16, C794):
            o, L = int(fai.loc[c, "offset"]), int(fai.loc[c, "length"])
            s_, e_, d0, gc = binned(cs0, gcs, acs, o, L, b)
            _, _, d20, _ = binned(cs20, gcs, acs, o, L, b)
            r0 = d0 / B0 / gc_fac(curves, run, "all", gc)
            r20 = d20 / B20 / gc_fac(curves, run, "unique", gc)
            for a, e, x, y, g, dd in zip(s_, e_, r0, r20, gc, d0):
                rows.append(dict(sample_id=run, contig=c, bin_start0=a, bin_end=e, bin_bp=b, gc_1kb_context=g, depth_all=dd,
                                 ratio_all_gc=x, ratio_unique_gc=y))
        # null: binned ratio inside single-copy BUSCO gene spans
        vals = []
        for cc, a, e in zip(bs.contig, bs.start0, bs.end):
            o = int(fai.loc[cc, "offset"])
            a, e = int(a), int(e)
            for x in range(a, e - b + 1, b):
                d = (cs0[o + x + b] - cs0[o + x]) / b
                m0, m1 = max(0, x + b // 2 - 500), x + b // 2 + 500
                g = (gcs[o + m1] - gcs[o + m0]) / max(1, acs[o + m1] - acs[o + m0])
                vals.append(d / B0 / gc_fac(curves, run, "all", g))
        v = np.array(vals)
        nullrows.append(dict(sample_id=run, bin_bp=b, n_bins=len(v), null_lo=np.percentile(v, 2.5), null_median=np.median(v),
                             null_hi=np.percentile(v, 97.5)))
        del cs0, cs20
    D = pd.DataFrame(rows)
    N = pd.DataFrame(nullrows)
    interp = N[N.sample_id.isin(dc.INTERPRETABLE)]
    band = (interp.null_lo.min(), interp.null_hi.max())
    D["null_band_lo_union5"], D["null_band_hi_union5"] = band
    D = D.merge(N.rename(columns={"null_lo": "null_lo_own", "null_hi": "null_hi_own"})[["sample_id", "null_lo_own", "null_hi_own"]], on="sample_id")
    D.to_csv(RES / "fig_read_depth_loci_data.tsv", sep="\t", index=False, float_format="%.4f")
    N.to_csv(RES / "fig_read_depth_loci_null.tsv", sep="\t", index=False, float_format="%.4f")

    # ---------------- features ----------------
    def cds(locus):
        r = T[(T.parent == locus) & (T.feature_type == "CDS_union")].iloc[0]
        return dc.str_to_blocks(r.blocks), r.strand

    fig = plt_figure()
    plt = st.plt
    gs0 = fig.add_gridspec(3, 1, hspace=0.42, top=0.90, bottom=0.06)
    panels = [(C18, "a", 18098, 10.0, ["tsol_wbps:L050"]), (C16, "b", 6665, 7.5, ["tsol_wbps:L079"]),
              (C794, "c", 38278, 4.0, ["tsol_wbps:L011", "tsol_wbps:O158", "tsol_wbps:L012", "tsol_wbps:L013", "tsol_wbps:L014"])]
    names = {"tsol_wbps:L050": "TSOL18 (L050)", "tsol_wbps:L079": "TSOL16 (L079)", "tsol_wbps:L011": "L011 TSO45-type",
             "tsol_wbps:O158": "O158", "tsol_wbps:L012": "L012 Tso31", "tsol_wbps:L013": "L013 Tso31-like",
             "tsol_wbps:L014": "L014 TSO45-type"}
    for k, (c, letter, L, ymax, loci) in enumerate(panels):
        sg = gs0[k].subgridspec(2, 1, height_ratios=[3.2, 0.75], hspace=0.06)
        ax = fig.add_subplot(sg[0])
        tr = fig.add_subplot(sg[1], sharex=ax)
        kb = 1000.0
        ax.axhspan(band[0], band[1], color=st.NULLBAND, zorder=0, lw=0)
        ax.axhline(1, color=st.TEXT2, lw=0.5, ls=(0, (2, 2)), zorder=1)
        for run in st.ORDER:
            col, mk, filled, ls, lab = st.LIBSTYLE[run]
            d = D[(D.sample_id == run) & (D.contig == c)]
            x = np.r_[d.bin_start0.values, d.bin_end.values[-1]] / kb
            y = np.r_[d.ratio_all_gc.values, d.ratio_all_gc.values[-1]]
            lw = 0.6 if run == "SRR644531" else 1.0
            ax.step(x, np.clip(y, 0, ymax), where="post", color=col, lw=lw, ls=ls, alpha=0.55 if run == "SRR644531" else 0.95,
                    label=lab, zorder=3 if run != "SRR644531" else 2)
            if run in dc.ILLUMINA:
                yu = d.ratio_unique_gc.values
                diff = np.abs(yu - d.ratio_all_gc.values) > 0.1 * np.maximum(d.ratio_all_gc.values, 0.05)
                yu = np.where(diff, yu, np.nan)
                if np.isfinite(yu).any():   # isolated bins: draw each as a short horizontal segment
                    m_ = np.isfinite(yu)
                    ax.hlines(np.clip(yu[m_], 0, ymax), d.bin_start0.values[m_] / kb, d.bin_end.values[m_] / kb, color=col,
                              lw=1.6, linestyles=(0, (1, 0.6)), zorder=4)
            # clipped bins
            over = d.ratio_all_gc.values > ymax
            if over.any() and run != "SRR644531":
                ax.plot((d.bin_start0.values[over] + d.bin_bp.values[over] / 2) / kb, np.full(over.sum(), ymax * 0.985), ls="none",
                        marker="^", ms=2.5, color=col)
        ax.set_ylim(0, ymax)
        ax.set_xlim(0, L / kb)
        ax.set_ylabel("Depth / single-copy depth")
        st.panel_letter(ax, letter, x=-0.075)
        plt.setp(ax.get_xticklabels(), visible=False)
        ax.tick_params(axis="x", length=0)
        # feature track
        tr.set_ylim(-1.5, 1.6)
        tr.set_yticks([])
        tr.spines["left"].set_visible(False)
        for locus in loci:
            bl, strand = cds(locus)
            a0, e0 = min(a for a, _ in bl), max(e for _, e in bl)
            tr.plot([a0 / kb, e0 / kb], [0, 0], color=st.TEXT2, lw=0.7, zorder=1)
            for a, e in bl:
                tr.add_patch(st.plt.Rectangle((a / kb, -0.45), (e - a) / kb, 0.9, color=st.TEXT, lw=0, zorder=2))
            xm, ha = (a0 + e0) / 2 / kb, "center"
            if a0 < 0.03 * L:
                xm, ha = a0 / kb, "left"
            elif e0 > 0.9 * L:
                xm, ha = e0 / kb, "right"
            yl = -1.05 if locus == "tsol_wbps:O158" else 0.6   # O158 label below the track (no room above)
            tr.text(xm, yl, names[locus] + (" >" if strand == "+" else " <"), ha=ha, va="bottom" if yl > 0 else "center", fontsize=6.5, color=st.TEXT)
        tr.set_xlabel(f"Position on {c.replace('pathogen_TSM_', '')} (kb)" if True else "")
        if c == C18:
            ax.axvspan(0, 5.363, color=st.BLUE, alpha=0.05, lw=0, zorder=0)
            ax.axvline(5.363, color=st.TEXT, lw=0.6, ls="-", zorder=5)
            ax.text(5.363 + 0.15, ymax * 0.97, "tandem-unit junction (5,363 | 5,364):\nclipped reads continue at position 2",
                    fontsize=6.5, color=st.TEXT, va="top")
            ax.annotate("", xy=(0, ymax * 0.955), xytext=(5.363, ymax * 0.955),
                        arrowprops=dict(arrowstyle="<->", lw=0.6, color=st.TEXT))
            ax.text(5.363 / 2, ymax * 0.93, "5,363-bp repeat unit", ha="center", va="top", fontsize=6.5, color=st.TEXT)
            tr.plot([2.240], [-0.95], marker="^", ms=3.5, color=st.TEXT)
            tr.text(2.240 + 0.2, -0.95, "H69Y site (Y69 in 22-30 % of reads)", fontsize=6, color=st.TEXT2, va="center")
        if c == C16:
            for p_ in (4.602, 4.604):
                tr.plot([p_], [-0.95], marker="^", ms=3.5, color=st.TEXT)
            tr.text(4.602 - 0.08, -0.95, "TSOL16B-type sites T37M + Y38H (20-33 % of reads)", fontsize=6, color=st.TEXT2,
                    va="center", ha="right")
        if c == C794:
            ax.axvspan(22.6265, 27.2115, color=st.ORANGE, alpha=0.10, lw=0, zorder=0)
            ax.text((22.6265 + 27.2115) / 2, ymax * 0.93, "4,585-bp deletion in\nPeru genotype 1", ha="center", va="top",
                    fontsize=6.5, color=st.TEXT)
        if k == 0:
            h, l = ax.get_legend_handles_labels()
            fig.legend(h, l, loc="upper center", ncol=2, bbox_to_anchor=(0.5, 0.995), frameon=False, handlelength=2.6,
                       columnspacing=1.5)
    st.save(fig, str(RES / "fig_read_depth_loci"))
    print("band", band)
    print(N.to_string())


def plt_figure():
    return st.plt.figure(figsize=(7.2, 8.6))


if __name__ == "__main__":
    main()
