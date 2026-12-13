#!/usr/bin/env python
"""44: tidy data for the TSOL18 locus figure (round 2, S1-01 / S2-14) and a plain quick-look PNG.

Outputs (results/read_based/; column dictionary in workflow/12_reads/README_r2_locus.md):
  r2_fig_tsol18_locus_depth.tsv          200-bp bins of contig_01408 x library: raw depth (module mosdepth arrays,
                                         duplicates excluded), ratio to the library's BUSCO baseline, the same with
                                         the module's window GC correction (1-kb-context GC), MAPQ>=20 ratio, GC, Ns
  r2_fig_tsol18_locus_junction_arcs.tsv  junction x library: from/to positions, orientation, class, split reads,
                                         copies per haploid genome with NB interval, k-mer copies with interval
  r2_fig_tsol18_locus_variants.tsv       every position with alt fraction >= 0.1 and >= 4 alt reads in any Illumina
                                         library (pysam count_coverage, base quality >= 13, duplicates / secondary /
                                         supplementary / QC-fail excluded; SNVs only), counts in all libraries;
                                         READS (each mate), column count_definition; the canonical FRAGMENT counts
                                         of the published sites are in r2_variant_counts_summary.tsv
  r2_fig_tsol18_locus_features.tsv       unit, partial unit ends, CDS exons, N positions, flank sub-segments,
                                         spacer pieces, H69Y, T. multiceps alignment blocks (referee PAF)
  r2_fig_tsol18_models_schematic.tsv     drawable segment lists of the arrangement models with their status
  r2_fig_tsol18_locus_quicklook.png      quick look only (not the final figure)
Inputs: outputs of 40, 41, 42; data/reads/depth/<RUN>/q0,q20.depth.npy; BAMs; the referee PAF.
Command (repo root): nice -n 10 python workflow/12_reads/44_fig_tsol18_locus_data.py
"""
from __future__ import annotations

import importlib.util
from pathlib import Path

import numpy as np
import pandas as pd

_s = importlib.util.spec_from_file_location("lc", Path(__file__).with_name("49_r2_locus_common.py"))
lc = importlib.util.module_from_spec(_s)
_s.loader.exec_module(lc)

BIN = 200
RES = lc.RES
ARC_CLASSES = ["HT", "EF", "INV_4610", "INV_5061", "SPACER", "CONTIG_END"]


def depth_table():
    base = pd.read_csv(lc.BASELINES, sep="\t").set_index("sample_id")
    s = lc.seq(lc.C18)
    L = len(s)
    st = np.arange(0, L, BIN)
    en = np.minimum(st + BIN, L)
    gctx = lc.context_gc(lc.C18, st, en)
    rows = []
    for run in lc.RUNS:
        d0 = lc.contig_depth(run, lc.C18, "q0")
        d20 = lc.contig_depth(run, lc.C18, "q20")
        fac = lc.module_gc_factor(run, gctx)
        B0, B20 = base.loc[run, "baseline_all"], base.loc[run, "baseline_unique"]
        for i, (a, e) in enumerate(zip(st, en)):
            dd = d0[a:e].mean()
            ns = [str(a + 1 + j) for j, c in enumerate(s[a:e]) if c == "N"]
            rows.append(dict(contig=lc.C18, bin_start1=a + 1, bin_end=e, library=run,
                             library_label=lc.LIB[run]["label"], platform=lc.LIB[run]["platform"],
                             depth_mean=dd, baseline=B0, ratio=dd / B0, ratio_gc_corrected=dd / B0 / fac[i],
                             ratio_mapq20=d20[a:e].mean() / B20, gc_bin=lc.gc_frac(s[a:e]), gc_ctx1kb=gctx[i],
                             n_positions=";".join(ns),
                             region=("unit" if e <= 5363 else "flank" if a >= 5364 else "boundary")))
    return pd.DataFrame(rows)


def arcs():
    cen = pd.read_csv(RES / "r2_tsol18_junction_census.tsv", sep="\t")
    kp = RES / "r2_tsol18_junction_kmer_copies.tsv"
    km = pd.read_csv(kp, sep="\t") if kp.exists() else pd.DataFrame(columns=["library", "feature", "copies"])
    km = km[km.get("feature_type", pd.Series(dtype=str)) == "junction"] if len(km) else km
    x = cen[(cen.evidence_type == "split_reads") & cen.junction_class.isin(ARC_CLASSES)].copy()
    p = cen[(cen.evidence_type == "read_pairs") & (cen.junction_id == "CENTER_4611_5062")].copy()
    x = pd.concat([x, p], ignore_index=True)
    out = []
    for _, r in x.iterrows():
        k = km[(km.library == r.library) & (km.feature == r.junction_id)] if len(km) else km
        out.append(dict(junction_id=r.junction_id, junction_class=r.junction_class, library=r.library,
                        library_label=r.library_label, from_contig=r.bp1_contig, from_pos=r.bp1_pos,
                        from_side=r.bp1_side, to_contig=r.bp2_contig, to_pos=r.bp2_pos, to_side=r.bp2_side,
                        orientation=r.orientation, insert_nt=r.insert_nt, evidence=r.evidence_type, reads=r.n,
                        reads_fwd=r.get("n_fwd"), reads_rev=r.get("n_rev"), reads_dup=r.n_dup,
                        copies=r.copies, copies_lo95=r.copies_lo95, copies_hi95=r.copies_hi95,
                        kmer_copies=(k.copies.iloc[0] if len(k) else np.nan),
                        kmer_copies_lo95=(k.copies_lo95.iloc[0] if len(k) else np.nan),
                        kmer_copies_hi95=(k.copies_hi95.iloc[0] if len(k) else np.nan),
                        kmer_usable=(k.kmer_usable.iloc[0] if len(k) else ""),
                        library_note=r.library_note))
    return pd.DataFrame(out)


# Counts of this table are READS, not fragments (a locus profile over every variable position): each mate of a pair
# counts, base quality >= 13. They are NOT the canonical fragment counts of the published-variant sites
# (r2_variant_counts_summary.tsv; definition in r2_variant_count_definition.tsv; differences explained in
# r2_variant_count_reconciliation.tsv). The column says so on every row (final integration, 2026-12-13).
COUNT_DEFINITION = ("reads (pysam count_coverage): each mate of a pair counted separately (overlapping mates twice), "
                    "base quality >= 13, MAPQ >= 0, duplicate / secondary / supplementary / QC-fail records excluded, "
                    "SNV bases only; NOT the canonical fragment count (r2_variant_count_definition.tsv)")


def variants():
    s = lc.seq(lc.C18)
    L = len(s)
    cds = lc.TSOL18_CDS

    def cb(r):
        return not (r.is_duplicate or r.is_secondary or r.is_supplementary or r.is_qcfail or r.is_unmapped)

    cov = {}
    for run in lc.RUNS:
        a = np.array(lc.bam(run).count_coverage(lc.C18, 0, L, quality_threshold=13, read_callback=cb))
        cov[run] = a  # 4 x L (A, C, G, T)
    keep = set()
    idx = {"A": 0, "C": 1, "G": 2, "T": 3}
    for run in lc.ILLUMINA:
        a = cov[run]
        tot = a.sum(0)
        for i in range(L):
            if s[i] not in idx or tot[i] == 0:
                continue
            alt = tot[i] - a[idx[s[i]], i]
            if alt >= 4 and alt / tot[i] >= 0.1:
                keep.add(i)
    rows = []
    for i in sorted(keep):
        for run in lc.RUNS:
            a = cov[run][:, i]
            tot = int(a.sum())
            refn = int(a[idx[s[i]]])
            altb = max((b for b in "ACGT" if b != s[i]), key=lambda b: a[idx[b]])
            if i + 1 == lc.H69Y_POS:   # the published H69Y alternative (Y69 = T), also where no read carries it
                altb = "T"
            rows.append(dict(contig=lc.C18, pos=i + 1, ref=s[i], alt=altb, library=run,
                             platform=lc.LIB[run]["platform"], depth=tot, ref_count=refn,
                             alt_count=int(a[idx[altb]]), other_alt_count=tot - refn - int(a[idx[altb]]),
                             alt_fraction=(a[idx[altb]] / tot if tot else np.nan),
                             in_cds=any(x <= i + 1 <= y for x, y in cds),
                             region=("unit" if i + 1 <= 5363 else "flank"),
                             label=("H69Y (TSOL18 codon 69)" if i + 1 == lc.H69Y_POS else ""),
                             count_definition=COUNT_DEFINITION))
    return pd.DataFrame(rows)


def features():
    rows = []
    add = lambda t, a, e, strand=".", label="", note="": rows.append(
        dict(feature_type=t, contig=lc.C18, start1=a, end=e, strand=strand, label=label, note=note))
    add("unit", 1, 5363, "+", "read-defined unit (copies joined head to tail)")
    add("partial_unit_end", 4611, 5363, "+", "partial unit end 4611-5363", "starts at INV_4610")
    add("partial_unit_end", 5062, 5363, "+", "partial unit end 5062-5363", "starts at INV_5061")
    for i, (a, e) in enumerate(lc.TSOL18_CDS, 1):
        add("CDS_exon", a, e, "+", f"TSOL18 L050 CDS exon {i}", "results/antigen_family/tsol_curated.gff3")
    s = lc.seq(lc.C18)
    for i, c in enumerate(s):
        if c == "N":
            add("N_in_assembly", i + 1, i + 1, ".", "N", "mosaic consensus: copies diverge here" if i + 1 in (4610, 5062, 5364) else "")
    for a, e, lab in [(5365, 9204, "flank 5365-9204"), (9205, 9235, "flank piece 9205-9235 (also in spacer)"),
                      (9236, 10749, "flank 9236-10749"), (10750, 10859, "flank piece 10750-10859 (also in spacer)"),
                      (10860, 18098, "flank 10860-18098")]:
        add("flank_segment", a, e, "+", lab)
    add("variant_site", lc.H69Y_POS, lc.H69Y_POS, "+", "H69Y")
    add("contig_end_link", 18098, 18098, ".", "continues into contig_05397:1 (+) and contig_05389:1611 (-)",
        "two distinct flank-end continuations")
    if lc.TMUL_PAF.exists():
        for l in open(lc.TMUL_PAF):
            f = l.split("\t")
            add("tmulticeps_To18_alignment", int(f[2]) + 1, int(f[3]), f[4],
                f"T. multiceps LG5:18.17-18.27 Mb {int(f[7]) + 1}-{f[8]} ({f[4]})",
                f"minimap2 asm20, identity {int(f[9]) / int(f[10]):.2f}, MAPQ {f[11]} (referee PAF)")
    return pd.DataFrame(rows)


def schematic():
    m = pd.read_csv(RES / "r2_tsol18_arrangement_models.tsv", sep="\t")
    fit = pd.read_csv(RES / "r2_tsol18_arrangement_fit.tsv", sep="\t")
    sm = fit[(fit.observable == "SUMMARY") & (fit.library == "SRR646564")].set_index("model")
    ext = {"U": (1, 5363), "Ue4611": (4611, 5363), "Ue5062": (5062, 5363), "F": (5365, 18098),
           "Fp10750": (10750, 10859), "Fp9205": (9205, 9235), "X97": (1, 1608), "X89": (1, 1611)}
    # round 2 (B1-copy-number): explicit arm splits (M4s) and one-sided arrangements (M5) judged by the same-strand
    # mate-pair geometry of SRR650708 (SUMMARY_MP_PAIRS rows of r2_tsol18_arrangement_fit.tsv)
    mpv = fit[fit.observable == "SUMMARY_MP_PAIRS"].set_index("model") if "SUMMARY_MP_PAIRS" in set(fit.observable) else None
    rows = []
    for _, r in m[m.complete_units_N.isin([4, 5, 6])].iterrows():
        status = {"M4": "compatible with the split-read census and the linkage evidence; order of arms and arm sizes not resolved",
                  "M2a": "compatible with the split-read census; excluded by same-strand unit-unit pairs and 454 reads linking both inverted junctions",
                  }.get(r.family, "excluded (see r2_tsol18_arrangement_fit.tsv)")
        label = "compatible, not resolved" if r.family == "M4" else ("census-compatible, excluded by linkage" if r.family == "M2a" else "excluded")
        if r.family in ("M4s", "M5") and mpv is not None and r.model in mpv.index:
            at = str(mpv.loc[r.model, "arm_split_test"]) if "arm_split_test" in mpv.columns else ""
            ok = at == "compatible"
            label = "compatible arm split (not resolved)" if ok else "arm split excluded by same-strand mate pairs"
            status = (f"arm split a = {int(r.arm_a)}, b = {int(r.arm_b)}: " +
                      ("compatible with the split-discriminating same-strand mate-pair classes of SRR650708 (all splits with "
                       "a, b >= 1 predict the same)" if ok else at + " (SRR650708 same-strand mate pairs)"))
        for i, tok in enumerate(r.segments.split()):
            p, st = tok[:-1], tok[-1]
            a, e = ext.get(p, (np.nan, np.nan))
            rows.append(dict(model=r.model, family=r.family, complete_units_N=r.complete_units_N, label=label,
                             status=status, element=i + 1, piece=p, strand=st,
                             source=("contig_01408" if p in ("U", "Ue4611", "Ue5062", "F", "Fp10750", "Fp9205")
                                     else "contig_05397" if p == "X97" else "contig_05389" if p == "X89"
                                     else "unassembled spacer (~146 nt)" if p == "SP" else "unknown sequence"),
                             start1=a, end=e, length=(e - a + 1 if np.isfinite(a) else (146 if p == "SP" else np.nan)),
                             peru_pe_compatible_observables=f"{sm.loc[r.model, 'n_compatible']:.0f}/{sm.loc[r.model, 'n_tested']:.0f}"
                             if r.model in sm.index else ""))
    return pd.DataFrame(rows)


def quicklook(dep, arc, feat):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.patches import Arc
    libs = ["SRR646564", "SRR650708", "SRR524725", "SRR522869", "SRR522868"]
    fig, axes = plt.subplots(len(libs) + 2, 1, figsize=(12, 13), sharex=True,
                             gridspec_kw=dict(height_ratios=[1] * len(libs) + [1.4, 0.8]))
    for ax, run in zip(axes, libs):
        d = dep[dep.library == run]
        x = (d.bin_start1 + d.bin_end) / 2
        ax.plot(x, d.ratio, color="#257de0", lw=1.5, label="depth / BUSCO baseline")
        ax.plot(x, d.ratio_gc_corrected, color="#f47230", lw=1.0, label="module GC-corrected")
        for y in (1, 2, 4, 6):
            ax.axhline(y, color="#cccccc", lw=0.5, zorder=0)
        ax.set_ylim(0, max(10, float(np.nanpercentile(d.ratio, 99)) * 1.1))
        ax.set_ylabel(run, fontsize=8)
        ax.text(0.005, 0.85, lc.LIB[run]["label"], transform=ax.transAxes, fontsize=8)
        ax.spines[["top", "right"]].set_visible(False)
    axes[0].legend(loc="upper right", fontsize=7, frameon=False)
    ax = axes[len(libs)]
    a = arc[(arc.library == "SRR646564") & (arc.evidence == "split_reads")]
    for _, r in a.iterrows():
        if r.to_contig != lc.C18 or not np.isfinite(r.to_pos):
            ax.annotate(f"{r.junction_id} {r.copies:.1f}", (r.from_pos, 0.1), fontsize=7, rotation=90, va="bottom")
            continue
        x0, x1 = sorted([r.from_pos, r.to_pos])
        w = x1 - x0
        ax.add_patch(Arc(((x0 + x1) / 2, 0), w, w * 0.0006 + 0.5, theta1=0, theta2=180,
                         color="#257de0" if r.orientation == "direct" else "#f47230", lw=1.5))
        ax.text((x0 + x1) / 2, w * 0.0003 + 0.27, f"{r.junction_id} {r.copies:.1f}", fontsize=7, ha="center")
    ax.set_ylim(0, 4.5)
    ax.set_yticks([])
    ax.set_ylabel("Peru PE\njunction copies", fontsize=8)
    ax.text(0.005, 0.85, "arcs: blue direct, orange inverted; label = split-read copies per haploid genome",
            transform=ax.transAxes, fontsize=7)
    ax.spines[["top", "right", "left"]].set_visible(False)
    ax = axes[-1]
    ytr = {"unit": 3, "partial_unit_end": 2.4, "CDS_exon": 3, "flank_segment": 1.6, "N_in_assembly": 0.8,
           "tmulticeps_To18_alignment": 0.2, "variant_site": 3.4}
    for _, r in feat.iterrows():
        y = ytr.get(r.feature_type)
        if y is None:
            continue
        col = "#008a17" if r.feature_type == "CDS_exon" else "#888888"
        ax.plot([r.start1, r.end], [y, y], color=col, lw=6 if r.feature_type == "CDS_exon" else 2.5,
                solid_capstyle="butt")
        if r.feature_type in ("N_in_assembly", "variant_site"):
            ax.plot([r.start1], [y], "|", color="black", ms=8)
    ax.set_yticks([3.4, 3, 2.4, 1.6, 0.8, 0.2])
    ax.set_yticklabels(["H69Y", "unit (CDS green)", "partial ends", "flank parts", "N in contig", "T. multiceps aln"],
                       fontsize=6)
    ax.set_xlabel("contig_01408 position (bp)")
    ax.spines[["top", "right"]].set_visible(False)
    fig.suptitle("TSOL18 locus quick look (contig_01408) - not the final figure", fontsize=10)
    fig.tight_layout()
    fig.savefig(RES / "r2_fig_tsol18_locus_quicklook.png", dpi=110)


def main():
    dep = depth_table()
    lc.write_tsv(dep, RES / "r2_fig_tsol18_locus_depth.tsv")
    arc = arcs()
    lc.write_tsv(arc, RES / "r2_fig_tsol18_locus_junction_arcs.tsv")
    lc.write_tsv(variants(), RES / "r2_fig_tsol18_locus_variants.tsv")
    feat = features()
    lc.write_tsv(feat, RES / "r2_fig_tsol18_locus_features.tsv")
    lc.write_tsv(schematic(), RES / "r2_fig_tsol18_models_schematic.tsv")
    quicklook(dep, arc, feat)


if __name__ == "__main__":
    main()
