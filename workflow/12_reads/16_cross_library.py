#!/usr/bin/env python
"""16_cross_library.py - cross-library copy number, technical reproducibility model, Illumina-vs-454
checks, TSOL18 tandem unit, depth x allele-fraction compatibility and tiered family dosage (agent B2).

Why: one library per isolate gives per-library "95 % CIs" (12_copy_number.py) that do not contain
library-to-library variation. The two Peruvian HiSeq libraries are ONE genotype (variant agents:
0 opposite homozygotes in 81 Mb, identical mitogenomes), so their differences are purely technical
and calibrate the error of a single-library ratio as a function of the ratio. The three 454 libraries
are independent replicates on a different platform (but SRR522869 = reference genotype, SRR522868 = a
pool of >= 2 TsM genotypes, SRR644531 = a second Peruvian genotype: a 454-vs-Illumina difference can be
technical OR a genotype difference).

Inputs : results/read_based/{targets,locus_depth_copy_number,sample_baselines,gc_bias_curves}.tsv,
         data/reads/depth/<RUN>/{target_depth_all.tsv.gz,q0.depth.npy,q0dup.depth.npy},
         data/reads/depth/family_dosage_per_library.tsv (12_copy_number.py), BAMs (pysam, read-level checks).
Outputs: results/read_based/library_reproducibility.tsv     pair x set x ratio type x bin (plot-ready)
         results/read_based/library_offset_checks.tsv       Illumina-vs-454 offset vs candidate technical causes
         results/read_based/read_level_checks.tsv           read-level (pysam) mismatch / MAPQ / pair checks
         results/read_based/copy_number_cross_library.tsv   one row per locus / array / contig / unit / control
         results/read_based/af_depth_compatibility.tsv      per library: PSV read counts / fraction and depth ratio at the
                                                            TSOL18 / TSOL16 sites (the round-1 integer-compatibility
                                                            columns and rows were removed in the final integration,
                                                            2026-12-13 - ruling 10, no integer copy number; round-1 copy:
                                                            superseded_round1/af_depth_compatibility.round1_integer_columns.tsv;
                                                            joint estimates: r2_copy_number_supported_sets.tsv)
         results/read_based/family_dosage.tsv               tiered dosage, per library + across libraries
Usage  : nice -n 10 python workflow/12_reads/16_cross_library.py      (1 thread; ~5 min)
"""
from __future__ import annotations

import importlib.util
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd
import pysam
from scipy.stats import binom, norm, spearmanr

_spec = importlib.util.spec_from_file_location("dc", Path(__file__).with_name("19_depth_common.py"))
dc = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(dc)
RES, DEPTH, TGT = dc.RES, dc.DEPTH, dc.TGT
RUNS = dc.USABLE            # six libraries with depth (ratios reported for all)
R5 = dc.INTERPRETABLE       # five libraries used for across-library statistics, flags and calls (not SRR644531)
ILL = dc.ILLUMINA
RNG = np.random.default_rng(20261212)
EDGES = [0.8, 1.2, 1.5, 2.5, 5.0, 10.0, np.inf]
BLAB = ["0.8-1.2", "1.2-1.5", "1.5-2.5", "2.5-5", "5-10", ">10"]
FAM = ("OAF_modelled", "OAF_orf_fragment", "oncA_like")
CONTROL_RAW = ("mito", "rDNA")   # GC far outside the fitted range: raw ratio (no GC correction) is reported
ERR = 0.005                      # per-read error probability for an allele absent from all copies
MED_CDS_COMPLETE = None  # set in main (median CDS length of the 15 complete OAF models)
PAIRS = [  # (A, B, label, what differs)
    ("SRR650708", "SRR646564", "Peru1 MP vs Peru1 PE", "technical only: same genotype, same platform, different library type"),
    ("SRR522869", "SRR524725", "Mex 454 Ti vs Mex GA IIx", "platform AND genotype (reference genotype vs genotype A)"),
    ("SRR522868", "SRR524725", "Mex 454 GS20 pool vs Mex GA IIx", "platform AND genotype (pool vs genotype A)"),
    ("SRR522868", "SRR522869", "Mex 454 GS20 pool vs Mex 454 Ti", "454 chemistry/read length AND genotype (pool vs reference genotype)"),
    ("SRR644531", "SRR646564", "Peru2 454 vs Peru1 HiSeq PE", "platform AND genotype"),
    ("SRR646564", "SRR524725", "Peru1 HiSeq PE vs Mex GA IIx", "Illumina platform/chemistry AND genotype (Mexico vs Peru)"),
    ("SRR650708", "SRR524725", "Peru1 HiSeq MP vs Mex GA IIx", "Illumina platform/library AND genotype (Mexico vs Peru)"),
]


def log(*a):
    print(time.strftime("%H:%M:%S"), *a, file=sys.stderr, flush=True)


def binlab(x):
    i = np.searchsorted(EDGES, x, side="right") - 1
    return np.where((i >= 0) & (i < len(BLAB)), np.array(BLAB + ["NA"])[np.clip(i, 0, len(BLAB))], "NA")


def qstats(d):
    d = d[np.isfinite(d)]
    if len(d) < 5:
        return dict(n=len(d))
    q = np.percentile(d, [1, 2.5, 25, 50, 75, 97.5, 99])
    return dict(n=len(d), median_log2=q[3], q2_5=q[1], q25=q[2], q75=q[4], q97_5=q[5],
                q99_abs=float(np.percentile(np.abs(d), 99)),
                robust_sd_log2=1.4826 * np.median(np.abs(d - q[3])),
                frac_A_lower=float((d < 0).mean()), frac_abs_gt_log2_1_5=float((np.abs(d) > np.log2(1.5)).mean()))


# ------------------------------------------------------------------------------------------------
def load_all(T):
    A = {}
    for r in RUNS:
        a = pd.read_csv(DEPTH / r / "target_depth_all.tsv.gz", sep="\t").set_index("target_id")
        A[r] = a
    return A


def reproducibility(T, A, base):
    """pair x set x ratio type x bin of the geometric-mean ratio."""
    mito = set(T[T["class"] == "mito"].contig) | set(T[T["class"] == "mito_like_wbps"].contig)
    W = T[(T["class"] == "window_1kb") & ~T.contig.isin(mito)].copy()
    W = W[(W.length * (1 - W.frac_N)) >= 500]
    G = T[(T["class"] == "wbps_gene") & (T.length >= 300)]
    F = T[T["class"].isin(FAM) & (T.feature_type == "CDS_union")]
    sets = {"window_1kb": W, "wbps_gene_CDS_ge300bp": G, "family_loci_CDS": F}
    rl = base.set_index("sample_id").read_length_mean
    rows, pts = [], {}
    for a, b, lab, what in PAIRS:
        for sname, S in sets.items():
            ids = S.target_id.values
            for rtype, col in (("all_gc", "norm_all_gc"), ("unique_gc", "norm_unique_gc"), ("withdup_gc", "norm_all_withdup_gc")):
                ra, rb = A[a].loc[ids, col].values, A[b].loc[ids, col].values
                ok = np.isfinite(ra) & np.isfinite(rb) & (ra > 0) & (rb > 0)
                gm = np.sqrt(ra * rb)
                d = np.log2(ra / rb)
                bl = binlab(gm)
                # expected Poisson (read-count) SD of the log2 ratio
                na = A[a].loc[ids, "depth_all"].values * S.length.values / rl[a]
                nb = A[b].loc[ids, "depth_all"].values * S.length.values / rl[b]
                psd = np.sqrt(1 / np.maximum(na, 1e-9) + 1 / np.maximum(nb, 1e-9)) / np.log(2)
                if rtype == "all_gc":
                    pts[(a, b, sname)] = pd.DataFrame(dict(target_id=ids, gm=gm, d=d, ok=ok, bin=bl,
                                                           gc=S.gc.values, map74=S.map74.values, map100=S.map100.values,
                                                           repeat_frac=S.repeat_frac.values))
                for blb in BLAB:
                    m = ok & (bl == blb)
                    rec = dict(pair=lab, A=a, B=b, differs_by=what, target_set=sname, ratio_type=rtype, gm_bin=blb,
                               **qstats(d[m]), poisson_sd_log2_median=float(np.median(psd[m])) if m.any() else np.nan,
                               n_zero_in_one=int(((ra == 0) ^ (rb == 0))[bl == blb].sum()))
                    rows.append(rec)
    R = pd.DataFrame(rows)
    return R, pts


def offset_checks(pts, T, A):
    """Is the 454 (or other) library systematically lower than the other in collapsed windows, and is the
    offset explained by GC, duplicates, MAPQ, mappability?"""
    rows = []
    for (a, b, sname), P in pts.items():
        if sname != "window_1kb":
            continue
        P = P[P.ok].set_index("target_id")
        for thr_lab, m in (("gm 0.8-1.2", (P.gm >= 0.8) & (P.gm < 1.2)), ("gm >= 2", P.gm >= 2), ("gm 2-10", (P.gm >= 2) & (P.gm < 10))):
            Q = P[m]
            if len(Q) < 20:
                continue
            base_ = dict(A=a, B=b, target_set=sname, window_subset=thr_lab, n=len(Q))
            rows.append(dict(base_, check="overall", stat="median log2(A/B)", value=Q.d.median(),
                             extra=f"frac A<B {np.mean(Q.d < 0):.3f}"))
            # slope over the ratio: Spearman of d with log2 gm
            rho = spearmanr(np.log2(Q.gm), Q.d)[0]  # rank correlation as an effect size; no p (round 2, S3-14)
            rows.append(dict(base_, check="ratio dependence", stat="Spearman rho(d, log2 gm)", value=rho, extra=""))  # round 2 (S3-14): no p
            # GC
            rho = spearmanr(Q.gc, Q.d)[0]
            rows.append(dict(base_, check="GC", stat="Spearman rho(d, GC)", value=rho, extra=""))
            terc = pd.qcut(Q.gc, 3, labels=["GC low", "GC mid", "GC high"])
            for t_, g in Q.groupby(terc, observed=True):
                rows.append(dict(base_, check="GC", stat=f"median d, {t_} tercile (GC {g.gc.min():.2f}-{g.gc.max():.2f})",
                                 value=g.d.median(), extra=f"n={len(g)}"))
            # mappability (74-mer) and repeat annotation
            for lab_, mm in (("map74 >= 0.95", Q.map74 >= 0.95), ("map74 < 0.95", Q.map74 < 0.95),
                             ("repeat_frac < 0.5", Q.repeat_frac < 0.5), ("repeat_frac >= 0.5", Q.repeat_frac >= 0.5)):
                if mm.sum() >= 10:
                    rows.append(dict(base_, check="mappability/repeat", stat=f"median d, {lab_}", value=Q.d[mm].median(),
                                     extra=f"n={int(mm.sum())}"))
            # duplicates kept / unique-only (same windows)
            ids = Q.index.values
            for rtype, col in (("duplicates kept (both libraries)", "norm_all_withdup_gc"), ("MAPQ >= 20 only", "norm_unique_gc"),
                               ("raw, no GC correction", "norm_all")):
                ra, rb = A[a].loc[ids, col].values, A[b].loc[ids, col].values
                ok = (ra > 0) & (rb > 0) & np.isfinite(ra) & np.isfinite(rb)
                rows.append(dict(base_, check="duplicates/MAPQ/GC model", stat=f"median log2(A/B), {rtype}",
                                 value=float(np.median(np.log2(ra[ok] / rb[ok]))), extra=f"n={int(ok.sum())}"))
            for r_ in (a, b):
                df = A[r_].loc[ids, "dup_fraction"].values
                rows.append(dict(base_, check="duplicates/MAPQ/GC model", stat=f"median duplicate fraction of depth, {r_}",
                                 value=float(np.nanmedian(df)), extra=""))
    return pd.DataFrame(rows)


def dup_by_ratio(T, A):
    """median duplicate fraction of depth by ratio bin, per library (windows)."""
    W = T[(T["class"] == "window_1kb")]
    rows = []
    for r in RUNS:
        x = A[r].loc[W.target_id]
        rr, df = x.norm_all_withdup_gc.values, x.dup_fraction.values
        bl = binlab(rr)
        for blb in ["0.8-1.2"] + BLAB[2:]:
            m = (bl == blb) & np.isfinite(df)
            rows.append(dict(sample_id=r, check="dup fraction by withdup ratio bin (1-kb windows)", gm_bin=blb, n=int(m.sum()),
                             median_dup_fraction=float(np.median(df[m])) if m.any() else np.nan,
                             depression_factor_dedup_vs_withdup_relative_to_1x=np.nan))
        base_ = [x_ for x_ in rows if x_["sample_id"] == r and x_["gm_bin"] == "0.8-1.2"][0]["median_dup_fraction"]
        for x_ in rows:
            if x_["sample_id"] == r and np.isfinite(x_["median_dup_fraction"]):
                x_["depression_factor_dedup_vs_withdup_relative_to_1x"] = (1 - x_["median_dup_fraction"]) / (1 - base_)
    return pd.DataFrame(rows)


# ------------------------------------------------------------------------------------------------
def read_level(T, A, base):
    """pysam: per library, aligned bases in (i) TSOL18 tandem unit, (ii) TSOL16 contig, (iii) 40 random
    collapsed 1-kb windows (geometric mean of the Mexican GA IIx and 454 Ti ratios 2.5-10, map74 >= 0.9),
    (iv) 40 random single-copy BUSCO gene spans; split by read properties. Ratio of a region = (bases/L) /
    median over the BUSCO spans of (bases/L), for each read subset separately."""
    W = T[(T["class"] == "window_1kb") & (T.map74 >= 0.9) & (T.frac_N == 0)]
    gm = np.sqrt(A["SRR524725"].loc[W.target_id, "norm_all_gc"].values * A["SRR522869"].loc[W.target_id, "norm_all_gc"].values)
    cw = W[(gm >= 2.5) & (gm < 10)]
    cw = cw.iloc[RNG.choice(len(cw), size=min(40, len(cw)), replace=False)]
    bs = T[(T["class"] == "busco10_single") & (T.feature_type == "gene_span")]
    bs = bs.iloc[RNG.choice(len(bs), size=40, replace=False)]
    regions = [("TSOL18 tandem unit", "pathogen_TSM_contig_01408", 0, 5363),
               ("TSOL16 contig", "pathogen_TSM_contig_02541", 0, 6665)]
    regions += [("collapsed window", c, int(s), int(e)) for c, s, e in zip(cw.contig, cw.start0, cw.end)]
    regions += [("BUSCO single-copy span", c, int(s), int(e)) for c, s, e in zip(bs.contig, bs.start0, bs.end)]
    subsets = ["all", "mismatch<=2%", "mismatch<=4%", "MAPQ>=20", "proper_pair_or_SE", "softclip<=10%", "MAPQ0"]
    out = []
    for run in RUNS:
        bam = pysam.AlignmentFile(str(dc.BAMDIR / f"{run}.bam"))
        recs = []
        for rlab, c, a, b in regions:
            acc = dict.fromkeys(subsets, 0)
            mm_sum = alen_sum = 0
            for r in bam.fetch(c, a, b):
                if r.is_unmapped or r.is_secondary or r.is_qcfail or r.is_duplicate:
                    continue
                bl = r.get_blocks()
                ov = sum(max(0, min(e, b) - max(s, a)) for s, e in bl)
                if ov <= 0:
                    continue
                ct = r.cigartuples
                indel = sum(l for op, l in ct if op in (1, 2))
                clip = sum(l for op, l in ct if op in (4, 5))
                reflen = sum(e - s for s, e in bl)
                mm = max(0, r.get_tag("NM") - indel) if r.has_tag("NM") else 0
                rate = mm / max(1, reflen)
                mm_sum += mm * ov / max(1, reflen)
                alen_sum += ov
                acc["all"] += ov
                if rate <= 0.02:
                    acc["mismatch<=2%"] += ov
                if rate <= 0.04:
                    acc["mismatch<=4%"] += ov
                if r.mapping_quality >= 20:
                    acc["MAPQ>=20"] += ov
                if r.mapping_quality == 0:
                    acc["MAPQ0"] += ov
                if (not r.is_paired) or r.is_proper_pair:
                    acc["proper_pair_or_SE"] += ov
                if clip <= 0.1 * (r.infer_read_length() or 1):
                    acc["softclip<=10%"] += ov
            recs.append(dict(region=rlab, contig=c, start0=a, end=b, L=b - a, mismatch_rate=mm_sum / max(1, alen_sum), **acc))
        R = pd.DataFrame(recs)
        bus = R[R.region == "BUSCO single-copy span"]
        for s in subsets:
            R[f"ratio_{s}"] = (R[s] / R.L) / np.median(bus[s] / bus.L) if np.median(bus[s] / bus.L) > 0 else np.nan
        for rlab, g in R.groupby("region", sort=False):
            rec = dict(sample_id=run, region=rlab, n_regions=len(g), mismatch_rate_median=g.mismatch_rate.median())
            for s in subsets:
                rec[f"frac_bases_{s}"] = float((g[s] / g["all"]).median())
                rec[f"ratio_{s}_median"] = float(g[f"ratio_{s}"].median())
            out.append(rec)
        log("read-level", run)
    return pd.DataFrame(out)


# ------------------------------------------------------------------------------------------------
def region_ratio(run, contig, a, b, fai, base, curves, codes):
    off = int(fai.set_index("contig").loc[contig, "offset"])
    q0 = np.load(DEPTH / run / "q0.depth.npy", mmap_mode="r")
    d = float(np.asarray(q0[off + a: off + b], dtype=np.int64).sum()) / (b - a)
    s = codes[off + a: off + b]
    gc = float(((s == 2) | (s == 3)).sum() / max(1, (s > 0).sum()))
    cv = curves[(curves.sample_id == run) & (curves["mode"] == "all") & (curves.scale == "window")]
    lo, hi = cv.gc_fit_range_lo.iloc[0], cv.gc_fit_range_hi.iloc[0]
    fac = float(np.interp(np.clip(gc, lo, hi), cv.gc.values, cv.fitted_ratio.values))
    B = float(base.set_index("sample_id").loc[run, "baseline_all"])
    return d / B / fac, d / B, gc


# The ref_reads / alt_reads of af_depth_compatibility.tsv are READS of a pysam pileup, not the canonical fragment counts
# of round 2 (r2_variant_counts_summary.tsv; r2_variant_count_definition.tsv); the table is superseded for copy number
# (r2_superseded_files.tsv). Labelled on every row (final integration, 2026-12-13).
AF_COUNT_DEFINITION = ("reads of a pysam pileup (overlapping mates of one pair masked to one by pileup's overlap "
                       "detection), base quality >= 13, MAPQ >= 0, duplicate / secondary / QC-fail records excluded, "
                       "supplementary records INCLUDED; NOT the canonical fragment count (r2_variant_count_definition.tsv)")


def af_counts(run, contig, pos1, ref, alt):
    bam = pysam.AlignmentFile(str(dc.BAMDIR / f"{run}.bam"))
    n_ref = n_alt = n_oth = 0
    for col in bam.pileup(contig, pos1 - 1, pos1, truncate=True, min_base_quality=13, stepper="nofilter",
                          ignore_orphans=False, max_depth=100000):
        for pr in col.pileups:
            r = pr.alignment
            if r.is_secondary or r.is_qcfail or r.is_duplicate or r.is_unmapped or pr.is_del or pr.is_refskip:
                continue
            if r.query_qualities is not None and r.query_qualities[pr.query_position] < 13:
                continue
            bb = r.query_sequence[pr.query_position]
            if bb == ref:
                n_ref += 1
            elif bb == alt:
                n_alt += 1
            else:
                n_oth += 1
    return n_ref, n_alt, n_oth


def compat(k, n, r_obs, sd_log2, nmax=20):
    """joint log-likelihood over integer copies per haploid genome N (1..nmax) and number of PSV-carrying
    copies j (1..N-1; j = 0 or N impossible because both alleles are observed)."""
    rows = []
    for N in range(1, nmax + 1):
        ld = norm.logpdf(np.log2(r_obs), loc=np.log2(N), scale=sd_log2)
        best, bj = -np.inf, None
        for j in range(0, N + 1):   # j = 0 / N: one allele only; the other allele then only as error (0.5 %)
            la = binom.logpmf(k, n, min(max(j / N, ERR), 1 - ERR))
            if la + ld > best:
                best, bj = la + ld, j
        rows.append((N, bj, best, ld))
    return rows


# ------------------------------------------------------------------------------------------------
def main():
    global MED_CDS_COMPLETE
    T = pd.read_csv(RES / "targets.tsv", sep="\t", low_memory=False)
    base = pd.read_csv(RES / "sample_baselines.tsv", sep="\t")
    curves = pd.read_csv(RES / "gc_bias_curves.tsv", sep="\t")
    Lg = pd.read_csv(RES / "locus_depth_copy_number.tsv", sep="\t", low_memory=False)
    fai = pd.read_csv(TGT / "genome_offsets.tsv", sep="\t")
    A = load_all(T)
    comp = T[T["class"].isin(("OAF_modelled",)) & (T.feature_type == "CDS_union") & (T.completeness == "complete")]
    MED_CDS_COMPLETE = float(comp.length.median())
    log("median CDS of complete OAF models", MED_CDS_COMPLETE, "n", len(comp))

    # ---------------- 1. reproducibility ----------------
    R, pts = reproducibility(T, A, base)
    R.to_csv(RES / "library_reproducibility.tsv", sep="\t", index=False, float_format="%.4f")
    log("reproducibility rows", len(R))
    O = offset_checks(pts, T, A)
    D = dup_by_ratio(T, A)
    O = pd.concat([O, D.assign(check="duplicate fraction by ratio (withdup ratio bins; 1-kb windows)")], ignore_index=True)
    O.to_csv(RES / "library_offset_checks.tsv", sep="\t", index=False, float_format="%.4f")
    RL = read_level(T, A, base)
    RL.to_csv(RES / "read_level_checks.tsv", sep="\t", index=False, float_format="%.4f")

    # technical model (Peru1 MP vs PE, all alignments, GC-corrected): single-library 95 % half-width in log2
    tech = R[(R.A == "SRR650708") & (R.B == "SRR646564") & (R.ratio_type == "all_gc")].copy()
    tech["hw_single_log2"] = (tech.q97_5 - tech.q2_5) / (2 * np.sqrt(2))
    techm = {(r.target_set, r.gm_bin): r for r in tech.itertuples()}

    def tech_for(set_, x):
        b = binlab(np.array([x]))[0]
        if b == "NA":
            b = "0.8-1.2" if x < 0.8 else ">10"
        return techm.get((set_, b))

    # ---------------- 2. cross-library table ----------------
    sel = Lg[(Lg["class"].isin(FAM) & (Lg.feature_type == "CDS_union")) | Lg["class"].isin(["array_window", "antigen_contig", "mito", "rDNA"])]
    sel = sel[sel.sample_id.isin(RUNS)]
    bus = Lg[(Lg["class"] == "busco10_single") & (Lg.feature_type == "CDS_union")].target_id.unique()
    ctrl_ids = list(np.random.default_rng(5).choice(sorted(bus), 5, replace=False))
    sel = pd.concat([sel, Lg[Lg.target_id.isin(ctrl_ids) & Lg.sample_id.isin(RUNS)]])
    meta_cols = ["target_id", "class", "named_antigen", "parent", "feature_type", "contig", "start0", "end", "length", "gc",
                 "subfamily", "subfamily_bestseed", "completeness", "contig_edge", "repeat_frac", "map74", "map100", "mmg90"]
    M = sel.drop_duplicates("target_id")[meta_cols].set_index("target_id")
    piv = {c: sel.pivot_table(index="target_id", columns="sample_id", values=c, aggfunc="first")
           for c in ("norm_all_gc", "ci_all_low", "ci_all_high", "null_all_lo", "null_all_hi", "norm_unique_gc",
                     "norm_all_withdup_gc", "frac_mapq0", "norm_all", "norm_unique", "norm_all_withdup")}
    # extra rows: TSOL18 tandem unit and the rest of contig_01408 (computed from the depth arrays)
    codes, _ = dc.load_concat(dc.REF)
    extra = []
    # target identifier without "tandem" (review S-050, final integration 2026-12-13; was UNIT|TSOL18_tandem_unit|...)
    for tid, c, a, b, note in (("UNIT|TSOL18_unit|pathogen_TSM_contig_01408:1-5363", "pathogen_TSM_contig_01408", 0, 5363,
                                "5,363-bp head-to-tail tandem repeat unit carrying TSOL18 (L050); ratio = copies of the unit per haploid genome"),
                               ("UNIT|TSOL18_downstream|pathogen_TSM_contig_01408:5364-18098", "pathogen_TSM_contig_01408", 5363, 18098,
                                "rest of contig_01408 after the tandem unit")):
        rec = dict(target_id=tid, **{k: "" for k in meta_cols if k != "target_id"})
        rec.update(**{"class": "tandem_unit", "named_antigen": "TSOL18", "parent": "tsol_wbps:L050" if a == 0 else "",
                      "feature_type": "region", "contig": c, "start0": a, "end": b, "length": b - a, "note": note})
        crow = Lg[(Lg.target_id == "CONTIG|pathogen_TSM_contig_01408")].set_index("sample_id")
        for run in RUNS:
            rg, rraw, gc = region_ratio(run, c, a, b, fai, base, curves, codes)
            rec[f"ratio_{run}"] = rg
            rec[f"ratio_raw_{run}"] = rraw
            # per-library CI: calibration of the whole-contig target (18 kb, similar length/GC) re-used
            nl, nh = crow.loc[run, "null_all_lo"], crow.loc[run, "null_all_hi"]
            rec[f"ci_lo_{run}"], rec[f"ci_hi_{run}"] = rg / nh, rg / nl
            rec[f"null_lo_{run}"], rec[f"null_hi_{run}"] = nl, nh
            rec["gc"] = gc
        extra.append(rec)
    rows = []
    for tid, m in M.iterrows():
        rec = dict(target_id=tid, **m.to_dict())
        raw = m["class"] in CONTROL_RAW
        sfx = "" if raw else "_gc"
        for run in RUNS:
            x = piv["norm_all" + sfx].loc[tid, run]
            rec[f"ratio_{run}"] = x
            rec[f"null_lo_{run}"] = piv["null_all_lo"].loc[tid, run]
            rec[f"null_hi_{run}"] = piv["null_all_hi"].loc[tid, run]
            rec[f"ci_lo_{run}"] = x / rec[f"null_hi_{run}"]
            rec[f"ci_hi_{run}"] = x / rec[f"null_lo_{run}"]
            rec[f"ratio_unique_{run}"] = piv["norm_unique" + sfx].loc[tid, run]
            rec[f"ratio_withdup_{run}"] = piv["norm_all_withdup" + sfx].loc[tid, run]
        rec["note"] = "control: raw ratio (no GC correction; GC outside the fitted range)" if raw else ""
        rows.append(rec)
    X = pd.DataFrame(rows + extra)
    rc = [f"ratio_{r}" for r in RUNS]
    V6 = X[rc].astype(float).values
    V = X[[f"ratio_{r}" for r in R5]].astype(float).values
    X["median_5"] = np.nanmedian(V, axis=1)
    X["min_5"] = np.nanmin(V, axis=1)
    X["max_5"] = np.nanmax(V, axis=1)
    X["median_6"] = np.nanmedian(V6, axis=1)
    X["min_6"] = np.nanmin(V6, axis=1)
    X["max_6"] = np.nanmax(V6, axis=1)
    VI = X[[f"ratio_{r}" for r in ILL]].astype(float).values
    X["median_illumina"] = np.nanmedian(VI, axis=1)
    X["min_illumina"] = np.nanmin(VI, axis=1)
    X["max_illumina"] = np.nanmax(VI, axis=1)
    X["library_min_5"] = [R5[i] for i in np.nanargmin(V, axis=1)]
    X["library_max_5"] = [R5[i] for i in np.nanargmax(V, axis=1)]
    tlo, thi, tq99, tset = [], [], [], []
    for r in X.itertuples():
        st = "wbps_gene_CDS_ge300bp" if r.feature_type == "CDS_union" else "window_1kb"
        t = tech_for(st, r.median_5)
        tset.append(f"{st}:{t.gm_bin}" if t is not None else "")
        if t is None or not np.isfinite(r.median_5):
            tlo.append(np.nan); thi.append(np.nan); tq99.append(np.nan)
        else:
            tlo.append(r.median_5 * 2 ** (-t.hw_single_log2)); thi.append(r.median_5 * 2 ** (t.hw_single_log2)); tq99.append(t.q99_abs)
    X["tech_model_bin"] = tset
    X["tech_interval_lo"] = tlo
    X["tech_interval_hi"] = thi
    X["tech_q99_abs_log2_peru_pair"] = tq99
    X["ge1.5_in_all_illumina"] = (VI >= 1.5).all(axis=1)
    X["ge1.5_in_all_five"] = (V >= 1.5).all(axis=1)
    X["ge1.5_in_all_six"] = (V6 >= 1.5).all(axis=1)
    inside = np.ones(len(X), bool)
    for r in R5:
        x, lo, hi = X[f"ratio_{r}"].astype(float), X[f"null_lo_{r}"].astype(float), X[f"null_hi_{r}"].astype(float)
        inside &= ((x >= lo) & (x <= hi)).values
    X["single_copy_in_all"] = inside
    disc = []
    for i, r in enumerate(X.itertuples()):
        lo = np.array([getattr(r, f"ci_lo_{x}") for x in R5], float)
        hi = np.array([getattr(r, f"ci_hi_{x}") for x in R5], float)
        v = V[i]
        nonover = np.nanmax(lo) > np.nanmin(hi)
        big = np.isfinite(r.tech_q99_abs_log2_peru_pair) and np.log2(np.nanmax(v) / max(np.nanmin(v), 1e-3)) > r.tech_q99_abs_log2_peru_pair
        disc.append(bool(nonover and big))
    X["discordant_between_libraries"] = disc
    X["call"] = [verbal(r) for r in X.to_dict("records")]
    X["uncertainty_statement"] = [f"across five interpretable libraries {r.min_5:.2f}-{r.max_5:.2f} (median {r.median_5:.2f}); "
                                  f"single-library technical 95 % interval at the median {r.tech_interval_lo:.2f}-{r.tech_interval_hi:.2f}"
                                  if np.isfinite(r.median_5) else "" for r in X.itertuples()]
    order = {"tandem_unit": 0, "OAF_modelled": 1, "OAF_orf_fragment": 2, "oncA_like": 3, "array_window": 4, "antigen_contig": 5,
             "mito": 6, "rDNA": 7, "busco10_single": 8}
    X["_o"] = X["class"].map(order).fillna(9)
    X["_n"] = X.named_antigen.fillna("").eq("").astype(int)
    X = X.sort_values(["_o", "_n", "target_id"]).drop(columns=["_o", "_n"])
    lead = ["target_id", "class", "named_antigen", "parent", "feature_type", "contig", "start0", "end", "length", "subfamily",
            "subfamily_bestseed", "completeness", "contig_edge", "repeat_frac", "mmg90", "call", "uncertainty_statement",
            "median_5", "min_5", "max_5", "library_min_5", "library_max_5", "median_illumina", "min_illumina", "max_illumina",
            "median_6", "min_6", "max_6",
            "tech_interval_lo", "tech_interval_hi", "tech_model_bin", "ge1.5_in_all_illumina", "ge1.5_in_all_five", "ge1.5_in_all_six",
            "single_copy_in_all", "discordant_between_libraries"] + rc
    X = X[lead + [c for c in X.columns if c not in lead]]
    X.to_csv(RES / "copy_number_cross_library.tsv", sep="\t", index=False, float_format="%.4f")
    log("cross-library rows", len(X))

    # ---------------- 3. depth x allele fraction ----------------
    sites = [("TSOL18", "tsol_wbps:L050", "UNIT|TSOL18_unit|pathogen_TSM_contig_01408:1-5363", "pathogen_TSM_contig_01408", 2240, "C", "T",
              "H69Y (AF017788 Y69)"),
             ("TSOL18", "tsol_wbps:L050", "OAF|tsol_wbps:L050|CDS_union", "pathogen_TSM_contig_01408", 2240, "C", "T", "H69Y (AF017788 Y69)"),
             ("TSOL16", "tsol_wbps:L079", "CONTIG|pathogen_TSM_contig_02541", "pathogen_TSM_contig_02541", 4602, "C", "T", "T37M (TSOL16B-type)"),
             ("TSOL16", "tsol_wbps:L079", "CONTIG|pathogen_TSM_contig_02541", "pathogen_TSM_contig_02541", 4604, "T", "C", "Y38H (TSOL16B-type)")]
    Xi = X.set_index("target_id")
    arows = []
    for ant, loc, tid, c, p, ref, alt, lab in sites:
        for run in RUNS:
            nr, na, no = af_counts(run, c, p, ref, alt)
            n = nr + na
            r_obs = float(Xi.loc[tid, f"ratio_{run}"])
            nl, nh = float(Xi.loc[tid, f"null_lo_{run}"]), float(Xi.loc[tid, f"null_hi_{run}"])
            sd_null = (np.log2(nh) - np.log2(nl)) / 3.92
            st = "wbps_gene_CDS_ge300bp" if tid.startswith("OAF") else "window_1kb"
            t = tech_for(st, r_obs)
            sd_tech = t.hw_single_log2 / 1.96 if t is not None else 0.0
            sd = float(np.sqrt(sd_null ** 2 + sd_tech ** 2))
            arows.append(dict(antigen=ant, locus=loc, depth_target=tid, site=f"{c}:{p}", variant=lab, sample_id=run,
                              genotype_group=dc.LIBRARIES[run]["genotype_group"], ref_reads=nr, alt_reads=na, other_reads=no,
                              alt_fraction=na / n if n else np.nan, depth_ratio=r_obs, sd_log2_used=sd,
                              assumptions=("depth_ratio = copy_number_cross_library.tsv ratio of the depth target; sd_log2_used = "
                                           "matched-null spread (+) Peru-pair technical spread on the log2 scale; ref / alt / other = "
                                           "pileup READS (count_definition). No integer copy number is derived here (final "
                                           "integration 2026-12-13, ruling 10): the joint estimates are in r2_copy_number_supported_sets.tsv"),
                              count_definition=AF_COUNT_DEFINITION))
    AF = pd.DataFrame(arows)
    # final integration (R, 2026-12-13; C2 open issue 5): the round-1 joint-genotype / every-library integer rows
    # ('joint Peru genotype 1', 'N compatible in each of the five interpretable libraries') and the columns best_N, best_j,
    # compatible_N, compatible_N_j, depth_only_compatible_N are no longer written (an integer copy number for TSOL18 /
    # TSOL16 is not reported: ruling 10); replaced by 52_joint_copy_number.py (r2_copy_number_supported_sets.tsv)
    AF.to_csv(RES / "af_depth_compatibility.tsv", sep="\t", index=False, float_format="%.4f")
    log("AF compatibility done")

    # ---------------- 4. tiered family dosage ----------------
    Dp = pd.read_csv(DEPTH / "family_dosage_per_library.tsv", sep="\t")
    Dp = Dp[Dp.sample_id.isin(RUNS + ["SRR14668031"])].copy()
    Dp["gene_equivalents"] = Dp.dosage_ratio_calibrated * Dp.total_cds_bp_union / MED_CDS_COMPLETE
    Dp["gene_equivalents_ci_low"] = Dp.dosage_ci_low * Dp.total_cds_bp_union / MED_CDS_COMPLETE
    Dp["gene_equivalents_ci_high"] = Dp.dosage_ci_high * Dp.total_cds_bp_union / MED_CDS_COMPLETE
    Dp["assembled_gene_equivalents"] = Dp.total_cds_bp_union / MED_CDS_COMPLETE
    Dp["median_cds_bp_complete_OAF_model"] = MED_CDS_COMPLETE
    Dp["usable_for_depth"] = Dp.sample_id.isin(RUNS)
    fl = X.set_index("parent")
    loc_rows = X[X["class"].isin(FAM)].set_index("parent")
    summ = []
    for gname, g in Dp[Dp.usable_for_depth].groupby("group", sort=False):
        members = g.members.iloc[0].split(",")
        lr = loc_rows.reindex(members)
        rec = dict(sample_id="ACROSS_LIBRARIES", group=gname, n_assembled_loci=int(g.n_assembled_loci.iloc[0]),
                   members=g.members.iloc[0], total_cds_bp_union=int(g.total_cds_bp_union.iloc[0]),
                   median_cds_bp_complete_OAF_model=MED_CDS_COMPLETE,
                   assembled_gene_equivalents=float(g.total_cds_bp_union.iloc[0]) / MED_CDS_COMPLETE,
                   n_loci_ge1_5_all_illumina=int(lr["ge1.5_in_all_illumina"].fillna(False).astype(bool).sum()),
                   n_loci_ge1_5_all_five=int(lr["ge1.5_in_all_five"].fillna(False).astype(bool).sum()),
                   n_loci_ge1_5_all_six=int(lr["ge1.5_in_all_six"].fillna(False).astype(bool).sum()),
                   n_loci_single_copy_all=int(lr["single_copy_in_all"].fillna(False).astype(bool).sum()),
                   n_loci_repeat_ge0_5=int((lr.repeat_frac.astype(float) >= 0.5).sum()))
        for col in ("dosage_ratio_calibrated", "gene_equivalents", "implied_copies_calibrated"):
            v6 = g.set_index("sample_id")[col].reindex(RUNS).astype(float)
            v = v6.reindex(R5)
            vi = v.reindex(ILL)
            rec[f"{col}_median"] = float(np.nanmedian(v))   # five interpretable libraries
            rec[f"{col}_min"] = float(np.nanmin(v))
            rec[f"{col}_max"] = float(np.nanmax(v))
            rec[f"{col}_min_6"] = float(np.nanmin(v6))
            rec[f"{col}_max_6"] = float(np.nanmax(v6))
            rec[f"{col}_illumina_min"] = float(np.nanmin(vi))
            rec[f"{col}_illumina_max"] = float(np.nanmax(vi))
            for r in RUNS:
                rec[f"{col}_{r}"] = float(v6[r])
        summ.append(rec)
    S = pd.DataFrame(summ)
    tiers = {"tier1_named_core_10": "(i) 10 named-subfamily core loci", "tier2_complete_models_15": "(ii) 15 complete models",
             "tier3_all_modelled_52": "(iii) all 52 modelled loci", "tier4_orf_only_fragments_19": "(iv) 19 ORF-only fragments",
             "tier5_oncA_like_18": "(v) 18 oncA-like genes", "all_OAF_71 (modelled + ORF-only)": "71 OAF loci (modelled + ORF-only)"}

    def tier_of(gn):
        b_ = gn.split("|")[0]
        return tiers.get(b_, "")
    Dp["tier"] = Dp.group.map(tier_of)
    S["tier"] = S.group.map(tier_of)
    Dp["repeat_set"] = np.where(Dp.group.str.endswith("|excl_repeat_ge0.5"), "excluding loci with CDS repeat_frac >= 0.5", "all loci")
    S["repeat_set"] = np.where(S.group.str.endswith("|excl_repeat_ge0.5"), "excluding loci with CDS repeat_frac >= 0.5", "all loci")
    # per-locus rows for tier (i)
    core = X[X["class"].isin(("OAF_modelled", "OAF_orf_fragment")) & (X.subfamily != "divergent")]
    prow = []
    for r in core.itertuples():
        rec = dict(sample_id="ACROSS_LIBRARIES", group=f"tier1_locus:{r.parent}", tier="(i) named-subfamily core locus",
                   repeat_set="single locus", n_assembled_loci=1, members=r.parent, total_cds_bp_union=int(r.length),
                   median_cds_bp_complete_OAF_model=MED_CDS_COMPLETE, assembled_gene_equivalents=r.length / MED_CDS_COMPLETE,
                   n_loci_ge1_5_all_illumina=int(X.loc[r.Index, "ge1.5_in_all_illumina"]),
                   n_loci_ge1_5_all_five=int(X.loc[r.Index, "ge1.5_in_all_five"]),
                   n_loci_ge1_5_all_six=int(X.loc[r.Index, "ge1.5_in_all_six"]),
                   n_loci_single_copy_all=int(X.loc[r.Index, "single_copy_in_all"]), n_loci_repeat_ge0_5=int(float(r.repeat_frac) >= 0.5),
                   dosage_ratio_calibrated_median=r.median_5, dosage_ratio_calibrated_min=r.min_5, dosage_ratio_calibrated_max=r.max_5,
                   dosage_ratio_calibrated_min_6=r.min_6, dosage_ratio_calibrated_max_6=r.max_6,
                   gene_equivalents_median=r.median_5 * r.length / MED_CDS_COMPLETE, gene_equivalents_min=r.min_5 * r.length / MED_CDS_COMPLETE,
                   gene_equivalents_max=r.max_5 * r.length / MED_CDS_COMPLETE, call=r.call)
        for run in RUNS:
            rec[f"dosage_ratio_calibrated_{run}"] = getattr(r, f"ratio_{run}")
        prow.append(rec)
    S = pd.concat([S, pd.DataFrame(prow)], ignore_index=True)
    caveat = ("dosage conditional on the locus list frozen in targets.tsv (family membership is being revised; keyed on WBPS "
              "coordinates for re-joining); copies < ~85-90 % identical to an assembled locus are invisible (spike-in); "
              "gene_equivalents = depth-weighted CDS bp / median CDS of a complete OAF model, so fragments count by length; "
              "implied_copies_* (= n loci x ratio) is kept for continuity only and overstates gene number")
    Dp["caveat"] = caveat
    S["caveat"] = caveat
    out = pd.concat([Dp, S], ignore_index=True)
    # oncA-like genes are longer than OAF genes: also express tier (v) in units of the median oncA-like CDS
    onc = T[(T["class"] == "oncA_like") & (T.feature_type == "CDS_union")]
    med_onc = float(onc.length.median())
    m5 = out.group.astype(str).str.startswith("tier5")
    out["median_cds_bp_oncA_like"] = med_onc
    for c in ("gene_equivalents", "gene_equivalents_median", "gene_equivalents_min", "gene_equivalents_max"):
        if c in out.columns:
            out.loc[m5, c + "_oncA_scale"] = out.loc[m5, c] * MED_CDS_COMPLETE / med_onc
    first = ["sample_id", "platform", "genotype_group", "tier", "repeat_set", "group", "n_assembled_loci", "total_cds_bp_union",
             "assembled_gene_equivalents", "median_cds_bp_complete_OAF_model", "dosage_ratio_calibrated", "dosage_ci_low",
             "dosage_ci_high", "gene_equivalents", "gene_equivalents_ci_low", "gene_equivalents_ci_high",
             "n_loci_ge1_5_all_illumina", "n_loci_ge1_5_all_five", "n_loci_ge1_5_all_six", "n_loci_single_copy_all", "n_loci_repeat_ge0_5",
             "dosage_ratio_calibrated_median", "dosage_ratio_calibrated_min", "dosage_ratio_calibrated_max",
             "dosage_ratio_calibrated_illumina_min", "dosage_ratio_calibrated_illumina_max",
             "gene_equivalents_median", "gene_equivalents_min", "gene_equivalents_max",
             "gene_equivalents_illumina_min", "gene_equivalents_illumina_max", "call"]
    out = out[[c for c in first if c in out.columns] + [c for c in out.columns if c not in first]]
    out.to_csv(RES / "family_dosage.tsv", sep="\t", index=False, float_format="%.4f")
    log("family_dosage rows", len(out))


def verbal(r):
    runs = R5
    v = np.array([r[f"ratio_{x}"] for x in runs], float)
    if not np.all(np.isfinite(v)):
        return "NA"
    med, mn, mx = np.median(v), v.min(), v.max()
    rng_ = f"median {med:.1f}, range {mn:.1f}-{mx:.1f} over 5 libraries"
    named = {x: r[f"ratio_{x}"] for x in runs}
    peru1 = [named["SRR646564"], named["SRR650708"]]
    others = [named[x] for x in ("SRR524725", "SRR522869", "SRR522868")]
    short = lambda x: dc.SHORT[x].split(" (")[0]
    if max(peru1) < 0.3 and min(others) >= 0.7:
        s = f"absent/deleted in Peru genotype 1 (both HiSeq libraries < 0.3); {np.median(others):.1f} in the Mexican libraries"
    elif r["single_copy_in_all"]:
        s = f"single copy: inside the single-copy null in all five libraries ({rng_})"
    elif mn >= 1.5 and str(r.get("named_antigen", "")) in ("TSOL18", "TSOL16"):
        # ruling 10 (final integration, 2026-12-13): no single copy number and no range ending at the GA IIx raw value for
        # TSOL18 / TSOL16; the per-library ratios stay in the ratio_* columns
        lo = np.floor(mn * 2) / 2
        s = (f"collapsed: >= {lo:g}x single-copy depth in every library; per-library ratios in the ratio_* columns (GA IIx "
             "raw value only beside its GC diagnostic); copy number: joint likelihood, r2_copy_number_supported_sets.tsv")
    elif mn >= 1.5:
        lo = np.floor(mn * 2) / 2
        s = f"collapsed: >= {lo:g}x single-copy depth in every library; best estimate ~{med:.1f} ({rng_})"
    elif r["ge1.5_in_all_illumina"]:
        lowl = [short(x) for x in runs if named[x] < 1.5]
        s = f"elevated in all Illumina libraries, < 1.5 in {', '.join(lowl)} ({rng_})"
    elif med >= 1.5:
        lowl = [short(x) for x in runs if named[x] < 1.5]
        s = f"elevated in most libraries; < 1.5 in {', '.join(lowl)} ({rng_})"
    elif mx >= 1.5:
        hil = [short(x) for x in runs if named[x] >= 1.5]
        s = f"elevated in some libraries only (>= 1.5 in {', '.join(hil)}; {rng_})"
    elif mn < 0.5:
        lowl = [short(x) for x in runs if named[x] < 0.5]
        s = f"below single copy (< 0.5) in {', '.join(lowl)} ({rng_})"
    else:
        s = f"near single copy (0.5-1.5 in all; outside the single-copy null in some libraries; {rng_})"
    if r["discordant_between_libraries"]:
        s += "; discordant between libraries"
    if isinstance(r["mmg90"], str) and r["mmg90"]:
        s += f"; multimap group {r['mmg90']} (only the group sum is identifiable)"
    if str(r["contig_edge"]) == "True":
        s += "; contig edge"
    try:
        if float(r["length"]) < 300:
            s += "; short (< 300 bp)"
    except (TypeError, ValueError):
        pass
    return s


if __name__ == "__main__":
    main()
