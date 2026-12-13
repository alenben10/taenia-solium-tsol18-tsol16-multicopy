#!/usr/bin/env python
"""52: ONE joint likelihood across libraries for the number of complete TSOL18 units, TSOL16, the TSO45-type
groups and two controls (round 2, sub-team B1-copy-number; S1-02, S3-13).  Replaces the round-1 "intersection of
per-library 95 % sets" (af_depth_compatibility.tsv compatible_N columns; key
readcn_tsol18_unit_compatible_N_all_libraries).

Stages (repo root):  inputs | tau | rho | fit | all
  nice -n 10 $PY workflow/12_reads/52_joint_copy_number.py all        (~6 min, one thread, ~4 GB RAM)
Needs: 50 (stage counts) and 41 (main dumps + 'extra' step) to have run.

DATA per target and library l (five interpretable libraries; SRR644531 listed in the inputs table only)
 (i)  depth: y_l = log2 of the GC-corrected all-alignment depth ratio of the target to the library's single-copy
      BUSCO baseline, computed with the module's own arrays and curves (q0 mosdepth array; baseline_all of
      sample_baselines.tsv; LOWESS curve of gc_bias_curves.tsv: 'window' scale for regions, 'exon' scale for CDS
      unions - identical to 12_copy_number.py / 16_cross_library.region_ratio).  Within-library null spread
      sigma_l = (log2 q97.5 - log2 q2.5)/3.92 of 300 single-copy units of the same length and GC drawn by the
      module's Sampler (12_copy_number.py; genomic space for regions, BUSCO-CDS space for CDS unions).
      Multi-mapping group L119 + O185 + O186 (mmg90_04): group ratio = sum_m ratio_m * len_m / len(L119 CDS)
      ("copy-equivalents of the L119 CDS"); null of a CDS unit of the L119 length.
 (ii) k-mers (three Illumina libraries; 454 k-mers unusable): y_l = log2(median count of the target's
      assembly-unique 25-mers / BUSCO-CDS k-mer baseline) from the 41 dumps; TSO45-type loci from the 41 'extra'
      pass (median over all 25-mers of the CDS union = genome-wide copies, the quantity wanted for multi-mapping
      groups).  sigma_l = SD of log2(per-gene median / baseline) over BUSCO genes with >= 200 unique k-mers.
 (iii) allele counts (default filter of 50: base quality >= 20, MAPQ >= 0, duplicates excluded, fragments):
      TSOL18 Y69 (T) / H69 at contig_01408:2240; TSOL16 B-type (T) / A-type at contig_02541:4602.
 (iv) TSOL18 head-to-tail junction (HT 5363->1) split-read templates n_l with the single-copy expectation E_l and
      negative-binomial shape k_l from r2_tsol18_junction_census.tsv.  Under the compatible arrangement (two
      inverted arms of head-to-tail units whose partial ends face each other; 42 model M4/M5) the number of HT
      junctions equals the number of complete units N for every arm split; this is an assumption.

MODEL (N = complete units / copies per haploid genome)
  y_l = log2 N + b_l + e_l,  e_l ~ Normal(0, sigma_l^2),  b_l ~ Normal(0, tau^2) independent library effects,
  integrated out:  y_l ~ Normal(log2 N, sigma_l^2 + tau^2).
  GA IIx GC-adjusted variant: y_GAIIx - (a + c * GC_target) with the flank-window regression of 43
  (r2_gc_diagnostic_summary.tsv: intercept, slope, residual SD s_r), variance sigma^2 + s_r^2 (+ tau^2).
  Alleles: k_l ~ BetaBinomial(n_l, j_g/N, rho), j_g = 1..N-1 copies carrying the minor variant in genotype group
  g (Peru genotype 1 = SRR646564 + SRR650708 share N and j; GA IIx, 454 Ti and the GS20 pool each their own j);
  rho from the between-library scatter of minor-variant fractions at the PSV sites of SRR646564 vs SRR650708
  (same DNA; variants_family_loci.tsv; method-of-moments, profile MLE reported beside it).
  HT: n_l ~ NegBin(mean N * E_l * 2^{b_l}, shape k_l) with the SAME b_l as the depth ratio of that library
  (b_l integrated numerically, Gauss-Hermite, 40 nodes).
  Depth and k-mer ratios of one library come from the same reads: never multiplied; k-mers are an alternative
  measurement (separate variants).  log-likelihood for integer N = 1..12 with each j_g profiled (max) ;
  posterior weights under a flat prior on N (j profiled; and j marginalised with a uniform prior on 1..N-1);
  supported set = all N within 1.92 log-likelihood units of the maximum; 95 % posterior set = the smallest set of
  N with cumulative posterior >= 0.95.  Continuous N: same likelihood on a grid N = 1.00-15.00 (step 0.01),
  maximum and the 95 % profile interval (log-lik within 1.92).
  Genotype-specific N: N free per genotype group (GA IIx genotype, Mexico reference genotype, Peru genotype 1,
  GS20 pool) vs one N; the difference of maximised log-likelihoods is reported (no test, no p-value).

TAU  empirical, from collapsed sequence (stage tau): GC-corrected all-alignment ratios of genome 1-kb windows
  (targets.tsv window_1kb; frac_N 0; mappability >= 0.9; the antigen contigs excluded) in the five libraries
  (data/reads/depth/<RUN>/target_depth_all.tsv.gz); 5-kb blocks = mean of 5 consecutive windows.  Windows whose
  median ratio over libraries is 3-7 (sensitivity 2-10, 4-6; WBPS gene CDS unions as an alternative unit).
  tau_total = sqrt(mean over windows of the between-library variance of log2 ratio); tau_excess =
  sqrt(tau_total^2 - mean_l sigma_l(W)^2), with sigma_l(W) the library's null SD at the window length W (the part
  of the spread that the model already carries in sigma_l).  PRIMARY: tau_excess at the target's scale (1 kb for
  targets < 2.5 kb, 5 kb otherwise; selection 3-7).  Also fitted with tau_total, tau = 0.31 (referees), tau = 0
  and tau profiled as a free parameter (maximised jointly with N).

Outputs (results/read_based/): r2_copy_number_inputs.tsv, r2_copy_number_tau.tsv, r2_copy_number_rho.tsv,
  r2_copy_number_joint_likelihood.tsv, r2_copy_number_supported_sets.tsv, r2_copy_number_genotype_N.tsv;
  row appended to r2_superseded_files.tsv.  Scratch: data/reads/r2_copy_number/.
Seeds: the module Sampler's own generator (12_copy_number.RNG, seed 20261211; draws in a fixed order).
No p-values, q-values or z-scores.
"""
from __future__ import annotations

import importlib.util
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.special import gammaln, logsumexp
from scipy.stats import betabinom, binom, nbinom, norm

HERE = Path(__file__).resolve().parent


def _load(name, fn):
    s = importlib.util.spec_from_file_location(name, HERE / fn)
    m = importlib.util.module_from_spec(s)
    s.loader.exec_module(m)
    return m


dc = _load("dc", "19_depth_common.py")
lc = _load("lc", "49_r2_locus_common.py")
REPO, RES = dc.REPO, dc.RES
WORK = REPO / "data/reads/r2_copy_number"
WORK.mkdir(parents=True, exist_ok=True)
KDIR = REPO / "data/reads/r2_locus/kmers"

FIVE = ["SRR524725", "SRR522869", "SRR522868", "SRR646564", "SRR650708"]
DEPTH_RUNS = FIVE + ["SRR644531"]
KRUNS = ["SRR646564", "SRR524725", "SRR650708"]
GROUP = {"SRR524725": "Mexico genotype A (GA IIx)", "SRR522869": "Mexico reference genotype (454 Ti)",
         "SRR522868": "Mexico pool (454 GS20)", "SRR646564": "Peru genotype 1", "SRR650708": "Peru genotype 1"}
GA = "SRR524725"
NMAX = 12
NGRID = np.round(np.arange(1.0, 15.0001, 0.01), 2)
GH_X, GH_W = np.polynomial.hermite.hermgauss(40)
C18, C16, C31 = lc.C18, lc.C16, lc.C31

OUT_IN = RES / "r2_copy_number_inputs.tsv"
OUT_TAU = RES / "r2_copy_number_tau.tsv"
OUT_RHO = RES / "r2_copy_number_rho.tsv"
OUT_LIK = RES / "r2_copy_number_joint_likelihood.tsv"
OUT_SET = RES / "r2_copy_number_supported_sets.tsv"
OUT_GEN = RES / "r2_copy_number_genotype_N.tsv"
SUPERSEDED_LIST = RES / "r2_superseded_files.tsv"


def log(*a):
    print(time.strftime("%H:%M:%S"), *a, file=sys.stderr, flush=True)


# ============================================================================================ targets
def tblocks(T, locus):
    r = T[(T.parent == locus) & (T.feature_type == "CDS_union")].iloc[0]
    return r.contig, dc.str_to_blocks(r.blocks)


def target_defs(T):
    L16 = len(lc.seq(C16))
    D = [
        dict(target="TSOL18_unit_body", label="TSOL18 complete units: unit body contig_01408:1-4609", kind="region",
             contig=C18, blocks=[(0, 4609)], kmer=("CONTIG", C18, 0, 4609), allele="contig_01408:2240:T",
             allele_label="Y69 (T) / H69 (C) at contig_01408:2240", ht=True, expected="complete units N"),
        dict(target="TSOL18_CDS_span", label="TSOL18 complete units: CDS span contig_01408:1843-2986", kind="region",
             contig=C18, blocks=[(1842, 2986)], kmer=("CONTIG", C18, 1842, 2986), allele="contig_01408:2240:T",
             allele_label="Y69 (T) / H69 (C) at contig_01408:2240", ht=True, expected="complete units N"),
        dict(target="TSOL16_contig", label="TSOL16: contig_02541 (whole)", kind="region", contig=C16,
             blocks=[(0, L16)], kmer=("CONTIG", C16, 0, L16), allele="contig_02541:4602:T",
             allele_label="B-type T37M (T) / A-type (C) at contig_02541:4602", ht=False, expected="copies"),
        dict(target="TSOL16_CDS_span", label="TSOL16: CDS span contig_02541:3245-5749", kind="region", contig=C16,
             blocks=[(3244, 5749)], kmer=("CONTIG", C16, 3244, 5749), allele="contig_02541:4602:T",
             allele_label="B-type T37M (T) / A-type (C) at contig_02541:4602", ht=False, expected="copies"),
    ]
    for loc, name, members in (("L119", "TSO45-type group L119 + O185 + O186 (mmg90_04; copy-equivalents of the L119 CDS)",
                                ["tsol_wbps:L119", "tsol_wbps:O185", "tsol_wbps:O186"]),
                               ("L011", "TSO45-type L011 (CDS union; partial at contig edge)", ["tsol_wbps:L011"]),
                               ("L014", "TSO45-type L014 (CDS union)", ["tsol_wbps:L014"]),
                               ("L047", "TSO45-type L047 (CDS union)", ["tsol_wbps:L047"])):
        c, bl = tblocks(T, members[0])
        D.append(dict(target=f"TSO45_{loc}" + ("_group" if len(members) > 1 else ""), label=name, kind="cds",
                      contig=c, blocks=bl, members=members, kmer=("EXTRA", f"CDS|{members[0]}"), allele=None,
                      ht=False, expected="copies"))
    c, bl = tblocks(T, "tsol_wbps:L012")
    D.append(dict(target="Tso31_L012_control", label="Tso31 L012 (CDS union; single-copy control)", kind="cds",
                  contig=c, blocks=bl, kmer=("L012", "L012|span", None, None), allele=None, ht=False,
                  expected="1 (single-copy control)"))
    D.append(dict(target="TSOL18_flank_control", label="TSOL18 flank contig_01408:5365-18098 (~2-copy control)",
                  kind="region", contig=C18, blocks=[(5364, 18098)], kmer=("CONTIG", C18, 5364, 18098), allele=None,
                  ht=False, expected="~2 (flank control)"))
    return D


# ============================================================================================ inputs
class DepthEngine:
    def __init__(self):
        self.T = pd.read_csv(RES / "targets.tsv", sep="\t", low_memory=False)
        self.T["start0"] = self.T.start0.astype("Int64")
        self.T["end"] = self.T.end.astype("Int64")
        self.fai = pd.read_csv(dc.TGT / "genome_offsets.tsv", sep="\t")
        self.off = dict(zip(self.fai.contig, self.fai.offset))
        codes, _ = dc.load_concat(dc.REF)
        self.codes = codes
        self.isgc_cs = dc.prefix(((codes == 2) | (codes == 3)).astype(np.int8))
        self.acgt_cs = dc.prefix((codes > 0).astype(np.int8))
        self.cn12 = _load("cn12", "12_copy_number.py")
        self.sampler = self.cn12.Sampler(self.T, self.fai, self.isgc_cs, self.acgt_cs)
        self.base = pd.read_csv(RES / "sample_baselines.tsv", sep="\t").set_index("sample_id")
        self.curves = pd.read_csv(RES / "gc_bias_curves.tsv", sep="\t")

    def gc_of(self, contig, blocks):
        o = self.off[contig]
        g = sum(self.isgc_cs[o + e] - self.isgc_cs[o + a] for a, e in blocks)
        n = sum(self.acgt_cs[o + e] - self.acgt_cs[o + a] for a, e in blocks)
        return float(g / max(1, n))

    def gcfac(self, run, scale, gc):
        cv = self.curves[(self.curves.sample_id == run) & (self.curves["mode"] == "all") & (self.curves.scale == scale)]
        lo, hi = cv.gc_fit_range_lo.iloc[0], cv.gc_fit_range_hi.iloc[0]
        return np.interp(np.clip(gc, lo, hi), cv.gc.values, cv.fitted_ratio.values)

    def load_run(self, run):
        self.run = run
        q0 = np.load(dc.DEPTH / run / "q0.depth.npy", mmap_mode="r")
        self.q0 = q0
        self.cs = dc.prefix(np.asarray(q0, dtype=np.int64))
        self.cds_cs = dc.prefix(np.asarray(q0, dtype=np.int64)[self.sampler.cds_gidx])
        self.B = float(self.base.loc[run, "baseline_all"])

    def ratio(self, contig, blocks, kind):
        o = self.off[contig]
        L = sum(e - a for a, e in blocks)
        s = sum(self.cs[o + e] - self.cs[o + a] for a, e in blocks)
        gc = self.gc_of(contig, blocks)
        scale = "exon" if kind == "cds" else "window"
        raw = s / L / self.B
        return raw / float(self.gcfac(self.run, scale, gc)), raw, gc, L

    def null(self, L, gc, kind):
        space = "cds" if kind == "cds" else "genomic"
        nd = self.sampler.draw(space, L, gc)
        if nd is None or nd["n"] < 20:
            return np.array([]), np.nan
        sums = self.sampler.sums(nd, self.cds_cs, self.cs)
        nf = self.gcfac(self.run, "exon" if kind == "cds" else "window", nd["gc"])
        return sums / L / self.B / nf, nd["tol"]


def kmer_tables():
    """BUSCO k-mer baseline and per-gene null SD for each Illumina run, plus a region-median function."""
    t = pd.read_csv(KDIR / "targets.tsv.gz", sep="\t")
    asm = pd.read_csv(KDIR / "asm.counts", sep=" ", header=None, names=["canon", "n"])
    t["asm"] = t.canon.map(dict(zip(asm.canon, asm.n))).fillna(0).astype(int)
    out = {}
    for run in KRUNS:
        c = pd.read_csv(KDIR / f"{run}.counts", sep=" ", header=None, names=["canon", "n"])
        cnt = dict(zip(c.canon, c.n))
        x = t.copy()
        x["n"] = x.canon.map(cnt).fillna(0).astype(int)
        b = x[x.label.str.startswith("BUSCO|") & (x.asm == 1)]
        base = float(np.median(b.n))
        g = b.groupby("label").n.agg(["median", "size"])
        g = g[g["size"] >= 200]
        lg = np.log2(np.maximum(g["median"].values, 0.5) / base)
        q = np.percentile(lg, [2.5, 97.5])
        out[run] = dict(base=base, sd=(q[1] - q[0]) / 3.92, n_genes=len(g), lo=2 ** q[0], hi=2 ** q[1], t=x)
    return out


def stage_inputs():
    eng = DepthEngine()
    D = target_defs(eng.T)
    rows = []
    for run in DEPTH_RUNS:
        eng.load_run(run)
        log("depth", run)
        for d in D:
            members = d.get("members", [None])
            if len(members) > 1:   # multi-mapping group
                ratios, mrows = [], []
                Lref = None
                for m in members:
                    c, bl = tblocks(eng.T, m)
                    r, raw, gc, L = eng.ratio(c, bl, "cds")
                    if Lref is None:
                        Lref, gcref = L, gc
                    ratios.append(r * L)
                    rows.append(dict(target=d["target"], library=run, method="depth (member, GC-corrected)",
                                     member=m, ratio=r, ratio_raw=raw, gc=gc, length=L,
                                     source="data/reads/depth/<RUN>/q0.depth.npy; sample_baselines.tsv; gc_bias_curves.tsv (exon)"))
                r = sum(ratios) / Lref
                gc, L = gcref, Lref
                raw = np.nan
            else:
                r, raw, gc, L = eng.ratio(d["contig"], d["blocks"], d["kind"])
            nul, tol = eng.null(L, gc, d["kind"])
            ok = nul[nul > 0]
            lo, hi = (np.percentile(ok, [2.5, 97.5]) if len(ok) >= 20 else (np.nan, np.nan))
            sd = (np.log2(hi) - np.log2(lo)) / 3.92 if np.isfinite(lo) else np.nan
            rows.append(dict(target=d["target"], library=run, method="depth (GC-corrected, all alignments)", member="",
                             ratio=r, ratio_raw=raw, log2_ratio=np.log2(r) if r > 0 else np.nan, gc=gc, length=L,
                             null_lo=lo, null_hi=hi, null_sd_log2=sd,
                             null_robust_sd_log2=1.4826 * np.median(np.abs(np.log2(ok) - np.median(np.log2(ok)))) if len(ok) else np.nan,
                             null_n=len(nul), null_gc_tol=tol, genotype_group=GROUP.get(run, "Peru genotype 2 (not used in the model)"),
                             used_in_model=run in FIVE,
                             note=("GA IIx raw ratio: shown as this library only, beside its GC diagnostic "
                                   "(r2_gc_diagnostic_summary.tsv); never the end of a range") if run == GA else "",
                             source=("data/reads/depth/<RUN>/q0.depth.npy; sample_baselines.tsv baseline_all; "
                                     f"gc_bias_curves.tsv ({'exon' if d['kind'] == 'cds' else 'window'} scale); "
                                     "null: 12_copy_number.Sampler")))
    # GC-adjusted GA IIx (TSOL18 targets; flank-window regression of 43)
    gd = pd.read_csv(RES / "r2_gc_diagnostic_summary.tsv", sep="\t")
    ga = gd[(gd.row_type == "gc_adjusted_estimate")].iloc[0]
    a, c, sr = float(ga.flank_fit_intercept), float(ga.flank_fit_slope_per_gc), float(ga.flank_fit_resid_sd_log2)
    X = pd.DataFrame(rows)
    adj = []
    for t in ("TSOL18_unit_body", "TSOL18_CDS_span"):
        x = X[(X.target == t) & (X.library == GA) & (X.method.str.startswith("depth (GC"))].iloc[0]
        ex = a + c * x.gc
        adj.append(dict(target=t, library=GA, method="depth, GA IIx GC-adjusted (flank regression of 43)", member="",
                        ratio=x.ratio / 2 ** ex, ratio_raw=x.ratio, log2_ratio=np.log2(x.ratio) - ex, gc=x.gc,
                        length=x.length, null_lo=x.null_lo, null_hi=x.null_hi,
                        null_sd_log2=float(np.sqrt(x.null_sd_log2 ** 2 + sr ** 2)), null_n=x.null_n,
                        genotype_group=GROUP[GA], used_in_model=True,
                        note=(f"log2 excess at target GC = {a:.3f} + {c:.3f} x GC = {ex:.3f}; variance adds the flank-fit "
                              f"residual SD {sr:.3f}^2; assumes equal flank copy number in GA IIx genotype and Peru genotype 1"),
                        source="r2_gc_diagnostic_summary.tsv (row_type gc_adjusted_estimate: intercept, slope, residual SD)"))
    # k-mers
    K = kmer_tables()
    ex = pd.read_csv(RES / "r2_copy_number_kmer_extra.tsv", sep="\t") if (RES / "r2_copy_number_kmer_extra.tsv").exists() else None
    for run in KRUNS:
        k = K[run]
        t = k["t"]
        for d in D:
            src, *rest = d["kmer"]
            if src == "CONTIG":
                lab, a0, e0 = f"CONTIG|{rest[0]}", rest[1], rest[2]
                y = t[(t.label == lab) & (t.asm == 1) & (t.pos >= a0) & (t.pos + 25 <= e0)]
                med = float(np.median(y.n)) if len(y) else np.nan
                nk = len(y)
                srcf = "data/reads/r2_locus/kmers/<RUN>.counts (41 main dumps); assembly-unique 25-mers"
            elif src == "L012":
                y = t[(t.label == rest[0]) & (t.asm == 1)]
                med, nk = float(np.median(y.n)), len(y)
                srcf = "data/reads/r2_locus/kmers/<RUN>.counts (41 main dumps; L012 span); assembly-unique 25-mers"
            else:
                if ex is None:
                    continue
                y = ex[(ex.library == run) & (ex.feature == rest[0])]
                if not len(y):
                    continue
                med, nk = float(y.median_count_all.iloc[0]), int(y.n_kmers.iloc[0])
                srcf = "r2_copy_number_kmer_extra.tsv (41 'extra' pass; all 25-mers of the CDS union)"
            r = med / k["base"]
            adj_note = ""
            rows_k = dict(target=d["target"], library=run, method="k-mer (mapping-free)", member="", ratio=r,
                          log2_ratio=np.log2(r) if r > 0 else np.nan, length=sum(e - a for a, e in d["blocks"]),
                          n_kmers=nk, kmer_baseline=k["base"], null_lo=k["lo"], null_hi=k["hi"],
                          null_sd_log2=k["sd"], null_n=k["n_genes"], genotype_group=GROUP[run], used_in_model=True,
                          note=("GA IIx raw ratio: shown as this library only, beside its GC diagnostic" if run == GA else ""),
                          source=srcf + "; null = per-gene medians of BUSCO genes with >= 200 unique 25-mers")
            rows.append(rows_k)
            if run == GA and d["target"] in ("TSOL18_unit_body", "TSOL18_CDS_span"):
                x = X[(X.target == d["target"]) & (X.library == GA) & (X.method.str.startswith("depth (GC"))].iloc[0]
                exg = a + c * x.gc
                adj.append(dict(rows_k, method="k-mer, GA IIx GC-adjusted (flank regression of 43)", ratio=r / 2 ** exg,
                                log2_ratio=np.log2(r) - exg, null_sd_log2=float(np.sqrt(k["sd"] ** 2 + sr ** 2)),
                                note=f"same log2 excess as for depth at this GC ({exg:.3f}); assumption: the GC-linked excess "
                                     "is in the reads (k-mers show it too: unit body 7.09 vs Peru PE 4.44)"))
    rows += adj
    # allele counts (50) and HT junctions (census)
    V = pd.read_csv(RES / "r2_variant_counts_all_material.tsv", sep="\t")
    V = V[(V.min_base_quality == 20) & (V.min_mapq == 0) & (V.duplicates == "excluded") & (V.fragment_class == "all")]
    for d in D:
        if d["allele"] is None:
            continue
        for run in FIVE + ["SRR644531"]:
            v = V[(V.site_id == d["allele"]) & (V.library == run)].iloc[0]
            rows.append(dict(target=d["target"], library=run, method="allele counts (minor variant / total fragments)",
                             member=d["allele_label"], n_minor=int(v.n_alt), n_total=int(v.total_ref_alt),
                             ratio=v.alt_fraction, genotype_group=GROUP.get(run, "Peru genotype 2 (not used)"),
                             used_in_model=run in FIVE,
                             source="r2_variant_counts_all_material.tsv (bq>=20, MAPQ>=0, duplicates excluded, fragments)"))
    cen = pd.read_csv(RES / "r2_tsol18_junction_census.tsv", sep="\t")
    ht = cen[(cen.junction_id == "HT") & (cen.evidence_type == "split_reads")]
    for d in D:
        if not d["ht"]:
            continue
        for r in ht.itertuples():
            if r.library not in FIVE + ["SRR644531"]:
                continue
            rows.append(dict(target=d["target"], library=r.library, method="HT junction split-read templates",
                             member="HT 5363->1", n_ht=int(r.n), sc_expect=float(r.sc_expect_mean),
                             nb_shape=float(r.sc_nb_shape), ratio=float(r.copies), null_lo=float(r.copies_lo95),
                             null_hi=float(r.copies_hi95), genotype_group=GROUP.get(r.library, "Peru genotype 2 (not used)"),
                             used_in_model=r.library in FIVE,
                             note="observable of N only under the compatible arrangement (HT junctions = N for every arm split)",
                             source="r2_tsol18_junction_census.tsv (junction_id HT, split_reads; NB shape from 2,998 BUSCO points)"))
    I = pd.DataFrame(rows)
    lead = ["target", "library", "genotype_group", "method", "member", "ratio", "log2_ratio", "null_sd_log2", "null_lo",
            "null_hi", "n_minor", "n_total", "n_ht", "sc_expect", "nb_shape", "used_in_model", "note", "source"]
    I = I[[c for c in lead if c in I.columns] + [c for c in I.columns if c not in lead]]
    lc.write_tsv(I, OUT_IN)
    # null SD at window scales for tau (per library), from the same Sampler
    srows = []
    for run in FIVE:
        eng.load_run(run)
        for W in (1000, 5000):
            for gc in (0.40, 0.43, 0.46):
                nul, tol = eng.null(W, gc, "region")
                ok = nul[nul > 0]
                lo, hi = np.percentile(ok, [2.5, 97.5])
                srows.append(dict(library=run, window_bp=W, gc=gc, null_sd_log2=(np.log2(hi) - np.log2(lo)) / 3.92))
        nul, tol = eng.null(600, 0.43, "cds")
        ok = nul[nul > 0]
        lo, hi = np.percentile(ok, [2.5, 97.5])
        srows.append(dict(library=run, window_bp="cds600", gc=0.43, null_sd_log2=(np.log2(hi) - np.log2(lo)) / 3.92))
    pd.DataFrame(srows).to_csv(WORK / "null_sd_windows.tsv", sep="\t", index=False)
    log("inputs written", OUT_IN)


# ============================================================================================ tau
def stage_tau():
    T = pd.read_csv(RES / "targets.tsv", sep="\t", low_memory=False,
                    usecols=["target_id", "class", "contig", "start0", "end", "length", "frac_N", "map74", "map100",
                             "feature_type", "gc"])
    excl = {C18, C16, C31, "pathogen_TSM_contig_04413", "pathogen_TSM_contig_01377", "pathogen_TSM_contig_09015",
            "pathogen_TSM_contig_09345"}
    R = {}
    for run in FIVE:
        d = pd.read_csv(dc.DEPTH / run / "target_depth_all.tsv.gz", sep="\t", usecols=["target_id", "norm_all_gc"])
        R[run] = dict(zip(d.target_id, d.norm_all_gc))
    W = T[(T["class"] == "window_1kb") & (T.length == 1000) & (T.frac_N == 0) & (T.map100 >= 0.9) & (T.map74 >= 0.9)
          & ~T.contig.isin(excl)].copy()
    for run in FIVE:
        W[run] = W.target_id.map(R[run])
    W = W.dropna(subset=FIVE)
    W = W[(W[FIVE] > 0).all(axis=1)]
    W["blk"] = W.start0.astype(int) // 5000
    G5 = W.groupby(["contig", "blk"]).filter(lambda g: len(g) == 5).groupby(["contig", "blk"])[FIVE].mean().reset_index()
    genes = T[(T["class"] == "wbps_gene") & (T.feature_type == "CDS_union") & (T.length >= 300)
              & ~T.contig.isin(excl)].copy()
    for run in FIVE:
        genes[run] = genes.target_id.map(R[run])
    genes = genes.dropna(subset=FIVE)
    genes = genes[(genes[FIVE] > 0).all(axis=1)]
    nsd = pd.read_csv(WORK / "null_sd_windows.tsv", sep="\t")
    within = {"1kb": float((nsd[nsd.window_bp.astype(str) == "1000"].groupby("library").null_sd_log2.mean() ** 2).mean()),
              "5kb": float((nsd[nsd.window_bp.astype(str) == "5000"].groupby("library").null_sd_log2.mean() ** 2).mean()),
              "gene_CDS": float((nsd[nsd.window_bp.astype(str) == "cds600"].groupby("library").null_sd_log2.mean() ** 2).mean())}
    rows = []
    for scale, df in (("1kb", W), ("5kb", G5), ("gene_CDS", genes)):
        y = np.log2(df[FIVE].values.astype(float))
        med = np.median(df[FIVE].values.astype(float), axis=1)
        for lo, hi in ((3, 7), (2, 10), (4, 6), (1.5, 2.5), (0.8, 1.25)):
            sel = (med >= lo) & (med <= hi)
            ys = y[sel]
            if len(ys) < 10:
                continue
            v = ys.var(axis=1, ddof=1)
            tot = float(np.sqrt(v.mean()))
            dev = ys - ys.mean(axis=1, keepdims=True)
            offs = dev.mean(axis=0)
            res = dev - offs
            v2 = (res ** 2).sum(axis=1) / (len(FIVE) - 1)
            excess = float(np.sqrt(max(0.0, v.mean() - within[scale])))
            rows.append(dict(scale=scale, selection=f"median ratio over the five libraries {lo}-{hi}", n_units=int(sel.sum()),
                             tau_total=tot, tau_median_sd=float(np.median(np.sqrt(v))),
                             tau_robust=float(1.4826 * np.median(np.abs(dev))) * np.sqrt(len(FIVE) / (len(FIVE) - 1)),
                             mean_within_library_null_var=within[scale], tau_excess=excess,
                             tau_after_removing_library_offsets=float(np.sqrt(v2.mean())),
                             **{f"offset_log2_{r}": float(o) for r, o in zip(FIVE, offs)}))
    Tt = pd.DataFrame(rows)
    lc.write_tsv(Tt, OUT_TAU)
    log("tau table written")
    print(Tt[["scale", "selection", "n_units", "tau_total", "tau_excess", "tau_after_removing_library_offsets",
              "offset_log2_SRR524725"]].to_string())


def tau_for(length):
    Tt = pd.read_csv(OUT_TAU, sep="\t")
    sc = "1kb" if length < 2500 else "5kb"
    r = Tt[(Tt.scale == sc) & (Tt.selection.str.endswith("3-7"))].iloc[0]
    return dict(excess=float(r.tau_excess), total=float(r.tau_total), scale=sc)


# ============================================================================================ rho
def stage_rho():
    v = pd.read_csv(RES / "variants_family_loci.tsv", sep="\t", low_memory=False)
    p = v[(v.type == "SNV") & v.run.isin(["SRR646564", "SRR650708"]) & ~v.contig.isin([C18, C16])]
    w = p.pivot_table(index=["contig", "pos", "alt"], columns="run", values=["ref_q0", "alt_q0"], aggfunc="first").dropna()
    k1, k2 = w[("alt_q0", "SRR646564")].values, w[("alt_q0", "SRR650708")].values
    n1 = k1 + w[("ref_q0", "SRR646564")].values
    n2 = k2 + w[("ref_q0", "SRR650708")].values
    f = (k1 + k2) / np.maximum(1, n1 + n2)
    sel = (n1 >= 20) & (n2 >= 20) & (f >= 0.1) & (f <= 0.9)
    k1, k2, n1, n2, f = k1[sel], k2[sel], n1[sel], n2[sel], f[sel]
    # method of moments: E (f1-f2)^2 = p(1-p) [ (1+(n1-1)rho)/n1 + (1+(n2-1)rho)/n2 ]
    d2 = ((k1 / n1) - (k2 / n2)) ** 2
    pq = f * (1 - f) * (n1 + n2) / (n1 + n2 - 1)
    a0 = (pq * (1 / n1 + 1 / n2)).sum()
    a1 = (pq * ((n1 - 1) / n1 + (n2 - 1) / n2)).sum()
    rho_mom = max(0.0, (d2.sum() - a0) / a1)
    # likelihoods over a rho grid: (a) profile, one free p per site (biased towards 0 with two libraries);
    # (b) integrated over p ~ Uniform(0, 1) per site (grid), used in the model
    pg = np.arange(0.0025, 1.0, 0.005)
    rows = []
    for rho in [0.0, 0.001, 0.002, 0.005, 0.0075, 0.01, 0.0125, 0.015, 0.0175, 0.02, 0.025, 0.03, 0.04, 0.05, 0.07, 0.1]:
        if rho == 0:
            ll = binom.logpmf(k1[:, None], n1[:, None], pg[None, :]) + binom.logpmf(k2[:, None], n2[:, None], pg[None, :])
        else:
            al, be = pg * (1 - rho) / rho, (1 - pg) * (1 - rho) / rho
            ll = (betabinom.logpmf(k1[:, None], n1[:, None], al[None, :], be[None, :]) +
                  betabinom.logpmf(k2[:, None], n2[:, None], al[None, :], be[None, :]))
        rows.append(dict(rho=rho, loglik_profile_sites=float(ll.max(axis=1).sum()),
                         loglik_integrated_p=float((logsumexp(ll, axis=1) - np.log(len(pg))).sum())))
    P = pd.DataFrame(rows)
    P["delta_to_max_profile"] = P.loglik_profile_sites.max() - P.loglik_profile_sites
    P["delta_to_max_integrated"] = P.loglik_integrated_p.max() - P.loglik_integrated_p
    rho_mle = float(P.loc[P.loglik_profile_sites.idxmax(), "rho"])
    rho_int = float(P.loc[P.loglik_integrated_p.idxmax(), "rho"])
    z = d2 / (f * (1 - f) * (1 / n1 + 1 / n2))
    P["n_sites"] = int(sel.sum())
    P["rho_method_of_moments"] = rho_mom
    P["rho_profile_mle_grid"] = rho_mle
    P["rho_integrated_mle_grid"] = rho_int
    P["rho_used"] = rho_int
    P["binomial_z2_median_mean"] = f"{np.median(z):.2f} / {z.mean():.2f} (binomial expectation 0.45 / 1.0)"
    P["note"] = ("sites: SNVs of variants_family_loci.tsv with >= 20 fragments in both Peru genotype 1 libraries and pooled "
                 "minor fraction 0.1-0.9 (TSOL18/TSOL16 contigs excluded); rho_used = maximum of the likelihood integrated "
                 "over a uniform p per site (agrees with the method of moments); the profile MLE with one free p per site "
                 "and only two libraries is biased towards 0; rho > 0 clearly (binomial log-lik far below): beta-binomial used")
    lc.write_tsv(P, OUT_RHO)
    log(f"rho: {int(sel.sum())} sites, moments {rho_mom:.4f}, profile grid MLE {rho_mle}, integrated MLE {rho_int}")


# ============================================================================================ likelihood
def bb_logpmf(k, n, p, rho):
    p = np.clip(p, 1e-9, 1 - 1e-9)
    if rho <= 0:
        return binom.logpmf(k, n, p)
    al, be = p * (1 - rho) / rho, (1 - p) * (1 - rho) / rho
    return betabinom.logpmf(k, n, al, be)


def lib_ll(N, obs, tau, use_ht):
    """log-likelihood of one library's measurement(s) at copy number N (array), b_l integrated out."""
    N = np.atleast_1d(np.asarray(N, float))
    y, s = obs.get("y"), obs.get("sd")
    if not use_ht or obs.get("n_ht") is None:
        if y is None:
            return np.zeros_like(N)
        return norm.logpdf(y, np.log2(N), np.sqrt(s ** 2 + tau ** 2))
    bs = np.sqrt(2) * tau * GH_X if tau > 0 else np.array([0.0])
    ws = GH_W / np.sqrt(np.pi) if tau > 0 else np.array([1.0])
    out = []
    for n_ in N:
        mu = n_ * obs["E"] * 2.0 ** bs
        k = obs["k"]
        lht = nbinom.logpmf(obs["n_ht"], k, k / (k + mu))
        ld = norm.logpdf(y, np.log2(n_) + bs, s) if y is not None else 0.0
        out.append(logsumexp(lht + ld, b=ws))
    return np.array(out)


def allele_ll(N, groups, rho):
    """sum over genotype groups of max_j (and log-mean_j) of the allele log-likelihood; groups: {g: [(k, n), ...]}.
    Returns (profile ll, marginal ll, {g: best j}) for each N in the array."""
    N = np.atleast_1d(np.asarray(N, float))
    prof = np.zeros_like(N)
    marg = np.zeros_like(N)
    bestj = [dict() for _ in N]
    for g, kn in groups.items():
        for i, n_ in enumerate(N):
            jmax = int(np.ceil(n_)) - 1
            if jmax < 1:
                prof[i] = marg[i] = -np.inf
                continue
            js = np.arange(1, jmax + 1)
            ll = np.zeros(len(js))
            for k, n in kn:
                ll += bb_logpmf(k, n, js / n_, rho)
            prof[i] += ll.max()
            marg[i] += logsumexp(ll) - np.log(len(js))
            bestj[i][g] = int(js[ll.argmax()])
    return prof, marg, bestj


def build_obs(I, target, method, libs, gc_adjusted=False):
    obs = {}
    for run in libs:
        m = method
        if gc_adjusted and run == GA:
            m = {"depth (GC-corrected, all alignments)": "depth, GA IIx GC-adjusted (flank regression of 43)",
                 "k-mer (mapping-free)": "k-mer, GA IIx GC-adjusted (flank regression of 43)"}[method]
        x = I[(I.target == target) & (I.library == run) & (I.method == m)]
        if not len(x):
            continue
        x = x.iloc[0]
        obs[run] = dict(y=float(x.log2_ratio), sd=float(x.null_sd_log2))
    return obs


def add_ht(I, target, obs, libs):
    x = I[(I.target == target) & (I.method == "HT junction split-read templates")]
    for run in libs:
        r = x[x.library == run]
        if not len(r):
            continue
        r = r.iloc[0]
        obs.setdefault(run, dict(y=None, sd=None))
        obs[run].update(n_ht=int(r.n_ht), E=float(r.sc_expect), k=float(r.nb_shape))
    return obs


def allele_groups(I, target, libs):
    x = I[(I.target == target) & I.method.str.startswith("allele counts")]
    G = {}
    for run in libs:
        r = x[x.library == run]
        if not len(r):
            continue
        r = r.iloc[0]
        G.setdefault(GROUP[run], []).append((int(r.n_minor), int(r.n_total)))
    return G


_ALLELE_CACHE = {}


def evaluate(obs, alle, tau, rho, use_ht, Nvals):
    ll = np.zeros(len(Nvals))
    for run, o in obs.items():
        ll += lib_ll(Nvals, o, tau, use_ht)
    bestj = [dict() for _ in Nvals]
    marg = ll.copy()
    if alle:
        key = (repr(sorted(alle.items())), rho, len(Nvals), float(Nvals[0]), float(Nvals[-1]))
        if key not in _ALLELE_CACHE:
            _ALLELE_CACHE[key] = allele_ll(Nvals, alle, rho)
        pa, ma, bestj = _ALLELE_CACHE[key]
        marg = ll + ma
        ll = ll + pa
    return ll, marg, bestj


def sets_from(ll, Ns):
    mx = np.nanmax(ll)
    sup = [int(n) for n, v in zip(Ns, ll) if v >= mx - 1.92]
    w = np.exp(ll - mx)
    w = w / w.sum()
    order = np.argsort(-w)
    cum, post = 0.0, []
    for i in order:
        post.append(int(Ns[i]))
        cum += w[i]
        if cum >= 0.95:
            break
    return sup, sorted(post), w


def fmt_set(s):
    if not s:
        return "{}"
    s = sorted(s)
    if s == list(range(s[0], s[-1] + 1)) and len(s) > 2:
        return "{" + f"{s[0]}-{s[-1]}" + "}"
    return "{" + ", ".join(map(str, s)) + "}"


def variants_for(d, I):
    """(variant name, measurement method, libraries, use_allele, use_ht, gc_adjusted)."""
    has_k = len(I[(I.target == d["target"]) & (I.method == "k-mer (mapping-free)")]) > 0
    no_ga = [r for r in FIVE if r != GA]
    V = [("depth | five libraries", "depth (GC-corrected, all alignments)", FIVE, False, False, False),
         ("depth | four libraries (without GA IIx)", "depth (GC-corrected, all alignments)", no_ga, False, False, False)]
    if d["target"] in GCADJ_TARGETS:
        V.append(("depth | five libraries, GA IIx GC-adjusted", "depth (GC-corrected, all alignments)", FIVE, False, False, True))
    if has_k:
        V += [("k-mers | three Illumina libraries", "k-mer (mapping-free)", KRUNS, False, False, False),
              ("k-mers | two Illumina libraries (without GA IIx)", "k-mer (mapping-free)", [r for r in KRUNS if r != GA],
               False, False, False)]
        if d["target"] in GCADJ_TARGETS:
            V.append(("k-mers | three Illumina libraries, GA IIx GC-adjusted", "k-mer (mapping-free)", KRUNS, False, False, True))
    if d["allele"]:
        V += [("allele fraction only | five libraries", None, FIVE, True, False, False),
              ("depth + allele fraction | five libraries", "depth (GC-corrected, all alignments)", FIVE, True, False, False),
              # final integration (R, 2026-12-13; C2 open issue 6): label fix only - this variant takes the DEPTH of the four
              # libraries without GA IIx but the Y69 read fraction of all FIVE (allele_groups(..., FIVE) below; libraries_used
              # lists five); the former label 'depth + allele fraction | four libraries (without GA IIx)' said otherwise
              ("depth + allele fraction | depth of four libraries (without GA IIx), alleles of five", "depth (GC-corrected, all alignments)", no_ga, True, False, False)]
        if d["target"] in GCADJ_TARGETS:
            V.append(("depth + allele fraction | five libraries, GA IIx GC-adjusted", "depth (GC-corrected, all alignments)",
                      FIVE, True, False, True))
        if has_k:
            V.append(("k-mers + allele fraction | k-mers of three Illumina libraries, alleles of five",
                      "k-mer (mapping-free)", KRUNS, True, False, False))
    if d["ht"]:
        V += [("HT junctions only | five libraries [assumes the compatible arrangement]", None, FIVE, False, True, False),
              ("depth + allele fraction + HT junctions | five libraries [assumes the compatible arrangement]",
               "depth (GC-corrected, all alignments)", FIVE, True, True, False),
              ("depth + allele fraction + HT junctions | five libraries, GA IIx GC-adjusted [assumes the compatible arrangement]",
               "depth (GC-corrected, all alignments)", FIVE, True, True, True)]
    return V


def stage_fit():
    I = pd.read_csv(OUT_IN, sep="\t", low_memory=False)
    rho = float(pd.read_csv(OUT_RHO, sep="\t").rho_used.iloc[0])
    eng_T = pd.read_csv(RES / "targets.tsv", sep="\t", low_memory=False, usecols=["parent", "feature_type", "contig", "blocks"])
    D = target_defs(eng_T)
    lik_rows, set_rows, gen_rows = [], [], []
    Ns = np.arange(1, NMAX + 1)
    for d in D:
        L = sum(e - a for a, e in d["blocks"])
        tt = tau_for(L)
        taus = [("empirical excess (primary)", tt["excess"]), ("empirical total", tt["total"]),
                ("0.31 (referees)", 0.31), ("0 (no library term)", 0.0)]
        for vname, method, libs, use_al, use_ht, gcadj in variants_for(d, I):
            obs = build_obs(I, d["target"], method, libs, gcadj) if method else {}
            if use_ht:
                obs = add_ht(I, d["target"], obs, libs)
            alle = allele_groups(I, d["target"], FIVE) if use_al else {}
            used = sorted(set(obs) | {r for r in FIVE if use_al})
            # profiled tau: maximise jointly over tau (grid) and N
            tgrid = np.round(np.arange(0.0, 1.001, 0.01), 2)
            best = (-np.inf, None)
            for t_ in tgrid:
                l_, _, _ = evaluate(obs, alle, t_, rho, use_ht, NGRID[::10])
                if np.nanmax(l_) > best[0]:
                    best = (np.nanmax(l_), t_)
            tprof = best[1] if (obs or use_ht) else 0.0
            for tmode, tau in taus + [(f"profiled (free; MLE {tprof:.2f})", tprof)]:
                if not obs and not use_ht and tmode != taus[0][0]:
                    continue      # allele-only: tau irrelevant
                ll, marg, bj = evaluate(obs, alle, tau, rho, use_ht, Ns)
                if tmode.startswith("profiled"):   # profile over tau for each N
                    lls = np.array([evaluate(obs, alle, t_, rho, use_ht, Ns)[0] for t_ in tgrid])
                    ll = lls.max(axis=0)
                sup, post, w = sets_from(ll, Ns)
                wm = np.exp(marg - np.nanmax(marg))
                wm = wm / wm.sum()
                mx = np.nanmax(ll)
                for i, N in enumerate(Ns):
                    lik_rows.append(dict(target=d["target"], variant=vname, tau_mode=tmode, tau=tau, rho=rho if use_al else np.nan,
                                         N=int(N), best_j=";".join(f"{g}: {j}" for g, j in bj[i].items()) if use_al else "",
                                         loglik=ll[i], delta_to_max=mx - ll[i], relative_likelihood=np.exp(ll[i] - mx),
                                         posterior_weight_flatN=w[i], posterior_weight_flatN_j_marginal=wm[i],
                                         within_1p92=bool(ll[i] >= mx - 1.92)))
                # continuous N
                if tmode.startswith("profiled"):
                    llc = np.array([evaluate(obs, alle, t_, rho, use_ht, NGRID)[0] for t_ in tgrid[::5]]).max(axis=0)
                else:
                    llc, _, _ = evaluate(obs, alle, tau, rho, use_ht, NGRID)
                cm = np.nanmax(llc)
                inside = NGRID[llc >= cm - 1.92]
                cont_ok = bool(obs) or use_ht   # allele fractions alone do not identify a continuous N
                nb = int(Ns[np.nanargmax(ll)])
                comp = ""
                if use_al:
                    comp = "; ".join(f"{g}: {j} of {nb}" for g, j in bj[nb - 1].items())
                set_rows.append(dict(target=d["target"], target_label=d["label"], variant=vname, tau_mode=tmode, tau=tau,
                                     tau_scale=tt["scale"], rho=(rho if use_al else np.nan),
                                     libraries_used=",".join(used), n_libraries=len(used),
                                     N_max_likelihood=nb, supported_set_within_1p92=fmt_set(sup),
                                     posterior_95_set_flatN=fmt_set(post),
                                     posterior_weight_of_best=float(w.max()),
                                     continuous_N_ml=float(NGRID[np.nanargmax(llc)]) if cont_ok else np.nan,
                                     continuous_N_lo95=float(inside.min()) if cont_ok else np.nan,
                                     continuous_N_hi95=float(inside.max()) if cont_ok else np.nan,
                                     best_composition_minor_copies=comp,
                                     loglik_N4_minus_N5=float(ll[3] - ll[4]),
                                     expected=d["expected"]))
        log("fit", d["target"])
    S = pd.DataFrame(set_rows)
    S["statement"] = [statement(r) for r in S.itertuples()]
    S["primary"] = S.tau_mode.str.startswith("empirical excess") & S.variant.isin(PRIMARY_VARIANTS)
    _no_integer(S, ["N_max_likelihood", "best_composition_minor_copies"])
    lc.write_tsv(pd.DataFrame(lik_rows), OUT_LIK)
    lc.write_tsv(S, OUT_SET)
    genotype_comparison(I, D, rho)
    supersede_rows()
    log("fit written")


# ruling 10 (final integration, 2026-12-13): no single integer TSOL18 / TSOL16 copy number in a written table - the
# maximum-likelihood integer N, the best composition (j of N) and the profiled j are left empty for these targets; the
# supported set and the continuous estimate [95 % profile interval] are the reported quantities
NO_INTEGER_TARGETS = ("TSOL18", "TSOL16")


def _no_integer(df, cols):
    m = df.target.astype(str).str.startswith(NO_INTEGER_TARGETS)
    for c in cols:
        if c in df.columns:
            df[c] = df[c].astype(object).where(~m, "")


GCADJ_TARGETS = ("TSOL18_unit_body", "TSOL18_CDS_span")   # targets with a GA IIx GC-adjusted input (43 regression)
PRIMARY_VARIANTS = ["depth + allele fraction | five libraries", "depth | five libraries"]


def statement(r):
    what = {"TSOL18_unit_body": "complete TSOL18 units per haploid genome", "TSOL18_CDS_span": "complete TSOL18 units per haploid genome",
            "TSOL16_contig": "TSOL16 copies per haploid genome", "TSOL16_CDS_span": "TSOL16 copies per haploid genome",
            "Tso31_L012_control": "copies (single-copy control)", "TSOL18_flank_control": "copies of the TSOL18 flank"}.get(
        r.target, "copy-equivalents per haploid genome")
    s = (f"{r.variant} (tau {r.tau:.2f}{', rho %.3f' % r.rho if np.isfinite(r.rho) else ''}): supported set "
         f"{r.supported_set_within_1p92} {what} (within 1.92 log-likelihood units); 95 % posterior set {r.posterior_95_set_flatN}; "
         + (f"continuous estimate {r.continuous_N_ml:.1f} ({r.continuous_N_lo95:.1f}-{r.continuous_N_hi95:.1f})"
            if np.isfinite(r.continuous_N_ml) else "no continuous estimate (allele fractions alone fit any multiple of the "
                                                    "best ratio j:N)"))
    if r.best_composition_minor_copies and not str(r.target).startswith(NO_INTEGER_TARGETS):
        s += f"; best-supported composition (minor-variant copies): {r.best_composition_minor_copies} (best supported, not shown)"
    if "assumes" in r.variant:
        s += "; HT junctions count N only under the compatible arrangement"
    return s + "."


def genotype_comparison(I, D, rho):
    rows = []
    Ns = np.arange(1, NMAX + 1)
    for d in D:
        L = sum(e - a for a, e in d["blocks"])
        tt = tau_for(L)
        variants = [("depth", False, False), ("depth, GA IIx GC-adjusted", False, True)]
        if d["allele"]:
            variants += [("depth + allele fraction", True, False), ("depth + allele fraction, GA IIx GC-adjusted", True, True)]
        if d["target"] not in GCADJ_TARGETS:
            variants = [v for v in variants if not v[2]]
        for vname, use_al, gcadj in variants:
            for tmode, tau in (("empirical excess (primary)", tt["excess"]), ("empirical total", tt["total"]),
                               ("0 (no library term)", 0.0)):
                per = {}
                for g in dict.fromkeys(GROUP.values()):
                    libs = [r for r in FIVE if GROUP[r] == g]
                    obs = build_obs(I, d["target"], "depth (GC-corrected, all alignments)", libs, gcadj)
                    alle = {k: v for k, v in allele_groups(I, d["target"], libs).items()} if use_al else {}
                    ll, _, bj = evaluate(obs, alle, tau, rho, False, Ns)
                    per[g] = (ll, bj)
                common = sum(v[0] for v in per.values())
                lc_ = float(np.nanmax(common))
                lf = float(sum(np.nanmax(v[0]) for v in per.values()))
                csup, cpost, _ = sets_from(common, Ns)
                for g, (ll, bj) in per.items():
                    sup, post, w = sets_from(ll, Ns)
                    nb = int(Ns[np.nanargmax(ll)])
                    rows.append(dict(target=d["target"], variant=vname, tau_mode=tmode, tau=tau, genotype_group=g,
                                     libraries=",".join(r for r in FIVE if GROUP[r] == g),
                                     N_max_likelihood=nb, supported_set_within_1p92=fmt_set(sup),
                                     posterior_95_set_flatN=fmt_set(post),
                                     best_j=(bj[nb - 1].get(g, "") if use_al else ""),
                                     common_N_supported_set=fmt_set(csup), common_N_max=int(Ns[np.nanargmax(common)]),
                                     loglik_common_N=lc_, loglik_N_free_per_genotype=lf,
                                     loglik_difference_free_minus_common=lf - lc_,
                                     extra_parameters=len(per) - 1,
                                     note=("difference of maximised log-likelihoods (N free per genotype group minus one N for all); "
                                           "descriptive, no test; the GS20 pool is a mixture of >= 2 genotypes")))
    G = pd.DataFrame(rows)
    _no_integer(G, ["N_max_likelihood", "best_j", "common_N_max"])
    lc.write_tsv(G, OUT_GEN)


def supersede_rows():
    new = [dict(old_file="results/read_based/af_depth_compatibility.tsv",
                old_rows_or_columns=("columns compatible_N, compatible_N_j, depth_only_compatible_N, best_N, best_j; rows "
                                     "'N compatible in each of the five interpretable libraries' and 'joint Peru genotype 1'"),
                superseded_by="results/read_based/r2_copy_number_joint_likelihood.tsv; r2_copy_number_supported_sets.tsv; "
                              "r2_copy_number_inputs.tsv",
                note=("the intersection of per-library 95 % sets (within-library sd only, whole 1-5363 unit inflated by the two "
                      "partial unit ends) is replaced by one joint likelihood across libraries with a library term (tau), "
                      "beta-binomial allele counts and the unit BODY 1-4609 / CDS span as targets (S1-02, S3-13); the read "
                      "counts in that file remain valid as counts. Final integration (2026-12-13): these columns and rows are "
                      "no longer written by 16_cross_library.py (ruling 10); the round-1 table with them: "
                      "results/read_based/superseded_round1/af_depth_compatibility.round1_integer_columns.tsv")),
           dict(old_file="results/integrated/key_numbers.tsv",
                old_rows_or_columns="key readcn_tsol18_unit_compatible_N_all_libraries",
                superseded_by="results/read_based/r2_copy_number_supported_sets.tsv (TSOL18_unit_body rows; supported set)",
                note=("'N = 5 / only integer compatible with every library' is not a supported statement; report the supported "
                      "set of the joint likelihood (orchestrator ruling 4). The key itself is not edited here (file outside "
                      "this sub-team's write scope)"))]
    # text-level replace-or-append keyed by (old_file, old_rows_or_columns): byte-stable on re-run (final integration,
    # 2026-12-13; the earlier pandas rewrite re-quoted every field containing '"')
    lc.register_superseded(new, SUPERSEDED_LIST)


if __name__ == "__main__":
    st = sys.argv[1] if len(sys.argv) > 1 else "all"
    if st in ("inputs", "all"):
        stage_inputs()
    if st in ("tau", "all"):
        stage_tau()
    if st in ("rho", "all"):
        stage_rho()
    if st in ("fit", "all"):
        stage_fit()
