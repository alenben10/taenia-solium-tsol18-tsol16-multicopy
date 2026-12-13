#!/usr/bin/env python
"""12_copy_number.py - per-target depth, normalisation, GC correction, empirical nulls, copy-number
calls and family dosage (agent B).

Inputs : results/read_based/targets.tsv (10_targets.py); data/reads/depth/<RUN>/q{0,1,20}.depth.npy
         (11_depth.sh); reference; reads_provenance.tsv / mapping_stats.tsv from agent A if present.
Outputs: results/read_based/
           sample_baselines.tsv            baseline per sample and mode (+ bootstrap CI, alternatives)
           gc_bias_curves.tsv              fitted GC curves per sample x mode x scale (plot-ready)
           gc_bias_binned_observed.tsv     observed single-copy ratios by GC bin (plot-ready)
           locus_depth_copy_number.tsv     long table, one row per target x sample
           family_dosage.tsv               per sample x group
           fig_depth_tracks_data.tsv       50-bp binned normalised depth along named/array contigs
         data/reads/depth/<RUN>/target_depth_all.tsv.gz   all targets incl. genes/windows (for 13/14)
         data/reads/depth/<RUN>/family_contigs_perbase.tsv.gz  per-base depth (q0,q1,q20) on family contigs
Usage  : nice -n 10 python workflow/12_reads/12_copy_number.py [RUN ...]   (default: every RUN with depth)
"""
from __future__ import annotations

import gzip
import importlib.util
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd
from statsmodels.nonparametric.smoothers_lowess import lowess

_spec = importlib.util.spec_from_file_location("dc", Path(__file__).with_name("19_depth_common.py"))
dc = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(dc)

RES, DEPTH = dc.RES, dc.DEPTH
RNG = np.random.default_rng(20261211)
# RNG2 (agent B2): random numbers for everything added after agent B's run (new dosage groups), so that the
# numbers of the original four runs are reproduced bit-identically when the 454 runs are appended.
RNG2 = np.random.default_rng(20261212)
RUN_ORDER = ["SRR14668031", "SRR524725", "SRR646564", "SRR650708", "SRR522869", "SRR522868", "SRR644531"]
N_NULL = 300          # matched null units per target
N_BOOT = 500          # bootstrap replicates
GC_TOL = (0.03, 0.06, 0.10, 1.0)
SHORT = 300
LOW_MAP = 0.8
CDS_TYPES = {"CDS_exon", "CDS_union"}
FAM_CLASSES = {"OAF_modelled", "OAF_orf_fragment", "oncA_like"}
DETAIL_CLASSES = FAM_CLASSES | {"array_window", "antigen_contig", "family_contig", "busco10_single",
                                "busco12_single", "busco10_duplicated", "busco12_duplicated", "mito",
                                "mito_like_wbps", "rDNA", "rRNA_like_other"}


LIB = dc.LIBRARIES


def log(*a):
    print(time.strftime("%H:%M:%S"), *a, file=sys.stderr, flush=True)


def samples_available():
    runs = []
    for d in sorted(DEPTH.glob("*/")):
        if all((d / f"q{q}.npy.done").exists() for q in (0, 1, 20)):
            runs.append(d.name)
    return sorted(runs, key=lambda r: (RUN_ORDER.index(r) if r in RUN_ORDER else 99, r))


def read_meta(run):
    """read length / platform / isolate label from agent A's files where available."""
    meta = dict(sample_id=run, isolate="", read_length_mean=np.nan, read_length_max=np.nan, insert_size_mean=np.nan,
                platform="")
    st = dc.BAMDIR / "stats" / f"{run}.stats.txt"
    if st.exists():
        for line in open(st):
            if not line.startswith("SN\t"):
                continue
            f = line.rstrip("\n").split("\t")
            if f[1] == "average length:":
                meta["read_length_mean"] = float(f[2])
            elif f[1] == "maximum length:":
                meta["read_length_max"] = float(f[2])
            elif f[1] == "insert size average:":
                meta["insert_size_mean"] = float(f[2])
    for fn in ("reads_provenance.tsv", "mapping_stats.tsv"):
        p = RES / fn
        if p.exists():
            try:
                t = pd.read_csv(p, sep="\t", dtype=str)
            except Exception:
                continue
            key = next((c for c in t.columns if c.lower() in ("run", "run_accession", "sample_id", "accession")), None)
            if key is None:
                continue
            r = t[t[key] == run]
            if len(r):
                r = r.iloc[0]
                if "geography_as_labelled" in t.columns and not meta["isolate"]:
                    import re
                    geo = re.sub(r";?\s*lat_lon=[^;]*", "", str(r["geography_as_labelled"])).replace("geo_loc_name=", "").replace("origin=", "")
                    m = re.search(r"SRA experiment title: '([^']*)'", str(r.get("isolate_as_labelled", "")))
                    meta["isolate"] = f"{geo.strip()} | SRA title: {m.group(1) if m else 'NA'}"
                for c in t.columns:
                    lc = c.lower()
                    if not meta["isolate"] and lc in ("isolate", "isolate_label", "label", "sample_label", "isolate_label_paper"):
                        meta["isolate"] = r[c]
                    if not meta["platform"] and lc in ("platform", "instrument", "instrument_model"):
                        meta["platform"] = r[c]
    return meta


def map_col_for(meta):
    rl = meta.get("read_length_mean", np.nan)
    return "map74" if (np.isfinite(rl) and rl < 87) else "map100"


# --------------------------------------------------------------------------------------------------
class Sampler:
    """Random single-copy units matched for length (exact) and GC (tolerance), drawn from
    (a) 'cds' space: contiguous stretches of the CDS (exons concatenated) of complete single-copy
        BUSCO (odb10) genes - used for CDS-type targets;
    (b) 'genomic' space: genomic intervals that contain a random point of a single-copy BUSCO gene
        span - used for spans, flanks, arrays, contigs and controls.
    Values returned are per-unit sums of depth (q0, q20) and of GC/ACGT counts."""

    def __init__(self, T, fai, isgc_cs, acgt_cs):
        self.fai = fai
        b = T[(T["class"] == "busco10_single") & (T.feature_type == "CDS_union")]
        self.genes = b.parent.values
        off = dict(zip(fai.contig, fai.offset))
        idx, gid = [], []
        self.cds_start = []
        pos = 0
        for gi, (c, bl) in enumerate(zip(b.contig, b.blocks)):
            self.cds_start.append(pos)
            for a, e in dc.str_to_blocks(bl):
                idx.append(np.arange(off[c] + a, off[c] + e, dtype=np.int64))
            n = sum(e - a for a, e in dc.str_to_blocks(bl))
            gid.append(np.full(n, gi))
            pos += n
        self.cds_gidx = np.concatenate(idx)            # global position of each CDS-space base
        self.cds_gene = np.concatenate(gid)
        self.cds_start = np.array(self.cds_start + [pos])
        self.cds_len = np.diff(self.cds_start)
        s = T[(T["class"] == "busco10_single") & (T.feature_type == "gene_span")]
        self.span_c = s.contig.map(off).values.astype(np.int64)
        self.span_s = s.start0.values.astype(np.int64)
        self.span_e = s.end.values.astype(np.int64)
        self.span_clen = s.contig_len.values.astype(np.int64)
        self.span_gene = s.parent.values
        # GC prefix in CDS space
        g = (isgc_cs[self.cds_gidx + 1] - isgc_cs[self.cds_gidx])
        a = (acgt_cs[self.cds_gidx + 1] - acgt_cs[self.cds_gidx])
        self.cds_gc_cs = dc.prefix(g)
        self.cds_acgt_cs = dc.prefix(a)
        self.isgc_cs, self.acgt_cs = isgc_cs, acgt_cs
        self._cache = {}

    def draw(self, space, L, gc, exclude=None, n=N_NULL):
        """returns dict with arrays of index pairs (for later depth sums) for n GC-matched units."""
        key = (space, int(L), round(float(gc), 2) if np.isfinite(gc) else -1, exclude)
        if key in self._cache:
            return self._cache[key]
        L = int(L)
        cand_n = 6 * n
        if space == "cds":
            ok = np.flatnonzero(self.cds_len >= L)
            if exclude is not None:
                ok = ok[self.genes[ok] != exclude]
            if len(ok) == 0 or L <= 0:
                self._cache[key] = None
                return None
            w = (self.cds_len[ok] - L + 1).astype(float)
            gi = RNG.choice(ok, size=cand_n, p=w / w.sum())
            u = self.cds_start[gi] + (RNG.random(cand_n) * (self.cds_len[gi] - L + 1)).astype(np.int64)
            s, e = u, u + L
            ugc = (self.cds_gc_cs[e] - self.cds_gc_cs[s]) / np.maximum(1, self.cds_acgt_cs[e] - self.cds_acgt_cs[s])
        else:
            ok = np.flatnonzero(self.span_clen >= L)
            if exclude is not None:
                ok = ok[self.span_gene[ok] != exclude]
            if len(ok) == 0 or L <= 0:
                self._cache[key] = None
                return None
            gi = RNG.choice(ok, size=cand_n)
            pt = self.span_s[gi] + (RNG.random(cand_n) * (self.span_e[gi] - self.span_s[gi])).astype(np.int64)
            st = pt - (RNG.random(cand_n) * L).astype(np.int64)
            st = np.clip(st, 0, self.span_clen[gi] - L)
            s = self.span_c[gi] + st
            e = s + L
            ugc = (self.isgc_cs[e] - self.isgc_cs[s]) / np.maximum(1, self.acgt_cs[e] - self.acgt_cs[s])
        sel = None
        for tol in GC_TOL:
            m = np.flatnonzero(np.abs(ugc - gc) <= tol) if np.isfinite(gc) else np.arange(cand_n)
            if len(m) >= n or tol == GC_TOL[-1]:
                sel = m[:n]
                used_tol = tol
                break
        res = dict(space=space, s=s[sel], e=e[sel], gc=ugc[sel], tol=used_tol, n=len(sel))
        self._cache[key] = res
        return res

    def sums(self, res, cs_cds, cs_gen):
        if res["space"] == "cds":
            return cs_cds[res["e"]] - cs_cds[res["s"]]
        return cs_gen[res["e"]] - cs_gen[res["s"]]


def fit_gc(x, y, grid):
    ok = np.isfinite(x) & np.isfinite(y)
    x, y = x[ok], y[ok]
    lo, hi = np.percentile(x, [1, 99])
    fit = lowess(y, x, frac=0.3, it=3, return_sorted=True)
    fx, fy = fit[:, 0], fit[:, 1]
    _, ui = np.unique(fx, return_index=True)
    fx, fy = fx[ui], fy[ui]
    g = np.clip(grid, lo, hi)
    return np.interp(g, fx, fy), (lo, hi), int(ok.sum())


def mode_of(values, lo, hi, nb=400):
    v = values[np.isfinite(values) & (values > lo) & (values < hi)]
    h, edges = np.histogram(v, bins=nb, range=(lo, hi))
    k = np.exp(-0.5 * (np.arange(-15, 16) / 5.0) ** 2)
    hs = np.convolve(h, k / k.sum(), mode="same")
    i = int(np.argmax(hs))
    return 0.5 * (edges[i] + edges[i + 1])


# --------------------------------------------------------------------------------------------------
def main():
    runs = sys.argv[1:] or samples_available()
    if not runs:
        log("no samples with depth arrays")
        return
    log("samples:", runs)
    T = pd.read_csv(RES / "targets.tsv", sep="\t", low_memory=False)
    T["start0"] = T.start0.astype("Int64")
    T["end"] = T.end.astype("Int64")
    fai = pd.read_csv(dc.TGT / "genome_offsets.tsv", sep="\t")
    nT = len(T)
    hasb = T.n_blocks.fillna(0).values > 0
    blk = dc.explode_blocks(T.assign(blocks=T.blocks.fillna("")), fai)
    log(f"{nT:,} targets, {len(blk):,} blocks")
    codes, _ = dc.load_concat(dc.REF)
    isgc_cs = dc.prefix(((codes == 2) | (codes == 3)).astype(np.int8))
    acgt_cs = dc.prefix((codes > 0).astype(np.int8))
    del codes
    sampler = Sampler(T, fai, isgc_cs, acgt_cs)
    L = T.length.values.astype(float)
    detail = T["class"].isin(DETAIL_CLASSES).values
    is_cds = T.feature_type.isin(CDS_TYPES).values
    gc_t = T.gc.values

    grid = np.round(np.arange(0.20, 0.701, 0.005), 3)
    base_rows, curve_rows, binned_rows, long_rows, dosage_rows, track_rows = [], [], [], [], [], []
    for run in runs:
        t0 = time.time()
        meta = read_meta(run)
        mcol = map_col_for(meta)
        log(f"== {run} ({meta}) mappability column {mcol}")
        D = {q: np.load(DEPTH / run / f"q{q}.depth.npy", mmap_mode="r") for q in (0, 1, 20)}
        has_dup = (DEPTH / run / "q0dup.npy.done").exists()
        if has_dup:  # duplicates kept (11_depth.sh pass q0dup; agent B2)
            D["dup"] = np.load(DEPTH / run / "q0dup.depth.npy", mmap_mode="r")
        QS = list(D)
        CS = {q: dc.prefix(np.asarray(D[q], dtype=np.int64)) for q in QS}
        S = {q: dc.block_sums(CS[q], blk, nT) for q in QS}
        mean = {q: np.where(L > 0, S[q] / np.maximum(L, 1), np.nan) for q in QS}

        # ---------------- baseline ----------------
        bsel = ((T["class"] == "busco10_single") & (T.feature_type == "CDS_union")).values
        B = {q: float(np.median(mean[q][bsel])) for q in (0, 20)}
        bvals = {q: mean[q][bsel] for q in (0, 20)}
        boot = {q: np.array([np.median(RNG.choice(bvals[q], size=len(bvals[q]))) for _ in range(N_BOOT)]) for q in (0, 20)}
        if has_dup:
            B["dup"] = float(np.median(mean["dup"][bsel]))
        b12 = ((T["class"] == "busco12_single") & (T.feature_type == "CDS_union")).values
        bex = ((T["class"] == "busco10_single") & (T.feature_type == "CDS_exon")).values
        win = ((T["class"] == "window_1kb") & (T.length == 1000) & (T.frac_N == 0)).values
        winhm = win & (T[mcol].values >= 0.9)
        wmode = mode_of(mean[0][winhm], 0.05 * B[0], 3 * B[0])
        wmode_u = mode_of(mean[20][winhm], 0.05 * B[20], 3 * B[20])
        brow = dict(sample_id=run, isolate=meta["isolate"], **LIB.get(run, {}), read_length_mean=meta["read_length_mean"],
                    insert_size_mean=meta["insert_size_mean"], mappability_column=mcol,
                    n_busco10_single=int(bsel.sum()),
                    baseline_all=B[0], baseline_all_boot_lo=np.percentile(boot[0], 2.5), baseline_all_boot_hi=np.percentile(boot[0], 97.5),
                    baseline_unique=B[20], baseline_unique_boot_lo=np.percentile(boot[20], 2.5), baseline_unique_boot_hi=np.percentile(boot[20], 97.5),
                    baseline_all_busco10_mean=float(np.mean(bvals[0])),
                    baseline_all_busco10_exon_median=float(np.median(mean[0][bex])),
                    baseline_all_busco12_median=float(np.median(mean[0][b12])) if b12.any() else np.nan,
                    window_mode_all=wmode, window_mode_unique=wmode_u,
                    window_mode_over_baseline_all=wmode / B[0], window_mode_over_baseline_unique=wmode_u / B[20],
                    window_median_all=float(np.median(mean[0][winhm])),
                    genome_mean_depth_all=float(S[0][win].sum() / L[win].sum()),
                    baseline_all_withdup=B.get("dup", np.nan),
                    busco_dup_fraction=1 - B[0] / B["dup"] if has_dup else np.nan)
        log(f"baseline all {B[0]:.2f} unique {B[20]:.2f}; window mode {wmode:.2f} ({wmode/B[0]:.3f}x)")

        # ---------------- GC models ----------------
        F = {}
        for q, mode in ((0, "all"), (20, "unique")) + ((("dup", "all_withdup"),) if has_dup else ()):
            r = mean[q] / B[q]
            ex_units = bex & (L >= 50) & (T[mcol].values >= 0.9)
            # 1-kb windows overlapping single-copy BUSCO odb10 gene spans
            bs = T[(T["class"] == "busco10_single") & (T.feature_type == "gene_span")]
            wsc = np.zeros(nT, bool)
            wi = np.flatnonzero(win)
            wdf = T.iloc[wi][["contig", "start0", "end"]]
            spans = {}
            for c, a, e in zip(bs.contig, bs.start0, bs.end):
                spans.setdefault(c, []).append((int(a), int(e)))
            for j, (c, a, e) in zip(wi, zip(wdf.contig, wdf.start0, wdf.end)):
                for x, y in spans.get(c, ()):
                    if x < e and a < y:
                        wsc[j] = True
                        break
            wsc &= (T[mcol].values >= 0.9)
            fe, rng_e, ne = fit_gc(gc_t[ex_units], r[ex_units], grid)
            fw, rng_w, nw = fit_gc(gc_t[wsc], r[wsc], grid)
            fg, rng_g, ng = fit_gc(gc_t[winhm], r[winhm], grid)  # genome-wide windows (sensitivity only)
            # rescale so that single-copy units centre exactly on 1 after correction
            ke = np.median(r[bsel] / np.interp(gc_t[bsel], grid, fe))
            kw = np.median(r[wsc] / np.interp(gc_t[wsc], grid, fw))
            fe, fw = fe * ke, fw * kw
            F[(mode, "exon")] = fe
            F[(mode, "window")] = fw
            F[(mode, "genome_windows")] = fg / np.median(r[winhm] / np.interp(gc_t[winhm], grid, fg))
            for sc, f, n_, rg in (("exon", fe, ne, rng_e), ("window", fw, nw, rng_w),
                                  ("genome_windows", F[(mode, "genome_windows")], ng, rng_g)):
                for gx, fy in zip(grid, f):
                    curve_rows.append(dict(sample_id=run, mode=mode, scale=sc, gc=gx, fitted_ratio=fy, n_units=n_,
                                           gc_fit_range_lo=rg[0], gc_fit_range_hi=rg[1]))
            for sc, sel in (("exon", ex_units), ("window", wsc), ("genome_windows", winhm)):
                bins = np.floor(gc_t[sel] / 0.01) * 0.01
                df = pd.DataFrame(dict(b=bins, r=r[sel]))
                for b_, g in df.groupby("b"):
                    binned_rows.append(dict(sample_id=run, mode=mode, scale=sc, gc_bin_lo=round(b_, 2), n=len(g),
                                            median_ratio=g.r.median(), q25=g.r.quantile(.25), q75=g.r.quantile(.75)))
            brow[f"gc_curve_{mode}_exon_min_max"] = f"{fe[(grid>=rng_e[0])&(grid<=rng_e[1])].min():.3f}-{fe[(grid>=rng_e[0])&(grid<=rng_e[1])].max():.3f}"
            brow[f"gc_curve_{mode}_window_min_max"] = f"{fw[(grid>=rng_w[0])&(grid<=rng_w[1])].min():.3f}-{fw[(grid>=rng_w[0])&(grid<=rng_w[1])].max():.3f}"
        base_rows.append(brow)

        def gcfac(mode, gc, cds_mask):
            fe = np.interp(gc, grid, F[(mode, "exon")])
            fw = np.interp(gc, grid, F[(mode, "window")])
            return np.where(cds_mask, fe, fw)

        fac0 = gcfac("all", gc_t, is_cds)
        fac20 = gcfac("unique", gc_t, is_cds)
        norm_all = mean[0] / B[0]
        norm_all_gc = norm_all / fac0
        norm_u = mean[20] / B[20]
        norm_u_gc = norm_u / fac20
        if has_dup:
            norm_dup = mean["dup"] / B["dup"]
            norm_dup_gc = norm_dup / gcfac("all_withdup", gc_t, is_cds)
            dup_frac = np.where(S["dup"] > 0, 1 - S[0] / np.maximum(S["dup"], 1), np.nan)
        else:
            norm_dup = norm_dup_gc = dup_frac = np.full(nT, np.nan)
        frac_mq0 = np.where(S[0] > 0, 1 - S[1] / np.maximum(S[0], 1), np.nan)
        brow["window_mode_ratio_gc_corrected"] = mode_of(norm_all_gc[winhm], 0.05, 3.0)
        brow["window_median_ratio_gc_corrected"] = float(np.nanmedian(norm_all_gc[winhm]))
        brow["window_mode_ratio_genome_gc_fit"] = mode_of((norm_all / np.interp(gc_t, grid, F[("all", "genome_windows")]))[winhm], 0.05, 3.0)
        # breadth
        b1 = dc.block_sums(dc.prefix((np.asarray(D[0]) >= 1).astype(np.int8)), blk, nT)
        thr = max(1, int(np.ceil(0.2 * B[0])))
        b02 = dc.block_sums(dc.prefix((np.asarray(D[0]) >= thr).astype(np.int8)), blk, nT)
        breadth1 = np.where(L > 0, b1 / np.maximum(L, 1), np.nan)
        breadth02 = np.where(L > 0, b02 / np.maximum(L, 1), np.nan)

        # full per-target table (all targets) for 13/14
        allt = pd.DataFrame(dict(target_id=T.target_id, depth_all=mean[0], depth_q1=mean[1], depth_unique=mean[20],
                                 frac_mapq0=frac_mq0, norm_all=norm_all, norm_all_gc=norm_all_gc,
                                 norm_unique=norm_u, norm_unique_gc=norm_u_gc, breadth_1x=breadth1,
                                 breadth_02baseline=breadth02))
        allt["gc_factor_window_genomefit"] = np.interp(gc_t, grid, F[("all", "genome_windows")])
        allt["norm_all_withdup_gc"] = norm_dup_gc
        allt["dup_fraction"] = dup_frac
        allt.to_csv(DEPTH / run / "target_depth_all.tsv.gz", sep="\t", index=False, float_format="%.5g")

        # ---------------- detailed targets: medians, nulls, CIs ----------------
        di = np.flatnonzero(detail & hasb)
        q0 = np.asarray(D[0])
        q20 = np.asarray(D[20])
        # CDS-space prefix sums (for null units)
        cds_cs0 = dc.prefix(q0[sampler.cds_gidx].astype(np.int64))
        cds_cs20 = dc.prefix(q20[sampler.cds_gidx].astype(np.int64))
        # GC factor of null units uses the same model as the target
        bg = blk.groupby("tidx")
        boot_b0 = boot[0]
        rows = []
        for i in di:
            t = T.iloc[i]
            bl = blk.iloc[bg.indices[i]]
            pos = np.concatenate([np.arange(a, b) for a, b in zip(bl["gs"].values, bl["ge"].values)])
            d0 = q0[pos].astype(float)
            d20 = q20[pos].astype(float)
            med0, med20 = float(np.median(d0)), float(np.median(d20))
            # block bootstrap within the target (100-bp blocks) x baseline bootstrap
            nb = max(1, len(d0) // 100)
            bm = np.array([c.mean() for c in np.array_split(d0, nb)])
            bw = np.array([len(c) for c in np.array_split(d0, nb)])
            ii = RNG.integers(0, nb, size=(N_BOOT, nb))
            bmean = (bm[ii] * bw[ii]).sum(1) / bw[ii].sum(1)
            bratio = bmean / boot_b0 / fac0[i]
            space = "cds" if is_cds[i] else "genomic"
            excl = t.parent if t["class"] == "busco10_single" else None
            nd = sampler.draw(space, L[i], gc_t[i], exclude=excl)
            if nd is not None and nd["n"] >= 20:
                s0 = sampler.sums(nd, cds_cs0, CS[0])
                s20 = sampler.sums(nd, cds_cs20, CS[20])
                nf0 = gcfac("all", nd["gc"], np.full(nd["n"], is_cds[i]))
                nf20 = gcfac("unique", nd["gc"], np.full(nd["n"], is_cds[i]))
                null0 = s0 / L[i] / B[0] / nf0
                null20 = s20 / L[i] / B[20] / nf20
            else:
                null0 = null20 = np.array([])
            rec = dict(tidx=i, depth_median_all=med0, depth_median_unique=med20,
                       norm_median_all_gc=med0 / B[0] / fac0[i],
                       boot_ci_low=np.percentile(bratio, 2.5), boot_ci_high=np.percentile(bratio, 97.5),
                       null_space=space, null_n=len(null0), null_gc_tol=nd["tol"] if nd is not None else np.nan)
            for tag, x, nul in (("all", norm_all_gc[i], null0), ("unique", norm_u_gc[i], null20)):
                if len(nul) >= 20 and np.isfinite(x):
                    lo, med, hi = np.percentile(nul, [2.5, 50, 97.5])
                    # round 2 (S3-14): no z-score and no empirical p; the position of the observed ratio in its
                    # matched single-copy null is reported as a quantile (mid-rank: share of null units below the
                    # ratio + half the share equal to it; 0 = below every null unit, 1 = above every null unit)
                    q_pos = ((nul < x).sum() + 0.5 * (nul == x).sum()) / len(nul)
                    rec.update({f"null_{tag}_lo": lo, f"null_{tag}_median": med, f"null_{tag}_hi": hi,
                                f"null_{tag}_cv": np.std(nul) / np.mean(nul) if np.mean(nul) > 0 else np.nan,
                                f"null_quantile_{tag}": q_pos,
                                f"ci_{tag}_low": x / hi if hi > 0 else np.nan,
                                f"ci_{tag}_high": x / lo if lo > 0 else np.inf})
            rows.append(rec)
        R = pd.DataFrame(rows).set_index("tidx")

        # ---------------- long table ----------------
        sub = T.iloc[di].copy()
        sub.insert(0, "sample_id", run)
        sub.insert(1, "isolate", meta["isolate"])
        for j, k in enumerate(("platform", "library_type", "genotype_group")):
            sub.insert(2 + j, k, LIB.get(run, {}).get(k, ""))
        sub["baseline_all"] = B[0]
        sub["baseline_unique"] = B[20]
        sub["mappability_for_sample"] = sub[mcol]
        for c, v in (("depth_all", mean[0]), ("depth_unique", mean[20]), ("frac_mapq0", frac_mq0),
                     ("norm_all", norm_all), ("gc_factor_all", fac0), ("norm_all_gc", norm_all_gc),
                     ("norm_unique", norm_u), ("norm_unique_gc", norm_u_gc), ("breadth_1x", breadth1),
                     ("breadth_02baseline", breadth02), ("norm_all_withdup", norm_dup),
                     ("norm_all_withdup_gc", norm_dup_gc), ("dup_fraction", dup_frac)):
            sub[c] = v[di]
        sub = sub.join(R, how="left")
        sub["gc_scale"] = np.where(is_cds[di], "exon", "window")
        simf = RES / "sim_mappability_family.tsv"
        if simf.exists():
            sim = pd.read_csv(simf, sep="\t").set_index("target_id")
            for c in sim.columns:
                if c.endswith(("_correct_q20", "_mapq0")):
                    sub[c] = sub.target_id.map(sim[c])
        # flank values joined to every row of the same locus
        fl = sub[sub.feature_type.isin(["flank_left", "flank_right"])]
        for side in ("flank_left", "flank_right"):
            m = fl[fl.feature_type == side]
            m = m.set_index(m.parent.astype(str).str.replace("oncA:", "", regex=False))  # oncA-like flanks carry "oncA:<gene>"
            sub[f"{side}_norm_all_gc"] = sub.parent.map(m.norm_all_gc)
            sub[f"{side}_norm_unique_gc"] = sub.parent.map(m.norm_unique_gc)
            sub[f"{side}_length"] = sub.parent.map(m.length)
        # calls
        def calls(x, lo, hi):
            out = []
            for v, a, b in zip(x, lo, hi):
                if not np.isfinite(v):
                    out.append("NA")
                elif np.isfinite(a) and a <= v <= b:
                    out.append("1")
                else:
                    out.append(str(int(max(0, np.round(v)))))
            return out
        sub["cn_call_all"] = calls(sub.norm_all_gc.values, sub.null_all_lo.values, sub.null_all_hi.values)
        sub["cn_call_unique"] = calls(sub.norm_unique_gc.values, sub.null_unique_lo.values, sub.null_unique_hi.values)
        sub["cn_call_rule"] = ("ratio=norm_all_gc; '1' if inside the matched single-copy null 2.5-97.5% interval, "
                               "else round(ratio); ratio 1.0 = dosage of single-copy BUSCO genes (2 copies per diploid genome)")
        flags = []
        for r_ in sub.itertuples():
            f = []
            v = r_.norm_all_gc
            if np.isfinite(v):
                if v >= 2.5:
                    f.append("ge2.5")
                elif v >= 1.5:
                    f.append("ge1.5")
                if v < 0.5:
                    f.append("lt0.5_possible_deletion_divergence_or_het_loss")
                if r_.null_all_lo <= v <= r_.null_all_hi:
                    f.append("inside_null")
                elif np.isfinite(r_.null_quantile_all) and v > r_.null_all_hi:
                    f.append("above_null")
                elif np.isfinite(r_.null_quantile_all):
                    f.append("below_null")
            if r_.length < SHORT:
                f.append("short_lt300bp")
            if str(r_.contig_edge) == "True":
                f.append("contig_edge")
            if r_.mappability_for_sample < LOW_MAP:
                f.append("low_mappability")
            if np.isfinite(r_.frac_mapq0) and r_.frac_mapq0 > 0.2:
                f.append("mapq0_gt20pct")
            if isinstance(r_.mmg90, str) and r_.mmg90:
                f.append(f"multimap_group:{r_.mmg90}")
            if r_.feature_type in ("flank_left", "flank_right") and r_.length == 0:
                f.append("no_flank")
            if B[0] < 2:      # SRR14668031 (0.43x): unusable
                f.append("low_depth_sample")
            elif B[0] < 15:   # 454 runs (B2): usable as replicates, wide nulls
                f.append("depth_lt15x")
            if r_.null_n < 100:
                f.append(f"null_n={r_.null_n}")
            flags.append(";".join(f))
        sub["flags"] = flags
        long_rows.append(sub)

        # ---------------- family dosage ----------------
        Tl = T[T.feature_type == "CDS_union"]
        fam = Tl[Tl["class"].isin(FAM_CLASSES)]
        groups = {}
        oaf = fam[fam["class"] != "oncA_like"]
        for sf, g in oaf.groupby("subfamily_bestseed"):
            groups[f"subfamily_bestseed:{sf}"] = g
        for sf, g in oaf[oaf.subfamily != "divergent"].groupby("subfamily"):
            groups[f"subfamily_core:{sf}"] = g  # named-subfamily members as in family_copy_number.tsv
        groups["OAF_all_loci (modelled + ORF-only)"] = oaf
        groups["OAF_modelled (52 miniprot loci)"] = oaf[oaf["class"] == "OAF_modelled"]
        groups["OAF_core_named_subfamilies (subfamily != divergent)"] = oaf[(oaf.subfamily != "divergent")]
        groups["OAF_divergent (modelled)"] = oaf[(oaf.subfamily == "divergent") & (oaf["class"] == "OAF_modelled")]
        groups["OAF_ORF_only_fragments"] = oaf[oaf["class"] == "OAF_orf_fragment"]
        groups["OAF_complete_models"] = oaf[oaf.completeness == "complete"]
        groups["oncA_like"] = fam[fam["class"] == "oncA_like"]
        for mg, g in fam[fam.mmg90.fillna("") != ""].groupby("mmg90"):
            groups[f"multimap_group:{mg}"] = g
        for a in T[T["class"] == "array_window"].itertuples():
            mem = a.parent.split(",")
            groups[f"array:{a.target_id.split('|')[1]}"] = oaf[oaf.parent.isin(mem)]
        n_old_groups = len(groups)
        # agent B2: tiers, each also without loci whose CDS lies >= 50 % in RepeatMasker-annotated sequence
        tiers = {"tier1_named_core_10": oaf[oaf.subfamily != "divergent"],
                 "tier2_complete_models_15": oaf[oaf.completeness == "complete"],
                 "tier3_all_modelled_52": oaf[oaf["class"] == "OAF_modelled"],
                 "tier4_orf_only_fragments_19": oaf[oaf["class"] == "OAF_orf_fragment"],
                 "tier5_oncA_like_18": fam[fam["class"] == "oncA_like"],
                 "all_OAF_71 (modelled + ORF-only)": oaf}
        for k, g in tiers.items():
            groups[k] = g
            groups[k + "|excl_repeat_ge0.5"] = g[g.repeat_frac < 0.5]
        cn_tab = pd.read_csv(dc.REPO / "results/antigen_family/family_copy_number.tsv", sep="\t")
        if "subfamily" in cn_tab.columns:
            cn_tab = cn_tab[cn_tab.assembly_tag == "tsol_wbps"].set_index("subfamily")
        else:  # (B2) the family team re-wrote this table after targets.tsv was built; counts below refer to
            cn_tab = pd.DataFrame()  # the locus list frozen in targets.tsv, not to the revised table
        Lmap = dict(zip(T.target_id, range(nT)))
        for gi_, (gname, g) in enumerate(groups.items()):
            rng_g = RNG if gi_ < n_old_groups else RNG2
            if not len(g):
                continue
            idx = np.array([Lmap[t] for t in g.target_id])
            # union of blocks within the group (overlapping models counted once)
            ub = {}
            for c, bl in zip(g.contig, g.blocks):
                ub.setdefault(c, []).extend(dc.str_to_blocks(bl))
            tot_bases0 = tot_len = tot_exp = 0.0
            off = dict(zip(fai.contig, fai.offset))
            for c, bls in ub.items():
                for a, b in dc.merge_blocks(bls):
                    ga, gb = off[c] + a, off[c] + b
                    tot_bases0 += CS[0][gb] - CS[0][ga]
                    tot_len += b - a
                    gcb = (isgc_cs[gb] - isgc_cs[ga]) / max(1, acgt_cs[gb] - acgt_cs[ga])
                    tot_exp += (b - a) * float(np.interp(gcb, grid, F[("all", "exon")]))
            Dw = tot_bases0 / (B[0] * tot_len)
            Dw_gc = tot_bases0 / (B[0] * tot_exp)
            r_i = norm_all_gc[idx]
            # null: each member replaced by a GC/length-matched single-copy CDS unit; 1000 group draws
            mats, lens = [], []
            for i in idx:
                nd = sampler.draw("cds", L[i], gc_t[i])
                if nd is None:
                    continue
                s0 = sampler.sums(nd, cds_cs0, CS[0])
                f0 = np.interp(nd["gc"], grid, F[("all", "exon")])
                k = rng_g.integers(0, nd["n"], size=1000)
                mats.append((s0[k] / B[0], L[i] * f0[k]))
                lens.append(L[i])
            if mats:
                num = np.sum([m[0] for m in mats], axis=0)
                den = np.sum([m[1] for m in mats], axis=0)
                nullD = num / den
                nullS = np.sum([m[0] / (m[1]) for m in mats], axis=0)  # sum of per-member ratios
                dlo, dmed, dhi = np.percentile(nullD, [2.5, 50, 97.5])
                slo, shi = np.percentile(nullS, [2.5, 97.5])
            else:
                dlo = dmed = dhi = slo = shi = np.nan
            n_ass = len(g)
            sf = gname.split(":")[1] if gname.startswith("subfamily_core:") else None
            ass = ""
            if cn_tab.empty:
                ass = f"{n_ass} loci in targets.tsv (frozen locus list; family membership under revision)"
            elif gname.startswith("OAF_modelled"):
                ass = f"genome_core_loci_total={cn_tab.loc['ALL', 'genome_core_loci_total']}"
            elif gname.startswith("OAF_ORF_only"):
                ass = f"genome_orf_only_fragments={cn_tab.loc['ALL', 'genome_orf_only_fragments']}"
            elif sf in cn_tab.index:
                ass = f"genome_core_loci_total={cn_tab.loc[sf, 'genome_core_loci_total']}"
            elif gname == "oncA_like":
                ass = "18 proteome members (frozen membership: oncA_like_only + OAF_oncA_mixed)"
            S_r = float(np.nansum(r_i))
            dosage_rows.append(dict(sample_id=run, isolate=meta["isolate"], **{k: LIB.get(run, {}).get(k, "") for k in ("platform", "genotype_group")},
                                    group=gname, n_assembled_loci=n_ass,
                                    members=",".join(g.parent), total_cds_bp_union=int(tot_len),
                                    sum_copy_estimates=S_r,
                                    sum_ci_low=S_r * n_ass / shi if np.isfinite(shi) and shi > 0 else np.nan,
                                    sum_ci_high=S_r * n_ass / slo if np.isfinite(slo) and slo > 0 else np.nan,
                                    dosage_ratio_raw=Dw, dosage_ratio_gc=Dw_gc,
                                    dosage_null_lo=dlo, dosage_null_median=dmed, dosage_null_hi=dhi,
                                    dosage_ratio_calibrated=Dw_gc / dmed if dmed > 0 else np.nan,
                                    implied_copies_calibrated=n_ass * Dw_gc / dmed if dmed > 0 else np.nan,
                                    dosage_ci_low=Dw_gc / dhi if dhi > 0 else np.nan,
                                    dosage_ci_high=Dw_gc / dlo if dlo > 0 else np.nan,
                                    implied_copies=n_ass * Dw_gc,
                                    implied_copies_ci_low=n_ass * Dw_gc / dhi if dhi > 0 else np.nan,
                                    implied_copies_ci_high=n_ass * Dw_gc / dlo if dlo > 0 else np.nan,
                                    n_members_ratio_ge1_5=int((r_i >= 1.5).sum()),
                                    n_members_ratio_lt0_5=int((r_i < 0.5).sum()),
                                    assembly_based_count=ass,
                                    note=("depth over the union of members' CDS (all alignments incl. MAPQ0, duplicates excluded); "
                                          "CI from 1000 draws of length/GC-matched single-copy BUSCO CDS units per member")))

        # ---------------- per-base depth on family contigs; 50-bp track data ----------------
        fc = T[T["class"].isin(["antigen_contig", "family_contig"])]
        with gzip.open(DEPTH / run / "family_contigs_perbase.tsv.gz", "wt") as fh:
            fh.write("contig\tpos1\tdepth_all\tdepth_mapq1\tdepth_unique\n")
            for c in fc.contig:
                r = fai[fai.contig == c].iloc[0]
                o, Lc = int(r.offset), int(r.length)
                a0, a1, a20 = (np.asarray(D[q][o:o + Lc]) for q in (0, 1, 20))
                pd.DataFrame(dict(contig=c, pos1=np.arange(1, Lc + 1), a=a0, b=a1, c_=a20)).to_csv(
                    fh, sep="\t", header=False, index=False)
        trk_contigs = set(T[(T["class"] == "antigen_contig")].contig) | set(T[T["class"] == "array_window"].contig)
        mp = np.load(dc.TGT / f"mapp_k{mcol[3:]}.npy", mmap_mode="r")
        loci_iv = T[(T.feature_type == "gene_span") & T["class"].isin(FAM_CLASSES)]
        for c in sorted(trk_contigs):
            r = fai[fai.contig == c].iloc[0]
            o, Lc = int(r.offset), int(r.length)
            for a in range(0, Lc, 50):
                b = min(Lc, a + 50)
                ga, gb = o + a, o + b
                s0 = CS[0][gb] - CS[0][ga]
                s1 = CS[1][gb] - CS[1][ga]
                s20 = CS[20][gb] - CS[20][ga]
                gcb = (isgc_cs[gb] - isgc_cs[ga]) / max(1, acgt_cs[gb] - acgt_cs[ga])
                here = loci_iv[(loci_iv.contig == c) & (loci_iv.start0 < b) & (loci_iv.end > a)]
                track_rows.append(dict(sample_id=run, contig=c, bin_start0=a, bin_end=b, depth_all=s0 / (b - a),
                                       depth_unique=s20 / (b - a), norm_all=s0 / (b - a) / B[0],
                                       norm_unique=s20 / (b - a) / B[20],
                                       frac_mapq0=1 - s1 / s0 if s0 > 0 else np.nan, gc=gcb,
                                       mappability=float(np.mean(mp[ga:gb])) / 100.0,
                                       loci=",".join(here.parent.astype(str))))
        log(f"{run} done in {time.time()-t0:.0f}s")
        del CS, S, D

    pd.DataFrame(base_rows).to_csv(RES / "sample_baselines.tsv", sep="\t", index=False, float_format="%.4f")
    pd.DataFrame(curve_rows).to_csv(RES / "gc_bias_curves.tsv", sep="\t", index=False, float_format="%.4f")
    pd.DataFrame(binned_rows).to_csv(RES / "gc_bias_binned_observed.tsv", sep="\t", index=False, float_format="%.4f")
    out = pd.concat(long_rows, ignore_index=True)
    first = ["sample_id", "isolate", "target_id", "class", "named_antigen", "parent", "feature_type", "contig", "start0",
             "end", "strand", "locus_start1", "locus_end", "subfamily", "subfamily_bestseed", "completeness",
             "model_tier", "contig_edge", "length", "gc", "mappability_for_sample", "map74", "map100", "mmg90", "mmg95",
             "baseline_all", "baseline_unique", "depth_all", "depth_median_all", "depth_unique", "depth_median_unique",
             "frac_mapq0", "norm_all", "gc_factor_all", "gc_scale", "norm_all_gc", "norm_median_all_gc", "norm_unique",
             "norm_unique_gc", "ci_all_low", "ci_all_high", "boot_ci_low", "boot_ci_high", "null_space", "null_n",
             "null_gc_tol", "null_all_lo", "null_all_median", "null_all_hi", "null_all_cv", "null_quantile_all",
             "ci_unique_low", "ci_unique_high", "null_unique_lo", "null_unique_median", "null_unique_hi",
             "null_quantile_unique", "breadth_1x", "breadth_02baseline", "flank_left_norm_all_gc", "flank_right_norm_all_gc",
             "flank_left_norm_unique_gc", "flank_right_norm_unique_gc", "flank_left_length", "flank_right_length",
             "cn_call_all", "cn_call_unique", "cn_call_rule", "flags"]
    rest = [c for c in out.columns if c not in first]
    out = out[[c for c in first if c in out.columns] + rest]
    out.to_csv(RES / "locus_depth_copy_number.tsv", sep="\t", index=False, float_format="%.4f")
    # per-library dosage rows; results/read_based/family_dosage.tsv is assembled from this file by
    # 16_cross_library.py (adds tiers' gene-equivalents and across-library ranges; agent B2)
    pd.DataFrame(dosage_rows).to_csv(DEPTH / "family_dosage_per_library.tsv", sep="\t", index=False, float_format="%.4f")
    pd.DataFrame(track_rows).to_csv(RES / "fig_depth_tracks_data.tsv", sep="\t", index=False, float_format="%.4f")
    log("written", len(out), "long rows")


if __name__ == "__main__":
    main()
