#!/usr/bin/env python
"""55_dosage_final_loci.py - read-depth copy number and family dosage re-joined to the FINAL (frozen, round-1 rule)
family loci (round 2, S1-18; p-value-free, S3-14).

Why: targets.tsv / family_dosage.tsv / copy_number_cross_library.tsv were built on the round-0 locus list (71 'OAF loci',
18 oncA-like WBPS genes). Family membership is now frozen (workflow/lib/family_membership.py, freeze1): 88 OAF loci and
38 oncA-like loci for tsol_wbps. targets.tsv (30 MB; also windows/BUSCO) is NOT regenerated; the final loci get their own
target rows here, measured with the module's own estimator:
  * depth arrays data/reads/depth/<RUN>/q{0,1,20,0dup}.depth.npy (11_depth.sh: mosdepth -F 1796, duplicates excluded;
    q0 = all alignments incl. MAPQ 0, q20 = MAPQ >= 20, q0dup = duplicates kept);
  * baseline = median over the 678 single-copy BUSCO odb10 genes of the mean all-alignment depth over the CDS union;
  * GC model = 12_copy_number.py LOWESS curves (exon scale for CDS unions, window scale for spans), refitted here with
    the identical code on the identical inputs (checked: baselines equal sample_baselines.tsv, ratios of the 66 shared
    loci equal locus_depth_copy_number.tsv; max differences printed and written to the summary);
  * null = 12_copy_number.Sampler (300 single-copy units of the target's length, GC-matched; BUSCO-CDS space for CDS
    unions, genomic space for spans), fresh RNG (seed 20261213) - the null quantiles of shared loci therefore differ
    from round 1 by sampling only;
  * cross-library flags as 16_cross_library.py (technical model from library_reproducibility.tsv, unchanged).
Multi-mapping groups are recomputed for the 126 final loci with the round-1 rule (blastn -task blastn -dust no,
e <= 1e-5, all-vs-all of the locus spans; link = an HSP >= 90 % identity over >= 70 bp; groups = connected components).

Not-assessable rules (fixed before the values were looked at): (a) CDS union < 100 bp; (b) mean mappability for the
library's read length < 0.10 (no unique placement: the per-locus value is a random share); (c) member of a multi-mapping
group (r2 mmg90): only the group sum is identifiable - the locus gets the GROUP's tier in `group_tier`, its own ratio is
reported but not tiered. Contig-edge loci are assessed and flagged.

Inputs : config/frozen/* (via the loader), results/read_based/{targets,sample_baselines,locus_depth_copy_number,
         copy_number_cross_library,library_reproducibility,family_dosage,gene_ratio_by_family_size}.tsv,
         data/reads/depth/<RUN>/{q*.depth.npy,gene_ratios.tsv.gz}, data/reads/targets/*, data/reads/ref/tsol_wbps_mt.fa,
         results/orthology/tsol_gene_orthology.tsv
Outputs: results/read_based/r2_family_loci_depth.tsv            one row per final locus x feature x library
         results/read_based/r2_family_loci_depth_summary.tsv    one row per final locus (CDS union): tier or reason
         results/read_based/r2_targets_final_family_loci.tsv   target rows of the final loci (companion of targets.tsv)
         results/read_based/r2_family_multimap_groups.tsv       mmg90/mmg95 recomputed on the 126 final loci
         results/read_based/r2_family_dosage_classes.tsv        dosage + proportions >= 1.5x by class x library set,
                                                                risk differences / ratios of proportions (cluster bootstrap)
         results/read_based/family_dosage.tsv                   regenerated on the final membership (round-1 copy in
                                                                superseded_round1/family_dosage.round1.tsv)
         data/reads/r2_kmer/dosage/*                            work files (blastn, per-run caches)
Usage  : nice -n 10 python workflow/12_reads/55_dosage_final_loci.py [compute|summary|all]   (1 thread; compute
         ~10 min for 6 libraries -> data/reads/r2_kmer/dosage/; summary ~1 min -> result tables)
"""
from __future__ import annotations

import importlib.util
import subprocess
import sys
import time
import zlib
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent


def _load(name, fn):
    s = importlib.util.spec_from_file_location(name, HERE / fn)
    m = importlib.util.module_from_spec(s)
    s.loader.exec_module(m)
    return m


dc = _load("dc", "19_depth_common.py")
c12 = _load("c12", "12_copy_number.py")
c16 = _load("c16", "16_cross_library.py")
sys.path.insert(0, str(dc.REPO / "workflow" / "lib"))
import family_membership as fm  # noqa: E402

RES, DEPTH, TGT = dc.RES, dc.DEPTH, dc.TGT
WORK = dc.REPO / "data/reads/r2_kmer/dosage"
RUNS = dc.USABLE                 # six libraries with depth (SRR644531 listed, not used in ranges/flags)
R5 = dc.INTERPRETABLE
ILL = dc.ILLUMINA
SEED_NULL = 20261213
SEED_BOOT = 20261214
MIN_CDS = 100
MIN_MAP = 0.10
EDGE_BP = 100        # contig-edge rule: > 50 % of the target's bases within EDGE_BP of a contig end
EDGE_FRAC = 0.5
GRID = np.round(np.arange(0.20, 0.701, 0.005), 3)


def log(*a):
    print(time.strftime("%H:%M:%S"), "[55]", *a, file=sys.stderr, flush=True)


# ------------------------------------------------------------------------------------------------ targets
def final_targets(fai, codes):
    L = fm.loci("tsol_wbps")
    F = L[L.in_OAF | L.in_oncA_like].copy()
    assert int(F.in_OAF.sum()) == 88 and int(F.in_oncA_like.sum()) == 38, "unexpected frozen counts"
    # CDS model: frozen model_exons (OAF loci); oncA-like loci have none in the frozen table -> the miniprot / ORF model
    # of the same locus id in data/antigen_family/loci/all_loci.tsv (coordinates only; membership from the loader)
    AL = pd.read_csv(dc.REPO / "data/antigen_family/loci/all_loci.tsv", sep="\t", usecols=["locus", "exons"])
    AL = AL.drop_duplicates("locus").set_index("locus").exons
    clen = dict(zip(fai.contig, fai.length))
    rows = []
    for r in F.itertuples():
        cls = "OAF" if r.in_OAF else "oncA_like"
        if isinstance(r.model_exons, str) and r.model_exons:
            exs, exsrc = r.model_exons, "frozen model_exons (" + str(r.model_source) + ")"
        else:
            exs, exsrc = AL[r.locus], "data/antigen_family/loci/all_loci.tsv exons"
        meta = dict(family_class=cls, locus=r.locus, contig=r.contig, strand=r.strand, source=r.source,
                    architecture=r.architecture, completeness=r.completeness, round0_listed=bool(r.round0_listed),
                    r1_status=r.r1_status, round0_subfamily_or_class=r.round0_subfamily_or_class,
                    named_type_call=r.named_type_call, nearest_named_type=r.nearest_named_type,
                    named_antigen=dc.NAMED.get(r.locus, ""), contig_edge=str(r.contig_edge) == "True",
                    contig_len=int(clen[r.contig]), locus_start1=int(r.start), locus_end=int(r.end), cds_model_source=exsrc,
                    member_genes=r.member_genes if isinstance(r.member_genes, str) else "")
        rows.append(dict(meta, target_id=f"R2FAM|{r.locus}|gene_span", feature_type="gene_span",
                         blocks=[(int(r.start) - 1, int(r.end))]))
        ex = dc.merge_blocks([(int(a) - 1, int(b)) for a, b in (x.split("-") for x in str(exs).split(","))])
        rows.append(dict(meta, target_id=f"R2FAM|{r.locus}|CDS_union", feature_type="CDS_union", blocks=ex))
    T = pd.DataFrame(rows)
    T["n_blocks"] = T.blocks.map(len)
    T["length"] = T.blocks.map(lambda b: sum(e - s for s, e in b))
    T["start0"] = T.blocks.map(lambda b: b[0][0])
    T["end"] = T.blocks.map(lambda b: b[-1][1])
    T["blocks"] = T.blocks.map(dc.blocks_to_str)
    blk = dc.explode_blocks(T, fai)
    N = len(T)
    isgc = ((codes == 2) | (codes == 3)).astype(np.int8)
    gc = dc.block_sums(dc.prefix(isgc), blk, N)
    acgt = dc.block_sums(dc.prefix((codes > 0).astype(np.int8)), blk, N)
    del isgc
    # rounded to 4 decimals exactly as targets.tsv stores them (12_copy_number reads gc from that file)
    T["gc"] = np.round(np.where(acgt > 0, gc / np.maximum(acgt, 1), np.nan), 4)
    T["frac_N"] = np.round(1 - acgt / np.maximum(T.length.values, 1), 4)
    rm = np.load(TGT / "repeat_mask.npy", mmap_mode="r")
    T["repeat_frac"] = np.round(dc.block_sums(dc.prefix(np.asarray(rm).astype(np.int8)), blk, N) / T.length.values, 4)
    for k in (74, 100):
        mp = np.load(TGT / f"mapp_k{k}.npy", mmap_mode="r")
        T[f"map{k}"] = np.round(dc.block_sums(dc.prefix(np.asarray(mp)), blk, N) / 100.0 / T.length.values, 4)
    return T, F


def multimap_groups(T, fai, codes):
    """round-1 rule (10_targets.py) on the 126 final locus spans"""
    WORK.mkdir(parents=True, exist_ok=True)
    sp = T[T.feature_type == "gene_span"]
    fa = WORK / "final_family_spans.fa"
    offs = fai.set_index("contig")
    with open(fa, "w") as fh:
        for r in sp.itertuples():
            row = offs.loc[r.contig]
            s = dc.contig_seq(codes, pd.Series(dict(offset=row.offset, length=row.length)))[int(r.start0):int(r.end)]
            fh.write(f">{r.locus}\n{s}\n")
    out = WORK / "final_family_spans_allvsall.blastn.tsv"
    cols = "qseqid sseqid pident length qstart qend sstart send evalue bitscore qlen slen".split()
    subprocess.run(["nice", "-n", "10", str(dc.ENVBIN / "blastn"), "-task", "blastn", "-query", str(fa), "-subject",
                    str(fa), "-evalue", "1e-5", "-dust", "no", "-outfmt", "6 " + " ".join(cols), "-out", str(out)],
                   check=True)
    P = pd.read_csv(out, sep="\t", header=None, names=cols)
    P = P[P.qseqid != P.sseqid]
    nodes = list(sp.locus)
    groups = {}
    for name, crit in (("mmg90", (P.pident >= 90) & (P.length >= 70)), ("mmg95", (P.pident >= 95) & (P.length >= 100))):
        par = {x: x for x in nodes}

        def find(x):
            while par[x] != x:
                par[x] = par[par[x]]
                x = par[x]
            return x
        for a, b in zip(P[crit].qseqid, P[crit].sseqid):
            par[find(a)] = find(b)
        comp = {}
        for x in nodes:
            comp.setdefault(find(x), []).append(x)
        gid, k = {}, 0
        for _, mem in sorted(comp.items(), key=lambda kv: (-len(kv[1]), sorted(kv[1])[0])):
            if len(mem) == 1:
                gid[mem[0]] = ""
            else:
                k += 1
                for m in mem:
                    gid[m] = f"r2{name}_{k:02d}"
        groups[name] = gid
    # overlapping spans (share DNA by construction)
    span = {r.locus: (r.contig, int(r.start0), int(r.end)) for r in sp.itertuples()}
    ov = {l: ",".join(m for m in nodes if m != l and span[m][0] == span[l][0] and span[m][1] < span[l][2]
                      and span[l][1] < span[m][2]) for l in nodes}
    old = pd.read_csv(RES / "family_multimap_groups.tsv", sep="\t").set_index("locus")
    M = pd.DataFrame(dict(locus=nodes, mmg90=[groups["mmg90"][l] for l in nodes], mmg95=[groups["mmg95"][l] for l in nodes],
                          overlapping_final_loci=[ov[l] for l in nodes],
                          round1_mmg90=[old.mmg90.get(l, "not in round-1 list") if l in old.index else "not in round-1 list"
                                        for l in nodes]))
    M["round1_mmg90"] = M.round1_mmg90.fillna("")
    return M


# ------------------------------------------------------------------------------------------------ per run
def run_depth(run, T0, blk0, Tn, blkn, fai, isgc_cs, acgt_cs, sampler_inputs):
    """returns per-target ratios of the final loci, exactly as 12_copy_number.main computes them"""
    meta = c12.read_meta(run)
    mcol = c12.map_col_for(meta)
    nT, nN = len(T0), len(Tn)
    L0 = T0.length.values.astype(float)
    Ln = Tn.length.values.astype(float)
    D = {q: np.load(DEPTH / run / f"q{q}.depth.npy", mmap_mode="r") for q in (0, 1, 20)}
    D["dup"] = np.load(DEPTH / run / "q0dup.depth.npy", mmap_mode="r")
    S0, Sn, CS = {}, {}, {}
    for q in (0, 1, 20, "dup"):
        cs = dc.prefix(np.asarray(D[q], dtype=np.int64))
        S0[q] = dc.block_sums(cs, blk0, nT)
        Sn[q] = dc.block_sums(cs, blkn, nN)
        if q in (0, 20):
            CS[q] = cs
        else:
            del cs
    mean0 = {q: np.where(L0 > 0, S0[q] / np.maximum(L0, 1), np.nan) for q in S0}
    meann = {q: Sn[q] / Ln for q in Sn}
    bsel = ((T0["class"] == "busco10_single") & (T0.feature_type == "CDS_union")).values
    B = {q: float(np.median(mean0[q][bsel])) for q in (0, 20, "dup")}
    gc_t = T0.gc.values
    bex = ((T0["class"] == "busco10_single") & (T0.feature_type == "CDS_exon")).values
    win = ((T0["class"] == "window_1kb") & (T0.length == 1000) & (T0.frac_N == 0)).values
    # windows overlapping single-copy BUSCO odb10 gene spans (as 12_copy_number)
    bs = T0[(T0["class"] == "busco10_single") & (T0.feature_type == "gene_span")]
    spans = {}
    for c, a, e in zip(bs.contig, bs.start0, bs.end):
        spans.setdefault(c, []).append((int(a), int(e)))
    wsc = np.zeros(nT, bool)
    wi = np.flatnonzero(win)
    wdf = T0.iloc[wi][["contig", "start0", "end"]]
    for j, (c, a, e) in zip(wi, zip(wdf.contig, wdf.start0, wdf.end)):
        for x, y in spans.get(c, ()):
            if x < e and a < y:
                wsc[j] = True
                break
    wsc &= (T0[mcol].values >= 0.9)
    F = {}
    for q, mode in ((0, "all"), (20, "unique"), ("dup", "all_withdup")):
        r = mean0[q] / B[q]
        ex_units = bex & (L0 >= 50) & (T0[mcol].values >= 0.9)
        fe, _, _ = c12.fit_gc(gc_t[ex_units], r[ex_units], GRID)
        fw, _, _ = c12.fit_gc(gc_t[wsc], r[wsc], GRID)
        ke = np.median(r[bsel] / np.interp(gc_t[bsel], GRID, fe))
        kw = np.median(r[wsc] / np.interp(gc_t[wsc], GRID, fw))
        F[(mode, "exon")] = fe * ke
        F[(mode, "window")] = fw * kw
    is_cds = (Tn.feature_type == "CDS_union").values
    gcn = Tn.gc.values

    def gcfac(mode, gc, cds_mask):
        return np.where(cds_mask, np.interp(gc, GRID, F[(mode, "exon")]), np.interp(gc, GRID, F[(mode, "window")]))
    out = pd.DataFrame(dict(target_id=Tn.target_id, sample_id=run, mappability_for_sample=Tn[mcol].values,
                            mappability_column=mcol, baseline_all=B[0], baseline_unique=B[20],
                            depth_all=meann[0], depth_unique=meann[20],
                            frac_mapq0=np.where(Sn[0] > 0, 1 - Sn[1] / np.maximum(Sn[0], 1), np.nan),
                            norm_all=meann[0] / B[0], gc_factor_all=gcfac("all", gcn, is_cds)))
    out["norm_all_gc"] = out.norm_all / out.gc_factor_all
    out["norm_unique_gc"] = meann[20] / B[20] / gcfac("unique", gcn, is_cds)
    out["norm_all_withdup_gc"] = meann["dup"] / B["dup"] / gcfac("all_withdup", gcn, is_cds)
    out["dup_fraction"] = np.where(Sn["dup"] > 0, 1 - Sn[0] / np.maximum(Sn["dup"], 1), np.nan)
    # nulls with the module Sampler (its module RNG re-seeded per run for reproducibility)
    c12.RNG = np.random.default_rng(SEED_NULL + RUNS.index(run))
    sampler = c12.Sampler(*sampler_inputs)
    sampler._cache = {}
    q0 = np.asarray(D[0])
    q20 = np.asarray(D[20])
    cds_cs0 = dc.prefix(q0[sampler.cds_gidx].astype(np.int64))
    cds_cs20 = dc.prefix(q20[sampler.cds_gidx].astype(np.int64))
    recs = []
    for i in range(nN):
        space = "cds" if is_cds[i] else "genomic"
        nd = sampler.draw(space, Ln[i], gcn[i])
        rec = dict(null_space=space, null_n=0)
        if nd is not None and nd["n"] >= 20:
            s0 = sampler.sums(nd, cds_cs0, CS[0])
            s20 = sampler.sums(nd, cds_cs20, CS[20])
            null0 = s0 / Ln[i] / B[0] / gcfac("all", nd["gc"], np.full(nd["n"], is_cds[i]))
            null20 = s20 / Ln[i] / B[20] / gcfac("unique", nd["gc"], np.full(nd["n"], is_cds[i]))
            rec["null_n"] = int(nd["n"])
            rec["null_gc_tol"] = nd["tol"]
            for tag, x, nul in (("all", out.norm_all_gc.values[i], null0), ("unique", out.norm_unique_gc.values[i], null20)):
                lo, med, hi = np.percentile(nul, [2.5, 50, 97.5])
                rec.update({f"null_{tag}_lo": lo, f"null_{tag}_median": med, f"null_{tag}_hi": hi,
                            f"ci_{tag}_low": x / hi if hi > 0 else np.nan, f"ci_{tag}_high": x / lo if lo > 0 else np.inf})
        recs.append(rec)
    out = pd.concat([out, pd.DataFrame(recs)], axis=1)
    # group dosage helpers: keep what group dosage needs (CDS-space null sums for every CDS target)
    gdat = dict(B=B, F=F, CS0=CS[0], sampler=sampler, cds_cs0=cds_cs0)
    return out, gdat


def group_dosage(g, fai, gdat, isgc_cs, acgt_cs, rng):
    """12_copy_number.py family-dosage arithmetic on a set of CDS-union targets (DataFrame with contig, blocks, length,
    gc): depth over the UNION of the members' CDS / (baseline x GC-expected length); calibrated by the median of 1000
    draws in which every member is replaced by a length- and GC-matched single-copy BUSCO CDS unit."""
    B, F, CS0, sampler, cds_cs0 = gdat["B"], gdat["F"], gdat["CS0"], gdat["sampler"], gdat["cds_cs0"]
    off = dict(zip(fai.contig, fai.offset))
    ub = {}
    for c, bl in zip(g.contig, g.blocks):
        ub.setdefault(c, []).extend(dc.str_to_blocks(bl))
    tb = tl = te = 0.0
    for c, bls in ub.items():
        for a, b in dc.merge_blocks(bls):
            ga, gb = off[c] + a, off[c] + b
            tb += CS0[gb] - CS0[ga]
            tl += b - a
            gcb = (isgc_cs[gb] - isgc_cs[ga]) / max(1, acgt_cs[gb] - acgt_cs[ga])
            te += (b - a) * float(np.interp(gcb, GRID, F[("all", "exon")]))
    Dw = tb / (B[0] * tl)
    Dgc = tb / (B[0] * te)
    mats = []
    for Li, gci in zip(g.length.values, g.gc.values):
        nd = sampler.draw("cds", Li, gci)
        if nd is None:
            continue
        s0 = sampler.sums(nd, cds_cs0, CS0)
        f0 = np.interp(nd["gc"], GRID, F[("all", "exon")])
        k = rng.integers(0, nd["n"], size=1000)
        mats.append((s0[k] / B[0], Li * f0[k]))
    if mats:
        nullD = np.sum([m[0] for m in mats], axis=0) / np.sum([m[1] for m in mats], axis=0)
        dlo, dmed, dhi = np.percentile(nullD, [2.5, 50, 97.5])
    else:
        dlo = dmed = dhi = np.nan
    return dict(n_assembled_loci=len(g), total_cds_bp_union=int(tl), dosage_ratio_raw=Dw, dosage_ratio_gc=Dgc,
                dosage_null_lo=dlo, dosage_null_median=dmed, dosage_null_hi=dhi,
                dosage_ratio_calibrated=Dgc / dmed if dmed > 0 else np.nan,
                dosage_ci_low=Dgc / dhi if dhi > 0 else np.nan, dosage_ci_high=Dgc / dlo if dlo > 0 else np.nan)


# ------------------------------------------------------------------------------------------------ main
def compute():
    WORK.mkdir(parents=True, exist_ok=True)
    fai = pd.read_csv(TGT / "genome_offsets.tsv", sep="\t")
    codes, _ = dc.load_concat(dc.REF)
    Tn, Fz = final_targets(fai, codes)
    M = multimap_groups(Tn, fai, codes)
    Tn = Tn.merge(M[["locus", "mmg90", "mmg95", "overlapping_final_loci", "round1_mmg90"]], on="locus", how="left")
    log(f"final targets: {len(Tn)}; mmg90 groups {M.mmg90[M.mmg90 != ''].nunique()} "
        f"({(M.mmg90 != '').sum()} loci)")
    isgc_cs = dc.prefix(((codes == 2) | (codes == 3)).astype(np.int8))
    acgt_cs = dc.prefix((codes > 0).astype(np.int8))
    del codes
    T0 = pd.read_csv(RES / "targets.tsv", sep="\t", low_memory=False)
    blk0 = dc.explode_blocks(T0.assign(blocks=T0.blocks.fillna("")), fai)
    blkn = dc.explode_blocks(Tn, fai)
    sampler_inputs = (T0, fai, isgc_cs, acgt_cs)
    base_old = pd.read_csv(RES / "sample_baselines.tsv", sep="\t").set_index("sample_id")
    per, gd = [], {}
    groups_def = class_groups(Tn) | gene_groups(T0)
    grows = []
    for run in RUNS:
        t0 = time.time()
        out, gdat = run_depth(run, T0, blk0, Tn, blkn, fai, isgc_cs, acgt_cs, sampler_inputs)
        dB = abs(gdat["B"][0] - base_old.loc[run, "baseline_all"])
        log(f"{run}: baseline {gdat['B'][0]:.4f} (round 1 {base_old.loc[run, 'baseline_all']:.4f}; |diff| {dB:.2g}); "
            f"{time.time() - t0:.0f}s")
        out["baseline_diff_vs_round1"] = dB
        per.append(out)
        for gname, (g, meta) in groups_def.items():
            # every (library, group) has its own random streams and an empty draw cache, so that a group's value does
            # not depend on which other groups are computed or in which order (round-2 resume, 2026-12-12)
            key = [SEED_NULL, RUNS.index(run), zlib.crc32(gname.encode())]
            c12.RNG = np.random.default_rng(key + [1])
            gdat["sampler"]._cache = {}
            d = group_dosage(g, fai, gdat, isgc_cs, acgt_cs, np.random.default_rng(key + [2]))
            sub = out[out.target_id.isin(g.target_id)]
            grows.append(dict(sample_id=run, group=gname, **meta, **d,
                              members=(",".join(g.member_name) if not gname.startswith("genes_")
                                       else f"{len(g)} WBPS genes (rule: class_description)"),
                              n_members_ratio_ge1_5=int((sub.norm_all_gc >= 1.5).sum()) if len(sub) else np.nan,
                              sum_copy_estimates=float(sub.norm_all_gc.sum()) if len(sub) else np.nan))
        log(f"{run}: {len(groups_def)} groups {time.time() - t0:.0f}s")
        del gdat
    P = pd.concat(per, ignore_index=True)
    P.to_csv(WORK / "per_library.tsv.gz", sep="\t", index=False)
    G = pd.DataFrame(grows)
    G.to_csv(WORK / "groups_per_library.tsv.gz", sep="\t", index=False)
    Tn.to_csv(WORK / "final_targets.tsv", sep="\t", index=False)
    M.to_csv(WORK / "multimap_groups.tsv", sep="\t", index=False)
    log("per-library computation done (step 'summary' writes the result tables)")


def tech_model():
    """16_cross_library.py technical model (Peru1 MP vs PE, all alignments, GC-corrected) from the unchanged
    library_reproducibility.tsv"""
    R = pd.read_csv(RES / "library_reproducibility.tsv", sep="\t")
    tech = R[(R.A == "SRR650708") & (R.B == "SRR646564") & (R.ratio_type == "all_gc")].copy()
    tech["hw_single_log2"] = (tech.q97_5 - tech.q2_5) / (2 * np.sqrt(2))
    techm = {(r.target_set, r.gm_bin): r for r in tech.itertuples()}

    def tech_for(set_, x):
        b = c16.binlab(np.array([x]))[0]
        if b == "NA":
            b = "0.8-1.2" if x < 0.8 else ">10"
        return techm.get((set_, b))
    return tech_for


def flags_row(r, run):
    f = []
    v = r.norm_all_gc
    if np.isfinite(v):
        if v >= 2.5:
            f.append("ge2.5")
        elif v >= 1.5:
            f.append("ge1.5")
        if v < 0.5:
            f.append("lt0.5_possible_deletion_divergence_or_het_loss")
        if np.isfinite(r.null_all_lo) and r.null_all_lo <= v <= r.null_all_hi:
            f.append("inside_null")
        elif np.isfinite(r.null_all_hi) and v > r.null_all_hi:
            f.append("above_null")
        elif np.isfinite(r.null_all_lo):
            f.append("below_null")
    if r.length < 300:
        f.append("short_lt300bp")
    if r.contig_edge:
        f.append("contig_edge")
    if r.mappability_for_sample < 0.8:
        f.append("low_mappability")
    if np.isfinite(r.frac_mapq0) and r.frac_mapq0 > 0.2:
        f.append("mapq0_gt20pct")
    if isinstance(r.mmg90, str) and r.mmg90:
        f.append(f"multimap_group:{r.mmg90}")
    if r.baseline_all < 15:
        f.append("depth_lt15x")
    if r.null_n < 100:
        f.append(f"null_n={r.null_n}")
    return ";".join(f)


def cluster_boot(values_by_cluster, n, rng, B=2000):
    """bootstrap over clusters: values_by_cluster = list of arrays (0/1); returns array of resampled proportions"""
    k = len(values_by_cluster)
    s = np.array([v.sum() for v in values_by_cluster], float)
    m = np.array([len(v) for v in values_by_cluster], float)
    idx = rng.integers(0, k, size=(B, k))
    return s[idx].sum(1) / m[idx].sum(1)


def summary():
    P = pd.read_csv(WORK / "per_library.tsv.gz", sep="\t")
    Tn = pd.read_csv(WORK / "final_targets.tsv", sep="\t", keep_default_na=False,
                     na_values=["", "NA", "nan"])
    for c in ("mmg90", "mmg95", "overlapping_final_loci", "round1_mmg90", "member_genes", "named_antigen"):
        Tn[c] = Tn[c].fillna("").astype(str)
    Tn["contig_edge"] = Tn.contig_edge.astype(str) == "True"
    Tn["round0_listed"] = Tn.round0_listed.astype(str) == "True"
    G = pd.read_csv(WORK / "groups_per_library.tsv.gz", sep="\t")
    M = pd.read_csv(WORK / "multimap_groups.tsv", sep="\t", keep_default_na=False)
    meta_cols = ["target_id", "locus", "family_class", "feature_type", "contig", "start0", "end", "strand", "blocks",
                 "length", "gc", "repeat_frac", "map74", "map100", "source", "architecture", "completeness",
                 "named_antigen", "named_type_call", "round0_listed", "r1_status", "round0_subfamily_or_class",
                 "contig_edge", "contig_len", "mmg90", "mmg95", "round1_mmg90", "overlapping_final_loci",
                 "member_genes", "cds_model_source"]
    X = P.merge(Tn[meta_cols], on="target_id")
    X["flags"] = [flags_row(r, r.sample_id) for r in X.itertuples()]
    X["platform"] = X.sample_id.map(lambda r: dc.LIBRARIES[r]["platform"])
    X["genotype_group"] = X.sample_id.map(lambda r: dc.LIBRARIES[r]["genotype_group"])
    X["interpretable_library"] = X.sample_id.isin(R5)
    X["membership_freeze"] = fm.freeze_id()
    # round-1 values beside (66 shared loci; CDS unions identical, spans differ for 30 loci)
    L1 = pd.read_csv(RES / "locus_depth_copy_number.tsv", sep="\t", low_memory=False,
                     usecols=["sample_id", "parent", "feature_type", "blocks", "norm_all_gc"])
    L1 = L1[L1.parent.astype(str).str.startswith("tsol_wbps:")].rename(
        columns={"parent": "locus", "norm_all_gc": "round1_norm_all_gc", "blocks": "round1_blocks"})
    X = X.merge(L1, on=["sample_id", "locus", "feature_type"], how="left")
    X["round1_same_blocks"] = X.blocks == X.round1_blocks
    first = ["sample_id", "platform", "genotype_group", "interpretable_library", "locus", "family_class", "feature_type",
             "target_id", "contig", "start0", "end", "length", "gc", "repeat_frac", "mappability_column",
             "mappability_for_sample", "baseline_all", "depth_all", "norm_all", "gc_factor_all", "norm_all_gc",
             "ci_all_low", "ci_all_high", "null_all_lo", "null_all_median", "null_all_hi", "null_n", "null_space",
             "norm_unique_gc", "ci_unique_low", "ci_unique_high", "null_unique_lo", "null_unique_hi",
             "norm_all_withdup_gc", "dup_fraction", "frac_mapq0", "flags", "round1_norm_all_gc", "round1_same_blocks"]
    X = X[first + [c for c in X.columns if c not in first]]
    X = X.sort_values(["family_class", "locus", "feature_type", "sample_id"])
    X.to_csv(RES / "r2_family_loci_depth.tsv", sep="\t", index=False, float_format="%.4f")
    shared = X[X.round1_same_blocks & X.round1_norm_all_gc.notna()]
    maxdiff = float(np.nanmax(np.abs(shared.norm_all_gc - shared.round1_norm_all_gc)))
    log(f"long table {len(X)} rows; shared-locus ratio max |new - round1| = {maxdiff:.2g} over {shared.locus.nunique()} loci")

    # ---------------- per-locus summary (CDS union; span columns beside) ----------------
    tech_for = tech_model()
    S = []
    grp_tier = {}
    Gacross = across_groups(G)
    for gname, g in Gacross.items():
        if gname.startswith("multimap_group:"):
            grp_tier[gname.split(":", 1)[1]] = g
    Gv = {(gr.split(":", 1)[1], s_): val for gr, s_, val in
          zip(G.group, G.sample_id, G.dosage_ratio_calibrated) if gr.startswith("multimap_group:")}
    for (loc, ft), x in X.groupby(["locus", "feature_type"]):
        x = x.set_index("sample_id")
        r0 = x.iloc[0]
        rec = {c: r0[c] for c in ["locus", "family_class", "feature_type", "target_id", "contig", "start0", "end",
                                  "length", "gc", "repeat_frac", "map74", "map100", "source", "architecture",
                                  "completeness", "named_antigen", "named_type_call", "round0_listed", "r1_status",
                                  "contig_edge", "mmg90", "round1_mmg90", "overlapping_final_loci", "member_genes"]}
        v = {r: float(x.loc[r, "norm_all_gc"]) for r in RUNS}
        for r in RUNS:
            rec[f"ratio_{r}"] = v[r]
        for r in RUNS:
            rec[f"ratio_unique_{r}"] = float(x.loc[r, "norm_unique_gc"])
        V5 = np.array([v[r] for r in R5])
        VI = np.array([v[r] for r in ILL])
        rec.update(median_5=np.median(V5), min_5=V5.min(), max_5=V5.max(), median_illumina=np.median(VI),
                   min_illumina=VI.min(), max_illumina=VI.max(), ratio_GAIIx_SRR524725=v["SRR524725"],
                   min_peru_hiseq=min(v["SRR646564"], v["SRR650708"]), max_peru_hiseq=max(v["SRR646564"], v["SRR650708"]))
        rec["ge1.5_in_all_illumina"] = bool((VI >= 1.5).all())
        rec["ge1.5_in_all_five"] = bool((V5 >= 1.5).all())
        inside = all(x.loc[r, "null_all_lo"] <= v[r] <= x.loc[r, "null_all_hi"] for r in R5)
        rec["single_copy_in_all"] = bool(inside)
        st = "wbps_gene_CDS_ge300bp" if ft == "CDS_union" else "window_1kb"
        t = tech_for(st, rec["median_5"])
        q99 = t.q99_abs if t is not None else np.nan
        lo = np.array([v[r] / x.loc[r, "null_all_hi"] for r in R5])
        hi = np.array([v[r] / x.loc[r, "null_all_lo"] if x.loc[r, "null_all_lo"] > 0 else np.inf for r in R5])
        rec["discordant_between_libraries"] = bool(np.nanmax(lo) > np.nanmin(hi) and np.isfinite(q99)
                                                   and np.log2(V5.max() / max(V5.min(), 1e-3)) > q99)
        rec["tech_interval_lo"] = rec["median_5"] * 2 ** (-t.hw_single_log2) if t is not None else np.nan
        rec["tech_interval_hi"] = rec["median_5"] * 2 ** (t.hw_single_log2) if t is not None else np.nan
        # not assessable (rules fixed in the header; contig-edge rule added at the resume, before any value was seen)
        reasons = []
        if ft == "CDS_union" and rec["length"] < MIN_CDS:
            reasons.append(f"CDS union shorter than {MIN_CDS} bp")
        ef = edge_fraction(r0.blocks, int(r0.contig_len))
        rec["frac_bp_within_100bp_of_contig_end"] = ef
        if ef > EDGE_FRAC:
            reasons.append(f"contig edge: > {int(EDGE_FRAC * 100)} % of the bases within {EDGE_BP} bp of a contig end")
        mp = [x.loc[r, "mappability_for_sample"] for r in R5]
        if min(mp) < MIN_MAP:
            reasons.append(f"mean mappability < {MIN_MAP} for the library read length (no unique placement)")
        if rec["mmg90"]:
            reasons.append(f"member of multi-mapping group {rec['mmg90']}: only the group sum is identifiable")
        if min(int(x.loc[r, "null_n"]) for r in R5) < 20:
            reasons.append("matched null < 20 units")
        rec["not_assessable_reason"] = "; ".join(reasons)
        # per-library tier (every library with depth) or the reason why the locus is not assessable in that library
        for r in RUNS:
            lr_ = []
            if ft == "CDS_union" and rec["length"] < MIN_CDS:
                lr_.append(f"CDS union < {MIN_CDS} bp")
            if ef > EDGE_FRAC:
                lr_.append("contig edge")
            if x.loc[r, "mappability_for_sample"] < MIN_MAP:
                lr_.append(f"mappability < {MIN_MAP} (no unique sequence for this read length)")
            if int(x.loc[r, "null_n"]) < 20:
                lr_.append("matched null < 20 units")
            if rec["mmg90"]:
                gv = Gv.get((rec["mmg90"], r))
                lr_.append(f"multi-mapping group {rec['mmg90']} (group union-CDS dosage in this library "
                           + (f"{gv:.2f})" if gv is not None and np.isfinite(gv) else "NA)"))
            rec[f"tier_{r}"] = ("not assessable: " + "; ".join(lr_)) if lr_ else lib_tier(
                v[r], x.loc[r, "null_all_lo"], x.loc[r, "null_all_hi"])
        rec["depth_tier"] = tier_of(rec) if not reasons else "not assessable individually"
        rec["depth_tier_if_assessed"] = tier_of(rec)
        if rec["mmg90"] and rec["mmg90"] in grp_tier:
            gg = grp_tier[rec["mmg90"]]
            rec["group_tier"] = (f"{rec['mmg90']} ({gg['n']} loci) union-CDS dosage: Illumina "
                                 f"{gg['ill_min']:.2f}-{gg['ill_max']:.2f}, five libraries {gg['min5']:.2f}-{gg['max5']:.2f}; "
                                 + ("group >= 1.5x in all five" if gg["min5"] >= 1.5 else
                                    "group >= 1.5x in all Illumina" if gg["ill_min"] >= 1.5 else "group not >= 1.5x everywhere"))
        else:
            rec["group_tier"] = ""
        rec["call"] = c16.verbal({**rec, "mmg90": rec["mmg90"], "contig_edge": str(rec["contig_edge"])})
        rec["round1_ratio_median_5"] = np.nan
        S.append(rec)
    S = pd.DataFrame(S)
    # round-1 cross-library values for the shared loci (CDS union)
    C1 = pd.read_csv(RES / "copy_number_cross_library.tsv", sep="\t", low_memory=False)
    C1 = C1[C1.feature_type == "CDS_union"].set_index("parent")
    S["round1_ratio_median_5"] = S.locus.map(C1.median_5).where(S.feature_type == "CDS_union")
    S["round1_call"] = S.locus.map(C1["call"]).where(S.feature_type == "CDS_union")
    d = np.abs(S.median_5 - S.round1_ratio_median_5)
    S["abs_diff_median_5_vs_round1"] = d
    log(f"summary: max |median_5 - round1 median_5| (CDS union, 66 shared) = {np.nanmax(d):.2g}")
    # k-mer estimates beside (57; added when present)
    kf = RES / "r2_kmer_copy_number_loci.tsv"
    if kf.exists():
        K = pd.read_csv(kf, sep="\t", low_memory=False)
        K = K[K.species == "tsol"]
        K["feature_type"] = K.feature.map({"CDS": "CDS_union", "span": "gene_span"})
        for r in ILL:
            k = K[K.run == r].set_index(["locus", "feature_type"])
            idx = pd.MultiIndex.from_frame(S[["locus", "feature_type"]])
            S[f"kmer_estimate_{r}"] = k.estimate.reindex(idx).values
            S[f"kmer_discordant_{r}"] = k.kmer_vs_depth_discordant.reindex(idx).values if "kmer_vs_depth_discordant" in k else np.nan
        S["kmer_estimate_median_illumina"] = S[[f"kmer_estimate_{r}" for r in ILL]].median(axis=1)
        S["kmer_vs_depth_discordant_any_illumina"] = S[[f"kmer_discordant_{r}" for r in ILL]].astype(str).eq("True").any(axis=1)
    S = S.sort_values(["feature_type", "family_class", "median_5"], ascending=[True, True, False])
    S.to_csv(RES / "r2_family_loci_depth_summary.tsv", sep="\t", index=False, float_format="%.4f")

    # ---------------- companion target table and multimap groups ----------------
    Tc = Tn.copy()
    Tc.insert(1, "class", "r2_final_" + Tc.family_class)
    Tc.insert(2, "parent", Tc.locus)
    Tc["membership_freeze"] = fm.freeze_id()
    Tc.to_csv(RES / "r2_targets_final_family_loci.tsv", sep="\t", index=False, float_format="%.4f")
    M.to_csv(RES / "r2_family_multimap_groups.tsv", sep="\t", index=False)

    # ---------------- family_dosage.tsv regenerated ----------------
    write_family_dosage(G, Gacross, S, Tn)
    # ---------------- classes, proportions, comparisons ----------------
    write_classes(S, G, Gacross, Tn)
    log("summary done")


def edge_fraction(blocks, clen):
    """fraction of the target's bases (0-based half-open blocks) within EDGE_BP of either contig end"""
    tot = near = 0
    for a, b in dc.str_to_blocks(blocks):
        tot += b - a
        near += max(0, min(b, EDGE_BP) - a) + max(0, b - max(a, clen - EDGE_BP))
    return min(1.0, near / tot) if tot else np.nan


def lib_tier(v, lo, hi):
    """per-library depth tier of one locus (first matching)"""
    if not np.isfinite(v):
        return "no value"
    if v >= 2.5:
        return ">= 2.5x"
    if v >= 1.5:
        return "1.5-2.5x"
    if np.isfinite(hi) and v > hi:
        return "above the matched single-copy null, < 1.5x"
    if np.isfinite(lo) and lo <= v <= hi:
        return "single copy (inside the matched null)"
    if v < 0.5:
        return "< 0.5x"
    return "below the matched null, >= 0.5x"


def tier_of(rec):
    if rec["ge1.5_in_all_five"]:
        return "ge1.5x in all five interpretable libraries"
    if rec["ge1.5_in_all_illumina"]:
        return "ge1.5x in all three Illumina libraries (not all five)"
    if rec["single_copy_in_all"]:
        return "single copy (inside the matched null) in all five"
    if rec["discordant_between_libraries"]:
        return "discordant between libraries"
    if rec["min_5"] < 0.5:
        return "below 0.5x in at least one library"
    return "intermediate (neither >= 1.5x in all Illumina nor single copy in all five)"


def across_groups(G):
    out = {}
    for gname, g in G.groupby("group", sort=False):
        v = g.set_index("sample_id").dosage_ratio_calibrated
        out[gname] = dict(n=int(g.n_assembled_loci.iloc[0]), min5=float(v.reindex(R5).min()), max5=float(v.reindex(R5).max()),
                          med5=float(v.reindex(R5).median()), ill_min=float(v.reindex(ILL).min()),
                          ill_max=float(v.reindex(ILL).max()))
    return out


TIER_LABEL = {"all_OAF_88": "all 88 OAF loci (frozen freeze1)", "OAF_only_architecture": "OAF, OAF_only architecture",
              "OAF_mixed_architecture": "OAF, mixed architecture", "oncA_like_38": "38 oncA-like loci",
              "tier_named_core": "OAF named-type core", "tier_complete_models": "OAF complete models",
              "tier_modelled": "OAF modelled (miniprot)", "tier_orf_only_fragments": "OAF ORF-only fragments",
              "OAF_round0_shared_66": "OAF loci shared with the round-0 list", "OAF_r1_additions_22": "OAF round-1 additions",
              "OAF_plus_generic_FnIII": "OAF, OAF_plus_generic_FnIII architecture",
              "loci_in_OAF_oncA_mixed_genes": "loci in OAF + oncA-like (mixed) genes",
              "genes_all_WBPS_nonfamily": "comparison: all WBPS genes (family genes excluded)",
              "genes_orthogroups_ge10_tsol_nonfamily": "comparison: genes of orthogroups >= 10 T. solium members (family excluded)"}


def write_family_dosage(G, Gacross, S, Tn):
    old = RES / "family_dosage.tsv"
    sup = RES / "superseded_round1" / "family_dosage.round1.tsv"
    if not sup.exists():
        sup.parent.mkdir(exist_ok=True)
        sup.write_bytes(old.read_bytes())
        log("round-1 family_dosage.tsv copied to superseded_round1/")
    C = Tn[(Tn.feature_type == "CDS_union") & (Tn.family_class == "OAF") & (Tn.completeness == "complete")]
    med = float(C.length.median())
    Conc = Tn[(Tn.feature_type == "CDS_union") & (Tn.family_class == "oncA_like")]
    med_onc = float(Conc.length.median())
    Sc = S[S.feature_type == "CDS_union"].set_index("locus")
    D = G.copy()
    D["platform"] = D.sample_id.map(lambda r: dc.LIBRARIES[r]["platform"])
    D["genotype_group"] = D.sample_id.map(lambda r: dc.LIBRARIES[r]["genotype_group"])
    D["usable_for_depth"] = True
    D["interpretable_library"] = D.sample_id.isin(R5)
    D["tier"] = D.group.str.split("|").str[0].map(TIER_LABEL).fillna("")
    D["median_cds_bp_complete_OAF_model"] = med
    D["assembled_gene_equivalents"] = D.total_cds_bp_union / med
    for c, s_ in (("gene_equivalents", "dosage_ratio_calibrated"), ("gene_equivalents_ci_low", "dosage_ci_low"),
                  ("gene_equivalents_ci_high", "dosage_ci_high")):
        D[c] = D[s_] * D.total_cds_bp_union / med
    D["implied_copies_calibrated"] = D.n_assembled_loci * D.dosage_ratio_calibrated
    # round-1 columns kept for continuity (16_headline_tables.py reads them; n loci x ratio overstates gene number)
    D["implied_copies"] = D.n_assembled_loci * D.dosage_ratio_gc
    D["implied_copies_ci_low"] = D.n_assembled_loci * D.dosage_ratio_gc / D.dosage_null_hi
    D["implied_copies_ci_high"] = D.n_assembled_loci * D.dosage_ratio_gc / D.dosage_null_lo
    D["assembly_based_count"] = D.n_assembled_loci.astype(str) + f" loci of the frozen membership {fm.freeze_id()}"
    D["sequence_dosage_rel_assembly"] = D.dosage_ratio_calibrated
    rows = []
    for gname, g in D.groupby("group", sort=False):
        mem = g.members.iloc[0].split(",")
        lr = Sc.reindex(mem)
        v6 = g.set_index("sample_id").dosage_ratio_calibrated.reindex(RUNS)
        ge = g.set_index("sample_id").gene_equivalents.reindex(RUNS)
        rec = dict(sample_id="ACROSS_LIBRARIES", group=gname, tier=TIER_LABEL.get(gname.split("|")[0], ""),
                   repeat_set=g.repeat_set.iloc[0], class_description=g.class_description.iloc[0],
                   n_assembled_loci=int(g.n_assembled_loci.iloc[0]), members=g.members.iloc[0],
                   total_cds_bp_union=int(g.total_cds_bp_union.iloc[0]), median_cds_bp_complete_OAF_model=med,
                   assembled_gene_equivalents=float(g.total_cds_bp_union.iloc[0]) / med,
                   n_loci_ge1_5_all_illumina=int(lr["ge1.5_in_all_illumina"].fillna(False).astype(bool).sum()),
                   n_loci_ge1_5_all_five=int(lr["ge1.5_in_all_five"].fillna(False).astype(bool).sum()),
                   n_loci_ge1_5_all_six=int(((lr[[f"ratio_{r}" for r in RUNS]] >= 1.5).all(axis=1)).sum()),
                   n_loci_single_copy_all=int(lr.single_copy_in_all.fillna(False).astype(bool).sum()),
                   n_loci_repeat_ge0_5=int((lr.repeat_frac >= 0.5).sum()),
                   n_loci_not_assessable_individually=int((lr.not_assessable_reason.fillna("") != "").sum()))
        for col, ser in (("dosage_ratio_calibrated", v6), ("gene_equivalents", ge)):
            v5, vi = ser.reindex(R5), ser.reindex(ILL)
            rec.update({f"{col}_median": v5.median(), f"{col}_min": v5.min(), f"{col}_max": v5.max(),
                        f"{col}_illumina_min": vi.min(), f"{col}_illumina_max": vi.max(),
                        f"{col}_min_6": ser.min(), f"{col}_max_6": ser.max(),
                        f"{col}_GAIIx_SRR524725": ser["SRR524725"],
                        **{f"{col}_{r}": ser[r] for r in RUNS}})
        rows.append(rec)
    A = pd.DataFrame(rows)
    out = pd.concat([D, A], ignore_index=True)
    m5 = out.group.astype(str).str.startswith("oncA_like")
    out["median_cds_bp_oncA_like"] = med_onc
    for c in ("gene_equivalents", "gene_equivalents_median", "gene_equivalents_min", "gene_equivalents_max"):
        out.loc[m5, c + "_oncA_scale"] = out.loc[m5, c] * med / med_onc
    out["library_set_note"] = ("_median/_min/_max = five interpretable libraries (SRR524725 GA IIx, SRR522869 454 Ti, "
                               "SRR522868 454 GS20 pool, SRR646564 / SRR650708 Peru HiSeq); _illumina_ = SRR524725, "
                               "SRR646564, SRR650708; _6 adds SRR644531 (not interpretable)")
    out["membership_freeze"] = fm.freeze_id()
    out["caveat"] = ("sequence dosage relative to the assembled value, NOT a gene number; final frozen membership "
                     f"({fm.freeze_id()}: 88 OAF, 38 oncA-like loci); copies < ~85-90 % identical to an assembled locus "
                     "are invisible to mapping; gene_equivalents = depth-weighted CDS bp / median CDS of a complete OAF "
                     "model; implied_copies_* (n loci x ratio) kept for continuity only and overstates gene number")
    first = ["sample_id", "platform", "genotype_group", "tier", "repeat_set", "group", "class_description",
             "n_assembled_loci", "total_cds_bp_union", "assembled_gene_equivalents", "median_cds_bp_complete_OAF_model",
             "dosage_ratio_calibrated", "dosage_ci_low", "dosage_ci_high", "gene_equivalents", "gene_equivalents_ci_low",
             "gene_equivalents_ci_high", "n_loci_ge1_5_all_illumina", "n_loci_ge1_5_all_five", "n_loci_ge1_5_all_six",
             "n_loci_single_copy_all", "n_loci_repeat_ge0_5", "n_loci_not_assessable_individually",
             "dosage_ratio_calibrated_median", "dosage_ratio_calibrated_min", "dosage_ratio_calibrated_max",
             "dosage_ratio_calibrated_illumina_min", "dosage_ratio_calibrated_illumina_max",
             "dosage_ratio_calibrated_GAIIx_SRR524725", "gene_equivalents_median", "gene_equivalents_min",
             "gene_equivalents_max", "gene_equivalents_illumina_min", "gene_equivalents_illumina_max"]
    out = out[[c for c in first if c in out.columns] + [c for c in out.columns if c not in first]]
    out.to_csv(old, sep="\t", index=False, float_format="%.4f")
    log(f"family_dosage.tsv regenerated ({len(out)} rows); median CDS of complete OAF models {med} bp")


def write_classes(S, G, Gacross, Tn):
    """r2_family_dosage_classes.tsv: per class x library (and library sets): sequence dosage, proportion of loci
    >= 1.5x, comparison classes (all WBPS genes; genes in orthogroups with >= 10 T. solium members; family genes excluded,
    and for reference included), risk difference and
    ratio of proportions with a cluster bootstrap (contigs joined with multi-mapping groups) - no p-values."""
    rng = np.random.default_rng(SEED_BOOT)
    orth = pd.read_csv(dc.REPO / "results/orthology/tsol_gene_orthology.tsv", sep="\t",
                       usecols=["gene_id", "n_tsol_wbps"]).set_index("gene_id").n_tsol_wbps
    GR = {}
    for r in RUNS:
        g = pd.read_csv(DEPTH / r / "gene_ratios.tsv.gz", sep="\t", usecols=["parent", "contig", "norm_all_gc"])
        GR[r] = g.set_index("parent")
    genes = GR["SRR524725"].index
    gcontig = GR["SRR524725"].contig
    big = orth.reindex(genes).fillna(0) >= 10
    famg = pd.Series(genes.isin(fm.gene_sets("tsol_wbps")["union"]), index=genes)
    Sc = S[S.feature_type == "CDS_union"].copy()
    # clusters: contig, merged with multi-mapping group (union-find)
    par = {}

    def find(x):
        par.setdefault(x, x)
        while par[x] != x:
            x = par[x]
        return x
    for c, m in zip(Sc.contig, Sc.mmg90):
        a = find("c:" + c)
        if m:
            par[a] = find("m:" + m)
    Sc["cluster"] = [find("c:" + c) for c in Sc.contig]
    mixed_genes = fm.gene_sets("tsol_wbps")["mixed"]
    MIXED_LOCI = set(Sc[Sc.member_genes.fillna("").astype(str).map(
        lambda s_: any(x_ in mixed_genes for x_ in s_.replace(";", ",").split(",") if x_))].locus)
    classes = {"all_OAF_88": Sc[Sc.family_class == "OAF"],
               "OAF_only_architecture": Sc[(Sc.family_class == "OAF") & (Sc.architecture == "OAF_only")],
               "OAF_mixed_architecture": Sc[(Sc.family_class == "OAF") & (Sc.architecture != "OAF_only")],
               "oncA_like_38": Sc[Sc.family_class == "oncA_like"],
               "OAF_assessable_individually": Sc[(Sc.family_class == "OAF") & (Sc.not_assessable_reason.fillna("") == "")],
               "OAF_excl_repeat_ge0.5": Sc[(Sc.family_class == "OAF") & (Sc.repeat_frac < 0.5)],
               "OAF_excl_any_repeat": Sc[(Sc.family_class == "OAF") & (Sc.repeat_frac == 0)],
               "OAF_plus_generic_FnIII": Sc[(Sc.family_class == "OAF") & (Sc.architecture == "OAF_plus_generic_FnIII")],
               "loci_in_OAF_oncA_mixed_genes": Sc[Sc.locus.isin(MIXED_LOCI)],
               "oncA_like_excl_repeat_ge0.5": Sc[(Sc.family_class == "oncA_like") & (Sc.repeat_frac < 0.5)],
               "OAF_round0_shared_66": Sc[(Sc.family_class == "OAF") & Sc.round0_listed.astype(str).eq("True")]}
    rows = []
    libsets = [(r, [r]) for r in RUNS] + [("all three Illumina", ILL), ("all five interpretable", R5)]
    for lab, libs in libsets:
        gv = np.column_stack([GR[r].norm_all_gc.reindex(genes).values for r in libs])
        gok = np.isfinite(gv).all(1)
        g_hit = (gv >= 1.5).all(1)
        comps = {"all_WBPS_genes_nonfamily": gok & ~famg.values,
                 "genes_in_orthogroups_ge10_tsol_nonfamily": gok & big.values & ~famg.values,
                 "all_WBPS_genes_incl_family": gok, "genes_in_orthogroups_ge10_tsol_incl_family": gok & big.values}
        cstat = {}
        for cname, cm in comps.items():
            hits = g_hit[cm]
            cl = gcontig.values[cm]
            dfc = pd.DataFrame(dict(h=hits, c=cl)).groupby("c").h.apply(lambda x: x.values.astype(float))
            cstat[cname] = (hits.mean(), int(cm.sum()), cluster_boot(list(dfc.values), None, rng))
            rows.append(dict(class_name=cname, library_or_set=lab, libraries=",".join(libs), measure="proportion_ge1.5x",
                             value=hits.mean(), interval_lo=np.percentile(cstat[cname][2], 2.5),
                             interval_hi=np.percentile(cstat[cname][2], 97.5), n=int(cm.sum()),
                             note="WBPS CDS unions (gene_ratios.tsv.gz, same estimator); '_nonfamily' = the 57 family "
                                  "genes (freeze union) removed; interval = bootstrap over contigs (2000 draws)"))
        for cname, sub in classes.items():
            fv = sub[[f"ratio_{r}" for r in libs]].values
            ok = np.isfinite(fv).all(1)
            hit = (fv[ok] >= 1.5).all(1).astype(float)
            cls_ = sub.cluster.values[ok]
            byc = pd.DataFrame(dict(h=hit, c=cls_)).groupby("c").h.apply(lambda x: x.values)
            bf = cluster_boot(list(byc.values), None, rng)
            p = hit.mean()
            rows.append(dict(class_name=cname, library_or_set=lab, libraries=",".join(libs), measure="proportion_ge1.5x",
                             value=p, interval_lo=np.percentile(bf, 2.5), interval_hi=np.percentile(bf, 97.5),
                             n=int(ok.sum()), n_clusters=len(byc),
                             note="interval = bootstrap over clusters (contigs joined by r2 multi-mapping groups), 2000 draws"))
            for cname2, (p2, n2, b2) in ((k_, v_) for k_, v_ in cstat.items() if k_.endswith("_nonfamily")):
                rows.append(dict(class_name=cname, library_or_set=lab, libraries=",".join(libs),
                                 measure=f"risk_difference_vs_{cname2}", value=p - p2,
                                 interval_lo=np.percentile(bf - b2, 2.5), interval_hi=np.percentile(bf - b2, 97.5),
                                 n=int(ok.sum()), note="independent cluster bootstraps of both proportions"))
                rr = bf / np.where(b2 > 0, b2, np.nan)
                rows.append(dict(class_name=cname, library_or_set=lab, libraries=",".join(libs),
                                 measure=f"ratio_of_proportions_vs_{cname2}", value=p / p2 if p2 > 0 else np.nan,
                                 interval_lo=np.nanpercentile(rr, 2.5), interval_hi=np.nanpercentile(rr, 97.5),
                                 n=int(ok.sum()), note="independent cluster bootstraps of both proportions"))
    # sequence dosage per class and library / set
    for gname, g in G.groupby("group", sort=False):
        if gname.startswith("multimap_group:"):
            continue
        v = g.set_index("sample_id")
        for r in RUNS:
            rows.append(dict(class_name=gname, library_or_set=r, libraries=r, measure="sequence_dosage_rel_assembly",
                             value=v.loc[r, "dosage_ratio_calibrated"], interval_lo=v.loc[r, "dosage_ci_low"],
                             interval_hi=v.loc[r, "dosage_ci_high"], n=int(v.loc[r, "n_assembled_loci"]),
                             note="depth over the union of the members' CDS / (baseline x assembled length), GC- and "
                                  "null-calibrated (12_copy_number estimator); interval = single-copy calibration (1000 draws)"))
        for lab, libs in (("all three Illumina", ILL), ("all five interpretable", R5)):
            x = v.loc[libs, "dosage_ratio_calibrated"]
            rows.append(dict(class_name=gname, library_or_set=lab, libraries=",".join(libs),
                             measure="sequence_dosage_rel_assembly_range", value=float(x.median()),
                             interval_lo=float(x.min()), interval_hi=float(x.max()), n=int(v.n_assembled_loci.iloc[0]),
                             note="value = median over the libraries; interval_lo/hi = min / max over the libraries (a "
                                  "description of the libraries, not a confidence interval)"))
    out = pd.DataFrame(rows)
    out["membership_freeze"] = fm.freeze_id()
    out.to_csv(RES / "r2_family_dosage_classes.tsv", sep="\t", index=False, float_format="%.4f")
    log(f"r2_family_dosage_classes.tsv {len(out)} rows")


def class_groups(Tn):
    """CDS-union target sets of the reporting classes (definitions in README_r2_dosage_kmer.md)."""
    C = Tn[Tn.feature_type == "CDS_union"].copy()
    C["member_name"] = C.locus
    oaf = C[C.family_class == "OAF"]
    onc = C[C.family_class == "oncA_like"]
    named_core = oaf[oaf.named_type_call.astype(str).isin(["18K", "16K", "45W_d1", "45W_d2", "Tso31_d1", "Tso31_d2"])]
    mixed_genes = fm.gene_sets("tsol_wbps")["mixed"]
    in_mixed = C.member_genes.fillna("").map(lambda s: any(x in mixed_genes for x in s.replace(";", ",").split(",") if x))
    sets = {
        "all_OAF_88": (oaf, "OAF, all final loci"),
        "OAF_only_architecture": (oaf[oaf.architecture == "OAF_only"], "OAF, architecture OAF_only"),
        "OAF_mixed_architecture": (oaf[oaf.architecture != "OAF_only"],
                                   "OAF, architecture OAF_plus_generic_FnIII / OAF_only_plus_unassigned"),
        "OAF_plus_generic_FnIII": (oaf[oaf.architecture == "OAF_plus_generic_FnIII"],
                                   "OAF, architecture OAF_plus_generic_FnIII only"),
        "loci_in_OAF_oncA_mixed_genes": (C[in_mixed], "OAF and oncA-like loci inside the 3 genes with both OAF and "
                                                      "oncA-like units (gene-level 'mixed' of the freeze)"),
        "oncA_like_38": (onc, "oncA-like loci"),
        "tier_named_core": (named_core, "OAF loci with a named-type call (18K, 16K, 45W, Tso31)"),
        "tier_complete_models": (oaf[oaf.completeness.isin(["complete", "complete_alignment"])],
                                 "OAF loci with a complete model (complete / complete_alignment)"),
        "tier_modelled": (oaf[oaf.source == "miniprot"], "OAF loci with a miniprot model"),
        "tier_orf_only_fragments": (oaf[oaf.source == "orf_only"], "OAF ORF-only fragments"),
        "OAF_round0_shared_66": (oaf[oaf.round0_listed], "OAF loci also in the round-0 list"),
        "OAF_r1_additions_22": (oaf[~oaf.round0_listed], "OAF loci added in round 1"),
    }
    out = {}
    for k, (g, desc) in sets.items():
        for sfx, gg, rs in (("", g, "all loci"),
                            ("|excl_repeat_ge0.5", g[g.repeat_frac < 0.5], "excluding loci with CDS repeat_frac >= 0.5"),
                            ("|excl_any_repeat", g[g.repeat_frac == 0],
                             "excluding every locus with a repeat-annotated (WBPS soft-masked) base in its CDS")):
            if len(gg):
                out[k + sfx] = (gg, dict(class_description=desc, repeat_set=rs))
    for mg, g in C[C.mmg90.fillna("") != ""].groupby("mmg90"):
        out[f"multimap_group:{mg}"] = (g, dict(class_description=f"r2 multi-mapping group {mg}", repeat_set="all loci"))
    return out


def gene_groups(T0):
    """comparison classes on the same estimator: WBPS gene CDS unions (targets.tsv class wbps_gene), family genes
    (freeze union: OAF / oncA-like unit-bearing genes) excluded; all genes and genes of orthogroups with >= 10 T. solium
    WBPS members (the family-size-matched class of gene_ratio_by_family_size.tsv)"""
    orth = pd.read_csv(dc.REPO / "results/orthology/tsol_gene_orthology.tsv", sep="\t",
                       usecols=["gene_id", "n_tsol_wbps"]).set_index("gene_id").n_tsol_wbps
    fam = fm.gene_sets("tsol_wbps")["union"]
    G = T0[(T0["class"] == "wbps_gene") & (T0.feature_type == "CDS_union")].copy()
    G["member_name"] = G.parent.astype(str)
    G = G[~G.member_name.isin(fam) & (G.length > 0)]
    big = G.member_name.map(orth).fillna(0) >= 10
    out = {}
    for k, g, desc in (("genes_all_WBPS_nonfamily", G, f"all WBPS genes except the {len(fam)} family genes"),
                       ("genes_orthogroups_ge10_tsol_nonfamily", G[big],
                        "WBPS genes in orthogroups with >= 10 T. solium members, family genes excluded")):
        for sfx, gg, rs in (("", g, "all loci"), ("|excl_repeat_ge0.5", g[g.repeat_frac < 0.5],
                                                  "excluding loci with CDS repeat_frac >= 0.5"),
                            ("|excl_any_repeat", g[g.repeat_frac == 0],
                             "excluding every locus with a repeat-annotated (WBPS soft-masked) base in its CDS")):
            out[k + sfx] = (gg, dict(class_description=desc, repeat_set=rs))
    return out


def main():
    step = sys.argv[1] if len(sys.argv) > 1 else "all"
    if step in ("compute", "all"):
        compute()
    if step in ("summary", "all"):
        summary()


if __name__ == "__main__":
    main()
