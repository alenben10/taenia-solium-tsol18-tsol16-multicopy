#!/usr/bin/env python
"""13_genomewide_scan.py - genome-wide collapsed-duplication scan and gene-level context (agent B).

Inputs : results/read_based/targets.tsv, sample_baselines.tsv, data/reads/depth/<RUN>/target_depth_all.tsv.gz
         (12_copy_number.py), results/orthology/tsol_gene_orthology.tsv (gene-family size, optional),
         results/read_based/host_fraction.tsv (agent A, optional).
Outputs: results/read_based/collapsed_regions_genomewide.tsv  merged >= 1.5x and >= 2x regions
         results/read_based/zero_coverage_blocks.tsv         >= 500 bp with no alignment (per sample)
         results/read_based/collapsed_summary.tsv            per-sample genome-wide numbers
         results/read_based/gene_ratio_context.tsv           per-sample: family loci vs all-gene distribution
         results/read_based/gene_ratio_by_family_size.tsv    per-sample: ratio by T. solium orthogroup size
         results/read_based/fig_window_ratio_hist_data.tsv   window-ratio histogram per sample (plot-ready)
         data/reads/depth/<RUN>/gene_ratios.tsv.gz           per-gene CDS ratio for all WBPS genes
Windows: non-overlapping 1-kb windows (last window of a contig shorter); a window is used when it has
>= 500 ACGT bases. Ratio = GC-corrected all-alignment (MAPQ >= 0) depth / baseline (12_copy_number.py,
1-kb-window GC model fitted on windows overlapping single-copy BUSCO genes). Mitochondrial contig excluded.
"""
from __future__ import annotations

import importlib.util
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd

_spec = importlib.util.spec_from_file_location("dc", Path(__file__).with_name("19_depth_common.py"))
dc = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(dc)
RES, DEPTH = dc.RES, dc.DEPTH
THR = (1.5, 2.0)
ASSEMBLY_MB = 122.4077
FAM_CLASSES = ("OAF_modelled", "OAF_orf_fragment", "oncA_like")


def log(*a):
    print(time.strftime("%H:%M:%S"), *a, file=sys.stderr, flush=True)


def merge_runs(df, col, thr):
    """merge adjacent windows (same contig, touching) with df[col] >= thr."""
    hi = df[df[col] >= thr].sort_values(["contig", "start0"])
    regs = []
    for c, g in hi.groupby("contig", sort=False):
        s = e = None
        for a, b in zip(g.start0.values, g.end.values):
            if s is not None and a == e:
                e = b
            else:
                if s is not None:
                    regs.append((c, s, e))
                s, e = a, b
        regs.append((c, s, e))
    return regs


def main():
    T = pd.read_csv(RES / "targets.tsv", sep="\t", low_memory=False)
    base = pd.read_csv(RES / "sample_baselines.tsv", sep="\t")
    runs = [r for r in base.sample_id if (DEPTH / r / "target_depth_all.tsv.gz").exists()]
    mito = set(T[T["class"] == "mito"].contig)
    W = T[(T["class"] == "window_1kb") & (~T.contig.isin(mito))].copy()
    W["acgt"] = (W.length * (1 - W.frac_N)).round()
    W = W[W.acgt >= 500]
    G = T[(T["class"] == "wbps_gene")].copy()
    fam = T[T["class"].isin(FAM_CLASSES) & (T.feature_type == "CDS_union")].copy()
    fam_iv = T[T["class"].isin(FAM_CLASSES) & (T.feature_type == "gene_span")]
    genes_iv = G[["contig", "start0", "end", "parent"]]
    orth = None
    p = dc.REPO / "results/orthology/tsol_gene_orthology.tsv"
    if p.exists():
        orth = pd.read_csv(p, sep="\t", usecols=["gene_id", "n_tsol_wbps", "og"]).set_index("gene_id")
    host = RES / "host_fraction.tsv"
    host_df = pd.read_csv(host, sep="\t") if host.exists() else None

    # windows overlapping single-copy BUSCO odb10 gene spans: their fraction >= threshold is the
    # noise floor of the window scan in each library (agent B2; matters for the low-depth 454 runs)
    bs = T[(T["class"] == "busco10_single") & (T.feature_type == "gene_span")]
    sc_ids = set()
    for c, a, e in zip(bs.contig, bs.start0, bs.end):
        for k in range(int(a) // 1000 * 1000, int(e), 1000):
            sc_ids.add(f"WIN|{c}:{k}")
    W["single_copy_busco_window"] = W.target_id.isin(sc_ids)
    wide = {}
    sums, ctx, fsz, hist = [], [], [], []
    regions = {thr: {} for thr in THR}
    for run in runs:
        b = base[base.sample_id == run].iloc[0]
        A = pd.read_csv(DEPTH / run / "target_depth_all.tsv.gz", sep="\t").set_index("target_id")
        w = W.join(A, on="target_id")
        w["ratio"] = w.norm_all_gc
        w["ratio_genomefit"] = w.norm_all / w.gc_factor_window_genomefit
        wide[run] = w.set_index("target_id")[["ratio", "norm_unique_gc", "frac_mapq0", "depth_all"]]
        if b.baseline_all < 2:  # SRR14668031 only
            row_note = "unusable (baseline < 2x)"
        elif run in dc.USABLE and run not in dc.INTERPRETABLE:  # SRR644531
            row_note = ("NOT interpretable: coverage far too uneven (single-copy BUSCO null 0.04-3.99, window mode 0.12x "
                        "baseline); numbers reported only for completeness")
        elif b.baseline_all < 15:
            row_note = ("454 library, baseline < 15x: per-window Poisson noise inflates the fraction >= threshold; "
                        "compare with noise_floor_frac_busco_windows_*; read-implied size (a mean) is not inflated by noise")
        else:
            row_note = ""
        Lw = w.acgt.values
        ok = np.isfinite(w.ratio.values)
        lib = dc.LIBRARIES.get(run, {})
        row = dict(sample_id=run, isolate=b.isolate, platform=lib.get("platform", ""),
                   genotype_group=lib.get("genotype_group", ""), baseline_all=b.baseline_all, n_windows=int(ok.sum()),
                   window_bp_used=int(Lw[ok].sum()))
        scw = ok & w.single_copy_busco_window.values
        row["n_single_copy_busco_windows"] = int(scw.sum())
        for thr in THR:
            row[f"noise_floor_frac_busco_windows_ge{thr}"] = float((w.ratio.values[scw] >= thr).mean())
        if "norm_all_withdup_gc" in w.columns and np.isfinite(w.norm_all_withdup_gc.values).any():
            okd = ok & np.isfinite(w.norm_all_withdup_gc.values)
            row["read_implied_nuclear_Mb_gc_withdup"] = (w.norm_all_withdup_gc.values[okd] * Lw[okd]).sum() / 1e6
            for thr in THR:
                m = okd & (w.norm_all_withdup_gc.values >= thr)
                row[f"frac_assembly_ge{thr}_withdup"] = Lw[m].sum() / Lw[okd].sum()
        for thr in THR:
            for lab, col in (("", "ratio"), ("_genomeGCfit", "ratio_genomefit"), ("_rawnoGC", "norm_all"),
                             ("_unique", "norm_unique_gc")):
                m = ok & (w[col].values >= thr)
                row[f"frac_assembly_ge{thr}{lab}"] = Lw[m].sum() / Lw[ok].sum()
                row[f"Mb_ge{thr}{lab}"] = Lw[m].sum() / 1e6
            m = ok & (w.ratio.values >= thr)
            row[f"excess_Mb_ge{thr}"] = ((w.ratio.values[m] - 1) * Lw[m]).sum() / 1e6
            regs = merge_runs(w[ok], "ratio", thr)
            regions[thr][run] = regs
            row[f"n_regions_ge{thr}"] = len(regs)
        m = ok & (w.ratio.values < 0.5)
        row["frac_assembly_lt0.5"] = Lw[m].sum() / Lw[ok].sum()
        row["Mb_lt0.5"] = Lw[m].sum() / 1e6
        row["read_implied_nuclear_Mb_gc"] = (w.ratio.values[ok] * Lw[ok]).sum() / 1e6
        row["read_implied_nuclear_Mb_raw"] = (w.norm_all.values[ok] * Lw[ok]).sum() / 1e6
        row["assembly_ACGT_Mb_in_used_windows"] = Lw[ok].sum() / 1e6
        row["assembly_Mb_WBPS"] = ASSEMBLY_MB
        row["median_window_ratio"] = float(np.median(w.ratio.values[ok]))
        row["note"] = row_note
        if host_df is not None:
            key = next((c for c in host_df.columns if c.lower() in ("run", "sample_id", "run_accession")), None)
            hr = host_df[host_df[key] == run] if key else pd.DataFrame()
            row["host_fraction_table"] = "; ".join(f"{c}={hr.iloc[0][c]}" for c in hr.columns[:12]) if len(hr) else "run not in host_fraction.tsv"
            ms = RES / "mapping_stats.tsv"
            if len(hr) and ms.exists():
                m = pd.read_csv(ms, sep="\t").set_index("run")
                if run in m.index:
                    # upper bound: every unmapped, non-pig/non-human read pair is T. solium sequence absent from
                    # the assembly, sequenced at the same depth as single-copy genes (duplicates removed)
                    fr = float(hr.iloc[0]["frac_all_unclassified"]) + float(hr.iloc[0].get("frac_all_ambiguous", 0))
                    bases = float(m.loc[run, "bases_after_fastp"]) * (1 - float(m.loc[run, "pct_duplicates"]) / 100)
                    row["frac_pairs_unmapped_nonhost"] = fr
                    row["unmapped_nonhost_Mb_upper_bound"] = fr * bases / b.baseline_all / 1e6
                    row["read_implied_Mb_incl_unmapped_upper"] = row["read_implied_nuclear_Mb_gc"] + row["unmapped_nonhost_Mb_upper_bound"]
        else:
            row["host_fraction_table"] = "pending (results/read_based/host_fraction.tsv not present)"
        sums.append(row)
        # histogram data
        edges = np.round(np.arange(0, 5.0001, 0.02), 2)
        for col, lab in (("ratio", "all_gc"), ("norm_unique_gc", "unique_gc")):
            for sel_lab, sel in (("all_windows", ok), ("map_ge0.9", ok & (w[b.mappability_column].values >= 0.9))):
                v = np.clip(w[col].values[sel], 0, 5.0)
                h, _ = np.histogram(v[np.isfinite(v)], bins=edges)
                for lo, hi_, n in zip(edges[:-1], edges[1:], h):
                    hist.append(dict(sample_id=run, ratio_type=lab, window_set=sel_lab, bin_lo=lo, bin_hi=hi_,
                                     n_windows=int(n), note="last bin includes ratio >= 5" if hi_ >= 5 else ""))
        # ---------------- genes ----------------
        g = G.join(A, on="target_id")
        g["ratio"] = g.norm_all_gc
        g[["target_id", "parent", "contig", "start0", "end", "length", "gc", "map74", "map100", "repeat_frac",
           "depth_all", "depth_unique", "frac_mapq0", "norm_all", "norm_all_gc", "norm_unique_gc"]].to_csv(
            DEPTH / run / "gene_ratios.tsv.gz", sep="\t", index=False, float_format="%.4g")
        mcol = b.mappability_column
        gv = g.ratio.values[np.isfinite(g.ratio.values)]
        gmap = g[np.isfinite(g.ratio) & (g[mcol] >= 0.8)].ratio.values
        f = fam.join(A, on="target_id")
        for cls, sub in [("OAF (all loci)", f[f["class"] != "oncA_like"]), ("OAF_modelled", f[f["class"] == "OAF_modelled"]),
                         ("OAF_orf_fragment", f[f["class"] == "OAF_orf_fragment"]), ("oncA_like", f[f["class"] == "oncA_like"]),
                         ("all_WBPS_genes", g), ("all_WBPS_genes_map>=0.8", g[g[mcol] >= 0.8])]:
            v = sub.norm_all_gc.values
            v = v[np.isfinite(v)]
            r = dict(sample_id=run, set=cls, n=len(v), median_ratio=np.median(v) if len(v) else np.nan,
                     frac_ge1_5=(v >= 1.5).mean() if len(v) else np.nan, frac_ge2=(v >= 2).mean() if len(v) else np.nan,
                     frac_lt0_5=(v < 0.5).mean() if len(v) else np.nan)
            if cls not in ("all_WBPS_genes", "all_WBPS_genes_map>=0.8") and len(v):
                a1 = int((v >= 1.5).sum())
                a2 = int((gv >= 1.5).sum())
                # round 2 (S3-14): no tests; risk difference and ratio of proportions >= 1.5x vs all genes
                r["diff_frac_ge1_5_vs_all_genes"] = a1 / len(v) - a2 / len(gv)
                r["ratio_frac_ge1_5_vs_all_genes"] = (a1 / len(v)) / (a2 / len(gv)) if a2 else np.nan
                r["median_percentile_in_all_genes"] = float(np.median([(gv < x).mean() * 100 for x in v]))
            ctx.append(r)
        for loc_, cls_, nm_, v in zip(f.parent, f["class"], f.named_antigen, f.norm_all_gc):
            ctx.append(dict(sample_id=run, set="locus", locus=loc_, cls=cls_,
                            named_antigen=nm_ if isinstance(nm_, str) else "",
                            n=1, median_ratio=v, percentile_in_all_genes=(gv < v).mean() * 100 if np.isfinite(v) else np.nan,
                            percentile_in_all_genes_map08=(gmap < v).mean() * 100 if np.isfinite(v) else np.nan))
        if orth is not None:
            gg = g.join(orth, on="parent")
            bins = pd.cut(gg.n_tsol_wbps, [0, 1, 3, 9, 1e9], labels=["1", "2-3", "4-9", ">=10"])
            for lab, sub in gg.groupby(bins, observed=True):
                v = sub.ratio.values
                v = v[np.isfinite(v)]
                fsz.append(dict(sample_id=run, tsol_genes_in_orthogroup=lab, n_genes=len(v), median_ratio=np.median(v),
                                frac_ge1_5=(v >= 1.5).mean(), frac_ge2=(v >= 2).mean(), frac_lt0_5=(v < 0.5).mean()))
            v = gg[gg.og.isna()].ratio.values
            v = v[np.isfinite(v)]
            if len(v):
                fsz.append(dict(sample_id=run, tsol_genes_in_orthogroup="no_orthogroup", n_genes=len(v),
                                median_ratio=np.median(v), frac_ge1_5=(v >= 1.5).mean(), frac_ge2=(v >= 2).mean(),
                                frac_lt0_5=(v < 0.5).mean()))
        log(run, "windows", int(ok.sum()), "frac>=1.5", round(row["frac_assembly_ge1.5"], 4))

    # ---------------- zero-coverage blocks (>= 500 bp with no alignment at all) ----------------
    zrows = []
    fai0 = pd.read_csv(dc.TGT / "genome_offsets.tsv", sep="\t")
    cstarts = fai0.offset.values
    for run in runs:
        q0 = np.load(DEPTH / run / "q0.depth.npy", mmap_mode="r")
        z = np.asarray(q0) == 0
        z[cstarts + fai0.length.values] = False  # separator bases: split runs at contig boundaries
        d = np.diff(np.concatenate([[0], z.view(np.int8), [0]]))
        st, en = np.flatnonzero(d == 1), np.flatnonzero(d == -1)
        keep = (en - st) >= 500
        for a, e in zip(st[keep], en[keep]):
            ci = int(np.searchsorted(cstarts, a, side="right") - 1)
            c, o, Lc = fai0.contig.values[ci], int(cstarts[ci]), int(fai0.length.values[ci])
            a0, e0 = a - o, min(e - o, Lc)
            if c in mito or e0 - a0 < 500:
                continue
            ov = genes_iv[(genes_iv.contig == c) & (genes_iv.start0 < e0) & (genes_iv.end > a0)]
            fv = fam_iv[(fam_iv.contig == c) & (fam_iv.start0 < e0) & (fam_iv.end > a0)]
            zrows.append(dict(sample_id=run, contig=c, start0=int(a0), end=int(e0), length=int(e0 - a0), contig_len=Lc,
                              whole_contig=(a0 == 0 and e0 == Lc), wbps_genes=",".join(ov.parent),
                              family_loci=",".join(fv.parent.astype(str))))
    Z = pd.DataFrame(zrows)
    Z.to_csv(RES / "zero_coverage_blocks.tsv", sep="\t", index=False)

    # ---------------- region table ----------------
    hd = [r for r in runs if base.set_index("sample_id").loc[r, "baseline_all"] >= 15]
    rep = np.load(dc.TGT / "repeat_mask.npy", mmap_mode="r")
    fai = pd.read_csv(dc.TGT / "genome_offsets.tsv", sep="\t")
    off = dict(zip(fai.contig, fai.offset))
    wins = W.set_index("target_id")
    out = []
    for thr in THR:
        # union of regions over samples, then evaluated in every sample
        allr = []
        for run in runs:
            allr += [(c, s, e) for c, s, e in regions[thr][run]]
        bycontig = {}
        for c, s, e in allr:
            bycontig.setdefault(c, []).append((s, e))
        for c, iv in bycontig.items():
            for s, e in dc.merge_blocks(iv):
                s, e = int(s), int(e)
                ids = [f"WIN|{c}:{a}" for a in range(s, e, 1000)]
                ids = [i for i in ids if i in wins.index]
                rec = dict(threshold=thr, contig=c, start0=s, end=e, length=e - s, n_windows=len(ids))
                nhi = 0
                for run in runs:
                    v = wide[run].loc[ids]
                    wl = wins.loc[ids].acgt.values
                    mr = float(np.nansum(v.ratio.values * wl) / wl.sum())
                    rec[f"ratio_{run}"] = mr
                    rec[f"ratio_unique_{run}"] = float(np.nansum(v.norm_unique_gc.values * wl) / wl.sum())
                    rec[f"frac_mapq0_{run}"] = float(np.nanmean(v.frac_mapq0.values))
                    rec[f"called_in_{run}"] = any(cs == c and a < e and s < b_ for cs, a, b_ in regions[thr][run])
                    if run in hd and mr >= thr:
                        nhi += 1
                rec["n_highdepth_samples_mean_ge_thr"] = nhi
                rec["consistent_all_highdepth_samples"] = nhi == len(hd)
                rec["repeat_frac"] = float(np.mean(rep[off[c] + s: off[c] + e]))
                ov = genes_iv[(genes_iv.contig == c) & (genes_iv.start0 < e) & (genes_iv.end > s)]
                rec["wbps_genes"] = ",".join(ov.parent)
                fv = fam_iv[(fam_iv.contig == c) & (fam_iv.start0 < e) & (fam_iv.end > s)]
                rec["family_loci"] = ",".join(fv.parent.astype(str))
                rec["overlaps_family_or_oncA"] = len(fv) > 0
                out.append(rec)
    R = pd.DataFrame(out)
    R.to_csv(RES / "collapsed_regions_genomewide.tsv", sep="\t", index=False, float_format="%.4f")
    S = pd.DataFrame(sums)
    for thr in THR:
        sub = R[R.threshold == thr]
        S[f"n_regions_union_ge{thr}"] = len(sub)
        S[f"n_regions_consistent_highdepth_ge{thr}"] = int(sub.consistent_all_highdepth_samples.sum())
        S[f"Mb_regions_consistent_highdepth_ge{thr}"] = sub[sub.consistent_all_highdepth_samples].length.sum() / 1e6
    S.to_csv(RES / "collapsed_summary.tsv", sep="\t", index=False, float_format="%.5g")
    pd.DataFrame(ctx).to_csv(RES / "gene_ratio_context.tsv", sep="\t", index=False, float_format="%.4g")
    if fsz:
        pd.DataFrame(fsz).to_csv(RES / "gene_ratio_by_family_size.tsv", sep="\t", index=False, float_format="%.4g")
    pd.DataFrame(hist).to_csv(RES / "fig_window_ratio_hist_data.tsv", sep="\t", index=False)
    log("done")


if __name__ == "__main__":
    main()
