#!/usr/bin/env python
"""14_validation_summary.py - validation of the depth-ratio copy-number estimates (agent B).

Sections of results/read_based/validation_copy_number.tsv (column `section`):
  null_busco      per sample x null set x mode: spread of the ratio for complete single-copy BUSCO genes
                  (odb10 = the set the baseline comes from; odb12 genes NOT overlapping an odb10 gene =
                  independent set; exon-level and gene-span sets)
  null_by_length  per sample: spread of BUSCO odb10 CDS-exon ratios by exon length bin
  leave_one_out   per sample: effect of excluding each BUSCO gene from its own baseline
  positive_ctrl   per sample: mitochondrial genome, mito-like nuclear segments, rDNA, other rRNA-like
  spikein         per sample x pair: ratio at copy A before masking, at copy B before, and at copy A after
                  re-mapping the reads of A+B to the reference with B masked; recovery = (after_A -
                  before_A) / before_B; control = same reads re-mapped to the unmasked reference
  spikein_bins    per sample x identity bin: median recovery
Also writes results/read_based/spikein_results.tsv (wide per pair).
"""
from __future__ import annotations

import gzip
import importlib.util
import sys
from pathlib import Path

import numpy as np
import pandas as pd

_spec = importlib.util.spec_from_file_location("dc", Path(__file__).with_name("19_depth_common.py"))
dc = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(dc)
RES, DEPTH = dc.RES, dc.DEPTH


def spread(v):
    v = np.asarray(v, float)
    v = v[np.isfinite(v)]
    if not len(v):
        return {}
    med = np.median(v)
    return dict(n=len(v), median=med, mad=np.median(np.abs(v - med)), sd_robust=1.4826 * np.median(np.abs(v - med)),
                p2_5=np.percentile(v, 2.5), p97_5=np.percentile(v, 97.5), frac_0_75_1_25=np.mean((v >= .75) & (v <= 1.25)),
                frac_gt1_5=np.mean(v > 1.5), frac_lt0_5=np.mean(v < 0.5))


def main():
    L = pd.read_csv(RES / "locus_depth_copy_number.tsv", sep="\t", low_memory=False)
    base = pd.read_csv(RES / "sample_baselines.tsv", sep="\t").set_index("sample_id")
    T = pd.read_csv(RES / "targets.tsv", sep="\t", low_memory=False)
    out = []
    # odb12 genes not overlapping any odb10 gene span
    s10 = T[(T["class"] == "busco10_single") & (T.feature_type == "gene_span")]
    s12 = T[(T["class"] == "busco12_single") & (T.feature_type == "gene_span")]
    iv10 = {}
    for c, a, b in zip(s10.contig, s10.start0, s10.end):
        iv10.setdefault(c, []).append((a, b))
    indep12 = {p for p, c, a, b in zip(s12.parent, s12.contig, s12.start0, s12.end)
               if not any(x < b and a < y for x, y in iv10.get(c, ()))}
    for run, g in L.groupby("sample_id", sort=False):
        sets = {
            "busco10_single_CDS_union (baseline set)": g[(g["class"] == "busco10_single") & (g.feature_type == "CDS_union")],
            "busco10_single_gene_span": g[(g["class"] == "busco10_single") & (g.feature_type == "gene_span")],
            "busco10_single_CDS_exon": g[(g["class"] == "busco10_single") & (g.feature_type == "CDS_exon")],
            "busco12_single_CDS_union (all)": g[(g["class"] == "busco12_single") & (g.feature_type == "CDS_union")],
            "busco12_single_CDS_union (not overlapping odb10; independent)": g[(g["class"] == "busco12_single") & (g.feature_type == "CDS_union") & g.parent.isin(indep12)],
            "busco10_duplicated_CDS_union (assembled twice)": g[(g["class"] == "busco10_duplicated") & (g.feature_type == "CDS_union")],
        }
        for nm, s in sets.items():
            for mode in ("norm_all", "norm_all_gc", "norm_unique_gc"):
                r = spread(s[mode])
                if r:
                    r.update(section="null_busco", sample_id=run, set=nm, mode=mode)
                    if mode == "norm_all_gc" and "cn_call_all" in s:
                        r["frac_call_ge2"] = float((pd.to_numeric(s.cn_call_all, errors="coerce") >= 2).mean())
                        r["frac_outside_null_interval"] = float((~s["flags"].fillna("").str.contains("inside_null")).mean())
                    out.append(r)
        ex = g[(g["class"] == "busco10_single") & (g.feature_type == "CDS_exon")]
        for lo, hi in ((0, 100), (100, 200), (200, 300), (300, 500), (500, 1000), (1000, 1e9)):
            r = spread(ex[(ex.length >= lo) & (ex.length < hi)].norm_all_gc)
            if r:
                r.update(section="null_by_length", sample_id=run, set=f"busco10 CDS exons {lo}-{hi if hi < 1e9 else 'inf'} bp",
                         mode="norm_all_gc")
                out.append(r)
        # leave-one-out baseline
        u = g[(g["class"] == "busco10_single") & (g.feature_type == "CDS_union")]
        d = u.depth_all.values
        B = base.loc[run, "baseline_all"]
        loo = np.array([np.median(np.delete(d, i)) for i in range(len(d))])
        rr = d / B
        rl = d / loo
        out.append(dict(section="leave_one_out", sample_id=run, set="busco10_single_CDS_union", mode="norm_all",
                        n=len(d), median=float(np.median(np.abs(rl - rr))), p97_5=float(np.percentile(np.abs(rl - rr), 97.5)),
                        note=f"max |ratio(LOO baseline) - ratio(full baseline)| = {np.max(np.abs(rl - rr)):.5f}; "
                             f"LOO baseline range {loo.min():.3f}-{loo.max():.3f} vs {B:.3f}"))
        # positive controls
        pc = g[g["class"].isin(["mito", "mito_like_wbps", "rDNA", "rRNA_like_other"])]
        for r, cls_ in zip(pc.itertuples(), pc["class"]):
            out.append(dict(section="positive_ctrl", sample_id=run, set=r.target_id,
                            mode="norm_all", median=r.norm_all, note=f"class={cls_}; length={r.length}; depth_all={r.depth_all:.1f}; norm_all_gc={r.norm_all_gc:.2f}; "
                            f"norm_unique={r.norm_unique:.2f}; frac_mapq0={r.frac_mapq0:.3f}; breadth_1x={r.breadth_1x:.3f}"))

    # ---------------- spike-in ----------------
    sp = dc.TGT / "spikein" / "pairs.tsv"
    srows = []
    if sp.exists():
        P = pd.read_csv(sp, sep="\t")
        fai = pd.read_csv(dc.TGT / "genome_offsets.tsv", sep="\t")
        off = dict(zip(fai.contig, fai.offset))
        for run in base.index:
            d = DEPTH / run / "spikein"
            if not (d / "DONE").exists():
                continue
            B0, B20 = base.loc[run, "baseline_all"], base.loc[run, "baseline_unique"]
            q0 = np.load(DEPTH / run / "q0.depth.npy", mmap_mode="r")
            q20 = np.load(DEPTH / run / "q20.depth.npy", mmap_mode="r")

            def reg(fn):
                t = pd.read_csv(fn, sep="\t", header=None, names=["c", "s", "e", "name", "mean"])
                return dict(zip(t.name, t["mean"]))
            m0, m20 = reg(d / "masked_q0.regions.bed.gz"), reg(d / "masked_q20.regions.bed.gz")
            o0, o20 = reg(d / "origref_q0.regions.bed.gz"), reg(d / "origref_q20.regions.bed.gz")
            for r in P.itertuples():
                a = (off[r.a_contig] + int(r.a_start0), off[r.a_contig] + int(r.a_end))
                b = (off[r.b_contig] + int(r.b_start0), off[r.b_contig] + int(r.b_end))
                bA, bB = float(np.mean(q0[a[0]:a[1]])) / B0, float(np.mean(q0[b[0]:b[1]])) / B0
                uA, uB = float(np.mean(q20[a[0]:a[1]])) / B20, float(np.mean(q20[b[0]:b[1]])) / B20
                aA = m0[f"{r.pair_id}_A"] / B0
                aAu = m20[f"{r.pair_id}_A"] / B20
                srows.append(dict(sample_id=run, pair_id=r.pair_id, category=r.category, identity=r.identity,
                                  length_A=int(r.a_end - r.a_start0), length_B=int(r.b_end - r.b_start0),
                                  before_A=bA, before_B=bB, before_sum=bA + bB, after_A_masked=aA,
                                  after_B_masked=m0[f"{r.pair_id}_B"] / B0,
                                  control_A_origref=o0[f"{r.pair_id}_A"] / B0, control_B_origref=o0[f"{r.pair_id}_B"] / B0,
                                  recovery=(aA - bA) / bB if bB > 0 else np.nan,
                                  after_over_before_sum=aA / (bA + bB) if (bA + bB) > 0 else np.nan,
                                  before_A_unique=uA, before_B_unique=uB, after_A_masked_unique=aAu,
                                  control_A_origref_unique=o20[f"{r.pair_id}_A"] / B20))
    S = pd.DataFrame(srows)
    if len(S):
        S.to_csv(RES / "spikein_results.tsv", sep="\t", index=False, float_format="%.4f")
        for r in S.itertuples():
            out.append(dict(section="spikein", sample_id=r.sample_id, set=f"{r.pair_id} {r.category}",
                            mode="norm_all (raw, /baseline)", median=r.recovery,
                            note=f"identity={r.identity:.4f}; len_A={r.length_A}; before_A={r.before_A:.2f}; "
                                 f"before_B={r.before_B:.2f}; after_A={r.after_A_masked:.2f}; control_A={r.control_A_origref:.2f}; "
                                 f"after/(A+B)={r.after_over_before_sum:.2f}; unique before_A={r.before_A_unique:.2f} after_A={r.after_A_masked_unique:.2f}"))
        bins = [0.86, 0.92, 0.95, 0.97, 0.985, 0.995, 1.0001]
        S["id_bin"] = pd.cut(S.identity, bins, right=False)
        for (run, b), g in S[S.category.str.startswith("segdup")].groupby(["sample_id", "id_bin"], observed=True):
            out.append(dict(section="spikein_bins", sample_id=run, set=f"identity {b}", mode="recovery",
                            n=len(g), median=g.recovery.median(), p2_5=g.recovery.min(), p97_5=g.recovery.max(),
                            note=f"median after/(A+B) = {g.after_over_before_sum.median():.2f}; "
                                 f"median control_A/before_A = {(g.control_A_origref / g.before_A).median():.3f}"))
    V = pd.DataFrame(out)
    cols = ["section", "sample_id", "set", "mode", "n", "median", "mad", "sd_robust", "p2_5", "p97_5", "frac_0_75_1_25",
            "frac_gt1_5", "frac_lt0_5", "frac_call_ge2", "frac_outside_null_interval", "note"]
    for c in cols:
        if c not in V:
            V[c] = np.nan
    V[cols].to_csv(RES / "validation_copy_number.tsv", sep="\t", index=False, float_format="%.4f")
    print(V[cols].to_string(max_rows=200, max_colwidth=60))


if __name__ == "__main__":
    main()
