#!/usr/bin/env python
"""16_headline_tables.py - print the number tables used in results/read_based/depth_headlines.md
(agent B). Reads only results/read_based/*.tsv; writes markdown to stdout."""
import importlib.util
from pathlib import Path

import numpy as np
import pandas as pd

_spec = importlib.util.spec_from_file_location("dc", Path(__file__).with_name("19_depth_common.py"))
dc = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(dc)
R = dc.RES


def md(df):
    cols = list(df.columns)
    out = ["| " + " | ".join(map(str, cols)) + " |", "|" + "---|" * len(cols)]
    for r in df.itertuples(index=False):
        out.append("| " + " | ".join("" if (isinstance(v, float) and np.isnan(v)) else (f"{v:.3g}" if isinstance(v, float) else str(v)) for v in r) + " |")
    return "\n".join(out)


def f2(x):
    return f"{x:.2f}" if np.isfinite(x) else "NA"


b = pd.read_csv(R / "sample_baselines.tsv", sep="\t")
print("## Baselines\n")
print(md(b[["sample_id", "read_length_mean", "baseline_all", "baseline_all_boot_lo", "baseline_all_boot_hi", "baseline_unique",
            "baseline_all_busco12_median", "window_mode_all", "window_mode_over_baseline_all", "genome_mean_depth_all",
            "gc_curve_all_exon_min_max", "gc_curve_all_window_min_max"]]))
V = pd.read_csv(R / "validation_copy_number.tsv", sep="\t")
print("\n## Nulls\n")
n = V[(V.section == "null_busco") & (V["mode"].isin(["norm_all_gc", "norm_unique_gc"]))]
print(md(n[["sample_id", "set", "mode", "n", "median", "sd_robust", "p2_5", "p97_5", "frac_0_75_1_25", "frac_gt1_5", "frac_lt0_5"]]))
print("\n## Null by exon length\n")
print(md(V[V.section == "null_by_length"][["sample_id", "set", "n", "median", "p2_5", "p97_5", "frac_0_75_1_25"]]))
print("\n## LOO\n")
print(md(V[V.section == "leave_one_out"][["sample_id", "median", "p97_5", "note"]]))
L = pd.read_csv(R / "locus_depth_copy_number.tsv", sep="\t", low_memory=False)
print("\n## Controls\n")
c = L[L["class"].isin(["mito", "mito_like_wbps", "rDNA", "rRNA_like_other"]) & (L.feature_type != "rRNA_genes_taenia_specific")]
print(md(c[["sample_id", "target_id", "class", "length", "depth_all", "norm_all", "norm_unique", "frac_mapq0"]]))
print("\n## Named antigens and arrays (CDS_union for loci; window/contig for arrays)\n")
sel = L[((L.named_antigen.fillna("") != "") & L.feature_type.isin(["CDS_union", "gene_span"]) & L["class"].str.startswith("OAF"))
        | (L["class"] == "array_window") | (L["class"] == "antigen_contig")]
sel = sel.assign(ci=lambda d: d.ci_all_low.map(f2) + "-" + d.ci_all_high.map(f2),
                 null=lambda d: d.null_all_lo.map(f2) + "-" + d.null_all_hi.map(f2),
                 fl=lambda d: d.flank_left_norm_all_gc.map(f2) + "/" + d.flank_right_norm_all_gc.map(f2))
print(md(sel[["sample_id", "target_id", "named_antigen", "length", "map74", "map100", "depth_all", "norm_all_gc", "ci", "null",
              "null_quantile_all", "norm_unique_gc", "frac_mapq0", "fl", "cn_call_all", "cn_call_unique", "flags"]]))
print("\n## All OAF / oncA-like CDS_union\n")
a = L[L["class"].isin(["OAF_modelled", "OAF_orf_fragment", "oncA_like"]) & (L.feature_type == "CDS_union")]
a = a.assign(mmg90=a.mmg90.fillna(""), contig_edge=a.contig_edge.astype(str))
piv = a.pivot_table(index=["parent", "class", "subfamily_bestseed", "contig_edge", "mmg90"], columns="sample_id",
                    values="norm_all_gc", aggfunc="first").reset_index()
print(md(piv))
D = pd.read_csv(R / "family_dosage.tsv", sep="\t")
print("\n## Dosage\n")
D = D.assign(ci=lambda d: d.dosage_ci_low.map(f2) + "-" + d.dosage_ci_high.map(f2),
             impl=lambda d: d.implied_copies.map(f2) + " (" + d.implied_copies_ci_low.map(f2) + "-" + d.implied_copies_ci_high.map(f2) + ")")
print(md(D[["sample_id", "group", "n_assembled_loci", "total_cds_bp_union", "dosage_ratio_raw", "dosage_ratio_gc", "ci", "impl",
            "sum_copy_estimates", "n_members_ratio_ge1_5", "assembly_based_count"]]))
S = pd.read_csv(R / "collapsed_summary.tsv", sep="\t")
print("\n## Genome-wide\n")
print(md(S[[c for c in S.columns if c not in ("host_fraction_table", "isolate")]].T.reset_index()))
G = pd.read_csv(R / "gene_ratio_context.tsv", sep="\t")
print("\n## Gene context\n")
print(md(G[G.set != "locus"][["sample_id", "set", "n", "median_ratio", "frac_ge1_5", "frac_ge2", "frac_lt0_5",
                              "diff_frac_ge1_5_vs_all_genes", "ratio_frac_ge1_5_vs_all_genes", "median_percentile_in_all_genes"]]))
p = R / "gene_ratio_by_family_size.tsv"
if p.exists():
    print("\n## By orthogroup size\n")
    print(md(pd.read_csv(p, sep="\t")))
p = R / "spikein_results.tsv"
if p.exists():
    print("\n## Spike-in\n")
    sp = pd.read_csv(p, sep="\t")
    print(md(sp[["sample_id", "pair_id", "category", "identity", "length_A", "before_A", "before_B", "after_A_masked",
                 "control_A_origref", "recovery", "after_over_before_sum", "before_A_unique", "after_A_masked_unique"]]))

# ---------------- agent B2: cross-library tables ----------------
X = pd.read_csv(R / "copy_number_cross_library.tsv", sep="\t")
print("\n## Cross-library (named antigens, arrays, unit, controls)\n")
nx = X[(X.named_antigen.fillna("") != "") | X["class"].isin(["array_window", "tandem_unit", "mito", "rDNA"])]
print(md(nx[["target_id"] + [f"ratio_{r}" for r in dc.USABLE] + ["median_5", "min_5", "max_5", "tech_interval_lo", "tech_interval_hi",
                                                                 "discordant_between_libraries", "call"]]))
Rp = pd.read_csv(R / "library_reproducibility.tsv", sep="\t")
print("\n## Reproducibility (all_gc)\n")
print(md(Rp[Rp.ratio_type == "all_gc"][["pair", "target_set", "gm_bin", "n", "median_log2", "q2_5", "q97_5", "robust_sd_log2",
                                        "frac_A_lower", "poisson_sd_log2_median"]]))
A = pd.read_csv(R / "af_depth_compatibility.tsv", sep="\t")
print("\n## Depth x allele fraction\n")
print(md(A[["antigen", "depth_target", "variant", "sample_id", "alt_reads", "ref_reads", "depth_ratio", "best_N", "best_j", "compatible_N"]]))
Dd = pd.read_csv(R / "family_dosage.tsv", sep="\t", low_memory=False)
print("\n## Tiered dosage (across libraries)\n")
a = Dd[(Dd.sample_id == "ACROSS_LIBRARIES")]
print(md(a[["group", "n_assembled_loci", "total_cds_bp_union", "assembled_gene_equivalents", "n_loci_ge1_5_all_illumina",
            "n_loci_ge1_5_all_five", "dosage_ratio_calibrated_median", "dosage_ratio_calibrated_min", "dosage_ratio_calibrated_max",
            "gene_equivalents_median", "gene_equivalents_min", "gene_equivalents_max"]]))
