#!/usr/bin/env python3
"""Supplementary table of the locus layer: one row per assembly (results/loci_next/table_S_locus_layer.tsv).

    python -B workflow/04_loci_next/make_table_s_locus_layer.py [--out results/loci_next/table_S_locus_layer.tsv]

Built ONLY from existing tables (nothing typed by hand):
  assembly_summary.tsv                       size, contigs, ORFs, HSPs, anchors, loci and classes, no-gene-model counts
  saturation/saturation_stratified_bound.tsv uncapped re-search bound (TOTAL_with_hits rows; `not_run` if absent)
  crossasm/<A>.locus_presence_matrix.tsv     fraction of A's loci `not_assessable` in each other assembly
  negctrl/negctrl_summary.tsv                one-sided 95 % upper bounds of false loci per genome (`pending` if absent)
Unannotated assemblies get `not_applicable_no_annotation` in the gene-model columns. Loci are not genes.
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path

import pandas as pd

sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
NA_ANN = "not_applicable_no_annotation"
COLS = [
    ("assembly", "dataset"), ("accession", "accession"), ("assembly_label", "assembly"),
    ("genome_size_bp", "genome_size_bp"), ("n_contigs", "n_contigs"), ("orfs_searched", "orfs_searched"),
    ("orfs_with_hit", "orfs_with_hit"), ("hsps_c50", "hsps_main"), ("hsps_self", "hsps_self"),
    ("anchor_hsps", "anchor_hsps"), ("loci", "loci"), ("loci_clean", "loci_clean"),
    ("loci_high_confidence", "loci_hc_v1"), ("domain_confirmed_loci", "domain_confirmed_loci"),
    ("domain_confirmed_set", "domain_confirmed_set"), ("domain_confirmed_set_by_family", "domain_confirmed_set_by_family"),
    ("loci_without_gene_model", "novel_loci"), ("loci_without_gene_model_hc", "novel_loci_hc"),
    ("domain_confirmed_set_without_gene_model", "novel_loci_domain_confirmed_set"),
    ("domain_confirmed_set_without_gene_model_te_pass", "novel_loci_domain_confirmed_set_te_pass"),
    ("loci_without_gene_model_hc_te_pass", "novel_loci_hc_te_pass"),
    ("orfs_saturated_pass1", "orfs_saturated"), ("orfs_researched_pass2", "orfs_researched"),
    ("max_hits_among_not_researched", "max_hits_among_not_researched"),
    ("deepest_accepted_rank_among_not_researched", "deepest_accepted_rank_among_not_researched"),
    ("positive_controls_found", "positive_controls_found"), ("locus_rule_id", "locus_rule_id"),
]


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--results", default=str(REPO / "results/loci_next"))
    ap.add_argument("--out", default=None)
    a = ap.parse_args(argv)
    R = Path(a.results)
    S = pd.read_csv(R / "assembly_summary.tsv", sep="\t", dtype=str)
    reg = pd.read_csv(HERE / "assemblies_r2.tsv", sep="\t", dtype=str)
    order = {d: i for i, d in enumerate(reg.dataset)}
    S = S.sort_values("dataset", key=lambda x: x.map(order).fillna(99))
    T = pd.DataFrame({new: S[old].values if old in S else "NA" for new, old in COLS})
    # saturation: uncapped re-search of a stratified sample (ORFs with pass-1 hits)
    bp = R / "saturation/saturation_stratified_bound.tsv"
    B = pd.read_csv(bp, sep="\t", dtype=str) if bp.exists() else pd.DataFrame(columns=["dataset", "stratum"])
    sat_n, sat_lost, sat_ub = [], [], []
    for ds in T.assembly:
        r = B[(B.dataset == ds) & (B.stratum == "TOTAL_with_hits")]
        if len(r):
            r = r.iloc[0]
            sat_n.append(r.n_sampled)
            sat_lost.append(r.n_orfs_lost_anchor)
            sat_ub.append(r.ub95_frac)
        else:
            sat_n.append("not_run"); sat_lost.append("not_run"); sat_ub.append("not_run")
    T["saturation_uncapped_orfs_with_hits_sampled"] = sat_n
    T["saturation_uncapped_orfs_lost_fixed_anchor"] = sat_lost
    T["saturation_stratified_ub95_frac_orfs_with_hits"] = sat_ub
    # cross-assembly: fraction of this assembly's loci not assessable in each other assembly
    na, na_max = [], []
    for ds in T.assembly:
        p = R / f"crossasm/{ds}.locus_presence_matrix.tsv"
        if not p.exists():
            na.append("not_run"); na_max.append("not_run")
            continue
        M = pd.read_csv(p, sep="\t", dtype=str, usecols=lambda c: c.startswith("state__"))
        parts = {c[len("state__"):]: float((M[c] == "not_assessable").mean()) for c in M.columns}
        na.append(";".join(f"{b}:{v:.4f}" for b, v in parts.items()))
        na_max.append(f"{max(parts.values()):.4f}" if parts else "NA")
    T["crossasm_not_assessable_frac_by_target"] = na
    T["crossasm_not_assessable_frac_max"] = na_max
    # negative control: one-sided 95 % upper bounds per genome of this assembly (combined control if present)
    npth = R / "negctrl/negctrl_summary.tsv"
    if npth.exists():
        N = pd.read_csv(npth, sep="\t", dtype=str)
        ctl = "combined" if (N.control == "combined").any() else N.control.iloc[0]
        for cls, col in (("high_confidence", "negctrl_false_hc_loci_ub95_per_genome"),
                         ("domain_confirmed_set", "negctrl_false_domain_confirmed_set_ub95_per_genome")):
            r = N[(N.control == ctl) & (N["class"] == cls)]
            T[col] = [r.iloc[0].get(f"ub95_one_sided_per_genome_{ds}", "NA") if len(r) else "NA" for ds in T.assembly]
        T["negctrl_control_used"] = f"{ctl} ({N[N.control == ctl].mb_searched.iloc[0]} Mb)"
    else:
        T["negctrl_false_hc_loci_ub95_per_genome"] = "pending"
        T["negctrl_false_domain_confirmed_set_ub95_per_genome"] = "pending"
        T["negctrl_control_used"] = "pending"
    out = Path(a.out) if a.out else R / "table_S_locus_layer.tsv"
    T.to_csv(out, sep="\t", index=False)
    print(f"wrote {out}: {len(T)} assemblies ({', '.join(T.assembly)})")
    return 0


if __name__ == "__main__":
    sys.exit(main())
