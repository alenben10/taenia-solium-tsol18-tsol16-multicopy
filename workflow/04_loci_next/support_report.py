#!/usr/bin/env python3
"""Independent-support report (R3-11, review M6) from a validated bits-mode locus table.

  python workflow/04_loci_next/support_report.py --loci-final <validate_loci_next outdir>/<prefix>_loci_final.tsv \
      --dataset pilot --out results/loci_validation/support_class_changes_pilot.tsv

Long-format TSV (section, item, from, to, region, n):
  redundancy        how much of the non-self support of (novel / clean / all) loci is redundant flatworm sequence:
                    sum and median of n_nonself_targets vs n_nonself_clusters, n_nonself_platy_targets,
                    loci whose non-self support is Platyhelminthes only, taxon_group_best = Platyhelminthes
  novel_support     clean novel loci passing the novel-support rule v0 / v1 / v2 and their cross-tabulation
  confidence_v0_v1, confidence_v0_v2   transition of the confidence class (flagged / clean_not_hc / high_confidence)
                    for all loci and for novel loci
  adhesome_set, high_confidence   per rule (rebased 12 Dec definition: LC excused if domain-confirmed, best_tcov,
                    novel loci without TE domain / antisense)
  family_vote       loci whose family changes when the vote is cluster-level (family -> family_cluster), each pair
"""
from __future__ import annotations

import argparse
from pathlib import Path

import numpy as np
import pandas as pd


def boolcol(s):
    return s.astype(str).str.lower().isin(["true", "1"])


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--loci-final", required=True)
    ap.add_argument("--dataset", required=True)
    ap.add_argument("--out", required=True)
    a = ap.parse_args(argv)
    L = pd.read_csv(a.loci_final, sep="\t", low_memory=False, keep_default_na=False, na_values=[""])
    for c in ["clean", "high_confidence_v0", "high_confidence_v1", "high_confidence_v2", "novel_support_v0",
              "novel_support_v1", "novel_support_v2"]:
        L[c] = boolcol(L[c])
    if "region" not in L:
        L["region"] = "all"
    regions = ["all"] + sorted(r for r in L.region.dropna().unique() if r not in ("all", ""))
    rows = []

    def add(section, item, frm, to, region, n):
        rows.append(dict(dataset=a.dataset, section=section, item=item, **{"from": frm, "to": to}, region=region, n=n))

    novel = L.annotation_status.eq("novel")
    for reg in regions:
        R = L if reg == "all" else L[L.region == reg]
        nv = R.annotation_status.eq("novel")
        for sname, S in [("all_loci", R), ("clean_loci", R[R.clean]), ("novel_loci", R[nv]), ("clean_novel_loci", R[R.clean & nv])]:
            ns = S[S.n_nonself_targets > 0]
            add("redundancy", f"{sname}:n_loci", "", "", reg, len(S))
            add("redundancy", f"{sname}:n_loci_with_nonself_support", "", "", reg, len(ns))
            add("redundancy", f"{sname}:sum_nonself_targets", "", "", reg, int(ns.n_nonself_targets.sum()))
            add("redundancy", f"{sname}:sum_nonself_support_clusters", "", "", reg, int(ns.n_nonself_clusters.sum()))
            add("redundancy", f"{sname}:sum_nonself_platy_targets", "", "", reg, int(ns.n_nonself_platy_targets.sum()))
            add("redundancy", f"{sname}:median_nonself_targets", "", "", reg, float(ns.n_nonself_targets.median()) if len(ns) else np.nan)
            add("redundancy", f"{sname}:median_nonself_support_clusters", "", "", reg, float(ns.n_nonself_clusters.median()) if len(ns) else np.nan)
            add("redundancy", f"{sname}:loci_nonself_support_platy_only", "", "", reg,
                int(((ns.n_nonself_nonplaty_targets == 0) & (ns.n_nonself_platy_targets > 0)).sum()))
            add("redundancy", f"{sname}:loci_taxon_group_best_platyhelminthes", "", "", reg,
                int(ns.taxon_group_best.astype(str).str.startswith("Platyhelminthes").sum()))
            add("redundancy", f"{sname}:loci_>=3_targets_but_<3_clusters", "", "", reg,
                int(((ns.n_nonself_targets >= 3) & (ns.n_nonself_clusters < 3)).sum()))
            add("redundancy", f"{sname}:loci_>=3_targets_all_platy", "", "", reg,
                int(((ns.n_nonself_targets >= 3) & (ns.n_nonself_nonplaty_targets == 0)).sum()))
        cn = R[R.clean & nv]
        for v in ("v0", "v1", "v2"):
            add("novel_support", f"clean_novel_with_support_{v}", "", "", reg, int(cn[f"novel_support_{v}"].sum()))
            if f"adhesome_set_{v}" in R:  # rebased definition (12 Dec): hc & (family domain-confirmed | no signature)
                add("adhesome_set", f"adhesome_set_{v}", "", "", reg, int(boolcol(R[f"adhesome_set_{v}"]).sum()))
                add("adhesome_set", f"adhesome_set_novel_{v}", "", "", reg, int((boolcol(R[f"adhesome_set_{v}"]) & nv).sum()))
                add("high_confidence", f"high_confidence_{v}", "", "", reg, int(R[f"high_confidence_{v}"].sum()))
                add("high_confidence", f"high_confidence_novel_{v}", "", "", reg, int((R[f"high_confidence_{v}"] & nv).sum()))
        for x, y in [("v0", "v1"), ("v0", "v2"), ("v1", "v2")]:
            ct = pd.crosstab(cn[f"novel_support_{x}"], cn[f"novel_support_{y}"])
            for i in (False, True):
                for j in (False, True):
                    add("novel_support", f"support_{x}_vs_{y}(clean novel)", f"{x}={i}", f"{y}={j}", reg,
                        int(ct.loc[i, j]) if i in ct.index and j in ct.columns else 0)

        def cls(D, v):  # hc first: since the 12 Dec rebase an LC locus whose family is domain-confirmed can be hc
            return np.where(D[f"high_confidence_{v}"], "high_confidence", np.where(~D.clean, "flagged", "clean_not_hc"))
        for x, y in [("v0", "v1"), ("v0", "v2")]:
            for sname, S in [("all_loci", R), ("novel_loci", R[nv])]:
                t = pd.crosstab(pd.Series(cls(S, x), name="f"), pd.Series(cls(S, y), name="t"))
                for i in ["flagged", "clean_not_hc", "high_confidence"]:
                    for j in ["flagged", "clean_not_hc", "high_confidence"]:
                        n = int(t.loc[i, j]) if i in t.index and j in t.columns else 0
                        add(f"confidence_{x}_{y}", sname, i, j, reg, n)
        ch = R[R.family.astype(str) != R.family_cluster.astype(str)]
        add("family_vote", "loci_family_changed_cluster_vote", "", "", reg, len(ch))
        add("family_vote", "clean_loci_family_changed_cluster_vote", "", "", reg, int(ch.clean.sum()))
        add("family_vote", "median_family_vote_frac_target", "", "", reg, float(R.family_vote_frac.median()))
        add("family_vote", "median_family_vote_frac_cluster", "", "", reg, float(R.family_vote_frac_cluster.median()))
        for (f, t), g in ch.groupby(["family", "family_cluster"]):
            add("family_vote", "family->family_cluster", f, t, reg, len(g))
    df = pd.DataFrame(rows)
    Path(a.out).parent.mkdir(parents=True, exist_ok=True)
    df.to_csv(a.out, sep="\t", index=False)
    print(df[df.region == "all"].to_string())
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
