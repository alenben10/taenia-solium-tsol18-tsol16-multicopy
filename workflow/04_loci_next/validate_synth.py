#!/usr/bin/env python3
"""Compare loci.tsv against the synthetic truth (tests/v2/synth/make_synth_v2.py -> truth.json).

Matching: a locus matches a truth unit if they are on the same contig and strand and their
spans overlap (>= 1 nt). Truth units = truth records (fragments of a gene split across contigs
are separate units, expected to be flagged partial_at_contig_edge).

Metrics
  recall     = truth genes (cls == 'gene') matched by >= 1 locus / truth genes
  precision  = loci matching >= 1 truth gene / loci not matching a decoy-with-expected-flag
               (a decoy region called AND flagged as expected is 'correctly flagged', not a FP;
                a decoy called without its flag is a FP)
  split      = truth genes matched by >= 2 loci (on the same contig)
  merge      = loci matching >= 2 truth genes
  boundary   = for 1:1 matches: |locus.start - truth.start|, |locus.end - truth.end| (nt)
  family     = locus.family in truth family set ('A|B' = either accepted)
  flags      = expected flags set (sensitivity) and unexpected flags (false flags) per flag
"""
from __future__ import annotations

import argparse
import json
import sys

import pandas as pd

FLAGS = ["low_complexity", "mito_contig", "self_only", "frame_shift_or_stop", "partial_at_contig_edge"]


def evaluate(loci: pd.DataFrame, truth: list[dict], boundary_tol: int = 30):
    rows = []
    loc_hits = {lid: [] for lid in loci["locus_id"]}
    for t in truth:
        s, e = t["span"]
        m = loci[(loci["contig"] == t["contig"]) & (loci["strand"] == t["strand"]) &
                 (loci["start"] <= e) & (loci["end"] >= s)]
        for lid in m["locus_id"]:
            loc_hits[lid].append(t["id"])
        fams = set(t["family"].split("|"))
        r = dict(truth_id=t["id"], cls=t["cls"], contig=t["contig"], strand=t["strand"], truth_start=s, truth_end=e,
                 n_loci=len(m), loci=",".join(m["locus_id"]), known_hard=bool(t.get("known_hard", False)),
                 expected_flags=",".join(t["flags"]))
        if len(m) >= 1:
            best = m.iloc[0] if len(m) == 1 else m.sort_values("best_chain_bits", ascending=False).iloc[0]
            r.update(locus_start=int(best["start"]), locus_end=int(best["end"]),
                     d_start=int(best["start"]) - s, d_end=int(best["end"]) - e,
                     family=best["family"], family_ok=str(best["family"]) in fams or t["cls"] != "gene",
                     **{f"flag_{f}": bool(m[f].any()) for f in FLAGS})
            missing = [f for f in t["flags"] if not m[f].any()]
            extra = [f for f in FLAGS if f not in t["flags"] and m[f].any()]
            r.update(missing_flags=",".join(missing), extra_flags=",".join(extra))
        rows.append(r)
    per = pd.DataFrame(rows)
    genes = per[per["cls"] == "gene"]
    decoys = per[per["cls"] != "gene"]
    truth_by_id = {t["id"]: t for t in truth}
    n_loci = len(loci)
    fp, merged, correctly_flagged_decoy = [], [], []
    for lid, tids in loc_hits.items():
        gene_ids = [x for x in tids if truth_by_id[x]["cls"] == "gene"]
        if len(gene_ids) >= 2:
            merged.append(lid)
        if not gene_ids:
            dec = [x for x in tids if truth_by_id[x]["cls"] != "gene"]
            lrow = loci[loci["locus_id"] == lid].iloc[0]
            if dec and all(all(bool(lrow[f]) for f in truth_by_id[d]["flags"]) for d in dec):
                correctly_flagged_decoy.append(lid)
            else:
                fp.append(lid)
    one2one = genes[(genes["n_loci"] == 1)]
    one2one = one2one[[not any(lid in merged for lid in str(x).split(",")) for x in one2one["loci"]]]
    bd = one2one.assign(ad_start=one2one["d_start"].abs(), ad_end=one2one["d_end"].abs())
    summary = dict(
        n_truth_genes=len(genes), n_truth_decoys=len(decoys), n_loci=n_loci,
        recall=round((genes["n_loci"] >= 1).mean(), 4),
        n_missed=int((genes["n_loci"] == 0).sum()), missed=genes.loc[genes["n_loci"] == 0, "truth_id"].tolist(),
        precision=round((n_loci - len(fp) - len(correctly_flagged_decoy)) /
                        max(1, n_loci - len(correctly_flagged_decoy)), 4),
        false_positive_loci=fp, correctly_flagged_decoy_loci=correctly_flagged_decoy,
        decoys_called_unflagged=[d for d in decoys["truth_id"] if
                                 any(l in fp for l in str(decoys.set_index("truth_id").loc[d, "loci"]).split(","))],
        n_split_genes=int((genes["n_loci"] >= 2).sum()), split_genes=genes.loc[genes["n_loci"] >= 2, "truth_id"].tolist(),
        n_merged_loci=len(merged), merged_loci=merged,
        n_one_to_one=len(bd),
        boundary_median_abs_start=float(bd["ad_start"].median()) if len(bd) else None,
        boundary_median_abs_end=float(bd["ad_end"].median()) if len(bd) else None,
        boundary_frac_both_within_tol=round(float(((bd["ad_start"] <= boundary_tol) & (bd["ad_end"] <= boundary_tol)).mean()), 4) if len(bd) else None,
        boundary_tol_nt=boundary_tol,
        boundary_off_genes=bd.loc[(bd["ad_start"] > boundary_tol) | (bd["ad_end"] > boundary_tol), "truth_id"].tolist(),
        family_accuracy=round(float(genes.loc[genes["n_loci"] >= 1, "family_ok"].mean()), 4),
        family_wrong=genes.loc[(genes["n_loci"] >= 1) & (~genes["family_ok"].astype(bool)), "truth_id"].tolist(),
    )
    for f in FLAGS:
        exp = per[per["expected_flags"].str.contains(f) & (per["n_loci"] >= 1)]
        unexp = per[~per["expected_flags"].str.contains(f) & (per["n_loci"] >= 1)]
        summary[f"flag_{f}_sensitivity"] = f"{int(exp[f'flag_{f}'].sum())}/{len(exp)}"
        summary[f"flag_{f}_false"] = unexp.loc[unexp[f"flag_{f}"].astype(bool), "truth_id"].tolist()
    return per, summary


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--loci", required=True)
    ap.add_argument("--truth", required=True)
    ap.add_argument("--out-prefix", required=True)
    ap.add_argument("--boundary-tol", type=int, default=30)
    a = ap.parse_args(argv)
    loci = pd.read_csv(a.loci, sep="\t", keep_default_na=False, na_values=[""])
    truth = json.load(open(a.truth))
    per, summary = evaluate(loci, truth, a.boundary_tol)
    per.to_csv(a.out_prefix + ".per_truth.tsv", sep="\t", index=False)
    with open(a.out_prefix + ".summary.json", "w") as fh:
        json.dump(summary, fh, indent=1, default=str)
    json.dump(summary, sys.stdout, indent=1, default=str)
    print()
    return 0


if __name__ == "__main__":
    sys.exit(main())
