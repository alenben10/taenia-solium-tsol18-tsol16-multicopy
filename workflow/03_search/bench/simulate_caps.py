#!/usr/bin/env python3
"""Simulate pass 1 at any cap K from an uncapped reference (bench/saturation_reference.sh) and
evaluate saturation rules.

With an uncapped prefilter list ranked by ungapped score, a pass-1 search with --max-seqs K
aligns exactly the top-K candidates, so its accepted hits are the reference hits with rank <= K
(ties at the boundary aside; checked against real pass-1 runs with --check).

  simulate_caps.py --ranks ranks.tsv.gz --n-orfs-ref 4365 --n-targets 576073 \
      --caps 300,1000,2000,4000,8000 --rules 0.5:0.5,0.25:0.25,0.75:0.75 --out caps.tsv

Output columns per (K, rule):
  orfs_with_hits_uncapped, orfs_losing_hits (cap binds), hits_lost_single_pass,
  anchor_hits_lost_single_pass (E<=1e-10, identity>=30%, length>=50 aa), orfs_flagged (re-searched),
  orfs_losing_but_not_flagged, hits_lost_two_pass, anchor_hits_lost_two_pass,
  pass2_alignments (= flagged x n_targets), pass1_alignments_ref (= ORFs x K, reference set only)
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "lib"))
from search_tools import is_saturated  # noqa: E402


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--ranks", required=True)
    ap.add_argument("--n-targets", type=int, required=True)
    ap.add_argument("--n-orfs-ref", type=int, required=True)
    ap.add_argument("--caps", default="300,500,1000,2000,4000,8000,16000")
    ap.add_argument("--rules", default="0.5:0.5,0.25:0.25,0.75:0.75,0.9:0.9,1.0:1.0")
    ap.add_argument("--out", required=True)
    ap.add_argument("--per-orf-out")
    a = ap.parse_args()
    r = pd.read_csv(a.ranks, sep="\t")
    r["alnlen_q"] = r["qend"] - r["qstart"] + 1
    r["anchor"] = (r["evalue"] <= 1e-10) & (r["fident"] >= 0.30) & (r["alnlen_q"] >= 50)
    g = r.groupby("orf_key")
    n_pref = g["n_pref"].first()
    rows = []
    for K in [int(x) for x in a.caps.split(",")]:
        within = r[r["rank"] <= K]
        gw = within.groupby("orf_key")
        n_acc = gw.size().reindex(n_pref.index, fill_value=0)
        max_rank = gw["rank"].max().reindex(n_pref.index, fill_value=0)
        lost = r[r["rank"] > K]
        lost_by_orf = lost.groupby("orf_key").size().reindex(n_pref.index, fill_value=0)
        lost_anchor_by_orf = lost[lost["anchor"]].groupby("orf_key").size().reindex(n_pref.index, fill_value=0)
        npk = np.minimum(n_pref, K)
        for rule in a.rules.split(","):
            af, rf = (float(x) for x in rule.split(":"))
            flagged = pd.Series([is_saturated(int(npk[k]), int(n_acc[k]), int(max_rank[k]), K, af, rf, a.n_targets)
                                 for k in n_pref.index], index=n_pref.index)
            losing = lost_by_orf > 0
            rows.append(dict(
                K=K, rule_acc_frac=af, rule_rank_frac=rf,
                orfs_with_hits_uncapped=len(n_pref), orfs_losing_hits=int(losing.sum()),
                hits_lost_single_pass=int(lost_by_orf.sum()), anchor_hits_lost_single_pass=int(lost_anchor_by_orf.sum()),
                orfs_flagged=int(flagged.sum()), orfs_losing_but_not_flagged=int((losing & ~flagged).sum()),
                hits_lost_two_pass=int(lost_by_orf[~flagged].sum()),
                anchor_hits_lost_two_pass=int(lost_anchor_by_orf[~flagged].sum()),
                max_hits_lost_one_orf_two_pass=int(lost_by_orf[~flagged].max()) if (~flagged).any() else 0,
                pass2_alignments=int(flagged.sum()) * a.n_targets,
                pass1_alignments_ref=a.n_orfs_ref * K,
            ))
    out = pd.DataFrame(rows)
    out.to_csv(a.out, sep="\t", index=False)
    pd.set_option("display.width", 250)
    print(out.to_string(index=False))
    if a.per_orf_out:
        per = pd.DataFrame({"n_pref_uncapped": n_pref, "n_acc_uncapped": g.size(),
                            "max_rank_acc_uncapped": g["rank"].max(), "n_anchor": g["anchor"].sum()})
        per.to_csv(a.per_orf_out, sep="\t")


if __name__ == "__main__":
    main()
