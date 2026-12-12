#!/usr/bin/env python3
"""Locus-level effect of HSPs lost by pass 1 (saturation check): re-call loci with the lost HSPs added.

  sat_loci_recheck.py --hits production.hits.tsv.gz --lost <outdir>/lost_hsps.raw.tsv --lost-table <outdir>/lost_hsps.tsv
      --exclude-strata saturated --orig-loci loci_orig/<p>.loci.tsv --outdir O [--hsp-to-loci-args ...]

Runs the ORIGINAL workflow/04_loci/hsp_to_loci.py (read-only, python -B) with production defaults on
(production hits + lost HSPs of the non-excluded strata) and compares the loci with --orig-loci:
identical locus set (contig, start, end, strand)? changed support / family / best target?
Writes O/loci_recheck_summary.tsv and O/loci_recheck_changed.tsv.
"""
import argparse
import os
import subprocess
import sys

import pandas as pd


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--hits", required=True)
    ap.add_argument("--lost", required=True)
    ap.add_argument("--lost-table", required=True)
    ap.add_argument("--exclude-strata", default="saturated")
    ap.add_argument("--orig-loci", required=True)
    ap.add_argument("--genome", required=True)
    ap.add_argument("--metadata", nargs="+", required=True)
    ap.add_argument("--outdir", required=True)
    ap.add_argument("--extra", default="")
    a = ap.parse_args()
    repo = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
    os.makedirs(a.outdir, exist_ok=True)
    lt = pd.read_csv(a.lost_table, sep="\t")
    excl = set(a.exclude_strata.split(","))
    keep = lt[~lt.stratum.isin(excl)]
    raw = pd.read_csv(a.lost, sep="\t", dtype=str)
    key = raw.target + "|" + raw.tstart + "|" + raw.tend
    want = set(keep.target + "|" + keep.tstart.astype(str) + "|" + keep.tend.astype(str))
    add = raw[key.isin(want)]
    hp = os.path.join(a.outdir, "hits_plus_lost.tsv.gz")
    H = pd.read_csv(a.hits, sep="\t", dtype=str)
    order = {c: i for i, c in enumerate(pd.unique(H["query"]))}
    H = pd.concat([H, add[H.columns]], ignore_index=True)
    # keep the production row order; lost rows go to the end of their contig's block (contiguous blocks)
    H["_o"] = H["query"].map(order).fillna(len(order)).astype(int)
    H = H.sort_values("_o", kind="stable").drop(columns="_o")
    H.to_csv(hp, sep="\t", index=False, compression={"method": "gzip", "mtime": 0})
    cmd = [sys.executable, "-B", os.path.join(repo, "workflow/04_loci/hsp_to_loci.py"), "--hits", hp]
    for m in a.metadata:
        cmd += ["--metadata", m]
    cmd += ["--genome", a.genome, "--outdir", os.path.join(a.outdir, "loci"), "--prefix", "plus_lost"] + a.extra.split()
    rc = subprocess.run(cmd).returncode
    if rc:
        sys.exit(rc)
    A = pd.read_csv(a.orig_loci, sep="\t")
    B = pd.read_csv(os.path.join(a.outdir, "loci", "plus_lost.loci.tsv"), sep="\t")
    k = ["contig", "start", "end", "strand"]
    cmp_cols = ["n_supporting_targets", "n_nonself_targets", "best_target", "best_chain_bits", "family",
                "n_exons_best_chain", "low_complexity", "repeat_like"]
    M = A.merge(B, on=k, how="outer", suffixes=("_orig", "_plus"), indicator=True)
    changed = M[M._merge != "both"].copy()
    both = M[M._merge == "both"]
    diff = both[[any(str(r[c + "_orig"]) != str(r[c + "_plus"]) for c in cmp_cols) for _, r in both.iterrows()]]
    changed = pd.concat([changed, diff])
    changed.to_csv(os.path.join(a.outdir, "loci_recheck_changed.tsv"), sep="\t", index=False)
    s = pd.DataFrame([
        ("lost_hsps_added", len(add)), ("lost_hsps_in_table_kept", len(keep)),
        ("loci_orig", len(A)), ("loci_plus_lost", len(B)),
        ("loci_only_orig", int((M._merge == "left_only").sum())), ("loci_only_plus_lost", int((M._merge == "right_only").sum())),
        ("loci_same_coords_changed_attributes", len(diff)),
        ("attributes_compared", ",".join(cmp_cols))], columns=["metric", "value"])
    s.to_csv(os.path.join(a.outdir, "loci_recheck_summary.tsv"), sep="\t", index=False)
    print(s.to_string(index=False))


if __name__ == "__main__":
    main()
