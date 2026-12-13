#!/usr/bin/env python3
"""Locus-level effect of HSPs lost by pass 1 under the FIXED locus rule (round 2; adapted copy of
sat_loci_recheck.py, which is hard-wired to workflow/04_loci/hsp_to_loci.py and the production E-value rule).

  sat_loci_recheck_fixed.py --params data/loci_next/<ds>/rerun/loci_bits/<ds>.params.json \\
      --lost <run>/lost_hsps.raw.tsv --lost-table <run>/lost_hsps.tsv --orig-loci data/loci_next/<ds>/rerun/loci_bits/<ds>.loci.tsv \\
      --outdir <dir>

Re-runs workflow/04_loci_next/hsp_to_loci.py exactly as the fixed-rule re-derivation did (hit tables, metadata,
genome, db residues, support clusters and anchor mode read from the run's params.json; the hit tables are the
sha256-checked COPIES under data/loci_next/<ds>/rerun/input, never data/search) on (main hits + lost HSPs of the
non-excluded strata) and compares the loci with the original fixed-rule loci: same locus set (contig, start, end,
strand)?  For loci with the same coordinates: changed segments, support, best target / bits / E, coverage, flags?
Every compared column feeds the locus classes (high_confidence: best_chain_evalue_std, best_tcov,
n_nonself_clusters, repeat_like, low_complexity, self_only; domain_confirmed: the locus protein = segments), so "no
change" here means no locus and no class can change.  Writes <outdir>/loci_recheck_summary.tsv and
<outdir>/loci_recheck_changed.tsv.
"""
import argparse
import json
import os
import subprocess
import sys

import pandas as pd

CMP = ["segments", "n_segments", "n_chains", "n_supporting_targets", "n_nonself_targets", "n_nonself_clusters",
       "best_target", "best_chain_bits", "best_chain_evalue_std", "best_tcov", "n_exons_best_chain", "low_complexity",
       "repeat_like", "self_only", "mito_contig", "frame_shift_or_stop", "library_vote_family"]


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--params", required=True, help="params.json of the fixed-rule loci run")
    ap.add_argument("--lost", nargs="+", required=True,
                    help="lost_hsps.raw.tsv of one or more runs (convertalis rows, same columns as the hits)")
    ap.add_argument("--lost-table", nargs="+", required=True, help="lost_hsps.tsv of the same runs (has the stratum)")
    ap.add_argument("--exclude-strata", default="saturated")
    ap.add_argument("--orig-loci", required=True)
    ap.add_argument("--outdir", required=True)
    ap.add_argument("--compare-only", action="store_true", help="reuse <outdir>/loci (skip hsp_to_loci)")
    ap.add_argument("--mito-contigs", help="the --mito-contigs list of the original run (rederive_fixed_rule.sh passes "
                                           "data/search/<ds>.mito_contigs.txt; read only); not recorded in params.json")
    a = ap.parse_args()
    repo = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
    for p in (a.outdir,):
        rp = os.path.realpath(p)
        if rp.startswith(os.path.join(repo, "data", "search") + os.sep) or rp.startswith(os.path.join(repo, "data", "loci") + os.sep):
            sys.exit("refusing to write under data/search or data/loci")
    os.makedirs(a.outdir, exist_ok=True)
    P = json.load(open(a.params))
    hits = P["hits"]
    main_hits = [h for h in hits if "=" not in h]
    assert len(main_hits) == 1, hits
    for h in hits:
        if "data/search/" in h.split("=")[-1]:
            sys.exit(f"refusing: hit table under data/search ({h}); use the copies in data/loci_next/<ds>/rerun/input")
    lt = pd.concat([pd.read_csv(x, sep="\t") for x in a.lost_table], ignore_index=True)
    keep = lt[~lt.stratum.isin(set(a.exclude_strata.split(",")))]
    raw = pd.concat([pd.read_csv(x, sep="\t", dtype=str) for x in a.lost], ignore_index=True)
    key = raw["query"] + "|" + raw.target + "|" + raw.tstart + "|" + raw.tend
    want = set(keep.contig.astype(str) + "|" + keep.target + "|" + keep.tstart.astype(str) + "|" + keep.tend.astype(str))
    add = raw[key.isin(want)].drop_duplicates()
    H = pd.read_csv(main_hits[0], sep="\t", dtype=str)
    order = {c: i for i, c in enumerate(pd.unique(H["query"]))}
    hkey = set(H["query"] + "|" + H.target + "|" + H.tstart + "|" + H.tend + "|" + H.qstart + "|" + H.qend)
    akey = add["query"] + "|" + add.target + "|" + add.tstart + "|" + add.tend + "|" + add.qstart + "|" + add.qend
    already = int(akey.isin(hkey).sum())
    H = pd.concat([H, add[H.columns]], ignore_index=True)
    H["_o"] = H["query"].map(order).fillna(len(order)).astype(int)
    H = H.sort_values("_o", kind="stable").drop(columns="_o")
    hp = os.path.join(a.outdir, "hits_plus_lost.tsv.gz")
    if not a.compare_only:
        H.to_csv(hp, sep="\t", index=False, compression={"method": "gzip", "mtime": 0})
    cmd = [sys.executable, "-B", os.path.join(repo, "workflow/04_loci_next/hsp_to_loci.py"), "--hits", hp]
    for h in hits:
        if "=" in h:
            cmd += ["--hits", h]
    for m in P["metadata"]:
        cmd += ["--metadata", m]
    cmd += ["--genome", P["genome"], "--anchor-mode", P["anchor_mode"]]
    for k, v in (P.get("db_residues") or {}).items():
        cmd += ["--db-residues", f"{k}={int(v)}"]
    if P.get("support_clusters"):
        cmd += ["--support-clusters", P["support_clusters"]]
    if a.mito_contigs:
        cmd += ["--mito-contigs", a.mito_contigs]
    if P.get("pilot_contigs"):
        cmd += ["--pilot-contigs", P["pilot_contigs"]]
    cmd += ["--outdir", os.path.join(a.outdir, "loci"), "--prefix", "plus_lost"]
    with open(os.path.join(a.outdir, "command.txt"), "w") as fh:
        fh.write(" ".join(cmd) + "\n")
    rc = 0 if a.compare_only else subprocess.run(cmd, cwd=repo).returncode
    if rc:
        sys.exit(rc)
    with open(os.path.join(a.outdir, "loci", "plus_lost.params.json")) as fh:
        P2 = json.load(fh)
    pdiff = {k: (P["params"][k], P2["params"].get(k)) for k in P["params"] if P["params"][k] != P2["params"].get(k)}
    A = pd.read_csv(a.orig_loci, sep="\t", low_memory=False)
    B = pd.read_csv(os.path.join(a.outdir, "loci", "plus_lost.loci.tsv"), sep="\t", low_memory=False)
    k = ["contig", "start", "end", "strand"]
    cmp_cols = [c for c in CMP if c in A.columns and c in B.columns]
    M = A.merge(B, on=k, how="outer", suffixes=("_orig", "_plus"), indicator=True)
    both = M[M._merge == "both"]
    diff_mask = pd.Series(False, index=both.index)
    changed_cols = {}
    for c in cmp_cols:
        x, y = both[c + "_orig"], both[c + "_plus"]
        if x.dtype == bool or y.dtype == bool or x.dtype == object and set(x.dropna().astype(str)) <= {"True", "False"}:
            x, y = x.astype(str), y.astype(str)
        xn = pd.to_numeric(x, errors="coerce").astype(float)
        yn = pd.to_numeric(y, errors="coerce").astype(float)
        if xn.notna().sum() == x.notna().sum() and yn.notna().sum() == y.notna().sum():   # numeric column
            same = (xn == yn) | ((xn - yn).abs() <= 1e-9 * pd.concat([xn.abs(), yn.abs()], axis=1).max(axis=1))
            d = ~(same | (xn.isna() & yn.isna()))          # relative tolerance (E-values are tiny)
        else:
            d = x.astype(str) != y.astype(str)
        if d.any():
            changed_cols[c] = int(d.sum())
        diff_mask |= d
    changed = pd.concat([M[M._merge != "both"], both[diff_mask]])
    changed.to_csv(os.path.join(a.outdir, "loci_recheck_changed.tsv"), sep="\t", index=False)
    s = pd.DataFrame([
        ("lost_hsps_in_table_not_excluded", len(keep)), ("lost_hsp_rows_added", len(add)),
        ("added_rows_already_in_hits", already),
        ("loci_orig", len(A)), ("loci_plus_lost", len(B)),
        ("loci_only_orig", int((M._merge == "left_only").sum())),
        ("loci_only_plus_lost", int((M._merge == "right_only").sum())),
        ("loci_same_coords_changed_attributes", int(diff_mask.sum())),
        ("attributes_compared", ",".join(cmp_cols)),
        ("changed_attribute_counts", json.dumps(changed_cols) if changed_cols else "none"),
        ("params_differing_from_original_run", json.dumps(pdiff) if pdiff else "none")], columns=["metric", "value"])
    s.to_csv(os.path.join(a.outdir, "loci_recheck_summary.tsv"), sep="\t", index=False)
    print(s.to_string(index=False))


if __name__ == "__main__":
    main()
