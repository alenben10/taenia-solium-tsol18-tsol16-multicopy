#!/usr/bin/env python3
"""Saturation statistics of a two-pass translated search (pass 1 capped at K, saturated ORFs re-searched).

Inputs (either):
  --chunk-stats aln/pass1_stats/chunk_*.tsv      per-chunk files written by search_tools.py chunk-stats
                                                 (only ORFs with >= 1 accepted hit are listed; '#' lines
                                                 give chunk totals)
  --orf-saturation <ds>.orf_saturation.tsv.gz [--saturation-tsv <ds>.saturation.tsv]
                                                 final per-ORF table of a finished dataset (no chunk ids:
                                                 one 'ALL' row; totals from saturation.tsv)

Saturation rule re-implemented from workflow/03_search/lib/search_tools.py:131-140 (is_saturated):
  saturated  <=>  n_pref >= K  AND  (n_acc >= acc_frac*K  OR  max_rank_acc > rank_frac*K)

IMPORTANT: for every ORF that is NOT saturated and has a full prefilter list, n_acc < acc_frac*K and
max_rank_acc <= rank_frac*K hold BY DEFINITION of the rule. "The deepest accepted rank among ORFs not
re-searched is < 0.5*K" is therefore a property of the rule, not evidence that nothing was lost
beyond rank K. The distributions below only show how close non-re-searched ORFs come to the rule's
boundaries; losses beyond rank K can only be measured by an uncapped re-search
(saturation_uncapped_check.sh).

Output: TSV, one row per chunk + 'ALL' (written to --out), with '#' comment lines at the top.
"""
import argparse
import gzip
import os
import re
import sys


def is_saturated(n_pref, n_acc, max_rank, K, acc_frac, rank_frac, n_targets=None):
    # identical logic to workflow/03_search/lib/search_tools.py:131-140
    if n_targets is not None and K >= n_targets:
        return False
    if n_pref < K:
        return False
    return n_acc >= acc_frac * K or max_rank > rank_frac * K


def q(vals, p):
    if not vals:
        return ""
    s = sorted(vals)
    i = min(len(s) - 1, max(0, int(round(p * (len(s) - 1)))))
    return s[i]


def read_chunk(path):
    meta, rows = {}, []
    with open(path) as fh:
        for line in fh:
            if line.startswith("#"):
                k, v = line[1:].rstrip("\n").split("\t")
                meta[k] = int(v)
            elif line.startswith("orf_key"):
                continue
            elif line.strip():
                f = line.rstrip("\n").split("\t")
                rows.append((int(f[0]), int(f[1]), int(f[2]), int(f[3])))
    return meta, rows


def read_orf_sat(path, sat_tsv):
    rows, researched = [], {}
    op = gzip.open if path.endswith(".gz") else open
    with op(path, "rt") as fh:
        h = fh.readline().rstrip("\n").split("\t")
        ix = {c: i for i, c in enumerate(h)}
        for line in fh:
            f = line.rstrip("\n").split("\t")
            k = int(f[ix["orf_key"]])
            rows.append((k, int(f[ix["pass1_n_pref"]]), int(f[ix["pass1_n_acc"]]), int(f[ix["pass1_max_rank_acc"]])))
            researched[k] = int(f[ix["researched"]])
    meta = {}
    if sat_tsv and os.path.exists(sat_tsv):
        m = dict(l.rstrip("\n").split("\t", 1) for l in open(sat_tsv) if "\t" in l)
        meta["chunk_orfs"] = int(m.get("n_orfs_searched", -1))
        meta["chunk_orfs_pref_full"] = int(m.get("pass1_n_orfs_prefilter_full", -1))
        meta["chunk_orfs_with_hit"] = len(rows)
    else:
        meta = {"chunk_orfs": -1, "chunk_orfs_pref_full": -1, "chunk_orfs_with_hit": len(rows)}
    return meta, rows, researched


def summarise(scope, meta, rows, a, researched=None):
    K = a.max_seqs
    sat = [r for r in rows if is_saturated(r[1], r[2], r[3], K, a.acc_frac, a.rank_frac, a.n_targets)]
    uns = [r for r in rows if not is_saturated(r[1], r[2], r[3], K, a.acc_frac, a.rank_frac, a.n_targets)]
    uns_full = [r for r in uns if r[1] >= K]
    nacc = [r[2] for r in uns]
    mrank = [r[3] for r in uns]
    acc_band = sum(1 for r in uns_full if 0.25 * K <= r[2] < 0.5 * K)
    rank_band = sum(1 for r in uns_full if 0.25 * K < r[3] <= 0.5 * K)
    either = sum(1 for r in uns_full if 0.25 * K <= r[2] < 0.5 * K or 0.25 * K < r[3] <= 0.5 * K)
    row = {
        "scope": scope,
        "n_orfs_searched": meta.get("chunk_orfs", ""),
        "n_orfs_with_hit": meta.get("chunk_orfs_with_hit", len(rows)),
        "n_orfs_prefilter_full": meta.get("chunk_orfs_pref_full", ""),
        "n_orfs_hitless": (meta["chunk_orfs"] - len(rows)) if meta.get("chunk_orfs", -1) >= 0 else "",
        "n_saturated_rule": len(sat),
        "n_saturated_by_nacc": sum(1 for r in sat if r[2] >= a.acc_frac * K),
        "n_saturated_by_rank_only": sum(1 for r in sat if r[2] < a.acc_frac * K),
        "n_not_saturated_with_hit": len(uns),
        "n_not_sat_nacc_1": sum(1 for x in nacc if x == 1),
        "n_not_sat_nacc_2_9": sum(1 for x in nacc if 2 <= x <= 9),
        "n_not_sat_nacc_10_99": sum(1 for x in nacc if 10 <= x <= 99),
        "n_not_sat_nacc_100_999": sum(1 for x in nacc if 100 <= x <= 999),
        "n_not_sat_nacc_ge1000": sum(1 for x in nacc if x >= 1000),
        "not_sat_nacc_median": q(nacc, 0.5), "not_sat_nacc_p90": q(nacc, 0.9),
        "not_sat_nacc_p99": q(nacc, 0.99), "not_sat_nacc_p999": q(nacc, 0.999),
        "not_sat_nacc_max": max(nacc) if nacc else "",
        "not_sat_maxrank_median": q(mrank, 0.5), "not_sat_maxrank_p90": q(mrank, 0.9),
        "not_sat_maxrank_p99": q(mrank, 0.99), "not_sat_maxrank_p999": q(mrank, 0.999),
        "not_sat_maxrank_max": max(mrank) if mrank else "",
        "n_not_sat_maxrank_gt_0.10K": sum(1 for x in mrank if x > 0.10 * K),
        "n_not_sat_maxrank_gt_0.25K": sum(1 for x in mrank if x > 0.25 * K),
        "n_not_sat_maxrank_gt_0.40K": sum(1 for x in mrank if x > 0.40 * K),
        "n_near_boundary_nacc_0.25K_0.5K": acc_band,
        "n_near_boundary_maxrank_0.25K_0.5K": rank_band,
        "n_near_boundary_either": either,
    }
    if researched is not None:
        rs = {k for k, v in researched.items() if v}
        row["n_researched_in_run"] = len(rs)
        row["rule_vs_run_disagreements"] = len(rs ^ {r[0] for r in sat})
    return row


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--chunk-stats", nargs="*", default=[])
    ap.add_argument("--orf-saturation", default="")
    ap.add_argument("--saturation-tsv", default="")
    ap.add_argument("--dataset", default="")
    ap.add_argument("--max-seqs", type=int, default=4000)
    ap.add_argument("--acc-frac", type=float, default=0.5)
    ap.add_argument("--rank-frac", type=float, default=0.5)
    ap.add_argument("--n-targets", type=int, default=444769)
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    out_rows = []
    if a.chunk_stats:
        allmeta = {"chunk_orfs": 0, "chunk_orfs_with_hit": 0, "chunk_orfs_pref_full": 0}
        allrows = []
        for p in sorted(a.chunk_stats):
            meta, rows = read_chunk(p)
            for k in allmeta:
                allmeta[k] += meta.get(k, 0)
            allrows += rows
            out_rows.append(summarise(re.sub(r"\.tsv$", "", os.path.basename(p)), meta, rows, a))
        out_rows.append(summarise(f"ALL_{len(a.chunk_stats)}_chunks", allmeta, allrows, a))
    elif a.orf_saturation:
        meta, rows, researched = read_orf_sat(a.orf_saturation, a.saturation_tsv)
        out_rows.append(summarise("ALL", meta, rows, a, researched))
    else:
        sys.exit("give --chunk-stats or --orf-saturation")
    cols = list(out_rows[-1].keys())
    K = a.max_seqs
    with open(a.out + ".tmp", "w") as fh:
        fh.write(f"# dataset={a.dataset} K={K} acc_frac={a.acc_frac} rank_frac={a.rank_frac} n_targets={a.n_targets}\n")
        fh.write("# rule (search_tools.py:131-140): saturated <=> n_pref>=K and (n_acc>=acc_frac*K or max_rank_acc>rank_frac*K)\n")
        fh.write("# NOTE: for NOT-saturated ORFs, n_acc < acc_frac*K and max_rank_acc <= rank_frac*K hold BY CONSTRUCTION of\n")
        fh.write("#   the rule: 'max rank among non-re-searched ORFs < 0.5K' is a property of the rule, NOT evidence that no hit\n")
        fh.write("#   beyond rank K was lost. Only an uncapped re-search measures that (saturation_uncapped_check.sh).\n")
        fh.write("# near-boundary band (not saturated, prefilter full): 0.25K <= n_acc < 0.5K or 0.25K < max_rank_acc <= 0.5K\n")
        fh.write("# n_orfs_hitless = ORFs searched without any accepted alignment (E<=1e-3); n_not_sat_* count ORFs with >=1 hit\n")
        fh.write("\t".join(cols) + "\n")
        for r in out_rows:
            fh.write("\t".join(str(r.get(c, "")) for c in cols) + "\n")
    os.replace(a.out + ".tmp", a.out)
    print("\t".join(f"{c}={out_rows[-1][c]}" for c in cols), file=sys.stderr)


if __name__ == "__main__":
    main()
