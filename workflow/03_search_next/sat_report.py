#!/usr/bin/env python3
"""Report of the uncapped saturation check (run by saturation_uncapped_check.sh --stage report).

Reads <outdir>/{sample.tsv, per_orf.tsv, lost_hsps_orf.tsv, lost_hsps.raw.tsv, rank_pref*} and writes
  <outdir>/check_per_stratum.tsv  per stratum + population-weighted totals (not-saturated strata)
  <outdir>/lost_hsps.tsv          every lost HSP: ORF-level + contig coordinates, anchor flags, prefilter
                                  rank (CPU ungapped, uncapped), overlap with production loci, family
  <outdir>/sample_status.tsv      the sample with stratum, weight and done/lost flags
(and copies with --results-prefix, e.g. results/loci_validation/saturation_).

Anchor rules (04_loci defaults): E <= 1e-10 & pident >= 30 & alnlen >= 50 ('E rule');
bit-score rules: bits >= 60 / 68 / 75 & pident >= 30 & alnlen >= 50 (no E condition).
Upper bounds: one-sided 95 % Clopper-Pearson for the fraction of ORFs (per stratum) losing >= 1 anchor.
Population-weighted totals: sum_h N_h * x_h / n_h; conservative bound: sum_h N_h * UB_h.
"""
import argparse
import gzip
import os
import shutil
import sys
from collections import defaultdict

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from mmdb import MMseqsDB  # noqa: E402

RULES = [("E", None), ("bits60", 60), ("bits68", 68), ("bits75", 75)]


def cp_upper(x, n, conf=0.95):
    if n == 0:
        return float("nan")
    if x >= n:
        return 1.0
    try:
        from scipy.stats import beta
        return float(beta.ppf(conf, x + 1, n - x))
    except Exception:  # bisection on the binomial cdf
        from math import comb
        lo, hi = 0.0, 1.0
        for _ in range(100):
            p = (lo + hi) / 2
            cdf = sum(comb(n, i) * p ** i * (1 - p) ** (n - i) for i in range(x + 1))
            if cdf > 1 - conf:
                lo = p
            else:
                hi = p
        return hi


def is_anchor(rule, ev, bits, pid, alnlen):
    base = pid >= 30 and alnlen >= 50
    if rule[1] is None:
        return base and ev <= 1e-10
    return base and bits >= rule[1]


def read_tsv(p):
    op = gzip.open if p.endswith(".gz") else open
    with op(p, "rt") as fh:
        h = fh.readline().rstrip("\n").split("\t")
        return [dict(zip(h, l.rstrip("\n").split("\t"))) for l in fh if l.strip()]


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--outdir", required=True)
    ap.add_argument("--target-db", required=True)
    ap.add_argument("--loci", default="")
    ap.add_argument("--metadata", default="")
    ap.add_argument("--results-prefix", default="")
    a = ap.parse_args()
    O = a.outdir
    repo = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
    meta_path = a.metadata or os.path.join(repo, "data/library/library_metadata.tsv.gz")
    sample = read_tsv(os.path.join(O, "sample.tsv"))
    per = {int(r["orf_key"]): r for r in read_tsv(os.path.join(O, "per_orf.tsv"))}
    lost = read_tsv(os.path.join(O, "lost_hsps_orf.tsv"))
    raw = read_tsv(os.path.join(O, "lost_hsps.raw.tsv")) if os.path.exists(os.path.join(O, "lost_hsps.raw.tsv")) else []
    acc = {}
    for line in open(a.target_db + ".lookup"):
        k, ac = line.split("\t")[:2]
        acc[int(k)] = ac
    fam = {}
    with gzip.open(meta_path, "rt") as fh:
        h = fh.readline().rstrip("\n").split("\t")
        ia, ifam = h.index("accession"), h.index("primary_family")
        for line in fh:
            f = line.rstrip("\n").split("\t")
            fam[f[ia]] = f[ifam]
    # contig-level rows of lost HSPs, keyed by (accession, tstart, tend) 1-based
    raw_by = defaultdict(list)
    for r in raw:
        raw_by[(r["target"], int(r["tstart"]), int(r["tend"]))].append(r)
    # prefilter ranks (CPU ungapped prefilter, max-seqs = library size)
    ranks = {}
    rp = os.path.join(O, "rank_pref")
    if os.path.exists(rp + ".index"):
        db = MMseqsDB(rp)
        for k in db.keys():
            ranks[k] = {int(l.split("\t", 1)[0]): i + 1 for i, l in enumerate(db.lines(k))}
            ranks[k]["__n__"] = len(db.lines(k))
        db.close()
    loci = read_tsv(a.loci) if a.loci and os.path.exists(a.loci) else []
    loci_by_contig = defaultdict(list)
    for L in loci:
        loci_by_contig[L["contig"]].append(L)

    out_lost = []
    for r in lost:
        k, t = int(r["orf_key"]), int(r["target_key"])
        ac = acc.get(t, str(t))
        ev, bits, pid, al = float(r["evalue"]), float(r["bits"]), 100 * float(r["seqid"]), int(r["alnlen"])
        cand = raw_by.get((ac, int(r["tstart"]) + 1, int(r["tend"]) + 1), [])
        c = cand[0] if cand else {}
        row = {"orf_key": k, "stratum": r["stratum"], "weight": r["weight"], "target_key": t, "target": ac,
               "target_family": fam.get(ac, ""), "evalue": r["evalue"], "bits": r["bits"], "pident": f"{pid:.1f}",
               "alnlen": al, "orf_qstart": r["qstart"], "orf_qend": r["qend"], "orf_len": r["qlen"],
               "tstart": int(r["tstart"]) + 1, "tend": int(r["tend"]) + 1, "tlen": r["tlen"]}
        for name, thr in RULES:
            row[f"anchor_{name}"] = int(is_anchor((name, thr), ev, bits, pid, al))
        rk = ranks.get(k, {})
        row["cpu_ungapped_rank"] = rk.get(t, "NA" if not rk else "not_in_list")
        row["cpu_ungapped_list_len"] = rk.get("__n__", "NA")
        row["contig"] = c.get("query", "")
        row["gstart"] = row["gend"] = row["strand"] = ""
        if c:
            qs, qe = int(c["qstart"]), int(c["qend"])
            row["gstart"], row["gend"], row["strand"] = min(qs, qe), max(qs, qe), "+" if qs <= qe else "-"
        row["overlapping_loci"] = row["overlapping_loci_same_strand"] = row["new_family_for_locus"] = ""
        if c and loci:
            ov = [L for L in loci_by_contig.get(c["query"], [])
                  if int(L["start"]) <= row["gend"] and int(L["end"]) >= row["gstart"]]
            ovs = [L for L in ov if L["strand"] == row["strand"]]
            row["overlapping_loci"] = ",".join(L["locus_id"] for L in ov) or "none"
            row["overlapping_loci_same_strand"] = ",".join(L["locus_id"] for L in ovs) or "none"
            if ovs:
                fams = set()
                for L in ovs:
                    fams |= {x.split(":")[0] for x in L["family_distribution_all"].split(";") if x}
                f = row["target_family"]
                row["new_family_for_locus"] = int(bool(f) and f not in fams)
        out_lost.append(row)
    cols_l = list(out_lost[0].keys()) if out_lost else ["orf_key", "stratum", "weight", "target", "evalue", "bits"]
    with open(os.path.join(O, "lost_hsps.tsv"), "w") as fh:
        fh.write("\t".join(cols_l) + "\n")
        for r in out_lost:
            fh.write("\t".join(str(r[c]) for c in cols_l) + "\n")

    # per stratum
    by_orf_lost = defaultdict(list)
    for r in out_lost:
        by_orf_lost[r["orf_key"]].append(r)
    strata = []
    for s in sample:
        if s["stratum"] not in strata:
            strata.append(s["stratum"])
    rows = []
    tot = defaultdict(float)
    for st in strata:
        ss = [s for s in sample if s["stratum"] == st]
        N = int(ss[0]["N_population"])
        done = [int(s["orf_key"]) for s in ss if int(s["orf_key"]) in per]
        n = len(done)
        r = {"stratum": st, "N_population": N, "n_sampled": len(ss), "n_done": n,
             "residues_done": sum(int(s["orf_len_aa"]) for s in ss if int(s["orf_key"]) in per),
             "pass1_hsps": sum(int(per[k]["n_pass1"]) for k in done),
             "uncapped_hsps": sum(int(per[k]["n_uncapped"]) for k in done),
             "pass1_rows_not_reproduced": sum(int(per[k]["pass1_rows_not_reproduced"]) for k in done),
             "orfs_with_hit_uncapped": sum(1 for k in done if int(per[k]["n_uncapped"]) > 0),
             "orfs_lost_any": sum(1 for k in done if int(per[k]["n_lost"]) > 0),
             "lost_hsps": sum(int(per[k]["n_lost"]) for k in done)}
        L = [x for k in done for x in by_orf_lost.get(k, [])]
        r["best_lost_evalue"] = min((float(x["evalue"]) for x in L), default="")
        r["best_lost_bits"] = max((float(x["bits"]) for x in L), default="")
        rk = [x["cpu_ungapped_rank"] for x in L if isinstance(x["cpu_ungapped_rank"], int)]
        r["lost_rank_min"] = min(rk, default="")
        r["lost_rank_median"] = sorted(rk)[len(rk) // 2] if rk else ""
        for name, _ in RULES:
            xo = sum(1 for k in done if any(x[f"anchor_{name}"] for x in by_orf_lost.get(k, [])))
            r[f"orfs_lost_anchor_{name}"] = xo
            r[f"lost_anchor_hsps_{name}"] = sum(x[f"anchor_{name}"] for x in L)
            r[f"ub95_frac_orfs_lost_anchor_{name}"] = f"{cp_upper(xo, n):.4g}" if n else ""
            if st != "saturated" and n:
                tot[f"est_orfs_lost_anchor_{name}"] += N * xo / n
                tot[f"ub95_orfs_lost_anchor_{name}"] += N * cp_upper(xo, n)
        if st != "saturated" and n:
            tot["N"] += N
            tot["n"] += n
            tot["est_orfs_lost_any"] += N * r["orfs_lost_any"] / n
            tot["est_lost_hsps"] += N * r["lost_hsps"] / n
            tot["pass1_rows_not_reproduced"] += r["pass1_rows_not_reproduced"]
            for k in ("orfs_lost_any", "lost_hsps"):
                tot["raw_" + k] += r[k]
            for name, _ in RULES:
                tot["raw_orfs_" + name] += r[f"orfs_lost_anchor_{name}"]
                tot["raw_hsps_" + name] += r[f"lost_anchor_hsps_{name}"]
        if st == "saturated":
            r["note"] = "positive control (re-searched in production pass 2): lost_* = gained by uncapped vs pass 1"
        elif st == "hitless":
            r["note"] = "hit-less in pass 1; orfs_with_hit_uncapped must be 0"
        else:
            r["note"] = ""
        rows.append(r)
    allr = {"stratum": "ALL_NOT_SATURATED_weighted", "N_population": int(tot["N"]), "n_sampled": "",
            "n_done": int(tot["n"]), "pass1_rows_not_reproduced": int(tot["pass1_rows_not_reproduced"]),
            "orfs_lost_any": f"{int(tot['raw_orfs_lost_any'])} (est. population {tot['est_orfs_lost_any']:.1f})",
            "lost_hsps": f"{int(tot['raw_lost_hsps'])} (est. population {tot['est_lost_hsps']:.1f})",
            "note": "population-weighted over not-saturated strata; ub95 = sum_h N_h*UB_h / N (conservative)"}
    for name, _ in RULES:
        allr[f"orfs_lost_anchor_{name}"] = f"{int(tot['raw_orfs_' + name])} (est. population {tot['est_orfs_lost_anchor_' + name]:.1f})"
        allr[f"lost_anchor_hsps_{name}"] = int(tot["raw_hsps_" + name])
        if tot["N"]:
            allr[f"ub95_frac_orfs_lost_anchor_{name}"] = f"{tot['ub95_orfs_lost_anchor_' + name] / tot['N']:.4g}"
    rows.append(allr)
    cols = list(rows[0].keys())
    with open(os.path.join(O, "check_per_stratum.tsv"), "w") as fh:
        fh.write("\t".join(cols) + "\n")
        for r in rows:
            fh.write("\t".join(str(r.get(c, "")) for c in cols) + "\n")
    with open(os.path.join(O, "sample_status.tsv"), "w") as fh:
        h = list(sample[0].keys()) + ["done", "n_pass1", "n_uncapped", "n_lost"]
        fh.write("\t".join(h) + "\n")
        for s in sample:
            k = int(s["orf_key"])
            p = per.get(k)
            fh.write("\t".join(list(s.values()) + ([("1"), p["n_pass1"], p["n_uncapped"], p["n_lost"]] if p else ["0", "", "", ""])) + "\n")
    if a.results_prefix:
        for src, dst in (("check_per_stratum.tsv", "uncapped_check_tsol_wbps.tsv"), ("lost_hsps.tsv", "uncapped_lost_hsps.tsv"),
                         ("sample_status.tsv", "uncapped_sample.tsv")):
            shutil.copyfile(os.path.join(O, src), a.results_prefix + dst)
    for r in rows:
        print("\t".join(f"{c}={r.get(c, '')}" for c in ("stratum", "n_done", "orfs_lost_any", "lost_hsps",
                                                          "orfs_lost_anchor_E", "orfs_lost_anchor_bits60",
                                                          "ub95_frac_orfs_lost_anchor_E", "pass1_rows_not_reproduced")))


if __name__ == "__main__":
    main()
