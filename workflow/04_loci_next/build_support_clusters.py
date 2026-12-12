#!/usr/bin/env python3
"""Support clusters: a 50 % identity / 0.8 coverage grouping of ALL c50 representatives, including the
15,269 protected (Platyhelminthes + route-C control) sequences that 02_library/05_cluster.py keeps as
singletons. Used ONLY for counting independent support in 04_loci_next (n_nonself_clusters, cluster-level
family vote); the search library itself is unchanged.

Definition (same identity/coverage semantics as workflow/02_library/05_cluster.py: --min-seq-id 0.5
-c 0.8 --cov-mode 0, i.e. the alignment covers >= 80 % of both sequences, seq-id over the alignment):
  * every unprotected c50 representative is its own support cluster (already a 50 % cluster);
  * step A (assign): each protected sequence is searched against the unprotected representatives
    (mmseqs search -s 4, the sensitivity of `mmseqs cluster`); if any representative passes the
    identity/coverage criteria the protected sequence joins the cluster of the best-scoring one
    (as --cluster-reassign would do);
  * step B (cluster): the protected sequences not assigned in A are clustered among themselves with
    `mmseqs cluster --min-seq-id 0.5 -c 0.8 --cov-mode 0 --cluster-mode 0 --cluster-reassign 1`.
Approximation (stated): a protected sequence joins an existing unprotected cluster through its
representative only (as in hierarchical clustering); clusters are not re-centred.

  python workflow/04_loci_next/build_support_clusters.py --outdir data/search_validation/support_clusters \
      [--threads 1] [--sample 500]     # --sample: timing test on N protected sequences only

Outputs (outdir): support_clusters.tsv.gz (accession, support_cluster, is_protected, taxon_group,
assigned_by), build.log (commands, timings), and with --stats results/loci_validation/support_cluster_stats.tsv.
"""
from __future__ import annotations

import argparse
import gzip
import json
import os
import shutil
import subprocess
import sys
import time
from collections import Counter
from pathlib import Path

import pandas as pd

REPO = Path(__file__).resolve().parents[2]


def read_fasta(path):
    op = gzip.open if str(path).endswith(".gz") else open
    with op(path, "rt") as fh:
        h, seq = None, []
        for line in fh:
            if line.startswith(">"):
                if h is not None:
                    yield h, "".join(seq)
                h, seq = line[1:].split(None, 1)[0], []
            else:
                seq.append(line.strip())
        if h is not None:
            yield h, "".join(seq)


def run(cmd, log):
    t0 = time.time()
    log.write("$ " + " ".join(map(str, cmd)) + "\n")
    log.flush()
    subprocess.run(["nice", "-n", "10"] + list(map(str, cmd)), check=True, stdout=log, stderr=subprocess.STDOUT)
    log.write(f"# {time.time() - t0:.1f} s\n")
    log.flush()


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--c50-fasta", default=str(REPO / "data/library/clusters/library_c50.fasta.gz"))
    ap.add_argument("--members", default=str(REPO / "data/library/clusters/library_c50_members.tsv.gz"))
    ap.add_argument("--metadata", default=str(REPO / "data/library/library_metadata.tsv.gz"))
    ap.add_argument("--mmseqs", default=os.environ.get("ADHESOME_TOOL_MMSEQS") or shutil.which("mmseqs") or "mmseqs")
    ap.add_argument("--threads", type=int, default=1)
    ap.add_argument("--sensitivity", type=float, default=4.0)
    ap.add_argument("--min-seq-id", type=float, default=0.5)
    ap.add_argument("--coverage", type=float, default=0.8)
    ap.add_argument("--outdir", required=True)
    ap.add_argument("--sample", type=int, default=0, help="timing test: only the first N protected sequences")
    ap.add_argument("--stats", help="write cluster statistics TSV here")
    ap.add_argument("--keep-work", action="store_true")
    a = ap.parse_args(argv)
    out = Path(a.outdir)
    out.mkdir(parents=True, exist_ok=True)
    work = out / ("work_sample" if a.sample else "work")
    if work.exists():
        shutil.rmtree(work)
    work.mkdir()
    log = open(out / ("build_sample.log" if a.sample else "build.log"), "w")
    t_start = time.time()
    ver = subprocess.run([a.mmseqs, "version"], capture_output=True, text=True).stdout.strip()
    log.write(f"# mmseqs {a.mmseqs} version {ver}; threads {a.threads}; -s {a.sensitivity}; "
              f"--min-seq-id {a.min_seq_id} -c {a.coverage} --cov-mode 0\n")

    mem = pd.read_csv(a.members, sep="\t", usecols=["rep_accession", "rep_protected"], dtype=str).drop_duplicates("rep_accession")
    protected = set(mem.rep_accession[mem.rep_protected == "true"])
    prot_list = sorted(protected)
    if a.sample:
        prot_list = prot_list[:a.sample]
    prot_set = set(prot_list)
    pfa, ufa = work / "protected.fasta", work / "unprotected_reps.fasta"
    n_u = 0
    all_reps = []
    with open(pfa, "w") as fp, open(ufa, "w") as fu:
        for acc, s in read_fasta(a.c50_fasta):
            all_reps.append(acc)
            if acc in protected:
                if acc in prot_set:
                    fp.write(f">{acc}\n{s}\n")
            else:
                fu.write(f">{acc}\n{s}\n")
                n_u += 1
    log.write(f"# c50 reps {len(all_reps)}; protected {len(protected)} (used {len(prot_list)}); unprotected {n_u}\n")
    mm = a.mmseqs
    run([mm, "createdb", pfa, work / "pdb", "--dbtype", "1", "-v", "1"], log)
    run([mm, "createdb", ufa, work / "udb", "--dbtype", "1", "-v", "1"], log)
    t_a = time.time()
    run([mm, "search", work / "pdb", work / "udb", work / "aln", work / "tmp", "-s", a.sensitivity,
         "--min-seq-id", a.min_seq_id, "-c", a.coverage, "--cov-mode", 0, "--threads", a.threads, "-v", "1"], log)
    run([mm, "convertalis", work / "pdb", work / "udb", work / "aln", work / "aln.tsv",
         "--format-output", "query,target,fident,alnlen,qcov,tcov,bits,evalue", "--threads", a.threads, "-v", "1"], log)
    t_a = time.time() - t_a
    aln = pd.read_csv(work / "aln.tsv", sep="\t", header=None,
                      names=["query", "target", "fident", "alnlen", "qcov", "tcov", "bits", "evalue"])
    ok = aln[(aln.fident >= a.min_seq_id) & (aln.qcov >= a.coverage) & (aln.tcov >= a.coverage)]
    best = ok.sort_values(["query", "bits"], ascending=[True, False]).drop_duplicates("query")
    assign = dict(zip(best["query"], best["target"]))
    rest = [p for p in prot_list if p not in assign]
    log.write(f"# step A: {len(assign)} of {len(prot_list)} protected assigned to an unprotected cluster ({t_a:.0f} s)\n")
    t_b = time.time()
    with open(work / "rest.fasta", "w") as fo:
        for acc, s in read_fasta(pfa):
            if acc not in assign:
                fo.write(f">{acc}\n{s}\n")
    clu_of = {}
    if rest:
        run([mm, "createdb", work / "rest.fasta", work / "rdb", "--dbtype", "1", "-v", "1"], log)
        run([mm, "cluster", work / "rdb", work / "rclu", work / "tmp2", "--min-seq-id", a.min_seq_id, "-c", a.coverage,
             "--cov-mode", 0, "--cluster-mode", 0, "--cluster-reassign", 1, "--threads", a.threads, "-v", "1"], log)
        run([mm, "createtsv", work / "rdb", work / "rdb", work / "rclu", work / "rclu.tsv", "--threads", a.threads, "-v", "1"], log)
        for line in open(work / "rclu.tsv"):
            rep, m = line.split()
            clu_of[m] = rep
    t_b = time.time() - t_b
    log.write(f"# step B: {len(rest)} protected clustered among themselves -> {len(set(clu_of.values()))} clusters ({t_b:.0f} s)\n")

    md = pd.read_csv(a.metadata, sep="\t", usecols=["accession", "taxon_group"], dtype=str).set_index("accession").taxon_group
    rows = []
    reps = all_reps if not a.sample else [r for r in all_reps if r not in protected or r in prot_set]
    for acc in reps:
        if acc in protected:
            if acc in assign:
                rows.append((acc, assign[acc], True, "A_joined_unprotected_rep"))
            else:
                c = clu_of.get(acc, acc)
                rows.append((acc, "P:" + c, True, "B_member_of_protected_cluster" if c != acc else "B_protected_cluster_rep"))
        else:
            rows.append((acc, acc, False, "unprotected_rep"))
    df = pd.DataFrame(rows, columns=["accession", "support_cluster", "is_protected", "assigned_by"])
    df["taxon_group"] = df.accession.map(md).fillna("NA")
    df.to_csv(out / ("support_clusters_sample.tsv.gz" if a.sample else "support_clusters.tsv.gz"), sep="\t",
              index=False, compression="gzip")
    wall = time.time() - t_start
    log.write(f"# total wall {wall:.0f} s\n")
    stats = {"protected_total": len(prot_list), "protected_joined_unprotected_cluster": len(assign),
             "protected_clustered_among_themselves": len(rest),
             "protected_still_singleton": int(sum(1 for p in rest if p not in clu_of or
                                                  sum(1 for v in clu_of.values() if v == clu_of[p]) == 1)),
             "wall_seconds": round(wall), "step_A_seconds": round(t_a), "step_B_seconds": round(t_b),
             "threads": a.threads, "sensitivity": a.sensitivity}
    pr = df[df.is_protected]
    size = df.groupby("support_cluster").size()
    pr_size = pr.support_cluster.map(size)
    stats["protected_still_singleton"] = int((pr_size == 1).sum())
    stats["protected_no_longer_singleton"] = int((pr_size > 1).sum())
    stats["support_clusters_total"] = int(df.support_cluster.nunique())
    stats["support_clusters_containing_protected"] = int(pr.support_cluster.nunique())
    stats["c50_representatives"] = int(len(df))
    log.write(json.dumps(stats) + "\n")
    if a.stats:
        rows = [("all", k, v) for k, v in stats.items()]
        # size distribution of clusters that contain >= 1 protected sequence
        ps = size[size.index.isin(set(pr.support_cluster))]
        for lo, hi in [(1, 1), (2, 2), (3, 5), (6, 10), (11, 50), (51, 10**9)]:
            rows.append(("cluster_size_dist_protected_clusters", f"size_{lo}-{hi if hi < 10**9 else 'inf'}",
                         int(((ps >= lo) & (ps <= hi)).sum())))
        rows.append(("cluster_size_dist_protected_clusters", "max_size", int(ps.max()) if len(ps) else 0))
        for tg, g in pr.groupby("taxon_group"):
            rows.append((f"protected_taxon={tg}", "n", int(len(g))))
            rows.append((f"protected_taxon={tg}", "no_longer_singleton", int((g.support_cluster.map(size) > 1).sum())))
            rows.append((f"protected_taxon={tg}", "n_support_clusters", int(g.support_cluster.nunique())))
        for k, v in Counter(pr.assigned_by).items():
            rows.append(("protected_assigned_by", k, v))
        Path(a.stats).parent.mkdir(parents=True, exist_ok=True)
        st = pd.DataFrame(rows, columns=["section", "metric", "value"])
        st["value"] = pd.to_numeric(st["value"], errors="coerce").astype("Int64")
        st.to_csv(a.stats, sep="\t", index=False)
    if not a.keep_work:
        shutil.rmtree(work, ignore_errors=True)
    print(json.dumps(stats))
    return 0


if __name__ == "__main__":
    sys.exit(main())
