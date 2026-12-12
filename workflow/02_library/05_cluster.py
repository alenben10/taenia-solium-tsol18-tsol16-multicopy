#!/usr/bin/env python3
"""Step 5: redundancy reduction with MMseqs2 and plain MMseqs2 sequence DBs.

Starting point: library_nr100 (one representative per identical sequence; the
identical-sequence groups are in library_nr100_groups.tsv.gz).

Protected sequences = Platyhelminthes sequences and all route-C controls (an
identical-sequence group is protected if any member is). They are never
clustered: they are removed before clustering and added back as singleton
representatives at every level (90/70/50), so the closest flatworm homologue
and every control is always present in the search library, and no protected
sequence ever absorbs or is absorbed by another sequence.

The unprotected part is clustered hierarchically (UniRef-style):
nr100 -> 90% -> 70% -> 50%, each level clustering the representatives of the
previous level with `mmseqs cluster` (cascaded clustering: linclust pre-step +
prefilter/alignment), --min-seq-id L, -c 0.8 --cov-mode 0 (alignment must
cover >= 80% of BOTH the representative and the member), --cluster-reassign 1.

Outputs (data/library/clusters/, data/library/mmseqs/)
  library_c{90,70,50}.fasta.gz          representative sequences
  library_c{L}_members.tsv.gz            rep_accession -> member_accession (every
                                         main-library accession, incl. identical-
                                         sequence merges), with cluster sizes
  mmseqs/library_c{L}                    `mmseqs createdb` of the representatives
  mmseqs/self_set                        `mmseqs createdb` of the self set
"""
import argparse
import gzip
import json
import os
import shutil
import subprocess
import sys
from collections import defaultdict
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import libcommon as lc  # noqa: E402

LEVELS = [90, 70, 50]
CDIR = lc.DATA / "clusters"
MDIR = lc.DATA / "mmseqs"
COV = 0.8
COV_MODE = 0


def run(cmd, log_fh):
    lc.log("RUN", " ".join(map(str, cmd)))
    log_fh.write("$ " + " ".join(map(str, cmd)) + "\n")
    log_fh.flush()
    subprocess.run(list(map(str, cmd)), check=True, stdout=log_fh, stderr=subprocess.STDOUT)


def read_fasta(path):
    op = gzip.open if str(path).endswith(".gz") else open
    with op(path, "rt") as fh:
        h, seq = None, []
        for line in fh:
            if line.startswith(">"):
                if h is not None:
                    yield h, "".join(seq)
                h, seq = line[1:].rstrip("\n"), []
            else:
                seq.append(line.strip())
        if h is not None:
            yield h, "".join(seq)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--mmseqs", default=os.environ.get("MMSEQS", shutil.which("mmseqs") or os.environ.get("ADHESOME_TOOL_MMSEQS", "mmseqs")))
    ap.add_argument("--threads", type=int, default=16)
    ap.add_argument("--tmp", default=str(lc.DATA / "tmp_mmseqs"))
    args = ap.parse_args()
    mm = args.mmseqs
    CDIR.mkdir(parents=True, exist_ok=True)
    MDIR.mkdir(parents=True, exist_ok=True)
    work = Path(args.tmp)
    work.mkdir(parents=True, exist_ok=True)
    log_fh = open(lc.MANIFESTS / "library_mmseqs.log", "a")
    ver = subprocess.run([mm, "version"], capture_output=True, text=True).stdout.strip()
    log_fh.write(f"# mmseqs version {ver}  ({lc.utcnow()})\n")

    # identical-sequence groups
    protected = set()
    members100 = {}
    with gzip.open(lc.DATA / "library_nr100_groups.tsv.gz", "rt") as fh:
        next(fh)
        for line in fh:
            rep, _sha, prot, _n, mem = line.rstrip("\n").split("\t")
            members100[rep] = mem.split(";")
            if prot == "true":
                protected.add(rep)

    seqs = {}
    headers = {}
    unprot_fa = work / "unprotected_nr100.fasta"
    with open(unprot_fa, "w") as fo:
        for h, s in read_fasta(lc.DATA / "library_nr100.fasta.gz"):
            acc = h.split(None, 1)[0]
            headers[acc] = h
            seqs[acc] = s
            if acc not in protected:
                fo.write(f">{acc}\n{s}\n")
    assert set(seqs) == set(members100)
    lc.log(f"nr100: {len(seqs)} sequences, {len(protected)} protected")

    # hierarchical clustering of the unprotected part
    current_fa = unprot_fa
    parent = {}  # level -> {member_rep_prev_level: rep_this_level}
    for L in LEVELS:
        db = work / f"in{L}"
        clu = work / f"clu{L}"
        for p in work.glob(f"in{L}*"):
            p.unlink()
        for p in work.glob(f"clu{L}*"):
            p.unlink()
        run([mm, "createdb", current_fa, db, "--dbtype", "1"], log_fh)
        run([mm, "cluster", db, clu, work / f"tmp{L}", "--min-seq-id", L / 100, "-c", COV,
             "--cov-mode", COV_MODE, "--cluster-mode", 0, "--cluster-reassign", 1,
             "--threads", args.threads], log_fh)
        tsv = work / f"clu{L}.tsv"
        run([mm, "createtsv", db, db, clu, tsv, "--threads", args.threads], log_fh)
        m = {}
        with open(tsv) as fh:
            for line in fh:
                rep, mem = line.split()
                m[mem] = rep
        parent[L] = m
        reps = sorted(set(m.values()))
        nxt = work / f"reps{L}.fasta"
        with open(nxt, "w") as fo:
            for r in reps:
                fo.write(f">{r}\n{seqs[r]}\n")
        lc.log(f"level {L}: {len(m)} -> {len(reps)} unprotected representatives")
        current_fa = nxt
        shutil.rmtree(work / f"tmp{L}", ignore_errors=True)

    # compose memberships: nr100 rep -> rep at each level
    summary = {}
    rep_at = {r: r for r in seqs}  # protected stay themselves
    for L in LEVELS:
        for r in seqs:
            if r in protected:
                continue
            rep_at[r] = parent[L][rep_at[r]]
        clusters = defaultdict(list)
        for r in seqs:
            clusters[rep_at[r]].append(r)
        out_fa = CDIR / f"library_c{L}.fasta.gz"
        n_res = 0
        with gzip.open(out_fa, "wt") as fo:
            for rep in sorted(clusters):
                s = seqs[rep]
                n_res += len(s)
                fo.write(f">{headers[rep]}\n" + "\n".join(s[i:i + 60] for i in range(0, len(s), 60)) + "\n")
        with gzip.open(CDIR / f"library_c{L}_members.tsv.gz", "wt") as fo:
            fo.write("rep_accession\trep_protected\tcluster_n_unique_seqs\tcluster_n_accessions\t"
                     "member_accession\tmember_nr100_rep\n")
            for rep in sorted(clusters):
                mem100 = clusters[rep]
                accs = [(r100, a) for r100 in mem100 for a in members100[r100]]
                for r100, a in accs:
                    fo.write(f"{rep}\t{'true' if rep in protected else 'false'}\t{len(mem100)}\t{len(accs)}\t{a}\t{r100}\n")
        summary[L] = {"representatives": len(clusters), "residues": n_res,
                      "protected_singletons": len(protected),
                      "largest_cluster_unique_seqs": max(len(v) for v in clusters.values())}
        # sanity: protected reps are singletons
        for p in protected:
            assert clusters[p] == [p], p
        # plain MMseqs2 sequence DB of the representatives
        tmpfa = work / f"c{L}.fasta"
        with open(tmpfa, "w") as fo:
            for rep in sorted(clusters):
                fo.write(f">{headers[rep]}\n{seqs[rep]}\n")
        for p in MDIR.glob(f"library_c{L}*"):
            p.unlink()
        run([mm, "createdb", tmpfa, MDIR / f"library_c{L}", "--dbtype", "1"], log_fh)
        tmpfa.unlink()
        lc.log(f"c{L}: {summary[L]}")

    for p in MDIR.glob("self_set*"):
        p.unlink()
    run([mm, "createdb", lc.DATA / "self_set.fasta", MDIR / "self_set", "--dbtype", "1"], log_fh)
    summary["nr100"] = {"unique_sequences": len(seqs), "residues": sum(map(len, seqs.values())),
                        "protected": len(protected)}
    summary["params"] = {"tool": "mmseqs cluster (cascaded)", "mmseqs_version": ver, "min_seq_id": LEVELS,
                         "coverage": COV, "cov_mode": COV_MODE, "cluster_mode": 0, "cluster_reassign": 1,
                         "hierarchical": "nr100->90->70->50 (each level clusters previous representatives)",
                         "protected": "Platyhelminthes + route C controls kept as singleton representatives"}
    (lc.MANIFESTS / "library_cluster_stats.json").write_text(json.dumps(summary, indent=2) + "\n")
    shutil.rmtree(work, ignore_errors=True)
    lc.log("done")


if __name__ == "__main__":
    main()
