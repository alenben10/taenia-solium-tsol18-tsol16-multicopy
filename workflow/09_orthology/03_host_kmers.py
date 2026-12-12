#!/usr/bin/env python3
"""Shared-peptide heuristic between T. solium proteins and host proteomes (task 3).

HEURISTIC, NOT AN EPITOPE PREDICTION. For every tsol_wbps protein and each host
(hsap, sscr) it reports
  * n_shared_8mers / n_shared_9mers: distinct query k-mers (standard residues only)
    that occur anywhere in the host proteome;
  * n_shared_9mers_complex: same, restricted to k-mers with >= 5 distinct residues
    (drops poly-Q / poly-S / simple repeats that are shared trivially);
  * longest_exact: length of the longest substring of the query found verbatim in the
    host proteome (>= 8 residues, else 0), the host protein carrying it, the peptide,
    and its number of distinct residues (low-complexity indicator).
Exact search: positions covered by runs of host-present 8-mers are candidate regions;
each candidate is resolved with a two-pointer scan using exact substring lookups in
the concatenated host proteome, so the reported length is exact, not a k-mer estimate.

Output: data/orthology/host_kmers.tsv (one row per tsol gene); with --shuffle the same for
composition-preserving shuffled T. solium proteins (null), data/orthology/host_kmers_shuffled_null.tsv.
"""
import bisect
import sys
from pathlib import Path

import numpy as np

REPO = Path(__file__).resolve().parents[2]
AA = "ACDEFGHIKLMNPQRSTVWY"
LUT = np.full(256, -1, dtype=np.int64)
for i, a in enumerate(AA):
    LUT[ord(a)] = i


def read_fasta(path):
    name, seq = None, []
    for line in open(path):
        line = line.rstrip("\n")
        if line.startswith(">"):
            if name is not None:
                yield name, "".join(seq)
            name, seq = line[1:].split()[0], []
        else:
            seq.append(line.strip())
    if name is not None:
        yield name, "".join(seq)


def kmer_codes(seq, k):
    """codes for each window of seq (len-k+1), -1 where a non-standard residue occurs"""
    a = LUT[np.frombuffer(seq.encode(), dtype=np.uint8)]
    if len(a) < k:
        return np.empty(0, dtype=np.int64)
    w = np.lib.stride_tricks.sliding_window_view(a, k)
    bad = (w < 0).any(axis=1)
    pw = 20 ** np.arange(k - 1, -1, -1, dtype=np.int64)
    codes = (np.where(w < 0, 0, w) * pw).sum(axis=1)
    codes[bad] = -1
    return codes


def member(codes, sorted_set):
    """vectorised membership of codes in a sorted unique int64 array"""
    if len(codes) == 0:
        return np.zeros(0, bool)
    idx = np.searchsorted(sorted_set, codes)
    idx[idx >= len(sorted_set)] = len(sorted_set) - 1
    return (sorted_set[idx] == codes) & (codes >= 0)


def host_index(tag):
    names, seqs = [], []
    for n, s in read_fasta(REPO / f"data/orthology/of_input/{tag}.fa"):
        names.append(n)
        seqs.append(s)
    text = "#".join(seqs)
    offsets, o = [], 0
    for s in seqs:
        offsets.append(o)
        o += len(s) + 1
    sets = {}
    for k in (8, 9):
        c = kmer_codes(text, k)
        sets[k] = np.unique(c[c >= 0])
    return names, text, offsets, sets


def longest_exact(q, present8, text):
    """exact longest common substring (>=8) of q with text, using 8-mer presence runs"""
    best, best_pos = 0, -1
    n = len(present8)
    i = 0
    while i < n:
        if not present8[i]:
            i += 1
            continue
        j = i
        while j + 1 < n and present8[j + 1]:
            j += 1
        a, end = i, j + 8          # candidate region q[a:end]
        if end - a > best:
            lo, hi = a, a + 8       # q[lo:hi] known/assumed present; extend
            while hi <= end and lo < end:
                if hi - lo < 8:
                    hi = lo + 8
                    if hi > end:
                        break
                if text.find(q[lo:hi]) >= 0:
                    if hi - lo > best:
                        best, best_pos = hi - lo, lo
                    hi += 1
                else:
                    lo += 1
        i = j + 1
    return best, best_pos


def main():
    tsol = list(read_fasta(REPO / "data/orthology/of_input/tsol_wbps.fa"))
    shuffled = "--shuffle" in sys.argv
    if shuffled:
        # null model: each T. solium protein with its residues shuffled (composition kept)
        import random
        rng = random.Random(20261211)
        tsol = [(n, "".join(rng.sample(q, len(q)))) for n, q in tsol]
    res = {n.split("|", 1)[1]: {} for n, _ in tsol}
    for host in ("hsap", "sscr"):
        names, text, offsets, sets = host_index(host)
        print(host, "index", {k: len(v) for k, v in sets.items()}, file=sys.stderr)
        for qi, (n, q) in enumerate(tsol):
            g = n.split("|", 1)[1]
            r = res[g]
            c8, c9 = kmer_codes(q, 8), kmer_codes(q, 9)
            p8 = member(c8, sets[8])
            p9 = member(c9, sets[9])
            r[f"{host}_n_shared_8mers"] = len(np.unique(c8[p8]))
            r[f"{host}_n_shared_9mers"] = len(np.unique(c9[p9]))
            cx = 0
            for code in np.unique(c9[p9]):
                digits = set()
                x = int(code)
                for _ in range(9):
                    digits.add(x % 20)
                    x //= 20
                if len(digits) >= 5:
                    cx += 1
            r[f"{host}_n_shared_9mers_complex"] = cx
            L, pos = longest_exact(q, p8, text) if p8.any() else (0, -1)
            r[f"{host}_longest_exact"] = L
            if L:
                pep = q[pos:pos + L]
                hit = text.find(pep)
                hp = names[bisect.bisect_right(offsets, hit) - 1]
                r[f"{host}_longest_exact_peptide"] = pep
                r[f"{host}_longest_exact_host_protein"] = hp.split("|", 1)[1]
                r[f"{host}_longest_exact_n_distinct_aa"] = len(set(pep))
            else:
                r[f"{host}_longest_exact_peptide"] = ""
                r[f"{host}_longest_exact_host_protein"] = ""
                r[f"{host}_longest_exact_n_distinct_aa"] = 0
            if qi % 2000 == 0:
                print(host, qi, file=sys.stderr)
    cols = []
    for host in ("hsap", "sscr"):
        cols += [f"{host}_n_shared_8mers", f"{host}_n_shared_9mers", f"{host}_n_shared_9mers_complex",
                 f"{host}_longest_exact", f"{host}_longest_exact_peptide",
                 f"{host}_longest_exact_host_protein", f"{host}_longest_exact_n_distinct_aa"]
    outname = "host_kmers_shuffled_null.tsv" if shuffled else "host_kmers.tsv"
    with open(REPO / "data/orthology" / outname, "w") as fh:
        fh.write("gene_id\t" + "\t".join(cols) + "\n")
        for g, r in res.items():
            fh.write(g + "\t" + "\t".join(str(r[c]) for c in cols) + "\n")


if __name__ == "__main__":
    main()
