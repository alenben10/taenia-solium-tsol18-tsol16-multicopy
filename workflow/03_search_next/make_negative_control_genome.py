#!/usr/bin/env python3
"""Negative-control genome for search + locus calling (reviewer point R3-09 / M5 item 4).

A seeded random set of contigs (mitochondrial contigs excluded) totalling >= --target-mb is drawn;
each sequence is REVERSED (not complemented): no real protein-coding sequence survives in any of the
six frames, but composition, low-complexity, tandem repeats and palindromic structure are kept, so
every locus called on it is a false positive. Optionally a dinucleotide-preserving shuffle
(Altschul-Erickson / Kandel et al. 1996 random Eulerian walk; seeded) of the same contigs is written.

  make_negative_control_genome.py --genome G.fa.gz --exclude mito.txt --pilot pilot_contigs.txt \
      --target-mb 10 --seed 20261211 --outdir O [--shuffle]

Writes in O: contigs.tsv (name, length, is_pilot, cumulative), forward.fna (same contigs, unchanged:
calibration), reversed.fna (names suffixed _rev), [dishuffled.fna (suffix _dsh)], summary.txt.
"""
import argparse
import gzip
import os
import random
from collections import defaultdict


def read_fasta(path):
    op = gzip.open if path.endswith(".gz") else open
    name, buf = None, []
    with op(path, "rt") as fh:
        for line in fh:
            if line.startswith(">"):
                if name is not None:
                    yield name, "".join(buf)
                name, buf = line[1:].split()[0], []
            else:
                buf.append(line.strip())
    if name is not None:
        yield name, "".join(buf)


def wrap(s, n=80):
    return "\n".join(s[i:i + n] for i in range(0, len(s), n))


def dinuc_shuffle(seq, rng):
    """Altschul-Erickson dinucleotide shuffle via a random Eulerian path (Kandel et al. 1996)."""
    if len(seq) < 3:
        return seq
    edges = defaultdict(list)
    for a, b in zip(seq, seq[1:]):
        edges[a].append(b)
    last = seq[-1]
    # random last-exit edge for every vertex except the final one, forming a tree rooted at `last`
    while True:
        lastedge = {}
        for v in edges:
            if v != last:
                lastedge[v] = rng.choice(edges[v])
        # check the last edges form a tree toward `last` (no cycles)
        ok = True
        for v in lastedge:
            seen, u = set(), v
            while u != last:
                if u in seen or u not in lastedge:
                    ok = False
                    break
                seen.add(u)
                u = lastedge[u]
            if not ok:
                break
        if ok:
            break
    lists = {}
    for v, outs in edges.items():
        outs = list(outs)
        if v in lastedge:
            outs.remove(lastedge[v])
            rng.shuffle(outs)
            outs.append(lastedge[v])
        else:
            rng.shuffle(outs)
        lists[v] = outs
    ptr = {v: 0 for v in lists}
    res = [seq[0]]
    v = seq[0]
    for _ in range(len(seq) - 1):
        nxt = lists[v][ptr[v]]
        ptr[v] += 1
        res.append(nxt)
        v = nxt
    return "".join(res)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--genome", required=True)
    ap.add_argument("--exclude", default="")
    ap.add_argument("--pilot", default="")
    ap.add_argument("--target-mb", type=float, default=10.0)
    ap.add_argument("--seed", type=int, default=20261211)
    ap.add_argument("--shuffle", action="store_true")
    ap.add_argument("--outdir", required=True)
    a = ap.parse_args()
    os.makedirs(a.outdir, exist_ok=True)
    excl = {l.split()[0] for l in open(a.exclude) if l.strip()} if a.exclude else set()
    pilot = {l.split()[0] for l in open(a.pilot) if l.strip()} if a.pilot else set()
    seqs = {n: s for n, s in read_fasta(a.genome) if n not in excl}
    names = sorted(seqs)
    rng = random.Random(a.seed)
    rng.shuffle(names)
    chosen, tot = [], 0
    for n in names:
        if tot >= a.target_mb * 1e6:
            break
        chosen.append(n)
        tot += len(seqs[n])
    with open(os.path.join(a.outdir, "contigs.tsv"), "w") as fh:
        fh.write("contig\tlength\tis_pilot\tcumulative_bp\n")
        c = 0
        for n in chosen:
            c += len(seqs[n])
            fh.write(f"{n}\t{len(seqs[n])}\t{int(n in pilot)}\t{c}\n")
    with open(os.path.join(a.outdir, "forward.fna"), "w") as ff, \
            open(os.path.join(a.outdir, "reversed.fna"), "w") as fr:
        for n in chosen:
            ff.write(f">{n}\n{wrap(seqs[n])}\n")
            fr.write(f">{n}_rev\n{wrap(seqs[n][::-1])}\n")
    if a.shuffle:
        srng = random.Random(a.seed + 1)
        with open(os.path.join(a.outdir, "dishuffled.fna"), "w") as fs:
            for n in chosen:
                fs.write(f">{n}_dsh\n{wrap(dinuc_shuffle(seqs[n].upper(), srng))}\n")
    n_pilot = sum(1 for n in chosen if n in pilot)
    with open(os.path.join(a.outdir, "summary.txt"), "w") as fh:
        fh.write(f"genome={a.genome}\nseed={a.seed}\ntarget_mb={a.target_mb}\nexcluded_mito={len(excl)}\n"
                 f"contigs_available={len(seqs)}\ncontigs_chosen={len(chosen)}\nbp_chosen={tot}\n"
                 f"pilot_contigs_chosen={n_pilot}\nreverse=reversed_not_complemented\nshuffle={int(a.shuffle)}\n")
    print(open(os.path.join(a.outdir, "summary.txt")).read())


if __name__ == "__main__":
    main()
