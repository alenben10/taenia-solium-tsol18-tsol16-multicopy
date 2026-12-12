#!/usr/bin/env python3
"""Seeded random sample (fraction f) of a protein library FASTA, with a nested order.

  sample_library.py <library.fasta[.gz]> <fraction> <seed> <outdir>

Writes outdir/sample.fasta (records in library order) and outdir/sample_order.tsv
(accession, length, order 1..n in a random permutation: the first round(n*g/f) records form a nested
sub-sample of fraction g < f, used to check how false hits/loci scale with library size).
"""
import gzip
import os
import random
import sys


def main():
    fa, frac, seed, out = sys.argv[1], float(sys.argv[2]), int(sys.argv[3]), sys.argv[4]
    os.makedirs(out, exist_ok=True)
    op = gzip.open if fa.endswith(".gz") else open
    recs, name, buf = [], None, []
    with op(fa, "rt") as fh:
        for line in fh:
            if line.startswith(">"):
                if name is not None:
                    recs.append((name, "".join(buf)))
                name, buf = line.rstrip("\n"), []
            else:
                buf.append(line.strip())
    if name is not None:
        recs.append((name, "".join(buf)))
    n = round(len(recs) * frac)
    rng = random.Random(seed)
    order = rng.sample(range(len(recs)), n)
    with open(os.path.join(out, "sample_order.tsv"), "w") as fh:
        fh.write("accession\tlength\torder\n")
        for i, j in enumerate(order, 1):
            fh.write(f"{recs[j][0][1:].split()[0]}\t{len(recs[j][1])}\t{i}\n")
    with open(os.path.join(out, "sample.fasta"), "w") as fh:
        for j in sorted(order):
            fh.write(f"{recs[j][0]}\n{recs[j][1]}\n")
    res = sum(len(recs[j][1]) for j in order)
    tot = sum(len(s) for _, s in recs)
    with open(os.path.join(out, "sample_summary.tsv"), "w") as fh:
        fh.write(f"library\t{fa}\nfraction\t{frac}\nseed\t{seed}\nn_library\t{len(recs)}\nn_sample\t{n}\n"
                 f"residues_library\t{tot}\nresidues_sample\t{res}\nresidue_fraction\t{res / tot:.6g}\n")
    print(open(os.path.join(out, "sample_summary.tsv")).read())


if __name__ == "__main__":
    main()
