#!/usr/bin/env python
"""11_perbase_to_npy.py <prefix.per-base.bed.gz> <out.npy>  (agent B)

Convert a mosdepth per-base bedGraph to a uint32 per-base depth array in the concatenated
coordinate system (data/reads/targets/genome_offsets.tsv; 1 separator base between contigs).
Checks: every contig present in the bedGraph is covered exactly once (sum of run lengths == contig
length; contigs without any alignment are absent from mosdepth output and stay 0) and the total depth-sum equals the sum over the bedGraph.
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd

bed, out = sys.argv[1], sys.argv[2]
REPO = Path(__file__).resolve().parents[2]
fai = pd.read_csv(REPO / "data/reads/targets/genome_offsets.tsv", sep="\t")
off = dict(zip(fai.contig, fai.offset))
n = int(fai.length.sum() + len(fai))
delta = np.zeros(n + 1, dtype=np.int64)
covered = {}
total = 0
for ch in pd.read_csv(bed, sep="\t", header=None, names=["c", "s", "e", "d"], dtype={"c": "category", "s": np.int64,
                      "e": np.int64, "d": np.int64}, chunksize=20_000_000):
    o = ch.c.map(off).astype(np.int64).values
    gs = o + ch.s.values
    ge = o + ch.e.values
    d = ch.d.values
    np.add.at(delta, gs, d)
    np.subtract.at(delta, ge, d)
    total += int(((ch.e - ch.s) * ch.d).sum())
    for c, L in (ch.assign(L=ch.e - ch.s).groupby("c", observed=True).L.sum()).items():
        covered[c] = covered.get(c, 0) + int(L)
arr = np.cumsum(delta[:n])
del delta
assert arr.min() >= 0
# mosdepth writes no lines for a contig without any alignment: such contigs stay 0; a contig that is
# present must be covered completely
absent = [c for c in fai.contig if c not in covered]
bad = [c for c, L in zip(fai.contig, fai.length) if c in covered and covered[c] != L]
assert not bad, f"contigs partially covered by per-base output: {bad[:5]} ({len(bad)})"
print(f"{len(absent)} contigs without any alignment (depth 0)")
assert int(arr.sum()) == total, (int(arr.sum()), total)
np.save(out, arr.astype(np.uint32))
print(f"{out}: positions {n:,}; depth-sum {total:,}; mean over contig bases {total / fai.length.sum():.3f}")
