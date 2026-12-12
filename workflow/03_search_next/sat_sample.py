#!/usr/bin/env python3
"""Stratified random sample of pass-1 ORFs for the uncapped saturation check.

Strata (disjoint, assigned in this priority order; K = pass-1 --max-seqs):
  saturated        ORFs the production rule re-searches in pass 2 (positive control of the method)
  nb_acc           not saturated, 0.25K <= n_acc < 0.5K                      (near-boundary, n accepted)
  nb_rank          not saturated, n_acc < 0.25K, 0.25K < max_rank_acc <= 0.5K (near-boundary, depth)
  acc{1_9,10_99,100_999}_{deep,shallow}
                   remaining ORFs with >= 1 accepted hit by n_acc class; 'deep' = max_rank_acc > 0.1K
                   (over-sampled relative to 'shallow')
  hitless          ORFs searched in pass 1 without any accepted alignment (E <= 1e-3)
Weights = N_population(stratum) / n_sampled(stratum) (population = ORFs of the given universe).

  sat_sample.py --stats chunk_*.tsv --universe keys.txt --orf-index db/orfs.index \
                --n-per-stratum 100 [--n hitless=500,nb_acc=all,...] --seed 20261211 --out sample.tsv
"""
import argparse
import random

ORDER = ["saturated", "nb_acc", "nb_rank", "acc100_999_deep", "acc10_99_deep", "acc1_9_deep",
         "acc100_999_shallow", "acc10_99_shallow", "acc1_9_shallow", "hitless"]


def stratum(r, K, af, rf):
    if r is None:
        return "hitless"
    n_pref, n_acc, mr = r
    if n_pref >= K and (n_acc >= af * K or mr > rf * K):
        return "saturated"
    if 0.25 * K <= n_acc < af * K:
        return "nb_acc"
    if 0.25 * K < mr <= rf * K:
        return "nb_rank"
    c = "acc1_9" if n_acc < 10 else "acc10_99" if n_acc < 100 else "acc100_999"
    return c + ("_deep" if mr > 0.1 * K else "_shallow")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--stats", nargs="+", required=True)
    ap.add_argument("--universe", required=True, help="ORF keys searched in pass 1 (one per line)")
    ap.add_argument("--orf-index", required=True)
    ap.add_argument("--exclude", default="", help="ORF keys to exclude (e.g. an earlier sample)")
    ap.add_argument("--n-per-stratum", type=int, default=100)
    ap.add_argument("--n", default="", help="per-stratum overrides, e.g. hitless=500,nb_acc=all")
    ap.add_argument("--seed", type=int, default=20261211)
    ap.add_argument("--max-seqs", type=int, default=4000)
    ap.add_argument("--acc-frac", type=float, default=0.5)
    ap.add_argument("--rank-frac", type=float, default=0.5)
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    stats = {}
    for p in a.stats:
        for line in open(p):
            if line[0] == "#" or line.startswith("orf_key") or not line.strip():
                continue
            f = line.split("\t")
            stats[int(f[0])] = (int(f[1]), int(f[2]), int(f[3]))
    excl = {int(l) for l in open(a.exclude) if l.strip()} if a.exclude else set()
    universe = sorted({int(l.split()[0]) for l in open(a.universe) if l.strip()})
    olen = {}
    for line in open(a.orf_index):
        k, _, ln = line.split("\t")
        olen[int(k)] = int(ln) - 2
    pop = {s: [] for s in ORDER}
    for k in universe:
        pop[stratum(stats.get(k), a.max_seqs, a.acc_frac, a.rank_frac)].append(k)
    nwant = {s: a.n_per_stratum for s in ORDER}
    for item in filter(None, a.n.split(",")):
        s, v = item.split("=")
        if s not in nwant:
            raise SystemExit(f"unknown stratum {s}")
        nwant[s] = 10 ** 12 if v == "all" else int(v)
    rng = random.Random(a.seed)
    with open(a.out + ".tmp", "w") as fh:
        fh.write("orf_key\tstratum\tstratum_order\tN_population\tn_sampled\tweight\tpass1_n_pref\tpass1_n_acc\t"
                 "pass1_max_rank_acc\torf_len_aa\n")
        for i, s in enumerate(ORDER):
            cand = [k for k in pop[s] if k not in excl]
            n = min(nwant[s], len(cand))
            pick = sorted(rng.sample(cand, n)) if n else []
            for k in pick:
                r = stats.get(k, (-1, 0, 0))
                fh.write(f"{k}\t{s}\t{i}\t{len(pop[s])}\t{n}\t{len(pop[s]) / n:.6g}\t{r[0]}\t{r[1]}\t{r[2]}\t{olen[k]}\n")
            print(f"{s}\tN={len(pop[s])}\tsampled={n}\tresidues={sum(olen[k] for k in pick)}")
    import os
    os.replace(a.out + ".tmp", a.out)


if __name__ == "__main__":
    main()
