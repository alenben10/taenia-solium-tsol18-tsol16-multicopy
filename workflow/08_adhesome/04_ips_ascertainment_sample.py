#!/usr/bin/env python
"""Draw the random NON-candidate samples for the InterProScan prefilter-ascertainment check (R3-23, part b).

InterProScan was run only on the candidate proteins selected by 02_select_ips_candidates.py. To estimate
what the prefilter misses, 500 proteins are drawn uniformly at random (without replacement) from the
proteins of a gene set that are NOT in data/interpro/candidates/candidates.tsv, for two flatworm comparators:
  smed  (free-living; drives the depletion contrasts)
  tsag  (a taeniid comparator)
Seed 20261211 (numpy default_rng; species are drawn in the order given, each with its own
default_rng(seed + index) so adding a species never changes an existing sample).

Outputs (data/interpro/ascertainment/sample/):
  <tag>.noncandidate_sample.faa   the sampled proteins (headers as in data/proteomes, tag|gene|protein)
  <tag>.noncandidate_sample.tsv   seq_id, gene_id, protein_length
  sample_manifest.json            seed, population sizes, md5 of inputs and outputs
Then 04_run_ips_ascertainment.sh runs InterProScan on them (chunks of 100, interleaved, 1 CPU).
Idempotent: re-running reproduces identical files.
"""
import argparse, hashlib, json
from pathlib import Path
import numpy as np
import pandas as pd

R = Path(__file__).resolve().parents[2]


def md5(p):
    h = hashlib.md5()
    with open(p, "rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


def read_fasta(p):
    name, seq = None, []
    for line in open(p):
        line = line.rstrip("\n")
        if line.startswith(">"):
            if name is not None:
                yield name, "".join(seq)
            name, seq = line[1:].split()[0], []
        else:
            seq.append(line.strip())
    if name is not None:
        yield name, "".join(seq)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--tags", default="smed,tsag")
    ap.add_argument("--n", type=int, default=500)
    ap.add_argument("--seed", type=int, default=20261211)
    ap.add_argument("--out", default=str(R / "data/interpro/ascertainment/sample"))
    a = ap.parse_args()
    out = Path(a.out); out.mkdir(parents=True, exist_ok=True)
    cand_p = R / "data/interpro/candidates/candidates.tsv"
    cand = pd.read_csv(cand_p, sep="\t", dtype=str)
    man = dict(seed=a.seed, n_per_species=a.n, candidates_tsv=str(cand_p.relative_to(R)), candidates_md5=md5(cand_p),
               species={})
    for i, tag in enumerate(a.tags.split(",")):
        fa = R / f"data/proteomes/{tag}.longest_isoform.faa"
        seqs = list(read_fasta(fa))
        cset = set(cand.loc[cand.species_tag == tag, "seq_id"])
        pool = sorted((n, s) for n, s in seqs if n not in cset)
        rng = np.random.default_rng(a.seed + i)
        idx = np.sort(rng.choice(len(pool), size=a.n, replace=False))
        pick = [pool[j] for j in idx]
        fo = out / f"{tag}.noncandidate_sample.faa"
        with open(fo, "w") as f:
            for n, s in pick:
                s = s.rstrip("*")
                f.write(f">{n}\n" + "\n".join(s[k:k + 60] for k in range(0, len(s), 60)) + "\n")
        pd.DataFrame(dict(seq_id=[n for n, _ in pick], gene_id=[n.split("|")[1] for n, _ in pick],
                          protein_length=[len(s.rstrip("*")) for _, s in pick])).to_csv(
            out / f"{tag}.noncandidate_sample.tsv", sep="\t", index=False)
        man["species"][tag] = dict(proteome=str(fa.relative_to(R)), proteome_md5=md5(fa), n_proteins=len(seqs),
                                   n_candidates=len(cset), n_noncandidates=len(pool), n_sampled=a.n,
                                   rng=f"numpy.random.default_rng({a.seed + i})", sample_faa_md5=md5(fo))
        print(tag, man["species"][tag])
    json.dump(man, open(out / "sample_manifest.json", "w"), indent=1)


if __name__ == "__main__":
    main()
