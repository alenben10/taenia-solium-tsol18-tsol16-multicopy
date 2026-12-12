#!/usr/bin/env python3
"""Orthogroup-independent presence check for every T. solium gene.

From OrthoFinder's own all-vs-all DIAMOND --ultra-sensitive results (T. solium queries
against each of the other 13 proteomes, Blast13_X.txt.gz), record the best E-value and bit
score per species and derive `phyletic_class_blast`: the class (same clade rules as
phyletic_class) obtained from the species with any hit at E <= 1e-5, irrespective of how
OrthoFinder clustered the gene. A lineage-specific orthogroup class with a deeper BLAST class
means homologues exist outside the lineage but were placed in other orthogroups (divergent
paralogues, domain-level similarity) - the 'lineage-specific' call is then about the
orthogroup, not about the absence of any homologue.
Output: data/orthology/tsol_blast_presence.tsv
"""
import gzip
import sys
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
from orthlib import CLADES, CESTODA, HOSTS, OF_DIR, REPO, SPECIES

E = 1e-5


def main():
    wd = OF_DIR / "WorkingDirectory"
    sp_id = {}
    for line in open(wd / "SpeciesIDs.txt"):
        i, f = line.strip().split(": ")[:2]
        sp_id[f.replace(".fa", "")] = i
    seq = {}
    for line in open(wd / "SequenceIDs.txt"):
        k, v = line.rstrip("\n").split(": ", 1)
        seq[k] = v.split()[0]
    t = sp_id["tsol_wbps"]
    best = {}
    for s, i in sp_id.items():
        if s == "tsol_wbps":
            continue
        with gzip.open(wd / f"Blast{t}_{i}.txt.gz", "rt") as fh:
            for line in fh:
                f = line.split("\t")
                ev, bs = float(f[10]), float(f[11])
                if ev > E:
                    continue
                g = seq[f[0]].split("|", 1)[1]
                k = (g, s)
                if k not in best or bs > best[k][1]:
                    best[k] = (ev, bs)
    genes = [v.split("|", 1)[1] for k, v in seq.items() if k.startswith(f"{t}_")]
    rows = []
    for g in genes:
        r = {"gene_id": g}
        present = {"tsol_wbps"}
        for s in SPECIES[1:]:
            v = best.get((g, s))
            r[f"blast_bits_{s}"] = round(v[1], 1) if v else 0.0
            if v:
                present.add(s)
        fl = present - set(HOSTS)
        if present & set(HOSTS):
            cls = "widespread" if fl - set(CESTODA) else "shared_with_hosts_patchy"
        else:
            cls = next(n for n, c in CLADES if fl <= set(c))
        r["phyletic_class_blast"] = cls
        r["n_species_blast_hit"] = len(present) - 1
        rows.append(r)
    pd.DataFrame(rows).to_csv(REPO / "data/orthology/tsol_blast_presence.tsv", sep="\t", index=False)


if __name__ == "__main__":
    main()
