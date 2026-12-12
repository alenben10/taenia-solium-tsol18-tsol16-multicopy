#!/usr/bin/env python3
"""Summarise candidate WBPS19 BioProjects for species with >1 genome and pick one.

WBPS does not mark a 'reference' genome on its FTP site, so the choice rule is:
highest N50 of the annotated top-level sequences (from ##sequence-region lines),
tie-broken by number of protein-coding genes. Haplotype-resolved assemblies of the
same individual (Schmidtea S2F19H1/H2) are treated as one candidate each; H1 wins
ties by convention. Writes manifests/data_bioproject_choice.tsv.

    python -I workflow/01_data/choose_bioprojects.py
"""
import gzip
import re
import sys
from collections import Counter
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]
RAW = REPO / "data" / "annotation" / "raw" / "wbps"
SPECIES = ["taenia_asiatica", "echinococcus_granulosus", "schmidtea_mediterranea", "macrostomum_lignano"]


def n50(lengths):
    tot, acc = sum(lengths), 0
    for L in sorted(lengths, reverse=True):
        acc += L
        if acc * 2 >= tot:
            return L
    return 0


def stats(gff: Path):
    regions, feat, pc = [], Counter(), 0
    with gzip.open(gff, "rt") as fh:
        for line in fh:
            if line.startswith("##sequence-region"):
                p = line.split()
                regions.append(int(p[3]) - int(p[2]) + 1)
            elif not line.startswith("#"):
                f = line.split("\t", 9)
                if len(f) < 9:
                    continue
                feat[f[2]] += 1
                if f[2] == "gene" and "biotype=protein_coding" in f[8]:
                    pc += 1
    return dict(n_annot_seqs=len(regions), annot_span_bp=sum(regions), annot_seq_n50_bp=n50(regions),
                n_genes=feat["gene"], n_protein_coding_genes=pc, n_mRNA=feat["mRNA"])


def main():
    rows = []
    for sp in SPECIES:
        cands = []
        for d in sorted(RAW.glob(f"{sp}.*")):
            gff = next(d.glob("*.annotations.gff3.gz"), None)
            if gff is None:
                continue
            bp = d.name.split(".", 1)[1]
            cands.append(dict(species=sp, bioproject=bp, **stats(gff)))
        best = max(cands, key=lambda c: (c["annot_seq_n50_bp"], c["n_protein_coding_genes"]))
        for c in cands:
            c["chosen"] = "yes" if c is best else "no"
            rows.append(c)
    cols = ["species", "bioproject", "chosen", "n_annot_seqs", "annot_span_bp", "annot_seq_n50_bp",
            "n_genes", "n_protein_coding_genes", "n_mRNA"]
    out = REPO / "manifests" / "data_bioproject_choice.tsv"
    tmp = out.with_suffix(".tmp")
    with open(tmp, "w") as fh:
        fh.write("# Rule: max N50 of annotated sequences (##sequence-region), tie-break n protein-coding genes. WBPS19.\n")
        fh.write("\t".join(cols) + "\n")
        for r in rows:
            fh.write("\t".join(str(r[c]) for c in cols) + "\n")
    tmp.replace(out)
    print(open(out).read())
    # guard: the hard-coded plan (proteomes.tsv) must use the chosen BioProjects
    plan = (REPO / "workflow" / "01_data" / "proteomes.tsv").read_text()
    bad = [f"{r['species']}.{r['bioproject']}" for r in rows
           if r["chosen"] == "yes" and f"{r['species']}.{r['bioproject']}/" not in plan]
    if bad:
        print(f"ERROR: proteomes.tsv/sources.tsv do not use the chosen BioProject(s): {bad}", file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
