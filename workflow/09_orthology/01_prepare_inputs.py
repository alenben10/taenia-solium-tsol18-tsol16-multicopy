#!/usr/bin/env python3
"""Prepare OrthoFinder / DIAMOND inputs for the orthology layer.

* Copies the 14 one-protein-per-gene proteomes (T. solium = tsol_wbps only; tsol_gb
  is mapped afterwards through the crosswalk) into data/orthology/of_input/<tag>.fa
  with newick-safe headers  `<tag>|<gene_id>`  (':' and other newick metacharacters
  in gene ids, e.g. human 'HGNC:100', are replaced by '_').
* Writes data/orthology/id_map.tsv: of_id, species_tag, gene_id, protein_id, length,
  and for the two UniProt host proteomes the gene symbol / protein name taken from the
  UniProt FASTA header (GN= / description) so host orthologues can be reported by name.

Run with `python -I` (it parses downloaded files).
"""
import gzip
import re
import sys
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]
TAGS = ["tsol_wbps", "tsag", "tasi", "tmul", "htae", "emul", "egra",
        "hmic", "mcor", "sman", "smed", "mlig", "hsap", "sscr"]
UNIPROT = {"hsap": "UP000005640_9606.fasta.gz", "sscr": "UP000008227_9823.fasta.gz"}
BAD = re.compile(r"[():;,\[\]\s']")


def read_fasta(path):
    name, seq = None, []
    with open(path) as fh:
        for line in fh:
            line = line.rstrip("\n")
            if line.startswith(">"):
                if name is not None:
                    yield name, "".join(seq)
                name, seq = line[1:].split()[0], []
            else:
                seq.append(line.strip())
    if name is not None:
        yield name, "".join(seq)


def uniprot_names(path):
    out = {}
    with gzip.open(path, "rt") as fh:
        for line in fh:
            if not line.startswith(">"):
                continue
            hdr = line[1:].rstrip("\n")
            acc = hdr.split("|")[1]
            m = re.match(r"\S+\s+(.*?)\s+OS=", hdr)
            desc = m.group(1) if m else ""
            g = re.search(r"\bGN=(\S+)", hdr)
            out[acc] = (g.group(1) if g else "", desc)
    return out


def main():
    outdir = REPO / "data/orthology/of_input"
    outdir.mkdir(parents=True, exist_ok=True)
    rows = []
    for tag in TAGS:
        names = {}
        if tag in UNIPROT:
            names = uniprot_names(REPO / "data/proteomes/raw/uniprot" / UNIPROT[tag])
        src = REPO / f"data/proteomes/{tag}.longest_isoform.faa"
        seen = set()
        with open(outdir / f"{tag}.fa", "w") as out:
            for hdr, seq in read_fasta(src):
                t, gene, prot = hdr.split("|", 2)
                assert t == tag, hdr
                of_id = f"{tag}|{BAD.sub('_', gene)}"
                if of_id in seen:
                    sys.exit(f"duplicate id after sanitising: {of_id}")
                seen.add(of_id)
                out.write(f">{of_id}\n")
                for i in range(0, len(seq), 60):
                    out.write(seq[i:i + 60] + "\n")
                sym, desc = names.get(prot, ("", ""))
                rows.append((of_id, tag, gene, prot, str(len(seq)), sym, desc))
        print(tag, len(seen), file=sys.stderr)
    with open(REPO / "data/orthology/id_map.tsv", "w") as fh:
        fh.write("of_id\tspecies_tag\tgene_id\tprotein_id\tlength\thost_gene_symbol\thost_protein_name\n")
        for r in rows:
            fh.write("\t".join(r) + "\n")


if __name__ == "__main__":
    main()
