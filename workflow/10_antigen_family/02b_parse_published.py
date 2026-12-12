#!/usr/bin/env python3
"""Parse the GenBank nucleotide records fetched by 02_fetch_reference_sequences.sh into
CDS (nt), protein and full-record FASTA files plus a metadata table (organism, isolate,
country, product, exon count of the CDS, reference). Run: python3 -I 02b_parse_published.py"""
from pathlib import Path
from Bio import SeqIO
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
O = ROOT / "data/antigen_family/refseqs"
rows, cds, prot, full = [], {}, {}, {}
for r in SeqIO.parse(O / "published_nuccore.gb", "genbank"):
    src = next((f for f in r.features if f.type == "source"), None)
    q = src.qualifiers if src else {}
    refs = r.annotations.get("references", [])
    pub = [f"{x.authors.split(',')[0]} {x.journal[:60]}" + (f" PMID:{x.pubmed_id}" if x.pubmed_id else "") for x in refs if x.title != "Direct Submission"]
    full[r.id] = str(r.seq)
    n = 0
    for f in r.features:
        if f.type != "CDS":
            continue
        n += 1
        k = f"{r.id}_cds{n}"
        try:
            nt = str(f.extract(r.seq))
        except Exception:
            nt = ""
        tr = f.qualifiers.get("translation", [""])[0]
        cds[k] = nt
        if tr:
            prot[k] = tr
        rows.append(dict(cds_id=k, accession=r.id, organism=q.get("organism", [""])[0],
                         isolate=q.get("isolate", q.get("strain", [""]))[0],
                         country=q.get("geo_loc_name", q.get("country", [""]))[0],
                         mol_type=q.get("mol_type", [""])[0], definition=r.description,
                         product=f.qualifiers.get("product", [""])[0], gene=f.qualifiers.get("gene", [""])[0],
                         cds_parts=len(f.location.parts), partial=("<" in str(f.location) or ">" in str(f.location)),
                         record_length=len(r.seq), protein_length=len(tr), protein_id=f.qualifiers.get("protein_id", [""])[0],
                         reference="; ".join(pub)[:300]))
    if n == 0:
        rows.append(dict(cds_id="", accession=r.id, organism=q.get("organism", [""])[0], definition=r.description,
                         record_length=len(r.seq), country=q.get("geo_loc_name", q.get("country", [""]))[0]))
pd.DataFrame(rows).to_csv(O / "published_records.tsv", sep="\t", index=False)
for name, d in [("published_cds.fna", cds), ("published_proteins.faa", prot), ("published_records.fna", full)]:
    with open(O / name, "w") as fh:
        for k, s in d.items():
            if s:
                fh.write(f">{k}\n{s}\n")
print(len(rows), "rows;", len(prot), "proteins")
