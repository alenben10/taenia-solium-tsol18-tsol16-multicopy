#!/usr/bin/env python3
"""Fetch the published T. solium GP50 protein sequences (UniProt) used to cross-check the GP50 definition.

    python -I workflow/14_host_interface/00_fetch_gp50_seeds.py

GP50 turned out to HAVE a Pfam family (PF18997, DUF5727: every UniProt GP50 entry carries it), so the panel
defines GP50 by Pfam GA like every other family; these sequences are used only to reproduce reviewer 2's
blastp count (Q6XR71, E <= 1e-10) in 10_seeded_family_calibration.py. Accessions: Q6XR71 (GP50) and the three
GP50 a/b/c isoforms of the same paper (Hancock et al. 2004, PMID 14668018).
Generic user agent; outputs: data/outgroups/gp50_seeds/gp50_seeds.fasta, manifests/outgroup_gp50_seeds.tsv
(accession, entry, protein name, organism, length, PubMed, URL, UniProt release, retrieval time, sha256).
Idempotent: skipped if the FASTA exists and its sha256 matches the manifest.
"""
from __future__ import annotations

import csv
import datetime as dt
import hashlib
import subprocess
import sys
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]
ACCS = ["Q6XR71", "Q6XR70", "Q6XR69", "Q6XR68"]
FA = REPO / "data/outgroups/gp50_seeds/gp50_seeds.fasta"
MAN = REPO / "manifests/outgroup_gp50_seeds.tsv"
UA = "Mozilla/5.0 (compatible; generic-bioinformatics-client)"
FIELDS = "accession,id,protein_name,organism_name,length,lit_pubmed_id,xref_pfam"


def get(url: str) -> tuple[str, str]:
    r = subprocess.run(["curl", "-fsS", "-A", UA, "--retry", "5", "--retry-all-errors", "-D", "-", url],
                       check=True, capture_output=True, text=True, timeout=300)
    head, _, body = r.stdout.replace("\r\n", "\n").partition("\n\n")   # text mode may or may not keep \r
    rel = next((l.split(":", 1)[1].strip() for l in head.splitlines() if l.lower().startswith("x-uniprot-release:")), "")
    return body, rel


def main() -> int:
    if FA.exists() and MAN.exists():
        sha = {r["accession"]: r["sha256_fasta_file"] for r in csv.DictReader(open(MAN), delimiter="\t")}
        if set(sha) == set(ACCS) and len(set(sha.values())) == 1 and \
                hashlib.sha256(FA.read_bytes()).hexdigest() == next(iter(sha.values())):
            print("up to date")
            return 0
    FA.parent.mkdir(parents=True, exist_ok=True)
    seqs, meta = [], []
    now = dt.datetime.now(dt.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
    for a in ACCS:
        url = f"https://rest.uniprot.org/uniprotkb/{a}.fasta"
        fa, rel = get(url)
        tsv, _ = get(f"https://rest.uniprot.org/uniprotkb/search?query=accession:{a}&fields={FIELDS}&format=tsv")
        hdr, vals = tsv.strip().splitlines()[:2]
        d = dict(zip(hdr.split("\t"), vals.split("\t")))
        seqs.append(fa if fa.endswith("\n") else fa + "\n")
        meta.append(dict(accession=a, entry_name=d.get("Entry Name", ""), protein_name=d.get("Protein names", ""),
                         organism=d.get("Organism", ""), length=d.get("Length", ""), pfam=d.get("Pfam", ""),
                         pubmed=d.get("PubMed ID", ""), url=url, uniprot_release=rel, retrieved_utc=now))
    FA.write_text("".join(seqs))
    sha = hashlib.sha256(FA.read_bytes()).hexdigest()
    with open(MAN, "w") as fh:
        cols = list(meta[0].keys()) + ["local_path", "sha256_fasta_file"]
        w = csv.DictWriter(fh, fieldnames=cols, delimiter="\t", lineterminator="\n")
        w.writeheader()
        for m in meta:
            w.writerow({**m, "local_path": str(FA.relative_to(REPO)), "sha256_fasta_file": sha})
    print(open(MAN).read())
    return 0


if __name__ == "__main__":
    sys.exit(main())
