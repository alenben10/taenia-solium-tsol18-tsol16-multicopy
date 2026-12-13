#!/usr/bin/env python3
"""Round 2, evidence layer, step 1: published T. solium nucleotide records (network).

* Every T. solium mRNA record of GenBank that is not an EST/GSS (NCBI E-utilities, plain HTTPS, generic user
  agent, no identifiers): esearch term QUERY below, efetch GenBank flatfiles -> data/gene_models_r2/genbank/.
* Every T. solium record of the module-10 published set already on disk (data/antigen_family/refseqs/
  published_nuccore.gb, retrieved 2026-12-11; incl. the genomic TSO45 / Tso31 / TSOL18 / TSOL16 gene records).
* Parsed table (one row per record): accession.version, mol_type, definition, organism, source qualifiers as stated
  in the record, length, CDS spans / translations, reference, retrieval date -> data/gene_models_r2/records.tsv and
  records.fna. Which records are family records is decided later from their alignments (r2a_02).
Re-running needs network; the bundle (inputs_round2/) keeps the result.
"""
import datetime
import sys
import time
import urllib.parse
import urllib.request
from pathlib import Path

import pandas as pd
from Bio import SeqIO

sys.path.insert(0, str(Path(__file__).resolve().parent))
import gmlib as G  # noqa: E402

D = G.ROOT / "data/gene_models_r2"
GB = D / "genbank"
EU = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils"
UA = {"User-Agent": "curl/8"}
QUERY = '"Taenia solium"[Organism] AND biomol_mrna[PROP] NOT gbdiv_est[PROP]'
ONDISK = G.ROOT / "data/antigen_family/refseqs/published_nuccore.gb"
ONDISK_DATE = (G.ROOT / "data/antigen_family/refseqs/retrieved_utc.txt").read_text().strip()
SRC_FIELDS = ["isolate", "strain", "clone", "clone_lib", "tissue_type", "dev_stage", "cell_type", "country", "host",
              "sex", "note"]


def get(url, data=None):
    for k in range(4):
        try:
            req = urllib.request.Request(url, data=(urllib.parse.urlencode(data).encode() if data else None), headers=UA)
            with urllib.request.urlopen(req, timeout=120) as r:
                return r.read().decode()
        except Exception as e:  # pragma: no cover
            if k == 3:
                raise
            time.sleep(3 * (k + 1))


def fetch():
    GB.mkdir(parents=True, exist_ok=True)
    x = get(f"{EU}/esearch.fcgi?" + urllib.parse.urlencode(dict(db="nuccore", retmax=5000, term=QUERY)))
    ids = sorted(set(int(i) for i in __import__("re").findall(r"<Id>(\d+)</Id>", x)))
    (GB / "esearch_query.txt").write_text(QUERY + "\n")
    (GB / "esearch_ids.txt").write_text("\n".join(map(str, ids)) + "\n")
    parts = []
    for i in range(0, len(ids), 100):
        parts.append(get(f"{EU}/efetch.fcgi", dict(db="nuccore", rettype="gb", retmode="text",
                                                     id=",".join(map(str, ids[i:i + 100])))))
        time.sleep(0.5)
    (GB / "tsol_mrna.gb").write_text("".join(parts))
    (GB / "retrieved_utc.txt").write_text(datetime.datetime.now(datetime.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ") + "\n")


def loc1(loc):
    """1-based GenBank-style span: 54..473 or join(1..10,20..30) / complement(...)"""
    parts = [f"{int(p.start) + 1}..{int(p.end)}" for p in loc.parts]
    s = parts[0] if len(parts) == 1 else "join(" + ",".join(parts) + ")"
    return f"complement({s})" if loc.strand == -1 else s


def parse(path, date, origin):
    rows, seqs = [], {}
    for rec in SeqIO.parse(str(path), "genbank"):
        src = next((f for f in rec.features if f.type == "source"), None)
        q = src.qualifiers if src is not None else {}
        org = q.get("organism", [rec.annotations.get("organism", "NA")])[0]
        if org != "Taenia solium":
            continue
        cds = [f for f in rec.features if f.type == "CDS"]
        refs = rec.annotations.get("references", [])
        d = dict(accession=rec.id, mol_type=q.get("mol_type", ["NA"])[0], definition=rec.description,
                 organism=org, length=len(rec.seq),
                 **{f"source_{k}": ";".join(q.get(k, [])) or "NA" for k in SRC_FIELDS},
                 n_cds=len(cds),
                 cds_spans=";".join(loc1(f.location) for f in cds) or "NA",
                 cds_products=";".join(f.qualifiers.get("product", ["NA"])[0] for f in cds) or "NA",
                 cds_translations=";".join(f.qualifiers.get("translation", ["NA"])[0] for f in cds) or "NA",
                 reference=(f"{refs[0].authors.split(',')[0]} {refs[0].journal}" if refs else "NA"),
                 record_origin=origin, retrieved_utc=date)
        rows.append(d)
        seqs[rec.id] = str(rec.seq).upper()
    return rows, seqs


def main():
    if "--no-fetch" not in sys.argv or not (GB / "tsol_mrna.gb").exists():
        fetch()
    date = (GB / "retrieved_utc.txt").read_text().strip()
    r1, s1 = parse(GB / "tsol_mrna.gb", date, "ncbi_esearch_mRNA_" + date[:10])
    r0, s0 = parse(ONDISK, ONDISK_DATE, "module10_published_set_on_disk")
    have = {r["accession"] for r in r1}
    rows = r1 + [r for r in r0 if r["accession"] not in have]
    seqs = dict(s1)
    seqs.update({k: v for k, v in s0.items() if k not in have})
    R = pd.DataFrame(rows).sort_values("accession").reset_index(drop=True)
    G.write_tsv(R, D / "records.tsv")
    G.write_fasta({k: seqs[k] for k in sorted(seqs)}, D / "records.fna")
    print(f"{len(r1)} mRNA records fetched, {len(R)} T. solium records in total", file=sys.stderr)


if __name__ == "__main__":
    main()
