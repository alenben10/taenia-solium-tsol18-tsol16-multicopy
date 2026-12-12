#!/usr/bin/env python3
"""Build one-protein-per-gene (longest isoform) proteomes.

    python -I workflow/01_data/build_proteomes.py workflow/01_data/proteomes.tsv [--only TAG ...]

proteomes.tsv columns: species_tag, kind (gff3 | uniprot), protein_fasta, gff3 (uniprot: gene2acc), source_label.

kind=gff3: gene <- transcript <- CDS/protein links are taken from the GFF3
  (CDS `protein_id` attribute if present [NCBI], else CDS ID minus `cds:` [WBPS];
  CDS Parent -> transcript; transcript Parent -> gene; gene id = `locus_tag` if
  present [NCBI] else ID minus `gene:`/`gene-`). FASTA header tokens are used only
  as a fallback when a protein id is absent from the GFF (recorded in map_method).
kind=uniprot: canonical reference-proteome FASTA (already gene-centric); gene id from the
  UniProt *.gene2acc file (column 1, accession if '-'); GN= header tag only if no gene2acc.

For every gene the longest protein WITHOUT internal stop codons is kept
(terminal '*' stripped; ties -> lexicographically smallest protein id).
Outputs in data/proteomes/:
  <tag>.longest_isoform.faa  headers  ><tag>|<gene_id>|<protein_id>
  <tag>.gene_map.tsv         every protein: gene, transcript, protein, length, flags, selected
  <tag>.flagged.tsv          proteins/genes with issues (internal stop, unmapped, non-standard residues ...)
"""
from __future__ import annotations

import argparse
import csv
import gzip
import os
import re
import sys
from collections import defaultdict
from pathlib import Path
from urllib.parse import unquote

REPO = Path(__file__).resolve().parents[2]
OUT = REPO / "data" / "proteomes"
STD = set("ACDEFGHIKLMNPQRSTVWY")
BAD_ID = re.compile(r"[\s|]")


def opener(p: Path):
    return gzip.open(p, "rt") if p.name.endswith(".gz") else open(p)


def read_fasta(p: Path):
    hdr, seq = None, []
    with opener(p) as fh:
        for line in fh:
            line = line.rstrip("\n\r")
            if line.startswith(">"):
                if hdr is not None:
                    yield hdr, "".join(seq)
                hdr, seq = line[1:], []
            elif line:
                seq.append(line.strip())
    if hdr is not None:
        yield hdr, "".join(seq)


def attrs(col9: str) -> dict:
    d = {}
    for kv in col9.strip().strip(";").split(";"):
        if "=" in kv:
            k, v = kv.split("=", 1)
            d[k.strip()] = unquote(v.strip())
    return d


def strip_prefix(x: str) -> str:
    for p in ("gene:", "transcript:", "cds:", "gene-", "rna-", "cds-"):
        if x.startswith(p):
            return x[len(p):]
    return x


def parse_gff(gff: Path):
    """Return protein_id -> (gene_id, transcript_id), transcript_id -> gene_id."""
    feats = {}            # raw ID -> (type, [parents], attrs)
    cds_links = {}        # protein_id -> raw parent id
    with opener(gff) as fh:
        for line in fh:
            if line.startswith("##FASTA"):
                break
            if line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) != 9:
                continue
            a = attrs(f[8])
            parents = a.get("Parent", "").split(",") if a.get("Parent") else []
            if f[2] == "CDS":
                pid = a.get("protein_id") or strip_prefix(a.get("ID", ""))
                if pid and parents:
                    cds_links.setdefault(pid, parents[0])
                continue
            if "ID" in a:
                feats.setdefault(a["ID"], (f[2], parents, a))

    def gene_of(raw: str) -> tuple[str, str]:
        """Walk up from a CDS parent to the gene; return (gene_id, transcript_id)."""
        tx, cur, seen = "", raw, set()
        while cur in feats and cur not in seen:
            seen.add(cur)
            typ, parents, a = feats[cur]
            if not parents or typ in ("gene", "pseudogene", "ncRNA_gene"):
                gid = a.get("locus_tag") or strip_prefix(cur)
                return gid, tx
            if not tx:
                tx = strip_prefix(cur)
            cur = parents[0]
        return "", tx or strip_prefix(raw)

    p2g, t2g = {}, {}
    for pid, par in cds_links.items():
        gid, tx = gene_of(par)
        p2g[pid] = (gid, tx)
        if tx:
            t2g[tx] = gid
    return p2g, t2g


def header_fields(h: str) -> dict:
    tok = h.split()
    d = {"_id": tok[0] if tok else ""}
    for t in tok[1:]:
        if "=" in t:
            k, v = t.split("=", 1)
            d.setdefault(k, v)
    m = re.search(r"\bGN=(\S+)", h)
    if m:
        d["GN"] = m.group(1)
    return d


def read_gene2acc(p: Path) -> dict:
    acc2gene = {}
    with opener(p) as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) >= 2 and f[0] != "-":
                acc2gene.setdefault(f[1], f[0])
    return acc2gene


def build(tag: str, kind: str, fasta: Path, gff: Path | None, label: str) -> dict:
    p2g, t2g = parse_gff(gff) if kind == "gff3" else ({}, {})
    acc2gene = read_gene2acc(gff) if (kind == "uniprot" and gff) else {}
    records, flagged = [], []
    for h, s in read_fasta(fasta):
        hf = header_fields(h)
        pid = hf["_id"]
        if kind == "uniprot":
            # >sp|P12345|NAME_HUMAN ... GN=XYZ
            acc = pid.split("|")[1] if pid.count("|") >= 2 else pid
            if acc in acc2gene:
                gid, method = acc2gene[acc], "uniprot_gene2acc"
            elif acc2gene:
                gid, method = acc, "uniprot_gene2acc_unknown_gene(accession_used)"
            else:
                gid, method = hf.get("GN", acc), "uniprot_header_GN"
            pid, tx = acc, ""
            gid = re.sub(r"[\s|]", "_", gid)
        elif pid in p2g:
            gid, tx = p2g[pid]
            method = "gff3_protein_id"
        elif hf.get("transcript") in t2g:
            tx = hf["transcript"]; gid = t2g[tx]; method = "gff3_via_header_transcript"
        elif pid in t2g:
            tx = pid; gid = t2g[pid]; method = "gff3_via_header_id_as_transcript"
        else:
            gid, tx, method = hf.get("gene", ""), hf.get("transcript", ""), "header_only"
        seq = s.upper()
        term_stop = seq.endswith("*")
        core = seq.rstrip("*")
        n_internal = core.count("*")
        nonstd = sorted(set(core) - STD - {"*"})
        flags = []
        if n_internal:
            flags.append(f"internal_stop:{n_internal}")
        if nonstd:
            flags.append("nonstandard_residues:" + "".join(nonstd))
        if method == "header_only":
            flags.append("not_in_gff3")
        if not gid:
            flags.append("no_gene_id")
        if BAD_ID.search(gid) or BAD_ID.search(pid):
            flags.append("id_contains_whitespace_or_pipe")
        if len(core) == 0:
            flags.append("empty")
        records.append(dict(gene_id=gid, transcript_id=tx, protein_id=pid, length=len(core),
                            terminal_stop_stripped=int(term_stop), internal_stops=n_internal,
                            map_method=method, flags=";".join(flags), seq=core))
    by_gene = defaultdict(list)
    for r in records:
        by_gene[r["gene_id"]].append(r)
    chosen = {}
    for gid, rs in by_gene.items():
        ok = [r for r in rs if r["internal_stops"] == 0 and r["length"] > 0 and gid
              and "not_in_gff3" not in r["flags"] and "id_contains" not in r["flags"]]
        if ok:
            best = sorted(ok, key=lambda r: (-r["length"], r["protein_id"]))[0]
            chosen[gid] = best
        else:
            flagged.append(dict(gene_id=gid, transcript_id="", protein_id=",".join(r["protein_id"] for r in rs),
                                length="", issue="gene_has_no_clean_isoform:" + "|".join(r["flags"] for r in rs),
                                action="gene_excluded"))
    for r in records:
        r["selected"] = int(chosen.get(r["gene_id"]) is r)
        if r["flags"]:
            flagged.append(dict(gene_id=r["gene_id"], transcript_id=r["transcript_id"], protein_id=r["protein_id"],
                                length=r["length"], issue=r["flags"],
                                action="kept_as_representative" if r["selected"] else "not_used"))
    OUT.mkdir(parents=True, exist_ok=True)

    def atomic_write(path: Path, writer):
        tmp = path.with_name(path.name + ".tmp")
        with open(tmp, "w") as fh:
            writer(fh)
        os.replace(tmp, path)

    def w_faa(fh):
        for gid in sorted(chosen):
            r = chosen[gid]
            fh.write(f">{tag}|{gid}|{r['protein_id']}\n")
            for i in range(0, len(r["seq"]), 60):
                fh.write(r["seq"][i:i + 60] + "\n")

    mcols = ["species_tag", "gene_id", "transcript_id", "protein_id", "protein_length", "selected",
             "terminal_stop_stripped", "internal_stops", "map_method", "flags", "source"]

    def w_map(fh):
        fh.write("\t".join(mcols) + "\n")
        for r in sorted(records, key=lambda r: (r["gene_id"], r["protein_id"])):
            fh.write("\t".join(map(str, [tag, r["gene_id"], r["transcript_id"], r["protein_id"], r["length"],
                                         r["selected"], r["terminal_stop_stripped"], r["internal_stops"],
                                         r["map_method"], r["flags"], label])) + "\n")

    fcols = ["species_tag", "gene_id", "transcript_id", "protein_id", "length", "issue", "action"]

    def w_flag(fh):
        fh.write("\t".join(fcols) + "\n")
        for f in flagged:
            fh.write("\t".join(str(x) for x in [tag] + [f[c] for c in fcols[1:]]) + "\n")

    atomic_write(OUT / f"{tag}.longest_isoform.faa", w_faa)
    atomic_write(OUT / f"{tag}.gene_map.tsv", w_map)
    atomic_write(OUT / f"{tag}.flagged.tsv", w_flag)
    n_internal = sum(1 for r in records if r["internal_stops"])
    return dict(species_tag=tag, source=label, n_proteins_in=len(records), n_genes=len(by_gene),
                n_longest_isoform=len(chosen), n_flagged_rows=len(flagged),
                n_internal_stop_proteins=n_internal,
                n_genes_excluded=sum(1 for f in flagged if f["action"] == "gene_excluded"),
                n_not_in_gff3=sum(1 for r in records if "not_in_gff3" in r["flags"]),
                n_nonstandard=sum(1 for r in records if "nonstandard" in r["flags"]),
                n_terminal_stop_stripped=sum(r["terminal_stop_stripped"] for r in records),
                total_residues=sum(r["length"] for r in chosen.values()))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("table")
    ap.add_argument("--only", nargs="*")
    a = ap.parse_args()
    with open(a.table) as fh:
        rows = list(csv.DictReader((l for l in fh if not l.startswith("#")), delimiter="\t"))
    summ_path = REPO / "manifests" / "data_proteome_summary.tsv"
    prev = {}
    if summ_path.exists():
        with open(summ_path) as fh:
            prev = {r["species_tag"]: r for r in csv.DictReader(fh, delimiter="\t")}
    for r in rows:
        if a.only and r["species_tag"] not in a.only:
            continue
        gff = REPO / r["gff3"] if r.get("gff3") else None  # for kind=uniprot: the gene2acc file
        s = build(r["species_tag"], r["kind"], REPO / r["protein_fasta"], gff, r["source_label"])
        prev[s["species_tag"]] = s
        print("\t".join(f"{k}={v}" for k, v in s.items()))
    cols = list(next(iter(prev.values())).keys())
    tmp = summ_path.with_suffix(".tmp")
    with open(tmp, "w") as fh:
        fh.write("\t".join(cols) + "\n")
        order = [r["species_tag"] for r in rows]
        for t in sorted(prev, key=lambda t: order.index(t) if t in order else 999):
            fh.write("\t".join(str(prev[t].get(c, "")) for c in cols) + "\n")
    os.replace(tmp, summ_path)


if __name__ == "__main__":
    sys.exit(main())
