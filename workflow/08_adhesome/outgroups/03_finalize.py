#!/usr/bin/env python3
"""Choose the F. hepatica BioProject, install the fhep gene set, write manifests and the completeness table.

    python -I workflow/08_adhesome/outgroups/03_finalize.py

F. hepatica choice rule (fixed before any completeness value was seen): 'best-annotated' = higher compleasm
metazoa_odb12 complete fraction (S+D) of the one-protein-per-gene set built from the WBPS19 GFF3; if the two
candidates are within 1.0 percentage point, the higher N50 of annotated sequences decides (the rule used by
workflow/01_data/choose_bioprojects.py for the core sets). AMENDMENT (made while compleasm was running, before
any result for either candidate existed): compleasm is computed on the sets AFTER the low-complexity artefact
filter of 01_build_proteomes.py, because PRJEB58756 carries 879 single-residue-dominated models that made the
unthresholded hmmsearch of compleasm ~50x slower (a projected >6 h at 1 thread). Both candidates' statistics,
including the number of filtered models, are recorded in manifests/outgroup_bioproject_choice.tsv. The chosen
candidate's files are copied to data/outgroups/fhep.*.

Outputs
  data/outgroups/fhep.longest_isoform.faa | .gene_map.tsv | .flagged.tsv
  manifests/outgroup_bioproject_choice.tsv
  manifests/outgroup_manifest.tsv     one row per downloaded file and per derived gene set (sha256, bytes, counts)
  results/adhesome/outgroups/outgroup_completeness.tsv   columns of results/adhesome/proteome_completeness.tsv
                                                         + set (core15|outgroup) + compleasm_run
"""
from __future__ import annotations

import csv
import hashlib
import re
import shutil
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[2]
OG = REPO / "data" / "outgroups"
CMP = OG / "compleasm"
CANDS = ["PRJEB58756", "PRJNA179522"]

SPECIES = {  # tag: species, taxid, source, accession, group (clade label used downstream)
    "mgig": ("Magallana gigas (Crassostrea gigas)", "29159", "UniProt reference proteome", "UP000005408", "lophotrochozoan outgroup"),
    "lgig": ("Lottia gigantea", "225164", "UniProt reference proteome", "UP000030746", "lophotrochozoan outgroup"),
    "ctel": ("Capitella teleta", "283909", "UniProt reference proteome", "UP000014760", "lophotrochozoan outgroup"),
    "gsal": ("Gyrodactylus salaris", "37629", "WormBase ParaSite", "PRJNA244375", "monogenean"),
    "fhep": ("Fasciola hepatica", "6192", "WormBase ParaSite", None, "trematode"),
}


def sha256(p: Path) -> str:
    h = hashlib.sha256()
    with open(p, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 22), b""):
            h.update(chunk)
    return h.hexdigest()


def busco(name: str, required: bool = True) -> dict | None:
    p = CMP / name / "summary.txt"
    if not p.exists():
        if not required:
            print(f"WARNING: compleasm result missing for {name}; completeness row omitted (re-run after 02)",
                  file=sys.stderr)
            return None
        raise SystemExit(f"compleasm result missing: {p} (run 02_run_compleasm.sh first)")
    d = {k: float(v) for k, v in re.findall(r"^([SDFIM]):([\d.]+)%", p.read_text(), re.M)}
    d["C"] = round(d["S"] + d["D"], 2)
    return d


def choose_candidate(rows: list[dict]) -> tuple[dict, str]:
    """Rule fixed in advance: higher compleasm complete % (busco_C); if the top two are within 1.0 point,
    the higher N50 of annotated sequences (annot_seq_n50_bp) decides."""
    r = sorted(rows, key=lambda x: -float(x["busco_C"]))
    if len(r) == 1 or float(r[0]["busco_C"]) - float(r[1]["busco_C"]) >= 1.0:
        return r[0], "higher compleasm complete fraction"
    close = [x for x in r if float(r[0]["busco_C"]) - float(x["busco_C"]) < 1.0]
    return max(close, key=lambda x: int(x["annot_seq_n50_bp"])), "compleasm within 1 point; higher annotated-sequence N50"


def read_tsv(p: Path) -> list[dict]:
    with open(p) as fh:
        return list(csv.DictReader((l for l in fh if not l.startswith("#")), delimiter="\t"))


def write_tsv(p: Path, rows: list[dict], cols: list[str], header_comment: str = ""):
    p.parent.mkdir(parents=True, exist_ok=True)
    tmp = p.with_name(p.name + ".tmp")
    with open(tmp, "w") as fh:
        if header_comment:
            fh.write(header_comment.rstrip("\n") + "\n")
        w = csv.DictWriter(fh, fieldnames=cols, delimiter="\t", lineterminator="\n", extrasaction="ignore")
        w.writeheader()
        w.writerows(rows)
    tmp.replace(p)


def main() -> int:
    # ---------------- F. hepatica choice
    gstats = {r["bioproject"]: r for r in read_tsv(OG / "candidates" / "fhep_candidate_gff_stats.tsv")}
    build = {r["location"]: r for r in read_tsv(OG / "build_summary.tsv")}
    rows = []
    for bp in CANDS:
        b = busco(f"fhep__{bp}")
        bs = build[f"data/outgroups/candidates/fasciola_hepatica.{bp}/fhep"]
        rows.append(dict(species="fasciola_hepatica", bioproject=bp, busco_C=b["C"], busco_S=b["S"], busco_D=b["D"],
                         busco_F=b["F"], busco_M=b["M"], n_genes_one_protein_per_gene=bs["n_genes_final"],
                         n_low_complexity_removed=bs["n_low_complexity_removed"],
                         **{k: gstats[bp][k] for k in ("n_annot_seqs", "annot_span_bp", "annot_seq_n50_bp",
                                                       "n_protein_coding_genes", "n_mRNA")}))
    best, why = choose_candidate(rows)
    for r in rows:
        r["chosen"] = "yes" if r is best else "no"
        r["reason"] = why if r is best else ""
    write_tsv(REPO / "manifests" / "outgroup_bioproject_choice.tsv", rows,
              ["species", "bioproject", "chosen", "reason", "busco_C", "busco_S", "busco_D", "busco_F", "busco_M",
               "n_genes_one_protein_per_gene", "n_low_complexity_removed", "n_annot_seqs", "annot_span_bp", "annot_seq_n50_bp",
               "n_protein_coding_genes", "n_mRNA"],
              "# Rule: higher compleasm metazoa_odb12 complete % of the one-protein-per-gene set AFTER the low-complexity "
              "artefact filter (01_build_proteomes.py); if within 1.0 point, higher N50 of annotated sequences. WBPS19.")
    chosen = best["bioproject"]
    src = OG / "candidates" / f"fasciola_hepatica.{chosen}"
    for suf in ("longest_isoform.faa", "longest_isoform.unfiltered.faa", "gene_map.tsv", "flagged.tsv"):
        shutil.copyfile(src / f"fhep.{suf}", OG / f"fhep.{suf}")
    print(f"F. hepatica: chose {chosen} ({why}); candidates: " +
          "; ".join(f"{r['bioproject']} C={r['busco_C']} N50={r['annot_seq_n50_bp']}" for r in rows))

    # ---------------- manifest
    log = read_tsv(REPO / "manifests" / "outgroup_fetch_log.tsv")
    last = {}
    for r in log:   # most recent successful entry per destination
        if r["action"] in ("downloaded", "verified_existing") and r["species_tag"] not in ("", "uniprot"):
            if r["dest"] not in last or r["action"] == "downloaded":
                last[r["dest"]] = r
    stats = {}
    for loc, r in build.items():
        stats[loc] = r
    man = []
    for dest, r in sorted(last.items(), key=lambda kv: (kv[1]["species_tag"], kv[0])):
        tag = r["species_tag"]
        p = REPO / dest
        sp, taxid, source, acc, group = SPECIES[tag]
        m = re.search(r"\.(PRJ[A-Z]+\d+)\.", dest)
        accession = acc or (m.group(1) if m else "")
        role_suffix = "_candidate_not_used" if (tag == "fhep" and accession != chosen) else ""
        role = ("protein_fasta" if dest.endswith((".fasta.gz", ".protein.fa.gz")) else
                "gene2acc" if dest.endswith(".gene2acc.gz") else "annotation_gff3") + role_suffix
        loc = (f"data/outgroups/candidates/fasciola_hepatica.{accession}/fhep" if tag == "fhep"
               else f"data/outgroups/{tag}")
        bs = stats.get(loc, {})
        man.append(dict(tag=tag, species=sp, taxid=taxid, source=source, accession_or_bioproject=accession,
                        release=r["release"], file_role=role, url=r["url"], local_path=dest,
                        download_date_utc=r["timestamp_utc"], bytes=p.stat().st_size, md5=r["md5"],
                        publisher_md5_check=r["checksum_status"], sha256=sha256(p),
                        n_proteins_in=bs.get("n_proteins_in", ""), n_genes=bs.get("n_genes", ""),
                        n_longest_isoform=bs.get("n_longest_isoform", ""),
                        n_low_complexity_removed=bs.get("n_low_complexity_removed", ""),
                        n_genes_final=bs.get("n_genes_final", "")))
    for tag in SPECIES:
        p = OG / f"{tag}.longest_isoform.faa"
        loc = f"data/outgroups/{tag}" if tag != "fhep" else f"data/outgroups/candidates/fasciola_hepatica.{chosen}/fhep"
        bs = stats[loc]
        sp, taxid, source, acc, group = SPECIES[tag]
        man.append(dict(tag=tag, species=sp, taxid=taxid, source=source,
                        accession_or_bioproject=acc or chosen,
                        release="UniProt_2026_04" if source.startswith("UniProt") else "WBPS19",
                        file_role="derived_one_protein_per_gene", url="",
                        local_path=str(p.relative_to(REPO)), download_date_utc="", bytes=p.stat().st_size,
                        md5=hashlib.md5(p.read_bytes()).hexdigest(), publisher_md5_check="n/a (derived)",
                        sha256=sha256(p), n_proteins_in=bs["n_proteins_in"], n_genes=bs["n_genes"],
                        n_longest_isoform=bs["n_longest_isoform"],
                        n_low_complexity_removed=bs["n_low_complexity_removed"], n_genes_final=bs["n_genes_final"]))
    write_tsv(REPO / "manifests" / "outgroup_manifest.tsv", man,
              ["tag", "species", "taxid", "source", "accession_or_bioproject", "release", "file_role", "url",
               "local_path", "download_date_utc", "bytes", "md5", "publisher_md5_check", "sha256",
               "n_proteins_in", "n_genes", "n_longest_isoform", "n_low_complexity_removed", "n_genes_final"])

    # ---------------- completeness (same columns as results/adhesome/proteome_completeness.tsv + set, compleasm_run)
    core = read_tsv(REPO / "results" / "adhesome" / "proteome_completeness.tsv")
    cols = list(core[0].keys()) + ["set", "compleasm_run"]
    out = []
    for r in core:
        out.append({**r, "set": "core15", "compleasm_run": f"data/interpro/compleasm/{r['species_tag']}/summary.txt"})
    for tag in SPECIES:
        name = tag if tag != "fhep" else f"fhep__{chosen}"
        b = busco(name, required=False)
        if b is None:
            continue
        n = stats[f"data/outgroups/{tag}" if tag != "fhep" else
                  f"data/outgroups/candidates/fasciola_hepatica.{chosen}/fhep"]["n_genes_final"]
        out.append(dict(species_tag=tag, busco_S=b["S"], busco_D=b["D"], busco_F=b["F"], busco_M=b["M"],
                        busco_C=b["C"], n_genes=n, group=SPECIES[tag][4], set="outgroup",
                        compleasm_run=f"data/outgroups/compleasm/{name}/summary.txt"))
    write_tsv(REPO / "results" / "adhesome" / "outgroups" / "outgroup_completeness.tsv", out, cols)
    for r in out[len(core):]:
        print(r["species_tag"], r["busco_C"], r["busco_F"], r["busco_M"], r["n_genes"])
    return 0


if __name__ == "__main__":
    sys.exit(main())
