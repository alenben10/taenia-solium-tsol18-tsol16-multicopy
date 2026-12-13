"""ts_data_sources - All data used: accessions, releases, checksums.

One row per record of the generated accession table of S3-25 (registry: public_data_accessions =
manifests/public_data_accessions.tsv, written by workflow/repo_tools/build_public_data_accessions.py from the
manifests): every genome, gene set, read run, RNA-seq run, EST library, published sequence, database release and
structure model. Columns: data type; species; accession (with secondary accessions); database; release or retrieval
date; md5; what it is used for; stage that uses it; included (yes / no with reason); citation.
Rows: data types in a fixed order, then species in the canonical order (consistency_rules section 1; organisms outside
the catalogue after it, alphabetically), then accession. Table 1 and the data-availability statement read from it.
"""
from __future__ import annotations

import re
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import _tablesA as A  # noqa: E402
from _tablesA import NA, NS, figio, sem  # noqa: E402
import tablelib  # noqa: E402

KEY = "ts_data_sources"
TID = tablelib.product_id(KEY)   # file / product id from figures/FIGURE_SET_FINAL.tsv

TITLE = "All data used: accessions, releases, checksums"
TYPE_ORDER = ["genome_assembly", "genome_annotation", "annotation_proteins", "annotation_cds", "annotation_transcripts",
              "annotation_translated_cds", "assembly_report", "assembly_stats", "fcs_contamination_report",
              "reference_proteome", "reference_proteome_gene_map", "genomic_run", "long_read_run", "bisulfite_run",
              "rnaseq_run", "est_library", "nucleotide_record", "protein_record", "structure_model",
              "domain_database", "protein_database_release", "protein_signature_release", "signature_release_check",
              "interpro_entry_records", "busco_lineage", "model_weights", "release_readme"]


TYPE_WORDS = {"rnaseq_run": "RNA-seq run", "est_library": "EST library", "fcs_contamination_report":
              "FCS contamination report", "busco_lineage": "BUSCO lineage", "annotation_cds": "annotation, coding "
              "sequences", "annotation_translated_cds": "annotation, translated coding sequences"}


def _species(org: str):
    org = str(org).strip()
    if not org:
        return None, (999, "")
    short = re.sub(r"\s*\(.*\)$", "", org)
    try:
        sp = sem.species_entry(short)
        return sp.full, (sp.order, "")
    except KeyError:
        return short, (900, short)


STAGE_WORDS = {"antigen family": "oncosphere-antigen family (OAF)", "adhesome": "adhesion-domain repertoire",
               "xspecies expression": "cross-species expression"}


def _stage(s: str) -> str:
    m = re.fullmatch(r"(\d+b?)_(.+)", str(s))
    if not m:
        return str(s)
    w = m.group(2).replace("_", " ")
    return f"stage {m.group(1)}, {STAGE_WORDS.get(w, w)}"


def _words(s: str, lengths: dict, accession: str) -> str:
    """free text of the manifests in the paper's words"""
    s = A.translate(s)
    s = re.sub(r"~(\d+(?:\.\d+)?)x\b", r"mean depth about \1", s)
    s = s.replace("adhesome candidates", "adhesion-domain genes")
    s = re.sub(r"\((\d+b?)_[a-z_]+\)", r"(stage \1)", s)                      # (07_run) -> (stage 07)
    s = re.sub(r"\s*\([^()]*(?:\.py|\.fa|\.gb|\.tsv|data/|results/)[^()]*\)", "", s)   # file names and paths
    s = re.sub(r"\s*\b[\w./-]+\.(?:py|tsv|fa|gb|gz)\b", "", s)
    s = s.replace(" -> ", " to ")
    s = re.sub(r";?\s*\b(?:later agent|Task \d+)\b", "", s).replace("()", "").replace("( ", "(")
    s = re.sub(r"\(\s*;\s*", "(", s)
    s = re.sub(r":\s*$", "", s.strip()).replace(": (", " (")
    s = re.sub(r"\b[a-z][a-z0-9]*(?:_[a-z0-9]+)+\b", lambda m: m.group(0).replace("_", " "), s)
    if "TSO45-4B" in s:
        n = lengths.get(accession)
        s = s.replace("TSO45-4B", "TSO45-4B (152-aa transcript)" if n == 152 else
                      "TSO45-4-type two-FnIII product" + (f" ({n} aa)" if n else ""))
    return s


def main():
    acc = figio.load("public_data_accessions", dtype=str, keep_default_na=False)
    seeds = figio.load("uniprot_seed_set")
    pubs = figio.load("published_antigen_sequences")
    lengths = {str(a): int(n) for a, n in zip(seeds.accession, seeds.length)}
    lengths.update({str(a): int(n) for a, n in zip(pubs.accession, pubs.protein_length) if str(n).isdigit()})
    unknown = sorted(set(acc.data_type) - set(TYPE_ORDER))
    order = TYPE_ORDER + unknown
    rows = []
    for _, r in acc.iterrows():
        sp, skey = _species(r.organism)
        acc_txt = r.accession + (f" ({r.secondary_accession.replace(';', '; ')})" if r.secondary_accession else "")
        rel = r.release_or_version
        date = r.retrieval_date[:10] if r.retrieval_date else ""
        reldate = "; ".join(x for x in (rel, f"retrieved {date}" if date else "") if x)
        cit = r.citation if r.citation and not r.citation.startswith("TODO") else NS
        inc = r.included
        rows.append(dict(_k=(order.index(r.data_type), skey, r.accession, r.consuming_stage),
                         data_type=TYPE_WORDS.get(r.data_type, r.data_type.replace("_", " ")), species=sp if sp else NA, accession=acc_txt,
                         database=r.database, release=reldate if reldate else NS,
                         md5=r.md5.replace(";", "; ") if r.md5 else NS, used_for=_words(r.used_for, lengths, r.accession) if r.used_for else NS,
                         stage=_stage(r.consuming_stage), included=_words(inc, lengths, r.accession) if inc else NS, citation=cit))
    rows.sort(key=lambda d: d["_k"])
    cols = ["data_type", "species", "accession", "database", "release", "md5", "used_for", "stage", "included",
            "citation"]
    df = A.frame(rows, cols)
    n_cit = sum(1 for r in rows if r["citation"] is NS)
    labels = {"data_type": "Data type", "species": "Species", "accession": "Accession (secondary accessions)",
              "database": "Database", "release": "Release or version; retrieval date", "md5": "md5 checksum",
              "used_for": "Used for", "stage": "Stage of the workflow that uses it", "included": "Included",
              "citation": "Citation"}
    if n_cit:
        figio.mark_draft(f"{n_cit} records without a citation in the accession table")
    foot = (
        "Generated from the manifests of the workflow (one row per record); {ref:t_material} and the data-availability "
        "statement are read from the same table.",
        "md5: checksum of the downloaded file as recorded at retrieval; none exists for database queries and records "
        "retrieved by accession.",
        "Stage: workflow stage (directory workflow/<stage>) whose scripts read the record. EST, expressed sequence "
        "tag; BUSCO, benchmarking universal single-copy orthologues; FCS, NCBI foreign contamination screen.",
    )
    A.write(TID, df, title=TITLE, footnotes=foot, column_labels=labels, species_columns=("species",),
            identifier_columns=("accession", "md5"))


if __name__ == "__main__":
    figio.main_guard(main, TID)
