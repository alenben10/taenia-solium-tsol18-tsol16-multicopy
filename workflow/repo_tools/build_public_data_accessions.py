#!/usr/bin/env python3
"""One machine-readable table of every public dataset the v2 study uses (review point S3-25; feeds Table 1 and the
data-availability statement). GENERATED from the existing manifests; never edit the output by hand.

    python -B workflow/repo_tools/build_public_data_accessions.py            # (re)write manifests/public_data_accessions.tsv
    python -B workflow/repo_tools/build_public_data_accessions.py --check    # exit 1 if the committed table != a rebuild
    python -B workflow/repo_tools/build_public_data_accessions.py --summary  # counts per data type / stage / included
    python -B workflow/repo_tools/build_public_data_accessions.py --verify-online 3   # optional ENA md5 spot check (network)
    make accessions                                                          # = the first command

FOR THE FINAL-INTEGRATION LEAD: when a team adds runs or records to one of the source manifests below, just re-run
this script (or `make accessions`) and commit the regenerated table; `--check` (also run by
tests/v2/test_public_data_accessions.py) fails while the table is stale. A NEW kind of manifest needs a new adapter
function here (one function per source; register it in ADAPTERS).

Sources (all tracked in git unless noted; a missing optional source is reported and its rows are skipped):
  manifests/data_manifest.tsv            genomes, annotations, proteomes, UniProt host proteomes, Pfam (stage 01_data)
  manifests/data_bioproject_choice.tsv   which candidate WBPS BioProject was chosen (-> included)
  manifests/outgroup_manifest.tsv        outgroup proteomes (08b_outgroups); outgroup_bioproject_choice.tsv
  manifests/antigen_genome_fetch.tsv     WBPS19 comparator genomes (10_antigen_family)
  manifests/antigen_genome_fetch_r1.tsv  NCBI / WBPS genomes added in round 1 (10_antigen_family)
  manifests/rnaseq_samples.tsv           T. solium RNA-seq runs (06_expression; `included` copied)
  manifests/xspecies_samples.tsv         cross-species RNA-seq runs (13_xspecies_expression); xspecies_fetch_log.tsv dates;
                                         workflow/13_xspecies_expression/runs.txt (-> included)
  manifests/reads_runs.tsv               T. solium genomic runs downloaded (12_reads)
  results/read_based/reads_provenance.tsv  metadata + inclusion decision of every candidate genomic run (12_reads)
  manifests/reads_xspecies_runs.tsv      cross-species genomic / long-read runs (round 2, WP2-B; 12_reads)
  manifests/rnaseq_est_records.tsv       ESTs, aggregated per dbEST library (git-IGNORED, 22.8 MB; when absent the EST
                                         rows of the existing output table are carried over unchanged and a warning printed)
  manifests/rnaseq_est_fetch_log.tsv     EST retrieval date
  manifests/antigen_published_sequences.tsv  GenBank records of published family members (10_antigen_family)
  manifests/antigen_uniprot_seed_set.tsv     UniProt seed records (10_antigen_family)
  manifests/outgroup_gp50_seeds.tsv          UniProt GP50 seed records (08b_outgroups)
  manifests/reads_aux_sequences.tsv, manifests/xspecies_aux_sequences.tsv   auxiliary GenBank records
  manifests/library_queries.tsv, library_download_check.json, library_signature_versions.json,
  data/library/uniprot_release.json      UniProtKB release of the reference library (02_library)
  manifests/adhesome_tool_versions.tsv, data/interpro/dist/*.md5, manifests/repo_interpro_release_check.tsv  InterPro
  envs/EXTERNAL_TOOLS.md (BUSCO/OrthoDB lineage row), results/assembly_qc/completeness.tsv   compleasm lineages
  results/structure/afdb_models.tsv, results/structure/VERSIONS.txt   AlphaFold DB models, ESMFold weights (15_structure)
  workflow/08_adhesome/species_policy.tsv  tag -> species names; data/reads/meta/datasets_report_GCA_*.json  BioProjects
Known gaps (public data used by the code but in no manifest): see GAPS below and `--summary`.

Columns: data_type, organism, accession, secondary_accession, database, source_url, release_or_version,
retrieval_date, md5, sha256, n_records, used_for, consuming_stage (stage_id of workflow/stages.tsv or a workflow/
directory), included (yes / no: reason), citation (from the manifest, else TODO(owner)), source_manifest.
Deterministic: no timestamps of the build itself; rows sorted by (data_type, organism, accession, consuming_stage).
Read-only on everything except the output file. Python stdlib only.
"""
from __future__ import annotations

import argparse
import csv
import json
import re
import sys
import urllib.request
from collections import Counter, defaultdict
from pathlib import Path

sys.dont_write_bytecode = True
REPO = Path(__file__).resolve().parents[2]
OUT = REPO / "manifests" / "public_data_accessions.tsv"
COLUMNS = ["data_type", "organism", "accession", "secondary_accession", "database", "source_url", "release_or_version",
           "retrieval_date", "md5", "sha256", "n_records", "used_for", "consuming_stage", "included", "citation",
           "source_manifest"]
TODO_CITE = "TODO(owner)"
GAPS = [
    ("workflow/06_expression/01_prepare_refs.sh", "Ensembl release 116 Sus scrofa / Homo sapiens cDNA + ncRNA (host decoys), "
     "GenBank AB086256.1, MW718881.1 (T. solium mtDNA), U13369.1 (human rDNA), Taenia rRNA records from an esearch "
     "(data/rnaseq/ref/host/): no manifest; fetched by the script, checksums not recorded in manifests/"),
    ("workflow/12_reads/05_host_screen.sh", "Ensembl release 116 Sus_scrofa.Sscrofa11.1 and Homo_sapiens.GRCh38 genomes "
     "(host screen): md5 written to data/reads/host/host_checksums_verified.tsv (git-ignored), no manifest"),
    ("workflow/08_adhesome (TMbed)", "ProtT5 encoder weights Rostlab/prot_t5_xl_half_uniref50-enc: revision and sha256 "
     "only in envs/EXTERNAL_TOOLS.md (model, not a dataset; not tabulated here)"),
    ("workflow/15_structure, 17_conservation, 18_figures", "not rows of workflow/stages.tsv yet; consuming_stage uses "
     "the workflow directory name"),
]

_SPECIES: dict[str, str] = {}


def rd(rel: str, required: bool = True, comment: str | None = "#") -> list[dict]:
    p = REPO / rel
    if not p.exists():
        if required:
            raise SystemExit(f"missing required source {rel}")
        print(f"WARNING: optional source missing: {rel}", file=sys.stderr)
        return []
    with open(p, encoding="utf-8", newline="") as fh:
        lines = [ln for ln in fh if not (comment and ln.startswith(comment))]
    return list(csv.DictReader(lines, delimiter="\t"))


def species(tag: str) -> str:
    if not _SPECIES:
        for r in rd("workflow/08_adhesome/species_policy.tsv"):
            _SPECIES[r["tag"]] = re.sub(r"\s*\(.*\)\s*$", "", r["species"]).strip()
    return _SPECIES.get(tag, "")


def wbps_species(token: str) -> str:
    g, s = token.split("_", 1)
    return f"{g.capitalize()} {s.replace('_', ' ')}"


def row(**kw) -> dict:
    r = {c: "" for c in COLUMNS}
    for k, v in kw.items():
        if k not in r:
            raise KeyError(k)
        r[k] = "" if v is None else str(v).replace("\t", " ").replace("\n", " ").strip()
    if not r["citation"]:
        r["citation"] = TODO_CITE
    return r


def ncbi_assembly_meta() -> dict:
    meta = {}
    for p in sorted((REPO / "data/reads/meta").glob("datasets_report_GCA_*.json")):
        try:
            rep = json.loads(p.read_text())["reports"][0]
        except Exception:
            continue
        ai = rep.get("assembly_info", {})
        meta[rep.get("accession", p.stem.replace("datasets_report_", ""))] = {
            "organism": rep.get("organism", {}).get("organism_name", ""),
            "bioproject": ai.get("bioproject_accession", ""),
            "biosample": ai.get("biosample", {}).get("accession", ""),
            "release_date": ai.get("release_date", ""),
            "name": ai.get("assembly_name", "")}
    return meta


# ------------------------------------------------------------------------------------------------ adapters
def a_data_manifest() -> list[dict]:
    src = "manifests/data_manifest.tsv"
    chosen = {}
    for r in rd("manifests/data_bioproject_choice.tsv"):
        chosen[f"{r['species']}.{r['bioproject']}"] = r["chosen"]
    ncbi = ncbi_assembly_meta()
    out = []
    for r in rd(src):
        if r["kind"] != "download":
            continue  # publisher checksum files and derived files are not public datasets
        path, url, rel = r["local_path"], r["source_url"], r["source_release"]
        fn = path.rsplit("/", 1)[-1]
        kw = dict(release_or_version=rel, retrieval_date=r["retrieval_timestamp_utc"], md5=r["md5"], sha256=r["sha256"],
                  n_records=r["n_sequences"], consuming_stage="01_data", source_url=url, source_manifest=src)
        if "/wbps/" in path:
            m = re.search(r"/([a-z]+_[a-z_]+)\.([A-Za-z0-9_]+)\.WBPS\d+\.", path)
            sp_token, proj = m.group(1), m.group(2)
            kind = (("genome_assembly", "genome sequence") if fn.endswith("genomic.fa.gz") else
                    ("genome_annotation", "gene models (GFF3)") if "annotations.gff3" in fn else
                    ("annotation_proteins", "annotated proteins -> one protein per gene (data/proteomes/)") if "protein.fa" in fn else
                    ("annotation_cds", "annotated CDS") if "CDS_transcripts" in fn else
                    ("annotation_transcripts", "annotated mRNA transcripts") if "mRNA_transcripts" in fn else
                    ("other_file", fn))
            c = chosen.get(f"{sp_token}.{proj}")
            inc = "yes" if c in (None, "yes") else "no: candidate BioProject not chosen (manifests/data_bioproject_choice.tsv)"
            if c == "no" and kind[0] == "genome_annotation":
                used = "considered only: annotation compared to choose the BioProject (rule in data_bioproject_choice.tsv)"
            else:
                used = kind[1]
            out.append(row(data_type=kind[0], organism=wbps_species(sp_token), accession=proj,
                           secondary_accession="", database="WormBase ParaSite", used_for=used, included=inc, **kw))
        elif "/ncbi/" in path:
            acc = re.search(r"(GCA_\d+\.\d+)", path).group(1)
            md = ncbi.get(acc, {})
            kind = (("genome_assembly", "T. solium assembly searched by the translated search (07_run); FCS-cleaned first (01_data)")
                    if fn.endswith("_genomic.fna.gz") and "cds_from_genomic" not in fn else
                    ("genome_annotation", "NCBI gene models of the Mexican assembly (second annotation, artefact checks)")
                    if fn.endswith("_genomic.gff.gz") else
                    ("annotation_proteins", "NCBI annotated proteins (tsol_gb)") if fn.endswith("_protein.faa.gz") else
                    ("annotation_cds", "NCBI CDS") if "cds_from_genomic" in fn else
                    ("annotation_translated_cds", "NCBI translated CDS") if "translated_cds" in fn else
                    ("fcs_contamination_report", "NCBI FCS report applied by workflow/01_data/fcs_clean.py") if "fcs_report" in fn else
                    ("assembly_report", "assembly report") if "assembly_report" in fn else
                    ("assembly_stats", "assembly statistics") if "assembly_stats" in fn else ("other_file", fn))
            sec = ";".join(x for x in (md.get("bioproject"), md.get("biosample")) if x)
            out.append(row(data_type=kind[0], organism=md.get("organism") or "Taenia solium", accession=acc,
                           secondary_accession=sec, database="NCBI GenBank (INSDC)", used_for=kind[1], included="yes",
                           **{**kw, "release_or_version": rel or acc}))
        elif "/uniprot/" in path:
            m = re.search(r"(UP\d+)_(\d+)", fn)
            if m:
                tag = {"9606": "hsap", "9823": "sscr"}.get(m.group(2), "")
                dt = "reference_proteome" if fn.endswith(".fasta.gz") else "reference_proteome_gene_map"
                out.append(row(data_type=dt, organism=species(tag), accession=m.group(1), secondary_accession=f"taxid:{m.group(2)}",
                               database="UniProtKB reference proteomes", used_for="host control proteome (one protein per gene)"
                               if dt == "reference_proteome" else "gene-to-accession map (one protein per gene)",
                               included="yes", **kw))
            else:
                out.append(row(data_type="release_readme", organism="", accession=f"reference_proteomes/{fn}",
                               database="UniProtKB reference proteomes", used_for="release record", included="yes", **kw))
        elif "/pfam/" in path:
            out.append(row(data_type="domain_database", organism="", accession=fn.replace(".gz", ""), database="Pfam",
                           used_for="Pfam-A profile HMMs / metadata (05_domains, 07_run locus domains, 08_adhesome)",
                           included="yes", **{**kw, "release_or_version": rel}))
        else:
            out.append(row(data_type="other_file", accession=fn, used_for="", included="yes", **kw))
    return out


def a_outgroups() -> list[dict]:
    src = "manifests/outgroup_manifest.tsv"
    out = []
    for r in rd(src):
        role = r["file_role"]
        if role.startswith("derived"):
            continue
        cand = role.endswith("_candidate_not_used")
        base = role.replace("_candidate_not_used", "")
        dt = {"protein_fasta": "reference_proteome" if r["source"].startswith("UniProt") else "annotation_proteins",
              "gene2acc": "reference_proteome_gene_map", "annotation_gff3": "genome_annotation"}.get(base, base)
        inc = ("no: candidate BioProject not chosen (manifests/outgroup_bioproject_choice.tsv)" if cand else "yes")
        out.append(row(data_type=dt, organism=r["species"], accession=r["accession_or_bioproject"],
                       secondary_accession=f"taxid:{r['taxid']}", database=r["source"], source_url=r["url"],
                       release_or_version=r["release"], retrieval_date=r["download_date_utc"], md5=r["md5"], sha256=r["sha256"],
                       n_records=r.get("n_proteins_in", ""), used_for="outgroup proteome (Pfam-only layer)",
                       consuming_stage="08b_outgroups", included=inc, source_manifest=src))
    return out


def a_antigen_genomes() -> list[dict]:
    out = []
    src = "manifests/antigen_genome_fetch.tsv"
    for r in rd(src):
        out.append(row(data_type="genome_assembly", organism=wbps_species(r["species"]), accession=r["bioproject"],
                       database="WormBase ParaSite", source_url=r["url"],
                       release_or_version=re.search(r"(WBPS\d+)", r["url"]).group(1), retrieval_date=r["retrieved_utc"],
                       md5=r["md5"], used_for="comparator genome: family loci (genome-level search)",
                       consuming_stage="10_antigen_family", included="yes", source_manifest=src))
    src = "manifests/antigen_genome_fetch_r1.tsv"
    for r in rd(src):
        dt = {"genome": "genome_assembly", "protein": "annotation_proteins", "gff": "genome_annotation",
              "gff3": "genome_annotation"}.get(r["file_kind"], r["file_kind"])
        out.append(row(data_type=dt, organism=r["species"], accession=r["accession"],
                       secondary_accession=r["bioproject"] if r["bioproject"] != r["accession"] else "",
                       database=r["source_db"], source_url=r["source_url"],
                       release_or_version=(r["assembly_name"] if r["assembly_name"] not in ("", "NA") else r["source_db"]),
                       retrieval_date=r["date_checked_utc"], md5=r["md5"], sha256=r["sha256"],
                       n_records=r["local_n_sequences"] if dt == "genome_assembly" else "",
                       used_for=f"round-1 comparator ({r['family_order']}; role {r['role']})",
                       consuming_stage="10_antigen_family", included="yes", source_manifest=src))
    return out


def a_rnaseq() -> list[dict]:
    src = "manifests/rnaseq_samples.tsv"
    out = []
    for r in rd(src):
        strat = r["library_strategy"]
        dt = "rnaseq_run" if strat == "RNA-Seq" else ("bisulfite_run" if strat == "Bisulfite-Seq" else "genomic_run")
        inc = r["included"]
        inc = "yes" if inc == "yes" else f"no: {r['flags']}".strip()
        sec = ";".join(x for x in (r["bioproject"], r["biosample"], r["experiment"], r["geo_sample"]) if x)
        cite = f"{r['paper']}; doi:{r['doi']}" if r["doi"] else r["paper"]
        out.append(row(data_type=dt, organism="Taenia solium", accession=r["run"], secondary_accession=sec,
                       database="SRA/ENA", source_url=r["fastq_url"], release_or_version=f"first public {r['first_public']}",
                       md5=r["fastq_md5"], n_records=r["read_count"],
                       used_for=f"stage-resolved expression: {r['stage_group']}" if inc == "yes" else "screened, not quantified",
                       consuming_stage="06_expression", included=inc, citation=cite, source_manifest=src))
    return out


def a_xspecies() -> list[dict]:
    src = "manifests/xspecies_samples.tsv"
    used = set()
    p = REPO / "workflow/13_xspecies_expression/runs.txt"
    for ln in p.read_text().splitlines():
        if ln.strip() and not ln.startswith("#"):
            used.add(ln.split("\t")[0].strip())
    dates = {r["run"]: r["date_utc"] for r in rd("manifests/xspecies_fetch_log.tsv", required=False)}
    out = []
    for r in rd(src):
        cite = f"{r['paper']}; doi:{r['paper_doi']}" if r["paper_doi"] else r["paper"]
        out.append(row(data_type="rnaseq_run", organism=r["species"], accession=r["run"],
                       secondary_accession=";".join(x for x in (r["bioproject"], r["biosample"], r["experiment"]) if x),
                       database="SRA/ENA", source_url=r["ena_fastq_ftp"], retrieval_date=dates.get(r["run"], ""),
                       md5=r["ena_fastq_md5"], n_records=r["spots_ena"],
                       used_for=f"cross-species stage expression: {r['stage']}", consuming_stage="13_xspecies_expression",
                       included="yes" if r["run"] in used else "no: not in workflow/13_xspecies_expression/runs.txt",
                       citation=cite, source_manifest=src))
    return out


def a_reads() -> list[dict]:
    src_runs, src_prov = "manifests/reads_runs.tsv", "results/read_based/reads_provenance.tsv"
    prov = {r["run"]: r for r in rd(src_prov, required=False)}
    runs = {r["run"]: r for r in rd(src_runs)}
    out = []
    for run in sorted(set(runs) | set(prov)):
        r, p = runs.get(run, {}), prov.get(run, {})
        strat = p.get("library_strategy", "")
        dt = "bisulfite_run" if strat == "Bisulfite-Seq" else "genomic_run"
        dec = p.get("used_in_this_study", "")
        inc = "yes" if run in runs else ("no: " + dec[3:].strip() if dec.lower().startswith("no") else f"no: {dec}")
        plat = " ".join(x for x in (p.get("platform", ""), p.get("instrument", "")) if x)
        out.append(row(data_type=dt, organism=p.get("organism", "Taenia solium"), accession=run,
                       secondary_accession=";".join(x for x in (p.get("bioproject"), p.get("biosample"), p.get("experiment")) if x),
                       database="SRA/ENA", source_url=r.get("url") or p.get("sra_url", ""),
                       release_or_version=f"released {p['release_date']}" if p.get("release_date") else "",
                       retrieval_date=r.get("download_date", ""),
                       md5=r.get("sra_md5_published") or p.get("sra_file_md5", ""),
                       n_records=r.get("spots_in_sra_metadata") or p.get("spots", ""),
                       used_for=(f"T. solium genomic reads ({plat}): read depth, copy number, variants; {dec}" if run in runs
                                 else f"candidate genomic run ({plat}) screened"),
                       consuming_stage="12_reads", included=inc,
                       source_manifest=src_runs if run in runs else src_prov))
    src = "manifests/reads_xspecies_runs.tsv"
    for r in rd(src, required=False):
        lr = r["platform"].upper().startswith("PACBIO")
        out.append(row(data_type="long_read_run" if lr else "genomic_run", organism=r["species"], accession=r["run"],
                       secondary_accession=";".join(x for x in (r["assembly_bioproject"], r["biosample"]) if x),
                       database="SRA/ENA", source_url=r["url"], retrieval_date=r["date"], md5=r["md5_published"],
                       n_records=r["spots"], used_for=f"cross-species genomic reads ({r['platform']}): {r['purpose']}",
                       consuming_stage="12_reads",
                       included="yes" if r["status"] == "PASS" else f"no: download status {r['status']}",
                       source_manifest=src))
    return out


def a_est(existing: list[dict]) -> list[dict]:
    src = "manifests/rnaseq_est_records.tsv"
    if not (REPO / src).exists():
        kept = [r for r in existing if r["data_type"] == "est_library"]
        print(f"WARNING: {src} is absent (git-ignored); {len(kept)} EST rows carried over from the existing table",
              file=sys.stderr)
        return kept
    log = rd("manifests/rnaseq_est_fetch_log.tsv", required=False)
    date = log[0]["time"][:10] if log else ""
    groups = defaultdict(list)
    for r in rd(src):
        groups[(r["clone_lib"], r["bioproject"])].append(r)
    out = []
    for (lib, bp), rs in groups.items():
        m = re.match(r"(SAMN\d+)\s*(.*)", lib)
        acc, name = (m.group(1), m.group(2)) if m else (lib, "")
        stages = Counter(r["stage_group_est"] for r in rs)
        out.append(row(data_type="est_library", organism="Taenia solium", accession=acc,
                       secondary_accession=";".join(x for x in (bp, f"library: {name}" if name else "") if x),
                       database="GenBank dbEST (INSDC)", source_url=f"https://www.ncbi.nlm.nih.gov/biosample/{acc}",
                       retrieval_date=date, n_records=len(rs),
                       used_for="EST evidence (splice / stage support): " + ", ".join(f"{k} {v}" for k, v in sorted(stages.items())),
                       consuming_stage="06_expression", included="yes", source_manifest=src))
    return out


def a_genbank_records() -> list[dict]:
    out = []
    src = "manifests/antigen_published_sequences.tsv"
    recs = defaultdict(list)
    for r in rd(src):
        recs[r["accession"]].append(r)
    for acc, rs in recs.items():
        r0 = rs[0]
        prots = sorted({r["protein_id"] for r in rs if r["protein_id"]})
        out.append(row(data_type="nucleotide_record", organism=r0["organism"], accession=acc,
                       secondary_accession=";".join(prots), database="GenBank (INSDC)",
                       source_url=f"https://www.ncbi.nlm.nih.gov/nuccore/{acc}", retrieval_date=r0["retrieved_utc"],
                       n_records=len(rs), used_for=f"published family sequence ({r0['used_for']}; {len(rs)} CDS)",
                       consuming_stage="10_antigen_family", included="yes", citation=r0["reference"], source_manifest=src))
    src = "manifests/reads_aux_sequences.tsv"
    aux = defaultdict(lambda: {"paths": [], "md5": "", "url": "", "used": ""})
    for r in rd(src, required=False):
        accs = [a for a in r["accessions"].split(",") if a]
        for a in accs:
            d = aux[a]
            d["paths"].append(r["path"])
            d["used"] = d["used"] or r["used_by"]
            d["url"] = d["url"] or (r["url"] if len(accs) == 1 else f"https://www.ncbi.nlm.nih.gov/nuccore/{a}")
            if len(accs) == 1:
                d["md5"] = r["md5"]
    for a, d in aux.items():
        out.append(row(data_type="nucleotide_record", organism="", accession=a, database="GenBank/RefSeq (INSDC)",
                       source_url=d["url"], md5=d["md5"], n_records=1,
                       used_for=f"auxiliary reference: {d['used']} ({', '.join(sorted(set(p.rsplit('/', 1)[-1] for p in d['paths'])))})",
                       consuming_stage="12_reads", included="yes", source_manifest=src))
    src = "manifests/xspecies_aux_sequences.tsv"
    for r in rd(src, required=False):
        out.append(row(data_type="nucleotide_record", organism="", accession=r["accession"], secondary_accession=r["label"],
                       database="GenBank/RefSeq (INSDC)", source_url=r["url"], retrieval_date=r["date"], md5=r["md5"],
                       n_records=1, used_for=f"auxiliary reference: {r['used_by']}", consuming_stage="13_xspecies_expression",
                       included="yes", source_manifest=src))
    return out


def a_uniprot_records() -> list[dict]:
    out = []
    src = "manifests/antigen_uniprot_seed_set.tsv"
    for r in rd(src):
        out.append(row(data_type="protein_record", organism=re.sub(r"\s*\(.*\)$", "", r["organism"]), accession=r["accession"],
                       database="UniProtKB", source_url=f"https://rest.uniprot.org/uniprotkb/{r['accession']}",
                       release_or_version=r["uniprot_release"], n_records=1,
                       used_for=f"family seed set ({r['seed_subfamily']}; {r['protein_name']})",
                       consuming_stage="10_antigen_family", included="yes", source_manifest=src))
    src = "manifests/outgroup_gp50_seeds.tsv"
    for r in rd(src, required=False):
        out.append(row(data_type="protein_record", organism=re.sub(r"\s*\(.*\)$", "", r["organism"]), accession=r["accession"],
                       database="UniProtKB", source_url=r["url"], release_or_version=r["uniprot_release"],
                       retrieval_date=r["retrieved_utc"], sha256=r["sha256_fasta_file"], n_records=1,
                       used_for=f"GP50 seed ({r['protein_name']})", consuming_stage="08b_outgroups", included="yes",
                       citation=f"PMID:{r['pubmed']}" if r.get("pubmed") else "", source_manifest=src))
    return out


def a_releases() -> list[dict]:
    out = []
    rel = json.loads((REPO / "data/library/uniprot_release.json").read_text())
    q = rd("manifests/library_queries.tsv")
    chk = json.loads((REPO / "manifests/library_download_check.json").read_text())
    n_q = len(chk.get("per_query_counts", {}))
    out.append(row(data_type="protein_database_release", accession=f"UniProtKB {rel['release']}",
                   database="UniProtKB (Swiss-Prot + TrEMBL)", source_url="https://rest.uniprot.org/uniprotkb/search",
                   release_or_version=f"{rel['release']} (released {rel['release_date']})",
                   retrieval_date=f"{min(r['utc_timestamp'] for r in q)} .. {max(r['utc_timestamp'] for r in q)}",
                   n_records=chk.get("union_of_query_lists", ""),
                   used_for=(f"adhesion reference library: {n_q} accession-list queries (data/library/queries/*.acc.txt.gz), "
                             f"{len(q)} logged REST calls (manifests/library_queries.tsv); deposit first (cannot be re-queried)"),
                   consuming_stage="02_library", included="yes",
                   source_manifest="data/library/uniprot_release.json;manifests/library_queries.tsv;manifests/library_download_check.json"))
    sig = json.loads((REPO / "manifests/library_signature_versions.json").read_text())
    for key, label in (("pfam", "Pfam"), ("interpro", "InterPro")):
        if key in sig:
            out.append(row(data_type="signature_release_check", accession=f"{label} {sig[key]['version']}",
                           database=f"{label} (via UniProt REST release metadata)", source_url="https://rest.uniprot.org",
                           release_or_version=f"{sig[key]['version']} (released {sig[key]['releaseDate'][:10]})",
                           used_for="signature versions in force when the library was queried (Pfam/InterPro cross-references)",
                           consuming_stage="02_library", included="yes",
                           source_manifest="manifests/library_signature_versions.json"))
    tv = {r["tool"]: r for r in rd("manifests/adhesome_tool_versions.tsv")}
    if "InterProScan" in tv:
        md5f = sorted((REPO / "data/interpro/dist").glob("*.md5"))
        md5 = md5f[0].read_text().split()[0] if md5f else ""
        ver = tv["InterProScan"]["version"]
        m = re.match(r"(\S+) \(InterPro ([\d.]+)", ver)
        out.append(row(data_type="protein_signature_release", accession=f"InterPro {m.group(2) if m else ''}".strip(),
                       database="InterPro (member databases bundled with InterProScan)",
                       source_url="http://ftp.ebi.ac.uk/pub/software/unix/iprscan/5/",
                       release_or_version=ver, md5=md5,
                       used_for="InterProScan annotation of the adhesome candidates (md5 = InterProScan tarball)",
                       consuming_stage="08_adhesome", included="yes",
                       source_manifest="manifests/adhesome_tool_versions.tsv;data/interpro/dist/*.md5"))
    chk_rows = rd("manifests/repo_interpro_release_check.tsv", required=False)
    if chk_rows:
        out.append(row(data_type="interpro_entry_records", accession="InterPro 111.0 entries",
                       database="InterPro REST API", source_url="https://www.ebi.ac.uk/interpro/api/entry/interpro/",
                       release_or_version="111.0 (compared with 109.0)", n_records=len(chk_rows),
                       used_for="release check of the InterPro entries named in config/adhesion_families.tsv (data/interpro/api/*.json)",
                       consuming_stage="08_adhesome", included="yes", source_manifest="manifests/repo_interpro_release_check.tsv"))
    # compleasm / BUSCO lineages: names + dates + md5 from envs/EXTERNAL_TOOLS.md, lineages used from completeness.tsv
    ext = (REPO / "envs/EXTERNAL_TOOLS.md").read_text(encoding="utf-8")
    line = next((ln for ln in ext.splitlines() if ln.startswith("| BUSCO/OrthoDB lineages")), "")
    cells = [c.strip() for c in line.split("|")]
    if line and len(cells) > 6:
        lins = re.findall(r"`(\w+_odb\d+)` (\d{4}-\d{2}-\d{2})", cells[2])
        md5s = re.findall(r"`([0-9a-f]{32})`", cells[5])
        url = re.search(r"(https?://\S+)", cells[3])
        used = set()
        for r in rd("results/assembly_qc/completeness.tsv", required=False):
            for v in r.values():
                used.update(re.findall(r"\b\w+_odb1[02]\b", v or ""))
        for i, (lin, date) in enumerate(lins):
            stage = "07_run" if lin in used else "08_adhesome"
            out.append(row(data_type="busco_lineage", accession=lin, database="BUSCO / OrthoDB lineage datasets",
                           source_url=url.group(1) if url else "", release_or_version=date,
                           md5=md5s[i] if i < len(md5s) else "",
                           used_for="compleasm completeness (" + ("assemblies, results/assembly_qc/completeness.tsv" if lin in used
                                                                  else "proteome / outgroup BioProject choice") + ")",
                           consuming_stage=stage, included="yes", source_manifest="envs/EXTERNAL_TOOLS.md;results/assembly_qc/completeness.tsv"))
    return out


def a_structure() -> list[dict]:
    out = []
    src = "results/structure/afdb_models.tsv"
    vers = {}
    vp = REPO / "results/structure/VERSIONS.txt"
    if vp.exists():
        for ln in vp.read_text().splitlines():
            f = ln.split("\t")
            if len(f) >= 2:
                vers.setdefault(f[0], f[1:])
    fetched = re.search(r"fetched (\S+?)\)", " ".join(vers.get("alphafold_db_model_version", [""])))
    for r in rd(src, required=False):
        if not r.get("entry_id") or r["entry_id"] == "NA":
            continue
        out.append(row(data_type="structure_model", accession=r["entry_id"], secondary_accession=r["accession"],
                       database="AlphaFold Protein Structure Database", source_url=r["pdb_url"],
                       release_or_version=f"model v{r['model_version']} ({r['model_created']})",
                       retrieval_date=fetched.group(1) if fetched else "", sha256=r["sha256"], n_records=1,
                       used_for="reference structure (ESMFold calibration / comparison)", consuming_stage="15_structure",
                       included="yes", source_manifest=src))
    if "esmfold_repository" in vers:
        w = vers.get("esmfold_weight_file", [""])
        out.append(row(data_type="model_weights", accession=vers["esmfold_repository"][0],
                       database="Hugging Face Hub", source_url=f"https://huggingface.co/{vers['esmfold_repository'][0]}",
                       release_or_version=f"revision {vers.get('esmfold_revision', [''])[0]}",
                       sha256=vers.get("esmfold_weight_sha256", [""])[0],
                       used_for=f"ESMFold structure prediction ({w[0]})", consuming_stage="15_structure", included="yes",
                       source_manifest="results/structure/VERSIONS.txt"))
    return out


ADAPTERS = [a_data_manifest, a_outgroups, a_antigen_genomes, a_rnaseq, a_xspecies, a_reads, a_genbank_records,
            a_uniprot_records, a_releases, a_structure]
TYPE_ORDER = ["genome_assembly", "genome_annotation", "annotation_proteins", "annotation_cds", "annotation_translated_cds",
              "annotation_transcripts", "assembly_report", "assembly_stats", "fcs_contamination_report", "reference_proteome",
              "reference_proteome_gene_map", "release_readme", "protein_database_release", "signature_release_check",
              "protein_signature_release", "interpro_entry_records", "domain_database", "busco_lineage", "rnaseq_run",
              "genomic_run", "long_read_run", "bisulfite_run", "est_library", "nucleotide_record", "protein_record",
              "structure_model", "model_weights"]


def read_existing(path: Path) -> list[dict]:
    if not path.exists():
        return []
    with open(path, encoding="utf-8", newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def build(existing: list[dict]) -> list[dict]:
    rows = []
    for fn in ADAPTERS:
        rows += fn()
    rows += a_est(existing)
    order = {t: i for i, t in enumerate(TYPE_ORDER)}
    rows.sort(key=lambda r: (order.get(r["data_type"], 99), r["data_type"], r["organism"], r["accession"],
                             r["consuming_stage"], r["source_url"]))
    seen = Counter((r["data_type"], r["accession"], r["consuming_stage"]) for r in rows)
    dup = [k for k, v in seen.items() if v > 1]
    if dup:
        raise SystemExit(f"duplicate (data_type, accession, consuming_stage): {dup[:10]}")
    return rows


def render(rows: list[dict]) -> str:
    out = ["\t".join(COLUMNS)]
    for r in rows:
        out.append("\t".join(r[c] for c in COLUMNS))
    return "\n".join(out) + "\n"


def summary(rows: list[dict]) -> str:
    lines = ["data_type\tconsuming_stage\tn_rows\tn_included\tn_excluded"]
    c = defaultdict(lambda: [0, 0, 0])
    for r in rows:
        k = (r["data_type"], r["consuming_stage"])
        c[k][0] += 1
        c[k][1 if r["included"] == "yes" else 2] += 1
    for (t, s), (n, i, e) in sorted(c.items()):
        lines.append(f"{t}\t{s}\t{n}\t{i}\t{e}")
    lines.append(f"TOTAL\t\t{len(rows)}\t{sum(v[1] for v in c.values())}\t{sum(v[2] for v in c.values())}")
    lines.append("")
    lines.append("Known gaps (public data used by code but in no manifest):")
    lines += [f"  - {w}: {g}" for w, g in GAPS]
    return "\n".join(lines)


def verify_online(rows: list[dict], n: int) -> int:
    """ENA spot check of the first n runs (sorted) that carry a FASTQ md5: compares fastq_md5. Network; optional."""
    cand = [r for r in rows if r["data_type"] == "rnaseq_run" and r["md5"]][:n]
    bad = 0
    for r in cand:
        url = ("https://www.ebi.ac.uk/ena/portal/api/filereport?result=read_run&fields=run_accession,fastq_md5"
               f"&accession={r['accession']}")
        got = None
        for _ in range(3):
            try:
                with urllib.request.urlopen(url, timeout=60) as fh:
                    lines = fh.read().decode().strip().splitlines()
                got = lines[1].split("\t")[1] if len(lines) > 1 else ""
                break
            except Exception as e:  # noqa: BLE001
                got = f"ERROR {e}"
        ok = got is not None and sorted(got.split(";")) == sorted(r["md5"].split(";"))
        bad += 0 if ok else 1
        print(f"{r['accession']}\t{'ok' if ok else 'MISMATCH'}\ttable={r['md5']}\tena={got}")
    return 1 if bad else 0


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--out", type=Path, default=OUT)
    ap.add_argument("--check", action="store_true", help="exit 1 if --out differs from a rebuild (writes nothing)")
    ap.add_argument("--summary", action="store_true", help="print counts per data type and stage, and the known gaps")
    ap.add_argument("--verify-online", type=int, default=0, metavar="N", help="ENA md5 spot check of N runs (network)")
    a = ap.parse_args(argv)
    existing = read_existing(a.out)
    rows = build(existing)
    text = render(rows)
    if a.summary:
        print(summary(rows))
    if a.verify_online:
        return verify_online(rows, a.verify_online)
    if a.check:
        old = a.out.read_text(encoding="utf-8") if a.out.exists() else ""
        if old == text:
            print(f"OK: {a.out.name} is up to date ({len(rows)} rows)")
            return 0
        oldset, newset = set(old.splitlines()[1:]), set(text.splitlines()[1:])
        print(f"STALE: {a.out.name} differs from a rebuild: {len(newset - oldset)} rows new/changed, "
              f"{len(oldset - newset)} rows gone/changed. Re-run: python -B workflow/repo_tools/build_public_data_accessions.py")
        for ln in sorted(newset - oldset)[:10]:
            print("  + " + ln[:200])
        for ln in sorted(oldset - newset)[:10]:
            print("  - " + ln[:200])
        return 1
    a.out.write_text(text, encoding="utf-8")
    print(f"wrote {a.out.relative_to(REPO) if a.out.is_relative_to(REPO) else a.out}: {len(rows)} rows")
    return 0


if __name__ == "__main__":
    sys.exit(main())
