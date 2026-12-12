#!/usr/bin/env bash
# Module 13, step 0: archive metadata of the comparator-cestode RNA-seq runs (re-verification of the
# accessions, organism, stage labels, layout and replicate structure before anything is downloaded).
#  - ENA filereport (one query per run; the BioProject query of PRJNA307624 omits SRR5032913-18)
#  - NCBI SRA runinfo (CSV, no header) and the full SRA EXPERIMENT_PACKAGE XML (titles, design
#    description, library name, BioSample attributes)
#  - NCBI BioSample XML of every BioSample
#  - DDBJ: the DRA BioSample/Experiment text is the same record as in the NCBI XML (INSDC mirror);
#    the DDBJ search API is also queried for the E. multilocularis runs and stored.
# Outputs: data/xspecies_expression/meta/*, manifests/xspecies_ena_filereport.tsv
# Idempotent (existing non-empty files are kept). Usage: 00_fetch_metadata.sh
set -euo pipefail
ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
M="$ROOT/data/xspecies_expression/meta"; mkdir -p "$M"
UA="Mozilla/5.0"
RUNS_TXT="$ROOT/workflow/13_xspecies_expression/runs.txt"
mapfile -t RUNS < <(grep -v '^#' "$RUNS_TXT" | awk 'NF{print $1}')
EU=https://eutils.ncbi.nlm.nih.gov/entrez/eutils
F="run_accession,study_accession,secondary_study_accession,sample_accession,secondary_sample_accession,experiment_accession,experiment_title,sample_title,sample_alias,library_name,library_layout,library_strategy,library_source,library_selection,instrument_model,read_count,base_count,scientific_name,tax_id,fastq_ftp,fastq_md5,fastq_bytes,first_public,study_title"

get() { # url dest
  local url="$1" dest="$2"; [[ -s "$dest" ]] && return 0
  for i in 1 2 3 4 5 6 7 8; do
    if timeout 300 curl -sS -A "$UA" -fL --retry 3 -o "$dest.part" "$url" && [[ -s "$dest.part" ]]; then mv "$dest.part" "$dest"; return 0; fi
    sleep $((i*10)); done
  echo "FAILED $url" >&2; return 1; }

for r in "${RUNS[@]}"; do
  get "https://www.ebi.ac.uk/ena/portal/api/filereport?accession=$r&result=read_run&fields=$F&format=tsv" "$M/ena_$r.tsv" || true
done
# project-level listings (what else the same studies deposited)
for p in PRJNA307624 PRJDB3524 PRJNA754835 PRJNA637398; do
  get "https://www.ebi.ac.uk/ena/portal/api/filereport?accession=$p&result=read_run&fields=$F&format=tsv" "$M/ena_$p.tsv" || true
done
# strain / isolate of the WBPS19 genome assemblies (is the RNA from the genome isolate?)
for p in PRJNA307624 PRJEB122 PRJNA754835 PRJEB124; do
  get "https://www.ebi.ac.uk/ena/portal/api/search?result=assembly&query=study_accession=$p&fields=accession,assembly_name,strain,isolate,sample_accession,scientific_name&format=tsv" "$M/ena_assembly_$p.tsv" || true
done
# papers (Europe PMC full text where open access; PubMed abstract otherwise)
P="$M/papers"; mkdir -p "$P"
for id in PMC4836691 PMC8287169 PMC6191302 PMC8894454; do
  get "https://www.ebi.ac.uk/europepmc/webservices/rest/$id/fullTextXML" "$P/$id.xml" || true; done
get "$EU/efetch.fcgi?db=pubmed&id=33485950&rettype=abstract&retmode=text" "$P/PMID33485950_abstract.txt" || true
ids=$(IFS=,; echo "${RUNS[*]}")
get "$EU/efetch.fcgi?db=sra&id=$ids&rettype=runinfo&retmode=csv" "$M/ncbi_runinfo.csv"
get "$EU/efetch.fcgi?db=sra&id=$ids&retmode=xml" "$M/ncbi_sra_experiments.xml"
bs=$(grep -oE '(SAMN|SAMD|SAMEA)[0-9]+' "$M/ncbi_sra_experiments.xml" | sort -u | paste -sd,)
get "$EU/efetch.fcgi?db=biosample&id=$bs&retmode=xml" "$M/ncbi_biosample.xml"
for r in "${RUNS[@]}"; do
  [[ $r == DRR* ]] && get "https://ddbj.nig.ac.jp/resource/sra-run/$r.json" "$M/ddbj_$r.json" || true
done
# WBPS19 CHECKSUMS (identical copy already in data/annotation/checksums; re-fetched only if absent there)
CK="$ROOT/data/annotation/checksums/ftp.ebi.ac.uk_pub_databases_wormbase_parasite_releases_WBPS19_CHECKSUMS"
[[ -s "$CK" ]] || get https://ftp.ebi.ac.uk/pub/databases/wormbase/parasite/releases/WBPS19/CHECKSUMS "$M/WBPS19_CHECKSUMS"

python3 -I - "$M" "$ROOT/manifests/xspecies_ena_filereport.tsv" "${RUNS[@]}" <<'PY'
import csv, sys, os, glob
m, out, runs = sys.argv[1], sys.argv[2], sys.argv[3:]
# per-run ENA records first, project-level listings as fallback (identical fields)
files = sorted(glob.glob(os.path.join(m, "ena_[SDE]RR*.tsv"))) + sorted(glob.glob(os.path.join(m, "ena_PRJ*.tsv")))
seen = {}
for p in files:
    for x in csv.DictReader(open(p), delimiter="\t"):
        seen.setdefault(x["run_accession"], (x, os.path.basename(p)))
rows, hdr = [], None
for r in runs:
    if r not in seen:
        print(f"WARNING: no ENA record for {r}", file=sys.stderr); continue
    x, src = seen[r]; x = dict(x); x["ena_record_file"] = src
    hdr = hdr or list(x.keys()); rows.append(x)
with open(out, "w", newline="") as o:
    w = csv.DictWriter(o, fieldnames=hdr, delimiter="\t", lineterminator="\n"); w.writeheader(); w.writerows(rows)
print(f"{out}: {len(rows)}/{len(runs)} runs", file=sys.stderr)
PY
echo "metadata ready"
