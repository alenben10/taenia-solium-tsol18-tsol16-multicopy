#!/usr/bin/env bash
# Fetch run-level metadata for all public T. solium RNA-seq runs from ENA
# (filereport: FASTQ URLs + md5) and the linked GEO SOFT records.
# Output: manifests/rnaseq_ena_filereport.tsv (all runs of the four BioProjects,
#         incl. non-RNA-seq runs, which build_manifest.py then flags/drops)
#         data/rnaseq/meta/*.soft, data/rnaseq/meta/ena_tax6204_all_runs.tsv
# Idempotent: re-running overwrites with the current ENA/GEO state.
set -euo pipefail
ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
META="$ROOT/data/rnaseq/meta"; mkdir -p "$META" "$ROOT/manifests"
UA="generic-client/1.0"
PROJECTS=(PRJNA733169 PRJNA1218421 PRJNA1108604 PRJNA328007)
GSES=(GSE175668 GSE288552 GSE266860 GSE84086)
F="run_accession,experiment_accession,sample_accession,secondary_sample_accession,study_accession,secondary_study_accession,sample_alias,sample_title,experiment_title,library_name,library_layout,library_strategy,library_source,library_selection,instrument_platform,instrument_model,read_count,base_count,fastq_ftp,fastq_md5,fastq_bytes,tax_id,scientific_name,first_public,center_name"
fetch() { local url="$1" out="$2"; for i in 1 2 3 4 5 6; do curl -sS -A "$UA" -fL --retry 3 -o "$out.tmp" "$url" && mv "$out.tmp" "$out" && return 0; sleep $((i*10)); done; echo "FAILED $url" >&2; return 1; }
out="$ROOT/manifests/rnaseq_ena_filereport.tsv"; : > "$out.tmp2"
for p in "${PROJECTS[@]}"; do
  fetch "https://www.ebi.ac.uk/ena/portal/api/filereport?accession=$p&result=read_run&fields=$F&format=tsv" "$META/ena_$p.tsv"
  if [[ ! -s "$out.tmp2" ]]; then head -1 "$META/ena_$p.tsv" > "$out.tmp2"; fi
  tail -n +2 "$META/ena_$p.tsv" >> "$out.tmp2"
done
mv "$out.tmp2" "$out"
# Completeness check: every read run under the T. solium taxon (6204)
fetch "https://www.ebi.ac.uk/ena/portal/api/search?result=read_run&query=tax_tree(6204)&fields=run_accession,study_accession,library_strategy,library_source,instrument_model,read_count,sample_title&format=tsv&limit=0" "$META/ena_tax6204_all_runs.tsv"
for g in "${GSES[@]}"; do
  fetch "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=$g&targ=all&form=text&view=full" "$META/$g.soft"
done
echo "runs in filereport: $(($(wc -l < "$out")-1)); transcriptomic runs under taxon 6204: $(awk -F'\t' '$4=="TRANSCRIPTOMIC"' "$META/ena_tax6204_all_runs.tsv" | wc -l)"
