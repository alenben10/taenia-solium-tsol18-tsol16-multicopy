#!/usr/bin/env bash
# InterProScan 5.78-109.0 on the CANDIDATE proteins of each gene set (02_select_ips_candidates.py;
# full proteomes are not affordable, see README), in chunks of $CHUNK proteins,
# T. solium and taeniids first. Member analyses: $APPL. Output: data/interpro/out/<tag>/chunk_*.tsv,
# concatenated to data/interpro/<tag>.ips.tsv.gz when all chunks of a species are done.
# Idempotent / resumable (finished chunks are skipped).
# Fully local (-dp, the default here): the EBI pre-calculated match lookup service did not answer for
# 5.78-109.0 (version check failed in the timing test), so nothing is sent to EBI. LOOKUP=1 re-enables it.
# Pfam is NOT re-run here: the Pfam 39.0 GA scan of workflow/05_domains is the Pfam evidence.
set -euo pipefail
R=$(cd "$(dirname "$0")/../.." && pwd)
V=5.78-109.0
IPS=$R/data/interpro/interproscan-$V/interproscan.sh
APPL=${APPL:-SMART,ProSiteProfiles,CDD,Gene3D,SUPERFAMILY,PANTHER}
CPU=${CPU:-6}; CHUNK=${CHUNK:-500}
TAGS=${TAGS:-tsol_wbps tsol_gb tsag tasi tmul htae emul egra hmic mcor sman smed hsap sscr mlig}
LOOKUP=${LOOKUP:-0}; EXTRA=""; [[ $LOOKUP == 0 ]] && EXTRA="-dp"
source "${ADHESOME_CONDA_BASE:-$(conda info --base)}"/etc/profile.d/conda.sh
for tag in $TAGS; do
  O=$R/data/interpro/out/$tag; mkdir -p "$O"
  [[ -s $R/data/interpro/$tag.ips.tsv.gz ]] && { echo "done $tag"; continue; }
  if [[ ! -e $O/chunks.ok ]]; then
    conda activate adhesome
    seqkit split2 -s "$CHUNK" -O "$O/fa" -f "$R/data/interpro/candidates/$tag.faa" >/dev/null 2>&1
    touch "$O/chunks.ok"
  fi
  conda activate adhesome-ipr
  for fa in "$O"/fa/*.faa; do
    b=$(basename "$fa" .faa)
    [[ -e $O/$b.ok ]] && continue
    t0=$(date +%s)
    mkdir -p "$O/tmp"
    nice -n 10 "$IPS" -i "$fa" -appl "$APPL" -f tsv -iprlookup -dra -cpu "$CPU" $EXTRA \
        -T "$O/tmp/$b" -o "$O/$b.tsv" > "$O/$b.log" 2>&1
    rm -rf "$O/tmp/$b"
    echo -e "$tag\t$b\t$(grep -c '>' "$fa")\t$(( $(date +%s)-t0 ))" >> "$R/data/interpro/runtimes.tsv"
    touch "$O/$b.ok"
  done
  cat "$O"/fa/../*.tsv | gzip > "$R/data/interpro/$tag.ips.tsv.gz.part" && mv "$R/data/interpro/$tag.ips.tsv.gz.part" "$R/data/interpro/$tag.ips.tsv.gz"
done
