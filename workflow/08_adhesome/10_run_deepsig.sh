#!/usr/bin/env bash
# DeepSig 1.2.5 (eukaryotic model) signal-peptide prediction on every one-protein-per-gene proteome.
# env: adhesome-deepsig (workflow/08_adhesome/env/adhesome-deepsig.*). Idempotent: skips finished species.
set -euo pipefail
R=$(cd "$(dirname "$0")/../.." && pwd)
THREADS=${THREADS:-4}
OUT=$R/data/topology/deepsig; mkdir -p "$OUT"
source "${ADHESOME_CONDA_BASE:-$(conda info --base)}"/etc/profile.d/conda.sh; conda activate adhesome-deepsig
for tag in ${TAGS:-tsol_wbps tsol_gb tsag tasi tmul htae emul egra hmic mcor sman smed hsap sscr mlig}; do
  f=$R/data/proteomes/$tag.longest_isoform.faa
  [[ -s $OUT/$tag.deepsig.gff3 ]] && { echo "skip $tag"; continue; }
  t0=$(date +%s)
  nice -n 10 deepsig -f "$f" -o "$OUT/$tag.deepsig.gff3.part" -k euk -t "$THREADS" > "$OUT/$tag.log" 2>&1
  mv "$OUT/$tag.deepsig.gff3.part" "$OUT/$tag.deepsig.gff3"
  echo -e "$tag\t$(( $(date +%s)-t0 ))s" >> "$OUT/runtimes.tsv"
done
