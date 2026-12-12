#!/usr/bin/env bash
# Proteome completeness: compleasm (BUSCO-compatible) protein mode, metazoa_odb12, on each
# one-protein-per-gene proteome. env: adhesome (compleasm 0.2.10, hmmer). Idempotent.
# hmmsearch: compleasm looks for a file called 'hmmsearch' in its own directory, then RECURSIVELY in the
# current directory, and only then on $PATH; started from the repository root it would pick up the HMMER 2.3.2
# binary inside data/interpro/interproscan-*/bin/. The script therefore runs compleasm from an empty directory
# and names the env's HMMER 3 hmmsearch explicitly (as workflow/08_adhesome/outgroups/02_run_compleasm.sh).
# The 15 stored runs (2026-12-11) used <conda>/envs/adhesome/bin/hmmsearch, HMMER 3.4, as recorded
# in every metazoa_odb12_hmmsearch_output/*.out (fix of 2026-12-12; results unchanged).
set -euo pipefail
R=$(cd "$(dirname "$0")/../.." && pwd)
THREADS=${THREADS:-4}
LIB=$R/data/interpro/compleasm_lib      # lineage files (housed under data/interpro/ = this module's data dir)
OUT=$R/data/interpro/compleasm; mkdir -p "$OUT" "$LIB"
source "${ADHESOME_CONDA_BASE:-$(conda info --base)}"/etc/profile.d/conda.sh; conda activate adhesome
HMMSEARCH=$(command -v hmmsearch)
[[ "$("$HMMSEARCH" -h 2>&1)" == *"HMMER 3"* ]] || { echo "hmmsearch on PATH is not HMMER 3: $HMMSEARCH" >&2; exit 1; }
mkdir -p "$OUT/.cwd"
for tag in ${TAGS:-tsol_wbps tsol_gb tsag tasi tmul htae emul egra hmic mcor sman smed mlig hsap sscr}; do
  [[ -s $OUT/$tag/summary.txt ]] && { echo "skip $tag"; continue; }
  t0=$(date +%s)
  (cd "$OUT/.cwd" && nice -n 10 compleasm protein -p "$R/data/proteomes/$tag.longest_isoform.faa" -l metazoa -L "$LIB" \
       -o "$OUT/$tag" -t "$THREADS" --hmmsearch_execute_path "$HMMSEARCH") > "$OUT/$tag.log" 2>&1
  echo -e "$tag\t$(( $(date +%s)-t0 ))s" >> "$OUT/runtimes.tsv"
done
