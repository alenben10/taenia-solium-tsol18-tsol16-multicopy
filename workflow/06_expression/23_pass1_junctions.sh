#!/usr/bin/env bash
# Brief B, step 23: run 22_junctions.py (genome-wide junctions + fragment statistics, 1 CPU slot each) on
#  - the two existing full-depth egg BAMs data/antigen_family/rnaseq/SRR1466803{2,3}.tsol_wbps.bam
#    (read-only input; HISAT2 2.2.1, same options, no strandness)            (label <run>_full)
#  - with ALSO_PASS1=1: every finished pass-1 BAM lacking a junction table (label <run>); normally
#    20_hisat2_pass1.sh makes these itself in the same CPU allocation as the alignment.
# Output: data/rnaseq/hisat2/junctions/<label>.junctions.tsv.gz / .fragstats.tsv (+ .done marker).
# Resumable; with ALSO_PASS1=1 WAIT=1 it waits for pass-1 BAMs that are not finished yet.
# Usage: 23_pass1_junctions.sh
set -euo pipefail
ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
ENVBIN="${ADHESOME_CONDA_BASE:-$(conda info --base)}"/envs/${ADHESOME_ENV_ADHESOME_QUANT:-adhesome-quant}/bin; export PATH="$ENVBIN:$PATH"
J="$ROOT/data/rnaseq/hisat2/junctions"; mkdir -p "$J"
P1="$ROOT/data/rnaseq/hisat2/pass1"
SLOTS="python3 $ROOT/workflow/06_expression/slots.py"
WAIT="${WAIT:-0}"; ALSO_PASS1="${ALSO_PASS1:-0}"
mapfile -t RUNS < <(python3 -c "
import pandas as pd; d = pd.read_csv('$ROOT/manifests/rnaseq_samples.tsv', sep='\t'); print('\n'.join(d[d.included == 'yes'].run))")
one() {  # bam label
  local bam=$1 lab=$2
  [[ -e "$J/$lab.done" ]] && return 0
  if $SLOTS 1 --tag "B_junc_$lab" -- "$ENVBIN/python3" -I "$ROOT/workflow/06_expression/22_junctions.py" "$bam" "$lab" "$J/$lab"; then
    date -Is > "$J/$lab.done"
  else echo "FAILED $lab"; fi
}
for e in SRR14668032 SRR14668033; do one "$ROOT/data/antigen_family/rnaseq/$e.tsol_wbps.bam" "${e}_full"; done
while [[ "$ALSO_PASS1" == 1 ]]; do
  left=0
  for r in "${RUNS[@]}"; do
    [[ -e "$J/$r.done" ]] && continue
    if [[ -e "$P1/$r.done" ]]; then one "$P1/$r.bam" "$r"; else left=$((left + 1)); fi
  done
  [[ "$WAIT" == 1 && $left -gt 0 ]] || break
  sleep 60
done
echo "pass-1 junction tables: $(ls "$J"/*.done 2>/dev/null | wc -l) done"
