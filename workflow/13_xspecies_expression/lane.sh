#!/usr/bin/env bash
# Module 13 driver: process runs one after the other, so that at most one .sra object and one capped FASTQ set
# per lane is on disk.
#   MODE=quant  (default): download+cap -> fastp+salmon -> keep first 10 M pairs        (steps 02-03)
#   MODE=hisat2          : genome-wide HISAT2 BAMs from the kept 10 M pairs (tmul/egra/emul)  (step 04)
# run_all.sh runs two quant lanes in parallel, then two hisat2 lanes (the brief gives steps 1-4 and 6 priority
# over the locus-level step). Writes data/xspecies_expression/lane_<name>.done / .failed when finished.
# Usage: [MODE=quant|hisat2] lane.sh NAME RUN [RUN ...]
set -uo pipefail
ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
W="$ROOT/workflow/13_xspecies_expression"; D="$ROOT/data/xspecies_expression"
MODE="${MODE:-quant}"
name="$1"; shift; rm -f "$D/lane_$name.done" "$D/lane_$name.failed"
fail=0
for r in "$@"; do
  tag=$(awk -v r="$r" '$1==r{print $2}' "$W/runs.txt")
  echo "=== [$name/$MODE] $r ($tag) $(date +%F' '%T)"
  if [[ "$MODE" == quant ]]; then
    bash "$W/02_download_cap.sh" "$r" || true
    [[ -f "$D/fastq/$r/.ready" ]] || { echo "[$name] $r download failed"; fail=1; continue; }
    until [[ -f "$D/index/salmon_$tag/versionInfo.json" ]]; do sleep 60; done
    bash "$W/03_trim_quant.sh" "$r" || true
    [[ -f "$D/salmon/$r/.done" ]] || { echo "[$name] $r quant failed"; fail=1; continue; }
  else
    [[ "$tag" == hmic ]] && continue
    until [[ -f "$D/index/hisat2_$tag/.done" ]]; do sleep 60; done
    bash "$W/04_hisat2_loci.sh" "$r" || true
    [[ -f "$D/hisat2/$r.genome.done" ]] || { echo "[$name] $r hisat2 failed"; fail=1; }
  fi
done
if [[ $fail == 0 ]]; then touch "$D/lane_$name.done"; else touch "$D/lane_$name.failed"; fi
echo "=== [$name/$MODE] finished $(date +%F' '%T) fail=$fail"
