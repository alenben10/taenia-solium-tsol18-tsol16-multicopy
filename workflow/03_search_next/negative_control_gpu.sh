#!/usr/bin/env bash
# DEFINITIVE negative control for search + locus calling (R3-09 / M5 item 4) -- to be run ONLY AFTER the
# production driver (workflow/07_run/run_all_genomes.sh) has finished. NOT run by the validation agent.
#
#   workflow/03_search_next/negative_control_gpu.sh            (from anywhere; paths are repo-relative)
#
# What it does (production pipeline, production parameters, GPU):
#   1. (re)creates the reversed control genome (seeded, identical to the CPU control:
#      make_negative_control_genome.py --target-mb 10 --seed 20261211; 906 contigs, 10,020,689 bp,
#      mito contigs excluded, sequences reversed NOT complemented, names suffixed _rev)
#   2. run_translated_search.sh (copy in 03_search_next; identical except the GPU guard/default) with
#      GPU=1 against the FULL library data/search/targetdb/library_c50 and against the self set
#      -> data/search_validation/negctrl/gpu_full/{negctrl_rev10mb_c50,negctrl_rev10mb_self}/
#   3. locus calling with the ORIGINAL workflow/04_loci/hsp_to_loci.py (and, if present, the revised
#      workflow/04_loci_next/hsp_to_loci.py) for anchor rules E (production) and bits >= 60/68/75, and
#      the summary (loci per Mb overall / clean / high-confidence, with and without the low-complexity
#      flag; Poisson 95 % intervals per 122.4 Mb genome) -> data/search_validation/negctrl/gpu_full/summary*/
#      and results/loci_validation/negctrl_gpu_full_{summary,loci}.tsv
# Expected runtime (inferred from the pilot: 5.1 Mb / 101,689 ORFs took ~31 min with 12 threads on the
# shared GPU): 196,165 ORFs -> ~60 min for c50 (+ pass 2, expected few minutes: reversed ORFs rarely
# saturate), self set ~5 min, locus calling ~2 min. Disk: < 5 GB scratch, < 1 GB kept.
# Guard: refuses to start while data/search/driver.pid is alive or another mmseqs process uses the GPU.
set -euo pipefail
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
REPO="$(cd "${HERE}/../.." && pwd)"
cd "${REPO}"
PIDF=data/search/driver.pid
if [[ -f "${PIDF}" ]] && kill -0 "$(cat "${PIDF}")" 2>/dev/null; then
  echo "REFUSING: production driver PID $(cat "${PIDF}") is alive. Run this after it has finished." >&2; exit 5
fi
if command -v nvidia-smi >/dev/null && nvidia-smi --query-compute-apps=process_name --format=csv,noheader 2>/dev/null | grep -q mmseqs; then
  echo "REFUSING: an mmseqs process is using the GPU." >&2; exit 5
fi
export MMSEQS_BIN="${MMSEQS_BIN:-${ADHESOME_TOOL_MMSEQS:-mmseqs}}" THREADS="${THREADS:-12}" GPU=1
PY="${PYTHON_BIN:-python3}"
NC=data/search_validation/negctrl
OUT="${NC}/gpu_full"; mkdir -p "${OUT}"
G="${NC}/genome/reversed.fna"
if [[ ! -s "${G}" ]]; then
  "${PY}" -B "${HERE}/make_negative_control_genome.py" --genome data/genomes/raw/wbps/taenia_solium.PRJNA170813.WBPS19.genomic.fa.gz \
      --exclude data/search/tsol_wbps.mito_contigs.txt --pilot data/search_validation/pilot/pilot_contigs.txt \
      --target-mb 10 --seed 20261211 --shuffle --outdir "${NC}/genome"
fi
grep -q '^bp_chosen=10020689$' "${NC}/genome/summary.txt" || { echo "control genome differs from the CPU control" >&2; exit 6; }

bash "${HERE}/run_translated_search.sh" negctrl_rev10mb_c50  "${G}" data/search/targetdb/library_c50 "${OUT}"
bash "${HERE}/run_translated_search.sh" negctrl_rev10mb_self "${G}" data/search/targetdb/self_set    "${OUT}"

C50="${OUT}/negctrl_rev10mb_c50/negctrl_rev10mb_c50.hits.tsv.gz"
SELF="${OUT}/negctrl_rev10mb_self/negctrl_rev10mb_self.hits.tsv.gz"
"${PY}" -B "${HERE}/negctrl_summary.py" --hits "${C50}" --self-hits "${SELF}" --genome "${G}" \
    --contigs "${NC}/genome/contigs.tsv" --outdir "${OUT}/summary_orig" --label gpu_full_orig
cp "${OUT}/summary_orig/negctrl_summary.tsv" results/loci_validation/negctrl_gpu_full_summary.tsv
cp "${OUT}/summary_orig/negctrl_loci.tsv" results/loci_validation/negctrl_gpu_full_loci.tsv 2>/dev/null || true
if [[ -f workflow/04_loci_next/hsp_to_loci.py ]]; then
  "${PY}" -B "${HERE}/negctrl_summary.py" --hits "${C50}" --self-hits "${SELF}" --genome "${G}" \
      --contigs "${NC}/genome/contigs.tsv" --outdir "${OUT}/summary_next" --label gpu_full_next \
      --loci-script workflow/04_loci_next/hsp_to_loci.py
  cp "${OUT}/summary_next/negctrl_summary.tsv" results/loci_validation/negctrl_gpu_full_summary_loci_next.tsv
fi
echo "done: results/loci_validation/negctrl_gpu_full_summary.tsv"
