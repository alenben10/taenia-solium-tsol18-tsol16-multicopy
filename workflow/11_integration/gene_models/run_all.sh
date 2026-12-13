#!/usr/bin/env bash
# WP-E (gene models, per-member description): reproduces every output in results/integrated/gene_models/.
# Usage (from anywhere):  bash workflow/11_integration/gene_models/run_all.sh [--clean]
#   --clean  removes every output except the external-tool cache work/ (DeepSig / TMbed / PredGPI / module-10
#            classifier results, keyed by the md5 of the protein set; delete work/ too to recompute them, ~8 min).
# Needs conda envs adhesome (python 3.11, pandas, biopython), adhesome-deepsig, adhesome-tmbed (CPU only).
set -euo pipefail
W=$(cd "$(dirname "$0")" && pwd)
R=$(cd "$W/../../.." && pwd)
OUT=${WPE_OUT:-$R/results/integrated/gene_models}
if [[ "${1:-}" == "--clean" ]]; then
  mkdir -p "$OUT"; find "$OUT" -mindepth 1 -maxdepth 1 ! -name work -exec rm -rf {} +
fi
if [[ -n "${CONDA_EXE:-}" ]]; then CB=$(cd "$(dirname "$CONDA_EXE")/.." && pwd); else CB=$(conda info --base); fi
source "$CB/etc/profile.d/conda.sh"
conda activate "${ADHESOME_ENV_ADHESOME:-adhesome}"
export PYTHONDONTWRITEBYTECODE=1 CUDA_VISIBLE_DEVICES="" OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONHASHSEED=0
cd "$R"
# Order: round-1 models (e01-e06), then the round-2 grading (e10-e14, S2-03 / S2-04; reads only the frozen bundle
# inputs_round2/ and e01-e06 outputs, nothing written by e07-e09), then nomenclature (e07), the member table (e08, which
# takes its round-2 columns from e13 / e11 / e12 outputs) and the round-1 report (e09, round-2 banner). e15 (triage S1-14, mixed
# OAF / oncA-like models) reads the bundle mixed_* files and frozen inputs, and appends its mixed_* rows to r2_key_numbers.tsv after e13 / e14
# wrote it. The bundle is made by
# run_r2_evidence.sh (evidence collection layer: network, BAMs, minimap2; not part of this run).
# e17 (final integration) is LAST: it keeps byte copies of the round-1 plug-in tables (intermediate/round1__*) and
# rewrites model_selection / model_integrity / model_features_all / intermediate/models_all with the round-2 selection
# that module 11 step 04 reads (scripts of this directory read the round-1 versions through gmlib.read_round1).
# All compute at one CPU thread (OMP / BLAS 1 thread; DeepSig -t 1, TMbed -t 1 CPU; nice -n 10; no GPU).
for s in e01_models e02_intron_evidence e03_select_models e04_features e05_integrity e06_wbps_vs_curated \
         e10_r2_evidence e11_r2_joined_models e12_r2_features e13_r2_grade e14_r2_report e15_r2_mixed_architecture e16_r2_freeze_annotation \
         e07_nomenclature e08_member_table e09_report e17_r2_plugin_tables; do
  echo "== $s" >&2
  nice -n 10 python3 "$W/$s.py"
done
nice -n 10 python3 -m pytest -q -p no:cacheprovider "$W/tests"
