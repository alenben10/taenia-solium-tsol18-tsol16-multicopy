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
for s in e01_models e02_intron_evidence e03_select_models e04_features e05_integrity e06_wbps_vs_curated \
         e07_nomenclature e08_member_table e09_report; do
  echo "== $s" >&2
  nice -n 10 python3 "$W/$s.py"
done
nice -n 10 python3 -m pytest -q -p no:cacheprovider "$W/tests"
