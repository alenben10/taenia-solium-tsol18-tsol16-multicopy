#!/usr/bin/env bash
# workflow/11_integration — the whole module, end to end, in dependency order (no step reads an output of a later
# step; see README.md "Re-run"). Idempotent; a second run is byte-identical (R3-28).
# Usage: bash workflow/11_integration/run_all.sh [--skip-mapping]
#   --skip-mapping  passed to join_loci.py: reuse the cached minimap2 placements (minimap2 is not in env adhesome)
# Needs conda on PATH (or CONDA_EXE) with env adhesome active (python, pandas, scipy, statsmodels, diamond). The
# gene-model sub-module (stage 11a) runs WITHOUT --clean, i.e. with its tool cache; it also needs the envs
# adhesome-deepsig and adhesome-tmbed (it fails, with this message, if they are missing).
set -euo pipefail
REPO="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
cd "${REPO}"
D=workflow/11_integration
MAP_ARG="${1:-}"
if [[ -n "${MAP_ARG}" && "${MAP_ARG}" != "--skip-mapping" ]]; then
  echo "usage: bash ${D}/run_all.sh [--skip-mapping]" >&2; exit 2
fi
# CPU only, at most 2 threads, no byte-code files, fixed hash seed
export CUDA_VISIBLE_DEVICES="" OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2 PYTHONDONTWRITEBYTECODE=1 PYTHONHASHSEED=0
PY=(nice -n 10 python -B)

run() { echo "== $*" >&2; "${PY[@]}" "$@"; }

# ---- 11a: evidence-graded gene models (results/integrated/gene_models/), read by steps 04, 07, 08 and 10
CONDA_BIN="${CONDA_EXE:-$(command -v conda || true)}"
if [[ -z "${CONDA_BIN}" ]]; then
  echo "ERROR: conda not found (CONDA_EXE unset, no conda on PATH): the gene-model sub-module ${D}/gene_models/run_all.sh" \
       "needs the conda envs adhesome, adhesome-deepsig and adhesome-tmbed. Nothing was skipped; stopping." >&2
  exit 1
fi
ENVS="$("${CONDA_BIN}" env list)"
for e in "${ADHESOME_ENV_ADHESOME:-adhesome}" adhesome-deepsig adhesome-tmbed; do
  if ! grep -qE "^${e}[[:space:]]" <<<"${ENVS}"; then
    echo "ERROR: conda env '${e}' is not available; the gene-model sub-module (${D}/gene_models/run_all.sh) needs it" \
         "(DeepSig / PredGPI / TMbed; cached results are reused, but the environments must exist). Stopping." >&2
    exit 1
  fi
done
echo "== ${D}/gene_models/run_all.sh (with tool cache, no --clean)" >&2
nice -n 10 bash "${D}/gene_models/run_all.sh"

# ---- 01-08: crosswalk, family reconciliation, canonical adhesome, master, locus join, orthology, audit, key numbers
run $D/01_validate_crosswalk.py
run $D/02_antigen_reconcile.py
run $D/03_recompute_adhesome.py
run $D/03b_comparative_effects.py
run $D/04_build_master.py
run $D/04b_data_dictionary.py
run $D/join_loci.py ${MAP_ARG:+$MAP_ARG}
run $D/05_orthology_recompute.py
run $D/07_consistency_checks.py
run $D/08_key_numbers.py
# R3-28 / R3-27 order: plan (embedded by the synthesis) -> numbers lint + render (exit 3 on a literal; set -e stops the
# run before the manifest) -> module-summary numbers check -> response to the referees (reads the lint summary of
# step 11 directly; step 08 reads only the static response source) -> manifest of ALL outputs incl. SYNTHESIS.md
run $D/09_inventory_manifest.py --plan
run $D/10_render_synthesis.py
run $D/11_lint_summaries.py
run $D/12_render_response.py
run $D/09_inventory_manifest.py --manifest
echo "== tests" >&2
nice -n 10 python -B -m pytest -q -p no:cacheprovider $D/tests $D/gene_models/tests
echo "done: results/integrated/ (SYNTHESIS.md, key_numbers.tsv, tsol_adhesome_master.tsv, numbers_lint_*.tsv)," \
     "reviews/round1/response_*, manifests/integration_outputs.tsv" >&2
