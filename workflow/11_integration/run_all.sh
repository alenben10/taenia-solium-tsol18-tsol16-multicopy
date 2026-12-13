#!/usr/bin/env bash
# workflow/11_integration — the whole module, end to end, in dependency order (see README.md "Re-run").
# Clean state (S3-01 / S3-02): no step reads a file of the output tree before the step that writes it in the same run
# (step 08 computes its old -> new tables in memory; step 12 does not check the manifests that 09 --manifest writes
# after it), and the static inputs come from tracked locations (config/frozen/round0_baseline/, verified by step 00),
# so the module runs from an EMPTY output directory (tests/test_clean_state.py). Idempotent; a second run is
# byte-identical (R3-28). Tool caches (DIAMOND / minimap2 under results/integrated/work/) are reused when present.
# Usage: bash workflow/11_integration/run_all.sh [--skip-mapping] [--loci-allow-pending] [--skip-gene-models] [--loci-pending DS ...] [--outdir DIR] [--strict]
#   --skip-gene-models  do NOT run the gene-model sub-module (11a) first: the regeneration driver runs it as its own
#                   step (workflow/regenerate_steps.tsv 11a.gene_models, order 860) so that it runs ONCE per pass and
#                   before module 17, whose key table this module imports; stand-alone runs keep the default (run 11a)
#   --skip-mapping  passed to join_loci.py: reuse the cached minimap2 placements (minimap2 is not in env adhesome)
#   --loci-allow-pending  INTERIM runs only: passed to join_loci.py as --allow-pending, so an assembly without a
#                   fixed-rule table under results/loci_next/ (or without a column in the four-way presence matrix) is
#                   written as `pending_phase_B` instead of stopping the run (tsol_wbps is always required). DEFAULT OFF
#                   = final behaviour: a missing table is an error. The final integration run must NOT use it.
#   --loci-pending DS  INTERIM runs only (with --loci-allow-pending; repeatable): hold assembly DS (tsol_hua / tsol_pun)
#                   `pending_phase_B` although phase B has already written its fixed-rule table (join_loci.py --pending;
#                   step 08 gives that assembly's imported loci_next keys the status pending_phase_B). Final integration,
#                   2026-12-13: phase B was still running during the interim regeneration.
#   --outdir DIR    output-root override (= ADHESOME_INTEGRATED_OUT=DIR): EVERY file the module writes goes into DIR
#                   (DIR/ = results/integrated/, DIR/_outside/{manifests,reviews/round1,data/proteomes}/...; outroot.py);
#                   the gene-model sub-module is NOT run (its outputs are read from results/integrated/gene_models/ or
#                   ADHESOME_GENE_MODELS_DIR); the declared DIAMOND cache (and with --skip-mapping the minimap2 caches)
#                   is seeded, sha256-checked, from ADHESOME_INTEGRATED_CACHE (default results/integrated/work/);
#                   without --skip-mapping minimap2 is needed (MINIMAP2_BIN, or tool_minimap2 of config/paths.yml).
#   --strict        numbers-lint strict mode of step 11 (= ADHESOME_LINT_STRICT=1): fail on module summaries without
#                   registered claims, remaining known mismatches and keys parsed from other modules' prose.
# Needs conda on PATH (or CONDA_EXE) with env adhesome active (python, pandas, scipy, statsmodels, diamond). The
# gene-model sub-module (stage 11a) runs WITHOUT --clean, i.e. with its tool cache; it also needs the envs
# adhesome-deepsig and adhesome-tmbed (it fails, with this message, if they are missing).
set -euo pipefail
D=workflow/11_integration
MAP_ARG=""
LOCI_ARG=""
SKIP_GM=""
PEND_ARGS=()
OUTDIR="${ADHESOME_INTEGRATED_OUT:-}"
while [[ $# -gt 0 ]]; do
  case "$1" in
    --skip-mapping) MAP_ARG="--skip-mapping"; shift;;
    --loci-allow-pending) LOCI_ARG="--allow-pending"; shift;;
    --skip-gene-models) SKIP_GM=1; shift;;
    --loci-pending) [[ $# -ge 2 && -n "$2" ]] || { echo "--loci-pending needs an assembly tag" >&2; exit 2; }
              PEND_ARGS+=(--pending "$2"); shift 2;;
    --outdir) [[ $# -ge 2 && -n "$2" ]] || { echo "usage: bash ${D}/run_all.sh [--skip-mapping] [--loci-allow-pending] [--skip-gene-models] [--loci-pending DS ...] [--outdir DIR] [--strict]" >&2; exit 2; }
              OUTDIR="$2"; shift 2;;
    --outdir=*) OUTDIR="${1#--outdir=}"; shift;;
    --strict) export ADHESOME_LINT_STRICT=1; shift;;
    *) echo "usage: bash ${D}/run_all.sh [--skip-mapping] [--loci-allow-pending] [--skip-gene-models] [--loci-pending DS ...] [--outdir DIR] [--strict]" >&2; exit 2;;
  esac
done
REPO="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
if [[ -n "${OUTDIR}" ]]; then                 # resolved before cd (a relative DIR is relative to the caller's cwd)
  OUTDIR="$(realpath -m "${OUTDIR}")"
  # refused (before anything is created) inside results/, manifests/, reviews/, data/, workflow/ or config/
  python -B -c "import sys; sys.path.insert(0, sys.argv[1]); import outroot; outroot.check_dir(sys.argv[2])" \
    "${REPO}/${D}" "${OUTDIR}" || { echo "run_all.sh: --outdir ${OUTDIR} refused" >&2; exit 2; }
  mkdir -p "${OUTDIR}"
  export ADHESOME_INTEGRATED_OUT="${OUTDIR}"
fi
cd "${REPO}"
# CPU only, at most 2 threads, no byte-code files, fixed hash seed
export CUDA_VISIBLE_DEVICES="" OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2 PYTHONDONTWRITEBYTECODE=1 PYTHONHASHSEED=0
PY=(nice -n 10 python -B)

run() { echo "== $*" >&2; "${PY[@]}" "$@"; }

if [[ -n "${OUTDIR}" ]]; then
  "${PY[@]}" -c "import sys; sys.path.insert(0, '${D}'); import outroot; print('override output root:', outroot.out_dir(),
'| gene models:', outroot.gene_models_dir(), file=sys.stderr)"
fi
if [[ -z "${MAP_ARG}" && -z "${MINIMAP2_BIN:-}" ]]; then   # minimap2 for steps 01 / join_loci: tool_minimap2 (paths.yml)
  MM2="$("${PY[@]}" -c "import sys; sys.path.insert(0, 'workflow/lib'); import adhesome_paths as a; print(a.tool('minimap2', required=False) or '')" 2>/dev/null || true)"
  if [[ -n "${MM2}" ]]; then export MINIMAP2_BIN="${MM2}"; fi
fi

# ---- 11a: evidence-graded gene models (results/integrated/gene_models/), read by steps 04, 07, 08 and 10
if [[ -n "${OUTDIR}" ]]; then
  echo "== ${D}/gene_models/run_all.sh NOT run (override mode: the gene models are an input, read in place)" >&2
elif [[ -n "${SKIP_GM}" ]]; then
  echo "== ${D}/gene_models/run_all.sh NOT run (--skip-gene-models: the regeneration driver ran 11a.gene_models)" >&2
else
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
fi

# ---- 00: frozen static inputs (sha256-checked; materialised into the output tree); override mode: seed declared caches
if [[ -n "${OUTDIR}" ]]; then
  run $D/00_static_inputs.py --seed-cache diamond ${MAP_ARG:+--seed-cache mapping}
else
  run $D/00_static_inputs.py
fi
# ---- 01-08: crosswalk, family reconciliation, canonical adhesome, master, locus join, orthology, audit, key numbers
run $D/01_validate_crosswalk.py
run $D/02_antigen_reconcile.py
run $D/03_recompute_adhesome.py
run $D/03b_comparative_effects.py
run $D/04_build_master.py
run $D/04b_data_dictionary.py
if [[ -n "${LOCI_ARG}" ]]; then
  echo "== join_loci.py --allow-pending: INTERIM run (assemblies without a fixed-rule table are pending_phase_B)" >&2
fi
if [[ ${#PEND_ARGS[@]} -gt 0 && -z "${LOCI_ARG}" ]]; then
  echo "run_all.sh: --loci-pending needs --loci-allow-pending (interim runs only)" >&2; exit 2
fi
run $D/join_loci.py ${MAP_ARG:+$MAP_ARG} ${LOCI_ARG:+$LOCI_ARG} "${PEND_ARGS[@]}"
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
run $D/13_render_keyed_docs.py
run $D/09_inventory_manifest.py --manifest
echo "== tests" >&2
if [[ -n "${OUTDIR}" ]]; then     # the module's tests read the override tree (intlib.OUT); 11a was not run here
  nice -n 10 python -B -m pytest -q -p no:cacheprovider $D/tests
  echo "done: ${OUTDIR}/ (= results/integrated/: SYNTHESIS.md, key_numbers.tsv, ...), ${OUTDIR}/_outside/" \
       "(manifests/integration_outputs.tsv, reviews/round1/response_*, data/proteomes/*.validated.tsv)" >&2
else
nice -n 10 python -B -m pytest -q -p no:cacheprovider $D/tests $D/gene_models/tests
echo "done: results/integrated/ (SYNTHESIS.md, key_numbers.tsv, tsol_adhesome_master.tsv, numbers_lint_*.tsv)," \
     "reviews/round1/response_*, manifests/integration_outputs.tsv" >&2
fi
