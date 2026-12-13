#!/usr/bin/env bash
# Phase B of round 2: everything that waits for the production driver (workflow/07_run/run_all_genomes.sh), in ONE
# script that the operator launches once, after the driver has exited.
#
#   bash workflow/03_search_next/run_post_driver.sh                     (from anywhere; all steps, in order)
#   nohup setsid bash workflow/03_search_next/run_post_driver.sh > /dev/null 2>&1 < /dev/null &    (detached)
#   DRY_RUN=1 bash workflow/03_search_next/run_post_driver.sh           (print every command, evaluate every gate;
#                                                                       writes only under <PD_OUT>/dryrun/)
#   DRY_RUN=1 DRY_RUN_ASSUME_GATE=1 ...                                 (print the full plan even if the gate refuses)
#   STEPS="negctrl rederive" FORCE=negctrl MIGRATE=apply ALLOW_LEGACY_TEST_PATCH=1 ...
#
# Steps (default STEPS="gate negctrl rederive crossasm migrate final"; this order is enforced):
#   gate      refuse unless the driver is finished (PID dead, no run_all_genomes.sh process, driver.lock free,
#             driver.status "all / exited rc=0", driver.log "all datasets finished"), the four <ds>.done markers and
#             both search directories per assembly have .done, hit tables match their .sha256, run.params identical
#             across the four assemblies up to dataset id / genome (results/loci_next/search_params_check.tsv), no
#             mmseqs process, the GPU free of mmseqs and of non-tolerated compute processes, >= GPU_MIN_FREE_MIB free.
#             Records nvidia-smi, tool versions, git HEAD and the dirty-file count.              (~2 min, no GPU)
#   negctrl   production-equivalent GPU negative control (S3-08): 10.02 Mb reversed (not complemented) + the same
#             906 contigs dinucleotide-shuffled, each searched by the PRODUCTION script workflow/03_search/
#             run_translated_search.sh (byte-identical to the one that searched the four assemblies -- checked; this
#             step therefore runs BEFORE `migrate`) with GPU=1, THREADS=12 against data/search/targetdb/library_c50
#             and self_set -> data/search_validation/negctrl_r2/search/; parameter identity proven field by field
#             (negctrl_params_identity.tsv); loci under the FIXED rule exactly as for an unannotated assembly
#             (negctrl_fixed_rule.sh: the unmodified rederive_fixed_rule.sh in a control view of the repository);
#             tables, README and key numbers -> results/loci_next/negctrl/.
#             GPU TIME (measured production pace: c50 122.4 Mb in 34,484 s = 282 s/Mb, Mexico 265 s/Mb; self set
#             23 s/Mb; round-1 pilot 5.1 Mb in ~31 min): per 10.02 Mb control 45-65 min c50 + 4-5 min self set;
#             both controls 1.6-2.3 GPU-hours; + ~2 min CPU locus calling per control.
#   rederive  rederive_fixed_rule.sh tsol_hua, tsol_pun (1 thread each, sequential; ~25-28 min and <= 4.6 GB each;
#             by default in PARALLEL with the GPU searches of `negctrl`, REDERIVE_PARALLEL=0 to serialise); then
#             verification (assembly_summary rows, fixed locus_rule_id, RULE.json code_matches_fixed_rule, positive
#             controls, production saturation statistics) and saturation_stratified_bound.py production (4 assemblies).
#   crossasm  THREADS=4 run_cross_assembly_r2.sh tsol_wbps tsol_mex tsol_hua tsol_pun (~8-12 min) + check of the
#             four presence matrices (states present | present_degraded | absent | not_assessable only).
#   migrate   MIGRATE=preflight (DEFAULT; real tree untouched): path rewrite (R3-02 group 3) + MIGRATION.md on a
#             scratch copy, test suite 4x (baseline / migrated / + legacy-test patch / + test_next_e2e retarget)
#             -> results/loci_next/migration_preflight.tsv + migration_preflight_verdict.md (~2 min).
#             MIGRATE=apply (needs ALLOW_LEGACY_TEST_PATCH=1, and ALLOW_E2E_RETARGET=1 when the preflight verdict is
#             GREEN_WITH_E2E_RETARGET): preflight, backup tarball, apply to the real tree, real test suite,
#             automatic ROLLBACK on any regression. MIGRATE=skip. Driven by
#             workflow/04_loci_next/migration_staging/STAGING_MANIFEST.tsv (refuses on any base-sha256 mismatch).
#   final     assembly_summary.tsv (4 rows), table_S_locus_layer.tsv, SCHEMA.md (workflow/04_loci_next/schema/),
#             SUMMARY.md (workflow/04_loci_next/make_summary_r2.py, numbers only from tables). (~1-2 min)
# Expected wall clock with defaults: gate 2 min + negctrl 1.7-2.4 h (rederive alongside) + crossasm ~10 min +
# migrate ~2 min (preflight) + final ~2 min = about 2-2.7 h; GPU 1.6-2.3 h (negctrl only).
#
# Resume: every finished step leaves <PD_OUT>/markers/<step>.done and is skipped on a re-launch (FORCE=<step>[,..]
# redoes it); the GPU searches themselves resume from their last finished chunk (run_translated_search.sh), the locus
# steps from their markers. Logs: <PD_OUT>/run.log (top level) and <PD_OUT>/logs/<step>.log. One instance at a time
# (flock <PD_OUT>/post_driver.lock). At the end a status table is printed and appended to run.log.
#
# Environment: REPO_ROOT (tree acted on; default this repository), SEARCH_ROOT (<REPO_ROOT>/data/search),
#   PD_OUT (<REPO_ROOT>/data/search_validation/post_driver), RESULTS_ROOT (<REPO_ROOT>/results/loci_next),
#   NEGCTRL_ROOT (<REPO_ROOT>/data/search_validation/negctrl_r2), DATASETS, REDERIVE_DATASETS ("tsol_hua tsol_pun"),
#   THREADS_SEARCH (12), CROSSASM_THREADS (4), GPU_MIN_FREE_MIB (4096: the production mmseqs held 804-806 MiB during
#   the pass-1 GPU prefilter, measured 2026-12-12 with nvidia-smi; margin for pass 2), GPU_TOLERATED ("dorado_basecall_server
#   gmx": other users' long-running GPU processes present during the whole production run), WAIT_FOR_GPU_MIN (wait
#   up to n minutes for a busy GPU instead of refusing), PD_PYTHON (python to use instead of activating `adhesome`).
#   Testing only: NVIDIA_SMI (fake nvidia-smi), PD_MMSEQS_PROC_NAME, PD_DRIVER_PROC_PATTERN, PD_GPU_CHECK=0.
# Exit codes: 0 ok | 2 usage | 10 driver alive / lock held | 11 driver status/log not "finished, rc=0" | 12 missing
#   .done marker / search directory | 13 hit-table sha256 mismatch | 14 run.params differ between assemblies |
#   15 mmseqs running / on the GPU | 16 other (non-tolerated) GPU compute process, e.g. structure prediction |
#   17 another run_post_driver.sh holds the lock | 18 not enough free GPU memory | 19 gate not passed (step run
#   without a gate marker) | 20 negctrl search failed | 21 control parameters differ from production | 22 control
#   locus calling / rule identity failed | 23 production search code changed (control would not be byte-identical) |
#   30 rederive failed | 31 rule_manifest.py check not green | 40 crossasm failed | 50 migration preflight RED |
#   51 migration applied and rolled back | 52 migration base sha256 mismatch | 53 migration apply not authorised |
#   54 rollback incomplete | 60 final failed.
set -euo pipefail

main() {
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
REPO_ROOT="$(cd "${REPO_ROOT:-${HERE}/../..}" && pwd)"
SEARCH_ROOT="${SEARCH_ROOT:-${REPO_ROOT}/data/search}"
PD_OUT="${PD_OUT:-${REPO_ROOT}/data/search_validation/post_driver}"
RES="${RESULTS_ROOT:-${REPO_ROOT}/results/loci_next}"
NR2="${NEGCTRL_ROOT:-${REPO_ROOT}/data/search_validation/negctrl_r2}"
DRY_RUN="${DRY_RUN:-0}"
ALL_STEPS="gate negctrl rederive crossasm migrate final"
STEPS="${STEPS:-${ALL_STEPS}}"
FORCE="${FORCE:-}"
DATASETS="${DATASETS:-tsol_wbps tsol_mex tsol_hua tsol_pun}"
REDERIVE_DATASETS="${REDERIVE_DATASETS:-tsol_hua tsol_pun}"
MIGRATE="${MIGRATE:-preflight}"
THREADS_SEARCH="${THREADS_SEARCH:-12}"
GPU_MIN_FREE_MIB="${GPU_MIN_FREE_MIB:-4096}"
GPU_TOLERATED="${GPU_TOLERATED:-dorado_basecall_server gmx}"
NVIDIA_SMI="${NVIDIA_SMI:-nvidia-smi}"
CONTROLS="negctrl_rev negctrl_dsh"
for s in ${STEPS}; do [[ " ${ALL_STEPS} " == *" ${s} "* ]] || { echo "unknown step '${s}' (steps: ${ALL_STEPS})" >&2; exit 2; }; done
case "${MIGRATE}" in preflight|apply|skip) ;; *) echo "MIGRATE must be preflight|apply|skip" >&2; exit 2;; esac

if [[ "${DRY_RUN}" == 1 ]]; then PD="${PD_OUT}/dryrun"; else PD="${PD_OUT}"; fi
mkdir -p "${PD}/logs" "${PD}/state"
[[ "${DRY_RUN}" == 1 ]] || mkdir -p "${PD}/markers"
LOG="${PD}/run.log"
exec 7>"${PD}/post_driver.lock"
flock -n 7 || { echo "another run_post_driver.sh holds ${PD}/post_driver.lock" >&2; exit 17; }
cd "${REPO_ROOT}"
export PYTHONDONTWRITEBYTECODE=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1

say() { echo "[post_driver $(date '+%Y-%m-%dT%H:%M:%S%z')] $*" | tee -a "${LOG}" >&2; }
# run <step> <cmd...>: print in DRY_RUN, else run with output appended to the step log
run() {
  local step="$1"; shift
  local q; printf -v q '%q ' "$@"
  if [[ "${DRY_RUN}" == 1 ]]; then echo "[dry-run ${step}] ${q}" | tee -a "${LOG}"; return 0; fi
  say "RUN [${step}] ${q}"
  "$@" >> "${PD}/logs/${step}.log" 2>&1
}
selected() { [[ " ${STEPS} " == *" $1 "* ]]; }
forced() { [[ ",${FORCE}," == *",$1,"* ]]; }
marker() { echo "${PD}/markers/$1.done"; }
step_done() { [[ -f "$(marker "$1")" ]] && ! forced "$1"; }

say "start: REPO_ROOT=${REPO_ROOT} SEARCH_ROOT=${SEARCH_ROOT} PD=${PD} RES=${RES} STEPS='${STEPS}' FORCE='${FORCE}' MIGRATE=${MIGRATE} DRY_RUN=${DRY_RUN}"

# ---- python environment (conda env `adhesome`, never modified) ----
if [[ -n "${PD_PYTHON:-}" ]]; then
  PY="${PD_PYTHON}"
else
  set +u
  # shellcheck disable=SC1091
  source "${REPO_ROOT}/workflow/lib/paths.sh"
  adhesome_activate adhesome >/dev/null 2>&1 || { echo "cannot activate conda env adhesome" >&2; exit 2; }
  set -u
  PY="$(command -v python)"
fi
export CUDA_VISIBLE_DEVICES="${CUDA_VISIBLE_DEVICES-}"

# ======================================================================================================== gate
GATE_RC=0
gate_fail() { local code="$1"; shift; echo "FAIL [exit ${code}] $*" | tee -a "${LOG}" "${PD}/logs/gate.log" >&2; [[ "${GATE_RC}" -ne 0 ]] || GATE_RC="${code}"; }
gate_ok() { echo "ok   $*" | tee -a "${LOG}" "${PD}/logs/gate.log" >&2; }

gate_driver() {  # cheap checks, also repeated before the GPU and migrate steps
  local pidf="${SEARCH_ROOT}/driver.pid" pid=""
  [[ -f "${pidf}" ]] && pid="$(tr -cd '0-9' < "${pidf}")"
  if [[ -n "${pid}" ]] && kill -0 "${pid}" 2>/dev/null; then gate_fail 10 "driver PID ${pid} (${pidf}) is alive"
  else gate_ok "driver PID ${pid:-none} not alive"; fi
  local pat="${PD_DRIVER_PROC_PATTERN:-(^|/)bash .*run_all_genomes\.sh}" others
  others="$(pgrep -f -- "${pat}" | grep -vx "$$" || true)"
  if [[ -n "${others}" ]]; then gate_fail 10 "run_all_genomes.sh process(es) running: $(echo ${others})"
  else gate_ok "no run_all_genomes.sh process"; fi
  local lk="${SEARCH_ROOT}/driver.lock"
  if [[ -e "${lk}" ]] && ! flock -n "${lk}" true; then gate_fail 10 "${lk} is held"
  else gate_ok "driver.lock free"; fi
  local mm="${PD_MMSEQS_PROC_NAME:-mmseqs}"
  if pgrep -x "${mm}" > /dev/null; then gate_fail 15 "an ${mm} process is running: $(pgrep -x "${mm}" | tr '\n' ' ')"
  else gate_ok "no ${mm} process"; fi
}

gate_gpu() {
  [[ "${PD_GPU_CHECK:-1}" == 1 ]] || { gate_ok "GPU check disabled (PD_GPU_CHECK=0)"; return 0; }
  local waited=0 rc csv="${PD}/state/gpu_apps.csv" free
  while :; do
    "${NVIDIA_SMI}" --query-compute-apps=pid,process_name,used_memory --format=csv,noheader > "${csv}" 2>/dev/null || { gate_fail 16 "nvidia-smi failed"; return 0; }
    free="$("${NVIDIA_SMI}" --query-gpu=memory.free --format=csv,noheader,nounits 2>/dev/null | head -1 | tr -cd '0-9')"
    rc=0
    "${PY}" -B "${HERE}/post_driver_checks.py" gpu --csv "${csv}" --free-mib "${free:-0}" --min-free-mib "${GPU_MIN_FREE_MIB}" \
        --tolerated "${GPU_TOLERATED}" >> "${LOG}" 2>&1 || rc=$?
    if [[ "${rc}" -eq 0 ]]; then gate_ok "GPU: no mmseqs, no other compute job, ${free} MiB free (>= ${GPU_MIN_FREE_MIB})"; return 0; fi
    if [[ -n "${WAIT_FOR_GPU_MIN:-}" && "${waited}" -lt "${WAIT_FOR_GPU_MIN}" && "${DRY_RUN}" != 1 ]]; then
      say "GPU busy (code ${rc}); waiting (${waited}/${WAIT_FOR_GPU_MIN} min; WAIT_FOR_GPU_MIN)"; sleep 60; waited=$((waited + 1)); continue
    fi
    case "${rc}" in
      15) gate_fail 15 "an mmseqs process is on the GPU (see ${LOG})" ;;
      16) gate_fail 16 "another team's compute job (structure prediction?) is on the GPU: $(cut -d, -f2,3 "${csv}" | tr '\n' ';') -- the operator decides (wait, or GPU_TOLERATED / WAIT_FOR_GPU_MIN=<n>)" ;;
      *)  gate_fail 18 "free GPU memory ${free} MiB < ${GPU_MIN_FREE_MIB} MiB" ;;
    esac
    return 0
  done
}

gate_search() {
  local st="${SEARCH_ROOT}/driver.status" dl="${SEARCH_ROOT}/driver.log"
  if [[ -f "${st}" ]] && awk -F'\t' '{exit !($3=="all" && $4=="exited rc=0")}' "${st}"; then gate_ok "driver.status: all / exited rc=0"
  else gate_fail 11 "driver.status is not 'all<TAB>exited rc=0': $(cat "${st}" 2>/dev/null || echo missing)"; fi
  if [[ -f "${dl}" ]] && grep -q "all datasets finished" "${dl}" && [[ "$(grep -o 'driver exiting (rc=[0-9]*)' "${dl}" | tail -1)" == "driver exiting (rc=0)" ]]; then
    gate_ok "driver.log: 'all datasets finished' and last 'driver exiting (rc=0)'"
  else gate_fail 11 "driver.log lacks 'all datasets finished' / final 'driver exiting (rc=0)'"; fi
  local ds lib d f want got missing=0
  for ds in ${DATASETS}; do
    [[ -f "${SEARCH_ROOT}/${ds}.done" ]] && gate_ok "${ds}.done" || gate_fail 12 "missing ${SEARCH_ROOT}/${ds}.done"
    for lib in c50 self; do
      d="${SEARCH_ROOT}/${ds}_${lib}"
      if [[ ! -f "${d}/.done" ]]; then gate_fail 12 "missing ${d}/.done (not opened further)"; missing=1; continue; fi
      for f in "${d}/${ds}_${lib}.hits.tsv.gz" "${d}/${ds}_${lib}.alnseq.tsv.gz"; do
        [[ -f "${f}" ]] || { [[ "${f}" == *alnseq* ]] && continue; gate_fail 12 "missing ${f}"; continue; }
        [[ -f "${f}.sha256" ]] || { gate_fail 13 "missing ${f}.sha256"; continue; }
        want="$(awk '{print $1}' "${f}.sha256")"; got="$(sha256sum "${f}" | awk '{print $1}')"
        [[ "${want}" == "${got}" ]] && gate_ok "sha256 $(basename "${f}")" || gate_fail 13 "sha256 mismatch $(basename "${f}")"
      done
    done
  done
  if [[ "${missing}" == 0 ]]; then  # run.params only of finished searches (never a partial output)
    local out="${RES}/search_params_check.tsv" rc=0
    [[ "${DRY_RUN}" == 1 ]] && out="${PD}/search_params_check.tsv"
    mkdir -p "$(dirname "${out}")"
    # shellcheck disable=SC2086
    "${PY}" -B "${HERE}/search_params_check.py" assemblies --search-root "${SEARCH_ROOT}" --datasets ${DATASETS} --out "${out}" >> "${LOG}" 2>&1 || rc=$?
    case "${rc}" in
      0) gate_ok "run.params identical across ${DATASETS} up to dataset id / genome (${out})" ;;
      1) gate_fail 14 "run.params differ between assemblies (${out})" ;;
      *) gate_fail 12 "search_params_check.py could not read every run (rc ${rc})" ;;
    esac
  fi
}

gate_record() {
  {
    echo "### gate $(date -Is)"
    echo "git_head=$(git -C "${REPO_ROOT}" rev-parse HEAD 2>/dev/null || echo NA) dirty_files=$(git -C "${REPO_ROOT}" --no-optional-locks status --short 2>/dev/null | wc -l)"
    echo "python=${PY} $("${PY}" --version 2>&1) pandas=$("${PY}" -c 'import pandas; print(pandas.__version__)' 2>/dev/null || echo NA)"
    local mm; mm="$(prod_mmseqs)"
    echo "mmseqs=${mm} version=$("${mm}" version 2>/dev/null || echo NA) sha256=$(sha256sum "${mm}" 2>/dev/null | cut -c1-64)"
    echo "hmmsearch=$(hmmsearch -h 2>/dev/null | sed -n 2p) minimap2=$("${MINIMAP2_BIN:-${ADHESOME_TOOL_MINIMAP2:-minimap2}}" --version 2>/dev/null || echo NA) blastn=$(blastn -version 2>/dev/null | head -1)"
    "${NVIDIA_SMI}" 2>&1 || echo "nvidia-smi failed"
  } >> "${LOG}" 2>&1 || true
}

# the GPU mmseqs that searched the four assemblies (path + sha256 from the production run's own provenance)
prod_mmseqs() {
  local v="${SEARCH_ROOT}/tsol_wbps_c50/logs/versions.txt" p
  p="$(grep -o 'mmseqs=[^ ]*' "${v}" 2>/dev/null | tail -1 | cut -d= -f2)"
  echo "${MMSEQS_BIN:-${p:-${ADHESOME_TOOL_MMSEQS:-mmseqs}}}"
}

step_gate() {
  GATE_RC=0
  gate_driver; gate_search; gate_gpu; gate_record
  return "${GATE_RC}"
}

need_gate() {  # later steps need a passed gate (this or an earlier invocation)
  if [[ "${DRY_RUN}" == 1 ]]; then return 0; fi
  [[ -f "$(marker gate)" ]] || { say "REFUSING $1: the gate has not passed (run STEPS=gate first)"; return 19; }
}

# ======================================================================================================== negctrl
step_negctrl() {
  need_gate negctrl || return $?
  GATE_RC=0; gate_driver; gate_gpu
  [[ "${GATE_RC}" -eq 0 || "${DRY_RUN}" == 1 ]] || return "${GATE_RC}"
  "${PY}" -B workflow/04_loci_next/rule_manifest.py check >> "${PD}/logs/negctrl.log" 2>&1 \
    || { say "rule_manifest.py check is not green"; [[ "${DRY_RUN}" == 1 ]] || return 31; }
  # production search code = the code that searched the four assemblies (byte identity; else migrate ran first)
  local ref="${HERE}/post_driver_reference_sha256.tsv" f want got bad=0
  while IFS=$'\t' read -r f want _; do
    [[ "${f}" == file ]] && continue
    got="$(sha256sum "${REPO_ROOT}/${f}" | cut -c1-64)"
    [[ "${got}" == "${want}" ]] || { say "production search code changed: ${f} (${got:0:12} != ${want:0:12})"; bad=1; }
  done < "${ref}"
  local mm; mm="$(prod_mmseqs)"
  want="$(grep -o 'sha256=[0-9a-f]*' <(grep '^mmseqs=' "${SEARCH_ROOT}/tsol_wbps_c50/logs/versions.txt" | tail -1) | cut -d= -f2)"
  got="$(sha256sum "${mm}" 2>/dev/null | cut -c1-64)"
  [[ -n "${want}" && "${got}" == "${want}" ]] || { say "mmseqs ${mm} sha256 ${got:0:12} != production ${want:0:12}"; bad=1; }
  [[ "${bad}" == 0 || "${DRY_RUN}" == 1 ]] || return 23
  # control genomes (frozen; gz copies of the round-1 genomes, sha256 in genome_manifest.tsv)
  local G="${NR2}/genome" fn sh src ssh
  [[ -f "${G}/genome_manifest.tsv" ]] || { say "missing ${G}/genome_manifest.tsv (frozen control-genome checksums)"; [[ "${DRY_RUN}" == 1 ]] || return 22; }
  while IFS=$'\t' read -r fn sh src ssh _; do
    [[ "${fn}" == file ]] && continue
    if [[ ! -f "${G}/${fn}" ]]; then
      [[ "$(sha256sum "${REPO_ROOT}/${src}" | cut -c1-64)" == "${ssh}" ]] || { say "control genome source ${src} changed"; return 22; }
      run negctrl bash -c "gzip -n -6 -c '${REPO_ROOT}/${src}' > '${G}/${fn}.tmp' && mv '${G}/${fn}.tmp' '${G}/${fn}'"
    fi
    if [[ "${DRY_RUN}" != 1 ]]; then
      [[ "$(sha256sum "${G}/${fn}" | cut -c1-64)" == "${sh}" ]] || { say "control genome ${fn} sha256 differs from genome_manifest.tsv"; return 22; }
    fi
  done < <(cat "${G}/genome_manifest.tsv" 2>/dev/null)
  # GPU searches: the production script, production parameters (its defaults), THREADS=12, as the driver calls it
  local ctrl lib tdb id
  for ctrl in ${CONTROLS}; do
    for lib in c50 self; do
      id="${ctrl}_${lib}"
      tdb="${SEARCH_ROOT}/targetdb/library_c50"; [[ "${lib}" == self ]] && tdb="${SEARCH_ROOT}/targetdb/self_set"
      run negctrl env -u CUDA_VISIBLE_DEVICES MMSEQS_BIN="${mm}" PYTHON_BIN="${PY}" THREADS="${THREADS_SEARCH}" \
          nice -n 10 bash "${REPO_ROOT}/workflow/03_search/run_translated_search.sh" "${id}" "${G}/${ctrl}.fa.gz" "${tdb}" "${NR2}/search" \
        || { say "search ${id} failed (it resumes on re-launch)"; return 20; }
      [[ "${DRY_RUN}" == 1 || -f "${NR2}/search/${id}/.done" ]] || { say "${id}: no .done"; return 20; }
    done
  done
  # proof of parameter identity with production
  local ident="${RES}/negctrl/negctrl_params_identity.tsv"
  [[ "${DRY_RUN}" == 1 ]] && ident="${PD}/negctrl_params_identity.tsv"
  [[ "${DRY_RUN}" == 1 ]] || mkdir -p "${RES}/negctrl"
  run negctrl "${PY}" -B "${HERE}/search_params_check.py" identity \
      --reference "${SEARCH_ROOT}/tsol_wbps_c50" --run "${NR2}/search/negctrl_rev_c50" \
      --reference "${SEARCH_ROOT}/tsol_wbps_self" --run "${NR2}/search/negctrl_rev_self" \
      --reference "${SEARCH_ROOT}/tsol_wbps_c50" --run "${NR2}/search/negctrl_dsh_c50" \
      --reference "${SEARCH_ROOT}/tsol_wbps_self" --run "${NR2}/search/negctrl_dsh_self" --out "${ident}" \
    || { say "control search parameters DIFFER from production (${ident})"; return 21; }
  # loci under the fixed rule (unannotated-assembly code path), in the control view
  local lab
  for ctrl in ${CONTROLS}; do
    lab="WBPS19 906 contigs (10,020,689 bp, seed 20261211) reversed, not complemented"
    [[ "${ctrl}" == negctrl_dsh ]] && lab="WBPS19 906 contigs (10,020,689 bp) dinucleotide-shuffled per contig (seed 20261212)"
    run negctrl env PY="${PY}" bash "${REPO_ROOT}/workflow/04_loci_next/negctrl_fixed_rule.sh" "${NR2}/view" "${ctrl}" \
        "${NR2}/search/${ctrl}_c50" "${NR2}/search/${ctrl}_self" "${G}/${ctrl}.fa.gz" "${lab}" \
      || { say "fixed-rule locus calling / rule identity of ${ctrl} failed"; return 22; }
  done
  local kn="${RES}/r2_key_numbers.tsv" outd="${RES}/negctrl"
  [[ "${DRY_RUN}" == 1 ]] && { kn=none; outd="${PD}/negctrl"; }
  run negctrl "${PY}" -B "${REPO_ROOT}/workflow/04_loci_next/negctrl_r2_summary.py" summarize \
      --control "reversed=${NR2}/view:negctrl_rev" --control "dinuc_shuffled=${NR2}/view:negctrl_dsh" \
      --outdir "${outd}" --key-numbers "${kn}" --forward-contigs "${REPO_ROOT}/data/search_validation/negctrl/genome/contigs.tsv" \
    || return 22
}

# ======================================================================================================== rederive
step_rederive() {
  need_gate rederive || return $?
  "${PY}" -B workflow/04_loci_next/rule_manifest.py check >> "${PD}/logs/rederive.log" 2>&1 \
    || { say "rule_manifest.py check is not green (a rule file changed after the freeze; amend or restore it)"; [[ "${DRY_RUN}" == 1 ]] || return 31; }
  local ds
  for ds in ${REDERIVE_DATASETS}; do
    run rederive env PY="${PY}" bash "${REPO_ROOT}/workflow/04_loci_next/rederive_fixed_rule.sh" "${ds}" || { say "rederive ${ds} failed"; return 30; }
  done
  # shellcheck disable=SC2086
  run rederive "${PY}" -B "${HERE}/post_driver_checks.py" rederive --results "${RES}" --loci-next "${REPO_ROOT}/data/loci_next" \
      --datasets ${REDERIVE_DATASETS} || return 30
  local sats=() d
  for d in ${DATASETS}; do sats+=("${RES}/${d}/${d}.saturation.tsv"); done
  run rederive "${PY}" -B "${HERE}/saturation_stratified_bound.py" production --saturation "${sats[@]}" \
      --out "${RES}/saturation/saturation_production_stats.tsv" || return 30
}

# ======================================================================================================== crossasm
step_crossasm() {
  need_gate crossasm || return $?
  # shellcheck disable=SC2086
  run crossasm env THREADS="${CROSSASM_THREADS:-4}" PY="${PY}" bash "${REPO_ROOT}/workflow/04_loci_next/run_cross_assembly_r2.sh" ${DATASETS} || return 40
  # shellcheck disable=SC2086
  run crossasm "${PY}" -B "${HERE}/post_driver_checks.py" crossasm --results "${RES}" --datasets ${DATASETS} || return 40
}

# ======================================================================================================== migrate
step_migrate() {
  need_gate migrate || return $?
  local args=(--mode "${MIGRATE}" --workdir "${PD}/migrate" --resdir "${RES}" --python "${PY}")
  if [[ "${MIGRATE}" == apply ]]; then
    GATE_RC=0; gate_driver
    [[ "${GATE_RC}" -eq 0 || "${DRY_RUN}" == 1 ]] || return "${GATE_RC}"
    if [[ ! -f "$(marker negctrl)" && "${MIGRATE_BEFORE_NEGCTRL_OK:-0}" != 1 && "${DRY_RUN}" != 1 ]]; then
      say "REFUSING migrate apply before the negative control (the control must use the unmodified production script); MIGRATE_BEFORE_NEGCTRL_OK=1 overrides"
      return 53
    fi
    [[ "${ALLOW_LEGACY_TEST_PATCH:-0}" == 1 ]] || { say "MIGRATE=apply needs ALLOW_LEGACY_TEST_PATCH=1 (operator / integration lead decision)"; [[ "${DRY_RUN}" == 1 ]] || return 53; }
    args+=(--allow-legacy-test-patch)
    [[ "${ALLOW_E2E_RETARGET:-0}" == 1 ]] && args+=(--allow-e2e-retarget)
  fi
  if [[ "${DRY_RUN}" == 1 ]]; then
    run migrate "${PY}" -B "${HERE}/post_driver_migrate.py" "${args[@]}"
    "${PY}" -B "${HERE}/post_driver_migrate.py" --mode plan --workdir "${PD}/migrate" | tee -a "${LOG}"
    return 0
  fi
  local rc=0
  run migrate "${PY}" -B "${HERE}/post_driver_migrate.py" "${args[@]}" || rc=$?
  return "${rc}"
}

# ======================================================================================================== final
step_final() {
  need_gate final || return $?
  # shellcheck disable=SC2086
  run final "${PY}" -B "${HERE}/post_driver_checks.py" summary --results "${RES}" --datasets ${DATASETS} \
    || { say "assembly_summary.tsv does not have the four assemblies"; [[ "${FINAL_ALLOW_INTERIM:-0}" == 1 ]] || return 60; }
  run final "${PY}" -B "${REPO_ROOT}/workflow/04_loci_next/make_table_s_locus_layer.py" --out "${RES}/table_S_locus_layer.tsv" || return 60
  run final "${PY}" -B "${REPO_ROOT}/workflow/04_loci_next/schema/make_schema.py" "${RES}/SCHEMA.md" || return 60
  run final "${PY}" -B "${REPO_ROOT}/workflow/04_loci_next/make_summary_r2.py" --post-driver-dir "${PD_OUT}" --out "${RES}/SUMMARY.md" || return 60
}

# ======================================================================================================== driver
declare -gA RC=() T=()
do_step() {  # do_step <name> : skip if done, run in a subshell, record rc/time, write marker on success
  local s="$1" t0 rc=0
  if ! selected "${s}"; then RC[${s}]="not selected"; return 0; fi
  if step_done "${s}" && ! { [[ "${s}" == migrate ]]; }; then RC[${s}]="done earlier ($(cat "$(marker "${s}")"))"; say "skip ${s}: done earlier"; return 0; fi
  if [[ "${s}" == migrate ]]; then
    if [[ "${MIGRATE}" == skip ]]; then RC[${s}]="skipped (MIGRATE=skip)"; return 0; fi
    if [[ -f "$(marker "migrate_${MIGRATE}")" ]] && ! forced migrate; then RC[${s}]="done earlier (${MIGRATE})"; say "skip migrate ${MIGRATE}: done earlier"; return 0; fi
  fi
  say "=== step ${s} begin"
  t0=$(date +%s)
  ( "step_${s}" ) || rc=$?
  T[${s}]=$(( $(date +%s) - t0 ))
  if [[ "${rc}" -eq 0 ]]; then
    if [[ "${DRY_RUN}" == 1 ]]; then RC[${s}]="dry-run ok"
    else
      local m="${s}"; [[ "${s}" == migrate ]] && m="migrate_${MIGRATE}"
      date -Is > "$(marker "${m}")"
      RC[${s}]="ok"
    fi
  else RC[${s}]="FAILED rc=${rc}"; fi
  say "=== step ${s} end: ${RC[${s}]} (${T[${s}]} s; log ${PD}/logs/${s}.log)"
  return "${rc}"
}

status_table() {
  {
    printf '\n%-9s | %-58s | %8s | %s\n' step status seconds log
    printf '%s\n' "----------+------------------------------------------------------------+----------+------------------------------"
    local s
    for s in ${ALL_STEPS}; do
      printf '%-9s | %-58s | %8s | %s\n' "${s}" "${RC[${s}]:-not reached}" "${T[${s}]:--}" "${PD}/logs/${s}.log"
    done
    echo "markers: ${PD}/markers/   results: ${RES}/   top-level log: ${LOG}"
  } | tee -a "${LOG}" >&2
}

FINAL_RC=0
GATE_REFUSED=0
finish() { status_table; exit "${FINAL_RC}"; }
trap 'FINAL_RC=$?; finish' EXIT

# gate
if selected gate; then
  if ! do_step gate; then
    FINAL_RC=$(cut -d= -f2 <<< "${RC[gate]##*rc=}")
    if [[ "${DRY_RUN}" == 1 && "${DRY_RUN_ASSUME_GATE:-0}" == 1 ]]; then
      GATE_REFUSED="${FINAL_RC}"
      say "DRY_RUN_ASSUME_GATE=1: gate refused (exit ${FINAL_RC}), printing the plan of the remaining steps anyway"
    else
      say "gate refused (exit ${FINAL_RC}); nothing else started"; exit "${FINAL_RC}"
    fi
  fi
fi
# negctrl (GPU) with rederive alongside (CPU, 1 thread)
REDERIVE_BG=""
if selected negctrl && selected rederive && [[ "${REDERIVE_PARALLEL:-1}" == 1 && "${DRY_RUN}" != 1 ]] \
   && ! step_done negctrl && ! step_done rederive; then
  say "rederive runs in the background alongside negctrl (REDERIVE_PARALLEL=1)"
  ( do_step rederive; ) > "${PD}/logs/rederive.driver.log" 2>&1 &
  REDERIVE_BG=$!
fi
rc_n=0; do_step negctrl || rc_n=$?
if [[ -n "${REDERIVE_BG}" ]]; then
  rc_r=0; wait "${REDERIVE_BG}" || rc_r=$?
  RC[rederive]="$([[ ${rc_r} -eq 0 ]] && echo ok || echo "FAILED rc=${rc_r}") (background; ${PD}/logs/rederive.driver.log)"
  [[ "${rc_r}" -eq 0 ]] || { FINAL_RC="${rc_r}"; }
else
  rc_r=0; do_step rederive || rc_r=$?
fi
[[ "${rc_n}" -eq 0 ]] || { FINAL_RC="${rc_n}"; exit "${rc_n}"; }
[[ "${rc_r}" -eq 0 ]] || { FINAL_RC="${rc_r}"; exit "${rc_r}"; }
do_step crossasm || exit $?
do_step migrate || exit $?
do_step final || exit $?
if [[ "${GATE_REFUSED}" != 0 ]]; then say "plan printed; a real run would have been refused by the gate (exit ${GATE_REFUSED})"; fi
FINAL_RC="${GATE_REFUSED}"
exit "${FINAL_RC}"
}
main "$@"
