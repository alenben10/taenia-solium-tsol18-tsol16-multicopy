#!/usr/bin/env bash
# Round 2 cross-assembly locus comparison (R1-29): whole-assembly alignment + reciprocal placement, four states.
#
#   workflow/04_loci_next/run_cross_assembly_r2.sh <ds1> <ds2> [<ds3> <ds4>]     e.g. tsol_wbps tsol_mex
#   THREADS=4 workflow/04_loci_next/run_cross_assembly_r2.sh tsol_wbps tsol_mex tsol_hua tsol_pun
#   DRY_RUN=1 ... print the commands only;  FORCE=1 ... redo every step
#
# Method: CROSS_ASSEMBLY.md (round 1 + "Round 2").  Refuses a dataset without results/loci_next/<ds>/<ds>.loci_final.tsv,
# without its locus proteins data/loci_next/<ds>/rerun/loci_bits/<ds>.locus_protein.faa, or whose locus_rule_id is not
# the one in fixed_rule.json.  CPU only, nice 10.  THREADS (default 1) = minimap2/miniprot threads for genome prep and
# whole-assembly alignment, and the number of `place` jobs run at once (each single-threaded, ~1-2 GB RAM).
# Never writes under data/search or data/loci.
#
# Steps (idempotent: a step whose command line is unchanged and whose marker exists in data/loci_next/crossasm/.ok/
# is skipped; timings in data/loci_next/crossasm/logs/timing.tsv)
#  1 genomes: data/loci_next/crossasm/genomes/<ds>.fa (+ .asm10.mmi, .mpi).  Round-1 files of
#    data/search_validation/crossasm/genomes are symlinked when the md5 of the plain FASTA equals that of the
#    decompressed registry genome; otherwise the FASTA is decompressed and the indexes are built.
#  2 whole-assembly alignment for every ordered pair A -> B (query A, target B), presets asm5 (decision) and asm10
#    (sensitivity): minimap2 -x <preset> -c --secondary=yes -N 5  -> data/loci_next/crossasm/wga/<A>__vs__<B>.<preset>.paf.gz
#  3 cross_assembly.py place with --loci-b (reciprocal) and --wga-paf for every ordered pair
#    -> data/loci_next/crossasm/<A>__vs__<B>.locus_correspondence.tsv (+ queries, PAFs, logs)
#    -> results/loci_next/crossasm/<A>__vs__<B>.summary.tsv, <A>__vs__<B>.wga_concordance.tsv
#  4 presence matrix per A -> results/loci_next/crossasm/<A>.locus_presence_matrix.tsv
#  5 same-isolate calibration (when tsol_wbps and tsol_mex are both in the run)
#    -> results/loci_next/crossasm/calibration_same_isolate.tsv
#  6 key numbers (crossasm_<a>_vs_<b>[_hc]_*) -> results/loci_next/r2_key_numbers.tsv (upsert by name)
set -euo pipefail
[[ $# -ge 2 && $# -le 4 ]] || { sed -n '2,12p' "$0"; exit 2; }
DSS=("$@")
REPO="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
cd "${REPO}"
NEXT=workflow/04_loci_next
REG=${NEXT}/assemblies_r2.tsv
THREADS="${THREADS:-1}"
export PYTHONDONTWRITEBYTECODE=1 CUDA_VISIBLE_DEVICES="" OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
PY="${PY:-python}"
if [[ -z "${MINIMAP2_BIN:-}" ]]; then
  MINIMAP2_BIN="$(awk -F': *' '$1=="tool_minimap2"{print $2}' config/paths.local.yml 2>/dev/null || true)"
  MINIMAP2_BIN="${MINIMAP2_BIN:-minimap2}"
fi
if [[ -z "${MINIPROT_BIN:-}" ]]; then
  MINIPROT_BIN="$(command -v miniprot || true)"
  [[ -n "${MINIPROT_BIN}" || -z "${CONDA_PREFIX:-}" ]] || MINIPROT_BIN="${CONDA_PREFIX}/bin/miniprot"
fi
export MINIMAP2_BIN MINIPROT_BIN
O=data/loci_next/crossasm
G=${O}/genomes
R1G=data/search_validation/crossasm/genomes
RES=results/loci_next/crossasm
CODE_SHA="$(sha256sum ${NEXT}/cross_assembly.py | cut -c1-16)"   # part of every python step's command line:
                                                                # a code change re-runs place/matrix/calibration
log() { echo "[crossasm_r2 $(date +%H:%M:%S)] $*" >&2; }
case "$(readlink -f "${O}")/" in "${REPO}/data/search/"*|"${REPO}/data/loci/"*) echo "bad output dir" >&2; exit 4;; esac

# ------------------------------------------------------------------------------------------------- checks
RULE_ID="$(${PY} -c 'import json,sys; print(json.load(open(sys.argv[1]))["locus_rule_id"])' ${NEXT}/fixed_rule.json)"
declare -A GENOME SHORT
for ds in "${DSS[@]}"; do
  row="$(awk -F'\t' -v d="${ds}" '$1==d' "${REG}")"
  [[ -n "${row}" ]] || { echo "refusing: unknown dataset ${ds} (see ${REG})" >&2; exit 2; }
  IFS=$'\t' read -r _ short _ _ genome _ <<< "${row}"
  GENOME[${ds}]="${genome}"; SHORT[${ds}]="${short}"
  loci=results/loci_next/${ds}/${ds}.loci_final.tsv
  prot=data/loci_next/${ds}/rerun/loci_bits/${ds}.locus_protein.faa
  for f in "${loci}" "${prot}" "${genome}"; do
    [[ -f "${f}" ]] || { echo "refusing ${ds}: missing ${f}" >&2; exit 3; }
  done
  ids="$(${PY} -c 'import sys,pandas as pd; print(",".join(map(str, sorted(pd.read_csv(sys.argv[1], sep="\t", usecols=["locus_rule_id"]).locus_rule_id.astype(str).unique()))))' "${loci}")"
  [[ "${ids}" == "${RULE_ID}" ]] || { echo "refusing ${ds}: locus_rule_id '${ids}' != fixed rule '${RULE_ID}'" >&2; exit 3; }
done
[[ "$(printf '%s\n' "${DSS[@]}" | sort -u | wc -l)" -eq ${#DSS[@]} ]] || { echo "duplicate dataset" >&2; exit 2; }
[[ "${DRY_RUN:-0}" == 1 ]] || { command -v "${MINIMAP2_BIN}" >/dev/null && command -v "${MINIPROT_BIN}" >/dev/null; } \
  || { echo "minimap2 (${MINIMAP2_BIN}) or miniprot (${MINIPROT_BIN}) not found" >&2; exit 3; }

TIMING=${O}/logs/timing.tsv
if [[ "${DRY_RUN:-0}" != 1 ]]; then
  mkdir -p "${G}" "${O}/wga" "${O}/logs" "${O}/.ok" "${RES}"
  [[ -f "${TIMING}" ]] || printf "step\tstatus\twall_s\tthreads\tdate\n" > "${TIMING}"
fi

run() {  # run <step> <cmd...>   (command line = marker content)
  local step="$1"; shift
  local sig; sig="$(printf '%q ' "$@")"
  if [[ "${DRY_RUN:-0}" == 1 ]]; then echo "[${step}] ${sig}"; return 0; fi
  local mk="${O}/.ok/${step}.ok"
  if [[ "${FORCE:-0}" != 1 && -f "${mk}" && "$(cat "${mk}")" == "${sig}" ]]; then log "skip ${step} (done)"; return 0; fi
  rm -f "${mk}"
  log "run ${step}"
  local t0; t0=$(date +%s)
  if nice -n 10 "$@" > "${O}/logs/${step}.log" 2>&1; then
    printf "%s\tok\t%s\t%s\t%s\n" "${step}" "$(( $(date +%s) - t0 ))" "${THREADS}" "$(date -Is)" >> "${TIMING}"
    printf '%s' "${sig}" > "${mk}"
  else
    printf "%s\tFAILED\t%s\t%s\t%s\n" "${step}" "$(( $(date +%s) - t0 ))" "${THREADS}" "$(date -Is)" >> "${TIMING}"
    log "FAILED ${step} (see ${O}/logs/${step}.log)"; return 1
  fi
}

# ------------------------------------------------------------------------------------------------- 1 genomes
prep_genome() {  # bash -c target: prep_genome <ds> <source genome>
  local ds="$1" src="$2" md5s md5r
  md5s="$(zcat -f "${src}" | md5sum | cut -c1-32)"
  if [[ -f "${R1G}/${ds}.fa" ]] && [[ "$(md5sum < "${R1G}/${ds}.fa" | cut -c1-32)" == "${md5s}" ]]; then
    ln -sfn "../../../../${R1G}/${ds}.fa" "${G}/${ds}.fa"
    for ext in asm10.mmi mpi; do
      [[ -f "${R1G}/${ds}.${ext}" ]] && ln -sfn "../../../../${R1G}/${ds}.${ext}" "${G}/${ds}.${ext}"
    done
    echo "${ds}: reused round-1 FASTA (md5 ${md5s})"
  else
    rm -f "${G}/${ds}.fa" "${G}/${ds}.asm10.mmi" "${G}/${ds}.mpi"
    zcat -f "${src}" > "${G}/${ds}.fa.tmp" && mv "${G}/${ds}.fa.tmp" "${G}/${ds}.fa"
    echo "${ds}: decompressed ${src} (md5 ${md5s})"
  fi
  [[ -e "${G}/${ds}.asm10.mmi" ]] || "${MINIMAP2_BIN}" -t "${THREADS}" -x asm10 -d "${G}/${ds}.asm10.mmi" "${G}/${ds}.fa"
  [[ -e "${G}/${ds}.mpi" ]] || "${MINIPROT_BIN}" -t "${THREADS}" -d "${G}/${ds}.mpi" "${G}/${ds}.fa"
  md5r="$(md5sum < "${G}/${ds}.fa" | cut -c1-32)"
  [[ "${md5r}" == "${md5s}" ]] || { echo "md5 mismatch ${ds}" >&2; return 1; }
  echo "${md5s}  ${src}" > "${G}/${ds}.src.md5"
}
export -f prep_genome
export G R1G THREADS
for ds in "${DSS[@]}"; do
  run "genome.${ds}" bash -c 'prep_genome "$@"' _ "${ds}" "${GENOME[${ds}]}"
done

# ------------------------------------------------------------------------------------------------- 2 WGA
for A in "${DSS[@]}"; do for B in "${DSS[@]}"; do
  [[ "${A}" == "${B}" ]] && continue
  for P in asm5 asm10; do
    paf=${O}/wga/${A}__vs__${B}.${P}.paf.gz
    run "wga.${A}__vs__${B}.${P}" bash -c 'set -o pipefail; "$1" -t "$2" -x "$3" -c --secondary=yes -N 5 "$4" "$5" | gzip -1 > "$6.tmp" && mv "$6.tmp" "$6"' \
      _ "${MINIMAP2_BIN}" "${THREADS}" "${P}" "${G}/${B}.fa" "${G}/${A}.fa" "${paf}"
  done
done; done

# ------------------------------------------------------------------------------------------------- 3 place (parallel)
place_pair() {
  local A="$1" B="$2"
  run "place.${A}__vs__${B}" env CROSSASM_CODE_SHA="${CODE_SHA}" "${PY}" -B ${NEXT}/cross_assembly.py place \
    --loci-a results/loci_next/${A}/${A}.loci_final.tsv \
    --protein-a data/loci_next/${A}/rerun/loci_bits/${A}.locus_protein.faa \
    --genome-a ${G}/${A}.fa --index-a ${G}/${A}.asm10.mmi \
    --genome-b ${G}/${B}.fa --index-b ${G}/${B}.asm10.mmi --miniprot-index-b ${G}/${B}.mpi \
    --loci-b results/loci_next/${B}/${B}.loci_final.tsv \
    --wga-paf ${O}/wga/${A}__vs__${B}.asm5.paf.gz --wga-paf-sens ${O}/wga/${A}__vs__${B}.asm10.paf.gz \
    --name-a ${A} --name-b ${B} --outdir ${O} \
    --summary-out ${RES}/${A}__vs__${B}.summary.tsv --concordance-out ${RES}/${A}__vs__${B}.wga_concordance.tsv
}
pids=()
for A in "${DSS[@]}"; do for B in "${DSS[@]}"; do
  [[ "${A}" == "${B}" ]] && continue
  if [[ "${DRY_RUN:-0}" == 1 ]]; then place_pair "${A}" "${B}"; continue; fi
  while (( $(jobs -rp | wc -l) >= THREADS )); do wait -n || true; done
  place_pair "${A}" "${B}" & pids+=($!)
done; done
fail=0
for p in "${pids[@]}"; do wait "${p}" || fail=1; done
[[ ${fail} == 0 ]] || { log "a place step failed"; exit 1; }

# ------------------------------------------------------------------------------------------------- 4 matrix
for A in "${DSS[@]}"; do
  tabs=()
  for B in "${DSS[@]}"; do [[ "${A}" == "${B}" ]] || tabs+=("${O}/${A}__vs__${B}.locus_correspondence.tsv"); done
  run "matrix.${A}" env CROSSASM_CODE_SHA="${CODE_SHA}" "${PY}" -B ${NEXT}/cross_assembly.py matrix --tables "${tabs[@]}" \
    --loci-a results/loci_next/${A}/${A}.loci_final.tsv --mode reciprocal_wga_r2 \
    --out ${RES}/${A}.locus_presence_matrix.tsv
done

# ------------------------------------------------------------------------------------------------- 5 calibration
in_run() { local x; for x in "${DSS[@]}"; do [[ "${x}" == "$1" ]] && return 0; done; return 1; }
if in_run tsol_wbps && in_run tsol_mex; then
  run calibration env CROSSASM_CODE_SHA="${CODE_SHA}" "${PY}" -B ${NEXT}/cross_assembly.py calibrate \
    --tables ${O}/tsol_wbps__vs__tsol_mex.locus_correspondence.tsv ${O}/tsol_mex__vs__tsol_wbps.locus_correspondence.tsv \
    --out ${RES}/calibration_same_isolate.tsv
fi

# ------------------------------------------------------------------------------------------------- 6 key numbers
tabs=(); shorts=()
for A in "${DSS[@]}"; do
  shorts+=(--short "${A}=${SHORT[${A}]}")
  for B in "${DSS[@]}"; do [[ "${A}" == "${B}" ]] || tabs+=("${O}/${A}__vs__${B}.locus_correspondence.tsv"); done
done
run "keynumbers.$(IFS=_; echo "${DSS[*]}")" env CROSSASM_CODE_SHA="${CODE_SHA}" bash -c '"$1" -B "$2"/cross_assembly.py keynumbers --out "$3" "${@:5}" && "$1" -B "$2"/key_numbers.py upsert-tsv "$3"' \
  _ "${PY}" "${NEXT}" "${O}/key_numbers.$(IFS=_; echo "${DSS[*]}").tsv" -- "${shorts[@]}" --tables "${tabs[@]}"
log "done: ${RES}"
