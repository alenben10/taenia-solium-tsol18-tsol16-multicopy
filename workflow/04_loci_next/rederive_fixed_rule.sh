#!/usr/bin/env bash
# Round 2: re-derive the loci of ONE assembly under the FIXED locus rule (FIXED_RULE.md / fixed_rule.json) from the
# production hit tables (no re-search), with domain-based family assignment, TE/repeat filter and tidy exports.
#
#   workflow/04_loci_next/rederive_fixed_rule.sh <dataset>        dataset = tsol_wbps | tsol_mex | tsol_hua | tsol_pun
#   DRY_RUN=1 workflow/04_loci_next/rederive_fixed_rule.sh tsol_hua    # print the commands only
#
# Registry (genome, GFF, gene-level Pfam table, controls, pilot contigs): workflow/04_loci_next/assemblies_r2.tsv.
# Refuses a dataset unless data/search/<ds>.done, both hit tables data/search/<ds>_{c50,self}/<..>.hits.tsv.gz and
# their .sha256 files exist. Never writes under data/search or data/loci: the hit tables are COPIED (sha256-checked)
# by rerun_dataset.sh into data/loci_next/<ds>/rerun/input/. Outputs: data/loci_next/<ds>/ (working files, logs,
# RULE.json) and results/loci_next/<ds>/ (tidy tables), results/loci_next/assembly_summary.tsv (own row replaced),
# results/loci_next/r2_key_numbers.tsv (own rows upserted by name). One thread, nice 10, CPU only (no GPU).
# Idempotent: a step whose command line is unchanged and whose marker exists is skipped (FORCE=1 redoes everything).
#
# Steps
#  1 rerun_dataset.sh (SWEEP=0): copy hits -> bits-mode loci (fixed rule, support clusters) and E-value-mode loci
#    (sensitivity) -> annotate vs gene models (if a GFF exists) -> locus Pfam scan -> validate_loci (hc v0/v1/v2;
#    bits run: rule v1 on the c50-standardised E; E-value run: production rule v0 on the per-ORF E)
#  2 module-10 unit classifier (frozen; --tag <ds> = same-species reference exclusion) on the locus proteins
#  3 locus_family.py assign (both modes)
#  4 te_repeat_filter.py prep/run/filter on the fixed-rule loci (family column family_locus, max copies 3)
#  5 export_fixed_rule.py (results/loci_next/<ds>/, assembly_summary.tsv, r2_key_numbers.tsv)
#  6 benchmarks (tsol_wbps only: gene models + curated OAF loci; validation/benchmark_family.py)
#  7 RULE.json (fixed_rule.json + input hit sha256 + code sha256 + tool versions + timestamp)
set -euo pipefail
[[ $# -eq 1 ]] || { sed -n '2,8p' "$0"; exit 2; }
DS="$1"
REPO="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
cd "${REPO}"
NEXT=workflow/04_loci_next
REG=${NEXT}/assemblies_r2.tsv
export PYTHONDONTWRITEBYTECODE=1 CUDA_VISIBLE_DEVICES="" OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
# the module-10 classifier calls `mmseqs`, `hmmsearch`, `phmmer` from PATH: the CPU builds of the active env first
if [[ -n "${CONDA_PREFIX:-}" ]]; then export PATH="${CONDA_PREFIX}/bin:${PATH}"; fi
PY="${PY:-python}"
row="$(awk -F'\t' -v d="${DS}" '$1==d' "${REG}")"
[[ -n "${row}" ]] || { echo "unknown dataset ${DS} (see ${REG})" >&2; exit 2; }
IFS=$'\t' read -r _ SHORT ACC LABEL GENOME GFF GENE_PFAM CONTROLS PILOT <<< "${row}"
MAIN=data/search/${DS}_c50/${DS}_c50.hits.tsv.gz
SELF=data/search/${DS}_self/${DS}_self.hits.tsv.gz
for f in "data/search/${DS}.done" "${MAIN}" "${MAIN}.sha256" "${SELF}" "${SELF}.sha256" "${GENOME}"; do
  [[ -f "${f}" ]] || { echo "refusing ${DS}: missing ${f} (search not finished?)" >&2; exit 3; }
done
[[ "${GFF}" == none || -f "${GFF}" ]] || { echo "missing GFF ${GFF}" >&2; exit 3; }
OUT=data/loci_next/${DS}
RESD=results/loci_next/${DS}
RR=${OUT}/rerun
case "$(readlink -f "${OUT}")/" in "${REPO}/data/search/"*|"${REPO}/data/loci/"*) echo "bad OUT" >&2; exit 4;; esac
TIMING=${OUT}/logs/timing.tsv
log() { echo "[rederive ${DS} $(date +%H:%M:%S)] $*" >&2; }
if [[ "${DRY_RUN:-0}" != 1 ]]; then
  mkdir -p "${OUT}/logs" "${OUT}/.ok" "${RESD}" results/loci_next
  [[ -f "${TIMING}" ]] || printf "step\tstatus\twall_s\tmax_rss_kb\tdate\n" > "${TIMING}"
fi

run() {  # run <step> <cmd...>
  local step="$1"; shift
  local sig; sig="$(printf '%q ' "$@")"
  if [[ "${DRY_RUN:-0}" == 1 ]]; then echo "[${step}] ${sig}"; return 0; fi
  if [[ "${FORCE:-0}" != 1 && -f "${OUT}/.ok/${step}" && "$(cat "${OUT}/.ok/${step}")" == "${sig}" ]]; then
    log "skip ${step} (done)"; return 0
  fi
  log "run  ${step}"
  rm -f "${OUT}/.ok/${step}"
  local tf="${OUT}/logs/${step}.time"
  /usr/bin/time -f "%e\t%M" -o "${tf}" nice -n 10 "$@" > "${OUT}/logs/${step}.log" 2>&1 \
    || { log "FAILED ${step} (see ${OUT}/logs/${step}.log)"; tail -20 "${OUT}/logs/${step}.log" >&2; exit 1; }
  printf "%s\tok\t%s\t%s\n" "${step}" "$(tail -1 "${tf}")" "$(date -Is)" >> "${TIMING}"
  echo "${sig}" > "${OUT}/.ok/${step}"
}
T0=$(date +%s)

# ---- 1. loci (fixed rule + E-value sensitivity), annotation, locus Pfam, validation ----
GFF_ARG=none; [[ "${GFF}" != none ]] && GFF_ARG="${GFF}"
run rerun env RES="${OUT}/rerun_tables" SWEEP=0 MITO="data/search/${DS}.mito_contigs.txt" PILOT_CONTIGS="${PILOT}" \
    SEARCH_DIRS="main=data/search/${DS}_c50,self=data/search/${DS}_self" PFAM="${GENE_PFAM}" CONTROLS="${CONTROLS}" \
    DOMAIN_CPUS=1 PY="${PY}" ${NEXT}/rerun_dataset.sh "${DS}" "${MAIN}" "${SELF}" "${GENOME}" "${GFF_ARG}" "${RR}"

ANN=yes; [[ "${GFF}" == none ]] && ANN=no
for MODE in bits evalue; do
  D=${RR}/loci_${MODE}
  # ---- 2. module-10 unit rule on the locus proteins (frozen classifier; outputs only under ${OUT}/units_${MODE}) ----
  [[ "${DRY_RUN:-0}" == 1 ]] || mkdir -p "${OUT}/units_${MODE}" "${OUT}/family_${MODE}"
  if [[ "${DRY_RUN:-0}" != 1 && -f "${D}/${DS}.locus_protein.faa" ]] && ! grep -q '^>' "${D}/${DS}.locus_protein.faa"; then
    # zero loci (a RESULT, e.g. a negative control): the classifier cannot read an empty FASTA; header-only outputs
    # (locus_family.py empty-units refuses unless the locus table is header-only, so a failed step still fails)
    run "units_${MODE}" "${PY}" -B ${NEXT}/locus_family.py empty-units --faa "${D}/${DS}.locus_protein.faa" \
        --loci-final "${D}/validation/${DS}_loci_final.tsv" --out "${OUT}/units_${MODE}/${DS}.loci"
  else
    run "units_${MODE}" python3 -I -B workflow/10_antigen_family/22_classify_units.py --faa "${D}/${DS}.locus_protein.faa" \
        --tag "${DS}" --out "${OUT}/units_${MODE}/${DS}.loci" --cpu 1
  fi
  # ---- 3. family from the domain on the locus ----
  RULE=(--hc-support-rule v1 --hc-evalue-column auto)
  [[ "${MODE}" == evalue ]] && RULE=(--hc-support-rule v0 --hc-evalue-column best_chain_evalue)
  run "family_${MODE}" "${PY}" -B ${NEXT}/locus_family.py assign --dataset "${DS}" \
      --loci-final "${D}/validation/${DS}_loci_final.tsv" --locus-pfam "${D}/${DS}.locus_pfam.tsv" \
      --units-prefix "${OUT}/units_${MODE}/${DS}.loci" --annotated "${ANN}" "${RULE[@]}" \
      --out-family "${OUT}/family_${MODE}/${DS}.locus_family.tsv" \
      --out-final "${OUT}/family_${MODE}/${DS}.loci_final_pre_te.tsv" --out-json "${OUT}/family_${MODE}/${DS}.locus_family.json"
done

# ---- 4. TE / repeat filter on the fixed-rule loci (blastn copy number needs an uncompressed genome copy) ----
TE=${OUT}/te_filter
GPLAIN=${OUT}/genome/${DS}.fa
if [[ "${DRY_RUN:-0}" != 1 ]]; then
  mkdir -p "${TE}" "${OUT}/genome"
  if [[ ! -s "${GPLAIN}" ]]; then log "gunzip genome -> ${GPLAIN}"; gzip -dc "${GENOME}" > "${GPLAIN}.tmp" && mv "${GPLAIN}.tmp" "${GPLAIN}"; fi
fi
# baseline genes for the copy-number percentile: WBPS-style GFF only; the cut-off itself is FIXED at 3 (fixed_rule.json)
TEGFF=none; [[ "${GFF}" == *WBPS19* ]] && TEGFF="${GFF}"
FINAL_PRE=${OUT}/family_bits/${DS}.loci_final_pre_te.tsv
run te_prep "${PY}" -B ${NEXT}/te_repeat_filter.py prep --loci "${FINAL_PRE}" --genome "${GPLAIN}" --gff "${TEGFF}" \
    --pfam-hmm data/pfam/Pfam-A.hmm --outdir "${TE}"
run te_run "${PY}" -B ${NEXT}/te_repeat_filter.py run --genome "${GPLAIN}" --outdir "${TE}" --chunk-size 250
run te_filter "${PY}" -B ${NEXT}/te_repeat_filter.py filter --loci "${FINAL_PRE}" --locus-pfam "${RR}/loci_bits/${DS}.locus_pfam.tsv" \
    --locus-protein "${RR}/loci_bits/${DS}.locus_protein.faa" --chains "${RR}/loci_bits/${DS}.chains.tsv" \
    --metadata data/library/library_metadata.tsv.gz data/library/self_set_metadata.tsv --outdir "${TE}" \
    --family-column family_locus --max-copies 3 \
    --out-loci "${TE}/${DS}.te_filter_loci.tsv" --out-summary "${TE}/${DS}.te_filter_summary.tsv"

# ---- 5. exports ----
run export "${PY}" -B ${NEXT}/export_fixed_rule.py --dataset "${DS}" --workdir "${OUT}" --resdir "${RESD}"

# ---- 6. benchmarks against gene models and curated OAF loci (WBPS only) ----
if [[ "${DS}" == tsol_wbps ]]; then
  run benchmark "${PY}" -B ${NEXT}/validation/benchmark_family.py --dataset "${DS}" --workdir "${OUT}" \
      --gff3 "${GFF}" --pfam "${GENE_PFAM}" --pilot-contigs "${PILOT}" --outdir results/loci_next/benchmark
fi

# ---- 7. RULE.json (always rewritten: records what produced the current outputs) ----
if [[ "${DRY_RUN:-0}" == 1 ]]; then
  echo "[rule_json] ${PY} -B ${NEXT}/rule_manifest.py dataset --dataset ${DS} --workdir ${OUT}"
else
  nice -n 10 "${PY}" -B ${NEXT}/rule_manifest.py dataset --dataset "${DS}" --workdir "${OUT}" \
      --hits "${RR}/input/$(basename "${MAIN}")" --hits "${RR}/input/$(basename "${SELF}")" > "${OUT}/logs/rule_json.log" 2>&1 \
    || { log "FAILED rule_json"; cat "${OUT}/logs/rule_json.log" >&2; exit 1; }
  log "done in $(( $(date +%s) - T0 )) s (this invocation); RULE ${OUT}/RULE.json; results ${RESD}/"
fi
