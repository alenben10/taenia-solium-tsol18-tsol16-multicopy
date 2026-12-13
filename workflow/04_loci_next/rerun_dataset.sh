#!/usr/bin/env bash
# Re-derive loci of one dataset from its kept hit tables (no re-search): evalue-mode (original rule) and bits-mode
# loci, support clusters, annotation, validation (three high_confidence versions), both sweeps, comparison tables.
#
#   workflow/04_loci_next/rerun_dataset.sh <dataset_id> <main_hits.tsv.gz> <self_hits.tsv.gz|none> <genome> <gff3|none> <outdir>
#
# e.g. (after the production run):
#   workflow/04_loci_next/rerun_dataset.sh wbps_final data/search/tsol_wbps_c50/tsol_wbps_c50.hits.tsv.gz \
#       data/search/tsol_wbps_self/tsol_wbps_self.hits.tsv.gz \
#       data/genomes/raw/wbps/taenia_solium.PRJNA170813.WBPS19.genomic.fa.gz \
#       data/annotation/raw/wbps/taenia_solium.PRJNA170813/taenia_solium.PRJNA170813.WBPS19.annotations.gff3.gz \
#       data/search_validation/wbps_final
#
# Hit tables under data/search/ are COPIED to <outdir>/input/ (sha256-checked against the search's .sha256 file)
# and only the copies are read. Nothing is written outside <outdir>, results/loci_validation/ (files prefixed with
# thresholds_ / support_ / sweep_ and tagged with <dataset_id>) and data/search_validation/support_clusters/ (built
# once if missing). One thread, nice 10. Idempotent: a step whose command line is unchanged and whose marker exists
# is skipped (FORCE=1 redoes everything).
#
# Environment (optional):
#   PILOT_CONTIGS  pilot contig list (default data/search_validation/pilot/pilot_contigs.txt; 'none' disables split)
#   MITO           mitochondrial contig list for --mito-contigs (default none)
#   SEARCH_DIRS    validate_loci --search-dirs (e.g. main=data/search/tsol_wbps_c50,self=data/search/tsol_wbps_self)
#   PFAM           Pfam table of the gene models (default results/domains/tsol_wbps.pfam.tsv if GFF is WBPS19, else none)
#   CONTROLS       validate_loci --controls (default: 'default' for the WBPS19 GFF, 'none' otherwise)
#   SWEEP          1 (default) runs both sweeps; 0 skips the anchor sweep
#   DOMAIN_CPUS    hmmer threads for locus_domains.py (default 1)
#   DOMAINS_FROM   dir holding <ds>.locus_domains.tsv/locus_pfam.tsv to copy for the evalue run instead of rescanning
#                  (e.g. data/loci/tsol_wbps = production tables; the evalue loci are identical to production)
#   DB_MAIN, DB_SELF  database residues (defaults c50 268904741, self set 237604)
#   RES            directory for the thresholds_/support_/sweep_ side tables (default results/loci_validation)
set -euo pipefail
[[ $# -eq 6 ]] || { sed -n '2,12p' "$0"; exit 2; }
DS="$1"; MAIN="$2"; SELF="$3"; GENOME="$4"; GFF="$5"; OUT="$6"
REPO="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
cd "${REPO}"
NEXT=workflow/04_loci_next
PY="${PY:-python}"
export PYTHONDONTWRITEBYTECODE=1 CUDA_VISIBLE_DEVICES="" OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
RES="${RES:-results/loci_validation}"  # round 2: overridable (rederive_fixed_rule.sh writes side tables under data/loci_next)
PILOT="${PILOT_CONTIGS:-data/search_validation/pilot/pilot_contigs.txt}"
SC=data/search_validation/support_clusters/support_clusters.tsv.gz
META=(--metadata data/library/library_metadata.tsv.gz --metadata data/library/self_set_metadata.tsv)
DBR=(--db-residues "main=${DB_MAIN:-268904741}" --db-residues "self=${DB_SELF:-237604}")
mkdir -p "${OUT}/input" "${OUT}/logs" "${OUT}/.ok" "${RES}"
TIMING="${OUT}/logs/rerun_timing.tsv"
[[ -f "${TIMING}" ]] || printf "step\tstatus\twall_s\tmax_rss_kb\tdate\n" > "${TIMING}"
PILOT_ARG=(); [[ "${PILOT}" != none ]] && PILOT_ARG=(--pilot-contigs "${PILOT}")
MITO_ARG=(); [[ -n "${MITO:-}" && "${MITO}" != none ]] && MITO_ARG=(--mito-contigs "${MITO}")
log() { echo "[rerun ${DS} $(date +%H:%M:%S)] $*" >&2; }

# run <step> <cmd...>: skip if marker holds the same command; time + peak RSS via /usr/bin/time
run() {
  local step="$1"; shift
  local sig; sig="$(printf '%q ' "$@")"
  if [[ "${FORCE:-0}" != 1 && -f "${OUT}/.ok/${step}" && "$(cat "${OUT}/.ok/${step}")" == "${sig}" ]]; then
    log "skip ${step} (done)"; printf "%s\tskipped\t0\t0\t%s\n" "${step}" "$(date -Is)" >> "${TIMING}"; return 0
  fi
  log "run  ${step}"
  rm -f "${OUT}/.ok/${step}"
  local tf="${OUT}/logs/${step}.time"
  /usr/bin/time -f "%e\t%M" -o "${tf}" nice -n 10 "$@" > "${OUT}/logs/${step}.log" 2>&1 \
    || { log "FAILED ${step} (see ${OUT}/logs/${step}.log)"; tail -20 "${OUT}/logs/${step}.log" >&2; exit 1; }
  printf "%s\tok\t%s\t%s\n" "${step}" "$(tail -1 "${tf}")" "$(date -Is)" | awk -F'\t' -v OFS='\t' '{print $1,$2,$3,$4,$5}' >> "${TIMING}"
  echo "${sig}" > "${OUT}/.ok/${step}"
}

T0=$(date +%s)
# ---- 0. inputs: copy hit tables that live under data/search/ (read-only production area) ----
stage() {  # stage <path> -> echo path to use
  local f="$1"
  [[ "${f}" == none ]] && { echo none; return; }
  local abs; abs="$(readlink -f "${f}")"
  if [[ "${abs}" == "${REPO}/data/search/"* ]]; then
    local dst="${OUT}/input/$(basename "${f}")"
    if [[ ! -f "${dst}" || "$(stat -c %s "${dst}")" != "$(stat -c %s "${abs}")" ]]; then
      log "copy ${f} -> ${dst}"
      cp "${abs}" "${dst}.tmp" && mv "${dst}.tmp" "${dst}"
    fi
    if [[ -f "${abs}.sha256" ]]; then
      local want got; want="$(awk '{print $1}' "${abs}.sha256")"; got="$(sha256sum "${dst}" | awk '{print $1}')"
      [[ "${want}" == "${got}" ]] || { log "sha256 mismatch for ${dst}"; exit 1; }
    fi
    echo "${dst}"
  else
    echo "${f}"
  fi
}
MAIN_USE="$(stage "${MAIN}")"; SELF_USE="$(stage "${SELF}")"
HITS=(--hits "${MAIN_USE}"); [[ "${SELF_USE}" != none ]] && HITS+=(--hits "self=${SELF_USE}")
GFF_ARG="${GFF}"
if [[ -z "${PFAM:-}" ]]; then
  if [[ "${GFF}" == *WBPS19* ]]; then PFAM=results/domains/tsol_wbps.pfam.tsv; else PFAM=none; fi
fi
if [[ -z "${CONTROLS:-}" ]]; then
  if [[ "${GFF}" == *WBPS19* ]]; then CONTROLS=default; else CONTROLS=none; fi
fi

# ---- 1. support clusters (library-level, built once) ----
if [[ ! -s "${SC}" ]]; then
  run support_clusters "${PY}" -B ${NEXT}/build_support_clusters.py --outdir data/search_validation/support_clusters \
      --threads 1 --stats "${RES}/support_cluster_stats.tsv"
fi

# ---- 2. bit-score / E-value derivation on this dataset's tables ----
DER=(--hits "main=${MAIN_USE}" --db-residues "main=${DB_MAIN:-268904741}")
[[ "${SELF_USE}" != none ]] && DER+=(--hits "self=${SELF_USE}" --db-residues "self=${DB_SELF:-237604}")
run derive "${PY}" -B ${NEXT}/derive_bitscore_thresholds.py "${DER[@]}" --label "${DS}" --max-rows 1000000 \
    --out-prefix "${RES}/thresholds_bitscore_derivation_${DS}"

# ---- 3. loci: evalue mode (original rule) and bits mode ----
for MODE in evalue bits; do
  D="${OUT}/loci_${MODE}"
  mkdir -p "${D}"
  EXTRA=(); [[ "${MODE}" == bits ]] && EXTRA=(--support-clusters "${SC}")
  run "loci_${MODE}" "${PY}" -B ${NEXT}/hsp_to_loci.py "${HITS[@]}" "${META[@]}" --genome "${GENOME}" "${MITO_ARG[@]}" \
      "${DBR[@]}" "${PILOT_ARG[@]}" --anchor-mode "${MODE}" "${EXTRA[@]}" --outdir "${D}" --prefix "${DS}"
  if [[ "${GFF}" != none ]]; then
    run "annotate_${MODE}" "${PY}" -B ${NEXT}/annotate_loci.py --loci "${D}/${DS}.loci.tsv" --gff3 "${GFF}" --out-prefix "${D}/${DS}"
  fi
  # ---- 3b. Pfam scan of the translated loci (= workflow/07_run/postprocess_domains.sh, added by the production
  #      operator on 12 Dec 02:18): <ds>.locus_domains.tsv / locus_pfam.tsv must exist before validation, because
  #      high_confidence excuses LC loci whose family is domain-confirmed, blocks novel loci with a TE domain and
  #      adhesome_set needs family_domain_status. One hmmer thread (DOMAIN_CPUS). DOMAINS_FROM=<dir> instead copies
  #      existing tables (e.g. the production ones for the evalue-mode equivalence check).
  if [[ -n "${DOMAINS_FROM:-}" && "${MODE}" == evalue ]]; then
    cp "${DOMAINS_FROM}/${DS}.locus_domains.tsv" "${DOMAINS_FROM}/${DS}.locus_pfam.tsv" "${D}/"
  else
    run "domains_${MODE}" "${PY}" -B ${NEXT}/locus_domains.py --dataset "${DS}" --genome "${GENOME}" --loci-dir "${D}" \
        --cpus "${DOMAIN_CPUS:-1}"
  fi
  # ---- 4. validation (three high_confidence versions; default rule v0 for the evalue run = original) ----
  # evalue run = the original high_confidence rule (per-ORF best_chain_evalue, >= 3 non-self targets);
  # bits run = new default (standardised E, >= 3 support clusters); all three versions are written in both
  RULE=(--hc-support-rule v1 --hc-evalue-column auto)
  [[ "${MODE}" == evalue ]] && RULE=(--hc-support-rule v0 --hc-evalue-column best_chain_evalue)
  run "validate_${MODE}" "${PY}" -B ${NEXT}/validate_loci.py --dataset "${DS}" --loci-dir "${D}" \
      --search-dirs "${SEARCH_DIRS:-none}" --gff3 "${GFF_ARG}" --pfam "${PFAM}" --controls "${CONTROLS}" \
      --outdir "${D}/validation" --prefix "${DS}" "${PILOT_ARG[@]}" "${RULE[@]}"
done

# ---- 5. comparison tables ----
run compare "${PY}" -B ${NEXT}/compare_loci_runs.py --old "${OUT}/loci_evalue/${DS}" --new "${OUT}/loci_bits/${DS}" \
    --dataset "${DS}" "${PILOT_ARG[@]}" --out-prefix "${RES}/thresholds_effect_${DS}"
run support_report "${PY}" -B ${NEXT}/support_report.py --loci-final "${OUT}/loci_bits/validation/${DS}_loci_final.tsv" \
    --dataset "${DS}" --out "${RES}/support_class_changes_${DS}.tsv"

# ---- 6. sweeps ----
run sweep_hc "${PY}" -B ${NEXT}/threshold_sweep.py hc --loci "${OUT}/loci_bits/validation/${DS}_loci_final.tsv" \
    "${PILOT_ARG[@]}" --dataset "${DS}" --summary "${RES}/sweep_hc_${DS}.tsv"
if [[ "${SWEEP:-1}" == 1 ]]; then
  GA=(); [[ "${GFF}" != none ]] && GA=(--gff3 "${GFF}")
  run sweep_anchor "${PY}" -B ${NEXT}/threshold_sweep.py anchor "${HITS[@]}" "${META[@]}" --genome "${GENOME}" \
      "${MITO_ARG[@]}" "${GA[@]}" --support-clusters "${SC}" "${PILOT_ARG[@]}" "${DBR[@]}" --bits 40:110:5 \
      --dataset "${DS}" --outdir "${OUT}/sweep_anchor" --summary "${RES}/sweep_anchor_${DS}.tsv"
fi
# ---- 7. optional legacy-equivalence check against the original code's loci (ORIG_LOCI=<dir>, ORIG_PREFIX=<prefix>) ----
if [[ -n "${ORIG_LOCI:-}" ]]; then
  OP="${ORIG_PREFIX:-${DS}}"
  D="${OUT}/loci_legacy"; mkdir -p "${D}"
  run loci_legacy "${PY}" -B ${NEXT}/hsp_to_loci.py "${HITS[@]}" "${META[@]}" --genome "${GENOME}" "${MITO_ARG[@]}" \
      --anchor-mode evalue --output-columns legacy --outdir "${D}" --prefix "${OP}"
  {
    printf "dataset\tfile\toriginal\tnext_legacy_mode\tidentical\n"
    for f in loci.tsv chains.tsv loci.bed loci.gff3 summary_family.tsv summary_taxon.tsv summary_family_taxon.tsv; do
      if cmp -s "${ORIG_LOCI}/${OP}.${f}" "${D}/${OP}.${f}"; then r=yes; else r=no; fi
      printf "%s\t%s\t%s\t%s\t%s\n" "${DS}" "${f}" "${ORIG_LOCI}/${OP}.${f}" "${D}/${OP}.${f}" "${r}"
    done
    q="$(diff <(grep -v '^seconds_' "${ORIG_LOCI}/${OP}.qc.tsv") <(grep -v '^seconds_' "${D}/${OP}.qc.tsv") >/dev/null && echo yes || echo no)"
    printf "%s\tqc.tsv(without seconds_* timing lines)\t%s\t%s\t%s\n" "${DS}" "${ORIG_LOCI}/${OP}.qc.tsv" "${D}/${OP}.qc.tsv" "${q}"
  } > "${RES}/thresholds_legacy_equivalence_${DS}.tsv"
  log "legacy equivalence: $(awk -F'\t' 'NR>1{print $2":"$5}' "${RES}/thresholds_legacy_equivalence_${DS}.tsv" | tr '\n' ' ')"
fi
T1=$(date +%s)
PEAK=$(awk -F'\t' 'NR>1 && $2=="ok" && $4+0>m {m=$4+0} END {print m+0}' "${TIMING}")
printf "TOTAL(this invocation)\tok\t%s\t%s\t%s\n" "$((T1 - T0))" "${PEAK}" "$(date -Is)" >> "${TIMING}"
log "done in $((T1 - T0)) s; peak RSS of any step ${PEAK} KB; timings ${TIMING}"
