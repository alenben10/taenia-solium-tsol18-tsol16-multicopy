#!/usr/bin/env bash
# Production driver: translated search + locus calling for all four T. solium assemblies.
#
#   nohup setsid nice -n 10 bash workflow/07_run/run_all_genomes.sh > /dev/null 2>&1 &
#   (run from the repository root; see workflow/07_run/README.md)
#
# Datasets, processed sequentially in this order:
#   tsol_wbps  WBPS19 PRJNA170813 (TsM assembly)        GFF3: WBPS19 annotations
#   tsol_mex   GCA_001870725.1, FCS-cleaned              GFF:  GenBank annotation of GCA_001870725.1
#   tsol_hua   GCA_002082475.1, FCS-cleaned              (unannotated)
#   tsol_pun   GCA_002221735.1, FCS-cleaned              (unannotated)
# Per dataset (each step leaves a marker in data/search/driver_state/<ds>/; the dataset leaves
# data/search/<ds>.done when everything is finished):
#   mito     identify_mito_contigs.py vs NC_004022.1 -> data/search/<ds>.mito_contigs.{tsv,txt}
#   search   run_translated_search.sh vs production library  -> data/search/<ds>_<LIB_TAG>/
#   self     run_translated_search.sh vs self_set (318 T. solium proteins) -> data/search/<ds>_self/
#   loci     hsp_to_loci.py (both hit tables, both metadata files) under the round-2 FIXED rule:
#            bit-score anchors >= 63 bits, members >= 43 bits, support clusters (workflow/04_loci_next/FIXED_RULE.md;
#            command of workflow/04_loci_next/MIGRATION.md section 2) -> data/loci/<ds>/
#   annot    annotate_loci.py (only where a gene-model GFF exists) -> data/loci/<ds>/
#   validate locus_domains.py (Pfam scan of the translated loci) + validate_loci.py (hc rule v1)
#            -> data/loci/<ds>/<ds>.loci_final.tsv (read by workflow/11_integration) + results/loci/
# (Migrated after the four-assembly production run by workflow/03_search_next/run_post_driver.sh, step
#  `migrate`; the E-value-anchor production versions are kept in workflow/04_loci/superseded_production_evalue/.
#  Datasets finished before the migration keep their data/loci/<ds>/ and are skipped; their fixed-rule loci are
#  in data/loci_next/<ds>/ and results/loci_next/<ds>/.)
# mmseqs: MMSEQS_BIN, else ADHESOME_TOOL_MMSEQS, else `mmseqs` on PATH -- set ADHESOME_TOOL_MMSEQS to the GPU build
#  (`tool_mmseqs` of config/paths.local.yml), otherwise the CPU mmseqs of the active environment would be used.
#
# Re-runnable: finished datasets are skipped; an interrupted search resumes from its last finished
# chunk (run_translated_search.sh is itself resumable); a loci/annot step interrupted midway is
# redone from scratch (it writes into a staging directory that is renamed on success).
# Only one driver can run at a time (flock on data/search/driver.lock).
#
# Environment overrides: THREADS_SEARCH (12), LIB_TAG (c50; see README for the pilot-based choice),
#   DATASETS ("tsol_wbps tsol_mex tsol_hua tsol_pun"), THREADS_DOMAINS (1; hmmer threads of step 6),
#   PILOT_CONTIGS (unset: no pilot/rest split in the tsol_wbps reports).
# Testing only: SEARCH_ROOT / LOCI_ROOT / TDB_MAIN override the output roots and the main target DB;
#   dataset "test_slice" takes its genome from TEST_GENOME and uses the WBPS GFF3.
set -euo pipefail

main() {
REPO="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
cd "${REPO}"

THREADS_SEARCH="${THREADS_SEARCH:-12}"
LIB_TAG="${LIB_TAG:-c50}"
DATASETS="${DATASETS:-tsol_wbps tsol_mex tsol_hua tsol_pun}"
export MMSEQS_BIN="${MMSEQS_BIN:-${ADHESOME_TOOL_MMSEQS:-mmseqs}}"

SEARCH_ROOT="${SEARCH_ROOT:-${REPO}/data/search}"
LOCI_ROOT="${LOCI_ROOT:-${REPO}/data/loci}"
TDB_MAIN="${TDB_MAIN:-${REPO}/data/search/targetdb/library_${LIB_TAG}}"
TDB_SELF="${REPO}/data/search/targetdb/self_set"
MITO_REF="${REPO}/data/search/ref/NC_004022.1.fasta"
META_MAIN="${REPO}/data/library/library_metadata.tsv.gz"
META_SELF="${REPO}/data/library/self_set_metadata.tsv"
SUPPORT_CLUSTERS="${REPO}/data/library/clusters/support_clusters_c50.tsv.gz"   # library-level artefact (MIGRATION.md section 1)
DLOG="${SEARCH_ROOT}/driver.log"
STATUS="${SEARCH_ROOT}/driver.status"
mkdir -p "${SEARCH_ROOT}/driver_state" "${LOCI_ROOT}"

# conda env (python 3.11 + pandas for 04_loci); never modified here
# shellcheck disable=SC1091
source "${ADHESOME_CONDA_BASE:-$(conda info --base)}"/etc/profile.d/conda.sh
conda activate adhesome
PY="$(command -v python)"
export PYTHON_BIN="${PY}"

exec 8>"${SEARCH_ROOT}/driver.lock"
flock -n 8 || { echo "another run_all_genomes.sh holds ${SEARCH_ROOT}/driver.lock" >&2; exit 4; }
echo "$$" > "${SEARCH_ROOT}/driver.pid"

dlog() { echo "[$(date '+%Y-%m-%dT%H:%M:%S%z')] $*" >> "${DLOG}"; }
status() { printf '%s\t%s\t%s\t%s\n' "$(date '+%Y-%m-%dT%H:%M:%S%z')" "$$" "$1" "$2" > "${STATUS}"; }
trap 'rc=$?; dlog "driver exiting (rc=${rc})"; status "${CUR_DS:-none}" "exited rc=${rc}"' EXIT
trap 'dlog "SIGTERM/SIGINT received; stopping (all steps are resumable)"; exit 143' TERM INT

genome_of() {
  case "$1" in
    tsol_wbps) echo "${REPO}/data/genomes/raw/wbps/taenia_solium.PRJNA170813.WBPS19.genomic.fa.gz" ;;
    tsol_mex)  echo "${REPO}/data/genomes/tsol_mex.GCA_001870725.1.fcs_clean.fna.gz" ;;
    tsol_hua)  echo "${REPO}/data/genomes/tsol_hua.GCA_002082475.1.fcs_clean.fna.gz" ;;
    tsol_pun)  echo "${REPO}/data/genomes/tsol_pun.GCA_002221735.1.fcs_clean.fna.gz" ;;
    test_slice) echo "${TEST_GENOME:?TEST_GENOME not set}" ;;
    *) return 1 ;;
  esac
}
gff_of() {
  case "$1" in
    tsol_wbps|test_slice) echo "${REPO}/data/annotation/raw/wbps/taenia_solium.PRJNA170813/taenia_solium.PRJNA170813.WBPS19.annotations.gff3.gz" ;;
    tsol_mex)  echo "${REPO}/data/annotation/raw/ncbi/GCA_001870725.1/GCA_001870725.1_MEX_genome_complete.1-6-13_genomic.gff.gz" ;;
    *) echo "" ;;
  esac
}

for f in "${TDB_MAIN}.done" "${TDB_SELF}.done" "${MITO_REF}" "${META_MAIN}" "${META_SELF}" "${SUPPORT_CLUSTERS}"; do
  [[ -s "$f" || -f "$f" ]] || { dlog "ERROR: missing input $f"; exit 1; }
done
dlog "driver start pid=$$ host=$(hostname) lib=${LIB_TAG} threads_search=${THREADS_SEARCH} datasets='${DATASETS}' git=$(git rev-parse --short HEAD 2>/dev/null || echo NA)"

for DS in ${DATASETS}; do
  CUR_DS="${DS}"
  ST="${SEARCH_ROOT}/driver_state/${DS}"; mkdir -p "${ST}"
  if [[ -f "${SEARCH_ROOT}/${DS}.done" ]]; then dlog "${DS}: already done, skipping"; continue; fi
  GENOME="$(genome_of "${DS}")"; GFF="$(gff_of "${DS}")"
  [[ -s "${GENOME}" ]] || { dlog "ERROR: genome missing for ${DS}: ${GENOME}"; exit 1; }
  dlog "${DS}: begin (genome ${GENOME})"
  # pilot/rest split of the reports (region column; reporting only, no effect on loci or classes): only when the
  # operator passes PILOT_CONTIGS=<list> (MIGRATION.md "Post-driver migration as staged": the list is a
  # 03_search_next output, so a default here would be an undeclared back edge of the stage graph)
  PILOT_ARG=(); [[ "${DS}" == tsol_wbps && -n "${PILOT_CONTIGS:-}" ]] && PILOT_ARG=(--pilot-contigs "${PILOT_CONTIGS}")
  ok() { [[ -f "${ST}/$1.ok" ]]; }
  mark() { touch "${ST}/$1.ok"; dlog "${DS}: step $1 done ($(( $(date +%s) - T0 )) s)"; printf '%s\t%s\t%s\n' "$1" "${T0}" "$(date +%s)" >> "${ST}/timing.tsv"; }

  # 1. mitochondrial contigs
  if ! ok mito; then
    status "${DS}" "mito"; T0=$(date +%s)
    "${PY}" -I workflow/03_search/identify_mito_contigs.py "${GENOME}" "${MITO_REF}" > "${SEARCH_ROOT}/${DS}.mito_contigs.tsv.tmp"
    awk -F'\t' 'NR>1 && $6==1 {print $1}' "${SEARCH_ROOT}/${DS}.mito_contigs.tsv.tmp" > "${SEARCH_ROOT}/${DS}.mito_contigs.txt.tmp"
    mv -f "${SEARCH_ROOT}/${DS}.mito_contigs.tsv.tmp" "${SEARCH_ROOT}/${DS}.mito_contigs.tsv"
    mv -f "${SEARCH_ROOT}/${DS}.mito_contigs.txt.tmp" "${SEARCH_ROOT}/${DS}.mito_contigs.txt"
    dlog "${DS}: $(wc -l < "${SEARCH_ROOT}/${DS}.mito_contigs.txt") mitochondrial contig(s)"
    mark mito
  fi

  # 2. search vs production library (resumable inside)
  MAIN_ID="${DS}_${LIB_TAG}"
  if ! ok search; then
    status "${DS}" "search ${MAIN_ID}"; T0=$(date +%s)
    THREADS="${THREADS_SEARCH}" bash workflow/03_search/run_translated_search.sh "${MAIN_ID}" "${GENOME}" "${TDB_MAIN}" "${SEARCH_ROOT}" \
      >> "${SEARCH_ROOT}/${MAIN_ID}.stderr.log" 2>&1
    [[ -f "${SEARCH_ROOT}/${MAIN_ID}/.done" ]] || { dlog "ERROR: ${MAIN_ID} finished without .done"; exit 1; }
    mark search
  fi

  # 3. search vs self set
  SELF_ID="${DS}_self"
  if ! ok self; then
    status "${DS}" "search ${SELF_ID}"; T0=$(date +%s)
    THREADS="${THREADS_SEARCH}" bash workflow/03_search/run_translated_search.sh "${SELF_ID}" "${GENOME}" "${TDB_SELF}" "${SEARCH_ROOT}" \
      >> "${SEARCH_ROOT}/${SELF_ID}.stderr.log" 2>&1
    [[ -f "${SEARCH_ROOT}/${SELF_ID}/.done" ]] || { dlog "ERROR: ${SELF_ID} finished without .done"; exit 1; }
    mark self
  fi

  # 4. HSPs -> chains -> loci (staging dir, renamed on success)
  OUTL="${LOCI_ROOT}/${DS}"
  if ! ok loci; then
    status "${DS}" "hsp_to_loci"; T0=$(date +%s)
    rm -rf "${OUTL}.staging"; mkdir -p "${OUTL}.staging"
    # fixed rule (MIGRATION.md section 2): the explicit threshold/residue options equal the defaults of the migrated
    # hsp_to_loci.py; they are spelled out so that the parameters are visible in the driver log
    "${PY}" workflow/04_loci/hsp_to_loci.py \
      --hits "${SEARCH_ROOT}/${MAIN_ID}/${MAIN_ID}.hits.tsv.gz" \
      --hits "self=${SEARCH_ROOT}/${SELF_ID}/${SELF_ID}.hits.tsv.gz" \
      --metadata "${META_MAIN}" --metadata "${META_SELF}" \
      --genome "${GENOME}" --mito-contigs "${SEARCH_ROOT}/${DS}.mito_contigs.txt" \
      --anchor-mode bits --min-bits 63 --member-min-bits 43 \
      --db-residues main=268904741 --db-residues self=237604 --ref-db-residues 268904741 \
      --support-clusters "${SUPPORT_CLUSTERS}" "${PILOT_ARG[@]}" \
      --outdir "${OUTL}.staging" --prefix "${DS}" > "${OUTL}.staging/hsp_to_loci.log" 2>&1
    rm -rf "${OUTL}"; mv "${OUTL}.staging" "${OUTL}"
    rm -f "${ST}/annot.ok" "${ST}/validate.ok"
    mark loci
  fi

  # 5. loci vs gene models
  if [[ -n "${GFF}" ]] && ! ok annot; then
    status "${DS}" "annotate_loci"; T0=$(date +%s)
    rm -f "${OUTL}/${DS}.loci_annotated.tsv" "${OUTL}/${DS}.genes_hit.tsv"
    "${PY}" workflow/04_loci/annotate_loci.py --loci "${OUTL}/${DS}.loci.tsv" --gff3 "${GFF}" \
      --out-prefix "${OUTL}/${DS}.annot_tmp" > "${OUTL}/annotate_loci.log" 2>&1
    mv -f "${OUTL}/${DS}.annot_tmp.loci_annotated.tsv" "${OUTL}/${DS}.loci_annotated.tsv"
    mv -f "${OUTL}/${DS}.annot_tmp.genes_hit.tsv" "${OUTL}/${DS}.genes_hit.tsv"
    rm -f "${ST}/validate.ok"
    mark annot
  fi

  # 6. locus Pfam scan + validation table (MIGRATION.md section 2; loci_final.tsv is read by workflow/11_integration)
  if ! ok validate; then
    status "${DS}" "validate_loci"; T0=$(date +%s)
    "${PY}" workflow/07_run/locus_domains.py --dataset "${DS}" --genome "${GENOME}" --loci-dir "${OUTL}" \
      --cpus "${THREADS_DOMAINS:-1}" > "${OUTL}/locus_domains.log" 2>&1
    PFAM_ARG=none; CONTROLS_ARG=none
    if [[ "${DS}" == tsol_wbps ]]; then PFAM_ARG=results/domains/tsol_wbps.pfam.tsv; CONTROLS_ARG=default; fi
    "${PY}" workflow/07_run/validate_loci.py --dataset "${DS}" --loci-dir "${OUTL}" \
      --search-dirs "main=${SEARCH_ROOT}/${MAIN_ID},self=${SEARCH_ROOT}/${SELF_ID}" \
      --gff3 "${GFF:-none}" --pfam "${PFAM_ARG}" --controls "${CONTROLS_ARG}" "${PILOT_ARG[@]}" \
      --outdir results/loci --prefix "${DS}" --final-out "${OUTL}/${DS}.loci_final.tsv" --hc-support-rule v1 \
      > "${OUTL}/validate_loci.log" 2>&1
    mark validate
  fi

  touch "${OUTL}/.done" "${SEARCH_ROOT}/${DS}.done"
  dlog "${DS}: DONE"
done
CUR_DS="all"
status "all" "finished"
dlog "all datasets finished"
}
main "$@"
