#!/usr/bin/env bash
# Translated search (genome nucleotides -> protein library) with MMseqs2-GPU, run ONCE per dataset.
#
#   run_translated_search.sh <dataset_id> <genome.fna[.gz]> <target_db_prefix> <outdir>
#
# Result directory: <outdir>/<dataset_id>/  (layout documented in workflow/03_search/README.md)
#
# What it does (explicit MMseqs2 modules instead of the opaque `search` workflow, so every
# intermediate that matters is kept and the hit-list cap never binds):
#   1. createdb (contigs, --dbtype 2, input order kept) -> db/query        [kept]
#   2. extractorfs (+ translation, table $TRANSLATION_TABLE) -> db/orfs    [kept]
#   3. PASS 1, in ORF chunks: ungappedprefilter (GPU, --max-seqs $MAX_SEQS) -> align (-a)
#      + per-ORF statistics (prefilter size, accepted hits, prefilter rank of accepted hits).
#      The chunk's prefilter DB is deleted after its statistics are computed (bounded disk).
#   4. Saturated ORFs (prefilter full AND hits reach deep into it; see README) are re-searched
#      in PASS 2 with --max-seqs = number of target sequences, i.e. uncapped.
#   5. ORF-level results merged without duplicates (pass-1 entries of re-searched ORFs replaced)
#      -> aln/final_orf [kept]; offsetalignment -> result/aln (contig coordinates) [kept].
#   6. convertalis -> <dataset>.hits.tsv.gz (+ optional <dataset>.alnseq.tsv.gz with qaln/taln),
#      sha256 files, <dataset>.saturation.tsv, <dataset>.orf_saturation.tsv.gz, .done marker.
#
# Resumable: every step writes steps/<step>.ok; re-running after a kill continues from the first
# unfinished step (a partially written step is deleted and redone). The run is bound to a hash of
# all result-affecting parameters + input checksums (run.params / run.params.sha256); a re-run
# with different inputs/parameters is refused (exit 3) instead of mixing results.
#
# Parameters (environment variables; defaults chosen/validated in README.md):
#   THREADS=$(nproc)  GPU=1  EVALUE=1e-3  MAX_SEQS=4000 (pass-1 cap)  SAT_ACC_FRAC=0.5  SAT_RANK_FRAC=0.5
#   MIN_LENGTH=30 (codons)  TRANSLATION_TABLE=1  ALT_ALI=0  COMP_BIAS_CORR=1
#   PREF_BUDGET=400000000 (max prefilter entries = ORFs x max-seqs per chunk; bounds tmp disk)
#   PASS2=1  WRITE_ALNSEQ=1  KEEP_WORK=0  ALLOW_EMPTY=0  MMSEQS_BIN  PYTHON_BIN
set -euo pipefail
shopt -s nullglob
export MMSEQS_FORCE_MERGE=1   # always write single-file MMseqs DBs

# The whole script is one function so that bash parses it completely before running it
# (editing the file during a long run cannot corrupt the running process).
main() {
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
# shellcheck source=lib/common.sh
source "${HERE}/lib/common.sh"
TOOLS="${HERE}/lib/search_tools.py"

if [[ $# -ne 4 || "$1" == "-h" || "$1" == "--help" ]]; then
  sed -n '2,33p' "$0" | sed 's/^# \{0,1\}//'; exit 2
fi
DATASET="$1"; GENOME="$2"; TDB="$3"; OUTROOT="$4"
[[ "${DATASET}" =~ ^[A-Za-z0-9._-]+$ ]] || { echo "ERROR: dataset_id must match [A-Za-z0-9._-]+" >&2; exit 2; }
[[ -s "${GENOME}" ]] || { echo "ERROR: genome FASTA missing/empty: ${GENOME}" >&2; exit 1; }
[[ -s "${TDB}.dbtype" && -s "${TDB}.index" ]] || { echo "ERROR: target DB not found: ${TDB}" >&2; exit 1; }

THREADS="${THREADS:-$(nproc)}"
# COPY for validation runs (workflow/03_search_next): default GPU=0 (CPU) and never write under
# data/search or data/loci; identical to workflow/03_search/run_translated_search.sh otherwise.
GPU="${GPU:-0}"
if [[ "${GPU}" != "0" ]]; then
  _pid="$(cat "${HERE}/../../data/search/driver.pid" 2>/dev/null || true)"
  if [[ -n "${_pid}" ]] && kill -0 "${_pid}" 2>/dev/null; then
    echo "ERROR: production driver (PID ${_pid}) is alive; refusing GPU=1" >&2; exit 5
  fi
fi
case "$(readlink -m "${OUTROOT}")/" in
  */data/search/*|*/data/loci/*) echo "ERROR: refusing to write under data/search or data/loci" >&2; exit 5;;
esac
EVALUE="${EVALUE:-1e-3}"
MAX_SEQS="${MAX_SEQS:-4000}"
SAT_ACC_FRAC="${SAT_ACC_FRAC:-0.5}"
SAT_RANK_FRAC="${SAT_RANK_FRAC:-0.5}"
MIN_LENGTH="${MIN_LENGTH:-30}"
TRANSLATION_TABLE="${TRANSLATION_TABLE:-1}"
ALT_ALI="${ALT_ALI:-0}"
COMP_BIAS_CORR="${COMP_BIAS_CORR:-1}"
PREF_BUDGET="${PREF_BUDGET:-400000000}"
PASS2="${PASS2:-1}"
WRITE_ALNSEQ="${WRITE_ALNSEQ:-1}"
KEEP_WORK="${KEEP_WORK:-0}"
ALLOW_EMPTY="${ALLOW_EMPTY:-0}"
COLUMNS="query,target,evalue,bits,raw,pident,fident,nident,alnlen,mismatch,gapopen,qstart,qend,qframe,qorfstart,qorfend,qlen,tstart,tend,tlen,qcov,tcov,cigar,qheader,theader"
ALNSEQ_COLUMNS="query,target,qstart,qend,tstart,tend,qaln,taln"

MMSEQS="$(resolve_mmseqs)"
PY="$(resolve_python)"
TDB="$(cd "$(dirname "${TDB}")" && pwd)/$(basename "${TDB}")"
GENOME="$(readlink -f "${GENOME}")"
OUT="${OUTROOT%/}/${DATASET}"
mkdir -p "${OUT}"/{db,aln,result,logs,steps,work}
OUT="$(cd "${OUT}" && pwd)"
LOG="${OUT}/logs/search.log"
TIMING="${OUT}/logs/timing.tsv"
[[ -f "${TIMING}" ]] || printf 'step\tstart\tend\tseconds\n' > "${TIMING}"

# ---- single-writer lock -------------------------------------------------------------------------
exec 9>"${OUT}/.lock"
flock -n 9 || { echo "ERROR: another run_translated_search.sh holds ${OUT}/.lock" >&2; exit 4; }

# ---- parameter + input fingerprint ----------------------------------------------------------------
N_TARGETS="$(db_entries "${TDB}")"
GENOME_SHA="$(sha256_of "${GENOME}")"
TDB_SHA="$("${PY}" "${TOOLS}" hash "${TDB}.index" "${TDB}.dbtype" "${TDB}.lookup" 2>/dev/null || "${PY}" "${TOOLS}" hash "${TDB}.index" "${TDB}.dbtype")"
TDB_FASTA_SHA="$(awk -F'\t' '$1=="fasta_sha256"{print $2}' "${TDB}.manifest.tsv" 2>/dev/null || true)"
MMSEQS_VERSION="$("${MMSEQS}" version)"
PARAMS_NEW="${OUT}/work/run.params.new"
{
  echo "dataset=${DATASET}"
  echo "genome_sha256=${GENOME_SHA}"
  echo "target_db_index_sha256=${TDB_SHA}"
  echo "target_db_fasta_sha256=${TDB_FASTA_SHA:-unknown}"
  echo "target_db_n_sequences=${N_TARGETS}"
  echo "mmseqs_version=${MMSEQS_VERSION}"
  echo "gpu=${GPU}"
  echo "evalue=${EVALUE}"
  echo "pass1_max_seqs=${MAX_SEQS}"
  echo "sat_acc_frac=${SAT_ACC_FRAC}"
  echo "sat_rank_frac=${SAT_RANK_FRAC}"
  echo "pass2=${PASS2}"
  echo "min_length_codons=${MIN_LENGTH}"
  echo "translation_table=${TRANSLATION_TABLE}"
  echo "alt_ali=${ALT_ALI}"
  echo "comp_bias_corr=${COMP_BIAS_CORR}"
  echo "pref_budget=${PREF_BUDGET}"
  echo "columns=${COLUMNS}"
  echo "alnseq_columns=${ALNSEQ_COLUMNS}"
  echo "orf_params=--max-length 32734 --max-gaps 2147483647 --contig-start-mode 2 --contig-end-mode 2 --orf-start-mode 1 --forward-frames 1,2,3 --reverse-frames 1,2,3 --use-all-table-starts 0"
  echo "prefilter_params=--prefilter-mode 1 --min-ungapped-score 15 --mask-n-repeat 0 -c 0 --cov-mode 0"
  echo "align_params=-a 1 --alignment-mode 2 --min-seq-id 0 --min-aln-len 0 --seq-id-mode 0 -c 0 --cov-mode 0 --max-rejected 2147483647 --max-accept 2147483647"
} > "${PARAMS_NEW}"
NEW_SHA="$(sha256_of "${PARAMS_NEW}")"
if [[ -f "${OUT}/run.params.sha256" ]]; then
  OLD_SHA="$(cat "${OUT}/run.params.sha256")"
  if [[ "${OLD_SHA}" != "${NEW_SHA}" ]]; then
    echo "ERROR: ${OUT} belongs to a run with different inputs/parameters. Differences:" >&2
    diff "${OUT}/run.params" "${PARAMS_NEW}" >&2 || true
    echo "Refusing to mix results. Use a new <outdir>/<dataset_id> or delete ${OUT}." >&2
    rm -f "${PARAMS_NEW}"; exit 3
  fi
  if [[ -f "${OUT}/.done" ]]; then
    echo "[run_translated_search] ${DATASET}: already complete (${OUT}/.done); nothing to do." >&2
    rm -f "${PARAMS_NEW}"; exit 0
  fi
  log "RESUMING ${DATASET} in ${OUT} (parameters/inputs unchanged, sha256 ${NEW_SHA})"
else
  mv -f "${PARAMS_NEW}" "${OUT}/run.params"
  echo "${NEW_SHA}" > "${OUT}/run.params.sha256"
  log "NEW RUN ${DATASET} in ${OUT} (run.params sha256 ${NEW_SHA})"
fi
rm -f "${PARAMS_NEW}"

# paths used (not hashed: the data are identified by checksums above); read by reextract.sh
{
  echo "genome_path=${GENOME}"
  echo "target_db_prefix=${TDB}"
  echo "translation_table=${TRANSLATION_TABLE}"
} > "${OUT}/run.paths"

# ---- provenance -----------------------------------------------------------------------------------
{
  echo "### $(ts) invocation: $0 $*"
  echo "host=$(hostname) user=$(id -un) threads=${THREADS} keep_work=${KEEP_WORK}"
  echo "mmseqs=${MMSEQS} version=${MMSEQS_VERSION} sha256=$(sha256_of "${MMSEQS}")"
  echo "python=${PY} $("${PY}" --version 2>&1)"
  echo "bash=${BASH_VERSION} kernel=$(uname -r)"
  echo "genome=${GENOME} sha256=${GENOME_SHA}"
  echo "target_db=${TDB} n=${N_TARGETS}"
  if git -C "${HERE}" rev-parse HEAD >/dev/null 2>&1; then
    echo "git_commit=$(git -C "${HERE}" rev-parse HEAD) dirty_files_in_03_search=$(git -C "${HERE}" status --porcelain -- . | wc -l)"
  fi
  echo "script_sha256=$(sha256_of "$0") tools_sha256=$(sha256_of "${TOOLS}")"
} >> "${OUT}/logs/versions.txt"
if [[ "${GPU}" == "1" ]]; then
  { echo "### $(ts)"; nvidia-smi 2>&1 || echo "nvidia-smi failed"; } >> "${OUT}/logs/nvidia-smi.txt"
fi

# ---- step machinery -------------------------------------------------------------------------------
STEP_T0=0
step_begin() { STEP_T0=$(date +%s); log "STEP $1 begin"; }
step_end() {
  local t1; t1=$(date +%s)
  printf '%s\t%s\t%s\t%s\n' "$1" "${STEP_T0}" "${t1}" "$((t1 - STEP_T0))" >> "${TIMING}"
  touch "${OUT}/steps/$1.ok"; log "STEP $1 done ($((t1 - STEP_T0)) s)"
}
done_step() { [[ -f "${OUT}/steps/$1.ok" ]]; }

GPU_ARGS=(--gpu "${GPU}")
set_search_args   # PREF_ARGS / ALN_ARGS from lib/common.sh (shared with bench/)

# ---- 1. query DB ----------------------------------------------------------------------------------
if ! done_step createdb; then
  step_begin createdb; rm_mmseqs_db "${OUT}/db/query"
  run "${MMSEQS}" createdb "${GENOME}" "${OUT}/db/query" --dbtype 2 --shuffle 0 --createdb-mode 0 --threads "${THREADS}" -v 3
  step_end createdb
fi
N_CONTIGS="$(db_entries "${OUT}/db/query")"
[[ "${N_CONTIGS}" -eq "$(count_fasta "${GENOME}")" ]] || die "contig count mismatch between FASTA and query DB"

# ---- 2. ORFs --------------------------------------------------------------------------------------
if ! done_step extractorfs; then
  step_begin extractorfs; rm_mmseqs_db "${OUT}/db/orfs"
  run "${MMSEQS}" extractorfs "${OUT}/db/query" "${OUT}/db/orfs" --min-length "${MIN_LENGTH}" --max-length 32734 \
      --max-gaps 2147483647 --contig-start-mode 2 --contig-end-mode 2 --orf-start-mode 1 --forward-frames 1,2,3 \
      --reverse-frames 1,2,3 --translation-table "${TRANSLATION_TABLE}" --translate 1 --use-all-table-starts 0 \
      --id-offset 0 --create-lookup 0 --threads "${THREADS}" -v 3
  step_end extractorfs
fi
N_ORFS="$(db_entries "${OUT}/db/orfs")"
log "contigs=${N_CONTIGS} ORFs=${N_ORFS} targets=${N_TARGETS}"
[[ "${N_ORFS}" -gt 0 ]] || die "no ORFs extracted"

# ---- chunked prefilter+align over a key list --------------------------------------------------------
# search_keys <pass_tag> <keys_file> <max_seqs>  -> ${OUT}/work/<tag>/chunk_*/aln + stats ; merged -> aln/<tag>_orf
search_keys() {
  local tag="$1" keys="$2" K="$3"
  local wd="${OUT}/work/${tag}" sd="${OUT}/aln/${tag}_stats" n per nchunks i cdir
  if done_step "${tag}_merge"; then
    log "${tag}: already merged into aln/${tag}_orf"; return 0
  fi
  n=$(wc -l < "${keys}" | tr -d ' ')
  per=$(( PREF_BUDGET / K )); (( per < 1 )) && per=1
  nchunks=$(( (n + per - 1) / per ))
  mkdir -p "${wd}" "${sd}"
  if ! done_step "${tag}_split"; then
    rm -f "${wd}"/chunk_*.keys
    split -d -a 4 -l "${per}" "${keys}" "${wd}/chunk_" --additional-suffix=.keys
    touch "${OUT}/steps/${tag}_split.ok"
  fi
  log "${tag}: ${n} ORFs, max-seqs ${K}, ${nchunks} chunk(s) of <= ${per} ORFs"
  for kf in "${wd}"/chunk_*.keys; do
    i="$(basename "${kf}" .keys)"; cdir="${wd}/${i}"
    if done_step "${tag}_${i}"; then continue; fi
    step_begin "${tag}_${i}"
    rm -rf "${cdir}"; mkdir -p "${cdir}"
    run "${MMSEQS}" createsubdb "${kf}" "${OUT}/db/orfs" "${cdir}/q" --subdb-mode 0 -v 3
    run "${MMSEQS}" ungappedprefilter "${cdir}/q" "${TDB}" "${cdir}/pref" --max-seqs "${K}" "${PREF_ARGS[@]}" "${GPU_ARGS[@]}"
    run "${MMSEQS}" align "${cdir}/q" "${TDB}" "${cdir}/pref" "${cdir}/aln" "${ALN_ARGS[@]}"
    run "${PY}" "${TOOLS}" chunk-stats --aln "${cdir}/aln" --pref "${cdir}/pref" --max-seqs "${K}" --out "${sd}/${i}.tsv"
    if [[ "${KEEP_WORK}" != "1" ]]; then rm_mmseqs_db "${cdir}/pref"; fi
    rm_mmseqs_db "${cdir}/q"
    step_end "${tag}_${i}"
  done
  if ! done_step "${tag}_merge"; then
    step_begin "${tag}_merge"; rm_mmseqs_db "${OUT}/aln/${tag}_orf"
    local inputs=()
    for kf in "${wd}"/chunk_*.keys; do inputs+=("${wd}/$(basename "${kf}" .keys)/aln"); done
    run "${MMSEQS}" mergedbs "${OUT}/db/orfs" "${OUT}/aln/${tag}_orf" "${inputs[@]}" -v 3
    step_end "${tag}_merge"
  fi
}

# ---- 3. pass 1 ------------------------------------------------------------------------------------
cut -f1 "${OUT}/db/orfs.index" > "${OUT}/work/all_orfs.keys"
search_keys pass1 "${OUT}/work/all_orfs.keys" "${MAX_SEQS}"
if [[ "${GPU}" == "1" ]]; then { echo "### $(ts) after pass 1"; nvidia-smi 2>&1 || true; } >> "${OUT}/logs/nvidia-smi.txt"; fi

# ---- 4. saturation ---------------------------------------------------------------------------------
SAT="${OUT}/aln/pass1_saturated.keys"
if ! done_step select; then
  step_begin select
  if [[ "${MAX_SEQS}" -ge "${N_TARGETS}" ]]; then
    : > "${SAT}.tmp"; mv -f "${SAT}.tmp" "${SAT}"    # pass 1 already uncapped
  else
    "${PY}" "${TOOLS}" select --stats-list <(ls "${OUT}"/aln/pass1_stats/chunk_*.tsv) --max-seqs "${MAX_SEQS}" \
        --acc-frac "${SAT_ACC_FRAC}" --rank-frac "${SAT_RANK_FRAC}" --out "${SAT}" >> "${LOG}"
  fi
  step_end select
fi
N_SAT="$(wc -l < "${SAT}" | tr -d ' ')"
log "pass 1: ${N_SAT} saturated ORFs"
if [[ "${N_SAT}" -gt 0 && "${PASS2}" != "1" ]]; then
  die "${N_SAT} ORFs saturated the pass-1 cap and PASS2=0; refusing to produce a truncated hit list"
fi

# ---- 5. pass 2 (uncapped re-search of saturated ORFs) + merge ---------------------------------------
PASS2_MAX="${N_TARGETS}"
if [[ "${N_SAT}" -gt 0 ]]; then
  search_keys pass2 "${SAT}" "${PASS2_MAX}"
fi
if ! done_step final_merge; then
  step_begin final_merge; rm_mmseqs_db "${OUT}/aln/final_orf"; rm_mmseqs_db "${OUT}/work/pass1_keep"
  if [[ "${N_SAT}" -gt 0 ]]; then
    awk 'NR==FNR{s[$1]=1; next} !($1 in s){print $1}' "${SAT}" "${OUT}/aln/pass1_orf.index" > "${OUT}/work/pass1_keep.keys"
    run "${MMSEQS}" createsubdb "${OUT}/work/pass1_keep.keys" "${OUT}/aln/pass1_orf" "${OUT}/work/pass1_keep" --subdb-mode 0 -v 3
    run "${MMSEQS}" mergedbs "${OUT}/db/orfs" "${OUT}/aln/final_orf" "${OUT}/work/pass1_keep" "${OUT}/aln/pass2_orf" -v 3
    rm_mmseqs_db "${OUT}/work/pass1_keep"
  else
    run "${MMSEQS}" mergedbs "${OUT}/db/orfs" "${OUT}/aln/final_orf" "${OUT}/aln/pass1_orf" -v 3
  fi
  step_end final_merge
fi

# ---- 6. contig coordinates -------------------------------------------------------------------------
if ! done_step offset; then
  step_begin offset; rm_mmseqs_db "${OUT}/result/aln"
  run "${MMSEQS}" offsetalignment "${OUT}/db/query" "${OUT}/db/orfs" "${TDB}" "${TDB}" "${OUT}/aln/final_orf" \
      "${OUT}/result/aln" --chain-alignments 0 --merge-query 1 --search-type 2 --threads "${THREADS}" -v 3
  step_end offset
fi

# ---- 7. TSV export (atomic) ------------------------------------------------------------------------
export_tsv() {  # export_tsv <step> <columns> <final.gz>
  local stepname="$1" cols="$2" final="$3" tmp="${OUT}/work/$(basename "$3" .gz)"
  if done_step "${stepname}"; then return 0; fi
  step_begin "${stepname}"; rm -f "${tmp}" "${tmp}.gz" "${final}" "${final}.sha256"
  run "${MMSEQS}" convertalis "${OUT}/db/query" "${TDB}" "${OUT}/result/aln" "${tmp}" --format-mode 4 \
      --format-output "${cols}" --search-type 2 --translation-table "${TRANSLATION_TABLE}" --threads "${THREADS}" -v 3
  gzip -n -6 "${tmp}"
  mv -f "${tmp}.gz" "${final}"
  (cd "$(dirname "${final}")" && sha256sum "$(basename "${final}")" > "$(basename "${final}").sha256.tmp" && \
     mv -f "$(basename "${final}").sha256.tmp" "$(basename "${final}").sha256")
  step_end "${stepname}"
}
HITS="${OUT}/${DATASET}.hits.tsv.gz"
export_tsv export_hits "${COLUMNS}" "${HITS}"
if [[ "${WRITE_ALNSEQ}" == "1" ]]; then export_tsv export_alnseq "${ALNSEQ_COLUMNS}" "${OUT}/${DATASET}.alnseq.tsv.gz"; fi

N_ROWS=$(( $(zcat "${HITS}" | wc -l) - 1 ))
N_RES_LINES="$(tr -cd '\n' < "${OUT}/result/aln" | wc -c | tr -d ' ')"
log "hits.tsv rows=${N_ROWS}; result/aln alignment records=${N_RES_LINES}"
[[ "${N_ROWS}" -eq "${N_RES_LINES}" ]] || die "row count mismatch between TSV (${N_ROWS}) and resultDB (${N_RES_LINES})"
if [[ "${N_ROWS}" -le 0 && "${ALLOW_EMPTY}" != "1" ]]; then die "EMPTY hit table for ${DATASET} (set ALLOW_EMPTY=1 if expected)"; fi
N_DUP="$(zcat "${HITS}" | tail -n +2 | cut -f1,2,12,13,18,19 | sort | uniq -d | wc -l | tr -d ' ')"
[[ "${N_DUP}" -eq 0 ]] || die "${N_DUP} duplicated (query,target,qstart,qend,tstart,tend) rows"

# ---- 8. saturation report --------------------------------------------------------------------------
if ! done_step report; then
  step_begin report
  "${PY}" "${TOOLS}" report --dataset "${DATASET}" --stats-list <(ls "${OUT}"/aln/pass1_stats/chunk_*.tsv) --saturated "${SAT}" \
      --final-aln "${OUT}/aln/final_orf" --pass2-aln "${OUT}/aln/pass2_orf" --max-seqs "${MAX_SEQS}" \
      --pass2-max-seqs "${PASS2_MAX}" --acc-frac "${SAT_ACC_FRAC}" --rank-frac "${SAT_RANK_FRAC}" \
      --n-targets "${N_TARGETS}" --out "${OUT}/${DATASET}.saturation.tsv" --orf-out "${OUT}/${DATASET}.orf_saturation.tsv.gz"
  step_end report
fi

# ---- 9. finish -------------------------------------------------------------------------------------
{
  printf 'file\tsha256\tbytes\n'
  for f in "${HITS}" "${OUT}/${DATASET}.alnseq.tsv.gz" "${OUT}/${DATASET}.saturation.tsv" "${OUT}/${DATASET}.orf_saturation.tsv.gz" \
           "${OUT}/result/aln" "${OUT}/result/aln.index" "${OUT}/aln/final_orf" "${OUT}/db/orfs" "${OUT}/db/query"; do
    [[ -f "$f" ]] && printf '%s\t%s\t%s\n' "${f#"${OUT}"/}" "$(sha256_of "$f")" "$(stat -c %s "$f")"
  done
} > "${OUT}/MANIFEST.tsv"
if [[ "${KEEP_WORK}" != "1" ]]; then rm -rf "${OUT}/work"; fi
du -sb "${OUT}" | awk '{print "disk_bytes_total\t"$1}' >> "${OUT}/logs/timing.tsv"
touch "${OUT}/.done"
log "DONE ${DATASET}: ${N_ROWS} alignments; saturation summary:"
cat "${OUT}/${DATASET}.saturation.tsv" | tee -a "${LOG}" >&2
}
main "$@"
