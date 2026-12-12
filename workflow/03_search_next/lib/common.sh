# shellcheck shell=bash
# Shared helpers for workflow/03_search. Source, do not execute.

resolve_mmseqs() {
  if [[ -n "${MMSEQS_BIN:-}" ]]; then
    command -v "${MMSEQS_BIN}" >/dev/null 2>&1 || { echo "ERROR: MMSEQS_BIN='${MMSEQS_BIN}' not executable" >&2; return 1; }
    command -v "${MMSEQS_BIN}"; return 0
  fi
  if command -v mmseqs >/dev/null 2>&1; then command -v mmseqs; return 0; fi
  if [[ -n "${ADHESOME_TOOL_MMSEQS:-}" && -x "${ADHESOME_TOOL_MMSEQS}" ]]; then echo "${ADHESOME_TOOL_MMSEQS}"; return 0; fi
  echo "ERROR: mmseqs not found (set MMSEQS_BIN)" >&2; return 1
}

resolve_python() {
  if [[ -n "${PYTHON_BIN:-}" ]]; then echo "${PYTHON_BIN}"; return 0; fi
  command -v python3 || command -v python
}

ts() { date '+%Y-%m-%dT%H:%M:%S%z'; }

# log MSG... -> stderr + $LOG (if set)
log() {
  local msg="[$(ts)] $*"
  echo "${msg}" >&2
  if [[ -n "${LOG:-}" ]]; then echo "${msg}" >> "${LOG}"; fi
}

die() { log "ERROR: $*"; exit 1; }

# run CMD... : log the exact command line (shell-quoted), run it with stdout+stderr appended to $LOG.
run() {
  local q; printf -v q '%q ' "$@"
  log "RUN: ${q}"
  if [[ -n "${LOG:-}" ]]; then
    "$@" >> "${LOG}" 2>&1 || { local rc=$?; log "FAILED (exit ${rc}): ${q}"; return "${rc}"; }
  else
    "$@"
  fi
}

sha256_of() { sha256sum "$1" | awk '{print $1}'; }

# count FASTA records (plain or .gz)
count_fasta() {
  if [[ "$1" == *.gz ]]; then zcat -- "$1" | grep -c '^>' || true; else grep -c '^>' -- "$1" || true; fi
}

# Remove all files of an MMseqs DB (data, index, dbtype, splits, headers)
rm_mmseqs_db() {
  local p="$1"
  rm -f -- "${p}" "${p}".[0-9]* "${p}.index" "${p}.dbtype" "${p}.lookup" "${p}.source" \
           "${p}_h" "${p}_h".[0-9]* "${p}_h.index" "${p}_h.dbtype"
}

# Count entries of an MMseqs DB
db_entries() { wc -l < "$1.index" | tr -d ' '; }

# Prefilter + alignment arguments (identical to the GPU `mmseqs search --search-type 2` workflow of
# this MMseqs2 version, with E/comp-bias/alt-ali/threads parameterised). Sets arrays PREF_ARGS, ALN_ARGS.
# Uses EVALUE COMP_BIAS_CORR ALT_ALI THREADS.
set_search_args() {
  PREF_ARGS=(--sub-mat 'aa:blosum62.out,nucl:nucleotide.out' -c 0 -e "${EVALUE}" --cov-mode 0
             --comp-bias-corr "${COMP_BIAS_CORR}" --comp-bias-corr-scale 1 --min-ungapped-score 15
             --mask-n-repeat 0 --prefilter-mode 1 --threads "${THREADS}" -v 3)
  ALN_ARGS=(--sub-mat 'aa:blosum62.out,nucl:nucleotide.out' -a 1 --alignment-mode 2 --alignment-output-mode 0
            --wrapped-scoring 0 -e "${EVALUE}" --min-seq-id 0 --min-aln-len 0 --seq-id-mode 0 --alt-ali "${ALT_ALI}"
            -c 0 --cov-mode 0 --max-seq-len 65535 --comp-bias-corr "${COMP_BIAS_CORR}" --comp-bias-corr-scale 1
            --max-rejected 2147483647 --max-accept 2147483647 --add-self-matches 0 --score-bias 0 --realign 0
            --corr-score-weight 0 --gap-open aa:11,nucl:5 --gap-extend aa:1,nucl:2 --zdrop 40
            --threads "${THREADS}" -v 3)
}
