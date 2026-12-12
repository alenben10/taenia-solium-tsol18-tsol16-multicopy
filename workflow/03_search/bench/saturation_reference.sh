#!/usr/bin/env bash
# Uncapped reference search for a subset of ORFs of a finished dataset (validation of the
# pass-1 cap / saturation rule; not part of the production run).
#
#   bench/saturation_reference.sh <dataset_dir> <target_db_prefix> <orf_keys_file> <outdir>
#
# For every ORF in <orf_keys_file>: ungappedprefilter with --max-seqs = number of targets (uncapped)
# + align with the production parameters, then a rank table (prefilter rank of every accepted
# alignment). bench/simulate_caps.py then reproduces pass 1 at any cap K exactly (top-K of the
# ranked prefilter list) and measures which hits a cap would lose and whether the saturation rule
# catches every ORF that loses hits.
# Env: THREADS GPU EVALUE COMP_BIAS_CORR ALT_ALI PREF_BUDGET (defaults as production).
set -euo pipefail
main() {
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
source "${HERE}/lib/common.sh"
D="$(cd "$1" && pwd)"; TDB="$2"; KEYS="$3"; OUT="$4"
THREADS="${THREADS:-$(nproc)}"; GPU="${GPU:-1}"; EVALUE="${EVALUE:-1e-3}"; COMP_BIAS_CORR="${COMP_BIAS_CORR:-1}"
ALT_ALI="${ALT_ALI:-0}"; PREF_BUDGET="${PREF_BUDGET:-400000000}"
export MMSEQS_FORCE_MERGE=1
MMSEQS="$(resolve_mmseqs)"; PY="$(resolve_python)"
set_search_args
N="$(db_entries "${TDB}")"
mkdir -p "${OUT}"; LOG="${OUT}/reference.log"
per=$(( PREF_BUDGET / N )); (( per < 1 )) && per=1
split -d -a 4 -l "${per}" "${KEYS}" "${OUT}/chunk_" --additional-suffix=.keys
for kf in "${OUT}"/chunk_*.keys; do
  c="${kf%.keys}"
  [[ -f "${c}.ranks.tsv" ]] && continue
  t0=$(date +%s)
  rm_mmseqs_db "${c}.q"; rm_mmseqs_db "${c}.pref"; rm_mmseqs_db "${c}.aln"
  run "${MMSEQS}" createsubdb "${kf}" "${D}/db/orfs" "${c}.q" --subdb-mode 0 -v 3
  run "${MMSEQS}" ungappedprefilter "${c}.q" "${TDB}" "${c}.pref" --max-seqs "${N}" "${PREF_ARGS[@]}" --gpu "${GPU}"
  run "${MMSEQS}" align "${c}.q" "${TDB}" "${c}.pref" "${c}.aln" "${ALN_ARGS[@]}"
  "${PY}" "${HERE}/lib/search_tools.py" rank-table --aln "${c}.aln" --pref "${c}.pref" --out "${c}.ranks.tsv"
  rm_mmseqs_db "${c}.q"; rm_mmseqs_db "${c}.pref"; rm_mmseqs_db "${c}.aln"
  log "$(basename "${c}"): $(wc -l < "${kf}") ORFs in $(( $(date +%s) - t0 )) s"
done
{ head -1 "$(ls "${OUT}"/chunk_*.ranks.tsv | head -1)"; for f in "${OUT}"/chunk_*.ranks.tsv; do tail -n +2 "$f"; done; } | gzip -n > "${OUT}/ranks.tsv.gz"
log "done: $(zcat "${OUT}/ranks.tsv.gz" | wc -l) accepted alignments"
}
main "$@"
