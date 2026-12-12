#!/usr/bin/env bash
# Re-extract ANY alignment column set from a finished run_translated_search.sh dataset directory,
# without searching again (the contig-level alignment resultDB result/aln, the query DB db/query and
# the target DB are kept permanently).
#
#   reextract.sh <dataset_dir> <comma-separated convertalis columns> <out.tsv.gz> [target_db_prefix]
#
# Examples
#   reextract.sh data/search/mexico query,target,qstart,qend,qaln,taln mexico.aln.tsv.gz
#   reextract.sh data/search/mexico query,target,evalue,ppos,qset,tseq extra.tsv.gz
#   # proof of reproducibility: re-extracting the run's own columns reproduces hits.tsv.gz exactly
#   reextract.sh data/search/mexico "$(sed -n 's/^columns=//p' data/search/mexico/run.params)" x.tsv.gz
#   zcmp x.tsv.gz data/search/mexico/mexico.hits.tsv.gz && echo identical
#
# The target DB is taken from <dataset_dir>/run.paths unless given; its checksum is verified
# against run.params so a different library cannot be used by mistake.
set -euo pipefail
# The whole script is one function so that bash parses it completely before running it
# (editing the file during a long run cannot corrupt the running process).
main() {
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
# shellcheck source=lib/common.sh
source "${HERE}/lib/common.sh"
if [[ $# -lt 3 || $# -gt 4 ]]; then sed -n '2,17p' "$0" | sed 's/^# \{0,1\}//'; exit 2; fi
D="$(cd "$1" && pwd)"; COLS="$2"; OUTF="$3"
[[ -f "${D}/.done" ]] || { echo "ERROR: ${D} is not a finished search (.done missing)" >&2; exit 1; }
TDB="${4:-$(sed -n "s/^target_db_prefix=//p" "${D}/run.paths" 2>/dev/null || true)}"
[[ -n "${TDB}" ]] || { echo "ERROR: no run.paths; pass target_db_prefix as 4th argument" >&2; exit 2; }
TT="$(sed -n "s/^translation_table=//p" "${D}/run.params")"
MMSEQS="$(resolve_mmseqs)"; PY="$(resolve_python)"
WANT="$(sed -n 's/^target_db_index_sha256=//p' "${D}/run.params")"
HAVE="$("${PY}" "${HERE}/lib/search_tools.py" hash "${TDB}.index" "${TDB}.dbtype" "${TDB}.lookup" 2>/dev/null \
        || "${PY}" "${HERE}/lib/search_tools.py" hash "${TDB}.index" "${TDB}.dbtype")"
[[ "${WANT}" == "${HAVE}" ]] || { echo "ERROR: target DB ${TDB} does not match the one used for this run" >&2; exit 3; }
TMP="$(mktemp -d "${TMPDIR:-/tmp}/reextract.XXXXXX")"; trap 'rm -rf "${TMP}"' EXIT
MMSEQS_FORCE_MERGE=1 "${MMSEQS}" convertalis "${D}/db/query" "${TDB}" "${D}/result/aln" "${TMP}/out.tsv" \
  --format-mode 4 --format-output "${COLS}" --search-type 2 --translation-table "${TT}" -v 1
gzip -n -6 "${TMP}/out.tsv"
mv -f "${TMP}/out.tsv.gz" "${OUTF}"
echo "[reextract] wrote ${OUTF} ($(( $(zcat "${OUTF}" | wc -l) - 1 )) rows)" >&2
}
main "$@"
