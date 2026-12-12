#!/usr/bin/env bash
# Build the MMseqs2 GPU target (protein library) database.
#
#   build_target_db.sh <library.fasta[.gz]> <out_prefix>
#
# - createdb (--dbtype 1) + makepaddedseqdb --mask 0 (NO low-complexity masking baked into
#   the GPU DB: nothing is hidden at search time; low complexity is flagged downstream in 04_loci).
# - Verifies the number of DB entries equals the number of FASTA records and that the
#   MMseqs identifiers (what `convertalis` reports as `target`) are unique.
# - Writes <out_prefix>.manifest.tsv (sha256 of inputs/outputs, counts, versions),
#   <out_prefix>.build.log (exact commands + full MMseqs output) and <out_prefix>.done.
# - Idempotent: if <out_prefix>.done exists and the FASTA sha256 matches, it exits 0.
#   If the FASTA changed it refuses (exit 3) unless FORCE=1.
#
# Environment: THREADS (default: all cores), MMSEQS_BIN, FORCE=1.
set -euo pipefail

# The whole script is one function so that bash parses it completely before running it
# (editing the file during a long run cannot corrupt the running process).
main() {
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
# shellcheck source=lib/common.sh
source "${HERE}/lib/common.sh"

if [[ $# -ne 2 || "$1" == "-h" || "$1" == "--help" ]]; then
  sed -n '2,17p' "$0" | sed 's/^# \{0,1\}//'; exit 2
fi
FASTA="$1"; PREFIX="$2"
THREADS="${THREADS:-$(nproc)}"
[[ -s "${FASTA}" ]] || { echo "ERROR: library FASTA not found/empty: ${FASTA}" >&2; exit 1; }
MMSEQS="$(resolve_mmseqs)"
OUTDIR="$(dirname "${PREFIX}")"; NAME="$(basename "${PREFIX}")"
mkdir -p "${OUTDIR}"
PREFIX="$(cd "${OUTDIR}" && pwd)/${NAME}"
LOG="${PREFIX}.build.log"
MANIFEST="${PREFIX}.manifest.tsv"

FASTA_SHA="$(sha256_of "${FASTA}")"
if [[ -f "${PREFIX}.done" ]]; then
  OLD_SHA="$(awk -F'\t' '$1=="fasta_sha256"{print $2}' "${MANIFEST}" 2>/dev/null || true)"
  if [[ "${OLD_SHA}" == "${FASTA_SHA}" ]]; then
    echo "[build_target_db] ${PREFIX} already built from this FASTA (sha256 ${FASTA_SHA}); nothing to do." >&2
    exit 0
  fi
  if [[ "${FORCE:-0}" != "1" ]]; then
    echo "ERROR: ${PREFIX} exists but was built from a different FASTA (${OLD_SHA} != ${FASTA_SHA}). Use a new prefix or FORCE=1." >&2
    exit 3
  fi
fi
rm -f "${PREFIX}.done"
: > "${LOG}"
log "build_target_db.sh start; host=$(hostname); mmseqs=${MMSEQS}; version=$("${MMSEQS}" version)"
log "input FASTA: ${FASTA} sha256=${FASTA_SHA}"

# Build in a private staging dir, then move into place (never leave a half-built DB at PREFIX).
STAGE="${PREFIX}.staging"
rm -rf "${STAGE}"; mkdir -p "${STAGE}"
run "${MMSEQS}" createdb "${FASTA}" "${STAGE}/raw" --dbtype 1 --shuffle 0 --createdb-mode 0 --threads "${THREADS}" -v 3
run "${MMSEQS}" makepaddedseqdb "${STAGE}/raw" "${STAGE}/${NAME}" --mask 0 --threads "${THREADS}" -v 3

N_FASTA="$(count_fasta "${FASTA}")"
N_DB="$(db_entries "${STAGE}/${NAME}")"
log "FASTA records=${N_FASTA}; padded DB entries=${N_DB}"
[[ "${N_FASTA}" -eq "${N_DB}" ]] || die "sequence count mismatch: FASTA ${N_FASTA} vs DB ${N_DB}"
[[ "${N_DB}" -gt 0 ]] || die "empty database"
N_DUP="$(cut -f2 "${STAGE}/${NAME}.lookup" | sort | uniq -d | wc -l | tr -d ' ')"
if [[ "${N_DUP}" -ne 0 ]]; then
  cut -f2 "${STAGE}/${NAME}.lookup" | sort | uniq -d | head -20 >> "${LOG}"
  die "${N_DUP} duplicated sequence identifiers in the library (first ones in ${LOG}); fix the FASTA"
fi
N_RES="$(awk '{s+=$3-2} END{printf "%d", s}' "${STAGE}/raw.index")"   # entry length minus '\n' and '\0'

rm_mmseqs_db "${PREFIX}"
for f in "${STAGE}/${NAME}"*; do mv -f "$f" "${OUTDIR}/"; done
rm -rf "${STAGE}"

{
  printf 'key\tvalue\n'
  printf 'fasta_path\t%s\n' "$(readlink -f "${FASTA}")"
  printf 'fasta_sha256\t%s\n' "${FASTA_SHA}"
  printf 'n_sequences\t%s\n' "${N_DB}"
  printf 'n_residues\t%s\n' "${N_RES}"
  printf 'db_prefix\t%s\n' "${PREFIX}"
  printf 'db_index_sha256\t%s\n' "$(sha256_of "${PREFIX}.index")"
  printf 'db_lookup_sha256\t%s\n' "$(sha256_of "${PREFIX}.lookup")"
  printf 'mmseqs_version\t%s\n' "$("${MMSEQS}" version)"
  printf 'mmseqs_path\t%s\n' "${MMSEQS}"
  printf 'mmseqs_sha256\t%s\n' "$(sha256_of "${MMSEQS}")"
  printf 'makepaddedseqdb_mask\t0\n'
  printf 'built_at\t%s\n' "$(ts)"
} > "${MANIFEST}.tmp"
mv -f "${MANIFEST}.tmp" "${MANIFEST}"
touch "${PREFIX}.done"
log "done: ${PREFIX} (${N_DB} sequences, ${N_RES} residues)"
}
main "$@"
