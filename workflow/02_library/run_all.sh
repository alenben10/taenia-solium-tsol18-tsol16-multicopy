#!/usr/bin/env bash
# Rebuild the adhesion protein reference library end to end (no manual steps).
# Usage: workflow/02_library/run_all.sh [--fresh]
#   --fresh  delete previous outputs (data/library, manifests/library_*) first.
#            Required if UniProt has published a new release since the last run
#            (the scripts abort if the release changes mid-build).
# Env: PYTHON (default python3), MMSEQS (default: mmseqs on PATH, else $ADHESOME_TOOL_MMSEQS),
#      THREADS (default 16), WORKERS (parallel downloads, default 4).
set -euo pipefail
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
REPO="$(cd "$HERE/../.." && pwd)"
PY="${PYTHON:-python3}"
THREADS="${THREADS:-16}"
WORKERS="${WORKERS:-4}"

if [[ "${1:-}" == "--fresh" ]]; then
  rm -rf "$REPO/data/library"
  rm -f "$REPO"/manifests/library_*
fi
mkdir -p "$REPO/data/library" "$REPO/manifests"

"$PY" -I "$HERE/01_check_signatures.py"
"$PY" -I "$HERE/02_count_queries.py"
"$PY" -I "$HERE/03_download.py" --workers "$WORKERS"
"$PY" -I "$HERE/04_assemble.py"
"$PY" -I "$HERE/05_cluster.py" --threads "$THREADS" ${MMSEQS:+--mmseqs "$MMSEQS"}
"$PY" -I "$HERE/06_summary.py"
"$PY" -I "$HERE/07_validate.py"
echo "library build complete: see manifests/library_summary.md"
