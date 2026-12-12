#!/usr/bin/env bash
# Re-run the complete input-data layer. Idempotent: every existing file is re-verified
# against the publisher's md5 (never skipped just because it exists); derived files are
# rebuilt. Usage (from anywhere):  bash workflow/01_data/run_all.sh
set -euo pipefail
REPO=$(cd "$(dirname "$0")/../.." && pwd)
cd "$REPO"
CONDA=${CONDA:-${ADHESOME_CONDA_BASE:+$ADHESOME_CONDA_BASE/bin/}conda}
PREFIX=${ADHESOME_PREFIX:-$("$CONDA" env list | awk '$1=="adhesome"{print $NF}')}
export PATH="$PREFIX/bin:$PATH"
PY="python -I -u"          # isolated mode: downloaded files are untrusted data
D=workflow/01_data

echo "== 1. candidate WBPS annotations (for BioProject choice)"
$PY $D/fetch.py $D/sources.tsv --only wbps_candidate
$PY $D/choose_bioprojects.py
echo "== 2. all downloads (NCBI, WBPS, UniProt, Pfam)"
$PY $D/fetch.py $D/sources.tsv
echo "== 3. FCS-GX contamination filtering of the NCBI genomes"
$PY $D/fcs_clean.py
echo "== 4. one-protein-per-gene proteomes"
$PY $D/build_proteomes.py $D/proteomes.tsv
$PY $D/crosswalk_tsol.py
echo "== 5. manifest"
$PY $D/make_manifest.py
echo "done: see manifests/data_manifest.tsv"
