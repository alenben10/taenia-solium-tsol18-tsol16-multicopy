#!/usr/bin/env bash
# Record versions of every tool in the `adhesome` env and write lock files.
# Usage: bash workflow/00_env/record_versions.sh   (from repo root)
set -euo pipefail
CONDA=${CONDA:-${ADHESOME_CONDA_BASE:+$ADHESOME_CONDA_BASE/bin/}conda}
ENV=${ENV_NAME:-adhesome}
HERE=$(cd "$(dirname "$0")" && pwd)
PREFIX=$("$CONDA" env list | awk -v e="$ENV" '$1==e{print $NF}')
[ -n "$PREFIX" ] || { echo "env $ENV not found" >&2; exit 1; }
export PATH="$PREFIX/bin:$PATH"   # emulate activation (orthofinder uses /usr/bin/env python3)
cd /tmp
out="$HERE/VERSIONS.txt.tmp"
{
  echo "# Tool versions in conda env '$ENV' ($PREFIX)"
  echo "# Recorded: $(date -u +%Y-%m-%dT%H:%M:%SZ) on $(uname -srm)"
  echo "# Each line: tool<TAB>reported version (first non-empty line of --version / equivalent)"
  v() { local name=$1; shift; local r; r=$("$@" 2>&1 | grep -vE '^\s*$' | head -1 || true); printf '%s\t%s\n' "$name" "${r:-FAILED}"; }
  v python python --version
  v hmmer bash -c "hmmsearch -h | sed -n 2p"
  v seqkit seqkit version
  v bedtools bedtools --version
  v gffread gffread --version
  v miniprot miniprot --version
  v diamond diamond version
  v mafft mafft --version
  v trimal trimal --version
  v iqtree bash -c "iqtree --version | grep -m1 version"
  v orthofinder bash -c "conda_pkg=\$(ls $PREFIX/conda-meta | grep -m1 '^orthofinder-'); orthofinder -h >/dev/null 2>&1 && echo \"OrthoFinder \${conda_pkg%.json} (orthofinder -h OK)\""
  v compleasm compleasm --version
  v ncbi-datasets datasets --version
  v pytest pytest --version
  v curl curl --version
  v pigz pigz --version
  python - <<'PY'
import importlib
for m in ["pandas","numpy","scipy","statsmodels","matplotlib","seaborn","Bio","pyhmmer"]:
    mod = importlib.import_module(m)
    print(f"py:{'biopython' if m=='Bio' else m}\t{mod.__version__}")
PY
} > "$out"
mv "$out" "$HERE/VERSIONS.txt"
# Builds-pinned export as the main lock, explicit URL list as the bit-exact lock
"$CONDA" env export -n "$ENV" | grep -v "^prefix:" | sed "s/^  - defaults$/  - nodefaults/" > "$HERE/environment.lock.yml.tmp"
mv "$HERE/environment.lock.yml.tmp" "$HERE/environment.lock.yml"
"$CONDA" list -n "$ENV" --explicit --md5 > "$HERE/environment.explicit.txt.tmp"
mv "$HERE/environment.explicit.txt.tmp" "$HERE/environment.explicit.txt"
if grep -q FAILED "$HERE/VERSIONS.txt"; then echo "Some tools FAILED:" >&2; grep FAILED "$HERE/VERSIONS.txt" >&2; exit 1; fi
cat "$HERE/VERSIONS.txt"
