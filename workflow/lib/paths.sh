# workflow/lib/paths.sh — bash side of the path convention (config/paths.README.md; review point R3-02).
#
#   source "$(dirname "${BASH_SOURCE[0]}")/../lib/paths.sh"     # from a script in workflow/NN_x/
#   source workflow/lib/paths.sh                                 # from the repository root
#
# Sets REPO (from this file's location, not from the caller's cwd), exports every resolved key of
# config/paths.yml as ADHESOME_<KEY> (one call of workflow/lib/adhesome_paths.py; values already set in the
# environment win), and defines:
#   adhesome_activate <logical-env>   activate the conda env named in paths (env_<name>), using
#                                     ADHESOME_CONDA_BASE or `conda info --base`; no hard-coded prefix
#   adhesome_tool <name>              print the resolved executable of tool_<name> or fail naming the key
#   adhesome_require <key>...         fail (return 2) naming ADHESOME_<KEY> if a key is unset
# Sourcing this file never runs a pipeline step.

REPO="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
export REPO

_adhesome_py="${ADHESOME_PYTHON:-$(command -v python3 || command -v python)}"
if [[ -z "${_adhesome_py}" ]]; then
  echo "paths.sh: no python3 on PATH (needed to read config/paths.yml); set ADHESOME_PYTHON" >&2
  return 2 2>/dev/null || exit 2
fi
_adhesome_exports="$("${_adhesome_py}" -B "${REPO}/workflow/lib/adhesome_paths.py" --export-sh --root "${REPO}")" || {
  echo "paths.sh: workflow/lib/adhesome_paths.py --export-sh failed" >&2
  return 2 2>/dev/null || exit 2
}
eval "${_adhesome_exports}"
unset _adhesome_exports

_adhesome_key_var() { local k="${1//[^A-Za-z0-9]/_}"; echo "ADHESOME_${k^^}"; }

adhesome_require() {
  local k v rc=0
  for k in "$@"; do
    v="$(_adhesome_key_var "$k")"
    if [[ -z "${!v:-}" ]]; then
      echo "path key '$k' is not set: export $v=... or set '$k:' in config/paths.local.yml" >&2
      rc=2
    fi
  done
  return $rc
}

adhesome_tool() {
  local v; v="$(_adhesome_key_var "tool_$1")"
  if [[ -n "${!v:-}" ]]; then echo "${!v}"; return 0; fi
  if command -v "$1" >/dev/null 2>&1; then command -v "$1"; return 0; fi
  echo "tool '$1' not found: export $v=/path/to/$1, set 'tool_$1:' in config/paths.local.yml, or put it on PATH" >&2
  return 2
}

adhesome_activate() {
  local logical="${1:?usage: adhesome_activate <env>}" v name base
  v="$(_adhesome_key_var "env_${logical}")"
  name="${!v:-$logical}"
  base="${ADHESOME_CONDA_BASE:-}"
  if [[ -z "$base" ]]; then
    if command -v conda >/dev/null 2>&1; then
      base="$(conda info --base 2>/dev/null)"
    elif [[ -n "${CONDA_EXE:-}" ]]; then
      base="$(dirname "$(dirname "${CONDA_EXE}")")"
    fi
  fi
  if [[ -z "$base" || ! -f "$base/etc/profile.d/conda.sh" ]]; then
    echo "adhesome_activate: conda not found: export ADHESOME_CONDA_BASE=<conda prefix> or set conda_base: in config/paths.local.yml" >&2
    return 2
  fi
  # shellcheck disable=SC1091
  source "$base/etc/profile.d/conda.sh"
  conda activate "$name"
}
