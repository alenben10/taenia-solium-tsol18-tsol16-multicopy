# _env.sh - sourced (not executed) by the shell scripts of workflow/12_reads:
#   . "$(dirname "${BASH_SOURCE[0]}")/_env.sh"
# Sets ENVBIN = bin directory of the conda env `adhesome-reads`, resolved in this order:
#   1. $ADHESOME_READS_BIN   explicit override, e.g. export ADHESOME_READS_BIN=/opt/conda/envs/adhesome-reads/bin
#   2. $READS_ENVBIN         older name of the override (19_depth_common.py before 2026-12-12)
#   3. "$(conda info --base)/envs/adhesome-reads/bin"   (conda on PATH, else $CONDA_EXE)
# and exports ADHESOME_READS_BIN=$ENVBIN so that Python scripts started from the shell scripts (_env.py) use the
# same directory without calling conda again. Stops the calling script if no samtools is found there.
# Python counterpart: _env.py.
if [ -n "${ADHESOME_READS_BIN:-}" ]; then
  ENVBIN="${ADHESOME_READS_BIN%/}"
elif [ -n "${READS_ENVBIN:-}" ]; then
  ENVBIN="${READS_ENVBIN%/}"
else
  _adh_conda="$(command -v conda 2>/dev/null || true)"
  [ -n "$_adh_conda" ] || _adh_conda="${CONDA_EXE:-}"
  if [ -z "$_adh_conda" ]; then
    echo "_env.sh: conda not found; set ADHESOME_READS_BIN to the bin directory of the adhesome-reads env" >&2
    exit 1
  fi
  ENVBIN="$("$_adh_conda" info --base)/envs/adhesome-reads/bin"
  unset _adh_conda
fi
if [ ! -x "$ENVBIN/samtools" ]; then
  echo "_env.sh: no samtools in $ENVBIN; set ADHESOME_READS_BIN to the bin directory of the adhesome-reads env" >&2
  exit 1
fi
export ADHESOME_READS_BIN="$ENVBIN"
