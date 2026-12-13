#!/usr/bin/env bash
# Rebuild every figure and table of the paper from the inputs registry with ONE command.
#   workflow/18_figures/build_all.sh [--draft] [--only Fig2,FigS5,Table1] [--no-validate] [--kind all|figures|tables]
# --draft        FIG_DRAFT=1: stale inputs load with a warning; such products go to figures/draft, tables/draft
# --only IDS     only these products (and the derived tables they use)
# --no-validate  skip python -m figstyle.validate
# Exit status 0 only if no product is ERROR and no FINAL product fails validation or the key-number check.
# PENDING (exit 3 of a script), STALE (exit 4) and DRAFT products are reported, not errors.
# Writes figures/BUILD_STATUS.tsv, figures/status/<id>.json, figures/logs/, figures/legends.md.
# The orchestration itself is build.py (one process per figure/table script). See README_build.md.
set -uo pipefail

HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"

if [[ "${CONDA_DEFAULT_ENV:-}" != "adhesome" ]]; then
    # conda prefix and env name through the shared resolver (config/paths.yml keys conda_base, env_adhesome;
    # ADHESOME_CONDA_BASE, else `conda info --base` of the conda on PATH, else $CONDA_EXE): no machine path here.
    # shellcheck disable=SC1091
    if source "$HERE/../lib/paths.sh" && adhesome_activate adhesome; then
        :
    else
        echo "build_all.sh: cannot activate conda env adhesome through workflow/lib/paths.sh (set" \
             "ADHESOME_CONDA_BASE or put conda on PATH); running with $(command -v python)" >&2
    fi
fi

export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
export PYTHONDONTWRITEBYTECODE=1 MPLBACKEND=Agg CUDA_VISIBLE_DEVICES=""
export FIG_BUILD_ID="${FIG_BUILD_ID:-$(date +%Y%m%dT%H%M%S)}"

nice -n 10 python -B "$HERE/build.py" "$@"
exit $?
