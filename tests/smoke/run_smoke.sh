#!/usr/bin/env bash
# Smoke test of the integration (module 11) from the frozen input bundle (S3-26, reduced form) = `make smoke`.
# Needs env `adhesome` active (python, pandas, numpy, scipy, statsmodels); no minimap2, GPU or network; a few minutes.
# Options: --bundle PATH (or ADHESOME_SMOKE_BUNDLE), --keep (keep the temporary run root), --tmp DIR.
# Exit 0 PASS, 1 FAIL, 2 NOT RUN (bundle missing: instructions printed). Details: tests/smoke/smoke.py, docs/REPRODUCE.md.
set -euo pipefail
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
export CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1
exec nice -n 10 python -B "${HERE}/smoke.py" "$@"
