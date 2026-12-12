#!/usr/bin/env bash
# workflow/run_all.sh — single entry point of the v2 workflow (review point R3-02; workflow/README.md).
#
#   bash workflow/run_all.sh --list                     # stage table (workflow/stages.tsv)
#   bash workflow/run_all.sh [--dry-run] [--stage ID]   # DEFAULT: what would run, inputs present/missing,
#                                                       # outputs already present, tools resolved; runs nothing
#   bash workflow/run_all.sh --check-tools              # tools and conda envs as resolved by config/paths.yml
#   bash workflow/run_all.sh --execute --stage ID [--gpu]   # really run (in the stage's conda env)
#   options: --stage ID (repeatable) | --from ID --to ID ; --stages FILE (alternative table)
#
# --execute refuses: stages without a single command (status 'no single command'); GPU stages without --gpu;
# stages 03_*/07_* while the production driver lock (path key driver_lock = data/search/driver.lock) is held;
# stages whose required path keys are unset. Paths/tools: config/paths.yml (+ config/paths.local.yml, ADHESOME_*).
# Implementation: workflow/lib/run_stages.py (stdlib Python 3.8+; no conda env needed for --list/--dry-run).
set -euo pipefail
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
PY="${ADHESOME_PYTHON:-$(command -v python3 || command -v python)}"
exec "${PY}" -B "${HERE}/lib/run_stages.py" "$@"
