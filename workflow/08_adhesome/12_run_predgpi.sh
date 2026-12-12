#!/usr/bin/env bash
# PredGPI (Pierleoni et al. 2008; official GPL-3 source BolognaBiocomp/predgpi, commit pinned below)
# GPI-anchor (omega-site) prediction on every proteome. env: adhesome-deepsig (python 3.8 + numpy).
set -euo pipefail
R=$(cd "$(dirname "$0")/../.." && pwd)
COMMIT=35ac13788771aaf06b7174852476baea9321ae36
export PREDGPI_HOME=$R/data/topology/predgpi
[[ -d $PREDGPI_HOME ]] || git clone -q https://github.com/BolognaBiocomp/predgpi.git "$PREDGPI_HOME"
git -C "$PREDGPI_HOME" checkout -q $COMMIT
OUT=$R/data/topology/predgpi_out; mkdir -p "$OUT"
source "${ADHESOME_CONDA_BASE:-$(conda info --base)}"/etc/profile.d/conda.sh; conda activate adhesome-deepsig
cd "$OUT"
for tag in ${TAGS:-tsol_wbps tsol_gb tsag tasi tmul htae emul egra hmic mcor sman smed mlig hsap sscr}; do
  [[ -s $OUT/$tag.predgpi.gff3 ]] && continue
  nice -n 10 python "$PREDGPI_HOME/predgpi.py" -f "$R/data/proteomes/$tag.longest_isoform.faa" -o "$OUT/$tag.predgpi.gff3.part" -m gff3
  mv "$OUT/$tag.predgpi.gff3.part" "$OUT/$tag.predgpi.gff3"
done
