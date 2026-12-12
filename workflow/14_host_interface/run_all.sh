#!/usr/bin/env bash
# Host-interface comparator panel (agent A scripts 0*/1*/2*), end to end. 1 thread, nice 10.
#   bash workflow/14_host_interface/run_all.sh [--oaf-members F] [--onca-like F]
# Prerequisite: bash workflow/08_adhesome/outgroups/run_all.sh (outgroup proteomes + clan-subset Pfam tables).
set -euo pipefail
R=$(cd "$(dirname "$0")/../.." && pwd); cd "$R"
source "${ADHESOME_CONDA_BASE:-$(conda info --base)}"/etc/profile.d/conda.sh; conda activate adhesome
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
P="nice -n 10 python -I"
D=workflow/14_host_interface
$P $D/00_fetch_gp50_seeds.py
$P $D/01_verify_references.py || echo "WARNING: reference check reported a problem (see results/host_interface/reference_check.tsv)"
$P $D/20_panel_membership.py "$@"
$P $D/21_panel_tsol_genes.py "$@"
$P $D/22_panel_lineage_summary.py
$P $D/10_seeded_family_calibration.py
$P $D/23_write_summary.py
