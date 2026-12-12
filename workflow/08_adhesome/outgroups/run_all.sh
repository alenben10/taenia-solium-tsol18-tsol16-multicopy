#!/usr/bin/env bash
# Outgroup layer, end to end (idempotent; every step skips finished work). 1 CPU thread, nice 10.
#   bash workflow/08_adhesome/outgroups/run_all.sh
# Steps that need the network: 00 (downloads). Heavy steps (1 thread each, run sequentially):
#   02 compleasm (6 gene sets), 11 clan-subset hmmsearch (8 gene sets).
set -euo pipefail
R=$(cd "$(dirname "$0")/../../.." && pwd); cd "$R"
source "${ADHESOME_CONDA_BASE:-$(conda info --base)}"/etc/profile.d/conda.sh; conda activate adhesome
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
P="nice -n 10 python -I"
D=workflow/08_adhesome/outgroups
$P $D/00_fetch_outgroups.py                       # downloads + checksum verification -> manifests/outgroup_fetch_log.tsv
$P $D/01_build_proteomes.py                       # one protein per gene (workflow/01_data/build_proteomes.py by import)
bash $D/02_run_compleasm.sh                       # compleasm: gsal, both F. hepatica candidates, lgig, ctel, mgig
$P $D/03_finalize.py                              # choose F. hepatica BioProject, manifests, completeness table
$P $D/10_clansubset_families.py                   # clan- and nesting-closed Pfam subset T
$P $D/11_clansubset_scan.py --cpus 1              # 5 outgroups + 3 calibration sets
$P $D/12_clansubset_check.py                      # subset == full scan proof
$P $D/20_pfam_only_counts.py                      # counts, calibration vs pipeline, trees
