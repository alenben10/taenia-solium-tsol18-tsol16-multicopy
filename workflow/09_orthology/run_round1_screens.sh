#!/usr/bin/env bash
# Round-1 screens (agent C): C1 annotation table, C2 large-family share, C3 family-agnostic screen, figures,
# egg table (workflow/14_host_interface/30-31), characterisation of restricted secretory families, and the
# round-0 membership sensitivity (compact tables with suffix .membership_round0).
# Usage: bash workflow/09_orthology/run_round1_screens.sh [--rebuild-links] [--force-bam]
# 1 thread, nice 10; ~6 min in total (BAM pass ~2 min only when its outputs are missing or --force-bam).
set -euo pipefail
cd "$(dirname "$0")/../.."
source "${ADHESOME_CONDA_BASE:-$(conda info --base)}"/etc/profile.d/conda.sh
conda activate adhesome
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
LINKS=""; BAM=""
for x in "$@"; do
  case "$x" in --rebuild-links) LINKS="--rebuild-links";; --force-bam) BAM="--force";; esac
done
P="nice -n 10 python"
$P workflow/09_orthology/20_gene_annotation_table.py
$P workflow/09_orthology/21_large_family_share.py
$P workflow/09_orthology/25_r2_large_family_share_statement.py   # S1-15 (round 2): OAF / oncA-like table per reference
$P workflow/09_orthology/22_family_agnostic_screen.py $LINKS
$P workflow/09_orthology/23_figures_round1_screens.py
$P workflow/14_host_interface/31_egg_bam_evidence.py $BAM
$P workflow/14_host_interface/30_egg_specific_table.py --interim-rule   # WITHDRAWN interim TPM rule (unsuffixed files; record only)
# calibrated egg-evidence scale (expression team; read-only input, may still change): freeze a copy once, then
# run the egg table on the calibrated scale (DEFAULT of 30_egg_specific_table.py since S3-04: *.calibrated.* files;
# $CAL repeats the default paths explicitly; interim files untouched)
EXT=data/orthology/egg_evidence/external
mkdir -p $EXT
for f in egg_evidence_genes.tsv egg_evidence_class_definitions.tsv; do
  [ -f $EXT/$f ] || cp -p results/expression/$f $EXT/$f
done
( cd $EXT && md5sum egg_evidence_genes.tsv egg_evidence_class_definitions.tsv > MD5SUMS )
CAL="--egg-evidence $EXT/egg_evidence_genes.tsv --egg-evidence-definitions $EXT/egg_evidence_class_definitions.tsv \
     --egg-evidence-source results/expression/egg_evidence_genes.tsv --out-suffix .calibrated"
$P workflow/14_host_interface/30_egg_specific_table.py $CAL
$P workflow/09_orthology/24_restricted_secretory_families.py
# round-0 membership sensitivity (named baseline of the frozen-membership loader): focal tables only
$P workflow/09_orthology/21_large_family_share.py --membership round0 --focal-only-suffix .membership_round0
$P workflow/09_orthology/22_family_agnostic_screen.py --membership round0 --focal-only-suffix .membership_round0
$P workflow/14_host_interface/30_egg_specific_table.py --membership round0 --focal-only-suffix .membership_round0 --interim-rule
$P workflow/14_host_interface/30_egg_specific_table.py --membership round0 --focal-only-suffix .membership_round0 $CAL
python -m pytest -q -p no:cacheprovider workflow/09_orthology/tests/test_20_screen_rules.py \
   workflow/14_host_interface/tests/test_30_egg_tiers.py workflow/14_host_interface/tests/test_31_egg_bam_evidence.py \
   workflow/14_host_interface/tests/test_30_egg_calibrated.py
