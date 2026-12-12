#!/usr/bin/env bash
# Orthology & host-similarity layer (workflow/09_orthology). Run from the repository root.
# OrthoFinder 3.2 only works with the env ACTIVATED (not by absolute path).
set -euo pipefail
source "${ADHESOME_CONDA_BASE:-$(conda info --base)}"/etc/profile.d/conda.sh
conda activate adhesome
W=workflow/09_orthology
python -I $W/01_prepare_inputs.py                     # 14 proteomes -> data/orthology/of_input
bash  $W/02_host_diamond.sh 8                          # T. solium <-> human / pig, DIAMOND --ultra-sensitive
OMP_NUM_THREADS=1 nice -n 10 python -I $W/03_host_kmers.py            # shared-peptide heuristic
OMP_NUM_THREADS=1 nice -n 10 python -I $W/03_host_kmers.py --shuffle  # its shuffled null
python -I $W/05_host_besthits.py
bash  $W/04_run_orthofinder.sh                         # full OrthoFinder run (see README for the restart path)
# re-root on the hosts (STRIDE root was wrong; see README)
mkdir -p data/orthology/orthofinder/stride_rooted_first_pass
cp -r data/orthology/orthofinder/run/Results_ultrasens/Species_Tree data/orthology/orthofinder/stride_rooted_first_pass/
nice -n 10 orthofinder -fgt data/orthology/orthofinder/run/Results_ultrasens \
  -s $W/species_tree_user_rooted.nwk -t 7 -a 1 -n hostroot > data/orthology/orthofinder/orthofinder_fgt.log 2>&1
bash  $W/06_antigen_profile_search.sh 8                # phmmer / jackhmmer / family HMM
python -I $W/07_orthogroup_tables.py                   # QC, species-tree check, HOG table, phyletic classes
python -I $W/07b_blast_presence.py                     # orthogroup-independent presence
python -I $W/08_host_similarity.py                     # host-similarity classes
nice -n 10 python -I $W/09_expansions_and_gene_table.py   # CAFE5 (env adhesome-ortho) + per-gene table
python -I $W/10_family_and_antigen.py                  # add --adhesome once results/adhesome/tsol_adhesome_genes.tsv exists
R1=data/orthology/membership_inputs/r1_20261212T0026   # PRIMARY membership: frozen round-1 antigen-family tables
R0=data/antigen_family/round0_snapshot/results_antigen_family   # baseline: the canonical per-gene table was built from it
OMP_NUM_THREADS=1 nice -n 10 python -I $W/13_enrichment_prespecified.py --oaf-members $R1/proteome_family_members.tsv \
    --onca-like $R1/proteome_oncA_like.tsv            # the one pre-specified enrichment comparison (R3-15)
OMP_NUM_THREADS=1 nice -n 10 python -I $W/13_enrichment_prespecified.py --oaf-members $R0/proteome_family_members.tsv \
    --onca-like $R0/proteome_oncA_like.tsv --out-tag .membership_round0   # baseline
python -I $W/11_figures.py
python -I $W/12_manifest.py
