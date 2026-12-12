#!/usr/bin/env bash
# OrthoFinder 3.2 on the 14 one-protein-per-gene proteomes (task 1).
# MUST be run with the `adhesome` env ACTIVATED (OrthoFinder 3.2 resolves its helper
# binaries through PATH; calling it by absolute path fails).
#   source "$(conda info --base)/etc/profile.d/conda.sh" && conda activate adhesome
#   bash workflow/09_orthology/04_run_orthofinder.sh
# Search: DIAMOND --ultra-sensitive (-S diamond_ultra_sens). Gene trees: default MSA
# route (FAMSA + FastTree); species tree inferred by OrthoFinder from the concatenated
# single-copy-orthogroup alignment and rooted by STRIDE; checked against the accepted
# flatworm topology in 05_species_tree_check.py.
set -euo pipefail
OUT=data/orthology/orthofinder
mkdir -p "$OUT"
/usr/bin/time -v -o "$OUT/orthofinder.time" nice -n 10 \
  orthofinder -f data/orthology/of_input -S diamond_ultra_sens -M msa -t 7 -a 1 \
  -o "$OUT/run" -n ultrasens > "$OUT/orthofinder.log" 2>&1

# --- restart after an interrupted search phase (what was actually run, see README) ---
# bash workflow/09_orthology/04b_resume_searches.sh
# nice -n 10 orthofinder -b data/orthology/orthofinder/run/Results_ultrasens/WorkingDirectory \
#   -S diamond_ultra_sens -M msa -t 7 -a 1 -n ultrasens_b > data/orthology/orthofinder/orthofinder_b.log 2>&1
# --- re-rooting (what was actually run): STRIDE rooted the inferred species tree between
# (M. lignano + hosts) and (S. mediterranea + Neodermata) - long-branch attraction of the
# Macrostomum branch to the vertebrates. Gene-tree reconciliation, orthologs and HOGs were
# therefore recomputed from the gene trees with the SAME inferred topology rooted on the hosts
# (workflow/09_orthology/species_tree_user_rooted.nwk):
# nice -n 10 orthofinder -fgt data/orthology/orthofinder/run/Results_ultrasens \
#   -s workflow/09_orthology/species_tree_user_rooted.nwk -t 7 -a 1 -n hostroot \
#   > data/orthology/orthofinder/orthofinder_fgt.log 2>&1
