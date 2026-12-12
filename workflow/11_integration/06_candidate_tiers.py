#!/usr/bin/env python
# WITHDRAWN IN ROUND 1; replaced by results/integrated/gene_models/family_member_table.tsv
#
# The transparent candidate tiers (criteria C1 strict, C2 predicted extracellular, C3 host similarity, C4 lineage,
# C5 stage) are withdrawn as a finding in revision round 1: C5 rested on the retired egg flag (TPM >= 1, not separable
# from the genomic-DNA background of the egg libraries) and on the retired 5-contrast activation rule, and the tiers are
# replaced by the gene-model agent's descriptive per-member table (WP-E). The step is no longer in run_all.sh and no
# step of this module reads candidate_tiers.tsv / candidate_tier_counts.tsv / candidate_tier_sensitivity.tsv any more
# (integration phase 2: those round-0 files were moved, unchanged, to results/integrated/superseded_round0/ with a README).
# Round-0 code, unchanged, for the record: reviews/round1/reviewer3/scratch/repo/workflow/11_integration/06_candidate_tiers.py
"""Withdrawn (see header). Running this script writes nothing."""
import sys

if __name__ == "__main__":
    print("06_candidate_tiers.py is withdrawn in round 1 (see header); nothing written", file=sys.stderr)
    sys.exit(0)
