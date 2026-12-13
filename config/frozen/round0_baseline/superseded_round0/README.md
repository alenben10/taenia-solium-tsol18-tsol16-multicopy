# Superseded round-0 outputs: candidate tiers (WITHDRAWN as a finding in revision round 1)

| file | what it was | md5 |
|---|---|---|
| `candidate_tiers.tsv` | round-0 per-gene candidate tiers (Tier 1-3) of the T. solium adhesome / antigen family | `9cee7c3724d64f2054e29ea772967330` |
| `candidate_tier_counts.tsv` | counts per tier | `3f31e74ca63f93df9a5bbfee62898839` |
| `candidate_tier_sensitivity.tsv` | tier membership under criterion variants | `024a9244c027b8fc3407b0bdf6786757` |

Withdrawn in round 1 on referee points **R1-33 / R2-25 / R3-16** (triage: `reviews/round1/triage/triage_final.tsv`,
work package WP-E). Why:

* the criteria selected the oncosphere-antigen family by construction (family membership, signal peptide and
  host-dissimilarity were both the definition of the family and tier criteria), so the tiers re-stated the family
  definition instead of ranking candidates;
* the stage criterion (egg / oncosphere expression) had no basis: it used the retired TPM >= 1 egg flag, which on
  intergenic placements fires at the genomic-DNA background of the two stool-derived egg libraries (team expression);
* several Tier-1 genes rested on gene models that RNA contradicts (e.g. curated models of L084 and L060).

Replaced by the descriptive per-member table **`results/integrated/gene_models/family_member_table.tsv`** (+ its data
dictionary; no tier, score or rank) and, for the fate of the 14 old Tier-1 genes, `gene_models/old_tier1_fate.tsv`.

Moved here (unchanged bytes) by the integration team, phase 2. No step, test, plan or manifest of
`workflow/11_integration` reads these files; `workflow/11_integration/06_candidate_tiers.py` is a withdrawn stub that is
not in `run_all.sh`. The two tier tables were also frozen by the gene-model sub-module in
`workflow/11_integration/gene_models/inputs_round0/` (identical md5), which `old_tier1_fate.tsv` reads.
Known reader outside module 11: `workflow/06_expression/17_egg_evidence_classes.py` reads `candidate_tiers.tsv` from
this directory (path fixed in phase 3; that script is not part of the module-11 run).

## Frozen round-0 master table (pre-revision family sets)

| file | what it is | md5 |
|---|---|---|
| `tsol_adhesome_master.round0.tsv` | the round-0 (pre-revision) per-gene master table, 392 rows x 196 columns; column `oaf_member` = the 34 pre-revision OAF members | `5ffce18e725c29bd0c9b94c4847350f5` |

Origin: byte copy (integration polish pass, phase 4, 2026-12-12) of the referee's snapshot
`reviews/round1/reviewer3/scratch/reported_integrated/tsol_adhesome_master.tsv`, which is byte-identical to
`reviews/round1/reviewer3/scratch/repo/results/integrated/tsol_adhesome_master.tsv`. Its md5 equals the source md5 of
`workflow/11_integration/gene_models/inputs_round0/MANIFEST.tsv` (row `master_round0_model_columns.tsv`), and its 23
model columns equal `master_round0_model_columns.tsv` cell by cell, except that empty cells of the master, and 13
`oaf_pseudogene_flag` cells that read `nan` in it, are written `NA` there. Why: the round-1 master (`results/integrated/tsol_adhesome_master.tsv`) has no
column `oaf_member`; `workflow/06_expression/17_egg_evidence_classes.py` reads every PRE-revision set from this frozen
file and every current set from the current master. Nothing in module 11 reads it.

