# Superseded round-0 result files (module 10)

Moved here unchanged in revision round 1 (not deleted). Pristine copies of all round-0 results are also in
`data/antigen_family/round0_snapshot/results_antigen_family/`. Their producing scripts are in
`workflow/10_antigen_family/superseded_round0/`.

| file(s) | what it was (round 0) | replaced by |
|---|---|---|
| `oaf_fn3.treefile`, `oaf_fn3_tree.iqtree` | single IQ-TREE run (JTT+R5) on the round-0 FnIII units, 348 tips | `phylogeny_r1_*.treefile` / `.contree` (7-run matrix) and `phylogeny_r1_clade_stability.tsv` |
| `oaf_fn3_alignment.mafft.fasta`, `oaf_fn3_alignment.trim.fasta` | MAFFT L-INS-i alignment and its trimAl -gappyout version | `phylogeny_r1_{mafft,muscle,famsa}_{gappyout,gt50}.afa` |
| `phylogeny_tip_metadata.tsv`, `phylogeny_alignment_stats.tsv` | tip metadata and alignment size of the round-0 tree | `phylogeny_r1_tips.tsv`, `phylogeny_r1_runs.tsv` |
| `figA_fn3_tree.{pdf,png}`, `figA_tree_tips_data.tsv` | figure A (round-0 tree) | `phylogeny_r1_tree_figure.{pdf,png}` + `phylogeny_r1_tree_figure_data.tsv` |
| `figS_family_specificity.{pdf,png}`, `fig_specificity_data.tsv` | figure S (whole-protein core-vs-background scores, jackhmmer drift) | figure E (`figE_fn3_unit_clustering.*`), `unit_margin_distribution.tsv`, `membership_margin_sweep.tsv`, `membership_minscore_sweep.tsv` |

Not moved, although round-0 tree outputs: `tree_supported_clades.tsv` and `phylogeny_tip_duplicates.tsv` stay in
`results/antigen_family/` because `41_tip_loci.py` (both) and `45_phylogeny_r1_units_current.py`
(`phylogeny_tip_duplicates.tsv`) read them there; they are inputs, not results to be quoted.
