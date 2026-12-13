# Superseded round-0 scripts (module 10)

Moved here unchanged in revision round 1 (kept for the record; not part of the re-run). They are not runnable
from this directory (paths are resolved relative to the module directory) and they read round-0 columns that the
round-1 tables no longer have. Their round-0 outputs are in `data/antigen_family/round0_snapshot/`.

| script | what it did (round 0) | replaced by |
|---|---|---|
| `12_phylogeny.py` | FnIII-domain tree of the round-0 core members (MAFFT, trimAl, IQ-TREE); read `best_subfamily_hmm`, `confidence` of `proteome_family_members.tsv` | `40_phylogeny_r1.py` (de-replicated multi-aligner/trim pipeline; unit sets from `45_`/`47_`), see `docs/r1_synteny_phylogeny.md` |
| `fig_tree.py` | figure A + `tree_supported_clades.tsv`, copies of the round-0 tree/alignment | `fig_tree_r1.py` (`phylogeny_r1_tree_figure.*`) |
| `fig_specificity.py` | figure S (whole-protein core-vs-background scores; needed the round-0 `profile_specificity.tsv` schema) | `27_fig_unit_clustering.py` (figure E) + `unit_margin_distribution.tsv`, `membership_margin_sweep.tsv`, `membership_minscore_sweep.tsv` (written by 25_) |

Still read by round-1 scripts: the round-0 tree OUTPUTS (`data/antigen_family/phylogeny/fn3_units.faa`,
`results/antigen_family/oaf_fn3.treefile`, `tree_supported_clades.tsv`, `phylogeny_tip_duplicates.tsv`) are inputs
of `41_tip_loci.py` and `45_phylogeny_r1_units_current.py`; do not move or delete those files without updating 41/45.

Not moved, still in the chain: `04_search_proteomes.py` (its hmmsearch part builds `OAF_all.hmm` for 05/06; its
whole-protein RBH test feeds only `04b_`), `04b_family_members.py` (round-0 rule kept as candidate nomination ->
`family_queries.fa`; writes to `data/antigen_family/search/round0_rule/`), `15_compile_tables.py` (round-0 columns
of `family_loci.tsv`; `family_copy_number.tsv` now by `28_`), `fig_maps.py` (figure B now drawn from the final
classes).
