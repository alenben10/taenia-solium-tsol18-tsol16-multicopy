# Superseded banners for module summaries and figures (R3-29): NOT APPLIED — fixed at the source instead (2026-12-12, round-1 integration, phase 3)

Decision (integration lead, phase 2): stale statements in module summaries are corrected at the source (re-rendered
from the module's tables where a summary step exists, otherwise corrected as text); no `SUPERSEDED-BANNER` block and no
`SUPERSEDED.md` is written anywhere. The banner tool `workflow/repo_tools/superseded_banner.py` is kept but has no
targets: `workflow/repo_tools/superseded_targets.tsv` now holds the header only, and
`python -B workflow/repo_tools/superseded_banner.py --check` exits 0 with nothing to report. No file in the repository
carries a banner block (`grep -r SUPERSEDED-BANNER results workflow` finds only the tool itself).

Every change is listed line by line in `manifests/integration_summary_fixes.tsv`; module results that are themselves
stale (tables, figure data) are listed in `manifests/integration_round2_observations.tsv`.

## What was done per former target

| former target | what was done | remaining (round 2) |
|---|---|---|
| `results/adhesome/SUMMARY.md` (hand-written) | text corrected from the canonical round-1 recount (`results/integrated/tsol_adhesome_master.tsv`, `key_numbers.tsv`): strict 167 -> **168** (160 -> **161** uniform topology), OAF architecture class 40 -> **42**, strict OAF primary family 40 -> 42, strict surface-class split, egg-detected 96 / 217 -> egg RNA evidence **13 / 217**, activation 29 -> **8 / 217**, positive-control egg column, Tso31/TSOL16 egg footnote, TSMEX_007196 fusion, absence wording; a source note in §1 states that module 08's own per-gene outputs still carry the round-0 OAF call | module-08 `tsol_adhesome_genes.tsv`, `tsol_class_counts.tsv`, `summary_numbers.json` (strict 167, OAF class 40) and `claims_check.tsv` to be regenerated with the r1 membership |
| `results/orthology/SUMMARY.md` (hand-written) | text corrected: interim 275-gene set -> canonical **356**-gene adhesome (phyletic / host classes recounted); "Tier 1, 43 genes" -> descriptive class 1 of **47** genes (`results/integrated/parasite_specific_adhesion_canonical.tsv`); "54 family members" -> **57** family genes (42 OAF + 18 oncA-like unit-bearing, 3 mixed counted once) in 12 root orthogroups; profile-search members table replaced by the r1 counts; enrichment p-values removed (OR 0.55, 95 % CI 0.07–2.06 kept, descriptive); wording rules | module-09 `adhesion_family_summary.tsv`, `candidates_*.tsv`, `antigen_search_species_counts.tsv` still on the interim / round-0 sets |
| `results/adhesome/figures/` | no `SUPERSEDED.md`; figures and their data files are not edited | `fig2_tsol_adhesome_composition.data.tsv` still gives strict 147 + 11 + 9 = 167 and OAF class 40 (round-0): regenerate `80_figures.py` from the canonical table |
| `results/orthology/figures/fig_adhesion_composition.*` | no `SUPERSEDED.md`; not edited | drawn from the interim module-09 tables; regenerate after the module-09 tables are rebuilt on the canonical adhesome |

The other module summaries were corrected the same way (expression, splice evidence, cross-species expression and
host interface by re-rendering, with the renderer or fragment corrected first; antigen family by text with its number
check extended); see `manifests/integration_summary_fixes.tsv`. Headline numbers of every summary are now registered
as claims in `workflow/11_integration/summary_number_claims.tsv`, so a later upstream change makes the stale summary
fail `workflow/11_integration/11_lint_summaries.py` instead of needing a banner.

History: the tool was written and tested on scratch copies on 2026-12-12 02:10 (staged, never applied in the
repository); scratch log `repoA/banner_test.log` in that session's scratchpad.
