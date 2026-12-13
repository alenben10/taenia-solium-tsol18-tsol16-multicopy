# Report B - patches for modules 10/14/17 and gene models, membership change requests, FREEZE 2

Agent B, final integration, 2026-12-13 (05:20-06:05). No git write command; production search untouched (no edits in
`data/search`, `data/loci`, `workflow/03_search`, `04_loci`, `07_run`; no GPU); all compute `nice -n 10`, 1 thread,
`python -B`, `-p no:cacheprovider`. No agent spawned. Scratch: `/tmp/claude-1000/.../scratchpad/` (backups of every
table I edited are there: `before/*.tgz`).

## 0. Numbers first

| item | result |
|---|---|
| freeze 2 | cut 2026-12-13T05:44:03-05:00, `--require-same-sets` passed; `--check`: **OK freeze2**; `--reproduce` byte-identical (5/5 files) |
| sets | `sets_sha256` 1f540b8f... = freeze 1; per-tag gene AND locus counts identical (VERSION compared programmatically) |
| tsol_wbps | 42 OAF / 18 oncA-like / 3 mixed / 57 union / 3 noFnIII (freeze 1: same); tsol_gb 38/17/3/52; tsag 59/70/6/123; tasi 71/47/6/112; tmul 86/89/5/170; htae 36/19/0/55; emul 16/2/1/17; egra 23/13/0/36; mcor 0/5/0/5 |
| sha256 freeze 2 | `family_membership.tsv` 7bdc63ca0a3bf54218b236080d302829cc849079221e7380b14929e89d61e549; `family_loci_membership.tsv` 5f08f99c53dcda915843e1b7765e18736769f14d5907db6e301abe46f04bf99c |
| sha256 freeze 1 (archived `config/frozen/history/freeze1/`, byte-identical to the old files) | 7319e6208445821a6b005ddc254200d4ecfbe6f072c9388859b5b3905d7bcb62; 59bfabf3146fd3370e6a7c05634b9e91bd2e21522e7a9be10adcdb652b5fe692 |
| what changed in the frozen tables | 16 gene annotation columns + 4 locus annotation columns appended; every old cell identical except `freeze_id` (checked cell by cell); module-10 source that changed: `family_loci.tsv` (2 relabelled cells, column not frozen) |
| fragment flags, 42 OAF models | proven_by_transcript 4, probable 1, possible_contig_edge_only 2, none 35 (= lead's check) |
| fragment flags, 60 family genes | proven 5, probable 2, possible 4, none 49 |
| fragment flags, 95 units | 6 / 10 / 12 / 67; 16 units in class fragment_of_gene_split_across_contigs (= lead's check) |
| 32 change requests | 18 applied_as_annotation (12 fragment flags + 6 unit/architecture fields), 14 applied (10 module 14 in code; 4 integrated tables via the plug-in at the next module-11 run), 0 not_applied |
| canonical small antigens (tsol_wbps OAF) | 33 by annotated architecture; **29** after removing proven / probable fragments |
| gene models | one consistent set: plug-in tables = member table for all 95 units; 7 units carry the round-2 model; two in-place runs byte-identical (81 files) |
| TSO45-4B | 22 label cells in 10 module-10 files relabelled (scripted, logged, idempotent); 13 known-stale rows of mine removed |
| tests | full default suite 948 passed / 12 failed / 15 skipped (baseline 953/7/14; see section 10) |

## 1. Task 1 - patches

Applied after `patch --dry-run -p1` (all clean, no fuzz): `module10_tso45_labels.patch`, `s323_abs_paths_module10_docs.patch`,
`s323_abs_paths_module17.patch`, `s323_module09_env_names.patch`, `s323_module10_env_names.patch` (after the TSO45
patch; both touch `fig_maps.py`), `s328_08_adhesome_unscripted_statements.patch`,
`s323_abs_paths_results_loci_validation_doc.patch` (header rewritten `results/loci/loci_validation/` ->
`results/loci_validation/`, then applied; content unchanged). `gene_models_membership_loader.patch`: already applied
(reverse dry-run clean) - not re-applied.
Defect found in `s323_abs_paths_module17.patch`: it removed `_base` but `run.json` still uses it ->
`NameError` at the end of `17/10_dcaninum_contamination.py` (after it had rewritten `r2_key_numbers.tsv`). Fixed by one
line (`_base = _ap.conda_base(required=False) or "$CONDA_BASE"`); outputs then byte-identical to round 2 except
`run.json` total_s. Syntax / unbound-name scan (ast) of all patched scripts: clean.

## 2. Task 2 - membership-loader call sites

`test_no_direct_membership_readers` found 3 readers: `gene_models/e13_r2_grade.py`, `17_conservation/20_`, `21_`.
* e13: reads `FM.oaf_members_frame("tsol_wbps")` / `FM.load("tsol_wbps")`. Its request rows still NAME the module-10
  tables as change targets: those 4 source lines carry `# label-only:`; the test (my file) now skips a string constant
  only on such a line and only if the line has no read call (new test `test_label_only_pragma_does_not_hide_reads`).
* 17/21: `FM.oaf_members_frame(dtype=str, keep_default_na=False, na_values=[])` (same verbatim strings, same rows); 17/20:
  rule text b2 names the frozen membership.
* `ALLOW` emptied for all my modules; it now holds ONLY the three module-12 entries (agent C), with a comment.
* Re-runs from caches (md5): gene-model chain - baseline scratch run of the old code = production except the cache path
  and the nomenclature scan (module-10 patches); new code: only intended files differ (section 3). Module 17 (10 -> 20 ->
  21, ~20 s): every data table byte-identical; changed only `conservation_definitions.tsv` (rule text),
  `SUMMARY.md` (member-table md5), `run.json` (input md5s / times). ORDER MATTERS: 10 before 21 (each appends its key
  rows); I ran 21 before 10 once - restored by re-running in order (final bytes = round 2).

## 3. Task 3 - one consistent gene-model table set

State found: `model_selection.tsv` / `model_integrity.tsv` (e03/e05) held the round-1 selection, the member table (e08)
the round-2 model for 7 units (TsM_000085200, TsM_000120000, TsM_000501100, TsM_000819700, TsM_001033600,
TsM_001089500, L119) -> `intlib.load_model_overrides` "disagree" error.
Done (all in `workflow/11_integration/gene_models/`):
* NEW `e17_r2_plugin_tables.py`, last step of `run_all.sh`: keeps byte copies of the round-1 tables
  (`intermediate/round1__*`), rewrites `model_selection.tsv`, `model_integrity.tsv` (7 rows take the member-table values)
  and appends the 10 round-2 models to `model_features_all.tsv` and `intermediate/models_all.tsv` (fragments /
  unresolved: `not_called_fragment` / `not_presented_unresolved` in every SP / TM / GPI / topology cell; raw tool output
  stays in `r2_changed_model_features.tsv`); new column `plugin_round`. Built-in checks: same selected model in the 4
  tables, the member table and `r2_model_evidence_classes.tsv`; no `r2_withdrawn_models.tsv` model selected; joined
  model units in one `r2_gene_groups.tsv` group; TsM_000120000 without SP / GPI / topology call; no "restored".
* `gmlib.read_round1()`; e03/e04/e05/e07/e08/e09/e10/e11/e13, r2a_02/r2a_05 and the round-1 tests read the round-1
  versions through it (single-script re-runs stay correct).
* e08: for the 7 changed units the model-describing member-table columns now describe the ROUND-2 model (they carried
  the withdrawn hybrid's values, e.g. "automatic_model(hybrid_automatic)" and integrity True for the 3' fragment of
  TsM_000120000): `model_evidence_class = round2:<six-class>`, support `round2_unit_grade`, sources `round2_evidence:<ids>`,
  review yes, intron counts NA, integrity = e05 criterion re-applied to the round-2 model (module-10 LOCUS flags kept).
  Rule: `r2_definitions.tsv` E5_round2_model_columns; dictionary updated. Effect: OAF genes passing integrity 31 -> 30
  (TsM_000085200 and TsM_000120000 -> fail; TsM_001089500 completed protein -> pass).
* Checks: L084 hybrid and read-corrected TsM_000501100 selected nowhere; TsM_000120000 = `r2:...3prime_fragment_FnIII_tail`,
  135 aa, no SP / GPI / topology call; TsM_000334200 kept (hybrid L060 model, complete protein), never "restored"
  ("restored" only in `nomenclature_wording_rules.tsv` W15, which forbids it, and in the frozen-bundle list
  `r2_downstream_consumers.tsv`). Two in-place runs: 81/81 files identical; 40 tests pass, 1 skipped (pysam).
* Plug-in tried with `intlib.load_model_overrides` on the new tables: the "disagree" error is gone; it now stops at
  `n_tm_selected=int(float(f.n_tm))` (non-numeric marker). With the reader change below it returns 60 gene + 35 locus
  rows, gene set = family union.

**Reader change needed (A1, `workflow/11_integration/intlib.py` ~line 755):**
`n_tm_selected=int(float(f.n_tm)),` -> `n_tm_selected=(int(float(f.n_tm)) if re.fullmatch(r"\d+(\.\d+)?", str(f.n_tm)) else f.n_tm),`
and in `MODEL_OVERRIDE_COLUMNS` document the sources `round2_joined | round2_fragment | round2_completed_from_other_assembly`
and the `round2:` evidence classes. **04_build_master.py** (A1/A2): rows with `sp_call_selected` in
{not_called_fragment, not_presented_unresolved} (TsM_000085200, TsM_000120000, TsM_000501100, TsM_001033600, L119):
`surf_eff` must not call `wpe_effective` (its topo assert would fail) -> surface_candidate_effective = the marker;
`secretion_prediction_effective` = `secretion_prediction_selected` (WORDING has no entry for the markers);
`n_tm_selected` is coerced to Int64 (<NA>), acceptable.

**Module-11 tests (do not edit here; owners A1/A2) - assertion -> new correct value:**
* `test_audit_r1::test_secreted_or_gpi_matches_member_table`: test logic is right, the KEYS are stale:
  `wpe_oaf_secreted_or_gpi` "30 / 42" -> **"28 / 42"**; `wpe_oaf_prediction__predicted_secreted_signal_peptide_no_TM_segment`
  18 -> **15**; `..._GPI_anchored_signal_peptide_PredGPI_omega_site` 12 -> **13** (new keys appear for the
  not_presented_unresolved (2) and not_called_fragment (1) wordings). Passes after a module-11 run.
* `test_model_plugin::test_plugin_keys_and_columns`: allowed `model_selected_source` set must add
  `round2_joined`, `round2_fragment`, `round2_completed_from_other_assembly` (+ the intlib n_tm change).
* `test_schema::test_model_plugin_columns`: unchanged; passes with the intlib n_tm change.
* `test_model_plugin::test_named_cases_in_master` (passes today on the stale master; fails after the next run):
  TsM_000120000: `model_selected_source` hybrid_automatic -> **round2_fragment**, `topology_class_effective`
  gpi_anchored -> **not_called_fragment**, "GPI-anchored" -> **not_called_fragment wording**; TsM_000334200 unchanged;
  TsM_000085200: `model_used` WBPS:TsM_000085200 -> **r2:joined:TsM_000085200+TsM_000120000:GU338867_type**,
  `model_support_strength` marginal_only -> **round2_unit_grade**, `selected_protein_differs_from_wbps19` no -> **yes**,
  caveat "" -> **non-empty**. Keys `wpe_restored_l084_*` (retired wording) must be retired / renamed by A2.

## 4. Task 4 - retired label TSO45-4B

Re-running module 10's labelling would re-run curation / IQ-TREE or rename tip ids -> scripted relabel
`workflow/10_antigen_family/r2_relabel_tso45.py` (16 exact cell rules; atomic; `--check`; idempotent: second run
changes nothing, logs byte-identical). 22 cells in 10 files: `family_loci.tsv` (2, model_basis), `tsol_curated.gff3` (2),
`family_seed_set.tsv` (2), `fn3_units.tsv` (5), `isolate_variation.tsv` (1), `figB_tracks_data.tsv` (4),
`phylogeny_r1_tips.tsv` (2), `phylogeny_r1_tree_figure_data.tsv` (2), `r2_key_numbers.tsv` (1), `SUMMARY.md` (1).
Per file the diff is exactly the listed cells. Log (old/new values, md5 before/after):
`results/antigen_family/superseded_r2_labels/` (a superseded* directory: exempt from the label check).
Rule (module 11): name belongs to the 152-aa transcript AF267119 / Q9BKD7. Study labels take the patched scripts'
labels (`TSO45-4-type`, `TSO45-4 (AF267124 CDS)`, `TSO45-4(gene record AF267124)`); verbatim UniProt / GenBank names are
kept and qualified (e.g. "TSO45-4B [UniProt name of Q9BKD3 = TSO45-4 gene record AF267124, GenBank title ...]").
NOT changed: tip identifiers `PUB_TSO45-4B_AF267124.1_cds1_d1/_d2` (keys of the IQ-TREE trees / alignments, also in
`data/`): they keep the label check firing on `phylogeny_r1_splits.tsv` (26), `phylogeny_r1_tips.tsv` (2),
`phylogeny_r1_tree_figure_data.tsv` (1), `r2_phylogeny_reference_clade_checks.tsv` (2), `r2_phylogeny_stable_bipartitions.tsv`
(2), `results/conservation/conservation_table.tsv` (3). **Proposed checker change (owner of
`workflow/repo_tools/check_outputs_consistency.py`):** strip `PUB_TSO45-4B_AF267124\.1_cds1_d\d` from a line before the
test (an identifier named after the GenBank title, a correct use) - that clears all 6 rows.
`test_r1_tables::test_family_loci_round0_part_and_r1_columns` (module 10) now applies the documented relabel rules to
the round-0 snapshot before comparing (all other round-0 cells still identical). e07 no longer counts the relabel script
and its log as label occurrences.
**OPEN OWNER QUESTION:** which published record keeps the name "TSO45-4B" (module 11: transcript AF267119 / Q9BKD7;
earlier brief: Q9BKD7 / AF267124).
Files outside my ownership still carrying the misused label (not edited): figures team - `figures/DEVIATIONS.md`,
`figures/derived/figS5_collapsed_nodes.tsv` (+ `figS5_collapsed_tree.nwk`, `legends/FigS5.md`, `FigS7.md`),
`figures/plan/{FIGURE_PLAN.md, consistency_rules.md, existing_figures_verdict.tsv, figure_plan.tsv}`,
`figures/style/existing_figures_critique.tsv`; module 08 `results/adhesome/onco_antigen_homology.tsv` (5); module 06
`results/expression/egg_evidence_family_loci.tsv` (2); WP2-E `results/loci_next/tsol_mex/tsol_mex.{domain_confirmed_loci,loci_final}.tsv`;
module 09 `results/orthology/tsol_gene_annotation_genomewide.tsv`; module 12 `results/read_based/{published_variant_phasing.tsv (7),
published_variant_read_support.tsv (2), variants_family_headlines.md, r2_key_numbers.tsv (NEW today)}`; module 13
`results/xspecies_expression/{family_orthogroups_by_species.tsv, tsol_named_orthogroup_comembers.tsv (20)}`;
`results/integrated/*` (exempt from the check; `old_tier1_fate.tsv` keeps the round-0 label column `round0_label`).

## 5. Task 5 - the 32 membership change requests

File: `final_integration_parts/membership_change_decisions.tsv` (32 rows, request_no 1-32 = the request table at the
start of this task, sorted by table / key / column).
* 1-8, 11, 16-18 (12 fragment flags): **applied_as_annotation** -> frozen columns fragment_flag, fragment_partner_status,
  fragment_partners, gene_group_id_r2, model_evidence_class_r2, protein_prediction_status_r2; module-10 bytes unchanged.
* 9, 10 (TsM_000085200 n_OAF_units 1->2, unit_order), 12, 14, 15 (TsM_000120000 architecture, n_OAF_units, unit_order):
  **applied_as_annotation** (non-obvious: the per-model columns are NOT changed - they describe the annotated protein and
  feed the unit-level rule; the request itself asked for a gene-level flag) -> `gene_level_model_r2`
  (r2:joined:...GU338867_type, 5' unresolved, not a protein prediction), `gene_level_architecture_r2`
  OAF_plus_generic_FnIII, `gene_level_unit_order_r2` OAF-gen-OAF, `gene_level_n_OAF_units_r2` 2. "Annotated gene models
  carrying OAF units" stays 42, representing 41-42 distinct genes.
* 13 (canonical True -> False, TsM_000120000): **applied_as_annotation** -> `canonical_small_antigen_r2` False. Rule:
  module-10 value, False for every gene whose round-2 class is fragment_of_gene_split_across_contigs. Numbers: **33**
  by annotated architecture (module-10 column; key `oaf_canonical_small_antigen__tsol_wbps`), **29** after removing proven /
  probable fragments (TsM_000120000, TsM_000819700, TsM_001033600, TsM_001089500). Note for the owner: 2 of the 4
  (TsM_000819700, TsM_001089500) are complete proteins after completion from tsol_mex with a canonical architecture -
  a gene-level count would be 31.
  Consumers of the "33": module 11 (`intlib.load_family_union` / `02_antigen_reconcile.py` OAF_canonical_small_antigen ->
  key `oaf_canonical_small_antigen__<tag>` in `08_key_numbers.py`; `10_render_synthesis.py` column "canonical small
  antigens"; `04_build_master.py`, `04b_data_dictionary.py`, `07_consistency_checks.py`); figures
  (`workflow/18_figures/tables/tableS4.py` small=OAF_canonical_small_antigen, `figstyle/semantics.py`,
  `figS7_assembly_contigs.py` hatching). **Key change for A2:** keep `oaf_canonical_small_antigen__tsol_wbps` = 33
  with the definition "by annotated architecture", ADD `oaf_canonical_small_antigen_excl_fragments__tsol_wbps` = 29 from
  the frozen `canonical_small_antigen_r2` (in_OAF); TableS4 / synthesis should show both or the second with the
  definition. Module 13 uses it only for tmul / emul (not affected).
* 19-28 (module 14, 10 rows): **applied** in code - `30_egg_specific_table.py` reads the frozen column
  `sp_gpi_topology_call_r2` (not_called_fragment for protein status fragment, or unresolved + proven fragment:
  TsM_000085200, TsM_000120000, TsM_000501100, TsM_000551300) and sets not_called_fragment in every SP / GPI / TM /
  topology column (gene in neither subset); exits with a message on a freeze without the column. Regenerated from
  caches (4 calls, scratch and in place byte-identical; only the cells of those genes changed): calibrated 16 genes,
  8 secreted/GPI, 5 OAF unchanged, TM-flagged 4 -> 3; interim TM strict 11 -> 10, lenient 43 -> 42;
  `egg_specific_secreted.calibrated.tsv` 12 -> 11 rows, `egg_specific_secreted.tsv` 203 -> 201. `egg_results.fragment.md`
  (hand-maintained) updated (TM counts, TsM_000120000 sentence, hybrid wording gone); `SUMMARY.md` regenerated by
  `23_write_summary.py` (diff = exactly those lines). New test `tests/test_30_fragment_rule.py`.
* 29-32 (integrated tables): **applied** via the plug-in at the next module-11 run. Plug-in rows that drop the SP / GPI
  values: `model_selection.tsv` row unit TsM_000120000 (model_selected `r2:TsM_000120000:3prime_fragment_FnIII_tail`,
  source round2_fragment) + `model_features_all.tsv` row of that model (sp_call / gpi_call / n_tm / topology_class
  not_called_fragment). Scratch run of the plug-in step: needs the intlib n_tm change (section 3); with it the rows come
  out as stated.
* `membership_change_requests.tsv` (regenerated) keeps all 32 rows and gains `status_after_final_integration`; the
  module-14 rows read their current values from the egg_specific_genes tables (otherwise the satisfied requests would
  vanish: 32 -> 22).

## 6. Task 6 - mixed architecture; each gene counted once

`config/frozen/README.md` (written by the freeze script) states the counting rule (count_class, in_OAF = OAF_only | mixed,
in_oncA_like = oncA_like_only | mixed, union once) and now has an "Annotation columns" section saying the S1-14 status
never changes counting. `freeze_membership.py` extended minimally: `--annotation` repeatable (per-tag / per-subset files,
genes without a row -> NA), `--locus-annotation` (repeatable, keyed tag + locus), files + sha256 + columns in VERSION,
`--reproduce` of an annotated freeze re-reads the recorded files (refuses if changed), annotation never touches the set
columns or row order (checked per file; no mutation of the caller's frame). New column `mixed_architecture_verification_r2`
(+ `mixed_architecture_class_r2`) for the 24 mixed models of all tags: verified 5 (tmul 4, emul 1), partly 4 (tsol_wbps 2,
tsol_gb 2), untested 15 (tsag 6, tasi 6, tmul 1, tsol_wbps 1, tsol_gb 1); NA for every non-mixed gene.
Tests: 5 new in `tests/v2/test_family_membership.py` (21 pass).

## 7. Task 7 - freeze 2 and the figure team's question

Annotation inputs (all written by e16, reproduced byte for byte on re-run after the freeze):
`r2_fragment_flags_for_freeze.tsv`, `r2_gene_annotation_for_freeze.tsv`, `r2_mixed_architecture_for_freeze.tsv`,
`r2_locus_annotation_for_freeze.tsv`. Gene-table annotation columns (16): fragment_flag, fragment_partner_status,
fragment_partners, gene_group_id_r2, model_evidence_class_r2, protein_prediction_status_r2, canonical_small_antigen_r2(+_basis),
gene_level_model_r2, gene_level_architecture_r2, gene_level_unit_order_r2, gene_level_n_OAF_units_r2,
gene_level_protein_status_r2, sp_gpi_topology_call_r2, mixed_architecture_verification_r2, mixed_architecture_class_r2.
Locus columns (4): gene_models_linked_r2, gene_model_link_source_r2, wpe_locus_status_r2, graded_as_locus_without_gene_model_r2.
**L084 without member gene:** freeze-1 `member_genes` comes only from module 10's self-map (members_without_locus.tsv
overlapping_loci). TsM_000120000's WBPS model does not self-map (< 95 % identity / 80 % coverage: it spans the
contig split), so L084 got none although the gene-model team links them by coordinate overlap (same for L093 /
TsM_001003000). Fixed by the annotation column `gene_models_linked_r2` (L084 -> TsM_000120000), sets unchanged.
**46 vs 35:** 88 OAF loci (tsol_wbps, without the supplement) have 46 without `member_genes` = 34 of the 35 loci the
gene-model team graded (own_row; the 35th, L072, HAS a self-map gene TsM_000552000 but the WBPS model covers 15 % of
the locus model, "merged_with_neighbour", so it is graded as its own unit) + 2 coordinate-linked loci (L084, L093) + 10
ORF-only fragments with neither a gene model nor a curated / locus model (not graded). 34 + 2 + 10 = 46.
`graded_as_locus_without_gene_model_r2` = True for exactly the 35.

## 8. Task 8 - regeneration rows

`final_integration_parts/regenerate_steps_additions_B.tsv` (same 17 columns; 6 rows): 5 `pre` 10.relabel_tso45_check;
505 `2` 14.30_egg_specific_table (listed: runs inside 09b.round1_screens; now needs freeze 2); 860 `1+2` 11a.gene_models
(also called by 11.integration - keep one); 905-907 `1+2` 17.10 / 17.20 / 17.21 (order fixed). Each with caches, writes,
verify_ignore (run.json times, cache path) and the twice-identical evidence.

## 9. Task 9 - consistency checker

`python -B workflow/repo_tools/check_outputs_consistency.py`: 67 violations (64 known, 3 NEW - none mine:
`figures/DEVIATIONS.md`, `figures/derived/figS5_collapsed_nodes.tsv` (figures team), `results/read_based/r2_key_numbers.tsv`
(module 12)). Removed by my work (deleted from `tests/v2/data/known_stale_outputs.tsv`): 8 iv.label_TSO45_4B rows of
module 10 (SUMMARY, family_loci, family_seed_set, figB_tracks_data, fn3_units, isolate_variation, r2_key_numbers,
phylogeny_r1_tree_figure_data 2 lines -> re-added as 1 line = tip id only) and 5 iii.provenance_prefreeze rows
(results/conservation/run.json, 4 egg_table*.run.json). Added (freeze flip, expected): 2 iii.provenance_freeze rows
(module 09 `adhesion_enrichment_{prespecified,review_comparison}.run.json` record freeze1 until 09 is regenerated).
Remaining with an owner: module 10 / 17 tip-id rows (6, checker change above); module 14 panel run.json prefreeze (3;
14.20/14.21/08.57 not re-run by me) and i.m14_egg_oaf_canonical_member (needs module-09 regeneration); all other rows
belong to modules 06, 08, 09, 12, 13, figures, WP2-E. Not removed (others' resolved rows): 4 iv.withdrawn_statistics_column
rows of module 12 (agent C).

## 10. Tests

Full default suite at 06:03: **948 passed, 12 failed, 15 skipped**. Mine still failing by design: the 3 module-11 tests
(section 3; need the intlib change + a module-11 run). Not mine: test_outputs_consistency (3 NEW rows of figures /
module 12), test_repo_paths (figures, pre-existing), test_numbers_lint + test_response x3 (A1's locus keys, in
progress), 18_figures x3. Fixed by me: module-10 `test_r1_tables` (relabel-aware). Run by me: gene models 40 + 1 skip,
module 17 9, module 14 38, tests/v2/test_family_membership.py 21, module 10 test_r1_tables 9.

## 11. Files

Created: `workflow/11_integration/gene_models/e17_r2_plugin_tables.py`; `workflow/10_antigen_family/r2_relabel_tso45.py`;
`workflow/14_host_interface/tests/test_30_fragment_rule.py`; `results/antigen_family/superseded_r2_labels/{README.md,
r2_relabel_tso45_cells.tsv, r2_relabel_tso45_files.tsv}`; `results/integrated/gene_models/{r2_gene_annotation_for_freeze.tsv,
r2_mixed_architecture_for_freeze.tsv, r2_locus_annotation_for_freeze.tsv, intermediate/round1__*.tsv (4)}`;
`config/frozen/history/freeze1/*` (by the writer); `final_integration_parts/{membership_change_decisions.tsv,
regenerate_steps_additions_B.tsv, REPORT_B.md}`.
Changed - code: gene_models `gmlib.py, e03, e04, e05, e07, e08_member_table, e08_dictionary, e09, e10, e11, e13, e14, e16,
r2a_02, r2a_05, run_all.sh, README.md, tests/test_gene_models.py, tests/test_r2_gene_models.py` (e06 / e15: mtime only);
module 10 (patches) `fig_maps.py, 08_curate_tsol.py, 47_phylogeny_r1_units_final.py, 13_, 26_, 29_, 31c_, 35_, 37_,
37b_, 39_, 40_, 42_, docs/r2_synteny_phylogeny.md`, plus `README.md`, `tests/test_r1_tables.py`; module 17 `10_`
(patch + 1-line fix), `20_`, `21_`, `README.md`; module 14 `30_egg_specific_table.py`, `README.md`;
`workflow/lib/freeze_membership.py`; `tests/v2/test_family_membership.py`; `workflow/09_orthology/09_expansions_and_gene_table.py`
and `workflow/08_adhesome/README.md` (patches only).
Changed - outputs: `config/frozen/{family_membership.tsv, family_loci_membership.tsv, VERSION, SHA256SUMS, README.md}`;
10 relabelled module-10 files (section 4); `results/integrated/gene_models/` (regenerated: model_selection, model_integrity,
model_features_all, intermediate/models_all, family_member_table + dictionary + summary, old_tier1_fate, WPE_REPORT.md,
R2_GENE_MODELS_REPORT.md, r2_definitions, r2_key_numbers, r2_gene_complement_statement, membership_change_requests,
nomenclature_label_occurrences); `results/conservation/{conservation_definitions.tsv, SUMMARY.md, run.json,
dcaninum_contamination/run.json}`; `results/host_interface/{egg_specific_genes(.calibrated).tsv,
egg_specific_secreted(.calibrated).tsv, egg_table*.run.json (4), egg_results.fragment.md, SUMMARY.md}`.
Outside my ownership (smallest change, reason): `results/loci_validation/negctrl_design.md` (patch named in my brief);
`tests/v2/data/known_stale_outputs.tsv` (ratchet: 13 rows my work resolved removed, 3 rows added for the expected
freeze flip / tip id - otherwise the ratchet test reports my fixes as changes).
Safe-deletion candidates: none in the repository; the scratch directory (backups, scratch runs ~70 MB).

## 12. Failed / substituted / not verified

* NOT verified: module 11 end to end with the new plug-in (needs A1's intlib / 04 changes; I did not edit module 11);
  the expected module-11 key values above are computed from the member table / plug-in, not from a module-11 run.
* Concurrency: agent C rewrote `results/read_based/copy_number_cross_library.tsv` at 05:57; my last gene-model runs
  picked it up (2 member-table rows: TsM_000321800, TsM_000497000 copy-number columns). Runs 10 and 11 identical.
* The frozen-bundle list `r2_downstream_consumers.tsv` still marks host_interface SUMMARY line 301 / fragment line 142
  as now-wrong (static bundle; those lines are fixed).
* Module-14 panel steps (20/21/22, 08.57) were not re-run (their run.json still record the pre-freeze membership).
* `canonical_small_antigen_r2` follows the brief's rule (fragments False); whether completed complete proteins
  (TsM_000819700, TsM_001089500) should count as canonical (31) is for the owner.

## 13. Open questions for the owner / lead

1. Which published record keeps the name "TSO45-4B" (AF267119 / Q9BKD7 per module 11, or Q9BKD7 / AF267124).
2. Checker: treat the tip identifier `PUB_TSO45-4B_AF267124.1_cds1_d*` as a correct use (6 rows) - or rename tips
   (would require touching IQ-TREE outputs / data caches; not recommended).
3. Canonical small antigens: report 33 (annotated) and 29 (excluding fragments); 31 if completed proteins count.
4. Lead: keep one of the two 11a calls (stand-alone row 860 or inside 11.integration) in the regeneration order.
