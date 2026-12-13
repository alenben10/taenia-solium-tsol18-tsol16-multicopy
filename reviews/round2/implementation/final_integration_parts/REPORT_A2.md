# REPORT A2 - module 11: key numbers as single source of truth, the 67 requests, strict numbers lint

Agent A2, 13 Dec 2026, 06:15-07:00. No git write command; `data/search`, `data/loci`, `workflow/03_search|04_loci|07_run`,
`workflow/18_figures`, `figures/`, `results/loci_next/` untouched; no GPU; all compute `nice -n 10`, 1-2 threads,
`python -B`, `-p no:cacheprovider`; no agent spawned. Scratch (backups `a2/backup/`, runs `out1-3`, lint probes; 226 MB,
safe to delete): `/tmp/claude-1000/-media-berg-...-taenia-solium-adhesome/90d1919d-.../scratchpad/a2/`.
`results/integrated/` was NOT rewritten in place: step 11 of the module still stops on two claims of agent D's
in-flight module-14 work (C186, C191; see 5), so "every step exits 0" does not hold yet. The lead's regeneration does it.

## 0. Numbers first

| item | result (scratch run `out3`, `run_all.sh --skip-mapping --loci-allow-pending --outdir`) |
|---|---|
| keys | **4,091** = 1,128 module-11 (`key_table` = integrated) + 2,963 imported by reference: antigen_family 380, read_based 2,186, gene_models 85, conservation 58, loci_next 186, structure 68 (0 module rows skipped as superseded / withdrawn; sha256 + rows in `key_numbers_imports.tsv`) |
| statuses | ok 3,902; pending_phase_B 106; not_reported 36 (per-family locus counts of loci_next); supplement_only 19 (S3-11); duplicate 12; supplementary_sensitivity 10 (S3-10); legacy_rule 4; external_literal 2; withdrawn 0; from_report_text 0 |
| vs committed table of db8a989 (1,029 keys) | **126 removed** (54 withdrawn, 31 locus_rule_r2 [A1's renames], 23 superseded_by_module_key, 17 renamed, 1 round2_result); **140 changed** (17 renamed, 64 value round2_result, 33 value locus_rule_r2, 26 status only) - `key_numbers_removed.tsv` / `key_numbers_changes.tsv` (every row with reason; an unexplained removal stops the run) |
| duplicate-quantity audit | `key_duplicate_quantity_audit.tsv` 139 rows: 103 agree exactly + 12 same number other format + 1 rounding (struct_oncA_AUC 0.756 vs 0.7561, inside the structure table), 23 integrated duplicates removed, 6 gated (loci without gene model), 2 declared "different quantity" (20 vs 21 unreliable genes; positive controls 6/6 genes vs 4 groups), 3 one-key checks of the three TSOL18 estimates (each now ONCE in the read table), 1 pending C2 (tmul read-to-assembly ratio: no key found). **0 disagreements** among kept keys (a disagreement stops the run) |
| 67 requests | done 49, done_differently 10, not_applicable 7, declined 1 (`requests_to_integration_decisions.tsv`) |
| summary lint (default) | 19 summaries, 226 claims: 224 linked_ok, 1 mismatch + 1 anchor missing = **C186 / C191 on results/host_interface/SUMMARY.md, agent D's pending egg values** |
| strict lint | with C186/C191 excluded: **clean** (224/224 linked, 0 known mismatches, 0 prose keys, every SUMMARY.md incl. read_based / structure / conservation and the gene-model report has linked claims); allow-list 22 rows, each a method constant / name / date with a written reason (A42, A43 new; A09 removed) |
| legends / tables lint (information) | `--docs figures/legends.md 'tables/*.md'`: 20 files, 0 registered claims, **19 stale_value** candidates (Table2 1, Table3 3, TableS10 5, TableS11 1, TableS2 5, TableS23 2, TableS6 2; legends 0) |
| regeneration | `regenerate_steps.tsv` 78 steps (B + C merged); dry run `--loci-allow-pending` exit 0, all steps listed; 14 expected refusals (all expensive_never), 1 blocked (08.53, pre-existing), 1 manual (04n benchmark) |
| consistency checker | 59 violations (56 known, 3 NEW - none module 11's); 12 ratchet rows removed (6 by the tip-id exemption) |
| tests | module 11 + gene_models against the scratch run: **259 passed, 2 skipped**; tests/v2: 309 passed, 1 failed (consistency NEW rows of others); full default suite in place: 1,034 passed / 12 failed / 23 skipped (11 = module-11 tests reading the stale in-place round-1 outputs, all pass on the scratch run; 1 = consistency NEW rows) |

## 1. Task 1 - gene-model plug-in reader
* `intlib.py`: `n_tm_selected` keeps the marker for non-numeric `n_tm`; `MODEL_OVERRIDE_COLUMNS` documents round2_joined /
  round2_fragment / round2_completed_from_other_assembly and `round2:` classes; `xsp_revised` declares 2 more columns.
* `04_build_master.py`: rows with `sp_call_selected` in {not_called_fragment, not_presented_unresolved} skip
  `wpe_effective()`; `secretion_prediction_effective` = `secretion_prediction_selected`; surface = the marker.
  Master: TsM_000120000 round2_fragment, not_called_fragment everywhere (no SP / GPI / topology); TsM_000085200 joined model.
* Keys now 28 / 42 secreted-or-GPI (15 + 13), read from the member table (test reads, never types).
  `wpe_restored_*` gone (L060 -> `wpe_l060_hybrid_*`, L084 -> `wpe_l084_*` incl. joined-gene units / order from the freeze).
* Tests updated: `test_audit_r1` (reads every wording count; TsM_000120000 not "predicted"), `test_model_plugin`
  (allowed sources + marker check; named cases from model_selection.tsv; no "restored" in the master).
* Grep of the scratch outputs: "restored" only in the old -> new tables; no SP / GPI value for TsM_000120000.

## 2. Task 2 - key_numbers.tsv
* Import by reference (convention as fixed): new columns `key_table`, `module_status`; errors on collision / duplicate /
  empty; same-name integrated duplicates dropped only when declared and equal (synteny_groups_OAF_in_ge2_genera_positional,
  synteny_groups_placed); integrated keys named in the read table's `supersedes` column dropped automatically (17).
  Imported loci_next rows: per-family locus counts -> `not_reported`; "novel" (no gene model) -> gated
  (`pending_phase_B` / `requires_negctrl_review`). antigen_family copies of structure keys: exact copies stay `ok`
  (figure code reads `r2_struct_t_hi/t_lo`), format-only copies -> `duplicate`.
* Removed (54 withdrawn): every `readcn_*` incl. `readcn_tsol18_unit` 4.5 (4.0-6.5) -> `r2read_headline_tsol18_copy_number`
  / joint estimate 4.3 [3.6-5.2]; `readcn_tsol18_unit_compatible_N_all_libraries` 5, `..tsol16_contig_compatible_N` 4,
  `..tsol18_cds_compatible_N`; `readcn_oaf_round0_list__*` (3); `readcn_family_dosage__*` (4) -> `r2read_dosage__{all_OAF_88,
  oncA_like_38,tier_complete_models,tier_modelled}__all_loci__five`; `readcn_gene_frac_ge1_5__*` (4) -> `r2read_prop_ge1_5__*`;
  `read_h69y_noninterpretable_library` "0 of 15" -> `r2read_var_H69Y__SRR644531__alt_over_total` 0/13;
  `unit_rule_predicted_recall__*` 0.051 / 0.111 / 18K -> `unit_rule_predicted_recall_pct__*` (with interval);
  `withdrawn_r0__*` (16), `wpe_old_tier1_*` (4), `parasite_specific_tier1*` (6), `isolate_snv_*`, `oaf_wbps_assessable_*`,
  `egg_specific_interim_strict_lenient`, `screen_og_repeatmasked_tsol_egg_interim_tier`, `integrin_pfam_*` (3, no table),
  `read_l013_deletion_bp_report` (no table), `oaf_dcan_*` (3, -> module 17's `dcan_*`), `wpe_restored_l084_*`.
* Renamed (17): `lineage_enrichment_prespecified_{counts,or}` / `_secondary_keep_oncA_{counts,or}` ->
  `lineage_comparison_review_*`; `xspecies_oaf_oncosphere_enriched__egra` -> `xspecies_oaf_expressed_activated_oncosphere__egra`;
  11 `wpe_restored_l060_*` -> `wpe_l060_hybrid_*`; `wpe_restored_l084_gene` -> `wpe_l084_gene`.
* Status: S3-10 host classes -> `supplementary_sensitivity`; S3-11 strict cross-species -> `supplement_only`;
  `tsol_{18K,16K}_loci_per_assembly` withdrawn -> ok (assembled loci, collapsed - the headline needs it); `library_*` from
  JSON (from_report_text -> ok, same values).
* Key value changes worth quoting: `wpe_oaf_secreted_or_gpi` 30/42 -> 28/42; `oaf_surface_effective` 32/42 -> 30/42;
  `wpe_oaf_genes_integrity_pass` 31/42 -> 30/42; `synteny_groups_OAF_in_ge2_genera_positional` 3 -> 2 (now module 10's key);
  `adhesome_surface_effective` 220 -> 218; `wpe_model_unresolved` 16 -> 20; locus keys per A1.
* Added (all read from tables / the freeze): `oaf_canonical_small_antigen_excl_fragments__tsol_wbps` 29 (by annotated
  architecture stays 33); `oaf_models_evidence_class_r2__*` 10 / 6 / 11 / 6 / 5 / 4 + `oaf_models_rna_supported_in_whole_or_part`
  16 / 42; `oaf_models_fragment_flag__*` 4 / 1 / 2 / 35; `oaf_distinct_genes_range` 41-42; `membership_freeze_id` freeze2 +
  sha256 keys; `mixed_architecture_models_r2*` (24: verified 5, partly 4, untested 15, by tag); 14 S1-15 ratio keys with
  percentiles; `host_high_identity_full_length_*` (356 tested, 0, max identity 57.6); `xspecies_layer__*` (S3-11);
  `family_genes_expression_unreliable_model` 21 beside `genes_expression_unreliable_model` 20 (adhesome genes; the
  difference is the family gene outside the adhesome - both right, definitions say which); `wpe_l084_*`.
  Per-tag membership keys = freeze: test `test_key_numbers_r2::test_membership_keys_equal_the_freeze`.
* Old -> new: against `workflow/11_integration/frozen_round1/key_numbers.db8a989.tsv` (git show db8a989, sha256 checked);
  the round-0 comparison moved to `key_numbers_{removed,changes}_round0.tsv` (read by steps 10 / 12; response cells use
  `{{old:}}` / `{{removed:}}` instead of `withdrawn_r0__*`).

## 3. Task 3 - the 67 requests
`final_integration_parts/requests_to_integration_decisions.tsv`. Non-obvious: 14-19 `parasite_specific_tier1*` REMOVED
(allowed option) and therefore 25 done differently (C059-C062 retired); 38 caption is the figure team's (plan row changed);
40 note text changed but output file name kept; 51 script rename declined; 63 W1-W19 applied locally only (later agent);
22, 39, 55, 58, 59, 66 already done by others; 56 edited module-10 SUMMARY + 6 new claims; 60 also needed new key
`wpe_l084_joined_gene_n_OAF_units` because the numbers lint forbids "two-domain".
Template also fixed beyond the requests (retired wording in current output): "copies, not alleles", "in every
interpretable library", "zero ... false positives", "monophyletic", "tandem unit", "fixed differences", "candidates
for structure comparison", "of the Taeniidae" in the title, OAF-rate rank sentence; obsolete section-9 bullets removed.

## 4. Task 4 - strict lint
`11_lint_summaries.py`: EXTRA_DOCS = `read_based/r2_*_headlines.md`, loci/wbps_validation.md and the gene-model report;
the gene-model report is strict-required; `superseded*/` exempt; note prefix `pending_phase_B` non-failing until phase B
wrote tsol_hua / tsol_pun tables + negctrl (loci_next claims C217-C219, C221, C224-C227 marked). Claims: retired C011,
C013, C059-C062, C155, C160, C187, C194, C195, C196-C215 (round-1 read notes moved by C2); repointed C012, C053-C058,
C114-C116, C165, C173-C175, C216; added C228-C246, C250-C264 (read SUMMARY, r2 notes, structure, conservation, gene-model
report, D. caninum). SYNTHESIS.md: every number is a placeholder (template lint + rendered check of step 10).
Command for legends / tables (read-only, reports outside figures/ and tables/):
`python -B workflow/11_integration/11_lint_summaries.py --docs figures/legends.md 'tables/*.md' --out-dir <DIR>`.
Remaining mismatches waiting for others: **agent D** C186 (`egg_specific_calibrated_genes` 18 vs SUMMARY 16), C191 (anchor
sentence changed) - re-anchor after D finishes; **agent C2**: none in the lint (tmul 0.95 vs 0.79 has no identifiable key yet).

## 5. Task 5 - regeneration
Merged C (700-747, 800 now cheap_resummary) and B (5 pre relabel check; 860 11a; 17.10/17.20/17.21 moved to **870-872**
because module 11 imports the conservation key table). 14.30 is not an executable row: folded into the 09b.round1_screens
note (+ freeze cache). The gene-model chain runs ONCE: driver row 860; 11.integration calls `run_all.sh --skip-mapping
--skip-gene-models` (new switch; stand-alone run_all.sh unchanged). stages.tsv: 11 depends on 15 / 17 + key-table inputs;
12_reads feedback 11 -> 12 removed (C2's 90 reads the frozen copy) - only a label-only declaration for 52's register text;
06 feedback from 11a declared (D's new 31_egg_splice_selected_models.py). scan_stage_graph: 0 undeclared; test_stage_graph 10/10.
REGENERATE.md: order paragraph + expected key-set change. D's module-06 rows: for the lead. Note: if C2 edits
`regenerate_steps_additions_C.tsv` again (merged at its 06:42 state), re-merge.

## 6. Task 6 - consistency checker
Exemption for exactly `PUB_TSO45-4B_AF267124\.1_cds1_d\d` (stripped before the label test; bare label still tested);
round-0 old -> new files and the duplicate audit added to EXEMPT_FILES (they quote old values). Default run: 59 rows.
Owners: module 08 regeneration 19; module 09 / 09b 12; figures team 7 (+1 NEW DEVIATIONS.md); module 14 / 09b 4 (+1 NEW
egg_specific_genes.calibrated i.m14); module 13 3; WP2-B/C2 module 12 4 (+1 NEW r2_superseded_files.tsv TSO45-4B);
WP2-E 2 (tsol_mex tables, phase B rewrites); WP2-D stamp 1; module 11 3 (work/m08_51, work/m09_13 run.json pre-freeze,
p columns) - cleared by the in-place module-11 regeneration (the scratch run has freeze2 and no p columns). Rows that
regeneration will NOT clear (need action): figures team label/egg-detected rows (8), module 13 TSO45-4B (2), module 08
onco_antigen_homology.tsv, module 09 genome-wide annotation label, WP2-E tsol_mex label cells, the 3 NEW rows.

## 7. Files
Owned, changed: `workflow/11_integration/{04_build_master,04b_data_dictionary,05_orthology_recompute,07_consistency_checks,
08_key_numbers,09_inventory_manifest,10_render_synthesis,11_lint_summaries,12_render_response,intlib,list_keys}.py`,
`run_all.sh`, `README.md`, `synthesis_template.md`, `response_summary_template.md`, `response_to_reviewers.src.tsv`,
`summary_number_claims.tsv`, `numbers_lint_allowlist.tsv`; tests `test_audit_r1, test_definitions, test_lint_strict,
test_model_plugin, test_numbers_lint, test_output_root, test_summary_lint, test_synthesis_tables`; new
`tests/test_key_numbers_r2.py`, `frozen_round1/{key_numbers.db8a989.tsv,SHA256SUMS}`; `workflow/{regenerate_steps.tsv,
stages.tsv,REGENERATE.md}`; `workflow/repo_tools/check_outputs_consistency.py`; `tests/v2/data/known_stale_outputs.tsv`
(12 rows removed); `final_integration_parts/{requests_to_integration_decisions.tsv, REPORT_A2.md}`.
Outside ownership (smallest change, reason): `results/antigen_family/SUMMARY.md` (requests 56 + retired copy-number
range / "every isolate" in the two lines it touched; module 10 free), `workflow/10_antigen_family/tests/check_summary_numbers.py`
(reads the joint estimates instead of the round-1 table whose target id C2 renames; one claim aligned with B's relabel -
272/272 pass), `results/adhesome/SUMMARY.md` (request 67, comment deleted; module 08 free),
`manifests/stage_graph_edges.tsv` (re-scan, brief). `workflow/regenerate_all.sh` not changed.

## 8. For the figure team
* `key_numbers.tsv` gains `key_table`, `module_status`; use status `ok` only. Keys their code reads that changed:
  none missing (`tsol18_curated_length` kept, `r2_struct_t_hi/t_lo` ok). Inventory notes name removed keys:
  `readcn_tsol18_unit`, `readcn_tsol16_contig`, `readcn_tso31`, `readcn_genome_frac_ge1_5`, `readcn_read_implied_genome_mb`,
  `readcn_gene_frac_ge1_5__oaf_loci`, `read_h69y_noninterpretable_library`, `read_l013_deletion_bp_report`,
  `unit_rule_predicted_recall__hymenolepididae` (replacements in `key_numbers_removed.tsv` column replaced_by;
  recall -> `unit_rule_predicted_recall_pct__hymenolepididae`). inputs.tsv row `key_numbers` description (1,029 keys) is stale.
* Fig. 1/2 heatmap: permissive main, strict supplementary with "topology by a hydrophobicity fallback calibrated on T. solium".
* 19 stale-value hits in tables (e.g. 220 -> 218 adhesome_surface_effective, 135 -> 133 strict, 211 -> 243 locus family
  agrees, 155 / 163 round-0 strict values, 268 retired bits_v2 count, 159 L084 length) - `--docs` command above.
* Fig S9: no host-class axis (S3-10).

## 9. Not verified / open
1. In-place regeneration of results/integrated not done (D's C186/C191); the 11 in-place test failures clear with it.
2. Phase B not run; loci_next claims marked pending_phase_B; final run without `--loci-allow-pending` untested.
3. `make integration-clean` / test_clean_state (slow) not run; the regeneration driver only dry-run.
4. Upstream tables changed during the work (D re-ran the gene-model chain at 06:50; C2 the read keys): values above are
   the 06:55 state; step 08 is deterministic (two runs identical).
5. tmul read-to-assembly ratio (0.95 vs 0.79): C2 - no key matched; check the audit row after C2's report.
6. Module-10 SUMMARY still has retired wording I did not touch (lines ~34 "fixed ... SNVs", ~418/422/439 "every isolate",
   "not an allele") - module-10 owner.
7. Advisory patch warning `gene_models_membership_loader.patch: conflict` in the driver (B says applied; later edits).
8. Owner: canonical small antigens 33 / 29 (31 if completed proteins count - B).
