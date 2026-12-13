# Brief A2 - module 11 content: key numbers as the single source of truth, the 67 requests, strict numbers lint

Read first: `COMMON_RULES.md` (this directory; binding, incl. the addendum). Then, in this directory: `REPORT_A1.md`
(your predecessor in module 11: what runs, key renames, what is left), `REPORT_B.md` (section "what module 11 needs"),
`REPORT_C.md` (open issues for module 11), `read_keys_changes.tsv`, `regenerate_steps_additions_B.tsv`,
`regenerate_steps_additions_C.tsv`, `membership_change_decisions.tsv`. Then:
`reviews/round2/triage/orchestrator_rulings.md` (BINDING), `reviews/round2/triage/triage_value.md` sections 6-8,
`reviews/round2/implementation/team_models_comparative_parts/requests_to_integration.tsv` (67 rows),
`reviews/round2/implementation/team_reads_locus.md` section 9, `team_family_structure.md` section 5,
`team_reproducibility.md` section 3 row S3-05 (strict lint to-do), `team_figures.md` section 6 item 4,
`figures/review/science/issues.tsv` (rows S-001, S-002, S-005, S-006, S-008, S-025, S-050, S-053 and every row with
category "wrong-or-inconsistent value"), `workflow/11_integration/README.md`.

## Your ownership
`workflow/11_integration/**` EXCEPT `gene_models/**`; `results/integrated/**` EXCEPT `gene_models/**` (in-place
regeneration of `results/integrated` is done by the lead's regeneration pass AFTER you: test with
`bash workflow/11_integration/run_all.sh --skip-mapping --loci-allow-pending --outdir <scratch>`; you may write your
final run in place at the very end only if every step exits 0); `workflow/regenerate_steps.tsv`, `workflow/stages.tsv`,
`workflow/REGENERATE.md`, `workflow/regenerate_all.sh`; `workflow/repo_tools/check_outputs_consistency.py`,
`tests/v2/data/known_stale_outputs.tsv`, `tests/v2/test_outputs_consistency.py`.
At the same time: agent C2 edits module 12 / `results/read_based` (canonical joint-estimate keys, rename of the
target identifier `TSOL18_tandem_unit` -> `TSOL18_unit`, round-1 notes moved to `superseded_round1/`), agent D
re-derives the egg splice evidence of module 06 on the selected gene models (`results/expression`,
`results/host_interface`, the egg columns of the member table): VALUES in those modules may change while you work and
the egg class counts (4 strong / 1 replicated / 3 one-library) are NOT final; schemas stay stable (columns are
appended, not renamed). Never hard-code a value; read tables at run time, so that the regeneration picks changes up.

## Tasks
1. **Gene-model plug-in reader** (REPORT_B "what module 11 needs"): the `intlib.py` change near line 755; in
   `04_build_master.py` rows marked `not_called_fragment` / `not_presented_unresolved` skip `wpe_effective()` and take
   their wording from `secretion_prediction_selected`; update the three module-11 tests that assert round-1 facts
   (`test_audit_r1` keys: `wpe_oaf_secreted_or_gpi` 28/42, secreted 15, GPI 13 - read them, do not type them;
   `test_plugin_keys_and_columns` allowed sources += round2_joined, round2_fragment,
   round2_completed_from_other_assembly; `test_named_cases_in_master`). No "restored" model label, no signal-peptide /
   GPI value for TsM_000120000 anywhere in the integrated outputs.
2. **`results/integrated/key_numbers.tsv` = single source of truth, module key tables included BY REFERENCE.**
   `08_key_numbers.py` must, at run time, read and append the module key tables - never copied values:
   `results/antigen_family/r2_key_numbers.tsv`, `results/read_based/r2_key_numbers.tsv`,
   `results/integrated/gene_models/r2_key_numbers.tsv`, `results/conservation/r2_key_numbers.tsv`,
   `results/loci_next/r2_key_numbers.tsv`, `results/structure/r2_key_numbers.tsv`. Convention (fixed by the lead, other
   agents rely on it): the module's key NAME is kept unchanged; a new column `key_table` names the module table
   (`integrated` for module 11's own keys); `source_file` = the module's own source file; a name collision between
   tables, a duplicate name, or an empty value is an ERROR of the run (resolve collisions by dropping the integrated
   duplicate if it states the same quantity, otherwise report). Module rows whose own `status` says superseded /
   withdrawn are not imported. Record sha256 and row count of each imported table in the run manifest.
   Then clean the key set:
   - REMOVE stale / withdrawn keys: every integer TSOL18/TSOL16 copy-number key (`*compatible_N*`, "best N"), every
     range ending at a GA IIx value (6.5 / 8.0), `readcn_tsol18_unit_compatible_N_all_libraries`, the three
     `readcn_oaf_round0_list__*`, the round-0 `readcn_family_dosage__*` (repoint to the new group keys
     `all_OAF_88`, `oncA_like_38`, `tier_complete_models`, `tier_modelled` with `sample_id == ACROSS_LIBRARIES`,
     `repeat_set == 'all loci'`, or drop them in favour of the read table's own keys), `readcn_gene_frac_ge1_5__*`
     -> `r2_family_dosage_classes.tsv` or the read keys, "0.051" inside any value without its interval, candidate-tier
     keys, p/q/z values, `egg_detected`, the 5-contrast activation keys, withdrawn statistics; S3-10: the E-value
     host-class keys get status "supplementary sensitivity; depends on database size; not for the main text" and are
     never quoted in the synthesis; S3-11: strict cross-species keys get "supplement only; topology by a
     hydrophobicity fallback calibrated on T. solium"; S3-17: "pre-specified" disappears from names/definitions
     (rename keys `lineage_enrichment_prespecified_*` -> `lineage_comparison_review_*` with the old name in
     `key_numbers_removed.tsv`); S3-18: `xspecies_oaf_oncosphere_enriched__egra` renamed/defined as "expressed in
     activated oncospheres".
   - ONE value per quantity: write `results/integrated/key_duplicate_quantity_audit.tsv` - every pair/group of keys
     (integrated vs module tables, and between module tables) that state the same quantity; they must agree exactly or
     one is removed; e.g. `read_h69y_noninterpretable_library` ("0 of 15", pileup reads) must give way to the canonical
     fragment count 0/13 (REPORT_C: canonical filter = fragments, base quality >= 20, MAPQ >= 0, duplicates excluded,
     supplementary alignments ignored); `genes_expression_unreliable_model` 20 vs 21 flagged genes (find which is
     right from the table and why); TSOL18 copy-number estimates (three DIFFERENT, labelled estimates - joint depth +
     Y69 fraction over five libraries 4.3 (3.6-5.2), depth-only joint 4.59 (3.59-5.87), k-mer joint over three
     Illumina libraries 5.59 (4.04-7.76) - each must exist ONCE with an exact definition: C2 delivers them in the read
     key table; do not create second copies); T. multiceps OAF read-to-assembly ratio (C2 resolves 0.95 vs 0.79).
   - ADD (read from tables / the frozen membership, never typed): `oaf_canonical_small_antigen__tsol_wbps` (33, by
     annotated architecture) and `oaf_canonical_small_antigen_excl_fragments__tsol_wbps` (29; frozen column
     `canonical_small_antigen_r2`); the gene-model evidence composition of the 42 OAF models (S-025: one key per
     `model_evidence_class_r2` value - homology_only, RNA_supported_complete, RNA_supported_partial, contradicted,
     fragment_of_gene_split_across_contigs, single_exon_not_assessable - plus "RNA-supported in whole or part");
     fragment-flag counts among the 42 (proven / probable / possible / none) and the "41-42 distinct genes" pair from
     `r2_gene_complement_statement.tsv`; freeze id and sha256 of the frozen tables; per-tag OAF / oncA-like / mixed /
     union counts from the freeze (existing keys must equal the freeze: test); the mixed-architecture verification
     counts (S1-14); the S1-15 ratios with percentiles; the S3-10 / S3-11 / S3-17 statement numbers; D. caninum keys
     (by reference from the conservation table).
   - keys parsed from prose (strict to-do of team_reproducibility.md: 6 `library_*`, 3 `integrin_pfam_*`,
     `read_l013_deletion_bp_report`) must read a table/JSON, or be dropped if no table exists (say which).
   - `key_numbers_changes.tsv` / `key_numbers_removed.tsv` must document every key that changed value, was renamed or
     removed RELATIVE TO THE COMMITTED TABLE of `db8a989` (`git show db8a989:results/integrated/key_numbers.tsv`),
     with the reason (freeze 2 / module-08 switch / round-2 result / withdrawn / renamed) - the lead quotes this
     old -> new table in the final report.
3. **The 67 requests to integration**: decide EACH explicitly and write
   `final_integration_parts/requests_to_integration_decisions.tsv` (all 67 rows of the request file + columns
   decision [done | done_differently | declined | not_applicable], what_was_done, where, reason). Apply those in your
   ownership (keys, claims, `intlib`, `05_orthology_recompute.py` note, `09_inventory_manifest.py`, template lines -
   apply the requested sentences in `synthesis_template.md` with `{{key}}` placeholders; a later agent restructures the
   synthesis into the final results brief, so keep edits local and correct rather than elegant). For requests on files
   of other modules (e.g. `results/antigen_family/SUMMARY.md` D. caninum sentence, `nomenclature_wording_rules.tsv` W3,
   the HTML "lint-compat" comment in `results/adhesome/SUMMARY.md`, the optional rename of
   `13_enrichment_prespecified.py`): make the edit if it is a small text/label edit in a module nobody else is editing
   now (modules 08, 09, 10, 13 and gene-model nomenclature tables are free; modules 06, 12, 14 are NOT), re-anchor
   the affected claims, and list each such file with the reason.
4. **Numbers lint, strict mode** (`ADHESOME_LINT_STRICT=1 python -B workflow/11_integration/11_lint_summaries.py`):
   every module SUMMARY must have registered claims and ZERO unexplained mismatches: `results/adhesome`,
   `antigen_family`, `orthology`, `expression`, `xspecies_expression`, `host_interface`, `read_based` (anchor ONLY on
   `SUMMARY.md` and the `r2_*_headlines.md`; the round-1 notes `depth_headlines.md` etc. go to `superseded_round1/`
   - drop or repoint claims C196-C213 accordingly), `structure`, `conservation`, `loci_next` (will be regenerated by
   phase B: keep its claims robust to four assemblies or mark them `pending_phase_B`), the gene-model report, and
   `results/integrated/SYNTHESIS.md`. The allow-list (`numbers_lint_allowlist.tsv`) ends empty or every remaining
   entry has a written justification that a referee would accept. The lint must also be runnable over
   `figures/legends.md` and the table renderings under `tables/` (read-only for you; the figure team re-runs it after
   their rebuild): provide the exact command and make sure it works on the current files without writing into
   `figures/` or `tables/`; report the present mismatch count there as information only.
   Because agents C2 and D are still changing read and egg values, the final strict pass is the lead's; your job is
   that the mechanism is complete and that every mismatch that remains is caused by their pending work (list them).
5. **Regeneration steps.** Merge `regenerate_steps_additions_B.tsv` and `regenerate_steps_additions_C.tsv` into
   `workflow/regenerate_steps.tsv` (and `stages.tsv` / `REGENERATE.md` where they describe the order): the gene-model
   chain runs ONCE per pass (it is also called inside module 11's `run_all.sh` - keep one call and say which);
   module 12's cheap chain incl. steps 55, 56/57/59 if delivered, 90-94; module 15 as a normal cheap row; module 17;
   module 14 step 30 and the panel steps; the module-10 relabel. Agent C2 will make `90_r2_key_numbers.py` read a frozen
   round-1 copy instead of the live `key_numbers.tsv` (then the feedback edge 11 -> 12 declared by A1 disappears:
   re-scan with `scan_stage_graph.py` at the end and keep `tests/v2/test_stage_graph.py` green either way). Agent D
   will deliver rows for module 06 later (the lead merges them). `bash workflow/regenerate_all.sh --loci-allow-pending`
   (dry run) must list every step with no unexpected refusal.
6. **Consistency checker** (`check_outputs_consistency.py`): REPORT_B proposes that the published-record tip
   identifiers `PUB_TSO45-4B_AF267124.1_cds1_d1/_d2` (keys of the tree and alignment files; the name of a published
   GenBank CDS, not a label put on TsM_001089500) are a correct use: add a narrow, documented exemption for exactly
   that identifier pattern (not for the bare label). Do not weaken any other check. Report what the default run still
   lists and who owns each remaining row (the ratchet list must be EMPTY after the lead's regeneration; anything that
   regeneration will not clear needs an action now).
7. Run the module-11 tests and `tests/v2`; report counts and every remaining failure with its owner.
