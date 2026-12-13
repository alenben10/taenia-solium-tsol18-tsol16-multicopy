# REPORT A1 - module 11: locus join on the fixed rule, integration run unblocked

Agent A1, 13 Dec 2026, 05:20-05:50. No git write command. No edit under `data/search`, `data/loci`, `workflow/03_search`,
`workflow/04_loci`, `workflow/07_run`, no GPU, no process touched. Every command ran under `nice -n 10` on one thread.
Scratch: `/tmp/claude-1000/.../scratchpad/a1/` (about 190 MB; the backups of every owned file are under `backup/`).

## 0. Numbers first

| item | result |
|---|---|
| patch base sha256 | `853e15b1...35fb21f4` = expected; `patch -p1` applied cleanly; result byte-identical to the delivered copy (`0f6e4c0d...`); after the integration edits `join_loci.py` is `56edb7d6...` |
| interim module-11 run (`--outdir`, `--skip-mapping --loci-allow-pending`), real gene-model tables | stops at step 04: `WP-E tables disagree on the selected model of TsM_000085200` (agent B) |
| same run with a scratch copy of the gene-model tables in which ONLY `model_selected` of 7 rows of `family_member_table.tsv` is set to the `model_selection.tsv` value | steps 00-12 all exit 0 (36 s); module tests 211 passed / 1 failed (`test_audit_r1::test_secreted_or_gpi_matches_member_table`, 30/42 vs 28/42: gene-model tables, agent B); numbers lint 224 claims: 215 linked_ok, 0 mismatch, 9 known mismatch (EXTRA_DOCS of module 12), 0 anchor_missing |
| the 7 disagreeing units (selection = integrity != member table) | TsM_000085200, TsM_000120000, TsM_000501100, TsM_000819700, TsM_001033600, TsM_001089500, tsol_wbps:L119 (the member table holds the round-2 `r2:*` models, the other two tables do not) |
| WBPS join (fixed rule) | 5,715 loci / 3,771 clean / 1,450 high-confidence / 293 domain-confirmed / 244 set / 22 set without gene model (11 TE pass) = `assembly_summary.tsv` |
| Mexico join | 6,253 / 3,818 / 1,485 / 301 / 241 / 39 (22) = `assembly_summary.tsv` |
| master (356 adhesion genes), WBPS | with locus 344, with hc locus 318, with set locus 252, locus family agrees 243 (230 raw + 13 oncA-like FnIII group) |
| master, Mexico | 344 / 319 / 250 / 238 |
| presence in Mexico (master rows) | 389 `present [reciprocal_wga_r2]`, 1 `present_degraded`, 32 `no_wbps_locus`; tsol_hua / tsol_pun `pending_phase_B` |
| set loci in Mexico | 242 present / 2 present_degraded / 0 absent / 0 not assessable |
| `synteny_groups_OAF_in_ge2_genera_positional` | 3 -> **2** (SG023, SG129) |
| claims | 222 -> 224 (C092, C220, C222 retired; C223-C227 added; C094, C096, C097, C217-C219, C221 re-anchored) |
| stage-graph tests | 10/10 pass (were 8/10) |
| default pytest (05:45) | 948 passed / 9 failed / 15 skipped (baseline 953 / 7 / 14) - breakdown in section 6 |

## 1. Task 1 - path references back to `results/loci_validation`

* Repointed in: `workflow/stages.tsv` (04_loci_next outputs + notes), `workflow/repo_tools/scan_stage_graph.py`
  (owner entry of the moved path removed), `workflow/repo_tools/commit_candidates.py` (special case now says the
  canonical path is back), `workflow/REGENERATE.md` precondition 2, `workflow/regenerate_all.sh` (message + check now
  on `bench_boundary_tsol_wbps_bits.tsv`), `workflow/04_loci_next/schema/schema_head.md` (2 strings).
* `results/loci_next/SCHEMA.md`: regenerated with `python -B workflow/04_loci_next/schema/make_schema.py
  results/loci_next/SCHEMA.md` (reads only `results/loci_next` tables; seconds). Diff = the 2 path strings plus the
  distinct counts of `r2_key_numbers.tsv` (name 177 -> 186, definition 177 -> 182; that table grew after the last
  generation).
* Left alone as briefed: `workflow/18_figures/inputs.tsv` (still names `results/loci/loci_validation`), `docs/COMMIT_PLAN.md`.
* The 9 move-related module-11 tests (`test_schema` x6, `test_response` x3) passed after the lead's restore (my first
  run, 05:25). `test_response` x3 fail again now for a different reason (section 6).

## 2. Task 2 - patch applied, module-11 edits

Patch: `sha256sum` checked, `patch -p1 --dry-run`, `patch -p1 --no-backup-if-mismatch < results/loci_next/join_loci_r2.patch`.
Integration edits to `join_loci.py` after the patch:
* `PENDING = "pending_phase_B"`: every master cell (`LOCUS_FIELDS`, `locus_presence__<B>`), the `locus_data_status`
  text, and every summary cell of a missing assembly (incl. `locus_file`) read `pending_phase_B`; `pending_cells()`
  also keeps integer columns integer (a pending row used to turn 5715 into 5715.0); empty cells of available rows
  (positive controls of Mexico) read `not_measured`.
* `FAMILY_NAME = {"oncA_like_fn3": "oncA-like FnIII group"}`: master `locus_family__<ds>` carries the gene-level name;
  `family_agrees()` lets that group agree with a gene with `oncA_like_unit_bearing == 1` (oncA-like genes have no family
  of their own in `families`); the side table keeps raw `family_locus` and adds `family_locus_name`.
* Interim / final switch: `run_all.sh --loci-allow-pending` (default OFF) -> `join_loci.py --allow-pending`;
  `regenerate_all.sh --loci-allow-pending` (default OFF) appends it to step 11.integration. Verified: without the switch
  `join_loci.py` exits 1 `[join_loci] ERROR: tsol_hua: no results/loci_next/tsol_hua/tsol_hua.loci_final.tsv (use
  --allow-pending ...)`; the driver dry run refuses 11.integration (3 reasons: tsol_hua, tsol_pun tables, matrix columns)
  and with the switch only warns.
* Module-11 edits implied by the patch: `04_build_master.py` (placeholders = join columns, tested),
  `04b_data_dictionary.py` (sources + patterns), `08_key_numbers.py` (section 5), `10_render_synthesis.py` (`t_loci`:
  new columns, `pending_phase_B`, column "without gene model" only once the negative control exists),
  `07_consistency_checks.py` (C30 from the fixed-rule benchmark, C35 from `sensitivity_rules.tsv`; statuses unchanged),
  `09_inventory_manifest.py` (output name; `superseded_round1/`), `intlib.py` (`LOCN`; `LOCI` (data/loci) removed;
  INPUTS `loci_final_wbps`, `loci_controls`, `loci_classes`, `loci_novel_hc`, `loci_v2_evalue`, `loci_bit_effect`,
  `te_filter`, `crossasm_matrix` removed; `family_precision` -> `results/loci_next/benchmark/bench_family_precision_tsol_wbps.tsv`;
  `m09_enrich_old` -> `results/orthology/superseded/adhesion_enrichment_tests.tsv`; new `synteny_positional_r2`,
  `af_r2_keys`), `run_all.sh`, `README.md` (join_loci section rewritten with the rename table), `synthesis_template.md`
  (F9 rewritten after team_locus_layer section 6; "Pending", "Locus search", section 9, evidence table; synteny
  sentence), `response_summary_template.md`, `response_to_reviewers.src.tsv` (placeholders of R1-29, R1-30, R1-31,
  R1-32, R3-04, R3-07, R3-11 replaced), `summary_number_claims.tsv`.
* Gating (triage section 5): every key about loci WITHOUT a gene model (`loci__n_loci_novel_high_confidence__*`,
  `loci__n_loci_domain_confirmed_set_novel(_te_pass)__*`, `loci_sensitivity__*__domain_confirmed_set_without_gene_model__*`)
  is `pending_phase_B` (value and status) until `results/loci_next/negctrl/negctrl_summary.tsv` exists; then the number
  appears with status `requires_negctrl_review` (someone must still check that the control shows no false loci of that
  class). `locval_negative_control(_per_genome)` = `pending_phase_B` (the round-1 CPU / E-value lower bound is no longer
  reported). The F9 sentence on loci without a gene model renders `pending_phase_B`.
* No per-family locus count in any key, summary or text; the state names in values are code spans (`absent` is a
  forbidden word in rendered prose).
* Retired (moved, unchanged) to `results/integrated/superseded_round1/` + one-paragraph `README.md`:
  `wbps_adhesome_set_loci.tsv`, `wbps_novel_loci.tsv` (as `wbps_novel_loci.round1_production_rule.tsv`). Old locus
  columns of the in-place master / summary / keys / dictionary disappear with the lead's in-place regeneration (none of
  `adhesome_set`, `locus_domain_family`, `family_domain_status`, `seqplacement` occurs in any output of the scratch run;
  grep checked).
* Tests: `workflow/11_integration/tests/test_join_loci.py` rewritten (11 tests: switch, pending everywhere, run_all
  default off, oncA-like naming and agreement, placeholders = join columns, real join = `assembly_summary.tsv`, current
  summary (skips while in-place is round-1), SAM parser, segment parser vs `04_loci_next/loci_lib`, production root
  refused). `tests/v2/test_next_join_contract.py`: `PATCHED` -> applied file; the patch test now checks that
  `join_loci.py` is not the round-1 base and that the patch still turns the delivered base copy into the delivered
  copy; `pending` -> `J.PENDING`; family check via `FAMILY_NAME`. 49 passed, 3 skipped (no tsol_hua / tsol_pun tables).
  `tests/test_synthesis_tables.py` and `tests/test_numbers_lint.py` now read `outroot.integrated_dir()` (they read the
  in-place tree even in an `--outdir` run and failed there).

## 3. Task 3 - regeneration driver

* `regenerate_steps.tsv` 11.integration: `needs_driver_finished` yes -> **no**; caches `data/loci/tsol_wbps` ->
  `results/loci_next/{tsol_wbps,tsol_mex}/*.loci_final.tsv;data/loci_next/{tsol_wbps,tsol_mex}/RULE.json;results/loci_validation`;
  `verify_ignore` + `^superseded_round1/`; note rewritten.
* `regenerate_all.sh`: new `--loci-allow-pending`; pre-check for 11.integration: `results/loci_validation` benchmark
  table; tsol_wbps + tsol_mex tables and RULE.json always; tsol_hua, tsol_pun and the matrix columns unless the switch;
  the driver-lock refusal applies only to steps marked `needs_driver_finished` (none left among executable steps).
* `stages.tsv`: 11_integration inputs and notes; 03_search_next inputs + `feedback_inputs` `data/loci_next <-
  04_loci_next [run_post_driver.sh ...]`; 12_reads `feedback_inputs` `results/integrated/key_numbers.tsv <-
  11_integration [90_r2_key_numbers.py ...]` and pass 1 -> 1+2 (this fixed the two `test_stage_graph` failures);
  09b notes. `manifests/stage_graph_edges.tsv` re-scanned (1,295 rows; 0 undeclared / feedback_undeclared).
* Module 09 step 26 (`26_r2_host_similarity_sensitivity.py`, reads the master): **new pass-2 row**
  `510 09b.26_host_similarity_sensitivity` (env adhesome). Ran once in a scratch tree with copies of its four inputs:
  exit 0, both outputs byte-identical to the in-place files. Module 09 step 25: reached by `run_round1_screens.sh`
  (row 09b.round1_screens); module 08 step 58: reached by `08_adhesome/regenerate_from_cache.sh`; module 09 steps 10 and
  13: reached by `09_orthology/regenerate_from_cache.sh`; module 13 steps 08 and 10: own rows. No row added for modules
  12, 15, 17, 18 or the gene-model chain.
* `REGENERATE.md`: preconditions 1, 2, 4, pre-check list, troubleshooting, section 9 rows.

## 4. Task 4 - module 11 end to end

* C092 retired (`# RETIRED` comment row) -> C223 on "0 / 2,509 units of non-cestode species ..." (new key
  `unit_rule_heldout_specificity__noncestode`, nth-2). C094 -> "Predicted recall 5 % at the median rate (95 % bootstrap
  interval" (new key `unit_rule_predicted_recall_pct__hymenolepididae`, nth-1). C096 -> reflowed sentence (key
  unchanged). C097 -> "..., 2 carry OAF loci at a positionally supported site" (key unchanged, now 2).
* `synteny_groups_OAF_in_ge2_genera_positional` computed from `results/antigen_family/r2_synteny_groups_positional.tsv`
  (`n_genera_positional_OAF >= 2`): 2 (SG023, SG129) = WP2-A's key. Template sentence follows team_family_structure
  section 3 "Synteny".
* Other stoppers fixed: number words in the new template text (numbers lint exit 3); `readcn_family_dosage__*` keys
  missing because module 12 re-joined `family_dosage.tsv` (groups `all_OAF_88`, `oncA_like_38`, ...): the four keys now
  read `superseded: ...` (status `superseded`) and claims C200-C207 on `results/read_based/depth_headlines.md` carry
  `known_mismatch_not_editable` (non-failing in default mode, fails strict mode, as it should until agent C rewrites the
  note); `m09_enrich_old` repointed; response placeholders.
* Test commands: `bash workflow/11_integration/run_all.sh --skip-mapping --loci-allow-pending --outdir <scratch>/out1`
  (exit 1 at step 04, gene models) and `env ADHESOME_GENE_MODELS_DIR=<scratch>/gm bash workflow/11_integration/run_all.sh
  --skip-mapping --loci-allow-pending --outdir <scratch>/out2` (steps 00-12 exit 0; tests 211/1).

## 5. Key names (for A2 and the figure team)

Renamed (old -> new):
* `loci__n_loci_adhesome_set__<ds>` -> `loci__n_loci_domain_confirmed_set__<ds>`
* `loci__n_loci_adhesome_set_novel__<ds>` -> `loci__n_loci_domain_confirmed_set_novel__<ds>` (gated)
* `loci__master_adhesome_genes_with_adhesome_set_locus__<ds>` -> `loci__master_adhesome_genes_with_domain_confirmed_set_locus__<ds>`
* `loci_bit_rule__bits_v{0,1,2}__adhesome_set`, `loci_bit_rule__bits_v{0,1,2}__adhesome_set_count`, `..._without_gene_model`,
  `loci_bit_rule__bits_v1__high_confidence` -> `loci_sensitivity__<tag>__{loci,high_confidence,domain_confirmed_set,domain_confirmed_set_without_gene_model}__<ds>`
  (tags `bits_v1` = fixed rule, `bits_v0`, `bits_v2`, `evalue_v0`, `evalue_v2`; 80 keys; without-gene-model gated)
* `loci_adhesome_set_crossasm_present__tsol_mex`, `loci_adhesome_set_crossasm_not_assessable__{tsol_hua,tsol_pun}` -> `loci_domain_confirmed_set_crossasm__{tsol_mex,tsol_hua,tsol_pun}`
* `loci_novel_adhesome_set_te_filter_pass` -> `loci__n_loci_domain_confirmed_set_novel_te_pass__<ds>` (gated)
* `locval_family_label_precision` -> `locval_family_locus_precision` (96.3 % (155/161)) + `locval_library_vote_label_precision` (6.3 % (196/3108))
* `locval_curated_oaf_label_fn3` -> `locval_curated_oaf_library_vote_label_fn3`; `locval_curated_oaf_label_antigen_family` -> `locval_curated_oaf_family_locus_oaf`
* `locval_saturation_anchor_hsps_lost` -> `locval_saturation__tsol_wbps`, `locval_saturation__tsol_mex`
Removed: `locval_te_filter_novel_hc_pass` (production rule; its fixed-rule successor is the gated
`loci__n_loci_domain_confirmed_set_novel_te_pass__*`). All retired patterns are documented in `REMOVED` of `08_key_numbers.py`.
Added: `loci__n_loci_domain_confirmed__<ds>`, `loci__master_adhesome_genes_with_hc_locus__<ds>`,
`loci_positive_controls_recovered_high_confidence__tsol_wbps`, `locval_recall_pfam_genes_family_on_locus__{clean,hc}`,
`locval_first_exon_recall_lt90nt`, `locval_crossasm_same_isolate__tsol_wbps__vs__tsol_mex` and `__tsol_mex__vs__tsol_wbps`,
`unit_rule_heldout_specificity__{noncestode,outgroup_gene_sets,nontaeniid_cestodes}`, `unit_rule_predicted_recall_pct__{hymenolepididae,mesocestoididae}`.
Same name, new value / meaning: every `loci__*` of tsol_wbps (production 5,912 -> fixed 5,715 etc.), tsol_mex (pending
-> values), tsol_hua / tsol_pun (`pending` -> `pending_phase_B`); `loci__master_adhesome_genes_locus_family_agrees__tsol_wbps`
211 -> 243; `locval_boundaries_both_ends_within_30nt` 35.3 -> 34.6 % of 133; `locval_exon_recall_lt90nt` 56.7 % ->
47.4 % (163/344); `locval_curated_oaf_found__clean` 42/71 -> 41/71; `locval_recall_pfam_genes__hc` now hc_v1 (246/249,
same value); `locval_crossasm_genome__*` four states (Mexico `present` 5,482; `present_degraded` 24; `absent` 0;
`not_assessable` 209; Peru pending_phase_B); `locval_negative_control(_per_genome)` -> pending_phase_B;
`synteny_groups_OAF_in_ge2_genera_positional` 3 -> 2; `readcn_family_dosage__*` -> superseded.
Master columns: `locus_domain_family__<ds>` -> `locus_family__<ds>` + `locus_family_basis__<ds>`;
`locus_family_domain_status__<ds>` dropped; `locus_in_adhesome_set__<ds>` -> `locus_in_domain_confirmed_set__<ds>`;
`locus_presence_seqplacement__<B>` -> `locus_presence__<B>`.
`loci_join_summary.tsv`: `n_loci_adhesome_set(_novel)` -> `n_loci_domain_confirmed_set(_novel)`,
`n_loci_family_domain_confirmed` -> `n_loci_domain_confirmed`, new `n_loci_domain_confirmed_set_novel_te_pass`,
`rule_json`, `reported_evalue_*`; dropped `n_loci_adhesome_set_no_pfam_signature`, `adhesome_set_loci_surviving_bit_rule`.
Side file `wbps_adhesome_set_loci.tsv` -> `wbps_domain_confirmed_set_loci.tsv`.
**Figure team:** `workflow/18_figures/inputs.tsv` row `loci_join_summary` must expect `n_loci_domain_confirmed_set`
instead of `n_loci_adhesome_set` (and `results/loci_validation` instead of `results/loci/loci_validation`).

Command lines:
```bash
# INTERIM (today: tsol_hua, tsol_pun and the four-way presence matrix are phase B)
bash workflow/regenerate_all.sh --execute --pass 1 --loci-allow-pending            # via the driver
bash workflow/11_integration/run_all.sh --skip-mapping --loci-allow-pending        # module 11 alone
python -B workflow/11_integration/join_loci.py --skip-mapping --allow-pending      # the join step alone
# FINAL (after workflow/03_search_next/run_post_driver.sh: four fixed-rule tables + four-way matrix)
bash workflow/regenerate_all.sh --execute --pass 1   # then --pass 2, --pass verify; no switch
bash workflow/11_integration/run_all.sh --skip-mapping
python -B workflow/11_integration/join_loci.py --skip-mapping
```

## 6. Tests (default suite 05:45: 948 passed / 9 failed / 15 skipped)

* Fixed by me: `test_stage_graph` x2.
* Fixed by someone else meanwhile: `test_repo_paths::test_no_new_machine_paths`.
* Still failing, not mine: `test_outputs_consistency` (new rows: freeze1 provenance in two module-09 run.json, TSO45-4B in
  figures / module 10 / read r2 keys); the 3 gene-model tests (agent B); NEW `workflow/10_antigen_family/tests/test_r1_tables.py::test_family_loci_round0_part_and_r1_columns`
  (`results/antigen_family/family_loci.tsv` rewritten 05:40 by another agent).
* Failing because the in-place `results/integrated` is still the round-1 output (they compare current sources with
  in-place outputs; they pass on the scratch run, 211/212 there): `test_numbers_lint::test_template_keys_exist_and_withdrawn_only_in_sections_5_6`,
  `test_response.py` x3. They clear with the lead's in-place regeneration (which itself waits for agent B).
* Module 11 + tests/v2 (05:44): 508 passed / 8 failed (the 8 above minus the module-10 one) / 13 skipped.

## 7. Files

Owned, changed: `workflow/11_integration/{join_loci.py, 04_build_master.py, 04b_data_dictionary.py, 07_consistency_checks.py,
08_key_numbers.py, 09_inventory_manifest.py, 10_render_synthesis.py, intlib.py, run_all.sh, README.md, synthesis_template.md,
response_summary_template.md, response_to_reviewers.src.tsv, summary_number_claims.tsv}`,
`workflow/11_integration/tests/{test_join_loci.py (rewritten), test_numbers_lint.py, test_synthesis_tables.py}`,
`workflow/{stages.tsv, regenerate_all.sh, regenerate_steps.tsv, REGENERATE.md}`,
`workflow/repo_tools/{scan_stage_graph.py, commit_candidates.py}`, `tests/v2/test_next_join_contract.py`,
`workflow/04_loci_next/schema/schema_head.md`.
Owned, created / moved: `results/integrated/superseded_round1/{README.md, wbps_adhesome_set_loci.tsv,
wbps_novel_loci.round1_production_rule.tsv}` (moved from `results/integrated/`).
Outside the listed ownership (allowed by the brief or needed): `results/loci_next/SCHEMA.md` (regenerated, task 1);
`manifests/stage_graph_edges.tsv` (re-scan, task "rescan"); `REPORT_A1.md` (this file).
Not touched: `workflow/11_integration/gene_models/**`, `results/integrated/gene_models/**`, `config/frozen`,
`workflow/18_figures`, `docs/COMMIT_PLAN.md`, any module 10/12/14/15/17 file.

## 8. Not verified / open issues

1. **Agent B:** `family_member_table.tsv` disagrees with `model_selection.tsv` / `model_integrity.tsv` on 7 units (list in
   section 0), not only TsM_000085200; step 04 fails until they agree. Then `test_audit_r1` (secreted/GPI 30 vs 28)
   remains theirs.
2. **Lead:** in-place regeneration of `results/integrated` (interim with `--loci-allow-pending`) clears the 4
   stale-output test failures and removes the remaining old locus columns / keys / dictionary rows from the tracked
   outputs. Not done by me (brief).
3. **Phase B:** the final four-assembly join was NOT run (impossible today); the unannotated path and the four-way matrix
   are tested only on synthetic tables. When `negctrl_summary.tsv` appears, the gated keys carry
   `requires_negctrl_review`: someone must read the control and decide whether the sentence may be written. The claims
   C217-C219, C221, C224-C227 are anchored on the interim `results/loci_next/SUMMARY.md` (`final` step of phase B
   rewrites it; re-check the anchors then; C220/C222 to be re-registered after the control).
4. **Agent C:** `workflow/12_reads/90_r2_key_numbers.py` reads `results/integrated/key_numbers.tsv` as "round-1 values":
   after the in-place regeneration that file holds round-2 values - it should read a frozen copy; and it needs a pass-2
   row in `regenerate_steps.tsv` (12_reads is now pass 1+2 in `stages.tsv`). `depth_headlines.md` still quotes the
   round-0 dosage groups (C200-C207 known mismatch). `inputs.tsv` column / path (section 5).
5. **A2 / owner:** the locus family agreement count rises 230 -> 243 only because of the oncA-like naming rule
   (gene with an oncA-like unit agrees with a locus of the oncA-like FnIII group) - a definitional choice, documented in
   `join_loci.py` and the README. The response cells I changed (R1-29, R1-30, R1-31, R1-32, R3-04, R3-07, R3-11) only had
   their placeholders replaced; the round-1 prose around them (e.g. R1-32 "domain family ... and its confirmation
   status are joined") should be read by A2.
6. Not run: `make integration-clean` / `test_clean_state` (slow); `regenerate_all.sh --execute` (in place);
   `commit_candidates.py` (manifest not refreshed).
7. Safe-deletion candidates (mine): the scratch directory `a1/` (out1, out2, out3, gm, t26, backup; about 190 MB).
