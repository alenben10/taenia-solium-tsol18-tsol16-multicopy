# WP2-D / d1_integration_clean — module 11 from an empty output directory (S3-01, S3-02; strict lint of S3-05 / S3-29)

Scratch (logs kept): `SCRATCH = <scratchpad>/wp2d/d1_integration_clean/` (machine path in the final message).
A/B design: copy A = T0 code run in place on T0 inputs (reference); copy B = my code, override run into an EMPTY dir;
both copies built from T0 (results of other modules hard-linked to the read-only T0 files, `results/{integrated,
adhesome,orthology}` real copies, `data/<sub>` symlinks except `data/proteomes` (real dir, the validated crosswalk a
real copy) and `data/loci` (real copy of the small files; `data/search` not linked)). File accesses traced with a
Python audit hook (`trace/sitecustomize.py`, logs `*.trace`).

## Findings (inventory of what module 11 reads from its own output tree; round-1 code, trace of a full run)

| file read | class | resolution |
|---|---|---|
| `key_numbers_removed.tsv`, `key_numbers_changes.tsv` (08, lines 968/980) | (a) self-dependency | computed in memory: `withdrawn_r0__*` values are `Deferred`, filled after `removed_and_changed()` (now returns the two tables); the step never reads its own outputs |
| `manifests/integration_outputs.tsv` (12, evidence check) | (a) forward dependency on step 9b | `LATER_STEP_OUTPUTS` in 12 (not checked there; 9b writes it in the same run); the fast test checks the producer runs after 12 |
| round-0 `key_numbers.tsv`, `consistency_issues.tsv` (08, 10; from the git-ignored `reviews/round1/reviewer3/scratch/`) | (b) static | `config/frozen/round0_baseline/` (README, SHA256SUMS; `intlib.frozen()` verifies on every load, fails loudly) |
| `superseded_round0/candidate_tier_counts.tsv` (08; README there wrongly said "nothing reads it") + the 4 other files (manifest) | (b) static | frozen home `config/frozen/round0_baseline/superseded_round0/`; step 08 reads the frozen copy; new step `00_static_inputs.py` materialises them into the output tree (copy if absent, else must be byte-identical; never rewritten) |
| `work/adhesion_families.tsv.before_integrin_merge` (manifest; in the git-ignored `work/`) | (b) static | same (frozen + materialised by step 00) |
| `gene_models/*` (04, 07, 08, 10, manifest) | (c) stage 11a | input in every mode; override mode reads `results/integrated/gene_models/` or `ADHESOME_GENE_MODELS_DIR`; sub-module not run |
| `work/crosswalk/{gb2wb,wb2gb}.tsv` (01; DIAMOND whole-proteome, never re-validated by 01) | (d) cache | override mode: always seeded, sha256-checked against tracked `workflow/11_integration/cache_inputs.sha256` (not rerun: constraint) |
| `work/crosswalk/gb_cds_vs_wbps.sam` (01), `work/assembly_map/*.sam(+query_sha256)` (join_loci) | (d) cache | recomputed in the clean run (real minimap2, see below) or seeded+checked with `--skip-mapping` |
| **hidden**: module 08 `51_comparative_effects.py` reads `<its root>/results/integrated/family_counts_by_species_canonical.tsv` and defaults to `<root>/results/integrated/work/all_species_adhesome_canonical.tsv`; module 09 `13_enrichment_prespecified.py` reads the canonical table from `<root>/results/integrated/work/` (05 never passes `--adhesome-table`) and both WRITE into `results/adhesome/`, `results/orthology/` | outside writes + cross-tree reads | override mode: 03b / 05 run byte copies of those scripts from a temporary shadow root inside DIR (`intlib.shadow_root`: their *.py copied, inputs symlinked, this run's tables linked; 51 gets an absolute `--main-prefix` inside DIR); no file outside DIR is written (trace-verified) |

Other things found: (i) `08` labelled keys by `Path.relative_to(REPO)` (crashes for an outside DIR) -> `intlib.logical`;
(ii) `join_loci.py` and `01` resolve minimap2 only via `MINIMAP2_BIN`/PATH (not `tool_minimap2`); run_all.sh now exports
`MINIMAP2_BIN` from `tool_minimap2` when unset (no patch to join_loci needed; it writes only via `intlib.OUT/WORK`);
(iii) the existing `tests/test_schema.py` writes and deletes `results/integrated/work/_schema_test_tmp.tsv` (pre-existing;
touches the directory mtime; should use tmp_path; not changed); (iv) T0 inputs were already inconsistent with T0 outputs
(WP2-A rewrote `results/antigen_family/SUMMARY.md` after the 11:33 run: step 11 fails with anchor_missing C092/C094/C096
(+C097 live)); (v) module-08/09 scripts lost `--oaf-members/--onca-like` (S3-04) and `results/loci_validation/` moved to
`results/loci/loci_validation/` after T0: the LIVE module 11 fails at 03b (and later at 07/08) until those are integrated.

## What was done

* **Override** (`outroot.py`, stdlib): `ADHESOME_INTEGRATED_OUT=DIR` / `run_all.sh --outdir DIR`; layout `DIR/` =
  results/integrated, `DIR/_outside/manifests/integration_{outputs,versions}.tsv`, `DIR/_outside/reviews/round1/
  response_*`, `DIR/_outside/data/proteomes/*.validated.tsv`; DIR refused (before creation) inside results/, manifests/,
  reviews/, data/, workflow/, config/; all recorded paths stay logical. Used by intlib (OUT, WORK, MAN_OUT, CROSSWALK_VALID,
  GENEMODELS), 03b, 05, 08, 09 (plan + manifest on logical paths), 10, 11 (defaults), 12 (`loc()`), list_keys. Unset ->
  identical code paths (verified byte-identical, below).
* `run_all.sh`: options `--skip-mapping --outdir DIR --strict` in any order; step 00 first; 11a skipped in override mode;
  tests at the end run against DIR; header comment rewritten (old "no step reads an output of a later step" removed).
* **Strict lint** (11): `--strict` / `ADHESOME_LINT_STRICT=1` (run_all `--strict` exports it): same reports, then exit 4
  with a to-do list for (i) SUMMARY.md without registered/linked claims, (ii) `linked_mismatch_known`, (iii)
  `from_report_text` keys. Default unchanged (`tests/test_lint_strict.py`, 6 tests).
* Tests: `tests/test_output_root.py` (22 fast incl. 8 parametrised refusals: override resolution, intlib in a subprocess, AST step-order check that
  fails on the round-1 `08` (negative control verified on the T0 file: flags lines 968/980), step-12 evidence and 09-plan
  producers, frozen checksum, materialise/seed), `tests/test_lint_strict.py` (6), `tests/test_clean_state.py` (slow,
  gated by `ADHESOME_RUN_SLOW=1` inside the file, skips inside an override run; `make integration-clean`).
* README "Re-run": new step 0, clean-state / override / strict / static-input inventory section; superseded_round0 text.

## Evidence (logs in SCRATCH)

* Defect reproduced: T0 code from an emptied `results/integrated` (caches + gene models kept) stops at 08
  (`FileNotFoundError ... key_numbers_removed.tsv`; `A_T0code_clean.log`).
* Reference A reproduces T0 outputs except files explained by input drift after the 11:33 run (label occurrences 64->68,
  lint, consistency C38, SYNTHESIS, manifest, response); A run twice: identical (`ref_A1`).
* Candidate B, `--outdir <empty>` (`B_run1.log`, `B_out3.log`, `B_out4.log`): steps 00-10 pass, 11 exits 1 (the upstream
  anchors above, same as A), 12 + 9b then pass; outputs vs reference A: **2 files differ**: `key_numbers.tsv` (rows
  `consistency_items_round0_distinct`, `consistency_rows_round0`: `source_file` reviews/round1/reviewer3/scratch/repo/
  results/integrated/consistency_issues.tsv -> config/frozen/round0_baseline/consistency_issues.tsv; values identical) and
  `integration_outputs.tsv` (its sha256/bytes); every other file byte-identical; all 1029 values identical. Two empty-dir
  runs identical; re-run into the same dir identical. Trace: no file outside DIR written, no output-tree file read
  before written, nothing read from the default tree except the declared cache source.
* Real mapping (`B_run2.log`, `MINIMAP2_BIN` = env adhesome-antigen minimap2 2.28-r1209, the cache's version, -t 2, nice):
  ~22 s extra (57 s vs 35 s); all 4 SAMs identical to the cache except the `@PG` line; outputs identical.
* Default mode of B in place (`B_default.log`) and from an emptied tree (`B_default_clean.log`): same 2-row difference only.
* Live code (ported), `run_all.sh --outdir SCRATCH/live_repo_out` in REPO (`live_repo_run.log`; dir deleted): exit 1 at 03b (`51_comparative_effects.py:
  error: argument cmd: invalid choice` — S3-04 interface change); nothing written in REPO (find -newer: none).
  Scratch copy of live REPO + `module11_membership_loader.rebased_on_d1.patch` + `results/loci_validation` shim (scratch
  only; `live_clean1.log`, `live_clean2.log`, `*.manual.log`): two runs into empty dirs identical, steps 00-10 pass, 11 exits 1 (4 anchors in the WP2-A SUMMARY), 12/9b pass,
  module tests in override mode 219 passed. Diff vs REPO/results/integrated (11:33): 1 value changes:
  `label_TSO45_4B_wrong_lines__document` 1 -> 4 (upstream documents), `family_counting_rule` definition (membership patch),
  2 source_file rows (mine, baseline path); files differing for upstream reasons: adhesion_enrichment_prespecified_* and
  m09_13 (module 09 S3-17 rewrite), comparative_effects.run.json (51 membership provenance), consistency_issues /
  data_dictionary (membership patch strings, C38), numbers_lint_*, SYNTHESIS (label count), response files, manifest.
* Tests module 11 in REPO: before 184 passed / 9 failed; after 212 passed / 9 failed / 1 skipped (same 9 pre-existing
  failures: `results/loci_validation/*` moved upstream; 28 new tests pass). In B (T0 inputs): 221 passed, 1 skipped.

## Strict-mode to-do list (live inputs; for the final-integration lead)

(i) summaries without registered claims: `results/read_based/SUMMARY.md`, `results/structure/SUMMARY.md`.
(ii) known mismatches (5): `results/read_based/depth_headlines.md` C201/C202 (`readcn_family_dosage__complete_models`
1.86/2.98 vs 2.08 (1.88-2.97)), C203 (2.85 vs 2.84), C207 (2.66 vs 2.65); `variants_family_headlines.md` C212 (4,585 vs
`read_l013_zero_coverage_block_bp` 4582).
(iii) keys parsed from prose (10), proposed table source: `library_accessions` 2024983, `library_self_set` 318,
`library_nr100` 1966162 -> `manifests/library_assemble_stats.json` (`main`, `self`, `nr100`); `library_c90/c70/c50`
1013880/627922/444769 -> `manifests/library_cluster_stats.json` (`"90"/"70"/"50".representatives`) (all from
`manifests/library_summary.md` now); `integrin_pfam_uniprot_entries` 20460, `_library_entries` 19848,
`_missing_from_library` 608 (from `config/adhesion_families.README.md`) -> no table exists: TODO(owner): write the
PF20805/6 UniProt query counts to a TSV (e.g. `manifests/integrin_pfam_library_check.tsv`); `read_l013_deletion_bp_report`
4,585 (from `results/read_based/variants_family_headlines.md`) -> TODO(owner WP2-B): a column with the flank-alignment
deletion size in `results/read_based/structural_family_loci.tsv`.
Plus (exit 1, not strict): anchor_missing C092, C094, C096, C097 on `results/antigen_family/SUMMARY.md` (re-anchor).

## Files in REPO

Changed: `workflow/11_integration/{intlib.py, 03b_comparative_effects.py, 05_orthology_recompute.py, 08_key_numbers.py,
09_inventory_manifest.py, 10_render_synthesis.py, 11_lint_summaries.py, 12_render_response.py, list_keys.py, run_all.sh,
README.md}` (override, clean-state fixes, strict, docs), `Makefile` (target `integration-clean` appended).
New: `workflow/11_integration/outroot.py` (override), `00_static_inputs.py` (step 00), `cache_inputs.sha256` (declared
cache checksums), `tests/test_output_root.py`, `tests/test_lint_strict.py`, `tests/test_clean_state.py`;
`config/frozen/round0_baseline/` (README.md, SHA256SUMS, key_numbers.tsv, consistency_issues.tsv,
adhesion_families.tsv.before_integrin_merge, superseded_round0/{README.md, candidate_tier_counts.tsv,
candidate_tier_sensitivity.tsv, candidate_tiers.tsv, tsol_adhesome_master.round0.tsv}; `git check-ignore`: not ignored);
`reviews/round2/implementation/wp2d_parts/patches/module11_membership_loader.rebased_on_d1.patch`; this report.
Port: live files were byte-identical to T0, the T0->B diff applied with `patch -p1` (context-checked; equivalent to local
edits), then verified byte-identical to the tested B files. Nothing under results/, manifests/, data/ written.

## For the lead / owners

1. Apply `module11_membership_loader.rebased_on_d1.patch` INSTEAD of the teammate's `module11_membership_loader.patch`
   (the original no longer applies to 03b/05 after my edits; same content, rebased; `patch --dry-run -p1` OK on REPO).
2. Module 11 must follow the move `results/loci_validation/` -> `results/loci/loci_validation/` (intlib.LOCV + 22 strings;
   not done here: not my change, contents unverified).
3. Re-anchor C092/C094/C096/C097 (`summary_number_claims.tsv`) for the new antigen-family SUMMARY; then
   `make integration-clean` is the acceptance gate (it fails now for 1-3; expected).
4. After the final run, commit `results/integrated` with the 2 new source_file strings; re-declare
   `cache_inputs.sha256` (`00_static_inputs.py --write-cache-sums`) whenever the caches are deliberately regenerated.
Unverified: the shadow-root runs of 51/13 against the NEW live versions were exercised only in the scratch live copy
(passed); minimap2 recomputation only on T0 inputs.
