# WP2-D, phase 1 - single source of truth and reproducibility (infrastructure)

Team lead report, 12 December 2026 (13:25-17:20). Six coding agents in three waves; every claim below was re-checked by
the lead in a fresh scratch copy unless it says "agent-reported". Detailed part reports (commands, logs, complete file
lists): `reviews/round2/implementation/wp2d_parts/` - `d1_integration_clean.md`, `d1_membership_freeze.md`,
`d1_module08_switch.md`, `d1_stage_graph_regen.md`, `d2_docs_data.md`, `d2_smoke_hygiene.md`.

**No result was regenerated.** `results/integrated/key_numbers.tsv` is byte-identical to the checkpoint commit
`db8a989` (sha256 `118fe446...`). Nothing under `results/` was written by this team. The production driver is
still running; `workflow/03_search`, `workflow/04_loci`, `workflow/07_run`, `data/search`, `data/loci` are untouched
(mtime scan: 0 files; `write_search_code_manifest.py --check`: 85/85 rows, 0 differences).

## 1. State in one paragraph

Module 11 now runs from an empty output directory and its static inputs are tracked. Family membership is frozen
once (`config/frozen/`, freeze id `freeze1`) and read through one loader by modules 06, 08, 09, 11, 13 and 14; module
08 takes the OAF label from the freeze, so a regenerated module 08 equals module 11's canonical recount. The stage
table describes the real graph with a two-pass order, and `workflow/regenerate_all.sh` reruns everything from caches
and proves a fixed point. The repository has v2 top-level documents, an accession table, a deposit manifest and a
smoke test. **What is NOT done:** the outputs in `results/` are still the stale ones (by design - final phase); the
call sites of modules 10, 12, 15, 17 and the gene-model code are patches, not edits; the smoke test covers module 11
up to the key numbers but records the numbers-lint stop as its expected state; machine paths are zero only in files
this team may edit.

## 2. Blockers for the final-integration phase (none caused by this team)

| # | blocker | evidence | who |
|---|---|---|---|
| 1 | `results/loci_validation/` was moved to `results/loci/loci_validation/` at 13:26 (202 tracked files shown as deleted); no code was repointed. Module 11 cannot run in place and 9 of its tests fail. | `git status`; `regenerate_all.sh --dry-run`: "WOULD REFUSE: results/loci_validation/ not found" | whoever moved it (probably the locus team): restore (`mv results/loci/loci_validation results/loci_validation`) or repoint `intlib.LOCV` + 22 strings |
| 2 | Four registered claims (C092, C094, C096, C097) no longer match the rewritten `results/antigen_family/SUMMARY.md`; module 11 stops at step 11 (numbers lint). Steps 00-10 pass. | lead run, scratch copy of REPO, `--outdir`: exit 1 at `11_lint_summaries.py`, `anchor_missing` x4 | integration lead: update `anchor_regex` in `workflow/11_integration/summary_number_claims.tsv` |
| 3 | The gene-model tables of WP2-C disagree with each other on TsM_000085200 (work in progress); module 11 step 04 and 3 tests fail on the current tables. | default pytest: `test_audit_r1`, `test_model_plugin`, `test_schema::test_model_plugin_columns` | WP2-C |
| 4 | Production driver still running: module 11 in place and the path rewrite in the driver directories must wait. | driver PID alive, 24 h 50 min | - |

## 3. Per triage id

| id | status | what was done | evidence |
|---|---|---|---|
| **S3-01** clean-state run | done (mechanism); in-place run blocked by rows 1-2 above | `08_key_numbers.py` no longer reads its own `key_numbers_removed/changes.tsv` (computed in memory); step 12 no longer checks a file written by a later step; module-08/09 helper scripts called by steps 03b/05 no longer write into `results/adhesome|orthology` in override mode. New: `--outdir DIR` / `ADHESOME_INTEGRATED_OUT` (`outroot.py`), step `00_static_inputs.py`, `cache_inputs.sha256`, `make integration-clean`, tests `test_output_root.py`, `test_clean_state.py` (slow, opt-in). | A/B on the fixed T0 inputs (agent): new code into an empty dir vs old code in place: all 1,029 key values identical; 2 files differ (2 `source_file` cells + the manifest hash of that file); two empty-dir runs identical; file-access trace: nothing read before written, nothing written outside the output dir. Lead, fresh scratch copy of live REPO: steps 00-10 pass in 40 s; 1,029 keys, one value differs from the committed table (`label_TSO45_4B_wrong_lines__document` 1 -> 4, other teams' document edits). minimap2 resolves from env `adhesome-antigen` (2.28): real mapping +22 s, alignments equal the cache apart from the @PG line (agent-reported). |
| **S3-02** baseline out of the ignored scratch | done | `config/frozen/round0_baseline/` (the two round-0 files, `superseded_round0/`, `adhesion_families.tsv.before_integrin_merge`, README, SHA256SUMS; sha256 checked on every load). | `git check-ignore`: not ignored. Fix-is-the-point text change: `source_file` of `consistency_items_round0_distinct` and `consistency_rows_round0` now names `config/frozen/round0_baseline/consistency_issues.tsv` (values unchanged). |
| **S3-04** one membership source | mechanism done; outputs regenerated in the final phase | Freeze script `workflow/lib/freeze_membership.py` (only writer; `--check`, `--new-freeze`, `--annotation`, `--require-same-sets`), loader `workflow/lib/family_membership.py`, `config/frozen/{family_membership.tsv (634 genes, 15 tags), family_loci_membership.tsv (2,505 loci), VERSION, SHA256SUMS, README.md}`. Counting rule explicit in the table: `count_class` (OAF_only / OAF_oncA_mixed / oncA_like_only / family_associated_noFnIII), `in_OAF`, `in_oncA_like`, `in_union`. Switched to the loader, old path arguments removed: modules 06, 09, 13, 14, 08 (`51`, `run_all.sh`) and module 11 (patch applied by the lead). Module 08: `30_assign_families.py` takes the OAF label from the freeze (homology search kept only as descriptive column `onco_homology_label`); `40_/50_/51_/70_` aligned with module 11's rules. Module 14: calibrated egg rule is the default, the withdrawn TPM rule only behind `--interim-rule`. Module 13: mixed genes included once; wrong label "TSO45-4B" for TsM_001089500 replaced. | `freeze_membership.py --check`: OK freeze1. Freeze counts equal every `oaf_members__/oncA_like_unit_bearing__/oaf_oncA_mixed__/family_union__` key for 15 tags (test). Lead, fresh scratch copy: after `08_adhesome/regenerate_from_cache.sh` (68 s) the OAF label set equals the frozen set for all 15 tags (tsol_wbps 42); `summary_numbers.json` strict 168 / classical CAM 88 / OAF 42 / fn3 6 (was 167 / 89 / 40 / 7); module 11 on the regenerated tables: exactly two key values change (below); module 11's recount is an identity (8,455 genes: 0 removed, 0 added, 0 changed). Finding on the reviewer's "275-gene interim set" of module 09: it is the module-08 adhesome table, not a membership list; after regeneration module 09's adhesion set is the canonical 356 genes (agent-reported). The interim snapshot `data/orthology/membership_inputs/` has the same gene sets as the freeze (md5 differed only by 5 added columns). |
| **S3-04** tests (i)-(iii), retired labels | done as a ratchet | `workflow/repo_tools/check_outputs_consistency.py`, `tests/v2/test_outputs_consistency.py`, `tests/v2/data/known_stale_outputs.tsv` (78 rows today), `tests/v2/test_family_membership.py` (no script may read the module-10 member tables directly; allow-list of other teams' call sites). Default run fails on any NEW violation; `--strict` (used by the verify pass) requires an empty list. | Lead: checker exit 0 in default mode. Known-stale by check: membership vs freeze 15, figure data vs keys 8, pre-freeze provenance / no stamp 19, "TSO45-4B" 28, withdrawn statistics columns 7, `egg_detected` 1. Agent's scratch regeneration removed 44 of the 78; the remaining 34 belong to modules 10, 12, 17, figures, or need an owner decision. |
| **S3-03** real stage graph | done | `workflow/repo_tools/scan_stage_graph.py` -> `manifests/stage_graph_edges.tsv` (1,239 edges, 90 feedback); `workflow/stages.tsv`: columns `pass`, `feedback_inputs` appended, complete `depends_on`, new rows `10f_membership_freeze`, `15_structure`, `17_conservation`, `18_figures`, `03_search_next`, `04_loci_next` (no `16_*` exists); `run_all.sh --list/--dry-run` print pass labels; `tests/v2/test_stage_graph.py` (10 tests); `workflow/README.md` section rewritten. No restructure (ruling). | Lead: `bash workflow/run_all.sh --dry-run` exit 0, 24 stages. Fixed point: agent's end-to-end run (pass 1 322 s, pass 2 525 s, verify ~10 min): 0 files and 0 key values change in the third pass; lead confirmed the 08 -> 09 -> 11 part twice. |
| **S3-05** freeze of results, strict lint | mechanism done; the freeze itself is the final phase | `workflow/regenerate_all.sh` + `regenerate_steps.tsv` (55 rows) + `workflow/REGENERATE.md`; `--strict` / `ADHESOME_LINT_STRICT=1` in module 11's lint (exit 4 with a to-do list); `manifests/regeneration_stamp.tsv` is written by the real run. | Strict to-do today: 2 summaries without registered claims (`results/read_based/SUMMARY.md`, `results/structure/SUMMARY.md`); 5 allow-listed mismatches (C201, C202, C203, C207, C212); 10 keys parsed from prose (6 `library_*` -> readable from `manifests/library_*_stats.json`; 3 `integrin_pfam_*` need a table; `read_l013_deletion_bp_report` needs a WP2-B column). |
| **S3-29** proportionate lint standard | items 2-4 as strict mode (above); item 1 (manuscript rendered from keys) belongs to the writing stage | - | - |
| **S3-12** top-level docs | done; relocation prepared, not executed | `README.md` (v2; quotes no result), `CITATION.cff` (2.0.0 unreleased; validates against CFF 1.2.0; authors copied from the 2024 file and flagged), `ENVIRONMENTS.md` + header comments in the three legacy top-level env files, `docs/DATA_LICENCES.md`, `LICENSE-DATA.md` (proposal only), `docs/LEGACY.md`. `tests/conftest.py` no longer imports `src` at import time; `tests/v2/test_legacy_independence.py`. `workflow/repo_tools/relocate_legacy_2024.sh` (dry-run default; `--execute` stages 19 `git mv` + reference edits, never commits). SUPERSEDED banners added to 23 legacy files. | Agent: default collection identical with the legacy code moved away (scratch copy) and after the script on a scratch clone; 128 legacy tests pass from `legacy/2024`. grep + test: no v2 module and no driver script imports legacy code. **Not moved now** (triage: owner approval of the restructuring commit). Lead read the README in full: every factual statement points to a repository file; placeholders are `TODO(owner)`. |
| **S3-25** accession table | done | `workflow/repo_tools/build_public_data_accessions.py` -> `manifests/public_data_accessions.tsv` (525 rows; `--check`; `make accessions`, `make accessions-check`; test). | Lead: `--check` OK. Agent: 121/121 spot-checked rows equal their source manifests. Gaps (no manifest exists): Ensembl 116 host references and a few GenBank records used by modules 06/12; ProtT5 weights. |
| **S3-24** deposit plan + manifest | done; upload and DOIs with the owner | `workflow/repo_tools/build_deposit_manifest.py` + `deposit_blocks.tsv` -> `manifests/deposit_manifest.tsv` (4,495 rows after the lead's refresh; family BAMs, VCFs and masks, cleaned genomes, proteomes with gene maps, library flagged "upload first", gene models, `config/frozen/`, 26 cross-species quantifications, structures, smoke bundle); `docs/DEPOSIT_PLAN.md` rewritten. | Searches of the two running assemblies are "pending" rows (nothing read there); 3 files > 500 MB "hash at upload". Agent re-hashed 7 rows by hand. |
| **S3-22** tests of the rules (reduced) | done for modules 08 and 06 | 78 tests: module 08 topology/architecture classifier and family assignment (incl. mixed / oncA-only / old-homology cases, strict vs permissive), module 06 egg class rule (10-gene fixture). Copy-number estimator: WP2-B. | Rule quirks found, NOT changed (report section of `d1_module08_switch.md`): 06 `rna_levels` uses "< S" where the definition says 0 (harmless while S = 1); 06 class e1 assigned when local background was not assessable; 08: an OAF member with kinase domain + TM is classed receptor-enzyme and not strict; 08 `topo` accepts a TM helix inconsistent with a signal peptide. |
| **S3-26** minimal bundle + smoke | green in a reduced scope - **decide whether to keep** | `make smoke` (43 s): verifies 388 inputs (sha256), runs module 11 from the bundle into an empty temp dir, compares 1,029 key values and 11 outputs. Bundle 139 MB -> not in git: `data/smoke/adhesome_smoke_bundle.tar.xz` (deposit item); 416 KB of manifests in `tests/smoke/`. | Lead: `make smoke` PASS in REPO, nothing written into the tree. Fresh-clone emulation, corrupted-input and altered-expectation failures: agent-reported. **Limits:** cut from the 13:30 inputs, where the lint already stops at step 11, so that stop is recorded as the expected outcome and steps 12, the manifest and the lint are not covered until `make smoke-bundle` re-cuts it after blocker 2 is cleared; figure-data generation is not part of it (the figure code reads fixed repository paths). If it is not re-cut green at the tag, drop `tests/smoke/`, the four Makefile targets and the README paragraph. |
| **S3-23** env names / paths | partly (as triaged) | Modules 06, 13 and the import-time crash in `14/31_egg_bam_evidence.py` resolve conda prefix and env names through `config/paths.yml`; `manifests/repo_env_name_inventory.tsv`; patches for 09, 10. Machine paths: 530 lines / 115 files -> 410 / 91; guard test `test_no_new_machine_paths`. | Lead, independent grep: 0 in code/config/docs this team may edit; remaining code hits are in `workflow/12_reads` (5 scripts), `15_structure` (1), `18_figures` (10 files, growing) - patches `s323_*.patch`; the rest are documented exceptions (logs, run records, conda lock prefix lines, review records). Driver directories: 8 lines in 6 files, after the driver ends. minimap2 / pyyaml into env `adhesome`: after the driver ends (commands in section 7). |
| **S3-27** run times | partly | `wall_time`/`hardware` filled where a record exists; `regenerate_all.sh` writes wall time, threads and peak RSS per step to `manifests/regeneration_timings.tsv` on the final run. Module-10 `run_all.sh`: **not done** (dropped for time; module 10 stays "no single command"). | - |
| **S3-28** no sentence without a command | done for our files | `manifests/unscripted_statements.tsv` (26 sentences); `docs/METHODS_STATEMENTS.md` marks each analysis "not quoted in the manuscript; no recorded command"; StringTie has a recorded command (GTF headers). Module-06 README patch applied by the lead. | Waiting: `s328_08_*` (wording team), `s328_03_*`, `s328_07_*` (after the driver). |
| **S3-06** (preparation) | done | `manifests/repo_commit_candidates.tsv` relative to `db8a989` (1,403 paths, 172.8 MB at 15:50), `.gitignore` +3 rules (`results/integrated/gene_models/work/`, `*.lock`, one 30.7 MB table), `docs/COMMIT_PLAN.md` rewritten. Nothing committed or staged. | `git check-ignore` on this team's deliverables: none ignored. |

Key values that WILL change at the final regeneration because of this team's work (and only these, verified by the
lead): `oaf_class_module08__tsol_wbps` 40 -> 42 and `oaf_reconciliation_all_calls_agree` 48 -> 35 (both describe the
old module-08 discrepancy). Module 13 tables gain the mixed genes (T. multiceps OAF 70 -> 75, oncA-like 78 -> 83;
E. multilocularis 14 -> 15, 1 -> 2).

## 4. The freeze mechanism and how to cut a new freeze

- Source of truth: `config/frozen/family_membership.tsv` (genes) and `family_loci_membership.tsv` (loci), written
  only by `workflow/lib/freeze_membership.py` from the module-10 tables in `results/antigen_family/`; `VERSION`
  records the freeze id, the rule document sha256, sha256 and row counts of every source, and per-tag counts.
- Readers use only `workflow/lib/family_membership.py` (`gene_sets(tag)`, `counts`, `loci`, `freeze_id`,
  `oaf_members_frame` / `onca_like_frame`; round-0 baseline as `version="round0"`). The loader verifies SHA256SUMS
  and refuses a tampered table.
- Freeze 2 (after WP2-A, WP2-C have delivered):
  ```bash
  python -B workflow/lib/freeze_membership.py --check
  python -B workflow/lib/freeze_membership.py --new-freeze freeze2 --annotation <WP2-C fragment-flag file> [--require-same-sets]
  python -B workflow/lib/freeze_membership.py --check
  python -B -m pytest -q -p no:cacheprovider tests/v2/test_family_membership.py
  ```
  Annotation columns do not enter the hash that defines the sets. If the sets changed, see `workflow/REGENERATE.md`
  section 1 (module 06 locus list, module 15 structures, module 12 targets).

## 5. Two-pass regeneration (for the final-integration lead; full text: `workflow/REGENERATE.md`)

```bash
bash workflow/regenerate_all.sh                          # dry run: pre-checks and every step (runs nothing)
bash workflow/regenerate_all.sh --execute --pass 1       # cheap re-summaries without module-11 feedback, then module 11
bash workflow/regenerate_all.sh --execute --pass 2       # all cheap steps again incl. the feedback steps, module 11, figures
bash workflow/regenerate_all.sh --execute --pass verify  # third pass must change nothing; strict lint, strict consistency, manifests
```

- Preconditions the driver checks and refuses on: driver ended; `results/loci_validation` resolvable; freeze check;
  required patches (content check); caches present; <= 2 threads.
- Measured (agent, scratch copy, 1 thread): pass 1 5.4 min, pass 2 8.7 min, verify ~10 min. Plan 30-40 min plus the
  time to clear what the strict checks report.
- Never re-run (the driver refuses these rows): downloads, FCS-GX, UniProt queries, MMseqs2 searches (stages 03/07),
  Pfam scans, salmon / HISAT2 / read mapping / variant calling, InterProScan, DeepSig, PredGPI, **TMbed** (31 added
  members use the same fallback as module 11; a new TMbed run would make modules 08 and 11 differ), OrthoFinder,
  DIAMOND, phmmer/jackhmmer, structure prediction, module 10 itself (membership changes only through a new freeze).
- Not tested by this team: module 12 steps 10 / 12 / 13 (they write into 14 GB of read caches; WP2-B's commands are
  entered as untested rows); the figure build ran once in scratch and failed on a figures-team error (TableS25);
  step 08/53 fails today on a missing column and is listed as blocked.
- After verify: empty `tests/v2/data/known_stale_outputs.tsv` and the two allow-lists; `make accessions`,
  `make deposit-manifest`, `make smoke-bundle`; refresh `stages.tsv` run times from `regeneration_timings.tsv`.

## 6. Patches (all in `reviews/round2/implementation/wp2d_parts/patches/`; `patch -p1 -i <file>` from the repository root)

Applied by the lead (this team's modules; each dry-run-checked, then verified): `module11_membership_loader.rebased_on_d1.patch`,
`module11_after_module08_switch.patch`, `module09_20_reconciliation_count_class.patch`,
`module06_17_loci_only_without_egg_detected.patch`, `module06_17_30_content_id_not_file_time.patch`,
`module13_10_summary_mixed_counted_twice.patch`, `s328_06_expression_unscripted_statements.patch`.
Do not apply `module11_membership_loader.patch` (superseded by the rebased one).

Waiting for their owners (all pass `patch --dry-run -p1` as of their creation; dry-run and syntax-checked only, not executed):

| patch | owner | what |
|---|---|---|
| `gene_models_membership_loader.patch` | WP2-C | gene-model code reads membership through the loader (does not cover the newer `e13_r2_grade.py`) |
| `module12_membership_loader.patch` | WP2-B | locus list and oncA-like list from the frozen tables |
| `module15_membership_loader.patch` | WP2-A | `02_select_sets.py` |
| `module10_tso45_labels.patch` | WP2-A | removes the label "TSO45-4B" from gene / locus names in three scripts |
| `s323_abs_paths_module{12,15,17,18}.patch`, `s323_abs_paths_module10_docs.patch`, `s323_abs_paths_results_loci_validation_doc.patch` | WP2-B, WP2-A, stage 17, figures, locus team | machine paths |
| `s323_module09_env_names.patch`, `s323_module10_env_names.patch` | wording team / WP2-A | env names through `config/paths.yml` |
| `s328_08_adhesome_unscripted_statements.patch` | wording team | README sentences without a command |
| `s328_03_search_unscripted_statements.patch`, `s328_07_run_unscripted_statements.patch` | lead, **after the driver ends** | same, in the protected directories |

No patch exists yet for: `workflow/11_integration/gene_models/e13_r2_grade.py` and
`workflow/17_conservation/{20_conservation_definitions,21_taenia_conservation}.py` (written this round, read the
module-10 member tables directly; entered in the allow-list of `tests/v2/test_family_membership.py`).

## 7. Tests

Default `pytest` (conda env `adhesome` active), 17:15: **940 passed, 13 failed, 14 skipped** (at the start of the
phase: 538 / 16 / 4; other teams added tests in between). This team added about 150 tests (28 module 11, 16 membership, 78 rules of modules 08/06, 12 documents and accessions, 16 stage graph and consistency, the rest smoke and path guards). The 13 failures:

- 9: moved `results/loci_validation` (`test_response.py` x3, `test_schema.py` x6) - blocker 1.
- 3: WP2-C gene-model tables mid-revision (`test_audit_r1`, `test_model_plugin`, `test_schema::test_model_plugin_columns`).
- 1: this team's guard `tests/v2/test_repo_paths.py::test_no_new_machine_paths`, failing on `workflow/18_figures`
  scripts that hard-code the repository path in `sys.path.insert` (6 files at 17:00). Left failing on purpose: fix is
  `sys.path.insert(0, str(Path(__file__).resolve().parents[2]))` or `s323_abs_paths_module18.patch`.

Outside an activated conda shell collection no longer aborts; 14 module-10 tests then error because `hmmsearch` is
not on PATH (pre-existing; `s323_module10_env_names.patch`).
Opt-in: `make integration-clean` (fails until blockers 1-2 are cleared), `make smoke` (PASS), `make consistency
STRICT=1` (fails by design until the final regeneration).

## 8. Files changed

About 190 paths are new or modified in the areas below (`git status`; a few edits in the shared module directories are other teams'); the exact per-agent lists are in the six part reports. By area:

- `config/frozen/**` (new); `workflow/lib/{freeze_membership,family_membership}.py` (new), `adhesome_paths.py`, `run_stages.py`.
- `workflow/11_integration/`: `intlib.py`, `02_`, `03_`, `03b_`, `04b_`, `05_`, `07_`, `08_`, `09_`, `10_`, `11_`, `12_`, `list_keys.py`, `run_all.sh`, `README.md`; new `outroot.py`, `00_static_inputs.py`, `cache_inputs.sha256`; tests. Not touched: `join_loci.py`, `gene_models/`.
- `workflow/08_adhesome/`: `30_`, `40_`, `50_`, `51_`, `70_`, `run_all.sh`, `tests/`, new `regenerate_from_cache.sh`.
- `workflow/09_orthology/`: `screenlib.py`, `13_`, `20_`, `21_`, `22_`, `run_all.sh`, `run_round1_screens.sh`, new `regenerate_from_cache.sh`.
- `workflow/06_expression/` (`16_`, `17_`, `21_`, `29_`, `30_`, README, 4 Python + 14 shell scripts for env names, new `tests/`), `workflow/13_xspecies_expression/` (`08_`, `10_`, 2 Python + 5 shell), `workflow/14_host_interface/` (`20_`, `21_`, `30_`, `31_`, `hilib.py`, `run_all.sh`).
- `workflow/`: `stages.tsv`, `README.md`, new `regenerate_all.sh`, `regenerate_steps.tsv`, `REGENERATE.md`; `workflow/repo_tools/` (8 new tools, `commit_candidates.py`, `deposit_blocks.tsv`).
- Top level: `README.md`, `CITATION.cff`, `ENVIRONMENTS.md`, `LICENSE-DATA.md`, `Makefile`, `.gitignore`, `conftest.py`, header comments of `environment.yml` / `requirements.txt` / `pyproject.toml`; `docs/` (DEPOSIT_PLAN, DATA_LICENCES, LEGACY, METHODS_STATEMENTS, REPRODUCE, COMMIT_PLAN); banners in legacy `src/ scripts/ analysis/ notebooks/`.
- `tests/v2/` (8 new test files, `data/known_stale_outputs.tsv`), `tests/smoke/**`, `tests/conftest.py`.
- `manifests/`: `public_data_accessions.tsv`, `deposit_manifest.tsv`, `unscripted_statements.tsv`, `stage_graph_edges.tsv`, `repo_*`, `search_code_manifest.tsv`.
- Git-ignored: `data/smoke/adhesome_smoke_bundle.tar.xz` (139 MB).

Edits by the lead beyond applying patches: allow-list entries in `tests/v2/test_family_membership.py`, runtime rows in
`README.md`, two status notes in `workflow/REGENERATE.md`.

## 9. Failed, deferred, unverified

- Deferred: module-10 `run_all.sh` (S3-27); item 1 of S3-29 (writing stage); environment changes and the path rewrite
  in the driver directories (after the driver ends); legacy relocation (owner).
- Unverified by the lead: fresh-clone emulation of the smoke test and its failure modes; the legacy relocation on the
  scratch clone; the full three-pass run of `regenerate_all.sh` (the lead repeated modules 08, 09, 11 and the dry
  run, not modules 06, 13, 14, 09b); module-06 scripts after the loader switch were run only inside that agent
  test, the first agent checked them by set equality; the patches for other teams were never executed; the legacy
  notebook was not executed after its banner cell was added.
- In the agent's regeneration test two deviations were made in scratch only: the four stale claims were dropped, and
  the gene-model tables of 13:30 were used instead of WP2-C's current ones.
- Open decision for the owner: which published record keeps the name "TSO45-4B" - module 11's rule says the 152-aa
  transcript is AF267119, the team brief said Q9BKD7 / AF267124; `module10_tso45_labels.patch` follows module 11.

## 10. Owner checklist before submission (in order)

1. Have `results/loci_validation` restored or module 11 repointed (blocker 1), before any commit (202 deletions).
2. After the driver ends: path rewrite in `workflow/03_search` and `07_run`
   (`python -B workflow/repo_tools/rewrite_abs_paths.py --only 'workflow/03_search/*' --only 'workflow/07_run/*' --apply --quiet --allow-driver-dirs`,
   then `write_search_code_manifest.py`); add minimap2 and pyyaml to env `adhesome`
   (`conda install -n adhesome --freeze-installed -c conda-forge -c bioconda minimap2=2.28 pyyaml=6.0.2`, dry-run
   first; then `sync_envs.py --write` and `--check`); apply the two `s328_0{3,7}` patches.
3. Have the other teams apply their patches (section 6) and the figures team remove the hard-coded paths.
4. Final-integration lead: re-anchor the four claims, cut freeze 2, run the three passes, clear the strict lists
   (`workflow/REGENERATE.md`), then `make accessions`, `make deposit-manifest`, `make smoke-bundle`.
5. Decide the "TSO45-4B" record question; decide whether the smoke test stays (S3-26).
6. Commit as in `docs/COMMIT_PLAN.md`; tag the frozen state.
7. Separate commit: `bash workflow/repo_tools/relocate_legacy_2024.sh --execute --verify`.
8. Supply and confirm: authors, affiliations, funding, acknowledgements; article citation and DOIs in `CITATION.cff`
   and `README.md`; the data licence (`LICENSE-DATA.md` is a proposal); the licence rows marked "to be confirmed" in
   `docs/DATA_LICENCES.md`; the 2025 copyright line in `LICENSE`; whether `data/reads/meta/pubmed_abstracts.txt`
   stays tracked.
9. Upload the deposit (UniProt 2026_04 library first - it cannot be re-queried after the next release), then fill
   the record DOIs.
