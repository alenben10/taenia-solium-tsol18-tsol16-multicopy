# d1_membership_freeze: frozen family membership, loader and module switch (S3-04, freeze 1)

Agent: d1_membership_freeze (WP2-D, sub-team D1). Scratch: `SCRATCH/d1_membership_freeze/` (logs, diffs and run outputs are kept; the bulky scratch copy `W/` was deleted).
Status: freeze 1 has been cut, the loader and tests are done, and modules 06, 08, 09, 13 and 14 now read membership through the loader. Patches are ready for modules 10, 11, 11/gene_models, 12 and 15. No file under `results/` was written. `key_numbers.tsv` is unchanged (byte-identical to T0).

## 1. Freeze 1 (deliverable A)
* Writer: `workflow/lib/freeze_membership.py`. It is the only script that writes into `config/frozen/`. Each file is written to a temporary file and then renamed into place; VERSION is written last.
* Freeze 1 was cut on **2026-12-12T13:33:40-05:00** from the current `results/antigen_family/` tables.
* All 11 source files were identical before and after the read: same sha256 and same mtime (`SCRATCH/sources_before_freeze1.txt`, `sources_after_freeze1.txt`).
* The module-10 member tables in REPO equal T0 byte for byte. WP2-A did not change a member table while I worked.
* `--check` was run again at the end. It reported: sources unchanged, and the frozen files match SHA256SUMS.

Files in `config/frozen/`. They are not git-ignored (`git check-ignore` exit 1).

| file | content |
|---|---|
| `family_membership.tsv` (634 rows) | One row per (tag, gene_id) for 9 proteome tags.<br>Set-defining columns: `tag, gene_id, family_class, count_class, in_OAF, in_oncA_like, in_union`.<br>Then every column of `family_union_genes.tsv`: species, protein, length, architecture, unit_order, units, integrity_flags, canonical_small_antigen, named type ... and finally `freeze_id`.<br>Rows are sorted by tag order, then count_class, then gene_id. Values are copied verbatim as strings. |
| `family_loci_membership.tsv` (2,505 rows) | One row per locus of 13 assembly tags: the `locus_membership_r1.tsv` loci plus 18 self-map supplement loci.<br>Columns: tag, locus, contig, start, end, strand, count_class, in_OAF, in_oncA_like, in_union, family_class, round0_listed, r1_status, member_genes, existing_model_round0, model_source, model_start, model_end, model_exons, completeness, round-0 subfamily, contig_len, contig_edge, architecture, unit_order, named type, freeze_id.<br>`r1_status` takes these values: `round0_listed_OAF_r1`, `round0_listed_not_OAF_r1`, `r1_addition`, `r1_supplement_selfmap[_nonOAF]`, `not_listed`.<br>tsol_wbps: 88 round-1 OAF loci = 66 kept from the round-0 list + 22 additions; 5 round-0 loci are no longer OAF. |
| `VERSION` (JSON) | Freeze id, creation time, previous id, rule name, rule-document sha256.<br>For every source: sha256, rows, bytes and mtime.<br>Table sha256 and rows, per-tag gene and locus counts, and `sets_sha256` (hash of the set-defining columns only).<br>The round-0 baseline files, with their sha256. |
| `SHA256SUMS` | Covers the two tables. |
| `README.md` | What the freeze is, the counting rule in plain words, how to cut a new freeze and who may cut one. |

Built-in validation; the script fails loudly and prints every disagreement:
* duplicated genes;
* unknown classes;
* each member table must equal the OAF slice or the oncA-like slice of `family_union_genes.tsv`, cell by cell;
* the mixed genes must be in both member tables;
* `oaf_oncA_mixed_architecture.tsv` must list exactly the mixed genes;
* per-tag counts must equal all 11 count columns of `family_counts_by_species_r1.tsv`;
* locus tables: the round-0 list, additions and not-OAF tables must be consistent; every OAF locus must be accounted for;
* a source file that changes while the freeze is being read.

Counts in freeze 1 (OAF / oncA-like unit-bearing / mixed / union / noFnIII):

| tag | OAF | oncA-like | mixed | union | noFnIII |
|---|---|---|---|---|---|
| tsol_wbps | 42 | 18 | 3 | 57 | 3 |
| tsol_gb | 38 | 17 | 3 | 52 | 3 |
| tsag | 59 | 70 | 6 | 123 | 0 |
| tasi | 71 | 47 | 6 | 112 | 0 |
| tmul | 86 | 89 | 5 | 170 | 1 |
| htae | 36 | 19 | 0 | 55 | 0 |
| emul | 16 | 2 | 1 | 17 | 0 |
| egra | 23 | 13 | 0 | 36 | 0 |
| mcor | 0 | 5 | 0 | 5 | 0 |

Every other tag has 0. These equal every `oaf_members__*`, `oncA_like_unit_bearing__*`, `oaf_oncA_mixed__*` and `family_union__*` key, and `antigen_family_counts_by_species.tsv`; both are checked by tests.

Options:
* `--check`: are the sources and the rule document still at the recorded sha256, and the frozen files still equal to SHA256SUMS? Exits 1 otherwise. `--check --frozen-only` checks only the frozen files.
* `--new-freeze ID`: refuses an existing id unless `--force`. Archives the previous freeze in `history/<id>/` and records `previous_freeze_id`.
* `--reproduce --out-dir D`: re-cuts the current freeze with the same id and time. Checked: all 5 files are byte-identical.
* `--annotation FILE`, `--require-same-sets`: see section 7.

**Rule document:** `--check` hashes `workflow/10_antigen_family/docs/r1_membership.md`. Any edit to that document, including wording, makes `--check` fail. For that reason I did not patch it.

## 2. Loader (deliverable B)
Python loader: `workflow/lib/family_membership.py` (pure Python and pandas). Import it the same way as `adhesome_paths`.
* Core: `load(tag=None, version="current")`, `gene_sets(tag)`, `pairs(set_name, tags)`, `counts(tag)`, `loci(tag, include_supplement=False)`, `freeze_id()`, `provenance()`.
* Sets returned by `gene_sets(tag)`: OAF, oncA_like, mixed, OAF_only, oncA_like_only, union, family_associated_noFnIII.
* Legacy views: `oaf_members_frame()` / `onca_like_frame()`. They equal a `pd.read_csv` of the legacy files exactly (same rows, order, columns and dtypes; checked with `DataFrame.equals`).
* Named versions: `"current"` and `"round0"`. `round0` reads `data/antigen_family/round0_snapshot/results_antigen_family/` and checks those files against the sha256 recorded in VERSION; an arbitrary path raises ValueError. In round 0 no gene is in both tables, so the mixed set is empty.
* First use checks SHA256SUMS; a tampered table raises `FrozenMembershipError`.
* Test-only override: environment variable `FAMILY_MEMBERSHIP_TEST_DIR`. It prints a warning when used.

R: no R script needs membership. The README documents a `read.delim` call.

## 3. Tests (deliverable C)
`tests/v2/test_family_membership.py`: 16 tests, about 1.6 s, writes only into tmp_path. It checks:
* SHA256SUMS;
* each gene appears once, and the `in_*` and count_class columns agree with family_class;
* `sets_sha256`;
* counts against `key_numbers.tsv` (60 keys) and against `antigen_family_counts_by_species.tsv` (15 tags);
* tsol 42/18/3/57 and the 88 / 66 loci;
* the legacy views and round0;
* a toy counting rule, with a mixed gene and a noFnIII gene, through the builder and the loader;
* that validation fails on a broken toy (mixed gene missing from the oncA-like table);
* that an annotation leaves the sets unchanged;
* the loader refuses a tampered table;
* `--check` (intact, tampered, changed source);
* refusal to overwrite an existing freeze id;
* reproduction is byte-identical (skipped, with a message, once the sources change);
* a static scan: string constants in code and non-comment shell or R lines under `workflow/` must not contain `proteome_family_members.tsv`, `proteome_oncA_like.tsv`, `family_union_genes.tsv` or `membership_inputs/`, apart from the allow-list (section 6);
* module 13's label for TsM_001089500 equals module 11's `intlib.NAMED_ANTIGENS`.

In a scratch copy with all 5 patches applied and **ALLOW emptied**, all 16 pass.

## 4. Module switch (deliverable D; membership-loading code only)
* **06**
  * `16_host_decoy_compare.py`, `17_egg_evidence_classes.py` (family_membership(), loci_table(), summary_counts()) and `21_loci_models.py`: loader only. `21_loci_models.py` loses its `--union-genes` option.
  * Text in `29_summary.py` and `30_summary_md.py` now names `config/frozen/family_membership.tsv`.
* **08**
  * `comparative_lib.load_membership(version, group)` and `51_comparative_effects.py --membership current|round0`. The record of inputs (`run.json`) now holds `family_membership` (freeze id and sha256).
  * `run_all.sh`: `MEM` / `MEM0` replace `OAF_MEMBERS` / `ONCA_LIKE` and the interim path.
  * `57_panel_same_rules.py` reads the new key `family_membership` in `panel_membership.run.json`.
  * One README paragraph updated.
* **09**
  * `screenlib`: `MEMBERSHIP_R1`, `DEFAULT_OAF`, `DEFAULT_ONCA` and the ROUND0 paths are removed. In their place: `MEMBERSHIP_VERSIONS`, `DEFAULT_MEMBERSHIP`, `load_membership(version, group, tags)`, `membership_class(version)`, and `membership_inputs_record(membership=...)`, which records the freeze id and sha256.
  * Scripts 13, 20, 21 and 22 take `--membership`. `run_all.sh` and `run_round1_screens.sh` use `--membership round0` for the baseline.
  * Script 24 reads no membership; it needed no change.
* **13** `08_stage_analysis.py`:
  * `--membership` replaces `--members` / `--onca`.
  * Gene sets follow the counting rule: `OAF_all` = OAF_only + mixed, `oncA_like_all` = oncA_like_only + mixed, `family_union_all` counts each gene once. New exclusive sets: `OAF_only_all`, `oncA_like_only_all`, `OAF_oncA_mixed_all`.
  * The label for TsM_001089500 changed from "TSO45-4B" to "TSO45-4-type two-FnIII product (contig-edge model)".
* **14**
  * `hilib.membership_inputs(version)` and `membership_provenance()`. Scripts 20, 21 and 30 take `--membership`. `run_all.sh` and the README were updated.
  * **TPM default, applied.** Before this change, `30_egg_specific_table.py` used the withdrawn interim TPM rule unless `--egg-evidence` was passed. Module 11's keys use only the `*.calibrated.*` outputs, apart from the already-withdrawn key `egg_specific_interim_strict_lenient`. Changes:
    * The calibrated scale is now the default: the frozen copy `data/orthology/egg_evidence/external/*`, source `results/expression/egg_evidence_genes.tsv`, `--out-suffix .calibrated`.
    * The interim rule now needs `--interim-rule`, which writes unsuffixed files as before.
    * `run_round1_screens.sh` updated to match.
  * Verified in scratch: the default run gives tables byte-identical to the old explicit `$CAL` run, and `--interim-rule` gives tables byte-identical to the old default. No key can change.

## 5. Evidence (deliverable E; logs `SCRATCH/evidence_*.txt`, `outputs_before_after.diffq`, `runjson_diffs.txt`, `runs_before*/`, `runs_after/`)

**Gene sets.** Old reading code compared with the loader on the T0 inputs (`evidence_sets_old_vs_loader.txt`). All are IDENTICAL:
* 06: tsol OAF 42 and oncA-like 18; the 60-gene union with family_class.
* 14/20 and 14/21: 371 OAF and 280 oncA-like (all tags).
* The round-0 baseline: 294 and 225.
* 09/14-30/08-51 interim snapshot → freeze: also identical. The interim snapshot `r1_20261212T0026` has the same 371 / 280 genes and the same family_class as the freeze. Its md5 differs only because module 10 later added 5 named-type columns.

**Scripts run in a scratch copy from T0, before and after** (1 thread):
* Scripts run: 09/13 (current and round0), 09/21 (current and round0), 09/22, 14/30 (interim, round0, calibrated, calibrated+round0), 14/20, 14/21, 13/08, 08/51 (current and round0).
* Every data table is byte-identical, apart from the intended module-13 changes below. The `run.json` files differ only in provenance (`family_membership` replaces `oaf_members` / `onca_like`).
* 09/20 fails at T0 and still fails after the switch (`'canonical_member'` missing from the reconciliation table). This is a pre-existing failure, not mine.
* 06 scripts were not run: they write caches into `data/` and use BAM/minimap2. Their sets are proven identical above.

**Module 13 changes** that the final regeneration will bring (intended):
* `family_vs_baseline.tsv`:
  * tmul: OAF_all 70 → 75 (enriched / expressed 35/60 → 39/64); oncA_like_all 78 → 83.
  * emul: OAF_all 14 → 15; oncA_like_all 1 → 2.
  * New rows: `OAF_only_all`, `oncA_like_only_all`, `family_union_all` (tmul 153), and zero rows for hmic.
* The TSO45 label changes in `tsol_named_orthogroup_comembers.tsv` and `family_orthogroups_by_species.tsv`.
* `inputs_used.tsv` now records the freeze sha256.
* Module 11's check C32 ("OAF_all = OAF_member only, explained") becomes consistent with module 11; its explanatory text should be updated.

**Module 11 with my patch, in scratch.** I ran 02, 03b and 08:
* `key_numbers.tsv`: 1,029 keys; the only value change is `label_TSO45_4B_wrong_lines__code` 8 → 5. This is the intended label fix and needs the module-10 patch too.
* Changed definition text: `family_counting_rule`.
* `antigen_family_counts_by_species.tsv`, `antigen_family_reconciliation.tsv`, the gb_wbps consistency table, `comparative_effects_canonical.tsv` and the `m08_51_canonical` tables are byte-identical to T0.

**Where module 08's "55 vs 42" comes from** (`evidence_m08_55_vs_42.txt`). Module 08 does not use the module-10 unit rule at all:
* Its `taeniid_onco_antigen` label comes from its own whole-protein phmmer homology to the curated positive controls (`20_onco_antigen_homology.py` → `30_assign_families.py`, evidence `antigen_hom_strong` / `antigen_hom_weak`).
* 55 labelled = 37 freeze-OAF genes + 18 others:
  * 14 oncA_like_only genes (12 of them round-0 oncA-like, weak hits);
  * 2 family_associated_noFnIII genes (TsM_000308000, TsM_000501100; round-0 OAF; strong hits);
  * 2 genes outside the freeze (TsM_000348000, TsM_000381700; round-0 oncA-like).
* The 5 freeze-OAF genes it misses:
  * TsM_000085200 and TsM_001169900 are in its table, but only as fn3;
  * TsM_000303600, TsM_000912200 and TsM_001083500 are not in its adhesome table at all.
* The mixed genes are among the 37.
* Fix (second agent): set the label from `fm.gene_sets("tsol_wbps")["OAF"]` (and, for other tags, `fm.pairs("OAF")`), not from the homology call.
* The "275-gene interim adhesome set" of module 09 is the per-gene adhesome table, not family membership. The loader does not address it.

## 6. Call sites outside the loader, with patches (owner: other team; ALLOW list in the test)
All patches are in `reviews/round2/implementation/wp2d_parts/patches/`. Each passes `patch --dry-run -p1` from REPO and applies to T0 too. Apply with `patch -p1 -i <file>` from REPO.

* **`module11_membership_loader.patch`** (owner: d1_integration_clean). **Required before module 11 runs again**: 03b and 05 still pass `--oaf-members` / `--onca-like` to 08/51 and 09/13, which now reject them.
  * `intlib.py:204` `INPUTS["family_union"]` → `config/frozen/family_membership.tsv`, with a SHA256SUMS check in `load_family_union`.
  * `intlib.py:265-266` r0 inputs removed; `02_antigen_reconcile.py:71-72` uses `round0` from the loader instead.
  * `intlib.py:429,446,449`: text.
  * `03b_comparative_effects.py:6,45-46` and `05_orthology_recompute.py:101-102` → `--membership current`.
  * `04b_data_dictionary.py:16` and `07_consistency_checks.py:95,109,187,232,322,392`: source text.
* **`gene_models_membership_loader.patch`** (owner: WP2-C).
  * New `gmlib.family_union()`.
  * `e01_models.py:39`, `e04_features.py:266`, `e05_integrity.py:46`, `e08_member_table.py:49` use it.
  * `e08_dictionary.py:9-46` and `e09_report.py:15`: text.
* **`module12_membership_loader.patch`** (owner: WP2-B).
  * `19_depth_common.py:35` `ONCA` → `onca_frame()`, plus a new `round1_loci()`.
  * `10_targets.py:228`.
  * `39_family_common.py:33,155`.
  * `12_copy_number.py:612`: text.
  * The locus list itself (`FAMILY_LOCI` = round-0 `family_loci.tsv`, 71 loci, at `19_depth_common.py:33`, `39_family_common.py:30`, `10_targets.py:215`) should come from `fm.loci("tsol_wbps")`, which gives the 88 OAF loci and `in_oncA_like`. That re-join is S1-18 and belongs to WP2-B; it is not patched.
* **`module15_membership_loader.patch`** (owner: WP2-A). `02_select_sets.py:45`: mixed genes from the loader (same rows and order as `oaf_oncA_mixed_architecture.tsv`).
* **`module10_tso45_labels.patch`** (owner: WP2-A).
  * `fig_maps.py:27` OG003 → "TSO45-4-type".
  * `fig_maps.py:221` L094 → "TSO45-4-type two-FnIII product (mex; ...)".
  * `08_curate_tsol.py:31` Q9BKD3 → "TSO45-4(gene record AF267124)".
  * `47_phylogeny_r1_units_final.py:45,50` AF267124.1_cds1 → "TSO45-4 (AF267124 CDS)", plus its PUBTYPE entry.
  * Q9BKD7 keeps "TSO45-4B".
  * **TODO(owner):** the brief names "Q9BKD7 / AF267124" as the cDNA record that may keep the name. Module 11's e07 rule W4 says AF267124 is the gene record with the 252-aa CDS, and the 152-aa transcript is AF267119. I followed W4; please confirm.
  * Module 10 should end its run with `python -B workflow/lib/freeze_membership.py --check` (a call-site note only: there is no module-10 run_all.sh, and editing r1_membership.md would change the rule-document hash).

Locus-level readers still outside the loader (not covered by the static test; move them to `fm.loci()` at freeze 2):
* 06: `12_egg_reference.py:261`, `17_egg_evidence_classes.py:899,943`, `21_loci_models.py` (`--family-loci` / `--additions`), `29_summary.py:87`.
* 13: `08_stage_analysis.py` (LOCI / LOCI_ADD), `06_locus_counts.py:39-40`, `run_all.sh:31`.
* 12: the sites listed above.
* 11: `intlib` INPUTS `family_loci` / `locus_membership_r1`; `08_key_numbers.py:189-197,467-471`; `04_build_master.py:445-449`; `02_antigen_reconcile.py:78,157`; `gene_models/e01_models.py:90-98`; `e06_wbps_vs_curated.py:35`.
* `17_egg_evidence_classes.py:372` also reads `membership_old_vs_new.tsv` (the pre-revision comparison); left as is.
* `04_loci_next/validation/benchmark_curated.py:153` uses `family_loci.tsv` as a locus truth set, not as membership; no change needed.

## 7. How to cut freeze 2 (WP2-D final-integration lead only)
```bash
cd REPO; export OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
python -B workflow/lib/freeze_membership.py --check            # lists module-10 sources changed since freeze1
# WP2-C fragment flag (S2-03): TSV with columns tag, gene_id, fragment_flag (only new column names; genes must be frozen)
python -B workflow/lib/freeze_membership.py --new-freeze freeze2 --annotation <wp2c_fragment_flags.tsv> [--require-same-sets]
python -B workflow/lib/freeze_membership.py --check
python -B -m pytest -q -p no:cacheprovider tests/v2/test_family_membership.py
```
* Use `--require-same-sets` only when S1-08 and S1-28 have not changed membership. It refuses to write if `sets_sha256` differs from freeze 1.
* Annotation columns are appended after the module-10 columns, before `freeze_id`, and listed in `VERSION.annotation_columns`. They never enter count_class or the `in_*` columns.
* `--reproduce` of an annotated freeze needs the annotation file. Re-cut it with `--new-freeze ID --force --annotation FILE --out-dir TMP` and compare the tables.
* After freeze 2:
  1. Apply the 5 patches and empty `ALLOW` in the test.
  2. Regenerate modules 06, 08, 09, 12, 13, 14, 15 and then 11.
  3. Update module 11's C32 text, and `key_numbers` expectations for `label_TSO45_4B_wrong_lines__*`.
* Freeze 1 is archived automatically in `config/frozen/history/freeze1/`.

## 8. Files created or changed in REPO
* **Created**
  * `workflow/lib/freeze_membership.py`: the writer.
  * `workflow/lib/family_membership.py`: the loader.
  * `config/frozen/{family_membership.tsv, family_loci_membership.tsv, VERSION, SHA256SUMS, README.md}`: freeze 1.
  * `tests/v2/test_family_membership.py`.
  * 5 patches.
  * This report.
* **Changed: membership-loading code only**
  * 06: `workflow/06_expression/{16_host_decoy_compare.py, 17_egg_evidence_classes.py, 21_loci_models.py, 29_summary.py (schema text), 30_summary_md.py (text)}`.
  * 08: `workflow/08_adhesome/{comparative_lib.py, 51_comparative_effects.py, 57_panel_same_rules.py (provenance key), run_all.sh, README.md (1 paragraph)}`.
  * 09: `workflow/09_orthology/{screenlib.py, 13_enrichment_prespecified.py, 20_gene_annotation_table.py, 21_large_family_share.py, 22_family_agnostic_screen.py, run_all.sh, run_round1_screens.sh, README.md (3 places)}`.
  * 13: `workflow/13_xspecies_expression/08_stage_analysis.py`.
  * 14: `workflow/14_host_interface/{hilib.py, 20_panel_membership.py, 21_panel_tsol_genes.py, 30_egg_specific_table.py (membership + calibrated default), run_all.sh, README.md}`.
* **Concurrent edits by other teams.** The REPO-vs-T0 diff of these files also contains edits that are not mine:
  * `09_orthology/13_enrichment_prespecified.py`, its README section and test (S3-17, p-values removed);
  * the line `25_r2_large_family_share_statement.py` in `run_round1_screens.sh` (S1-15).

  Full diff of my files: `SCRATCH/repo_vs_T0_myfiles.diff`.
* No module tests or fixtures needed changes.

## 9. Tests
* Modules 06, 08, 09, 13 and 14: 109 passed before; 108 passed after. The one missing test was removed by the S3-17 team from `test_enrichment_prespecified.py`; it is not a failure.
* `tests/v2/test_family_membership.py`: 16 passed.
* Module 11 tests in the patched scratch copy: 203 passed. The 4 failures are environmental to the copy (`.gitignore` and `data/loci` absent).

## 10. Open, deferred or unverified
* Module 06 scripts were not run (they write caches into `data/`); evidence is set equality only.
* Module 12 and 15 patches were only dry-run and statically checked; their scripts were not run.
* Module 11 was run only for steps 02, 03b and 08 in scratch.
* The extra-species tables of module 10 (`extra_species_family_*`, tcra/tpis/...) are not part of the freeze; their keys stay with module 11.
* A `workflow/lib/__pycache__/family_membership.cpython-311.pyc` appeared at 13:43, written by another team's process run without `-B`. I deleted it.
