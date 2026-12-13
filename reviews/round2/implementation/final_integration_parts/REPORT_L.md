# REPORT_L - phase B repair (empty-control crash), relaunch, migration, negative control

## 0. Numbers first
* Diagnosis confirmed: `negctrl_dsh` 29 (c50) + 125 (self) HSPs -> 0 anchors -> 0 chains -> 0 loci. `hsp_to_loci.py` wrote a
  1-byte `loci.tsv` (no header) and `locus_domains.py:108` died with `EmptyDataError`. Running the chain on the empty
  control then found 4 more crash points: `validate_loci.py` (groupby-apply on 0 rows), the module-10 classifier
  (hmmsearch refuses an empty FASTA), `te_repeat_filter.py run` (same), `te_repeat_filter.py filter` (no columns).
* Phase B relaunched (`adhesome-postdriver2`, 11:15-11:24, rc 0). The 4 GPU searches were NOT re-run (4x "already
  complete (.done)"). negctrl ok (204 s), rederive skipped (marker from 07:48), crossasm ok (321 s).
* Rule identity: negctrl_rev 32/32, negctrl_dsh 32/32. `rule_manifest.py check` green. RULE.json of the 4 assemblies:
  `code_matches_fixed_rule: true`, rule id `bits63_43_supportv1_domainfamily_r2`.
* Byte identity: negctrl_rev re-run twice with the amended code (scratch view 11:07, real view 11:16). Compared with
  the 08:35 run of the old code: 142 files identical. The only differences are logs/timings, `seconds_*` lines in
  `qc.tsv`, `# Date:` lines in hmmer domtbl headers, `built_at` in `negctrl_view.json`, and RULE.json /
  rule-identity sha256 (the expected amended hashes). Every data and result table (loci, chains, validation, family,
  units, TE, exports) is byte-identical.
* Migration APPLIED 11:29 (no rollback). Real-tree tests before: 3 failed / 320 passed / 7 skipped. After: 3 / 321 / 6.
  No test that passed before fails. Backup:
  `data/search_validation/post_driver/migrate/backup/pre_migration_20261213T112843.tar.gz`.
* `final` failed once (rc 60): `make_schema.py` reported the undocumented column `negctrl_search_counts.tsv:source`.
  Fixed (see section 2) and re-run: ok (4 rows, table S, SCHEMA.md, SUMMARY.md).
* tests/v2 now: 322 passed, 2 failed, 6 skipped. Both failures belong to other teams (section 6).
  `write_search_code_manifest.py`: 98 rows, mismatches none. `--check`: 0 differences.

## 1. Negative control for the paper (`results/loci_next/negctrl/`, written by the scripts)
| control | Mb searched | HSPs c50 + self | anchors | chains | all | clean | hc | domain-confirmed | dc set | dc set + TE pass |
|---|---|---|---|---|---|---|---|---|---|---|
| reversed (`negctrl_rev`) | 10.020689 | 1,494 + 93 | 48 | 48 | 10 | 3 | 0 | 0 | 0 | 0 |
| dinucleotide-shuffled (`negctrl_dsh`) | 10.020689 | 29 + 125 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 |
| combined | 20.041378 | - | - | - | 10 | 3 | 0 | 0 | 0 | 0 |

The bound to quote is the one-sided 95 % exact Poisson upper bound (chi2(0.95; 2n+2)/2). I recomputed every value
below independently with scipy. Values are per Mb; the bracketed value is per 122.4-Mb genome (WBPS19, 122,393,951 bp).
* n = 0 (each class with 0 loci): one control 0.299/Mb [36.6]; combined 0.1495/Mb [18.3].
* reversed all (n = 10): 1.693/Mb [207.2]; reversed clean (n = 3): 0.774/Mb [94.7].
* combined all: 0.846/Mb [103.6]; combined clean: 0.387/Mb [47.35].
* Point rates: reversed all 0.998/Mb (122 per genome), clean 0.299/Mb (36.6 per genome).
* Key numbers: `negctrl_*` rows in `results/loci_next/r2_key_numbers.tsv`. Parameter identity of the control
  searches with production: `negctrl_params_identity.tsv`.

**Consequence for the sentence on the 22 WBPS loci without a gene model.** These are the high-confidence
domain-confirmed loci (dc set): 10 Pfam-route plus 12 unit-route (6 OAF + 6 oncA-like). I re-counted them from
`tsol_wbps.loci_final.tsv`. Neither control produced a false locus in this class (0 in 20.04 Mb). However, the 95 %
upper bound is 18.3 false loci per genome (pooled) or 36.6 (one control). Both bounds are of the same order as the
observed 22 (11 after the TE filter). The control is therefore consistent with these loci being real, but it cannot
show that they are real or bound how many are false below the observed count. The limit is the 10-Mb sample size,
not an observed rate.
* Permissible wording: "no false high-confidence or domain-confirmed locus arose in 20.0 Mb of reversed or
  dinucleotide-shuffled sequence (one-sided 95 % upper bound 18.3 per genome)".
* Not permissible: "the negative control validates the 22", or any wording that implies a false-positive rate below
  the bound.

## 2. Files changed
`workflow/04_loci_next/` (rule files; amendment 3):
* `hsp_to_loci.py`: zero loci (v2 output only; legacy output unchanged) gives header-only `loci.tsv` (constant
  `LEGACY_LOCUS_COLS` + `LL.V2_LOCUS_COLS`), empty `.bed`, `.gff3` with its version line, header-only summaries, and
  a `summary_region` row with 0.
* `annotate_loci.py`, `validate_loci.py` (`FAM_TABLE_COLS`, distributions columns), `locus_domains.py` (no hmmsearch
  on an empty FASTA; `LOCUS_DOMAINS_COLS`): explicit columns.
* `te_repeat_filter.py`: `run` writes a comment-only domtbl when the flanks are empty; `filter` uses `EV_COLS`.
* `locus_family.py`: new `empty-units` subcommand. It writes the classifier's own zero-unit schema header-only. It
  refuses unless the locus table is header-only and the FASTA holds no sequence.
* `rederive_fixed_rule.sh`: calls `empty-units` only when the locus FASTA holds no `>` line. Otherwise it runs the
  classifier with the same command line as before.

`workflow/04_loci_next/` (not rule files):
* `negctrl_fixed_rule.sh`: removes the control's own dirs inside the view before each run (markers key on the command
  line, so stale or pre-amendment outputs would otherwise be reused).
* `negctrl_r2_summary.py`: `portable()`, so no machine path is written in the README or `source`.
* `schema/schema_meanings.py`: meaning for the `source` column.
* `fixed_rule.json` (amendments 4-10 = 7 files, one reason), `FIXED_RULE.md` (section 6 item 3), `MIGRATION.md`
  (2 table notes), `migration_staging/STAGING_MANIFEST.tsv` (new_sha256 of rows 16, 17, 20, 21; nothing else).

`workflow/03_search_next/search_params_check.py`: `portable()` applied at write time only; comparisons still use raw
values. `results/loci_next/search_params_check.tsv` was regenerated: identical up to the paths, 0 machine paths,
72/72 identical.

`tests/v2/test_next_empty_loci.py` (new, 8 tests, all pass):
* (a) empty hit table and (b) HSPs without any anchor, in bits and E-value mode, run through hsp_to_loci,
  annotate_loci, validate_loci, locus_family empty-units/assign and te filter. Each output must have the same header
  as a non-empty synthetic run.
* The unit placeholder schema must equal the classifier's real zero-unit header.
* Failed inputs must still fail: a 0-byte hit table, a truncated loci table, a missing FASTA, loci present, and a
  FASTA with sequences.
* Poisson bound for n = 0: 2.996.

Regenerated by the pipeline: `results/loci_next/negctrl/*`, `crossasm/*` (4 matrices), `table_S_locus_layer.tsv`,
`SCHEMA.md`, `SUMMARY.md`, `migration_*`, and the `negctrl_*` key-number rows. I re-ran `negctrl_r2_summary.py
summarize` and `STEPS=final` by hand after the schema fix (exact pipeline commands, about 2 s each).

Applied by the migration step (not by me): the 26 files listed in `results/loci_next/migration_apply_verdict.md`
(`workflow/03_search`, `04_loci`, `07_run`, 3 test patches, support-cluster copy, `manifests/search_code_manifest.tsv`).

## 3. Four assemblies (`results/loci_next/assembly_summary.tsv`; re-counted from each loci_final)
| assembly | loci | clean | hc | domain-confirmed | dc set | no gene model: loci / hc / dc set | positive controls |
|---|---|---|---|---|---|---|---|
| tsol_wbps | 5,715 | 3,771 | 1,450 | 293 | 244 | 1,957 / 47 / 22 | 4/4 |
| tsol_mex | 6,253 | 3,818 | 1,485 | 301 | 241 | 2,731 / 128 / 39 | 4/4 |
| tsol_hua | 5,232 | 3,751 | 1,069 | 273 | 227 | not applicable (no annotation) | 4/4 |
| tsol_pun | 5,340 | 3,742 | 1,098 | 287 | 235 | not applicable (no annotation) | 4/4 |

Four-way presence (`crossasm/<ds>.locus_presence_matrix.tsv`): the only states are present / present_degraded /
not_assessable. There are **0 absent**.
* WBPS vs mex/hua/pun: present 5482/5086/5124; degraded 24/32/36; n.a. 209/597/555.
* mex vs wbps/hua/pun: present 5606/5177/5228; degraded 43/54/63; n.a. 604/1022/962.
* hua vs wbps/mex/pun: present 4966/4969/4947; degraded 17/31/25; n.a. 249/232/260.
* pun vs wbps/mex/hua: present 4976/4997/4930; degraded 47/59/28; n.a. 317/284/382.

## 4. Amendment record (fixed_rule.json -> amendments, FIXED_RULE.md section 6 item 3)
I used the same mechanism as amendment 2: `rule_manifest.py amend` with one reason (crash on a legitimate zero-locus
result, with the evidence), and no re-derivation of the 4 assemblies. Their RULE.json files are static records of
the code that produced them (`code_matches_fixed_rule: true` at writing). They remain valid because the amended
paths run only on zero loci, as the byte identity on negctrl_rev shows. The control RULE.json files show
`code_matches_fixed_rule: false` with only `assemblies_r2.tsv` as mismatch. This is by design of the view, and
rule-identity accepts it (32/32).

## 5. For the figure team
* New or changed inputs: `results/loci_next/negctrl/negctrl_summary.tsv` (control x class; quote
  `ub95_one_sided_per_genome_wbps19`), `negctrl_search_counts.tsv` (column `source` is now repo-relative),
  `crossasm/*.locus_presence_matrix.tsv` (4 assemblies).
* Canonical keys: `negctrl_combined_*_ub95_per_genome`, `negctrl_{reversed,dinuc_shuffled}_*_false_loci`,
  `*_mb_searched` in `r2_key_numbers.tsv`.
* Do not use the 08:35 partial outputs (none survive: the control dirs in the view were recomputed).

## 6. Open issues / not done
* tests/v2: the 2 remaining failures are not mine.
  * `test_repo_paths.py::test_no_new_machine_paths`: `manuscript/sections/01_introduction_refs.tsv` contains 4 machine paths.
  * `test_outputs_consistency.py::test_real_repository_has_no_new_violation`: `manifests/regeneration_stamp.tsv`
    reports that the last verify pass did not pass. This is the lead's regeneration.
* A 3rd failure occurred only inside the units: `test_next_post_driver.py::test_dry_run_writes_only_under_dryrun`. The
  unit's `MIGRATE=apply` leaks into the test's dry run, so the test sees `--mode apply`. It passes outside the unit.
* For the lead: the exception row for `results/loci_next/search_params_check.tsv` in
  `manifests/repo_abs_paths_exceptions.tsv` is now unnecessary (the file has no machine path). I did not touch it.
* Not verified:
  * `threshold_sweep.py anchor` on zero loci (not in the rederive chain, `SWEEP=0`) runs, but leaves blank counts
    instead of 0 for empty settings.
  * `export_fixed_rule.py` and `rule_manifest.py dataset` were checked only through the real dsh run, not by a unit test.
  * `locus_domains.py` and the classifier run on zero loci were exercised only on the real control (they need
    Pfam-A / hmmer).
* Not covered by tests: the unit-placeholder header equals the classifier's zero-unit schema, which differs in column
  order from its non-empty schema. This is the classifier's own behaviour.
* Safe-deletion candidates (pipeline-created): `data/search_validation/post_driver/migrate/scratch_{baseline,migrated}`
  (75 MB each).
* No remaining commands are needed. To redo the control from scratch (never again on the GPU; the searches have
  `.done`): only before a migration, because `negctrl` refuses (rc 23) after the migration rewrote
  `workflow/03_search/lib/common.sh`. The current outputs are already final.
