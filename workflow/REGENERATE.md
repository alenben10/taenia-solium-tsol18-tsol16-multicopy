# Regenerating every table, figure-data file and key number after a membership freeze

For the **final-integration lead** (review points S3-03, S3-04, S3-05, S3-27; WP2-D). Read this once, top to bottom,
before you start. Everything below is run from the repository root, conda env `adhesome` active
(`source "$(conda info --base)/etc/profile.d/conda.sh" && conda activate adhesome`), on the shared machine
(2 threads, `nice -n 10`; the driver enforces both).

What it does: after membership freeze 2 is cut, `workflow/regenerate_all.sh` re-derives, **from caches only**, every
per-gene table, count table, figure-data file and summary of modules 06, 08, 08b, 09, 09b, 12, 13, 14, then module 11
(key numbers, master table, synthesis) - in the two-pass order of `workflow/stages.tsv` - and then proves with a third
pass that the result is a fixed point. The step table is [`regenerate_steps.tsv`](regenerate_steps.tsv)
(`bash workflow/regenerate_all.sh --list`). Background: [`README.md`](README.md) section "Stages"
(the scanned stage graph, `manifests/stage_graph_edges.tsv`).

## 0. Preconditions (all must hold; the driver checks those it can and refuses to start otherwise)

1. **Fixed-rule locus tables exist (module 11 no longer waits for the production search).** Since 2026-12-13
   `join_loci.py` reads ONLY the fixed-rule tables of `results/loci_next/<ds>/<ds>.loci_final.tsv` (+
   `data/loci_next/<ds>/RULE.json`, `results/loci_next/crossasm/tsol_wbps.locus_presence_matrix.tsv`), never
   `data/loci`, so step `11.integration` is NOT refused while the search driver runs (`needs_driver_finished` = no).
   The driver requires the `tsol_wbps` and `tsol_mex` tables always, and all four tables plus the four-way presence
   matrix (phase B: `workflow/03_search_next/run_post_driver.sh`, after the production search) unless
   `--loci-allow-pending` is given:
   ```bash
   bash workflow/regenerate_all.sh --execute --pass 1 --loci-allow-pending   # INTERIM: tsol_hua / tsol_pun = pending_phase_B
   bash workflow/regenerate_all.sh --execute --pass 1                        # FINAL: after phase B, without the switch
   ```
   **While phase B is still running but has already written a Peruvian table** (final integration, 2026-12-13), the
   interim run holds that assembly pending explicitly: `--loci-allow-pending --loci-pending tsol_hua --loci-pending
   tsol_pun` (module 11 `run_all.sh --loci-pending DS` -> `join_loci.py --pending DS`; step 08 then gives that
   assembly's imported `hua_*` / `pun_*` keys of `results/loci_next/r2_key_numbers.tsv` the status `pending_phase_B`,
   values unchanged). The final run uses neither switch.
   The switch appends `--loci-allow-pending` to module 11's `run_all.sh` (which passes `--allow-pending` to
   `join_loci.py`); every master cell, summary cell and key of a missing assembly then reads `pending_phase_B`, and every
   statement about loci without a gene model stays `pending_phase_B` until the GPU negative control
   (`results/loci_next/negctrl/negctrl_summary.tsv`) exists. Steps still marked `needs_driver_finished` are refused while
   the driver holds its lock (`--allow-driver-running` exists ONLY for tests in a scratch copy).
2. **`results/loci_validation/` is the canonical tracked path** (it was moved to `results/loci/loci_validation/` on
   2026-12-12 13:26 and moved back by the integration lead on 2026-12-13; all code reads it there). Module 11 step 08
   reads its fixed-rule (`*_bits.tsv`) benchmark tables; the driver refuses module 11 if
   `results/loci_validation/bench_boundary_tsol_wbps_bits.tsv` does not resolve.
3. **Patches of other teams are applied** (all in `reviews/round2/implementation/wp2d_parts/patches/`; apply with
   `patch -p1 -i <file>` from the repository root after `patch --dry-run -p1 -i <file>`):
   * REQUIRED (the driver checks their content and refuses the step otherwise; `--accept-patch NAME` if an owner fixed
     it differently and you checked the step by hand):
     ALL FIVE were applied by the WP2-D lead on 12 Dec (the driver's content check confirms it: no "NOT applied"
     warning in the dry run); they are listed so that a regression is recognised:
     * `module11_membership_loader.rebased_on_d1.patch` - module 11 03b/05 pass `--membership` (already applied on
       12 Dec; do NOT apply the older `module11_membership_loader.patch`);
     * `module09_20_reconciliation_count_class.patch` - 09/20 (round-1 screens) fails on the round-1 reconciliation
       layout (`canonical_member` is gone; OAF unit-bearing = `count_class` OAF_only + OAF_oncA_mixed);
     * `module06_17_loci_only_without_egg_detected.patch` - 06/17 `--loci-only` fails because module 08's expression
       join no longer carries the withdrawn `egg_detected` column (the cell `old_egg_detected_module08_join` becomes empty).
     * `module06_17_30_content_id_not_file_time.patch` - 06/17 writes the FILE TIME of `splice_evidence/loci.tsv` into
       `egg_family_loci_vs_splice_evidence.tsv` and 06/30 quotes it in `results/expression/SUMMARY.md`: with it the
       outputs change on every run (found by the verify pass); the patch writes a content id (sha256) instead;
     * `module13_10_summary_mixed_counted_twice.patch` - since the membership switch `OAF_all` of module 13 already
       includes the mixed genes; without the patch `results/xspecies_expression/SUMMARY.md` adds them a second time
       (tmul "43/68" instead of 39/64, emul "13/15" instead of 12/14) and module 11's numbers lint fails on claims
       C166-C168, C170, C171.
   * ADVISED (reported by the driver as warnings): `module11_after_module08_switch.patch` (module 11's recount becomes an
     identity check of the switched module 08; ALREADY APPLIED on 12 Dec by the WP2-D lead - verified on pre-switch
     and post-switch tables, no key value changes), `module10_tso45_labels.patch`, `module12_membership_loader.patch`,
     `module15_membership_loader.patch`, `gene_models_membership_loader.patch`,
     `s328_06_expression_unscripted_statements.patch`, `s328_08_adhesome_unscripted_statements.patch`; and, only after
     the driver has ended, `s328_03_search_unscripted_statements.patch`, `s328_07_run_unscripted_statements.patch`.
4. **Numbers-lint claims are re-anchored** (done 2026-12-13, A1): C094, C096, C097 re-anchored to WP2-A's rewritten
   `results/antigen_family/SUMMARY.md`; C092 retired (true by construction) and replaced by C223 (held-out
   specificity); the locus claims C217-C219, C221 moved from the production-rule `results/loci/wbps_validation.md` to
   `results/loci_next/SUMMARY.md` (C220, C222: loci without a gene model, retired until the negative control has run);
   C224-C227 added. Retired rows stay in the file as `# RETIRED` comment lines. Check with
   `python -B workflow/11_integration/11_lint_summaries.py` after a module-11 run.
5. **The other teams have delivered** (WP2-A S1-08/S1-28 membership work, WP2-C fragment flags S2-03, WP2-B S1-18
   locus re-join of module 12) - nothing that changes membership may arrive after freeze 2.
6. **Caches are on disk** (never recomputed; the driver refuses a step whose `caches` are missing): InterProScan,
   DeepSig, PredGPI, TMbed, compleasm, phmmer (module 08); OrthoFinder, DIAMOND, CAFE5, antigen searches (09); salmon,
   HISAT2 junction tables, egg-calibration fragments, host-decoy quantifications (`data/rnaseq/{salmon,hisat2,
   egg_calibration,host_decoy}`; keep `data/rnaseq/fastq`, `index`, `screen` until the passes are done); per-base depth
   arrays (`data/reads/depth`); cross-species HISAT2 BAMs (`data/xspecies_expression`); module 11's DIAMOND and minimap2
   caches (`results/integrated/work/`, sha256 in `workflow/11_integration/cache_inputs.sha256`).

## 1. Cut freeze 2

```bash
python -B workflow/lib/freeze_membership.py --check            # lists module-10 sources changed since freeze1 (exit 1 if any)
python -B workflow/lib/freeze_membership.py --new-freeze freeze2 --annotation <wp2c_fragment_flags.tsv> [--require-same-sets]
python -B workflow/lib/freeze_membership.py --check            # must print OK freeze2
python -B -m pytest -q -p no:cacheprovider tests/v2/test_family_membership.py
```

* `--require-same-sets` refuses to write if the gene / locus sets differ from freeze 1 (use it when S1-08 and S1-28
  did not change membership). If the sets DID change: (a) re-run `06.21_loci_models` first and, if the 06 locus list
  changed, the restricted HISAT2 pass 2 of module 06 (`workflow/06_expression/25_hisat2_pass2.sh`, resumable) before
  pass 1; (b) module 15 needs ESMFold models of new units (step `15.select_compare_verdict`, WP2-A, GPU);
  (c) module 12's targets follow `fm.loci()` only after WP2-B's re-join; (d) expect the key numbers of section 9 to
  move further - every changed key must be explained in the integration report.
* Details of the freeze writer, the annotation file format and the archive of freeze 1: `config/frozen/README.md`,
  `reviews/round2/implementation/wp2d_parts/d1_membership_freeze.md` section 7.

## 2-4. Run the passes

```bash
bash workflow/regenerate_all.sh                        # dry run: pre-checks, every step of every pass, what would be refused
bash workflow/regenerate_all.sh --execute --pass 1     # PRE checks -> pass-1 steps (no stage-11 feedback) -> module 11
bash workflow/regenerate_all.sh --execute --pass 2     # every cheap step again INCLUDING the feedback steps -> module 11 -> figures
bash workflow/regenerate_all.sh --execute --pass verify  # third pass (module 11 into a temporary --outdir): must change nothing;
                                                       # then strict numbers lint, strict consistency, stage-graph re-scan,
                                                       # pytest, accessions, deposit manifest, commit candidates
```

Interim run of the final integration (2026-12-13, phase B still running, figure team mid-revision), each pass with
`--threads 1 --loci-allow-pending --loci-pending tsol_hua --loci-pending tsol_pun --skip 18.build_all` (the figure
build is the figure team's; never run it from here while they revise `workflow/18_figures/`).

* Each `--execute` re-runs the pre-checks (freeze check, required patches, caches, threads, driver lock for the steps
  that need it, `results/loci_validation`, the fixed-rule locus tables of `results/loci_next`) and refuses before
  anything runs (exit 5, every reason printed).
* It stops at the first failing step (exit = the step's exit code) and names the log
  (`data/regeneration/logs/<run id>/<pass>_<order>_<step>.log`). Fix, then resume with `--from <step_id>` (same pass) or
  run one step with `--only <step_id>`. `--skip <step_id>` leaves a step out (say why in the integration report).
* Records: one row per step in `manifests/regeneration_timings.tsv` (wall s, user/sys s, peak RSS, threads, exit code:
  the run-time table of the supplement, S3-27), and after every successful step of passes 1 and 2 its rows in
  `manifests/regeneration_stamp.tsv` are replaced (freeze id, sha256 of `config/frozen/family_membership.tsv`, finish
  time, sha256 of each key output). The verify pass adds the row `verify.fixed_point` (PASS / FAIL) and writes
  `data/regeneration/logs/<run id>/verify_fixed_point.txt` (every changed file, every differing key value).
* `kind` in the step table: `cheap_resummary` and `check` are run; `manual` rows are listed and run by their owner
  (the 04_loci_next gene-model benchmark - WP2-E; module 15 goes back to `manual` only if a new freeze changes the sets,
  because new units then need ESMFold models first); `blocked` = fails today, listed
  (08/53, see section 8); `expensive_never` rows are refused (section 7).
* Order inside a pass (round 2, final integration; `workflow/regenerate_steps.tsv`): pre checks (freeze, `10.relabel_tso45_check`)
  -> modules 06 (incl. agent D's 06.31 egg splice evidence on the selected models, 145, after 06.17 and before 06.30,
  09b / 14.30 and 11a) / 08 / 09 / 14 / 13 -> module 12 cheap chain (700-750: targets, copy number, genome-wide scan,
  cross library, 55 dosage, 56 p-value removal, **32 / 33 at 734 / 735** (re-derive the round-1 variant tables on the
  frozen membership after 56 rebuilt them from round-1 copies made with the old oncA-like list; final integration),
  72, 57, 55 k-mer, 58, 59, 44, 50, 52 fit, 78, 93, 94, 95, 90 keys, 91 notes lint, 92 manifest)
  -> module 15 (800, cache-only, `SOURCE_DATE_EPOCH` fixed) -> **11a gene models (860, the ONLY call of the gene-model
  chain in a pass)** -> module 17 (870 / 871 / 872, in this order; 17.21 reads 11a) -> **module 11 (900, `run_all.sh
  --skip-mapping --skip-gene-models`)**. Module 11 imports the six module key tables by reference
  (`results/{antigen_family,read_based,integrated/gene_models,conservation,loci_next,structure}/r2_key_numbers.tsv`),
  so every producing step runs before it; module 10 is not regenerated (its table is an input) and `results/loci_next`
  is written by phase B. Module 14 step 30 runs inside `09b.round1_screens` and needs freeze 2 (`sp_gpi_topology_call_r2`).
  Module 12's `90_r2_key_numbers.py` reads a frozen copy of the committed round-1 key table, so the former feedback edge
  11 -> 12 is gone. Agent D's module-06 rows (egg splice evidence on the selected models) are merged by the lead.
* Pass semantics: pass 1 = steps labelled `1+2`; pass 2 = steps labelled `1+2` and `2` (the feedback steps: 06.16,
  06.17 `--loci-only`, 06.19 activation, 08b.20, 09b round-1 screens, 14.21) - pass 2 re-runs all cheap steps because a
  feedback step can change an input of a pass-1 step (06.17 rewrites `gene_stage_summary.tsv`, read by 08's expression
  join); verify = the pass-2 steps once more with module 11 into a temporary directory.

## 5. After verify PASSED: re-base

1. **Module 08 regression:** with `module11_after_module08_switch.patch` applied, `results/integrated/work/
   recompute_regression.tsv` is an identity check (8,455/8,455); without it 8,084/8,084 rows (was 7,886).
2. **Known-stale list must be empty:** `make consistency STRICT=1` (= `check_outputs_consistency.py --strict`) passes
   only when `tests/v2/data/known_stale_outputs.tsv` has no data rows and nothing is found. The regeneration's
   `verify.consistency_strict` is the DATA-SIDE pass (`--exclude-prefix figures/ --exclude-prefix tables/`, final
   integration 2026-12-13): `figures/` and `tables/` belong to the figure team, which runs the checker without the
   switch on its own outputs (tests/v2/test_outputs_consistency.py uses the data side too). Lines about the PUBLISHED
   records UniProt Q9BKD7 / GenBank AF267124 that quote their own name 'TSO45-4B' are a correct use (same rule as
   `intlib.tso45_4b_correct_use`) unless the line names TsM_001089500 / L011. Remove the rows the
   regeneration fixed (the default run lists them as "listed but no longer found"); every remaining row needs its owner
   (column `owner`) - fix the output, or, for a documented exception, change the checker's explicit exemption list
   (`EXEMPT_FILES`), never the data.
3. **Allow-lists emptied:** `ALLOW` in `tests/v2/test_family_membership.py` (call sites now on the loader after the
   patches) and `ALLOW` in `tests/v2/test_stage_graph.py`.
4. **Refresh the scan:** `python -B workflow/repo_tools/scan_stage_graph.py` (other teams added scripts), commit
   `manifests/stage_graph_edges.tsv`; `stages.tsv` columns `wall_time` / `hardware` from `manifests/regeneration_timings.tsv`.
5. **Module 11 caches:** if a cache was deliberately regenerated, `python -B workflow/11_integration/00_static_inputs.py
   --write-cache-sums`. Commit `results/`, `manifests/`, `config/frozen/` together with the stamp.

## 6. Expected run time (shared workstation, 1-2 threads, nice 10)

Measured end to end in a fresh scratch copy of the repository on 2026-12-12 (1 thread per step, nice 10, shared
machine at load ~20; module 12's steps 10/12/13 and the figure build not included):

| pass | steps | wall time | longest steps |
|---|---|---|---|
| 1 | 18 | 5.4 min | 13.08 stage analysis 117 s, 08 fragment 69 s, module 11 58 s (incl. 11a and the module tests) |
| 2 | 24 (+2 manifest steps) | 8.7 min | 09b round-1 screens 185 s, 13.08 76 s, 08 fragment 69 s, 06.16 54 s, module 11 45 s |
| verify | pass 2 again + checks | ~10 min | as pass 2; default pytest ~100 s |

Not measured here: module 12 steps 10 (README: ~1.5 min), 12 (peak ~8.5 GB RAM), 13; `make deposit-manifest` (minutes:
re-hashes changed files); the figure build (`18.build_all`, 41 s in a scratch copy). Peak memory per step:
`manifests/regeneration_timings.tsv` (06.17 `--loci-only` ~3 GB; everything else < 1 GB). Plan about 30-40 minutes
for passes 1, 2 and verify together, plus the time to fix whatever the strict checks report.

## 7. What must NOT be re-run (and why) - `expensive_never` rows, refused by the driver

| what | why | cache the cheap steps rely on |
|---|---|---|
| downloads (genomes, annotations, proteomes, reads, UniProt, Pfam, AFDB) and FCS-GX | days of compute / network; UniProt returns only 2026_04 until the next release | `data/genomes`, `data/proteomes`, `data/library`, `data/pfam` |
| MMseqs2-GPU translated searches (stages 03/07), locus calling of the production run | ~10 h per assembly on the GPU | `data/search`, `data/loci` |
| Pfam hmmsearch of whole proteomes (05), InterProScan (08 01/04, ~5.5 h), DeepSig, PredGPI, compleasm, phmmer antigen homology (08 20) | tool runs, not membership-dependent | `results/domains`, `data/interpro`, `data/topology`, `results/adhesome/onco_antigen_homology.tsv` |
| **TMbed** (08 13) | must NOT be re-run: 31 newly added members (3 in tsol_wbps) have no TMbed cache and use the kinase-domain fallback exactly as module 11; a new run would make module 08 differ from module 11 | `data/topology/tmbed` |
| OrthoFinder, DIAMOND host similarity, antigen profile searches (phmmer / jackhmmer / hmmsearch), host k-mers, CAFE5 (09 01-09) | ~2 h + searches; membership-independent | `data/orthology`, `results/orthology/tsol_gene_orthology.tsv` |
| read mapping, salmon, HISAT2, fragment extraction, host-decoy salmon, EST fetch/alignment (06), the full step 17 (salmon screen re-mapping) and 18 (thinning simulation) | hours; 17 `--loci-only` and the summaries re-use them | `data/rnaseq/{salmon,hisat2,egg_calibration,host_decoy,est}` |
| module 10 (~45 commands, HISAT2 3-4 h) | membership changes ONLY through a new freeze | `results/antigen_family` (frozen in `config/frozen/`) |
| read mapping, mosdepth, variant calling (12 02-05, 11, 20, 31) | hours | `data/reads/{bam,depth}` |
| cross-species downloads, fastp, salmon, HISAT2 (13 lane.sh), 13/11 composition | hours, 45 GB | `data/xspecies_expression` |
| ESMFold structure prediction (15 01/03/04) | GPU | `data/structure` |
| 11a DeepSig/TMbed/PredGPI, module 11 DIAMOND crosswalk and minimap2 placements | cached; `run_all.sh` reuses them (`--skip-mapping`) | `results/integrated/gene_models/work`, `results/integrated/work` |

## 8. Troubleshooting

* **refusing: ... freeze check FAILED** - a module-10 source or `r1_membership.md` changed after the freeze: cut a new
  freeze (section 1) or restore the source. Any wording edit of the rule document also fails the check.
* **refusing: patch ... NOT applied (content check)** - apply the patch (section 0.3); if the owner fixed it
  differently, run the step by hand once, then `--accept-patch <name>`.
* **refusing: missing cache(s)** - the producing step is expensive and is never re-run here; restore the cache from
  the deposit (`docs/DEPOSIT_PLAN.md`) or ask the module owner. Do not delete `data/` caches before the passes are done.
* **refusing: production driver still running** - only steps marked `needs_driver_finished`; wait (section 0.1).
* **refusing: results/loci_validation/ not found or incomplete** - section 0.2.
* **refusing: 11.integration: fixed-rule locus table of tsol_hua / tsol_pun missing, or the presence matrix lacks
  them** - phase B has not run; for an INTERIM run add `--loci-allow-pending` (section 0.1); the final run waits for
  phase B.
* **11.integration stops at step 11 (`anchor_missing`)** - a module summary changed under a registered claim
  (section 0.4); re-anchor the claim in `workflow/11_integration/summary_number_claims.tsv`, then `--from 11.integration`. In strict mode (`verify.lint_strict`) it also fails on module summaries without registered
  claims (`results/read_based/SUMMARY.md`, `results/structure/SUMMARY.md`), on the known mismatches C201/C202/C203/C207/
  C212 and on keys parsed from prose - the to-do list is in `reviews/round2/implementation/wp2d_parts/d1_integration_clean.md`.
* **08.53_withdrawn_statistics (blocked)** - fails because `mwu_bh_q_exploratory` is gone from
  `results/integrated/comparative_stats_canonical.tsv`; it only documents the withdrawal; owner: module 08. Not run.
* **12.* fail** - module 12 is WP2-B code in flux; its steps write caches into `data/reads/targets` and
  `data/reads/depth/<run>/` (12_copy_number needs ~8.5 GB RAM). Ask WP2-B; resume with `--from`.
* **09b.round1_screens fails in its pytest block** - the module's own tests at the end of `run_round1_screens.sh`;
  read the log; the tables are already written.
* **VERIFY FAILED: not a fixed point** - `verify_fixed_point.txt` lists each changed file and key value. A file that
  changes on every run (a timestamp) belongs in the step's `verify_ignore` column, with a reason; anything else means
  pass 2 missed a dependency: run `--pass 2` again and verify again, and add the missing order to `stages.tsv` /
  `regenerate_steps.tsv`.
* **verify.consistency_strict fails** - section 5.2.
* **a step writes into a module directory you did not expect** - every step's `writes` column; the stage graph
  (`manifests/stage_graph_edges.tsv`, kind `shared_write`) lists cross-module writes (e.g. 08/57 writes section 8 of
  `results/host_interface/SUMMARY.md`).

## 9. Expected changes of key numbers

Measured in the scratch test (freeze 1; the values of freeze 2 can differ where freeze 2 changes the sets). Pass 1
changes these keys of `results/integrated/key_numbers.tsv`; pass 2 and verify change none:

| key | before | after pass 1 | cause |
|---|---|---|---|
| `oaf_class_module08__tsol_wbps` | 40 | 42 | module 08 takes the OAF label from the frozen membership (wave 2): its OAF class equals the canonical count |
| `oaf_reconciliation_all_calls_agree` | 48 | 35 | genes called by all four calls (08 label, 09 rule, 10 round 0, 10 round 1); the 08 label is now the round-1 set |
| `label_TSO45_4B_wrong_lines__code` | 8 | 6 | `module10_tso45_labels.patch` applied (two code lines relabelled) |
| `label_TSO45_4B_wrong_lines__document` | 1 | 4 | documents of other teams edited after the committed module-11 run (not the regeneration) |
| `label_TSO45_4B_wrong_lines__table_or_figure_data` | 44 | 49 | module-10 tables (WP2-A: phylogeny, fn3_units, figB data) edited after the committed module-11 run |
| `wpe_label_TSO45_4B_occurrences` (+ 4 per-class keys) | 64 | 70 | the gene-model occurrence scan of 11a over the current files (WP2-C); in the scratch test with the 12 Dec 13:30 gene-model tables |
| `summary_number_claims_total` | 222 | 224 | claims re-anchored on 2026-12-13 (section 0.4): C092, C220, C222 retired; C223-C227 added |
| locus keys (`loci__*`, `locval_*`, `loci_sensitivity__*`, ...) | production E-value rule (WBPS only) | fixed round-2 rule (WBPS + GCA_001870725.1; Peruvian assemblies and gene-model-free statements `pending_phase_B` until phase B) | round-2 locus join (`workflow/11_integration/README.md`, "join_loci.py"; renamed and retired keys in `REMOVED` of `08_key_numbers.py`) |
| `synteny_groups_OAF_in_ge2_genera_positional` | 3 | 2 | S1-28: genera counted over rows with positional evidence only (`results/antigen_family/r2_synteny_groups_positional.tsv`) |
| the whole key set (final integration, A2) | 1,029 keys (module 11 only) | about 4,100 keys: about 1,130 of module 11 + the six module key tables imported by reference (column `key_table`) | single source of truth; every key removed, renamed or changed against the committed round-1 table is listed with its reason in `results/integrated/key_numbers_removed.tsv` / `key_numbers_changes.tsv`; the round-0 comparison moved to `key_numbers_{removed,changes}_round0.tsv` |

Final integration (R, 2026-12-13; interim run, phase B pending) - measured, not expected: 4,238 keys (1,127 integrated +
3,111 imported from SEVEN module tables: module 06's `results/expression/r2_egg_splice_key_numbers.tsv` added, its columns
key / source read as name / source_file; its WBPS19-intron keys carry status `superseded_basis`); the family egg keys
(`oaf_` / `oncA_like_` / `family_union_egg_rna_evidence__*`, `wpe_oaf_integrity_pass_egg_evidence__*`,
`tso31_egg_spliced_fragments`) count on the SELECTED gene model (S-006; class counts = distinct genes, e.g.
`oaf_egg_rna_evidence__spliced_replicated_strong` 4 / 42 -> 5 / 41); `tsol18_` / `tsol16a_egg_spliced_fragments` are
superseded by `egg_tsol18_` / `egg_tsol16a_coding_plus_utr_unique_rep1/2`; new `egg_specific_calibrated_replicated_secreted_gpi`
(7, OAF 4); the read keys of the variant 'depth + allele fraction | four libraries (without GA IIx)' are renamed
`..._depth_of_four_libraries_without_GA_IIx_alleles_of_five__*` (label fix, values unchanged); the hua_* / pun_* keys of
loci_next are `pending_phase_B` (held by `--loci-pending`). Old -> new against db8a989: `results/integrated/key_numbers_changes.tsv`
/ `key_numbers_removed.tsv`.

Other expected changes (not keys): module-08 tables gain `family_count_class` / `onco_homology_label`; strict 168 /
classical CAM 88 / OAF class 42 / fn3 6 in `results/adhesome/summary_numbers.json` (was 167 / 89 / 40 / 7); module 09's
adhesion set 279 -> 356 genes, parasite-specific candidates 73 -> 79; module 13 `family_vs_baseline.tsv` gains the
rows `OAF_only_all`, `oncA_like_only_all`, `family_union_all` (tmul OAF_all 70 -> 75, 39/64 expressed enriched);
`results/integrated/work/recompute_regression.tsv` becomes an identity check (8,455/8,455 with the module-11 patch).
The consistency checker's known-stale list shrinks from 76 to about 32 entries in the scratch test; what remains
belongs to other teams (section 5.2 and the WP2-D report `reviews/round2/implementation/wp2d_parts/d1_stage_graph_regen.md`).
