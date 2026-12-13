# d1_module08_switch: module 08 takes the OAF family from the frozen membership (S3-04, part 2) and rule tests (S3-22)

Agent: d1_module08_switch (WP2-D). Scratch: `SCRATCH/d1_module08_switch/` (logs in `logs/`, comparison scripts in `check/`,
drivers in `bin/`, audit-hook tracer in `trace/`; the bulky scratch copy `W/` and the module-11 output dirs were deleted,
their key_numbers / consistency tables are kept in `logs/key_numbers/`). Nothing under `results/`, `manifests/` or `data/`
of REPO was written (checked with `find -newer` and `git status`, see section 6).

## 1. S3-04 (second half): the membership switch in module 08

**Spec followed:** `workflow/11_integration/03_recompute_adhesome.py`. Family `taeniid_onco_antigen` = OAF unit-bearing genes
(OAF_only + OAF_oncA_mixed) of the frozen membership, evidence `oaf_canonical` (rank of the old antigen_hom_strong);
oncA-like-only genes get no family label (they enter only through their own domain evidence); members without other
evidence enter the adhesome, former homology-only genes leave it; surface uses the antigen region of members (their
homology alignment, strong or weak) or the protein midpoint; the oncA-like count is a separate row `oncA_like_FnIII_group`.

**Changes (minimal local edits):**
* `30_assign_families.py`: label from `fm.gene_sets(tag)["OAF"]` (loader `workflow/lib/family_membership.py`); the phmmer
  homology (20) is kept only as the descriptive column `onco_homology_label` and, for members only, as antigen-region rows
  in `domains.tsv`; new descriptive column `family_count_class` (frozen count class); `assign_summary.json` records the
  freeze (`family_membership`). The homology route as a way to define the family is gone (no flag).
* `40_topology_classify.py`: `HIGH` = pfam_ga / ipr_other / oaf_canonical; class rule 1 accepts `oaf_canonical` (and
  `antigen_hom_strong`, the name module 11 passes for it; literal inside `arch_class`, because modules 09/11/14 import
  the function by AST); antigen region only for members, midpoint fallback; the two new columns are carried through.
  `tm_segments`, `kd_segments`, `topo`, `surf` are byte-unchanged.
* `50_comparative.py`: `oncA_like_FnIII_group` rows (from the loader) in `family_counts_by_species.tsv` and
  `comparative_stats.tsv`, as in the canonical tables; tier of derived rows fixed accordingly.
* `51_comparative_effects.py`: default per-gene table = module 08's own (was: module 11's canonical table if present;
  a feedback edge). Outputs byte-identical to the canonical-table run except the run.json input path/md5.
* `70_build_outputs.py`: evidence label `oaf_canonical` -> "OAF unit rule (module 10 round 1) only" (module-11 wording);
  `family_count_class` + `onco_homology_label` in `tsol_adhesome_genes.tsv`, `family_count_class` in the all-species table.
* `workflow/09_orthology/run_all.sh`: one line, `10_family_and_antigen.py --adhesome` (membership = module-08 table).
* `20_onco_antigen_homology.py` unchanged (its table is still read by 02 [prefilter set c], 30 [descriptive], 70
  [`onco_best_control` ...], module 11 [`module08_onco_best_control`]). The round-0 baseline runs (`--membership round0`)
  are unchanged and kept in the fragments.

## 2. Cheap paths: `workflow/08_adhesome/regenerate_from_cache.sh`, `workflow/09_orthology/regenerate_from_cache.sh`

Both check every cache first and exit 3 naming the producing step (tested: removed `onco_antigen_homology.tsv` and the
TMbed dir -> exit 3, nothing written; removed `tsol_host_similarity.tsv` -> exit 3). No output-root option (scripts derive
paths from their location; not trivial) - run in a scratch copy or in REPO by the final lead. Need env `adhesome` active.

| step (1 thread, nice 10) | s | | step | s |
|---|---|---|---|---|
| 08/30 assign families | 1.9 | | 08/60 expression join | 0.3 |
| 08/40 topology/classes | 7.4 | | 08/70 deliverables | 0.8 |
| 08/50 comparative | 5.5 | | 08/80 figures | 3.5 |
| 08/51 round0 baseline | 7.0 | | 08/82 tree figure | 0.7 |
| 08/51 current | 7.0 | | 08/90 manifest | 0.3 |
| 08/55 IPS ascertainment | 8.9 | | 09/10 --adhesome | 0.7 |
| 08/51 current (again) | 7.1 | | 09/13 current + round0 | 1.0 |
| 08/56, 08/58 | 0.4 | | 09/11 figures, 09/12 manifest | 3.8 |

Fragment wall time incl. checks: module 08 68.6 s, module 09 7.2 s. Not in the path (expensive or not reading the
per-gene table): 00-07, 10-13 (tools), 20 (phmmer), 52, 57, 51 --extra-only; 53 fails at current inputs on
`results/integrated/comparative_stats_canonical.tsv` (column `mwu_bh_q_exploratory` gone) - PRE-EXISTING, unrelated.
09/20-26 (round-1 screens) read module 11's master, not module 08's table. 09/13 gets `--adhesome-table` = module 08's
table explicitly (its default is still the canonical table because module 11's 05 checks that path).

## 3. Proof (scratch copy of live REPO: real copies of workflow config manifests results docs tests envs reviews/round1 ...;
`data/<sub>` symlinks, `data/{interpro,orthology,proteomes}` real dirs of per-file links with `adhesome_work/`,
`tsol_adhesion_membership.tsv` and the validated crosswalk as real copies; `results/loci_validation -> loci/loci_validation`)

* Pass 0 (old code, same copy): module-08 per-gene tables/figures byte-identical to REPO; REPO's 51 round0 outputs and
  `membership_changes.tsv` are stale (01:53, pre-canonical table; pre-existing) - pass 0 is the reference.
* **(b) frozen sets, per tag** (`logs/pass1_compare_canon.log`): OAF label set == `fm.gene_sets(tag)["OAF"]` for all 9
  freeze tags (tsol_wbps 42, tsol_gb 38, tsag 59, tasi 71, tmul 86, htae 36, emul 16, egra 23, mcor 0) and none elsewhere;
  architecture class OAF = same numbers; `family_count_class` oncA-like genes == frozen oncA-like ∩ table (absent by design,
  no own adhesion domain: tsol_wbps 1, tsol_gb 1, tsag 5, tasi 2, emul 1); all mixed genes present.
* `summary_numbers.json`: strict **168**, classical CAM **88**, OAF class **42**, fn3 strict primary **6** (was 167/89/40/7);
  all changed keys in `logs/pass1_vs_pass0_m08_content.log`.
* `adhesome_counts_canonical.tsv`: permissive/strict/strict_uniform/surface/surface_strict/onco class/onco label identical
  for all 15 gene sets. `family_counts_by_species.tsv` == `family_counts_by_species_canonical.tsv`: 1,770/1,770 rows, 0
  differences. `comparative_stats.tsv` == `comparative_stats_canonical.tsv` on all 28 shared columns (62 rows).
* Per-gene table vs `work/all_species_adhesome_canonical.tsv`: 8,455 = 8,455 genes; 30 of 32 shared columns identical for
  every gene. Remaining: `uniprot_acc`/`up_sp` (3,307/3,306 rows) - module 11 fills them only for tsol_wbps, through the
  validated 1:1 crosswalk; module 08 fills hosts/tsol_gb and uses the raw crosswalk (3 tsol_wbps genes differ:
  TsM_000003301, TsM_000312700, TsM_000955400). Descriptive only: `sp_call_conservative` / topology / surface
  conservative are identical for all genes. Not a membership matter; left as is.
* **(c) module 09** (`logs/pass1_compare_m09.log`): adhesion set 279 (interim "Pfam GA + antigen profile search", 54
  antigen genes) -> 356 = canonical permissive set = master `adhesome_gene` rows, families strings identical; OAF-labelled
  42 = frozen; `adhesion_family_summary.tsv` source -> `results/adhesome/tsol_adhesome_genes.tsv`, n_tsol_genes = multilabel
  count of the canonical table for every family; `candidates_parasite_specific_adhesion.tsv` 73 -> 79 genes, identical
  (gene, tier) to module 11's `parasite_specific_adhesion_canonical.tsv`. 13's tables byte-identical (run.json path only).
* **(d) module 11** (`run_all.sh --outdir DIR --skip-mapping`, 2 threads): steps 00-10 pass, stops at 11 (C092/C094/C096/
  C097 anchors, known). Regression 8,084/8,084 (was 7,886/7,886). key_numbers.tsv vs REPO: 1,029 keys, values changed:
  - `label_TSO45_4B_wrong_lines__document` 1 -> 4: other teams' documents (also in pass 0, not mine);
  - `oaf_class_module08__tsol_wbps` 40 -> 42: module-08 class now = canonical (the discrepancy item itself);
  - `oaf_reconciliation_all_calls_agree` 48 -> 35: genes called by all four of (08 label, 09 rule, 10 r0, 10 r1); the
    08 label is now the round-1 set, so agreement with the round-0/09 calls changes (discrepancy item).
  Definition/source_file changes (`family_counting_rule`, 2 round0 source paths) are pass-0 = REPO-run effects, not mine.
  **No canonical count changed.** Module-11 files changed by the switch (pass 0 -> pass 1): adhesome_counts_canonical
  (*_old columns, removed/added -> 0), all_species_adhesome_canonical (canonical columns identical after int/float format
  normalisation; 12 removed rows gone, *_old/onco_label_changed -> new), comparative_stats_canonical (call_module08 for
  the oncA-like rows; int format), antigen_family_reconciliation (called_module08_homology_label = frozen set, n_calls),
  parasite_specific_* (in_module09_list), tsol_adhesome_master (`*_module08` columns; `adjacent_same_family_neighbour` flag
  for 2 genes), consistency_issues (C03.*, C04 values), key_numbers(_changes), old_vs_new, SYNTHESIS, run.json md5s,
  recompute_regression. Logs: `logs/keydiff_*.log`, `logs/m11_pass0_vs_pass1_*.log`.
* **Fixed point (S3-03):** module-11 pass-1 output copied into the copy's `results/integrated/`, then both fragments again
  (pass 2): all module-08/09 outputs (tables, figures, manifests) byte-identical; module 11 pass 2 into an empty dir:
  every output file byte-identical to pass 1 (`logs/pass2_vs_pass1_m08_m09.log`, `logs/m11_pass1_vs_pass2_files.log`).
* **Feedback edges** (audit-hook trace of both fragments, `logs/trace_integrated_reads.tsv`): only
  `workflow/08_adhesome/51_comparative_effects.py:195` reads `results/integrated/family_counts_by_species_canonical.tsv`
  (its regression report `family_counts_v2_regression.tsv`; a check, 1,770 identical). Removed by this work: 51's default
  canonical table (old line 145) and 09/13's default (`13_enrichment_prespecified.py:131`, bypassed by `--adhesome-table`).
  Outside the cheap path: 08/53:59 (`comparative_stats_canonical.tsv`), 09/20 via `screenlib.py:66,68`
  (reconciliation, master), 09/26:37 (master).

## 4. S3-22 (reduced): rule tests (all table-driven, no tools, tmp_path only)
* `workflow/08_adhesome/tests/test_topology_classifier_r2.py` (56 tests): AST-extracted `arch_class/topo/surf/tm_segments/
  kd_segments` (same extraction as module 11): one case per architecture rule incl. precedence (OAF vs FnIII-CAM, OAF with
  kinase, aGPCR 7tm/5TM, GPS without 7TM, RPTP fragment, intracellular marker/giant 1500 vs 1499/VWA, lectin, junction,
  receptor signature, ECM, secreted module, sub-GA only), all topology classes (GPI + TM -> type I; TM beats incomplete
  N-terminus), sides/surface, KD boundaries; plus the script's per-gene code on 15 hand-designed toy proteins (GPI vs
  C-terminal TM, PredGPI below 0.70, GPI without SP, SP vs N-terminal TM, no Met with/without TM, ...).
* `workflow/08_adhesome/tests/test_family_assignment_r2.py` (16): 30+40 run on the toy repository
  (`adhesome08_toyrepo.py`, fixture `toy08` added to `conftest.py`): Pfam/InterPro/sub-GA routes, legacy-only, OAF_only,
  mixed, member without homology, member with kinase, oncA-like-only (with/without domain), old-homology genes (no label),
  count class, strict vs permissive, antigen rows only for members; plus a data test on the REAL outputs (OAF set and
  count class == freeze per tag) that is skipped while REPO holds pre-switch tables (passes on the regenerated copy).
* `workflow/06_expression/tests/test_egg_class_rules_r2.py` (7): `combine`, `library_class`, `rna_levels` and the three
  per-library flag expressions of `evidence_for_models` compiled by AST from the script (script NOT modified, so outputs
  trivially byte-identical); 10-gene fixture covering all 9 classes with boundaries; rna levels at S and K.
* Hand-check findings (rules NOT changed): (i) 06 `rna_levels`: definition of `no_spliced_read_multiexon` says "0 unique
  spliced fragments", code assigns every multi-exon gene with max < S; consistent only because S = 1 (0 genes affected now;
  test documents S = 2). (ii) 06: if the local background is not assessable (`locally_enriched = not_assessable`, < 200 bp),
  a gene with exon count >= t_joint is classed e1 "not above local background" although that was not assessable.
  (iii) 08: an OAF member with a catalytic domain and TM is `receptor_with_adhesion_ectodomain_enzyme`, not strict (rule
  order; same in module 11). (iv) 08 `topo`: with an SP, a helix labelled 'H' sets the C-terminal side to "out"
  (inconsistent TMbed orientation accepted silently).
* Tests: before 89 passed (08, 09, 06, test_family_membership); after **167 passed, 1 skipped** (+78), 3.6 s. Default
  `pytest` in REPO: 660 passed, 9 failed (all `results/loci_validation` - pre-existing), 7 skipped. Module 11 + 14 tests
  in the regenerated copy: only the 7 WP2-C gene-model failures.

## 5. Patch (owned by this team, not applied): `patches/module11_after_module08_switch.patch`
`03_recompute_adhesome.py`: regression also covers members whose label is unchanged; when module 08 is post-switch
(column `family_count_class`) the recount must be an identity (no added/removed/relabelled gene, all identical) or exit 1.
`07_consistency_checks.py`: C03.*/C04 notes no longer call the module-08 label a homology label once switched.
Tested in scratch: post-switch -> "regression 8455/8455", identity {all 0}, key_numbers identical; pre-switch (pass-0
tables) -> 7,886/7,886, all outputs identical to unpatched pass 0 except one wording in C03 source label (fixed in the
final patch: string identical). `patch --dry-run -p1` OK. Apply: `patch -p1 -i reviews/round2/implementation/wp2d_parts/patches/module11_after_module08_switch.patch`.

## 6. For the final-integration lead
1. Order: `bash workflow/08_adhesome/regenerate_from_cache.sh && bash workflow/09_orthology/regenerate_from_cache.sh`, then
   module 11 (then optionally the patch above and module 11 again). Second pass must change nothing (shown here).
2. Re-base: keys `oaf_class_module08__tsol_wbps` 40->42, `oaf_reconciliation_all_calls_agree` 48->35 (expected);
   `work/recompute_regression.tsv` 7,886 -> 8,084 rows (8,455 with the patch), still 100 %; module-08 tables gain
   `family_count_class`/`onco_homology_label`; `evidence_level` "homology-to-validated-antigen only" -> "OAF unit rule
   (module 10 round 1) only"; 08 figures fig1/fig2/fig4 (+data) change, fig3 unchanged; 09 fig_adhesion_composition changes.
   No module test fixture encoded the 55-gene label (nothing to re-base in tests).
3. Wording owners (not touched): `results/adhesome/SUMMARY.md`, `results/orthology/SUMMARY.md`, module 08/09 READMEs
   still describe the homology label / 167-89-40-7 / interim 275-gene set; fig3 legend says "oncosphere-antigen homology".
4. Provenance md5 of `40_topology_classify.py` changes (recorded by 14/20 `panel_membership.run.json`, gene_models
   e04/e12 tool strings) - provenance only.
5. Do NOT run 13_run_tmbed.py during regeneration: 31 added members (tsol_wbps 3) have no TMbed cache and use the KD
   fallback, exactly as module 11 does; a new TMbed run would make module 08 differ from module 11 on them.
6. A stray `workflow/lib/__pycache__/family_membership.cpython-311.pyc` (14:32:53) appeared; all my runs used `-B`
   (other teams' 12_reads pyc appeared at the same time). Not deleted.

## 7. Files created / changed in REPO
Changed: `workflow/08_adhesome/{30_assign_families.py, 40_topology_classify.py, 50_comparative.py, 51_comparative_effects.py,
70_build_outputs.py}` (switch), `workflow/08_adhesome/tests/conftest.py` (fixture toy08), `workflow/09_orthology/run_all.sh`
(1 line, `--adhesome`). Created: `workflow/08_adhesome/regenerate_from_cache.sh`, `workflow/09_orthology/regenerate_from_cache.sh`,
`workflow/08_adhesome/tests/{adhesome08_toyrepo.py, test_topology_classifier_r2.py, test_family_assignment_r2.py}`,
`workflow/06_expression/tests/test_egg_class_rules_r2.py`, `reviews/round2/implementation/wp2d_parts/patches/module11_after_module08_switch.patch`, this report.
Unverified / not done: full `run_all.sh` of module 08 (expensive tools) not run; module 08 README/SUMMARY not updated (other team).
