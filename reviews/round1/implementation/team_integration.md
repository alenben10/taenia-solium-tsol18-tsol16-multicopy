# Round 1 implementation report — integration team (WP-E, module 11, cross-module clean-up, synthesis, response)

Written 2026-12-12 by the integration lead. Work was done by coding subagents (three phases of up to three agents,
`nice -n 10`, at most 6 CPU threads in total, no GPU) under a lead who briefed them, re-ran the key steps and
spot-checked numbers and single genes; an independent read-only audit agent re-computed the synthesis numbers from the
primary module tables at the end (section 7). Nothing was committed, pushed, stashed or branch-switched. Nothing under
`workflow/03_search`, `workflow/04_loci`, `workflow/07_run`, `data/search` (other than the running driver's own
output) or `data/loci` was modified (mtime scan after 08:30 and the read-only code-manifest check: 0 differences in the
three driver directories). The production driver (PID 1132378) was alive at every check. Disk added: about 0.1 GB
(`results/integrated` 79 MB, tool cache 20 MB); free disk 398 GB.

Where to read: `results/integrated/SYNTHESIS.md` (revised synthesis, generated), `results/integrated/key_numbers.tsv`
(1,029 keys), `results/integrated/gene_models/WPE_REPORT.md` (WP-E), `workflow/11_integration/README.md` (re-run,
decisions), `reviews/round1/response_to_reviewers.tsv`, `response_summary.md`, `owner_decisions.md`,
`manifests/integration_*.tsv` (inventories, fixes, audit).

## 1. Result in brief (numbers first)

- **Family complement under the unit-level rule, each gene counted once** (OAF only / mixed / oncA-like only):
  *T. solium* WBPS 39 / 3 / 15, i.e. 42 OAF unit-bearing genes (round 0: 34), 18 oncA-like unit-bearing, union 57;
  33 canonical small antigens; 3 family-associated genes without an FnIII unit are not members. Taeniidae 16–86 OAF
  genes per gene set; 0 in the 12 non-taeniid species searched ("not detected", predicted recall 0.051 at the
  Taeniidae–Hymenolepididae split). OAF loci: WBPS 71 (19 complete).
- **Adhesion-domain census:** permissive 356 (unchanged); strict 163 → 168 (gene-level topology) and 155 → 161
  (uniform cross-species topology; the two are never quoted together, R3-31); OAF architecture class 34 → 42.
- **Gene models (WP-E):** 60 family genes + 35 loci graded. Selected models of the 60 genes: RNA_supported 17,
  partially supported 9, homology_only 21, contradicted_by_RNA 8, single exon 5 (support strength: robust 16,
  includes marginal 5, marginal only 6). "9 of 15 WBPS models wrong" becomes: 12 of 15 differ from the homology model;
  RNA validates the correction at 2 (TSOL18 by spliced reads, ESTs and cDNA; Tso31 by published cDNAs only), supports
  the WBPS19 model against the curated one at 3 (L021, L060, L084), contradicts both at 2, supports WBPS19 in part at
  1, is silent at 4. 9 of 52 curated models are contradicted by RNA. TSOL18: curated 130-aa model RNA-supported
  (3,265 unique spliced fragments on its second intron; WBPS19 intron 0; the WBPS19 model reads through the stop to
  151 aa; the two downstream junctions are 3'-UTR introns). TsM_000120000 and TsM_000334200: RNA-supported WBPS19 3'
  exon restored in hybrid models (159 aa each); prediction changes from secreted to GPI-anchored; both stay OAF;
  their intron support comes almost entirely from one egg library (8 / 356 and 5 / 275 fragments). Integrity pass:
  OAF genes 29/39, OAF loci 6/35, mixed 2/3, oncA-like 8/15. 7 selected models are automatic constructions; 28
  units are on the manual-review list.
- **Candidate tiers withdrawn**; replaced by `gene_models/family_member_table.tsv` (95 rows, 100 documented columns, no score,
  tier or rank). Of the 14 former Tier-1 genes: integrity 10 pass / 4 fail; calibrated egg evidence 4 strong, 1
  replicated, 2 one library, 7 none.
- **Calibrated expression in module 11, 08 and 14:** egg RNA evidence among the 42 OAF genes: 4 strong, 1
  replicated, 3 one library, 28 none, 6 single exon (old "16 of 34"); predicted-extracellular adhesion genes with
  spliced egg evidence 13 / 217 (old "96 / 217 egg-detected"); activation-responsive 276 / 11 / 8 (old 1,128 / 38 /
  29); calibrated egg-specific genes 64 → 16 (8 predicted secreted or GPI on WBPS19 models, 10 on the selected
  models; 5 and 7 OAF).
- **Statistics:** all cross-species p / q / z values, Cliff's delta, outlier flag and the 21 enrichment tests removed
  from module 11; one pre-specified odds ratio 0.552 (95 % CI 0.066–2.062) and its labelled variant with only the OAF
  removed (2.698, 1.244–5.228: the excess is the oncA-like group).
- **Locus join (WBPS only; three assemblies pending):** 5,912 loci, 3,779 clean, 1,467 high-confidence, adhesion-domain
  set 281 (15 without a gene model; 10 pass the TE / copy-number / ORF filter); inherited family labels never joined.
- **Consistency audit:** 42 distinct issues (49 rows): 11 resolved in round 1 by the teams, 11 resolved here, 7
  explained, 3 consistent, 3 superseded, 5 open for round 2, 2 not fixable. C27 corrected (12 To18-type loci in
  *T. multiceps*; 3 to 12 copies), C14 resolved (55/57), 15 new items (C28–C42).
- **Lint and tests (final run):** synthesis template 0 findings; 401 key placeholders (348 distinct keys) and 9
  generated tables; 22 allow-listed non-result patterns. Module summaries: 11 documents, 12,978 number tokens, 222
  linked claims (217 match, 0 mismatch, 5 known mismatches in the read-module notes), 12,756 flagged as unlinked.
  Response summary lint 0 findings; response table 83 cells with literal numbers (29 are the referees' own). Tests:
  module 11 210 passed; whole repository (bare `pytest`, GPU gated) 484 passed, 3 skipped, 0 failed. Module 11 run
  three times by the lead: 127 output files byte-identical.
- **Reviewer points (132):** done 60, partly 25, deferred to round 2 12, writing stage 27, owner decision 4,
  rejected 4.

## 2. What was done, per task

### A. WP-E — gene models and prioritisation (`workflow/11_integration/gene_models/`, `results/integrated/gene_models/`)
| id | status | what | evidence |
|---|---|---|---|
| R2-12 | done | every intron of every WBPS19, curated and locus model graded (RNA-seq spliced reads of 35 alignments, ESTs with the caveat library marked, published cDNAs); model classes, support strength and evidence source | `model_intron_evidence.tsv`, `model_evidence.tsv`, `wbps_vs_curated_models.tsv`, `wbps_vs_curated_summary.tsv` |
| R2-11 | done | rule "a homology-only model never overrules a read-supported annotation; marginal-only support never replaces a non-contradicted model"; hybrids for TsM_000120000 / TsM_000334200 built and tested; protein, signal peptide (DeepSig, TMbed on CPU), GPI (PredGPI), FnIII units and membership re-derived with the modules' own code (reproduces module 08 56/56 and module 10 60/60 on unchanged proteins) | `model_selection.tsv`, `hybrid_model_tests.tsv`, `revised_models.{gff3,faa,cds.fna}`, `revised_model_features.tsv`, `alternative_models_not_selected.tsv` |
| R1-34, R2-10 | done | integrity criterion (complete ORF, start/stop, no internal stop, defining FnIII unit not truncated, not contig-edge, not a probable pseudogene); the six genes named by the referees all fail | `model_integrity.tsv`, `named_integrity_checks.tsv` |
| R1-33, R2-25, R3-16 | done | tiers withdrawn; descriptive member table with data dictionary; fate of the old Tier 1 documented | `family_member_table.tsv`, `family_member_summary.tsv`, `old_tier1_fate.tsv`, `results/integrated/superseded_round0/` |
| R2-06 | partly | one class for the FnIII-less genes (family-associated, not members); TsM_000308000 could not be re-modelled (no spliced read) | `noFnIII` rows of the member table |
| R2-19 | partly | synonym table, wording rules, corrected label for TsM_001089500 ("TSO45-4-type two-FnIII product (contig-edge model)"; identical to residues 1–180 of AF267124); the wrong label is corrected in summaries and READMEs, 64 occurrences remain in other modules' result tables, figure data and notes (listed) | `nomenclature_synonyms.tsv`, `nomenclature_wording_rules.tsv`, `nomenclature_label_occurrences.tsv`, `label_TsM_001089500.tsv` |
Lead review of phase 1 changed one selection (TsM_000085200 back to its WBPS19 model: the alternative rested on two
single ESTs of the caveat library) and added the evidence-source, support-strength and automatic-model labels.

### B. Integration layer (`workflow/11_integration/`)
- One membership loader and counting rule (`intlib.py`; tests); `02` rewritten for the new schema (blocker
  `family_copy_number.tsv` resolved); canonical recomputation on the round-1 membership (`03`, reproduces the scope
  team's provisional 161; `51_comparative_effects.py` on the rebuilt table is byte-identical to module 08's files);
  withdrawn statistics removed (`03`, `05`, `08`); master table rebuilt (422 rows = 356 adhesion-domain genes + 4
  family genes outside it + 62 family loci; 233 columns; models through the WP-E tables; calibrated egg evidence and
  the fixed activation definition read from module 06; read-based copy number/variation, panel, screen and
  cross-species columns); step 06 is a withdrawn stub; `join_loci.py` uses `loci_final.tsv`, the domain-confirmed
  family, the `adhesome_set` flag, three-state sequence placement, no fallback (three assemblies `pending`);
  consistency re-audit with computed statuses and R3-30 counting; key numbers 317 → 1,029 with status column
  (ok 954, pending 27, withdrawn 26, legacy_rule 10, from_report_text 10, external_literal 2); 90 round-0 keys removed
  with reasons (`key_numbers_removed.tsv`), 72 changed (`key_numbers_changes.tsv`).
- Numbers lint (R3-27) per the spec: `numbers_lint.py`, reviewed allow-list, renderer refuses on any literal (exit 3)
  and checks the rendered text; module-summary lint `11_lint_summaries.py` + `summary_number_claims.tsv`; step order
  R3-28 (`09 --plan`, render, lint, response, `09 --manifest`; the manifest contains the SYNTHESIS it was rendered
  with); R3-30 (distinct issues; no truncated text); R3-31 (definition in every key name; test).
- `run_all.sh` runs: gene-model sub-module (cached tools), 01–05, 07, 08, plan, render, summary lint, response
  render, manifest, tests (about 1 min with `--skip-mapping`).

### C. Cross-module clean-up
- **Stale summaries (R3-29), fixed at the source, no banner:** 166 recorded edits (152 fixed, 8 not fixed, 6 verified
  unchanged) in 36 files: adhesome, orthology and antigen-family summaries by text (the last still passes its own
  number check, now 184 checks); expression, splice-evidence, cross-species and host-interface summaries through
  their renderers; READMEs of modules 06, 08 (outgroups), 09, 14. `manifests/integration_summary_fixes.tsv`.
- **Path rewriter** applied to modules 00, 01, 02, 05, 06, 08, 08b, 09, 10, 12, 13, 14, repo tools and tests (89
  files, 105 lines; scratch test first; tests after: 274 passed, 3 skipped); module 11 has no absolute path; NOT
  applied to the three driver directories (6 files, 8 lines; command in section 6).
- **`workflow/05_domains/pfam_scan.py`:** nested-family exemption fixed (NE ids mapped to accessions). Pfam 39.0 has
  10 same-clan nested pairs, none in an adhesion or panel family; effect on the stored tables +120 domain rows over 20
  gene sets, none in an adhesion/panel family; no reported number changes; tables not regenerated
  (`results/domains/nested_exemption_fix_effect.tsv`). NOTE: `workflow/07_run/locus_domains.py` imports this file at
  run time, so the locus Pfam tables of the three pending assemblies can gain rows of those 10 non-adhesion pairs
  relative to WBPS; `adhesome_set` cannot change.
- **`11_run_compleasm.sh`:** fixed (explicit HMMER3); the 15 stored runs had used HMMER 3.4; no number affected.
- **Modules 08 and 14:** `egg_detected` and the 5-contrast activation rule retired (`60_expression_join.py`,
  `70_build_outputs.py`, `80_figures.py`; `30_egg_specific_table.py`), affected steps re-run.
- **Manifests and stage graph:** `manifests/adhesome_*.tsv` refreshed; `workflow/stages.tsv` (18 rows incl. 08b, 09b,
  11a, 12, 13, 14), `workflow/run_all.sh --dry-run/--list/--check-tools` exit 0; execution of 03/07 refused while the
  driver lock is held.
- **Module 06 step 17** read a column of the round-0 master table: it now reads pre-revision sets from the frozen
  `results/integrated/superseded_round0/tsol_adhesome_master.round0.tsv` (not re-run: needs BAM access).

### D. Synthesis — `results/integrated/SYNTHESIS.md` (about 4,700 words of prose + tables)
Re-framed on the oncosphere-antigen family; findings F1–F10 each with numbers, evidence file, strength and caveats;
16 withdrawn or restated claims listed explicitly; old → new table; 2024 claims table; limitations; pending and
round 2; consistency audit; figure/table plan.

### E. Response — `reviews/round1/response_to_reviewers.tsv` (132 rows, rendered and checked by
`12_render_response.py`), `response_summary.md` (rendered, lint-clean), `owner_decisions.md`.

## 3. Key numbers, old → new (full list: `results/integrated/old_vs_new.tsv`)
| quantity | round 0 | round 1 |
|---|---|---|
| OAF genes, *T. solium* WBPS / GenBank | 34 / 31 | 42 / 38 (OAF only 39 / 35, mixed 3 / 3) |
| OAF genes, *T. saginata*, *T. asiatica*, *T. multiceps* | 45, 51, 67 | 59, 71, 86 |
| oncA-like unit-bearing genes, *T. solium* | 18 | 18 (oncA-like only 15); union with OAF 57 |
| OAF loci, WBPS (complete) | 52 (15) | 71 (19) |
| strict adhesion-domain genes (gene-level / uniform topology) | 163 / 155 | 168 / 161 |
| OAF genes with egg evidence | 16 / 34 (TPM or exon-RPM) | strong 4, replicated 1, one library 3 of 42 (spliced) |
| predicted-extracellular adhesion genes with egg evidence | 96 / 217 | 13 / 217 |
| activation-responsive (genome / adhesion / predicted extracellular) | 1,128 / 38 / 29 | 276 / 11 / 8 |
| egg-specific genes, calibrated | 64 | 16 |
| lineage-specificity enrichment | 21 tests, incl. OR 9.24 (circular) | one comparison, OR 0.552 (0.066–2.062) |
| WBPS19 models "wrong" at 15 curated loci | 9 | 12 differ; RNA validates 2, supports WBPS19 at 3 |
| genes on a curated model in the master table | 12 | 10 (evidence-graded) |
| Tier-1 candidates | 14 | withdrawn |
| TSOL18 / TSOL16 copies | one assembled locus each | read depth 4.5 (4.0–6.5) / 4.1 (3.5–5.1); N = 5 / 4 compatible |
| consistency issues (distinct / rows) | 27 / 34 | 42 / 49 |
| key numbers | 317 | 1,029 |

## 4. Files changed outside `workflow/11_integration/`, `results/integrated/`, `manifests/integration_*`, `reviews/round1/response_*`
| file(s) | why |
|---|---|
| `workflow/05_domains/pfam_scan.py`, new `nested_fix_effect.py`, `tests/test_pfam_nested.py`, `README.md`; new `results/domains/nested_exemption_fix_effect.tsv` | nested-family fix, effect table, dated note |
| `workflow/08_adhesome/11_run_compleasm.sh` | HMMER3 resolution |
| `workflow/08_adhesome/{60_expression_join.py,70_build_outputs.py,80_figures.py,README.md}`, new `tests/test_expression_flags_r1.py`; `results/adhesome/{tsol_adhesome_genes.tsv,positive_controls.tsv,summary_numbers.json,data_dictionary.tsv}`, fig4 files | retire `egg_detected` and the 5-contrast rule; steps 60/70/80 re-run |
| `workflow/08_adhesome/57_panel_same_rules.py` (summary section text), `outgroups/10_clansubset_families.py` (comment), `outgroups/README.md` | stale wording |
| `workflow/14_host_interface/{30_egg_specific_table.py,23_write_summary.py,README.md}`, `tests/test_30_egg_calibrated.py`; `results/host_interface/` calibrated tables, `egg_results.fragment.md`, `SUMMARY.md` | egg evidence = spliced classes only; summary re-rendered |
| `workflow/06_expression/{30_summary_md.py,29_summary.py,17_egg_evidence_classes.py,README.md,README_splice_evidence.md}`; `results/expression/SUMMARY.md`, `splice_evidence/SUMMARY.md` | stale wording; frozen round-0 inputs for step 17 |
| `workflow/13_xspecies_expression/10_summary_tables.py`; `results/xspecies_expression/{SUMMARY.md,summary_tables.md}` | mixed genes counted in the summary (39/64, 12/14); label |
| `workflow/09_orthology/README.md`; `results/orthology/SUMMARY.md`; `results/adhesome/SUMMARY.md`; `results/antigen_family/SUMMARY.md`; `workflow/10_antigen_family/tests/check_summary_numbers.py`, `docs/r1_synteny_phylogeny.md` (one label) | stale statements corrected by text |
| 89 files in modules 00, 01, 02, 05, 06, 08, 09, 10, 12, 13, 14, `workflow/repo_tools`, `tests/` | mechanical absolute-path rewrite (list: `manifests/repo_abs_paths_dryrun_files.txt`); hand corrections in `write_search_code_manifest.py`, `rewrite_abs_paths.py`, `tests/test_mmseqs_gpu.py`, `workflow/12_reads/AUDIT_rerun.md` |
| `config/paths.local.yml` (new, git-ignored), `config/paths.README.md` | tool resolution on this machine |
| `workflow/stages.tsv`, `workflow/README.md`, `docs/REPRODUCE.md` | actual stage graph |
| `workflow/repo_tools/superseded_targets.tsv` (header), `manifests/repo_superseded_banner_status.md`, `manifests/repo_abs_paths_*`, `manifests/adhesome_*.tsv` | decision "fix, no banner"; refreshed inventories and manifests |

## 5. What could not be reconciled (remaining inconsistencies)
1. **Module 08's own per-gene outputs and figure data** (`tsol_adhesome_genes.tsv`, `summary_numbers.json`, fig. 2
   data) still carry the round-0 family call (strict 167, OAF class 40). The module's design layers the round-1
   membership on top for its comparative block; the canonical per-gene table is `results/integrated/`. The summary
   says so. Regenerating the base tables would break the module's own regression baseline and was left for round 2.
2. **Module 09's adhesion tables** are on the interim 275-gene set and the round-0 profile membership; canonical
   recount in `results/integrated/` (C07).
3. **Read module:** no SUMMARY.md and no team report; its notes use the round-0 locus list for the dosage tiers
   ("71 OAF loci" there is a different set from the round-1 71 loci, C36); five numbers in the notes differ slightly
   from its own tables (dosage ranges; L013 deletion 4,585 bp vs 4,582-bp zero-coverage block). Not editable by us.
4. **Module 13** family sets omit the mixed genes (C35); the summary renderer adds them, the tables do not.
5. **Module 14** default mode is still the interim TPM rule; the calibrated table uses WBPS19 topology (8 vs 10).
6. **Pfam tables** not regenerated after the nested-family fix (no adhesion/panel number affected).
7. **Wrong label "TSO45-4B"** remains in other modules: 64 occurrences on 53 lines (44 in result tables and figure data, 8 in code, 1 in a note).
8. **Curated models kept only as round-0 incumbents** for 7 genes without RNA support (C42); for 14 of 27 OAF genes
   with both models the secretion/anchor prediction depends on the model.
9. **Expression vs gene-model team** on reads over the curated L084 intron (C40); **scope vs expression team** on two
   high-TPM egg genes below the calibrated threshold (C34); **EST library SAMN00168559** stage label (C29).
10. **Report text vs tables** (tables used): *M. corti* sub-threshold candidates (6 in the report, 12 genes in the
    table); OG0000011 composition; comparator fractions (35/60 in the report counts OAF-only genes; 39/64 with mixed).
11. `manifests/search_code_manifest.tsv --check` shows 1 difference (`config/paths.README.md`, documentation, not read
    by the driver): regenerate the manifest right before committing (`docs/COMMIT_PLAN.md`).
12. `docs/COMMIT_PLAN.md` keeps one `cd /media/berg/...` line; `scripts/run_mmseqs_gpu.sh` and `build_mmseqs_db.sh`
    (legacy) fall back to an absolute mmseqs path.

## 6. To do after the production driver ends (not done by design)
- `python workflow/repo_tools/rewrite_abs_paths.py --apply --quiet --allow-driver-dirs --only 'workflow/03_search/*' --only 'workflow/07_run/*'`
  then `python -B workflow/repo_tools/write_search_code_manifest.py`.
- Migration of `workflow/04_loci_next` (MIGRATION.md), re-derivation of loci for all four assemblies, GPU negative
  control; then `python workflow/11_integration/join_loci.py` (needs `MINIMAP2_BIN`) and `run_all.sh`: the three
  `pending` assemblies fill in, 27 keys change from `pending`.

## 7. Verification
- Lead: re-ran the module three times (byte-identical, 127 files), the module and whole-repository tests, the stage
  dry-run; recounted the TSOL18 / L084 / L060 junctions from the genome-wide junction table; translated the TSOL18
  and both hybrid CDS from the genome; recounted the family classes; derived the Pfam nested-pair effect
  independently before the fix; read the synthesis and the member-table rows of five genes line by line; checked the
  protected directories after every phase.
- Independent audit agent (`manifests/integration_independent_audit.{md,tsv}`): 149 number rows (> 300 values)
  recomputed from primary tables: 126 match, 17 match after rounding, 2 wrong, 3 unclear, 1 not recomputable; 16
  genes spot-checked (all consistent); 40 response rows verified (no `done` that is not done). The 2 wrong statements
  and 11 overstatements/omissions it found were corrected in the template (test `tests/test_audit_r1.py` guards the
  two blockers); the discreteness claim was down-graded to "moderate" because the rule's floor is set at the join
  level of the non-cestode units.
- Not verified: module 06 step 17 after the path change (not executed); the `splice_evidence` summary line corrected
  by hand in the rendered file as well as in its renderer; literature statements quoted from the referees; the
  read team's allele-fraction model behind "copies, not alleles"; agents' scratch-copy tests of the path rewriter
  were not repeated by the lead.

## 8. Safe-deletion candidates (nothing deleted; `manifests/integration_safe_deletion_candidates.tsv`, 157 directories)
`data/` holds 386 GB. Regenerable intermediates, 218 GB in total: `data/rnaseq/fastq` 113.1 GB (re-downloadable,
md5 recorded), `data/xspecies_expression/fastq` 33.5 GB, `data/reads/host` 18.1 GB, `data/reads/depth` 13.8 GB,
`data/rnaseq/screen` 8.0 GB, `data/interpro/dist` 6.6 GB (redundant tarball), `data/rnaseq/index` 6.4 GB,
`data/antigen_family/genome_search` 5.7 GB (round 0). Keep: `data/search/` (production), the UniProt-derived library,
BAMs used by the splice-evidence tables. Deletion is an owner decision.

## 9. Recommendations for round 2
1. Manual review of the 28 flagged gene models (7 automatic, 16 unresolved, 7 marginal-only); decide the 7 curated
   incumbents (C42); UTR-aware models; R2-26 / R2-44 descriptor columns; SignalP 6 / NetGPI by the owner (R2-43).
2. Make module 08 read the membership in its family-assignment step and regenerate its per-gene tables and figures;
   re-run module 09's adhesion block on the canonical set; switch module 14's default to the calibrated scale and to
   the selected models; module 13 sets with mixed genes.
3. Read module: a SUMMARY.md from its tables; re-join dosage tiers to the round-1 locus list; state the L013 length.
4. After the driver: migration, four-assembly loci, reciprocal cross-assembly mode, negative control; family
   assignment of loci from the locus-side domain (R1-32).
5. Structure-based tests of the *M. corti* candidates and the OAF–oncA relation (R1-20 / R2-51); the discreteness
   claim would gain from a floor chosen independently of the join level.
6. Regenerate the Pfam tables with the fixed exemption at the next full re-run; replace the wrong label in result
   tables and figure data in one pass.
7. Figures (R2-33, R2-34, R2-36, R2-37): the plan in `results/integrated/figure_table_plan.tsv` marks 4 to
   regenerate, Fig. 4 to redraw from the evidence-graded models and Fig. S7 not to be used.
