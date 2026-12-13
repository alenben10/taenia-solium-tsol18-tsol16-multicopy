# Brief B - patches for modules 10/14/17/gene models, membership change requests, FREEZE 2

Read first: `COMMON_RULES.md` (this directory; binding). Then:
`reviews/round2/implementation/team_reproducibility.md` (sections 2-6; freeze mechanism, patches),
`config/frozen/README.md`, `workflow/REGENERATE.md` section 1,
`reviews/round2/implementation/team_models_comparative.md` (sections 1, 3, 4, 10, 11) and its part report
`team_models_comparative_parts/A_gene_models.md`, `results/integrated/gene_models/membership_change_requests.tsv`
(32 rows), `results/integrated/gene_models/r2_fragment_flags_for_freeze.tsv`, `r2_downstream_consumers.tsv`,
`reviews/round2/triage/orchestrator_rulings.md` (ruling 6: the membership rule is NOT re-tuned).

## Your ownership
`workflow/10_antigen_family/**`, `results/antigen_family/**` (see the cautions below), `workflow/14_host_interface/**`,
`results/host_interface/**`, `workflow/17_conservation/**`, `results/conservation/**`,
`workflow/11_integration/gene_models/**`, `results/integrated/gene_models/**`, `workflow/lib/freeze_membership.py`,
`workflow/lib/family_membership.py`, `config/frozen/**`, `tests/v2/test_family_membership.py`,
`workflow/08_adhesome/README.md` and `workflow/09_orthology/*` only for the two small patches named below.
Other agents at the same time: A1 owns the rest of `workflow/11_integration` and `results/integrated`
(do NOT edit module-11 scripts or integrated tables - describe what module 11 must do in your report);
C owns modules 12, 15, 18.

## Tasks
1. **Apply the prepared patches** (all in `reviews/round2/implementation/wp2d_parts/patches/`; `patch --dry-run -p1`
   first; if a patch no longer applies because the file moved on, make the equivalent edit by hand and say so):
   `gene_models_membership_loader.patch`, `module10_tso45_labels.patch`, `s323_abs_paths_module10_docs.patch`,
   `s323_abs_paths_module17.patch`, `s323_abs_paths_results_loci_validation_doc.patch` (NOTE: the lead moved
   `results/loci/loci_validation/` back to the tracked path `results/loci_validation/`; apply the patch against that
   path), `s323_module09_env_names.patch`, `s323_module10_env_names.patch`,
   `s328_08_adhesome_unscripted_statements.patch`. Do NOT apply `s328_03_*`, `s328_07_*` (driver directories),
   `module12_*`, `module15_*`, `s323_*module12/15/18*` (agent C), or `module11_membership_loader.patch` (superseded).
2. **Membership-loader call sites.** The scripts that still read the module-10 member tables directly
   (`workflow/11_integration/gene_models/e13_r2_grade.py`, `workflow/17_conservation/20_conservation_definitions.py`,
   `21_taenia_conservation.py`, and anything else `tests/v2/test_family_membership.py::test_no_direct_membership_readers`
   finds outside modules 12/15) must read membership through `workflow/lib/family_membership.py`. Then EMPTY the
   allow-list `ALLOW` in `tests/v2/test_family_membership.py` for your modules (entries of modules 12/15 are
   removed by agent C - coordinate through your reports: leave only those, clearly commented). Re-run each changed
   script chain from caches and show the outputs are unchanged (md5) apart from intended changes.
3. **One consistent gene-model table set (blocker 3).** The gene-model tables disagreed on TsM_000085200
   (tests `test_audit_r1`, `test_model_plugin`, `test_schema::test_model_plugin_columns` of module 11 failed at
   17:15 on 12 Dec). Find the present state; make the gene-model chain (`workflow/11_integration/gene_models/run_all.sh`,
   cheap: it reuses its tool cache in `results/integrated/gene_models/work`; never re-run the tools) produce ONE
   consistent set in which: the L084 hybrid model and the read-corrected TsM_000501100 model are withdrawn;
   TsM_000120000 is a 3' fragment with NO signal-peptide / GPI / topology call; TsM_000334200 (L060) is kept and never
   called "restored"; no "restored" label survives in current outputs; the model plug-in table that module 11 step 04
   reads is consistent with `family_member_table.tsv`, `r2_model_evidence_classes.tsv`, `r2_gene_groups.tsv`,
   `r2_withdrawn_models.tsv`. If the three failing module-11 tests assert round-1 facts that round 2 withdrew, do not
   edit them (A1/A2 own them): list for each the exact assertion and the new correct value in your report.
4. **The retired label `TSO45-4B`.** After `module10_tso45_labels.patch` the three module-10 scripts no longer write
   it, but module 10 is never re-run as a whole. Remove the misused label from the CURRENT module-10 outputs by the
   cheapest deterministic route (re-running just the labelling step from caches if that is cheap and reproduces every
   other byte; otherwise a scripted, logged relabel `workflow/10_antigen_family/r2_relabel_tso45.py` that edits only
   the label cells and records before/after md5 and the changed cells in a table). The consistency checker
   (`python -B workflow/repo_tools/check_outputs_consistency.py`; ratchet list
   `tests/v2/data/known_stale_outputs.tsv`, 28 "TSO45-4B" rows) tells you where. Follow module 11's rule for which
   published record keeps the name (the 152-aa transcript AF267119; team_reproducibility.md section 9) and record
   "which published record is TSO45-4B" as an OPEN OWNER QUESTION. Files outside your ownership that still carry
   the label: list them in your report (do not edit).
5. **Decide the 32 membership change requests, one by one**, under the unit-level rule (the rule itself is NOT
   changed: floor 32 bits, margin 10; a gene model is a member if its annotated protein carries >= 1 OAF unit).
   Write `reviews/round2/implementation/final_integration_parts/membership_change_decisions.tsv`
   (columns: request_no, table, key, column, current_value, requested_value, decision
   [applied | applied_as_annotation | not_applied], where_applied, reasoning, effect_on_counts, evidence_file).
   Guidance from the lead (depart from it only with a stated reason from the evidence):
   - fragment flags (12 rows): `applied_as_annotation` through freeze 2 (`--annotation
     results/integrated/gene_models/r2_fragment_flags_for_freeze.tsv`); the module-10 source tables keep their bytes
     (apart from task 4), the frozen table is where every reader gets flags and evidence classes.
   - unit fields of TsM_000085200 / TsM_000120000 (n_OAF_units, unit_order, architecture): these columns describe the
     ANNOTATED protein of each model and feed the unit-level rule; the joined model is not a protein prediction
     (N-terminus unresolved, one gene or two undecided). Expected decision: per-model unit fields unchanged; the
     gene-level reading goes into annotation columns of the freeze (e.g. `gene_level_architecture_r2`,
     `gene_level_n_OAF_units_r2`, `gene_group_id_r2`). The count "annotated gene models carrying OAF units" stays 42;
     state "representing 41-42 distinct genes" from `r2_gene_complement_statement.tsv`.
   - `canonical_small_antigen` True -> False for TsM_000120000: a proven 3' fragment of a two-domain gene must not
     be counted as a canonical single-domain small antigen. Do what the evidence requires: an annotation column
     `canonical_small_antigen_r2` in the freeze (False for this gene; equal to the module-10 value elsewhere unless the
     evidence classes say fragment) and report BOTH numbers with definitions (by annotated architecture: 33;
     after removing proven/probable fragments: n) - find every consumer of the "33 canonical" count
     (`grep -rn canonical_small_antigen workflow`) and tell the lead which key must change.
   - TsM_000120000 in `results/host_interface/egg_specific_secreted*.tsv` (10 rows): implement IN CODE (module 14, the
     script that writes those tables) that a gene whose frozen annotation says fragment (protein prediction status =
     fragment / unresolved because proven fragment) gets `not_called_fragment` for signal peptide / GPI / topology and
     is not in the egg-specific secreted / GPI set; regenerate the two tables from caches; update
     `results/host_interface/SUMMARY.md` / `egg_results.fragment.md` counts if they change (they are generated:
     prefer the generator). This must work through the frozen table, i.e. after freeze 2 is cut.
   - the 4 requests on integrated tables (consistency_issues, key_numbers, model_plugin_effect, master): decision
     `applied` via the gene-model plug-in (task 3) at the next module-11 run; state exactly which plug-in rows make
     module 11 drop the signal-peptide/GPI values, and check on a scratch run of the plug-in step if you can do so
     without editing module 11 (`bash workflow/11_integration/run_all.sh --skip-mapping --outdir <scratch>` may still
     fail in the numbers lint or the locus join because agent A1 is working on them - a failure after step 04 is
     not yours).
6. **Mixed-architecture rule explicit; each gene counted once.** Check `config/frozen/README.md` and the frozen
   table say it explicitly (count_class OAF_only / OAF_oncA_mixed / oncA_like_only / family_associated_noFnIII;
   in_OAF = OAF_only | mixed; in_oncA_like = oncA_like_only | mixed; union counts a mixed gene once). Add the S1-14
   verification status of mixed models (`results/integrated/gene_models/r2_mixed_architecture_evidence.tsv`:
   verified / partly / untested) as an annotation column for the tags that have it, if the freeze writer supports
   per-tag annotation files; if not, extend `freeze_membership.py` minimally (annotation columns never enter the hash
   that defines the sets) with tests.
7. **Cut freeze 2** (only after tasks 1-6 are done and verified):
   `python -B workflow/lib/freeze_membership.py --check`; `--new-freeze freeze2 --annotation <file(s)>
   --require-same-sets`; `--check` must print OK freeze2; `tests/v2/test_family_membership.py` green.
   The frozen gene table must carry at least: fragment_flag, fragment_partner_status, fragment_partners,
   gene_group_id_r2, model_evidence_class_r2 (the "evidence class"), protein_prediction_status_r2, and the columns of
   tasks 5-6. Freeze 1 must stay archived as the freeze writer does it. Report: per-tag counts freeze 1 vs freeze 2
   (must be identical: tsol_wbps 42 OAF / 18 oncA-like / 3 mixed / 57 union), what changed (annotation columns, label
   cells), number of fragment flags by class among the 42 and among the 60, sha256 of the two frozen tables.
   Fragment-flag check the lead will repeat: among the 42 OAF models 4 proven_by_transcript, 1 probable, 2 possible;
   among 95 units 6 / 10 / 12 / 67; 16 units in class fragment_of_gene_split_across_contigs.
   Also answer in the report (figure team's question): freeze 1 listed no member gene for locus L084 although
   TsM_000120000 is its gene, and has 46 OAF loci without a gene model while the gene-model team graded 35 - explain
   both from the tables and fix what is a real inconsistency in the frozen LOCI table by an annotation column, not by
   changing the sets.
8. **Regeneration rows.** Deliver `final_integration_parts/regenerate_steps_additions_B.tsv` (same columns as
   `workflow/regenerate_steps.tsv`; do not edit that file - A1 owns it): the cheap, cache-only rows for the gene-model
   chain (11a), module 17 (10/20/21), the module-14 step you changed, and the relabel step of task 4 if it is a
   script, each with its pass (1+2 or 2), inputs and caches, and a statement that running it twice gives identical bytes.
9. Run `python -B workflow/repo_tools/check_outputs_consistency.py` at the end and report which known-stale rows your
   work removed and which remain (with the owning module).
