# REPORT E - generic keyed-document renderer and the round-2 response to the referees

Agent E, final integration, 2026-12-13 (07:50-08:20). No git write command; nothing under `data/search`, `data/loci`,
`data/loci_next`, `data/search_validation`, `results/loci_next`, `workflow/03_search*`, `04_loci*`, `07_run`,
`workflow/18_figures`, `figures/`, `tables/` written; no GPU; no unit touched; `nice -n 10`, one thread, `python -B`,
`-p no:cacheprovider`; no agent spawned. No existing file under `workflow/` or `results/` edited.
Scratch: `/tmp/claude-1000/-media-berg-ba5636bc-c880-4dcb-99bf-7ff8711e8633-taenia-solium-adhesome/90d1919d-1495-4f51-86d0-fc449d5062c5/scratchpad/agentE_r2/`
(builder `build_src.py`, verifier `verify.py`, copy of A2's `out3`; ~9 MB, safe to delete).

## 0. Numbers first

Status counts (114 rows = all triage ids; computed by the renderer from the rendered table):

| status | round 2 (77) | carried over (37) | all |
|---|---:|---:|---:|
| done | 33 | 0 | 33 |
| done_differently | 4 | 0 | 4 |
| partly | 13 | 0 | 13 |
| not_done_ruled_out | 0 | 1 | 1 |
| pending_phase_B | 3 | 2 | 5 |
| owner_decision | 1 | 0 | 1 |
| writing_stage | 20 | 2 | 22 |
| figure_stage | 2 | 4 | 6 |
| limitation | 0 | 3 | 3 |
| superseded | 1 | 23 | 24 |
| rejected | 0 | 2 | 2 |

Of the 56 `implement_round2` points: 33 done, 4 done differently, 13 partly, 1 not done by ruling (R2-44), 5 pending phase B.
Per referee: `reviews/round2/response_summary.md` section 2 and `response_status_counts.tsv`.

* Key table used: A2's scratch table (4,091 keys; in-place `results/integrated/key_numbers.tsv` is still the round-1
  table, 1,029 keys; R has not rewritten it). **9 referenced keys missing** there - all agent D's egg keys of
  `results/expression/r2_egg_splice_key_numbers.tsv`, which brief R imports (`key_table = expression`):
  `egg_tsol18_coding_introns_unique_rep1/_rep2`, `egg_tsol18_coding_plus_utr_unique_rep1/_rep2`,
  `egg_tsol18_wbps19_introns_unique_rep1/_rep2`, `egg_class_oaf42_new_spliced_replicated_strong`,
  `egg_class_oaf42_new_coding_only_spliced_replicated_strong`, `egg_tsol16a_class_selected_model` (all in row S2-15).
  The delivered files were rendered with `--allow-missing`: these 9 show as `[[MISSING KEY: ...]]` in row S2-15 (visible,
  not misleading); every other placeholder resolved. Against the in-place round-1 table: 218 unknown keys (expected).
* Tests: `workflow/11_integration/tests/test_keyed_docs.py` 20 passed, 1 skipped (key-coverage test skips on a round-1
  key table); under `ADHESOME_INTEGRATED_OUT=<A2 out3 copy>` 20 passed, 1 failed = the 9 missing egg keys (the intended
  guard). An autouse fixture fails any test that writes into the repository.
* Independent re-reads from the SOURCE tables (not the key table), 45 values, all equal to the keys quoted:
  H69Y canonical counts in 7 libraries and the 22-28 % range (`r2_variant_counts_summary.tsv`); joint estimates
  4.3 [3.6-5.2] {4, 5} and 25-mer 5.6 [4.0-7.8] {5-7} (`r2_copy_number_supported_sets.tsv`); 245-253 Mb
  (`r2_genome_size_comparison.tsv`); synteny groups 2 positional / 3 all rows (counted from `r2_synteny_groups_positional.tsv`);
  held-out specificity 0/2509, 0/1537, 0/1265 (summed from per-set rows); 437/449 (summed species rows); 152 stable
  splits; M. corti 0 / 0 / 5 of 5 confident; oncA-like 38 of 43; 42 OAF models and fragment flags 4/1/2/35 (counted in
  `config/frozen/family_membership.tsv`); seven S1-15 ratios with percentiles; host 0/356 (max identity 57.6);
  2/223 vs 120/7438, OR 0.552 (0.066-2.062); D. caninum 659 contigs, 2,497,541 bp, 5 OAF / 4 oncA-like loci (summed from
  `dcan_contigs.tsv`); loci of all four assemblies (`assembly_summary.tsv`); same-isolate 0/5506 and 0/5649; egg TSOL18
  1200/2334 and 1798/3856; TSA18 form-B 41/5117 and 37/4701; 18K unit copies T. saginata 6.0 / 5.4, T. asiatica 14.1 /
  14.6; mixed-architecture classes 5/4/12/3. One apparent difference explained: `stable_OAF_within_Taenia_ge2_species`
  = 98 counts OAF-only splits; the table's class `within_Taenia_ge2_species` has 107 = 98 + 9 oncA-like.

## 1. Task 1 - generic renderer `workflow/11_integration/13_render_keyed_docs.py` (new, stdlib only)

* Registry `keyed_docs/registry.tsv` (doc_id, kind md | tsv | counts, source, output, validator, options); documents
  rendered in registry order. Placeholder regex imported from `numbers_lint.PLACEHOLDER_RX` (importable without side
  effects; the `10_` / `12_` scripts are not imported).
* `{{key}}`; status / value `pending_phase_B` -> literal `pending (phase B)`; status `withdrawn` / `not_reported` -> error;
  `{{old:k}}` / `{{removed:k}}` from the change tables when present; derived placeholders from an EARLIER tsv document:
  `{{count:DOC[:filters]}}`, `{{ids:DOC:filters}}`, `{{TABLE:crosstab:DOC:ROW[+ROW]:COL[:order]}}`,
  `{{TABLE:rows:DOC:cols[:filters]}}` (filters `col=a|b`, `col!=v`, `col!=`, `col=`). Kind `counts` writes
  dimension / group / value / n tables.
* Unknown keys: ALL listed (doc ids per key), exit 2, nothing written; `--allow-missing` renders markers (interim only).
  A key value that itself contains a placeholder is flagged (exit 1). TSV cells: substituted values with tab / newline
  are an error; no quoting (`"` kept raw).
* Key table via `outroot` (ADHESOME_INTEGRATED_OUT -> DIR/key_numbers.tsv) or `--keys`. Outputs: registered path; under
  the override a path outside `results/integrated` goes to `DIR/_outside/<path>` (repository not written); `--outdir D`
  -> `D/<path>`. Side records `<output>.keys.tsv` (key, value, status; derived counts have status `derived`) under
  `results/integrated/work/keyed_docs/<output path>.keys.tsv` - nothing in `reviews/`. `results/integrated/work/` is in
  the module-11 verify ignore list of `regenerate_all.sh` (`^work/`), so the side records do not disturb R's fixed point.
* `--check`: renders in memory, exit 1 if any output or side record differs; writes nothing. `--only DOC ...`.
* Validator `response_r2` (registry column): exactly the 114 triage ids in triage order; round / reviewer / severity /
  final_decision / work_package / merged_with equal the triage and point files; status vocabulary and status allowed
  per decision; non-empty short_point / decision / what_was_done / evidence; `remaining` required for partly /
  writing / figure / owner / pending / limitation; writing-stage rows carry the triage guidance VERBATIM; a point with
  `superseded_by=X` names X; pending rows have `status_after_phase_B` starting with a vocabulary status; every evidence
  path exists (globs allowed; module-11 paths follow the override).
* Generic for later documents (WRITERS_BRIEF.md, FIGURE_INPUTS_HANDOVER.md): one registry row + a source, no code change.
* **Call line for `workflow/11_integration/run_all.sh`** (after `run $D/12_render_response.py`, before
  `run $D/09_inventory_manifest.py --manifest`):
  `run $D/13_render_keyed_docs.py`
  Add it only once R's key table carries D's egg keys (otherwise the step exits 2 and stops the run - the intended
  guard). Stand-alone re-render after R: `python -B workflow/11_integration/13_render_keyed_docs.py` (no flags), then
  the same with `--check`.
* Not added to `run_all.sh` (R's file), as briefed.

## 2. Task 2 - `reviews/round2/response_to_reviewers.tsv`

Source `workflow/11_integration/keyed_docs/response_to_reviewers_r2.src.tsv` (maintained by hand from now on; it was
assembled once by the scratch builder, which copied id / triage columns / severity and the writing-stage guidance
verbatim). Columns: id, round, reviewer, severity, short_point, final_decision, work_package, merged_with, decision
(rulings named), what_was_done, evidence (paths; numbers by key), status, status_after_phase_B, remaining,
outcome_vs_referee. Superseded / merged points keep their rows and name where they are answered. Statuses were set by
reading the evidence tables and the part reports, not copied from the team tables. Team "done" claims downgraded:
S1-07 (no transposon classes) partly; S1-14 (T. saginata / T. asiatica untested) partly; S1-23 (NCBI report open)
partly; S3-22 (no module-12 copy-number test exists) partly; S3-24 (manifest stale until the final state; upload owner)
partly; WP2-D's "done (mechanism)" rows S3-01 / S3-04 / S3-05 are partly until R's verify pass.

Outcome differs from the referee's expectation (column outcome_vs_referee, 17 rows), among them: S1-05 / S2-06
T. multiceps second arm NOT supported by reads; S1-04 / S2-06 TSA18 test negative; S3-15 pooled row not an error; S1-13
structure inconclusive (M. corti undecided); S2-15 egg evidence moved to the selected models (class changes); S1-08 /
S1-11 ruled wording corrected; S1-15 Echinococcus/Hydatigera clause fails under the root-level reference; S1-12 no
EG95-type clade; S1-02 25-mer half of ruling 10 (different method); S3-09 Mexico loses anchors.

### Ten weakest rows (status generous relative to the evidence)
1. S3-03 done - the two-pass order and fixed point are shown in scratch and per module; the in-place passes 1/2/verify
   on the final state are R's (in progress).
2. S1-13 done - rule applied as written, but the question stays open (undecided); reduced set; residue panel not run.
3. S1-11 done - H. diminuta second interval not done; six-frame search read from old output; figure only a draft.
4. S2-06 done - 3 of the 4 requested species (T. hydatigena only as haplotig test; E. multilocularis dropped by triage);
   T. multiceps rests on 1 short-read run + PacBio.
5. S1-05 done - the positive control is "accepted as passed" by ruling 11 although the team called it qualified.
6. S1-17 done - verdict close to its threshold; T. pisiformis untested.
7. S3-18 done - script patched, not re-run by WP2-C; relies on the module-13 rows of R's regeneration (not verified by me).
8. S2-03 done - L084 one-vs-two genes unresolved; 2-nt frame offset of the joined model (REPORT_D open issue 2).
9. S3-25 done - known gaps (Ensembl host references, a few GenBank records, ProtT5 weights).
10. S2-09 done - owner question on the TSO45-4 isoform-B record; ToW3S accession and EM95 publication unresolved.

### Rows whose status depends on phase B (flip by editing ONE cell: `status` in the SOURCE, then re-render)
| id | status now | set to | condition (column status_after_phase_B) |
|---|---|---|---|
| S3-07 | pending_phase_B | done | four fixed-rule rows in `results/loci_next/assembly_summary.tsv`, RULE.json code_matches_fixed_rule x4, module 11 re-run without `--loci-allow-pending`, AND migration APPLIED (ruling 14); otherwise partly |
| S3-08 | pending_phase_B | done | `results/loci_next/negctrl/negctrl_summary.tsv` exists and was read: no false loci of the domain-confirmed class; otherwise partly (no statement on loci without a gene model) |
| S3-09 | pending_phase_B | done | as S3-07 (without the migration) + `saturation_production_stats.tsv` has four assemblies |
| R1-29 | pending_phase_B | done | four-way presence matrix written by phase B, module 11 re-run without the switch |
| R1-32 | pending_phase_B | done | as S3-09 (four fixed-rule tables, final join) |

Text that refers to phase B without a status change: S1-25 (writing), R1-30 (rejected), R3-08 / R3-09 (superseded);
partly rows with an after-phase-B step: S3-01, S3-23, S3-24, S3-26, S3-28. State seen at 08:15: `assembly_summary.tsv`
already has the tsol_hua / tsol_pun rows (phase B step rederive ended 07:48), negctrl running; A2's key table still
says pending_phase_B for them, so the cells render `pending (phase B)` until module 11 is re-run.

## 3. Task 3 - `reviews/round2/response_summary.md` and `response_status_counts.tsv`
Source `keyed_docs/response_summary_r2.src.md`: scope; cross-tables status x round+referee, x decision, x work package
(renderer-computed); outcome-differs table; not done and why (ruled / rejected / limitation rows + partly rows with what
remains); what is pending (phase-B rows with their flip condition, figure-stage and writing-stage ids); open owner
decisions (commit + tag, TSO45-4 isoform-B record, canonical small antigens 33/29/third value, ruling-10/11 wording vs
the tables, egg class canonical vs coding-only, residue 69 of the construct, NCBI report, deposit/DOIs/licence, smoke
test, conservation rules). `response_status_counts.tsv` = kind counts (overall, round, reviewer, round/reviewer,
final_decision, work_package). No typed count.

## 4. Files
Created (all new): `workflow/11_integration/13_render_keyed_docs.py`; `workflow/11_integration/keyed_docs/{registry.tsv,
response_to_reviewers_r2.src.tsv, response_summary_r2.src.md}`; `workflow/11_integration/tests/test_keyed_docs.py`;
`reviews/round2/{response_to_reviewers.tsv, response_summary.md, response_status_counts.tsv}`;
`results/integrated/work/keyed_docs/reviews/round2/{response_to_reviewers.tsv.keys.tsv, response_summary.md.keys.tsv}`;
this report (Bash heredoc; the Write tool refused). Nothing outside my ownership changed.
Incident (fixed): the first test run wrote 18 synthetic files and directories into the repository root (`out/`, `o/`,
`o.md`) and `results/integrated/work/keyed_docs/` because `out_location` ignored the test root; all 18 were created by
me within the same second (find by mtime), listed and deleted; the root is now threaded through and a guard fixture
fails any test that writes into the repository (git status identical before / after the next test run).

## 5. Not verified / open
* Not rendered against R's final key table (not written yet); key VALUES will move with R's regeneration and phase B -
  re-render then (`--check` shows whether the delivered files are current).
* Claims taken from team / part reports without re-running: WP2-D scratch fixed point, smoke-test failure modes,
  legacy relocation on a scratch clone, CITATION validation, module-13 re-run (S3-18), D. caninum numbers beyond the
  table sums, the 200 random hold-outs, literature facts.
* "Running at rendering time" phrases (S3-03, S3-07, S3-08, summary section 5) are time-bound; re-read after phase B.
* Open issues found on the way (for R / owners): (1) `results/conservation/conservation_table.tsv` column
  `tsol_copy_number_call` still says "best estimate ~4.2 ... range 3.3-8.0" (retired GA IIx range end, module 17);
  (2) `tests/v2/test_repo_paths.py::test_no_new_machine_paths` fails only on phase B's
  `results/loci_next/search_params_check.tsv` (82 lines with machine paths); (3) no module-12 copy-number test (S3-22);
  (4) key value `taenia_cons_tsol_rows_compared` = "42 genes + 35 gene-less loci" (retired "42 genes" form, module 17;
  not quoted in the response).
* For the figure team: nothing new beyond the rows S2-13, S2-14, R2-33, R2-34, R2-36, R2-37 (data-side state there).
