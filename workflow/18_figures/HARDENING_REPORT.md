# Hardening of the figure/table build after the 17:53 host restart (2026-12-12, 18:00-18:25)

Scope: `workflow/18_figures/` minus the concurrent coders' figS5/S6/S7/S11/S12 files (untouched; not in the manifests
yet). Nothing committed or moved by hand; two full builds (strict, then `--draft`) after all edits.

## 1. Machine paths
- Wrong: 11 figure scripts `sys.path.insert(0, "/media/.../workflow/18_figures")`; `build_all.sh`, `Makefile` sourced
  `/home/<user>/anaconda3/...`; `inventory/check_inputs_tsv.py` default REPO; skeletons in `CONTRIBUTING.md` s. 3,
  `figstyle/API.md`, docstrings of `figio.py` / `tablelib.py`, `FIGURE_CODER_GUIDE.md`; outputs: the validator wrote the
  absolute directory into `figures/*/validate_report.tsv`; two archived `figures/superseded/*/Fig6.lint.json` carry a
  scratch-script path (debug render of a coder).
- Changed: fig2, fig3, fig5, fig6, figS1, figS2, figS3, figS4, figS8, figS14, figS15 (`HERE = Path(__file__).resolve().parent`);
  `build_all.sh`, `Makefile` (conda via `workflow/lib/paths.sh` -> `adhesome_activate adhesome`, i.e. `config/paths.yml`,
  `ADHESOME_CONDA_BASE`, conda on PATH or `$CONDA_EXE`; tested from an `env -i` shell); `check_inputs_tsv.py` (root
  from its own path); `figstyle/validate.py` (repo-relative directory in the report); docs above; new
  `figures/.gitignore` (`superseded/`: build archive, not a commit candidate). tables/ and derive/ had no machine path.
- The failing locus-layer test was this guard (`test_no_new_machine_paths`, cause: our scripts). Now ours are clean.

## 2. Report gate
- `figio.require_report(team)` + `figio.reports()`, `figio.gates()`; registry `reports.tsv` (team, path, note; row
  `reads_locus` -> `reviews/round2/implementation/team_reads_locus.md`, absent today). Strict: `PendingInput("report:reads_locus",
  "team report not yet written: ...")`; `FIG_DRAFT=1`: `mark_draft` (never FINAL), reason in status json (`reasons`,
  new `report_gates`) and BUILD_STATUS_draft. `figio.py --check` shows the gate per product.
- Gated set computed by the new `inventory/script_inputs.py --read-based` (string constants of each script = registry
  names, helper functions, derived-table sources transitively): Fig1, Fig3, Fig4, FigS8, FigS9, FigS10, FigS13,
  Table1, Table2, Table3, TableS2 (key_numbers_tmul_pacbio), TableS11, TableS12, TableS13, TableS14, TableS15.
  The call is the first statement of `main()` in all 16 scripts.
- Tests (tests/test_infrastructure.py): strict/draft/present gate in process and as a script, `--check` output, build
  with gate + NOT SCRIPTED + both status files + `--skip`, and a static test that every read-based script of the real
  repository calls the gate first.

## 3. Registry (`inputs.tsv`; backup `inventory/inputs.tsv.bak_20261212T180848`; curation re-read the file before
writing; no concurrent rows had been appended; 217 -> 211 rows)
- Duplicate `xsp_kmer_qc` merged (required columns united). `model_evidence_classes_r2`: `gene_group_id_incl_probable`
  -> `gene_group_id`, required columns = union of the work-around rows; `_v2` and `_s16` removed; scripts table3,
  tableS3, tableS16, fig5_gene_models, figS14_other_gene_structures switched to the canonical row. `gene_groups_r2`:
  renamed columns fixed (`gene_group_id`; no script loads it).
- Pathless placeholders removed in favour of the delivered rows: `accession_table` (-> `public_data_accessions`),
  `joint_copy_number_estimate` (-> `joint_copy_number_supported_sets`), `mixed_architecture_check` (-> `_r2`).
- Pointed at landed files: `collapsed_by_class` (r2_collapsed_composition.tsv, S1-07), `conservation_columns`
  (results/conservation/named_antigens_conservation.tsv, S2-19), `kmer_copy_number_all_loci` (r2_kmer_copy_number_loci.tsv,
  S1-03; written 17:52 inside the kill window -> `not_before` 17:54), `xsp_copy_number` (r2_xsp_named_type_copy_number.tsv).
  The last two keep the columns their scripts were written for, so they are PENDING "lacks required columns" (honest:
  the delivered layouts differ). Still without a file: `kmer_spectrum` (candidate: `spectrum_hist` column of
  r2_kmer_qc_tsol.tsv, 17:52, not assumed), `stage_timing`, `published_results_columns` (nomenclature_literature_facts.tsv
  is not per-member), `fragment_flags_freeze2` (needs freeze 2).
- `used_by` generated from the scripts (`script_inputs.py --used-by`); entries naming products without a script yet
  (S5-S7, S11, S12, S17-S20) kept. `status` = `figio --check` (27 rows changed). `check_inputs_tsv.py`: 0 errors
  (unused rows and pending-on-columns rows are now warnings); `figio --check`: no registry error.
- tables.tsv / figures.tsv `inputs` columns renamed accordingly (Table1 + published_variant_read_support).

## 4. Membership loader
No script in this directory reads a module-10 member table (proteome_family_members, proteome_oncA_like,
family_union_genes, family_loci*, locus_membership_r1*); `tests/v2/test_family_membership.py` passes. Registry row
`family_loci_r0` (results/antigen_family/family_loci.tsv) is loaded by nothing (left, flagged unused).

## 5. Tables
- Table 1: "read counts at variant sites" from `published_variant_read_support` (rule of Fig 1C: a `<run>_q0_depth`
  column with reads), asserted equal to `tsol18_locus_variants` for the genomic libraries; egg row now "yes".
- Table 2: two rows per locus (depth, k-mers) "joint estimate with a library term" from
  `joint_copy_number_supported_sets` (primary tau, same variants as Fig 4A; TSOL18 note "refers to the unit body
  (contig_01408:1-4,609)"); asserted equal to Fig4_data.tsv (test render: 8 of 8 equal, e.g. unit 4.59 (3.59-5.87)
  depth, 5.59 (4.04-7.76) k-mers). Every range now over "the four interpretable libraries other than GA IIx"
  (genes >= 1.5x, collapsed share, genome size); GA IIx stays its own column; footnotes updated.
  Table 2 is nevertheless PENDING in both modes (see 8): `family_dosage` was regenerated upstream at 17:33 with new set
  names; table2.py now refuses to guess a mapping (PendingInput) instead of crashing (it was ERROR in the first draft run).
- Every other table renders as before (statuses below).

## 6. Builds (strict 18:09, draft 18:13; Table2/Fig4 re-run 18:17)
| product | strict status: reason | draft rendered |
|---|---|---|
| Fig1, Fig3, FigS8, FigS10, FigS13 | PENDING: report:reads_locus (+ FigS10 kmer_spectrum pending) | yes |
| Fig4 | PENDING: report:reads_locus; copy_number_overview STALE (S1-18 re-join) | yes |
| FigS9 | PENDING: report:reads_locus; copy_number_all_loci STALE, k-mer table pending | yes |
| Fig2 | STALE: family_counts_by_species, key_numbers older than freeze1 | yes |
| Fig6 | STALE: intron_support_by_stage (module 06) older than freeze1 | yes |
| Fig5, FigS14 | DRAFT: freeze1 is not freeze2 | yes |
| FigS1, FigS2, FigS3, FigS4, FigS15, FigS16 | FINAL | (final) |
| FigS5, S6, S7, S11, S12, S17, S18, S19, S20 | NOT SCRIPTED | no |
| Table1, Table3, TableS2, TableS12, TableS13, TableS14 | PENDING: report:reads_locus | yes |
| Table2 | PENDING: report:reads_locus; draft: family_dosage set names changed | no |
| TableS11 | PENDING: report:reads_locus; draft: kmer_copy_number_all_loci layout | no |
| TableS15 | PENDING: report:reads_locus; draft: xsp_copy_number layout | no |
| TableS23 | PENDING: results/loci_next/r2_key_numbers.tsv.lock present | no |
| TableS3, TableS16, TableS22, TableS24 | DRAFT: freeze1 is not freeze2 (S3 also fragment flags) | yes |
| TableS26 | DRAFT: stage_timing pending (third file) | yes |
| TableS4, TableS18, TableS19, TableS20, TableS21 | STALE: pre-freeze / pre-not_before module tables | yes |
| TableS1, S5, S6, S7, S8, S9, S10, S17, S25 | FINAL | (final) |
No ERROR in either mode (after the Table 2 fix). Totals strict: FINAL 15, DRAFT 7, STALE 7, PENDING 17, NOT SCRIPTED 9.
- Checked: no file of a non-FINAL product in `figures/final` or `tables/` (script over BUILD_STATUS.tsv: 0 violations);
  `figstyle.validate`: final 17 ids, 0 failing, draft 0 failing; `check_numbers.py`: 42 lint files, 0 problems;
  `figures/legends.md`: status table of all 26 figures, missing fragments S5-S7, S11, S12, S17-S20.
- Kill window: every product re-rendered; the only remaining files from 17:45-17:54 are hand-written
  (`figures/legends/Fig5.md`, `QA_LOG.md`, `gene_model_draw.py`): read, complete, compile. PNGs of Fig1, Fig2, Fig4,
  Fig5, FigS14 opened after the rebuild: complete, unchanged in content (Fig 1C ticks both egg libraries).

## 7. Build machinery (documented in README_build.md)
`BUILD_STATUS.tsv` (strict) + `BUILD_STATUS_draft.tsv` with cross-mode columns (`draft_status`, `draft_rendered`,
`draft_outdir`, `draft_reason`, `draft_time` / `strict_status`, `strict_reason`, `strict_time`); PENDING/STALE rows list
all other non-READY inputs (static reading); NOT SCRIPTED rows from figures/plan; `--skip IDS`; legends built after
the status files.
## Tests
`pytest tests/v2/test_repo_paths.py tests/v2/test_family_membership.py workflow/18_figures/tests`: 191 passed,
1 skipped (no pyyaml), 1 failed: `test_no_new_machine_paths`, now only for `workflow/12_reads/76_tmul_reconcile.py`
(read team). No __pycache__ / .pytest_cache left in our directories.

## 8. Upstream problems (reported, not fixed)
1. `workflow/12_reads/76_tmul_reconcile.py` hard-codes a machine path (guard test) - WP2-B.
2. `results/read_based/family_dosage.tsv` (17:33) has new sets (all_OAF_88, OAF_only_architecture 81,
   OAF_mixed_architecture 7, oncA_like_38, tiers, multimap groups): neither the frozen count classes nor the earlier
   list. Frozen tsol_wbps loci: OAF_only 89, no OAF_oncA_mixed locus, oncA_like_only 38 -> 88 vs 89 OAF loci and an
   "architecture" mixed class that is not the freeze's mixed class. Read team to state the mapping; then table2.py.
3. Files written by the read team at 17:41-17:52 (r2_kmer_copy_number_loci, r2_kmer_qc_tsol, r2_kmer_vs_depth_summary,
   r2_family_dosage_kmer_all_species, r2_tmul_array_reconciliation 17:49 ...) fall in or next to the kill window:
   re-generation to be confirmed by WP2-B.
4. Delivered layouts differ from the schemas Table S11 / Fig S9 (k-mer copy number per locus) and Table S15
   (cross-species copy number) were written for: the scripts must be adapted (figure/table coders) or the team must
   deliver the agreed columns.
5. `results/loci_next/r2_key_numbers.tsv.lock` still present (Table S23 PENDING).
6. Pre-freeze module tables keep Fig2, Fig6, Tables S2, S4, S18-S21 STALE (modules 06, 08, 09, 11, 13, 14 regeneration).
