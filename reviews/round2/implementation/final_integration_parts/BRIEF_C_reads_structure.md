# Brief C - modules 12 (reads), 15 (structure), 18 (figures: paths only): patches, ONE value per quantity, key tables

Read first: `COMMON_RULES.md` (this directory; binding). Then: `reviews/round2/implementation/team_reads_locus.md`
(all of it, esp. sections 1, 2, 6, 8, 9), `results/read_based/SUMMARY.md`, `results/read_based/r2_consistency_report.tsv`,
`r2_superseded_files.tsv`, `r2_old_vs_new_headline_numbers.tsv`, `workflow/12_reads/README.md` section "Round 2
additions"; `reviews/round2/triage/orchestrator_rulings.md` rulings 10-13 (BINDING wording of TSOL18 copy number,
cross-species copy number, "variants are copies", genome size); `reviews/round2/implementation/team_figures.md`
section 6 items 1-4; `reviews/round2/implementation/team_family_structure.md` (structure rows of section 1, S1-13);
`reviews/round2/implementation/team_reproducibility.md` section 6 (patches).

## Your ownership
`workflow/12_reads/**`, `results/read_based/**`, `workflow/15_structure/**`, `results/structure/**`,
`workflow/18_figures/**` ONLY for (a) the machine-path patch and (b) the `inputs.tsv` path row named below,
`workflow/repo_tools/abs_path_audit.py` (machine path only), the allow-list entries of modules 12/15 in
`tests/v2/test_family_membership.py` (agent B edits the same file for other modules: make minimal, line-local edits,
re-read the file immediately before editing).
Other agents: A1 (module 11 core, `workflow/regenerate_*`), B (modules 10/14/17, gene models, `config/frozen`:
freeze 2 will be cut during your work - `freeze_id` flips to `freeze2`, sets and counts are identical).

## Tasks
1. **Patches** (`reviews/round2/implementation/wp2d_parts/patches/`; dry-run first; adapt by hand if a file moved on):
   `module12_membership_loader.patch`, `s323_abs_paths_module12.patch`, `module15_membership_loader.patch`,
   `s323_abs_paths_module15.patch`, `s323_abs_paths_module18.patch`. Also remove the machine paths the guard
   `tests/v2/test_repo_paths.py::test_no_new_machine_paths` still finds in `workflow/12_reads/76-78_*.py`,
   `workflow/repo_tools/abs_path_audit.py` and anywhere in modules 12/15/18 (resolve through `config/paths.yml` /
   `workflow/lib/adhesome_paths.py` as the other modules do); the guard must pass for your modules. In
   `workflow/18_figures/inputs.tsv` repoint the row `loci_validation` from `results/loci/loci_validation/*.tsv` back
   to `results/loci_validation/*.tsv` (the lead moved the folder back to its tracked path). Remove the module-12/15
   entries from `ALLOW` in `tests/v2/test_family_membership.py` once the scripts use the loader.
   After the loader patches: show that `workflow/15_structure/02_select_sets.py` selects the identical sets
   (no new structure prediction - GPU is forbidden), and that module 12's locus list / targets are identical.
2. **ONE value for every quantity that differs between read tables - start with H69Y.** The figure team found
   three source tables with different Y69/H69 fragment counts for the same library (e.g. Peruvian paired-end 56/22,
   57/24, and the report's 22/78; Peruvian genotype 2 13/0 vs 15/0 (report: 0/13, 0/16 without the base-quality
   filter); Zambian run 12/0 vs 17/0; egg libraries 0/134 vs 0/122 and 0/12). Find the tables
   (`published_variant_read_support.tsv`, `r2_variant_counts_all_material.tsv`, `r2_variant_counts_summary.tsv`,
   `r2_fig_variant_fractions.tsv`, `r2_copy_number_inputs.tsv`, `af_depth_compatibility.tsv`, `named_antigen_site_matrix.tsv`, ...),
   find WHY they differ (fragments vs reads, duplicates in/out, base-quality filter, mapping-quality filter,
   which position/strand, H count vs total), and then:
   - define the CANONICAL counting filter in writing (`results/read_based/r2_variant_count_definition.tsv` +
     a paragraph in `SUMMARY.md`): the one the read team's report and the joint likelihood use (fragments, with the
     stated base-/mapping-quality and duplicate handling) unless the evidence says another is right;
   - write `results/read_based/r2_variant_count_reconciliation.tsv`: one row per library x site x source table:
     counts, filter of that table, difference from canonical, explanation;
   - make every CURRENT table that states the same quantity agree with the canonical value, by re-running its
     generating script with the canonical filter if that is cheap and cache-only (BAMs exist; counting reads at a few
     sites is cheap), or, where a table deliberately holds a different quantity (e.g. no base-quality filter as a
     sensitivity), rename its columns / add a `count_definition` column so that it is clearly labelled as a different
     quantity. No table may leave two unlabeled values for "Y69 fragments in library X".
   - do the same audit for the TSOL16 A/B-type pair, the TSO45-3A/5A-type counts and the egg-library counts, and
     scan `r2_consistency_report.tsv` and `r2_key_numbers.tsv` for any other quantity stated with two values
     (TSOL18 unit copy number per library by depth vs by 25-mers are DIFFERENT, labelled methods - fine; two
     different values under one definition are not).
   Report the cause of each difference and the canonical numbers per library (they should reproduce: 53/238, 8/30,
   5/18, 22/78, 19/77; 0/13; 0/12; 0/134 with 0/31 spliced - if they do not, say what is right and why).
3. **Read key table hygiene** (`results/read_based/r2_key_numbers.tsv`, built by `workflow/12_reads/90_r2_key_numbers.py`;
   2,171 keys; columns name, value, value_raw, definition, source_file, selector, libraries_or_species, status, supersedes):
   - no key may state a single integer TSOL18 or TSOL16 copy number as THE estimate, and no range may end at a GA IIx
     value (6.5 / 8.0): such keys are removed or restricted to "GA IIx library only" in name and definition;
     the withdrawn `readcn_tsol18_unit_compatible_N_all_libraries`-type key must not exist; per-N likelihood rows
     and supported SETS ({4, 5}) are fine;
   - add (from tables, never typed) the headline keys the rulings need, if missing: ruling 10 - joint estimate 4.3
     and interval 3.6-5.2 across five libraries, supported set {4,5}, "three Illumina libraries alone" 5-7 and "without
     the GA IIx library" 4-7, arrangement observables (HT junction copies, unit-to-flank, flank copies, spacer length,
     model fit 50/52 and 53/54); ruling 11 - T. multiceps short-read 25-mer range 5.8-7.8, long-read depth 5.3-6.0,
     max consecutive head-to-tail units on one molecule 6, assembled units, the fact "second arm not supported by
     reads", number of libraries per species (2), and an explicit control verdict row
     `positive_control_tmul = accepted_as_passed_with_caveat (orchestrator ruling 11, 2026-12-13)` in the table the
     figure gate reads (find it: `workflow/18_figures/reports.tsv` / `inputs.tsv` rows `xsp_copy_number_verdict`,
     `tmul_longread_headlines`) - the caveat text must travel with it; ruling 12 - TSA18: one of two forms only
     (the general "copies mistaken for alleles" claim stays a hypothesis); ruling 13 - genome size 245-253 Mb
     (21-mer spectrum, complete Peruvian run), 190-236 Mb (depth-implied), 122.4 Mb assembled;
   - the script must be idempotent (run twice: identical bytes) and every value must come from a table.
   Deliver the list of removed / renamed / added keys (`final_integration_parts/read_keys_changes.tsv`).
4. **`results/read_based/SUMMARY.md` and the six `r2_*_headlines.md`** must follow rulings 10-13 exactly and contain
   no retired wording (COMMON_RULES list); numbers in them must equal the keys. Wording of ruling 10: "4-5 complete
   units per haploid genome by the joint estimate across five libraries (4.3, 3.6-5.2)" ALWAYS together with "the three
   Illumina libraries taken alone give 5-7 (4-7 without the GC-biased GA IIx library)".
5. **Regeneration of module 12 from caches.** `workflow/regenerate_steps.tsv` has the rows 12.10, 12.12, 12.13,
   12.16 (never tested: they write beside 14 GB of read caches; 12.12 peaks ~8.5 GB RAM) and lacks step 55 (must
   run after 16, which still writes the round-0 `family_dosage.tsv`), 56/57/59 if they are cheap table steps, and
   90-92. Establish the correct cheap, cache-only chain and its order; run it ONCE in place at one thread, nice 10
   (check free RAM first; if any step would exceed ~20 min, stop and report), and prove a fixed point: md5 of every
   file under `results/read_based/` before and after - any difference must be explained (and should be none apart
   from a freeze-id stamp). Deliver `final_integration_parts/regenerate_steps_additions_C.tsv` (same columns as
   `workflow/regenerate_steps.tsv`; do NOT edit that file - A1 owns it) with the rows to add/replace for module 12
   and for module 15 (`15.select_compare_verdict` is `manual` today: say whether 02/05/06/07 are cheap and
   cache-only and can become a normal row), with measured wall time and peak RSS.
6. **Structure key table.** Write `workflow/15_structure/08_r2_key_numbers.py` ->
   `results/structure/r2_key_numbers.tsv` (columns name, value, definition, source_file; every value read from the
   tables in `results/structure/`): set sizes and confident counts per class, predictor check (median TM, n pairs),
   calibration (AUC, thresholds t_hi / t_lo, n), candidate outcomes (Delta range, 0 OAF-like / 0 generic-like /
   5 undecided / 1 no confident model), oncA-like (38 of 43 generic-like, Wilson interval, AUC 0.756), verdict strings
   ("undecided by structure"; "not closer to OAF than to generic FnIII"), GPU burst facts, sha256 of
   `DECISION_RULE.md`. Check `results/structure/SUMMARY.md` against it (numbers equal; no retired wording).
7. **For the figure agent (later):** write `final_integration_parts/reads_superseded_vs_figure_inputs.tsv`: every
   row of `workflow/18_figures/inputs.tsv` / `reports.tsv` that points at a file listed in
   `results/read_based/r2_superseded_files.tsv` (or at a table corrected after 20:50 on 12 Dec, or at a column you
   renamed in task 2/3), with the replacement file/column. Do not edit figure scripts or `inputs.tsv` beyond task 1.

Memory: check `free -g` before module-12 steps; the search and GROMACS are running. Never run two heavy steps at once.
