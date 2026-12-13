# Final integration, part C2 (module 12 follow-up; module 15 fixed point): report

Agent C2, 2026-12-13 06:15-08:00. COMMON_RULES kept: no git write command; production search, `data/search/`, `data/loci/`,
`workflow/03_search|04_loci|07_run`, `results/loci_next/` and both systemd units untouched; no GPU; nice 10, one
compute process (brief read-only greps / a 4-s pytest beside the chain); no further agents; nothing under
`workflow/18_figures/` or `figures/` edited. Scratch (baselines of results/read_based, workflow/12_reads and
15_structure at task start; md5 lists of every pass; chain logs; recount scripts):
`/tmp/claude-1000/-media-berg-ba5636bc-c880-4dcb-99bf-7ff8711e8633-taenia-solium-adhesome/90d1919d-1495-4f51-86d0-fc449d5062c5/scratchpad/c2/`.

## 0. Numbers first
* TSOL18, three estimates (unit body contig_01408:1-4609; joint likelihood, library random effect tau = 0.343; 95 %
  PROFILE-likelihood interval = N within 1.92 log-likelihood units; supported set = integers within 1.92), each stated once:
  (a) depth + Y69 read fraction (beta-binomial, rho = 0.0175), five libraries: **4.28 [3.56-5.20], set {4, 5}** -
  `r2read_jl__TSOL18_unit_body__depth_allele_fraction_five_libraries__continuous_N` / `__supported_set`;
  (b) depth only, five libraries: **4.59 [3.59-5.87], {4, 5}** - `..._depth_five_libraries__*`;
  (c) 25-mers (mapping-free), three Illumina libraries: **5.59 [4.04-7.76], {5-7}** - `..._k_mers_three_Illumina_libraries__*`;
  (c') 25-mers, two Illumina without GA IIx: **5.06 [3.43-7.47], {4-7}** - `..._k_mers_two_Illumina_libraries_without_GA_IIx__*`.
  All four re-derived independently from `r2_copy_number_inputs.tsv` (own code): identical to the last digit.
* Ruling 10: its NUMBERS each match a defined estimate, its WORDING does not one-to-one: "4-5 ... (4.3, 3.6-5.2)" = (a) but
  the observables (depth + Y69 fraction) are not named and (b) has the same set; "the three Illumina libraries taken alone
  give 5-7 (4-7 ...)" = the supported sets of the 25-mer estimates (c)/(c'): a different METHOD as well as library set; no
  depth estimate on the Illumina libraries exists. Sentence the tables support (now key `r2read_headline_tsol18_copy_number`,
  SUMMARY, 3 notes, checked by 91): "4-5 complete units per haploid genome by the joint estimate from read depth and the Y69
  read fraction across five libraries (4.3, 3.6-5.2); the mapping-free 25-mer estimate from the three Illumina libraries
  taken alone gives 5-7 (4-7 without the GC-biased GA IIx library)". One page: `ruling10_estimate_check.md`.
* T. multiceps 0.95 vs 0.79: same estimator (median read copies per assembled copy, 25-mers, run SRR3103080), different
  FEATURE: 0.79 (0.7909-0.7949) = locus SPAN (1,145 bp; the quantity of the named-type sum 9.5, nulls 10.8-13.2 / 8.0-16.3
  and of the locus calls) = canonical; 0.95 (0.9402-0.9487) = CDS union only (396 bp; sum 11.4) = another quantity (the
  figure took the CDS rows). 11 of the 12 loci have no assembly-unique 25-mer: a per-locus value is the family's read copies
  shared equally, not 12 confirmations. Keys `r2read_xsp_tmul_18K_per_locus_span` / `_CDS_only`; table
  `r2_xsp_per_locus_feature_comparison.tsv` (27 species x run x named-type rows; named-type sum == span sum in every row).
  Other T. multiceps quantities unchanged and consistent: OAF sequence dosage 1.12; array units short-read 5.8-7.8, long-read
  5.3-6.0, assembled 9.7 (two arms), max 6 consecutive HT units.
* Genome size: `r2_genome_size_comparison.tsv` (38 rows; reported 245-253 Mb 21-mer spectrum / 190-236 Mb depth / 122.4 Mb
  assembly; GenomeScope2 247-249 Mb 'beside'; 18 'not used' rows with reason; published values 'not checked'); new key
  `r2read_headline_genome_size_genomescope2_Mb` = 247-249. No current file under results/read_based said "not checked against
  a k-mer spectrum" (only `figures/legends*` do: figure team).
* TSA18: `r2_tsa18_evidence_table.tsv` = 2 forms x 2 T. saginata runs x 2 methods (8 rows, `count_definition`, `cell`, `key`).
  Mapping: form B 41 / 5,117 and 37 / 4,701 fragment-sites (0.008), of which 39 / 36 at intron site D008 (a variant among
  the form-A copies), 2 / 1 elsewhere; linked fragments 865 / 815 all A, 0 all B. 25-mers: form A 245 specific, 5.7 / 5.1
  copies; form B 701 specific, median 0 reads (0.0 copies), 5 / 12 with >= 1 read; the 3 whose only diagnostic site is D008
  carry 24-28 / 30-32 reads; 0 of the other 698 with >= 2 reads (max 1). Recounted from the k-mer cache (equals 75's table).
  "0 of 701" (review) is not exact. Keys `r2read_tsa18_evidence__<run>__form<A|B>__<mapping|kmer25>` (8).
* Identifier: `UNIT|TSOL18_tandem_unit|...` -> `UNIT|TSOL18_unit|pathogen_TSM_contig_01408:1-5363` at its source
  (16_cross_library.py; NOT 10_targets.py, which never had it). Proof: copy_number_cross_library.tsv 1 cell (target_id) and
  af_depth_compatibility.tsv 8 cells (depth_target) differ from task start, every one a pure substring substitution; every
  other cell identical; 56-verify re-run of 16 byte-identical. TSOL16 identifiers: no "tandem" anywhere.
* Fixed point: module 12, 22-step cache-only chain (10, 12, 13, 16, 55c, 55s, 56 apply, 72r, 57a, 55s, 58s, 59, 44, 50s,
  52 fit, 78a, 93, 94, 95, 90, 91, 92), passes 4 and 5 consecutive: md5 of all 200 files under results/read_based
  IDENTICAL (0 exceptions); 683-712 s per pass, peak RSS 11.7 GB (12.12); after a last one-string edit in 95, pass 6 again
  reproduced the pre-pass state byte for byte (see 7). Module 15 (02/05/06/07/08): two runs identical (19 files of
  results/structure + 18 outputs in data/structure) and identical to task start.
* Keys: 2,178 -> 2,186 (4 removed, 12 added, 1 value changed, 9 definitions changed, 0 renamed); 0 duplicate names, 0 empty
  values. 91: 32 explicit checks, all agree. Tests (default suite): 1,037 passed, 14 failed, 21 skipped; no failure in a
  module-12/15 test; the one module-12 violation found (register text quoting 'TSO45-4B') was fixed (see 9).

## 1. Task 1 - canonical TSOL18 estimates (S-001 / S-002; ruling 10)
Model read in `52_joint_copy_number.py` (header + stage_fit) and checked against `43_gc_diagnostic.py` (GA IIx GC excess is
shown on depth; for 25-mers the same adjustment is an assumption; adjusted 25-mer estimate 5.0 [3.6-7.0], {4-7}). Each
canonical key's definition now states: target, libraries, observables, model (Normal(log2 N, sigma_l^2 + tau^2), tau value,
beta-binomial rho), what the value is (ML on a 0.01 grid / 95 % profile-likelihood interval, or the integer set). The four
first-agent component keys (`r2read_headline_tsol18_joint_estimate`, `_joint_supported_set`, `_kmer_three_illumina_range`,
`_kmer_without_GAIIx_range`) duplicated these and were removed; the sentence key names the method and library set of both
halves. Also in 52 (fit re-run, 135 s, deterministic): `N_max_likelihood`, `best_composition_minor_copies` (and in
genotype_N `N_max_likelihood`, `best_j`, `common_N_max`) left EMPTY for TSOL18/TSOL16 targets and the "best-supported
composition ... 1 of 4" clause dropped from their `statement` (ruling 10: no single integer); 224+94+94 and 156+72+156 cells,
every other cell and the inputs / tau / rho / likelihood tables byte-identical. Labelling issue noted, not changed: variant
'depth + allele fraction | four libraries (without GA IIx)' uses the depth of four but the alleles of all five libraries
(`libraries_used` lists five).

## 2. Task 2 - genome size (S-005; ruling 13)
New table above (script 95, from r2_kmer_spectrum_summary / r2_genomescope_fits / collapsed_summary); SUMMARY 6 cites it and
the GenomeScope2 key. 90 checks that the table's three reported rows equal the existing keys (245-253, 190-236 Mb, 122.4).

## 3. Task 3 - T. multiceps 0.95 vs 0.79 (S-004 (3))
Found: 0.9487 in `r2_xsp_kmer_copy_number_loci.tsv` / `r2_fig_xsp_copy_number.tsv` rows `feature == CDS` (figure data
FigS13 took these); 0.7949 in the same tables `feature == span` and in `r2_xsp_named_type_copy_number.tsv` per_locus (sum
9.535). Resolution as in 0; SUMMARY 7.3 bullet, xspecies note, keys, 91 check added. The team report's "1.12" (OAF dosage)
and "5-8 vs 9.7" are other quantities and agree with their keys.

## 4. Task 4 - TSA18 (S-053; ruling 12)
Table and keys as in 0; SUMMARY 7.4 cites them; 91 checks the "0 of 698" statement against both keys.

## 5. Task 5 - identifier rename (S-050)
Edited: 16 (two literals), 43 (matcher), 90 (old-vs-new text), 40 (register text; 40 is not re-run). Regenerated by the
chain. Register row rewritten (95, text-level). Class value `tandem_unit` of those rows NOT changed (not an identifier;
module 11 `04_build_master.py:163` and the figure table builders filter on it) - lead's call.

## 6. Task 6 - remaining items of REPORT_C
* 90 reads `results/read_based/superseded_round1/key_numbers.round1_db8a989.tsv` (= `git show db8a989:...`, identical to
  `workflow/11_integration/frozen_round1/key_numbers.db8a989.tsv`; sha256 118fe446...ae1e in `.sha256`, checked at run time).
  Old values in r2_old_vs_new identical to before. Stage-graph scan: 90 no longer reads module 11 (only 52's allow-listed
  register string remains). FOR A2: the 11 -> 12 feedback edge is gone.
* Moved (plain mv) to `superseded_round1/`: `depth_headlines.md` -> `depth_headlines.round1_note_pvalues_removed.md`,
  `variants_family_headlines.md` -> `variants_family_headlines.round1_note_pvalues_removed.md`,
  `fig_read_variants_caption.md` -> `fig_read_variants_caption.round1.md` (retired wording; hand-written, no script writes
  them; covered by SUMMARY 2-9, 11 and the r2 notes); registered; 95 fails if one reappears. Kept (no retired wording found):
  `validation_notes.md`, `sample_identity_notes.md`, `variants_genomewide_headlines.md`, `fig_read_depth_captions.md`
  (the last is checked by 92). FOR A2: `07_consistency_checks.py`, `summary_number_claims.tsv` C196-C213,
  `synthesis_template.md`, `response_to_reviewers.src.tsv`, `09_inventory_manifest.py:76` (glob fig_read_variants.*) refer
  to these names; `tests/smoke/{MANIFEST.sha256,CLOSURE.tsv}` list them (bundle copies, not live files).
* Integer columns removed at the generators: `named_antigen_site_matrix.tsv` k_over_n_Mexico, copies_per_diploid_Mexico (33,
  56 apply); `variants_family_loci.tsv` copies_per_diploid_est, nearest_k_over_n (32, 56 apply; still computed inside 32 for
  the site class). Proof: every other column identical (17,906 x 83 and 134 x 46). Registered. No figure registry row requires
  them. Also: `call` text of the 6 TSOL18/TSOL16 rows of copy_number_cross_library.tsv (and 4 call / round1_call cells of
  r2_family_loci_depth_summary.tsv via 55) no longer says "best estimate ~4.5 ... range 4.0-6.5" / "3.3-8.0" (16 verbal());
  only those cells changed.
* 52 register write: text-level replace-or-append keyed by (old_file, old_rows_or_columns) via new helper
  `49_r2_locus_common.register_superseded` (also used by 56, 95); tested on a copy (2 calls -> byte-identical to live) and in
  the real 52 fit re-run (register byte-identical).
* 56 verify (bubblewrap sandbox, 450 s, 11.7 GB): 12, 13, 16, 32, 33, 16_headline_tables, 37_headline_tables exit 0;
  byte-identical: every output of 12, 13, 16, `named_antigen_site_matrix.tsv`, `fig_variant_map_data.tsv`,
  `assembly_snv_read_check.tsv`. DIFFER (pre-existing, not from my edits): `variants_family_loci.tsv` (154 rows reassigned
  away from TsM_000381700; locus_cds_ratio_ci of 3,427 rows), `isolate_genotypes.tsv` (637 on disk vs 623: loci
  TsM_000348000, TsM_000381700), `psv_vs_depth.tsv`; cause: 56 apply rebuilds these from round-1 copies made with the OLD
  oncA-like list, while 32/33 (loader patch) use the current list; `published_variant_read_support.tsv` differs as expected
  (50's rewrite). See open issue 1.
* Non-canonical values: grep over every current file (outside superseded_round1/) for 26 patterns: remaining hits are only in
  explicit correction / withdrawn lines of the notes, SUMMARY 11 (withdrawn table), the register, r2_old_vs_new (old values),
  the p-value log, and one unnamed OAF locus (L071) call. `read_values_old_vs_new.tsv`: 36 rows (24 first agent, 12 C2).

## 7. Task 7 - fixed point (details)
Pass 1 (after the main edits) vs task start: only my intended files changed (24 entries; the first agent's oncA / RNG
cascade did NOT recur). Pass 2 == pre-pass-2 state (200/200). Pass 3 aborted by me (I edited 16 and 52 during it). Pass 4
(with 52 fit added) changed exactly the 6 + 6 call cells; pass 5 == pass 4 (200/200). Last edit: one register sentence in 95
(TSO45 label, see 9) -> 95 + 92 run -> pass 6 (result in 9). Not byte-stable outside results/read_based (excluded, as
before): `manifests/reads_r2_outputs.tsv` (mtimes), gz depth caches (gzip header time).
`regenerate_steps_additions_C.tsv` updated: new rows 12.52_joint_copy_number_fit (order 741) and 12.95_evidence_tables (745);
90/91/92 renumbered 746/747/748 (later rows +1); 56 writes the register; 90 caches = the frozen key copy. FOR A2: merge
these rows / order into `workflow/regenerate_steps.tsv`.

## 8. For the figure team (no file of theirs edited; handover rows in `reads_superseded_vs_figure_inputs.tsv`, new column
`final_integration_c2`, 32 rows)
* MUST: `workflow/18_figures/tables/t_copy_number.py:44` prefix 'UNIT|TSOL18_tandem_unit|' -> 'UNIT|TSOL18_unit|' (Fig 4A
  and Table 2 select by it; otherwise 0 rows -> ValueError in fig4_copy_number.py:102).
* Fig 4A / Table 2: three labelled ticks / rows from `r2_copy_number_supported_sets.tsv` (tau_mode 'empirical excess
  (primary)', target TSOL18_unit_body): (a) 'depth + allele fraction | five libraries' 4.3 [3.6-5.2] {4, 5} = the headline;
  (b) 'depth | five libraries' 4.6 [3.6-5.9] {4, 5}; (c) 'k-mers | three Illumina libraries' 5.6 [4.0-7.8] {5-7} and
  'k-mers | two Illumina libraries (without GA IIx)' 5.1 [3.4-7.5] {4-7}; legend sentence = key
  `r2read_headline_tsol18_copy_number`. Columns N_max_likelihood / best_composition are now empty for TSOL18/16.
* Variant counts (Fig 4C/D, Table 3, Table S13): `r2_variant_counts_summary.tsv` row_type library, n_alt / total_ref_alt
  (canonical, `r2_variant_count_definition.tsv` row C); egg rows spliced subset there too.
* Genome size (Table 2, Fig S10): `r2_genome_size_comparison.tsv` (roles); keys `r2read_headline_genome_size(_kmer_Mb,
  _genomescope2_Mb)`, `r2read_depth_implied_genome_five`, `r2read_assembly_size_Mb`; delete "not checked against a k-mer
  spectrum" / "not yet delivered" (figures/legends/FigS10.md:13, legends.md:257).
* Cross-species (Fig 4E, S13): per-locus columns from `feature == 'span'` (or label "CDS only"); unit copies
  `r2read_xsp_kmer_<sp>_18K_unit_copies_per_haploid_genome__<run>`; control verdict `r2read_positive_control_tmul` +
  caveat (definition) / `r2_positive_control_verdict.tsv`; libraries per species `r2read_headline_xsp_libraries_per_species`
  (T. multiceps: 1 short-read run + 3 PacBio runs - "two libraries" is not true for it).
* TSA18 (Table S13/S15, Fig 4 legend): `r2_tsa18_evidence_table.tsv` as is; column `cell` = text, `key` = its key.
* S-020: T. hydatigena SRR13396652 WAS used (haplotig test; `r2_thyd_kmer_qc.tsv`, keys r2read_thyd_*).
* Do not use: `depth_headlines.md`, `variants_family_headlines.md`, `fig_read_variants_caption.md` (moved); integer columns
  (removed); `af_depth_compatibility.tsv` for copy number.

## 9. Last edit and checks after it
`tests/v2/test_outputs_consistency.py` flagged `results/read_based/r2_superseded_files.tsv` (my register note quoted the
label 'TSO45-4B'): reworded in 95 ("a TSO45 isoform label applied outside its GenBank record"); 95 + 92 re-run (only r2_superseded_files.tsv changed), then
pass 6 of the full chain: all 200 files under results/read_based identical to the pre-pass state (745 s, 0 failed steps,
peak 11.7 GB). After it, `test_outputs_consistency.py` no longer lists a module-12 file (remaining NEW violations: module 14
egg member flag - agent D's area; `figures/DEVIATIONS.md` TSO45-4B - figure team).

## 10. Files
Created: `workflow/12_reads/95_r2_evidence_tables.py`; `results/read_based/{r2_genome_size_comparison,r2_tsa18_evidence_table,
r2_xsp_per_locus_feature_comparison}.tsv`; `results/read_based/superseded_round1/key_numbers.round1_db8a989.tsv(.sha256)`;
`final_integration_parts/{ruling10_estimate_check.md,read_values_old_vs_new.tsv,REPORT_C2.md}`.
Moved: the three notes (6). Edited code (workflow/12_reads): 16, 32, 33, 40 (text only), 43, 49 (helper appended), 52, 56,
90, 91, 92, README.md, README_variants_family.md. workflow/15_structure: none.
Results rewritten by the chain: copy_number_cross_library.tsv, af_depth_compatibility.tsv, named_antigen_site_matrix.tsv,
variants_family_loci.tsv, r2_family_loci_depth_summary.tsv, r2_copy_number_supported_sets.tsv, r2_copy_number_genotype_N.tsv,
r2_key_numbers.tsv, r2_old_vs_new_headline_numbers.tsv, r2_consistency_report.tsv, r2_pvalue_removal_log.tsv (verify rows),
r2_superseded_files.tsv (5 rows); notes edited by hand: SUMMARY.md, r2_locus_headlines.md, r2_copy_number_headlines.md,
r2_xspecies_copy_number_headlines.md. Outside: `manifests/reads_r2_outputs.tsv` (92), `data/reads/r2_kmer/pvalue_rerun/`
(56 verify sandbox, replaced in place, 1.7 GB), depth gz caches rewritten (same content).
Review files updated: `read_keys_changes.tsv` (+25 C2 rows), `regenerate_steps_additions_C.tsv`,
`reads_superseded_vs_figure_inputs.tsv`. Safe-deletion candidates: none (the verify sandbox is the module's documented one).

## 11. Not done / not verified
* 52 stages inputs / tau / rho not re-run (fit only; inputs unchanged). 40-43, 45, 50 counts, 51, 75 not re-run.
* The 56-verify differences of variants_family_loci / isolate_genotypes / psv_vs_depth are explained, not resolved.
* The figure-side effects (t_copy_number.py prefix, Fig S13 feature choice) are not tested: figure files are not mine.
* Module 11 tests failing (A2's key import pending): not investigated beyond confirming no read-file path is missing.

## 12. Open issues for the lead / owner
1. Round-1 variant tables (variants_family_loci, isolate_genotypes, psv_vs_depth) still follow the OLD oncA-like list
   (TsM_000348000, TsM_000381700; 14 isolate rows, 154 site rows) because 56 rebuilds them from round-1 copies; current 32/33
   (46 s) would give the frozen list. Decide: install the 32/33 outputs (new superseded copies) or keep and label.
2. Ruling 10 wording vs the computed estimates (ruling10_estimate_check.md): the keys and notes now use the method-explicit
   sentence (same numbers). If the literal ruling text must stay, the legend must still name the method of each half.
3. Class value `tandem_unit` (copy_number_cross_library.tsv) and the note "head-to-tail tandem repeat unit" remain
   (consumers in module 11 and figures). Rename only together with A2 and the figure team.
4. `40_tsol18_junction_census.py` rewrites the whole register with "w" if ever re-run (would drop rows of 50/52/56/92/95).
5. `af_depth_compatibility.tsv` still carries round-1 best_N / compatible_N columns (registered as superseded, not removed).
6. 52 variant 'depth + allele fraction | four libraries (without GA IIx)' uses alleles of five libraries (label).
