# Final integration, part C (modules 12 reads, 15 structure, 18 paths): report

Agent C, 2026-12-13 05:19-06:30. Rules of COMMON_RULES.md kept: no git write command; production search, `data/search/`,
`data/loci/`, `workflow/03_search|04_loci|07_run` untouched; no GPU; one thread, `nice -n 10`; no further agents.
Scratch (backups, timings, recount scripts): the session scratch directory (`.../scratchpad/c/`), not in the repository.

## 0. Numbers first
* H69Y canonical count (fragments, base quality >= 20, MAPQ >= 0, duplicates excluded, supplementary ignored) reproduced
  independently from the BAMs: 53/238 GA IIx, 8/30 454 Ti, 5/18 454 GS20, 22/78 Peru PE, 19/77 Peru MP; 0/13 Peru
  genotype 2; 0/12 Zambia genomic; eggs 0/122 + 0/12 = 0/134 (spliced 0/25 + 0/6 = 0/31). All equal the brief's values.
* 561 library x site x table rows audited (H69Y, TSOL16 T37M / Y38H / 4615, TSO45-1A E91K / E20K, TSO45-3A/5A-type
  A88V / R87S / 11-bp deletion; 9 libraries; 12 tables): 65 differ from canonical, all in tables with another rule, now
  labelled (`count_definition`); 62 reproduced exactly by an independent recount under the table's own rule, 3 are
  indel rows (another quantity). No canonical-rule table disagrees.
* Keys: 2,171 -> 2,178 (22 removed, 29 added, 4 values changed, 1 definition changed, 0 renamed). Idempotent (md5 equal
  on two runs). Structure key table: 68 keys, 22 SUMMARY.md statements checked equal, idempotent.
* Module-12 chain: 20 steps, 727 s wall, peak RSS 11.1 GB (step 12.12; above the 8.5 GB estimate). 21 of 195 files under
  `results/read_based/` changed; every change explained (section 5); no round-2 key value changed.
* Tests (default suite, 06:12): 948 passed, 12 failed, 15 skipped (baseline 953 / 7 / 14). No failure in a module-12/15
  file; `test_no_new_machine_paths` fails only on `figures/review/wp_style_survey/logs/Fig{4,6,S18}.log` (figure team).

## 1. Task 1 - patches and machine paths
| item | result |
|---|---|
| `module12_membership_loader.patch` | dry-run clean, applied (19_depth_common, 10_targets, 39_family_common, 12_copy_number) |
| `s323_abs_paths_module12.patch` | dry-run clean, applied (61, 62, 63, 64, 66, two READMEs) |
| `module15_membership_loader.patch` | dry-run clean, applied (02_select_sets) |
| `s323_abs_paths_module15.patch` | dry-run clean, applied (common.py) |
| `s323_abs_paths_module18.patch` | does not apply forward or reverse: the figure team had already removed the machine paths in all six files by other edits (no machine path left in `workflow/18_figures`); not applied, nothing to do |
| remaining guard hits of mine | 76/77/78 docstrings (`/home/.../envs/adhesome-reads/bin/python` -> `"$(conda info --base)/envs/adhesome-reads/bin/python"`); `r2_genomescope_fits.tsv` column summary_txt carried GenomeScope's absolute paths -> `58_kmer_spectra_summary.py` strips the repo root (re-run; only that column changed). `workflow/repo_tools/abs_path_audit.py` had no machine path any more (nothing changed). |
| `workflow/18_figures/inputs.tsv` | row `loci_validation` -> `results/loci_validation/*.tsv` (only change there) |
| `tests/v2/test_family_membership.py` ALLOW | the three module-12 entries removed (module 15 had none). Agent B's later rewrite re-inserted them; re-read and removed again (line-local, list now empty, comment added). 21 passed. |
| identical sets | loader frames vs direct reads: `onca_like_frame()` == `proteome_oncA_like.tsv` (280 x 34, all tags; 18 tsol_wbps genes); OAF_oncA_mixed rows == `oaf_oncA_mixed_architecture.tsv` (24 proteins, same order, same units); `fm.loci('tsol_wbps')` 88 OAF / 38 oncA-like. `02_select_sets.py` re-run (6.8 s, 0.89 GB): `structure_set*.tsv` and every file of `data/structure/sets/` byte-identical. Module 12: see 5 (targets.tsv differs from disk only because the disk version was older than the current oncA-like list, not because of the patch). |

## 2. Task 2 - one value per read count
**Why the H69Y counts differed** (each reproduced from the BAMs; scratch recount + `93`):
| table | rule | H69Y examples | cause of the difference |
|---|---|---|---|
| `r2_variant_counts_summary.tsv`, `_all_material` (default rows), `r2_fig_variant_fractions.tsv`, `r2_copy_number_inputs.tsv` (joint likelihood), `r2_key_numbers.tsv` | CANONICAL (50) | as above | - |
| `published_variant_read_support.tsv`, `named_antigen_site_matrix.tsv`, `variants_family_loci.tsv`, `tsol16AB_distinguishing_positions.tsv`, `fig_variant_map_data.tsv` | round-1 rule of 32/33 on family BAMs | Peru MP 20/82 | fragments seen ONLY through a supplementary alignment are counted (5 chimeric mate-pair fragments at 2240: 4 C, 1 T); per-record duplicate flag; best-quality-mate BQ. `_q0_/_q20_` = MAPQ, not base quality (the figure team read "q0" as "no base-quality filter": wrong) |
| `r2_fig_tsol18_locus_variants.tsv` (44) | reads, each mate, BQ >= 13, supplementary excluded | Peru PE 24/81, MP 21/83, Peru 2 0/15, Zambia 0/17 | overlapping mates counted twice (+2 alt Peru PE) and BQ 13-19 admitted |
| `af_depth_compatibility.tsv` (16) | pysam pileup reads, overlap-masked, BQ >= 13, supplementary kept | Peru PE 22/79, MP 23/87, Peru 2 0/15 | BQ 13-19 + supplementary + per-record duplicate rule |
| figure team's "egg 0/134 vs 0/122 and 0/12" | - | - | not a difference: 0/134 is the sum of the two egg libraries |
The figure team's "56/22" is ref/alt of the canonical 22/78; "57/24" is the reads of 44; "13/0 vs 15/0" canonical vs reads; "12/0 vs 17/0" likewise.

**Canonical filter** (the read team's / joint likelihood's; the evidence did not favour another): written in
`results/read_based/r2_variant_count_definition.tsv` (8 definitions: C canonical; C_noBQ / C_mapq20 / C_dupincl
labelled sensitivities with own columns; R1, R1_egg, P16, R44 labelled alternatives) and as a paragraph in `SUMMARY.md`
section 4; key `r2read_variant_count_canonical_definition`.
**Reconciliation**: `results/read_based/r2_variant_count_reconciliation.tsv` (561 rows; columns counts, rule id,
difference, `recount_reproduces_table`, decomposed explanation), written by the new `workflow/12_reads/93_variant_count_reconciliation.py`
(recounts the SNV sites in the 7 DNA BAMs + family BAMs under every rule; fails if a canonical-rule table disagrees or a
difference is not reproduced).
**Labelling instead of re-counting**: the alternative-rule tables are round-1 tables over ~1,300 published sites (or a
read profile of a whole contig); recounting them canonically would change hundreds of other cells, so each got a
`count_definition` column (generators edited: 16, 44, 50 supersede, 32, 33, 56 apply via a shared constant in 39) and the
notes quote only the canonical count. Also fixed: the H69Y rows of 44 for Peru 2 / Zambia named alt "A" (argmax of zero
counts) -> "T".
**TSOL16 A/B pair**: canonical 45/159, 13/39, 7/26, 21/104, 19/65 (T37M); 3/8 Peru 2; 0/405 third difference (five
libraries); both-coding fragments 106 (103 in five libraries) - the note's "107" was the no-BQ count: corrected.
Differences only in Peru MP (R1 tables: supplementary) and in 16's pileup (454 Ti, Peru 2, MP).
**TSO45-3A/5A-type**: canonical GA IIx 7/129, 3/120, 0/100; 454 Ti 41-44 %, GS20 31 %, Peru PE 22-24 %, Peru MP 14-17 %,
Peru 2 6/9-6/10; four libraries 14-44 %. The notes / SUMMARY / team report said 29-31 %, 20-24 %, 13-17 %, "13-44 %": the
lower ends were the duplicates-INCLUDED values (6/21, 14/68, 7/54) mixed into a canonical range. Corrected in SUMMARY.md and
the copy-number note; new keys `r2read_var_TSO45_3A5A_type__*`. TSO45-1A: R1 tables differ in 454 Ti, Peru 2, MP (supplementary).
**Other two-value items from `r2_consistency_report.tsv`, resolved in the note bodies** (all now = key): T. solium
reference dosage 2.9-3.3 / 2.7-3.8 (round-0) -> 3.1-3.7 / 3.9-6.2; large-orthogroup proportion 38 % -> 37 % (37-46 %);
GenomeScope error 0.01-0.10 % -> per library incl. 1.20-1.25 %; T. asiatica rDNA 155-189 (two columns) -> 155-165 / 170-189;
X4-type "68 reads" -> 68 junctions on 67 reads; T. multiceps "about 6-8" -> "about 5-8"; four last-digit double-rounding
cases (245.4 -> 245.3, 6.20 [3.2-13.6] -> 6.21 [3.2-13.7], 27.7 -> 27.6, 32-34 % -> 32-33 %; table storage decides).
`91_r2_notes_lint.py` rewritten: verdicts computed (not typed), 27 explicit checks, all "agree"; exits 1 otherwise.
Depth vs 25-mer TSOL18 copy number per library stay two labelled methods (fine).

## 3. Task 3 - key hygiene (`r2_key_numbers.tsv`, `90_r2_key_numbers.py`; list: `read_keys_changes.tsv`)
* Removed (22): every `r2read_jl__TSOL18_*__best_composition` / `TSOL16_*__best_composition` ("1 of 4", "2 of 7", "3 of 12":
  an integer number of units).
* Value changed (4): `r2read_jl_genotypeN__TSOL18_unit_body__depth_allele__*` - "best N 8 / 4" removed, set only.
* Definition changed (1): `r2read_var_TSO45_4B_sites_in_no_read` names the GenBank records (label rule).
* No key states a single TSOL18/TSOL16 integer or a range ending at a GA IIx value (GA IIx keys are per-library and
  labelled "this library only"; the "...-6.5" in two HT-only continuous intervals is a CI bound, not the GA IIx value);
  no `*compatible_N_all_libraries` key exists (only in the old-vs-new mapping, as "withdrawn"). New guards in 90:
  retired phrases checked in definitions AND values (incl. "best N").
* Added (29), all from tables: ruling 10 `r2read_headline_tsol18_copy_number` = "4-5 complete units per haploid genome
  by the joint estimate across five libraries (4.3, 3.6-5.2); the three Illumina libraries taken alone give 5-7 (4-7
  without the GC-biased GA IIx library)", plus joint set / estimate / k-mer ranges, HT junction copies, unit-to-flank,
  flank, model fit 50/52 and 53/54, arrangement sentence (spacer ~326 bp); ruling 11 short-read 5.8-7.8, long-read
  5.3-6.0, max 6 consecutive HT units, assembled 9.7 (two arms), second arm not supported, runs per species,
  `r2read_positive_control_tmul = accepted_as_passed_with_caveat (orchestrator ruling 11, 2026-12-13)` with the caveat in
  its definition; ruling 12 `r2read_headline_tsa18_forms`; ruling 13 245-253 Mb / 190-236 Mb / 122.4 Mb
  (`r2read_headline_genome_size`); TSO45-3A/5A ranges; canonical count + reconciliation summary.
* Verdict record: new `94_r2_control_verdict.py` -> `r2_positive_control_verdict.tsv` (verdict copied from the rulings
  file, fails if ruling 11's text is absent; evidence numbers read from tables). The figure gate (fig4 / figS13 read
  registry row `xsp_reconcile_headlines` = `r2_xspecies_reconcile_thyd_headlines.md`, a line with "positive control" +
  "passed") now finds: "**Verdict on the T. multiceps positive control: accepted as passed** (positive_control_tmul =
  accepted_as_passed_with_caveat; orchestrator ruling 11, 2026-12-13)." followed by the caveat. Fig 3's parse of section 2
  is untouched.

## 4. Task 4 - SUMMARY.md and the six notes
Ruling-10 sentence (always with the Illumina clause) in SUMMARY 2.3, its tables (7.3, 11), the locus and copy-number
notes and the cross-species note; "best-supported composition: one Y69 copy among four" removed everywhere;
positive-control verdict + caveat (7.2 and reconcile note); genome size with "no single size is claimed" (ruling 13);
TSA18 wording already per ruling 12; canonical-count paragraph (section 4). Retired wording removed: SUMMARY "one array of
five units" (hypothetical), reconcile note "pre-specified" x3 (and in `r2_thyd_haplotig_verdict.tsv` via 78), class_note
"collapsed paralogue, not an allele" (7,351 cells of `variants_family_loci.tsv`, via 32/56). 91 scans SUMMARY + six notes
for the retired list (exempting withdrawn / not-supported / referee lines): 0 hits.

## 5. Task 5 - module-12 regeneration chain (in place, once, 05:47-06:00; `regenerate_steps_additions_C.tsv`)
Order (all exit 0; wall s / peak RSS GB): 10 targets 10.0/3.66; 12 copy_number 126.3/11.13; 13 genomewide 415.1/3.80;
16 cross_library 10.5/0.79; 55 compute 47.8/8.18; 55 summary 3.9; 56 apply 4.5; 72 --tsol-reference-only 0.6; 57 analyse
28.9/2.37; 55 summary 4.0; 58 summary 15.8/4.36; 59 3.7/4.66; 44 2.9; 50 supersede 1.9; 78 analyse 34.6/3.39; 93 1.4;
94 0.2; 90 1.0; 91 0.3; 92 13.5. Total 727 s. Free RAM checked before each step (>= 16 GB required; 50-57 GB available).
md5 of all 195 files under `results/read_based/` before vs after: 21 differ, all explained:
* freeze stamp (freeze 2 was cut by agent B at 05:44, sets identical): `family_dosage.tsv` (membership_freeze, caveat,
  assembly_based_count text), `r2_family_dosage_classes.tsv`, `r2_family_loci_depth.tsv`, `r2_targets_final_family_loci.tsv`,
  `r2_family_dosage_kmer_all_species.tsv` (note_tsol) - values identical.
* STALE round-1 target list: `targets.tsv` on disk (built 2026-12-11 23:27) used an older oncA-like list (TsM_000348000,
  TsM_000381700); the current list (`proteome_oncA_like.tsv` 2026-12-12 02:30 = frozen loader) has TsM_000321800,
  TsM_000497000. Regeneration therefore changed `targets.tsv` (149,566 -> 149,565 rows), `family_multimap_groups.tsv`,
  `family_pairwise_identity(_hsps).tsv`, `locus_depth_copy_number.tsv` (67,606 -> 67,599 rows),
  `copy_number_cross_library.tsv` (5 oncA rows), `gene_ratio_context.tsv` (oncA rows), `collapsed_regions_genomewide.tsv` /
  `zero_coverage_blocks.tsv` (family_loci annotation), `library_reproducibility.tsv` (target-set n), and
  `r2_pvalue_removal_log.tsv` (its locus_depth comparison now says "DIFFER: row count"). These family/oncA rows were
  already superseded by the r2 tables (built from the freeze); not caused by the loader patch.
* `sample_baselines.tsv`: only the bootstrap CI columns (one seeded generator consumed across targets; one target fewer
  shifts the draws for 6 of 7 libraries); baselines unchanged.
* my edits: `af_depth_compatibility.tsv` (count_definition column), `r2_key_numbers.tsv` (one definition edited after
  the pre-chain run).
* No round-2 key value changed (all 2,171 pre-existing keys identical in every column); 91 all agree; 93 reproduces.
Not byte-stable outside `results/read_based/`: gz caches in `data/reads/depth/<run>/` (gzip header time) and
`manifests/reads_r2_outputs.tsv` (records mtimes) - exclude from the fixed-point hash. A second pass was NOT run (brief:
once); with the target list now current, the oncA cascade and the RNG shift should not recur - to be confirmed by A1's
verify pass.
Module 15 (`15.select_compare_verdict`, manual -> cheap_resummary): 02 6.8 s/0.89 GB, 05 7.0 s (TM-align / Foldseek results
reused from `data/structure`; `--force` ~4 min CPU), 06 3.9 s, 07 0.9 s, 08 0.2 s; cache-only, no GPU. Made byte-stable:
05 writes gzip with mtime 0; the row exports SOURCE_DATE_EPOCH (PDF CreationDate; `fig_structure_delta.pdf` now carries
2026-12-12 12:49:39). Two consecutive runs byte-identical; every other `results/structure` file identical to before.
Step 52 (joint likelihood, ~10 min, 4.5 GB), 50 counts/zambia/summary, 40-43/45, 51 and the count stages were NOT put in
the chain (not requested; 52 also rewrites `r2_superseded_files.tsv` with pandas quoting - see open issues).

## 6. Task 6 - structure key table
`workflow/15_structure/08_r2_key_numbers.py` -> `results/structure/r2_key_numbers.tsv` (68 keys: set sizes OAF 100 /
generic 100 / oncA-like 50 / candidates 6 / context 50; confident 73 / 92 / 43 / 5 / 35, per split; 306 models, 248
confident; predictor median TM 0.848, 18 used of 21 pairs, range 0.767-0.942, TSOL18 O96346 0.875, adequate; AUC 1.0
[1.0-1.0], 36 vs 47, AUC_LOTO 1.0 (28), t_hi 0.078, t_lo -0.0731; candidate Delta -0.029 to +0.023, 0 OAF-like, 0
generic-like, 5 undecided, 1 without a confident model, above 46 of 47 held-out generic; oncA-like 38 of 43 generic-like
(75.5-94.9 %, Wilson), 0 OAF-like, 5 undecided, AUC 0.756; verdicts "undecided by structure", "not closer to OAF than to
generic FnIII", combined "undecided by sequence and by predicted structure"; GPU burst 12:47:21-12:49:39, 138.1 s, 135.0 s
inference, 8.546 / 9.113 GiB, RTX 5090, completed; DECISION_RULE.md sha256 4e679758...9d43 = DECISION_RULE.sha256).
The script checks 22 SUMMARY.md statements against the keys and scans for retired wording: all equal, none found.

## 7. Task 7
`final_integration_parts/reads_superseded_vs_figure_inputs.tsv`: 25 registry rows (inputs.tsv; reports.tsv has no
read-based file) pointing at superseded / corrected / changed read files, with the replacement. Key items: Table S13 and
figures that take H69Y / TSOL16 / TSO45 counts from `published_variant_read_support.tsv` or `r2_fig_tsol18_locus_variants.tsv`
should take them from `r2_variant_counts_summary.tsv`; no column was renamed (only `count_definition` added; the
`required_columns` of every row still exist).

## 8. Files
Created: `workflow/12_reads/93_variant_count_reconciliation.py`, `94_r2_control_verdict.py`,
`workflow/15_structure/08_r2_key_numbers.py`; `results/read_based/r2_variant_count_definition.tsv`,
`r2_variant_count_reconciliation.tsv`, `r2_positive_control_verdict.tsv`, `superseded_round1/{tsol16AB_distinguishing_positions,fig_variant_map_data}.round1.tsv`
(round-1 copies made by 56); `results/structure/r2_key_numbers.tsv`; `final_integration_parts/{read_keys_changes,regenerate_steps_additions_C,reads_superseded_vs_figure_inputs}.tsv`, this report.
Edited code (workflow/12_reads): 10, 12, 19, 39 (loader patch; 39 also shared label constants), 16, 32, 33, 44, 50, 56
(labels / class_note / register written in place), 58 (relative paths), 61-64, 66, two READMEs (path patch), 76, 77, 78
(docstring paths; 78 wording), 90, 91, 92; workflow/15_structure: 02, common.py (patches), 05 (gzip mtime 0).
Results rewritten: see section 5 list + the notes (SUMMARY.md, r2_locus / copy_number / dosage_kmer / xspecies_unit /
xspecies_copy_number / xspecies_reconcile_thyd headlines), `r2_consistency_report.tsv`, `r2_fig_data_index.tsv`,
`r2_thyd_haplotig_verdict.tsv`, `r2_genomescope_fits.tsv`, `published_variant_read_support.tsv`,
`named_antigen_site_matrix.tsv`, `variants_family_loci.tsv`, `tsol16AB_distinguishing_positions.tsv`,
`fig_variant_map_data.tsv`, `r2_fig_tsol18_locus_variants.tsv`; `results/structure/fig_structure_delta.pdf` (date only).
Outside the read results: `manifests/reads_r2_outputs.tsv` (92), `data/structure/tm_pairs.tsv.gz` (same content),
module-12 depth caches rewritten in place by 12/13 (same content expected; gz headers).
Outside my ownership (smallest change): `workflow/18_figures/inputs.tsv` row loci_validation (brief); `tests/v2/test_family_membership.py` ALLOW (brief).
All other `workflow/18_figures` changes seen in the tree are the figure team's, not mine. Disk added: < 1 MB in the repo.
Safe-deletion candidates: none (all files created are outputs).

## 9. Not verified / failed
* 56 `verify` (sandbox re-run of 32/33 vs the tables, ~15 min) not run: 32/33 were edited to write the same
  `count_definition` / class_note that 56 apply now writes, but a re-run of 32/33 was not executed.
* 52 (joint likelihood) not re-run; its inputs (`r2_copy_number_inputs.tsv`) are unchanged.
* Second regeneration pass not run (see 5). Egg-library sites not recounted by 93 (their canonical and R1_egg counts agree).
* `r2_xspecies_copy_number_headlines.md` keeps the older "~6-8 vs ~10-13" positive-control discussion (section 1/6) as
  history beside the pointer to the reconciled verdict.

## 10. Open issues for the lead / owner
1. Module 11 (A1): key `read_h69y_noninterpretable_library` ("0 of 15") is read from `af_depth_compatibility.tsv`
   (pileup reads); the canonical value is 0/13 (`r2read_var_H69Y__SRR644531__alt_over_total`). `summary_number_claims.tsv`
   C196-C213 parse the round-1 `depth_headlines.md` (4.5 (4.0-6.5), "Only N = 5 ...", 4.2 (3.3-8.0)) - retired wording in a
   current file. Proposal: A1 drops those claims / readcn_* keys (withdrawn per `r2_old_vs_new_headline_numbers.tsv`);
   then `depth_headlines.md`, `variants_family_headlines.md` ("in every isolate", "tandem array") and
   `fig_read_variants_caption.md` ("not alleles") can move to `superseded_round1/`. Not moved here (would break A1's checks).
   Module-11 readers of `gene_ratio_context.tsv` / `copy_number_cross_library.tsv` oncA rows see the corrected list now.
2. `named_antigen_site_matrix.tsv` / `variants_family_loci.tsv` still carry round-1 columns k_over_n_Mexico /
   copies_per_diploid_Mexico (per-site integers from the GA IIx depth, TSOL18 = 16 per diploid): a GA IIx-only round-1
   derivation, not an estimate; suggest registering them as superseded (not done).
3. Figure team: switch Table S13 / Fig counts to the canonical table (task 7 file); `figstyle.save` should write PDFs with a
   fixed CreationDate (or the build should export SOURCE_DATE_EPOCH); machine paths in `figures/review/wp_style_survey/logs/`;
   TSO45-4B label in `figures/DEVIATIONS.md`, `figures/derived/figS5_collapsed_nodes.tsv`.
4. `52_joint_copy_number.py` rewrites `r2_superseded_files.tsv` through pandas (quotes fields containing '"'): byte
   change if 52 is ever re-run; 50 now edits the register as text - 52 should do the same.
5. Step 12.12 peaks at 11.1 GB RSS (registry said 8.5 GB).
6. The team report `team_reads_locus.md` still says "13-44 %" and "107 B-type fragments" (review record; not edited).
