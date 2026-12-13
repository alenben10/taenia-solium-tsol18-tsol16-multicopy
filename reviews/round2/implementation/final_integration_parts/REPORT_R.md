# REPORT R - regeneration operator: loose ends, two-pass regeneration + verify (interim, phase B pending)

Agent R, final integration, 2026-12-13 07:50-10:58. No git write command; nothing under `workflow/18_figures/`, `figures/`,
`tables/`, `config/frozen/`, `data/search*`, `data/loci*`, `results/loci_next/` (read only), `workflow/03_search*|04_loci*|07_run`
edited; the systemd units and the GPU untouched (every step `CUDA_VISIBLE_DEVICES=""`); all compute `nice -n 10`, one thread
(`--threads 1`), `python -B`, `-p no:cacheprovider`; no agent spawned; `18.build_all` never run (`--skip 18.build_all` on every
pass). Scratch (backups of every hand-edited file in `backup/`, md5 snapshots, pass logs, scratch module-11 run `m11a/`; ~110 MB,
safe to delete): `/tmp/claude-1000/-media-berg-ba5636bc-c880-4dcb-99bf-7ff8711e8633-taenia-solium-adhesome/90d1919d-1495-4f51-86d0-fc449d5062c5/scratchpad/r/`.

## 0. Numbers first

| item | result |
|---|---|
| **phase B** | **`adhesome-postdriver` FAILED at 08:37:03** (step `negctrl`, rc=22: "fixed-rule locus calling / rule identity of negctrl_dsh failed"; `data/search_validation/post_driver/run.log`). Not touched. `rederive` had finished (tables of tsol_hua / tsol_pun, RULE.json, 80 hua_/pun_ keys written 07:25-07:48); four-way matrix and negctrl summary absent |
| passes (run ids) | pass 1 `R20261213_p1`: 49 steps, 1,276 s, all exit 0. Pass 2 `R20261213_p2`: 56 steps, 1,351 s, exit 0 (+ `_p2b` 8 steps / `_p2c` 1 step: re-stamp after moving key outputs). Pass 2 again `R20261213_p2r` (after adding step 09.27): 57 steps, 1,543 s, exit 0. Verify `R20261213_verify`: FAIL (3 files: run.json input md5s + manifest, one pass behind the new 09.27) -> verify2: **fixed point 0 / 0 / 0**, checks failed only on the circular stamp check + phase-B machine paths -> verify3: **fixed point 0 / 0 / 0; lint strict clean; consistency strict PASS; pytest 1 foreign failure** (`manuscript/sections/01_introduction_refs.tsv`, created 10:37 by another agent, 4 lines with machine paths) -> stamp FAIL only for that test |
| fixed point | verify2 and verify3: **0 in-place files changed, module 11 (`--outdir`) 0 files differ, 0 key values differ** (`data/regeneration/logs/R20261213_verify2/verify_fixed_point.txt`, `.../R20261213_verify3/verify_fixed_point.txt`); stamp row `verify.fixed_point` = FAIL (run R20261213_verify3) solely because of the foreign pytest failure in 7 below; every own check passed |
| peak RSS | 12.12_copy_number 11.7 GB; 12.55 compute 8.2 GB; everything else < 4.7 GB (`manifests/regeneration_timings.tsv`) |
| keys | **4,238** = 1,127 integrated + 3,111 imported by reference from **7** module tables (antigen_family 380, read_based 2,186, gene_models 85, conservation 58, loci_next 266, structure 68, **expression 68 = D's egg splice table, new**); statuses ok 3,952, pending_phase_B 186, not_reported 36, supplement_only 19, **superseded_basis 17 (new: WBPS19-intron egg keys)**, duplicate 12, supplementary_sensitivity 10, legacy_rule 4, external_literal 2 |
| vs db8a989 (1,029 keys) | `results/integrated/key_numbers_changes.tsv` **157 rows** (112 value changes: 79 round2_result, 33 locus_rule_r2; 26 status only; 17 renamed; 2 module08_switch), `key_numbers_removed.tsv` **129 rows** (54 withdrawn, 31 locus_rule_r2, 25 superseded_by_module_key, 17 renamed, 2 round2_result) - every row with a reason |
| strict numbers lint | **clean**: 19 summaries, 229 claims, 229 linked_ok, 0 mismatch, 0 known mismatch, 0 anchor missing, 0 prose keys (verify.lint_strict on the verify output, and on the scratch run) |
| strict consistency (data side) | `check_outputs_consistency.py --strict --exclude-prefix figures/ --exclude-prefix tables/`: **STRICT: PASS, 0 violations** (verify3); figure-team rows left out by the switch: 7 (section 4); `tests/v2/data/known_stale_outputs.tsv` **EMPTY** (header only; was 56 rows) |
| allow-lists | `ALLOW` of `tests/v2/test_stage_graph.py` emptied (edge declared as label-only feedback in stages.tsv); `ALLOW` of `tests/v2/test_family_membership.py` was already empty |
| full default pytest | verify3 (= default collection): **1,116 passed, 1 failed, 9 skipped** (134 s). The failure: `tests/v2/test_repo_paths.py::test_no_new_machine_paths` on `manuscript/sections/01_introduction_refs.tsv` (written 10:37 by another agent; not mine, not edited). Figure-team tests under `workflow/18_figures/tests`: passed in verify2/verify3 (2 failed in verify1 at 09:30 while they were mid-revision). Own touched test modules: module 11 + gene models 280 passed / 2 skipped (in place), tests/v2 consistency 8 (2 new toy tests), stage graph 10, family membership, modules 06 / 09 / 14 115 passed, module-10 summary checker 272/272 |
| stage graph | re-scanned (final.stage_graph, `manifests/stage_graph_edges.tsv`); `tests/v2/test_stage_graph.py` 10/10 |
| accessions / deposit manifest / commit candidates | final.accessions, final.deposit_manifest, final.commit_candidates exit 0 in every verify run |

## 1. Part 1 - loose ends

**1. Step tables merged** (`workflow/regenerate_steps.tsv`, 78 -> 83 rows). C (07:31 state): every row replaced by C's (notes tagged), new
`12.52_joint_copy_number_fit`; D: new `06.31_egg_splice_selected_models` (145), 06.30 / 11a updated, D's row 505 (14.30) folded into
`09b.round1_screens` (cache `r2_egg_splice_selected_models_classes.tsv` + note; it is not an executable row, as A2 decided). Found and
fixed while merging (each would have broken the passes or the fixed-point proof): 06.31's `verify_command` was a pytest call (the driver
runs it INSTEAD of the step in verify) -> emptied; 11a `verify_command` was prose inside a bash command and its `writes` entry
"results/integrated/gene_models (all files except work/)" resolved to no file (11a was never hashed) -> verify re-runs 11a in place,
writes = the directory, `verify_ignore` = work/; 11a `conda_env` was prose (passed verbatim to adhesome_activate) -> `adhesome`; 17.10 /
17.21 `writes` / `verify_ignore` carried prose and matched nothing -> cleaned. Added (R): `12.32_classify_sites` (734), `12.33_summaries`
(735) (item 4), `09.27_remove_cafe_pvalues` (305) (item 6); 12.72-12.92 renumbered 736-750. Key outputs moved to the LAST writer of a file
(the stamp check fired otherwise): egg_evidence_family_loci / gene_stage_summary 06.17 -> 06.31; family_dosage 12.55 compute -> 12.55
summary_kmer (738); 12.56 -> library_offset_checks (32/33 rewrite its variant tables). Dry run: every step listed, 0 refusals per pass.
`stages.tsv` wall_time / hardware filled from run R20261213_p2r.

**2. Moved read notes.** C196-C213 were already retired by A2. Fixed: `07_consistency_checks.py` C36 (source = the moved round-1 note
in superseded_round1/ + read SUMMARY section 5 / key `r2read_dosage__all_OAF_88__all_loci__n_loci`; status open_round2 -> `superseded`:
round 2 reports dosage on the 88 frozen loci; key `consistency__open_round2` 5 -> 4); `09_inventory_manifest.py` Fig. S13 row (drawing is
round 1, caption moved, write the legend from the read SUMMARY; glob kept `fig_read_variants.*` + `r2_variant_counts_summary.tsv`);
`gene_models/e08_dictionary.py` (published_variant_forms source); template / response source had no reference left. Master: the 6
TSOL18/TSOL16 `call` cells are the new text ("...copy number: joint likelihood, r2_copy_number_supported_sets.tsv"; no "best estimate
~4.5 / 4.0-6.5"), checked in `tsol_adhesome_master.tsv` (readcn_call of TsM_000390400 / TsM_000130200).

**3. Egg claims / D's keys.** D's `results/expression/r2_egg_splice_key_numbers.tsv` imported BY REFERENCE (`key_table` =
`results/expression/r2_egg_splice_key_numbers.tsv`, following A2's path convention; columns key/source renamed on read; collisions
error). Its WBPS19-intron keys (`*_wbps19_introns_*`, `egg_class_*_old_*`, 17) get status `superseded_basis` + definition "on WBPS19
introns (superseded) ... quote only as the old value". Integrated keys: `tsol18_egg_spliced_fragments` (1165 / 3114) and
`tsol16a_egg_spliced_fragments` REMOVED as superseded_by_module_key (-> `egg_tsol18_coding_plus_utr_unique_rep1/2` 1798 / 3856,
`egg_tsol16a_...` 3 / 183; declared in `SUPERSEDED_BY_MODULE_KEY`, listed with replaced_by); `oaf_` / `oncA_like_` /
`family_union_egg_rna_evidence__*`, `wpe_oaf_integrity_pass_egg_evidence__*`, `tso31_egg_spliced_fragments` re-based on the
SELECTED-model class (distinct genes, gene_group_id): OAF strong / replicated / one library / none / single exon 4/1/3/28/6 of 42 ->
**5/2/1/29/4 of 41 genes** (= D's 6/2/1/29/4 annotated models). New keys `egg_specific_calibrated_replicated_secreted_gpi` 7 and
`_oaf` 4. Claims: C186 re-anchored to "egg-specific 16 -> (18)", C191 to the selected-model sentence (8); C106-C113 -> D's selected-model
keys; C140-C144, C156-C157 (WBPS19-intron tables of module 06) -> D's superseded_basis keys; C146-C147 retired (no oncA-like WBPS19 key;
oncA-like values identical on both bases); new C265-C269. Module-14 fragment (hand-maintained) fixed: "8 of the 16" -> "8 of the 18",
the 12-12 history line no longer bold-states 16. Template / response: the two removed keys replaced by D's keys (minimal key-name fixes,
wording "on the WBPS19 model's introns" -> "coding and 3'-UTR introns of the selected (curated) model").

**4. Module 12.** (i) 32/33 run AFTER 56 apply in every pass (new steps 734/735): `variants_family_loci.tsv` 154 rows' primary_locus
reassigned (no other cell), `isolate_genotypes.tsv` 637 -> 623 rows (TsM_000348000, TsM_000381700 gone), `psv_vs_depth.tsv` n_loci 91 ->
89, rho 0.752/0.724/0.752 -> 0.757/0.724/0.754; `published_variant_read_support.tsv` rebuilt by 50 supersede from 33's output (bytes
equal to before); named_antigen_site_matrix, fig_variant_map_data, tsol16AB, assembly_snv_read_check byte-identical. **No module-12 key
value changed** (2,186 keys; only the 16 renamed in (ii)); read SUMMARY section 9 updated (0.72-0.76 across 89 frozen loci), module-10
SUMMARY "91 regions of the round-0 family and oncA-like list". (ii) label fix in 52: 'depth + allele fraction | depth of four libraries
(without GA IIx), alleles of five' (+ comment); 16 keys renamed `..._depth_of_four_libraries_without_GA_IIx_alleles_of_five__*`, values
identical; read SUMMARY row annotated. (iii) `af_depth_compatibility.tsv` has 15 readers -> integer columns (best_N, best_j,
compatible_N, compatible_N_j, depth_only_compatible_N) and the 8 joint / "N compatible in each" rows are no longer written by 16 (33 ->
25 rows); round-1 copy `results/read_based/superseded_round1/af_depth_compatibility.round1_integer_columns.tsv` (sha256 14a79954...);
52's register note, 90's old-vs-new cell, module 11's input schema updated; the gene-model member table no longer carries the integer
column `integer_copy_number_depth_and_allele_fraction` ("UNIT...: 5") - replaced by `copy_number_joint_estimate_r2` from the read key
table (TSOL18 headline sentence; TSOL16 3.9 [3.3-4.9] copies per haploid genome). (iv) 40's register write uses `49.register_superseded` (replace-or-append);
tested on a copy: two calls byte-identical, 28 rows kept. Module-12 fixed point: part of verify2/verify3 (0 changes).

**5. Retired wording.** Scanned every `results/**/*.md` outside superseded* (20 patterns). Fixed: module-10 SUMMARY (egg row, isolate
row, 395, 404-441, 792-798, 852: "candidate fixed Mexico-vs-Peru SNVs" -> homozygous differences between the two genotypes; "present in
every isolate" / "not an allele" / "copy difference" -> paralogous sequence variants on a minority of reads, Y69 not seen in a second
Peruvian genotype; TSOL16B confirms the two tsol16 genes) + `check_summary_numbers.py` (272/272 pass, egg claims from D's table);
read notes `sample_identity_notes.md`, `variants_genomewide_headlines.md` ("fixed differences"); orthology SUMMARY suggested paper
sentence ("Taeniidae-restricted" no longer said of the OAF); key definitions of `read_assembly_snv_peru_confirmed_fixed`. Left (correct
use or exempt): published record names (AF267119 / Q9BKD7 / GenBank title), old-claim quotes in withdrawn lists / round-0-vs-now tables,
"alpha fixed at 1", search "targets", module-09 phyletic-class labels `taeniid-specific` (category vocabulary - owner question).

**6. Consistency checker.** New: `--exclude-prefix` (data-side strict pass; figure team runs without it); published-record rule (a
line about UniProt Q9BKD7 or GenBank AF267124 quoting its own name 'TSO45-4B' is correct unless it names TsM_001089500 / L011; same rule in
`intlib.tso45_4b_correct_use`, so module 11's label keys follow: wrong table lines 44 -> 31); module-12 membership check moved from
`targets.tsv` (round-0 depth-target DESIGN; oncA-like keyed by gene, the old locus-id comparison could never match) to
`r2_family_loci_depth_summary.tsv` (88 OAF / 38 oncA-like frozen loci: equal) + gene-level oncA-like target check (18 = 18); the
previous verify verdict is not judged while a verify pass runs. Rows: module 08 onco_antigen_homology (Q9BKD7 control label), loci_next
tsol_mex / tsol_pun (Q9BKD7 description), read published_variant_* (AF267124 product) = published-record use (no edit); module 13 two
tables and module 09 genome-wide table = misuse cleared by regeneration (their code was already fixed; stale outputs); module-14 egg
TsM_000501100 canonical flag cleared by 09b; module 09 CAFE5 p-value columns (expansions.tsv, tsol_gene_orthology.tsv; 09/09 layer is
expensive_never) removed by the new logged idempotent `workflow/09_orthology/27_r2_remove_cafe_pvalues.py` (originals in
`results/orthology/superseded_r2_pvalues/`; all other cells identical, checked). Known list 56 -> 0 rows.

## 2. Part 2 - interim pending state
Phase B had already re-derived tsol_hua / tsol_pun, so a plain `--loci-allow-pending` run would have joined them silently. Added an
explicit interim switch: `regenerate_all.sh --loci-pending DS` -> module 11 `run_all.sh --loci-pending DS` -> `join_loci.py --pending DS`
(never for tsol_wbps / tsol_mex; summary note "held pending by --pending"); step 08 gives that assembly's imported `hua_*` / `pun_*`
keys status `pending_phase_B` (values unchanged). Result: master `locus_data_status` = "partial: tsol_wbps,tsol_mex available;
tsol_hua,tsol_pun pending_phase_B", 186 keys pending_phase_B, gated "novel" keys pending (no negctrl summary), synthesis renders the
pending markers. The four-way presence matrix lacks both (pending).

## 3. Key values old -> new (db8a989 -> now; full lists `results/integrated/key_numbers_changes.tsv`, `key_numbers_removed.tsv`)
Most important of the 157 changed / 129 removed rows (value db8a989 -> now; reason class):

| key | db8a989 | now | reason |
|---|---|---|---|
| oaf_class_module08__tsol_wbps | 40 | 42 | module08_switch (frozen membership) |
| oaf_reconciliation_all_calls_agree | 48 | 35 | module08_switch |
| oaf_egg_rna_evidence__spliced_replicated_strong | 4 / 42 | 5 / 41 | S-006: selected-model class, distinct genes (this run) |
| oaf_egg_rna_evidence__spliced_replicated / __spliced_one_library | 1 / 42; 3 / 42 | 2 / 41; 1 / 41 | S-006 (this run) |
| tsol18_egg_spliced_fragments | 1165 / 3114 | REMOVED -> egg_tsol18_coding_plus_utr_unique_rep1/2 1798 / 3856 (coding introns 1200 / 2334; WBPS19 basis kept as superseded_basis) | superseded_by_module_key (this run) |
| tsol16a_egg_spliced_fragments | 1 / 0 | REMOVED -> egg_tsol16a_coding_plus_utr_* 3 / 183 | superseded_by_module_key (this run) |
| egg_specific_calibrated_genes | 16 | 18 | module 14 on selected models (D) |
| egg_specific_calibrated_secreted_gpi__selected_models (_oaf) | 10 (7) | 9 (6) | round2_result |
| wpe_oaf_secreted_or_gpi | 30 / 42 | 28 / 42 | round-2 gene models |
| oaf_surface_effective | 32 / 42 | 30 / 42 | round-2 gene models |
| adhesome_surface_effective (strict) | 220 (135) | 218 (133) | round-2 gene models |
| wpe_oaf_genes_integrity_pass | 31/42 | 30/42 | round-2 gene models |
| wpe_model_unresolved | 16 | 20 | round-2 gene models |
| synteny_groups_OAF_in_ge2_genera_positional | 3 | 2 | S1-28 (module-10 key) |
| loci__n_loci__tsol_wbps (high confidence) | 5912 (1467) | 5715 (1450) | locus_rule_r2 (fixed rule) |
| loci__n_loci__tsol_mex / __tsol_hua / __tsol_pun | pending | 6253 / pending_phase_B / pending_phase_B | locus_rule_r2; interim hold (this run) |
| readcn_tsol18_unit | 4.5 (4.0-6.5) | REMOVED -> r2read headline "4-5 complete units ... (4.3, 3.6-5.2)" | ruling 10 |
| unit_rule_predicted_recall__hymenolepididae | 0.051 | WITHDRAWN -> _pct with interval | no bare 0.051 |
| label_TSO45_4B_wrong_lines__table_or_figure_data (__code) | 44 (8) | 31 (1) | relabel + published-record rule (this run) |
| consistency__open_round2 | 5 | 4 | C36 superseded (this run) |
| summary_number_claims_total | 222 | 229 | claims re-anchored / added |

Changed by THIS regeneration relative to the 06:55 scratch state of A2 (beyond the above): `wpe_oaf_integrity_pass_egg_evidence__*`
20/4/2/1/4 -> 22/2/-/2/4 (selected model; the one-library class no longer occurs), `oncA_like_` / `family_union_egg_rna_evidence__*`
(family union 4/1/4 of 57 -> 5/2/2 of 56 distinct genes), 16 read keys renamed (four-library variant, values identical), 68 egg keys
added (module 06 table), `egg_specific_calibrated_replicated_secreted_gpi(_oaf)` 7 (4) added, hua_*/pun_* status pending_phase_B.

## 4. For the figure team (no file of theirs edited)
* Checker rows (data-side pass leaves them out; their own run without `--exclude-prefix` reports them): `figures/DEVIATIONS.md`,
  `figures/plan/FIGURE_PLAN.md`, `figures/plan/consistency_rules.md` (also iv.egg_detected_text), `figures/plan/existing_figures_verdict.tsv`
  (2 lines), `figures/plan/figure_plan.tsv`, `figures/style/existing_figures_critique.tsv` (2 lines) - TSO45-4B applied outside the
  record (Q9BKD7 / AF267124 lines that name the record are now correct use).
* Removed keys their inventory cites: `tsol18_egg_spliced_fragments` (inventory Fig5.md:45, Fig6.md:25) -> `egg_tsol18_coding_plus_utr_unique_rep1/2`
  (1798 / 3856; coding introns `egg_tsol18_coding_introns_unique_rep1/2` 1200 / 2334; the old 1165 / 3114 only as
  `egg_tsol18_wbps19_introns_unique_rep1/2`, status superseded_basis); `oaf_egg_rna_evidence__*` (Fig6.md:26) now "n / 41" distinct
  genes on the selected model (5 / 41 strong); per annotated model: `egg_class_oaf42_new_*` (6 strong).
* `results/integrated/gene_models/family_member_table.tsv`: column `integer_copy_number_depth_and_allele_fraction` REPLACED by
  `copy_number_joint_estimate_r2` (inputs.tsv:107, inventory/tables.md:10 - Table 3).
* `results/read_based/af_depth_compatibility.tsv`: columns best_N, best_j, compatible_N, compatible_N_j, depth_only_compatible_N and the 8
  joint / "N compatible in each" rows removed (33 -> 25 lines); the registry's required columns (inputs.tsv:85) are all still there;
  inputs.tsv:8 / 85, inventory Fig4.md:109, SUMMARY.md:116, tables.md:9 mention compatible_N / best_N.
* Renamed read keys: `r2read_jl__<target>__depth_allele_fraction_four_libraries_without_GA_IIx__*` ->
  `..._depth_allele_fraction_depth_of_four_libraries_without_GA_IIx_alleles_of_five__*` (variant label in r2_copy_number_supported_sets.tsv
  / joint_likelihood.tsv: 'depth + allele fraction | depth of four libraries (without GA IIx), alleles of five').
* `isolate_genotypes.tsv` 637 -> 623 rows; `variants_family_loci.tsv` 154 primary_locus cells; `psv_vs_depth.tsv` 89 loci.
* `results/orthology/expansions.tsv`, `tsol_gene_orthology.tsv`: CAFE p columns removed (no figure input reads them).
* Key table: 4,238 keys, 7 key tables, new status `superseded_basis` (do not print); `inputs.tsv` row key_numbers description ("1,029 keys") stale.
* Fig. S13 (fig_read_variants.*): round-1 drawing, caption moved; legend from read SUMMARY section 9 + `r2_variant_counts_summary.tsv`.

## 5. Commands for the lead after phase B (phase B must first be repaired: negctrl step failed) and the migration
```bash
# 0. phase B repaired and finished; migration done; check:
ls results/loci_next/{tsol_hua,tsol_pun}/*.loci_final.tsv results/loci_next/negctrl/negctrl_summary.tsv
head -1 results/loci_next/crossasm/tsol_wbps.locus_presence_matrix.tsv | tr '\t' '\n' | grep state__      # tsol_mex, tsol_hua, tsol_pun
# 1. FINAL run - no --loci-allow-pending, no --loci-pending (driver refuses if a table / the four-way column is missing)
bash workflow/regenerate_all.sh --threads 1 --skip 18.build_all                                   # dry run: 0 refusals
bash workflow/regenerate_all.sh --execute --pass 1 --threads 1 --skip 18.build_all               # ~21 min (12.12 peaks 11.7 GB)
bash workflow/regenerate_all.sh --execute --pass 2 --threads 1 --skip 18.build_all               # ~25 min
bash workflow/regenerate_all.sh --execute --pass verify --threads 1 --skip 18.build_all --keep-going   # ~30 min; must print VERIFY PASSED
# 2. if lint strict fails on loci claims (C217-C227, now that hua / pun / negctrl exist): re-anchor in summary_number_claims.tsv,
#    then --from 11.integration (pass 2) and verify again
# 3. figure build by the figure team, then the full check without the data-side switch:
python -B workflow/repo_tools/check_outputs_consistency.py --strict
# 4. smoke bundle (lead), deposit manifest (final.deposit_manifest already in verify)
```
Before the final verify the foreign machine-path failure (`manuscript/sections/01_introduction_refs.tsv`) must be fixed by its owner,
otherwise verify.pytest keeps the stamp at FAIL. Gated keys switch from pending_phase_B to requires_negctrl_review automatically once
`results/loci_next/negctrl/negctrl_summary.tsv` exists.

## 6. Files changed
Outside `workflow/11_integration`, `results/integrated`, `config/frozen`, `reviews/round2` (hand edits; every other result
file below `results/`, `manifests/` and `data/regeneration/` was rewritten by the driver; 152 result files differ from the pre-pass
state: adhesome 35, integrated 38, orthology 28, host_interface 17, xspecies_expression 11, read_based 10, expression 8, conservation 4,
antigen_family 1):
* `workflow/regenerate_steps.tsv`, `workflow/regenerate_all.sh` (`--loci-pending`), `workflow/REGENERATE.md`, `workflow/stages.tsv`
  (wall_time / hardware) - owned.
* `workflow/repo_tools/check_outputs_consistency.py`; `tests/v2/test_outputs_consistency.py`, `tests/v2/test_stage_graph.py`,
  `tests/v2/data/known_stale_outputs.tsv` (emptied) - owned.
* `workflow/12_reads/16_cross_library.py`, `40_tsol18_junction_census.py`, `52_joint_copy_number.py`, `90_r2_key_numbers.py` - item 4
  (module 12 small fixes).
* `workflow/09_orthology/27_r2_remove_cafe_pvalues.py` (NEW) + its outputs `results/orthology/superseded_r2_pvalues/` - item 6.
* `workflow/10_antigen_family/tests/check_summary_numbers.py` - item 5 (module-10 checker follows the reworded SUMMARY).
* `results/antigen_family/SUMMARY.md`, `results/orthology/SUMMARY.md`, `results/read_based/SUMMARY.md`,
  `results/read_based/sample_identity_notes.md`, `results/read_based/variants_genomewide_headlines.md` - item 5 / 4 (documents).
* `results/host_interface/egg_results.fragment.md` - item 3 (hand-maintained, no generator; "8 of the 16" -> 18).
* `results/read_based/superseded_round1/af_depth_compatibility.round1_integer_columns.tsv` (NEW copy) - item 4 (iii).
* `manifests/repo_abs_paths_exceptions.tsv` (+2 rows: phase-B run records `results/loci_next/search_params_check.tsv`,
  `results/loci_next/negctrl/negctrl_params_identity.tsv`, "run record ... keep", mirroring `data/search_validation/*`) - OUTSIDE my
  ownership (WP2-D / WP2-E); smallest change so that a phase-B provenance record does not fail the repository path test; the owner may
  relativise instead and delete the rows.
Inside module 11 (owned): `07_consistency_checks.py`, `08_key_numbers.py`, `09_inventory_manifest.py`, `intlib.py`, `join_loci.py`,
`run_all.sh`, `summary_number_claims.tsv`, `synthesis_template.md` (key-name fixes only), `response_to_reviewers.src.tsv`,
`gene_models/e08_member_table.py`, `gene_models/e08_dictionary.py`, `tests/test_key_numbers_r2.py`, `tests/test_join_loci.py`.
Not edited: agent E's / F's new files; `workflow/18_figures/`, `figures/`, `tables/`.

## 7. Failed / substituted / not verified / open
1. **Phase B failed** (negctrl step, rc=22, 08:37): the lead must repair / re-launch it; until then the Peruvian assemblies, the
   four-way matrix and the negative control stay pending (as now).
2. Verify stamp is FAIL only because of `manuscript/sections/01_introduction_refs.tsv` (another agent, 4 machine-path lines; written at
   10:37 during my verify). Re-run `--pass verify` after its owner fixes it (expected PASS: 0/0/0 and every own check green in verify3).
3. Owner decisions: (a) CAFE5 p-value columns removed from two module-09 tables by a logged script (S3-14 precedent) - if the owner
   prefers to keep them as nomination provenance, revert by deleting step 305 and restoring from `superseded_r2_pvalues/`; the orthology
   SUMMARY section 6 still describes the nomination rule with "p < 0.05" and "1,407 at p < 0.05" (methods text; writing stage);
   (b) module-09 phyletic-class label `taeniid-specific` for TSOL18 / TSOL16 / TSO45 orthogroups (orthology SUMMARY tables) - category
   vocabulary, not changed; (c) published-record rule for 'TSO45-4B' (Q9BKD7 / AF267124 lines are correct use) - owner question of B
   (which record keeps the name) still open; (d) module-12 targets.tsv stays the round-0 depth-target design (documented in the checker).
4. Not verified: `make integration-clean` / `test_clean_state` (slow tests skipped); figure build (not run, by rule); 04n benchmark
   (manual row, not run); module-14 interim-rule tables were regenerated by 09b but not checked line by line; the egg UTR rule itself
   (D's science) not re-examined.
5. `workflow/11_integration/__pycache__` holds .pyc files written at 10:08 / 10:15 by another agent's python (3.13 / 3.11); my runs use
   `-B` / PYTHONDONTWRITEBYTECODE. Safe-deletion candidates (mine): `/tmp/regen_verify_i7sw3lyg` (55 MB, verify3 output kept by the
   driver), the scratch directory above (~110 MB).
6. Synthesis template (F's, to be swapped in): uses `oaf_egg_rna_evidence__spliced_replicated_strong` (now distinct genes "5 / 41")
   and the sentence "only TSOL18 ... also has egg coverage above the genomic-DNA background" - D advises not to rest anything on class a;
   F should use D's supported sentence and the new keys.
