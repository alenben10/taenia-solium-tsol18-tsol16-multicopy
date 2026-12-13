# NOTES to `synthesis_template.final.md` (agent F, final integration, 2026-12-13 07:50-08:25)

The template is the complete new `workflow/11_integration/synthesis_template.md` (results brief of the final study).
It needs the five patches below; all five pass `patch --dry-run -p1` from the repository root against the in-place files
as of 08:24 (sha256 prefixes: `10_render_synthesis.py` 08bbabaab445, `numbers_lint_allowlist.tsv` 7929537db369,
`08_key_numbers.py` df055c536294 (R still editing it), `join_loci.py` 8c1ba5eb3b3c, `tests/test_numbers_lint.py`
572be45722a3, `tests/test_synthesis_tables.py` 7b39537c475c). Nothing under `workflow/` or `results/` was edited in place.

## 1. How to swap it in (lead, after R)

```bash
cd <repo>; P=reviews/round2/implementation/final_integration_parts
for p in renderer allowlist key_numbers08 tests join_loci_dtype; do patch --dry-run -p1 < $P/synthesis_template.final.$p.patch && patch -p1 < $P/synthesis_template.final.$p.patch; done
cp $P/synthesis_template.final.md workflow/11_integration/synthesis_template.md
bash workflow/11_integration/run_all.sh --skip-mapping --loci-allow-pending [--pending ...]   # interim; final: without the switches
```
The template and the allow-list must go in together (the allow-list fails on unused rows: A26, A27, A39, A41 are removed
because the new template no longer contains their text).

## 2. Render and strict-lint commands run, and results

Scratch copy of module 11 (`<scratch>/f/11_integration/`, = in-place module of 08:12 + the patches above; the only
scratch-only edits are absolute-repository constants in `outroot.py`, `intlib.py`, `11_lint_summaries.py`,
`12_render_response.py`, `02_antigen_reconcile.py` and the source-exists path in `tests/test_synthesis_tables.py`).
Runner `<scratch>/f/tools/run_scratch.sh OUTDIR [steps]` = `ADHESOME_INTEGRATED_OUT=OUTDIR nice -n 10 python -B <scratch module>/<step>`
(cwd = repository root, 1 thread), steps 00 (`--seed-cache diamond --seed-cache mapping`), 01, 02, 03, 03b, 04, 04b,
`join_loci.py --skip-mapping --allow-pending`, 05, 07, 08, 10.

| check | command | result |
|---|---|---|
| module 11 steps 00-08 + render | `run_scratch.sh <scratch>/f/out_final 00 01 02 03 03b 04 04b join 05 07 08 10` | exit 0 (30 s); 4,243 keys (1,132 integrated incl. the 5 new ones, 3,111 imported incl. D's egg table); `SYNTHESIS.md: 12003 words` |
| template numbers lint (strict allow-list) | `python -B numbers_lint.py --template synthesis_template.md --allowlist numbers_lint_allowlist.tsv` | 0 findings |
| rendered-text check (inside step 10) | `10_render_synthesis.py` (template lint, double render, `check_rendered`, `r1old` outside section 5 refused) | pass; SYNTHESIS.md written |
| phase-B gating | step 10 on two copies of the key table: every hua / pun / crossasm / negctrl / no-gene-model key (123) set to `pending_phase_B`, and set to dummy values with status `requires_negctrl_review` | both render and pass the rendered-text check; prose reads correctly in both (§2.7, §4, tables `status`, `loci`, `oaf_loci`) |
| module tests touching the template | `ADHESOME_INTEGRATED_OUT=<out_final> python -B -m pytest -q -p no:cacheprovider tests/test_numbers_lint.py tests/test_synthesis_tables.py tests/test_audit_r1.py tests/test_key_numbers_r2.py` (scratch module) | 58 passed |
| strict docs lint of the rendered SYNTHESIS (stale values) | `ADHESOME_INTEGRATED_OUT=<out_final> python -B 11_lint_summaries.py --docs SYNTHESIS.md --root <out_final> --key-numbers <out_final>/key_numbers.tsv --out-dir <scratch>/f/lint_final --strict` | 0 mismatches, 0 anchors missing, 33 `stale_value` (exit 4 in strict mode); all 33 explained in §10 below: none unexplained |
| retired-wording scan of the rendered text outside §5 | own regex scan (retired list of COMMON_RULES + test FORBIDDEN list) | only legitimate uses remain: `single-copy` for Tso31 / nulls / depth (never in a TSOL18/TSOL16 sentence), `absent` only as the code-span state name, "rank 5/7" (census rank, ruled S3-11 wording), the file name `r2_boundary_mcorti_candidates.tsv`, one "8.0" that ends the Peruvian HT-junction split-read interval (not the GA IIx value; key `r2read_headline_tsol18_HT_junction_copies`) |
| evidence paths | every full path in the template checked to exist | 49 of 49 exist except `results/integrated/WRITERS_BRIEF.md` and `FIGURE_INPUTS_HANDOVER.md` (to be written by others; flagged in §9 of the template) |

Rendered scratch copy for reading: `<scratch>/f/SYNTHESIS.rendered_scratch.md` (key values of 08:15; do not cite).
Not run: `11_lint_summaries.py --strict` over the module summaries is R's (scratch run shows R's in-flight state:
C106-C113, C117, C118, C120 of `results/antigen_family/SUMMARY.md`, C186, C191 of `results/host_interface/SUMMARY.md`).

## 3. New keys (in `synthesis_template.final.key_numbers08.patch`, function `round2_keys()` of step 08)

| key | value at 08:15 | definition / source |
|---|---|---|
| `oaf_canonical_small_antigen_incl_completed__tsol_wbps` | 31 | canonical small-antigen architecture if fragments whose gene-level protein is complete after completion from another assembly count (frozen columns `canonical_small_antigen_r2` True, or `canonical_small_antigen` True with `gene_level_protein_status_r2 == complete_protein`); `config/frozen/family_membership.tsv`; the owner question of REPORT_B 13.3 |
| `oaf_egg_rna_evidence_coding_only__spliced_replicated_strong` / `__spliced_replicated` / `__spliced_one_library` | 4 / 41, 1 / 41, 3 / 41 | DISTINCT genes among the 42 annotated OAF models, egg class on the selected model counted on coding introns only (the conservative reading beside R's `oaf_egg_rna_evidence__*`, which count distinct genes on coding + UTR introns); `results/expression/r2_egg_splice_selected_models_summary.tsv` (`unit_set` OAF_42, `scale` new_selected_model_coding_only, `n_distinct_genes_at_level`) |
| `r2_boundary_band_bits` | 28-32 | sensitivity band of the family boundary: min / max over `r2_successive_removal_noncestode_bits` and `r2_L_mcorti_without_bridge`, rounded outward to whole bits (= the "28-32 bits" of ruling 6 / triage, now derived); `results/antigen_family/r2_key_numbers.tsv` |

Recomputed independently: 31 = 29 + TsM_000819700 + TsM_001089500 (frozen table read by hand); 28.1 / 31.8 -> 28-32;
coding-only strong genes 4 (TSOL18, TsM_000406700, TsM_000120000 = TsM_000085200, TsM_000334200).
Keys of module 06 the template uses (imported by reference by R's step 08 since 08:04; names unchanged):
`egg_tsol18_coding_introns_unique_rep1/2`, `egg_tsol18_coding_plus_utr_unique_rep1/2`, `egg_tsol16a_{coding_introns,utr_introns}_unique_rep1/2`,
`egg_class_oaf42_new_*`, `egg_class_oaf42_new_coding_only_*`, `egg_utr_background_expected_spurious_utr_introns`, and in
section 5 only `egg_tsol18_wbps19_introns_unique_rep1/2`, `egg_class_oaf42_old_*` (status `superseded_basis`).
Key statuses used by the template: 372 `ok`, 5 `superseded_basis` (all in §5), 4 `pending_phase_B` (gated sentences);
no `duplicate`, `supplement_only`, `supplementary_sensitivity`, `not_reported`, `legacy_rule` key.
Suggested (not done): extend `test_template_keys_exist_and_withdrawn_only_in_sections_5_6` to `superseded_basis`.

## 4. Renderer changes (`synthesis_template.final.renderer.patch`, `10_render_synthesis.py`)

1. `{{r1old:<key>}}` = db8a989 value of a key removed / changed in round 2 (`key_numbers_removed.tsv` /
   `key_numbers_changes.tsv`, `old_value`); refused (exit 3) outside section 5 ("## 5. Claims withdrawn"). Used for the
   withdrawn TSOL18 integer / GA IIx range, recall 0.051, H69Y "0 of 15", depth-only genome size, round-0 dosage.
2. New tables: `status` (freeze id + sha256, key count by status, regeneration stamp or "not yet written", phase-B
   items detected from `results/loci_next/`, number of pending keys), `egg_selected_models` (OAF models with a spliced
   egg fragment on the selected model, coding + UTR / coding / UTR counts per library, both classes; from
   `results/expression/r2_egg_splice_selected_models_classes.tsv`), `figure_build_status` (read at render time from
   `figures/BUILD_STATUS.tsv`, read-only; never typed).
3. `named_members`: egg column = `egg_rna_evidence_selected_model` (coding-only class beside it; stops if the column is
   missing), read-depth column = the call keyword only (the per-library median / range, which for TSOL18 ends at the GA
   IIx value 7.95, is dropped), published-variant text = "paralogous sequence variant in the genotypes where it is
   seen" (was "is a collapsed copy"), "PSV candidate sites" -> "paralogous-sequence-variant sites (Illumina maximum)",
   round-2 evidence sources rendered as "round-2 unit grade" (was a broken "( only; no RNA-seq read)").
4. `oaf_species` footnote: counting rule is in §7.
The round-1 tables `round2_items`, `owner_decisions`, `figures` stay in the code but are no longer used by the template.

## 5. Allow-list changes (`synthesis_template.final.allowlist.patch`)
A01 extended to `§2.4`-style references; removed A26, A27, A39, A41 (text no longer in the template); added A44 ruling
numbers, A45 `25-mer` / `21-mer`, A46 "Gauci & Lightowlers 2003", A47 "95 % profile-likelihood interval", A48 the
fixed locus-rule thresholds (anchors ≥ 63 bits, members ≥ 43 bits, ≥ 3 support clusters), A49 "margin 10 bits", A50 the
boundary evaluation levels (35 / 40 / 50 bits), A51 "5-contrast activation analysis" (name in the withdrawn lists),
A52 the quoted "42 genes" of the must-not list, A53 "six-frame". Each row has class and reason; none is a result.

## 6. Test changes (`synthesis_template.final.tests.patch`)
`test_numbers_lint.py`: `r1old:` placeholders are skipped by the key-existence test and must lie in section 5.
`test_synthesis_tables.py`: table set = `status` + 7 result tables + `figure_build_status` (was the round-1 list);
compactness test over the result tables; new tests: status / figure tables are read at render time; named members use
the selected-model egg class and print no range / "every isolate" / "not an allele".

## 7. Other module-11 change the lead must apply before the FINAL join (`synthesis_template.final.join_loci_dtype.patch`)
`join_loci.py`: the sensitivity loop writes `not_applicable_no_annotation` into the float column
`reported_<tag>_domain_confirmed_set_novel` for the unannotated Peruvian assemblies -> pandas `TypeError: Invalid value
'not_applicable_no_annotation' for dtype 'float64'` (reproduced at 07:53 as soon as phase B had written
`results/loci_next/tsol_hua/`). R's new `--pending` switch (08:13) avoids it in interim runs; the final run without it
will crash on the unchanged line. The patch casts the column to object before the assignment (scratch run exit 0; the
WBPS / Mexico numbers unchanged).

## 8. Departures from a ruling's or the triage's literal wording (and why)

| ruled / triage wording | template | why |
|---|---|---|
| ruling 10 "4-5 ... by the joint estimate across five libraries (4.3, 3.6-5.2) ... the three Illumina libraries taken alone give 5-7 (4-7 ...)" | the value of `r2read_headline_tsol18_copy_number` (names the method of each half: depth + Y69 fraction; mapping-free 25-mers) | brief F / `ruling10_estimate_check.md`: same numbers, the second half is another METHOD; both halves always together |
| ruling 10 "two inverted arms" | prose "a pair of inverted arms"; the literal phrase is in the key value `r2read_headline_tsol18_arrangement` | number words are lint findings in the template; meaning unchanged |
| ruling 11 "the assembly's ten units in two arms are not supported by reads" | "The assembly's arrangement ({{r2read_headline_tmul_assembled_array_units}} array units) is not supported by reads" | the table value is 9.7 unit equivalents in the two arms (ten is a rounding); number words |
| ruling 11 "each species rests on two libraries" | `r2read_headline_xsp_libraries_per_species` + "holds for T. saginata and T. asiatica; T. multiceps rests on a single short-read run plus PacBio runs" | REPORT_C2 item 8/9 and the key: T. multiceps = 1 short-read run + 3 PacBio runs (flagged as asked) |
| ruling 5 / triage claim 4 "absent from other material" / "may be absent from some isolates" | "may be missing from, or not represented in, some isolates" | `test_numbers_lint::test_rendered_wording_rules_outside_claims_withdrawn` forbids "absent" outside §5; the read team's own sentence adds "or not represented in" |
| claim 1 "between 35 and 50 bits"; "28-32 bits"; "fewer than about 30 % (central estimate 5 %)"; "contains no candidate" | band key `r2_SL_nontaeniid_free_band_bits` (31.8-55.0) with the counts at 35 / 40 / 50 bits; new key `r2_boundary_band_bits`; "5 % (95 % bootstrap interval 1-16 %) ... and 0.4-29 % over the inter-quartile range (not a confidence interval)"; "no family locus, no gene with an FnIII-like signal and no six-frame hit above 11.1 bits" | WP2-A's corrected sentences (team_family_structure §3): 30 % is the upper quartile of rates, not a bound; "candidates" is retired; "above 11 bits" corrected to 11.1 |
| claim 2 "sequence dosage about 2-3 times"; "TSOL16: about four copies" | 2.8-3.7 (final loci, key range); TSOL16 as supported sets by method + about 3.9 [3.3-4.9] | read team's final-loci values; number words |
| claim 3 "88 % identity" | `r2read_xsp_unit_identity_minimap2` ("0.8808 over 5,359 columns") | the key's form |
| claim 4 "each on a minority of reads (20-33 %)" | Y69 22-28 % and TSOL16B-type 20-33 % separately | canonical counts (REPORT_C); 20-33 % is the TSOL16B range |
| claim 6 "TSOL18 is transcribed in eggs (1,165 and 3,114 unique spliced fragments)"; triage "three other OAF models also reach the strong class" | 1,200 / 2,334 (coding introns) and 1,798 / 3,856 (with the 3'-UTR intron) on the selected model; 6 models = 5 genes strong incl. TSOL18 (coding only 5 models / 4 genes) | REPORT_D (S-006); counts genes, not models |
| S3-17 "One comparison defined in response to review" | "A single comparison ..." | number word |
| headline "5.36-kb unit", "about four copies of TSOL16", "12 other species" | 5,363-bp, about 3.9 [3.3-4.9], key `oaf_nontaeniid_genomes_searched` | keys; no number words |
| family names "Two named groups, not one family" | "separately named groups, not a single family" | number words |
| ruling 11 "(Fig 4E, Fig S13)" | figure numbers not cited; §8 renders the figure team's live status | the figure team is renumbering |

## 9. Contradictions found between team statements (for the lead / owner)
1. Ruling 11 "two libraries per species" vs read team / C2: T. multiceps 1 short-read run + 3 PacBio runs (template follows the key).
2. Ruling 10's wording vs the computed estimates (C2; template follows the key).
3. `team_reads_locus.md` still says TSO45-3A/5A "13-44 %" and "107" B-type fragments; REPORT_C corrected to 14-44 % and 106 (team report not edited; template uses keys).
4. `team_reads_locus.md` "about 5-8" vs its agent's "about 6-8" (C: 5-8; template uses the two keys).
5. T. multiceps per-locus 0.95 (figure data, CDS) vs 0.79 (named-type table, span): two features (C2); template quotes span, CDS labelled.
6. Triage "three other OAF models strong" vs REPORT_D "four other genes (five models)".
7. `team_figures.md` (Fig 4E / S13 gate: "qualified, not passed") vs ruling 11 "accepted as passed" (now `r2read_positive_control_tmul`).
8. Triage claim 2 "two unit-to-flank ends and inverted flank-unit junctions" vs read team round 2: the inverted junctions are the ends of a single ~326-bp spacer between partial unit ends (template uses the read team).
9. Triage claim 1 "constant for floors" / "H. taeniaeformis 25-37" vs WP2-A: Taenia constant only for floors 25-35 (at most 2 genes lost at 40-50), H. taeniaeformis 25-38 (template uses WP2-A keys).
10. Name "TSO45-4B": module 11 rule (transcript AF267119 / Q9BKD7) vs the earlier brief (Q9BKD7 / AF267124) - open owner question (REPORT_B 13.1); the template names neither as owner.
11. Canonical small antigens 33 / 29 / 31 (REPORT_B; owner question; all three keyed now).
12. In-place `results/integrated/gene_models/family_member_table.tsv` (as read 07:55) still carries retired text: `copy_number_call` "best estimate ~4.2 (median 4.2, range 3.3-8.0 over 5 libraries)" for TSOL18, `published_variant_forms` "... in every isolate, not an allele", column `integer_copy_number_depth_and_allele_fraction` - REPORT_C2 changed the source `call` texts; the member table (WP2-C e08) must be regenerated / the published-variant text fixed (R task 2 / WP2-C). The new renderer no longer prints these cells.
13. REPORT_D open question 2 (frame offset of the joined L084 model vs its 3' fragment) and 6 (e02 columns on the round-1 model) remain open; listed in the limitations.

## 10. The 33 stale-value hits of the strict docs lint (all explained; none is a stale number)
- Intended quotes of withdrawn values in §5 (via `{{r1old:}}` or superseded-basis keys): `4.5 (4.0-6.5)`, `0.051`,
  `0 of 15`, `2.90 (2.60-3.34) ...`, `190-236` (twice in the row), `1165 / 3114`, `6.3 % (196/3108)`, and the round-0
  table `old_new` (`163`, `155`, `16 / 34`, `96 / 217`): 13 hits.
- Same quantity under a renamed or re-sourced key (value legitimately unchanged): `190-236` in §2.2 / §3.3 (now inside
  the genome-size sentence of ruling 13), `1450` (WBPS high-confidence loci, x2), `6.3 % (196/3108)` in §4 (the old label
  precision, quoted with both denominators), `8 / 356` (TsM_000120000 coding intron, x2), `1 / 0` in the egg table
  (TSOL16A coding introns: the same introns as the old WBPS19-intron count): 8 hits.
- Coincidence of a different quantity: `241` (Mexico domain-confirmed set), `163` x2 (T. asiatica / T. multiceps
  assembled loci), `155` (155/161), `159` (TSOL16 T37M 45/159), `220` / `222` (inside 220.3 / 222.3), `28 / 42`
  (predicted secreted or GPI-anchored), `1 / 0` x4 (16K null counts "above / below the null 1 / 0"): 12 hits.

## 11. For the figure team (collected into FIGURE_INPUTS_HANDOVER by the lead)
- The synthesis renders figure / table status from `figures/BUILD_STATUS.tsv` at render time (no typed status);
  keep the columns `product_id, kind, status, reason, time`.
- Printed numbers the synthesis uses for figure content: egg evidence `egg_tsol18_*`, `egg_tsol16a_*`,
  `egg_class_oaf42_new_*`, `oaf_egg_rna_evidence__*`, `oaf_egg_rna_evidence_coding_only__*` (new); copy number
  `r2read_headline_tsol18_copy_number` + the four `r2read_jl__TSOL18_unit_body__*` estimates; cross-species
  `r2read_positive_control_tmul`, `r2read_headline_tmul_*`, `r2read_headline_xsp_libraries_per_species`.
- Do not use: the member-table `copy_number_call` text and `egg_rna_evidence_gene` for family statements (§9 item 12).
