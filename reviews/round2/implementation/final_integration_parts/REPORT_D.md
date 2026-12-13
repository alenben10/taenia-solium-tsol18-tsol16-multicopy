# Report D - egg splice evidence on the SELECTED gene models (review S-006); modules 06 / 14 / member table

Agent D, final integration, 2026-12-13. No git write command; nothing outside the ownership of brief D was edited
(two exceptions, both recorded below as effects of re-runs, not edits). One thread, `nice -n 10`, caches only: no BAM
re-read except one small region fetch for an independent check; no salmon, HISAT2 or other expensive step.

## 0. Numbers first

| item | value |
|---|---|
| rule | `workflow/06_expression/docs/r2_egg_splice_rule.md`; **sha256 as fixed f2c081a0904d6b6d94dd6574fbd5916a36da6fc013e3b1c43a6e6fcf5f4b8321, recorded 2026-12-13T06:23:19-05:00, before any count** (`r2_egg_splice_rule.md.sha256`). Current file (with DEVIATIONS D1-D5) 1206e9cf4188adf93fc30cde4ce6c3a8b470522a56a97db7d1f7dcf264f0de89 |
| class basis | `egg_rna_evidence_selected_model` = distinct unique spliced fragments over coding + UTR introns of the selected model, rule of step 17 unchanged (S = 1, K = 5); `class_coding_introns_only` beside it |
| TSOL18, old headline | 1,165 / 3,114 (4,279) = 26 / 245 at 1895-2087 + 0 / 0 at WBPS19 2394-2956 + 1,139 / 2,869 at 3007-3084 (3'-UTR intron of the curated model; 94 % of the count) |
| TSOL18, coding introns of the curated 130-aa model | **1,200 / 2,334 distinct fragments** (per-intron sums 1,201 / 2,334 = the reviewer's numbers; one library-1 fragment spans both coding introns); pooled 3,534 (3,535 per intron = 271 + 3,264) |
| TSOL18, with the 3'-UTR intron | **1,798 / 3,856 distinct** (UTR intron alone 1,139 / 2,869; alternative donor 3011-3084 314 / 126 listed as alternative, not counted); class strong (also strong on coding only) |
| TSOL16A (TsM_000130200) | coding 1 / 0; 3'-UTR intron 5801-5879 2 / 183 (51 bp after the stop; GT-AG; 194 pooled); total 3 / 183; class **one library -> replicated** (coding only: one library) |
| 42 OAF annotated gene models, strong / replicated / one library | **4 / 1 / 3 -> 6 (5 genes) / 2 / 1**; coding introns only 5 (4 genes) / 1 / 3 |
| 60 WBPS19 family genes (incl. 3 noFnIII) | 4 / 2 / 4 -> 7 (6) / 3 / 2; coding only 5 (4) / 3 / 4 |
| 35 loci without a gene model | none before (no gene-level class) -> no spliced read 24, single exon 11 |
| class changes | 8 of 60 genes (list in section 3) |
| reviewer's numbers | 271 / 3,264 / 0 / 4,008 / 440 and 1,201 / 2,334 and TSOL16A 185: reproduced exactly from the junction cache AND by an independent pysam recount of the two egg BAMs at the two loci |
| module 14 | calibrated egg-specific genes 16 -> 18; secreted / GPI 8 (5 OAF) unchanged; replicated secreted / GPI 6 -> 7 (OAF 3 -> 4) |
| two-run identity | chain (06.17 --loci-only, 06.31, 06.30, 14.30 calibrated x2, 14.23, 11a gene models) run twice: **178 files byte-identical** (runs 9/10 on the final code) |
| tests | module 06: 15 pass (8 new; 5 code mutations all caught); module 14: 40 pass (2 new); gene models: 40 pass, 1 skipped (pysam, pre-existing) |

## 1. The rule (task 1)

Written and hashed before any count under it (sha256 and time above); only the review's own numbers had been checked
against the junction cache to confirm the problem statement. Content: units = the 95 rows of
`r2_model_evidence_classes.tsv`; selected model = `r2_model` (curated where curated; round-2 fragments / completed /
joined models as graded); (a) coding introns = gaps between consecutive exons on one WBPS19 contig where the CDS
continues (round-2 models: CDS = first `cds_length` nt); (b) UTR introns = annotated UTR introns of a round-2 model
plus junctions in a 2-kb window after the stop / before the start (only if that codon lies on WBPS19), truncated at the
next same-strand gene, canonical on the gene strand with the strand call agreeing, >= 2 unique fragments in >= 1
library of the splice-evidence set (10 M egg subsets excluded), one per overlapping set (highest pooled support);
(c) other junctions in the gene span: listed, never classed. Class on (a) + (b), coding-only beside it; single-exon
models not scored; fragments scored on their introns with their flag; units sharing introns (joined model) each get
their class and are tallied once as genes; nothing about protein. Argument for (a) + (b): a fragment spliced exactly
at a canonical intron cannot come from the DNA background (0 of 199,791 random intergenic GT..AG pairs; gDNA control
none on annotated introns), so it is RNA of that transcript whether the intron is coding or UTR; otherwise the class
depends on whether a CDS-only annotation happens to contain a UTR intron (TSOL18 yes by error, TSOL16A no).
Quirks Q1 (`rna_levels` "< S" vs 0) and Q2 (e1 when local background not assessable) documented, not changed: Q1 has
no effect (S = 1); Q2: no family gene falls back to e1 under the new counting.

DEVIATIONS (in the rule file): D1 a unit whose CDS span overlaps this model's (joined model / its fragment) does not
truncate the window (decided before the first run; without it TsM_000120000's 3' window would be empty because the
joined model's CDS ends 2 bp further); D2 label `crosses_cds_boundary_or_window_edge` for (c); D3 header time 06:24 vs
recorded 06:23:19; D4 descriptive column `distance_from_cds_end_bp`; D5 windows clipped to the contig (found by the
fixture test; only `utr_windows` text and the R8 window length changed, intron table / counts / classes identical).
R8 background check (declared in advance): 589 qualifying egg junctions in 47.2 Mb of space >= 2 kb from every gene ->
2.87 expected in the 229,821 bp of windows (0.55 for >= 5 fragments in both libraries). These are spliced RNA of
unannotated transcripts, so the figure bounds mis-assignment to the wrong transcript, not false RNA evidence. Every UTR
intron with egg fragments starts within 8-51 bp of the gene's stop codon.

## 2. Recount (task 2)

New step `workflow/06_expression/31_egg_splice_selected_models.py` (~55 s, 1.2 GB, 1 thread). Inputs: the step-10
fragment-level junction tables of the two full-depth egg BAMs (the source of the calibrated classes), the splice-
evidence genome-wide junction table (support, motif, strand, cyst libraries), the gene-model tables; `rna_levels` and
`combine` are compiled from the source of step 17 (no re-implementation). Outputs (`results/expression/`):
`r2_egg_splice_selected_models.tsv` (95 units x 2 libraries), `_introns.tsv` (179 junction rows: 147 coding, 15 utr_3p,
2 utr_5p, 15 other), `_classes.tsv` (old class on WBPS19 introns, new class, coding-only class, coverage-scale class,
reason, shared units, cyst per stage group), `_summary.tsv` (tallies with distinct genes, background, parameters),
`r2_egg_splice_key_numbers.tsv`, `fig_egg_evidence_selected_models_data.tsv`.
Verification: TSOL18 and TSOL16A per-junction counts from the cache by awk, from the genome-wide table, and by an
independent pysam pass over the BAM regions (mate suffix /1 /2 stripped, primary, anchors >= 8, every mate NH = 1):
all identical (26/245, 1175/2089, 0/0, 1139/2869, 314/126; coding distinct 1200/2334, total 1798/3856; TSOL16A 0/0,
1/0, 2/183). No egg junction with >= 2 fragments in a window is missing from the genome-wide table.
Cysticercus libraries: same assignment applied (10 M pairs, sums over introns; no fragment ids there). 26 units have
spliced fragments on coding introns of the selected model, 27 with UTR introns (OAF 42: 17 / 18); per unit the coding
counts equal the member table's `spliced_unique_non_egg_libraries_selected_model` for all 95 units, including the 7
whose model changed in round 2 -> "some members are transcribed in cysticerci" is unaffected.

## 3. Old -> new (task 4; `egg_evidence_old_vs_new.tsv`)

Genes whose class changed (8 of 60):
* TsM_000085200 no spliced read -> strong: its selected model is the joined gene TsM_000085200 + TsM_000120000; the
  fragments are those of TsM_000120000's 3' introns (coding 8 / 356, 3'-UTR 1810-1901 11 / 485): same gene, counted once.
* TsM_000130200 (TSOL16A) one library -> replicated: 3'-UTR intron 5801-5879 (2 / 183); coding only: one library.
* TsM_000955400 one library -> replicated: 3'-UTR intron 15183-15259 (3 / 180); coding only: one library.
* TsM_000621200 replicated -> strong: 3'-UTR intron 5509-5598 (4 / 103); coding only: replicated.
* TsM_000235800 (noFnIII, not a member) replicated -> strong: 3'-UTR intron 2009-2098 (6 / 41).
* TsM_000501100 (noFnIII) no spliced read -> replicated: its round-2 3'-fragment model (coding intron 8 / 2).
* TsM_000833000, TsM_001169900 single exon -> no spliced read: their selected (read-corrected) models have introns.
Unchanged: TSOL18, TsM_000406700, TsM_000120000, TsM_000334200 strong; TsM_000794200, TsM_000580600 one library.
Current statement and keys: `results/expression/SUMMARY.md` section 5 (`egg_family_evidence_by_class.tsv`, set
OAF_list_current_proteome_family_members: 4 / 1 / 3); new: section 5b, `r2_egg_splice_selected_models_summary.tsv`,
keys `egg_class_oaf42_{old,new,new_coding_only}_*` in `r2_egg_splice_key_numbers.tsv`.

Triage statement ("three other OAF models also reach the strong spliced class, mainly in the second library; the text
gives their counts and does not say 'only TSOL18'"): holds in substance, the number changes: on coding + UTR introns
FOUR other OAF genes (five annotated models) are strong - TsM_000406700 (248 / 3,887), TsM_000120000 = TsM_000085200
(16 / 611), TsM_000334200 (5 / 275), TsM_000621200 (5 / 104) - all mainly in library 2; on coding introns only it is
still three genes (TsM_000406700, TsM_000120000 [+ TsM_000085200], TsM_000334200).

**Supported sentence:** "In the two egg libraries, which are mostly genomic DNA, 1,200 and 2,334 unique fragments are
spliced at the two coding introns of the curated 130-aa TSOL18 model (1,798 and 3,856 including its 3'-UTR intron;
sums over the 4-5 collapsed copies). Spliced egg fragments also place four other OAF genes in the strong class
(TsM_000406700; TsM_000120000, joined to TsM_000085200; TsM_000334200; TsM_000621200; mostly in the second library) and
TSOL16A in the replicated class, almost entirely through its 3'-UTR intron (2 and 183 fragments; 1 and 0 on its coding
introns)." Never "only TSOL18 is expressed in eggs"; no stage call for members without spliced reads; nothing about
protein.

Exon-coverage statement: the analysis is unchanged; the two module-14 sentences that rested on TSOL18 being "the only
egg-specific gene in the strongest class (a, ... exon coverage above background)" were reworded (class a is now named
with the copy-number caveat, not used as evidence); module 06 SUMMARY 5b states that no statement rests on coverage.

## 4. Propagation (task 3)

* Module 06: `gene_stage_summary.tsv` + 9 appended columns (`egg_splice_selected_model`, `egg_spliced_selected_{coding,
  utr,coding_plus_utr}_unique_rep1/2`, `egg_rna_evidence_selected_model`, `..._coding_introns_only`; `not_family_unit`
  elsewhere); `egg_evidence_family_loci.tsv` + 6 appended columns (unit, its selected model, class, coding-only class,
  coding + UTR counts); `egg_family_evidence_by_class.tsv` + rows of scales `egg_rna_evidence_selected_model` and
  `..._coding_introns_only` (all WBPS gene sets, plus 95-unit and 35-locus sets). Existing columns keep their meaning
  (WBPS19 introns, genome-wide); no `_wbps19_introns` rename was needed. `SUMMARY.md` (generator `30_summary_md.py`):
  new section 5b, notes in 5 / 6 / 7, limitation 2, schema section 10. README: step row, antigen table, limitation 11,
  closing section.
* Step 17 `--loci-only` re-run live (my ownership; 9 s): its on-disk outputs were stale against its current code and
  inputs - `egg_evidence_family_loci.tsv` still carried the retired label "TSO45-4B (contig edge)" (L011), the old-flag
  counts of the adhesome / surface sets differed by 1-2 (master changed by other teams) and
  `egg_family_loci_vs_splice_evidence.tsv` still had a file time instead of the content id. All class columns identical.
  Checked first in a scratch sandbox (17 + 31 there = in-place bytes afterwards).
* Module 14: `30_egg_specific_table.py` - in calibrated mode the class of the 60 family genes is replaced by
  `egg_evidence_class_selected_model` (default `--egg-evidence-selected-models`; `--no-selected-models` reproduces the 6
  previous calibrated tables byte for byte, checked); new columns `egg_evidence_class_wbps19_introns`,
  `egg_evidence_class_basis`, `egg_rna_evidence_selected_model`; run.json records the replacement and no longer the
  source file time (it made identical runs differ). Changes: 4 genes b1 (TsM_000085200 e, TSOL16A b2, TsM_000501100 e,
  TsM_000955400 b2); egg-specific 16 -> 18 (+ TsM_000085200, TsM_000501100, both fragments without a secretion call;
  TSOL16A stays out: 2.8 TPM in a cyst library); genes with a spliced class 877 -> 879; secreted / GPI 8, OAF 5
  unchanged; replicated secreted / GPI 6 -> 7, OAF share 3/6 (50 %, 72.3 %) -> 4/7 (57.1 %, 75.2 %); round-0 membership
  3/7 (42.9 %, 64.5 %). The B fragment rule is untouched (test_30_fragment_rule passes). `egg_results.fragment.md` is
  hand-maintained (no generator exists): edited by hand, every number taken from the regenerated tables; `SUMMARY.md`
  rebuilt by `23_write_summary.py` (only the egg section differs).
* Member table (e08): `egg_spliced_selected_model_rep1/2` keep their definition (sum over the coding introns of the
  selected model) but are now counted on the ROUND-2 model (before: the withdrawn / superseded round-1 model for the 7
  units changed in round 2; values change for TsM_000085200 0/0 -> 8/356; others equal); 12 appended columns
  (`egg_rna_evidence_selected_model`, `..._coding_introns_only`, `egg_spliced_selected_{coding,utr,coding_plus_utr}_
  unique_rep1/2`, `egg_utr_introns_selected_model`, `egg_other_junctions_selected_model`, `egg_evidence_shared_with_units`,
  `egg_class_change_vs_wbps19`), dictionary group `14_egg_selected_model`; summary gains dimension
  `egg_rna_evidence_selected_model`; `old_tier1_fate.tsv` + column `egg_rna_evidence_selected_model`; e08 stops if step
  31's table is missing and marks cells `stale:rerun_module06_step31` (warning) if it was counted on another model.
  e09: WPE_REPORT.md gains the selected-model class (Tier-1 line and spot table) and one explanatory paragraph.

## 5. Regeneration (task 5; `regenerate_steps_additions_D.tsv`)

* NEW 145 (pass 1+2) `06.31_egg_splice_selected_models`: after 140 (17 --loci-only rewrites the three tables 31 appends
  to; 140 -> 145 is a fixed point), before 170, 500 / 505 and 860.
* UPDATE 170 (06.30_summary_md, command unchanged), 505 (14.30 egg table: new input, override, run.json), 860 (11a:
  e08 reads the step-31 table).
* Proof: the chain 06.17 --loci-only -> 06.31 -> 06.30 -> 14.30 calibrated (current and round-0 membership) -> 14.23 ->
  gene-model `run_all.sh` run twice in place on the final code: 178 files (results/expression, results/host_interface,
  results/integrated/gene_models without work/ and superseded/) sha256-identical. Each code change after the first proof
  was followed by a new pair of runs (pairs 1/2, 3/4 [failed: run.json file time -> fixed], 5/6, 7/8, 9/10).

## 6. For the figure team (do not use the old inputs for family statements)

| figure | old input / column | new input / column | legend facts |
|---|---|---|---|
| Fig 6A, family points | `results/expression/fig_egg_evidence_spliced_data.tsv` (`spliced_frag_unique_rep1/2`, `egg_rna_evidence`; WBPS19 introns) | `results/expression/fig_egg_evidence_selected_models_data.tsv`: x / y = `egg_spliced_coding_plus_utr_unique_rep1/2`, class `egg_rna_evidence_selected_model`; coding-only `egg_spliced_coding_unique_rep1/2`, `class_coding_introns_only`; plot TsM_000085200 / TsM_000120000 once (`shared_evidence_units`) | TSOL18 1,798 / 3,856 (coding 1,200 / 2,334; 3'-UTR 1,139 / 2,869; old 1,165 / 3,114 = 26 / 245 + 0 + 1,139 / 2,869); TSOL16A 3 / 183 (coding 1 / 0, 3'-UTR 5801-5879 2 / 183), replicated; counts at collapsed loci are sums over copies (TSOL18 4-5 units). The genome-wide cloud stays on `fig_egg_evidence_spliced_data.tsv` (WBPS19 scale) |
| Fig 6B | `splice_evidence/fig_junction_support_by_stage_data.tsv` summed over locus-model introns | eggs per library: `r2_egg_splice_selected_models.tsv` (`frag_coding_introns`, `frag_utr_introns`, `frag_coding_plus_utr`); other stage groups: `r2_egg_splice_selected_models_classes.tsv` `cyst_coding__<stage>`, `cyst_utr__<stage>` (10 M pairs, sums over introns) | groups have 1-6 libraries (S-026) |
| Fig 5A, TSOL18 arcs | `model_intron_evidence.tsv` | numbers unchanged; categories from `r2_egg_splice_selected_models_introns.tsv` (unit TsM_000390400): 1895-2087 and 2394-2951 coding, 3007-3084 `utr_3p` (20 bp after the stop), 3011-3084 alternative donor; WBPS19 2394-2956 = 0 | the 3' gradient (S-023) |
| Fig S14A, TSOL16A | 5801-5879 "no model" | `r2_egg_splice_selected_models_introns.tsv`: `utr_3p`, 2 / 183, 51 bp after the stop | |
| Table 3 "Egg RNA evidence class" | `family_member_table.tsv` `egg_rna_evidence_gene` | `egg_rna_evidence_selected_model` (coding-only: `egg_rna_evidence_selected_model_coding_introns_only`); counts `egg_spliced_selected_coding_plus_utr_unique_rep1/2` and `egg_spliced_selected_coding_unique_rep1/2` | TSOL16A replicated (1 / 0 coding; 2 / 183 3'-UTR); Tsol15 / TsM_000120000 strong (16 / 611); locus rows now have a class (none spliced) |
| printed numbers | - | keys in `results/expression/r2_egg_splice_key_numbers.tsv` (`egg_tsol18_*`, `egg_tsol16a_*`, `egg_class_oaf42_*`); distinct-gene tallies in `r2_egg_splice_selected_models_summary.tsv` | |
| do not use | `egg_evidence_genes.tsv` `egg_rna_evidence` / `spliced_frag_unique_*` and the member table `egg_rna_evidence_gene` / `egg_spliced_unique_rep1/2` for FAMILY statements (genome-wide WBPS19 scale only); any file under `superseded/r2_egg_wbps19_introns/` | | |
Fig S15 / S20 (genome-wide) are unchanged.

## 7. Files

Created: `workflow/06_expression/31_egg_splice_selected_models.py`; `workflow/06_expression/docs/r2_egg_splice_rule.md`,
`r2_egg_splice_rule.md.sha256`; `workflow/06_expression/tests/test_egg_splice_selected_models.py`;
`workflow/14_host_interface/tests/test_30_selected_model_override.py`; `results/expression/r2_egg_splice_selected_models.tsv`,
`_introns.tsv`, `_classes.tsv`, `_summary.tsv`, `r2_egg_splice_key_numbers.tsv`, `fig_egg_evidence_selected_models_data.tsv`;
`results/expression/superseded/r2_egg_wbps19_introns/` (gene_stage_summary, egg_evidence_family_loci,
egg_family_evidence_by_class, egg_evidence_summary_counts, egg_family_loci_vs_splice_evidence, SUMMARY.md, SHA256SUMS);
`results/host_interface/superseded/r2_egg_wbps19_introns/` (10 calibrated / summary files + fragment.md, SHA256SUMS);
`results/integrated/gene_models/superseded/r2_egg_wbps19_introns/` (member table, dictionary, summary, old_tier1_fate,
WPE_REPORT.md, SHA256SUMS); this directory: `REPORT_D.md`, `egg_evidence_old_vs_new.tsv`, `regenerate_steps_additions_D.tsv`.
Changed (code / docs): `workflow/06_expression/30_summary_md.py`, `README.md`; `workflow/14_host_interface/30_egg_specific_table.py`,
`README.md`; `workflow/11_integration/gene_models/e08_member_table.py`, `e08_dictionary.py`, `e09_report.py`.
Changed (outputs): `results/expression/` SUMMARY.md, gene_stage_summary.tsv, egg_evidence_family_loci.tsv,
egg_family_evidence_by_class.tsv, egg_evidence_summary_counts.tsv, egg_family_loci_vs_splice_evidence.tsv (the other
step-17 outputs were rewritten with identical bytes); `results/host_interface/` egg_specific_genes / _secreted /
_family_summary (+ .membership_round0) / egg_named_genes_check `.calibrated.tsv`, egg_interim_vs_calibrated_crosstab.tsv,
egg_named_genes_interim_vs_calibrated.tsv, egg_table.calibrated[.membership_round0].run.json, egg_results.fragment.md
(hand), SUMMARY.md; `results/integrated/gene_models/` family_member_table.tsv, .data_dictionary.tsv,
family_member_summary.tsv, old_tier1_fate.tsv, WPE_REPORT.md.
Outside my edits but rewritten by the required gene-model chain run: `results/integrated/gene_models/nomenclature_label_occurrences.tsv`
(e07 scans module-10 files; `results/antigen_family/SUMMARY.md` and two module-10 test files were edited by another
agent after the 05:58 gene-model run) - for A2 / B to confirm.
Scratch (safe to delete): my files in the session scratchpad (`chain_D.sh`, `hash_D.sh`, `chain_run*.sha256`,
`*_before.sha256`, `gm_run1.log`, `classes_run8.tsv`, `m14_noselect/`, `e0*.py.orig`); the 183 MB sandbox was deleted.

## 8. Failed / substituted / not verified

* Not verified: the full module-14 pipeline (`run_round1_screens.sh`, module 09) was not run; only the two calibrated
  calls of `30_egg_specific_table.py` (same arguments) and `23_write_summary.py`. The interim-rule outputs are not
  affected by the change (override only in calibrated mode) and were not re-run.
* Not verified: `fig_egg_evidence.py` (PNG / PDF) was not re-run; the new figure data come from step 31.
* Substituted: "via their generators" for module 14's `egg_results.fragment.md` - it has no generator; hand edit.
* The UTR-intron assignment rests on position, strand, motif and support (no transcript assembly); R8 bounds
  mis-assignment at 2.87 junctions over all windows. The 7 UTR introns with egg reads all start 8-51 bp after a stop.
* The production search finished by itself at 07:00:21 (driver.status "exited rc=0"); I did not touch it or the units.

## 9. Open issues for the lead / owner

1. Joined model: TsM_000085200 and TsM_000120000 now both show "strong" from the same fragments (one gene by the
   joined model, whose 5' end is unresolved). The paper should count genes ("four other OAF genes (five annotated
   models)") - wording to be confirmed.
2. Gene-model detail for the gene-model owner: the joined model's CDS ends at contig_02710:1910, the 3' fragment's at
   1912 (2-nt frame offset in the shared exon; the catalogue has no phase for models without a start Met). No count is
   affected (nearest junction 10 bp away), but one of the two frames is wrong.
3. Triage wording "three other OAF models ... strong" becomes four genes on the canonical class (three on coding
   introns only); the must-not "stage of T. solium members other than TSOL18" - the supported sentence reports spliced
   fragments and classes only; please confirm it is compatible.
4. Three class rises rest on one 3'-UTR intron each (TSOL16A, TsM_000955400, TsM_000621200; TsM_000235800 is not a
   member). If the owner prefers the conservative reading, the coding-only class is in every table beside it.
5. Step 17's on-disk outputs were stale (retired label TSO45-4B in `egg_evidence_family_loci.tsv`); re-run now. Its
   old-flag counts depend on `tsol_adhesome_master.tsv`, which A2 is editing: 06.17 / 06.31 must be re-run after the
   final master (the regeneration order does this).
6. `spliced_unique_non_egg_libraries_selected_model` and `junctions_outside_selected_cds_gene_strand` of the member table
   (module-11 e02, not egg columns) are still computed on the round-1 model; the non-egg values equal the selected-model
   counts for all 95 units today, but the code path should move to the round-2 model (owner of e02 / module 11).
