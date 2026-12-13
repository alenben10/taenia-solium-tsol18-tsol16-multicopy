# WP-4 report — Fig 4 `copy_number`, Fig S9 `s_read_variants`, Fig S10 `s_xsp_copy_number`

2026-12-13. Coder of WP-4. Scripts: `fig4_copy_number.py` (rewritten in place), `figS_read_variants.py`, `figS_xsp_copy_number.py`.

## 1. Status
| id | key | size | strict status | lint | validator |
|---|---|---|---|---|---|
| Fig4 | copy_number | 170 × 180 mm | FINAL (figures/final) | 0 findings | 14/14 PASS |
| FigS9 | s_read_variants | 170 × 185 mm | FINAL | 0 errors (3 data-wording warnings: record names 'TSO45-4B' in the published-records column) | 14/14 PASS |
| FigS10 | s_xsp_copy_number | 170 × 200 mm | FINAL | 0 | 14/14 PASS |

No input of the three is freeze-dependent; the report gate `reads_locus` is satisfied, so all three render FINAL in strict mode.
Measured (Fig 4): A data 93.0 × 42.2 mm; B-C rows 4.67 mm (42.0 mm / 9); D 50.2 × 35.8 mm; E 58.6 × 29.4 mm (row plot).
Fig S9: 45-degree heads at 5.2-mm pitch, rows 3.6 mm, annotated cells of A 5.2 × 3.6 mm with ≤ 3 characters.

## 2. Files
- Retired: `retired/fig4_copy_number.py` (old Fig 4; **WP-5 takes old panel B, `data_b` / `draw_b` / `B_SETS_REJOINED`, from there**;
  `derive/fig4b_dosage_ecdf.py` left in place), `retired/figS11_read_variants.py`, `retired/figS13_xspecies_copy_number.py`.
- Manifest `figures.tsv`: rows Fig4, FigS9, FigS10 replaced; FigS11, FigS13 removed. NOTE for WP-5: the old rows FigS9
  (`figS9_copy_number_all_loci.py`) and FigS10 (`figS10_library_diagnostics.py`) were replaced by my new ids; those two scripts are
  still in place and, if run, would write `FigS9.*` / `FigS10.*` over mine — they need their new ids (S5/S6, S3/S8) first.
- Superseded exports: `figures/superseded/20261213T065451/figures/draft/{Fig4,FigS9,FigS10,FigS11,FigS13}.*`.
- Registry rows appended: `variant_fractions_r2`, `copy_number_inputs_r2`, `xsp_named_type_depth`, `key_numbers_r2_reads`
  (all checked on disk, none on `r2_superseded_files.tsv`). Existing rows used instead of brief names: `variant_counts_summary`
  (= brief's variant_counts_summary_r2), `zambia_library_characterisation`. `r2_fig_xsp_copy_number.tsv` not needed (the
  per-locus values come from `xsp_kmer_copy_number_loci`, asserted equal to the named-type table).
- Legends: `figures/legends/copy_number.md` (329 words: the required sentences of R10, R11, R12, S-007, S-009, S-010, S-013 and
  the citation order do not fit 250; WP-LEGENDS to tighten), `s_read_variants.md` (162), `s_xsp_copy_number.md` (191); refs
  resolve, wording check 0. Old fragments `Fig4.md`, `FigS9.md`, `FigS10.md`, `FigS11.md`, `FigS13.md` -> `figures/legends/retired/`
  (FigS9/FigS10 hold WP-5's old text).
- Recheck crops: `figures/review/recheck/Fig4_{A-001,A-037,A-038,A-041,A-042,S-001,S-003,S-010,S-011,S-013,S-042}.png`,
  `FigS9_{A-076,A-077,S-035}.png`, `FigS10_{A-080,A-081,S-004}.png`.
- figstyle (additive, tests 119 selected + infrastructure 38 pass): `names.COPY_AXES["ratio"] = "Read copies per assembled copy"`.

## 3. Equality with the tables (asserted in the scripts)
- Table 2 part A: the three joint estimates and supported sets (value, interval, set) equal.
- Table 2 part B: 31 per-library values equal (flank, TSOL16 contig, Tso31, Tso31-like; depth and 25-mers).
  **Disagreement:** row 'TSOL18 unit' of Table 2 part B is the whole unit 1–5,363 (copy_number_cross_library: 4.10, 6.47, 3.97,
  4.53, 5.67; 25-mers 7.32, 4.50, 6.00); Fig 4A draws the unit body 1–4,609 (r2_copy_number_inputs: 3.90, 6.42, 3.82, 4.30, 5.34;
  25-mers 7.09, 4.44, 5.82), the target of the joint estimate in the same table and the read team's headline 25-mer values. Not
  papered over: the script prints the eight differences; WP-TABLES should switch part B to the body (or the lead decides).
- Table S6 part A: 36 read counts equal (same counting rule); part D: 495 cell counts of Fig S9B equal.
- ts_genotypes (Table S7, draft) part C: 9 pooled 454 fractions of Fig S9A equal.
- xsp_named_type_copy_number: 133 per-locus values equal to Fig S10B (locus span).
- Other table notes for WP-TABLES (not mine): Table 2 prints 'Taenia multiceps' in full and 'L012'/'L013' in rendered cells
  (lead ruling 2); Table S6 writes 0/n as 'not detected', the figures 'not seen' (R12 wording).

## 4. HANDOVER spots (`# HANDOVER:` in the scripts)
fig4: ruled joint-estimate key (row 'depth + allele fraction | five libraries', asserted equal to key
`r2read_jl__TSOL18_unit_body__depth_allele_fraction_five_libraries__continuous_N`); canonical variant counts (19/77 asserted);
libraries per species (counted); canonical T. multiceps array keys (`r2read_headline_tmul_*` value_raw, read through
`key_numbers_r2_reads` because their status 'range' is not printable by `fs.numbers`). figS_read_variants: canonical variant
counts. figS_xsp_copy_number: libraries per species; T. multiceps array keys; T. multiceps per-locus value (0.79 = locus span;
the 0.95 of old S13 was the coding-sequence estimate of the same loci). No RESPONSE row needed "deferred": every value is drawn.

## 5. RESPONSE (18 rows of WP-4)
fixed 16 (A-037, A-042, A-076, A-077, A-080, A-081, S-001, S-003, S-004, S-008, S-010, S-011, S-013, S-035, S-042, S-050),
fixed differently 2 (A-038: dodge only where marks touch; A-041: '1 in 5'/'1 in 4' at the outer side of
their lines, 1.75 mm apart). S-007, S-009 are WP-LEGENDS' (draft sentences are in `copy_number.md`).

## 6. Messages checked against the drawn data (ruling 10)
- copy_number: agrees; propose adding "the TSOL16B-type pair is also on 3/8 reads of Peruvian genotype 2" (S-009).
- s_read_variants: the drawn content changed (published TSO45-type sites under the ruled counting rule instead of round-1 de-novo
  coding variants). Proposed: "Which libraries share a genotype, and the published TSO45-type differences on the reads of nine
  libraries: the TSO45-3A/5A-type copy is on 14–44 % of reads in four libraries and on 7/129, 3/120 and 0/100 reads of Mexican
  genotype A."
- s_xsp_copy_number: agrees.

## 7. Lint false positives and wording conflicts (LEAD_RULINGS 11)
- Capitals lint: '$\mathit{Tso31}$-like\nlocus' reads as the lower-case word 'X-like' -> '-like' moved into the mathtext.
- Copy-axis lint refused 'Read copies per assembled copy' (S-004's title) -> registered as a third COPY_AXES entry.
- The ruled sentence "the copy may be absent from, or not represented in, some isolates" (brief f, S-007) fails the wording check
  ('absent', 'isolate'); the legends say "may be missing from, or not represented in, that material/genotype". Lead to confirm.
- The read team's text gives T. saginata mapping as 5.0–5.3 (the L115 coding sequence); Fig 4E / S10A plot all unit-like copies
  (5.1–5.5) so that the k-mer and mapping marks measure the same quantity.

## 8. Not satisfied with
- Fig 4 is 180 mm, not 175; the right-hand column of row 1 is dense (statement + key); the copy_number legend is 329 words.
- Fig 4A identifies libraries through the marks beside the row names of B (one figure-wide library key) — a reviewer may want the
  key inside A.
- Fig S9 is 185 mm (head band 38 mm); the cell numerals of A stand in 5.2-mm cells (the guide asks 6.5 mm for numerals; ≤ 3
  characters fit, the lint does not refuse).
- Synonymous-site column of Fig 4C prints k/n without upper bounds (in the plotted data).
- Inputs were regenerated by the read team during the work (07:05–07:13: supported sets, copy_number_cross_library; values
  unchanged); final renders are after that.
