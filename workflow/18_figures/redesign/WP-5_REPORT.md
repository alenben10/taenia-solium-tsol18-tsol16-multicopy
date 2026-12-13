# WP-5 report — copy number of all loci, family dosage, library diagnostics, genome collapse

2026-12-13, figure coder WP-5. Brief `redesign/WP-5.md`; rules `CODER_RULES_REVISION.md`.

## 1. Products
| id | key | script | size (mm) | status | notes |
|---|---|---|---|---|---|
| FigS3 | s_library_gc | figS_library_gc.py | 170 × 135 | see section 7 | A GC response (direct labels), B GA IIx / Peruvian PE at TSOL18 (key below), C three small panels |
| FigS5 | s_copy_number_named_oaf | figS_copy_number_named_oaf.py | 170 × 210 | see section 7 | 88 rows, two columns, pitch 3.81 mm |
| FigS6 | s_copy_number_onca | figS_copy_number_onca.py | 85 × 195 | see section 7 | 38 rows, pitch 3.84 mm |
| FigS7 | s_family_dosage | figS_family_dosage.py | 132 × 95 | see section 7 | ECDF, direct labels with n and share ≥ 1.5 |
| FigS8 | s_genome_collapse | figS_genome_collapse.py | 170 × 170 | see section 7 | A histograms in rows, B 21-mer spectra + genome sizes (R13), C classes |

Retired: `figS9_copy_number_all_loci.py`, `figS10_library_diagnostics.py` → `retired/` (mv). Manifest: rows FigS5
(`figS5_collapsed_tree.py`) and FigS6 (`figS6_synteny_arrays.py`, both old WP-7 scripts, ids re-used by this package per
the brief) deleted with targeted `sed`; five rows appended. Old exports of FigS5 (final) and FigS6 (draft), written by those
old scripts, moved by `figio.supersede` to `figures/superseded/20261213T_WP5_retire/`. FigS3, S7, S8 had no exports.
Registry: appended `kmer_spectrum_histo` (used) and `read_vs_assembly_spectrum` (registered as the brief asks; not drawn);
`kmer_spectrum_summary` and `genomescope_fits` already existed. Derived `fig4b_dosage_ecdf` re-run by its own script
(content identical at 08:0x; re-run again after the 08:2x regeneration, section 7). Its producer reads the r2 classes
(`r2_family_dosage_classes`, sizes asserted) and the membership freeze (now freeze2: 88 OAF-only, 38 oncA-like, 5 loci in
3 mixed genes; equal to `workflow/lib/family_membership.py`).

## 2. Design per figure (what changed against the reviews)
- S5/S6 (A-069, A-070): range of the four interpretable libraries other than GA IIx (n300) + 1.5-pt median tick (drawn as a
  `|` marker so the key shows the same mark) + GA IIx diamond + open 25-mer bar (two Peruvian genotype 1 libraries; GA IIx
  25-mers fail the read team's GC check, not drawn). Discordant rows n100. Log axis 0 / 0.1 / 1 / 10, reference lines
  "single-copy depth" / "collapse threshold" (registry wording) on top in two lines. Row labels: gene name (italic, mathtext
  stem + suffix for "-type"/"-like"), WBPS19 gene id, else `contig_N:start`; scaffolds "scaffold N" (the wording check refuses
  snake_case other than contig names). No locus IDs; the data TSV carries `locus_key` (= key of ts_locus_copy_number).
  Block heads are bold text artists (tick labels must start lower case). Row pitch asserted ≥ 3.8 mm in the script.
- S7 (A-039, A-040, S-012): curves styled as A-039; labels stacked right of the axes in line-end order with leaders (no key);
  the five mixed-gene loci as open circles on the OAF curve with their own label (n = 5; 3/5 at ≥ 1.5×); "depth: median of the
  three Illumina libraries, GA IIx included" under the label column. x 0.1–10, labels 0.1, 1, 10 (see deviations).
- S3 (A-071, A-073, A-075): A direct labels (platform names); B key below B at the right of the row (A and B share one bottom
  edge); B y axis linear; C three small panels (windows / gene CDS / family-locus CDS) with 2.5–97.5 % (n200), IQR (n300) and
  a median tick, n per class printed, "too few" where the read team gives no summary (n = 4).
- S8 (A-072, A-074, S-005, S-052, R13): A five rows (n300 fill, ink outline, log y labels 10 / 1,000), overflow bar after a
  break labelled "≥ 5", collapsed share per library printed in the row; B three spectrum rows (x = multiplicity / single-copy
  peak; lines at 1, 2, 4, 5; error k-mers cut with a break), row labels give the reason for the unusable fits; under them a
  "Genome size" strip: 21-mers complete run 245–253 Mb (open bar), GenomeScope2 247–249 Mb (open bar), read depth 190–236 Mb
  (range of four + median + GA IIx diamond 222 Mb), assembled 122.4 Mb (×); C range + median + GA IIx diamond, x from −2 %.
  One key for B-strip and C at the bottom. Shapes: diamond = GA IIx only, × = assembled only, circles do not occur.

## 3. Assertions (values equal tables / keys)
- S5/S6: every per-library depth and 25-mer value equals `tables/TableS5.tsv` (ts_locus_copy_number) to two decimals
  (704 + 304 values at 08:0x).
- S7: per-library shares (OAF loci, genes of large orthogroups, other genes) equal Table 2 part B (four-library range and
  GA IIx).
- S8: genome sizes equal Table 2 part C (245–253, 247–249, 190–236, GA IIx 222, 122.41); collapsed shares equal Table 2 part B
  ("Assembly" row, 15.0–16.4 % four libraries, GA IIx 17.2 %); also asserted against the read team's keys
  `r2read_headline_genome_size_kmer_Mb`, `r2read_headline_genome_size_genomescope2_Mb`, `r2read_depth_implied_genome_five`,
  `r2read_assembly_size_Mb`, `r2read_frac_assembly_ge1_5_five`.
- A table older than the figure's inputs that disagrees is reported (lint json note "DISAGREEMENT …"), a newer one fails.

## 4. Targets (Fig 4 coder's unit-body point)
None of the five figures shows the TSOL18 unit. S5/S6/S7: coding sequence of each locus (CDS union) or gene (the TSOL18 row of
S5 is the CDS union of the TSOL18 gene locus). S8: genome-wide 1-kb windows and whole-read 21-mers. S3 B: the read team's
500-bp diagnostic windows of contig_01408, "unit" = inside the whole unit 1–5,363 (not the body 1–4,609), "flank" = outside.

## 5. Disagreements and data notes
- S-012's "49–67 % of OAF loci per library" ends at GA IIx (67.0 %); four libraries other than GA IIx: 48.9–59.1 %.
- Printed shares in S7 are the shares of the plotted median (OAF-only 56 %, oncA-like 53 %, large orthogroups 44 %, other
  genes 12 %); the read team's "all three Illumina" class (≥ 1.5 in each library: 53.4 / 47.4 / 39.3 / 10.5 %) is another
  statistic; Table 2 prints per-library values only, so no conflict, but the text must not mix the two.
- S-012 relation: 42 of 88 OAF-only loci lie in a WBPS19 gene model (41 genes; 38 of them OAF gene models, 3 genes of other
  classes; 4 OAF gene models have no OAF-only locus), 46 do not; 17 loci are ORF fragments (7 of them inside a gene model).
  oncA-like: 18 in a gene model, 20 not, 5 ORF fragments. The review's 43 / 46 counted the supplement self-map locus.
- The depth-implied range 190–236 Mb is the range of the five libraries (key) and also of the four other than GA IIx (GA IIx
  222 Mb lies inside); asserted, so the figure names the four-library set without changing the number.
- Read-based inputs changed under the work twice (07:35–07:46 and from 08:21, regeneration pass R20261213_p1); mtimes used for
  the final render are in section 7.

## 6. HANDOVER spots
`# HANDOVER: genome-size keys` and `# HANDOVER: collapsed-share keys` in `figS_genome_collapse.py` (values from the read
team's tables, asserted against its keys of status "range"; figstyle.numbers prints only status "ok").

## 7. Final state (08:36, after the regeneration pass R20261213_p1 finished its read-based steps at 08:35)
- All five rendered in strict mode (no FIG_DRAFT) to `figures/final/`: FINAL; `python -m figstyle.validate figures/final
  --manifest figures.tsv`: 14/14 PASS for FigS3, S5, S6, S7, S8. Lint strict, no allow_on_ink, no compact.
- Inputs (mtimes, 2026-12-13): r2_kmer_spectrum_histo / _summary / r2_genomescope_fits 08:32; r2_key_numbers 08:35;
  collapsed_summary, fig_window_ratio_hist_data, library_reproducibility 08:30; r2_collapsed_composition,
  r2_family_loci_depth_summary, r2_kmer_copy_number_loci, r2_family_dosage_classes 08:32; gc_bias_curves 08:23;
  fig4b_dosage_ecdf re-derived 08:36. The brief named the 05:22 spectrum files; they were rewritten at 07:43 and 08:32
  (values unchanged: 245.35 / 253.39 Mb, GenomeScope2 246.97–249.22 Mb).
- Every table assertion passed on the final data (Table S5: 704 + 304 values; Table 2 parts B and C), although the tables
  were rendered at 06:30 (the regenerated data did not change these values).
- Crops: `figures/review/recheck/FigS5_A-069*.png`, `FigS5_A-070.png`, `FigS6_A-069.png`, `FigS6_A-070.png`,
  `FigS3_A-071.png`, `FigS3_A-073.png`, `FigS3_A-075.png`, `FigS7_A-039.png`, `FigS7_A-040.png`, `FigS7_S-012.png`,
  `FigS8_A-072.png`, `FigS8_A-074.png`, `FigS8_S-005.png`, `FigS8_S-052.png` (600-dpi TIFF regions, 2x the 300-dpi view).
  Against the reviewer's crops: S9 rows (labels no longer touch, one mark per kind per row), S10B (key below the axes,
  away from the data), S10D (five separate rows, the overflow bin a bar after a break).
- RESPONSE.tsv: 10 fixed or fixed differently (A-039, A-069, A-070, A-071, A-072, A-074, A-075, S-012 fixed; A-040, A-073
  fixed differently), 2 deferred to data handover (S-005, S-052: drawn, keys not yet canonical).

## 8. Corrected one-sentence messages (LEAD_RULINGS 10)
- s_family_dosage: "OAF-only and oncA-like loci reach 1.5 times single-copy depth more often than genes of large orthogroups,
  and these more often than other genes (56 %, 53 %, 44 %, 12 % of the median of three Illumina libraries)." The map's
  sentence holds; the oncA-like curve lies close to the OAF one.
- s_genome_collapse: unchanged; the depth range 190–236 Mb is over the four libraries other than GA IIx (identical to the five).
- s_library_gc: "Libraries of the same DNA agree within the ranges shown" holds for the median (|log2| <= 0.27) but every class
  above single copy is shifted toward the mate-pair library (median log2 0.10–0.27), so "agree within about 20 %" is the
  honest wording.

## 9. Not satisfied with
- S7 curves end at 10 (lint refuses a '50' label; ends converge above 10); the share beyond 10 is only in the legend.
- S8 B: normalised x deviates from STYLE_GUIDE 7.7; the k-mer mass above the peak (S-005) is in the data, not printed.
- S5/S6 exceed the brief heights (210/195 mm) to keep the 3.8-mm pitch; S5 data areas are ~40 mm wide per column.
- Row labels without locus IDs make lookup in ts_locus_copy_number go through the plotted data (`locus_key`).
- S3 B shows only 35 windows of one locus; the excess-vs-GC statement rests on them.
