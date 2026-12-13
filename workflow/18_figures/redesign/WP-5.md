# WP-5: copy number of all loci (two figures), family dosage, library diagnostics (untangled into two figures)

Read first: `CONTRIBUTING.md` section 7, `FIGURE_CODER_GUIDE.md`, `figstyle/API.md`, `figures/STYLE_AMENDMENTS.md`,
`figures/FIGURE_SET_FINAL.md` (sections 3, 4, 7: R13 wording), `redesign/PLAN_NOTES.md`, `team_reads_locus.md` results 5-6 and
section 3 rows "family dosage", "genome size", "collapsed fraction", STYLE_GUIDE 7.7 (k-mer spectra).

## (a) Products
| new id | key | size (mm) | scale | script |
|---|---|---|---|---|
| FigS3 | `s_library_gc` | 170 x 135 | GENOTYPE | `figS_library_gc.py` (new) |
| FigS5 | `s_copy_number_named_oaf` | 170 x 195 | GENOTYPE | `figS_copy_number_named_oaf.py` (new) |
| FigS6 | `s_copy_number_onca` | 85 x 185 | GENOTYPE | `figS_copy_number_onca.py` (new) |
| FigS7 | `s_family_dosage` | 132 x 95 | GENOTYPE | `figS_family_dosage.py` (new) |
| FigS8 | `s_genome_collapse` | 170 x 170 | GENOTYPE | `figS_genome_collapse.py` (new) |

Budgets: S3 row 1 (A, B side by side; data 45) 62 + row 2 (C, data 40) 58 + key 10 + gaps 5. S5: 88 rows in two columns of 44 at
3.8 mm = 167 + heads/axis 20 + key 8. S6: 38 rows x 3.8 = 144 + heads/axis 26 + key 15 (two-line entries fit 85 mm). S7: data
50 x 60 mm, labels at line ends 30 mm wide. S8: row 1 A (five histogram rows x 15) beside B (spectra, three rows x 24) 80; row 2 C
(11 class rows x 3.6 = 40 + axes 15) 55; key 15; gaps 10.

## (b) Panels
**FigS3 `s_library_gc` (old S10 A-C; cited first by the locus figure for the GA IIx excess).** A: fitted depth relative to
single-copy depth against window GC, one line per library, direct labels at line ends (A-075). B: GA IIx / Peruvian paired-end
depth against GC for unit and flank windows, key outside the axes below (A-071). C: same-DNA reproducibility (log2 mate-pair /
paired-end) by depth class: ONE shape for windows, gene CDS and family CDS, placed at three labelled positions per class; ranges as
before (A-073).
**FigS5 / FigS6 (old S9 split; A-069, A-070).** One row per locus: range bar over the four interpretable libraries other than GA IIx,
one ink median tick, GA IIx as its diamond, k-mer range as a second open bar; per-library marks are not drawn (they stay in
`ts_locus_copy_number`). Row labels: gene name (italic) or gene model ID, else contig and position; "(mixed gene)" kept; no locus
IDs (L050, O158 ...). S5: block "named loci" first, then OAF-only loci; S6: oncA-like loci. Axis "Copies per haploid genome" (method
mixed: A-013); log axis with 0 shown after a break; labels 0.1, 1, 10 (A-070); reference lines "single copy" and "collapse
threshold" labelled on top; rows discordant between libraries shaded and keyed. Order within blocks by median, stated in the key.
**FigS7 `s_family_dosage` (old 4B; A-039, A-040, S-012).** Cumulative fraction against depth relative to single-copy depth (median,
three Illumina libraries; GA IIx included in that median as before, so the key names the set). Curves: other genes, genes of large
orthogroups, OAF-only loci, oncA-like loci; loci in mixed genes (n = 5) as five open ink markers on the OAF curve. Direct labels at
the right end with n and the share at >= 1.5 times single-copy depth for each class (printed from data); no key. x labels 0.1, 1,
10, 50; collapse threshold line labelled "collapse threshold".
**FigS8 `s_genome_collapse` (old S10 D, E + new spectrum; A-072, A-074, S-005, S-052).** A: window-depth histograms, one row per
interpretable library (n300 filled step, ink outline, shared axes, label at the right), overflow bin as a separate bar after a
break labelled ">= 5"; collapse threshold line; the collapsed share per library printed beside each row; the range statement as
"15.0-16.4 % (four libraries other than GA IIx); GA IIx 17.2 %" from keys (S-052), not typed. B: 21-mer spectra (STYLE_GUIDE 7.7),
one row per library (complete Peruvian paired-end run; GA IIx; mate-pair subsample), single-copy peak and 2x/4x/5x lines; genome
size printed for the complete Peruvian run (model-free 245-253 Mb; GenomeScope2 247-249 Mb), and for the other two the reason
their fit is not usable (S-005); beside it the depth-implied range (190-236 Mb) and the assembled 122.4 Mb (R13, all from keys).
C: collapsed sequence by annotation class (old S10E), x from -2 % so no point sits on the axis line, per row range bar + median
tick + GA IIx diamond (A-074).

## (c) Start from / retire
`figS9_copy_number_all_loci.py` (`load`, `tidy`, `check_tableS11`, `layout_rows`, `split`, `draw`), `figS10_library_diagnostics.py`
(`lib_line`, `data`, `draw_a`, `draw_b`, `draw_c`, `_bin_order`, `draw_d`, `data_e`, `draw_e`), `retired/fig4_copy_number_r1.py`
(`data_b`, `draw_b`; WP-4 copies it there). You retire `figS9_copy_number_all_loci.py` and `figS10_library_diagnostics.py`.
Manifest: replace rows FigS3, FigS5, FigS6, FigS7, FigS8 (owner of the new id replaces the row with that id); `figio.supersede` each
before the first render.

## (d) Registry inputs
Existing: `family_loci_depth_summary`, `family_loci_depth_per_library`, `kmer_copy_number_loci_tsol`, `family_loci_membership`,
`family_membership`, `fig4b_dosage_ecdf` (derived; re-check its producer reads the r2 classes), `family_dosage_classes`,
`tsol_gene_orthology`, `gene_ratios_srr524725/646564/650708`, `gc_bias_curves`, `gc_diagnostic_windows`, `gc_diagnostic`,
`library_reproducibility`, `window_ratio_hist`, `collapsed_summary`, `collapsed_by_class`. The row `kmer_spectrum` (path empty) is not
used; append: `kmer_spectrum_histo` -> `results/read_based/r2_kmer_spectrum_histo.tsv`, `kmer_spectrum_summary` ->
`r2_kmer_spectrum_summary.tsv`, `genomescope_fits` -> `r2_genomescope_fits.tsv`, `read_vs_assembly_spectrum` ->
`r2_read_vs_assembly_spectrum.tsv` (all 2026-12-13 05:22, on disk, not superseded). Superseded, never read: `copy_number_overview`
(`fig_copy_number_overview_data.tsv`), family rows of `copy_number_all_loci`, round-0 rows of `family_dosage`/`gene_ratio_context`.
Read-based: `figio.require_report("reads_locus")`.

## (e) Review issues of this package
<!-- ISSUES:BEGIN -->
- **A-039** (should; old Fig4 B -> FigS7.A [s_family_dosage]; crop: none)
  - Problem (reviewer): Three of the five lines are thin greys (n300 solid, n500 dashed, n500 solid) that cross between 1 and 5; 'oncA-like loci' and 'Other genes' differ only by a step of grey.
  - Fix (reviewer): Direct labels at the right end of each curve, key removed; oncA-like in ink 1.0 pt dotted, OAF-only ink 1.5 pt solid, mixed genes as five open ink markers on the OAF curve (n = 5 is not a distribution), the two gene sets n500 solid and n300 solid.
  - Instruction: Direct labels at curve ends, key removed; line styles per class as proposed; mixed genes as five open markers on the OAF curve.
- **A-040** (polish; old Fig4 B -> FigS7.A [s_family_dosage]; crop: none)
  - Problem (reviewer): Nine tick labels on 35 mm ('0.1 0.2' nearly touch); STYLE_GUIDE 5.7 allows six.
  - Fix (reviewer): Labels at 0.1, 1, 10, 50; minor ticks unlabelled.
  - Instruction: Labels at 0.1, 1, 10, 50; minor ticks unlabelled.
- **A-069** (blocking; old FigS9 all -> FigS5.A [s_copy_number_named_oaf]; FigS6.A [s_copy_number_onca]; crop: `figures/review/art_editor/crops/FigS9_rows.png`)
  - Problem (reviewer): Row pitch is under the 3.6 mm of STYLE_GUIDE 5.6: parentheses and descenders of consecutive labels touch; five to eight markers per row lie on top of each other in 3 mm; triangles vanish. Locus names roman here ('L050 (TSOL18)') and italic in Fig 4A.
  - Fix (reviewer): Two figures or two pages: S9a named + OAF-only loci (88 rows, two columns of 44 at 3.8 mm = 170 mm), S9b oncA-like loci (38 rows, one column, 85 mm wide). Per row: range bar of the four libraries + one ink tick for the median + GA IIx diamond + k-mer range as a second, open bar; individual library values stay in the data table. Gene names italic.
  - Instruction: Two figures at >= 3.8-mm rows: range bar, median tick, GA IIx diamond, k-mer open range; library values in ts_locus_copy_number; gene names italic; no locus IDs.
- **A-070** (polish; old FigS9 all -> FigS5.A [s_copy_number_named_oaf]; FigS6.A [s_copy_number_onca]; crop: none)
  - Problem (reviewer): 0.1, 0.3, 1, 3, 10, 30: neither decades nor 1-2-5.
  - Fix (reviewer): 0.1, 1, 10 labelled, minors at 2 and 5; the two reference lines keep their top labels.
  - Instruction: Label 0.1, 1, 10; minors at 2 and 5; reference-line labels on top.
- **A-071** (blocking; old FigS10 B -> FigS3.B [s_library_gc]; crop: `figures/review/art_editor/crops/FigS10_B_key_on_data.png`)
  - Problem (reviewer): The key markers 'flank windows' and 'unit windows' are the same size as the data points and stand among them (nearest data point 3 mm away): the filled key dot reads as a tenth unit window.
  - Fix (reviewer): Key outside the axes (below, one row), or direct labels with leaders to one point of each class.
  - Instruction: Key outside the axes, below, one row; or direct labels with leaders.
- **A-072** (blocking; old FigS10 D -> FigS8.A [s_genome_collapse]; crop: `figures/review/art_editor/crops/FigS10_D_overlaid.png`)
  - Problem (reviewer): Five noisy step lines in three colours and two dash patterns on a log axis; above 1.5 they cannot be followed. The overflow bin is five 6-mm line stubs at the top right that look like a key. A result sentence with numbers is typed in the plot.
  - Fix (reviewer): Five rows, one per library (STYLE_GUIDE 7.2/7.7 'never overlaid'), n300 filled step with ink outline, shared axes, row label at the right; overflow bin as a separate bar after the break with '>= 5' under it; sentence to the legend.
  - Instruction: One row per library, n300 filled step with ink outline, shared axes, label right; overflow bar after a break with '>= 5'; sentence to legend.
- **A-073** (should; old FigS10 C -> FigS3.C [s_library_gc]; crop: none)
  - Problem (reviewer): In the same figure and the same key these three shapes also mean HiSeq paired-end, HiSeq mate-pair and 454 Titanium.
  - Fix (reviewer): One shape (circle) for all three; the three sets are three labelled positions within each depth class, or three small panels.
  - Instruction: One shape for the three sets, placed at three labelled positions per depth class.
- **A-074** (should; old FigS10 E -> FigS8.C [s_genome_collapse]; crop: none)
  - Problem (reviewer): Markers of five libraries overlap completely in most rows; in the left column the points for six classes sit on the axis line at 0.
  - Fix (reviewer): xlim from -2; per row the range bar and a median tick, GA IIx as its diamond (as proposed for S9).
  - Instruction: xlim from -2; per row range bar and median tick, GA IIx as its diamond.
- **A-075** (polish; old FigS10 A -> FigS3.A [s_library_gc]; crop: none)
  - Problem (reviewer): Identified only through the key at the bottom of the page, 190 mm away.
  - Fix (reviewer): Direct labels at the right end of each line (platform name only).
  - Instruction: Direct labels at line ends (platform names).
- **S-005** (blocking; old Table 2; Fig S10 genome-size row; panel D and closing paragraph -> FigS8.B [s_genome_collapse]; crop: none)
  - Problem (reviewer): Ruling 13 requires the 21-mer estimate of the complete Peruvian run (245-253 Mb) beside the depth-implied range (190-236 Mb) and the 122.4 Mb assembled. Table 2 gives only the depth range and says 'not checked against a k-mer spectrum'; Fig S10 has no spectrum panel and says the spectra are not delivered. Both statements are now false: the spectra are on disk.
  - Fix (reviewer): Table 2: add a row 'genome size by 21-mer spectrum, Peruvian genotype 1 paired-end, complete run: 245-253 Mb (GenomeScope2 247-249 Mb)' and delete 'not checked against a k-mer spectrum'. Fig S10: add the spectrum of SRR646564 with the single-copy peak and the mass above it, and say why the two other libraries give no usable fit.
  - Instruction: Spectrum panel (complete Peruvian run; why the other two fits are unusable) with 245-253 Mb beside 190-236 Mb and 122.4 Mb; Table 2 row by WP-TABLES. [tables: Table 2 row (WP-TABLES); data handover: genome-size keys]
- **S-012** (should; old Fig 4 B -> FigS7.A [s_family_dosage]; crop: none)
  - Problem (reviewer): Fig 2C counts 42 annotated gene models, this panel 88 loci, and nothing relates the two. The panel also carries no number: the shares above the threshold (49-67 % of OAF loci per library against 37-46 % of genes of large orthogroups and 11-13 % of other genes) are only in the report. The x axis is the median of three Illumina libraries, one of which is the GC-biased GA IIx.
  - Fix (reviewer): Legend: say how the 88 loci relate to the 42 gene models (in the frozen locus table about half of the OAF loci carry a gene model and 46 do not; 17 are ORF fragments); print the share at or above 1.5 for each class beside the key; add that the collapse is general for multi-gene families (large orthogroups) and stronger in the OAF.
  - Instruction: Print share >= 1.5 per class beside the labels; legend relates loci to gene models and names the library set. [legends: relation sentence]
- **S-052** (polish; old Fig S10 D -> FigS8.A [s_genome_collapse]; crop: none)
  - Problem (reviewer): The printed range ends at the GA IIx value (17.2 %), while Table 2 gives 15.0-16.4 % over the four libraries other than GA IIx and the figures elsewhere never end a range at a GA IIx value.
  - Fix (reviewer): Print '15.0-16.4 % (four libraries other than GA IIx); GA IIx 17.2 %'.
  - Instruction: Print '15.0-16.4 % (four libraries other than GA IIx); GA IIx 17.2 %' (legend or panel, from keys). [data handover: collapsed-share keys]
<!-- ISSUES:END -->

Module rules that bite here: A-001, A-002, A-006, A-009 (no locus IDs), A-012, A-013, A-015, A-016.

## (f) Wording
- "Sequence dosage", never "gene number"; "collapsed (at or above 1.5 times single-copy depth)"; every range names its library set;
  no range ends at a GA IIx value; GA IIx only as that library.
- R13: "245-253 Mb (21-mer spectrum, complete Peruvian run)" beside "190-236 Mb (depth)" and "122.4 Mb assembled"; no single true size.
- No p-values, no test brackets.

## (g) Data handover
`# HANDOVER: genome-size keys` and `# HANDOVER: collapsed-share keys` (until then `r2read_spec_*`, `r2read_genomescope_*` from
`results/read_based/r2_key_numbers.tsv` via the numbers backend requested from WP-STYLE, or the plotted data). Freeze-2 locus list
for S5-S7 (counts 88 / 38 asserted from the membership loader).

## (h) Acceptance
- Sizes as in (a); strict lint; validator PASS for all five ids. Rows of S5/S6 measured >= 3.8 mm; S8 histogram rows separate.
- Re-make `FigS9_rows.png`, `FigS10_B_key_on_data.png`, `FigS10_D_overlaid.png` regions from the new figures
  (`figures/review/recheck/FigS5_A-069.png`, `FigS3_A-071.png`, `FigS8_A-072.png`) and compare; crops for S-005, S-012, S-052.
- Draft legend notes per key in `figures/legends/drafts/`; RESPONSE rows; QA_LOG.
