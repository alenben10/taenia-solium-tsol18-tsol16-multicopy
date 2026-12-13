# WP-4: Fig 4 `copy_number` and its supplements `s_read_variants`, `s_xsp_copy_number`

Read first: `CONTRIBUTING.md` section 7 (rulings 10-12 in 7.2), `FIGURE_CODER_GUIDE.md`, `figstyle/API.md`,
`figures/STYLE_AMENDMENTS.md`, `figures/FIGURE_SET_FINAL.md` (Fig 4 budget, section 7 wording), `redesign/PLAN_NOTES.md`,
`team_reads_locus.md` sections 1-4 and 8, `reviews/round2/triage/orchestrator_rulings.md` 10-12.

## (a) Products
| new id | key | size (mm) | scale | script |
|---|---|---|---|---|
| Fig4 | `copy_number` | 170 x 176 | GENOTYPE | `fig4_copy_number.py` (rewrite in place; copy the current file to `retired/fig4_copy_number_r1.py` first: WP-5 reads `data_b`/`draw_b` there) |
| FigS9 | `s_read_variants` | 170 x 150 | GENOTYPE | `figS_read_variants.py` (new) |
| FigS10 | `s_xsp_copy_number` | 170 x 200 | none | `figS_xsp_copy_number.py` (new) |

Fig 4 budget: row 1 (A + key/statement column) 56; row 2 (B, C) 56; row 3 (D, E) 50; gaps 14 = 176. A data area >= 42 mm high;
D data area >= 35 x 35 mm; B-C rows 4.6 mm; E rows 6 mm. Old panel B (family ECDF) leaves this figure (WP-5, `s_family_dosage`).

## (b) Panels
**A (old 4A; S-001, S-011, S-050, A-038, A-042).** Copies per haploid genome for the TSOL18 unit, unit flank, TSOL16 contig, Tso31,
Tso31-like locus, single-copy controls; one mark per library (shape + colour from `fs.library_style`; depth filled, k-mers open),
range bar = four interpretable libraries other than GA IIx (key names the set), GA IIx only as its own diamond with "GC-linked excess
at this locus". THREE labelled joint-estimate ticks for the TSOL18 unit, each with its 95 % interval and a direct label on the panel:
(i) "depth + Y69 fraction, five libraries" 4.3 (3.6-5.2), visually marked as the estimate quoted in the text; (ii) "depth, five
libraries"; (iii) "k-mers, three Illumina libraries". The R10 companion statement stands in the right-hand column of row 1 (see f).
Tso31-like marks labelled "deleted in Peruvian genotype 1" + `{ref:s_depth_other_loci.B}`. Single-copy controls: one median mark
per library (A-038), dodge 0.18. Band label inside the band at the left. Axis title "Copies per haploid genome". Plotted-data TSV:
target "TSOL18_unit", never "TSOL18_tandem_unit" (S-050).
**B (old 4C; A-037, A-041, S-008, S-013, S-042).** Reads with Y69 in all nine libraries and materials, in registry order, every row
drawn incl. "not seen" rows: k/n (`fs.text.frac`), fraction with exact 95 % interval where n >= 20, "not seen" with n where 0;
upper bound printed for zero rows with n >= 20 ("0/122 (at most 3 %)"). One-line row labels: genotype as a group label, platform or
material as the row label (egg libraries: "RNA-seq, mostly genomic DNA" once as a bracket). Reference lines "1 in 5" and "1 in 4"
centred on their lines. Key entry "no marker: fewer than 20 reads" and the grey non-depth library marks in the key. Zambian
genomic run: a note mark (superscript letter) explained in the legend (S-013). Counts from `r2_fig_variant_fractions.tsv`
(base quality >= 20, duplicates excluded); the rule is stated in the legend.
**C (old 4D).** Same rows and rules for the TSOL16B-type bases at T37M, Y38H and the synonymous site (the last as a k/n column,
all "not seen"). Peruvian genotype 2: 3/8 shown (S-009 sentence is WP-LEGENDS').
**D (old S11A; S-010, A-076).** Heterozygous-looking sites per kb against window depth class (log y), the three Illumina libraries,
two call rules (filled: QUAL >= 30; open: read fraction 0.2-0.8 both strands), collapse threshold line "collapse threshold".
Placed directly under B-C (row 3, left). Key below D, not top right.
**E (new; S-003, R11).** Copies of the 18K unit per haploid genome, rows T. solium (reference: the ruled estimate with interval),
T. saginata, T. asiatica, T. multiceps; one mark per library (k-mers; mapping where available), each species' single-copy null as a
band on its row; T. multiceps also: long-read depth range, short-read 25-mer range, and the assembled count as a mark labelled
"assembled, not supported by reads". Libraries per species printed on the row label ("2 libraries", "2 libraries", "1 short-read
run, 3 PacBio runs"). The R11 caveat on the panel (one line) and in the legend.
**FigS9 `s_read_variants` (old S11B, S11C; A-076, A-077, S-035).** A: genotype identity matrix (libraries x the three site classes),
annotated cells >= 6.5 x 3.6 mm, colour bar adjacent. B: coding variants at the named loci on reads of the nine libraries. Turned
layout recommended: sites as rows (>= 3.6 mm; two side-by-side column groups of ~25 sites), libraries as columns at >= 5.1 mm with
45-degree heads (short platform labels under genotype bracket heads), aligned with A's columns. Cell states as before (value;
"fewer than 20 reads" with dot; "not seen"; "not assessed" hatch). Locus brackets name the gene first, no locus IDs. Bracket and label
the TSO45-3A/5A-type sites ("copy differs between genotypes"). Alternative: 5.1-mm cells with two rows of sites per block, if
<= 215 mm.
**FigS10 `s_xsp_copy_number` (old S13; S-004, A-080, A-081).** A: copies of the 18K unit per haploid genome per species and run,
null-scaled intervals, T. multiceps long-read and assembled values as reference marks, caveat. B: read copies per assembled copy
per named type and class (old columns), species as row blocks, box (0.5 pt) with 3-pt outliers for n >= 50, "assembled loci"
counts under each column; axis title "Read copies per assembled copy" (a ratio, not copies per genome). Heads bold italic species
+ roman qualifier, 1.5-mm top margin.

## (c) Start from / retire
`fig4_copy_number.py`: `lib_kw`, `data_a`, `ranges`, `data_joint`, `draw_a`, `key_a`, `data_cd`, `binom_row`, `draw_rows`, `draw_c`,
`draw_d`, `data_e`, `draw_e`, `verdict` (remove the verdict gate: R11 accepted the control). `figS11_read_variants.py`: `data_a`,
`draw_a`, `key_a`, `data_b`, `draw_b`, `data_c`, `draw_c_strip`, `_cell`, `key_c` (retire it). `figS13_xspecies_copy_number.py`:
`data`, `draw`, `run_kw` (retire it). Manifest: replace rows `Fig4`, `FigS9`, `FigS10`; `figio.supersede` each id before first
render.

## (d) Registry inputs
Existing: `copy_number_named_loci`, `tsol18_kmer_profile`, `joint_copy_number_supported_sets`, `het_vs_depth`, `sample_identity`,
`variants_family_loci`, `published_variant_read_support`, `xsp_named_type_copy_number`, `xsp_kmer_copy_number_loci`, `xsp_kmer_qc`,
`xsp_reconcile_headlines`, `key_numbers_tmul_pacbio`, `tmul_array_reconciliation`, `gc_diagnostic`. New rows to append (on disk,
checked; none is on the superseded list): `variant_fractions_r2` -> `results/read_based/r2_fig_variant_fractions.tsv`;
`variant_counts_summary_r2` -> `r2_variant_counts_summary.tsv`; `zambia_library_characterisation` ->
`r2_zambia_library_characterisation.tsv`; `copy_number_inputs_r2` -> `r2_copy_number_inputs.tsv` (per-library depth and k-mer
values of the named targets; prefer it over `copy_number_cross_library.tsv`, whose target names carry "tandem_unit");
`xsp_named_type_depth` -> `r2_xsp_named_type_depth.tsv`; `xsp_copy_number_fig` -> `r2_fig_xsp_copy_number.tsv`. All read-based:
`figio.require_report("reads_locus")`.

## (e) Review issues of this package
<!-- ISSUES:BEGIN -->
- **A-037** (blocking; old Fig4 C,D -> Fig4.B,C [copy_number]; crop: `figures/review/art_editor/crops/Fig4_CD_rows_without_marker.png`)
  - Problem (reviewer): A fraction is drawn only where n >= 20 (MIN_N). The figure does not say so: the Mexican pool has a marker in D (7/26) and none in C (5/18); egg library 1 gets an open grey square that is in no key. STYLE_GUIDE 8.4 and 10.9 ask that these libraries are shown.
  - Fix (reviewer): Key entry 'no marker: fewer than 20 reads' (the wording of the Fig S11 key), and add the three grey non-depth library markers to the key; or draw every row with n >= 5 with its Wilson interval in n500.
  - Instruction: Key entry 'no marker: fewer than 20 reads'; the grey non-depth library marks in the key (plan rule kept; no fractions below 20 reads).
- **A-038** (should; old Fig4 A -> Fig4.A [copy_number]; crop: `figures/review/art_editor/crops/Fig4_A_markers.png`)
  - Problem (reviewer): Up to 25 markers in a 6 x 6 mm area; the two 454 triangles sit on the corners of the range bar and are half the size of the other marks.
  - Fix (reviewer): Module marker fix; dodge 0.14 -> 0.18; draw the five control genes as five thin columns (one per gene) or as one median marker per library.
  - Instruction: Module marker fix; dodge 0.18; single-copy controls as one median marker per library.
- **A-041** (polish; old Fig4 C -> Fig4.B [copy_number]; crop: none)
  - Problem (reviewer): '1 in 5' and '1 copy in 4' side by side, 1 mm apart, in two wordings.
  - Fix (reviewer): '1 in 5' and '1 in 4', each centred on its line; 'copies' goes to the axis title or legend.
  - Instruction: '1 in 5' and '1 in 4', each centred on its line.
- **A-042** (polish; old Fig4 A -> Fig4.A [copy_number]; crop: none)
  - Problem (reviewer): The label straddles the lower edge of the grey band.
  - Fix (reviewer): Inside the band at the left, or under the band with a 2-pt gap.
  - Instruction: Label inside the band at the left, or under it with a 2-pt gap.
- **A-076** (should; old FigS11 all -> Fig4.D [copy_number]; FigS9.A,B [s_read_variants]; crop: none)
  - Problem (reviewer): The right third of the page is empty beside B and C; B is a 3 x 9 matrix alone on a 170-mm row with its colour bar 15 mm away; the key of A is at the top right while every other figure has keys below.
  - Fix (reviewer): A (110 mm) and B (55 mm) side by side in the first row, key of A under A; C full width with 3.9-mm cells; colour bar directly right of B, shared by C and said so in its title.
  - Instruction: Old S11A moves to copy_number D; s_read_variants laid out without empty band, key below, colour bar adjacent and shared.
- **A-077** (should; old FigS11 C -> FigS9.B [s_read_variants]; crop: none)
  - Problem (reviewer): 26 labels at 45 degrees on a 3.4-mm pitch touch; 'L014' is lifted one line above its neighbours to avoid 'L047'.
  - Fix (reviewer): Cell width 5.1 mm (two rows of 13 sites per locus block) or labels at 3.4 mm with every second label lowered by one line and a hairline; locus heads on one baseline, gene name first.
  - Instruction: Turn the matrix (sites as rows, libraries as >= 5.1-mm columns) or 5.1-mm cells; locus heads on one baseline, gene name first, no locus IDs.
- **A-080** (should; old FigS13 all -> FigS10.B [s_xsp_copy_number]; crop: none)
  - Problem (reviewer): 110-180 open 4.5-pt markers per group form black clumps; STYLE_GUIDE 5.3 asks for a box or histogram from n = 50.
  - Fix (reviewer): For groups with n >= 50: open box (0.5 pt) with outliers as 3-pt points; the small groups keep their points.
  - Instruction: Box (0.5 pt) with 3-pt outliers for groups with n >= 50; small groups keep points.
- **A-081** (polish; old FigS13 all -> FigS10.A,B [s_xsp_copy_number]; crop: none)
  - Problem (reviewer): First head mixes italic and bold ('T. saginata, GA II libraries'), the other two are plain italic; first head 0.3 mm from the top edge.
  - Fix (reviewer): All three bold italic species name + roman qualifier; top margin 1.5 mm.
  - Instruction: Bold italic species name + roman qualifier; top margin 1.5 mm.
- **S-001** (blocking; old Fig 4 A -> Fig4.A [copy_number]; crop: none)
  - Problem (reviewer): The estimate that ruling 10 makes the headline, 4.3 (3.6-5.2) by the joint analysis of read depth and the Y69 read fraction over five libraries, is not drawn and is not in the legend. The two ticks drawn are other estimates: depth only 4.59 (3.59-5.87) and k-mers of the three Illumina libraries 5.59 (4.04-7.76). A reader of the figure sees intervals reaching 5.9 and 7.8 beside a text that says 4-5. The mandatory companion statement (three Illumina libraries alone give 5-7; 4-7 without the GA IIx library) is nowhere on the figure or in the legend.
  - Fix (reviewer): Draw three labelled ticks for the TSOL18 unit: (i) depth + Y69 fraction, five libraries: 4.3 (3.6-5.2), marked as the estimate quoted in the text; (ii) depth only; (iii) k-mers, three Illumina libraries. Label them on the panel, not only in the key. Put the full ruling-10 sentence in the legend, both halves together. Say in the legend that 4 and 5 are not distinguished.
  - Instruction: Three labelled ticks: depth + Y69 fraction, five libraries, 4.3 (3.6-5.2), marked as the quoted estimate; depth only; k-mers three Illumina; R10 companion sentence on panel and legend. [data handover: canonical key for the ruled estimate (on disk: r2read_jl__TSOL18_unit_body__depth_allele_fraction_five_libraries__continuous_N)]
- **S-003** (blocking; old Fig 4 E (missing) -> Fig4.E [copy_number]; crop: none)
  - Problem (reviewer): Ruling 11 includes the cross-species copy number in Fig 4E and Fig S13, with the T. multiceps control accepted and its caveat. The draft has no panel E and the legend still says it is conditional and omitted.
  - Fix (reviewer): Draw E: copies per haploid genome of the 18K unit in T. multiceps, T. saginata and T. asiatica, one mark per library, with each species' single-copy null; for T. multiceps show the long-read value (5.3-6.0), the short-read array-unit value (5.8-7.8) and the assembled number (ten units in two arms) as a mark labelled 'assembled, not supported by reads'. State on the panel how many libraries each species rests on. Remove the bracketed sentence from the legend.
  - Instruction: Panel E: 18K-unit copies per species, one mark per library, species nulls, T. multiceps long-read, short-read and assembled marks, libraries per species and R11 caveat on the panel. [data handover: canonical T. multiceps array values and libraries per species]
- **S-004** (blocking; old Fig S13 all -> FigS10.A,B [s_xsp_copy_number]; crop: none)
  - Problem (reviewer): (1) The caveat required by ruling 11 is absent: nothing says that the ten assembled T. multiceps units in two arms are not supported by reads, and the positive control (long reads 5.3-6.0 against short-read 25-mers 5.8-7.8) is not drawn. (2) The y axis is titled 'Copies per haploid genome' but every column except '18K unit' plots read copies per assembled copy, a ratio. (3) The 12 assembled 18K loci of T. multiceps sit at 0.95 inside the single-copy band, which reads as 'all 12 assembled copies confirmed' and contradicts Fig 3E; the read team's table gives 0.79 per locus (sum 9.5, below the null 10.9-13.2). (4) T. multiceps rests on one short-read library, not two, so the ruling's 'each species rests on two libraries' is not true as worded. (5) The legend still ends with '[CONDITIONAL ... the draft is a code test]'.
  - Fix (reviewer): Split the axis: left block 'copies of the 18K unit per haploid genome' with the null-scaled interval of each run and, for T. multiceps, the long-read and assembled values as reference marks; right block 'read copies per assembled copy' for the per-locus columns. Use the per-locus values of r2_xsp_named_type_copy_number.tsv or explain the difference. Write the caveat in the legend and on the T. multiceps row; give libraries per species as 2, 2 and 1 (plus three PacBio runs).
  - Instruction: Split: A copies of the 18K unit per haploid genome with references; B read copies per assembled copy; caveat; true library counts (2, 2, 1 plus three PacBio runs). [data handover: T. multiceps per-locus value 0.79 vs 0.95]
- **S-008** (should; old Fig 4 C, D -> Fig4.B,C [copy_number]; crop: none)
  - Problem (reviewer): The printed counts are called 'no base-quality filter, duplicates removed', but for eight of nine libraries they equal the read team's counts WITH base quality >= 20 (8/30, 53/238, 5/18, 22/78, 0/13, 0/12, 0/122, 0/12); the read team's counts without the filter are 8/39, 53/240, 6/20, 22/79, 0/16, 0/12, 0/124, 0/12. The mate-pair library is printed as 20/82, which is neither (19/77 with the filter, 22/81 without); it equals the count with duplicates included. The team report and the member table quote 19/77 and 0/134. Panel D has the same shift (19/68 against 19/65; 0/76 against 0/74).
  - Fix (reviewer): Draw C and D from results/read_based/r2_fig_variant_fractions.tsv (the read team's figure data: base quality >= 20, duplicates excluded) and state that rule in the legend, Table 3 and Table S13; or reconcile the two tables first. One counting rule everywhere.
  - Instruction: Draw B and C from r2_fig_variant_fractions (base quality >= 20, duplicates excluded); state the rule; same rule in Table 3 and the variant table. [data handover: canonical variant counts (19/77)]
- **S-010** (should; old Fig 4 C -> Fig4.D [copy_number]; crop: none)
  - Problem (reviewer): A minority of reads carrying a variant is also what a pool of individuals gives, and the libraries are DNA of pooled cysts (Table 1). The control that separates 'between copies' from 'between pooled individuals' exists but sits in the supplement: heterozygous-looking sites are 100 to 1,000 times rarer in windows at single-copy depth than in windows at 1.5 times or more (Fig S11A).
  - Fix (reviewer): Add Fig S11A as a small panel beside C and D (or cite it in the first sentence of the legend of C with the two rates), and give the genome-wide heterozygosity from the 21-mer spectrum (0.03-0.08 %).
  - Instruction: Old S11A becomes copy_number D next to the variant panels; legend gives both rates and the 21-mer heterozygosity 0.03-0.08 %.
- **S-011** (should; old Fig 4 A -> Fig4.A [copy_number]; crop: none)
  - Problem (reviewer): The two Peruvian genotype 1 marks at 0.17 and 0.20 are unexplained on the panel; the range bar from 0.2 to 1.3 looks like noise. This is the deletion of claim 4, the only presence/absence difference between genotypes that the paper can show with depth.
  - Fix (reviewer): Label the two marks 'deleted in Peruvian genotype 1 (Fig S8B)' and say in the legend why the value is 0.17-0.20 and not 0 (the target extends beyond the 4,582-bp deletion).
  - Instruction: Label 'deleted in Peruvian genotype 1' with {ref:s_depth_other_loci.B}; legend explains why not 0.
- **S-013** (should; old Fig 4; Table 1 C -> Fig4.B [copy_number]; crop: none)
  - Problem (reviewer): The read team reports that this run has the TSOL18 unit at 29 times its single-copy depth, unexplained, and that its count 'shows only that Y69 is not at the fraction seen in the three genotypes'. The figure and Table 1 present 0/12 like any other row.
  - Fix (reviewer): Footnote the row in Fig 4C and in Table 1 with that sentence.
  - Instruction: Note mark on that row with the read team's sentence in the legend; Table 1 footnote by WP-TABLES. [tables: Table 1 footnote]
- **S-035** (should; old Fig S11 C -> FigS9.B [s_read_variants]; crop: none)
  - Problem (reviewer): The read team's new result that a TSO45-3A/5A-type copy is on 13-44 % of reads in four libraries and nearly missing from Mexican genotype A (7/129, 3/120, 0/100) is the clearest case of copy content differing between genotypes at usable depth. It is hidden among 50 columns of a supplementary matrix.
  - Fix (reviewer): Mark those three columns in Fig S11C and give them one row in Table 3; consider one more strip in Fig 4 beside C and D.
  - Instruction: Bracket and label those sites in s_read_variants; Table 3 row by WP-TABLES; no strip in copy_number (no height left, PLAN_NOTES). [tables: Table 3 row]
- **S-042** (polish; old Fig 4 C -> Fig4.B [copy_number]; crop: none)
  - Problem (reviewer): The open marker at 0 has no upper bound although the plotted-data table holds it (3.1 %).
  - Fix (reviewer): Print '0/122 (at most 3 %)'.
  - Instruction: Print '0/122 (at most 3 %)' from the plotted interval.
- **S-050** (polish; old Fig 4 (plotted-data table) A -> Fig4.A [copy_number]; crop: none)
  - Problem (reviewer): The plotted-data table that goes to readers names the target 'TSOL18_tandem_unit'. The read team kept the string as an identifier only; in a deposited table it is a label.
  - Fix (reviewer): Rename on export to 'TSOL18_unit'.
  - Instruction: Rename on export to 'TSOL18_unit' in every plotted-data TSV.

Issues on these products owned by another package (read them; do not mark them): S-007 (WP-LEGENDS); S-009 (WP-LEGENDS).
<!-- ISSUES:END -->

Module rules that bite here: A-001, A-004, A-006, A-007, A-009, A-012, A-013, A-015, A-016.

## (f) Wording (exact sentences)
- In row 1 (A) and in the legend, together: "4-5 complete units per haploid genome by the joint estimate across five libraries
  (4.3, 3.6-5.2)" and "the three Illumina libraries taken alone give 5-7 (4-7 without the GC-biased GA IIx library)". 4 and 5 are
  not distinguished. No integer, no line at any integer.
- B, C and S9: "paralogous variants in the three T. solium genotypes where they are seen"; "not seen in" with k/n; "the copy may be
  absent from, or not represented in, some isolates"; never "absent", "every isolate", "not alleles", "fixed difference".
- E and S10 (R11): "the assembly's ten units in two arms are not supported by reads"; true libraries per species; no test between
  species, no ranking.
- TSOL16: "about four copies"; never "tandem".

## (g) Data handover
`# HANDOVER: ruled joint-estimate key` (until then `joint_copy_number_supported_sets` row 'depth + allele fraction | five
libraries'); `# HANDOVER: canonical variant counts` (until then `variant_fractions_r2`; mate-pair 19/77); `# HANDOVER: T. multiceps
per-locus value` (use 0.79 from `xsp_named_type_copy_number`, note 0.95 in the report); `# HANDOVER: libraries per species`. Mark each
spot and set RESPONSE status "deferred to data handover" only where the figure cannot show the value at all.

## (h) Acceptance
- Sizes as in (a); strict lint; validator PASS for Fig4, FigS9, FigS10. Measure: A data >= 42 mm; D >= 35 x 35 mm; B-C rows >= 4.6
  mm; 45-degree heads in S9 at >= 5.1 mm.
- Re-make `Fig4_A_markers.png` and `Fig4_CD_rows_without_marker.png` regions from the new Fig 4 (`figures/review/recheck/Fig4_A-001.png`,
  `Fig4_A-037.png`) and compare; crops for S-001 (three ticks and statement), S-003 (panel E), S-011, S-042, A-077, S-035.
- Draft legend notes `figures/legends/drafts/<key>.md` (include the counting rule and the TSA18 clause placeholder
  `{ref:ts_variant_reads}`); RESPONSE rows; QA_LOG.
