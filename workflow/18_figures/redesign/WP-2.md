# WP-2: Fig 2 `locus` (the TSOL18 locus in T. solium) and its supplements `s_contigs`, `s_depth_other_loci`

Read first: `CONTRIBUTING.md` section 7, `FIGURE_CODER_GUIDE.md`, `figstyle/API.md`, `figures/STYLE_AMENDMENTS.md`,
`figures/FIGURE_SET_FINAL.md` (section 2, Fig 2 budget) and the TSV rows, `redesign/PLAN_NOTES.md`,
`reviews/round2/implementation/team_reads_locus.md` sections 1-4 (what is established), STYLE_GUIDE 7.2.

## (a) Products
| new id | key | size (mm) | scale | script |
|---|---|---|---|---|
| Fig2 | `locus` | 170 x 176 | FAMILY | `fig2_tsol18_locus.py` (new) |
| FigS1 | `s_contigs` | 132 x 85 | FAMILY | `figS_contigs.py` (new) |
| FigS2 | `s_depth_other_loci` | 170 x 200 | FAMILY | `figS_depth_other_loci.py` (new) |

Fig 2 budget: A strip 20; B depth 88 (5 rows x 12 = 60, GC 8, gene row 6, N-position row 2, unit band label and flank bracket 4,
x axis 8); C junctions 34; D arrangement 22; gaps 12. Labels of depth rows outside right (34 mm reserved). <= 180 mm, no slack.

## (b) Panels
**Fig 2A (old S7 TSOL18 block + old S12A T. solium rows; S-034).** One row per assembly in the registry order (WBPS19
(PRJNA170813), GCA_001870725.1, GCA_002082475.1, GCA_002221735.1): the contig carrying TSOL18 drawn in the unit / partial unit /
flank-homologue encoding of old S12A with the TSOL18 gene model marked (FAMILY colour), contig length at the right, contig ends as
ticks. Head names the object only ("contigs carrying TSOL18"). Message: one collapsed locus in each assembly; "assembled loci, not
copy numbers".
**Fig 2B (old 3A).** Depth per 200-bp window relative to single-copy depth, one row per interpretable library (five; never the
Peruvian 454 or the Zambian run), 12-mm rows, labels outside right (A-010/A-030), ticks per the module rule, single-copy line drawn
above the fill (S-015). GC row. Unit band (5.36-kb unit) with one label; NEW flank bracket over 5.4-18 kb labelled with the flank
range of the four libraries other than GA IIx (S-015; from keys, not typed). GA IIx row flagged "GC-linked excess at this locus".
Gene row: exon-intron glyph for TSOL18 and for TsM_000955400 (A-034), class by label or key; H69Y mark; N positions in their own
row. One x axis in kb.
**Fig 2C (old 3B; A-031, S-014).** Row heading at the left "Junction copies per haploid genome (95% interval)" plus the library
the values come from (Peruvian genotype 1, HiSeq paired-end). Arcs below the axis for junctions within the contig, classes by line
style (head-to-tail solid, unit-to-flank, inverted dashed; registry), heights fixed at 6, 10, 14 mm so that no label sits between
two arcs, value at the apex. Junctions that leave the contig: short vertical stubs under the axis with the label directly below
(no diagonal leaders), labels left to right by position. Every junction class of the census is drawn (plan wording).
**Fig 2D (old 3C; A-036, S-040).** The arrangement that fits all observables (two inverted arms of head-to-tail units, a flank at
each outer end), outline and hatch, break marks so that arrow counts are not copy numbers; label "compatible; arm sizes and order
not resolved". Second row: the alternative that fits the junction counts but is excluded by read linkage, labelled so. A key under
the two rows (unit, flank, spacer, continuing contig) replaces the grey names over row 1.
**FigS1 `s_contigs` (old S7 minus the TSOL18 block; A-067).** A: contigs carrying TSOL16 (four assemblies); B: contigs carrying
Tso31 and the TSO45 genes. Heads "TSOL16", "Tso31 and TSO45" (bold, gene italic), key labels from the class registry
("45W/Tso31 type" one entry), glyph length >= 1.5 mm.
**FigS2 `s_depth_other_loci` (old S8; A-068).** Same depth-track form as 2B (outside labels, 12-mm rows, same ticks) for
contig_02541 (TSOL16) and contig_00794 (45W/Tso31) with the 4,582-bp deletion band of Peruvian genotype 1; gene row with
exon-intron glyphs (TSOL16A from the selected model), labels to the right of each glyph. No "tandem" for TSOL16.

## (c) Start from / retire
`fig3_tsol18_locus.py` (`load_inputs`, `panel_a`, `_arc`, `_stub`, `panel_b`, `_layout_model`, `panel_c`); `figS7_assembly_contigs.py`
(`wbps_names`, `arrow`, `main`); `figS12_18k_unit_species.py` (`elements_a`, `data_a`, `draw_a`: read it, WP-3 retires it);
`figS8_depth_other_loci.py` (`locus_panel`, `family_key`). You retire `fig3_tsol18_locus.py`, `figS7_assembly_contigs.py`,
`figS8_depth_other_loci.py` (move to `retired/` at the start; WP-3 reads panel_d/panel_e there). Manifest: replace rows `Fig2`,
`FigS1`, `FigS2` (targeted `sed -i` on the line starting with the id). Rule for everyone: the owner of a NEW id replaces the
manifest row carrying that id, whatever old product it held (old `Fig3` is replaced by WP-3). Before the first render:
`figio.supersede` for Fig2, FigS1, FigS2.

## (d) Registry inputs
Existing: `tsol18_locus_depth`, `tsol18_locus_features`, `tsol18_junction_arcs` (regenerated 05:33, use it), `tsol18_junction_census`,
`tsol18_clip_clusters`, `tsol18_models_schematic`, `tsol18_arrangement_models`, `tsol18_arrangement_fit`, `family_member_table`,
`assembly_completeness_tsol`, `family_loci_membership`, `locus_map_tracks`, `type18_16_copies`, `nomenclature_synonyms`,
`xsp18k_architecture`, `xsp18k_locus_figure_data`, `locus_depth_tracks_r1`, `structural_family_loci`, `zero_coverage_blocks`,
`model_selection`, `tsol_curated_gff`. All read-based: `figio.require_report("reads_locus")`. Superseded (do not use):
`tandem_junction_evidence.tsv`, `fig_read_depth_loci*` panel (a) label (see `read_superseded_files`). Check `locus_depth_tracks_r1`
against `r2_superseded_files.tsv` before use; if superseded, derive S2 depth from the r2 depth files and report.

## (e) Review issues of this package
<!-- ISSUES:BEGIN -->
- **A-030** (blocking; old Fig3 A -> Fig2.B [locus]; crop: `figures/review/art_editor/crops/Fig3_A_label_collision.png`)
  - Problem (reviewer): The step outline of the depth trace runs through the second line of the row label ('GA IIx'); rows 4 and 5 clear their traces by less than 1 mm.
  - Fix (reviewer): Row labels outside the axes at the right, vertically centred, as in Fig S8 (module fix); depth rows 12-13 mm.
  - Instruction: Depth rows >= 12 mm with labels outside right (LocusFigure.depth); re-make and compare crop Fig3_A_label_collision.
- **A-031** (blocking; old Fig3 B -> Fig2.C [locus]; crop: `figures/review/art_editor/crops/Fig3_B_junction_arcs.png`)
  - Problem (reviewer): Seven numbers with intervals and no word saying what they are; '1.91 (1.18-3.18)' abuts the grey arc; two dotted leaders cross the dashed arcs and end in two-line labels; the labels 'contig_05397' and 'contig_05389, reversed' are right-aligned against dotted lines that fan out to the page edge. The panel cannot be read without the legend.
  - Fix (reviewer): One row heading at the left: 'Junction copies per haploid genome (95% interval)'. Arcs keep their apex label; the three junctions that leave the contig are drawn as short vertical stubs under the axis with their label directly below the stub (no diagonal leaders); order the labels left to right by position. Arc heights fixed at 6, 10 and 14 mm so that no label lies between two arcs.
  - Instruction: Row heading 'Junction copies per haploid genome (95% interval)' with library; labelled stubs below the axis; arc heights 6/10/14 mm; labels in position order.
- **A-032** (blocking; old Fig3 all -> Fig2.A,B,C,D [locus]; Fig3.B,C [unit_species]; crop: none)
  - Problem (reviewer): A-C describe the T. solium locus, D-E the T. multiceps array. The page is at the height limit, the depth rows are under the 12-mm rule, and there are 5-8-mm dead bands between B and C, C and D, D and E.
  - Fix (reviewer): Fig 3 = A + B + C (170 x 145 mm with 13-mm depth rows and outside labels). D + E become a figure of their own (170 x 80 mm) or the first two panels of Fig S12, whose panel A and B show the same array.
  - Instruction: Split as decided: locus figure = assembly strip + old 3A-C (<= 180 mm, 12-mm rows); old 3D-E go to unit_species (WP-3).
- **A-034** (should; old Fig3 A -> Fig2.B [locus]; crop: `figures/review/art_editor/crops/Fig3_B_junction_arcs.png`)
  - Problem (reviewer): Drawn as one pale-orange box with an orange outline (no exons), next to the exon-intron glyph of TSOL18; the pale tint ('divergent, nearest type 18K') has no key in this figure; an N-position tick stands on the last digit of the label.
  - Fix (reviewer): Same exon-intron glyph for both genes; label 'TsM_000955400 (OAF, nearest type 18K)' or a two-entry key; N-position ticks in a row of their own above the gene row.
  - Instruction: Exon-intron glyph for both genes; class in label or key; N-position ticks in a row of their own.
- **A-036** (polish; old Fig3 C -> Fig2.D [locus]; crop: none)
  - Problem (reviewer): 'contig_05389', 'flank', 'units', 'spacer' are printed in grey above the first row only; in row 2 the reader has to carry them down.
  - Fix (reviewer): Key under the two rows instead (open arrow = unit, hatched = flank, small box = spacer, open box = continuing contig).
  - Instruction: Key under the two rows: unit, flank, spacer, continuing contig.
- **A-067** (polish; old FigS7 all -> FigS1.A,B [s_contigs]; Fig2.A [locus]; crop: none)
  - Problem (reviewer): '45W type' and 'Tso31 type' as two teal entries; heads are sentences ('T. solium contigs carrying TSOL18'); the unnamed OAF arrowheads are 0.8 mm.
  - Fix (reviewer): Key per cross-figure rule; heads 'TSOL18', 'TSOL16', 'Tso31 and TSO45' in bold italic; minimum glyph length 1.5 mm.
  - Instruction: Registry key labels; heads 'TSOL16', 'Tso31 and TSO45' (TSOL18 block moves to locus A); glyph length >= 1.5 mm.
- **A-068** (polish; old FigS8 A -> FigS2.A,B [s_depth_other_loci]; crop: none)
  - Problem (reviewer): TSOL16A is one solid bar (gene span); in Fig 5 and S14 the same gene has exons and introns. 'TSO45-4-type' labels left or right of the box at random.
  - Fix (reviewer): Exon-intron glyph; label always right of the glyph, except the last glyph of the row.
  - Instruction: Exon-intron glyph; label right of each glyph except the last of the row.
- **S-014** (should; old Fig 3 B -> Fig2.C [locus]; crop: none)
  - Problem (reviewer): The copies per junction are those of one library (Peruvian genotype 1, paired-end); the panel does not say so. A referee reads 'head-to-tail 5.29 (3.64-8.01)' against '4-5 units in two arms' and concludes that two arms of 4-5 units can hold at most 2-3 such junctions.
  - Fix (reviewer): Print the library on the panel. Add one legend sentence: under the compatible arrangement each partial unit end is joined head to tail to the first complete unit of its arm, so the number of head-to-tail junctions equals the number of complete units; give the range of the junction over the libraries and the read-pair value (7.3, 4.8-11.9 in the same library), which is higher.
  - Instruction: Print the library on the panel; legend: HT junctions equal complete units under the compatible model; range over libraries; read-pair value. [legends]
- **S-015** (should; old Fig 3 A -> Fig2.B [locus]; crop: none)
  - Problem (reviewer): The flank at about twice single-copy depth in every library is the observation that excludes one array with one flank. It is visible but unlabelled, and the single-copy line at 1 is hard to see under the grey fill.
  - Fix (reviewer): Bracket the flank and label it 'flank: 1.8-2.7 times single-copy depth (four libraries other than GA IIx)'; draw the single-copy line above the fill.
  - Instruction: Bracket and label the flank ('1.8-2.7 times single-copy depth, four libraries other than GA IIx'); single-copy line above the fill. [data handover: flank-range key]
- **S-034** (should; old Fig S7 all -> Fig2.A [locus]; crop: none)
  - Problem (reviewer): 'Collapsed to single loci in all four assemblies' is the first sentence of the headline and its only picture is in the supplement.
  - Fix (reviewer): Put a strip of four rows (one TSOL18 locus per assembly, contig length at the right) above Fig 3A, or cite Fig S7 in the first legend sentence of Fig 3.
  - Instruction: Four-assembly strip opens the locus figure (contig length at right).
- **S-040** (polish; old Fig 3 C -> Fig2.D [locus]; crop: none)
  - Problem (reviewer): The two arms are drawn equal. The label does not say what is unresolved.
  - Fix (reviewer): Label: 'compatible; arm sizes and order not resolved'.
  - Instruction: 'compatible; arm sizes and order not resolved'.
<!-- ISSUES:END -->

Module rules that bite here: A-007, A-008, A-009 (contig names such as contig_05397 are allowed; locus IDs and process words are
not), A-010, A-011, A-013 ("Depth relative to single-copy depth"), A-015, A-016.

## (f) Wording
- R10 arrangement: units joined head to tail; not one array with one flank; "compatible; arm sizes and order not resolved". No
  integer, no "tandem array", no drawn order as fact. Allowed: "head-to-tail repeated unit".
- GA IIx only as that library; "GC-linked excess at this locus". "The assembled contig is a mosaic consensus" (legend).
- Consistency rules 2 (library names), 6. "Assembled loci, not copy numbers" on the strip and S1.

## (g) Data handover
`# HANDOVER: flank range key` (until then the four-library range from `tsol18_locus_depth` / Table 2 inputs, computed in the
script from plotted data, never typed); `# HANDOVER: junction copies canonical` (until then `tsol18_junction_arcs`); freeze-2 gene
colours (`family_member_table`). Strict mode stays PENDING/STALE as figio decides; develop with `FIG_DRAFT=1`.

## (h) Acceptance
- Sizes as in (a); strict lint; validator PASS for Fig2, FigS1, FigS2. Depth rows measured >= 12 mm; arc heights 6/10/14 mm.
- Re-make `Fig3_A_label_collision.png` and `Fig3_B_junction_arcs.png` areas from the new Fig 2 into `figures/review/recheck/`
  (`Fig2_A-030.png`, `Fig2_A-031.png`, `Fig2_A-034.png`) and compare; crops for S-014, S-015, S-040, A-036, A-067, A-068.
- Draft legend notes `figures/legends/drafts/<key>.md`; RESPONSE rows; QA_LOG; DEVIATIONS if any.
