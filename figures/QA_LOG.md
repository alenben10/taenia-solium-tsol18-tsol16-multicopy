
## Fig3 — coder iteration 1 — 15:58
- Strict lint refused the first render: depth tick labels 0-2-4-6-8 touched in 12-mm rows; status words of C on the piece labels; "gap" on a count in E; HT interval printed "3.6–8.0" (forbidden range end).
- Changed: depth ticks 0, 4, 8; C status words moved to a left column; copies printed with two decimals (census precision).

## Fig3 — coder iteration 2 — 15:58
- Look: INV_5061 label crossed by the INV_4610 arc; the "unassembled" stub label lay on an arc; EF label read as belonging to the inner inverted arc; D shrank sideways (fixed aspect) and no longer lined up with E; E squeezed, "gap" on the J counts; library labels on the GA IIx and mate-pair steps.
- Changed: arc depths re-layered; spacer stub routed below the outer arc; gap labels moved to D; D aspect released and equal scales kept through the panel heights (checked: 1.28 vs 1.31 mm per kb); row heights rebalanced.

## Fig3 — coder iteration 3 — 15:58
- Look: a rotated "copies" label in B made the layout engine shrink every row (depth rows 8.6 mm, GC 4.9 mm).
- Changed: label removed (the library behind the numbers is named in the legend); tick labels at the row limits aligned inward; depth rows now 11.3 mm, GC row 7.9 mm.

## Fig3 — coder iteration 4 — 15:58
- Look: EF label crossed by the outer inverted arc; caption line in B crowded the INV_4610 label; C status lines touched; D 7 % off equal scale.
- Changed: EF label inside the head-to-tail arc with a hair leader; caption line dropped; C row spacing 1.3 rows; D/E ratio 23.4 : 15.
- Final look (colour and greyscale preview): no overlaps, no clipped text, keys outside data, gene named in both previews, letters A–E aligned at the left. Height 210 mm (reported). Validator: all PASS.

## FigS8 — coder iteration 1 — 15:58
- Look: on contig_02541 every library is at about four copies, so the in-row library labels lay on the steps in all five rows; "TSO45-4-type" rendered italic (the synonym table expanded it as a gene name); the last gene label ran off the axis.
- Changed: library labels moved to the right margin (both panels); descriptive labels roman; gene labels that would leave the axis placed left of the glyph.

## FigS8 — coder iteration 2 — 15:58
- Look: with the narrower axes "Tso31-like (L013)" touched "TSO45-type (L014)".
- Changed: locus and gene IDs moved to the legend. Final look: clean; deletion band only behind the two Peruvian genotype 1 rows; validator all PASS (200 mm).
## Fig2 — coder iteration 1 — 15:40
- Layout collapsed (constrained layout warning): D headings and interval labels were in layout and squeezed each pair to ~18 mm; completeness strip in its own axes was pushed away by the 45° head of "genome search"; B y title clipped and touching letter B; interval labels of D overlapped each other; D key ran off the canvas.
- Changes: completeness drawn as a 12th column of the matrix axes (own 0–100 scale); D interval labels start at the band's left end; H. microstoma label on two lines; species labels only once in D.
## Fig2 — coder iteration 2 — 15:46
- D pairs now 49 mm wide; C rows 3.2 mm (below 3.6 mm); genome-search column printed "0" (it is presence only); D scale bar touched the interval label.
- Changes: genome column = marks only; heights 53/115/37 mm; factorised A key (colour = group, line = taeniid / non-taeniid) in one row; group label "trematodes and monogeneans" on two lines; 45W/Tso31 share one key entry.
## Fig2 — coder iteration 3 — 15:50
- Lint clean (only the >180 mm warning); rows 3.4 mm; greyscale preview: OAF/oncA-like lines separable by tone and by marker fill; D family types merge in grey but headings name the content.
- Remaining: the 31.8-bit mark sits beside the near-vertical dashed drop of the non-taeniid OAF line (both are at 30–32 bits; no position avoids it); A axes only ~30 mm tall at 205 mm total.
## FigS2 — coder iteration 1 — 15:53
- 19 small multiples, equal span of 16 gene models; B band label in lower right sat on the step 4–5 markers; boundary band and core band had the same grey key swatch.
- Changes: B band labelled directly (upper right), removed from the key; height 200 -> 190 mm.
## FigS2 — coder iteration 2 — 15:55
- Lint clean; Taenia panels flat, Hydatigera and E. granulosus move with floor and margin, M. corti / M. lignano gains below 30 bits visible. FINAL (inputs not freeze-dependent).
## Fig6 — coder iteration 1 — 16:12
- Look: constrained layout collapsed; A scatter about 30 mm wide (equal aspect + colour bar beside it); B (genes as rows, nine 45° stage heads of up to 53 mm) needed about 125 mm of height; C blocks 1 mm tall; labels piled up.
- Changed: B and C turned (stage groups as rows with word-exact labels and n at the right, gene models as columns under a FAMILY strip); A equal aspect dropped.
## Fig6 — coder iteration 2 — 16:12
- Look: B columns 2.7 mm (45° gene labels overlapping), all rows below 3.6 mm because the slots were width- and height-limited at the same time; C type labels (18K, 16K, 45W, Tso31) overlapping; species heading on the type labels.
- Changed: B and C in separate sub-figures; B colour bar moved into the empty label column above the strip (figstyle colourbar(at_mm=...), additive); type labels at 45° for T. multiceps, horizontal for the single EG95 run; species name on the strip line at the left edge.
## Fig6 — coder iteration 3 — 16:12
- Look: A gene labels in the cloud collided with the 1,000 tick, the threshold label and the navy points; leaders drawn by direct_label counted their whole arrow box as text and failed the marker lint.
- Changed: labels in a column right of the axes, moved down where two would touch; leader lines drawn as separate hairlines (new figstyle marks.leader, additive); density colour bar moved right of the label column.
## Fig6 — coder iteration 4 — 16:12
- Look: key at the lower right ran off the page (14 entries); 45W/Tso31 and EG95/oncB tints were identical swatches with different labels.
- Changed: one key entry per hue with paired swatches (named type | lighter shade 'divergent, nearest type'), bold title; cell-state entries (0 = not detected; single exon / excluded run) moved to the key under panel A's composition strip.
## Fig6 — coder iteration 5 — 16:12
- Look (185 mm): C rows 2.4 mm. (195 mm): C rows 3.4 mm, T. multiceps cells width-limited while E. multilocularis/E. granulosus cells grew to 4.1 mm (unequal cells).
- Changed: comparator cell 1.10 x 3.6 mm; row heights 49.5/61/89.5 mm at 200 mm total; cells now 1.11 x 3.63 mm in all three blocks, B 3.99 x 3.68 mm.
## Fig6 — coder iteration 6 — 16:12
- Final look (colour, grey, protan/deutan previews): no overlap, no clipped text, keys outside data; message readable: TSOL18 alone in the egg row of B and far above both thresholds in A, cyst-stage columns carry the other members, comparator oncosphere rows dark for the named-type runs. Greyscale: FAMILY hues merge (expected, STYLE 4.10), identity carried by row/column labels, brackets and tint/outline. Validator: all PASS (draft). 200 mm (> 180 aim, reported).
## FigS15 — coder iteration 1 — 16:12
- Look: three panels in one row at 85 mm: B and C squeezed to about 10 mm by end-of-line labels, hexagons stretched, tick labels overlapping.
- Changed: grid 'one panel left, two stacked right' at 115 mm; hand-placed direct labels.
## FigS15 — coder iteration 2 — 16:12
- Look: A square with empty space above and below; the bin [0, 1) was placed at 0 TPM (off the log axis), so the curves started at the axis edge; 'upper-bound depth' label on the y title.
- Changed: A fills its column, density colour bar below; first bin at 0.5 TPM (bin centres stated in the legend); null lines labelled 'intergenic null'.
## FigS15 — coder iteration 3 — 16:12
- Look: line labels in B either on the y tick labels or on markers; 'expected if independent' crossed the chosen-K line in C.
- Changed: B key in the empty lower-right corner (line and point of each series, short names 'upper bound', 'spliced-matched'); C labels at the right ends. Final look: clean, simulated and derived quantities labelled in axis title and line labels. FINAL (inputs not freeze-dependent), validator all PASS.

## Fig2 — LEAD review 1 — 2026-12-12 16:20 (draft render, 170 × 205 mm)
- Message readable (matrix C carries it). Not passed.
- A: the three join-level marks (31.8, 29.8, 29.6 bits) float at arbitrary y positions: a y value that encodes nothing misleads. Move them onto a rug row above the axes (own marker), labels to the side; merge the two near-coincident levels into one two-line label if they cannot be separated. No visible break mark between 1 and the 0 position on the y axis.
- B: the grey "inter-quartile range" bar floats at an arbitrary y: draw it as a vertical band over the full height behind the curve (or a range bar on a rug row above the axes). Key text "not a confidence interval" is commentary: legend text only.
- C: every count is preceded by a filled dot (redundant ink, halves legibility). Counts as plain numbers; "0" in n700 = not detected; filled/open dot only in the genome-search column; keep hatch (not assessed) and dash (no gene set).
- D: fine. Key: fine.
- Panel letters A/C/D not on one left edge with B on the grid row: acceptable; check after changes.

## FigS2 — LEAD review 1 — 16:22 (final render)
- Reads well; keeps its place as a figure. Minor: unequal gap between small-multiple rows 4 and 5 (tick labels of one panel in row 4); make row pitch uniform (tick labels on the bottom panel of each column only, same reserved space).

## Fig3 — LEAD review 1 — 16:25 (draft render, 170 × 210 mm)
- Message readable in A+B. Not passed.
- A (and FigS8): CHECK THE Y AXIS. The dashed reference line coincides with the tick labelled 0 and the fill continues below it; in the style demo the line sits at 1 between ticks 0 and 2 and the fill ends at 0. Either the ticks are mislabelled or the y limits start below zero. A depth axis must start at 0 with the reference at 1.
- A gene row: "N, mosaic consensus" is not a label for three N positions ("N positions"; the mosaic remark is legend text). TsM_000955400 drawn in pale orange: verify that it is a family gene model (divergent, nearest type 18K); if it is not a family member it is n300.
- B: readable; unit-to-flank label leader crosses two arcs (tolerated if no better place). 
- E: counts of the two rows ("reads per J type", "spanning reads") are interleaved at three different heights and cannot be assigned to their rows. Two clean rows: numbers of row 2 directly under their J box on one baseline; spanning-read lines on their own tier(s) below with the count at the centre above each line; dashed zero-lines labelled 0 the same way.
- Panel letters A–E sit at five different x positions: align all on the left page margin.

## FigS8 — LEAD review 1 — 16:27 (draft render)
- Clean. Same y-axis check as Fig 3A. Otherwise passed.

## Fig6 — LEAD review 1 — 16:30 (draft render, 170 × 200 mm)
- Message readable (TSOL18 column in B; oncosphere row in C). Not passed.
- A: top row unbalanced: scatter only ~34 mm high with a wide empty gap to the inset; enlarge the scatter (about 45 × 45 mm), bring colour bar and composition strip next to it; the two keys that belong to B/C ("0 = not detected", hatch) move to B/C.
- B: colour bar sits above the panel letter; put it at the right of the block (free space) so that letter B is the top-left element of the panel.
- C: plan asks for named genes labelled; only type brackets are drawn. Label the named genes that the synonym/membership tables identify (e.g. EG95, EM95, To18, To16, To45W) or state in the legend why none can be.
- Divergent genes shown as "nearest type EG95/oncB" tints on Taenia genes: collides with the rule "never EG95-type for any Taenia gene". Ruling: Taenia models without a rule-based named type are drawn as "OAF, unnamed" (blue); nearest-type tints only within the genus where the type applies.

## FigS15 — LEAD review 1 — 16:32 (final render)
- Passed. (Key of B close to the curves but not on them.)
## Fig2 — coder iteration 4 (lead review) — 16:20
- Lead: join-level marks at arbitrary y; IQR bar at arbitrary y; dot before every count; axis break not visible.
- Changes: A — join levels as filled down-triangles on a rug row above the axes, 29.8/29.6 merged into one two-line label (left), 31.8 two-line label (right), hairline leaders; x axis starts at 13 bits; y axis log with a separate 0 position after a drawn break (zero_position); band and floor moved into the key; y title shortened. B — inter-quartile range of rates as a vertical n100 band behind the curve, split lines on top, split names above the axes; key "inter-quartile range of rates". C — counts as plain right-aligned numbers (0 in n700), dots only in the genome-search column; x title "Annotated gene models per gene set; 0 = not detected". Heights 57/112/36 mm.
- Look: lint clean except the >180 mm warning; letters A, C, D on one left edge; A axes top ~2.5 mm below B's (A's rug labels need two lines, B's split names three).
## FigS2 — coder iteration 3 (lead review) — 16:22
- x tick labels on every small multiple, so all five rows have one pitch; lint clean.

## Fig3 + FigS8 — coder iteration 5 (lead review) — 16:19
- Lead item 1 (y axes): cause found in my own code. A helper set the vertical alignment of the lowest tick label to "bottom" (and the top one to "top"); matplotlib copies that property to every tick label of the axis, so all depth and GC tick labels were drawn half a text height above their ticks ("0" spanned y 0.00–0.98, i.e. level with the reference line at 1). Limits (0–ymax), fill (from 0), reference line (1), GC limits (20–60), genome-mean line and all plotted values were correct; only the labels were displaced. Helper removed from both scripts; labels now centred on their ticks.
- Lead item 2: "N, mosaic consensus" -> "N positions"; TsM_000955400 confirmed in the frozen membership table (OAF_member, divergent_unnamed, nearest 18K): kept pale orange, legend says what the colour means.
- Lead item 3: panel E rows placed in physical points from the axes top: "reads per J type" counts on one baseline under their J boxes; two spanning-read tiers below, each count centred just above its line; zero-read intervals dashed with 0; a guard refuses a render if E is shorter than its rows need (21.3 mm).
- Lead item 4: all panel letters moved to one left page margin (Fig 3 A–E, Fig S8 A–B), each at the top of its panel.
- Lead item 5: unit-to-flank label placed directly right of its small arc, above the inner inverted arc, no leader; inverted arcs re-layered so no label touches an arc.
- Look: no overlaps, no clipped text; D still at equal scales (1.277 / 1.280 mm per kb). Cost: depth rows 10.4 mm (were 11.3). Validator: Fig3 and FigS8 13/13 PASS.

## Fig5 — coder iteration 1 — 16:50
- Constrained layout collapsed (content placed in pt overflowed the axes) and panel A content was drawn off the page; row labels clipped at the left edge.
- Changed: manual mm layout (layout engine off, axes placed after drawing from their pt-content heights); y anchored to the axes bottom in A.
## Fig5 — coder iteration 2 — 16:50
- A: GenBank continuation intron's dashed arc ran through the 4,008 and 0 labels; tiny GenBank arc beyond the window clipped; "3′-UTR introns" collided with "into TsM_000955400". C: key overlapped the last tile row; row labels clipped; TSOL18 label on the row label.
- Changed: arc heights computed so every arc clears the apex labels of the arcs it overlaps; only junctions with both feet in a drawn window; marks on one line (continuation named in the legend); C labels in one tier with leaders; page height budget (A 69, B 44, C 34 mm).
## Fig5 — coder iteration 3 — 16:50
- B: contig_08084 label and exon label collided with GT892185.1; three scale bars overlapped; bracket label touched the contig heading. C: two-line row labels overlapped (row pitch too small).
- Changed: B rows re-spaced, bracket label set into a gap of the bracket line, exon note "no gene model" left of the exon; C row pitch = two label lines.
## Fig5 — coder iteration 4 — 16:50
- Letters A, B, C at three x positions (row labels right-aligned to the axes).
- Changed: all row labels left-aligned on the page margin; B axes start on the margin. Nested-arc labels moved inside the outer arc. Greyscale preview checked: evidence classes separable by lightness, hatch and outline. Validator 13/13 PASS; lint 0 findings; 180 mm.
## FigS14 — coder iteration 1 — 16:50
- Panel B (24-row table) ran off the page; result texts clipped at the right; header "bridge intron 1" touched "intron 2"; "3′-UTR intron" of TSOL16A collided with column-2 labels; nested arc labels of TsM_001033600 sat on the outer arc's leg.
- Changed: untested species (no transcript data) as one hatched row each (model IDs in the data table); columns moved left; header in two lines; UTR label on a second line; stage rows as tall as their label (2 or 3 lines) or their arcs; nested labels clamped inside the outer arc.
## FigS14 — coder iteration 2 — 16:50
- TsM_001033600 drawn in the oncB tint ("divergent, nearest type oncB"): against the lead's Fig 6 ruling. Changed to "OAF, unnamed" (nearest-type tints only for 18K/16K/45W/Tso31).
- Last look: no overlaps, 215 mm, validator 13/13 PASS. Not satisfied: the hatch key sits alone at the bottom-left, 12 mm below the table.

## Fig2 — LEAD review 2 — 2026-12-12 16:55 (draft, 170 × 205 mm)
- Review-1 points fixed: join levels on a rug row; IQR as a full-height band; counts as plain numbers; break mark drawn.
- Passed as DRAFT. Open (minor, for the independent visual review): A's label cluster top-left sits close to the panel letter; A's data area is only ~27 mm high; 45W and Tso31 share teal in D (registry rule).

## Fig3 — LEAD review 2 — 16:58 (draft, 170 × 210 mm)
- Review-1 points fixed. Cause of the y-axis doubt: tick labels were shifted half a text height by a helper (data and limits were right); removed.
- Passed as DRAFT. Accepted deviation: depth rows 10.4 mm (style 12–16 mm) to stay within 210 mm. Open (minor): "GA IIx" row label touches the step outline at the right end of row 2.

## FigS8 — LEAD review 2 — 16:58: passed as DRAFT (tick labels corrected).

## FigS2 — LEAD review 2 — 16:58: passed (FINAL); uniform row pitch.

## Fig5 — LEAD review 1 — 17:00 (draft, 170 × 180 mm)
- Message visible in A within seconds (filled curated model, solid arcs with 271 / 3,264; rival junctions dashed with 0).
- Minor: C row label "gene-less OAF loci" -> "OAF loci without a gene model"; B "RNA-seq 0 of 0" is cryptic -> words ("no RNA-seq read spans the join"; counts to the legend); B has empty space under the right block (tolerated); "440" label tight inside its arc.
- Passed as DRAFT after the two wording fixes.

## FigS14 — LEAD review 1 — 17:02 (draft, 170 × 215 mm)
- A readable; in the third block small counts sit inside the large arc (crowded, legible). B is a drawn table (plan: check panel) — acceptable in a supplement; the hatch key floats 12 mm below the table: attach it under the table.
- Passed as DRAFT with these minor points open.
## Fig6 — coder iteration 7 (lead review) — 17:06
- Lead: A unbalanced (scatter 34 mm, gap to the composition strip); B colour bar above the letter; C named genes not labelled; ruling: no EG95/oncB shade on *Taenia* models.
- Changed: scatter 58 x 42 mm with its colour bar directly beside it (upper half, clear of the threshold label) and the composition strip next to it; "0 = not detected" and the hatch entry moved into the shared key at the lower right; the four strong-class labels placed by a collision search (text never on a highlighted point or another text, leaders at least 1.5 pt from other highlighted points; TsM_000334200 ends up left of its point without a leader, over the grey density); B colour bar right of the n column (out of the layout so the study gaps stay); C: named heads EM95 (emul) and EG95_1/4/5/6 (egra) from the phylogeny tip table and the gene-set identifiers, horizontal and fanned with hair leaders (four adjacent 1.1-mm columns cannot carry 45-degree heads at 8 pt); genus ruling applied in A, B, C and the key (EG95 shade only in *Echinococcus*; 14 *T. solium* and 27 *T. multiceps* models now "OAF, unnamed"); frozen nearest type and displayed class stored in the plotted data.
- Look: no overlaps; cells 3.93 x 3.63 mm (B) and 1.14 x 3.73 mm in all three comparator blocks; letter B is the top-left element of its panel. Height 210 mm (envelope; reported). Validator: all PASS (draft).

## Fig4 — coder iteration 1 — 17:02
- Key at 4 columns ran off the canvas; A tick labels (Tso31 / Tso31-like / Single-copy) overlapped; band label on 8 markers; GA IIx flag on the GA IIx k-mer marker; B direct labels on the y-axis title and the page edge.
- Changed: key 3 columns at the figure bottom; A widened (A:B 1.9:1, separate sub-figures); flag raised (30 pt leader); band label below the band.
## Fig4 — coder iteration 2 — 17:05
- B: ECDF curves of OAF and oncA-like loci cross repeatedly; no position for direct labels exists (an automatic placement found none) -> one-column key under B with line samples and n.
- Two range swatches (n300 depth, five interpretable libraries; n200 k-mers, three Illumina libraries) so that each range names its library set.
## Fig4 — coder iteration 3 — 17:08
- D headings in two lines raised the D letter above C; D x ticks 0 20 40 60 crowded. Changed: one-line headings "T37M, 4,602"; ticks 0 30 60 in C and D. Lint strict 0 findings; validator 13/13 PASS.
- Greyscale preview: GA IIx (olive ●) and Peru PE (plum ●) have the same shape and similar lightness: distinguishable in A only by dodge position (registry gives both ●); in C/D rows are labelled. Reported.
## Fig4 — coder iteration 4 — 17:12 (FIG4_TEST_E=1, draft code test of panel E)
- E tick labels Tso31 d1/d2 overlapped. Changed: units as "d1"/"d2" with the type name once beneath; E key entries (second run, single-copy expectation) added only when E is drawn. 210 mm with E (lint warning > 180 reported). Final draft render without E (verdict not 'passed').
## FigS9 — coder iteration 1 — 17:00
- 89 loci on x did not fit: turned to rows in two columns (215 mm); right column clipped at the page edge and its x title left the canvas.
- Changed: one sub-figure per column (label widths differ); shorter group headings; "(continued)" heading for the split OAF-only group; no panel letter (one panel).
## FigS9 — coder iteration 2 — 17:04: lint strict 0 findings; draft only (k-mers pending, round-0 list).
## FigS10 — coder iteration 1 — 17:05
- D x title left the canvas; collapsed-share text sat on the overflow segments; A ticks 37.5 / 42.5; B y axis 0.5-4 mostly empty.
- Changed: shorter x title (bin width in the legend); text moved to mid-right; A ticks 36-52; B y 0.7-2.6; overflow segments longer.
## FigS10 — coder iteration 2 — 17:14: B ticks integers; range text names its library set. FINAL, validator 13/13 PASS.
## FigS13 — coder iteration 1 — 17:09 (draft code test)
- Looks clean; "assembled loci" label only under the last row although every row has counts. Changed: label on every row. Lint strict 0 findings.

## Fig1 — coder iteration 1 — 17:20
- First render (A full width, B | C at 1:1): B heads at 3.2 mm pitch overlapped (count columns shifted the dots); C drawn in assumed mm on a 47-mm axes: labels, ticks and counts collided, heads overlapped, labels on markers (18 lint errors).
- Changed: equal dot offset in every B column; C positions computed in mm of the measured axes width, tick columns and bar aligned to the right edge, C texts out of the layout.
## Fig1 — coder iteration 2 — 17:25
- C width ran away to 26 mm (texts in the layout shrank the axes each pass); the rotated "single-copy depth" head left the canvas over the assembly heads.
- Changed: C measured once with its texts out of the layout; width ratio B:C tuned so B pitch is ~4 mm; depth head moved to a caption under the bars; short species names (only Taenia/Echinococcus abbreviated).
## Fig1 — coder iteration 3 — 17:30
- Lint clean. Look: A calm; depth step had no outline (did not read as a depth profile); C had no block heading; the four assembly columns were bare accessions.
- Changed: ink step outline over the depth fill; bold "Genomic reads" heading mirroring "RNA-seq libraries"; caption "assembly built from the reads" with a hairline bracket over the four assembly columns; height 165 -> 160 mm (A 36 mm).
## Fig1 — coder iteration 4 — 17:35
- Caption first collided with the block heading, then sat over the bars instead of its bracket.
- Changed: heading shortened; caption centred on its bracket (clamped to the panel edge); bracket raised clear of the genotype label; A right-hand labels aligned on one x; difference marks on reads taller.
## Fig1 — coder iteration 5 — 17:40
- Greyscale preview: genotypes told apart by label and marker shape; nothing depends on hue. Strict run FINAL, validator 13/13 PASS, lint 0 findings, 170 x 160 mm.
- Not satisfied: B column heads are a dense diagonal block (pitch ~4 mm, minimum for 45-degree 8-pt heads); C rows (3.4 mm) and B rows (3.2 mm) do not share one pitch.

## FigS16 — coder iteration 1 — 17:45
- Labels per cluster could not be placed in 40-mm panels (6 two-line labels in B); placement raised.
- Changed: least-conflict placement; panel widths 1 : 1.35 : 1.1; wrapped labels; top row taller (190 mm).
## FigS16 — coder iteration 2 — 17:50
- Labels placed before the layout froze moved onto tick labels; two B labels stacked into one apparent 3-line label; C merged label left the canvas; a C label sat under the wrong cluster.
- Changed: labels placed after panel_letters (layout frozen); wider vertical clearance between labels; 3-line merged label; hairline leaders for labels not beside their points; vertical candidates tried before diagonals; x padding 25/30 %.
## FigS16 — coder iteration 3 — 17:55
- Every label beside or led to its group; no overlaps; key (egg, metacestode) under the PCA row; heat map in stage order with n per group. Strict run FINAL, validator 13/13 PASS.
- Not satisfied: B (21 runs, 6 labels) is busy at 60 mm; the study gaps in D are subtle (1.5-pt white lines).

## Fig1 — LEAD review 1 — 2026-12-12 17:30 (final render, 170 × 160 mm)
- A reads in five seconds (genome → assembly → reads; depth step, minority marks, joined read). B and C calm, same counts as Table 1 (asserted).
- Passed. Open: library markers in C must follow the registry change decided in the Fig 4 review (fill is not identity; GA IIx gets its own shape) — re-render after the change. Table 1 still says "not assessed" for the egg libraries at variant sites (table to be updated, not the figure). B and C row pitch differ by 0.2 mm (tolerated).

## Fig4 — LEAD review 1 — 17:35 (test draft; strict status PENDING on the S1-18 re-join for panel B)
- A: every library is its own mark, depth filled / k-mers open, joint estimates with intervals: honest, readable. NOT passed: the two range bars end at the GA IIx value (6.5 and 7.3). Ruling 4 / plan: GA IIx values appear only as that library and never as the end of a range. Range bars are drawn across the interpretable libraries WITHOUT GA IIx (named so in the key); GA IIx stays as its own flagged marker outside the bar.
- Greyscale: GA IIx (olive ●) and Peruvian paired-end (plum ●) are the same mark in grey — breaks "colour never alone". Registry change (lead's decision, logged as deviation from STYLE_GUIDE 4.4): library = shape + colour, fill is free for method / zero reads; GA IIx becomes ◆; non-depth libraries keep grey and are open by default.
- D: headings carry contig positions ("T37M, 4,602"): positions to the legend. Letter D sits higher than C: align.
- B: drawn on the earlier 71-locus list only as a code test; stays PENDING in strict mode (correct).
- E omitted: the read team's verdict on the T. multiceps control is qualified (detects the multi-copy unit; does not decide between two ranges) — not a pass by the plan's wording. Open issue for the owner.

## Fig6 — LEAD review 2 — 17:40 (draft, 170 × 210 mm)
- B, C and the genus ruling: fixed and good; named genes labelled in the Echinococcus blocks.
- A: worse than before in two ways: labels now sit on the grey density ("TsM_000334200" unreadable) and the composition strip became a large empty panel. Back to a label column right of the scatter (hairline leaders, order chosen so that no leader crosses a highlighted point), compact composition strip (≤ 15 mm high, ≤ 45 mm wide) at the right with its one key entry beneath.

## FigS10 — LEAD review 1 — 17:42 (final): passed. Minor: "15.0–17.2 %" -> no space before % (style 3.5); markers follow the registry change.
## FigS16 — LEAD review 1 — 17:43 (final): passed.
## FigS9, FigS13 — test drafts only; strict status PENDING (inputs named in BUILD_STATUS); not reviewed for layout yet.

## Fig4 — coder iteration 5 (lead review 1 applied) — 17:40
- Registry marks (lead's ruling): GA IIx now ◆ olive, distinct from Peruvian paired-end ● plum in greyscale; markers taken from fs.library_style(filled=...) again.
- Range bars without GA IIx (depth: four interpretable libraries other than GA IIx; k-mers: the two Peruvian genotype 1 libraries); GA IIx drawn outside the bars at every target; bar ends + sets stored as rows range_depth / range_kmer. Joint estimate now an ink tick (every registry shape is a library) right of each method's marks; key entries in two lines (key fitted the canvas only so).
- D headings "T37M", "Y38H", "synonymous site" (positions to the legend), left-aligned at 40 % of the narrow axes so the D letter is not raised: C and D letters now on one baseline (checked in the PNG). Lint strict 0 findings, validator 13/13.
## FigS9 / FigS13 / FigS10 — 17:40: re-rendered with the new registry marks (S9 GA IIx ◆); S10 "15.0–17.2%" without the space. Validator 13/13 each. Fig 1 re-run (FINAL): panel C markers equal Fig 4 (▲ ink, ◆ olive, ▼ ink, ● plum, ■ plum filled; Peruvian genotype 2 △, Zambian ○ □ open n500).
## Fig6 — coder iteration 8 (lead review 2, panel A only) — 17:30
- Lead: TsM_000334200 label on the grey density; TsM_000120000 label between the threshold label and the line; composition strip a large empty panel.
- Changed: row A order scatter | colour bar (lower part, right of the threshold label) | label column | compact composition strip (axes 20 x 14 mm, top-aligned with the scatter, n printed) with the single key entry beneath it. Labels in the column, stacked by the height of their points; leaders straight where they keep 1.5 pt from every highlighted point, otherwise one elbow (TsM_000120000, TsM_000334200), no leader crossings. Old in-plot label search removed; B and C untouched (cells unchanged: B 3.93 x 3.63 mm, comparators 1.14 x 3.73 mm).
- Look: no text on data or on a line; leaders only over grey density; scatter 47 x 42 mm. Height stays 210 mm (row A 57.5 mm: scatter, tick labels and x title need it; C needs 92 mm for 3.6-mm rows). Validator: all PASS (draft).

## FigS1 — coder iteration 1 — 17:44
- First render (W2 × 115 mm, A:B 1.55:1). A: class colours read; the six *M. corti* units collapse to one diamond (identical t-SNE position), unexplained; key markers 4 pt while cloud points are 2.5 pt; no class names on the plot (greyscale: OAF and oncA-like both mid grey). B: long leaf label "generic FnIII, fibronectin" ran to the canvas edge; width ratio not one of the allowed ratios.
## FigS1 — coder iteration 2 — 17:44
- Added "n = 6" beside the diamond, direct labels "OAF" (under its cloud) and "oncA-like" (above its cloud); key markers equal the drawn 2.5-pt points; generic leaf labels on two lines; width ratio 2:1 (plan: A two thirds, B one third).
- Look (colour and greyscale preview): nothing on data, corner key clear of points, B leaves named, 31.8-bit root inside the boundary band left of the rule floor; three nearly coincident joins at 55.0/56.8/57.0 bits read as one thick vertical (honest; values in the table). Lint 0 findings, validator 13/13 PASS (final).
## FigS3 — coder iteration 1 — 17:44
- Lint refused: C key (4 columns) off the canvas, C supxlabel on the key, B x titles touching. Wilson bound rounding at k = n raised a negative error bar (fixed by clipping to the point).
## FigS3 — coder iteration 2 — 17:44
- C grid and its key in separate sub-figures; key 2 columns; B x titles shortened ("Expected divergence (substitutions per site)", "Predicted recall (%)"). Look: C intervals at x = 0 sat on the y spine; "beyond the simulated range" label floated above panel B next to the letter; height 185 mm.
## FigS3 — coder iteration 3 — 17:44
- C x/y limits padded with spines bounded to 0–5 / 0–100 (points clear of the spines); label moved into the shaded band of B (row 0, no points there); height 180 mm. Look: A dots + Wilson intervals with k/n, three groups headed; B rows and bootstrap intervals clean; C eight small multiples with shared axes, only outer tick labels. Remaining: some white space between the C grid and its key. Lint 0, validator 13/13 PASS (final).
## FigS4 — coder iteration 1 — 17:44
- W15 × 150 mm: lint refused "candidate(s)" for the *M. corti* group (wording rule), eight two-line group labels overlapped at 132 mm (and in C), key clipped.
## FigS4 — coder iteration 2 — 17:44
- Group named "*Mesocestoides corti* group"; W2 × 140 mm (W15 does not fit the labels at 8 pt); class headings "OAF" and "generic FnIII, held out" under the sub-labels; key sub-figure taller. C still overlapped ("generic FnIII" / "*Mesocestoides corti* group").
## FigS4 — coder iteration 3 — 17:44
- C wider (B:C 1:1.6) with extra spacing before the *M. corti* group; brackets raised. Look (colour and greyscale): A thresholds labelled at the line ends, band labelled "undecided" lower left clear of points, candidates inside the band; B equal axes 0.5–0.9 with dotted diagonal; C confident/all above each set, threshold labelled. Candidate IDs not drawn (≤ 6 annotations per panel with three threshold/band labels): IDs and order in the legend. Lint 0, validator 13/13 PASS (final).

## Fig5 + FigS14 — coder iteration (lead review fixes) — 17:48
- Fig5 C: row label "OAF loci without a gene model" (three lines with n); legend wording changed to match.
- Fig5 B: "RNA-seq 0 of 0 / 0 of 59" replaced by "no RNA-seq read spans the join" (counts in the legend and the data table); c02710 scale bar moved to the right end of its column; L060 block centred vertically against the stacked left blocks.
- Fig5 A: nested labels moved inside the outer arc and lowered by 1 pt ("440"). Full clearance from the 4,008 arc would need all three arc rows about 6 pt higher (+7 mm, page over 180 mm): not done, as the lead allowed.
- FigS14 A: counts inside the large TsM_001033600 arc moved inward until clear of both curves (new gm.clear_nested; raises an outer arc only when moving cannot clear it). FigS14 B: "not assessed" key drawn directly under the table.
- Look: no overlaps; Fig5 180 mm, FigS14 215 mm; validator all PASS; both DRAFT (freeze rule only).

## FigS11 — coder iteration 1 — 18:22
- Strict lint refused: "allele balance" (forbidden word "allele"), B row labels within 0.5 mm of the page edge, rotated B column heads off the canvas, two "S167S (x)" column labels touching.
## FigS11 — coder iteration 2 — 18:22
- Key words "read fraction 0.2–0.8"; second variant base at one codon marked with a prime; preview: A key handles cut at the left page edge, B two-line row labels overlapping at 6.5-mm rows, B heads overlapping.
## FigS11 — coder iteration 3 — 18:22
- Layout changed: A full width with its key at the right; B and C share one column of one-line library labels (rows aligned); one seq_blue colour bar for B and C beside B. Table S14 equality check fixed (integer site counts). Table S13 check exposed n = reference + variant reads in the figure vs all reads covering the site in Table S13: the figure now uses all reads covering the site (dp_q0); 1,668 cells equal to Table S13.
## FigS11 — coder iteration 4 — 18:22
- B cells 17 mm wide (heads clear); A y range to the data (two decades of empty axis removed); A y title on two lines (touched the panel letter). Look: no overlaps, letters aligned at the page margin, C cell states distinct in greyscale (colour, open circle, grey with dot, hatch). Strict lint and validator PASS; re-rendered after the read team rewrote variants_family_loci (18:18). Status: PENDING strict (report gate), DRAFT with FIG_DRAFT=1.
## FigS12 — coder iteration 1 — 18:22
- Lint: "T. solium" roman in two key entries; B right column squeezed (units-per-read plot 10 mm tall, list headings off the canvas, counts overlapping).
## FigS12 — coder iteration 2 — 18:22
- Key species italic; B split 0.8 : 1.2 (read block : counts); list labels shortened; headings right-aligned bold; preview: list rows at 2.8 mm overlapping.
## FigS12 — coder iteration 3 — 18:22
- The four gap-edge rows merged into one row per gap (spanning count of either edge; per-edge counts and reads ending near the edge in the data table); B taller (101 mm); the two lists on their own scales (J typing 0–150, spanning reads 0–13) with integer ticks; J wording identical in key and rows.
## FigS12 — coder iteration 4 — 18:22
- Units-per-read y range raised (top open marker was clipped). Look: A rows on one kb scale, orange only on gene models, gap marks and contig ends readable; B reads block and counts aligned at top; C rows 3.6 mm, reference line labelled at its end. Strict lint and validator PASS. Status: PENDING strict (report gate), DRAFT with FIG_DRAFT=1 (also freeze1 != freeze2 through family_loci_membership).

## FigS5 — coder iteration 1 — 18:29
- Constrained layout with three sub-figures squeezed the tree axes to zero width (strips and names outside the axes); rotated genus headings overlapped (1.5-mm cell pitch); key wider than the page.
## FigS5 — coder iteration 2 — 18:29
- Columns placed by hand (three tree axes of equal width, one x scale; strips 17 mm; names column 41 mm beside column 1); genus cells at 3.3-mm pitch; type names moved from the wedges to the names column. Look: comb readable; "45W type" of the last 45W pair touched the two-line label of the single 45W units; S105 slot made the 18K block gappy; key at the bottom left 30 mm of empty names column.
## FigS5 — coder iteration 3 — 18:29
- Space for labels of single units added before/after the units themselves (new tuple form of tip_slot_mm); clade strip cells capped at one line (cell_mm) so a padded slot does not enlarge its cell; key moved into the empty lower part of the names column; scale bar 1 substitution per site (0.5 was 2 mm). Look: no overlap, letters none (single panel), headings clear, 155 mm. Strict lint 0, validator PASS (FINAL).
## FigS6 — coder iteration 1 — 18:29
- Three panels (SG001, SG023, SG129) at W2 x 175: lint refused "scaffold_03" (snake_case); "no candidate in N kb" overlapped the scale-bar label (B, C); label column width differed per panel (sub-figures), so letters and tracks were not aligned.
## FigS6 — coder iteration 2 — 18:29
- Echinococcus scaffolds printed "scaffold 03"; scale bar moved to the right end; one column of axes (aligned label column), letters set to one left edge; 170 mm. Look: links under the marks, reversed rows marked, evidence column at the right, headings as Fig 2D. Strict lint 0, validator PASS (DRAFT: freeze1).
## FigS7 — coder iteration 1 — 18:29
- W15 x 120: name "TSO45-4 (edge model)" centred over its locus also stood over the hatched ORF fragment next to it; no species on the figure.
## FigS7 — coder iteration 2 — 18:29
- Edge-model name starts at its locus; block headings "T. solium contigs carrying ...". Look: three blocks on one kb scale (short TSOL18/TSOL16 contigs visible), arrows by strand, contig ends marked, lengths printed, no overlap. Strict lint 0, validator PASS (DRAFT: freeze1).
## FigS6 — coder iteration 3 (lead ruling: all figure-G groups) — 18:35
- Added panels D–G (SG133 To18 array; SG138–SG140 16K arrays; SG014/SG015 EG95 loci; SG078), rows only for assemblies carrying an array of the group; row pitch 5 mm; one-line headings (named-type content, IDs, sharing as the data say it, ≤ 12 words); T. solium rows labelled by assembly accession only (contigs in the legend) so that no label needs two lines; evidence column headed once "evidence (anchor genes)", "projection only" for projection rows. First try at 13.5 mm per panel overhead gave 225 mm (refused); 11 mm gives 205 mm.
- Look: seven panels readable at 8 pt, no overlap, scale bars at the right, letters aligned; A–C take about 126 mm (lead asked 110–120: the 5-mm pitch with 6 rows plus heading and scale bar does not go lower without crowding the interval labels). Strict lint 0, validator PASS (DRAFT: freeze1).
## FigS7 — coder iteration 3 — 18:35
- Arrows of loci that are not canonical small antigens: light tint of the type colour, outlined in the type colour, n700 hairline hatch (the hatch on the full colour was invisible on 2-mm arrows); key swatch matches. Look: the four ORF fragments now stand out; nothing else changed.

## FigS17 — coder iteration 1 — 2026-12-12 18:40
- Gridspec layout (as Fig 6C) gave unequal cells: E. multilocularis cells wider, E. granulosus rows shorter than T. multiceps; large empty bands between blocks.
- Changed: manual mm layout (layout engine off, as Fig 5 / S5 / S14); every block placed with cells of exactly 1.1 x 3.6 mm (CELL_C of Fig 6C); key moved below the blocks in three columns.

## FigS17 — coder iteration 2 — 2026-12-12 18:45
- Lint: the label 'metacestode, 4 weeks in vivo (excluded run)' within 0.5 mm of the left page edge.
- Changed: cells start at 59 mm instead of 57.5 mm. Equal cells confirmed in all four blocks; T. multiceps wrapped into two rows (OAF and mixed, 75 gene models; oncA-like, 78) sharing one colour scale.
- Still open: 11 mm reserved above the E. multilocularis block for the single EM95 head is too much (reduced to 9 mm).
## FigS19 — coder iteration 1 — 18:49
- 2x2 grid with constrained layout: the in-layout key and the long row headings squeezed the three dot panels to about 12 mm; key text left the canvas.
## FigS19 — coder iteration 2 — 18:49
- Layout engine off, axes placed in mm (label columns measured, every data axes 36 mm on one log scale); key in the empty fourth cell; headings start right of the panel letter. Look: B bottom row labels came out bold (new ticks copied the first tick's weight); focal points of the "further units" rows overlapped at 50/55.
## FigS19 — coder iteration 3 — 18:49
- Tick weights set for every tick; jitter 0.25. Look (colour and grey preview): OAF rows found at once (blue, bold "(OAF)" label), open/filled and diamond readable in grey, IQR bar with median under each panel, n at the right, no overlap. Strict lint 0, validator PASS (DRAFT).
## FigS20 — coder iteration 1 — 18:49
- Turned layout (168 genes as columns in census-order family blocks, stage rows by study). Study headings "<author> et al. <year>, <quantity>" left the canvas; letter C sat on a stage label (letters followed each panel's label width).
## FigS20 — coder iteration 2 — 18:49
- Headings shortened to author and year (quantity in the key); letters anchored on 1-mm empty axes at the page margin (one left edge); colour-bar tick 1 dropped (crowded 0); colour bars spaced 12.5 mm (labels touched the next bar); height 160 -> 140 mm. Look: 45-degree block headings fanned with leaders, no overlap; withheld OAF TPM block hatched; egg strip on the evidence ramp with hatched single-exon cells; greyscale preview readable. Strict lint 0, validator PASS (DRAFT).

## FigS17 — coder iteration 3 — 2026-12-12 18:55
- Checked: equal 1.1 x 3.6 mm cells in all four blocks; stage labels word-exact; n = k beside every row; E. multilocularis excluded run hatched, n = 0; EM95 and EG95_1/4/5/6 heads clear of each other; key outside the data; greyscale preview readable (strip colours carried by bracket labels and key).
- Changed: space above the E. multilocularis block 11 -> 9 mm. Validator: all checks PASS (170 x 150 mm).
- Not satisfied: the second T. multiceps row (oncA-like) has no colour bar of its own (one bar per species, beside the upper row; stated in the legend).

## FigS18 — coder iteration 1 — 2026-12-12 18:50
- Lint: 'adhesion molecules' and 'adhesins' (function-word rule) in three Pfam family names; 'per 10,000 genes' refused ('000 genes'); turned gene-set heads and group names off the canvas.
- Changed: those rows named by their defining domain / route (ICAM N-terminal domain proteins; Bacterial fimbrial, TAA, MSCRAMM, FadA domains; CAM proteins (by name)); colour-bar title 'Per 10,000 annotated gene models'.

## FigS18 — coder iteration 2 — 2026-12-12 18:55
- Heads turned to the right needed about 20 mm right of the last column, taken from the family labels.
- Changed: heads end at their column and rise to the left (rotation -45, into the empty top of the label column); label column 69 mm; group space 27 -> 36 mm for the turned 'trematodes and monogeneans'; colour bar moved under the label column beside the turned group names.

## FigS18 — coder iteration 3 — 2026-12-12 19:00
- 'Von Willebrand' capitalised by the label rule; dots at 100 % sat on the guide line; '0 = not detected' touched the colour-bar title; 8 mm empty at the bottom.
- Changed: 'von Willebrand' kept; completeness axis -8 to 108 %; key entries spaced; group space 33 mm (figure 210 mm). Greyscale preview: printed counts carry every value. Validator: all checks PASS.

## LEAD reviews after the host restart (2026-12-12, 18:30–19:00); every PNG opened by the lead
- **Fig4 — review 2 (test draft; strict PENDING)**: range bars without GA IIx, GA IIx as its own flagged mark, new library shapes, C/D aligned: passed as draft. Panel B still on the earlier locus list (code test only).
- **Fig5 — review 2 (draft)**: wording fixes in B and C done; passed as DRAFT.
- **Fig6 — review 3 (draft, 210 mm)**: panel A now calm (label column, compact composition strip); passed as DRAFT.
- **FigS1 (final)**: passed. Minor: leaf labels in B use short type names ("18K", "45W d1"): acceptable (unit types).
- **FigS3 (final)**: passed. **FigS4 (final)**: passed.
- **FigS5 (final, 170 × 155 mm)**: an honest comb in three columns (72 stable groups, 132 single units); 18K group bracketed as "not stable" with its run support; passed. Open for the visual review: more than six name labels in column 1.
- **FigS6 — review 1 (draft)**: only three of the planned groups drawn. Ruling: content is not cut; all groups of the old figure are drawn (seven panels, 205 mm), recorded as deviation from the three-panel cap. **Review 2**: seven panels readable, evidence column defined; passed as DRAFT.
- **FigS7 (draft)**: passed; ORF-fragment arrows now tinted with visible hatch.
- **FigS9 (test draft; strict PENDING)**: NOT passed: range bars span the five interpretable libraries incl. GA IIx — must follow amendment 6.4 (range without GA IIx, named in the key).
- **FigS11 (draft; strict PENDING)**: A and B clear; C dense (52 sites × 9 libraries as cells with three states) but readable; passed as draft. Open: white space right of B; 45° site labels dense.
- **FigS12 (draft; strict PENDING, 215 mm)**: passed as draft. Open: enzyme names not in the usual partial italics.
- **FigS13 (test draft; strict PENDING on the control verdict)**: readable; "2.5–97.5 %" needs the style's unspaced per-cent.
- **FigS17 (draft)**: same grammar as Fig 6C, T. multiceps wrapped in two blocks; passed as DRAFT.
- **FigS18 (draft, 210 mm)**: printed counts on a log colour scale per 10,000 gene models; passed as DRAFT. Minor: "Complete BUSCO (%)" vs "completeness (%)" in Fig 2 — unify.
- **FigS19 (draft)**: passed with one fix: node prefix "N7." must not be printed (consistency rules).
- **FigS20 (draft)**: readable; bottom third is mostly empty key area — trim the height; the OAF block is mostly hatched (honest; TPM not shown for unreliable models).

## Lead's minor review fixes (legend/README editor, 2026-12-12 evening); PNG opened after each render, validator 13/13 PASS each
- FigS19 (draft): row labels of C without the node prefix ("HOG0000869", was "N7.HOG0000869"); full identifier kept in the data column `unit`; no other change.
- FigS18 (draft): completeness row label "completeness (%)" as Fig 2C (was "Complete BUSCO (%)"); data table unchanged.
- FigS20 (draft): keys and the three colour bars in one row under the panels (egg classes | cell states, hatch label on two lines | B, C, D bars of 19 mm side by side); height 140 -> 120 mm (115 mm clips the egg-class key); manifest row updated.
- FigS12 (draft): enzyme names of C as *Nhe*I, *Xmn*I, *Bsp*HI ... (mathtext italic for the first three letters, 8 pt, lint clean); data table keeps the plain names.
- FigS1 (final): leaf labels of B "18K type", "16K type", "EG95 type", "oncB type" (unit labels "45W d1" ... unchanged); no overlap.
- FigS3 (final): A row labels "18K type", "16K type", "45W d1", "45W d2 and Tso31 type", "EG95 and oncB types" (as the C headings); the longer labels squeezed A to zero width under the old headings, so the control heading is on two lines ("oncA-like group left out / (control)"); A axes narrower (about 30 mm), nothing overlaps.

## Fig4 / FigS9 / FigS10 / FigS13 + Table 2, S11, S15 — read team's S1-18 / S1-03 / S1-07 deliveries (18:38) — 19:25
- Inputs used: family_dosage.tsv, r2_family_dosage_classes, r2_family_loci_depth(_summary), r2_kmer_copy_number_loci, r2_collapsed_composition (all 18:38, after the 17:45-17:54 window); none of the 17:41-17:54 files. r2_kmer_spectrum_histo (18:22) holds only the assembly spectrum: k-mer spectrum still pending.
- Fig4B on the frozen list via derive/fig4b_dosage_ecdf.py (set sizes 88 / 5 / 38 / 1,131 / 12,299 asserted against the team's classes and fm.loader). First render: key label ran off the page -> "Other genes" / "Large-orthogroup genes" (family exclusion in the legend). Looked at the PNG: no overlaps; Fig 4 = Table 2 (37 values + 8 joint estimates asserted).
- FigS9 on 126 frozen loci with k-mer open marks: key too wide -> two-line range entry; k-mer marks reduced (3.5 pt) so depth marks stay visible; L088 (0 in four libraries) and L013 k-mers (0) at the separate 0 position. 1,008 values asserted equal to Table S11.
- FigS10: panel E (collapsed sequence by class, two small multiples) added; axis title too long at the page edge -> shortened; height 150 -> 205 mm (manifest row updated). Validator 13/13 for Fig4, S9, S10, S13 (draft).

## GraphicalAbstract — coder iteration 1 — 19:30
- New extras product: Fig 1A schematic alone, 170 x 55 mm (closest legal size to 3.07 : 1) + 920 x 300 px PNG, drawn by
  fig1_design.draw_concept from fig1_concept_spec (no change to fig1_design.py was needed: the function already takes
  any axes). Strict lint 0 findings; figstyle.validate on figures/graphical_abstract/ with extras.tsv: 12 checks PASS,
  'names' FAIL by design (journal file-name rule Fig<n>.<ext>; not counted for extras).
- Look at 170 mm: same drawing as Fig 1A, more vertical air (55 vs 36 mm). Look at 920 px: 8-pt text ~15 px line
  height, readable on screen but small; 0.35-pt hairlines (dotted guides, n x reference line) fall below 1 px and fade.
  Text not enlarged (style); the 920 x 300 px size is from an unverified copy of the journal guidelines.
- Fig 1 re-rendered (FIG_DRAFT=1, report gate reads_locus): PNG pixel-identical to the previous draft.

## GraphicalAbstract — LEAD review 1 — 2026-12-12 19:29 (final, 170 × 55 mm; extra product in figures/graphical_abstract/)
- Same drawing code and specification table as Fig 1A; no panel letter; "schematic, not data" kept; no number printed. Passed.
- At 920 × 300 px the 8-pt text is about 15 px high (readable, small) and the 0.35-pt guides fall below one pixel. Not enlarged: the pixel size comes from an unverified copy of the journal's guidelines and must be checked before submission.

## FigS12 — coder iteration 5 (read-team deliveries 20:50–20:54) — 22:10
- Panel A switched to the regenerated architecture table (segment types, orientation, read support) plus unit-probe hits for the contigs it does not describe; its 21 T. multiceps segments asserted equal to the team's figure-data track. Changes on the figure: T. multiceps arm 2 (J and five units) drawn light grey with light-orange gene models ("assembled, not supported by reads"); J segments drawn (dotted); flank homologs now arrows with orientation (T. saginata and T. asiatica colinear with the unit; T. multiceps outer copy inverted, inner copy direct); the outer T. multiceps segment without T. solium homology included in the window. B: J labels reworded to the reconciled structure ("outer J sequence", "inner J, sequence assembled after arm 1 / at arm 2"); arm-2 intervals labelled "assembled arm 2 (not read-supported)". Keys reduced to three columns (four left the canvas). Look: no overlaps; strict lint and validator PASS (13/13); strict status PENDING (report gate).

## Fig3 — coder iteration 6 (read-team reconciliation, 20:50–20:54 deliveries) — 22:14
- Checked D/E against r2_fig_xsp_18K_locus_alignment.tsv and r2_xsp_18K_architecture_comparison.tsv (20:53) and the headlines r2_xspecies_reconcile_thyd_headlines.md (20:54).
- Unchanged: the 13 alignment segments of D (same coordinates as r2_xsp_18K_dotplot_segments 14:52; identities now 4 decimals). Panels A, B, C and their legend numbers (HT 5.29 [3.64–8.01], EF 1.91 [1.18–3.18], INV_4610 0.96 [0.51–1.78]; partial ends 4,611 / 5,062; ~326-bp spacer; M4 "compatible, not resolved").
- Changed in E: segments, names and support now come from the team's figure data; arm 2 is drawn light grey and labelled in the team's words. Spanning reads are one count per junction from the architecture table (MAPQ ≥ 20; all-MAPQ counts in the data table). The J counts sit where the team places the reads: the 55 reads with the arm-2-assembled sequence are at the inner J after the direct units. Styles match Fig S12A (J dotted, flank homolog hatched, partial units white, unsupported n100/n500).
- Changed in D: window = the team's alignment window 18.150–18.270 Mb; x strips show both flank homologs; equal scales 1.167 / 1.188 mm per kb.
- Panel-E condition now reads the current headlines (section 2 must state the read-supported structure and the words "assembled, not supported by reads") and the architecture table (long-read rows) plus the J typing rows.
- Legend D/E rewritten ("assembly duplication" and "about six units" removed; team's words quoted; no copy number; inverted arrangements "not shown to be homologous"). Validator 13/13 PASS. Height 210 mm; depth rows 10.4 mm.

## Fig3 — coder iteration 7 (lead review 3) — 22:16
- D: the inverted matches of the second arm are labelled "arm 2 as assembled" (was "inverted"); their x strip is drawn in the light grey of panel E / Fig S12A (n100, n500 edge); "direct" now marks the read-supported units only. Legend D updated.
- E: the inner-J note now reads "55 reads carry the J sequence assembled at arm 2;" / "0 carry the one assembled here" (two text elements, ≤ 12 words each), centred under the inner J; E rows re-spaced (panel E needs 22.9 mm; 24.6 mm given).
- Registry: no script loads tmul_longread_headlines any more; its not_before is set to 20:54 (state STALE) with the note "superseded by xsp_reconcile_headlines". Table S15 and Fig S13 contain neither "5.6–5.8" nor "assembly duplication" (no change made).
- Look: no overlap, D scales 1.167 / 1.191 mm per kb, 210 mm. Validator 13/13 PASS.

## LEAD reviews after the read team's 20:50–20:54 deliveries (2026-12-12, 22:05–22:25)
- The lead's poll watched only for the team report, a new freeze and new key numbers; the cross-species reconciliation tables of 20:53 were noticed at 22:05. Fig S12 and Fig 3 D/E had been drawn from the 14:5x tables, which the new files correct (T. saginata flank colinear, not inverted; second arm of the T. multiceps array "assembled, not supported by reads").
- **FigS12 — review 2 (draft; strict PENDING)**: panel A from the regenerated architecture table; arm 2 light grey and keyed "assembled, not supported by reads"; flank homologs with orientation; legend in the team's current words. Passed as draft.
- **Fig3 — review 3 (draft, 210 mm; strict PENDING)**: NOT passed at first: the 55 reads typed to the J sequence assembled at arm 2 were printed under the arm-2 box and read as support for an arm the reads do not support; panel D labelled that block "inverted" as if established. Fixed: counts sit where the team places the reads, arm 2 light grey and labelled "arm 2 as assembled, not supported by reads" in D and E, one read count per junction; legend no longer says "assembly duplication" or "about six units". Passed as draft.
- Registry: `tmul_longread_headlines` (14:53) flagged stale (`not_before` 20:54), superseded by `xsp_reconcile_headlines`.

## TableS15 / Fig4 / FigS13 — read team's reconciliation (20:50–20:54) — 21:20
- Table S15 part B: the 14:52 PacBio positive-control row (7.81, 6.67–10.88) replaced by the reconciliation (r2_tmul_array_reconciliation, 20:53): all unit-like copies PacBio 8.15 (6.85–11.12), Illumina 8.85 (6.52–13.21) with each technology's single-copy null; array units long-read depth 5.3–6.0 (four definitions), k-mers 5.8–7.8 (three), reconciled 5.3–7.8 (eight) — asserted equal to the team's reconciled range and to the Fig S12 legend. Footnote: residual ("it is not explained further"), second arm "assembled, not supported by reads"; the 17:06 "6-8 vs 10-13" wording removed. Part A prints no flank orientation (nothing changed by the regenerated architecture table). First render refused by the wording check ("-specific", "allele" inside the team's sentence) -> paraphrased around a shorter quote.
- Fig 4E / Fig S13 gate: reader switched from xsp_copy_number_verdict (17:06, now not_before 20:54) to xsp_reconcile_headlines (20:54); the new file has no positive-control verdict line -> E omitted, S13 PENDING (strict) as before. Build both modes (--only TableS15,Fig4,FigS13): strict PENDING (report gate), draft DRAFT; validator 13/13 Fig4, FigS13; PNG content unchanged.

## Fig3 (unit_species) — coder iteration 1 — WP-3, 06:56
- Preview: A key collided with the B letter; C tags 'arm-2 sequence' / 'sequence assembled here' overlapped; D y title off the page; E/F data 12 mm wide, heads ran off the page and into the F letter; D direct label on a marker; gap mask drawn as a raw square marker (lint 4).
- Changed: scale bar onto the empty right end of row 1; arm-2 key entries replaced by a direct label over the LG5 arm; two-line tags; D moved right; E/F values printed at the dot (data 20 mm); heads right-aligned; gap mask as a patch.
## Fig3 — coder iteration 2
- Strict lint clean. Seen: B x axis without title; E tick 150 beyond the shortened spine; grey arm-2 dots in F were an unkeyed encoding.
- Changed: B axis title; ticks 0/100 and 0/10 with the spine to the last tick; F dots all ink.
## Fig3 — coder iteration 3
- Validator: 'numbers' FAIL (STALE NUMBER 5363 vs '5,363': figstyle.numbers.stale cannot compare a comma-formatted raw cell); unit lengths now from the plotted data (as the brief asks), keys cross-checked without recording. 14/14 PASS.
## Fig3 — coder iteration 4
- B letter 1.5 mm under the A key: gap +1 mm. Grey preview checked (classes by shape/fill). 2x crops in figures/review/recheck/Fig3_{A-033,A-035,A-078,A-079,S-041}.png looked at; no text on lines or fills. Strict FINAL, validator 14/14 PASS. 170 x 175 mm.
## FigS4 (s_longread) — coder iteration 1 — WP-3, 06:56
- Read stack at full width (55 reads at 1.55 mm), key below; digest with a key at the right. Strict lint clean.
## FigS4 — coder iteration 2
- The no-site mark stood at the unit length although it means 'longer than the plot': moved to the right end of the axis with the direct label 'uncut: one fragment of all units'; key entry dropped. Enzyme total added to the data. Strict FINAL, validator 14/14 PASS. 170 x 175 mm.
## Fig2 (locus) — coder iteration 1 — WP-2, 06:50
- Constrained layout counted the junction texts drawn below the C row as decorations and shrank every row (depth rows 4.2 mm); GC ticks overlapped; D status labels overlapped; two key handles ('contig end', '//') showed marks not drawn as markers.
- Changed: C artists out of the layout; contig ends and break marks drawn as the key's markers.
## Fig2 — coder iteration 2
- Depth rows 6.8 mm: the engine pads every axes by 1.3 mm on both sides (~4.6 mm between 12-mm rows), which 5 rows + GC + genes + junctions cannot afford.
- Changed: one constrained pass for widths and margins, then the B/C rows and D stacked with explicit mm gaps (12-mm depth rows, 0.8-mm gaps, y range 0-10 so tick labels 0 and 8 of neighbouring rows clear), layout frozen; one-line flank bracket label; one-line stub labels.
## Fig2 — coder iteration 3
- Lint: C heading on the B tick labels; A rows 3.0 mm apart (< 3.6); bracket label 1 pt from its line (raster). Content needs ~5 mm more than 175.
- Changed: 180 mm (main limit; DEVIATIONS); A 22 mm, D 31 mm; heading band 9.6 mm; bracket label lifted 1 pt.
## Fig2 — coder iteration 4
- Strict lint clean, 12.0-mm depth rows. Seen: outer inverted value crowded against the unit-to-flank line.
- Changed: outer inverted value centred between that line and the spacer stub (>= 1 mm each side).
## Fig2 — coder iteration 5 (2x crops)
- Fig2_A-031 crop: underscore of 'contig_05397' touched the digit below (one text artist; the lint cannot see it). D key: partial unit end, spacer and continuing contig were three identical white swatches.
- Changed: contig-end label as one text per line, pairs separated; spacer dotted, continuing contig light grey (figure and key).
## Fig2 — coder iteration 6
- Crops A-030, A-031, A-034, S-014, S-015, S-034, A-036, S-040 looked at (figures/review/recheck/Fig2_*.png): no text on lines or fills, no collisions; labels outside the depth rows; single-copy line over the fill. Strict FINAL, validator 14/14 PASS. 170 x 180 mm.
## FigS1 (s_contigs) — coder iteration 1 — WP-2
- Column names over the WBPS19 row collided (Tso31 / Tso31-like; TSO45-4-type / TSO45-like); 'TSO45-like' refused by the wording rule; panel A rows 3.3 mm apart; TSOL16A name on the head.
- Changed: names only where two types share the teal colour; the GCA_001870725.1-only 45W locus named by its type under its glyph; A without names (one locus per contig).
## FigS1 — coder iteration 2
- '45W type' met the contig-length labels: lengths moved to one column right of the axes. Descriptive labels (TSO45-type, TSO45-4-type) roman.
## FigS1 — coder iteration 3
- Data-table warning on the locus-map label 'TSO45-like' (not printed): names from the member table only. Strict FINAL, validator 14/14 PASS, no warning. Crop FigS1_A-067.png looked at. 132 x 85 mm.
## FigS2 (s_depth_other_loci) — coder iteration 1 — WP-2
- Same stacking as Fig2 (12-mm rows, 1.5-mm gaps, ticks 0-6); letter A on the contig head (cannot rise at the page top).
- Changed: contig heads 10 pt right of the axes edge, on the letter's line.
## FigS2 — coder iteration 2
- Strict FINAL, validator 14/14 PASS; crop FigS2_A-068.png: exon-intron glyphs, labels right of each glyph except the last of the row. 170 x 200 mm.

## Fig4 (copy_number) — WP-4 coder iterations 1–8 — 2026-12-13 07:00–07:40
- 1: first full layout (5 panels, 175 mm): B-C axes squeezed to ~1 mm by constrained layout (k/n texts and row labels in layout); category labels of A touched; D y title longer than the axes pushed D to 28 mm; statement clipped at the right; E x title not a registered copy-axis wording.
- 2–3: row 2 built at fixed millimetre widths (labels 42, B 21 + k/n 27, C 20 + 10, 20 + 10, synonymous 17); texts out of layout; leaders in data coordinates (the point-offset leaders drifted after the layout pass and touched 'GA IIx'); lower-case category labels; 'Tso31-like' inside mathtext (capitals-lint false positive, reported).
- 4–5: D x axis as class bounds (0.5 … 5, horizontal); D y title on two lines; heights: 175 mm leaves A 41.3 mm, rows 4.4 mm, D 32 mm -> 180 mm (A 42.2, rows 4.67, D 35.8, E 29.4 mm).
- 6–8: library key line in the A key ('shape and colour: library, named in B'); statement line spacing tightened; C spanning texts moved clear of the B k/n column. Strict lint 0 findings; validator 14/14 PASS; strict status FINAL.
## FigS9 (s_read_variants) — WP-4 coder iterations 1–4 — 07:40–08:00
- 1: two-line 45-degree heads at 5.6 mm overlapped (two lines need > pitch x 0.707) -> one-line registry labels; right label column too narrow for 'non-coding, 404'; key on the data area; colour bar clipped at the page edge.
- 2–4: pitch 5.2 mm, right label column 21 mm, colour bar right of A below the head band (title shortened), key at the bottom, bracket clear of its head. 185 mm (the head band needs 38 mm). Lint 0, validator PASS, FINAL.
## FigS10 (s_xsp_copy_number) — WP-4 coder iterations 1–3 — 08:00–08:15
- 1: per-locus check failed on 1.295 vs 1.29 (rounding) -> tolerance; assembled-loci counts not in the data -> column added; 'Read copies per assembled copy' refused by the copy-axis lint -> registered as COPY_AXES['ratio'] (additive figstyle edit, reported); open 2.4-pt key square -> nominal sizes.
- 2–3: filled 3-pt points so the outliers of the boxes are 3 pt (A-080). Lint 0, validator PASS, FINAL.
## Fig1 (design) — WP-1 coder iterations 1–7 — 2026-12-13
- 1: B key overflowed into C (one legend, long entries); bracket label 'assembled into WBPS19 (PRJNA170813) and GCA_001870725.1' left the page; letter C on A's junction label; labelled rows measured 3.5 mm at a 3.6-mm pitch -> two keys (cell states; groups) in sub-figures placed by full-figure grid ratios, compact handles; bracket wording 'assemblies …'; junction label left of its arc; A ends 4 mm above the row-2 letters.
- 2: species labels vanished (ticks re-set after labelling) -> order fixed; group key 4 mm too wide -> spacing reduced.
- 3: baseline-aligned names measured 3.3 mm (descenders move the label boxes) -> default alignment and a 3.72-mm pitch in B and C (lint clean; 180 mm figure).
- 4–5: A assembly, depth and reads widened to the genome width (row heads 2 mm from the drawing); more flank reads.
- 6–7: n200 guides from the value column to the dot columns in C; 'Genomic libraries' lowered 0.6 mm away from B's last rotated head. Lint 0, validator 14/14 PASS, FINAL. Greyscale preview read: strip greys, library shapes and bars distinguishable.
## GraphicalAbstract (graphical_abstract) — WP-1 coder iterations 1–3 — 2026-12-13
- 1: left heads and the junction label within 1 mm of the page edge; Y69 label touching the depth axis -> schematic moved 4 mm right, junction label on two lines, site row 4.2 mm.
- 2: gap above the statement; head mixed weights -> rows re-spaced, gene name bold italic.
- 3: data-wording warning ('allele' in a plotted-data value) -> estimates named in words. Lint 0; validator PASS except 'names' (journal file names; not counted for extras by build.py). 920 x 300 and 1,328 x 531 px renderings opened.

## Fig5 (family) — WP-6 coder iterations 1–5 — 2026-12-13T07:57
- 1: A key and note line ran off the page and over the held-out lines; C labels left of the page; scale bars under the interval labels; '0' cells n500 (lint colour).
- 2: grid of fixed millimetres (A | B, C); bracket head over the count columns; note lines moved under the matrix; group key moved to the right column.
- 3: page height 180 mm (175 could not hold rows >= 3.8 mm, two keys and C); scale-bar label beside the bar; heads of C raised to clear the 18K label; letters anchored at the head bands.
- 4: rows 3.8 mm (lint measured 3.5 mm at 3.68 for mathtext labels); genome-search entries and the strip groups in one key ('Taenia; other Taeniidae' share ink: one entry).
- 5: strict lint 0 errors 0 warnings; FINAL; validator 14/14 PASS. Crops: figures/review/recheck/Fig5_*.png (A-024, A-026 to A-029, S-017 to S-019).

## FigS11 (s_boundary) — WP-6 coder iterations 1–4 — 2026-12-13T07:57
- 1: step lookup took the step below a grid point (assert against the module series failed): steps drawn 'pre' (a threshold holds every unit with join level >= t).
- 2: key three columns too wide; factorised key (style / set / numbered join levels) in two columns.
- 3: B data area 26 mm: key under B, B left of C, 170 mm high; C bit axis 70 mm.
- 4: strict 0/0; FINAL; validator PASS.

## FigS12 (s_boundary_grid) — WP-6 coder iterations 1–2 — 2026-12-13T07:57
- 1: one heading past the page edge; zero values sat on the x axis. 2: heading in two lines; x axis offset 4 pt. Strict 0/0; FINAL; PASS.

## FigS13 (s_embedding) — WP-6 coder iterations 1–2 — 2026-12-13T07:57
- 1: equal aspect by data limits left empty margins; 2: square axes, key at the right from copies of the plotted artists. Strict 0/0; FINAL; PASS.

## FigS14 (s_structure) — WP-6 coder iterations 1–3 — 2026-12-13T07:57
- 1: key above the panels (key-position), key mark of context units not drawn (n = 50 is a box); 2: key below, box entry; one marker size 3.5 pt, open markers one width apart, medians behind. Strict 0/0; FINAL; PASS.

## FigS16 (s_recall) — WP-6 coder iterations 1–4 — 2026-12-13T07:57
- 1: constrained layout collapsed (long registry labels, bound text); 2: three rows; A rows 2.1 mm apart; 3: one-line rate-basis labels as a label column, keys two columns; 4: 210 mm, band label above the first point. Strict 0/0; FINAL; PASS.

## Fig6 (gene_models) — WP-8 coder iterations 1–8 — 2026-12-13T08:05
- 1: content 205 mm of 175; B on three heights again (heads collide), nested "440" set under the baseline and arcs on B exons; rival-only zero brackets of the GenBank introns 3–5 drawn off the window (two stray "0"s).
- 2: B restricted to the selected models' introns + supported junctions (>= 2 unique fragments in one library); heads two lines, no strand words; chevrons of reversed contigs pointed 3'->5' (fixed: every window reads 5'->3').
- 3–4: nested "0" brackets and the inner "440" moved beside the outer arc's foot with a 0.35-pt leader: cyst rows drop from 10.7 to 6.5 mm (A 59 -> 51 mm); inset widened label column (acceptor labels left of the window).
- 5–6: C key did not fit: evidence classes as a key table (tiles | of the 42 OAF models) right of rows 2–3, marks key in the free corner above row 1; two-line row labels.
- 7: clipped key swatches (outline square, scale bar) drawn with clip_on=False; 3'-UTR label moved off the WBPS19 exon.
- 8: strict render FINAL, lint 0 findings, validator all PASS (collisions clean); content ends at 174.4 of 175 mm. Greyscale: five tile classes distinct (navy/mid/hatch/cross/light).

## FigS20 (s_other_gene_structures) — WP-8 coder iterations 1–3 — 2026-12-13T08:05
- 1: lone letter "A" on the head (single-panel figure: letter dropped); contig-end note on the rival exon.
- 2: leaders of nested counts in TsM_001033600 crossed the whole outer arc; now beside the NEARER foot (short leaders); 4-pt row gaps (content 118 of 125 mm).
- 3: FINAL, lint 0 findings, validator all PASS.

## FigS15 (s_stable_groups) — WP-7 coder iterations 1–4 — 2026-12-13T08:40
- 1: two halves did not fit (type column 17 mm, gutter −17 mm): type names on two lines only where the block has two rows ("OAF, / unnamed", "generic / FnIII"), right half's names column narrowed (single units, Homo sapiens).
- 2: lint: "type" head touched "oncB type" and EG95 two-line label collided with the oncB row; names drawn one text per row line (level with n and dots); dots 4 pt.
- 3: wording check read the axes as T. solium (head "T. solium" in the same axes) and refused "EG95 type": heads moved into thin head axes above each half (false positive reported).
- 4: FINAL (inputs not freeze-dependent), 170 × 195 mm, lint 0, validator PASS; 41 + 40 rows at 3.8 mm; 18K block with its run-count row.

## FigS17 (s_synteny_arrays) — WP-7 coder iterations 1–3 — 2026-12-13T08:50
- 1: evidence head (two lines) left the canvas; D type label "18K + unnamed" ran into the evidence column; the anchor-gene key handle was a box the figure does not draw.
- 2: one-line bold evidence head right-aligned; 27 mm reserved right of the longest D track; anchor key entry drawn as the 2.5-mm ink tick.
- 3: panel letters on one left edge; the minority 18K-type locus of C labelled above its row (below it, the label stood among the links); row pitch 4.5 mm; FINAL, 170 × 175 mm, lint 0, validator PASS.

## FigS18 (s_family_screen) — WP-7 coder iterations 1–3 — 2026-12-13T09:00
- 1: log ticks 5/20/50 refused: decades only. Rows labelled by screen rank; OAF unit with its table key (OG0000177, HOG0000869; allow-list rows added).
- 2: y title "Rank in the class" centred on the ranked rows only.
- 3: DRAFT (module-09 screen tables pre-date freeze 2), lint 0, validator PASS; key from the plotted rows (filled circle ×3 colours, open diamond, open circle).

## FigS19 (s_adhesion_census) — WP-7 coder iterations 1–4 — 2026-12-13T09:10
- 1: colour-bar title left the canvas; first block head crossed the group strip.
- 2: first block head on two lines in the label corner, colour bar above it (API position "empty corner of the label column").
- 3: gaps trimmed (block 4.2 mm, completeness 1.2 mm, key 8 mm): 185 mm (184.0 used); the 63-mm registry name of the bacterial adhesin family needs a two-line row.
- 4: DRAFT (census and panel counts pre-date freeze 2), lint 0, validator PASS; numerals white only on dark cells (text_on); 450 + 90 cells equal to ts_census / ts_host_panel.

## FigS5 (s_copy_number_named_oaf) — coder iteration 1–3 — 2026-12-13 08:00 (WP-5)
- 1: row pitch 3.72 mm at 205 mm (assert failed) → 210 mm; snake_case scaffold names refused → "scaffold N"; block n not in the data → `n_block`; median key handle '|' vs drawn line → median drawn as a '|' marker.
- 2: one-line reference labels reached past the axes and narrowed both data areas to ~33 mm → two-line labels; data areas ~40 mm; pitch 3.81 mm.
- 3: looked at the 2× crop of the top-left rows (recheck/FigS5_A-069.png): no touching labels, one mark of each kind per row, italic names, no locus IDs.

## FigS6 (s_copy_number_onca) — coder iteration 1–2 — 08:05 (WP-5)
- 1: pitch 3.67 mm at 190 mm → 195 mm (3.84 mm); key in two-line entries for 85 mm.
- 2: final look: rows legible, discordant shading, three mixed-gene loci labelled.

## FigS7 (s_family_dosage) — coder iteration 1–4 — 08:10 (WP-5)
- 1: overlap of the mixed-gene label with the oncA-like label; "median of three" note over the grey curve; labels not reserved by the layout.
- 2–3: labels stacked right of the axes by line-end order with leaders; mixed-gene label in the empty lower right with a leader from the circle at 1.6; note moved under the label column.
- 4: ticks 0.1 / 1 / 10; y ticks 0 / 0.25 / 0.5 / 0.75 / 1; lint clean.

## FigS3 (s_library_gc) — coder iteration 1–3 — 08:20 (WP-5)
- 1: hybrid axis title refused ("Fitted depth relative to…") → fixed wording; "too few to summarise" crossed the zero line → "too few"; third head overlapped the n header → two lines.
- 2: A/B bottoms misaligned by B's key → key attached to the row sub-figure at lower right; B x ticks integers.
- 3: crops A-071/A-075/A-073 checked.

## FigS8 (s_genome_collapse) — coder iteration 1–5 — 08:25 (WP-5)
- 1: Table 2 check failed on the material text "… other than GA IIx" → match the GA IIx row by genotype.
- 2: genome-size strip squeezed to ~10 mm by right-hand labels; "collapse threshold" and "collapsed" heads overlapped.
- 3–4: strip labels to the left with a bold "Genome size" head; threshold label in two lines; share column moved to x = 4.15; spectrum y ticks 0 and one 1-2-5 value.
- 5: key in two columns (three-column key reached the page margin); lint clean.

## FigS3, S5, S6, S7, S8 — final strict render — 08:36 (WP-5)
- Re-derived fig4b_dosage_ecdf and re-rendered all five after the regeneration pass (read-based steps finished 08:35); S5 rows of one gene model with two loci now "first / second locus" (duplicate label "TsM_000912200" before); validator 14/14 PASS each; crops in figures/review/recheck/.

## Fig7 (stage_tsol) - coder iterations 1-8 - 2026-12-13 (WP-9)
- 1: first render 180 mm; bracket heads 18K/16K/45W collided; bottom gene heads off the page; hexagon bar and C bar off the page; leaders through the x tick labels.
- 2-3: pitch 5.6 mm, fitted bracket heads; labels spread inside the axes height; (0,0) mark an open square (not the UTR ring); key texts shortened; B coincident egg points side by side.
- 4-5: C bar title moved above block 2; one-row study names on one line; cell dots without 'none' edge (validator alpha).
- 6-8: leader routing: equal heights left-most first, routed bottom-up, elbow search to the label column - no crossing leaders. Strict FINAL, validator PASS.
## Fig8 (stage_taeniids) - coder iterations 1-4
- n labels touched at 7 mm pitch -> 7.5 mm; species names collided -> E. granulosus one line lower; colour bar off the page -> ticks to 10,000 and bar left; 0.04 TPM printed '<0.1'. FINAL, PASS.
## FigS21 - iterations 1-3: bar in B's label, direct labels on lines and ticks -> line-end labels; log ticks 1, 10 only. FINAL, PASS.
## FigS22 - iterations 1-4: key handles did not match drawn marks; capitals; Wang leader through the Castaneda label -> one-line short labels; Sadlowski label on the spine -> two lines. FINAL, PASS.
## FigS23 - iterations 1-3: capitals lint on registered family names (module fix); n labels crowded -> 'libraries (n)' row; 185 mm. FINAL (adhesome master re-run 08:37), PASS.
## FigS24/FigS25 - iterations 1-4: excluded-run label off the page -> left 58.5 mm; Echinococcus heads collided -> 4-mm columns and tiered heads; protein names under the bracket heads with leaders; single-panel letters removed. FINAL, PASS.
## Fig7/FigS24/FigS25 - coder iteration 9 (WP-9)
- the tiered bracket-head fallback lifted '16K' (0.75-mm gap under a 0.8-mm threshold): threshold 0.5 mm; module 06 re-ran at 08:39-08:40, every WP-9 product re-derived and re-rendered: 7 x FINAL, validator 14/14 PASS each.

## Fig1 — QA editor pass — 09:07
- Found: nested assembly brackets of C needed the legend ("assemblies …" did not say which way the link runs); depth column head capitalised while the other column heads are lower case; B's key shows two identical ink swatches for *Taenia* and other Taeniidae (figstyle `semantics._GROUP_COLOURS`: both INK — module fault, reported, not worked around); last rotated head of B 5–7 mm from C's head (checked at 2×, clean).
- Changed: bracket labels "built into <assemblies>" (fig1_design.py:asm_text); head "single-copy depth (reads per base)". Strict FINAL, lint 0.
- Remains: the group-swatch fault (module); C stays dense (32 rows on the B grid).

## Fig2 — QA editor pass — 09:07
- Found: panel C unit-to-flank junction drawn as a narrow U loop with its value beside it; outer inverted value centred between two lines, off its apex; key A "TSOL18 coding exons" roman.
- Changed: unit-to-flank as one vertical line (ends 2 bp apart) with the value at its end; outer inverted value under its apex (clamped 1 mm from the spacer stub); *TSOL18* italic in key A; legend states the gene glyph rule (exon–intron glyphs).
- Remains: the spacer stub inside the outer inverted arc must reach below that arc (its label cannot sit inside the arc without crossing a limb), so stubs have two lengths by lane; the JUNCTION registry word "to another contig" also covers the two "unassembled" stubs.

## Fig3 — QA editor pass — 09:07
- Found: letters A–D at four x positions; E four rows over 35 mm (8.75-mm pitch beside F's 3.89 mm); D without a head; "flank homolog" in the figure against "homologue" in the legend; key "unit" against "complete unit" in Fig 2.
- Changed: letters A–D on one line; E at F's pitch, top-aligned; head "Units per long read" on D; "homologue" everywhere; key "complete unit (arrow: orientation)"; legend: 18K-type gene models as span boxes, too short for exons. A's key stays under A (every entry occurs in A; C names its segments directly; legend says "as in A").
- Remains: empty band under E (about 19 × 55 mm); open circle = longest run in D, = zero in E/F (direct labels in D).

## Fig4 — QA editor pass — 09:07
- Found: no key naming the five library marks of A and D ("named in B"); synonymous-site column without bounds; "single-copy null" (process word, A-009) and "mapping" in E's key; footnote "ᵃ" explained only in the legend; legend 329 words.
- Changed: key row under A naming the five library marks; filled/open, range and joint-estimate entries shortened to single lines where possible; ruled statement lines stepped in points; synonymous column "0/n (x%)" under the head "(at most)"; E key "range of single-copy controls", "read depth, one per run", row "*T. multiceps* array units"; footnote explained under the row names; head 2 pt lower (validator: text within 1 mm of the page edge); C k/n columns 9.5 mm; legend 249 words (method detail out, R10/R11/R12 sentences kept).
- Remains: A's data area 36.6 mm (was 42.2) because of the key row; row 1 still dense.

## FigS1, FigS2, FigS3 — QA editor pass — 09:07
- S1: legend now says the loci are drawn as spans (three assemblies carry no gene models). S2: re-rendered on current inputs; a sub-pixel shift of the deletion bracket from the module, no data change. S3: re-rendered after gc_bias_curves (08:47): identical pixels and data.

## FigS4 — QA editor pass — 09:07
- Found: units pointing left drawn white (white = partial unit in Fig 2 and Fig 3); letters A and B at two x positions.
- Changed: one fill for every unit, orientation by the arrow, key "unit (arrow: orientation)"; letters aligned.

## Fig5 — QA editor pass — 09:20
- Found: the species-group key stood under B's held-out lines (read as B's); the 18K-type box touched a blue locus in C; the three pairs of C on three scales with three "500 kb" bars of different length; letter C touching A's key.
- Changed: genome-search marks moved into A's key; the group key titled "Species-group strip in A", level with A's key; row pitch 3.8 -> 3.6 mm (minimum) to make room; 0.8-pt white margin around the 18K-type box; C on one scale with one scale bar; C letter 2 mm lower. 170 x 180 mm, strict FINAL, validate 14/14.
- Remains: the second line of the dosage note is close to the BUSCO axis label (lint clean).

## Fig6 — QA editor pass — 09:20
- Found: score head did not say it counts RNA-seq only; C key set among the 45-degree names over row 1 and as a table with a floating "OAF" head; egg row of A 9 mm high for a count that sat beside the arc anyway.
- Changed: head "Introns with RNA-seq support"; C marks key on one line under the last row, count heads "all tiles" / "OAF models"; gene_model_draw.layout_junctions keeps an arc at its lowest nesting level when no level clears a nested count (that count stands beside the arc). 170 x 180 mm (content 176.5).
- Remains: B "no RNA-seq read spans the join" and "probable fragments of the same gene" stand on one line beside the bracket (grey vs ink; readable, not elegant).

## Fig7 — QA editor pass — 09:20
- Found: 180 mm against a budget of 125: C wrapped into two blocks; ~135 cells with a "not detected" ring; long leaders from five low marks across the hexagon density.
- Changed: C is ONE block (23 columns at 5.15-mm head pitch); stage groups as rows under bold study head rows (shared first word "cysticercus" moved into the head); zero cells light grey without a mark (key entry "0: no spliced fragment"); ramp from 0.001 so the smallest values (about 0.02) are visibly blue; colour bar under the n column. A: labels for the strong-class models and TSOL16A only (two weaker models keep their type mark; named in C); the two low labels reach their marks through the empty band between the zero row and the first decade; the 29 models without a fragment are a key entry. 170 x 165 mm, strict FINAL.
- Remains: bracket head "16K" raised one line with a hairline (45W/Tso31 head wider than its two columns).

## Fig8 — QA editor pass — 09:20
- Found: panel letter in the middle of the left margin; E. granulosus name a line lower than the other two; empty band above the key.
- Changed: letter at the top-left corner; one baseline for the three species names; height 110 -> 105 mm; key "measured zero (TPM 0)". Legend: the split/disrupted column is k/n over the three species (the flag is assessed for all; flagged models occur in T. multiceps only) — it said "assessed in T. multiceps only".
- Remains: the empty triangle above the row labels (45-degree heads of up to 56 mm).

## FigS20 — QA editor pass — 09:20
- Found: no key on the figure (fill, arcs, brackets, stop); unequal row pitch inside the TsM_001033600 block (13.6 and 7.6 mm); stage groups missing from some blocks without a word.
- Changed: key at the foot of the left column (selected model filled in type colour / other model open / arcs / zero bracket / true stop; omitted stage groups; library depth read from the data); one row pitch per block; 170 x 145 mm (was 125).

## FigS21 — QA editor pass — 09:20
- Found: the hexagon colour bar's tick labels stood 3 mm from letter C. Changed: B and C 2 mm right, bar 1.5 mm left.

## FigS22 — QA editor pass — 09:20
- No change. Re-rendered on current inputs: identical pixels and data.

## FigS23 — QA editor pass — 09:20
- Found: letter C 30 mm above letter A; letter B indented. Changed: A and C on one line at the top, B under A.

## FigS24 — QA editor pass — 09:20
- Found: one hatch meant both "excluded run" and "split or disrupted model"; "EG95" and "nearest type" heads ran together; four EG95 names on a fan of diagonal leaders.
- Changed (stage_draw.comparator_block): split or disrupted = ink cross under the column with its own key entry; bracket heads at least 2 mm apart; consecutive EG95 copies as one label "EG95-1, -6, -5, -4" over a bracket spanning their columns.

## FigS25 — QA editor pass — 09:20
- No visible change (no split models in the oncA-like blocks); re-rendered, identical pixels.

## GraphicalAbstract — QA editor pass — 09:20
- Changed: ";" closes the first line so the two lines read as one ruling-10 statement. Remains: 8-pt text at the 920 x 300 px rendering is about 6 px high.

## FigS5 — QA editor pass — 09:45
- Found: equal 25-mer library values drew a hairline open bar that read as a second median tick; otherwise clean (3.81-mm rows, range of four libraries without GA IIx, GA IIx diamond, decades labelled).
- Changed: open 25-mer bar at least ~1 mm wide (drawing only; legend says so). Re-rendered strict on the 09:2x inputs (704 values = Table S5).
- Remains: "scaffold 03105:2,660" vs "contig_03159:3" (the wording check refuses snake_case scaffold names); 210 mm (budget 195).

## FigS6 — QA editor pass — 09:45
- Found/changed: as FigS5 (shared drawing code). Re-rendered strict (304 values = Table S5).

## FigS7 — QA editor pass — 09:45
- Found: printed shares not defined on the figure (median of three Illumina libraries vs "in every library"); the strict render failed after Table 2 part B changed layout (09:34).
- Changed: note "depth and shares: median of the three Illumina libraries, GA IIx included"; table check accepts both layouts of Table 2 part B (SHARE|<class> rows); derived ECDF re-run on the 09:24 inputs; legend says the share is of the median, not in every library.

## FigS8 — QA editor pass — 09:45
- Found: "TE-domain genes" undefined; the key of the genome-size strip stands under C (shared marks, row labels carry the meaning).
- Changed: legend defines TE; re-rendered strict on new spectra/key tables. Remains: key ~70 mm from the B strip.

## FigS9 — QA editor pass — 09:45
- Found: panel A numerals in 5.2-mm cells; bracket label stated a result ("differs between genotypes"); colour bar between A and the right block's heads.
- Changed: A and the left block of B at 6.5-mm columns; right block at 5.2 mm with its own heads and row labels at its right (bracket between cells and labels); bracket label "TSO45-3A/5A-type copy; GA IIx reads: 7/129, 3/120, 0/100" (asserted = key); colour bar vertical in the free corner above A's row labels. 170 x 185 mm, strict FINAL.
- Remains: the two blocks of B have different column widths; colour bar at the left, not at the right of the group.

## FigS10 — QA editor pass — 09:45
- Found: fill meant mapping in A but k-mers in B (filled marks in B); T. multiceps head put "(HiSeq 2500)" after the PacBio runs.
- Changed: B marks open (k-mers), key to match; head "1 short-read run (HiSeq 2500), 3 PacBio runs"; legend notes open marks.
- Remains: open outliers form dense clumps above the boxes in B.

## FigS11 — QA editor pass — 09:45
- Found: open oncA-like points (non-taeniid units) not in the key. Changed: two key entries (taeniid filled solid; non-taeniid open dashed).

## FigS12 — QA editor pass — 09:45
- No change. Values at the rule used (42, 38, 59, 71, 86, 36) equal the family matrix.

## FigS13 — QA editor pass — 09:45
- No change.

## FigS14 — QA editor pass — 09:45
- Found: the k/n row of C was explained only in the legend. Changed: grey head "confident models of all models" over the row; re-rendered on the 09:29 structure tables.

## FigS15 — QA editor pass — 09:45
- Found: two halves with a 50-mm names column left half the page empty beside the unnamed OAF rows; stale derived tree (nomenclature synonyms 09:2x).
- Changed: named types with their published names span the page on top; unnamed OAF, oncA-like and generic rows in three columns under a second head band; presence key right of the top table; 195 -> 190 mm (manifest updated); derive/figS5_collapsed_tree.py re-run (72 groups, 132 single tips, unchanged).
- Remains: white space right of the 45W rows that carry no names; 190 mm against a 160-mm budget.

## FigS16 — QA editor pass — 09:45
- No change (values checked against Table S15).

## FigS17 — QA editor pass — 09:45
- No change; glyphs, key and evidence column match Fig 5C.

## FigS18 — QA editor pass — 09:45
- Changed (lead's decision a): focal rows labelled "OAF orthogroup" (identifiers stay in the plotted data and Table S17); legend updated. Inputs now current: strict FINAL.

## FigS19 — QA editor pass — 09:45
- Found: strict render failed: Table S19 now prints "not assessed" for the unscored families.
- Changed: table check accepts "not assessed" exactly where the figure hatches; strict FINAL on the 09:37 inputs. Legend already describes rates per 10,000 gene models with no tested comparison and no expansion statement (lead's decision c).
- Remains: colour bar in the top-left corner (no room at the right); the bacterial-adhesin row is two rows high (registry name too long for one line).

## Fig7, Fig8 — QA editor pass (lead's two points) — 09:50
- Fig7: colour bar of C moved to the free lower-left corner (under the stage labels, left of the 45-degree gene names), beside the two key lines, which start right of it; height 165 -> 150 mm. Panel A at 2x (600-dpi crop recheck2/Fig7_A_low_leaders_2x.png): the two band leaders (TsM_000621200, TSOL16A) touch no mark but their own; lanes clear the hexagon rows by 0.8 and 1.4 mm. fig7_selected_model_counts re-derived after module 06 was rewritten at about 09:40: identical.
- Fig8: panel letter removed (single panel). Two-line horizontal stage heads do not fit: the longest single words ("oncospheres", "metacestode") are 14-15 mm against a 7.5-mm column; the 45-degree heads stay. fig8_type_sums re-derived after module 13 rewrote at 09:41: identical.
- Both strict FINAL, validate 14/14.

## LEAD inspection of the redrawn set — 2026-12-13 (all 33 figures and the graphical abstract opened at final size after the QA-editor passes)
Verdict per figure (pass = I would send it; the points listed are the ones sent back).
- **Fig1** pass. Open: the key shows two identical black swatches for *Taenia* and other Taeniidae (registry ramp being changed to seven steps).
- **Fig2** pass. Stubs to unassembled sequence carry the class label "to another contig" (new junction class requested from the module).
- **Fig3** NOT passed: panel B labels the assembled second arm "units, inverted" as if established (regression of the ruling of 2026-12-12: "arm 2 as assembled"). Otherwise good; A–F on one grid.
- **Fig4** pass: ruled joint estimate drawn with its interval and the companion statement beside panel A; every material in B and C; control panel D; panel E with the caveat in its key.
- **Fig5** pass. **Fig6** pass (acceptor inset reads; scores per model).
- **Fig7** sent back once more: colour bar of C far from the panel at the lower right, 25 mm of empty page; study heads without "et al.".
- **Fig8** sent back: single panel carries a letter.
- **Graphical abstract** pass (real depth step, gene, species, both halves of the ruling-10 statement).
- **FigS1–S8** pass. **FigS9** pass with reservation (two blocks of panel B at different column widths; colour bar at the left). **FigS10** pass. **FigS11–S21** pass (S19: group key to follow the registry ramp). **FigS22, S23** study names without "et al.". **FigS24, S25** pass.
- Set-level: bold-italic species names occur as block heads for non-focal species (Fig 8, S10, S24, S25): accepted as "bold head", noted for the reviewers.

## Fig1, Fig2, Fig3 — QA editor, lead's round — 09:55
- Fig1: species-group key now seven distinct swatches in registry order (module ramp), one entry per group, none merged (crop recheck2/Fig1_B_groupkey.png). Table 1 check failed on "egg, stool-derived": cause on the figure side — Table 1 part C now prints the registry study form ("Sadlowski et al. 2021", textlib.study_name), while fig1_design.py matched the full citation; the check now compares the registry form, and study labels come from fs.names.study(code) (study_label). No table edit. All nine stage groups equal to Table 1 C.
- Fig2: the two spacer stubs use the junction class "unassembled" (dash-dot); contig-end stubs keep "to another contig"; key with five entries in one row (present=…, ncol=5) (crop recheck2/Fig2_C.png).
- Fig3: B label over the assembled second arm "arm 2 as assembled" (was "units, inverted"); "flank, inverted" kept: the outer flank homologue is read-supported (xsp18k_architecture, segment 2, 81 reads at MAPQ >= 20) (crop recheck2/Fig3_B_arm2.png).
- Survey, strict: Fig1–4, S1–S4 FINAL, 0 lint errors, validator 14/14 each.

## Fig7, FigS22, FigS23, Fig5, FigS19 — QA editor pass (lead's round after the figstyle follow-up 2) — 10:00
- Study names from the registry (figstyle/data/studies.tsv) everywhere: stage_draw.study_display now returns the
  registry form ("Sadlowski et al. 2021"; first author and year select the one entry) and stage_draw.study_lines breaks
  a name that does not fit its run (before the year, then before "et al."; never abbreviated). Fig7: four bold study
  heads (fit in their head rows). FigS22: panel heads and A's direct labels ("Castaneda-Carpio et al. / 2025, n = 21").
  FigS23: brackets "Castaneda-Carpio / et al. 2025", "Orrego et al. / 2024", "Wang / et al. / 2021" (one column);
  height 185 -> 190 mm. FigS20, S21, S24, S25, Fig8, GraphicalAbstract carry no study name.
- Species-group ramp: Fig5 handles_groups and FigS19 group_handles now return fs.group_key_handles (one swatch per group
  present, registry order); the merge code is gone. Fig5: six groups in the key; at 2x (recheck2/Fig5_strip_2x.png)
  Taenia (ink) and other Taeniidae (n700) read as two steps, separated by the 1-mm gap and the n200 guide line.
- FigS19 colour bar: not moved. The cells end at 153 mm and the bar's title ("gene models", 16 mm) needs 16 + 2.5 + 3 mm
  right of the matrix; 15 mm are left. The species heads stay columns over the cells (the strip is drawn by the script
  between heads and cells already), so group_strip_top frees no width.
- Inputs moved under the render again: model_selection rewritten 09:58 by the gene-model module of a regeneration run
  (p2r) still in progress; the module-06 egg table does not follow yet, so derive/fig7_selected_model_counts refuses
  ("selected model differs ... TsM_000085200, TsM_000120000, TsM_000819700, TsM_001033600, TsM_001089500"). Fig7
  waits for that run; Fig6 and FigS20 re-rendered FINAL on the new model_selection.
- 10:02: the regeneration run (p2r) ended at 09:59:40; model_selection settled at 09:58:46 and is consistent with the
  egg tables again. All twelve products re-rendered strict FINAL (0 lint errors), validate 14/14 on the eleven numbered
  figures, GraphicalAbstract 13/14 (file-name check not applicable). Plotted data against this morning: Fig6, FigS20
  identical; Fig7 differs only in the study-name column. FigS20's "contig end; continues on MIEF01007566.1" mark was
  absent only in the intermediate 09:58:09 state and is back.

## LEAD re-inspection after the last fix rounds — 2026-12-13 10:05
- **Fig3** panel B: "arm 2 as assembled" restored (2× crop checked). Passed.
- **Fig2** panel C: stubs to unassembled sequence in their own class (dash-dot) with a key entry; five-entry key on one row. Passed.
- **Fig1** panel B key: seven distinct group swatches. Passed. **Fig5** strip: *Taenia* (ink) and other Taeniidae (n700) read as two steps at print size (2× crop). Passed.
- **Fig7** 150 mm, colour bar beside the key lines, study heads "… et al. …". Passed. **Fig8** no panel letter. Passed.
- **FigS22, S23** study names from the registry. Accepted on the editor's report and lint (not re-opened by the lead: to be re-opened after the full rebuild).

## Fig1, Fig2, FigS1, FigS2, GraphicalAbstract — declutter round — 11:10
- Fig1 `design`: one panel (the collapse schematic, fig1_concept_spec rescaled ×1.45 / ×1.7), six labels (Genome, Assembly, Reads, n × depth, copy difference, joined head to tail), 170 × 50 mm, 8 counted words; matrix and material moved to s_material.
- FigS1 `s_material` (new figS_material.py): former Fig1 B/C moved whole (data logic and Table 1 assertions unchanged): A matrix, B libraries; 8-mm gutter; group names as category labels under the matrix (no 7-entry key); "blank: not used"; column heads "single-copy / depth", "variant / sites" (unit in the legend); 170 × 150 mm, 14 counted words.
- FigS2 `s_locus_detail` (new figS_locus_detail.py): former Fig2 moved whole; one 5-entry glyph key (A and D), junction key of 5; "flank" bracket (range to the legend), GA IIx note to the legend, stub labels values only, D rows "compatible" / "excluded by read linkage"; 170 × 175 mm, 30 counted words.
- Fig2 `locus` (rewritten): A two libraries (454 Titanium, HiSeq paired-end) in 20-mm rows, unit band, "flank", TSOL18 glyph; B one junction per class without numbers (most reads; the unassembled end 30 bp from the inverted arc's end replaced by the next of its class, recorded in the plotted data), stubs of one length, key of 5; C the compatible arrangement, three labels; 170 × 130 mm, 20 counted words.
- GraphicalAbstract: Fig1 drawing function at the left (labels reduced), one depth step at the right with gene, species, "5.36-kb unit", "flank", library label; ruling-10 statement and Y69 line moved to the legend; 15 counted words.
- Strict FINAL, lint 0 errors, validator 14/14 (GA 13/14: journal file-name check, not applicable to extras), budget PASS for all five.

## Tests, Fig1–Fig4, GraphicalAbstract — light pass (CONTRIBUTING 8) — 11:45
- Tests: 12 tests updated to the relaxed budget (warnings; panels <= 6; annotations / keys / heads <= 8 words; gutter ERROR in main, warning in supplementary; HMAIN 215; legend limit 300); the 13th (supplementary id allowlist) failed on the stale allowlist after the renumbering: regenerated with `python -B -m figstyle.make_id_allowlist` (FigS24 -> FigS18 for TableS17). 280 passed.
- Fig1 (190 mm, gutter 3.0 -> 9.0 mm, counted words 172 -> 149): row 2 lowered 6 mm, B/C 9-mm gutter (B columns 6.4 mm for run counts, C compacted: heads "single-copy / depth", "variant / sites"); A: the "generic case … (Fig 2)" sentence -> legend; C: bracket labels "→ WBPS19, GCA_001870725.1" etc.; egg stage label without "mostly genomic DNA" (legend).
- Fig2 (185 mm, gutter 3.8 -> 8.9 mm, words 102 -> 71): B lowered 4.6 mm; flank bracket "flank, 1.8–2.7× depth" (library set -> legend); GA IIx note -> legend; D rows "compatible" / "excluded by read linkage"; D key without the entries already keyed beside A.
- Fig3 (185 mm, gutter 2.6 -> 8.0 mm, words 101 -> 95): gaps B–C, C–row 3 and D–E–F widened; "arm 2 as assembled" in A and C ("not supported by reads" in the legend).
- Fig4 (190 mm, gutter 6.2 -> 11.5 mm, words 177 -> 118): ruling-10 paragraph -> legend; joint estimates "depth + Y69 / depth / k-mers: value (interval)"; "GA IIx" flag; one key block beside A (library marks, fill, ranges, joint estimates, "no marker: < 20 reads"); footnote mark -> legend; E key "long-read depth", "short-read 25-mers", "as assembled"; spacer row and column for the gutters. k/n and bounds kept.
- GraphicalAbstract: restored version re-rendered, lint clean (budget words 50, a warning).
- Legends design / locus / unit_species / copy_number / graphical_abstract: only what left the artwork added (flank library set, joint-estimate library sets, GA IIx note, Zambian footnote); 260 / 296 / 285 / 300 / 58 words; build_legends clean for these five.
- Strict FINAL, lint 0 errors, validator 14/14 (Fig1–4; GA 13/14 = journal file names, n/a for extras), budget PASS; figures.tsv heights 190 / 185 / 185 / 190.

## Fig5–Fig8 — light pass (CONTRIBUTING 8: separation, less text) — 11:05
- Fig5 (180 -> 205 mm): gutter A|B 0.7 -> 13.1 mm (matrix pitch 5.1 mm, tighter block gaps, no 45-degree head over the
  completeness column (its axis title names it), B 4 mm further right); A's two keys under A (states; species-group
  strip in its own band), B column holds only B (curve, key, held-out lines); C 9 mm lower. Text to the legend: the
  reads/assembly sentence, the D. caninum contig numbers, the held-out bounds and "bounds: one-sided 95%", the split
  names (key: "Mesocestoididae split", "Hymenolepididae split", "inter-quartile range", "95% interval"); key entries
  "undecided (6 gene models)", "contaminant contigs removed"; held-out rows "non-cestode species", "outgroup gene
  sets", "non-taeniid cestodes" with k/n. Counted words 108.
- Fig6 (180 -> 195 mm): gutters >= 8.8 mm (A/inset -> B -> C bands of white). Text to the legend: n notes -> "n = 2" /
  "n = 6"; "4 more exons to 15.2 kb"; the score tails (fragments on unsupported introns); "inset: all libraries
  pooled"; B "no spanning RNA-seq read". Counted words 155.
- Fig7 (150 mm): gutter 10.0 mm (already); key "29 models, no spliced fragment"; note "not drawn: 15 models without
  fragments, 4 single-exon". Counted words 86.
- Fig8 (105 mm): key "not applicable" (reason in the legend). Counted words 55.
- Legends family/gene_models/stage_tsol/stage_taeniids: only what left the artwork added; 295/298/265/223 words;
  build_legends 0 errors. FigS2 (s_depth_other_loci) and FigS6 (s_copy_number_onca) re-rendered strict: the
  panel-letter mismatch is gone (legend check INFO only).
- A regeneration pass started 11:03 (family_member_table rewritten 11:04): final re-render and validation after it ends.
- 11:07: the 11:03 regeneration pass ended at 11:05:21; derived tables re-derived; Fig5–Fig8, FigS2, FigS6 re-rendered
  strict FINAL, 0 lint errors, validate 6/6 clean (14/14 each), budget PASS (gutters Fig5 13.1, Fig6 8.8, Fig7 10.0 mm),
  build_legends 0 errors.

## 2026-12-13 11:02–11:35 LEAD: data handover, single strict build, fixes
- Handover `results/integrated/FIGURE_INPUTS_HANDOVER.md` read in full; canonical keys compared with the printed
  values (joint estimates, variant read counts, genome size, T. multiceps 0.79, TSOL18 egg fragments, OAF evidence
  classes, egg classes): all equal except the two below.
- Strict build of everything (11:20): 33 figures + graphical abstract FINAL, validator pass; legends 0 errors.
- Fixed directly: Table S21 (wording error: file path in "published variant forms"; egg class moved to the selected
  model); Table S28 part D from the regeneration timings; Table S7 part E on the loci flagged final (draft mark
  removed); Fig S23C / Table S24 OAF egg classes on the selected models (6/2/1/29/4; the old 4/1/3/28/6 is a
  superseded basis); Table 3 WBPS19-basis egg column removed; Fig 6C key column "OAF models" on the canonical evidence
  classes (10/6/6/11/4 + 5 fragments), legend reworded (300 words); registry rows; `figures/DEVIATIONS.md` line that used
  a transcript name as a gene label; map heights of Fig 1–6.
- Looked at (final size): Fig 1–8 complete; Fig S22, Fig S23; crops of Fig 6C and Fig S23C after their change. No
  overlap, no clipped text. Plotted data of all other supplementary figures byte-identical to the 09:50–10:00 build.
- Checks: 280 tests pass; `figstyle.validate figures/final` 0 failing; numbers lint of the handover: 30 coincidental
  matches in table cells, none in legends; consistency check: 7 items outside this layer (read-only plan/style files,
  regeneration stamp).
- RESPONSE.tsv: the five rows deferred to the handover closed (S-002, S-005, S-015, S-025, S-052).
