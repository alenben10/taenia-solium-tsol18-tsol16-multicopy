# Art editor's review of the figures and tables

Independent review, 2026-12-13. Reviewed: the 27 rendered figures (6 main, 20 supplementary, graphical abstract) as PNG at
300 dpi, at final print size and in 1.5–2× crops; the PDF properties; the rendered tables as Markdown and DOCX; the style
guide, palette, consistency rules, deviations log and the producers' own list of doubts. Numbers were not checked (the final
integration is still running); everything below is about layout, form, legibility and consistency.

Files of this review: `issues.tsv` (107 issues, A-001 to A-107, written by `make_issues.py`), `crops/` (22 annotated crops,
written by `crops/annotate.py`), this report. Nothing outside `figures/review/art_editor/` was changed.

## 1. Verdict

**No figure passes as it is (0 of 27).** Eight need polish only, twelve need a round of real corrections, seven need to be
redrawn or split.

The foundation is good and should be kept: one type size, one sans face, defined widths, a small semantic palette used
correctly (FAMILY and GENOTYPE never meet in one figure), three distinct marks for zero, not detected and not assessed,
ranges drawn as ranges, single libraries marked n = 1, no titles, no stars. The export is clean in all 27 files: page size
equals figure size, Liberation Sans embedded as TrueType in every PDF, no Type 3 font, no raster image, only 8-pt and 12-pt
text, TIFF RGB at 600 dpi with LZW. The set already looks like one paper.

What keeps it from the journal:

1. **Text collides with text and with data** in eight figures, because the automatic check sees text boxes against each
   other and against markers, not against lines, fills or the page edge (Fig 1B, 1C, 2A, 2B, 3A, 3B, 5A, S9, S10B, S15B).
2. **Three main figures are two figures each.** Fig 2, 3 and 6 are 205–210 mm tall with panels squeezed below the guide's
   own minimum (Fig 2A data area 27 mm, Fig 3A rows 10.4 mm, Fig 6C columns 1.1 mm). The style guide's limit of 180 mm was
   right; the plan was overfull.
3. **Five supplementary figures have the wrong form**: a list drawn as a tree (S5), a table drawn as a figure (S14B), a
   table of 126 rows drawn as a dot plot below the minimum row pitch (S9), five overlaid noisy histograms (S10D), and a heat
   map with 0.55-mm columns (S20).
4. **Small inconsistencies repeat across figures**: triangle markers half the size of the others, the same class under four
   names, the same quantity on three colour scales, filled and open gene models with opposite meanings in Fig 5 and S14.

None of this touches the science, and none of the fixes removes content.

## 2. Scores

5 = send as is; 4 = polish; 3 = corrections needed; 2 = redraw or split; 1 = start again.

| figure | size (mm) | score | blocking issues |
|---|---|---|---|
| Fig 1 design and material | 170 × 160 | 3 | A-017, A-019 (rotated heads collide in B and C) |
| Fig 2 family | 170 × 205 | 3 | A-024 (labels at the top of A and B), A-025 (overfull) |
| Fig 3 *TSOL18* locus | 170 × 210 | 2 | A-030 (trace through "GA IIx"), A-031 (panel B), A-032 (overfull) |
| Fig 4 copy number | 170 × 180 | 3 | A-001 (triangles), A-037 (rows without marker, no key) |
| Fig 5 gene models | 170 × 180 | 3 | A-043 (panel B layout and scales) |
| Fig 6 stage | 170 × 210 | 2 | A-047 (three colour scales), A-048 (overfull) |
| Fig S1 embedding, join tree | 170 × 115 | 4 | – |
| Fig S2 boundary band | 170 × 190 | 3 | – (A-056, A-057) |
| Fig S3 recall | 170 × 180 | 4 | – |
| Fig S4 structure test | 170 × 140 | 4 | – |
| Fig S5 stable groups | 170 × 155 | 2 | A-062 (form) |
| Fig S6 synteny arrays | 170 × 205 | 3 | – (A-064, A-065) |
| Fig S7 contigs | 132 × 120 | 4 | – |
| Fig S8 depth, other loci | 170 × 200 | 4 | – |
| Fig S9 all loci | 170 × 215 | 2 | A-069 (row pitch, piled markers) |
| Fig S10 library diagnostics | 170 × 205 | 2 | A-071 (key among data), A-072 (overlaid histograms) |
| Fig S11 read variants | 170 × 205 | 3 | – (A-076, A-077) |
| Fig S12 unit across species | 170 × 215 | 3 | – (A-078, A-079) |
| Fig S13 cross-species copies (test draft) | 132 × 175 | 3 | – (A-080) |
| Fig S14 other gene structures | 170 × 215 | 2 | A-082 (table inside the figure) |
| Fig S15 egg evidence calibration | 170 × 115 | 3 | – (A-085) |
| Fig S16 RNA-seq QC | 170 × 190 | 4 | – |
| Fig S17 comparators, all classes | 170 × 150 | 3 | – (A-090, A-004) |
| Fig S18 adhesion census | 170 × 210 | 3 | – (A-003, A-091 to A-093) |
| Fig S19 family-agnostic screen | 170 × 165 | 4 | – |
| Fig S20 adhesion expression | 170 × 120 | 2 | A-095 (form) |
| Graphical abstract | 170 × 55 | 4 | – |

Score 4: eight; score 3: twelve; score 2: seven.

## 3. The ten most important fixes

1. **Marker sizes by shape** (A-001; `figstyle/semantics.py`, `library_style`). Triangles ×1.35, diamond and square ×0.90, so
   that the five library marks carry equal ink. One change, repairs Fig 1C, 4A, 4C, 4D, S9, S10 and every key.
   Crop: `Fig4_A_markers.png`.
2. **Minimum pitch for 45° column heads: 5.1 mm** (A-002, A-017, A-019). Fig 1C: drop the four assembly columns and say it
   with two brackets; Fig 1B: pitch 5.5 mm. Crops: `Fig1_C_rotated_heads.png`, `Fig1_B_rotated_heads.png`.
3. **Split the three overfull main figures** (A-025, A-032, A-048). Fig 2 → boundary (A, B) and census with positions (C, D).
   Fig 3 → *T. solium* locus (A–C); the *T. multiceps* panels D, E form their own figure or open Fig S12. Fig 6 → *T. solium*
   (A, B) and comparators (C, in two rows, 2.2-mm columns). Every resulting figure is ≤ 145 mm.
4. **Depth-row labels outside the rows** (A-030, A-010; `figstyle/tracks.py`, `LocusFigure.depth`). Removes the collision in
   Fig 3A and makes Fig 3A and Fig S8 the same plot. Crop: `Fig3_A_label_collision.png`.
5. **Redraw Fig 3B** (A-031): a row heading that says what the numbers are, stubs with labels directly below instead of
   diagonal leaders, fixed arc heights. Crop: `Fig3_B_junction_arcs.png`.
6. **One colour scale per quantity per figure, and numerals that can be read** (A-004, A-047, A-003): one norm and one bar
   for mean TPM in Fig 6C, S17, S20; white cell numerals only from anchor 5 of the blue map.
   Crops: `Fig6_C_colourbars.png`, `FigS18_cell_numerals.png`.
7. **Fig 4C/D: say why rows have no marker** (A-037): key entry "no marker: fewer than 20 reads" and the three grey library
   marks in the key; Fig 4B with direct labels (A-039). Crop: `Fig4_CD_rows_without_marker.png`.
8. **Fig 5B on one scale and one grid; one meaning for a filled gene model** (A-043, A-011). Crops: `Fig5_B_layout.png`,
   `FigS14_vs_Fig5_models_*.png`.
9. **Change the form of five supplementary figures** (A-062, A-069, A-071, A-072, A-082, A-095): S5 as a table of stable
   groups with presence dots; S9 as two figures with range + median per row; S10D as five rows, S10B key outside; S14B to a
   supplementary table; S20 as a family × stage matrix of medians.
10. **Teach the lint what it missed** (A-015, A-016): a raster test for text over lines and fills, a 1-mm page margin for
    text, a fixed line spacing; then the cross-figure wording rules (A-006 to A-009): one name per colour class, heads that
    name and do not state, one capitalisation rule, no process words.

## 4. Figure by figure

Issue numbers refer to `issues.tsv`, where each fix names the script and element.

### Fig 1. Study design and material — 3

- Blocking: rotated heads in B (nine at 3.9 mm) and C (six at 4.2 mm) touch; in C the bracket label "assembly built from
  the reads" is wedged between the heads and the first row (A-017, A-018, A-019).
- Fixes: C loses the four assembly columns in favour of two brackets at the library names; B at 5.5-mm pitch or under two
  group heads; bar column with an ink title above it and values in a fixed column (A-020); marker fix (A-001).
- Composition: panel A fills 60% of the width and its row heads stand 20 mm from the drawing; "schematic, not data" floats
  (A-022). The list "RNA-seq libraries" is a typed table (A-021): draw n as squares per stage group, or leave it to Table 1.
- Refinement: group strip between names and matrix (A-023). The best version is two rows: A full width and larger; below it
  B (species × data) and C (libraries) with the same row pitch and aligned first rows.

### Fig 2. The family and where it is found — 3

- Blocking: the annotation stacks above A and B collide with the panel letters and reach the page edge (A-024); the figure is
  overfull (A-025).
- Panel C is the best matrix of the paper: the three states read at once, zeros are grey, the species order and brackets are
  right. Keep it. Join the colour blocks of the paired types and drop the block over "all OAF models" (A-028); title the
  completeness axis (A-029).
- Panel D: family loci are hairlines, the 18K locus cannot be found (A-026); heads are result sentences (A-008); the
  "reversed" arrows sit in three different places (A-027).
- Best version: Fig 2 = A + B at 80 mm with a 50-mm data area for A; Fig 3 = C + D.

### Fig 3. The *TSOL18* locus — 2

- Blocking: trace through "GA IIx" (A-030); panel B cannot be read without the legend (A-031); five panels on 210 mm with
  10.4-mm depth rows (A-032).
- Should: the sentence typed into E (A-033); TsM_000955400 as an unexplained pale box with a tick on its label (A-034); heavy
  feature strips in D (A-035).
- What works: A is the strongest panel of the paper, one row per library, one y range, the unit band. Give it 13-mm rows.
- Best version: A, B, C alone on 145 mm; C with a key instead of grey words over row 1 (A-036).

### Fig 4. Copy number and differences between copies — 3

- Blocking: triangles (A-001); the unexplained marker rule in C and D (A-037).
- Should: marker pile-ups at *Tso31* and the controls (A-038); five grey curves in B (A-039).
- Polish: nine tick labels on B's x axis (A-040); "1 in 5" beside "1 copy in 4" (A-041); band label on the band edge (A-042).
- The construction of A (range bar, library marks, GA IIx outside the bar, joint estimate with interval, depth filled and
  k-mers open) is correct and honest; it survives greyscale. C and D are tables with glyphs, and that is the right form here.

### Fig 5. Gene models — 3

- Blocking: panel B (A-043): three baselines, four scale bars, three scales, grey-edged boxes, evidence colour where panel A
  uses type colour.
- Should: "440" between two arcs (A-044); the largest marks of A are three dashed arcs that mean "no read" (A-045): cap the
  arc height at 9 mm and draw zero-read junctions as flat brackets, A then needs 55 mm; the name labels of C (A-046).
- C (tiles by evidence class) is a good idea and reads well once the named genes stand first at the regular pitch.

### Fig 6. Stage — 2

- Blocking: three colour scales for mean TPM (A-047); overfull (A-048).
- Should: unlettered inset in A with a point cut at zero and a floating key (A-049); navy "other genes" beside the blue of
  "OAF, unnamed" (A-050); the type strip of B is colour only (A-051); "EM95" reads as part of the block above (A-052).
- B is clear and calm. It needs study brackets (A-053) and bracket heads over the strip.
- Best version: Fig 6 = A (scatter), B (new letter for the spliced-share plot), C (now B) on 115 mm; comparators separate.

### Fig S1 — 4

Join tree: rotate 16K to the top, widen the bit axis so that the joins at 55 and 57 bits separate (A-054). Key handles as
drawn; one name for the oncA-like group (A-055).

### Fig S2 — 3

Truncated count axes without break marks and x tick labels on all 19 panels (A-056). The key of A stands beside B (A-057):
put it into the empty twentieth cell. "frozen rule" is a process word (A-009).

### Fig S3 — 4

Clean small multiples with correct type order and shared axes. Intervals outweigh the data lines (A-058); band label lines
touch (A-059).

### Fig S4 — 4

The right form for the claim. One of five diamonds is hidden (A-060); marker sizes differ by class so that the controls look
heavier than the family (A-061).

### Fig S5 — 2

The stability criterion leaves no backbone, so the "tree" is a comb and the reader gets a list at the price of a tree
(A-062, crop `FigS5_overview.png`). Draw the list: 72 rows in type order with type block, n, presence dots for three genera
and *T. solium*, published names; single units as one count per type. Merge the paired key entries (A-063).

### Fig S6 — 3

A–C are good. D–G spend 70 mm and four sentence heads on five rows (A-064): one panel. Loci as boxes, not hairlines (A-065).
Evidence column in ink with one bold head (A-066). SG numbers and "HMN_02_pilon" out of the figure (A-009).

### Fig S7 — 4

Calm and clear. Key pair, sentence heads, 0.8-mm arrowheads (A-067).

### Fig S8 — 4

This is how Fig 3A should look (labels outside, 12-mm rows, ticks 0–6). Gene row: exon–intron glyph for *TSOL16A*, labels
on one side (A-068).

### Fig S9 — 2

126 rows at 2.9 mm; labels touch and markers pile up (A-069, crop `FigS9_rows.png`). Two figures at 3.8 mm with range bar,
median tick, GA IIx diamond and k-mer range; library values stay in the data table. Axis title per A-013; ticks per A-070.

### Fig S10 — 2

B: the key stands among the points (A-071). D: five overlaid histograms and an overflow bin that looks like a key (A-072).
C: circle, square and triangle mean data sets here and libraries in the same key (A-073). E: markers unreadable, points on
the axis line (A-074). A: direct labels (A-075). Crops: `FigS10_B_key_on_data.png`, `FigS10_D_overlaid.png`.

### Fig S11 — 3

Right third of the page empty; A and B belong side by side (A-076). Site labels at 3.4 mm touch, locus heads on two
baselines (A-077). White "0.51" on mid blue (A-003). The cell states of C (value, "fewer than 20 reads" with dot, "not
seen", "not assessed") are well designed.

### Fig S12 — 3

Three unlettered mini-plots at the right with a 35-mm empty band beside them, labels at 3.1 mm, "139" at the page edge
(A-078). Row labels of A run together; *T. solium* not bold (A-079, A-014).

### Fig S13 (test draft) — 3

110–180 open markers per group form clumps: box plus outliers from n = 50 (A-080). Heads in three styles, first head at the
page edge (A-081).

### Fig S14 — 2

B is a table set in a figure (A-082): move it to the supplementary tables. A: fill has the opposite meaning to Fig 5A
(A-083); three-line row labels of the right block read as one paragraph (A-084); L-numbers in the heads (A-009).

### Fig S15 — 3

B: the key stands on the x axis (A-085, crop `FigS15_B_key_on_axis.png`); use direct labels as C does. Wording (A-086);
hexagon size and colour-bar position differ from Fig 6A (A-087).

### Fig S16 — 4

Label touches its cluster in A (A-088). D: lower triangle is enough (A-089).

### Fig S17 — 3

Three of four blocks repeat Fig 6C; the second block is headed "T. multiceps" like the first (A-090); three colour scales
(A-004). After the split of Fig 6 it shows the oncA-like group only.

### Fig S18 — 3

Heads turned the other way from every other matrix (A-091); group names at 45° take 30 mm (A-092); colour and number are
different quantities (A-093); white numerals on mid blue (A-003).

### Fig S19 — 4

Good use of the fourth quadrant for the key. Key shows a filled diamond that the plot does not contain (A-094).

### Fig S20 — 2

168 columns of 0.55 mm; the family of the paper is three hatched blocks; three colour scales; letters name studies (A-095,
crop `FigS20_columns.png`). A family × stage matrix of medians with numbers says what the figure is for; the per-gene values
are in Tables S20 and S21. Family names differ from Fig S18 (A-096).

### Graphical abstract — 4

Sober and correct. It shows the method and not the finding (A-097): add the gene names and the estimate. Pixel size to be
checked against the chosen journal.

## 5. Cross-figure consistency

| element | variants found | one rule |
|---|---|---|
| library marker size | triangles about half the ink of circle, square, diamond (Fig 1C, 4, S9, S10) | size factor per shape (A-001) |
| teal and plum classes in keys | "45W type" + "Tso31 type" (Fig 2C, S5, S7); "45W/Tso31 type" (Fig 2D, S6); "45W or Tso31 type" (Fig 6, S17); "45W d2 and Tso31 type(s)" (S3); same for EG95 / oncB | "45W/Tso31 type", "EG95/oncB type"; separation by direct label (A-007) |
| oncA-like group | "oncA-like" (S1B, S5, S17 keys), "oncA-like FnIII group" (Fig 2A, S1A, S4) | long form in keys, short form on axes |
| species: focal emphasis | bold italic (Fig 1B, 2C, S2, S5, S6, S18); plain (S12A, Fig 3D); "Taenia solium" in full (S14B) | bold italic short form (A-014) |
| species heads of matrices | +45° from the start (Fig 1B, 2C, 6B, S11C); −45° read downward (S18) | +45° (A-091) |
| species-group strip | right of the matrix after the last column (Fig 1B, 2C); under the matrix with 45° names (S18) | between names and cells; names horizontal or in a key (A-023, A-092) |
| depth rows | label inside top right, ticks 0/4/8, 10.4 mm (Fig 3A); label outside, ticks 0/2/4/6, 12 mm (S8) | S8 form (A-010) |
| genes in locus rows | exon–intron glyph (*TSOL18*, Fig 3A); solid span box (TsM_000955400 in Fig 3A, *TSOL16A* in S8) | exon–intron glyph (A-034, A-068) |
| gene models, fill | curated filled, database open (Fig 5A); database filled, curated open (S14A); evidence colour, grey-edged open boxes (Fig 5B) | supported model filled in FAMILY colour; rivals open, 0.75-pt ink (A-011) |
| family loci in arrays | hairline ticks (Fig 2D, S6); guide: 3-mm boxes | boxes, ≥ 0.75 pt wide (A-026, A-065) |
| colour bar | vertical right (Fig 6, S11, S16, S17); horizontal below (S15A, S18); row of three (S20); title turned 90° or horizontal | vertical right, title horizontal above, one per quantity (A-004) |
| 2-D density | small separate hexagons (Fig 6A); large touching hexagons (S15A) | one hexagon size (A-087) |
| key position | below (most); top right outside (S11A, S12C); inside the axes (S10B, S15B); beside another panel (S2) | below or right of the panel it explains; never inside when it can be taken for data |
| key and row-label capitals | lower case (most); capitals (Fig 4B key, S18 rows); block heads "genome", "all runs" lower case vs "Named type left out", "Genomic reads" | A-006 |
| bold block heads | names (S3C, S8); sentences (Fig 2D, S6, S7); with internal IDs (S6, S14) | a head names, it does not state (A-008, A-009) |
| x-axis wording for copy number | "Copies per haploid genome" (Fig 4A, S13); "Depth relative to single-copy depth" (Fig 3A, 4B, S8); "Copies relative to single-copy depth" (S9) | the two fixed wordings only (A-013) |
| log-axis ticks | 1–2–5 with nine labels (Fig 4B); 1–3–10 (S9, S13); decades (Fig 6A, S15) | decades labelled, 2 and 5 as minors; at most six labels |
| reference-line labels | "threshold" (Fig 6A), "collapse threshold" (Fig 4B), "collapsed" (S9, S10D), "rule floor" (Fig 2A, S2B), "1 in 5" / "1 copy in 4" (Fig 4C), "chosen K" vs axis "k" (S15C) | "collapse threshold" everywhere; "1 in 5", "1 in 4"; "chosen k" |
| read fractions as text | "8/30" (Fig 4); "0 / 187" (Table S5); "25 of 61" (Table S13) | "k/n" (A-012) |
| stage wording | "cysticercus, not cultured" (Fig 1C, 5A, 6B, S14, S16, S20); "non-cultured cyst library" (S15B axis) | stage vocabulary (A-086) |
| gene and protein names | *TSOL18* italic (Fig 3A, 4A, 5, 6); "L050 (TSOL18)" roman (S9); "Tsol15" roman beside italic names (Fig 5C); *EM95* italic beside roman "EG95_1" (Fig 6C, S17) | gene or locus italic, protein roman, one class per row of labels |
| domain-family names | long, capitalised (S18); short, lower case (S20) | one display name per family (A-096) |
| two-line labels | line spacing 1.05 (most); under 1.0 (group names in Fig 1B/2C, S3B, S4, S11B, S12A) | 1.05 in rc, lint (A-005) |
| panel letters for sub-plots | unlettered inset (Fig 6A); three unlettered plots (S12B); letters for studies (S20) | every plot with its own axes has a letter; a letter is a panel |
| shapes | circle/square/triangle = libraries (GENOTYPE figures) and = data sets (S10C) | one meaning per shape per figure (A-073) |

Consistent throughout and worth saying: type sizes, line weights, spines left and bottom only, panel-letter style and
position, species order and group names, library order and names, stage order and names, the hatch for "not assessed", grey
zeros, "n = " notation, thousands separators, en dashes in ranges.

## 6. Colour, greyscale, colour-vision deficiency

- FAMILY and GENOTYPE scales are never mixed; no status colours; text is ink or grey everywhere; no transparency.
- Checked in the pipeline's grey and deutan previews (Fig 4A, Fig 6B): library marks survive greyscale through shape and
  fill. The **type strips** of Fig 6B, 6C, S17 do not: 18K, 45W and the three "nearest type" tints merge, and B has no labels
  (A-051). Bracket heads cure it.
- Two blues with two meanings in Fig 6A (A-050). The guide's known compromise (blue = family, evidence, magnitude) holds
  where a strip heading separates them; in A nothing does.
- Tints with a coloured outline ("divergent, nearest type") are a fourth visual state that appears without a key in Fig 3A
  and Fig 6A.
- Large saturated blocks: Fig S16D (lower triangle is enough).

## 7. Tables

The DOCX files could not be rendered here (LibreOffice refused to load them); judged from the DOCX XML and the Markdown.

| point | finding | fix |
|---|---|---|
| template | pandoc default: theme font, a single rule under the head, auto width; 12–16 columns on landscape A4 (A-098) | reference.docx: Arial 8 pt, top rule, head rule, bottom rule, repeated head, widths per table; open-test in the build |
| structure of Table 1 | four kinds of object in one 12-column grid; "not applicable" 67 times; kind and genotype repeated on every row (A-099) | three parts with their own columns and spanner rows |
| Tables 2, 3 | locus repeated over four rows, measure as a 15-word cell, values left-aligned; Table 3 cells of 40–80 words, process words "round-2 model", "locus L050", "membership freeze 1" (A-103) | spanner rows; one fact per cell; decimal alignment; no process words |
| italics | species italic only in species columns, not in titles, running cell text or notes; gene names roman where figures use italic (A-100) | registry-driven italics in tablelib |
| empty cells | "not applicable", "not assessed", "none" spelled out in every cell (A-101) | en dash and "NA" with one footnote; "not detected" stays |
| parts | "Part" repeated in column 1; Table S10 joins three sub-tables in 16 columns (A-102) | spanner rows; one grid per part |
| length | Tables S2, S3, S12, S13 have 718–6,302 rows as Markdown and DOCX (A-104) | XLSX/TSV only above about 60 rows |
| formats | "12356"; "33.99" per 10,000; "N50 25,815.3 kb"; "0.410" vs per cent; hyphen ranges without separators in Table S25; "x", "+/-", "PRE TAneg vs NC" in Table S26 (A-105) | tablelib formatters |
| headers and units | good: units and "(n)" are in the heads; sentence case throughout | – |
| footnotes | free paragraphs, not tied to columns; abbreviations last (good) (A-106) | superscript letters |

Legends (A-107): 300–700 words each; they define marks the figure should define and carry process words ("read team",
"frozen locus list", "module 12", "plotted-data table", "registry marks"). Shorten after the figure fixes.

## 8. Style-guide rules that proved wrong or could not be implemented

| rule | what happened | replace by |
|---|---|---|
| 2.1 main figures ≤ 180 mm | three of six are 205–210 mm by ruling L6 | keep the rule; split the figure when the content does not fit |
| 5.2 "diameter 4 pt" for all shapes | equal nominal size is not equal visual size: triangles vanish | equal inked area: size factor per shape |
| 4.4 library marks (filled/open = library) | superseded by ruling L3 (shape + colour = library; fill = method) | rewrite 4.4 to L3; add "a shape has one meaning per figure" |
| 3.4 genus abbreviations; 4.5 five species groups | superseded by L1 and by the seven groups of the consistency rules | rewrite both sections so that the guide describes the figures |
| 5.7 column heads "may be turned 45°" | no minimum pitch: heads collide at 3.4–4.2 mm | pitch ≥ 5.1 mm, else bracket heads or a turned matrix |
| 4.8.6 text on fills (and `palette.tsv`: anchor 4 white) | APCA picks white on mid blues; 8-pt knocked-out numerals at 2.5–3 : 1 | WCAG contrast, white only above 4.2 : 1 (anchor 5 upward) |
| 7.2 row label "top right inside the row" | collides with any trace above 60% of the range | outside right, centred |
| 7.2 depth ticks 0, 2, 4, 6 | Fig 3A needs 0–9 | 0, 2, 4, 6 up to ymax 7; 0, 4, 8 above; same in all locus figures |
| 7.3 arcs "from donor to acceptor", dashed with "0" | height grows with span: "no read" becomes the largest mark | arc height capped at 9 mm; zero-read junction as a flat dashed bracket |
| 7.1 collapsed tree with strips; tip pages in the supplement | with no stable backbone the tree is a comb; `tip_pages` draws no topology | when no internal split is stable: table of stable groups; Newick file as the tree; drop the tip-page rule or implement it |
| 7.4 at most three panels | Fig S6 has seven by ruling L8 | panels that share type and scale are one panel with several rows |
| 7.5 group names "under or beside the strip" | with species as columns the names need 30 mm at 45° | names in a key when the strip is horizontal |
| 7.6 dot plot "square panel, equal scales" | 18 kb against 120 kb cannot be square | equal scales required, square only for sequences of similar length |
| 7.8 "equal cell size in every block" | 23, 88, 17 and 21 genes do not fit one cell width on one page | equal cell height; cell width ≥ 2 mm; wrap the block or split the figure |
| 8.1 keys | keys inside axes (S10B, S15B); keys 190 mm from their panel (S10A); direct labels for ≤ 4 series were not used (Fig 4B has 5, S10A 5, S15B 2) | key attached to the sub-figure of its panel; no marker key inside axes; direct labels up to five lines |
| 8.3 no titles / 3.2 bold facet heading | the two rules meet in sentence heads | "a head names the object; it never states a result" |
| 9.3 lint rule 9 | text over lines and fills, and text at the page edge, pass | raster test per text artist; 1-mm margin (A-015, A-016) |

## 9. Not checked

- **Tables as laid out in DOCX**: not rendered; no judgement on line breaks, page breaks or column widths as Word shows them.
- **Paper and press**: everything was judged on screen from the 300-dpi PNG; the 600-dpi TIFFs were checked for properties
  in one file only (RGB, LZW, 600 dpi, 4,015 px wide); the SVG files were not opened; nothing was printed.
- **Colour-vision simulation**: I looked at the previews the build writes for two panels only (Fig 4A grey; Fig 6B grey
  and deutan); I did not recompute them, did not go through the other 25 figures, and did not re-run the palette validator.
- **Numbers, n, and the agreement of legends with figures**: not checked, as instructed; I read the legends of Fig 3 and 4
  only, to see what the figures leave to them.
- **Text sizes and line weights**: taken from the lint records and the validator report (8 and 12 pt only, 0 failures); not
  measured independently.
- **The lower-case panel letters of the BMC profile**: no figure exists in that profile.
- **Graphical-abstract pixel size**: the Elsevier minimum I quote (1,328 × 531 px) is from memory and was not looked up.
- **Fig S13** is a test draft and **Fig 4E** does not exist; both wait for the positive-control verdict.
- **Scripts**: I opened the module and the scripts where a fix needed a line (`fig1_design.py` 380, `fig4_copy_number.py` 52,
  446, 491, `figS14_other_gene_structures.py` 91, 184, `figS18_adhesion_census.py` 280, `figstyle/tracks.py` depth label,
  `figstyle/palette.py` `text_on`, `figstyle/semantics.py` `library_style`). For the other fixes the script and the element
  are named, not the line.
- After the final numbers land, label lengths and data ranges change: the collisions listed here must be looked at again in
  the new renders; the proposed raster test would do that on every build.
