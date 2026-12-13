# Amendments to the figure style guide

WP-STYLE, 2026-12-13. Amends `figures/style/STYLE_GUIDE.md` (read-only) after the art editor's review
(`figures/review/art_editor/REVIEW.md`, issues A-001 to A-016, section 5 consistency table, section 8 rules that proved
wrong) and records the lead's rulings that had already changed the guide. **The guide plus this file describe the
figures completely; where they differ, this file wins.** Every rule names how it is enforced: a `figstyle` function and
a lint id (`fs.lint` on the live figure, run by `fs.save`; `python -m figstyle.validate` on the files), or "review only"
with the reason. Lint ids are listed in `workflow/18_figures/figstyle/API.md` ("Amended rules").

Conventions: "ERROR" = the strict `save()` refuses the figure; "warning" = recorded in `<id>.lint.json`, read in review.

## A. The seventeen rules of the review (REVIEW.md section 8)

### 1. Height of main figures (guide 2.1)
- Old: "Main figures aim at ≤ 180 mm" (lead's ruling L6 allowed 205–210 mm).
- What happened: Fig 2, 3, 6 at 205–210 mm with panels below the guide's minimum sizes (A-025, A-032, A-048).
- **New:** a main figure (Fig1–Fig9; DECLUTTER) is at most **180 mm** high at 170 mm width; a supplementary figure at most
  **215 mm**; heights are multiples of 5 mm. Content that does not fit is split into two figures or moved to a
  supplementary figure or table; L6 is withdrawn.
- Enforced by: `fs.figure` (40–215 mm, multiples of 5), lint `1 size` (ERROR for Fig1–Fig9 above 180 mm).

### 2. Marker size (guide 5.2)
- Old: "Diameter 4 pt (markersize = 4) … 4.5 pt for open markers."
- What happened: equal nominal size is not equal ink; filled triangles carry 0.54 of a circle's ink, diamonds and
  squares 1.27–1.29 (A-001; measured in `tests/out/marker_ink.tsv`).
- **New:** every marker carries the ink of the circle of its nominal size. Size factor per shape: filled ▲ ▼ × 1.30,
  ◆ ■ × 0.90; open ▲ ▼ × 1.00, ◇ □ × 0.80; ● × 1. Nominal sizes stay 4 pt (filled), 4.5 pt (open), 3 pt (dense);
  nothing under 2.5 pt. Measured ink of the five library marks lies within ±5 % of the circle (filled 1.00–1.01,
  open 1.00–1.03).
- Enforced by: `fs.shape_size` inside `library_style`, `dots`, `strip`, `FamilyClass/Level.marker_kw`, every key handle;
  lint `4 marker-shape` (a ▲ ▼ ◆ ■ drawn at a nominal circle size = ERROR); test `test_marker_ink_equal_within_5_percent`.

### 3. Library marks (guide 4.4; lead's ruling L3)
- Old: "Hue is the genotype; marker shape and fill are the library."
- What happened: GA IIx ● and HiSeq paired-end ● were one mark in greyscale; fill was needed for the method.
- **New:** a library is **shape + colour**: 454 Titanium ▲ ink; GA IIx ◆ olive; 454 GS20 pool ▼ ink; HiSeq paired-end
  ● plum; HiSeq mate-pair ■ plum; Peruvian genotype 2 ▲ n500; Zambian genomic run ● n500; Zambian egg libraries
  ■ n500. Fill is free for the method (read depth filled, k-mers open) and for zero reads; default filled for the five
  interpretable libraries, open for the other four. **A shape has one meaning per figure** (A-073).
- Enforced by: `fs.library_style` (registry); review only for "one meaning per shape" (the meaning of a shape is not
  machine-readable).

### 4. GA IIx and ranges (lead's ruling L4)
- **New:** no drawn or printed range across libraries includes GA IIx; it is its own flagged mark; every range names
  its library set ("three Illumina libraries", "five interpretable libraries").
- Enforced by: review only (which libraries a range covers is a property of the data, not of the drawing);
  `fs.library_points` draws the range over the libraries it is given.

### 5. Species names and groups (guide 3.4, 4.5; lead's ruling L1)
- Old: "*Hyd. taeniaeformis*, *Hym. microstoma*, *Mes. corti* …"; five species groups.
- **New:** only *Taenia* and *Echinococcus* are abbreviated (*T. solium*, *E. granulosus*); every other genus is
  written in full. Seven groups in this order and wording: *Taenia*, other Taeniidae, other cestodes, trematodes and
  monogeneans, free-living flatworms, outgroups, hosts. Figures use the short form; *T. solium* is **bold italic** in
  every figure text (A-014).
- Enforced by: `fs.names` (`SPECIES_ROWS`, `species_short`, `GROUPS`) → `semantics`; wording rule `genus_abbreviation`;
  lint `10 names` (full binomial of a *Taenia* / *Echinococcus* species in a figure) and `10 focal-species`.

### 6. Genus rule for type colours (lead's ruling L5)
- **New:** EG95 type applies to *Echinococcus*, oncB type to *Hydatigera* only; a *Taenia* gene model without a
  rule-based named type is "OAF, unnamed"; "divergent, nearest type X" tints only where X applies to the genus.
- Enforced by: review only (genus of a model is data); the tint comes only from `fs.divergent` / `family_of`.

### 7. Rotated column heads (guide 5.7)
- Old: "column heads of a matrix may be turned 45°, anchored at their start."
- What happened: heads at 3.4–4.2-mm pitch touch (baseline distance pitch × 0.707 < 3.4 mm line) (A-002, A-017, A-019).
- **New:** 45° column heads need a **pitch ≥ 5.1 mm**; below that, **bracket heads** over groups of columns (one
  horizontal head per group) or a turned matrix. One orientation: **+45°, anchored at the start**; −45° (reading
  downward, A-091) is not used. A head that fits its column (width ≤ pitch − 1 mm) is horizontal.
- Enforced by: `fs.column_heads` (raises below 5.1 mm), `fs.bracket_heads`; lint `9 rotated-heads` (measures the pitch
  of every rotated label on the live figure; any rotation other than 0, 90 and +45° = ERROR).

### 8. Text on fills (guide 4.8.6; `palette.tsv` column `text_on_fill`)
- Old: "A label inside a fill is white on all seven hues, on n700 and on sequential anchors 5–9"; palette marks anchor 4
  white (APCA).
- What happened: 8-pt white numerals on mid blues at 2.5–3.1 : 1 (A-003).
- **New:** white text only where its WCAG contrast with the fill is **≥ 4.2 : 1** (seq_blue anchors 5–9; blue, plum,
  olive, brick, n700, ink); ink everywhere else (anchors 0–4, orange, teal, lavender, n500 and lighter). Dark text needs
  ≥ 3 : 1. The `text_on_fill` column of `palette.tsv` is superseded.
- Enforced by: `fs.text_on`, `heatmap(annotate=)`, `species_matrix`; lint `9 text-contrast` (raster: any text on a
  uniform fill below the threshold = ERROR).

### 9. Depth-row label (guide 7.2)
- Old: "Row label top right inside the row, two lines: genotype, platform."
- What happened: collides with any trace above 60 % of the range (A-030, crop `Fig3_A_label_collision.png`).
- **New:** the library label stands **outside the row at the right**, two lines, vertically centred on the row; the
  same form in every locus figure and k-mer row stack.
- Enforced by: `LocusFigure.depth`, `kmer_rows`; lint `9 raster-ink` finds any label a trace runs through.

### 10. Depth ticks and row height (guide 7.2)
- Old: "all rows share one y range with ticks 0, 2, 4, 6 … Row height 12–16 mm."
- What happened: Fig 3A needed 0–9 and used 0, 4, 8 at 10.4 mm; S8 used 0–6 at 12 mm (A-010, A-032; L7).
- **New:** ticks **0, 2, 4, 6 up to ymax 7; 0, 4, 8 above**; one ymax for all depth rows of a figure; depth rows
  **≥ 12 mm**; reference line at 1 drawn over the fill. L7 is withdrawn.
- Enforced by: `LocusFigure.depth` / `depth_ticks`; lint `13 min-size` (row < 12 mm = ERROR), `13 depth-rows`
  (two ymax in one figure).

### 11. Splice arcs (guide 7.3)
- Old: "Splice arcs … from donor to acceptor … A junction of the model with no spliced read is a dashed arc with '0'."
- What happened: arc height grew with span, so "no read" became the largest mark (A-045); a count sat between two arcs
  (A-044).
- **New:** arc height by **nesting level 3, 6.2 and 9 mm, never more than 9 mm**; a junction with **zero reads is a
  flat dashed bracket 1.5 mm** from the model with "0", never an arc; a count never stands between two arcs.
- Enforced by: `GeneStructure.splice_arcs` (`height_pt` above 9 mm → lint `13 min-size`); lint `9 raster-ink` (a count
  touching an arc). `gene_model_draw.py` (WP-8) must follow the same rule: review.

### 12. Collapsed tree (guide 7.1)
- Old: "Main figure: collapsed tree … Supplement: PDF pages of at most 60 tips."
- What happened: with no stable backbone the tree is a comb; `tip_pages` draws no topology (A-062).
- **New:** when no internal split above the groups is stable, draw a **table of stable groups** (rows in type order,
  n, presence dots, published names) and deposit the Newick file as the tree; the tip-page rule is dropped.
- Enforced by: review only (stability is an analysis result; `collapsed_tree` already refuses unstable clades).

### 13. Panels per figure (guide 7.4)
- Old: "At most six rows per panel and three panels per figure" (L8 allowed seven).
- **New:** panels that share type and scale are **one panel with several rows** (one scale bar); at most six rows per
  array panel. L8 is withdrawn.
- Enforced by: `array_plot` (> 6 rows raises); review for merging panels.

### 14. Species-group names (guide 7.5)
- Old: "Species-group strip … with group names under or beside the strip."
- What happened: 45° group names take 30 mm (A-092); the strip stood after the last column (A-023).
- **New:** the seven species groups have **seven distinct neutral steps** in registry order, each with a 0.35-pt n700
  edge: *Taenia* ink, other Taeniidae n700, other cestodes n500, trematodes and monogeneans n300, free-living flatworms
  n200, outgroups n100, hosts white; every group has its own swatch and its own key entry (no merged entries). Group
  names are horizontal (one or two lines) under their bracket; if a name does not fit its run the
  names go into a **key of the strip** — never turned. The strip stands between the names and the cells.
- Enforced by: `group_brackets` (no turned names; records the key as required), `species_matrix` draws the key,
  `fs.group_key_handles`; lint `8 key-missing`. `species_matrix(species_as="columns")` draws the strip between the
  column heads and the cells (`fs.group_strip_top`) and the names as a key: enforced, no longer review.

### 15. Dot plots (guide 7.6)
- Old: "Square panel, equal scales."
- **New:** equal scales always; square only for sequences of similar length; feature strips 0.8 mm outside the axes.
- Enforced by: `dot_plot` (`set_aspect("equal")`, strips outside); review for the panel shape.

### 16. Expression heat maps (guide 7.8, 5.6)
- Old: "equal cell size in every block."
- What happened: 23, 88, 17 and 21 genes do not fit one cell width (cells of 0.55–1.1 mm, A-095, A-048).
- **New:** equal cell **height**; cell width **≥ 2 mm** (wrap the block into rows, or split the figure); labelled rows
  ≥ 3.6 mm apart; numerals only in cells ≥ 6.5 × 3.6 mm with ≤ 4 characters (`compact_num`: 1.2k).
- Enforced by: `heatmap(wrap=k)`; lint `13 min-size` (cell < 2 mm, labelled rows < 3.6 mm = ERROR).

### 17. Keys (guide 8.1)
- Old: "A panel with two or more series has a key or direct labels; with four series or fewer, direct labels are
  preferred."
- What happened: keys inside axes (S10B, S15B), 190 mm from their panel (S10A), direct labels not used (A-039, A-071,
  A-075, A-085).
- **New:** a key is attached to the **sub-figure of its panel, below or right** of it; **no marker key inside an axes**
  and no key on a data area; **direct labels for up to five lines**; a key shows **exactly the marks that occur**
  (shape, fill, colour) (A-094); one key entry per colour (rule 25).
- Enforced by: `fs.key` / `fs.legend` / `legend_outside` (Axes → its sub-figure; other positions refused),
  `fs.direct_line_labels`; lint `8 key-inside`, `8 key-position`, `8 key-handles` (ERROR for module-built keys,
  warning for hand-built ones).

### 18. Heads (guide 8.3 "no titles", 3.2 "bold facet heading")
- What happened: the two rules met in sentence heads ("45W/Tso31 array shared among *Taenia* species", A-008).
- **New:** **a head names the object; it never states a result** (at most 8 words, no finite verb); the statement goes to
  the evidence column or the legend.
- Enforced by: lint `10 head-statement` (warning: a bold head with a verb of the list or > 8 words) — the judgement
  "states a result" is semantic, so the warning is read in review.

### 19. Lint rule 9 (guide 9.3) — the blind spot (A-015, A-016)
- Old: "Text bounding boxes do not overlap each other, and no text overlaps a marker or leaves the canvas."
- What happened: text over lines and fills and text at the page edge passed (Fig 1B/C, 2A/B, 3A/B, 5A, S9, S10B, S15B).
- **New:** a **raster test per text artist**: the figure is rendered at 300 dpi without text (lines, arcs, patch edges,
  markers, hatch, fills) and each text alone; a text whose glyphs come within **1 pt** of non-uniform non-text ink is an
  ERROR; text on a uniform fill (cell, band) passes if its contrast passes (rule 8); glyphs of two texts within
  **0.5 pt** are an ERROR. **Text ≥ 1 mm and other ink ≥ 0.5 mm inside the page.** Layout and lint use the PDF's
  font metrics (`text.hinting` off, 300 dpi); page pad 1.3 mm. The file validator repeats the test on the saved PDF
  (Ghostscript with and without text; words within 0.5 pt of other ink), so a figure cannot pass by skipping `save`.
- Enforced by: lint `9 raster-ink`, `9 raster-text`, `9 text-contrast`, `9 margin` (`figstyle/raster.py`);
  validate check 13 `collisions`. Exemption only per text with `fs.allow_on_ink(text, reason)` (warning).

## B. Cross-figure consistency (REVIEW.md section 5)

20. **Library marker size** — rule 2. Enforced: `shape_size`, lint `4 marker-shape`.
21. **Line spacing** of every multi-line text **1.05** (guide 3.2 said so; under 1.0 occurred, A-005). Enforced:
    `fs.use()` makes 1.05 the default of every Text; lint `2 line-spacing` (ERROR). Lines of ONE text must not touch:
    at 1.05 matplotlib's line boxes ('lp' ascent + descent) are 5 % apart, so ordinary descenders and ascenders keep
    >= 1 px (0.24 pt) at 300 dpi; glyphs outside those boxes (an accent over a capital, a low underscore, brackets) can
    touch: ERROR `9 raster-text` ("lines i and i+1").
22. **One capitalisation rule** (A-006): axis titles and bold block heads in sentence case with a capital; key entries,
    row and column labels start in lower case unless they begin with a proper noun or a registered name (genus,
    genotype adjective, library, type, acronym; `figstyle/data/proper_nouns.tsv`). Enforced: lint `10 capitals` (ERROR);
    a missing proper noun is added to the file with its reason. A label that starts with an italic registered name
    (species, genus, gene: "*Tso31*-like locus") starts with a proper noun.
23. **Heads name, never state** — rule 18.
24. **No process words and no internal IDs** in figures, legends or tables (A-009): "round-0/1/2", "freeze", "frozen
    rule/margin/list", "module", "registry", "read team", "plotted-data table", "test draft"; IDs SG…, L000, O000,
    HMN_…, N7(.HOG), OG… and HOG…, snake_case. Exception: a **supplementary** figure may print an identifier that its
    **companion table** prints (column `companion_table` of `figures/FIGURE_SET_FINAL.tsv`, a table key resolved to the
    current table id; never by equal number; no companion, no identifier) (`figstyle/data/supplementary_id_allowlist.tsv`; a test checks that the
    table holds it). Enforced: wording rules `process_word`, `internal_id`, `snake_case` (figure, legend, table);
    plotted-data values: warning `10 data-wording`. The list is generated from the KEY columns of the
    companion tables by `python -B -m figstyle.make_id_allowlist`. The species context of species-specific rules
    comes from the text itself or `fs.declare_species(text_or_axes, tag)`, never from another text of the axes.
25a. **Studies** have one registry form ("Sadlowski et al. 2021"; `figstyle/data/studies.tsv`): `fs.names.study(code)`
    in figures, `textlib.study_name` in tables and legends; "Author YEAR" without "et al." where the registry has it is
    refused by `names.check` (lint `10 names`; wording findings in legends and tables).
25. **One name per class** (A-007, A-055, A-096): ONE registry, `figstyle.names` (importable without matplotlib; used
    by `semantics`, `textlib`, tables, legends). Per class: label, short (axes), long (keys, first caption use), key
    entry. Shared colours have ONE key entry — **"45W/Tso31 type", "EG95/oncB type"** — and are told apart by direct
    labels; **"oncA-like FnIII group"** (keys) / **"oncA-like"** (axes); one display name per adhesion-domain family
    (`ADHESION_FAMILIES`: "TSP1-repeat proteins", "Ig-superfamily proteins", "LDL-receptor class A proteins" …, for
    Fig S18, S20 and Table S19); stage, library, genotype and species names as in consistency_rules. Enforced:
    `fs.key("FAMILY")` merges pairs; `names.check` inside the wording check → lint `10 names` (figures), wording findings
    in legends and tables.
26. **Gene, locus, transcript italic; protein roman; one class per row of labels** (S-048, A-046). Enforced: `fs.gene`,
    `fs.protein`, `set_tick_labels(kind=)` against the nomenclature table; lint `10 gene-protein` (italic genes and roman
    proteins in one row of tick labels). Italic species and genus names are not gene names.
27. **Copy-number axis**: only "Copies per haploid genome" or "Depth relative to single-copy depth" (A-013).
    Enforced: `names.COPY_AXES`; lint `10 copy-axis`, `10 names`.
28. **Fractions** as "k/n" without spaces; a 0/n row may carry its bound: "0/122 (at most 3.1%)" (A-012, S-042).
    Enforced: `fs.frac`, `binomial_row`, `nested_bars`; wording rule `fraction_kn` ("25 of 61", "0 / 187").
29. **Log axes**: decades labelled with plain numbers, 2 and 5 as unlabelled minor ticks, at most six labels; 1–2–5
    only on an axis showing fewer than two decades. Enforced: `fs.text.plain_log_axis`; lint `10 log-ticks`.
30a. **Key numbers that are ranges or texts** are cited by key, never parsed: `fs.numbers.rng(key)` ("0.497–0.503",
    status "range"), `fs.numbers.text(key)` (status "text" / "set"), both recorded in `<id>.lint.json`; the stale check
    compares after removing thousands commas and thin spaces, with en dash = hyphen.
30. **Reference-line labels** — one name per line: "collapse threshold" (line at 1.5), "1 in 5", "1 in 4", "chosen k",
    "rule floor" (with the rule used in this study in the legend), "single-copy depth", "range of single-copy
    controls". Enforced: `fs.ref_label(key)`; `names.check` refuses "1 copy in 4", "chosen K", "frozen rule".
31. **Stage vocabulary** of consistency_rules section 5 ("cysticercus, not cultured", never "non-cultured cyst").
    Enforced: `names.TSOL_STAGES` → `stage_label`; `names.check`.
32. **Depth rows** — rules 9, 10. **Genes in locus rows** always as exon–intron glyphs, never a span box (A-034,
    A-068); a "divergent, nearest type" tint always with its key entry or direct label. Enforced:
    `LocusFigure.genes` (+ `gene_handles`); lint `8 key-missing`. Whether a span box hides known exons: review (the
    module draws the exons it is given).
33. **Gene models**: the model supported by the spliced reads filled in its **FAMILY colour**, every rival **open with a
    0.75-pt ink edge**, the same meaning in main and supplementary figures; evidence class is never the box fill but a
    separate mark (A-011, A-083, A-043). Enforced: `GeneStructure.model(style="supported"|"rival", evidence=)`;
    review for figures drawn by `gene_model_draw.py`.
34. **Family loci in arrays**: 3-mm boxes over the anchors, never narrower than 0.75 pt; "reversed" as "←" in one fixed
    place left of the track, with a key entry (A-026, A-027, A-065). Enforced: `array_plot`, `fs.reversed_handle`.
35. **Junction panel** (A-031): junction classes head-to-tail, unit-to-flank, inverted flank-unit, to another contig and
    **to unassembled sequence** (ink, dash-dot, its own key entry); a row heading names the quantity; arcs at fixed depths per class (head-to-tail 6 mm,
    unit-to-flank 10 mm, inverted 14 mm); junctions that leave the contig are stubs with the label directly below;
    no diagonal leaders. Enforced: `LocusFigure.junctions(heading=)`; lint `10 junction-heading`, `9 raster-*`.
36. **Colour scales**: **one colour scale per quantity per figure**, one colour bar per quantity, **vertical at the right
    of the panel group, 2.5 × ≤ 30 mm, title horizontal above the bar** (A-004, A-047). Enforced: `fs.scale` (figure
    registry), `colourbar` (vertical only); lint `8 colour-scale` (two norms or two bars for one quantity, a horizontal
    bar, a turned title = ERROR).
37. **2-D density**: one hexagon size, **2.2 mm**, in every figure; vertical colour bar (A-087). Enforced: `density`
    (`HEX_MM`); lint `14 hexagon`.
38. **Key position** — rule 17.
39. **Panel letters**: every plot with axes of its own (inset, sub-plot) has a letter; a letter names a panel, never a
    study (A-049, A-078, A-095). Enforced: lint `11 letters` (warning for an unlettered axes with its own tick labels;
    `fs.subpanel` declares rows that belong to a lettered panel); "letters name panels": review.
40. **Shapes**: one meaning per shape per figure — rule 3 (review).
41. **Minimum sizes**: depth rows 12 mm, cells 2 mm, labelled rows 3.6 mm (pitch between the label anchors), markers 2.5 pt, **x–y data area ≥ 35 mm**
    in both directions unless declared `fs.compact(ax, reason)` (the reason goes into the lint json).
    Enforced: lint `13 min-size`, `4 line-width` (markers).
42. **Cell marks**: zero, not detected, not assessed and **not applicable** (genus rule) are four different marks.
    Enforced: `heatmap(not_applicable=)`, `key_handles("CELL")`.
43. **Small groups and large groups**: every point up to n = 49 (rank-ordered spread, coincident values side by side);
    from n = 50 an open box with outliers (A-060, A-080). Enforced: `fs.strip`.

## C. Not enforced by machine (review only)
Rules 4, 6, 12, 13 (merging), 15 (shape), 18 (semantics of a head; warning only), 32 (hidden exons), 33 (for
`gene_model_draw.py`), 39 (letters naming studies), 40 (meaning of a shape): each depends on what the data or the
drawing *means*, which the figure object does not carry. Also not checked: the wording of a statement in a legend
against the figure, and print behaviour on paper.

## D. Conflicts noted for the lead
- `figures/FIGURE_SET_FINAL.md` lists heights of 172–176 mm; the guide (2.1) and `fs.figure` require multiples of
  5 mm (175 or 180 mm). Not changed here.

## E. Follow-up (2026-12-13, after the figure work packages)
Coders' reports fixed in the module: row pitch from label anchors; italic genus not a gene; species context per text;
stale check normalises "5,363"; `LocusFigure.bracket` label 5.5 pt above the row (passes its own raster test); italic
registered names at the start of a label; lines of one text touching; wording rule "amplified" only for copy number
(amplified gene, locus, family, copy, unit, region, array — "amplified libraries" passes); `fs.numbers.rng` /
`fs.numbers.text`; species-group strip of `species_matrix` (columns) between heads and cells with a key (rule 14);
generated supplementary-ID allow-list (rule 24).

Follow-up 2: seven distinct group steps (rule 14); companion-table allow-list and HOG identifiers (rule 24); junction
class "to unassembled sequence" (rule 35); study names (rule 25a).

## F. Budgets of the declutter round (workflow/18_figures/redesign/DECLUTTER.md, binding; lint `15 budget-*`)
Counts per figure go into `<id>.lint.json` under `budget`; `python -m figstyle.budget <lint.json ...>` prints one line per
figure (panels, words, longest annotation, key entries, smallest data area, gutter, PASS / FAIL).
44. **Panels**: main figures (Fig1–Fig9, extras) at most 3 lettered panels (a figure without letters counts 1); a 4th only
    when declared `fs.small_panel(ax, shares_axis_with=neighbour)`; supplementary figures at most 4. `15 budget-panels`.
45. **Gutters** between the tight boxes of neighbouring lettered panels at least **8 mm** (`fs.figure(..., gutter_mm=8)`,
    `fs.subfigures(..., gutter_mm=8)`; a declared small panel may sit closer to the panel it shares an axis with).
    `15 budget-gutter`.
46. **Data areas** of a main figure at least **60 × 45 mm**, unless `fs.compact(ax, reason)` with reason schematic, strip,
    track, inset or key (another reason is accepted and reported as a warning). `15 budget-area`.
47. **Words**: the counted texts (all except axis titles, tick labels, category / row / column names — tick labels,
    `column_heads`, `bracket_heads`, row-label helpers, `fs.category_label(text)` —, colour-bar titles, panel letters and
    pure numbers / units) total at most **40 words** in a main figure, **60** in a supplementary figure, **25** in an
    extra; the counted texts are listed in the lint json. `15 budget-words`.
48. **Annotations** at most **4 words**; key entries at most **3** (`fs.key(..., short=True)` gives platform labels for
    libraries); bold panel / block heads at most **5**. `15 budget-annotation`.
49. **Keys**: at most **5 entries** per key (ERROR); more than one key in a figure is a warning listing them.
    `15 budget-key`.
50. **No sentences**: a counted text with a finite verb of the list, ending with a full stop or holding a ';' clause is an
    ERROR ("sentence in figure"); results, definitions, caveats and method notes go to the legend. `15 budget-sentence`.
51. **Printed numbers in main figures**: no k/n and no "(at most x%)" (`binomial_row(..., show_counts=False)`); at most 6
    numeric annotations per axes; a matrix at most 12 rows × 6 columns (its numerals are allowed). `15 budget-numbers`.
The module galleries `tests/demo_*.py` (FigS9xx) record the budget without enforcing it.
