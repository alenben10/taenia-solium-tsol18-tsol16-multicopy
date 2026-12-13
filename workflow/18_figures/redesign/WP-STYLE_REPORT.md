# WP-STYLE report — amended style rules, implemented and enforced in `figstyle`

2026-12-13. Rules: `figures/STYLE_AMENDMENTS.md` (sections 1–43). Reference: `figstyle/API.md` ("Amended rules").
Tests: `cd workflow/18_figures && PYTHONDONTWRITEBYTECODE=1 nice -n 10 python -B -m pytest -q -p no:cacheprovider tests`
→ **248 passed** (test_figstyle 210, of which 73 new; infrastructure 38). Demos `tests/demo_*.py` → `tests/out/FigS901–910`
all pass the strict lint; `tests/demo_marker_ink.py` → `tests/out/marker_ink.png/.tsv`.

## 1. Review issues A-001 … A-016 (also filled in `figures/review/RESPONSE.tsv`)
| issue | implemented how | lint id | test |
|---|---|---|---|
| A-001 | `_state.shape_size` in `library_style`, `dots`, `strip`, class `marker_kw`, key handles; filled ▲▼ ×1.30, ◆■ ×0.90, open ◇□ ×0.80 (measured: ink 1.00–1.03 of the circle; the proposed ×1.35 gives +8 %) | `4 marker-shape` | `test_marker_ink_equal_within_5_percent`, `test_marker_shape_lint` |
| A-002 | `column_heads` (+45° only at ≥ 5.1 mm, else raises), `bracket_heads`; pitch measured on every rotated label | `9 rotated-heads` | `test_column_heads_pitch_and_bracket_heads`, `test_rotated_heads_lint_pitch_and_direction` |
| A-003 | `text_on` by WCAG (white ≥ 4.2 : 1, anchors 5–9); `palette.contrast` | `9 text-contrast` | `test_text_on_by_wcag_and_contrast_lint` |
| A-004 | `fs.scale` figure registry (`Scale.colourbar`); `colourbar` vertical only, title horizontal above | `8 colour-scale` | `test_colour_scale_registry_and_lint` |
| A-005 | `rc.install_linespacing` (1.05 default of every Text) | `2 line-spacing` | `test_line_spacing_default_and_lint` |
| A-006 | capitalisation rule; `data/proper_nouns.tsv` | `10 capitals` | `test_capitals_rule` |
| A-007 | `figstyle.names` (one registry; `key_label`), FAMILY key one entry per colour, `names.check` in the wording check | `10 names` | `test_family_key_one_entry_per_colour`, `test_names_registry_is_pure_and_shared` |
| A-008 | heads name, never state (verb list, > 8 words) | `10 head-statement` (warning) | `test_head_statement_warning` |
| A-009 | wording rules `process_word`, `internal_id` (all figures), `supplementary_id_allowlist.tsv`; data values | `10 wording`, `10 data-wording` (warning) | `test_process_words_ids_fractions_and_names_refused`, `test_supplementary_id_allowlist_entries_are_in_their_tables` |
| A-010 | `LocusFigure.depth`: label outside right, `depth_ticks`, one ymax, ≥ 12 mm | `13 min-size`, `13 depth-rows` | `test_depth_rows_outside_labels_ticks_and_height` |
| A-011 | `GeneStructure.model(style="supported"/"rival", evidence=)` | review (gene_model_draw.py) | `test_splice_arcs_capped_zero_flat_and_model_styles` |
| A-012 | `fs.frac(k, n, upper=)`, `binomial_row`, `nested_bars`; rule `fraction_kn` | `10 wording` | `test_copy_axis_wording`, `test_text_helpers_requested_by_the_briefs` |
| A-013 | `names.COPY_AXES` | `10 copy-axis`, `10 names` | `test_copy_axis_wording` |
| A-014 | bold italic *T. solium* everywhere; full binomials refused | `10 focal-species`, `10 names` | `test_focal_species_bold_italic` |
| A-015 | raster margin (text 1 mm, ink 0.5 mm); page pad 1.3 mm; PDF metrics (hinting off, 300 dpi) | `9 margin`, validate `collisions` | `test_raster_text_over_line_and_fill` |
| A-016 | `figstyle/raster.py`: live test (no-text render + glyph mask per text, 1-pt touching, uniform-fill tolerance) and file test (Ghostscript ±`-dFILTERTEXT`) | `9 raster-ink`, `9 raster-text`, validate 13 | `test_raster_test_finds_old_depth_label_collision`, `test_validate_raster_check_is_independent_of_save_lint` |

Module parts of other issues: A-026/027/065 `array_plot` (0.75-pt minimum, fixed "←", `reversed_handle`); A-031 `LocusFigure.junctions(heading=)`
(fixed depths 6/10/14 mm, stubs, `10 junction-heading`); A-035 dot-plot strips 0.8 mm outside; A-039/075 `direct_line_labels`;
A-044/045 `splice_arcs` (3/6.2/9 mm, flat "0" bracket); A-060/080 `strip` (spread, box from n = 50); A-071/085/094 `8 key-inside`,
`8 key-handles`; A-087 `density` 2.2-mm hexagon (`14 hexagon`); A-092 group names into a key; A-096 `names.ADHESION_FAMILIES`.
WP-STYLE requests (redesign/WP-STYLE_requests.md): 1–14, 16–24 done; 15 rule set here, implemented in figstyle (WP-8 owns
`gene_model_draw.py`); 25 `results/read_based/r2_key_numbers.tsv` registered in `numbers_tables.tsv` (status "ok; …" accepted,
no new key conflicts); 26 the validator and the height rule accept Fig7, Fig8, FigS21+ (figio not touched).

## 2. Amended rules → enforcement (STYLE_AMENDMENTS numbering)
Machine-enforced: 1 (`1 size`), 2, 5, 7, 8, 9, 10, 11, 14, 16, 17, 19, 20–22, 24–31, 34–37, 39 (warning), 41–43.
Review only (meaning, not drawing): 4 (which libraries a range covers), 6 (genus of a model), 12, 13 (merging panels), 15 (panel
shape), 18 (semantic part; warning only), 32 (span box that hides known exons), 33 for `gene_model_draw.py`, 39 (letters naming
studies), 40 (one meaning per shape).

## 3. Survey: the NEW lint on the 27 current figures
`redesign/wp_style_survey.py` ran every script with `FIG_DRAFT=1`, `FIG_LINT_REPORT_ONLY=1` and `FIG_LINT_REPORT_DIR=
figures/review/wp_style_survey/` (figio status writing off; final/, draft/, status/ untouched; TIFF/SVG deleted afterwards).
Files: `survey_findings.tsv` (every finding), `survey_counts.tsv`, `survey_runs.tsv`, `validate_stdout.txt`, `logs/`.
Error counts by rule group (size = 1 size; sp = 2 line-spacing; mk = 4 marker-shape; cs = 8 colour-scale; key = 8 key-*;
ras = 9 raster-ink/raster-text/text-contrast/margin; box = old 9 overlap; rh = 9 rotated-heads; nm = 10 names/focal-species/
copy-axis/gene-protein; wd = 10 wording; cap = 10 capitals; log = 10 log-ticks; min = 13 min-size; hx = 14 hexagon):

| figure | size | sp | mk | cs | key | ras | box | rh | nm | wd | cap | log | min | hx | errors | warn |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| Fig1 | | | | | | 2 | | 10 | | | 3 | | 1 | | 16 | 0 |
| Fig2 | 1 | | 1 | | 2 | 3 | 1 | | | | 2 | | 3 | | 13 | 3 |
| Fig3 ¹ | 1 | | | | 1 | 10 | 2 | | 3 | | | | 5 | | 22 | 4 |
| Fig4 ² | | | | | | 1 | | | | | | | | | (1) | – |
| Fig5 | | | 2 | | 1 | 6 | | | | | | | | | 9 | 0 |
| Fig6 ² | | | | | | 1 | | | | | | | | | (1) | – |
| GraphicalAbstract | | | | | | | | | | | 3 | | | | 3 | 0 |
| FigS1 | | | | | | | | | | | | | | | 0 | 1 |
| FigS2 | | | 1 | | 1 | 1 | | | 2 | 3 | | | 20 | | 28 | 1 |
| FigS3 | | | | | 1 | 2 | 2 | | 5 | | | | 1 | | 11 | 0 |
| FigS4 | | | | | 1 | | | | | | | | | | 1 | 1 |
| FigS5 | | | | | | | | | | 1 | | | | | 1 | 1 |
| FigS6 | | | | | 1 | | | | | 10 | 3 | | | | 14 | 17 |
| FigS7 | | | | | 1 | | | | | | | | | | 1 | 4 |
| FigS8 | | | | | 1 | | | | | | | | 10 | | 11 | 0 |
| FigS9 ³ | | | | | | | | | 4 | 126 | 1 | 4 | 2 | | 137 | 0 |
| FigS10 | | | 2 | | | | | | 2 | | | | 1 | | 5 | 0 |
| FigS11 ³ | | 5 | | | | 3 | 50 | 50 | 1 | 6 | | | 3 | | 118 | 1 |
| FigS12 | | 10 | | | 2 | 5 | 25 | | 5 | | | | 4 | | 51 | 4 |
| FigS13 | | 7 | 1 | | | | | | | | | | 3 | | 11 | 0 |
| FigS14 | | | 1 | | | | | | 6 | 3 | | | | | 10 | 2 |
| FigS15 | | | | 2 | | 1 | | | 2 | | | 1 | | 1 | 7 | 1 |
| FigS16 | | | | | 2 | 2 | 2 | | | | 2 | | | | 8 | 0 |
| FigS17 | | | | 2 | | 4 | | 2 | 5 | | | | 4 | | 17 | 0 |
| FigS18 ² | | | | | | 0 | | | | | | | | | (0) | – |
| FigS19 | | | 1 | | | | | | | 30 | | 3 | 3 | | 37 | 1 |
| FigS20 | | | | 6 | | | | 13 | 5 | | | | | | 24 | 4 |

¹ Fig 3's own size check refuses the 1.3-mm page pad (overfull at 210 mm, rule 1); surveyed with the old 0.53-mm pad.
² Scripts fail on concurrent changes outside WP-STYLE (Fig 4 / S18: `tables/table2.py`, `tableS19.py` removed by the tables
rewrite; Fig 6: NaN in `n_introns`); only the file-level raster test of `figures/draft/<id>.pdf` (validate check 13) is shown.
³ Fig S9 and S11 from the previous survey run (06:05, same rules except the later raster/key refinements); in the final run
(06:22) their inputs had changed under them (KeyError 'locus', missing column 'fraction').

The reviewer's collisions are found: Fig 1B/1C (`9 rotated-heads` ×10; `9 raster-ink` on "assembly built from the reads"),
Fig 2A ("29.8 bits …" on the y title, `9 raster-text`), Fig 3B (labels on arcs and on each other), Fig 5A ("440" between two arcs)
and the Fig 5C name leaders, Fig S9 (rows 2.7 mm, `13 min-size`), Fig S15B ("spliced-matched" on the axis + key in the axes).
Fig 3A is cured by the module (labels outside); Fig S10B was already redrawn with direct labels by its script; Fig 2B's top
labels no longer reach the page edge with the new pad. No raster finding on FigS1, S4, S5; on S2, S3, S16 only the page margin
(texts placed outside the layout), i.e. no false positive. Validator on the survey PDFs: 9 figures fail check 13 `collisions`
(all of them in the list above). Time: 1–6 s per figure including the raster test (27 figures in 97 s).

What the coders must cure, in one line each: main figures > 180 mm (Fig 2, 3); 45° heads below 5.1 mm (Fig 1, S11, S17,
S20); depth rows < 12 mm (Fig 3, S8); text on ink (Fig 1, 2D, 3, 5, S12, S15, S17); IDs and process words (S6, S9, S11,
S14, S19, S2 "frozen rule"); names (45W/Tso31 and EG95/oncB variants in S3/S17, "EG95_1", adhesion-family names in S20,
full binomials in S14, copy-number hybrid in S9); colour bars (S15, S17, S20); line spacing (S11, S12, S13); x–y areas
< 35 mm without `fs.compact` (S2 small multiples, S12, S13, S17, S19); raw-size triangles/diamonds (Fig 2, 5, S2, S10,
S13, S14, S19); capitals ("Named loci", "genome", bold heads in Fig 1/GA, S6, S16); log axes 1–3–10 / 1–2–5 (S9, S13, S15, S19).

## 4. API changes a figure coder must know (old call → new call)
- `fs.MS` etc. in raw `ax.plot(marker="^", markersize=fs.MS)` → `fs.dots(..., marker=)` / `**fs.library_style(acc)` /
  `fs.shape_size(m, fs.MS)`; pass nominal sizes only.
- `heatmap(col_labels=..., rotate_cols=45)` at < 5.1 mm → `fs.bracket_heads(ax, groups)` or a turned matrix; new heads via
  `fs.column_heads`. Never `rotation=-45`.
- `colourbar(..., orient="h")`, per-block norms → `sc = fs.scale(fig, "Mean TPM", 0, vmax_all)`; `heatmap(..., norm=sc)`;
  `sc.colourbar(parent, ax, ticks=)`.
- `density(ax, x, y, gridsize=n)` → `density(ax, x, y)`.
- `LocusFigure.genes(..., show_exons=...)` → always exons; use `loc.gene_handles` in the key when a tint is drawn.
- `loc.junctions(pairs)` → `loc.junctions(pairs, heading="Junction copies per haploid genome (95% interval)")`;
  `(from, None, label, "other_contig")` for a junction that leaves the contig.
- `gs.model(m, row, style="filled"/"open")` → `style="supported"/"rival"`, `evidence=` for a separate mark;
  `splice_arcs(..., height_pt=...)` → omit (levels 3/6.2/9 mm).
- `ax.legend(...)` inside axes → `fs.legend(panel_ax_or_subfig, handles, where="lower center" | "right …")`;
  up to five lines → `fs.direct_line_labels(ax, x_end, {label: y})`.
- Typed labels → registry: `fs.names.key_label(k)`, `fs.names.adhesion_family(id)`, `fs.ref_label("collapse")`,
  `fs.names.COPY_AXES["copies"]`, `fs.frac(k, n, upper=)`, `fs.text.compact_num(v)`, `fs.text.ref("copy_number.C")`;
  `fs.species("tsol", bold=True)` in every text.
- Insets / sub-plots: letter them in `panel_letters([...])`; small multiples: `fs.compact(ax, reason="...")`; a row that
  belongs to a lettered panel: `fs.subpanel(ax, of=panel_ax)`.
- `group_brackets` no longer turns names; `species_matrix` draws the group key when needed.
- Survey only: `FIG_LINT_REPORT_ONLY=1` (+ `FIG_LINT_REPORT_DIR`); never in the build.

Behaviour changes that move layouts slightly in every figure: page pad 1.3 mm (was 0.53 mm), `figure.dpi` 300 and
`text.hinting` off (texts measure about 3 % wider, as in the PDF), library-mark sizes, depth labels outside the rows.

## 5. Not done / open
- `species_matrix` (species as columns): the group strip still stands under the matrix (rule 14 asks for it between names
  and cells) — review item; group names that do not fit already go to a key.
- `gene_model_draw.py` (Fig 5/S14 drawer, WP-8) does not use `GeneStructure`; the arc and fill rules are checked there only by
  the raster lint and review.
- Allow-list of supplementary identifiers is empty: tables are being renumbered; rows are added by the coders (the test
  checks each against its table).
- Height conflict: FIGURE_SET_FINAL lists 172–176 mm; `fs.figure` requires multiples of 5 mm (STYLE_AMENDMENTS D).
- Fig 4, Fig 6 and Fig S18 could not be surveyed live (scripts broken by concurrent table/data changes, not by figstyle).

## 6. Follow-up (coders' reports, 2026-12-13)
Fixed with one failing and one passing test each (test_figstyle 221, all tests 259): row pitch from tick anchors; italic
genus not a gene; species context per text (`fs.declare_species`); stale check normalises "5,363"; `LocusFigure.bracket`
label 5.5 pt; italic registered names may open a label; touching lines within one text (`9 raster-text`); "amplified"
only for copy number; `fs.numbers.rng` / `.text`; `species_matrix` columns: group strip between heads and cells + key;
`figstyle/make_id_allowlist.py` (1,097 identifiers from key columns). Survey of the 33 current scripts before/after the
fixes: identical except Fig S18 +2 errors (OG0000177 is printed but TableS18 does not carry it; it is in TableS17/S26).
Follow-up 2: seven distinct species-group steps; companion-table allow-list (+ HOG ids); junction class "to unassembled
sequence"; `fs.names.study` + "Author YEAR" lint (test_figstyle 224). New survey findings: Fig 7, S22, S23 study names.
