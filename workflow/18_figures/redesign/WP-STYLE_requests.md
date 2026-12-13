# Requests to WP-STYLE (figstyle, STYLE_AMENDMENTS.md) from the figure briefs

The figure briefs WP-1 ... WP-9 assume the primitives and enforced rules below. If one cannot be provided, say so in
STYLE_AMENDMENTS.md; the affected brief then falls back as noted. Ids refer to `figures/review/RESPONSE.tsv`.

<!-- ISSUES:BEGIN -->
Issue ids assigned to WP-STYLE (full text in RESPONSE.tsv and the two issues.tsv): A-001, A-002, A-003, A-004, A-005, A-006, A-007, A-008, A-009, A-010, A-011, A-012, A-013, A-014, A-015, A-016.
<!-- ISSUES:END -->

## Primitives and rules assumed (with the issue and the packages that use them)
| # | primitive / rule | issues | used by |
|---|---|---|---|
| 1 | per-shape marker size factors in `library_style` and every key handle; pixel test | A-001, A-038 | WP-1, 4, 5 |
| 2 | 45-degree head guard (>= 5.1-mm pitch) in heatmap/species_matrix; `bracket_heads(ax, groups)` for column groups and type strips | A-002, A-019, A-051 | WP-1, 4, 6, 7, 8, 9 |
| 3 | WCAG `text_on` (white only from anchor 5); amendment overriding `palette.tsv` anchor 4 | A-003 | WP-4, 7, 9 |
| 4 | one colour bar per quantity per figure: vertical, 2.5 x 30 mm, horizontal title above; common-norm helper across blocks | A-004, A-047 | WP-4, 7, 9 |
| 5 | rc linespacing 1.05 and lint | A-005 | all |
| 6 | capitalisation rule; heads name, never state (lint heuristic) | A-006, A-008 | all |
| 7 | class-name registry: one label per colour ("45W/Tso31 type", "EG95/oncB type"), oncA-like long/short form, adhesion-family short display names, protein vs gene typographic class, "EG95-1" | A-007, A-055, A-096, S-048 | all |
| 8 | wording lint: locus/group IDs (`L\d{3}`, `O\d{3}`, `SG\d+`, `HMN_`, `N7.`), snake_case, process words; also the VALUES of plotted-data TSVs ("TSOL18_tandem_unit") | A-009, S-050 | all |
| 9 | `LocusFigure.depth`: labels outside right, centred; tick rule (0,2,4,6; 0,4,8 when ymax > 7, same in every locus figure); rows >= 12 mm; single-copy line above the fill; feature bracket with label in a depth stack (flank) | A-010, A-030, S-015 | WP-1 (GA), 2 |
| 10 | gene glyph rule (selected model filled FAMILY, rivals open 0.75-pt ink) incl. exon-intron glyph in locus gene rows | A-011, A-034, A-068, A-083 | WP-2, 8 |
| 11 | `fs.text.frac(k, n, upper=None)` -> "k/n" or "0/122 (at most 3 %)" | A-012, S-042, S-043 | WP-4, 6, tables |
| 12 | axis-title constants for copy number ("Copies per haploid genome"; "Depth relative to single-copy depth"); reference-line labels "collapse threshold", "1 in 5", "1 in 4", "chosen k" | A-013, A-041, A-086 | WP-2, 4, 5, 9 |
| 13 | focal species bold italic short form everywhere | A-014 | all |
| 14 | 1-mm text margin and raster overlap lint (text over lines and fills), whitelist for cell and band text | A-015, A-016 | all |
| 15 | arc rule for splice arcs: height capped at 9 mm; zero-read junction as a flat dashed bracket 1.5 mm above the baseline (rule in STYLE_AMENDMENTS; implemented by WP-8 in `gene_model_draw.py`) | A-045 | WP-8 |
| 16 | synteny primitive: family loci as 3-mm boxes >= 0.75 pt wide drawn over anchors; reversed-row arrow at a fixed place + key handle | A-026, A-027, A-065 | WP-6, 7 |
| 17 | dot-plot feature strips 0.8 mm outside the axes | A-035 | WP-3 |
| 18 | density (hexagon) size rule 2.2 mm and vertical bar | A-087 | WP-9 |
| 19 | strip plot: box with outliers from n >= 50; minimum horizontal separation for open markers | A-060, A-080 | WP-4, 6 |
| 20 | key handles taken from the plotted artists; direct-label helper for line ends (<= 5 series) | A-039, A-055, A-075, A-085, A-094 | WP-5, 6, 7, 9 |
| 21 | break mark on truncated axes | A-056 | WP-5, 6 |
| 22 | compact cell numeral formatter (<= 4 characters: 0.4, 12, 850, 1.2k, 12k) for annotated cells of large values | Fig 8 cells | WP-9 |
| 23 | "not applicable" cell mark (genus rule) distinct from 0 / not detected / not assessed | Fig 8, Fig 5A | WP-6, 9 |
| 24 | `fs.text.ref("key[.panel]")` wrapper over the textlib `{ref:}` resolver (FIGURE_SET_FINAL.tsv), for text inside figures | 7.3 | WP-1, 4 |
| 25 | numbers backend: register `results/read_based/r2_key_numbers.tsv` in `numbers_tables.tsv` until the integration lead's canonical keys exist | S-001, S-005, S-052 | WP-1, 4, 5 |
| 26 | validator and `figio` accept the new ids (Fig7, Fig8, FigS21-FigS25) and figure scripts named `figS_<key>.py` | set | all |
