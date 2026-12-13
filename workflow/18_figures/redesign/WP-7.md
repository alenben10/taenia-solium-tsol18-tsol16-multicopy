# WP-7: supplements on stable groups, synteny arrays, adhesion-domain census and the family-agnostic screen

Read first: `CONTRIBUTING.md` section 7, `FIGURE_CODER_GUIDE.md`, `figstyle/API.md`, `figures/STYLE_AMENDMENTS.md`,
`figures/FIGURE_SET_FINAL.md` (sections 3-4), `redesign/PLAN_NOTES.md`, `consistency_rules.md` sections 1, 3, 6, STYLE_GUIDE 7.1,
7.4, 7.5.

## (a) Products
| new id | key | size (mm) | scale | script |
|---|---|---|---|---|
| FigS15 | `s_stable_groups` | 170 x 160 | FAMILY | `figS_stable_groups.py` (new; data logic of `figS5_collapsed_tree.py`) |
| FigS17 | `s_synteny_arrays` | 170 x 170 | FAMILY | `figS_synteny_arrays.py` (from `figS6_synteny_arrays.py`) |
| FigS18 | `s_family_screen` | 170 x 165 | FAMILY | `figS_family_screen.py` (from `figS19_family_agnostic_screen.py`) |
| FigS19 | `s_adhesion_census` | 170 x 180 | FAMILY | `figS_adhesion_census.py` (from `figS18_adhesion_census.py`) |

Budgets: S15 two columns of 36 rows at 3.8 mm = 137 + horizontal column heads 8 + single-unit summary lines 8 + key 7. S17 panels
A-C 3 x 42 + D (five rows x 6 + head + scale bar) 38 + key 6. S19: heads 28 (+45 degrees) + strip 3 + 27 adhesion rows + 2 family
rows + 6 host rows = 35 rows x 3.6 = 126 (block heads 8) + completeness 8 + key 8 => 180.

## (b) Panels
**FigS15 `s_stable_groups` (old S5; A-062, A-063, S-044).** A presence table, not a tree: one row per stable group (72) in type
order (18K, 16K, 45W, Tso31, EG95, oncB, OAF unnamed, oncA-like, generic), columns: type block (FAMILY colour, 2 mm), n (right-
aligned), presence dots for Taenia / Hydatigera / Echinococcus / T. solium (heads horizontal, once per column group), published
names (text). Two columns of 36 rows. The 132 single units as one summary line per type ("single units: n = ..."). The 18K bracket
text: "below the criterion (UFBoot >= 95 in every run): recovered in 7 of 7 runs, minimum UFBoot 92". Key under the figure in one
row; pairs merged per registry. The Newick file with branch lengths stays a deposited file ({ref:ts_stable_bipartitions}).
**FigS17 `s_synteny_arrays` (old S6; A-064, A-065, A-066).** A-C as before (rows species in tree order, T. solium bold) with family
loci as 3-mm boxes >= 0.75 pt over the anchors; D = old D-G in one panel "arrays without positional evidence in a second genus":
five rows, short type label at the right ("18K + unnamed", "16K", "EG95", "unnamed"), one scale and one scale bar. Heads name the
object only, no SG numbers; "chromosome 2" instead of "HMN_02_pilon" (display names of scaffolds from data, mapped). Evidence column
in ink with one bold head "positional evidence (anchor genes, n)".
**FigS18 `s_family_screen` (old S19; A-094, S-047).** Unchanged panels; key handles as drawn (open circle, open diamond, filled
circle); key text for open markers "open: most members without a Pfam domain (the screen's strict filter)". Orthogroup identifiers
(OG..., HOG...) stay as the tool's names (PLAN_NOTES question 3).
**FigS19 `s_adhesion_census` (old S18; A-091, A-092, A-093, A-096, S-033).** Species heads +45 degrees anchored at the start; species-
group strip between heads and first row, group names as a key at lower left; adhesion-family block: colour = gene models per
10,000 and the numeral = the same rate (whole numbers), white numerals only per the WCAG rule; rows that the census could not score
(selectins, "CAM proteins (by name)", "other lectins (by name)", prokaryotic invasin/intimin, bacterial fimbrial ...) hatched "not
assessed" (decide from `adhesion_families_config`: families defined by a route the census did not score); OAF and oncA-like rows
as uncoloured counts like the family matrix, block head "annotated gene models"; host-interface block as before. Family display
names from the registry (short form shared with `s_adhesion_expression` and `ts_census`). Height <= 180 mm.

## (c) Start from / retire
`figS5_collapsed_tree.py` (`_criterion`, `_genus_order`, `_antigen_key`, `_names`, `build_items`), `figS6_synteny_arrays.py` (`_types`,
`heading`, `draw_panel`), `figS19_family_agnostic_screen.py` (`level_data`, `check_tables`, `draw_panel`, `place`),
`figS18_adhesion_census.py` (`display_name`, `data`, `draw_cells`, `block_heading`; line 280 rotation). Retire all four. Manifest:
replace rows FigS15, FigS17, FigS18, FigS19; `figio.supersede` each before the first render.

## (d) Registry inputs
Existing: `fig_s5_collapsed_nodes`, `fig_s5_collapsed_tree`, `stable_bipartitions`, `stable_bipartition_counts`,
`reference_clade_checks`, `key_numbers_r2_antigen`, `fig_s6_synteny_rows`, `synteny_groups_positional`, `synteny_arrays`,
`synteny_anchors`, `expansion_screen_units`, `expansion_screen_summary`, `expansion_screen_fig`, `key_numbers`, `census_counts`,
`adhesion_families_config`, `host_panel_counts`, `geneset_completeness`, `adhesome_counts_canonical`, `family_membership`. Stale
until the integration re-runs modules 08, 09, 14 on freeze 2 (`figio` decides; develop with `FIG_DRAFT=1`).

## (e) Review issues of this package
<!-- ISSUES:BEGIN -->
- **A-062** (blocking; old FigS5 all -> FigS15.A [s_stable_groups]; crop: `figures/review/art_editor/crops/FigS5_overview.png`)
  - Problem (reviewer): A three-column comb: every group hangs on one vertical line, so the drawing has the cost of a tree (branches, wedges, 132 hairlines of single units, three sets of 90-degree strip heads) and the information of a list. The key is wedged into the lower half of column 1; columns 2 and 3 have no names at all; branch length is squeezed to 10 mm.
  - Fix (reviewer): Draw it as what it is, a table of stable groups: rows = 72 groups in type order, columns = type block, n (number, right-aligned), presence dots for Taenia / Hydatigera / Echinococcus / T. solium, published names (text). Two columns of 36 rows at 3.8 mm = 140 mm. The 132 single units become one summary line per type ('single units: n = ...'). Strip heads once per column, horizontal. The Newick file carries the branch lengths.
  - Instruction: Presence table of 72 groups in type order: type block, n, presence dots for three genera and T. solium, published names; single units summarised per type.
- **A-063** (should; old FigS5 all -> FigS15.A [s_stable_groups]; crop: none)
  - Problem (reviewer): Two pairs of identical swatches (45W / Tso31, EG95 / oncB); 'units of a stable bipartition' wedge and 'single unit' hairline explained 100 mm from the first use.
  - Fix (reviewer): Pairs merged; key under the figure in one row.
  - Instruction: Pairs merged per registry; key under the figure in one row.
- **A-064** (should; old FigS6 D-G -> FigS17.D [s_synteny_arrays]; crop: none)
  - Problem (reviewer): Each has its own letter, bold sentence head and scale bar for a single track; 70 mm for five rows.
  - Fix (reviewer): One panel D 'arrays without positional evidence in a second genus', five rows with a short type label at the right ('18K + unnamed', '16K', 'EG95', 'unnamed'); one scale (the tracks are 100-200 kb) and one scale bar. Height 205 -> 170 mm.
  - Instruction: One panel 'arrays without positional evidence in a second genus', five rows, short type labels at right, one scale and scale bar.
- **A-065** (should; old FigS6 all -> FigS17.A,B,C,D [s_synteny_arrays]; crop: none)
  - Problem (reviewer): Hairline ticks in blue, teal, orange, plum; single plum and orange ticks are hard to find.
  - Fix (reviewer): Module fix (boxes 3 mm high, at least 0.75 pt wide, drawn over the anchors).
  - Instruction: Synteny loci as 3-mm boxes >= 0.75 pt wide over the anchors (module primitive).
- **A-066** (polish; old FigS6 all -> FigS17.A,B,C,D [s_synteny_arrays]; crop: none)
  - Problem (reviewer): Grey text column 'strong (5)', 'interval (16)', 'reference', 'projection only' is a second key in words; grey (n700) for content that is data.
  - Fix (reviewer): Ink; head 'positional evidence (anchor genes, n)' in bold once at the top.
  - Instruction: Ink text; one bold head 'positional evidence (anchor genes, n)'.
- **A-091** (should; old FigS18 all -> FigS19.A [s_adhesion_census]; crop: `figures/review/art_editor/crops/FigS18_cell_numerals.png`)
  - Problem (reviewer): Turned -45 degrees (reading downward to the right, anchored at their end); every other matrix of the paper turns heads +45 degrees from their start.
  - Fix (reviewer): rotation=45, ha='left', va='bottom', rotation_mode='anchor' (line 280).
  - Instruction: +45 degrees anchored at the start (rotation_mode anchor).
- **A-092** (should; old FigS18 all -> FigS19.A [s_adhesion_census]; crop: none)
  - Problem (reviewer): Group names at 45 degrees take 30 mm of page height; 'trematodes and monogeneans' is longer than the matrix part it names.
  - Fix (reviewer): Strip between the heads and the first row; group names as a five-entry key at the lower left, where there is room. Height 210 -> 180 mm.
  - Instruction: Strip between heads and first row; group names as a key at lower left; <= 180 mm.
- **A-093** (should; old FigS18 all -> FigS19.A [s_adhesion_census]; crop: none)
  - Problem (reviewer): Colour = gene models per 10,000 gene models, number = count: '9' is paler than '5' in the same row; explained by a note at the lower left.
  - Fix (reviewer): Print what is coloured (rate, whole numbers) and leave the counts to Table S19; or colour by count if the claim is about counts.
  - Instruction: Adhesion block: colour and numeral both the rate; family block: counts without colour (S-033); counts in ts_census.
- **A-094** (polish; old FigS19 all -> FigS18.B [s_family_screen]; crop: none)
  - Problem (reviewer): The key shows a filled grey diamond; every diamond in the plot is open. 'open: excluded by ...' explains fill as a rule in words.
  - Fix (reviewer): Key handles: open circle, open diamond, filled circle, each as drawn.
  - Instruction: Key handles as drawn: open circle, open diamond, filled circle.
- **S-033** (should; old Fig S18 rows with 0 in every column; OAF and oncA-like rows -> FigS19.A [s_adhesion_census]; crop: none)
  - Problem (reviewer): Selectins are 0 in Homo sapiens and Sus scrofa, which have three. The family is defined by an InterPro entry and a name route that this census did not score, so the truth is 'not assessed', not '0 = not detected'. A referee will take the human column as the positive control of the whole census and see it fail. Separately, the OAF and oncA-like rows are coloured by rate per 10,000 gene models, which is a visual comparison of family size between species from assemblies.
  - Fix (reviewer): Draw the rows that cannot be scored as hatched 'not assessed', or delete them. Print the OAF and oncA-like rows without colour, as in Fig 2C.
  - Instruction: Unscorable rows hatched 'not assessed'; OAF and oncA-like rows as uncoloured counts like the family matrix.
- **S-044** (polish; old Fig S5 - -> FigS15.A [s_stable_groups]; crop: none)
  - Problem (reviewer): 'Not stable' beside '7 of 7 runs' reads as a contradiction without the criterion.
  - Fix (reviewer): 'below the criterion (UFBoot >= 95 in every run): recovered in 7 of 7 runs, minimum UFBoot 92'.
  - Instruction: 'below the criterion (UFBoot >= 95 in every run): recovered in 7 of 7 runs, minimum UFBoot 92'.
- **S-047** (polish; old Fig S19 B -> FigS18.B [s_family_screen]; crop: none)
  - Problem (reviewer): The OAF group is drawn as 'excluded by the strict transposable-element filter', which reads as a suspicion that the family is a transposable element.
  - Fix (reviewer): Key: 'open: most members without a Pfam domain (the screen's strict filter)'.
  - Instruction: Key: 'open: most members without a Pfam domain (the screen's strict filter)'.

Issues on these products owned by another package (read them; do not mark them): A-096 (WP-9).
<!-- ISSUES:END -->

Module rules that bite here: A-002, A-003, A-004, A-006, A-007, A-008, A-009 (SG numbers, HMN_ names, N7), A-014, A-015, A-016.

## (f) Wording
- S15: "stable bipartition (recovered in every run with SH-aLRT >= 80 and UFBoot >= 95)"; no clade names for unstable groups; no
  orthology or duplication order.
- S17: "two synteny groups with positional evidence in two genera"; no "EG95-type" for Taenia; "no candidate", "not detected".
- S18: "first or among the first ten at every level"; "found only in taeniid gene sets", never "Taeniidae-restricted/specific".
- S19: "adhesion-domain repertoire", never "adhesome"; no strict cross-species values, no comparison drawn as a test; hosts are a
  control; "0 = not detected" vs hatch "not assessed".

## (g) Data handover
Module re-runs after freeze 2 (08, 09, 14); counts of S19 family rows equal the family matrix of Fig 5 (assert).

## (h) Acceptance
- Sizes as in (a); strict lint; validator PASS. S15 rows >= 3.8 mm; S19 rows >= 3.6 mm, heads +45 degrees at >= 5.1-mm pitch.
- Re-make `FigS5_overview.png` (half size) and `FigS18_cell_numerals.png` regions from the new figures
  (`figures/review/recheck/FigS15_A-062.png`, `FigS19_A-003.png`, `FigS19_S-033.png`) and compare; crops for A-064, A-094, S-044.
- Draft legend notes per key in `figures/legends/drafts/`; RESPONSE rows; QA_LOG.
