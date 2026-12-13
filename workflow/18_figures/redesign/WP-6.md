# WP-6: Fig 5 `family` (where the family is found) and its supplements on boundary, embedding, structure and recall

Read first: `CONTRIBUTING.md` section 7, `FIGURE_CODER_GUIDE.md`, `figstyle/API.md`, `figures/STYLE_AMENDMENTS.md`,
`figures/FIGURE_SET_FINAL.md` (Fig 5 budget), `redesign/PLAN_NOTES.md`, `figures/plan/FIGURE_PLAN.md` section 4 (old Fig 2 wording),
`consistency_rules.md` sections 1, 3, 6, STYLE_GUIDE 7.4, 7.5, 7.9.

## (a) Products
| new id | key | size (mm) | scale | script |
|---|---|---|---|---|
| Fig5 | `family` | 170 x 175 | FAMILY | `fig5_family.py` (new) |
| FigS11 | `s_boundary` | 170 x 150 | FAMILY | `figS_boundary.py` (new) |
| FigS12 | `s_boundary_grid` | 170 x 165 | FAMILY | `figS_boundary_grid.py` (new) |
| FigS13 | `s_embedding` | 170 x 125 | FAMILY | `figS_embedding.py` (new) |
| FigS14 | `s_structure` | 170 x 140 | FAMILY | `figS_structure.py` (from `figS4_structure_test.py`) |
| FigS16 | `s_recall` | 170 x 180 | FAMILY | `figS_recall.py` (from `figS3_recall.py`) |

Fig 5 budget: row 1 = A (110 mm wide) 125 = heads 22 + 22 rows x 3.6 = 79 + completeness axis 7 + "not family sizes" line 4 + key
with group names 13; B in the right column (58 mm): recall data 35 x 35 + axis 12 + held-out specificity lines 12. Row 2 = C 38.
Gaps 12. <= 180 mm. Column pitch of A >= 5.5 mm for its 45-degree heads.

## (b) Panels
**Fig 5A (old 2C; A-028, A-029, S-019).** Species rows in canonical order (22 rows as before, incl. the genome-only species), columns
18K, 16K, 45W, Tso31, EG95, oncB, "OAF, unnamed", "all OAF models", "of which mixed", "oncA-like only", "genome search",
"completeness". Printed counts, no colour scale; "0" = not detected (grey), dash = no gene set, hatch = not assessed, diamond =
undecided (M. corti). Type blocks over the six type columns only, pairs joined ("45W/Tso31", "EG95/oncB"), none over "all OAF
models". Completeness as a dot column on a 0-100 axis titled "BUSCO completeness (%)". Under the matrix one line: counts follow
assembly and annotation and are not family sizes, with the read/assembly OAF dosage ratios of the four species with reads (S-019;
values from data). Species-group strip between names and cells; group names in the key.
**Fig 5B (old 2B, compact; A-024, S-018).** Pooled recall of simulated units against divergence (one curve, intervals), the
Taeniidae-Mesocestoididae and Taeniidae-Hymenolepididae split divergences as two ticks under the axis with a two-entry key below,
inter-quartile band of rates. Under it, three lines of held-out specificity as k/n with the upper bound ("0/2,509 (at most 0.12 %)"
etc., from `heldout_specificity`). Message: the detection limit behind "not detected".
**Fig 5C (old 2D; A-026, A-027, S-017).** Three paired strips, T. multiceps array above the bracketed, empty H. microstoma interval:
family loci as 3-mm boxes >= 0.75 pt wide above the anchor ticks (synteny primitive), key handles as drawn, "reversed" arrow directly
left of each reversed track with a key entry. Heads name the object only: "45W/Tso31 array", "array of unnamed OAF loci", "array of
unnamed OAF loci" (no SG numbers); the sharing statement ("shared among Taenia species"; "position shared by Taenia and
Echinococcus") stands in one right-hand evidence line per strip, not in the head. "no candidate in 604 kb" labels kept.
**FigS11 `s_boundary` (old 2A + S2B + S1B).** A: units in the component holding the prototypes against the single-linkage
threshold, taeniid and non-taeniid lines for OAF and oncA-like, computed from ONE table at 28, 29, 29.6, 29.8, 30, 31, 31.8, 32 bits
plus the coarse grid, with the "without the bridging unit" line (S-018); band 28-32 bits; one label per reference line inside the
axes; join notes as numbered ticks; data area >= 50 mm high (A-024/A-025). B: join level of the first outside unit after successive
removal of bridging units (old S2B), key beside it, "rule used in this study: floor 32 bits, margin 10 bits" (A-057). C: join levels
between named types (old S1B) with 16K rotated to the top, bit axis >= 70 mm, root stub clipped (A-054), and the line "join levels
under single linkage, not a phylogeny" in the panel (S-045).
**FigS12 `s_boundary_grid` (old S2A; A-056, A-057).** 19 small multiples; each y axis starts at 0 or carries a break mark; x tick
labels on the bottom row only; key in the empty 20th cell.
**FigS13 `s_embedding` (old S1A; A-055).** Embedding with key handles taken from the plotted artists; "oncA-like FnIII group" in
the key, "oncA-like" on axes.
**FigS14 `s_structure` (old S4; A-060, A-061, S-046).** Unchanged content; minimum horizontal separation of one marker width for
open markers, median bar behind markers; all filled classes 3.5 pt with white edge, generic FnIII n300 fill with 0.35-pt n700 edge.
**FigS16 `s_recall` (old S3; A-058, A-059, S-043).** Intervals n500 with 1.5-pt caps, markers 3 pt; band label in two lines;
"0/388 (at most 0.8 %, one-sided 95 %)"; key names by the class registry ("45W/Tso31 type" etc.).

## (c) Start from / retire
`fig2_family.py` (`_is_taeniid`, `data_a`, `draw_a`, `handles_a`, `data_b`, `draw_b`, `data_c`, `_cx`, `draw_c`, `handles_c`, `data_d`,
`draw_d`, `handles_d`), `figS1_unit_embedding.py` (`data_a`, `draw_a`, `handles_a`, `data_b`, `display_type`, `draw_b`), `figS2_boundary_band.py`
(`data_a`, `draw_a`, `data_b`, `draw_b`), `figS3_recall.py`, `figS4_structure_test.py`. You retire all five. Manifest: replace rows
Fig5, FigS11, FigS12, FigS13, FigS14, FigS16; `figio.supersede` each before the first render.

## (d) Registry inputs
Existing: `unit_linkage_components`, `boundary_linkage`, `type_join_levels`, `boundary_leave_one_out`, `boundary_grid`,
`boundary_member_robustness`, `recall_curve`, `recall_statement`, `recall_pairs`, `recall_calibration_r1`, `detection_limit`,
`heldout_specificity`, `family_counts_by_species`, `named_type_counts`, `extra_species_counts`, `family_membership`,
`family_loci_membership`, `freeze_version`, `geneset_completeness`, `mcorti_candidates`, `structure_verdict`, `structure_delta`,
`structure_candidates`, `structure_calibration`, `structure_plddt_counts`, `key_numbers_r2_conservation`, `positional_absence_tracks`,
`positional_absence_summary`, `synteny_groups_positional`, `unit_embedding`, `unit_rule_classes`, `reference_unit_classes`,
`unit_embedding_method`. New row: `xsp_family_dosage` -> `results/read_based/r2_xsp_family_dosage.tsv` (OAF sequence dosage relative
to the assembly per species; T. solium value from `family_dosage_classes` with the same estimator; read-based ->
`figio.require_report("reads_locus")`).

## (e) Review issues of this package
<!-- ISSUES:BEGIN -->
- **A-024** (blocking; old Fig2 A,B -> FigS11.A [s_boundary]; Fig5.B [family]; crop: `figures/review/art_editor/crops/Fig2_AB_annotations.png`)
  - Problem (reviewer): A: three two-line labels and two marker triangles are packed between the panel letter and the axes; the first label starts at the page edge under the letter A. B: the two three-line split labels stand above the top of the axes, beside and above the panel letter B, 0.7 mm from the page edge.
  - Fix (reviewer): A: one label per reference line at the top of the axes inside the plot ('rule floor, 32 bits' as tick label is already there); the three join-level notes become three numbered ticks explained in the legend. B: labels inside the grey band, turned 90 degrees is not allowed, so write '3.0' and '3.35' ticks under the axis with a two-entry key below ('Taeniidae-Mesocestoididae split', 'Taeniidae-Hymenolepididae split') as Fig S3C does.
  - Instruction: s_boundary A: one label per reference line inside the axes, join notes as numbered ticks; family B: split values as ticks with a two-entry key below.
- **A-025** (blocking; old Fig2 all -> Fig5.A,B,C [family]; FigS11.A [s_boundary]; crop: `figures/review/art_editor/crops/Fig2_AB_annotations.png`)
  - Problem (reviewer): Four panels of three different kinds; A has a data area of 27 mm; 15 mm are lost to gaps between the A/B key and the heads of C and between C and D; no room for a legend under it at BMC.
  - Fix (reviewer): Split: Fig 2 = A + B (170 x 80 mm, A with a 50-mm data area), Fig 3 = C + D (170 x 140 mm). If the number of main figures must stay: D leaves (it is rows 3 and 6 of Fig S6 A-C) and A gets the height.
  - Instruction: Redesign: old 2C, 2B (compact) and 2D form the family figure <= 180 mm; old 2A moves to s_boundary with >= 50-mm data area.
- **A-026** (should; old Fig2 D -> Fig5.C [family]; crop: `figures/review/art_editor/crops/Fig2_D_loci.png`)
  - Problem (reviewer): Loci are 0.35-pt ticks in teal, blue and orange between 0.5-pt ink anchor ticks; the orange 18K tick of the third array cannot be found, the blue ones are pale hairlines; the key shows solid swatches the plot does not contain.
  - Fix (reviewer): Family loci as boxes 3 mm high and at least 0.75 pt wide (STYLE_GUIDE 7.4), anchors 2.5 mm; draw loci above the anchor ticks; key handles = the tick as drawn.
  - Instruction: Loci as 3-mm boxes >= 0.75 pt wide above the anchors (synteny primitive, WP-STYLE); key handles as drawn.
- **A-027** (should; old Fig2 D -> Fig5.C [family]; crop: `figures/review/art_editor/crops/Fig2_D_loci.png`)
  - Problem (reviewer): Panel 1: arrow after the row label; panel 2: arrow left of the track; panel 3: none visible. Not in the key.
  - Fix (reviewer): Arrow directly left of every reversed track (same place in all panels) and a key entry 'row drawn reversed'.
  - Instruction: Arrow directly left of every reversed track; key entry 'row drawn reversed'.
- **A-028** (polish; old Fig2 C -> Fig5.A [family]; crop: none)
  - Problem (reviewer): Ten columns, five colours: 45W and Tso31 identical, EG95 and oncB identical, 'OAF, unnamed' and 'all OAF models' identical. The blocks add ink, not information.
  - Fix (reviewer): Keep the blocks only for the six type columns and join the pairs under one block each ('45W/Tso31', 'EG95/oncB'); no block over 'all OAF models'.
  - Instruction: Blocks over the six type columns only, pairs joined ('45W/Tso31', 'EG95/oncB'); no block over 'all OAF models'.
- **A-029** (polish; old Fig2 C -> Fig5.A [family]; crop: none)
  - Problem (reviewer): The small axis under the column has no title and floats beside the note 'Annotated gene models per gene set'.
  - Fix (reviewer): Axis title 'BUSCO completeness (%)' under the axis; column head then only 'completeness'.
  - Instruction: Axis title 'BUSCO completeness (%)'; column head 'completeness'.
- **A-054** (polish; old FigS1 B -> FigS11.C [s_boundary]; crop: none)
  - Problem (reviewer): Tips are not in the canonical type order (18K, 45W..., EG95, oncB, 16K); two vertical branches run 1 mm apart between 55 and 57 bits and read as one heavy line; the root stub leaves the axis at the left.
  - Fix (reviewer): Rotate the 16K branch to the top (16K joins the whole named cluster, so the rotation is free; order then 16K, 18K, 45W, Tso31, EG95, oncB); widen the bit axis (panel B 60 -> 70 mm) so that joins 2 bits apart are 2 mm apart; clip the root stub at the axis start.
  - Instruction: Rotate 16K to the top; widen the bit axis (>= 70 mm); clip the root stub.
- **A-055** (polish; old FigS1 A -> FigS13.A [s_embedding]; crop: none)
  - Problem (reviewer): Key dots are 1 mm while prototype markers in the plot are 2 mm with ink edge; 'oncA-like' in B against 'oncA-like FnIII group' in the key of A.
  - Fix (reviewer): Handles from the plotted artists; one label.
  - Instruction: Key handles from plotted artists; long form in keys, short form on axes (registry).
- **A-056** (should; old FigS2 A -> FigS12.A [s_boundary_grid]; crop: none)
  - Problem (reviewer): Count axes start at 30, 50, 60, 80 without a break mark (STYLE_GUIDE 6); every panel repeats the x tick labels although x is shared.
  - Fix (reviewer): Either start every y axis at 0 (flat lines are the message) or keep the 15-unit windows and draw the break mark at the foot of each truncated axis; x tick labels on the bottom row only.
  - Instruction: Start at 0 or draw break marks; x tick labels on the bottom row only.
- **A-057** (should; old FigS2 A,B -> FigS12.A [s_boundary_grid]; FigS11.B [s_boundary]; crop: none)
  - Problem (reviewer): The key of panel A (four entries) and of panel B (three entries) are one list placed beside B, 60 mm under the panels it explains; wording 'frozen rule', 'frozen margin'.
  - Fix (reviewer): Key of A in the empty twentieth cell of the grid; key of B beside B; wording as in the cross-figure row.
  - Instruction: Grid key in the empty 20th cell; leave-one-out key beside its panel; 'rule used in this study: floor 32 bits, margin 10 bits'.
- **A-058** (polish; old FigS3 C -> FigS16.C [s_recall]; crop: none)
  - Problem (reviewer): Ink interval bars (0.75 pt with caps) outweigh the coloured data line they belong to; white-edged markers on top of the caps.
  - Fix (reviewer): Intervals in n500, caps 1.5 pt; markers 3 pt.
  - Instruction: Intervals n500, caps 1.5 pt; markers 3 pt.
- **A-059** (polish; old FigS3 B -> FigS16.B [s_recall]; crop: none)
  - Problem (reviewer): Three-line band label with touching lines, over the first row.
  - Fix (reviewer): Two lines at the top edge of the band, linespacing 1.05.
  - Instruction: Two lines at the band top, spacing 1.05.
- **A-060** (should; old FigS4 A -> FigS14.A [s_structure]; crop: none)
  - Problem (reviewer): Four diamonds are visible for n = 5 (two coincide behind the median bar); in C '5/6' is clear.
  - Fix (reviewer): Jitter with a minimum horizontal separation of one marker width for open markers; median bar behind the markers.
  - Instruction: Jitter with minimum separation of one marker width; median bar behind markers.
- **A-061** (polish; old FigS4 A,C -> FigS14.A,C [s_structure]; crop: none)
  - Problem (reviewer): OAF points 3 pt without edge, generic FnIII 4.5 pt with dark edge, context units 3 pt: the grey controls look heavier than the family.
  - Fix (reviewer): All filled classes 3.5 pt with white edge; generic FnIII n300 fill with 0.35-pt n700 edge at the same size.
  - Instruction: All filled classes 3.5 pt with white edge; generic FnIII n300 fill, 0.35-pt n700 edge, same size.
- **S-017** (should; old Fig 2 D -> Fig5.C [family]; crop: none)
  - Problem (reviewer): What is shared by the two genera at this position (SG129) is an array of unnamed OAF loci. Of the 23 family loci drawn for T. multiceps in this strip, 22 are unnamed and one is of the 18K type (a single thin tick, hard to find); Echinococcus has no 18K-type model (panel C). The To18 array itself is another group (SG133) with positional evidence in T. multiceps only. The title reads as '18K-type loci in Echinococcus', which is the orthology between named types that the paper must not claim.
  - Fix (reviewer): Title: 'array of unnamed OAF loci (SG129), position shared by Taenia and Echinococcus'. Say in the legend that one of the 23 T. multiceps loci is of the 18K type and that it has no counterpart in Echinococcus. Give the group identifiers in all three titles as in Fig S6.
  - Instruction: Head names the object only ('array of unnamed OAF loci'); sharing in the evidence column; legend: one T. multiceps 18K locus, no Echinococcus counterpart; no SG identifiers.
- **S-018** (should; old Fig 2 A -> FigS11.A [s_boundary]; Fig5.B [family]; crop: none)
  - Problem (reviewer): The line of non-taeniid units falls from about 2,500 to 0 between two grid points, exactly at the rule floor, and the two points come from different tables. The eye sees a clean cliff at 32 bits; the result is a 2-bit case that rests on one bridging unit (first outside join 31.8 bits; without the bridge 29.8 and 29.6).
  - Fix (reviewer): Compute the component at 28, 29, 29.6, 29.8, 30, 31, 31.8 and 32 bits from one table and add the 'without the bridging unit' line (as Fig S2B), so that the band is seen in the data and not only as a grey rectangle. Add to the legend the held-out specificity as n / n with its upper bound (0 / 2,509, at most 0.12 %; 0 / 1,537; 0 / 1,265), which is at present in Table S5 only.
  - Instruction: s_boundary A from one table at 28, 29, 29.6, 29.8, 30, 31, 31.8, 32 bits with the without-bridge line; held-out specificity k/n with bound printed in family B.
- **S-019** (should; old Fig 2 C -> Fig5.A [family]; crop: none)
  - Problem (reviewer): Printed counts avoid a colour scale, but the column still reads as family size, with T. solium the smallest and T. multiceps twice as large, and with one 18K and one 16K model in T. solium against four and four in T. multiceps. The warning is in the legend only. The read data say the opposite of what the column suggests: assembled loci understate the sequence by about 3.6 times in T. solium and 1.1 times in T. multiceps.
  - Fix (reviewer): Add under the matrix: 'Counts follow assembly and annotation and are not family sizes: reads give about 3.6, 1.6-1.7, 2.1-2.2 and 1.1 times the assembled OAF sequence in T. solium, T. saginata, T. asiatica and T. multiceps (Table S15)'. Consider a narrow column with that ratio for the four species with reads.
  - Instruction: Line under the matrix: counts follow assembly and annotation, not family size, with read/assembly ratios for four species ({ref:t_copy_number}). [data handover: OAF dosage ratio keys (r2_xsp_family_dosage)]
- **S-043** (polish; old Fig S3 A -> FigS16.A [s_recall]; crop: none)
  - Problem (reviewer): The control is given as 0/388 without its upper bound.
  - Fix (reviewer): Print '0/388 (at most 0.8 %, one-sided 95 %)'.
  - Instruction: Print '0/388 (at most 0.8 %, one-sided 95 %)'.
- **S-045** (polish; old Fig S1 B -> FigS11.C [s_boundary]; crop: none)
  - Problem (reviewer): A dendrogram of named types will be read as their phylogeny; the disclaimer is in the legend only.
  - Fix (reviewer): Print 'join levels under single linkage, not a phylogeny' in the panel.
  - Instruction: Print 'join levels under single linkage, not a phylogeny' in the panel.
- **S-046** (polish; old Fig S4 A, B -> FigS14.A,B [s_structure]; crop: none)
  - Problem (reviewer): n = 5 is printed and four diamonds can be told apart.
  - Fix (reviewer): Offset the overlapping pair.
  - Instruction: Offset the overlapping pair (with A-060).

Issues on these products owned by another package (read them; do not mark them): S-037 (WP-LEGENDS); S-038 (WP-LEGENDS); S-039 (WP-LEGENDS).
<!-- ISSUES:END -->

Module rules that bite here: A-002, A-005, A-006, A-007, A-008, A-009 (SG numbers, "frozen rule"), A-014, A-015, A-016.

## (f) Wording
- "Not detected", never "absent", "restricted", "taeniid-specific"; "12 other species (ten flatworms and the two hosts)" in the
  legend; "annotated gene models", never "genes" or family size; no bars or colour for counts across species.
- Held-out specificity as k/n with an upper bound; recall "below about 30 % (central estimate 5 %)", never "0.051".
- "Two synteny groups with positional evidence in two genera"; no orthology between named types; no "EG95-type genes in Taenia".
- M. corti group: "undecided by sequence and by predicted structure".

## (g) Data handover
`# HANDOVER: freeze-2 counts` (A asserts the counts equal the membership loader's); `# HANDOVER: OAF dosage ratio keys` (until then
`xsp_family_dosage` + `family_dosage_classes`); held-out specificity key (until then `heldout_specificity`).

## (h) Acceptance
- Sizes as in (a); strict lint; validator PASS for all six ids; A rows >= 3.6 mm and heads at >= 5.1 mm; S11 A data >= 50 mm.
- Re-make `Fig2_AB_annotations.png` and `Fig2_D_loci.png` regions from the new figures (`figures/review/recheck/Fig5_A-026.png`,
  `FigS11_A-024.png`, `Fig5_S-017.png`) and compare; crops for S-018 (dense grid), S-019 (line), A-054, A-056, A-060, S-043.
- Draft legend notes per key in `figures/legends/drafts/`; RESPONSE rows; QA_LOG.
