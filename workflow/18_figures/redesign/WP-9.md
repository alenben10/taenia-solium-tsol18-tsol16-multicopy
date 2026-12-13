# WP-9: Fig 7 `stage_tsol`, Fig 8 `stage_taeniids` and the stage supplements

Read first: `CONTRIBUTING.md` section 7, `FIGURE_CODER_GUIDE.md`, `figstyle/API.md`, `figures/STYLE_AMENDMENTS.md`,
`figures/FIGURE_SET_FINAL.md` (budgets; 2.1 why Fig 7 and 8 are separate), `redesign/PLAN_NOTES.md`, `consistency_rules.md` section 5
(stage vocabulary, comparator wording), STYLE_GUIDE 7.8.

## (a) Products
| new id | key | size (mm) | scale | script |
|---|---|---|---|---|
| Fig7 | `stage_tsol` | 170 x 125 | FAMILY | `fig7_stage_tsol.py` (new; from `fig6_stage.py`) |
| Fig8 | `stage_taeniids` | 170 x 85 | FAMILY | `fig8_stage_taeniids.py` (new) + `derive/fig8_type_sums.py` |
| FigS21 | `s_egg_calibration` | 170 x 115 | none | `figS_egg_calibration.py` (from `figS15_egg_evidence_calibration.py`) |
| FigS22 | `s_rnaseq_qc` | 170 x 190 | none | `figS_rnaseq_qc.py` (from `figS16_rnaseq_qc.py`) |
| FigS23 | `s_adhesion_expression` | 170 x 200 | FAMILY | `figS_adhesion_expression.py` (new form) |
| FigS24 | `s_comparator_oaf_genes` | 170 x 150 | FAMILY | `figS_comparator_oaf_genes.py` (from `fig6_stage.py` `draw_c_block`) |
| FigS25 | `s_comparator_onca_genes` | 170 x 120 | FAMILY | `figS_comparator_onca_genes.py` (from `figS17_comparator_stage_all_classes.py`) |

Fig 7 budget: row 1 (A 92 mm wide, data 42 x 42; B 75 mm wide) 58; row 2 (C) 57; gaps 10. Fig 8: 7 type rows x 4.5 + stage heads
at 45 degrees 34 + n row 4 + species bracket heads 5 + bar/key 10 = 85 (13 columns x 7 mm).

## (b) Panels
**Fig 7A (old 6A; S-006, A-050, A-087).** Unique spliced fragments, egg library 1 against egg library 2, all multi-exon genes as a
grey hexagon density (hexagon 2.2 mm, vertical colour bar, as in S21A), threshold lines at k; family gene models in FAMILY colour.
COUNT ON THE SELECTED MODELS: for family models the selected model of `model_selection` (curated where curated) plus every observed
junction inside the gene span, with UTR junctions counted separately (drawn as a second, open mark or a tick to the right, and in
the data table). Label the four strong-class models and TSOL16A; TSOL16A carries its 3'-UTR fragments (185 in the two libraries,
from data) so that it is not read as "spliced, one library" only. "Other genes" n700 filled 3 pt with white edge (no navy).
**Fig 7B (old 6A inset; A-049).** Spliced share of exon fragments in the egg libraries and in cysticercus libraries (dot + range,
two rows), own letter, left spine at 0 with x from -2, direct label instead of the floating key.
**Fig 7C (old 6B; S-026, A-051, A-053).** Spliced-read support of family gene models (columns, gene names at 45 degrees >= 5.1 mm)
per T. solium stage group (rows, stage vocabulary, n per row). Per-library normalisation: cell = mean unique spliced fragments per
library of the stage group (log colour, one bar); a dot in cells where >= 2 libraries have a spliced fragment. Study brackets with
names at the left (Sadlowski 2021, Castaneda-Carpio 2025, Orrego 2024, Wang 2021 as display names). Type strip with bracket heads
"18K", "16K", "45W/Tso31", "nearest type", "unnamed", "mixed". Hatch = single exon or not assessable. Stage rows of the selected
models (same counting basis as A).
**Fig 8A (new; S-028, A-047, A-048).** Rows: 18K, 16K, 45W, Tso31 (Taenia), EG95 (Echinococcus), "divergent, nearest type"
(pooled), "OAF, unnamed" (pooled), with the FAMILY strip at the left and n gene models per row and species in the data table.
Columns: stage libraries of T. multiceps (7), E. multilocularis (3 + the excluded run hatched), E. granulosus (2), grouped under bold
italic species bracket heads, stage words of consistency_rules 5 at 45 degrees, "n = 1" under every column, egg-containing libraries
marked. Cell = TPM summed over the type's models in that library (independent of how copies are split into models); log colour,
ONE bar; numerals per the compact formatter (<= 4 characters) if WP-STYLE provides it, else no numerals. Not-applicable cells
(type outside its genus, genus rule) are blank and keyed, distinct from 0 (not detected) and hatch (not assessed).
**FigS21 `s_egg_calibration` (old S15; A-085, A-086, A-087).** B with direct labels at the curves; "TPM in a cysticercus library, not
cultured"; "chosen k"; hexagon size and vertical bar as Fig 7A.
**FigS22 `s_rnaseq_qc` (old S16; A-088, A-089).** Label offset 6 pt; correlation matrix lower triangle only, bar in the freed corner.
**FigS23 `s_adhesion_expression` (old S20; A-095, A-096).** Rows = adhesion-domain families in census order (display names from the
registry, shared with S19) plus the OAF; A: median TPM per family x stage group (9 columns, annotated cells >= 6.5 x 3.6 mm, one
bar); B (below A): share of the family's genes with TPM >= 1 per stage group (integer %, n genes in the row label); C (beside A):
egg RNA evidence class counts per family (5 columns). Models with unreliable TPM excluded from medians and counted in the label.
Stage groups by study, studies not compared (legend). Per-gene values go to `ts_adhesion_gene_expression` (WP-TABLES).
**FigS24 `s_comparator_oaf_genes` (old 6C per gene; A-047, A-052, S-048).** OAF and mixed gene models of T. multiceps in two rows
of blocks (named and nearest-type models; unnamed models) so that columns are >= 2.2 mm; E. multilocularis and E. granulosus blocks
8 mm apart, gene labels 2 pt above their own strip; ONE common norm and one vertical bar; protein names roman (EM95, EG95-1); split
or disrupted models hatched in a row of marks.
**FigS25 `s_comparator_onca_genes` (old S17 oncA-like blocks; A-090).** Each block headed "oncA-like FnIII group" with the species;
one bar on the same norm rule.

## (c) Start from / retire
`fig6_stage.py` (`genus_types`, `strip_label`, `displayed_class`, `strip_rank`, `family_key_handles`, `display_name`, `label_column`,
`data_a`, `draw_a`, `data_b`, `order_b`, `row_text`, `stage_rows`, `draw_b`, `data_c`, `order_c`, `comparator_names`, `draw_c_block`),
`figS15_egg_evidence_calibration.py`, `figS16_rnaseq_qc.py`, `figS17_comparator_stage_all_classes.py` (`data`, `order_genes`,
`draw_block`), `figS20_adhesion_expression.py` (`load_data` only). Retire all five. Manifest: all seven ids of this package are new (old ids end at FigS20), so append their rows; the old rows
Fig6, FigS15, FigS16, FigS17, FigS20 are replaced by the owners of those new ids (WP-8, WP-7, WP-6, WP-7, WP-8), not by you.
`figio.supersede` each of your ids before the first render (moves any stale file of that name).

## (d) Registry inputs
Existing: `egg_spliced_scatter`, `egg_spliced_ladder`, `egg_background_composition`, `family_membership`, `family_member_table`,
`intron_support_by_stage`, `intron_support_by_library`, `model_intron_evidence`, `model_selection`, `junctions_genomewide`,
`splice_libraries`, `rnaseq_samples`, `xsp_family_stage`, `xsp_family_calls`, `tree_tips`, `egg_scatter`, `egg_evidence_genes`,
`egg_null_thresholds`, `egg_detection_power`, `rnaseq_pca`, `rnaseq_pca_variance`, `rnaseq_correlation`, `adhesome_master`,
`adhesome_counts_canonical`, `adhesion_families_config`, `gene_stage_summary`, `key_numbers`. New derived input:
`fig8_type_sums` (derive/fig8_type_sums.py from `xsp_family_stage` + `family_membership` + `xsp_family_calls`), and if needed
`fig7_selected_model_counts` (derive from `model_intron_evidence` + `model_selection` + `junctions_genomewide`).

## (e) Review issues of this package
<!-- ISSUES:BEGIN -->
- **A-047** (blocking; old Fig6 C -> FigS24.A [s_comparator_oaf_genes]; Fig8.A [stage_taeniids]; crop: `figures/review/art_editor/crops/Fig6_C_colourbars.png`)
  - Problem (reviewer): Three bars of about 26, 17 and 12 mm with different maxima for one quantity; the third reaches the bottom edge of the page; titles turned 90 degrees.
  - Fix (reviewer): One common norm (0 to the largest maximum) and one bar right of the T. multiceps block.
  - Instruction: One common norm and one vertical bar in the per-gene comparator figure; one bar for summed TPM in the per-type figure.
- **A-048** (blocking; old Fig6 all -> Fig7.A,B,C [stage_tsol]; Fig8.A [stage_taeniids]; FigS24.A [s_comparator_oaf_genes]; crop: none)
  - Problem (reviewer): Three panels of T. solium egg evidence, T. solium stage support and three comparator species; T. multiceps columns are 1.1 mm wide; the only key for the type colours is at the bottom right, 150 mm from panel A that uses them.
  - Fix (reviewer): Fig 6 = A + B (170 x 115 mm). Comparators = own figure (170 x 110 mm): T. multiceps block broken into two rows (named and nearest-type models; unnamed models) so that columns are 2.2 mm; Fig S17 then keeps only the oncA-like block, which it alone shows.
  - Instruction: Split: T. solium stage figure (~125 mm); per-type sums figure; per-gene comparators to supplement with >= 2.2-mm columns in two rows.
- **A-049** (should; old Fig6 A -> Fig7.B [stage_tsol]; crop: `figures/review/art_editor/crops/Fig6_A_inset.png`)
  - Problem (reviewer): An unlettered second plot in the corner of A; its first point is cut by the zero line (one of two egg points visible); the key 'other genes: ...' floats 40 mm from the points it explains; 35 x 25 mm of dead area under the inset.
  - Fix (reviewer): Make the inset panel B with its own letter and a left spine at 0 (xlim from -2); direct-label one navy point instead of the floating key; the gene labels move left to 3 mm from the plot.
  - Instruction: Inset becomes its own lettered panel, x from -2; direct label instead of the floating key.
- **A-050** (should; old Fig6 A -> Fig7.A [stage_tsol]; crop: `figures/review/art_editor/crops/Fig6_A_inset.png`)
  - Problem (reviewer): Navy (EVIDENCE) points in a panel whose highlighted points use FAMILY colours, in a figure whose key lists blue as 'OAF, unnamed'. A reader takes the navy points for unnamed OAF genes.
  - Fix (reviewer): Other genes in n700 (filled, 3 pt, white edge); only family genes carry a hue.
  - Instruction: Other genes n700 filled, 3 pt, white edge; only family genes carry a hue.
- **A-051** (should; old Fig6 B -> Fig7.C [stage_tsol]; crop: none)
  - Problem (reviewer): Type is encoded by colour only (and by tint for 'nearest type'); in greyscale 18K, 45W and the three tints merge. Panel C has bracket labels for the same strip, B has none.
  - Fix (reviewer): Bracket heads over the strip as in C: '18K', '16K', '45W/Tso31', 'nearest type' (tinted), 'unnamed', 'mixed'.
  - Instruction: Bracket heads over the strip: '18K', '16K', '45W/Tso31', 'nearest type', 'unnamed', 'mixed'.
- **A-052** (should; old Fig6 C -> FigS24.A [s_comparator_oaf_genes]; crop: `figures/review/art_editor/crops/Fig6_C_colourbars.png`)
  - Problem (reviewer): The gene label of the E. multilocularis block is set 1 mm under the last row of the T. multiceps block and reads as part of it; italic here, while 'EG95_1' etc. are roman.
  - Fix (reviewer): 8 mm between blocks; gene labels 2 pt above their own strip; one typographic class for the four names.
  - Instruction: 8 mm between blocks; labels 2 pt above their own strip; one typographic class (protein names roman).
- **A-053** (polish; old Fig6 B -> Fig7.C [stage_tsol]; crop: none)
  - Problem (reviewer): Rows are grouped by study by small gaps only; the studies are not named (consistency_rules 5 asks for it).
  - Fix (reviewer): Study names as brackets at the far left or right ('Sadlowski 2021', ...), as in Fig S20.
  - Instruction: Study brackets with names at the left.
- **A-085** (should; old FigS15 B -> FigS21.B [s_egg_calibration]; crop: `figures/review/art_editor/crops/FigS15_B_key_on_axis.png`)
  - Problem (reviewer): 'spliced-matched' stands on the x axis line and its tick marks; the key covers the last decade of the axis.
  - Fix (reviewer): Direct labels at the curves ('upper bound' at the grey curve near x = 3, 'spliced-matched' right of the ink curve near x = 10), as panel C does.
  - Instruction: Direct labels at the curves.
- **A-086** (polish; old FigS15 B,C -> FigS21.B,C [s_egg_calibration]; crop: none)
  - Problem (reviewer): 'TPM in a non-cultured cyst library' against the stage vocabulary 'cysticercus, not cultured'; 'chosen K' against axis '(k)'.
  - Fix (reviewer): 'TPM in a cysticercus library, not cultured'; 'chosen k'.
  - Instruction: 'TPM in a cysticercus library, not cultured'; 'chosen k'.
- **A-087** (polish; old FigS15 A -> FigS21.A [s_egg_calibration]; Fig7.A [stage_tsol]; crop: none)
  - Problem (reviewer): Large touching hexagons and a horizontal colour bar here; small separate hexagons and a vertical bar in Fig 6A for the same kind of plot.
  - Fix (reviewer): Same gridsize rule (hexagon 2.2 mm) and vertical bar in both.
  - Instruction: One hexagon size (2.2 mm) and a vertical colour bar in both (density primitive).
- **A-088** (polish; old FigS16 A -> FigS22.A [s_rnaseq_qc]; crop: none)
  - Problem (reviewer): 'Castaneda-Carpio et al. 2025, n = 21' touches its cluster; 21 squares are stacked in 3 mm.
  - Fix (reviewer): Label offset 6 pt; the cluster is resolved in panel B, say so by a hairline frame or leave as is.
  - Instruction: Label offset 6 pt.
- **A-089** (polish; old FigS16 D -> FigS22.D [s_rnaseq_qc]; crop: none)
  - Problem (reviewer): A symmetric matrix drawn in full: 1,089 saturated cells for 528 values.
  - Fix (reviewer): Lower triangle only; colour bar in the freed corner.
  - Instruction: Lower triangle only; colour bar in the freed corner.
- **A-090** (should; old FigS17 all -> FigS25.A [s_comparator_onca_genes]; crop: none)
  - Problem (reviewer): Blocks 1, 3 and 4 are Fig 6C again; the second block is headed 'T. multiceps' like the first and only the colour of its strip says that it is the oncA-like group; three colour bars; the lower blocks leave the right half empty.
  - Fix (reviewer): After the split of Fig 6: S17 = oncA-like blocks of the three species, each headed 'oncA-like FnIII group', one colour bar.
  - Instruction: Only the oncA-like blocks, each headed 'oncA-like FnIII group'; one colour bar.
- **A-095** (blocking; old FigS20 all -> FigS23.A,B,C [s_adhesion_expression]; TableS24 [ts_adhesion_gene_expression]; crop: `figures/review/art_editor/crops/FigS20_columns.png`)
  - Problem (reviewer): 168 gene columns about 0.55 mm wide: no gene can be found; the OAF block (the subject of the paper) is three large hatched rectangles; three colour bars with three maxima; panel letters A-D name studies, not panels; 17 column-group labels with 17 leaders.
  - Fix (reviewer): Summarise per family: rows = stage groups, columns = 18 families, cell = median TPM of the family (number in the cell, 6.5-mm cells), second small matrix = genes with TPM >= 1 / genes; egg evidence as counts per class per family. One colour bar. The per-gene values are Table S20/S21. If the per-gene view is kept: one family block per row at 1.5-mm columns over two pages.
  - Instruction: Family x stage matrix of medians (6.5 x 3.6-mm annotated cells), share-transcribed matrix, egg-class counts, one bar; per-gene values to ts_adhesion_gene_expression. [tables: WP-TABLES builds ts_adhesion_gene_expression]
- **A-096** (should; old FigS20 all -> FigS23.A [s_adhesion_expression]; FigS19.A [s_adhesion_census]; crop: none)
  - Problem (reviewer): 'TSP1 repeat', 'Ig superfamily', 'LDL receptor class A', lower case, against 'Thrombospondin type-1 repeat proteins', 'Immunoglobulin-superfamily domain proteins', 'LDL-receptor class A repeat proteins' in Fig S18.
  - Fix (reviewer): One display name per family in the registry (short form), used by both figures and Table S19.
  - Instruction: One short display name per family from the registry, used by both figures and ts_census. [registry entry: WP-STYLE]
- **S-006** (blocking; old Fig 6 A (and B, Table 3) -> Fig7.A [stage_tsol]; crop: none)
  - Problem (reviewer): The egg evidence is counted on the introns of the WBPS19 models, including the TSOL18 model that Fig 5A shows to be wrong. The 1,165 and 3,114 fragments of TSOL18 (4,279 together) are 271 at intron 1, 0 at the wrong WBPS19 intron 2 and 4,008 at the junction 3,007-3,084, which the curated model places in the 3' UTR: 94 % of the headline count comes from a 3'-UTR intron. The coding introns of the curated model carry 1,201 and 2,334 fragments in the two libraries (3,535 together). For TSOL16A the annotation does not include the corresponding junction, so the gene is drawn at (1, 0), class 'spliced, one library', although 185 unique spliced fragments lie on its 3'-UTR intron (5,801-5,879) in the same two libraries. The class of a gene therefore depends on whether its annotation happens to contain a 3'-UTR intron, and the figure understates the second vaccine antigen.
  - Fix (reviewer): Count the egg evidence of family models on the selected models (curated where curated) plus every observed junction inside the gene span, UTR junctions shown separately; or keep the WBPS19 count and (i) state its composition for TSOL18 in the legend, (ii) label TSOL16A in panel A with '1 and 0 on coding introns; 185 on the 3'-UTR intron (Fig S14A)', (iii) change the Table 3 entry for TSOL16A accordingly. Give per-library counts for the curated TSOL18 introns. Do not let the text say that TSOL16 was not detected in eggs.
  - Instruction: Recount on the selected models, UTR junctions separately; label TSOL16A with its 3'-UTR fragments; legend states composition; Table 3 egg class corrected by WP-TABLES. [data handover: per-model egg counts on the selected models; tables: Table 3]
- **S-026** (should; old Fig 6 B -> Fig7.C [stage_tsol]; crop: none)
  - Problem (reviewer): A cell is the sum over the libraries of a stage group, and the groups have 1, 2, 3 or 6 libraries. Groups with six libraries are darker for that reason alone; the row of the second study (n = 1) is pale. The legend warns about columns, not about rows.
  - Fix (reviewer): Plot the mean (or the maximum) per library, or print 'sum over n libraries; rows are not compared' on the panel. Mark with a dot the cells in which at least two libraries have a spliced fragment, so that support in one library is not read as support in six.
  - Instruction: Per-library normalisation (mean per library); dot where >= 2 libraries have a spliced fragment; n per row kept.
- **S-028** (should; old Fig 6 C -> Fig8.A [stage_taeniids]; FigS24.A [s_comparator_oaf_genes]; crop: none)
  - Problem (reviewer): The weakest evidence of the paper takes the largest panel of a 210-mm figure: one library per stage, and nearly all 18K- and 16K-type models of T. multiceps are flagged split or disrupted, so their per-gene TPM is, in the legend's own words, not a reliable value.
  - Fix (reviewer): Move C to the supplement (it is Fig S17 without the oncA-like block) and keep in the main figure a strip of four rows: TPM summed per named type (18K, 16K, 45W, Tso31; EG95 for Echinococcus) per stage library, which does not depend on how the copies are split into models. Fig 6 then fits 120 mm.
  - Instruction: Main: TPM summed per named type per stage library (n = 1 shown); per-gene heat maps to the supplement.
- **S-048** (polish; old Fig 6 C -> FigS24.A [s_comparator_oaf_genes]; crop: none)
  - Problem (reviewer): EM95 is a protein name (roman by the nomenclature rule); the E. granulosus labels are gene-set identifiers.
  - Fix (reviewer): 'EM95' roman, or label by gene identifier in both species.
  - Instruction: Protein names roman (EM95, EG95-1); one class per label row.

Issues on these products owned by another package (read them; do not mark them): S-027 (WP-LEGENDS).
<!-- ISSUES:END -->

Module rules that bite here: A-002, A-003, A-004, A-006, A-007, A-009 (EG95_1), A-015, A-016.

## (f) Wording
- "TSOL18 is transcribed in eggs" with the two fragment counts on the selected model; never "only TSOL18"; "stool-derived eggs of
  unknown maturity"; egg libraries "contain the oncosphere; mostly genomic DNA"; counts at collapsed loci are sums over copies.
- Comparators: single libraries, "n = 1" on the figure, descriptive, no test; T. multiceps oncospheres "hatched"; E. granulosus
  "expressed in activated oncospheres", never "enriched"; nothing on the T. solium adult. Fig 8's message must be checked against
  the drawn sums; if the sums do not show it, report and propose a new message (the TSV message is provisional).
- "egg RNA evidence class (unique spliced fragments)", never "egg-expressed" or "egg TPM".

## (g) Data handover
`# HANDOVER: egg counts on the selected models` (S-006; until then derive from `model_intron_evidence`, which holds curated and
WBPS19 introns per egg library); module 06 and 13 re-runs after freeze 2 (strict mode stays STALE until then).

## (h) Acceptance
- Sizes as in (a); strict lint; validator PASS for all seven ids. Fig 7A data >= 42 mm; C heads at >= 5.1 mm; Fig 8 cells
  >= 6.5 x 3.6 mm; S24 columns >= 2.2 mm; one colour bar per quantity per figure.
- Re-make `Fig6_A_inset.png`, `Fig6_C_colourbars.png`, `FigS15_B_key_on_axis.png`, `FigS20_columns.png` regions from the new figures
  (`figures/review/recheck/Fig7_A-049.png`, `FigS24_A-047.png`, `FigS21_A-085.png`, `FigS23_A-095.png`) and compare; crops for S-006
  (TSOL16A label), S-026, A-051, A-053.
- Draft legend notes per key in `figures/legends/drafts/`; RESPONSE rows; QA_LOG.
