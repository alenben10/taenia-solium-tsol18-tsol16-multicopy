# The figure and table set after the review (binding map)

Planning editor, 2026-12-13. Implements CONTRIBUTING section 7 (revision phase), the orchestrator's set (7.3), the accepted form
changes (7.4), rulings 10-14 and the two reviews (`figures/review/art_editor/`, `figures/review/science/`). The machine-readable
map is `figures/FIGURE_SET_FINAL.tsv` (one row per figure and table); `figures/review/RESPONSE.tsv` tracks all 160 review issues;
the work briefs are `workflow/18_figures/redesign/WP-*.md`; conflicts and questions are in `redesign/PLAN_NOTES.md`.

Update 2026-12-13 (WP-LEGENDS, after the figure work packages): sizes in section 1 and the TSV column `height_mm` are
the built sizes of `workflow/18_figures/figures.tsv` / `extras.tsv` (the planned heights stay in `height_mm_budget`); the
TSV column `message` holds the sentences the coders and QA editors proposed where the drawn data differ from the
provisional message (LEAD_RULINGS 10; ruling wordings kept); section 0 maps old ids to new ids.

Rules of the map.
- A **key** (lower snake case) names each product for good; it is never renumbered. Legends, tables and scripts cite products
  only as `{ref:<key>}` or `{ref:<key>.<panel>}` (resolved from the TSV); a renumbering is one edit of `new_id` here.
- `new_id` of a supplementary figure or table follows the order of first mention (section 4).
- Main figures are 170 mm wide and at most 180 mm high; supplementary figures at most 215 mm. Minimum sizes (STYLE_GUIDE 2,
  5.6, 7 and STYLE_AMENDMENTS): depth rows >= 12 mm; labelled matrix rows >= 3.6 mm; annotated cells >= 6.5 x 3.6 mm; heat-map
  columns >= 2 mm; 45-degree heads at >= 5.1-mm pitch; data area >= 35 mm (both directions) for every x-y plot. Categorical
  dot-and-range plots with labelled rows are row plots (3.6 mm per row), not x-y plots.
- Nothing of the old set is lost: section 6 maps every old panel to its new place.

## 0. Old id -> new id

Old ids are those of the build of 2026-12-12 22:22 that the two reviews judged (`figures/superseded/`); the new
ids are the current numbering of this map. A product is cited only by its key (`{ref:key}`), so the new id may change; this
table is for reading the reviews and `figures/review/RESPONSE.tsv`.

| old id | new id (key) |
|---|---|
| Fig1 | Fig1 (`design`), GraphicalAbstract (`graphical_abstract`), Table1 (`t_material`) |
| Fig2 | FigS11 (`s_boundary`), Fig5 (`family`) |
| Fig3 | Fig2 (`locus`), Fig3 (`unit_species`) |
| Fig4 | Fig4 (`copy_number`), FigS7 (`s_family_dosage`) |
| Fig5 | Fig6 (`gene_models`) |
| Fig6 | Fig7 (`stage_tsol`), Fig8 (`stage_taeniids`), FigS24 (`s_comparator_oaf_genes`) |
| FigS1 | FigS13 (`s_embedding`), FigS11 (`s_boundary`) |
| FigS2 | FigS12 (`s_boundary_grid`), FigS11 (`s_boundary`) |
| FigS3 | FigS16 (`s_recall`) |
| FigS4 | FigS14 (`s_structure`) |
| FigS5 | FigS15 (`s_stable_groups`) |
| FigS6 | FigS17 (`s_synteny_arrays`) |
| FigS7 | Fig2 (`locus`), FigS1 (`s_contigs`) |
| FigS8 | FigS2 (`s_depth_other_loci`) |
| FigS9 | FigS5 (`s_copy_number_named_oaf`), FigS6 (`s_copy_number_onca`) |
| FigS10 | FigS3 (`s_library_gc`), FigS8 (`s_genome_collapse`) |
| FigS11 | Fig4 (`copy_number`), FigS9 (`s_read_variants`) |
| FigS12 | Fig2 (`locus`), Fig3 (`unit_species`), FigS4 (`s_longread`) |
| FigS13 | Fig4 (`copy_number`), FigS10 (`s_xsp_copy_number`) |
| FigS14 | FigS20 (`s_other_gene_structures`), TableS22 (`ts_mixed_architecture`) |
| FigS15 | FigS21 (`s_egg_calibration`) |
| FigS16 | FigS22 (`s_rnaseq_qc`) |
| FigS17 | FigS24 (`s_comparator_oaf_genes`), FigS25 (`s_comparator_onca_genes`) |
| FigS18 | FigS19 (`s_adhesion_census`) |
| FigS19 | FigS18 (`s_family_screen`) |
| FigS20 | FigS23 (`s_adhesion_expression`), TableS24 (`ts_adhesion_gene_expression`) |
| GraphicalAbstract | GraphicalAbstract (`graphical_abstract`) |
| Table1 | Table1 (`t_material`) |
| Table2 | Table2 (`t_copy_number`) |
| Table3 | Table3 (`t_named_members`) |
| TableS1 | TableS1 (`ts_data_sources`) |
| TableS2 | TableS26 (`ts_key_numbers`) |
| TableS3 | TableS8 (`ts_membership`) |
| TableS4 | TableS9 (`ts_complement`) |
| TableS5 | TableS10 (`ts_boundary`) |
| TableS6 | TableS15 (`ts_recall`) |
| TableS7 | TableS11 (`ts_absence`) |
| TableS8 | TableS14 (`ts_stable_bipartitions`) |
| TableS9 | TableS16 (`ts_synteny`) |
| TableS10 | TableS13 (`ts_structure`) |
| TableS11 | TableS5 (`ts_locus_copy_number`) |
| TableS12 | TableS3 (`ts_junctions`) |
| TableS13 | TableS6 (`ts_variant_reads`) |
| TableS14 | TableS7 (`ts_genotypes`) |
| TableS15 | TableS4 (`ts_unit_species`) |
| TableS16 | TableS21 (`ts_gene_models`) |
| TableS17 | TableS23 (`ts_egg_evidence`) |
| TableS18 | TableS25 (`ts_comparator_calls`) |
| TableS19 | TableS19 (`ts_census`) |
| TableS20 | TableS20 (`ts_host_panel`) |
| TableS21 | TableS17 (`ts_screen`) |
| TableS22 | TableS18 (`ts_large_family_share`) |
| TableS23 | TableS12 (`ts_genome_search`) |
| TableS24 | TableS27 (`ts_claims`) |
| TableS25 | TableS2 (`ts_nomenclature`) |
| TableS26 | TableS28 (`ts_methods`) |
| FigS14B (as a table) | TableS22 (`ts_mixed_architecture`) |
| FigS20 per-gene values (as a table) | TableS24 (`ts_adhesion_gene_expression`) |

## 1. The set

<!-- SETTABLE:BEGIN -->
<!-- "after declutter": the ids of redesign/DECLUTTER.md (lead, 2026-12-13 10:15); the map figures/FIGURE_SET_FINAL.tsv carries them as new_id -->
| new id | key | kind | old ids | size (mm, as built) | WP | script | after declutter |
|---|---|---|---|---|---|---|---|
| Fig1 | `design` | main | Fig1A; Fig1B; Fig1C (incl. RNA-seq list) | 170 x 180 | WP-1 | fig1_design.py | Fig1 |
| Fig2 | `locus` | main | FigS7 (TSOL18 block); FigS12A (T. solium rows); Fig3A; Fig3B; Fig3C | 170 x 180 | WP-2 | fig2_tsol18_locus.py | Fig2 |
| Fig3 | `unit_species` | main | FigS12A (other species rows); Fig3D; Fig3E; FigS12B (three mini-plots) | 170 x 175 | WP-3 | fig3_18k_unit_species.py | Fig3 |
| Fig4 | `copy_number` | main | Fig4A; Fig4C; Fig4D; FigS11A; new panel E (data of FigS13 and the read team's T. multiceps values) | 170 x 180 | WP-4 | fig4_copy_number.py | Fig4 |
| Fig5 | `family` | main | Fig2C; Fig2B (compact); Fig2D | 170 x 180 | WP-6 | fig5_family.py | Fig5 |
| Fig6 | `gene_models` | main | Fig5A; Fig5B; Fig5C | 170 x 180 | WP-8 | fig6_gene_models.py | Fig6 |
| Fig7 | `stage_tsol` | main | Fig6A (scatter); Fig6A (inset); Fig6B | 170 x 150 | WP-9 | fig7_stage_tsol.py | Fig7 |
| Fig8 | `stage_taeniids` | main | Fig6C (as per-type sums; per-gene view to FigS24) | 170 x 105 | WP-9 | fig8_stage_taeniids.py | Fig8 |
| GraphicalAbstract | `graphical_abstract` | extra | GraphicalAbstract; Fig1A drawing | 170 x 60 | WP-1 | graphical_abstract.py | GraphicalAbstract |
| FigS1 | `s_contigs` | supplementary | FigS7 (TSOL16 block; Tso31/TSO45 block) | 132 x 85 | WP-2 | figS_contigs.py | FigS3 |
| FigS2 | `s_depth_other_loci` | supplementary | FigS8A; FigS8B | 170 x 200 | WP-2 | figS_depth_other_loci.py | FigS4 |
| FigS3 | `s_library_gc` | supplementary | FigS10A; FigS10B; FigS10C | 170 x 135 | WP-5 | figS_library_gc.py | FigS5 |
| FigS4 | `s_longread` | supplementary | FigS12B (read stack); FigS12C | 170 x 175 | WP-3 | figS_longread.py | FigS7 |
| FigS5 | `s_copy_number_named_oaf` | supplementary | FigS9 (named loci, OAF-only loci) | 170 x 210 | WP-5 | figS_copy_number_named_oaf.py | FigS10 |
| FigS6 | `s_copy_number_onca` | supplementary | FigS9 (oncA-like loci) | 85 x 195 | WP-5 | figS_copy_number_onca.py | FigS11 |
| FigS7 | `s_family_dosage` | supplementary | Fig4B | 132 x 95 | WP-5 | figS_family_dosage.py | FigS12 |
| FigS8 | `s_genome_collapse` | supplementary | FigS10D; FigS10E; new 21-mer spectrum panel | 170 x 170 | WP-5 | figS_genome_collapse.py | FigS13 |
| FigS9 | `s_read_variants` | supplementary | FigS11B; FigS11C | 170 x 185 | WP-4 | figS_read_variants.py | FigS15 |
| FigS10 | `s_xsp_copy_number` | supplementary | FigS13 | 170 x 200 | WP-4 | figS_xsp_copy_number.py | FigS8 |
| FigS11 | `s_boundary` | supplementary | Fig2A; FigS2B; FigS1B | 170 x 170 | WP-6 | figS_boundary.py | FigS17 |
| FigS12 | `s_boundary_grid` | supplementary | FigS2A | 170 x 165 | WP-6 | figS_boundary_grid.py | FigS18 |
| FigS13 | `s_embedding` | supplementary | FigS1A | 170 x 125 | WP-6 | figS_embedding.py | FigS19 |
| FigS14 | `s_structure` | supplementary | FigS4A; FigS4B; FigS4C | 170 x 140 | WP-6 | figS_structure.py | FigS20 |
| FigS15 | `s_stable_groups` | supplementary | FigS5 | 170 x 190 | WP-7 | figS_stable_groups.py | FigS21 |
| FigS16 | `s_recall` | supplementary | FigS3A; FigS3B; FigS3C | 170 x 210 | WP-6 | figS_recall.py | FigS22 |
| FigS17 | `s_synteny_arrays` | supplementary | FigS6A; FigS6B; FigS6C; FigS6D-G (one panel) | 170 x 175 | WP-7 | figS_synteny_arrays.py | FigS23 |
| FigS18 | `s_family_screen` | supplementary | FigS19A; FigS19B; FigS19C | 170 x 165 | WP-7 | figS_family_screen.py | FigS24 |
| FigS19 | `s_adhesion_census` | supplementary | FigS18 (all blocks) | 170 x 185 | WP-7 | figS_adhesion_census.py | FigS25 |
| FigS20 | `s_other_gene_structures` | supplementary | FigS14A | 170 x 145 | WP-8 | figS_other_gene_structures.py | FigS27 |
| FigS21 | `s_egg_calibration` | supplementary | FigS15A; FigS15B; FigS15C | 170 x 115 | WP-9 | figS_egg_calibration.py | FigS29 |
| FigS22 | `s_rnaseq_qc` | supplementary | FigS16A; FigS16B; FigS16C; FigS16D | 170 x 190 | WP-9 | figS_rnaseq_qc.py | FigS30 |
| FigS23 | `s_adhesion_expression` | supplementary | FigS20A-D | 170 x 185 | WP-9 | figS_adhesion_expression.py | FigS31 |
| FigS24 | `s_comparator_oaf_genes` | supplementary | Fig6C (per gene); FigS17 (OAF and mixed blocks) | 170 x 175 | WP-9 | figS_comparator_oaf_genes.py | FigS33 |
| FigS25 | `s_comparator_onca_genes` | supplementary | FigS17 (oncA-like blocks) | 170 x 140 | WP-9 | figS_comparator_onca_genes.py | FigS34 |
| – | `s_material` | supplementary | Fig1B (species x evidence matrix); Fig1C (libraries and RNA-seq listing) | 170 x – | WP-1 | figS_material.py | FigS1 |
| – | `s_locus_detail` | supplementary | Fig2 (four-assembly strip; other three libraries; GC row; full junction census with intervals; excluded arrangement) | 170 x – | WP-2 | figS_locus_detail.py | FigS2 |
| – | `s_unit_species_detail` | supplementary | Fig3 (all-species rows; reads per junction; J typing; spanning reads) | 170 x – | WP-3 | figS_unit_species_detail.py | FigS6 |
| – | `s_copy_number_estimates` | supplementary | Fig4A (in full: other joint estimates, range bars, GA IIx note) | 170 x – | WP-4 | figS_copy_number_estimates.py | FigS9 |
| – | `s_variant_sites` | supplementary | Fig4C/D (Y38H, synonymous site); FigS9 control (heterozygous-looking sites vs depth) | 170 x – | WP-4 | figS_variant_sites.py | FigS14 |
| – | `s_family_matrix` | supplementary | Fig5A (full matrix with completeness, mixed, oncA-like) | 170 x – | WP-6 | figS_family_matrix.py | FigS16 |
| – | `s_split_gene` | supplementary | Fig6B (split gene TsM_000085200 / TsM_000120000; TsM_000334200) | 170 x – | WP-8 | figS_split_gene.py | FigS26 |
| – | `s_stage_tsol_genes` | supplementary | Fig7B (per-gene heat map) | 170 x – | WP-9 | figS_stage_tsol_genes.py | FigS28 |
| – | `s_stage_taeniids_types` | supplementary | Fig8 (numeric per-type matrix) | 170 x – | WP-9 | figS_stage_taeniids_types.py | FigS32 |
| Table1 | `t_material` | main table | Table1 | - | WP-TABLES | tables/ | Table1 |
| Table2 | `t_copy_number` | main table | Table2 | - | WP-TABLES | tables/ | Table2 |
| Table3 | `t_named_members` | main table | Table3 | - | WP-TABLES | tables/ | Table3 |
| TableS1 | `ts_data_sources` | supplementary table | TableS1 | - | WP-TABLES | tables/ | TableS1 |
| TableS2 | `ts_nomenclature` | supplementary table | TableS25 | - | WP-TABLES | tables/ | TableS2 |
| TableS3 | `ts_junctions` | supplementary table | TableS12 | - | WP-TABLES | tables/ | TableS3 |
| TableS4 | `ts_unit_species` | supplementary table | TableS15 | - | WP-TABLES | tables/ | TableS4 |
| TableS5 | `ts_locus_copy_number` | supplementary table | TableS11 | - | WP-TABLES | tables/ | TableS5 |
| TableS6 | `ts_variant_reads` | supplementary table | TableS13 + new part (TSA18 forms, from r2_tsag_tsa18_read_support) | - | WP-TABLES | tables/ | TableS6 |
| TableS7 | `ts_genotypes` | supplementary table | TableS14 | - | WP-TABLES | tables/ | TableS7 |
| TableS8 | `ts_membership` | supplementary table | TableS3 | - | WP-TABLES | tables/ | TableS8 |
| TableS9 | `ts_complement` | supplementary table | TableS4 | - | WP-TABLES | tables/ | TableS9 |
| TableS10 | `ts_boundary` | supplementary table | TableS5 | - | WP-TABLES | tables/ | TableS10 |
| TableS11 | `ts_absence` | supplementary table | TableS7 | - | WP-TABLES | tables/ | TableS11 |
| TableS12 | `ts_genome_search` | supplementary table | TableS23 | - | WP-TABLES | tables/ | TableS12 |
| TableS13 | `ts_structure` | supplementary table | TableS10 | - | WP-TABLES | tables/ | TableS13 |
| TableS14 | `ts_stable_bipartitions` | supplementary table | TableS8 | - | WP-TABLES | tables/ | TableS14 |
| TableS15 | `ts_recall` | supplementary table | TableS6 | - | WP-TABLES | tables/ | TableS15 |
| TableS16 | `ts_synteny` | supplementary table | TableS9 | - | WP-TABLES | tables/ | TableS16 |
| TableS17 | `ts_screen` | supplementary table | TableS21 | - | WP-TABLES | tables/ | TableS17 |
| TableS18 | `ts_large_family_share` | supplementary table | TableS22 | - | WP-TABLES | tables/ | TableS18 |
| TableS19 | `ts_census` | supplementary table | TableS19 | - | WP-TABLES | tables/ | TableS19 |
| TableS20 | `ts_host_panel` | supplementary table | TableS20 | - | WP-TABLES | tables/ | TableS20 |
| TableS21 | `ts_gene_models` | supplementary table | TableS16 | - | WP-TABLES | tables/ | TableS21 |
| TableS22 | `ts_mixed_architecture` | supplementary table | FigS14B (new table) | - | WP-TABLES | tables/ | TableS22 |
| TableS23 | `ts_egg_evidence` | supplementary table | TableS17 | - | WP-TABLES | tables/ | TableS23 |
| TableS24 | `ts_adhesion_gene_expression` | supplementary table | FigS20 per-gene values (new table) | - | WP-TABLES | tables/ | TableS24 |
| TableS25 | `ts_comparator_calls` | supplementary table | TableS18 | - | WP-TABLES | tables/ | TableS25 |
| TableS26 | `ts_key_numbers` | supplementary table | TableS2 | - | WP-TABLES | tables/ | TableS26 |
| TableS27 | `ts_claims` | supplementary table | TableS24 | - | WP-TABLES | tables/ | TableS27 |
| TableS28 | `ts_methods` | supplementary table | TableS26 | - | WP-TABLES | tables/ | TableS28 |
<!-- SETTABLE:END -->

## 2. Height budgets of the main figures (mm; 170 mm wide)

Each budget is the sum of its rows; "gaps" includes panel letters (12 pt) and inter-panel space. A coder may move millimetres
between rows of a figure, never below a minimum and never above the total.

**Fig 1 `design` - 175.** Row 1: A schematic, full width, 36 (drawing scaled to the full width; row heads right-aligned 2 mm
left of it; 'the simplest case; the TSOL18 locus is more complex' under the genome track). Gap 4. Row 2: 135 = column heads 26
(B: nine heads at 45 degrees and 5.5-mm pitch, or two bracket heads with short heads; C: two horizontal two-line heads) + 28
species rows x 3.6 = 101 + key 8. C sits beside B (B ~95 mm wide incl. names and strip; C ~72 mm): genomic block 15 rows (6
genotype heads + 9 libraries) x 3.6 = 54, RNA-seq block 14 rows (head, 4 study brackets, 9 stage groups with n squares) x 3.6 = 50;
the first rows of B and C align. Species-group names go to the key (strip between names and cells). Total 36 + 4 + 135 = 175.

**Fig 2 `locus` - 176.** A strip 20 (4 assembly rows x 4 + head; contig length at right; S12A unit/partial-unit/flank encoding with
the TSOL18 gene marked). B depth 88 = 5 depth rows x 12 = 60 + GC row 8 + gene row 6 (exon-intron glyphs for both genes) +
N-position row 2 + unit band label and flank bracket 4 + x axis 8; labels outside right (34 mm reserved). C junctions 34 = row
heading 4 + arcs at fixed 6/10/14 mm with apex labels 18 + stubs with labels below 8 + line-style key 4. D arrangement 22 = two
outline rows x 6 + key 6 + label column. Gaps 12. Total 176.

**Fig 3 `unit_species` - 172.** A architecture 38 = 5 rows x 6 (T. solium WBPS19 reference, T. saginata, T. asiatica, T. multiceps
LG5 array, T. multiceps other unit copies; one-line labels) + key 8. B dot plot 46 (data 40 x 40 at equal scales within the LG5
window, strips 0.8 mm outside, unit lengths and identity printed) and C array row 30 share the LG5 x axis (axis 8 included in C).
Row 3: D units per read (x-y, data 35 x 35), E reads typed to each J sequence (4 rows), F reads spanning in one alignment (9 rows
x 3.8); row height 48 = data 35 + axis 10 + head 3. Gaps 10. Total 38 + 76 + 48 + 10 = 172.

**Fig 4 `copy_number` - 176.** Row 1 (56): A 112 mm wide, data 42 (y 0-8, x six loci with two-line labels 8, top annotations 4);
the right 55 mm hold A's key (five library marks by shape, depth filled / k-mers open, two range kinds, three joint-estimate
ticks) and the R10 companion statement. Row 2 (56): B and C share one-line row labels (genotype as a group label, platform or
material as the row label; 9 rows x 4.6 = 41) + heads 6 + axes 9; axes >= 20 mm wide each (B Y69; C T37M, Y38H, and the
synonymous site as a k/n column). Row 3 (50): D control, x-y, 70 mm wide, data 35 x 35; E cross-species, 100 mm wide, 4 species
rows x 6 = 24 + axis 10 + caveat lines 8 + key 6. Gaps 14. Total 176. D is directly under B-C in the column that holds the
variant panels; the legend cites B-D as one argument (see PLAN_NOTES on "beside").

**Fig 5 `family` - 175.** Row 1 (125): A matrix 110 mm wide = heads 22 (12 columns at 5.5-mm pitch, type blocks 3) + 22 species
rows x 3.6 = 79 + completeness axis 7 + 'counts are not family sizes' line 4 + key with group names 13. B (top right, 58 mm wide):
pooled recall against divergence (data 35 x 35, split divergences as two ticks with a two-entry key) + held-out specificity as
three k/n lines with bounds (12). Gap 4. Row 2 (38): C three paired strips side by side (heads 4, two rows 16, interval label 4,
scale bar 6, key 8). Gaps 8. Total 175.

**Fig 6 `gene_models` - 172.** A 56 = three stage rows x 13 (arcs capped at 9 mm + label 4) + three model rows x 4.5 with the score
at the right of each + axis 4. Inset row 20 (2,940-3,090 bp, connectors to A). B 44 = two rows of blocks on common baselines
(2 x 18) + one scale bar 4 + heads 4. C 42 = four tile rows x 5.5 + names at 45 degrees 8 + key 12. Gaps 10. Total 172.

**Fig 7 `stage_tsol` - 125.** Row 1 (58): A scatter 92 mm wide (data 42 x 42, gene labels in a 25-mm column); B spliced share 75 mm
wide, two rows (egg; cysticercus) x 6 + axis 10 + head 4, top-aligned with A. Row 2 (57): C 9 stage rows x 3.6 = 32 + gene heads
at 45 degrees (pitch >= 5.1; ~23 models -> 117 mm) 13 + type strip 3 + bracket heads 5 + n column; study brackets at the left;
one colour bar at the right. Gaps 10. Total 125.

**Fig 8 `stage_taeniids` - 85.** A 7 type rows x 4.5 = 32 (type strip at left; annotated cells 7 x 4.5 mm) + stage heads at 45
degrees 34 + 'n = 1' row 4 + species bracket heads 5 + colour bar / key 10. Width: labels 35 + 13 columns x 7 = 91 + bar 20.

### 2.1 Why Fig 7 and Fig 8 are not merged
Stacked, the two need 125 + 4 + 85 = 214 mm (at the tightest 116 + 4 + 61 = 181 mm with the comparator stage heads shortened):
over 180 mm. A side-by-side layout (comparator matrix beside the scatter, T. solium heat map below) fits in about 132 mm and
keeps every minimum, but (i) it interleaves the comparator species between the T. solium panels in reading order, and (ii) it
puts two different quantities (unique spliced fragments; summed TPM) on the same seq_blue ramp in one figure, the confusion
A-004/A-047 removed. The set therefore keeps eight main figures. If a journal limits main figures to seven, the side-by-side
variant is the fallback (PLAN_NOTES, question 1).

## 3. Supplementary figures: form changes

- `s_stable_groups` is a presence table of stable groups (A-062), not a tree; the Newick file carries the branch lengths.
- Old S9 is split in two (`s_copy_number_named_oaf`, 88 rows in two columns; `s_copy_number_onca`, 38 rows, 85 mm wide) with range +
  median tick + GA IIx diamond + k-mer open range per row (A-069); per-library values live in `ts_locus_copy_number`. Rows are
  labelled by gene name, gene model or contig position, never by locus ID.
- Old S10 is untangled into `s_library_gc` (GC response, GA IIx ratio vs GC, reproducibility; cited first by the locus figure) and
  `s_genome_collapse` (window-depth histograms as five rows, collapsed sequence by class, the 21-mer spectrum of S-005 / R13).
- `s_adhesion_expression` is a family x stage matrix of medians (A-095) with a share-transcribed matrix and egg-class counts; the
  per-gene values go to the new table `ts_adhesion_gene_expression`.
- Old S6 D-G are one panel (A-064). Old S14B becomes the table `ts_mixed_architecture` (A-082); `s_other_gene_structures` is old
  S14A alone. Old S17 after the split keeps only the oncA-like blocks (`s_comparator_onca_genes`, A-090); the per-gene OAF view
  of old 6C is `s_comparator_oaf_genes` (two rows of blocks, columns >= 2.2 mm, one colour bar).
- Old S13 is split into two quantities (S-004): copies of the 18K unit per haploid genome (A) and read copies per assembled copy
  (B), with the ruling-11 caveat and the true number of libraries per species.
- Old S1, S2 and Fig 2A are regrouped: `s_boundary` (component size against threshold, bridging-unit removal, join levels between
  named types "not a phylogeny"), `s_boundary_grid` (old S2A), `s_embedding` (old S1A).

The science reviewer's section 5 is followed: order locus -> copy number -> family -> gene models -> stage (item 1); four-assembly
strip opens the locus figure (2); copy-number panel E, the control panel and the ruled estimate (3); acceptor inset and one-line
scores (4); stage figure recounted on selected models, normalised per library, per-type sums for comparators with the per-gene
heat map in the supplement (5, with the comparators in their own main figure per 7.3); S13 split (6); graphical abstract with a
real depth step (7); nothing dropped, S20 kept in summary form (8).

## 4. Order of first mention

Results follow the main figures (1 design, 2 locus, 3 unit across species, 4 copy number, 5 family, 6 gene models, 7 stage in
T. solium, 8 stage in other taeniids). A supplementary figure or table is numbered with the first main figure whose claim it
supports, and within that figure in the order in which the legend cites it (panel order). The legend citation order is part of
WP-LEGENDS' brief and must keep this numbering.

- Fig 1: no supplementary figure (Fig 1B and 1C are the data overview); tables `ts_data_sources`, `ts_nomenclature`.
- Fig 2: `s_contigs` (A: one locus per assembly, other loci), `s_depth_other_loci` (B: same depth form for the TSOL16 and
  45W/Tso31 contigs), `s_library_gc` (B: the GA IIx GC-linked excess); table `ts_junctions` (C).
- Fig 3: `s_longread` (D-F: the molecules behind the counts; digest); table `ts_unit_species`.
- Fig 4: A -> `s_copy_number_named_oaf`, `s_copy_number_onca` (every family locus), `s_family_dosage` (TSOL18 and TSOL16 as part of
  a family-wide collapse), `s_genome_collapse` (collapsed share, genome size); B-C -> `s_read_variants`; E -> `s_xsp_copy_number`;
  tables `ts_locus_copy_number`, `ts_variant_reads` (incl. TSA18), `ts_genotypes`.
- Fig 5: A -> `s_boundary`, `s_boundary_grid`, `s_embedding` (what the family is), `s_structure` (M. corti undecided),
  `s_stable_groups`; B -> `s_recall`; C -> `s_synteny_arrays`; then the family in context: `s_family_screen`,
  `s_adhesion_census`; tables `ts_membership` ... `ts_host_panel` in the same order.
- Fig 6: `s_other_gene_structures`; tables `ts_gene_models`, `ts_mixed_architecture`.
- Fig 7: `s_egg_calibration` (A), `s_rnaseq_qc` (C), `s_adhesion_expression`; tables `ts_egg_evidence`,
  `ts_adhesion_gene_expression`.
- Fig 8: `s_comparator_oaf_genes`, `s_comparator_onca_genes`; table `ts_comparator_calls`.
- Cited only by the text (Methods, Discussion): `ts_key_numbers`, `ts_claims`, `ts_methods`, numbered last.

## 5. Tables after the changes

Main: Table 1 `t_material`, Table 2 `t_copy_number` (adds the ruled joint estimate with supported sets, the 21-mer genome size,
OAF share >= 1.5 and junction rows; S-002, S-005, S-031), Table 3 `t_named_members` (Tsol15 and TsM_000334200 rows,
TSO45-3A/5A-type row, k-mer copies, corrected egg class of TSOL16A; S-006, S-032, S-035). Supplementary: 28 tables, keys and
numbers in the TSV; new are `ts_mixed_architecture` (old Fig S14B) and `ts_adhesion_gene_expression` (per-gene values of old
S20); the TSA18 negative result (S-053, R12) becomes a new part of `ts_variant_reads` (old Table S13: checked, neither S13 nor
S15 holds it). Old Table S25 (nomenclature) moves forward to Table S2 because Fig 1B cites the published sequences. Table work
is WP-TABLES (running); requests from the figure side are in `redesign/WP-TABLES_requests.md`.

## 6. Every old panel and where it goes

<!-- OLDNEW:BEGIN -->
| old figure | old panel | new location (key.panel) | new id |
|---|---|---|---|
| Fig1 | A | design.A (and graphical_abstract left half, redrawn) | Fig1, GraphicalAbstract |
| Fig1 | B | design.B | Fig1 |
| Fig1 | C (genomic libraries, bar column, assembly columns) | design.C (assembly columns replaced by two brackets; facts in t_material) | Fig1, Table1 |
| Fig1 | C (RNA-seq list) | design.C (squares per stage group) | Fig1 |
| Fig2 | A | s_boundary.A | FigS11 |
| Fig2 | B | family.B (compact) | Fig5 |
| Fig2 | C | family.A | Fig5 |
| Fig2 | D | family.C | Fig5 |
| Fig3 | A | locus.B | Fig2 |
| Fig3 | B | locus.C | Fig2 |
| Fig3 | C | locus.D | Fig2 |
| Fig3 | D | unit_species.B | Fig3 |
| Fig3 | E | unit_species.C | Fig3 |
| Fig4 | A | copy_number.A | Fig4 |
| Fig4 | B | s_family_dosage.A | FigS7 |
| Fig4 | C | copy_number.B | Fig4 |
| Fig4 | D | copy_number.C | Fig4 |
| Fig4 | E (planned, not drawn) | copy_number.E | Fig4 |
| Fig5 | A | gene_models.A | Fig6 |
| Fig5 | B | gene_models.B | Fig6 |
| Fig5 | C | gene_models.C | Fig6 |
| Fig6 | A (scatter) | stage_tsol.A | Fig7 |
| Fig6 | A (inset: spliced share) | stage_tsol.B | Fig7 |
| Fig6 | B | stage_tsol.C | Fig7 |
| Fig6 | C | stage_taeniids.A (per-type sums) + s_comparator_oaf_genes.A (per gene) | Fig8, FigS24 |
| FigS1 | A | s_embedding.A | FigS13 |
| FigS1 | B | s_boundary.C | FigS11 |
| FigS2 | A | s_boundary_grid.A | FigS12 |
| FigS2 | B | s_boundary.B | FigS11 |
| FigS3 | A | s_recall.A | FigS16 |
| FigS3 | B | s_recall.B | FigS16 |
| FigS3 | C | s_recall.C | FigS16 |
| FigS4 | A | s_structure.A | FigS14 |
| FigS4 | B | s_structure.B | FigS14 |
| FigS4 | C | s_structure.C | FigS14 |
| FigS5 | A (whole figure) | s_stable_groups.A (presence table form) | FigS15 |
| FigS6 | A | s_synteny_arrays.A | FigS17 |
| FigS6 | B | s_synteny_arrays.B | FigS17 |
| FigS6 | C | s_synteny_arrays.C | FigS17 |
| FigS6 | D | s_synteny_arrays.D | FigS17 |
| FigS6 | E | s_synteny_arrays.D | FigS17 |
| FigS6 | F | s_synteny_arrays.D | FigS17 |
| FigS6 | G | s_synteny_arrays.D | FigS17 |
| FigS7 | A (TSOL18 block) | locus.A | Fig2 |
| FigS7 | A (TSOL16 block) | s_contigs.A | FigS1 |
| FigS7 | A (Tso31/TSO45 block) | s_contigs.B | FigS1 |
| FigS8 | A | s_depth_other_loci.A | FigS2 |
| FigS8 | B | s_depth_other_loci.B | FigS2 |
| FigS9 | A (named and OAF-only loci) | s_copy_number_named_oaf.A | FigS5 |
| FigS9 | A (oncA-like loci) | s_copy_number_onca.A | FigS6 |
| FigS10 | A | s_library_gc.A | FigS3 |
| FigS10 | B | s_library_gc.B | FigS3 |
| FigS10 | C | s_library_gc.C | FigS3 |
| FigS10 | D | s_genome_collapse.A | FigS8 |
| FigS10 | E | s_genome_collapse.C | FigS8 |
| FigS10 | (k-mer spectrum, planned, not drawn) | s_genome_collapse.B | FigS8 |
| FigS11 | A | copy_number.D | Fig4 |
| FigS11 | B | s_read_variants.A | FigS9 |
| FigS11 | C | s_read_variants.B | FigS9 |
| FigS12 | A (T. solium rows) | locus.A (merged with the TSOL18 contig strip) | Fig2 |
| FigS12 | A (other species rows) | unit_species.A | Fig3 |
| FigS12 | B (read stack) | s_longread.A | FigS4 |
| FigS12 | B (units per read) | unit_species.D | Fig3 |
| FigS12 | B (reads typed to each J sequence) | unit_species.E | Fig3 |
| FigS12 | B (reads spanning in one alignment) | unit_species.F | Fig3 |
| FigS12 | C | s_longread.B | FigS4 |
| FigS13 | A (18K unit column) | s_xsp_copy_number.A and copy_number.E | Fig4, FigS10 |
| FigS13 | A (per-locus type columns) | s_xsp_copy_number.B | FigS10 |
| FigS14 | A | s_other_gene_structures.A | FigS20 |
| FigS14 | B | ts_mixed_architecture (supplementary table) | TableS22 |
| FigS15 | A | s_egg_calibration.A | FigS21 |
| FigS15 | B | s_egg_calibration.B | FigS21 |
| FigS15 | C | s_egg_calibration.C | FigS21 |
| FigS16 | A | s_rnaseq_qc.A | FigS22 |
| FigS16 | B | s_rnaseq_qc.B | FigS22 |
| FigS16 | C | s_rnaseq_qc.C | FigS22 |
| FigS16 | D | s_rnaseq_qc.D | FigS22 |
| FigS17 | A (OAF and mixed blocks) | s_comparator_oaf_genes.A | FigS24 |
| FigS17 | A (oncA-like blocks) | s_comparator_onca_genes.A | FigS25 |
| FigS18 | A (all blocks) | s_adhesion_census.A | FigS19 |
| FigS19 | A | s_family_screen.A | FigS18 |
| FigS19 | B | s_family_screen.B | FigS18 |
| FigS19 | C | s_family_screen.C | FigS18 |
| FigS20 | A-D (per-gene heat map) | s_adhesion_expression.A-C (family x stage medians) + ts_adhesion_gene_expression (per-gene values) | FigS23, TableS24 |
| GraphicalAbstract | - | graphical_abstract (redrawn) | GraphicalAbstract |
<!-- OLDNEW:END -->

## 7. Wording that must appear (rulings 10-13, consistency rules)

- R10, at every TSOL18 copy number (Fig 4A panel text and legend, Table 2, graphical abstract, Fig 7 legend where counts are sums
  over copies): "4-5 complete units per haploid genome by the joint estimate across five libraries (4.3, 3.6-5.2)" together with
  "the three Illumina libraries taken alone give 5-7 (4-7 without the GC-biased GA IIx library)". No integer anywhere; 4 and 5
  are not distinguished. Arrangement (Fig 2D, legend): units joined head to tail, not one array with one flank; "compatible; arm
  sizes and order not resolved".
- R11 at Fig 4E and `s_xsp_copy_number`: "the assembly's ten units in two arms are not supported by reads"; libraries per species
  stated as they are (T. saginata 2, T. asiatica 2, T. multiceps 1 short-read run plus three PacBio runs).
- R12 at Fig 4B-C and `s_read_variants`: "paralogous variants in the three T. solium genotypes where they are seen"; legend names
  the TSA18 negative result ({ref:ts_variant_reads}); "not seen in" with k/n; never "absent", "every isolate", "not alleles".
- R13 at `s_genome_collapse` and Table 2: 245-253 Mb (21-mer spectrum, complete Peruvian run) beside 190-236 Mb (depth) and
  122.4 Mb (assembled); no single "true" size.
- Consistency rules section 6 everywhere; CONTRIBUTING 4.5 and 7.4 forbidden words; numbers only from plotted data or key tables.
