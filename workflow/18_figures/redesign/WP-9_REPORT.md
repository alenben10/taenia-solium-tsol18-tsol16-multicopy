# WP-9 report: stage figures (Fig 7 stage_tsol, Fig 8 stage_taeniids, FigS21-S25)

2026-12-13. All seven products render FINAL in strict mode; strict lint 0 errors; `figstyle.validate figures/final`
PASS on every check (14/14) for all seven ids.

## 1. Products
| id | key | size (mm) | script | status |
|---|---|---|---|---|
| Fig7 | stage_tsol | 170 x 180 (budget 125) | fig7_stage_tsol.py + derive/fig7_selected_model_counts.py | FINAL |
| Fig8 | stage_taeniids | 170 x 110 (budget 85) | fig8_stage_taeniids.py + derive/fig8_type_sums.py | FINAL |
| FigS21 | s_egg_calibration | 170 x 115 | figS_egg_calibration.py | FINAL |
| FigS22 | s_rnaseq_qc | 170 x 190 | figS_rnaseq_qc.py | FINAL |
| FigS23 | s_adhesion_expression | 170 x 185 (budget 200) | figS_adhesion_expression.py | FINAL (adhesome master re-run 08:37) |
| FigS24 | s_comparator_oaf_genes | 170 x 175 (budget 150) | figS_comparator_oaf_genes.py | FINAL |
| FigS25 | s_comparator_onca_genes | 170 x 140 (budget 120) | figS_comparator_onca_genes.py | FINAL |

Shared helpers: `stage_draw.py` (genus rule, type order, bracket heads that never touch, mm layout, hand-set keys,
comparator blocks). Retired to `retired/`: fig6_stage.py, figS15_egg_evidence_calibration.py, figS16_rnaseq_qc.py,
figS17_comparator_stage_all_classes.py, figS20_adhesion_expression.py. Manifest rows FigS15 and FigS17 that still
pointed at my old scripts were deleted (Fig6, FigS16, FigS20 rows already belonged to other packages: untouched);
old exports final/FigS15.* and draft/FigS17.* (+ previews) moved to `figures/superseded/20261213T_WP9_retire/`; old
legend fragments to `figures/legends/retired/` (Fig6_stage, FigS15_egg_calibration, FigS16_rnaseq_qc,
FigS17_comparator_stage, FigS20_adhesion_expression).

## 2. Registry
New rows: `egg_splice_selected_models_classes`, `egg_splice_selected_models_introns` (module 06, step 31, the S-006
recount), `xsp_definitions` (module 13), derived `fig7_selected_model_counts`, `fig8_type_sums`. Family counts asserted
against the frozen membership (freeze2): 42 OAF models of T. solium; comparator classes = `xsp_family_calls.n_members`
= frozen membership; drawn genes = `n_in_tpm_matrix`. No input is stale now. Inputs re-written while I worked
(re-derived and re-checked each time): model_selection / model_intron_evidence (07:08, 08:36), module-06 selected-model
tables and egg tables (08:17, 08:39-08:40), module-13 stage tables (08:19, byte-identical), adhesome master + key numbers (08:37). No longer used:
`intron_support_by_stage` / `_by_library` (stale, pre-freeze 2) - replaced by per-library lookups in
`junctions_genomewide` (fresh) of the module-06 selected-model junctions, asserted equal to module 06's stage-group
sums and egg counts and to `model_intron_evidence`.

## 3. HANDOVER spots
- `fig7_stage_tsol.py:data_a` - `# HANDOVER: splice counts on the selected models` (module-06
  r2_egg_splice_selected_models_classes until canonical keys exist; r2_egg_splice_key_numbers.tsv is not a registered
  numbers table).

## 4. Disagreements with tables
- ts_adhesion_gene_expression: medians recomputed from the table file (draft) equal the figure's (0 disagreements).
- Fig 7A (selected models) vs the egg classes on the genome-wide WBPS19 scale (ts_egg_evidence, Table 3, FigS23 C):
  on the selected models 6 OAF units (5 marks) are 'spliced, both libraries, strong' and TSOL16A is 'spliced, both
  libraries'; on the WBPS19 scale 4 and 'spliced, one library'. Table 3's TSOL16A egg class must follow S-006
  (WP-TABLES). FigS23 C deliberately uses the genome-wide scale (one scale across families; stated in its legend).

## 5. Messages checked against the drawn data
- Fig 7 (TSV message holds). Proposed: "TSOL18 is transcribed in eggs (1,200 and 2,334 unique spliced fragments on the
  coding introns of the selected model); TSOL16A has spliced fragments in eggs on its 3'-UTR intron (2 and 183); other
  family models (TsM_001169900, TsM_001033600, TsM_000833000) are spliced in cysticerci."
- Fig 8 (pattern holds, wording not): every row - each named type and the three pooled rows - has its largest sum in an
  oncosphere library in all three species, but 'n = 1 per stage' is false for E. multilocularis non-activated
  oncospheres (n = 2). Proposed: "In the stage libraries of three other taeniids (one library per stage, two for
  E. multilocularis non-activated oncospheres), the TPM summed over each type of OAF gene model is highest in an
  oncosphere library; descriptive, no test."

## 6. Design decisions (also in figures/DEVIATIONS.md)
- Fig 7 at 180 mm: stage labels are word-exact (up to 52 mm) and need study brackets at the left: 74 mm remain for
  columns = 12 models at the 5.1-mm head pitch; the 23 models with a spliced fragment form two blocks (each with type
  strip, bracket heads, 45-degree names). Within 125 mm C could not be drawn honestly; nothing moved to the supplement.
- Fig 7C measure: mean over libraries of fragments per million mapped fragments (mapped depth at the 10M-pair cap is
  1.7-1.9 M for egg vs about 9.5 M for cysticercus libraries); eggs at full depth as in A.
- Fig 7A: OAF models drawn at their coding-intron counts (filled) with the 3'-UTR introns as an open mark on a line;
  TsM_000085200 / TsM_000120000 share one joined transcript (identical counts, asserted) -> one mark, both names;
  29 models without a fragment as one square at (0, 0), 4 single-exon models counted only.
- Fig 8: row 'mixed' added (8 rows) so that every OAF model is in a sum; egg-containing and low-mapping libraries
  marked; split/disrupted k/n per row (flag exists for T. multiceps only).
- FigS24/S25: T. multiceps 2.2-mm columns in two rows; Echinococcus 4-mm columns (heads fit); no panel letter (one
  panel).
- figstyle/rules.py additive edit: registered adhesion-family names may open a row label with a capital (C-type,
  Ig-superfamily); `pytest tests/test_figstyle.py`: 210 passed.

## 7. Recheck crops
`figures/review/recheck/`: Fig7_A-049, Fig7_A-050, Fig7_S-006, Fig7_S-026, Fig7_A-051, Fig7_A-053, Fig8_S-028,
FigS24_A-047, FigS24_A-052, FigS25_A-090, FigS21_A-085, FigS21_A-087, FigS22_A-088, FigS22_A-089, FigS23_A-095.

## 8. Not satisfied
- Fig 7A: the five low marks (0-4 fragments) need long hairline leaders across the density to the label column (no
  crossings, but long); Fig 7C: most cells are 'not detected' rings - honest, visually busy.
- Fig 7 / Fig 8 / S24 / S25 exceed their budgets (main figures within 180 mm); lead to approve.
- Fig 7 legend 268 words (target 250) - WP-LEGENDS to tighten.
- FigS23 C uses the WBPS19 egg scale while Fig 7A uses the selected models (stated; Table 3 follow-up with WP-TABLES).
