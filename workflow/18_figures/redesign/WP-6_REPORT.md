# WP-6 report — Fig 5 `family` and its supplements (boundary, grid, embedding, structure, recall)

2026-12-13. All six products render FINAL in strict mode (freeze2 = final freeze; every input fresh) and pass
`figstyle.validate` (14/14 checks each). Strict lint: 0 errors, 0 warnings for every product.

| id | key | script | size (mm) | status |
|---|---|---|---|---|
| Fig5 | family | fig5_family.py | 170 x 180 | FINAL |
| FigS11 | s_boundary | figS_boundary.py | 170 x 170 | FINAL |
| FigS12 | s_boundary_grid | figS_boundary_grid.py | 170 x 165 | FINAL |
| FigS13 | s_embedding | figS_embedding.py | 170 x 125 | FINAL |
| FigS14 | s_structure | figS_structure.py | 170 x 140 | FINAL |
| FigS16 | s_recall | figS_recall.py | 170 x 210 | FINAL |

Retired to `retired/`: fig2_family.py, figS1_unit_embedding.py, figS2_boundary_band.py, figS3_recall.py,
figS4_structure_test.py. Manifest: removed rows Fig5 (fig5_gene_models.py), FigS14 (figS14_other_gene_structures.py),
FigS16 (figS16_rnaseq_qc.py) — old products whose new ids are owned elsewhere; this package owns the ids now —
and FigS3 (figS3_recall.py, mine); appended Fig5, FigS11–FigS14, FigS16. `figio.supersede` before the first render
(build id 20261213T_WP6_retire): draft Fig5/FigS14 (old gene-model figures), final FigS16 (old RNA-seq QC), final FigS3
(old recall). Old legend fragments Fig2, FigS1–FigS4 moved to `figures/legends/retired/`; new fragments
`figures/legends/{family,s_boundary,s_boundary_grid,s_embedding,s_structure,s_recall}.md`.

Registry rows added (inputs.tsv): `xsp_family_dosage`, `family_dosage_kmer_all_species` (read-based; report gate
`reads_locus` called), `boundary_node_minimax`, `fn3_unit_clusters`.

## Data and asserts
- Fig5 A counts are read from the frozen membership (freeze2) and asserted equal to the VERSION record, to
  `named_type_counts` (genes per type) and to the rendered `ts_complement` (18 gene-set rows; the table is in
  `tables/draft/` because its own inputs are pre-freeze). `oaf_members__tsol_wbps` = 42 asserted.
- Fig5 B held-out specificity (0/2,509 at most 0.12%; 0/1,537 at most 0.19%; 0/1,265 at most 0.24%) from
  `heldout_specificity`, asserted equal to the rendered `ts_boundary` (tables/TableS10.tsv).
- FigS11 A: the component is drawn at every join level (steps) from one table (`node_minimax.tsv`); it reproduces the
  module-10 threshold series exactly at 20–50 bits (asserted); the review's grid points 28, 29, 29.6, 29.8, 30, 31,
  31.8, 32 bits are read off it into the plotted data. The non-taeniid line leaves at 31.8 bits with the bridging unit
  and at 29.6/29.8 bits without it: the edge is the band, not a cliff. Above 55 bits the multi-source minimax is not
  exact (prototypes in several components): the panel ends at 55 bits; joins above it are in C.
- No disagreement with any table.

## HANDOVER spots
- fig5_family.py:data_a `# HANDOVER: freeze-2 counts` (counts read from the membership; asserts as above).
- fig5_family.py:data_dosage `# HANDOVER: OAF dosage ratio keys` (until the canonical keys exist: 25-mer span dosage
  of `r2_family_dosage_kmer_all_species.tsv`, comparator rows asserted equal to `r2_xsp_family_dosage.tsv`).
  NOTE: the brief named `family_dosage_classes` for T. solium; that table is the CDS-depth estimator (3.1–3.7 in the
  Illumina libraries) and the read team marks it "a different estimator". The figure uses the same estimator for all
  four species: T. solium 3.6–3.8 (Peruvian paired-end and mate-pair; GA IIx run fails QC), T. saginata 1.6–1.7,
  T. asiatica 2.1–2.2, T. multiceps 1.1 — the numbers of the science review and of the team report (result 8).
- fig5_family.py:data_b `# HANDOVER: held-out specificity key`.

## Corrected one-sentence messages
- family: "FnIII-like oncosphere-antigen family gene models are found in every taeniid gene set and are not detected
  in 12 other species (ten flatworms and the two hosts), within a stated detection limit (recall below about 30% at
  the Taeniidae–Hymenolepididae split; no held-out unit called); the bracketed Hymenolepis microstoma intervals at the
  three array positions hold no candidate." (adds the 12/limit wording; T. hydatigena and T. pisiformis are
  genome-only, Mesocestoides corti undecided.)
- s_boundary: "The family's edge is a 28–32-bit band: the non-taeniid units leave the prototypes' component at 31.8
  bits through one bridging unit and at 29.6–29.8 bits without it; join levels between named types lie at 55–80 bits."
- s_boundary_grid, s_embedding, s_structure, s_recall: as in the map.

## Deviations (also figures/DEVIATIONS.md)
Fig5 180 mm (175 does not hold rows >= 3.8 mm, two keys, two note lines and C at 8 pt); FigS11 170 mm and FigS16 210
mm (supplement limit 215); FigS11 A data from the per-unit join-level table (no grid table existed); dosage
estimator; Fig5 C evidence as a row under the heads, not a right-hand column; five colour blocks over the seven type
columns (OAF, unnamed keeps its blue block: it keys C); FigS16 B rate-basis labels as texts (gene/protein lint false
positive on "EG95 type, within *Echinococcus*" next to "EG95 type, across genera"; LEAD_RULINGS 11).

## Runtime additions (no figstyle file edited)
Custom key handles registered at run time in `figstyle.marks.HANDLER_MAP` from the scripts: a printed "0" (not
detected), bars as drawn (family loci, anchor genes) and numbered join levels. They are drawn by matplotlib handlers;
the key-handles lint does not check non-Line2D/Rectangle handles (the bar handler returns a Rectangle of a drawn
colour, which it checks).

## Not satisfied with
- Fig5 is 5 mm over its budget; the strip key (groups) sits in the right column under B's held-out lines, titled
  'Genome search; species-group strip' — right of A but below B.
- Fig5 C: the 18K-type locus abuts a blue locus; the direct label makes it findable, but the box itself is narrow.
- Fig5 A: Taenia and other Taeniidae share ink in the group strip (registry); one key entry for both, runs separated.
- FigS14: groups of 36–43 points spread rank-ordered (module rule) look like diagonal streaks.
- FigS16 grew to 210 mm.
