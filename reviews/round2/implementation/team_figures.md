# Team figures: figure and table production (round 2) — final state, 2026-12-13

This report replaces the one of 2026-12-12 (which described the 26-figure set before the two reviews). Paths are
relative to the repository root. The reader's guide is `figures/README.md`; the build guide
`workflow/18_figures/README_build.md`.

## 1. What exists
- **Set**: 8 main figures, 25 supplementary figures, the graphical abstract, Tables 1–3 and Tables S1–S28. The binding
  map is `figures/FIGURE_SET_FINAL.tsv` (`.md`): a stable key per product and its current number; legends and tables
  cite by key (`{ref:key}`), so a renumbering is one edit.
- **Scripts**: one per product in `workflow/18_figures/` (`fig*.py`, `figS_*.py`, `tables/*.py`), all inputs through
  the registry `inputs.tsv` (`figio`), numbers through the key tables (`fs.numbers`), look and lint in `figstyle`
  (14 validator checks incl. a raster collision test; 280 tests).
- **Outputs**: `figures/final/<id>.pdf|.png|.svg|.tif` with `<id>_data.tsv` (plotted data) and `<id>.lint.json`;
  `figures/graphical_abstract/`; `figures/legends.md` (34 legends, each ≤ 300 words) from `figures/legends/<key>.md`;
  `tables/<id>.docx|.md|.tsv` (+ `.xlsx` above 60 rows), journal template in `tables/template/`.
- **Review tracking**: `figures/review/RESPONSE.tsv` — 160 issues of the art-editor and science reviews, all closed
  (143 fixed, 17 fixed differently with the reason; none deferred). Rulings 10–14 are applied (joint estimate always
  with the k-mer estimates; arrangement "compatible"; cross-species copy number with its caveat; paralogous variants
  only in the genotypes where seen; three genome-size figures side by side).

## 2. History of this day (short)
1. Revision in response to the two reviews: new order of 8 main figures, style amendments
   (`figures/STYLE_AMENDMENTS.md`), legends rewritten, tables on a journal template.
2. A declutter round (≤ 3 panels, about 40 words per figure) was started and **withdrawn** by the owner; everything
   was restored to the post-review set. Withdrawn scripts and legends are kept in
   `workflow/18_figures/retired/declutter_withdrawn/`; nothing scientific was lost.
3. Light pass on the eight main figures only: gutters of at least 8 mm between panels (main figures 150–205 mm high;
   limit 215 mm) and less text in the artwork (sentences moved to the legends, keys merged). No panel, track, library
   or data series was removed. Lint: gutter ≥ 8 mm is an error for main figures; panel count, word counts and
   annotation length are warnings.
4. Data handover (`results/integrated/FIGURE_INPUTS_HANDOVER.md`, freeze 2): one strict build of everything on the
   final inputs, then the fixes listed in `figures/README.md` section 7.

## 3. Status
Status of every product: `figures/README.md` section 8 (generated from `figures/BUILD_STATUS.tsv`).
- Figures: 33 of 33 FINAL, validator pass; graphical abstract FINAL.
- Tables: 29 of 31 FINAL. **Table S12** (genome-wide search) PENDING: its key table is locked until the locus layer
  (phase B) ends. **Table S1** (data sources) DRAFT: 387 records of the accession table have no citation (upstream).
- Inspected at final size after the last build: Fig 1–8 in full; Fig S22, S23; the changed parts of Fig 6C and
  Fig S23C. The plotted data of all other supplementary figures are byte-identical to the build before the handover.

## 4. Changed by the handover (numbers a writer may have seen before)
- Fig 6C key and legend: of the 42 OAF models 10 RNA-supported, 6 in part, 6 contradicted, 11 homology only, 4 single
  exon, 5 fragments (before: 11/10/6/11/4 with the fragments counted inside the fill classes).
- Fig S23C, Table S24: egg RNA evidence classes of the 42 OAF models on the selected models: 6 strong, 2 both
  libraries, 1 one library, 29 no spliced read, 4 single exon (before, on the WBPS19 introns: 4/1/3/28/6).
- Table 3: the column "egg class, WBPS19 annotation" is gone (superseded basis). Table S21: egg class on the selected
  model. Table S7 part E on the final loci. Table S28 part D (time and memory per stage) added.

## 5. Open points for the orchestrator
1. `check_outputs_consistency.py --strict` still reports six lines in the read-only planning files
   (`figures/plan/FIGURE_PLAN.md`, `figure_plan.tsv`, `consistency_rules.md`, `existing_figures_verdict.tsv`,
   `figures/style/existing_figures_critique.tsv`: a transcript name used as a gene label; one withdrawn flag name)
   and the regeneration stamp. The figure layer cannot edit these files.
2. The gutter rule is an error for main figures only; supplementary figures were not re-laid out (warning).
3. Table S23 (genome-wide egg evidence per WBPS19 gene) necessarily lists the family's genes with their class on the
   WBPS19 introns; its footnote sends the reader to the selected-model classes (Table 3, Fig 7A).
4. Table S6 part C marks the form-B-specific 25-mers of TSA18 "not seen" (0.00 copies) although 5 and 12 of the 701
   25-mers occur in at least one read; the cell shows both numbers. Wording to confirm against ruling 12.
5. After phase B: `cd workflow/18_figures && ./build_all.sh --only TableS12 && python -B status_table.py --write`.

## 6. Files for the manuscript
- Main figures: `figures/final/Fig1.pdf` … `Fig8.pdf` (also `.tif`, `.png`, `.svg`); supplementary:
  `figures/final/FigS1.pdf` … `FigS25.pdf`; graphical abstract: `figures/graphical_abstract/GraphicalAbstract.pdf`.
- Legends: `figures/legends.md`. Notes for the Methods that left the legends: `figures/legends/METHODS_NOTES.md`.
- Tables: `tables/Table1.docx` … `Table3.docx`, `tables/TableS2.docx` … `TableS28.docx` (large ones also `.xlsx`);
  drafts in `tables/draft/` (Table S1).
- Deviations from the plan and style guide: `figures/DEVIATIONS.md`; QA record: `figures/QA_LOG.md`.
