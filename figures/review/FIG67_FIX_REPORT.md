# Fig 6 (`gene_models`) and Fig 7 (`stage_tsol`) Declogging & Alignment Report

## 1. Summary of metrics (before vs after)

| Figure | Width × Height (before → after) | Counted words (before → after) | Max annotation words (before → after) | Panel gutter (before → after) | Panel letter x-edge (A / B / C) | Lint errors | Validator (`figstyle.validate`) |
|---|---|---|---|---|---|---|---|
| **Fig 6** (`gene_models`) | 170 × 195 mm → **170 × 215 mm** | 155 → **113** (−27%) | 7 → **7** | 8.8 mm → **9.1 mm** | 2.00 / 2.00 / 2.00 mm | **0** | **14/14 PASS** (incl. Ghostscript raster collisions clean) |
| **Fig 7** (`stage_tsol`) | 170 × 150 mm → **170 × 190 mm** | 86 → **50** (−42%) | 7 → **4** | 10.0 mm → **11.5 mm** | 2.01 / 2.00 / 2.00 mm | **0** | **14/14 PASS** (incl. Ghostscript raster collisions clean) |

All plotted values are unchanged:
- `Fig6_data.tsv` is frame-identical to the pre-edit build (`164 × 56`).
- `Fig7_data.tsv` is identical to the pre-edit build across all 61 original columns (`2,541` rows), with one added traceability column `short_id` mapping the 5-digit column labels of Panel C to their full `TsM_` identifiers.
- Note on manifest/derived updates during rebuild: `workflow/18_figures/figures.tsv` had only the `height_mm` fields of the `Fig6` (`195 → 215`) and `Fig7` (`150 → 190`) rows updated via targeted `sed -i` (per `FIGURE_CODER_GUIDE.md`) so `build_all.sh --only Fig6,Fig7` validates the new page heights; `build_all.sh --only Fig6,Fig7` also automatically refreshed the stale derived table `figures/derived/fig7_selected_model_counts.tsv` whose upstream `model_selection.tsv` was newer.
- Pre-edit backups saved to `workflow/18_figures/retired/before_fig67_fix/{fig6_gene_models.py,fig7_stage_tsol.py}`.

---

## 2. Fig 6 (`gene_models`) — what was clogged and what changed

### Panel A (*TSOL18* gene models, splice arcs, and 3′-end zoom)
- **What was clogged:** The 3′-end zoom sat directly beneath the main view with five verbose text labels stacked around its arcs (`curated, acceptor 2,951: 3,265`, `WBPS19, acceptor 2,956: 0`, `true stop`, `WBPS19: 4,010`, `no model: 440`); the key was squeezed at the right; the wide header `Introns with RNA-seq support` floated loosely over the model scores.
- **What changed:**
  - Separated the 3′-end zoom (`3′ zoom`) into its own clearly bounded sub-panel below the main view with a subtle shaded span across the model rows, a visible zoom bracket beneath `3.0 kb`, and thin connector lines to the zoom top rule.
  - Labelled every splice arc with its **number only** (`271`, `3,264`, `4,008`, `440`, `0`, `1` in main; `3,265`, `0`, `4,010`, `440` in zoom) and distinguished arc identity consistently across both main view and zoom by colour and line style (solid orange 1.0 pt = curated junction; solid ink 0.75 pt = WBPS19 junction; dash-dot grey 0.75 pt = no-model junction; dashed ink flat bracket = no spliced read), readable in both colour and greyscale.
  - Added the zoom's own x-axis with the two acceptor positions (`2,951`, `2,956`) as offset non-overlapping short tick labels alongside `3,000`, `3,050`, and `3,090 bp`, and shortened the CDS-end and UTR labels to `stop` and `3′-UTR`.
  - Aligned the `n = 2 / 6 / 6` library counts and `2/2`, `2/3`, `1/5` scores in one right-hand column under a short bold header `Supported introns`.
  - Placed one unified 6-entry Panel A key cleanly outside the drawing to the right of the zoom sub-panel.

### Panel B (split genes and transcript alignments)
- **What was clogged:** Four contig blocks were crammed into one row with colliding two-line bold headers; `TsM_000120000` (`contig_02710`) was drawn twice; explanatory sentences (`no spanning RNA-seq read` twice, `probable fragments of the same gene`) floated between rows; `TsM_000334200` was wedged into the left margin.
- **What changed:**
  - Laid out as two well-spaced examples on one shared bp scale, starting at the same track left edge (`39.5 mm`) as Panel A and Panel C:
    1. **Row 1:** the gene split across three contigs in transcript order (`TsM_000085200` on `contig_01079`, `No gene model` on `contig_08084`, `TsM_000120000 (Tsol15)` on `contig_02710`), **each drawn once**, with generous 13-mm gaps and `mRNA GU338867.1 (Tsol15)`, `EST GT892870.1`, and `EST GT892185.1` aligned cleanly underneath as tracks with dashed cross-contig links.
    2. **Row 2:** `TsM_000334200` (`contig_01878`) with its aligned `EST GT892284.1` underneath.
  - Replaced colliding bold two-line headers with short headers: bold gene name over regular grey contig name.
  - Removed floating explanatory phrases (`no spanning RNA-seq read`, `probable fragments of the same gene`) from the artwork (moved to the legend) and placed one compact horizontal key row (`selected model, nearest type 45W/Tso31`, `transcript alignment`, `cross-contig link`, `200 bp` scale bar) beneath Row 2.

### Panel C (evidence class of every family gene model and locus)
- **What was clogged:** A floating two-column count table (`all tiles` / `OAF models`) was typeset inside the plot area, where rotated `TSO45-1` crowded it, and the legend was split across two separate key regions.
- **What changed:**
  - Kept all 92 tiles across all four groups (`n = 39`, `n = 3`, `n = 15`, `n = 35`), with every strip starting at the shared left edge (`39.5 mm`) and every row label + `n` aligned at `2.0 mm`.
  - Removed the floating internal table completely so `TSO45-1` has clean clearance below row 3.
  - Folded the canonical OAF-model class counts directly into the key entries (`RNA-supported (10/42)`, `RNA-supported in part (6/42)`, `contradicted by RNA (6/42)`, `homology only (11/42)`, `single exon, not assessable (4/42)`, `probable fragment (5/42)`) — using `k/42` format required by `figstyle` wording rule `fraction_kn` — and merged all colour swatches and structural marks (`joined by transcript (5)`, `ends at contig edge (24)`) into **one compact 3 × 3 key** below the strips.

---

## 3. Fig 7 (`stage_tsol`) — what was clogged and what changed

### Panel A (egg library 1 vs 2, unique spliced fragments)
- **What was clogged:** Eight leader lines crossed each other and long multi-line labels (`TsM_000085200 and TsM_000120000 (one joined model)`) extended towards Panel B; several markers overlapped; A's nine-entry key and colour bar sat awkwardly under Panel B.
- **What changed:**
  - Enlarged the scatter axes (`42 × 42 mm → 48 × 45 mm`) and used equal-ink 3.5-pt markers to improve separation (notably between *TSOL18* coding and 3′-UTR marks).
  - Labelled only the five models carrying the panel's message with short names — named genes in italics (`*TSOL18*`, `*TSOL16A*`), the joined model as one short label (`*Tsol15* (joined)`), and the two remaining coding-strong models by their 5-digit core IDs matching Panel C (`…04067`, `…03342`) — routed cleanly on the right with **zero crossings** and zero text inside the plotting area.
  - Attached A's compact **6-entry key** (`18K type`, `16K type`, `45W/Tso31 type`, `lighter: nearest type`, `filled: coding, open: 3′-UTR` explaining filled/open once, `no spliced fragment (29)`) and vertical hexagon colour bar directly to the right of Panel A, with all six key labels aligned on one vertical column.

### Panel B (spliced share of exon fragments)
- **What was clogged:** Squeezed into a tiny `34 × 11 mm` strip above Panel A's key and colour bar.
- **What changed:**
  - Gave Panel B its own dedicated middle row below Panel A (`117.8 × 14.5 mm`), aligned on the exact same horizontal grid (`43.0–160.8 mm`) as Panel C's heatmap and the same `2.0 mm` left edge for its panel letter `B` and row labels (`egg, stool-derived`, `metacestode`).

### Panel C (spliced fragments per million across *T. solium* stage groups)
- **What was clogged:** 23 long `TsM_000…` column labels at 45° took 17 mm vertically; two-tier type brackets on top were cramped; stage row labels were right-aligned with no indent under study headers; the two-line bottom key was wordy.
- **What changed:**
  - Kept all 23 columns and all 9 stage rows across the 4 studies.
  - Labelled named genes by italic name (`*TSOL18*`, `*TSOL16A*`) and the 21 unnamed `TsM_00XXXXX00` models by their five distinguishing digits (`…07942` through `…11053`), cutting the 45° column-label height from 17 mm to ~10 mm; full identifiers are listed in `Table S21` (`{ref:ts_gene_models}`), `Table S23` (`{ref:ts_egg_evidence}`), and `Fig7_data.tsv`.
  - Replaced the cramped two-tier type brackets with **one clean coloured strip** directly above the top row and **one single-row horizontal type key** (`18K`, `16K`, `45W/Tso31`, `nearest type`, `unnamed`, `mixed`) aligned to the heatmap.
  - Left-aligned bold study headers at `2.0 mm` and indented all stage row labels cleanly by `3.5 mm` (`5.5 mm`, left-aligned).
  - Placed the vertical colour bar cleanly in the lower-left corner and shortened the bottom key to two 2-word symbol entries (`≥ 2 libraries`, `0 fragments`), moving the omitted-model counts (`15 zero-fragment, 4 single-exon`) to the legend.

---

## 4. Content moved to supplementary companions
- **Nothing scientific was removed or moved to a supplementary figure.**
- Minor textual items moved out of the figure artwork into the figure legends (where they already belong):
  - Fig 6B: the prose notes `"no spanning RNA-seq read"` and `"probable fragments of the same gene"`.
  - Fig 6C: the all-tiles breakdown column (`14, 14, 10, 38, 16`) is directly countable from the tiles and tabulated in `Table S21` (`{ref:ts_gene_models}`) and `Fig6_data.tsv`.
  - Fig 7A: the legend notes the small dark grey points (`other genes, strong class`), keeping A's key to 6 entries.
  - Fig 7C: the full `TsM_00XXXXX00` identifiers are mapped in `Table S21` (`{ref:ts_gene_models}`), `Table S23` (`{ref:ts_egg_evidence}`), and `Fig7_data.tsv` (`short_id` ↔ `gene_id`); the omitted counts (`15 zero-fragment, 4 single-exon`) move to the legend.

---

## 5. Proposed updated legends (≤ 120 words each; not written into `manuscript/`)

### Proposed Fig 6 legend (115 raw / 118 resolved words; 0 wording findings)
**Gene models of the FnIII-like oncosphere-antigen family: spliced-read support, split genes and evidence**

(A) *TSOL18* on contig_01408 of *Taenia solium*: curated model (filled) and WBPS19 and GenBank models (open) under stage-group splice arcs (style by model; dashed brackets, 0 reads; n, libraries; right, supported introns). Bottom, 3′-end zoom (pooled libraries) with intron-2 acceptors (2,951 and 2,956 bp), stop codon and 3′-UTR junctions. (B) Split gene across three contigs in transcript order with mRNA and EST tracks (dashed lines, cross-contig links; no spanning RNA-seq read) and TsM_000334200 with its EST on one bp scale. (C) Tiles by evidence class, fragment outline, transcript join and contig-edge mark; key counts are of 42 OAF models ({ref:s_other_gene_structures}, {ref:ts_gene_models}, {ref:ts_mixed_architecture}).

### Proposed Fig 7 legend (115 raw / 118 resolved words; 0 wording findings)
**Stage of transcription of the oncosphere-antigen family gene models in *Taenia solium***

(A) Unique spliced fragments in stool-derived egg libraries 1 and 2 (full depth). Hexagons and dark dots, other multi-exon genes; coloured marks, {num:oaf_members__tsol_wbps} OAF models on selected models (filled, coding; open, 3′-UTR; dashed lines, chosen k, {ref:s_egg_calibration}); *Tsol15* (joined) combines TsM_000085200 and TsM_000120000. (B) Spliced share of exon fragments per library and metacestode range. (C) Mean coding-intron spliced fragments per million mapped fragments per stage group (n, libraries; dot, ≥ 2 libraries; grey, 0; 15 zero-fragment and 4 single-exon models omitted); studies are not compared. Top strip, family type; unnamed columns show the five core digits of TsM_00XXXXX00 (full identifiers in {ref:ts_gene_models}, {ref:ts_egg_evidence}).

---

## 6. Build, lint, validator, and test results

- **Single-product rebuild:** `workflow/18_figures/build_all.sh --only Fig6,Fig7` → `Fig6 FINAL pass`, `Fig7 FINAL pass`, `BUILD OK` (exit 0).
- **Strict lint (`fs.save(..., strict=True)`):**
  - `Fig6`: `0` errors (`13` non-error budget warnings only; `gutter_mm = 9.1`, `words = 113`).
  - `Fig7`: `0` errors (`11` non-error budget warnings only; `gutter_mm = 11.5`, `words = 50`).
- **Validator (`python -m figstyle.validate`, 14 checks each):**
  - `Fig6`: 14/14 `PASS` (`lint`, `page-size`, `fonts`, `font-sizes`, `raster`, `alpha`, `tiff`, `file-size`, `names`, `wording`, `numbers`, `data-table`, `min-font`, `collisions: raster test clean`).
  - `Fig7`: 14/14 `PASS` (`lint`, `page-size`, `fonts`, `font-sizes`, `raster`, `alpha`, `tiff`, `file-size`, `names`, `wording`, `numbers`, `data-table`, `min-font`, `collisions: raster test clean`).
- **Module test suite (`pytest -q -p no:cacheprovider tests/`):** **280 passed in 37.36 s**.

---

## 7. Anything not fixed / caveats
- In Fig 6C's key, class counts are formatted as `k/42` (e.g., `RNA-supported (10/42)`) rather than `10 of 42` because `figstyle/data/forbidden_words.tsv` (`fraction_kn`, rule A-012) enforces `k/n` without spaces as a strict lint error.
- `figures/legends/gene_models.md` and `figures/legends/stage_tsol.md` were not edited per instructions; the proposed ≤ 120-word legends above are ready to copy in once approved.
- `figures/final/validate_report.tsv` exited 1 across the whole `figures/final/` directory solely due to unrelated products outside our scope; all 14 checks for both `Fig6` and `Fig7` passed.
