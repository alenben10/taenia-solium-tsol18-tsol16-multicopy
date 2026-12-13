# Fig 2 and Fig 3 Alignment & Readability Fix Report

Date: 2026-12-13  
Products rebuilt: **Fig2** (`locus`, `workflow/18_figures/fig2_tsol18_locus.py`) and **Fig3** (`unit_species`, `workflow/18_figures/fig3_18k_unit_species.py`)  
Backups of original scripts: `workflow/18_figures/retired/before_fig23_fix/`

---

## 1. Before / after summary

| Figure | Key | Script | Size before | Size after | Final panel letters | Status |
|---|---|---|---|---|---|---|
| **Fig 2** | `locus` | `workflow/18_figures/fig2_tsol18_locus.py` | 170 × 185 mm | **170 × 210 mm** | **A, B, C, D** (unchanged) | **FINAL**, 14/14 validator checks PASS |
| **Fig 3** | `unit_species` | `workflow/18_figures/fig3_18k_unit_species.py` | 170 × 185 mm | **170 × 190 mm** | **A, B, C, D, E, F** (unchanged) | **FINAL**, 14/14 validator checks PASS |

Note: `height_mm` for the `Fig2` (`185 -> 210`) and `Fig3` (`185 -> 190`) rows in `workflow/18_figures/figures.tsv` was updated so that `figstyle.validate` (`page-size`) verifies the new heights cleanly. No `figstyle/` code, no other figure scripts, and no data/derived tables were edited. All plotted inputs and numerical values are unchanged (`Fig2_data.tsv` is byte-identical to the prior build).

---

## 2. Fig 2 (`locus`) — what was wrong and what changed

### Problems before
- **Panel C spacing and panel letter**: Panel C's letter `C` and heading sat directly on Panel B's x-axis tick line (`0  5  10  15 kb`) because the 9.6 mm axes gap did not leave room for Panel B's x-tick labels plus Panel C's heading and letter.
- **Panel C library label**: `"Peruvian genotype 1 / HiSeq paired-end"` floated on the far right above the contig-end labels instead of belonging to Panel C's title line.
- **Panel C arcs, stubs, and labels**: The unit-to-flank line (`5.36 kb`) and the `9.235 kb` unassembled stub dropped straight across the inverted arcs (`INV_5061`, `INV_4610`), and the eight value labels were scattered at uneven heights near lines and each other.
- **Panel D alignment**: The row labels `"compatible"` and `"excluded by\nread linkage"` were right-aligned (`ha="right"`) against the schematics, indenting `"compatible"` relative to `"excluded by\nread linkage"` and leaving them misaligned with the left column of panel letters `A–D`.

### Changes made
- **Panel B -> C gutter & letter alignment**: Increased the gap between Panel B's `genes` spine and Panel C's axes to 17.5 mm (leaving ≥ 8.5 mm of clear whitespace below Panel B's `0  5  10  15 kb` tick labels, matching the ~9 mm gutters between A–B and C–D). Aligned `C` on the exact same vertical left line (`x_left`) as `A`, `B`, `D` and on the exact same baseline as Panel C's heading. Also fixed the `"flank:"` -> `"flank,"` string mismatch in `lift_bracket_label`.
- **Numerical x-axis verification (Panel B vs Panel C)**: Added explicit runtime assertions verifying that `jax` and Panel B (`axes_bc[0]` and `genes`) share identical `x0`, `width`, `xlim`, and data-to-pixel coordinates at `5.363 kb` and `18.098 kb` (`< 1e-6 px`). Added a thin contig reference line across `0–18.1 kb` with unlabelled ticks matching Panel B's `0, 5, 10, 15 kb` ticks.
- **Panel C title line**: Left-aligned **Junction copies per haploid genome (95% interval)** followed on the same line by `— Peruvian genotype 1, HiSeq paired-end` (`N700`, matching Panel A's heading style).
- **Panel C arcs, stubs, and labels (zero line crossings)**: Separated internal arcs and point/exit junctions cleanly across the contig reference line:
  - *Below the contig line*: the three internal arcs (`HT` at 5.5 mm depth, `INV_5061` at 5.5 mm depth, `INV_4610` at 14.5 mm depth), each value centred directly under its apex on two aligned baselines.
  - *Above the contig line*: vertical stubs for `EF` (unit-to-flank, 4.3 mm), `SPACER_9235` (unassembled, 8.8 mm), `SPACER_10859` (unassembled, 4.3 mm), and `END_05397`/`END_05389` (to another contig, 8.8 mm at 18.098 kb with paired labels left-aligned in the right margin matching Panel B's library labels), aligned on two clean upper baselines with zero crossings and zero collisions.
  - Kept all five junction classes, their line styles, the 5-entry `JUNCTION` key, and all eight values.
- **Panel D**: Left-aligned `"compatible"` and `"excluded by\nread linkage"` exactly at `x_left` (matching `A–D`), placed both schematic rows starting at the exact same `x = 0` coordinate (verified numerically in the script), and verified clearance above Panel D's key.

---

## 3. Fig 3 (`unit_species`) — what was wrong and what changed

### Problems before
- **Duplicated LG5 array & misaligned scales**: The *T. multiceps* LG5 array was drawn twice (once in Panel A and again in Panel C) at different horizontal scales and positions, and neither was visually tied to a single shared Mb axis with Panel B.
- **Panel A clutter**: Five rows mixed the 111-kb LG5 array with 18–54 kb scaffolds, compressing every non-array row; Panel A used 8 glyph/state types with a bulky 3-row, 7-entry key.
- **Panel B dot plot clutter**: Text labels (`unit 5,363 against 5,366 bp...`, `flank, inverted`, `flank`, `arm 2 as assembled`) sat inside the plotting area crowding the diagonals, and the *T. solium* y-axis carried an unexplained solid grey bar.
- **Panel C readability & duplication**: Junction read counts were a row of 19 tightly packed floating integers linked by thin slanted hairlines, followed by two text rows (`long reads per J sequence`, `short-read 25-mers, copies`) that largely duplicated Panel E.

### Changes made
- **Final panel lettering**: Kept **A–F** unchanged for clean manuscript continuity:
  - **A**: Species comparison (all rows on one common kb scale, left-aligned; *T. multiceps* LG5 cross-referenced to B).
  - **B**: Shared-axis block (18.15–18.27 Mb on *T. multiceps* LG5) — top track = assembled *T. multiceps* LG5 array drawn once; middle track = equal-scale dot plot of *T. solium* `contig_01408` vs LG5.
  - **C**: Bottom track of the same shared-axis block — PacBio long reads spanning each assembled junction (lollipops on a quantitative y-axis; zero as open circles) over the single shared `Position on T. multiceps LG5 (Mb)` x-axis.
  - **D, E, F**: Retained in the aligned bottom row; the two short-read 25-mer copy counts of the inner J sequences (`0.00` and `1.03`), which were not previously in Panel E, are kept as a compact annotation directly beneath Panel E's x-axis (and retained in `Fig3_data.tsv`).
- **Panel A redesign**:
  - Removed the duplicate LG5 array drawing and replaced row 4 with a clean cross-reference (`assembled array — see B`).
  - All drawn species rows (`T. solium` WBPS19 in bold italic, `T. saginata`, `T. asiatica`, `T. multiceps` other unit copies) now share ONE expanded kb scale (~56 kb across 123 mm, >2× larger than before) with a `10 kb` scale bar, identical left anchoring (`x = 0`, aligned with B/C), and uniform 5.6 mm row pitch.
  - Simplified to four glyph types (unit [complete grey / partial white], flank homologue [hatched], J segment [dotted], 18K-type gene model [orange]) with a compact 2-row, 5-entry key (`ncol=3`) below Panel A.
- **Shared-axis block (Panels B and C)**:
  - Verified numerically that `ax_arr`, `ax_b`, and `ax_c` share identical `x0`, `width`, `xlim`, and pixel x-coordinates at `30 kb` and `80 kb` (`< 1e-6 px`).
  - Top track (`ax_arr`, subpanelled with `ax_b` under letter **B**): draws the assembled LG5 array once with single-baseline labels (`flank homologue`, `direct units`, `flank homologue`, `arm 2 as assembled`), `//` scaffold gaps, and vertical gap guide lines running continuously through all three tracks.
  - Middle track (`ax_b`, equal scale `1.0250 mm/kb` on x and y): removed the redundant x-strip and replaced the unexplained y-axis grey bar with an explicit vertical mini-schematic of *T. solium* `contig_01408` labelled `unit` (grey + orange *TSOL18* exons) and `flank` (hatched). Moved `unit 5,363 against 5,366 bp, 88% identity` and `solid: direct, dashed: inverted` into the top margin completely outside the plotting area; zero text touches or crosses any diagonal.
  - Bottom track (`ax_c`, letter **C**, marked `fs.small_panel(ax_c, shares_axis_with=ax_arr)`): plots all 19 junction read counts (MAPQ ≥ 20) as crisp lollipops directly beneath each junction (`Long reads / per junction`, y-axis `0, 40, 80`) with the four zero-read arm-2 junctions drawn as open circles on the baseline (`y = 0`), sharing the single `Position on T. multiceps LG5 (Mb)` x-axis at the bottom. Dropped the two duplicate text rows.

---

## 4. Verification: build, lint, validator, legends, and tests

- **Build command**: `./workflow/18_figures/build_all.sh --only Fig2,Fig3` -> **`BUILD OK`** (`Fig2 FINAL pass`, `Fig3 FINAL pass`).
- **Strict lint (`figstyle.save(..., strict=True)`)**:
  - `Fig2`: **0 errors** (11 budget/area warnings; `gutter_mm = 8.9`).
  - `Fig3`: **0 errors** (7 budget/data-wording warnings; `gutter_mm = 8.1`; 0 `15 budget-key` warnings; 0 `15 budget-numbers` warnings on Panel C).
- **Validator (`figstyle.validate`, 14 checks)**:
  - `Fig2`: **14/14 PASS** (`lint`, `page-size 170.0 x 210.0 mm`, `fonts`, `font-sizes [8.0, 12.0]`, `raster`, `alpha`, `tiff`, `file-size`, `names`, `wording`, `numbers`, `data-table`, `min-font 8 pt`, `collisions: raster test clean`).
  - `Fig3`: **14/14 PASS** (`lint`, `page-size 170.0 x 190.0 mm`, `fonts`, `font-sizes [8.0, 12.0]`, `raster`, `alpha`, `tiff`, `file-size`, `names`, `wording`, `numbers`, `data-table`, `min-font 8 pt`, `collisions: raster test clean`).
- **Legends**:
  - Module legend sources updated (`figures/legends/locus.md`, `figures/legends/unit_species.md`) -> `build_legends.py` assembled all 34 legends with **0 errors**.
  - Manuscript legends updated in `manuscript/sections/05_main_figure_legends.md` (ONLY the `Fig 2` and `Fig 3` entries; Fig 2 = 99 body / 116 total words, Fig 3 = 105 body / 121 total words).
- **Unit & infrastructure tests**: `pytest -q tests/` -> **280 passed** (0 failed).
- **Visual inspection**: Both `figures/final/Fig2.png` and `figures/final/Fig3.png` plus their greyscale previews (`figures/final/previews/Fig2.grey.png`, `Fig3.grey.png`) were visually inspected at final print size across multiple iterations; all alignment, spacing, and readability issues are resolved.

## 5. Outstanding items
None — every requested layout, alignment, readability, legend, lint, validator, and test requirement is complete and verified.
