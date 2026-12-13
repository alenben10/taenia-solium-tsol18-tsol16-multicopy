# WP-3: Fig 3 `unit_species` (the 18K unit across species) and its supplement `s_longread`

Read first: `CONTRIBUTING.md` section 7, `FIGURE_CODER_GUIDE.md`, `figstyle/API.md`, `figures/STYLE_AMENDMENTS.md`,
`figures/FIGURE_SET_FINAL.md` (Fig 3 budget) and TSV rows, `redesign/PLAN_NOTES.md`, `team_reads_locus.md` results 7-8 and
section 4 "Cross-species", `results/read_based/r2_xspecies_reconcile_thyd_headlines.md` (the 20:54 reconciliation: the
T. saginata flank is colinear, the second T. multiceps arm is not supported by reads), STYLE_GUIDE 7.6.

## (a) Products
| new id | key | size (mm) | scale | script |
|---|---|---|---|---|
| Fig3 | `unit_species` | 170 x 172 | FAMILY | `fig3_18k_unit_species.py` (new) |
| FigS4 | `s_longread` | 170 x 175 | FAMILY | `figS_longread.py` (new) |

Fig 3 budget: A 38 (5 rows x 6 + key 8); B dot plot 46 (data 40 x 40) and C array row 30 sharing the T. multiceps LG5 x axis;
row D-F 48 (D data 35 x 35 + axis 10 + head 3; E 4 rows; F 9 rows x 3.8); gaps 10. <= 180 mm.

## (b) Panels
**A (old S12A without the T. solium assembly rows, which go to Fig 2A; A-079).** One row each: T. solium WBPS19 (reference, bold
italic), T. saginata (one scaffold), T. asiatica (four scaffolds), T. multiceps LG5 (the To18 array as assembled, arm 2 drawn
light grey "assembled, not supported by reads"), T. multiceps other unit copies. One-line row labels (species + qualifier) or
7.5-mm pitch. Encoding of old S12A (unit with orientation, partial unit, flank homologue, J segment, 18K-type gene model, scaffold
gap, contig end); key under the panel. "Assembled loci, not copy numbers."
**B (old 3D; A-035, S-041).** Dot plot of contig_01408 (y) against T. multiceps LG5 18.15-18.27 Mb (x), equal scales, forward ink,
reverse n500 dashed (dotplot primitive); feature strips 0.8 mm outside the axes (unit and flank n300, gene FAMILY colour); print
inside the panel the unit lengths (5,363 against 5,366 bp) and the identity over the full length (88 %), from the plotted data.
Gaps labelled "gap". B has its own x tick labels or shares C's axis with the tick labels under C only if B and C are one panel
column without a letter between them (they are two letters: give B its own labels).
**C (old 3E; A-033).** The array as assembled with reads per junction (MAPQ >= 20 values; the any-MAPQ values only in the data
table) and reads per J sequence: under the J segment two numbers with short tags ("arm-2 sequence", "sequence assembled here")
instead of the typed sentence. Arm 2 light grey and labelled "arm 2 as assembled, not supported by reads". Same x axis as B.
**D, E, F (old S12B mini-plots; A-078).** D: reads by number of units on one read (unit hits filled, longest head-to-tail run
open), x-y with data area >= 35 x 35 mm. E: reads typed to each J sequence (outer J; inner J, sequence assembled after arm 1;
inner J, sequence assembled at arm 2; not decided), lollipops with values. F: reads spanning in one alignment (nine classes),
lollipops with values, rows >= 3.8 mm. Each has its own letter, 2-mm right margin, heads that name only.
**FigS4 `s_longread` (old S12B read stack + old S12C).** A: segments of the 30 most informative molecules and one read per
array-end class (as old S12B left), x in kb on the read, key below; B: in-silico single-cutter digest of the unit (old S12C), key
by direct labels. Height budget A 110, B 55, gaps 10.

## (c) Start from / retire
`fig3_tsol18_locus.py` (`load_panel_e`, `_window`, `_mb_ticks`, `panel_d`, `_arrow_e`, `_row_tr`, `_spread`, `panel_e`; WP-2 moves
the file to `retired/`, read it there); `figS12_18k_unit_species.py` (`_kind`, `elements_a`, `check_against_figure_data`, `data_a`,
`_arrow`, `draw_a`, `key_a`, `data_b_reads`, `data_b_counts`, `draw_b_reads`, `draw_b_units`, `draw_b_list`, `key_b`, `data_c`,
`enzyme_label`, `draw_c`, `key_c`). You retire `figS12_18k_unit_species.py` (WP-2 reads `elements_a`/`draw_a` from `retired/`).
Manifest: replace rows `Fig3` and `FigS4` (the owner of a new id replaces the row with that id); `figio.supersede("Fig3")`,
`figio.supersede("FigS4")` before the first render.

## (d) Registry inputs
Existing: `xsp18k_unit_hits`, `xsp18k_unit_summary`, `xsp18k_architecture`, `xsp18k_locus_figure_data`, `xsp18k_dotplot`,
`xsp18k_tmul_units`, `xsp18k_breakpoints`, `tmul_array_reconciliation` (20:53, the current one), `tmul_array_longreads`,
`tmul_pacbio_units_per_read`, `tmul_pacbio_gap_edges`, `key_numbers_tmul_pacbio`, `tsol18_insilico_digest`, `xsp_reconcile_headlines`,
`family_loci_membership`. Superseded rows (do not read): `tmul_longread_headlines`, `xsp_copy_number_verdict`. New row to append:
`tmul_spacer_copies` -> `results/read_based/r2_tmul_spacer_copies.tsv` (only if you print spacer values). Read-based:
`figio.require_report("reads_locus")`.

## (e) Review issues of this package
<!-- ISSUES:BEGIN -->
- **A-033** (should; old Fig3 E -> Fig3.C [unit_species]; crop: none)
  - Problem (reviewer): A two-line result sentence inside the panel ('55 reads carry the J sequence assembled at arm 2; 0 carry the one assembled here'), 17 words.
  - Fix (reviewer): Two numbers under the J segment like the junction counts ('55' with the tag 'arm-2 sequence', '0' with 'sequence assembled here'), sentence to the legend.
  - Instruction: Two numbers under the J segment with short tags ('arm-2 sequence', 'sequence assembled here'); sentence to legend.
- **A-035** (should; old Fig3 D -> Fig3.B [unit_species]; crop: none)
  - Problem (reviewer): The strips along both axes are 1.3 mm thick n500/n300 bars, heavier than the alignment lines they annotate; the y strip hides the axis.
  - Fix (reviewer): Strips 0.8 mm, outside the axes (left of the y axis, under the x axis), n300 for unit and flank, gene in FAMILY colour.
  - Instruction: Strips 0.8 mm, outside the axes, n300 for unit and flank, gene in FAMILY colour (dotplot primitive).
- **A-078** (should; old FigS12 B -> Fig3.D,E,F [unit_species]; crop: none)
  - Problem (reviewer): Three small plots stacked at the right with their own bold heads and a 35-mm empty band between them and the read stack; row labels of the lowest plot at 3.1-mm pitch touch; value '139' is 0.6 mm from the page edge.
  - Fix (reviewer): Letter them C, D, E; pitch 3.8 mm; right margin 2 mm; move them left to 5 mm from the read stack and let the read stack use 80 mm.
  - Instruction: Mini-plots become lettered panels D-F of the unit figure, rows >= 3.8 mm, 2-mm right margin.
- **A-079** (should; old FigS12 A -> Fig3.A [unit_species]; crop: none)
  - Problem (reviewer): Two-line labels at a 5.3-mm row pitch: the rows read as one continuous column of text; T. solium not bold.
  - Fix (reviewer): One line per row ('T. solium WBPS19', 'T. saginata, one scaffold') or row pitch 7.5 mm.
  - Instruction: One-line labels ('T. solium WBPS19') or 7.5-mm pitch; focal species bold.
- **S-041** (polish; old Fig 3 D -> Fig3.B [unit_species]; crop: none)
  - Problem (reviewer): The numbers the panel exists for (5,363 against 5,366 bp; 88 % identity over the full length) are in the legend only, and the x axis has its tick labels under panel E.
  - Fix (reviewer): Print the two unit lengths and the identity inside the panel.
  - Instruction: Print 5,363 against 5,366 bp and 88 % identity inside the dot plot; own x tick labels.

Issues on these products owned by another package (read them; do not mark them): A-032 (WP-2); S-016 (WP-LEGENDS).
<!-- ISSUES:END -->

Module rules that bite here: A-007, A-008, A-009, A-014, A-015, A-016.

## (f) Wording
- "A repeated 18K unit predates the divergence of the two species" (legend). Never "one TSOL18-type gene" for another Taenia.
- R11 caveat wording for the second arm: "not supported by reads". T. multiceps copy number is NOT drawn here (it is Fig 4E);
  this figure shows units per molecule and junction reads only.
- "head to tail" for single molecules; no "tandem array"; no copy number for T. saginata / T. asiatica here.

## (g) Data handover
`# HANDOVER: T. multiceps array keys` (long-read depth 5.3-6.0, 25-mer 5.8-7.8, assembled 9.7) if printed; this figure needs none of
them to be drawn. Arm-2 explanation sentence (S-016) is WP-LEGENDS'.

## (h) Acceptance
- Sizes as in (a); strict lint; validator PASS for Fig3 and FigS4. D data area measured >= 35 x 35 mm; F rows >= 3.8 mm; B equal
  scales.
- Recheck crops into `figures/review/recheck/` for A-033, A-035, A-078, A-079, S-041 (old reference: `figures/draft/Fig3.png`,
  `figures/draft/FigS12.png`, now in `figures/superseded/` after the build).
- Draft legend notes `figures/legends/drafts/<key>.md`; RESPONSE rows; QA_LOG.
