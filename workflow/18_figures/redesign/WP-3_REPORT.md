# WP-3 report: Fig3 `unit_species` and FigS4 `s_longread`

2026-12-13. Coder WP-3.

## Products
| id | key | script | size | strict status | validator |
|---|---|---|---|---|---|
| Fig3 | unit_species | `fig3_18k_unit_species.py` | 170 x 175 mm | FINAL (all inputs fresh; figures/final) | 14/14 PASS |
| FigS4 | s_longread | `figS_longread.py` | 170 x 175 mm | FINAL | 14/14 PASS |

Lint strict clean; Fig3 lint json holds two warnings `10 data-wording` (the read team's segment names "J (inner; reads carry the
J_arm2 allele here)" and "... assembled isolate" copied verbatim into the data table) and one `compact` declaration (B).
Draft renders (FIG_DRAFT=1) also clean. 5 render rounds for Fig3, 2 for FigS4 (QA_LOG).

## Layout (Fig3)
Axes placed in mm (layout engine off). A (5 rows x 6 mm, one-line labels), A's key (3 x 3), B, C and row 3 (D, E, F).
A, B and C share one horizontal scale (1.028 mm/kb); the T. multiceps LG5 row of A starts at the B/C window start
(18.15 Mb), so the LG5 row of A stands exactly above B and C. Acceptance geometry is asserted in the script: D data
35.5 x 35.0 mm; B equal scales (1.0283 = 1.0283 mm/kb); F rows 3.89 mm.

## Inputs (registry names; no new rows)
xsp18k_unit_hits, xsp18k_unit_summary, xsp18k_architecture (20:53), xsp18k_locus_figure_data (20:53),
tmul_array_reconciliation (20:53, current), tsol18_locus_features, family_loci_membership, tmul_pacbio_units_per_read,
key_numbers_tmul_pacbio, tmul_pacbio_gap_edges (Fig3); tmul_array_longreads, tsol18_insilico_digest,
key_numbers_tmul_pacbio (FigS4). None is in r2_superseded_files.tsv; the superseded rows tmul_longread_headlines and
xsp_copy_number_verdict are not read. tmul_spacer_copies not needed (no spacer value printed). Report gate
`reads_locus` called first in both scripts.

## HANDOVER spots
- `fig3_18k_unit_species.py:draw_b`: identity printed (88%) from the figure-data table (median of read-supported
  full-length unit alignments, 0.8808); key `r2read_xsp_unit_identity_minimap2` has status 'text' (not printable).
- `fig3_18k_unit_species.py:draw_c`: J-sequence 25-mer copies (1.03 / 0.00) parsed from r2_tmul_array_reconciliation.tsv
  (no named key; the table the science review names for S-016).
- The T. multiceps array keys (long-read 5.3-6.0, 25-mer 5.8-7.8, assembled 9.7) are not printed (copy number is Fig 4E).

## Review issues (RESPONSE.tsv, WP-3 rows)
A-033, A-035, A-078, A-079, S-041: all `fixed` (where/note in RESPONSE.tsv). Recheck crops:
`figures/review/recheck/Fig3_{A-033,A-035,A-078,A-079,S-041}.png`, `FigS4_A-078.png`, `FigS4_digest.png`; no reviewer
crops exist for these issues; compared against the old Fig3 D-E / FigS12 renders (now in figures/superseded/).
S-016 (owned by WP-LEGENDS): the figure now shows the deciding evidence (55 / 0 reads, 1.03 / 0.00 25-mer copies under the
inner J; 6 / 4 reads at MAPQ >= 20 on arm 2) and `figures/legends/unit_species.md` carries the explanation sentence.

## Legends
`figures/legends/unit_species.md` (248 words incl. title), `figures/legends/s_longread.md` (166 words); refs resolve
(textlib.resolve_refs), wording check clean; every number is in the plotted-data tables. Old fragment
`figures/legends/FigS12.md` moved to `figures/legends/retired/`.

## Manifest and retirement
figures.tsv: FigS12 and old FigS4 rows deleted (targeted sed; old Fig3 row was already gone), new Fig3 and FigS4 rows
appended. `figS12_18k_unit_species.py` moved to `retired/`. Old exports superseded (figio.supersede) to
`figures/superseded/20261213T064742/`.

## Messages checked against the drawn data (LEAD_RULINGS 10)
- unit_species: map sentence holds; proposed: "The 18K unit, its J segment and the flank homologue are assembled in
  T. saginata, T. asiatica and T. multiceps; the T. multiceps unit (5,366 bp) is 88% identical to the T. solium unit over
  its full length; single long reads carry up to six head-to-tail units, and the assembled second arm is not supported by
  reads."
- s_longread: map sentence holds as written.

## For the lead
- Module false positive (LEAD_RULINGS 11): `figstyle.numbers.stale` -> `_same(str(cur), str(v))` compares the raw cell
  '5,363' with the recorded int 5363 (float('5,363') fails), so `python -m figstyle.validate` reports
  "STALE NUMBER r2read_tsol18_unit_length_bp: recorded 5363, table now 5,363" for every comma-formatted key used via
  `fs.numbers.value`. Worked around here by reading the lengths from the plotted data (as the brief asks); not edited.
- Fig3.B cannot be 40 x 40 at equal scales while sharing C's x axis (DEVIATIONS); declared compact.

## Not satisfied with
- Fig3.A gene models are span marks, not exon-intron glyphs (unresolvable at this scale; exons only for T. solium).
- Fig3.C: the two inner-J columns sit 9.5 mm either side of the J; the link to the J is by position only (no bracket).
- Fig3.E: four rows over a 35-mm data height (8.75-mm pitch) to keep D-F on one baseline; sparse.
- The A key sits between A and B and also serves B's strips and C's glyphs (legend says "symbols as in A").
