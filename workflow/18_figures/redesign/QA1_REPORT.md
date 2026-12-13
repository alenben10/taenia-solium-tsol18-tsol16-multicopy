# QA1 report — QA editor pass on Fig 1–4 and Fig S1–S4

2026-12-13, 08:45–09:10. Verdicts: 5 = send as is; 4 = polish left; 3 = corrections left. All eight re-rendered strict
(FINAL, lint 0 errors) from current inputs after the edits; `python -m figstyle.validate` passes all 14 checks for each.
Crops in `figures/review/recheck2/`. Before-images, data tables and scripts kept outside the repository for comparison.

## Inputs regenerated at 08:28 / 08:47
None of the eight figures reads `fig_depth_tracks_data.tsv` or `locus_depth_copy_number.tsv` (Fig 2 reads
`r2_fig_tsol18_locus_depth.tsv`, Fig S2 the round-1 `fig_read_depth_loci_data.tsv`, not superseded). Re-rendering from the
current inputs (before any edit) changed no pixel and no data table of any of the eight. Fig S3 (`gc_bias_curves`, rewritten
08:47) re-rendered again at the end: identical. Fig S2 shows a sub-pixel shift of one bracket from the module patch, no data change.

## Fig 1 `design` — 4
- Five seconds: copies collapse into one locus and show as depth; which data were used for which species; the *T. solium*
  libraries with their depth and uses. As planned.
- Changed: bracket labels "built into …" (the nested Peruvian brackets now read without the legend); depth column head in
  lower case like the other column heads.
- Residual: the key of B shows two identical ink swatches for *Taenia* and other Taeniidae (module fault, below); C is dense.
  B's last rotated head is 5–7 mm from C's head at 2× (clean).
- Spot checks (plotted data = source): single-copy depths 9.3, 32.2, 5.3, 21.4, 15.4, 4.1, 0.4 = `collapsed_summary`
  baseline_all 9.251 … 0.429; counts asserted equal to Table 1 by the script.

## Fig 2 `locus` — 4
- Five seconds: TSOL18 is one short contig in every assembly; the unit stands at four to six times single-copy depth, the
  flank at about two; junctions of four kinds; two inverted arms are compatible. As planned; "compatible; arm sizes and
  order not resolved", flank bracket and the library of the junction values on the figure.
- Changed: panel C unit-to-flank as one vertical line (was a narrow U loop) with its value at its end; outer inverted value
  under its apex; *TSOL18* italic in key A; legend states exon–intron glyphs.
- Residual: the spacer stub inside the outer inverted arc reaches below that arc (no place inside the arc clears both limbs),
  so the stubs have two lengths, by label lane; the registry key word "to another contig" also covers the two "unassembled"
  stubs; the dotted box means "spacer" here and "J segment" in Fig 3 (different objects, one glyph — science lead to confirm
  whether they are the same sequence).
- Spot checks: C 5.29 (3.64–8.01), 1.91 (1.18–3.18), 1.53 (0.90–2.62), 0.96 (0.51–1.78), 0.57, 0.26, 0.64, 1.40 =
  `r2_tsol18_junction_census` (SRR646564, split reads); unit 5,363 bp = key `r2read_tsol18_unit_length_bp`.

## Fig 3 `unit_species` — 4
- Five seconds: the 18K unit and flank are assembled in four *Taenia* species; the *T. multiceps* unit matches the
  *T. solium* unit; reads carry up to six units; arm 2 is not supported by reads (marked in A, B, C; why: C and legend).
- Changed: letters A–D aligned; E at F's row pitch; head on D; "homologue" in figure and legend; "complete unit" as in
  Fig 2; legend states span boxes for gene models (shorter than 3 mm at this scale; Fig 2A draws exons).
- Residual: empty band under E; open circle means "longest run" in D and "zero" in E/F; B is 18.6 mm high (declared
  compact: equal scales on the shared LG5 axis). A's key stays under A (all its marks occur there; C labels its segments).
- Spot checks: E 139 / 0 / 55 / 102 = `key_numbers_tmul_pacbio` jtype_reads_*; C 25-mers 1.03 / 0.00 =
  `r2_tmul_array_reconciliation` (J_arm2 / J_arm1); B 5,363 / 5,366 bp and 88% from the plotted data (script asserts keys).

## Fig 4 `copy_number` — 4
- Five seconds: TSOL18 four to six copies with the ruled 4.3 (3.6–5.2) and its companion statement, flank two, Tso31 one;
  Y69 on about a quarter of reads in three genotypes, not seen elsewhere; heterozygous-looking sites rise with depth; the
  18K unit is multi-copy in the other species, with the caveat. As planned.
- Changed: a key row under A names the five library marks (A and D); synonymous column with bounds ("(at most)" head,
  "0/37 (9.5%)"); E key "range of single-copy controls" (was the process word "single-copy null") and "read depth";
  row "*T. multiceps* array units"; footnote ᵃ explained on the figure; statement head moved off the page edge (validator);
  legend 249 words with the R10, R11, R12 and TSA18 sentences.
- Residual: A's data area is 36.6 mm (was 42.2) to hold the key row; row 1 remains dense.
- Spot checks: Y69 8/30, 53/238, 5/18, 22/78, 19/77, 0/13 = `r2_fig_variant_fractions`; synonymous bounds 9.489, 2.211,
  14.82, 3.420, 4.863% = printed 9.5, 2.2, 15, 3.4, 4.9%; joint estimates asserted equal to Table 2 part A by the script.

## Fig S1 `s_contigs` — 5
- Five seconds: TSOL16 and Tso31 with the TSO45 genes each sit on one contig in every assembly. Legend now says the loci are
  drawn as spans (three assemblies carry no gene models), which keeps the gene-glyph rule.

## Fig S2 `s_depth_other_loci` — 5
- Five seconds: the TSOL16 contig at about four times single-copy depth throughout; the Tso31 contig single copy with a
  deletion in Peruvian genotype 1. Spot check: deletion 4,582 bp (plotted data); the integrated key still says 4,585 (data
  handover, reported by WP-2).

## Fig S3 `s_library_gc` — 5
- Five seconds: GA IIx depth rises with GC; the two Peruvian libraries of one DNA agree within the ranges. Spot check: n
  94,125, 5,284, 9,265, 26 = `library_reproducibility`.

## Fig S4 `s_longread` — 5
- Five seconds: single molecules carry runs of head-to-tail units; an enzyme that cuts once gives one unit-length band.
- Changed: inverted units no longer white (white = partial unit in Fig 2 and 3); orientation by the arrow; letters aligned.
- Spot checks: 16 enzymes cutting once, 15 without site, 40 six-base cutters; NheI 5,039 + 324; SphI 3,281/1,198/884 =
  `r2_tsol18_unit_insilico_digest`.

## Gene glyph rule (cross-figure)
Exon–intron glyph where exons are known and the gene is ≥ 3 mm: Fig 2B (TSOL18, TsM_000955400), Fig 2A (TSOL18 exons),
Fig S2 (all gene rows). Span box below 3 mm or where exons are unknown: Fig 3A (18K models about 1.2 mm), Fig S1 (loci in
three unannotated assemblies). Each legend now says which.

## Module faults (not edited; for the figstyle agent / lead)
1. `figstyle/semantics.py` `_GROUP_COLOURS`: "taenia" and "taeniidae_other" are both INK, so the species-group key of
   Fig 1B (and every figure with `group_key_handles`) shows two identical swatches with two names.
2. Registry JUNCTION level "to another contig" is used for stubs to unassembled sequence as well (Fig 2C); a level
   "leaves the contig" (or a separate "unassembled" entry) would make the key exact.

## RESPONSE rows corrected
A-031 and S-042 (not cured in the render: now cured), A-037, A-078, A-017 (where/note updated), A-009 (Fig 4E still printed
"single-copy null": cured).
