# WP-1: Fig 1 `design` and the graphical abstract `graphical_abstract`

Read first: `workflow/18_figures/CONTRIBUTING.md` (all of section 7), `FIGURE_CODER_GUIDE.md`, `figstyle/API.md`,
`figures/STYLE_AMENDMENTS.md` (enforced rules; if a rule you need is not enforced yet, tell the lead), `figures/FIGURE_SET_FINAL.md`
and `.tsv` (rows `design`, `graphical_abstract`), `redesign/PLAN_NOTES.md`, `figures/plan/consistency_rules.md` sections 1, 2, 5.

## (a) Products
| new id | key | size (mm) | colour scale | script |
|---|---|---|---|---|
| Fig1 | `design` | 170 x 175 | GENOTYPE | `fig1_design.py` (rewrite in place; first copy the current file to `retired/fig1_design_r1.py`) |
| GraphicalAbstract | `graphical_abstract` | 170 x 60, plus PNG at 920 x 300 px and 1,328 x 531 px | none | `graphical_abstract.py` (rewrite in place; copy the old one to `retired/`) |

Budget of Fig 1 (FIGURE_SET_FINAL.md section 2): row 1 = A, 36 mm; gap 4; row 2 = B beside C, 135 mm (column heads 26, 28 species
rows x 3.6 = 101, key 8). Every labelled row >= 3.6 mm; 45-degree heads only at >= 5.1-mm pitch; text >= 1 mm from the page edge.

## (b) Panels
**A (old 1A) - schematic of collapse.** Same content: genome with n near-identical copies of a unit (three arrows, ellipsis, one copy
with a variant mark), assembly with one locus, reads with depth n x single copy, the variant on a minority of reads, one read
joined head to tail. Changes: drawing uses the full width; row heads right-aligned 2 mm left of the drawing; "schematic, not
data" leaves the figure (legend says it); under the genome track the line "the simplest case; the TSOL18 locus is more complex
({ref:locus})" (S-029) with the reference resolved by the `{ref:}` resolver (requested from WP-TABLES/WP-STYLE; until it exists
resolve from `figures/FIGURE_SET_FINAL.tsv` through one helper in the script, never a typed "Fig 2").
**B (old 1B) - species x evidence layer.** 28 species in canonical order (consistency_rules 1), rows at >= 3.6 mm; nine columns
as before. Heads: either 45 degrees at >= 5.5-mm pitch, or two bracket heads ("sequences and gene sets"; "reads") over short heads.
Species-group strip between names and first column (A-023); group names in a key. T. hydatigena: dot with "1" in "genomic short
reads (runs)" (S-020; the run was used for the haplotig check). M. corti "positional comparison": hatched "not assessed", not an
empty cell (S-049). Focal species bold italic, short form.
**C (old 1C) - T. solium material.** Genomic libraries grouped by genotype (registry names and markers, `fs.library_style`).
The four assembly columns are removed (A-017/A-018): two brackets at the left of the library names name the assemblies built from
those reads, derived from the same table that drove the old columns (`material()`/`c_columns()`), never typed. Two remaining
columns with horizontal two-line heads ("used for / depth", "variant-site / read counts") at >= 12-mm pitch. Single-copy depth bar
column: ink title above, values right-aligned in a fixed column 2 mm right of the longest bar; libraries not used for depth get the
value without a bar (A-020). RNA-seq libraries: no typed list (A-021): one row per stage group in stage order with n filled squares
(one per library), study as a bracket at the left; the egg row carries "contains the oncosphere; mostly genomic DNA" or its
registry short form. First rows of B and C align.
**Graphical abstract (S-021, A-097).** Left half: the generic schematic marked "generic case", drawn so that it does not show one
array between two single-copy flanks (copies as separate unit glyphs without a drawn order). Right half: one real depth step of
contig_01408 for one library (Peruvian genotype 1, HiSeq paired-end; 200-bp windows, relative to single-copy depth, unit band,
single-copy line), labelled "TSOL18, Taenia solium" (species italic), the R10 result (see f), "flank: about two copies" and "Y69 on
about one read in four"; every value from a key-number table or the plotted data. Heads with capitals. Both pixel exports.

## (c) Start from / retire
`fig1_design.py`: `species_layers`, `material`, `draw_concept`, `draw_matrix`, `c_columns`, `c_rows`, `draw_material` (data logic
reusable; layout redone). `graphical_abstract.py`: `main`. Depth data logic for the GA: `fig3_tsol18_locus.py` `load_inputs` /
`panel_a` (WP-2 moves that file to `retired/`; read it there). Manifest: replace the rows `Fig1` (figures.tsv) and
`GraphicalAbstract` (extras.tsv) with one targeted `sed -i` each; before the first render run `figio.supersede("Fig1")` and
`figio.supersede("GraphicalAbstract")` so that old outputs move to `figures/superseded/`.

## (d) Registry inputs
Existing (verified in `inputs.tsv`): `fig1_concept_spec`, `public_data_accessions`, `proteome_summary`, `outgroup_manifest`,
`absence_statement`, `synteny_groups`, `positional_absence_summary`, `xsp_kmer_qc`, `tmul_pacbio_read_stats`, `xsp_rnaseq_qc`,
`rnaseq_samples`, `reads_runs`, `reads_provenance`, `sample_baselines`, `collapsed_summary`, `tsol18_locus_variants`,
`published_variant_read_support`, `reads_xspecies_runs`; for the GA `tsol18_locus_depth`, `tsol18_locus_features`.
New row to append: `thyd_kmer_qc` -> `results/read_based/r2_thyd_kmer_qc.tsv` (lists SRR13396652; read-based, so
`figio.require_report("reads_locus")`). The concept spec (`figures/data/fig1_concept_spec.tsv`) may get a second spec for the GA's
unordered copies (`figures/data/ga_concept_spec.tsv`, registered).

## (e) Review issues of this package
<!-- ISSUES:BEGIN -->
- **A-017** (blocking; old Fig1 C -> Fig1.C [design]; crop: `figures/review/art_editor/crops/Fig1_C_rotated_heads.png`)
  - Problem (reviewer): 'used for depth', 'read counts at variant sites', 'WBPS19 (PRJNA170813)' and the three GCA numbers are stacked at a 4.2-mm pitch: descenders and parentheses touch the next label; the three GCA labels read as one block.
  - Fix (reviewer): Remove the four assembly columns (the same facts are in Table 1) and say it once with two brackets at the left of the library names: 'assembled into WBPS19 and GCA_001870725.1' over the three Mexican libraries, 'assembled into GCA_002082475.1 and GCA_002221735.1' over the two Peruvian HiSeq libraries (+ 454). The two remaining columns get horizontal two-line heads ('used for / depth', 'variant-site / read counts') at a 12-mm pitch.
  - Instruction: Drop the four assembly columns; two brackets at the library names name the assemblies; two remaining heads horizontal, two lines, >= 12-mm pitch.
- **A-018** (should; old Fig1 C -> Fig1.C [design]; crop: `figures/review/art_editor/crops/Fig1_C_rotated_heads.png`)
  - Problem (reviewer): The label sits between the feet of the rotated heads and the heading 'Genomic reads'; the row label 'Mexican reference genotype' runs under the bracket hook; three text layers within 6 mm.
  - Fix (reviewer): Disappears with the fix above; otherwise move the bracket above the heads.
  - Instruction: Disappears with the A-017 fix; no three text layers within 6 mm.
- **A-019** (blocking; old Fig1 B -> Fig1.B [design]; crop: `figures/review/art_editor/crops/Fig1_B_rotated_heads.png`)
  - Problem (reviewer): Pitch about 3.9 mm; 'gene set in the census', 'family search, gene set', 'family search, genome', 'positional comparison' touch each other (g, p, comma against the next baseline).
  - Fix (reviewer): Pitch 5.5 mm for all nine columns (9 x 5.5 = 50 mm; the space is there if the group strip moves from 76 mm to 84 mm and panel C starts at 104 mm), or group the columns under two bracket heads ('sequences and gene sets', 'reads') and shorten the heads to one or two words.
  - Instruction: Pitch >= 5.5 mm for all nine columns or two bracket heads with one- or two-word heads; rows at >= 3.6 mm.
- **A-020** (should; old Fig1 C -> Fig1.C [design]; crop: `figures/review/art_editor/crops/Fig1_C_rotated_heads.png`)
  - Problem (reviewer): Bars without an axis line of ticks, value printed at each bar, title in grey under the last row and running into 'RNA-seq'; '0.4' touches the axis line; an open grey bar (4.1) and a grey bar (0.4) are not explained in the figure.
  - Fix (reviewer): Title above the column in ink ('Single-copy depth (reads per base)'); values right-aligned in a fixed column 2 mm right of the longest bar; open bar explained in the legend text or dropped (print the value only for libraries not used for depth).
  - Instruction: Ink title above the column; values right-aligned in a fixed column; libraries not used for depth get the value printed without a bar.
- **A-021** (should; old Fig1 C -> Fig1.C [design]; crop: none)
  - Problem (reviewer): A typed table inside a figure (four studies, nine stage groups, counts). It repeats Table 1 and is not a chart.
  - Fix (reviewer): Draw it as data: one row per stage group in the STAGE order with n as a horizontal bar or as n filled squares (one per library), study as a bracket at the left. Or leave it to Table 1 and give the freed 45 mm to panel A.
  - Instruction: Draw n libraries as filled squares per stage group in stage order with study brackets (from rnaseq_samples); Table 1 keeps the list.
- **A-022** (should; old Fig1 A -> Fig1.A [design]; crop: none)
  - Problem (reviewer): The drawing occupies the middle 60% of the width; the bold row heads are 20-25 mm away from what they name; 'schematic, not data' floats in the top right corner; 8 mm of white under the panel.
  - Fix (reviewer): Row heads right-aligned 2 mm left of the drawing; 'schematic' goes to the legend (the panel has no axes; nobody takes it for data); enlarge the drawing to the full width.
  - Instruction: Drawing full width; row heads right-aligned 2 mm left of it; 'schematic' moves to the legend.
- **A-023** (polish; old Fig1 B -> Fig1.B [design]; crop: none)
  - Problem (reviewer): The strip is 6 mm away from the last used column ('held-out specificity only') and reads as a tenth column.
  - Fix (reviewer): Put the strip between the species names and the first column (as STYLE_GUIDE 7.5 says), brackets and group names at the far right.
  - Instruction: Strip between species names and first column; group names in a key or at the far right.
- **A-097** (polish; old GraphicalAbstract - -> GraphicalAbstract [graphical_abstract]; crop: none)
  - Problem (reviewer): Row heads lower case; 'schematic, not data' in the corner; it shows the method, not the finding (no organism, no gene name, no number).
  - Fix (reviewer): Heads with capitals; add the two gene names over the unit ('TSOL18, TSOL16') and the estimate from the numbers table at 'n'; check the pixel size against the chosen journal (Elsevier asks 1,328 x 531 px minimum; 920 x 300 is not that).
  - Instruction: Real depth step, gene, species and R10-worded result; no single-array depiction; heads with capitals; pixel size per chosen journal.
- **S-020** (should; old Fig 1 B -> Fig1.B [design]; crop: none)
  - Problem (reviewer): The legend says the T. hydatigena run SRR13396652 'was downloaded but not used and is not drawn'. The read team used it for the haplotig test (25-mer copy number of 715 + 318 loci).
  - Fix (reviewer): Draw the dot with '1' and correct the legend; or, if the haplotig test stays out of the paper, say 'used for a check that is not reported'.
  - Instruction: Draw the dot with '1' in genomic short reads; legend corrected.
- **S-021** (should; old Graphical abstract all -> GraphicalAbstract [graphical_abstract]; crop: none)
  - Problem (reviewer): Accurate, but it is the generic concept panel alone: no organism, no gene, no result. It would fit any paper on collapsed repeats. It also draws one array between two single-copy flanks, which is the arrangement the reads exclude for TSOL18; alone, as the abstract of the paper, it will be read as the TSOL18 locus.
  - Fix (reviewer): Keep the schematic as the left half. Add as the right half one real observation: the depth step of one library over contig_01408 (Fig 3A, one row) with the labels 'TSOL18, Taenia solium', 'unit: 4-5 copies', 'flank: about 2' and 'Y69 on about one read in four'. Add 'generic case' to the schematic.
  - Instruction: Left: generic schematic marked 'generic case', no single array; right: real depth step of contig_01408 with gene, species and R10-worded result.
- **S-029** (polish; old Fig 1 A -> Fig1.A [design]; crop: none)
  - Problem (reviewer): The schematic is one array between two single-copy flanks. It is labelled 'schematic, not data', which is enough here, but the same drawing two figures before Fig 3C primes the reader for the arrangement that the reads exclude.
  - Fix (reviewer): Add under the genome track: 'the simplest case; the TSOL18 locus is more complex (Fig 3)'.
  - Instruction: Under the genome track: 'the simplest case; the TSOL18 locus is more complex' with {ref:locus}.
- **S-049** (polish; old Fig 1 B -> Fig1.B [design]; crop: none)
  - Problem (reviewer): 'Could not be tested' (anchors reach contig ends) and 'not done' are both an empty cell.
  - Fix (reviewer): Use the hatched 'not assessed' mark of Fig 2C for M. corti.
  - Instruction: Hatched 'not assessed' for the M. corti positional comparison.
<!-- ISSUES:END -->

Module rules you must see applied in your renders (WP-STYLE): A-001 (marker sizes in C and its key), A-002, A-005, A-006, A-007,
A-009, A-012, A-014, A-015, A-016.

## (f) Wording
- Consistency rules 2 (genotype names, "Mexican pool", "Zambian material", Peruvian assemblies by accession only), 3 and 6.
- Fig 1: no result, no integer copy number, "joined head to tail", never "tandem array"; "not assessed" vs empty cell distinct.
- GA (R10, always both halves): "4-5 complete units per haploid genome by the joint estimate across five libraries (4.3,
  3.6-5.2)"; "the three Illumina libraries taken alone give 5-7 (4-7 without the GC-biased GA IIx library)". If space forces a
  short form, the lead must approve it (PLAN_NOTES question 4); never drop the companion half.

## (g) Data handover
GA numbers: `# HANDOVER: canonical key for the ruled joint estimate`; until it exists read
`r2read_jl__TSOL18_unit_body__depth_allele_fraction_five_libraries__continuous_N` and the companion keys from
`results/read_based/r2_key_numbers.tsv` (requested as a numbers table from WP-STYLE); if that table is not yet registered, the GA
renders only with `FIG_DRAFT=1`. Pixel size: produce both sizes until the journal is chosen.

## (h) Acceptance
- `fs.figure(fs.W2, 175)` / `(fs.W2, 60)`; strict lint; `python -m figstyle.validate` PASS for Fig1 and GraphicalAbstract.
- Measured from the render: B rows >= 3.6 mm; no 45-degree head below 5.1-mm pitch; C first row aligned with B's.
- Re-make the crops of `Fig1_C_rotated_heads.png` and `Fig1_B_rotated_heads.png` at the same scale into
  `figures/review/recheck/Fig1_<issue>.png` and compare; plus crops for A-020, A-021, A-022, S-020, S-049.
- Draft legend notes to `figures/legends/drafts/<key>.md` (WP-LEGENDS writes the final legends).
- Fill your rows of `figures/review/RESPONSE.tsv` (status, where, note) with one targeted edit per row; QA_LOG entries.
