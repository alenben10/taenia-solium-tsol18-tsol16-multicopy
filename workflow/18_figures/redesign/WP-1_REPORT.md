# WP-1 report: Fig 1 `design` and the graphical abstract `graphical_abstract`

2026-12-13. Brief `redesign/WP-1.md`; rules `CODER_RULES_REVISION.md`. Both render FINAL in strict mode (inputs fresh, report gate
`reads_locus` met), strict lint 0 findings, `python -m figstyle.validate` 14/14 PASS for Fig1; GraphicalAbstract 13/14 PASS, the
14th (`names`, journal file names Fig<n>.<ext>) does not apply to an extra product and is not counted by `build.py`.

## 1. Products and files
| id | key | script | size | status |
|---|---|---|---|---|
| Fig1 | `design` | `fig1_design.py` (rewritten; old copy `retired/fig1_design_r1.py`) | 170 x 180 mm | FINAL |
| GraphicalAbstract | `graphical_abstract` | `graphical_abstract.py` (rewritten; old copy `retired/graphical_abstract_r1.py`) | 170 x 60 mm + 920 x 300 px + 1,328 x 531 px | FINAL |

Specification tables: `figures/data/fig1_concept_spec.tsv` (rewritten in mm of the drawing), `figures/data/ga_concept_spec.tsv`
(new). Registry rows appended to `inputs.tsv`: `thyd_kmer_qc` (results/read_based/r2_thyd_kmer_qc.tsv; not on the read team's
superseded list), `ga_concept_spec`. Manifest: `figures.tsv` row Fig1 and `extras.tsv` row GraphicalAbstract replaced (one targeted
`sed` each, both pointed at my scripts). Old exports moved to `figures/superseded/20261213T_WP1_retire/` (Fig1 by `figio.supersede`;
the graphical-abstract directory by `mv`, since `supersede` handles final/draft only). Legends `figures/legends/design.md` (243 words)
and `graphical_abstract.md` (about 60 words); `{ref:}` resolve, wording check clean; old `Fig1.md`, `GraphicalAbstract.md` in
`legends/retired/`. Recheck crops (600 dpi from the TIFF): `figures/review/recheck/Fig1_{A-017,A-018,A-019,A-020,A-021,A-022,
A-023,S-020,S-029,S-049}.png`, `GraphicalAbstract_{S-021,A-097}.png`. No figstyle edit.

## 2. What the figures show
- Fig1.A: generic schematic from the spec: three copies on separate stretches of genome (plain boxes, no arrowheads: no drawn order or
  orientation), converging onto one locus; depth step to n x over single-copy depth; reads, the copy difference on 2 of 5 reads over
  it; one split read joined head to tail. Row heads right-aligned 2 mm left of the drawing; 'generic case; the TSOL18 locus is more
  complex (Fig 2)' beside the genome track ({ref:locus} resolved by `fs.text.ref`). 'Schematic' in the legend only.
- Fig1.B: 28 species x 9 layers, rows 3.72 mm, heads +45 deg at 5.2 mm (7.0 mm for the run-count columns), group strip between names
  and cells (gaps between groups), group names in the key under B together with the three cell states (dot = used with runs, hatched
  registry 'not assessed', 'no mark: not used'). T. hydatigena short reads: dot + '1' (run used by the haplotig test, from
  `thyd_kmer_qc`, usable = True). M. corti positional: hatched (all intervals 'one_sided_beyond_contig_end' in the positional table).
- Fig1.C: same row grid, first row aligned with B. Genotype heads, library marks via `fs.library_style(filled=True)`; brackets at the
  left: 'assemblies WBPS19 (PRJNA170813), GCA_001870725.1' (three Mexican libraries), 'assembly GCA_002221735.1' (all three Peruvian
  libraries) with the nested 'assembly GCA_002082475.1' (the two HiSeq libraries); bars for the five libraries used for depth,
  values right-aligned in a fixed column (Peruvian genotype 2 and the Zambian run: value without bar; egg libraries 'RNA-seq'); dot
  columns 'used for / depth', 'variant-site / read counts' at 14-mm pitch with n200 guides; RNA-seq: 9 stage groups, one square per
  library, study brackets; egg row 'egg, stool-derived; mostly genomic DNA'.
- GA left: 'Generic case', the same drawer with its own spec (copies on separate stretches, n x / 1 x labels, read joined head to
  tail). GA right: 'TSOL18, T. solium'; `LocusFigure.depth` of SRR646564 (GC-corrected ratio, 200-bp windows, label outside), unit
  band '5.36-kb unit', bracket 'flank: about two copies', site row 'Y69 on about one read in four (22/78)', TSOL18 exon-intron glyph,
  kb axis, and the two R10 lines.

## 3. Checks against tables (asserted in the scripts; no disagreement)
- Fig1 vs Table 1 (`tables/Table1_A/B/C.tsv`, t_material): 7 genomic libraries in order, single-copy depth (to 0.005), 'read depth'
  and 'read counts at variant sites' uses, assemblies per library, assemblies' run sets vs brackets, n per RNA-seq stage group (9);
  B's T. solium runs (7 genomic, 33 RNA-seq) vs C. Not drawn in Fig 1C: the dbEST libraries of Table 1 C (not in the brief).
- GA: ruled estimate 4.3 (3.6–5.2) asserted equal to key `r2read_jl__TSOL18_unit_body__depth_allele_fraction_five_libraries__
  continuous_N`; flank words require all four libraries other than GA IIx within 0.75 of the rounded median (1.85–2.66 -> two); the
  1-in-k of the drawn library (22/78) must equal that of the five libraries pooled (both 4).

## 4. HANDOVER spots (graphical_abstract.py)
`RULED_KEY` (canonical joint-estimate key; read from joint_copy_number_supported_sets, asserted against the read team's key),
`flank_words` (canonical flank range key; flank row of copy_number_named_loci, as Fig 2), `y69_words` (canonical Y69 counts; read
team's r2_fig_variant_fractions, base quality >= 20, duplicates excluded). Fig1: none.

## 5. Messages (ruling 10)
Fig1 map message holds. GA map message holds; proposed wording: "TSOL18 of T. solium: collapsed copies seen as a real depth step in
one library; 4–5 complete units by the joint estimate (the three Illumina libraries alone 5–7, 4–7 without GA IIx); flank at about
two copies; Y69 on about one read in four of that library."

## 6. Deviations and points for the lead
- Fig1 is 180 mm (budget 175): 32 rows in C and a four-line key under B. Legal for a main figure; Fig 2 is also 180.
- Lint false positive (LEAD_RULINGS 11): at a true 3.6-mm pitch `13 min-size` reported "labelled rows 3.5 mm apart (minimum 3.6 mm)"
  (and 3.3 mm with baseline alignment). The rule measures `get_window_extent().y0` of each tick label; that bottom moves with the
  descenders of each name (T. saginata vs T. solium), by up to 0.14 mm with the default alignment. I used 3.72 mm rather than change
  the module; measuring label centres or baselines would remove it.
- R10 in the GA: two-line short form of PLAN_NOTES question 4 with the estimate added (each line at the 12-word limit); please confirm.
- GA colour scale FAMILY (18K orange TSOL18 glyph), not 'none'. TSOL16 not named over the unit (A-097 asked; it is not on that unit).
- A-017 proposed two brackets; Table 1 gives three assemblies groups (nested Peruvian brackets), drawn as the data say.

## 7. Legibility of the pixel renderings (8-pt text; Liberation Sans cap height 0.688 em, x-height 0.528 em)
- 920 x 300 px (127 dpi, figure drawn 850 x 300): em 14 px, capitals about 10 px, lower case about 7.5 px. Readable on screen at 100 %
  but small; the statement lines and the y-axis title are the hardest to read. Not suitable for a journal that downsizes further.
- 1,328 x 531 px (198 dpi, drawn 1,328 x 468): em 22 px, capitals about 15 px, lower case about 11.6 px: comfortably legible.

## 8. Not satisfied with
- C is dense (32 rows); the nested Peruvian brackets need the legend to be read as "built from".
- The GA statement sits under the data in plain 8 pt; at 920 px it is the least legible element.
- B's last rotated head ('held-out test') passes about 1 mm above C's 'Genomic libraries' head (lint clean).
