# WP-LEGENDS: all legends of the new set, short and self-contained

Starts when the figures of a work package exist (render + the coder's notes in `figures/legends/drafts/<key>.md`); legends can be
written package by package. Read first: `CONTRIBUTING.md` sections 5 and 7, `FIGURE_CODER_GUIDE.md` (legend part),
`figures/STYLE_AMENDMENTS.md`, `figures/FIGURE_SET_FINAL.md` (sections 4 and 7), `redesign/PLAN_NOTES.md`, `consistency_rules.md`
section 6, rulings 10-13, the reviewer texts `figures/review/science/REVIEW.md` section 7 and `art_editor/REVIEW.md` section 7 (end).

## (a) Products
- One legend per figure, named by key: `figures/legends/<key>.md` (34 files: 8 main, 25 supplementary, the graphical abstract).
  The old files `figures/legends/Fig*.md` move to `figures/legends/retired/` when the new legend of that id exists.
- `build_legends.py` assembles `figures/legends.md` in `new_id` order from `figures/FIGURE_SET_FINAL.tsv` and resolves `{ref:key}`,
  `{ref:key.panel}` and `{num:key}` (the `{ref:}` resolver is requested from WP-TABLES in `textlib`; use it, do not duplicate it).
- Length targets: main legends <= 250 words (title <= 15 words), supplementary <= 200 words, graphical abstract <= 60 words.

## (b) What a legend contains (S-036, A-107)
Title (names the object, <= 15 words); one sentence per panel: what is plotted, every encoding the figure does not label itself,
n of every group, the library set of every range, the kind of every interval; the caveat the claim needs (rulings); where the
values are (`{ref:ts_...}`, and "plotted values: S1 Data" or the repository path, never "plotted-data table"). Nothing that the
figure already says in a label or key; no methods (window sizes, aligner presets, counting rules) except a rule without which a
number cannot be read (e.g. the variant counting rule in one clause, the rest to Methods); no process words ("round-2", "freeze",
"frozen rule", "module", "registry", "read team", "test draft", "conditional", "pending"); no build banners; no typed figure or
table numbers; no reference to the 2024 draft; no interpretation beyond the panel message.

## (c) Citation order (keeps the numbering of FIGURE_SET_FINAL.md section 4)
Each main legend cites its supplements in this order: Fig 2: `s_contigs` (A), `s_depth_other_loci`, `s_library_gc` (B),
`ts_junctions` (C). Fig 3: `s_longread`, `ts_unit_species`. Fig 4: A `s_copy_number_named_oaf`, `s_copy_number_onca`,
`s_family_dosage`, `s_genome_collapse`, `ts_locus_copy_number`; B-C `s_read_variants`, `ts_variant_reads`, `ts_genotypes`; E
`s_xsp_copy_number`. Fig 5: A `s_boundary`, `s_boundary_grid`, `s_embedding`, `s_structure`, `s_stable_groups`, then the tables
`ts_membership` ... `ts_stable_bipartitions`; B `s_recall`, `ts_recall`; C `s_synteny_arrays`, `ts_synteny`; then `s_family_screen`,
`s_adhesion_census` with `ts_screen`, `ts_large_family_share`, `ts_census`, `ts_host_panel`. Fig 6: `s_other_gene_structures`,
`ts_gene_models`, `ts_mixed_architecture`. Fig 7: `s_egg_calibration`, `s_rnaseq_qc`, `s_adhesion_expression`, `ts_egg_evidence`,
`ts_adhesion_gene_expression`. Fig 8: `s_comparator_oaf_genes`, `s_comparator_onca_genes`, `ts_comparator_calls`. Fig 1:
`ts_data_sources`, `ts_nomenclature`. If the text must cite them in another order, tell the lead: the numbering changes in the TSV.

## (d) Sentences that must appear (exact content; wording may be tightened, never weakened)
- `copy_number` (A): "4-5 complete units per haploid genome by the joint estimate across five libraries (4.3, 3.6-5.2); the three
  Illumina libraries taken alone give 5-7 (4-7 without the GC-biased GA IIx library); 4 and 5 are not distinguished." (R10, S-001)
- `copy_number` (B, C): S-007 sentences: "In the three T. solium genotypes where they are seen, Y69 and the TSOL16B-type pair are on a
  minority of reads, as expected of one copy among several; Y69 was not seen in Peruvian genotype 2 (k/n), the Zambian genomic run
  (k/n) or the two Zambian egg libraries (k/n), so the copy may be absent from, or not represented in, some isolates." S-009: the
  TSOL16B-type pair also on 3/8 reads of Peruvian genotype 2; the synonymous difference in no read. R12/S-053: "the same test on the
  two published TSA18 forms of T. saginata found one form only ({ref:ts_variant_reads})". Counting rule in one clause (base
  quality >= 20, duplicates excluded). S-013 note for the Zambian genomic run. S-010: the two het-site rates and the 21-mer
  heterozygosity (D).
- `copy_number` (E) and `s_xsp_copy_number`: R11 caveat "the assembly's ten units in two arms are not supported by reads; T. saginata
  and T. asiatica rest on two libraries each, T. multiceps on one short-read run and three long-read runs".
- `locus`: S-014 sentence on head-to-tail junctions and complete units with the range over libraries and the read-pair value;
  "compatible; arm sizes and order not resolved"; "the assembled contig is a mosaic consensus".
- `unit_species`: S-016 explanation of reads on arm 2 (J sequence 55 against 0; J 25-mers 0.00 against 1.03).
- `family`: S-037 (counting of the six undecided M. corti models), S-038 (bootstrap interval 1-16 %), S-039 ("12 other species
  (ten flatworms and the two hosts)"), held-out specificity as k/n with bound, "a dispersed, diverged homologue cannot be
  excluded".
- `gene_models`: S-023 gradient sentence; S-024 the 56-bp basis; S-025 counts for the 42 models.
- `stage_tsol`: S-006 composition of the egg count (selected model; UTR junctions separate); S-027 "counts at collapsed loci are
  sums over copies (TSOL18: 4-5 complete units ...)" with the R10 companion; "rows are means per library; rows of different
  studies are not compared".
- `s_genome_collapse`: R13 sentence (245-253 Mb; 190-236 Mb; 122.4 Mb; no single true size).
- `s_other_gene_structures`: S-051 resolved ("0 = measured zero" if a zero mark remains).

## (e) Review issues of this package
<!-- ISSUES:BEGIN -->
- **A-107** (should; old legends all -> all legends; crop: none)
  - Problem (reviewer): Legends are 300-700 words per figure and define marks the figure should define itself (Fig 3B numbers, Fig 4C marker rule, marker shapes 'triangle up, ...'); they carry process words ('read team', 'frozen locus list (membership freeze 1)', 'module 12', 'plotted-data table', 'registry marks').
  - Fix (reviewer): After the figure fixes: cut each legend to what the figure cannot say; remove the process words; 'S1 Data' or the repository path instead of 'plotted-data table'.
  - Instruction: Rewrite after the figures: short, self-contained, only what the figure cannot say; no process words; cross-references as {ref:key}. [legends]
- **S-007** (blocking; old Fig 4 C, D (legend) -> Fig4 legend [copy_number]; crop: none)
  - Problem (reviewer): 'Y69 is a paralogous sequence variant (a difference between copies).' is the general statement that rulings 5 and 12 forbid: it is not limited to the genotypes where Y69 is seen and it does not say that the copy may be absent from, or not represented in, other material. The last sentence of D is circular ('are carried by a copy carrying the two coding differences') and does not say in which genotypes.
  - Fix (reviewer): C: 'In the three genotypes with usable depth Y69 is on a minority of reads, as expected of one copy among several; it was not seen in Peruvian genotype 2 (0/13), the Zambian genomic run (0/12) or the two Zambian egg libraries (0/122, 0/12), so the copy may be absent from, or not represented in, some isolates.' D: 'Reads of the same genotypes, and 3 of 8 reads of Peruvian genotype 2, carry the two coding differences of TSOL16B; the third, synonymous difference of the published sequence is in no read.'
  - Instruction: Use the reviewer's sentences for B and C with the R12 limit 'in the three T. solium genotypes where they are seen'. [legends]
- **S-009** (should; old Fig 4 D -> Fig4 legend [copy_number]; crop: none)
  - Problem (reviewer): The TSOL16B-type bases are on 3 of 8 reads of Peruvian genotype 2, the genotype in which Y69 was not seen. The figure shows it but the legend is silent, and the agreed wording ('the three genotypes where they are seen') is then not exact for TSOL16: the B-type copy is seen in a fourth genotype label.
  - Fix (reviewer): Say it in the legend (see the wording proposed for D) and tell the writers: Y69 is seen in three genotypes, the TSOL16B-type pair in those three and, on 3 of 8 reads, in Peruvian genotype 2.
  - Instruction: Legend: the TSOL16B-type pair in the three genotypes and on 3/8 reads of Peruvian genotype 2. [legends]
- **S-016** (should; old Fig 3 E; Fig S12 B -> Fig3 legend [unit_species]; crop: none)
  - Problem (reviewer): Arm 2 is labelled 'not supported by reads' while 6 and 4 reads at mapping quality >= 20 (24-31 at any mapping quality) span two of its unit junctions and 2 + 2 reads span its intervals. Without an explanation this looks like weak support, not none.
  - Fix (reviewer): Legend: the units of the two arms are near-identical, so reads of arm 1 are placed in arm 2; the decision rests on the arm-specific J sequence (at the inner J, 55 typed reads carry the sequence that the assembly placed at arm 2 and 0 the sequence it placed after arm 1) and on the 25-mers of the two J sequences in the short reads (0.00 against 1.03 copies).
  - Instruction: Legend: near-identical units misplace reads; the decision rests on the arm-specific J sequence (55 against 0) and J 25-mers (0.00 against 1.03). [legends]
- **S-027** (should; old Fig 6 A -> Fig7 legend [stage_tsol]; crop: none)
  - Problem (reviewer): TSOL18 is the highest gene of the whole plot. Its locus is 4-5 collapsed copies, so its count is the sum over copies (the triage made the same point for the exon-coverage null). The legend does not say it.
  - Fix (reviewer): Legend: 'counts at collapsed loci are sums over copies (TSOL18: 4-5 units)'.
  - Instruction: Legend: counts at collapsed loci are sums over copies (TSOL18: 4-5 complete units, with the R10 companion). [legends]
- **S-036** (should; old All legends - -> all legends; crop: none)
  - Problem (reviewer): Status banners, '[CONDITIONAL ...]', '(freeze 2) is pending', 'the draft is a code test' and build notes are still in the legend text. Main legends run to 700-1,000 words and carry methods (window sizes, aligner presets, counting rules) and file provenance ('module 12', 'plotted-data table'). Fig S14B has a stray token ('0 in n700').
  - Fix (reviewer): Strip the build text. Move counting rules to Methods and keep in each legend: what is plotted, every encoding, n, the caveat that the claim needs. Replace 'module NN' by the table number.
  - Instruction: Strip build text; keep what is plotted, encodings, n and the required caveat; methods to Methods; tables by {ref:key}. [legends]
- **S-037** (polish; old Fig 2 C -> Fig5 legend [family]; crop: none)
  - Problem (reviewer): Six gene models are undecided and five are 'oncA-like only'; the reader cannot tell whether the six are among the five.
  - Fix (reviewer): Legend: one sentence on how the six undecided models are counted in the other columns.
  - Instruction: One legend sentence on how the undecided models are counted in the other columns. [legends]
- **S-038** (polish; old Fig 2 B -> Fig5 legend [family]; crop: none)
  - Problem (reviewer): The legend gives the range over the inter-quartile range of rates (0.4-29 %) but not the 95 % bootstrap interval of the central prediction (1-16 %), which is in Fig S3B.
  - Fix (reviewer): Add '(95 % bootstrap interval 1-16 %)' after the central estimate.
  - Instruction: Add '(95 % bootstrap interval 1-16 %)' after the central estimate. [legends]
- **S-039** (polish; old Fig 2 C; text -> Fig5 legend [family]; crop: none)
  - Problem (reviewer): The 12 are ten flatworms and the two mammalian hosts; five have a gene set only and three a genome only.
  - Fix (reviewer): Say '12 other species (ten flatworms and the two hosts)' wherever the number is used.
  - Instruction: '12 other species (ten flatworms and the two hosts)' wherever used. [legends]
- **S-051** (polish; old Fig S14 B (legend) -> FigS20 legend [s_other_gene_structures]; crop: none)
  - Problem (reviewer): A style token ('n700') is left in the legend text.
  - Fix (reviewer): '0 = measured zero'.
  - Instruction: '0 = measured zero' (old panel B is now a table). [legends]
<!-- ISSUES:END -->

## (f) Wording
Consistency rules section 6; CONTRIBUTING 4.5 and 7.4 forbidden words; rulings 10-13 as in (d). Gene and locus italic, protein
roman; species italic (first use in full, then T. / E. only); numbers by `{num:key}` or by a named column of the plotted data.

## (g) Data handover
Numbers that are still marked `# HANDOVER` in a figure script are written as `{num:<key>}` with the key the integration lead will
deliver; until then the legend builder reports them unresolved and the legend status stays "deferred to data handover".

## (h) Acceptance
- `build_legends.py` runs with 0 unresolved `{ref:}` and 0 wording findings; word counts within (a); every abbreviation and every
  encoding not labelled in the figure is defined; each RESPONSE row of WP-LEGENDS filled.
- Read every legend beside its PNG: nothing in the legend that the figure says, nothing missing that a reader needs.
