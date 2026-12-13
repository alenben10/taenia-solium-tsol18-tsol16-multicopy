# Scientific review of the figures, legends and tables

Reviewer: independent scientific reviewer (parasitology, genome biology). Date: 2026-12-13.
Reviewed state: the build of 2026-12-12 22:22–22:24 (`figures/final/`, `figures/draft/`, `figures/graphical_abstract/`,
`figures/legends.md`, `tables/draft/Table1–3.md`). The final integration had not rebuilt anything when this was
written, so every remark is about that build. All 26 figures and the graphical abstract were opened and read
without their legends first. Issues are in `issues.tsv` (S-001 to S-053: 7 blocking, 29 should, 17 polish).

## 1. Verdict

The set is close. Figs 3 and 4 carry the paper and are honest about what is not resolved: the flank at twice
single-copy depth is shown, the junction classes are all drawn, the arrangement is labelled "compatible, not
resolved", the second arm of the *T. multiceps* assembly is grey and labelled as not supported by reads, the
libraries where Y69 was not seen are rows of the figure, and no integer or p-value appears anywhere. I found no
figure that draws a tandem array of five units, no "absent", and no range that ends at a GA IIx value in a main
figure.

It is not ready, for three reasons.

1. **The figures and tables are one ruling behind.** Rulings 10, 11 and 13 of today are not yet in them: the
   headline estimate 4.3 (3.6–5.2) is in neither Fig 4A nor Table 2; Fig 4E does not exist; the k-mer genome size
   is in no table or figure; Fig S13 is still a "code test" without its caveat (S-001 to S-005).
2. **Fig 6A counts on a gene model that Fig 5A shows to be wrong**, and this changes what the figure says about
   the second vaccine antigen. Of the 4,279 fragments quoted for *TSOL18*, 4,008 lie on a 3′-UTR intron that
   the WBPS19 model happens to annotate. *TSOL16A* has 185 fragments on the equivalent intron, which its
   annotation lacks, and is therefore drawn at (1, 0) as "spliced, one library" (S-006).
3. **Two legend sentences state what the rulings forbid** (S-007), and the counts printed in Fig 4C and 4D do
   not follow the counting rule their legend names (S-008).

None of these needs a new analysis. All numbers needed are on disk.

## 2. Rating per figure and table

| item | rating | reason in one line | issues |
|---|---|---|---|
| Fig 1 | ready after listed fixes | *T. hydatigena* run was used, legend says it was not | S-020, S-029, S-049 |
| Fig 2 | ready after listed fixes | third title of D overstates; A draws a cliff where the result is a 2-bit band; C reads as family size | S-017, S-018, S-019, S-037 to S-039 |
| Fig 3 | ready after listed fixes | the strongest figure; three labels and one explanation missing | S-014, S-015, S-016, S-040, S-041 |
| Fig 4 | ready after listed fixes (three blocking) | headline estimate not drawn; panel E missing; legend wording; counting rule | S-001, S-003, S-007 to S-013, S-042, S-050, S-053 |
| Fig 5 | ready after listed fixes | the corrected *TSOL18* model cannot be seen in panel A | S-022 to S-025 |
| Fig 6 | **needs redesign** | counting basis of A; B sums over unequal n; C is the weakest evidence in the largest panel | S-006, S-026, S-027, S-028, S-048 |
| Graphical abstract | **needs redesign** | accurate but generic: no organism, gene or result | S-021 |
| Fig S1 to S5 | ready | polish only | S-043 to S-046 |
| Fig S6, S8, S9, S15, S16, S17, S20 | ready | no issue of substance | – |
| Fig S7 | ready | deserves a place in or beside Fig 3 | S-034 |
| Fig S10 | ready after listed fixes (one blocking) | k-mer spectrum panel missing; one range ends at GA IIx | S-005, S-052 |
| Fig S11 | ready after listed fixes | the TSO45-3A/5A result is hidden | S-035 |
| Fig S12 | ready after listed fixes | same explanation as Fig 3E | S-016 |
| Fig S13 | **needs redesign** | two quantities on one axis; contradicts Fig 3E as drawn; caveat absent | S-004 |
| Fig S14 | ready after listed fixes | stray token in the legend; panel A is the evidence for S-006 | S-051 |
| Fig S18 | ready after listed fixes | selectins "0" in human; OAF rows coloured by rate | S-033 |
| Fig S19 | ready | one key entry | S-047 |
| Table 1 | ready after listed fixes | how genotypes were assigned | S-030, S-013 |
| Table 2 | ready after listed fixes (two blocking) | headline estimate and k-mer genome size missing | S-002, S-005, S-031 |
| Table 3 | ready after listed fixes | published-result columns, Tsol15 row, *TSOL16A* egg class | S-032, S-006 |

## 3. Violations of the rulings

| ruling | where | what | issue |
|---|---|---|---|
| 10 (4.3, 3.6–5.2 always with the Illumina-only 5–7 and 4–7) | Fig 4A and legend; Table 2 | neither number set is shown; other joint estimates are (4.6, 3.6–5.9; 5.6, 4.0–7.8) | S-001, S-002 |
| 11 (cross-species copy number included, with the caveat) | Fig 4E; Fig S13 and legend | panel absent; legend text "conditional"; caveat absent; "two libraries" is not true for *T. multiceps* (one short-read run) | S-003, S-004 |
| 13 (245–253 Mb beside 190–236 Mb and 122.4 Mb) | Table 2; Fig S10 | k-mer value absent; "not checked against a k-mer spectrum" printed twice | S-005 |
| 5 and 12 (variants limited to the genotypes where seen) | Fig 4 legend, C and D | "Y69 is a paralogous sequence variant (a difference between copies)" without limits | S-007 |
| 12 (TSA18 forms are not copies within the sample) | no figure or evidential table | the negative result that limits the claim is shown nowhere | S-053 |
| 4 and 10 (no "tandem array") | plotted-data table of Fig 4 | target identifier `TSOL18_tandem_unit` in a file readers receive | S-050 |
| triage section 8 (no orthology between named types; no family size from assemblies) | Fig 2D third title; Fig S18 OAF rows; Fig 2C | "18K type loci shared by *Taenia* and *Echinococcus*"; colour scale on OAF counts; count column read as size | S-017, S-033, S-019 |

Not violated, checked on every figure: no integer copy number; no p, q or z value; "not detected" for zero counts
(with the exception of Fig S18, S-033); n = 1 printed for single libraries; ranges labelled as ranges; GA IIx
drawn only as that library (exception: one annotation in Fig S10D, S-052); "schematic, not data" on Fig 1A;
"compatible, not resolved" on Fig 3C; arm 2 of *T. multiceps* labelled in Figs 3D, 3E and S12.

## 4. Spot checks, figure against source

| figure, panel | value in the figure | source file | value in the source | result |
|---|---|---|---|---|
| Fig 1C, depth bars | 9.3, 32.2, 5.3, 21.4, 15.4, 4.1, 0.4 | `results/read_based/collapsed_summary.tsv`, `baseline_all` | 9.251, 32.226, 5.346, 21.432, 15.434, 4.107, 0.429 | agrees |
| Fig 1B, *T. multiceps* short-read runs | 1 | `r2_xsp_kmer_qc.tsv` | one run (SRR3103080) | agrees |
| Fig 1B, *T. hydatigena* reads | none; "not used" | `team_reads_locus.md`, result 10 | SRR13396652 used for the haplotig test | **disagrees** (S-020) |
| Fig 2A, units at 32 bits | taeniid about 500, non-taeniid 0 | `Fig2_data.tsv` (boundary linkage) | 498 and 0; 2,416 and 2,402 at 30 bits | agrees |
| Fig 2B, recall at 3.0 | about 10 % | `Fig2_data.tsv` | 10.5 % (6.6–15.6) | agrees |
| Fig 2C, all OAF models; mixed; oncA-like only | 42, 59, 71, 86; 3, 6, 6, 5; 15, 64, 41, 84 | `results/integrated/antigen_family_counts_by_species.tsv` | the same | agrees |
| Fig 2D, loci in the third strip | title names 18K type loci | `Fig2_data.tsv`, panel D | SG129: 22 unnamed, 1 of the 18K type, *T. multiceps* only | title overstates (S-017) |
| Fig 3B, head-to-tail junction | 5.29 (3.64–8.01) | `r2_tsol18_junction_census.tsv`, HT, SRR646564, split reads | n = 83; 5.294 (3.64–8.01); read pairs 7.28 (4.79–11.87) | agrees; second value not shown (S-014) |
| Fig 3E, reads per junction, arm 2 | 0, 6, 4, 0, 0, 0 | `Fig3_data.tsv` | MAPQ ≥ 20: 0, 6, 4, 0, 0, 0; any MAPQ: 0, 24, 31, 24, 22, 7 | agrees; needs explanation (S-016) |
| Fig 4A, unit, per library | 4.1, 6.5, 4.0, 4.5, 5.7; k-mers 7.3, 4.5, 6.0 | `Fig4_data.tsv`; Table 2 | 4.10, 6.47, 3.97, 4.53, 5.67; 7.32, 4.50, 6.00 | agrees |
| Fig 4A, joint ticks | about 4.6 and 5.6 | `r2_copy_number_supported_sets.tsv` | 4.59 (3.59–5.87) depth; 5.59 (4.04–7.76) k-mers; **4.28 (3.56–5.20) depth + Y69 fraction** | drawn values agree; the ruled value is not drawn (S-001) |
| Fig 4C, Y69 | 8/30, 53/238, 5/18, 22/78, 20/82, 0/13, 0/12, 0/122, 0/12; "no base-quality filter" | `r2_variant_counts_summary.tsv` | with filter: 8/30, 53/238, 5/18, 22/78, **19/77**, 0/13, 0/12, 0/122, 0/12; without: 8/39, 53/240, 6/20, 22/79, 22/81, 0/16, 0/12, 0/124, 0/12 | **label and one row disagree** (S-008) |
| Fig 4D, T37M, mate-pair | 19/68 | `r2_fig_variant_fractions.tsv` | 19/65 | **disagrees** (S-008) |
| Fig 5A, egg arcs | 271; 3,264; 0; 0; 4,008; 440 | `results/integrated/gene_models/model_intron_evidence.tsv` | 26 + 245; 1,175 + 2,089 (pooled 3,265); 0; 0; 1,139 + 2,869; – | agrees (3,264 against 3,265) |
| Fig 5C, classes over 92 tiles | 13, 8, 8, 33, 15, 15 | `Fig5_data.tsv`, panel C | the same; for the 42 OAF models 10, 6, 6, 11, 4, 5 | agrees; "most homology only" is not what it shows (S-025) |
| Fig 6A, *TSOL18* | 1,165 and 3,114 | `model_intron_evidence.tsv`, WBPS19 introns | 26 + 0 + 1,139 and 245 + 0 + 2,869 | agrees; composition not stated (S-006) |
| Fig 6A, *TSOL16A* | 1 and 0 | `FigS14_data.tsv` | coding introns 0 and 1; 3′-UTR intron 5,801–5,879: 185 | agrees with its rule; understates (S-006) |
| Fig S13, *T. multiceps* 18K loci | 0.95 each | `r2_xsp_named_type_copy_number.tsv` | 0.79 each (sum 9.5; null 10.9–13.2) | **disagrees** (S-004) |
| Fig S10D, collapsed share | 15.0–17.2 % | Table 2 | 15.0, 17.2 (GA IIx), 15.2, 15.3, 16.4 | range ends at GA IIx (S-052) |
| Fig S18, selectins, human | 0 | `config/adhesion_families.tsv` | family defined by an InterPro entry and a name route, not scored | "0" should be "not assessed" (S-033) |

## 5. The set as a narrative

**What a reader who only looks at figures takes away, in order.** Fig 1: copies collapse, reads show them, here
is the material. Fig 2: a family in taeniids, not detected elsewhere, with a detection limit. Fig 3: the *TSOL18*
unit is at four to five times depth, its flank at two; junctions; a conserved unit in *T. multiceps*. Fig 4: copy
numbers; Y69 on a quarter of reads in some material, none in other. Fig 5: gene models. Fig 6: eggs. That is the
paper's story, and the order works if the Results open with the family. If they open with the headline, as the
triage's headline does, Figs 3 and 4 should come second and third, before the family (the plan already allows
this without a change of content). I recommend that order: the family figure is the weakest of the first four
and the locus figure the strongest.

**Strong evidence that is under-weighted.**

- The corrected *TSOL18* gene model. It is a 5-bp acceptor shift with 3,264 fragments against 0, and Fig 5A
  cannot show it at its scale (S-022). It needs an inset.
- "One locus in each of four assemblies" is the first clause of the headline and is in Fig S7 only (S-034).
- The control that makes a minority variant a difference between copies rather than between pooled cysts is in
  Fig S11A only (S-010). A referee will ask for it at Fig 4C.
- The TSO45-3A/5A-type copy that is on 13–44 % of reads in four libraries and nearly missing from one genotype
  is the best evidence that copy content differs between genotypes, and it is 3 of 50 columns in Fig S11C (S-035).
- *TSOL16A* in eggs: 185 spliced fragments, not shown as such (S-006).

**Weak evidence that is over-weighted.**

- Fig 6C: one library per stage, and the named-type models of *T. multiceps* are almost all flagged split or
  disrupted. It is the largest panel of a 210-mm main figure (S-028).
- Fig 2B: a simulation that was not calibrated against real pairs sits in the top row of a main figure. It is
  needed for the "detection limit" clause, so it stays, but it could be half its size.
- Fig 2C: counts of annotated models per species. The column "all OAF models" will be read as family size
  whatever the legend says (S-019).

**Recommended changes to the set.**

1. Order: Fig 1, then the locus (now Fig 3), copy number (Fig 4), family (Fig 2), gene models, stage.
2. Fig 3: add a four-row strip from Fig S7 above panel A (one *TSOL18* locus per assembly).
3. Fig 4: draw panel E (ruling 11); add Fig S11A as a small panel beside C and D; draw the ruled joint estimate.
4. Fig 5A: add the acceptor inset; print a one-line score per model.
5. Fig 6: recount panel A on the selected models, label *TSOL16A*; normalise panel B per library; replace panel C
   by a per-type sum and move the per-gene heat map to Fig S17. The figure then needs about 120 mm.
6. Fig S13: split into "copies of the 18K unit" (with the *T. multiceps* long-read and assembled values as
   reference marks) and "read copies per assembled copy".
7. Graphical abstract: schematic at the left, one real depth step of contig_01408 at the right, with the gene,
   the species and the three observations.
8. No figure needs to be merged or dropped. Fig S20 can go if space is short; nothing depends on it.

**Graphical abstract.** Nothing in it is wrong. It is the concept panel alone, and alone it says nothing about
this study; it also shows a single array between two single-copy flanks, which is the arrangement the reads
exclude for *TSOL18* (S-021).

## 6. Per-figure notes (main figures)

**Fig 1.** Five-second reading: design and material; as planned. Panel A is clearly a schematic. Panel B is the
right way to show what "not detected in 12 species" rests on. The legend is wrong about the *T. hydatigena* run
(S-020). An untested position (*M. corti*) and a position not examined are both an empty cell (S-049).

**Fig 2.** Five-second reading: the family has an edge near 32 bits, is in taeniids, and three outgroup intervals
are empty; as planned. The edge is drawn sharper than it is: the dashed line falls from 2,402 to 0 between two
grid points that come from two tables (S-018). The third strip of D is titled as if 18K-type loci were shared
with *Echinococcus*; 22 of its 23 loci are unnamed and the one 18K-type locus is in *T. multiceps* only (S-017).
Held-out specificity (0 / 2,509, at most 0.12 %) is not in the figure or its legend. Panel D is good: the empty
interval with its genes drawn is more convincing than any statistic.

**Fig 3.** Five-second reading: unit at about four to five times depth, flank at two, GC flat, junctions of four
classes, one arrangement that fits, the same unit in *T. multiceps*; as planned, and nothing is drawn as resolved.
Missing: which library the junction numbers come from and why 5.3 head-to-tail junctions fit 4–5 units (S-014);
a label on the flank (S-015); why 6 and 4 reads on arm 2 are not support (S-016).

**Fig 4.** Five-second reading of A: *TSOL18* four to six, flank two, *TSOL16* four to five, *Tso31* one. Of C:
Y69 on a quarter of reads in five libraries and on none of 122 in Zambian eggs. Both are the planned messages.
The grey bars are labelled as ranges and the error bars as intervals; the two are distinguishable. What is wrong
is which joint estimate is drawn (S-001), the missing panel E (S-003), two legend sentences (S-007) and the
counting rule (S-008). The *Tso31*-like marks at 0.2 are the deletion and are not labelled (S-011). Panel B gives
no number and does not relate 88 loci to 42 gene models (S-012).

**Fig 5.** Five-second reading of A: many reads in eggs, almost none in cysticerci; three models. It does not
say which model is right (S-022). Panel B is honest ("no RNA-seq read spans the join") but is not self-contained
(S-024). Panel C is clear; its counts contradict the planned sentence "most models rest on homology only" (S-025).

**Fig 6.** Five-second reading of A: *TSOL18* is the most spliced gene in the egg libraries and three other family
models are in the strong class; the inset shows that the libraries are mostly genomic DNA. That is the planned
message and the inset is exactly the control a referee wants. The count behind it is the problem (S-006). Panel B
reads as a replicated time course; it is sums over 1 to 6 libraries (S-026). Panel C: see section 5.

## 7. Legends

- Wording: I searched all legends for the forbidden terms of the triage (absent, restricted, specific, tandem
  array, isolate, alleles, population, diversity, enriched, adhesome, candidate, target, restored, significant,
  p-values). The only findings are the two sentences of S-007 and "no candidate in … kb" as a label for an empty
  interval, which is acceptable. Gene names are italic and proteins roman, with one exception (S-048).
- Content: every encoding and abbreviation I looked for is defined. The legends are too long for any of the
  three journals and mix methods and file provenance into the description (S-036). Build banners, "conditional"
  and "pending" sentences and one style token are still in the text (S-036, S-051).
- Missing from legends: the ruling-10 sentence (Fig 4); the composition of the egg count (Fig 6); the relation of
  loci to gene models (Fig 4B); the explanation of reads on arm 2 (Fig 3E, S12B); the caveat of ruling 11
  (Fig S13); held-out specificity with its bound (Fig 2).
- Numbers: legends and figures agree wherever I compared them, apart from the counting rule of Fig 4C and 4D.

## 8. Tables

**Table 1** carries what a reader needs to look up a library. It must say how a genotype was assigned, because
three libraries of one BioSample carry three genotype labels (S-030), and it should footnote the Zambian genomic
run (S-013).

**Table 2** has the per-library values with their intervals and names the library set of every summary, which is
right. It lacks the ruled headline estimate and the supported sets (S-002), the k-mer genome size (S-005), the
share of OAF loci above the threshold and the junction-based numbers (S-031). Four kinds of interval share one
column layout; twelve rows are "not applicable" in five of seven columns.

**Table 3** is descriptive and unranked, as required. It lacks the published immunisation and localisation
results that the triage makes a condition of the member table, a row for Tsol15, a k-mer column, and a
consistent rule for topology calls on incomplete models; the egg class of *TSOL16A* follows the count criticised
in S-006 (S-032).

## 9. What I could not verify

- The figures after the final integration: nothing had been rebuilt when I finished (build of 22:22 reviewed).
- Plotted values were compared with the plotted-data tables and with module tables, not measured from pixels.
- I did not re-derive any read count, depth or k-mer estimate from alignments.
- Whether the *T. multiceps* positive control "passed" is the orchestrator's ruling; I checked only how it is
  drawn. The per-locus values differ between two of the read team's tables (0.95 against 0.79) and I do not know
  which is right.
- Which of the two variant-count tables is correct for the mate-pair library (20/82 or 19/77).
- Supplementary tables other than a search of S13 and S15 for the TSA18 result; the DOCX renderings of the
  tables; Fig S9 row by row; the tip composition of Fig S5.
- Journal limits for legend length and figure count (the plan itself marks two of three journals as unverified).
