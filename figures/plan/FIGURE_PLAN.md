# Figure and table plan

Figure editor, 2026-12-12. This plan decides which figures and tables carry the paper, what each must show and
what is left out. It is binding for the figure team together with:

- `figure_plan.tsv` — one row per panel (plot type, axes, encodings, data files, changes, claim, wording).
- `existing_figures_verdict.tsv` — the verdict on each of the 29 existing figures.
- `tables_plan.tsv` — main and supplementary tables.
- `consistency_rules.md` — orders, names, colour-mapped variables and wording for the style team.

Sources read: `reviews/round2/triage/triage_value.md`, `orchestrator_rulings.md`, `triage_final.tsv` (all
`figure_stage` rows and all figure guidance), `triage_feasibility.md`, the round-1 figure points, the reviewers'
figure remarks, `results/integrated/SYNTHESIS.md`, `figure_table_plan.tsv`, and all 29 figure PNGs.

## 1. Decisions in brief

1. **Six main figures, three main tables, 20 supplementary figures, 26 supplementary tables.**
2. **A graphical overview is worth a main slot (Fig 1)**, but only as an evidence map: one concept panel and two
   data-driven panels that define the species set and the libraries. It contains no flow chart of software.
3. The main figures follow the six claims of the triage in the order of the Results: family (Fig 2), TSOL18 locus
   (Fig 3), copy number and differences between copies (Fig 4), gene models (Fig 5), stage (Fig 6).
4. The census, the phylogeny, the structure test, the host-interface panel, the family-agnostic screen and the
   expression heat map are supplementary. The genome-wide translated search has a table and no figure.
5. Of the 29 existing figures: none is kept as it is; 17 are kept with changes (7 split between a main and a
   supplementary figure, 2 moved whole into a main figure, 8 in the supplement only); 1 is merged into another
   figure; 11 are dropped (3 of these replaced by a table, 1 by a new drawing).
6. Counts of gene models across species are **printed, not drawn as bars or colour** in the main text, because the
   paper may not compare family size between species from assemblies.
7. Fig 3 (panels B to E), Fig 4 (all panels in part) and Fig 5 (panels B, C) wait for round-2 results. Section 8
   lists the dependencies and the fallback for each.

## 2. Journal constraints used

| journal | what was checked | constraint | status of the check |
|---|---|---|---|
| PLOS Neglected Tropical Diseases | figure guidelines page, 2026-12-12 | TIFF or EPS only; width 6.68–19.05 cm; height at most 22.23 cm; width at or below 13.2 cm aligns with the text column; 300–600 dpi; file at most 10 MB; text in Arial, Times or Symbol, 8–12 pt; RGB or greyscale; flattened TIFF with LZW compression; all panels of a figure in one file on one page; no figure number, title or caption inside the file; caption title of 15 words or fewer; no limit on the number of figures stated | read from the journal's page |
| Parasites & Vectors | submission guidelines | 85 mm (half page) and 170 mm (full page) wide; at most 225 mm high for figure and legend together; a graphical abstract in landscape format (about 920 × 300 px) | **not verified for this journal**: its guideline page redirected to a sign-in page. The widths come from the standard guidance of another BMC journal, the graphical abstract from an unofficial copy of the guidelines |
| International Journal for Parasitology | guide for authors | — | **not retrieved** (the page did not load). To check before submission: column widths, whether a graphical abstract and highlights are required, and colour charges |

**Envelope adopted** so that one set of files fits all three: figure widths of **85 mm** (single column),
**132 mm** (1.5) or **170 mm** (double); height at most **210 mm**, which leaves room for a legend under the
225-mm rule; smallest text 8 pt at final size; no title inside the figure; one file per figure. Masters are vector
(PDF); TIFF at 600 dpi and EPS are exported from them. In `figure_plan.tsv` the column `width_class` is the class
of the whole figure, and each panel's share of the width is the first sentence of `notes`.

The owner should confirm the target journal before the figures are finalised. If it is International Journal for
Parasitology, the guide must be read first.

Sources: [PLOS NTDs figures](https://journals.plos.org/plosntds/s/figures);
[BMC figure dimensions, as given for BMC Plant Biology](https://bmcplantbiol.biomedcentral.com/submission-guidelines/preparing-your-manuscript);
[Parasites & Vectors journal page](https://link.springer.com/journal/13071).

## 3. The story in six figures

| figure | one-line message | claim | state |
|---|---|---|---|
| **Fig 1** Study design and material | Collapsed copies of a gene are visible in reads as extra depth, minority variants and head-to-tail junctions; these species and these libraries are the evidence. | frame | new; data on disk |
| **Fig 2** The family and where it is found | TSOL18 and TSOL16 belong to a cluster of FnIII-like units found in every taeniid gene set and not detected in 12 other species, with a stated detection limit and three empty outgroup intervals. | 1 (and 5 for the complement) | data on disk |
| **Fig 3** The TSOL18 locus | Reads place TSOL18 in a 5.36-kb unit joined head to tail, beside unit-to-flank and inverted junctions; the unit is conserved in the *T. multiceps* To18 array. | 2, 3 | panel A ready; B to E pending |
| **Fig 4** Copy number and differences between copies | Depth and k-mers give 4–5 complete TSOL18 units and about four TSOL16 copies; the published H69Y and TSOL16B forms sit on a minority of reads in three genotypes and were not seen in other material. | 2, 4 | pending in part |
| **Fig 5** Gene models | Spliced reads support the curated 130-aa TSOL18 model; some annotated models are fragments of one gene on different contigs; most models rest on homology only. | 5 | panel A ready; B, C pending |
| **Fig 6** Stage | TSOL18 is transcribed in eggs; some family members are transcribed in cysticerci; in single libraries of other taeniids the named types are mostly oncosphere-enriched. | 6 | data on disk; drawn after the freeze |

Reading order is the order of the Results proposed by Reviewer 2 and by section 6 of the triage. If the writers
open the Results with the headline instead, Figs 3 and 4 move before Fig 2 without any change to their content.

## 4. Main figures

Every panel is specified in `figure_plan.tsv`. Below: the message, the panels in reading order, what is left out
on purpose, and the wording the figure must respect.

### Fig 1 — Study design and material (double column, about 110 mm high)

**Message.** Several near-identical copies of a gene become one locus in an assembly; reads show them as depth,
minority variants and junctions. The figure then says which species and which libraries the study rests on.

**Is it worth a main slot? Yes**, for three reasons. (i) The readers of these journals are vaccine and field
parasitologists; the paper's logic (collapse, depth, a variant on one read in four) is not familiar to them, and
one schematic saves a page of explanation. (ii) Every claim about copies and isolates depends on which library is
which genotype; Figs 3 and 4 cannot be read without that key. (iii) "Not detected in 12 other species" needs the
species set shown with the kind of data behind each species. The figure is small and has no decoration.
If an editor asks for five figures, panel A becomes the graphical abstract and panels B and C become Table 1 and
Table S1.

| panel | content | built from |
|---|---|---|
| A | Schematic in three tracks: genome with *n* copies of a unit (three arrows and an ellipsis, one copy with a variant mark); assembly with one locus; reads on that locus with depth *n* times single copy, the variant on a minority of reads, and one read joining unit end to unit start | a specification table written by the figure team (`figures/data/fig1_concept_spec.tsv`); drawn with matplotlib patches |
| B | Species × evidence-layer matrix: all species of `consistency_rules.md`, section 1, in canonical order with group brackets; columns for published antigen sequences, gene set in the census, family search of the gene set, family search of the genome, positional comparison, genomic short reads, long reads, RNA-seq, held-out specificity only; counts of libraries beside the markers | manifests and `absence_statement_by_species.tsv`; later the generated accession table |
| C | *T. solium* material: four assemblies; genomic libraries grouped by genotype with single-copy depth as a bar and ticks for "used for depth", "used for read counts at variant sites", "assembly built from it"; RNA-seq libraries per stage group and study | `collapsed_summary.tsv`, `sample_identity.tsv`, `reads_provenance.tsv`, `rnaseq_samples.tsv`, `completeness.tsv` |

**Buildable programmatically.** Panel A is rectangles, arrows and one step line from a table of about 20 rows.
Panels B and C are marker matrices and one bar column read from files. Counts that will appear, all read at draw
time: 4 assemblies; 7 genomic libraries, of which 5 are interpretable for depth (the other two, Peruvian genotype 2
and the Zambian run, give read counts only); 33 RNA-seq runs in 9 stage groups from 4 studies; 26 comparator
RNA-seq runs of 4 cestodes; 14 gene sets in the census plus the GenBank annotation; 5 gene sets used only for
held-out specificity; the cross-species read runs that are in the end used (9 are planned).

**Left out.** Software names and versions, a pipeline flow chart, any result, any TSOL18-specific number.

**Wording.** Panel A is labelled "schematic, not data"; it draws no integer and no order of a real locus; "joined
head to tail", never "tandem array". Panels B and C: "genotype" and accession; Peruvian assemblies by accession.

### Fig 2 — The family and where it is found (double column, about 205 mm)

**Message.** The vaccine antigens belong to one cluster of FnIII-like units that is found in every taeniid gene
set and was not detected in 12 other species; the boundary is a band, the detection limit is stated, and three
array positions are empty in an outgroup.

| panel | content | reads as |
|---|---|---|
| A | Units in the component that holds the prototype units against the single-linkage threshold, taeniid and non-taeniid units as separate lines, for the OAF and the oncA-like group; band at 28–32 bits; marks at 31.8, 29.8 and 29.6 bits; rug of the join levels between named types (55–81 bits) | "what the family is, and where its edge lies" |
| B | Recall against simulated divergence with the expected divergence at the Taeniidae–Hymenolepididae split | "how far the search can see" (beside A) |
| C | Matrix of printed counts: species in canonical order × named types, all OAF models, mixed, oncA-like only, genome search; open marker for "not detected", a third marker for the *M. corti* group; completeness strip | "who has it" |
| D | Three paired strips: the *T. multiceps* array above the bracketed, empty *H. microstoma* interval, for SG001, SG023 and SG129 | "and where it should be, there is nothing" |

**Order of reading.** A and B (top row), C (middle), D (bottom).

**Left out.** The t-SNE embedding (Fig S1): an embedding suggests more separation than a 2-bit boundary allows.
The tree (Fig S5): 3 of 13 predefined clades are stable. The structure test (Fig S4): its outcome is "undecided".
Bars or a colour scale for counts: they would read as family size. Totals for the genome-only *Taenia* species.
Rates per 10,000 genes (Table S4).

**Wording.** "Not detected", never "absent", "restricted" or "taeniid-specific". Not "zero false positives";
held-out specificity is n / n with an upper bound, in Table S5. Recall "below about 30 % (central estimate 5 %)",
never "0.051". "Two shared by *Taenia* and *Echinococcus*, one shared among *Taenia* species". "42 annotated gene
models", never "42 genes". The *M. corti* group is "undecided by sequence and by predicted structure". No
"EG95-type genes in *Taenia*".

### Fig 3 — The TSOL18 locus (double column, about 210 mm)

**Message.** Reads place TSOL18 in a 5,363-bp unit whose copies are joined head to tail; the locus also holds
unit-to-flank ends and inverted flank–unit junctions, and its order is unresolved; the unit and its neighbouring
sequence are conserved in the *T. multiceps* To18 array.

| panel | content | state |
|---|---|---|
| A | Depth per 200 bp along contig_01408 (0–18 kb) for each interpretable library, relative to single-copy depth; unit boundary; the three N positions of the contig; GC track; gene track with the curated TSOL18 model and the H69Y site | ready (existing panel, relabelled) |
| B | Arc diagram on the same axis: one arc per junction, coloured by class (head-to-tail, unit-to-flank, inverted flank–unit), with the copies per haploid genome of each junction | pending: `r2_tsol18_junction_census.tsv` |
| C | Block schematic of the arrangements that fit: two blocks of head-to-tail units; an inverted arrangement as in *T. multiceps*. Outline and hatching only, each row labelled "compatible, not resolved" | pending: model table |
| D | Dot plot of contig_01408 against *T. multiceps* LG5, 18.17–18.27 Mb: unit boundaries, orientation, the *T. solium* flank against the *T. multiceps* spacer; 5,363 against 5,366 bp, 88 % identity | pending: alignment of S1-05 |
| E | The *T. multiceps* array (five direct units, spacer, five inverted units, scaffold gaps) with long reads that span unit junctions | pending and conditional: long-read test |

**Order of reading.** A and B together (data), C (what fits), D and E (the same unit in another species).

**Left out.** The Peruvian 454 library and the Zambian run as depth lines (not usable for depth). Any drawn order
of the *T. solium* locus presented as fact. A copy-number label on the depth axis. The TSOL16 and 45W/Tso31
contigs (Fig S8). Clip clusters judged noise (Table S12).

**Wording.** The figure must show junction evidence of every class and must not depict "a tandem array of five
units" as established. Allowed: "head-to-tail repeated unit", "tandemly repeated unit". "The assembled contig is
a mosaic consensus." The GA IIx library is marked as the library with a GC-linked excess. For *T. multiceps*: no
copy number beyond what its assembly shows unless S2-06 delivers one; never "one TSOL18-type gene" for another
*Taenia*. "A repeated 18K unit predates the divergence of the two species."

**Note on the triage guidance.** S2-14 put "the unit period in *T. solium* and *T. multiceps*" on the copy-number
figure. I place it here, in panel D, because it is a property of the unit and belongs beside the alignment; the
same point allows the locus structure to be "its own figure or the facing panel". The period is also in Table 2.

### Fig 4 — Copy number and differences between copies (double column, about 190 mm)

**Message.** Two methods give 4–5 complete TSOL18 units and about four TSOL16 copies per haploid genome, with
Tso31 at single-copy depth; the published H69Y and TSOL16B forms are on a minority of reads in the three
genotypes with usable depth and were not seen in other material; the whole family is collapsed.

| panel | content | state |
|---|---|---|
| A | Copies per haploid genome for the TSOL18 unit, its flank, the TSOL16 contig, Tso31, the Tso31-like locus L013 and single-copy controls; one point per library, read depth filled and k-mer estimate open; GA IIx flagged | depth ready; k-mers pending |
| B | Cumulative distributions of depth for all genes, genes of large orthogroups, OAF-only, mixed and oncA-like loci | pending: re-join to round-1 loci |
| C | Reads with H69 and with Y69 in every library and material, including Peruvian genotype 2, the Zambian genomic run and the two Zambian egg libraries; counts printed; guides at one in four and one in five | rows of S2-01 pending |
| D | Reads with the A-type and B-type base at the three positions that distinguish TSOL16B, the third (synonymous) with its zero counts | rows of S2-01 pending |
| E | Copies per haploid genome of the 18K, 16K, 45W and Tso31 types in *T. multiceps*, *T. saginata* and *T. asiatica* | pending (S2-06); conditional on the *T. multiceps* positive control |

**Order of reading.** A and B (how many copies; the family as a whole), C and D side by side (differences between
copies), E (other *Taenia* species). Panel E is last so that the letters do not change if it is omitted.

**Left out.** Any integer on the figure ("N = 5", a line at 5, a "best N" label). The likelihood curve of copy
number (text and Table 2). Variants at the other loci (Fig S11). The per-locus plot of all 89 loci (Fig S9).
Fractions for libraries with fewer than 20 reads at the site: these show counts only.

**Wording.** "4–5 complete units per haploid genome"; "about four copies"; "not a head-to-tail repeat of the
assembled contig" for TSOL16 and never "tandem". The GA IIx values appear only as that library. **H69Y must show
the material where it is absent.** "Paralogous sequence variants"; "may be absent from, or not represented in,
some isolates"; never "copies, not alleles", "every isolate". "A copy carrying the two coding differences of
TSOL16B"; never "re-interpreted". "Sequence dosage", never "gene number". No p-values. Panel E compares no
species by a test and is omitted if the *T. multiceps* positive control of S2-06 fails.

### Fig 5 — Gene models (double column, about 170 mm)

**Message.** The curated 130-aa TSOL18 model is supported by spliced reads and the WBPS19 and GenBank models are
not; the L084 locus is half of a gene split across contigs; most family models rest on homology only.

| panel | content | state |
|---|---|---|
| A | TSOL18: curated, WBPS19 and GenBank models as exon tracks; arcs for every intron with unique spliced fragments, one row per stage group, counts printed; true stop and 3'-UTR introns marked | ready (redraw) |
| B | The L084 / L060 pair: L084 as the 3' half of a two-domain 45W/Tso31-type gene, its upstream exons on contig_01079 and contig_08084, the supporting ESTs and the cDNA GU338867; L060 with the single-domain transcript GT892284.1 | pending: S2-03 |
| C | One tile per annotated gene model, in rows for OAF-only, mixed, oncA-like-only models and loci without a gene model; tile colour = evidence class; outline = probable fragment of the same gene; named members labelled | pending: fragment flags |

**Order of reading.** A, B, C.

**Left out.** Egg coverage tracks (mostly genomic DNA; they made the old figure misleading). The "restored"
hybrid models of round 1. Topology cartoons with signal peptides and anchors (Table 3, with "predicted").
Structures for the loci without covered exons (Fig S14 shows only those with support).

**Wording.** "Supported by spliced reads." No "restored" models; no signal-peptide or GPI call for TsM_000120000.
"42 annotated gene models carry OAF units (n probable fragments of the same gene; a lower bound for copies)."
No ranking. "TSO45-4B" only for the 152-aa transcript.

**Fallback** accepted by the triage (R2-33): TSOL18 alone in panel A and panel C; panel B to Fig S14.

### Fig 6 — Stage (double column, about 210 mm)

**Message.** TSOL18 is transcribed in eggs; some family members are transcribed in cysticerci; in single libraries
of other taeniids the genes of the named types are mostly oncosphere-enriched.

| panel | content | state |
|---|---|---|
| A | Unique spliced fragments in egg library 1 against egg library 2 for all multi-exon genes; family models in colour, all four of the strong class labelled; lines at K; inset with the spliced share of exon fragments in egg and cyst libraries | ready |
| B | Heat map of spliced-read support of family gene models across the *T. solium* stage groups, grouped by study, n per column | ready (redraw of a working plot) |
| C | Heat maps for *T. multiceps*, *E. multilocularis* and *E. granulosus*: family genes by rule-based named type, named genes labelled, n per stage and egg-containing libraries in the column heads, one colour scale per species | ready after the freeze |

**Order of reading.** A, B (*T. solium*), then C (other species).

**Left out.** Exon-coverage scatter and detection power (Fig S15). The oncA-like group in the comparators
(Fig S17). The *H. microstoma* block (its two rows are not family genes). TPM values for *T. solium* family genes
with unreliable quantification. Any adult stage of *T. solium*.

**Wording.** "TSOL18 is transcribed in eggs (1,165 and 3,114 unique spliced fragments)"; never "only TSOL18".
"Stool-derived eggs of unknown maturity." Panel C is descriptive: single libraries, no test. *T. multiceps*
oncospheres "hatched"; *E. granulosus* "expressed in activated oncospheres", not "enriched". Stage calls are
transferred to *T. solium* genes only for the 18K and 16K types.

## 5. Supplementary figures

| figure | content | from | state |
|---|---|---|---|
| S1 | Embedding of all FnIII-like units; join levels between named types | figE, panels A and B | ready |
| S2 | Boundary as a sensitivity band: counts over the floor × margin grid; leave-one-unit-out join levels | new, round-2 tables | ready |
| S3 | Recall: leave-one-type-out and leave-one-genus-out; curves per named type and rate basis | figF, panels a and b | ready |
| S4 | Predicted-structure test: *M. corti* candidates undecided; oncA-like units not closer to OAF | fig_structure_delta | ready |
| S5 | Tree collapsed to the stable bipartitions, by genus, named antigens marked | new (replaces the 518-tip tree) | ready data, new drawing |
| S6 | Gene order around the named arrays in taeniid assemblies | figG | ready |
| S7 | Contigs carrying TSOL18, TSOL16 and the Tso31/TSO45 array in the four assemblies | figB, panel b2 | ready |
| S8 | Depth along the TSOL16 contig and the 45W/Tso31 contig (deletion of L013 in Peruvian genotype 1) | fig_read_depth_loci, panels b and c | ready |
| S9 | Copy number of every family locus per library, depth and k-mers | fig_copy_number_overview, panel a | pending |
| S10 | Library diagnostics and the general collapse: GC response, reproducibility, window depth, k-mer spectrum | panel c plus new | pending in part |
| S11 | Read-based variation: heterozygous-looking sites against depth; genotype identity; coding variants at the named loci | fig_read_variants | ready |
| S12 | The 18K unit in all species with an assembled locus; long reads of *T. multiceps*; single-cutter digest | new | pending |
| S13 | Cross-species read-based copy number per library | new | pending; conditional on the positive control |
| S14 | Gene structures with arcs for the other loci with covered exons; mixed-architecture check | figC, rows 2 to 5 | pending in part |
| S15 | Calibration of the egg evidence scale | fig_egg_evidence, panels A and B | ready |
| S16 | RNA-seq quality control | sample_pca_correlation | ready |
| S17 | Comparator stage heat map with all gene classes | fig_family_stage_heatmap | ready after the freeze |
| S18 | Census heat map with the oncA-like row and the host-interface panel | fig1 (permissive and strict) and fig_counts_on_tree | ready after the freeze |
| S19 | Family-agnostic screen | fig_expansion_screen, panels A and B | ready |
| S20 | Expression of the strict adhesion-domain set, one panel per study | fig4 expression | ready after the freeze; priority 3 |

## 6. Verdict on the 29 existing figures

Details and the list of changes for each file are in `existing_figures_verdict.tsv`.

| verdict | n | files |
|---|---|---|
| keep as it is | 0 | — |
| keep with changes, split between a main and a supplementary figure | 7 | figC (Fig 5A, 5B; rest S14), figE (Fig 2A; rest S1), figF (Fig 2B; rest S3), fig_egg_evidence (Fig 6A; rest S15), fig_copy_number_overview (Fig 4B; rest S9, S10), fig_read_depth_loci (Fig 3A; rest S8), fig_family_stage_heatmap (Fig 6C; rest S17) |
| keep with changes, whole into a main figure | 2 | figH (Fig 2D), fig_junction_support_by_stage (Fig 6B) |
| keep with changes, supplement only | 8 | fig1 permissive (S18), fig4 expression (S20), figB (S7), figG (S6), sample_pca_correlation (S16), fig_expansion_screen (S19), fig_read_variants (S11), fig_structure_delta (S4) |
| merged into another figure | 1 | fig_counts_on_tree (into S18) |
| dropped, replaced by a table | 3 | fig1 strict (Table S19), fig2 composition (Table S19), fig_large_family_share (Table S22) |
| dropped, replaced by a new drawing | 1 | phylogeny_r1_tree_figure (Fig S5) |
| dropped | 7 | fig3 architecture schematics, figD variant map, the two `superseded_round0` figures, fig_adhesion_composition, fig_host_identity, fig_species_tree_gains |

Count check: 7 + 2 + 8 kept with changes, 1 merged, 3 + 1 + 7 dropped = 29.

Why the drops, in one line each:

- **fig1 strict**: strict cross-species values may not be shown; superseded counts.
- **fig2 composition** and **fig_large_family_share**: a table says it better; the second invites a comparison of
  family size between species.
- **fig3 architecture**: decorative for a one-paragraph census, and its TSOL18 example is the wrong 151-aa model.
- **figD variant map**: assembly-based isolate variation is withdrawn.
- **phylogeny_r1_tree_figure**: 518 tips cannot be printed; few stable clades; best-profile colours withdrawn.
- **fig_adhesion_composition**, **fig_host_identity**: host-similarity classes and the shared-peptide heuristic
  leave the paper (S3-10).
- **fig_species_tree_gains**: uncorrected CAFE5 nominations and gain counts support no claim.
- **superseded_round0** (two files): superseded rule and tree.

## 7. Tables

Main tables (details in `tables_plan.tsv`):

| table | content | why a table |
|---|---|---|
| **Table 1** | *T. solium* material: assemblies, genomic libraries with material and genotype, RNA-seq libraries by stage | readers must be able to look up what each accession is |
| **Table 2** | Copy number by read depth and by k-mers for the named loci, the family dosage and the genome-wide collapse, per library | exact values with intervals; the figure shows the pattern |
| **Table 3** | Named members: model and evidence, fragment flag, predicted topology, egg evidence, copies, variants, conservation in *T. saginata* and *T. asiatica*, published immunisation and localisation results | descriptive, per member; no ranking |

Numbers that belong in tables and not in figures: counts and rates per gene set (Table S4); held-out specificity
as n / n with an upper bound (S5); recall under every rate basis (S6); stable bipartition counts (S8); the
junction census (S12); read counts at variant sites (S13); the seven large-family ratios (S22); the census counts
and its one comparison (S19); everything about the genome-wide translated search (S23).

Changes to the old plan: the family definitions (old main Table 2) and the claims of the 2024 draft (old main
Table 3) move to the supplement (Tables S19 and S24); the paper is not framed as a correction of the draft.

## 8. Risks

### 8.1 Figures whose message depends on results still pending

| figure, panel | depends on | expected file | if it does not arrive |
|---|---|---|---|
| Fig 3B | junction census with copies per junction (S1-01) | `results/read_based/r2_tsol18_junction_census.tsv`; `r2_tsol18_clip_clusters.tsv` is on disk | arcs carry read counts per library; no copies per junction |
| Fig 3C | the models that fit (S1-01) | a model table from WP2-B (name to be confirmed) | figure team writes the table from the triage wording; still "compatible, not resolved" |
| Fig 3D | alignment of the unit to *T. multiceps* (S1-05, S2-05) | WP2-B, B2 output (name to be confirmed) | minutes of compute; the figure team can produce it from the two sequences |
| Fig 3E | long-read test of the *T. multiceps* array | WP2-B, B2 output (`65_tmul_pacbio_map.sh`) | panel omitted; text says "3 to 12" from the assembly |
| Fig 4A | k-mer estimates (S1-03); joint estimate with a library term (S1-02) | WP2-B, B1 output (name to be confirmed) | depth only; Methods and caption say one method |
| Fig 4C, 4D | Y69 and TSOL16B counts in Zambian and second Peruvian material (S2-01) | new rows of `published_variant_read_support.tsv` | **the figure is not drawn without them**: the ruling requires the material where Y69 is absent |
| Fig 4E, S13 | cross-species copy number (S2-06) | WP2-B, B2 output (name to be confirmed) | panel omitted; loci table to the supplement; no sentence compares species |
| Fig 4B, S9 | dosage re-joined to round-1 loci (S1-18) | regenerated `fig_copy_number_overview_data.tsv`, `family_dosage.tsv` | **not drawn on the round-0 list**; the "52–73 %" may change |
| Fig 5B | L084 re-modelled with cross-contig evidence (S2-03) | WP2-C output under `results/integrated/gene_models/` | reduced form: three units marked as fragments of one gene; panel to Fig S14 |
| Fig 5C, Fig 2C | fragment flags and freeze 2 of the membership table (S2-04, S3-04) | the frozen membership table | Fig 2C can be drawn on freeze 1 (counts do not change); Fig 5C without outlines |
| Fig 6C, S17, S18, S20 | regeneration on the frozen membership (S3-04) | regenerated module tables | not drawn before the three consistency tests pass |
| S10 | k-mer spectrum; collapsed sequence by class (S1-03, S1-07) | WP2-B, B1 output | panel omitted; "mapping-based; not checked against a k-mer spectrum" |
| Table 3 | conservation and published-result columns (S2-18, S2-19) | `results/conservation/` (in progress) | columns left out, not left empty |

The owner ruled on 2026-12-12 that no round-2 item is cut for time, so every file above is expected; the last
column is what happens if a result fails or is inconclusive, not if time runs out.

Two results could change a message rather than a panel. If the joint estimate or the k-mers put TSOL18 outside
4–5, the headline wording changes and Fig 4A follows the table. If the *T. multiceps* positive control does not
return a sensible To18 copy number, Fig 4E is dropped even if the other species are done.

### 8.2 Panels where the honest version is visually unimpressive

| panel | why | what to do |
|---|---|---|
| Fig 2D (empty outgroup intervals) | the result is that nothing is there | keep, thin (three strips of about 35 mm); the emptiness is the message |
| Fig 2C (count matrix) | a drawn table | keep as a matrix; do **not** turn it into bars or a heat map to make it livelier |
| Fig 3C (compatible models) | two outline cartoons, "not resolved" | keep small, in outline; never promoted to a graphical abstract |
| Fig 4C, 4D rows with 0 / 12 or 0 / 13 reads | a bar of 12 reads beside one of 160 | counts printed; no fraction marker below 20 reads; rows at full height |
| Fig 6A (egg evidence) | two libraries that are mostly genomic DNA; four family points | keep single-column; the inset states the composition |
| Fig 6C (comparators) | single libraries per stage | n = 1 in every column head; no summary statistic drawn |
| Fig S4 (structure) | the verdict is "undecided" | supplement, as decided |
| Fig S5 (tree) | collapsed to stable groups it is a comb | supplement, small; Table S8 carries the result |
| Fig S2 (boundary grid) | flat lines for *Taenia* | may become Table S5 only |
| Fig 4E (cross-species) | GA II libraries for *T. saginata*, perhaps wide intervals | show intervals; drop the panel rather than overstate |
| Genome-wide collapse (15–17 %; 190–236 Mb) | a pair of numbers | Table 2 and one histogram in Fig S10; no main panel |
| Large-family share, census composition, held-out specificity | counts | tables (S22, S19, S5) |

### 8.3 Other risks

- **Stale inputs.** Five existing figures are drawn from tables with 55 OAF gene models where the rule gives 42
  (S3-04). The census heat map shows 40 / 53 / 65 / 72, the composition figure 167 strict genes.
- **Withdrawn labels still in figure data**: "TSO45-4B" (figB, figD), best-profile type labels (stage heat map,
  tree), "EG95-type" for *Taenia* arrays (figG), "fixed differences" and "isolate" (fig_read_variants),
  "tandem-unit junction" (fig_read_depth_loci), "adhesome", "surface", "no host homologue" (module 08 and 09
  figures), "Taeniidae-restricted" (expansion screen). The verdict table lists them per file.
- **Species order.** The positions of *T. ovis*, *T. hydatigena*, *T. pisiformis* and *T. crassiceps* are not
  estimated in this study (`consistency_rules.md`, section 1); an author must confirm them once.
- **Journal.** Only the PLOS rules were read from the journal itself (section 2).
- **Height.** Fig S6 (synteny) and Fig S17 (all comparator genes) exceed a page as now drawn and must be split or
  compressed.

## 9. Where this plan departs from earlier guidance

| guidance | this plan | reason |
|---|---|---|
| Triage, section 6: five main figures | six: an overview is added as Fig 1 | section 4, Fig 1 |
| S2-14 (c): unit period on the copy-number figure | in Fig 3D and Table 2; Fig 4E is the cross-species copy number | the period is a property of the unit |
| Old plan: Fig 3 = tree + locus map | tree to Fig S5 (new drawing); locus map to Fig S7 | R2-34, R2-35; few stable clades |
| Old plan: Fig 5 = the whole egg-evidence figure | only its spliced-read panel, in Fig 6A | the claim rests on spliced fragments (S3-16) |
| R2-36: census heat map regenerated | permissive layer only, merged with the tree-ordered version | strict cross-species values may not be shown |
| Old plan: Fig S15 large-family share, S4 composition, S2 host identity, S9 composition, S1 species tree | tables or dropped | sections 6 and 7 |
| Old plan: host-interface panel as its own figure (S17) | rows of Fig S18 | R2-36 asks for the rows below the adhesion families |
| Old plan: main Tables 2 and 3 | supplementary | census is context; no framing as a correction |

Open points for the owner or the writers: the target journal; the order of Figs 2 to 4 if the Results open with
the headline; whether Fig S20 is worth keeping.
