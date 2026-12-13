# Consistency rules for all figures and tables

Written by the figure editor on 2026-12-12 for the style team. These rules follow from the story fixed in
`reviews/round2/triage/triage_value.md` (sections 6 to 8), `reviews/round2/triage/orchestrator_rulings.md` and the
synonym and wording tables in `results/integrated/gene_models/`. They say **what must be the same everywhere**:
orders, names, which variables need one colour mapping, and words. They do not choose colours, fonts or sizes.

A rule marked **binding** comes from a triage ruling. A rule marked **editor** is my decision and can be changed
by the style team as long as it is changed everywhere.

## 1. Species: canonical order, groups and display names

One order, used on every axis, legend and table that lists species. Rows read top to bottom, columns left to right.

| # | group | species (display name, italic) | tag in data files | what exists for it | note |
|---|---|---|---|---|---|
| 1 | *Taenia* | *Taenia solium* | `tsol_wbps` (gene set), `tsol_gb` (GenBank annotation), `tsol_mex`, `tsol_hua`, `tsol_pun` (assemblies) | everything | sub-rows in the order: WBPS19 gene set; GenBank annotation; then assemblies by accession (see section 2) |
| 2 | *Taenia* | *Taenia saginata* | `tsag` | gene set, genome, reads (if S2-06) | |
| 3 | *Taenia* | *Taenia asiatica* | `tasi` | gene set, genome, reads (if S2-06) | |
| 4 | *Taenia* | *Taenia multiceps* | `tmul` | gene set, genome, RNA-seq, short and long reads | reference for array positions |
| 5 | *Taenia* | *Taenia ovis* | none | published sequences only (To18, To16, To45W) | appears only where published sequences are shown |
| 6 | *Taenia* | *Taenia hydatigena* | `thyd` | genome search only | no totals shown (S1-17) |
| 7 | *Taenia* | *Taenia pisiformis* | `tpis` | genome search only | |
| 8 | *Taenia* | *Taenia crassiceps* | `tcra` | gene set and genome | |
| 9 | other Taeniidae | *Hydatigera taeniaeformis* | `htae` | gene set, genome | |
| 10 | other Taeniidae | *Echinococcus multilocularis* | `emul` | gene set, genome, RNA-seq | |
| 11 | other Taeniidae | *Echinococcus granulosus* | `egra` | gene set, genome, RNA-seq | |
| 12 | other cestodes | *Hymenolepis microstoma* | `hmic` | gene set, genome, positional comparison, RNA-seq | |
| 13 | other cestodes | *Hymenolepis diminuta* | `hdim`, `hdim_wbps` | gene sets, genome | |
| 14 | other cestodes | *Hymenolepis nana* | `hnan` | gene set, genome | |
| 15 | other cestodes | *Dipylidium caninum* | `dcan` | genome search only | always with the mark "after removal of 659 contigs of *T. multiceps* sequence" |
| 16 | other cestodes | *Moniezia expansa* | `mexp` | genome search only | |
| 17 | other cestodes | *Mesocestoides corti* | `mcor` | gene set, genome | carries the third state "undecided" (section 3) |
| 18 | other cestodes | *Schistocephalus solidus* | `ssol` | genome search only | |
| 19 | trematodes and monogeneans | *Schistosoma mansoni* | `sman` | gene set | |
| 20 | trematodes and monogeneans | *Fasciola hepatica* | `fhep` | gene set, held-out specificity only | |
| 21 | trematodes and monogeneans | *Gyrodactylus salaris* | `gsal` | gene set, held-out specificity only | monogenean |
| 22 | free-living flatworms | *Schmidtea mediterranea* | `smed` | gene set | |
| 23 | free-living flatworms | *Macrostomum lignano* | `mlig` | gene set | "95 % identity clusters" in the caption, not in the label |
| 24 | outgroups | *Capitella teleta* | `ctel` | gene set, held-out specificity only | |
| 25 | outgroups | *Lottia gigantea* | `lgig` | gene set, held-out specificity only | |
| 26 | outgroups | *Magallana gigas* | `mgig` | gene set, held-out specificity only | |
| 27 | hosts | *Homo sapiens* | `hsap` | gene set | methodological control only |
| 28 | hosts | *Sus scrofa* | `sscr` | gene set | methodological control only |

Rules.

- **Order within the study's species tree** (binding in the sense that it is the tree of this study): the
  OrthoFinder topology is ((*H. taeniaeformis*, (*T. solium*, (*T. multiceps*, (*T. saginata*, *T. asiatica*)))),
  *Echinococcus*). The order above is one rotation of it that puts the focal species first and keeps the three
  human-infecting *Taenia* species next to each other.
- **Not placed by this study** (editor): *T. ovis*, *T. hydatigena*, *T. pisiformis*, *T. crassiceps*, and the
  relative order of *Dipylidium*, *Moniezia* and *Hymenolepis*. Their positions here are a fixed convention, not a
  result. Before the figures are final, an author must check them against a published taeniid phylogeny and either
  confirm the order or change it once, everywhere. No figure draws a branch for these species.
- **The "12 other species"** in which no member was called are rows 12 to 19, 22, 23, 27 and 28. Rows 20, 21 and
  24 to 26 are the five gene sets used only for held-out specificity; a figure that lists them must label them so.
- **Group names** (fixed wording): "*Taenia*", "other Taeniidae", "other cestodes", "trematodes and monogeneans",
  "free-living flatworms", "outgroups", "hosts". The data files say "Taeniidae", "other cestode", "trematode",
  "monogenean", "free-living", "lophotrochozoan outgroup", "host": map them, do not print them.
- **Display names** (editor): italic binomial. Only *Taenia* and *Echinococcus* are abbreviated to an initial
  ("*T. solium*", "*E. granulosus*"), after the first full use in the caption. Every other genus is written in full
  in every figure, because "H." would stand for *Hydatigera*, *Hymenolepis* and *Homo*, "M." for *Mesocestoides*,
  *Moniezia*, *Macrostomum* and *Magallana*, and "S." for *Schistosoma*, *Schmidtea*, *Schistocephalus* and *Sus*.
  The existing figures use "H. taeniaeformis", "H. microstoma" and "H. sapiens" side by side; this must go.
- **Never printed**: four-letter tags (`tsol_wbps`, `tmul`), contig prefixes (`pathogen_TSM_`), orthogroup node
  names (N7).
- A species with zero calls is drawn, not omitted.

## 2. *T. solium* material: assemblies, genomic libraries, genotypes

### Assemblies (fixed order and names)

| order | display name | note |
|---|---|---|
| 1 | WBPS19 (PRJNA170813) | reference assembly and gene set; Mexican reference genotype |
| 2 | GCA_001870725.1 | same Mexican genotype as the reference |
| 3 | GCA_002082475.1 | Peruvian material; by accession only |
| 4 | GCA_002221735.1 | Peruvian material; by accession only; not independent of the third |

Never "Huancayo", "Puno", "pooled Peru" or "TsM (Mexico)" as assembly labels: the provenance of the Peruvian
assemblies is not verifiable (C20, R2-29). Both BioProjects of the Mexican genome are given in Table 1, not on
figures.

### Genomic libraries (fixed order, names and membership of the library sets)

| order | display label | run | platform | genotype | in "five interpretable libraries" | in "three Illumina libraries" | drawn as |
|---|---|---|---|---|---|---|---|
| 1 | Mexican reference genotype, 454 Titanium | SRR522869 | 454 GS FLX Titanium | Mexican reference genotype | yes | no | depth and read counts |
| 2 | Mexican genotype A, GA IIx | SRR524725 | Illumina GA IIx | Mexican genotype A | yes | yes | depth and read counts; always flagged "GC-linked excess at the TSOL18 locus" where TSOL18 depth is shown |
| 3 | Mexican pool, 454 GS20 | SRR522868 | 454 GS20 | pool of genotypes | yes | no | depth and read counts; "pool" in the label |
| 4 | Peruvian genotype 1, HiSeq paired-end | SRR646564 | Illumina HiSeq 2000 | Peruvian genotype 1 | yes | yes | depth and read counts |
| 5 | Peruvian genotype 1, HiSeq mate-pair | SRR650708 | Illumina HiSeq 2000 | Peruvian genotype 1 | yes | yes | depth and read counts |
| 6 | Peruvian genotype 2, 454 | SRR644531 | 454 GS FLX | Peruvian genotype 2 | no | no | read counts at variant sites only; never a depth value |
| 7 | Zambian genomic run | SRR14668031 | Illumina MiSeq | Zambian material | no | no | read counts at variant sites only |
| 8, 9 | Zambian egg library 1, 2 | SRR14668032, SRR14668033 | BGISEQ-500 | Zambian material | no | no | fragment counts at variant sites; label says "RNA-seq library, mostly genomic DNA" |

- "The three genotypes with usable depth" are the Mexican reference genotype, Mexican genotype A and Peruvian
  genotype 1 (binding, S2-01). The two Peruvian HiSeq libraries are one genotype.
- **Every range printed on a figure or in a caption names its library set**: "three Illumina libraries" or "five
  interpretable libraries" (binding, S3-05).
- "Genotype" and the accession, never "isolate", for material of unknown origin (binding). "Mexican" and
  "Peruvian" label genotypes; no figure sets Mexico against Peru as geography.
- A library that is not usable for depth is never drawn as a depth point or line, not even in grey, in a main
  figure.

## 3. Family types: canonical order and names

### Groups (binding names, owner-confirmed)

- "FnIII-like oncosphere-antigen family", abbreviated "OAF" after first use.
- "oncA-like FnIII group".

Two named groups, not one family. Never "TAF" (except once in the text as the name of González et al. 2007),
"antigen family", "OAF core family", "oncosphere-antigen FnIII family (profile)", `taeniid_onco_antigen`,
"OAFhtA", "OAF95" or any other profile label.

### Order of types in every legend, axis and table

| order | display name | long form for the first use in a caption | applies to |
|---|---|---|---|
| 1 | 18K type | 18K type (TSOL18, To18, Tm18, TSA-18) | units and gene models of *Taenia* |
| 2 | 16K type | 16K type (TSOL16, To16, Tm16, TSA16) | *Taenia* |
| 3 | 45W type | 45W type (TSOL45 / TSO45, To45W, TSA-9); units "45W d1", "45W d2" | *Taenia* |
| 4 | Tso31 type | Tso31 type; units "Tso31 d1", "Tso31 d2" | *Taenia* |
| 5 | EG95 type | EG95 type (EG95, EM95) | *Echinococcus* only |
| 6 | oncB type | oncB type | *Hydatigera* only |
| 7 | OAF, unnamed | OAF unit or gene model without a named type; where a nearest type is shown: "divergent, nearest type X" | all Taeniidae |
| 8 | mixed | OAF and oncA-like units in one gene model | gene models only |
| 9 | oncA-like | oncA-like FnIII group (units "oncA N/C type", "oncA middle type") | |
| 10 | generic FnIII | generic FnIII unit | |
| 11 | unassigned | unit below the floor or within the margin | |
| 12 | undecided | *M. corti* candidate units: "undecided by sequence and by predicted structure" | six units |

- For gene models of the two-domain architecture the combined name "45W/Tso31 type" is allowed (binding wording of
  claim 5).
- "Named type" always means the rule-based named type of module 10, never the best profile hit (binding, S2-13,
  R2-34). "Divergent, nearest type" is shown as a lighter version of the type's colour; it is never merged with
  the type.
- **Never**: "EG95-type" for any *Taenia* gene, locus, array or clade; a clade name for a group that is not a
  stable bipartition; "18-kDa type" and "18K type" mixed (use "18K type"; "kDa" only in protein names).

## 4. Categorical variables that recur and need ONE colour mapping

The existing figures use the same few hues for species, libraries, types and classes, so the same blue means
*T. solium* in the tree, the GA IIx library in the depth plots, the 18K type in the locus maps and "strict" in the
census bars. Each variable below needs its own mapping, defined once and imported by every script.

| # | variable | levels (in canonical order) | where it recurs | note for the mapping |
|---|---|---|---|---|
| 1 | species group | *Taenia*; other Taeniidae; other cestodes; trematodes and monogeneans; free-living flatworms; outgroups; hosts | Fig 1B, 2C, S2, S18; group brackets everywhere | seven levels |
| 2 | genus within Taeniidae | *Taenia*; *Hydatigera*; *Echinococcus* | Fig S5 (tree), S6 | must be consistent with variable 1 (shades of the two taeniid groups) |
| 3 | family type | section 3, levels 1 to 12 | Fig 2A, 2C, 2D, 4B, 5C, 6A, 6B, 6C, S1, S3, S4, S6, S7, S9, S17, S19 | the most used mapping; "divergent, nearest type" = lighter shade; "generic FnIII", "unassigned" and "undecided" must not look like a family type |
| 4 | genotype | Mexican reference genotype; Mexican genotype A; Mexican pool; Peruvian genotype 1; Peruvian genotype 2; Zambian material | Fig 1C, 3A, 4A, 4C, 4D, S8 to S11 | colour = genotype; **library within a genotype = marker or line style, not a new colour** |
| 5 | method | read depth; k-mers | Fig 4A, 4E, S9 | fill (filled / open), not colour |
| 6 | read type at a variant site | reference-type base; published-variant base | Fig 4C, 4D, S11 | two levels, the same pair in every panel; must not reuse genotype colours |
| 7 | junction class | head-to-tail; unit-to-flank; inverted flank-unit; to another contig | Fig 3B, 3C, S12 | orientation (direct / inverted) in Fig 3D uses the same pair as head-to-tail / inverted |
| 8 | gene-model evidence class | RNA-supported; RNA-supported in part; contradicted by RNA; homology only; single exon, not assessable | Fig 5A to 5C, S14; Table 3 | ordered from strongest to none; "contradicted" must stand out |
| 9 | egg RNA evidence class | spliced, both libraries, strong; spliced, both libraries; spliced, one library; no spliced read; single exon, not assessable | Fig 6A, S15, S20 | ordered scale |
| 10 | stage | section 5 | Fig 1C, 5A, 6B, 6C, S14, S16, S17, S20 | one hue family per life-cycle stage (egg and oncosphere; larval; adult), shared between *T. solium* and the comparator species |
| 11 | stage call | oncosphere-enriched; expressed in oncospheres, not enriched; maximal in another stage; not expressed | Fig 6C, S17 | marker shape, not colour |
| 12 | study | the four *T. solium* RNA-seq studies | Fig 6B, S16, S20 | used as panel grouping; colour only in Fig S16 |

Quantitative scales that recur and should be one sequential scale each: gene models per 10,000 genes (Fig S18);
log TPM (Fig 6C, S17, S20); log unique spliced fragments (Fig 6B). No diverging "observed over expected" scale is
used in any figure.

Constant graphical conventions (editor): single-copy depth is always a dashed line at 1 with a grey band for the
range of single-copy controls; the collapse threshold is a line at 1.5; a threshold fixed before the analysis is
dashed, a value read from the data is dotted; "not detected" is an open marker, "undecided" a third marker that
is neither filled nor open; a model that is "compatible, not resolved" is drawn in outline with hatching.

## 5. Stage vocabulary

### *T. solium* RNA-seq stage groups (fixed order; file value in brackets)

1. egg, stool-derived (`egg`) — the label carries "contains the oncosphere; mostly genomic DNA"
2. cysticercus, not cultured (`cyst_noncultured`)
3. cysticercus, 6 h in culture, not evaginated (`cyst_activated_6h_nonevaginated`)
4. cysticercus, evaginated, 24–48 h (`cyst_evaginated_24-48h`)
5. cysticercus, evaginated, 120 h (`cyst_evaginated_120h`)
6. vesicular cyst, bladder wall (`vesicular_cyst_bladderwall`)
7. scolex (`scolex`)
8. racemose cyst, bladder wall (`racemose_cyst_bladderwall`)
9. cysticercus, not cultured, second study (`cyst_noncultured_china`) — labelled by its study, not "china"

Columns are grouped by study, with the number of libraries in the column head.

### Comparator species (words exactly as the sources allow; binding, S2-12)

| species | stage labels in developmental order |
|---|---|
| *T. multiceps* | hatched oncospheres; protoscolex; cyst wall; adult, scolex and neck; adult, immature and mature segments; adult, gravid segments (contains eggs); whole adult (contains eggs) |
| *E. multilocularis* | non-activated oncospheres; activated oncospheres; metacestode, cultured; metacestode, 4 weeks in vivo (excluded run) |
| *E. granulosus* | activated oncospheres; adult |

- "Activation" in the *T. solium* data means in-vitro culture of cysts; it is never used there for oncospheres.
- *T. multiceps* oncospheres are "hatched", never "activated". *E. granulosus* genes are "expressed in activated
  oncospheres", never "enriched".
- Libraries that contain eggs are marked in the column head. Single libraries are shown as n = 1.
- No stage label for the adult worm of *T. solium* appears on any figure: there is no adult RNA-seq.

## 6. Words that must be identical in every label, legend and caption

| always | never | source |
|---|---|---|
| FnIII-like oncosphere-antigen family (OAF); oncA-like FnIII group | adhesome (title, abstract, figure titles); TAF; antigen family | rulings 3; S2-09 |
| annotated gene models carrying OAF units; "42 annotated gene models" | "42 genes"; "members" alone; "the family has 42 members" | S2-04 |
| not detected | absent; absence; restricted to; specific to; taeniid-specific; "0" without "not detected" | claim 1 |
| undecided by sequence and by predicted structure (*M. corti* group) | member; not a member; candidate member | ruling 6; structure verdict |
| unit joined head to tail; head-to-tail repeated unit; tandemly repeated unit | tandem array; a tandem array of five units; a single array; "tandem" for TSOL16 | ruling 4; S1-01 |
| 4–5 complete units per haploid genome; about four copies (TSOL16) | N = 5; any integer copy number; 6.5 or 8.0 as the end of a range | ruling 4 |
| copy; array copy | paralogue (for near-identical units) | Reviewer 2, words |
| paralogous sequence variant (between copies) | allele (unless it segregates between isolates); "copies, not alleles"; "in every isolate" | ruling 5; S2-01 |
| not seen in (with n / N) | absent from (for a variant in a library) | S2-01 |
| a copy carrying the two coding differences of TSOL16B | TSOL16B "re-interpreted"; "recovered" | triage section 3 |
| sequence dosage | gene number; gene copies (for summed depth) | S1-18 |
| depth relative to single-copy depth; copies per haploid genome | coverage ratio; fold coverage; "x" alone | editor |
| collapsed (at or above 1.5 times single-copy depth) | duplicated; amplified | editor |
| assembled loci (not copy numbers) | copies; copy number (for loci in an assembly) | S1-16 |
| genotype (with accession) | isolate; strain (for material of unknown origin) | S2-17 |
| homozygous differences between the two sequenced genotypes | fixed differences; diversity; population; divergence between Mexico and Peru | claim 4 |
| predicted secreted; predicted GPI-anchored; predicted signal peptide; C-terminal hydrophobic segment, predicted GPI-anchor signal | surface; surface candidate; secreted (without "predicted"); SP (without "predicted" in the legend) | W1, W2; S2-18 |
| adhesion-domain repertoire; adhesion-domain genes; adhesion-type domain predicted extracellular | adhesome; surface candidates | R2-01, R2-02 |
| egg RNA evidence class (unique spliced fragments) | egg-expressed; egg-detected; egg TPM | W7 |
| transcribed in eggs (TSOL18, with the two fragment counts) | "only TSOL18 is expressed in eggs" | triage section 3 |
| RNA-supported; RNA-supported in part; contradicted by RNA; homology only; single exon, not assessable | restored model; corrected model (without RNA); wrong_exon_boundaries | S2-03; W8 |
| probable fragment of the same gene | pseudogene (for a model at a contig edge) | S2-04 |
| TSOL18, TSOL16A, TSOL16B, TSOL45-1A (proteins); TSO45-n with splice letter (genes and transcripts); Tso31, Tso31a–d | mixing TSOL / TSO / Tso; "TSO45-4B" for anything but the 152-aa transcript; "TSO45 family"; "TSO45-like" | W4, W5; S3-04 |
| TSO45-4-type two-FnIII product (contig-edge model) | TSO45-4B (edge) | W4 |
| named type (rule-based) | subfamily (best HMM); clade (for a named type) | S2-13 |
| stable bipartition (recovered in every run with SH-aLRT ≥ 80 and UFBoot ≥ 95) | supported clade; monophyletic in n of 7 runs | S1-12 |
| two synteny groups with positional evidence in two genera | 3 of 3 arrays shared between genera | S1-28 |
| found only in taeniid gene sets (orthogroups of the screen) | Taeniidae-restricted; Taeniidae-specific | claim 1 |
| one comparison defined in response to review | pre-specified | S3-17 |
| inter-quartile range of rates (recall) | confidence interval (for that range) | S3-15 |
| bit score (bits) | E-value (for any threshold of the family rule) | R3-05 |

Further binding rules.

- **No p, q or z value on any figure or in any figure caption**, and no significance stars. Intervals are allowed
  and are named by kind in the caption (binomial, bootstrap, range over libraries, inter-quartile range).
- **No comparison between species is drawn as a test**: no brackets between species, no ranking of species by
  family size, no bar lengths for counts of gene models across species.
- **No ranking, tier, score or "candidate"** for any family member.
- **No function word** for the family (adhesin, adhesion molecule, attachment, invasion) on any figure.
- **Nothing about the adult worm** of *T. solium*.
- Accession numbers and gene identifiers are printed as in the databases (TsM_000390400, AF017788.1); contigs as
  "contig_01408", without the prefix.
- Units: "kb", "Mb", "bp", "aa", "bits", "substitutions per site", "TPM", "unique spliced fragments". Ranges with
  an en dash. The repository writes a space before "%"; the style team decides once and applies it everywhere.
- Figure titles are not drawn inside figures (PLOS rule); what the existing figures say in long titles goes to
  captions. Caption titles are 15 words or fewer.
- Panel letters: one convention for the whole paper. The plan uses upper-case A, B, C; the existing files mix
  "a", "A" and "b1 / b2".

## 7. Build rules that keep figures and text consistent

1. No figure is drawn before the three consistency tests of S3-04 pass: module tables agree with the frozen
   membership table; figure data agree with `results/integrated/key_numbers.tsv` where they overlap; no figure
   input is older than the membership table.
2. Every figure script reads membership through the one loader and counts from `results/integrated/`, never from
   a module table that the integration recounts.
3. Every figure has a plotted-data TSV next to it, and every number printed inside a figure comes from that file.
   No number is typed into a script.
4. One module holds the orders and names of sections 1 to 5 and the colour mappings of section 4; no script
   defines its own.
5. Species, libraries, types and stages that have no data in a panel keep their place in the order; they are not
   closed up.
