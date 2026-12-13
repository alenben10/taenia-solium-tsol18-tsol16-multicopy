**Fig 1. Study design: collapsed copies in reads, species examined, and *Taenia solium* material.**

(A) Schematic of the generic case. Grey boxes show near-identical copies of a repeated unit at separate genomic sites; the black bar marks a base difference carried by one copy. When reads map onto one collapsed locus, they show *n* times single-copy depth, the base difference on a minority of reads, and split reads joining the unit end to its start (head to tail). The *TSOL18* locus is more complex (Fig 2).

(B) The 28 species examined (in the order used across all figures) against the data analysed (Table S1); the left strip colours species groups as keyed. Dots show data used (numbers indicate sequencing runs), hatched cells mark intervals not assessed (anchor genes in *Mesocestoides corti* reach contig ends), and blank cells mark data not used. Published antigens are listed in Table S2. Held-out gene sets were used solely to test the specificity of the family rule, and the *Taenia hydatigena* genomic run was used to test its assembly for haplotig inflation.

(C) *T. solium* genomic libraries grouped by genotype, with brackets showing the assemblies built from them. Mark shape and colour identify each library across all figures (grey marks libraries not used for depth). Bars and values give single-copy depth (mean read depth across coding sequences of single-copy genes) for the five libraries used for depth. Dots mark libraries used for depth and for read counts at variant sites; the two Zambian egg libraries are RNA-seq libraries consisting mostly of genomic DNA. RNA-seq libraries are shown as one square each (33 total), grouped by study and stage (Table 1).

WBPS19, WormBase ParaSite release 19 assembly; GCA, GenBank assembly accession.

**Fig 2. The *TSOL18* locus of *Taenia solium*: assembled contigs, read depth, junctions, and a compatible arrangement.**

(A) Contigs carrying *TSOL18* in the four *T. solium* assemblies, oriented with *TSOL18* forward and aligned on its start codon; contig lengths appear on the right. Each assembly collapses *TSOL18* into one locus (Fig S1).

(B) Read depth along WBPS19 contig_01408 in 200-bp windows relative to each library's single-copy depth (dashed line at 1) across the five libraries usable for depth (Fig S2). The bracket marks the flanking region (range over the four libraries other than GA IIx), and the light grey band marks the 5,363-bp unit. The GA IIx excess tracks local GC content (Fig S3; dotted line in the GC row marks the genome mean). N bases mark positions where collapsed copies diverge, showing that the assembled contig is a mosaic consensus. The triangle marks the H69Y site, and genes are drawn as exon–intron glyphs.

(C) Copies per haploid genome of each split-read junction (95% negative-binomial interval) in the Peruvian genotype 1 paired-end library, the only library with read pairs spanning the junction (all libraries in Table S3). Stubs mark junctions leaving the contig, styled as keyed. Under the compatible arrangement, each partial unit end joins head to tail to the first complete unit of its arm, so head-to-tail junctions equal the number of complete units. Across the four libraries other than GA IIx this count is 2.52–5.29 (about five), and read pairs in the same library give 7.28 (4.79–11.87).

(D) Compatible arrangement model (not to scale). Two inverted arms of head-to-tail units with a flank at each outer end fit every junction, k-mer, and read-pair count, although arm sizes and copy order remain unresolved. Two separate head-to-tail blocks fit junction counts alone but fail read linkage, and a single array with one flank is excluded.

WBPS19, WormBase ParaSite release 19 assembly; GCA, GenBank assembly accession.

**Fig 3. The 18K unit across *Taenia* species and the *Taenia multiceps* array in long reads.**

(A) Assembled loci matching the *Taenia solium* 18K unit and its flank, one row per assembly (these show assembled loci, not copy numbers; see Fig 4E). J segments mark sequence between the unit end and the flank homologue. 18K-type gene models are drawn as span boxes because exons are too short to resolve at this scale. Light grey marks the second assembled arm of the *T. multiceps* array; the LG5 row aligns with panels B and C (Table S4).

(B) Dot plot comparing *T. solium* contig_01408 against *T. multiceps* LG5 at equal scales, with solid lines for direct matches and dashed lines for inverted matches. Marginal strips mark unit and flank homologues (grey), assembled arm 2 (light grey), and *TSOL18* exons (orange). Identity is the median across full-length alignments of the unit to read-supported *T. multiceps* units.

(C) PacBio reads of the sequenced *T. multiceps* sample spanning each assembled array junction in one alignment (mapping quality ≥ 20). The panel also shows reads typed to each J sequence and short-read 25-mer copy counts of each J sequence. Because units on the two arms are near-identical, arm 1 reads also map onto arm 2 (6 and 4 reads). This is not independent support: at the inner J segment, 55 typed reads carry the arm 2 sequence and 0 carry the sequence placed after arm 1 (25-mer copies: 1.03 versus 0.00).

(D) Units per long read across all 435 reads carrying an 18K unit: filled points show total unit hits on the read, and open points show the longest consecutive head-to-tail run.

(E) J-segment typing; "not decided" marks reads that do not reach the distinguishing bases.

(F) Reads spanning each named stretch in a single alignment. In panels E and F, an open circle denotes a count of 0; individual molecules are shown in Fig S4.

**Fig 4. Copy number of the vaccine-antigen loci of *Taenia solium* and differences between their copies.**

(A) Copy number of the *TSOL18* unit body (excluding its two partial ends), *TSOL16*, *Tso31*, and the *Tso31*-like locus. Ticks show joint estimates with 95% intervals (black marks the quoted estimate; depth + Y69 and depth use five libraries; k-mers use three Illumina libraries). GA IIx shows a GC-linked excess at this locus. Reads support 4–5 complete units per haploid genome by the joint estimate across five libraries (4.3, 3.6–5.2); the three Illumina libraries taken alone give 5–7 (4–7 without the GC-biased GA IIx library), and 4 and 5 are not distinguished. The *Tso31*-like target extends beyond the deletion, leaving depth slightly above 0 (all loci: Fig S5, Fig S6, Fig S7, Fig S8, Table S5).

(B, C) Reads carrying Y69 (B) and the TSOL16B-type bases (C) at base quality ≥ 20 with duplicates excluded (exact 95% binomial intervals). In the three *T. solium* genotypes where seen, Y69 and the TSOL16B-type pair are paralogous sequence variants on a minority of reads. Y69 was not seen in Peruvian genotype 2 (0/13), the Zambian genomic run (0/12; unexplained unit depth at 29 times single-copy depth), or the two Zambian egg libraries (0/122 and 0/12). The Y69 copy may therefore be missing from, or not represented in, that material. The TSOL16B-type pair also appears on 3/8 reads of Peruvian genotype 2, whereas the synonymous TSOL16B difference appears in no read. The same check on the two published *TSA18* forms of *Taenia saginata* found one form only (Table S6; Fig S9, Table S7).

(D) Single-copy control: heterozygous-looking sites per kb are rare at single-copy depth (0.011–0.038) and frequent in collapsed windows (1.5–26); 21-mer heterozygosity is 0.03–0.08%.

(E) Cross-species copy number of the 18K unit, with grey bands showing single-copy controls. Two caveats apply: the *Taenia multiceps* assembly's ten units in two arms lack read support. In addition, evidence rests on two libraries each for *T. saginata* and *Taenia asiatica*, versus one short-read run and three long-read runs for *T. multiceps* (Fig S10).

QUAL, variant-call quality.

**Fig 5. Distribution of the FnIII-like oncosphere-antigen family and limits of its detection.**

(A) Annotated gene models carrying units of the FnIII-like oncosphere-antigen family (OAF) or the oncA-like FnIII group per gene set, coloured by rule-based named type. All OAF models equal OAF-only plus mixed models. Diamonds mark the six *Mesocestoides corti* models undecided by sequence and by predicted structure: none is counted as OAF, and two carry an oncA-like unit (included among the five oncA-like-only models). The triangle marks *Dipylidium caninum*, searched after removing 659 contaminant contigs of *Taenia multiceps* sequence; the right column shows BUSCO completeness. Counts reflect assembly and annotation quality. In raw reads, OAF sequence equals 3.6–3.8, 1.6–1.7, 2.1–2.2, and 1.1 times the assembled loci in *Taenia solium*, *Taenia saginata*, *Taenia asiatica*, and *T. multiceps*. OAF was not detected in 12 other species (ten flatworms and the two hosts), though a dispersed, diverged homologue cannot be excluded. Details of the family and rule appear in Fig S11–Fig S15 and Table S8–Table S14.

(B) Recall of simulated diverged named-type units, pooled (95% Clopper–Pearson intervals). Vertical lines mark expected orthologue divergence at the Taeniidae–Mesocestoididae (dotted) and Taeniidae–Hymenolepididae (dashed) splits; the shaded band shows the interquartile range of pair rates at the Taeniidae–Hymenolepididae split (not a confidence interval). Recall at that split falls below about 30%, with a central estimate of 5% (95% bootstrap interval 1–16%; Fig S16, Table S15). No held-out unit was called OAF: 0/2,509, 0/1,537, and 0/1,265 (one-sided 95% upper bounds 0.12%, 0.19%, and 0.24%).

(C) *T. multiceps* arrays aligned above the *Hymenolepis microstoma* interval bracketed by the same anchor genes (grey lines), drawn to one scale. No bracketed interval carries a family candidate. The 18K-type locus of the third array has no counterpart at this position in *Echinococcus* (Fig S17, Table S16; comparative context: Fig S18, Fig S19, Table S17, Table S18, Table S19, Table S20).

BUSCO, benchmarking universal single-copy orthologues.

**Fig 6. Gene models of the FnIII-like oncosphere-antigen family: spliced-read support, split genes, and evidence.**

(A) *TSOL18* on WBPS19 contig_01408 of *Taenia solium*, comparing the curated model selected by spliced reads (filled) against the WBPS19 and GenBank models (open). Arcs show unique spliced fragments per junction and stage group; dashed brackets with 0 mark junctions with no spliced fragment. Library counts (*n*) are shown per stage group (egg libraries at full depth; cysticercus groups on 10 million read pairs per library). The GenBank model adds four further exons beyond the plotted window, extending to 15.2 kb. Counts rise towards the 3′ end as expected for oligo-dT-primed, amplified libraries, and rows are not normalised or compared across studies. The right panel shows introns supported by RNA-seq (at least two unique spliced fragments in one library; ESTs excluded) out of all introns in each model. Unsupported introns carry 0 (WBPS19 intron 2) or 1 fragment (GenBank introns 2–5). The inset (all libraries pooled) shows the two intron 2 acceptors 5 bp apart, the stop codon of the selected model, and the two 3′-UTR junctions.

(B) A gene split across two contigs: mRNA GU338867.1 (*Tsol15*) and EST GT892870.1 join a 56-bp block at the end of TsM_000085200 to TsM_000120000. A second transcript joins contig_08084 to the same 3′ region, so the cross-contig join rests on that 56-bp block. Minus-strand contigs are drawn reversed.

(C) Evidence summary: one tile per annotated gene model or locus, coloured by evidence class. Of the 42 annotated gene models carrying OAF units, 5 are probable fragments of the same gene (outlined, with fill showing the class of the part on its contig). The remaining 37 comprise 10 RNA-supported, 6 RNA-supported in part, 6 contradicted by RNA, 11 homology only, and 4 single-exon models (other models: Fig S20; all models: Table S21; mixed models: Table S22).

OAF, FnIII-like oncosphere-antigen family; EST, expressed sequence tag; UTR, untranslated region; WBPS19, WormBase ParaSite release 19.

**Fig 7. Stage of transcription of the oncosphere-antigen family gene models in *Taenia solium*.**

(A) Unique spliced fragments in the two stool-derived egg libraries (full depth; each contains the oncosphere and consists mostly of genomic DNA). Hexagons and small points show other multi-exon genes counted on their annotated introns. The 42 gene models of the FnIII-like oncosphere-antigen family (OAF) are counted on the selected model (curated where curated) and coloured by type. Filled points show coding introns, and open points linked by a line show 3′-UTR introns. *TSOL18* carries 1,200 and 2,334 fragments on coding introns and 1,139 and 2,869 on 3′-UTR introns. *TSOL16A* carries 1 and 0 on coding introns and 2 and 183 on 3′-UTR introns. Dashed lines mark the chosen threshold *k* (Fig S21). Counts at collapsed loci sum over copies (*TSOL18*: 4–5 complete units per haploid genome by the joint estimate across five libraries (4.3, 3.6–5.2); the three Illumina libraries taken alone give 5–7 (4–7 without the GC-biased GA IIx library)).

(B) Spliced share of exon fragments per library (dots) and the range of the three metacestode libraries.

(C) Mean unique spliced fragments on coding introns of the selected model per million mapped fragments in each stage group (egg libraries at full depth; all other libraries on their first 10 million read pairs). Light grey marks 0; models without a spliced fragment and unassessable single-exon models are omitted. Columns show models with a spliced fragment grouped by type (lighter strips mark divergent members by nearest type; two-colour strips mark mixed models). Rows represent per-library means and are not compared across studies (Fig S22; egg classes and per-gene values: Fig S23, Table S23, Table S24).

UTR, untranslated region.

**Fig 8. Stage of transcription of the oncosphere-antigen family types in three other taeniids.**

Transcripts per million (TPM) summed over gene models of each type in each stage library of *Taenia multiceps*, *Echinococcus multilocularis*, and *Echinococcus granulosus*; colour and numerals give the sum (k, thousands). Rows show rule-based named types per genus (18K, 16K, 45W, and Tso31 in *Taenia*; EG95 in *Echinococcus*) plus three pooled classes of the FnIII-like oncosphere-antigen family (OAF). The pooled classes cover divergent members by nearest type (strip tints indicate pooled types), unnamed OAF members, and mixed models carrying both OAF and oncA-like units. Summing over a type does not depend on how copies are split across gene models. The split-or-disrupted column reports *k*/*n* gene models per row whose locus spans multiple models or carries frameshifts or premature stops across the three species (flagged models occur in *T. multiceps* only). Dashes mark non-applicable entries (a type outside its genus or a class with no model). Library counts (*n*) are shown per stage; the two non-activated oncosphere libraries of *E. multilocularis* are averaged before summing, and the 4-week in-vivo metacestode run is excluded (*n* = 0). *T. multiceps* oncospheres are hatched, and *E. granulosus* genes are expressed in activated oncospheres, with an egg-containing adult library as the sole comparator. Single libraries per stage are descriptive only (per-gene values: Fig S24, Fig S25; calls and library design: Table S25).

TPM, transcripts per million.
