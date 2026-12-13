# Current *Taenia solium* genomes hide multiple copies of the vaccine antigen genes *TSOL18* and *TSOL16*

Mishell Landa^1^, María B. Balta^1^, Alen Zimic^1^, Patricia Sheen^1^, Robert H. Gilman^2^, Hector H. García^3,4^, and Mirko Zimic^1,*^ , for the Cysticercosis Working Group in Peru CWGP

^1^ Bioinformatics, Molecular Biology, and Technological Development Laboratory. Research and Development Laboratories. Faculty of Science and Engineering. Cayetano Heredia Peruvian University, Lima, Peru.

^2^ Department of International Health. Bloomberg School of Public Health. Johns Hopkins University.

^3^ Global Health Center, Cayetano Heredia Peruvian University, Lima, Peru.

^4^ Cysticercosis Unit, National Institute of Neurological Sciences, Lima, Peru.

\*Corresponding author: Mirko Zimic  
Bioinformatics and Molecular Biology Laboratory. Research and Development Laboratories. Faculty of Science and Engineering. Cayetano Heredia Peruvian University.  
Honorio Delgado Ave 430, San Martin de Porres, Lima, Peru.  
email: mirko.zimic@upch.pe.  
Phone: 511-3190000 ext 2604

*Provisional author list and affiliations (to be confirmed by the authors).*

**Running title:** Multi-copy *TSOL18* and *TSOL16* in *Taenia solium*

---

# Abstract

*Taenia solium* causes neurocysticercosis, a major preventable cause of acquired epilepsy. TSOL18 is the licensed pig-vaccine antigen, and TSOL16 gave experimental protection. However, short-read tapeworm assemblies often merge near-identical gene copies into one collapsed locus, distorting gene models, copy counts, and PCR surveys. We re-examined public *T. solium* genomic reads, transcript data, and comparative flatworm genomes. All four public *T. solium* assemblies collapse *TSOL18* and *TSOL16* to one locus each, whereas reads show both are multi-copy. *TSOL18* lies in a head-to-tail repeated unit and is present in 4–5 complete units per haploid genome by the joint estimate from read depth and the Y69 read fraction across five libraries (4.3, 3.6–5.2); the mapping-free 25-mer estimate on the three Illumina libraries gives 5–7. *TSOL16* is present in 3.9 [3.3–4.9] copies within a larger duplicated segment, whereas the diagnostic marker *Tso31* is single-copy. Published *TSOL18* (H69Y) and *TSOL16* (A/B) variants distinguish copies in the genotypes where seen; Y69 was not seen in other material, and published *Taenia saginata* *TSA18* forms did not co-occur in the examined isolate. Spliced RNA reads validate a corrected *TSOL18* gene model. Both genes belong to the FnIII-like oncosphere-antigen family (OAF; fibronectin type III-like), with 42 annotated models in *T. solium*. OAF was not detected outside Taeniidae, where divergence limits predicted recall to 5% [1–16%] at the Hymenolepididae split. Raw reads contain 2.8–3.7× the assembled OAF sequence, showing that long-read genomes and copy-specific assays are needed to separate copies from alleles.

# Keywords

Neurocysticercosis; Oncosphere antigen; Copy number variation; Paralogous sequence variant; Genome assembly collapse; Taeniidae

# Introduction

*Taenia solium* is a zoonotic tapeworm that causes human taeniasis and porcine and human cysticercosis. Larval cysts in the central nervous system cause neurocysticercosis (NCC), a major preventable cause of acquired epilepsy affecting 2.56–8.30 million people [1,2]. Pig vaccination with recombinant oncosphere antigens provides an effective control tool. TSOL18 is the antigen of the licensed pig vaccine: it gave near-complete experimental protection [3] and eliminated porcine transmission in a Cameroon field trial [4]. The related antigen TSOL16 also gave near-complete experimental protection [5]. Beyond vaccination, the family member *Tso31* underlies a diagnostic nested-PCR assay for human taeniasis [6]. PCR surveys also track sequence variation in *TSOL18* and *Taenia saginata* *TSA18* [7].

These proteins belong to a broader taeniid family alongside *Taenia ovis* To45W [8] and *Echinococcus granulosus* EG95 [9]. We term this group the FnIII-like oncosphere-antigen family (OAF; 45W, EG95, 18K, and 16K types; the TAF of González et al. [10]). In *T. solium*, it includes TSOL18 [11] (synonym HP6-Tsol [12]), TSOL16, TSOL45, and Tso31. Beside it sits the oncA-like FnIII group, named after *Hydatigera* (*Taenia*) *taeniaeformis* oncA, itself an oncosphere antigen [13] separated from the OAF by sequence clustering rather than biology. Characterised OAF proteins are small proteins with a predicted signal peptide and one (18K, 16K, EG95) or two (45W/Tso31) fibronectin type III (FnIII)-like domains. The 45W/Tso31 and EG95 types also carry a C-terminal hydrophobic segment described as a predicted GPI-anchor signal [14,15] or, in Tso31, a predicted transmembrane domain [16]; neither anchor is experimentally proven. Earlier cloning revealed modular exons, alternative splicing, and multi-gene families in *TSO45* [14] and *eg95* [15]. It also identified two *tsol16* genes (*TSOL16A* and *TSOL16B*) [5,17] and one *Tso31* gene with four cDNAs (*Tso31a–d*) [16].

Stage expression, localisation, and native function remain only partly defined. *TSOL18* and *TSOL16* are transcribed stage-specifically in oncospheres, and *TSOL18* was not detected in cysticerci by RT-PCR or Southern blotting [18]. In non-activated oncospheres, TSOL45 localises mainly to penetration-gland type 1 cells, whereas TSOL16 and TSOL18 localise predominantly to type 2 cells. After activation, staining spreads through the parenchyma, with no surface staining on non-activated or recently activated oncospheres [19]. However, another group reported surface staining of fixed, permeabilised, pronase-treated activated oncospheres for TSOL18 and TSOL45-1A using vaccinated-pig IgG [20], leaving antigen location during antibody attack unresolved. Cell-adhesion activity of recombinant 18-kDa (TSOL18/HP6-Tsol) and *T. saginata* 45W-type proteins was reported by one group [10,12], lacks independent confirmation, and native function remains unknown.

Draft short-read genome assemblies create a further obstacle: they often merge near-identical gene copies into one collapsed locus. In *E. granulosus*, cloned *eg95* genes could not be mapped cleanly onto draft assemblies [21] and were resolved only by a chromosome-scale long-read genome [22]. Locus collapse understates copy number, invalidates assembly-based family-size comparisons, and produces mosaic or fragmented gene models (annotated exon–intron structures). Because PCR co-amplifies paralogues (duplicated gene copies) at collapsed loci, sequence differences among records may reflect paralogous sequence variants (differences between copies within one genome) alongside or instead of alleles. Examples include H69Y between *TSOL18* cDNA AF017788.1 [11] and gene record KY270461.2 [23], and the two *T. saginata* *TSA18* forms [7]. All public Mexican [24] and Peruvian [25] *T. solium* assemblies remain fragmented short-read drafts well below cytometric genome-size estimates [26], with no long reads and RNA-seq covering only cysticerci and stool-derived eggs.

Here, we analyse the OAF across *T. solium* and Taeniidae using public genomic reads, RNA-seq, expressed sequence tags (ESTs), cDNAs, and comparative flatworm genomes. First, we classify OAF and oncA-like FnIII units uniformly with calibrated detection limits. Second, we estimate copy number, repeat organisation, and paralogous versus inter-genotype variation directly from reads. Third, we curate *T. solium* gene models, assess stage transcription across taeniids, and place OAF in a genome-wide adhesion-domain context. No experimental localisation, binding, or immunisation data are reported.

# Materials and methods

## Data sources and material

To characterise the gene family, copy number, and transcription, we compiled public genomes, proteomes, sequencing reads, and antigen sequences. We retrieved all data from WormBase ParaSite [27], NCBI GenBank [28], the NCBI Sequence Read Archive [29], the EMBL-EBI European Nucleotide Archive [30], and UniProtKB [31] (Table 1; Table S1). We analysed four *Taenia solium* assemblies—the Mexican reference [32], one Mexican, and two Peruvian assemblies [33]—cleaned of foreign contamination. Proteome comparisons spanned 15 core sets (two *T. solium* annotations, six other taeniids, five non-taeniid flatworms, and two hosts) plus five outgroups. The second Mexican annotation served only as an artefact control, and genome searches covered 20 cestode assemblies.

Public *T. solium* DNA archives held no long-read runs, so we mapped seven Mexican, Peruvian, and Zambian genomic libraries. Because Peruvian labels conflict, we grouped those libraries empirically by nuclear and mitochondrial identity into two Peruvian genotypes. Cross-species DNA comprised three *Taenia multiceps* long-read runs and six short-read runs from four *Taenia* species. For transcription, we analysed 33 *T. solium* RNA-seq libraries from eggs, cultured cysticerci, evagination stages, and vesicular or racemose cysts. No public RNA-seq existed for adults or purified oncospheres. We also analysed 26 RNA-seq libraries from four other cestodes, *T. solium* expressed sequence tags (ESTs), and published antigen sequences (details and all parameters: Supplementary Methods, section S1).

## Finding and defining the gene family

To separate oncosphere-antigen genes from unrelated fibronectin proteins, we defined membership by individual fibronectin type III (FnIII)-like units rather than whole proteins. An FnIII unit is a compact fold of roughly 90–100 amino acids. We scanned proteomes, UniProt entries, and published cDNAs [11,14,17] with HMMER [34] using Pfam FnIII models [35] and unit profiles, then ran a sequence sweep. We clustered recovered units around prototypes of the FnIII-like oncosphere-antigen family (OAF) and three tandem units of *Hydatigera taeniaeformis* oncA [13]. The score separating each group from non-cestode FnIII units fixed a frozen rule.

We applied this rule without re-tuning, keeping the OAF and the oncA-like FnIII group separate. Within the OAF, named-type labels required a close match to a published cDNA prototype. Three validation suites tested boundary stability, held-out specificity, and recall across simulated divergence. To locate loci across all 20 cestode genomes independently of annotations, we combined miniprot [36] alignments with six-frame translations. We reclassified translated units under the frozen rule and grouped nearby loci into arrays (details and all parameters: Supplementary Methods, section S2).

## Checking and grading the gene models

To verify the exon–intron structure of each *T. solium* family locus, we checked gene models—predicted exon and intron coordinates on the genome—against transcript evidence. We aligned *T. solium* RNA-seq reads to the reference in two passes with HISAT2 [37]. We evaluated introns using spliced reads—reads bridging an intron to connect two exons—alongside ESTs and published cDNAs. Because one cysticercus-labelled EST library conflicts with cysticercus RNA-seq [38], we used its ESTs solely for splice structure. We kept reference gene models unless uniquely mapped spliced reads contradicted an intron or supported a strictly better structure.

Fragmented assemblies can split a gene across two contigs. We aligned *T. solium* mRNAs and ESTs across all four assemblies with minimap2 [39] and tested contig colinearity. We graded every model into six evidence categories, flagged fragments, and suppressed predicted topology on fragmented or unresolved models. For rare models combining OAF and oncA-like units, we recounted unique spliced reads bridging them across *T. solium*, *T. multiceps*, and *Echinococcus multilocularis* (details and all parameters: Supplementary Methods, section S3).

## Counting gene copies from sequencing reads

To detect gene copies collapsed into one locus during assembly, we measured how densely genomic reads piled up across each locus. After trimming, we mapped *T. solium* DNA reads to the Mexican reference and mitogenome with bwa-mem2 [40], retaining multi-mapping reads and marking duplicates. We screened unmapped reads for host DNA. We expressed read depth—average reads per base—relative to a single-copy baseline, the median depth of conserved single-copy genes. We corrected GC bias, calibrated multi-mapping with simulated reads, and built empirical intervals from matched single-copy genes.

We estimated *TSOL18* and *TSOL16* copy number and repeat arrangement by three independent approaches. First, we mapped split-read junctions—boundaries where single reads cross between non-adjacent contig positions—to test candidate repeat arrangements. Second, we fitted a joint likelihood across libraries combining relative depths, optionally adding variant allele fractions and head-to-tail junction counts, to infer integer copy numbers. Third, we checked family copy numbers with mapping-free *k*-mers—short DNA words of length *k* counted from raw Illumina reads with Jellyfish [41]—normalised to single-copy genes. We also assessed genome-wide collapse from *k*-mer spectra and compared family depth against other genes by cluster resampling (details and all parameters: Supplementary Methods, section S4).

## Telling copy differences from differences between genotypes

To separate differences between gene copies from allelic differences between isolates, we compared family-locus variants against the single-copy nuclear genome. We called genome-wide single-nucleotide variants (SNVs) with bcftools [42] inside a strict single-copy mask to measure heterozygosity and isolate relationships across Mexican, Peruvian, and Zambian samples. We complemented these calls with direct whole-assembly alignments and mitochondrial re-mapping.

At family loci, we called candidate paralogous sequence variants (PSVs)—nucleotide differences between distinct gene copies within one genome—using bcftools and FreeBayes [43]. We recounted every candidate site per read fragment across all seven genomic libraries and both egg RNA-seq libraries. We also tested whether nearby variants sat on the same read fragment (details and all parameters: Supplementary Methods, section S5).

## Comparison with other species

To test whether multi-copy 18-kDa loci, genome organisation, and folds are conserved across tapeworms, we compared the family across cestodes. We aligned 18-kDa units across 13 genomes, simulated restriction digests, and mapped *T. multiceps* long reads to test for consecutive units on single molecules. We estimated Illumina *k*-mer copy numbers in *T. multiceps*, *Taenia saginata* (including both *TSA18* forms), and *Taenia asiatica*. We also tested *Taenia hydatigena* for haplotig inflation—separate assembly of allelic haplotypes. Using low-copy flanking genes, we tracked conserved gene order (synteny) across cestodes and searched corresponding intervals in *Hymenolepis microstoma* and *Mesocestoides corti* for diverged units.

We inferred unit-level maximum-likelihood phylogenies in IQ-TREE [44] across multiple alignment regimes, treating only branches supported across every regime as stable. To test whether oncA-like and outgroup units share the OAF fold, we predicted single-unit structures with ESMFold [45] and verified accuracy against AlphaFold Database [46]. We scored structural similarity with TM-align [47] under a pre-written frozen rule. After removing *T. multiceps* contaminant contigs from *Dipylidium caninum*, we measured pairwise amino-acid conservation across *Taenia* species (details and all parameters: Supplementary Methods, section S6).

## Stage of transcription

To determine which life-cycle stages transcribe family members, we quantified expression across 33 *T. solium* and 26 cross-species RNA-seq libraries. After trimming, we estimated transcript abundance with Salmon [48], summarised counts to genes, and screened competitively for host reads. Because stool-derived *T. solium* egg libraries contain mostly genomic DNA, we scored egg transcription from uniquely mapped spliced reads rather than exon depth. We calibrated detection against random intergenic decoy models and a genomic DNA control, and scored curated models under a pre-written egg splice rule.

We tested differential expression strictly within each *T. solium* study—never across studies—using DESeq2 [49] with effect-size shrinkage. We analysed cyst evagination across time phases, keeping taurocholate separate. We compared vesicular bladder wall, scolex, and racemose cysts unpaired, flagging racemose libraries as host-confounded. Because most cross-species stages had single libraries, we summarised *T. multiceps*, *Echinococcus granulosus*, *E. multilocularis*, and *H. microstoma* expression descriptively without statistical tests (details and all parameters: Supplementary Methods, section S7).

## Context analyses of adhesion domains, orthology, and host-interface families

To place the OAF in genome-wide context, we surveyed metazoan cell–cell and cell–matrix adhesion domains across the 15 core proteomes and five outgroups. We scanned proteomes against Pfam-A with HMMER and verified candidates with InterProScan [50]. We added predicted topology (predicted signal peptides, predicted GPI anchors, and predicted transmembrane segments) and compared counts across four denominators and parsimony reconstructions. We inferred orthogroups across the 14 non-redundant core proteomes with OrthoFinder [51] and screened host similarity. We checked orthogroups for artefacts, assessed OAF expansion on the tree, ran context screens, and counted a 15-family host-interface panel across 20 proteomes.

As a supplementary check, we searched six-frame translations of all four *T. solium* assemblies with MMseqs2 [52] against a clustered UniProtKB library. We called loci under one fixed rule frozen on the Mexican reference before examining the other assemblies. We validated this rule with a truth set, reference benchmarks, cross-assembly correspondence, and reversed or shuffled controls (details and all parameters: Supplementary Methods, section S8).

## Reproducibility, code, and data availability

To ensure reproducibility, we froze family membership tables with cryptographic checksums and compiled manuscript quantities into one audited table verified by consistency scripts. All analyses ran inside nine locked Conda environments with pinned external binaries. Code and environments are archived at *repository DOI to be added at acceptance*, and derived tables, gene models, and structures at *deposit DOI to be added at acceptance* (details and all parameters: Supplementary Methods, section S9).

# Results

## Material and analytical approach

We asked whether short-read *Taenia solium* assemblies hide multiple copies of vaccine antigen genes. We analysed four *T. solium* assemblies (two Mexican, two Peruvian) and seven genomic libraries—five usable for read depth (Fig 1; Table 1; Table S1; Table S2). We also examined 33 RNA-seq runs and 15 comparative gene sets (Fig 1B; Supplementary Results).

To measure copies despite assembly collapse, we paired two raw-read signals (Fig 1A). Relative read depth divides local coverage by median single-copy depth. Mapping-free 25-mer counts (exact 25-base DNA words from reads) and split-read junctions (reads crossing breaks) detect repeats and copy links. Together, these signals test copy number, layout, variation, gene models, and transcription.

## *TSOL18* is a multi-copy head-to-tail repeat collapsed to one locus in every *T. solium* assembly

We first asked whether *TSOL18* is one gene or multiple copies merged during assembly. Every *T. solium* assembly placed *TSOL18* at one locus (1, 1, 1, 1; Fig 2A). *TSOL16* and the 45W/*Tso31* region also sat on one contig per assembly (Fig S1).

Across the five interpretable libraries, relative read depth rose over a 5,363-bp repeated unit carrying *TSOL18*. Depth then dropped to an intermediate flanking plateau (Fig 2B; Fig S2). One Mexican library had a GC-linked excess; GC adjustment aligned it with the rest (Fig S3; Table 2). Ambiguous N bases marked sites where copies diverge.

Split-read junctions and 25-mers showed how units connect (Fig 2C; Table 2; Table S3; Supplementary Results). Head-to-tail junctions—one unit's end meeting the next unit's start—stood near five copies per haploid genome (one chromosome set). Unit-to-flank junctions and the flank stood near two copies. Rising unit-end 25-mers indicated two partial ends across a short spacer, bridged by single 454 reads. One array with one flank failed to fit (Fig 2D). Instead, two inverted arms of head-to-tail units with outer flanks fit the data. Thus, *TSOL18* is a head-to-tail repeat, not one array with one flank; two inverted arms are compatible, while arm sizes and copy order stay unresolved.

## The 18K repeat unit is conserved in *Taenia multiceps* and confirmed on single long reads

We next asked whether this unit is conserved across *Taenia* and whether long reads confirm consecutive copies on single molecules. The 5,363-bp *T. solium* unit aligned full-length with matching ends to the 5,366-bp *To18* unit of *Taenia multiceps* (Fig 3A–B; Table S4; Supplementary Results). Flanking DNA aligned directly on one side and inverted on the other. In-silico digests showed that single-cut enzymes yield one unit-length band regardless of copy number (Fig S4B).

PacBio long reads from the assembled *T. multiceps* isolate confirmed up to six consecutive head-to-tail units on single molecules (Fig 3D; Fig S4A; Table S4). However, reads supported only one arm of the assembly's 9.7 array units in two inverted arms (Fig 3C, E–F; Supplementary Results). Junction typing and arm-specific differences recovered arm 2 alone. Reads indicated 5.3–6.0 array units by long-read depth and 5.8–7.8 by short-read 25-mers, versus 9.7 assembled. Thus, the 18K unit predates the *T. solium*–*T. multiceps* split. *T. multiceps* passes as a positive control, with the caveat that its assembly's ten units in two arms lack read support.

## Copy numbers across antigen loci, genome-wide collapse, copy-level variants, and other *Taenia* species

We next asked how many copies of *TSOL18*, *TSOL16*, and family loci exist, how collapsed the genome is, and whether published variants mark copies. For *TSOL18*, reads supported 4–5 complete units per haploid genome by the joint estimate from read depth and the Y69 read fraction across five libraries (4.3, 3.6–5.2); the mapping-free 25-mer estimate from the three Illumina libraries taken alone gave 5–7 (4–7 without the GC-biased GA IIx library) (Fig 4A; Table 2). *TSOL16* also sat at 1 locus in all four assemblies (Fig S1A), yet reads indicated about four copies (Fig 4A; Table 2). Near-single-copy flanks pointed to a larger duplicated segment, not a head-to-tail contig repeat (Supplementary Results). *Tso31* was single-copy (Fig 4A; Fig S2B; Table 2). Sequence dosage—summed read depth across assembled loci divided by assembled span—was higher at OAF and oncA-like loci than at large-orthogroup or other genes (Fig S5–S7; Table 2; Table S5).

Antigen collapse reflects genome-wide compression (Fig S8). Across five libraries, 15.0–17.2% of the assembly (18.2–20.9 Mb) sat at elevated depth. Most collapsed sequence was unannotated DNA or repeats; OAF and oncA-like loci formed under half a percent (Fig S8C; Table 2). Genome-size estimates stood at 245–253 Mb (21-mer spectrum, complete Peruvian run) beside 190–236 Mb (depth, five libraries) and 122.4 Mb assembled (Fig S8B; Table 2). No single size is claimed as true.

Next, we tested whether published variants are alleles or paralogous sequence variants (PSVs—differences between copies in one genome; Fig 4B–C; Fig S9; Table S6–S7). In the three *T. solium* genotypes where seen, *TSOL18* H69Y and *TSOL16* T37M/Y38H behaved as PSVs on roughly one-quarter of reads (Table S6; Supplementary Results). Both *TSOL16* coding changes always travelled together while a third synonymous site appeared in no reads. This confirms that the two *tsol16* genes of Gauci and Lightowlers (2003) collapsed onto one locus. However, Y69 was not seen in a second Peruvian genotype, a Zambian genomic run (with unexplained high *TSOL18* depth), or two Zambian egg libraries (Fig 4B). That copy may be missing from, or unrepresented in, some isolates. Copy content varied elsewhere, including a deleted *Tso31*-like locus in Peruvian genotype 1 (Fig 4A; Fig S2B; Fig S9). Single-copy DNA was nearly homozygous, whereas heterozygous-looking sites concentrated in collapsed windows (Fig 4D; Fig S9A; Table S7).

Other *Taenia* species also carried multi-copy 18K and 16K loci (Fig 4E; Fig S10; Table S4; Supplementary Results). Two caveats apply: the *T. multiceps* assembly's ten units in two arms lack read support, and evidence rests on 2 short-read runs each for *Taenia saginata* and *Taenia asiatica*, and 1 short-read plus 3 PacBio runs for *T. multiceps*. Reads indicated roughly five to six 18K and seven 16K copies in *T. saginata*, and fourteen to sixteen 18K and eleven 16K copies in *T. asiatica*. Variable OAF read dosage across species precludes assembly-based comparisons of family size (Fig S10B). Only one published *TSA18* form appeared in the *T. saginata* reads examined (Table S6). Thus, *TSOL18* and *TSOL16* are multi-copy across *Taenia*, published *T. solium* variants distinguish copies where seen while Y69 is not seen in other material, and *TSA18* forms did not co-occur in the sample examined.

## The FnIII-like oncosphere-antigen family, its boundary, species distribution, and detection limit

We next asked how cleanly these antigens separate from other fibronectin type III (FnIII) proteins, which species carry them, and how well we detect distant homologues. Domain clustering separated the FnIII-like oncosphere-antigen family (OAF; 45W, EG95, 18K, and 16K types; the TAF of González et al. 2007) from the neighbouring oncA-like FnIII group (Fig S11–S13; Table S8–S10; Supplementary Results). Held-out non-taeniid tests yielded no false calls. Because oncA is itself an oncosphere antigen, this split reflects sequence clustering rather than biology.

Every taeniid gene set held OAF members (16–86 annotated gene models; 42 in *T. solium*; Fig 5A; Table S9). No OAF unit was detected in 12 non-taeniid species searched (Table S11). In *Dipylidium caninum*, this followed removal of contaminant *T. multiceps* contigs (Supplementary Results). Read depth in *Taenia hydatigena* ruled out haplotig inflation (separate assembly of allelic haplotypes). OncA-like models spanned Taeniidae and *Mesocestoides corti* (Table S9). Predicted structures placed oncA-like domains no closer to OAF than to generic FnIII, and six *M. corti* units stayed undecided by sequence and by predicted structure (Fig 5A; Fig S14; Table S13). Deep unit-tree splits remained unresolved, with no stable split joining *Taenia* to EG95 or EM95 (Fig S15; Table S14).

To test whether non-detection outside Taeniidae reflects rapid divergence, we calibrated recall and checked conserved gene order (synteny). Fast evolution cut simulated recall to 5% (1–16%) at the Taeniidae–Hymenolepididae split and 11% (4–29%) at the Taeniidae–Mesocestoididae split (Fig 5B; Fig S16; Table S15). Conserved anchor genes showed shared OAF arrays between *Taenia* and *Echinococcus* and a 45W/*Tso31* array among *Taenia*. Matching intervals in *Hymenolepis microstoma* held no family locus or strong translated hit (Fig 5C; Fig S17; Table S16). Thus, OAF was detected across Taeniidae and in no non-taeniid species or syntenic *H. microstoma* interval examined; low recall leaves dispersed homologues unexcluded, and six *M. corti* units stay undecided.

## Comparative context

We next asked whether OAF stands out among taeniid orthogroups and whether broader adhesion-domain families expanded in Taeniidae. In a screen of orthogroups found only in the taeniid gene sets examined, OAF ranked first under strict superfamilies and top ten at other levels (Fig S18; Table S17–S18; Supplementary Results). Conversely, the broader adhesion-domain repertoire was not expanded on the permissive, topology-independent layer (Fig S19; Table S19–S20). No *T. solium* adhesion-domain gene had high full-length host identity, and a post-hoc comparison excluding OAF and oncA-like showed no excess in taeniid-only orthogroups. GP50 and 8-kDa antigens spanned cestodes, whereas tetraspanins were widespread. Across all four *T. solium* assemblies, a supplementary translated search recovered nearly all reference Pfam adhesion-domain models with no false high-confidence loci in negative controls (Table S12). Thus, OAF stands out among taeniid-only orthogroups even though the broader adhesion-domain repertoire is not expanded.

## Gene models of the *T. solium* family complement

We next asked how well public *T. solium* annotations capture OAF gene structures. The reference set held 42 annotated OAF gene models, representing 41–42 distinct genes and a copy-number lower bound (Fig 6C; Table 3; Table S21; Supplementary Results). Of these, 16/42 were RNA-supported and 11 rested on homology only. The remaining models were 6 contradicted, 5 split-gene fragments across contigs, and 4 unassessable single-exon models. Most were predicted secreted or predicted GPI-anchored (Table 3).

Spliced reads—RNA-seq fragments spanning exon–intron junctions—validated the corrected 130-aa *TSOL18* model and refuted both public models (Fig 6A; Supplementary Results). Transcripts also resolved split genes (Fig 6B; Fig S20; Table 3). *Tsol15* cDNA and an EST joined two reference models into a two-unit 45W/*Tso31*-type gene. Its downstream model is a proven 3'-end fragment with an unresolved 5'-end and no predicted signal-peptide, anchor, or topology call. Other split models completed on the second Mexican assembly, and one locus confirmed a single-domain transcript with a predicted signal-peptide exon. Across taeniids, spliced reads verified several mixed OAF+oncA models as single transcripts and contradicted none (Table S22). Thus, splice-read curation validates *TSOL18* and flags split-gene fragments, confirming that annotated models give a copy-number lower bound.

## Stage of transcription in *T. solium*

We next asked which OAF genes are transcribed in *T. solium* eggs and cysticerci, and what public egg libraries can show. Genomic DNA dominated both stool-derived egg libraries: only 0.79% and 0.84% of coding-exon fragments were spliced, versus 33–51% in clean cysticerci (Fig 7B; Fig S21–S22). We therefore scored egg transcription from unique spliced fragments on selected models (Fig 7A; Table S23; Supplementary Results). Detection power fell below 53–110 TPM for 500–1,000-nt transcripts (Fig S21B), so no spliced reads—as for *Tso31*—cannot show silence (Table 3).

*TSOL18* showed strong egg splicing alongside other OAF genes (Fig 7A; Table 3). Across the 42 OAF models, coding plus UTR introns gave six strong models (five genes, including *TSOL18*) and two replicated; coding introns alone gave five strong (four genes) and one replicated (Table S23; Supplementary Results). *TSOL16A* reached the replicated class via a 3'-UTR intron (Fig S20). Outside eggs, 14 OAF genes and 5 unannotated loci had spliced reads in cysticerci or scoleces with none in eggs (Fig 7C; Fig S23; Table S24). Together, these data confirm egg transcription of *TSOL18* and other OAF genes, show broad cysticercus transcription, and leave low-level egg transcripts unresolved.

## Stage of transcription in other taeniids

Because purified oncosphere RNA-seq is unavailable for *T. solium*, we examined public stage series in three related taeniids. Each stage rests on one library, so these profiles are descriptive only. We defined oncosphere-enriched genes as at least twofold higher in oncospheres than in every other stage (Fig 8; Fig S24–S25; Table S25).

In *T. multiceps* hatched oncospheres, 39/64 expressed OAF genes (61%) were oncosphere-enriched versus 5.0% genome-wide, led by named types over divergent paralogues (Fig 8; Supplementary Results). In *Echinococcus multilocularis*, 12/14 expressed OAF genes (86%) were oncosphere-enriched versus 22.9% genome-wide. In *Echinococcus granulosus*, 17/19 OAF genes (89%) were expressed in activated oncospheres versus 13.2% genome-wide, with an egg-containing adult library as sole comparator. Across all three species, named OAF types peaked in oncospheres while divergent paralogues were transcribed more broadly.

# Discussion

Public short-read *Taenia solium* assemblies collapse *TSOL18* and *TSOL16* to one locus each, whereas genomic reads show both are multi-copy (Fig 2; Fig 4). In reads, *TSOL18* sits inside a head-to-tail repeated unit conserved in *Taenia multiceps*. It is present in 4–5 complete units per haploid genome by the joint estimate from read depth and the Y69 read fraction across five libraries (4.3, 3.6–5.2); the mapping-free 25-mer estimate from the three Illumina libraries taken alone gives 5–7 (4–7 without the GC-biased GA IIx library). *TSOL16* is present in 3.9 [3.3–4.9] copies inside a larger duplicated segment, whereas the diagnostic marker *Tso31* is single-copy. Both antigens belong to the FnIII-like oncosphere-antigen family (OAF; 45W, EG95, 18K, and 16K types), beside the oncA-like FnIII group (Fig 5). OAF occurs in every taeniid examined and was not detected in non-taeniid flatworms or hosts. Spliced RNA reads also validate a corrected *TSOL18* gene model and show egg and cysticercus transcription across the family (Fig 6; Fig 7). All manuscript quantities appear in Table S26, and claims map to evidence in Table S27.

Collapse at *TSOL18* and *TSOL16* reflects a general limit of short-read *T. solium* drafts. Read-based genome-size estimates approach cytometric estimates [26], while drafts compress OAF loci disproportionately. At *TSOL18*, flank depth, unit-to-flank junctions, and inverted partial ends exclude one array with one flank. Two inverted arms of head-to-tail units with outer flanks fit the reads, though arm sizes and copy order stay unresolved without long reads. At *TSOL16*, distinct flanks without contig head-to-tail junctions point to a larger duplicated segment. These results reconcile earlier cloning of multi-gene *To45W* [53], *TSO45* [14], *Taenia saginata* 45W-type [10], and *eg95* [15] families. They also confirm that two *tsol16* genes [17] collapsed onto one locus, paralleling *eg95* collapse in *Echinococcus granulosus* drafts [21] resolved by long reads [22]. Conservation of the 18K unit and flank in *T. multiceps* shows that a repeated unit predates both species (Fig 3). In *T. multiceps*, short-read 25-mers agree with long-read depth and single PacBio reads carrying consecutive head-to-tail units. Two caveats apply: reads do not support the second inverted arm of the *T. multiceps* assembly, and cross-species evidence rests on few libraries per species. Because OAF dosage exceeds assembled loci across all four *Taenia* drafts, copy number and species family sizes cannot be read from assemblies [24,54,55].

Multi-copy collapse directly affects PCR variation surveys and diagnostics. In the three *T. solium* genotypes where seen, *TSOL18* H69Y and the TSOL16B pair T37M/Y38H [5,17] are paralogous sequence variants on a minority of reads. H69Y separates cDNA AF017788.1 [11] from gene record KY270461.2 [23] as a difference between copies. Copy content still varies among genotypes: Y69 was not seen in Peruvian genotype 2 or Zambian material, a TSO45-3A/5A-type copy is minimal in Mexican GA IIx, and the *Tso31*-like locus L013 is deleted in Peruvian genotype 1. Crucially, the sequenced *T. saginata* isolate carries only one published *TSA18* form [7]. Because those forms were not found together in that sample, the idea that sequence surveys mixed copies and alleles stays a hypothesis to test. Four lessons follow. First, PCR products of *TSOL18*, *TSOL16*, and *TSO45*-type genes mix copies, so minor variants inside one worm do not imply heterozygosity or mixed infection. Consistent with self-fertilisation [25,56], single-copy heterozygosity is near zero and Mexican–Peruvian divergence is low, adding no power to prior conservation surveys [7,57]. Second, a variant counts as an allele only when it segregates between isolates. Third, *Tso31*—the taeniasis nested-PCR target [6]—behaves as an invariant single-copy locus, matching cloning [16] and Peruvian surveys alongside *T. multiceps* cross-amplification [58]. Fourth, public records do not establish residue 69 of the registered TSOL18 vaccine construct [3,11,23], so we make no claim on vaccine copy identity, antigenic effects of H69Y, or vaccine performance. Selection tests were not run: collapsed arrays mix copies, making dN/dS uninterpretable.

Non-detection of OAF outside Taeniidae—after removing *T. multiceps* contaminant contigs from *Dipylidium caninum*—requires careful reading (Fig 5). High held-out specificity rules out false positives, yet sequence profiles cannot exclude diverged homologues outside Taeniidae. At the family's evolutionary rate, predicted recall falls to 5% (95% bootstrap interval 1–16%) at the Taeniidae–Hymenolepididae split. Synteny constrains this locally: conserved synteny groups share OAF loci between *Taenia* and *Echinococcus*, and bracketed *Hymenolepis microstoma* intervals hold no OAF or FnIII-like candidate, though dispersed homologues remain possible. Sequence clustering—not biology—separates the oncA-like FnIII group from OAF, since *Hydatigera taeniaeformis* oncA is itself an oncosphere antigen [13]. Predicted structures place oncA-like units no closer to OAF than to generic FnIII, while *Mesocestoides corti* candidates stay undecided by sequence and predicted structure. Mixed OAF–oncA models are transcript-verified in *T. multiceps* and *Echinococcus multilocularis* but remain unverified in *T. solium*, *T. saginata*, and *T. asiatica*. Genome-wide context narrows taeniid distinctiveness: the permissive adhesion-domain repertoire is not expanded in Taeniidae, C-type lectin counts are low in cestodes and trematodes (a weak proxy for host interaction), no *T. solium* adhesion-domain gene shares high full-length identity with a host protein (though FnIII domains occur in hosts), and the translated search misses no large unannotated component.

Gene-model curation and stage data show how assembly breaks and DNA-heavy egg libraries skew the *T. solium* catalogue (Fig 6; Fig 7). Annotated OAF models give a lower bound on copies and include genes split across contigs—*Tsol15* [38] joining TsM_000085200 and TsM_000120000 (L084), plus split *TSO45-1* and *TSO45-4* loci. Spliced RNA reads validate the curated *TSOL18* model over erroneous public annotations. Although gDNA-dominated stool-egg libraries [59] have low detection power and cannot score single-exon genes, spliced reads confirm *TSOL18* egg transcription [18] alongside other OAF genes and detect *TSOL16A* mainly via a 3'-UTR intron. Spliced cysticercus transcription of other OAF genes extends the *T. ovis* *ToW3S* precedent [53], while the conflict between cysticercus RNA-seq and EST library SAMN00168559 [38] remains unresolved. Comparator datasets replicate oncosphere transcription in *T. multiceps* hatched oncospheres [60], *E. multilocularis* [61], and *E. granulosus* activated oncospheres [22] (Fig 8), though stage calls transfer to *T. solium* only for 18K and 16K types. Native function stays unknown: recombinant cell-adhesion activity reported by one group [10,12] lacks independent confirmation, and localisation during antibody attack stays unresolved between penetration-gland [19] and fixed, permeabilised, pronase-treated activated-oncosphere surface staining [20]. Because family membership did not predict protection in pig trials [3,5,16], vaccine candidacy of uncharacterised paralogues is not inferred.

This study is computational only and bounded by public data. All *T. solium* genomic data are short reads with no long reads, leaving copy order, phase, *TSOL18* arm sizes, and spacers unresolved; unmapped diverged copies make read dosage a lower bound. Depth rests on three cyst-derived genotypes—mostly single libraries—so library and genotype effects cannot be separated. Same-DNA replicates vary in collapsed sequence, GA IIx shows a GC-linked *TSOL18* excess, the Zambian run shows an unexplained *TSOL18* excess, and Peruvian provenance is unverified. Family membership is homology-defined with low recall outside Taeniidae, synteny tests only *H. microstoma*, several models rest on homology only, and topology calls are purely computational. Public *T. solium* RNA-seq lacks oncospheres and adults, egg libraries are gDNA-dominated, and comparator stages rely on single libraries. We did no experiments, did not re-analyse the published activated-oncosphere proteome [62], read several older papers as abstracts only, and could not establish vaccine residue 69. Three datasets would settle these questions: long-read *T. solium* genomes like *E. granulosus* [22] to resolve architectures and genome size; copy-specific or long-amplicon field assays (including *T. saginata* *TSA18*) to separate paralogues from alleles; and replicated oncosphere and adult RNA-seq with proteomics to map expression and resolve mixed models and the EST conflict.

Current short-read *T. solium* assemblies hide multi-copy vaccine-antigen loci, inflate single-locus simplicity, and fragment gene boundaries. Accounting for locus collapse, paralogous variation, and gene-model fragmentation provides a sound foundation for sequence surveys, future long-read annotation, and taeniid antigen research.

# Acknowledgements

*Acknowledgements to be added by the authors.*

# Funding

This work was supported by the John E. Fogarty International Center of the U.S. National Institutes of Health (NIH) through the Global Infectious Disease Research Training Program, grant D43TW001140 to Universidad Peruana Cayetano Heredia.

# Declaration of competing interest

*Competing-interest statement to be confirmed by the authors.*

# Data availability

All primary sequencing reads, genome assemblies, annotations, and published nucleotide records analysed in this study are publicly available from WormBase ParaSite release 19 (WBPS19; PRJNA170813 and comparator BioProjects), NCBI GenBank/INSDC (GCA_001870725.1, GCA_002082475.1, GCA_002221735.1, and comparator accessions), NCBI SRA and EMBL-EBI ENA (33 *Taenia solium* RNA-seq runs, seven mapped *T. solium* genomic runs, nine cross-species genomic runs, and 26 cross-species RNA-seq runs), and UniProtKB release 2026_04; accessions, releases, retrieval dates, and checksums are listed in Table S1. Derived datasets—including the clustered UniProtKB 2026_04 reference library, translated-search hit tables and fixed-rule locus calls across all four *T. solium* assemblies, gene-level domain, topology, orthology, expression, and predicted-structure tables, curated gene models, cleaned genomes, one-protein-per-gene proteomes, family-locus alignments, variant calls, and callable masks—will be archived at Zenodo (*DOIs to be added at acceptance*) with per-file SHA-256 checksums under *an open data licence (proposed CC BY 4.0) to be confirmed at acceptance*, with UniProtKB 2026_04 redistributed under CC BY 4.0. All analysis code, workflow drivers, configuration tables, frozen family-membership tables, locked Conda environment specifications, and external tool version pins will be made available at *repository URL and release tag to be added at acceptance* and archived at Zenodo (*code release DOI to be added at acceptance*) under the MIT licence. Differential-expression contrast tables, the annotation crosswalk, and per-stage compute resources are provided in Table S28.

# References

1. World Health Organization. Taeniasis and cysticercosis [Fact sheet]. Geneva: World Health Organization; 2026 [updated 2026 Nov 24; accessed 2026 Dec 13]. Available from: https://www.who.int/news-room/fact-sheets/detail/taeniasis-cysticercosis
2. Bustos JA, Coyle CM, Thakur KT, Guzman C, Toribio LM, Arroyo G, et al. Taenia solium neurocysticercosis: Its current epidemiological, diagnostic, therapeutic, and control landscapes. PLoS Negl Trop Dis. 2026;20(2):e0013937. https://doi.org/10.1371/journal.pntd.0013937
3. Flisser A, Gauci CG, Zoli A, Martinez-Ocaña J, Garza-Rodriguez A, Dominguez-Alpizar JL, et al. Induction of protection against porcine cysticercosis by vaccination with recombinant oncosphere antigens. Infect Immun. 2004;72(9):5292–7. https://doi.org/10.1128/IAI.72.9.5292-5297.2004
4. Assana E, Kyngdon CT, Gauci CG, Geerts S, Dorny P, De Deken R, et al. Elimination of Taenia solium transmission to pigs in a field trial of the TSOL18 vaccine in Cameroon. Int J Parasitol. 2010;40(5):515–9. https://doi.org/10.1016/j.ijpara.2010.01.006
5. Gauci CG, Jayashi CM, Gonzalez AE, Lackenby J, Lightowlers MW. Protection of pigs against Taenia solium cysticercosis by immunization with novel recombinant antigens. Vaccine. 2012;30(26):3824–8. https://doi.org/10.1016/j.vaccine.2012.04.019
6. Mayta H, Gilman RH, Prendergast E, Castillo JP, Tinoco YO, Garcia HH, et al. Nested PCR for specific diagnosis of Taenia solium taeniasis. J Clin Microbiol. 2008;46(1):286–9. https://doi.org/10.1128/JCM.01172-07
7. González LM, Ramiro R, García L, Parkhouse RM, McManus DP, Gárate T. Genetic variability of the 18 kDa/HP6 protective antigen in Taenia saginata and Taenia asiatica: implications for vaccine development. Mol Biochem Parasitol. 2011;176(2):131–4. https://doi.org/10.1016/j.molbiopara.2010.12.014
8. Johnson KS, Harrison GB, Lightowlers MW, O'Hoy KL, Cougle WG, Dempster RP, et al. Vaccination against ovine cysticercosis using a defined recombinant antigen. Nature. 1989;338(6216):585–7. https://doi.org/10.1038/338585a0
9. Lightowlers MW, Lawrence SB, Gauci CG, Young J, Ralston MJ, Maas D, et al. Vaccination against hydatidosis using a defined recombinant antigen. Parasite Immunol. 1996;18(9):457–62. https://doi.org/10.1111/j.1365-3024.1996.tb01029.x
10. Gonzalez LM, Bonay P, Benitez L, Ferrer E, Harrison LJ, Parkhouse RM, et al. Molecular and functional characterization of a Taenia adhesion gene family (TAF) encoding potential protective antigens of Taenia saginata oncospheres. Parasitol Res. 2007;100(3):519–28. https://doi.org/10.1007/s00436-006-0297-6
11. Gauci CG, Flisser A, Lightowlers MW. A Taenia solium oncosphere protein homologous to host-protective Taenia ovis and Taenia saginata 18 kDa antigens. Int J Parasitol. 1998;28(5):757–60. https://doi.org/10.1016/s0020-7519(98)00034-4
12. Parkhouse RM, Bonay P, González LM, Ferrer E, Gárate T, Aguilar CM, et al. TSOL18/HP6-Tsol, an immunogenic Taenia solium oncospheral adhesion protein and potential protective antigen. Parasitol Res. 2008;102(5):921–6. https://doi.org/10.1007/s00436-007-0853-8
13. Cougle WG, Lightowlers MW, Bogh HO, Rickard MD, Johnson KS. Molecular cloning of Taenia taeniaeformis oncosphere antigen genes. Mol Biochem Parasitol. 1991;45(1):137–46. https://doi.org/10.1016/0166-6851(91)90035-5
14. Gauci CG, Lightowlers MW. Alternative splicing and sequence diversity of transcripts from the oncosphere stage of Taenia solium with homology to the 45W antigen of Taenia ovis. Mol Biochem Parasitol. 2001;112(2):173–81. https://doi.org/10.1016/s0166-6851(00)00364-9
15. Chow C, Gauci CG, Cowman AF, Lightowlers MW. A gene family expressing a host-protective antigen of Echinococcus granulosus. Mol Biochem Parasitol. 2001;118(1):83–8. https://doi.org/10.1016/s0166-6851(01)00373-5
16. Mayta H, Hancock K, Levine MZ, Gilman RH, Farfán MJ, Verastegui M, et al. Characterization of a novel Taenia solium oncosphere antigen. Mol Biochem Parasitol. 2007;156(2):154–61. https://doi.org/10.1016/j.molbiopara.2007.07.017
17. Gauci C, Lightowlers MW. Molecular cloning of genes encoding oncosphere proteins reveals conservation of modular protein structure in cestode antigens. Mol Biochem Parasitol. 2003;127(2):193–8. https://doi.org/10.1016/s0166-6851(03)00005-7
18. Gauci CG, Verástegui MR, Gilman RH, Lightowlers MW. Taenia solium and Taenia ovis: stage-specific expression of the vaccine antigen genes, TSOL18, TSOL16, and homologues, in oncospheres. Exp Parasitol. 2006;113(4):272–5. https://doi.org/10.1016/j.exppara.2006.01.006
19. Jabbar A, Verástegui M, Lackenby JA, Walduck AK, Gauci CG, Gilman RH, et al. Variation in the cellular localization of host-protective oncospheral antigens in Taenia saginata and Taenia solium. Parasite Immunol. 2010;32(9-10):684–95. https://doi.org/10.1111/j.1365-3024.2010.01230.x
20. Martinez-Ocaña J, Romero-Valdovinos M, de Kaminsky RG, Maravilla P, Flisser A. Immunolocalization of TSOL18 and TSOL45-1A, the successful protective peptides against porcine cysticercosis, in Taenia solium oncospheres. Parasit Vectors. 2011;4:3. https://doi.org/10.1186/1756-3305-4-3
21. Gauci CG, Alvarez Rojas CA, Chow C, Lightowlers MW. Limitations of the Echinococcus granulosus genome sequence assemblies for analysis of the gene family encoding the EG95 vaccine antigen. Parasitology. 2018;145(6):807–813. https://doi.org/10.1017/S0031182017001767
22. Korhonen PK, Kinkar L, Young ND, Cai H, Lightowlers MW, Gauci C, et al. Chromosome-scale Echinococcus granulosus (genotype G1) genome reveals the Eg95 gene family and conservation of the EG95-vaccine molecule. Commun Biol. 2022;5(1):199. https://doi.org/10.1038/s42003-022-03125-1
23. Gauci CG. Taenia solium vaccine antigen (TSOL18) gene, complete cds [Internet]. Bethesda (MD): NCBI GenBank; 2017 [updated 2017 Feb 27; accessed 2026 Dec 13]. Accession KY270461.2. Available from: https://www.ncbi.nlm.nih.gov/nuccore/KY270461.2
24. Tsai IJ, Zarowiecki M, Holroyd N, Garciarrubio A, Sánchez-Flores A, Brooks KL, et al. The genomes of four tapeworm species reveal adaptations to parasitism. Nature. 2013;496(7443):57–63. https://doi.org/10.1038/nature12031
25. Pajuelo MJ, Eguiluz M, Dahlstrom E, Requena D, Guzmán F, Ramirez M, et al. Identification and Characterization of Microsatellite Markers Derived from the Whole Genome Analysis of Taenia solium. PLoS Negl Trop Dis. 2015;9(12):e0004316. https://doi.org/10.1371/journal.pntd.0004316
26. Aguilar-Díaz H, Bobes RJ, Carrero JC, Camacho-Carranza R, Cervantes C, Cevallos MA, et al. The genome project of Taenia solium. Parasitol Int. 2006;55 Suppl:S127–30. https://doi.org/10.1016/j.parint.2005.11.020
27. Howe KL, Bolt BJ, Shafie M, Kersey P, Berriman M. WormBase ParaSite - a comprehensive resource for helminth genomics. Mol Biochem Parasitol. 2017;215:2–10. https://doi.org/10.1016/j.molbiopara.2016.11.005
28. Sayers EW, Cavanaugh M, Frisse L, Pruitt KD, Schneider VA, Underwood BA, et al. GenBank 2025 update. Nucleic Acids Res. 2025;53(D1):D56–D61. https://doi.org/10.1093/nar/gkae1114
29. Katz K, Shutov O, Lapoint R, Kimelman M, Brister JR, O'Sullivan C. The Sequence Read Archive: a decade more of explosive growth. Nucleic Acids Res. 2022;50(D1):D387–D390. https://doi.org/10.1093/nar/gkab1053
30. Yuan D, Ahamed A, Athar A, Devaraj R, Gupta D, Haseeb M, et al. The European Nucleotide Archive in 2025. Nucleic Acids Res. 2026;54(D1):D120–D127. https://doi.org/10.1093/nar/gkaf1295
31. UniProt Consortium. UniProt: the Universal Protein Knowledgebase in 2025. Nucleic Acids Res. 2025;53(D1):D609–D617. https://doi.org/10.1093/nar/gkae1010
32. Taenia solium Genome Consortium. Taenia solium isolate TsM genome assembly and annotation, BioProject PRJNA170813 [Internet]. Hinxton (UK): WormBase ParaSite release 19 (WBPS19); 2024 [released 2024 Mar 21; accessed 2026 Dec 13]. Available from: https://ftp.ebi.ac.uk/pub/databases/wormbase/parasite/releases/WBPS19/species/taenia_solium/PRJNA170813/
33. Taenia solium Genome Consortium; National Institute of Allergy and Infectious Diseases (NIAID). Taenia solium genome assemblies GCA_001870725.1 (MEX_genome_complete.1-6-13, PRJNA170813), GCA_002082475.1 (Taenia_v01, PRJNA183343), and GCA_002221735.1 (solium_assembly_v2.54, PRJNA183343) [Internet]. Bethesda (MD): NCBI GenBank (INSDC); 2016–2017 [accessed 2026 Dec 13]. Available from: https://www.ncbi.nlm.nih.gov/datasets/genome/GCA_001870725.1/
34. Eddy SR. Accelerated Profile HMM Searches. PLoS Comput Biol. 2011;7(10):e1002195. https://doi.org/10.1371/journal.pcbi.1002195
35. Paysan-Lafosse T, Andreeva A, Blum M, Chuguransky SR, Grego T, Pinto BL, et al. The Pfam protein families database: embracing AI/ML. Nucleic Acids Res. 2025;53(D1):D523–D534. https://doi.org/10.1093/nar/gkae997
36. Li H. Protein-to-genome alignment with miniprot. Bioinformatics. 2023;39(1):btad014. https://doi.org/10.1093/bioinformatics/btad014
37. Kim D, Paggi JM, Park C, Bennett C, Salzberg SL. Graph-based genome alignment and genotyping with HISAT2 and HISAT-genotype. Nat Biotechnol. 2019;37(8):907–915. https://doi.org/10.1038/s41587-019-0201-4
38. Lundström J, Salazar-Anton F, Sherwood E, Andersson B, Lindh J. Analyses of an expressed sequence tag library from Taenia solium, Cysticerca. PLoS Negl Trop Dis. 2010;4(12):e919. https://doi.org/10.1371/journal.pntd.0000919
39. Li H. Minimap2: pairwise alignment for nucleotide sequences. Bioinformatics. 2018;34(18):3094–3100. https://doi.org/10.1093/bioinformatics/bty191
40. Vasimuddin M, Misra S, Li H, Aluru S. Efficient Architecture-Aware Acceleration of BWA-MEM for Multicore Systems. 2019 IEEE International Parallel and Distributed Processing Symposium (IPDPS). 2019;314–324. https://doi.org/10.1109/ipdps.2019.00041
41. Marçais G, Kingsford C. A fast, lock-free approach for efficient parallel counting of occurrences of k-mers. Bioinformatics. 2011;27(6):764–70. https://doi.org/10.1093/bioinformatics/btr011
42. Danecek P, Bonfield JK, Liddle J, Marshall J, Ohan V, Pollard MO, et al. Twelve years of SAMtools and BCFtools. Gigascience. 2021;10(2):giab008. https://doi.org/10.1093/gigascience/giab008
43. Garrison E, Marth G. Haplotype-based variant detection from short-read sequencing. arXiv [preprint]. 2012:1207.3907. https://doi.org/10.48550/arXiv.1207.3907
44. Wong TKF, Ly-Trong N, Ren H, Demotte P, Baños H, Roger AJ, et al. IQ-TREE 3: phylogenomic inference software using complex evolutionary models. Mol Biol Evol. 2026;43(5):msag117. https://doi.org/10.1093/molbev/msag117
45. Lin Z, Akin H, Rao R, Hie B, Zhu Z, Lu W, et al. Evolutionary-scale prediction of atomic-level protein structure with a language model. Science. 2023;379(6637):1123–1130. https://doi.org/10.1126/science.ade2574
46. Bertoni D, Tsenkov M, Magana P, Nair S, Pidruchna I, Querino Lima Afonso M, et al. AlphaFold Protein Structure Database 2025: a redesigned interface and updated structural coverage. Nucleic Acids Res. 2026;54(D1):D358–D362. https://doi.org/10.1093/nar/gkaf1226
47. Zhang Y, Skolnick J. TM-align: a protein structure alignment algorithm based on the TM-score. Nucleic Acids Res. 2005;33(7):2302–9. https://doi.org/10.1093/nar/gki524
48. Patro R, Duggal G, Love MI, Irizarry RA, Kingsford C. Salmon provides fast and bias-aware quantification of transcript expression. Nat Methods. 2017;14(4):417–419. https://doi.org/10.1038/nmeth.4197
49. Love MI, Huber W, Anders S. Moderated estimation of fold change and dispersion for RNA-seq data with DESeq2. Genome Biol. 2014;15(12):550. https://doi.org/10.1186/s13059-014-0550-8
50. Jones P, Binns D, Chang HY, Fraser M, Li W, McAnulla C, et al. InterProScan 5: genome-scale protein function classification. Bioinformatics. 2014;30(9):1236–40. https://doi.org/10.1093/bioinformatics/btu031
51. Emms DM, Liu Y, Belcher L, Holmes J, Kelly S. OrthoFinder: improved phylogenetic orthology inference with enhanced accuracy and scalability. Nat Methods. 2026;23(7):1327–1333. https://doi.org/10.1038/s41592-026-03126-6
52. Steinegger M, Söding J. MMseqs2 enables sensitive protein sequence searching for the analysis of massive data sets. Nat Biotechnol. 2017;35(11):1026–1028. https://doi.org/10.1038/nbt.3988
53. Waterkeyn J, Gauci C, Cowman A, Lightowlers M. Sequence analysis of a gene family encoding Taenia ovis vaccine antigens expressed during embryogenesis of eggs. Mol Biochem Parasitol. 1997;86(1):75–84. https://doi.org/10.1016/s0166-6851(97)90007-4
54. Olson PD, Zarowiecki M, Kiss F, Brehm K. Cestode genomics - progress and prospects for advancing basic and applied aspects of flatworm biology. Parasite Immunol. 2012;34(2-3):130–50. https://doi.org/10.1111/j.1365-3024.2011.01319.x
55. Wang S, Wang S, Luo Y, Xiao L, Luo X, Gao S, et al. Comparative genomics reveals adaptive evolution of Asian tapeworm in switching to a new intermediate host. Nat Commun. 2016;7:12845. https://doi.org/10.1038/ncomms12845
56. Pajuelo MJ, Eguiluz M, Roncal E, Quiñones-García S, Clipman SJ, Calcina J, et al. Genetic variability of Taenia solium cysticerci recovered from experimentally infected pigs and from naturally infected pigs using microsatellite markers. PLoS Negl Trop Dis. 2017;11(12):e0006087. https://doi.org/10.1371/journal.pntd.0006087
57. Gauci CG, Ito A, Lightowlers MW. Conservation of the vaccine antigen gene, TSOL18, among genetically variant isolates of Taenia solium. Mol Biochem Parasitol. 2006;146(1):101–4. https://doi.org/10.1016/j.molbiopara.2005.10.014
58. Vargas-Calla A, Gomez-Puerta LA, Lopez MT, Garcia HH, Gonzalez AE, Cysticercosis Working Group in Peru. Molecular characterization of the Taenia solium Tso31 antigen and homologous of other Taenia species from Peru. Parasitol Res. 2019;118(4):1307–1309. https://doi.org/10.1007/s00436-018-06195-5
59. Sadlowski H, Schmidt V, Hiss J, Kuehn JA, Schneider CG, Zulu G, et al. Diagnosis of Taenia solium infections based on "mail order" RNA-sequencing of single tapeworm egg isolates from stool samples. PLoS Negl Trop Dis. 2021;15(12):e0009787. https://doi.org/10.1371/journal.pntd.0009787
60. Li WH, Yang Y, Zhang NZ, Wang JK, Liu YJ, Li L, et al. Comparative Transcriptome Analyses of the Developmental Stages of Taenia multiceps. Front Vet Sci. 2021;8:677045. https://doi.org/10.3389/fvets.2021.677045
61. Huang F, Dang Z, Suzuki Y, Horiuchi T, Yagi K, Kouguchi H, et al. Analysis on Gene Expression Profile in Oncospheres and Early Stage Metacestodes from Echinococcus multilocularis. PLoS Negl Trop Dis. 2016;10(4):e0004634. https://doi.org/10.1371/journal.pntd.0004634
62. Santivañez SJ, Hernández-González A, Chile N, Oleaga A, Arana Y, Palma S, et al. Proteomic study of activated Taenia solium oncospheres. Mol Biochem Parasitol. 2010;171(1):32–9. https://doi.org/10.1016/j.molbiopara.2010.01.004

# Figure Legends

**Fig 1. Study design: collapsed copies in reads, species examined, and *Taenia solium* material.**

(A) Schematic of locus collapse: grey boxes represent near-identical copies at separate sites, and the black bar marks a single-copy base difference. Mapping reads onto one collapsed locus creates elevated depth, a minority variant, and head-to-tail split reads. (B) Evidence matrix across 28 species (Table S1; antigens in Table S2): colour strips group taxa, dots show runs used, hatched cells mark unassessed intervals, and blanks mark unused data. (C) *T. solium* genomic libraries grouped by genotype (symbols/colours consistent across figures; grey, unused for depth), with single-copy depth bars for five libraries and squares for 33 RNA-seq libraries by stage (Table 1).

**Fig 2. The *TSOL18* locus of *Taenia solium*: assembled contigs, read depth, junctions, and a compatible arrangement.**

(A) Contigs carrying *TSOL18* in all four *T. solium* assemblies, aligned forward on *TSOL18*, with lengths at right (Fig S1). (B) Read depth along WBPS19 contig_01408 relative to single-copy depth (dashed line, 1) across five libraries (Fig S2, Fig S3); shading marks the 5,363-bp unit, bracket the flank, N ambiguous sites, triangle H69Y, and glyphs exons/introns. (C) Split-read junction copies per haploid genome (95% intervals) in Peruvian genotype 1 HiSeq paired-end (Table S3), aligned to B: internal arcs below the contig line, point/exit stubs above. (D) Compatible two-inverted-arm model (not to scale; arm sizes unresolved) and the linkage-excluded alternative.

**Fig 3. The 18K unit across *Taenia* species and the *Taenia multiceps* array in long reads.**

(A) Assembled 18K unit and flank loci across species on one scale (not copy numbers; Fig 4E, Table S4); *T. multiceps* LG5 array in B. (B) *T. multiceps* LG5 array (top; arm 2 light grey; `//`, gaps) aligned on 18.15–18.27 Mb above its dot plot against *T. solium* contig_01408 (solid, direct; dashed, inverted; y-axis schematic: unit, flank, *TSOL18*). (C) PacBio reads spanning each junction (mapping quality ≥ 20; open circles, 0) on the shared axis. (D) Total (filled) and consecutive head-to-tail (open) units per read (*n* = 435). (E) J-sequence typing, with inner-J 25-mer copies below. (F) Reads spanning intervals (open circles, 0; Fig S4).

**Fig 4. Copy number of *Taenia solium* vaccine-antigen loci, paralogous variants, and cross-species 18K copies.**

(A) Haploid copy-number estimates for *TSOL18* (unit body), *TSOL16*, *Tso31*, and the *Tso31*-like locus from read depth (filled) and 25-mers (open), with joint estimates and 95% intervals as ticks (Fig S5–Fig S8, Table 2, Table S5). For *TSOL18*, the joint estimate from read depth and the Y69 read fraction across five libraries gives 4–5 complete units per haploid genome (4.3, 3.6–5.2), whereas the mapping-free 25-mer estimate on the three Illumina libraries gives 5–7 (4–7 without the GC-biased GA IIx library). (B, C) Read fractions carrying *TSOL18* Y69 (B) and TSOL16B-type bases (C) across *T. solium* libraries, with 95% binomial intervals (Table S6, Table S7, Fig S9). (D) Single-copy control: heterozygous-looking sites per kb against window depth. (E) Cross-species 18K copy number across *Taenia* libraries with single-copy bands (grey); reads do not support the second assembled *T. multiceps* arm, and library counts are limited (Fig S10, Table S4).

**Fig 5. Distribution of the FnIII-like oncosphere-antigen family and limits of detection.**

(A) Annotated gene models carrying OAF or oncA-like units per gene set, coloured by named type, with BUSCO completeness on the right (Fig S11–Fig S15, Table S8–Table S14). Diamonds mark six undecided *Mesocestoides corti* models; the triangle marks *Dipylidium caninum* after removing *T. multiceps* contaminant contigs. Counts reflect assemblies, not family sizes. (B) Pooled recall of simulated diverged named-type units (95% intervals); vertical lines mark Taeniidae–Mesocestoididae (dotted) and Taeniidae–Hymenolepididae (dashed) splits, with pair-rate quartiles shaded (Fig S16, Table S15). (C) *T. multiceps* arrays aligned above bracketed *Hymenolepis microstoma* intervals linked by anchor genes (grey lines; Fig S17–Fig S19, Table S16–Table S20).

**Fig 6. Gene models of the FnIII-like oncosphere-antigen family: spliced-read support, split genes and evidence.**

(A) *TSOL18* on contig_01408 of *Taenia solium*: curated model (filled) and WBPS19 and GenBank models (open) under stage-group splice arcs (style by model; dashed brackets, 0 reads; *n*, libraries; right, supported introns). Bottom, 3′-end zoom (pooled libraries) with intron-2 acceptors (2,951 and 2,956 bp), stop codon and 3′-UTR junctions. (B) Split gene across three contigs in transcript order with mRNA and EST tracks (dashed lines, cross-contig links; no spanning RNA-seq read) and TsM_000334200 with its EST on one bp scale. (C) Tiles by evidence class, fragment outline, transcript join and contig-edge mark; key counts are of 42 OAF models (Fig S20, Table S21, Table S22).

**Fig 7. Stage of transcription of the oncosphere-antigen family gene models in *Taenia solium*.**

(A) Unique spliced fragments in stool-derived egg libraries 1 and 2 (full depth). Hexagons and dark dots, other multi-exon genes; coloured marks, 42 OAF models on selected models (filled, coding; open, 3′-UTR; dashed lines, chosen *k*, Fig S21); *Tsol15* (joined) combines TsM_000085200 and TsM_000120000. Counts at collapsed loci sum over copies (*TSOL18*: 4–5 complete units per haploid genome by the joint estimate from read depth and the Y69 read fraction across five libraries [4.3, 3.6–5.2]; mapping-free 25-mer estimate on the three Illumina libraries, 5–7 [4–7 without the GC-biased GA IIx library]). (B) Spliced share of exon fragments per library and metacestode range. (C) Mean coding-intron spliced fragments per million mapped fragments per stage group (*n*, libraries; dot, ≥ 2 libraries; grey, 0; 15 zero-fragment and 4 single-exon models omitted); studies are not compared. Top strip, family type; unnamed columns show the five core digits of TsM_00XXXXX00 (full identifiers in Table S21, Table S23; Fig S22, Fig S23, Table S24).

**Fig 8. Stage transcription of FnIII-like oncosphere-antigen family types in three other taeniids.**

Transcripts per million (TPM) summed across gene models per OAF type and stage library in *Taenia multiceps*, *Echinococcus multilocularis*, and *Echinococcus granulosus* (colour and numerals; k, thousands; dashes, not applicable). Rows show genus-specific named types plus pooled divergent, unnamed, and mixed OAF–oncA classes; the right column flags split or disrupted models (*k*/*n*). Library counts (*n*) appear per stage; single libraries per stage are descriptive only. *T. multiceps* oncospheres are hatched, and *E. granulosus* oncospheres are activated, with an egg-containing adult comparator (Fig S24, Fig S25, Table S25).

# Tables

**Table 1.** *Taenia solium* material: assemblies, genomic libraries and RNA-seq libraries

**A. Assemblies**

| Assembly | Genotype<sup>a</sup> | Accessions | Size (Mb) | Sequences (n) | N50 (kb) | BUSCO complete (%) | Built from the runs | Independence |
|:---|:---|:---|---:|---:|---:|---:|:---|:---|
| WBPS19 (PRJNA170813) | Mexican reference genotype | BioProject PRJNA170813; publication: PRJNA16816<sup>b</sup> | 122.4 | 11,237 | 68.0 | 71.9 | SRR522869, SRR524725, SRR522868 | reference assembly and gene set |
| GCA\_001870725.1 | Mexican reference genotype | BioProject PRJNA170813; BioSample SAMN01090682 | 129.6 | 12,834 | 166.0 | 72.5 | SRR522869, SRR524725, SRR522868 | – |
| GCA\_002082475.1 | Peruvian material | BioProject PRJNA183343; BioSample SAMN01840458 | 114.4 | 17,126 | 39.8 | 71.2 | SRR646564, SRR650708 | – |
| GCA\_002221735.1 | Peruvian material | BioProject PRJNA183343; BioSample SAMN03144737 | 116.4 | 17,275 | 44.0 | 70.7 | SRR646564, SRR650708, SRR644531 | not independent of GCA\_002082475.1 |

**B. Genomic libraries**

| Library | Run | Material as the source states it | BioSample; BioProject | Instrument; reads; insert | Bases (Gb) | Single-copy depth (reads per base)<sup>c</sup> | Host reads (%)<sup>d</sup> | Used for |
|:---|:---|:---|:---|:---|---:|---:|---:|:---|
| **Mexican reference genotype** | | | | | | | | |
| 454 Titanium | SRR522869 | cysticerci from one infected pig (BioSample); the number of cysts pooled is not stated | BioSample SAMN01090682; BioProject PRJNA170813 | 454 GS FLX Titanium; single, mean 544 nt | 3.5 | 9.25<br>(9.12–9.45) | 0.03 | read depth; read counts at variant sites; assemblies WBPS19 (PRJNA170813), GCA\_001870725.1 |
| **Mexican genotype A** | | | | | | | | |
| GA IIx | SRR524725 | cysticerci from one infected pig (BioSample); the number of cysts pooled is not stated | BioSample SAMN01090682; BioProject PRJNA170813 | Illumina Genome Analyzer IIx; paired, 2 × 74 nt; nominal insert 560 bp; measured insert median 506 bp | 9.3 | 32.23<br>(31.64–32.80) | 0.04 | read depth (GC-linked excess at the TSOL18 locus); read counts at variant sites; assemblies WBPS19 (PRJNA170813), GCA\_001870725.1 |
| **Mexican pool** | | | | | | | | |
| 454 GS20 | SRR522868 | cysticerci from one infected pig (BioSample); the number of cysts pooled is not stated | BioSample SAMN01090682; BioProject PRJNA170813 | 454 GS 20; single, mean 104 nt | 1.7 | 5.35<br>(5.28–5.41) | 0.29 | read depth; read counts at variant sites; assemblies WBPS19 (PRJNA170813), GCA\_001870725.1 |
| **Peruvian genotype 1** | | | | | | | | |
| HiSeq paired-end | SRR646564 | publication: cysticerci from one naturally infected pig, DNA of the cysts pooled; the BioSample describes a tapeworm from a human host (conflicting records) | BioSample SAMN01840458; BioProject PRJNA183343 | Illumina HiSeq 2000; paired, 2 × 104 nt; nominal insert 350 bp; measured insert median 307 bp | 26.8 | 21.43<br>(21.21–21.62) | 0.13 | read depth; read counts at variant sites; assemblies GCA\_002082475.1, GCA\_002221735.1 |
| HiSeq mate-pair | SRR650708 | publication: cysticerci from one naturally infected pig, DNA of the cysts pooled; the BioSample describes a tapeworm from a human host (conflicting records) | BioSample SAMN01840458; BioProject PRJNA183343 | Illumina HiSeq 2000; paired, 104 + 100 nt; nominal insert 3,500 bp; measured insert median 324 bp | 100.1 | 15.43<br>(15.25–15.59) | 0.16 | read depth; read counts at variant sites; assemblies GCA\_002082475.1, GCA\_002221735.1 |
| **Peruvian genotype 2** | | | | | | | | |
| 454 | SRR644531 | publication: one tapeworm segment (gravid proglottid) for the 454 data; SRA title and BioSample give conflicting origins | BioSample SAMN01840459; BioProject PRJNA183343 | 454 GS FLX; single, mean 502 nt | 1.7 | 4.11<br>(3.62–4.74) | 0.01 | read counts at variant sites; assemblies GCA\_002221735.1; not used for depth: too uneven for locus copy number |
| **Zambian material** | | | | | | | | |
| Zambian genomic run | SRR14668031<sup>e</sup> | proglottids of a tapeworm expelled after treatment of a carrier (publication); one or several proglottids not stated | BioSample SAMN19369456; BioProject PRJNA733169 | Illumina MiSeq; paired, 2 × 251 nt; measured insert median 189 bp | 1.0 | 0.43<br>(0.39–0.46) | 0.01 | read counts at variant sites; not used for depth: single-copy depth too low for depth |

**C. RNA-seq and EST libraries**

| Stage group | Libraries (n) | Material and host | Accessions | Instrument; reads; library preparation | Note |
|:---|---:|:---|:---|:---|:---|
| **Sadlowski et al. 2021** | | | | | |
| egg, stool-derived<sup>f</sup> | 2 | egg (contains oncosphere); 2 eggs per library; host: human stool (eggs shed by tapeworm carrier), Zambia | BioProject PRJNA733169; GEO GSE175668; runs SRR14668032–SRR14668033 | BGISEQ-500; paired, mean 100 nt; SMART-Seq2 (oligo-dT, non-stranded) on 2 manually disrupted eggs; whole-transcriptome amplification | read counts at variant sites: Zambian egg library 1, Zambian egg library 2 |
| **Castaneda-Carpio et al. 2025** | | | | | |
| cysticercus, not cultured | 3 | whole cyst, not cultured; host: pig skeletal muscle (naturally infected, Peru) | BioProject PRJNA1218421; GEO GSE288552; runs SRR32203151, SRR32203158–SRR32203159 | NextSeq 500; paired, mean 72–73 nt; Illumina Stranded mRNA Prep (polyA); each library = pool of 4 cysts | each library pools four cysts |
| cysticercus, 6 h in culture, not evaginated | 6 | whole cyst, cultured, non-evaginated; host: pig skeletal muscle (naturally infected, Peru) | BioProject PRJNA1218421; GEO GSE288552; runs SRR32203152–SRR32203157 | NextSeq 500; paired, mean 72–73 nt; Illumina Stranded mRNA Prep (polyA); each library = pool of 4 cysts | each library pools four cysts |
| cysticercus, evaginated, 24–48 h | 6 | whole cyst, cultured, evaginated; host: pig skeletal muscle (naturally infected, Peru) | BioProject PRJNA1218421; GEO GSE288552; runs SRR32203145–SRR32203150 | NextSeq 500; paired, mean 70–73 nt; Illumina Stranded mRNA Prep (polyA); each library = pool of 4 cysts | each library pools four cysts |
| cysticercus, evaginated, 120 h | 6 | whole cyst, cultured, evaginated; host: pig skeletal muscle (naturally infected, Peru) | BioProject PRJNA1218421; GEO GSE288552; runs SRR32203139–SRR32203144 | NextSeq 500; paired, mean 72 nt; Illumina Stranded mRNA Prep (polyA); each library = pool of 4 cysts | each library pools four cysts |
| **Orrego et al. 2024** | | | | | |
| vesicular cyst, bladder wall | 3 | vesicular (parenchymal-type) cyst bladder wall; host: pig skeletal muscle (naturally infected, Peru) | BioProject PRJNA1108604; GEO GSE266860; runs SRR28957000–SRR28957002 | Illumina HiSeq 4000; paired, mean 150 nt; QIAseq FastSelect rRNA HMR removal (human/mouse/rat rRNA probes) + NEBNext Ultra II RNA (non-directional) | scolex and bladder-wall libraries come from the same three cysts; the pairing is not stated in the records |
| scolex | 3 | scolex dissected from vesicular cyst; host: pig skeletal muscle (naturally infected, Peru) | BioProject PRJNA1108604; GEO GSE266860; runs SRR28956998–SRR28956999, SRR28957006 | Illumina HiSeq 4000; paired, mean 150 nt; QIAseq FastSelect rRNA HMR removal (human/mouse/rat rRNA probes) + NEBNext Ultra II RNA (non-directional) | scolex and bladder-wall libraries come from the same three cysts; the pairing is not stated in the records |
| racemose cyst, bladder wall | 3 | racemose (subarachnoid) cyst bladder wall; host: human (neurosurgical resection, INCN Lima, Peru) | BioProject PRJNA1108604; GEO GSE266860; runs SRR28957003–SRR28957005 | Illumina HiSeq 4000; paired, mean 150 nt; QIAseq FastSelect rRNA HMR removal (human/mouse/rat rRNA probes) + NEBNext Ultra II RNA (non-directional) | – |
| **Wang et al. 2021** | | | | | |
| cysticercus, not cultured, second study | 1 | whole cysticercus (*Cysticercus cellulosae*); host: pig (*Cysticercus cellulosae*; China; host tissue not stated in GEO) | BioProject PRJNA328007; GEO GSE84086; runs SRR3745304 | Illumina HiSeq 4000; paired, mean 125 nt; not described (Illumina HiSeq 4000 PE) | – |
| **Expressed sequence tags (dbEST)** | | | | | |
| dbEST libraries | 7 | stage as labelled in dbEST: cysticercus 5 libraries; adult 2 libraries | BioSamples SAMN00152688, SAMN00152689, SAMN00153491, SAMN00153492, SAMN00168303, SAMN00168559, SAMN01125803 | Sanger; 74,730 sequences | – |

SRA, ENA, GenBank and WormBase ParaSite records retrieved between 2026-12-11 and 2026-12-12.

<sup>a</sup> Genotype labels follow the reads, not the records: libraries of one genotype carry the same homozygous bases at sites where the Mexican and Peruvian Illumina libraries are homozygous for different bases, and the 454 GS20 library carries both bases at such sites (a pool) (Table S7); the three Mexican libraries share one BioSample. 'Mexican' and 'Peruvian' name genotypes by the accession; the provenance of the Peruvian material cannot be verified.

<sup>b</sup> BioProject cited by the genome publication; it holds no runs.

<sup>c</sup> Mean read depth over the coding sequence of 678 single-copy genes (BUSCO metazoa odb10 set); second line: 95% bootstrap interval over genes. The five libraries used for read depth are the 'five interpretable libraries'; Mexican genotype A, GA IIx and the two Peruvian genotype 1 HiSeq libraries are the 'three Illumina libraries'.

<sup>d</sup> Share of all reads (or read pairs) assigned to pig or human, from a sample of the reads not mapped to the *T. solium* assembly.

<sup>e</sup> The TSOL18 unit of this run is at 29 times its single-copy depth, which is not explained; its count at the Y69 site shows only that Y69 is not at the fraction seen in the three genotypes with usable depth.

<sup>f</sup> Stool-derived eggs; the libraries contain the oncosphere and mostly genomic DNA. No oncosphere or adult RNA-seq of *T. solium* exists in the public archives; the genotype of the RNA-seq material was not determined.

–, not applicable; GA IIx, Illumina Genome Analyzer IIx; EST, expressed sequence tag; GEO, Gene Expression Omnibus; N50, length such that sequences of at least this length hold half of the assembly; BUSCO, benchmarking universal single-copy orthologues.

---

**Table 2.** Copy number of the vaccine-antigen loci of *Taenia solium* by read depth and by k-mers

**A. Joint estimates over libraries**

| Estimate and library set | Copies per haploid genome (95% interval)<sup>a</sup> | Supported copy numbers | Libraries (n) |
|:---|---:|:---|---:|
| **TSOL18 unit body (positions 1–4,609; target of the joint estimate)** | | | |
| Read depth and Y69 read fraction, five interpretable libraries | 4.3 (3.6–5.2)<sup>b</sup> | 4–5 | 5 |
| Read depth, Y69 read fraction and head-to-tail junctions, five interpretable libraries<sup>c</sup> | 4.3 (3.6–5.3) | 4–5 | 5 |
| Read depth, five interpretable libraries | 4.6 (3.6–5.9) | 4–5 | 5 |
| Read depth, four libraries without GA IIx | 4.3 (3.2–5.6) | 4–5 | 4 |
| k-mers, three Illumina libraries | 5.6 (4.0–7.8) | 5–7 | 3 |
| k-mers, two Illumina libraries without GA IIx | 5.1 (3.4–7.5) | 4–7 | 2 |
| **Flank of the TSOL18 unit** | | | |
| Read depth, five interpretable libraries | 2.3 (1.8–2.9) | 2 | 5 |
| k-mers, three Illumina libraries | 2.7 (1.9–3.7) | 2–3 | 3 |
| **TSOL18 coding sequence** | | | |
| Read depth and Y69 read fraction, five interpretable libraries | 4.4 (3.6–5.9) | 4–6 | 5 |
| Read depth, five interpretable libraries | 4.8 (3.8–6.3) | 4–6 | 5 |
| k-mers, three Illumina libraries | 6.1 (4.4–8.5) | 5–8 | 3 |
| **TSOL16 contig (contig\_02541)** | | | |
| Read depth and TSOL16B-type read fraction, five interpretable libraries | 3.9 (3.3–4.9) | 4 | 5 |
| Read depth, five interpretable libraries | 4.2 (3.3–5.2) | 4–5 | 5 |
| k-mers, three Illumina libraries | 4.8 (3.4–6.6) | 4–6 | 3 |
| k-mers, two Illumina libraries without GA IIx | 4.5 (3.1–6.7) | 4–6 | 2 |
| **Tso31, single-copy control** | | | |
| Read depth, five interpretable libraries | 1.1 (1.0–1.4) | 1 | 5 |
| k-mers, three Illumina libraries | 1.0 (1.0–1.4) | 1 | 3 |

**B. Values per library: copies per haploid genome, sequence dosage and shares**

| Measure | Mexican reference genotype<br>454 Titanium | Mexican genotype A<br>GA IIx | Mexican pool<br>454 GS20 | Peruvian genotype 1<br>HiSeq paired-end | Peruvian genotype 1<br>HiSeq mate-pair | Range, four libraries other than GA IIx |
|:---|---:|---:|---:|---:|---:|---:|
| **TSOL18 unit body (positions 1–4,609; target of the joint estimate)** | | | | | | |
| Read depth<sup>d</sup> | 3.90 | 6.42 | 3.82 | 4.30 | 5.34 | 3.82–5.34 |
| k-mers<sup>e</sup> | – | 7.09 | – | 4.44 | 5.82 | – |
| **Whole TSOL18 unit (5,363 bp; 5,366 bp in** ***Taenia multiceps*****)** | | | | | | |
| Read depth<sup>f</sup> | 4.10<br>(3.61–4.50) | 6.47<br>(4.96–6.97) | 3.97<br>(3.40–4.24) | 4.53<br>(3.93–4.88) | 5.67<br>(4.62–6.08) | 3.97–5.67 |
| k-mers<sup>g</sup> | – | 7.32<br>(5.82–8.64) | – | 4.50<br>(4.12–5.06) | 6.00<br>(5.09–7.00) | – |
| Read depth, GC-adjusted<sup>h</sup> | – | 4.33<br>(3.19–5.88) | – | – | – | – |
| **Junctions of the TSOL18 unit** | | | | | | |
| Head-to-tail junction<sup>i</sup> | 5.12<br>(3.41–7.81) | 5.60<br>(3.14–12.18) | 2.52<br>(0.97–5.81) | 5.29<br>(3.64–8.01) | 4.68<br>(2.77–8.67) | 2.52–5.29 |
| Unit-to-flank junction<sup>i</sup> | 1.67<br>(0.88–3.05) | 4.05<br>(2.24–8.89) | 0.36<br>(0.01–2.15) | 1.91<br>(1.18–3.18) | 3.75<br>(2.17–7.07) | 0.36–3.75 |
| **Flank of the TSOL18 unit** | | | | | | |
| Read depth<sup>f</sup> | 1.85<br>(1.62–2.03) | 3.01<br>(2.31–3.24) | 2.01<br>(1.72–2.14) | 2.19<br>(1.90–2.36) | 2.66<br>(2.17–2.85) | 1.85–2.66 |
| k-mers<sup>g</sup> | – | 3.14<br>(2.46–3.77) | – | 2.31<br>(2.00–2.62) | 2.73<br>(2.27–3.18) | – |
| **TSOL18 coding sequence** | | | | | | |
| Read depth<sup>f</sup> | 3.81<br>(2.46–7.25) | 7.95<br>(5.31–11.37) | 3.31<br>(2.26–5.02) | 4.20<br>(3.09–5.63) | 5.78<br>(4.13–7.82) | 3.31–5.78 |
| k-mers<sup>g</sup> | – | 8.54<br>(7.73–9.60) | – | 4.38<br>(4.06–4.81) | 6.46<br>(5.82–7.00) | – |
| Read depth, GC-adjusted<sup>h</sup> | – | 4.82<br>(3.55–6.55) | – | – | – | – |
| **TSOL16 contig (contig\_02541)** | | | | | | |
| Read depth<sup>f</sup> | 3.67<br>(2.77–4.45) | 5.05<br>(3.29–5.84) | 3.52<br>(2.70–3.97) | 4.10<br>(3.12–4.70) | 4.72<br>(3.25–5.36) | 3.52–4.72 |
| k-mers<sup>g</sup> | – | 5.41<br>(4.68–6.18) | – | 4.19<br>(3.75–4.75) | 4.91<br>(4.09–5.82) | – |
| **Tso31, single-copy control** | | | | | | |
| Read depth<sup>f</sup> | 1.09<br>(0.78–1.77) | 1.05<br>(0.76–1.41) | 1.14<br>(0.85–1.57) | 1.04<br>(0.87–1.23) | 1.22<br>(0.96–1.56) | 1.04–1.22 |
| k-mers<sup>g</sup> | – | 0.86<br>(0.73–1.09) | – | 1.00<br>(0.81–1.19) | 1.09<br>(0.91–1.36) | – |
| **Tso31-like locus** | | | | | | |
| Read depth<sup>f</sup> | 1.30<br>(0.84–2.24) | 1.72<br>(1.21–2.50) | 0.98<br>(0.66–1.53) | 0.17<br>(0.14–0.24)<sup>j</sup> | 0.20<br>(0.15–0.28)<sup>j</sup> | 0.17–1.30 |
| k-mers<sup>g</sup> | – | NA<sup>k</sup> | – | 0.00<br>(0.00–0.00) | 0.00<br>(0.00–0.00) | – |
| **OAF and oncA-like loci** | | | | | | |
| Sequence dosage, OAF loci (88)<sup>l</sup> | 3.05<br>(2.88–3.21) | 3.70<br>(3.53–3.87) | 2.78<br>(2.66–2.91) | 3.09<br>(2.96–3.18) | 3.38<br>(3.23–3.50) | 2.78–3.38 |
| Sequence dosage, oncA-like loci (38)<sup>l</sup> | 3.31<br>(3.07–3.56) | 6.16<br>(5.66–6.56) | 3.53<br>(3.29–3.72) | 3.95<br>(3.71–4.12) | 5.18<br>(4.86–5.45) | 3.31–5.18 |
| Sequence dosage, loci inside the mixed gene models (5)<sup>l</sup> | 1.17<br>(0.97–1.41) | 1.62<br>(1.31–1.92) | 1.31<br>(1.02–1.50) | 1.29<br>(1.09–1.42) | 1.53<br>(1.33–1.72) | 1.17–1.53 |
| **Share at 1.5 times single-copy depth or more** | | | | | | |
| OAF loci (88)<sup>m</sup> | 48.9 | 67.0 | 50.0 | 53.4 | 59.1 | 48.9–59.1 |
| Genes of large orthogroups (1,131)<sup>m</sup> | 37.5 | 46.2 | 41.5 | 41.0 | 45.5 | 37.5–45.5 |
| All other genes (12,299)<sup>m</sup> | 10.6 | 13.3 | 11.3 | 11.0 | 12.2 | 10.6–12.2 |
| Assembly<sup>n</sup> | 15.0 | 17.2 | 15.2 | 15.3 | 16.4 | 15.0–16.4 |

**C. Genome size**

| Estimate | Library or assembly | Size (Mb) |
|:---|:---|---:|
| 21-mer spectrum, model-free<sup>o</sup> | Peruvian genotype 1, HiSeq paired-end, complete run | 245–253 |
| 21-mer spectrum, GenomeScope2<sup>p</sup> | Peruvian genotype 1, HiSeq paired-end, complete run | 247–249 |
| Read depth, mapping-based<sup>q</sup> | four interpretable libraries other than GA IIx | 190–236 |
| Read depth, mapping-based | Mexican genotype A, GA IIx | 222 |
| Assembled | WBPS19 (PRJNA170813) | 122.4 |

No size is given as the true genome size: the estimates of part C are reported side by side. The Peruvian genotype 2 library and the Zambian genomic run are not usable for depth and are not shown.

<sup>a</sup> Joint estimate: maximum-likelihood copies per haploid genome over the libraries of the set with a per-library excess term, and its 95% likelihood interval; supported copy numbers: integers within 1.92 log-likelihood units of the maximum. No integer is derived as the copy number.

<sup>b</sup> The estimate stated in the text: 4–5 complete units per haploid genome; 4 and 5 are not distinguished. It is always stated together with the k-mer estimates of the three Illumina libraries taken alone (5–7; 4–7 without the GC-biased GA IIx library). It refers to the unit body (contig\_01408:1–4,609), as do all estimates of the TSOL18 unit in part A.

<sup>c</sup> Assumes the arrangement compatible with the junction counts: two inverted arms of head-to-tail units with a flank at each outer end; arm sizes and order are not resolved.

<sup>d</sup> Read depth of the unit body relative to single-copy depth of the same library, GC-corrected (the values the joint estimate of part A is fitted to); its interval is that of the joint estimate.

<sup>e</sup> Median count of the 25-mers of the unit body unique in the assembly divided by the single-copy baseline of the same library.

<sup>f</sup> Read depth of the locus relative to the single-copy depth of the same library, GC-corrected; second line: 95% interval of the single-library technical model.

<sup>g</sup> Median count of the k-mers unique in the assembly divided by the single-copy k-mer baseline; second line: inter-quartile range of the k-mer counts. The 454 libraries give no usable k-mer counts (homopolymer errors, low depth).

<sup>h</sup> Mexican genotype A, GA IIx: GC-linked excess at the TSOL18 locus; value after GC adjustment with its 95% interval. GA IIx values are shown only as that library; no range ends at them.

<sup>i</sup> Split reads across the junction relative to the single-copy junction expectation of the same library; second line: 95% interval with over-dispersion. Under the compatible arrangement the number of head-to-tail junctions equals the number of complete units.

<sup>j</sup> Deleted in Peruvian genotype 1 (homozygous deletion, shown by read depth and by k-mers); the read-depth target extends beyond the deleted sequence, so its depth is not zero.

<sup>k</sup> The locus k-mer counts of the GA IIx library are not used (GC-linked bias of that library at collapsed loci).

<sup>l</sup> Summed read depth of the coding sequence of all assembled loci of a class relative to the assembled sequence (n loci in brackets); second line: 95% interval. A lower bound for diverged copies; the loci inside the mixed gene models are also counted in the two other rows.

<sup>m</sup> Per cent of loci or genes (n in brackets) at 1.5 times single-copy depth or more; genes of large orthogroups (at least ten *T. solium* genes) and all other genes exclude the family genes.

<sup>n</sup> Per cent of the assembly in 1-kb windows at 1.5 times single-copy depth or more (collapsed sequence).

<sup>o</sup> k-mer mass above the error trough divided by the single-copy peak, with the peak taken as the mode and as the single-copy 25-mer value; the spectra of the GA IIx library (GC-biased) and of the mate-pair subsample give no usable estimate.

<sup>p</sup> Haploid length of the fits with one and two sets of chromosomes; heterozygosity 0.03–0.08% (the fit gives per cent).

<sup>q</sup> Bases mapped divided by single-copy depth, GC-corrected; counts only sequence present in the assembly.

–, not applicable; NA, not assessed; GA IIx, Illumina Genome Analyzer IIx; OAF, FnIII-like oncosphere-antigen family.

---

**Table 3.** Named members of the family in *Taenia solium*

**A. Gene model and predictions**

| Name | Gene model | Named type | Selected model | Evidence class | Protein (aa) | Fragment flag | Predicted topology<sup>a</sup> |
|:---|:---|:---|:---|:---|---:|:---|:---|
| *TSOL18* | TsM\_000390400 | 18K type | curated | RNA-supported | 130 | – | predicted secreted |
| *TSOL16A* | TsM\_000130200 | 16K type | WBPS19 | RNA-supported | 133 | – | predicted secreted |
| TSO45 type | TsM\_000794200 | 45W type | WBPS19 | RNA-supported in part | 239 | – | predicted signal peptide; C-terminal hydrophobic segment, predicted GPI-anchor signal |
| TSO45 type | TsM\_001089600 | 45W type | WBPS19 | homology only | 253 | – | predicted signal peptide; C-terminal hydrophobic segment, predicted GPI-anchor signal |
| *TSO45-1A* type, 5' part | no WBPS19 gene model | 45W type | 5' fragment | fragment of a gene split across contigs | 124<sup>b</sup> | fragment of the same gene (shown by a transcript) | not called: incomplete model |
| *TSO45-4* type | TsM\_001089500 | 45W type | completed from GCA\_001870725.1 | fragment of a gene split across contigs | 252 | fragment of the same gene (shown by a transcript) | predicted signal peptide; C-terminal hydrophobic segment, predicted GPI-anchor signal |
| *TSO45-1* type, 3' part | TsM\_000501100 | no FnIII unit | 3' fragment | fragment of a gene split across contigs | 73<sup>b</sup> | fragment of the same gene (shown by a transcript) | not called: incomplete model |
| unnamed<sup>c</sup> | TsM\_000334200 | divergent, nearest type 45W | hybrid of curated and WBPS19 | RNA-supported | 159 | – | predicted signal peptide; C-terminal hydrophobic segment, predicted GPI-anchor signal |
| *Tso31* | TsM\_000203200 | Tso31 type | curated | RNA-supported | 253 | – | predicted signal peptide; C-terminal hydrophobic segment, predicted GPI-anchor signal |
| Tso31-like | TsM\_000203100 | divergent, nearest type Tso31 | WBPS19 | homology only | 155 | – | predicted signal peptide; C-terminal hydrophobic segment, predicted GPI-anchor signal |
| Tso31-like | TsM\_000819700 | divergent, nearest type Tso31 | completed from GCA\_001870725.1 | fragment of a gene split across contigs | 156 | fragment of the same gene (shown by a transcript) | predicted signal peptide; C-terminal hydrophobic segment, predicted GPI-anchor signal |
| *Tsol15*, 3' part | TsM\_000120000 | divergent, nearest type 45W | 3' fragment | fragment of a gene split across contigs | 135<sup>b</sup> | fragment of the same gene (shown by a transcript) | not called: incomplete model |
| *Tsol15*, 5' part | TsM\_000085200 | divergent, nearest type Tso31 | joined across contigs | fragment of a gene split across contigs | 326<sup>b</sup> | fragment of the same gene (shown by a transcript) | not called: incomplete model |

**B. Evidence from reads and RNA**

| Name | Egg RNA evidence class, selected model<sup>d</sup> | Spliced egg fragments, coding introns (library 1/2) | Spliced egg fragments, UTR introns (library 1/2)<sup>e</sup> | Copies by read depth<sup>f</sup> | Copies by k-mers<sup>g</sup> | Coding differences between copies (n) | Published variant base on reads<sup>h</sup> |
|:---|:---|---:|---:|---:|---:|---:|:---|
| *TSOL18* | spliced, both libraries, strong | 1,200/2,334 | 1,139/2,869 | 4.20 | 4.31–6.27 | 1 | H69Y: 22–28%<sup>i</sup> |
| *TSOL16A* | spliced, both libraries | 1/0 | 2/183 | 4.06 | 4.25–4.73 | 2 | T37M/Y38H: 20–33%<sup>i</sup> |
| TSO45 type | spliced, one library | 4/0 | – | 1.55 | 1.27–1.38 | 2 | 1/17 sites seen |
| TSO45 type | no spliced read | 0/0 | – | 1.19 | 1.00–1.19 | 1 | – |
| *TSO45-1A* type, 5' part | no spliced read | 0/0 | – | 4.37 | 3.62–4.36 | 19 | 16/20 sites seen<sup>j</sup> |
| *TSO45-4* type | no spliced read | 0/0 | – | 2.25 | 1.25–1.54 | 7 | 0/1 sites seen |
| *TSO45-1* type, 3' part | spliced, both libraries | 8/2 | – | 5.53 | 5.06–6.18 | 8 | – |
| unnamed<sup>c</sup> | spliced, both libraries, strong | 5/275 | – | 1.09 | 1.00–1.12 | 0 | – |
| *Tso31* | no spliced read | 0/0 | – | 1.09 | 1.00–1.27 | 0 | – |
| Tso31-like | no spliced read | 0/0 | – | 0.98<sup>k</sup> | 0.00–0.00 | 0 | – |
| Tso31-like | no spliced read | 0/0 | – | 2.09 | 1.88–3.27 | 1 | – |
| *Tsol15*, 3' part | spliced, both libraries, strong | 8/356 | 11/485 | 2.02 | 1.91–2.00 | 1 | – |
| *Tsol15*, 5' part | spliced, both libraries, strong | 8/356 | 11/485 | NA | 0.94–1.27 | 0 | – |

**C. Published results and conservation**

| Name | Published name | Immunisation trial, reference<sup>l</sup> | Localisation, reference<sup>l</sup> | Identity to the *T. saginata* counterpart (%) | Identity to the *T. asiatica* counterpart (%) |
|:---|:---|:---|:---|:---|:---|
| *TSOL18* | TSOL18 | Flisser et al. 2004; Assana et al. 2010 | Jabbar et al. 2010; Martinez-Ocana et al. 2011; Gauci et al. 2006; Lundstrom et al. 2010 | 61.1 | 63.4 |
| *TSOL16A* | TSOL16A | Gauci et al. 2012 | Jabbar et al. 2010; Gauci et al. 2006; Gauci & Lightowlers 2003 | 82.0 | 82.0 |
| TSO45 type | – | – | – | NA | NA |
| TSO45 type | – | – | – | NA | NA |
| *TSO45-1A* type, 5' part | TSOL45-1A | Flisser et al. 2004; Gauci et al. 2012 | Jabbar et al. 2010; Martinez-Ocana et al. 2011; Gauci & Lightowlers 2001 | NA<sup>m</sup> | NA<sup>m</sup> |
| *TSO45-4* type | *TSO45-4* gene | none published | Gauci & Lightowlers 2001 | 74.7 | 74.2 |
| *TSO45-1* type, 3' part | 3' part of the collapsed TSO45-1-type locus | Gauci et al. 2012 | Gauci & Lightowlers 2001; Jabbar et al. 2010; Martinez-Ocana et al. 2011 | NA<sup>m</sup> | NA<sup>m</sup> |
| unnamed<sup>c</sup> | – | – | – | NA | NA |
| *Tso31* | Tso31 | Mayta et al. 2007 | Mayta et al. 2007; Lundstrom et al. 2010; Vargas-Calla et al. 2019 | 81.4 | 85.4 |
| Tso31-like | – | – | – | NA | NA |
| Tso31-like | – | – | – | NA | NA |
| *Tsol15*, 3' part | Tsol15 | none published | Lundstrom et al. 2010 | no clear counterpart | no clear counterpart |
| *Tsol15*, 5' part | Tsol15 | none published | Lundstrom et al. 2010 | NA | NA |

Descriptive; no ranking. Named type: rule-based type of the best OAF unit ('divergent, nearest type X' for units without a named type). All family gene models are in Table S21.

<sup>a</sup> Every topology term is a prediction; a model without a stop codon or a fragment gets no call.

<sup>b</sup> Length of the fragment translation; not a protein prediction.

<sup>c</sup> Unnamed model shown because the locus pair of Tsol15 is compared with it (Fig 6).

<sup>d</sup> Class on the selected model, the scale of Fig 7A: unique spliced fragments in the two stool-derived egg libraries (mostly genomic DNA) on the coding introns and the UTR introns of the selected model; a gene without spliced reads is not shown to be silent.

<sup>e</sup> Introns in the untranslated regions of the selected model, observed in the RNA-seq reads.

<sup>f</sup> Median of the five interpretable libraries, copies per haploid genome (the locus of TSOL18: 4–5 complete units by the joint estimate, Table 2).

<sup>g</sup> Range of the two Peruvian genotype 1 libraries (median count of assembly-unique 25-mers over the single-copy baseline); the GA IIx library is not used for locus k-mers.

<sup>h</sup> Coding published sites of the locus with the published base on at least one read in a library, of the sites counted.

<sup>i</sup> Reads with the published variant base, range over the five interpretable libraries (three genotypes and the Mexican pool); base quality at least 20, duplicates excluded; counts per library and material in Table S6. Within the genotypes where they are seen these are paralogous sequence variants.

<sup>j</sup> The published base is at A88V, R87S on 7/129, 3/120 fragments of Mexican genotype A, GA IIx, against 17–44% in the other interpretable libraries at the same sites: copy content differs between the libraries at this locus.

<sup>k</sup> Deleted in Peruvian genotype 1 (homozygous deletion, read depth and k-mers); the median includes the Mexican libraries.

<sup>l</sup> Reference of the published result; the quoted results, verified against the papers, are in Table S21.

<sup>m</sup> Identity of the selected *T. solium* model to the counterpart model; not computed for fragments.

–, not applicable; NA, not assessed; GA IIx, Illumina Genome Analyzer IIx; GPI, glycosylphosphatidylinositol; OAF, FnIII-like oncosphere-antigen family; UTR, untranslated region.
