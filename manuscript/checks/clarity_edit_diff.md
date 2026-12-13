# Clarity Edit Diff — 20 Most Substantial Rewrites (`clarity_edit_diff.md`)

Exact before/after comparisons (clean prose, `{key:...}` and `[ref:...]` tags omitted for readability; all tags, numbers, accessions, citations, and markers are preserved intact in `manuscript/sections/`).

---

### 1. Abstract — Background (`00_abstract.md`)
**Before:**
> *Taenia solium* causes neurocysticercosis, a major preventable cause of acquired epilepsy, and pig vaccination with oncosphere antigens TSOL18 and TSOL16 underpins control. Short-read tapeworm assemblies often collapse multi-copy antigen loci, distorting gene models, copy counts, and PCR surveys.

**After:**
> *Taenia solium* causes neurocysticercosis, a major preventable cause of acquired epilepsy. Pig vaccination with the oncosphere antigen TSOL18 underpins control, and TSOL16 has also shown experimental protection. Yet short-read tapeworm assemblies often merge near-identical gene copies into one collapsed locus, distorting gene models, copy counts, and PCR surveys.

---

### 2. Abstract — Methodology/Principal Findings opening (`00_abstract.md`)
**Before:**
> Integrating public *T. solium* genomic reads, RNA-seq, expressed sequence tags, and comparative flatworm genomes, we show that *TSOL18* and *TSOL16* are multi-copy genes collapsed to single loci (1,1,1,1 and 1,1,1,1) in all four assemblies. Reads place *TSOL18* in a 5,363-bp head-to-tail unit—conserved in *Taenia multiceps* (whose second assembled inverted arm lacks read support)—at 4–5 complete units per haploid genome by the joint estimate from read depth and the Y69 read fraction across five libraries (4.3, 3.6–5.2); the mapping-free 25-mer estimate from the three Illumina libraries taken alone gives 5–7 (4–7 without the GC-biased GA IIx library).

**After:**
> We analysed public *T. solium* genomic reads, RNA-seq, expressed sequence tags, and comparative flatworm genomes. All four assemblies collapse *TSOL18* and *TSOL16* to single loci (1,1,1,1 and 1,1,1,1). Reads place *TSOL18* in a 5,363-bp head-to-tail unit conserved in *Taenia multiceps*, whose second assembled inverted arm lacks read support. *TSOL18* spans 4–5 complete units per haploid genome by the joint estimate from read depth and the Y69 read fraction across five libraries (4.3, 3.6–5.2); the mapping-free 25-mer estimate from the three Illumina libraries taken alone gives 5–7 (4–7 without the GC-biased GA IIx library).

---

### 3. Author Summary (`00_abstract.md`)
**Before:**
> Vaccinating pigs with parasite proteins called TSOL18 and TSOL16 can interrupt transmission, so researchers rely on reference genomes and routine DNA tests to track these genes. However, draft genomes built from short DNA reads often merge nearly identical gene copies into a single sequence. Here, we re-examined public *T. solium* sequencing reads, gene transcripts, and related tapeworm genomes. We found that both *TSOL18* and *TSOL16* are actually present in multiple copies per genome that were collapsed into single entries in all four public *T. solium* assemblies, whereas the diagnostic marker gene *Tso31* behaves as a single-copy region.

**After:**
> Vaccinating pigs with the parasite protein TSOL18 helps interrupt transmission, and the related protein TSOL16 has also protected pigs experimentally. Researchers therefore rely on reference genomes and routine DNA tests to track these antigen genes. However, draft genomes built from short DNA reads often merge nearly identical gene copies into a single sequence. Here, we re-examined public *T. solium* sequencing reads, gene transcripts, and related tapeworm genomes. Both *TSOL18* and *TSOL16* occur in multiple copies per genome, even though all four public *T. solium* assemblies show each as a single locus. By contrast, the diagnostic marker gene *Tso31* behaves as a single-copy gene.

---

### 4. Introduction — Locus collapse and paralogous variants (`01_introduction.md`)
**Before:**
> Draft short-read assemblies often collapse near-identical paralogues onto single loci. In *E. granulosus*, cloned *eg95* genes could not be mapped unequivocally onto draft genomes and were resolved only by a chromosome-scale long-read assembly. Such collapse understates copy number, invalidates assembly-based family-size comparisons, produces mosaic or fragmented gene models, and complicates PCR surveys: co-amplifying paralogues means differences among records—such as H69Y between the *TSOL18* cDNA (AF017788.1) and gene record (KY270461.2), or two *T. saginata* *TSA18* forms—may reflect differences between copies rather than, or alongside, alleles between isolates.

**After:**
> Draft short-read assemblies create a further obstacle: they often merge near-identical gene copies into one collapsed locus. In *E. granulosus*, cloned *eg95* genes could not be mapped cleanly onto draft genomes and were resolved only by a chromosome-scale long-read assembly. Locus collapse understates copy number, invalidates assembly-based family-size comparisons, and yields mosaic or fragmented gene models (annotated exon–intron structures). Because PCR co-amplifies paralogues at collapsed loci, differences among records may reflect paralogous sequence variants (differences between copies in one genome) rather than, or alongside, alleles between isolates. Examples include H69Y between *TSOL18* cDNA AF017788.1 and gene record KY270461.2, and the two *T. saginata* *TSA18* forms.

---

### 5. Introduction — Study aims (`01_introduction.md`)
**Before:**
> Here, we analyse the OAF across *T. solium* and Taeniidae using public genomic reads, RNA-seq, ESTs, published cDNAs, and comparative flatworm genomes. We: (i) classify OAF and oncA-like FnIII units uniformly with calibrated detection limits, synteny, and predicted-structure tests; (ii) estimate copy number, locus organisation, and paralogous versus inter-genotype variation directly from reads in *T. solium* and related *Taenia* species; (iii) curate *T. solium* gene models and examine stage transcription across taeniids; and (iv) provide context via an adhesion-domain census, a host-interface panel, and a supplementary translated search. This computational study reports no experimental localisation, binding, or immunisation data.

**After:**
> Here, we analyse the OAF across *T. solium* and Taeniidae using public reads, RNA-seq, ESTs, cDNAs, and comparative flatworm genomes. First, we classify OAF and oncA-like FnIII units uniformly using calibrated detection limits, synteny, and predicted structures. Second, we estimate copy number, repeat organisation, and paralogous versus inter-genotype variation from reads in *T. solium* and related *Taenia* species. Third, we curate *T. solium* gene models and examine stage transcription across taeniids. Finally, we add context via an adhesion-domain census, host-interface panel, and supplementary translated search. No experimental localisation, binding, or immunisation data are reported.

---

### 6. Methods — Copy-number triangulation (`02_methods.md`)
**Before:**
> *TSOL18* and *TSOL16* copy number and arrangement were triangulated three ways: (i) soft-clip discovery (≥15 nt, ≥4 reads; `blastn-short`), outward-sequence classification (BUSCO-normalised negative-binomial intervals), junction-spanning 25-mers (Jellyfish 2.3.1), and walker models ($N = 3$–$7$); (ii) a joint likelihood combining per-library $\log_2$ depth ratios (overdispersion $\tau$ from collapsed 1-kb/5-kb windows), optional beta-binomial allele fractions ($\rho$), and optional negative-binomial head-to-tail junctions (40-node Gauss–Hermite quadrature), yielding supported integers ($N \in \{1,\dots,12\}$ within 1.92 log-likelihood units of maximum) and 95% profile-likelihood intervals; and (iii) mapping-free canonical 25-mers (Jellyfish 2.3.1, unique BUSCO-CDS baseline) across WBPS19 family loci in Illumina runs (excluding 454 homopolymers) plus 21-mer spectra (GenomeScope 2.0.1, model-free genome size, KAT-style 2-D spectra).

**After:**
> We estimated *TSOL18* and *TSOL16* copy number and repeat arrangement by three independent approaches. First, we mapped split-read junctions—boundaries where single reads cross discontinuous contig points—using soft clips (≥15 nt, ≥4 reads; `blastn-short`). Outward sequences were classified with BUSCO-normalised negative-binomial intervals, junction-spanning 25-mers were counted with Jellyfish 2.3.1, and arrangement walker models ($N = 3$–$7$) were tested. Second, we fitted a joint likelihood combining per-library $\log_2$ relative read depths (with overdispersion $\tau$ from collapsed 1-kb and 5-kb windows) via 40-node Gauss–Hermite quadrature. The model optionally added beta-binomial variant read fractions ($\rho$) and negative-binomial head-to-tail junction counts. This joint estimate yielded supported integer copy numbers ($N \in \{1,\dots,12\}$ within 1.92 log-likelihood units of the maximum) and 95% profile-likelihood intervals. Third, we computed mapping-free canonical 25-mer copy numbers with Jellyfish 2.3.1 (normalised to unique BUSCO coding sequences) across WBPS19 family loci in Illumina runs, excluding 454 runs because of homopolymer errors. We also computed 21-mer spectra for GenomeScope 2.0.1, model-free genome size, and KAT-style 2-D spectra.

---

### 7. Methods — Variant calling and cross-species checks (`02_methods.md`)
**Before:**
> Family-locus variants and paralogous sequence variants (PSVs) took the union of bcftools 1.24 and FreeBayes 1.3.10 (`--pooled-continuous -F 0.10 -C 3`), recounted per fragment (pysam 0.24.1, BQ ≥ 20) across all seven genomic and two egg runs (≤700-bp phasing). Cross-species checks aligned 18-kDa units across 13 genomes (minimap2 `-x asm20`, BLASTN, Biopython 1.88 `Bio.Restriction`), mapped *T. multiceps* PacBio subreads (minimap2 `-x map-pb`) genome-wide and against unit plus 40 BUSCO probes, estimated Illumina 25-mer copy numbers (rules Q1–Q4) with baited bwa-mem2 checks (*T. multiceps*, *T. saginata* including *TSA18* forms, *T. asiatica*), and tested *T. hydatigena* haplotig duplication (compleasm 0.2.10, minimap2 `-x asm10 -D`, SRR13396652 25-mers; rules H1–H4 plus post-hoc unique-$k$-mer check).

**After:**
> At family loci, paralogous sequence variants (PSVs) were discovered from the union of bcftools 1.24 and FreeBayes 1.3.10 (`--pooled-continuous -F 0.10 -C 3`). Each candidate site was recounted per fragment with pysam 0.24.1 (base quality BQ ≥ 20; phasing over ≤700 bp) across all seven genomic runs and both egg libraries. For cross-species checks, we aligned 18-kDa units across 13 genomes using minimap2 `-x asm20` and BLASTN, and simulated restriction digests with Biopython 1.88 `Bio.Restriction`. *T. multiceps* PacBio subreads were mapped with minimap2 `-x map-pb` both genome-wide and against unit plus 40 BUSCO probes. We estimated Illumina 25-mer copy numbers across *T. multiceps*, *T. saginata* (including both published *TSA18* forms), and *T. asiatica* under rules Q1–Q4, paired with baited bwa-mem2 checks. Finally, we tested *T. hydatigena* for haplotig inflation—separate assembly of allelic haplotypes—using compleasm 0.2.10, minimap2 `-x asm10 -D`, and SRR13396652 25-mers (rules H1–H4 plus a post-hoc unique-$k$-mer check).

---

### 8. Results — *TSOL18* depth profile and GA IIx GC excess (`03_results.md`)
**Before:**
> Across the five interpretable libraries, read depth along contig_01408 stepped up over a 5,363-bp unit (1–5,363) carrying *TSOL18* (TsM_000390400) and down to an intermediate plateau across the flank (5,365–18,098; Fig 2B; Fig S2). Mexican Illumina GA IIx (SRR524725) showed GC-linked excess without a breakpoint (raw unit 6.47, CDS 7.95; $\rho$ = 0.64 across 36 windows, 0.63 across 25 flank windows; GC-adjusted 4.33 [3.19–5.88], 4.82 [3.55–6.55]; Fig S3) and is shown only as that library. Four N bases (4,610, 5,062, 5,364, 17,559) marked copy-divergence boundaries.

**After:**
> We first asked whether *TSOL18* is a single gene in *T. solium* or a multi-copy locus merged by short-read assembly. All four *T. solium* assemblies collapsed *TSOL18* onto one locus (1, 1, 1, 1; Fig 2A). *TSOL16* and the 45W/*Tso31* region likewise sat on a single contig in every assembly (Fig S1). Across the five interpretable libraries, relative read depth along contig_01408 stepped up over a 5,363-bp repeated unit (1–5,363) carrying *TSOL18* (TsM_000390400) and down to an intermediate plateau across the flank (5,365–18,098; Fig 2B; Fig S2). Mexican Illumina GA IIx (SRR524725) showed a GC-linked depth excess without a breakpoint (raw unit 6.47; coding sequence 7.95). Its depth tracked local GC content across all 36 windows ($\rho$ = 0.64) and 25 flank windows ($\rho$ = 0.63; Fig S3). GC adjustment reduced these values to 4.33 [3.19–5.88] for the unit and 4.82 [3.55–6.55] for the coding sequence (Table 2). GA IIx is therefore shown only as that library. Four N bases on contig_01408 (4,610, 5,062, 5,364, and 17,559) marked copy-divergence boundaries.

---

### 9. Results — *T. multiceps* PacBio long-read verification (`03_results.md`)
**Before:**
> PacBio reads of the assembled *T. multiceps* isolate (435 subreads, 337 molecules) carried up to 6 consecutive head-to-tail units (63 with ≥3; two with 6; period 5,386 bp; Fig 3D; Fig S4A), yet supported only one arm of the assembly's 9.7 array units in two inverted arms: J typing recovered one arm (J_arm1 0, J_arm2 55 reads / 46 molecules, J_left 139 / 110), 59 arm-difference sites favoured arm 2 by 2,275 to 381 long-read bases, and 57/59 had zero Illumina fragments at arm 1 (Fig 3C, E–F).

**After:**
> PacBio long reads from the assembled *T. multiceps* isolate (435 subreads from 337 molecules) directly confirmed head-to-tail repeats. Single molecules carried up to 6 consecutive head-to-tail units, including 63 with ≥3 units and two with 6, at a 5,386-bp repeat period (Fig 3D; Fig S4A). However, reads supported only one arm of the assembly's 9.7 array units in two inverted arms. Typing the distinguishing J segments recovered one inner arm only: J_arm1 had 0 reads (0 molecules), whereas J_arm2 had 55 reads (46 molecules) and J_left had 139 (110). Across 59 base differences between the two assembled arms, long reads favoured arm 2 by 2,275 to 381 bases. At 57/59 of those sites, zero Illumina fragments supported arm 1 (Fig 3C, E–F).

---

### 10. Results — Family-wide sequence dosage (`03_results.md`)
**Before:**
> Across five libraries, sequence dosage ranged 2.8–3.7× assembled sequence across 88 OAF loci (2.40–3.27 excluding repeats) and 3.3–6.2× across 38 oncA-like loci, vs 2.0–2.7× for large-orthogroup genes and 1.1–1.2× for non-family genes; 49–67% of OAF loci reached ≥1.5× depth vs 37–46% of large-orthogroup genes (ratio 1.36, 1.06–1.67 across three Illumina libraries) and 11–13% of other genes (Fig S5–S7; Table 2; Table S5).

**After:**
> We then measured sequence dosage—total read depth summed across assembled loci relative to assembled span—across the five libraries. Dosage ranged 2.8–3.7× across 88 OAF loci (2.40–3.27 excluding repeats) and 3.3–6.2× across 38 oncA-like loci. Both exceeded large-orthogroup genes (2.0–2.7×) and non-family genes (1.1–1.2×). At the ≥1.5× collapse threshold, 49–67% of OAF loci were collapsed, versus 37–46% of large-orthogroup genes and 11–13% of other genes (OAF-to-large-orthogroup ratio 1.36, 1.06–1.67 across three Illumina libraries; Fig S5–S7; Table 2; Table S5).

---

### 11. Results — Paralogous variants vs single-copy homozygosity (`03_results.md`)
**Before:**
> Y69 appeared on 22–28% of fragments across the five libraries (pooled 107/441, 24.3% [20.3–28.5%]), but not in Peruvian genotype 2 (SRR644531, 0/13) or Zambian material (SRR14668031, 0/12 genomic, unexplained 28.7× unit depth; eggs 0/134, spliced 0/31; Fig 4B), so the Y69 copy may be missing from, or not represented in, some isolates. The TSOL16B coding pair appeared on 20–33% of fragments across five libraries and 3/8 in Peruvian genotype 2, always linked (103 both, 0 mixed; third, synonymous AY147842 site 0/405; Fig 4C), confirming the two *tsol16* genes of Gauci and Lightowlers (2003) collapsed onto one locus.

**After:**
> Y69 appeared on 22–28% of fragments across the five libraries (pooled 107/441, 24.3% [20.3–28.5%]). However, Y69 was unseen in Peruvian genotype 2 (SRR644531, 0/13) and in the Zambian genomic run (SRR14668031, 0/12, which also showed an unexplained 28.7× *TSOL18* unit depth). Y69 was likewise unseen in the two Zambian egg libraries (0/134 total, 0/31 spliced; Fig 4B), so the Y69 copy may be missing from, or not represented in, some isolates. At *TSOL16*, the TSOL16B coding pair occurred on 20–33% of fragments across five libraries and on 3/8 in Peruvian genotype 2. Both coding differences were always linked on one fragment (103 both, 0 mixed), while the third, synonymous AY147842 site appeared in 0/405 fragments (Fig 4C). This confirms the two *tsol16* genes of Gauci and Lightowlers (2003) collapsed onto one locus.

---

### 12. Results — Cross-species 18K and 16K copy numbers (`03_results.md`)
**Before:**
> In *T. saginata*, *T. asiatica*, and *T. multiceps*—with the caveat that the *T. multiceps* assembly's ten units in two arms are unsupported and evidence rests on 2 short-read runs each for *T. saginata* and *T. asiatica*, and 1 short-read plus 3 PacBio runs for *T. multiceps*—18K 25-mer copies were 6.0 and 5.4 in *T. saginata* (mapping 5.3 [4.2–6.4]) and 14.1 and 14.6 in *T. asiatica* (mapping 15.7 [12.6–19.8]), and 16K was multi-copy in both (7.3, 6.8; 11.0, 11.2; Fig 4E; Fig S10; Table S4).

**After:**
> We also examined copy number in *Taenia saginata*, *Taenia asiatica*, and *T. multiceps* (Fig 4E; Fig S10; Table S4). Two caveats apply: the *T. multiceps* assembly's ten units in two arms lack read support, and evidence rests on 2 short-read runs each for *T. saginata* and *T. asiatica*, and 1 short-read plus 3 PacBio runs for *T. multiceps*. In *T. saginata*, 18K 25-mer copies were 6.0 and 5.4 (mapping 5.3 [4.2–6.4]). In *T. asiatica*, 18K 25-mer copies reached 14.1 and 14.6 (mapping 15.7 [12.6–19.8]). The 16K locus was also multi-copy in both *T. saginata* (7.3, 6.8) and *T. asiatica* (11.0, 11.2).

---

### 13. Results — Predicted structure and phylogenetic stability (`03_results.md`)
**Before:**
> By ESMFold v1 (306 models; median TM 0.848 vs AlphaFold DB; AUC 1.000), sub-threshold *M. corti* units remained undecided by sequence and predicted structure (0 OAF-like, 0 generic-like, 5 undecided, 1 unconfident; $\Delta$ = −0.029 to +0.023, above 46/47 held-out generic and below every OAF positive), whereas oncA-like units were not closer to OAF than generic FnIII (38/43 generic-like, 75.5–94.9%; 0/43 OAF-like; Fig S14; Table S13).

**After:**
> Using ESMFold v1 (306 models; median TM-score 0.848 vs AlphaFold DB; AUC 1.000), sub-threshold *M. corti* units remained undecided by sequence and predicted structure. None scored OAF-like or generic-like (0 OAF-like, 0 generic-like, 5 undecided, 1 unconfident), with $\Delta$ = −0.029 to +0.023 above 46/47 held-out generic units yet below every OAF positive. OncA-like units were not closer structurally to OAF than to generic FnIII (38/43 generic-like, 75.5–94.9%; 0/43 OAF-like; Fig S14; Table S13).

---

### 14. Results — Supplementary translated search validation (`03_results.md`)
**Before:**
> As a supplementary resource and methods validation (Table S12), a fixed-rule genome-wide translated search across all four *T. solium* assemblies recovered 240/249 Pfam-defined adhesion-domain gene models in WBPS19 as clean loci and 246/249 as high-confidence loci, improved label agreement by abstaining where no domain was confirmed (96.3% [155/161] vs 6.3% [196/3,108] library-inherited), yielded 5,232 and 5,340 loci (1,069 and 1,098 high-confidence) in the unannotated Peruvian assemblies GCA_002082475.1 and GCA_002221735.1 with 0 assessable WBPS19 loci unplaced in Mexican GenBank, Huancayo, or Puno, and produced 0 false high-confidence domain-confirmed loci in 20.0 Mb of reversed and dinucleotide-shuffled control sequence (one-sided 95% upper bound 18.3 per genome).

**After:**
> As a supplementary methods validation across all four *T. solium* assemblies (Table S12), a fixed-rule translated search recovered 240/249 Pfam-defined WBPS19 adhesion-domain models as clean loci and 246/249 as high-confidence loci. Abstaining where no domain was confirmed raised label agreement to 96.3% (155/161), versus 6.3% (196/3,108) from library-inherited votes. In the unannotated Peruvian assemblies GCA_002082475.1 and GCA_002221735.1, it called 5,232 and 5,340 loci (1,069 and 1,098 high-confidence). Across Mexican GenBank, Huancayo, and Puno, 0 assessable WBPS19 loci were unplaced. Finally, 20.0 Mb of reversed and dinucleotide-shuffled controls yielded 0 false high-confidence domain-confirmed loci (one-sided 95% upper bound 18.3 per genome).

---

### 15. Results — *TSOL18* spliced-read curation (`03_results.md`)
**Before:**
> Spliced reads supported the curated 130-aa *TSOL18* model (curated:tsol_wbps:L050: 3,265 unique spliced fragments at intron 2 across all 35 splice-evidence BAMs from 33 runs, 1,175/2,089 in eggs; 271 at intron 1; stop codon 2,984–2,986; 3'-UTR 4,010/440) and refuted both public models (WBPS19 shifted exon 3 by 5 nt, 0 fragments, 151 aa; GenBank fused exons 1–2 with TsM_000955400; Fig 6A).

**After:**
> Spliced reads—RNA-seq fragments spanning exon–intron junctions—validated the curated 130-aa *TSOL18* model (curated:tsol_wbps:L050; Fig 6A). Across all 35 splice-evidence BAMs from 33 runs, intron 2 carried 3,265 unique spliced fragments (1,175 and 2,089 in eggs) and intron 1 carried 271. The stop codon lay at 2,984–2,986, followed by 3'-UTR junctions with 4,010 and 440 fragments. These counts refuted both public models: WBPS19 shifted the exon 3 acceptor by 5 nt (0 fragments; 151 aa), and GenBank fused exons 1–2 with TsM_000955400.

---

### 16. Results — Cross-species stage comparators and *E. granulosus* scope fix (`03_results.md`)
**Before:**
> In single-library comparators (descriptive only; ≥2-fold over all other stages; Fig 8; Fig S24–S25; Table S25), *T. multiceps* (hatched oncospheres) had 39/64 expressed OAF genes (61%) oncosphere-enriched vs 5.0% genome-wide (named 12/14 vs divergent 27/50), *E. multilocularis* 12/14 (86%) vs 22.9%, and *Echinococcus granulosus* 17/19 (89%) expressed in activated oncospheres at higher levels vs 13.2% against its sole egg-containing adult library.

**After:**
> Because *T. solium* lacks purified oncosphere RNA-seq, we examined single-library stage series in three related taeniids as descriptive comparators (oncosphere-enriched defined as ≥2-fold above every other stage; Fig 8; Fig S24–S25; Table S25). In *T. multiceps* hatched oncospheres, 39/64 expressed OAF genes (61%) were oncosphere-enriched versus 5.0% genome-wide, led by named types (12/14) over divergent paralogues (27/50). In *E. multilocularis*, 12/14 expressed OAF genes (86%) were oncosphere-enriched versus 22.9% genome-wide. In *Echinococcus granulosus*, 17/19 (89%) OAF genes were expressed in activated oncospheres, compared with 13.2% of genes genome-wide; the only comparator sample is an egg-containing adult library. Together, these data confirm *TSOL18* egg transcription alongside several other OAF genes, show widespread cysticercus transcription across the family, and match oncosphere-biased transcription of named types in related taeniids.

---

### 17. Discussion — Four practical lessons for antigen users (`04_discussion.md`)
**Before:**
> Four practical lessons follow for users of these antigens: (i) PCR products of *TSOL18*, *TSOL16*, and *TSO45*-type genes are mixtures of copies, so minor variants within one worm are expected and do not signal heterozygosity or mixed infection—consistent with self-fertilisation, near-zero single-copy heterozygosity, and low homozygous divergence between the Mexican and Peruvian genotypes (4 family differences, 0 coding, the number expected by chance and adding no power to prior surveys); (ii) a variant is an allele only if it segregates between isolates; (iii) *Tso31*—target of the published taeniasis nested PCR—sits at single-copy depth and is invariant in the available reads, matching single-gene cloning and identical Peruvian sequences (with *T. multiceps* cross-amplification); and (iv) copy number, missing members, or sequence variation of family members should not be read from draft assemblies.

**After:**
> Four practical lessons follow for researchers using these antigens. First, PCR products of *TSOL18*, *TSOL16*, and *TSO45*-type genes are mixtures of copies, so minor variants inside one worm do not imply heterozygosity or mixed infection. Consistent with self-fertilisation, single-copy heterozygosity is near zero and homozygous divergence between Mexican and Peruvian genotypes is low (4 family differences, 0 coding—the number expected by chance, adding no power to prior surveys). Second, a sequence difference counts as an allele only when it segregates between isolates. Third, *Tso31*—the target of the published taeniasis nested PCR—behaves as an invariant single-copy locus in the available reads, matching single-gene cloning and identical Peruvian sequences alongside *T. multiceps* cross-amplification. Fourth, copy number, missing members, and sequence variation should not be inferred from draft assemblies.

---

### 18. Discussion — Biological function, localisation, and non-inference of paralogue vaccine candidacy (`04_discussion.md`)
**Before:**
> Biologically, native function is unknown: cell adhesion of recombinant 18-kDa and *T. saginata* 45W-type proteins rests on one group without independent confirmation; localisation during antibody attack is unresolved between penetration-gland staining without surface labelling and surface staining of fixed, permeabilised, pronase-treated activated oncospheres; and family membership did not predict protection in pig trials, so vaccine candidacy of uncharacterised paralogues is not inferred.

**After:**
> Biologically, native function remains unknown. Cell adhesion of recombinant 18-kDa and *T. saginata* 45W-type proteins was reported by one group without independent confirmation. Localisation during antibody attack stays unresolved between penetration-gland staining without surface labelling and surface staining of fixed, permeabilised, pronase-treated activated oncospheres. Moreover, family membership did not predict protection in pig trials, so vaccine candidacy of uncharacterised paralogues is not inferred.

---

### 19. Discussion — Three datasets to settle open questions (`04_discussion.md`)
**Before:**
> Resolving these questions requires three datasets: long-read sequencing of *T. solium* isolates to build chromosome-scale references like *E. granulosus* and resolve *TSOL18*, *TSOL16*, and *TSO45* architectures and genome size; copy-specific or long-amplicon sequencing across field isolates (including *T. saginata* *TSA18*) to separate paralogues from alleles; and replicated RNA-seq of hatched and activated *T. solium* oncospheres and adult proglottids, paired with targeted proteomics, to map OAF transcription and settle mixed models and the cysticercus EST conflict.

**After:**
> Three targeted datasets would settle these open questions. First, long-read sequencing of *T. solium* isolates is needed to build chromosome-scale references like *E. granulosus*, directly resolving *TSOL18*, *TSOL16*, and *TSO45* architectures and genome size. Second, copy-specific or long-amplicon sequencing across field isolates—including *T. saginata* *TSA18*—is needed to separate paralogues from true alleles. Third, replicated RNA-seq of hatched and activated *T. solium* oncospheres and adult proglottids, paired with targeted proteomics, would map OAF transcription and settle mixed models and the cysticercus EST conflict.

---

### 20. Main Figure Legends — Fig 2C & Fig 6A (`05_main_figure_legends.md`)
**Before (Fig 2C):**
> (C) Copies per haploid genome of each split-read junction (95% negative-binomial interval) in the Peruvian genotype 1 paired-end library, the one library with read pairs across the junction; all libraries: Table S3. Stubs, junctions leaving the contig, by line style as keyed. Under the compatible arrangement each partial unit end is joined head to tail to the first complete unit of its arm, so the number of head-to-tail junctions equals the number of complete units: about five, 2.52–5.29 over the four libraries other than GA IIx, and 7.28 (4.79–11.87) by read pairs in the same library.

**After (Fig 2C):**
> (C) Copies per haploid genome of each split-read junction (95% negative-binomial interval) in the Peruvian genotype 1 paired-end library, the only library with read pairs spanning the junction (all libraries in Table S3). Stubs mark junctions leaving the contig, styled as keyed. Under the compatible arrangement, each partial unit end joins head to tail to the first complete unit of its arm, so head-to-tail junctions equal the number of complete units. Across the four libraries other than GA IIx this count is 2.52–5.29 (about five), and read pairs in the same library give 7.28 (4.79–11.87).
