# Supplementary Information

**Manuscript title:** Current *Taenia solium* genomes hide multiple copies of the vaccine antigen genes *TSOL18* and *TSOL16*

**Authors:** Mishell Landa^1^, María B. Balta^1^, Alen Zimic^1^, Patricia Sheen^1^, Robert H. Gilman^2^, Hector H. García^3,4^, and Mirko Zimic^1,*^ , for the Cysticercosis Working Group in Peru CWGP

*Provisional author list and affiliations (to be confirmed by the authors).*

## Contents

1. Supplementary Methods (Sections S1–S9)
2. Supplementary Results
3. Supplementary Discussion Notes and Background
4. Additional References Cited in Supplementary Information Only
5. Graphical Abstract and Supplementary Figure Legends (Fig S1–Fig S25)
6. Supplementary Tables (Table S1–Table S28)

---

# Supplementary Methods

## S1. Data sources and material

This section inventories all public genome assemblies, proteomes, genomic sequencing reads, RNA-seq libraries, ESTs, and published antigen sequences used in the study, together with provenance caveats and contamination cleaning.

All public datasets were retrieved from WormBase ParaSite release 19 (WBPS19) [27], NCBI GenBank/INSDC [28], NCBI SRA [29], EMBL-EBI ENA [30], and UniProtKB release 2026_04 (4 November 2026) [31], with recorded URLs, retrieval dates, and cryptographic checksums (Table S1).

### S1.1 Genome assemblies and proteomes

* **Four *Taenia solium* nuclear assemblies**:
 * `tsol_wbps`: WormBase ParaSite WBPS19 `PRJNA170813` (Mexico isolate TsM; 11,237 contigs, 122,393,951 bp; primary annotation `tsol_wbps`, 12,467 mRNA transcripts / 12,356 longest stop-free coding proteins) [27,32].
 * `tsol_mex`: INSDC `GCA_001870725.1` (`MEX_genome_complete.1-6-13`, `PRJNA170813`/`SAMN01090682`; 13,131 raw contigs, 12,834 FCS-cleaned contigs, 129,649,264 bp; GenBank annotation `tsol_gb`, 11,854 one-protein-per-gene entries, linked to `tsol_wbps` via a validated coordinate/sequence crosswalk in Supplementary Information and retained strictly as an annotation-artefact control excluded from cross-species comparisons) [33].
 * `tsol_hua`: INSDC `GCA_002082475.1` (`Taenia_v01`, `PRJNA183343`/`SAMN01840458`; 17,127 raw contigs, 17,126 FCS-cleaned contigs, 114,435,280 bp; unannotated) [33].
 * `tsol_pun`: INSDC `GCA_002221735.1` (`solium_assembly_v2.54`, `PRJNA183343`/`SAMN03144737`; 17,279 raw contigs, 17,275 FCS-cleaned contigs, 116,377,769 bp; unannotated) [33].
 * NCBI Foreign Contamination Screen (FCS-GX v0.5.3, database build 2023-01-24, reports dated 13 May 2024) reports hosted on NCBI FTP alongside `tsol_mex`, `tsol_hua`, and `tsol_pun` were applied programmatically (`EXCLUDE` contigs removed; `TRIM` intervals trimmed at contig ends or N-masked internally) [63].
* **Fifteen core one-protein-per-gene proteomes** (longest clean isoform without internal stop codons, resolved via GFF3 CDS–mRNA–gene hierarchies or UniProt `gene2acc`; for species with multiple assemblies, we chose the assembly with highest BUSCO completeness using `compleasm` 0.2.10 [64], breaking 1-point ties by N50):
 * *T. solium*: `tsol_wbps` (`PRJNA170813`, 12,356) and `tsol_gb` (`GCA_001870725.1`, 11,854; artefact control only).
 * Six other Taeniidae (WBPS19): *Taenia saginata* (`tsag`, `PRJNA71493`, 13,160), *Taenia asiatica* (`tasi`, `PRJNA299871`, 13,322), *Taenia multiceps* (`tmul`, `PRJNA307624`, 12,502), *Hydatigera taeniaeformis* (`htae`, `PRJEB534`, 11,649), *Echinococcus multilocularis* (`emul`, `PRJEB122`, 10,663), and *Echinococcus granulosus* (`egra`, `PRJNA754835`, 9,985) [27].
 * Five non-taeniid flatworms (WBPS19): *Hymenolepis microstoma* (`hmic`, `PRJEB124`, 10,139), *Mesocestoides corti* (`mcor`, `PRJEB510`, 14,704), *Schistosoma mansoni* (`sman`, `PRJEA36577`, 9,896), *Schmidtea mediterranea* (`smed`, `S2F19H1_PRJNA885486`, 17,294), and *Macrostomum lignano* (`mlig`, `PRJNA371498`, 49,013 raw proteins reduced to 25,598 95%-identity clusters via `MMseqs2` 20.ae60e `easy-cluster --min-seq-id 0.95 -c 0.8 --cov-mode 0` [52]; comparative analyses were run with *M. lignano* both clustered and excluded because of its highly duplicated genome).
 * Two mammalian host controls (UniProtKB 2026_04 [31]): *Homo sapiens* (`hsap`, `UP000005640`, 20,647) and *Sus scrofa* (`sscr`, `UP000008227`, 22,800).
* **Five outgroup gene sets** (evolutionary polarity and held-out specificity controls; proteins with >50% single-residue homopolymer composition filtered):
 * UniProtKB 2026_04 lophotrochozoans: *Magallana gigas* (`mgig`, `UP000005408`, 30,270), *Lottia gigantea* (`lgig`, `UP000030746`, 23,656), and *Capitella teleta* (`ctel`, `UP000014760`, 31,824).
 * WBPS19 parasitic non-cestode flatworms: *Gyrodactylus salaris* (`gsal`, `PRJNA244375`, 15,411) and *Fasciola hepatica* (`fhep`, `PRJEB58756`, 15,986; chosen over `PRJNA179522`).
* **Cestode assemblies searched at the genome level** (20 total): 13 primary assemblies (four *T. solium*, six other WBPS19 taeniids, *H. microstoma*, *M. corti*, and *Schistocephalus solidus* `PRJEB527`) plus seven additional cestode assemblies: *Taenia crassiceps* (`GCA_023375655.1`/`PRJNA807072`, genome + proteome), *Taenia hydatigena* (`GCA_036345935.2`/`PRJNA671790`, genome), *Taenia pisiformis* (`GCA_023968675.1`/`PRJNA779849`, genome), *Dipylidium caninum* (`GCA_017562135.1`/`PRJNA453897`, genome), *Moniezia expansa* (`GCA_019097775.1`/`PRJNA668441`, genome), *Hymenolepis diminuta* (`GCA_056153285.1`/`PRJNA1257364`, genome + proteome, plus WBPS19 `PRJEB30942` proteome), and *Hymenolepis nana* (WBPS19 `PRJEB508`, genome + proteome) [27,28].

### S1.2 Public genomic sequencing read sets and provenance caveats

* ***Taenia solium* genomic reads** (SRA/ENA query `taxid 6204`, 12 December 2026; 28 genomic runs found, zero long-read runs) [29,30]:
 * Mapped Illumina libraries: `SRR524725` (`PRJNA170813`, Mexico TsM, GA IIx 2×74 bp, full 62.7M pairs); `SRR646564` (`PRJNA183343`, Peru genotype 1, HiSeq 2000 2×104 bp paired-end, 30M pairs drawn in 20 evenly spaced 1.5M-spot blocks for mapping, full untrimmed 128.9M pairs streamed for 21-mer spectrum); `SRR650708` (`PRJNA183343`, Peru genotype 1, HiSeq 2000 ~3.5-kb mate-pair 104+100 bp, 30M pairs in 20×1.5M blocks).
 * Mapped Roche 454 single-end libraries: `SRR522869` (`PRJNA170813`, Mexico TsM Titanium, 6.44M reads); `SRR522868` (`PRJNA170813`, Mexico TsM GS20 ~104 bp, 15.2M reads); `SRR644531` (`PRJNA183343`, Peru genotype 2, GS FLX, 3.44M reads; excluded from five-library interpretable depth summaries because its depth was too uneven).
 * Low-depth Zambian MiSeq library: `SRR14668031` (`PRJNA733169`, 2×251 bp, 2.05M pairs; erroneously deposited under the RNA-seq GEO series; used only for mitochondrial, variant, and egg gDNA-control checks).
 * Excluded genomic runs: two Chinese bisulfite-sequencing runs (`SRR3745302`, `SRR3745303`), one unpaired 74-bp run (`SRR522870`), 18 Sanger Trace Archive runs (`SRR9409873`–`SRR9415793`), and two human cerebrospinal-fluid metagenomes (`SRR36319710`, `SRR36319711`).
 * Provenance caveats: (1) `PRJNA183343` run titles and BioSamples (`SAMN01840458`, `SAMN01840459`) conflict internally and with the published report regarding Huancayo pig cysticerci versus Puno human proglottid origin; runs were therefore grouped strictly by empirical nuclear and mitochondrial identity into Peru genotype 1 (`SRR646564`, `SRR650708`) and Peru genotype 2 (`SRR644531`) and screened for pig/human host DNA. (2) Mexican TsM reads are archived under `PRJNA170813` (not `PRJNA16816` cited in the genome paper, which holds zero runs) and derive from pooled cysticerci of one pig.
* **Cross-species genomic reads** (nine runs, Table S1):
 * *T. multiceps* (`PRJNA307624`): PacBio Sequel subreads `SRR6902695`, `SRR6902696`, `SRR6902697` and Illumina HiSeq 2500 paired-end `SRR3103080`.
 * *T. saginata* (`PRJNA71493`): Illumina GA II paired-end `SRR2890401`, `SRR2890402`.
 * *T. asiatica* (`PRJNA299871`): Illumina HiSeq 2000 paired-end `SRR2890205`, `SRR2890209`.
 * *T. hydatigena* (`PRJNA671790`): Illumina HiSeq X Ten paired-end `SRR13396652`.

### S1.3 Public RNA-seq, EST, and published cDNA/gene datasets

* ***Taenia solium* RNA-seq** (33 paired-end runs across four BioProjects; verified via SRA ODP MD5s, ENA `read_count`, and 100,000-read mate-by-mate ENA sequence spot-checks; no public RNA-seq existed for *T. solium* adult worms or purified/activated oncospheres):
 * `PRJNA733169`/`GSE175668`: two stool-derived egg libraries (two eggs per library, SMART-Seq2, BGISEQ-500 2×100 bp, unstranded `IU`; `SRR14668031` excluded as gDNA) [59].
 * `PRJNA1218421`/`GSE288552`: 21 cultured cysticercus/evagination libraries (three pools of four cysts × seven conditions, NextSeq 500 2×75 bp, reverse-stranded `ISR`) [65].
 * `PRJNA1108604`/`GSE266860`: nine cyst-type libraries (three vesicular bladder wall, three scolex, three human-derived racemose bladder wall, HiSeq 4000 2×150 bp, unstranded `IU`, HMR rRNA depletion; scolex–bladder-wall pairing unverified) [66].
 * `PRJNA328007`/`GSE84086`: one Chinese cysticercus library (HiSeq 4000 2×125 bp, unstranded `IU`; two bisulfite runs excluded) [67].
* **Cross-species stage RNA-seq** (26 paired-end runs across four BioProjects):
 * *T. multiceps* (`PRJNA307624`, `SRR5032912`–`SRR5032918`): seven libraries (`adult_scolex_neck`, `adult_whole`, `oncosphere` [hatched], `adult_immature_mature_proglottids`, `protoscolex`, `adult_gravid_proglottids`, `cyst_wall`) [60].
 * *E. granulosus* (`PRJNA754835`, `SRR15522578`–`SRR15522579`): two libraries (`oncosphere_activated`, `adult`) [22].
 * *E. multilocularis* (`PRJDB3524`, `DRR030365`–`DRR030369`): five libraries (two `oncosphere_nonactivated`, one `oncosphere_activated`, one `metacestode_4wk_in_vivo`, one `metacestode_cultured`) [61].
 * *H. microstoma* (`PRJNA637398`, `SRR11928941`–`SRR11928952`): 12 libraries (four replicates each of `oncosphere_in_egg`, `cysticercoid`, and `adult`; link to Preza et al. 2021 inferred from institution and experimental design because the BioProject carries no PubMed link) [68].
* **ESTs and published cDNA/gene records**: All *T. solium* ESTs were fetched via NCBI E-utilities (`txid6204[Organism:exp] AND is_est[filter]`, FASTA and GBSeq XML in 500-record batches, verified against UID counts). Library `SAMN00168559` (`GT889435`–`GT894161`, labelled cysticercus) [38] conflicts with cysticercus RNA-seq in oncosphere-antigen content and was tagged with `est_stage_caveat` and used exclusively for splice-structure evidence (never for stage of expression). Published oncosphere-antigen cDNA/gene records [3,7–9,11–14,16,17,69–73] were verified locally against GenBank and UniProt files (Table S2).

---

## S2. Finding and defining the gene family

This section details how individual FnIII-like units were detected, clustered into frozen family classes, validated for boundary stability, specificity, and recall, and searched directly across 20 cestode genome assemblies.

### S2.1 Unit catalogue construction, clustering, and frozen classification rule

* **Unit catalogue construction**: All proteins from the 15 core proteomes, 166 UniProt family-component sequences, and 96 published GenBank CDS translations [11,13,14,17] were scanned with `HMMER` 3.4 `hmmsearch -Z 250000 --domZ 250000` (domain score ≥15 bits) [34] using 55 Pfam-A 39.0 CL0159 models (excluding `Fn3_assoc` and `FP-Ig-like`) [35], `OAF_FN3`, and seven per-type unit HMMs (`U_OAF18`, `U_OAF16`, `U_OAF45W`, `U_OAF31`, `U_OAF95`, `U_oncB`, `U_oncA`, built with `MAFFT` 7.526 L-INS-i [74] and `hmmbuild`). Hits overlapping >50% of the shorter interval merged to the highest-scoring detector; units <40 aa were excluded. One `MMseqs2` 20.ae60e homology sweep (`-s 7.5 --max-seqs 2000 -e 10`, queried with HMM units ≥20 bits) [52] added uncovered segments ≥40 bits and ≥40 aa.
* **Family-agnostic clustering and frozen thresholds**: Identical units were collapsed and compared all-versus-all with `phmmer -Z 250000 --domZ 250000 -T 10` (undirected edge = maximum directed bit score) [34]. Anchor sets were 16 named OAF prototype units and the three tandem FnIII units of *H. taeniaeformis* oncA (`P22080`: `oncA_N`, `oncA_M`, `oncA_C`) [13]. The minimax single-linkage join level $L_G$ to the nearest non-cestode unit (`hsap`, `sscr`, `sman`, `smed`, `mlig`) defined maximal outgroup-free components (edges $> L_G$) and gave frozen floors $\lceil L_G \rceil$: OAF 32 bits ($L = 31.8$), `oncA_N`/`oncA_C` 54 bits ($L = 53.3$), `oncA_M` 40 bits ($L = 39.5$), and `generic_FnIII` 25 bits. One frozen rule classified every proteome and genomic-locus unit without re-tuning: a unit received class $C$ when its best `phmmer` (`-Z 250000`) score met $\ge \text{floor}(C)$ with a >10-bit margin over any competing reference class after excluding self, identical sequences, and same-species reference units; otherwise it was labelled `unassigned`.
* **Canonical counting and named-type labels**: Each gene received exactly one mutually exclusive class (`OAF_only`, `OAF_oncA_mixed`, `oncA_like_only`, `FnIII_ambiguous`, `generic_FnIII`, `family_associated_noFnIII` [full-length prototype HMM ≥18 bits, no FnIII unit], or `none`); OAF unit-bearing genes equal `OAF_only` + `OAF_oncA_mixed`, and oncA-like unit-bearing genes equal `oncA_like_only` + `OAF_oncA_mixed`. Named-type similarity labels within OAF required ≥82 bits and >10-bit margin to cDNA prototypes.

### S2.2 Validation suites

* **Boundary sensitivity**: Leave-one-unit-out across all boundary and separator nodes, six-step successive bridge/node removal, fixed-point re-derivation variants V1 and V2, hierarchical average-linkage and complete-linkage clustering (missing edges = 0 bits), `MCL` 22.282 ($I = 1.4, 2.0, 4.0$) [75], and a full floor (25–50 bits) × margin (0–20 bits) grid across 19 proteomes (core stability band 28–40 × 5–15 bits).
* **Held-out specificity**: (i) Leave-one-non-cestode-species-out re-derivation of $L_G$; (ii) 200 random half-hold-outs (seeds `20261212` + $k$); (iii) five never-used outgroups (`ctel`, `lgig`, `mgig`, `gsal`, `fhep`); (iv) five non-taeniid cestode proteomes (reported as observations, not provable false positives); and (v) reversed and shuffled unit controls for sequence composition only, summarising upper error bounds with one-sided 95% Clopper–Pearson intervals.
* **Recall calibration**: Leave-one-type-out (LOTO) and leave-one-genus-out (LOGO) proteome and genome evaluations; forward sequence evolution under LG+G4 ($\alpha = 1$, four discrete categories, `PAML` 4.10.7 `dat/lg.dat` [76], Poisson indel rate 0.03 per site per substitution unit, geometric indel length mean 2, seed `20261211`, 10 ancestors per type × 4 replicates × 15 distances $t = 0$–$5$); empirical OAF-to-genome rate ratios versus single-copy orthogroups (unambiguous reciprocal best `phmmer` hits, excluding pairs with genome-wide median ML distance <0.02); and 20,000-draw Monte Carlo propagation combining species-pair cluster bootstrap, 4,000-replicate orthogroup bootstrap, binomial simulation error, and isotonic regression (seed `20261212`). Four explicit modelling assumptions (stationarity of rate ratios, LG+G4 homogeneity, indel rate calibration, and independence from splice-site turnover) were documented alongside the calibration curves.

### S2.3 Genome-level family locus search

* **Annotation-independent genome search**: Across all 20 cestode assemblies, spliced protein alignments with `miniprot` 0.18 (`-G 10k --gff --trans --outs=0.3 -p 0.3 -N 100 --outc=0.3`, excluding same-species gene-model queries while retaining UniProt cDNA seeds) [36] were paired with six-frame open reading frames (ORFs) translated with `esl-translate -W -l 20` and capped at ≤30,000 aa via `seqkit` 2.14.0 (`seqkit seq -M 30000`) [77], then scanned by `HMMER` 3.4 `hmmsearch -E 10 --domE 10` against `OAF_all.hmm` (downstream domain `i-E ≤ 1e-3`). `miniprot` alignments (query coverage ≥0.3) were greedily clustered by alignment score (`≥30%` overlap of shorter CDS); unattached ORF hits within 2 kb on the same strand formed ORF-only loci; loci within ≤100 bp of contig ends or truncated past contig bounds were flagged as contig-edge loci. All locus translations were reclassified under the frozen rule; arrays were single-linkage same-contig clusters within 50 kb.

---

## S3. Checking and grading the gene models

This section documents the two-pass spliced RNA-seq alignment workflow, intron support and contradiction criteria, cross-contig split tests, evidence grades, and mixed-architecture bridging checks.

* **Pass-1 and pass-2 spliced alignments**: For each of the 33 *T. solium* RNA-seq runs, the first 10,000,000 read pairs (`hisat2 -u 10000000 --max-intronlen 20000 --no-unal`, plus `--rna-strandness RF` for the 21 ISR libraries) were aligned de novo with `HISAT2` 2.2.3 [37] on the WBPS19 index built with `HISAT2` 2.2.1 (genome sequence verified byte-identical via `seqkit fx2tab` MD5), alongside the two full-depth egg BAMs (`HISAT2` 2.2.1), yielding 35 splice-evidence BAMs across 33 runs. Thread sensitivity (`-p 1` versus `-p 2`) was measured on 300,000 pairs of `SRR28957005`. Pass 2 extracted read pairs with any pass-1 alignment within ±5 kb of a locus from raw FASTQs (stripping `/1` and `/2` suffixes) and re-aligned symmetrically with `--known-splicesite-infile` (symmetric union of WBPS and curated model introns) and `--novel-splicesite-infile` (pooled pass-1 + full-depth egg sites). `StringTie` 2.2.3 (`-p 2 -m 150 -c 2`) [78] transcript assemblies were recorded in GTF headers for auxiliary inspection.
* **Intron counting and model selection**: Primary alignments only; each CIGAR `N` required ≥8 aligned exonic bases (`M`/`=`/`X`) on both flanks; fragments were deduplicated per pair; unique support required `NH:i:1`. An intron was supported at ≥2 unique fragments in ≥1 pass-1 library or an exact EST/cDNA splice. An intron was contradicted when a competing junction sharing one splice site reached ≥max(2, 10×) the intron's unique fragments (evaluated pooled across 31 non-egg 10M + 2 full-depth egg BAMs, and per stage group). Incumbent WBPS19 models were retained unless contradicted or strictly surpassed in non-marginal supported introns without losing any supported incumbent intron.
* **Cross-contig and colinearity grading**: All *T. solium* GenBank mRNAs and ESTs were aligned to all four *T. solium* assemblies using `minimap2` 2.31 (`-x splice -G 20000 -c --cs --secondary=yes -N 5`) [39]; unaligned tails ≥15 nt were queried by `BLASTN` 2.17.0 (`-task blastn-short -word_size 11`) [79]. Whole-contig colinearity used `minimap2 -x asm10 -c --cs --secondary=no`. A cross-contig transcript split was accepted only if no other assembly carried the transcript on a single contig at ≥98.5% identity or if both aligned blocks (±150 bp) were colinear at ≥99% identity; paired reads and soft clips inspected with `pysam` 0.24.1 [80] never merged units on their own. Models were assigned to six evidence grades (`RNA_supported_complete`, `RNA_supported_partial`, `homology_only`, `contradicted`, `fragment_of_gene_split_across_contigs`, `single_exon_not_assessable`) and four fragment flags (`proven_by_transcript`, `probable`, `possible_contig_edge_only`, `none`), setting predicted topology cells to `not_called_fragment` or `not_presented_unresolved` on fragmented/unresolved models.
* **Mixed-architecture check**: Bridging introns in OAF–oncA-mixed models were recounted directly across the 35 *T. solium* BAMs plus *T. multiceps* and *E. multilocularis* BAMs (`NH:i:1`, anchor ≥8 bp), supplemented by a documented post-inspection check for unannotated in-frame exon routing (Amendment A1).

---

## S4. Counting gene copies from sequencing reads

This section specifies read trimming and mapping, single-copy depth normalisation, GC and mappability calibration, and the three independent copy-number estimation frameworks plus genome-wide *k*-mer spectra and family dosage contrasts.

* **Trimming, mapping, and host screen**: Genomic reads were trimmed with `fastp` 1.4.0 (`--detect_adapter_for_pe --cut_tail -W 4 -M 20 --length_required 36`, poly-G trimming disabled) [81] and mapped without MAPQ filtering using `bwa-mem2` 2.2.1 (bioconda package 2.3; binary and BAM `@PG` report 2.2.1; default `mem`) [40] against WBPS19 plus the mitochondrial genome `NC_004022.1` [82] (122,407,660 bp). Duplicate reads were marked with `samtools` 1.24 (`fixmate -m | sort | markdup -s`) [42]. Host contamination was screened by mapping up to 1,000,000 unmapped reads per library (`samtools view --subsample-seed 11`) using `minimap2` 2.31 (`-x sr`) against combined Ensembl 116 pig (`Sscrofa11.1`) and human (`GRCh38`) reference genomes [83] (requiring AS ≥ read length and ΔAS ≥ 10).
* **Depth, GC correction, mappability, and matched empirical null**: Read depth was computed with `mosdepth` 0.3.14 (`-F 1796` at `-Q 0`, `-Q 1`, `-Q 20`, plus duplicates-kept `-F 772`) [84] and cross-checked with `samtools depth`. The single-copy baseline was the median mean depth across complete single-copy `metazoa_odb10` BUSCO coding-sequence (CDS) unions (cross-checked against `metazoa_odb12` and 1-kb window modes). GC bias was corrected with `statsmodels` 0.15.0 LOWESS (`frac=0.3`, three iterations, clamped to 1st–99th percentiles) [85] at exon scale (BUSCO exons ≥50 bp, mappability ≥0.9) and 1-kb BUSCO-window scale, plus a separate GA IIx 500-bp flank-only GC diagnostic for `SRR524725`. Multi-mapping behaviour was calibrated using exact $k$-mer mappability ($k = 74, 100$), simulated error-free tiled reads, and masked two-copy spike-ins. Calibrated single-library copy-number intervals (`ratio / [null_hi, null_lo]`) and empirical mid-rank quantiles (`null_quantile`, without *p*-values) were built from 300 length- and GC-matched single-copy BUSCO units (GC tolerance ±0.03–0.10).
* **Split-read junction census and arrangement models**: Unbiased soft-clip discovery identified clips ≥15 nt, single-linked within 3 bp, supported by ≥4 non-duplicate reads (`blastn-short`, word size 7, dust off, E ≤ 1e-3). Outward sequences were classified at the template level (15 nt Illumina, 25 nt 454; edit distance ≤15%/20%), normalised to single-copy BUSCO exon adjacencies using negative-binomial intervals (`NB(c·E, k)`), corroborated by junction-spanning canonical 25-mers counted with `Jellyfish` 2.3.1 (10 $k$-mers with ≥8 nt per side) [41], and tested against walker models across seven arrangement families ($N = 3$–$7$, arm splits).
* **Joint copy-number likelihood**: Per-library $\log_2$ depth ratios were modelled as $y_l \sim \mathcal{N}(\log_2 N, \sigma_l^2 + \tau^2)$, with random-effect overdispersion $\tau$ estimated from collapsed 1-kb and 5-kb genomic windows (3–7× depth), an optional beta-binomial allele-fraction term (method-of-moments $\rho$, minor copy count $j_g$ profiled per genotype group), and an optional negative-binomial head-to-tail junction term evaluated by 40-node Gauss–Hermite quadrature. The supported integer set comprised $N \in \{1,\dots,12\}$ within 1.92 log-likelihood units of the maximum, accompanied by 95% profile-likelihood intervals on a 0.01 grid over $N \in [1, 15]$.
* **Mapping-free $k$-mers, whole-read spectra, and family dosage contrasts**: Canonical 25-mer copy numbers were computed with `Jellyfish` 2.3.1 (normalised to unique BUSCO CDS baselines) across all WBPS19 family loci in Illumina runs (excluding 454 runs because of homopolymer indels). Whole-read canonical 21-mer spectra (`jellyfish bc -m 21 -C -f 0.01` + `jellyfish count -m 21 -C -c 7 --disk --bc`) for `SRR524725`, full untrimmed `SRR646564`, and `SRR650708` were analysed with `GenomeScope` 2.0.1 (`-k 21 -p 1` and `-p 2` from multiplicity ≥2) [86], model-free genome-size estimation ($\text{mass}_{\ge\text{trough}}/\lambda$), and KAT-style 2-D read-versus-assembly spectra. For family-wide dosage contrasts, loci were clustered by contig and BLASTN multi-mapping group (≥90% identity over ≥70 bp) and compared against non-family genes and large orthogroups (≥10 *T. solium* members) using 2,000-draw cluster bootstraps, without *p*-values.

---

## S5. Telling copy differences from differences between genotypes

This section describes genome-wide single-nucleotide variant calling, isolate genotyping, whole-assembly and mitochondrial comparisons, and fragment-level discovery and phasing of paralogous sequence variants at family loci.

* **Genome-wide SNVs and isolate genotyping**: Genome-wide single-nucleotide variants (call set CS1) were called with `bcftools` 1.24 (`mpileup -A -q 20 -Q 20 -d 1000 --ns UNMAP,SECONDARY,QCFAIL,DUP`, `call -m -a GQ`) [42] inside a strict static single-copy nuclear mask (non-host, non-NUMT, 1-kb relative depth <1.5 in all three Illumina runs, 100% 74-mer mappability, >5 bp from QUAL ≥ 20 indels, per-sample depth $[\max(8, \lceil 0.5b\rceil), \lfloor 1.5b\rfloor]$). SNVs were filtered to QUAL ≥ 30, MQBZ ≥ −4, het GQ ≥ 20, minor allele fraction ≥0.20, ≥1 forward and ≥1 reverse read per allele, and SP ≤ 30, with uncertainty estimated from 1,000-resample 100-kb block bootstraps. Roche 454 runs were genotyped at CS1 sites (call set CS2). Whole assemblies were compared directly with `minimap2 -x asm5 -c --cs --secondary=no`, and mitogenomes were re-mapped to `NC_004022.1`.
* **Family-locus variants and paralogous sequence variants (PSVs)**: Candidate variants and PSVs at family loci were discovered from the union of `bcftools` 1.24 (`-A -B -Q 20 -q {0,20} -d 1000000 -L 1000000`) and `FreeBayes` 1.3.10 (`--pooled-continuous -F 0.10 -C 3 -q 20 -m {0,20} --haplotype-length -1`) [43]. Every candidate site was recounted at the fragment level with `pysam` 0.24.1 (base quality BQ ≥ 20, duplicates excluded; position-based deduplication on egg BAMs) [80] across all seven genomic runs and both egg libraries, with fragment-level phasing over ≤700-bp windows (read pairs ≤3 kb).

---

## S6. Comparison with other species

This section details cross-species 18-kDa read, PacBio, *k*-mer, and haplotig checks, synteny mapping, multi-regime unit phylogenetics, structural similarity testing under a pre-written decision rule, contaminant removal, and *Taenia* pairwise conservation.

### S6.1 Cross-species genomic, long-read, *k*-mer, and haplotig checks

* **18-kDa alignments and simulated digests**: 18-kDa units were aligned across 13 cestode genomes using `minimap2 -x asm20 -c --eqx` and `BLASTN` (megablast/dc-megablast), and restriction digests were simulated with `Biopython` 1.88 `Bio.Restriction` (40 six-cutters) [87].
* ***T. multiceps* PacBio long reads**: PacBio Sequel subreads (`SRR6902695`–`SRR6902697`) were mapped with `minimap2 -x map-pb` both genome-wide and against two unit probes plus 40 5,366-bp BUSCO controls, paired with baited assembly-independent re-alignment (`probe2`) and reconciled with Illumina run `SRR3103080`.
* **Cross-species Illumina 25-mer copy numbers**: Illumina 25-mer copy numbers (`Jellyfish` 2.3.1) across *T. multiceps*, *T. saginata* (including `TSA-18` form A versus form B mapping and form-specific 25-mers), and *T. asiatica* were governed by pre-fixed quality rules Q1–Q4, paired with baited `bwa-mem2` whole-assembly checks.
* ***T. hydatigena* haplotig inflation check**: Separate assembly of allelic haplotypes in *T. hydatigena* was tested by combining `compleasm` 0.2.10 (`metazoa_odb12`), `minimap2 -x asm10 -D -c` self-alignment (`-P` cross-check), and `SRR13396652` 25-mers under pre-fixed verdict rules H1–H4 plus a labelled post-hoc unique-$k$-mer check.

### S6.2 Synteny and outgroup interval searches

* **Anchor-based synteny**: Conserved gene order was evaluated using low-copy anchor orthogroups (≤2 copies per species across nine cestodes, present in ≥4 species, family genes excluded), taking up to 10 anchors per flank plus internal anchors. Anchors were projected onto alternative *T. solium* assemblies with `miniprot` 0.18 (`-p 0.5 -N 3`, query coverage ≥0.4, nucleotide identity ≥0.5). The largest same-contig cluster (gap ≤1 Mb) sharing ≥3 anchors was placed onto *T. multiceps* coordinates (50-kb tolerance); positional evidence was graded `reference`, `strong` (≥5 anchors), `moderate` (3–4 anchors), or downgraded to `block_edge_only` if the nearest anchor lay >1 Mb away.
* **Outgroup interval searches**: Corresponding outgroup intervals in *H. microstoma* and *M. corti* were re-derived independently from raw GFF3 annotations and searched in six frames (`esl-translate -W -l 20 | hmmsearch -Z 1000000 --domZ 1000000 -E 1000 --domE 1000` with `OAF_all.hmm` and Pfam `fn3`), complemented by reverse projection of named outgroup genes.

### S6.3 Unit-level phylogeny

* **Matrix construction and multi-regime inference**: Unit-level phylogenies used OAF units (coverage ≥0.7) from six taeniid proteomes, the four *T. solium* genome-locus sets, and 20 published named units, plus 60%-identity-thinned oncA-like units and 19 generic human FnIII units, de-replicated within each species and role at ≥98% identity over ≥90% of the shorter unit. Six alignment-and-trimming regimes paired `MAFFT` 7.526 L-INS-i [74], `MUSCLE` 5.3 (`-align`) [88], and `FAMSA` 2.4.1 [89] with `trimAl` 1.5.1 (`-gappyout` and `-gt 0.5`) [90]. `IQ-TREE` 3.1.4 ran `-mset LG,WAG,JTT,Q.pfam -mrate G,R -cmax 5 -B 1000 -bnni -alrt 1000 -seed 20261211` [44] on all six matrices, plus a seventh PMSF profile-mixture run (`-m LG+C20+F+G4` on `MAFFT` `-gappyout` using its ModelFinder guide tree). Only bipartitions present in all seven runs with SH-aLRT ≥80 and UFBoot ≥95 in every run were treated as stable.

### S6.4 Structure prediction and pre-written structural similarity rule

The full decision protocol was written and cryptographically hashed (SHA-256 `4e679758…9d43`) prior to environment creation or GPU inference, with all minor implementation departures logged in the code repository.

* **Targets and inference**: 306 single-unit constructs (catalogue envelope ±10 aa, ≤250 aa): design targets of ~100 OAF units, ~100 length-stratified generic FnIII units (four length strata), ~50 oncA-like units (70% de-replicated with `MMseqs2`), candidate *M. corti* units, and context sets including ≤250-aa Pfam-less genes inside *H. microstoma* syntenic intervals. Monomeric structures were predicted with `ESMFold` v1 (`facebook/esmfold_v1`, rev. `75a3841ee059df2bf4d56688166c8fb459ddd97a`, four recycles; `PyTorch` 2.15.0+cu132, `Transformers` 4.57.6) [45] on an NVIDIA RTX 5090.
* **Confidence and predictor cross-check**: Confident models required envelope mean pLDDT ≥70. `ESMFold` accuracy was verified against AlphaFold Protein Structure Database v6 structures [46] (adequacy gate: median TM-score ≥0.70).
* **Scoring and verdicts**: OAF and generic FnIII units were split 50:50 into reference and held-out halves (seed `20261212`). For each confident query $q$, structural preference $\Delta(q) = S_{\text{OAF}}(q) - S_{\text{GEN}}(q)$ used the mean of the top five query-normalised `TM-align` (20240303) [47] TM-scores against confident reference halves after excluding same-species and ≥90%-identical neighbours (`Foldseek` 11.b853a93 3Di+AA and `--alignment-type 1` as secondary metrics [91]). Calibration gates required held-out ROC AUC ≥0.90 (lower 95% bootstrap bound ≥0.80 over 2,000 resamples) and leave-one-named-type-out AUC ≥0.80. Fixed thresholds $t_{\text{hi}} = \max(t_{\text{gen95}}, t_{\text{oaf05}})$ and $t_{\text{lo}} = \min(t_{\text{gen95}}, t_{\text{oaf05}})$ governed pre-registered unit-level and group-level structural verdicts.

### S6.5 Contamination removal and *Taenia* antigen conservation

* **Contaminant screen and pairwise conservation**: Before analysis, *D. caninum* contigs aligning ≥50% of their length at ≥90% identity to *T. multiceps* (`minimap2` 2.28 `-x asm20 -c`, `miniprot` 0.18, seed `20261212`) were removed as contaminants. Pairwise *Taenia* per-member antigen conservation used global alignments (`Biopython` 1.88 `PairwiseAligner`, BLOSUM62, gap open −10, gap extend −0.5, free end gaps) across *T. saginata*, *T. asiatica*, and *T. multiceps*, plus *T. hydatigena* genome presence.

---

## S7. Stage of transcription

This section documents RNA-seq trimming, transcript quantification, host-contamination screening, calibrated egg spliced-read scoring, within-study differential expression, and descriptive cross-species stage profiling.

* **Quantification and contamination checks**: All 33 *T. solium* RNA-seq runs were trimmed with `fastp` 1.4.0 (`--detect_adapter_for_pe --trim_poly_g --cut_tail -W 4 -M 20 --length_required 31`) and quantified with `Salmon` 1.10.3 against a decoy-aware WBPS19 index (`-k 31`, `quant -l A --validateMappings --gcBias --seqBias`) [48]. Transcript counts were summarised to genes with `tximport` 1.30.0 (`lengthScaledTPM` for matrices, length-offset counts for `DESeq2`) [92] in `R` 4.3.3 [93]. A 2M-pair competitive screen (`WBPS19` mRNA/genome, `NC_004022.1`, 50 *Taenia* rRNAs, Ensembl 116 pig/human cDNA+ncRNA, human 45S rDNA) and host-decoy re-quantification (full depth for nine cyst-type runs, 2M subsamples for 24 others) verified host-read levels.
* **Calibrated egg spliced-read scale**: Because stool-derived egg libraries consist mostly of genomic DNA, egg transcription was scored from unique spliced reads rather than exon depth. Full-depth egg BAMs (`HISAT2` 2.2.1), three 8M-pair cysticercus controls, and a 100-nt-trimmed genomic DNA control (`SRR14668031`, `HISAT2` 2.2.3) were evaluated against an intergenic null placing 20 random models of every WBPS19 gene structure (introns ≤1 kb, ≥2 kb from genes and family loci, excluding rDNA/mtDNA and ≥50 bp from gaps; seed `20261211`). Thresholds $S = 1$ (detected) and $K = 5$ (strong, chosen after inspection of the spliced-fragment ladder) on unique (`NH:i:1`) spliced fragments defined evidence classes `a`–`f`; only spliced classes (`a`, `b1`, `b2`) were accepted as egg RNA evidence, calibrated by Poisson/negative-binomial detection-power calculations and thinned cysticercus libraries.
* **Selected-model egg splice rule**: Curated family units were scored under a pre-written rule (SHA-256 `f2c081a0…`; minor implementation deviations logged in the repository) counting distinct unique spliced fragments over coding introns plus UTR introns (annotated or canonical strand-matching junctions within 2-kb flanking windows truncated at the next same-strand gene, requiring ≥2 unique fragments in ≥1 library) at $S = 1$ and $K = 5$, reporting coding-only classes alongside and running an intergenic background check.
* **Differential expression and cross-species RNA-seq**: Within-study differential expression used `DESeq2` 1.42.0 [49] and `ashr` 2.2-63 (seed `20261211`) [94] in `R` 4.3.3, with no cross-study contrasts. Primary Wald tests applied `lfcThreshold = 1`, `altHypothesis = "greaterAbs"`, and Benjamini–Hochberg `padj < 0.05` over the union of six contrasts across 9,983 tested genes, paired with `lfcThreshold = 0`; shrinkage `ashr` *s*-values were reported alongside without defining the flag. Cyst evagination responses used union-BH `padj < 0.05` on $|\log_2\text{FC}| > 1$ across six successive phases, analysing taurocholate separately. Cyst-type contrasts were unpaired as primary (all six possible pairings in Supplementary Information; racemose flagged as host-confounded). Cross-species RNA-seq used ≤30M pairs for `fastp`/`Salmon` 1.10.3 and the first 10M pairs for `HISAT2` 2.2.3 (`--max-intronlen 20000 --no-unal`) and `Subread` 2.1.1 `featureCounts` [95]. Because most comparator stages had single libraries, calls were descriptive only (expressed ≥1 TPM; oncosphere-enriched ≥1 TPM and ≥2-fold above every other stage; runs with <1M assigned fragments excluded; no *p*-values).

---

## S8. Context analyses of adhesion domains, orthology, and host-interface families

This section provides the full domain-scanning, comparative adhesion-census, orthology, host-interface panel, and genome-wide translated-search protocols used to place the OAF in evolutionary and genomic context.

### S8.1 Pfam scanning and adhesion-domain census

* **Pfam scanning**: Core proteomes were scanned with `pyhmmer` 0.12.3 (`HMMER` 3.4) [96] against Pfam-A 39.0 (53,275 HMMs, `--cut_ga`, `Z = domZ = 53,275`) [35] with clan-overlap resolution (`pfam_scan.pl` precedence), plus a separate sub-GA tier (`i-E ≤ 0.01`). The five outgroups were scanned identically with the exact clan-complete 7,889-HMM subset (verified identical on three core proteomes). A nested-family (`#=GF NE`) handling bug in the domain-scanning script was fixed in code without regenerating stored domain tables because zero proteins in adhesion or host-interface families changed.
* **Adhesion census**: The census configuration (Table S19) defined 31 rows, comprising 22 route-B Pfam families (including `PF20805`/`PF20806` for integrin alpha) and three excluded non-adhesion rows; tetraspanins, innexins, and a neurexin-IV/Caspr row were placed outside the census in the host-interface panel. `InterProScan` 5.78-109.0 (InterPro 109.0: SMART 9.0, PROSITE profiles 2026_01, CDD 3.21, Gene3D 4.3.0, SUPERFAMILY 1.75, PANTHER 19.0; `-dp -iprlookup -dra`) [50] ran locally on uniformly prefiltered candidates across all 15 proteomes (an extra *T. solium* secretome pass was excluded from cross-species comparisons); prefilter recall was audited against UniProt truth sets and two 500-protein random non-candidate draws. Predicted topology combined `DeepSig` 1.2.5 (predicted signal peptides) [97], `PredGPI` commit `35ac137` (specificity ≥0.70 plus predicted signal peptide) [98], `TMbed` 1.0.2 (`ProtT5-XL-U50` half encoder, flatworms) [99], UniProt `TRANSMEM` (hosts), and a calibrated 19-aa Kyte–Doolittle hydrophobicity fallback (≥2.2, calibrated on *T. solium*). Primary cross-species comparisons used the permissive, topology-independent count across four denominators (per 10,000 genes, per 10,000 genes / BUSCO completeness, per 1,000 complete `metazoa_odb12` BUSCOs via `compleasm` 0.2.10, and per 1,000 leave-one-out flatworm-core hierarchical orthogroups), both *M. lignano* policies, leave-one-out species drops, Dollo/Wagner parsimony on 14- and 19-tip trees (including alternative Cercomeromorphae topology), and outgroup polarity rules (without rank tests or *p*-values).

### S8.2 Orthology, host similarity, genome-wide screens, and host-interface panel

* **Orthology and screens**: Orthogroups across the 14 non-redundant core proteomes (excluding `tsol_gb`) were inferred with `OrthoFinder` 3.2 (`-S diamond_ultra_sens -M msa`, `DIAMOND` 2.2.9 [100], `FAMSA` 2.4.1, `FastTree` 2.2.0 [101]) [51], host-rooted (`-fgt -s`). Sequence similarity to host proteins used `DIAMOND` 2.2.9 (`--ultra-sensitive -e 1e-3`; primary threshold ≥60% identity over ≥70% bilateral coverage; E-value and size-independent sensitivity tiers) plus exact 8-/9-mer and longest-shared-peptide screens versus shuffled nulls. `CAFE` 5.1.0 (single $\lambda$, Poisson root, global error model, mean-path-length ultrametric tree) [102] nominated candidate orthogroups strictly for artefact inspection; OAF expansion was assessed from detection and counts on the tree rather than from a birth–death model. A post-hoc lineage comparison contrasted the Pfam-GA universe minus OAF and oncA-like via a descriptive conditional MLE odds ratio and exact 95% CI (no *p*-value). Genome-wide screens computed size-matched hierarchical-orthogroup family-share expectations (50 nearest N7 HOGs + root-OG sensitivity), `SF_strict` superfamilies (with giant-component guard), and 30-Pfam transposable-element (TE) flags.
* **Host-interface panel**: 15 families (Table S20; six host-interface: tetraspanin `PF00335`, GP50 `PF18997`, 8-kDa antigen `PF05596`, Kunitz `PF00014`, papain C1 `PF00112`, trypsin S1 `PF00089`; four adhesion candidates outside the primary census: fasciclin `PF02469`, glypican `PF01153`, syndecan `PF01034`, CD36 `PF01130`; two junction context: innexin `PF00876`, neurexin IV/Caspr `PF00754 AND (PF02210 OR PF00054)` calibrated on human `CNTNAP` genes; three moonlighting context: enolase `PF03952 OR PF00113`, annexin `PF00191`, 14-3-3 `PF00244`) were counted uniformly by Pfam-A 39.0 GA thresholds across all 20 proteomes, with unthresholded outgroup bit-score ceiling calibration (`Z = 53,275`) for cestode-seeded `PF18997` and `PF05596`.

### S8.3 Genome-wide translated search, fixed locus rule, and validation

* **Library construction**: UniProtKB 2026_04 (`X-UniProt-Release`; InterPro 111.0, Pfam 39.0) [31] was queried via scripted REST union of Route A (adhesion names, 836,859 entries), Route B (22 route-B Pfam signatures, 1,662,737 entries; unrestricted because $|A \cup B| = 2,025,265 \le 3\text{M}$; `PF20805`/`PF20806` were added to the proteome census only), and Route C (37 taeniid controls), isolating 318 *T. solium* (`taxid 6204`) entries in `self_set`. The main library (2,024,983 accessions; 1,966,162 unique sequences) was clustered hierarchically (`MMseqs2` 20.ae60e `--min-seq-id L -c 0.8 --cov-mode 0 --cluster-reassign 1`) at 90%, 70%, and 50% identity while protecting all 15,269 Platyhelminthes and Route C entries as singletons (`c50` = 444,769 representatives, 268,904,741 residues / 268.9 Mb; `self_set` = 237,604 residues), choosing `c50` over `c70` under a pre-set 8-hour runtime projection on a 5.1-Mb WBPS19 pilot slice.
* **Two-pass uncapped GPU search**: All four *T. solium* assemblies were searched with `MMseqs2`-GPU (`20-ae60e`, CUDA 13, RTX 5090) [52]: `createdb` → `extractorfs --translation-table 1 --min-length 30` → chunked GPU `ungappedprefilter` on `--mask 0` padded target database → `align -a -e 1e-3 --alt-ali 0 --comp-bias-corr 1` → `offsetalignment` → `convertalis`. Pass 1 capped hits at $K = 4000$; saturated ORFs ($n_{\text{pref}} \ge K$ and [$n_{\text{acc}} \ge 0.5K$ or deepest accepted rank $> 0.5K$]) were re-searched uncapped in pass 2 (`--max-seqs` = library size). Mitochondrial contigs were flagged by 25-mer containment against `NC_004022.1`.
* **Fixed locus rule**: Fixed on `tsol_wbps` before computing or viewing `tsol_mex`, `tsol_hua`, or `tsol_pun` (one non-numerical crash fix on empty gene baselines was verified byte-identical on `tsol_wbps`). Anchor high-scoring segment pairs (HSPs) required ≥63 bits, ≥30% identity, and ≥50 aa; member HSPs required ≥43 bits. Per-(contig, strand, target) dynamic-programming chaining used max intron 10 kb, genomic overlap ≤30 nt, target overlap ≤max(15 aa, 30% shorter), and a tandem-restart guard; locus clustering used ≥20% exon overlap with a tandem-paralogue over-merge guard. Support clusters grouped protected sequences at 50%/0.8 for counting only (15,269 → 8,858 clusters). High-confidence loci excluded mitochondrial, self-only, repeat-like (≥10 loci and <20% coverage), and unconfirmed low-complexity calls (≥40% residues in 12-aa Shannon entropy <2.2 bits or 20-aa top-3 ≥75% unless Pfam-confirmed), requiring standardised chain E ≤ 1e-20 and best target coverage ≥0.30; unannotated loci additionally required ≥3 non-self support clusters, no TE Pfam domain, and no antisense gene model. Family assignment required the highest-precedence Pfam-A 39.0 GA route-B domain on translated merged HSP segments or the frozen OAF/oncA-like unit rule, else `family_unconfirmed`; `domain_confirmed_set` required high-confidence AND domain-confirmed. The TE/repeat filter required no strong TE Pfam on the locus or six-frame ±2-kb flanks (`--cut_ga`, i-E ≤ 1e-3), not (≥30% of top-10 targets TE-linked AND ≥2 such targets), megablast genomic copy number ≤3 (word 16, ≥80% identity over ≥50% exonic query, own site excluded; fixed 95th percentile of 600 random WBPS19 genes), and an intact ORF over a non-TE Pfam domain.
* **Validation and negative controls**: Validation combined a synthetic truth set (28 genes + 1 decoy), WBPS19 Pfam-GA benchmarking, stratified uncapped saturation re-searches (`tsol_wbps`, `tsol_mex`), and four-way reciprocal cross-assembly correspondence across all four *T. solium* assemblies combining nucleotide (`minimap2 -x asm10 -c --secondary=yes -N 20 -p 0.5 -s 80`; placed at ≥50% exonic coverage, ≥90% identity), protein (`miniprot -N 10 -p 0.5 --outs=0.3`; placed at ≥50% coverage, ≥85% identity), 2-kb flank synteny (≥80% covered at ≥90% identity, unique), and whole-assembly alignment (`minimap2 -x asm5 -c --secondary=yes -N 5` primary, `-x asm10` sensitivity; ±1-kb flank windows ≥80% aligned) into four states (present, present-degraded, flank- and WGA-spanned deletion, and not assessable, calibrated on same-isolate `tsol_wbps` versus `tsol_mex` with one-sided 95% Clopper–Pearson bounds). Production-equivalent GPU negative controls searched 906 reversed and dinucleotide-shuffled WBPS19 contigs (10,020,689 bp / 10.02 Mb each; seeds `20261211`, `20261212`).

---

## S9. Reproducibility, code, and data availability

This section documents the frozen membership tables, automated consistency controls, computational workflow steps, locked Conda environments, and pinned external tool versions.

### S9.1 Frozen membership, quantity centralisation, and auditing

Family membership sets were cryptographically hashed (SHA-256) and verified on every load. All manuscript quantities were compiled into one audited summary table (Table S26) checked automatically against module outputs for consistency. Only analyses backed by committed workflow scripts and manifests are reported in the manuscript.

### S9.2 Computational workflow summary

| Analysis component | Environment | Hardware / Network | Summary of operations |
|---|---|---|---|
| Data retrieval and cleaning | Core analysis | CPU / Network | Download assemblies, proteomes, and reads; apply NCBI FCS-GX cleaning; record SHA-256 checksums |
| Reference library & GPU search | Core analysis | GPU / Network | Construct clustered UniProtKB 2026_04 library (`c50`, `self_set`); run two-pass uncapped `MMseqs2`-GPU translated searches and call fixed-rule loci |
| Domain & adhesion-census scans | Core analysis, InterPro, topology | CPU & GPU / Local | Scan proteomes with Pfam-A 39.0, `InterProScan`, `DeepSig`, `PredGPI`, and `TMbed`; run outgroup scans |
| Family definition & phylogenetics | Core analysis, antigen | CPU / Local | Build FnIII unit catalogue, apply frozen classification rule, run validation suites, synteny, and multi-regime `IQ-TREE` phylogenies |
| RNA-seq & splice curation | Quantification, antigen | CPU / Network | Quantify 33 *T. solium* and 26 comparator RNA-seq libraries; run two-pass `HISAT2` splice alignment, gene-model curation, egg calibration, and `DESeq2` contrasts |
| Orthology & host-interface | Core analysis, orthology | CPU / Local | Infer `OrthoFinder` orthogroups, host-similarity screens, `CAFE` artefact checks, and 15-family host-interface counts |
| Read-based copy number & variants | Read analysis | CPU / Network | Map genomic runs, normalise depth, correct GC bias, count 25-mers/21-mers, call split-read junctions, fit joint copy-number likelihoods, and phase PSVs |
| Structure prediction | Structure, topology | GPU / Network | Predict 306 single-unit structures with `ESMFold` v1; validate against AlphaFold DB v6; score with `TM-align` and `Foldseek` |
| Conservation & integration | Core analysis, antigen | CPU / Local | Remove *D. caninum* contaminant contigs; compute *Taenia* pairwise conservation; compile audited tables and figures |

### S9.3 Locked software environments and external tool versions

Nine locked Conda environments with explicit package manifests were used:
- **Core analysis**: Python 3.11.18, `mmseqs2` 20.ae60e, `hmmer` 3.4, `pyhmmer` 0.12.3, `diamond` 2.2.9, `orthofinder` 3.2, `blast` 2.17.0, `iqtree` 3.1.4, `mafft` 7.526, `famsa` 2.4.1, `fasttree` 2.2.0, `trimal` 1.5.1 (binary reports `1.5.rev1`), `mcl` 22.282, `miniprot` 0.18, `compleasm` 0.2.10, `seqkit` 2.14.0, `biopython` 1.88, `scipy` 1.17.1, `statsmodels` 0.15.0, `aria2` 1.37.0.
- **RNA-seq quantification**: Python 3.11.17, `salmon` 1.10.3, `fastp` 1.4.0, `hisat2` 2.2.3, `samtools` 1.23, `sra-tools` 3.4.1, `minimap2` 2.31, `seqkit` 2.14.0, `subread` 2.1.1, `pysam` 0.23.3, `r-base` 4.3.3, `bioconductor-deseq2` 1.42.0, `bioconductor-tximport` 1.30.0, `r-ashr` 2.2-63.
- **InterProScan**: Python 3.11.18, OpenJDK 17.0.21.1, Perl 5.44.0.
- **Signal-peptide prediction**: Python 3.8.20, `deepsig` 1.2.5, `tensorflow` 2.2.0, `biopython` 1.83.
- **Transmembrane prediction**: Python 3.11.18, `tmbed` 1.0.2, `torch` 2.15.0, `transformers` 4.57.6.
- **Orthology birth–death checks**: `cafe` 5.1.0.
- **Antigen phylogenetics & splice assembly**: Python 3.15.2, `hisat2` 2.2.1, `samtools` 1.21, `minimap2` 2.28, `stringtie` 2.2.3, `emboss` 6.6.0, `paml` 4.10.7, `hhsuite` 3.3.0, `muscle` 5.3, `bedtools` 2.31.1.
- **Read-based copy number & variants**: Python 3.11.18, `bwa-mem2` package 2.3 (binary 2.2.1), `samtools` 1.24, `mosdepth` 0.3.14, `bcftools` 1.24, `freebayes` 1.3.10, `minimap2` 2.31, `fastp` 1.4.0, `kmer-jellyfish` 2.3.1, `genomescope2` 2.0.1, `pysam` 0.24.1, `biopython` 1.88, `statsmodels` 0.15.0, `sra-tools` 3.4.1.
- **Structure comparison**: `tmalign` 20240303, `foldseek` 11.b853a93, `mmseqs2` 20.ae60e (paired with PyTorch 2.15.0+cu132 and `transformers` 4.57.6 for `ESMFold` v1).

Externally pinned tools: `MMseqs2`-GPU (`20-ae60e`, commit `ae60ef69`, CUDA 13, NVIDIA RTX 5090 driver 595.112.07 / CUDA 13.2), `InterProScan` 5.78-109.0 (InterPro 109.0), `PredGPI` (commit `35ac137`), `ESMFold` v1 weights (`facebook/esmfold_v1`, HuggingFace revision `75a3841ee059df2bf4d56688166c8fb459ddd97a`), and `ProtT5-XL-U50` half-precision encoder weights. Note three deliberate cross-environment version distinctions: (i) `bwa-mem2` bioconda package 2.3 installs a binary reporting version 2.2.1 (recorded in BAM `@PG` headers); (ii) `HISAT2` 2.2.1 built the WBPS19 index and full-depth egg/cyst BAMs, whereas `HISAT2` 2.2.3 ran the 33-library pass-1/pass-2 splice alignments, the gDNA negative control, and cross-species RNA-seq; (iii) `MUSCLE` 5.3 was used for unit phylogenetics. Per-stage runtime and memory usage are summarised in Table S28.

---

# Supplementary Results

This section reports additional quantitative details, per-library values, per-site read counts, validation statistics, and sub-class breakdowns supporting the main Results, organised under matching subsection headings.

## Material and analytical approach

The four analysed short-read *Taenia solium* assemblies were Mexican WormBase ParaSite release 19 (WBPS19; PRJNA170813; 122.4 Mb; 12,356 genes), Mexican GenBank (GCA_001870725.1; 129.6 Mb; 11,854 genes), and two unannotated Peruvian assemblies (GCA_002082475.1 and GCA_002221735.1; Table 1; Table S1).

## *TSOL18* is a multi-copy head-to-tail repeat collapsed to one locus in every *T. solium* assembly

On WBPS19 contig_01408, the repeated unit carrying *TSOL18* (TsM_000390400) spanned positions 1–5,363 and the flanking plateau spanned positions 5,365–18,098 (Fig 2B; Table 2). Four N bases on contig_01408 (4,610, 5,062, 5,364, and 17,559) marked copy-divergence boundaries.

Mexican Illumina GA IIx (SRR524725) showed a GC-linked depth excess without a breakpoint (raw unit 6.47; coding sequence 7.95). Its depth tracked local GC content across all 36 windows ($\rho$ = 0.64) and 25 flank windows ($\rho$ = 0.63; Fig S3). GC adjustment reduced these values to 4.33 [3.19–5.88] for the unit and 4.82 [3.55–6.55] for the coding sequence (Table 2); GA IIx is therefore shown only as that library.

Head-to-tail junctions stood at 5.29 [3.6–8.0] copies per haploid genome in Peruvian genotype 1 (SRR646564), 5.12 [3.4–7.8] in Mexican 454 Titanium (SRR522869), and 5.38 [3.2–10.8] by 25-mers in SRR646564 (Fig 2C; Table 2; Table S3). By contrast, unit-to-flank junctions stood near two copies: 1.91 [1.2–3.2] in SRR646564, 1.67 [0.9–3.0] in SRR522869, and 1.97 [1.2–3.9] by 25-mers. The flanking region also stood near two copies (25-mers 2.31; depth supported set {2}; Table 2). Across SRR646564, 25-mer counts stepped up from 4.44 over the unit body (1–4,609) to 5.88 (4,611–5,061) and 6.75 (5,063–5,363). This step matches two partial ends across a ~326-bp spacer, bridged by single 454 reads (one each in SRR522869 and SRR644531). Two inverted arms of head-to-tail units with outer flanks fit 50/52 observables in SRR646564 and 53/54 in SRR522869 for 4 or 5 complete units (Fig 2D).

## The 18K repeat unit is conserved in *Taenia multiceps* and confirmed on single long reads

The *T. solium* unit aligned to the *T. multiceps* *To18* unit on LG5 at 0.8808 identity over 5,359 columns, while the flank aligned directly beyond the array (0.8565 over 11,847 columns) and inverted opposite the array (0.780 over 12,918 columns; Fig 3A–B; Table S4). In silico, 16 of 40 six-base restriction enzymes cut the unit once—giving one 5,363-bp band regardless of copy number—and 15 did not cut (Fig S4B).

PacBio long-read support comprised 435 subreads from 337 molecules. Single molecules carried up to 6 consecutive head-to-tail units, including 63 with ≥3 units and two with 6, at a 5,386-bp repeat period (Fig 3D; Fig S4A; Table S4). Typing the distinguishing J segments recovered one inner arm only: J_arm1 had 0 reads (0 molecules), whereas J_arm2 had 55 reads (46 molecules) and J_left had 139 (110) (Fig 3C, E). Across 59 base differences between the two assembled arms, long reads favoured arm 2 by 2,275 to 381 bases. At 57/59 of those sites, zero Illumina fragments supported arm 1 (Fig 3C, F).

## Copy numbers across antigen loci, genome-wide collapse, copy-level variants, and other *Taenia* species

*TSOL16* (TsM_000130200, L079) gave 3.9 [3.3–4.9] copies per haploid genome (joint set {4}; Fig 4A; Table 2). Its distinct flanks—contig_03498 at 1.44 and contig_02522 at 1.31 25-mer copies in SRR646564—point to a duplicated segment larger than the contig rather than a head-to-tail repeat of it. *Tso31* (TsM_000203200, L012) sat at single-copy depth (1.1 [1.0–1.4] by depth; 1.0 [1.0–1.4] by 25-mers; Fig 4A; Fig S2B; Table 2). Across family loci, 25-mers closely matched read depth (median ratio 1.02, IQR 0.97–1.07, $\rho$ = 0.90 in SRR646564). Across the five libraries, sequence dosage ranged 2.8–3.7× across 88 OAF loci (2.40–3.27 excluding repeats) and 3.3–6.2× across 38 oncA-like loci, versus 2.0–2.7× for large-orthogroup genes and 1.1–1.2× for non-family genes (Table 2; Table S5). At the ≥1.5× collapse threshold, 49–67% of OAF loci were collapsed, versus 37–46% of large-orthogroup genes and 11–13% of other genes (OAF-to-large-orthogroup ratio 1.36, 1.06–1.67 across three Illumina libraries; Fig S7; Table 2).

Genome-wide, 10.7% of assembly-unique 21-mers reached ≥1.5× in SRR646564 (Fig S8). Unannotated sequence accounted for 56–58% and soft-masked repeats for 32–33% of collapsed sequence, while OAF loci comprised 0.3% and oncA-like loci 0.1% (Fig S8C; Table 2). The GenomeScope2 model fit on the complete Peruvian 21-mer spectrum gave 247–249 Mb (Fig S8B; Table 2).

Across the five interpretable libraries, *TSOL18* Y69 appeared on 22–28% of fragments (pooled 107/441, 24.3% [20.3–28.5%]; Fig 4B; Table S6). Y69 was not seen in Peruvian genotype 2 (SRR644531, 0/13), in the Zambian genomic run (SRR14668031, 0/12, which showed an unexplained 28.7× *TSOL18* unit depth), or in the two Zambian egg libraries (0/134 total, 0/31 spliced; Fig 4B; Table S6). At *TSOL16*, the TSOL16B coding pair occurred on 20–33% of fragments across five libraries and on 3/8 fragments in Peruvian genotype 2; both coding differences were always linked on one fragment (103 both, 0 mixed), while the third, synonymous AY147842 site appeared in 0/405 fragments (Fig 4C; Table S6). TSO45-3A/5A-type reads stood at 14–44% in four libraries versus 7/129, 3/120, and 0/100 in GA IIx (Fig S9B; Table S6). In Peruvian genotype 1, the *Tso31*-like locus L013 was deleted (zero-coverage block 4,582 bp; Fig 4A; Fig S2B). In the complete Peruvian paired-end run, 21-mer heterozygosity was 0.03–0.08%. Heterozygous-looking SNVs were rare in single-copy sequence (2.1–3.6 per Mb strict; 0.011–0.038 per kb in less-filtered 0.8–1.2× windows) compared with 1.5–26 per kb in collapsed windows (Fig 4D). Homozygous differences between Mexican GA IIx and Peruvian genotype 1 stood at 0.034461 and 0.0333972 per kb (0.0 between Peruvian libraries; Fig S9A; Table S7). Only 4 homozygous differences fell at family loci, with 0 in coding sequence.

In *T. saginata*, 18K 25-mer copies were 6.0 and 5.4 (mapping 5.3 [4.2–6.4]; Fig 4E; Fig S10A; Table S4). In *T. asiatica*, 18K 25-mer copies reached 14.1 and 14.6 (mapping 15.7 [12.6–19.8]). The 16K locus was also multi-copy in both *T. saginata* (7.3, 6.8) and *T. asiatica* (11.0, 11.2). Across assembled OAF loci, 25-mer dosage was 1.12 in *T. multiceps* (0.79 per assembled 18K locus across 12 loci), 1.67 and 1.58 in *T. saginata*, 2.10 and 2.19 in *T. asiatica*, and 3.59 and 3.82 in *T. solium* (Fig S10B; Table S4). In *T. saginata* reads, only one published *TSA18* form appeared (form-B fraction 0.008 and 0.008; form-B 25-mers 0.0 [0.0–0.0]; Table S6).

## The FnIII-like oncosphere-antigen family, its boundary, species distribution, and detection limit

OAF units formed a non-taeniid-free component across 31.8–55.0 bits, holding 752, 750, and 709 units at 35, 40, and 50 bits (Fig S11; Table S10). Named types joined at 55.0–81.0 bits, whereas generic FnIII units and small *Mesocestoides corti* proteins approached across 28–32 bits. That 31.8-bit join passed through one unassigned 103-aa *Hydatigera taeniaeformis* unit (OAF 41.1 bits, margin 9.4); without it, *M. corti* joined at 29.8 bits. Under the frozen rule (32-bit floor, >10-bit margin), 437/449 proteome OAF units scored ≥40 bits and 361/371 held across the sensitivity band. *Taenia* counts stayed constant across 25–35-bit floors, losing ≤2 genes at 40–50 bits (Fig S12). Held-out false calls were 0/2,509 in non-cestode units (upper bound 0.0012), 0/1,537 in unused outgroups (0.0019), and 0/1,265 in non-taeniid cestodes (0.0024; Fig 5B; Table S10).

*Taenia crassiceps* carried 19 annotated OAF gene models (Table S9). *Taenia hydatigena* held 715 OAF loci with read dosage 0.96 (null 1.00–1.03) and 178 at half depth, showing no haplotig inflation. In *Dipylidium caninum*, non-detection followed removal of 659 contaminant *T. multiceps* contigs (2,497,541 bp; identity 0.9992 [0.9975–1.0000]); those contigs carried 5 OAF and 4 oncA-like loci, leaving 0/0 after cleaning (Fig 5A; Table S11). OncA-like models spanned Taeniidae (2–89; *T. solium* 18: 15 oncA-like and 3 mixed) and *M. corti* (5; Fig 5A; Table S9).

Using ESMFold v1 (306 models; median TM-score 0.848 vs AlphaFold DB; AUC 1.000), none of the sub-threshold *M. corti* units scored OAF-like or generic-like (0 OAF-like, 0 generic-like, 5 undecided, 1 unconfident), with $\Delta$ = −0.029 to +0.023 above 46/47 held-out generic units yet below every OAF positive (Fig S14; Table S13). OncA-like units were not closer structurally to OAF than to generic FnIII (38/43 generic-like, 75.5–94.9%; 0/43 OAF-like; Fig S14; Table S13). Across seven tree runs, 152/932 splits were stable (SH-aLRT ≥80, UFBoot ≥95), including 140 OAF-only splits: 98 within *Taenia*, 3 *Taenia*+*Hydatigera*, 2 spanning all three genera, and 33 single-species (Fig S15; Table S14). The 18K clade recurred in 7 runs (min UFBoot 92), and 0 stable splits joined *Taenia* with EG95/EM95. Counterparts existed for 27/77, 30/77, and 35/77 *T. solium* OAF rows in *T. saginata*, *T. asiatica*, and *T. multiceps* (18 in all three). Unit identity across these three species was 60.8%, 62.9%, and 58.8% for TSOL18, and 80.4%, 80.4%, and 82.5% for TSOL16A.

OAF units evolved at a median 6.471× the genome-wide rate across 20 pairs in 7 species pairs (2.39–18.61), yielding simulated recall of 0.4–29% over pair-rate quartiles at the Taeniidae–Hymenolepididae split (Fig 5B; Fig S16; Table S15). Synteny groups SG023 and SG129 shared anchor-ordered OAF loci between *Taenia* and *Echinococcus* (0 in *Hydatigera*), and SG001 (45W/*Tso31*) was shared among *Taenia* (Fig 5C; Fig S17; Table S16). In *Hymenolepis microstoma*, corresponding bracketed intervals (10–15 anchors, 140–604 kb, 13–60 genes) held 0 family loci and no six-frame hit >11.1 bits. Across all 34 synteny groups (14 distinct intervals), 0 held a family locus and the highest six-frame hit was 22.1 bits (Table S16).

## Comparative context

In the family-agnostic screen of orthogroups with members only in the taeniid gene sets examined (331 multi-copy root orthogroups; Fig S18; Table S17), OAF ranked 1/351 overall and 1/18 predicted-secretory under strict superfamilies (holding 186 of 333 OAF gene models), as well as 1/308 clean and 1/15 predicted-secretory clean. It ranked 9/331 at root orthogroups and 7/338 at Taeniidae N7 hierarchical orthogroups. Strict repeat filters were omitted from the summary because they absorb tandemly amplified families. Three non-OAF predicted-secreted groups (OG0000088, OG0002748, and OG0007978) also had complete, transcribed *T. solium* models. Against size-matched Taeniidae orthogroups, *T. solium* tracked its genome-wide deficit in large families (1.6×, P74). By contrast, *Echinococcus* and *Hydatigera* exceeded Taeniidae-level expectations (2.69 P92; 1.92 P90; 6.12 P98) but not root-level predictions (*E. multilocularis* 0.71, P40; Table S18).

*T. solium* WBPS19 held 356 permissive adhesion-domain genes and 168 strict genes on its own predicted topology standing alone (Fig S19; Table S19). Taeniids carried 222.3–357.5 adhesion-domain genes per 10,000 models (*T. solium* 283.3, rank 5/7) versus 220.3–290.3 in other flatworms. The log2 ratio was 0.14 overall, 0.07 with *Macrostomum lignano* clustered, and 0.17 with *M. lignano* excluded. C-type lectin genes were few in cestodes and trematodes (2–9 Pfam-only) relative to a monogenean (24), *Schmidtea mediterranea* (34), and lophotrochozoans (114–417). Zero of 356 *T. solium* adhesion-domain genes had high full-length identity to a host protein (maximum 57.6%). The post-hoc comparison (excluding OAF and oncA-like) showed no excess of Pfam-GA adhesion genes in taeniid-only orthogroups (2/223 vs 120/7,438; OR 0.552, 95% CI 0.066–2.062; Table S19). In the host-interface panel (Fig S19; Table S20), GP50 spanned cestodes (*T. solium* 25; Taeniidae 7–83; *H. microstoma* 41; non-cestodes 0/10); *T. saginata*, *T. asiatica*, and *T. multiceps* carried 83, 75, and 56 GP50 models beside 59, 71, and 86 OAF models. Similarly, 8-kDa antigens spanned cestodes (11 in *T. solium*, 4–37 in Taeniidae, 7 in *H. microstoma*, 0/10 non-cestodes), whereas tetraspanins were widespread (38, 24–41, 47, and 10/10).

In the supplementary methods validation across all four *T. solium* assemblies (Table S12), the fixed-rule translated search recovered 240/249 Pfam-defined WBPS19 adhesion-domain models as clean loci and 246/249 as high-confidence loci. Abstaining where no domain was confirmed raised label agreement to 96.3% (155/161), versus 6.3% (196/3,108) from library-inherited votes. In the unannotated Peruvian assemblies GCA_002082475.1 and GCA_002221735.1, it called 5,232 and 5,340 loci (1,069 and 1,098 high-confidence). Across Mexican GenBank, Huancayo, and Puno, 0 assessable WBPS19 loci were unplaced. Finally, 20.0 Mb of reversed and dinucleotide-shuffled controls yielded 0 false high-confidence domain-confirmed loci (one-sided 95% upper bound 18.3 per genome).

## Gene models of the *T. solium* family complement

Among the 42 annotated OAF gene models in WBPS19, 4 were transcript-proven, 1 probable, and 2 possible contig-edge fragments (Fig 6C; Table 3; Table S21). Canonical small antigens numbered 33 as annotated, 29 excluding proven or probable fragments, and 31 including two models completed from Mexican GenBank. Among the 16 RNA-supported models, 10 were RNA-supported complete and 6 RNA-supported partial. Overall, 28/42 models were predicted secreted (15) or predicted GPI-anchored (13) (Table S21).

For the curated 130-aa *TSOL18* model (curated:tsol_wbps:L050), across all 35 splice-evidence BAMs from 33 runs, intron 2 carried 3,265 unique spliced fragments (1,175 and 2,089 in eggs) and intron 1 carried 271 (Fig 6A). The stop codon lay at 2,984–2,986, followed by 3'-UTR junctions with 4,010 and 440 fragments. WBPS19 shifted the exon 3 acceptor by 5 nt (0 fragments; 151 aa), and GenBank fused exons 1–2 with TsM_000955400.

At L084, *Tsol15* (GU338867.1) and EST GT892870.1 joined TsM_000085200 and TsM_000120000 into a two-unit (OAF-gen-OAF) 45W/*Tso31*-type gene; TsM_000120000 is therefore a proven 3' fragment with an unresolved 5' end and receives no predicted signal-peptide, anchor, or topology call (Fig 6B; Table 3). Only L060 (TsM_000334200; 159 aa, predicted GPI-anchored) documented a single-domain transcript with a predicted signal-peptide exon (280 final-intron fragments; 1 caveat EST; Fig 6B; Table 3). *TSO45-1* (AF267123.1) spanned L119 and TsM_000501100, while *TSO45-4* (TsM_001089500; 1.000 identity to AF267124.1 1–180) and TsM_000819700 completed on Mexican GenBank (Fig S20; Table 3). Across species, spliced reads verified 5/24 mixed OAF+oncA models as single transcripts (4 *T. multiceps*, 1 *Echinococcus multilocularis*) and contradicted 0; another 4 were partly supported (*T. solium*) and 15 remained untested (Table S22).

## Stage of transcription in *T. solium*

Egg-splicing background controls gave 2.868 expected spurious UTR introns, and 0 of 199,791 random intergenic GT–AG pairs carried a unique spliced egg fragment (Fig S21; Table S23). Genome-wide, 32 genes reached the strong class, 231 the replicated class, and 623 the single-library class (Fig 7A; Table S23).

*TSOL18* carried 1,200 and 2,334 unique spliced coding-intron fragments in the two egg libraries (1,798 and 3,856 including its 3'-UTR intron; sums over collapsed copies; Fig 7A; Table 3). Full OAF egg-evidence class counts across the 42 models were: coding+UTR introns gave 6 strong models (5/41 distinct genes, *TSOL18* included), 2 replicated (2/41), 1 single-library (1/41), 29 none, and 4 single-exon; coding introns alone gave 5 strong models (4/41), 1 replicated (1/41), and 3 single-library (3/41) (Table S23). The other strong OAF genes rested mainly on egg library 2: TsM_000334200 had 5/275 coding fragments, while TsM_000406700 (52/1,354 coding; 248/3,887 coding+UTR), TsM_000085200/TsM_000120000 (8/356 coding; 16/611 coding+UTR), and TsM_000621200 (2/1 coding; 5/104 coding+UTR) showed the same skew (Table 3; Table S23). *TSOL16A* carried 2 and 183 fragments on its 3'-UTR intron versus 1 and 0 on coding introns (Fig 7A; Fig S20; Table 3). *Tso31* had 0 spliced fragments across all 35 splice-evidence BAMs (Table 3). Genome-wide, 18 genes were calibrated egg-specific, including 8 predicted secreted or predicted GPI-anchored and 5 OAF (Table S23).

## Stage of transcription in other taeniids

In *T. multiceps* hatched oncospheres, oncosphere enrichment was led by named types (12/14) over divergent paralogues (27/50; Fig 8; Fig S24; Table S25).

---

# Supplementary Discussion Notes and Background

This section provides additional quantitative context and literature background supporting the Introduction and Discussion.

## Supplementary Discussion Notes

### Copy Number, Repeat Structure, and Genome Collapse

- In raw reads, *TSOL18* sits inside a 5,363-bp head-to-tail repeated unit conserved in *Taenia multiceps*.
- Our genome-size estimates—245–253 Mb from the 21-mer spectrum of the complete Peruvian run beside 190–236 Mb from read depth across five libraries and 122.4 Mb assembled—approach earlier cytometric and clone-based estimates [26].
- Yet short-read drafts compress OAF loci disproportionately: sequence dosage across 88 OAF loci reaches 2.8–3.7× their assembled span, exceeding other large orthogroups and non-family genes.
- In *T. multiceps*, short-read 25-mers agree with long-read depth and PacBio molecules carrying up to 6 consecutive head-to-tail units.
- First, reads do not support the second inverted arm of the assembly's 9.7 (two arms) array units.
- Second, cross-species checks rest on limited runs (*T. saginata*, 2 short-read runs; *Taenia asiatica*, 2 short-read runs; *T. multiceps*, 1 short-read run and 3 PacBio runs of the assembled isolate).

### Paralogous and Inter-Genotype Sequence Variation

- Crucially, reads of the sequenced *T. saginata* isolate carry only one published *TSA18* form [7] (form-B fragment-site fraction 0.008; form-B 25-mers 0.0 [0.0–0.0] copies).
- Consistent with self-fertilisation [25,56], single-copy heterozygosity is near zero and homozygous divergence between Mexican and Peruvian genotypes is low (4 family differences, 0 coding—the number expected by chance, adding no power to prior surveys [7,57]).

### Family Distribution, Boundary, and Synteny

- OAF occurs in every taeniid gene set examined and was not detected in 12 non-taeniid species.
- Non-detection of OAF in 12 non-taeniid species—after removing contaminant *T. multiceps* contigs from *Dipylidium caninum*—also requires calibrated interpretation (Fig 5).
- At the family's evolutionary rate, predicted recall falls to 5% (95% bootstrap interval 1–16%) at the Taeniidae–Hymenolepididae split (0.4–29% across pair-rate quartiles).
- Synteny constrains this locally: 2 synteny groups (SG023 and SG129) share OAF loci between *Taenia* and *Echinococcus*, and bracketed *Hymenolepis microstoma* intervals carry no OAF or FnIII-like candidate, though dispersed homologues remain possible.
- Across the 28–32-bit boundary band, sequence clustering—not biology—separates the oncA-like FnIII group from the OAF, because *Hydatigera taeniaeformis* oncA is itself an oncosphere antigen [13].
- Even so, ESMFold places oncA-like units no closer to OAF than to generic FnIII, while the 6 *Mesocestoides corti* units remain undecided by sequence and by predicted structure.

### Gene Models, Stage Transcription, and Genome-Wide Context

- Finally, spliced RNA-seq reads validate a curated 130-aa *TSOL18* gene model and reveal egg splicing across several OAF genes alongside cysticercus transcription of others (Fig 6; Fig 7).
- The 42 annotated OAF gene models represent 41–42 distinct genes—a lower bound on copies—and include split-gene fragments across contigs.
- Only L060 (TsM_000334200) documents a single-domain transcript with a predicted signal-peptide exon.
- Spliced reads further validate the curated 130-aa *TSOL18* model over the wrong WBPS19 and fused GenBank annotations.
- The gDNA-dominated stool-egg libraries [59] cannot exclude expression below 53–110 TPM or test single-exon genes.
- Even so, spliced reads confirm *TSOL18* egg transcription [18] among 5/41 strong-class distinct OAF genes (4/41 coding-only) and place *TSOL16A* in the replicated class mainly via its 3'-UTR intron.
- Outside eggs, spliced cysticercus transcription of 14 OAF genes and 5 gene-less loci extends the non-oncosphere precedent of *T. ovis* *ToW3S* [53], while the discrepancy between cysticercus RNA-seq and EST library SAMN00168559 [38] stays unresolved.
- The permissive adhesion-domain repertoire is not expanded in Taeniidae (log2 ratio 0.14).
- C-type lectin genes are few in cestodes and trematodes (2–9) relative to a monogenean, a planarian, and lophotrochozoans, although parasite lectin counts are a weak proxy for lectin-mediated host interactions.
- No *T. solium* adhesion-domain gene shares high full-length identity with a host protein (0 of 356), while noting that FnIII domains occur in host proteins.
- Second, annotation and evolutionary analyses face intrinsic limits: 11 OAF models rest on homology only, L084 boundaries stay undecided, topology calls are purely computational (DeepSig, TMbed, PredGPI), and collapsed consensuses prevent selection analysis.

## Supplementary Background Details

- Protective antibodies against TSOL18 act mainly against conformational epitopes [103]. Related antigens gave mixed experimental protection: TSOL45-1A protected in one early trial but not significantly in two others [3,5], and neither TSOL45-1B nor Tso31 protected significantly [5,16].
- The *Tso31* nested-PCR assay also amplifies *Taenia multiceps*, and PCR surveys monitor *Tso31* sequence variation alongside *TSOL18* and *TSA18* [58].
- Additional named taeniid members of the FnIII-like oncosphere-antigen family (OAF) include *Taenia ovis* To18 and To16 [69], *Taenia saginata* TSA-9 and TSA-18 [70], and *Taenia multiceps* Tm16 and Tm18 [71]. Earlier cloning also showed modular exons, alternative splicing, and multi-gene families in *To45W* [53] and *T. saginata* 45W-type genes [10].
- Non-oncosphere transcripts of family members occur in cysticerci, including *T. ovis* *ToW3S* [53], and abundant *TSOL18*, *Tso31d*, and *Tsol15* expressed sequence tags (ESTs) were reported from *T. solium* muscle cysticerci [38].
- Draft genomes of *T. saginata* and *Taenia asiatica* also advanced taeniid genomics [55], and prior comparative surveys noted antigen B, EG95/45W, GP50, tetraspanin, and 8-kDa gene expansions [24,54,55] without pairing uniform OAF classification with read-based copy numbers and spliced-read gene-model curation.

---

# Additional References Cited in Supplementary Information Only

*(Citations numbered 1–62 correspond to the References section of the main manuscript.)*

63. Astashyn A, Tvedte ES, Sweeney D, Sapojnikov V, Bouk N, Joukov V, et al. Rapid and sensitive detection of genome contamination at scale with FCS-GX. Genome Biol. 2024;25(1):60. https://doi.org/10.1186/s13059-024-03198-7
64. Huang N, Li H. compleasm: a faster and more accurate reimplementation of BUSCO. Bioinformatics. 2023;39(10):btad595. https://doi.org/10.1093/bioinformatics/btad595
65. Castaneda-Carpio D, Gutierrez-Loli R, Maravi-Jaime J, Del Aguila SW, Villar-Davila V, Moyano LM, et al. Transcriptome of Taenia solium during in vitro cyst activation and initial growth into the tapeworm stage. Sci Data. 2025;12(1):808. https://doi.org/10.1038/s41597-025-05141-2
66. Orrego MA, Szczesniak MW, Vasquez CM, Verastegui MR, Bustos JA, Garcia HH, et al. Transcriptomic analysis of subarachnoid cysts of Taenia solium reveals mechanisms for uncontrolled proliferation and adaptations to the microenvironment. Sci Rep. 2024;14(1):11833. https://doi.org/10.1038/s41598-024-61973-9
67. Wang X, Song W, Ji G, Song Y, Liu X, Luo X, et al. Regulation of DNA methylation on key parasitism genes of Cysticercus cellulosae revealed by integrative epigenomic-transcriptomic analyses. Hereditas. 2021;158(1):28. https://doi.org/10.1186/s41065-021-00195-9
68. Preza M, Calvelo J, Langleib M, Hoffmann F, Castillo E, Koziol U, et al. Stage-specific transcriptomic analysis of the model cestode Hymenolepis microstoma. Genomics. 2021;113(2):620–632. https://doi.org/10.1016/j.ygeno.2021.01.005
69. Harrison GB, Heath DD, Dempster RP, Gauci C, Newton SE, Cameron WG, et al. Identification and cDNA cloning of two novel low molecular weight host-protective antigens from Taenia ovis oncospheres. Int J Parasitol. 1996;26(2):195–204. https://doi.org/10.1016/0020-7519(95)00097-6
70. Lightowlers MW, Rolfe R, Gauci CG. Taenia saginata: vaccination against cysticercosis in cattle with recombinant oncosphere antigens. Exp Parasitol. 1996;84(3):330–8. https://doi.org/10.1006/expr.1996.0121
71. Gauci C, Vural G, Oncel T, Varcasia A, Damian V, Kyngdon CT, et al. Vaccination with recombinant oncosphere antigens reduces the susceptibility of sheep to infection with Taenia multiceps. Int J Parasitol. 2008;38(8-9):1041–50. https://doi.org/10.1016/j.ijpara.2007.11.006
72. Gauci C, Lightowlers MW. Genes encoding homologous antigens in taeniid cestode parasites: Implications for development of recombinant vaccines produced in Escherichia coli. Bioengineered. 2013;4(3):168–71. https://doi.org/10.4161/bioe.22576
73. Benitez L, Garate T, Harrison LJ, Kirkham P, Brookes SM, Parkhouse RM. Cloning and sequencing of the gene encoding the principal 18-kDa secreted antigen of activated oncospheres of Taenia saginata. Mol Biochem Parasitol. 1996;78(1-2):265–8. https://doi.org/10.1016/s0166-6851(96)02610-2
74. Katoh K, Standley DM. MAFFT multiple sequence alignment software version 7: improvements in performance and usability. Mol Biol Evol. 2013;30(4):772–80. https://doi.org/10.1093/molbev/mst010
75. Van Dongen S. Graph Clustering Via a Discrete Uncoupling Process. SIAM J Matrix Anal Appl. 2008;30(1):121–141. https://doi.org/10.1137/040608635
76. Yang Z. PAML 4: phylogenetic analysis by maximum likelihood. Mol Biol Evol. 2007;24(8):1586–91. https://doi.org/10.1093/molbev/msm088
77. Shen W, Sipos B, Zhao L. SeqKit2: A Swiss army knife for sequence and alignment processing. Imeta. 2024;3(3):e191. https://doi.org/10.1002/imt2.191
78. Kovaka S, Zimin AV, Pertea GM, Razaghi R, Salzberg SL, Pertea M. Transcriptome assembly from long-read RNA-seq alignments with StringTie2. Genome Biol. 2019;20(1):278. https://doi.org/10.1186/s13059-019-1910-1
79. Camacho C, Coulouris G, Avagyan V, Ma N, Papadopoulos J, Bealer K, et al. BLAST+: architecture and applications. BMC Bioinformatics. 2009;10:421. https://doi.org/10.1186/1471-2105-10-421
80. Heger A, Belgard TG, Finkernagel F, Goodstadt L, Goodson M, Marshall J, et al. pysam: htslib interface for Python [software], versions 0.23.3 and 0.24.1. GitHub; 2026 [accessed 2026 Dec 13]. Available from: https://github.com/pysam-developers/pysam
81. Chen S. fastp 1.0: An ultra-fast all-round tool for FASTQ data quality control and preprocessing. Imeta. 2025;4(5):e70078. https://doi.org/10.1002/imt2.70078
82. Nakao M, Sako Y, Ito A. The mitochondrial genome of the tapeworm Taenia solium: a finding of the abbreviated stop codon U [NCBI RefSeq mitochondrial genome accession NC_004022.1]. J Parasitol. 2003;89(3):633–5. https://doi.org/10.1645/0022-3395(2003)089[0633:TMGOTT]2.0.CO;2 [NCBI RefSeq accession NC_004022.1]
83. Yates AD, Austine-Orimoloye O, Azov AG, Barba M, Barnes I, Barrera-Enriquez VP, et al. Ensembl 2026. Nucleic Acids Res. 2026;54(D1):D1053–D1060. https://doi.org/10.1093/nar/gkaf1239
84. Pedersen BS, Quinlan AR. Mosdepth: quick coverage calculation for genomes and exomes. Bioinformatics. 2018;34(5):867–868. https://doi.org/10.1093/bioinformatics/btx699
85. Seabold S, Perktold J. Statsmodels: Econometric and Statistical Modeling with Python. Proceedings of the 9th Python in Science Conference (SciPy 2010). 2010;92–96. https://doi.org/10.25080/majora-92bf1922-011
86. Ranallo-Benavidez TR, Jaron KS, Schatz MC. GenomeScope 2.0 and Smudgeplot for reference-free profiling of polyploid genomes. Nat Commun. 2020;11(1):1432. https://doi.org/10.1038/s41467-020-14998-3
87. Cock PJ, Antao T, Chang JT, Chapman BA, Cox CJ, Dalke A, et al. Biopython: freely available Python tools for computational molecular biology and bioinformatics. Bioinformatics. 2009;25(11):1422–3. https://doi.org/10.1093/bioinformatics/btp163
88. Edgar RC. Muscle5: High-accuracy alignment ensembles enable unbiased assessments of sequence homology and phylogeny. Nat Commun. 2022;13(1):6968. https://doi.org/10.1038/s41467-022-34630-w
89. Gudyś A, Zielezinski A, Notredame C, Deorowicz S. Fast and accurate multiple-protein-sequence alignment at scale with FAMSA2. Nat Biotechnol. 2026 [Epub ahead of print]. https://doi.org/10.1038/s41587-026-03095-3
90. Capella-Gutiérrez S, Silla-Martínez JM, Gabaldón T. trimAl: a tool for automated alignment trimming in large-scale phylogenetic analyses. Bioinformatics. 2009;25(15):1972–3. https://doi.org/10.1093/bioinformatics/btp348
91. van Kempen M, Kim SS, Tumescheit C, Mirdita M, Lee J, Gilchrist CLM, et al. Fast and accurate protein structure search with Foldseek. Nat Biotechnol. 2024;42(2):243–246. https://doi.org/10.1038/s41587-023-01773-0
92. Soneson C, Love MI, Robinson MD. Differential analyses for RNA-seq: transcript-level estimates improve gene-level inferences. F1000Res. 2015;4:1521. https://doi.org/10.12688/f1000research.7563.2
93. R Core Team. R: A Language and Environment for Statistical Computing [software], version 4.3.3. Vienna (Austria): R Foundation for Statistical Computing; 2024. Available from: https://www.R-project.org/
94. Stephens M. False discovery rates: a new deal. Biostatistics. 2017;18(2):275–294. https://doi.org/10.1093/biostatistics/kxw041
95. Liao Y, Smyth GK, Shi W. featureCounts: an efficient general purpose program for assigning sequence reads to genomic features. Bioinformatics. 2014;30(7):923–30. https://doi.org/10.1093/bioinformatics/btt656
96. Larralde M, Zeller G. PyHMMER: a Python library binding to HMMER for efficient sequence analysis. Bioinformatics. 2023;39(5):btad214. https://doi.org/10.1093/bioinformatics/btad214
97. Savojardo C, Martelli PL, Fariselli P, Casadio R. DeepSig: deep learning improves signal peptide detection in proteins. Bioinformatics. 2018;34(10):1690–1696. https://doi.org/10.1093/bioinformatics/btx818
98. Pierleoni A, Martelli PL, Casadio R. PredGPI: a GPI-anchor predictor. BMC Bioinformatics. 2008;9:392. https://doi.org/10.1186/1471-2105-9-392
99. Bernhofer M, Rost B. TMbed: transmembrane proteins predicted through language model embeddings. BMC Bioinformatics. 2022;23(1):326. https://doi.org/10.1186/s12859-022-04873-x
100. Buchfink B, Reuter K, Drost HG. Sensitive protein alignments at tree-of-life scale using DIAMOND. Nat Methods. 2021;18(4):366–368. https://doi.org/10.1038/s41592-021-01101-x
101. Price MN, Dehal PS, Arkin AP. FastTree 2--approximately maximum-likelihood trees for large alignments. PLoS One. 2010;5(3):e9490. https://doi.org/10.1371/journal.pone.0009490
102. Mendes FK, Vanderpool D, Fulton B, Hahn MW. CAFE 5 models variation in evolutionary rates among gene families. Bioinformatics. 2021;36(22-23):5516–5518. https://doi.org/10.1093/bioinformatics/btaa1022
103. Assana E, Gauci CG, Kyngdon CT, Zoli AP, Dorny P, Geerts S, et al. Antibody responses to the host-protective Taenia solium oncosphere protein TSOL18 in pigs are directed against conformational epitopes. Parasite Immunol. 2010;32(6):399–405. https://doi.org/10.1111/j.1365-3024.2009.01197.x

---

# Graphical Abstract and Supplementary Figure Legends

**Graphical abstract. Collapsed *TSOL18* copies in *Taenia solium* reads.**

Left, generic case: near-identical copies assemble as one locus; reads show extra depth, a minority variant and reads joined head to tail. Right, read depth along the *TSOL18* contig (200-bp windows) in one Peruvian genotype 1 library, relative to single-copy depth (dashed line), with the joint estimate from read depth and the Y69 read fraction across five libraries (4–5 complete units per haploid genome; 4.3, 3.6–5.2) and the mapping-free 25-mer estimate on the three Illumina libraries (5–7; 4–7 without the GC-biased GA IIx library).

**Fig S1. Contigs carrying *TSOL16*, *Tso31* and the *TSO45* genes in the four *Taenia solium* assemblies.**

(A, B) The contig carrying *TSOL16* (A) and the contig carrying *Tso31* and the *TSO45* genes (B), one row per assembly, each turned so that the named gene is forward and starts at 0; contig length at the right. Family loci are drawn as spans, because three of the assemblies carry no gene models; loci in one column share an orthogroup. Teal, 45W/Tso31 type, the two told apart by the names above the WBPS19 row; hatched, not a canonical small antigen. Each gene lies on one contig per assembly: these are assembled loci, not copy numbers (copies per haploid genome: Fig 4A).

WBPS19, WormBase ParaSite release 19 assembly; GCA, GenBank assembly accession.

**Fig S2. Read depth along the *TSOL16* contig and the contig of *Tso31* and the *TSO45* genes.**

(A, B) contig_02541, carrying *TSOL16A* (A), and contig_00794, carrying *Tso31*, the *Tso31*-like locus and two *TSO45*-type loci (B). Read depth per window (200 bp for Illumina, 500 bp for 454 libraries) relative to each library's single-copy depth (dashed line at 1) in the five *Taenia solium* libraries usable for depth, drawn as in Fig 2B; GC row, window GC with the genome mean dotted; genes as exon–intron glyphs of the selected gene models. Grey band in B, the stretch without reads in both Peruvian genotype 1 libraries: the *Tso31*-like locus is deleted in that genotype. Copies per haploid genome: Fig 4A.

**Fig S3. GC response of the *Taenia solium* libraries and agreement between two libraries of one DNA.**

(A) Read depth relative to single-copy depth fitted against the GC content of genome-wide 1-kb windows, one line per library usable for depth, over each library's fitted GC range; colour as the library marks (black, 454; olive, GA IIx; plum, HiSeq), dashed, the 454 GS20 and HiSeq mate-pair libraries.

(B) Depth of the GA IIx library divided by that of the Peruvian genotype 1 paired-end library, each relative to its own single-copy depth before GC correction, in the 500-bp windows of the *TSOL18* locus (10 unit and 25 flank windows; Fig 2B); dashed line, equal depth.

(C) The two Peruvian genotype 1 libraries (one DNA): log2 ratio of GC-corrected mate-pair to paired-end depth by depth class (mean of the two libraries, in single-copy depths) for 1-kb windows, gene coding sequences of at least 300 bp and coding sequences of family loci; n, items per class; too few, class not summarised. Medians lie within 0.27 log2 units of equal depth.

**Fig S4. *Taenia multiceps* long reads over the 18K array, and a predicted digest of the unit.**

(A) Segments of PacBio reads of the sequenced *T. multiceps* sample: the 30 reads with the longest runs of units, then one read per class of array end (25 reads). Each read is turned so that most of its units point right; J segments are typed by sequence as in Fig 3E. Single molecules carry up to six consecutive head-to-tail units. Reads placed on the assembled second arm are not support for it: its units are near-identical to those of the first arm, and reads carry only one form of the J sequence that tells the arms apart (Fig 3C).

(B) Predicted fragments of the *Taenia solium* unit for 40 six-base cutters, by the share of the *TSOL18* coding sequence on each fragment; the 15 enzymes without a site leave all units joined head to tail in one fragment. An enzyme cutting once gives one unit-length fragment from every unit, so a genomic Southern blot with one band is compatible with several copies. A prediction from the sequence, not a measurement.

**Fig S5. Copy number of the named and OAF-only family loci of *Taenia solium*.**

One row per locus (88: 10 named loci, 78 other loci with units of the FnIII-like oncosphere-antigen family (OAF) only), measured on the coding sequence of the locus. Grey bar, read depth relative to single-copy depth, range of the four interpretable libraries other than GA IIx; tick, their median (rows ordered by it); diamond, GA IIx, shown as that library only. Open bar, 25-mers, range of the two Peruvian genotype 1 libraries, drawn at least 1 mm wide; GA IIx 25-mers fail the GC check and are not drawn. Shaded rows, libraries discordant beyond the technical interval. 0 after the axis break, no read or no 25-mer. Row labels: gene name, WormBase ParaSite gene model, or contig (or scaffold) and start position (bp); first and second locus, two loci of one gene model in contig order; mixed gene, a gene with OAF and oncA-like units. Values per library: Table S5.

**Fig S6. Copy number of the oncA-like loci of *Taenia solium*.**

One row per locus of the oncA-like FnIII group (38), measured on the coding sequence of the locus and drawn as in Fig S5: depth range and median of the four interpretable libraries other than GA IIx, the GA IIx value apart, and the 25-mer range of the two Peruvian genotype 1 libraries (open bar, at least 1 mm wide); copies per haploid genome on a log axis with 0 after the break. Row labels: WormBase ParaSite gene model, or contig (or scaffold) and start position (bp); mixed gene, a gene with units of the FnIII-like oncosphere-antigen family and oncA-like units. Values per library: Table S5.

**Fig S7. Sequence dosage of the family loci and of other genes of *Taenia solium*.**

Cumulative fraction of coding-sequence depth relative to single-copy depth (median of the three Illumina libraries): other annotated gene models (family excluded), gene models of orthogroups with at least ten *T. solium* members (large orthogroups), and the loci of the FnIII-like oncosphere-antigen family (OAF-only) and of the oncA-like FnIII group; circles, the five loci in genes with both kinds of unit, placed on the OAF curve. Printed share, at or above the collapse threshold (1.5 times single-copy depth) by the median; 1.7–13% of each set lie beyond 10. Library by library the shares are 48.9–59.1% of OAF-only loci in the four interpretable libraries other than GA IIx (GA IIx 67.0%), 37.5–45.5% of genes of large orthogroups (GA IIx 46.2%) and 10.6–12.2% of other genes (GA IIx 13.3%; Table 2). Of the 88 OAF-only loci, 42 lie in an annotated gene model (41 gene models, 38 of them OAF gene models of Fig 5A) and 46 do not; 17 are open-reading-frame fragments. Of the 38 oncA-like loci, 18 lie in a gene model.

**Fig S8. Collapsed sequence in the *Taenia solium* assembly and the size of the genome.**

(A) Read depth of genome-wide 1-kb windows relative to single-copy depth, one row per interpretable library; last bar, windows at 5 times or more. Printed, the share of the assembly at or above the collapse threshold: 15.0–16.4% in the four interpretable libraries other than GA IIx, 17.2% in GA IIx.

(B) 21-mer spectra, multiplicity scaled to each library's single-copy peak; dashed lines at multiplicities 1, 2, 4 and 5. Only the complete Peruvian genotype 1 paired-end run gives a usable fit. Genome size, side by side: 245–253 Mb by the 21-mer spectrum of that run (GenomeScope2 247–249 Mb), 190–236 Mb by read depth (range of the four interpretable libraries other than GA IIx; GA IIx apart) and 122.4 Mb assembled; no single size is taken as true.

(C) Collapsed sequence by exclusive annotation class (size in brackets): share of all collapsed sequence (left) and share of the class that is collapsed (right). TE-domain genes, genes with a transposable-element domain; OAF, FnIII-like oncosphere-antigen family. Values: Table 2.

**Fig S9. Shared genotypes and the published TSO45-type differences on the reads of nine *Taenia solium* libraries.**

(A) Percentage of reads with the non-WBPS19 base, pooled over the sites where the genotype of the row is homozygous for a non-WBPS19 base (sites defined by the three Illumina libraries); the Zambian libraries are not in this analysis.

(B) Published sequence differences at the three TSO45-type loci, one row per site (insertions, deletions and non-coding sites named by position), on reads counted at base quality ≥ 20 with duplicates excluded; colour, percentage of reads with the published base where at least 20 reads cover the site. In the three *T. solium* genotypes where they are seen, the read-supported differences are paralogous sequence variants on a minority of reads. The TSO45-3A/5A-type copy (bracketed sites) is on 14–44% of reads in four libraries and on 7/129, 3/120 and 0/100 reads of Mexican genotype A: the copy may be missing from, or not represented in, that genotype. The same count on the two published TSA18 forms of *Taenia saginata* found one form only (Table S6). Genotypes: Table S7.

WBPS19, WormBase ParaSite release 19 assembly.

**Fig S10. Read-based copy number in three other *Taenia* species: the 18K unit and every family locus.**

(A) Copies of the 18K unit (all unit-like copies) per haploid genome, one row per short-read run, by 25-mers (open) and by read mapping (filled); 25-mer intervals scaled from the spread of single-copy genes of the run; band, single-copy null of the run (2.5–97.5% of single-copy genes). *Taenia solium*, the joint estimate with its 95% interval, for comparison. *Taenia multiceps* array units: ranges over the long-read and the short-read 25-mer definitions. The assembly's ten units in two arms are not supported by reads; *Taenia saginata* and *Taenia asiatica* rest on two libraries each, *T. multiceps* on one short-read run and three long-read runs.

(B) Read copies per assembled copy (a ratio, not copies per genome) of every assembled locus of the FnIII-like oncosphere-antigen family (OAF) and the oncA-like FnIII group, by 25-mers over the locus span, per named type or unit (d1, d2: first and second unit of a two-unit protein) and class. The twelve 18K loci of *T. multiceps* at 0.79 each sum to 9.5. Species are not ranked. Values: Table S4.

IQR, inter-quartile range.

**Fig S11. The edge of the oncosphere-antigen family as a band of join levels.**

(A) Units in the single-linkage component that holds the 16 prototype units of the named types of the FnIII-like oncosphere-antigen family (OAF), against the linkage threshold, read at every join level of one table; the bridging unit is the one *Hydatigera taeniaeformis* unit through which the first outside unit joins. The oncA-like FnIII group is shown on the 5-bit grid of the unit clustering. Numbered ticks, the join levels of the first outside units, as keyed.

(B) Join level of the first outside unit after successive removal of the unit through which it joins.

(C) Join levels between the named types (d1, d2: first and second unit of a two-unit protein) and towards the oncA-like group and generic FnIII units; the 16K type joins the whole named cluster at one level and is drawn at the top. Details: Table S10.

**Fig S12. Gene models called by the family rule over its score floor and margin.**

Annotated gene models called members of the FnIII-like oncosphere-antigen family (OAF) in each of 19 gene sets, in the species order of all figures, against the score floor of the rule; marks and bands as keyed. Every count axis starts at 0. Counts in *Taenia* barely move with floor and margin; those of *Hydatigera taeniaeformis* and *Echinococcus granulosus* fall with the floor. Details: Table S10.

WBPS19, WormBase ParaSite release 19; GCA, GenBank assembly.

**Fig S13. Embedding of all FnIII-like units.**

Two-dimensional t-SNE of the FnIII-like units of the family search, one point per unit, by class as keyed: units of the FnIII-like oncosphere-antigen family (OAF; 751), the oncA-like FnIII group (504), generic FnIII units (4,534) and unassigned units; large ringed points, prototype units of the named types; diamond, the six *Mesocestoides corti* units undecided by sequence and by predicted structure, which share one position. Distances in a t-SNE embedding are not quantitative: an illustration only; the edge of the family is shown in Fig S11.

t-SNE, t-distributed stochastic neighbour embedding.

**Fig S14. Predicted structure of the *Mesocestoides corti* units and of the oncA-like units.**

(A) Difference between the TM-scores of each predicted unit model against reference models of the FnIII-like oncosphere-antigen family (OAF) and against generic FnIII reference models (mean of the five highest of each), confident models only; dashed lines, thresholds fixed before prediction; between them, undecided. OAF units held out, or with their own named type left out; generic FnIII units held out, by origin. All five confident *Mesocestoides corti* models lie in the undecided band.

(B) The two similarities behind A.

(C) Mean pLDDT over the unit per set; dashed line, confidence threshold; k/n, confident models of all models; context units, generic FnIII units of the species examined. Details: Table S13.

pLDDT, predicted local distance difference score; TM-score, template-modelling score; IQR, inter-quartile range.

**Fig S15. Stable groups of FnIII-like units in the unit tree.**

The 72 stable groups of the unit tree, one row each, by rule-based named type (colour strip; genus rule), then the unnamed units of the FnIII-like oncosphere-antigen family (OAF), the oncA-like FnIII group and the generic FnIII context; units outside every stable group as one row per type (single units). A bipartition is stable when it is recovered in each of the 7 alignment and tree runs with SH-aLRT ≥ 80 and UFBoot ≥ 95; a stable group is a stable bipartition inside no larger one. No split above the groups is stable, so their order is not a relationship. n, units (tips of the tree). Published names: proteins whose units are in the row; d1, d2, first and second unit of a two-unit protein. The 18K-type units form no stable group: their row gives the runs in which they are recovered together. The tree with branch lengths and support values: Table S14.

SH-aLRT, Shimodaira–Hasegawa-like approximate likelihood-ratio support; UFBoot, ultrafast bootstrap support.

**Fig S16. Recall of the family rule on held-out and on simulated diverged units.**

(A) Held-out units recovered by the rule of the FnIII-like oncosphere-antigen family (OAF) when one named type or one genus is left out of the reference (Wilson 95% intervals), and the oncA-like FnIII group left out as a control (units called OAF, with the exact one-sided 95% upper bound). The 45W/Tso31 type was held out as one set; d1, d2, first and second unit of a two-unit protein.

(B) Expected divergence of an orthologue at the two splits under each rate basis (median rate; bar, inter-quartile range of the pair rates, not a confidence interval) and the recall predicted there (95% species-pair bootstrap interval); n, species pairs. Shaded, divergence beyond the simulated range.

(C) Recall of simulated diverged copies per named type, pooled, and of two controls (oncA-like units called oncA-like; human generic FnIII units), with Clopper–Pearson 95% intervals; lines and band as in Fig 5B. Details: Table S15.

**Fig S17. Gene order around the named arrays of the family in taeniid assemblies.**

(A–C) The three arrays with positional evidence in two genera, each named by its array and by the *Taenia multiceps* linkage group holding the reference array. Rows: assemblies with positional evidence (*Taenia solium* by its assembly), the anchor interval of an *Echinococcus* species without an array, and the *Hymenolepis microstoma* interval bracketed by the same anchor genes, which holds no family candidate. Each panel has its own scale bar.

(D) The other named arrays, without positional evidence in a second genus, on one scale; the types of the loci of each row at its right.

Loci of the FnIII-like oncosphere-antigen family (OAF) are boxes in the colour of their rule-based named type. Right column: evidence class of the row (reference; strong; interval, anchor interval without an array; projection only, no positional evidence) with the number of anchor genes shared with the reference array. The array in C holds one 18K-type locus among unnamed loci; it has no counterpart at this position in *Echinococcus*. Rows left out, contigs and coordinates: Table S16.

**Fig S18. The oncosphere-antigen family among orthogroups found only in taeniid gene sets.**

(A–C) Units of a family-agnostic screen in the class "multi-copy, found only in taeniid gene sets", at three levels of grouping: orthogroups of all species (A), linked orthogroups under strict linkage (B) and hierarchical orthogroups at the Taeniidae node (C). Rows: the units ranked 1 to 15 in the class by their gene models in the seven taeniid gene sets (log axis; tied units share a rank); OAF orthogroup, the unit made mostly of gene models of the FnIII-like oncosphere-antigen family (OAF). Below: the further units made mostly of OAF or of oncA-like gene models, and the inter-quartile range and median of all units of the class (n, units). Marks as keyed; the open marker of the OAF unit in B is set by the strict filter only. At the level of A, the orthogroup holding most OAF gene models is in another class of the screen. Identifiers, ranks under every filter and ordering: Table S17, Table S18.

**Fig S19. Adhesion-domain families and host-interface comparator families per gene set.**

Rows, families; columns, the 15 gene sets in the species order of all figures (*Taenia solium*: WBPS19 gene set and GenBank annotation); strip under the names, species groups as keyed. Adhesion-domain and host-interface families: colour and numeral give gene models with the family per 10,000 annotated gene models (whole numbers, <1 below 0.5; one logarithmic scale); a gene model is counted in every family it carries. FnIII-domain proteins are also given without the gene models carrying units of the FnIII-like oncosphere-antigen family (OAF). OAF and oncA-like FnIII group: counts of annotated gene models, uncoloured, as in Fig 5A; the two rows overlap by the mixed models and are not added. 0, not detected; hatched, not assessed (selectins: no signature of the member databases run; CAM proteins and other lectins: name route only). Bottom row, complete BUSCO genes (%). Counts follow assembly and annotation; no comparison between gene sets is made. Definitions and counts: Table S19, Table S20.

BUSCO, benchmarking universal single-copy orthologues; GPCR, G-protein-coupled receptor; WBPS19, WormBase ParaSite release 19.

**Fig S20. Spliced-read support of the other family gene models of *Taenia solium* with covered exons.**

Gene structures of *TSOL16A* (16K type), the 45W-type model TsM_000794200 and the unnamed model TsM_001033600 of the FnIII-like oncosphere-antigen family, drawn as in Fig 6A: the selected model filled in the colour of its type, the other model open; arcs, unique spliced fragments per stage group; a dashed bracket with 0, a junction of the selected model without a spliced fragment in that row (a measured zero); a small count beside an arc belongs to the small arc its leader points to. *TSOL16A* carries spliced fragments in eggs on a 3′-UTR intron downstream of its stop codon. TsM_001033600 ends at the contig end and continues on another assembly. Mixed-architecture models: Table S22.

UTR, untranslated region; WBPS19, WormBase ParaSite release 19.

**Fig S21. Calibration of the egg RNA evidence scale of *Taenia solium*.**

(A) Unique exon fragments per WBPS19 gene in the two stool-derived egg libraries; hexagons, genes outside the two replicated spliced classes; points, the two replicated spliced classes as keyed. Dashed lines, the 99th percentile of the intergenic null of each library (exon-length class 500–999 nt); 0 after the axis break.

(B) Share of multi-exon genes re-detected (at least one unique spliced fragment) when a cysticercus library (not cultured) is thinned to egg depth, per TPM bin, under two definitions of egg mRNA depth (upper bound; matched by spliced fragments). Band, the TPM at which one spliced fragment is expected with probability 0.95 for exons of 500–1,000 nt in either egg library (Poisson).

(C) Genes with at least k unique spliced fragments in both egg libraries, observed and expected if the two libraries were independent; dashed line, the chosen k. Values: Table S23.

TPM, transcripts per million; WBPS19, WormBase ParaSite release 19.

**Fig S22. Structure of the *Taenia solium* RNA-seq libraries.**

(A–C) First two principal components of log2(TPM + 1) of the most variable genes: all 33 runs (A) and the runs of the two studies with several stage groups (B, C); axis titles give the share of variance; circle, egg; square, metacestode. Labels name the study (A) or the stage group and culture condition (B, C) where its runs lie.

(D) Spearman correlation of log2(TPM + 1) between runs, each pair once, rows and columns in the order of the stage groups (brackets; n, runs). The two egg libraries, mostly genomic DNA, stand apart.

PC, principal component; TPM, transcripts per million.

**Fig S23. Transcription of the adhesion-domain families of *Taenia solium* per stage group.**

Rows: the adhesion-domain families of the strict set and the FnIII-like oncosphere-antigen family (OAF), in the order of Fig S19; in brackets, gene models per family and, where some are excluded from A and B, their number (models whose annotated transcript is contradicted by RNA or differs from the selected model, so that TPM is not reliable).

(A) Median over the family's gene models of the mean TPM over the libraries of each cysticercus and cyst stage group (n, libraries, under B; studies bracketed and not compared).

(B) Share of the family's gene models with TPM ≥ 1.

(C) Gene models per egg RNA evidence class (unique spliced fragments in the two egg libraries; TPM is not used for eggs). OAF row: class of the selected model, over its coding and untranslated-region introns (Table S21); other families: on the introns of the WBPS19 annotation, genome-wide scale. Per-gene values: Table S24.

TPM, transcripts per million.

**Fig S24. Per-gene stage profiles of the oncosphere-antigen family gene models in three other taeniids.**

Mean TPM of every gene model of the FnIII-like oncosphere-antigen family (OAF) and of every mixed model (OAF and oncA-like units) per stage library (rows; n, libraries) of *Taenia multiceps* (two rows of blocks), *Echinococcus multilocularis* and *Echinococcus granulosus*; one colour scale for the figure. Columns by rule-based named type (strip and bracket heads; lighter strip, divergent, nearest type; two-colour strip, mixed), then by the stage of their maximum; published protein names where a gene model carries one. ×, a gene model split over several models or carrying frameshifts or stops, whose TPM is not a reliable per-gene value (checked in all three species; flagged models occur in *T. multiceps* only). Single libraries per stage: descriptive only. Sums per type: Fig 8.

TPM, transcripts per million.

**Fig S25. Per-gene stage profiles of the oncA-like FnIII group in three other taeniids.**

Mean TPM of every gene model with units of the oncA-like FnIII group only, per stage library (rows; n, libraries; the two non-activated oncosphere libraries averaged) of *Taenia multiceps* (two rows of blocks), *Echinococcus multilocularis* and *Echinococcus granulosus*; columns ordered by the stage of their maximum; one colour scale for the figure. Hatched, the excluded *E. multilocularis* run (n = 0). Single libraries per stage: descriptive only. Gene models with units of both the oncosphere-antigen family and the oncA-like group: Fig S24.

TPM, transcripts per million.

---

# Supplementary Tables

All available supplementary tables are shipped as standalone files in `supplementary_tables/` (DOCX and, for large tables, XLSX). Table S1 is included as a draft pending accession citations.

| Table | Title / Description | Status | Shipped file(s) (`supplementary_tables/`) |
|:---|:---|:---|:---|
| Table S1 | All data used: accessions, releases, checksums | Draft (accession citations pending) | TableS1_DRAFT.docx, TableS1_DRAFT.xlsx |
| Table S2 | Nomenclature: names, synonyms and accessions of the antigens | FINAL | TableS2.docx |
| Table S3 | Junctions at the TSOL18 locus | FINAL | TableS3.docx, TableS3.xlsx |
| Table S4 | The 18K unit across species; read-based copy number in other *Taenia* | FINAL | TableS4.docx |
| Table S5 | Copy number of every family locus in every library, by depth and by k-mers | FINAL | TableS5.docx, TableS5.xlsx |
| Table S6 | Reads at published variant sites per library; the two TSA18 forms in *T. saginata* reads | FINAL | TableS6.docx, TableS6.xlsx |
| Table S7 | Which libraries share a genotype; variation between the sequenced genotypes | FINAL | TableS7.docx, TableS7.xlsx |
| Table S8 | Frozen family membership: gene models and loci of all gene sets and assemblies | FINAL | TableS8.docx, TableS8.xlsx |
| Table S9 | Family complement per gene set and assembled loci per genome | FINAL | TableS9.docx |
| Table S10 | Boundary of the family: sensitivity band and held-out specificity | FINAL | TableS10.docx |
| Table S11 | Species in which no member was called, with data level and best candidate | FINAL | TableS11.docx |
| Table S12 | Genome-wide translated search: one row per assembly, with its validation | Final | TableS12.docx |
| Table S13 | Predicted-structure test: sets, quality filter, calibration, verdicts | FINAL | TableS13.docx |
| Table S14 | Stable bipartitions of the unit tree by composition | FINAL | TableS14.docx |
| Table S15 | Predicted recall of a diverged homologue under every rate basis | FINAL | TableS15.docx, TableS15.xlsx |
| Table S16 | Synteny groups with positional evidence and the outgroup intervals | FINAL | TableS16.docx, TableS16.xlsx |
| Table S17 | Family-agnostic screen: rank of the family at every level, filter and ordering | FINAL | TableS17.docx, TableS17.xlsx |
| Table S18 | Share of family gene models per species against size-matched orthogroups | FINAL | TableS18.docx |
| Table S19 | Adhesion-domain census: family definitions, counts per gene set, the one comparison | FINAL | TableS19.docx, TableS19.xlsx |
| Table S20 | Host-interface comparator panel | FINAL | TableS20.docx, TableS20.xlsx |
| Table S21 | All family gene models: selected model, evidence, integrity, predictions, stage evidence, copy number | FINAL | TableS21.docx, TableS21.xlsx |
| Table S22 | Spliced-read check of the mixed-architecture gene models | FINAL | TableS22.docx |
| Table S23 | Egg RNA evidence per gene | FINAL | TableS23.docx, TableS23.xlsx |
| Table S24 | Per-gene TPM of the adhesion-domain genes per *T. solium* stage group, with egg evidence class | FINAL | TableS24.docx, TableS24.xlsx |
| Table S25 | Stage calls of family genes in comparator species, with the library design | FINAL | TableS25.docx |
| Table S26 | Every number quoted in the text, with definition and source | FINAL | TableS26.docx, TableS26.xlsx |
| Table S27 | The claims of this study and where their evidence is shown | FINAL | TableS27.docx |
| Table S28 | Differential expression and contrasts; annotation crosswalk; compute resources | FINAL | TableS28.docx, TableS28.xlsx |
