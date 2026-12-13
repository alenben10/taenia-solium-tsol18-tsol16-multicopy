# Methods Declutter Report

Backup of unmodified originals:
- `manuscript/sections_before_declutter/02_methods.md`
- `manuscript/sections_before_declutter/02_methods_supplementary.md`

Edited files:
- `manuscript/sections/02_methods.md` (heading updated to `# Materials and methods` for *Molecular and Biochemical Parasitology*)
- `manuscript/sections/02_methods_supplementary.md` (reorganised 1-to-1 into sections `S1`–`S9`, each starting with a one-sentence statement of purpose)

---

## 1. Word Counts (Before → After)

| File | Metric | Before | After | Change |
|---|---|---:|---:|---:|
| `02_methods.md` | Tag-stripped (`check_wording_and_refs.py`, excl. headings/`[ref:]`/`{key:}`) | 3,707 | **1,418** | −2,289 (−61.7%) |
| `02_methods.md` | Raw (`wc -w`, incl. headings and `[ref:]` tags) | 3,814 | **1,496** | −2,318 (−60.8%) |
| `02_methods_supplementary.md` | Tag-stripped (`check_wording_and_refs.py`) | 5,484 | **6,410** | +926 (+16.9%) |
| `02_methods_supplementary.md` | Raw (`wc -w`) | 5,643 | **6,662** | +1,019 (+18.1%) |

Both word-count metrics for `02_methods.md` (1,418 tag-stripped; 1,496 raw) lie within the target range of **1,100–1,500 words**. In `02_methods.md`, **74/74 sentences (100%)** are ≤25 words (median 19, maximum 25, excluding the trailing section-pointer parenthetical).

---

## 2. Structural Reorganisation (1-to-1 Mirror)

| New Main Subsection (`02_methods.md`) | New Supplementary Section (`02_methods_supplementary.md`) | Previous Sources Merged |
|---|---|---|
| 1. Data sources and material | S1. Data sources and material | Old main §1 + Old Supp S1 |
| 2. Finding and defining the gene family | S2. Finding and defining the gene family | Old main §2 + §3 (genome search) + Old Supp S3 + S4 (genome search) |
| 3. Checking and grading the gene models | S3. Checking and grading the gene models | Old main §6 + Old Supp S6 |
| 4. Counting gene copies from sequencing reads | S4. Counting gene copies from sequencing reads | Old main §7 (mapping, depth, copy number) + Old Supp S7 (bullets 1–5) |
| 5. Telling copy differences from differences between genotypes | S5. Telling copy differences from differences between genotypes | Old main §7 (SNVs, PSVs) + Old Supp S7 (bullet 6) |
| 6. Comparison with other species | S6. Comparison with other species | Old main §3 (synteny) + §4 (phylogeny) + §5 (structure) + §7 (cross-species reads/haplotigs) + §9 (conservation) + Old Supp S4 (synteny/phylogeny) + S5 + S7 (bullet 7) + S9 (conservation) |
| 7. Stage of transcription | S7. Stage of transcription | Old main §8 + Old Supp S8 |
| 8. Context analyses of adhesion domains, orthology, and host-interface families | S8. Context analyses of adhesion domains, orthology, and host-interface families | Old main §9 (census, orthology, host-interface) + §10 (translated search/loci) + Old Supp S9 (bullets 1–4) + S10 |
| 9. Reproducibility, code, and data availability | S9. Reproducibility, code, and data availability | Old main §11 + Old Supp S2 + S11 |

---

## 3. Items Moved from Main Methods to Supplementary Methods (56 Technical Blocks; 39 Exclusive Citation Keys)

Every parameter, version number, threshold, bit score, *k*-mer size, window size, library depth, accession, file path, pipeline stage name, internal identifier, environment name, validation statistic, secondary tool, and citation removed from `02_methods.md` is preserved in its matching section of `02_methods_supplementary.md`:

| # | Item moved out of main Methods | From main subsection (before) | To supplementary section (after) |
|---:|---|---|---|
| 1 | Repository release numbers and dates (WBPS19 / release 19, UniProtKB release 2026_04, 4 November 2026) | Data sources and material | S1 (intro, S1.1) |
| 2 | *T. solium* assembly internal IDs and INSDC accessions (`tsol_wbps`, `PRJNA170813`, `tsol_mex`, `GCA_001870725.1`, `tsol_gb`, `tsol_hua`, `GCA_002082475.1`, `tsol_pun`, `GCA_002221735.1`) | Data sources and material | S1.1 |
| 3 | Contamination-cleaning tool version, flags, and citation (NCBI FCS-GX v0.5.3, `EXCLUDE`/`TRIM`/N-masking, `[ref:ncbi_fcs]`) | Data sources and material | S1.1 |
| 4 | Species-by-species lists of 15 core proteomes, 5 outgroups, and 20 cestode assemblies (including 13 primary + 7 additional split) | Data sources and material | S1.1 |
| 5 | Multi-assembly selection rule (`compleasm` 0.2.10 `[ref:compleasm]`, highest BUSCO completeness, 1-point tie broken by N50) | Data sources and material | S1.1 |
| 6 | *M. lignano* 95%-identity proteome clustering (`MMseqs2` 20.ae60e) and clustered/excluded comparative policy | Data sources and material | S1.1, S8.1 |
| 7 | Outgroup homopolymer filter (>50% homopolymers) | Data sources and material | S1.1 |
| 8 | SRA/ENA archive query date, taxon ID, and total run count (`taxid 6204`, 12 December 2026, 28 genomic runs) | Data sources and material | S1.2 |
| 9 | Library-by-library genomic run accessions, platforms, read lengths, block subsampling, and 454 exclusion (`SRR524725`, `SRR646564`, `SRR650708`, `SRR522869`, `SRR522868`, `SRR644531`, `SRR14668031`, 30M pairs in 20 blocks, ~3.5-kb mate-pair, 21-mer spectrum, uneven 454 depth) | Data sources and material | S1.2 |
| 10 | Detailed BioProject provenance caveats (`PRJNA183343` Huancayo vs Puno, Mexican pooled cysticerci of one pig under `PRJNA170813`, `PRJNA16816` zero runs) | Data sources and material | S1.2 |
| 11 | Cross-species genomic run accessions (`SRR6902695`–`SRR6902697`, Illumina species list) | Data sources and material | S1.2 |
| 12 | *T. solium* RNA-seq BioProject accessions, strandness, replicate/tissue breakdown, and study citations (`PRJNA733169` `[ref:rnaseq_sadlowski2021]`, `PRJNA1218421` `[ref:rnaseq_castaneda2025]`, `PRJNA328007` `[ref:rnaseq_wang2021]`, `PRJNA1108604` `[ref:rnaseq_orrego2024]`, unverified cyst pairing) | Data sources and material | S1.3 |
| 13 | Cross-species RNA-seq BioProject accessions and study citations (`PRJNA307624` `[ref:xspecies_li2021]`, `PRJNA754835` `[ref:korhonen2022_egran]`, `PRJDB3524` `[ref:xspecies_huang2016]`, `PRJNA637398` `[ref:xspecies_preza2021]`) | Data sources and material | S1.3 |
| 14 | Cysticercus-labelled EST BioSample accession (`SAMN00168559`) | Data sources and material | S1.3 |
| 15 | HMMER version and parameters (`HMMER` 3.4 `hmmsearch`, `-Z 250000`, ≥15 bits), Pfam release/clan details (55 Pfam-A 39.0 CL0159 models excluding `Fn3_assoc` and `FP-Ig-like`), `OAF_FN3`, and 7 per-type unit HMMs built with `MAFFT` 7.526 L-INS-i (`[ref:mafft]`) | Definition of the FnIII-like oncosphere-antigen family and oncA-like FnIII group | S2.1 |
| 16 | Unit overlap-merging threshold (>50% shorter interval), minimum length (<40 aa), and `MMseqs2` 20.ae60e sweep parameters (`-s 7.5`, queries ≥20 bits, hits ≥40 bits and ≥40 aa) | Definition of the FnIII-like oncosphere-antigen family and oncA-like FnIII group | S2.1 |
| 17 | All-versus-all `phmmer` parameters (`-Z 250000 -T 10`), anchor details (16 OAF prototypes, `P22080`: `oncA_N`, `oncA_M`, `oncA_C`), minimax join level $L_G$, and exact frozen bit-score floors (32, 54, 40, 25 bits) | Definition of the FnIII-like oncosphere-antigen family and oncA-like FnIII group | S2.1 |
| 18 | Classification margin (>10-bit margin), exclusion of self/identical/same-species references, `unassigned` label, seven mutually exclusive gene class IDs (`OAF_only`, `oncA_like_only`, `OAF_oncA_mixed`, `FnIII_ambiguous`, `generic_FnIII`, `family_associated_noFnIII` ≥18 bits, `none`), and named-type thresholds (≥82 bits, >10-bit margin) | Definition of the FnIII-like oncosphere-antigen family and oncA-like FnIII group | S2.1 |
| 19 | Boundary-sensitivity validation parameters (leave-one-unit-out, six-step bridge removal, fixed-point variants, average/complete linkage, `MCL` 22.282 `[ref:mcl]` $I = 1.4$–$4.0$, floor 25–50 × margin 0–20 grid) | Definition of the FnIII-like oncosphere-antigen family and oncA-like FnIII group | S2.2 |
| 20 | Held-out specificity validation parameters (leave-one-non-cestode-species-out, 200 half-hold-outs, 5 unused outgroups, reversed/shuffled controls, one-sided 95% Clopper–Pearson upper bounds) | Definition of the FnIII-like oncosphere-antigen family and oncA-like FnIII group | S2.2 |
| 21 | Recall-calibration parameters (LOTO/LOGO, LG+G4 simulations in `PAML` 4.10.7 `[ref:paml]`, $t = 0$–$5$, indel rate 0.03, OAF-to-genome rate ratios, 20,000 Monte Carlo draws, 4,000-replicate orthogroup bootstraps) | Definition of the FnIII-like oncosphere-antigen family and oncA-like FnIII group | S2.2 |
| 22 | Genome-level family search tool versions and thresholds (`miniprot` 0.18 `-G 10k`, `esl-translate -W -l 20`, `seqkit` 2.14.0 `[ref:seqkit]` ≤30,000 aa, `OAF_all.hmm` i-E ≤ 1e-3, coverage ≥0.3, ≥30% overlap, ORF-only ≤2 kb, contig-edge ≤100 bp, arrays ≤50 kb) | Genome-level search for family loci and synteny analysis | S2.3 |
| 23 | Synteny anchor parameters (≤2 copies across 9 cestodes in ≥4 species, 10 anchors/flank, `miniprot` 0.18 coverage ≥0.4, identity ≥0.5, ≥3 anchors within 1 Mb, *T. multiceps* 50-kb tolerance, grades `reference`/`strong`/`moderate`/`block_edge_only`) | Genome-level search for family loci and synteny analysis | S6.2 |
| 24 | Outgroup syntenic interval six-frame search parameters (raw GFF3 re-derivation, `hmmsearch -Z 1000000 -E 1000`) | Genome-level search for family loci and synteny analysis | S6.2 |
| 25 | Phylogenetic unit selection and thinning thresholds (coverage ≥0.7, 20 published named units, 60%-thinned oncA-like, 19 generic human FnIII, de-replication ≥98% identity / ≥90% length) | Phylogeny | S6.3 |
| 26 | Multiple-alignment, trimming, and tree-inference versions and settings (`MAFFT` 7.526, `MUSCLE` 5.3 `[ref:muscle5]`, `FAMSA` 2.4.1 `[ref:famsa]`, `trimAl` 1.5.1 `[ref:trimal]` `-gappyout`/`-gt 0.5`, `IQ-TREE` 3.1.4 ModelFinder, 1,000 UFBoot `-bnni`, 1,000 SH-aLRT, seed `20261211`, PMSF `LG+C20+F+G4`, SH-aLRT ≥80 / UFBoot ≥95) | Phylogeny | S6.3 |
| 27 | Pre-written structure protocol file paths and hashes (`workflow/15_structure/DECISION_RULE.md`, `DEVIATIONS.md`) | Structure prediction and structural similarity test | S6.4 |
| 28 | Structure prediction model version, weights, environment versions, and construct rules (`ESMFold` v1, `facebook/esmfold_v1`, 4 recycles, PyTorch 2.15.0+cu132, Transformers 4.57.6, envelope ±10 aa, ≤250 aa, 70%-de-replicated oncA-like, 50:50 split seed `20261212`, pLDDT ≥70, AlphaFold Database v6 median TM-score ≥0.70) | Structure prediction and structural similarity test | S6.4 |
| 29 | Structural preference equation, secondary tool, calibration gates, and thresholds ($\Delta(q) = S_{\text{OAF}}(q) - S_{\text{GEN}}(q)$, top-5 query-normalised `TM-align` 20240303, ≥90% neighbour exclusion, `Foldseek` 11.b853a93 `[ref:foldseek]`, ROC AUC ≥0.90, lower 95% bound ≥0.80 over 2,000 resamples, LOTO AUC ≥0.80, $t_{\text{hi}}$ and $t_{\text{lo}}$) | Structure prediction and structural similarity test | S6.4 |
| 30 | Splice alignment versions, subsampling, and pass-2 settings (`HISAT2` 2.2.3/2.2.1, first 10M pairs, `--max-intronlen 20000`, `--rna-strandness RF`, thread sensitivity on 300,000 pairs, 35 splice-evidence BAMs, symmetric ±5 kb pass 2) | Gene-model curation and evidence grading | S3 |
| 31 | Intron support and contradiction thresholds (≥8 aligned exonic bases/flank, `NH:i:1`, ≥2 unique fragments in ≥1 library or exact EST/cDNA, contradiction ≥max(2, 10×)) | Gene-model curation and evidence grading | S3 |
| 32 | Cross-contig split alignment versions and criteria (`minimap2` 2.31 `-x splice -G 20000`, tails ≥15 nt via `BLASTN` 2.17.0 `[ref:blast]` `blastn-short`, colinearity `-x asm10`, ≥98.5% single-contig or ≥99% colinearity ±150 bp, `pysam` 0.24.1 `[ref:pysam]` non-merging rule) | Gene-model curation and evidence grading | S3 |
| 33 | Six evidence-grade internal IDs (`RNA_supported_complete`, `RNA_supported_partial`, `homology_only`, `contradicted`, `fragment_of_gene_split_across_contigs`, `single_exon_not_assessable`) and Amendment A1 (`NH:i:1`, anchor ≥8 bp) | Gene-model curation and evidence grading | S3 |
| 34 | Read trimming, mapping, duplicate-marking, and host-screen versions/parameters (`fastp` 1.4.0 `[ref:fastp]` ≥36 nt poly-G off, `NC_004022.1` `[ref:tsol_mt]`, `bwa-mem2` 2.2.1 / bioconda 2.3, `samtools` 1.24 `[ref:samtools]`, up to 1M unmapped reads, `minimap2` 2.31 `-x sr`, Ensembl 116 `[ref:ensembl116]`) | Read mapping, depth normalisation, copy-number estimation, and variant analysis | S4 |
| 35 | Depth computation, BUSCO baselines, GC LOWESS, mappability, and matched-null parameters (`mosdepth` 0.3.14 `[ref:mosdepth]` `-F 1796`/`-F 772`, MAPQ ≥0/1/20, `samtools depth`, `metazoa_odb10`/`metazoa_odb12`, 1-kb modes, `statsmodels` 0.15.0 `[ref:statsmodels]` LOWESS `frac=0.3` 3 iterations 1st–99th percentiles, $k = 74, 100$ mappability, masked two-copy spike-in, 300 matched BUSCO units, mid-rank quantiles) | Read mapping, depth normalisation, copy-number estimation, and variant analysis | S4 |
| 36 | Split-read junction thresholds and walker models (soft clips ≥15 nt, ≥4 reads, `blastn-short`, negative-binomial intervals, 25-mer `Jellyfish` 2.3.1 junction counts, walker models $N = 3$–$7$) | Read mapping, depth normalisation, copy-number estimation, and variant analysis | S4 |
| 37 | Joint likelihood mathematical specification ($\log_2$ relative depths, $\tau$ from 1-kb/5-kb windows, 40-node Gauss–Hermite quadrature, beta-binomial $\rho$, negative-binomial junctions, $N \in \{1,\dots,12\}$, 1.92 log-likelihood units, 95% profile-likelihood intervals) | Read mapping, depth normalisation, copy-number estimation, and variant analysis | S4 |
| 38 | Mapping-free *k*-mer sizes, 454 homopolymer exclusion, whole-read spectra tools, and family dosage bootstrap details (canonical 25-mers, 21-mer spectra, `GenomeScope` 2.0.1 `[ref:genomescope2]`, model-free genome size, KAT-style 2-D spectra, BLASTN ≥90% over ≥70 bp clusters, 2,000-draw cluster bootstraps, ≥10-member orthogroups) | Read mapping, depth normalisation, copy-number estimation, and variant analysis | S4 |
| 39 | Genome-wide SNV call-set IDs, tool versions, mask thresholds, and bootstraps (CS1, CS2, `bcftools` 1.24 `-q 20 -Q 20`, 1-kb depth <1.5, 100% 74-mer mappability, $[0.5b, 1.5b]$, QUAL ≥30, minor fraction ≥0.20, 1,000-resample 100-kb block bootstraps, `minimap2 -x asm5`) | Read mapping, depth normalisation, copy-number estimation, and variant analysis | S5 |
| 40 | PSV calling, recounting, and phasing versions and thresholds (`FreeBayes` 1.3.10 `--pooled-continuous -F 0.10 -C 3`, `pysam` 0.24.1, BQ ≥20, phasing ≤700 bp) | Read mapping, depth normalisation, copy-number estimation, and variant analysis | S5 |
| 41 | Cross-species 18-kDa alignment, simulated digest, PacBio, *k*-mer, and haplotig versions/rules (`minimap2 -x asm20`/`-x map-pb`/`-x asm10 -D`, `BLASTN`, `Biopython` 1.88 `Bio.Restriction` `[ref:biopython]`, 40 BUSCO probes, 25-mers, rules Q1–Q4, baited `bwa-mem2`, `compleasm` 0.2.10, `SRR13396652`, rules H1–H4 + post-hoc unique-*k*-mer check) | Read mapping, depth normalisation, copy-number estimation, and variant analysis | S6.1 |
| 42 | RNA-seq trimming, quantification, summary, and host-screen versions/parameters (`fastp` 1.4.0 ≥31 nt, `Salmon` 1.10.3 `-k 31 --validateMappings --gcBias --seqBias`, `tximport` 1.30.0 `[ref:tximport]`, `R` 4.3.3 `[ref:r_base]`, 2M-pair competitive screen, Ensembl 116, host-decoy checks) | Transcriptome quantification and expression analysis | S7 |
| 43 | Egg spliced-read calibration parameters and file paths (`HISAT2` 2.2.1/2.2.3, three 8M-pair cyst controls, 100-nt-trimmed `SRR14668031`, 20 random intergenic models/gene, introns ≤1 kb, ≥2 kb away, seed `20261211`, $S = 1$, $K = 5$, classes `a`/`b1`/`b2`, Poisson power/thinned-cyst calibration, `r2_egg_splice_rule.md`, deviations D1–D5, 2-kb flanking UTRs) | Transcriptome quantification and expression analysis | S7 |
| 44 | Differential-expression versions, thresholds, and gene/contrast counts (`DESeq2` 1.42.0, `ashr` 2.2-63 `[ref:ashr]` seed `20261211`, `lfcThreshold = 1` & `0`, union-BH `padj < 0.05` across 6 contrasts / 9,983 tested genes, 6 evagination phases, all 6 cyst-type pairings) | Transcriptome quantification and expression analysis | S7 |
| 45 | Cross-species RNA-seq subsampling, tools, and descriptive cut-offs (≤30M pairs `Salmon`, first 10M pairs `HISAT2` 2.2.3 + `Subread` 2.1.1 `featureCounts` `[ref:subread]`, ≥1 TPM, ≥2-fold, <1M assigned fragments excluded) | Transcriptome quantification and expression analysis | S7 |
| 46 | Pfam scan versions, counts, and tiers (`pyhmmer` 0.12.3 `[ref:pyhmmer]`, `HMMER` 3.4, Pfam-A 39.0 53,275 HMMs, `--cut_ga`, $Z = \text{domZ} = 53,275$, `i-E ≤ 0.01` tier, 7,889-HMM outgroup subset) | Adhesion-domain census, orthology, host-interface panel, and conservation | S8.1 |
| 47 | Adhesion census table details and verification parameters (`config/adhesion_families.tsv`, 31 rows, 22 route-B Pfam families, `PF20805`/`PF20806` round-1 addition, 3 excluded rows, `InterProScan` 5.78-109.0 / InterPro 109.0, excluded *T. solium* secretome pass, UniProt truth sets, two 500-protein non-candidate draws) | Adhesion-domain census, orthology, host-interface panel, and conservation | S8.1 |
| 48 | Predicted topology tool versions/cut-offs and normalisation denominator definitions (`DeepSig` 1.2.5 `[ref:deepsig]`, `PredGPI` commit `35ac137` ≥0.70 `[ref:predgpi]`, `TMbed` 1.0.2 `[ref:tmbed]`, UniProt `TRANSMEM`, 19-aa Kyte–Doolittle ≥2.2, per 10,000 genes / BUSCO-adjusted / per 1,000 `metazoa_odb12` BUSCOs / per 1,000 LOO flatworm-core HOGs, Dollo/Wagner on 14- and 19-tip trees) | Adhesion-domain census, orthology, host-interface panel, and conservation | S8.1 |
| 49 | Orthology, host-similarity, CAFE, and genome-wide screen versions/parameters (`OrthoFinder` 3.2, `DIAMOND` 2.2.9 `[ref:diamond]`, `FAMSA` 2.4.1, `FastTree` 2.2.0 `[ref:fasttree]`, host-rooted, ≥60% identity over ≥70% bilateral coverage, `CAFE` 5.1.0 `[ref:cafe5]`, review-defined conditional MLE odds ratio and exact 95% CI, size-matched HOGs, `SF_strict`, 30-Pfam TE flags) | Adhesion-domain census, orthology, host-interface panel, and conservation | S8.2 |
| 50 | Host-interface panel config file and Pfam accessions (`config/host_interface_families.tsv`, Pfam-A 39.0 GA thresholds, outgroup calibration for `PF18997` and `PF05596`) | Adhesion-domain census, orthology, host-interface panel, and conservation | S8.2 |
| 51 | *D. caninum* contamination thresholds and *Taenia* pairwise alignment parameters (≥50% length at ≥90% identity, `minimap2` 2.28, `miniprot` 0.18, `Biopython` 1.88 global BLOSUM62, gap penalties −10/−0.5, free end gaps) | Adhesion-domain census, orthology, host-interface panel, and conservation | S6.5 |
| 52 | UniProtKB translated-search library routes, counts, clustering thresholds, pilot rule, and 2024 comparison (Route A 836,859, Route B 22 Pfam signatures / 1,662,737 before `PF20805`/`PF20806`, Route C 37 controls, 318 *T. solium* `self_set`, 90%/70%/50% at 80% coverage, 15,269 protected, `c50` 444,769 reps / 268.9 Mb, 8-hour pilot rule, unpublished 2024 comparison) | Genome-wide translated search and locus calling | S8.3 |
| 53 | Two-pass `MMseqs2`-GPU versions, hardware, flags, cap, and mito filter (`20-ae60e`, CUDA 13, RTX 5090, ORFs ≥30 aa, `ungappedprefilter`, `align -e 1e-3 --comp-bias-corr 1`, $K = 4000$, 25-mer containment against `NC_004022.1`) | Genome-wide translated search and locus calling | S8.3 |
| 54 | Fixed locus-calling rule ID and thresholds (`bits63_43_supportv1_domainfamily_r2`, anchor ≥63 bits / ≥30% / ≥50 aa, member ≥43 bits, max intron 10 kb, ≥20% exon overlap, E ≤ 1e-20, coverage ≥0.30, ≥3 support clusters, `family_locus`, `domain_confirmed_set`, TE/repeat ±2-kb flanks, megablast ≤3 / 95th percentile of 600 genes) | Genome-wide translated search and locus calling | S8.3 |
| 55 | Translated-search validation suite details (28 genes + 1 decoy, WBPS19 Pfam-GA benchmark, 4-way cross-assembly `minimap2` `-x asm10`/`-x asm5` + `miniprot` + 2-kb flanks calibrated on `tsol_wbps` vs `tsol_mex`, 906 reversed/dinucleotide-shuffled contigs of 10.02 Mb with seeds `20261211`/`20261212`, migration to `workflow/04_loci/`) | Genome-wide translated search and locus calling | S8.3 |
| 56 | Freeze paths, dates, scripts, and environment file paths (`config/frozen/`, `freeze2`, 13 December 2026, `workflow/lib/family_membership.py`, `results/integrated/key_numbers.tsv`, `11_lint_summaries.py`, `check_outputs_consistency.py`, `workflow/regenerate_all.sh`, `envs/*.yml`, `envs/*.explicit.txt`, `envs/EXTERNAL_TOOLS.md`) | Reproducibility, code, and data availability | S9.1–S9.3 |
| 57 | 39 secondary tool and data citation keys moved exclusively out of main Methods (`[ref:ncbi_fcs]`, `[ref:compleasm]`, `[ref:rnaseq_sadlowski2021]`, `[ref:rnaseq_castaneda2025]`, `[ref:rnaseq_wang2021]`, `[ref:rnaseq_orrego2024]`, `[ref:xspecies_li2021]`, `[ref:korhonen2022_egran]`, `[ref:xspecies_huang2016]`, `[ref:xspecies_preza2021]`, `[ref:mafft]`, `[ref:mcl]`, `[ref:paml]`, `[ref:seqkit]`, `[ref:muscle5]`, `[ref:famsa]`, `[ref:trimal]`, `[ref:foldseek]`, `[ref:blast]`, `[ref:pysam]`, `[ref:fastp]`, `[ref:tsol_mt]`, `[ref:samtools]`, `[ref:ensembl116]`, `[ref:mosdepth]`, `[ref:statsmodels]`, `[ref:genomescope2]`, `[ref:biopython]`, `[ref:tximport]`, `[ref:r_base]`, `[ref:ashr]`, `[ref:subread]`, `[ref:pyhmmer]`, `[ref:deepsig]`, `[ref:predgpi]`, `[ref:tmbed]`, `[ref:diamond]`, `[ref:fasttree]`, `[ref:cafe5]`) | Across all 11 original main subsections | S1–S8 |

*(Summary: **56 distinct parameter/version/threshold/accession/tool blocks** plus **39 citation keys** moved exclusively out of `02_methods.md` into matching sections of `02_methods_supplementary.md` — 57 table rows / 95 items if counting each moved citation key individually.)*

---

## 4. Preservation Audit: `[ref:]` Keys, `{key:}` Tags, Markers, and Numbers

| Item | Before (`02_methods.md`) | Before (`02_methods_supp.md`) | **Before (Combined)** | After (`02_methods.md`) | After (`02_methods_supp.md`) | **After (Combined)** | Status |
|---|---:|---:|---:|---:|---:|---:|---|
| Unique `[ref:key]` citation keys | 68 | 33 | **80** | 29 | 80 | **80** | **Unchanged** (0 lost, 0 added) |
| Total `[ref:key]` occurrences | 75 | 37 | 112 | 29 | 100 | 129 | All 80 unique keys present in Supp; 29 principal citations also in Main |
| `{key:…}` number tags | 0 | 0 | **0** | 0 | 0 | **0** | **Unchanged** |
| `[CHECK]`/`[PENDING]`/`[OWNER]` markers | 2 | 0 | **2** | 2 | 0 | **2** | **Unchanged** (`[OWNER: repository DOI]`, `[OWNER: deposit DOI]`) |
| Numeric tokens lost across both files | — | — | — | — | — | **0** | **100% preserved** |

Automated wording and citation audit (`manuscript/checks/check_wording_and_refs.py`):
- Forbidden wording hits across `02_methods.md` and `02_methods_supplementary.md`: **0**
- Topology terms lacking `predicted`: **0**
- `Table 1` and `Table S1` citations in `02_methods.md`: **Preserved**

---

## 5. Plain-Language Term Definitions Verified in `02_methods.md`

All required technical terms are defined in plain words at first use:
1. **FnIII unit** (section 2): "a compact fold of roughly 90–100 amino acids"
2. **gene model** (section 3): "predicted exon and intron coordinates on the genome"
3. **spliced read** (section 3): "reads bridging an intron to connect two exons"
4. **read depth** (section 4): "average reads per base"
5. **single-copy baseline** (section 4): "the median depth of conserved single-copy genes"
6. **split-read junction** (section 4): "boundaries where single reads cross between non-adjacent contig positions"
7. ***k*-mer** (section 4): "short DNA words of length *k*"
8. **paralogous sequence variant (PSV)** (section 5): "nucleotide differences between distinct gene copies within one genome"
9. *(Bonus)* **haplotig inflation** (section 6): "separate assembly of allelic haplotypes"; **synteny** (section 6): "conserved gene order"

Fixed terminology verified:
- "FnIII-like oncosphere-antigen family (OAF)" and "oncA-like FnIII group" used consistently.
- Gene names italic (`*TSOL18*`, `*TSOL16*`, `*TSA18*`); protein names roman (`oncA`).
- Never uses "absent" or "absence".

---

## 6. Notes / Anything Unsure About

1. **Renumbering of Supplementary Methods (`S1`–`S11` → `S1`–`S9`)**: A read-only grep across `manuscript/sections/` confirmed that no other main section (`00_titles.md`, `00_abstract.md`, `01_introduction.md`, `03_results.md`, `04_discussion.md`) references `Supplementary Methods Sx`. One internal note file (`manuscript/sections/02_methods_NOTES.md`, line 37) refers to "Supplementary Methods S9" for the Pfam `#=GF NE` fix, which now resides in **S8.1**; per scope rules, `02_methods_NOTES.md` was not edited.
2. **Total vs unique `[ref:]` occurrence counts**: Across the two files combined, the **unique `[ref:]` key count is unchanged (80 → 80)** with zero keys dropped or added. Total occurrences changed from 112 to 129 because all 29 principal tool/source citations retained in `02_methods.md` are also cited in `02_methods_supplementary.md` so the Supplementary Methods is completely self-contained.
3. **Details previously only in `02_methods.md`**: Several small methodological details that had appeared only in the original main Methods (and were not in the original `02_methods_supplementary.md`) were explicitly folded into `02_methods_supplementary.md` so nothing was lost: UniProtKB release date (`4 November 2026`), `compleasm` multi-assembly selection rule, *M. lignano* clustered/excluded policy, lack of public *T. solium* adult/oncosphere RNA-seq, `unassigned` unit label, `9,983 tested genes` in the `DESeq2` contrast union, and "all six possible pairings" for cyst-type sensitivity analyses.
