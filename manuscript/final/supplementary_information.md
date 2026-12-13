# Supplementary Information

**Manuscript title:** Multi-copy *TSOL18* and *TSOL16* genes hidden by collapsed assemblies in the *Taenia solium* oncosphere-antigen family

**Authors:** [OWNER: authors]

---

# Supplementary Methods

## S1. Complete Public Data Inventory and Provenance Caveats

All public datasets were retrieved with recorded URLs, retrieval dates, and cryptographic checksums (`manifests/public_data_accessions.tsv`, `manifests/data_manifest.tsv`, `manifests/rnaseq_samples.tsv`, `manifests/xspecies_samples.tsv`, `manifests/reads_xspecies_runs.tsv`, and `results/read_based/reads_provenance.tsv`).

### S1.1 Genome assemblies and proteomes

* **Four *Taenia solium* nuclear assemblies**:
 * `tsol_wbps`: WormBase ParaSite WBPS19 `PRJNA170813` (Mexico isolate TsM; 11,237 contigs, 122,393,951 bp; primary annotation `tsol_wbps`, 12,467 mRNA transcripts / 12,356 longest stop-free coding proteins) [36,40].
 * `tsol_mex`: INSDC `GCA_001870725.1` (`MEX_genome_complete.1-6-13`, `PRJNA170813`/`SAMN01090682`; 13,131 raw contigs, 12,834 FCS-cleaned contigs, 129,649,264 bp; GenBank annotation `tsol_gb`, 11,854 one-protein-per-gene entries, linked to `tsol_wbps` via a validated coordinate/sequence crosswalk and retained strictly as an annotation-artefact control) [41].
 * `tsol_hua`: INSDC `GCA_002082475.1` (`Taenia_v01`, `PRJNA183343`/`SAMN01840458`; 17,127 raw contigs, 17,126 FCS-cleaned contigs, 114,435,280 bp; unannotated) [41].
 * `tsol_pun`: INSDC `GCA_002221735.1` (`solium_assembly_v2.54`, `PRJNA183343`/`SAMN03144737`; 17,279 raw contigs, 17,275 FCS-cleaned contigs, 116,377,769 bp; unannotated) [41].
 * NCBI Foreign Contamination Screen (FCS-GX v0.5.3, database build 2023-01-24, reports dated 13 May 2024) reports hosted on NCBI FTP alongside `tsol_mex`, `tsol_hua`, and `tsol_pun` were applied via `workflow/01_data/fcs_clean.py` (`EXCLUDE` contigs removed; `TRIM` intervals trimmed at contig ends or N-masked internally) [42].
* **Fifteen core one-protein-per-gene proteomes** (longest clean isoform without internal stop codons, resolved via GFF3 CDS–mRNA–gene hierarchies or UniProt `gene2acc`):
 * *T. solium*: `tsol_wbps` (`PRJNA170813`, 12,356) and `tsol_gb` (`GCA_001870725.1`, 11,854; artefact control only).
 * Six other Taeniidae (WBPS19): *Taenia saginata* (`tsag`, `PRJNA71493`, 13,160), *Taenia asiatica* (`tasi`, `PRJNA299871`, 13,322), *Taenia multiceps* (`tmul`, `PRJNA307624`, 12,502), *Hydatigera taeniaeformis* (`htae`, `PRJEB534`, 11,649), *Echinococcus multilocularis* (`emul`, `PRJEB122`, 10,663), and *Echinococcus granulosus* (`egra`, `PRJNA754835`, 9,985) [36].
 * Five non-taeniid flatworms (WBPS19): *Hymenolepis microstoma* (`hmic`, `PRJEB124`, 10,139), *Mesocestoides corti* (`mcor`, `PRJEB510`, 14,704), *Schistosoma mansoni* (`sman`, `PRJEA36577`, 9,896), *Schmidtea mediterranea* (`smed`, `S2F19H1_PRJNA885486`, 17,294), and *Macrostomum lignano* (`mlig`, `PRJNA371498`, 49,013 raw proteins reduced to 25,598 95%-identity clusters via `MMseqs2` 20.ae60e `easy-cluster --min-seq-id 0.95 -c 0.8 --cov-mode 0` [44]).
 * Two mammalian host controls (UniProtKB 2026_04 [39]): *Homo sapiens* (`hsap`, `UP000005640`, 20,647) and *Sus scrofa* (`sscr`, `UP000008227`, 22,800).
* **Five outgroup gene sets** (evolutionary polarity and held-out specificity; proteins with >50% single-residue homopolymer composition filtered):
 * UniProtKB 2026_04 lophotrochozoans: *Magallana gigas* (`mgig`, `UP000005408`, 30,270), *Lottia gigantea* (`lgig`, `UP000030746`, 23,656), and *Capitella teleta* (`ctel`, `UP000014760`, 31,824).
 * WBPS19 parasitic non-cestode flatworms: *Gyrodactylus salaris* (`gsal`, `PRJNA244375`, 15,411) and *Fasciola hepatica* (`fhep`, `PRJEB58756`, 15,986; chosen over `PRJNA179522`).
* **Cestode assemblies searched at the genome level** (20 total): 13 primary assemblies (four *T. solium*, six other WBPS19 taeniids, *H. microstoma*, *M. corti*, and *Schistocephalus solidus* `PRJEB527`) plus seven additional cestode assemblies: *Taenia crassiceps* (`GCA_023375655.1`/`PRJNA807072`, genome + proteome), *Taenia hydatigena* (`GCA_036345935.2`/`PRJNA671790`, genome), *Taenia pisiformis* (`GCA_023968675.1`/`PRJNA779849`, genome), *Dipylidium caninum* (`GCA_017562135.1`/`PRJNA453897`, genome), *Moniezia expansa* (`GCA_019097775.1`/`PRJNA668441`, genome), *Hymenolepis diminuta* (`GCA_056153285.1`/`PRJNA1257364`, genome + proteome, plus WBPS19 `PRJEB30942` proteome), and *Hymenolepis nana* (WBPS19 `PRJEB508`, genome + proteome) [36,37].

### S1.2 Public genomic sequencing read sets and provenance caveats

* ***Taenia solium* genomic reads** (SRA/ENA query `taxid 6204`, 12 December 2026; 28 genomic runs found, zero long-read runs):
 * Mapped Illumina libraries: `SRR524725` (`PRJNA170813`, Mexico TsM, GA IIx 2×74 bp, full 62.7M pairs); `SRR646564` (`PRJNA183343`, Peru genotype 1, HiSeq 2000 2×104 bp paired-end, 30M pairs drawn in 20 evenly spaced 1.5M-spot blocks for mapping, full untrimmed 128.9M pairs streamed for 21-mer spectrum); `SRR650708` (`PRJNA183343`, Peru genotype 1, HiSeq 2000 ~3.5-kb mate-pair 104+100 bp, 30M pairs in 20×1.5M blocks).
 * Mapped Roche 454 single-end libraries: `SRR522869` (`PRJNA170813`, Mexico TsM Titanium, 6.44M reads); `SRR522868` (`PRJNA170813`, Mexico TsM GS20 ~104 bp, 15.2M reads); `SRR644531` (`PRJNA183343`, Peru genotype 2, GS FLX, 3.44M reads; excluded from five-library interpretable depth summaries).
 * Low-depth Zambian MiSeq library: `SRR14668031` (`PRJNA733169`, 2×251 bp, 2.05M pairs; erroneously deposited under the RNA-seq GEO series; used only for mitochondrial, variant, and egg gDNA-control checks).
 * Excluded genomic runs: two Chinese bisulfite-sequencing runs (`SRR3745302`, `SRR3745303`), one unpaired 74-bp run (`SRR522870`), 18 Sanger Trace Archive runs (`SRR9409873`–`SRR9415793`), and two human cerebrospinal-fluid metagenomes (`SRR36319710`, `SRR36319711`).
 * Provenance caveats: (1) `PRJNA183343` run titles and BioSamples (`SAMN01840458`, `SAMN01840459`) conflict internally and with the published report regarding Huancayo pig cysticerci versus Puno human proglottid origin; runs were therefore grouped strictly by empirical nuclear and mitochondrial identity into Peru genotype 1 (`SRR646564`, `SRR650708`) and Peru genotype 2 (`SRR644531`) and screened for pig/human host DNA. (2) Mexican TsM reads are archived under `PRJNA170813` (not `PRJNA16816` cited in the genome paper, which holds zero runs) and derive from pooled cysticerci of one pig.
* **Cross-species genomic reads** (nine runs, `manifests/reads_xspecies_runs.tsv`):
 * *T. multiceps* (`PRJNA307624`): PacBio Sequel subreads `SRR6902695`, `SRR6902696`, `SRR6902697` and Illumina HiSeq 2500 paired-end `SRR3103080`.
 * *T. saginata* (`PRJNA71493`): Illumina GA II paired-end `SRR2890401`, `SRR2890402`.
 * *T. asiatica* (`PRJNA299871`): Illumina HiSeq 2000 paired-end `SRR2890205`, `SRR2890209`.
 * *T. hydatigena* (`PRJNA671790`): Illumina HiSeq X Ten paired-end `SRR13396652`.

### S1.3 Public RNA-seq, EST, and published cDNA/gene datasets

* ***Taenia solium* RNA-seq** (33 paired-end runs across four BioProjects; verified via SRA ODP MD5s, ENA `read_count`, and 100,000-read mate-by-mate ENA sequence spot-checks):
 * `PRJNA733169`/`GSE175668`: two stool-derived egg libraries (two eggs per library, SMART-Seq2, BGISEQ-500 2×100 bp, unstranded `IU`; `SRR14668031` excluded as gDNA) [45].
 * `PRJNA1218421`/`GSE288552`: 21 cultured cysticercus/evagination libraries (three pools of four cysts × seven conditions, NextSeq 500 2×75 bp, reverse-stranded `ISR`) [46].
 * `PRJNA1108604`/`GSE266860`: nine cyst-type libraries (three vesicular bladder wall, three scolex, three human-derived racemose bladder wall, HiSeq 4000 2×150 bp, unstranded `IU`, HMR rRNA depletion; scolex–bladder-wall pairing unverified) [48].
 * `PRJNA328007`/`GSE84086`: one Chinese cysticercus library (HiSeq 4000 2×125 bp, unstranded `IU`; two bisulfite runs excluded) [47].
* **Cross-species stage RNA-seq** (26 paired-end runs across four BioProjects):
 * *T. multiceps* (`PRJNA307624`, `SRR5032912`–`SRR5032918`): seven libraries (`adult_scolex_neck`, `adult_whole`, `oncosphere` [hatched], `adult_immature_mature_proglottids`, `protoscolex`, `adult_gravid_proglottids`, `cyst_wall`) [49].
 * *E. granulosus* (`PRJNA754835`, `SRR15522578`–`SRR15522579`): two libraries (`oncosphere_activated`, `adult`) [29].
 * *E. multilocularis* (`PRJDB3524`, `DRR030365`–`DRR030369`): five libraries (two `oncosphere_nonactivated`, one `oncosphere_activated`, one `metacestode_4wk_in_vivo`, one `metacestode_cultured`) [50].
 * *H. microstoma* (`PRJNA637398`, `SRR11928941`–`SRR11928952`): 12 libraries (four replicates each of `oncosphere_in_egg`, `cysticercoid`, and `adult`; link to Preza et al. 2021 inferred from institution and experimental design because the BioProject carries no PubMed link) [51].
* **ESTs and published cDNA/gene records**: All *T. solium* ESTs were fetched via NCBI E-utilities (`txid6204[Organism:exp] AND is_est[filter]`, FASTA and GBSeq XML in 500-record batches, verified against UID counts). Library `SAMN00168559` (`GT889435`–`GT894161`, labelled cysticercus) [25] conflicts with cysticercus RNA-seq in oncosphere-antigen content and was tagged with `est_stage_caveat` and used exclusively for splice-structure evidence (never for stage of expression). Published oncosphere-antigen cDNA/gene records [3,7,10–17,19,20,23,102,103] were verified locally against GenBank and UniProt files (`results/integrated/gene_models/nomenclature_synonyms.tsv`).

---

## S2. Workflow Stages, Locked Environments, and Tool Versions

### S2.1 Per-stage execution summary (`workflow/stages.tsv`)

| Stage ID | Conda environment(s) | GPU / Network | Primary entry command |
|---|---|---|---|
| `00_env` | All locked environments | No / Yes | Create environments from `envs/*.explicit.txt` and install binaries per `envs/EXTERNAL_TOOLS.md` |
| `01_data` | `adhesome` | No / Yes | `bash workflow/01_data/run_all.sh` |
| `02_library` | `adhesome` | No / Yes | `bash workflow/02_library/run_all.sh` |
| `03_search` | `adhesome` | Yes / No | `bash workflow/03_search/build_target_db.sh` (`library_c50`, `self_set`) |
| `04_loci` | `adhesome` | No / No | Invoked by `07_run` (`hsp_to_loci.py`, `annotate_loci.py`) |
| `05_domains` | `adhesome` | No / No | `python -I workflow/05_domains/pfam_scan.py --cpus 8 && python -I workflow/05_domains/subga_scan.py --cpus 8` |
| `07_run` | `adhesome` | Yes / No | `bash workflow/07_run/run_all_genomes.sh` |
| `10_antigen_family` | `adhesome`; `adhesome-antigen`; `adhesome-deepsig` | No / Yes | Script sequence in `workflow/10_antigen_family/README.md` |
| `10f_membership_freeze` | `adhesome` | No / No | `python -B workflow/lib/freeze_membership.py --check` |
| `06_expression` | `adhesome-quant` | No / Yes | `bash workflow/06_expression/run_all.sh` (plus steps 20–29c splice evidence) |
| `08b_outgroups` | `adhesome` | No / Yes | `bash workflow/08_adhesome/outgroups/run_all.sh` |
| `08_adhesome` | `adhesome`; `adhesome-ipr`; `adhesome-deepsig`; `adhesome-tmbed` | Yes / No | `bash workflow/08_adhesome/run_all.sh` |
| `09_orthology` | `adhesome`; `adhesome-ortho` | No / No | `bash workflow/09_orthology/run_all.sh` |
| `14_host_interface` | `adhesome` | No / No | `bash workflow/14_host_interface/run_all.sh` |
| `09b_round1_screens` | `adhesome`; `adhesome-antigen` | No / No | `bash workflow/09_orthology/run_round1_screens.sh` |
| `12_reads` | `adhesome-reads` | No / Yes | `bash workflow/12_reads/09_run_core.sh` plus round-2 modules |
| `13_xspecies_expression` | `adhesome-quant` | No / Yes | `bash workflow/13_xspecies_expression/run_all.sh` |
| `15_structure` | `adhesome-structure` | Yes / Yes | `source workflow/15_structure/00_env.sh` then scripts `01`–`08` |
| `03_search_next` | `adhesome` | Yes / No | Per-script drivers (`03_search_next/`) |
| `04_loci_next` | `adhesome` | No / No | `workflow/04_loci_next/rederive_fixed_rule.sh <ds>`, `run_cross_assembly_r2.sh`, `validation/run_benchmarks.sh` |
| `11a_gene_models` | `adhesome`; `adhesome-deepsig`; `adhesome-tmbed` | No / Yes | `bash workflow/11_integration/gene_models/run_all.sh` |
| `17_conservation` | `adhesome` | No / No | `python3 workflow/17_conservation/10_dcaninum_contamination.py` and conservation scripts |
| `11_integration` | `adhesome`; `adhesome-antigen` | No / No | `bash workflow/11_integration/run_all.sh` |
| `18_figures` | `adhesome` | No / No | `bash workflow/18_figures/build_all.sh` |

### S2.2 Locked environments and cross-environment tool-version notes

Nine locked Conda environments (`envs/*.yml`, `envs/*.explicit.txt`) were used: `adhesome` (Python 3.11.18, `mmseqs2` 20.ae60e, `hmmer` 3.4, `pyhmmer` 0.12.3, `diamond` 2.2.9, `orthofinder` 3.2, `blast` 2.17.0, `iqtree` 3.1.4, `mafft` 7.526, `famsa` 2.4.1, `fasttree` 2.2.0, `trimal` 1.5.1 [binary reports `1.5.rev1`], `mcl` 22.282, `miniprot` 0.18, `compleasm` 0.2.10, `seqkit` 2.14.0, `biopython` 1.88, `scipy` 1.17.1, `statsmodels` 0.15.0, `aria2` 1.37.0), `adhesome-quant` (Python 3.11.17, `salmon` 1.10.3, `fastp` 1.4.0, `hisat2` 2.2.3, `samtools` 1.23, `sra-tools` 3.4.1, `minimap2` 2.31, `seqkit` 2.14.0, `subread` 2.1.1, `pysam` 0.23.3, `r-base` 4.3.3, `bioconductor-deseq2` 1.42.0, `bioconductor-tximport` 1.30.0, `r-ashr` 2.2-63), `adhesome-ipr` (Python 3.11.18, OpenJDK 17.0.21.1, Perl 5.44.0), `adhesome-deepsig` (Python 3.8.20, `deepsig` 1.2.5, `tensorflow` 2.2.0, `biopython` 1.83), `adhesome-tmbed` (Python 3.11.18, `tmbed` 1.0.2, `torch` 2.15.0, `transformers` 4.57.6), `adhesome-ortho` (`cafe` 5.1.0), `adhesome-antigen` (Python 3.15.2, `hisat2` 2.2.1, `samtools` 1.21, `minimap2` 2.28, `stringtie` 2.2.3, `emboss` 6.6.0, `paml` 4.10.7, `hhsuite` 3.3.0, `muscle` 5.3, `bedtools` 2.31.1), `adhesome-reads` (Python 3.11.18, `bwa-mem2` package 2.3 / binary 2.2.1, `samtools` 1.24, `mosdepth` 0.3.14, `bcftools` 1.24, `freebayes` 1.3.10, `minimap2` 2.31, `fastp` 1.4.0, `kmer-jellyfish` 2.3.1, `genomescope2` 2.0.1, `pysam` 0.24.1, `biopython` 1.88, `statsmodels` 0.15.0, `sra-tools` 3.4.1), and `adhesome-structure` (`tmalign` 20240303, `foldseek` 11.b853a93, `mmseqs2` 20.ae60e, paired with `adhesome-tmbed` PyTorch 2.15.0+cu132 and `transformers` 4.57.6 for `ESMFold` v1). Top-level `environment.yml`, `requirements.txt`, and `pyproject.toml` are legacy 2024 files and were not used.

Externally pinned tools (`envs/EXTERNAL_TOOLS.md`): `MMseqs2`-GPU (`20-ae60e`, commit `ae60ef69`, CUDA 13, NVIDIA RTX 5090 driver 595.112.07 / CUDA 13.2), `InterProScan` 5.78-109.0 (InterPro 109.0), `PredGPI` (commit `35ac137`), `ESMFold` v1 weights (`facebook/esmfold_v1`, HuggingFace revision `75a3841ee059df2bf4d56688166c8fb459ddd97a`), and `ProtT5-XL-U50` half-precision encoder weights. Note three deliberate cross-environment version distinctions: (i) `bwa-mem2` bioconda package 2.3 installs a binary reporting version 2.2.1 (recorded in BAM `@PG` headers); (ii) `HISAT2` 2.2.1 built the WBPS19 index and full-depth egg/cyst BAMs (`adhesome-antigen`), whereas `HISAT2` 2.2.3 ran the 33-library pass-1/pass-2 splice alignments, the gDNA negative control, and cross-species RNA-seq (`adhesome-quant`); (iii) `MUSCLE` 5.3 (`adhesome-antigen`) was used for unit phylogenetics (not `muscle` 3.8.1551 in `adhesome`).

---

## S3. FnIII-Unit Family Definition and Validation Procedures

* **Unit catalogue construction**: All proteins from the 15 core proteomes, 166 UniProt family-component sequences, and 96 published GenBank CDS translations were scanned with `HMMER` 3.4 `hmmsearch -Z 250000 --domZ 250000` (domain score ≥15 bits) using 55 Pfam-A 39.0 CL0159 models (excluding `Fn3_assoc` and `FP-Ig-like`), `OAF_FN3`, and seven per-type unit HMMs (`U_OAF18`, `U_OAF16`, `U_OAF45W`, `U_OAF31`, `U_OAF95`, `U_oncB`, `U_oncA`, built with `MAFFT` 7.526 L-INS-i and `hmmbuild`). Hits overlapping >50% of the shorter interval merged to the highest-scoring detector; units <40 aa were excluded. One `MMseqs2` 20.ae60e homology sweep (`-s 7.5 --max-seqs 2000 -e 10`, queried with HMM units ≥20 bits) added uncovered segments ≥40 bits and ≥40 aa.
* **Family-agnostic clustering and frozen thresholds**: Identical units were collapsed and compared all-versus-all with `phmmer -Z 250000 --domZ 250000 -T 10` (undirected edge = maximum directed bit score). Anchor sets were 16 named OAF prototype units and the three tandem FnIII units of *H. taeniaeformis* oncA (`P22080`: `oncA_N`, `oncA_M`, `oncA_C`). The minimax single-linkage join level $L_G$ to the nearest non-cestode unit (`hsap`, `sscr`, `sman`, `smed`, `mlig`) gave frozen floors $\lceil L_G \rceil$: OAF 32 bits ($L = 31.8$), `oncA_N`/`oncA_C` 54 bits ($L = 53.3$), `oncA_M` 40 bits ($L = 39.5$), and `generic_FnIII` 25 bits, with a required margin >10 bits over any competing reference class after excluding self, identical sequences, and same-species reference units.
* **Canonical counting and named-type labels**: Each gene received exactly one mutually exclusive class (`OAF_only`, `OAF_oncA_mixed`, `oncA_like_only`, `FnIII_ambiguous`, `generic_FnIII`, `family_associated_noFnIII` [full-length prototype HMM ≥18 bits, no FnIII unit], or `none`); OAF unit-bearing genes equal `OAF_only` + `OAF_oncA_mixed`, and oncA-like unit-bearing genes equal `oncA_like_only` + `OAF_oncA_mixed`. Named-type similarity labels within OAF required ≥82 bits and >10-bit margin to cDNA prototypes.
* **Boundary sensitivity (round 2)**: Leave-one-unit-out across all boundary and separator nodes, six-step successive node removal, fixed-point re-derivation variants V1 and V2, hierarchical average-linkage and complete-linkage clustering (missing edges = 0 bits), `MCL` 22.282 ($I = 1.4, 2.0, 4.0$), and a full floor (25–50 bits) × margin (0–20 bits) grid across 19 proteomes (core stability band 28–40 × 5–15 bits).
* **Held-out specificity (round 2)**: (i) Leave-one-non-cestode-species-out re-derivation of $L_G$; (ii) 200 random half-hold-outs (seeds `20261212` + $k$); (iii) five never-used outgroups (`ctel`, `lgig`, `mgig`, `gsal`, `fhep`); (iv) five non-taeniid cestode proteomes (reported as observations, not provable false positives); and (v) reversed and shuffled unit controls for sequence composition only, summarising upper error bounds with one-sided 95% Clopper–Pearson intervals.
* **Recall calibration**: Leave-one-type-out (LOTO) and leave-one-genus-out (LOGO) proteome and genome evaluations; forward sequence evolution under LG+G4 ($\alpha = 1$, four discrete categories, `PAML` 4.10.7 `dat/lg.dat`, Poisson indel rate 0.03 per site per substitution unit, geometric indel length mean 2, seed `20261211`, 10 ancestors per type × 4 replicates × 15 distances $t = 0$–$5$); empirical OAF-to-genome rate ratios versus single-copy orthogroups (unambiguous reciprocal best `phmmer` hits, excluding pairs with genome-wide median ML distance <0.02); and 20,000-draw Monte Carlo propagation combining species-pair cluster bootstrap, 4,000-replicate orthogroup bootstrap, binomial simulation error, and isotonic regression (seed `20261212`). Four explicit modelling assumptions (stationarity of rate ratios, LG+G4 homogeneity, indel rate calibration, and independence from splice-site turnover) were documented alongside the calibration curves.

---

## S4. Genome-Level Family Search, Synteny, and Phylogeny

* **Genome search (`workflow/10_antigen_family/05_genome_search.sh`, `06_call_loci.py`)**: `miniprot` 0.18 (`-G 10k --gff --trans --outs=0.3 -p 0.3 -N 100 --outc=0.3`, excluding same-species gene-model queries while retaining UniProt cDNA seeds) paired with six-frame ORFs (`esl-translate -W -l 20 | seqkit seq -M 30000`) scanned by `hmmsearch -E 10 --domE 10` against `OAF_all.hmm` (downstream domain `i-E ≤ 1e-3`). `miniprot` alignments (query coverage ≥0.3) were greedily clustered by alignment score (`≥30%` overlap of shorter CDS); unattached ORF hits within 2 kb on the same strand formed ORF-only loci; loci within 100 bp of contig ends or truncated past contig bounds were flagged. All locus translations were reclassified by `22_classify_units.py` under the frozen rule; arrays were single-linkage same-contig clusters within 50 kb.
* **Synteny (`r1_synteny_phylogeny.md`, `r2_synteny_phylogeny.md`)**: Low-copy anchor orthogroups (≤2 copies per species across nine cestodes, present in ≥4 species, family genes excluded; 10 anchors per side plus internal anchors). Anchor projection onto alternative *T. solium* assemblies used `miniprot` 0.18 (`-p 0.5 -N 3`, query coverage ≥0.4, nucleotide identity ≥0.5). Largest same-contig cluster (gap ≤1 Mb) with ≥3 shared anchors was placed onto *T. multiceps* coordinates (tolerance 50 kb); positional evidence was graded `reference`, `strong` (≥5 anchors), `moderate` (3–4 anchors), or downgraded to `block_edge_only` if the nearest anchor lay >1 Mb away. Outgroup intervals in *H. microstoma* and *M. corti* were re-derived independently from raw GFF3 annotations and searched in six frames (`esl-translate -W -l 20 | hmmsearch -Z 1000000 --domZ 1000000 -E 1000 --domE 1000` with `OAF_all.hmm` and Pfam `fn3`), complemented by reverse projection of named outgroup genes.
* **Phylogeny**: OAF units (coverage ≥0.7) from six taeniid proteomes, the four *T. solium* genome-locus sets, and 20 published named units, plus 60%-identity-thinned oncA-like units and 19 generic human FnIII units, de-replicated within species and role at ≥98% identity over ≥90% of the shorter unit. Six alignment-trimming matrices paired `MAFFT` 7.526 L-INS-i, `MUSCLE` 5.3 (`-align`), and `FAMSA` 2.4.1 with `trimAl` 1.5.1 (`-gappyout` and `-gt 0.5`). `IQ-TREE` 3.1.4 ran `-mset LG,WAG,JTT,Q.pfam -mrate G,R -cmax 5 -B 1000 -bnni -alrt 1000 -seed 20261211` on all six matrices, plus a seventh PMSF run (`-m LG+C20+F+G4` on `MAFFT` `-gappyout` using its MFP guide tree). Stable bipartitions required presence in all seven runs with SH-aLRT ≥80 and UFBoot ≥95 in every run.

---

## S5. Structure Prediction and Pre-Written Decision Rule

The full decision protocol was frozen in `workflow/15_structure/DECISION_RULE.md` (SHA-256 `4e679758…9d43`) prior to environment creation or GPU inference, with all minor implementation departures logged in `DEVIATIONS.md`.
* **Targets and inference**: 306 single-unit constructs (catalogue envelope ±10 aa, ≤250 aa): design targets of ~100 OAF units, ~100 length-stratified generic FnIII units (four length strata), ~50 oncA-like units (70% de-replicated with `MMseqs2`), candidate *M. corti* units, and context sets including ≤250-aa Pfam-less genes inside *H. microstoma* syntenic intervals. Predicted with `ESMFold` v1 (`facebook/esmfold_v1`, rev. `75a3841ee059df2bf4d56688166c8fb459ddd97a`, four recycles; `PyTorch` 2.15.0+cu132, `Transformers` 4.57.6) on an NVIDIA RTX 5090.
* **Confidence and predictor cross-check**: Confident models required envelope mean pLDDT ≥70. `ESMFold` models were compared against AlphaFold Protein Structure Database v6 structures [64] (adequacy gate: median TM-score ≥0.70).
* **Scoring and verdicts**: OAF and generic FnIII units were split 50:50 into reference and held-out halves (seed `20261212`). For each confident query $q$, $\Delta(q) = S_{\text{OAF}}(q) - S_{\text{GEN}}(q)$ used the mean of the top five query-normalised `TM-align` (20240303) TM-scores to confident reference halves after excluding same-species and ≥90%-identical neighbours (`Foldseek` 11.b853a93 3Di+AA and `--alignment-type 1` as secondary metrics). Calibration gates: held-out ROC AUC ≥0.90 (lower 95% bootstrap bound ≥0.80 over 2,000 resamples) and leave-one-named-type-out AUC ≥0.80. Fixed thresholds $t_{\text{hi}} = \max(t_{\text{gen95}}, t_{\text{oaf05}})$ and $t_{\text{lo}} = \min(t_{\text{gen95}}, t_{\text{oaf05}})$ governed pre-registered unit-level and group-level structural verdicts.

---

## S6. Gene-Model Curation, Splice Evidence, and Cross-Contig Grading

* **Pass-1 and pass-2 spliced alignments (`workflow/06_expression/README_splice_evidence.md`)**: First 10,000,000 read pairs per library (`hisat2 -u 10000000 --max-intronlen 20000 --no-unal`, plus `--rna-strandness RF` for the 21 ISR libraries) aligned de novo with `HISAT2` 2.2.3 on the WBPS19 index (`HISAT2` 2.2.1; genome sequence verified byte-identical via `seqkit fx2tab` MD5), alongside the two full-depth egg BAMs (`HISAT2` 2.2.1). Thread sensitivity (`-p 1` versus `-p 2`) was measured on 300,000 pairs of `SRR28957005`. Pass 2 extracted read pairs with any pass-1 alignment within ±5 kb of a locus from raw FASTQs (stripping `/1` and `/2` suffixes) and re-aligned with `--known-splicesite-infile` (symmetric union of WBPS and curated model introns) and `--novel-splicesite-infile` (pooled pass-1 + full-depth egg sites). `StringTie` 2.2.3 (`-p 2 -m 150 -c 2`) [104] transcript assemblies were recorded in GTF headers for auxiliary inspection.
* **Intron counting and model selection**: Primary alignments only; each CIGAR `N` required ≥8 aligned read bases (`M`/`=`/`X`) on both flanks; fragments deduplicated per pair; unique support required `NH:i:1`. Supported intron: ≥2 unique fragments in ≥1 pass-1 library or exact EST/cDNA splice. Contradicted intron: competing junction sharing one splice site with ≥max(2, 10×) the intron's unique fragments (evaluated pooled across 31 non-egg 10M + 2 full-depth egg BAMs, and per stage group). Incumbent WBPS models were retained unless contradicted or strictly surpassed in non-marginal supported introns without losing any supported incumbent intron.
* **Cross-contig and colinearity grading (`workflow/11_integration/gene_models/`)**: All *T. solium* GenBank mRNAs and ESTs were aligned to all four *T. solium* assemblies (`minimap2` 2.31 `-x splice -G 20000 -c --cs --secondary=yes -N 5`; unaligned tails ≥15 nt queried by `BLASTN` 2.17.0 `-task blastn-short -word_size 11`). Whole-contig colinearity used `minimap2 -x asm10 -c --cs --secondary=no`. A cross-contig transcript split was accepted only if no other assembly carried the transcript on a single contig at ≥98.5% identity or if both aligned blocks (±150 bp) were colinear at ≥99% identity; paired reads and soft clips (`pysam` 0.24.1) were inspected but never merged units alone. Models were assigned to six evidence grades (`RNA_supported_complete`, `RNA_supported_partial`, `homology_only`, `contradicted`, `fragment_of_gene_split_across_contigs`, `single_exon_not_assessable`) and four fragment flags (`proven_by_transcript`, `probable`, `possible_contig_edge_only`, `none`), setting topology cells to `not_called_fragment` or `not_presented_unresolved` on fragmented/unresolved models.
* **Mixed-architecture check**: Bridging introns in OAF–oncA-mixed models were recounted directly across the 35 *T. solium* BAMs plus *T. multiceps* and *E. multilocularis* BAMs (`NH:i:1`, anchor ≥8 bp), followed by a documented post-inspection check for unannotated in-frame exon routing (Amendment A1).

---

## S7. Read Mapping, Copy-Number Estimation, Variants, and Cross-Species Read Checks

* **Trimming, mapping, and host screen**: `fastp` 1.4.0 (`--detect_adapter_for_pe --cut_tail -W 4 -M 20 --length_required 36`, poly-G disabled); `bwa-mem2` 2.2.1 (bioconda package 2.3) default `mem` against WBPS19 + `NC_004022.1` (122,407,660 bp), all alignments retained without MAPQ filter; `samtools` 1.24 `fixmate -m | sort | markdup -s`. Host screen: up to 1,000,000 unmapped reads (`samtools view --subsample-seed 11`) mapped by `minimap2` 2.31 `-x sr` to combined Ensembl 116 `Sscrofa11.1` + `GRCh38` (requiring AS ≥ read length and ΔAS ≥ 10).
* **Depth, GC correction, mappability, and matched empirical null**: `mosdepth` 0.3.14 (`-F 1796` at `-Q 0`, `-Q 1`, `-Q 20`, plus duplicates-kept `-F 772`), cross-checked with `samtools depth`. Single-copy baseline: median mean depth across complete single-copy `metazoa_odb10` BUSCO CDS unions (checked against `metazoa_odb12` and 1-kb window modes). LOWESS GC correction (`statsmodels` 0.15.0, `frac=0.3`, three iterations, clamped to 1st–99th percentiles) at exon scale (BUSCO exons ≥50 bp, mappability ≥0.9) and 1-kb BUSCO-window scale; separate GA IIx 500-bp flank-only GC diagnostic for `SRR524725`. Exact $k$-mer mappability ($k = 74, 100$), simulated error-free tiled reads (`15_sim_mappability.py`), and masked two-copy spike-ins calibrated multi-mapping. Calibrated copy-number intervals (`ratio / [null_hi, null_lo]`) and empirical mid-rank quantiles (`null_quantile`, no *p*-values) used 300 length- and GC-matched single-copy BUSCO units (GC tolerance ±0.03–0.10).
* **Junction census and arrangement models**: Unbiased soft-clip discovery (clips ≥15 nt, single-linked within 3 bp, ≥4 non-duplicate reads; `blastn-short`, word size 7, dust off, E ≤ 1e-3); template-level outward-sequence classification (15 nt Illumina, 25 nt 454; edit distance ≤15%/20%), normalised to single-copy BUSCO exon adjacencies using negative-binomial intervals (`NB(c·E, k)`), corroborated by junction-spanning canonical 25-mers (`Jellyfish` 2.3.1, 10 $k$-mers with ≥8 nt per side) and walker models across seven arrangement families ($N = 3$–$7$, arm splits).
* **Joint copy-number likelihood (`52_joint_copy_number.py`)**: Per-library $\log_2$ depth ratios $y_l \sim \mathcal{N}(\log_2 N, \sigma_l^2 + \tau^2)$, with random-effect overdispersion $\tau$ estimated from collapsed 1-kb/5-kb genomic windows (3–7× depth), optional beta-binomial allele-fraction term (method-of-moments $\rho$, minor copy count $j_g$ profiled per genotype group), and optional negative-binomial head-to-tail junction term (40-node Gauss–Hermite quadrature). Supported integer set: $N \in \{1,\dots,12\}$ within 1.92 log-likelihood units of maximum; 95% profile-likelihood interval on a 0.01 grid over $N \in [1, 15]$.
* **Mapping-free $k$-mers and spectra**: Canonical 25-mers (`Jellyfish` 2.3.1, unique BUSCO-CDS baseline) on all WBPS19 family loci in Illumina runs (454 excluded due to homopolymer indels); whole-read canonical 21-mer spectra (`jellyfish bc -m 21 -C -f 0.01` + `jellyfish count -m 21 -C -c 7 --disk --bc`) for `SRR524725`, full untrimmed `SRR646564`, and `SRR650708`, analysed with `GenomeScope` 2.0.1 (`-k 21 -p 1` and `-p 2` from multiplicity ≥2), model-free genome-size estimation ($\text{mass}_{\ge\text{trough}}/\lambda$), and KAT-style 2-D read-versus-assembly spectra. Family dosage contrasts clustered loci by contig and BLASTN multi-mapping group (≥90% identity over ≥70 bp) with 2,000-draw cluster bootstraps against non-family genes and large orthogroups (≥10 *T. solium* members), without *p*-values.
* **Variants and PSVs**: Genome-wide CS1 used `bcftools` 1.24 (`mpileup -A -q 20 -Q 20 -d 1000 --ns UNMAP,SECONDARY,QCFAIL,DUP`, `call -m -a GQ`) inside a static nuclear mask (non-host, non-NUMT, 1-kb ratio <1.5 in all three Illumina runs, 100% 74-mer mappability, >5 bp from QUAL ≥ 20 indels, per-sample depth $[\max(8, \lceil 0.5b\rceil), \lfloor 1.5b\rfloor]$), filtering SNVs to QUAL ≥ 30, MQBZ ≥ −4, het GQ ≥ 20, minor allele fraction ≥0.20, ≥1 forward and ≥1 reverse read per allele, and SP ≤ 30, with 1,000-resample 100-kb block bootstraps; CS2 genotyped 454 runs at CS1 sites; assemblies aligned via `minimap2 -x asm5 -c --cs --secondary=no`; mitogenomes re-mapped to `NC_004022.1`. Family-locus variants and PSVs took the union of `bcftools` 1.24 (`-A -B -Q 20 -q {0,20} -d 1000000 -L 1000000`) and `FreeBayes` 1.3.10 (`--pooled-continuous -F 0.10 -C 3 -q 20 -m {0,20} --haplotype-length -1`), recounted at fragment level (`pysam` 0.24.1, BQ ≥ 20, duplicates excluded; position-based deduplication on egg BAMs) across all seven genomic and two egg libraries, with fragment-level phasing (≤700-bp windows, pairs ≤3 kb).
* **Cross-species read and haplotig checks**: 18-kDa unit alignments across 13 genomes (`minimap2 -x asm20 -c --eqx`, `BLASTN` megablast/dc-megablast) and *in silico* digests (`Biopython` 1.88 `Bio.Restriction`, 40 six-cutters); *T. multiceps* PacBio subreads (`minimap2 -x map-pb`) genome-wide, against two unit probes and 40 5,366-bp BUSCO controls, and baited assembly-independent re-alignment (`probe2`), reconciled with `SRR3103080`; cross-species Illumina 25-mer copy numbers (`Jellyfish` 2.3.1) governed by pre-fixed quality rules Q1–Q4 plus baited `bwa-mem2` whole-assembly checks (including `TSA-18` form A versus B mapping and form-specific 25-mers in *T. saginata*); *T. hydatigena* haplotig check combining `compleasm` 0.2.10 (`metazoa_odb12`), `minimap2 -x asm10 -D -c` self-alignment (`-P` cross-check), and `SRR13396652` 25-mers under pre-fixed verdict rules H1–H4 plus a labelled post-hoc unique-$k$-mer check.

---

## S8. Expression Quantification, Calibrated Egg Scale, and Differential Expression

* **Quantification and contamination checks**: `fastp` 1.4.0 (`--detect_adapter_for_pe --trim_poly_g --cut_tail -W 4 -M 20 --length_required 31`); `Salmon` 1.10.3 decoy-aware WBPS19 index (`-k 31`, `quant -l A --validateMappings --gcBias --seqBias`); `tximport` 1.30.0 (`lengthScaledTPM` for matrices, length-offset counts for `DESeq2`). Competitive 2M-pair screen (`WBPS19` mRNA/genome, `NC_004022.1`, 50 *Taenia* rRNAs, Ensembl 116 pig/human cDNA+ncRNA, human 45S rDNA) and host-decoy re-quantification (full depth for nine cyst-type runs, 2M subsamples for 24 others).
* **Calibrated egg spliced-read scale**: Full-depth egg BAMs (`HISAT2` 2.2.1), three 8M-pair cyst libraries, and 100-nt-trimmed gDNA control (`SRR14668031`, `HISAT2` 2.2.3) evaluated against 20 random intergenic placements of every WBPS19 gene structure (introns ≤1 kb, ≥2 kb from genes/family loci, excluding rDNA/mtDNA and ≥50 bp from gaps; seed `20261211`). Thresholds $S = 1$ and $K = 5$ on unique (`NH:i:1`) spliced fragments defined evidence classes `a`–`f` (only spliced classes `a`, `b1`, `b2` recommended as egg RNA evidence), paired with Poisson/negative-binomial detection-power and thinned-cyst calibrations.
* **Selected-model egg splice rule (`31_egg_splice_selected_models.py`)**: Pre-written rule (`r2_egg_splice_rule.md`, SHA-256 `f2c081a0…`; deviations D1–D5 logged) counting distinct unique spliced fragments over coding introns plus UTR introns (annotated or canonical strand-matching junctions within 2-kb flanking windows truncated at the next same-strand gene, requiring ≥2 unique fragments in ≥1 library) at $S = 1$ and $K = 5$, reporting coding-only classes alongside and running an intergenic background check.
* **Differential expression and cross-species RNA-seq**: `DESeq2` 1.42.0 + `ashr` 2.2-63 in `R` 4.3.3 (seed `20261211`); within-study only; primary `lfcThreshold = 1`, `altHypothesis = "greaterAbs"`, BH `padj < 0.05` + `ashr` *s*-values alongside `lfcThreshold = 0`; activation response = union-BH `padj < 0.05` on $|\log_2\text{FC}| > 1$ across six successive phases (taurocholate separately); cyst-type contrasts unpaired primary (paired sensitivity only; racemose flagged host-confounded). Cross-species RNA-seq (capped at 30M pairs for `fastp`/`Salmon`, first 10M pairs for `HISAT2` 2.2.3 `--max-intronlen 20000 --no-unal` and `Subread` 2.1.1 `featureCounts`): descriptive calls only (expressed ≥1 TPM; oncosphere-enriched ≥1 TPM and ≥2-fold over every other stage; runs <1M assigned fragments excluded; no *p*-values).

---

## S9. Adhesion Census, Orthology, Host-Interface Panel, and Conservation

* **Pfam scanning (`workflow/05_domains/`)**: `pyhmmer` 0.12.3 (`HMMER` 3.4) against Pfam-A 39.0 (53,275 HMMs, `--cut_ga`, `Z = domZ = 53,275`), clan-overlap resolution (`pfam_scan.pl` precedence), plus separate sub-GA tier (`i-E ≤ 0.01`). Five outgroups scanned identically with the exact clan-complete 7,889-HMM subset (verified identical on three core proteomes). A nested-family (`#=GF NE`) handling bug in `pfam_scan.py` was fixed in code without regenerating stored domain tables because zero proteins in adhesion or host-interface families changed (`workflow/05_domains/README.md`).
* **Adhesion census (`workflow/08_adhesome/`)**: 31 rows in `config/adhesion_families.tsv` (22 route-B Pfam families, incorporating a round-1 addition of `PF20805`/`PF20806` for integrin alpha; three legacy non-adhesion rows excluded from confirmation). `InterProScan` 5.78-109.0 (InterPro 109.0: SMART 9.0, PROSITE profiles 2026_01, CDD 3.21, Gene3D 4.3.0, SUPERFAMILY 1.75, PANTHER 19.0; `-dp -iprlookup -dra`) ran locally on uniformly prefiltered candidates across all 15 proteomes (an extra *T. solium* secretome pass was flagged `uniform_pipeline = 0` and excluded cross-species); prefilter ascertainment was audited against UniProt truth sets and two 500-protein random non-candidate draws. Predicted topology: `DeepSig` 1.2.5 (predicted signal peptides), `PredGPI` commit `35ac137` (specificity ≥0.70 + predicted signal peptide), `TMbed` 1.0.2 (ProtT5-XL-U50 half encoder, flatworms), UniProt `TRANSMEM` (hosts), and calibrated 19-aa Kyte–Doolittle hydrophobicity fallback (≥2.2, calibrated on *T. solium*). Comparative stability required agreement across four denominators (per 10,000 genes, per 10,000 genes / BUSCO completeness, per 1,000 complete `metazoa_odb12` BUSCOs via `compleasm` 0.2.10, per 1,000 leave-one-out flatworm-core HOGs), both *M. lignano* policies, leave-one-out species drops, Dollo/Wagner parsimony on 14- and 19-tip trees (including alternative Cercomeromorphae topology), and outgroup polarity rules (no rank tests or *p*-values).
* **Orthology and screens (`workflow/09_orthology/`)**: `OrthoFinder` 3.2 (`-S diamond_ultra_sens -M msa`, `DIAMOND` 2.2.9, `FAMSA` 2.4.1, `FastTree` 2.2.0) on 14 core proteomes (excluding `tsol_gb`), host-rooted (`-fgt -s`). Host similarity: `DIAMOND` 2.2.9 `--ultra-sensitive -e 1e-3` (primary ≥60% identity, ≥70% bilateral coverage; E-value and size-independent sensitivity tiers) plus exact 8-/9-mer and longest-shared-peptide screens versus shuffled nulls. `CAFE` 5.1.0 (single $\lambda$, Poisson root, global error model, mean-path-length ultrametric tree) nominated candidate orthogroups strictly for artefact inspection. One comparison defined in response to review contrasted the Pfam-GA universe minus OAF and oncA-like via conditional MLE odds ratio and exact 95% CI (no *p*-value). Genome-wide screens computed size-matched family-share expectations (50 nearest N7 HOGs + root-OG sensitivity), `SF_strict` superfamilies (with giant-component guard), and 30-Pfam TE flags.
* **Host-interface panel (`workflow/14_host_interface/`)**: 15 families in `config/host_interface_families.tsv` (six host-interface: tetraspanin `PF00335`, GP50 `PF18997`, 8-kDa antigen `PF05596`, Kunitz `PF00014`, papain C1 `PF00112`, trypsin S1 `PF00089`; four adhesion candidates outside config: fasciclin `PF02469`, glypican `PF01153`, syndecan `PF01034`, CD36 `PF01130`; two junction context: innexin `PF00876`, neurexin IV/Caspr `PF00754 AND (PF02210 OR PF00054)` calibrated on human `CNTNAP` genes; three moonlighting context: enolase `PF03952 OR PF00113`, annexin `PF00191`, 14-3-3 `PF00244`), counted uniformly by Pfam-A 39.0 GA rules across all 20 proteomes, with unthresholded outgroup bit-score ceiling calibration (`Z = 53,275`) for cestode-seeded `PF18997` and `PF05596`.
* **Contamination and conservation (`workflow/17_conservation/`)**: *D. caninum* contigs aligning ≥50% at ≥90% identity to *T. multiceps* (`minimap2` 2.28 `-x asm20 -c`, `miniprot` 0.18, seed `20261212`) were excluded; *Taenia* per-member conservation used global pairwise alignments (`Biopython` 1.88 `PairwiseAligner`, BLOSUM62, gap open −10, gap extend −0.5, free end gaps) across *T. saginata*, *T. asiatica*, and *T. multiceps*, plus *T. hydatigena* genome presence.

---

## S10. Genome-Wide Translated Search, Fixed Locus Rule, Validation, and 2024 Comparison

* **Library construction and comparison with unpublished 2024 approach**: UniProtKB 2026_04 (`X-UniProt-Release`; InterPro 111.0, Pfam 39.0) queried via scripted REST union of Route A (corrected adhesion names, 836,859 entries), Route B (22 route-B Pfam signatures, 1,662,737 entries; unrestricted because $|A \cup B| = 2,025,265 \le 3\text{M}$; `PF20805`/`PF20806` were added later to the proteome census only), and Route C (37 taeniid controls), excluding 318 *T. solium* (`taxid 6204`) entries into `self_set`. Main library (2,024,983 accessions; 1,966,162 unique sequences) clustered hierarchically (`MMseqs2` `--min-seq-id L -c 0.8 --cov-mode 0 --cluster-reassign 1`) at 90%, 70%, and 50% identity while protecting all 15,269 Platyhelminthes and Route C entries as singletons (`c50` = 444,769 representatives, 268,904,741 residues; `self_set` = 237,604 residues), choosing `c50` over `c70` under a pre-set 8-hour runtime projection on a 5.1-Mb WBPS19 pilot slice. Compared with an unpublished internal 2024 name-filtered approach, the revised design replaced manual name-only filtering with reproducible REST queries combining Pfam signatures and corrected names, introduced hierarchical clustering with protected flatworm singletons, separated self-species entries (`self_set`), and replaced score-based target votes with domain- and unit-confirmed family assignment.
* **Two-pass uncapped GPU search**: `MMseqs2`-GPU (`20-ae60e`, CUDA 13, RTX 5090): `createdb` → `extractorfs --translation-table 1 --min-length 30` → chunked GPU `ungappedprefilter` on `--mask 0` padded target database → `align -a -e 1e-3 --alt-ali 0 --comp-bias-corr 1` → `offsetalignment` → `convertalis`. Pass 1 cap $K = 4000$; saturated ORFs ($n_{\text{pref}} \ge K$ and [$n_{\text{acc}} \ge 0.5K$ or deepest accepted rank $> 0.5K$]) re-searched uncapped in pass 2 (`--max-seqs` = library size). Mitochondrial contigs flagged by 25-mer containment against `NC_004022.1`.
* **Fixed locus rule (`bits63_43_supportv1_domainfamily_r2`, `workflow/04_loci_next/FIXED_RULE.md`)**: Frozen on `tsol_wbps` before computing or viewing `tsol_mex`, `tsol_hua`, or `tsol_pun` (one non-numerical crash fix on empty gene baselines logged in `fixed_rule.json`, verified byte-identical on `tsol_wbps`). Anchor HSP: ≥63 bits, ≥30% identity, ≥50 aa; member HSP: ≥43 bits. Per-(contig, strand, target) DP chaining: max intron 10 kb, genomic overlap ≤30 nt, target overlap ≤max(15 aa, 30% shorter), tandem-restart guard; locus clustering ≥20% exon overlap with tandem-paralogue over-merge guard. Support clusters (`build_support_clusters.py`): protected sequences clustered at 50%/0.8 for counting only (15,269 → 8,858 clusters). High-confidence v1: not mito/self-only/repeat-like (≥10 loci and <20% coverage), not low-complexity (≥40% residues in 12-aa Shannon entropy <2.2 bits or 20-aa top-3 ≥75%) unless Pfam-confirmed, standardised chain E ≤ 1e-20, best target coverage ≥0.30; unannotated loci additionally require ≥3 non-self support clusters, no TE Pfam domain, and no antisense gene model. Family assignment (`locus_family.py`): highest-precedence Pfam-A 39.0 GA route-B domain on translated merged HSP segments, or frozen module-10 unit rule (`taeniid_onco_antigen` / `oncA_like_fn3`), else `family_unconfirmed`; `domain_confirmed_set` = high-confidence AND domain-confirmed. TE/repeat filter (`te_repeat_filter.py`): no strong TE Pfam on locus or six-frame ±2-kb flanks (`--cut_ga`, i-E ≤ 1e-3), not (≥30% of top-10 targets TE-linked AND ≥2 such targets), megablast genomic copy number ≤3 (word 16, ≥80% identity over ≥50% exonic query, own site excluded; fixed 95th percentile of 600 random WBPS19 genes), and intact ORF over a non-TE Pfam domain.
* **Validation and completed post-driver steps**: Synthetic truth set (28 genes + 1 decoy), WBPS19 Pfam-GA benchmark, stratified uncapped saturation re-searches (`tsol_wbps`, `tsol_mex`), and four-way reciprocal cross-assembly correspondence across all four *T. solium* assemblies combining nucleotide (`minimap2 -x asm10 -c --secondary=yes -N 20 -p 0.5 -s 80`; placed at ≥50% exonic coverage, ≥90% identity), protein (`miniprot -N 10 -p 0.5 --outs=0.3`; placed at ≥50% coverage, ≥85% identity), 2-kb flank synteny (≥80% covered at ≥90% identity, unique), and whole-assembly alignment (`minimap2 -x asm5 -c --secondary=yes -N 5` primary, `-x asm10` sensitivity; ±1-kb flank windows ≥80% aligned) into four states (present, present-degraded, flank- and WGA-spanned deletion, and not assessable, calibrated on same-isolate `tsol_wbps` versus `tsol_mex` with one-sided 95% Clopper–Pearson bounds). Production-equivalent GPU negative controls searched 906 reversed and dinucleotide-shuffled WBPS19 contigs (10,020,689 bp each; seeds `20261211`, `20261212`). All post-driver steps (`negctrl`, `rederive` across all four assemblies, four-way `crossasm`, code migration from `workflow/04_loci_next/` to `workflow/04_loci/`, and final summary generation in `results/loci_next/table_S_locus_layer.tsv`) completed cleanly (`data/search_validation/post_driver/run.log`).

---

## S11. Reproducibility Architecture

Family membership sets were frozen under `config/frozen/` (`freeze2`, 13 December 2026; identical `sets_sha256` to `freeze1` with 16 gene and four locus annotation columns appended) and verified on every load via `workflow/lib/family_membership.py`. Manuscript numbers were compiled into `results/integrated/key_numbers.tsv` importing six module tables by reference with automated duplicate-quantity auditing, checked by `11_lint_summaries.py` (strict mode) and `check_outputs_consistency.py`, and regenerated through `workflow/regenerate_all.sh` and `config/paths.yml`. Only analyses backed by committed workflow scripts and manifests are reported in the manuscript.

---

# Additional References Cited in Supplementary Methods Only

(Citations numbered 1–101 correspond to the References section of the main manuscript.)

102. Gauci C, Lightowlers MW. Genes encoding homologous antigens in taeniid cestode parasites: Implications for development of recombinant vaccines produced in Escherichia coli. Bioengineered. 2013;4(3):168-71. doi:10.4161/bioe.22576. PMID: 23090389.
103. Benitez L, Garate T, Harrison LJ, Kirkham P, Brookes SM, Parkhouse RM. Cloning and sequencing of the gene encoding the principal 18-kDa secreted antigen of activated oncospheres of Taenia saginata. Mol Biochem Parasitol. 1996;78(1-2):265-8. doi:10.1016/s0166-6851(96)02610-2. PMID: 8813696.
104. [StringTie 2.2.3] [INCOMPLETE: incomplete — missing: authors, year, title, journal, volume/pages, DOI/PMID/URL]

---

# Supplementary Figure Legends (and Graphical Abstract)

**Graphical abstract. Collapsed *TSOL18* copies in *Taenia solium* reads.**

Left, generic case: near-identical copies assemble as one locus; reads show extra depth, a minority variant and reads joined head to tail. Right, read depth along the *TSOL18* contig (200-bp windows) in one Peruvian genotype 1 library, relative to single-copy depth (dashed line), with the joint estimate and its Illumina-only companion.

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

# List of Supplementary Tables

- **Table S1.** All data used: accessions, releases, checksums. **[DRAFT]** File(s): `tables/draft/TableS1.docx` (DRAFT), `tables/draft/TableS1.xlsx` (DRAFT), `tables/draft/TableS1.tsv` (DRAFT).
- **Table S2.** Nomenclature: names, synonyms and accessions of the antigens. File(s): `tables/TableS2.docx`, `tables/TableS2.tsv`.
- **Table S3.** Junctions at the TSOL18 locus. File(s): `tables/TableS3.docx`, `tables/TableS3.xlsx`, `tables/TableS3.tsv`.
- **Table S4.** The 18K unit across species; read-based copy number in other Taenia. File(s): `tables/TableS4.docx`, `tables/TableS4.tsv`.
- **Table S5.** Copy number of every family locus in every library, by depth and by k-mers. File(s): `tables/TableS5.docx`, `tables/TableS5.xlsx`, `tables/TableS5.tsv`.
- **Table S6.** Reads at published variant sites per library; the two TSA18 forms in T. saginata reads. File(s): `tables/TableS6.docx`, `tables/TableS6.xlsx`.
- **Table S7.** Which libraries share a genotype; variation between the sequenced genotypes. File(s): `tables/TableS7.docx`, `tables/TableS7.xlsx`, `tables/TableS7.tsv`.
- **Table S8.** Frozen family membership: gene models and loci of all gene sets and assemblies. File(s): `tables/TableS8.docx`, `tables/TableS8.xlsx`, `tables/TableS8.tsv`.
- **Table S9.** Family complement per gene set and assembled loci per genome. File(s): `tables/TableS9.docx`, `tables/TableS9.tsv`.
- **Table S10.** Boundary of the family: sensitivity band and held-out specificity. File(s): `tables/TableS10.docx`, `tables/TableS10.tsv`.
- **Table S11.** Species in which no member was called, with data level and best candidate. File(s): `tables/TableS11.docx`, `tables/TableS11.tsv`.
- **Table S12.** Genome-wide translated search: one row per assembly, with its validation. **[PENDING]** File(s): *(PENDING: not yet rendered; waiting for key_numbers_r2_loci (missing))*.
- **Table S13.** Predicted-structure test: sets, quality filter, calibration, verdicts. File(s): `tables/TableS13.docx`.
- **Table S14.** Stable bipartitions of the unit tree by composition. File(s): `tables/TableS14.docx`, `tables/TableS14.tsv`.
- **Table S15.** Predicted recall of a diverged homologue under every rate basis. File(s): `tables/TableS15.docx`, `tables/TableS15.xlsx`, `tables/TableS15.tsv`.
- **Table S16.** Synteny groups with positional evidence and the outgroup intervals. File(s): `tables/TableS16.docx`, `tables/TableS16.xlsx`, `tables/TableS16.tsv`.
- **Table S17.** Family-agnostic screen: rank of the family at every level, filter and ordering. File(s): `tables/TableS17.docx`, `tables/TableS17.xlsx`, `tables/TableS17.tsv`.
- **Table S18.** Share of family gene models per species against size-matched orthogroups. File(s): `tables/TableS18.docx`, `tables/TableS18.tsv`.
- **Table S19.** Adhesion-domain census: family definitions, counts per gene set, the one comparison. File(s): `tables/TableS19.docx`, `tables/TableS19.xlsx`, `tables/TableS19.tsv`.
- **Table S20.** Host-interface comparator panel. File(s): `tables/TableS20.docx`, `tables/TableS20.xlsx`, `tables/TableS20.tsv`.
- **Table S21.** All family gene models: selected model, evidence, integrity, predictions, stage evidence, copy number. File(s): `tables/TableS21.docx`, `tables/TableS21.xlsx`, `tables/TableS21.tsv`.
- **Table S22.** Spliced-read check of the mixed-architecture gene models. File(s): `tables/TableS22.docx`, `tables/TableS22.tsv`.
- **Table S23.** Egg RNA evidence per gene. File(s): `tables/TableS23.docx`, `tables/TableS23.xlsx`, `tables/TableS23.tsv`.
- **Table S24.** Per-gene TPM of the adhesion-domain genes per T. solium stage group, with egg evidence class. File(s): `tables/TableS24.docx`, `tables/TableS24.xlsx`, `tables/TableS24.tsv`.
- **Table S25.** Stage calls of family genes in comparator species, with the library design. File(s): `tables/TableS25.docx`, `tables/TableS25.tsv`.
- **Table S26.** Every number quoted in the text, with definition and source. File(s): `tables/TableS26.docx`, `tables/TableS26.xlsx`, `tables/TableS26.tsv`.
- **Table S27.** The claims of this study and where their evidence is shown. File(s): `tables/TableS27.docx`, `tables/TableS27.tsv`.
- **Table S28.** Differential expression and contrasts; annotation crosswalk; compute resources. File(s): `tables/TableS28.docx`, `tables/TableS28.xlsx`.
