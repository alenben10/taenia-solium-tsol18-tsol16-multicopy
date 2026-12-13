# Module 06: stage-resolved expression from public *T. solium* RNA-seq

This module re-quantifies every public *Taenia solium* RNA-seq run in INSDC against the
WormBase ParaSite **WBPS19** PRJNA170813 gene set (12,467 `TsM_*` genes). It produces
per-stage expression summaries, within-study differential expression and QC that
explains the mapping rates.

## Re-run

```bash
cd <repo root>
conda env create -f workflow/06_expression/environment.yml        # env: adhesome-quant
# exact versions: environment.lock.yml / environment.explicit.txt
workflow/06_expression/run_all.sh                                  # whole module, resumable
```

Individual steps. Each one is idempotent and skips work that is already done.

| Step | Command | Output |
|---|---|---|
| metadata | `00_fetch_metadata.sh` | `manifests/rnaseq_ena_filereport.tsv`, `data/rnaseq/meta/*.soft`, taxon-6204 run list |
| references | `01_prepare_refs.sh` | WBPS19 FASTA/GFF3, `tx2gene.tsv`, salmon decoy index, contamination-screen index |
| download (ENA) | `02_download_fastq.sh [NPAR]` | `data/rnaseq/fastq/<run>/`: md5-verified against the ENA filereport, aria2c/curl with retries |
| download (fallback) | `02b_download_ncbi_fallback.sh [NPAR] [RUN..]` | NCBI SRA ODP `.sra` (md5 from NCBI SDL), then `fasterq-dump`; spot count must equal the ENA `read_count` |
| provenance | `02c_spotcheck_vs_ena.sh` | `data/rnaseq/meta/ena_spotcheck.tsv`: first 100k reads per mate compared with the ENA FASTQ |
| (finalise streamed runs) | `02d_verify_pairs.sh RUN` | pairwise mate-name check and spot count for the two egg runs |
| trim + quant + screen | `03_trim_quant.sh [RUN..]` (`WAIT=1` polls for downloads) | `data/rnaseq/fastp/*.json/html`, `data/rnaseq/salmon/<run>/`, `data/rnaseq/screen/<run>/` |
| manifest | `python3 -I build_manifest.py .` | `manifests/rnaseq_samples.tsv` (adds the library type inferred by salmon) |
| matrices + DE | `Rscript 04_tximport_deseq2.R .` | `results/expression/salmon_*`, `de_results.tsv`, `de_not_performed.tsv` |
| summaries | `python3 -I 05_summarise.py .` | `qc_summary.tsv`, PCA/correlation PNG + tables, `gene_stage_summary.tsv`, `antigen_sanity_check.tsv` |
| antigen locus check | `06_antigen_locus_check.sh` | `results/expression/antigen_locus_vs_mRNA_rpm.tsv` |
| egg fragments (rev. 1) | `python3 -I 10_egg_extract_fragments.py BAM LABEL data/rnaseq/egg_calibration` | per-library fragment/segment/junction arrays from the HISAT2 BAMs of `workflow/10_antigen_family/07_rnaseq_align.sh` |
| gDNA control (rev. 1) | `11_gdna_control_align.sh` | SRR14668031 (genomic DNA, same study) cut to 100 nt and aligned exactly like the egg BAMs |
| genome partition (rev. 1) | `python3 -I 12_egg_reference.py` | `data/rnaseq/egg_calibration/reference/` (genes, introns, rDNA / mtDNA-like regions, eligible intergenic space) |
| egg background + null (rev. 1) | `python3 -I 13_egg_background_null.py` | `egg_background_composition.tsv`, `egg_background_evenness.tsv`, `egg_background_hotspots.tsv`, `egg_null_thresholds.tsv`, `egg_null_fpr.tsv`, `egg_null_joint_fpr.tsv`, `egg_spliced_background.tsv` |
| host-augmented index (rev. 1) | `14_host_decoy_index.sh` | `data/rnaseq/index/salmon_wbps19_hostdecoy` + `.origin.tsv` |
| host-decoy quant (rev. 1) | `15_host_decoy_quant.sh [full\|verify\|sub\|all]` | `data/rnaseq/host_decoy/{salmon,salmon_origidx_rerun,sub_orig,sub_host}/<run>/` |
| host-decoy comparison (rev. 1) | `python3 -I 16_host_decoy_compare.py` | `host_decoy_gene_effect.tsv`, `host_decoy_gene_summary.tsv`, `host_decoy_summary.tsv` |
| egg evidence classes (rev. 1) | `python3 -I 17_egg_evidence_classes.py` (`--loci-only`: everything except the per-gene recount and the salmon screen) | `egg_evidence_genes.tsv`, `egg_evidence_family_loci.tsv`, `egg_evidence_class_definitions.tsv`, `egg_evidence_summary_counts.tsv`, `egg_replicate_concordance.tsv`, `egg_spliced_threshold.tsv`, `egg_local_test_validation.tsv`; fix-back: `egg_rna_evidence_definitions.tsv`, `egg_spliced_support_ladder.tsv`, `egg_class_observed_vs_null.tsv`, `egg_replicated_spliced_genes.tsv`, `egg_contamination_summary.tsv`, `egg_family_evidence_by_class.tsv`, `egg_family_loci_vs_splice_evidence.tsv`; new columns in `gene_stage_summary.tsv` |
| egg detection power (rev. 1) | `python3 -I 18_egg_detection_power.py` | `egg_detection_power.tsv` |
| DE definitions / designs (rev. 1) | `Rscript 19_de_designs.R . [calls activation pairing racemose prerevision]` | `de_call_comparison.tsv`, `activation_response*.tsv`, `de_pairing_sensitivity.tsv`, `de_racemose_sensitivity*.tsv`, `de_results_vs_prerevision.tsv` |
| figure (rev. 1) | `python3 -I fig_egg_evidence.py` | `fig_egg_evidence.{png,pdf}` + `fig_egg_evidence_{scatter,power,spliced}_data.tsv` |
| egg splice on the SELECTED gene models (final integration, review S-006) | `python3 -I -B 31_egg_splice_selected_models.py` (after step 17 `--loci-only`; reads the gene-model tables of `results/integrated/gene_models/`; ~1 min, 1 thread, no BAM read) | `r2_egg_splice_selected_models.tsv` (unit x egg library), `_introns.tsv`, `_classes.tsv` (old class on WBPS19 introns, new class, coding-only class, reason), `_summary.tsv`, `r2_egg_splice_key_numbers.tsv`, `fig_egg_evidence_selected_models_data.tsv`; APPENDED columns in `gene_stage_summary.tsv` and `egg_evidence_family_loci.tsv`, appended rows in `egg_family_evidence_by_class.tsv`. Rule: `docs/r2_egg_splice_rule.md` (sha256 and time recorded before counting) |
| summary (rev. 1) | `python3 -I 30_summary_md.py` | `results/expression/SUMMARY.md`, rendered from the tables above (no number typed by hand) |

Every revision step uses CPU through `python3 workflow/06_expression/slots.py N -- <command>` (shared 4-thread budget;
N as in `run_all.sh`; R and numpy single-threaded with `OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1`).

Main parameters:

- **fastp:** `--detect_adapter_for_pe --trim_poly_g --cut_tail -W 4 -M 20 --length_required 31`.
- **salmon index:** WBPS19 mRNA transcripts, with the whole WBPS19 genome as decoys, `-k 31`.
- **salmon quant:** `-l A --validateMappings --gcBias --seqBias`.
- **tximport:** `countsFromAbundance = "lengthScaledTPM"` for the matrices. DESeq2 uses
  `DESeqDataSetFromTximport` (raw counts plus length offsets).
- **DE statistics:** Wald tests, BH-adjusted p-values and **ashr** LFC shrinkage. `log2FC` is the
  ashr-shrunken LFC and `padj` the BH-adjusted Wald test of LFC = 0. Revision 1 (R3-19) adds, for every
  contrast, the Wald test against the fold-change threshold (`results(lfcThreshold = 1,
  altHypothesis = "greaterAbs")`: `pvalue_lfc1`, `padj_lfc1`) and the ashr s-value (`svalue`); R RNG seed
  20261211 and single-threaded BLAS.
- **Contamination screen:** a 2 M-pair subsample of the trimmed reads, competitively
  quantified with salmon against these targets:
  - WBPS19 mRNA and genome contigs;
  - *T. solium* mtDNA (AB086256.1, MW718881.1);
  - 50 *Taenia* rRNA sequences;
  - pig and human Ensembl 116 cDNA and ncRNA;
  - human 45S rDNA (U13369.1).

Tool versions are in `VERSIONS.txt`: salmon 1.10.3, fastp 1.4.0, seqkit 2.14.0, sra-tools 3.4.1,
R 4.3.3, DESeq2 1.42.0, tximport 1.30.0, ashr 2.2.63 and Python 3.11.

**Why R/DESeq2 rather than pydeseq2:** tximport's length-offset import of salmon output is the
reference implementation, and DESeq2 has ashr/apeglm shrinkage for arbitrary contrasts.

## Samples (`manifests/rnaseq_samples.tsv`)

The searches covered ENA `tax_tree(6204)`, NCBI SRA ("Taenia solium" in any field) and GEO.
They found **33 TRANSCRIPTOMIC runs**, all in the four BioProjects below. Each
accession was linked to its paper through the GEO `Series_pubmed_id` and the paper's
data-availability statement.

| Study (BioProject / GEO) | Paper | stage_group (n runs) | Library |
|---|---|---|---|
| PRJNA733169 / GSE175668 | Sadlowski et al. 2021 PLoS NTD, doi:10.1371/journal.pntd.0009787 | egg (2). **SRR14668031 "proglottid" is genomic DNA (WGS, MiSeq), so it is dropped** | SMART-Seq2 from 2 eggs per library, BGISEQ-500 PE100, unstranded (IU) |
| PRJNA1218421 / GSE288552 | Castaneda-Carpio et al. 2025 Sci Data 12:808, doi:10.1038/s41597-025-05141-2 | cyst_noncultured (3), cyst_activated_6h_nonevaginated (6), cyst_evaginated_24-48h (6), cyst_evaginated_120h (6); TA+/- ×3 at each cultured time | Illumina Stranded mRNA, NextSeq PE75, **ISR**; each library pools 4 cysts |
| PRJNA1108604 / GSE266860 | Orrego et al. 2024 Sci Rep 14:11833, doi:10.1038/s41598-024-61973-9 | vesicular_cyst_bladderwall (3), scolex (3), racemose_cyst_bladderwall (3) | FastSelect rRNA-HMR + NEBNext Ultra II, HiSeq 4000 PE150, unstranded (IU) |
| PRJNA328007 / GSE84086 | Wang et al. 2021 Hereditas 158:28, doi:10.1186/s41065-021-00195-9 | cyst_noncultured_china (1). The 2 BS-seq runs are dropped | HiSeq 4000 PE125, IU |

There is no RNA-seq run in INSDC for oncospheres, activated oncospheres, hatched eggs or
adult worms/proglottids. The original audit's "proglottid" sample is DNA.

## Results (`results/expression/`)

- `salmon_gene_tpm.tsv` and `salmon_gene_counts.tsv` (length-scaled), plus transcript-level
  equivalents. They have 12,459 rows: salmon collapsed 8 identical-sequence genes onto a
  retained ID (`salmon_collapsed_identical_genes.tsv`). None of them is an antigen gene.
- `qc_summary.tsv` has these columns:
  - reads in and after trimming;
  - fastp duplication;
  - salmon mapping %, decoy % and inferred library type;
  - number of genes with TPM ≥ 1;
  - contamination-screen fractions: parasite mRNA, rDNA contigs, other genome, mtDNA, rRNA,
    pig, human and unassigned.
- `sample_pca_correlation.png` and its tables `sample_pca.tsv`,
  `sample_pca_variance_explained.tsv` and `sample_correlation_spearman.tsv`.
- `gene_stage_summary.tsv` has these columns:
  - mean/SD TPM and n for each stage_group;
  - the stage of maximum expression;
  - tau on log2(mean TPM + 1), computed across all stage groups (`*_CROSS_STUDY_confounded`)
    and within each multi-group study (activation by stage and by condition; cyst types);
  - a descriptive egg-vs-rest log2 ratio;
  - revision 1 (added by `17_egg_evidence_classes.py`): `egg_evidence_class`, `egg_exon_fragments_unique_rep1/2`,
    `egg_spliced_unique_rep1/2`, `egg_contamination_flag`. The egg TPM columns keep their meaning but are not
    evidence of egg expression (they are dominated by background; see "Revision round 1").
- `de_results.tsv` is a tidy long table: study, contrast, numerator/denominator, design,
  gene, baseMean, shrunken log2FC, lfcSE, MLE log2FC, stat, p and padj, plus an
  inference label; revision 1 adds `pvalue_lfc1`, `padj_lfc1` (Wald test of |LFC| > 1) and `svalue` (ashr). `de_not_performed.tsv` gives the reasons where DE was impossible.
- `antigen_sanity_check.tsv` and `antigen_locus_vs_mRNA_rpm.tsv` hold the oncosphere-antigen
  sanity check.
- Revision 1 (egg evidence, DE definitions, host decoys): see the section "Revision round 1" below and
  `results/expression/SUMMARY.md`.

### QC summary

| Study | salmon mRNA mapping | Where the rest goes (contamination screen) |
|---|---|---|
| Activation (GSE288552) | 56.5–63.7 % | 13–16 % parasite genome outside gene models (introns/UTR), 4–9 % mtDNA, ≤0.2 % host, about 21–23 % unassigned. |
| Cyst types (GSE266860) | 17.4–26.5 % | **40–55 % parasite rRNA** (WBPS19 contigs scaffold_02185 = 18S, 88 % k-mer identity to *T. solium* 18S; contig_01891 = 28S-like). The library's rRNA depletion probes are human/mouse/rat, so parasite rRNA was not removed. Duplication is about 60 %. Racemose r1 (SRR28957005) has **12 % human reads**; all other runs have ≤0.1 % host. |
| Eggs (GSE175668) | **1.4–1.6 %** | About 81 % match neither parasite nor host. About 17 % hit the parasite genome outside gene models. Fewer than 1 % of the parasite fragments on CDS exons are spliced (33–51 % in clean cyst libraries), so the TPM ≥ 1 count (about 3.5k genes per library) measures background, not expression; see "Revision round 1". |
| China cysticercus (GSE84086) | 50.7 % | 31 % genome outside models, 8 % mtDNA, host 0.1 %. |

Strandedness inferred by salmon matches the protocols: activation ISR (about 85 % ISR, 0 % ISF),
everything else IU.

Replicates of the activation study cluster by condition. One replicate in each of POST TA+,
POST TA- and EV TA- sits apart. In the cyst-type study, scolex replicates cluster together.
Racemose r1 is an outlier (human RNA), while racemose r2/r3 sit with vesicular r2/r3, and
vesicular r1 sits towards the scolex samples.

### Differential expression

All DE is within a single study. Raw counts are never pooled across studies. "Significant" in the original tables
meant Wald padj (H0: LFC = 0) < 0.05 AND |ashr-shrunken LFC| >= 1 (`old rule`); revision 1 adds a test with a
defined error rate against the threshold (R3-19, below).

- **Activation, inferential (n = 3 pools of 4 cysts per group; source animals not recorded).** Design `~group`,
  7 levels. Contrasts: each phase vs the previous phase, POST vs NC, and TA+ vs TA- at each time, all within
  TA+ and within TA-. A second design, `~ta + phase`, on the cultured samples gives phase
  main effects and a TA main effect (it assumes no TA x phase interaction).
- **Cyst types, inferential within the study.** Contrasts: scolex vs vesicular,
  racemose vs vesicular and racemose vs scolex (unpaired, primary). The paired sensitivity analysis
  (`scolex_vs_vesicular_paired`, `~cyst + group`) pairs scolex and bladder wall by replicate number; the paper says
  each vesicular cyst was split into scolex and bladder wall, but no public record states which libraries belong to
  the same cyst, so **the pairing is unverified** (R3-20, below).
  - **Racemose contrasts are fully confounded with host:** racemose cysts come from human neurosurgery,
    vesicular cysts and scolices from pigs; racemose r1 (SRR28957005) carries ~12 % human reads (R3-21, below).
- **Egg vs proglottid: impossible.** The proglottid run is DNA. With 2 egg libraries and
  no comparator in the same study, no DE was performed.
- **China cysticercus:** n = 1, so it is descriptive only.
- **Cross-study comparisons** such as egg vs cyst are descriptive TPM only:
  `gene_stage_summary.tsv`, with columns flagged `CROSS_STUDY` or `DESCRIPTIVE`.

### Oncosphere-antigen sanity check

Original table (salmon mean TPM) with the revision-1 calibrated egg evidence class (`egg_evidence_genes.tsv`;
unique exon / unique spliced fragments rep1 / rep2):

| Gene | Antigen | egg TPM (r1/r2) | all cyst groups | egg evidence class (rev. 1) |
|---|---|---|---|---|
| TsM_000390400 | TSOL18 | 2,766 (2,299 / 3,233) | ≤0.13 | **a**: 4,434 / 5,015 exon, 1,165 / 3,114 spliced on the WBPS19 introns (= 26 / 245 at intron 1 + 1,139 / 2,869 at 3007-3084, which the curated 130-aa model places in the 3' UTR). On the curated model: 1,200 / 2,334 unique fragments on its coding introns, 1,798 / 3,856 with the 3'-UTR intron (strong; `r2_egg_splice_selected_models_classes.tsv`) |
| TsM_000794200 | TSO45 family | 22 (44 / 0) | 0 | b2: 450 / 2 exon, 4 / 0 spliced |
| TsM_001089600 | TSO45 family | 67 (0 / 135) | ≤0.18 | e: 0 / 935 exon with 0 / 1,042 intron fragments, no spliced fragment (unspliced plateau) |
| TsM_001089500 | TSO45 family | 0.6 | 0 | e: 1 / 0 exon fragments |
| TsM_000130200 | TSOL16 | 0 | ≤1.7 | b2: 2 / 1,384 exon, 1 / 0 spliced on the model; 3'-UTR junction 5801-5879 with 2 / 183 unique fragments. Counted on the selected model with its UTR intron: 3 / 183, class replicated (one library on coding introns only) |
| TsM_000203200 | Tso31 | 0 | 0 | e: **0 fragments** on exons, introns and 3' flank in both libraries; locus uniquely mappable |
| TsM_000847900 | "oncosphere-specific antigen" | 4.3 | 2,000–13,500 | e: 708 / 4 exon, no spliced fragment. InterPro IPR008860 "Taeniidae antigen" (AgB/8-kDa-type metacestode family); the audit label is probably wrong |

The earlier conclusion of `06_antigen_locus_check.sh` ("these antigen loci are transcribed specifically in eggs";
locus RPM 5.6 / 26.3 at TSOL16, 79 / 44 in the contig_00794 window, 0 / 23 at contig_01377) is **withdrawn**: the
egg libraries carry a large, unevenly amplified DNA-like background (below), so unspliced locus coverage is not
evidence of transcription. What remains: TSOL18 is transcribed in both egg libraries; TSOL16A has spliced 3'-UTR
reads (mainly in rep2); the TSO45-like loci have unspliced coverage only (one has 4 spliced fragments in one
library); Tso31 has no reads. Zero egg reads still does not mean "not expressed" (detection power, below).

## Revision round 1 (brief A): calibrated egg evidence, DE definitions, host decoys

Re-run (from the repo root; each CPU step through the slot wrapper, see `run_all.sh`):

```bash
S="python3 workflow/06_expression/slots.py"; P=$(conda info --base)/envs/adhesome-quant/bin/python3
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
for x in SRR14668032:egg_rep1 SRR14668033:egg_rep2 SRR32203151:cyst_noncultured_rep1 SRR28956998:scolex_rep3 SRR28957002:vesicular_bladderwall_rep1; do
  $S 1 -- $P -I workflow/06_expression/10_egg_extract_fragments.py data/antigen_family/rnaseq/${x%%:*}.tsol_wbps.bam ${x##*:} data/rnaseq/egg_calibration; done
$S 2 -- workflow/06_expression/11_gdna_control_align.sh
$S 1 -- $P -I workflow/06_expression/12_egg_reference.py
$S 1 -- $P -I workflow/06_expression/13_egg_background_null.py
$S 2 -- env THREADS=2 workflow/06_expression/14_host_decoy_index.sh
workflow/06_expression/15_host_decoy_quant.sh all
$S 1 -- $P -I workflow/06_expression/16_host_decoy_compare.py
$S 2 -- $P -I workflow/06_expression/17_egg_evidence_classes.py      # full run (~20 min)
$S 1 -- $P -I workflow/06_expression/17_egg_evidence_classes.py --loci-only   # from egg_evidence_genes.tsv: loci, summaries, egg_rna_evidence
$S 1 -- $P -I workflow/06_expression/18_egg_detection_power.py
$S 1 -- Rscript workflow/06_expression/04_tximport_deseq2.R .           # adds pvalue_lfc1 / padj_lfc1 / svalue
$S 1 -- Rscript workflow/06_expression/19_de_designs.R . calls activation pairing racemose prerevision
$S 1 -- $P -I workflow/06_expression/fig_egg_evidence.py
$P -I workflow/06_expression/30_summary_md.py                           # results/expression/SUMMARY.md
```

Versions: HISAT2 2.2.1 (egg/cyst BAMs of module 10) and 2.2.3 (gDNA control), samtools 1.23, minimap2 2.31
(`-x asm20`), seqkit 2.14.0, salmon 1.10.3, fastp 1.4.0, pysam 0.23.3, numpy 2.4.6, pandas 3.1.2, scipy 1.17.1,
matplotlib 3.10.9, R 4.3.3 / DESeq2 1.42.0 / ashr 2.2.63. Seeds: 20261211 (null placements, thinning, R).
Run times at 1–2 threads: step 10 ~2.5 min per egg BAM, step 13 ~20 min, step 17 ~20 min (salmon screen
cached in `data/rnaseq/egg_calibration/contamination_screen/`), step 18 ~5 min; host-decoy index ~11 min;
full-depth host-decoy runs 10–25 min each.

Two companion analyses of the revision have their own documentation: spliced-read and EST evidence at the OAF and
oncA-like loci (steps 20–29; `README_splice_evidence.md`; results in `results/expression/splice_evidence/`) and
cross-species stage expression (`workflow/13_xspecies_expression/README.md`; `results/xspecies_expression/`).
`run_all.sh` runs steps 10–19, then 20–29, then `30_summary_md.py`.

All numbers are in the named tables of `results/expression/`; `results/expression/SUMMARY.md` (rendered by
`30_summary_md.py`) collects them. Inputs: the HISAT2 BAMs of `workflow/10_antigen_family/07_rnaseq_align.sh` (eggs full
depth; three cyst libraries, first 8 M pairs) and a genomic-DNA control aligned the same way (step 11).

**gDNA control input (another work package).** Step 11 reads SRR14668031 (genomic DNA, same study) from
`data/reads/raw/` if present, otherwise from the adapter-trimmed pairs `data/reads/trimmed/SRR14668031_{1,2}.fastq.gz`
written by the genome-reads work package (fastp); the files used and their md5 are recorded in
`data/rnaseq/egg_calibration/gdna/input_note.txt`. The step is skipped when `gdna/SRR14668031.tsol_wbps.bam.bai`
exists, and steps 13/17 only need `egg_calibration/gdna_control.fragments.npz`. If both the BAM and the FASTQs are
absent, re-create the input outside this module: download SRR14668031 from SRA (`prefetch` + `fasterq-dump`, md5 /
spot count as in `02b_download_ncbi_fallback.sh`), trim with fastp as that work package does, place the pairs in
`data/reads/trimmed/`, re-run step 11 and check the md5 against `input_note.txt` (a different fastp version can change
the bytes; the alignment statistics in `gdna/SRR14668031.tsol_wbps.hisat2.txt` are then the reference).

### What the egg libraries contain (R2-07; `egg_background_*.tsv`, `egg_spliced_background.tsv`)

- Parasite-mapped fragments 20,584,741 / 22,639,071 (17.0 / 18.7 % of pairs); partition (rep1 / rep2): CDS exons
  22.5 / 22.9 %, introns 18.3 / 18.2 %, intergenic 56.3 / 53.4 %, mtDNA-like 2.4 / 4.5 %, rDNA 0.5 / 0.9 %.
- 0.79 / 0.84 % of the egg fragments on CDS exons are spliced, against 33.1 / 51.0 / 48.3 % in the clean cyst
  libraries; intergenic fragments are spliced at the same low rate (1.0 / 0.6 %). Exon : intron : intergenic
  fragments per kb are 299 : 116 : 157 (rep1), and 294 : 113 in genes without any spliced fragment; the gDNA control
  also shows more exon than intron coverage (5.9 vs 1.4 per kb), so that ratio does not separate DNA from RNA.
- Intergenic coverage is concentrated in hotspots (82 % of eligible 1-kb windows empty, mean 144 fragments;
  dispersion index 2,281 / 2,609; gDNA control 111). The top-1 % windows are shared between the two egg libraries
  (Jaccard 0.127, ~0.005 expected) and with the gDNA control (0.081 / 0.088), not with cyst RNA (0.004–0.014),
  and are spliced at 0.4–0.6 % (cyst hotspots 6.5–20.7 %). 0 of 199,791 random intergenic GT..AG pairs are supported
  by a spliced egg fragment (3–4 × 10^-5 in cyst libraries).
- Interpretation: the non-genic signal behaves like unevenly amplified genomic DNA. Not decidable: the source of the
  DNA, and a minor contribution of unspliced nuclear RNA or of UTRs missed by the CDS-only models at single loci.

### Empirical null, thresholds and false-positive rates (R2-07, R3-17; `egg_null_*.tsv`)

- Rule: the exon structure of every WBPS19 gene (introns capped at 1 kb) placed 20 times at random (seed 20261211)
  in intergenic space >= 2 kb from every WBPS19 gene and every OAF locus of `family_loci.tsv`, off rDNA / mtDNA-like
  regions (minimap2 of *Taenia* rRNA / *T. solium* mtDNA; plus contigs scaffold_02185 and contig_01891) and >= 50 bp
  from gaps; 249,340 placements; statistic = unique (NH:i:1) fragments touching the exons.
- 77 % of placements get 0 fragments; q99 = 3,904 / 3,694 over all lengths, 1,498–7,198 by exonic-length class.
  Variants (q99, all lengths): >= 10 kb 3,531 / 3,460; contiguous windows 3,767 / 3,464; top 1 % trimmed
  2,904 / 2,673. Primary = >= 2 kb, structure-matched, untrimmed (variants move the threshold < 30 %; the hotspots a
  trimmed null would drop are DNA-like and are the background a gene must beat). Adding the local test
  (exon vs own introns + 2-kb flanks) to the count does not lower the threshold (`t_joint_fpr01` ≈ q99).
- False-positive rate on the null (`egg_null_fpr.tsv`, all lengths): old flag 19.6 / 19.5 % per library, 31.1 %
  either, 8.0 % both; >= 5 / 10 / 20 unique fragments: 17.6–18.2 / 16.8–17.5 / 16.0–16.8 % per library,
  29.0 / 28.0 / 26.9 % either, 6.8 / 6.3 / 5.9 % both; calibrated rule 1.0 % per library, 0.21 % both.
- Spliced threshold S = 1 unique fragment on an annotated intron: expected background genes 0.86 per library
  (95 % upper bound from 0 / 199,791 random GT..AG pairs; `egg_spliced_threshold.tsv`). The gDNA control has no
  fragment on any annotated intron. Cross-sample contamination (index hopping) is not covered by this estimate.
- Validation (`egg_local_test_validation.tsv`): clean cyst genes with TPM >= 10 pass the local test in >= 95 % and
  are spliced in 85–87 %; in the gDNA control 7.5 % of genes pass the local test and none is spliced.

### Classes (`egg_evidence_class_definitions.tsv`, `egg_evidence_genes.tsv`, `egg_evidence_summary_counts.tsv`)

a spliced in both libraries and exon coverage above background in both (3 genes); b1 spliced in both, exon not
above background (260); b2 spliced in one library (623); c1/c2 unspliced coverage above background in both,
multi-/single-exon (35 / 7); d unspliced coverage above background in one library (347); e1 coverage not above local
background (8); e not above background (11,034); f not assessable (150). Old flag: 5,335 genes in either library,
1,728 in both. Spliced RNA in both libraries (a + b1): 263 genes; in >= 1 library: 886. Of the 3 class-a genes only
TSOL18 has an mRNA-like spliced fraction (0.26 / 0.62); TsM_000093600 and TsM_001085300 reach class a with 2–5
spliced fragments on thousands of unspliced fragments. Classes c and d (unspliced coverage) are weak and cannot be
separated from the DNA background. Contamination: 0 of 3,492,131 re-mapped exon read pairs of classes a–d score as
well on pig/human as on parasite targets (only the 1,275 genes of classes a–d were re-mapped); flags (mismatch excess
in eggs or a high-identity host homologue; `egg_contamination_summary.tsv`): 147 of those 1,275 screened genes, 129 of
the 886 genes with spliced evidence, 673 of all 12,467 genes (the 526 flags outside classes a–d rest on mismatch rate
and host homology only); no gene is reclassified because of a flag. Sets (old either / both -> classes): 34 pre-revision OAF genes 15 / 8 -> a 1, b1 4, b2 2, d 1,
e 26; 18 oncA-like 6 / 2 -> b2 1, e 17; 356 adhesome 168 / 59 -> a 1, b1 6, b2 13, c 2, d 12, e1+e 318, f 4;
217 surface candidates 96 / 33 -> a 1, b1 5, b2 7, c 2, d 6, e1+e 196; the 14 former Tier-1 genes (round-0 candidate
tiers, withdrawn in round 1; frozen list `results/integrated/superseded_round0/candidate_tiers.tsv`) -> 8 keep a class
above e (a 1, b1 4, b2 2, d 1). The statement "96 / 217 surface candidates are egg-detected, no enrichment" (R2-42) is
withdrawn: the old flag has a 20–31 % false-positive rate on intergenic DNA.

### OAF / oncA-like loci (R2-08; `egg_evidence_family_loci.tsv`)

71 OAF loci (curated or locus model): a 1 (L050 TSOL18), b2 3 (L014, L079 TSOL16A, L084), d 2 (L021, L039), e 65.
WBPS models at the loci (31): a 1, b1 2 (TsM_000334200, TsM_000120000: spliced on the WBPS 3' intron that the curated
model replaced), b2 2, d 1, e 25. Junctions outside both models on the gene strand: TSOL18 3011–3084 (314 / 126),
TSOL16A 5801–5879 (2 / 183), L084 1810–1901 (11 / 485), O162 (no gene model) 9138–9215 (216 / 3,047) and
9313–9883 (45 / 1,354), O175 5509–5598 (4 / 103). Tso31: 0 fragments. oncA-like: 1 b2, 17 e.

### Detection power (`egg_detection_power.tsv`, `fig_egg_evidence.png`)

mRNA-equivalent depth matched on spliced fragments: ~76,000 / 90,000 fragments per library (upper bound, all
CDS-exon fragments: 4.6 / 5.1 M). Poisson: >= 1 spliced fragment with 50 / 95 % probability at 15 / 63 TPM (1,000 nt)
and 36 / 157 TPM (300 nt) in rep1; both libraries at 95 %: 71–178 TPM. With the observed over-dispersion (NB
phi = 1.99) 95 % needs > 1,800 TPM. Exon coverage above background needs ~23,000–54,000 TPM. Thinned cyst
libraries: spliced in one library for 43–71 % of genes at 10–20 TPM, 75–93 % at 50–100 TPM and >= 84 % above 100 TPM; class a never at
spliced-matched depth. Zero reads: upper 95 % bound 63–76 TPM (300 nt) to 14–16 TPM (2,000 nt) under Poisson.
Caveats: 2 eggs per library, 3' bias, CDS-only models, non-activated stool eggs of unknown maturity.

### DE definitions and designs (R3-18, R3-19, R3-20)

- R3-19 (`de_call_comparison.tsv`): the thresholded test keeps 0–31.5 % of the old calls per contrast (e.g. PRE_TApos_vs_NC 655 -> 167, scolex_vs_vesicular 520 -> 40, racemose_vs_vesicular 91 -> 1); 2 calls (TApos_vs_TAneg_at_PRE) are new; s-values
  (no threshold) call more. New columns of `de_results.tsv`: `pvalue_lfc1`, `padj_lfc1`, `svalue`; existing columns
  unchanged except a numerical ashr difference in POST_vs_EV_adjTA (|dLFC| <= 0.047, 1 old-rule call; seed now fixed).
- R3-18 (`activation_response*.tsv`): activation_responsive = union-BH padj < 0.05 (one BH over all gene x contrast
  tests) in the |LFC| > 1 test for >= 1 of PRE_TA-/+_vs_NC, EV_TA-/+_vs_PRE_TA-/+, POST_TA-/+_vs_EV_TA-/+;
  taurocholate flag separate; LRT ~group vs ~1 as companion. Genome (9,986 tested) / adhesome 356 / surface 217:
  old 5-contrast rule 1,128 / 38 / 29; old rule on 15 contrasts 2,193 / 74 / 51; new 276 / 11 / 8; TA 12 / 1 / 0.
  Descriptive of an in-vitro culture series of pooled cysts. Module 08 should read `activation_response.tsv`
  (`activation_responsive`, `activation_direction`, `taurocholate_responsive`).
- R3-20 (`de_pairing_evidence.tsv`, `de_pairing_sensitivity.tsv`): pairing not verifiable from paper, supplement,
  GEO or BioSample; manifest `pairing_unit_verified = no`. Unpaired (primary) 520 / 40 calls (old rule /
  thresholded); paired under all 6 assignments 899–973 / 160–190, overlapping 493–509 of the 520 with 100 % sign
  agreement; the replicate-number assignment is not special.

### Host decoys and racemose contrasts (R3-21)

Index `salmon_wbps19_hostdecoy` (step 14): WBPS19 mRNA (unchanged names) + pig and human Ensembl 116 cDNA + ncRNA +
human 45S rDNA + 50 *Taenia* rRNA records + *T. solium* mtDNA as targets (origin map `.origin.tsv`), WBPS19 genome as
decoys, `-k 31`. The nine cyst-type runs were re-trimmed (fastp, same parameters; read counts identical to the
original run for all nine) and re-quantified at full depth with the same salmon settings; a re-run of racemose r1
with the original index reproduces the original quantification exactly (noise floor 0 genes changed). The other 24
libraries were compared on their 2 M-pair subsamples (both indices, `-l A --validateMappings` without bias models).
Parasite TPM is re-normalised over parasite transcripts.

- Effect (`host_decoy_summary.tsv`): 0.21–0.38 % of the parasite-mRNA reads of the full-depth cyst-type runs move to
  the added targets; in racemose r1 4.05 M reads go to human targets (mapping rate 17.4 % -> 41.4 %, also 3.3 M to
  parasite rRNA) but only 0.22 % of its parasite-mRNA reads move. Per run 10–16 genes (>= 10 reads) lose > 10 % of
  their reads; 6 of them in every full-depth run are gene models that resemble *Taenia* rRNA / mtDNA (TsM_000113400,
  TsM_000113500, TsM_000295300, TsM_000335100, TsM_000335200, TsM_000401000; minimap2 >= 100 bp, >= 75 % identity)
  and lose ~100 % to the added PARASITE rRNA/mtDNA targets, not to host. The remaining 4–10 genes per run carry small
  counts and have no detectable sequence match to the pig/human targets (`host_decoy_gene_summary.tsv`, columns
  `best_hit_*`). No adhesome, OAF or oncA-like gene loses > 10 % in any full-depth run; one adhesome gene
  (TsM_000992900) loses 14 % in one 2 M subsample (SRR32203150). Egg subsamples: 2.0–2.7 % of the (few) parasite
  reads move, mostly to mtDNA.
- Racemose contrasts (`de_racemose_sensitivity.tsv`; reference = the calls of `de_results.tsv`): of the 148
  racemose-vs-vesicular genes (padj < 0.05), 136 (91.9 %) survive with the host-augmented index, 121 (81.8 %) without
  racemose r1, and 119 (80.4 %) with both changes, all with the same sign; the thresholded test (|LFC| > 1) calls 1
  gene with all replicates and 17–21 without r1. The pig-only scolex-vs-vesicular contrast moves by a similar amount
  with the new index (1,083 / 1,167 = 92.8 % survive), so the host-augmented index changes calls near the threshold
  without a host-specific signal. The re-fit in 19_de_designs.R (rows `original_index`) differs from
  `de_results.tsv` by 0–6 genes per contrast and rule because these variants import only the cyst-type runs: tximport
  takes the length of a gene with zero abundance in a run from the other imported runs, so the length offsets of such
  genes (3,493 for the nine runs) differ from the 33-run import of step 04. With the import of step 04 the re-fit equals
  `de_results.tsv` exactly (rows `original_index_33run_import_as_step04`; column `import_note`).
- Recommendation: keep `de_results.tsv` on the original index (no material change from host decoys). The racemose
  contrasts remain host-confounded by design (human vs pig tissue, one replicate with 12 % human reads, n = 3 vs 3);
  decoys cannot remove that confound. Keep them only as flagged, descriptive rows (`inference` column) and do not use
  them in any table that supports a claim about parasite biology.

## Disk

- `data/rnaseq/` totals about 150 GB (153,403 MiB; `du -s --block-size=1M data/rnaseq/*`, measured 2026-12-12):
  - `fastq/`: raw FASTQs, 115,832 MiB (gz), kept;
  - `hisat2/`: 18,008 MiB (splice-evidence BAMs of the splice-evidence analysis, `README_splice_evidence.md`);
  - `screen/`: contamination-screen subsamples, 8,226 MiB;
  - `index/`: 6,544 MiB (`salmon_wbps19_decoy` 566, `salmon_screen` 2,981, `salmon_wbps19_hostdecoy` 2,979 + origin map 20);
  - `egg_calibration/`: 2,677 MiB (genome partition `reference/` 1,876, fragment arrays, null placements, gDNA BAM 156,
    salmon contamination screen 197, pre-revision snapshot of `de_results.tsv` 5);
  - `host_decoy/`: 1,247 MiB (full-depth cyst-type quantifications 341, 2 M-pair subsample quantifications 906);
  - `est/` 522, `ref/` 308, `salmon/` 23, `fastp/` 19 MiB.
- Trimmed FASTQs are deleted after quantification and can be regenerated with fastp.
- The transient peak was about 195 GB, reached during parallel `fasterq-dump`
  decompression.

## Provenance note on downloads

ENA (`ftp.sra.ebi.ac.uk`) reset connections repeatedly during the run, at about 0.5 MB/s per
connection. One resumed ENA transfer failed its md5 check and was discarded. All 33 runs were
therefore obtained by the NCBI fallback:

- the `.sra` md5 was verified against NCBI SDL;
- spot counts were verified to equal the ENA `read_count`;
- the two large egg runs were streamed and their mate names checked pairwise.

`02c_spotcheck_vs_ena.sh` compares the first 100k reads of each mate with the ENA FASTQ.
Over two passes, 45 of 66 mates (29 of 33 runs) were compared and every one was identical,
with 0 mismatches (`data/rnaseq/meta/ena_spotcheck_union.tsv`). Mates where ENA was
unreachable are recorded as `not_compared`. Four runs could not be compared at all:
SRR28956998, SRR32203149, SRR32203158 and SRR32203159. They rest on the NCBI md5 and
spot-count checks alone. The ENA URLs and md5s stay in the manifest. The md5s of the FASTQs produced
locally are in `data/rnaseq/fastq/<run>/<run>.produced_fastq.md5`.

## Limitations (for Methods/Discussion)

1. **No oncosphere-only or activated-oncosphere sample exists.** Two libraries made from 2 stool-derived eggs each
   are the closest proxy. They contain the embryophore and egg-shell envelope as well as the
   oncosphere, and the eggs' maturity is unknown (stool eggs hold non-activated oncospheres; the TSO45/TSOL cDNAs
   came from activated oncospheres). About 1.5 % of their reads reach parasite gene models, but < 1 % of those
   fragments are spliced: the parasite signal is dominated by a DNA-like background, and the mRNA-equivalent depth
   is ~76,000–90,000 fragments per library. Salmon TPM and "detected" counts in the egg libraries measure mostly
   background (replicate Spearman 0.35). Only spliced reads on annotated introns are evidence of egg transcription;
   see the calibrated classes and the detection power above.
2. **No adult/proglottid RNA-seq exists.** The GSE175668 "proglottid" run is genomic DNA.
3. **Small n per group.** Eggs n = 2, the China cysticercus n = 1, the cyst-type study n = 3 per group
   (with one racemose outlier), and the activation study n = 3 pools of 4 cysts per group.
   Inferential DE is limited to the activation and cyst-type studies.
4. **Cross-study comparisons are confounded.** Study, lab, platform (BGISEQ / NextSeq / HiSeq), read
   length (75–150 bp), library chemistry (SMART-Seq2 / stranded polyA / rRNA-depleted
   unstranded), host (human vs pig) and geography (Zambia, Peru, China) all differ between
   studies. Cross-study TPM summaries and tau are descriptive only.
5. **Gene models.** The WBPS19 PRJNA170813 annotation comes from the 2013 Mexican-isolate genome
   project. Its models are CDS-only, without UTRs, so reads overlapping UTRs or mis-modelled exons
   fail salmon's alignment score, and UTR-located spliced reads (e.g. the TSOL16A 3'-UTR intron) are not counted by gene-level salmon.
   Salmon also collapsed 8 identical-sequence gene pairs.
6. **Reference assembly.** Reads were mapped to the WBPS19 PRJNA170813 assembly. That is not the
   assembly that some source studies used: GSE288552 used GCA_001870725.1, and GSE84086 used the
   Chinese genome. The isolates (Peru, Zambia, China) also differ from the Mexican reference,
   which lowers mapping rates.
7. **Cyst-type libraries are dominated by parasite rRNA** (40–55 %) because the rRNA-depletion
   probes are human/mouse/rat. The effective mRNA depth is about 7–10 M fragments per library.
   Racemose tissue also carries host RNA: 12 % human in one replicate; racemose vs pig-derived contrasts are
   confounded with host (see "Host decoys and racemose contrasts").
8. **The antigen gene IDs come from a quick sequence search** in a previous audit. TsM_000847900 is
   a Taeniidae-antigen (IPR008860) family member that is highest in metacestodes, not an
   oncosphere-specific gene.
9. **Activation responses** are descriptive of an in-vitro culture series of pooled cysts (n = 3 pools of 4 cysts per
   group; source animals not recorded), not stage calls in a host.
10. **Scolex / bladder-wall pairing** is not verifiable from public records; paired results are sensitivity only.
11. **Egg evidence scale.** Only spliced reads are evidence of egg transcription. On the genome-wide WBPS19 scale only
    annotated (CDS-only) introns count, so UTR splicing (e.g. TSOL16A's 3'-UTR intron) is invisible there; for the 95
    family units the class is counted on the selected gene model's coding + UTR introns (step 31, final integration;
    the coding-only class is reported beside it). Single-exon models cannot be scored on either scale. K of
    `spliced_replicated_strong` was chosen after inspecting the ladder (rule stated above; full ladder reported).
    Cross-sample contamination between the two egg libraries is not covered by the spliced background estimate.

## Final integration: egg splice evidence on the selected gene models (review S-006; step 31)

The calibrated classes of revision round 1 count spliced fragments on the introns of the WBPS19 models. For TSOL18 that
model is wrong (it reads through the true stop), and 94 % of its headline count (4,008 of 4,279 fragments) lies on
junction 3007-3084, which the curated 130-aa model places in the 3' UTR; TSOL16A's model lacks its 3'-UTR intron
(185 fragments). Step 31 therefore counts every family unit (95 rows of the gene-model team's round-2 table) on its
SELECTED model: (a) coding introns, (b) UTR introns of the same transcript (2-kb windows beyond the stop / before the
start, truncated at the next same-strand gene; canonical on the gene strand; >= 2 unique fragments in >= 1 library;
one per overlapping set), (c) other junctions (listed, not classed). The class `egg_rna_evidence_selected_model` is
assigned on the distinct fragments over (a) + (b) with the unchanged S = 1 and K = 5; `class_coding_introns_only`
stands beside it. The rule, written and hashed before any count, is `docs/r2_egg_splice_rule.md` (DEVIATIONS at its
end). Inputs are caches only (step-10 junction tables, the splice-evidence junction table, the gene-model tables).
`egg_rna_evidence` and `egg_evidence_class` keep their meaning (WBPS19 introns, genome-wide); family statements use
the selected-model class. Module 14 uses `egg_evidence_class_selected_model` for the family genes. Tests:
`tests/test_egg_splice_selected_models.py` (fixture, every rule branch). Previous versions of the changed tables:
`results/expression/superseded/r2_egg_wbps19_introns/`.
