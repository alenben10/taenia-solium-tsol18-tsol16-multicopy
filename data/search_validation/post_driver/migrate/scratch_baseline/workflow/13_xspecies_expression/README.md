# Module 13: cross-species stage expression of the oncosphere-antigen family (referee point R2-50)

No *T. solium* oncosphere, activated-oncosphere or adult RNA-seq exists. This module quantifies the public
oncosphere and other-stage RNA-seq of four cestodes whose WBPS19 genomes are already in the study, describes the
stage of expression of their OAF / oncA-like members and adhesome genes against a genome-wide baseline, adds
gene-model-independent locus counts, and maps the evidence back to *T. solium* genes through HOGs.
Numbers are in `results/xspecies_expression/SUMMARY.md` and the tables it cites.

## Re-run

```bash
cd <repo root>
nohup bash workflow/13_xspecies_expression/run_all.sh > data/xspecies_expression/logs/run_all.log 2>&1 &
```
Environment: `$(conda info --base)/envs/adhesome-quant` (versions in `workflow/06_expression/VERSIONS.txt`:
salmon 1.10.3, fastp 1.4.0, sra-tools 3.4.1, HISAT2 2.2.3, samtools 1.23, seqkit 2.14.0, pigz 2.8, aria2 1.37.0,
R 4.3.3 + tximport 1.30.0 + DESeq2 1.42.0 + ashr 2.2.63, Python 3.11 + pandas/numpy/scipy/matplotlib/pysam).
Every CPU step runs through `workflow/06_expression/slots.py` with 2 threads (1 for single-threaded steps);
downloads need no slot. Every step is idempotent (markers), so an interrupted run is resumed by re-running.

| Step | Command | Output |
|---|---|---|
| metadata | `00_fetch_metadata.sh` | `data/xspecies_expression/meta/` (ENA filereports per run and per BioProject, NCBI runinfo, SRA experiment XML, BioSample XML, DDBJ JSON, genome-assembly strain/isolate, paper full texts), `manifests/xspecies_ena_filereport.tsv` |
| sample sheet | `python3 -I build_samples.py .` | `manifests/xspecies_samples.tsv`; aborts if any quoted archive text, organism, layout, ENA/NCBI spot count or paper read count (= 2 x spots) disagrees |
| references | `01_prepare_refs.sh [TAG..]` | `data/xspecies_expression/ref/<tag>/` (WBPS19 mRNA FASTA, md5 check of FASTA/genome/GFF3 against the WBPS19 CHECKSUMS, `tx2gene.tsv`, `tx2gene_check.tsv`), `index/salmon_<tag>` (decoy-aware, k 31), `index/hisat2_<tag>` (tmul, egra, emul) |
| download + cap | `02_download_cap.sh RUN..` | NCBI SDL -> SRA ODP bucket `.sra` (aria2c), md5 = SDL md5, spot count (`vdb-dump --info`) = ENA `read_count`; `fastq-dump --split-spot -Z -X 30000000` streamed into two `pigz -1` files with pairwise mate-name check; `.sra` deleted; `fastq/<run>/.provenance.tsv` |
| trim + quant | `03_trim_quant.sh RUN..` | fastp and salmon exactly as module 06; kept raw FASTQ cut to the first 10,000,000 pairs (`KEEP_PAIRS`) |
| HISAT2 genome BAMs | `04_hisat2_loci.sh RUN..` | first 10 M pairs, `--max-intronlen 20000 --no-unal`, no annotation; genome-mapped fragments, idxstats and the GENOME-WIDE sorted BAM + index (`data/xspecies_expression/hisat2/<run>.genome.bam`, marker `<run>.genome.done`), kept so that any locus can be counted without re-alignment |
| driver | `[MODE=quant\|hisat2] lane.sh NAME RUN..` | MODE=quant: steps 02-03 run by run; MODE=hisat2: step 04 (run after all quantifications, the brief's priority order); two lanes each in `run_all.sh` |
| matrices | `Rscript 05_tximport.R .` | `<tag>_gene_tpm.tsv`, `<tag>_gene_counts.tsv`, `<tag>_salmon_collapsed_identical.tsv`, `hmic_deseq2.tsv`, `R_sessionInfo_05_tximport.txt` |
| QC + fetch log | `python3 -I 07_qc_fetchlog.py .` | `qc_summary.tsv`, `run_correlations.tsv`, `manifests/xspecies_fetch_log.tsv` |
| locus counts | `python3 -I 06_locus_counts.py . [family_loci.tsv] [family_loci_r1_additions.tsv]` (after 07) | union of the two locus files keyed on coordinates, counted on the genome BAMs: `locus_counts.tsv`, `locus_junctions.tsv`, `locus_stage_summary.tsv`, `locus_calls_by_revised_class.tsv`; genome-wide gene baseline measured the same way (featureCounts on the same BAMs): `genome_genes_hisat2_stage_summary.tsv`; `locus_featurecounts_crosscheck.tsv` (pysam vs featureCounts at the loci) |
| stage analysis | `python3 -I 08_stage_analysis.py . [--members F] [--onca F] [--adhesome F] [--loci F] [--loci-additions F]` | `<tag>_gene_stage_summary.tsv`, `family_members_by_stage.tsv`, `adhesome_by_stage.tsv`, `family_calls_by_subfamily.tsv`, `family_calls_by_locus_subfamily.tsv`, `family_calls_by_revised_class.tsv`, `family_vs_baseline.tsv`, `inputs_used.tsv`, `emul_published_check*.tsv`, `tsol_orthologue_stage_evidence.tsv`, `tsol_stage_evidence_digest.tsv`, `tsol_named_orthogroup_comembers.tsv`, `family_orthogroups_by_species.tsv`, `definitions.tsv`, `fig_family_stage_data.tsv` |
| egra library check | `python3 -I 11_egra_library_composition.py .` (slots 2) | `egra_library_composition.tsv`, `egra_library_top_sequences.tsv`, `manifests/xspecies_aux_sequences.tsv` (2 NCBI mitogenomes fetched by the script) |
| figure | `python3 -I 09_figure.py .` | `fig_family_stage_heatmap.png/.pdf` (from `fig_family_stage_data.tsv`) |
| summary | `python3 -I 10_summary_tables.py .` (after 11) | `summary_tables.md`, `SUMMARY.md` (text + tables rendered from the result TSVs) |
| sample-sheet curation | `build_samples.py` (CURATED dict) | stage labels with archive field + exact text, paper section/table |

**Revised family membership.** The membership tables are inputs (round-0 schema with `best_subfamily_hmm` and the round-1
schema with `family_class`/`full_hmm_best` are both read; the md5s used are written to `inputs_used.tsv`). To apply a
revised list, re-run only `08_stage_analysis.py` (with `--members/--onca/--loci` pointing to the new files),
`09_figure.py` and `10_summary_tables.py`; a revised LOCUS list is applied by re-running `06_locus_counts.py` with the new
locus files (no re-alignment: the genome-wide BAMs are kept), then 08-10; all outputs are
keyed on `gene_id` (comparator) and `tsol_gene_id` / `gene_id` (*T. solium*).

## Parameters

- Cap: first 30,000,000 read pairs of a run (`CAP`); smaller runs in full. Pairs available / used per run are in
  `qc_summary.tsv` and `manifests/xspecies_fetch_log.tsv`.
- fastp `--detect_adapter_for_pe --trim_poly_g --cut_tail --cut_tail_window_size 4 --cut_tail_mean_quality 20
  --length_required 31 -w 2 -z 1`; salmon index transcripts + whole genome as decoys `-k 31`; salmon quant
  `-l A --validateMappings --gcBias --seqBias -p 2`; tximport `countsFromAbundance = "lengthScaledTPM"`.
- HISAT2 index `hisat2-build --seed 11`; alignment of the first 10 M pairs; R `set.seed(1)`; seqkit is not sampled
  (head only), so no other seeds are involved.
- Locus set (step 06): union of `results/antigen_family/family_loci.tsv` (268 tmul/egra/emul rows, round-0 columns plus
  the round-1 classes `family_class_r1`, `in_final_OAF_set`, `named_type_call_r1`, `canonical_small_antigen_r1`,
  `nearest_named_type_r1`) and `family_loci_r1_additions.tsv` (87 tmul/egra/emul rows; `family_class`, `named_type_call`, ...
  copied into the same `*_r1` columns), keyed on coordinates (`locus_key`); both files are arguments.
- Genome-wide baseline for the loci: featureCounts 2.1.1 `-F SAF -p --countReadPairs -O -M --primary -s 0 -T 1` on the same
  BAMs over the exons of every WBPS19 protein-coding gene (transcripts of `tx2gene.tsv`); FPM with the locus denominator;
  same rule as the loci. Cross-check of the two counting implementations at the loci (`locus_featurecounts_crosscheck.tsv`):
  identical for most locus x run rows; featureCounts is never higher and is lower mainly at near-identical copy arrays
  (e.g. the tmul 18K array), where a pair whose mates have primary alignments on different copies is counted at both loci
  by the locus rule but once by featureCounts.
- Interpreter: run the Python steps with the env's python (`$(conda info --base)/envs/adhesome-quant/bin/python3`, pandas
  3.1.2; `run_all.sh` puts the env first in PATH). With another pandas (e.g. base anaconda 2.3.3) the values are the same
  but some floats in `hmic_gene_stage_summary.tsv` / `adhesome_by_stage.tsv` are printed with more digits.
- Descriptive calls (`definitions.tsv`): expressed = stage mean >= 1 TPM; oncosphere-enriched = oncosphere stage
  >= 1 TPM and log2((TPM_onc + 1) / (max other stage + 1)) >= 1; sensitivity at 4- and 8-fold. Runs with < 1 M
  salmon-assigned fragments are excluded from stage means and calls but kept (and marked) in every table.
- HOG level for the map back: tmul N10 (Taenia), emul/egra N7 (Taeniidae), hmic N6 (H. microstoma + Taeniidae),
  OrthoFinder `data/orthology/orthofinder/run/Results_ultrasens`.

## Run log of this execution

Run 2026-12-11/12 on the shared host. Driver history: lanes were first started with HISAT2 interleaved, then
restarted (idempotent; no finished work lost) with HISAT2 deferred; the first HISAT2 attempt failed because the
hisat2 wrapper cannot read process-substitution FIFOs and was rerun with the kept FASTQ files directly.
`fastq-dump` output compression was changed from `pigz -6` to `pigz -1` after the first run (SRR5032914); the
compression level does not change the reads.

Fix-back C wave 2 (2026-12-12): the 14 tmul/emul/egra runs were re-aligned from the kept first 10 M pairs with the same
HISAT2 command and the genome-wide BAMs are now kept (`04_hisat2_loci.sh`, two lanes `G1`/`G2` of `lane.sh`, logs
`data/xspecies_expression/logs/lane_G*.log`). Compared with the first alignment: the genome-mapped-fragment denominators of all
14 runs and the idxstats/summaries of 11 runs are byte-identical; in the three emul oncosphere runs 1-2 pairs moved between
"concordantly 1 time" and ">1 times" and 4-6 alignments moved on `pathogen_EmW_scaffold_07` (HISAT2 multi-mapper resolution
with `-p 2`). The counts at the 268 previously counted loci (`locus_counts.tsv`, `locus_junctions.tsv`,
`locus_stage_summary.tsv`, round-0 columns) are byte-identical to the first hand-back. Steps 06, 08, 09 and 10 were then run
twice with byte-identical outputs (all files of `results/xspecies_expression/` and the featureCounts tables); exact commands:

```bash
export PATH=$(conda info --base)/envs/adhesome-quant/bin:$PATH OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
R=<repo root>; W=$R/workflow/13_xspecies_expression; SLOTS="python3 $R/workflow/06_expression/slots.py"
MODE=hisat2 bash $W/lane.sh G1 SRR5032912 SRR5032913 SRR5032915 SRR5032916 DRR030366 SRR15522579
MODE=hisat2 bash $W/lane.sh G2 SRR5032914 SRR5032917 SRR5032918 DRR030365 DRR030368 DRR030369 DRR030367 SRR15522578
python3 -I $W/build_samples.py $R                                   # adds paper_link / paper_link_evidence
$SLOTS 1 -- python3 -I $W/06_locus_counts.py $R $R/results/antigen_family/family_loci.tsv \
    $R/results/antigen_family/family_loci_r1_additions.tsv
$SLOTS 1 -- python3 -I $W/08_stage_analysis.py $R
$SLOTS 2 -- python3 -I $W/11_egra_library_composition.py $R
$SLOTS 1 -- python3 -I $W/09_figure.py $R
python3 -I $W/10_summary_tables.py $R
```

## Disk

`data/xspecies_expression/` after fix-back C wave 2: 48 G by `du -sh` (GiB; 50.9 x 10^9 bytes). It holds references and
the HISAT2 indices, salmon output, fastp reports, the first 10 M raw pairs of every run (gzipped, 34 G), the genome-wide
HISAT2 BAMs of the 14 tmul/emul/egra runs with indices (14 G), featureCounts tables, the two NCBI mitogenomes of step 11 and
metadata. Removed to stay within the budget: the salmon indices (2.85 G; rebuilt idempotently by `01_prepare_refs.sh`, needed
only for a full re-quantification, which re-downloads the runs anyway because only 10 M pairs per run are kept) and the
superseded OAF-locus BAMs. `.sra` objects and trimmed reads are deleted after use.

## Round 2 (S3-18)
`family_vs_baseline.tsv` has no p-value column any more and `definitions.tsv` defines "oncosphere-enriched" once (two-fold
over every other stage; one library per stage; descriptive, not a tested difference; egra = "expressed in activated
oncospheres"; tmul oncospheres are hatched). `10_summary_tables.py` was changed accordingly (egra loci are "higher in the
activated oncosphere library", never "enriched"). The source change in `08_stage_analysis.py` is NOT applied (the file was
being changed by another team at 13:38 on 12 Dec): it is in
`reviews/round2/implementation/team_models_comparative_parts/patches/s3-18_08_stage_analysis.patch`; until it is applied, a
re-run of 08 brings the Fisher column back. The two tables were brought to the patched state by
`.../patches/s3-18_apply_to_tables.py`; pre-change copies are in `results/xspecies_expression/superseded/`.
