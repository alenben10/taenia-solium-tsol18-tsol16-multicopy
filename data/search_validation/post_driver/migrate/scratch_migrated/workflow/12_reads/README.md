# workflow/12_reads — read-based copy number and isolate variation (entry point)

Public *Taenia solium* whole-genome reads are mapped to the WBPS19 assembly (PRJNA170813, contig names and
coordinates unchanged) plus the mitogenome NC_004022.1. From the alignments the work package measures
(1) where the reads come from, (2) how they map, (3) read-depth copy number of the oncosphere-antigen family
(OAF), the oncA-like genes and the genome as a whole, and (4) read-backed variation genome-wide and at the
family loci, with (5) the limits of each measurement. Referee items: R1-08, R2-24, R2-29.

This file is the single entry point. Methods, parameters, reasons and results are in four detailed READMEs:

| part | scripts | detailed README | headline note(s) in `results/read_based/` |
|---|---|---|---|
| provenance, reference, download, QC, mapping, host DNA (agent A) | 00-09 | [README_mapping.md](README_mapping.md) | (in README_mapping.md) |
| read-depth copy number (agents B, B2) | 10-19 | [README_depth.md](README_depth.md) | `validation_notes.md` (round-1 `depth_headlines.md`: moved to `superseded_round1/` in the final integration) |
| genome-wide variants, diversity, sample identity, mitogenomes (agent C1) | 20-27 | [README_variants_genomewide.md](README_variants_genomewide.md) | `variants_genomewide_headlines.md`, `sample_identity_notes.md` |
| variants at the antigen-family loci (agent C2) | 30-39 | [README_variants_family.md](README_variants_family.md) | round-1 `variants_family_headlines.md`: moved to `superseded_round1/` (final integration) |
| variant figure, output index, this README, audit (agent F) | 28, 29 | this file; `AUDIT_rerun.md` | round-1 `fig_read_variants_caption.md`: moved to `superseded_round1/fig_read_variants_caption.round1.md` (final integration) |

Re-runnability audit: [AUDIT_rerun.md](AUDIT_rerun.md). Output index with md5s: `manifests/reads_outputs.tsv`.
Agent B2 was still regenerating scripts 10-19 and the depth tables while this file was written; where this file
and README_depth.md disagree about scripts 10-19, README_depth.md wins.

## 1. Inputs

| input | path | origin |
|---|---|---|
| WBPS19 genome | `data/genomes/raw/wbps/taenia_solium.PRJNA170813.WBPS19.genomic.fa.gz` | repository data (module 01) |
| WBPS19 annotation / proteins | `data/annotation/raw/wbps/taenia_solium.PRJNA170813/*.WBPS19.{annotations.gff3,protein.fa}.gz` | repository data |
| BUSCO odb10 / odb12 tables | `data/assembly_qc/tsol_wbps.metazoa_odb1{0,2}/.../full_table.tsv` | repository data |
| curated family loci | `results/antigen_family/{family_loci.tsv,tsol_curated.gff3,tsol_curated.faa,proteome_oncA_like.tsv}` | module 10 |
| other T. solium assemblies | `data/antigen_family/genomes_tsol/{tsol_wbps,tsol_mex,tsol_hua,tsol_pun}.fa` | module 10 |
| published antigen sequences | `data/antigen_family/refseqs/published_{records.tsv,records.fna,cds.fna}` | module 10 |
| Taenia / human rRNA references | `data/rnaseq/ref/host/{Taenia_rRNA.fa,Hsapiens_45S_rDNA_U13369.fa}` | RNA-seq module |
| orthogroups | `results/orthology/tsol_gene_orthology.tsv` | orthology module |
| reads | NCBI SRA public cloud bucket (fetched by `02_download.sh`) | network |
| NC_004022.1 | NCBI E-utilities via plain `curl` (no EDirect), fetched by `02_reference.sh` | network |
| mito comparison genomes / Nakao 2002 cox1+cytb, PhiX174 | NCBI efetch via plain `curl` by accession (`08_fetch_aux_sequences.sh`; accessions, URLs, md5 in `manifests/reads_aux_sequences.tsv`) | network |
| host genomes | Ensembl release 116 pig / human (fetched by `05_host_screen.sh index`) | network |

Runs used (labels as in all tables): SRR524725 Mexico TsM Illumina GA IIx 2x74; SRR646564 Peru HiSeq PE and
SRR650708 Peru HiSeq mate-pair (one BioSample, one genotype; 30 M-pair subsamples); 454 runs SRR522868 (Mexico GS20,
~104 bp), SRR522869 (Mexico Titanium), SRR644531 (Peru, second genotype); SRR14668031 Zambia MiSeq (0.43x; mito
only). The isolate labels in SRA/BioSample conflict with each other and with the 2015 paper; see
`reads_provenance.tsv` (column `conflicts`) and `sample_identity_notes.md`.

## 2. Environment

One conda env, `adhesome-reads` (conda-forge + bioconda, libmamba solver). Do not install into it.

```bash
# create from the pinned spec (or: bash workflow/12_reads/00_env.sh, which also writes the lock files)
conda env create --solver libmamba -f workflow/12_reads/environment.yml
# exact rebuild on linux-64 from URLs + md5 of every package
conda create -n adhesome-reads --file workflow/12_reads/environment.explicit.txt
# re-export the locks after a change (00_env.sh does this)
conda env export -n adhesome-reads > workflow/12_reads/environment.lock.yml
conda list -n adhesome-reads --explicit --md5 > workflow/12_reads/environment.explicit.txt
```

Files: `environment.yml` (hand-written, pinned to the solve), `env_spec_unpinned.yml` (the original unpinned
request), `environment.lock.yml` (`conda env export`), `environment.explicit.txt` (URLs + md5),
`manifests/reads_tool_versions.tsv` (package version, build, channel, and the version the tool itself reports).

Main tools: samtools / bcftools / htslib 1.24, mosdepth 0.3.14, fastp 1.4.0, sra-tools 3.4.1, minimap2 2.31,
freebayes 1.3.10, BLAST 2.17.0, seqkit 2.14.0, Python 3.11.18 with numpy 2.4.6, pandas 3.1.2, scipy 1.17.1,
statsmodels 0.15.0, matplotlib 3.11.2, pysam 0.24.1, pyfaidx 0.9.4.

**Version-string mismatches (verified 2026-12-12):**
* **bwa-mem2**: the bioconda package is `bwa-mem2=2.3` (build he70b90d_0; `conda list -n adhesome-reads bwa-mem2`),
  but the installed binary reports `2.2.1` (`bwa-mem2 version`) and every BAM `@PG` header records `VN:2.2.1`.
  Cite as "bwa-mem2 2.2.1 (bioconda package 2.3)".
* **barrnap**: package 1.10.6, the script reports 1.10.5 (barrnap was not run; `data/reads/targets/controls/barrnap.skipped`).
* GenomeScope2: package 2.0.1, prints 2.0 (not used in any result).

Portability (since 2026-12-12): no script contains an absolute env path. Every shell script sources `_env.sh` and
every Python script that calls a tool loads `_env.py` (directly or through `19_depth_common.py` /
`39_family_common.py`); both resolve the env's `bin` directory as **`$ADHESOME_READS_BIN`** if set (older name
`READS_ENVBIN` still honoured), else `$(conda info --base)/envs/adhesome-reads/bin` (conda on PATH or `$CONDA_EXE`);
`_env.py` finally falls back to the directory of the running interpreter. `_env.sh` stops the script if that directory
has no `samtools`, and exports `ADHESOME_READS_BIN` to the Python steps it starts. Example for an env elsewhere:
`export ADHESOME_READS_BIN=/opt/conda/envs/adhesome-reads/bin`. `00_env.sh` uses `$CONDA` (default: `conda` on PATH).
GNU `time` (`/usr/bin/time`, optional: `24_align_assemblies.sh` uses it only if present), `curl`, `md5sum`, `sum`,
`pgrep`, `setsid` and `nice`/`ionice` come from the operating system.

Resource rules used throughout: every command under `nice -n 10`; agent A used up to 3 CPU threads, agents B/C up to
1-3, and later work (B2, F, G) at most 2-3 threads per agent. Thread counts below are what the commands use as written;
the defaults above 2 (`09_run_core.sh` `THREADS`, `05_host_screen.sh` `[threads]`, `24_align_assemblies.sh` `THREADS`)
are 3, as run, and can be lowered by the argument / variable.

## 3. Pipeline in execution order

`PY` = the env's python: `PY="${ADHESOME_READS_BIN:-$(conda info --base)/envs/adhesome-reads/bin}/python"` (or activate
the env and use `python`). Python commands are written `$PY -I -B ...`: `-I` (isolated: no user site, no `PYTHON*`
variables, script directory not on `sys.path`; the shared modules are loaded by file path) and `-B` (no `__pycache__`
written into `workflow/12_reads/`).
All paths are relative to the repository root; run every command from there. "Writes" lists the main outputs
(full lists: section 6 and `manifests/reads_outputs.tsv`). Runtimes are wall-clock on the shared machine
(load 15-30) as recorded by the agents.

**Help / dry checks.** Only `10_targets.py`, `28_fig_variants.py` and `29_outputs_manifest.py` implement `--help`.
The other scripts take positional arguments (or none) and do **not** parse `--help`: running them with `--help`
executes them (e.g. `06_mapping_stats.py --help` treats `--help` as a run name and rewrites `mapping_stats.tsv`;
`01_provenance.py --help` rebuilds `reads_provenance.tsv`). To inspect a script without running it use
`bash -n <script>.sh`, `PYTHONPYCACHEPREFIX=/tmp/pyc $PY -I -B -m py_compile <script>.py`, or read its header/docstring
(the usage line is always in the first 20 lines). `35_structural.py` and `08_fetch_aux_sequences.sh` (no arguments)
now print a usage message too.

### 3.1 Provenance, reference, reads, mapping (agent A; details README_mapping.md)

| # | command | reads | writes | time / threads |
|---|---|---|---|---|
| 00 | `bash workflow/12_reads/00_env.sh [--from-spec \| --versions-only]` | env specs | env (if absent), `environment.lock.yml`, `environment.explicit.txt`, `manifests/reads_tool_versions.tsv` (incl. `version_reported_by_tool`, `reported_by`, `note`, queried from the tools; `--versions-only` writes only this table, to `$TOOL_VERSIONS_OUT` if set), `data/reads/ENV_READY` | ~1 min; solver |
| 01 | `$PY -I -B workflow/12_reads/01_provenance.py [--fetch]` | `data/reads/meta/*` (`--fetch` re-queries NCBI/ENA/PMC with plain curl); `mapping_stats.tsv`, `host_fraction.tsv`, `data/reads/raw/*.extract.json` | `results/read_based/reads_provenance.tsv` (run it again after mapping to add measured lengths) | seconds (network: minutes); 1 |
| 02 | `bash workflow/12_reads/02_reference.sh` | WBPS19 genome; NC_004022.1 (curl if absent) | `data/reads/ref/tsol_wbps_mt.fa` (+ `.fai`, bwa-mem2 index, `reference_notes.tsv`, mito PAFs) | ~3 min (index ~2 min); 1 |
| 02 | `bash workflow/12_reads/02_download.sh <RUN> fetch\|extract\|all [nblocks block_spots]` | SRA Data Locator + S3 object | `data/reads/sra/<RUN>/<RUN>.sra` (transient), `data/reads/raw/<RUN>_{1,2}.fastq` or `<RUN>.fastq` (transient), `<RUN>.extract.json`, `<RUN>.subsample_blocks.tsv`, `data/reads/meta/sdl_<RUN>_s3.json` | download 20 s-35 min (65 GB for SRR650708); extract 7 s-3 min; fasterq-dump `-e 2` |
| 03 | `bash workflow/12_reads/03_qc_map.sh <RUN> <threads>` | raw FASTQ, reference index | `data/reads/trimmed/`, `data/reads/fastp/`, `data/reads/bam/<RUN>.bam(.bai)`, `bam/stats/<RUN>.{flagstat.tsv,idxstats.tsv,stats.txt,markdup.txt}`, `<RUN>.done`; deletes the raw FASTQ (logged) | 10 min-1 h per run; fastp `<threads>`, bwa-mem2 `<threads>-1` (+ sort pipe). Use `2` under a 2-thread cap |
| 05 | `bash workflow/12_reads/05_host_screen.sh index` | Ensembl 116 pig + human genomes (curl, `sum` checked) | `data/reads/host/*.fa.gz`, `host_checksums_verified.tsv`, `host_ssc11_grch38.sr.I1G.mmi` (16 GB) | 109 s; minimap2 `-t 2`; 6.8 GB RSS |
| 05 | `bash workflow/12_reads/05_host_screen.sh refcheck [threads]` | reference, host index | `data/reads/host/screen/reference_vs_host.paf`, `reference_host_like_contigs.tsv` | 36 s; `[threads]` default 3 (pass 2) |
| 05 | `bash workflow/12_reads/05_host_screen.sh <RUN> [threads]` (default 3; runs `05_classify_host.py <RUN> <PE:0\|1>`) | BAM, host index, `host/phix/NC_001422.1.fa` | `data/reads/host/screen/<RUN>.*`, a row of `results/read_based/host_fraction.tsv` | 30-45 s; minimap2 `<threads>` |
| 06 | `$PY -I -B workflow/12_reads/06_mapping_stats.py <RUN> [<RUN> ...]` | BAM, fastp JSON, `reference_notes.tsv` | `bam/stats/<RUN>.mosdepth.*`, `<RUN>.mapq_hist.tsv`, `results/read_based/mapping_stats.tsv` | first run not recorded (mosdepth + MAPQ histogram over the BAM; SRR14668031 mosdepth 6 s); with cached stats 3 s for 7 runs (agent F re-run); 1 |
| 07 | `$PY -I -B workflow/12_reads/07_runs_manifest.py` | `.verified`, extract/fastp JSON, `logs/deleted_files.tsv` | `manifests/reads_runs.tsv` | seconds; 1 |
| 08 | `bash workflow/12_reads/08_fetch_aux_sequences.sh <outdir> [--install]` (`--manifest` rewrites the manifest from the files in use) | NCBI efetch by accession (plain curl) | `<outdir>/` copies + `aux_fetch_check.tsv` (md5 vs `manifests/reads_aux_sequences.tsv`); `--install` copies verified files only to MISSING repository locations (`data/reads/host/phix/`, `data/reads/variants/mito/published/`) | ~10 s; network |
| 09 | `setsid nohup bash workflow/12_reads/09_run_core.sh > data/reads/logs/09_run_core.log 2>&1 < /dev/null &` ; optional 454 runs: `RUNS="SRR644531 SRR522868 SRR522869" setsid nohup bash workflow/12_reads/09_run_core.sh > data/reads/logs/09_run_optional454.log 2>&1 < /dev/null &` | — | drives 02 (fetch/extract), 03, 06, 05 (index + per run) for each run, deletes `.sra` after `.done` | 3 h for the 4 core runs + 1.5 h for the 454 runs; `THREADS` (env var, default 3 as run; `THREADS=2` under a 2-thread cap) |

Subsample parameters used by `09_run_core.sh`: SRR646564 and SRR650708 `extract 20 1500000`; all other runs full.
`results/read_based/run_notes.tsv` is hand-written (no script).

### 3.2 Read-depth copy number (agents B, B2; details and current commands README_depth.md)

| # | command | reads | writes | time / threads |
|---|---|---|---|---|
| 10 | `nice -n 10 $PY -I -B workflow/12_reads/10_targets.py [--barrnap] [--force-mapp]` | reference, GFFs, BUSCO, family loci, rRNA refs | `results/read_based/{targets,family_pairwise_identity,family_pairwise_identity_hsps,family_multimap_groups,rdna_units}.tsv`, `data/reads/targets/` (mappability k74/k100, repeat mask, offsets, controls) | 1.5 min; 1 |
| 15 | `nice -n 10 $PY -I -B workflow/12_reads/15_sim_mappability.py` | targets, reference index | `results/read_based/sim_mappability_family.tsv`, `data/reads/targets/sim_mappability/` | 21 s; bwa-mem2 `-t 1` |
| 11 | `bash workflow/12_reads/11_depth.sh <RUN> [<RUN> ...]` (calls `11_perbase_to_npy.py <per-base.bed.gz> <out.npy>`) | BAMs | `data/reads/depth/<RUN>/q{0,1,20,0dup}.depth.npy` + mosdepth summaries; per-base bedGraphs deleted | 0.3-2.5 min per run; mosdepth `-t 0` |
| 12 | `nice -n 10 $PY -I -B workflow/12_reads/12_copy_number.py [RUN ...]` | depth arrays, targets, baselines | `results/read_based/{sample_baselines,gc_bias_curves,gc_bias_binned_observed,locus_depth_copy_number,fig_depth_tracks_data}.tsv`, `data/reads/depth/<RUN>/{target_depth_all,family_contigs_perbase}.tsv.gz`, `data/reads/depth/family_dosage_per_library.tsv` | ~1.5 min for 4 runs; 1 |
| 13 | `nice -n 10 $PY -I -B workflow/12_reads/13_genomewide_scan.py` | depth tables | `results/read_based/{collapsed_regions_genomewide,collapsed_summary,gene_ratio_context,gene_ratio_by_family_size,zero_coverage_blocks,fig_window_ratio_hist_data}.tsv`, `data/reads/depth/<RUN>/gene_ratios.tsv.gz` | ~3 min; 1 |
| 14 | `nice -n 10 $PY -I -B workflow/12_reads/14_validation_pairs.py` | reference, repeats | `results/read_based/spikein_pairs.tsv`, `data/reads/targets/spikein/` (masked reference + bwa-mem2 index, 0.76 GB) | 1 min; 1 |
| 14 | `bash workflow/12_reads/14_validation_spikein.sh <RUN> [<RUN> ...]` | BAM, masked reference | `data/reads/depth/<RUN>/spikein/` (re-mapped BAMs, mosdepth) | 1-2 min per run; 1 |
| 14 | `nice -n 10 $PY -I -B workflow/12_reads/14_validation_summary.py` | spike-in output | `results/read_based/{spikein_results,validation_copy_number}.tsv` | not recorded; 1 |
| 14 | `nice -n 10 $PY -I -B workflow/12_reads/14_validation_samtools_check.py` | BAMs, depth table | `results/read_based/samtools_crosscheck.tsv` | not recorded; samtools depth, 1 |
| 16 | `nice -n 10 $PY -I -B workflow/12_reads/16_cross_library.py` | depth tables/arrays, BAMs | `results/read_based/{library_reproducibility,library_offset_checks,read_level_checks,copy_number_cross_library,af_depth_compatibility,family_dosage}.tsv` | ~5 min; 1 |
| 16 | `$PY -I -B workflow/12_reads/16_headline_tables.py > data/reads/logs/16_headline_tables.md` | result tables | markdown on stdout (numbers behind `depth_headlines.md`) | seconds; 1 |
| 18 | `nice -n 10 $PY -I -B workflow/12_reads/18_fig_depth_tracks.py` ; `nice -n 10 $PY -I -B workflow/12_reads/18_fig_copy_number_overview.py` (style module `18_figlib.py`) | depth tables | `results/read_based/fig_read_depth_loci.{png,pdf}` + data; `fig_copy_number_overview.{png,pdf}` + data | see README_depth.md; 1 |
| 17 | `bash workflow/12_reads/17_manifest.sh` | B outputs | `manifests/reads_depth_outputs.tsv` | not recorded |

`19_depth_common.py` is the shared module (paths, helpers) imported by 10-18 and 22.

### 3.3 Genome-wide variants, identity, mitogenomes (agent C1; details README_variants_genomewide.md)

| # | command | reads | writes | time / threads |
|---|---|---|---|---|
| 20 | `bash workflow/12_reads/20_call_genomewide.sh make_chunks` | reference `.fai` | `data/reads/variants/genomewide/cs1/chunk_XX.bed` (16 chunks) | seconds |
| 20 | `bash workflow/12_reads/20_call_genomewide.sh run <lane> <nlanes>` (as run: lanes `0 2` and `1 2` in parallel) | 3 Illumina BAMs | `cs1/chunk_XX.{allsites,rawalt}.bcf(.csi)` (2.6 GB) | 15 min wall with 2 lanes (27 CPU-min in total); one lane ≈ 1.25 CPU — use `run 0 1` under a 2-thread cap |
| 21 | `$PY -I -B workflow/12_reads/21_extract_callset.py --init` then `$PY -I -B workflow/12_reads/21_extract_callset.py chunk_00 chunk_01 ... chunk_15` | CS1 BCFs | `data/reads/variants/genomewide/tables/{dp_cs1.npy,chunk_XX.variants.tsv.gz,chunk_XX.rawalt.tsv.gz}` | 3 min; bcftools query + python (≤ 2 CPU) |
| 22 | `nice -n 10 $PY -I -B workflow/12_reads/22_masks.py` | depth window ratios (agent B), mappability, host-like contigs, GFF | `data/reads/variants/genomewide/masks/*.npy` (1.3 GB) | 8 s; 1 |
| 23 | `nice -n 10 $PY -I -B workflow/12_reads/23_diversity.py --cs2-sites` | tables, masks | `data/reads/variants/genomewide/cs2/sites.tsv.gz` (11,057 SNVs) | not recorded; 1 |
| 26 | `bash workflow/12_reads/26_call_454.sh` | 6 BAMs, CS2 sites | `cs2/cs2.bcf` | 54 s; 1 |
| 24 | `THREADS=1 bash workflow/12_reads/24_align_assemblies.sh` | `data/antigen_family/genomes_tsol/*.fa` | `data/reads/variants/identity/<asm>.vs_wbps.paf.gz` | 21-29 s per assembly; `THREADS` (default 3); `/usr/bin/time -v` only if present |
| 25 | `bash workflow/12_reads/25_mito.sh` | 7 BAMs | `data/reads/variants/mito/{ref,bam,pileup}/` | 3-20 s per run; 1 |
| 23 | `nice -n 10 $PY -I -B workflow/12_reads/23_diversity.py` | everything above | `results/read_based/{variant_filter_cascade,callable_genome,diversity_genomewide,fig_allele_balance_data,fig_het_vs_depth_data,allele_fraction_replication}.tsv`, `callable_*.bed.gz`, `tables/{genotypes_snv_all,genotypes_snv_callable,indels_callable}.tsv.gz`, `tables/error_rate_estimate.tsv` | ~2 min; 1; **11 GB RSS** |
| 24 | `nice -n 10 $PY -I -B workflow/12_reads/24_identity.py` | genotypes, CS2, PAFs | `results/read_based/sample_identity.tsv`, `data/reads/variants/identity/identity_sites.tsv.gz` | ~3 s (agent C1 recorded ~30 s); 1 |
| 25 | `nice -n 10 $PY -I -B workflow/12_reads/25_mito_analysis.py` | pileups, `variants/mito/published/` (fetched by accession with `08_fetch_aux_sequences.sh`) | `results/read_based/mito_{variants,pairwise,summary}.tsv`, `variants/mito/consensus_<RUN>.fa` | ~2-10 s; minimap2 `-t 1` |
| 27 | `bash workflow/12_reads/27_manifest.sh` | C1 outputs | `manifests/reads_variants_genomewide_outputs.tsv` | not recorded (md5 of ~4.8 GB) |

README_variants_genomewide.md writes `(cd workflow/12_reads && $PY 22_masks.py)`; the `cd` is not needed (all
scripts locate the repository from their own path). Commands in the detailed READMEs predate `-I -B`; use the forms here.

### 3.4 Variants at the antigen-family loci (agent C2; details README_variants_family.md)

| # | command | reads | writes | time / threads |
|---|---|---|---|---|
| 30 | `nice -n 10 $PY -I -B workflow/12_reads/30_family_bams.py` | 7 BAMs, family loci | `data/reads/bam_family/<RUN>.family.bam(.bai)`, `family_regions.bed`, `manifests/reads_family_bams.tsv` | < 1 min; 1 |
| 31 | `bash workflow/12_reads/31_call_family.sh` (runs `31_regions.py` first) | family BAMs | `data/reads/variants/family/{calling_regions.bed,named_regions.bed,regions_loci.tsv,illumina_q{0,20}.{bcftools,freebayes}.vcf.gz,called_sites.tsv,allruns_q{0,20}.mpileup_at_sites.vcf.gz}` | 39 s; 1 per tool (bcftools/freebayes pipes ≈ 1-1.3 CPU) |
| 32 | `nice -n 10 $PY -I -B workflow/12_reads/32_classify_sites.py` | calls, family BAMs, depth tables (agent B), published sequences | `results/read_based/variants_family_loci.tsv`, `data/reads/variants/family/{model_translation_check,published_alignments,baselines_all_runs_bedcov}.tsv`, caches | 37-43 s; 1 |
| 33 | `nice -n 10 $PY -I -B workflow/12_reads/33_summaries.py` | site table, depth table, assemblies | `results/read_based/{published_variant_read_support,tsol16AB_distinguishing_positions,assembly_snv_read_check,isolate_genotypes,named_antigen_site_matrix,fig_variant_map_data,psv_vs_depth}.tsv` | 14 s; 1 |
| 34 | `nice -n 10 $PY -I -B workflow/12_reads/34_fragment_haplotypes.py` | family BAMs, site table | `results/read_based/{fragment_haplotypes,published_variant_phasing}.tsv`, `variants/family/fragment_haplotype_windows.tsv.gz` | 15-20 s; 1 |
| 35 | `nice -n 10 $PY -I -B workflow/12_reads/35_structural.py [--block-runs R1,R2,R3] [--res-dir DIR] [--work-dir DIR]` | family BAMs, zero-coverage blocks of the 3 Illumina runs (`BLOCK_RUNS`, default), assemblies | `results/read_based/{structural_family_loci,tandem_junction_evidence}.tsv`, `variants/family/structural/` | 9 s; minimap2 `-t 1` |
| 36 | `nice -n 10 $PY -I -B workflow/12_reads/36_validate.py` | site table, family BAMs, calls | `data/reads/variants/family/validation_*.tsv` | 10-12 s; 1 |
| 37 | `$PY -I -B workflow/12_reads/37_headline_tables.py > data/reads/variants/family/logs/37_headline_tables.md` | result tables | markdown on stdout (numbers behind `variants_family_headlines.md`) | seconds |
| 38 | `bash workflow/12_reads/38_manifest.sh` | C2 outputs | `manifests/reads_variants_family_outputs.tsv` | not recorded (md5 of ~0.25 GB) |

`39_family_common.py` is the shared module of 30-38 (paths, loci, models, published-sequence aligner).

### 3.5 Figure, index (agent F)

| # | command | reads | writes | time / threads |
|---|---|---|---|---|
| 28 | `nice -n 10 $PY -I -B workflow/12_reads/28_fig_variants.py [--outdir DIR]` | `fig_het_vs_depth_data.tsv`, `diversity_genomewide.tsv`, `sample_identity.tsv`, `named_antigen_site_matrix.tsv`, `locus_depth_copy_number.tsv`, `results/antigen_family/family_loci.tsv`, `workflow/10_antigen_family/figstyle.py` | `results/read_based/fig_read_variants.{png,pdf}`, `fig_read_variants_data.tsv` (caption `fig_read_variants_caption.md` is hand-written) | ~3 s; 1 |
| 29 | `nice -n 19 ionice -c3 $PY -I -B workflow/12_reads/29_outputs_manifest.py [--no-reuse] [--out PATH]` | every indexed file | `manifests/reads_outputs.tsv` | first run 2 min for 845 files / 65.8 GB (mostly from page cache; expect longer from cold disk); re-runs re-hash only changed files; 1 |

Order dependencies: 00 → 02 → (02_download, 03 per run) → 05/06/07/01; 10 → 15, 11 → 12 → 13 → 14 → 16 → 18;
20 → 21 → 22 (needs 12's window ratios) → 23 `--cs2-sites` → 26, 24_align, 25_mito → 23 → 24_identity, 25_analysis;
30 → 31 → 32 (needs 12) → 33 → 34 → 35 (needs 13) → 36 → 37; 28 after 23, 24, 33 and 12; 08 before 05 (per run) and 25;
manifests (17, 27, 38, 29) last.

## 4. Disk use (2026-12-12) and deleted intermediates

`data/reads/` totals ~78 GB (`du -sh`, re-measured 2026-12-12 after agent G's closing fixes, scratch deleted): bam 21 GB,
trimmed FASTQ 19 GB, host 19 GB (of which the minimap2 host index 16 GB), depth 14 GB (all 7 runs), variants 4.8 GB
(CS1 BCFs 2.6 GB, masks 1.3 GB, tables 0.8 GB), targets 1.2 GB, ref 0.8 GB, bam_family 0.24 GB, logs/meta/fastp
< 10 MB, `tmp/` empty. Peak during mapping ~110 GB.

Deleted on purpose (all regenerable):

| deleted | by | logged in | regenerate with |
|---|---|---|---|
| raw FASTQ, 7 runs (~68 GB) | `03_qc_map.sh` after fastp read count = extracted count | `data/reads/logs/deleted_files.tsv`, `manifests/reads_runs.tsv` | `02_download.sh <RUN> all [20 1500000]` (exact spot ranges in `reads_runs.tsv`) |
| `.sra` files, 7 runs (~102 GB) | `09_run_core.sh` after `bam/<RUN>.done` | same | `02_download.sh <RUN> fetch` (md5/size checked against the locator record in `reads_runs.tsv`) |
| mosdepth per-base bedGraphs | `11_depth.sh` after conversion to `.npy` (sums checked) | — | delete `data/reads/depth/<RUN>/q*.npy.done` and `q*.mosdepth.done`, re-run `11_depth.sh` |
| spike-in FASTQ | `14_validation_spikein.sh` | — | delete `depth/<RUN>/spikein/DONE`, re-run |
| mito read FASTQ / partial BAMs | `25_mito.sh` | — | delete `variants/mito/bam/<RUN>.done`, re-run |
| unmapped-read BAM of the host screen | `05_host_screen.sh` | — | delete `host/screen/<RUN>.sample.done`, re-run |
| uncompressed WBPS copy `wbps_tmp.fa` | `02_reference.sh` | — | automatic |

Could be deleted safely now (nothing was deleted by agent F):
* `data/reads/host/host_ssc11_grch38.sr.I1G.mmi` (16 GB): rebuild in ~2 min with `05_host_screen.sh index` (host FASTA kept).
* `data/reads/host/screen/<RUN>.sample_*.fq` and `<RUN>.host.sam.gz` (~1.5 GB): the results are in
  `host_fraction.tsv`; regenerate with `05_host_screen.sh <RUN> 2`. Keep `reference_host_like_contigs.tsv` and
  `reference_vs_host.paf` (used by `22_masks.py`).
* `data/reads/targets/spikein/ref_masked.fa*` (0.76 GB): `14_validation_pairs.py` rebuilds it in ~1 min (only if
  agent B2 has finished the spike-in for all runs).
* `data/reads/trimmed/` (19 GB) only after the planned k-mer / assembly-free analysis; otherwise regeneration needs
  the full download again (~170 GB transient).
* `data/reads/depth/<RUN>/q1.depth.npy` (0.5 GB each; only used for `frac_mapq0`, already in the tables) — agent B2's decision.

## 5. Deliverables → files → producing script

| deliverable | file(s) | producing script |
|---|---|---|
| 1 provenance of every public read set | `results/read_based/reads_provenance.tsv` | `01_provenance.py` |
| 1 download / extraction record | `manifests/reads_runs.tsv` | `07_runs_manifest.py` |
| 1 host DNA per run | `results/read_based/host_fraction.tsv` | `05_host_screen.sh` + `05_classify_host.py` |
| 1 sample identity / label conflicts | `sample_identity.tsv`, `sample_identity_notes.md`, `mito_{summary,pairwise,variants}.tsv` | `24_identity.py`, `25_mito_analysis.py` |
| 2 mapping | `data/reads/bam/<RUN>.bam(.bai)`, `results/read_based/mapping_stats.tsv`, `run_notes.tsv` (hand-written) | `03_qc_map.sh`, `06_mapping_stats.py` |
| 2 family-region BAMs | `data/reads/bam_family/`, `manifests/reads_family_bams.tsv` | `30_family_bams.py` |
| 3 locus copy number | `results/read_based/locus_depth_copy_number.tsv` | `12_copy_number.py` |
| 3 family dosage, cross-library copy number | `family_dosage.tsv`, `copy_number_cross_library.tsv`, `library_reproducibility.tsv` | `12_copy_number.py`, `16_cross_library.py` |
| 3 genome-wide collapse | `collapsed_regions_genomewide.tsv`, `collapsed_summary.tsv`, `gene_ratio_*.tsv` | `13_genomewide_scan.py` |
| 3 depth figures | `fig_read_depth_loci.{png,pdf}`, `fig_copy_number_overview.{png,pdf}` | `18_fig_depth_tracks.py`, `18_fig_copy_number_overview.py` |
| 4 genome-wide diversity / divergence | `diversity_genomewide.tsv`, `callable_genome.tsv`, `variant_filter_cascade.tsv` | `23_diversity.py` |
| 4 family-locus variants | `variants_family_loci.tsv`, `isolate_genotypes.tsv`, `named_antigen_site_matrix.tsv`, `published_variant_*.tsv`, `fragment_haplotypes.tsv`, `structural_family_loci.tsv` | `32`-`35` |
| 4 variant figure | `fig_read_variants.{png,pdf}`, `fig_read_variants_data.tsv` (round 1; caption moved to `superseded_round1/`) | `28_fig_variants.py` |
| 4 call sets | `data/reads/variants/genomewide/cs1/*.bcf`, `cs2/cs2.bcf`, `data/reads/variants/family/*.vcf.gz`, callable masks `callable_*.bed.gz` | `20`, `26`, `31`, `23` |
| 5 limits / validation | `validation_notes.md`, `validation_copy_number.tsv`, `spikein_results.tsv`, `samtools_crosscheck.tsv`, `sim_mappability_family.tsv`, `library_offset_checks.tsv`, `read_level_checks.tsv`, `variants/family/validation_*.tsv`; limits sections of the four headline notes | `14_*`, `15`, `16_cross_library.py`, `36_validate.py` |
| 6 packaging | this README, `AUDIT_rerun.md`, `environment*.yml/txt`, `manifests/reads_*.tsv` incl. `reads_outputs.tsv` | `00_env.sh`, `17`, `27`, `38`, `29_outputs_manifest.py` |

## 6. Script inventory (every file in this directory)

_env.sh, _env.py (env location, agent G); 00_env.sh, 01_provenance.py, 02_download.sh, 02_reference.sh, 03_qc_map.sh,
05_classify_host.py, 05_host_screen.sh, 06_mapping_stats.py, 07_runs_manifest.py, 09_run_core.sh (agent A);
08_fetch_aux_sequences.sh (agent G);
10_targets.py, 11_depth.sh, 11_perbase_to_npy.py, 12_copy_number.py, 13_genomewide_scan.py, 14_validation_pairs.py,
14_validation_samtools_check.py, 14_validation_spikein.sh, 14_validation_summary.py, 15_sim_mappability.py,
16_cross_library.py, 16_headline_tables.py, 17_manifest.sh, 18_fig_copy_number_overview.py, 18_fig_depth_tracks.py,
18_figlib.py, 19_depth_common.py (agents B, B2);
20_call_genomewide.sh, 21_extract_callset.py, 22_masks.py, 23_diversity.py, 24_align_assemblies.sh, 24_identity.py,
25_mito.sh, 25_mito_analysis.py, 26_call_454.sh, 27_manifest.sh (agent C1);
28_fig_variants.py, 29_outputs_manifest.py (agent F);
30_family_bams.py, 31_call_family.sh, 31_regions.py, 32_classify_sites.py, 33_summaries.py, 34_fragment_haplotypes.py,
35_structural.py, 36_validate.py, 37_headline_tables.py, 38_manifest.sh, 39_family_common.py (agent C2);
environment.yml, environment.lock.yml, environment.explicit.txt, env_spec_unpinned.yml; README.md, README_mapping.md,
README_depth.md, README_variants_genomewide.md, README_variants_family.md, AUDIT_rerun.md.
`__pycache__/` is not part of the pipeline (git-ignored); the documented `-B` commands do not write it (it was removed
on 2026-12-12). Number 04 is unused.

## 7. Round 2 additions (scripts 40-95; 2026-12-12/13)

Round 2 answers the referee items of `reviews/round2/triage/triage_final.tsv` under the binding wording of
`reviews/round2/triage/orchestrator_rulings.md`. Each block below has its own README (commands, inputs, estimators,
column dictionaries) and a number-first note in `results/read_based/`. Run order (repository root; `PY` as in
section 3; every command under `nice -n 10`, at most 2 threads):

| step | scripts, in order | documented in | note |
|---|---|---|---|
| R1 TSOL18 / TSOL16 locus | `40_tsol18_junction_census.py --stage all`; `41_junction_kmers.py prepare`, `count`, `summarise`; `42_tsol18_arrangement_models.py`; `43_gc_diagnostic.py`; `45_tsol16_links.py`; `44_fig_tsol18_locus_data.py` (`49_r2_locus_common.py` = shared module) | `README_r2_locus.md` | `r2_locus_headlines.md` |
| R2 variants in all material, GenBank, joint likelihood | `50_variant_counts_all_material.py all`; `51_genbank_record_types.py`; `41_junction_kmers.py extra`; `52_joint_copy_number.py all`; then `42` and `44` again (arm splits) | `README_r2_copy_number.md` | `r2_copy_number_headlines.md` |
| R3 dosage on the final loci, p-values, k-mers, spectra | **`16_cross_library.py` first** (it still writes the round-0 `family_dosage.tsv`); then `55_dosage_final_loci.py compute`, `summary`; `56_remove_pvalues.py apply`, `verify`, `scan`; `57_tsol_kmer_loci.py prepare`, `count`, `count_extra`, `analyse`; `55_dosage_final_loci.py summary`; `58_kmer_spectra.sh all` (detached) then `58_kmer_spectra_summary.py`; `59_collapsed_composition.py` | `README_r2_dosage_kmer.md` | `r2_dosage_kmer_headlines.md` |
| R4 18K unit across species, T. multiceps long reads | `60_xspecies_download.sh`; `61_xsp_unit_align.py`; `62_xsp_unit_other_genomes.py`; `63_tsol18_insilico_digest.py`; `64_tmul_control_windows.py`; `65_tmul_pacbio_map.sh`; `66_tmul_pacbio_units.py` (`69_xsp_common.py` = shared module) | `README_r2_xspecies_unit.md` | `r2_xspecies_unit_headlines.md` |
| R5 cross-species copy number, TSA18 | `75_tsag_tsa18_forms.py records`; per species `70_xsp_kmer_targets.py <sp>` + `71_xsp_kmer_count.sh <sp>`; `72_xsp_kmer_copy_number.py tmul tsag tasi` (**after 55**: it quotes the T. solium reference from `family_dosage.tsv`); `73_xsp_bait_map.sh <sp>`; `74_xsp_depth_named.py depth tmul tsag tasi`; `75_tsag_tsa18_forms.py analyse` (`79_xsp_cn_common.py` = shared module) | `README_r2_xspecies_copy_number.md` | `r2_xspecies_copy_number_headlines.md` |
| R6 T. multiceps reconciliation, architecture, T. hydatigena | `77_thyd_selfalign.sh compleasm` (detached); `76_tmul_reconcile.py probe2` (detached), `main` (detached), `architecture`; `77_thyd_selfalign.sh selfalign`, `selfalign_c` (detached); `77_thyd_selfalign.py selfalign`, `busco`; `78_thyd_kmer.py targets`; `78_thyd_kmer_count.sh` (detached); `78_thyd_kmer.py analyse` | `README_r2_xspecies_reconcile_thyd.md` | `r2_xspecies_reconcile_thyd_headlines.md` |
| R7 integration (B-integration, 2026-12-13) | `72_xsp_kmer_copy_number.py --tsol-reference-only` (only if 55 changed `family_dosage.tsv` after 72 ran: rewrites the `tsol_reference_dosage` column of `r2_xsp_family_dosage.tsv` and of its copy in `r2_family_dosage_kmer_all_species.tsv`, nothing else); `93_variant_count_reconciliation.py`; `94_r2_control_verdict.py`; `95_r2_evidence_tables.py`; `90_r2_key_numbers.py`; `91_r2_notes_lint.py`; `92_r2_outputs_manifest.py` (last) | this section | `r2_key_numbers.tsv`, `r2_consistency_report.tsv` |

Ordering rules: `55` must run after `16_cross_library.py` (16 still writes the round-0 `family_dosage.tsv`;
`workflow/regenerate_steps.tsv` lists 16 but not 55); `72` (full or `--tsol-reference-only`) after `55`; `57 analyse`
after `72` (it copies the rows of `r2_xsp_family_dosage.tsv`); `90` after every table it reads; `91` after `90`;
`95` after 16, 58 and the 72 / 75 tables, before `90`; `92` after everything else.

R7 outputs: `90` -> `results/read_based/r2_key_numbers.tsv` (every round-2 number of the module with its source
table and a by-hand selector; `value_raw` = unrounded) and `r2_old_vs_new_headline_numbers.tsv` (the round-1
`readcn_*` / `read_*` keys of the committed key table of db8a989 - frozen copy
`results/read_based/superseded_round1/key_numbers.round1_db8a989.tsv`, sha256 checked; module 12 does not read module
11's live output -, which keys replace them, and which old source rows
no longer exist because `family_dosage.tsv` group keys were renamed); `91` -> `r2_consistency_report.tsv` (notes vs
tables; the lint list goes to stdout); `92` -> `results/read_based/r2_fig_data_index.tsv`, the round-1 figure rows of
`r2_superseded_files.tsv`, and `manifests/reads_r2_outputs.tsv` (path, bytes, md5, mtime, producing script, triage ids).
`95` -> `r2_genome_size_comparison.tsv` (every genome-size estimate side by side, ruling 13), `r2_tsa18_evidence_table.tsv`
(TSA18 forms x libraries x mapping / 25-mers, with count definitions; ruling 12), `r2_xsp_per_locus_feature_comparison.tsv`
(per-locus read copies per assembled copy over the locus span vs the CDS only), and text-level rows of
`r2_superseded_files.tsv`. TSOL18 copy number: the three estimates (depth + Y69 fraction, five libraries; depth only,
five libraries; 25-mers, three / two Illumina libraries) are keys `r2read_jl__TSOL18_unit_body__<variant>__*` with an
exact definition; the ruling-10 sentence with the method of each half is `r2read_headline_tsol18_copy_number`.
Note on rounding: the result tables store 4 significant digits, so a key rounded to fewer digits can differ from a
note in the last digit when the stored value ends in 5 (e.g. 6.205 -> 6.21 vs a note's 6.20 from the unrounded value).

Detached jobs: anything longer than ~20 min (21-mer counts, compleasm, PacBio probe passes, the T. hydatigena
25-mer count) runs as a transient systemd user unit named `adhesome-reads-<name>`, started with
`systemd-run --user --unit=adhesome-reads-<name> --working-directory=<repo> -E PATH="$PATH" -E HOME="$HOME" -p Nice=10
-p StandardOutput=append:<log> -p StandardError=append:<log> -- bash <script>` and polled with
`systemctl --user is-active adhesome-reads-<name>` and its log. Every job that may exceed 8 GB RSS takes the team
RAM token first: `flock data/reads/ram_token.lock` (one such job at a time for the whole team). The production search
(user service `adhesome-search`, `data/search/`, `data/loci/`) is never touched.

Network and tools: `entrez-direct` is installed in the `adhesome-reads` environment (it is listed in
`manifests/reads_tool_versions.tsv`) but must NOT be used; metadata and records were fetched with plain HTTPS
(`curl`, user agent "curl", no e-mail, no tool name) as stated in `README_r2_xspecies_unit.md` and
`README_r2_xspecies_copy_number.md`. Nothing was installed into the environment in round 2 (checked 2026-12-13:
`conda list -n adhesome-reads --explicit --md5` is identical to `environment.explicit.txt` and
`envs/adhesome-reads.explicit.txt`).

Script inventory, round 2: 40-45, 49 (B1-locus); 50-52 and extensions of 41, 42, 44 (B1-copy-number); 55-59
(B1-dosage); 60-66, 69 (B2); 70-75, 79 (B2-copy-number); 76-78 (B2-hydatigena + reconciliation); 90-92
(B-integration); 93-95 (final integration). Numbers 46-48, 53-54, 67-68, 80-89 are unused.
