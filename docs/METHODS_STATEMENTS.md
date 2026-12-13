# Methods statements prepared from repository evidence (round 1)

## Integrity of the public RNA-seq runs (R3-33)

Evidence: `manifests/repo_rnaseq_run_integrity.tsv` (one row per run, built by
`workflow/repo_tools/rnaseq_run_integrity.py`) and `manifests/repo_rnaseq_ena_spotcheck_2026-12-12.tsv`
(every ENA transfer attempt made on 2026-12-12 with `workflow/repo_tools/ena_spotcheck_runs.sh`).

Proposed Methods text:

> All 33 public RNA-seq runs (paired-end; BioProjects PRJNA733169, PRJNA1108604, PRJNA1218421 and
> PRJNA328007) were retrieved from the NCBI SRA Open Data mirror, because transfers from ENA repeatedly failed.
> For 32 runs, the md5 of the downloaded `.sra` object matched the md5 reported by the NCBI SRA Data Locator.
> For the remaining run (SRR14668032, streamed), the md5 was verified at download time but its value was not
> stored. For all 33 runs, the number of spots extracted with fasterq-dump (version 3.4.1 recorded for 31 runs)
> equalled the ENA `read_count`.
> As an independent check against ENA, the first 100,000 reads of every mate (66 of 66 FASTQ files) were streamed
> from ENA and compared sequence by sequence with the locally produced FASTQ files. All were identical.
> Run accessions with ENA FASTQ md5, NCBI `.sra` md5 and spot counts are listed in Supplementary Table X.

Numbers behind the text:

* 33 runs included (`manifests/rnaseq_samples.tsv`, `included = yes`), all PAIRED, 66 FASTQ mates.
* `.sra` md5: 32 values recorded in `data/rnaseq/fastq/<run>/.provenance.tsv`, all marked `verified`. For
  SRR14668032 the provenance file says "verified against SDL before conversion" but stores no md5 value; a new
  NCBI SDL query on 2026-12-12 returned HTTP 500 (twice).
* Spot counts: 33/33 equal to the ENA `read_count`.
* ENA spot check (first 100k reads per mate): the 06_expression passes 1–2 compared 45/66 mates (29 runs), all
  identical (`data/rnaseq/meta/ena_spotcheck_union.tsv`). On 2026-12-12 the remaining 21 mates were compared,
  including all 8 mates of the 4 runs never compared before (SRR28956998, SRR32203149, SRR32203158,
  SRR32203159). Total: **66/66 mates, 0 mismatches**. This took 78 transfer attempts (38 succeeded; the rest were
  ENA connection resets) and about 8 min of wall time.
* Local FASTQ md5s (fasterq-dump output) are in `data/rnaseq/fastq/<run>/<run>.produced_fastq.md5`. As expected,
  they differ from the ENA FASTQ md5s: the files are not byte-identical (header formatting), so the comparison is
  done on the read sequences.

The integrity statement for the 4 runs therefore no longer rests on NCBI md5 and spot counts alone.
Fallback wording, if the spot check is not to be reported: "integrity rests on the NCBI `.sra` md5 (32 of 33
runs) and on spot counts equal to ENA `read_count` (33 of 33); md5s in Supplementary Table X".

<!-- ===================== BEGIN WP-I part B (repository-level: R3-02, R3-03, R3-32, R3-41) ===================== -->
## Data availability, code availability and unrecorded analyses (WP-I part B; drafts, DOIs are placeholders)

Evidence: `docs/DEPOSIT_PLAN.md` (records, blocks, measured sizes, licences), `manifests/deposit_manifest.tsv`
(sha256 per file; round 2, replaces `manifests/repo_deposit_manifest.tsv`), `manifests/public_data_accessions.tsv`
(every public dataset used, generated; round 2, S3-25), `docs/DATA_LICENCES.md`, `envs/` (environment locks),
`envs/EXTERNAL_TOOLS.md` (tools outside conda), `workflow/stages.tsv` + `workflow/run_all.sh` (stage commands,
environments, wall times).

**Data availability (draft).** "The protein reference library (UniProtKB release 2026_04, retrieved 11 December 2026
through the UniProt REST API; 1.27 GB, with per-sequence SHA-1 and the accession list of every query), the
translated-search hit tables and run records for the four *T. solium* assemblies, the locus calls, the gene-level
tables (Pfam, InterProScan, topology predictions), orthology results, the curated oncosphere-antigen-family models,
alignments and trees, and the salmon quantifications are deposited at Zenodo (library: doi:10.5281/zenodo.XXXXXXX;
search and loci: doi:10.5281/zenodo.XXXXXXX; gene-level results: doi:10.5281/zenodo.XXXXXXX) under TODO(owner): licence of the data products (proposal: CC BY 4.0, `LICENSE-DATA.md`), with
SHA-256 checksums for every file. UniProtKB data are redistributed under CC BY 4.0 (UniProt release 2026_04).
Genome assemblies and annotations are available from WormBase ParaSite release WBPS19 (PRJNA170813 and the
comparator BioProjects listed in Supplementary Table X) and from INSDC (GCA_001870725.1, GCA_002082475.1,
GCA_002221735.1). RNA-seq and genomic reads were obtained from SRA/ENA; run accessions and checksums are listed in
Supplementary Table X (generated from `manifests/public_data_accessions.tsv`). Third-party resources were used as distributed: Pfam 39.0, InterProScan 5.78-109.0
(InterPro 109.0), BUSCO/OrthoDB lineages metazoa_odb12 (2026-05-22) and metazoa_odb10 (2024-01-08), and the ProtT5
encoder Rostlab/prot_t5_xl_half_uniref50-enc (revision 94a6abc029ae13029317b140b7424e012bf8dfbf; safetensors
conversion d53b8ce63df74def1726cc2ca4582fb0f3f42a9d)."

**Code availability (draft).** "All code is available at https://github.com/<owner>/taenia-solium-adhesome
(release vX.Y.Z, archived at doi:10.5281/zenodo.XXXXXXX) under the MIT licence. A single entry point
(`workflow/run_all.sh`) lists every stage with its inputs, outputs, conda environment and command; machine-specific
locations are set in one configuration file (`config/paths.yml`). Conda environments are provided as specification
and explicit lock files (`envs/`). Tools outside conda are pinned by version, commit and checksum
(`envs/EXTERNAL_TOOLS.md`): MMseqs2 GPU build, release 20-ae60e (commit ae60ef6964f3de689139bcfe290d9fad18f70b06,
CUDA 13 build, binary SHA-256 6de66f15…bf406; NVIDIA RTX 5090, driver 595.112.07, CUDA 13.2); InterProScan
5.78-109.0 (tarball md5 3bb9a0794e9d69a0418a5298cdb04445); PredGPI (commit 35ac13788771aaf06b7174852476baea9321ae36);
TMbed 1.0.2 (commit e87e5dd49738766ad3952fe043c25996827c056d). All tools were used as external programs; none
requires an academic-only licence."

**Analyses without a recorded command or seed (R3-41 -> S3-28; ruling: no sentence without a command, delete rather
than script).** Status 2026-12-12 (round 2, agent d2_docs_data). Every sentence of the current documents that quotes one
of these analyses is listed, with file, line and action, in `manifests/unscripted_statements.tsv`; the module READMEs
are corrected by the patches `reviews/round2/implementation/wp2d_parts/patches/s328_*_unscripted_statements.patch`
(03_search and 07_run only after the production driver has ended).

| analysis | recorded command? | status for the manuscript |
|---|---|---|
| salmon `--minScoreFraction 0.5/0.3` re-mapping of activation reads (module-06 QC table) | no (no script, log or output) | **not quoted in the manuscript; no recorded command** |
| BLAST of the unassigned egg reads (`results/expression/contamination_checks/egg_unassigned_reads_blast.txt`) | no (output only) | **not quoted in the manuscript; no recorded command** |
| 500-protein InterProScan timing and sensitivity test (`workflow/08_adhesome/README.md`) | no | **not quoted in the manuscript; no recorded command** (production runtimes: `data/interpro/runtimes.tsv`; prefilter sensitivity: the scripted round-1 re-estimate, R3-23) |
| c50 vs c70 pilot comparison (c70 timings, 180/183 loci, 172/182 families; `workflow/07_run/README.md`) | no (no c70 run record kept; c50 pilot: `data/search_validation/pilot/pilot_c50/run.params`) | **not quoted in the manuscript; no recorded command** (the production library follows the pre-set rule) |
| Swiss-Prot proxy bench runtimes (`workflow/03_search/README.md`, runtime section) | no for the runtime runs; yes for the cap simulation (`workflow/03_search/bench/saturation_reference.sh`, `simulate_caps.py`, kept table `bench/results_slice5mb_swissprot_caps.tsv`) | runtimes **not quoted in the manuscript; no recorded command**; cap simulation may be quoted |
| StringTie on the two egg libraries | yes: the command line is in the header of `data/antigen_family/rnaseq/SRR1466803{2,3}.stringtie.gtf` (`stringtie -p 2 -m 150 -c 2`, StringTie 2.2.3) = `workflow/10_antigen_family/README.md` (line with `<RUN>`) | may be quoted |
| IQ-TREE trees | round-1 trees: `-seed 20261211` (`workflow/10_antigen_family/README.md`); round-0 tree: script kept in `workflow/10_antigen_family/superseded_round0/12_phylogeny.py`, seed 886625 only in its output | the paper uses the round-1 trees; the round-0 tree is quoted only as the superseded artefact |

Repository-level items still open (owner / final integration): apply the staged absolute-path rewrite
(`docs/REPRODUCE.md`) after the production driver has finished; adopt `envs/proposed/*.diff` after a test solve; upload
the deposit (`docs/DEPOSIT_PLAN.md`, `manifests/deposit_manifest.tsv`) and replace the DOI placeholders above.
<!-- ====================== END WP-I part B ====================== -->
