# workflow/12_reads (agent A): public T. solium WGS reads -> WBPS19 TsM reference

Scripts 00-09 are agent A's (environment, provenance, reference, download, QC + mapping, host screen, statistics);
10-19 belong to agent B (depth / copy number). Every command runs under `nice -n 10`, and agent A's compute uses at
most 3 CPU threads at a time (one compute step at a time, chained by `09_run_core.sh`; downloads are network-bound
and run alongside). All paths are relative to the repository root.

## Status and results at a glance (2026-12-12)

**BAMs.** All four core runs are mapped and verified: `samtools quickcheck` passes, primary reads in each BAM equal
the fastp output, and a `.done` marker exists. The three optional 454 runs (SRR644531 Peru; SRR522868 and SRR522869 Mexico) are
also mapped, single-end, after the core runs were finished and verified. Their duplicate rates are not interpreted.

**Mapping summary.** Depth is from mosdepth after duplicates are excluded, all MAPQ. Nuclear = WBPS contigs minus
the mito contigs.

| run | material (as labelled) | reads used | % mapped | % dup | % MAPQ0 | nuclear median / mean depth | mito depth (WBPS mito contigs / NC_004022.1) |
|---|---|---|---|---|---|---|---|
| SRR14668031 | Zambia "proglottid", MiSeq 2x251 | all 2,054,762 pairs | 85.5 | 18.2 | 7.9 | 0 / 2.35 (44 % of bases >=1x) | 533 / 83 |
| SRR524725 | Mexico TsM cysticerci, GA IIx 2x74 | all 62,737,892 pairs | 95.9 | 17.8 | 4.7 | 31 / 58.0 | 1,758 / 327 |
| SRR646564 | "Huancayo", HiSeq PE 2x104 | 30,000,000 of 128,919,879 pairs (20 blocks) | 96.1 | 8.1 | 2.8 | 23 / 40.5 | 2,441 / 520 |
| SRR650708 | "Puno", HiSeq mate-pair 104+100 | 30,000,000 of 490,691,146 pairs (20 blocks) | 91.2 | 11.3 | 7.6 | 16 / 30.4 | 338 / 144 |
| SRR644531 (optional) | "Huancayo", 454 single-end | all 3,442,122 reads | 97.8 | (45.1; no claim) | 3.8 | 2 / 6.2 | 89 / 27 |
| SRR522868 (optional) | Mexico TsM, 454 GS20 | all 15,225,630 reads | 94.4 | (30.1; no claim) | 7.8 | 5 / 8.2 | 184 / 69 |
| SRR522869 (optional) | Mexico TsM, 454 Titanium | all 6,441,899 reads | 98.8 | (25.9; no claim) | 2.4 | 10 / 15.2 | 345 / 130 |

The nuclear mean is roughly twice the median because collapsed high-copy repeats carry a large share of the reads.
Downstream copy-number work should use the median.

**Host DNA.** Pig and human DNA were measured in a seeded sample of pairs/reads that do not map to T. solium
(`results/read_based/host_fraction.tsv`):

| run | % of all pairs/reads: pig | human | pig : human (sample counts) |
|---|---|---|---|
| SRR14668031 | 0.0022 | 0.0070 | 36 : 117 |
| SRR524725 | 0.0181 | 0.0199 | 8,119 : 8,909 |
| SRR646564 | 0.126 | 0.0002 | 36,500 : 46 |
| SRR650708 | 0.149 | 0.0143 | 20,842 : 2,003 |
| SRR644531 | 0 | 0.0107 | 0 : 331 |
| SRR522868 | 0.280 | 0.0094 | 42,560 : 1,428 |
| SRR522869 | 0.0179 | 0.0081 | 1,072 : 487 |

* The two Peruvian HiSeq runs (titles "Huancayo" PE and "Puno" mate-pair) carry pig DNA far in excess of human DNA.
* The Peruvian 454 run (title "Huancayo") carries only human DNA.
* This matches the 2015 paper's assignment (HiSeq PE + mate-pair = pooled pig cysts; 454 = proglottid from human
  faeces). It does not match the SRA titles or the BioSample isolate/host attributes.
* The absolute host fractions are small (≤ 0.15 %). Human reads can also come from laboratory contamination. These
  numbers are evidence, not proof.
* The Mexican Illumina run has almost no host DNA (pig ≈ human ≈ 0.02 %), although the BioSample says cysticerci
  from a pig. The Mexican 454 runs, whose library names end in ".sin_pig" ("without pig"), still contain pig DNA in
  excess of human DNA (SRR522868 0.28 %; SRR522869 0.018 %). Whether and how host reads were removed before
  deposition is not documented.
* Other unmapped reads:
  * PhiX174 spike-in makes up 1.4 % (SRR646564) and 5.6 % (SRR650708) of all pairs.
  * In SRR14668031, 14 % of pairs are unmapped, with no host or PhiX signal and a broad GC distribution. This
    suggests faecal microbes, but it was not examined further.
  * In SRR524725, the 2.2 % unmapped is dominated by repeated sequences (63 % are seen more than once), not PhiX;
    the identity was not examined.
* The reference itself contains 76 contigs (56 kb) that are at least 50 % pig sequence at at least 95 % identity
  (`data/reads/host/screen/reference_host_like_contigs.tsv`). Reads on these contigs are counted separately in
  `host_fraction.tsv` (at most 0.006 % of reads) and do not change the picture.

**Outputs**
* `results/read_based/reads_provenance.tsv`, `mapping_stats.tsv`, `host_fraction.tsv`, `run_notes.tsv`
* `manifests/reads_runs.tsv`, `manifests/reads_tool_versions.tsv`
* `data/reads/bam/<run>.bam(.bai)` with `.done` markers, and `data/reads/bam/stats/`
* `data/reads/trimmed/`, `data/reads/fastp/`, `data/reads/ref/`, `data/reads/meta/`

## 1. Environment (`00_env.sh`)

New conda env `adhesome-reads` (`$(conda info --base)/envs/adhesome-reads`), solved with libmamba from
conda-forge + bioconda + nodefaults (`env_spec_unpinned.yml`). Every requested package installed; nothing had to be
left out. Two extras were added: `entrez-direct` and `pigz`.

* `environment.yml`: hand-written spec, pinned to the versions the solver chose
* `environment.lock.yml`: `conda env export`
* `environment.explicit.txt`: `conda list --explicit --md5`
* `manifests/reads_tool_versions.tsv`: tool, version, build, channel, how obtained

Main versions: bwa-mem2 (bioconda package 2.3, build he70b90d_0; the installed binary reports version 2.2.1 in
`bwa-mem2 version`, and the BAM `@PG` headers record `VN:2.2.1`), samtools/bcftools/htslib 1.24, mosdepth 0.3.14,
fastp 1.4.0, sra-tools 3.4.1, seqkit 2.14.0, bedtools 2.31.1, minimap2 2.31, freebayes 1.3.10, whatshap 2.8,
jellyfish 2.3.1, GenomeScope 2.0.1, barrnap (bioconda package 1.10.6; the script reports 1.10.5), BLAST 2.17.0,
DIAMOND 2.2.9, MAFFT 7.526, Python 3.11.18, numpy 2.4.6, pandas 3.1.2, scipy 1.17.1, statsmodels 0.15.0,
matplotlib 3.11.2, pysam 0.24.1, biopython 1.88, pyfaidx 0.9.4. (Package-vs-binary version strings checked on
2026-12-12 with `conda list -n adhesome-reads` and each tool's version command; agent F.)
`data/reads/ENV_READY` was touched at 23:08 on 2026-12-11, after a smoke test of every binary and Python import.

**Do not use EDirect `efetch`/`esearch` for network calls.** EDirect 26.0 adds an `email=<user>@<host>` parameter
taken from the local account name and host name. Two `efetch` calls for NC_004022.1 sent that parameter before this
was noticed. Those two responses were thrown away and the files were fetched again with plain `curl`. Every other
request in this workflow is a plain `curl` GET/POST with the default user agent and no e-mail, tool name or API key.

## 2. Provenance (`01_provenance.py` -> `results/read_based/reads_provenance.tsv`)

Queries; the raw responses are kept in `data/reads/meta/`:

| query | file |
|---|---|
| NCBI esearch `db=sra term=txid6204[Organism:noexp]` (61 runs; `:exp` also gives 61) | `sra_esearch_txid6204.xml` |
| NCBI efetch runinfo + full EXPERIMENT_PACKAGE XML of those 61 | `sra_runinfo_txid6204.csv`, `sra_full_txid6204.xml` |
| NCBI esearch `"Taenia solium"` free text (63 = 61 + 2 human CSF metagenomes) | `sra_esearch_textsearch.xml`, `sra_full_textsearch_extra.xml` |
| ENA portal `search result=read_run query=tax_tree(6204) fields=all` (61 runs, the same set) | `ena_read_run_taxtree6204.tsv` |
| ENA filereport for PRJNA170813, PRJNA183343, PRJNA733169, PRJNA16816 (0 runs) | `ena_filereport_*.tsv` |
| BioSample efetch (9 BioSamples of the genomic runs + SAMN03144737) | `biosample_*.xml` |
| BioProject efetch (PRJNA170813, PRJNA16816, PRJNA183343, PRJNA733169, PRJNA328007, PRJNA1374438) | `bioproject_*.xml` |
| NCBI Datasets v2 assembly reports for GCA_001870725.1, GCA_002082475.1 and GCA_002221735.1 | `datasets_report_*.json` |
| SRA Data Locator (`locate.ncbi.nlm.nih.gov/sdl/2/retrieve`, location s3.us-east-1) for 8 runs | `sdl_<run>_s3.json` |
| PubMed abstracts and PMC full texts (PMC4689449, PMC8694474, PMC3964345, PMC10559519, PMC8361615) | `pubmed_abstracts.txt`, `papers/` |

Of the 61 T. solium runs, 28 have library source GENOMIC and 33 are RNA-seq. The RNA-seq runs are out of scope and
are not listed in the table. The table has 30 rows: the 28 genomic runs plus the 2 human CSF metagenomes found by
the free-text query, which are marked as not T. solium. The publication-derived columns (`material_per_publication`,
`conflicts`) are curated text kept in the script; each one quotes a named source.

Genomic runs found:
* Illumina WGS: SRR524725 (Mexico, TsM), SRR522870 (Mexico, unpaired GA IIx, 156 Mb), SRR646564 and SRR650708
  (Peru), SRR14668031 (Zambia, strategy OTHER).
* 454 WGS: SRR522868 and SRR522869 (Mexico), SRR644531 (Peru).
* Bisulfite-seq: SRR3745302 and SRR3745303 (China, cysticerci from one pig, PRJNA328007). These are not usable as
  plain WGS.
* 18 capillary "WGA" runs, SRR9409873-SRR9415793: Trace Archive data loaded in 2019, library names SG1-SG5. They
  are probably the Mexican project's traces (Tsai et al. 2013 cite trace centers sg1-sg5).

No other independent Illumina WGS run of T. solium exists in NCBI SRA or ENA, so optional task 4(b) does not apply.
The only other geography is China, and those runs are bisulfite-converted. No long-read run exists.

### Label conflicts (full text in the table's `conflicts` column)
* SRR646564 (title "Taenia solium Huancayo") and SRR650708 (title "Taenia solium Puno") share BioSample
  SAMN01840458 ("Taenia 1"). That BioSample says isolate=Puno, geo "Peru: Puna region" and host Homo sapiens
  ("intestines of human who ate infected Sus domesticus"), but its description reads "isolated from human in the
  Huancayo Region of Peru". GCA_002082475.1 (assembly isolate "Huancayo") cites this BioSample.
* SRR650708 is a ~3.5 kb mate-pair library: nominal length 3500, run alias "Taenia 1 Mate", HiSeq 2000. The 2015
  paper describes exactly one HiSeq 2000 mate-pair library, made from the pooled Huancayo pig-cyst DNA. It also says
  the Puno proglottid was sequenced with 454 plus a GA IIe single-read library. No GA IIe single-read run exists in
  SRA or ENA.
* SRR644531 (title "Taenia solium Huancayo", 454) has BioSample SAMN01840459 ("Taenia 2"): isolate=Huancayo,
  description "... Puna region", host human. The 2015 paper says 454 was used only for the Puno proglottid.
* The 2023 Parasit Vectors paper from the same group used SRR650708 as "Puno" (mitogenome OM967033) and SRR644531
  as "Huancayo" (KT591612). It calls Huancayo "the southern highland city" and Puno "the central highland city".
* GCA_002221735.1 (SAMN03144737, "Puno/Huancayo", dev_stage "proglottid; cysts") is a combined sample of
  SAMN01840458 and SAMN01840459. Contig counts in the paper (18,361; 7,979) differ from the deposited assemblies
  (17,123; 17,271).
* SRR14668031: BioSample "whole proglottid" (singular). The SRA protocol says "proglottids" (plural), the Illumina
  DNA Sample Kit and a HiSeq 2500, but the SRA instrument field says MiSeq. The paper says a QiaSeq FX library on a
  MiSeq 2x250, "5 Mio reads" in Methods and "4 million reads, 8.45x" in Results.
* Mexico: Tsai et al. 2013 give the project as PRJNA16816, which holds 0 runs; the runs are under PRJNA170813.
  The BioSample says cysticerci (plural) from one pig, while the 2023 paper says "each sample came from a unique
  organism". The 454 library names end in ".sin_pig" (Spanish "without pig"); this may mean host reads were removed
  before deposition, but nothing confirms that.

The host-DNA screen (section 6) measures pig versus human DNA directly in each run; see `host_fraction.tsv`.

## 3. Reference (`02_reference.sh` -> `data/reads/ref/`)

* `tsol_wbps_mt.fa` = `data/genomes/raw/wbps/taenia_solium.PRJNA170813.WBPS19.genomic.fa.gz` (verified 11,237
  sequences, 122,393,951 bp), names and coordinates unchanged, with NC_004022.1 (13,709 bp, efetch via curl)
  appended. Result: 11,238 sequences, 122,407,660 bp, md5 `81593c3e7ef46e2df1b774576740b23a`.
* Soft-masking: the WBPS `genomic.fa` source has no lower-case bases (0 of 122.4 M), so there was no masking to keep.
* Mitochondrial check: minimap2 2.31 `-cx asm20` in both directions (`mt_vs_wbps.paf`, `wbps_vs_mt.paf`). The mtDNA
  is present only as overlapping fragments: contig_02247 (whole contig, NC 2544-10824, 96.9 % identity),
  contig_03534 (whole, NC 57-3526, 96.8 %) and contig_03831 (454-3030, NC 11132-13704, 98.8 %). NC 1-56 and
  10825-11131 are not covered. scaffold_01048:15835-20377 also aligns at 88 % identity (NUMT candidate or mis-join).
  NC_004022.1 was therefore appended.
* Caveat: NC_004022.1 is the Chinese (Asian-genotype) mitogenome. Reads from the American/African-genotype
  isolates prefer the WBPS mito contigs, and NC_004022.1 collects reads mainly where those contigs are missing or
  overlap. For this reason the mito depth is reported both ways (see mapping_stats).
* `reference_notes.tsv` (intervals, roles, md5) and `tsol_wbps_mt.fa.fai`; bwa-mem2 index (`BWA_INDEX.done`),
  built in about 2 min, single thread.

## 4. Download (`02_download.sh <run> fetch|extract [nblocks block_spots]`)

* Source: the NCBI SRA public cloud bucket. The URL, size and md5 come from the SRA Data Locator
  (`https://sra-pub-run-odp.s3.amazonaws.com/sra/<run>/<run>`), and the download used plain `curl -C -`. Size and
  md5 were compared with the locator record and `vdb-validate` was run on every file.
* Extraction: full runs with `fasterq-dump --split-3 --skip-technical -e 2`. Subsampled runs used 20 evenly spaced,
  contiguous blocks of 1,500,000 spots each, block i starting at spot floor(i*N/20)+1, via
  `fastq-dump --split-files -N first -X last` on the verified local `.sra`. The exact spot ranges are in
  `data/reads/raw/<run>.subsample_blocks.tsv` and `manifests/reads_runs.tsv`. Read names are `<run>.<spot>`.
* After extraction, reads per mate are counted (`<run>.extract.json`) and compared with the spots planned.
  `manifests/reads_runs.tsv` (from `07_runs_manifest.py`) records the published and downloaded md5/size, the spots
  expected versus obtained, and every deleted transient file.

## 5. QC and mapping (`03_qc_map.sh <run> <threads>`)

* fastp 1.4.0 with `--detect_adapter_for_pe` (PE), 3' sliding-window trimming `--cut_tail --cut_tail_window_size 4
  --cut_tail_mean_quality 20`, and `--length_required 36`:
  * 36 is half of the shortest raw read (74 bp). It drops fragments too short to place uniquely and keeps
    adapter-trimmed reads of short inserts.
  * Default fastp quality and N filters apply. There is no deduplication, and poly-G trimming is off (no
    two-colour instruments).
  * Pairs in which one mate fails are not mapped; the surviving mate goes to `trimmed/<run>_unpaired.fastq.gz`.
  * Output: `trimmed/<run>_{1,2}.fastq.gz` (kept for k-mer work) and JSON/HTML reports in `data/reads/fastp/`.
* bwa-mem2 (package 2.3; binary and BAM headers report 2.2.1) `mem` with default scoring, `-R @RG\tID:<run>\tSM:<run>\tLB:<run>\tPL:ILLUMINA` (LS454 for 454
  runs), all reads kept and no MAPQ filter.
* Then `samtools fixmate -m | samtools sort | samtools markdup -s` (duplicates marked, not removed) with the index
  written in the same pass.
* Threads: fastp `-w 3`; bwa-mem2 `-t 2`, because fixmate and sort share the third thread in the same pipe.
* Checks: `samtools quickcheck`, and primary reads in the BAM must equal the fastp output reads. Only then are
  flagstat, stats and idxstats written to `data/reads/bam/stats/` and `data/reads/bam/<run>.done` touched.
* Raw FASTQ is deleted once fastp's input count equals the extracted count. The `.sra` is deleted after `.done`.

## 6. Host / contaminant fraction (`05_host_screen.sh`, `05_classify_host.py` -> `results/read_based/host_fraction.tsv`)

* Host genomes: Ensembl release 116 `Sus_scrofa.Sscrofa11.1.dna.toplevel.fa.gz` and
  `Homo_sapiens.GRCh38.dna.primary_assembly.fa.gz`, checked against the BSD `sum` values in Ensembl `CHECKSUMS`
  (`data/reads/host/host_checksums_verified.tsv`).
* Index: one combined minimap2 index with name prefixes `ssc_`/`hsa_` and low-memory parts (`-x sr -I 1G`, mapped
  with `--split-prefix`).
* Unmapped sample: pairs with both mates unmapped to the T. solium reference, sampled with
  `samtools view --subsample-seed 11 --subsample min(1, 1e6/n)`. Selection is by read-name hash, so mates stay
  together. They are mapped with `minimap2 -ax sr --secondary=yes -N 10`.
* Per pair, the best alignment score to each species is summed over the mates. A mate counts only if its AS is at
  least the read length.
* Calls: pig if the pig score exceeds the human score by 10 or more; human if the reverse; ambiguous if both qualify
  within 10; unclassified if neither qualifies.
* Unclassified reads get a local composition check only: GC, low complexity, adapter k-mers, duplicates. No
  database search was done.

## 7. Statistics (`06_mapping_stats.py` -> `results/read_based/mapping_stats.tsv`)

* Pairs before and after fastp, mean trimmed read length, and % mapped, properly paired and duplicates (flagstat,
  primary).
* % MAPQ 0 and % MAPQ < 20 among mapped primary reads, from the `samtools view -F 0x904` MAPQ histogram
  (`bam/stats/<run>.mapq_hist.tsv`).
* Insert-size median and MAD from the samtools stats IS histogram, plus the inward/outward pair fraction.
* Nuclear mean and median depth from mosdepth 0.3.14 (default flags: excludes duplicates, secondary, QC-fail and
  unmapped reads; all MAPQ). Nuclear means all WBPS contigs minus the three mito contigs. The median comes from the
  length-weighted per-contig distributions.
* Mito depth on the WBPS mito contigs and on NC_004022.1; bases mapped.

`results/read_based/run_notes.tsv`: per-run caveats for downstream depth and variant work.

## 8. Running it

```
bash workflow/12_reads/00_env.sh
python -I workflow/12_reads/01_provenance.py [--fetch]     # adhesome-reads python
bash workflow/12_reads/02_reference.sh
setsid nohup bash workflow/12_reads/09_run_core.sh > data/reads/logs/09_run_core.log 2>&1 < /dev/null &
RUNS="SRR644531 SRR522868 SRR522869" setsid nohup bash workflow/12_reads/09_run_core.sh ... &   # optional 454
python -I workflow/12_reads/07_runs_manifest.py
python -I workflow/12_reads/01_provenance.py              # re-run to add measured lengths / insert sizes
```

## 9. Timings (wall clock, shared machine, nice 10)

| step | time |
|---|---|
| conda solve and install | about 1 min |
| bwa-mem2 index (1 thread) | about 2 min |
| host index (2 threads, 6 parts, peak RSS 6.8 GB) | 109 s |
| reference vs host check (3 threads) | 36 s |

| run | download (S3, about 31 MB/s) | extraction | fastp (3 threads) | bwa-mem2 + fixmate/sort/markdup (2 + 1 threads) | host screen minimap2 |
|---|---|---|---|---|---|
| SRR14668031 | about 20 s | 7 s | 14 s | 586 s | 35 s |
| SRR524725 | 170 s | about 2 min | 305 s | 3,554 s | 36 s |
| SRR646564 | 452 s | 3 min (20 blocks) | 172 s | 2,321 s | 42 s |
| SRR650708 | 2,081 s (65.4 GB) | 2 min (20 blocks) | 104 s | 2,448 s | 41 s |
| SRR644531 | 130 s | about 1 min | 79 s | 1,281 s | 31 s |
| SRR522868 | 156 s | 15 s | 28 s | 598 s | 37 s |
| SRR522869 | 338 s | 17 s | 78 s | 2,687 s | 29 s |

SRR14668031 was first downloaded by hand with the same `curl` command (about 20 s); `02_download.sh` then
re-verified it, and that re-verification is the "1 s" in `reads_runs.tsv`. Agent A's compute ran from 2026-12-11
23:08 to 2026-12-12 02:14 for the four core runs, and until 03:50 with the three optional 454 runs.

## 10. Thread use

* One compute step ran at a time, via the driver `09_run_core.sh` (logs `data/reads/logs/09_run_core.log` and `09_run_optional454.log`).
* During mapping, `ps` showed bwa-mem2 at about 175-200 % CPU and fixmate/sort/markdup together under 10 %.
* fastp used `-w 3`, fasterq-dump `-e 2`, and minimap2 `-t 3` (host screen) or `-t 2` (index).
* Small, seconds-long overlaps occurred: Python bookkeeping (provenance, manifest, re-running the host classifier)
  and `sum`/`md5sum` checks of downloads ran next to a mapping job. These may briefly have taken agent A to about
  3.3 cores.

## 11. Disk use and what was deleted

* `data/reads/` peaked at about 110 GB: the 65.4 GB SRR650708 `.sra` and the 14.4 GB SRR646564 `.sra` were on disk
  together with the 16 GB host index.
* At the end it was 66 GB, including agent B's `depth/` and `targets/` (7.6 GB). Agent A's share:
  * BAMs: 21 GB
  * trimmed FASTQ: 19 GB
  * host files: 19 GB, of which the `.mmi` index is 16.2 GB (it can be deleted and rebuilt in about 2 min)
  * reference + bwa-mem2 index: 0.8 GB
* Deleted after verification, with time, path, size and reason logged in `data/reads/logs/deleted_files.tsv` and
  `manifests/reads_runs.tsv`:
  * all raw FASTQ, deleted after fastp's input count matched the extracted count
  * all `.sra` files, deleted after the BAM `.done` marker
* Kept on purpose: trimmed FASTQ (for k-mer work), BAMs, fastp reports, the host index, and the host-screen samples
  (`data/reads/host/screen/`, about 1.5 GB).

## 12. Known issues, deviations and things not verified

* Soft-masking could not be kept because the WBPS `genomic.fa` source is unmasked.
* mosdepth output files are named `<run>.mosdepth.mosdepth.*` (doubled prefix; harmless).
* SRR650708 is a mate-pair library and was mapped in default PE mode. Its samtools insert-size median (324) reflects
  the short FR pairs; per-orientation numbers are in `results/read_based/run_notes.tsv`.
* SRR14668031 has a median nuclear depth of 0. The paper's "8.45x" is not reproduced after removing duplicates and
  counting overlapping mates once.
* Read lengths in SRA are 104+104 (SRR646564) and 104+100 (SRR650708), while the 2015 paper says "100 cycles".
* The host classification thresholds (AS ≥ read length; ΔAS ≥ 10) are my choices. They were not tuned or validated
  on simulated reads.
* Unclassified reads were not searched against any database.
* The two EDirect requests that leaked a local user@host e-mail parameter are described in section 1.
