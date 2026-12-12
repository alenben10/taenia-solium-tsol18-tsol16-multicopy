# Genome-wide variants, diversity, sample identity, mitogenomes (workflow/12_reads, scripts 20-27; agent C1)

Referee items R2-24 (read-backed variation, isolate comparison) and R2-29 (provenance of the Peruvian runs and
assemblies). Antigen-family loci, coding-change annotation, paralogous-variant classification and phasing at
those loci belong to agent C2 and are not repeated here.

**Inputs (read-only):**
* agent A's BAMs `data/reads/bam/<RUN>.bam`: bwa-mem2 mem, default scoring; duplicates marked; no MAPQ filter.
  Reference `data/reads/ref/tsol_wbps_mt.fa` = WBPS19 PRJNA170813 + NC_004022.1.
* agent B's depth products: `results/read_based/targets.tsv` (BUSCO CDS, 1-kb windows),
  `data/reads/depth/<RUN>/target_depth_all.tsv.gz` (GC-corrected window ratio `norm_all_gc`), and
  `data/reads/targets/mapp_k74.npy`.
* host-like contigs (`data/reads/host/screen/reference_host_like_contigs.tsv`).
* the WBPS19 GFF.
* the four assemblies in `data/antigen_family/genomes_tsol/`.

**Environment:** conda env `adhesome-reads`, read-only:

| tool | version |
|---|---|
| bcftools / samtools / htslib | 1.24 |
| minimap2 | 2.31-r1302 |
| bwa-mem2 | 2.2.1 (the binary reports 2.2.1, while README_mapping.md says 2.3) |
| python | 3.11 (numpy 2.4.6, pandas 3.1.2, scipy 1.17.1) |

Every command ran under `nice -n 10`, with at most 3 CPU threads in use at any time.

## Commands, in order (wall-clock runtimes on the shared machine, 2026-12-12)

```bash
PY="${ADHESOME_READS_BIN:-$(conda info --base)/envs/adhesome-reads/bin}/python"   # env location: see README.md section 2
bash workflow/12_reads/20_call_genomewide.sh make_chunks          # 16 chunks of ~8 Mb (contigs in .fai order)
bash workflow/12_reads/20_call_genomewide.sh run 0 2 &            # 2 lanes; each lane = mpileup|tee|call (+view)
bash workflow/12_reads/20_call_genomewide.sh run 1 2              # 15 min wall for 122.2 Mb (45-381 s per chunk)
$PY -I workflow/12_reads/21_extract_callset.py --init
$PY -I workflow/12_reads/21_extract_callset.py chunk_00 ... chunk_15   # 3 min
(cd workflow/12_reads && $PY 22_masks.py)                         # 8 s
(cd workflow/12_reads && $PY 23_diversity.py --cs2-sites)         # writes the CS2 site list (11,057 SNVs)
bash workflow/12_reads/26_call_454.sh                             # CS2, 54 s
THREADS=1 bash workflow/12_reads/24_align_assemblies.sh           # 21-29 s per assembly
bash workflow/12_reads/25_mito.sh                                 # 3-20 s per run
(cd workflow/12_reads && $PY 23_diversity.py)                     # ~2 min, 11 GB RSS
(cd workflow/12_reads && $PY 24_identity.py)                      # ~30 s
(cd workflow/12_reads && $PY 25_mito_analysis.py)                 # ~10 s
bash workflow/12_reads/27_manifest.sh
```

Logs: `data/reads/variants/genomewide/logs/`, `data/reads/variants/identity/*.log`, `data/reads/variants/mito/logs/`.

## 1. Call set CS1 (`20_call_genomewide.sh`)

**Samples and regions.** SRR524725, SRR646564 and SRR650708 are called jointly on all 11,234 nuclear contigs.
The three WBPS mito contigs and NC_004022.1 are excluded here (section 5).

**`bcftools mpileup` parameters:**

| parameter | value | why |
|---|---|---|
| reference | `-f data/reads/ref/tsol_wbps_mt.fa` | |
| regions | `-R chunk_XX.bed` | |
| `-A` | count anomalous pairs | Only 78.7 % (SRR524725) and 39.9 % (SRR650708, mate-pair library) of reads are "properly paired": mates sit on other contigs, and RF mate pairs are never "proper". The default would drop most of their reads; MAPQ >= 20 guards against misplacement instead. |
| `-q 20` | min mapping quality | |
| `-Q 20` | min base quality | |
| BAQ | on, default *partial* (no `-B`/`-D`) | |
| `-d 1000` | max reads per file per position | Truncates only collapsed repeats > 30x baseline, never inside the callable mask. |
| `--ns UNMAP,SECONDARY,QCFAIL,DUP` | skipped reads | |
| `-a` | `FORMAT/AD,ADF,ADR,DP,SP,INFO/AD,ADF,ADR` | |
| indels | called, default model | |

**`bcftools call`:** `call -m -a GQ`, default prior (`-P 1.1e-3`), diploid. **All sites** are emitted, so
per-sample depth is known at every position.

**Raw allele counts.** In the same pass (`tee` to a FIFO), raw mpileup records with
`INFO/AD[1] >= 2` (>= 2 high-quality reads of the top ALT allele, summed over samples) are kept as
`<chunk>.rawalt.bcf`. They carry allele counts at sites that the diploid caller calls 0/0, such as
low-frequency alleles in pooled material.

**Ploidy and pooling.** The worm is a diploid hermaphrodite. Cyst DNA may pool several cysts, each from its own
oncosphere. "Heterozygosity" therefore means within-sample diversity, and the diploid model is an
approximation. Every within/between statistic is also computed from allele counts (pi, d_xy), and the allele
balance is examined directly.

## 2. Masks and callable genome (`22_masks.py`, `23_diversity.py`)

All bp counts are in `variant_filter_cascade.tsv` and `callable_genome.tsv`.

**Static mask.** Steps in order, with the bp left after each (positions in the cascade table):

| step | bp left |
|---|---|
| nuclear A/C/G/T | 122,215,142 |
| not a host-like contig (76 contigs, 56 kb) | 122,158,923 |
| not the NUMT candidate scaffold_01048:15835-20377 | 122,154,380 |
| 1-kb window GC-corrected depth ratio < 1.5 in **all three** Illumina runs (windows with < 500 ACGT bases excluded; Zambia not used: 0.43x) | 99,172,824 |
| k=74 mappability = 100 % (every overlapping 74-mer unique in the genome, both strands; used for all runs) | **96,560,990** |

**Per-run additions:**
* not within 5 bp of an indel record with QUAL >= 20 (any sample; REF span +- 5).
* per-sample depth window. b is the median mpileup FORMAT/DP over the CDS union of the 678 complete
  single-copy BUSCO odb10 genes. The window is max(8, ceil(0.5 b)) <= DP <= floor(1.5 b):

  | run | b | window |
  |---|---|---|
  | SRR524725 | 32 | 16-48 |
  | SRR646564 | 21 | 11-31 |
  | SRR650708 | 15 | 8-22 |

  These b match agent B's MAPQ >= 20 baselines (32.2 / 21.4 / 15.4).
* minus positions where the run has a non-reference genotype that failed the filters below. These are removed
  from that run's denominator, which keeps denominators exact and numerators conservative.

**Callable bp:**

| set | callable bp |
|---|---|
| SRR524725 | 85,207,810 |
| SRR646564 | 91,410,032 |
| SRR650708 | 85,598,074 |
| joint, all three | 72,688,287 |
| pair 524725 & 646564 | 80,932,178 |
| pair 524725 & 650708 | 76,413,553 |
| pair 646564 & 650708 | 81,379,981 |

BEDs: `data/reads/variants/genomewide/callable_<RUN|joint_all3|static_mask>.bed.gz`.

**Annotation classes.** From the WBPS19 GFF: one mRNA per gene, and the models carry no UTRs, so the UTR class
is empty. Classes are CDS, intron (mRNA span minus exons) and intergenic. Fourfold-degenerate third positions
are taken from CDS with the phase honoured (2.34 Mb in the static mask).

## 3. Filters (and why)

**SNV site filters:**
* QUAL >= 30.
* MQBZ >= -4. MQBZ is bcftools' Mann-Whitney z for mapping quality of ALT vs REF reads.
  * MQBZ < -4 removes 56-80 % of every heterozygous-looking genotype pattern, but 0-3 % of the Mexico-Peru
    opposite-homozygote patterns (counts in section 7). That is the signature of ALT reads coming from
    paralogous copies.
  * RPBZ, BQBZ and SCBZ are not used as site filters. They are pooled over runs with different read lengths and
    instruments (74 vs 100 bp), so true fixed differences between isolates score high on them.

**Per-sample genotype classes** (sample inside its depth window):

| class | rule |
|---|---|
| hom_ref | GT 0/0 |
| het | two different alleles; GQ >= 20; minor-of-the-two fraction >= 0.2; each allele on >= 1 forward and >= 1 reverse read; FORMAT/SP <= 30 |
| hom_alt | a/a with a != 0; GQ >= 20; REF fraction <= 0.1 |
| fail | anything else (removed from denominator) |

The strand rule removes about half of the AB-passing hets (`variant_filter_cascade.tsv`). By inspection these
are ALT alleles seen on one strand only, with high |RPBZ| and low BQBZ. They recur at the same positions in
Mexico and Peru, i.e. systematic errors.

**Indels.** Indels with QUAL >= 30 and GQ >= 20, anchor base inside the static mask and depth window, are
counted separately. Homopolymer-length errors were not removed.

## 4. Statistics (`23_diversity.py` -> `diversity_genomewide.tsv`)

**Per run:**
* het SNVs and hom-alt SNVs per kb, overall and by class (CDS / intron / intergenic / fourfold).
* allele-count pi: sum of n/(n-1)(1 - sum p^2) over site-filtered SNVs, divided by callable bp.
* binomial het-detection sensitivity over the run's depth distribution: 0.998 / 0.993 / 0.965.

**Per pair (joint callable):**
* opposite homozygotes (fixed differences) per kb, overall and by class.
* shared / private hets and het-vs-hom discordance.
* d_xy = sum(1 - sum_a p_ia p_ja) / bp from allele counts.
* pi of each run on the joint set; d_a = d_xy - mean(pi).
* Pearson r of ALT fraction at sites het in either run.

**Confidence intervals:** 1,000 bootstrap resamples of 100-kb blocks (contig, floor(pos/1e5)); 95 % percentile
interval of the ratio of sums (seed 20261212).

**Other outputs:**
* `fig_het_vs_depth_data.tsv`: het-looking SNVs (QUAL >= 30, GT het; with and without the AB/strand filters)
  per window depth-ratio bin of the run's own window. Mask = nuclear, non-host, non-NUMT, > 5 bp from indels,
  DP >= 8 (no upper bound), with and without the k-mer filter. Plus groups single-copy (0.5-1.5) / >= 1.5 / >= 2.
* `fig_allele_balance_data.tsv`: allele-fraction histograms (bins of 0.05) for three site sets:
  * raw counts at callable positions, top ALT >= 2 or >= 3 reads on both strands. Shown with two expectations,
    both computed over the run's callable depth distribution:
    * a single diploid (binomial 0.5), scaled to the observed count at 0.3-0.7
    * sequencing errors at the run's measured mismatch rate (`tables/error_rate_estimate.tsv`:
      3.0e-4 / 2.6e-4 / 1.5e-3); this uniform-error model underestimates context-specific errors
  * final het calls
  * het GT without the AB filter
* `allele_fraction_replication.tsv`: for alleles of one run in fraction classes 0.05-0.25 / 0.25-0.75 / >= 0.9,
  the fraction that recur (>= 2 reads of the same allele) in each other run. True within-sample variation of a
  pool should recur only in a library of the same material. PSVs and systematic errors recur everywhere.

## 5. Call set CS2 (454 runs) and identity (`26_call_454.sh`, `24_align_assemblies.sh`, `24_identity.py`)

**CS2:**
* sites: the 11,057 CS1 SNVs with QUAL >= 20 inside the static mask.
* `bcftools mpileup -R sites -A -q 20 -Q 20 -d 1000 -I -a AD,ADF,ADR,DP` on SRR524725, SRR646564, SRR650708,
  SRR522868, SRR522869 and SRR644531, then `call -m -C alleles -T sites -a GQ`.
* 392 of 6,505 identity-test sites came back with ALT "." (allele dropped by the constrained caller). They are
  excluded from the 454 tests, because their ALT read count is unknown.
* Only 454 allele counts are used, at sites with >= 2 reads. Their diploid genotypes are not used.

**Assemblies:** `minimap2 -x asm5 -c --cs --secondary=no` of tsol_hua, tsol_pun and tsol_mex to `tsol_wbps.fa`.
* A site is scored only if exactly one alignment covers it and that alignment has MAPQ >= 20.
* The assembly base is read from the cs string, on the reference strand.
* Biallelic SNVs only.
* Results and the plain reading: `sample_identity.tsv`, `sample_identity_notes.md`.

## 6. Mitochondrion (`25_mito.sh`, `25_mito_analysis.py`)

**Re-mapping:**
* Reads with flag `-F 0xF04` on NC_004022.1 and the three WBPS mito contigs are taken from each of the seven
  BAMs, then name-sorted and converted with `samtools fastq`.
* Pairs and singletons are re-mapped separately with `bwa-mem2 mem -t 1` to NC_004022.1 ALONE, then merged.
* Raw `bcftools mpileup -A -q 20 -Q 20 -d 1000000 -a AD,ADF,ADR,DP` (no calling).
* Reads whose best placement in agent A's mapping was nuclear (incl. the NUMT candidate) are not taken.

**Consensus:** depth >= 10 and major allele >= 0.8, otherwise N. Coordinates are NC_004022.1. Indels are listed
for Illumina runs only.

**Heteroplasmy-like sites:** depth >= 100; second allele >= 2 % and >= 5 reads; >= 2 reads on each strand. Each
is annotated with:
* the NUMT base, from scaffold_01048:15835-20377 aligned to NC with minimap2 asm20 --cs;
* the base of the WBPS mito contigs;
* whether the minor allele is another run's consensus.

**Published comparison:**
* GenBank records were fetched with plain curl from NCBI E-utilities, without EDirect, e-mail or key
  (`data/reads/variants/mito/published/`): 13 complete T. solium mitogenomes and the cox1/cytb sequences of
  Nakao et al. 2002 (AB066485-93, AB066570-79).
* They were projected onto NC_004022.1 coordinates with minimap2 asm20. Pairwise SNV differences ignore indels
  and N.

## 7. Checks done

* **Independent re-derivation.** Het counts of SRR646564 in chunks 00-02 were recomputed with plain
  `bcftools view -T callable_SRR646564.bed.gz` plus a filter expression equivalent to section 3. The counts
  (1 / 0 / 4) equal the pipeline's. SRR524725 hom-alt counts in chunks 03-04 (82 / 90) also match. Expression
  used:

  ```
  TYPE="snp" && N_ALT=1 && QUAL>=30 && (INFO/MQBZ>=-4 || INFO/MQBZ=".") && GT[1]="het" && FMT/GQ[1]>=20
  && FMT/SP[1]<=30 && FMT/AD[1:1]>=0.2*(FMT/AD[1:0]+FMT/AD[1:1]) && FMT/AD[1:0]>=0.2*(FMT/AD[1:0]+FMT/AD[1:1])
  && FMT/ADF[1:0]>=1 && FMT/ADF[1:1]>=1 && FMT/ADR[1:0]>=1 && FMT/ADR[1:1]>=1
  ```

* **BAM spot checks.** Random hom-alt sites were checked with `samtools mpileup -q 20 -Q 20` and agree.
  `samtools mpileup` needs `-A` to see the reads of non-proper pairs, as the calls did. Without it some sites
  show no reads.
* **MQBZ by genotype pattern (QUAL >= 30, static mask):** fraction of sites with MQBZ < -4:

  | pattern | MQBZ < -4 |
  |---|---|
  | 0/1 0/1 0/1 | 0.67 |
  | 0/0 0/1 0/0 | 0.77 |
  | 0/1 0/0 0/0 | 0.80 |
  | 0/0 1/1 1/1 | 0.00 |
  | 1/1 0/0 0/0 | 0.03 |

## 8. Deviations / not done

* **Second call set is targeted, not genome-wide.** CS2 genotypes the 454 runs only at Illumina-discovered
  sites. SNVs private to a 454 run cannot be found, so no per-kb divergence is given for the 454 runs.
* **SRR522870** (Mexican unpaired GA IIx) was not mapped by agent A and is not used.
* **Zambia SRR14668031** is used for the mitochondrion only.
* **Published nuclear diversity:** no published genome-wide value for T. solium could be verified (see the
  headlines).
