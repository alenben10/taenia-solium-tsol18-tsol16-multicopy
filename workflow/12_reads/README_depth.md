# Read-depth copy number (workflow/12_reads, scripts 10-19; agent B, extended by agent B2)

Purpose: answer referee items R1-08 / R2-24 (reviewer 1 M3, reviewer 2 M7): read-depth copy number of
the oncosphere-antigen family (OAF) and oncA-like loci in *T. solium* relative to single-copy genes,
family dosage, and whether the WBPS assembly is collapsed genome-wide.
Inputs from agent A (scripts 00-09): reference `data/reads/ref/tsol_wbps_mt.fa` (WBPS19 PRJNA170813,
coordinates unchanged, + NC_004022.1), BAMs `data/reads/bam/<RUN>.bam` (fastp; bwa-mem2 mem default
scoring; duplicates MARKED; no MAPQ filter), `results/read_based/{reads_provenance,mapping_stats}.tsv`.

Environment: conda env `adhesome-reads` (agent A; `workflow/12_reads/environment.lock.yml`); every
command is run under `nice -n 10` with ONE thread (shared machine; agent A mapped with 3).

## Commands, in order

```bash
PY="${ADHESOME_READS_BIN:-$(conda info --base)/envs/adhesome-reads/bin}/python"   # env location: see README.md section 2
# 1. targets, mappability, rDNA/mito controls, family pairwise identity        (~1.5 min)
nice -n 10 $PY workflow/12_reads/10_targets.py            # [--barrnap] [--force-mapp]
# 2. simulated-read mappability of the family loci (bwa-mem2, 1 thread)       (~0.5 min)
nice -n 10 $PY workflow/12_reads/15_sim_mappability.py
# 3. per-base depth per BAM: 3 MAPQ modes + duplicates-kept pass q0dup (mosdepth, 1 thread)
bash workflow/12_reads/11_depth.sh SRR524725 SRR646564 SRR650708 SRR14668031 SRR522869 SRR522868 SRR644531
# 4. baselines, GC models, per-target ratios, nulls, CIs, calls, per-library dosage, tracks
#    (runs processed in RUN_ORDER; the 454 runs are appended so the first four runs reproduce bit-identically)
nice -n 10 $PY workflow/12_reads/12_copy_number.py         # all runs with depth
# 5. genome-wide collapsed-duplication scan + gene-level context
nice -n 10 $PY workflow/12_reads/13_genomewide_scan.py
# 6. spike-in: choose duplicated pairs, mask copy B, index                    (~1 min)
nice -n 10 $PY workflow/12_reads/14_validation_pairs.py
bash workflow/12_reads/14_validation_spikein.sh SRR524725 SRR646564 SRR650708 SRR14668031 SRR522869 SRR522868
nice -n 10 $PY workflow/12_reads/14_validation_summary.py
# 7. independent samtools re-computation at TSOL18/TSOL16/contig_00794/20 random BUSCO genes
nice -n 10 $PY workflow/12_reads/14_validation_samtools_check.py
# 8. (B2) cross-library table, Peru-Peru reproducibility model, Illumina-vs-454 offset checks, read-level
#    pysam checks, depth x allele-fraction compatibility, tiered family_dosage.tsv          (~1 min)
nice -n 10 $PY workflow/12_reads/16_cross_library.py
# 9. (B2) figures (PNG 300 dpi + PDF + data TSV)                                            (~2 + 0.5 min)
nice -n 10 $PY workflow/12_reads/18_fig_depth_tracks.py
nice -n 10 $PY workflow/12_reads/18_fig_copy_number_overview.py
# 10. number tables for depth_headlines.md (stdout), manifest
$PY workflow/12_reads/16_headline_tables.py > data/reads/logs/16_headline_tables.md
bash workflow/12_reads/17_manifest.sh
```

Measured runtimes (1 thread, nice 10; shared machine): 10_targets 1.5 min (mappability hashing ~50 s
per k); 15_sim_mappability 21 s; 11_depth per run, three mosdepth passes + conversion: 2.5 min
(SRR524725, 9.0 Gb), 1.5 min (SRR646564), 1.7 min (SRR650708), 17 s (SRR14668031); 12_copy_number
~1.5 min for 4 runs; 13_genomewide_scan ~3 min; 14_validation_pairs 1 min (self-alignment 18 s,
bwa-mem2 index 41 s); 14_validation_spikein 1-2 min per run; per-run times in
`data/reads/logs/11_depth_runtime.tsv`.
`19_depth_common.py` holds shared paths/helpers. Runtimes per run are appended to
`data/reads/logs/11_depth_runtime.tsv`; logs in `data/reads/logs/1*_*.log`.

## Methods and parameters (and why)

**Coordinates.** All tables give WBPS contig, 0-based start (`start0`), end, and the locus id
(`tsol_wbps:Lnnn` / `Onnn` / `TsM_` gene id), so they can be re-joined if family membership changes.
Internally a concatenated coordinate system is used (`data/reads/targets/genome_offsets.tsv`).

**Targets (`results/read_based/targets.tsv`).** One row per target; multi-interval targets carry
`blocks` (start0-end;...). Classes: `OAF_modelled` (52 miniprot loci; gene_span, CDS_union, CDS_exon from
`tsol_curated.gff3`), `OAF_orf_fragment` (19; span and ORF), `oncA_like` (18 TsM genes; CDS from WBPS
GFF), +-2 kb `flank_left/right` (clipped at contig ends, other family/oncA-like loci removed),
`array_window` (rule: >= 2 OAF loci on one contig, single-linkage gap <= 20 kb, window = first-to-last
locus; 6 windows), `antigen_contig` / `family_contig` (whole contigs), `busco10_single` /
`busco12_single` (compleasm complete single-copy; CDS exons from the `Codons` column, CDS union, gene
span), `busco10/12_duplicated` (assembled twice; NOT positives), `mito` (NC_004022.1),
`mito_like_wbps` (WBPS sequence aligned to the mitogenome with minimap2 asm20: contigs 02247, 03534,
03831 = probably the assembled TsM mitogenome; scaffold_01048:15834-20377 = NUMT or chimera), `rDNA`
(T. solium rDNA: Rfam SSU/5.8S/LSU hits with score >= 100 from the WBPS GFF (cmscan) united with
megablast hits of `Taenia_rRNA.fa` >= 90 % / >= 100 bp; a contig is the rDNA control when its best
identity to a Taenia rRNA sequence is >= 97 %; other rRNA-like contigs are `rRNA_like_other`),
`wbps_gene` (CDS union of all 12,356 WBPS protein-coding genes) and `window_1kb` (non-overlapping 1-kb
windows). barrnap 1.10.5 in the env has no eukaryote model set ("euk" missing; "fun" would need ~1
CPU-hour of cmsearch) and was not run by default (`--barrnap` enables it); the WBPS Rfam annotation
provides the same information.

**Mappability.** Exact k-mer uniqueness for k = 74 and 100 over the whole reference, both strands
(canonical 64-bit polynomial hash of every k-mer, numpy sort; windows containing N excluded). Per base:
the percentage of the k-mer placements covering that base (fully inside the contig) whose k-mer occurs
once in the genome. Target value (`map74`, `map100`) = mean over the target's bases; `map*_ge50` =
fraction of bases with per-base value >= 50 %. The column used per sample is `map74` for the 2x74 bp
GA IIx run and `map100` otherwise. Because exact uniqueness ignores copies differing by 1-2 mismatches,
`15_sim_mappability.py` maps error-free 74/100-bp reads tiled every 2 bp over all family/oncA-like loci
(+-2 kb) back with bwa-mem2 and reports the fraction placed correctly with MAPQ >= 20 and the fraction
with MAPQ 0 (`results/read_based/sim_mappability_family.tsv`, joined into the long table).

**Multi-map groups.** blastn (-task blastn, -dust no, e <= 1e-5) all-vs-all of the family + oncA-like
locus spans; two loci are linked when an HSP has >= 90 % identity over >= 70 bp (`mmg90`; stricter
`mmg95`: >= 95 % over >= 100 bp); groups = connected components. bwa-mem2 places a read that matches
several loci equally well at one of them at random with MAPQ 0, so only the SUM over a group is
identifiable. The same spans were also searched against the whole genome: `cds_frac_shared_ge90_nonfamily`
= fraction of a locus' CDS covered by >= 90 % / >= 70 bp HSPs to sequence outside any family locus
(reads can be exchanged with unannotated copies too). Overlapping models (L033/L034; L072 = oncA-like
TsM_000552000; O172 inside TsM_000855200) share DNA by construction and are flagged
(`overlapping_family_loci`, `overlapping_in_assembly`).

**Depth (11_depth.sh).** mosdepth 1 thread, `-F 1796` (drops unmapped, secondary, QC-fail and
duplicate-marked reads), overlapping mates counted once (no `--fast-mode`), supplementary alignments
kept (they cover the clipped part of split reads; each read base counted once). bwa-mem2 was run without
`-a`: there are no secondary alignments; a multi-mapping read has one primary placement, random among
equal best hits, with MAPQ 0. Three passes: `-Q 0` (all alignments, `depth_all`), `-Q 1` (for
`frac_mapq0` = 1 - depth(MAPQ>=1)/depth(all) = fraction of aligned bases from MAPQ-0 alignments) and
`-Q 20` (`depth_unique`). Per-base outputs are stored as uint32 arrays
`data/reads/depth/<RUN>/q{0,1,20}.depth.npy` (sum checked against the bedGraph), the bedGraphs deleted.
Per-base depth on all family/oncA-like contigs is kept as
`data/reads/depth/<RUN>/family_contigs_perbase.tsv.gz`.

**Baseline.** Median over the 678 complete single-copy BUSCO odb10 genes of the mean all-alignment
depth over their CDS union (unique-mode baseline likewise from MAPQ>=20 depth). Bootstrap (500
resamples of genes) gives its CI. Checked against: BUSCO odb12 median, BUSCO exon median, and the
mode of the 1-kb window depth distribution (windows without N, mappability >= 0.9) - all in
`sample_baselines.tsv`.

**GC correction.** Ratio (depth/baseline) vs target GC fitted by LOWESS (frac 0.3, 3 robustifying
iterations) at two scales: exon scale (BUSCO odb10 CDS exons >= 50 bp, mappability >= 0.9; applied to
CDS exon/union targets) and window scale (1-kb windows overlapping single-copy BUSCO gene spans,
mappability >= 0.9; applied to spans, flanks, arrays, contigs, controls and genome windows). GC outside
the 1st-99th percentile of the fitting data is clamped. Each curve is rescaled so that the single-copy
units have median corrected ratio exactly 1. A curve fitted on all genome windows is kept as a
sensitivity check (`*_genomeGCfit` columns in `collapsed_summary.tsv`). Curves and binned observed
ratios: `gc_bias_curves.tsv`, `gc_bias_binned_observed.tsv`. Controls (mito/rDNA) have GC far outside
the fitted range: use their raw ratio.

**Uncertainty.** (a) Empirical null per target: 300 single-copy units of exactly the target's length,
matched for GC (+-0.03, widened to 0.06/0.10 if needed): contiguous stretches of BUSCO odb10 CDS
(exons concatenated) for CDS-type targets, genomic intervals containing a random point of a BUSCO gene
for all other targets; each GC-corrected with the same model. `null_*_lo/hi` = its 2.5/97.5 %
quantiles (a locus inside this interval is indistinguishable from single copy), `z_*` = (ratio - null
median) / (1.4826 x MAD) (round 2: column removed, S3-14), `null_quantile_all` / `null_quantile_unique` (round 2;
replace `p_emp_*`) = mid-rank quantile of the target's ratio in its 300-unit matched null, (#null < ratio + 0.5 x
#null == ratio) / n: 0 = below every null unit, 1 = above every one; a position in the null, not a test (an
interim `null_tail_fraction_*`, a doubled two-sided tail fraction, was withdrawn). BUSCO targets are not matched to their own
gene. (b) Per-target 95 % CI, primary (`ci_all_low/high`): calibration by the matched null,
[ratio / null_hi, ratio / null_lo]. This is used because locus-to-locus systematic variation (GC
residuals, mappability, local library bias) dominates at these depths and is exactly what the null
spread measures. Secondary (`boot_ci_low/high`): block bootstrap of 100-bp blocks within the target
combined with the bootstrap of the baseline (sampling noise only; narrower; do not use alone).

**Calls.** `cn_call_all` = "1" when `norm_all_gc` is inside the matched null interval, else
round(ratio). Flags: `ge1.5`, `ge2.5`, `lt0.5_possible_deletion_divergence_or_het_loss`,
`inside_null`/`above_null`/`below_null`, `short_lt300bp`, `contig_edge`, `low_mappability` (< 0.8 for
the sample's read length), `mapq0_gt20pct`, `multimap_group:<id>`, `no_flank`, `low_depth_sample`
(baseline < 15x), `null_n=<n>` (< 100 matched units). Ratio 1.0 = the dosage of single-copy BUSCO
genes, i.e. 2 copies per diploid genome; 1.5 can be a heterozygous duplication (3 copies per diploid
genome) or pooled material with copy-number variation; 0.5 a heterozygous deletion, a divergent
haplotype mapping elsewhere, or a locus assembled twice.

**Family dosage (`family_dosage.tsv`).** Per sample x group (each subfamily_bestseed, all OAF, the 52
modelled loci, the 10 named-subfamily ("core") loci, divergent, ORF-only, complete models, oncA-like,
each mmg90 group, each array): all-alignment depth over the UNION of the members' CDS (overlapping
models counted once) / (baseline x length) (`dosage_ratio_raw`) and with the exon GC model
(`dosage_ratio_gc`); `implied_copies` = n assembled x dosage; `sum_copy_estimates` = sum of the
per-locus ratios. CIs: 1000 draws in which every member is replaced by a length- and GC-matched
single-copy CDS unit (calibration interval as above). What it captures: reads from unassembled copies
that are similar enough to map to an assembled copy (the spike-in measures how similar). What it
cannot capture: copies too divergent for 74-100 bp reads to align (left to the planned
assembly-free/k-mer analysis).

**Genome-wide scan (13).** 1-kb windows with >= 500 ACGT bases (mitochondrial contig excluded); ratio =
GC-corrected all-alignment ratio. Adjacent windows with ratio >= 1.5 (and separately >= 2) merged per
sample; the union of regions is re-evaluated in every sample. Excess = sum((ratio-1) x length) over
windows >= threshold; read-implied nuclear size = sum(ratio x length) over all windows (assembled
sequence only; reads that do not map are not included). Gene context: CDS-union ratio of all WBPS
genes, risk difference and ratio of proportions >= 1.5x of family loci vs all genes (round 2; the Fisher /
Mann-Whitney p values of round 1 were removed, S3-14), percentiles, and ratio by T. solium
orthogroup size (`results/orthology/tsol_gene_orthology.tsv`, `n_tsol_wbps`).

**Zero-coverage blocks.** `zero_coverage_blocks.tsv`: per run, stretches >= 500 bp with no alignment
at all (absent from that genome, or too divergent to align), with overlapping genes/family loci.

**Spike-in (14).** minimap2 2.31 `-c -x asm20 -DP --dual=no` self-alignment of the reference with
WBPS-annotated repeats hard-masked; pairs of segments >= 1 kb, each copy overlapping no other
alignment (>= 80 %, >= 300 bp) = exactly two assembled copies; not mito/rDNA; up to 4 per identity bin
(0.86-0.92, 0.92-0.95, 0.95-0.97, 0.97-0.985, 0.985-0.995, >= 0.995), one pair per contig; plus all
qualifying pairs that involve family loci and the duplicated BUSCO genes. Copy B of every pair is
replaced by N (`data/reads/targets/spikein/ref_masked.fa`, bwa-mem2 index). For each run, all
non-duplicate read pairs with an alignment overlapping A or B (+-1 kb) are extracted (both mates, also
unmapped mates), re-mapped with bwa-mem2 mem default parameters (as agent A, 1 thread) to the masked
reference and, as a control, to the original reference. Unmapped reads are not re-mapped (masking
removes sequence, so it cannot create a hit for a read that had none). recovery = (after_A -
before_A) / before_B; expected 1 when all reads of B now align to A.

## Agent B2 additions (454 replicates, honest uncertainty, reframed dosage, figures)

**Libraries and genotype groups** (`19_depth_common.LIBRARIES`).
* The labels follow the variant agents (`sample_identity_notes.md`):
  * SRR524725 = "TsM genotype A (Illumina)"
  * SRR522869 = "TsM reference genotype (454 Titanium)"
  * SRR522868 = "TsM pool (454 GS20)"
  * SRR646564 / SRR650708 = "Peru genotype 1 (HiSeq; same genotype, two libraries)"
  * SRR644531 = "Peru genotype 2 (454)"
  * SRR14668031 = "Zambia (unusable for depth)"
* They are added as columns `platform`, `library_type` and `genotype_group` to `locus_depth_copy_number.tsv`
  and `sample_baselines.tsv`.
* `INTERPRETABLE` = the five libraries used for across-library statistics. SRR644531 is excluded: its
  single-copy BUSCO null is 0.04-3.99 (2.5-97.5 %) and its window mode is 0.12x the baseline. Its ratios are
  still reported.
* Flags:
  * `low_depth_sample` now means a baseline < 2x (Zambia only);
  * `depth_lt15x` marks 2-15x (the 454 runs).

**Targets** are unchanged (`targets.tsv` from agent B's run). The family team has since re-written
`results/antigen_family/family_loci.tsv` and `family_copy_number.tsv`. Everything here is conditional on the
locus list frozen in `targets.tsv` and keyed on WBPS coordinates. `12_copy_number.py` no longer requires the
old `family_copy_number.tsv` format.

**454 runs.**
* Same pipeline and definitions as for Illumina: mosdepth -F 1796, baseline = median BUSCO odb10 CDS depth,
  GC curves (flat for the 454 Titanium library, 0.84-1.12), matched nulls and calibrated CIs.
* Mappability column `map100`.
* Duplicates in single-end 454 data are marked by samtools markdup on 5' position + strand. Independent reads
  from collapsed copies are therefore increasingly marked as depth rises.
* `11_depth.sh` adds a pass `q0dup` (-F 772, duplicates kept) for every run.
* `12_copy_number.py` reports `norm_all_withdup_gc` (own baseline and GC curve) and `dup_fraction`.
* `16_cross_library.py` reports the duplicate fraction by ratio bin and the offset with duplicates kept.
* `14_validation_spikein.sh` now handles single-end reads (they come out of `samtools fastq -0`) and was run for
  SRR522869 and SRR522868.

**Reproducibility model (`16_cross_library.py` -> `library_reproducibility.tsv`).**
* For each library pair: log2(ratio_A / ratio_B) for
  * 1-kb windows (>= 500 ACGT, non-mitochondrial);
  * WBPS gene CDS unions >= 300 bp;
  * family-locus CDS.
* Ratio types: all alignments, MAPQ >= 20, and duplicates kept.
* Binned by the geometric mean of the two ratios (0.8-1.2, 1.2-1.5, 1.5-2.5, 2.5-5, 5-10, > 10). Per bin:
  median, 1/2.5/25/75/97.5 % quantiles, robust SD, the 99th percentile of |d|, the fraction A < B, and the
  expected Poisson SD.
* Pairs with zero depth in either library are excluded from the log statistics (`n_zero_in_one`).
* The technical model is the same-genotype pair SRR650708 vs SRR646564. The single-library 95 % half-width is
  hw = (q97.5 - q2.5) / (2 sqrt 2) in log2 units: equal, independent errors in the two libraries are assumed.
  The gene model is used for CDS targets and the window model for everything else.

**Offset checks** (`library_offset_checks.tsv`). For each pair and window subset (gm 0.8-1.2, >= 2, 2-10):
* median offset and fraction A < B;
* Spearman correlation of the offset with log ratio and with GC, and the offset per GC tercile;
* offset by mappability (map74 >= 0.95) and by repeat annotation;
* offset with duplicates kept, with MAPQ >= 20, and without GC correction;
* median duplicate fraction.

**Read-level checks** (`read_level_checks.tsv`; pysam, 1 thread). Regions: the TSOL18 unit, the TSOL16
contig, 40 random collapsed windows (geometric mean of GA IIx and 454 Ti ratio 2.5-10, map74 >= 0.9) and 40
random single-copy BUSCO spans (fixed seed). For each library, the ratio is recomputed from aligned bases of
read subsets, each normalised by the same subset in the BUSCO spans:
* all reads;
* reads with mismatches (NM minus indel bases) <= 2 % or <= 4 % of aligned length;
* MAPQ >= 20;
* proper pairs (or single-end reads);
* soft-clip <= 10 %;
* MAPQ 0.

**Cross-library table** (`copy_number_cross_library.tsv`).
* Rows:
  * all family / oncA-like CDS unions;
  * array windows and antigen contigs;
  * mitochondrion and rDNA, as raw ratios (GC outside the fitted range);
  * 5 random BUSCO genes;
  * two regions computed directly from the depth arrays: the TSOL18 tandem unit (contig_01408:1-5363) and
    the downstream rest of that contig (5364-18098). These use the window-scale GC curve, with per-library CIs
    borrowed from the whole-contig target.
* Columns:
  * `ratio_<run>`, `ci_lo_/ci_hi_<run>` (per-library calibrated), `null_lo_/null_hi_<run>`,
    `ratio_unique_/ratio_withdup_<run>`;
  * `median_5`, `min_5`, `max_5` (five interpretable libraries) and `*_6`;
  * `median_/min_/max_illumina`;
  * `tech_interval_lo/hi` = median_5 x 2^(+-hw);
  * flags `ge1.5_in_all_illumina`, `ge1.5_in_all_five`, `ge1.5_in_all_six`, `single_copy_in_all` (inside the
    matched null in all five) and `discordant_between_libraries`. The last requires a pair of libraries with
    non-overlapping per-library CIs AND log2(max/min) > the 99th percentile of |d| in the Peru-pair model at
    that ratio. With 10 library pairs, some false flags are expected.
  * a conservative verbal `call`, and `uncertainty_statement`.

**Depth x allele fraction** (`af_depth_compatibility.tsv`).
* PSV read counts come from pysam pileup: duplicates, secondary and QC-fail reads excluded; base quality >= 13;
  MAPQ >= 0. Sites: TSOL18 H69Y 01408:2240; TSOL16 T37M 02541:4602 and Y38H 02541:4604.
* Copies per haploid genome N (1-20), with j of the N copies carrying the PSV (0..N). The log-likelihood is
  Binomial(k; n, j/N, clipped to 0.005-0.995) + Normal(log2 ratio; log2 N, sd).
* sd combines the library's matched-null spread ((log2 hi - log2 lo) / 3.92) with the Peru-pair technical SD.
* "Compatible" = profile log-likelihood within 1.92 of the maximum.
* Joint rows: the Peru genotype 1 pair (summed, same N and j), and the intersection over the five libraries.

**Tiered dosage** (`family_dosage.tsv`).
* Per-library group rows come from `12_copy_number.py` (`data/reads/depth/family_dosage_per_library.tsv`; old
  columns kept). New groups:
  * tier1_named_core_10, tier2_complete_models_15, tier3_all_modelled_52, tier4_orf_only_fragments_19,
    tier5_oncA_like_18, all_OAF_71;
  * each also `|excl_repeat_ge0.5`, i.e. without loci whose CDS `repeat_frac` >= 0.5.
  * These use a separate RNG, so the old groups are unchanged.
* `16_cross_library.py` adds:
  * `gene_equivalents` = dosage_ratio_calibrated x CDS-union bp / 513 bp (513 = median CDS of the 15 complete
    OAF models). For tier (v) also `*_oncA_scale` (/ 603 bp = median oncA-like CDS).
  * `ACROSS_LIBRARIES` rows with median/min/max over the five interpretable libraries (and `*_6`), counts of
    loci >= 1.5x in all Illumina / all five / all six, single-copy-in-all counts, and repeat counts.
  * per-locus rows for tier (i).
* `implied_copies*` (n loci x ratio) is kept for continuity only.

**Genome-wide** (`13_genomewide_scan.py`): adds `platform`, `genotype_group`,
`noise_floor_frac_busco_windows_ge{1.5,2.0}` (windows overlapping single-copy BUSCO genes), the
duplicates-kept read-implied size and fractions, and a `note` per run. The consistency regions still use
libraries with baseline >= 15x (the three Illumina).

**Samtools cross-check** (`14_validation_samtools_check.py`): adds the 454 runs, region 01408:1-6000, L012/L013,
and `ratio_lead_style` (samtools mean / per-base median over all BUSCO odb10 CDS exon bases, no GC correction).

**Figures** (`18_figlib.py` mirrors and imports `workflow/10_antigen_family/figstyle.py`).
* The palette was checked with the dataviz validator. With `--pairs all` only blue / orange / aqua pass, so hue =
  isolate/genotype group and marker or line style = library.
* `18_fig_depth_tracks.py` -> `fig_read_depth_loci.*`. Bins are 200 bp (Illumina) and 500 bp (454), with a
  1-kb-context GC correction.
* `18_fig_copy_number_overview.py` -> `fig_copy_number_overview.*`.
* Captions, with exact definitions and n: `results/read_based/fig_read_depth_captions.md`.

**Runtimes** (1 thread, nice 10):
* 11_depth: 454 runs 13-17 s per pass; q0dup pass for Illumina 48-60 s.
* 12_copy_number, 7 runs: ~3.5 min.
* 13_genomewide_scan, 7 runs: ~8 min.
* 14 spike-in, 454 runs: 18-47 s.
* 16_cross_library: ~1 min.
* 18 figures: ~2 min + 30 s.
