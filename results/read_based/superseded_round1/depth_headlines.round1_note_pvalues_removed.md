# Read-depth copy number: headline numbers (agents B and B2; a note for the team lead, not the final summary)

## Libraries

| run | material / genotype (variant agents) | platform | single-copy baseline | used for |
|---|---|---|---|---|
| SRR524725 | Mexico TsM genotype A | GA IIx, PE 2x74 | 32.2x | all |
| SRR522869 | Mexico TsM reference genotype (the WBPS19 consensus follows it) | 454 Titanium, SE ~442 bp | 9.25x | all |
| SRR522868 | Mexico TsM pool of >= 2 genotypes | 454 GS20, SE ~104 bp | 5.35x | all |
| SRR646564 | Peru genotype 1 | HiSeq PE 2x104 | 21.4x | all |
| SRR650708 | Peru genotype 1 (same genotype, second library) | HiSeq mate-pair | 15.4x | all |
| SRR644531 | Peru genotype 2 | 454 | 4.1x | **not interpretable** (see below) |
| SRR14668031 | Zambia | MiSeq | 0.43x | unusable |

**Why SRR644531 is excluded.**
* Its coverage is extremely uneven. Single-copy BUSCO genes span 0.04-3.99x (2.5-97.5 %; robust SD 1.00), and
  30 % of them fall below 0.5x.
* The 1-kb-window mode sits at 0.12x of the BUSCO baseline, and the GC dependence is strong (0.6-3.9x).
* Its ratios are reported in every table, but all across-library statistics, flags and calls use the five
  interpretable libraries.

**Definitions.**
* Ratio 1.0 = the depth of 678 complete single-copy BUSCO odb10 genes. All Illumina libraries and SRR522869
  are single homozygous genotypes, so 1.0 = one copy per haploid genome.
* Ratios are all-alignment (MAPQ >= 0), duplicates excluded, GC-corrected.
* **Every headline number below is a five-library median with its range.** The per-library calibrated
  "95 % CI" (`ci_lo_/ci_hi_*`) is kept in the tables but is NOT a statement of uncertainty for high-copy loci
  (section 2).

**Tables.**
* `copy_number_cross_library.tsv`: one row per locus, array, contig, tandem unit and control.
* `library_reproducibility.tsv`, `library_offset_checks.tsv`, `read_level_checks.tsv`.
* `af_depth_compatibility.tsv`, `family_dosage.tsv`.
* `locus_depth_copy_number.tsv`: long table, now with all 7 runs and the columns `platform`, `library_type`,
  `genotype_group`, `norm_all_withdup_gc` and `dup_fraction`.
* `collapsed_summary.tsv`.
* Figures: `fig_read_depth_loci.*` and `fig_copy_number_overview.*`, with captions in
  `fig_read_depth_captions.md`.
* Methods: `workflow/12_reads/README_depth.md`.

## 1. Named antigens

Values are the CDS-union ratio. The **range** is the across-library uncertainty, and the "technical" column is
the single-library 95 % interval from the same-genotype Peru-Peru model (section 2) at the median.

| locus | Mex GA IIx | Mex 454 Ti | Mex 454 GS20 | Peru1 PE | Peru1 MP | (Peru2 454) | median (range), 5 libraries | technical | call |
|---|---|---|---|---|---|---|---|---|---|
| **TSOL18 tandem unit** (01408:1-5363) | 6.47 | 4.10 | 3.97 | 4.53 | 5.67 | (2.29) | **4.5 (4.0-6.5)** | 3.6-5.8 | collapsed, >= 3.5x in every library |
| TSOL18 L050 CDS | 7.95 | 3.81 | 3.31 | 4.20 | 5.78 | (3.13) | 4.2 (3.3-8.0) | 3.2-5.5 | collapsed, >= 3x everywhere; discordant (GA IIx high) |
| 01408 downstream 5.4-18.1 kb | 3.01 | 1.85 | 2.01 | 2.19 | 2.66 | (0.90) | 2.2 (1.8-3.0) | 1.7-2.8 | >= 1.5x everywhere |
| **TSOL16 contig** (02541, 6.7 kb) | 5.05 | 3.67 | 3.52 | 4.10 | 4.72 | (4.61) | **4.1 (3.5-5.1)** | 3.2-5.2 | collapsed, >= 3.5x everywhere |
| TSOL16 L079 CDS | 5.23 | 3.74 | 4.00 | 4.06 | 4.69 | (2.94) | 4.1 (3.7-5.2) | 3.1-5.3 | collapsed |
| **Tso31 L012** | 1.05 | 1.09 | 1.14 | 1.04 | 1.22 | (0.00) | **1.1 (1.0-1.2)** | 0.9-1.4 | single copy (inside null in all five) |
| Tso31-like L013 | 1.72 | 1.30 | 0.98 | **0.17** | **0.20** | (0.12) | Mexico 1.0-1.7; Peru1 0.17-0.20 | - | 4,585-bp deletion in Peru genotype 1 (variant agents) |
| Tso31-like L111 (contig edge) | 3.40 | 2.09 | 1.75 | 1.69 | 2.97 | (4.01) | 2.1 (1.7-3.4) | 1.6-2.8 | >= 1.5x everywhere |
| TSO45 L011 (contig edge) | 2.84 | 2.25 | 2.14 | 1.96 | 2.34 | (1.30) | 2.3 (2.0-2.8) | 1.7-3.0 | >= 1.5x everywhere |
| TSO45 L014 (mmg90_06) | 2.39 | 1.16 | 1.10 | 1.55 | 1.64 | (0.35) | 1.6 (1.1-2.4) | 1.2-2.1 | >= 1.5 in Illumina only; group sum only |
| TSO45 L047 | 2.08 | 0.82 | 1.25 | 1.19 | 1.16 | (0.42) | 1.2 (0.8-2.1) | 1.0-1.5 | elevated in GA IIx only; discordant |
| TSO45 L119 (mmg90_04) | 5.88 | 4.33 | 4.35 | 4.37 | 4.87 | (2.53) | 4.4 (4.3-5.9) | 3.4-5.7 | >= 4x everywhere; group sum only |
| TSO45 O185 (168 bp, mmg90_04) | 1.73 | 0.14 | 0.84 | 0.87 | 1.92 | (0.74) | 0.9 (0.1-1.9) | - | not identifiable alone |
| array contig_00794 (36.6 kb) | 1.28 | 0.90 | 1.06 | 0.95 | 1.13 | (0.16) | 1.1 (0.9-1.3) | 0.9-1.3 | the array as assembled is not collapsed |
| array contig_00923 (L022/L023) | 9.15 | 7.08 | 6.88 | 8.03 | 9.72 | (3.28) | 8.0 (6.9-9.7) | 6.4-10.0 | collapsed |

**The lead's samtools check is reproduced** (`samtools_crosscheck.tsv`, column `ratio_lead_style`). It uses
samtools mean depth divided by the per-base median over all BUSCO CDS exon bases, with no GC correction:

| region | Mex GA IIx | 454 Ti | 454 GS20 | Peru2 454 | Peru1 PE | Peru1 MP |
|---|---|---|---|---|---|---|
| 01408:1-6000 (TSOL18) | 6.79 | 3.69 | 4.04 | 2.96 | 4.39 | 5.71 |
| contig_02541 (TSOL16) | 5.42 | 3.62 | 3.79 | 5.43 | 4.26 | 5.00 |
| L012 CDS (Tso31) | 0.99 | 1.16 | 1.16 | 0.00 | 1.06 | 1.22 |

* At 5-9x, the integer per-base median of a 454 library is coarse (5 or 9 reads). Lead-style ratios for 20
  random BUSCO genes therefore have medians of 1.12-1.25 in the 454 libraries, against 1.0 by construction in
  the pipeline.
* samtools and mosdepth depths agree to < 1e-5 in the 454 runs.

**TSOL18 = copies of the 5,363-bp unit per haploid genome:**

| library | copies |
|---|---|
| Mexico GA IIx | 6.5 |
| Mexico 454 Ti | 4.1 |
| Mexico 454 GS20 | 4.0 |
| Peru1 PE | 4.5 |
| Peru1 MP | 5.7 |

Median 4.5, range 4.0-6.5. The rest of contig_01408 (5.4-18.1 kb) is at 2.2 (1.8-3.0): a second,
lower-copy collapsed segment, not single copy.

**Integer copy numbers compatible with depth AND PSV allele fraction** (`af_depth_compatibility.tsv`).

*Model and assumptions.*
* Copies per haploid genome N = depth ratio, assuming a homozygous genotype. This is violated for the
  SRR522868 pool.
* log2 ratio ~ Normal(log2 N, sd), where sd = the library's matched-null spread combined with the Peru-pair
  technical spread (0.20-0.35 log2 units).
* PSV reads ~ Binomial(n, j/N).
* "Compatible" = profile likelihood within 1.92 log units of the best.

*TSOL18*, using unit depth and Y69 (AF017788 H69Y, contig_01408:2240):

| library | Y69 reads (alt/total) | compatible N | best (N:j) |
|---|---|---|---|
| Mex GA IIx | 53/239 | 5-9 | 8:2 |
| Mex 454 Ti | 8/34 | 4-5 | 4:1 |
| Mex 454 GS20 | 6/20 | 4-5 | 4:1 |
| Peru1 PE | 22/79 | 4-5 | 4:1 |
| Peru1 MP | 23/87 | 4-8 | 6:2 |
| Peru1, both libraries jointly | - | 4-6 | 5:1 |

* **Only N = 5 is compatible with every library separately.**
* Peru genotype 2 has 0 of 15 Y69 reads: no Y69 copy is detected.
* With the CDS-union depth instead of the unit depth, no single N fits all libraries (GA IIx 8-12, GS20 3-5).

*TSOL16*, using contig depth and the TSOL16B-type T37M (Y38H gives the same result):

| library | B-type reads (alt/total) | compatible N |
|---|---|---|
| Mex GA IIx | 45/159 | 4-7 |
| Mex 454 Ti | 13/40 | 3-5 |
| Mex 454 GS20 | 7/26 | 3-4 |
| Peru1 PE | 21/104 | 4-5 |
| Peru1 MP | 19/68 | 4-7 |
| Peru1, both libraries jointly | - | 4-5 |

* **N = 4, with one B-type copy, is compatible with every library**, and N = 5 with all but GS20.

## 2. How reproducible is a single-library ratio? (`library_reproducibility.tsv`)

Same genotype, two libraries (SRR650708 MP vs SRR646564 PE): log2(MP/PE) by bin of the geometric-mean ratio.

| bin | 1-kb windows: median (2.5-97.5 %), n | genes (CDS >= 300 bp): median (2.5-97.5 %), n | single-library 95 % factor, windows / genes |
|---|---|---|---|
| 0.8-1.2 | +0.00 (-0.43 to +0.46), 94,125 | +0.00 (-0.41 to +0.46), 9,265 | x/÷ 1.24 / 1.24 |
| 1.5-2.5 | +0.17 (-0.23 to +0.73), 7,600 | +0.23 (-0.23 to +0.96), 485 | 1.27 / 1.34 |
| 2.5-5 | +0.17 (-0.23 to +0.76), 5,419 | +0.27 (-0.25 to +0.84), 265 | 1.28 / 1.30 |
| 5-10 | +0.13 (-0.24 to +0.67), 3,836 | +0.26 (-0.20 to +0.91), 121 | 1.25 / 1.31 |
| > 10 | +0.10 (-0.29 to +0.66), 3,564 | +0.14 (-0.53 to +1.09), 107 | 1.26 / 1.49 |

**What the Peru-pair model shows.**
* At single copy the two libraries agree with no bias, but in collapsed sequence the mate-pair library reads
  systematically **7-21 % higher** (median +0.10 to +0.17 log2 for windows, +0.14 to +0.27 for genes). The 95 % range of a single-library ratio is
  about x/÷ 1.25-1.5, wider than counting noise (Poisson SD of the log2 difference 0.04-0.15).
* **In MAPQ >= 20 mode the MP excess disappears**: median +0.02 over 17,913 windows >= 2x, against +0.15 for
  all alignments. The MP library places more MAPQ-0 (multi-mapping) reads into collapsed sequence.
* Library-to-library differences of 20-30 % in collapsed sequence are therefore normal for the SAME DNA. The
  old per-library CIs did not contain them (TSOL18 PE 4.20 vs MP 5.78).

**Mexico, three libraries of different platforms (and different genotypes).** Median log2(454 / GA IIx) by
ratio bin, over 1-kb windows:

| pair | 0.8-1.2 | 1.5-2.5 | 2.5-5 | 5-10 | > 10 | windows >= 2x where 454 < GA IIx |
|---|---|---|---|---|---|---|
| 454 Ti / GA IIx | -0.02 | **-0.38** | **-0.41** | -0.33 | -0.31 | 76 % |
| 454 GS20 / GA IIx | +0.03 | -0.27 | -0.36 | -0.41 | -0.59 | 81 % |
| 454 GS20 / 454 Ti | +0.05 | +0.08 | +0.04 | -0.08 | -0.31 | - |
| Peru1 PE / Mex GA IIx | +0.02 | -0.17 | -0.23 | -0.13 | -0.03 | 68 % |
| Peru1 MP / Mex GA IIx | +0.03 | -0.01 | -0.05 | -0.01 | +0.05 | - |

Gene-level offsets are larger: Ti/GA IIx -0.51 to -0.69 at 1.5-10x.

## 3. Illumina GA IIx vs 454: conclusion

* **The GA IIx library is systematically higher than both 454 libraries in collapsed sequence.**
  * About x1.3 (median offset -0.31 to -0.41 log2) in every ratio bin >= 1.5, in 76-81 % of collapsed windows.
  * There is no offset at single copy.
  * This is a genome-wide step, not a locus-specific deviation.
* The two 454 libraries agree with each other up to 10x, although they differ in read length (104 vs 442 bp)
  and genotype content.
* TSOL18 (GA IIx 6.5-8.0 vs 454 3.3-4.1, i.e. -0.7 to -1.3 log2) is at the far end of this shift. It lies
  inside the 2.5-97.5 % spread of the window-level difference (-1.72 to +1.04 at 2.5-5x).

**Tested and excluded as the main cause.** These are data checks on collapsed windows >= 2x, Ti vs GA IIx:
* **Duplicate marking.** With duplicates kept in both libraries the offset is -0.372, identical to -0.372 with
  duplicates removed. GS20: -0.30 vs -0.39. At TSOL18 and TSOL16 the duplicates-kept 454 ratios are unchanged
  or lower (3.50 / 3.92 for Ti).
* **MAPQ / multimapping.** MAPQ >= 20 gives -0.372. At TSOL18 0 % of GA IIx bases are MAPQ 0.
* **GC correction.** Raw ratios without GC correction give -0.352. The offset grows only modestly with GC
  (terciles -0.30 / -0.37 / -0.43).
* **Mappability and repeats.** The offset is -0.35 for map74 >= 0.95 vs -0.40 below; -0.38 vs -0.35 by repeat
  annotation.
* **Divergent copies captured only by short reads.**
  * At the TSOL18 unit, the GA IIx ratio is 7.41 with all reads, 7.33 with reads <= 2 % mismatches, and 6.97
    with proper pairs only.
  * The spike-in shows 454 Titanium recovers reads from 86-92 %-identical copies at least as completely as
    2x74 Illumina: 0.88 vs 0.79; OAF pairs 0.51-0.89 vs 0.45-0.90.
  * The 104-bp GS20 reads behave like the 442-bp Ti reads.
* **Read length.** GS20 ≈ Ti (above).

**Not excluded.**
* Platform- and library-specific amplification or coverage bias in repetitive DNA (emPCR vs bridge PCR, DNA
  preparation). The Peru-pair result proves such library effects exist at the 7-21 % level even on one
  platform.
* A real genotype difference: GA IIx = genotype A vs the 454 libraries = reference genotype / pool.
  * A global, near-uniform excess over 16,000 collapsed windows is more simply technical than biological.
  * Individual loci (TSOL18, L047, L014, L111) could still differ between genotypes.
  * **This cannot be decided with one library per genotype.**
* Peru genotype 1 PE also reads 11-15 % below GA IIx in collapsed windows, and its MP library ~0 %. The size of
  the "GA IIx excess" depends on which library it is compared with.

## 4. Family dosage, reframed (`family_dosage.tsv`; rows `ACROSS_LIBRARIES`; median and range over 5 libraries)

**Gene-equivalents** = sum over the union of member CDS of (ratio x bp) / 513 bp, the median CDS of the 15
complete OAF models. Fragments therefore count by their length. "Assembled" = the same sum with ratio 1.

| tier | loci | >= 1.5x in all 3 Illumina / all 5 | dosage (length-weighted ratio) | gene-equivalents (assembled) | without loci >= 50 % RepeatMasker |
|---|---|---|---|---|---|
| (i) 10 named-subfamily core loci, individually | 10 | 6 / 5 | per locus, section 1 | 19.8 (19.2-30.9) (9.8) | 2 loci left (TSOL18, TSOL16): 6.3 (5.7-10.0) (1.6) |
| (ii) 15 complete models | 15 | 7 / 6 | 2.08 (1.86-2.98) | 32.8 (29.4-46.9) (15.8) | 12 loci: 25.3 (22.8-36.7) |
| (iii) 52 modelled loci | 52 | 31 / 26 | 2.85 (2.55-3.37) | 151 (135-178) (52.9) | 34 loci: 97 (88-116) |
| (iv) 19 ORF-only fragments, separately | 19 | 11 / 9 | 3.22 (2.87-3.64) | 35.9 (32.1-40.7) (11.2) | 11 loci: 25.8 (22.9-28.8) |
| (v) 18 oncA-like genes | 18 | 7 / 6 | 2.66 (2.36-3.74) | 77 (69-109) on the OAF scale; 66 (59-93) per 603-bp oncA-like CDS (assembled 29.1 / 24.8) | 7 loci: 20.7 (18.6-25.6) |
| all 71 OAF loci (for continuity) | 71 | 42 / 35 | 2.90 (2.60-3.34) | 186 (167-214) (64.1) | 45 loci: 123 (111-139) |

**How to read this table.**
* The old "71 loci -> 205-237 copy-equivalents" (loci x ratio) is superseded. Expressed as genes, the same
  depth is ~190 (167-214) gene-equivalents of sequence for all 71 loci, or ~150 (135-178) for the 52 modelled
  loci. Only the 15 complete models are genes in the usual sense: they carry ~33 (29-47) gene-equivalents,
  i.e. ~2x their assembled number.
* Of the 71 OAF loci:
  * 10 are single copy in all five libraries;
  * 4 are < 0.5 in at least one library (L013 deletion; L124/L126 multimap pair; O185);
  * 14 are "discordant between libraries", i.e. non-overlapping per-library CIs AND a difference beyond the
    99th percentile of the Peru-pair model.
* **RepeatMasker annotation is not a transposon flag here.** 26 of 71 OAF loci and 11 of 18 oncA-like genes
  have CDS >= 50 % RepeatMasker-annotated. This includes 8 of the 10 named core loci, among them single-copy
  Tso31 (L012, 100 %). RepeatModeler evidently built repeat families from the OAF genes themselves. Numbers
  without these loci are given, but excluding them removes most of the family.
* **These are dosage estimates conditional on the current locus list**, frozen in `targets.tsv`. The family
  team re-wrote `family_loci.tsv` / `family_copy_number.tsv` after it was built. Every table is keyed on WBPS
  coordinates (`contig`, `start0`, `end`) so it can be re-joined to the revised list.
* Copies < ~85-90 % identical to an assembled locus are invisible to depth: spike-in recovery is 0.72-0.89 at
  86-92 % identity and 0.36-0.90 for the OAF pairs (validation_notes.md).

## 5. Genome-wide (1-kb windows; `collapsed_summary.tsv`)

| | Mex GA IIx | Peru1 PE | Peru1 MP | Mex 454 Ti | Mex 454 GS20 |
|---|---|---|---|---|---|
| assembly >= 1.5x (noise floor*) | 17.2 % (2.1 %) | 15.3 % (1.3 %) | 16.4 % (1.3 %) | 15.0 % (2.8 %) | 15.2 % (1.3 %) |
| assembly >= 2x (noise floor*) | 13.9 % (0.9 %) | 12.8 % (0.8 %) | 14.2 % (0.9 %) | 10.6 % (0.7 %) | 11.5 % (0.4 %) |
| read-implied nuclear size, duplicates removed | 222 Mb | 221 Mb | 236 Mb | 196 Mb | 190 Mb |
| ... duplicates kept | 239 Mb | 228 Mb | 246 Mb | 208 Mb | 220 Mb |

\* Noise floor = fraction of windows overlapping single-copy BUSCO genes that pass the same threshold.

* **Read-implied nuclear size: 190-236 Mb over the five interpretable libraries** (duplicates removed), or
  208-246 Mb with duplicates kept. The assembly is 122.4 Mb.
* Adding unmapped non-host reads as an upper bound adds 2-20 Mb.
* Single-end 454 duplicate removal depresses high-copy windows. Relative to 1x windows, the deduplicated
  depth is:

  | library | 5-10x windows | > 10x windows |
  |---|---|---|
  | 454 Ti | 0.94x | 0.88x |
  | 454 GS20 | 0.87x | 0.74x |
  | Illumina | 0.98-0.99x | 0.94-0.99x |

  This is why the 454 sizes rise by 11-30 Mb with duplicates kept (Illumina 7-17 Mb).
* Peru2 (SRR644531) gives 167 Mb and 26.5 % >= 1.5x, but its noise floor is 36 %: not used.
* 18.9 Mb in 7,131 regions are >= 1.5x in all three Illumina libraries. Collapse is general (15-17 % of the
  assembly >= 1.5x in all five interpretable libraries).
* Gene level:
  * all genes: 11-14 % are >= 1.5x;
  * orthogroups with >= 10 T. solium members: 38-46 %;
  * OAF loci (round-0 list of 71): 52-73 %; on the FINAL 88 OAF loci 49-67 % per interpretable library
    (`r2_family_dosage_classes.tsv`; round 2: no p values, see `r2_dosage_kmer_headlines.md`);
  * oncA-like: 33-50 %.

**Plain answer.**
* The assembly is collapsed generally. OAF loci are elevated more often than genes in general and somewhat more
  often than genes in other large orthogroups.
* **TSOL18 and TSOL16 are collapsed in every library on every platform:**
  * TSOL18 tandem unit ~4.5 (4.0-6.5) copies per haploid genome; depth + Y69 fraction jointly favour ~5;
  * TSOL16 ~4.1 (3.5-5.1); depth + B-type fraction favour 4, one of them B-type.
* Tso31 is single copy. The Tso31-like L013 is deleted in Peru genotype 1.
* The exact number per locus is uncertain by about +-30-50 % between libraries. **Where the GA IIx library is
  the high outlier, the lower 454/HiSeq values are at least as credible.**

## 6. What cannot be resolved, and why

* **Library vs genotype.**
  * Same-genotype libraries differ by 7-21 % (median) and up to x/÷ 1.5 (95 %) in collapsed sequence.
  * GA IIx vs 454 differ by ~x1.3 genome-wide in collapsed sequence. The GA IIx/454 difference cannot be
    split into platform and genotype components: each Mexican genotype was sequenced on one platform only.
  * Single-library CIs (`ci_*`) understate the uncertainty of high-copy loci. Use the five-library range and
    the technical interval.
* **Dosage is not a count of genes.** Ratio 1.5 can be a duplication in some of the pooled cysts (SRR522868
  pool), or a ~50 %-divergent extra copy. Integer N from depth + AF assumes equal sampling of all copies and a
  homozygous genotype.
* **Multimap groups** (74-104 bp reads, ~90 % identity): only group sums are identifiable (L014/L004;
  L119/O185/O186; L124/L126).
* **Contig-edge loci** (L011, L111 and 15 others) may be partial; their ratio says nothing about sequence
  beyond the contig.
* **Invisible copies.** Copies < ~85-90 % identical to any assembled copy are invisible (spike-in). The
  converse also holds: extra depth may come from copies up to 10-15 % divergent.
* **Unusable libraries.** SRR644531 is not interpretable for copy number (uneven coverage), and SRR14668031
  is unusable (0.43x).
* **Frozen locus list.** The table is conditional on it; family membership is being revised elsewhere.
* **Position in the null.** Each locus is placed in its 300-unit matched single-copy null by `null_all_lo/hi`
  (2.5-97.5 %) and by `null_quantile_*` (mid-rank quantile of the ratio among the 300 null units; 0 = below all, 1 =
  above all). The round-1 empirical p values (`p_emp_*`) and z-scores were removed (round 2, S3-14); no test is made.
