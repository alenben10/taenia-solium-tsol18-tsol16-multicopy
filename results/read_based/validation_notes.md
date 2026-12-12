# Validation of the read-depth copy-number estimates (agent B; 454 runs and cross-library checks added by agent B2)

Table: `validation_copy_number.tsv` (sections `null_busco`, `null_by_length`, `leave_one_out`,
`positive_ctrl`, `spikein`, `spikein_bins`); spike-in detail `spikein_results.tsv`, pairs
`spikein_pairs.tsv`; independent samtools re-computation `samtools_crosscheck.tsv`.
Ratio = depth / baseline (median depth over the CDS of the 678 complete single-copy BUSCO odb10 genes);
`_gc` = after GC correction. SRR14668031 (Zambia, baseline 0.43x) is reported but is not interpretable.

## 1. Nulls (single-copy BUSCO genes, CDS union, GC-corrected, all alignments)

| run | baseline (x) | median | robust SD | 2.5-97.5 % | within 0.75-1.25 | > 1.5 | < 0.5 |
|---|---|---|---|---|---|---|---|
| SRR524725 (Mexico, 2x74) | 32.2 | 1.00 | 0.149 | 0.71-1.45 | 87.9 % | 2.4 % | 0.3 % |
| SRR646564 (Peru, 2x100) | 21.4 | 1.00 | 0.093 | 0.79-1.25 | 96.9 % | 1.5 % | 0 |
| SRR650708 (Peru, mate-pair) | 15.4 | 1.00 | 0.122 | 0.78-1.30 | 95.1 % | 1.5 % | 0 |
| SRR14668031 (Zambia) | 0.43 | 1.00 | 0.81 | 0-3.55 | 24.5 % | 29.6 % | 24.5 % |
| SRR522869 (Mexico 454 Titanium, ~442 bp SE) | 9.25 | 1.00 | 0.195 | 0.63-1.48 | | 2.4 % | 0.4 % |
| SRR522868 (Mexico 454 GS20, ~104 bp SE) | 5.35 | 1.00 | 0.137 | 0.73-1.39 | | 1.6 % | 0 |
| SRR644531 (Peru 454, genotype 2) | 4.11 | 1.00 | **1.00** | **0.04-3.99** | | 36.4 % | 30.1 % |

**454 rows (B2).**
* Independent odb12 null for 454 Ti and GS20: robust SD 0.152 and 0.130; 2.5-97.5 % 0.59-1.41 and 0.75-1.32.
* Exon-level nulls of the 454 libraries are wide, as expected at 5-9x: 0.41-1.75 for exons < 200 bp.
* Leave-one-out effect: <= 0.001.
* GC curves: Ti 0.84-1.12 (window scale), GS20 0.89-1.06.
* The two Mexican 454 libraries therefore give usable gene-level nulls. They are wider than HiSeq, mainly
  through counting noise at 5-9x.
* **SRR644531 is not interpretable for copy number.**
  * 30 % of single-copy genes are < 0.5x and 36 % > 1.5x.
  * The genome-window mode is 0.12x the BUSCO baseline.
  * Coverage rises ~15-fold from GC 0.36 to 0.51.
  * This looks like strongly biased (possibly amplified) DNA from one proglottid. It carries 45 % duplicates.
  * Its ratios are reported but excluded from across-library statistics.

* Independent null (205 odb12 single-copy genes that do not overlap any odb10 gene; not used for the
  baseline): median 0.997 / 0.987 / 0.991, robust SD 0.147 / 0.082 / 0.082, 2.5-97.5 % 0.72-1.40 /
  0.76-1.22 / 0.80-1.23 (Mexico / SRR646564 / SRR650708); > 1.5: 1.0 % in each.
* Unique-only mode (MAPQ >= 20) gives the same null (single-copy genes have essentially no MAPQ-0 reads).
* Exon-level nulls are wider, especially for short exons: Mexico exons < 100 bp 0.49-1.68,
  300-500 bp 0.66-1.48 (95 % ranges). This is why short targets are flagged and why per-locus intervals
  are calibrated on length-matched units.
* Leave-one-out: removing a gene from its own baseline changes its ratio by at most 0.005 (Mexico),
  0.002, 0.0003 - it does not matter.
* Duplicated BUSCO genes (8 genes assembled twice, 16 copies): median ratio 0.49 / 0.54 / 0.53 and
  MAPQ>=20 ratio < 0.5 (mostly ~0) for 12/16 copies - i.e. most are the SAME sequence assembled twice (redundant
  contigs), not real paralogues. They are not positives.
* Baseline check: the mode of the GC-corrected 1-kb-window ratio is 0.97 (Mexico), 1.01, 1.00; raw
  window mode / baseline 0.85, 1.03, 0.95 (the Mexican GA IIx library has strong GC bias: fitted
  window-scale ratio 0.66 at GC <= 0.36 to 1.30 at GC >= 0.52; the HiSeq libraries 0.95-1.03 and
  0.82-1.08). Agent A's independent nuclear median depths (mapping_stats.tsv) are 31 / 23 / 16x.
* samtools cross-check (`samtools depth -a -s -G 0x704`, 27 targets x run incl. TSOL18, TSOL16,
  contig_00794 and 20 random BUSCO genes): mean depth equal to the mosdepth values to < 1e-5 (SRR524725),
  within 0.5 % (SRR646564), 0.1-2.0 % lower (SRR650708 mate-pair; the two tools treat overlapping /
  outward mates and supplementary alignments slightly differently) and within 2.3 % (Zambia).

## 2. Positive controls (raw ratio; no exact truth exists)

* Mitochondrial genome. Reads split between NC_004022.1 and three WBPS contigs that are the assembled
  TsM mitogenome (02247, 03534, 03831; 14.4 kb together). Length-weighted, mitochondrial copies per
  haploid nuclear genome ~ 69 (Mexico), ~147 (SRR646564), ~33 (SRR650708 mate-pair). Order of magnitude
  as expected for a mitochondrial control (tens to hundreds); the spread between libraries is real
  library/tissue variation and shows that controls give no calibration beyond "very high".
* rDNA: one assembled (partial) 18S-5.8S-28S unit (scaffold_02185; 18S 99.4-100 % identical to T. solium
  18S) plus two small fragments. Ratio 104 / 84 / 157 -> on the order of 100 rDNA units per haploid
  genome collapsed onto one assembled unit. contig_01891 (28S-like, Rfam, no Taenia 28S reference in
  Taenia_rRNA.fa) has ratio 92 / 106 / 179 and is probably T. solium 28S too; 379 bp of it are >= 90 %
  identical to human 45S, so host (pig/human) rRNA reads could add to it. Host reads are few
  (host_fraction.tsv: pig 0.02 % / 0.13 % of pairs).

## 3. In-silico collapse spike-in (the quantitative positive control)

Pairs: 31 two-copy segments from a self-alignment of the repeat-masked reference (23 segmental
duplications 1-191 kb, identity 0.86-1.00; 4 pairs that involve OAF loci; 4 duplicated BUSCO genes).
Copy B masked with N, reads of A+B re-mapped (bwa-mem2 default, same as agent A).
recovery = (ratio at A after masking - ratio at A before) / ratio at B before.

| identity of the pair (alignment-block average) | n | Mexico 2x74 | Peru 2x100 | Peru mate-pair | Zambia 2x250 |
|---|---|---|---|---|---|
| 0.86-0.88 | 4 | 0.79 (0.73-0.84) | 0.85 (0.80-0.89) | 0.77 (0.73-0.81) | 0.90 |
| 0.92-0.95 | 4 | 0.96 (0.95-0.98) | 0.97 (0.96-0.99) | 0.94 (0.89-0.96) | 0.98 |
| 0.95-0.97 | 4 | 0.99 (0.96-1.01) | 0.99 (0.97-1.00) | 0.96 (0.96-0.99) | 1.01 |
| 0.97-0.985 | 4 | 1.00 (0.99-1.08) | 1.00 (0.995-1.005) | 0.97 (0.97-0.98) | 1.00 |
| 0.985-0.995 | 3 | 1.00 (0.99-1.03) | 1.00 (0.96-1.01) | 0.99 (0.90-1.06) | 1.00 |
| >= 0.995 (redundant contigs, 22-191 kb) | 4 | 1.00 | 1.00 | 0.99 | 1.01 |
| OAF locus pairs (1-1.8 kb; 0.83, 0.85, 0.88, 0.93) | 4 | 0.50, 0.90, 0.45, 0.79 | 0.59, 0.86, 0.45, 0.87 | 0.55, 0.84, 0.36, 0.77 | - |

**454 spike-in (B2).** Same pairs; single-end reads re-mapped with bwa-mem2 default (PL LS454). Medians per
identity bin from `validation_copy_number.tsv` (`spikein_bins`). The bins differ slightly from the table above:
the first bin is [0.86, 0.92).

| identity bin | 454 Ti (SRR522869) | 454 GS20 (SRR522868) | GA IIx (same bins) |
|---|---|---|---|
| 0.86-0.92 | 0.88 | 0.72 | 0.79 |
| 0.92-0.95 | 0.96 | 0.91 | 0.96 |
| 0.95-0.97 | 0.98 | 0.97 | 0.99 |
| >= 0.97 | 0.99-1.00 | 0.98-1.00 | 1.00 |
| OAF pairs (P24-P27) | 0.51, 0.63, 0.84, 0.89 | 0.36, 0.47, 0.61, 0.78 | 0.45, 0.50, 0.90, 0.79 |

* Control (same reads re-mapped to the unmasked reference): median 1.00 (0.97-1.28) for Ti and 1.00
  (0.95-1.08) for GS20.
* **Long 454 Titanium reads pile up reads from 86-92 %-identical unassembled copies at least as completely as
  74-bp Illumina reads.** So the lower 454 ratios at collapsed loci are NOT explained by long reads failing to
  align to divergent collapsed copies.
* The short GS20 reads recover least (0.72), as expected from their length and 454 indel errors.

* Control: the same extracted reads re-mapped to the unmasked reference reproduce the original ratio
  at copy A (median control/before 1.00; range 0.93-1.08), so extraction and re-mapping are neutral.
* The four 100 %-identical pairs had ratio 0.36-0.57 at EACH copy and ~0 in MAPQ>=20 mode before
  masking (reads split at random between two assembled copies of the same sequence) and 0.73-1.10 at
  the survivor after masking: the assembly contains redundant duplicated contigs; the all-alignment
  ratio summed over such a pair is the correct quantity.
* Interpretation / sensitivity limit: with 74-100 bp reads, reads from an unassembled copy pile up on
  the assembled copy almost completely down to ~92 % identity, ~80 % at 86-88 % identity over long
  segments, but only ~40-60 % for the short, patchily similar OAF pairs at 83-88 %. Depth therefore
  counts copies within roughly 85-90 % nucleotide identity of an assembled copy; more divergent
  unassembled copies are partly or wholly invisible. Note the converse: a depth ratio does not show
  that the extra copies are near-identical - they may be up to ~10-15 % divergent.
* The sample-level uncertainty of a single ratio is the null spread above (robust SD 0.08-0.15 for
  gene-length targets), not Poisson noise; this is what `ci_all_low/high` use.

## 3b. Cross-library reproducibility (B2; `library_reproducibility.tsv`, `library_offset_checks.tsv`, `read_level_checks.tsv`)

**Same-genotype pair** (SRR650708 MP vs SRR646564 PE). Over 1-kb windows:
* at 0.8-1.2x: median log2 difference +0.00, 2.5-97.5 % -0.43 to +0.46;
* in collapsed bins (1.5 to > 10x): median +0.10 to +0.17, 2.5-97.5 % about -0.29 to +0.76.

Over genes (CDS >= 300 bp):
* at 0.8-1.2x: median +0.00, 2.5-97.5 % -0.41 to +0.46;
* in collapsed bins: median +0.14 to +0.27, 2.5-97.5 % -0.53 to +1.09.

Implications:
* The single-library 95 % factor, assuming equal independent errors, is x/÷ 1.24-1.28 for windows and
  1.24-1.49 for genes.
* The MP excess in collapsed sequence vanishes in MAPQ >= 20 mode (+0.02 vs +0.15 in windows >= 2x). It comes
  from MAPQ-0 placements.
* The pair spread (robust SD 0.18-0.28 log2) exceeds counting noise (Poisson 0.04-0.15).
* **The old per-library calibrated CIs (`ci_all_*`, from length/GC-matched single-copy units) do not contain
  this library-to-library component.** For high-copy loci, use the five-library range plus the technical
  interval in `copy_number_cross_library.tsv`.

**GA IIx vs 454 (Mexico).**
* In windows >= 2x, the median log2(454 Ti / GA IIx) is -0.37 (454 lower in 76 % of 16,181 windows) and
  log2(GS20 / GA IIx) is -0.39 (80.5 %). At single copy the offset is -0.02 / +0.03.
* The offset is not removed by keeping duplicates (-0.37 / -0.30), MAPQ >= 20 (-0.37 / -0.53), dropping GC
  correction (-0.35 / -0.39), or restricting to map74 >= 0.95 (-0.35 / -0.36).
* At the TSOL18 unit, the GA IIx ratio is 7.41 with all reads, 7.33 with reads <= 2 % mismatches, 6.97 with
  proper pairs and 7.41 at MAPQ >= 20.
* The GS20 vs Ti offset is ~0 up to 10x.
* Duplicate removal depresses 454 ratios in high-copy windows relative to 1x windows:
  * Ti: x0.95 / 0.97 / 0.94 / 0.88 for 1.5-2.5 / 2.5-5 / 5-10 / > 10x;
  * GS20: x0.97 / 0.93 / 0.87 / 0.74;
  * Illumina: >= 0.94.
  Both versions are reported (`norm_all_withdup_gc`, `ratio_withdup_*`).

**Samtools re-computation of the 454 runs** (`samtools_crosscheck.tsv`). Depths agree with mosdepth to < 1e-5.
The lead's numbers are reproduced (`ratio_lead_style`):

| region | 454 Ti | 454 GS20 | Peru2 454 | GA IIx |
|---|---|---|---|---|
| 01408:1-6000 | 3.69 | 4.04 | 2.96 | 6.79 |
| contig_02541 | 3.62 | 3.79 | 5.43 | 5.42 |
| L012 CDS | 1.16 | 1.16 | 0.00 | 0.99 |

The integer per-base exon median used as a baseline in that style is coarse at 5-9x: 20 random BUSCO genes
have medians of 1.12-1.25 in the 454 libraries.

## 4. What failed / substitutions

* barrnap 1.10.5 in the env has no eukaryote models; rDNA located from the WBPS Rfam (cmscan)
  annotation + megablast of Taenia_rRNA.fa instead (barrnap 'fun' models: optional `--barrnap`).
* SRR14668031: 0.43x single-copy baseline (56 % of the genome without any read; 2.4x mean is mostly
  mito/repeats/duplicates); expected ~8x was not reached. All its per-locus numbers are flagged
  `low_depth_sample` and should not be used.
* SRR650708 is a ~3.5 kb mate-pair library mapped in default PE mode (agent A); its nulls are as tight
  as the PE library and its locus ratios agree with SRR646564 (same BioSample), but circularisation
  libraries have their own coverage biases.
* (B2) SRR644531 (Peru 454) could not be used as a copy-number replicate: coverage is too uneven (section 1).
  The intended "six usable libraries" are therefore five interpretable libraries plus SRR644531 for reference.
* (B2) No spike-in was run for SRR644531 (not interpretable) or for SRR14668031 beyond agent B's run.
* (B2) The tandem-unit and downstream rows of `copy_number_cross_library.tsv` are not targets with their own
  matched null. Their per-library CI re-uses the whole-contig_01408 calibration, and their duplicates-kept and
  MAPQ >= 20 values are not computed.
* (B2) The genotype vs platform question (GA IIx vs 454) cannot be decided with these data (one platform per
  Mexican genotype). Only technical explanations testable from the alignments were checked.
