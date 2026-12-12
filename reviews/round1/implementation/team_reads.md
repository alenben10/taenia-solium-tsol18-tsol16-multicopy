# WP-B — read-based copy number and isolate variation (team reads), round 1

Repository: `/media/berg/ba5636bc-c880-4dcb-99bf-7ff8711e8633/taenia-solium-adhesome-v2` (branch `redesign`;
nothing committed). Scientific summary: `results/read_based/SUMMARY.md`. Pipeline entry point:
`workflow/12_reads/README.md`. The team lead re-checked the key numbers directly from the BAMs; no manifest
md5 is stale.

## Status per triage id

| id | status | what was done | evidence |
|---|---|---|---|
| R1-08 (read-depth copy number, *T. solium* only) | implemented | Seven public runs mapped to WBPS19 + mtDNA; depth copy number for 71 OAF loci, 18 oncA-like genes, array windows and all 12,356 WBPS genes; genome-wide collapse scan; validation with nulls, positives and an in-silico collapse test | `locus_depth_copy_number.tsv`, `copy_number_cross_library.tsv`, `family_dosage.tsv`, `collapsed_regions_genomewide.tsv`, `validation_copy_number.tsv` |
| R2-24 (read-backed variation) | implemented | Genome-wide and family-locus variant calling, paralogous-variant classification, coding consequences by protein region, fragment-level phasing, structural check, sample identity | `variants_family_loci.tsv`, `isolate_genotypes.tsv`, `diversity_genomewide.tsv`, `sample_identity.tsv`, `structural_family_loci.tsv` |
| R1-14, R2-17 (merged: "single locus" wording) | evidence delivered | TSOL18 and TSOL16 are multi-copy by depth; the wording change is for the writers | `copy_number_cross_library.tsv`, `tandem_junction_evidence.tsv`, `tsol16AB_distinguishing_positions.tsv` |
| R2-29 (owner decision, WP-J) | evidence only | Host DNA, genotype identity and reads-versus-assembly tables; labels not resolved | `reads_provenance.tsv`, `host_fraction.tsv`, `sample_identity_notes.md` |
| R1-09, R2-18 (round 2) | not started | Inputs and lessons listed below | |

## Headline results

Ratio = depth relative to the 678 single-copy BUSCO genes of the same library. Ranges are across the five
libraries usable for depth, not single-library intervals.

| locus | ratio, median (range) | reading |
|---|---|---|
| TSOL18 (L050), 5,363-bp unit at contig_01408:1-5363 | 4.5 (4.0-6.5); CDS 4.2 (3.3-8.0) | multi-copy in every library; head-to-tail tandem array |
| TSOL16 (L079), whole 6.7-kb contig_02541 | 4.1 (3.5-5.1) | multi-copy in every library |
| Tso31 (L012) | 1.1 (1.0-1.2) | single copy |
| Tso31-like L013 | Mexico 1.0-1.7; Peru 0.17-0.20 | 4,585-bp homozygous deletion in the Peruvian HiSeq genotype |
| TSO45-type L119 (group with O185, O186) | 4.4 (4.3-5.9) | collapsed; only the group total is identifiable |
| TSO45-type L011 / L014 / L047 | 2.3 (2.0-2.8) / 1.6 (1.1-2.4) / 1.2 (0.8-2.1) | elevated / Illumina only / single except GA IIx |
| Tso31/TSO45 array window on contig_00794 | 1.1 (0.9-1.3) | the array as assembled is not collapsed |

* **TSOL18 array.** Reads clipped at position 5364 continue at position 2; 426 and 98 everted read pairs join
  the unit's end to its start (zero in a control window; recounted by the lead). Depth and allele fraction
  together fit 5 copies in every library.
* **TSOL18 H69Y.** The published AF017788 base is in 22-30 % of reads in all five depth-usable libraries
  (recounted: 53/238, 22/78, 20/82 in the Illumina runs). It is one of the array copies, not an isolate allele.
* **TSOL16B.** The two coding differences from TSOL16A (T37M, Y38H) are in 20-33 % of reads in every library,
  always on the same fragment. The third, synonymous difference is in no read. Four copies with one B-type
  copy fit all libraries.
* **Family dosage** (gene-equivalents; assembled value in brackets): 10 named core loci 19.8 (19.2-30.9)
  [9.8]; 15 complete models 32.8 (29.4-46.9) [15.8]; 52 modelled loci 151 (135-178) [52.9]; oncA-like 66
  (59-93) [18]. Conditional on the locus list frozen in `targets.tsv`.
* **Genome-wide collapse.** 15.0-17.2 % of the assembly is at >= 1.5x depth; the reads imply 190-236 Mb
  against 122.4 Mb assembled.
* **Antigen family in context.** 59-73 % of OAF loci are at >= 1.5x, against 11-14 % of all genes and 41-46 %
  of genes in large orthogroups. The assembly is collapsed generally, and the antigen family more than other
  large families.
* **Validation.** Single-copy nulls centre on 1.00, with 95 % ranges from 0.79-1.25 (HiSeq) to 0.63-1.48
  (454). The collapse test recovers 97-100 % of masked-copy reads at >= 97 % identity and 77-85 % at 86-88 %.
* **Diversity.** Heterozygous-looking SNVs are 2.1-3.6 per Mb within a library. Fixed Mexico-vs-Peru
  differences are 34.5 per Mb (27.0-42.7). An independent call by the lead on the largest contig found 5 SNV
  sites in 740 kb.
* **Paralogous variants.** 96 % of raw SNV calls fall in the 19 % of the assembly at >= 1.5x.
  Heterozygous-looking sites are 154-227 times denser there: differences between collapsed copies, not alleles.
* **Family loci.** 2,558 variable sites, 360 coding. 4 fixed Mexico-vs-Peru SNVs, none coding, plus the L013
  deletion. About one coding difference would be expected by chance, so zero is not evidence of unusual
  conservation.
* **Assembly-based SNVs.** None of the 50 placeable Peru-vs-WBPS SNVs at family loci is confirmed by reads;
  16 are Peruvian-assembly errors.
* **Sample identity.** Each Illumina library is one homozygous genotype. The two Peruvian HiSeq runs are the
  same genotype (0 opposite homozygotes in 81.4 Mb). The Mexican "TsM" libraries hold at least two genotypes
  about 2e-5 per bp apart, and the reference follows the 454 Titanium one, so the earlier "same-isolate error
  floor" included real variation.
* **Provenance.** The Peruvian HiSeq runs carry pig DNA and the Peruvian 454 run only human DNA. That matches
  the 2015 paper and contradicts the SRA titles. Both Peruvian assemblies carry the HiSeq genotype, so they
  are not independent.

## What remains unresolvable

* **Integer copy numbers.** Libraries of one genotype differ by up to x1.25-1.5 at collapsed loci. The GA IIx
  library reads about 1.3x above both Mexican 454 libraries; six technical causes were tested and excluded.
  Library bias and a real difference between TsM genotypes cannot be separated.
* **Divergent copies.** Copies below about 85-90 % identity to an assembled locus do not map. The exact
  published TSOL16B and TSO45-3A/5A sequences are not recovered.
* **Arrangement and phasing.** Only TSOL18's unit length is known. Full TSO45 haplotypes and the TSOL16 unit
  need long reads, and none are public.
* **Isolate differences inside collapsed loci.** An allele of one copy cannot be told from a copy gained or
  lost.
* **Geography.** Three usable genotypes, so no population inference. The Huancayo / Puno labels cannot be
  settled from public data.

## For round 2

* **R1-09.** The trimmed *T. solium* FASTQs are kept (19 GB). Check each comparator library's single-copy null
  spread before using it, and expect x1.25-1.5 library effects.
* **R2-18.** `published_variant_read_support.tsv` is ready. Published TSOL18 "isolate" differences from PCR
  products need re-reading, because H69Y is a copy difference.
* **Family membership.** `family_loci.tsv` was rewritten by the other team during this work. Our tables still
  join 1:1 on the 71 locus ids, but dosage must be re-joined once membership is final.

## Failed, substituted or not verified

* **Privacy slip.** Two EDirect calls to NCBI sent an `email=<local user>@<host>` parameter that the tool adds
  by itself. The responses were discarded and refetched with plain curl; later agents were told not to use
  EDirect.
* **Thread cap.** Briefly exceeded: about 3.3 cores by one agent against a team limit of 4 shared between two.
* **Zambian run (SRR14668031).** Single-copy depth is 0.43x with 56 % of the genome uncovered, not about 8x.
  Used for the mitogenome only.
* **SRR644531.** Too uneven for depth, so there are five depth replicates, not six.
* **Runs not used.** SRR522870 was not mapped. No other independent Illumina WGS run exists among the 61
  public runs.
* **454 runs.** Genotyped only at sites found in the Illumina runs.
* **Assembly-free analysis.** None was done.
* **Published comparisons.** No genome-wide nuclear diversity figure for *T. solium* was found. The 0.28 pg
  C-value and the congener assembly sizes are quoted from the review, not checked.
* **Tool version.** The `bwa-mem2` conda package is 2.3, but the binary and BAM headers report 2.2.1; both
  are documented.
* **Accidental rewrites.** One agent rewrote 8 intermediate files of another during re-run checks; five were
  confirmed byte-identical and three were not compared.
* **Small result shift.** A rounding fix moved one Spearman rho from 0.751 to 0.752.
* **Disk.** `data/reads/` holds 78 GB. Raw `.sra` and FASTQ files were deleted after verification.

## Evidence files

* `workflow/12_reads/README.md` (entry point, exact commands), `workflow/12_reads/AUDIT_rerun.md`
* `manifests/reads_outputs.tsv` (index of every output with md5)
* In `results/read_based/`: `SUMMARY.md`, `depth_headlines.md`, `variants_family_headlines.md`,
  `variants_genomewide_headlines.md`, `sample_identity_notes.md`, `validation_notes.md`,
  `reads_provenance.tsv`, `locus_depth_copy_number.tsv`, `copy_number_cross_library.tsv`,
  `collapsed_regions_genomewide.tsv`, `variants_family_loci.tsv`, `isolate_genotypes.tsv`,
  `fig_read_depth_loci.png`, `fig_copy_number_overview.png`, `fig_read_variants.png`
