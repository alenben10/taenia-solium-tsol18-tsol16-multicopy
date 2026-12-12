# Read-based copy number and isolate variation in *Taenia solium* (module 12; WP-B, R1-08 / R2-24)

Public whole-genome reads were mapped to the WBPS19 *T. solium* assembly (PRJNA170813, "TsM", 122.4 Mb), with
the mitochondrial genome NC_004022.1 appended. All coordinates are WBPS19 coordinates; locus ids are the
module-10 ids (`tsol_wbps:Lnnn`). Exact commands: `workflow/12_reads/README.md`. Detailed number-first notes:
`depth_headlines.md`, `variants_family_headlines.md`, `variants_genomewide_headlines.md`,
`sample_identity_notes.md`, `validation_notes.md`. Figures: `fig_read_depth_loci`, `fig_copy_number_overview`,
`fig_read_variants` (PNG, PDF, plotted data, captions).

"Ratio" = depth relative to the median depth of the 678 complete single-copy BUSCO genes of the same library,
GC-corrected, duplicates excluded, all alignments (MAPQ >= 0) unless stated. Ratio 1 = the copy number of
ordinary single-copy genes. Ranges are across libraries, not single-library confidence intervals.

## 1. Data used

61 public *T. solium* runs exist (NCBI and ENA agree); 28 are genomic; 7 were mapped (`reads_provenance.tsv`,
`mapping_stats.tsv`, `host_fraction.tsv`). No long-read run and no further independent Illumina WGS run exists.

| run | library | single-copy depth | what the reads show |
|---|---|---|---|
| SRR524725 | Mexico TsM, GA IIx 2x74, all reads | 32x | one homozygous genotype ("TsM genotype A"), 2.1e-5 per bp from the reference |
| SRR522869 | Mexico TsM, 454 Titanium (~440 bp) | 9x | the genotype the WBPS19 consensus follows |
| SRR522868 | Mexico TsM, 454 GS20 (~104 bp) | 5x | a pool of at least two TsM genotypes and mitotypes |
| SRR646564 | Peru, HiSeq PE 2x100, 30 M-pair subsample | 21x | "Peru genotype 1" |
| SRR650708 | Peru, HiSeq ~3.5-kb mate-pair, 30 M-pair subsample | 15x | same genotype as SRR646564 (0 opposite homozygotes in 81.4 Mb; identical mitogenome) |
| SRR644531 | Peru, 454 | 4x, very uneven | a second Peruvian genotype; unusable for depth |
| SRR14668031 | Zambia, MiSeq (genomic DNA in an RNA-seq series) | 0.43x, 56 % of genome uncovered | mitogenome only |

The first five libraries are usable as copy-number replicates; the three Illumina libraries carry the variant
analysis. The two HiSeq runs were subsampled as 20 evenly spaced blocks of 1.5 M spots.

Method in brief: fastp trimming; bwa-mem2 (conda package 2.3; binary reports 2.2.1); duplicates marked, not
removed; no MAPQ filter in the BAMs; depth with mosdepth in all-alignment and MAPQ >= 20 modes; variants with
bcftools and freebayes, non-proper pairs kept.

Provenance conflicts are quoted per source in `reads_provenance.tsv` and are not resolved here. What the reads
add:

* Both Peruvian HiSeq runs contain pig DNA (0.13-0.15 % of pairs) and almost no human DNA; the Peruvian 454
  run contains human DNA only. This matches the 2015 paper (HiSeq = pig cysts, 454 = proglottid from a human)
  and contradicts the SRA run titles. Host fractions are small, so this is evidence, not proof.
* Both Peruvian assemblies (GCA_002082475.1, GCA_002221735.1) carry the HiSeq genotype at > 99 % of
  informative sites, so they are not independent.
* All seven runs belong to the African / Latin American mitochondrial lineage (154-177 differences from the
  Asian NC_004022.1).

## 2. Copy number of the named antigen loci

| locus (WBPS19) | ratio, median (range over 5 libraries) | call |
|---|---|---|
| TSOL18 L050, contig_01408:1843-2986; 5,363-bp tandem unit contig_01408:1-5363 | unit 4.5 (4.0-6.5); CDS 4.2 (3.3-8.0) | multi-copy, collapsed: >= 3.5x in every library; head-to-tail tandem array shown by junction reads |
| rest of contig_01408 (5.4-18.1 kb) | 2.2 (1.8-3.0) | elevated, not single copy |
| TSOL16 L079, contig_02541:3245-5749 (whole 6.7-kb contig) | contig 4.1 (3.5-5.1); CDS 4.1 (3.7-5.2) | multi-copy, collapsed: >= 3.5x in every library; no junction inside the contig |
| Tso31 L012, contig_00794:15174-17366 | 1.1 (1.0-1.2) | single copy in every library |
| Tso31-like L013, contig_00794 | Mexico 1.0-1.7; Peru genotype 1 0.17-0.20 | 4,585-bp homozygous deletion in Peru genotype 1 |
| Tso31-like L111 (contig edge) | 2.1 (1.7-3.4) | elevated |
| TSO45-type L011 (contig edge) | 2.3 (2.0-2.8) | elevated |
| TSO45-type L014 | 1.6 (1.1-2.4) | >= 1.5 in the Illumina libraries only |
| TSO45-type L047 | 1.2 (0.8-2.1) | single copy except in the GA IIx library |
| TSO45-type L119 (+ O185, O186: one multi-mapping group) | 4.4 (4.3-5.9) | collapsed; only the group total is identifiable |
| Tso31/TSO45 array window contig_00794:1-36640 | 1.1 (0.9-1.3) | the array as assembled is not collapsed; excess is confined to its TSO45-type ends |

* **TSOL18.** Reads clipped at contig_01408:5364 continue at position 2, and 426 (SRR524725) and 98
  (SRR646564) everted read pairs join the end of the 5,363-bp segment to its start. TSOL18 lies in a
  head-to-tail tandem array with one gene per unit. The base that makes H69Y (published AF017788) is in
  22-30 % of reads in every Mexican library and in Peru genotype 1: it is one of the array copies, not a
  cloning error and not an isolate allele. Depth and allele fraction together allow 4-5 copies in three
  libraries and 4-9 in the other two; 5 is the only integer that fits every library.
* **TSOL16.** The two coding differences that separate published TSOL16B from TSOL16A (T37M, Y38H) are in
  20-33 % of reads in every library, always together on a fragment. A TSOL16B-type copy exists in every
  isolate and is collapsed onto the single assembled locus. The third, synonymous TSOL16B difference is in 0
  of 76-165 reads per run. Four copies with one B-type copy fit all five libraries.
* **TSO45-type.** L119 shows at least four (Mexican 454: five) allele combinations on single fragments in one
  library, and L011 four. Each Illumina library is one homozygous genotype (section 5), so these are distinct
  gene copies, not pooled alleles. The published TSO45-1A differences (E20K + E91K) and all eight TSO45-2A
  differences are read-supported copy differences; the bases specific to TSO45-3A/5A are in no read.

"TSOL18 and TSOL16 are single loci" is wrong as a statement about copy number. Supported wording: one
assembled locus each, about four to six copies of TSOL18 and about four of TSOL16 by read depth. Tso31 is
single-copy.

## 3. Family dosage and genome-wide context

Per-locus ratios: `locus_depth_copy_number.tsv` (per library) and `copy_number_cross_library.tsv` (across
libraries, with a verbal call per locus). Dosage by tier (`family_dosage.tsv`) in gene-equivalents =
depth-weighted CDS length / 513 bp (median CDS of the 15 complete models); median (range) over five
libraries, assembled value in brackets:

| tier | gene-equivalents | loci >= 1.5x in all Illumina / all five libraries |
|---|---|---|
| 10 named-subfamily core loci | 19.8 (19.2-30.9) [9.8] | 6 / 5 |
| 15 complete models | 32.8 (29.4-46.9) [15.8] | 7 / 6 |
| 52 modelled loci | 151 (135-178) [52.9] | 31 / 26 |
| 19 ORF-only fragments | 35.9 (32.1-40.7) [11.2] | 11 / 9 |
| 18 oncA-like genes (per 603-bp CDS) | 66 (59-93) [18] | 7 / 6 |

These numbers are conditional on the locus list frozen in `targets.tsv`; family membership is being revised
elsewhere, and all tables are keyed on WBPS coordinates and locus id. 26 of the 71 loci lie in
RepeatMasker-annotated sequence, which here also covers single-copy Tso31 and so is not a transposon flag;
the table gives numbers with and without them. Summary: about twice the assembled dosage for the named core
and the complete models, about three times for the whole current locus list.

Genome-wide (`collapsed_regions_genomewide.tsv`, `collapsed_summary.tsv`, `gene_ratio_context.tsv`):

* 15.0-17.2 % of the assembly (18-21 Mb) is at >= 1.5x, 10.6-14.2 % at >= 2x; the noise floor on single-copy
  windows is 1.3-2.8 %. The reads imply 190-236 Mb of nuclear sequence against 122.4 Mb assembled. About half
  the excess comes from ~3 Mb of windows at 10-100x.
* Genes at >= 1.5x: 11-14 % of all 12,356 WBPS genes; 41-46 % of genes in orthogroups with >= 10 *T. solium*
  members; 59-73 % of OAF loci (Fisher p <= 4e-22 against all genes); 44-50 % of oncA-like genes.
* The assembly is collapsed generally, large gene families more than average, and the antigen family more
  than other large families. The low assembled family size of *T. solium* is at least partly an assembly
  artefact. Whether its true family size reaches that of its congeners cannot be said until the same
  measurement exists for them.

## 4. Validation (`validation_copy_number.tsv`, `validation_notes.md`, `library_reproducibility.tsv`)

* Nulls: single-copy BUSCO genes centre on 1.00 in every usable library; 95 % ranges 0.71-1.45 (GA IIx),
  0.79-1.25 and 0.78-1.30 (HiSeq), 0.63-1.48 and 0.73-1.39 (454); 1.5-2.4 % exceed 1.5. An independent set of
  205 odb12 genes gives the same spread.
* Positives (no exact truth exists): mitochondrial genome 33-147 copies per haploid genome; the single
  assembled rDNA unit 84-157.
* In-silico collapse (31 assembled two-copy segments, one copy masked, reads re-mapped): recovery of the
  masked copy's reads 0.97-1.00 at >= 97 % identity, 0.94-0.97 at 92-95 %, 0.77-0.85 at 86-88 %; short OAF
  locus pairs at 83-93 % identity 0.36-0.90. Depth counts copies down to roughly 85-90 % identity.
* Reproducibility: the two libraries of Peru genotype 1 agree without bias at single copy. In collapsed
  sequence the mate-pair library reads 7-21 % higher, and a single-library ratio is good to about x/÷ 1.25
  (1-kb windows) to 1.5 (genes).
* The GA IIx library reads about 1.3x above both Mexican 454 libraries across all collapsed sequence.
  Duplicate marking, MAPQ, GC correction, mappability, read length and read divergence were tested and do not
  explain it. Library or platform bias and a real difference between TsM genotypes cannot be separated.

## 5. Read-backed variation

Genome-wide, callable single-copy genome (72.7 Mb joint; 85-91 Mb per run); 95 % CI from a 100-kb block
bootstrap (`diversity_genomewide.tsv`, `variant_filter_cascade.tsv`):

| quantity | value |
|---|---|
| heterozygous-looking SNVs within a library | 2.1 / 2.9 / 3.6 per Mb (SRR524725 / SRR646564 / SRR650708); upper bounds |
| fixed differences, Mexico (SRR524725) vs Peru genotype 1 | 34.5 per Mb (27.0-42.7) and 33.4 (26.2-41.4); d_xy 3.5e-5 per bp |
| Peru PE vs Peru MP | 0 opposite homozygotes in 81.4 Mb |
| SRR524725 vs the WBPS19 reference genotype | 20.9 per Mb (17.6-24.7) |
| heterozygous-looking SNV density, windows >= 1.5x vs single-copy windows | 154-227 times higher |

* 96 % of raw SNV records lie in the 19 % of the assembly at >= 1.5x. Intermediate-frequency sites are
  paralogous sequence variants (PSVs) of collapsed copies, not alleles. Of the few "heterozygous" sites left
  in single-copy sequence, 58-76 % are shared between Mexican and Peruvian material and are probably PSVs too.
* Each Illumina library is one essentially homozygous genotype: no peak at allele fraction 0.5, and a second
  genotype is absent above ~0.1-0.4 %. Pools of genetically identical cysts cannot be excluded.
* The "same-isolate" premise of the earlier assembly comparison fails at the genotype level. The TsM
  libraries contain at least two genotypes ~2e-5 per bp apart, and GCA_001870725.1 carries the SRR524725
  allele at 1,134 of 1,723 informative sites.
* No published genome-wide nuclear diversity estimate for *T. solium* was found. Checked at source for
  relatives: *T. saginata* 122 and *T. asiatica* 362 heterozygous SNVs per Mb (Wang et al. 2016, Nat Commun
  7:12845); *E. multilocularis* 0.011 SNPs per kb (Maldonado et al. 2019, Front Genet 10:708). Mitochondrial
  distance to the Asian reference agrees with Jiménez-Avalos et al. 2023 (Parasit Vectors 16:349).

Family loci (71 OAF loci + 20 oncA-like genes, each ± 2 kb, plus the four antigen contigs; 399 kb;
`variants_family_loci.tsv`, `isolate_genotypes.tsv`, `named_antigen_site_matrix.tsv`):

* 2,558 variable sites, 360 in CDS. Intermediate-frequency sites per kb rise with the locus depth ratio
  (Spearman rho 0.72-0.75, p < 1e-14); loci at single-copy depth mostly have none.
* Fixed Mexico-vs-Peru differences: 4 SNVs, none in a coding sequence (contig_00794:12888 and :27561,
  intergenic; contig_01377:4251, L047 intron; contig_02309:426, flank), plus the 4,585-bp deletion that
  removes Tso31-like L013 in Peru genotype 1. The deletion is supported by spanning pairs, breakpoint reads,
  and both Peruvian assemblies lacking exactly this segment.
* About one fixed coding difference would be expected by chance in ~44 kb of family CDS at the genome-wide
  CDS rate (2.0e-5 per bp). Zero observed is not evidence that the antigens are unusually conserved.
* TSOL18: one coding variable site (H69Y, FnIII domain), a copy difference present in Mexico and Peru
  genotype 1. TSOL16: T37M + Y38H (FnIII domain), likewise. Tso31 (L012): no variable site in any Illumina
  library over the locus ± 2 kb. TSO45-type loci: 13-27 copy differences per locus, mostly non-synonymous and
  in the FnIII domains (L119 also E20K in the signal peptide, R133Q and H139D C-terminal).
* Of the 50 assembly-based Peru-vs-WBPS SNVs at family loci that can be placed on WBPS19
  (`assembly_snv_read_check.tsv`), none is a read-confirmed fixed difference: 16 are Peruvian-assembly errors,
  the rest PSVs or mixed. One WBPS19 consensus error was found (E133D, L086), and a ~48-bp omission inside a
  coding exon of L147.
* Phasing (`fragment_haplotypes.tsv`, `published_variant_phasing.tsv`): the two TSO45-1A differences (395 bp
  apart) are linked in the Mexican library (14 fragments carry both, 0 mixed). At most 6-7 of the 8 TSO45-2A
  differences occur on one fragment. A full TSO45 gene cannot be phased with these libraries.

## 6. What the reads do not resolve

* **Integer copy numbers.** Libraries of one genotype differ by up to x1.25-1.5 at collapsed loci, and the GA
  IIx library is ~1.3x above the 454 libraries. TSOL18 is "about 4-6", not an integer.
* **Divergent unassembled copies.** Copies less than ~85-90 % identical to an assembled locus do not map and
  are invisible to depth and to PSV counts. The exact published TSOL16B sequence and TSO45-3A/5A are not
  recovered. An assembly-free count is needed.
* **Near-identical assembled loci.** 74-100-bp reads are placed at random among loci within ~90 % identity
  (L119 / O185 / O186; L046 / L083 / L108 / O184; L124 / L126); only group sums are meaningful.
* **Arrangement.** Only TSOL18's unit length is known. The TSOL16 repeat unit extends beyond its contig.
  Array order, unit count and full gene haplotypes need long reads, and none are public.
* **Isolate differences inside collapsed loci.** A site seen in one isolate only cannot be assigned to an
  allele of one copy or to a copy gained or lost. 262 Peru-only calls also occur in a Mexican 454 library and
  are treated as library-discordant.
* **Geography.** Three usable genotypes (two Mexican, one Peruvian), one Illumina library each. No population
  inference is possible. Whether SRR646564 / SRR650708 are "Huancayo" or "Puno" cannot be settled from public
  data.
* **Zambia and the Peruvian 454 specimen** give mitochondrial data and anecdotal allele presence only.
* **Contig-edge loci** (17 OAF loci) have truncated flanks. About 21 % of the nuclear assembly (collapsed or
  non-unique) is outside the callable genome.
* Host DNA is negligible in every run (pig <= 0.28 %, human <= 0.02 % of pairs or reads).

## 7. Files

| deliverable | file |
|---|---|
| provenance | `reads_provenance.tsv`, `run_notes.tsv`, `manifests/reads_runs.tsv` |
| mapping | `mapping_stats.tsv`, `host_fraction.tsv` |
| copy number | `locus_depth_copy_number.tsv`, `copy_number_cross_library.tsv`, `family_dosage.tsv`, `af_depth_compatibility.tsv`, `tandem_junction_evidence.tsv`, `targets.tsv`, `family_multimap_groups.tsv` |
| genome-wide collapse | `collapsed_regions_genomewide.tsv`, `collapsed_summary.tsv`, `gene_ratio_context.tsv`, `gene_ratio_by_family_size.tsv` |
| validation | `validation_copy_number.tsv`, `spikein_results.tsv`, `library_reproducibility.tsv`, `library_offset_checks.tsv`, `samtools_crosscheck.tsv` |
| variation, family loci | `variants_family_loci.tsv`, `isolate_genotypes.tsv`, `named_antigen_site_matrix.tsv`, `tsol16AB_distinguishing_positions.tsv`, `published_variant_read_support.tsv`, `assembly_snv_read_check.tsv`, `psv_vs_depth.tsv`, `fragment_haplotypes.tsv`, `structural_family_loci.tsv` |
| variation, genome-wide | `diversity_genomewide.tsv`, `variant_filter_cascade.tsv`, `callable_genome.tsv`, `sample_identity.tsv`, `mito_variants.tsv`, `mito_summary.tsv` |
| figures | `fig_read_depth_loci.{png,pdf}`, `fig_copy_number_overview.{png,pdf}`, `fig_read_variants.{png,pdf}`, with `*_data.tsv` and caption files |
| index of every output with md5 | `manifests/reads_outputs.tsv` |

Permanent data: full BAMs `data/reads/bam/` (21 GB); family-locus BAMs `data/reads/bam_family/` (0.24 GB, all
seven runs); VCFs and callable masks `data/reads/variants/`; trimmed FASTQs `data/reads/trimmed/` (19 GB, kept
for the assembly-free analysis). `data/reads/` holds 78 GB in total. Raw `.sra` and FASTQ files were deleted
after verification (`data/reads/logs/deleted_files.tsv`).
