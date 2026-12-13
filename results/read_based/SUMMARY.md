# Read-based copy number, locus structure and variation of the oncosphere-antigen genes (module 12; round 2, WP2-B)

Rewritten on 2026-12-13 after the second review round; the round-1 text is kept as
`superseded_round1/SUMMARY.round1.md` and must not be quoted. Every number below is in a table of this folder and,
with its definition and source, in `r2_key_numbers.tsv` (one row per key, built by `workflow/12_reads/90_r2_key_numbers.py`;
headline keys `r2read_headline_*` carry the binding wording of orchestrator rulings 10-13).
Number-first notes with all per-library values: `r2_locus_headlines.md`, `r2_copy_number_headlines.md`,
`r2_dosage_kmer_headlines.md`, `r2_xspecies_unit_headlines.md`, `r2_xspecies_copy_number_headlines.md`,
`r2_xspecies_reconcile_thyd_headlines.md`. Commands: `workflow/12_reads/README.md` (section "Round 2 additions") and
the `README_r2_*.md` files.

Conventions. Coordinates are WBPS19 *T. solium* coordinates (PRJNA170813, 122.4 Mb; mitochondrion NC_004022.1 appended);
locus ids are module-10 ids (`tsol_wbps:Lnnn`). "Copies" = copies per haploid genome. Two independent methods are used
throughout: (i) read depth relative to the 678 single-copy BUSCO genes of the same library (GC-corrected, duplicates
excluded, all alignments), and (ii) mapping-free counts of 25-mers against 25-mers of single-copy BUSCO coding
sequence. Ranges over libraries describe the libraries (two isolates, three genotypes with usable depth); they are not
confidence intervals. Intervals in square brackets are 95 % intervals that include the measured over-dispersion of
single-copy sequence. No p-, q- or z-values are used anywhere in this module. Family membership is the frozen round-1
rule (`config/frozen/`, freeze1): 88 OAF loci and 38 oncA-like loci in *T. solium*.

## 1. Data

*T. solium* (`reads_provenance.tsv`, `mapping_stats.tsv`, `sample_baselines.tsv`): 61 public runs exist, 28 genomic, 7
mapped; no long-read run is public.

| run | material | single-copy depth | role |
|---|---|---|---|
| SRR524725 | Mexico, Illumina GA IIx 2x74 ("Mexico genotype A") | 32x | interpretable; GC-linked excess at GC-rich collapsed loci (section 2.4) |
| SRR522869 | Mexico, 454 Titanium (the genotype of the reference consensus) | 9x | interpretable; no k-mer analysis (homopolymer errors) |
| SRR522868 | Mexico, 454 GS20 (pool of at least two genotypes) | 5x | interpretable for depth only |
| SRR646564 | Peru genotype 1, HiSeq PE 2x100 (30 M-pair subsample mapped; full run used for the k-mer spectrum) | 21x | interpretable; cleanest library |
| SRR650708 | Peru genotype 1 (same DNA), HiSeq ~3-kb mate-pair, subsample | 15x | interpretable; split reads dominated by chimeras, pairs used for linkage |
| SRR644531 | Peru genotype 2, 454 | 4x, uneven | allele presence only |
| SRR14668031 | Zambia, proglottid, MiSeq "genomic" run | 0.43x | allele presence only; anomalous at TSOL18 (section 4) |
| SRR14668032, SRR14668033 | Zambia, egg RNA-seq libraries (mostly genomic DNA) | - | allele presence only (HISAT2 BAMs of module 06) |

"Five interpretable libraries" = the first five; "three Illumina libraries" = SRR524725, SRR646564, SRR650708; "three
genotypes with usable depth" = two Mexican, one Peruvian.

Other species, downloaded and verified this round (`manifests/reads_xspecies_runs.tsv`; 9 runs, 39.5 GB, size and md5
equal to the NCBI record, `vdb-validate` ok, BioSample = that of the assembly; raw files deleted after processing,
`data/reads_xspecies/logs/deleted_files.tsv`): *T. multiceps* PacBio Sequel SRR6902695-97 (18.35 Gb, N50 15.4 kb) and
HiSeq SRR3103080; *T. saginata* GA II SRR2890401, SRR2890402; *T. asiatica* HiSeq SRR2890209, SRR2890205;
*T. hydatigena* HiSeq X SRR13396652. All five short-read runs of the first three species and the *T. hydatigena* run
passed the QC rules fixed in advance (reads streamed = manifest; single-copy null 2.5-97.5 % within 0.67-1.39; GC fold
0.85-1.37); none was dropped. How many worms a BioSample contains is not stated in any record.

## 2. TSOL18 (L050, contig_01408): what the reads show

### 2.1 Junction census (`r2_tsol18_junction_census.tsv`, `r2_tsol18_junction_kmer_copies.tsv`, `r2_tsol18_kmer_window_profile.tsv`)

TSOL18 lies in a 5,363-bp unit (contig_01408:1-5363; one gene per unit). Reads spanning a junction (templates counted
once; >= 15 nt anchored on each side, >= 25 nt for 454), normalised to the number of reads that span one point of
single-copy sequence in the same library (2,998 points in BUSCO genes; mean 15.7 / 19.3 / 9.7 / 8.4 / 2.8 reads,
variance/mean 1.42 / 2.99 / 1.57 / 1.16 / 1.09):

| junction | Peru PE SRR646564 | Mexico 454 Ti SRR522869 | Peru mate-pair SRR650708 | Mexico GA IIx SRR524725 (see 2.4) | k-mers, Peru PE |
|---|---|---|---|---|---|
| unit end -> unit start (head to tail, HT) | 83 reads, 5.29 [3.6-8.0] | 43, 5.12 [3.4-7.8] | 45, 4.68 | 108, 5.60 | 5.38 [3.2-10.8] |
| unit end -> flank (EF) | 30, 1.91 [1.2-3.2] | 14, 1.67 [0.9-3.0] | 36, 3.75 | 78, 4.05 | 1.97 |
| partial unit end from 4,611 -> spacer | 15, 0.96 [0.5-1.8] | 9, 1.07 | 21, 2.19 | 48, 2.49 | 0.88 |
| partial unit end from 5,062 -> spacer | 24, 1.53 [0.9-2.6] | 15, 1.79 | 20, 2.08 | 33, 1.71 | 1.16 |
| flank end (18,098) -> contig_05397 / contig_05389 | 0.64 / 1.40 | 1.55 / 1.31 | 0.52 / 1.04 | 0.88 / 0.93 | 0.72 / 1.56 |
| unit start entered from non-unit sequence | 0 reads | 0 | 10 (chimeras) | 0 | - |
| controls: unit interior 2,500; flank 12,000; Tso31 | 4.08; 1.85; 0.45 | 4.41; 1.07; 0.60 | 4.79; 1.56; 0.83 | 9.18; 3.27; 1.09 | unit body 4.44; flank 2.31; Tso31 1.00 |

* Units are joined head to tail: about five HT junctions per haploid genome by split reads and by junction k-mers.
* HT : EF read ratio is 2.8 : 1 (Peru PE), 3.1 : 1 (454 Ti) and 1.4 : 1 (GA IIx), not the 4 : 1 expected if all units
  formed a single head-to-tail run with one flank. The unit-to-flank junction and the flank (5,364-18,098; k-mers 2.31) are each present about twice,
  and the flank end continues into two different contigs, each at about one copy.
* The end of the unit is present in more copies than its body, in two steps (Peru PE k-mers): body 1-4,609 **4.44**,
  4,611-5,061 **5.88**, 5,063-5,363 **6.75**, i.e. two extra partial unit ends that start at 4,611 and 5,062.
* The two "inverted flank-unit junctions" of the referee analysis are the two ends of one short spacer: the partial
  ends face each other in opposite orientation across ~326 bp (13 nt + flank 10,750-10,859 + ~146 nt not in the
  assembly + flank 9,235-9,205 + 26 nt). Evidence: single 454 reads that read through the spacer (Mexico 454 Ti 1 read
  across the whole spacer and 4 with both flank pieces; Peru genotype 2: 1 and 2), and same-strand read pairs with both
  mates in the unit (mate-pair library: 67 pairs with both mates in the unit body, all in one orientation, 85 with one
  mate in a partial end; 45 in GA IIx).
* No read enters the start of a unit from non-unit sequence in the four libraries that can show it.
* The assembled contig is a mosaic consensus: its N bases at 4,610, 5,062 and 5,364 sit where copies diverge.

### 2.2 Arrangement (`r2_tsol18_arrangement_models.tsv`, `r2_tsol18_arrangement_fit.tsv`, `r2_fig_tsol18_models_schematic.tsv`)

Explicit candidate arrangements were compared with 52-55 observables per library (split-read classes, junction and
segment k-mers, pairs, single-read links).

| model | result |
|---|---|
| one head-to-tail run with one flank (4-6 units) | excluded: unit-to-flank junction ~2, flank ~2, partial-end junctions present |
| the same plus an unattached second flank | excluded: same observations; no flank start entered from elsewhere |
| two separate blocks, each: inverted flank piece, partial unit end, units, flank (referee's simplest fit) | junction counts fit, but excluded as two separate places by the linkage across the spacer |
| arms of units around the flank (the arrangement in the *T. multiceps* assembly) | excluded: no flank-end -> unit junction, no unit-start entry |
| **two inverted arms of head-to-tail units, their partial ends facing across the ~326-bp spacer, a flank copy at each outer end** | **compatible** with 4 or 5 complete units: 50 of 52 observables in Peru PE, 53 of 54 in 454 Ti; 3 or 6 units fail |
| the same with one arm holding no complete unit | excluded: predicts ~64 same-strand pairs between unit and proximal flank, 0 observed |
| the same with only one outer flank | excluded |

The compatible arrangement is "compatible, not resolved": how the complete units divide between the arms (each arm
has at least ~1.5-2.4 kb of unit start next to its partial end), which flank-end continuation belongs to which arm,
the full spacer sequence and whether the arrangement is the same in every genotype cannot be decided with 74-480-nt
reads and ~3-kb mate pairs. Two residuals are not explained (split reads at the spacer end 10,859 below the k-mer
value; 1.8 times more body x partial-end pairs than predicted).

### 2.3 Number of complete units (`r2_copy_number_supported_sets.tsv`, `r2_copy_number_joint_likelihood.tsv`, `r2_copy_number_inputs.tsv`)

One joint likelihood over libraries replaces the round-1 intersection of per-library intervals. Target = the unit
body (1-4,609), which is not inflated by the partial ends. log2 ratio ~ Normal(log2 N + library effect, within-library
null); library effect ~ Normal(0, tau = 0.34 log2 units, estimated from collapsed sequence; 0.31 gives the same sets);
Y69 fragments ~ beta-binomial(j/N, rho = 0.0175).

Inputs, unit body: depth 4.30 (Peru PE), 5.34 (Peru mate-pair), 3.90 (454 Ti), 3.82 (454 GS20), 6.42 (GA IIx raw; 4.38
GC-adjusted); 25-mers 4.44, 5.82 and 7.09 (Peru PE, mate-pair, GA IIx raw).

| evidence | supported set (within 1.92 log-likelihood units) | continuous estimate [95 %] |
|---|---|---|
| depth + Y69 fraction, five libraries (primary) | {4, 5} | 4.3 [3.6-5.2] |
| depth only, five libraries | {4, 5} | 4.6 |
| depth, without GA IIx or with GA IIx GC-adjusted | {4, 5}; {4} when the Y69 fraction is added (depth of the four libraries without GA IIx + Y69 fraction of all five) | 4.1-4.3 |
| HT junctions only (assumes the compatible arrangement) | {4-6} | 4.7 |
| depth + Y69 fraction + HT junctions | {4, 5} | 4.3 |
| 25-mers, three Illumina libraries | {5-7}; {4-7} without GA IIx or with it GC-adjusted | 5.6; 5.0-5.1 |

* **TSOL18: 4-5 complete units per haploid genome by the joint estimate from read depth and the Y69 read fraction
  across five libraries (4.3, 3.6-5.2); the mapping-free 25-mer estimate from the three Illumina libraries taken alone
  gives 5-7 (4-7 without the GC-biased GA IIx library)** (orchestrator ruling 10, with the method of each half named;
  key `r2read_headline_tsol18_copy_number`; `final_integration_parts/ruling10_estimate_check.md` of the review records).
  No single integer is stated. The three estimates, each defined once (keys `r2read_jl__TSOL18_unit_body__<variant>__*`):
  (a) depth + Y69 fraction, five libraries: 4.3 [3.6-5.2], set {4, 5} (the headline); (b) depth only, five libraries:
  4.6 [3.6-5.9], set {4, 5}; (c) 25-mers, three Illumina libraries: 5.6 [4.0-7.8], set {5-7}, and without GA IIx 5.1
  [3.4-7.5], set {4-7}. Intervals are 95 % profile-likelihood intervals; sets are the integers within 1.92
  log-likelihood units of the maximum. The log-likelihood difference between 4 and 5
  is 0.98 (primary model); the data do not distinguish them. The mapping-free 25-mer counts reproduce each library's
  depth value, but the three Illumina libraries alone (which include the GC-biased GA IIx library and the mate-pair
  library, both high) give the wider set that reaches 7.
* The Y69 fraction (section 4) is the fraction expected of one copy in four or five; how many complete units carry Y69
  is not stated (it would state an integer number of units).
* Letting the copy number differ between genotypes gains 0-1.9 log-likelihood units for three more parameters: no
  evidence for a difference and none against it. Copy number may differ between genotypes.
* Partial copies of the unit end (two, section 2.1) are in addition to the complete units; the CDS (1,843-2,986) lies
  in the body.

### 2.4 The GA IIx library (`r2_gc_diagnostic_summary.tsv`, `r2_gc_diagnostic_windows.tsv`)

Along contig_01408 the GA IIx / Peru PE depth ratio follows window GC (Spearman rho 0.64 over 36 500-bp windows; 0.63 in
the 25 flank windows, where copy number cannot confound it) and has no breakpoint; the same holds at TSOL16 (rho 0.52)
and L047 (0.68). The GA IIx values at TSOL18 (unit 6.47, CDS 7.95 by depth; 7.09 and 8.54 by k-mers) are therefore shown
only as that library; adjusted by the flank-only regression they are 4.33 [3.19-5.88] and 4.82 [3.55-6.55]. They are
not the upper end of any range.

## 3. TSOL16, Tso31 and the TSO45-type loci

| locus | depth, five libraries | 25-mers (Peru PE / mate-pair / GA IIx) | joint likelihood | statement |
|---|---|---|---|---|
| TSOL16 L079 (contig_02541, 6.7 kb) | contig 3.5-5.1 | 4.25 / 5.00 / 5.41 | depth {4, 5}; with the B-type fraction {4}; k-mers {4-6} | about four copies |
| Tso31 L012 | 1.0-1.2 | 1.00 / 1.27 / 1.05 | {1} | single copy |
| Tso31-like L013 | Mexico 1.0-1.7; Peru genotype 1 0.17-0.20 | 0 / 0 / 1.64 | - | deleted (4,585 bp, homozygous) in Peru genotype 1, by both methods |
| TSO45-type L119 group (with O185, O186) | 4.3-5.9 | L119 3.63 / 4.36 / 4.50 | depth {5-7}; k-mers {4-6} | multi-copy; the two methods differ by about one copy |
| TSO45-type L011 (contig edge) | 2.0-2.8 | 1.25 / 1.55 / 1.59 | depth {2, 3}; k-mers {1, 2} | not settled between one and three |
| TSO45-type L014 | 1.1-2.4 | 1.38 / 1.27 / 1.82 | {1, 2} | a real copy-number step at 36.0 kb inside its CDS in all libraries |
| TSO45-type L047 | 0.8-2.1 | 1.19 / 1.00 / 1.91 | {1} | single copy; the GA IIx excess is GC-linked |
| flank of the TSOL18 unit | 1.8-3.0 | 2.31 / 2.82 / 3.36 | {2} | about two copies |

TSOL16 (`r2_tsol16_clip_clusters.tsv`, `r2_tsol16_mate_links.tsv`): reads clipped at the contig end continue into
contig_03498, reads clipped at its start into contig_01704 or contig_02522, never into the other end of the contig; 0
everted end-to-start pairs; mates leave to contig_02522 (196 GA IIx, 75 Peru PE pairs), 03498, 01496, 03187, 03471,
which are at 1.3-2.2 copies (repeats excepted) while the contig is at ~4. **TSOL16: about four copies in a duplicated
segment larger than the assembled contig, with at least two distinct flanks at each end; not a head-to-tail repeat of
the contig.**

## 4. Published variants in all material (`r2_variant_counts_summary.tsv`, `r2_variant_counts_all_material.tsv`, `r2_variant_haplotypes_all_material.tsv`, `r2_genbank_record_types.tsv`)

**One count per site (final integration, 2026-12-13).** Every count of this section, of the key numbers and of the joint
likelihood is the canonical count defined in `r2_variant_count_definition.tsv` (row C): FRAGMENTS (a read pair counts
once; primary records only, supplementary / secondary / QC-fail ignored), base quality >= 20 on every record, MAPQ >= 0,
duplicates excluded (samtools markdup flag on any record of the fragment; position-based in the egg RNA-seq BAMs), a
fragment whose mates disagree is dropped; exact 95 % intervals. Other tables state other quantities, each labelled in a
`count_definition` column: the round-1 variant tables (`published_variant_read_support.tsv`,
`named_antigen_site_matrix.tsv`, `variants_family_loci.tsv`, `tsol16AB_distinguishing_positions.tsv`,
`fig_variant_map_data.tsv`) count fragments on the family BAMs including fragments seen only through a supplementary
alignment (H69Y Peru mate-pair 20/82 instead of 19/77); the locus figure table (`r2_fig_tsol18_locus_variants.tsv`)
counts reads at base quality >= 13 (24/81 Peru PE, 21/83 Peru MP, 0/15 Peru genotype 2, 0/17 Zambia); the superseded
`af_depth_compatibility.tsv` counts pileup reads (22/79, 23/87, 0/15). Their "q0" / "q20" is MAPQ, not base quality.
`r2_variant_count_reconciliation.tsv` lists every library x site x table (H69Y, TSOL16 A/B-type and third difference,
TSO45-1A, TSO45-3A/5A-type): 65 of 561 rows differ from the canonical count, every one under a labelled other rule, and
an independent recount from the BAMs reproduces each of them under its table's own rule. Quote only the canonical count.

| site | GA IIx (Mexico A) | 454 Ti (Mexico ref.) | 454 GS20 (Mexico pool) | Peru 1 PE | Peru 1 mate-pair | Peru 2 | Zambia genomic | Zambia egg libraries |
|---|---|---|---|---|---|---|---|---|
| TSOL18 H69Y (contig_01408:2240), Y69 | 53/238, 22.3 % [17.2-28.1] | 8/30, 26.7 % [12.3-45.9] | 5/18 | 22/78, 28.2 % [18.6-39.5] | 19/77, 24.7 % [15.6-35.8] | 0/13 (0/16 without the base-quality filter) | 0/12 | 0/122 and 0/12 (spliced, i.e. RNA: 0/25 and 0/6) |
| TSOL16 T37M (4602), B-type | 45/159 | 13/39 | 7/26 | 21/104 | 19/65 | 3/8 | 0/3 | not covered |
| TSOL16B third, synonymous difference (4615) | 0/165 | 0/37 | 0/23 | 0/106 | 0/74 | 0/9 | 0/3 | not covered |
| TSO45-1A E91K (L119:652) | 54/184 | 20/39 | 1/17 | 28/83 | 20/60 | 2/10 | 0/3 | - |
| TSO45-3A/5A-type (A88V, R87S, 11-bp deletion) | 7/129, 3/120, 0/100 | 41-44 % | 31 % | 22-24 % | 14-17 % | 6/9-6/10 | - | - |

* **H69Y.** In the three genotypes with usable depth (two Mexican, one Peruvian) Y69 is on 22-28 % of fragments, the
  fraction expected of one copy in four or five (pooled over the five libraries 107/441 = 24.3 % [20.3-28.5]). It was
  not seen in a second Peruvian genotype (0/13) or in Zambian material (0/12 genomic fragments; 0/134 fragments of two
  egg libraries, which consist mostly of genomic DNA; 0/31 spliced fragments), so the Y69 copy may be absent from, or
  not represented in, some isolates. Probability of seeing no Y69 fragment if it were on one copy in four / five: 0.024
  / 0.055 (Peru 2), 0.032 / 0.069 (Zambia genomic), 5.7e-16 / 1.5e-12 (egg library 1) - a probability under a stated
  copy model, not a test. Within the genotypes where it is seen, H69Y is a paralogous sequence variant; across material
  it may be a presence/absence difference.
* **Zambian genomic run** (`r2_zambia_library_characterisation.tsv`): genomic DNA, not RNA and not an amplicon (exon /
  intron depth 0.89; 0 of 57 exon fragments spliced; no duplicates), but the complete TSOL18 unit is at ~29 times that
  library's single-copy depth while the flank is at 2.5; rDNA and mitochondrion are also over-represented. The cause
  (more copies in that isolate, uneven amplification, contamination) cannot be decided. Its 0/12 therefore means "Y69 is
  not at the 22-28 % seen in the three genotypes", not "the Y69 copy is absent".
* **TSOL16.** The two coding differences of TSOL16B (T37M, Y38H) are on 20-33 % of fragments in the five libraries and
  on 3/8 in Peru genotype 2, always together on a fragment (106 fragments with both, 0 mixed). The third, synonymous
  difference of the published TSOL16B is in no read (0/405 in the five libraries). The genome carries "a copy carrying
  the two coding differences of TSOL16B", not the published TSOL16B; this confirms the two *tsol16* genes of Gauci &
  Lightowlers 2003 and shows both collapsed onto one assembled locus.
* **TSO45-type.** TSO45-1A E20K and E91K are present in all five libraries and linked on fragments (GA IIx: 14 with
  both, 23 with neither, 0 mixed). The TSO45-2A differences are at 17-30 % in all five. The 3A/5A-type copy (A88V, R87S
  and an 11-bp deletion) is on 14-44 % of fragments in four libraries but on 7/129, 3/120 and 0/100 in Mexico genotype A:
  a second case of copy content differing between genotypes. Twenty substitutions and four insertions of the published
  4B records, and the gene-only indels of 1A, are in no read.
* **GenBank records** (55 *T. solium* records; what each record itself says): 37 cDNA with cloning or PCR not stated,
  2 cDNA clones, 11 PCR products, 5 genomic DNA with nothing stated. AF017788 (mRNA) carries Y69; KY270461 (genomic
  DNA), AM774400 and HQ318713 carry H69; AY147842 carries M37, H38 and the synonymous base that no read has. No record
  states which residue 69 the vaccine construct carries.
* `published_variant_read_support.tsv` was rewritten in place (egg-library columns added; `read_verdict` reworded; the
  round-1 text kept in `read_verdict_round1`).

## 5. Family dosage on the final loci (`family_dosage.tsv`, `r2_family_dosage_classes.tsv`, `r2_family_loci_depth_summary.tsv`, `r2_family_loci_depth.tsv`, `r2_kmer_copy_number_loci.tsv`)

"Sequence dosage" = read-implied sequence relative to the assembled sequence of the loci (CDS union); it is not a gene
number.

| class (loci) | five libraries | three Illumina libraries | without loci whose CDS is >= 50 % repeat-annotated (five) | without any repeat-annotated base (five) |
|---|---|---|---|---|
| all OAF (88) | 2.8-3.7 | 3.1-3.7 | (63) 2.7-3.6 | (28) 2.4-3.3 |
| OAF-only architecture (81) | 2.7-3.5 | 3.0-3.5 | (57) 2.5-3.3 | (28) 2.4-3.3 |
| mixed architecture (7) | 3.3-4.8 | 3.5-4.8 | (6) 3.7-5.4 | - |
| oncA-like (38) | 3.3-6.2 | 4.0-6.2 | (18) 2.7-4.3 | (6) 3.0-5.2 |
| genes of orthogroups with >= 10 *T. solium* members, family excluded (1,131) | 2.0-2.7 | 2.4-2.7 | (612) 1.6-2.3 | (440) 1.7-2.3 |
| all WBPS genes, family excluded (12,299) | 1.12-1.25 | 1.21-1.25 | 1.07-1.15 | 1.07-1.15 |

* Every one of the 126 loci has a depth tier in each library or an explicit reason: 57 of 88 OAF loci and 29 of 38
  oncA-like loci are assessable individually; 31 and 9 are members of 14 multi-mapping groups (>= 90 % identity), for
  which only the group sum is identifiable and is given. The 66 loci shared with the round-0 list reproduce their
  round-1 ratios (largest difference 5e-5).
* Loci at >= 1.5 times single-copy depth, per library (GA IIx / 454 Ti / 454 GS20 / Peru PE / mate-pair): OAF 67 / 49 /
  50 / 53 / 59 % (53 % in all three Illumina libraries, 45 % in all five); oncA-like 61 / 45 / 47 / 50 / 53 %; genes of
  large orthogroups 46 / 37 / 41 / 41 / 46 %; all genes 13 / 11 / 11 / 11 / 12 %. Ratio of proportions OAF / large
  orthogroups 1.21-1.45 per library, 1.36 in all three Illumina libraries (bootstrap over contig clusters 1.06-1.67),
  1.33 in all five (0.99-1.69); oncA-like / large orthogroups 1.21 (0.69-1.70).
* The family is collapsed about three-fold; genes of large orthogroups about 2-2.7-fold; so the family exceeds other
  large families modestly, and the oncA-like group is not distinguishable from them by the proportion of loci.
  TSOL18 and TSOL16 are examples of a family-wide collapse: multi-mapping groups of family loci reach 7-20 times
  single-copy dosage.
* Mapping-free check on every final locus (three Illumina libraries): median 25-mer / depth ratio 0.97-1.02, Spearman
  rho 0.90-0.96 (effect size); 6-11 % of loci discordant by a pre-set rule, 1-4 % outside multi-mapping groups (14 loci
  in all; listed). Family dosage by the span-based 25-mer estimator used for the other species: OAF 3.59 (Peru PE),
  3.82 (mate-pair), 4.04 (GA IIx; fails the GC rule of that estimator); 1.94-2.35 without loci within 2 kb of a
  scaffold end.

## 6. Genome-wide context

* Collapse by depth (`collapsed_summary.tsv`, round 1, unchanged): 15.0-17.2 % of the assembly is at >= 1.5 times
  single-copy depth; the reads imply 190-236 Mb of sequence like the assembled 122.4 Mb.
* What the collapsed sequence is (`r2_collapsed_composition.tsv`): unannotated sequence 56-58 % and soft-masked
  repeat 32-33 % of the sequence at >= 1.5x, genes 8-11 %, OAF plus oncA-like loci 0.4-0.5 %; 92-94 % of the excess depth
  is unannotated or repeat. Fraction of each class at >= 1.5x: OAF loci 53-62 %, oncA-like 38-46 %, genes of large
  orthogroups 23-27 %, soft-masked repeat 44-51 %, unannotated 17-20 %. Transposon classes are not available
  (RepeatMasker is not installed).
* Whole-read 21-mer spectra (`r2_kmer_spectrum_summary.tsv`, `r2_genomescope_fits.tsv`, `r2_read_vs_assembly_spectrum.tsv`):
  only the complete Peruvian HiSeq run (SRR646564, 128.9 M pairs, k-mer coverage 81) supports a model fit.
  GenomeScope2: haploid length 247-249 Mb with ploidy 1 and 2, heterozygosity 0.03-0.08 %, no half-coverage peak.
  Model-free (k-mer mass above the error trough / single-copy peak, without mitochondrial, rDNA and PhiX k-mers): 245-253
  Mb, or 223-230 Mb without k-mers above 100 times the peak. The GA IIx library (coverage 20, GC-biased) gives 263-313 Mb
  depending on how the peak is defined, and the mate-pair subsample (coverage 11) cannot be fitted; neither is used
  for a size.
* Of the 21-mers that occur once in the assembly, 88.6 % are at single-copy read multiplicity and 10.7 % at >= 1.5
  times it in the full Peruvian run (the assembly-free counterpart of the 15-17 % by depth); k-mer mass absent from the
  assembly is at most 37.6 Mb-equivalents.
* Genome size side by side (orchestrator ruling 13; no single "true" size is claimed): the 21-mer spectrum of the
  complete Peruvian run 245-253 Mb, beside read depth 190-236 Mb (221 Mb in the Peruvian PE library) and 122.4 Mb
  assembled; published 251 Mb (clones) and 270 Mb (cytometry), C-value 0.28 pg (Aguilar-Diaz et al. 2006, as quoted
  by a referee; not checked against the paper). GenomeScope2 on the same spectrum: 247-249 Mb (key
  `r2read_headline_genome_size_genomescope2_Mb`). Every estimate, its method, library and role (reported / beside /
  not used, with the reason) in one table: `r2_genome_size_comparison.tsv`.

## 7. Other species

### 7.1 The 18K unit is shared with *T. multiceps* (`r2_xsp_18K_*`, `r2_fig_xsp_18K_locus_alignment.tsv`, `r2_tsol18_unit_insilico_digest.tsv`)

* The *T. solium* unit (5,363 bp) aligns over its full length to every unit of the *T. multiceps* To18 array (period
  5,366 bp) at 88.1 % identity (matches / alignment columns; minimap2 0.8808 over 5,359 columns, blastn 0.8804), and
  the unit ends coincide. The *T. solium* flank aligns to the sequence beyond the *T. multiceps* array (LG5:18,210,259-
  18,221,957; 85.7 %) and, inverted, to a second copy on the other side of the array (78.0 %). **A repeated 18K unit and
  its neighbouring sequence predate the divergence of the two species.**
* Between unit end and flank *T. multiceps*, *T. saginata* and *T. asiatica* carry a ~4.8-kb segment (4,762-4,817 bp;
  95 % identical among them) of which *T. solium* has 965 bp.
* In both species the array is bracketed by flank-homologous sequence in inverted orientation and carries inverted
  unit-end material, but the inversion breakpoints differ (*T. solium*: unit positions 4,611 and 5,062, joined through
  flank pieces; *T. multiceps*, twice, and *T. asiatica*: 3,751 | 173 in *T. solium* coordinates). The inverted
  arrangements are not shown to be homologous.
* Other assemblies: *T. saginata* one complete unit plus a partial one at a scaffold end; *T. asiatica* seven hits on
  four scaffolds, five within 1 kb of a scaffold end; *T. crassiceps*, *T. pisiformis*, *T. hydatigena* only diverged
  segments (66-76 % identity); none in *Hydatigera* or *Echinococcus* at nucleotide level. These assemblies cannot give a
  copy number.
* In-silico digest of the unit (40 common 6-cutters): 16 cut once (e.g. BamHI, PstI, EcoRV, XhoI) and give a single
  5,363-bp band carrying the whole CDS whatever the copy number; 15 do not cut (e.g. EcoRI, HindIII); 9 cut 2-4 times.
  One band on a genomic Southern blot and several copies are compatible.

### 7.2 The *T. multiceps* array in long reads of the assembled isolate (`r2_tmul_pacbio_*`, `r2_tmul_array_*`, `r2_tmul_illumina_arm_differences.tsv`)

* 435 subreads (337 molecules) carry unit sequence; 63 molecules carry >= 3 units joined head to tail; the longest
  runs are 6 consecutive units (two molecules; the terminal units truncated by the read ends). The period on single
  molecules is 5,386 bp after correction for raw-read insertions.
* The assembly shows two inverted arms of five units around a spacer. The reads support one arm only: the ~4.8-kb
  segment next to the spacer exists in one version (0 read segments and 0 specific 25-mers of the version assembled at
  arm 1; 2,275 against 381 read bases at the 59 arm-difference sites; 57 of 59 sites with zero Illumina fragments at the
  arm-1 position), the outer array end (an inverted partial unit joined to the first unit) and the inner end (units,
  segment, spacer) are each spanned by MAPQ-60 reads, no read contains unit sequence beyond the second gap, and no read
  spans either gap. The second arm is an assembly duplication, not a second arm and not a haplotig.
* Array units per haploid genome: long-read depth 5.3-6.0 (four definitions); short-read 25-mers 5.8-7.8; at least 6
  on single molecules; the assembly holds 9.7. **About 5-8 array units; the ten units in two arms of the assembly are
  not supported.** All unit-like copies (array plus single diverged copies): 7.8-8.2 (long reads), 8.8-8.9 (25-mers),
  against 12.8 in the assembly.
* **Positive control: accepted as passed, with a caveat** (orchestrator ruling 11; `r2_positive_control_verdict.tsv`):
  short-read 25-mer estimates (5.8-7.8) agree with long-read depth from the assembled isolate (5.3-6.0) and single
  molecules carry up to 6 consecutive head-to-tail units. The caveat travels with every use (figure / legend and text):
  the assembly's ten units in two arms are not supported by reads, and each species rests on two libraries.
* The earlier disagreement at the spacer (0.50 by long reads, 1.21 by 25-mers) is a placement effect: 15 of its 19
  1-kb windows have other assembled copies at >= 97 %; summed over the copies the long reads give 0.96 per assembled
  copy. Not explained: a 1.6-1.8-fold difference in the four copy-specific windows, and a short-read excess in 7 of 54
  100-bp bins of the unit.

### 7.3 Copy number of the named types in other species (`r2_xsp_kmer_qc.tsv`, `r2_xsp_named_type_copy_number.tsv`, `r2_xsp_named_type_depth.tsv`, `r2_xsp_family_dosage.tsv`)

Each species' single-copy null (2.5-97.5 % of per-gene ratios) is in the QC table: *T. multiceps* 0.67-1.36,
*T. saginata* 0.85-1.39 and 0.77-1.39, *T. asiatica* 0.69-1.31 and 0.77-1.31; no half-coverage peak in any run.

| type | *T. solium* (reference) | *T. saginata* (two runs) | *T. asiatica* (two runs) | *T. multiceps* (one run) |
|---|---|---|---|---|
| 18K unit, 25-mers | 25-mers, three Illumina libraries: 5.6 [4.0-7.8], set 5-7 (4-7 without GA IIx); the headline, depth + Y69 fraction over five libraries, is 4-5 (4.3, 3.6-5.2) | 6.0 [4.3-7.1], 5.4 [3.9-7.0]; assembly 1 | 14.1 [10.8-20.3], 14.6 [11.2-19.0]; assembly ~3 | 8.8 [6.5-13.2] unit-like; assembly 12.8 |
| 18K, mapping | - | CDS 5.3, 5.0 | 15.8, 15.5 unit-equivalents | 10.1 [8.1-13.6] unit-like |
| 16K | about four | 6.8-7.3 (25-mers), 5.5-5.9 (mapping); assembly 1 | 11.0-11.2, 10.6; assembly 1 | 1.3 per assembled copy (5 loci), within the null |
| 45W | L119 group multi-copy | 15 loci within the null | 45W_d1: all 5 loci above the null; 45W_d2: 8-9 of 13 | 14 loci within the null |
| Tso31 | 1.0 | within the null | 0.44-0.78 per assembled copy (contigs duplicated in the assembly) | d1 1.49 (above the null), d2 within |
| OAF sequence dosage relative to the assembly (span-based 25-mers) | 3.6-3.8 (Peru libraries) | 1.67, 1.58 | 2.10, 2.19 | 1.12 |
| oncA-like dosage | 3.4-4.2 | 1.67, 1.55 | 1.28, 1.34 | 1.21 |

* **Multi-copy 18K genes are not peculiar to *T. solium***: about 5-6 unit copies in *T. saginata* and about 14-16 in
  *T. asiatica*, by two methods in each of two libraries, against one and three assembled.
* The copies differ among themselves: 16-18 positions of the *T. saginata* unit and 68 of the *T. asiatica* unit carry a
  minority base at copy-like fractions (3.3 and 13 per kb, against 0.08 and 0.31 heterozygous-like sites per kb
  genome-wide); the *T. multiceps* array units are near-identical (1 position).
* *T. multiceps* 18K loci, read copies per assembled copy: **0.79 per locus over the locus span** (the quantity of the
  named-type sum 9.5, of its single-copy ranges 10.8-13.2 for independent loci / 8.0-16.3 for identical copies, and of
  the locus calls; key `r2read_xsp_tmul_18K_per_locus_span`); the same estimator over the CDS only gives 0.94-0.95
  (sum 11.4; key `r2read_xsp_tmul_18K_per_locus_CDS_only`), another quantity. 11 of the 12 loci have no
  assembly-unique 25-mer, so a per-locus value is the family's read copies shared equally among the assembled copies,
  not twelve independent confirmations (`r2_xsp_per_locus_feature_comparison.tsv`, every species and named type).
* Assembled locus counts understate the family's sequence by about 1.6 times in *T. saginata*, 2.1 in *T. asiatica*,
  1.1 in *T. multiceps* and about 3.6 in *T. solium*; relative family size between species cannot be read from the
  assemblies.

### 7.4 *T. saginata* TSA18: the two published forms (`r2_tsa18_genbank_records.tsv`, `r2_tsag_tsa18_diagnostic_sites.tsv`, `r2_tsag_tsa18_read_support.tsv`)

X98577, X95983 and AJ319900 encode one protein (form A, TSA18/HP6); HQ318711 (isolate 8, Taiwan) differs at 21 of 127
residues (form B). The two forms differ at 56 nucleotide sites (33 in the CDS). In the reads of the sequenced isolate
form A is on 5,076 and 4,664 fragment-sites and form B on 41 and 37 (0.8 %), almost all at one intron site that is a
variant among form-A copies; 865 and 815 linked fragments are all form A, none all form B; form-A-specific 25-mers are at
5.7 and 5.1 copies, the 701 form-B-specific 25-mers at a median of 0. **Under the rule written before the counts: only
one form is present in this isolate. The two published TSA18 genotypes do not co-occur as copies in the sequenced
sample; whether they are alleles or isolate-specific copies stays open.** That earlier isolate surveys mistook copies
for alleles remains a hypothesis; this one test does not support it for TSA18. Evidential table for the
supplement (two forms x two libraries x mapping / form-specific 25-mers, with the count definition of every cell and one
key per cell `r2read_tsa18_evidence__<run>__form<A|B>__<mapping|kmer25>`): `r2_tsa18_evidence_table.tsv`. The few
form-B observations are the intron site D008 (39 / 36 fragments; the 3 form-B 25-mers whose only diagnostic site is D008
carry 24-32 reads); outside D008, 2 and 1 fragment-sites and 0 of 698 form-B 25-mers with more than one read.

### 7.5 *T. hydatigena*: is the assembly inflated by haplotigs? (`r2_thyd_*`)

BUSCO (compleasm, genome mode): single 68.9 %, duplicated 1.5 %, fragmented 8.6 %, missing 21.0 %. Self-alignment: 4.8 %
of the assembly lies in blocks >= 97 % identical over >= 10 kb on another sequence (14.4 % of the unplaced sequences,
0.35 % of the chromosome-scale ones); 5 of 715 OAF loci are duplicated together with their flanks. Reads (null
0.82-1.22): 178 of 715 OAF loci (24.9 %) are at half depth against 12.3 % of random windows; OAF sequence dosage 0.96
times the assembled sequence (null 1.00-1.03), oncA-like 1.21. Under the rule fixed before the counts: no evidence of
haplotig inflation; the 715 loci are not halved by reads. Qualification found afterwards: among loci measured by their
own unique 25-mers 48 % are at half depth (0 of 458 BUSCO genes), so the verdict is close to its threshold; at most 38
half-depth loci (5 %) have a half-depth partner that could be the same locus assembled twice. Supported: "715 loci in
the assembly; reads support 0.96 of their sequence; about a quarter are carried by one haplotype only".

## 8. Validation of the depth method (round 1, unchanged; `validation_copy_number.tsv`, `validation_notes.md`, `library_reproducibility.tsv`)

* Single-copy BUSCO genes centre on 1.00 in every usable library; 95 % ranges 0.71-1.45 (GA IIx), 0.79-1.25 and
  0.78-1.30 (HiSeq), 0.63-1.48 and 0.73-1.39 (454); an independent set of 205 odb12 genes gives the same spread.
* Mitochondrial genome 33-147 copies per haploid genome; the single assembled rDNA unit 84-157.
* In-silico collapse (31 assembled two-copy segments, one copy masked): recovery of the masked copy's reads 0.97-1.00
  at >= 97 % identity, 0.94-0.97 at 92-95 %, 0.77-0.85 at 86-88 %. Depth counts copies down to roughly 85-90 % identity;
  more diverged copies are invisible to both methods.
* The two libraries of Peru genotype 1 agree at single copy; in collapsed sequence the mate-pair library reads 7-21 %
  higher. Between-library SD of log2 ratio in collapsed sequence beyond the within-library null: 0.34 (the tau of
  section 2.3). The GA IIx library reads 1.09-1.13 times the other libraries on collapsed 1-kb windows and 1.2 times on
  gene CDS, and up to 2 times at GC-rich loci.

## 9. Read-backed variation (round 1; not recomputed, wording corrected)

Callable single-copy genome 72.7 Mb jointly (`diversity_genomewide.tsv`, `variant_filter_cascade.tsv`); intervals are
100-kb block-bootstrap intervals, i.e. within-genome sampling error for one pair of genotypes.

* Each Illumina library is one essentially homozygous genotype (heterozygous-looking SNVs 2.1-3.6 per Mb, upper
  bounds; no allele-fraction peak at 0.5; no half-coverage k-mer peak). A pool of identical siblings is not excluded.
* Homozygous differences between the two sequenced genotypes (Mexico GA IIx vs Peru genotype 1): 34.5 per Mb
  (27.0-42.7), 3.5e-5 per bp of callable single-copy sequence, a lower bound; the two Mexican genotypes differ at about
  2e-5. The two Peruvian libraries: 0 opposite homozygotes in 81.4 Mb.
* 96 % of raw SNV records lie in the 19 % of the assembly at >= 1.5x: intermediate-frequency sites are paralogous
  sequence variants of collapsed copies.
* Family loci: the variant tables (`variants_family_loci.tsv`, `isolate_genotypes.tsv`, `named_antigen_site_matrix.tsv`)
  cover the regions of the round-0 locus list (71 loci, 66 of them final OAF loci, plus 20 oncA-like genes; 399 kb);
  the 22 OAF loci added by the round-1 rule have dosage (section 5) but no variant table. In those regions: 2,558
  variable sites, 360 in CDS; intermediate-frequency sites per kb rise with the depth ratio of the locus (Spearman rho
  0.72-0.76 across the 89 loci of the frozen membership in each Illumina library; since the final integration the sites
  are assigned to the frozen family loci, so the former oncA-like genes TsM_000348000 and TsM_000381700 are no longer
  family loci of `isolate_genotypes.tsv` / `psv_vs_depth.tsv`). Homozygous differences between the Mexican and the Peruvian
  genotype: 4 SNVs, none coding, and the 4,585-bp deletion of Tso31-like L013; about one coding difference was expected
  by chance, so zero observed has no weight. Tso31 (L012) has no variable site in any Illumina library.
* The site flag for a shift in allele fraction between genotypes is now descriptive (|difference| >= 0.25 against both
  Peruvian libraries, same direction, >= 20 fragments): 151 sites.

## 10. What the reads do not resolve

* 4 versus 5 complete TSOL18 units, and whether the number is the same in every genotype.
* The order of the pieces at the TSOL18 locus beyond the compatible arrangement: arm sizes, which flank belongs to which
  arm, the full spacer; the arrangement and unit size of the TSOL16 duplication; any phase of full gene haplotypes.
  No long reads of *T. solium* are public.
* Copies less than ~85-90 % identical to an assembled locus (invisible to depth and to 25-mers); dosage is a lower
  bound for old duplicates.
* Whether Y69, the TSOL16B-type copy or the TSO45-3A/5A-type copy are absent from, or only under-sampled in, the
  material where they were not seen (13 and 12 fragments in Peru genotype 2 and the Zambian genomic run); what the
  29-fold unit excess of the Zambian genomic run is.
* Individual copy numbers inside the 14 multi-mapping groups (40 final loci).
* Library and genotype effects: three genotypes, one library each except Peru genotype 1; all depth-usable libraries
  are cyst material, so a somatic contribution cannot be excluded (the conserved, germline array of *T. multiceps*
  argues against it for TSOL18).
* In other species: the number of worms per BioSample; the exact unit number on one *T. multiceps* molecule (no read
  spans the whole array); arrangement and junctions of the 18K copies in *T. saginata* and *T. asiatica* (no junction
  census was made there, so "head to tail" is not claimed for them); what the half-depth loci of *T. hydatigena* are.

## 11. Statements of round 1 that are withdrawn

| round-1 statement | now |
|---|---|
| one array of a fixed integer number of units; a single integer "compatible with every library" | 4-5 complete units by the joint estimate from read depth and the Y69 read fraction across five libraries (4.3, 3.6-5.2), the 25-mer estimate from the three Illumina libraries alone 5-7 (4-7 without GA IIx); two inverted arms compatible, order unresolved (2.2, 2.3) |
| unit range with the GA IIx values as its upper end ("4.0-6.5", "3.3-8.0", "about four to six") | GA IIx shown only as that library with its GC diagnostic (2.4) |
| Y69 and the TSOL16B type described as present in all material and as differences between copies only | paralogous variants in the three genotypes where they are seen; Y69 not seen in other material (4) |
| "the bases specific to TSO45-3A/5A are in no read" | the 3A/5A-type copy is read-supported in four libraries and nearly absent from Mexico genotype A (4) |
| family dosage on the round-0 list of 71 loci; tiers "52 modelled / 19 fragments" | final 88 OAF and 38 oncA-like loci by class (5) |
| test statistics for family against background and for variant density against depth | proportions, ratios and bootstrap intervals (5, 9) |
| *T. multiceps* "3-12 copies, the palindrome possibly an artefact" | about 5-8 array units; second arm not supported by reads (7.2) |
| "fixed differences", Mexico against Peru | homozygous differences between the two sequenced genotypes (9) |

The files and columns superseded are listed in `r2_superseded_files.tsv`; keys of the integration table that change
are mapped in `r2_old_vs_new_headline_numbers.tsv`.

## 12. Files

| subject | files |
|---|---|
| key numbers, consistency, index | `r2_key_numbers.tsv`, `r2_old_vs_new_headline_numbers.tsv`, `r2_consistency_report.tsv`, `r2_superseded_files.tsv`, `r2_fig_data_index.tsv`, `manifests/reads_r2_outputs.tsv` |
| TSOL18 locus | `r2_tsol18_junction_census.tsv`, `r2_tsol18_clip_clusters.tsv`, `r2_tsol18_split_read_chains.tsv`, `r2_tsol18_junction_sequences.fa`, `r2_tsol18_junction_kmer_copies.tsv`, `r2_tsol18_kmer_window_profile.tsv`, `r2_tsol18_arrangement_models.tsv`, `r2_tsol18_arrangement_fit.tsv`, `r2_gc_diagnostic_*.tsv` |
| copy number | `r2_copy_number_inputs.tsv`, `r2_copy_number_joint_likelihood.tsv`, `r2_copy_number_supported_sets.tsv`, `r2_copy_number_genotype_N.tsv`, `r2_copy_number_tau.tsv`, `r2_copy_number_rho.tsv`; genome size side by side: `r2_genome_size_comparison.tsv` |
| TSOL16 | `r2_tsol16_clip_clusters.tsv`, `r2_tsol16_mate_links.tsv` |
| variants | `r2_variant_counts_all_material.tsv`, `r2_variant_counts_summary.tsv`, `r2_variant_haplotypes_all_material.tsv`, `r2_zambia_library_characterisation.tsv`, `r2_genbank_record_types.tsv`, `published_variant_read_support.tsv` |
| dosage, k-mers, spectra | `family_dosage.tsv`, `r2_family_dosage_classes.tsv`, `r2_family_loci_depth*.tsv`, `r2_family_multimap_groups.tsv`, `r2_kmer_copy_number_loci.tsv`, `r2_kmer_vs_depth_summary.tsv`, `r2_family_dosage_kmer_all_species.tsv`, `r2_kmer_spectrum_*.tsv`, `r2_genomescope_fits.tsv`, `r2_read_vs_assembly_spectrum.tsv`, `r2_collapsed_composition.tsv`, `r2_pvalue_removal_log.tsv` |
| other species | `r2_xsp_18K_*.tsv`, `r2_tsol18_unit_insilico_digest.tsv`, `r2_tmul_*.tsv`, `r2_xsp_kmer_*.tsv`, `r2_xsp_named_type_*.tsv`, `r2_xsp_per_locus_feature_comparison.tsv`, `r2_xsp_family_dosage.tsv`, `r2_tsa18_*.tsv` (incl. the evidential table `r2_tsa18_evidence_table.tsv`), `r2_tsag_*.tsv`, `r2_thyd_*.tsv` |
| figure data (tidy) | `r2_fig_tsol18_locus_depth.tsv`, `r2_fig_tsol18_locus_junction_arcs.tsv`, `r2_fig_tsol18_locus_variants.tsv`, `r2_fig_tsol18_locus_features.tsv`, `r2_fig_tsol18_models_schematic.tsv`, `r2_fig_variant_fractions.tsv`, `r2_copy_number_inputs.tsv`, `r2_fig_xsp_18K_locus_alignment.tsv`, `r2_fig_tmul_array_longreads.tsv`, `r2_fig_xsp_copy_number.tsv`, `r2_xsp_18K_dotplot_segments.tsv` |
| round 1, still valid | provenance, mapping, validation, genome-wide collapse and genome-wide variation tables listed in `manifests/reads_outputs.tsv` |
| round 1, superseded | `superseded_round1/` (round-1 copies of rewritten tables; the round-1 notes `depth_headlines`, `variants_family_headlines` and the caption of `fig_read_variants`, moved there in the final integration; the round-1 key table of the committed state `key_numbers.round1_db8a989.tsv` + `.sha256`, input of `r2_old_vs_new_headline_numbers.tsv`) |

Kept data: BAMs `data/reads/bam/` (21 GB), family BAMs, VCFs, trimmed FASTQs (round 1); round-2 intermediates
`data/reads/r2_locus/`, `data/reads/r2_copy_number/`, `data/reads/r2_kmer/` (6 GB) and `data/reads_xspecies/` (4.8 GB:
baited reads, small BAMs, k-mer dumps). All raw downloads of this round were deleted after verification and can be
fetched again with `workflow/12_reads/60_xspecies_download.sh` and `58_kmer_spectra.sh`.
