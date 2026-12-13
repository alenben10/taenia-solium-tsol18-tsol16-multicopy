# Read-backed variation at the antigen-family loci - headline numbers (agent C2, for the team lead)

Runs: SRR524725 Mexico TsM (GA IIx 2x74; same isolate as the reference); SRR646564 (HiSeq PE) and SRR650708
(HiSeq mate-pair) Peru (specimen contested; one BioSample); 454: SRR522868 (Mexico, GS20, ~104-bp reads -
NOT long reads), SRR522869 (Mexico, Titanium ~440 bp), SRR644531 (Peru, probably a different, human-derived
proglottid); SRR14668031 Zambia (0.43x: anecdotal only). Methods, parameters, rules: `workflow/12_reads/README_variants_family.md`.
All numbers below come from `variants_family_loci.tsv` and the tables named; the number tables are reproduced
by `workflow/12_reads/37_headline_tables.py` (`data/reads/variants/family/logs/37_headline_tables.md`).

Scope: 71 tsol_wbps OAF loci + 20 oncA-like genes, each +- 2 kb, plus whole contigs 01408, 02541, 00794, 01377
(83 regions, 399 kb). 2,558 variable sites (union of bcftools and freebayes, MAPQ >= 0 and >= 20), 360 of them in CDS.
Primary record = fragment-level allele counts (BQ >= 20, duplicates excluded, non-proper pairs kept).

## 1. What the reads say, in one paragraph

Almost all read-backed variation at the family loci is **paralogous sequence variation inside collapsed
loci, shared by Mexican and Peruvian material**, not allelic variation between isolates. Intermediate-AF sites
per kb rise steeply with the depth ratio (Spearman rho 0.72-0.75 across 91 loci in each Illumina run, an effect size; table 6).
Across all family and oncA-like regions there are **4 candidate fixed Mexico-vs-Peru SNVs, none in a CDS**, plus
**one 4,585-bp deletion (Tso31-like L013) homozygous in the Peruvian HiSeq material**. The published variant
forms of TSOL18 (AF017788, H69Y) and TSOL16B (T37M/Y38H) are read-supported **collapsed gene copies present in
every isolate**, not errors and not isolate alleles.

## 2. Sites by class per run (all regions; site-alleles)

| class | SRR524725 Mex | SRR646564 Peru | SRR650708 Peru MP | SRR522868 Mex454 | SRR522869 Mex454 | SRR644531 Peru454 | SRR14668031 Zam |
|---|---|---|---|---|---|---|---|
| fixed_alt | 19 | 41 | 23 | 20 | 57 | 58 | 80 |
| PSV_candidate | 1,672 | 1,566 | 1,535 | 1,204 | 1,442 | 428 | 509 |
| polymorphic_single_copy | 26 | 47 | 27 | 27 | 56 | 48 | 0 |
| intermediate_AF_depth_ambiguous | 21 | 79 | 31 | 0 | 2 | 8 | 0 |
| sample_specific_in_collapsed | 168 | 139 | 121 | - | - | - | - |
| library_discordant_in_collapsed | 0 | 146 | 116 | - | - | - | - |
| multimap_only | 87 | 86 | 93 | 167 | 66 | 28 | 15 |
| low_frequency / ref / low_depth | 308 / 215 / 18 | 215 / 179 / 36 | 388 / 167 / 33 | 457 / 444 / 215 | 347 / 485 / 79 | 313 / 281 / 1,370 | 328 / 279 / 1,323 |
| reference_N_artifact | 24 | 24 | 24 | 24 | 24 | 24 | 24 |

454 classes use agent B's GC-corrected locus CDS ratio (sites inside a locus span) plus a raw (not GC-corrected)
1-kb window ratio with fixed 0.5 / 1.5 thresholds (no null); the 454 "single-copy" calls are therefore weak. Zambia:
agent B's locus CDS ratio only (context `collapsed` or `unknown`).
`library_discordant`: present in Peruvian Illumina reads, absent from the Mexican Illumina library, but present in a
Mexican 454 library (same isolate) - 262 Peru-run calls that would otherwise have been "Peru-specific".

## 3. Named antigens

Sites assigned to the locus (locus +- 2 kb). Classes per run: PSV / fix / spec = sample_specific_in_collapsed /
libdisc / mq0 = multimap-only / lowf / N = reference-N artefact. Depth = agent B's CDS ratio (Mex / SRR646564 / SRR650708).

| antigen (locus) | depth ratio | sites | Mexico SRR524725 | Peru SRR646564 | Peru SRR650708 | Mex 454 (868 / 869) | CDS sites (any class; classes in the run columns) |
|---|---|---|---|---|---|---|---|
| TSOL18 (L050) | 7.95 / 4.20 / 5.78 | 5 | PSV4, N1 | PSV4, N1 | PSV4, N1 | PSV4 / PSV3 | **H69Y** (FnIII1), AF 0.22 / 0.28 / 0.24; 454 0.28 / 0.27 |
| TSOL16 (L079) | 5.23 / 4.06 / 4.69 | 25 | PSV22, fix1, lowf2 | PSV21, fix1 | PSV22, fix1 | PSV22 / PSV20, fix1 | **T37M + Y38H** (FnIII1), AF 0.28 / 0.20 / 0.28; 20 other PSVs intron/flank |
| Tso31 (L012) | 1.05 / 1.04 / 1.22 | **0** | - | - | - | - | none: no variant called in the Illumina runs over the 6.2-kb locus +- 2 kb (454/Zambia are counted only at Illumina-called sites) |
| Tso31-like (L013) | 1.72 / 0.17 / 0.20 | 0 | - | - | - | - | none; Peru: locus deleted (section 7) |
| Tso31-like (L111, contig edge) | 3.40 / 1.69 / 2.97 | 9 | PSV4 | PSV3, spec4, amb1 | PSV4, spec4 | PSV3 / PSV5 | S127S, T136I (FnIII1); Peru-only 4-site cluster at 1365-1380 (flank) |
| TSO45-type L011 (edge) | 2.84 / 1.96 / 2.34 | 33 | PSV13, amb3 | PSV14, poly10, libdisc9 | PSV12, libdisc3 | PSV11 / PSV19 | 14 nonsyn + 2 frameshift + 7 syn, all FnIII2 (e.g. N168K, A166V, I159V, T154A, E153D) |
| TSO45-type L014 | 2.39 / 1.55 / 1.64 | 17 | PSV8 | PSV8, mq0 8 | PSV8, mq0 9 | PSV4 / PSV7 | T184I, P210L (C-terminal) |
| TSO45-type L047 | 2.08 / 1.19 / 1.16 | 2 | PSV1 (V68G, AF 0.11) | **fix1** (intron) | **fix1** (intron) | 0 | V68G (FnIII1) Mexico AF 0.11 only; intron 4251 A>C fixed in Peru |
| TSO45-type L119 | 5.88 / 4.37 / 4.87 | 34 | PSV27, spec2 | PSV26, libdisc5 | PSV26, libdisc5 | PSV22 / PSV31 | 21 nonsyn + 2 frameshift(11-bp del/ins, libdisc) + 1 syn: signal peptide E20K; linker R24W, E25K; FnIII1 L35F..P122S (16); C-terminal R133Q, H139D |
| TSO45-type O185 (168-bp fragment) | 1.73 / 0.87 / 1.92 | 9 | mq0 5 | mq0 7 | mq0 3 | mq0 2 / 2 | 6 nonsyn, all MAPQ-0-only: not attributable to this locus |

Amino-acid changes on the named antigens fall overwhelmingly in the FnIII domains (TSOL18, TSOL16, L011, L119),
with a few in the signal peptide (L119 E20K), linker and C-terminal region (L014, L119). Every one of them is a
PSV / copy difference present in both Mexican and Peruvian material (or multimap-only), except: L011/L119
"libdisc" frameshifts (Peru Illumina + Mexican 454, not Mexican Illumina) and the L047 V68G (Mexico Illumina AF 0.11).
Plot data: `fig_variant_map_data.tsv` (134 site rows); per-site AF matrix: `named_antigen_site_matrix.tsv`.

### TSOL16A vs TSOL16B (`tsol16AB_distinguishing_positions.tsv`)
AY147841 (A, mRNA) and AY147842 (B, mRNA) both align to contig_02541; they differ at exactly 3 positions
(AY147843, the A gene, has the A base at all 3):

| position (L079 CDS) | WBPS | A | B | SRR524725 | SRR646564 | SRR650708 | SRR522868 | SRR522869 | SRR644531 |
|---|---|---|---|---|---|---|---|---|---|
| 4602 (c.110, T37M) | C | C | T | C114 T45 | C83 T21 | C49 T19 | C19 T7 | C26 T13 | C5 T3 |
| 4604 (c.112, Y38H) | T | T | C | T120 C44 | T85 C21 | T48 C19 | T19 C7 | T26 C12 | T5 C3 |
| 4615 (c.123, H41H syn) | C | C | T | C165 | C106 | C76 | C23 | C37 | C9 |

* The two B coding differences are carried by 20-33 % of reads in every run, Mexican and Peruvian, at a locus
  at 4-5x single-copy depth (nearest k/n 3/10, 2/8, 3/9): **a TSOL16B-type copy is present but collapsed onto
  the single assembled TSOL16 locus in every isolate.**
* They are always on the same fragment (4602T+4604C together in 44 / 21 / 19 / 12 fragments of SRR524725 /
  SRR646564 / SRR650708 / SRR522869; 0 fragments carry one without the other).
* The third, synonymous B difference (4615T) is in 0 of 76-165 reads per run: either a cDNA/cloning error in
  AY147842 or an unsampled copy. The published B mRNA is therefore not exactly present.
* The TSOL16A gene record AY147843 carries the alternative base at 4 intron/UTR PSVs (4246, 4322, 6034, 6422; AF
  0.45-0.57 in reads) and one base (2914 T>C) found in no read: the published A gene is a different collapsed
  copy from the WBPS consensus in its introns, with an identical CDS.

### Published-variant matches (`published_variant_read_support.tsv`, alignments >= 97 % identity)
* **TSOL18 AF017788 H69Y** (01408:2240 C>T): in reads of every Illumina run (53/238, 22/78, 20/82) and both
  Mexican 454 runs (5/18, 8/30); 0/13 in the Peruvian 454 specimen. Not a cDNA error: a TSOL18 copy carrying Y69
  (~1 in 4 copies; Mexico 4/16 per diploid). HQ318713 (Venezuela) differs from WBPS at 1841 (2 bp upstream of
  the ATG): 0 reads in any run. KY270461 is identical.
* **TSO45-1A** (AF267115/AF267123): its two coding differences E20K (1046) and E91K (652) are PSVs at L119 (AF
  0.40-0.46 and 0.29-0.34) and on fragments are always together (Mexico 14 fragments both 1A, 23 both
  reference, 0 mixed).
* **TSO45-2A** (AF267116): all 8 differences from WBPS are read-supported PSVs at L119 (AF 0.15-0.67);
  6-7 of the 8 occur together on single fragments (section 5).
* **TSO45-3A / 5A** (AF267117/8): 14 differences at L119 and 3 at O185; read-supported only in part (772/790/802
  combination: 38 / 19 / 14 fragments); the 3A/5A-specific bases at 668-682 are never seen; at O185 (contig_09015)
  27A/31T are rare (AF 0.05-0.23) and 132T is in SRR646564 (7/16) and Peru 454 (1/3) only.
* **TSO45-4B / 1C / W-C1** (AF267124, AF267122, AF525461): the two differences 36611 (P210L) and 36643 (L014) are
  linked PSVs (Mexico 19 fragments both, 0 mixed); W-C1's third base (36649) is in no read.
* Chinese TSO45-A/B variants (AF5238xx): 0.94-0.99 identity to L119/O185; several of their private bases are in no
  read (e.g. A6 843G/846T, A5 105A); bases shared with the Mexican variants are the PSVs above.
* **Tso31c/d** (AY752891/2, Peru cDNAs): their 2-3 differences from WBPS (14973, 15233, 16836 insertion) are in
  0 reads of any run; Tso31 (L012) itself has no variable site at all in 7 runs.

## 4. Fixed Mexico-vs-Peru differences (all 91 family/oncA-like regions)

Rule: both Peruvian Illumina runs fixed_alt (AF >= 0.9) and Mexico ref/low-frequency (AF <= 0.1).

| site | locus / feature | Mexico (Illumina; 454 868/869) | Peru SRR646564 / SRR650708 | Peru 454 |
|---|---|---|---|---|
| contig_00794:12888 G>T | intergenic (Tso31/TSO45 array, between O158 and L012) | 0/38; 0/7, 0/10 | 16/16, 11/11 | no reads |
| contig_00794:27561 T>C | intergenic, 350 bp right of the L013 deletion | 0/19; 0/5, 0/7 | 26/26, 9/10 | no reads |
| contig_01377:4251 A>C | L047 (TSO45-type) intron | 0/59; 0/7, 0/8 | 20/20, 22/22 | no reads |
| contig_02309:426 G>A | L072 / oncA-like TsM_000552000 upstream flank | 0/39; 0/8, 0/9 | 32/32, 12/12 | no reads |

**4 fixed differences, 0 in CDS, 0 amino-acid changes** (+ the L013 deletion). The Mexican 454 libraries agree
with the Mexican Illumina library at all 4. In addition (not fixed): 151 sites with an allele-fraction
difference >= 0.25 against both Peru runs (same direction, >= 20 fragments in each Illumina library; 15 in CDS;
round 1 used a Fisher test and gave 143), concentrated in 18 loci (O188 65, TsM_000881300 17, L069 16, L080 13); 86 sites variable in both Peruvian runs, absent from the Mexican Illumina
library and not detected in the Mexican 454 libraries (49 of them at oncA-like TsM_000881300; 21 also in the Peruvian 454 specimen), and 168 Mexico-only sites (68 confirmed by Mexican 454) - all
inside collapsed sequence, where "allele of one copy" and "copy gain/loss" cannot be distinguished.
No candidate fixed difference has Mexico fixed for the alt and Peru reference.

Assembly-based comparison (`assembly_snv_read_check.tsv`, 413 rows of `isolate_variants_detail.tsv`): of the
Peru-vs-WBPS SNVs that can be placed on WBPS (50 hua/pun rows), **0 are confirmed fixed differences**; 16 are
Peruvian-assembly errors (no Peruvian read), 15 are PSVs/shared, 6 Peru-only intermediate, 11 mixed, and E133D
(L086, OG035) is a WBPS consensus error (all Illumina reads 51/51, 18/18, 19/19 and GS20 3/3 carry D; only the
Mexican Titanium 454 library carries E, 8/8). GCA-Mexico vs WBPS: 17 GCA-Mexico errors, 2 WBPS errors, 40 PSVs,
24 indels absent from all reads (assembly errors), 44 indels at the L147 junction (section 7), 10 at L126 (no reads).
225 rows are not assessable (reference locus not on WBPS).

## 5. Haplotypes within fragments (`fragment_haplotypes.tsv`, `published_variant_phasing.tsv`)

| | SRR524725 | SRR646564 | SRR650708 | SRR522868 | SRR522869 | SRR644531 |
|---|---|---|---|---|---|---|
| loci with informative fragments (>= 2 variable sites on one fragment) | 58 | 59 | 58 | 58 | 59 | 48 |
| loci with > 2 combinations, each in >= 3 fragments | 37 | 36 | 34 | 25 | 33 | 10 |
| ... of those at CDS ratio < 1.5 | 4 | 4 | 2 | 1 | 5 | 1 |

Named antigens, max combinations (>= 3 fragments): TSOL18 2 / 3 / 2 (Mex / 646564 / 650708; window 4797-4879,
flank); TSOL16 4 / 3 / 3; L011 4 / 4 / 4; L119 4 / 4 / 4 (Mexican 454 Titanium: 5); L014 2; L111 2.
> 2 distinct combinations in one library at one assembled locus is depth-independent evidence of more than
one copy OR of several genotypes in pooled material (both isolates are cyst/pooled material) - fragments cannot
tell these apart. That only 4 of the 37 Mexican loci with > 2 combinations are at CDS ratio < 1.5 favours copies.

**Can the TSO45-1A/2A/3A/5A differences be phased?** Only pairs/clusters inside one fragment:
* 74-bp reads with ~500-bp inserts (Mexico) link sites up to ~450 bp apart only through pairs (both ends must
  each hit a site); 100-bp reads with ~300-bp inserts (SRR646564) up to ~250 bp; the short-insert half of
  SRR650708 similarly; its 2.5-kb mate pairs link two ends, not the sequence between them. 454 Titanium reads
  (~440 bp) cover ~400 bp contiguously, but SRR522869 has only 9x and SRR522868 is ~104-bp GS20.
* 1A (E20K + E91K, 395 bp apart, in different exons): phased in Mexico (37 fragments: 14 1A-type, 23 reference-type,
  0 recombinant); not in Peru (0-1 spanning fragments at 300-bp inserts).
* 2A (8 differences over 344 bp): up to 6 (Mex, 650708) or 7 (646564, 454) of the 8 on one fragment; the 5-site
  block 789-820 occurs as the complete 2A combination in >= 25 / >= 20 / >= 6 fragments (Mex / 646564 / 650708; lower bounds: only the 25 most frequent combinations are stored). The full 8-site 2A haplotype is not
  observed on any single fragment.
* 3A/5A (14 differences over 292 bp at L119): at most 3-5 (Illumina) or 7 (454) on one fragment; their distinctive
  668-682 bases are absent from all reads. 3A and 5A are identical at every position where they differ from WBPS,
  so the reads cannot separate 3A from 5A.
* Full-length phasing of any TSO45 gene (~1.7 kb, 4 exons) is not possible with these libraries: it needs long reads.

## 6. PSV count vs depth ratio (`psv_vs_depth.tsv`; intermediate-AF sites per kb of locus +- 2 kb)

| CDS ratio | Mexico: loci (with any) / median / mean per kb | SRR646564 | SRR650708 |
|---|---|---|---|
| < 0.5 | 1 (1) / 0.23 / 0.23 | 2 (1) / 0.11 / 0.11 | 2 (0) / 0 / 0 |
| 0.5-1.5 | 29 (8) / 0 / 0.44 | 39 (10) / 0 / 0.45 | 35 (10) / 0 / 0.34 |
| 1.5-2.5 | 20 (8) / 0 / 0.90 | 25 (22) / 3.0 / 4.9 | 21 (15) / 1.5 / 2.5 |
| 2.5-5 | 21 (21) / 3.5 / 5.1 | 11 (11) / 4.8 / 6.6 | 14 (14) / 3.5 / 7.1 |
| >= 5 | 20 (20) / 6.3 / 12.4 | 14 (14) / 5.1 / 13.6 | 19 (19) / 5.2 / 11.0 |
| Spearman rho (91 loci) | 0.752 | 0.718 | 0.750 |

Yes: loci with higher depth ratio carry many more intermediate-AF sites; single-copy-depth loci mostly have none
(Tso31 L012: 0 sites; 23 of 91 loci have no variable site in any Illumina run).

## 7. Structural differences (`structural_family_loci.tsv`, `tandem_junction_evidence.tsv`)

* **L013 (Tso31-like), contig_00794:22,629-27,211 - homozygous 4,585-bp deletion in the Peruvian HiSeq material.**
  0 reads in SRR646564, 0.02x in SRR650708; Mexico 1.0x (Illumina), 0.98x / 1.08x (454). Evidence: 17 FR pairs
  spanning the block with median insert 4,911 bp (library 307 + 4,582 expected) in SRR646564 and 36 RF mate pairs
  with median 6,852 bp in SRR650708; clipped reads at both edges whose clipped sequence lands on the opposite edge
  (22,629 -> 27,215; 27,212 -> 22,607); both Peruvian assemblies (tsol_hua AOMU01002834, tsol_pun JSUL01000985)
  carry the flanks contiguously with exactly 4,585 bp missing; GCA-Mexico has the segment. The Peruvian 454
  specimen (SRR644531) has 10 alignments in the block (3 full-length 454 reads, ratio 0.12) - inconclusive at 4x;
  Zambia 21 reads (ratio 0.83, anecdotal presence).
* **L126 (contig_05300:429-1,666)**: no Illumina reads in any isolate (Mexico 0.07x) but Mexican 454 Titanium
  1.25x: the WBPS copy is not supported by short reads (96.8 % paralogue L124 takes them) - assembly artefact /
  454-error-bearing duplicate in the reference; not an isolate difference.
* **L147 (scaffold_01048:24,493-24,495)**: no read spans it in any run (25-79 clipped reads per Illumina run at the
  two edges), but pairs span it with normal inserts: reads carry ~48 bp of CT-rich tandem-repeat-like sequence
  missing from the WBPS consensus, inside L147's 3'-most coding exon. Reference consensus error, all runs.
* **TSOL18 tandem junction - found.** The collapsed segment is contig_01408:1-5,363 (depth step at 5,363: 287 -> 119
  reads Mexico, 134 -> 42 SRR646564). 41 / 39 / 27 / 20 reads (Mex / 646564 / 650708 / Mex454-Titanium) are clipped
  at 5,364 with the clipped sequence continuing at contig position 2; 53 / 40 / 30 / 16 reads are clipped at
  position 1 continuing from ~5,344-5,363; SA tags join 5,300 <-> 0; 426 (Mexico) and 98 (SRR646564) outward-facing
  pairs join the segment end to its start. **TSOL18 sits in a head-to-tail tandem array with a ~5.36-kb repeat unit**
  (one TSOL18 gene per unit; depth implies ~4-8 units per haploid genome). Unit count cannot be measured with these
  reads.
* **TSOL16: no tandem junction.** The whole 6,665-bp contig is at 4-5x, but no clipped or split read joins its end to its
  start and there are 0 outward pairs; clipped reads at both ends continue into other sequence (SA: end ->
  contig_03498:~2,100; mates at the end on contigs 03405/03471/03498/01496; at the start on contig_02522, 196 pairs in
  Mexico). The TSOL16 repeat unit extends beyond the contig, so its length and arrangement are not resolved.

## 8. Limits - what the reads cannot resolve

* **Pooled cyst material**: the Mexican sample is cysticerci from one pig (possibly several genotypes), the Peruvian
  HiSeq runs are pooled pig cysts; intermediate AF at single-copy depth (26-47 sites per run, 4-6 in CDS) may be
  heterozygosity or pool diversity, and > 2 fragment combinations may be pooling rather than copies.
* **One library per isolate (Illumina)**: an isolate difference and a library/cyst-composition difference cannot be
  separated. Evidence that this matters: 262 Peru calls are matched by Mexican 454 but not Mexican Illumina; at
  L111 the two Peruvian libraries of one BioSample disagree (AF 0.56 vs 0.25); 406 of 2,504 site summaries have the
  two Peruvian runs disagreeing on variable vs not. A difference seen in one Peruvian library but not the other
  is not treated as an isolate difference.
* **Multi-mapping at 74-100 bp**: loci within ~90 % identity exchange reads (O185: all variation MAPQ-0-only;
  L014 8-9 MAPQ-0-only sites in Peru; L126 receives no reads). Copies < ~85-90 % identical to an assembled copy are
  invisible, so PSV counts are lower bounds.
* **Reference bias**: reads from divergent copies/haplotypes align worse or not at all (L013 in Peru: 0 reads, shown
  to be a deletion; elsewhere, divergence could hide differences).
* **Collapsed loci**: a site present in one isolate only within collapsed sequence ("sample_specific_in_collapsed")
  cannot be assigned to "allele of one copy" vs "copy gain/loss"; k/n fractions are indicative (depth ratios carry
  +-30-40 % CIs).
* **454 / Zambia**: counted only at Illumina-called sites; 454 indels uninterpretable; SRR522868 is 104-bp GS20;
  SRR644531 (2-4x) and Zambia (0.43x) support presence/absence anecdotes only. Zambian rows are flagged
  `low_depth_sample_0.43x`.
* **Annotation**: UTRs are not annotated ("UTR_or_flank"); ORF-fragment loci have no domain coordinates; oncA-like
  signal-peptide cleavage sites are not available.

## 9. Failures, substitutions, not verified

* First calling pass without `bcftools mpileup -A` silently dropped non-proper pairs (21-60 % of reads at these loci,
  esp. the mate-pair run); found by the count validation, re-run with `-A`. Recount by hand with
  `samtools mpileup -A -B -Q 20 -q 0`.
* freebayes was meant as a named-antigen cross-check; because bcftools' diploid model missed low-AF PSVs it was run
  over all regions and the site set is the union of both callers (bcftools sites with AF >= 0.1: 98.9 % also found by
  freebayes; freebayes added 527 such sites).
* Own counts vs bcftools AD: exact 57-100 % per run, within +-2 reads 95-100 %, never more than +1 read higher;
  vs samtools mpileup: 89 % exact in 560 comparisons (40 random SNVs x 7 runs x 2 MAPQ modes), max difference 3
  (fragment-level de-duplication).
* Codon annotation: 5 sites hand-checked (H69Y, T37M, Y38H, E20K, T184I), all agree; all 52 modelled OAF and 20
  oncA-like CDS translate to their recorded proteins.
* 454 depth context: agent B's GC-corrected locus CDS ratio (since the 2026-12-12 refresh, below) and a raw 1-kb window
  ratio (no GC correction); the 1-kb window ratio for Illumina is agent B's GC-corrected window.
* Not done: assembly of the TSOL18/TSOL16 units, counting array units, anything requiring long reads.
* Refreshed 2026-12-12 (closing fixes): 32-34, 36, 37 re-run because the 454 rows of `variants_family_loci.tsv` /
  `isolate_genotypes.tsv` predated agent B2's GC-corrected 454 rows in `locus_depth_copy_number.tsv` (58 site x run
  classes changed, all 454, all within PSV / single-copy / ambiguous; Illumina and Zambia rows unchanged); depth ratios
  are now carried unrounded from the depth table and rounded once (L119 4.87, L014 1.64; Mexico Spearman rho
  0.751 -> 0.752 because 3-decimal rounding no longer creates rank ties).
