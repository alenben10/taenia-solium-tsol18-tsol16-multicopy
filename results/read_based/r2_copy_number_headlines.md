# Round 2 copy-number headlines: variant counts in all material, GenBank records, joint likelihood (B1-copy-number; S2-01, S1-04, S2-02, S1-02, S3-13)

Every number is in a TSV written by `workflow/12_reads/50`, `51`, `52`, `41 extra`, `42` (commands and column dictionaries:
`workflow/12_reads/README_r2_copy_number.md`). Fragments: a read pair counts once. Default filter: base quality >= 20,
MAPQ >= 0, duplicates excluded. Intervals: exact Clopper-Pearson 95 %. No p-values; "probability of 0/n" is the binomial
probability of the observation under a stated copy model (one copy in four / five), not a test.

## 1. Variant counts in all nine libraries (`r2_variant_counts_summary.tsv`, `r2_variant_counts_all_material.tsv`)

### H69Y (contig_01408:2240, Y69 = T; in CDS exon 2088-2393)
| library | genotype / origin | Y69 / fragments | % [95 % CI] | no BQ filter | MAPQ >= 20 | dup. incl. | P(0/n) 1 in 4 / 1 in 5 |
|---|---|---|---|---|---|---|---|
| SRR524725 GA IIx | Mexico genotype A, DNA | 53/238 | 22.3 [17.2-28.1] | 53/240 | 53/238 | 54/249 | |
| SRR522869 454 Ti | Mexico reference genotype, DNA | 8/30 | 26.7 [12.3-45.9] | 8/39 | 8/30 | 8/30 | |
| SRR522868 454 GS20 | Mexico pool of >= 2 genotypes, DNA | 5/18 | 27.8 [9.7-53.5] | 6/20 | 5/18 | 6/19 | |
| SRR646564 HiSeq PE | Peru genotype 1, DNA | 22/78 | 28.2 [18.6-39.5] | 22/79 | 22/78 | 23/82 | |
| SRR650708 HiSeq MP | Peru genotype 1, DNA | 19/77 | 24.7 [15.6-35.8] | 22/81 | 19/77 | 20/82 | |
| Peru genotype 1 pooled | two libraries, one DNA | 41/155 | 26.5 [19.7-34.1] | 44/160 | | | |
| SRR644531 454 | Peru genotype 2, DNA (4x, uneven) | 0/13 | 0 [0-24.7] | 0/16 | 0/13 | 0/23 | 0.024 / 0.055 |
| SRR14668031 MiSeq | Zambia proglottid, DNA (see 2) | 0/12 | 0 [0-26.5] | 0/12 | 0/12 | 0/12 | 0.032 / 0.069 |
| SRR14668032 egg 1 | Zambia eggs, RNA-seq mostly gDNA | 0/122 (spliced 0/25, unspliced 0/97) | 0 [0-3.0] | 0/124 | 0/121 | 0/142 | 6e-16 / 2e-12 |
| SRR14668033 egg 2 | Zambia eggs, RNA-seq mostly gDNA | 0/12 (spliced 0/6, unspliced 0/6) | 0 [0-26.5] | 0/12 | 0/12 | 0/12 | 0.032 / 0.069 |

No fragment had discordant mates at 2240 in any library. Egg duplicates are position-based (the BAMs are not marked).
The 31 spliced egg fragments are certainly RNA: 0/31 Y69 (0.75^31 = 1.3e-4 if one transcribed copy in four).

**Supported sentence (ruling 5 wording, numbers filled in):** "In the three genotypes with usable depth (two Mexican,
one Peruvian) Y69 is on 22-28 % of fragments (53/238, 8/30, 22/78 and 19/77 fragments; 5/18 in a pool of Mexican genotypes),
the fraction expected of one copy in four or five. It was not seen in a second Peruvian genotype (0/13 fragments; 0/16
without the base-quality filter) or in Zambian material (0/12 genomic fragments; 0/134 fragments of two egg libraries [0/122 +
0/12], which consist mostly of genomic DNA; 0/31 spliced, i.e. RNA, fragments), so the Y69 copy may be absent from, or not
represented in, some isolates." Within the genotypes where it is seen, H69Y is a paralogous sequence variant (a difference
between copies, on about one copy in four); across material it may be a presence/absence difference. Caveat for the
Zambian genomic run: its TSOL18 unit is ~29x its single-copy depth (section 2); if those reads come from many more
copies, one Y69 copy would sit on only a few % of reads, so 0/12 says Y69 is not at the 22-28 % of the three genotypes,
not that it is absent.

### TSOL16 A/B (contig_02541; `site_class b_TSOL16B`, haplotypes in `r2_variant_haplotypes_all_material.tsv`)
| library | 4602 T37M (B) | 4604 Y38H (B) | 4615 3rd (synonymous) TSOL16B difference | fragments with 4602+4604: ref-ref / alt-alt / mixed |
|---|---|---|---|---|
| SRR524725 | 45/159 (28.3 %) | 44/164 | 0/165 | 113 / 44 / 0 |
| SRR522869 | 13/39 | 12/38 | 0/37 | 25 / 12 / 0 |
| SRR522868 | 7/26 | 7/26 | 0/23 | 19 / 7 / 0 |
| SRR646564 | 21/104 (20.2 %) | 21/106 | 0/106 | 83 / 21 / 0 |
| SRR650708 | 19/65 (29.2 %) | 19/64 | 0/74 | 44 / 19 / 0 |
| SRR644531 (Peru 2) | 3/8 | 3/8 | 0/9 | 5 / 3 / 0 |
| SRR14668031 (Zambia) | 0/3 | 0/3 | 0/3 | 3 / 0 / 0 |
| egg libraries | 0/0 | 0/0 | 0/0 (no coverage) | none |
The two coding differences of TSOL16B always travel together (all 106 B-type fragments carry both, 103 in the five
interpretable libraries; 0 mixed); the
third, synonymous difference is in no read of any library (0/405 fragments in the five libraries, 0/9 Peru 2, 0/3
Zambia; the egg libraries do not cover the site). Sentence: "the genome carries a copy carrying the two coding
differences of TSOL16B (on 20-33 % of fragments; also in the second Peruvian genotype, 3/8), not the published TSOL16B
itself". The TSOL16A gene record AY147843 differs from the reference at six more positions: 2914 (0 reads anywhere),
4246 / 4322 / 6034 / 6422 at 19-58 % (paralogous variants), 6484 (a 1-bp deletion in 296 of 299 fragments = WBPS
consensus error).

### TSO45-type (55 sites; `site_class c_TSO45`)
* TSO45-1A (AF267115 mRNA / AF267123 gene; L119, contig_04413): E91K (652) 54/184, 20/39, 1/17, 28/83, 20/60 (GA IIx,
  454 Ti, GS20, PE, MP), Peru 2 2/10, Zambia 0/3; E20K (1046) 95/205, 15/37, 6/27, 43/108, 32/85, 1/3, 3/6. On single
  fragments the two are linked: GA IIx 14 alt-alt / 23 ref-ref / 0 mixed (other libraries <= 4 informative fragments).
  The two TSO45-1A gene-only indels (404 +G, 434 del) are in no read.
* TSO45-2A (AF267116) differences 691, 789, 807, 813, 820, 1034 at 17-30 % in all five libraries (3-6 fragments in Peru 2
  and Zambia, present there too).
* TSO45-3A / 5A (AF267117/8): 660 A88V and 664 R87S and the 11-bp deletion at 667-678 (published deletion at 676) are on
  41-44 % of 454 Ti fragments, 31 % GS20, 22-24 % Peru PE, 14-17 % Peru MP, 6/9-6/10 Peru 2 - but only 7/129, 3/120 and 0/100
  in the GA IIx genotype: the 3A/5A-type copy is (almost) absent from Mexico genotype A. This is a second example of copy
  content differing between genotypes. The 3A/5A SNVs at 668-682 (except 682: 1-2 reads) are in no read.
* TSO45-4B (AF267119 / AF267124 / AY379478-9; L014, L011): 20 substitutions and 4 insertions at 36095-36215 and L011:103
  are in no read of any library; 36611, 36643, 36726 are at 26-55 % in the Illumina libraries.
* The diagnostic-site states of every published record are in `r2_genbank_record_types.tsv` (`diagnostic_site_states`).
  Three Chinese records (AF523828 TSO45-A6, AF523867 TSO45-A5, AF525462 TSO45W-A12) carry E91 with K20, a combination
  seen on no fragment (37 informative GA IIx fragments).

### `published_variant_read_support.tsv`: what was done
Rewritten under the same name by 50 (stage supersede) after the original was copied to
`superseded_round1/published_variant_read_support.round1.tsv`: 14 egg-library columns added (`SRR1466803{2,3}_*`),
`read_verdict` reworded (the round-1 rule used three Illumina libraries of two genotypes but said "all Illumina runs";
new text names them and lists the other material as seen / not seen / < 8 fragments, ending "presence in some
material says nothing about isolates that were not sequenced"), round-1 text kept in `read_verdict_round1`, `r2_note` added; all other columns and
rows identical to round 1 (checked). Registered in `r2_superseded_files.tsv`.

## 2. Zambian genomic run SRR14668031 (`r2_zambia_library_characterisation.tsv`, `r2_zambia_depth_bins_100bp.tsv`)
Ratios to the library's own BUSCO-CDS depth (0.80x; module baseline 0.43x); Peru genotype 1 PE in brackets.
* TSOL18 unit: CDS exons 25.1, introns 28.4, non-genic unit 28.9, unit end 4611-5363 28.7 [4.2, 4.4, 4.3, 5.8]; flank 2.7
  [2.2]; 100-bp bins: unit body median 26.6, flank 2.5, a step exactly at the unit-flank boundary (bin 5301-5400 27.6,
  5401-5500 2.5). Unit end / unit body 0.99 [1.35]. TSOL16 contig 7-11 [4.1]; Tso31 L012 0.32 (4 fragments) [0.97];
  six single-copy BUSCO genes 0.6-1.5; two egg-expressed genes 0.8 and 1.4; rDNA 1,518 [96]; mitochondrion 162 [24].
* Not RNA-derived: exon depth = intron depth (ratio 0.89 [0.95]); 0 spliced fragments of 57 exon fragments after HISAT2
  re-alignment (genome-wide spliced fraction 0.27 %); read-1 forward fraction 0.49.
* Not an amplicon / PCR jackpot: 0 duplicate-marked reads on the unit; 0.94 distinct 5' starts per read (max 2 reads at
  one start in exons, 9 in non-genic unit; rDNA for comparison 0.17 and 7,740); median insert 241-272 bp [BUSCO 246].
* Same divergence as the library's single-copy genes: 0.40 mismatches per 100 aligned bases on unit reads vs 0.43 in
  BUSCO CDS (no sign of a foreign source); HT junction reads present (22, census).
* Characterisation: genomic DNA with an excess of complete TSOL18 units confined to the unit (sharp step at the unit end)
  in a library that also over-represents other multi-copy sequence (rDNA 16x, mitochondrion 6.7x, TSOL16 ~2x relative
  to Peru genotype 1) at 0.43x, very uneven single-copy coverage. Cannot be decided: a larger array in this isolate,
  uneven amplification of multi-copy DNA, or contamination with unit-containing genomic DNA of another source. Copy
  number is not estimable from it. Its 0/12 Y69 count can mean: the Y69 copy is absent, or Y69 is one copy among many
  more units (expected on a few % of reads; 0/12 then likely); it cannot mean "the Zambian genome has no Y69 copy".
* Egg libraries (for comparison): TSOL18 exons 14.9 / 15.7, introns 11.1 / 0.01, non-genic 6.6 / 3.0, flank 4.4 / 5.7,
  single BUSCO genes 0-3 x their BUSCO mean; 55 % / 96 % of TSOL18 exon fragments spliced. Extremely uneven: not usable
  for copy number; their H69Y fragments are RNA (31 spliced) plus unassignable unspliced fragments.

## 3. What the GenBank records say (`r2_genbank_record_types.tsv`, 55 T. solium records)
Classes from the records' own qualifiers: 37 cDNA (cloning/PCR not stated in the record), 2 cDNA clone (AY379478/9,
/clone="1"/"2"), 11 PCR product (DQ861410 /note="PCR_primers=fwd_name: Tso31-F, rev_name: Tso31-R"; MK421576-85
/PCR_primers, isolates Tso31a-j, Peru), 5 genomic DNA (cloning/PCR not stated).
* AF017788 (TSOL18, mRNA, "activated oncosphere" in the definition; no country, clone or primers stated): Y69.
* KY270461 (TSOL18 "vaccine antigen" gene, genomic DNA; cites PMIDs 9650055 and 12672528; nothing about source,
  clone or primers): H69. AM774400 (HP6 mRNA, Venezuela, gravid proglottid): H69. HQ318713 (isolate 65, Venezuela,
  genomic DNA): H69 (and a G at 1841 seen in no read).
* AY147841 / AY147842 (TSOL16A / B mRNA) and AY147843 (TSOL16A gene): nothing stated about source; B carries M37 and the
  synonymous 4615 T.
* AF267115-AF267122 (TSO45 mRNAs, Mexico, activated oncosphere); AF267123/4 (genes, Mexico, adult): not stated how cloned.
* AY752884-92 (Tso22 / Tso31 mRNAs, Peru, oncosphere): not stated.
So the record pair that differs at H69Y is an mRNA (Y69) and a genomic sequence (H69) of the same laboratory; which
residue the vaccine construct carries is not stated in any record.

## 4. Joint likelihood for the number of complete units (`r2_copy_number_supported_sets.tsv`, `_joint_likelihood.tsv`, `_inputs.tsv`)
**Inputs** (GC-corrected depth ratios, unit BODY 1-4609; within-library null SD log2 in brackets): GA IIx 6.42 [0.25]
(GC-adjusted 4.38, as that library only, beside r2_gc_diagnostic_summary.tsv), 454 Ti 3.90 [0.21], GS20 3.82 [0.17],
Peru PE 4.30 [0.19], Peru MP 5.34 [0.26]; k-mers (no GC correction): GA IIx 7.09 (GC-adjusted 4.84), Peru PE 4.44,
Peru MP 5.82. CDS span 1843-2986: depth 7.14 (adj. 4.26) / 4.66 / 3.31 / 4.42 / 5.86; k-mers 8.54 (adj. 5.10) / 4.38 /
6.46. HT split reads (copies): 5.60, 5.12, 2.52, 5.29, 4.68.
**tau** (`r2_copy_number_tau.tsv`; between-library SD of log2 ratio in collapsed sequence, median ratio 3-7):
1-kb windows (n = 2,664) total 0.42, excess over the within-library null 0.345; 5-kb blocks (n = 183) 0.37 / 0.343;
gene CDS (n = 235) 0.47 / 0.40; selection 2-10: 0.39 / 0.30 (1 kb), 0.31 / 0.27 (5 kb); single-copy windows: total 0.24
(1 kb) / 0.13 (5 kb), excess 0 (the null already explains them). GA IIx offset in collapsed sequence +0.12 to +0.17 log2
(windows; 1.09-1.13x), +0.27 (gene CDS; 1.2x). Used: 0.343 (5-kb, unit body), 0.345 (1-kb, CDS span) - the referees'
0.31 is in the same range. Profiled tau (free) at TSOL18: 0.15-0.16 (body), 0.30-0.33 (CDS span).
**rho** (`r2_copy_number_rho.tsv`; 1,851 PSV sites, Peru PE vs MP, same DNA): 0.0175 (likelihood integrated over the site
fraction; method of moments 0.0215; profile MLE with a free fraction per site 0.005, biased low); the binomial fits far
worse (integrated log-likelihood 789 units lower). Beta-binomial used.

| target, variant (tau 0.34) | supported set (1.92) | 95 % posterior (flat N) | continuous N [95 %] | logL(4) - logL(5) |
|---|---|---|---|---|
| unit body, depth + allele, five libraries (primary) | {4, 5} | {4, 5} | 4.3 [3.6-5.2] | +0.98 |
| unit body, depth, five libraries (primary) | {4, 5} | {4-6} | 4.6 [3.6-5.9] | -0.37 |
| unit body, depth, without GA IIx | {4, 5} | {4-6} | 4.3 [3.3-5.6] | +0.57 |
| unit body, depth, GA IIx GC-adjusted | {4, 5} | {4, 5} | 4.3 [3.3-5.5] | +0.61 |
| unit body, depth + allele, without GA IIx / GA IIx GC-adjusted | {4} / {4} | {4, 5} / {4, 5} | 4.1 [3.4-5.0] / 4.1 [3.4-5.0] | +1.92 / +1.96 |
| unit body, k-mers, three Illumina libraries | {5-7} | {4-8} | 5.6 [4.0-7.8] | -1.79 |
| unit body, k-mers, without GA IIx / GA IIx adjusted | {4-7} / {4-7} | {4-7} / {4-7} | 5.1 [3.4-7.5] / 5.0 [3.6-7.0] | -0.69 / -0.84 |
| unit body, k-mers + allele | {4-8} | {4-8} | 6.9 [3.7-8.4] | -0.43 |
| unit body, HT junctions only [assumes the compatible arrangement] | {4-6} | {4-6} | 4.7 [3.5-6.5] | -0.51 |
| unit body, depth + allele + HT [assumes arrangement] | {4, 5} | {4, 5} | 4.3 [3.6-5.3] | +0.70 |
| CDS span, depth + allele, five libraries (primary) | {4-6} | {4-6} | 4.4 [3.6-5.9] | +0.31 |
| CDS span, depth, five libraries (primary) | {4-6} | {4-6} | 4.8 [3.8-6.3] | -1.04 |
| CDS span, depth + allele, without GA IIx / GC-adjusted | {4, 5} / {4, 5} | {4, 5} / {4, 5} | 4.1 / 4.2 | +1.48 / +1.58 |
| CDS span, k-mers, three Illumina | {5-8} | {5-8} | 6.1 [4.4-8.5] | -2.45 |
| CDS span, HT only / depth + allele + HT | {4-6} / {4-6} | {4-6} / {4-6} | 4.7 / 4.4 | -0.50 / +0.22 |
With tau = 0.31 the sets are the same as with 0.34; with tau = 0 (no library term) depth + allele gives {4, 5} (body) and
the without-GA-IIx variants {4}; tau total (0.37 / 0.42) widens some sets by one N (unit body depth only {4-6}; CDS-span depth + allele posterior {4-7}). Posterior weights
(flat prior, primary body variant): N = 3 0.001, 4 0.70, 5 0.26, 6 0.04, 7 0.003. The composition (how many complete units
carry Y69) is not stated: it would state an integer number of units (ruling 10); the Y69 fraction is that expected of
one copy in four or five.

**Genotype-specific N** (`r2_copy_number_genotype_N.tsv`, tau 0.34): log-likelihood with N free per genotype group
(GA IIx genotype, Mexico reference genotype, Peru genotype 1, GS20 pool; 3 extra parameters) minus one common N: unit body
depth 1.23, depth + allele 1.02, GC-adjusted 0.32 / 0.00; CDS span 1.72 / 1.92 / 0.89 / 0.12; TSOL16 contig 0.38 / 0.28.
Per-group sets are wide (unit body, depth + allele: GA IIx {4-11}, 454 Ti {3-6}, pool {3-6},
Peru genotype 1 {4-7}). The data give no evidence for different N between genotypes and cannot exclude it: "copy number
may differ between genotypes" stays as a statement of what was assumed, not of what was shown either way.

**TSOL16** (depth, five libraries): contig {4, 5}, continuous 4.2 [3.3-5.2]; + allele {4}, 3.9 [3.3-4.9]; CDS span {4, 5};
k-mers {4-6}, 4.8 [3.4-6.6]. Sentence: "about four copies" (never "tandem").
**TSO45-type**: L119 + O185 + O186 group depth {5-7}, 6.0 [4.6-7.8] copy-equivalents vs k-mers of the L119 CDS {4-6},
4.4 [3.1-6.1] (methods disagree: the depth group sum counts the two fragment contigs as extra copy-equivalents);
L011 depth {2, 3}, 2.3 [1.8-2.9] vs k-mers {1, 2}, 1.4 [1.0-2.0]; L014 depth {2}, 1.5 [1.2-2.0], k-mers {1, 2}, 1.5;
L047 {1}, 1.2 [1.0-1.6] (k-mers {1}). Continuous values of 1.4-1.6 for L011/L014 do not fit an integer number of
identical copies (partial copies or divergent paralogues).
**Controls**: Tso31 L012 {1}, 1.1 [1.0-1.4] (k-mers {1}, 1.0); TSOL18 flank depth {2}, 2.3 [1.8-2.9] (k-mers {2, 3}, 2.7).

**Sentences the data support**
* "TSOL18 lies in a 5,363-bp unit whose copies are joined head to tail: 4-5 complete units per haploid genome by the
  joint estimate from read depth and the Y69 read fraction across five libraries (4.3, 3.6-5.2); the mapping-free 25-mer
  estimate from the three Illumina libraries taken alone gives 5-7 (4-7 without the GC-biased GA IIx library)."
  (orchestrator ruling 10, with the method of each half named; first half = joint likelihood of depth + Y69 fraction over
  five libraries of three genotypes with a library term, supported set {4, 5}, 95 % profile-likelihood interval; second
  half = supported sets of the 25-mer joint estimates; key r2read_headline_tsol18_copy_number; the estimates:
  r2read_jl__TSOL18_unit_body__{depth_allele_fraction_five_libraries, depth_five_libraries, k_mers_three_Illumina_libraries,
  k_mers_two_Illumina_libraries_without_GA_IIx}__{continuous_N, supported_set})
* "The mapping-free k-mer measurement, available for three Illumina libraries, does not exclude six or seven complete
  units ({5-7}; {4-7} without the GA IIx library), and neither does the coding-sequence target with the uncorrected GA IIx
  ratio ({4-6})." - this must be stated with the headline (it is the main disagreement between measurements).
* "TSOL16: about four copies." "Copy number may differ between genotypes; the data neither show nor exclude a difference."
* Not supported: "N = 5", "the only integer that fits", "4-6" or "6.5 / 8.0" as range ends (GA IIx raw values appear only
  as that library beside its GC diagnostic), "{4} only".
**What cannot be decided**: 4 vs 5 (logL difference 1.0 in the primary variant, 0.4 the other way for depth alone); whether
the k-mer excess of the GA IIx and Peru mate-pair libraries (no GC correction) or the depth GC correction is closer to the
truth at this locus; N per genotype; copy number in Peru genotype 2 and Zambia; arm sizes (section 5).

## 5. Arm sizes (`r2_tsol18_arrangement_models.tsv` / `_fit.tsv`, see also r2_locus_headlines.md section 5)
Mate-pair SRR650708 same-strand pairs (reproduced by 42): body-body 67 (all FF, 0 RR; position-sum median 1,473),
body x partial end 85 (39 / 46 in 4611-5061 / 5062-5363), body x spacer-piece flank (9,204-10,860) 11, partial x spacer
flank 6, any unit mate x flank 5,365-8,000 0, partial x partial 0. Every split with a >= 1 and b >= 1 complete units per
arm predicts the same (body-body FF 0.50 copies = observed 0.50 [0.35-0.77]); M5 (one arm without a complete unit;
inverted partial end directly on the inverted flank) predicts ~64 body x proximal-flank pairs and ~3 body-body pairs:
excluded for every N and side. The reads say each arm holds >= ~1.5-2.4 kb of unit start next to its partial end, i.e.
a >= 1 and b >= 1; the split (1+3, 2+2, ...) is not determined. Body x partial-end pairs are 1.8x the M4 prediction
(0.64 [0.44-0.96] vs 0.35) - unexplained.

## 6. Differences from the referees' numbers, and why
* R1 (S1-02): 53/239, 22/79, 22/80, 8/34, 6/20, 0/15 (pileup reads, base quality >= 13). Ours (fragments, BQ >= 20):
  53/238, 22/78, 19/77, 8/30, 5/18, 0/13; without a BQ filter 53/240, 22/79, 22/81, 8/39, 6/20, 0/16. Peru pooled 44/159
  vs ours 41/155 (BQ 20) / 44/160 (no BQ). Differences: base-quality threshold (13 vs 20 vs none), reads vs fragments,
  supplementary records.
* R3 (S3-13): pooled 112/459 = 0.244; ours 111/459 = 0.242 without a BQ filter, 107/441 = 0.243 with BQ >= 20 (one read
  difference: BQ 13 / duplicate handling). R3's set {4, 5} with the between-library SD is reproduced
  in kind (our tau 0.34; body depth + allele: set {4, 5}); R3 used the whole 1-5363 unit, which the partial
  ends inflate, so its depth-only "4.9 (3.7-6.3)" corresponds to our CDS-span / k-mer variants rather than the body.
  R3's TSOL16 value (a single integer, not adopted): ours {4} or {4, 5} (k-mers {4-6}), "about four copies".
* R1/triage "the GA IIx library reads about 1.3x high in all collapsed sequence": our offset in collapsed 1-kb windows is
  1.09-1.13x (gene CDS 1.2x); the 1.3x refers to a different unit set (round-1 summary).
* R2 (S2-01): 0/158 + 0/13 egg "fragments" vs ours 0/122 + 0/12 fragments (0/144 + 0/12 before position-based duplicate
  removal): the egg BAMs carry read names with '/1' '/2', so counting read names counts mates separately (160 names,
  158 with BQ >= 20). Zambia 0/12 and Peru 2 0/13 (0/15-16 without BQ) are reproduced exactly.
* Triage (S2-01) "Peru MP 20/82": the round-1 rule of `published_variant_read_support.tsv` (33_summaries.py) also counts
  fragments seen only through a supplementary alignment (5 chimeric mate-pair fragments at 2240: 4 H69, 1 Y69); ours
  19/77 (canonical rule, `r2_variant_count_definition.tsv`; every difference in `r2_variant_count_reconciliation.tsv`).
* R2 "TSOL16B-type bases present in Peru genotype 2 (3/8); Zambia 0/3": reproduced.

## Erratum / cross-reference (2026-12-13, B-integration)
* Section 1, TSOL16A/B: "all 107 B-type fragments carry both; 0 mixed" is the count WITHOUT the base-quality filter
  (all DNA libraries incl. Peru genotype 2; one further fragment is 'other-alt'). Under this note's default filter
  (base quality >= 20) the count is **106 (103 in the five interpretable libraries), 0 mixed**
  (`r2_variant_haplotypes_all_material.tsv`; key `r2read_hap_tsol16_Btype_fragments_both_differences`).
* H69Y counts: this note gives FRAGMENTS at base quality >= 20 (53/238, 22/78, 19/77, 8/30, 5/18, 0/13, 0/12); the
  locus note (`r2_locus_headlines.md` section 3) gives READS at base quality >= 13 (53/239, 24/81, 21/83, 8/34, 6/20,
  0/15, 0/17). `r2_key_numbers.tsv` uses the fragment counts of this note (`r2read_var_H69Y__*`).
* Final integration (2026-12-13): section 1 now gives the canonical count of TSOL16B fragments with both coding
  differences (106; 103 in five libraries); the TSO45-3A/5A-type ranges of section 1 had mixed the duplicates-included
  values in at their lower ends (29 %, 20 %, 13 %) and now give the canonical values (31 %, 22-24 %, 14-17 %; four
  libraries 14-44 %); the "best-supported composition" (an integer number of units) is no longer stated (ruling 10).
  The ONE count of every site is defined in `r2_variant_count_definition.tsv` (fragments, base quality >= 20, MAPQ >= 0,
  duplicates excluded, supplementary records ignored); `r2_variant_count_reconciliation.tsv` lists every table that
  states another count, with its labelled rule and the explanation.
