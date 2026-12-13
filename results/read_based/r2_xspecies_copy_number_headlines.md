# Round 2, B2-copy-number: read-based copy number of the 18K / 16K / 45W / Tso31 types and family dosage in T. multiceps, T. saginata and T. asiatica; the TSA18 forms

Scripts, estimators, QC thresholds (fixed before the counts were seen) and column dictionaries:
`workflow/12_reads/README_r2_xspecies_copy_number.md`. Referee items S1-16, S2-06, S1-04, S1-17 (T. multiceps part).
No p-values, q-values or z-scores. "Copies" = copies per haploid genome of sequence identical to the target at the
25-mer level (k-mers) or depth relative to single-copy BUSCO genes (mapping); every value has the species' own
single-copy null beside it. Each read set is from the BioSample of the assembly; how many worms a BioSample contains is
not stated in the records.

## 0. QC and single-copy null spread, per run (`r2_xsp_kmer_qc.tsv`, `r2_xsp_depth_qc.tsv`)
| species | run (platform) | reads = manifest | k-mer baseline (var/mean) | per-gene null 2.5/5/50/95/97.5 % | random-window null 2.5/50/97.5 % | GC fold over family GC range | half-coverage excess | mapped baseline depth; null 2.5-97.5 % | het-like sites / kb (BUSCO CDS) | QC |
|---|---|---|---|---|---|---|---|---|---|---|
| T. multiceps | SRR3103080 (HiSeq 2500 2x250) | 53,134,868 reads, 13,283,717,000 bp: yes | 39 (4.1) | 0.67/0.72/1.03/1.28/1.36 | 0.74/1.08/1.39 | 0.91 | 0.040 | 44.9; 0.75-1.25 | 0.018 (9 of 493,999) | pass |
| T. saginata | SRR2890401 (GA II 2x80) | 85,276,940; 6,822,155,200: yes | 13 (2.1) | 0.85/0.85/1.08/1.31/1.39 | 0.92/1.15/1.43 | 0.95 | -0.013 | 20.8; 0.84-1.31 | 0.088 (19 of 215,611) | pass |
| T. saginata | SRR2890402 (GA II 2x80) | 86,207,198; 6,896,575,840: yes | 13 (2.2) | 0.77/0.85/1.00/1.31/1.39 | 0.88/1.15/1.46 | 0.85 | 0.024 | 20.8; 0.80-1.28 | 0.075 (15 of 201,292) | pass |
| T. asiatica | SRR2890209 (HiSeq 2000 2x101) | 54,287,208; 5,483,008,008: yes | 13 (1.6) | 0.69/0.77/0.92/1.23/1.31 | 0.69/0.92/1.54 | 1.37 | 0.021 | 18.4; 0.77-1.30 | 0.31 (59 of 189,094) | pass |
| T. asiatica | SRR2890205 (HiSeq 2000 2x101) | 57,329,754; 5,790,305,154: yes | 13 (1.6) | 0.77/0.77/1.00/1.23/1.31 | 0.69/0.92/1.69 | 1.34 | -0.017 | 19.2; 0.78-1.25 | 0.31 (65 of 211,911) | pass |

* All five runs pass Q1-Q4; none was dropped. The fraction of zero-count baseline k-mers is <= 0.05 % in every run.
* GC: the GA II libraries of T. saginata show no strong GC slope here (fold change 0.85-0.95 over the family GC range,
  log2 slope -0.09 / -0.30 per 0.1 GC). The T. asiatica HiSeq libraries have the strongest slope (+0.43 / +0.46 log2
  per 0.1 GC; fold 1.34-1.37, inside the fixed 0.67-1.5 limit); GC-corrected estimates are in the loci table
  (`estimate_gc_corrected`) and do not change any call made below (18K/16K differ by <= 10 %).
* Heterozygosity: none of the runs has a half-coverage peak in the integer k-mer spectrum; the mapped BUSCO CDS carry
  0.02-0.09 (T. multiceps, T. saginata) and 0.31 (T. asiatica) heterozygous-like sites per kb (minor base >= 3 reads and
  >= 20 %). These samples are close to homozygous; a minor-fraction variant at the 18K locus at a much higher density than
  this is a copy (or pool) signal, not ordinary heterozygosity.
* The baselines correspond to roughly half the nominal coverage in T. saginata and T. asiatica (k-mer baseline 13,
  mapped 18-21x per run versus ~32-40x nominal; GA II reads carry N tails). Ratios are internal to each run and unaffected.

## 1. T. multiceps (positive control; one HiSeq run)
**18K unit, k-mers** (`r2_xsp_named_type_copy_number.tsv`, `r2_xsp_18K_unit_kmer_profile.tsv`, loci table):
* All unit-like copies (median over the 5,342 25-mers of reference unit A1-2): **8.8 copies per haploid genome
  (interval from the per-gene null 6.5-13.2)**; the assembly holds a median of 12 copies of the same 25-mers (read copies
  per assembled copy 0.76; null 0.67-1.36).
* Unit positions 173-1253 (carried only by array units in the assembly, 9 copies): **7.6 (5.6-11.4)**. Positions 1-172
  (complete array units only; assembly 8): 4.7-4.9 per 100-bp bin. Along the unit the 100-bp bins range 4.7-13.2 copies
  (assembly 8-14); read copies per assembled copy are 0.56-0.99 in every bin (no bin above the assembly).
**18K, mapping** (baited reads, bwa-mem2 to the whole assembly; `r2_xsp_named_type_depth.tsv`, MAPQ >= 0):
* All unit-like copies **10.1 unit-equivalents (8.1-13.6)**, assembly 12.8; both arms **7.4 (5.9-9.9)**, assembly 9.69.
* Arm 1 vs arm 2: 3.9 vs 3.4 unit-equivalents; per copy A1-1..A1-5 0.73-0.83, A2-1..A2-5 0.65-0.81. The units of the
  two arms are identical, so bwa-mem2 places their reads at random between the arms (MAPQ 0; at MAPQ >= 20 every unit is
  0.00-0.03). **Illumina depth cannot show arm 2 at about half the depth of arm 1**; the arm-specific test is sequence:
  * J_arm1-specific 25-mers (1,034 unique in the assembly): median **0** reads; J_arm2-specific (1,711): ratio 1.03.
    Mapping: J_arm1 0.44 / 0.04, J_arm2 0.87 / 0.61 (MAPQ >= 0 / >= 20).
  * At the 59 SNV arm-difference sites (`r2_tmul_illumina_arm_differences.tsv`) **57 have zero fragments at the arm-1
    position**; the arm-2 positions have a median of 34 fragments carrying the arm-2 allele.
  * X5 (tig00000413_pilon)-specific 25-mers (258): median 0 reads.
  The Illumina reads therefore agree with the long reads that only the arm-2 J sequence exists (an assembly duplication of
  the array and J), independently of any copy-number estimate.
* **Verdict on the positive control.** The method detects the multi-copy unit (8.8 / 10.1 against a single-copy null
  that ends at 1.36 / 1.25). Its point estimates fall between the long-read values (7.8 all unit-like, 6.7-10.9; 5.6-5.8
  array units, 4.2-9.4) and the assembly (12.8; 9.69): k-mers 8.8 and 7.6, mapping 10.1 and 7.4. The intervals
  (+-35 % from the per-gene null) include both the long-read point estimates and, for all unit-like copies, the assembly
  count. **Illumina copy number alone does not decide between ~6-8 and ~10-13**; it returns ~7-10, below the assembly in
  every 100-bp bin; the decision comes from the arm-specific sequences above.
* Disagreement with the PacBio analysis: the spacer between J_arm1 and gap 1 (19 kb) is single-copy in Illumina k-mers
  (ratio 1.21 over 3,464 unique 25-mers; mapping 1.15 at MAPQ >= 0, 0.49 at MAPQ >= 20), whereas PacBio gave 0.50 at
  MAPQ >= 0 and >= 1. Not resolved here.
* 18K genes (12 assembled loci, each 0.79 per assembled copy by k-mers over the locus span; mapping CDS 0.80-1.12 at
  MAPQ >= 0 for the 11 LG5 loci and 0.29 for L423 on tig00000413_pilon (= X5), 0 at MAPQ >= 20): 9.5 gene-equivalents (identical-copy single-copy range 8.0-16.3); CDS-only k-mers 0.95 per assembled copy
  = 11.4 (the CDS region of the unit sits at 10.4-11.7 copies in the profile). The per-locus value is the SPAN value 0.79
  (canonical; key r2read_xsp_tmul_18K_per_locus_span); 0.95 is the CDS-only quantity (key
  r2read_xsp_tmul_18K_per_locus_CDS_only), not a second per-locus estimate; 11 of the 12 loci share all their 25-mers, so
  neither is twelve independent confirmations (r2_xsp_per_locus_feature_comparison.tsv).
**16K**: 5 assembled loci (LG6), each 1.29-1.34 per assembled copy, all inside the per-gene null (0.67-1.36); sum 6.6
  (single-copy range 4.2-5.8 for independent loci, 3.4-6.8 for identical copies); mapping spans 1.08-1.62 (MAPQ >= 0).
  Supported: "the five assembled 16K loci are each at or slightly above single-copy dosage (1.3 per assembled copy)".
**45W_d2**: 14 assembled loci (LG1 cluster), 0.88-1.31 per assembled copy, none outside the null; sum 14.6 (single-copy
  12.8-15.3). **Tso31_d1** (L009, 575 bp) 1.49 (above the null 1.36; mapping 1.45-1.50), **Tso31_d2** (L008) 1.26 (within).
**Family dosage** (`r2_xsp_family_dosage.tsv`): OAF 234 loci, **1.12 x the assembled sequence (null 0.97-1.04)**;
  oncA-like 179 loci, **1.21 (0.96-1.05)**; no scaffold-end loci (chromosome-level assembly). Loci called multi-copy
  (above the null) / fewer copies than assembled: OAF 44 / 27 of 234; oncA-like 24 / 17 of 179 (one run: "every usable
  run" = this run). 27 OAF loci below the null are mostly tandem copies assembled 3-8 times with 0.33-0.66 read copies
  per assembled copy (e.g. L174-L178, L090-L097): assembly over-expansion of the kind seen at the 18K array.
**Within-sample variants** (`r2_xsp_18K_within_sample_variants.tsv`): pooling arm-1 units A1-2..A1-5 (5,366 positions,
  median 101 fragments), one position (unit 5,024, G 36 of 118 fragments, 0.31) has a minor base >= 5 %: the ~6-9
  unit-like copies are near-identical.
**Controls**: mitochondrion 158 copies (k-mers); rDNA hits 19-30 copies (k-mers; assembly holds 80-90 copies of the same
  25-mers).

## 2. T. saginata (two GA II runs; both usable)
**18K**: unit (Scaffold00136:182593-188055) **6.0 (4.3-7.1) and 5.4 (3.9-7.0)** copies per haploid genome by k-mers in
  SRR2890401 / SRR2890402 (assembly: 1 copy; the partial second unit 188097-189131 at 3.6 / 3.3 per assembled copy). 18K
  gene locus L115 (k-mers) 5.8 / 5.3. Mapping: CDS **5.3 (4.1-6.3) / 5.0 (3.9-6.3)**, pooled 5.1 (4.1-6.2); unit-equivalents
  5.5 / 5.1, pooled 5.3 (4.2-6.4). Above the null in both runs by both methods: multi-copy. The profile is flat along
  the unit (100-bp bins 2.4-9.3, median ~5.5).
**16K** (L237, assembly 1 locus): k-mers span 7.3 / 6.8, CDS 6.4 / 5.7; mapping CDS 5.9 (4.5-7.0) / 5.5 (4.3-6.8), span
  6.4 / 6.1: multi-copy in both runs by both methods.
**45W_d2**: 15 assembled loci, 0.92-1.46 per assembled copy; 2 loci above the null in SRR2890401, 0 in SRR2890402: none
  called multi-copy (rule: every usable run). Sum 18.5 / 17.1 (independent single-copy 14.9-17.3 / 14.4-16.9). No 45W_d1
  locus in the assembly. **Tso31_d1** (2 loci) 1.15-1.31, **Tso31_d2** (1) 1.15: within the null, single-copy.
**Family dosage**: OAF 167 loci **1.67 / 1.58 x the assembled sequence (null 1.03-1.11 / 1.00-1.08)**; without the 22 loci
  at scaffold ends 1.65 / 1.56. oncA-like 138 loci 1.67 / 1.55 (without ends 1.68 / 1.56). Loci multi-copy in both runs:
  OAF 52, oncA-like 43; fewer than assembled in both: 9 and 10; discordant between runs: 17 and 13.
**TSA18 forms (S1-04 / S2-06)** - see section 4.
**Within-sample variants at the 18K unit**: 18 positions (SRR2890401) / 16 (SRR2890402) of ~5,450 with a minor base
  >= 5 % and >= 3 fragments (median 82-90 fragments per position), fractions 0.07-0.49, the same positions in both runs
  (e.g. 183,121 C/T 0.42 / 0.47; 187,433 A/C 0.45 / 0.48; 186,473 G/A 0.20 / 0.18; 182,799 A/G 0.14 / 0.14): 3.3 variant
  positions per kb against 0.08 heterozygous-like sites per kb genome-wide. With ~5-6 unit copies these fractions are
  copy fractions (about 1, 2 or 3 of 5-6 copies), i.e. paralogous sequence variants among the 18K copies of this sample.

## 3. T. asiatica (two HiSeq runs; both usable)
**18K**: the complete unit (Scaffold01640:1058-6274) **14.1 (10.8-20.3) and 14.6 (11.2-19.0)** copies per haploid genome
  by k-mers (assembly: a median of 3 copies of the same 25-mers, on 4 scaffolds, mostly at scaffold ends). The two 18K
  gene loci (L195, L294) 6.7-6.9 per assembled copy each (sum 13.5 / 13.7). Mapping: unit-equivalents **15.8 (12.2-20.4) /
  15.5 (12.4-19.8)**, pooled 15.7 (12.6-19.8); CDS L195 7.3 / 7.5, L294 9.4 / 8.7. Multi-copy in both runs by both methods.
  The profile varies along the unit (100-bp bins 4.8-31.5).
**16K** (L169, 1 assembled locus): k-mers **11.0 / 11.2**, mapping CDS **10.6 (8.2-13.7) / 10.6 (8.5-13.6)**: multi-copy.
**45W**: 45W_d1 5 loci, 1.41-2.04 per locus, all 5 above the null in both runs (sum 8.4 / 8.8 vs single-copy 4.2-5.5 /
  4.5-5.8); 45W_d2 13 loci, 1.12-3.38, 9 / 8 above the null (sum 22.7 / 22.7 vs 11.6-14.1 / 12.1-15.0).
**Tso31**: Tso31_d1 6 loci 0.44-0.78 per assembled copy (3 / 4 below the null), sum 4.0 / 4.2; Tso31_d2 3 loci 0.44-0.77
  (1 / 3 below), sum 1.9: fewer copies than assembled, i.e. duplicated Tso31 contigs in the assembly (L285, L321, L322
  share coordinates 164-1779 on three small scaffolds).
**Family dosage**: OAF 187 loci **2.10 / 2.19 x the assembled sequence (null 0.94-1.01 / 0.97-1.05)**; without the 51
  scaffold-end loci 2.03 / 2.12. oncA-like 105 loci 1.28 / 1.34 (without ends 1.27 / 1.33). Loci multi-copy in both runs:
  OAF 71, oncA-like 32; fewer than assembled in both: 21 and 11; discordant: 17 and 14.
**Within-sample variants at the 18K loci**: complete unit 68 variant positions in both runs of 5,212-5,214 (13 per kb;
  fractions 0.05-0.49, median 0.25-0.27; median 111-116 fragments per position), against 0.31 heterozygous-like sites per
  kb genome-wide: the ~14-16 unit copies differ among themselves.
**rDNA control**: 155-165 copies (all 25-mers; estimator 170-189).

## 4. T. saginata TSA18: do the two published forms co-occur in one read set? (`r2_tsa18_genbank_records.tsv`, `r2_tsag_tsa18_diagnostic_sites.tsv`, `r2_tsag_tsa18_read_support.tsv`)
* Records (what each says): X98577.1 (mRNA, 5'-partial CDS, "T.saginata mRNA for TSA-18 protein", Lightowlers et al.
  1996, host man; no isolate or country); X95983.2 (mRNA, "HP6 monoclonal antibody", Benitez 1996 / Bonay 2002); AJ319900.1
  (genomic DNA, hp6 gene exons 1-3, Spain, Bonay 2002); HQ318711.1 (genomic DNA, isolate 8, Taiwan, Gonzalez et al. 2011).
  HQ318712.1 is T. asiatica (isolate 1, Taiwan) and HQ318713.1 T. solium (isolate 65, Venezuela), not T. saginata forms.
  X98577.1 was not on disk and was fetched once with plain curl.
* Which is which, from the sequences: X98577, X95983 and AJ319900 encode identical proteins (form A, the TSA18/HP6 form);
  HQ318711 differs from them at 21 of 127 aligned residues (form B) = the 21 amino-acid differences of Gonzalez et al.
  2011. Which form that paper called genotype 1 or 2 is not stated in the records. The T. asiatica record is 6 residues
  from form A and 23 from form B.
* Diagnostic sites: AJ319900 (form A) and HQ318711 (form B) aligned to the assembly 18K locus differ at **56 SNVs (33 in
  the CDS) and no indel**; the T. saginata assembly (Chinese isolate) carries the form-A base at 55 and a third base at 1.
* Reads, fragments counted once, base quality >= 20 (MAPQ >= 0; identical at MAPQ >= 20):
  | run | form-A fragment-sites | form-B fragment-sites | form-B fraction (95 % exact) | form B outside site D008 | fragments over >= 2 sites: all A / all B / mixed |
  |---|---|---|---|---|---|
  | SRR2890401 | 5,076 | 41 | 0.008 (0.006-0.011) | 2 (D025, D054; 1 fragment each) | 865 / 0 / 41 |
  | SRR2890402 | 4,664 | 37 | 0.008 (0.006-0.011) | 1 (D039) | 815 / 0 / 37 |
  At 54 of the 55 informative SNV sites form B is carried by 0-1 fragments of 64-127. The exception, D008 (intron,
  Scaffold00136:185,176 C/T), carries the form-B base in 39 of 97 and 36 of 95 fragments (0.40 / 0.38) in both runs; every
  fragment that carries it carries form-A bases at the other sites (the 'mixed' fragments), so it is a paralogous variant
  among the form-A copies that happens to match form B, not form B.
* Mapping-free: the 245 form-A-specific 25-mers are at **5.7 (4.1-6.7) / 5.1 (3.7-6.6)** copies per haploid genome (all
  245 in the assembly); the 701 form-B-specific 25-mers have a median of **0** reads (5 / 12 of them seen at all) in
  either run. Shared 25-mers 6.0 / 5.2.
* **Result under the rule written beforehand: only one form (form A) is present in this isolate; all ~5 copies of the
  18K unit carry form A at the 55 informative diagnostic sites. "One form only in this isolate: consistent with allelic or
  isolate-specific forms; the question stays open."** The reads do not show the two published genotypes as copies within
  one sample. They do show that the 18K gene is multi-copy in T. saginata (~5 copies) and that the copies differ among
  themselves at 16-18 positions of the unit at copy-like fractions, none of which is a form-B position except D008.
  Caveats: one BioSample (Chinese isolate; number of worms not stated); a form-B copy too diverged to map or to share
  25-mers would be missed by both methods, but form B differs from form A at only 56 of ~1,400 bp and its 25-mers would be
  found. Heterozygosity is low (0.08 sites / kb), so a heterozygous form-B allele would have given ~50 % form-B fragments at
  every site; it is absent.
* T. asiatica: form-A-specific 25-mers 12.6 / 11.2 copies (143 of 245 are in the T. asiatica assembly); form-B-specific
  0 / 0.

## 5. Statements the data support
* "Multi-copy 18K genes are not peculiar to T. solium": T. solium 4-5 complete units by the joint estimate from read
  depth and the Y69 read fraction across five libraries (4.3, 3.6-5.2; the mapping-free 25-mer estimate from the three
  Illumina libraries taken alone gives 5-7, 4-7 without the GC-biased GA IIx library)
  (reference); T. saginata 5.4-6.0
  unit copies by k-mers and 5.0-5.5 by mapping in each of two libraries (assembly: 1); T. asiatica 14.1-14.6 by k-mers and
  15.5-15.8 by mapping (assembly: 1 complete unit + fragments); T. multiceps 8.8 (k-mers) / 10.1 (mapping) unit-like copies,
  7.4-7.6 array units, against 12.8 / 9.69 in the assembly and 7.8 / 5.6-5.8 in the long reads (superseded for the
  array by the reconciliation of 20:54: about 5-8 array units, long-read depth 5.3-6.0, short-read 25-mers 5.8-7.8;
  positive control accepted as passed with a caveat, orchestrator ruling 11: `r2_xspecies_reconcile_thyd_headlines.md`
  section 1). Null ranges as above.
* 16K is multi-copy in T. saginata (5.5-7.3) and T. asiatica (10.6-11.2), but not beyond 1.3 per assembled copy in
  T. multiceps, whose assembly holds 5 loci.
* Cross-species family dosage relative to the assemblies: T. multiceps 1.12 (OAF) / 1.21 (oncA-like); T. saginata
  1.58-1.67 / 1.55-1.67; T. asiatica 2.10-2.19 / 1.28-1.34; T. solium 3.1-3.7 / 3.9-6.2 (`family_dosage.tsv`, final loci all_OAF_88 /
  oncA_like_38, mapping-based, three Illumina libraries). This is "sequence dosage relative to the assembly", not a gene number; the assembled locus counts of
  T. saginata and T. asiatica understate the family's sequence by about 1.6x and 2.1x, that of T. multiceps by about 1.1x.
* TSA18: "In the reads of the sequenced T. saginata isolate all ~5 copies of the 18K gene carry the TSA18/HP6 form (form A);
  the second published form (HQ318711) is not detected (0 of ~4,700-5,100 fragment-sites outside one shared intron variant;
  form-B 25-mers at 0 copies). Whether the two published forms are alleles, isolate-specific copies or copies absent from
  this isolate remains open." Not supported: "the two published TSA18 genotypes co-occur within one worm".

## 6. What failed, was substituted or stays open
* No run failed QC. T. hydatigena (SRR13396652) was not analysed (not this task). E. multilocularis was dropped by the
  triage.
* Mitochondrial genomes are absent from the T. saginata and T. asiatica assemblies (no NC_004022.1 hit >= 2 kb); the mito
  control exists for T. multiceps only. rDNA controls are partial rDNA hits and vary (T. saginata: one hit at 20-24 copies,
  one at 0.9 copies, i.e. not rDNA-like in copy number).
* The positive control does not discriminate ~6-8 from ~10-13 copies by copy number alone (section 1); the per-gene null
  of +-30-35 % limits every single-run copy number. Ranges, not integers, are reported.
* Illumina cannot measure arm-2 depth separately (identical units); the arm question is answered by the J-specific
  sequences.
* The T. multiceps spacer (single copy in Illumina, 0.50 in PacBio) is unresolved.
* Copies diverged by more than a few per cent from the assembled sequences are invisible to both methods (baiting and
  25-mers); the T. asiatica profile range (4.8-31.5 copies per bin) suggests heterogeneous copies.
* The T. saginata read sets are of one BioSample; the TSA18 result is about this isolate only.

## Erratum / cross-reference (2026-12-13, B-integration)
* Section 5, "T. solium 2.9-3.3 / 2.7-3.8 (`family_dosage.tsv`, mapping-based, Illumina libraries)": these are the
  round-0 locus-list values (71 OAF / 18 oncA-like genes) that `72_xsp_kmer_copy_number.tsol_reference` still read
  from the old group keys. On the frozen final loci (88 OAF / 38 oncA-like; `family_dosage.tsv` groups `all_OAF_88` /
  `oncA_like_38`, repeat set 'all loci', three Illumina libraries) the T. solium sequence dosage is **3.1-3.7 (OAF)
  and 3.9-6.2 (oncA-like)** (r2_key_numbers.tsv `r2read_dosage__all_OAF_88__all_loci__illumina`,
  `r2read_dosage__oncA_like_38__all_loci__illumina`; five libraries 2.8-3.7 / 3.3-6.2). 72 was repointed and the column
  `tsol_reference_dosage` of `r2_xsp_family_dosage.tsv` (and its copy in `r2_family_dosage_kmer_all_species.tsv`)
  regenerated; nothing else in either file changed. The conclusion of section 5 (every species above its assembly;
  T. solium highest) is unchanged.
* Section 3, "rDNA control: 155-189 copies (k-mers)" mixes two columns of `r2_xsp_kmer_copy_number_loci.tsv`: all
  25-mers (`copies_all_kmers`) 155-165, estimate 170-189. Section 1 (T. multiceps 19-30) uses `copies_all_kmers`.
* Every number of this note is also in `r2_key_numbers.tsv` (keys `r2read_xsp_*`, `r2read_tsa18_*`); checks in
  `r2_consistency_report.tsv`.
