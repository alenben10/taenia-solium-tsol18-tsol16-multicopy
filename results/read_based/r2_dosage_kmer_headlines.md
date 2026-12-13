# Round 2, B1-dosage: family dosage on the final loci, p-values out, mapping-free copy number, k-mer spectra, composition of the collapsed sequence

Referee points S1-18, S3-14, S1-03 (a, b, c), S3-20, S1-07. Scripts, commands, estimators, thresholds, seeds and column
dictionaries: `workflow/12_reads/README_r2_dosage_kmer.md`. Membership: frozen `freeze1` through
`workflow/lib/family_membership.py` (checksums verified; identical to `results/antigen_family/locus_membership_r1.tsv`):
88 OAF loci, 38 oncA-like loci (T. solium WBPS). Library sets are named beside every range: "five" = the five
interpretable libraries (SRR524725 GA IIx, SRR522869 454 Ti, SRR522868 454 GS20, SRR646564 Peru HiSeq PE, SRR650708
Peru HiSeq mate-pair); "Illumina" = SRR524725, SRR646564, SRR650708. SRR644531 is listed in the tables, never in a
range. Min-max over libraries is a description of the libraries (two isolates, three genotypes), not an interval.
No p-, q- or z-values. "Sequence dosage" = read-implied sequence relative to the assembled sequence; never a gene number.

## 1. Family dosage on the final loci (S1-18; `family_dosage.tsv`, `r2_family_dosage_classes.tsv`)
Estimator unchanged from round 1 (all-alignment depth over the union of the members' CDS / baseline x GC-expected
length, calibrated by matched single-copy BUSCO CDS draws). Per library: GA IIx / 454 Ti / 454 GS20 / Peru PE / Peru MP.

| class (loci) | all loci | without CDS repeat_frac >= 0.5 | without any repeat-annotated base |
|---|---|---|---|
| all OAF (88) | 3.70 / 3.05 / 2.78 / 3.09 / 3.38; five 2.8-3.7, Illumina 3.1-3.7 | (63) five 2.7-3.6, Illumina 2.9-3.6 | (28) five 2.4-3.3, Illumina 2.8-3.3 |
| OAF_only architecture (81) | five 2.7-3.5, Illumina 3.0-3.5 | (57) five 2.51-3.30, Illumina 2.75-3.30 | (28) five 2.40-3.25, Illumina 2.83-3.25 |
| mixed architecture (7: 6 OAF_plus_generic_FnIII + 1 OAF_only_plus_unassigned) | 4.84 / 3.44 / 3.30 / 3.50 / 4.14; five 3.3-4.8, Illumina 3.5-4.8 | (6) five 3.65-5.40, Illumina 3.87-5.40 | (0) - |
| OAF_plus_generic_FnIII (6) | five 3.65-5.37, Illumina 3.89-5.37 | (6) same | (0) - |
| loci inside the 3 OAF + oncA-like (mixed) genes (5: 2 OAF, 3 oncA-like) | five 1.2-1.6, Illumina 1.3-1.6 | (2) five 1.30-1.95 | (1) five 2.0-2.6 |
| oncA-like (38) | 6.16 / 3.31 / 3.53 / 3.95 / 5.18; five 3.3-6.2, Illumina 4.0-6.2 | (18) five 2.7-4.3, Illumina 2.9-4.3 | (6) five 3.0-5.2, Illumina 3.7-5.2 |
| comparison: genes of orthogroups >= 10 T. solium members, family excluded (1,131) | 2.62 / 2.11 / 1.96 / 2.40 / 2.69; five 2.0-2.7, Illumina 2.4-2.7 | (612) five 1.63-2.25 | (440) five 1.7-2.3 |
| comparison: all WBPS genes, family excluded (12,299) | five 1.12-1.25, Illumina 1.21-1.25 | (11,308) five 1.07-1.15 | (8,149) five 1.07-1.15 |

* Wording: the sequence dosage of the OAF family (88 final loci) is about 3 times the assembled value (2.8-3.7 in the
  five libraries, 3.1-3.7 in the three Illumina libraries); about 2.4-3.3 times (five) without every repeat-annotated
  locus. The oncA-like group: about 3.3-6.2 times (five; 2.7-4.3 without loci whose CDS is >= 50 % repeat). Genes of large orthogroups (the
  family-size-matched comparison): about 2-2.7 times; genes in general: about 1.1-1.25 times.
* Round 1 on the round-0 list (71 loci): 2.60-3.34 (five), 2.89-3.34 (Illumina); the 66 loci shared with round 0 give
  2.53-3.30 (five) now, the 22 round-1 additions 3.43-4.66 (five; 1.05-1.42 for the 6 of them without any repeat base).
* Examples of the family-wide excess, multi-mapping group sums (union-CDS dosage, five libraries): r2mmg90_11 (2 OAF
  loci) 13.2-19.8; r2mmg90_05 (3 oncA-like loci) 9.3-22.0; r2mmg90_04 (4 OAF) 7.0-8.8; TSOL18 (L050) and TSOL16 (L079)
  in section 3.
* Not every class is above the large-orthogroup genes per library: OAF dosage minus large-orthogroup dosage is positive
  in all five libraries (0.7-1.1), oncA-like in all five (1.2-3.5), but the 5 loci in mixed genes sit at 1.2-1.6.

## 2. Loci with a tier and loci without one (`r2_family_loci_depth_summary.tsv`, CDS unions)
* Every one of the 126 loci has a per-library tier (`tier_<RUN>`, six libraries) or "not assessable: <reason>".
* OAF (88): 57 assessable: 25 >= 1.5x in all five; 3 >= 1.5x in all three Illumina only; 10 single copy (inside the
  matched null) in all five; 7 discordant between libraries; 12 intermediate. 31 not assessable individually, all
  because they are members of a multi-mapping group (only the group sum is identifiable; the group's dosage is given in
  each library's reason and in `group_tier`); 2 of them (L018, L020; group r2mmg90_08) also have mappability < 0.10,
  1 (O185; r2mmg90_13) also has mappability < 0.10 and > 50 % of its 168 bp within 100 bp of a contig end. No locus was
  excluded for CDS < 100 bp or a matched null < 20 units.
* oncA-like (38): 29 assessable: 10 >= 1.5x in all five; 1 in all Illumina only; 7 single copy in all five; 5
  discordant; 6 intermediate. 9 not assessable (all multi-mapping groups).
* 14 multi-mapping groups (40 loci; 10 groups >= 1.5x in all five libraries, r2mmg90_03 in all Illumina, r2mmg90_08 /
  _10 / _14 not >= 1.5x everywhere).
* The 66 loci shared with round 1 reproduce their round-1 GC-corrected ratios: maximum |difference| 5e-5 in every
  library (and for the five-library median against `copy_number_cross_library.tsv`), i.e. the 4-decimal rounding.
  55 run twice from scratch: all 11 outputs md5-identical.

## 3. Fraction of loci at >= 1.5x single-copy depth (`r2_family_dosage_classes.tsv`; no p-values)
Per library GA IIx / 454 Ti / 454 GS20 / Peru PE / Peru MP; "in all" = >= 1.5x in every library of the set.

| class | per library | in all three Illumina | in all five |
|---|---|---|---|
| OAF (88) | 67 / 49 / 50 / 53 / 59 % | 53 % | 45 % |
| OAF assessable individually (57) | 65 / 47 / 47 / 49 / 53 % | 49 % | 44 % |
| oncA-like (38) | 61 / 45 / 47 / 50 / 53 % | 47 % | 45 % |
| genes of orthogroups >= 10, family excluded (1,131) | 46 / 37 / 41 / 41 / 46 % | 39 % | 34 % |
| all WBPS genes, family excluded (12,299) | 13 / 11 / 11 / 11 / 12 % | 10.5 % | 8.9 % |

* Ratio of proportions OAF / large-orthogroup genes: 1.45, 1.30, 1.21, 1.30, 1.30 per library; 1.36 in all three
  Illumina (cluster bootstrap 2.5-97.5 %: 1.06-1.67), 1.33 in all five (0.99-1.69). Risk difference 0.14 (0.02-0.25)
  in all three Illumina. OAF / all genes: 4.4-5.0 per library, 5.1 (4.0-6.2) Illumina.
* oncA-like / large-orthogroup genes: 1.14-1.31 per library, 1.21 (0.69-1.70) Illumina - not distinguishable from the
  large-orthogroup genes by this measure.
* Bootstrap: 2000 draws over clusters (OAF: 57 clusters = contigs joined by multi-mapping groups; oncA-like 25; genes
  by contig), the two proportions bootstrapped independently. Including the 57 family genes in the comparison classes
  changes them by <= 0.3 percentage points.

## 4. Mapping-free copy number by 25-mers (S1-03 a; `r2_kmer_copy_number_loci.tsv`, `r2_kmer_vs_depth_summary.tsv`)
* Estimator of `72_xsp_kmer_copy_number.py` (identical code; columns identical to `r2_xsp_kmer_copy_number_loci.tsv`).
  Baselines (median read count of assembly-unique BUSCO odb10 CDS 25-mers): SRR646564 16, SRR650708 11, SRR524725 22;
  per-gene null 2.5-97.5 %: 0.75-1.38, 0.73-1.36, 0.68-1.45. SRR524725 fails 72's Q4 (GC fold change 1.60 > 1.5) and is
  not used for species calls; its values are reported. 454 reads are not counted (homopolymer indels break 25-mers).
* Anchors reproduced (Peru PE SRR646564): TSOL18 unit body 4.44 (depth 4.30), TSOL16 contig 4.25 (depth 4.10), Tso31
  L012 CDS 1.00 (depth 1.04). Peru MP: 5.82 / 5.00 / 1.27; GA IIx: 7.09 / 5.41 / 1.05.
  TSO45-type loci (CDS, Peru PE / MP / GA IIx): L011 1.25 / 1.55 / 1.59; L014 1.38 / 1.27 / 1.82; L047 1.19 / 1.00 /
  1.91; L119 3.63 / 4.36 / 4.50; O185 1.84 / 2.36 / 2.61 and O186 span 2.10 / 2.76 / 2.94 (read copies per assembled
  copy: no assembly-unique 25-mers). Tso31-like L013: 0 in both Peru libraries (depth 0.17-0.20), 1.64 in GA IIx -
  absent from the Peru genotype by both methods.
* Concordance, all final family loci (CDS; per library SRR524725 / SRR646564 / SRR650708): median k-mer / depth 0.97 /
  1.02 / 0.98 (IQR 0.89-1.04 / 0.97-1.07 / 0.91-1.06); Spearman rho 0.92 / 0.90 / 0.96 (effect size); discordant 7 / 13
  / 7 of 123-124 loci (5.6 / 10.6 / 5.7 %); outside multi-mapping groups 3 / 3 / 1 of 84-85 (1-4 %).
* Discordant rule: |log2(k-mer / depth)| > sqrt(h_k^2 + h_d^2), h = log2 half-width of each method's 95 % single-copy
  null. Discordant loci are multi-mapping-group members (k-mers count every copy, depth shares reads), loci mostly
  multi-copy in the assembly, repeat-annotated loci and scaffold-end loci: O188 (k 8.4 / d 31.0 in Peru PE; scaffold
  end; depth higher in every library), O182, L115, L150, L152, O156, L099, L100, L108, L118, L127, L011, L028, O185.
  14 of the 126 loci are discordant in at least one Illumina library (10 OAF, 4 oncA-like).
* Family dosage by k-mers (72's definition: merged SPANS, length-weighted; `r2_family_dosage_kmer_all_species.tsv`):
  OAF 3.59 (Peru PE), 3.82 (Peru MP), 4.04 (GA IIx, fails Q4); without loci within 2 kb of a scaffold end 1.94 / 2.10
  / 2.35 (33 loci); oncA-like 3.39 / 4.22 / 5.14 (without scaffold-end loci 2.67 / 3.27 / 4.06). Beside: T. multiceps
  OAF 1.12, T. saginata 1.58-1.67, T. asiatica 2.10-2.19 (same estimator, rows of `r2_xsp_family_dosage.tsv`).
  This span-based k-mer dosage and the CDS-union depth dosage of section 1 are different quantities; both are above 1.

## 5. Whole-read 21-mer spectra and genome size (S1-03 b, c; S3-20)
Tables: `r2_kmer_spectrum_histo.tsv`, `r2_kmer_spectrum_summary.tsv`, `r2_genomescope_fits.tsv`,
`r2_read_vs_assembly_spectrum.tsv`; GenomeScope folders `data/reads/r2_kmer/genomescope/<RUN>_p{1,2}/`. Canonical
21-mers, Bloom pre-pass (bin 1 not used). Error trough = first local minimum of the 3-point-smoothed histogram;
peak lambda = its highest bin above the trough (definitions fixed before the first spectrum; header of
`58_kmer_spectra_summary.py`). G = k-mer mass >= trough / lambda, without the mito / rDNA / PhiX 21-mers.

| | SRR646564 Peru HiSeq PE, FULL run | SRR524725 Mexico GA IIx, all trimmed reads | SRR650708 Peru HiSeq mate-pair, 30 M-pair trimmed subsample |
|---|---|---|---|
| reads streamed | 257,839,758 (= 2 x 128,919,879 spots, both passes; raw, from the .sra) | 125,124,254 | 55,795,788 |
| error trough / peak lambda | 33 / 81 | 5 / 20 | 4 / 11 (error tail and peak overlap: h(trough) = 0.44 x h(peak)) |
| expected lambda (BUSCO 25-mer / depth baseline) | 78.4 / 83.1 | 23.8 / 24.7 | 11.7 / 12.5 |
| other local maxima; half-coverage peak | 167 (= 2 lambda); none, h(lambda/2) / h(lambda) = 0.02 | none; none (0.33) | none; none (0.51, shoulder of the error tail) |
| G, lambda = mode (mean of the 1x peak) | 245.3 (244.0) Mb | 313.4 (311.8) Mb | 308.5 (306.9) Mb |
| G, lambda = BUSCO 25-mer value | 253.4 Mb | 263.1 Mb | 291.3 Mb |
| G without k-mers > 100 lambda (mode; BUSCO lambda) | 222.6; 229.9 Mb | 270.6; 227.2 Mb | 254.2; 240.0 Mb |
| G with every k-mer (mode) | 252.5 Mb | 320.4 Mb | 326.3 Mb |
| mito / rDNA / PhiX mass (Mb-equivalents) | 2.2 / 1.7 / 3.3 | 1.8 / 5.2 / 0 | 0.5 / 4.5 / 12.8 |
| pig reads: share, coverage, upper bound of effect | 0.13 %, 0.014x, <= 0.34 Mb | 0.02 %, < 0.001x, <= 0.06 Mb | 0.15 %, 0.003x, <= 0.54 Mb |
| mass at 1x / 2x / 3x / >= 4x / >= 10x lambda | 41 / 6 / 3 / 50 / 37 % | 25 / 13 / 4 / 58 / 44 % | 26 / 11 / 4 / 59 / 47 % |
| GenomeScope2 p1: fit (whole / fitted range), kmercov, haploid length | 43.7 / 93.3 %, 82.2, 247.0-247.7 Mb | 32.1 / 93.9 %, 22.8, 273.5-281.2 Mb | 21.3 / 79.8 %, 16.8, 168.0-174.5 Mb |
| GenomeScope2 p2: fit, kmercov (x 2 = homozygous peak), heterozygosity, haploid length | 45.5 / 95.7 %, 41.1, 0.03-0.08 %, 248.5-249.2 Mb | 39.8 / 96.4 %, 11.5, 0-1.6 %, 262.1-297.5 Mb | 25.5 / 74.4 %, 17.1, 5.0-7.2 %, 81.7-84.2 Mb |
| GenomeScope repeat length / haploid length (p1) | 59 % | 66 % | 80 % |
| peak RSS Bloom pass / count pass | 11.7 / 18.7 GB | 5.9 / 12.9 GB | 3.9 / 10.9 GB |

* GenomeScope2 converged (nls) in all six fits but fits the whole histogram poorly (21-46 % "model fit" over the full
  range; 74-96 % over its fitted range). Adequate only for SRR646564 (~80x 21-mer coverage): kmercov 82.2 = the
  observed peak 81 = 1.05 x the BUSCO value, the same haploid length with ploidy 1 and 2 (247-249 Mb), heterozygosity
  0.03-0.08 %, no half-coverage peak. SRR524725 (20x, GC-biased GA IIx): kmercov 22.8 sits between the histogram mode
  (20) and the BUSCO value (23.8); haploid length 262-297 Mb - quote only with this caveat. SRR650708 (11x mate-pair
  subsample): the fit FAILED in substance (kmercov 16.8 / 34 against a peak at 11; 5-7 % heterozygosity; 82-175 Mb);
  no GenomeScope value is quoted for it, and its model-free values carry the error-tail overlap. GenomeScope read error
  rates (0.01-0.10 % in SRR524725 / SRR646564, 1.20-1.25 % in the failed SRR650708 fits) are not meaningful because bin 1 was removed by the Bloom pass.
* Heterozygosity: no half-coverage peak in any library (SRR646564 h(lambda/2) / h(lambda) = 0.02; GenomeScope p2
  0.03-0.08 %). The libraries look homozygous at the k-mer level, in line with the read-variant module.
* Model-free genome size, best library (SRR646564, full run, peak within 3 % of the BUSCO value): 245-253 Mb with all
  non-control k-mers, 223-230 Mb without k-mers above 100 x the single-copy coverage. SRR524725 gives 263-313 Mb and
  SRR650708 291-309 Mb; the spread there is mostly the definition of lambda (mode 20 vs BUSCO 23.8 in the GC-biased GA
  IIx library) and the error-tail overlap at 11x, so these two are not used for the size.
* Read versus assembly (21-mers present ONCE in the WBPS19 assembly, control k-mers excluded; fraction at ~1x / ~2x /
  ~3x / >= 4x / >= 1.5x of the single-copy peak): SRR646564 88.6 / 5.2 / 1.4 / 4.1 / 10.7 %; SRR524725 68.2 / 18.8 /
  3.2 / 6.4 / 28.4 %; SRR650708 70.5 / 15.8 / 3.0 / 5.4 / 24.2 %; absent from the reads 0.5 / 0.6 / 1.4 %. Assembly-free
  counterpart of "15.0-17.2 % of the assembly at >= 1.5x" (depth, 1-kb windows; per library 15.3 / 17.2 / 16.4 %): 10.7 %
  of the single-copy assembly 21-mers in the full Peru run; the higher GA IIx and mate-pair values follow their broader,
  GC-biased / low-coverage peaks (a k-mer at 1.5 lambda is only 10 counts above the peak at lambda = 20). Assembly
  21-mers present twice: 72-76 % at >= 1.5x; three or more times: >= 99.8 %.
* K-mer mass absent from the assembly (PhiX removed): 37.6 Mb-equivalents (14.9 % of the mass) in SRR646564, 47.7
  (14.9 %) in SRR524725, 54.8 (16.8 %) in SRR650708 (the identical 14.88 % of the first two was re-computed from the
  raw files: 0.148819 vs 0.148818, a coincidence); distinct read 21-mers at >= 0.5 lambda not in the assembly 6.6-8.0
  Mb. In the Peru libraries this includes every 21-mer overlapping a difference from the Mexican assembly, so it is an
  upper bound of unassembled sequence.

Genome size, side by side (Mb): assembly 122.4 (Tsai et al. 2013); read depth (assembled sequence only, five
libraries) 190-236, same libraries as here 221.3 (Peru PE), 222.5 (GA IIx), 236.2 (Peru MP); k-mer spectrum, model-free,
full Peru run 245-253 (223-230 without the > 100 x tail); GenomeScope2, full Peru run 247-249; published, as quoted by
the referee and NOT checked against the papers: 251 (genomic clones / ESTs) and 270 (cytofluorometry) (Aguilar-Diaz et
al. 2006), C-value 0.28 pg = 274 Mb. The k-mer estimate of the best library is 24-32 Mb above its depth-implied value
and overlaps the lower published value (251 Mb); it is 17-29 Mb below 270-274 Mb. The depth estimate cannot see sequence that is absent from or too
diverged from the assembly (k-mer mass absent from the assembly: 37.6 Mb-equivalents in that library, an upper bound),
which is the expected direction of the difference; the k-mer estimate in turn depends on lambda (3 % between the mode
and the BUSCO value in this library) and on the high-copy tail (22 Mb-equivalents above 100 x).

## 6. Composition of the collapsed sequence (S1-07; `r2_collapsed_composition.tsv`)
Totals reproduce `collapsed_summary.tsv` exactly (sequence >= 1.5x 18.2-20.9 Mb = 15.0-17.2 % of the 121.2 Mb in used
windows; read-implied 189.8-236.2 Mb; excess 67.3-113.7 Mb; five libraries). Share of the sequence at >= 1.5x / share
of the excess, range over the five libraries:

| class (Mb in assembly) | Mb at >= 1.5x | share of the >= 1.5x sequence | Mb implied by depth for that part | share of the excess |
|---|---|---|---|---|
| unannotated (60.6) | 10.3-12.1 | 56-58 % | 47.5-73.9 | 54-55 % |
| WBPS soft-masked repeat, outside the classes below (13.1) | 5.8-6.6 | 32-33 % | 32.1-50.4 | 38-39 % |
| genes, orthogroups with 2-9 members (22.8) | 0.71-0.96 | 4-5 % | 2.0-3.1 | 2 % |
| genes, orthogroups >= 10 members (1.79) | 0.41-0.48 | 2.2-2.3 % | 1.5-2.3 | 1.5-1.7 % |
| genes, single-member orthogroups (21.5) | 0.25-0.53 | 1.4-2.9 % | 0.66-1.17 | 0.5-0.8 % |
| genes without orthogroup (1.19) | 0.10-0.13 | 0.6 % | 0.47-0.80 | 0.5-0.6 % |
| OAF loci (0.109) | 0.058-0.068 (53-62 % of the class) | 0.3 % | 0.33-0.45 | 0.3-0.4 % |
| oncA-like loci (0.066) | 0.025-0.030 (38-46 %) | 0.1-0.2 % | 0.16-0.27 | 0.2 % |
| TE-domain (Pfam) genes (0.084) | 0.020-0.025 (24-29 %) | 0.1 % | 0.09-0.12 | 0.1 % |
| mito-like / NUMT (0.018) | 0.018 | 0.1 % | 0.4-1.6 | 0.4-1.6 % |
| rDNA / rRNA-like (0.015) | 0.013 | 0.1 % | 0.2-1.1 | 0.3-1.0 % |
| (non-exclusive) all soft-masked bases (15.3) | 6.2-7.1 | 34-36 % | 34.0-53.2 | 40-41 % |
| (non-exclusive) host-like reference contigs (0.055) | 0-0.002 | 0 % | 0-0.005 | 0 % |

* The collapsed sequence is mostly non-genic: unannotated plus soft-masked repeat = 88-92 % of the sequence at >= 1.5x
  and 92-94 % of the excess. Genes contribute 8-11 % of it, the two family classes 0.4-0.5 %.
* Fraction of each class at >= 1.5x: OAF loci 53-62 %, oncA-like 38-46 %, genes of orthogroups >= 10 members 23-27 %,
  TE-domain genes 24-29 %, soft-masked repeat 44-51 %, unannotated 17-20 %, single-member-orthogroup genes 1-2 %. A
  class smaller than a 1-kb window carries the ratio of its window (flanks included).
* No transposon / satellite classes: RepeatMasker / RepeatModeler are not installed and RepeatModeler2 is excluded
  (ruling 7). Reference contigs that look like host DNA attract no excess depth (0-0.003 Mb of excess).

## 7. p-values (S3-14; `r2_pvalue_removal_log.tsv`)
* Scan (final run) of 146 `results/read_based/*.tsv` headers, 26 md files (`results/read_based/*.md`,
  `workflow/12_reads/*.md`) and 64 `workflow/12_reads/*.py`: 0 remaining p-, q- or z-values; every hit is classified in the log (statements that p
  values were removed; alignment `q_start`; mito `p_distance`; model labels; variable names; bcftools per-site filter
  statistics MQBZ / SP inside the variant cascade, kept as filters, not results).
* `SUMMARY.md` (rewritten by the lead; not edited here) still carries two statements that must go: line 109 "59-73 % of
  OAF loci (Fisher p <= 4e-22 against all genes)" -> final loci: 49-67 % of the 88 OAF loci >= 1.5x per interpretable
  library (53 % in all three Illumina, 45 % in all five) against 11-13 % of the non-family WBPS genes and 37-46 % of
  the non-family genes of orthogroups >= 10 members; ratio of proportions OAF / large-orthogroup genes 1.36 (cluster
  bootstrap 1.06-1.67) in all three Illumina libraries. Line 162 "(Spearman rho 0.72-0.75, p < 1e-14)" -> "(Spearman
  rho 0.72-0.75 across 91 loci in each Illumina library)".
* Edited generating scripts re-run unchanged in a read-only sandbox (56 `verify`): 12, 13, 16, 32, 33,
  16_headline_tables, 37_headline_tables all exit 0; every output byte-identical to the file on disk except
  `published_variant_read_support.tsv` (rewritten after round 1 by another sub-team's 50_variant_counts_all_material.py;
  its 64 common columns equal except `read_verdict`, which that sub-team re-defined). `locus_depth_copy_number.tsv`
  and `gene_ratio_context.tsv` on disk are the sandbox outputs of 12 and 13.

## 8. Schema and semantic changes to existing files
| file | column / rows | old meaning | new meaning |
|---|---|---|---|
| `locus_depth_copy_number.tsv` | `p_emp_all`, `p_emp_unique` | two-sided empirical p of the matched null | removed |
| | `z_all`, `z_unique` | robust z-score | removed |
| | `null_quantile_all`, `null_quantile_unique` (new) | - | mid-rank quantile of the ratio in its 300-unit matched null (0 below all, 1 above all) |
| | (`null_tail_fraction_*`, written 17:32 by the first agent) | doubled two-sided tail fraction = an empirical p | withdrawn |
| `gene_ratio_context.tsv` | `fisher_p_ge1_5_vs_all_genes`, `mannwhitney_p_vs_all_genes` | tests vs all genes | removed; new `diff_frac_ge1_5_vs_all_genes`, `ratio_frac_ge1_5_vs_all_genes` |
| `psv_vs_depth.tsv` | `spearman_p` | p of rho | removed (rho kept as effect size) |
| `variants_family_loci.tsv` | `fisher_p_mex_vs_SRR646564/_SRR650708` | Fisher p | removed |
| | `site_af_shift_mex_vs_peru` | Fisher p < 1e-3 vs both Peru runs and |dAF| >= 0.25 | |dAF| >= 0.25 vs both Peru runs, same direction, >= 20 fragments in each Illumina library (151 sites; round 1: 143) |
| `isolate_genotypes.tsv`, `named_antigen_site_matrix.tsv` | AF-shift strings / flag | Fisher rule | descriptive rule |
| `library_offset_checks.tsv` | `extra` of Spearman rows | 'p=...' | empty |
| `family_dosage.tsv` | all rows | round-0 locus list (71 OAF, 18 oncA-like genes) | frozen loci; group keys renamed (`all_OAF_71 ...` -> `all_OAF_88`, `oncA_like` -> `oncA_like_38`, `tier1_named_core_10` -> `tier_named_core`, `OAF_modelled (52 miniprot loci)` -> `tier_modelled`, `OAF_complete_models` / `tier2_complete_models_15` -> `tier_complete_models`, `OAF_ORF_only_fragments` -> `tier_orf_only_fragments`, `mmg90_NN` -> `r2mmg90_NN`); new classes (architecture, mixed genes, round-0 shared / additions, comparison gene classes); repeat set `excluding every locus with a repeat-annotated base in its CDS` added; `subfamily_*`, `array:*` groups and column `isolate` dropped; new `class_description`, `n_loci_not_assessable_individually`, `interpretable_library`, `library_set_note`, `membership_freeze` |
| `r2_family_loci_depth_summary.tsv` (B1 file of 17:33) | new `tier_<RUN>` (6), `frac_bp_within_100bp_of_contig_end`; `not_assessable_reason` adds the contig-edge rule | - | - |
| `r2_family_dosage_classes.tsv` (17:33) | comparison classes | `all_WBPS_genes`, `genes_in_orthogroups_ge10_tsol` incl. family genes | `_nonfamily` (used for every effect size) and `_incl_family` (reference) |
| `r2_kmer_copy_number_loci.tsv` (17:52) | column order; `repeat_frac` added | - | first 41 columns = `r2_xsp_kmer_copy_number_loci.tsv` |

Readers keyed on the old `family_dosage.tsv` group names (`workflow/11_integration/08_key_numbers.py`;
`72_xsp_kmer_copy_number.tsol_reference`, whose text column in `r2_xsp_family_dosage.tsv` still quotes the round-0
T. solium values 3.34 / 2.89 / 3.16) find no rows until switched to the new keys. `16_cross_library.py` still writes the
round-0 `family_dosage.tsv`; 55 must run after it (`workflow/regenerate_steps.tsv` has 16 but not 55).
`workflow/12_reads/README_depth.md` line ~130 (outside this sub-team's write list) still describes
`null_tail_fraction_*`; it should read `null_quantile_*`.

## 9. Redone because of the restart (17:53, 2026-12-12)
* Found intact and verified: the three targeted 25-mer dumps (`gzip -t`; streamed reads and bases equal fastp paired
  output + orphan file exactly: SRR524725 125,124,254 / 9,045,198,373; SRR646564 58,624,180 / 5,825,373,695; SRR650708
  55,795,788 / 5,105,737,043); the SRR646564 `.sra` (size and md5 re-checked); the 21-mer assembly hash (complete, but
  re-counted on WBPS19 only).
* Truncated: `asm.k21.dump.tsv.gz` (gzip -t failed) - deleted and regenerated (logged).
* Incomplete: SRR646564 and SRR650708 had been counted with the first target list; the 1,493 added 25-mers (O186 span,
  oncA-like CDS junctions) were missing from their dumps, so the four 25-mer result tables of 17:52 were built on
  incomplete counts - counted (`count_extra`, stream identical) and all four tables regenerated.
* Not started before the restart: every read 21-mer spectrum, GenomeScope - run by a new, resumable, detached job
  (the first 58 had no stage markers, tested the truncated dump only for non-emptiness and could delete the `.sra`
  without a spot-count check).
* Corrected: `null_tail_fraction_*` (still an empirical p) -> `null_quantile_*` via a real re-run of 12; gene-context
  effect sizes from the real re-run of 13 (exact counts) instead of 56's recomputation from rounded fractions;
  `rho, p = spearmanr(...)` no longer computes p in 16 and 33.
* Added: per-library tiers; contig-edge rule; architecture / mixed-gene classes; comparison classes without family
  genes and their dosage; "no repeat base" sets; per-(library, class) random streams in 55; read-only re-run check and
  scripted scan in 56; collapsed-composition columns for the implied Mb of the >= 1.5x part.
* 55 re-run from scratch twice (md5-identical); 57 analyse -> 55 summary cycle re-run (md5-identical); 59 twice
  (md5-identical); 58 summary twice (md5-identical).
* The resumable 21-mer job itself needed two relaunches (same command, finished stages skipped): an unbound-variable
  bug in `_count_locked` (nothing had been counted; the RAM-token slot was lost to another agent for 43 min) and the
  histogram mass check, which correctly failed because `histo -h 1000000` lumped the 156 SRR524725 k-mers above 10^6
  into one bin (ceiling now = `Max_count`; distinct and total then matched exactly). Waiting for the team RAM token:
  2 h 20 min in total.

## Erratum / cross-reference (2026-12-13, B-integration)
* Section 3 and section 7: the fraction >= 1.5x of the large-orthogroup comparison genes (family excluded) in
  SRR522869 is **37 %** (0.3749 in `r2_family_dosage_classes.tsv`), not 38 %; the per-library range is **37-46 %**.
* Section 5: GenomeScope read error rates are 0.01-0.10 % for SRR524725 and SRR646564 and 1.2-1.3 % for the failed
  SRR650708 fits (`r2_genomescope_fits.tsv`); the statement that they are not meaningful is unchanged.
* Section 2: "maximum |difference| 5e-5" is the rounding bound; both stored columns of `r2_family_loci_depth.tsv`
  have 4 decimals and differ by 0.0000 for the 66 shared loci.
* Section 8: the two open items are repaired: `72_xsp_kmer_copy_number.tsol_reference` now reads `all_OAF_88` /
  `oncA_like_38` (column `tsol_reference_dosage` of `r2_xsp_family_dosage.tsv` regenerated; T. solium Illumina values
  3.70 / 3.09 / 3.38 OAF, 6.16 / 3.95 / 5.18 oncA-like), and `README_depth.md` describes `null_quantile_*`.
  The round-1 integration keys that read the old `family_dosage.tsv` group names are listed with the new group keys
  in `r2_old_vs_new_headline_numbers.tsv`.
* Final integration (2026-12-13): the 38 % / 38-46 %, 0.01-0.10 %, 245.4 and 32-34 % of the body are corrected in place
  (37 % / 37-46 %, error rates per library, 245.3 as stored, 32-33 %), so that every number equals its key.
