# Round 2, WP2-B: TSOL18 / TSOL16 locus and read-based copy number (team report)

Date: 2026-12-13. Module `workflow/12_reads/`; results `results/read_based/`; data `data/reads/`, `data/reads_xspecies/`.
Entry points: `results/read_based/SUMMARY.md` (rewritten), `results/read_based/r2_key_numbers.tsv` (2,171 keys, built by
`workflow/12_reads/90_r2_key_numbers.py`; every value read from a table), six number-first notes
`results/read_based/r2_*_headlines.md`, commands in `workflow/12_reads/README.md` section "Round 2 additions" and six
`README_r2_*.md`. All triage rows with `work_package == WP2-B` are covered; none was dropped.

## 1. Result in brief (numbers first)

1. **TSOL18 copy number: 4-5 complete units per haploid genome.** Joint likelihood over five libraries with a library
   term (tau 0.34 log2 units), unit body 1-4,609 + Y69 fraction: supported set {4, 5}, continuous 4.3 [3.6-5.2],
   logL(4) - logL(5) = 0.98. Depth only {4, 5}; with head-to-tail junctions {4, 5}; mapping-free 25-mers in the three
   Illumina libraries {5-7} ({4-7} without the GC-biased GA IIx library). 4 and 5 are not distinguishable.
2. **Arrangement: units joined head to tail (about 5 junctions per haploid genome), in an arrangement that is NOT one
   array with one flank.** New this round: the two "inverted flank-unit junctions" are the two ends of one ~326-bp
   spacer between two partial unit ends (from 4,611 and 5,062) that face each other in opposite orientation. One model
   fits all observables (two inverted arms of head-to-tail units, a flank copy at each outer end; 50/52 observables in
   the Peruvian PE library, 53/54 in the Mexican 454 Ti library, with 4 or 5 units); a single array, two separate
   blocks, a flank-centred palindrome and a one-armed variant are excluded. Arm sizes, flank assignment and the full
   spacer are unresolved: "compatible, not resolved".
3. **Y69 (H69Y)**: 53/238, 8/30, 5/18, 22/78, 19/77 fragments (22-28 %) in the five interpretable libraries (three
   genotypes); 0/13 in Peru genotype 2, 0/12 in the Zambian genomic run, 0/134 in two Zambian egg libraries (0/31 spliced
   fragments). TSOL16B-type coding pair 20-33 % in five libraries, 3/8 in Peru genotype 2; the third, synonymous
   TSOL16B difference in 0/405 fragments. New: the TSO45-3A/5A-type copy is read-supported (13-44 %) in four libraries and
   nearly absent from Mexico genotype A (7/129, 3/120, 0/100) - round 1 had said its bases were in no read.
4. **TSOL16: about four copies** ({4, 5} by depth, {4} with the B-type fraction, {4-6} by 25-mers); not a head-to-tail
   repeat of its contig; at least two distinct flanks at each end. **Tso31 single copy** by both methods.
5. **Family dosage on the final loci** (88 OAF, 38 oncA-like; freeze1): OAF 2.8-3.7 times the assembled sequence (five
   libraries; 3.1-3.7 three Illumina; 2.4-3.3 without any repeat-annotated locus); oncA-like 3.3-6.2; genes of large
   orthogroups 2.0-2.7; all genes 1.12-1.25. All 126 loci have a tier or a reason (40 are in 14 multi-mapping groups).
   No p-values remain in the module.
6. **Second method everywhere**: 25-mer copy number for every final locus (median k-mer / depth 0.97-1.02; rho
   0.90-0.96); whole-read 21-mer spectrum of the complete Peruvian run: genome 245-253 Mb model-free, 247-249 Mb by
   GenomeScope2 (heterozygosity 0.03-0.08 %), against 190-236 Mb by depth, 122.4 Mb assembled, 251-270 Mb published.
7. **Cross-species unit**: *T. solium* 5,363 bp vs *T. multiceps* 5,366 bp, 88.1 % identity over the full length, same
   unit end, conserved flank. PacBio reads of the assembled *T. multiceps* isolate: up to 6 consecutive head-to-tail
   units on single molecules, 63 molecules with >= 3; **the second, inverted arm of the assembly is not supported by
   reads** (one version of the arm-specific segment in long and in short reads); about 5-8 array units (long-read depth
   5.3-6.0; 25-mers 5.8-7.8) against 9.7 assembled. This reverses the referees' expectation that the palindrome is real,
   and it is solid: three independent lines (arm-specific sequence in PacBio, in Illumina 25-mers, and depth).
8. **Cross-species copy number** (each species' own null reported first; all runs pass QC): 18K unit *T. saginata*
   5.4-6.0 (25-mers) / 5.0-5.3 (mapping), assembly 1; *T. asiatica* 14.1-14.6 / 15.5-15.8, assembly ~3; *T. multiceps*
   8.8 / 10.1 unit-like. 16K multi-copy in *T. saginata* (5.5-7.3) and *T. asiatica* (10.6-11.2). OAF sequence dosage
   relative to the assembly: *T. multiceps* 1.12, *T. saginata* 1.58-1.67, *T. asiatica* 2.10-2.19, *T. solium* 3.6-3.8
   (same estimator).
9. **TSA18 (*T. saginata*)**: only one of the two published forms is in the reads of the sequenced isolate (form B:
   0.8 % of fragment-sites, all at one shared intron variant; 0 of 701 form-specific 25-mers). The hypothesis that isolate
   surveys mistook copies for alleles is NOT supported for this case; it stays a hypothesis.
10. ***T. hydatigena***: by the rule fixed in advance, no evidence of haplotig inflation (BUSCO duplicated 1.5 %; 5 of
    715 OAF loci duplicated with flanks; OAF dosage 0.96 times the assembly); but 24.9 % of OAF loci are at half depth
    (48 % among loci measured by their own unique 25-mers), so the verdict is close to its threshold.

## 2. Per triage id

| id | status | what was done | evidence (tables in `results/read_based/`; scripts in `workflow/12_reads/`) |
|---|---|---|---|
| S1-01 (arrangement; with S1-03 d junction k-mers) | done | Unbiased clip/split-read/pair census of contig_01408 in all 7 genomic libraries, every junction class normalised to the single-copy junction expectation measured at 2,998 BUSCO points per library, with over-dispersion; junction consensus sequences regenerated by script; junction and segment 25-mer copies; explicit model set (7 families, 3-7 units, all arm splits) with predicted vs observed observables; locus figure dataset. | `r2_tsol18_junction_census.tsv`, `r2_tsol18_clip_clusters.tsv`, `r2_tsol18_split_read_chains.tsv`, `r2_tsol18_junction_sequences.fa`, `r2_tsol18_junction_kmer_copies.tsv`, `r2_tsol18_kmer_window_profile.tsv`, `r2_tsol18_arrangement_models.tsv`, `r2_tsol18_arrangement_fit.tsv`, `r2_fig_tsol18_*`; scripts 40, 41, 42, 44, 49. Lead recount from the BAMs: HT 79 / EF 30 templates (Peru PE; agent 83 / 30), 94 / 77 (GA IIx; 108 / 78); 67 same-strand body x body mate pairs, all one orientation, 0 unit x proximal-flank pairs. |
| S1-02 + S3-13 (copy-number estimator) | done | Joint likelihood across libraries with a library random effect (tau estimated from collapsed sequence and profiled), beta-binomial Y69 fraction, unit BODY as target (the whole-unit target is inflated by the two partial ends), 14 variants per target (with/without GA IIx, GC-adjusted, depth, k-mers, HT junctions, genotype-specific N); GC diagnostic at TSOL18, TSOL16, L047, L014, L111. The key `readcn_tsol18_unit_compatible_N_all_libraries` is withdrawn. | `r2_copy_number_inputs.tsv`, `r2_copy_number_joint_likelihood.tsv`, `r2_copy_number_supported_sets.tsv`, `r2_copy_number_genotype_N.tsv`, `r2_copy_number_tau.tsv`, `r2_copy_number_rho.tsv`, `r2_gc_diagnostic_*.tsv`; scripts 43, 52. Lead recomputed the depth-only and depth + binomial likelihood independently: maximum at 5 / 4, set {4, 5}. |
| S1-03 (a) targeted k-mers | done | 25-mer copy number for all 126 final family loci, named loci and controls in the three Illumina libraries with the estimator used for the other species; concordance with depth and a pre-set discordance rule. 454 reads are unusable for k-mers (shown). | `r2_kmer_copy_number_loci.tsv`, `r2_kmer_vs_depth_summary.tsv`, `r2_kmer_qc_tsol.tsv`; script 57. |
| S1-03 (b, c) + S3-20 spectra | done | 21-mer spectra of SRR524725, the COMPLETE SRR646564 (re-downloaded, verified, deleted) and SRR650708; GenomeScope2 ploidy 1 and 2; model-free genome size with stated trough/peak rules; read-versus-assembly spectrum; pig, mito, rDNA, PhiX effects. GenomeScope is adequate only for the full Peruvian run; the mate-pair subsample cannot be fitted (stated). | `r2_kmer_spectrum_histo.tsv`, `r2_kmer_spectrum_summary.tsv`, `r2_genomescope_fits.tsv`, `r2_read_vs_assembly_spectrum.tsv`; scripts 58. Lead check: mass above the trough / peak = 252.5 Mb from the raw histogram. |
| S1-04 + S2-01 (variants in all material) | done | Fragment counts with exact intervals at H69Y, the TSOL16 A/B sites, 55 TSO45-type sites in all nine libraries (DNA / RNA origin flagged; spliced vs unspliced in the egg libraries), linked haplotypes, probabilities of zero under 1-in-4 / 1-in-5; characterisation of the anomalous Zambian genomic run; what each of 55 GenBank records says (mol_type, clone / PCR / not stated) and its state at the diagnostic sites; `published_variant_read_support.tsv` corrected in place. | `r2_variant_counts_all_material.tsv`, `r2_variant_counts_summary.tsv`, `r2_variant_haplotypes_all_material.tsv`, `r2_zambia_library_characterisation.tsv`, `r2_genbank_record_types.tsv`, `r2_fig_variant_fractions.tsv`; scripts 50, 51. Lead recount at 2240: 23/83 (Peru PE, duplicates in), 54/250 (GA IIx), 8/37 (454 Ti). |
| S1-04 / S2-06 (TSA18 literature test) | done; answer negative | Two published forms identified from the sequences (21 of 127 residues; 56 nucleotide sites); counted in both *T. saginata* libraries by mapping and by form-specific 25-mers, under an interpretation rule written before the counts. | `r2_tsa18_genbank_records.tsv`, `r2_tsag_tsa18_diagnostic_sites.tsv`, `r2_tsag_tsa18_read_support.tsv`; script 75. |
| S1-05 + S2-05 (cross-species 18K unit) | done | Alignment of unit and flank to *T. multiceps* (two aligners), to 12 other assemblies, breakpoint projection, architecture comparison, in-silico digest; direct test of the *T. multiceps* array with PacBio reads of the assembled isolate (units per molecule, array ends, arm-specific sequence, depth) and its reconciliation with Illumina. | `r2_xsp_18K_*.tsv`, `r2_xsp_18K_architecture_comparison.tsv`, `r2_fig_xsp_18K_locus_alignment.tsv`, `r2_tsol18_unit_insilico_digest.tsv`, `r2_tmul_pacbio_*.tsv`, `r2_tmul_array_*.tsv`, `r2_tmul_spacer_copies.tsv`, `r2_tmul_illumina_arm_differences.tsv`; scripts 60-66, 69, 76. Lead recount (BLAST of one unit against the baited reads): up to 6 unit segments, 4 complete, on single reads; 2 molecules with 6. |
| S2-06 + S1-16 (cross-species read-based copy number) | done for *T. multiceps*, *T. saginata*, *T. asiatica* | Per-run QC and single-copy null first (rules fixed in advance; all five runs pass); 25-mer copy number of every OAF / oncA-like locus and the named types; mapping-based check with baited reads placed genome-wide; family sequence dosage; within-sample variant positions at the 18K unit. *E. multilocularis* was excluded by the triage. Genome-wide collapsed fraction in the comparators was not in scope (triage). | `r2_xsp_kmer_qc.tsv`, `r2_xsp_depth_qc.tsv`, `r2_xsp_kmer_copy_number_loci.tsv`, `r2_xsp_named_type_copy_number.tsv`, `r2_xsp_named_type_depth.tsv`, `r2_xsp_family_dosage.tsv`, `r2_family_dosage_kmer_all_species.tsv`, `r2_xsp_18K_within_sample_variants.tsv`, `r2_fig_xsp_copy_number.tsv`; scripts 70-74, 79. Lead check: *T. saginata* 18K unit median depth 103 against a BUSCO baseline of 20 = 5.15. |
| S1-07 (composition of collapsed sequence; genome size) | done, without transposon classes | Collapsed sequence by annotation class per library (Mb in the assembly, Mb implied, share of the excess); genome-size comparison table; RepeatMasker is not installed, so no repeat classes (stated). The paragraph of alternative explanations is for the writers; the evidence is in the notes (host reads <= 0.5 Mb effect; mito / rDNA masked; no half-coverage peak). | `r2_collapsed_composition.tsv`; script 59; `r2_dosage_kmer_headlines.md` sections 5-6. |
| S1-17 (*T. hydatigena*) | done | compleasm genome mode, base-level self-alignment, 25-mer copy number of the 715 + 318 loci from SRR13396652, half-depth analysis; verdict under a rule written before the counts, plus a labelled post-hoc qualification. *T. pisiformis* was not tested (no reads in scope): its total stays unquoted. | `r2_thyd_*.tsv`; scripts 77, 78. |
| S1-18 (dosage on the final loci) | done | Dosage re-joined to the frozen round-1 membership through the common loader (88 + 38 loci), by class and architecture, with and without repeat-annotated loci, library set named beside every range; comparison classes without family genes; multi-mapping groups recomputed. The 66 shared loci reproduce round 1 (max difference 5e-5). | `family_dosage.tsv` (regenerated; group keys renamed), `r2_family_dosage_classes.tsv`, `r2_family_loci_depth.tsv`, `r2_family_loci_depth_summary.tsv`, `r2_family_multimap_groups.tsv`, `r2_targets_final_family_loci.tsv`; script 55. |
| S1-20 (TSOL16) | done | Clip clusters and mate links of contig_02541 in every library; depth and k-mers of the linked contigs. | `r2_tsol16_clip_clusters.tsv`, `r2_tsol16_mate_links.tsv`; script 45. |
| S3-14 (p-values) | done | Every p-, q-, z- and empirical-p column and sentence removed from tables, notes and the generating scripts (12, 13, 16, 32, 33 and both headline scripts; re-run in a read-only sandbox: byte-identical outputs); replaced by proportions, ratios, rho as effect size and a cluster bootstrap. Scripted scan of 146 table headers, 26 notes, 64 scripts: 0 remaining. | `r2_pvalue_removal_log.tsv`; script 56; originals in `superseded_round1/`. |
| S3-20 | superseded by S1-03 / S1-07 (done there) | The bootstrap interval is worded as within-genome sampling error for one pair of genotypes in `SUMMARY.md` section 9. | - |
| brief item 6 | done | `SUMMARY.md` rewritten (round-1 copy kept); `r2_key_numbers.tsv`; tidy figure data with index. | `r2_key_numbers.tsv`, `r2_old_vs_new_headline_numbers.tsv`, `r2_fig_data_index.tsv`, `r2_consistency_report.tsv`, `manifests/reads_r2_outputs.tsv` (340 rows, md5); scripts 90-92. |

## 3. Headline numbers, old -> new

| quantity | round 1 | round 2 |
|---|---|---|
| TSOL18 copy number | "5, the only integer that fits every library"; unit 4.5 (4.0-6.5); CDS 4.2 (3.3-8.0) | 4-5 complete units (set {4, 5}; continuous 4.3 [3.6-5.2]); GA IIx 6.5 / 8.0 only as that library (GC-adjusted 4.3 / 4.8); 25-mers 4.44 (Peru PE), 5.82 (mate-pair), 7.09 (GA IIx) |
| TSOL18 arrangement | one head-to-tail array | head-to-tail units; HT 5.3, unit-to-flank 1.9, flank 2.3 copies; two partial unit ends facing across a ~326-bp spacer; two inverted arms compatible, order unresolved |
| Y69 | 22-30 % "in every Mexican library and Peru genotype 1 ... not an isolate allele" | 22-28 % of fragments in three genotypes; 0/13, 0/12, 0/134 elsewhere |
| TSOL16 | 4.1 (3.5-5.1); arrangement "not resolved" | about four ({4, 5}); not a head-to-tail repeat of the contig; >= 2 flanks per end |
| TSO45-3A/5A bases | "in no read" | on 13-44 % of fragments in four libraries; 7/129, 3/120, 0/100 in Mexico genotype A |
| family dosage | round-0 list: 2.6-3.3 (71 loci); "59-73 % of OAF loci >= 1.5x", with test statistics | final loci: OAF 2.8-3.7 (88), oncA-like 3.3-6.2 (38); 49-67 % of OAF loci >= 1.5x per library (45 % in all five), against 37-46 % of large-orthogroup genes; ratio 1.36 (1.06-1.67) |
| genome size | 190-236 Mb (depth only) | 190-236 Mb (depth); 245-253 Mb (k-mers, full Peruvian run); GenomeScope2 247-249 Mb |
| collapsed fraction | 15.0-17.2 % (depth) | unchanged; k-mer counterpart 10.7 % of single-copy assembly 21-mers at >= 1.5x; 92-94 % of the excess is unannotated or repeat |
| *T. multiceps* 18K | "3-12 copies; palindrome possibly an artefact" | about 5-8 array units; >= 6 on single molecules; second arm not supported by reads |
| *T. saginata* / *T. asiatica* 18K | assembled 1 and 2 loci | about 5-6 and 14-16 unit copies (reads) |
| TSA18 forms | not tested | one form only in the sequenced isolate |

## 4. Sentences the paper may use

**TSOL18 copy number and arrangement**
* "TSOL18 lies in a 5,363-bp unit whose copies are joined head to tail; read depth and the fraction of reads carrying
  Y69, analysed jointly over five libraries, support 4-5 complete units per haploid genome (the data do not distinguish
  4 from 5). Mapping-free 25-mer counts reproduce each library's depth value (4.4 in the Peruvian paired-end library);
  taken alone, the three Illumina libraries allow up to 7."
* "The locus is not a single array with one flank: the unit-to-flank junction and the flanking sequence are each
  present about twice, and two additional partial copies of the unit end (from positions 4,611 and 5,062) face each
  other in opposite orientation across a ~326-bp spacer. An arrangement of two inverted arms of head-to-tail units with
  a flank copy at each outer end is compatible with all junction, k-mer and read-pair evidence; the division of units
  between the arms and the order beyond the reach of the reads are unresolved without long reads."
* "The assembled contig is a mosaic consensus (N bases at 4,610, 5,062 and 5,364, where copies diverge)."
* "One library (Illumina GA IIx) shows an excess at this locus that follows local GC content and has no breakpoint;
  its values (unit 6.5, coding sequence 8.0; 4.3 and 4.8 after adjustment) are shown separately."
* "Copy number may differ between genotypes; the data neither show nor exclude it."
* Allowed: "head-to-tail repeated unit", "tandemly repeated unit". Not allowed: a single array of a stated number of
  units, any integer, any drawn order as fact.

**TSOL16, Tso31**
* "TSOL16: about four copies in a duplicated segment larger than the assembled contig, with at least two distinct
  flanks at each end; not a head-to-tail repeat of the contig." Never "tandem".
* "Tso31 is at single-copy depth by read depth and by 25-mers (1.0); a Tso31-like locus (L013) is deleted in the
  Peruvian genotype by both methods."

**Variants**
* "In the three genotypes with usable depth (two Mexican, one Peruvian) Y69 is on 22-28 % of reads, the fraction
  expected of one copy in four or five. It was not seen in a second Peruvian genotype (0/13 fragments; 0/16 without the
  base-quality filter) or in Zambian material (0/12 genomic fragments; 0/134 fragments of two egg libraries, which
  consist mostly of genomic DNA; 0/31 spliced fragments), so the Y69 copy may be absent from, or not represented in,
  some isolates." Add for the Zambian genomic run: "its TSOL18 unit is at 29 times its single-copy depth, unexplained;
  its count shows only that Y69 is not at the fraction seen in the three genotypes."
* "The H69Y and T37M/Y38H forms are paralogous sequence variants within the genotypes where they are seen: each is on
  a minority of fragments (20-33 %)." "The genome carries a copy with the two coding differences of TSOL16B; the third,
  synonymous difference of the published sequence is in no read (0/405). This confirms the two *tsol16* genes of Gauci
  & Lightowlers 2003 and shows both collapsed onto one assembled locus."
* "The published cDNA AF017788 (Y69; mRNA) and gene sequence KY270461 (H69; genomic DNA) differ at a position that
  differs between copies." "The GenBank records do not state which residue 69 the vaccine construct carries."
* "A TSO45-3A/5A-type copy is on 13-44 % of fragments in four libraries and on at most 5 % in one Mexican genotype:
  copy content differs between genotypes."

**Family dosage and genome**
* "The sequence dosage of the OAF family (88 loci) is about three times the assembled value (2.8-3.7 in five
  libraries; 2.4-3.3 without repeat-annotated loci); genes of other large families are at 2.0-2.7 and genes in general
  at 1.1-1.25. Between 49 and 67 % of OAF loci are at >= 1.5 times single-copy depth, against 37-46 % of genes of large
  orthogroups (ratio 1.36, bootstrap 1.06-1.67, three Illumina libraries)." TSOL18 and TSOL16 are examples of a
  family-wide collapse. Never "gene number".
* "A 21-mer spectrum of the complete Peruvian library gives a genome of 245-253 Mb (GenomeScope2 247-249 Mb,
  heterozygosity 0.03-0.08 %), against 122 Mb assembled and 190-236 Mb implied by mapping; 92-94 % of the excess depth
  lies in unannotated or repeat sequence."

**Cross-species**
* "The unit (5,363 bp in *T. solium*, 5,366 bp in *T. multiceps*; 88 % identity over its full length, the same unit
  end) and its neighbouring sequence are conserved between the two species: a repeated 18K unit predates their
  divergence."
* "Long reads of the assembled *T. multiceps* isolate carry up to six consecutive head-to-tail units on single
  molecules; reads support one arm of the assembled two-arm structure (one version of the arm-specific sequence), and
  give about 5-8 array units per haploid genome (long-read depth 5.3-6.0, short-read 25-mers 5.8-7.8) against ten
  assembled."
* "In both species the array is bracketed by flank-homologous sequence in inverted orientation and carries inverted
  unit-end material, at different positions of the unit; the inverted arrangements are not shown to be homologous."
* "Multi-copy 18K genes are not peculiar to *T. solium*: about 5-6 unit copies in *T. saginata* and about 14-16 in
  *T. asiatica* (two libraries and two methods each; one and three assembled)." 16K: multi-copy in both.
* "Assembled locus counts understate the family's sequence by about 1.1 (*T. multiceps*), 1.6 (*T. saginata*), 2.1
  (*T. asiatica*) and 3.6 times (*T. solium*)": no comparison of family size between species from assemblies.
* "Of the two published TSA18 forms of *T. saginata*, only one is present in the reads of the sequenced isolate; the
  two forms are therefore not copies within that sample, and whether they are alleles or isolate-specific copies is
  open." The idea that isolate surveys mistook copies for alleles stays a hypothesis (supported for H69Y and TSOL16B in
  *T. solium* only in the sense that those differences are between copies).
* *T. hydatigena*: "715 OAF loci in the assembly; reads of the sequenced isolate support 0.96 of their sequence, and
  about a quarter of the loci are at half depth (one haplotype)". Main text may say "present"; the total only with this
  qualifier. *T. pisiformis* and *T. crassiceps* totals remain untested and should not be quoted.
* A genomic Southern blot showing one band is compatible with several copies: 16 of 40 common 6-cutters cut the unit
  once.

## 5. What remains unresolvable with public data

* 4 versus 5 complete TSOL18 units; equality of copy number between genotypes; the split of units between the two
  arms; which flank continuation belongs to which arm; the complete spacer sequence; two unexplained residuals of the
  compatible model (spacer-end split reads below the k-mer value; body x partial-end pairs 1.8 times the prediction).
* Arrangement and unit of the TSOL16 duplication; phase of any full gene.
* Whether Y69 / the TSOL16B-type / the TSO45-3A/5A-type copy are absent or under-sampled where not seen (12-13
  fragments); the 29-fold TSOL18 unit excess of the Zambian genomic run.
* Individual copy numbers within 14 multi-mapping groups (40 of 126 final loci); TSO45-type L119 group and L011 differ
  by about one copy between depth and 25-mers.
* *T. multiceps*: exact unit number per molecule (no read spans the array); a 1.6-1.8-fold long-read / short-read
  difference in four copy-specific spacer windows and a short-read excess in 7 of 54 bins of the unit.
* *T. saginata*, *T. asiatica*: arrangement of the 18K copies (no junction census; "head to tail" is not claimed);
  number of worms per BioSample.
* *T. hydatigena*: whether half-depth loci are presence/absence variants or divergent alleles.
* Copies below ~85-90 % identity to an assembled locus are invisible to both methods.

## 6. Schema and semantic changes to existing outputs

| file | change |
|---|---|
| `SUMMARY.md` | rewritten; round-1 text in `superseded_round1/SUMMARY.round1.md` |
| `family_dosage.tsv` | regenerated on the frozen final loci; group keys renamed (`all_OAF_71...` -> `all_OAF_88`, `oncA_like` -> `oncA_like_38`, `tier1_named_core_10` -> `tier_named_core`, `OAF_modelled` -> `tier_modelled`, `OAF_complete_models` / `tier2_complete_models_15` -> `tier_complete_models`, `OAF_ORF_only_fragments` -> `tier_orf_only_fragments`, `mmg90_NN` -> `r2mmg90_NN`); new classes and repeat sets. `16_cross_library.py` still writes the round-0 version: `55_dosage_final_loci.py` must run after it |
| `locus_depth_copy_number.tsv` | `p_emp_*`, `z_*` removed; `null_quantile_*` added (mid-rank quantile in the matched null) |
| `gene_ratio_context.tsv` | two test columns removed; `diff_frac_ge1_5_vs_all_genes`, `ratio_frac_ge1_5_vs_all_genes` added; its family rows are still the round-0 list (use `r2_family_dosage_classes.tsv`) |
| `psv_vs_depth.tsv`, `library_offset_checks.tsv` | p removed, rho kept |
| `variants_family_loci.tsv`, `isolate_genotypes.tsv`, `named_antigen_site_matrix.tsv` | Fisher columns removed; `site_af_shift_mex_vs_peru` now a descriptive rule (151 sites; was 143) |
| `published_variant_read_support.tsv` | 14 egg-library columns added; `read_verdict` reworded, old text in `read_verdict_round1`; `r2_note` added |
| `depth_headlines.md`, `variants_family_headlines.md` | sentences with test statistics edited; originals in `superseded_round1/` |
| not regenerated, superseded in part | `targets.tsv`, `copy_number_cross_library.tsv` (family rows = round-0 list; target name `UNIT|TSOL18_tandem_unit|...` kept as an identifier only), `af_depth_compatibility.tsv` (integer-compatibility columns), `tandem_junction_evidence.tsv`, `family_multimap_groups.tsv`, `fig_copy_number_overview.*`, `fig_read_depth_loci` panel (a) label; all listed with replacements in `r2_superseded_files.tsv` |
| family-locus VARIANT tables | still cover the round-0 regions (71 loci, 66 of them final): the 22 round-1 additions have dosage but no variant table (stated in `SUMMARY.md` section 9) |

Environment `adhesome-reads`: no package added; the explicit list is byte-identical to `workflow/12_reads/` and `envs/`.
`entrez-direct` is in the environment and was not used; all requests were plain curl / SRA Data Locator with a generic
user agent (one GenBank record, X98577.1, fetched by plain curl).

## 7. Redone because of the restart (2026-12-12 17:53)

State at the kill: the locus census, variant counts, joint likelihood, cross-species unit, PacBio test and
cross-species copy number were complete on disk; the dosage / k-mer / spectra agent and the *T. hydatigena* /
reconciliation agent were running.

* Integrity check of everything written after 17:30 (gzip -t, samtools quickcheck, row and field counts): all BAMs and
  count dumps intact; `data/reads/r2_kmer/asm.k21.dump.tsv.gz` truncated -> deleted and regenerated.
* The four 25-mer result tables written at 17:52 rested on incomplete counts (1,493 target 25-mers added after two
  libraries had been counted): missing k-mers counted, all four tables regenerated.
* `76_tmul_reconcile.py` (mid-edit at the kill; numbers typed into strings) rewritten in stages; its four outputs
  deleted and regenerated; the recomputed spacer and unit numbers equal the earlier ones, the architecture table
  changed (the *T. saginata* flank is colinear, not inverted).
* compleasm on *T. hydatigena* (killed in miniprot) deleted and re-run detached (6,541 s).
* The first empirical-p rename (`null_tail_fraction_*`) was still an empirical p: replaced by `null_quantile_*` through
  a real re-run of script 12.
* All 21-mer spectra, GenomeScope, the *T. hydatigena* self-alignment and k-mer analysis had not started and were run
  as detached, resumable units (`adhesome-reads-k21`, `-thyd-compleasm`, `-thyd-selfalign`, `-thyd-selfalign-c`,
  `-thyd-kmer`, `-tmul-probe2`, `-tmul-main`); the spectra job waited 2 h 20 min for the single RAM token and was
  relaunched twice after bugs caught by its own checks.
* Scripts 55, 57, 58-summary, 59, 76 and 90 were each run twice with md5-identical outputs.
* The production search (`adhesome-search`), `data/search/` and `data/loci/` were not touched.

## 8. Failed, substituted, unverified

* GenomeScope2 cannot be fitted to the 11x mate-pair subsample and is unreliable for the 20x GC-biased GA IIx library;
  only the complete Peruvian run gives a usable fit (reported as such).
* No transposon classes in the collapsed-composition table (RepeatMasker not installed; RepeatModeler2 excluded by
  ruling).
* The *T. multiceps* positive control does not decide by copy number alone (Illumina 7.4-8.8 lies between long reads
  and assembly); the decision comes from arm-specific sequence. "About 5-8" is the lead's wording for the table range
  5.3-7.8 (the agent's note says "about 6-8").
* *T. asiatica* has the strongest GC slope of the comparator libraries (fold 1.34-1.37, inside the pre-set limit); its
  18K profile varies along the unit (100-bp bins 4.8-31.5), so "14-16" is a median with a wide null-scaled interval
  (10.8-20.4).
* Mitochondrial controls exist for *T. multiceps* only (the other two assemblies lack a mitochondrion).
* Published genome sizes and the vaccine-construct residue are quoted from referees / GenBank records, not checked
  against the papers.
* Three small numbers exist only in notes, not in a table (listed in `r2_consistency_report.tsv`): the split of body x
  partial-end pairs, three mate positions, and the 5e-5 maximum difference (0.0000 at the table's 4 decimals).
* Not verified by the lead beyond reading tables and notes: *T. hydatigena* self-alignment blocks, the Zambian-library
  characterisation, the TSO45-type site table, the GenBank classes.

## 9. For other teams

* Integration (WP2-D): repoint `workflow/11_integration/08_key_numbers.py` to the new `family_dosage.tsv` group keys
  (`tier_complete_models`, `tier_modelled`, `all_OAF_88`, `oncA_like_38`; `sample_id == ACROSS_LIBRARIES`,
  `repeat_set == 'all loci'`); withdraw `readcn_tsol18_unit_compatible_N_all_libraries` and the three
  `readcn_oaf_round0_list__*` keys; `readcn_gene_frac_ge1_5__oaf_loci` / `__oncA_like` should read
  `r2_family_dosage_classes.tsv`; mapping in `r2_old_vs_new_headline_numbers.tsv`. Add step 55 (after 16) and 90-92 to
  `workflow/regenerate_steps.tsv`. `SUMMARY.md` has no registered claims yet for the strict lint.
* Figures: data and intended panels in `r2_fig_data_index.tsv`. Locus figure: depth per 200 bp and library, GC,
  junction arcs with copies, variant fractions, gene model, schematic of the compatible model labelled "compatible, not
  resolved"; alignment panel to *T. multiceps* with the assembled second arm drawn as "not supported by reads"
  (`read_support` column). Copy-number figure: depth and 25-mer estimates side by side per library
  (`r2_copy_number_inputs.tsv`), GA IIx marked, no integer; variant fractions in all nine libraries
  (`r2_fig_variant_fractions.tsv`); unit period in both species. `fig_copy_number_overview.*` of round 1 shows the
  round-0 list and must not be reused.
* Member table / module 10: new rows for Y69, TSOL16B-type and TSO45 forms per library are in
  `r2_variant_counts_summary.tsv`; the statement on TSO45-3A/5A changes.
* Disk: raw downloads deleted (logged); new kept data about 11 GB (`data/reads/r2_*` 6 GB, `data/reads_xspecies/` 4.8 GB).
