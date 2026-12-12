#!/usr/bin/env python3
"""Builds points.tsv (Reviewer 1, round 2). Edit the list, re-run."""
import csv, pathlib
H=['id','severity','category','location','issue','requested_action','expected_benefit','effort_estimate','needs_new_data','must_fix_before_writing']
P=[]
def p(sev,cat,loc,issue,act,ben,eff,new,must):
    P.append(['S1-%02d'%(len(P)+1),sev,cat,loc,' '.join(issue.split()),' '.join(act.split()),' '.join(ben.split()),eff,new,must])

# ---------------- read-based headline ----------------
p('major','unsupported claim','SYNTHESIS §1 (headline, row d), F7; results/read_based/tandem_junction_evidence.tsv, af_depth_compatibility.tsv',
  '''"TSOL18 sits in a head-to-tail tandem array ... integer copy number 5" describes a single array of five 5,363-bp units. Head-to-tail junction reads are real
  (I recounted them), but the same BAMs and a mapping-free k-mer count show a more complex locus: (i) at the unit end, junction reads (unit end -> unit start) outnumber
  reads continuing into the assembled flank by only 1.2:1 (GA IIx, 75:64) to 2.5:1 (Peru PE, 69:28); a single 5-copy array with one flank predicts 4:1; (ii) the flank
  5.4-18.1 kb is itself at ~2 copies (k-mers 2.2-2.3 in Peru PE; 2.2-3.5 in GA IIx) and the unit->flank junction is present ~2x per haploid genome; (iii) there are two
  reproducible inverted junctions joining the flank to the inside of the unit (flank 10,749 reversed | unit 4,610; flank 9,204 reversed | unit 5,061), each at ~1 copy per
  haploid genome in the Peruvian library and ~2 / ~1.2 in the Mexican GA IIx library, seen from both strands in both libraries; (iv) the last ~750 bp of the unit
  (4,600-5,363) is at 6.2 copies against 4.3-4.8 for the rest of the unit (Peru PE k-mers); (v) no read enters the unit start from a non-unit sequence (0 of 77 left-clipped
  reads in the two paired-end libraries), i.e. the array has no simple upstream flank. The assembled contig carries an N at each of the three positions where copies diverge (4,610, 5,061, 5,364): its consensus is a
  mosaic. The integer model "N copies of the whole unit" is therefore misspecified.''',
  '''Replace the single-array statement by what the reads show: ">= 4 head-to-tail junctions of a 5,363-bp unit per haploid genome, at least two unit-to-flank ends, and
  inverted flank-unit junctions; total TSOL18 CDS dosage 4-5 (Peruvian genotype 1) to ~8 (Mexican GA IIx library)". Add a locus figure: depth per 200 bp along
  contig_01408 for each library, all clip clusters with their partner positions and orientation, and per-junction copy number from junction-spanning k-mers
  (prototype in reviews/round2/reviewer1/verification/: 07_junction_kmers.py, junction_kmer_counts.txt, depth_clip_profile.txt). State explicitly which structural models are
  compatible (the simplest fit to the Peruvian counts is two blocks of head-to-tail units, each starting with a partial unit preceded by inverted flank sequence and ending
  in a copy of the flank; a palindrome as in T. multiceps, see S1-05, is the alternative) and that the order cannot be resolved without long reads.''',
  'The headline survives (multi-copy, head-to-tail junctions) but stops claiming an arrangement the reads contradict; the figure becomes the strongest single panel of the paper.',
  '1 day (scripts exist; ~10 min compute per library)','no','yes')

p('major','unsupported claim','SYNTHESIS §1 row d, F7 ("integer N compatible with every library: 5"; "4.5 (4.0-6.5)"); results/read_based/af_depth_compatibility.tsv, depth_headlines.md §3',
  '''"N = 5 fits every library" is the intersection of five wide intervals, not an estimate, and the upper end of the range (6.5; CDS 8.0) comes from one library that is
  demonstrably biased at this locus. Per-library best fits are 4:1 (Peru PE, both Mexican 454 libraries), 6:2 (Peru MP) and 8:2 (Mexico GA IIx). My mapping-free 25-mer
  counts reproduce the per-library values: Peru PE unit 4.50 (IQR 4.1-5.1; flat along the unit, 4.3-4.8 per kb), Y69 k-mers 1.1 copies and H69 2.8 (sum 3.9); GA IIx unit
  7.3 but 4.6 in the first 500 bp and 8.4-8.8 over the CDS. The GA IIx excess is therefore in the reads, not in the mapping - and it is probably technical: along contig_01408 the
  GA IIx / Peru PE depth ratio follows local GC content (500-bp windows, Spearman rho = 0.66, n = 36; in the flank alone, where copy number cannot confound it, rho = 0.63,
  n = 26, P = 5e-4; ratio 0.8-1.05 at 40-41 % GC, 1.8-2.0 at 49-50 % GC; within the ten unit windows rho = 0.45, not significant); no breakpoint accompanies the two-fold
  rise inside the unit (4.2 in the first 500 bp, 8.1-8.8 at 1-3 kb); and junction k-mers are inflated by the same region-specific factor as their neighbours (inverted
  junction at 4,610: 0.9 vs 2.0 copies; unit interior: 4.2 vs 9.3). This bears on the "unexplained 1.3x GA IIx offset": the genome-wide GC correction, fitted on
  single-copy windows, does not remove a GC-linked excess at this locus. Without GA IIx the libraries give 4.0-5.7. The pooled Peruvian Y69 fraction (44/159 = 0.28) fits one copy in four (P = 0.46)
  better than one in five (P = 0.02). Peruvian genotype 2 (SRR644531) has 0 of 15 Y69 reads (P = 0.013 for one copy in four; counts recomputed: 53/239, 22/79, 22/80,
  8/34, 6/20, 0/15), so copy content may differ between isolates.''',
  '''Report TSOL18 as "4-5 complete units per haploid genome (four libraries; best-supported composition in the Peruvian genotype: three H69 copies and one Y69 copy),
  plus partial copies of the unit end (S1-01)". Drop "integer N = 5" and the 6.5 / 8.0 upper values, or show them as the GA IIx library with the GC diagnostic beside
  them. Apply the same diagnostic (ratio of libraries against local GC within the locus; a copy-number step must have a junction) to TSOL16 and the other loci where GA IIx
  is the high outlier (L047, L014, L111). Add the k-mer estimate as a second, mapping-free method for all interpretable libraries. State that Y69 was not found in the
  third genotype.''',
  'A tighter, defensible number (4-5 instead of 4.0-6.5), an explanation for the GA IIx offset at the headline locus, and no claim that a referee with the BAMs can refute.',
  '1 day','no','yes')

p('major','missing control','F7; workflow/12_reads (no assembly-free analysis: team_reads.md "Assembly-free analysis. None was done.")',
  '''The copy-number, genome-size and homozygosity statements all rest on mapping to a collapsed 122-Mb assembly with GC correction and a BUSCO baseline. No assembly-free
  check was made although the trimmed reads are on disk. I ran a targeted one (jellyfish, k = 25, 135,116 BUSCO-CDS k-mers unique in the assembly as baseline): Peru PE
  TSOL18 unit 4.50, TSOL16 contig 4.19, Tso31 1.00, flank 2.2-2.3; GA IIx 7.3 / 5.4 / 0.86. These agree with the mapping-based values (4.53 / 4.10 / 1.04; 6.47 / 5.05 /
  1.05), so multi-mapping, GC correction and the aligner are not the source of the result. What has not been done is the whole-spectrum analysis.''',
  '''Decisive analyses, in this order: (a) targeted k-mer copy number for every OAF / oncA-like locus and the three control classes in all five libraries (extend my
  prototype; report beside the depth ratio; discordant loci flagged); (b) full 21-mer spectrum of host-filtered reads of SRR524725 and SRR646564 (+SRR650708) ->
  GenomeScope2 (haploid/"homozygous diploid" model): genome size, repeat fraction, and presence/absence of a heterozygous half-coverage peak; (c) the same spectrum compared
  with the assembly (KAT/Merqury-style copy-number spectrum: fraction of read k-mers at 2x, 3x, >= 4x that occur once in the assembly) = the assembly-free version of
  "15-17 % collapsed"; (d) k-mer multiplicity of the diagnostic PSV k-mers (Y69/H69; TSOL16 T37M/Y38H) and of each junction. (b)+(c) decide whether 190-236 Mb is right;
  (a)+(d) decide the per-locus numbers.''',
  'Makes the headline independent of the assembly and of the mapper; a referee will ask for exactly this.',
  '1-2 days; ~1 h compute at 4 threads; 20-40 GB RAM for the full spectra','no','yes')

p('major','framing','SYNTHESIS §1 row e, F7 ("copies, not alleles"); results/read_based/tsol16AB_distinguishing_positions.tsv, published_variant_read_support.tsv',
  '''"H69Y and TSOL16B are copies, not alleles" is supported as far as it goes (minor fraction 20-33 % in two unrelated homozygous genotypes; I reproduced the counts), but
  it is worded more strongly than the evidence: (i) Y69 is absent from the third genotype (0/15), so the Y69-bearing copy may itself be present/absent among isolates -
  a paralogous variant can also be a polymorphism; (ii) the published TSOL16B cDNA is not recovered: its third (synonymous) difference is in no read of any library, so the
  genome contains "a copy with the two coding differences of TSOL16B", not TSOL16B; (iii) the inference requires each library to be one homozygous genotype, which is itself
  inferred (S1-06); (iv) no published "isolate variation" study is actually re-examined, so the claim that such studies mistook copies for alleles is so far a hypothesis.''',
  '''Must fix = the wording; the literature test is strongly recommended, not required. Wording: "The H69Y and T37M/Y38H forms are paralogous sequence variants: each is carried by a minority of reads (20-33 %) in two unrelated homozygous genotypes; Y69 was
  not detected in a third (0/15 reads)". Then test the hypothesis on the literature cases at no wet-lab cost: (a) T. saginata TSA18 "two genotypes, 96 % identical, 21
  amino-acid differences" among 23 isolates (Gonzalez et al. 2011, Mol Biochem Parasitol 176:131): map the public T. saginata and T. asiatica reads to their 18K loci and
  ask whether both forms occur in a single worm at copy-like fractions; (b) list every GenBank TSOL18 / TSOL16 / TSO45 entry (Gauci et al. 2006 isolates; later PCR
  surveys) against the PSV catalogue (published_variant_read_support.tsv is the start).''',
  'Turns a plausible reinterpretation into a tested one, and extends it to the T. saginata vaccine antigen where the published "genotypes" are a live issue.',
  '2-3 days incl. download of 2 read sets (~20 GB)','yes (public reads of T. saginata / T. asiatica)','yes')

p('major','missing analysis','F4 ("T. multiceps ... copy number lies between 3 (block an artefact) and 12"), F7; results/antigen_family/type18_type16_array_structure.tsv',
  '''The two best observations of the study are not connected. The T. multiceps To18 loci are spaced 5,366 bp apart in two inverted arms of five (5 + 5 around a ~29-kb
  spacer); the T. solium read-defined unit is 5,363 bp. I aligned T. solium contig_01408 to the T. multiceps array region (minimap2 asm20): the unit (36-5,363) aligns
  colinearly over its full length at 88 % identity to nine T. multiceps units (five direct, four inverted; period 5,366 bp), and the T. solium flank (6.3-18.1 kb) aligns uniquely
  (MAPQ 60, 86 %) to the spacer between the two T. multiceps arms. So the tandem unit, its length and its neighbour are conserved between two Taenia species, the T. solium
  reads contain inverted junctions between that neighbour and the unit (S1-01), and the T. multiceps palindrome is unlikely to be a scaffolding artefact. The synthesis
  still treats the palindrome as possibly artefactual and says nothing can be concluded about the arrays.''',
  '''Must fix = the alignment figure and the text; the read test of the T. multiceps palindrome is strongly recommended. Add a cross-species locus comparison (dot plot / alignment figure of T. solium contig_01408 and contig ends 05389/05397 against T. multiceps LG5:18.17-18.27 Mb, and
  against the 18K loci of T. saginata, T. asiatica, T. crassiceps, T. pisiformis, T. hydatigena, H. taeniaeformis): unit length, identity, orientation, what flanks the
  array. Test the T. multiceps palindrome with the reads of that assembly (depth and junction/clip analysis at the two gap-bounded ends; SRA of PRJNA307624). State the
  result as: "an 18K array with a 5.36-kb unit predates the divergence of T. solium and T. multiceps". Then the 18K copy number in T. saginata / T. asiatica (assembled: 1 and
  2) needs the same read-depth check before any "one gene" statement about them (S1-16).''',
  'Converts two tentative observations into the first positional-homology result for a named vaccine antigen locus; replaces "3-12 copies, maybe an artefact".',
  '2-3 days; minutes of compute plus one read download','yes (T. multiceps reads; optional T. saginata / T. asiatica reads)','yes')

p('major','framing','F7 ("4 fixed differences", "fixed Mexico-vs-Peru differences 34.5 / Mb"); results/read_based/variants_genomewide_headlines.md',
  '''Population-genetic wording. (i) "Fixed differences between Mexican and Peruvian material" implies fixation between populations; the data are one homozygous genotype per
  country (and the Peruvian libraries are the same genotype), so these are homozygous differences between two lines: d_xy = 3.4-3.5e-5 per bp, n = 2. The team's own
  result that two Mexican TsM genotypes differ at ~2e-5 shows the figure is not geographic. (ii) No false-negative rate is given for the filter cascade (callable 59-75 % of
  the assembly; collapsed 19 % excluded), so 34.5 / Mb is a lower bound on callable single-copy sequence, not a genome-wide diversity. (iii) "Each library is a single
  homozygous genotype" is the expectation for a self-fertilising hermaphrodite whose cysts are clonal expansions of single zygotes (cysts carry the genotype of the parental
  tapeworm: Pajuelo et al. 2017, PLoS NTD 11:e0006087) - it should be presented as confirming near-complete inbreeding, and the alternative (a pool of identical siblings)
  is already conceded; but near-zero heterozygosity also removes the usual internal control (allele balance at heterozygous SNPs) for the depth-based copy numbers.
  (iv) "none coding at family loci" has no power: the team states that about one coding difference was expected.''',
  '''Must fix = wording; the sensitivity estimate is recommended. Reword to "homozygous differences between the two sequenced genotypes (3.4e-5 per bp of callable single-copy sequence; two Mexican genotypes differ at ~2e-5)"; give
  the sensitivity of the call set from simulated homozygous SNVs spiked into the reads (or from the two Peruvian libraries: fraction of sites called in one that are
  callable and called in the other); give the expected number of coding differences at family loci beside the observed 0; cite the selfing literature (S1-27). Do not use
  "diversity", "population" or "fixed".''',
  'Pre-empts the standard objections of a population geneticist; no result changes.',
  '0.5-1 day','no','yes')

p('major','missing control','F7 ("reads imply a nuclear genome of 190-236 Mb"; "15.0-17.2 % at >= 1.5x"); results/read_based/collapsed_summary.tsv',
  '''The genome-size implication is stated without external context or composition. (i) It is in line with, and should be compared to, the published estimates: 270 Mb by
  cytofluorometry of isolated nuclei and 251 Mb by a probabilistic calculation from genomic clones and ESTs (Aguilar-Diaz et al. 2006, Parasitol Int 55:S127; C-value
  0.28 pg in the Animal Genome Size Database) against 122 Mb assembled (Tsai et al. 2013). The read-based figure sits between the two, which supports it, but the gap to
  251-270 Mb (copies too diverged to map, unassembled satellite, or an overestimate by cytometry) should be discussed. (ii) What the collapsed 15-17 % consists of is not
  reported: ~20 Mb of windows carry ~100 Mb of excess depth (mean ~6x), i.e. mostly high-copy repeats. Without the split into transposons / satellites / rDNA /
  mitochondrial-like / gene families, "the assembly is collapsed generally" cannot be compared with "the family is collapsed". (iii) Alternative explanations are not laid
  out: organellar and NUMT sequence and rDNA were masked (good); host DNA is in the Peruvian libraries (does any collapsed window attract pig reads?); somatic
  amplification or endoreduplication in cyst tissue cannot be excluded with cyst-only DNA (all five depth-usable libraries contain pig DNA; the adult-derived libraries
  are unusable or too uneven for depth); haplotype duplication is excluded by
  homozygosity; contamination by another taeniid is excluded by the mitochondrial genomes.''',
  '''Add one table: collapsed sequence by annotation class (RepeatMasker class, rDNA, mito-like, single-exon/TE-like genes, multi-copy gene families, OAF, oncA-like, other)
  with Mb in the assembly and Mb implied by depth, per library. Add the published genome-size estimates and the GenomeScope result (S1-03, analysis b). List the alternative
  explanations and the evidence against each in one paragraph; move "somatic amplification cannot be excluded" to Limitations.''',
  'Places the genome-size claim in the literature and shows that the family signal is not a by-product of repeat collapse.',
  '1 day','no','yes')

# ---------------- family definition ----------------
p('major','unsupported claim','F2 (floor 32 bits = join level 31.8); workflow/10_antigen_family/r1_family_rule.tsv; fn3_group_discreteness.tsv',
  '''The boundary of the family towards the non-taeniid cestodes is decided by one bridging unit, i.e. by single-linkage chaining. The 31.8-bit join level is the edge
  H. taeniaeformis TTAC_0001142401 (103-aa model, unit 3-93) -- human COL14A1. That H. taeniaeformis unit is itself NOT an OAF unit under the authors' rule (best OAF 41.1,
  best generic 31.7, margin 9.4 < 10: "unassigned"). I recomputed the minimax join levels on unit_edges.tsv.gz: with all units the value 31.8 is reproduced; with that single
  unit removed, the first outside unit to join the OAF prototype component is the M. corti unit MCU_013283/39-130 (via T. solium TsM_000383800, 29.8 bits), before any
  non-cestode unit (<= 29.6 bits). The "outgroup-free component" would then contain a Mesocestoides unit and the floor would be 30, not 32. So "0 non-taeniid units in the
  component" and "a non-cestode unit joins before any M. corti unit" both hinge on one fragmentary gene model, and the M. corti candidates (29.3 and 28.4 bits, margins 12.2
  and 10.6, i.e. they pass the margin criterion) are excluded by 2.7 bits.''',
  '''(a) Report the join levels as a band, not a point: generic FnIII and the M. corti small secreted proteins approach the family at 28-32 bits; the named types join each
  other at 55-81 bits; 437 of 449 proteome OAF units score >= 40 bits. (b) Make the reference class a fixed point of the rule (units the rule itself rejects cannot be
  bridges) or use average/complete linkage or MCL for the class and keep single linkage as a sensitivity analysis; give the table of join levels under leave-one-bridge-out
  (my script: verification/08_bottleneck_sensitivity.py). (c) State in F2 that membership of the M. corti group is undecided by sequence, instead of "not detected"
  alone; decide it by structure, gene architecture and position (S1-13).''',
  'The family definition no longer depends on one unit; the absence statement is worded at the level the data support.',
  '1 day','no','yes')

p('major','missing control','F2 ("zero false positives ... hold by construction"); results/antigen_family/detection_limit.tsv (frozen_rule_false_positive)',
  '''There is still no independent specificity estimate. The 0/2,194 generic FnIII units are the units that set the floor; reversed and shuffled units test composition only.
  Independent negatives exist on disk and were not used: the five outgroup gene sets of the depletion analysis (three lophotrochozoans, G. salaris, F. hepatica), and the
  non-cestode species can be held out one at a time.''',
  '''(a) Leave-one-non-cestode-species-out: recompute L_OAF and the floor without species X, classify the units of X, count OAF calls (5 runs). (b) Run the unit catalogue and
  the frozen rule on the five outgroup gene sets (never used for calibration): report calls, best OAF score and margin distribution. (c) Report specificity against cestode
  generic FnIII separately (H. microstoma, M. corti, H. diminuta, H. nana generic units), since that is the relevant background. Give the result as n false calls / n units
  with an upper 95 % bound, and delete "zero false positives" from the summary table if it stays by-construction.''',
  'An honest specificity number in place of a tautology.',
  '0.5-1 day; < 1 h compute','no','yes')

p('major','methods-description','SYNTHESIS §1 ("predicted recall 0.051"), F2; results/antigen_family/detection_limit.tsv, divergence_reference_points.tsv; 34_simulate_divergence.py',
  '''The recall extrapolation is reasonable in design but is quoted as a point value that it cannot bear. (i) The 6.47x rate is the median of 20 within-genus pairs from 7
  species pairs (range 2.4-18.6; cross-genus EG95 pairs give 17.5x; 18K 14.9x from 2 pairs); orthology within the named types is assumed (their positional orthology
  "cannot be tested") and hidden paralogy or gene conversion in arrays inflates or deflates distances; ratios are taken at genome-wide distances as low as 0.02, where one
  substitution changes the ratio. (ii) The authors' own interval for the prediction is 0.004-0.29 (and 0-0.23 across rate bases); "0.051" alone suggests precision.
  (iii) The simulation (LG + G4 with alpha fixed at 1, rate categories assigned at random to sites, 3 % indels) is not checked against data: real units keep their
  conserved core positions, so real recall at a given mean distance may be higher than simulated. The empirical counterpart exists (leave-one-genus-out recall 0.87-0.98
  at the Taenia-Echinococcus distance) but the two are not put on one axis. (iv) The extrapolation assumes a constant relative rate over a 3.2-fold deeper split.''',
  '''Must fix = (a) and (c); (b) is recommended. (a) Quote the prediction as "below about 0.3 (central estimate 0.05)" everywhere, with the rate range. (b) Calibrate the simulator: for real cross-genus and
  cross-species OAF pairs, plot rule score against ML distance and overlay simulated pairs at the same distances; estimate alpha and the invariant fraction from the
  family alignment and re-run if they differ from alpha = 1. (c) State the four assumptions in Methods. The qualitative conclusion ("the searches cannot exclude a
  homologue that diverged at the family's rate") is accepted and does not depend on (b).''',
  'Keeps the honest conclusion, removes false precision, and shows the simulator is not systematically pessimistic.',
  '0.5-1 day','no','yes')

p('major','missing analysis','F2 / F4; results/antigen_family/synteny_outgroup_intervals.tsv (not cited in the synthesis)',
  '''The strongest evidence about absence outside Taeniidae is in the repository and is not used. For the three synteny groups that the synthesis counts as multi-genus
  (SG023 and SG129, shared by Taenia and Echinococcus with strong evidence; SG001, the 45W/Tso31 array, shared among Taenia species - see S1-28), the H. microstoma interval is bracketed by 10-15 anchors on a chromosome-level
  assembly (604 kb / 140 kb / 352 kb; 60 / 13 / 30 genes) and contains no gene with an FnIII-like signal, no small secreted gene of unknown type (0, 0 and 2 genes with a
  signal peptide at all) and no six-frame FnIII hit (best 0 / 0 / 11 bits). This is positional, largely similarity-independent evidence that the arrays are absent from
  the syntenic position in Hymenolepis. The synthesis reports only "absence not resolvable" from the recall model and never mentions it.''',
  '''Move this into F2: "at the three positions where taeniid genera share OAF arrays, the bracketed H. microstoma interval contains no candidate". Complete it cheaply:
  (a) list the interval genes without Pfam annotation and predict their structures (ESMFold; Foldseek against OAF units) so that a diverged homologue is excluded by fold,
  not by sequence; (b) add the chromosome-level H. diminuta assembly as a second outgroup interval; (c) say where the M. corti candidates lie relative to these intervals
  (they do not: no anchors or other positions - state it as the limitation of that assembly). Then the summary row b can read "not detected; absent from the syntenic
  intervals of H. microstoma for 3 of 3 shared arrays; a dispersed, diverged homologue cannot be excluded".''',
  'Upgrades the weakest headline row (b) from "not resolvable" to a positive, defensible statement about origin within or at the base of Taeniidae.',
  '1-2 days; structure prediction of < 150 proteins','no','yes')

p('major','framing','F2 ("the OAF is monophyletic in 4 of 7 tree runs"), F4; results/antigen_family/phylogeny_r1_clade_stability.tsv',
  '''OAF monophyly in 4 of 7 runs is a non-result and should not appear in the evidence for or against discreteness. In the three failing runs the "foreign" tips are two
  units of oncA-like/mixed proteins (FAMSA runs) and, in the MUSCLE gt50 run, 27 units including two human titin domains - a tree of 518 tips on 91-101 columns with 1,041
  free parameters and tree length ~190 cannot place the root of a 405-tip group. What the phylogeny does deliver is under-reported: 56 bipartitions are recovered in all
  seven runs with high support. Their taxonomic composition (how many contain more than one species, more than one genus; which named types) is the phylogenetic result on
  subfamily age, and it is not tabulated in the synthesis. Three "stable reference clades" of thirteen is a statement about the authors' predefined clades, not about the
  family.''',
  '''Delete the monophyly count from F2 and the summary table (or state "the tree does not resolve the position of the family relative to other FnIII units"). In F4, report
  the stable bipartitions by composition: n with >= 2 Taenia species; n with Taenia + Hydatigera; n with Taenia + Echinococcus; n species-specific; and for each the named
  type and synteny group where known. Name subfamilies only from these (R1-21). One figure: tree collapsed to stable clades, coloured by genus, with synteny-group labels.''',
  'The phylogeny section states what is robust (cross-genus subfamilies) instead of what is not.',
  '1 day','no','yes')

p('major','missing analysis','§9 round-2 plan (R1-20 / R2-51); results/antigen_family/nontaeniid_OAF_like_candidates.tsv',
  '''Structure-based evidence is still absent, and after round 1 it is the only analysis that can decide the three open family questions: (i) are the M. corti candidates
  (MCU_013283, MCU_000941, MCU_014664, MCU_005639/5641, MCU_013220; 14-29 bits; three with a signal peptide; two adjacent; one next to an oncA-like gene) members of the
  family; (ii) are OAF and oncA-like units one structural family or two; (iii) does the OAF unit have features (strand topology, the disulphide, C-terminal extension, loop
  lengths) that separate it from generic FnIII domains of cestodes and hosts.''',
  '''Required before writing. ESMFold (or AlphaFold where available) for: all de-replicated OAF units and full proteins of named types (~470), oncA-like units (~270), a
  matched sample of cestode and host generic FnIII units (~500), the M. corti and H. microstoma candidates and interval genes (S1-11), mixed-architecture proteins. Foldseek
  all-vs-all (TM-score and E-value), clustering at several thresholds, DALI-like Z-scores for the candidates against family centroids; report pLDDT and discard units < 70.
  Pre-register the decision rule (e.g. candidate is a member if its best structural hits are OAF units with TM >= 0.6 and it clusters with OAF at the threshold where
  generic FnIII separates). Expect and state the limitation: all FnIII domains share a fold, so the test is relative similarity, as in the sequence rule.''',
  'Decides "taeniid-specific" vs "cestode family with fast-evolving taeniid branch", the main evolutionary claim of the paper.',
  '3-4 days; GPU < 3 h (free from 13 Dec)','no','yes')

p('major','unsupported claim','F3 ("Mixed genes ... carry OAF units N-terminal to oncA-like units"); results/antigen_family/oaf_oncA_mixed_architecture.tsv',
  '''The 24 mixed-architecture genes are the only link between the two groups ("linked by architecture") and none is verified as a single transcript. OAF and oncA-like genes
  lie next to each other in arrays (also in M. corti: MCU_013283 next to the oncA-like MCU_013284), so fused gene models of adjacent array members are the obvious
  alternative; conservation of the arrangement across species is equally expected if the genes are neighbours in a conserved order. The T. solium example TsM_000495600 has
  no spliced read. In favour of real genes: the arrangement OAF - generic - oncA - oncA(-oncA) recurs with similar lengths (474-857 aa) in four species annotated by
  different groups, and the N-terminal unit scores as a strong OAF unit (97-140 bits). If real, these receptor-like multi-FnIII proteins are the obvious candidate for the
  origin of the small antigens (or for a secondary fusion), and the synthesis does not ask that question.''',
  '''For each mixed gene: is there a spliced read or EST joining an OAF-unit exon to an oncA-unit exon (T. solium: 33 runs; T. multiceps, E. multilocularis, E. granulosus:
  the comparator RNA-seq already mapped for module 13; UniProt entry A0ACN2YQD6 - what evidence does it carry)? Report n verified / n contradicted / n untested. Until
  then write "gene models that combine both unit types (unverified; adjacent genes in arrays may be fused by annotation)". If verified, show where their OAF units fall among
  the stable clades (S1-12) and whether M. corti / H. microstoma members of OG0000011 have a comparable N-terminal unit (structure, S1-13). Must fix = the wording.''',
  'Removes a possible annotation artefact from the argument about the relationship of the two groups.',
  '1 day','no','yes')

p('major','wrong','F3 ("Species differences in family size are genome-wide"); results/orthology/large_family_share_focal_families.tsv',
  '''The share control does not support the sentence as worded. Against size-matched orthogroups the OAF count is 0.66-0.85x expectation in the other Taenia species and
  1.6x in T. solium, but 6.1x in H. taeniaeformis (percentile 98), 2.7x in E. multilocularis (percentile 92) and 1.9x in E. granulosus (percentile 90): relative to other
  large families the OAF is over-represented in Hydatigera and Echinococcus. Large families in general are 3-4 times smaller in Echinococcus than in Taenia, the OAF only
  ~2-4 times. The control therefore explains the T. solium deficit, not all species differences - and all of it is on assembled gene models, which the read analysis shows
  to be 2-3 times too few in T. solium.''',
  '''Reword: "The lower OAF count of T. solium follows its genome-wide deficit in large families (1.6x its expected share); in Echinococcus and Hydatigera the family is
  larger than size-matched families predict (1.9-6.1x)". Give all seven ratios with percentiles in the text or a table. Make no statement of relative family size between
  species unless assembly-free dosage is added (S1-16).''',
  'Text matches the table.',
  '1 h','no','yes')

p('major','missing analysis','§9 (R1-09 deferred); F2 loci table; F3',
  '''Assembly-free family dosage in comparator species is still missing, while the paper keeps cross-species tables of genes and loci (16-86 genes; 15-715 loci) that the
  T. solium read analysis has shown to be unreliable by a factor of 2-3. With the targeted k-mer method this is now cheap: per species, reads of the sequenced isolate,
  k-mers of its own OAF / oncA-like loci and BUSCO CDS, ratio of medians.''',
  '''Required if any cross-species size statement or the loci table stays in the main text; otherwise move the loci table to the supplement with the caveat in its title.
  Minimum set: T. saginata, T. asiatica, T. multiceps, E. multilocularis (reads of the assembled isolates), reporting (i) 18K and 16K copy number, (ii) summed family
  dosage / assembled count, (iii) fraction of the assembly at >= 1.5x. This also tests whether the ~5-copy 18K array is general in Taenia (S1-05).''',
  'The only route to a defensible cross-species statement; high value for the vaccine-antigen audience (copy number of the homologues of TSOL18 in T. saginata, T. multiceps).',
  '3-4 days; 60-100 GB download; ~2 h compute','yes (public reads)','no')

p('major','round1-not-resolved','F2 ("T. hydatigena (715; possible haplotigs untested)"); F4 T. multiceps palindrome; R1-11',
  '''Counts are quoted for assemblies whose duplication status is unknown: T. hydatigena with 2-3 times the loci of any other Taenia, T. multiceps To18 with 3-12 copies.
  Publishing 715 with "untested" in brackets invites the reader to use the number.''',
  '''Must fix = test or remove. T. hydatigena: self-alignment of the OAF-bearing scaffolds (purge_dups-style: are arrays present twice with > 97 % identity on different
  scaffolds?) costs an hour without reads; with reads, depth at the loci relative to BUSCO. T. multiceps: see S1-05. If not done, give only "present; arrays of up to n
  loci" for T. hydatigena and T. pisiformis and no totals.''',
  'No uninterpretable numbers in the main text.',
  '0.5 day (self-alignment) to 2 days (reads)','optional','yes')

p('major','data','F7 (family dosage "conditional on the round-0 locus list", C36); §10',
  '''The read-based family dosage (52 modelled loci, 19 fragments) and the "52-73 % elevated" figures are computed on the round-0 locus list, while every other number in
  the paper uses the round-1 unit rule (71 loci coincidentally, different sets). A headline number on a superseded membership list will not survive review. Also the
  Fisher test "p <= 2e-17 vs all genes" (depth_headlines.md) treats loci in the same collapsed array as independent.''',
  '''Re-join dosage tiers to the round-1 loci (tables are keyed on coordinates; cheap), report OAF-only / mixed / oncA-like separately, recompute the comparison with
  large-orthogroup genes, and drop the Fisher p value (or test at the level of contigs/arrays).''',
  'One membership definition throughout.',
  '0.5 day','no','yes')

# ---------------- minor ----------------
p('minor','methods-description','F2 discreteness ("752 / 750 / 709 of 756 OAF units at 35 / 40 / 50 bits")',
  '''Discreteness is argued with single-linkage components only. MCL at I = 1.4 already takes in two non-cestode units; average-linkage results exist but are not quoted.
  12 of 449 proteome OAF units have a best OAF score below 40 bits and 29 below 50 (16 of these in H. taeniaeformis, 8 in E. granulosus), so the weakly attached members are
  concentrated in the two most fragmented / most divergent gene sets.''',
  'Quote the average-linkage and MCL I = 2 / 4 results beside single linkage; give the per-species count of members below 40 and 50 bits and their integrity flags; say that these, not the named types, define the lower edge.',
  'Shows the boundary is soft only for fragments and divergent paralogues.','2 h','no','no')

p('minor','methods-description','F7 TSOL16 ("arrangement is not resolved"); data/reads/bam_family',
  '''For TSOL16 the reads do say something: clipped reads at both ends of contig_02541 do not continue into the contig (no head-to-tail junction of the 6.7-kb contig), and
  read pairs leave the contig to several others (contig_02522 with 75 / 196 pairs in the Peruvian / Mexican library; contigs 03498, 03187, 03405, 03471, 01496). The copies
  therefore sit in a duplicated segment larger than the contig with more than one flank, i.e. not a simple tandem of this contig.''',
  'Add the mate-link and clip table for contig_02541 and the depth of the linked contigs; state "multi-copy segment, not a head-to-tail repeat of the assembled contig; >= 2 distinct flanks".',
  'Symmetry with TSOL18; prevents readers from assuming a second tandem array.','0.5 day','no','no')

p('minor','framing','F8 (family-agnostic screen: "OAF superfamily ranks 1/351 ... strictest filter flags the OAF itself")',
  '''The rank depends on how the superfamily is drawn (the root orthogroup OG0000011 holds 76 OAF and 162-183 oncA-like genes; the strict superfamily holds 186 of 333 OAF
  genes) and the strictest transposon filter removes the family because a de novo repeat library has absorbed it. As written, a reader cannot tell whether "rank 1" is
  the OAF, the OAF plus oncA-like, or a merged component.''',
  'Give the rank for (a) OAF-only gene set, (b) oncA-like-only, (c) the union, under the two usable filters; drop the third filter from the summary and explain once that RepeatMasker-based filters are not applicable to tandemly amplified gene families; name the next three secretory groups.',
  'A ranking that can be read without the supplement.','2 h','no','no')

p('minor','framing','F1 (C-type lectin depletion call)',
  '''The retained call is acceptable, with two caveats to state: the monogenean has 24 C-type lectin genes, so the reduction maps to the cestode + trematode lineages, not to
  Neodermata or to parasitism; and Pfam-only counts in draft annotations of G. salaris and F. hepatica carry the same ascertainment problem as the ingroup (62-75 % recovery of
  InterPro-only members).''',
  'Word as "few C-type lectin genes in cestodes and trematodes (2-9) compared with a monogenean (24), a planarian (34) and lophotrochozoans (114-417)"; no "depletion in parasitic flatworms".',
  'Accurate polarity statement.','1 h','no','no')

p('minor','data','F2 (D. caninum contamination: 659 contigs, 2.5 Mb of T. multiceps sequence carrying all 5 OAF loci)',
  '''The finding is important for the absence statement and for other users of GCA_017562135.1, but the evidence shown is the family team's summary. A reader needs: identity
  of the 659 contigs to T. multiceps versus the D. caninum-T. multiceps genome-wide divergence, their GC and length distribution, whether single-copy genes on them
  duplicate D. caninum BUSCOs, and (if reads are public) their depth relative to the rest of the assembly.''',
  'One supplementary table and two sentences; report the contamination to NCBI; state that the D. caninum row of the absence table is after decontamination.',
  'Makes the claim checkable and useful to others.','0.5 day','optional (D. caninum reads)','no')

p('minor','missing analysis','§9 (R1-19 / R2-45 selection analysis, deferred)',
  '''Selection analysis: I no longer ask for it. The read analysis shows that the 18K and 16K "orthologue" sequences are consensus sequences of 4-5 collapsed copies carrying
  paralogous variants; dN/dS on such sequences measures paralogue mixing (the error behind the retracted EG95 positive-selection inference). Tso31 is the only named type
  shown to be single-copy.''',
  'Do not run site or branch-site tests on 18K / 16K / 45W. If a number is wanted, give pairwise dN/dS for Tso31 and for the single-copy OAF members with positional support, against the genome-wide distribution, as description. Say in the Discussion why selection tests are not valid on collapsed arrays.',
  'Saves a week and avoids a known artefact.','0 (omit) to 1 day','no','no')

p('minor','missing analysis','F9; §9 (locus-level family assignment; cross-assembly locus comparison; R1-29, R1-32)',
  '''These remain unfinished but matter little for the family paper: family-label precision of the generic locus caller is 6.3 % and it labels 38 of 50 found OAF loci as
  generic fn3, so per-family locus counts are rightly not reported. The reciprocal cross-assembly comparison would mainly re-describe assembly collapse (all four
  assemblies carry TSOL18 and TSOL16 as single loci).''',
  'For the paper: classify loci by the unit rule on the translated locus (already done for the OAF in module 10) and report F9 as a compact methods-validation paragraph. Reciprocal cross-assembly placement is optional; do not let the pending runs delay writing.',
  'Scope control.','0 (as is) to 2 days','no','no')

p('minor','framing','§7 / Discussion; novelty',
  '''Prior knowledge to cite where the claims are made: two closely related tsol16 genes were cloned from the genome (Gauci & Lightowlers 2003, Mol Biochem Parasitol
  127:193); TSOL18 was reported as conserved among isolates of different genotypes and origins (Gauci, Ito & Lightowlers 2006, Mol Biochem Parasitol 146:101; 10 isolates according to later citations - I could not read the paper) and among 6 further
  isolates (Gonzalez et al. 2011); the T. ovis 45W antigen belongs to a small multigene family of about six members (Waterkeyn et al. 1995, 1997); draft assemblies fail to
  represent the EG95 family (Gauci et al. 2018, Parasitology 145:807) and a chromosome-scale genome resolved it (Korhonen et al. 2022, Commun Biol 5:199). The new elements
  here are the read-depth copy numbers for TSOL18/TSOL16, the 5.36-kb tandem unit and its conservation in T. multiceps, and the PSV interpretation of H69Y.''',
  'State novelty against these papers explicitly; check in the 2003 and 2006 full texts whether Southern blots were interpreted as single-copy for TSOL18 (a tandem array of identical units gives unit-length bands with most enzymes) and whether H69Y or T37M/Y38H were seen among isolates.',
  'Correct attribution; the copy-number claim is framed as resolving, not contradicting, the earlier work.','0.5 day reading','no','no')

p('minor','framing','F7 / Discussion (homozygosity)',
  '''The expectation of homozygosity should be argued from the biology and cited: obligate or near-obligate self-fertilisation of a usually solitary hermaphrodite; cysts as
  clonal larvae of single zygotes; microsatellite genotypes of cysts identical to the parental tapeworm in experimental infections (Pajuelo et al. 2017); low marker
  variability (Pajuelo et al. 2015; Campbell et al. 2006; Maravilla et al. 2003; Bobes et al. 2010 for RAPD variation within and between pigs).''',
  'Two sentences and the citations; say that the near-zero heterozygosity (2-4 per Mb, mostly PSVs) is to my knowledge the first genome-wide figure for T. solium and that it also removes heterozygous sites as an internal control.',
  'Pre-empts "is this a haploid artefact?" and claims a small novelty.','1 h','no','no')

p('minor','wrong','F4 ("3 of these carry OAF loci in more than a single genus (Taenia with Echinococcus or Hydatigera)"); results/antigen_family/synteny_groups.tsv; key synteny_groups_OAF_in_ge2_genera_positional',
  '''By the authors' own evidence rule (only strong / moderate / reference rows are positional evidence) the count is 2, not 3. SG023 and SG129 have strong rows in both
  Taenia and Echinococcus (12-14 shared anchors). In SG001 (the 45W/Tso31 array) the only non-Taenia row is H. taeniaeformis with evidence_strength "inherited" (2 shared
  anchors), and the Hydatigera row of SG129 is likewise "inherited". The key number counts a group as positional if any row is, and then counts genera over all rows.''',
  'Count genera only over rows with positional evidence: "2 groups with OAF loci in Taenia and Echinococcus; no positional evidence yet for Hydatigera; the 45W/Tso31 array is shared among Taenia species". Correct the key number and F4; the H. taeniaeformis assembly (20 loci, 146 ORF-only fragments) is too fragmented to place.',
  'Synteny statement matches its own evidence grades; no positional claim for the 45W/Tso31 array across genera.','1 h','no','yes')

out=pathlib.Path(__file__).with_name('points.tsv')
with open(out,'w',newline='') as f:
    w=csv.writer(f,delimiter='\t',lineterminator='\n'); w.writerow(H); w.writerows(P)
print(len(P),'points ->',out)
