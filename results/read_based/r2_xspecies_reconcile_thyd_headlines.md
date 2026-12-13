# Round 2, B2-hydatigena+reconciliation: T. multiceps PacBio vs Illumina, the 18K architecture across species, the T. hydatigena haplotig test - headline numbers

Scripts, commands, estimator definitions, the verdict rule (fixed before the counts) and column dictionaries:
`workflow/12_reads/README_r2_xspecies_reconcile_thyd.md`. Referee items S1-05, S2-05, S2-06, S1-17. No p-values,
q-values or z-scores. Copy numbers are per haploid genome and are given with the technology's single-copy null.
PacBio = Sequel subreads SRR6902695-97 (assembled isolate); Illumina = SRR3103080 (same BioSample).

## 1. T. multiceps: reconciling long and short reads (`r2_tmul_array_reconciliation.tsv`, `r2_tmul_spacer_copies.tsv`)

**Verdict on the T. multiceps positive control: accepted as passed** (positive_control_tmul = accepted_as_passed_with_caveat; orchestrator ruling 11, 2026-12-13).
Short-read 25-mer estimates (5.8-7.8 array units per haploid genome) agree with long-read depth from the assembled
isolate (5.3-6.0), and single molecules carry up to 6 consecutive head-to-tail units. Caveat, to be stated on the figure
/ legend and in the text: the assembly's ten units in two arms are not supported by reads, and each species rests on
two libraries (T. saginata and T. asiatica: two short-read runs each; T. multiceps: one short-read run and the PacBio
runs of the assembled isolate). Record: `r2_positive_control_verdict.tsv`; key `r2read_positive_control_tmul`.

### 1a. The spacer: "0.50 in PacBio vs 1.21 in Illumina" is explained by read placement among near-identical copies
* The 19-kb spacer after arm 1 (LG5:18,210,545-18,229,559, ending at gap 1) is NOT unique in the assembly: 15 of its 19
  1-kb windows have >= 1 other assembled copy at >= 0.97 identity (median 3 copies per window, up to 4): the outer
  inverted R copy left of arm 1 (LG5:18.152-18.172 Mb; 15 windows), the J+R after X1 (LG5:15.446-15.464 Mb; 9 windows)
  and tig00000413_pilon (5 windows, next to gap 1). Only 4 windows (LG5:18,210,497-18,214,496) have no copy >= 0.97
  (their other copies are 0.91-0.965 identical).
* PacBio reads PLACED at the spacer copy: 0.54 / 0.54 / 0.52 of single copy (MAPQ >= 0 / 1 / 20; null 0.78-1.24) - the
  earlier "0.50". The same reads summed over the copy and its >= 0.97 copies: **2.79 for 3 assembled copies = 0.96 per
  assembled copy**; assembly-independent probe coverage (all reads aligned to the J/R copies + 40 control windows only):
  2.84 (family) vs 0.55 at the spacer copy itself (control null 0.72-1.17). Baited reads re-mapped with secondaries:
  1.49 of single copy carry ONLY a secondary alignment at the spacer copy (their primary is another copy); any alignment
  2.12. The reads exist; they are placed at the other copies.
* Illumina: all 25-mers of the spacer 3.49 (assembly holds a median of 3 copies; 1.31 read copies per assembled copy);
  the spacer's own (assembly-unique) 25-mers **1.21** (n = 3,464; interval 0.89-1.80) - the earlier "1.21"; mapping 1.13
  at MAPQ >= 0 but 0.49 at MAPQ >= 20, family sum 3.56. So both technologies see ~3 copies of the spacer sequence and
  about one per assembled copy; the two quoted numbers measured different things (placement at one of three copies vs
  copy-specific variants).
* Depth ramp before gap 1: at the spacer copy PacBio falls from 0.72 (first 9 kb) to 0.38 (last 10 kb) and to 0.10 in the
  last kilobase, while the family sum stays at 2.9-4.1 per window over the last 6 kb (3-4 copies). Reads that continue
  past the assembled end of the spacer are placed at the outer copy / tig00000413_pilon, which continue where the inner
  copy is cut by gap 1 (barrier model r(d) gives r(1 kb) 0.09, r(5 kb) 0.40, r(10 kb) 0.67; depth / r(d) median 0.92,
  windows 0.75-1.90). Of 51 reads ending in the last 10.5 kb, 2 have >= 1 kb of read beyond the alignment (unaligned).
* Baseline definition: not the cause. Non-coding single-copy windows relative to the BUSCO-CDS baselines: PacBio 0.99,
  Illumina 1.077 (per-window Illumina / PacBio 1.05).
* Heterozygous structure: not supported - the copy-specific Illumina 25-mers are at 0.90-1.54 (median 1.35 in the 4
  spacer-specific windows; 1.21 pooled), not at 0.5.
* **Residual, not explained**: in the 4 spacer-specific windows PacBio gives 0.67-0.75 (probe2 0.73-0.81) and Illumina
  1.33-1.35 (25-mers; mapping 1.32 at MAPQ >= 20), a 1.8-fold difference (1.6-fold after the baseline offset). The family-
  level values differ by 1.2-1.3-fold (PacBio 0.96, Illumina 1.16-1.31 per assembled copy).

### 1b. Array units: one statement
| definition | PacBio | Illumina |
|---|---|---|
| all unit-like sequence, whole unit (unit-equivalents) | 8.15 aligned bases (7.81 median coverage; >= 0.80 identity 7.04); control null 0.73-1.19 -> 6.9-11.1 | 8.85 median / 8.89 mean 25-mer copies (null 0.67-1.36 -> 6.5-13.2) |
| unit positions 1-172 (+1 for the partial first unit A1-1) | 5.34 | 5.85 |
| head-to-tail junctions + 1 | 5.33 (221 junctions on reads; 51 per single copy) | 6.77 (179 spanning reads; 31 per single copy) |
| whole unit minus the single non-array copies | 5.81 (minus X1, X4, X2, X3); 5.97 (>= 0.80 hits, minus X1, X4) | 7.82 (minus X1, X4; X2/X3 0.89-0.91 identical share few 25-mers) |
| unit positions 173-1253 | 5.92 (>= 0.80 hits; 6.81 incl. X3) | 7.64 |
| mapping, "both arms" | (assembly-based depth, script 66: 5.42) | 7.37 = all unit-like 10.14 x assembled arm share 9.69/12.80 (7.68): not an independent array count |
* What explains part of the difference: (i) the baseline offset (Illumina non-coding windows 1.077 x the CDS baseline,
  PacBio 0.99): at the all-unit-like level the two agree after it (Illumina 8.89 / 1.077 = 8.25; PacBio 8.15 / 0.99 =
  8.21; profile ratio Illumina/PacBio median 1.08 over 54 bins); (ii) the mapping value 7.4 is the all-copy depth scaled
  by the assembly's arm share (MAPQ-0 reads are placed at random among identical copies); (iii) diverged copies: the
  PacBio probe counts X2 + X3 (1.27 unit-equivalents at 0.89-0.91 identity), the 25-mers do not.
* Tested and NOT the cause: GC (unit GC 0.475; expected Illumina single-copy ratio at that GC 1.00; per-bin
  Illumina/PacBio ratio vs GC r = 0.02); unit-only long reads lost by mapping (155 reads made of unit sequence: 155 have a
  genome alignment, 140 in the assembled array; the probe estimator uses all reads without bait or mapping anyway);
  unassembled partial copies with edges (0 soft-clip points and 0 outside mates at the excess bins).
* What remains: the Illumina excess sits in 7 of 54 100-bp bins (unit positions 1,901-2,400, 3,101-3,200,
  4,901-5,000; Illumina/PacBio 1.3-1.5) while PacBio follows the assembled composition as clean steps (4.3 / 6.8 / 7.9 /
  7.8 / 9.6 copies); mapped Illumina reads per bin follow the k-mer profile (r = 0.77), not the PacBio one (r = 0.13).
  This is a position-specific excess of the short-read library (or copies that leave no junction in the reads);
  **it is not explained further**.
* **Reconciled statement**: "about 5-8 array units per haploid genome (long-read depth 5.3-6.0 by four definitions;
  short-read k-mers 5.8-7.8 by three definitions, 5.4-7.3 on a non-coding baseline; short-read mapping 7.4, which is the
  all-copy depth 10.1 scaled by the assembly's share and not an independent count); >= 6 head-to-tail units on single
  molecules; the assembly's ten units in two arms are not supported: one J sequence (0 reads of the assembled J_arm1
  allele, 0 J_arm1-specific 25-mers)". All unit-like copies: 7.8-8.2 (PacBio) and 8.8-8.9 (Illumina 25-mers; 8.2 on a
  non-coding baseline).

## 2. Architecture of the 18K locus across species (`r2_xsp_18K_architecture_comparison.tsv`, figure data `r2_fig_xsp_18K_locus_alignment.tsv` + `.png`)
Read-supported T. multiceps structure (order along the direct array; LG5):
outer R, flank homolog, inverted (18,159,675-18,172,344; T. solium flank 6,317-18,089 at 0.780; preceded by
18,152,076-18,159,674, the outer homolog of the spacer end) - J_left (18,172,345-18,177,140, 4,796 bp, inverted) - X4,
inverted partial unit (18,177,141-18,178,752; unit 3,755-5,366 = T. solium 3,751-5,363, 0.895) - 86-bp linker - A1-1 from
unit 173 - direct units A1-2..A1-5 (5,366 bp each; T. solium 37-5,363 at 0.880) - J (18,205,497-18,210,258, 4,762 bp;
reads carry the J_arm2 allele) - inner R = spacer (flank homolog 18,210,259-18,221,957, direct, 0.856; then 7.6 kb without
T. solium homology) - gap 1. Adjacencies spanned by 27-116 PacBio reads each (13-81 at MAPQ >= 20). Assembled arm 2
(J_arm2 18,229,660-18,234,753 + A2-5..A2-1 to gap 2): "assembled, not supported by reads".
Shared features, tested:
* (i) Unit length and boundaries: T. solium 5,363 bp; T. multiceps period 5,366 (A1-2..A1-5); the T. multiceps reference
  unit aligns to T. solium 37-5,363 at 0.8808 over 5,359 columns and its position 5,366 projects onto T. solium 5,363: the
  unit end coincides. T. saginata Scaffold00136:182,593-188,054 (T. solium 2-5,360, 0.867); T. asiatica
  Scaffold01640:1,063-6,274 (T. solium 174-5,360, 0.878).
* (ii) Inverted partial copy of the unit end at one array end - **breakpoints differ between species**: T. multiceps
  X4|A1-1 = inverted unit from 3,755 (T. solium frame 3,751) | 86-bp linker | direct unit from 173; the X2|X3 look-alike
  (LG5:18.10 Mb) = inverted from 3,737 (T. solium 3,733) | direct from 174; T. asiatica Scaffold01640 = inverted from
  3,756 (T. solium 3,752; truncated at the scaffold start) | 85 bp | direct from 169 (T. solium 174). This X4-type
  junction is shared by T. multiceps (twice) and T. asiatica. T. solium: inverted partial ends from 4,611 and 5,062 facing
  each other across the ~326-bp flank-piece spacer (model M4, compatible, not resolved); the Mexico assembly
  (MIEF01007865.1) carries an inverted unit end 5,063-5,363, then 191 bp homologous to flank 9,178-9,367 (0.80; the M4
  spacer piece is 9,205-9,235), then the unit end 5,334-5,363 and a direct unit from 1. The T. solium breakpoints lie
  860-1,310 bp further into the unit end than the X4-type one and join flank pieces, not a unit start.
* (iii) Flank-homologous sequence on both sides, inverted: yes in T. multiceps (outer R inverted, inner R direct; the two
  R copies 0.924 identical over 20.1 kb, 15 of 19 1-kb windows >= 0.97) and in the T. solium model M4 (flank copies at
  both outer ends in opposite orientation); T. saginata (Scaffold00136) and T. asiatica (Scaffold00375) assemblies show
  one flank homolog, colinear with the unit (unit -> J -> flank), the other side at a scaffold end (the as-found table had
  called the T. saginata flank "inverted"; it is colinear).
* (iv) J between unit end and flank: 4,762 bp (T. multiceps inner J; J_left 4,796), T. saginata 4,769 bp (4,749 bp
  aligned to the T. multiceps J at 0.951), T. asiatica 4,817 bp on Scaffold00375 (0.953) and 4,056 bp to the end of
  Scaffold01640 (0.952); T. solium has 965 bp, homologous to the unit-proximal ~1 kb of J (0.762 over 982 columns).
Supported wording: "The 18K unit (5,363 bp in T. solium, 5,366 bp in T. multiceps; 88 % identity over its full length,
the same unit end) and its flank are conserved: a repeated 18K unit predates the divergence of T. solium and T. multiceps.
In both species the array is flanked by flank-homologous sequence in inverted orientation and carries inverted unit-end
material at its centre or end, but the inversion breakpoints (unit 4,611 / 5,062 in T. solium; 3,751 | 173 in
T. multiceps and T. asiatica), the junction sequences and the ~3.8-kb J insertion differ; the inverted arrangements are
not shown to be homologous." Not supported: "the T. multiceps palindrome" (one arm in the reads) or "the same inverted
arrangement in both species".

## 3. T. hydatigena haplotig test (S1-17)
Assembly GCA_036345935.2: 308,586,157 bp in 1,921 sequences; 11 chromosome-scale sequences >= 1 Mb (211.0 Mb) and 1,910
shorter unplaced sequences (97.5 Mb, 32 %). Loci: 715 OAF_member, 318 oncA_like (genome-level calls).

### 3a. Assembly only (`r2_thyd_busco_summary.tsv`, `r2_thyd_selfalign_summary.tsv`, `r2_thyd_selfalign_oaf_blocks.tsv`)
* compleasm genome mode, metazoa_odb12 (672 genes): **S 463 (68.9 %), D 10 (1.5 %; 2.1 % of complete), F 58 (8.6 %),
  I 0, M 141 (21.0 %)**. 8 of the 10 duplicated genes have both copies on the same sequence 25-130 kb apart (tandem), one
  (4272011at33208) has its second copy on a short unplaced sequence, one (4240461at33208) has 19 copies (37 copies in all).
  A low duplicated fraction: no assembly-wide haplotig signal in conserved genes. (F 8.6 % and M 21 % are high for a
  chromosome-scale assembly; not part of this test.)
* Self-alignment, base-level (minimap2 asm10 -c): **4.8 % of the assembly lies in blocks >= 97 % identical over >= 10 kb
  with a DIFFERENT sequence - 14.4 % of the bp on the unplaced sequences < 1 Mb, 0.35 % on the chromosome-scale ones**;
  same-sequence blocks 4.2 %. purge_dups-style candidates (>= 50 % of a sequence covered by blocks of one longer
  sequence): 163 sequences, 4.1 Mb (>= 80 %: 76, 1.5 Mb). Approximate cross-check (minimap2 -P, identity = 1 - dv):
  13.9 % / 38.1 % / 2.7 %, 431 candidates (14.7 Mb) - an upper side. Haplotig-like duplicates exist, almost all among the
  unplaced sequences.
* OAF loci: **5 of 715 duplicated together with >= 5 kb of both flanks on another sequence (0.34 % of the 830,766 OAF bp;
  cross-check 41 loci, 6.1 %)**; 26 duplicated with flanks on the same sequence; 265 have an assembled copy >= 0.90 without
  its flanks (paralogue signature: flanks differ); 419 have no assembled copy >= 0.90. oncA-like: 3 / 4 / 133 / 178 (0.48 %
  of bp; cross-check 7.5 %). The OAF arrays are duplicated as family copies, not as whole blocks with their flanks.
  193 OAF and 155 oncA-like loci lie on unplaced sequences < 1 Mb.

### 3b. Reads (SRR13396652, HiSeq X 2x250; `r2_thyd_kmer_qc.tsv`, `r2_thyd_kmer_copy_number_loci.tsv`, `r2_thyd_family_dosage.tsv`)
* QC first: .sra size/md5 = manifest; streamed **84,574,630 reads = 2 x 42,287,315 spots, 21,143,657,500 bases = manifest**
  (2,681 s). Baseline (assembly-unique 25-mers of the CDS of 463 single-copy BUSCO genes, 492,980 25-mers) **48**
  (var/mean 2.40; 0.008 % zero). **Per-gene null (461 genes) 2.5 / 5 / 50 / 95 / 97.5 %: 0.82 / 0.85 / 1.02 / 1.17 / 1.22**;
  500 random windows 0.78 / 1.00 / 1.17. GC: slope +0.006 log2 per 0.1 GC, fold over the family GC range 1.00. Q1-Q4 pass.
  Baseline spectrum: 3.8 % of BUSCO 25-mers at half depth vs 3.2 % at the mirror bin, no half peak (the CDS are
  nearly homozygous).
* Shape of the distributions (assembly-unique 25-mers; half = [0.35, 0.65), full = [0.75, 1.35)): BUSCO single 0.038 /
  0.890; BUSCO duplicated 0.301 / 0.481; **OAF loci 0.453 / 0.291**; oncA-like 0.314 / 0.331; random windows 0.190 / 0.645
  (on chromosome-scale sequences 0.148 / 0.718; on unplaced sequences < 1 Mb **0.382 / 0.315**). A half-depth mode exists
  in the unplaced sequences and in the family loci, not in conserved genes.
* Per target (72 'estimate'): OAF 715: **178 at half depth (0.35-0.65; 24.9 %)**, 3 below 0.35, 109 between 0.65 and the
  null, 250 within the null, 175 above it. oncA-like 318: 62 / 1 / 40 / 103 / 112. BUSCO single 2 of 463 at half; BUSCO
  duplicated 8 of 37 copies. Random windows 369 of 3,000 at half (12.3 %; 157 of 900 on unplaced sequences).
* **Family sequence dosage relative to the assembly: OAF 0.96 (null 1.00-1.03; without scaffold-end loci 0.97)**,
  oncA-like 1.21 (null 1.00-1.03).

### 3c. Verdict under the rule fixed before the counts (`r2_thyd_haplotig_verdict.tsv`)
H1 (OAF >= 30 % at half and windows < 10 %): 24.9 % and 12.3 % - not met. H2 (OAF >= 30 % and windows >= 10 %): not
met. H3 (OAF-bearing sequence duplicated with flanks >= 30 %): 0.3 % - not met. H4 (D >= 10 % and duplicated genes at
half): 2.1 % - not met. **Verdict: "no evidence of haplotig inflation; the 715 loci are not halved by reads". Consequence
under the rule: the totals may be quoted with the measured dosage beside them - OAF 0.96 x the assembled sequence (null
1.00-1.03), oncA-like 1.21 (1.00-1.03).**

### 3d. Post hoc (after the counts; does not change 3c, but must be read with it)
* Most locus spans consist mainly of repeat-shared 25-mers (median fraction assembly-unique 0.19); for them the estimate
  is the read/assembly ratio of repeat k-mers. Restricted to targets measured by their OWN unique 25-mers: **OAF 91 of
  190 at half depth (48 %)**, oncA-like 39 of 94 (42 %), BUSCO single 0 of 458, random windows 161 of 1,361 (11.8 %; on
  chromosome-scale sequences 76 of 1,158 = 6.6 %, on unplaced sequences 85 of 203 = 42 %), OAF loci on unplaced
  sequences 34 of 55 (62 %). The OAF histogram has a distinct mode at 0.35-0.65 (91 loci) next to one at ~1. Read on this
  subset, the H1/H2 thresholds would give H2. The verdict under the rule fixed before the counts is therefore near its threshold and depends on
  the estimator.
* What the half-depth class is: a locus at half depth is carried by one haplotype of the sequenced sample. It inflates
  the count only if the other haplotype's version is ALSO assembled as a separate locus. Of the 178 half-depth OAF loci,
  124 have no assembled copy >= 0.90 at all; 38 have a best >= 0.90 partner that is itself a half-depth family locus (the
  allelic-pair signature: at most ~5 % of the 715); 16 have a partner that is not at half depth. One unplaced sequence,
  JADWOT020000727.1 (149 kb), carries 10 OAF loci all at half depth.
* Reading together: most half-depth OAF loci are single-haplotype loci or alleles whose counterpart is not assembled
  (presence/absence or strongly divergent haplotypes in a sample that is homozygous in its conserved genes), not
  double-assembled haplotypes; double counting is bounded by ~38 loci (5 %) and the reads support 0.96 of the assembled
  OAF sequence.

### 3e. Sentences the data support
* "In T. hydatigena the genome-level search finds 715 OAF loci (and 318 oncA-like loci) in the assembly; reads of the
  sequenced isolate support 0.96 times the assembled OAF sequence (single-copy null 1.00-1.03), so the total is not
  inflated by haplotigs (test fixed before the counts: 25 % of loci at half depth, threshold 30 %; 5 loci duplicated with their
  flanks)."
* "About a quarter of the T. hydatigena OAF loci (178 of 715) are at half read depth, i.e. carried by only one haplotype
  of the sequenced isolate; at most ~38 of them could be allelic copies assembled twice."
* Not supported: "T. hydatigena has 715 OAF genes per haploid genome" (a locus count in one assembly, a quarter of it on one
  haplotype); "the T. hydatigena assembly is free of haplotigs" (4.8 % of the assembly, mostly unplaced sequences, is
  duplicated at >= 97 %).

### 3f. What stays open for T. hydatigena
* Whether the half-depth loci are presence/absence polymorphisms or divergent alleles: this needs the depth of their
  flanks (not counted here; a second streaming pass) or long reads.
* One isolate (BioSample SAMN16551561), one library. The genome-level loci have no exon models: the spans include introns
  and repeats, hence the repeat-dominated estimates of 3d.

## 4. Redone because of the restart
See the README section of the same name: script 76 rewritten, its 17:42-17:52 intermediates and four outputs deleted and
regenerated (numbers of 1a/1b reproduce the deleted ones; the architecture table changed), the killed compleasm run
deleted and redone, 77 rewritten, 77.py / 78 new, the .sra re-verified.
Found and corrected in this session (before any use): the first T. hydatigena self-alignment analysis read column 10 of a
PAF made without -c as matches (an underestimate); it was redone on a base-level (-c) self-alignment. The
verdict was unaffected (H3 0.3 % with exact identities, 6.1 % with the approximate cross-check).

## Erratum / cross-reference (2026-12-13, B-integration)
* Section 1b, reconciled statement "about 6-8 array units": the range over the eight definitions in
  `r2_tmul_array_reconciliation.tsv` (section c) is **5.3-7.8**, with the long-read definitions at 5.3-6.0; "about
  6-8" rounded the lower end up. Final integration (2026-12-13): section 1b now reads "about 5-8 array units per
  haploid genome (long reads 5.3-6.0; short-read 25-mers 5.8-7.8)" (orchestrator ruling 11), and section 1 states the
  positive-control verdict with its caveat.
