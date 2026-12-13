# Round 2 locus headlines: TSOL18 and TSOL16 from the reads (B1-locus; S1-01, S1-02, S1-20)

Every number below is in a TSV written by `workflow/12_reads/40-45` (commands: `workflow/12_reads/README_r2_locus.md`).
"copies" = copies per haploid genome = count / single-copy expectation (the same counting rule at 2,998 points inside the
678 single-copy BUSCO genes). Intervals are 95 % negative-binomial intervals that include the between-point
over-dispersion (split reads) or the BUSCO k-mer null (k-mers). No p-values anywhere.
GA IIx (SRR524725) values are shown only as that library, beside its GC diagnostic (section 4).

## 1. What the reads show at TSOL18 (contig_01408), in one paragraph
The 5,363-bp unit (contig 1-5363) is present as complete copies joined head to tail (HT junction 5363->1: Peru PE 5.29
[3.6-8.0] by split reads, 5.38 [3.2-10.8] by junction k-mers). The unit's last part is present in more copies than its
body, in two steps: unit body 4.44, 4611-5061 5.88, 5063-5363 6.75 (Peru PE k-mers), i.e. two extra partial unit ends that
start at 4611 and at 5062. These two partial ends are joined, in opposite orientations, through a ~326-bp spacer made of
13 nt + flank 10750-10859 (110 bp) + ~146 nt of unassembled sequence + flank 9235-9205 (31 bp) + 26 nt: this order is read
directly in single 454 reads (Mexico 454 Ti: 1 read across the whole spacer, 4 with both flank pieces; Peru genotype 2
454: 1 and 2; `r2_tsol18_split_read_chains.tsv`), and the two arms facing each other are confirmed by same-strand read
pairs with both mates in the unit (mate-pair library 149 pairs, 1.40 [1.00-2.06] copies; GA IIx 45). The unit end continues
into the flank (EF, 5363->5365) about twice (Peru PE 1.91 [1.2-3.2]; k-mers 1.97), the flank is at about two copies
(k-mers 2.31 for 5365-18098) and its end (contig position 18,098) continues into two different contigs, contig_05397
(start, + strand; Peru PE 0.64 [0.3-1.3], k-mers 0.72) and contig_05389 (end, reverse; 1.40 [0.8-2.4], k-mers 1.56), each
at about one copy (contig k-mers 1.12 and 1.06). No read enters the unit start from non-unit sequence (0 reads in GA IIx,
Peru PE, 454 Ti, 454 GS20; 10 in the mate-pair library = chimeras; 1 in Peru genotype 2 454).
The assembled contig is a mosaic consensus: Ns at 4,610, 5,062 and 5,364 sit exactly where copies diverge
(two partial-end starts and the HT/EF branch point), plus one at 17,559.

**Allowed summary sentence (ruling 10, method of each half named):** TSOL18 lies in a 5,363-bp unit whose copies are
joined head to tail, 4-5 complete units per haploid genome by the joint estimate from read depth and the Y69 read fraction
across five libraries (4.3, 3.6-5.2); the mapping-free 25-mer estimate from the three Illumina libraries taken alone gives
5-7 (4-7 without the GC-biased GA IIx library). The locus also carries two partial unit ends that face each other in opposite orientation
across a ~326-bp spacer, two unit-to-flank ends, a flank present about twice, and two different continuations of the
flank end. The arrangement that fits all of this (two inverted arms of head-to-tail units, flank copies outside) is
compatible, not resolved: arm sizes, which flank end belongs to which arm, and anything beyond 74-480-nt reads are not
determined without long reads.

## 2. Junction census per library (split reads; `r2_tsol18_junction_census.tsv`)
Anchor: >= 15 nt (Illumina) / >= 25 nt (454) aligned on each side, outward part matching the junction continuation
(edit distance <= 15 % / 20 %); templates counted once over the two breakends; duplicates separate (not included below).
n = non-duplicate templates (fwd/rev relative to the junction), copies [95 % NB interval].

| junction | Peru PE SRR646564 | GA IIx SRR524725 (see 4) | Peru MP SRR650708 | Mex 454 Ti SRR522869 | Mex 454 GS20 SRR522868 |
|---|---|---|---|---|---|
| single-copy expectation E (mean / median / var:mean) | 15.7 / 15 / 1.42 | 19.3 / 18 / 2.99 | 9.7 / 9 / 1.57 | 8.4 / 8 / 1.16 | 2.8 / 3 / 1.09 |
| HT 5363->1 | 83 (31/52) 5.29 [3.6-8.0] | 108 (28/80) 5.60 [3.1-12.2] | 45 (15/30) 4.68 [2.8-8.7] | 43 (15/28) 5.12 [3.4-7.8] | 7 2.52 [1.0-5.8] |
| EF 5363->5365 | 30 (13/17) 1.91 [1.2-3.2] | 78 (29/49) 4.05 [2.2-8.9] | 36 (19/17) 3.75 [2.2-7.1] | 14 (4/10) 1.67 [0.9-3.0] | 1 0.36 [0.0-2.2] |
| INV_4610 (4611L-10750L) | 15 (8/7) 0.96 [0.5-1.8] | 48 (26/22) 2.49 [1.3-5.6] | 21 (9/12) 2.19 [1.2-4.4] | 9 (3/6) 1.07 [0.5-2.2] | 4 1.44 [0.4-4.1] |
| INV_5061 (5062L-9205L) | 24 (5/19) 1.53 [0.9-2.6] | 33 (21/12) 1.71 [0.9-3.9] | 20 (8/12) 2.08 [1.1-4.2] | 15 (13/2) 1.79 [1.0-3.2] | 0 0.00 [0.0-1.4] |
| SPACER_9235 (-> unassembled) | 9 0.57 [0.2-1.2] | 13 0.67 [0.3-1.7] | 9 0.94 [0.4-2.2] | 13 1.55 [0.8-2.9] | 1 0.36 [0.0-2.2] |
| SPACER_10859 (-> unassembled) | 4 0.26 [0.1-0.7] | 0 0.00 [0.0-0.2] | 3 0.31 [0.1-1.1] | 9 1.07 [0.5-2.2] | 0 |
| END_05397 | 10 0.64 [0.3-1.3] | 17 0.88 [0.4-2.2] | 5 0.52 [0.2-1.5] | 13 1.55 [0.8-2.9] | 3 1.08 [0.2-3.4] |
| END_05389 | 22 1.40 [0.8-2.4] | 18 0.93 [0.4-2.3] | 10 1.04 [0.4-2.4] | 11 1.31 [0.6-2.5] | 0 |
| unit start entered from non-unit | 0 | 0 | 10 (chimeras) | 0 | 0 |
| control unit 2500 | 64 4.08 [2.8-6.3] | 177 9.18 [5.2-19.8] | 46 4.79 [2.8-8.8] | 37 4.41 [2.9-6.8] | 11 3.96 [1.9-8.1] |
| control unit 4800 / 5200 | 4.85 / 3.19 | 7.11 / 7.83 | 3.96 / 6.45 | 4.29 / 5.72 | 5.04 / 2.52 |
| control flank 12000 / 15000 | 1.85 / 2.81 | 3.27 / 3.01 | 1.56 / 3.12 | 1.07 / 2.38 | 1.44 / 1.44 |
| control Tso31 L012 (single copy) | 0.45 [0.2-1.0] | 1.09 [0.5-2.6] | 0.83 [0.3-2.0] | 0.60 [0.2-1.5] | 1.44 [0.4-4.1] |

HT : EF = 83 : 30 (2.8 : 1) in Peru PE, 43 : 14 (3.1 : 1) in 454 Ti, 108 : 78 (1.4 : 1) in GA IIx. Single control points
scatter (Peru PE unit 4800 4.85 vs 5200 3.19; the k-mer segment medians in section 3 are the better segment estimates).
Peru genotype 2 454 (SRR644531; E = 6.2, var:mean 7.9) and Zambia (SRR14668031; E = 0.45) are listed in the TSV but are not
interpretable as copy number. Zambia carries unit reads at ~30x its 0.43x baseline (unit 200-bp bins median 29.7, flank
3.2; HT 22 reads, H69Y 0/17 reads = 0/12 fragments by the canonical count): unexplained (contamination cannot be excluded); not used.
Read pairs (`evidence_type = read_pairs`) are reported with a `pair_geometry` flag; at this locus most are confounded by a
nearby breakend (they count paths, not copies). The same-strand centre pairs are the useful pair signal.

## 3. Mapping-free k-mer copies (`r2_tsol18_junction_kmer_copies.tsv`, `r2_tsol18_kmer_window_profile.tsv`)
25-mers, `jellyfish count -m 25 -C --if`; baseline = median count of BUSCO-CDS 25-mers unique in the assembly (Peru PE 16,
GA IIx 22, MP 11, 454 Ti 9, GS20 4, Peru2 454 4, Zambia 0). Usable: the three Illumina libraries. 454 is NOT usable for
k-mers (homopolymer errors at 4-9x: 10-k-mer null 0.33-2.22 for 454 Ti, 0.25-2.75 GS20, 0-9.5 Peru2); Zambia baseline 0.

| feature | Peru PE | GA IIx (see 4) | Peru MP |
|---|---|---|---|
| null for one junction (10 k-mers), 2.5-97.5 % | 0.50-1.69 | 0.45-1.91 | 0.36-1.82 |
| unit 1-5363 / unit body 1-4609 | 4.50 / 4.44 | 7.32 / 7.09 | 6.00 / 5.82 |
| unit 1-500 / CDS region 1843-2986 | 4.31 / 4.38 | 4.50 / 8.54 | 4.46 / 6.46 |
| unit end 4611-5061 / 5063-5363 | 5.88 / 6.75 | 8.14 / 9.18 | 8.00 / 8.73 |
| flank 5365-9204 / 9236-10749 / 10860-18098 | 2.19 / 2.75 / 2.31 | 2.23 / 3.86 / 3.36 | 2.46 / 2.91 / 2.82 |
| flank piece 10750-10859 (also in spacer) | 3.41 | 5.18 | 4.09 |
| HT | 5.38 [3.2-10.8] | 6.21 [3.2-13.7] | 5.18 [2.8-14.2] |
| EF | 1.97 [1.2-3.9] | 4.16 [2.2-9.2] | 3.50 [1.9-9.6] |
| INV_4610 / INV_5061 | 0.88 [0.5-1.8] / 1.16 [0.7-2.3] | 1.98 [1.0-4.4] / 1.36 [0.7-3.0] | 1.73 / 1.64 |
| SPACER_9235 / SPACER_10859 junction | 0.75 / 1.12 | 1.14 / 1.52 | 1.14 / 1.18 |
| unassembled spacer sequence (k-mers beyond 9235 / 10859) | 0.88 / 1.00 | see TSV | see TSV |
| END_05397 / END_05389 | 0.72 / 1.56 | 0.91 / 0.95 | 0.64 / 1.09 |
| contig_05397 / contig_05389 / scaffold_02621 | 1.12 / 1.06 / 1.25 | 0.95 / 0.91 / 1.46 | 1.18 / 1.09 / 1.36 |
| H69Y: Y69 (T) / H69 (C) k-mers | 1.12 / 2.75 | 1.82 / 5.27 | 1.54 / 4.46 |
| Tso31 L012 (single-copy control) | 1.00 | 0.86 | 1.09 |

H69Y at contig_01408:2240, canonical count (fragments, base quality >= 20, duplicates excluded; `r2_variant_counts_summary.tsv`;
definition `r2_variant_count_definition.tsv`): Y69 / total = 53/238 GA IIx, 22/78 Peru PE, 19/77 Peru MP, 8/30 454 Ti,
5/18 GS20, 0/13 Peru genotype 2, 0/12 Zambia. The locus figure table `r2_fig_tsol18_locus_variants.tsv` counts READS
(each mate, base quality >= 13; its column count_definition): 53/239, 24/81, 21/83, 8/34, 6/20, 0/15, 0/17 - another
quantity, not to be quoted (differences explained in `r2_variant_count_reconciliation.tsv`). 2240 is in CDS (exon 2088-2393);
14 positions with alt fraction >= 0.1 and >= 4 alt reads in an Illumina library are listed; 2240 is the only one in CDS.

## 4. GC diagnostic (`r2_gc_diagnostic_summary.tsv`, `r2_gc_diagnostic_windows.tsv`; Spearman rho = effect size only)
| locus | GA IIx / Peru PE vs window GC: rho (n windows) | best change point of GA IIx / Peru PE | breakpoint? | reading |
|---|---|---|---|---|
| TSOL18 all / unit / flank | 0.64 (36) / 0.40 (10) / 0.63 (25) | 4.5 kb, fold 1.19 | (clusters 4611 nearby, but no step) | smooth, GC-linked |
| TSOL16 contig_02541 | 0.52 (13) | 5.5 kb, fold 1.33 | none | smooth, GC-linked |
| L047 contig_01377 | 0.68 (37) | 6.0 kb, fold 1.88 (GA IIx 1.65 -> 0.85; Peru PE flat) | none | GC-linked, technical |
| L014 contig_00794 | 0.35 (69) | 6.5 kb, fold 1.25 | none | undecided; but a REAL step shared by all libraries at 36.0 kb (GA IIx 1.11 -> 2.75, Peru PE 1.06 -> 2.05) with a clip cluster at 36,216 (GA IIx 22, Peru PE 9, 454 Ti 15 reads) inside the L014 CDS (35,248-36,640) |
| L111 contig_03884 | 0.89 (6) | 2.0 kb, fold 1.35 | none | GC-linked (only 6 windows) |

Other libraries against Peru PE at TSOL18: mate-pair 0.38 (unit 0.71, flank 0.19), 454 Ti -0.08, GS20 -0.02.
At TSOL18 the copy-number step at the unit end (Peru PE 4.47 -> 2.23, GA IIx 6.97 -> 3.01) coincides with the HT/EF and
INV_5061 clip clusters: a real breakpoint; the GA IIx / Peru PE excess has no breakpoint.
GC-adjusted GA IIx (labelled; flank-window regression of log2(GA IIx / Peru PE) on GC, residual SD 0.22 log2, extrapolated
inside the flank GC range 0.41-0.50; assumes equal flank copy number in both genotypes): unit 6.47 raw -> 4.33 [3.19-5.88];
CDS 7.95 raw -> 4.82 [3.55-6.55] (Peru PE 4.53 / 4.20). The GA IIx unit / CDS raw values are not an upper end of any range.

## 5. Arrangement models (`r2_tsol18_arrangement_models.tsv`, `_fit.tsv`, `r2_fig_tsol18_models_schematic.tsv`)
Predictions are computed from each model's segment string. Observables: 26 split-read classes, junction and segment k-mers
(Illumina), centre pairs, and single-read links.

| model | Peru PE | Mex 454 Ti | Peru MP | GA IIx | verdict |
|---|---|---|---|---|---|
| M1 one head-to-tail run of 4-6 units, one flank | 22-25 of 54 compatible | 33-34/54 | 19-23/55 | 14-24/55 | excluded: EF ~2 not 1, INV/SPACER junctions present, flank ~2, second flank-end continuation, centre pairs and links present |
| M1b M1 + unattached second flank | 35-38/54 | 42-43/54 | 30-34/55 | 28-38/55 | excluded: EF ~2, INV junctions, no flank start entered from elsewhere (0 reads) |
| M2a two separate blocks (referee's simplest fit) | 52/54 (split-read and k-mer predictions identical to M4) | 51/54 | 40-44/55 | 41-46/55 | census-compatible; excluded by linkage: centre pairs (MP 149, GA IIx 45) and 454 reads carrying both spacer pieces / both partial ends (Mex 454 Ti 4/1, Peru2 454 2/1) |
| M3 T. multiceps-like (flank between inverted arms) | 18-20/54 | 29-30/54 | 14-20/55 | 9-20/55 | excluded: no flank-end -> unit-end junction (0 'other' reads at 18,098), 0 unit-start entries, EF ~2, flank ~2 |
| M4 inverted arms around a ~326-bp spacer, flanks outside | with 4 units 50/52, with 5 units 50/52; 3 and 6 units fail k-mer segments / HT | with 4 or 5 units 53/54 (all usable observables) | fails on chimera-driven 'other' classes and an inflated EF; centre pairs fit | best with a library scale 1.24-1.53 (GC excess) | compatible, not resolved |
| M4b M4 with only one outward flank | 28-30/52 | 42-45/54 | 25-29/53 | 23-28/53 | excluded: EF ~2, END_05389, 0 reads leaving a unit end to elsewhere |

M4 with 4 or 5 complete units fails in Peru PE only on SPACER_10859 split reads (0.26; the k-mers give 1.12 [0.7-2.2]; the
spacer consensus at 10859 is built from 8 reads) and on the single control point at 5200 (3.19; the 5063-5363 k-mer segment
is 6.75 as predicted for N + 2). Not resolved: how the complete units divide between the two arms, which flank-end
continuation (contig_05397 / contig_05389) belongs to which arm, the full spacer sequence, whether the arrangement is the
same in every genotype (the GA IIx library has no read clipped at 10,859: its spacer may differ), and anything outside the
flank-end contigs. The two arms are linked by reads only across the ~326-bp centre; nothing links the outer flanks.

**Arm sizes (round-2 addition, sub-team B1-copy-number; 42 extension, `SUMMARY_MP_PAIRS` / `read_pairs (same-strand,
mate-pair geometry)` rows of `r2_tsol18_arrangement_fit.tsv`).** Same-strand read pairs of the mate-pair library
SRR650708 on contig_01408 (primary, non-duplicate, both mates on the contig; classed by alignment start): body-body
(both < 4610) 67, all forward-forward (0 reverse-reverse; median position sum 1,473, i.e. an insert of ~2.85 kb across
the ~326-bp centre and the two partial ends); body x partial end (4611-5363) 85 (39 with the partial mate in 4611-5061,
46 in 5062-5363); body x flank 9,204-10,860 (the spacer pieces) 11; partial end x spacer flank 6; body or partial end x
flank 5,365-8,000 0; partial x partial 0. Single-copy expectation 133.1 RF pairs spanning a BUSCO point (400 points;
RF insert median 2,856). Every arrangement was turned into predicted pair counts by laying its segments out as a molecule
(RF long-insert and FR short-insert distributions of the library, chimera background 0.15 %). All splits with a >= 1
and b >= 1 complete units per arm (M4 / M4s, N = 3-7) predict the same pair classes: body-body FF 0.50 copies (observed
0.50 [0.35-0.77]), RR 0.006 (0), body x flank 5,365-8,000 0.002 (0). The one-sided arrangement M5 (one arm without a
complete unit: inverted partial unit end directly followed by the inverted flank, as at the start of the T. multiceps
array) predicts body x proximal flank 0.48 copies (~64 pairs; observed 0) and body-body 0.02 (~3; observed 67): M5 is
excluded for every N and either side. What the pairs show is that each arm carries at least ~1.5-2.4 kb of unit start
next to its partial end (body mates up to 2,416 in body-body pairs, 95 % <= 1,688; up to 3,078 in body x partial pairs);
with the flat k-mer profile of the unit body this means a >= 1 and b >= 1; how the complete units divide between
the arms (1+3, 2+2, 3+1, ...) is not determined. Not explained by any model: body x partial-end pairs are 1.8x the M4
prediction (0.64 [0.44-0.96] vs 0.35), and the two spacer-piece classes are at or just outside the prediction (body x
spacer flank 0.083 [0.04-0.16] vs 0.039; partial x spacer flank 0.045 [0.02-0.10] vs 0.018); the spacer is modelled
from its assembled pieces only (13-nt and 26-nt inserts and the ~146-nt unassembled part approximated).

## 6. TSOL16 (contig_02541; `r2_tsol16_clip_clusters.tsv`, `r2_tsol16_mate_links.tsv`)
* Not a head-to-tail repeat of the contig: reads clipped at the contig end (66 GA IIx, 39 Peru PE, 35 MP, 45 454 Ti, 13 GS20,
  88 Peru2) continue into contig_03498:2211 (reverse), never into the contig start; reads clipped at the start (59, 46, 37,
  28, 11, 14) continue into contig_01704:3626 (majority haplotype) or contig_02522:1686 (two minor haplotypes); 0 everted
  end->start pairs in GA IIx and Peru PE.
* At least two distinct flanks at each end: start - contig_01704 (clips) and contig_02522 (clips; mates 196 GA IIx, 75 Peru PE,
  48 MP), scaffold_00564 (22 Peru PE mates); end - contig_03498 (clips; mates 44 / 25), contig_01496 (an internal clip cluster
  at 6,485 lands at 01496:10,850; mates 42 / 6 / 129 MP), contig_03187 (24 / 25), contig_03471 (59 GA IIx), contig_03405
  (68 GA IIx, 439 MP; repeat, k-mers 7.6).
* Copy number: contig k-mers 4.19 (Peru PE), 4.91 (MP), 5.41 (GA IIx; GC-linked excess, rho 0.52); depth ratio 4.17 Peru PE.
  Linked contigs (Peru PE k-mers): 02522 1.31, 03498 1.44, 03187 2.19, 03471 1.94, 01496 4.19, 01704 depth 6.0 (repeat),
  03405 7.6 (repeat). The partners are at 1-2 copies while the contig is at ~4: the duplicated segment extends beyond the
  contig and its copies have different neighbours.
* Two internal clip clusters at 444 / 468 (Illumina only, 20-24 reads; partners in unrelated contigs 00051 / 00413) mark
  copy-to-copy differences inside the contig; not interpreted further.
* Statement supported: "TSOL16: about four copies in a duplicated segment larger than the assembled contig, with at least two
  distinct flanks; not a head-to-tail repeat of the contig."

## 7. Differences from the referee's numbers, and why
1. Unit end -> unit start : unit end -> flank = 83 : 30 (Peru PE) and 108 : 78 (GA IIx) here vs 69 : 28 and 75 : 64 (referee).
   Anchor 15 nt instead of 20, both breakends pooled, hard-clipped supplementary records recovered, full BAMs instead of
   family BAMs. Ratios agree (2.8 vs 2.5; 1.4 vs 1.2).
2. The two "inverted flank -> unit junctions" are not junctions with the flank copy: both are ends of one ~326-bp spacer
   between two oppositely oriented partial unit ends. "Flank ~9,204 reversed | unit 5,061" is unit 5062 + 26 nt of
   non-reference sequence + only 31 bp of flank (9205-9235) + ~146 nt unassembled; "flank 10,749 reversed | unit 4,610" is
   unit 4611 + 13 nt + 110 bp of flank (10750-10859). The referee's L9200 / R9230 clusters are the two ends of the 31-bp piece.
3. The referee's "simplest fit" (two blocks, each preceded by inverted flank sequence) has the same junction counts as M4 but
   is excluded as two separate places by the linkage evidence (section 5).
4. The flank-end clip cluster is at the contig end (18,098; referee "~18,090", a 10-bp bin) and has two continuations
   (contig_05397 and contig_05389), each ~1 copy.
5. The last ~750 bp of the unit (referee 6.2) is two steps: 5.88 (4611-5061) and 6.75 (5063-5363).
6. GC rho 0.64 / 0.40 / 0.63 (all / unit / flank) vs 0.66 / 0.45 / 0.63: module mosdepth arrays instead of pysam on family
   BAMs; unit = windows fully inside 1-5363 (10), flank = windows from 5,501 (25; the referee had 26 incl. 5,000-5,500).
7. H69Y reads: 24/81 (Peru PE) and 21/83 (MP) vs the referee's 22/79 and 22/80 (pysam count_coverage, base quality >= 13,
   supplementary excluded); other libraries identical. The canonical fragment counts are 22/78 and 19/77. All k-mer values that the referee reported are reproduced to the second decimal
   (Peru PE unit 4.50, HT 5.38, EF 1.97, INV 0.88 / 1.16, Y69 1.12, H69 2.75; GA IIx unit 7.32, HT 6.20, EF 4.16, INV 1.98 / 1.36).
8. TSOL16 mate counts reproduce the referee exactly (contig_02522: 75 Peru PE, 196 GA IIx).

## 8. What cannot be resolved with these data
Arm sizes and the exact order of complete units; which outward flank belongs to which arm; the complete spacer sequence and
its genotype variation; whether additional copies exist outside the reach of 74-480-nt reads and ~2.5-kb mate pairs; copy
number in Peru genotype 2 (454, 4x, uneven) and Zambia (0.43x, anomalous unit coverage). The mate-pair library is useful
for the centre pairs only: its split-read 'other' classes are dominated by circularisation chimeras (168 of the 176 clip clusters judged
noise on contig_01408 are mate-pair-only).

## Erratum / cross-reference (2026-12-13, B-integration)
* Section 3, H69Y read counts: these are pileup READS at base quality >= 13 (figure table
  `r2_fig_tsol18_locus_variants.tsv`). The counts to quote are the FRAGMENT counts at base quality >= 20 of
  `r2_copy_number_headlines.md` section 1 / `r2_variant_counts_summary.tsv`: 53/238 GA IIx, 22/78 Peru PE, 19/77 Peru
  MP, 8/30 454 Ti, 5/18 GS20, 0/13 Peru genotype 2, 0/12 Zambia (keys `r2read_var_H69Y__<library>__alt_over_total`).
  Any count quoted must name its definition.
* Section 5, arm sizes: the class split of the 85 body x partial-end pairs (39 / 46), the largest body-mate
  positions (2,416; 95 % <= 1,688; 3,078) and the position-sum median are stated here but are not columns of
  `r2_tsol18_arrangement_fit.tsv` (only the median 1,473 is, in the SUMMARY_MP_PAIRS note); they are not in
  `r2_key_numbers.tsv`.
