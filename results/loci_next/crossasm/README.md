# Cross-assembly locus comparison, round 2 (R1-29; supplement only)

**Method** (`workflow/04_loci_next/CROSS_ASSEMBLY.md`). Four states per locus of A and assembly B: present /
present_degraded / absent / not_assessable. Evidence: placement of the fixed-rule locus (`bits63_43_supportv1_domainfamily_r2`)
in B (minimap2 asm10, miniprot), its 2 kb flanks, and (new) a whole-assembly alignment A -> B (minimap2 `-x asm5 -c`;
asm10 = sensitivity) giving a site state for locus ± 1 kb. **`absent` needs both** the flank-spanned clean deletion of
round 1 and `wga_spanned_deletion` at the same B site, else `not_assessable / wga_not_spanning`. Reciprocal mode (B loci
mapped back) on real loci for the first time. WBPS19 and GCA_001870725.1 are one isolate lineage (TsM), so every absent
call between them is a method/assembly error: this pair calibrates the false-absent rate. minimap2 2.28, miniprot 0.18,
12 Dec 2026, 1 thread, 253 s wall for the pair.

**Same-isolate calibration** (`calibration_same_isolate.tsv`; ub95 = exact one-sided 95 % Clopper–Pearson bound of absent/assessable):

| A -> B | subset | n | present | degraded | absent | not_assessable | false-absent rate (ub95) | reciprocal / present* |
|---|---|---|---|---|---|---|---|---|
| WBPS -> Mexico | all | 5,715 | 5,482 | 24 | **0** | 209 (3.7 %) | 0 / 5,506 (≤ 0.054 %) | 5,191 / 5,506 (94.3 %) |
| | clean | 3,771 | 3,734 | 14 | 0 | 23 (0.6 %) | 0 / 3,748 (≤ 0.080 %) | 94.8 % |
| | high_confidence | 1,450 | 1,440 | 8 | 0 | 2 (0.14 %) | 0 / 1,448 (≤ 0.21 %) | 96.1 % |
| | domain_confirmed_set | 244 | 242 | 2 | 0 | 0 | 0 / 244 (≤ 1.2 %) | 89.8 % |
| Mexico -> WBPS | all | 6,253 | 5,606 | 43 | **0** | 604 (9.7 %) | 0 / 5,649 (≤ 0.053 %) | 5,217 / 5,649 (92.4 %) |
| | clean | 3,818 | 3,751 | 35 | 0 | 32 (0.8 %) | 0 / 3,786 (≤ 0.079 %) | 93.6 % |
| | high_confidence | 1,485 | 1,457 | 16 | 0 | 12 (0.8 %) | 0 / 1,473 (≤ 0.20 %) | 94.6 % |
| | domain_confirmed_set | 241 | 232 | 4 | 0 | 5 (2.1 %) | 0 / 236 (≤ 1.3 %) | 94.5 % |

not_assessable reasons — WBPS -> Mexico: repeat/low-complexity locus 185, A flank < 1 kb 23, mito 1; Mexico -> WBPS:
repeat/LC 568, A flank < 1 kb 17, flank unaligned 6, different B contigs 6, B contig end 6, repetitive flank 1.
**Locus-caller discordance** (reciprocity among present* loci): WBPS -> Mexico 94.3 % reciprocal, 299 (5.4 %) overlap a
Mexican locus that does not map back (mostly `many:1`: several WBPS loci onto one Mexican locus, 130 `multi_copy`), 16
(0.3 %) sequence present without any Mexican locus; Mexico -> WBPS 92.4 % / 352 / 79. Supplement sentence: *on two
assemblies of one isolate lineage the locus caller produces reciprocal locus pairs for 92–94 % of placed loci.*

**WGA vs placement.** Of present* loci, 4,469 / 5,506 (WBPS -> Mexico) and 4,375 / 5,649 (Mexico -> WBPS) have a
contiguous WGA chain (one or two chains) over locus ± 1 kb; the rest are WGA-uninformative (A flank < 1 kb 904 / 649;
flank chains on different B contigs 59 / 204; chain ends inside the window 45 / 312; several copies 25 / 12; N in site
2 / 70; other 1 / 26). Discordant (present* with `wga_spanned_deletion`): 1 per direction, both inspected. WBPS L003618
(hc): Mexico has two overlapping contig ends here (MIEF01008522.1 / MIEF01010701.1); the WGA chain carries a 200-bp
insertion, the placement is on the other contig — assembly structure. Mexico L003342 (hc): 456-bp insertion relative to
WBPS contig_00876 (WGA aligns 34 % of the footprint, placement 63 % of the exons; a full-length 87 %-identity paralogue
keeps it `present`) — an indel between two assemblies of one isolate (assembly error or allelic), not a gene loss.
Genome level: primary asm5 chains cover 98.9 % of WBPS19 and 96.0 % of the Mexican assembly (WBPS19 is 7.3 Mb / 1,597
contigs smaller); 4 of the 5 not-assessable Mexican domain_confirmed_set loci lie in such Mexico-only stretches (locus
and flanks unaligned). asm10 instead of asm5 changes 27 / 117 WGA states and no call.

**Absent calls.** None in either direction, under the round-1 flank rule as well (so the new WGA requirement did not
change a call here). The only flank- or WGA-supported "deletions" are 16 Mexican loci with `wga_spanned_deletion` that are
all low-complexity (locus 281–893 bp, B site 12–353 bp: simple-repeat length differences between the two
assemblies); they stay `not_assessable / repeat_or_low_complexity_locus` by design. **Same-isolate false-absent rate:
0 / 5,506 and 0 / 5,649 assessable loci (≤ 0.054 %; high_confidence ≤ 0.21 %).**

**Round 1 vs round 2 (WBPS -> Mexico).** Round 1 (production E-value loci, 5,912, placement + flanks only): present
5,676 / degraded 23 / absent 0 / not_assessable 213 (repeat/LC 190, flank 22, mito 1). Round 2 (fixed-rule loci,
5,715, + WGA, + reciprocal): 5,482 / 24 / 0 / 209 (185 / 23 / 1). Same picture; differences follow the locus sets.

**Limitations.** Placement thresholds (0.5 exon coverage, 0.90 nt / 0.85 aa identity) and the WGA thresholds (1 kb
windows, 80 % window / 50 % locus aligned) are set, not fitted; a locus with a ≥ 90 % paralogue elsewhere errs towards
`present`. Repeat-like / low-complexity loci are never `absent`. The semi-synthetic truth test (round 1) contained only
12 true deletions (8 recovered, 4 repeat loci not assessable), so sensitivity for real deletions is poorly measured and
the WGA requirement makes `absent` stricter still. Not-assessable fractions depend on contig N50 (WBPS19 68 kb). The
calibration pair is one isolate lineage: the rate bounds method + assembly error, not between-isolate variation; the
paper makes no presence/absence claim between assemblies.

**Files.** `<A>.locus_presence_matrix.tsv`, `<A>__vs__<B>.summary.tsv`, `<A>__vs__<B>.wga_concordance.tsv`,
`calibration_same_isolate.tsv`; per-locus tables/PAFs/logs `data/loci_next/crossasm/`; key numbers `crossasm_*`.
Four assemblies: `THREADS=4 workflow/04_loci_next/run_cross_assembly_r2.sh tsol_wbps tsol_mex tsol_hua tsol_pun`.
