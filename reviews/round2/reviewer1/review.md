# Referee report, round 2 — Reviewer 1 (comparative genomics, gene-family evolution, phylogenetics)

Study: the FnIII-like oncosphere-antigen family (OAF) of the Taeniidae and the adhesion-domain census of
*Taenia solium* (branch `redesign`; brief `results/integrated/SYNTHESIS.md`).
Actionable points: `points.tsv` in this directory (S1-01 … S1-28, cited below).
My checks, with scripts and outputs: `verification/` in this directory.

## 1. Recommendation

**Minor-to-moderate revision before writing; no further review round is needed if the "must fix" items are done.**

The revision is a different and much better study. The family is now the subject, the withdrawn claims are
withdrawn in the open, and the read-based analysis answers the question that round 1 left open. I reproduced its
central numbers without the mapper (section 4).

Three things stand between this brief and a manuscript I would sign off:

1. **The headline arrangement of TSOL18 is worded beyond the reads.** "A head-to-tail tandem array of five
   5,363-bp units" is not what the BAMs show. They show head-to-tail junctions, two unit-to-flank ends, a
   two-copy flank and two inverted flank–unit junctions (S1-01). The copy number is 4–5, not "5, range 4.0–6.5";
   the upper end comes from one library with a GC-linked excess at this locus (S1-02).
2. **The family boundary towards *Mesocestoides* rests on one unit.** Remove a single 103-aa
   *H. taeniaeformis* model, which the authors' own rule does not accept as OAF, and a *M. corti* unit joins the
   family component before any non-cestode unit does (S1-08). Membership of the *M. corti* group is undecided,
   and only the structure comparison can decide it (S1-13).
3. **The two best results are not used.** The T. solium tandem unit is the T. multiceps To18 unit (same length,
   88 % identity end to end, same neighbour), and the arrays with positional homologues in other taeniids have
   bracketed, candidate-free intervals in *H. microstoma*. Neither is in the synthesis (S1-05, S1-11).

None of these needs new wet-lab data; all but the structure comparison are days of work.

## 2. What the revision achieved

- One unit-level membership rule, a family-agnostic unit graph, bottleneck scores, and floors and margins
  written down with their justification.
- A recall calibration with the right conclusion: the searches cannot exclude a homologue that diverged at the
  family's rate.
- Read-depth copy number with nulls, spike-ins, a same-genotype library pair and an honest account of library
  effects; paralogous-variant classification; sample identity.
- Array synteny with evidence grades and outgroup intervals.
- A de-replicated tree matrix from which almost nothing is claimed — correctly.
- Withdrawal of the tiers, the test battery, the z-scores, the "single TSOL18-type gene" statement and the
  assembly-based variation.

## 3. Status of the round-1 points in my field

| round-1 point | status | basis |
|---|---|---|
| R1-01 two inconsistent boundary criteria | **resolved, but the fix has a new problem** | one rule now; the floor it uses is set by a single chained edge (S1-08) |
| R1-02 no seed-independent test of discreteness | resolved in part | unit clustering done and convincing at 35–50 bits (752 / 750 / 709 of 756 units, no non-taeniid unit); unit *detection* still uses family profiles (stated) |
| R1-03 absence without sensitivity | resolved | leave-one-out, simulation, rate extrapolation; over-precise headline number (S1-10); positional evidence unused (S1-11) |
| R1-04 members without FnIII; margin text vs code | resolved | unit-level rule; FnIII-less class separate; margin enforced |
| R1-05 oncA-like expansion ignored | resolved | own rows, same rule |
| R1-06 "only" true by construction | resolved | family-agnostic orthogroup screen; presentation unclear (S1-21) |
| R1-07 no model-based expansion call | resolved by withdrawal | no CAFE call reported |
| R1-08 no read-depth evidence for *T. solium* | **resolved, with new problems** | strong result; arrangement over-stated (S1-01), number over-precise (S1-02), dosage on the round-0 locus list (S1-18) |
| R1-09 no assembly-free cross-species measure | **not resolved** (deferred) | S1-16 |
| R1-10 no genome-wide share control | resolved; **text misreads it** | S1-15 |
| R1-11 soft comparator counts | resolved in part | duplicates and arrays flagged; haplotig and palindrome tests not done (S1-17) |
| R1-12 newer assemblies | resolved in part | three *Taenia* genomes searched; not in synteny or orthology |
| R1-13 "one TSOL18-type gene per *Taenia*" | resolved | withdrawn; and see S1-05, which strengthens the correction |
| R1-14 "single loci" | resolved | evidence delivered |
| R1-15 z-score reference group | resolved | removed |
| R1-16 over-parameterised tree | resolved in part | 518 de-replicated tips, 3 aligners × 2 trimmings + PMSF; still 1,041 parameters on 91–101 columns, tree length ≈ 190; claims reduced accordingly; one residual over-reading (S1-12) |
| R1-17 reconciliation, gene conversion | rejected by the authors — **I accept the rejection** | no timing or independent-expansion claim remains |
| R1-18 no synteny | resolved | 120 positional groups; 2 (not 3) with positional evidence in two genera (S1-28); under-used (S1-05, S1-11) |
| R1-19 selection analysis | deferred — **I withdraw the request** | S1-24 |
| R1-20 structure comparison | **not resolved** (deferred) | now the decisive missing analysis (S1-13) |
| R1-21 labels not clades | resolved in part | nearest-named-type call; clade-based subfamilies still to define (S1-12) |
| R1-22 depletion without outgroups | resolved | five outgroups; only C-type lectins kept; wording (S1-22) |
| R1-23 thin sampling near the Taeniidae node | resolved in part | six non-taeniid cyclophyllideans in the family search; adequate for the claim as now worded |
| R1-24, R1-25, R1-26, R1-27 | resolved | species policy, flatworm core set, tests removed, four denominators |
| R1-28 uniform cross-species locus search | rejected — **I accept** | the census is now a compact, explicitly annotation-based first result |
| R1-29, R1-30, R1-32 locus pipeline | resolved in part | pending runs; low priority for this paper (S1-25) |
| R1-31 benchmark of the locus caller | resolved | recall, boundary error, merges, 6.3 % label precision reported |
| R1-33, R1-34 candidate tiers | resolved | withdrawn; descriptive member table with integrity flags |
| R1-35, R1-36, R1-38 | writing stage | acceptable |
| R1-37, R1-39 | resolved (in part / fully) | acceptable |

Summary of the 39 points: 21 resolved (R1-07 by withdrawal, R1-17 and R1-28 by a rejection I accept, R1-19 by my
withdrawing the request), 10 resolved in part, 2 not resolved (R1-09, R1-20), 3 resolved with a new problem or a
misread result (R1-01, R1-08, R1-10), 3 left to writing.

## 4. What I verified, and what I found

All checks used repository data read-only, ≤ 4 threads; about 12 minutes of compute in total.

| # | check | result |
|---|---|---|
| V1 | H69Y read counts at contig_01408:2240 | reproduced: 53/239, 22/79, 22/80, 8/34, 6/20; Peruvian genotype 2: 0/15 |
| V2 | **Mapping-free copy number** (25-mers unique in the assembly; baseline 135,116 k-mers of 678 BUSCO CDS; `jellyfish --if` on the trimmed reads) | Peru PE: TSOL18 unit **4.50** (IQR 4.1–5.1), TSOL16 contig **4.19**, Tso31 **1.00**, flank 2.2–2.3. GA IIx: 7.3 / 5.4 / 0.86. The mapping-based values (4.53 / 4.10 / 1.04; 6.47 / 5.05 / 1.05) are reproduced: mapper, multi-mapping and GC correction are not the source of the result |
| V3 | Reads at the unit boundary (≥ 20 nt each side) | junction (unit end → unit start) : continuous (unit end → flank) = 75 : 64 (GA IIx), 69 : 28 (Peru PE), 27 : 13 (454 Ti). A single five-copy array with one flank predicts 4 : 1 |
| V4 | Junction-spanning k-mers, copies per haploid genome (Peru PE / GA IIx) | head-to-tail junction 5.4 / 6.2; unit → flank 2.0 / 4.2; inverted junction flank 10,749 ↔ unit 4,610: 0.9 / 2.0; inverted junction flank 9,204 ↔ unit 5,061: 1.1 / 1.2; unit interior control 4.2 / 9.3; flank interior control 2.1 / 3.5 |
| V5 | Entry into the unit start from non-unit sequence | 0 of 77 left-clipped reads in the two paired-end libraries: every unit start is preceded by a unit end |
| V6 | Depth along the unit | Peru PE flat (4.3–4.8 per kb), except the last 750 bp at 6.2 (partial copies, matching the inverted junctions). GA IIx 4.6 in the first 500 bp, 8.4–8.8 over the CDS, no breakpoint in between |
| V7 | GA IIx excess against GC | GA IIx / Peru PE ratio per 500-bp window follows GC: ρ = 0.66 (n = 36); flank alone ρ = 0.63 (n = 26, P = 5e-4); ratio 0.8–1.05 at 40–41 % GC, 1.8–2.0 at 49–50 % |
| V8 | **Cross-species locus alignment** (minimap2 asm20, contig_01408 vs *T. multiceps* LG5:18.17–18.27 Mb) | the unit (36–5,363) aligns end to end at 88 % identity to nine *T. multiceps* units (five direct, four inverted; period 5,366 bp); the flank (6.3–18.1 kb) aligns uniquely (MAPQ 60, 86 %) to the spacer between the two *T. multiceps* arms |
| V9 | TSOL16 contig ends | no head-to-tail junction of the contig; read pairs leave to several contigs (contig_02522: 75 / 196 pairs) |
| V10 | **Join levels on the unit graph** (`unit_edges.tsv.gz`, minimax path from the 16 OAF prototype units) | 31.8 bits reproduced (edge *H. taeniaeformis* TTAC_0001142401/3-93 — human COL14A1). With that one unit removed: first outside unit to join is ***M. corti* MCU_013283** at 29.8 bits (via TsM_000383800), before any non-cestode unit (≤ 29.6) |
| V11 | The bridging unit under the authors' rule | TTAC_0001142401/3-93: best OAF 41.1, best generic 31.7, margin 9.4 → "unassigned", not OAF |
| V12 | Score distribution of the 449 proteome OAF units | 437 ≥ 40 bits; 29 < 50 bits, 24 of them in *H. taeniaeformis* (16) and *E. granulosus* (8); margins: 9 units < 20 bits |
| V13 | Sensitivity of counts to margin (0–20) and floor (25–50) | *T. solium* 41–42, *T. saginata* 59, *T. asiatica* 70–71, *T. multiceps* 84–86: insensitive. *H. taeniaeformis* 25–37, *E. granulosus* 15–23: sensitive. *M. corti* 0 → 2 at a 25-bit floor |
| V14 | Rate behind "predicted recall 0.051" | median of 20 within-genus pairs = 6.47× (range 2.4–18.6); cross-genus EG95 pairs 17.5×; authors' interval for the prediction 0.004–0.29 |
| V15 | Outgroup intervals of the three synteny groups counted as multi-genus | SG001, SG023, SG129: *H. microstoma* interval bracketed by 15 / 12 / 10 anchors, 604 / 140 / 352 kb, no FnIII-like gene, six-frame best hit 0 / 0 / 11 bits |
| V15b | Evidence grades of those three groups | SG023 and SG129: strong rows in *Taenia* and *Echinococcus* (12–14 anchors). SG001 and the *Hydatigera* row of SG129: the non-*Taenia* row is `inherited` (2 anchors), which the authors do not count as positional evidence. The count is 2, not 3 |
| V16 | OAF monophyly in the seven trees | fails in 3; in the MUSCLE gt50 run 27 foreign tips fall inside, two of them human titin domains |
| V17 | Share control | OAF vs size-matched orthogroups: *T. solium* 1.6×, other *Taenia* 0.66–0.85×, *H. taeniaeformis* 6.1× (percentile 98), *E. multilocularis* 2.7× (92), *E. granulosus* 1.9× (90) |

## 5. Assessment of the read-based results

### 5.1 What is sound

- **TSOL18 and TSOL16 are multi-copy; Tso31 is single-copy.** Five libraries, three platforms, two unrelated
  genotypes, and now a mapping-free estimate agree (V2). This is the strongest new result of the study.
- **The baseline and corrections are adequate.** BUSCO-CDS k-mers give the same ratios as GC-corrected depth, and
  no base at the TSOL18 unit is MAPQ 0, so multi-mapping does not create the signal.
- **Homozygosity.** 2–4 heterozygous-looking sites per Mb, mostly shared between isolates, is what a
  self-fertilising hermaphrodite with clonal larvae should show (S1-27). Haplotype duplication is thereby
  excluded as the cause of elevated depth.
- **Withdrawal of assembly-based variation** (16 of 50 checked SNVs are assembly errors) is correct.

### 5.2 What must change

**The arrangement (S1-01).** The reads establish head-to-tail junctions of a 5,363-bp unit, about five per
haploid genome (V4). They do not establish one array. In the Peruvian library, whose depth is flat:

- the unit-to-flank junction is present twice and the flank is at two copies;
- two inverted junctions join the flank to the inside of the unit, each about once per genome, read from both
  strands in a Mexican and a Peruvian library;
- the unit end is at about six copies, the rest at 4.3–4.8;
- no read enters the unit start from outside.

The simplest model that fits these counts is two blocks of head-to-tail units. Each starts with a partial unit
(from about position 4,600 or 5,060) preceded by inverted flank sequence, and each ends in a copy of the flank.
It is not established: flank depth beyond 10.7 kb (2.1–2.9) is lower than the model predicts unless the inverted
pieces are short, and 74–104-bp reads cannot order the blocks. The assembled contig has an N at each of the three
positions where copies diverge (4,610, 5,061, 5,364), so its consensus is a mosaic. *T. multiceps*, where the
homologous locus is assembled, has five direct units, a spacer homologous to the T. solium flank, and five
inverted units (V8). The T. solium reads are compatible with a related arrangement, and the manuscript should
say so, with a figure.

**The number (S1-02).** "4.5 (4.0–6.5), N = 5" should become "4–5 complete units". The 6.5 (CDS 8.0) is the
GA IIx library. Its excess survives without the mapper, but it follows GC along the contig and has no breakpoint
(V6, V7), so it is a library effect at this locus. The pooled Peruvian Y69 fraction (44/159) fits one copy in
four (P = 0.46) better than one in five (P = 0.02). "N = 5 fits every library" is an intersection of wide
intervals and assumes equal copy number in all isolates, which is the unknown.

**"Copies, not alleles" (S1-04).** Accept, reworded. Two caveats belong in the text. Y69 is absent from the third
genotype (0/15, P = 0.013), so the copy that carries it may itself vary between isolates. And the published
TSOL16B is not recovered: its two coding differences are in 20–33 % of reads, its third difference in none.

**Diversity wording (S1-06).** One homozygous genotype per country is n = 2 lines, not two populations. "Fixed
differences" should be "homozygous differences between the two sequenced genotypes (3.4e-5 per bp of callable
single-copy sequence)". Two Mexican genotypes differ at 2e-5, so the figure is not geographic. "None coding at
family loci" has no power (about one expected). No sensitivity is given for the call set.

**Genome size (S1-07).** 190–236 Mb is plausible and sits between the assembly (122 Mb) and the published
cytometric and clone-based estimates (270 and 251 Mb; Aguilar-Díaz et al. 2006). The brief cites none of these
and does not say what the collapsed 15–17 % is. About 20 Mb of windows carry about 100 Mb of excess depth, i.e.
mostly high-copy repeats; a table by annotation class is needed before "the family is collapsed more than
average" can be read.

### 5.3 Alternative explanations

| alternative | status |
|---|---|
| mapping, multi-mapping, GC correction | excluded for TSOL18, TSOL16, Tso31 (V2) |
| unresolved haplotypes | excluded: libraries are homozygous; haplotigs would lower depth, not raise it |
| mitochondrial, NUMT, rDNA | masked by the authors; TSOL18 and TSOL16 contigs carry none |
| contamination by another taeniid or by host DNA | the authors' mitochondrial analysis excludes another taeniid; host reads are well under 1 % of every library; the unit aligns end to end to the *T. multiceps* locus (V8), so it is parasite sequence |
| library-specific amplification | real: GA IIx at TSOL18 (V7); the same-genotype pair differs by 7–21 %. Limits precision, not the multi-copy call |
| segmental duplication vs tandem array | both are present at TSOL18 (S1-01); TSOL16 is not a tandem of its contig (V9) |
| somatic amplification in cyst tissue | cannot be excluded: all five depth-usable libraries contain pig DNA, i.e. are cyst material; the one library with human DNA only (SRR644531, probably an adult worm) is too uneven for depth, though TSOL18 and TSOL16 are above single copy in it too. The conserved array in the *T. multiceps* assembly (V8) argues for a germline structure. Limitation for the Discussion |

### 5.4 The decisive assembly-free analyses (S1-03)

1. Targeted k-mer copy number for every OAF and oncA-like locus in all five libraries, beside the depth ratio
   (prototype: `verification/05`–`06`; 1.5–2.5 min per library).
2. Junction k-mers for each junction of the TSOL18 locus, and PSV k-mers for Y69/H69 and TSOL16 T37M/Y38H
   (`verification/07`).
3. Full 21-mer spectrum of host-filtered reads of SRR524725 and SRR646564 → GenomeScope2: genome size, repeat
   fraction, and whether a half-coverage (heterozygous) peak exists. This decides 190–236 Mb and confirms
   homozygosity without the assembly.
4. Read k-mer spectrum split by copy number in the assembly (KAT / Merqury style): the assembly-free version of
   "15–17 % collapsed".

## 6. The family definition and the absence statement

**Single linkage decides the boundary (S1-08).** As a description of the unit graph, single linkage is fine. As
the definer of the floor it is not: the 32-bit floor is one edge, and it runs through a unit the rule itself
rejects (V10, V11). Without that unit, *M. corti* MCU_013283 (139 aa; margin 12.2 bits over every other class;
next to an oncA-like gene) is inside the component and the floor is 30. The defensible statement is a band:
generic FnIII domains and the *M. corti* small proteins approach the family at 28–32 bits; the named types join
each other at 55–81; 97 % of members score ≥ 40. Within *Taenia* the counts do not move with margin or floor
(V13); they do in *H. taeniaeformis* and *E. granulosus*, the two sets with the weakest models.

**No independent specificity estimate (S1-09).** "0 / 2,194" is by construction, as the brief says. Hold out each
non-cestode species in turn, and classify the five outgroup gene sets already on disk.

**Recall (S1-10).** The design is sound and the conclusion is right. Quote the prediction as "below about 0.3
(central estimate 0.05)" with the rate range, and check the simulator against real pairs on one axis.

**Positional evidence (S1-11).** The brief says absence is "not resolvable". For the two arrays shared by *Taenia*
and *Echinococcus* and for the 45W/Tso31 array, the *H. microstoma* intervals are bracketed, contiguous and empty
of candidates (V15). That is evidence about origin that does not rest on sequence recall, and it should be in F2. A dispersed, diverged
homologue remains possible; the *M. corti* candidates lie on scaffolds without anchors.

**Mixed-architecture genes (S1-14).** Twenty-four models combine an N-terminal OAF unit (97–140 bits) with
oncA-like units. None is verified as one transcript; neighbours in arrays can be fused by annotation. The same
arrangement in four species annotated by different groups argues they are real. If they are, they are the obvious
lead on where the small antigens came from, and the brief does not ask that question.

## 7. Phylogeny, synteny, family size

- **OAF monophyly in 4 of 7 runs is a non-result** and should leave the evidence list (S1-12). A 91–101-column
  alignment cannot place the root of a 405-tip group; in one run human titin domains fall inside it.
- **What rests on stable clades:** 16K, the round-0 "EG95-type" clade (which does not contain the EG95 vaccine
  genes), a *T. solium*-only clade of partial models, and 56 further bipartitions recovered in all seven runs.
  The composition of those 56 — how many span species or genera — is the phylogenetic result and is not tabulated.
  18K is recovered in 7 of 7 runs (minimum UFBoot 92); I would treat it as supported.
- **Synteny.** SG023 and SG129 (*Taenia* + *Echinococcus*, 12–14 anchors) are solid: part of the family's arrays
  predates the split of the two genera. The count of three multi-genus groups is two by the authors' own evidence
  rule; the *Hydatigera* rows and the cross-genus status of the 45W/Tso31 array (SG001) rest on `inherited`
  placements (S1-28). With V8, the 18K array is shared by *T. solium* and *T. multiceps* at the level of the
  repeat unit.
- **"Species differences in family size are genome-wide" is wrong as worded (S1-15).** The control explains the
  *T. solium* deficit only; in *Hydatigera* and *Echinococcus* the family is 1.9–6.1 times larger than
  size-matched families predict (V17).
- **Counts with unknown duplication status** (*T. hydatigena* 715 loci; *T. multiceps* To18 "3–12") should be
  tested or removed (S1-17).

## 8. Minor concerns

- **Discreteness is shown with single linkage only (S1-19).** Quote the average-linkage and MCL results beside it.
  The weakly attached members (29 units below 50 bits) sit almost entirely in *H. taeniaeformis* and
  *E. granulosus*.
- **TSOL16 (S1-20).** The reads say more than "not resolved": no head-to-tail junction of the contig, and read
  pairs leave to several other contigs. It is a multi-copy segment with more than one flank.
- **Family-agnostic screen (S1-21).** "Rank 1 of 351" does not say whether the unit ranked is the OAF, the OAF
  with the oncA-like group, or a merged component. The strictest transposon filter removes the family because a
  de novo repeat library has absorbed it; drop that filter from the summary.
- **C-type lectins (S1-22).** With 24 genes in the monogenean, the reduction maps to cestodes and trematodes, not
  to Neodermata.
- ***D. caninum* contamination (S1-23).** Worth a supplementary table (identity to *T. multiceps*, GC, length,
  duplicated BUSCOs) and a report to NCBI.
- **Synteny count (S1-28).** Two, not three, groups have positional evidence in two genera.
- **Fisher test on elevated loci (in S1-18).** Loci in one collapsed array are not independent; drop the p value.
- **Citations for novelty and for homozygosity (S1-26, S1-27).** Writing stage.

## 9. What is still missing, ranked

**Required before writing**

1. **Structure comparison** (S1-13): OAF vs oncA-like vs generic FnIII vs the *M. corti* candidates and the
   interval genes; decision rule fixed in advance. It decides "taeniid-specific" against "cestode family with a
   fast taeniid branch". 3–4 days; GPU < 3 h.
2. **TSOL18 locus figure with junction and k-mer evidence; revised wording and number** (S1-01, S1-02, S1-03).
   1–2 days.
3. **Cross-species comparison of the 18K locus** (S1-05). The alignment is minutes; the read test of the
   *T. multiceps* palindrome needs one download.
4. **Family boundary: bridge sensitivity and independent specificity** (S1-08, S1-09). 1–2 days.
5. **Outgroup intervals into F2** (S1-11); wording of recall (S1-10), monophyly (S1-12), mixed genes (S1-14),
   share control (S1-15), diversity (S1-06), genome size (S1-07). Mostly text and two tables.
6. **Dosage re-joined to the round-1 loci** (S1-18). Half a day.

**Required only if the corresponding statement stays**

7. **Assembly-free family dosage in comparators** (S1-16): needed for any cross-species size statement and for
   the loci table in the main text. With the k-mer method, about two hours of compute after the downloads. High
   value: it would show whether a multi-copy 18K array is general in *Taenia*.
8. **Haplotig test for *T. hydatigena*** (S1-17): or give no totals.

**Optional, good value**

9. **The *T. saginata* TSA18 "two genotypes" test** (S1-04): are the two published forms (96 % identical, 21
   amino-acid differences) copies within one worm? Public reads; 2–3 days.
10. Simulator calibration against real pairs (S1-10); *D. caninum* contamination table (S1-23).

**Not worth doing**

11. **Selection analysis on 18K, 16K, 45W** (S1-24). These sequences are consensus sequences of collapsed copies
    with paralogous variants; dN/dS would measure paralogue mixing.
12. Gene-tree reconciliation; TBE bootstrap or further alignments of the 96-column tree.
13. Locus-level family assignment for all adhesion families and reciprocal cross-assembly locus comparison
    (S1-25): they re-describe assembly collapse and do not bear on the family paper.

## 10. Novelty

**New, as far as I could establish**

- Read-depth copy number of TSOL18 and TSOL16, and the 5.36-kb head-to-tail unit. Earlier work cloned two
  closely related *tsol16* genes (Gauci & Lightowlers 2003) and reported TSOL18 as conserved among isolates
  (Gauci, Ito & Lightowlers 2006; González et al. 2011). I found no report of TSOL18 copy number above one, and
  no read-depth analysis of any taeniid antigen family.
- Conservation of the 18K repeat unit and its neighbour between *T. solium* and *T. multiceps* (my V8; the
  authors have the data).
- H69Y and T37M/Y38H as paralogous sequence variants.
- Genome-wide near-zero heterozygosity of *T. solium*, and the read-implied genome size.
- Contamination of the *D. caninum* assembly with *T. multiceps* sequence.

**Known, to be cited where the claims are made (S1-26)**

- Collapse of an oncosphere-antigen family in draft assemblies: Gauci et al. 2018 for EG95 in *E. granulosus*;
  resolved by a chromosome-scale genome (Korhonen et al. 2022). The present result is the *T. solium* counterpart
  with read evidence, not a new phenomenon.
- The 45W antigen of *T. ovis* as a multigene family of about six members (Waterkeyn et al. 1995, 1997); the
  conserved exon–module structure of the antigens (Gauci & Lightowlers 2003).
- *T. solium* as a self-fertilising species with cyst genotypes identical to the parental tapeworm (Pajuelo et al.
  2017) and low marker variability (Pajuelo et al. 2015).
- Genome size by cytometry, 270 Mb, and by clone sampling, 251 Mb (Aguilar-Díaz et al. 2006).

**Does the PSV interpretation bear on published variability studies?** Potentially, and the sharpest case is not
*T. solium*: González et al. (2011) report two TSA18 "genotypes" among 23 *T. saginata* isolates, 96 % identical
with 21 amino-acid differences, from PCR products. With a multi-copy 18K array in *Taenia*, co-amplified
paralogues are a live alternative. The brief makes the general claim without testing a case (S1-04).

Sources:
- Gauci & Lightowlers 2003, Mol Biochem Parasitol 127:193 — https://www.sciencedirect.com/science/article/abs/pii/S0166685103000057
- Gauci, Ito & Lightowlers 2006, Mol Biochem Parasitol 146:101 — https://doi.org/10.1016/j.molbiopara.2005.10.014
- González et al. 2011, Mol Biochem Parasitol 176:131 — https://pubmed.ncbi.nlm.nih.gov/21232558/
- Gauci et al. 2018, Parasitology 145:807 — https://doi.org/10.1017/S0031182017001767
- Korhonen et al. 2022, Commun Biol 5:199 — https://pmc.ncbi.nlm.nih.gov/articles/PMC8894454/
- Waterkeyn et al. 1995 / 1997 — https://findanexpert.unimelb.edu.au/scholarlywork/1010701-characterization-of-the-gene-family-encoding-a-host-protective-antigen-of-the-tapeworm-taenia-ovis ; https://findanexpert.unimelb.edu.au/scholarlywork/1010661-sequence-analysis-of-a-gene-family-encoding-taenia-ovis-vaccine-antigens-expressed-during-embryogenesis-of-eggs
- Aguilar-Díaz et al. 2006, Parasitol Int 55:S127 — https://doi.org/10.1016/j.parint.2005.11.020 ; https://www.genomesize.com/result_species.php?id=6437
- Pajuelo et al. 2017, PLoS NTD 11:e0006087 — https://pmc.ncbi.nlm.nih.gov/articles/PMC5746202/
- Pajuelo et al. 2015, PLoS NTD 9:e0004316 — https://pmc.ncbi.nlm.nih.gov/articles/PMC4689449/

## 11. Verdict on the headline claims

| claim in the synthesis | verdict | wording I would accept |
|---|---|---|
| (a) OAF present in every taeniid gene set | **accept** | as is |
| (a) "a discrete cluster … zero false positives by construction … monophyletic in 4 of 7 runs" | **accept with modification** | "OAF units form a single-linkage cluster without non-taeniid units between 35 and 50 bits; the named types join each other at 55–81 bits, generic FnIII domains and a group of *M. corti* proteins approach at 28–32 bits. The tree does not resolve the position of the family among FnIII domains." Add the held-out specificity |
| (b) "not detected in any of 12 non-taeniid species … predicted recall 0.051" | **accept with modification** | "No member was called in 12 non-taeniid species; membership of a group of small *M. corti* proteins is undecided by sequence. The searches would recover fewer than about 30 % (central estimate 5 %) of homologues diverged at the family's rate. At the three array positions tested (two shared by *Taenia* and *Echinococcus*), the bracketed *H. microstoma* interval contains no candidate." |
| (c) 42 genes / 71 assembled loci | **accept** | as annotation- and assembly-limited counts |
| (d) TSOL18 and TSOL16 multi-copy and collapsed | **accept** | as is; add the mapping-free estimate |
| (d) "head-to-tail tandem array … 4.5 (4.0–6.5) … integer N = 5" | **reject as worded** | "TSOL18 lies in a 5,363-bp unit present in 4–5 complete copies per haploid genome and joined head to tail; the locus also contains two unit-to-flank ends and inverted flank–unit junctions, and its order is unresolved. The unit and its neighbour are conserved in the *T. multiceps* To18 array." |
| (d) TSOL16 "4.1 (3.5–5.1), N = 4" | **accept with modification** | "about four copies; not a tandem repeat of the assembled contig" |
| (e) H69Y and TSOL16B "copies, not alleles" | **accept with modification** | "paralogous sequence variants, each on a minority of reads (20–33 %) in two unrelated homozygous genotypes; Y69 was not detected in a third; the published TSOL16B sequence is not recovered exactly" |
| "15–17 % of the assembly at ≥ 1.5×; reads imply 190–236 Mb" | **accept with modification** | add composition, the published 251–270 Mb, and the k-mer spectrum |
| "family dosage 2–3× the assembled value" | **accept with modification** | on the round-1 loci, as sequence dosage, not gene number |
| "each library a single homozygous genotype" | **accept** | add "as expected under self-fertilisation; a pool of identical siblings is not excluded" |
| "fixed Mexico-vs-Peru differences 34.5 / Mb, none coding at family loci" | **accept with modification** | "homozygous differences between the two sequenced genotypes: 3.4e-5 per bp of callable single-copy sequence; none of 4 at family loci is coding (about one expected)" |
| F3 "species differences in family size are genome-wide" | **reject as worded** | see S1-15 |
| F4 *T. multiceps* To18 "between 3 and 12 copies" | **accept with modification** | after S1-05 |
| (h) adhesion-domain repertoire not expanded; C-type lectins few | **accept** | wording of S1-22 |

## 12. What I could not verify

- Full texts of Gauci & Lightowlers 2003 and Gauci et al. 2006 (paywalled). Whether a Southern blot was read as
  single-copy TSOL18, how many isolates were compared, and whether H69Y or T37M/Y38H appeared among them: not
  checked. "10 isolates" is from later citations.
- That no publication reports TSOL18 copy number: based on searches, not on an exhaustive reading.
- The secondary references named in S1-27 (Campbell et al. 2006; Maravilla et al. 2003; Bobes et al. 2010) and
  Waterkeyn et al. 1995 / 1997 were confirmed at title or abstract level only; check before citing.
- The order of the TSOL18 locus. My junction counts are from two libraries and 25-mers; they constrain the model
  and do not determine it.
- Whether the GA IIx excess is technical at loci other than TSOL18. V7 is one contig.
- The inverted junctions as germline structures: reproducible in a Mexican and a Peruvian library at fixed
  positions, which argues against library chimeras, but only long reads would settle it.
- The *D. caninum* contamination, the recall simulation, the tree runs, the synteny anchors and the
  orthogroup screen: read from the authors' tables, not recomputed.
- GenomeScope and whole-spectrum k-mer analyses: specified, not run (compute limit).
- I did not open `data/search/` or `data/loci/`.

## 13. Before writing, and for the Discussion

**Fix before writing** (points marked `yes` in `points.tsv`): S1-01, -02, -03, -04 (wording), -05, -06 (wording),
-07, -08, -09, -10 (wording), -11, -12, -13, -14 (wording), -15, -17, -18, -28.

**Belongs in the Discussion as a limitation**

- Order and phase of the TSOL18 and TSOL16 copies need long reads; none are public.
- Copies diverged by more than 10–15 % are invisible to depth; dosage is a lower bound for old duplicates.
- All depth-usable libraries are cyst material; a somatic contribution cannot be excluded.
- Library and genotype effects cannot be separated with one library per genotype.
- Unit detection uses the family's own profiles; a dispersed, diverged homologue outside Taeniidae cannot be
  excluded.
- Cross-species gene and locus counts are assembly-limited (unless S1-16 is done).
- No selection analysis is possible on collapsed arrays.
