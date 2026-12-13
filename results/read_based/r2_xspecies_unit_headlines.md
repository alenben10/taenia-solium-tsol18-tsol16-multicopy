# Round 2, B2: the 18K unit across species and the T. multiceps To18 array in long reads: headline numbers

Scripts and column dictionaries: `workflow/12_reads/README_r2_xspecies_unit.md`. Identity = matching columns / all
alignment columns (gaps count; N counts as a mismatch). No p-values are used.

## 1. Downloads (`manifests/reads_xspecies_runs.tsv`)
9 of 9 runs PASS: SRA size and md5 equal to the NCBI locator record, `vdb-validate` ok, and organism, BioProject, BioSample
(= the BioSample of the assembly), platform and layout as expected (SRA runinfo, ENA filereport and NCBI Datasets agree).
Total 39.5 GB of .sra in `data/reads_xspecies/sra/` (kept). No accession disagreed with the brief.

## 2. T. solium unit vs T. multiceps (Task 2a; `r2_xsp_18K_tmul_units.tsv`, `r2_xsp_18K_tsol_vs_tmul_alignments.tsv`)
* The referee's alignment reproduces exactly. The T. solium unit (5,363 bp) aligns colinearly to every T. multiceps array
  unit at 0.8808 identity over 5,359 columns (minimap2, T. solium 36-5,363; complete units) and at 0.8804 over 5,395
  columns with blastn (T. solium 2-5,363). The referee counted nine units: there are ten array hits, because arm-2 unit
  A2-1 (the outer one) is cut by gap run 2 (T. solium 1,487-5,363 only).
* T. multiceps period: 5,366 x 4 in arm 1; 5,366, 5,366, 5,363, 5,364 in arm 2 (reference-unit position 3,000 projected
  onto the genome). T. solium unit 5,363 bp. Unit boundaries agree: T. solium unit position 5,363 projects onto the last
  base of every T. multiceps unit; position 1 lies 35 bp before the first aligned base, closing the 5,366-bp period.
* Arm 1 = A1-1 (partial: starts at unit position ~173, preceded by X4, an inverted partial unit of 1.6 kb), A1-2..A1-5
  complete; arm 2 = A2-5..A2-2 complete, A2-1 partial at gap 2. Within arm 1 the units are 0.99981-1.00000 identical,
  within arm 2 0.99897-0.99981, between arms 0.99925-1.00000 (`r2_xsp_18K_tmul_unit_pairs.tsv`).
* Unit copies outside the arms (all homologous to the 5.4-kb unit): X1 = L357 (LG5:15,442,303-15,446,415, from unit
  position 1,254, identical to A1-5 at 1.00000 over 4,113 bp, followed by the T. solium flank homolog); X2 + X3 at
  LG5:18.10 Mb (X3 nearly complete, 0.909 to the T. multiceps unit, 0.858 to the T. solium unit; X2 an inverted partial);
  X4 (see above); X5 on tig00000413_pilon (0.995; see 4.3: not a separate copy in the reads). The assembly holds 12.80
  unit-equivalents in total, 9.69 of them in the two arms.
* Arm 1 vs arm 2 (mirror register, 30,450 columns, 0.99632, NM 112, as in the round-1 table): 107 difference events,
  103 of them in the ~5-kb non-unit segment next to the spacer (J_arm1 18,205,497-18,210,544 vs J_arm2
  18,229,660-18,234,753) and 4 in the units. The arms are therefore identical in their units and differ only in J.
  Shifted by one unit the arms match at 0.99977 over 21,298 columns.
* Flank: in the referee's 100-kb region the T. solium flank (contig 6,329-18,089) aligns once, to the spacer right
  after arm 1 (LG5:18,210,259-18,221,957; 0.8565 over 11,847 columns; MAPQ 60 in the region, 51 genome-wide for the
  flank alone). It lands on the arm-1 side of the spacer, 4.76 kb after the last arm-1 unit, not next to arm 2 and not
  at the palindrome centre. Disagreement with "uniquely": genome-wide the flank also aligns downstream of the single unit
  X1 (L357; 0.853 over 7,932 columns + 0.832 over 4,417), inverted left of arm 1 (LG5:18,159,675-18,172,344, 0.780 over
  12,918) and in pieces at 18.10 Mb. The ~4.8-kb segment between unit end and flank (J) is present in T. multiceps (arm 1,
  X1, X4), T. saginata and T. asiatica (unit end to flank 4,762-4,817 bp) but not in T. solium (965 bp).
* T. solium breakpoints projected onto T. multiceps (`r2_xsp_18K_breakpoints_in_tmul.tsv`): 4,610 and 5,061/5,062 fall
  753 and 300-301 bp before the end of every unit (internal unit positions); 5,363/5,364 = every unit end; flank 9,204,
  9,230 and 10,749 fall in the unique spacer 2.6-4.1 kb past the end of the arm-1 inverted self-hit (7.6-9.1 kb after
  the last arm-1 unit) and in the inverted flank copy left of arm 1. None coincides with a unit end used by an inverted
  junction, an arm end, a gap edge or the palindrome centre (18,220,122). The T. multiceps inverted junction (X4 edge at
  unit position ~3,755 | unit start ~173) has no counterpart among the T. solium junctions. Note: the T. solium N bases
  lie at 4,610 and 5,062 (the brief's 5,061 is a C) and the Huang and Puno assemblies break their unit contigs at
  4,611-4,666.
* T. solium self-comparison: no internal repeat of the unit; one 137-bp inverted match (0.832) between unit 10-146 and
  flank 8,347-8,483, and one direct 510-bp match (0.667) inside the flank (`r2_xsp_18K_tsol_self_hits.tsv`).
* Supported wording: "The unit (5,363 bp in T. solium, 5,366 bp in T. multiceps; 88 % identity over its full length) and
  its neighbouring sequence are conserved between the two species: a repeated 18K unit predates their divergence."
  Dot plots: `r2_xsp_18K_dotplot.png` / `r2_xsp_18K_dotplot_segments.tsv`.

## 3. Other genomes (Task 2b; `r2_xsp_18K_unit_summary.tsv`, `r2_xsp_18K_unit_hits.tsv`)
| genome | unit hits (minimap2 asm20) | unit-length | identity to T. solium unit | arrangement |
|---|---|---|---|---|
| T. solium WBPS | 1 | 1 | 1.000 | unit = contig start, flank follows (gap 1 bp) |
| T. solium Mexico | 2 | 1 | 1.000 | full unit + flank; inverted unit end (5,063-5,363) at the contig start |
| T. solium Huang / Puno | 2 / 2 | 0 / 0 | 1.000 | unit 1-4,666 on a 4.7-kb contig + a 507-bp contig (4,611-5,118); flank on other contigs |
| T. multiceps | 15 | 10 | 0.858-0.896 | see section 2 |
| T. saginata | 2 | 1 | 0.867 (0.946 to the T. multiceps unit) | complete unit + a second, partial unit in the same orientation (start-to-start 5,504 bp) ending 192 bp from the scaffold end; inverted-orientation flank 4.8 kb away |
| T. asiatica | 7 on 4 scaffolds | 1 | 0.834-0.921 (0.961 to the T. multiceps unit) | complete unit next to an X4-like inverted partial unit at a scaffold start (Scaffold01640); 5 of 7 hits within 1 kb of a scaffold end |
| T. crassiceps / T. pisiformis / T. hydatigena | 0 (asm20, megablast) | 0 | dc-megablast only: 0.681-0.687, 0.655-0.742, 0.660-0.759 | 3, 14, 16 segments of 0.2-3.8 kb covering unit positions 1,662-2,754, 1,653-2,765 and 148-5,205; each genome has inverted pairs of segments 2-20 kb apart |
| H. taeniaeformis, E. granulosus, E. multilocularis | 0 | 0 | no hit >= 200 columns even with dc-megablast | no nucleotide-level homology |
In T. saginata and T. asiatica the assembled 18K units sit at scaffold ends or next to further partial units; these
assemblies cannot give a copy number. Never write "one TSOL18-type gene" for them.

## 4. In-silico digest (Task 2c; `r2_tsol18_unit_insilico_digest.tsv`)
No enzyme of the older Southern-blot literature is named in the repository; 40 common 6-cutters were used. In the
T. solium unit 16 enzymes cut exactly once (BamHI, PstI, BglII, EcoRV, XhoI, NcoI, NdeI, SalI, SpeI, ApaI, ScaI, DraI,
AseI, BclI, BsrGI, NruI): a head-to-tail array gives one 5,363-bp band carrying the whole CDS, whatever the copy number;
only the array-end fragment differs (e.g. PstI 4,711 bp, BamHI 8,690 bp, EcoRV 10,534 bp into the flank). 15 do not cut
the unit (including EcoRI, HindIII, XbaI, SacI, KpnI): one large fragment of >= n x 5,363 bp. Nine cut 2-4 times
(e.g. PvuII: 3,799 + 1,113 + 451, CDS on 3,799). No site overlaps or could be created by the N bases. BamHI, SalI, ApaI
and ScaI cut once also in the T. multiceps unit; EcoRI and HindIII, which do not cut the T. solium unit, cut the
T. multiceps unit 3 and 1 times.

## 5. T. multiceps PacBio test (Task 3)
Reads (`r2_tmul_pacbio_read_stats.tsv`): 1,793,873 Sequel subreads, 18.35 Gb (76.3x of 240.6 Mb), N50 15,392, max
72,832, 93.3 % mapped. Subreads, not CCS; SRA dropped ZMW names, but consecutive spots behave as subreads of one ZMW
(340,344 of 1,588,072 consecutive pairs overlap on opposite strands vs 201 of 1,559,339 pairs 1,000 spots apart), so
reads are collapsed to molecules by consecutive spot numbers. Depth baseline: 64.9 (367 single-copy BUSCO genes; 5-95 %
50.9-80.4).

Summary: `r2_tmul_pacbio_array_summary.tsv`.
* Unit reads (assembly-independent bait: T. multiceps unit probe on every read): 435 reads = 337 molecules, 840 unit hits.
  Units per read 1:196, 2:142, 3:55, 4:23, 5:11, 6:8. Longest head-to-tail chain per read 1:283, 2:77, 3:52, 4:15, 5:5,
  6:3; 75 reads / 63 molecules carry >= 3 head-to-tail units; 2 molecules (3 subreads) carry 6 (truncated terminal
  units counted; none has flanking sequence). Period on raw reads 5,442 (n = 149), 5,386 after correcting for the
  raw-read insertion excess (1.0104 read bp per unit bp): the 5.37-kb period exists on single molecules.
* Inverted junctions on reads: X4-type (inverted partial unit at unit position ~3,750 | unit start ~170) at arm 1 in
  68 junctions on 67 reads / 55 molecules and at the look-alike X2|X3 locus (18.10 Mb) in 53 / 45. One tail-to-tail unit|unit read
  (SRR6902695.46249) is mirror-symmetric (J_left-X4-U-U | U-U-X4...), the signature of a missed-adapter subread, and is
  set aside. No other unit-unit inverted junction is seen, so no read crosses the palindrome centre.
* Array ends seen (`r2_tmul_pacbio_array_ends.tsv`): (a) outer end J_left - X4(inverted) | units, spanned by 6 reads in
  one MAPQ-60 alignment from J_left to A1-3, with >= 5 units after X4 on single reads (SRR6902696.180632,
  SRR6902696.424073); (b) inner end units | J | spacer, spanned by 7 reads in one MAPQ-60 alignment from A1-4 through J
  into the spacer, with up to 5 units before J (SRR6902696.363269, SRR6902696.315185). No read spans the whole array from
  X4 to J (0 reads), so the array length on one molecule is >= 6, not measured end to end.
* Arm-specific sequence (`r2_tmul_array_arm_differences.tsv`): of the 59 SNV differences between the arms (all in J),
  reads at the arm-1 position carry the arm-2 allele at 54 sites and reads at the arm-2 position at 56. Overall 2,275
  read bases carry the arm-2 allele and 381 the arm-1 allele (5.97:1). Both arm sequences are supported at 2 sites only,
  and at 3 sites (D019, D020, D063) both positions carry the arm-1 allele. J typing of whole read segments (J_arm1 /
  J_arm2 / J_left, score margin >= 30): J_arm1 0 reads, J_arm2 55 reads (46 molecules), J_left 139 (110). The assembled
  J_arm1 shares the J_left allele at 56 of 59 sites (a paralog-collapse error); reads carry one inner J sequence, the one
  the assembly placed at arm 2, and it sits at the arm-1 position (between arm-1 units and the spacer).
* Depth (`r2_tmul_array_depth.tsv`, MAPQ >= 0 / >= 1, ratio to baseline): J_left 1.13/0.95, X4 1.04/1.01, arm-1 units
  0.76/0.53 per copy, J_arm1 0.50/0.48, spacer 0.52/0.50, J_arm2 0.29/0.27, arm-2 units 0.35/0.14 per copy, falling to
  0.07 at A2-1. Depth ramps to near 0 towards both gap runs from both sides; no read spans either gap. The 5 reads ending
  <= 10 kb before the right edge of gap 2 with >= 1 kb clipped towards it have their clipped part on LG5:17.84 Mb (1),
  LG5:18.90 Mb (2), LG4 (1) or unaligned (1), and none contains unit sequence (`r2_tmul_pacbio_gap_edges.tsv`).
* Copy number from long reads (median per-base probe coverage / median of 40 single-copy control windows; null = spread of
  the controls, 5-95 % 0.718-1.172):
  all unit-like copies 7.81 (6.67-10.88); T. solium probe on the baited reads 7.17; array units after subtracting the
  single-copy non-array copies covering each probe segment: 5.81 (4.81-8.49), 5.78 (4.64-8.84), 5.64 (4.23-9.43).
  Assembly-based depth gives 5.42 array units (MAPQ >= 0). Assembly: 9.69 array units.
* Verdict. Interpretations stated in the brief: palindrome real -> both arm sequences at single-copy depth and ~10 array
  units; haplotig -> two arm haplotypes at about half depth each; assembly duplication -> one arm sequence only. The reads
  show one J sequence (0 J_arm1 reads; arm-2 alleles at 54/59 sites even at the arm-1 position), ~5.6-5.8 array units
  per haploid genome (null range ~4.2-9.4), one outer and one inner array end, and no unit sequence beyond gap 2. This fits
  an assembly duplication of the array and its J segment (arm 2 between the two gap runs), not a second arm and not a
  haplotig. Supported statement: "n = 63 molecules carry >= 3 head-to-tail units; the longest carries 6; one arm sequence
  is supported (arm-2 alleles 2,275 : arm-1 alleles 381 read bases); the outer (X4) and inner (J) array ends are spanned;
  the inner arm-2/spacer junction and the second outer end are not; long-read copy number of the array 5.6-5.8 units per
  haploid genome (control null 4.2-9.4); all unit-like copies 7.8 (6.7-10.9)." The T. multiceps "3-12" becomes "about 6
  array units (reads), plus single copies elsewhere".

## 6. What stays open
* The exact number of array units on one molecule (no read spans X4 to J; >= 6 on two molecules, depth ~5.6-5.8 per
  haploid): the two haplotypes may differ (e.g. 6 and 5); the reads cannot decide.
* The spacer after J is at 0.50 of single-copy depth over 19 kb (MAPQ >= 1 as well): a heterozygous structural difference
  or a further assembly problem; not resolved.
* Whether the three species' J-like insertion and the inverted partial units (X4 in T. multiceps, Scaffold01640 in
  T. asiatica) are homologous events was not tested beyond the alignments listed.
* Illumina k-mer copy number in T. multiceps, T. saginata, T. asiatica and T. hydatigena is the next agent's task
  (all .sra files are on disk).

## Erratum / cross-reference (2026-12-13, B-integration)
* Section 5, "X4-type ... at arm 1 in 68 reads / 55 molecules": 68 counts junctions; they lie on 67 reads
  (55 molecules); at the X2|X3 locus 53 junctions on 53 reads (45 molecules) (`r2_tmul_pacbio_units_per_read.tsv`;
  `r2_tmul_array_reconciliation.tsv`: 122 X4-type junctions on 121 reads).
* Section 5 verdict, "about 6 array units (reads)": superseded by the reconciliation of
  `r2_xspecies_reconcile_thyd_headlines.md` section 1b (eight definitions, 5.3-7.8; see its erratum).
* Section 6, last item: the Illumina k-mer copy number of the other species is in `r2_xspecies_copy_number_headlines.md`.
