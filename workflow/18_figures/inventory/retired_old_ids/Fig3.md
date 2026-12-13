# Fig 3 — The TSOL18 locus: data inventory

Status today (re-checked 14:40): **READY NOW for A-D** (WP2-B re-ran 40-45 at 14:33-14:37: census 384 rows, k-mers for all 7 libraries,
arcs with k-mer columns, `r2_locus_headlines.md` written); **E draft** (long-read files 14:15, verdict not reported). Contig = `pathogen_TSM_contig_01408` (print "contig_01408"), length 18,098 bp,
coordinates 1-based closed unless stated. Five interpretable libraries (draw only these): SRR522869 (Mexican reference genotype,
454 Titanium), SRR524725 (Mexican genotype A, GA IIx, flag "GC-linked excess at the TSOL18 locus"), SRR522868 (Mexican pool, 454 GS20),
SRR646564 / SRR650708 (Peruvian genotype 1, HiSeq PE / mate-pair). SRR644531 and SRR14668031 are present in every r2 file: exclude.

## Panel A — depth along contig_01408 (ready-data)
(a) Depth over the first 5,363 bp is several times single-copy depth in every library; the flank is at about two copies.
(b) Preferred input `tsol18_locus_depth` (r2_fig_tsol18_locus_depth.tsv, 637 rows = 91 bins x 7 libraries, 200-bp bins for ALL libraries):
x = bin_start1..bin_end (bp -> kb), y = ratio_gc_corrected (depth / single-copy depth, module GC curve at 1-kb context);
GC track = gc_bin (fraction); N positions: n_positions > 0 bins and `tsol18_locus_features` feature_type 'N_in_assembly' (4,610, 5,062,
5,364 'mosaic consensus'; 17,559 plain N); unit boundary 5,363 | 5,364 (feature 'unit').
```
 bin_start1  bin_end   library            platform  baseline  ratio  ratio_gc_corrected  gc_bin  n_positions   region
       5201     5400 SRR524725     Illumina GA IIx     32.23  7.890               6.960  0.5276       5364.0 boundary
       5401     5600 SRR524725     Illumina GA IIx     32.23  3.580               3.314  0.4500          NaN    flank
       5201     5400 SRR646564 Illumina HiSeq 2000     21.43  5.593               5.575  0.5276       5364.0 boundary
       5401     5600 SRR646564 Illumina HiSeq 2000     21.43  1.958               1.930  0.4500          NaN    flank
       5201     5400 SRR650708 Illumina HiSeq 2000     15.43  7.749               7.390  0.5276       5364.0 boundary
       5401     5600 SRR650708 Illumina HiSeq 2000     15.43  2.675               2.577  0.4500          NaN    flank
```
Grey single-copy band: `locus_depth_tracks_r1` null_band_lo_union5 / null_band_hi_union5 (0.52-1.59, contig_01408 rows; same for all
bins) — the r2 depth file has no band. Gene track: `tsol18_locus_features` CDS_exon rows (curated TSOL18 1843-1894, 2088-2393,
2952-2986) + TsM_000955400 exons from `model_exons` (model_source 'WBPS:TsM_000955400', 11,403-15,153); H69Y triangle at 2,240
(feature 'variant_site').
Alternative (round 1): `locus_depth_tracks_r1` — 454 libraries in 500-bp bins, bin_start0 0-based, ratio_all_gc; same numbers within
rounding; contains SRR644531 (drop).
(c) Old: `workflow/12_reads/18_fig_depth_tracks.py`, main() lines 107-200 (panel loop at 115-151; step lines line ~131; junction text
line ~175 'tandem-unit junction (5,363 | 5,364)'; H69Y note line ~181 'Y69 in 22-30 % of reads'). Reuse: step drawing with
where='post' and clipping at ymax with an over-range mark. Do NOT carry: the 'tandem-unit junction' label, the H69Y percentage note
(moves to Fig 4C), the Peru2 thin line, colours.
(d) Printed: no number on the depth axis (no copy number label). Optional "5,363 | 5,364" from the features table (unit end 5363).
(e) Pitfalls: GA IIx unit ratio ~5.2 vs ~4.5 others: flag, never as a range end; library_label in the file ('Mexico GA IIx PE 2x74',
'Peru1 HiSeq PE 2x100'...) is NOT the display label; features label 'TSOL18 L050 CDS exon 1' contains internal id L050.

## Panel B — junction arcs (status: data on disk; plan said pending)
(a) Clipped and split reads join unit end to unit start, and define unit-to-flank ends and inverted flank-unit junctions.
(b) `tsol18_junction_census` (384 rows) IS in the shape Fig 3B needs: class, both breakends on contig_01408 (bp1/bp2 pos + side),
orientation, insert_nt, reads per library (n, non-duplicate templates; evidence_type split_reads / read_pairs) and copies per
haploid genome with NB 95 % interval (copies, copies_lo95, copies_hi95; copies_gcmatched = sensitivity). Filter evidence_type ==
'split_reads', library in the five, junction_class in HT, EF, INV_4610, INV_5061, SPACER, CONTIG_END (REF/CONTROL/UNCLASSIFIED are
calibration rows, not arcs; CENTER_PAIRS = read pairs across the two partial unit ends, LINKAGE = 454 reads / pairs linking junctions:
Table S12).
```
 junction_id junction_class  bp1_pos bp1_side                bp2_contig  bp2_pos bp2_side orientation  insert_nt   library  n  copies  copies_lo95  copies_hi95
          HT             HT     5363        R pathogen_TSM_contig_01408      1.0        L      direct        0.0 SRR646564 83  5.2940         3.64         8.01
          EF             EF     5363        R pathogen_TSM_contig_01408   5365.0        L      direct        0.0 SRR646564 30  1.9130         1.18         3.18
    INV_4610       INV_4610     4611        L pathogen_TSM_contig_01408  10750.0        L    inverted       13.0 SRR646564 15  0.9567         0.51         1.78
    INV_5061       INV_5061     5062        L pathogen_TSM_contig_01408   9205.0        L    inverted       26.0 SRR646564 24  1.5310         0.90         2.62
 SPACER_9235         SPACER     9235        R               unassembled      NaN      NaN    unplaced        0.0 SRR646564  9  0.5740         0.25         1.21
SPACER_10859         SPACER    10859        R               unassembled      NaN      NaN    unplaced        0.0 SRR646564  4  0.2551         0.07         0.70
   END_05397     CONTIG_END    18098        R pathogen_TSM_contig_05397      1.0        L      direct        0.0 SRR646564 10  0.6378         0.30         1.30
   END_05389     CONTIG_END    18098        R pathogen_TSM_contig_05389   1611.0        R    inverted        0.0 SRR646564 22  1.4030         0.81         2.44
```
Class mapping to the plan's legend: HT -> head-to-tail (arc above, 5363 -> 1); EF -> unit-to-flank (5363 -> 5365, through the contig N at
5364); INV_4610 (4611L-10750L, 13-nt insert) and INV_5061 (5062L-9205L, 26-nt insert) -> inverted flank-unit (arcs below);
CONTIG_END END_05397 / END_05389 -> to another contig (flank end 18,098 continues into contig_05397:1 (+) and contig_05389:1611 (-));
SPACER_9235 / SPACER_10859 -> to unassembled spacer sequence (no class in the plan: draw as 'to another contig / unassembled' or ask the
lead). The plan's "two unit-to-flank ends" = the EF junction present about twice (r2_locus_headlines.md section 1: EF 1.91 [1.2-3.2]
Peru PE; k-mers 1.97), not two different junctions.
Convenience file `tsol18_junction_arcs` (60 rows, rewritten 14:37) = census split-read rows + junction k-mer copies (kmer_* filled for
the three k-mer-usable Illumina libraries only). k-mer copies per junction: `tsol18_junction_kmers` feature_type 'junction', all 7 libraries,
kmer_usable == 'yes' for SRR524725 / SRR646564 / SRR650708 (HT: 6.21 / 5.38 / 5.18).
(c) No old figure. WP2-B quick look: `workflow/12_reads/44_fig_tsol18_locus_data.py` quicklook() lines 182-238 (arc geometry only).
(d) Printed per arc: copies with interval per library set (columns copies, copies_lo95, copies_hi95). No key-number TSV exists for any
junction: WP2-B's numbers are prose in `tsol18_locus_headlines` (r2_locus_headlines.md) — print from the plotted data frame (allowed)
or request keys.
(e) copies_hi95 capped at 59.99 (grid end) for low-depth libraries; SRR644531/SRR14668031 copies are "not interpretable"
(library_note); n counts templates once even when seen at both breakends; mate-pair split counts usable, pair counts confounded
(pair_geometry). Noise clusters (`tsol18_clip_clusters` verdict 'noise') are not drawn (Table S12).
(g) Derive `derive/fig3b_arcs.py` (filter + class mapping + per-class summary over the five libraries) from=tsol18_junction_census,tsol18_junction_kmers.

## Panel C — arrangements that fit (status: data on disk; plan said pending)
(a) Arrangements compatible with depth and junctions; none resolved.
(b) `tsol18_models_schematic` (one row per drawn piece; model, element order, piece U/Ue4611/Ue5062/F/Fp*/SP/X97/X89/UNK, strand,
start1/end/length) with label; `tsol18_arrangement_models` (description, segments) and `tsol18_arrangement_fit` (SUMMARY rows) give why.
```
model family                    label  element   piece strand  start1     end  length
M4_N5     M4 compatible, not resolved        1     UNK      +     NaN     NaN     NaN
M4_N5     M4 compatible, not resolved        2     X89      +     1.0  1611.0  1611.0
M4_N5     M4 compatible, not resolved        3       F      -  5365.0 18100.0 12730.0
M4_N5     M4 compatible, not resolved        4       U      -     1.0  5363.0  5363.0
M4_N5     M4 compatible, not resolved        5       U      -     1.0  5363.0  5363.0
M4_N5     M4 compatible, not resolved        6  Ue4611      -  4611.0  5363.0   753.0
M4_N5     M4 compatible, not resolved        7 Fp10750      + 10750.0 10860.0   110.0
M4_N5     M4 compatible, not resolved        8      SP      +     NaN     NaN   146.0
```
(e) DATA DIFFER FROM THE PLAN: only family M4 (inverted arms of head-to-tail units, partial ends facing across a ~326-bp spacer,
each arm ending in a flank copy) is 'compatible, not resolved' (M4_N4/N5/N6); M2a ("two separate head-to-tail blocks", the plan's
first model) is 'census-compatible, excluded by linkage'; M1 (single array), M1b, M3 (T. multiceps-like palindrome), M4b 'excluded'.
The plan's caption "two blocks ... or an inverted arrangement as in T. multiceps" must be re-worded by the lead. complete_units_N
(4-6) must not be printed: one arrow + break mark per block.
(g) Derive `derive/fig3c_models.py` keeping one N per family (e.g. N5) for drawing, from=tsol18_models_schematic.

## Panel D — dot plot against T. multiceps (status: data on disk)
(a) Unit and neighbouring sequence conserved in the T. multiceps To18 array: 5,363 against 5,366 bp, 88 % identity.
(b) `xsp18k_dotplot`: query == 'tsol_contig01408' and target 'tmul_LG5:18090001-18280000' (17 segments; t_start/t_end ABSOLUTE
LG5 bp; window of the plan 18.17-18.27 Mb: 12 segments start inside it, one more (18,159,675-18,172,344, flank, inverted) overlaps its left edge); colour = strand (+ direct / - inverted); identity 0-1.
```
 q_start  q_end  t_start    t_end strand  identity  aln_len
    3749   5507 18177002 18178754      -   0.89034     1760
     174   5363 18178840 18184032      +   0.88031     5222
      37   5363 18184069 18189398      +   0.88076     5359
      37   5363 18189435 18194764      +   0.88076     5359
      37   5363 18194801 18200130      +   0.88076     5359
      37   5750 18200167 18205918      +   0.86897     5785
```
Unit grid lines: x from `xsp18k_tmul_units` (A1-1..A1-5 direct, A2-5..A2-1 inverted, unit_start_extrap/unit_end_extrap), y at 5,363
(and partial ends 4,610 / 5,062 from tsol18_locus_features); gaps: `type18_16_arrays` gap_runs / `tmul_pacbio_gap_edges`
(gap1 18,229,560-18,229,659; gap2 18,260,104-18,260,203); T. multiceps spacer = J segments / 'spacer unique part' 18,210,545-18,229,559.
(d) Printed: 5,363 (T. solium unit; features 'unit' end), 5,366 (T. multiceps: period_to_left_neighbour of complete units in
xsp18k_tmul_units), identity 0.88 (identity_to_tsol_unit 0.88076 of complete units; `xsp18k_alignments`). No key exists for
5,363 / 5,366 / 88 %: derive from these columns.
(e) The plan's file name r2_xsp_18K_unit_alignment.tsv does not exist: r2_xsp_18K_dotplot_segments.tsv is its content (chosen).
88 T. multiceps self-comparison rows in the same file: filter query.

## Panel E — T. multiceps long reads (draft, conditional)
(a) Long reads test whether the assembled To18 array (5 direct units, spacer, 5 inverted units, gaps) is real.
(b) `tmul_array_longreads` (283 segments of 55 reads: read, read_rank, read_len, seg_start/seg_end in READ coordinates, seg_type
unit+ / unit- / J_left / J_arm2 / J_ambiguous / non-unit); `tmul_pacbio_units_per_read` (435 unit-carrying subreads; molecule!);
`key_numbers_tmul_pacbio` (key/value: e.g. reads_spanning:* rows, max_head_to_tail_units_one_read = 6,
'reads_spanning:whole arm 1 from X4 to J_arm1' = 0, arm_diff_median_own_allele_fraction_arm2pos 0.941 vs arm1pos 0.088).
```
             read  read_rank  read_len  seg_start  seg_end seg_type                 detail
SRR6902696.583354          1     27656          3     1300    unit-  probe 1-1282 id 0.846
SRR6902696.583354          1     27656       1300     6913    unit-  probe 4-5366 id 0.839
SRR6902696.583354          1     27656       6932    12467    unit-  probe 1-5353 id 0.849
SRR6902696.583354          1     27656      12470    18009    unit- probe 39-5366 id 0.841
```
(d) Printed counts of spanning reads: from key_numbers_tmul_pacbio rows 'reads_spanning:*' (count molecules, not subreads).
(e) Plan's name r2_tmul_to18_longread_spans.tsv does not exist: chosen r2_fig_tmul_array_longreads.tsv (figure-ready segments).
Result is not yet stated by WP2-B (supported / not supported / not decided): if not decided the panel moves to Fig S12 and the text says
"3 to 12" from the assembly (`tmul_to18_copies_if_palindrome_artefact` = 3, `tmul_to18_genome_loci` = 12 in key_numbers).
(f) Pending: WP2-B B2 verdict; producer 66 edited 14:14, outputs 14:15.

## Data issues to report
- Census libraries: 7 incl. SRR644531 / SRR14668031 with copies up to 49 (Zambia HT): figure code must filter.
- (resolved 14:37) arcs and k-mer tables were incomplete at 14:00 (1 library); now complete. Registry keeps not_before 14:02:30 on arcs.
- Zambia (SRR14668031) carries TSOL18 unit reads at ~30x its 0.43x baseline (headlines: 'unexplained (contamination cannot be excluded)'):
  never draw it; relevant to Fig 4C (its H69Y 0/17 reads).
- Fig 3C: compatible set = M4 only; M2a (two blocks) excluded by linkage — the plan's wording no longer matches the data.
- No WP2-B key numbers (junction copies, unit length, identity) in any key TSV; only prose in r2_locus_headlines.md.
