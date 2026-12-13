# Fig 5 — Gene models: data inventory

Status today (re-checked 14:40): B and C **DRAFT-ON-CURRENT-DATA** (WP2-C r2_* tables written 14:28-14:29; freeze 2 with the fragment flag
not cut), **DRAFT** for A
(all inputs on disk; module 06/11 tables pre-date freeze1 -> stale by figio rule; TSOL18 content is membership-independent).

## Panel A — TSOL18: curated, WBPS19 and GenBank models with spliced-read arcs (ready-data)
(a) Spliced reads support the curated 130-aa TSOL18 model, not the WBPS19 or GenBank models.
(b) Inputs:
- `model_exons` locus_id 'SE041' (contig_01408): curated:tsol_wbps:L050 exons 1843-1894, 2088-2393, 2952-2986 (CDS); WBPS:TsM_000390400
  exons 1843-1894, 2088-2393, 2957-3006, 3085-3132.
```
locus_id           model_source  exon_index_genomic  exon_start  exon_end  model_biotype
   SE041 curated:tsol_wbps:L050                   1        1843      1894        curated
   SE041 curated:tsol_wbps:L050                   2        2088      2393        curated
   SE041 curated:tsol_wbps:L050                   3        2952      2986        curated
   SE041     WBPS:TsM_000390400                   1        1843      1894 protein_coding
   SE041     WBPS:TsM_000390400                   2        2088      2393 protein_coding
   SE041     WBPS:TsM_000390400                   3        2957      3006 protein_coding
   SE041     WBPS:TsM_000390400                   4        3085      3132 protein_coding
```
- GenBank model TSMEX_007196 (KAL5965070.1): NOT in model_exons; `gb_cds_alignments` (SAM) record lcl|MIEF01007865.1_cds_KAL5965070.1_7196,
  POS 1843, CIGAR 52M193N326M10204N4D96M56N367M738N318M811N146M -> exons 1843-1894, 2088-2413, then ~12,6xx onward fused with
  TsM_000955400 (draw the break across 2.4-12.6 kb or truncate the window at 3.5 kb with an arrow 'continues into TsM_000955400').
  `tsol_gb_crosswalk` has no coordinates (only the 'gb_spans_multiple_wbps_genes' relation) — the plan's "GenBank coordinates from the
  crosswalk" resolves to the SAM.
- arcs: `intron_support_by_stage` rows locus_id 'SE041' (introns 1895-2087, 2394-2951 curated; 2394-2956 WBPS = contradicted; 3007-3084
  = 3'-UTR intron after the true stop; 'novel' 3011-3084): one row of arcs per stage group with p1u__<stage> > 0 (only 'egg' and a few cyst
  groups have reads); counts per library in `intron_support_by_library`.
```
          model_source  intron_start  intron_end  p1u__egg  p1u__egg_fulldepth  p1u__cyst_evaginated_24-48h  contradicted
curated:tsol_wbps:L050          1895        2087        29                 271                            0         False
curated:tsol_wbps:L050          2394        2951       273                3264                            1         False
    WBPS:TsM_000390400          1895        2087        29                 271                            0         False
    WBPS:TsM_000390400          2394        2956         0                   0                            0          True
    WBPS:TsM_000390400          3007        3084       331                4008                            1         False
                 novel          3011        3084        38                 440                            0         False
```
- per-intron calls: `model_intron_evidence` gene_id 'TsM_000390400' (egg_full_rep1_unique / egg_full_rep2_unique, intron_evidence).
- `model_selection` unit of TsM_000390400: model_selected 'curated:tsol_wbps:L050', stop_vs_reads, utr_junctions_3p (true stop / UTR marks).
(c) Old: `workflow/10_antigen_family/fig_maps.py`, fig_c() lines 173-215 (+ depth() 163-171 for the egg coverage track: DROP). Reuse exon
parsing from `figc_gene_structures_r0` only as a cross-check. Do NOT carry: titles 'WBPS model: wrong_exon_boundaries', 'egg depth max',
'exon RPM', free-text read counts.
(d) Printed: counts on arcs (plotted data); 130 aa = `tsol18_curated_length` (key_numbers, = 130); "1,165 and 3,114" =
`tsol18_egg_spliced_fragments` '1165 / 3114' (sum of rep1 / rep2 over the WBPS model introns 1895-2087 and 3007-3084: 26 + 1139, 245 + 2869).
(e) Pitfalls: p1u__egg is pass-1 at a 10 M-fragment cap (29 / 273 / 331), p1u__egg_fulldepth is full depth (271 / 3264 / 4008): choose
one depth for all stage rows and say so (other stages have only the capped column); 'egg_fulldepth' is not a stage group; intron
coordinates are the intron's first and last base (1-based); x window ~1.5-3.5 kb.

## Panel B — the L084 / L060 pair (draft: S2-03 tables delivered 14:28)
(a) L084 is the 3' half of a two-domain 45W/Tso31-type gene split across contigs; a single-domain transcript is documented at L060 only.
(b) Now on disk (14:28): `joined_models` (23 exon rows; model 'r2:TsM_000120000:3prime_fr...' = the 3' fragment on contig_02710,
exons 2223-2537 and 1695-2004, minus strand), `cross_contig_evidence` (8,158 rows; verdict, evidence_type cDNA_split / EST_split /
rnaseq_junction_spanning_reads; evidence ids X0021, X0052, X0056, X0107, X0121 for L084), `l084_decisions` (decided: the round-1
hybrid is withdrawn; GU338867.1 and GT892870.1 join contig_01079:25066-25121 (last exon of TsM_000085200 = L028) to contig_02710:2537;
GT892185.1 joins contig_08084:386-692 to contig_02710:2276-2537; NOT decided: one or two genes; N-terminus), `model_evidence_classes_r2`
(TsM_000120000 and TsM_000085200 fragment_flag 'proven_by_transcript', gene_group GG002). NOTE: the partner of L084 is TsM_000085200
(L028, contig_01079), i.e. an annotated OAF model — 'L084 is the 3' half' joins two of the 42 annotated models. Also on disk: `model_selection` / `family_member_table`
rows TsM_000120000 (L084, contig_02710, 'revised:...curated5p_WBPS3p' = a round-1 RESTORED hybrid, must not be drawn) and TsM_000334200
(L060, contig_01878); `est_alignments` (accession GU338867 cDNA, GT892284.1); `est_intron_support`; `hybrid_model_tests` (what not to draw).
(d) Printed: counts of split ESTs / read pairs per connector (cross_contig_evidence n_reads_total); key_numbers_r2_gene_models
'junction_spanning_fragments_L084_contig_08084_to_02710_GT892185' = '0 of 59', '..._contig_01079_to_02710_GU338867' = '0 of 0'
(RNA-seq does not span; the joins rest on cDNA/EST).
(e) 'TSO45-4B' appears nowhere except the 152-aa transcript; no signal-peptide/GPI call for TsM_000120000.
(f) Fallback: TSOL18 only in the main figure; three units marked as fragments of one gene; panel to Fig S14.

## Panel C — one tile per gene model (draft: round-2 flags on disk; freeze 2 pending)
(a) Of the annotated gene models carrying family units, a minority is supported by RNA; some are probable fragments of one gene.
(b) `model_selection` (95 units) / `family_member_table`: rows = OAF-only (family_class OAF_member, 39) | mixed (OAF_oncA_mixed, 3) |
oncA-like-only (oncA_like, 15) | loci without a gene model (row_type locus_without_gene_model, 35); EXCLUDE family_associated_noFnIII (3).
Tile colour = model_evidence_class (round 1: RNA_supported 21, RNA_partially_supported 9, contradicted_by_RNA 10, homology_only 39,
not_assessable_single_exon 16 over all 95 rows). Labels: corrected_name (TSOL18, TSOL16A, Tso31 ..., 'unnamed' = no label).
```
      unit_id row_type       gene_id family_class       model_evidence_class model_support_strength  model_unresolved
TsM_000058400     gene TsM_000058400    oncA_like              homology_only                   none             False
TsM_000085200     gene TsM_000085200   OAF_member              RNA_supported          marginal_only             False
TsM_000120000     gene TsM_000120000   OAF_member    RNA_partially_supported                 robust             False
TsM_000121200     gene TsM_000121200   OAF_member not_assessable_single_exon         not_assessable              True
```
Round-2 tile colour = `model_evidence_classes_r2.r2_evidence_class` (95 units: RNA_supported_complete 12, RNA_supported_partial 8,
contradicted 9, fragment_of_gene_split_across_contigs 13, homology_only 37, single_exon_not_assessable 16 = keys r2_units_*);
outline = fragment_flag (proven_by_transcript 8, probable 5, possible_contig_edge_only 18, none 64 over 95 units); groups: `gene_groups_r2`.
The same flag enters freeze 2 (pending) — draw from the r2 table now, switch to the freeze column when it exists; contig-edge mark:
contig_edge_truncated.
(d) "42 annotated gene models carry OAF units (n probable fragments ...)": `n_OAF_annotated_gene_models` = 42, `..._with_fragment_flag_proven`
= 5, `..._probable` = 1, `..._possible` = 2, distinct genes '40-41' (key_numbers_r2_gene_models).
(e) The round-2 classes (6: RNA_supported_complete, RNA_supported_partial, homology_only, contradicted, fragment_of_gene_split_across_contigs,
single_exon_not_assessable) differ from the 5 display classes of consistency_rules — mapping needed. Member table vs freeze: genes agree
(42 / 15 / 3 / 3); loci-without-model rows 35 vs 46 freeze in_OAF loci without member genes (L084, L093 and 10 ORF-only O-loci missing;
L072 extra) — decide which list is row 4. No ranking, no tiers.
(g) `derive/fig5c_tiles.py` from=model_selection,family_member_table,model_evidence_classes_r2,family_loci_membership.

## Data issues to report
- GenBank TSOL18 model coordinates exist only in a SAM under results/integrated/work/ (not in any results table).
- model_selection still carries round-1 'restored' hybrid models (L084, L060 'revised:...curated5p_WBPS3p').
- Member-table locus rows (35) do not match freeze1 OAF loci without member genes (46).
- Round-2 evidence classes are six (incl. fragment_of_gene_split_across_contigs), the display scale has five: mapping needed.
- Two family_associated_noFnIII genes (TsM_000308000, TsM_000501100) carry proven fragment flags and join OAF units (L111, L119): the
  member counts of 2C/5C may need a note (not a membership change; membership is frozen).
