# Fig 4 — Copy number and differences between copies: data inventory

Status today: **PENDING** (C, D need the Zambian egg-library rows of S2-01; A has depth and k-mers (all three Illumina libraries since
14:33) but not the S1-02 joint estimate; B needs the S1-18 re-join; E needs S2-06). Draft versions are possible for A (depth only) and, as test
renders, for B/C/D on the current files.

## Panel A — copies per haploid genome, depth and k-mers (depth ready; k-mers partial)
(a) Two methods give 4-5 complete TSOL18 units and about four TSOL16 copies; Tso31 at single-copy depth.
(b) `copy_number_named_loci` (copy_number_cross_library.tsv) rows:
'UNIT|TSOL18_tandem_unit|pathogen_TSM_contig_01408:1-5363' (TSOL18 unit), 'UNIT|TSOL18_downstream|...:5364-18098' (flank),
'CONTIG|pathogen_TSM_contig_02541' (TSOL16 contig), 'OAF|tsol_wbps:L012|CDS_union' (Tso31), 'OAF|tsol_wbps:L013|CDS_union' (Tso31-like
L013), class == 'busco10_single' (5 single-copy controls). Wide -> long over ratio_/ci_lo_/ci_hi_<run> for the five runs; grey band =
range of the controls (or null_lo/null_hi).
```
                                                  target_id named_antigen  ratio_SRR524725  ratio_SRR522869  ratio_SRR522868  ratio_SRR646564  ratio_SRR650708  ci_lo_SRR646564  ci_hi_SRR646564
UNIT|TSOL18_downstream|pathogen_TSM_contig_01408:5364-18098        TSOL18           3.0112           1.8476           2.0074           2.1938           2.6590           1.8516           2.3582
   UNIT|TSOL18_tandem_unit|pathogen_TSM_contig_01408:1-5363        TSOL18           6.4739           4.1043           3.9707           4.5276           5.6676           3.8214           4.8668
                               OAF|tsol_wbps:L011|CDS_union    TSO45-type           2.8393           2.2504           2.1366           1.9638           2.3407           1.5858           2.5382
                               OAF|tsol_wbps:L012|CDS_union         Tso31           1.0517           1.0875           1.1375           1.0380           1.2155           0.8679           1.2306
                               OAF|tsol_wbps:L013|CDS_union    Tso31-like           1.7169           1.2987           0.9812           0.1726           0.1955           0.1383           0.2428
```
k-mer (open markers): `tsol18_kmer_profile` window_type == 'segment' ('unit 1-5363 (whole)' 4.50, 'flank 5365-18098 (whole)' 2.31,
'Tso31 L012 (single-copy control)' 1.00) and window_type == 'contig' contig_02541 (4.19) for SRR646564; all 7 libraries present since
14:33, usable only where kmer_usable == 'yes' (SRR524725, SRR646564, SRR650708). Unit k-mer copies: SRR646564 4.50, SRR650708 6.00,
SRR524725 7.32 (GA IIx); flank 2.31 / 2.73 / 3.14; TSOL16 contig 4.19 / 4.91 / 5.41; Tso31 1.00 / 1.09 / 0.86. Interval kind: copies_iqr_lo/hi is the IQR of k-mers (not a CI) — the
junction table `tsol18_junction_kmers` has copies_lo95/hi95 for junctions only. GA IIx flag evidence: `gc_diagnostic`.
(c) Old: `workflow/12_reads/18_fig_copy_number_overview.py`, main() lines 49-106 (panel a: per-locus dots per library, offsets by run,
SRR644531 drawn smaller at line 77). Reuse the per-library x-offset logic only. Do NOT carry: tiers 'named\ncore', the Peru2 points,
the round-0 locus list, colours.
(d) Printed (if any): none on the figure (no integer, no line at 5). Caption ranges: `readcn_tsol18_unit` = '4.5 (4.0-6.5)' — its range
ENDS WITH THE GA IIx 6.5 (forbidden); `readcn_tsol16_contig` = '4.1 (3.5-5.1)'; `readcn_tso31` = '1.1 (1.0-1.2)'. "4-5 complete units"
has no key: request one from WP2-B (S1-02 joint estimate) or derive "range over the four non-GA IIx libraries" from the plotted data.
(e) Pitfalls: ratio_SRR644531 present (drop); target names contain 'tandem_unit' (name only); the GA IIx values 6.47 (unit) and 7.95
(CDS, L050 row) appear only as that library; single-copy controls are 'busco10_single' rows.
(f) Pending: joint estimate `joint_copy_number_estimate` (no name yet).
Fallback (8.1): depth only, Methods/caption say one method.

## Panel B — family-wide collapse, ECDF (stale: round-0 loci)
(a) Family loci are above single-copy depth far more often than genes in general.
(b) `copy_number_overview` panel == 'b' (set, ratio, ecdf; sets 'all WBPS genes' 12,356, 'orthogroups >= 10 genes' 1,159, 'OAF loci' 71,
'oncA-like loci' 18): ROUND-0 list, no mixed set. `gene_ratio_context` (set, n, frac_ge1_5 per library; drop the p columns and the two
non-interpretable libraries); `family_dosage` (summed dosage).
```
sample_id                     set     n  median_ratio  frac_ge1_5
SRR646564          OAF (all loci)    71         1.964      0.5915
SRR646564            OAF_modelled    52         1.892      0.5962
SRR646564        OAF_orf_fragment    19         2.232      0.5789
SRR646564               oncA_like    18         1.309      0.4444
SRR646564          all_WBPS_genes 12356         1.017      0.1114
SRR646564 all_WBPS_genes_map>=0.8 12068         1.017      0.1046
```
(c) Old: same script, lines 108-137 (ECDF). Reuse: ECDF construction over the median of the three Illumina libraries.
(d) Printed: n per set in the legend (column n); vertical line at 1.5; caption numbers `readcn_genome_frac_ge1_5` = '15.0-17.2 %',
`readcn_read_implied_genome_mb` = '190-236', `readcn_gene_frac_ge1_5__oaf_loci` = '52-73 %' (round-0; may change).
(e) x = depth relative to single-copy depth of the CDS, median of the THREE Illumina libraries; the mixed set does not exist yet.
(f) Pending: S1-18 re-join (WP2-B) of copy_number_cross_library / fig_copy_number_overview_data / family_dosage / gene_ratio_context to
the 88 freeze loci with OAF-only / mixed / oncA-like sets. **Not drawn on the round-0 list** (plan 8.1). Test on the current file.
(g) If WP2-B delivers per-locus ratios but no ECDF: `derive/fig4b_ecdf.py` (median over SRR524725, SRR646564, SRR650708 per locus; ECDF per
set; sets from `family_loci_membership` count_class) from=copy_number_all_loci,family_loci_membership.

## Panel C — H69Y reads per library (pending: S2-01 rows)
(a) Y69 on 22-30 % of reads in the three genotypes with usable depth; not seen in Peruvian genotype 2 or Zambian material.
(b) `published_variant_read_support` rows pub_id 'AF017788.1' (one of the two identical rows) at contig_01408:2240: per run
<run>_q0_ref (H69 reads), <run>_q0_pub (Y69 reads), with q20 versions; current values:
```
    pub_id  pos  SRR524725_q0_ref  SRR524725_q0_pub  SRR646564_q0_ref  SRR646564_q0_pub  SRR644531_q0_ref  SRR644531_q0_pub  SRR14668031_q0_ref  SRR14668031_q0_pub
AF017788.1 2240               185                53                56                22                13                 0                  12                   0
```
Rows of the panel (canonical order): SRR522869, SRR524725, SRR522868, SRR646564, SRR650708, SRR644531, SRR14668031, SRR14668032,
SRR14668033 (the last two MISSING). Fraction marker + binomial interval only where N >= 20 (SRR644531 N = 13, SRR14668031 N = 12:
counts only).
(c) Old: `workflow/12_reads/28_fig_variants.py`, panel_c() lines 337-442 (TSOL18 row of the variant map); the protein strip with
codon 69 can reuse figD's protein bar idea (`workflow/10_antigen_family/fig_maps.py` fig_d() 217-270). Do NOT carry 'fixed', 'isolate'.
(d) Printed: n / N per row from the plotted data; guides at 1/4 and 1/5 (constants of the design, not data). Key
`read_h69y_noninterpretable_library` = '0 of 15' (from af_depth_compatibility: 15 reads; published_variant_read_support says 13).
(e) THREE tables give different H69Y counts (filters differ): published_variant_read_support (q0: SRR646564 56/22, SRR644531 13/0,
SRR14668031 12/0), af_depth_compatibility (57/22, 15/0, no Zambia), tsol18_locus_variants (BQ >= 13: 57/24, 15/0, SRR14668031 17/0).
Pick one (recommended: published_variant_read_support q0, the Table S13 source, once regenerated) and state its filter.
(f) Pending: S2-01 egg-library columns (SRR14668032_*, SRR14668033_*) — registry not_before = freeze1 AND the script must assert those
columns exist. **The figure is not drawn without them** (8.1).

## Panel D — TSOL16B distinguishing positions (pending: S2-01)
(b) `tsol16ab_positions` (3 rows: 4602 T37M, 4604 Y38H, 4615 synonymous): cells '<base>:<count>' per run (q0/q20); A-type base =
column TSOL16A_AY147841, B-type = TSOL16B_AY147842 (C/T at 4602, T/C at 4604, C/T at 4615).
```
 pos TSOL16A_AY147841 TSOL16B_AY147842 SRR524725_q0 SRR646564_q0 SRR644531_q0 SRR14668031_q0
4602                C                T   C:114 T:45    C:83 T:21      C:5 T:3            C:3
4604                T                C   C:44 T:120    C:21 T:85      C:3 T:5            T:3
4615                C                T        C:165        C:106          C:9            C:3
```
(d) Third site printed with its zero counts; Zambian genomic 0 / 3 'not informative'.
(e) Parse strings; a run with only one base listed has 0 of the other; same egg-library gap as C.
(g) `derive/fig4cd_variant_reads.py` (long table: site, library, n_ref_type, n_variant_type, N, frac, lo, hi (Wilson/Clopper-Pearson
only if N >= 20)) from=published_variant_read_support,tsol16ab_positions.

## Panel E — other Taenia (pending, conditional)
(b) `xsp_copy_number` (S2-06; no file). Positive control available now: `key_numbers_tmul_pacbio` cn_unit_probe = 7.81 (6.67-10.88,
all unit-like copies), cn_array_from_segment_* = 5.6-5.8 (array only); `tmul_array_depth`. Assembled loci for the 'assembled loci'
labels: `type18_16_copies` (n_genome_loci) and named-type loci in `named_type_counts`.
(f) Omit if the T. multiceps control fails; T. saginata libraries are GA II (flag).

## Data issues to report
- k-mer unit copies of the Peruvian mate-pair library (SRR650708, 6.00) exceed the 4-5 headline and differ from the paired-end library of
  the same DNA (SRR646564, 4.50); GA IIx k-mers 7.32. Plan 8.1: 'if the joint estimate or the k-mers put TSOL18 outside 4-5, the headline
  wording changes' — for the lead / WP2-B to rule (not interpreted here).
- H69Y counts disagree between published_variant_read_support, af_depth_compatibility and r2_fig_tsol18_locus_variants (see C).
- af_depth_compatibility repeats every site block twice (two model settings; identical counts) and keeps superseded integer-N columns.
- Zambian egg libraries SRR14668032/33 absent from every variant table (S2-01 not delivered).
- Key `readcn_tsol18_unit` range ends at the GA IIx value; keys `readcn_*_compatible_N_*` are integer copy numbers (withdrawn).
- All family-level read tables (copy_number_cross_library all loci, family_dosage, gene_ratio_context, fig_copy_number_overview_data)
  use the round-0 71-locus list; freeze1 has 88 OAF loci.
