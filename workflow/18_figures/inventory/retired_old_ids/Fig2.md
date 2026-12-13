# Fig 2 — The family and where it is found: data inventory

Status today: **DRAFT-ON-CURRENT-DATA**. All panel data exist. Stale by figio rules: `family_counts_by_species` (module 11, 11:32,
before freeze1) and `key_numbers` (11:33). I checked that every count used in 2C equals freeze1 (see Data issues), so the draft is
numerically right; it becomes final after module 11 re-runs on the freeze. (Freeze 2 is not needed for 2C: plan section 8.1.)

## Panel A — single-linkage boundary (ready-data)
(a) OAF units form one single-linkage cluster free of non-taeniid units between 35 and 50 bits; named types join at 55-81 bits; generic
FnIII and a small M. corti group approach at 28-32 bits.
(b) Inputs:
- `unit_linkage_components` (figE_panelC_data.tsv, 22 rows): threshold_bits (15, 20, 25, 30, 35, 40, 50, 60, 80, 100, 150) x group
  ('OAF types' -> OAF; 'oncA' -> oncA-like FnIII group); n_taeniid_units (solid line), n_nontaeniid_units (dashed); units EXCLUDE
  published reference units (ref_*).
```
 threshold_bits     group  n_taeniid_units  n_nontaeniid_units  n_components
             30 OAF types             2416                2402             1
             30      oncA             2416                2402             1
             35 OAF types              494                   0             1
             35      oncA             1621                1853             1
             50 OAF types              457                   0             1
             50      oncA              503                 158             2
```
- `boundary_linkage` (33 rows): rows method 'single_linkage_threshold_<t>' at 30/32/35/40/50/55 bits; largest_cluster_units INCLUDE
  reference units (756 at 32 bits; 752/750/709/653 at 35/40/50/55 = keys r2_SL_component_units_ge35bits ...); composition string
  'ref_uniprot:174;tmul:122;...' -> subtract ref_uniprot + ref_genbank to compare with figE (752 - 174 - 84 = 494 = figE at 35 bits).
- `boundary_leave_one_out`: band marks: 31.8 (analysis baseline_all_units, L_noncestode_bits; first outside unit through the
  bridging H. taeniaeformis unit TTAC_0001142401/3-93), 29.8 (successive_removal_step1, L_nontaeniid_cestode_bits = M. corti),
  29.6 (same row, L_noncestode_bits = first non-cestode unit).
- `type_join_levels` (fn3_type_bottlenecks): rug of bottleneck_bits for pairs where both type_a and type_b are named OAF types
  (18K, 16K, 45W_d1, 45W_d2, Tso31_d1, Tso31_d2, EG95, oncB); de-duplicate (a,b)/(b,a); range 55.0-81.0.
(c) Old code: `workflow/10_antigen_family/27_fig_unit_clustering.py`, main(), lines 74-94 (panel C: recomputes figE_panelC_data from
fn3_unit_clusters single_linkage_* columns; symlog y with linthresh 10). Reuse: the group->types mapping (line 78) and the
TAENIID / ref_ exclusion logic (lines 80-81). Do NOT carry: legend 'outgroup-free component, L = 31.8 bits', 'OAF types' wording,
the t-SNE (panel A -> Fig S1), colours.
(d) Printed values: 31.8 (`r2_L_OAF_all_units` = 31.8, r2_key_numbers), 29.8 (`r2_L_mcorti_without_bridge` = 29.8), 29.6
(`r2_L_noncestode_without_bridge` = 29.6), rule floor 32 (no key named for the floor itself: `r2_floor_without_bridge` = 30 is the
counterfactual; the frozen floor 32 appears in `r2_grid_frozen_point_reproduces` text only -> request a key, or read
`boundary_grid` frozen_point row floor_bits), named-type join range 55-81 (`unit_discreteness_named_types_join_bits` = '55.0-81.0',
key_numbers, pre-freeze but membership-independent). Band 28-32 bits: a convention of the plan, no key.
(e) Pitfalls: two unit universes (with / without reference units) — one y axis must use one universe; oncA group has no points finer
than the 11 thresholds; non-taeniid count is 0 for OAF from 35 bits up (symlog needed); names 'oncA' / 'OAF types' are data labels.
(g) Derive `derive/fig2a_linkage.py` -> one long table (threshold_bits, group, taeniid_units, nontaeniid_units, source) from=
unit_linkage_components,boundary_linkage; add the r2 single-linkage points for the OAF group only, reference units subtracted.

## Panel B — detection limit (ready-data)
(a) The search would recover only a small share of homologues diverged at the family's own rate.
(b) `recall_curve`: use type == 'all_OAF_core' (the pooled curve over named types; there is no 'pooled' row) — x subs_per_site
(0-5), y recall, band recall_cp95_lo/hi (Clopper-Pearson); thin per-type lines optional (types 16K, 18K, 45W_d1, 45W_d2+Tso31,
EG95+oncB); 'generic_FnIII_human' and 'oncA_like' are controls (not drawn here).
```
        type  subs_per_site   n  n_called  recall  recall_cp95_lo  recall_cp95_hi
all_OAF_core           0.00  50        50    1.00          0.9289          1.0000
all_OAF_core           0.10 200       200    1.00          0.9817          1.0000
all_OAF_core           0.25 200       200    1.00          0.9817          1.0000
all_OAF_core           0.50 200       200    1.00          0.9817          1.0000
all_OAF_core           0.75 200       198    0.99          0.9643          0.9988
```
`recall_statement`: row split=='Taeniidae-Hymenolepididae', rate_basis=='all_types:within_genus_orthologues', level=='fnIII_unit':
expected_subs_per_site (vertical mark, 3.361) and the IQR bar from interval_kind starting 'IQR_of_pair_rates' (expected_subs_per_site_interval);
second mark: split 'Taeniidae-Mesocestoididae'.
(c) Old: `workflow/10_antigen_family/36_detection_limit.py`, main(), lines ~236-272 (panel b). Do NOT carry: raw-HMM line,
'paralogue upper bound', per-type colours as default, panel c.
(d) Printed: 'fewer than about 30 % (central estimate 5 %)': `r2_recall_TaeHym_point_pct` = 5, `r2_recall_TaeHym_iqr_rates_pct` =
'0.4-29', `r2_recall_TaeHym_expected_subs_per_site` = 3.361, `r2_recall_rate_ratio_iqr` = '4.96-9.26'. Never key
`unit_rule_predicted_recall__hymenolepididae` (= 0.051, forbidden).
(e) Bar label 'inter-quartile range of rates, not a confidence interval'. If S3-15 changes the pooled row, follow the table.

## Panel C — count matrix (ready-data; drawn on freeze1)
(a) Annotated gene models with OAF units in every taeniid gene set; none called in 12 other species.
(b) Inputs and mapping (rows = gene sets/genomes in canonical order; 12 species without a call drawn):
- `named_type_counts`: genes_18K | genes_16K | genes_45W | genes_Tso31 | genes_EG95 | genes_oncB | genes_OAF_divergent ('OAF, unnamed')
  for tsol_wbps, tsag, tasi, tmul, htae, egra, emul (assembly rows tsol_mex/hua/pun have NaN genes -> dash).
```
assembly_tag  genes_18K  genes_16K  genes_45W  genes_Tso31  genes_EG95  genes_oncB  genes_OAF_divergent
   tsol_wbps        1.0        1.0        3.0          1.0         0.0         0.0                 36.0
        tsag        1.0        1.0       14.0          1.0         0.0         0.0                 42.0
        tasi        2.0        1.0       12.0          2.0         0.0         0.0                 54.0
        tmul        4.0        4.0        8.0          2.0         0.0         0.0                 68.0
        htae        0.0        0.0        0.0          0.0         0.0         1.0                 35.0
        egra        0.0        0.0        0.0          0.0         4.0         0.0                 19.0
        emul        0.0        0.0        0.0          0.0         3.0         0.0                 13.0
```
- `family_counts_by_species` (row_kind gene_set / extra_species_r1 proteome rows): 'all OAF models' = OAF_unit_bearing, 'of which
  mixed' = OAF_oncA_mixed, 'oncA-like only' = oncA_like_only; tsol_gb = GenBank sub-row; tcra/hdim/hdim_wbps/hnan from the extra rows.
```
row_kind       tag    level  genes_or_loci_searched  OAF_unit_bearing  OAF_oncA_mixed  oncA_like_only
gene_set tsol_wbps proteome                 12356.0              42.0             3.0            15.0
gene_set   tsol_gb proteome                 11854.0              38.0             3.0            14.0
gene_set      tsag proteome                 13160.0              59.0             6.0            64.0
gene_set      tasi proteome                 13322.0              71.0             6.0            41.0
gene_set      tmul proteome                 12502.0              86.0             5.0            84.0
gene_set      htae proteome                 11649.0              36.0             0.0            19.0
```
- genome-search column (presence only): detected if OAF loci > 0 — `family_loci_membership` in_OAF per assembly tag (tsol_*, tsag,
  tasi, tmul, htae, emul, egra: >0; hmic, mcor, ssol: 0) and `extra_species_counts` level 'genome' (tpis, thyd, tcra detected;
  hdim, hnan, mexp not detected; dcan: use the row primary_excluding_contaminant_contigs = 0, with the mark).
- third marker (undecided) in the M. corti row: `mcorti_candidates` (6 genes), `structure_verdict` row M_corti_candidates_primary.
- completeness strip: `geneset_completeness` busco_C (%) — 15 gene sets only.
(c) Replaces the OAF row of results/adhesome/figures/fig1_family_species_heatmap_strict.png (workflow/08_adhesome/80_figures.py,
lines 34-83) — nothing reusable (wrong counts 40/53/65/72, colour scale).
(d) Printed counts come from the columns above; T. solium total 42 = key `oaf_members__tsol_wbps` (42); mixed `oaf_oncA_mixed__tsol_wbps` (3);
oncA-like-only = 15 (no key: `oncA_like_unit_bearing__tsol_wbps` is 18 = only + mixed). D. caninum mark: `dcan_contaminant_contigs_n`
= 659.00, `dcan_contaminant_contigs_bp` = 2497541.00 (conservation keys; print '659 contigs (2.5 Mb)').
(e) Pitfalls: never add OAF and oncA-like unit-bearing totals; no totals for thyd/tpis/tcra genome searches (S1-17); tcra/hdim/hnan are
not in the freeze (module-10 extra-species tables only); `family_counts_by_species.OAF_genome_loci_miniprot` is the ROUND-0 locus
count (71 for tsol_wbps vs 88): do not use; OAF_detection_status contains '0.051'; 5 held-out gene sets are not rows of 2C.
(g) Derive `derive/fig2c_matrix.py` -> long table (row_id, column, value, marker) from=named_type_counts,family_counts_by_species,
extra_species_counts,family_loci_membership,mcorti_candidates,geneset_completeness.

## Panel D — empty outgroup intervals (ready-data)
(a) At the three array positions tested, the bracketed H. microstoma interval contains no candidate.
(b) `positional_absence_tracks` (286 rows): panel SG001/SG023/SG129; track taeniid_reference (T. multiceps) above hmic; feature anchor
(dark box), family_locus (tick, family-type colour from label), interval_gene (light box), interval (shading), array; x_start_kb/x_end_kb
window-relative; links: same orthogroup between tracks (matched_in_outgroup).
```
panel             track feature         id orthogroup  x_start_kb  x_end_kb flag
SG001 taeniid_reference  anchor Tm1G000153  OG0003988     266.336   268.751  NaN
SG001 taeniid_reference  anchor Tm1G000150  OG0003413     258.901   261.440  NaN
SG001 taeniid_reference  anchor Tm1G000148  OG0004599     248.883   250.521  NaN
SG001 taeniid_reference  anchor Tm1G000146  OG0003543     199.258   224.409  NaN
```
`positional_absence_summary` rows target=='hmic', group in SG001/SG023/SG129: interval_len, n_anchors_left/right,
n_genes_strictly_inside_non_anchor, best_interval_6frame_bits (strip text).
(c) Old: `workflow/10_antigen_family/fig_r2_positional_absence.py` main() lines 27-89. Reuse the track/link layout; drop the in-figure
titles and the structure remark (caption).
(d) Printed: `hmic_interval_length_range_kb` = '140-604' (SG023 140, SG129 352, SG001 604), `hmic_interval_anchors_range` = '10-15',
`hmic_interval_genes_range` = '13-60', `hmic_interval_best_6frame_bits` = 11.1, per-strip values from positional_absence_summary.
(e) Titles: 'SG001: 45W/Tso31 array, shared among Taenia species', 'SG023 / SG129: shared by Taenia and Echinococcus'; feature label
'OAF-class locus' -> 'family locus'; mcor rows (one_sided_beyond_contig_end) are not drawn.

## Data issues to report
- Counts checked against freeze1 (pandas): `named_type_counts` per-type sums = freeze OAF for all 7 gene sets (42/59/71/86/36/23/16);
  `family_counts_by_species` gene-set rows = freeze (OAF, oncA-like, mixed, union) for all 15 tags. OK.
- `family_counts_by_species.OAF_genome_loci_miniprot` (71, 142, 163, 198, 20, 15, 49) disagrees with freeze1 loci (89, 167, 188, 234,
  167, 25, 82 in_OAF rows): round-0 vs round-1 locus lists (htae 20 vs 167 is the largest gap). Table S4 must use freeze loci.
- `named_type_counts` has no tcra row (tcra named types unknown) and htae loci_18K = 2 while genes_18K = 0.
- Gene-set completeness missing for tcra, hdim (both annotations), hnan.
- The plan's "thresholds finer than the 11 points from r2_boundary_linkage" holds for the OAF group only, and that table counts reference units.
