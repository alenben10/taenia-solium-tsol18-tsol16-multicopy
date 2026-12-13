# Data inventory: summary (data curator, 2026-12-12, file-system state 14:40)

Registry: `workflow/18_figures/inputs.tsv`, 193 rows: 133 ready, 48 draft, 12 pending. Self-check
`workflow/18_figures/inventory/check_inputs_tsv.py` passes (every ready/draft path exists with its required columns; status agrees with
the freshness rules); `python workflow/18_figures/figio.py --check` gives the same picture.
Freshness rule used (= figio): depends_on_freeze = 1 marks tables derived from membership (modules 06, 08, 09, 11, 12-family, 13, 14);
module-10 tables are the SOURCE of the freeze (0). Every membership-derived table written before 13:33:40 is therefore STALE until its
module re-runs; where I could, I checked that its counts already equal freeze1 (then the draft is numerically right).

## Per figure

| figure | judgement | reason |
|---|---|---|
| Fig 1 | PENDING | fig1_concept_spec (figure team) and the S3-25 accession table; B and C can be drafted from the manifests now |
| Fig 2 | DRAFT-ON-CURRENT-DATA | family_counts_by_species and key_numbers pre-date freeze1 (counts verified equal to freeze1); A, B, D ready |
| Fig 3 | DRAFT-ON-CURRENT-DATA | A-D READY NOW (WP2-B outputs 14:33-14:37: census, k-mers for all libraries, arcs, models); E long reads still in production, verdict not reported; 3C content differs from the plan (only M4 compatible) |
| Fig 4 | PENDING | C, D: S2-01 Zambian egg-library columns; B: S1-18 re-join (round-0 list); A: S1-02 joint estimate (depth and k-mers ready); E: S2-06 |
| Fig 5 | DRAFT-ON-CURRENT-DATA | A on pre-freeze module 06/11 tables (TSOL18 content locus-specific); B, C: WP2-C round-2 tables delivered 14:28; final needs freeze 2 (fragment flag) |
| Fig 6 | DRAFT-ON-CURRENT-DATA | A ready (genome-wide tables); B pre-freeze module-06 locus tables; C module-13 tables pre-freeze with best-HMM labels (regenerate after S3-04) |
| Fig S1 | READY NOW | |
| Fig S2 | READY NOW | |
| Fig S3 | READY NOW | panel A on round-1 plotted data (fresh) |
| Fig S4 | READY NOW | |
| Fig S5 | READY NOW | new drawing; collapsed tree must be derived |
| Fig S6 | READY NOW | retired panel titles in the data |
| Fig S7 | READY NOW | figio: draft until freeze 2 (depends on family_loci_membership) |
| Fig S8 | READY NOW | |
| Fig S9 | PENDING | S1-18 re-join; per-locus k-mers (S1-03) |
| Fig S10 | PENDING (in part) | k-mer spectrum (S1-03 b, c), collapsed by class (S1-07); A-C drawable |
| Fig S11 | DRAFT-ON-CURRENT-DATA | variants_family_loci on the round-0 list, pre-freeze |
| Fig S12 | DRAFT-ON-CURRENT-DATA | A ready since 14:40; B long reads in production; C ready |
| Fig S13 | PENDING | S2-06 cross-species copy number |
| Fig S14 | PENDING (in part) | S1-14 mixed-architecture check; round-2 models delivered |
| Fig S15 | READY NOW | |
| Fig S16 | READY NOW | |
| Fig S17 | DRAFT-ON-CURRENT-DATA | module 13 pre-freeze |
| Fig S18 | DRAFT-ON-CURRENT-DATA | modules 08/11/14 pre-freeze (OAF counts already = freeze1) |
| Fig S19 | DRAFT-ON-CURRENT-DATA | module 09 pre-freeze |
| Fig S20 | DRAFT-ON-CURRENT-DATA | stale 167-gene strict set (canonical 168) |

## Per table

| table | judgement | reason |
|---|---|---|
| Table 1 | PENDING | S3-25 accession table (draft from manifests possible) |
| Table 2 | PENDING | S1-02 joint estimate, k-mer spectrum, S1-18 dosage re-join |
| Table 3 | PENDING | S2-19 conservation and S2-18 published-result columns; member table pre-freeze |
| Table S1 | PENDING | S3-25 accession table |
| Table S2 | DRAFT-ON-CURRENT-DATA | key_numbers pre-freeze (synteny 3 -> 2) |
| Table S3 | DRAFT-ON-CURRENT-DATA | freeze1 ready; fragment flags need freeze 2 |
| Table S4 | DRAFT-ON-CURRENT-DATA | module 11 counts pre-freeze; loci from the freeze table |
| Table S5-S10 | READY NOW | |
| Table S11 | PENDING | S1-18 re-join; per-locus k-mers |
| Table S12 | READY NOW | census 14:37 |
| Table S13 | PENDING | S2-01 egg-library columns |
| Table S14 | DRAFT-ON-CURRENT-DATA | round-0 variant tables |
| Table S15 | PENDING | S2-06 |
| Table S16 | DRAFT-ON-CURRENT-DATA | member table pre-freeze; round-2 classes delivered; freeze 2 pending |
| Table S17 | READY NOW (core) | egg_specific_genes_calibrated pre-freeze (supplementary columns) |
| Table S18 | DRAFT-ON-CURRENT-DATA | module 13 pre-freeze |
| Table S19, S20, S21 | DRAFT-ON-CURRENT-DATA | modules 08/09/11/14 pre-freeze |
| Table S22 | DRAFT-ON-CURRENT-DATA | its tables are fresh (13:47); only key_numbers stale |
| Table S23 | PENDING | loci validation being regenerated |
| Table S24, S25 | DRAFT-ON-CURRENT-DATA | module 11 pre-freeze |
| Table S26 | PENDING (in part) | S3-27 timing table |

## Data issues to report (collected from all notes)

Membership and counts
1. Checked equal to freeze1 (42 OAF / 18 oncA-like / 3 mixed / 57 union for tsol_wbps; all 9 frozen tags): antigen_family_counts_by_species,
   oaf_named_type_counts_by_species (per-type sums), family_member_table gene rows, family_counts_by_species_canonical OAF row,
   fig_counts_on_tree data, xspecies family_calls (tmul 81 + 5).
2. Not equal: antigen_family_counts_by_species.OAF_genome_loci_* (round-0 lists: tsol_wbps 71, htae 20) vs freeze1 loci (88/89, 167);
   all family-level read tables (copy_number_cross_library, family_dosage, gene_ratio_context, fig_copy_number_overview_data,
   variants_family_loci) use the round-0 71-locus list; family_member_table has 35 gene-less locus rows vs 46 freeze1 in_OAF loci without
   member genes (L084, L093, 10 ORF-only O-loci absent; L072 extra).
3. Superseded counts inside figure data: fig1 heat-map data 55 OAF (module-08 homology label), fig4_tsol_adhesome_expression.data 167 genes
   with 40 'taeniid_onco_antigen' (canonical strict 168).
4. tcra/hdim/hnan are not in the freeze (extra-species tables only); no named-type counts for tcra; no gene-set completeness for tcra,
   hdim (2 annotations), hnan and the 5 held-out gene sets.

Libraries and species
5. Every read table carries SRR644531 (Peru genotype 2) and SRR14668031 (Zambia) — never usable for depth; Zambia shows TSOL18 unit reads
   at ~30x its 0.43x baseline (WP2-B: unexplained, contamination not excluded).
6. Zambian egg libraries SRR14668032/33 absent from every variant table (S2-01): Fig 4C/4D cannot be drawn.
7. Three tables give different H69Y counts (published_variant_read_support 56/22, 13/0, 12/0; af_depth_compatibility 57/22, 15/0, no Zambia;
   r2_fig_tsol18_locus_variants 57/24, 15/0, 17/0 for SRR646564 / SRR644531 / SRR14668031); key read_h69y_noninterpretable_library says
   '0 of 15'. One source must be chosen and its filter named.
8. k-mer unit copies: SRR646564 4.50, SRR650708 6.00, SRR524725 (GA IIx) 7.32 — the mate-pair library of the same DNA is above the 4-5
   headline (plan 8.1: a k-mer result outside 4-5 changes the wording; for the lead / WP2-B).

Plan vs data
9. Fig 3C: only M4 (inverted arms of head-to-tail units, partial ends across a ~326-bp spacer) is 'compatible, not resolved'; M2a
   ("two blocks of head-to-tail units", the plan's first model) is 'census-compatible, excluded by linkage'.
10. Fig 5B: L084 (TsM_000120000) is joined by cDNA/EST to TsM_000085200 (L028, contig_01079), i.e. two of the 42 annotated OAF models
   are fragments of one gene; one-or-two-genes is not decided (r2_L084_decisions). Round-2 evidence classes are six, the display scale five.
11. Two family_associated_noFnIII genes (TsM_000308000, TsM_000501100) carry proven fragment flags with OAF units (L111, L119).
12. Plan file names that do not exist and what I chose: r2_kmer_copy_number.tsv -> r2_tsol18_kmer_window_profile.tsv (+ junction_kmer_copies);
   r2_tsol18_locus_models.tsv -> r2_fig_tsol18_models_schematic.tsv (+ arrangement_models / _fit); r2_xsp_18K_unit_alignment.tsv ->
   r2_xsp_18K_dotplot_segments.tsv; r2_tmul_to18_longread_spans.tsv -> r2_fig_tmul_array_longreads.tsv (+ units_per_read, gap_edges);
   "GenBank model coordinates from the crosswalk" -> results/integrated/work/crosswalk/gb_cds_vs_wbps.sam (the crosswalk has no coordinates);
   "per-assembly locus table of round 2" -> config/frozen/family_loci_membership.tsv; "TSOL16 mate-link table" -> r2_tsol16_mate_links.tsv.
13. r2_recall_curve has no 'pooled' series: 'all_OAF_core' is the pooled named-type curve. figE_panelC_data excludes reference units while
   r2_boundary_linkage includes them (494 vs 752 at 35 bits); finer thresholds exist for the OAF group only.

Retired labels inside data (figure code must translate)
14. 'TSO45-4B' / 'TSO45-4B (edge)' (figB_tracks_data); "round-0 'EG95-type' clade" and '18-kDa type' (figG data); best-profile labels OAF18 /
   OAF95 / OAFhtA / OAFhtB (fig_family_stage_data.subfamily, family_dosage groups, copy_number subfamily, seed set); 'isolate' columns and
   'Huancayo' / 'Puno' / 'Huang' / 'Mexico TsM' / 'Peru1' strings (collapsed_summary, reads_provenance, completeness, r2 library_label,
   62's genome labels); 'tandem_unit' in target ids; 'fixed' / 'Mexico-vs-Peru' (fig_read_variants_data, variants_family_loci);
   'surface_candidate'; 'Taeniidae-restricted' (screen); egg class letter codes (a_, b1_, b2_); internal ids L050 in feature labels;
   key values containing '0.051'.

Key numbers
15. key_numbers.tsv (11:33) pre-dates freeze1: synteny_groups_OAF_in_ge2_genera_positional = 3 (r2 table: 2); readcn_tsol18_unit
   '4.5 (4.0-6.5)' ends with the GA IIx value; readcn_*_compatible_N_* are integer copy numbers (withdrawn); readcn dosage keys on the
   round-0 list. No keys exist for: 4 assemblies, 9 stage groups, 4 studies, 5 held-out gene sets, 9 cross-species runs, the rule floor 32,
   any TSOL18 junction copy number, unit lengths 5,363 / 5,366, 88 % identity, 'Poisson bound 53-110 TPM' — derive from the plotted
   data or request keys. nomenclature_synonyms has 37 names (plan: 38).
