# Pending and stale inputs (state of the file system, 2026-12-12 14:40)

Pending = not on disk (registry status `pending`). Stale = on disk but older than the membership freeze (depends_on_freeze = 1) or
than its not_before (registry status `draft`; figio raises StaleInput, FIG_DRAFT=1 renders to figures/draft/). Freeze1 created
2026-12-12T13:33:40-05:00. Fallbacks quoted from FIGURE_PLAN.md section 8.1.

## A. Pending (no file yet)

| figure / panel or table | logical name | expected producer (team) | expected file | test now on | plan fallback (8.1) |
|---|---|---|---|---|---|
| Fig 1A | fig1_concept_spec | figure team | figures/data/fig1_concept_spec.tsv (element, track, x0, x1, label) | — (write it) | — |
| Fig 1B, 1C; Table 1; Table S1 | accession_table | WP2-D, D2 (S3-25) | name unknown (one generated accession table) | the manifests registered for Fig 1 (data_manifest, outgroup_manifest, reads_runs, reads_xspecies_runs, rnaseq_samples, reads_provenance ...) | not stated; manifests are the stated interim source |
| Fig 4A; Table 2 | joint_copy_number_estimate | WP2-B, B1 (S1-02 with S3-13) | name unknown | tsol18_arrangement_fit SUMMARY rows (fitted_library_scale); copy_number_named_loci; tsol18_kmer_profile | depth only; Methods and caption say one method (k-mers now exist, so: depth + k-mers, no joint estimate) |
| Fig S9; Table S11 | kmer_copy_number_all_loci | WP2-B, B1 (S1-03) | name unknown | tsol18_kmer_profile (named loci only) | Fig S9 without k-mer markers |
| Fig S10 D; Table 2 | kmer_spectrum | WP2-B, B1 (S1-03 b, c) | name unknown | — | panel omitted; "mapping-based; not checked against a k-mer spectrum" |
| Fig S10 | collapsed_by_class | WP2-B, B1 (S1-07) | name unknown | collapsed_summary | panel omitted |
| Fig 4E; Fig S13; Table S15 | xsp_copy_number | WP2-B, B2 (S2-06 with S1-16) | name unknown (plan: results/read_based/r2_xsp_copy_number.tsv) | positive control only: tmul_array_depth, key_numbers_tmul_pacbio (PacBio) | panel omitted; loci table to the supplement; no sentence compares species |
| Fig S14 B | mixed_architecture_check | WP2-C (S1-14) | name unknown | model_selection / r2_model_evidence_classes rows family_class OAF_oncA_mixed | not stated |
| Fig 5C outlines; Table S3; Table S16 | fragment_flags_freeze2 | WP2-D final-integration lead (freeze 2 with --annotation of the WP2-C flags) | config/frozen/family_membership.tsv (new annotation column) | model_evidence_classes_r2.fragment_flag (on disk 14:28) | Fig 2C on freeze 1; Fig 5C without outlines |
| Table 3 | conservation_columns | WP2-F (S2-19) | under results/conservation/, name unknown | — | columns left out, not left empty |
| Table 3 | published_results_columns | WP2-C (S2-18) | name unknown | — | columns left out, not left empty |
| Table S26 | stage_timing | WP2-D (S3-27) | name unknown | — | — |
| Fig 4C, 4D; Table S13 | (rows of) published_variant_read_support, tsol16ab_positions | WP2-B (S2-01) | same files, new columns SRR14668032_*, SRR14668033_* (Zambian egg libraries) | current files (7 genomic runs incl. SRR644531, SRR14668031) | **the figure is not drawn without them** |

## B. Stale or partial (file on disk, must be regenerated or completed)

| figure / panel or table | logical name(s) | why stale | expected producer | plan fallback |
|---|---|---|---|---|
| Fig 4B; Fig S9; Fig S10; Table 2; Table S11 | copy_number_overview, gene_ratio_context, family_dosage, copy_number_all_loci | round-0 71-locus list (S1-18 re-join to the 88 freeze loci); not_before = freeze1 | WP2-B (12_reads 13, 16, 18) | **not drawn on the round-0 list**; "52-73 %" may change |
| Fig 4C, 4D; Table S13 | published_variant_read_support, tsol16ab_positions | S2-01 egg-library columns missing; not_before = freeze1 | WP2-B (12_reads/33_summaries.py) | not drawn without them |
| Fig 2C; Table S4 | family_counts_by_species | module 11, 11:32 (pre-freeze); counts verified = freeze1 | WP2-D module 11 re-run | Fig 2C may be drawn on freeze 1 |
| all key-number uses; Table S2 | key_numbers | module 11, 11:33 (pre-freeze); synteny key 3 must be 2 | WP2-D module 11 re-run | use r2 key tables where duplicated |
| Fig 5A, Fig 5C, Fig S14; Table 3; Table S16 | model_exons, intron_support_by_stage/_by_library, est_intron_support, model_intron_evidence, model_selection, family_member_table (+dictionary), model_integrity, wbps_vs_curated_summary, hybrid_model_tests, revised_models_gff | modules 06 (06:40-07:47) and 11/gene_models (11:32) pre-date freeze1 | WP2-D: regenerate 06 and 11 after the freeze | TSOL18 rows are locus-specific: draft numerically valid |
| Fig 6B | junction_support_by_stage, locus_evidence_digest | module 06, pre-freeze locus list | module 06 re-run | — |
| Fig 6C; Fig S17; Table S18 | xsp_family_stage, xsp_family_calls | module 13 08:17, best-HMM labels; not_before = freeze1 | module 13 re-run (08_stage_analysis.py with the S3-18 patch) | not drawn before the three consistency tests pass |
| Fig S18; Table S19; Table S20 | census_counts, host_panel_counts, census_call_stability, census_tree_order, adhesome_counts_canonical, adhesion_comparison, adhesome_master, host_panel_calls | modules 08/11/14 pre-freeze | modules 08, 14, 11 re-run | not drawn before the consistency tests pass |
| Fig S19; Table S21 | expansion_screen_fig, expansion_screen_summary | module 09, 01:55 | module 09 re-run | — |
| Fig S20 | adhesome_expression_fig | 167-gene stale strict set (canonical 168), not_before = freeze1 | module 08 re-run (or derive from adhesome_master + gene_stage_summary) | priority 3 |
| Fig S11; Table S14 | variants_family_loci, isolate_genotypes | round-0 locus list, pre-freeze | WP2-B | — |
| Table S17 | egg_specific_genes_calibrated | module 14, 08:54 | module 14 re-run | — |
| Table S23 | loci_join_summary, loci_validation | pre-freeze; validation being regenerated | loci team / module 11 | — |
| Table S24; Table S25 | synthesis_md, label_occurrences | module 11, pre-freeze | module 11 | — |
| Fig 3E; Fig S12 B; Table S15 | tmul_array_longreads, tmul_pacbio_units_per_read, tmul_pacbio_gap_edges, tmul_array_depth, key_numbers_tmul_pacbio | written 14:15 by a script edited 14:14; WP2-B verdict not reported (curator status draft) | WP2-B, B2 | panel to Fig S12; text "3 to 12" from the assembly |
| Table S23 | key_numbers_r2_loci | .lock file beside it | loci team | — |

Resolved during this inventory (14:00 -> 14:40): k-mer tables for all libraries (r2_tsol18_junction_kmer_copies, r2_tsol18_kmer_window_profile),
arcs with k-mers, junction census v2 (384 rows), r2_locus_headlines.md, WP2-C round-2 gene-model tables (r2_model_evidence_classes,
r2_cross_contig_evidence, r2_joined_models, r2_gene_groups, r2_key_numbers, r2_L084_decisions), r2_xsp_18K_unit_hits / _unit_summary.
