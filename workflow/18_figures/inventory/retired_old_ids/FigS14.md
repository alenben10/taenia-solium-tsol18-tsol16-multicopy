# Fig S14 — Gene structures of the other covered loci; mixed-architecture check

Status: **PENDING in part** (S2-03 models and the S1-14 mixed-architecture check); A drawable on round-1 data (draft, pre-freeze).
(b) As Fig 5A: `model_exons`, `intron_support_by_stage`, `intron_support_by_library`, `model_selection`, `model_intron_evidence`,
`est_intron_support`; loci: TSOL16A (TsM_000130200, L079), Tso31 (curated:tsol_wbps:L012, cDNA support only), L014, L047 and TsM_001033600.
```
      gene_id  module10_loci                                     corrected_name         model_selected    model_evidence_class
TsM_000390400 tsol_wbps:L050                                             TSOL18 curated:tsol_wbps:L050           RNA_supported
TsM_000130200 tsol_wbps:L079                                            TSOL16A     WBPS:TsM_000130200           RNA_supported
TsM_000794200 tsol_wbps:L014        TSO45-type locus L014 (probable pseudogene)     WBPS:TsM_000794200 RNA_partially_supported
          NaN tsol_wbps:L119           TSO45-1A/2A/3A/5A-type locus (collapsed) curated:tsol_wbps:L119           RNA_supported
TsM_001089500 tsol_wbps:L011 TSO45-4-type two-FnIII product (contig-edge model)     WBPS:TsM_001089500 RNA_partially_supported
TsM_001089600 tsol_wbps:L047                          TSO45-like (contig_01377)     WBPS:TsM_001089600           homology_only
TsM_000203200 tsol_wbps:L012                       Tso31 (Tso31a-d transcripts) curated:tsol_wbps:L012           RNA_supported
```
(c) Old: `workflow/10_antigen_family/fig_maps.py` fig_c() 173-215 rows 2-5 (drop egg coverage). Round-2 models now on disk:
`joined_models`, `cross_contig_evidence`, `model_evidence_classes_r2` (r2_model, r2_evidence_class), `l084_decisions` (Fig 5B fallback panel).
(f) Pending: `mixed_architecture_check` (S1-14).
(e) No 'restored' models; 'TSO45-like (contig_01377)' and 'TSO45-type locus L014 (probable pseudogene)' are member-table names: check against
`nomenclature_synonyms` (no 'TSO45-like' in figures; 'probable fragment of the same gene', not 'pseudogene', for contig-edge models).
