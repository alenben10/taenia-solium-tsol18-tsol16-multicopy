# Fig 6 — Stage: data inventory

Status today: **DRAFT-ON-CURRENT-DATA**. A: inputs genome-wide and fresh (family markers from the freeze) — ready except key_numbers
(pre-freeze). B: module-06 locus tables (07:47) and model_selection (11:32) pre-date freeze1. C: module-13 tables (08:17) pre-date the
freeze and still carry best-HMM labels; plan: "regenerated after S3-04".

## Panel A — egg library 1 vs 2, unique spliced fragments (ready-data)
(a) TSOL18 has replicated spliced reads far above the threshold; three other family models reach the strong class.
(b) `egg_spliced_scatter` (886 genes with >= 1 spliced fragment): x = spliced_frag_unique_rep1 + 1 (SRR14668032), y = ..._rep2 + 1
(SRR14668033); grey = all; family = gene_id in `family_membership` (tag tsol_wbps, in_union True) coloured by count_class/named type;
label every family gene with egg_rna_evidence == 'spliced_replicated_strong'. Lines at K from `egg_spliced_ladder` (row chosen_K True: k = 5).
```
      gene_id  n_introns_annotated  spliced_frag_unique_rep1  spliced_frag_unique_rep2          egg_rna_evidence
TsM_000406700                    2                        52                      1354 spliced_replicated_strong
TsM_000390400                    3                      1165                      3114 spliced_replicated_strong
TsM_000334200                    2                         5                       275 spliced_replicated_strong
TsM_000621200                    2                         2                         1        spliced_replicated
TsM_000120000                    2                         8                       356 spliced_replicated_strong
```
The four strong family models: TsM_000390400 (TSOL18), TsM_000406700, TsM_000120000 (L084; label must not be 'TSO45-4B'),
TsM_000334200 (L060). Inset: `egg_background_composition` spliced_fraction / fraction_of_mapped per library (egg_rep1, egg_rep2 vs
cyst_noncultured_rep1, scolex_rep3, vesicular_bladderwall_rep1, gdna_control).
(c) Old: `workflow/06_expression/fig_egg_evidence.py`, main() lines 35-110 (panel C). Reuse the +1 log transform and the K lines.
Do NOT carry: class letter codes ('a_', 'b1_', ...), 'TSOL18' as the only label.
(d) Printed: "1,165 and 3,114" = `tsol18_egg_spliced_fragments` ('1165 / 3114', also the data row); strong family count
`oaf_egg_rna_evidence__spliced_replicated_strong` = '4 / 42'; K = 5 (ladder row; no key -> plotted data); genome-wide strong 32
(`genome_egg_rna_evidence__spliced_replicated_strong`).
(e) Single-exon models cannot be scored (absent here by construction); absence of reads uninformative; "stool-derived eggs of unknown maturity".

## Panel B — spliced support across T. solium stage groups (ready-data, redraw)
(a) Some family members are transcribed in cysticerci and not seen in eggs; TSOL18 is seen in eggs only.
(b) `junction_support_by_stage` (2,508 rows, intron x stage_group, long) -> aggregate to one row per gene model: keep the selected
model (`model_selection.model_selected` matched to model_source, e.g. 'curated:tsol_wbps:L050', 'WBPS:TsM_000130200'), sum
unique_spliced_fragments over its introns per stage_group; family only (`locus_evidence_digest` maps locus_id -> wbps_oaf_genes /
module-10 loci; cross with the freeze). n libraries per column: `rnaseq_samples` (included) or `gene_stage_summary` n__<stage>.
```
locus_id       oaf_loci           model_source  intron_index_5p                     stage_group  unique_spliced_fragments
   SE041 tsol_wbps:L050 curated:tsol_wbps:L050              1.0 cyst_activated_6h_nonevaginated                         0
   SE041 tsol_wbps:L050 curated:tsol_wbps:L050              2.0 cyst_activated_6h_nonevaginated                         0
   SE041 tsol_wbps:L050     WBPS:TsM_000390400              1.0 cyst_activated_6h_nonevaginated                         0
   SE041 tsol_wbps:L050     WBPS:TsM_000390400              2.0 cyst_activated_6h_nonevaginated                         0
   SE041 tsol_wbps:L050     WBPS:TsM_000390400              3.0 cyst_activated_6h_nonevaginated                         0
```
Single-exon models (locus_evidence_digest n_exons == 1) listed below as 'not assessable'.
(c) Old: `workflow/06_expression/29_summary.py`, main(), table at line 270, heat map lines 276-285 (imshow log10(1+x), viridis).
Reuse the aggregation; Do NOT carry: per-intron rows, SEnnn / 'curated:tsol_wbps:L0nn' row labels, 'pass 1' title, viridis.
(d) Printed: n per column (rnaseq_runs__<stage> keys, e.g. rnaseq_runs__egg = 2). Example label: TsM_001033600 (cyst and scolex, no egg read).
(e) stage_group includes 'egg_fulldepth' (merge or drop; do not add to egg); canonical stage order with egg first; columns grouped by study;
the module-06 locus list (SE ids) was built before the freeze — verify every drawn model is in freeze1 (union) and say how many family
models have no spliced read.
(g) `derive/fig6b_model_stage.py` from=junction_support_by_stage,model_selection,locus_evidence_digest,family_membership,rnaseq_samples.

## Panel C — comparator heat maps (ready after the freeze)
(a) In single libraries of other taeniids, genes of the named types are mostly oncosphere-enriched; many divergent members are not.
(b) `xsp_family_stage` (gene x stage; species tmul, emul, egra; DROP hmic): cell = log10(mean_tpm + 1); member_set OAF + OAF_oncA_mixed
(oncA_like -> Fig S17); call per gene (marker); model_unreliable (hatch); stage_flag (egg-containing columns).
Side strip: rule-based named type from `unit_named_types` (gene_id = 2nd '|' field of protein; named_type_call; divergent ->
nearest_named_type lighter shade) — NOT the 'subfamily' column (best-HMM: OAF18, OAF95, OAFhtA ... withdrawn).
```
species_tag    gene_id member_set subfamily          call             stage  mean_tpm   n             stage_flag
       tmul Tm1G000154        OAF    OAF45W not_expressed        oncosphere    0.0000 1.0                    NaN
       tmul Tm1G000154        OAF    OAF45W not_expressed       protoscolex    0.0000 1.0                    NaN
       tmul Tm1G000154        OAF    OAF45W not_expressed         cyst_wall    0.0000 1.0 low_mapping:SRR5032918
       tmul Tm1G000154        OAF    OAF45W not_expressed adult_scolex_neck    0.1782 1.0                    NaN
```
Counts per class: `xsp_family_calls` (grouping 'OAF:named_type_call'): tmul named types 16K 4/4, 18K 3 expressed / 2 enriched ...
(c) Old: `workflow/13_xspecies_expression/09_figure.py` main() lines 37-105. Reuse block-per-species layout and per-species colour scale.
Do NOT carry: 'Subfamily (best HMM)', 'EG95 type' for Taenia rows, 'oncosphere-enriched' for E. granulosus, the H. microstoma block.
(d) Printed: n per stage column head (n column; all 1 except emul oncosphere_nonactivated 2; emul metacestode_4wk_in_vivo n = 0 = the excluded run: keep the column, mark "excluded"; hmic 4 per stage but the block is dropped); caption counts `xspecies_oaf_oncosphere_enriched__tmul`
= '39/64 expressed (61 %) ...', `xspecies_named_vs_divergent__tmul` = 'named types 12/14 ...' (key_numbers, pre-freeze).
(e) Only genes in the TPM matrix are present (tmul 75 of 86 frozen OAF genes incl. 5 mixed; egra 20 of 23; emul 15 of 16): say n drawn /
n members; egra = 'expressed in activated oncospheres' (no enrichment marker); T. multiceps oncospheres 'hatched'; stage names as in
consistency_rules section 5; no test, single libraries.
(f) Pending: regeneration after S3-04 (module 13 re-run with the S3-18 patch).
(g) `derive/fig6c_named_types.py` (gene -> named type) from=unit_named_types,family_membership.

## Data issues to report
- fig_family_stage_data.tsv 'subfamily' = best-HMM labels (OAF95 for E. granulosus genes etc.); rule-based types must be joined.
- 11 of 86 T. multiceps OAF genes (and 3 of 23 E. granulosus, 1 of 16 E. multilocularis) are not in the TPM matrices.
- intron_support_by_stage has two egg columns (10M-capped p1u__egg and p1u__egg_fulldepth).
