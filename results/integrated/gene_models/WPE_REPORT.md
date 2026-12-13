# WP-E report: gene models and per-member description (revision round 1)

> **Superseded in round 2 where stated.** The round-2 grading with cross-contig evidence and assembly colinearity (`R2_GENE_MODELS_REPORT.md`, `r2_model_evidence_classes.tsv`) withdraws the L084 hybrid (revised:TsM_000120000:curated5p_WBPS3p:tsol_wbps:L084) and its signal-peptide / GPI call: TsM_000120000 is the 3' fragment of a two-FnIII gene split across contigs and has no signal-peptide / GPI call. Model, protein and prediction columns of 16 member-table units come from the round-2 tables (`family_member_table.tsv` columns r2_model, r2_evidence_class, fragment_flag, partner_status, protein_prediction_status, model_withdrawn_round2): tsol_wbps:L119 (proven_by_transcript; fragment_no_protein_prediction), TsM_001089500 (proven_by_transcript; complete_protein), TsM_000085200 (proven_by_transcript; unresolved), TsM_000120000 (proven_by_transcript; fragment_no_protein_prediction), TsM_000819700 (proven_by_transcript; complete_protein), TsM_001033600 (probable; unresolved), tsol_wbps:L007 (probable; fragment_no_protein_prediction), tsol_wbps:L064 (probable; fragment_no_protein_prediction), tsol_wbps:L065 (probable; fragment_no_protein_prediction), tsol_wbps:L098 (probable; fragment_no_protein_prediction), tsol_wbps:L107 (probable; fragment_no_protein_prediction), tsol_wbps:L118 (probable; fragment_no_protein_prediction), tsol_wbps:L131 (probable; fragment_no_protein_prediction), tsol_wbps:L134 (probable; fragment_no_protein_prediction), TsM_000551300 (probable; fragment_no_protein_prediction), TsM_000501100 (proven_by_transcript; fragment_no_protein_prediction). Statements below about these units describe round 1 and are marked 'superseded in round 2'.

All numbers below are computed by `workflow/11_integration/gene_models/e09_report.py` from the tables in `results/integrated/gene_models/` (file named at each item). Rules: `definitions.tsv`. Re-run: `README.md` of the workflow directory. Nothing was committed.

## 1. Numbers first

* Rows (units): 95 = 60 WBPS family genes + 35 final-family loci without a WBPS family gene that have a curated or locus model (`model_selection.tsv`). Final-family loci of the WBPS assembly without a row of their own: OAF_member ORF_only_fragment_no_gene_model: 10; OAF_member linked_to_family_gene_row: 44; family_associated_noFnIII ORF_only_fragment_no_gene_model: 6; family_associated_noFnIII linked_to_family_gene_row: 3; family_associated_noFnIII no_curated_or_locus_model_and_no_family_gene: 1; oncA_like ORF_only_fragment_no_gene_model: 4; oncA_like linked_to_family_gene_row: 18; oncA_like no_curated_or_locus_model_and_no_family_gene: 16 (`family_member_unrowed_loci.tsv`).
* Selected models by evidence class (`model_selection.tsv`):

| row_type | RNA_partially_supported | RNA_supported | contradicted_by_RNA | homology_only | not_assessable_single_exon |
|---|---|---|---|---|---|
| gene | 9 | 17 | 8 | 21 | 5 |
| locus_without_gene_model | 0 | 4 | 2 | 18 | 11 |

* Selected models by evidence class x support strength (`model_selection.tsv`, `model_support_strength`; definitions.tsv):

| row_type | model_evidence_class | includes_marginal | marginal_only | none | not_assessable | robust |
|---|---|---|---|---|---|---|
| gene | RNA_partially_supported | 2 | 1 | 0 | 0 | 6 |
| gene | RNA_supported | 3 | 4 | 0 | 0 | 10 |
| gene | contradicted_by_RNA | 0 | 1 | 7 | 0 | 0 |
| gene | homology_only | 0 | 0 | 21 | 0 | 0 |
| gene | not_assessable_single_exon | 0 | 0 | 0 | 5 | 0 |
| locus_without_gene_model | RNA_supported | 0 | 1 | 0 | 0 | 3 |
| locus_without_gene_model | contradicted_by_RNA | 0 | 0 | 2 | 0 | 0 |
| locus_without_gene_model | homology_only | 0 | 0 | 18 | 0 | 0 |
| locus_without_gene_model | not_assessable_single_exon | 0 | 0 | 0 | 11 | 0 |

* The 21 RNA_supported selected models by evidence source: with RNA-seq spliced reads 16; EST only (no RNA-seq, no cDNA) 3 (of which caveat-library ESTs only 3); published cDNA without RNA-seq 2 (TsM_000203200, tsol_wbps:L119). All selected models by `model_evidence_sources`:

| model_evidence_sources | RNA_partially_supported | RNA_supported | contradicted_by_RNA | homology_only | not_assessable_single_exon |
|---|---|---|---|---|---|
| EST | 2 | 0 | 0 | 0 | 0 |
| EST_caveat_library_only | 1 | 3 | 0 | 0 | 0 |
| EST_caveat_library_only+published_cDNA | 0 | 2 | 0 | 0 | 0 |
| RNAseq | 4 | 3 | 1 | 0 | 0 |
| RNAseq+EST | 0 | 4 | 0 | 0 | 0 |
| RNAseq+EST_caveat_library_only | 2 | 6 | 0 | 0 | 0 |
| RNAseq+EST_caveat_library_only+published_cDNA | 0 | 3 | 0 | 0 | 0 |
| none | 0 | 0 | 9 | 39 | 0 |
| not_assessable_single_exon | 0 | 0 | 0 | 0 | 16 |

* `model_selected_source`: WBPS 44, curated 32, hybrid_automatic 2, locus_model 12, read_corrected_automatic 5. needs_manual_review = yes for 28 units (`models_for_manual_review.tsv`, round-2 work list).
* Every tested model (catalogue + revised candidates) by source and class (`model_evidence.tsv`; `model_evidence_class_rnaseq_est_only` gives the class without the published-cDNA source):

| model_source | RNA_partially_supported | RNA_supported | contradicted_by_RNA | homology_only | not_assessable_single_exon |
|---|---|---|---|---|---|
| WBPS | 10 | 10 | 12 | 21 | 7 |
| curated | 3 | 8 | 9 | 18 | 14 |
| locus_model | 1 | 2 | 1 | 14 | 1 |
| revised | 3 | 12 | 2 | 6 | 1 |

* Round 0 used a module-10 curated model for 13 genes and 23 gene-less loci. Evidence class of those round-0 curated models now: RNA_supported 5, contradicted_by_RNA 6, homology_only 14, not_assessable_single_exon 11.
* Selected protein differs from the round-0 protein for 9 units: TsM_000120000 (curated:tsol_wbps:L084 -> revised:TsM_000120000:curated5p_WBPS3p:tsol_wbps:L084, RNA_partially_supported, 160 -> 159 aa); TsM_000195700 (curated:tsol_wbps:L029 -> revised:TsM_000195700:read_corrected:WBPS:TsM_000195700, RNA_supported, 181 -> 159 aa); TsM_000334200 (curated:tsol_wbps:L060 -> revised:TsM_000334200:curated5p_WBPS3p:tsol_wbps:L060, RNA_supported, 180 -> 159 aa); TsM_000501100 (WBPS:TsM_000501100 -> revised:TsM_000501100:read_corrected:WBPS:TsM_000501100, RNA_supported, 77 -> 63 aa); TsM_000778800 (curated:tsol_wbps:L021 -> WBPS:TsM_000778800, RNA_supported, 127 -> 132 aa); TsM_000833000 (WBPS:TsM_000833000 -> revised:TsM_000833000:read_corrected:WBPS:TsM_000833000, RNA_supported, 112 -> 127 aa); TsM_001064500 (WBPS:TsM_001064500 -> curated:tsol_wbps:L019, RNA_partially_supported, 109 -> 188 aa); TsM_001169900 (WBPS:TsM_001169900 -> revised:TsM_001169900:read_corrected:locus_model:tsol_wbps:L078, RNA_supported, 314 -> 232 aa); tsol_wbps:L106 (curated:tsol_wbps:L106 -> revised:tsol_wbps:L106:read_corrected:curated:tsol_wbps:L106, RNA_supported, 116 -> 122 aa). Loci new in round 1 (locus models, no round-0 model): 12.
* model_unresolved (selected model contradicted or in conflict with a supported junction, no conflict-free RNA-supported alternative): 16 units: TsM_000121200, TsM_000303600, TsM_000385700, TsM_000495600, TsM_000551300, TsM_000742100, TsM_000912200, TsM_001003000, TsM_001033500, TsM_001033600, TsM_001066600, TsM_001171300, tsol_wbps:L056, tsol_wbps:L065, tsol_wbps:L105, tsol_wbps:L147.

### What replaces '9 of 15 WBPS models have wrong exon boundaries' (R2-12; `wbps_vs_curated_summary.tsv`)

* **round0_set_15_complete_curated**: 15 loci compared; identical 3; differ from the curated (homology) model 12; correction of the WBPS model supported by RNA 2 (tsol_wbps:L012:17074-17281:RNA_supported[published_cDNA];tsol_wbps:L050:2394-2951:RNA_supported[RNAseq+EST+published_cDNA]); RNA supports the WBPS model against the curated one 3 (tsol_wbps:L021;tsol_wbps:L060;tsol_wbps:L084); both models contradicted 2 (tsol_wbps:L034;tsol_wbps:L076); WBPS supported in part and contradicted in part 1; differ from the homology model only (no RNA evidence either way) 4; not assessable (no WBPS model) 0. Round-0 label 'wrong_exon_boundaries': 9.
* **all_52_curated_models**: 52 loci compared; identical 3; differ from the curated (homology) model 27; correction of the WBPS model supported by RNA 2 (tsol_wbps:L012:17074-17281:RNA_supported[published_cDNA];tsol_wbps:L050:2394-2951:RNA_supported[RNAseq+EST+published_cDNA]); RNA supports the WBPS model against the curated one 7 (tsol_wbps:L021;tsol_wbps:L022;tsol_wbps:L060;tsol_wbps:L062;tsol_wbps:L084;tsol_wbps:L111;tsol_wbps:L122); both models contradicted 3 (tsol_wbps:L033;tsol_wbps:L034;tsol_wbps:L076); WBPS supported in part and contradicted in part 1; differ from the homology model only (no RNA evidence either way) 13; not assessable (no WBPS model) 22. Round-0 label 'wrong_exon_boundaries': 19.

Suggested sentence: "Of the 15 loci with a complete curated model, 12 WBPS19 models differ from the homology model; RNA validates the correction at 2 (TSOL18 by spliced reads, ESTs and cDNA; Tso31 by the published cDNAs only), supports the WBPS model against the curated one at 3, contradicts both at 2 and part of the WBPS model at 1; 4 differ from the homology model without RNA evidence either way." (numbers: first row of the summary table).

### TsM_000120000 (L084) and TsM_000334200 (L060) (R2-11)

_Superseded in round 2 for TsM_000120000: the L084 hybrid below is withdrawn (r2_withdrawn_models.tsv); TsM_000120000 is represented by its 3' fragment (no signal-peptide / GPI call). L060 keeps its hybrid, a single-domain transcript documented by one caveat-library EST (R2_GENE_MODELS_REPORT.md section 4)._
* **TsM_000120000** (superseded in round 2): round 0 `curated:tsol_wbps:L084` -> selected in round 1 `revised:TsM_000120000:curated5p_WBPS3p:tsol_wbps:L084` (RNA_partially_supported; a_i_round0_contradicted_replaced_by_partially_RNA_supported_model); introns: 2538-4194:no_RNA_evidence;2005-2222:RNA_supported[RNAseq_ge2_unique_in_1_library;EST_exact_splice; pooled 364, eggs 8/356; EST 1 (0 outside caveat lib)].
  protein_length: 160 -> 159; sp_call: yes -> yes; gpi_call: no -> yes; predgpi_score: NA -> 1; n_tm: 0 -> 0; topology_class: secreted -> gpi_anchored; family_class: OAF_member -> OAF_member; unit_order: OAF -> OAF; named_type_call: divergent_unnamed -> divergent_unnamed.
  Round-0 stored values (master table): SP effective yes, WBPS topology no_sp_no_tm. Alternatives tested: WBPS:TsM_000120000=RNA_partially_supported(1s/1nonmarginal/0c/0conf;robust;qualified_but_lost_tie_break_to_revised:TsM_000120000:curated5p_WBPS3p:tsol_wbps:L084);curated:tsol_wbps:L084=contradicted_by_RNA(0s/0nonmarginal/1c/1conf;none;round0_model_contradicted_by_RNA_replaced);revised:TsM_000120000:WBPS5p_curated3p:tsol_wbps:L084=contradicted_by_RNA(0s/0nonmarginal/1c/1conf;none;contradicted_by_RNA);revised:TsM_000120000:read_corrected:curated:tsol_wbps:L084=homology_only(0s/0nonmarginal/0c/1conf;none;ineligible_revised_model(incomplete_ORF_or_noncanonical_splice_or_premature_stop)).
* **TsM_000334200**: round 0 `curated:tsol_wbps:L060` -> selected in round 1 `revised:TsM_000334200:curated5p_WBPS3p:tsol_wbps:L060` (RNA_supported; a_i_round0_contradicted_replaced_by_RNA_supported_model); introns: 5228-7035:RNA_supported[EST_exact_splice; EST 1 (0 outside caveat lib); marginal];7351-7569:RNA_supported[RNAseq_ge2_unique_in_1_library;EST_exact_splice; pooled 280, eggs 5/275; EST 3 (1 outside caveat lib)].
  protein_length: 180 -> 159; sp_call: yes -> yes; gpi_call: no -> yes; predgpi_score: NA -> 1; n_tm: 0 -> 0; topology_class: secreted -> gpi_anchored; family_class: OAF_member -> OAF_member; unit_order: OAF -> OAF; named_type_call: divergent_unnamed -> divergent_unnamed.
  Round-0 stored values (master table): SP effective yes, WBPS topology other_single_pass. Alternatives tested: WBPS:TsM_000334200=RNA_partially_supported(1s/1nonmarginal/0c/0conf;robust;qualified_but_lost_tie_break_to_revised:TsM_000334200:curated5p_WBPS3p:tsol_wbps:L060);curated:tsol_wbps:L060=contradicted_by_RNA(1s/0nonmarginal/1c/1conf;marginal_only;round0_model_contradicted_by_RNA_replaced);revised:TsM_000334200:WBPS5p_curated3p:tsol_wbps:L060=contradicted_by_RNA(0s/0nonmarginal/1c/1conf;none;contradicted_by_RNA).
  * TsM_000120000 ORF of hybrid curated 5' exon 4195-4264 + 2223-2537 + WBPS 3' exon (extended to 1810, then 1712-1809): protein 159 aa; stop (1912, 1910); CDS 1910-2004,2223-2537,4195-4264; C-terminus ...LTTGGSALSSAISMVVFACMAVFFA -> stop codon upstream (5') of the 1810-1901 donor: 1810-1901 is a 3' UTR intron; the curated intron 1810-2222 shares its acceptor-side coordinate (1810) and is not used (1 fragment vs 496)
  * TsM_000120000 ORF of WBPS model (2576-2621 + 2223-2537 + 1902-2004, then 1500-1809): protein 151 aa; stop (1912, 1910); CDS 1910-2004,2223-2537,2576-2621; C-terminus ...LTTGGSALSSAISMVVFACMAVFFA -> stop codon upstream (5') of the 1810-1901 donor: 1810-1901 is a 3' UTR intron; the curated intron 1810-2222 shares its acceptor-side coordinate (1810) and is not used (1 fragment vs 496)
  * TsM_000334200 ORF of the selected model, 3' exon extended by 600 bp: protein 159 aa; stop (7662, 7664); C-terminus ...LTTGGSALSFAISMVVFACMAVFFA -> stop codon upstream of 7673: the EST-only junction 7673-7764 would be a 3' UTR intron
  * The 5' end of TsM_000120000 is NOT decided by RNA: neither the curated signal-peptide exon (intron 2538-4194) nor the WBPS 5' exon (38-bp intron 2538-2575) has a spliced read; the hybrid wins only by the homology tie-break. Short introns are not implausible here: 5772 WBPS19 introns are < 40 bp and 83% of them have >= 2 pooled spliced fragments (`checks/short_intron_check.tsv`). The signal-peptide call of this gene therefore depends on an untested exon.

### TSOL18 (TsM_000390400, L050)

* junction 1895-2087: 1895-2087: pooled unique 271, full-depth eggs 26/245, libraries >= 2: 2, EST 13 (0 outside caveat lib), competitor none:0, contradicted False
* junction 2394-2951: 2394-2951: pooled unique 3265, full-depth eggs 1175/2089, libraries >= 2: 2, EST 15 (0 outside caveat lib), competitor none:0, contradicted False
* junction 2394-2956: 2394-2956: pooled unique 0, full-depth eggs 0/0, libraries >= 2: 0, EST 0 (0 outside caveat lib), competitor 2394-2951:3265, contradicted True
* junction 3007-3084: 3007-3084: pooled unique 4010, full-depth eggs 1139/2869, libraries >= 2: 2, EST 11 (0 outside caveat lib), competitor 3011-3084:440, contradicted False
* junction 3011-3084: 3011-3084: pooled unique 440, full-depth eggs 314/126, libraries >= 2: 2, EST 2 (0 outside caveat lib), competitor 3007-3084:4010, contradicted False
* ORF of the read-supported transcript (exons 1843-1894, 2088-2393, 2952-3006, 3085-...; ATG 1843): protein 130 aa; stop codon at (2984, 2986); CDS blocks 1843-1894,2088-2393,2952-2986 -> **stop codon lies upstream of the 3007-3084 junction: that junction (and the alternative donor 3011-3084) is a 3' UTR intron of the 130-aa product, not a coding intron**
* WBPS19 model (acceptor 2957, coding exon 3085-3132): WBPS protein 151 aa; intron 2394-2956 has 0 spliced fragments; the curated acceptor 2952 (5 nt upstream) carries the reads -> **WBPS reads through the true stop because of the shifted acceptor and continues across the UTR intron: 151 aa instead of 130 aa; corrected model = curated (KY270461 / AF017788 structure), RNA_supported (both introns), transcript with a spliced 3' UTR (3007-3084, minor donor 3011)**
* Corrected model: `curated:tsol_wbps:L050` = 130 aa, class RNA_supported; 3' UTR junctions on the gene strand: 3007-3084:4010;3011-3084:440.
* TsM_000130200: `WBPS:TsM_000130200` (RNA_supported); introns 3315-4562:RNA_supported[RNAseq_ge2_unique_in_1_library;EST_exact_splice;published_cDNA_exact_splice; pooled 14, eggs 0/0; EST 1 (0 outside caveat lib)];4869-5723:RNA_supported[RNAseq_ge2_unique_in_1_library;EST_exact_splice;published_cDNA_exact_splice; pooled 16, eggs 1/0; EST 1 (0 outside caveat lib)]; 3' UTR junctions 5801-5879:194.
* TsM_000203200: `curated:tsol_wbps:L012` (RNA_supported); introns 17074-17281:RNA_supported[published_cDNA_exact_splice];15779-16785:RNA_supported[published_cDNA_exact_splice];15272-15487:RNA_supported[EST_exact_splice;published_cDNA_exact_splice; EST 1 (0 outside caveat lib)]; 3' UTR junctions NA.
* TsM_001089500: `WBPS:TsM_001089500` (RNA_partially_supported); introns 1024-1231:no_RNA_evidence;181-723:RNA_supported[EST_exact_splice; EST 2 (1 outside caveat lib)]; 3' UTR junctions NA.
* TsM_001089600: `WBPS:TsM_001089600` (homology_only); introns 3353-3560:no_RNA_evidence;3864-4619:no_RNA_evidence;4911-5126:no_RNA_evidence; 3' UTR junctions NA.
* TsM_000794200: `WBPS:TsM_000794200` (RNA_partially_supported); introns 35039-35251:no_RNA_evidence;35288-35290:no_RNA_evidence;35549-36067:no_RNA_evidence;36184-36187:no_RNA_evidence;36327-36542:RNA_supported[RNAseq_ge2_unique_in_1_library; pooled 4, eggs 4/0]; 3' UTR junctions NA.
* tsol_wbps:L119: `curated:tsol_wbps:L119` (RNA_supported); introns 853-1033:RNA_supported[EST_exact_splice;published_cDNA_exact_splice; EST 8 (0 outside caveat lib)]; 3' UTR junctions NA.

### Model integrity (R1-34, R2-10; `model_integrity.tsv`)

| family_class | row_type | False | True |
|---|---|---|---|
| OAF_member | gene | 10 | 29 |
| OAF_member | locus_without_gene_model | 29 | 6 |
| OAF_oncA_mixed | gene | 1 | 2 |
| family_associated_noFnIII | gene | 3 | 0 |
| oncA_like | gene | 7 | 8 |

Named cases (`named_integrity_checks.tsv`):

| unit_id | family_class | model_selected | protein_length | complete_orf | integrity_pass | integrity_fail_reasons |
|---|---|---|---|---|---|---|
| TsM_000235800 | family_associated_noFnIII | WBPS:TsM_000235800 | 81 | True | False | no_FnIII_unit_family_associated_class |
| TsM_000308000 | family_associated_noFnIII | WBPS:TsM_000308000 | 58 | True | False | no_FnIII_unit_family_associated_class;probable_pseudogene_module10 |
| TsM_000501100 | family_associated_noFnIII | revised:TsM_000501100:read_corrected:WBPS:TsM_000501100 | 63 | True | False | no_FnIII_unit_family_associated_class;contig_edge_partial |
| TsM_000794200 | OAF_member | WBPS:TsM_000794200 | 239 | True | False | frameshift_in_module10_curated_locus_alignment;stop_codon_in_module10_curated_locus_alignment;probable_pseudogene_module10 |
| TsM_000819700 | OAF_member | WBPS:TsM_000819700 | 124 | False | False | no_stop_codon;stop_codon_in_module10_curated_locus_alignment;contig_edge_partial;probable_pseudogene_module10 |
| TsM_001089500 | OAF_member | WBPS:TsM_001089500 | 180 | False | False | no_stop_codon;contig_edge_partial |

### Fate of the withdrawn Tier 1 (`old_tier1_fate.tsv`; descriptive, not a ranking)

* 14 Tier-1 genes: integrity_pass 10 / fail 4; model evidence RNA_partially_supported 1, RNA_supported 6, contradicted_by_RNA 1, homology_only 3, round2:fragment_of_gene_split_across_contigs 3; calibrated egg evidence (WBPS19 introns) no_spliced_read_multiexon 7, spliced_one_library 2, spliced_replicated 1, spliced_replicated_strong 4; on the selected gene model (coding + UTR introns, final integration) no_spliced_read_multiexon 7, spliced_one_library 1, spliced_replicated 1, spliced_replicated_strong 5.
| gene_id | corrected_name | model_evidence_class | integrity_pass | integrity_fail_reasons | egg_rna_evidence | egg_rna_evidence_selected_model | secretion_prediction |
|---|---|---|---|---|---|---|---|
| TsM_000120000 | unnamed | round2:fragment_of_gene_split_across_contigs | False | no_start_Met;round2_protein_prediction_status:fragment_no_protein_prediction | spliced_replicated_strong | spliced_replicated_strong | not_called_fragment: signal peptide and C-terminal anchor not called (fragment; not a protein prediction) |
| TsM_000130200 | TSOL16A | RNA_supported | True | NA | spliced_one_library | spliced_replicated | predicted secreted (signal peptide, no TM segment) |
| TsM_000308000 | unnamed | homology_only | False | no_FnIII_unit_family_associated_class;probable_pseudogene_module10 | no_spliced_read_multiexon | no_spliced_read_multiexon | predicted GPI-anchored (signal peptide + PredGPI omega site) |
| TsM_000334200 | unnamed | RNA_supported | True | NA | spliced_replicated_strong | spliced_replicated_strong | predicted GPI-anchored (signal peptide + PredGPI omega site) |
| TsM_000390400 | TSOL18 | RNA_supported | True | NA | spliced_replicated_strong | spliced_replicated_strong | predicted secreted (signal peptide, no TM segment) |
| TsM_000406700 | unnamed | RNA_supported | True | NA | spliced_replicated_strong | spliced_replicated_strong | predicted GPI-anchored (signal peptide + PredGPI omega site) |
| TsM_000621200 | unnamed | RNA_supported | True | NA | spliced_replicated | spliced_replicated_strong | predicted GPI-anchored (signal peptide + PredGPI omega site) |
| TsM_000778800 | unnamed | RNA_supported | True | NA | no_spliced_read_multiexon | no_spliced_read_multiexon | predicted secreted (signal peptide, no TM segment) |
| TsM_000794200 | TSO45-type locus L014 (probable pseudogene) | RNA_partially_supported | False | frameshift_in_module10_curated_locus_alignment;stop_codon_in_module10_curated_locus_alignment;probable_pseudogene_module10 | spliced_one_library | spliced_one_library | predicted GPI-anchored (signal peptide + PredGPI omega site) |
| TsM_000819700 | Tso31-like (L111, contig edge) | round2:fragment_of_gene_split_across_contigs | False | stop_codon_in_module10_curated_locus_alignment;probable_pseudogene_module10 | no_spliced_read_multiexon | no_spliced_read_multiexon | predicted GPI-anchored (signal peptide + PredGPI omega site) |
| TsM_000885400 | unnamed | homology_only | True | NA | no_spliced_read_multiexon | no_spliced_read_multiexon | predicted GPI-anchored (signal peptide + PredGPI omega site) |
| TsM_001033500 | unnamed | contradicted_by_RNA | True | NA | no_spliced_read_multiexon | no_spliced_read_multiexon | predicted secreted (signal peptide, no TM segment) |
| TsM_001089500 | TSO45-4-type two-FnIII product (contig-edge model) | round2:fragment_of_gene_split_across_contigs | True | NA | no_spliced_read_multiexon | no_spliced_read_multiexon | predicted GPI-anchored (signal peptide + PredGPI omega site) |
| TsM_001089600 | TSO45-like (contig_01377) | homology_only | True | NA | no_spliced_read_multiexon | no_spliced_read_multiexon | predicted GPI-anchored (signal peptide + PredGPI omega site) |

* 8 Tier-2 non-OAF genes: in the member table 0; egg evidence no_spliced_read_multiexon 8.

### Changes after lead review (phase 2 of the integration)

Three fix-backs: (a) stricter selection rule - a candidate may replace the round-0 / annotated model only if that model is contradicted by RNA, or if the candidate has strictly more introns with NON-marginal RNA support and keeps every RNA-supported intron of the round-0 model; marginal-only support never triggers a replacement (definitions.tsv E2_selection); (b) `model_evidence_sources` and `model_support_strength` in model_evidence / model_selection / family_member_table; (c) automatic models labelled `read_corrected_automatic` / `hybrid_automatic`, column `needs_manual_review`, work list `models_for_manual_review.tsv`.

* Units whose selection changed against the frozen phase-1 selection (`selection_changes_after_lead_review.tsv`, 1): TsM_000085200: locus_model:tsol_wbps:L028 (RNA_partially_supported, 333 aa) -> WBPS:TsM_000085200 (RNA_supported, marginal_only, 194 aa; a_keep_round0_model_RNA_supported).
* Alternatives with RNA support that were not selected: 24 (`alternative_models_not_selected.tsv`); of these, marginal-only alternatives that cannot replace the round-0 model: 1 (TsM_000085200 locus_model:tsol_wbps:L028).
* Models for manual review: 28 units; by reason (a unit can have several): automatic_model 7, marginal_only_support 7, model_unresolved 16.

## 2. Checks

* Intron recount vs the expression team (`checks/check_intron_recount_vs_expression_team.tsv`): 321 introns; equal: pooled_unique 321, egg_full 321, competitor 321, contradicted 321, est 321, est_excl 321.
* Independent recount from `junctions_genomewide.tsv.gz` (no shared code) at L050 / L084 / L060 (`checks/spot_check_junctions_independent.tsv`): 15/15 agree.

| contig | intron | egg_full_rep1_recount | egg_full_rep2_recount | pooled_unique_recount | pooled_unique_table | agree |
|---|---|---|---|---|---|---|
| pathogen_TSM_contig_01408 | 1895-2087 | 26 | 245 | 271 | 271 | True |
| pathogen_TSM_contig_01408 | 2394-2951 | 1175 | 2089 | 3265 | 3265 | True |
| pathogen_TSM_contig_01408 | 2394-2956 | 0 | 0 | 0 | 0 | True |
| pathogen_TSM_contig_01408 | 3007-3084 | 1139 | 2869 | 4010 | 4010 | True |
| pathogen_TSM_contig_01408 | 3011-3084 | 314 | 126 | 440 | not_a_model_intron | True |
| pathogen_TSM_contig_01878 | 5228-7035 | 0 | 0 | 0 | 0 | True |
| pathogen_TSM_contig_01878 | 6437-7035 | 0 | 0 | 0 | 0 | True |
| pathogen_TSM_contig_01878 | 7351-7569 | 5 | 275 | 280 | 280 | True |
| pathogen_TSM_contig_01878 | 7351-7764 | 0 | 0 | 0 | 0 | True |
| pathogen_TSM_contig_01878 | 7673-7764 | 0 | 0 | 0 | not_a_model_intron | True |
| pathogen_TSM_contig_02710 | 1810-1901 | 11 | 485 | 496 | not_a_model_intron | True |
| pathogen_TSM_contig_02710 | 1810-2222 | 1 | 0 | 1 | 1 | True |
| pathogen_TSM_contig_02710 | 2005-2222 | 8 | 356 | 364 | 364 | True |
| pathogen_TSM_contig_02710 | 2538-2575 | 0 | 0 | 0 | 0 | True |
| pathogen_TSM_contig_02710 | 2538-4194 | 0 | 0 | 0 | 0 | True |

* Feature re-derivation reproduces the stored calls on the unchanged WBPS family proteins (`checks/check_feature_rederivation_summary.tsv`; TMbed ran on CPU, module 08 on GPU):

| feature | n_compared | n_agree | n_disagree |
|---|---|---|---|
| sp_deepsig | 56 | 56 | 0 |
| sp_tmbed | 56 | 53 | 3 |
| sp_call | 56 | 55 | 1 |
| n_tm | 56 | 56 | 0 |
| gpi_call | 56 | 56 | 0 |
| topology_class | 56 | 55 | 1 |
| predgpi_score | 56 | 56 | 0 |
| sp_deepsig_genomewide | 60 | 60 | 0 |
| topology_class_uniform | 60 | 60 | 0 |
| family_class_m10 | 60 | 60 | 0 |
| architecture_m10 | 60 | 60 | 0 |
| unit_order_m10 | 60 | 60 | 0 |
| canonical_small_antigen_m10 | 60 | 60 | 0 |
| named_type_call_m10 | 60 | 60 | 0 |

* Translation of every selected CDS vs the stored protein of the same model (`checks/check_translation_selected_models.tsv`): True 79, False 9, NA 7 (NA = new revised model; False = locus models only, where the stored miniprot protein contains frameshift-corrected or partial codons that a CDS cannot represent).

## 3. Member-table rows requested for spot checks (`family_member_table.tsv`, selected columns)

Model / prediction columns of superseded units are the round-2 values; `round2_status` gives fragment_flag and protein_prediction_status.

| gene_id | round2_status | family_class | named_type | corrected_name | model_selected | model_selected_source | model_evidence_class | model_support_strength | model_evidence_sources | needs_manual_review | protein_length | integrity_pass | secretion_prediction | egg_rna_evidence_gene | egg_rna_evidence_selected_model | spliced_unique_non_egg_libraries_selected_model | depth_ratio_median_5lib | tmul_oncosphere_call |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| TsM_000390400 | none; complete_protein | OAF_member | 18K | TSOL18 | curated:tsol_wbps:L050 | curated | RNA_supported | robust | RNAseq+EST_caveat_library_only+published_cDNA | no | 130 | True | predicted secreted (signal peptide, no TM segment) | spliced_replicated_strong | spliced_replicated_strong | 1 | 4.2 | oncosphere_enriched |
| TsM_000130200 | none; complete_protein | OAF_member | 16K | TSOL16A | WBPS:TsM_000130200 | WBPS | RNA_supported | robust | RNAseq+EST_caveat_library_only+published_cDNA | no | 133 | True | predicted secreted (signal peptide, no TM segment) | spliced_one_library | spliced_replicated | 29 | 4.06 | unreliable_model |
| TsM_000203200 | none; complete_protein | OAF_member | Tso31_d2 | Tso31 (Tso31a-d transcripts) | curated:tsol_wbps:L012 | curated | RNA_supported | robust | EST_caveat_library_only+published_cDNA | no | 253 | True | predicted GPI-anchored (signal peptide + PredGPI omega site) | no_spliced_read_multiexon | no_spliced_read_multiexon | 0 | 1.09 | oncosphere_enriched |
| TsM_000120000 | superseded in round 2: proven_by_transcript; fragment_no_protein_prediction | OAF_member | divergent_unnamed | unnamed | r2:TsM_000120000:3prime_fragment_FnIII_tail | round2_fragment | round2:fragment_of_gene_split_across_contigs | round2_unit_grade | round2_evidence:X0021;X0052;X0056 | yes | 135 | False | not_called_fragment: signal peptide and C-terminal anchor not called (fragment; not a protein prediction) | spliced_replicated_strong | spliced_replicated_strong | 0 | 2.02 | oncosphere_enriched |
| TsM_000334200 | none; complete_protein | OAF_member | divergent_unnamed | unnamed | revised:TsM_000334200:curated5p_WBPS3p:tsol_wbps:L060 | hybrid_automatic | RNA_supported | includes_marginal | RNAseq+EST | yes | 159 | True | predicted GPI-anchored (signal peptide + PredGPI omega site) | spliced_replicated_strong | spliced_replicated_strong | 0 | 1.09 | other_stage_max:adult_whole |
| TsM_000955400 | none; complete_protein | OAF_member | divergent_unnamed | unnamed | WBPS:TsM_000955400 | WBPS | RNA_partially_supported | marginal_only | EST_caveat_library_only | yes | 434 | True | predicted GPI-anchored (signal peptide + PredGPI omega site) | spliced_one_library | spliced_replicated | 0 | NA | oncosphere_enriched |
| TsM_001033600 | superseded in round 2: probable; unresolved | OAF_member | divergent_unnamed | unnamed | r2:TsM_001033600:completed_from_tsol_mex_MIEF01007566.1 | round2_completed_from_other_assembly | round2:fragment_of_gene_split_across_contigs | round2_unit_grade | round2_evidence:X0058;X0098 | yes | 155 | False | not presented as a protein prediction (round-2 gene model unresolved) | no_spliced_read_multiexon | no_spliced_read_multiexon | 1569 | 1.29 | unreliable_model |
| TsM_000495600 | none; unresolved | OAF_oncA_mixed | divergent_unnamed | unnamed | WBPS:TsM_000495600 | WBPS | RNA_partially_supported | includes_marginal | RNAseq+EST_caveat_library_only | yes | 499 | True | predicted membrane (other single pass) | no_spliced_read_multiexon | no_spliced_read_multiexon | 20 | 1.06 | oncosphere_enriched |

Egg evidence: `egg_rna_evidence_gene` is counted on the WBPS19 introns (genome-wide scale); `egg_rna_evidence_selected_model` on the coding + UTR introns of the selected model (final integration, review S-006; rule `workflow/06_expression/docs/r2_egg_splice_rule.md`; per-library counts and the coding-only class in the member table and in `results/expression/r2_egg_splice_selected_models_classes.tsv`). Family statements and Table 3 use the latter. `spliced_unique_non_egg_libraries_selected_model` is still counted on the round-1 selected model (module-11 e02 table).

## 4. Status per triage id

| id | status | what | evidence |
|---|---|---|---|
| R2-12 | done | Every intron and model graded (RNA-seq, EST, published cDNA); '9/15 wrong' replaced by counts of differences validated by RNA. | model_intron_evidence.tsv, model_evidence.tsv, wbps_vs_curated_*.tsv |
| R2-11 | done | Rule implemented; hybrids built and tested for L084 and L060 (read-supported 3' exon); SP/GPI/topology and unit class re-derived. Superseded in round 2 for L084: hybrid withdrawn (R2_GENE_MODELS_REPORT.md). | model_selection.tsv, hybrid_model_tests.tsv, revised_model_features.tsv |
| R1-34 / R2-10 | done | Integrity criterion applied to every member; named cases checked. | model_integrity.tsv, named_integrity_checks.tsv |
| R2-06 | partly | Both FnIII-less genes are one class (module 10); here their models, integrity and evidence are reported side by side; TsM_000308000 stays a 58-aa WBPS model without RNA evidence (re-modelling from the genome is not possible without spliced reads). | family_member_table.tsv, model_integrity.tsv |
| R1-33 / R2-25 / R3-16 | done | Tiers withdrawn; descriptive per-member table without score/tier/rank; old Tier 1 fate documented; no exon-RPM for the adhesome (not adopted by triage). | family_member_table.tsv (+ data dictionary), family_member_summary.tsv, old_tier1_fate.tsv |
| R2-19 | done (tables); clean-up of other modules' files pending | Synonym table with locally verified accessions; corrected label of TsM_001089500; wording rules; every occurrence of the label listed. | nomenclature_*.tsv, label_TsM_001089500.tsv |
| R2-26 / R2-44 | round 2 (not done) | Descriptor columns (identity to the vaccine antigens, sequons relative to FnIII, structure-based sequon-free patches) left for round 2. | - |
| R2-43 | owner decision (not done) | SignalP 6 / NetGPI are licence-gated; only DeepSig/TMbed/PredGPI used. | - |

## 5. Results that contradict statements elsewhere (files not edited)

| file:line | what this work shows |
|---|---|
| workflow/11_integration/gene_models/inputs_round0/SYNTHESIS.md:238 | 'wrong exon boundaries: 9' of 15: means 'differ from the homology model'; RNA validates the correction at 2 and supports WBPS against curated at 3 (section 1). |
| workflow/11_integration/gene_models/inputs_round0/SYNTHESIS.md:241 | Curated models used for genes include L084 and L060, contradicted by RNA; replaced by automatic hybrids in round 1 (the L084 hybrid is withdrawn in round 2). |
| results/antigen_family/SUMMARY.md:not_found | The WBPS acceptor of TSOL18 intron 2 is shifted by 5 nt (intron end 2956 vs 2951), not 3 nt. |
| results/antigen_family/SUMMARY.md:not_found | TsM_001089500 is not TSO45-4B: it is identical to residues 1-180 of the TSO45-4 gene CDS AF267124 and contains the FnIII exon that the 152-aa 4B transcript skips (label_TsM_001089500.tsv). |
| results/antigen_family/SUMMARY.md:not_found | The 4-exon two-FnIII structure is gene TSO45-4 (AF267124), not the 4B transcript. |
| reviews/round1/implementation/team_expression.md:134 | 'curated intron 2538-4194 covered by reads' is not evidence against it: egg coverage is dominated by genomic DNA (same report, section 3); the 5' end of L084 is undecided by RNA. |
| reviews/round1/implementation/team_expression.md:143 | Differs from this table (more models fully supported) because the published T. solium cDNAs are added as a source and the unit set is the revised membership; model_evidence_class_rnaseq_est_only gives the RNA-seq + EST view. |
| workflow/11_integration/gene_models/inputs_round0/candidate_tiers.tsv (Tier1 rows TsM_000120000, TsM_000334200) | Topology from unsupported curated models (OncoAg / OncoAg-TM); round 1 predicted the hybrids GPI-anchored; superseded in round 2 for TsM_000120000 (fragment, no signal-peptide / GPI call). |

All 61 occurrences of the TSO45-4B label in module-10 and round-0 integration files are listed with a classification in `nomenclature_label_occurrences.tsv` (correct_use_for_the_152aa_transcript 12, record_name_TSO45-4B_used_for_the_252aa_two_FnIII_CDS_of_gene_record_AF267124 41, transcript_name_used_for_the_two_FnIII_gene_or_model 1, unclear_check_by_hand 2, wrong_label_applied_to_TsM_001089500_or_L011 5).

## 6. Not verified, limitations, left for round 2

* Unspliced coverage (intron retention, read-through) was not used to judge any model; egg coverage is gDNA-dominated and BAM-level coverage of cyst libraries was not re-examined.
* Revised (read-corrected, hybrid) models are automatic constructions from junctions of 10 M-pair libraries and need manual review (`models_for_manual_review.tsv`); marginal support (exactly 2 fragments, caveat EST library) is flagged and can no longer trigger a replacement of the annotation.
* Locus models are miniprot alignments; where module 10's protein contains frameshift-corrected codons the CDS translation has internal stops (integrity fails) and the re-derived unit class can differ from module 10's class.
* Host similarity, cyst TPM, orthology and cross-species calls are those of the WBPS19 protein / transcript; they were not recomputed for changed models (column expression_reliability flags this).
* Copy number and variation are joined by coordinates to the read team's frozen target list; loci outside it are not_measured.
* SignalP 6 / NetGPI (R2-43, owner), the R2-26/R2-44 descriptor columns (identity to vaccine antigens, sequons, structure-based sequon-free patches) and an assembly-level resolution of the split TSO45-4 gene (AF267124 nt 540-759 align to contig_00392 near TsM_000501100 at 91 % identity) are left for round 2.
* Spliced cyst reads for TsM_001033600 and others are reported per selected model; no new alignments were made.
