# Locus-caller benchmark on the real genome: `wbps_partial_dev` (PARTIAL GENOME — development only (not for the paper))

Partial WBPS search (pass-1 hits of 19/25 ORF chunks, c50 only, no self-set hits); truth and loci restricted to the 1,303 contigs up to the last contig with a hit in FASTA order (93.8 of 122.4 Mb; 13 of 15 pilot contigs). DEVELOPMENT ONLY.

* **evalue** rule: loci `data/search_validation/rerun_wbps_partial/loci_evalue/validation/wbps_partial_loci_final.tsv` (3379 loci in scope); 9937 protein-coding genes, 210 Pfam-GA truth genes; HSP tables: `data/search_validation/wbps_partial/wbps_partial.hits.tsv.gz`; covered contigs: 1303; locus_domains.py on 3379 loci (all; 151 clean novel), one thread, 311s; 200-locus pilot 40s.
* **bits** rule: loci `data/search_validation/rerun_wbps_partial/loci_bits/validation/wbps_partial_loci_final.tsv` (3370 loci in scope); 9937 protein-coding genes, 210 Pfam-GA truth genes; HSP tables: `data/search_validation/wbps_partial/wbps_partial.hits.tsv.gz`; covered contigs: 1303; locus_domains.py on 3370 loci (all; 151 clean novel), one thread, 304s; 200-locus pilot 42s.

## Synthetic set said X — real genome says Y

| metric | synthetic | real |
|---|---|---|
| gene recall, any family, clean loci [evalue] | 28/28 = 100 % | 201/210 = 95.7% |
| gene recall, right family strict / lenient, clean [evalue] | 28/28 family correct | 84.3% / 92.4% |
| gene recall, any family, hc_v0 loci [evalue] | — | 193/210 = 91.9% |
| precision: clean loci on annotated or partially annotated genes [evalue] | 29/29 = 100 % | 2998/3149 = 95.2% |
| family precision: annotated clean loci of Pfam-defined families whose gene has that Pfam [evalue] | (not measured) | 169/2684 = 6.3% |
| merge: clean loci on truth genes overlapping CDS of >= 2 genes [evalue] | 0 | 69/180 = 38.3% |
| split: truth genes covered by >= 2 clean loci [evalue] | 1/28 | 10/201 = 5.0% |
| both gene ends within 30 nt (1:1 pairs, clean) [evalue] | 23/27 = 85 % | 22.9% of 96 (median max-end error 332 nt) |
| gene recall, any family, clean loci [bits] | 28/28 = 100 % | 201/210 = 95.7% |
| gene recall, right family strict / lenient, clean [bits] | 28/28 family correct | 84.3% / 92.4% |
| gene recall, any family, hc_v1 loci [bits] | — | 192/210 = 91.4% |
| precision: clean loci on annotated or partially annotated genes [bits] | 29/29 = 100 % | 3014/3165 = 95.2% |
| family precision: annotated clean loci of Pfam-defined families whose gene has that Pfam [bits] | (not measured) | 169/2698 = 6.3% |
| merge: clean loci on truth genes overlapping CDS of >= 2 genes [bits] | 0 | 69/181 = 38.1% |
| split: truth genes covered by >= 2 clean loci [bits] | 1/28 | 11/201 = 5.5% |
| both gene ends within 30 nt (1:1 pairs, clean) [bits] | 23/27 = 85 % | 22.9% of 96 (median max-end error 332 nt) |

**Pilot (15 tuning contigs) vs rest** — clean loci:

| rule | region | truth_genes | recall_any | recall_strict | exon_lt90_recall | split_rate | merge_rate_truth | clean_loci | frac_annot_or_partial | both_ends_le30 | n_1to1 |
|---|---|---|---|---|---|---|---|---|---|---|---|
| evalue | pilot | 19 | 0.947 | 0.737 | 0.690 | 0.000 | 0.533 | 178 | 0.972 | 0.143 | 7 |
| evalue | rest | 191 | 0.958 | 0.853 | 0.361 | 0.055 | 0.370 | 2971 | 0.951 | 0.236 | 89 |
| evalue | all | 210 | 0.957 | 0.843 | 0.391 | 0.050 | 0.383 | 3149 | 0.952 | 0.229 | 96 |
| bits | pilot | 19 | 0.947 | 0.737 | 0.621 | 0.000 | 0.533 | 180 | 0.972 | 0.143 | 7 |
| bits | rest | 191 | 0.958 | 0.853 | 0.347 | 0.060 | 0.367 | 2985 | 0.951 | 0.236 | 89 |
| bits | all | 210 | 0.957 | 0.843 | 0.372 | 0.055 | 0.381 | 3165 | 0.952 | 0.229 | 96 |

## Rule `evalue`

**Gene-level recall** (truth = Pfam-GA genes of Pfam-defined families; adhesome = canonical master table, R1-31):

| truth_set | locus_set | region | n_genes | recall_any | recall_strict | recall_lenient | cds_cov_median_found | n_split |
|---|---|---|---|---|---|---|---|---|
| pfam_ga | all | all | 210 | 1.000 | 0.886 | 0.967 | 0.981 | 12 |
| pfam_ga | clean | all | 210 | 0.957 | 0.843 | 0.924 | 0.981 | 10 |
| pfam_ga | clean | pilot | 19 | 0.947 | 0.737 | 0.842 | 0.985 | 0 |
| pfam_ga | clean | rest | 191 | 0.958 | 0.853 | 0.932 | 0.980 | 10 |
| pfam_ga | hc_v0 | all | 210 | 0.919 | 0.809 | 0.886 | 0.981 | 4 |
| pfam_ga | hc_v1 | all | 210 | 0.919 | 0.809 | 0.886 | 0.981 | 4 |
| adhesome_permissive | all | all | 288 | 0.983 | 0.858 | 0.917 | 0.967 | 13 |
| adhesome_permissive | clean | all | 288 | 0.951 | 0.826 | 0.885 | 0.967 | 11 |
| adhesome_permissive | hc_v0 | all | 288 | 0.858 | 0.753 | 0.812 | 0.970 | 5 |
| adhesome_permissive | hc_v1 | all | 288 | 0.858 | 0.753 | 0.812 | 0.970 | 5 |
| adhesome_strict | all | all | 136 | 0.985 | 0.875 | 0.941 | 0.983 | 4 |
| adhesome_strict | clean | all | 136 | 0.919 | 0.809 | 0.875 | 0.983 | 2 |
| adhesome_strict | hc_v0 | all | 136 | 0.868 | 0.772 | 0.838 | 0.983 | 1 |
| adhesome_strict | hc_v1 | all | 136 | 0.868 | 0.772 | 0.838 | 0.983 | 1 |

Per family (pfam_ga, clean loci, all contigs): adhesion_gpcr 3/3 (strict 3); cadherin 43/43 (strict 36); claudin 2/2 (strict 2); collagen 2/11 (strict 2); cub 3/3 (strict 3); egf 34/34 (strict 31); fn3 39/39 (strict 31); galectin 1/1 (strict 1); igsf 56/56 (strict 52); integrin 5/5 (strict 5); laminin 5/5 (strict 5); ldla 10/10 (strict 10); lectin_ctype 3/3 (strict 3); protocadherin 11/11 (strict 11); tsp1 7/7 (strict 7); vinculin_talin 5/5 (strict 3); vwa 2/2 (strict 2)

**Exon-level recall** (clean loci; any = >= 1 nt covered; `_found_genes` = among exons of genes found):

| position | len_class | n_exons | recall_any | recall_half | recall_any_found_genes |
|---|---|---|---|---|---|
| all | all | 2292 | 0.828 | 0.825 | 0.897 |
| all | <90 | 317 | 0.391 | 0.382 | 0.440 |
| all | 90-150 | 515 | 0.847 | 0.845 | 0.932 |
| all | >150 | 1460 | 0.916 | 0.914 | 0.980 |
| first | all | 187 | 0.578 | 0.578 | 0.607 |
| first | <90 | 74 | 0.176 | 0.176 | 0.183 |
| first | 90-150 | 24 | 0.583 | 0.583 | 0.700 |
| first | >150 | 89 | 0.910 | 0.910 | 0.931 |
| last | all | 187 | 0.695 | 0.674 | 0.730 |
| last | <90 | 32 | 0.188 | 0.125 | 0.188 |
| last | 90-150 | 32 | 0.375 | 0.375 | 0.462 |
| last | >150 | 123 | 0.911 | 0.894 | 0.933 |

**Boundary error** (1:1 gene–locus pairs; splice = internal CDS exon boundaries covered by one segment; positive = truncated / into intron):

| region | kind | n | abs_median | abs_q75 | abs_q90 | frac_abs_le_30 | frac_abs_le_90 | frac_signed_gt30 | frac_signed_lt_minus30 |
|---|---|---|---|---|---|---|---|---|---|
| all | gene_3prime | 96 | 3.000 | 317.500 | 1298 | 0.594 | 0.646 | 0.229 | 0.177 |
| all | gene_5prime | 96 | 95.000 | 642.750 | 2316 | 0.344 | 0.490 | 0.240 | 0.417 |
| all | gene_both_ends | 96 | 332.000 | 1105 | 3538 | 0.229 | 0.333 |  |  |
| all | splice_acceptor | 1758 | 12.000 | 32.000 | 70.000 | 0.730 | 0.919 | 0.266 | 0.004 |
| all | splice_donor | 1737 | 12.000 | 38.000 | 86.400 | 0.700 | 0.903 | 0.297 | 0.003 |
| pilot | gene_both_ends | 7 | 2863 | 6338 | 26300 | 0.143 | 0.143 |  |  |
| rest | gene_both_ends | 89 | 265.000 | 929.000 | 2859 | 0.236 | 0.348 |  |  |

**Splits and merges** (fault attribution = automatic classification from chain/target coordinates, see splits/merges tables):

| locus_set | region | n_split_genes | split_rate | n_merge_loci_truth | merge_rate_truth | merge_rate_any | split_fault_counts | merge_fault_counts |
|---|---|---|---|---|---|---|---|---|
| all | all | 12 | 0.057 | 71 | 0.374 | 0.098 |  |  |
| clean | all | 10 | 0.050 | 69 | 0.383 | 0.098 | caller_probable:7;ambiguous:3 | annotation_probable(gene_model_split):58;caller_probable(cluster_merge):6;ambiguous:3;ambiguous(gene_proteins_longer_than_target):2 |
| clean | pilot | 0 | 0.000 | 8 | 0.533 | 0.135 |  | annotation_probable(gene_model_split):7;ambiguous(gene_proteins_longer_than_target):1 |
| clean | rest | 10 | 0.055 | 61 | 0.370 | 0.096 | caller_probable:7;ambiguous:3 | annotation_probable(gene_model_split):51;caller_probable(cluster_merge):6;ambiguous:3;ambiguous(gene_proteins_longer_than_target):1 |
| hc_v0 | all | 4 | 0.021 | 66 | 0.395 | 0.192 |  |  |

**Missed truth genes** (no clean locus): 9 — only_flagged_loci: 9

**Precision against gene models** (annotate_loci status; antisense_only = novel with opposite-strand CDS):

| locus_set | region | n_loci | annotated | partially_annotated | antisense_only | novel | frac_annotated | frac_annotated_or_partial | frac_novel_incl_antisense |
|---|---|---|---|---|---|---|---|---|---|
| all | all | 3379 | 2937 | 124 | 56 | 262 | 0.869 | 0.906 | 0.094 |
| clean | all | 3149 | 2898 | 100 | 15 | 136 | 0.920 | 0.952 | 0.048 |
| clean | pilot | 178 | 166 | 7 | 1 | 4 | 0.933 | 0.972 | 0.028 |
| clean | rest | 2971 | 2732 | 93 | 14 | 132 | 0.920 | 0.951 | 0.049 |
| hc_v0 | all | 912 | 861 | 35 | 0 | 16 | 0.944 | 0.983 | 0.018 |
| hc_v1 | all | 896 | 861 | 35 | 0 | 0 | 0.961 | 1.000 | 0.000 |

**Family precision** (annotated clean loci; gene carries a GA Pfam of the locus family): ALL_pfam_defined 169/2684; igsf 46/712; lectin_ctype 3/309; collagen 2/255; fn3 19/227; egf 26/207; cadherin 25/132; ldla 6/114; cub 3/110; tsp1 6/99; integrin 5/95; vwa 2/94

**Locus family vs Pfam on the translated locus** (locus_domains.py; confirmed / not_confirmed among loci of Pfam-defined families):

| scope | locus_set | annotation_status | n_scanned | n_with_any_pfam | confirmed | not_confirmed | no_pfam_signature | frac_confirmed_of_pfam_defined |
|---|---|---|---|---|---|---|---|---|
| all | clean | any | 3149 | 2775 | 177 | 2843 | 129 | 0.059 |
| all | clean | novel | 151 | 51 | 7 | 140 | 4 | 0.048 |

**What the novel clean loci are**:

| region | subset | novel_class | n | frac |
|---|---|---|---|---|
| all | all_clean_novel | TE_derived | 49 | 0.325 |
| all | all_clean_novel | pseudogene_or_fragment | 41 | 0.272 |
| all | all_clean_novel | low_evidence | 29 | 0.192 |
| all | all_clean_novel | antisense_or_misannotated_strand | 15 | 0.099 |
| all | all_clean_novel | unannotated_gene_with_intact_domain | 12 | 0.080 |
| all | all_clean_novel | homology_supported_no_pfam_domain | 5 | 0.033 |
| all | hc_v0 | unannotated_gene_with_intact_domain | 7 | 0.438 |
| all | hc_v0 | TE_derived | 5 | 0.312 |
| all | hc_v0 | homology_supported_no_pfam_domain | 4 | 0.250 |

**Curated OAF loci** (module 10, independent truth):

| group | locus_set | n_curated | found | map_1to1 | map_split | map_merged | map_split_merged | fam_taeniid_onco_antigen | fam_fn3 | fam_other | delta5_abs_median | delta3_abs_median | both_ends_within_30 | exon_first_recovered | exon_last_recovered | exon_<90_recovered |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| all | all | 22 | 18 | 16 | 0 | 1 | 1 | 6 | 12 | 0 | 149.000 | 31.500 | 3 | 6/16 | 8/16 | 0/15 |
| all | clean | 22 | 18 | 16 | 0 | 1 | 1 | 6 | 12 | 0 | 149.000 | 31.500 | 3 | 6/16 | 8/16 | 0/15 |
| all | hc_v0 | 22 | 7 | 5 | 0 | 1 | 1 | 2 | 5 | 0 | 536.000 | 3.000 | 0 | 2/16 | 5/16 | 0/15 |
| complete | all | 6 | 6 | 5 | 0 | 1 | 0 | 1 | 5 | 0 | 442.000 | 9.000 | 0 | 0/6 | 5/6 | 0/7 |
| complete | clean | 6 | 6 | 5 | 0 | 1 | 0 | 1 | 5 | 0 | 442.000 | 9.000 | 0 | 0/6 | 5/6 | 0/7 |
| complete | hc_v0 | 6 | 3 | 2 | 0 | 1 | 0 | 0 | 3 | 0 | 613.500 | 99.000 | 0 | 0/6 | 2/6 | 0/7 |
| partial | all | 16 | 12 | 11 | 0 | 0 | 1 | 5 | 7 | 0 | 30.000 | 48.000 | 3 | 6/10 | 3/10 | 0/8 |
| partial | clean | 16 | 12 | 11 | 0 | 0 | 1 | 5 | 7 | 0 | 30.000 | 48.000 | 3 | 6/10 | 3/10 | 0/8 |
| partial | hc_v0 | 16 | 4 | 3 | 0 | 0 | 1 | 2 | 2 | 0 | 241.000 | 3.000 | 0 | 2/10 | 3/10 | 0/8 |
| cDNA_supported | all | 1 | 1 | 1 | 0 | 0 | 0 | 1 | 0 | 0 | 280.000 | 6.000 | 0 | 0/1 | 1/1 | 0/1 |
| cDNA_supported | clean | 1 | 1 | 1 | 0 | 0 | 0 | 1 | 0 | 0 | 280.000 | 6.000 | 0 | 0/1 | 1/1 | 0/1 |
| cDNA_supported | hc_v0 | 1 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 |  |  | 0 | 0/1 | 0/1 | 0/1 |

**miniprot agreement** (best target, ±30 kb window; definitions in benchmark_miniprot.py):

| comparison | stratum | region | n | n_aligned | frac_same_place | frac_RO_ge_0_8 | frac_RO_ge_0_5 | median_mp_exons_hit | frac_both_ends_within_30 | frac_both_ends_within_90 | frac_mp_extends_5p_gt30 | frac_mp_extra_first_exon | frac_mp_extra_last_exon |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| gene_vs_miniprot | all | all | 200 | 188 | 0.930 | 0.370 | 0.595 | 0.800 | 0.177 | 0.220 | 0.495 | 0.462 | 0.382 |
| locus_on_gene_vs_miniprot | all | all | 192 | 188 | 0.969 | 0.797 | 0.922 | 1.000 | 0.414 | 0.570 | 0.107 | 0.118 | 0.097 |
| locus_vs_gene_model | all | all | 192 | 192 | 1.000 | 0.401 | 0.604 | 0.911 | 0.115 | 0.167 | 0.167 | 0.359 | 0.245 |
| locus_vs_miniprot | all | all | 300 | 189 | 0.587 | 0.387 | 0.477 | 0.809 | 0.318 | 0.426 | 0.341 | 0.278 | 0.301 |

## Rule `bits`

**Gene-level recall** (truth = Pfam-GA genes of Pfam-defined families; adhesome = canonical master table, R1-31):

| truth_set | locus_set | region | n_genes | recall_any | recall_strict | recall_lenient | cds_cov_median_found | n_split |
|---|---|---|---|---|---|---|---|---|
| pfam_ga | all | all | 210 | 1.000 | 0.886 | 0.967 | 0.979 | 12 |
| pfam_ga | clean | all | 210 | 0.957 | 0.843 | 0.924 | 0.980 | 11 |
| pfam_ga | clean | pilot | 19 | 0.947 | 0.737 | 0.842 | 0.982 | 0 |
| pfam_ga | clean | rest | 191 | 0.958 | 0.853 | 0.932 | 0.978 | 11 |
| pfam_ga | hc_v0 | all | 210 | 0.914 | 0.809 | 0.881 | 0.980 | 4 |
| pfam_ga | hc_v1 | all | 210 | 0.914 | 0.809 | 0.881 | 0.980 | 4 |
| adhesome_permissive | all | all | 288 | 0.979 | 0.854 | 0.913 | 0.965 | 14 |
| adhesome_permissive | clean | all | 288 | 0.948 | 0.823 | 0.882 | 0.965 | 13 |
| adhesome_permissive | hc_v0 | all | 288 | 0.854 | 0.753 | 0.809 | 0.969 | 5 |
| adhesome_permissive | hc_v1 | all | 288 | 0.854 | 0.753 | 0.809 | 0.969 | 5 |
| adhesome_strict | all | all | 136 | 0.978 | 0.868 | 0.934 | 0.983 | 4 |
| adhesome_strict | clean | all | 136 | 0.912 | 0.801 | 0.868 | 0.983 | 3 |
| adhesome_strict | hc_v0 | all | 136 | 0.860 | 0.772 | 0.831 | 0.983 | 1 |
| adhesome_strict | hc_v1 | all | 136 | 0.860 | 0.772 | 0.831 | 0.983 | 1 |

Per family (pfam_ga, clean loci, all contigs): adhesion_gpcr 3/3 (strict 3); cadherin 43/43 (strict 36); claudin 2/2 (strict 2); collagen 2/11 (strict 2); cub 3/3 (strict 3); egf 34/34 (strict 31); fn3 39/39 (strict 31); galectin 1/1 (strict 1); igsf 56/56 (strict 52); integrin 5/5 (strict 5); laminin 5/5 (strict 5); ldla 10/10 (strict 10); lectin_ctype 3/3 (strict 3); protocadherin 11/11 (strict 11); tsp1 7/7 (strict 7); vinculin_talin 5/5 (strict 3); vwa 2/2 (strict 2)

**Exon-level recall** (clean loci; any = >= 1 nt covered; `_found_genes` = among exons of genes found):

| position | len_class | n_exons | recall_any | recall_half | recall_any_found_genes |
|---|---|---|---|---|---|
| all | all | 2292 | 0.826 | 0.822 | 0.895 |
| all | <90 | 317 | 0.372 | 0.360 | 0.418 |
| all | 90-150 | 515 | 0.847 | 0.845 | 0.932 |
| all | >150 | 1460 | 0.916 | 0.914 | 0.980 |
| first | all | 187 | 0.572 | 0.572 | 0.601 |
| first | <90 | 74 | 0.162 | 0.162 | 0.169 |
| first | 90-150 | 24 | 0.583 | 0.583 | 0.700 |
| first | >150 | 89 | 0.910 | 0.910 | 0.931 |
| last | all | 187 | 0.695 | 0.674 | 0.730 |
| last | <90 | 32 | 0.188 | 0.125 | 0.188 |
| last | 90-150 | 32 | 0.375 | 0.375 | 0.462 |
| last | >150 | 123 | 0.911 | 0.894 | 0.933 |

**Boundary error** (1:1 gene–locus pairs; splice = internal CDS exon boundaries covered by one segment; positive = truncated / into intron):

| region | kind | n | abs_median | abs_q75 | abs_q90 | frac_abs_le_30 | frac_abs_le_90 | frac_signed_gt30 | frac_signed_lt_minus30 |
|---|---|---|---|---|---|---|---|---|---|
| all | gene_3prime | 96 | 3.000 | 317.500 | 1298 | 0.604 | 0.656 | 0.229 | 0.167 |
| all | gene_5prime | 96 | 95.000 | 642.750 | 2316 | 0.344 | 0.490 | 0.240 | 0.417 |
| all | gene_both_ends | 96 | 332.000 | 1105 | 3538 | 0.229 | 0.333 |  |  |
| all | splice_acceptor | 1754 | 11.000 | 31.000 | 71.700 | 0.735 | 0.916 | 0.261 | 0.005 |
| all | splice_donor | 1732 | 12.000 | 36.000 | 86.000 | 0.704 | 0.903 | 0.292 | 0.004 |
| pilot | gene_both_ends | 7 | 2863 | 6338 | 26300 | 0.143 | 0.143 |  |  |
| rest | gene_both_ends | 89 | 204.000 | 929.000 | 2859 | 0.236 | 0.348 |  |  |

**Splits and merges** (fault attribution = automatic classification from chain/target coordinates, see splits/merges tables):

| locus_set | region | n_split_genes | split_rate | n_merge_loci_truth | merge_rate_truth | merge_rate_any | split_fault_counts | merge_fault_counts |
|---|---|---|---|---|---|---|---|---|
| all | all | 12 | 0.057 | 71 | 0.374 | 0.096 |  |  |
| clean | all | 11 | 0.055 | 69 | 0.381 | 0.096 | caller_probable:7;ambiguous:3;caller_known_limitation_or_annotation:1 | annotation_probable(gene_model_split):59;caller_probable(cluster_merge):6;ambiguous:3;ambiguous(gene_proteins_longer_than_target):1 |
| clean | pilot | 0 | 0.000 | 8 | 0.533 | 0.134 |  | annotation_probable(gene_model_split):7;ambiguous(gene_proteins_longer_than_target):1 |
| clean | rest | 11 | 0.060 | 61 | 0.367 | 0.094 | caller_probable:7;ambiguous:3;caller_known_limitation_or_annotation:1 | annotation_probable(gene_model_split):52;caller_probable(cluster_merge):6;ambiguous:3 |
| hc_v1 | all | 4 | 0.021 | 66 | 0.398 | 0.196 |  |  |

**Missed truth genes** (no clean locus): 9 — only_flagged_loci: 9

**Precision against gene models** (annotate_loci status; antisense_only = novel with opposite-strand CDS):

| locus_set | region | n_loci | annotated | partially_annotated | antisense_only | novel | frac_annotated | frac_annotated_or_partial | frac_novel_incl_antisense |
|---|---|---|---|---|---|---|---|---|---|
| all | all | 3370 | 2950 | 114 | 54 | 252 | 0.875 | 0.909 | 0.091 |
| clean | all | 3165 | 2914 | 100 | 14 | 137 | 0.921 | 0.952 | 0.048 |
| clean | pilot | 180 | 168 | 7 | 1 | 4 | 0.933 | 0.972 | 0.028 |
| clean | rest | 2985 | 2746 | 93 | 13 | 133 | 0.920 | 0.951 | 0.049 |
| hc_v0 | all | 894 | 846 | 31 | 0 | 17 | 0.946 | 0.981 | 0.019 |
| hc_v1 | all | 894 | 846 | 31 | 0 | 17 | 0.946 | 0.981 | 0.019 |

**Family precision** (annotated clean loci; gene carries a GA Pfam of the locus family): ALL_pfam_defined 169/2698; igsf 46/706; lectin_ctype 3/309; collagen 2/249; fn3 19/235; egf 26/214; cadherin 25/139; cub 3/113; ldla 6/112; tsp1 6/105; integrin 5/93; vwa 2/90

**Locus family vs Pfam on the translated locus** (locus_domains.py; confirmed / not_confirmed among loci of Pfam-defined families):

| scope | locus_set | annotation_status | n_scanned | n_with_any_pfam | confirmed | not_confirmed | no_pfam_signature | frac_confirmed_of_pfam_defined |
|---|---|---|---|---|---|---|---|---|
| all | clean | any | 3165 | 2785 | 178 | 2857 | 130 | 0.059 |
| all | clean | novel | 151 | 52 | 7 | 140 | 4 | 0.048 |
| all | hc_v1 | any | 894 | 781 | 160 | 693 | 41 | 0.188 |
| all | hc_v1 | novel | 17 | 7 | 2 | 14 | 1 | 0.125 |

**What the novel clean loci are**:

| region | subset | novel_class | n | frac |
|---|---|---|---|---|
| all | all_clean_novel | TE_derived | 49 | 0.325 |
| all | all_clean_novel | pseudogene_or_fragment | 40 | 0.265 |
| all | all_clean_novel | low_evidence | 31 | 0.205 |
| all | all_clean_novel | antisense_or_misannotated_strand | 14 | 0.093 |
| all | all_clean_novel | unannotated_gene_with_intact_domain | 13 | 0.086 |
| all | all_clean_novel | homology_supported_no_pfam_domain | 4 | 0.026 |
| all | hc_v1 | unannotated_gene_with_intact_domain | 7 | 0.412 |
| all | hc_v1 | TE_derived | 5 | 0.294 |
| all | hc_v1 | homology_supported_no_pfam_domain | 4 | 0.235 |
| all | hc_v1 | pseudogene_or_fragment | 1 | 0.059 |

**Curated OAF loci** (module 10, independent truth):

| group | locus_set | n_curated | found | map_1to1 | map_split | map_merged | map_split_merged | fam_taeniid_onco_antigen | fam_fn3 | fam_other | delta5_abs_median | delta3_abs_median | both_ends_within_30 | exon_first_recovered | exon_last_recovered | exon_<90_recovered |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| all | all | 22 | 17 | 15 | 0 | 1 | 1 | 5 | 12 | 0 | 241.000 | 48.000 | 3 | 5/16 | 7/16 | 0/15 |
| all | clean | 22 | 17 | 15 | 0 | 1 | 1 | 5 | 12 | 0 | 241.000 | 48.000 | 3 | 5/16 | 7/16 | 0/15 |
| all | hc_v1 | 22 | 8 | 6 | 0 | 1 | 1 | 2 | 6 | 0 | 388.500 | 99.000 | 0 | 3/16 | 5/16 | 0/15 |
| complete | all | 6 | 6 | 5 | 0 | 1 | 0 | 1 | 5 | 0 | 433.000 | 168.000 | 0 | 0/6 | 4/6 | 0/7 |
| complete | clean | 6 | 6 | 5 | 0 | 1 | 0 | 1 | 5 | 0 | 433.000 | 168.000 | 0 | 0/6 | 4/6 | 0/7 |
| complete | hc_v1 | 6 | 3 | 2 | 0 | 1 | 0 | 0 | 3 | 0 | 613.500 | 99.000 | 0 | 0/6 | 2/6 | 0/7 |
| partial | all | 16 | 11 | 10 | 0 | 0 | 1 | 4 | 7 | 0 | 36.000 | 31.500 | 3 | 5/10 | 3/10 | 0/8 |
| partial | clean | 16 | 11 | 10 | 0 | 0 | 1 | 4 | 7 | 0 | 36.000 | 31.500 | 3 | 5/10 | 3/10 | 0/8 |
| partial | hc_v1 | 16 | 5 | 4 | 0 | 0 | 1 | 2 | 3 | 0 | 149.000 | 128.000 | 0 | 3/10 | 3/10 | 0/8 |
| cDNA_supported | all | 1 | 1 | 1 | 0 | 0 | 0 | 1 | 0 | 0 | 280.000 | 312.000 | 0 | 0/1 | 0/1 | 0/1 |
| cDNA_supported | clean | 1 | 1 | 1 | 0 | 0 | 0 | 1 | 0 | 0 | 280.000 | 312.000 | 0 | 0/1 | 0/1 | 0/1 |
| cDNA_supported | hc_v1 | 1 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 |  |  | 0 | 0/1 | 0/1 | 0/1 |

**miniprot agreement** (best target, ±30 kb window; definitions in benchmark_miniprot.py):

| comparison | stratum | region | n | n_aligned | frac_same_place | frac_RO_ge_0_8 | frac_RO_ge_0_5 | median_mp_exons_hit | frac_both_ends_within_30 | frac_both_ends_within_90 | frac_mp_extends_5p_gt30 | frac_mp_extra_first_exon | frac_mp_extra_last_exon |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| gene_vs_miniprot | all | all | 200 | 188 | 0.930 | 0.375 | 0.600 | 0.810 | 0.183 | 0.226 | 0.495 | 0.457 | 0.376 |
| locus_on_gene_vs_miniprot | all | all | 192 | 188 | 0.969 | 0.802 | 0.922 | 1.000 | 0.409 | 0.559 | 0.118 | 0.129 | 0.097 |
| locus_vs_gene_model | all | all | 192 | 192 | 1.000 | 0.401 | 0.609 | 0.909 | 0.115 | 0.167 | 0.172 | 0.365 | 0.250 |
| locus_vs_miniprot | all | all | 300 | 183 | 0.573 | 0.343 | 0.463 | 0.700 | 0.291 | 0.395 | 0.401 | 0.366 | 0.337 |
| locus_vs_miniprot | hc_v1=True | all | 88 | 79 | 0.852 | 0.670 | 0.784 | 0.875 | 0.387 | 0.520 | 0.293 | 0.280 | 0.200 |
| locus_vs_miniprot | hc_v1=False | all | 212 | 104 | 0.458 | 0.207 | 0.330 | 0.600 | 0.216 | 0.299 | 0.484 | 0.433 | 0.443 |

## Anchor sweep (recall / precision vs anchor threshold; all contigs)

| setting | locus_set | n_loci | recall_any | recall_strict | frac_annotated_or_partial | n_novel | n_antisense_only | family_precision_strict | n_split_genes | n_merge_loci_any_gene |
|---|---|---|---|---|---|---|---|---|---|---|
| anchor_bits_40 | clean | 5087 | 0.957 | 0.848 | 0.882 | 537 | 65 | 0.044 | 12 | 322 |
| anchor_bits_45 | clean | 4558 | 0.957 | 0.848 | 0.922 | 323 | 33 | 0.046 | 12 | 309 |
| anchor_bits_50 | clean | 4049 | 0.957 | 0.843 | 0.937 | 234 | 21 | 0.051 | 12 | 302 |
| anchor_bits_55 | clean | 3674 | 0.957 | 0.843 | 0.944 | 185 | 21 | 0.055 | 11 | 298 |
| anchor_bits_60 | clean | 3340 | 0.957 | 0.843 | 0.949 | 153 | 17 | 0.060 | 10 | 288 |
| anchor_bits_65 | clean | 3029 | 0.957 | 0.843 | 0.952 | 134 | 13 | 0.065 | 9 | 284 |
| anchor_bits_70 | clean | 2779 | 0.957 | 0.843 | 0.955 | 105 | 21 | 0.071 | 9 | 273 |
| anchor_bits_75 | clean | 2522 | 0.957 | 0.848 | 0.962 | 80 | 17 | 0.077 | 8 | 263 |
| anchor_bits_80 | clean | 2319 | 0.957 | 0.848 | 0.964 | 68 | 16 | 0.084 | 8 | 259 |
| anchor_bits_85 | clean | 2145 | 0.957 | 0.848 | 0.965 | 60 | 15 | 0.089 | 6 | 250 |
| anchor_bits_90 | clean | 1958 | 0.948 | 0.843 | 0.969 | 48 | 13 | 0.096 | 6 | 238 |
| anchor_bits_95 | clean | 1804 | 0.948 | 0.843 | 0.966 | 50 | 12 | 0.105 | 6 | 230 |
| anchor_bits_100 | clean | 1682 | 0.948 | 0.843 | 0.967 | 47 | 8 | 0.112 | 6 | 221 |
| anchor_bits_105 | clean | 1544 | 0.948 | 0.843 | 0.969 | 42 | 6 | 0.123 | 7 | 216 |
| anchor_bits_110 | clean | 1418 | 0.948 | 0.843 | 0.972 | 35 | 5 | 0.132 | 6 | 200 |
| anchor_evalue_1e-10 | clean | 3149 | 0.957 | 0.843 | 0.952 | 136 | 15 | 0.063 | 10 | 290 |

## Definitions and limitations
* Truth genes: WBPS19 protein-coding genes (longest-CDS transcript) whose protein has a GA-threshold Pfam domain of a
  `b_route == yes` family of `config/adhesion_families.tsv`. Found = >= 1 nt of locus aligned segments inside the CDS on
  the same strand. Strict family = locus `family` in the gene's family set; lenient = LENIENT map in
  `benchmark_gene_models.py` (validate_loci HEADLINE sets + cadherin/protocadherin, igsf/cam_named/icam/fn3, laminin/egf).
* The gene models are themselves imperfect (module 10 found 9/15 assessable OAF models with wrong exon boundaries);
  "merges" with `annotation_probable` fault (one library protein aligns collinearly across two WBPS genes, whose
  proteins together are no longer than 1.3x the target) are most likely fragmented gene models, not caller errors;
  that attribution is automatic and was not checked by hand for every case.
* Recall against Pfam-defined genes is circular to a degree: the library was assembled from proteins carrying these
  domains, so genes with these domains are the easiest case. Lineage-specific genes without a Pfam signature (e.g. the
  OAF) are covered only by the curated set.
* Boundary errors are measured on locus footprints (union of HSP segments); MMseqs2 does not search ORFs < 30 codons,
  so short first/last exons are expected to be missed (exon table, `first` rows).
* Pilot = the 15 contigs on which `repeat_like` and the high-confidence thresholds were tuned; every table has pilot / rest rows.
