# Locus-caller benchmark on the real genome: `tsol_wbps` (FULL GENOME — final numbers)

* **evalue** rule: loci `data/search_validation/rerun_tsol_wbps/loci_evalue/validation/tsol_wbps_loci_final.tsv` (5912 loci in scope); 12356 protein-coding genes, 249 Pfam-GA truth genes; HSP tables: `data/search_validation/rerun_tsol_wbps/input/tsol_wbps_c50.hits.tsv.gz,data/search_validation/rerun_tsol_wbps/input/tsol_wbps_self.hits.tsv.gz`; covered contigs: all; locus_domains.py on 787 loci (novel+sample; 287 clean novel), one thread, 69s; 200-locus pilot 45s.
* **bits** rule: loci `data/search_validation/rerun_tsol_wbps/loci_bits/validation/tsol_wbps_loci_final.tsv` (5715 loci in scope); 12356 protein-coding genes, 249 Pfam-GA truth genes; HSP tables: `data/search_validation/rerun_tsol_wbps/input/tsol_wbps_c50.hits.tsv.gz,data/search_validation/rerun_tsol_wbps/input/tsol_wbps_self.hits.tsv.gz`; covered contigs: all; locus_domains.py on 775 loci (novel+sample; 275 clean novel), one thread, 64s; 200-locus pilot 35s.

## Synthetic set said X — real genome says Y

| metric | synthetic | real |
|---|---|---|
| gene recall, any family, clean loci [evalue] | 28/28 = 100 % | 240/249 = 96.4% |
| gene recall, right family strict / lenient, clean [evalue] | 28/28 family correct | 85.5% / 93.6% |
| gene recall, any family, hc_v0 loci [evalue] | — | 246/249 = 98.8% |
| precision: clean loci on annotated or partially annotated genes [evalue] | 29/29 = 100 % | 3492/3779 = 92.4% |
| family precision: annotated clean loci of Pfam-defined families whose gene has that Pfam [evalue] | (not measured) | 196/3108 = 6.3% |
| merge: clean loci on truth genes overlapping CDS of >= 2 genes [evalue] | 0 | 73/213 = 34.3% |
| split: truth genes covered by >= 2 clean loci [evalue] | 1/28 | 6/240 = 2.5% |
| both gene ends within 30 nt (1:1 pairs, clean) [evalue] | 23/27 = 85 % | 35.3% of 133 (median max-end error 96 nt) |
| gene recall, any family, clean loci [bits] | 28/28 = 100 % | 240/249 = 96.4% |
| gene recall, right family strict / lenient, clean [bits] | 28/28 family correct | 85.5% / 93.6% |
| gene recall, any family, hc_v1 loci [bits] | — | 246/249 = 98.8% |
| precision: clean loci on annotated or partially annotated genes [bits] | 29/29 = 100 % | 3496/3771 = 92.7% |
| family precision: annotated clean loci of Pfam-defined families whose gene has that Pfam [bits] | (not measured) | 196/3117 = 6.3% |
| merge: clean loci on truth genes overlapping CDS of >= 2 genes [bits] | 0 | 73/213 = 34.3% |
| split: truth genes covered by >= 2 clean loci [bits] | 1/28 | 6/240 = 2.5% |
| both gene ends within 30 nt (1:1 pairs, clean) [bits] | 23/27 = 85 % | 34.6% of 133 (median max-end error 99 nt) |

**Pilot (15 tuning contigs) vs rest** — clean loci:

| rule | region | truth_genes | recall_any | recall_strict | exon_lt90_recall | split_rate | merge_rate_truth | clean_loci | frac_annot_or_partial | both_ends_le30 | n_1to1 |
|---|---|---|---|---|---|---|---|---|---|---|---|
| evalue | pilot | 21 | 0.952 | 0.762 | 0.719 | 0.000 | 0.471 | 181 | 0.972 | 0.222 | 9 |
| evalue | rest | 228 | 0.965 | 0.864 | 0.551 | 0.027 | 0.332 | 3598 | 0.922 | 0.363 | 124 |
| evalue | all | 249 | 0.964 | 0.855 | 0.567 | 0.025 | 0.343 | 3779 | 0.924 | 0.353 | 133 |
| bits | pilot | 21 | 0.952 | 0.762 | 0.656 | 0.000 | 0.471 | 183 | 0.973 | 0.222 | 9 |
| bits | rest | 228 | 0.965 | 0.864 | 0.455 | 0.027 | 0.332 | 3588 | 0.925 | 0.355 | 124 |
| bits | all | 249 | 0.964 | 0.855 | 0.474 | 0.025 | 0.343 | 3771 | 0.927 | 0.346 | 133 |

## Rule `evalue`

**Gene-level recall** (truth = Pfam-GA genes of Pfam-defined families; adhesome = canonical master table, R1-31):

| truth_set | locus_set | region | n_genes | recall_any | recall_strict | recall_lenient | cds_cov_median_found | n_split |
|---|---|---|---|---|---|---|---|---|
| pfam_ga | all | all | 249 | 1.000 | 0.892 | 0.972 | 0.995 | 8 |
| pfam_ga | clean | all | 249 | 0.964 | 0.855 | 0.936 | 0.995 | 6 |
| pfam_ga | clean | pilot | 21 | 0.952 | 0.762 | 0.857 | 0.993 | 0 |
| pfam_ga | clean | rest | 228 | 0.965 | 0.864 | 0.943 | 0.996 | 6 |
| pfam_ga | hc_v0 | all | 249 | 0.988 | 0.883 | 0.960 | 0.995 | 6 |
| pfam_ga | hc_v1 | all | 249 | 0.988 | 0.883 | 0.960 | 0.995 | 6 |
| adhesome_permissive | all | all | 356 | 0.966 | 0.843 | 0.896 | 0.994 | 11 |
| adhesome_permissive | clean | all | 356 | 0.935 | 0.812 | 0.865 | 0.994 | 8 |
| adhesome_permissive | hc_v0 | all | 356 | 0.896 | 0.798 | 0.851 | 0.994 | 8 |
| adhesome_permissive | hc_v1 | all | 356 | 0.896 | 0.798 | 0.851 | 0.994 | 8 |
| adhesome_strict | all | all | 163 | 0.957 | 0.841 | 0.896 | 0.996 | 4 |
| adhesome_strict | clean | all | 163 | 0.890 | 0.773 | 0.828 | 0.996 | 3 |
| adhesome_strict | hc_v0 | all | 163 | 0.896 | 0.804 | 0.859 | 0.997 | 3 |
| adhesome_strict | hc_v1 | all | 163 | 0.896 | 0.804 | 0.859 | 0.997 | 3 |

Per family (pfam_ga, clean loci, all contigs): adhesion_gpcr 3/3 (strict 3); cadherin 46/46 (strict 39); claudin 2/2 (strict 2); collagen 2/11 (strict 2); cub 5/5 (strict 5); egf 34/34 (strict 31); fn3 64/64 (strict 53); galectin 1/1 (strict 1); igsf 65/65 (strict 61); integrin 5/5 (strict 5); laminin 5/5 (strict 5); ldla 12/12 (strict 12); lectin_ctype 3/3 (strict 3); protocadherin 11/11 (strict 11); tsp1 8/8 (strict 8); vinculin_talin 5/5 (strict 3); vwa 2/2 (strict 2)

**Exon-level recall** (clean loci; any = >= 1 nt covered; `_found_genes` = among exons of genes found):

| position | len_class | n_exons | recall_any | recall_half | recall_any_found_genes |
|---|---|---|---|---|---|
| all | all | 2438 | 0.880 | 0.878 | 0.949 |
| all | <90 | 344 | 0.567 | 0.567 | 0.631 |
| all | 90-150 | 534 | 0.908 | 0.904 | 0.996 |
| all | >150 | 1560 | 0.939 | 0.938 | 1.000 |
| first | all | 218 | 0.766 | 0.761 | 0.799 |
| first | <90 | 87 | 0.483 | 0.483 | 0.500 |
| first | 90-150 | 27 | 0.852 | 0.815 | 1.000 |
| first | >150 | 104 | 0.981 | 0.981 | 1.000 |
| last | all | 218 | 0.830 | 0.821 | 0.866 |
| last | <90 | 43 | 0.349 | 0.349 | 0.349 |
| last | 90-150 | 38 | 0.842 | 0.842 | 1.000 |
| last | >150 | 137 | 0.978 | 0.964 | 1.000 |

**Boundary error** (1:1 gene–locus pairs; splice = internal CDS exon boundaries covered by one segment; positive = truncated / into intron):

| region | kind | n | abs_median | abs_q75 | abs_q90 | frac_abs_le_30 | frac_abs_le_90 | frac_signed_gt30 | frac_signed_lt_minus30 |
|---|---|---|---|---|---|---|---|---|---|
| all | gene_3prime | 133 | 3.000 | 76.000 | 570.800 | 0.722 | 0.752 | 0.120 | 0.158 |
| all | gene_5prime | 133 | 45.000 | 306.000 | 1771 | 0.459 | 0.624 | 0.143 | 0.399 |
| all | gene_both_ends | 133 | 96.000 | 613.000 | 2803 | 0.353 | 0.489 |  |  |
| all | splice_acceptor | 1941 | 11.000 | 32.000 | 71.000 | 0.734 | 0.919 | 0.266 | 0.001 |
| all | splice_donor | 1927 | 12.000 | 38.000 | 87.000 | 0.699 | 0.901 | 0.300 | 0.001 |
| pilot | gene_both_ends | 9 | 1883 | 3682 | 17646 | 0.222 | 0.222 |  |  |
| rest | gene_both_ends | 124 | 81.000 | 541.500 | 1751 | 0.363 | 0.508 |  |  |

**Splits and merges** (fault attribution = automatic classification from chain/target coordinates, see splits/merges tables):

| locus_set | region | n_split_genes | split_rate | n_merge_loci_truth | merge_rate_truth | merge_rate_any | split_fault_counts | merge_fault_counts |
|---|---|---|---|---|---|---|---|---|
| all | all | 8 | 0.032 | 75 | 0.336 | 0.097 |  |  |
| clean | all | 6 | 0.025 | 73 | 0.343 | 0.098 | caller_probable:4;ambiguous:2 | annotation_probable(gene_model_split):57;caller_probable(cluster_merge):11;ambiguous:4;ambiguous(gene_proteins_longer_than_target):1 |
| clean | pilot | 0 | 0.000 | 8 | 0.471 | 0.133 |  | annotation_probable(gene_model_split):7;ambiguous(gene_proteins_longer_than_target):1 |
| clean | rest | 6 | 0.027 | 65 | 0.332 | 0.096 | caller_probable:4;ambiguous:2 | annotation_probable(gene_model_split):50;caller_probable(cluster_merge):11;ambiguous:4 |
| hc_v0 | all | 6 | 0.024 | 74 | 0.339 | 0.170 |  |  |

**Missed truth genes** (no clean locus): 9 — only_flagged_loci: 9

**Precision against gene models** (annotate_loci status; antisense_only = novel with opposite-strand CDS):

| locus_set | region | n_loci | annotated | partially_annotated | antisense_only | novel | frac_annotated | frac_annotated_or_partial | frac_novel_incl_antisense |
|---|---|---|---|---|---|---|---|---|---|
| all | all | 5912 | 3523 | 241 | 114 | 2034 | 0.596 | 0.637 | 0.363 |
| clean | all | 3779 | 3358 | 134 | 18 | 269 | 0.889 | 0.924 | 0.076 |
| clean | pilot | 181 | 169 | 7 | 1 | 4 | 0.934 | 0.972 | 0.028 |
| clean | rest | 3598 | 3189 | 127 | 17 | 265 | 0.886 | 0.922 | 0.078 |
| hc_v0 | all | 1467 | 1359 | 58 | 0 | 50 | 0.926 | 0.966 | 0.034 |
| hc_v1 | all | 1417 | 1359 | 58 | 0 | 0 | 0.959 | 1.000 | 0.000 |

**Family precision** (annotated clean loci; gene carries a GA Pfam of the locus family): ALL_pfam_defined 196/3108; igsf 51/840; lectin_ctype 3/352; collagen 2/293; fn3 37/285; egf 25/230; cadherin 27/143; cub 4/134; ldla 7/122; tsp1 7/112; integrin 5/108; vwa 2/104

**Locus family vs Pfam on the translated locus** (locus_domains.py; confirmed / not_confirmed among loci of Pfam-defined families):

| scope | locus_set | annotation_status | n_scanned | n_with_any_pfam | confirmed | not_confirmed | no_pfam_signature | frac_confirmed_of_pfam_defined |
|---|---|---|---|---|---|---|---|---|
| novel+sample | clean | any | 600 | 387 | 36 | 534 | 30 | 0.063 |
| novel+sample | clean | novel | 287 | 102 | 21 | 255 | 11 | 0.076 |
| novel+sample | hc_v0 | any | 172 | 138 | 28 | 133 | 11 | 0.174 |
| novel+sample | hc_v0 | novel | 50 | 25 | 12 | 35 | 3 | 0.255 |

**What the novel clean loci are**:

| region | subset | novel_class | n | frac |
|---|---|---|---|---|
| all | all_clean_novel | TE_derived | 109 | 0.380 |
| all | all_clean_novel | pseudogene_or_fragment | 100 | 0.348 |
| all | all_clean_novel | low_evidence | 33 | 0.115 |
| all | all_clean_novel | unannotated_gene_with_intact_domain | 21 | 0.073 |
| all | all_clean_novel | antisense_or_misannotated_strand | 18 | 0.063 |
| all | all_clean_novel | homology_supported_no_pfam_domain | 6 | 0.021 |
| all | hc_v0 | pseudogene_or_fragment | 16 | 0.320 |
| all | hc_v0 | TE_derived | 15 | 0.300 |
| all | hc_v0 | unannotated_gene_with_intact_domain | 13 | 0.260 |
| all | hc_v0 | homology_supported_no_pfam_domain | 4 | 0.080 |
| all | hc_v0 | low_evidence | 2 | 0.040 |

**Curated OAF loci** (module 10, independent truth):

| group | locus_set | n_curated | found | map_1to1 | map_split | map_merged | map_split_merged | fam_taeniid_onco_antigen | fam_fn3 | fam_other | delta5_abs_median | delta3_abs_median | both_ends_within_30 | exon_first_recovered | exon_last_recovered | exon_<90_recovered |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| all | all | 71 | 50 | 47 | 1 | 1 | 1 | 12 | 38 | 0 | 30.000 | 57.000 | 15 | 18/39 | 16/39 | 8/30 |
| all | clean | 71 | 42 | 39 | 1 | 1 | 1 | 12 | 30 | 0 | 30.000 | 75.000 | 11 | 18/39 | 16/39 | 8/30 |
| all | hc_v0 | 71 | 26 | 23 | 1 | 1 | 1 | 10 | 16 | 0 | 15.000 | 48.000 | 7 | 14/39 | 13/39 | 8/30 |
| complete | all | 15 | 12 | 10 | 1 | 1 | 0 | 4 | 8 | 0 | 149.000 | 88.500 | 2 | 5/14 | 7/14 | 5/17 |
| complete | clean | 15 | 12 | 10 | 1 | 1 | 0 | 4 | 8 | 0 | 149.000 | 88.500 | 2 | 5/14 | 7/14 | 5/17 |
| complete | hc_v0 | 15 | 9 | 7 | 1 | 1 | 0 | 4 | 5 | 0 | 15.000 | 195.000 | 1 | 5/14 | 5/14 | 5/17 |
| partial | all | 56 | 38 | 37 | 0 | 0 | 1 | 8 | 30 | 0 | 30.000 | 57.000 | 13 | 13/25 | 9/25 | 3/13 |
| partial | clean | 56 | 30 | 29 | 0 | 0 | 1 | 8 | 22 | 0 | 30.000 | 75.000 | 9 | 13/25 | 9/25 | 3/13 |
| partial | hc_v0 | 56 | 17 | 16 | 0 | 0 | 1 | 6 | 11 | 0 | 15.000 | 39.000 | 6 | 9/25 | 8/25 | 3/13 |
| cDNA_supported | all | 3 | 3 | 2 | 1 | 0 | 0 | 3 | 0 | 0 | 0.000 | 720.000 | 0 | 3/3 | 1/3 | 3/5 |
| cDNA_supported | clean | 3 | 3 | 2 | 1 | 0 | 0 | 3 | 0 | 0 | 0.000 | 720.000 | 0 | 3/3 | 1/3 | 3/5 |
| cDNA_supported | hc_v0 | 3 | 3 | 2 | 1 | 0 | 0 | 3 | 0 | 0 | 0.000 | 720.000 | 0 | 3/3 | 1/3 | 3/5 |

**miniprot agreement** (best target, ±30 kb window; definitions in benchmark_miniprot.py):

| comparison | stratum | region | n | n_aligned | frac_same_place | frac_RO_ge_0_8 | frac_RO_ge_0_5 | median_mp_exons_hit | frac_both_ends_within_30 | frac_both_ends_within_90 | frac_mp_extends_5p_gt30 | frac_mp_extra_first_exon | frac_mp_extra_last_exon |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| gene_vs_miniprot | all | all | 200 | 189 | 0.930 | 0.515 | 0.645 | 0.967 | 0.425 | 0.446 | 0.382 | 0.360 | 0.274 |
| locus_on_gene_vs_miniprot | all | all | 193 | 189 | 0.974 | 0.824 | 0.917 | 1.000 | 0.388 | 0.527 | 0.085 | 0.090 | 0.090 |
| locus_vs_gene_model | all | all | 193 | 193 | 1.000 | 0.461 | 0.642 | 1.000 | 0.212 | 0.269 | 0.098 | 0.181 | 0.109 |
| locus_vs_miniprot | all | all | 300 | 168 | 0.517 | 0.353 | 0.447 | 0.800 | 0.387 | 0.477 | 0.258 | 0.245 | 0.290 |

## Rule `bits`

**Gene-level recall** (truth = Pfam-GA genes of Pfam-defined families; adhesome = canonical master table, R1-31):

| truth_set | locus_set | region | n_genes | recall_any | recall_strict | recall_lenient | cds_cov_median_found | n_split |
|---|---|---|---|---|---|---|---|---|
| pfam_ga | all | all | 249 | 1.000 | 0.892 | 0.972 | 0.994 | 8 |
| pfam_ga | clean | all | 249 | 0.964 | 0.855 | 0.936 | 0.994 | 6 |
| pfam_ga | clean | pilot | 21 | 0.952 | 0.762 | 0.857 | 0.990 | 0 |
| pfam_ga | clean | rest | 228 | 0.965 | 0.864 | 0.943 | 0.994 | 6 |
| pfam_ga | hc_v0 | all | 249 | 0.988 | 0.883 | 0.960 | 0.994 | 6 |
| pfam_ga | hc_v1 | all | 249 | 0.988 | 0.883 | 0.960 | 0.994 | 6 |
| adhesome_permissive | all | all | 356 | 0.966 | 0.843 | 0.896 | 0.989 | 12 |
| adhesome_permissive | clean | all | 356 | 0.933 | 0.809 | 0.862 | 0.989 | 9 |
| adhesome_permissive | hc_v0 | all | 356 | 0.890 | 0.792 | 0.846 | 0.992 | 8 |
| adhesome_permissive | hc_v1 | all | 356 | 0.890 | 0.792 | 0.846 | 0.992 | 8 |
| adhesome_strict | all | all | 163 | 0.957 | 0.841 | 0.896 | 0.996 | 4 |
| adhesome_strict | clean | all | 163 | 0.883 | 0.767 | 0.822 | 0.996 | 3 |
| adhesome_strict | hc_v0 | all | 163 | 0.883 | 0.791 | 0.847 | 0.996 | 3 |
| adhesome_strict | hc_v1 | all | 163 | 0.883 | 0.791 | 0.847 | 0.996 | 3 |

Per family (pfam_ga, clean loci, all contigs): adhesion_gpcr 3/3 (strict 3); cadherin 46/46 (strict 39); claudin 2/2 (strict 2); collagen 2/11 (strict 2); cub 5/5 (strict 5); egf 34/34 (strict 31); fn3 64/64 (strict 53); galectin 1/1 (strict 1); igsf 65/65 (strict 61); integrin 5/5 (strict 5); laminin 5/5 (strict 5); ldla 12/12 (strict 12); lectin_ctype 3/3 (strict 3); protocadherin 11/11 (strict 11); tsp1 8/8 (strict 8); vinculin_talin 5/5 (strict 3); vwa 2/2 (strict 2)

**Exon-level recall** (clean loci; any = >= 1 nt covered; `_found_genes` = among exons of genes found):

| position | len_class | n_exons | recall_any | recall_half | recall_any_found_genes |
|---|---|---|---|---|---|
| all | all | 2438 | 0.867 | 0.864 | 0.934 |
| all | <90 | 344 | 0.474 | 0.468 | 0.527 |
| all | 90-150 | 534 | 0.908 | 0.904 | 0.996 |
| all | >150 | 1560 | 0.939 | 0.938 | 1.000 |
| first | all | 218 | 0.720 | 0.716 | 0.751 |
| first | <90 | 87 | 0.368 | 0.368 | 0.381 |
| first | 90-150 | 27 | 0.852 | 0.815 | 1.000 |
| first | >150 | 104 | 0.981 | 0.981 | 1.000 |
| last | all | 218 | 0.817 | 0.803 | 0.852 |
| last | <90 | 43 | 0.279 | 0.256 | 0.279 |
| last | 90-150 | 38 | 0.842 | 0.842 | 1.000 |
| last | >150 | 137 | 0.978 | 0.964 | 1.000 |

**Boundary error** (1:1 gene–locus pairs; splice = internal CDS exon boundaries covered by one segment; positive = truncated / into intron):

| region | kind | n | abs_median | abs_q75 | abs_q90 | frac_abs_le_30 | frac_abs_le_90 | frac_signed_gt30 | frac_signed_lt_minus30 |
|---|---|---|---|---|---|---|---|---|---|
| all | gene_3prime | 133 | 3.000 | 76.000 | 570.800 | 0.722 | 0.752 | 0.128 | 0.150 |
| all | gene_5prime | 133 | 48.000 | 282.000 | 1567 | 0.436 | 0.617 | 0.173 | 0.391 |
| all | gene_both_ends | 133 | 99.000 | 577.000 | 2437 | 0.346 | 0.474 |  |  |
| all | splice_acceptor | 1918 | 11.000 | 31.000 | 71.300 | 0.740 | 0.918 | 0.260 | 0.001 |
| all | splice_donor | 1897 | 12.000 | 37.000 | 86.400 | 0.700 | 0.902 | 0.299 | 0.001 |
| pilot | gene_both_ends | 9 | 1883 | 3682 | 17646 | 0.222 | 0.222 |  |  |
| rest | gene_both_ends | 124 | 95.000 | 509.500 | 1547 | 0.355 | 0.492 |  |  |

**Splits and merges** (fault attribution = automatic classification from chain/target coordinates, see splits/merges tables):

| locus_set | region | n_split_genes | split_rate | n_merge_loci_truth | merge_rate_truth | merge_rate_any | split_fault_counts | merge_fault_counts |
|---|---|---|---|---|---|---|---|---|
| all | all | 8 | 0.032 | 75 | 0.336 | 0.094 |  |  |
| clean | all | 6 | 0.025 | 73 | 0.343 | 0.095 | caller_probable:4;ambiguous:2 | annotation_probable(gene_model_split):56;caller_probable(cluster_merge):12;ambiguous:4;ambiguous(gene_proteins_longer_than_target):1 |
| clean | pilot | 0 | 0.000 | 8 | 0.471 | 0.131 |  | annotation_probable(gene_model_split):7;ambiguous(gene_proteins_longer_than_target):1 |
| clean | rest | 6 | 0.027 | 65 | 0.332 | 0.093 | caller_probable:4;ambiguous:2 | annotation_probable(gene_model_split):49;caller_probable(cluster_merge):12;ambiguous:4 |
| hc_v1 | all | 6 | 0.024 | 74 | 0.339 | 0.169 |  |  |

**Missed truth genes** (no clean locus): 9 — only_flagged_loci: 9

**Precision against gene models** (annotate_loci status; antisense_only = novel with opposite-strand CDS):

| locus_set | region | n_loci | annotated | partially_annotated | antisense_only | novel | frac_annotated | frac_annotated_or_partial | frac_novel_incl_antisense |
|---|---|---|---|---|---|---|---|---|---|
| all | all | 5715 | 3535 | 223 | 106 | 1851 | 0.619 | 0.658 | 0.342 |
| clean | all | 3771 | 3368 | 128 | 17 | 258 | 0.893 | 0.927 | 0.073 |
| clean | pilot | 183 | 171 | 7 | 1 | 4 | 0.934 | 0.973 | 0.027 |
| clean | rest | 3588 | 3197 | 121 | 16 | 254 | 0.891 | 0.925 | 0.075 |
| hc_v0 | all | 1453 | 1353 | 50 | 0 | 50 | 0.931 | 0.966 | 0.034 |
| hc_v1 | all | 1450 | 1353 | 50 | 0 | 47 | 0.933 | 0.968 | 0.032 |

**Family precision** (annotated clean loci; gene carries a GA Pfam of the locus family): ALL_pfam_defined 196/3117; igsf 51/826; lectin_ctype 3/347; fn3 37/294; collagen 2/288; egf 25/235; cadherin 27/149; cub 4/137; ldla 7/126; tsp1 7/117; integrin 5/106; claudin 3/101

**Locus family vs Pfam on the translated locus** (locus_domains.py; confirmed / not_confirmed among loci of Pfam-defined families):

| scope | locus_set | annotation_status | n_scanned | n_with_any_pfam | confirmed | not_confirmed | no_pfam_signature | frac_confirmed_of_pfam_defined |
|---|---|---|---|---|---|---|---|---|
| novel+sample | clean | any | 594 | 387 | 37 | 537 | 20 | 0.065 |
| novel+sample | clean | novel | 275 | 100 | 20 | 245 | 10 | 0.075 |
| novel+sample | hc_v1 | any | 174 | 145 | 30 | 138 | 6 | 0.179 |
| novel+sample | hc_v1 | novel | 47 | 25 | 12 | 34 | 1 | 0.261 |

**What the novel clean loci are**:

| region | subset | novel_class | n | frac |
|---|---|---|---|---|
| all | all_clean_novel | TE_derived | 102 | 0.371 |
| all | all_clean_novel | pseudogene_or_fragment | 94 | 0.342 |
| all | all_clean_novel | low_evidence | 37 | 0.135 |
| all | all_clean_novel | unannotated_gene_with_intact_domain | 21 | 0.076 |
| all | all_clean_novel | antisense_or_misannotated_strand | 17 | 0.062 |
| all | all_clean_novel | homology_supported_no_pfam_domain | 4 | 0.015 |
| all | hc_v1 | pseudogene_or_fragment | 15 | 0.319 |
| all | hc_v1 | TE_derived | 13 | 0.277 |
| all | hc_v1 | unannotated_gene_with_intact_domain | 13 | 0.277 |
| all | hc_v1 | homology_supported_no_pfam_domain | 4 | 0.085 |
| all | hc_v1 | low_evidence | 2 | 0.043 |

**Curated OAF loci** (module 10, independent truth):

| group | locus_set | n_curated | found | map_1to1 | map_split | map_merged | map_split_merged | fam_taeniid_onco_antigen | fam_fn3 | fam_other | delta5_abs_median | delta3_abs_median | both_ends_within_30 | exon_first_recovered | exon_last_recovered | exon_<90_recovered |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| all | all | 71 | 50 | 47 | 1 | 1 | 1 | 12 | 38 | 0 | 36.000 | 75.000 | 15 | 16/39 | 15/39 | 5/30 |
| all | clean | 71 | 41 | 38 | 1 | 1 | 1 | 11 | 30 | 0 | 37.500 | 120.000 | 11 | 15/39 | 15/39 | 5/30 |
| all | hc_v1 | 71 | 23 | 20 | 1 | 1 | 1 | 6 | 17 | 0 | 37.500 | 211.000 | 6 | 10/39 | 10/39 | 4/30 |
| complete | all | 15 | 12 | 10 | 1 | 1 | 0 | 4 | 8 | 0 | 352.000 | 88.500 | 2 | 3/14 | 7/14 | 3/17 |
| complete | clean | 15 | 12 | 10 | 1 | 1 | 0 | 4 | 8 | 0 | 352.000 | 88.500 | 2 | 3/14 | 7/14 | 3/17 |
| complete | hc_v1 | 15 | 9 | 7 | 1 | 1 | 0 | 4 | 5 | 0 | 283.000 | 195.000 | 1 | 3/14 | 5/14 | 3/17 |
| partial | all | 56 | 38 | 37 | 0 | 0 | 1 | 8 | 30 | 0 | 30.000 | 75.000 | 13 | 13/25 | 8/25 | 2/13 |
| partial | clean | 56 | 29 | 28 | 0 | 0 | 1 | 7 | 22 | 0 | 31.500 | 120.000 | 9 | 12/25 | 8/25 | 2/13 |
| partial | hc_v1 | 56 | 14 | 13 | 0 | 0 | 1 | 2 | 12 | 0 | 21.000 | 227.000 | 5 | 7/25 | 5/25 | 1/13 |
| cDNA_supported | all | 3 | 3 | 2 | 1 | 0 | 0 | 3 | 0 | 0 | 102.500 | 720.000 | 0 | 2/3 | 1/3 | 2/5 |
| cDNA_supported | clean | 3 | 3 | 2 | 1 | 0 | 0 | 3 | 0 | 0 | 102.500 | 720.000 | 0 | 2/3 | 1/3 | 2/5 |
| cDNA_supported | hc_v1 | 3 | 3 | 2 | 1 | 0 | 0 | 3 | 0 | 0 | 102.500 | 720.000 | 0 | 2/3 | 1/3 | 2/5 |

**miniprot agreement** (best target, ±30 kb window; definitions in benchmark_miniprot.py):

| comparison | stratum | region | n | n_aligned | frac_same_place | frac_RO_ge_0_8 | frac_RO_ge_0_5 | median_mp_exons_hit | frac_both_ends_within_30 | frac_both_ends_within_90 | frac_mp_extends_5p_gt30 | frac_mp_extra_first_exon | frac_mp_extra_last_exon |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| gene_vs_miniprot | all | all | 200 | 189 | 0.930 | 0.515 | 0.650 | 1.000 | 0.430 | 0.452 | 0.376 | 0.344 | 0.269 |
| locus_on_gene_vs_miniprot | all | all | 193 | 189 | 0.969 | 0.814 | 0.912 | 1.000 | 0.369 | 0.513 | 0.118 | 0.118 | 0.096 |
| locus_vs_gene_model | all | all | 193 | 193 | 1.000 | 0.456 | 0.642 | 1.000 | 0.202 | 0.254 | 0.124 | 0.228 | 0.124 |
| locus_vs_miniprot | all | all | 300 | 174 | 0.540 | 0.370 | 0.457 | 0.800 | 0.302 | 0.432 | 0.407 | 0.358 | 0.241 |
| locus_vs_miniprot | hc_v1=True | all | 114 | 92 | 0.737 | 0.588 | 0.684 | 0.920 | 0.381 | 0.536 | 0.309 | 0.274 | 0.143 |
| locus_vs_miniprot | hc_v1=False | all | 186 | 82 | 0.419 | 0.237 | 0.317 | 0.655 | 0.218 | 0.321 | 0.513 | 0.449 | 0.346 |

## Anchor sweep (recall / precision vs anchor threshold; all contigs)

| setting | locus_set | n_loci | recall_any | recall_strict | frac_annotated_or_partial | n_novel | n_antisense_only | family_precision_strict | n_split_genes | n_merge_loci_any_gene |
|---|---|---|---|---|---|---|---|---|---|---|
| anchor_bits_40 | clean | 6181 | 0.964 | 0.859 | 0.843 | 887 | 85 | 0.045 | 14 | 379 |
| anchor_bits_45 | clean | 5498 | 0.964 | 0.864 | 0.890 | 557 | 45 | 0.048 | 15 | 362 |
| anchor_bits_50 | clean | 4865 | 0.964 | 0.855 | 0.908 | 419 | 28 | 0.052 | 12 | 357 |
| anchor_bits_55 | clean | 4420 | 0.964 | 0.855 | 0.914 | 355 | 26 | 0.055 | 8 | 346 |
| anchor_bits_60 | clean | 3984 | 0.964 | 0.855 | 0.923 | 285 | 20 | 0.060 | 6 | 332 |
| anchor_bits_65 | clean | 3609 | 0.964 | 0.855 | 0.927 | 246 | 16 | 0.066 | 5 | 325 |
| anchor_bits_70 | clean | 3306 | 0.964 | 0.855 | 0.932 | 211 | 15 | 0.071 | 5 | 313 |
| anchor_bits_75 | clean | 2996 | 0.960 | 0.859 | 0.939 | 161 | 21 | 0.079 | 5 | 300 |
| anchor_bits_80 | clean | 2746 | 0.960 | 0.859 | 0.945 | 132 | 18 | 0.084 | 5 | 298 |
| anchor_bits_85 | clean | 2528 | 0.960 | 0.859 | 0.949 | 113 | 16 | 0.091 | 5 | 285 |
| anchor_bits_90 | clean | 2299 | 0.952 | 0.855 | 0.953 | 94 | 14 | 0.099 | 5 | 272 |
| anchor_bits_95 | clean | 2086 | 0.948 | 0.851 | 0.956 | 79 | 13 | 0.109 | 5 | 262 |
| anchor_bits_100 | clean | 1954 | 0.948 | 0.851 | 0.957 | 76 | 9 | 0.116 | 5 | 251 |
| anchor_bits_105 | clean | 1803 | 0.948 | 0.855 | 0.959 | 67 | 7 | 0.127 | 6 | 246 |
| anchor_bits_110 | clean | 1664 | 0.940 | 0.847 | 0.961 | 59 | 6 | 0.135 | 5 | 226 |
| anchor_evalue_1e-10 | clean | 3779 | 0.964 | 0.855 | 0.924 | 269 | 18 | 0.063 | 6 | 338 |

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
