# Declutter Audit Report: Results (`03_results.md`)

Backup of pre-declutter file saved at `manuscript/sections_before_declutter/03_results.md`.

All moved secondary metrics, per-library values, validation statistics, identifiers, thresholds, `{key:...}` tags, and `[CHECK]`/`[OWNER]` markers are archived in `manuscript/sections/03_results_supplementary_notes.md` under identical subsection headings, alongside verified pointers to main/supplementary figures and tables in `03_results.md`.

## 1. Word Count and Density Metrics (Before → After)

| Metric | Before (`sections_before_declutter/03_results.md`) | After (`sections/03_results.md`) | Change |
|---|---:|---:|---:|
| Word count (tags & headings stripped, `check_wording_and_refs.py`) | 3,871 | 2,001 | −48.3% |
| Word count (tags stripped, with headings) | 3,957 | 2,092 | −47.1% |
| Sentence count | 167 | 107 | −35.9% |
| Mean words per sentence | 22.5 | 18.6 | −17.3% |
| Sentences > 25 words | 53 (31.7%) | 19 (17.8%) | −13.9 pp |
| Standalone numerals (all, incl. Fig/Table refs) | 708 (4.24/sent; max 15) | 154 (1.44/sent; max 12) | −66.0% per sent |
| Data numerals (excl. Fig/Table refs) | 671 (4.02/sent; max 15) | 109 (1.02/sent; max 10) | −74.6% per sent |
| Supplementary notes word count (`03_results_supplementary_notes.md`, tags/headings stripped) | — | 2,674 | new file |

## 2. `{key:...}` Tag and Marker Conservation Check

| Check | Before | After (`03_results.md`) | After (`03_results_supplementary_notes.md`) | After Total | Status |
|---|---:|---:|---:|---:|---|
| Bracketed `{key:...}` tags | 263 | 40 | 223 | 263 | **EXACT MATCH** (multiset identical: `True`) |
| Individual key references inside tags | 354 | 46 | 308 | 354 | **EXACT MATCH** (multiset identical: `True`) |
| Unique key names | 349 | 42 | 308 | 349 | **EXACT MATCH** |
| `[CHECK]` / `[OWNER]` markers | 6 | 0 | 6 | 6 | **EXACT MATCH** |
| `check_numbers.py` key mismatches | 0 | 0 | 0 | 0 | **PASS** |
| `check_numbers.py` unkeyed/uncovered numeral flags (`03_results.md`) | 0 | 0 | — | 0 | **PASS** |
| `check_wording_and_refs.py` forbidden wording / bare topology terms | 0 | 0 | 0 | 0 | **PASS** |

## 3. Clarity vs. Completeness Choices

1. **Subsection order (`Fig 1 … Fig 8`, then `Comparative context`)**: Moved `Comparative context` from between Fig 5 and Fig 6 to the end of Results as one short paragraph (151 words), matching the narrative arc of Figs 1–8. **Note for final assembly pass**: this places `Fig S18–S19` and `Table S17–S20` (plus `Table S12`, which was already after `Table S20` in the pre-declutter draft) after `Fig S25`/`Table S25`; all other main figures (`Fig 1–8`), main tables (`Table 1–3`), supplementary figures (`Fig S1–S17, S20–S25`), and supplementary tables (`Table S1–S11, S13–S16, S21–S25`) remain in strictly ascending order.

2. **Ruling 10 (*TSOL18* copy number) and Ruling 11 (cross-species caveats)**: Retained verbatim in the main text without abbreviating either half of the *TSOL18* copy-number sentence (`4–5 complete units ... (4.3, 3.6–5.2)` together with `the three Illumina libraries taken alone give 5–7 (4–7 without the GC-biased GA IIx library)`) or the *T. multiceps* second-arm and library-count caveats. These ruled sentences account for the few remaining sentences over 25 words.

3. ***TSOL16* copy number and *T. saginata*/*T. asiatica* copy numbers**: Kept the biological magnitude in plain words in `03_results.md` (*TSOL16*: "about four copies"; *T. saginata*: "roughly five to six 18K and seven 16K copies"; *T. asiatica*: "fourteen to sixteen 18K and eleven 16K copies") and moved all per-library decimals, intervals, and contig-flank 25-mer ratios to `Table 2`, `Table S4`, `Fig 4A/E`, and `03_results_supplementary_notes.md`. This prevents numeric overload while keeping every exact number keyed and unchanged.

4. **Gene-model evidence classes (WRITERS_BRIEF rule 8) and egg-evidence readings (rule 9)**: Kept the exact six-class breakdown of the 42 annotated OAF models (`16/42` RNA-supported, `11` homology only, `6` contradicted, `5` split-gene fragments, `4` single-exon) in main text to avoid the forbidden paraphrase "most models rest on homology only", while moving the complete/partial split (`10`/`6`), fragment sub-flags (`4`/`1`/`2`), and canonical small-antigen counts (`33`/`29`/`31`) to `03_results_supplementary_notes.md` and `Table S21`. Similarly, kept both egg-evidence readings (coding+UTR vs coding-only) in plain words in `03_results.md` and preserved all 14 class-count keys and per-gene read counts in `03_results_supplementary_notes.md` and `Table 3`/`Table S23`.

5. **Unkeyed `[CHECK]` and `[OWNER]` items**: All 6 markers belonged to secondary details (single-copy SNV rates, intergenic GT–AG control, per-gene egg counts, superfamily share/root-OG ranks, per-species GP50 counts, and the novel-loci sign-off note) and were moved intact with their full sentences into `03_results_supplementary_notes.md`.

## 4. Complete Table of Moved Numbers (308 keyed entries + 6 unkeyed/`[CHECK]`/`[OWNER]` entries = 314 total)

| # | Number / Value (unchanged) | Key | Destination (verified Table/Figure & Supplementary Results heading) |
|---:|---|---|---|
| 1 | 122.4 | `assembly_size_mb__tsol_wbps` | Table 1A; Table S1; `03_results_supplementary_notes.md` § Material and analytical approach |
| 2 | 12356 | `genes_tsol_wbps` | Table S9; `03_results_supplementary_notes.md` § Material and analytical approach |
| 3 | 129.6 | `assembly_size_mb__tsol_mex` | Table 1A; Table S1; `03_results_supplementary_notes.md` § Material and analytical approach |
| 4 | 11854 | `genes_tsol_gb` | Table S9; `03_results_supplementary_notes.md` § Material and analytical approach |
| 5 | 4,610, 5,062, 5,364, 17,559 | `r2read_tsol18_contig01408_N_positions` | Fig 2B; `03_results_supplementary_notes.md` § *TSOL18* is a multi-copy head-to-tail repeat collapsed to one locus in every *T. solium* assembly |
| 6 | 6.47 | `r2read_gc_GAIIx_unit_raw` | Table 2B; Fig S3; `03_results_supplementary_notes.md` § *TSOL18* is a multi-copy head-to-tail repeat collapsed to one locus in every *T. solium* assembly |
| 7 | 7.95 | `r2read_gc_GAIIx_cds_raw` | Table 2B; Fig S3; `03_results_supplementary_notes.md` § *TSOL18* is a multi-copy head-to-tail repeat collapsed to one locus in every *T. solium* assembly |
| 8 | 0.64 (n = 36) | `r2read_gc_rho__tsol18__all__SRR524725` | Fig S3B; `03_results_supplementary_notes.md` § *TSOL18* is a multi-copy head-to-tail repeat collapsed to one locus in every *T. solium* assembly |
| 9 | 0.63 (n = 25) | `r2read_gc_rho__tsol18__flank__SRR524725` | Fig S3B; `03_results_supplementary_notes.md` § *TSOL18* is a multi-copy head-to-tail repeat collapsed to one locus in every *T. solium* assembly |
| 10 | 4.33 [3.19-5.88] | `r2read_gc_GAIIx_unit_gc_adjusted` | Table 2B; Fig S3; `03_results_supplementary_notes.md` § *TSOL18* is a multi-copy head-to-tail repeat collapsed to one locus in every *T. solium* assembly |
| 11 | 4.82 [3.55-6.55] | `r2read_gc_GAIIx_cds_gc_adjusted` | Table 2B; Fig S3; `03_results_supplementary_notes.md` § *TSOL18* is a multi-copy head-to-tail repeat collapsed to one locus in every *T. solium* assembly |
| 12 | split reads 5.29 [3.6-8.0] (Peru PE); 5.12 [3.4-7.8] (454 Ti); 4.68 [2.8-8.7] (Peru MP); 5.60 [3.1-12.2] (GA IIx); junction 25-mers 5.38 [3.2-10.8] (Peru PE) | `r2read_headline_tsol18_HT_junction_copies` | Fig 2C; Table 2B; Table S3; `03_results_supplementary_notes.md` § *TSOL18* is a multi-copy head-to-tail repeat collapsed to one locus in every *T. solium* assembly |
| 13 | split reads 1.91 [1.2-3.2] (Peru PE); 1.67 [0.9-3.0] (454 Ti); junction 25-mers 1.97 [1.2-3.9] (Peru PE) | `r2read_headline_tsol18_unit_to_flank_copies` | Fig 2C; Table 2B; Table S3; `03_results_supplementary_notes.md` § *TSOL18* is a multi-copy head-to-tail repeat collapsed to one locus in every *T. solium* assembly |
| 14 | 25-mers 2.31 (Peru PE); joint depth set {2} | `r2read_headline_tsol18_flank_copies` | Table 2A–B; `03_results_supplementary_notes.md` § *TSOL18* is a multi-copy head-to-tail repeat collapsed to one locus in every *T. solium* assembly |
| 15 | 4.44 | `r2read_tsol18_kmer_unit_body_1_4609__SRR646564` | Table 2B (unit body); Supplementary Results only (unit-end bins); `03_results_supplementary_notes.md` § *TSOL18* is a multi-copy head-to-tail repeat collapsed to one locus in every *T. solium* assembly |
| 16 | 5.88 | `r2read_tsol18_kmer_unitend_4611_5061__SRR646564` | Table 2B (unit body); Supplementary Results only (unit-end bins); `03_results_supplementary_notes.md` § *TSOL18* is a multi-copy head-to-tail repeat collapsed to one locus in every *T. solium* assembly |
| 17 | 6.75 | `r2read_tsol18_kmer_unitend_5063_5363__SRR646564` | Table 2B (unit body); Supplementary Results only (unit-end bins); `03_results_supplementary_notes.md` § *TSOL18* is a multi-copy head-to-tail repeat collapsed to one locus in every *T. solium* assembly |
| 18 | ~326 | `r2read_tsol18_spacer_length_bp` | Table S3 (junction details); Supplementary Results; `03_results_supplementary_notes.md` § *TSOL18* is a multi-copy head-to-tail repeat collapsed to one locus in every *T. solium* assembly |
| 19 | 1 | `r2read_tsol18_spacer_readthrough_reads__SRR522869` | Table S3 (junction details); Supplementary Results; `03_results_supplementary_notes.md` § *TSOL18* is a multi-copy head-to-tail repeat collapsed to one locus in every *T. solium* assembly |
| 20 | 1 | `r2read_tsol18_spacer_readthrough_reads__SRR644531` | Table S3 (junction details); Supplementary Results; `03_results_supplementary_notes.md` § *TSOL18* is a multi-copy head-to-tail repeat collapsed to one locus in every *T. solium* assembly |
| 21 | 50/52 observables (Peru PE), 53/54 (454 Ti), with 4 or 5 complete units | `r2read_headline_tsol18_arrangement_model_fit` | Fig 2D; Supplementary Results; `03_results_supplementary_notes.md` § *TSOL18* is a multi-copy head-to-tail repeat collapsed to one locus in every *T. solium* assembly |
| 22 | 0.8808 over 5,359 columns (T. solium 37-5363) | `r2read_xsp_unit_identity_minimap2` | Fig 3B; Table S4; `03_results_supplementary_notes.md` § The 18K repeat unit is conserved in *Taenia multiceps* and confirmed on single long reads |
| 23 | LG5:18,210,259-18,221,957 (+); 0.8565 over 11,847 columns; MAPQ 60 | `r2read_xsp_flank_inner_direct` | Fig 3B; Table S4; `03_results_supplementary_notes.md` § The 18K repeat unit is conserved in *Taenia multiceps* and confirmed on single long reads |
| 24 | LG5:18,159,675-18,172,344 (-); 0.780 over 12,918 columns | `r2read_xsp_flank_outer_inverted` | Fig 3B; Table S4; `03_results_supplementary_notes.md` § The 18K repeat unit is conserved in *Taenia multiceps* and confirmed on single long reads |
| 25 | 5,363 | `r2read_tsol18_unit_length_bp` | Fig S4B; `03_results_supplementary_notes.md` § The 18K repeat unit is conserved in *Taenia multiceps* and confirmed on single long reads |
| 26 | 40 | `r2read_digest_n_enzymes` | Fig S4B; `03_results_supplementary_notes.md` § The 18K repeat unit is conserved in *Taenia multiceps* and confirmed on single long reads |
| 27 | 16 (BamHI, PstI, BglII, EcoRV, XhoI, NcoI, NdeI, SalI, SpeI, ApaI, ScaI, DraI, AseI, BclI, BsrGI, NruI) | `r2read_digest_cut_once` | Fig S4B; `03_results_supplementary_notes.md` § The 18K repeat unit is conserved in *Taenia multiceps* and confirmed on single long reads |
| 28 | 15 | `r2read_digest_no_cut` | Fig S4B; `03_results_supplementary_notes.md` § The 18K repeat unit is conserved in *Taenia multiceps* and confirmed on single long reads |
| 29 | 435 | `r2read_tmul_pacbio_unit_reads` | Fig 3D; Fig S4A; Table S4; `03_results_supplementary_notes.md` § The 18K repeat unit is conserved in *Taenia multiceps* and confirmed on single long reads |
| 30 | 337 | `r2read_tmul_pacbio_unit_molecules` | Fig 3D; Fig S4A; Table S4; `03_results_supplementary_notes.md` § The 18K repeat unit is conserved in *Taenia multiceps* and confirmed on single long reads |
| 31 | 6 | `r2read_headline_tmul_max_consecutive_HT_units` | Fig 3D; Fig S4A; Table S4; `03_results_supplementary_notes.md` § The 18K repeat unit is conserved in *Taenia multiceps* and confirmed on single long reads |
| 32 | 63 | `r2read_tmul_pacbio_molecules_ge3_HT` | Fig 3D; Fig S4A; Table S4; `03_results_supplementary_notes.md` § The 18K repeat unit is conserved in *Taenia multiceps* and confirmed on single long reads |
| 33 | 2 | `r2read_tmul_pacbio_molecules_with_6` | Fig 3D; Fig S4A; Table S4; `03_results_supplementary_notes.md` § The 18K repeat unit is conserved in *Taenia multiceps* and confirmed on single long reads |
| 34 | 5386 | `r2read_tmul_pacbio_period_calibrated` | Fig 3D; Fig S4A; Table S4; `03_results_supplementary_notes.md` § The 18K repeat unit is conserved in *Taenia multiceps* and confirmed on single long reads |
| 35 | J_arm1 0 reads (0 molecules); J_arm2 55 (46); J_left 139 (110) | `r2read_tmul_pacbio_J_typing_reads_molecules` | Fig 3C, E; `03_results_supplementary_notes.md` § The 18K repeat unit is conserved in *Taenia multiceps* and confirmed on single long reads |
| 36 | 59 | `r2read_tmul_pacbio_armdiff_sites` | Fig 3C, F; Supplementary Results; `03_results_supplementary_notes.md` § The 18K repeat unit is conserved in *Taenia multiceps* and confirmed on single long reads |
| 37 | 2275 | `r2read_tmul_pacbio_armdiff_read_bases_arm2` | Fig 3C, F; Supplementary Results; `03_results_supplementary_notes.md` § The 18K repeat unit is conserved in *Taenia multiceps* and confirmed on single long reads |
| 38 | 381 | `r2read_tmul_pacbio_armdiff_read_bases_arm1` | Fig 3C, F; Supplementary Results; `03_results_supplementary_notes.md` § The 18K repeat unit is conserved in *Taenia multiceps* and confirmed on single long reads |
| 39 | 57 of 59 | `r2read_tmul_illumina_armdiff_sites_zero_at_arm1` | Fig 3C, F; Supplementary Results; `03_results_supplementary_notes.md` § The 18K repeat unit is conserved in *Taenia multiceps* and confirmed on single long reads |
| 40 | 3.9 [3.3-4.9] | `r2read_jl__TSOL16_contig__depth_allele_fraction_five_libraries__continuous_N` | Fig 4A; Table 2A; `03_results_supplementary_notes.md` § Copy numbers across antigen loci, genome-wide collapse, copy-level variants, and other *Taenia* species |
| 41 | {4} | `r2read_jl__TSOL16_contig__depth_allele_fraction_five_libraries__supported_set` | Fig 4A; Table 2A; `03_results_supplementary_notes.md` § Copy numbers across antigen loci, genome-wide collapse, copy-level variants, and other *Taenia* species |
| 42 | 1.44 | `r2read_kmer_contig_03498__SRR646564` | Supplementary Results (flanking contigs); `03_results_supplementary_notes.md` § Copy numbers across antigen loci, genome-wide collapse, copy-level variants, and other *Taenia* species |
| 43 | 1.31 | `r2read_kmer_contig_02522__SRR646564` | Supplementary Results (flanking contigs); `03_results_supplementary_notes.md` § Copy numbers across antigen loci, genome-wide collapse, copy-level variants, and other *Taenia* species |
| 44 | 1.1 [1.0-1.4] | `r2read_jl__Tso31_L012_control__depth_five_libraries__continuous_N` | Fig 4A; Table 2A; `03_results_supplementary_notes.md` § Copy numbers across antigen loci, genome-wide collapse, copy-level variants, and other *Taenia* species |
| 45 | 1.0 [1.0-1.4] | `r2read_jl__Tso31_L012_control__k_mers_three_Illumina_libraries__continuous_N` | Fig 4A; Table 2A; `03_results_supplementary_notes.md` § Copy numbers across antigen loci, genome-wide collapse, copy-level variants, and other *Taenia* species |
| 46 | median 1.02 (IQR 0.97-1.07); rho 0.90; discordant 13 of 123 (10.6 %) | `r2read_kmer_vs_depth__all__SRR646564` | Table S5; Supplementary Results; `03_results_supplementary_notes.md` § Copy numbers across antigen loci, genome-wide collapse, copy-level variants, and other *Taenia* species |
| 47 | 88 | `r2read_dosage__all_OAF_88__all_loci__n_loci` | Fig S7; Table 2B; Table S5; `03_results_supplementary_notes.md` § Copy numbers across antigen loci, genome-wide collapse, copy-level variants, and other *Taenia* species |
| 48 | 2.8-3.7 | `r2read_dosage__all_OAF_88__all_loci__five` | Fig S7; Table 2B; Table S5; `03_results_supplementary_notes.md` § Copy numbers across antigen loci, genome-wide collapse, copy-level variants, and other *Taenia* species |
| 49 | 2.40-3.27 | `r2read_dosage__all_OAF_88__excl_any_repeat__five` | Fig S7; Table 2B; Table S5; `03_results_supplementary_notes.md` § Copy numbers across antigen loci, genome-wide collapse, copy-level variants, and other *Taenia* species |
| 50 | 38 | `r2read_dosage__oncA_like_38__all_loci__n_loci` | Fig S7; Table 2B; Table S5; `03_results_supplementary_notes.md` § Copy numbers across antigen loci, genome-wide collapse, copy-level variants, and other *Taenia* species |
| 51 | 3.3-6.2 | `r2read_dosage__oncA_like_38__all_loci__five` | Fig S7; Table 2B; Table S5; `03_results_supplementary_notes.md` § Copy numbers across antigen loci, genome-wide collapse, copy-level variants, and other *Taenia* species |
| 52 | 2.0-2.7 | `r2read_dosage__genes_orthogroups_ge10_tsol_nonfamily__all_loci__five` | Fig S7; Table 2B; Table S5; `03_results_supplementary_notes.md` § Copy numbers across antigen loci, genome-wide collapse, copy-level variants, and other *Taenia* species |
| 53 | 1.1-1.2 | `r2read_dosage__genes_all_WBPS_nonfamily__all_loci__five` | Fig S7; Table 2B; Table S5; `03_results_supplementary_notes.md` § Copy numbers across antigen loci, genome-wide collapse, copy-level variants, and other *Taenia* species |
| 54 | 49-67 % | `r2read_prop_ge1_5__all_OAF_88__range_five` | Fig S7; Table 2B; Table S5; `03_results_supplementary_notes.md` § Copy numbers across antigen loci, genome-wide collapse, copy-level variants, and other *Taenia* species |
| 55 | 37-46 % | `r2read_prop_ge1_5__genes_in_orthogroups_ge10_tsol_nonfamily__range_five` | Fig S7; Table 2B; Table S5; `03_results_supplementary_notes.md` § Copy numbers across antigen loci, genome-wide collapse, copy-level variants, and other *Taenia* species |
| 56 | 11-13 % | `r2read_prop_ge1_5__all_WBPS_genes_nonfamily__range_five` | Fig S7; Table 2B; Table S5; `03_results_supplementary_notes.md` § Copy numbers across antigen loci, genome-wide collapse, copy-level variants, and other *Taenia* species |
| 57 | 1.36 (1.06-1.67) | `r2read_effect_OAF_over_ge10__all_three_Illumina` | Fig S7; Supplementary Results; `03_results_supplementary_notes.md` § Copy numbers across antigen loci, genome-wide collapse, copy-level variants, and other *Taenia* species |
| 58 | 0.5 / 88.6 / 10.7 % | `r2read_spec_asm_unique_absent_1x_ge1_5x__SRR646564` | Fig S8; Supplementary Results; `03_results_supplementary_notes.md` § Copy numbers across antigen loci, genome-wide collapse, copy-level variants, and other *Taenia* species |
| 59 | 60.6 Mb in class; 10.3-12.1 Mb at >= 1.5x (17-20 % of the class); share of the >= 1.5x sequence 56-58 %; implied 47.5-73.9 Mb; share of the excess 54-55 % | `r2read_composition__unannotated` | Fig S8C; Table 2; `03_results_supplementary_notes.md` § Copy numbers across antigen loci, genome-wide collapse, copy-level variants, and other *Taenia* species |
| 60 | 13.1 Mb in class; 5.80-6.60 Mb at >= 1.5x (44-51 % of the class); share of the >= 1.5x sequence 32-33 %; implied 32.1-50.4 Mb; share of the excess 38-39 % | `r2read_composition__softmasked_repeat` | Fig S8C; Table 2; `03_results_supplementary_notes.md` § Copy numbers across antigen loci, genome-wide collapse, copy-level variants, and other *Taenia* species |
| 61 | 0.109 Mb in class; 0.058-0.068 Mb at >= 1.5x (53-62 % of the class); share of the >= 1.5x sequence 0.3-0.3 %; implied 0.33-0.45 Mb; share of the excess 0.3-0.4 % | `r2read_composition__OAF_loci` | Fig S8C; Table 2; `03_results_supplementary_notes.md` § Copy numbers across antigen loci, genome-wide collapse, copy-level variants, and other *Taenia* species |
| 62 | 0.066 Mb in class; 0.025-0.030 Mb at >= 1.5x (38-46 % of the class); share of the >= 1.5x sequence 0.1-0.1 %; implied 0.16-0.27 Mb; share of the excess 0.2-0.2 % | `r2read_composition__oncA_like_loci` | Fig S8C; Table 2; `03_results_supplementary_notes.md` § Copy numbers across antigen loci, genome-wide collapse, copy-level variants, and other *Taenia* species |
| 63 | 247-249 | `r2read_headline_genome_size_genomescope2_Mb` | Fig S8B; Table 2C; `03_results_supplementary_notes.md` § Copy numbers across antigen loci, genome-wide collapse, copy-level variants, and other *Taenia* species |
| 64 | 22-28 % | `r2read_var_H69Y_Y69_fraction_range_five` | Fig 4B–C; Fig S9B; Table 3B; Table S6; `03_results_supplementary_notes.md` § Copy numbers across antigen loci, genome-wide collapse, copy-level variants, and other *Taenia* species |
| 65 | 107/441; 24.3 [20.3-28.5] %; no BQ filter 111/459 | `r2read_var_H69Y__pooled_five_libraries` | Fig 4B–C; Fig S9B; Table 3B; Table S6; `03_results_supplementary_notes.md` § Copy numbers across antigen loci, genome-wide collapse, copy-level variants, and other *Taenia* species |
| 66 | 0/13 | `r2read_var_H69Y__SRR644531__alt_over_total` | Fig 4B–C; Fig S9B; Table 3B; Table S6; `03_results_supplementary_notes.md` § Copy numbers across antigen loci, genome-wide collapse, copy-level variants, and other *Taenia* species |
| 67 | 0/12 | `r2read_var_H69Y__SRR14668031__alt_over_total` | Fig 4B–C; Fig S9B; Table 3B; Table S6; `03_results_supplementary_notes.md` § Copy numbers across antigen loci, genome-wide collapse, copy-level variants, and other *Taenia* species |
| 68 | 28.7 | `r2read_zambia_ratio_tsol18_unitend__SRR14668031` | Fig 4B; Table 1 note e; `03_results_supplementary_notes.md` § Copy numbers across antigen loci, genome-wide collapse, copy-level variants, and other *Taenia* species |
| 69 | 0/134 | `r2read_var_H69Y__eggs_pooled` | Fig 4B–C; Fig S9B; Table 3B; Table S6; `03_results_supplementary_notes.md` § Copy numbers across antigen loci, genome-wide collapse, copy-level variants, and other *Taenia* species |
| 70 | 0/31; 0.75^31 = 1.3e-04 | `r2read_var_H69Y__eggs_spliced_pooled` | Fig 4B–C; Fig S9B; Table 3B; Table S6; `03_results_supplementary_notes.md` § Copy numbers across antigen loci, genome-wide collapse, copy-level variants, and other *Taenia* species |
| 71 | 20-33 % | `r2read_var_TSOL16B_4602_fraction_range_five` | Fig 4B–C; Fig S9B; Table 3B; Table S6; `03_results_supplementary_notes.md` § Copy numbers across antigen loci, genome-wide collapse, copy-level variants, and other *Taenia* species |
| 72 | 3/8 | `r2read_var_TSOL16_4602_T37M__SRR644531__alt_over_total` | Fig 4B–C; Fig S9B; Table 3B; Table S6; `03_results_supplementary_notes.md` § Copy numbers across antigen loci, genome-wide collapse, copy-level variants, and other *Taenia* species |
| 73 | 103 (five libraries) / 106 (all DNA libraries) with both TSOL16B coding differences, 0 mixed; without the base-quality filter 107 alt-alt, 1 other | `r2read_hap_tsol16_Btype_fragments_both_differences` | Fig 4B–C; Fig S9B; Table 3B; Table S6; `03_results_supplementary_notes.md` § Copy numbers across antigen loci, genome-wide collapse, copy-level variants, and other *Taenia* species |
| 74 | 0/405 | `r2read_var_TSOL16_4615__five_pooled` | Fig 4B–C; Fig S9B; Table 3B; Table S6; `03_results_supplementary_notes.md` § Copy numbers across antigen loci, genome-wide collapse, copy-level variants, and other *Taenia* species |
| 75 | 14-44 % | `r2read_var_TSO45_3A5A_type__four_libraries_pct_range` | Fig 4B–C; Fig S9B; Table 3B; Table S6; `03_results_supplementary_notes.md` § Copy numbers across antigen loci, genome-wide collapse, copy-level variants, and other *Taenia* species |
| 76 | 7/129, 3/120, 0/100 | `r2read_var_TSO45_3A5A_type__SRR524725__counts` | Fig 4B–C; Fig S9B; Table 3B; Table S6; `03_results_supplementary_notes.md` § Copy numbers across antigen loci, genome-wide collapse, copy-level variants, and other *Taenia* species |
| 77 | 4582 | `read_l013_zero_coverage_block_bp` | Fig 4A; Fig S2B; Table 2B; `03_results_supplementary_notes.md` § Copy numbers across antigen loci, genome-wide collapse, copy-level variants, and other *Taenia* species |
| 78 | fit 45.5 / 95.7 %; kmercov 41.1; haploid length 248.5-249.2 Mb; heterozygosity 0.03-0.08 % (GenomeScope prints percent); repeat 59 %; error 0.07-0.07 %; model fitted | `r2read_genomescope_p2__SRR646564` | Fig 4D; Table 2 note p; `03_results_supplementary_notes.md` § Copy numbers across antigen loci, genome-wide collapse, copy-level variants, and other *Taenia* species |
| 79 | SRR524725 vs SRR646564: 0.034461; SRR524725 vs SRR650708: 0.0333972; SRR646564 vs SRR650708: 0.0 | `read_sample_identity_opposite_homozygotes_per_kb` | Fig S9A; Table S7; `03_results_supplementary_notes.md` § Copy numbers across antigen loci, genome-wide collapse, copy-level variants, and other *Taenia* species |
| 80 | 4 | `read_fixed_mex_vs_peru_sites` | Fig S9A; Table S7; `03_results_supplementary_notes.md` § Copy numbers across antigen loci, genome-wide collapse, copy-level variants, and other *Taenia* species |
| 81 | 0 | `read_fixed_mex_vs_peru_sites_in_cds` | Fig S9A; Table S7; `03_results_supplementary_notes.md` § Copy numbers across antigen loci, genome-wide collapse, copy-level variants, and other *Taenia* species |
| 82 | 6.0 (4.3-7.1) | `r2read_xsp_kmer_tsag_18K_unit_copies_per_haploid_genome__SRR2890401` | Fig 4E; Fig S10; Table S4; `03_results_supplementary_notes.md` § Copy numbers across antigen loci, genome-wide collapse, copy-level variants, and other *Taenia* species |
| 83 | 5.4 (3.9-7.0) | `r2read_xsp_kmer_tsag_18K_unit_copies_per_haploid_genome__SRR2890402` | Fig 4E; Fig S10; Table S4; `03_results_supplementary_notes.md` § Copy numbers across antigen loci, genome-wide collapse, copy-level variants, and other *Taenia* species |
| 84 | 5.3 (4.2-6.4); assembly 1.19 | `r2read_xsp_map_tsag_all_unit_like_copies__pooled` | Fig 4E; Fig S10; Table S4; `03_results_supplementary_notes.md` § Copy numbers across antigen loci, genome-wide collapse, copy-level variants, and other *Taenia* species |
| 85 | 14.1 (10.8-20.3) | `r2read_xsp_kmer_tasi_18K_unit_copies_per_haploid_genome__SRR2890209` | Fig 4E; Fig S10; Table S4; `03_results_supplementary_notes.md` § Copy numbers across antigen loci, genome-wide collapse, copy-level variants, and other *Taenia* species |
| 86 | 14.6 (11.2-19.0) | `r2read_xsp_kmer_tasi_18K_unit_copies_per_haploid_genome__SRR2890205` | Fig 4E; Fig S10; Table S4; `03_results_supplementary_notes.md` § Copy numbers across antigen loci, genome-wide collapse, copy-level variants, and other *Taenia* species |
| 87 | 15.7 (12.6-19.8); assembly 2.83 | `r2read_xsp_map_tasi_all_unit_like_copies__pooled` | Fig 4E; Fig S10; Table S4; `03_results_supplementary_notes.md` § Copy numbers across antigen loci, genome-wide collapse, copy-level variants, and other *Taenia* species |
| 88 | 7.3 (0.8-1.4; identical-copy range 0.8-1.4); loci above / below the null 1 / 0 | `r2read_xsp_kmer_tsag_16K_sum_over_assembled_loci_of_rea__SRR2890401` | Fig 4E; Fig S10; Table S4; `03_results_supplementary_notes.md` § Copy numbers across antigen loci, genome-wide collapse, copy-level variants, and other *Taenia* species |
| 89 | 6.8 (0.8-1.4; identical-copy range 0.8-1.4); loci above / below the null 1 / 0 | `r2read_xsp_kmer_tsag_16K_sum_over_assembled_loci_of_rea__SRR2890402` | Fig 4E; Fig S10; Table S4; `03_results_supplementary_notes.md` § Copy numbers across antigen loci, genome-wide collapse, copy-level variants, and other *Taenia* species |
| 90 | 11.0 (0.7-1.3; identical-copy range 0.7-1.3); loci above / below the null 1 / 0 | `r2read_xsp_kmer_tasi_16K_sum_over_assembled_loci_of_rea__SRR2890209` | Fig 4E; Fig S10; Table S4; `03_results_supplementary_notes.md` § Copy numbers across antigen loci, genome-wide collapse, copy-level variants, and other *Taenia* species |
| 91 | 11.2 (0.8-1.3; identical-copy range 0.8-1.3); loci above / below the null 1 / 0 | `r2read_xsp_kmer_tasi_16K_sum_over_assembled_loci_of_rea__SRR2890205` | Fig 4E; Fig S10; Table S4; `03_results_supplementary_notes.md` § Copy numbers across antigen loci, genome-wide collapse, copy-level variants, and other *Taenia* species |
| 92 | 1.12 (null 0.97-1.04; 234 loci) | `r2read_kmerdosage__tmul__OAF_member__all_loci__SRR3103080` | Fig 4E; Fig S10; Table S4; `03_results_supplementary_notes.md` § Copy numbers across antigen loci, genome-wide collapse, copy-level variants, and other *Taenia* species |
| 93 | 0.79 per assembled copy (12 loci; sum 9.5; single-copy sum 10.8-13.2 for independent loci, 8.0-16.3 for identical copies) | `r2read_xsp_tmul_18K_per_locus_span` | Fig 4E; Fig S10; Table S4; `03_results_supplementary_notes.md` § Copy numbers across antigen loci, genome-wide collapse, copy-level variants, and other *Taenia* species |
| 94 | 1.67 (null 1.03-1.11; 167 loci) | `r2read_kmerdosage__tsag__OAF_member__all_loci__SRR2890401` | Fig 4E; Fig S10; Table S4; `03_results_supplementary_notes.md` § Copy numbers across antigen loci, genome-wide collapse, copy-level variants, and other *Taenia* species |
| 95 | 1.58 (null 1.00-1.08; 167 loci) | `r2read_kmerdosage__tsag__OAF_member__all_loci__SRR2890402` | Fig 4E; Fig S10; Table S4; `03_results_supplementary_notes.md` § Copy numbers across antigen loci, genome-wide collapse, copy-level variants, and other *Taenia* species |
| 96 | 2.10 (null 0.94-1.01; 187 loci) | `r2read_kmerdosage__tasi__OAF_member__all_loci__SRR2890209` | Fig 4E; Fig S10; Table S4; `03_results_supplementary_notes.md` § Copy numbers across antigen loci, genome-wide collapse, copy-level variants, and other *Taenia* species |
| 97 | 2.19 (null 0.97-1.05; 187 loci) | `r2read_kmerdosage__tasi__OAF_member__all_loci__SRR2890205` | Fig 4E; Fig S10; Table S4; `03_results_supplementary_notes.md` § Copy numbers across antigen loci, genome-wide collapse, copy-level variants, and other *Taenia* species |
| 98 | 3.59 (null 0.99-1.11; 88 loci) | `r2read_kmerdosage__tsol__OAF_member__all_loci__SRR646564` | Fig 4E; Fig S10; Table S4; `03_results_supplementary_notes.md` § Copy numbers across antigen loci, genome-wide collapse, copy-level variants, and other *Taenia* species |
| 99 | 3.82 (null 0.97-1.10; 88 loci) | `r2read_kmerdosage__tsol__OAF_member__all_loci__SRR650708` | Fig 4E; Fig S10; Table S4; `03_results_supplementary_notes.md` § Copy numbers across antigen loci, genome-wide collapse, copy-level variants, and other *Taenia* species |
| 100 | one of the two published TSA18 forms in the reads of the sequenced isolate (form-B fraction of fragment-sites 0.008 and 0.008; form-B-specific 25-mers 0.0 (0.0-0.0) and 0.0 (0.0-0.0) copies) | `r2read_headline_tsa18_forms` | Fig 4B–C legend; Table S6; `03_results_supplementary_notes.md` § Copy numbers across antigen loci, genome-wide collapse, copy-level variants, and other *Taenia* species |
| 101 | 31.8-55.0 | `r2_SL_nontaeniid_free_band_bits` | Fig 5B; Fig S11–S12; Table S10; `03_results_supplementary_notes.md` § The FnIII-like oncosphere-antigen family, its boundary, species distribution, and detection limit |
| 102 | 752 | `r2_SL_component_units_ge35bits` | Fig 5B; Fig S11–S12; Table S10; `03_results_supplementary_notes.md` § The FnIII-like oncosphere-antigen family, its boundary, species distribution, and detection limit |
| 103 | 750 | `r2_SL_component_units_ge40bits` | Fig 5B; Fig S11–S12; Table S10; `03_results_supplementary_notes.md` § The FnIII-like oncosphere-antigen family, its boundary, species distribution, and detection limit |
| 104 | 709 | `r2_SL_component_units_ge50bits` | Fig 5B; Fig S11–S12; Table S10; `03_results_supplementary_notes.md` § The FnIII-like oncosphere-antigen family, its boundary, species distribution, and detection limit |
| 105 | 55.0-81.0 | `unit_discreteness_named_types_join_bits` | Fig 5B; Fig S11–S12; Table S10; `03_results_supplementary_notes.md` § The FnIII-like oncosphere-antigen family, its boundary, species distribution, and detection limit |
| 106 | 28-32 | `r2_boundary_band_bits` | Fig 5B; Fig S11–S12; Table S10; `03_results_supplementary_notes.md` § The FnIII-like oncosphere-antigen family, its boundary, species distribution, and detection limit |
| 107 | 31.8 | `r2_L_OAF_all_units` | Fig 5B; Fig S11–S12; Table S10; `03_results_supplementary_notes.md` § The FnIII-like oncosphere-antigen family, its boundary, species distribution, and detection limit |
| 108 | 103 | `r2_bridge_protein_len_aa` | Fig 5B; Fig S11–S12; Table S10; `03_results_supplementary_notes.md` § The FnIII-like oncosphere-antigen family, its boundary, species distribution, and detection limit |
| 109 | unassigned | `r2_bridge_unit_frozen_call` | Fig 5B; Fig S11–S12; Table S10; `03_results_supplementary_notes.md` § The FnIII-like oncosphere-antigen family, its boundary, species distribution, and detection limit |
| 110 | 41.1 | `r2_bridge_unit_best_OAF_bits` | Fig 5B; Fig S11–S12; Table S10; `03_results_supplementary_notes.md` § The FnIII-like oncosphere-antigen family, its boundary, species distribution, and detection limit |
| 111 | 9.4 | `r2_bridge_unit_margin_bits` | Fig 5B; Fig S11–S12; Table S10; `03_results_supplementary_notes.md` § The FnIII-like oncosphere-antigen family, its boundary, species distribution, and detection limit |
| 112 | 29.8 | `r2_L_mcorti_without_bridge` | Fig 5B; Fig S11–S12; Table S10; `03_results_supplementary_notes.md` § The FnIII-like oncosphere-antigen family, its boundary, species distribution, and detection limit |
| 113 | 32 | `unit_rule_min_bits_OAF` | Fig 5B; Fig S11–S12; Table S10; `03_results_supplementary_notes.md` § The FnIII-like oncosphere-antigen family, its boundary, species distribution, and detection limit |
| 114 | 437/449 | `r2_units_ge40_14proteomes` | Fig 5B; Fig S11–S12; Table S10; `03_results_supplementary_notes.md` § The FnIII-like oncosphere-antigen family, its boundary, species distribution, and detection limit |
| 115 | 361/371 | `r2_members_robust_15proteomes` | Fig 5B; Fig S11–S12; Table S10; `03_results_supplementary_notes.md` § The FnIII-like oncosphere-antigen family, its boundary, species distribution, and detection limit |
| 116 | 25-35 | `r2_grid_taenia_constant_floors_bits` | Fig 5B; Fig S11–S12; Table S10; `03_results_supplementary_notes.md` § The FnIII-like oncosphere-antigen family, its boundary, species distribution, and detection limit |
| 117 | 2 | `r2_grid_taenia_max_genes_lost_floor40_50` | Fig 5B; Fig S11–S12; Table S10; `03_results_supplementary_notes.md` § The FnIII-like oncosphere-antigen family, its boundary, species distribution, and detection limit |
| 118 | 0/2509 | `unit_rule_heldout_specificity__noncestode` | Fig 5B; Fig S11–S12; Table S10; `03_results_supplementary_notes.md` § The FnIII-like oncosphere-antigen family, its boundary, species distribution, and detection limit |
| 119 | 0.0012 | `r2_spec_i_loso_upper95` | Fig 5B; Fig S11–S12; Table S10; `03_results_supplementary_notes.md` § The FnIII-like oncosphere-antigen family, its boundary, species distribution, and detection limit |
| 120 | 0/1537 | `unit_rule_heldout_specificity__outgroup_gene_sets` | Fig 5B; Fig S11–S12; Table S10; `03_results_supplementary_notes.md` § The FnIII-like oncosphere-antigen family, its boundary, species distribution, and detection limit |
| 121 | 0.0019 | `r2_spec_iii_outgroup_upper95` | Fig 5B; Fig S11–S12; Table S10; `03_results_supplementary_notes.md` § The FnIII-like oncosphere-antigen family, its boundary, species distribution, and detection limit |
| 122 | 0/1265 | `unit_rule_heldout_specificity__nontaeniid_cestodes` | Fig 5B; Fig S11–S12; Table S10; `03_results_supplementary_notes.md` § The FnIII-like oncosphere-antigen family, its boundary, species distribution, and detection limit |
| 123 | 0.0024 | `r2_spec_iv_cestode_upper95` | Fig 5B; Fig S11–S12; Table S10; `03_results_supplementary_notes.md` § The FnIII-like oncosphere-antigen family, its boundary, species distribution, and detection limit |
| 124 | 19 | `oaf_members__extra__tcra_proteome` | Fig 5A; Table S9; `03_results_supplementary_notes.md` § The FnIII-like oncosphere-antigen family, its boundary, species distribution, and detection limit |
| 125 | 715 | `oaf_members__extra__thyd_genome` | Table S9; Supplementary Results; `03_results_supplementary_notes.md` § The FnIII-like oncosphere-antigen family, its boundary, species distribution, and detection limit |
| 126 | 0.96 (null 1.00-1.03); 715 loci; half depth 178 | `r2read_thyd_famdosage__OAF_member__all_loci` | Table S9; Supplementary Results; `03_results_supplementary_notes.md` § The FnIII-like oncosphere-antigen family, its boundary, species distribution, and detection limit |
| 127 | no evidence of haplotig inflation; the 715 loci are not halved by reads | `r2read_thyd_verdict` | Table S9; Supplementary Results; `03_results_supplementary_notes.md` § The FnIII-like oncosphere-antigen family, its boundary, species distribution, and detection limit |
| 128 | 659 | `dcan_contaminant_contigs_n` | Fig 5A; Table S11; `03_results_supplementary_notes.md` § The FnIII-like oncosphere-antigen family, its boundary, species distribution, and detection limit |
| 129 | 2497541 | `dcan_contaminant_contigs_bp` | Fig 5A; Table S11; `03_results_supplementary_notes.md` § The FnIII-like oncosphere-antigen family, its boundary, species distribution, and detection limit |
| 130 | 0.9992 (0.9975-1.0000) | `dcan_contaminant_asm20_identity_tmul_median_iqr` | Fig 5A; Table S11; `03_results_supplementary_notes.md` § The FnIII-like oncosphere-antigen family, its boundary, species distribution, and detection limit |
| 131 | 5 OAF / 4 oncA-like | `dcan_contaminant_OAF_oncA_loci` | Fig 5A; Table S11; `03_results_supplementary_notes.md` § The FnIII-like oncosphere-antigen family, its boundary, species distribution, and detection limit |
| 132 | 0 OAF / 0 oncA-like | `dcan_remaining_OAF_oncA_loci` | Fig 5A; Table S11; `03_results_supplementary_notes.md` § The FnIII-like oncosphere-antigen family, its boundary, species distribution, and detection limit |
| 133 | 2 | `oncA_like_unit_bearing__emul` | Fig 5A; Table S9; `03_results_supplementary_notes.md` § The FnIII-like oncosphere-antigen family, its boundary, species distribution, and detection limit |
| 134 | 89 | `oncA_like_unit_bearing__tmul` | Fig 5A; Table S9; `03_results_supplementary_notes.md` § The FnIII-like oncosphere-antigen family, its boundary, species distribution, and detection limit |
| 135 | 18 | `oncA_like_unit_bearing__tsol_wbps` | Fig 5A; Table S9; `03_results_supplementary_notes.md` § The FnIII-like oncosphere-antigen family, its boundary, species distribution, and detection limit |
| 136 | 15 | `oncA_like__tsol_wbps` | Fig 5A; Table S9; `03_results_supplementary_notes.md` § The FnIII-like oncosphere-antigen family, its boundary, species distribution, and detection limit |
| 137 | 3 | `oaf_oncA_mixed__tsol_wbps` | Fig 5A; Table S9; `03_results_supplementary_notes.md` § The FnIII-like oncosphere-antigen family, its boundary, species distribution, and detection limit |
| 138 | 5 | `oncA_like_unit_bearing__mcor` | Fig 5A; Table S9; `03_results_supplementary_notes.md` § The FnIII-like oncosphere-antigen family, its boundary, species distribution, and detection limit |
| 139 | 306 | `r2_struct_n_models` | Fig S14; Table S13; `03_results_supplementary_notes.md` § The FnIII-like oncosphere-antigen family, its boundary, species distribution, and detection limit |
| 140 | 0.848 | `struct_predictor_median_TM` | Fig S14; Table S13; `03_results_supplementary_notes.md` § The FnIII-like oncosphere-antigen family, its boundary, species distribution, and detection limit |
| 141 | 1.0 | `struct_calibration_AUC` | Fig S14; Table S13; `03_results_supplementary_notes.md` § The FnIII-like oncosphere-antigen family, its boundary, species distribution, and detection limit |
| 142 | 0 OAF-like, 0 generic-like, 5 undecided, 1 without a confident model | `struct_candidates_outcomes` | Fig S14; Table S13; `03_results_supplementary_notes.md` § The FnIII-like oncosphere-antigen family, its boundary, species distribution, and detection limit |
| 143 | -0.029 to +0.023 | `struct_candidates_Delta_range` | Fig S14; Table S13; `03_results_supplementary_notes.md` § The FnIII-like oncosphere-antigen family, its boundary, species distribution, and detection limit |
| 144 | 46 of 47 | `struct_candidates_above_heldout_generic` | Fig S14; Table S13; `03_results_supplementary_notes.md` § The FnIII-like oncosphere-antigen family, its boundary, species distribution, and detection limit |
| 145 | 38 of 43 confident (75.5-94.9 %, Wilson 95 %) | `struct_oncA_generic_like` | Fig S14; Table S13; `03_results_supplementary_notes.md` § The FnIII-like oncosphere-antigen family, its boundary, species distribution, and detection limit |
| 146 | 0 of 43 | `struct_oncA_OAF_like` | Fig S14; Table S13; `03_results_supplementary_notes.md` § The FnIII-like oncosphere-antigen family, its boundary, species distribution, and detection limit |
| 147 | 932 | `splits_distinct_rederived` | Fig S15; Table S14; `03_results_supplementary_notes.md` § The FnIII-like oncosphere-antigen family, its boundary, species distribution, and detection limit |
| 148 | 152 | `splits_stable_rederived` | Fig S15; Table S14; `03_results_supplementary_notes.md` § The FnIII-like oncosphere-antigen family, its boundary, species distribution, and detection limit |
| 149 | 140 | `stable_all_OAF` | Fig S15; Table S14; `03_results_supplementary_notes.md` § The FnIII-like oncosphere-antigen family, its boundary, species distribution, and detection limit |
| 150 | 98 | `stable_OAF_within_Taenia_ge2_species` | Fig S15; Table S14; `03_results_supplementary_notes.md` § The FnIII-like oncosphere-antigen family, its boundary, species distribution, and detection limit |
| 151 | 3 | `stable_OAF_Taenia_Hydatigera` | Fig S15; Table S14; `03_results_supplementary_notes.md` § The FnIII-like oncosphere-antigen family, its boundary, species distribution, and detection limit |
| 152 | 2 | `stable_OAF_Taenia_Echinococcus_Hydatigera` | Fig S15; Table S14; `03_results_supplementary_notes.md` § The FnIII-like oncosphere-antigen family, its boundary, species distribution, and detection limit |
| 153 | 33 | `stable_OAF_species_specific` | Fig S15; Table S14; `03_results_supplementary_notes.md` § The FnIII-like oncosphere-antigen family, its boundary, species distribution, and detection limit |
| 154 | 7 | `refclade_18K_runs_recovered` | Fig S15; Table S14; `03_results_supplementary_notes.md` § The FnIII-like oncosphere-antigen family, its boundary, species distribution, and detection limit |
| 155 | 92 | `refclade_18K_min_ufb` | Fig S15; Table S14; `03_results_supplementary_notes.md` § The FnIII-like oncosphere-antigen family, its boundary, species distribution, and detection limit |
| 156 | 0 | `stable_splits_with_EG95_EM95_tip` | Fig S15; Table S14; `03_results_supplementary_notes.md` § The FnIII-like oncosphere-antigen family, its boundary, species distribution, and detection limit |
| 157 | 27/77 (genes 19/42) | `taenia_cons_clear_counterpart_tsag` | Table 3C (selected named members); Table S21; Supplementary Results; `03_results_supplementary_notes.md` § The FnIII-like oncosphere-antigen family, its boundary, species distribution, and detection limit |
| 158 | 30/77 (genes 21/42) | `taenia_cons_clear_counterpart_tasi` | Table 3C (selected named members); Table S21; Supplementary Results; `03_results_supplementary_notes.md` § The FnIII-like oncosphere-antigen family, its boundary, species distribution, and detection limit |
| 159 | 35/77 (genes 27/42) | `taenia_cons_clear_counterpart_tmul` | Table 3C (selected named members); Table S21; Supplementary Results; `03_results_supplementary_notes.md` § The FnIII-like oncosphere-antigen family, its boundary, species distribution, and detection limit |
| 160 | 18 | `taenia_cons_clear_counterpart_all_three` | Table 3C (selected named members); Table S21; Supplementary Results; `03_results_supplementary_notes.md` § The FnIII-like oncosphere-antigen family, its boundary, species distribution, and detection limit |
| 161 | 60.8 (counterpart tsag\|TSAs00136g09227; n within 2 points 1) | `taenia_cons_TSOL18_unit_identity_tsag` | Table 3C (selected named members); Table S21; Supplementary Results; `03_results_supplementary_notes.md` § The FnIII-like oncosphere-antigen family, its boundary, species distribution, and detection limit |
| 162 | 62.9 (counterpart tasi\|TASs01640g12407; n within 2 points 2) | `taenia_cons_TSOL18_unit_identity_tasi` | Table 3C (selected named members); Table S21; Supplementary Results; `03_results_supplementary_notes.md` § The FnIII-like oncosphere-antigen family, its boundary, species distribution, and detection limit |
| 163 | 58.8 (counterpart tmul\|Tm5G011555; n within 2 points 11) | `taenia_cons_TSOL18_unit_identity_tmul` | Table 3C (selected named members); Table S21; Supplementary Results; `03_results_supplementary_notes.md` § The FnIII-like oncosphere-antigen family, its boundary, species distribution, and detection limit |
| 164 | 80.4 (counterpart tsag\|TSAs00460g11314; n within 2 points 1) | `taenia_cons_TSOL16A_unit_identity_tsag` | Table 3C (selected named members); Table S21; Supplementary Results; `03_results_supplementary_notes.md` § The FnIII-like oncosphere-antigen family, its boundary, species distribution, and detection limit |
| 165 | 80.4 (counterpart tasi\|TASs00273g09600; n within 2 points 1) | `taenia_cons_TSOL16A_unit_identity_tasi` | Table 3C (selected named members); Table S21; Supplementary Results; `03_results_supplementary_notes.md` § The FnIII-like oncosphere-antigen family, its boundary, species distribution, and detection limit |
| 166 | 82.5 (counterpart tmul\|Tm6G012419; n within 2 points 4) | `taenia_cons_TSOL16A_unit_identity_tmul` | Table 3C (selected named members); Table S21; Supplementary Results; `03_results_supplementary_notes.md` § The FnIII-like oncosphere-antigen family, its boundary, species distribution, and detection limit |
| 167 | 6.471 | `r2_recall_rate_ratio_median` | Fig 5B; Fig S16; Table S15; `03_results_supplementary_notes.md` § The FnIII-like oncosphere-antigen family, its boundary, species distribution, and detection limit |
| 168 | 20 | `r2_recall_rate_n_pairs` | Fig 5B; Fig S16; Table S15; `03_results_supplementary_notes.md` § The FnIII-like oncosphere-antigen family, its boundary, species distribution, and detection limit |
| 169 | 7 | `r2_recall_rate_n_species_pairs` | Fig 5B; Fig S16; Table S15; `03_results_supplementary_notes.md` § The FnIII-like oncosphere-antigen family, its boundary, species distribution, and detection limit |
| 170 | 2.39-18.61 | `r2_recall_rate_ratio_range` | Fig 5B; Fig S16; Table S15; `03_results_supplementary_notes.md` § The FnIII-like oncosphere-antigen family, its boundary, species distribution, and detection limit |
| 171 | 0.4-29 | `r2_recall_TaeHym_iqr_rates_pct` | Fig 5B; Fig S16; Table S15; `03_results_supplementary_notes.md` § The FnIII-like oncosphere-antigen family, its boundary, species distribution, and detection limit |
| 172 | 2 | `synteny_groups_OAF_in_ge2_genera_positional` | Fig 5C; Fig S17; Table S16; `03_results_supplementary_notes.md` § The FnIII-like oncosphere-antigen family, its boundary, species distribution, and detection limit |
| 173 | 0 | `synteny_groups_hydatigera_positional` | Fig 5C; Fig S17; Table S16; `03_results_supplementary_notes.md` § The FnIII-like oncosphere-antigen family, its boundary, species distribution, and detection limit |
| 174 | T. multiceps;T. saginata;T. solium | `SG001_taenia_species_positional` | Fig 5C; Fig S17; Table S16; `03_results_supplementary_notes.md` § The FnIII-like oncosphere-antigen family, its boundary, species distribution, and detection limit |
| 175 | 10-15 | `hmic_interval_anchors_range` | Fig 5C; Fig S17; Table S16; `03_results_supplementary_notes.md` § The FnIII-like oncosphere-antigen family, its boundary, species distribution, and detection limit |
| 176 | 140-604 | `hmic_interval_length_range_kb` | Fig 5C; Fig S17; Table S16; `03_results_supplementary_notes.md` § The FnIII-like oncosphere-antigen family, its boundary, species distribution, and detection limit |
| 177 | 13-60 | `hmic_interval_genes_range` | Fig 5C; Fig S17; Table S16; `03_results_supplementary_notes.md` § The FnIII-like oncosphere-antigen family, its boundary, species distribution, and detection limit |
| 178 | 11.1 | `hmic_interval_best_6frame_bits` | Fig 5C; Fig S17; Table S16; `03_results_supplementary_notes.md` § The FnIII-like oncosphere-antigen family, its boundary, species distribution, and detection limit |
| 179 | 34 | `outgroup_groups_positional_OAF_ge1_genus_hmic_n_bracketed` | Fig 5C; Fig S17; Table S16; `03_results_supplementary_notes.md` § The FnIII-like oncosphere-antigen family, its boundary, species distribution, and detection limit |
| 180 | 14 | `outgroup_groups_positional_OAF_ge1_genus_hmic_n_distinct_bracketed_intervals` | Fig 5C; Fig S17; Table S16; `03_results_supplementary_notes.md` § The FnIII-like oncosphere-antigen family, its boundary, species distribution, and detection limit |
| 181 | 0 | `outgroup_groups_positional_OAF_ge1_genus_hmic_bracketed_with_family_locus_any_class` | Fig 5C; Fig S17; Table S16; `03_results_supplementary_notes.md` § The FnIII-like oncosphere-antigen family, its boundary, species distribution, and detection limit |
| 182 | 22.1 | `outgroup_groups_positional_OAF_ge1_genus_hmic_max_6frame_bits_bracketed` | Fig 5C; Fig S17; Table S16; `03_results_supplementary_notes.md` § The FnIII-like oncosphere-antigen family, its boundary, species distribution, and detection limit |
| 183 | 4 | `oaf_models_fragment_flag__proven_by_transcript` | Fig 6C; Table 3A; Table S21; `03_results_supplementary_notes.md` § Gene models of the *T. solium* family complement |
| 184 | 1 | `oaf_models_fragment_flag__probable` | Fig 6C; Table 3A; Table S21; `03_results_supplementary_notes.md` § Gene models of the *T. solium* family complement |
| 185 | 2 | `oaf_models_fragment_flag__possible_contig_edge_only` | Fig 6C; Table 3A; Table S21; `03_results_supplementary_notes.md` § Gene models of the *T. solium* family complement |
| 186 | 33 | `oaf_canonical_small_antigen__tsol_wbps` | Fig 6C; Table 3A; Table S21; `03_results_supplementary_notes.md` § Gene models of the *T. solium* family complement |
| 187 | 29 | `oaf_canonical_small_antigen_excl_fragments__tsol_wbps` | Fig 6C; Table 3A; Table S21; `03_results_supplementary_notes.md` § Gene models of the *T. solium* family complement |
| 188 | 31 | `oaf_canonical_small_antigen_incl_completed__tsol_wbps` | Fig 6C; Table 3A; Table S21; `03_results_supplementary_notes.md` § Gene models of the *T. solium* family complement |
| 189 | 10 | `oaf_models_evidence_class_r2__RNA_supported_complete` | Fig 6C; Table 3A; Table S21; `03_results_supplementary_notes.md` § Gene models of the *T. solium* family complement |
| 190 | 6 | `oaf_models_evidence_class_r2__RNA_supported_partial` | Fig 6C; Table 3A; Table S21; `03_results_supplementary_notes.md` § Gene models of the *T. solium* family complement |
| 191 | 28 / 42 | `wpe_oaf_secreted_or_gpi` | Fig 6C; Table 3A; Table S21; `03_results_supplementary_notes.md` § Gene models of the *T. solium* family complement |
| 192 | 15 | `wpe_oaf_prediction__predicted_secreted_signal_peptide_no_TM_segment` | Fig 6C; Table 3A; Table S21; `03_results_supplementary_notes.md` § Gene models of the *T. solium* family complement |
| 193 | 13 | `wpe_oaf_prediction__predicted_GPI_anchored_signal_peptide_PredGPI_omega_site` | Fig 6C; Table 3A; Table S21; `03_results_supplementary_notes.md` § Gene models of the *T. solium* family complement |
| 194 | 3265 | `wpe_tsol18_curated_intron_unique_fragments` | Fig 6A; Table 3A–B; `03_results_supplementary_notes.md` § Gene models of the *T. solium* family complement |
| 195 | 1175/2089 | `egg_tsol18_junction_2394_2951_unique_rep1_rep2` | Fig 6A; Table 3A–B; `03_results_supplementary_notes.md` § Gene models of the *T. solium* family complement |
| 196 | 271 | `wpe_tsol18_intron1_unique_fragments` | Fig 6A; Table 3A–B; `03_results_supplementary_notes.md` § Gene models of the *T. solium* family complement |
| 197 | 2984-2986 | `wpe_tsol18_stop_codon` | Fig 6A; Table 3A–B; `03_results_supplementary_notes.md` § Gene models of the *T. solium* family complement |
| 198 | 4010 | `wpe_tsol18_utr_junction_major_unique_fragments` | Fig 6A; Table 3A–B; `03_results_supplementary_notes.md` § Gene models of the *T. solium* family complement |
| 199 | 440 | `wpe_tsol18_utr_junction_minor_unique_fragments` | Fig 6A; Table 3A–B; `03_results_supplementary_notes.md` § Gene models of the *T. solium* family complement |
| 200 | 5 | `wpe_tsol18_acceptor_shift_nt` | Fig 6A; Table 3A–B; `03_results_supplementary_notes.md` § Gene models of the *T. solium* family complement |
| 201 | 0 | `wpe_tsol18_wbps_intron_unique_fragments` | Fig 6A; Table 3A–B; `03_results_supplementary_notes.md` § Gene models of the *T. solium* family complement |
| 202 | 151 | `wpe_tsol18_wbps_length_aa` | Fig 6A; Table 3A–B; `03_results_supplementary_notes.md` § Gene models of the *T. solium* family complement |
| 203 | 2 | `wpe_l084_joined_gene_n_OAF_units` | Fig 6B; Fig S20; Table 3A–B; Table S21; `03_results_supplementary_notes.md` § Gene models of the *T. solium* family complement |
| 204 | OAF-gen-OAF | `wpe_l084_joined_gene_unit_order` | Fig 6B; Fig S20; Table 3A–B; Table S21; `03_results_supplementary_notes.md` § Gene models of the *T. solium* family complement |
| 205 | TsM_000120000 | `wpe_l084_gene` | Fig 6B; Fig S20; Table 3A–B; Table S21; `03_results_supplementary_notes.md` § Gene models of the *T. solium* family complement |
| 206 | r2:TsM_000120000:3prime_fragment_FnIII_tail | `wpe_l084_selected_model` | Fig 6B; Fig S20; Table 3A–B; Table S21; `03_results_supplementary_notes.md` § Gene models of the *T. solium* family complement |
| 207 | round2:fragment_of_gene_split_across_contigs | `wpe_l084_model_evidence_class` | Fig 6B; Fig S20; Table 3A–B; Table S21; `03_results_supplementary_notes.md` § Gene models of the *T. solium* family complement |
| 208 | TsM_000334200 | `wpe_l060_hybrid_gene` | Fig 6B; Fig S20; Table 3A–B; Table S21; `03_results_supplementary_notes.md` § Gene models of the *T. solium* family complement |
| 209 | 159 | `wpe_l060_hybrid_length_selected_aa` | Fig 6B; Fig S20; Table 3A–B; Table S21; `03_results_supplementary_notes.md` § Gene models of the *T. solium* family complement |
| 210 | predicted GPI-anchored (signal peptide + PredGPI omega site) | `wpe_l060_hybrid_prediction_selected` | Fig 6B; Fig S20; Table 3A–B; Table S21; `03_results_supplementary_notes.md` § Gene models of the *T. solium* family complement |
| 211 | 7351-7569: 280 unique fragments | `wpe_l060_hybrid_final_intron_fragments` | Fig 6B; Fig S20; Table 3A–B; Table S21; `03_results_supplementary_notes.md` § Gene models of the *T. solium* family complement |
| 212 | 5228-7035: 1 EST (0 outside the caveat library); 7351-7569: 3 EST (1 outside the caveat library) | `wpe_l060_hybrid_est_support` | Fig 6B; Fig S20; Table 3A–B; Table S21; `03_results_supplementary_notes.md` § Gene models of the *T. solium* family complement |
| 213 | identical to residues 1-180 of AF267124.1 (TSO45-4 gene record CDS (252 aa, two FnIII); identity 1.000 over 180 aa); vs the 4B transcript AF267119.1: 56 of 180 aa aligned | `wpe_TsM_001089500_identity` | Fig 6B; Fig S20; Table 3A–B; Table S21; `03_results_supplementary_notes.md` § Gene models of the *T. solium* family complement |
| 214 | 24 | `mixed_architecture_models_r2` | Table S22; `03_results_supplementary_notes.md` § Gene models of the *T. solium* family complement |
| 215 | 5 | `mixed_architecture_models_r2__verified` | Table S22; `03_results_supplementary_notes.md` § Gene models of the *T. solium* family complement |
| 216 | emul 1, tmul 4 | `mixed_architecture_models_r2__verified__by_tag` | Table S22; `03_results_supplementary_notes.md` § Gene models of the *T. solium* family complement |
| 217 | 0 | `mixed_n_contradicted_fused_models` | Table S22; `03_results_supplementary_notes.md` § Gene models of the *T. solium* family complement |
| 218 | 4 | `mixed_architecture_models_r2__partly` | Table S22; `03_results_supplementary_notes.md` § Gene models of the *T. solium* family complement |
| 219 | tsol_gb 2, tsol_wbps 2 | `mixed_architecture_models_r2__partly__by_tag` | Table S22; `03_results_supplementary_notes.md` § Gene models of the *T. solium* family complement |
| 220 | 15 | `mixed_architecture_models_r2__untested` | Table S22; `03_results_supplementary_notes.md` § Gene models of the *T. solium* family complement |
| 221 | tasi 6, tmul 1, tsag 6, tsol_gb 1, tsol_wbps 1 | `mixed_architecture_models_r2__untested__by_tag` | Table S22; `03_results_supplementary_notes.md` § Gene models of the *T. solium* family complement |
| 222 | 2.868 | `egg_utr_background_expected_spurious_utr_introns` | Fig 7A; Fig S21; Table 3B; Table S23; `03_results_supplementary_notes.md` § Stage of transcription in *T. solium* |
| 223 | 32 | `genome_egg_rna_evidence__spliced_replicated_strong` | Fig 7A; Fig S21; Table 3B; Table S23; `03_results_supplementary_notes.md` § Stage of transcription in *T. solium* |
| 224 | 231 | `genome_egg_rna_evidence__spliced_replicated` | Fig 7A; Fig S21; Table 3B; Table S23; `03_results_supplementary_notes.md` § Stage of transcription in *T. solium* |
| 225 | 623 | `genome_egg_rna_evidence__spliced_one_library` | Fig 7A; Fig S21; Table 3B; Table S23; `03_results_supplementary_notes.md` § Stage of transcription in *T. solium* |
| 226 | 1200 | `egg_tsol18_coding_introns_unique_rep1` | Fig 7A; Fig S21; Table 3B; Table S23; `03_results_supplementary_notes.md` § Stage of transcription in *T. solium* |
| 227 | 2334 | `egg_tsol18_coding_introns_unique_rep2` | Fig 7A; Fig S21; Table 3B; Table S23; `03_results_supplementary_notes.md` § Stage of transcription in *T. solium* |
| 228 | 1798 | `egg_tsol18_coding_plus_utr_unique_rep1` | Fig 7A; Fig S21; Table 3B; Table S23; `03_results_supplementary_notes.md` § Stage of transcription in *T. solium* |
| 229 | 3856 | `egg_tsol18_coding_plus_utr_unique_rep2` | Fig 7A; Fig S21; Table 3B; Table S23; `03_results_supplementary_notes.md` § Stage of transcription in *T. solium* |
| 230 | 6 | `egg_class_oaf42_new_spliced_replicated_strong` | Fig 7A; Fig S21; Table 3B; Table S23; `03_results_supplementary_notes.md` § Stage of transcription in *T. solium* |
| 231 | 5 / 41 | `oaf_egg_rna_evidence__spliced_replicated_strong` | Fig 7A; Fig S21; Table 3B; Table S23; `03_results_supplementary_notes.md` § Stage of transcription in *T. solium* |
| 232 | 2 | `egg_class_oaf42_new_spliced_replicated` | Fig 7A; Fig S21; Table 3B; Table S23; `03_results_supplementary_notes.md` § Stage of transcription in *T. solium* |
| 233 | 2 / 41 | `oaf_egg_rna_evidence__spliced_replicated` | Fig 7A; Fig S21; Table 3B; Table S23; `03_results_supplementary_notes.md` § Stage of transcription in *T. solium* |
| 234 | 1 | `egg_class_oaf42_new_spliced_one_library` | Fig 7A; Fig S21; Table 3B; Table S23; `03_results_supplementary_notes.md` § Stage of transcription in *T. solium* |
| 235 | 1 / 41 | `oaf_egg_rna_evidence__spliced_one_library` | Fig 7A; Fig S21; Table 3B; Table S23; `03_results_supplementary_notes.md` § Stage of transcription in *T. solium* |
| 236 | 29 | `egg_class_oaf42_new_no_spliced_read_multiexon` | Fig 7A; Fig S21; Table 3B; Table S23; `03_results_supplementary_notes.md` § Stage of transcription in *T. solium* |
| 237 | 4 | `egg_class_oaf42_new_not_assessable_single_exon` | Fig 7A; Fig S21; Table 3B; Table S23; `03_results_supplementary_notes.md` § Stage of transcription in *T. solium* |
| 238 | 5 | `egg_class_oaf42_new_coding_only_spliced_replicated_strong` | Fig 7A; Fig S21; Table 3B; Table S23; `03_results_supplementary_notes.md` § Stage of transcription in *T. solium* |
| 239 | 4 / 41 | `oaf_egg_rna_evidence_coding_only__spliced_replicated_strong` | Fig 7A; Fig S21; Table 3B; Table S23; `03_results_supplementary_notes.md` § Stage of transcription in *T. solium* |
| 240 | 1 | `egg_class_oaf42_new_coding_only_spliced_replicated` | Fig 7A; Fig S21; Table 3B; Table S23; `03_results_supplementary_notes.md` § Stage of transcription in *T. solium* |
| 241 | 1 / 41 | `oaf_egg_rna_evidence_coding_only__spliced_replicated` | Fig 7A; Fig S21; Table 3B; Table S23; `03_results_supplementary_notes.md` § Stage of transcription in *T. solium* |
| 242 | 3 | `egg_class_oaf42_new_coding_only_spliced_one_library` | Fig 7A; Fig S21; Table 3B; Table S23; `03_results_supplementary_notes.md` § Stage of transcription in *T. solium* |
| 243 | 3 / 41 | `oaf_egg_rna_evidence_coding_only__spliced_one_library` | Fig 7A; Fig S21; Table 3B; Table S23; `03_results_supplementary_notes.md` § Stage of transcription in *T. solium* |
| 244 | 5 / 275 | `wpe_l060_hybrid_final_intron_egg_libraries` | Fig 6B; Fig S20; Table 3A–B; Table S21; `03_results_supplementary_notes.md` § Stage of transcription in *T. solium* |
| 245 | 2 | `egg_tsol16a_utr_introns_unique_rep1` | Fig 7A; Fig S21; Table 3B; Table S23; `03_results_supplementary_notes.md` § Stage of transcription in *T. solium* |
| 246 | 183 | `egg_tsol16a_utr_introns_unique_rep2` | Fig 7A; Fig S21; Table 3B; Table S23; `03_results_supplementary_notes.md` § Stage of transcription in *T. solium* |
| 247 | 1 | `egg_tsol16a_coding_introns_unique_rep1` | Fig 7A; Fig S21; Table 3B; Table S23; `03_results_supplementary_notes.md` § Stage of transcription in *T. solium* |
| 248 | 0 | `egg_tsol16a_coding_introns_unique_rep2` | Fig 7A; Fig S21; Table 3B; Table S23; `03_results_supplementary_notes.md` § Stage of transcription in *T. solium* |
| 249 | 0 | `wpe_tso31_selected_model_spliced_fragments_35_libraries` | Table 3B; Table S23; `03_results_supplementary_notes.md` § Stage of transcription in *T. solium* |
| 250 | 18 | `egg_specific_calibrated_genes` | Fig 7A; Fig S21; Table 3B; Table S23; `03_results_supplementary_notes.md` § Stage of transcription in *T. solium* |
| 251 | 8 | `egg_specific_calibrated_secreted_gpi` | Fig 7A; Fig S21; Table 3B; Table S23; `03_results_supplementary_notes.md` § Stage of transcription in *T. solium* |
| 252 | 5 | `egg_specific_calibrated_secreted_gpi_oaf` | Fig 7A; Fig S21; Table 3B; Table S23; `03_results_supplementary_notes.md` § Stage of transcription in *T. solium* |
| 253 | named types 12/14 expressed genes oncosphere-enriched; divergent paralogues 27/50 | `xspecies_named_vs_divergent__tmul` | Fig 8; Fig S24; Table S25; `03_results_supplementary_notes.md` § Stage of transcription in other taeniids |
| 254 | 331 | `screen_taeniid_restricted_multicopy_root_ogs` | Fig S18; Table S17; `03_results_supplementary_notes.md` § Comparative context |
| 255 | 1/351 by taeniid copies; secretory 1/18 | `screen_oaf_superfamily_rank` | Fig S18; Table S17; `03_results_supplementary_notes.md` § Comparative context |
| 256 | 1/308 | `screen_oaf_superfamily_rank__clean` | Fig S18; Table S17; `03_results_supplementary_notes.md` § Comparative context |
| 257 | 1/15 | `screen_oaf_superfamily_rank__secretory_clean` | Fig S18; Table S17; `03_results_supplementary_notes.md` § Comparative context |
| 258 | OG0000088, OG0002748, OG0007978 | `screen_other_supported_secretory_groups` | Fig S18; Table S17; `03_results_supplementary_notes.md` § Comparative context |
| 259 | 1.6 (P74) | `oaf_size_matched_ratio_pctl__taeniidae_og__tsol_wbps` | Table S18; `03_results_supplementary_notes.md` § Comparative context |
| 260 | 2.69 (P92) | `oaf_size_matched_ratio_pctl__taeniidae_og__emul` | Table S18; `03_results_supplementary_notes.md` § Comparative context |
| 261 | 1.92 (P90) | `oaf_size_matched_ratio_pctl__taeniidae_og__egra` | Table S18; `03_results_supplementary_notes.md` § Comparative context |
| 262 | 6.12 (P98) | `oaf_size_matched_ratio_pctl__taeniidae_og__htae` | Table S18; `03_results_supplementary_notes.md` § Comparative context |
| 263 | 0.71 (P40) | `oaf_size_matched_ratio_pctl__root_og__emul` | Table S18; `03_results_supplementary_notes.md` § Comparative context |
| 264 | 356 | `adhesome_permissive` | Fig S19; Table S19; `03_results_supplementary_notes.md` § Comparative context |
| 265 | 168 | `adhesome_strict` | Fig S19; Table S19; `03_results_supplementary_notes.md` § Comparative context |
| 266 | 222.3-357.5 | `xspecies_layer__permissive__taeniidae_per_10k_range` | Fig S19; Table S19; `03_results_supplementary_notes.md` § Comparative context |
| 267 | 283.3 | `xspecies_layer__permissive__tsol_wbps_per_10k` | Fig S19; Table S19; `03_results_supplementary_notes.md` § Comparative context |
| 268 | 5/7 | `xspecies_layer__permissive__tsol_rank_among_taeniidae` | Fig S19; Table S19; `03_results_supplementary_notes.md` § Comparative context |
| 269 | 220.3-290.3 | `xspecies_layer__permissive__otherflat_per_10k_range__mlig_raw` | Fig S19; Table S19; `03_results_supplementary_notes.md` § Comparative context |
| 270 | 0.14 | `xspecies_layer__permissive__log2_taeniidae_vs_otherflat__mlig_raw` | Fig S19; Table S19; `03_results_supplementary_notes.md` § Comparative context |
| 271 | 0.07 | `xspecies_layer__permissive__log2_taeniidae_vs_otherflat__mlig_c95` | Fig S19; Table S19; `03_results_supplementary_notes.md` § Comparative context |
| 272 | 0.17 | `xspecies_layer__permissive__log2_taeniidae_vs_otherflat__mlig_excluded` | Fig S19; Table S19; `03_results_supplementary_notes.md` § Comparative context |
| 273 | 2-9 | `ctype_lectin_pfamonly_range__trematodes_cestodes` | Fig S19; Table S19; `03_results_supplementary_notes.md` § Comparative context |
| 274 | 24 | `ctype_lectin_pfamonly__gsal` | Fig S19; Table S19; `03_results_supplementary_notes.md` § Comparative context |
| 275 | 34 | `ctype_lectin_pfamonly__smed` | Fig S19; Table S19; `03_results_supplementary_notes.md` § Comparative context |
| 276 | 114-417 | `ctype_lectin_pfamonly_range__lophotrochozoans` | Fig S19; Table S19; `03_results_supplementary_notes.md` § Comparative context |
| 277 | 0 | `host_high_identity_full_length_n` | Fig S19; Table S19; `03_results_supplementary_notes.md` § Comparative context |
| 278 | 356 | `host_high_identity_full_length_genes_tested` | Fig S19; Table S19; `03_results_supplementary_notes.md` § Comparative context |
| 279 | 57.6 | `host_best_hit_identity_max_pct` | Fig S19; Table S19; `03_results_supplementary_notes.md` § Comparative context |
| 280 | 2/223 vs 120/7438 | `lineage_comparison_review_counts` | Fig S19; Table S19; `03_results_supplementary_notes.md` § Comparative context |
| 281 | 0.552 (95 % CI 0.066-2.062) | `lineage_comparison_review_or` | Fig S19; Table S19; `03_results_supplementary_notes.md` § Comparative context |
| 282 | 25 | `panel_gp50__tsol_wbps` | Fig 5A; Fig S19; Table S9; Table S20; `03_results_supplementary_notes.md` § Comparative context |
| 283 | 7-83 | `panel_gp50_range__Taeniidae` | Fig 5A; Fig S19; Table S9; Table S20; `03_results_supplementary_notes.md` § Comparative context |
| 284 | 41 | `panel_gp50__hmic` | Fig 5A; Fig S19; Table S9; Table S20; `03_results_supplementary_notes.md` § Comparative context |
| 285 | 0/10 | `panel_gp50_noncestode_sets_with_genes` | Fig 5A; Fig S19; Table S9; Table S20; `03_results_supplementary_notes.md` § Comparative context |
| 286 | 59 | `oaf_members__tsag` | Fig 5A; Fig S19; Table S9; Table S20; `03_results_supplementary_notes.md` § Comparative context |
| 287 | 71 | `oaf_members__tasi` | Fig 5A; Fig S19; Table S9; Table S20; `03_results_supplementary_notes.md` § Comparative context |
| 288 | 86 | `oaf_members__tmul` | Fig 5A; Fig S19; Table S9; Table S20; `03_results_supplementary_notes.md` § Comparative context |
| 289 | 11 | `panel_8kDa_antigen__tsol_wbps` | Fig 5A; Fig S19; Table S9; Table S20; `03_results_supplementary_notes.md` § Comparative context |
| 290 | 4-37 | `panel_8kDa_antigen_range__Taeniidae` | Fig 5A; Fig S19; Table S9; Table S20; `03_results_supplementary_notes.md` § Comparative context |
| 291 | 7 | `panel_8kDa_antigen__hmic` | Fig 5A; Fig S19; Table S9; Table S20; `03_results_supplementary_notes.md` § Comparative context |
| 292 | 0/10 | `panel_8kDa_antigen_noncestode_sets_with_genes` | Fig 5A; Fig S19; Table S9; Table S20; `03_results_supplementary_notes.md` § Comparative context |
| 293 | 38 | `panel_tetraspanin__tsol_wbps` | Fig 5A; Fig S19; Table S9; Table S20; `03_results_supplementary_notes.md` § Comparative context |
| 294 | 24-41 | `panel_tetraspanin_range__Taeniidae` | Fig 5A; Fig S19; Table S9; Table S20; `03_results_supplementary_notes.md` § Comparative context |
| 295 | 47 | `panel_tetraspanin__hmic` | Fig 5A; Fig S19; Table S9; Table S20; `03_results_supplementary_notes.md` § Comparative context |
| 296 | 10/10 | `panel_tetraspanin_noncestode_sets_with_genes` | Fig 5A; Fig S19; Table S9; Table S20; `03_results_supplementary_notes.md` § Comparative context |
| 297 | 240/249 | `locval_recall_pfam_genes__clean` | Table S12; `03_results_supplementary_notes.md` § Comparative context |
| 298 | 246/249 | `locval_recall_pfam_genes__hc` | Table S12; `03_results_supplementary_notes.md` § Comparative context |
| 299 | 96.3 % (155/161) | `locval_family_locus_precision` | Table S12; `03_results_supplementary_notes.md` § Comparative context |
| 300 | 6.3 % (196/3108) | `locval_library_vote_label_precision` | Table S12; `03_results_supplementary_notes.md` § Comparative context |
| 301 | 5232 | `loci__n_loci__tsol_hua` | Table S12; `03_results_supplementary_notes.md` § Comparative context |
| 302 | 5340 | `loci__n_loci__tsol_pun` | Table S12; `03_results_supplementary_notes.md` § Comparative context |
| 303 | 1069 | `loci__n_loci_high_confidence__tsol_hua` | Table S12; `03_results_supplementary_notes.md` § Comparative context |
| 304 | 1098 | `loci__n_loci_high_confidence__tsol_pun` | Table S12; `03_results_supplementary_notes.md` § Comparative context |
| 305 | 0 | `locval_crossasm_genome_absent__tsol_mex` | Table S12; `03_results_supplementary_notes.md` § Comparative context |
| 306 | 0 | `locval_crossasm_genome_absent__tsol_hua` | Table S12; `03_results_supplementary_notes.md` § Comparative context |
| 307 | 0 | `locval_crossasm_genome_absent__tsol_pun` | Table S12; `03_results_supplementary_notes.md` § Comparative context |
| 308 | 0 false high-confidence domain-confirmed loci in 20.0 Mb of control sequence; one-sided 95 % upper bound 18.3 per genome | `locval_negative_control_per_genome` | Table S12; `03_results_supplementary_notes.md` § Comparative context |
| 309 | 2.1–3.6 per Mb strict; 0.011–0.038 per kb (0.8–1.2× windows) vs 1.5–26 per kb collapsed | *(unkeyed; `[CHECK]` moved intact)* | Fig 4D; `03_results_supplementary_notes.md` § Copy numbers across antigen loci, genome-wide collapse, copy-level variants, and other *Taenia* species |
| 310 | 0 of 199,791 random intergenic GT–AG pairs | *(unkeyed; `[CHECK]` moved intact)* | Fig S21; Table S23; `03_results_supplementary_notes.md` § Stage of transcription in *T. solium* |
| 311 | TsM_000406700 (52/1,354; 248/3,887), TsM_000085200/TsM_000120000 (8/356; 16/611), TsM_000621200 (2/1; 5/104) | *(unkeyed; `[CHECK]` moved intact)* | Table 3B; Table S23; `03_results_supplementary_notes.md` § Stage of transcription in *T. solium* |
| 312 | OAF superfamily share 186/333; root-OG rank 9/331; N7-HOG rank 7/338 | *(unkeyed; `[CHECK]` moved intact)* | Fig S18; Table S17; `03_results_supplementary_notes.md` § Comparative context |
| 313 | GP50 per-species models: 83 (*T. saginata*), 75 (*T. asiatica*), 56 (*T. multiceps*) | *(unkeyed; `[CHECK]` moved intact)* | Fig S19; Table S20; `03_results_supplementary_notes.md` § Comparative context |
| 314 | `[OWNER]` sign-off note on WBPS19 novel loci without a gene model | *(marker; `[OWNER]` moved intact)* | Table S12; `03_results_supplementary_notes.md` § Comparative context |
