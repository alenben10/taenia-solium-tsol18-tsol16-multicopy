# Figure inputs handover (data side) - final integration, round 2

For the figure team. Written by the final-integration lead; rendered by `workflow/11_integration/13_render_keyed_docs.py`
from `keyed_docs/FIGURE_INPUTS_HANDOVER.src.md` (every number below is a key of `results/integrated/key_numbers.tsv`,
resolved at render time). Membership: {{membership_freeze_id}} (`config/frozen/`; sets identical to freeze 1).
Data inputs under `results/` are stable from now on, except the locus layer (section 5).
The figure build, the legends lint and `figures/`, `tables/`, `workflow/18_figures/` are yours; nothing there was
rebuilt by the integration.

## 0. Edits already made under `workflow/18_figures/` by the integration (do not duplicate)
- `workflow/18_figures/inputs.tsv`, row `loci_validation`: path `results/loci/loci_validation/*.tsv` ->
  `results/loci_validation/*.tsv` (the folder is back at its tracked path). No other file under
  `workflow/18_figures/` or `figures/` was edited; `s323_abs_paths_module18.patch` was NOT applied (already obsolete).

## 1. Inputs that changed path, schema or meaning (old -> new)
| registry row / input | old | new |
|---|---|---|
| `loci_validation` | `results/loci/loci_validation/` | `results/loci_validation/` |
| `loci_join_summary` (`results/integrated/loci_join_summary.tsv`) | column `n_loci_adhesome_set` | `n_loci_domain_confirmed_set` (also `n_loci_domain_confirmed`, `..._set_novel`, `..._set_novel_te_pass`); rows for tsol_hua / tsol_pun are `pending_phase_B` until section 5 |
| master table locus columns | `locus_domain_family__<ds>`, `locus_in_adhesome_set__<ds>`, `locus_presence_seqplacement__<B>` | `locus_family__<ds>` + `locus_family_basis__<ds>`, `locus_in_domain_confirmed_set__<ds>`, `locus_presence__<B>` |
| `results/integrated/wbps_adhesome_set_loci.tsv` | current | retired -> `wbps_domain_confirmed_set_loci.tsv` (old file in `results/integrated/superseded_round1/`) |
| `key_numbers` | 1,029 keys, module 11 only | one table with the module key tables imported by reference (column `key_table`); statuses `pending_phase_B`, `superseded_basis`, `supplement_only`, `not_reported` must NOT be printed |
| `fragment_flags_freeze2` (was pending, no path) | - | `config/frozen/family_membership.tsv` columns `fragment_flag`, `fragment_partner_status`, `model_evidence_class_r2`, `protein_prediction_status_r2`, `canonical_small_antigen_r2`, `gene_level_*_r2`, `sp_gpi_topology_call_r2`, `mixed_architecture_*_r2`; loci: `family_loci_membership.tsv` (`gene_models_linked_r2`) |
| `kmer_spectrum` (was pending) | - | `results/read_based/r2_kmer_spectrum_histo.tsv`, `r2_kmer_spectrum_summary.tsv`, `r2_genomescope_fits.tsv`, `r2_genome_size_comparison.tsv` (tidy; render as is) |
| `stage_timing` (was pending) | - | `manifests/regeneration_timings.tsv` |
| `published_results_columns` (was pending) | - | `results/integrated/gene_models/family_member_table.tsv` columns `published_immunisation_result`, `published_localisation_stage` (+ references) and the conservation tables `results/conservation/named_antigens_conservation.tsv`, `conservation_table*.tsv` |
| family member table (Table 3) | `integer_copy_number_depth_and_allele_fraction` | `copy_number_joint_estimate_r2`; egg class `egg_rna_evidence_gene` -> `egg_rna_evidence_selected_model` (+ `class_coding_introns_only`; 12 egg columns appended) |
| Fig 6A family points | `results/expression/fig_egg_evidence_spliced_data.tsv` | `results/expression/fig_egg_evidence_selected_models_data.tsv` (`egg_spliced_coding_plus_utr_unique_rep1/2`, `egg_rna_evidence_selected_model`); plot TsM_000085200 / TsM_000120000 ONCE (one gene) |
| Fig 6B egg rows; Fig 5A / S14A arcs | per-intron table on WBPS19 introns | `results/expression/r2_egg_splice_selected_models.tsv`, `..._introns.tsv` (junctions 3007-3084 of TSOL18 and 5801-5879 of TSOL16A are `utr_3p`) |
| read target identifier | `UNIT|TSOL18_tandem_unit|...` | `UNIT|TSOL18_unit|...` - `workflow/18_figures/tables/t_copy_number.py:44` selects by the old prefix and finds 0 rows until changed |
| `af_depth_compatibility.tsv` | integer columns `best_N`, `compatible_N*` | removed (round-1 copy under `results/read_based/superseded_round1/`); use `r2_copy_number_supported_sets.tsv` |
| `r2_copy_number_supported_sets.tsv` variant label | 'four libraries (without GA IIx)' | 'depth of four libraries (without GA IIx), alleles of five' |
| Y69 / TSOL16B / TSO45 read counts (Fig 4C/D, Table S13, Table 3) | `published_variant_read_support.tsv` (round-1 rule: counts supplementary-only fragments; `_q0/_q20` are MAPQ, not base quality) | `results/read_based/r2_variant_counts_summary.tsv` columns `n_alt` / `total_ref_alt` = canonical rule (fragments, base quality >= 20, MAPQ >= 0, duplicates excluded, supplementary alignments ignored; `r2_variant_count_definition.tsv`); every other table carries a `count_definition` column |
| Fig S13 per-locus columns (T. multiceps 18K) | CDS-only rows (0.95) | locus-span rows (`r2_xsp_per_locus_feature_comparison.tsv`) |
| `kmer_copy_number_all_loci`, `xsp_copy_number` | registry expects columns `library, copies, ...` / `species_tag, target, copies_per_haploid_genome, ...` | the delivered tables have `run, estimate, interval_lo, interval_hi, null_lo, null_hi, ...` (`r2_kmer_copy_number_loci.tsv`) and `species, run, named_type, measure, estimate, null_lo, null_hi, ...` (`r2_xsp_named_type_copy_number.tsv`): adapt the registry rows |
| `isolate_genotypes.tsv`, `variants_family_loci.tsv`, `psv_vs_depth.tsv` | built on the round-1 oncA-like list | rebuilt on freeze 2 (623 rows; values of printed keys unchanged) |
| `results/orthology/expansions.tsv`, `tsol_gene_orthology.tsv` | CAFE p columns | removed (originals in `results/orthology/superseded_r2_pvalues/`) |
| round-1 read notes | `results/read_based/depth_headlines.md`, `variants_family_headlines.md`, `fig_read_variants_caption.md` | moved to `superseded_round1/`; use `SUMMARY.md` and `r2_*_headlines.md` |

## 2. The read team's superseded files against the registry
`reviews/round2/implementation/final_integration_parts/reads_superseded_vs_figure_inputs.tsv` (one row per registry
row that points at a superseded / corrected / renamed read file, with the replacement); register
`results/read_based/r2_superseded_files.tsv`. New tables not yet registered: `r2_genome_size_comparison.tsv`,
`r2_tsa18_evidence_table.tsv` (Table S13/S15: two published TSA18 forms x two libraries x two methods, with
`count_definition` and legend text), `r2_xsp_per_locus_feature_comparison.tsv`, `r2_positive_control_verdict.tsv`,
`r2_variant_count_reconciliation.tsv`, `results/structure/r2_key_numbers.tsv`,
`results/expression/r2_egg_splice_key_numbers.tsv`.

## 3. Canonical keys for the numbers figures and tables print
| item (review id) | key(s) | value now |
|---|---|---|
| TSOL18 headline sentence, both halves together (S-001, S-002; ruling 10) | `r2read_headline_tsol18_copy_number` | {{r2read_headline_tsol18_copy_number}} |
| (a) joint estimate, read depth + Y69 read fraction, five libraries - the estimate quoted in the text | `r2read_jl__TSOL18_unit_body__depth_allele_fraction_five_libraries__continuous_N` / `__supported_set` | {{r2read_jl__TSOL18_unit_body__depth_allele_fraction_five_libraries__continuous_N}}; set {{r2read_jl__TSOL18_unit_body__depth_allele_fraction_five_libraries__supported_set}} |
| (b) joint estimate, read depth only, five libraries | `r2read_jl__TSOL18_unit_body__depth_five_libraries__continuous_N` | {{r2read_jl__TSOL18_unit_body__depth_five_libraries__continuous_N}} |
| (c) joint estimate, mapping-free 25-mers, three Illumina libraries | `r2read_jl__TSOL18_unit_body__k_mers_three_Illumina_libraries__continuous_N` / `__supported_set` | {{r2read_jl__TSOL18_unit_body__k_mers_three_Illumina_libraries__continuous_N}}; set {{r2read_jl__TSOL18_unit_body__k_mers_three_Illumina_libraries__supported_set}} |
| (c') 25-mers, two Illumina libraries without GA IIx | `r2read_jl__TSOL18_unit_body__k_mers_two_Illumina_libraries_without_GA_IIx__continuous_N` / `__supported_set` | {{r2read_jl__TSOL18_unit_body__k_mers_two_Illumina_libraries_without_GA_IIx__continuous_N}}; set {{r2read_jl__TSOL18_unit_body__k_mers_two_Illumina_libraries_without_GA_IIx__supported_set}} |
| arrangement sentence | `r2read_headline_tsol18_arrangement` | (text key) |
| genome size (S-005; ruling 13) | `r2read_headline_genome_size`, `r2read_headline_genome_size_genomescope2_Mb` | {{r2read_headline_genome_size}}; GenomeScope2 {{r2read_headline_genome_size_genomescope2_Mb}} Mb - delete "not checked against a k-mer spectrum" from Table 2 and the Fig S10 legend |
| Y69 counts per library (S-008) | `r2read_var_H69Y__<run>__alt_over_total` (canonical); `__noBQ`, `__mapq20`, `__dup_included` are labelled sensitivities | e.g. Peruvian mate-pair {{r2read_var_H69Y__SRR650708__alt_over_total}}; Peruvian genotype 2 {{r2read_var_H69Y__SRR644531__alt_over_total}} |
| T. multiceps 18K, reads per assembled copy (the 0.95 vs 0.79 item) | `r2read_xsp_tmul_18K_per_locus_span` (canonical), `r2read_xsp_tmul_18K_per_locus_CDS_only` (labelled) | {{r2read_xsp_tmul_18K_per_locus_span}} / {{r2read_xsp_tmul_18K_per_locus_CDS_only}} |
| cross-species control, Fig 4E / S13 (ruling 11) | `r2read_positive_control_tmul`, `r2read_headline_tmul_shortread_kmer_array_units`, `..._longread_depth_array_units`, `..._max_consecutive_HT_units`, `r2read_headline_xsp_libraries_per_species` | {{r2read_positive_control_tmul}}; {{r2read_headline_tmul_shortread_kmer_array_units}} (25-mers) vs {{r2read_headline_tmul_longread_depth_array_units}} (long-read depth); up to {{r2read_headline_tmul_max_consecutive_HT_units}} units on one molecule; libraries: {{r2read_headline_xsp_libraries_per_species}} |
| TSA18 negative result (S-053; ruling 12) | `r2read_headline_tsa18_forms`, `r2read_tsa18_evidence__<run>__form<A|B>__<mapping|kmer25>` | {{r2read_headline_tsa18_forms}} |
| egg evidence, TSOL18 (S-006) | `egg_tsol18_coding_introns_unique_rep1/2`, `egg_tsol18_coding_plus_utr_unique_rep1/2` | {{egg_tsol18_coding_introns_unique_rep1}} and {{egg_tsol18_coding_introns_unique_rep2}} on the coding introns of the curated model; {{egg_tsol18_coding_plus_utr_unique_rep1}} and {{egg_tsol18_coding_plus_utr_unique_rep2}} with its 3'-UTR intron |
| egg classes of OAF models (S-006) | `egg_class_oaf42_new_*` (per annotated model), `oaf_egg_rna_evidence__*` (distinct genes), `oaf_egg_rna_evidence_coding_only__*`, `egg_tsol16a_class_selected_model` | strong: {{egg_class_oaf42_new_spliced_replicated_strong}} models = {{oaf_egg_rna_evidence__spliced_replicated_strong}} genes; TSOL16A {{egg_tsol16a_class_selected_model}} |
| gene-model evidence of the OAF models (S-025) | `oaf_models_evidence_class_r2__<class>`, `oaf_models_fragment_flag__<flag>`, `oaf_distinct_genes_range` | of {{oaf_members__tsol_wbps}} models: RNA-supported complete {{oaf_models_evidence_class_r2__RNA_supported_complete}}, partial {{oaf_models_evidence_class_r2__RNA_supported_partial}}, homology only {{oaf_models_evidence_class_r2__homology_only}}, contradicted {{oaf_models_evidence_class_r2__contradicted}}, fragments {{oaf_models_evidence_class_r2__fragment_of_gene_split_across_contigs}}, single exon {{oaf_models_evidence_class_r2__single_exon_not_assessable}}; {{oaf_distinct_genes_range}} distinct genes |
| canonical small antigens | `oaf_canonical_small_antigen__tsol_wbps`, `..._excl_fragments__tsol_wbps` | {{oaf_canonical_small_antigen__tsol_wbps}} by annotated architecture; {{oaf_canonical_small_antigen_excl_fragments__tsol_wbps}} without proven / probable fragments (owner question open) |
| synteny groups with positional evidence in two genera | `synteny_groups_OAF_in_ge2_genera_positional` | {{synteny_groups_OAF_in_ge2_genera_positional}} |
| structure | `results/structure/r2_key_numbers.tsv` (all `r2_struct_*` / `struct_*` keys) | by key |

Legend facts: the T. hydatigena run SRR13396652 WAS used (haplotig test; S-020). The joint-estimate interval is a 95 %
profile-likelihood interval; "set" = integers within 1.92 log-likelihood units. Egg counts are sums over the
collapsed copies. The old 1,165 / 3,114 (WBPS19 introns) exist only as `egg_tsol18_wbps19_introns_unique_rep1/2`
with status `superseded_basis`.

## 4. Do NOT use
- any file under a `superseded*/` directory; `fig_copy_number_overview.*`, `tandem_junction_evidence.tsv`,
  `family_multimap_groups.tsv`, the family rows of `targets.tsv` / `gene_ratio_context.tsv` /
  `copy_number_cross_library.tsv` (round-0 list; see `r2_superseded_files.tsv`);
- removed keys: `tsol18_egg_spliced_fragments`, `readcn_tsol18_unit` ranges ending at the GA IIx value, every
  `*compatible_N*` / "best N" key, `read_h69y_noninterpretable_library`, `synteny = 3`, `parasite_specific_tier1*`,
  `lineage_enrichment_prespecified_*` (now `lineage_comparison_review_*`), `wpe_restored_*`,
  `xspecies_oaf_oncosphere_enriched__egra` (now `xspecies_oaf_expressed_activated_oncosphere__egra`); full list
  `results/integrated/key_numbers_removed.tsv`, value changes `key_numbers_changes.tsv`;
- the class value `tandem_unit` and the phrase "tandem array"; a single integer copy number; "0 of 701" for TSA18
  (exact counts are in the evidence table); per-family locus counts; any locus number of section 5 while pending;
- the label `TSO45-4B` for TsM_001089500 (seven rows of `figures/plan/*`, `figures/style/*`, `figures/DEVIATIONS.md`
  are still listed by `python -B workflow/repo_tools/check_outputs_consistency.py --strict`).

## 5. Locus layer (phase B finished 2026-12-13; migration applied)
Final: four assemblies on the fixed rule `bits63_43_supportv1_domainfamily_r2` (loci: WBPS {{loci__n_loci__tsol_wbps}},
Mexico {{loci__n_loci__tsol_mex}}, tsol_hua {{loci__n_loci__tsol_hua}}, tsol_pun {{loci__n_loci__tsol_pun}}). Table S23
input: `results/loci_next/table_S_locus_layer.tsv` (four rows), `assembly_summary.tsv`, `negctrl/negctrl_summary.tsv`
(quote `ub95_one_sided_per_genome_wbps19`), `crossasm/<ds>.locus_presence_matrix.tsv` (states present /
present_degraded / not_assessable only). Negative control: {{locval_negative_control}};
{{locval_negative_control_per_genome}}. Keys with status `requires_negctrl_review` (loci without a gene model) are
printed only together with that bound; counts of the unannotated Peruvian assemblies are not comparable with WBPS or
Mexico (`not_applicable_no_annotation`). The empty file `results/loci_next/r2_key_numbers.tsv.lock` is the writer's flock file (no process holds it; the table of
11:30 on 13 Dec is final): the Table S23 gate that treats it as "pending" can be opened.

## 6. Checks for your rebuild
`python -B workflow/11_integration/11_lint_summaries.py --docs figures/legends.md 'tables/*.md' --out-dir <DIR>`
(numbers lint over legends and table renderings; read-only), then
`python -B workflow/repo_tools/check_outputs_consistency.py --strict` (without `--exclude-prefix`).
