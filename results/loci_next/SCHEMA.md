# `results/loci_next/` -- table contract (SCHEMA)

Contract for every table under `results/loci_next/` and for `data/loci_next/<ds>/RULE.json`. Column lists, types and
observed values in section 3 are GENERATED from the real files (`workflow/04_loci_next/schema/make_schema.py`;
it fails on any undocumented column); meanings come from the writing code (`workflow/04_loci_next/export_fixed_rule.py`,
`locus_family.py`, `validate_loci.py`, `te_repeat_filter.py`, `loci_lib.py`, `annotate_loci.py`). Files that do not
exist yet are documented from their specification and marked **to be verified**. Re-run the generator after
`tsol_hua` / `tsol_pun` are added.

## 0. Files

| path (under `results/loci_next/` unless absolute) | one row = | status |
|---|---|---|
| `<ds>/<ds>.loci_final.tsv` | locus | tsol_wbps, tsol_mex now; tsol_hua, tsol_pun written tomorrow by the same code |
| `<ds>/<ds>.domain_confirmed_loci.tsv`, `.novel_loci.tsv` | locus (subsets of loci_final) | as above |
| `<ds>/<ds>.class_counts.tsv`, `.family_counts.tsv`, `.sensitivity_rules.tsv`, `.saturation.tsv`, `.positive_controls.tsv` | metric / family / rule / search metric / control | as above |
| `assembly_summary.tsv` | assembly | 2 rows now |
| `r2_key_numbers.tsv` (+ `.lock`, empty lock file) | key | now |
| `benchmark/*.tsv` | see 3.11 | WBPS only |
| `data/loci_next/<ds>/RULE.json` | (one JSON object) | tsol_wbps, tsol_mex |
| `data/loci_next/<ds>/rerun/loci_bits/<ds>.locus_protein.faa` (locus proteins; also `.locus_pfam.tsv`, `.chains.tsv`, `.loci.gff3`) | sequence / domain / chain | working files; NOT at `data/loci_next/<ds>/<ds>.locus_protein.faa` |
| `crossasm/<A>.locus_presence_matrix.tsv`, `crossasm/<A>__vs__<B>.summary.tsv`, `crossasm/calibration_same_isolate.tsv` | locus of A / summary cell / calibration cell | parallel agent; **to be verified** (section 5) |
| `saturation/saturation_stratified_bound.tsv` | stratum | parallel agent; **to be verified** (section 6) |
| `negctrl/negctrl_summary.tsv`, `negctrl_loci.tsv`, `negctrl_search_counts.tsv`, `negctrl_params_identity.tsv`, `negctrl_rule_identity.tsv`, `negctrl/README.md` | control x class / false locus / metric / field / file | written in phase B by `run_post_driver.sh` step negctrl (sections 3.13, 7) |
| `search_params_check.tsv` | compared search field | gate of `run_post_driver.sh` (3.13) |
| `table_S_locus_layer.tsv` | assembly | paper table, `make_table_s_locus_layer.py` (3.13) |
| `migration_preflight.tsv`, `migration_preflight_verdict.md` (`migration_apply_verdict.md` after apply) | test / verdict | step migrate (3.13) |
| `SUMMARY.md` | -- | `make_summary_r2.py` (section 8) |
| `join_loci_r2.patch`, `join_loci_r2.README.md` | -- | module-11 join contract (not applied) |

## 1. Rule id and how to verify it

| item | value / check |
|---|---|
| rule id | `bits63_43_supportv1_domainfamily_r2` |
| where it is defined | `workflow/04_loci_next/fixed_rule.json`, top-level key **`locus_rule_id`** (keys: `locus_rule_id`, `developed_on`, `anchor`, `member`, `chaining_and_loci`, `db_residues`, `support_clusters`, `high_confidence`, `family_assignment`, `te_filter`, `module10_rule_file`, `pfam_release`, `threads`, `frozen_at`, `rule_file_sha256`, `report_file_sha256_at_freeze`, `amendments`); prose `FIXED_RULE.md` |
| per locus | `loci_final.locus_rule_id` must be that single value in every row (also `domain_confirmed_loci`, `novel_loci`, `assembly_summary.locus_rule_id`) |
| per assembly | `data/loci_next/<ds>/RULE.json`: `locus_rule_id` equal AND `code_matches_fixed_rule == true` (`code_mismatches` empty); extra keys beyond fixed_rule.json: `dataset`, `written_at`, `input_hits_sha256`, `code_sha256_as_run`, `report_code_sha256`, `code_matches_fixed_rule`, `code_mismatches`, `tool_versions`, `input_hits_sha256_matches_production` |
| hc rule | `hc_rule` starts with `v1;` in every row |
| code | `python -B workflow/04_loci_next/rule_manifest.py check` (current rule-defining files vs `fixed_rule.json` sha256) |
| old-rule signature (must be absent) | columns `family`, `family_vote_frac`, `best_target_family`, `family_cluster`, `adhesome_set*`, `family_confirmed`, `family_domain_status`, `domain_family` |
| locus ids | NOT stable across rules, assemblies or re-derivations (numbered by position): join by `contig,start,end,strand` (+ `segments` overlap), never by `locus_id` across rules. Round-1 side tables (`results/loci_validation/*`, `data/search_validation/*`) use PRODUCTION-rule ids |

## 2. What a locus is and is not

| statement | basis (WBPS, fixed rule, clean loci unless stated) |
|---|---|
| A locus is one strand-specific cluster of chained translated-search alignments with >= 1 anchor HSP (>= 63 bits, >= 30 % id, >= 50 aa; members >= 43 bits): evidence that a protein-coding region homologous to library proteins lies there | `FIXED_RULE.md` §1 |
| It is not a gene and cannot count genes: 73/213 = 34.3 % of clean loci on truth genes overlap the CDS of >= 2 gene models (merge); 6/240 found truth genes are split over >= 2 loci | `results/loci_validation/bench_summary_tsol_wbps.md` (bits rows) |
| Boundaries are approximate: both gene ends within 30 nt for only 34.6 % of 133 one-to-one gene-locus pairs (median max-end error 99 nt) | same file |
| Short exons are often missed: exons < 90 nt recovered 47.4 % (163/344), FIRST exons < 90 nt 36.8 % (32/87). Hence no signal-peptide, TM-topology, N-terminus or full-length inference from loci or locus proteins | `results/loci_validation/bench_exon_recall_tsol_wbps_bits.tsv` |
| Family of a locus = the family confirmed by a domain on the locus's own translation (`family_locus`; Pfam GA route or the frozen module-10 unit rule), `family_unconfirmed` otherwise. The old vote label (`library_vote_*`) is not a family | `locus_family.py` |
| Families with InterPro-only or name-only routes (selectin, alpha_catulin, catenin, cam_named, lectin_other) can NEVER be confirmed on a locus; legacy rows (dystrophin, vimentin, ph_domain) are informational only (`non_adhesion_config_families_on_locus`) | `FIXED_RULE.md` §3 |
| Recall (240/249 Pfam-GA genes, clean loci) is measured on genes whose own proteins or close orthologues are in the library: an upper estimate | triage S3-09 |
| A locus missing in another assembly is not "absent": only the four-state cross-assembly rule can say `absent` (section 5) | `CROSS_ASSEMBLY.md` |

### Column roles and downstream rules

| role (column `role` in section 3) | columns | downstream use |
|---|---|---|
| **rule** = output of the fixed rule | `family_locus`, `family_locus_basis`, `families_on_locus`, `domain_confirmed`, `high_confidence`, `hc_fail_reasons`, `domain_confirmed_set` | the only family / set / class columns to report |
| TE = R1-30 filter evidence + verdict | `te_*`, `copy_number_*`, `orf_intact_over_domain`, `novel_locus_filter`, `te_filter_reasons`, `te_class` | verdict for loci without gene model |
| copies of the rule (identical values) | `high_confidence_v1`, `hc_fail_reasons_v1`, `domain_confirmed_set_v1`, `novel_support_v1` | prefer the unsuffixed column |
| *sens* = sensitivity | `high_confidence_v0/_v2`, `hc_fail_reasons_v0/_v2`, `novel_support_v0/_v2`, `domain_confirmed_set_v0/_v2`; non-fixed rows of `sensitivity_rules.tsv`; `*_bits_v0/_v2/_evalue_v*` keys | sensitivity rows only, never the reported value |
| **LEGACY** = old score-vote label | every `library_vote_*`, `library_best_target_family` | NEVER use as a family, never filter or count a set by it. Its only use inside the rule: hc's low-complexity excuse reads `library_vote_family_domain_confirmed` (rule v1, unchanged, `FIXED_RULE.md` §2) |
| per-family counts | `family_counts.tsv`, `assembly_summary.domain_confirmed_set_by_family`, keys `<short>_domain_confirmed_set_<family>` | internal QC only; the paper reports no per-family locus counts |

### `annotation_status` in assemblies without gene models

| assembly | gene models | `annotation_status` values |
|---|---|---|
| tsol_wbps | WBPS19 GFF3 | annotated / partially_annotated / novel |
| tsol_mex | GenBank GFF (11,854 gene features; sparser: more `novel` loci, not checked locus by locus) | annotated / partially_annotated / novel |
| tsol_hua, tsol_pun | none | `not_applicable_no_annotation` in every row; extra column `annotation_status_validate` = `novel` (validate_loci treats every locus as novel, so the novel-locus hc criteria -- >= 3 support clusters, no `te_domain` -- apply to ALL loci); `novel_loci.tsv` empty; every novel count in class/family counts, sensitivity rows and `assembly_summary` = `not_applicable_no_annotation`. Never derive "without gene model" for these assemblies |

Booleans are written `True`/`False`; empty cells are empty strings (read with `keep_default_na=False, na_values=[""]`).

## 3. Tables (generated from the files)

Role codes: key = key/coordinates; **rule** = fixed-rule output; evid = evidence/descriptive; *sens* = sensitivity;
**LEGACY** = old vote label; TE = TE/repeat filter; prov = provenance.

### 3.1 `<ds>/<ds>.loci_final.tsv` -- THE per-locus table

One row = one locus of one assembly under the fixed rule. Key: `locus_id` (unique within the file; join across files/rules by `contig,start,end,strand`). 130 columns, profiled from `results/loci_next/tsol_wbps/tsol_wbps.loci_final.tsv`, `results/loci_next/tsol_mex/tsol_mex.loci_final.tsv`, `results/loci_next/tsol_hua/tsol_hua.loci_final.tsv`, `results/loci_next/tsol_pun/tsol_pun.loci_final.tsv` (identical headers).

| column | type | values in the files | role | meaning |
|---|---|---|---|---|
| `locus_id` | str | text (6253 distinct) | key | locus id `L######`, numbered by position within this assembly and THIS rule (not stable across rules/assemblies: join by coordinates) |
| `contig` | str | text (8551 distinct) | key | contig/scaffold of the assembly |
| `start` | int | 1 .. 1785847 | key | 1-based start of the locus footprint (incl. introns) |
| `end` | int | 105 .. 1786457 | key | 1-based inclusive end of the footprint |
| `strand` | str | `+` \| `-` | key | strand |
| `length_nt` | int | 105 .. 65510 | evid | end - start + 1 |
| `contig_len` | int | 203 .. 1802680 | evid | contig length (nt) |
| `n_segments` | int | 1 .. 111 | evid | number of merged exon segments |
| `n_exons_best_chain` | int | 1 .. 111 | evid | HSPs (exons) in the best chain |
| `n_chains` | int | 1 .. 55888 | evid | chains (one per target x copy) in the locus |
| `n_supporting_targets` | int | 1 .. 13363 | evid | distinct library targets with a chain in the locus |
| `n_nonself_targets` | int | 0 .. 13353 | evid | of these, not T. solium (self set excluded) |
| `n_bridging_chains` | int | 0 .. 984 | evid | chains overlapping >= 2 tiles (over-merge guard; never define boundaries) |
| `best_target` | str | text (2783 distinct) | evid | best target by chained bits (accession) |
| `best_target_source` | str | `main` \| `self` | evid | database of the best target: main (c50 library) or self (T. solium set) |
| `best_target_description` | str | text (1665 distinct) | evid | description of the best target |
| `best_target_organism` | str | text (715 distinct) | evid | organism of the best target |
| `best_chain_bits` | int | 63 .. 14648 | evid | summed bit score of the best chain (used to pick the best locus per row in module 11) |
| `best_chain_evalue` | float | 0 .. 2.745e-08 | evid | best per-ORF MMseqs2 E-value of the best chain in its OWN database (not comparable across main/self) |
| `best_chain_tcov` | float | 0.0039 .. 1 | evid | chained target coverage of the best chain (union of target intervals / target length) |
| `best_chain_pident` | float | 23.99 .. 100 | evid | length-weighted identity of the best chain (%) |
| `best_pident` | float | 30 .. 100 | evid | best HSP identity over all chains (%) |
| `best_tcov` | float | 0.0039 .. 1 | evid | best chained target coverage over ALL chains/targets; the hc coverage criterion (>= 0.30) |
| `best_nonself_target` | str | text (2721 distinct); 5695 empty | evid | best non-self target (empty: self-only locus) |
| `best_nonself_bits` | int | 63 .. 14648; 5695 empty | evid | its chained bits |
| `library_vote_family` | str | text (30 distinct) | **LEGACY** | OLD score-vote label over the top-10 non-self targets (6.3 % precision): never a family |
| `library_vote_frac` | float | 0.1466 .. 1 | **LEGACY** | vote fraction of that label |
| `library_vote_basis` | str | `nonself` \| `self_only` | **LEGACY** | nonself / self_only vote |
| `library_best_target_family` | str | text (30 distinct); 5695 empty | **LEGACY** | config family of the best non-self target |
| `taxon_group_best` | str | text (11 distinct); 5695 empty | evid | taxon group of the best non-self target |
| `library_vote_distribution_topk` | str | text (3462 distinct) | **LEGACY** | label:fraction over the top-k targets |
| `library_vote_distribution_all` | str | text (3752 distinct) | **LEGACY** | label:fraction over all non-self targets |
| `lc_fraction` | float | 0 .. 1 | evid | fraction of the best chain's aligned residues in low-complexity windows |
| `low_complexity` | bool | True/False | evid | flag: lc_fraction >= 0.4 |
| `mito_contig` | bool | True/False | evid | flag: locus on a mitochondrial contig |
| `self_only` | bool | True/False | evid | flag: supported only by the T. solium self set |
| `frame_shift_or_stop` | bool | True/False | evid | flag: frameshift / in-frame stop evidence in a chain |
| `partial_at_contig_edge` | bool | True/False | evid | flag: within 2 kb of a contig end and the best target misses > 10 % on that side |
| `segments` | str | text (20725 distinct) | key | exon segments `s-e,s-e` (union of the HSP segments of the defining chains) |
| `best_chain_segments` | str | text (20708 distinct) | evid | exon segments of the best chain only |
| `dist_prev_same_strand` | int | -35781 .. 409799; 11479 empty | evid | distance to the previous same-strand locus (nt; negative = overlap; empty = none) |
| `dist_next_same_strand` | int | -35781 .. 409799; 11479 empty | evid | distance to the next same-strand locus |
| `n_loci_same_best_target` | int | 1 .. 1551 | evid | loci genome-wide sharing this best target (repeat_like input) |
| `repeat_like` | bool | True/False | evid | flag: best target is best target of >= 10 loci and covered < 20 % |
| `best_chain_best_hsp_bits` | int | 63 .. 2863 | evid | best single-HSP bit score in the best chain (>= 63 = anchor) |
| `best_chain_evalue_db` | str | `main` \| `self` | evid | database the best chain's E-value refers to (main/self) |
| `best_chain_evalue_std` | float | 0 .. 2.745e-08 | evid | same, standardised to the c50 search space (268,904,741 residues); the hc E criterion (<= 1e-20) |
| `best_nonself_best_hsp_bits` | int | 63 .. 2756; 5695 empty | evid | its best HSP bits |
| `best_nonself_evalue` | float | 0 .. 2.745e-08; 5695 empty | evid | its best E-value |
| `best_nonself_tcov` | float | 0.0039 .. 1; 5695 empty | evid | its chained target coverage |
| `n_nonself_clusters` | int | 0 .. 12999 | evid | distinct support clusters (50 % id / 0.8 cov) among non-self targets; support rule v1 needs >= 3 for novel loci |
| `n_nonself_taxon_groups` | int | 0 .. 13 | evid | distinct taxon groups among non-self targets (Cestoda and other Platyhelminthes separate) |
| `n_nonself_taxon_groups_platy_merged` | int | 0 .. 12 | evid | same with all Platyhelminthes as one group (support rule v2) |
| `n_nonself_platy_targets` | int | 0 .. 1025 | evid | non-self Platyhelminthes targets |
| `n_nonself_nonplaty_targets` | int | 0 .. 12742 | evid | non-self targets outside Platyhelminthes |
| `best_nonplaty_target` | str | text (2423 distinct); 7842 empty | evid | best target outside Platyhelminthes |
| `best_nonplaty_bits` | int | 63 .. 4232; 7842 empty | evid | its chained bits |
| `best_nonplaty_taxon_group` | str | text (9 distinct); 7842 empty | evid | its taxon group |
| `library_vote_family_cluster` | str | text (30 distinct) | **LEGACY** | same vote with one vote per support cluster |
| `library_vote_frac_cluster` | float | 0.1466 .. 1 | **LEGACY** | its fraction |
| `library_vote_distribution_topk_cluster` | str | text (3507 distinct) | **LEGACY** | its distribution |
| `region` | str | `all` \| `pilot` \| `rest` | evid | pilot (15 WBPS tuning contigs) / rest; `rest` for every locus of the other assemblies |
| `annotation_status` | str | `annotated` \| `not_applicable_no_annotation` \| `novel` \| `partially_annotated` | evid | vs the assembly's own gene models (annotate_loci): annotated (>= 50 % of aligned bases in same-strand CDS) / partially_annotated / novel; `not_applicable_no_annotation` for assemblies without gene models (tsol_hua, tsol_pun): there `novel` must not be inferred |
| `cds_overlap_frac` | float | 0 .. 1 | evid | fraction of aligned bases in same-strand CDS |
| `gene_ids` | str | text (6947 distinct); 15405 empty | evid | overlapping same-strand gene ids (`gene:<id>`, comma-separated) |
| `gene_cds_overlap_bp` | str | text (1921 distinct); 4833 empty | evid | CDS overlap (bp) per gene, same order |
| `n_genes_cds_overlap` | int | 0 .. 8 | evid | genes with CDS overlap |
| `genes_span_only` | str | text (183 distinct); 11783 empty | evid | genes overlapped only in intron/UTR |
| `antisense_genes` | str | text (356 distinct); 22127 empty | evid | opposite-strand genes with CDS overlap (novel antisense loci fail hc) |
| `clean` | bool | True/False | evid | not low_complexity / mito_contig / self_only / repeat_like |
| `pfam_architecture` | str | text (1982 distinct); 8771 empty | evid | GA-passing clan-resolved Pfam-A 39.0 domains on the locus protein (names, `;`) |
| `pfam_accessions` | str | text (1982 distinct); 8771 empty | evid | their accessions |
| `library_vote_family_domain_status` | str | `confirmed` \| `no_pfam_signature` \| `not_confirmed` | **LEGACY** | was the OLD label Pfam-confirmed on the locus: confirmed / not_confirmed / no_pfam_signature |
| `library_vote_family_domain_confirmed` | bool | True/False | **LEGACY** | old label confirmed (used ONLY by hc's low-complexity excuse, unchanged rule v1) |
| `library_vote_tier` | str | `core_adhesion` \| `ecm` \| `junction_cytoplasmic` \| `legacy_not_adhesion` \| `unassigned` | **LEGACY** | config tier of the old label |
| `te_domain` | bool | True/False | evid | a transposon Pfam domain on the locus protein (novel loci with it fail hc) |
| `novel_support_v0` | bool | True/False | *sens* | support rule v0 met (>= 3 non-self targets) |
| `hc_fail_reasons_v0` | str | text (86 distinct); 5143 empty | *sens* | hc failure reasons under support rule v0 (`;`) |
| `high_confidence_v0` | bool | True/False | *sens* | hc with support rule v0 (sensitivity) |
| `novel_support_v1` | bool | True/False | evid | support rule v1 met (>= 3 non-self support clusters) -- the fixed rule's support criterion |
| `hc_fail_reasons_v1` | str | text (86 distinct); 5102 empty | evid | hc failure reasons under v1 (= hc_fail_reasons) |
| `high_confidence_v1` | bool | True/False | evid | hc with support rule v1 (= high_confidence) |
| `novel_support_v2` | bool | True/False | *sens* | support rule v2 met (>= 2 taxon groups platy-merged and >= 1 non-platy target) |
| `hc_fail_reasons_v2` | str | text (75 distinct); 5215 empty | *sens* | hc failure reasons under v2 |
| `high_confidence_v2` | bool | True/False | *sens* | hc with support rule v2 (sensitivity) |
| `hc_fail_reasons` | str | text (86 distinct); 5102 empty | **rule** | reasons a locus is not high_confidence (empty = hc) |
| `high_confidence` | bool | True/False | **rule** | validate_loci hc_versions() rule v1: not mito_contig/self_only/repeat_like; not low_complexity unless the OLD label is Pfam-confirmed (library_vote_family_domain_confirmed); best_chain_evalue_std <= 1e-20; best_tcov >= 0.30; novel loci also >= 3 support clusters, no te_domain, not antisense (FIXED_RULE.md section 2) |
| `hc_rule` | str | text (1 distinct) | prov | text of the hc rule applied (starts with `v1;`) |
| `family_locus` | str | text (19 distinct) | **rule** | THE family of the locus: confirmed family of highest config precedence (config family id, or `oncA_like_fn3`), else `family_unconfirmed` |
| `family_locus_basis` | str | `none` \| `oaf_unit_rule` \| `oncA_like_unit_rule` \| `pfam_domain` | **rule** | route that confirmed family_locus: pfam_domain / oaf_unit_rule / oncA_like_unit_rule / none |
| `families_on_locus` | str | text (26 distinct); 21386 empty | **rule** | all families confirmed on the locus (`;`, precedence order; empty = none) |
| `domain_confirmed` | bool | True/False | **rule** | family_locus != family_unconfirmed |
| `family_locus_tier` | str | `core_adhesion` \| `ecm` \| `junction_cytoplasmic`; 21386 empty | evid | config tier of family_locus (empty if unconfirmed) |
| `fn3_unit_class` | str | `FnIII_ambiguous` \| `OAF_member` \| `OAF_oncA_mixed` \| `family_associated_noFnIII` \| `generic_FnIII` \| `none` \| `oncA_like` | evid | module-10 protein class of the locus protein (same-species reference units excluded): OAF_member / oncA_like / OAF_oncA_mixed / FnIII_ambiguous / generic_FnIII / family_associated_noFnIII / none |
| `fn3_unit_class_incl_same_species` | str | `FnIII_ambiguous` \| `OAF_member` \| `OAF_oncA_mixed` \| `family_associated_noFnIII` \| `generic_FnIII` \| `none` \| `oncA_like` | evid | same class with T. solium reference units included (diagnostic only) |
| `n_fn3_units` | int | 0 .. 26 | evid | FnIII-like units detected on the locus protein |
| `n_oaf_units` | int | 0, 1, 2 | evid | units assigned OAF (>= 1 -> taeniid_onco_antigen) |
| `n_oncA_like_units` | int | 0 .. 4 | evid | units assigned oncA-like |
| `best_oaf_unit_bits` | float | 42.2 .. 198; 22277 empty | evid | best OAF unit bits (floor 32) |
| `best_oaf_unit_margin` | float | 23.6 .. 182.3; 22277 empty | evid | its margin over the next class (>= 10) |
| `best_oncA_like_unit_bits` | float | 56.7 .. 191.3; 22397 empty | evid | best oncA-like unit bits |
| `best_oncA_like_unit_margin` | float | 30.1 .. 159.4; 22397 empty | evid | its margin |
| `best_family_unit_top_class` | str | `OAF` \| `oncA_like`; 22141 empty | evid | top class (OAF / oncA_like) of the best family-class unit, assigned or not (diagnostic) |
| `best_family_unit_bits` | float | 42.2 .. 198; 22141 empty | evid | its bits |
| `best_family_unit_margin` | float | 23.6 .. 182.3; 22141 empty | evid | its margin |
| `non_adhesion_config_families_on_locus` | str | `dystrophin` \| `ph_domain` \| `vimentin`; 22432 empty | evid | legacy_not_adhesion config rows with a Pfam on the locus (dystrophin, vimentin, ph_domain); informational, never confirm |
| `library_vote_agrees` | bool | True/False; 21386 empty | **LEGACY** | domain-confirmed loci: old label == family_locus (empty if unconfirmed) |
| `library_vote_family_confirmable_on_locus` | bool | True/False | **LEGACY** | old label is a family that CAN be confirmed on a locus (Pfam or unit route) |
| `domain_confirmed_set` | bool | True/False | **rule** | high_confidence AND domain_confirmed: THE adhesion-domain locus set (replaces adhesome_set) |
| `domain_confirmed_set_v0` | bool | True/False | *sens* | high_confidence_v0 AND domain_confirmed |
| `domain_confirmed_set_v1` | bool | True/False | evid | high_confidence_v1 AND domain_confirmed (= domain_confirmed_set) |
| `domain_confirmed_set_v2` | bool | True/False | *sens* | high_confidence_v2 AND domain_confirmed |
| `locus_rule_id` | str | `bits63_43_supportv1_domainfamily_r2` | prov | constant `bits63_43_supportv1_domainfamily_r2` (= fixed_rule.json `locus_rule_id`) |
| `te_strong_locus` | str | text (29 distinct); 22029 empty | TE | strong TE Pfam domains on the locus protein |
| `te_weak_locus` | str | `Asp_protease_2` \| `Chromo` \| `Exo_endo_phos` \| `HTH_psq` \| `RNase_H` \| `zf-CCHC`; 22498 empty | TE | weak (host-shared) TE Pfams on the locus; never fail alone |
| `te_strong_flank` | str | text (25 distinct); 22228 empty | TE | strong TE Pfams in the +-2 kb flanks (six frames, --cut_ga) |
| `te_weak_flank` | str | `Asp_protease_2` \| `Chromo` \| `Exo_endo_phos` \| `RNase_H` \| `zf-CCHC`; 22518 empty | TE | weak TE Pfams in the flanks |
| `te_target_frac` | float | 0 .. 1 | TE | fraction of the top-k targets with a strong TE Pfam or TE keyword |
| `te_targets_n` | int | 0 .. 10 | TE | number of such targets |
| `te_topk_n` | int | 1 .. 10 | TE | k (targets examined, <= 10) |
| `copy_number_50` | int | 0 .. 2428 | TE | genomic copies (blastn >= 80 % id over >= 50 % of the exonic query, own site excluded); filter: <= 3 |
| `copy_number_80` | int | 0 .. 2146 | TE | same over >= 80 % of the query |
| `te_filter_domain_present` | bool | True/False | TE | a non-TE Pfam domain exists on the locus for the intact-ORF check |
| `te_filter_domain_checked` | str | text (1231 distinct); 9224 empty | TE | that domain (family_locus domain preferred) |
| `orf_intact_over_domain` | bool | True/False | TE | no frameshift/stop over that domain |
| `rnaseq_support` | str (empty) | (empty); 22540 empty | TE | reserved for the expression team; empty |
| `te_class` | str | text (16 distinct) | TE | none or `+`-joined te_domain_locus / te_domain_flank / te_domain_targets / multicopy |
| `novel_locus_filter` | str | `fail` \| `pass` | TE | R1-30 TE/repeat filter verdict (pass/fail), computed for every locus, meaningful for loci without gene model |
| `te_filter_reasons` | str | text (32 distinct); 12324 empty | TE | failed criteria (`;`), e.g. no_pfam_domain (unit-route loci without a non-TE Pfam always fail it) |
| `annotation_status_validate` | str | `novel` | evid | ONLY in unannotated assemblies: validate_loci's internal value (`novel` for every locus, so the novel-locus hc criteria were applied to all loci); not an annotation statement |
| `annotation_status_validate` | str | `novel` | evid | NOT in the current files: added only for assemblies without gene models (tsol_hua, tsol_pun; locus_family.build_final(annotated=False)) -- ONLY in unannotated assemblies: validate_loci's internal value (`novel` for every locus, so the novel-locus hc criteria were applied to all loci); not an annotation statement |

### 3.2 `<ds>/<ds>.domain_confirmed_loci.tsv`

Rows of loci_final with `domain_confirmed` True (all of them, hc or not); a column subset of loci_final, same meanings. Key `locus_id`. Files: `results/loci_next/tsol_wbps/tsol_wbps.domain_confirmed_loci.tsv`, `results/loci_next/tsol_mex/tsol_mex.domain_confirmed_loci.tsv`, `results/loci_next/tsol_hua/tsol_hua.domain_confirmed_loci.tsv`, `results/loci_next/tsol_pun/tsol_pun.domain_confirmed_loci.tsv`.

| column | type | values in the files | role | meaning |
|---|---|---|---|---|
| `locus_id` | str | text (1074 distinct) | key | locus id `L######`, numbered by position within this assembly and THIS rule (not stable across rules/assemblies: join by coordinates) |
| `contig` | str | text (982 distinct) | key | contig/scaffold of the assembly |
| `start` | int | 1 .. 1697574 | key | 1-based start of the locus footprint (incl. introns) |
| `end` | int | 194 .. 1706130 | key | 1-based inclusive end of the footprint |
| `strand` | str | `+` \| `-` | key | strand |
| `length_nt` | int | 165 .. 62688 | evid | end - start + 1 |
| `segments` | str | text (1056 distinct) | key | exon segments `s-e,s-e` (union of the HSP segments of the defining chains) |
| `region` | str | `all` \| `pilot` \| `rest` | evid | pilot (15 WBPS tuning contigs) / rest; `rest` for every locus of the other assemblies |
| `annotation_status` | str | `annotated` \| `not_applicable_no_annotation` \| `novel` \| `partially_annotated` | evid | vs the assembly's own gene models (annotate_loci): annotated (>= 50 % of aligned bases in same-strand CDS) / partially_annotated / novel; `not_applicable_no_annotation` for assemblies without gene models (tsol_hua, tsol_pun): there `novel` must not be inferred |
| `gene_ids` | str | text (441 distinct); 707 empty | evid | overlapping same-strand gene ids (`gene:<id>`, comma-separated) |
| `antisense_genes` | str | text (18 distinct); 1136 empty | evid | opposite-strand genes with CDS overlap (novel antisense loci fail hc) |
| `family_locus` | str | text (18 distinct) | **rule** | THE family of the locus: confirmed family of highest config precedence (config family id, or `oncA_like_fn3`), else `family_unconfirmed` |
| `family_locus_basis` | str | `oaf_unit_rule` \| `oncA_like_unit_rule` \| `pfam_domain` | **rule** | route that confirmed family_locus: pfam_domain / oaf_unit_rule / oncA_like_unit_rule / none |
| `families_on_locus` | str | text (26 distinct) | **rule** | all families confirmed on the locus (`;`, precedence order; empty = none) |
| `domain_confirmed` | bool | True/False | **rule** | family_locus != family_unconfirmed |
| `fn3_unit_class` | str | `OAF_member` \| `OAF_oncA_mixed` \| `generic_FnIII` \| `none` \| `oncA_like` | evid | module-10 protein class of the locus protein (same-species reference units excluded): OAF_member / oncA_like / OAF_oncA_mixed / FnIII_ambiguous / generic_FnIII / family_associated_noFnIII / none |
| `n_oaf_units` | int | 0, 1, 2 | evid | units assigned OAF (>= 1 -> taeniid_onco_antigen) |
| `n_oncA_like_units` | int | 0 .. 4 | evid | units assigned oncA-like |
| `best_oaf_unit_bits` | float | 42.2 .. 198; 891 empty | evid | best OAF unit bits (floor 32) |
| `best_oaf_unit_margin` | float | 23.6 .. 182.3; 891 empty | evid | its margin over the next class (>= 10) |
| `best_oncA_like_unit_bits` | float | 56.7 .. 191.3; 1011 empty | evid | best oncA-like unit bits |
| `best_oncA_like_unit_margin` | float | 30.1 .. 159.4; 1011 empty | evid | its margin |
| `non_adhesion_config_families_on_locus` | str (empty) | (empty); 1154 empty | evid | legacy_not_adhesion config rows with a Pfam on the locus (dystrophin, vimentin, ph_domain); informational, never confirm |
| `pfam_architecture` | str | text (160 distinct); 247 empty | evid | GA-passing clan-resolved Pfam-A 39.0 domains on the locus protein (names, `;`) |
| `clean` | bool | True/False | evid | not low_complexity / mito_contig / self_only / repeat_like |
| `low_complexity` | bool | True/False | evid | flag: lc_fraction >= 0.4 |
| `mito_contig` | bool | True/False | evid | flag: locus on a mitochondrial contig |
| `self_only` | bool | True/False | evid | flag: supported only by the T. solium self set |
| `repeat_like` | bool | True/False | evid | flag: best target is best target of >= 10 loci and covered < 20 % |
| `frame_shift_or_stop` | bool | True/False | evid | flag: frameshift / in-frame stop evidence in a chain |
| `partial_at_contig_edge` | bool | True/False | evid | flag: within 2 kb of a contig end and the best target misses > 10 % on that side |
| `high_confidence` | bool | True/False | **rule** | validate_loci hc_versions() rule v1: not mito_contig/self_only/repeat_like; not low_complexity unless the OLD label is Pfam-confirmed (library_vote_family_domain_confirmed); best_chain_evalue_std <= 1e-20; best_tcov >= 0.30; novel loci also >= 3 support clusters, no te_domain, not antisense (FIXED_RULE.md section 2) |
| `hc_fail_reasons` | str | text (12 distinct); 947 empty | **rule** | reasons a locus is not high_confidence (empty = hc) |
| `domain_confirmed_set` | bool | True/False | **rule** | high_confidence AND domain_confirmed: THE adhesion-domain locus set (replaces adhesome_set) |
| `best_chain_bits` | int | 63 .. 14648 | evid | summed bit score of the best chain (used to pick the best locus per row in module 11) |
| `best_chain_evalue_std` | float | 0 .. 1.742e-10 | evid | same, standardised to the c50 search space (268,904,741 residues); the hc E criterion (<= 1e-20) |
| `best_tcov` | float | 0.1787 .. 1 | evid | best chained target coverage over ALL chains/targets; the hc coverage criterion (>= 0.30) |
| `n_nonself_targets` | int | 0 .. 13353 | evid | of these, not T. solium (self set excluded) |
| `n_nonself_clusters` | int | 0 .. 12999 | evid | distinct support clusters (50 % id / 0.8 cov) among non-self targets; support rule v1 needs >= 3 for novel loci |
| `best_target` | str | text (290 distinct) | evid | best target by chained bits (accession) |
| `best_target_description` | str | text (132 distinct) | evid | description of the best target |
| `library_vote_family` | str | text (18 distinct) | **LEGACY** | OLD score-vote label over the top-10 non-self targets (6.3 % precision): never a family |
| `library_vote_frac` | float | 0.5022 .. 1 | **LEGACY** | vote fraction of that label |
| `library_vote_agrees` | bool | True/False | **LEGACY** | domain-confirmed loci: old label == family_locus (empty if unconfirmed) |
| `te_domain` | bool | True/False | evid | a transposon Pfam domain on the locus protein (novel loci with it fail hc) |
| `te_class` | str | `multicopy` \| `none` \| `te_domain_locus` | TE | none or `+`-joined te_domain_locus / te_domain_flank / te_domain_targets / multicopy |
| `copy_number_50` | int | 0 .. 7 | TE | genomic copies (blastn >= 80 % id over >= 50 % of the exonic query, own site excluded); filter: <= 3 |
| `orf_intact_over_domain` | bool | True/False | TE | no frameshift/stop over that domain |
| `novel_locus_filter` | str | `fail` \| `pass` | TE | R1-30 TE/repeat filter verdict (pass/fail), computed for every locus, meaningful for loci without gene model |
| `te_filter_reasons` | str | `multicopy` \| `multicopy;no_pfam_domain` \| `no_pfam_domain` \| `orf_not_intact_over_domain` \| `te_domain_locus`; 766 empty | TE | failed criteria (`;`), e.g. no_pfam_domain (unit-route loci without a non-TE Pfam always fail it) |
| `locus_rule_id` | str | `bits63_43_supportv1_domainfamily_r2` | prov | constant `bits63_43_supportv1_domainfamily_r2` (= fixed_rule.json `locus_rule_id`) |

### 3.3 `<ds>/<ds>.novel_loci.tsv`

Domain-confirmed loci with `annotation_status == novel` (annotated assemblies only; header-only/empty for unannotated ones), sorted domain_confirmed_set first, then bits; column subset of loci_final. Key `locus_id`. Files: `results/loci_next/tsol_wbps/tsol_wbps.novel_loci.tsv`, `results/loci_next/tsol_mex/tsol_mex.novel_loci.tsv`, `results/loci_next/tsol_hua/tsol_hua.novel_loci.tsv`, `results/loci_next/tsol_pun/tsol_pun.novel_loci.tsv`.

| column | type | values in the files | role | meaning |
|---|---|---|---|---|
| `locus_id` | str | text (147 distinct) | key | locus id `L######`, numbered by position within this assembly and THIS rule (not stable across rules/assemblies: join by coordinates) |
| `contig` | str | text (133 distinct) | key | contig/scaffold of the assembly |
| `start` | int | 1 .. 1697574 | key | 1-based start of the locus footprint (incl. introns) |
| `end` | int | 194 .. 1706130 | key | 1-based inclusive end of the footprint |
| `strand` | str | `+` \| `-` | key | strand |
| `length_nt` | int | 165 .. 21681 | evid | end - start + 1 |
| `segments` | str | text (131 distinct) | key | exon segments `s-e,s-e` (union of the HSP segments of the defining chains) |
| `region` | str | `all` \| `pilot` \| `rest` | evid | pilot (15 WBPS tuning contigs) / rest; `rest` for every locus of the other assemblies |
| `annotation_status` | str | `novel` | evid | vs the assembly's own gene models (annotate_loci): annotated (>= 50 % of aligned bases in same-strand CDS) / partially_annotated / novel; `not_applicable_no_annotation` for assemblies without gene models (tsol_hua, tsol_pun): there `novel` must not be inferred |
| `gene_ids` | str (empty) | (empty); 147 empty | evid | overlapping same-strand gene ids (`gene:<id>`, comma-separated) |
| `antisense_genes` | str | `gene-TSMEX_002724`; 146 empty | evid | opposite-strand genes with CDS overlap (novel antisense loci fail hc) |
| `family_locus` | str | text (10 distinct) | **rule** | THE family of the locus: confirmed family of highest config precedence (config family id, or `oncA_like_fn3`), else `family_unconfirmed` |
| `family_locus_basis` | str | `oaf_unit_rule` \| `oncA_like_unit_rule` \| `pfam_domain` | **rule** | route that confirmed family_locus: pfam_domain / oaf_unit_rule / oncA_like_unit_rule / none |
| `families_on_locus` | str | text (12 distinct) | **rule** | all families confirmed on the locus (`;`, precedence order; empty = none) |
| `domain_confirmed` | bool | True/False | **rule** | family_locus != family_unconfirmed |
| `fn3_unit_class` | str | `OAF_member` \| `generic_FnIII` \| `none` \| `oncA_like` | evid | module-10 protein class of the locus protein (same-species reference units excluded): OAF_member / oncA_like / OAF_oncA_mixed / FnIII_ambiguous / generic_FnIII / family_associated_noFnIII / none |
| `n_oaf_units` | int | 0, 1, 2 | evid | units assigned OAF (>= 1 -> taeniid_onco_antigen) |
| `n_oncA_like_units` | int | 0, 1, 2 | evid | units assigned oncA-like |
| `best_oaf_unit_bits` | float | 42.2 .. 189.1; 76 empty | evid | best OAF unit bits (floor 32) |
| `best_oaf_unit_margin` | float | 23.6 .. 178.7; 76 empty | evid | its margin over the next class (>= 10) |
| `best_oncA_like_unit_bits` | float | 56.7 .. 181.7; 101 empty | evid | best oncA-like unit bits |
| `best_oncA_like_unit_margin` | float | 30.1 .. 159.4; 101 empty | evid | its margin |
| `non_adhesion_config_families_on_locus` | str (empty) | (empty); 147 empty | evid | legacy_not_adhesion config rows with a Pfam on the locus (dystrophin, vimentin, ph_domain); informational, never confirm |
| `pfam_architecture` | str | text (12 distinct); 90 empty | evid | GA-passing clan-resolved Pfam-A 39.0 domains on the locus protein (names, `;`) |
| `clean` | bool | True/False | evid | not low_complexity / mito_contig / self_only / repeat_like |
| `low_complexity` | bool | True/False | evid | flag: lc_fraction >= 0.4 |
| `mito_contig` | bool | True/False | evid | flag: locus on a mitochondrial contig |
| `self_only` | bool | True/False | evid | flag: supported only by the T. solium self set |
| `repeat_like` | bool | True/False | evid | flag: best target is best target of >= 10 loci and covered < 20 % |
| `frame_shift_or_stop` | bool | True/False | evid | flag: frameshift / in-frame stop evidence in a chain |
| `partial_at_contig_edge` | bool | True/False | evid | flag: within 2 kb of a contig end and the best target misses > 10 % on that side |
| `high_confidence` | bool | True/False | **rule** | validate_loci hc_versions() rule v1: not mito_contig/self_only/repeat_like; not low_complexity unless the OLD label is Pfam-confirmed (library_vote_family_domain_confirmed); best_chain_evalue_std <= 1e-20; best_tcov >= 0.30; novel loci also >= 3 support clusters, no te_domain, not antisense (FIXED_RULE.md section 2) |
| `hc_fail_reasons` | str | text (9 distinct); 61 empty | **rule** | reasons a locus is not high_confidence (empty = hc) |
| `domain_confirmed_set` | bool | True/False | **rule** | high_confidence AND domain_confirmed: THE adhesion-domain locus set (replaces adhesome_set) |
| `best_chain_bits` | int | 63 .. 5389 | evid | summed bit score of the best chain (used to pick the best locus per row in module 11) |
| `best_chain_evalue_std` | float | 0 .. 4.687e-11 | evid | same, standardised to the c50 search space (268,904,741 residues); the hc E criterion (<= 1e-20) |
| `best_tcov` | float | 0.1787 .. 1 | evid | best chained target coverage over ALL chains/targets; the hc coverage criterion (>= 0.30) |
| `n_nonself_targets` | int | 0 .. 1864 | evid | of these, not T. solium (self set excluded) |
| `n_nonself_clusters` | int | 0 .. 1839 | evid | distinct support clusters (50 % id / 0.8 cov) among non-self targets; support rule v1 needs >= 3 for novel loci |
| `best_target` | str | text (53 distinct) | evid | best target by chained bits (accession) |
| `best_target_description` | str | text (22 distinct) | evid | description of the best target |
| `library_vote_family` | str | text (9 distinct) | **LEGACY** | OLD score-vote label over the top-10 non-self targets (6.3 % precision): never a family |
| `library_vote_frac` | float | 0.6718 .. 1 | **LEGACY** | vote fraction of that label |
| `library_vote_agrees` | bool | True/False | **LEGACY** | domain-confirmed loci: old label == family_locus (empty if unconfirmed) |
| `te_domain` | bool | True/False | evid | a transposon Pfam domain on the locus protein (novel loci with it fail hc) |
| `te_class` | str | `multicopy` \| `none` | TE | none or `+`-joined te_domain_locus / te_domain_flank / te_domain_targets / multicopy |
| `copy_number_50` | int | 0 .. 7 | TE | genomic copies (blastn >= 80 % id over >= 50 % of the exonic query, own site excluded); filter: <= 3 |
| `orf_intact_over_domain` | bool | True/False | TE | no frameshift/stop over that domain |
| `novel_locus_filter` | str | `fail` \| `pass` | TE | R1-30 TE/repeat filter verdict (pass/fail), computed for every locus, meaningful for loci without gene model |
| `te_filter_reasons` | str | `multicopy;no_pfam_domain` \| `no_pfam_domain` \| `orf_not_intact_over_domain`; 46 empty | TE | failed criteria (`;`), e.g. no_pfam_domain (unit-route loci without a non-TE Pfam always fail it) |
| `locus_rule_id` | str | `bits63_43_supportv1_domainfamily_r2` | prov | constant `bits63_43_supportv1_domainfamily_r2` (= fixed_rule.json `locus_rule_id`) |
| `te_strong_locus` | str (empty) | (empty); 147 empty | TE | strong TE Pfam domains on the locus protein |
| `te_strong_flank` | str (empty) | (empty); 147 empty | TE | strong TE Pfams in the +-2 kb flanks (six frames, --cut_ga) |
| `te_target_frac` | int | 0 | TE | fraction of the top-k targets with a strong TE Pfam or TE keyword |
| `te_targets_n` | int | 0 | TE | number of such targets |
| `copy_number_80` | int | 0 .. 6 | TE | same over >= 80 % of the query |
| `te_filter_domain_checked` | str | text (9 distinct); 90 empty | TE | that domain (family_locus domain preferred) |
| `rnaseq_support` | str (empty) | (empty); 147 empty | TE | reserved for the expression team; empty |
| `best_nonself_target` | str | text (49 distinct); 18 empty | evid | best non-self target (empty: self-only locus) |
| `taxon_group_best` | str | `Platyhelminthes-Cestoda` \| `Platyhelminthes-other` \| `other non-metazoan eukaryote`; 18 empty | evid | taxon group of the best non-self target |
| `n_nonself_taxon_groups_platy_merged` | int | 0 .. 8 | evid | same with all Platyhelminthes as one group (support rule v2) |
| `n_nonself_nonplaty_targets` | int | 0 .. 1743 | evid | non-self targets outside Platyhelminthes |

### 3.4 `<ds>/<ds>.class_counts.tsv`

One row = one metric (`metric` unique): locus classes of the assembly (loci, clean, flags, annotation classes, hc v0/v1/v2, domain_confirmed, domain_confirmed_set, basis and unit-class counts, TE filter, old-vote agreement, hc-excuse sensitivity). `loci_basis_*`/`loci_fn3_unit_class_*` rows appear only for values present (WBPS 38 rows, Mexico 39). Files: `results/loci_next/tsol_wbps/tsol_wbps.class_counts.tsv`, `results/loci_next/tsol_mex/tsol_mex.class_counts.tsv`, `results/loci_next/tsol_hua/tsol_hua.class_counts.tsv`, `results/loci_next/tsol_pun/tsol_pun.class_counts.tsv`.

| column | type | values in the files | role | meaning |
|---|---|---|---|---|
| `metric` | str | text (40 distinct) | key | metric name (one row each) |
| `value` | str | text (112 distinct) | evid | value |
| `definition` | str | text (40 distinct) | evid | definition of the metric |

### 3.5 `<ds>/<ds>.family_counts.tsv`

One row = one `family_locus` value (+ `family_unconfirmed`). Key `dataset,family_locus`. INTERNAL QC: per-family locus counts are not reported in the paper and must not be copied into any summary. Files: `results/loci_next/tsol_wbps/tsol_wbps.family_counts.tsv`, `results/loci_next/tsol_mex/tsol_mex.family_counts.tsv`, `results/loci_next/tsol_hua/tsol_hua.family_counts.tsv`, `results/loci_next/tsol_pun/tsol_pun.family_counts.tsv`.

| column | type | values in the files | role | meaning |
|---|---|---|---|---|
| `dataset` | str | `tsol_hua` \| `tsol_mex` \| `tsol_pun` \| `tsol_wbps` | key | assembly id (tsol_wbps | tsol_mex | tsol_hua | tsol_pun) |
| `family_locus` | str | text (19 distinct) | evid | family_locus of those loci (comma list, same order) |
| `precedence` | float | 1 .. 26; 4 empty | evid | config precedence (oncA_like_fn3 = fn3 - 0.5; empty for family_unconfirmed) |
| `basis` | str | `none` \| `oaf_unit_rule` \| `oncA_like_unit_rule` \| `pfam_domain` | evid | family_locus_basis values of these loci |
| `n_loci` | int | 1 .. 5952 | evid | loci with this family_locus |
| `n_clean` | int | 1 .. 3540 | evid | of which clean |
| `n_hc` | int | 1 .. 1244 | evid | of which high_confidence |
| `n_domain_confirmed_set` | int | 0 .. 53 | evid | of which domain_confirmed_set |
| `n_novel` | str | text (13 distinct) | evid | of which novel (`not_applicable_no_annotation` for unannotated assemblies) |
| `n_domain_confirmed_set_novel` | str | text (8 distinct) | evid | domain_confirmed_set and novel |
| `n_domain_confirmed_set_novel_te_pass` | str | `0` \| `1` \| `2` \| `3` \| `8` \| `not_applicable_no_annotation` | evid | ... and passing the TE filter |
| `n_loci_with_family_on_locus` | int | 1 .. 80; 4 empty | evid | loci with this family anywhere in families_on_locus |
| `n_hc_with_family_on_locus` | int | 1 .. 67; 4 empty | evid | of which high_confidence |

### 3.6 `<ds>/<ds>.sensitivity_rules.tsv`

One row = one rule (key `dataset,rule`); the row with `is_fixed_rule` True is the fixed rule, all others are SENSITIVITY rows (production E-value anchors + v0 is the round-1 production rule). No `E-value + v1` row (E-value loci have no support clusters). Files: `results/loci_next/tsol_wbps/tsol_wbps.sensitivity_rules.tsv`, `results/loci_next/tsol_mex/tsol_mex.sensitivity_rules.tsv`, `results/loci_next/tsol_hua/tsol_hua.sensitivity_rules.tsv`, `results/loci_next/tsol_pun/tsol_pun.sensitivity_rules.tsv`.

| column | type | values in the files | role | meaning |
|---|---|---|---|---|
| `dataset` | str | `tsol_hua` \| `tsol_mex` \| `tsol_pun` \| `tsol_wbps` | key | assembly id (tsol_wbps | tsol_mex | tsol_hua | tsol_pun) |
| `rule` | str | text (5 distinct) | key | rule label (`fixed: bits63/43 + v1` is the fixed rule) |
| `anchor_mode` | str | `bits` \| `evalue` | evid | bits (fixed) / evalue (production per-ORF E <= 1e-10) |
| `support_rule` | str | `v0` \| `v1` \| `v2` | evid | v0 / v1 / v2 |
| `hc_evalue_column` | str | `best_chain_evalue` \| `best_chain_evalue_std` | evid | E-value column of the hc criterion |
| `is_fixed_rule` | bool | True/False | evid | True only for the fixed rule |
| `loci` | int | 5232 .. 6486 | evid | loci under that rule |
| `clean` | int | 3742 .. 3818 | evid | clean loci |
| `high_confidence` | int | 1069 .. 1500 | evid | high-confidence loci under that rule |
| `domain_confirmed` | int | 273 .. 306 | evid | domain-confirmed loci |
| `domain_confirmed_set` | int | 136 .. 247 | evid | high-confidence AND domain-confirmed loci under that rule |
| `novel` | str | `1957` \| `2148` \| `2731` \| `2956` \| `not_applicable_no_annotation` | evid | novel loci (not_applicable_no_annotation if unannotated) |
| `novel_hc` | str | text (9 distinct) | evid | novel high-confidence |
| `novel_domain_confirmed_set` | str | `22` \| `23` \| `39` \| `43` \| `5` \| `9` \| `not_applicable_no_annotation` | evid | novel domain_confirmed_set |

### 3.7 `<ds>/<ds>.saturation.tsv`

Long format, one row = one metric of one search run (key `search,metric`), copied from `data/search/<ds>_{c50,self}/*.saturation.tsv`; `value` is text (numbers and rule strings). Files: `results/loci_next/tsol_wbps/tsol_wbps.saturation.tsv`, `results/loci_next/tsol_mex/tsol_mex.saturation.tsv`, `results/loci_next/tsol_hua/tsol_hua.saturation.tsv`, `results/loci_next/tsol_pun/tsol_pun.saturation.tsv`.

| column | type | values in the files | role | meaning |
|---|---|---|---|---|
| `dataset` | str | `tsol_hua` \| `tsol_mex` \| `tsol_pun` \| `tsol_wbps` | key | assembly id (tsol_wbps | tsol_mex | tsol_hua | tsol_pun) |
| `search` | str | text (8 distinct) | key | search run `<ds>_c50` / `<ds>_self` |
| `metric` | str | text (18 distinct) | key | metric name (one row each) |
| `value` | str | text (54 distinct) | evid | value |
| `source_file` | str | text (8 distinct) | prov | file the value was read from |

### 3.8 `<ds>/<ds>.positive_controls.tsv`

One row = one control x method x reference (key `control,method,reference`). Multi-locus cells are comma lists in the order of `loci`. Files: `results/loci_next/tsol_wbps/tsol_wbps.positive_controls.tsv`, `results/loci_next/tsol_mex/tsol_mex.positive_controls.tsv`, `results/loci_next/tsol_hua/tsol_hua.positive_controls.tsv`, `results/loci_next/tsol_pun/tsol_pun.positive_controls.tsv`.

| column | type | values in the files | role | meaning |
|---|---|---|---|---|
| `dataset` | str | `tsol_hua` \| `tsol_mex` \| `tsol_pun` \| `tsol_wbps` | key | assembly id (tsol_wbps | tsol_mex | tsol_hua | tsol_pun) |
| `control` | str | `TSOL16` \| `TSOL18` \| `TSOL45 family` \| `Tso31` | key | TSOL18 / TSOL16 / TSOL45 family / Tso31 |
| `method` | str | `best_self_target` \| `gene_model` \| `module10_locus` | key | gene_model (WBPS gene, validate_loci controls) / module10_locus (curated module-10 locus of this assembly) / best_self_target (best-scoring chain to the control's UniProt entries) |
| `reference` | str | text (41 distinct) | evid | gene id, module-10 locus (type;completeness) or accession |
| `reference_coords` | str | text (49 distinct) | evid | coordinates of the reference / chain summary |
| `found` | bool | True/False | evid | >= 1 overlapping locus |
| `loci` | str | text (33 distinct); 1 empty | evid | overlapping loci (comma list) |
| `family_locus` | str | text (2 distinct); 1 empty | evid | family_locus of those loci (comma list, same order) |
| `family_locus_basis` | str | `oaf_unit_rule` \| `oaf_unit_rule,oaf_unit_rule`; 1 empty | evid | their basis |
| `fn3_unit_class` | str | `OAF_member` \| `OAF_member,OAF_member`; 1 empty | evid | their unit class |
| `high_confidence` | str | `False` \| `False,True` \| `True` \| `True,False` \| `True,True`; 1 empty | evid | high_confidence of those loci (comma list) |
| `clean` | str | `True` \| `True,True`; 1 empty | evid | clean flag of those loci (comma list) |
| `annotation_status` | str | text (7 distinct); 1 empty | evid | their annotation_status |
| `library_vote_family` | str | text (3 distinct); 1 empty | **LEGACY** | their old vote label (legacy information only) |
| `n_loci_with_chain` | int | 1 .. 10; 35 empty | evid | best_self_target rows: loci with any chain to the control |

### 3.9 `assembly_summary.tsv`

One row per assembly (key `dataset`; a re-run replaces its row). Not-applicable cells for unannotated assemblies hold `not_applicable_no_annotation`.

| column | type | values in the files | role | meaning |
|---|---|---|---|---|
| `dataset` | str | `tsol_hua` \| `tsol_mex` \| `tsol_pun` \| `tsol_wbps` | key | assembly id (tsol_wbps | tsol_mex | tsol_hua | tsol_pun) |
| `accession` | str | `GCA_001870725.1` \| `GCA_002082475.1` \| `GCA_002221735.1` \| `WBPS19 BioProject PRJNA170813` | evid | assembly accession |
| `assembly` | str | text (4 distinct) | evid | assembly label |
| `genome_size_bp` | int | 114435280, 116377769, 122393951, 129649264 | evid | size of the searched (FCS-cleaned) FASTA |
| `n_contigs` | int | 11237, 12834, 17126, 17275 | evid | contigs searched |
| `orfs_searched` | int | 2320762, 2362006, 2488792, 2643628 | evid | ORFs searched (c50) |
| `orfs_with_hit` | int | 22849, 23223, 24126, 25701 | evid | ORFs with >= 1 hit (c50) |
| `hsps_main` | int | 4423733, 4440344, 4487312, 4554641 | evid | HSPs vs c50 |
| `hsps_self` | int | 26303, 26811, 27461, 28936 | evid | HSPs vs self set |
| `anchor_hsps` | int | 850448, 857957, 868081, 890473 | evid | HSPs passing the anchor rule (main+self) |
| `member_hsps` | int | 3981036, 3997645, 4046253, 4109510 | evid | HSPs passing the member rule |
| `chains` | int | 763261, 771177, 778527, 797783 | evid | chains |
| `loci` | int | 5232, 5340, 5715, 6253 | **rule** | loci under the fixed rule |
| `loci_clean` | int | 3742, 3751, 3771, 3818 | **rule** | clean loci |
| `loci_hc_v1` | int | 1069, 1098, 1450, 1485 | **rule** | high_confidence loci |
| `domain_confirmed_loci` | int | 273, 287, 293, 301 | **rule** | domain_confirmed loci |
| `domain_confirmed_set` | int | 227, 235, 241, 244 | **rule** | domain_confirmed_set loci |
| `domain_confirmed_set_by_family` | str | text (4 distinct) | evid | `family:n;...` -- per-family counts: internal QC only, NOT for the paper (policy: no per-family locus counts) |
| `novel_loci` | str | `1957` \| `2731` \| `not_applicable_no_annotation` | **rule** | loci without gene model (not_applicable_no_annotation if unannotated) |
| `novel_loci_hc` | str | `128` \| `47` \| `not_applicable_no_annotation` | **rule** | of which hc |
| `novel_loci_domain_confirmed_set` | str | `22` \| `39` \| `not_applicable_no_annotation` | **rule** | of which domain_confirmed_set |
| `novel_loci_te_pass` | str | `237` \| `74` \| `not_applicable_no_annotation` | TE | novel loci passing the TE filter |
| `novel_loci_hc_te_pass` | str | `22` \| `63` \| `not_applicable_no_annotation` | TE | novel hc loci passing |
| `novel_loci_domain_confirmed_set_te_pass` | str | `11` \| `22` \| `not_applicable_no_annotation` | TE | novel domain_confirmed_set loci passing |
| `orfs_saturated` | int | 1464, 1489, 1516, 1657 | evid | pass-1 ORFs at the hit cap |
| `orfs_researched` | int | 1464, 1489, 1516, 1657 | evid | pass-2 ORFs re-searched uncapped |
| `max_hits_among_not_researched` | int | 1492 | evid | max hits of an ORF not re-searched |
| `deepest_accepted_rank_among_not_researched` | int | 1999 | evid | deepest accepted rank among those |
| `positive_controls_found` | str | text (1 distinct) | evid | `control:yes|no;...` (any method) |
| `wall_time_s` | int | 1298, 1355, 1445, 1664 | prov | re-derivation wall time (s, sum of steps) |
| `peak_rss_kb` | int | 2988636, 3175360, 3787544, 4602448 | prov | peak RSS (kB) |
| `locus_rule_id` | str | `bits63_43_supportv1_domainfamily_r2` | prov | rule id |
| `rule_json` | str | `data/loci_next/tsol_hua/RULE.json` \| `data/loci_next/tsol_mex/RULE.json` \| `data/loci_next/tsol_pun/RULE.json` \| `data/loci_next/tsol_wbps/RULE.json` | prov | path of RULE.json |
| `date` | str | `2026-12-12T14:43:12` \| `2026-12-12T14:43:46` \| `2026-12-13T07:25:21` \| `2026-12-13T07:47:59` | prov | export time |

### 3.10 `r2_key_numbers.tsv`

One row per key (`name` unique; upserted by `key_numbers.py`; other writers' rows kept). Names: `<short>_<metric>` per assembly (e.g. `wbps_domain_confirmed_set`, `mex_hc_bits_v0`); WBPS benchmark keys `family_precision_*`, `family_recall_*`, `curated_oaf_*`. Keys `<short>_domain_confirmed_set_<family>` are per-family counts: internal only (paper policy). Keys with `bits_v0|bits_v2|evalue_v0|evalue_v2` and `loci_evalue_anchors` are SENSITIVITY values.

| column | type | values in the files | role | meaning |
|---|---|---|---|---|
| `name` | str | text (465 distinct) | key | key `<short>_<metric>` (short = wbps/mex/hua/pun; benchmark keys without prefix are WBPS) |
| `value` | float | 0 .. 1.29649e+08 | evid | value |
| `definition` | str | text (461 distinct) | evid | definition of the metric |
| `source_file` | str | text (40 distinct) | prov | file the value was read from |

### 3.11 `benchmark/*.tsv` (WBPS only; report tables of `validation/benchmark_*.py`)

Pivot tables: columns named after a group (e.g. `OAF(taeniid_onco_antigen)`) hold counts. `bench_curated_family_unconfirmed_reasons_tsol_wbps.tsv` is header-only (no unconfirmed curated loci).

**`benchmark/bench_curated_family_confusion_tsol_wbps.tsv`**

| column | type | values in the files | role | meaning |
|---|---|---|---|---|
| `module10_class` | str | `OAF_member` | key | module-10 gene/locus class (frozen membership) |
| `OAF(taeniid_onco_antigen)` | int | 50 | evid | count whose locus family_locus is taeniid_onco_antigen (OAF unit) |

**`benchmark/bench_curated_family_detail_tsol_wbps.tsv`**

| column | type | values in the files | role | meaning |
|---|---|---|---|---|
| `curated_locus` | str | text (71 distinct) | key | module-10 curated locus `<tag>:L###` |
| `locus_set` | str | `all` \| `clean` \| `hc_v1` | key | all / clean / hc_v1 loci |
| `region` | str | `pilot` \| `rest` | key | pilot / rest / all |
| `completeness` | str | `ORF_fragment` \| `complete` \| `disrupted` \| `incomplete_alignment` \| `partial_contig_edge` | evid | module-10 completeness of the curated locus |
| `model_tier` | str | `complete_ORF_homology_model` \| `curated_cDNA_supported` \| `fragment` \| `partial_or_unresolved` | evid | module-10 model tier |
| `named_type` | str | `16K` \| `18K` \| `45W_d1` \| `45W_d2` \| `Tso31_d2` \| `divergent_unnamed`; 15 empty | evid | named antigen type (18K, 16K, 45W_d1, ...) |
| `module10_class` | str | `OAF_member` \| `family_associated_noFnIII` | key | module-10 gene/locus class (frozen membership) |
| `curated_protein_aa` | int | 40 .. 418 | evid | curated protein length (aa) |
| `found` | bool | True/False | evid | found by >= 1 locus (count in summary tables) |
| `mapping` | str | `1:1` \| `merged` \| `none` \| `split` \| `split+merged` | evid | curated-to-locus relation 1:1 / split / merged / split+merged / none |
| `loci` | str | text (50 distinct); 99 empty | evid | overlapping loci |
| `locus_protein_aa` | str | text (42 distinct); 99 empty | evid | locus protein length(s) (aa) |
| `family_locus` | str | text (2 distinct); 99 empty | evid | family_locus of the locus/loci (or column value of the confusion table) |
| `family_locus_basis` | str | `oaf_unit_rule` \| `oaf_unit_rule,oaf_unit_rule`; 99 empty | evid | basis |
| `fn3_unit_class` | str | `OAF_member` \| `OAF_member,OAF_member` \| `OAF_oncA_mixed`; 99 empty | evid | unit class |
| `fn3_unit_class_incl_same_species` | str | `OAF_member` \| `OAF_member,OAF_member` \| `OAF_oncA_mixed`; 99 empty | evid | unit class incl. same-species references |
| `n_oaf_units` | str | `1` \| `1,1` \| `2` \| `2,1`; 99 empty | evid | OAF units |
| `best_family_unit` | str | text (50 distinct); 99 empty | evid | best family-class unit `class:bits/margin` |
| `new_group` | str | `OAF(taeniid_onco_antigen)` \| `not_found` | evid | new label group |
| `old_label` | str | text (4 distinct); 99 empty | **LEGACY** | old vote label (legacy comparison) |
| `old_group` | str | `fn3` \| `not_found` \| `taeniid_onco_antigen` | evid | old vote label group of the locus |
| `why_unconfirmed` | str (empty) | (empty); 213 empty | evid | reason a found curated locus is not confirmed (empty: none) |
| `locus_hc_v1` | str | `False` \| `True` \| `True,True`; 99 empty | evid | hc of the locus/loci |
| `locus_clean` | str | `False` \| `True` \| `True,True`; 99 empty | evid | clean flag of the locus/loci |

**`benchmark/bench_curated_family_old_vs_new_tsol_wbps.tsv`**

| column | type | values in the files | role | meaning |
|---|---|---|---|---|
| `module10_class` | str | `OAF_member` | key | module-10 gene/locus class (frozen membership) |
| `old_group` | str | `fn3` \| `taeniid_onco_antigen` | evid | old vote label group of the locus |
| `OAF(taeniid_onco_antigen)` | int | 12, 38 | evid | count whose locus family_locus is taeniid_onco_antigen (OAF unit) |

**`benchmark/bench_curated_family_summary_tsol_wbps.tsv`**

| column | type | values in the files | role | meaning |
|---|---|---|---|---|
| `locus_set` | str | `all` \| `clean` \| `hc_v1` | key | all / clean / hc_v1 loci |
| `n_curated` | int | 71 | evid | curated OAF loci |
| `found` | int | 23, 41, 50 | evid | found by >= 1 locus (count in summary tables) |
| `old_taeniid_onco_antigen` | int | 6, 11, 12 | **LEGACY** | found loci whose old label was taeniid_onco_antigen |
| `old_fn3` | int | 17, 30, 38 | **LEGACY** | found loci whose old label was fn3 |
| `new_OAF(taeniid_onco_antigen)` | int | 23, 41, 50 | evid | found loci with family_locus taeniid_onco_antigen |

**`benchmark/bench_curated_family_unconfirmed_reasons_tsol_wbps.tsv`**

| column | type | values in the files | role | meaning |
|---|---|---|---|---|
| `reason` | str (empty) | (empty) | key | reason (empty table = no unconfirmed curated loci) |
| `n_curated_loci` | str (empty) | (empty) | evid | count |

**`benchmark/bench_curated_family_unitclass_tsol_wbps.tsv`**

| column | type | values in the files | role | meaning |
|---|---|---|---|---|
| `module10_class` | str | `OAF_member` | key | module-10 gene/locus class (frozen membership) |
| `OAF_member` | int | 46 | evid | count with locus unit class OAF_member |
| `OAF_member,OAF_member` | int | 2 | evid | count split over two OAF_member loci |
| `OAF_oncA_mixed` | int | 2 | evid | count with locus unit class OAF_oncA_mixed |

**`benchmark/bench_family_confusion_domain_tsol_wbps.tsv`**

| column | type | values in the files | role | meaning |
|---|---|---|---|---|
| `gene_primary_family` | str | text (17 distinct) | key | primary family of the Pfam-GA truth gene |
| `family_locus` | str | text (20 distinct) | evid | family_locus of the locus/loci (or column value of the confusion table) |
| `n_truth_genes` | int | 1 .. 50 | evid | truth genes |
| `agree` | bool | True/False | evid | family_locus == gene primary family |

**`benchmark/bench_family_precision_tsol_wbps.tsv`**

| column | type | values in the files | role | meaning |
|---|---|---|---|---|
| `loci_rule` | str | `fixed_rule(bits63_43)` \| `production_rule(evalue)` | key | fixed_rule(bits63_43) / production_rule(evalue) loci |
| `measure` | str | `domain_family_locus` \| `old_library_vote` | key | domain_family_locus (new label) / old_library_vote |
| `locus_set` | str | `all` \| `clean` \| `hc_v1` | key | all / clean / hc_v1 loci |
| `region` | str | `all` | key | pilot / rest / all |
| `family` | str | text (22 distinct) | key | family (or ALL / ALL_pfam_defined) |
| `n_annotated_loci` | int | 1 .. 3270 | evid | annotated loci with that label (denominator) |
| `gene_has_family_pfam_strict` | int | 0 .. 205 | evid | of which the gene model carries the family's Pfam (strict) |
| `gene_has_family_pfam_lenient` | int | 0 .. 210 | evid | lenient match |
| `family_precision_strict` | float | 0 .. 1 | evid | strict precision |
| `family_precision_lenient` | float | 0 .. 1 | evid | lenient precision |
| `label_column` | str | `family_locus` \| `library_vote_family` | evid | column evaluated (family_locus / library_vote_family) |
| `note` | str | text (2 distinct) | evid | caveat (new label = locus-vs-gene-model Pfam concordance, not independent truth) |

**`benchmark/bench_family_recall_tsol_wbps.tsv`**

| column | type | values in the files | role | meaning |
|---|---|---|---|---|
| `loci_rule` | str | `fixed_rule(bits63_43)` \| `production_rule(evalue)` | key | fixed_rule(bits63_43) / production_rule(evalue) loci |
| `locus_set` | str | `all` \| `clean` \| `hc_v1` | key | all / clean / hc_v1 loci |
| `family` | str | text (18 distinct) | key | family (or ALL / ALL_pfam_defined) |
| `n_truth_genes` | int | 1 .. 249 | evid | truth genes |
| `found_any` | int | 1 .. 249 | evid | truth genes overlapped by any locus |
| `recall_any` | float | 0.1818 .. 1 | evid | fraction |
| `found_family_on_locus` | int | 0 .. 224 | evid | ... by a locus confirming one of the gene's families |
| `recall_family_on_locus` | float | 0 .. 1 | evid | fraction |
| `found_primary_family_locus` | int | 0 .. 182 | evid | ... whose family_locus is the gene's primary family |
| `recall_primary_family_locus` | float | 0 .. 1 | evid | fraction |
| `old_vote_strict` | int | 1 .. 222 | **LEGACY** | old vote equals gene family (strict) |
| `recall_old_vote_strict` | float | 0.1818 .. 1 | **LEGACY** | fraction |
| `old_vote_lenient` | int | 1 .. 242 | **LEGACY** | lenient |
| `recall_old_vote_lenient` | float | 0.1818 .. 1 | **LEGACY** | fraction |
| `old_vote_primary` | int | 1 .. 222 | **LEGACY** | old vote equals primary family |
| `recall_old_vote_primary` | float | 0.1818 .. 1 | **LEGACY** | fraction |
| `note` | str | text (1 distinct) | evid | caveat (new label = locus-vs-gene-model Pfam concordance, not independent truth) |

**`benchmark/bench_module10_genes_detail_tsol_wbps.tsv`**

| column | type | values in the files | role | meaning |
|---|---|---|---|---|
| `locus_set` | str | `all` \| `clean` \| `hc_v1` | key | all / clean / hc_v1 loci |
| `gene_id` | str | text (60 distinct) | key | WBPS gene id |
| `module10_class` | str | `OAF_member` \| `OAF_oncA_mixed` \| `family_associated_noFnIII` \| `oncA_like` | key | module-10 gene/locus class (frozen membership) |
| `n_loci` | int | 0, 1, 2 | evid | overlapping loci |
| `loci` | str | text (52 distinct); 39 empty | evid | overlapping loci |
| `family_locus` | str | `oncA_like_fn3` \| `taeniid_onco_antigen`; 39 empty | evid | family_locus of the locus/loci (or column value of the confusion table) |
| `locus_group` | str | `OAF(taeniid_onco_antigen)` \| `no_locus` \| `oncA_like_fn3` | evid | OAF(taeniid_onco_antigen) / oncA_like_fn3 / no_locus |

**`benchmark/bench_module10_genes_tsol_wbps.tsv`**

| column | type | values in the files | role | meaning |
|---|---|---|---|---|
| `locus_set` | str | `all` \| `clean` \| `hc_v1` | key | all / clean / hc_v1 loci |
| `module10_class` | str | `OAF_member` \| `OAF_oncA_mixed` \| `family_associated_noFnIII` \| `oncA_like` | key | module-10 gene/locus class (frozen membership) |
| `OAF(taeniid_onco_antigen)` | int | 0 .. 33 | evid | count whose locus family_locus is taeniid_onco_antigen (OAF unit) |
| `no_locus` | int | 0 .. 16 | evid | count without an overlapping locus |
| `oncA_like_fn3` | int | 0, 13, 14 | evid | count whose locus family_locus is oncA_like_fn3 |
| `membership_freeze_id` | str | `freeze1` | prov | module-10 membership freeze |

**`benchmark/bench_unit_route_loci_outside_curated_tsol_wbps.tsv`**

| column | type | values in the files | role | meaning |
|---|---|---|---|---|
| `locus_id` | str | text (51 distinct) | key | locus id `L######`, numbered by position within this assembly and THIS rule (not stable across rules/assemblies: join by coordinates) |
| `contig` | str | text (43 distinct) | key | contig/scaffold of the assembly |
| `start` | int | 1 .. 182300 | key | 1-based start of the locus footprint (incl. introns) |
| `end` | int | 654 .. 182488 | key | 1-based inclusive end of the footprint |
| `strand` | str | `+` \| `-` | key | strand |
| `family_locus` | str | `oncA_like_fn3` \| `taeniid_onco_antigen` | evid | family_locus of the locus/loci (or column value of the confusion table) |
| `fn3_unit_class` | str | `OAF_member` \| `OAF_oncA_mixed` \| `oncA_like` | evid | unit class |
| `n_oaf_units` | int | 0, 1, 2 | evid | OAF units |
| `n_oncA_like_units` | int | 0 .. 4 | evid | units assigned oncA-like |
| `best_oaf_unit_bits` | float | 42.2 .. 191.6; 34 empty | evid | best OAF unit bits (floor 32) |
| `best_oaf_unit_margin` | float | 23.6 .. 178.7; 34 empty | evid | its margin over the next class (>= 10) |
| `best_oncA_like_unit_bits` | float | 56.7 .. 191.3; 15 empty | evid | best oncA-like unit bits |
| `annotation_status` | str | `annotated` \| `novel` \| `partially_annotated` | evid | vs the assembly's own gene models (annotate_loci): annotated (>= 50 % of aligned bases in same-strand CDS) / partially_annotated / novel; `not_applicable_no_annotation` for assemblies without gene models (tsol_hua, tsol_pun): there `novel` must not be inferred |
| `gene_ids` | str | text (24 distinct); 26 empty | evid | overlapping same-strand gene ids (`gene:<id>`, comma-separated) |
| `clean` | bool | True/False | evid | not low_complexity / mito_contig / self_only / repeat_like |
| `self_only` | bool | True/False | evid | flag: supported only by the T. solium self set |
| `repeat_like` | bool | True/False | evid | flag: best target is best target of >= 10 loci and covered < 20 % |
| `high_confidence_v1` | bool | True/False | evid | hc with support rule v1 (= high_confidence) |
| `library_vote_family` | str | `fn3` | **LEGACY** | OLD score-vote label over the top-10 non-self targets (6.3 % precision): never a family |
| `best_target` | str | text (36 distinct) | evid | best target by chained bits (accession) |
| `best_target_description` | str | text (6 distinct) | evid | description of the best target |

### 3.12 `crossasm/` and `saturation/` (parallel agent; generated from the files present)

**`crossasm/<A>.locus_presence_matrix.tsv`** -- verified against `results/loci_next/crossasm/tsol_hua.locus_presence_matrix.tsv`, `results/loci_next/crossasm/tsol_mex.locus_presence_matrix.tsv`, `results/loci_next/crossasm/tsol_pun.locus_presence_matrix.tsv`, `results/loci_next/crossasm/tsol_wbps.locus_presence_matrix.tsv`. One row per fixed-rule locus of A (key `locus_id`; ids and coordinates = A's loci_final).

| column | type | values in the files | role | meaning |
|---|---|---|---|---|
| `locus_id` | str | text (6253 distinct) | key | locus id `L######`, numbered by position within this assembly and THIS rule (not stable across rules/assemblies: join by coordinates) |
| `contig` | str | text (8551 distinct) | key | contig/scaffold of the assembly |
| `start` | int | 1 .. 1785847 | key | 1-based start of the locus footprint (incl. introns) |
| `end` | int | 105 .. 1786457 | key | 1-based inclusive end of the footprint |
| `strand` | str | `+` \| `-` | key | strand |
| `high_confidence` | bool | True/False | evid | pass-through from A's loci_final |
| `domain_confirmed_set` | bool | True/False | evid | pass-through from A's loci_final |
| `family_locus` | str | text (19 distinct) | evid | pass-through from A's loci_final |
| `locus_rule_id` | str | `bits63_43_supportv1_domainfamily_r2` | prov | rule id of A's loci (must equal fixed_rule.json) |
| `crossasm_mode` | str | `reciprocal_wga_r2` | prov | constant `reciprocal_wga_r2` |
| `state__tsol_wbps` | str | `not_assessable` \| `present` \| `present_degraded` | **rule** | four-state call for assembly `tsol_wbps`: present / present_degraded / absent / not_assessable; only present* and absent are biological statements |
| `reason__tsol_wbps` | str | text (16 distinct) | evid | reason of the call (CROSS_ASSEMBLY.md decision table; round-2 WGA reasons in cross_assembly.py) |
| `subtype__tsol_wbps` | str | `locus_in_B_not_reciprocal` \| `multi_copy` \| `reciprocal` \| `sequence_only_no_locus_in_B` \| `sequence_only_no_locus_table`; 1170 empty | evid | subtype of present (reciprocal / locus_in_B_not_reciprocal / sequence_only_no_locus_in_B / multi_copy ...) |
| `reciprocal__tsol_wbps` | bool | True/False | evid | reciprocal best placement with a B locus |
| `locus_id__tsol_wbps` | str | text (5477 distinct); 648 empty | evid | B's fixed-rule locus id(s) (ids of B's table; empty = none) |
| `wga__tsol_wbps` | str | text (11 distinct) | evid | whole-assembly-alignment state of the site (wga_spanned_contiguous, wga_spanned_deletion, ..., cross_assembly.WGA_STATES) |
| `state__tsol_mex` | str | `not_assessable` \| `present` \| `present_degraded` | **rule** | four-state call for assembly `tsol_mex`: present / present_degraded / absent / not_assessable; only present* and absent are biological statements |
| `reason__tsol_mex` | str | text (11 distinct) | evid | reason of the call (CROSS_ASSEMBLY.md decision table; round-2 WGA reasons in cross_assembly.py) |
| `subtype__tsol_mex` | str | `locus_in_B_not_reciprocal` \| `multi_copy` \| `reciprocal` \| `sequence_only_no_locus_in_B` \| `sequence_only_no_locus_table`; 725 empty | evid | subtype of present (reciprocal / locus_in_B_not_reciprocal / sequence_only_no_locus_in_B / multi_copy ...) |
| `reciprocal__tsol_mex` | bool | True/False | evid | reciprocal best placement with a B locus |
| `locus_id__tsol_mex` | str | text (5548 distinct); 243 empty | evid | B's fixed-rule locus id(s) (ids of B's table; empty = none) |
| `wga__tsol_mex` | str | text (11 distinct) | evid | whole-assembly-alignment state of the site (wga_spanned_contiguous, wga_spanned_deletion, ..., cross_assembly.WGA_STATES) |
| `state__tsol_pun` | str | `not_assessable` \| `present` \| `present_degraded` | **rule** | four-state call for assembly `tsol_pun`: present / present_degraded / absent / not_assessable; only present* and absent are biological statements |
| `reason__tsol_pun` | str | text (15 distinct) | evid | reason of the call (CROSS_ASSEMBLY.md decision table; round-2 WGA reasons in cross_assembly.py) |
| `subtype__tsol_pun` | str | `locus_in_B_not_reciprocal` \| `multi_copy` \| `reciprocal` \| `sequence_only_no_locus_in_B` \| `sequence_only_no_locus_table`; 1777 empty | evid | subtype of present (reciprocal / locus_in_B_not_reciprocal / sequence_only_no_locus_in_B / multi_copy ...) |
| `reciprocal__tsol_pun` | bool | True/False | evid | reciprocal best placement with a B locus |
| `locus_id__tsol_pun` | str | text (5057 distinct); 1396 empty | evid | B's fixed-rule locus id(s) (ids of B's table; empty = none) |
| `wga__tsol_pun` | str | text (10 distinct) | evid | whole-assembly-alignment state of the site (wga_spanned_contiguous, wga_spanned_deletion, ..., cross_assembly.WGA_STATES) |
| `n_present` | int | 0, 1, 2, 3 | evid | assemblies with state present OR present_degraded |
| `n_present_degraded` | int | 0, 1, 2, 3 | evid | of these, present_degraded |
| `n_absent` | int | 0 | evid | assemblies with state absent |
| `n_not_assessable` | int | 0, 1, 2, 3 | evid | assemblies with state not_assessable |
| `state__tsol_hua` | str | `not_assessable` \| `present` \| `present_degraded` | **rule** | four-state call for assembly `tsol_hua`: present / present_degraded / absent / not_assessable; only present* and absent are biological statements |
| `reason__tsol_hua` | str | text (16 distinct) | evid | reason of the call (CROSS_ASSEMBLY.md decision table; round-2 WGA reasons in cross_assembly.py) |
| `subtype__tsol_hua` | str | `locus_in_B_not_reciprocal` \| `multi_copy` \| `reciprocal` \| `sequence_only_no_locus_in_B` \| `sequence_only_no_locus_table`; 2001 empty | evid | subtype of present (reciprocal / locus_in_B_not_reciprocal / sequence_only_no_locus_in_B / multi_copy ...) |
| `reciprocal__tsol_hua` | bool | True/False | evid | reciprocal best placement with a B locus |
| `locus_id__tsol_hua` | str | text (4952 distinct); 1687 empty | evid | B's fixed-rule locus id(s) (ids of B's table; empty = none) |
| `wga__tsol_hua` | str | text (10 distinct) | evid | whole-assembly-alignment state of the site (wga_spanned_contiguous, wga_spanned_deletion, ..., cross_assembly.WGA_STATES) |

**`crossasm/<A>__vs__<B>.summary.tsv`** -- verified against `results/loci_next/crossasm/tsol_hua__vs__tsol_mex.summary.tsv`, `results/loci_next/crossasm/tsol_hua__vs__tsol_pun.summary.tsv`, `results/loci_next/crossasm/tsol_hua__vs__tsol_wbps.summary.tsv`, `results/loci_next/crossasm/tsol_mex__vs__tsol_hua.summary.tsv`, `results/loci_next/crossasm/tsol_mex__vs__tsol_pun.summary.tsv`, `results/loci_next/crossasm/tsol_mex__vs__tsol_wbps.summary.tsv`, `results/loci_next/crossasm/tsol_pun__vs__tsol_hua.summary.tsv`, `results/loci_next/crossasm/tsol_pun__vs__tsol_mex.summary.tsv`, `results/loci_next/crossasm/tsol_pun__vs__tsol_wbps.summary.tsv`, `results/loci_next/crossasm/tsol_wbps__vs__tsol_hua.summary.tsv`, `results/loci_next/crossasm/tsol_wbps__vs__tsol_mex.summary.tsv`, `results/loci_next/crossasm/tsol_wbps__vs__tsol_pun.summary.tsv`. One row = region x subset x state x reason (key `region,subset,state,reason`).

| column | type | values in the files | role | meaning |
|---|---|---|---|---|
| `region` | str | `all` | key | all / pilot / rest |
| `subset` | str | `all` \| `clean` \| `domain_confirmed_set` \| `high_confidence` | key | all / clean / high_confidence / domain_confirmed_set (calibration) or the summary subsets |
| `n_loci` | int | 227 .. 6253 | evid | A loci in the subset |
| `state` | str | `not_assessable` \| `present` \| `present_degraded` | key | four-state call |
| `reason` | str | text (17 distinct) | key | reason (`ALL` = state total) |
| `n` | int | 1 .. 5606 | evid | loci |
| `frac` | float | 0.0002 .. 1 | evid | n / n_loci |

**`crossasm/<A>__vs__<B>.wga_concordance.tsv` (not in the brief)** -- verified against `results/loci_next/crossasm/tsol_hua__vs__tsol_mex.wga_concordance.tsv`, `results/loci_next/crossasm/tsol_hua__vs__tsol_pun.wga_concordance.tsv`, `results/loci_next/crossasm/tsol_hua__vs__tsol_wbps.wga_concordance.tsv`, `results/loci_next/crossasm/tsol_mex__vs__tsol_hua.wga_concordance.tsv`, `results/loci_next/crossasm/tsol_mex__vs__tsol_pun.wga_concordance.tsv`, `results/loci_next/crossasm/tsol_mex__vs__tsol_wbps.wga_concordance.tsv`, `results/loci_next/crossasm/tsol_pun__vs__tsol_hua.wga_concordance.tsv`, `results/loci_next/crossasm/tsol_pun__vs__tsol_mex.wga_concordance.tsv`, `results/loci_next/crossasm/tsol_pun__vs__tsol_wbps.wga_concordance.tsv`, `results/loci_next/crossasm/tsol_wbps__vs__tsol_hua.wga_concordance.tsv`, `results/loci_next/crossasm/tsol_wbps__vs__tsol_mex.wga_concordance.tsv`, `results/loci_next/crossasm/tsol_wbps__vs__tsol_pun.wga_concordance.tsv`. One row = subset x state x WGA state.

| column | type | values in the files | role | meaning |
|---|---|---|---|---|
| `subset` | str | `all` \| `clean` \| `domain_confirmed_set` \| `high_confidence` | key | all / clean / high_confidence / domain_confirmed_set (calibration) or the summary subsets |
| `n_loci` | int | 227 .. 6253 | evid | A loci in the subset |
| `state` | str | `not_assessable` \| `present` \| `present_degraded` | key | four-state call |
| `wga_state` | str | text (11 distinct) | key | WGA site state |
| `n` | int | 1 .. 4465 | evid | loci |
| `frac` | float | 0.0002 .. 0.8545 | evid | n / n_loci |
| `evidence` | str | `concordant` \| `discordant` \| `uninformative` | evid | concordant / discordant / uninformative (placement-flank state vs WGA) |

**`crossasm/calibration_same_isolate.tsv`** -- verified against `results/loci_next/crossasm/calibration_same_isolate.tsv`. One row = direction x subset (WBPS and Mexico = one isolate: every `absent` is a method/assembly error).

| column | type | values in the files | role | meaning |
|---|---|---|---|---|
| `direction` | str | `tsol_mex__vs__tsol_wbps` \| `tsol_wbps__vs__tsol_mex` | key | `<A>__vs__<B>` |
| `assembly_a` | str | `tsol_mex` \| `tsol_wbps` | evid | A |
| `assembly_b` | str | `tsol_mex` \| `tsol_wbps` | evid | B |
| `subset` | str | `all` \| `clean` \| `domain_confirmed_set` \| `high_confidence` | key | all / clean / high_confidence / domain_confirmed_set (calibration) or the summary subsets |
| `n_loci` | int | 241 .. 6253 | evid | A loci in the subset |
| `present` | int | 232 .. 5606 | evid | present |
| `present_degraded` | int | 2 .. 43 | evid | present_degraded |
| `absent` | int | 0 | evid | absent (same isolate: = method/assembly error) |
| `not_assessable` | int | 0 .. 604 | evid | not_assessable |
| `assessable` | int | 236 .. 5649 | evid | present + present_degraded + absent |
| `false_absent_rate` | int | 0 | evid | absent / assessable |
| `false_absent_ub95` | float | 0.00053 .. 0.012614 | evid | exact one-sided 95 % Clopper-Pearson upper bound of that rate |
| `frac_not_assessable` | float | 0 .. 0.096594 | evid | not_assessable / n_loci |
| `absent_flank_rule_only` | int | 0 | *sens* | absent calls by the round-1 flank rule alone |
| `absent_if_wga_asm10` | int | 0 | *sens* | absent calls with the asm10 WGA sensitivity setting |
| `n_present_any` | int | 236 .. 5649 | evid | present + present_degraded |
| `reciprocal` | int | 219 .. 5217 | evid | present and reciprocal |
| `locus_in_b_not_reciprocal` | int | 12 .. 352 | evid | present, overlaps a B locus, not reciprocal |
| `sequence_only_no_locus_in_b` | int | 0 .. 79 | evid | present by sequence, no B locus there |
| `present_no_placement_coords` | int | 0, 1 | evid | present without placement coordinates |
| `reciprocal_frac_of_present` | float | 0.897541 .. 0.960635 | evid | reciprocal / n_present_any |
| `wga_spanned_contiguous` | int | 165 .. 4487 | evid | loci with WGA state wga_spanned_contiguous |
| `present_and_wga_present` | int | 165 .. 4469 | evid | present and WGA present-state |
| `present_and_wga_deletion` | int | 0, 1 | evid | present but WGA says deletion |

**`saturation/saturation_per_stratum_<ds>.tsv` (not in the brief)** -- verified against `results/loci_next/saturation/saturation_per_stratum_tsol_mex.tsv`, `results/loci_next/saturation/saturation_per_stratum_tsol_wbps.tsv`. One row = stratum (key `dataset,stratum`); input of the stratified bound.

| column | type | values in the files | role | meaning |
|---|---|---|---|---|
| `dataset` | str | `tsol_mex` \| `tsol_wbps` | key | assembly id (tsol_wbps | tsol_mex | tsol_hua | tsol_pun) |
| `stratum` | str | text (10 distinct) | key | sampling stratum of ORFs not re-searched in pass 2 (`saturated` = control stratum, excluded from the bound; TOTAL_*/POOLED_NAIVE_* rows in the bound table) |
| `hit_class` | str | `hitless` \| `saturated_control` \| `with_hits` | evid | with_hits / hitless / saturated_control |
| `census` | bool | True/False | evid | whole stratum re-searched (n_sampled >= N_population) |
| `n_runs` | int | 1, 2, 3 | evid | re-search runs pooled |
| `n_sampled` | int | 5 .. 1000 | evid | ORFs re-searched uncapped |
| `N_population` | int | 45 .. 2617927 | evid | ORFs in the stratum |
| `pass1_rows_not_reproduced` | int | 0 | evid | pass-1 hit rows not reproduced by the re-search (QC) |
| `n_orfs_lost_any` | int | 0 .. 101 | evid | re-searched ORFs with >= 1 HSP missing from production |
| `lost_hsps` | int | 0 .. 14126 | evid | lost HSPs |
| `lost_hsps_bits_ge63` | int | 0 .. 1319 | evid | lost HSPs with bits >= 63 |
| `lost_hsps_fixed_anchor` | int | 0 .. 1260 | evid | lost HSPs meeting the fixed anchor rule (63 bits, 30 %, 50 aa) |
| `n_orfs_lost_anchor` | int | 0, 1, 2, 15 | **rule** | ORFs that lost a fixed-rule anchor |
| `best_lost_bits` | int | 47 .. 98; 8 empty | evid | best bit score among lost HSPs |

**`saturation/saturation_stratified_bound.tsv`** -- verified against `results/loci_next/saturation/saturation_stratified_bound.tsv`. Per-stratum rows + TOTAL_<class> (row_type total_stratified) and POOLED_NAIVE_<class> rows.

| column | type | values in the files | role | meaning |
|---|---|---|---|---|
| `dataset` | str | `tsol_mex` \| `tsol_wbps` | key | assembly id (tsol_wbps | tsol_mex | tsol_hua | tsol_pun) |
| `row_type` | str | `pooled_naive` \| `stratum` \| `total_stratified` | key | stratum (per-stratum row) / total_stratified (sum of per-stratum bounds, TOTAL_<class>) / pooled_naive (POOLED_NAIVE_<class>, comparison only) |
| `stratum` | str | text (16 distinct) | key | sampling stratum of ORFs not re-searched in pass 2 (`saturated` = control stratum, excluded from the bound; TOTAL_*/POOLED_NAIVE_* rows in the bound table) |
| `hit_class` | str | `all_not_saturated` \| `hitless` \| `saturated_control` \| `with_hits` | evid | with_hits / hitless / saturated_control |
| `census` | bool | True/False | evid | whole stratum re-searched (n_sampled >= N_population) |
| `n_sampled` | int | 5 .. 2099 | evid | ORFs re-searched uncapped |
| `N_population` | int | 45 .. 2641971 | evid | ORFs in the stratum |
| `n_orfs_lost_any` | int | 0 .. 117 | evid | re-searched ORFs with >= 1 HSP missing from production |
| `lost_hsps` | int | 0 .. 14126 | evid | lost HSPs |
| `lost_hsps_bits_ge63` | int | 0 .. 1319 | evid | lost HSPs with bits >= 63 |
| `lost_hsps_fixed_anchor` | int | 0 .. 1260 | evid | lost HSPs meeting the fixed anchor rule (63 bits, 30 %, 50 aa) |
| `n_orfs_lost_anchor` | int | 0 .. 19 | **rule** | ORFs that lost a fixed-rule anchor |
| `best_lost_bits` | int | 47 .. 98; 12 empty | evid | best bit score among lost HSPs |
| `ub95_frac` | float | 0 .. 0.657408 | **rule** | exact one-sided 95 % Clopper-Pearson upper bound of the fraction of ORFs losing a fixed-rule anchor (per stratum; for totals = ub95_orfs / population) |
| `ub95_orfs` | float | 0 .. 53433.7 | **rule** | ub95_frac x N_population (ORFs); totals = sum over strata |
| `est_orfs` | float | 0 .. 331.4; 6 empty | evid | point estimate k/n x N_population (ORFs) |
| `N_sampled_strata` | int | 22101 .. 2641397; 20 empty | evid | population of the strata that were sampled (totals rows) |
| `ub95_frac_of_sampled_strata` | float | 0.002991 .. 0.070473; 20 empty | evid | bound as a fraction of N_sampled_strata (the reviewer's denominator) |
| `pass1_rows_not_reproduced` | int | 0 | evid | pass-1 hit rows not reproduced by the re-search (QC) |
| `n_runs` | int | 1, 2, 3 | evid | re-search runs pooled |

### 3.13 Round-2 phase-B files (`workflow/03_search_next/run_post_driver.sh`)

**`negctrl/negctrl_summary.tsv`** -- verified against `results/loci_next/negctrl/negctrl_summary.tsv`. One row = control x class (key `control,class`); section 7.

| column | type | values in the files | role | meaning |
|---|---|---|---|---|
| `control` | str | `combined` \| `dinuc_shuffled` \| `reversed` | key | reversed | dinuc_shuffled | combined (pooled; same 906 contigs, two randomisations) |
| `controls` | str | `negctrl_dsh` \| `negctrl_rev` \| `negctrl_rev,negctrl_dsh` | prov | control dataset ids pooled in this row |
| `class` | str | `all` \| `clean` \| `domain_confirmed` \| `domain_confirmed_set` \| `domain_confirmed_set_te_pass` \| `high_confidence` | key | all | clean | high_confidence | domain_confirmed | domain_confirmed_set | domain_confirmed_set_te_pass |
| `class_definition` | str | text (6 distinct) | evid | definition of the class |
| `n_false_loci` | int | 0, 3, 10 | **rule** | loci of the class on the control genome (all are false) |
| `mb_searched` | float | 10.0207, 20.0414 | evid | control genome size searched (Mb) |
| `rate_per_mb` | float | 0 .. 0.9979 | evid | n / Mb |
| `rate_per_mb_lo95` | float | 0 .. 0.4785 | evid | exact two-sided 95 % lower limit / Mb |
| `rate_per_mb_hi95` | float | 0.1841 .. 1.835 | evid | exact two-sided 95 % upper limit / Mb |
| `rate_per_mb_ub95_one_sided` | float | 0.1495 .. 1.693 | **rule** | exact one-sided 95 % upper bound / Mb |
| `per_genome_wbps19` | float | 0 .. 122.1 | evid | rate x WBPS19 size |
| `per_genome_wbps19_lo95` | float | 0 .. 58.57 | evid | two-sided lower limit x WBPS19 |
| `per_genome_wbps19_hi95` | float | 22.53 .. 224.6 | evid | two-sided upper limit x WBPS19 |
| `ub95_one_sided_per_genome_wbps19` | float | 18.3 .. 207.2 | **rule** | THE BOUND TO QUOTE: one-sided 95 % upper bound of false loci per WBPS19 genome |
| `per_genome_tsol_wbps` | float | 0 .. 122.1 | evid | rate x size of assembly `tsol_wbps` (assembly_summary.tsv) |
| `ub95_one_sided_per_genome_tsol_wbps` | float | 18.3 .. 207.2 | **rule** | one-sided 95 % upper bound per genome of assembly `tsol_wbps` |
| `per_genome_tsol_mex` | float | 0 .. 129.4 | evid | rate x size of assembly `tsol_mex` (assembly_summary.tsv) |
| `ub95_one_sided_per_genome_tsol_mex` | float | 19.38 .. 219.5 | **rule** | one-sided 95 % upper bound per genome of assembly `tsol_mex` |
| `per_genome_tsol_hua` | float | 0 .. 114.2 | evid | rate x size of assembly `tsol_hua` (assembly_summary.tsv) |
| `ub95_one_sided_per_genome_tsol_hua` | float | 17.11 .. 193.7 | **rule** | one-sided 95 % upper bound per genome of assembly `tsol_hua` |
| `per_genome_tsol_pun` | float | 0 .. 116.1 | evid | rate x size of assembly `tsol_pun` (assembly_summary.tsv) |
| `ub95_one_sided_per_genome_tsol_pun` | float | 17.4 .. 197 | **rule** | one-sided 95 % upper bound per genome of assembly `tsol_pun` |
| `observed_no_gene_model_tsol_wbps` | int | 11 .. 1957 | evid | same class among loci without gene model (annotation_status novel) in assembly `tsol_wbps`, for scale (not_applicable_no_annotation if unannotated) |
| `observed_no_gene_model_tsol_mex` | int | 22 .. 2731 | evid | same class among loci without gene model (annotation_status novel) in assembly `tsol_mex`, for scale (not_applicable_no_annotation if unannotated) |
| `bound_used` | str | text (1 distinct) | prov | which bound the columns report |

**`negctrl/negctrl_loci.tsv`** -- verified against `results/loci_next/negctrl/negctrl_loci.tsv`. One row = one false locus of a control (key `control,locus_id`); evidence columns as loci_final.

| column | type | values in the files | role | meaning |
|---|---|---|---|---|
| `control` | str | `reversed` | key | reversed | dinuc_shuffled | combined (pooled; same 906 contigs, two randomisations) |
| `control_dataset` | str | `negctrl_rev` | key | control dataset id (negctrl_rev / negctrl_dsh) |
| `locus_id` | str | text (10 distinct) | key | locus id `L######`, numbered by position within this assembly and THIS rule (not stable across rules/assemblies: join by coordinates) |
| `contig` | str | text (8 distinct) | key | contig/scaffold of the assembly |
| `start` | int | 2 .. 39749 | key | 1-based start of the locus footprint (incl. introns) |
| `end` | int | 162 .. 39991 | key | 1-based inclusive end of the footprint |
| `strand` | str | `+` \| `-` | key | strand |
| `length_nt` | int | 150 .. 541 | evid | end - start + 1 |
| `segments` | str | text (10 distinct) | key | exon segments `s-e,s-e` (union of the HSP segments of the defining chains) |
| `n_supporting_targets` | int | 1 .. 15 | evid | distinct library targets with a chain in the locus |
| `n_nonself_targets` | int | 1 .. 15 | evid | of these, not T. solium (self set excluded) |
| `n_nonself_clusters` | int | 1 .. 15 | evid | distinct support clusters (50 % id / 0.8 cov) among non-self targets; support rule v1 needs >= 3 for novel loci |
| `best_target` | str | text (9 distinct) | evid | best target by chained bits (accession) |
| `best_target_description` | str | text (8 distinct) | evid | description of the best target |
| `best_target_organism` | str | text (5 distinct) | evid | organism of the best target |
| `best_chain_bits` | int | 63 .. 97 | evid | summed bit score of the best chain (used to pick the best locus per row in module 11) |
| `best_chain_evalue_std` | float | 5.646e-24 .. 8.654e-12 | evid | same, standardised to the c50 search space (268,904,741 residues); the hc E criterion (<= 1e-20) |
| `best_chain_tcov` | float | 0.0161 .. 0.3055 | evid | chained target coverage of the best chain (union of target intervals / target length) |
| `best_tcov` | float | 0.0691 .. 0.3445 | evid | best chained target coverage over ALL chains/targets; the hc coverage criterion (>= 0.30) |
| `best_pident` | float | 50 .. 88 | evid | best HSP identity over all chains (%) |
| `lc_fraction` | float | 0 .. 1 | evid | fraction of the best chain's aligned residues in low-complexity windows |
| `low_complexity` | bool | True/False | evid | flag: lc_fraction >= 0.4 |
| `self_only` | bool | True/False | evid | flag: supported only by the T. solium self set |
| `repeat_like` | bool | True/False | evid | flag: best target is best target of >= 10 loci and covered < 20 % |
| `mito_contig` | bool | True/False | evid | flag: locus on a mitochondrial contig |
| `partial_at_contig_edge` | bool | True/False | evid | flag: within 2 kb of a contig end and the best target misses > 10 % on that side |
| `clean` | bool | True/False | evid | not low_complexity / mito_contig / self_only / repeat_like |
| `pfam_architecture` | str (empty) | (empty); 10 empty | evid | GA-passing clan-resolved Pfam-A 39.0 domains on the locus protein (names, `;`) |
| `te_domain` | bool | True/False | evid | a transposon Pfam domain on the locus protein (novel loci with it fail hc) |
| `high_confidence` | bool | True/False | **rule** | validate_loci hc_versions() rule v1: not mito_contig/self_only/repeat_like; not low_complexity unless the OLD label is Pfam-confirmed (library_vote_family_domain_confirmed); best_chain_evalue_std <= 1e-20; best_tcov >= 0.30; novel loci also >= 3 support clusters, no te_domain, not antisense (FIXED_RULE.md section 2) |
| `hc_fail_reasons` | str | text (7 distinct) | **rule** | reasons a locus is not high_confidence (empty = hc) |
| `family_locus` | str | `family_unconfirmed` | **rule** | THE family of the locus: confirmed family of highest config precedence (config family id, or `oncA_like_fn3`), else `family_unconfirmed` |
| `family_locus_basis` | str | `none` | **rule** | route that confirmed family_locus: pfam_domain / oaf_unit_rule / oncA_like_unit_rule / none |
| `fn3_unit_class` | str | `none` | evid | module-10 protein class of the locus protein (same-species reference units excluded): OAF_member / oncA_like / OAF_oncA_mixed / FnIII_ambiguous / generic_FnIII / family_associated_noFnIII / none |
| `domain_confirmed` | bool | True/False | **rule** | family_locus != family_unconfirmed |
| `domain_confirmed_set` | bool | True/False | **rule** | high_confidence AND domain_confirmed: THE adhesion-domain locus set (replaces adhesome_set) |
| `te_class` | str | `multicopy` \| `none` | TE | none or `+`-joined te_domain_locus / te_domain_flank / te_domain_targets / multicopy |
| `copy_number_80` | int | 0, 1, 5 | TE | same over >= 80 % of the query |
| `novel_locus_filter` | str | `fail` | TE | R1-30 TE/repeat filter verdict (pass/fail), computed for every locus, meaningful for loci without gene model |
| `te_filter_reasons` | str | `multicopy;no_pfam_domain` \| `no_pfam_domain` | TE | failed criteria (`;`), e.g. no_pfam_domain (unit-route loci without a non-TE Pfam always fail it) |
| `locus_rule_id` | str | `bits63_43_supportv1_domainfamily_r2` | prov | constant `bits63_43_supportv1_domainfamily_r2` (= fixed_rule.json `locus_rule_id`) |
| `in_class_clean` | bool | True/False | evid | locus belongs to class `clean` |
| `in_class_high_confidence` | bool | True/False | evid | locus belongs to class `high_confidence` |
| `in_class_domain_confirmed` | bool | True/False | evid | locus belongs to class `domain_confirmed` |
| `in_class_domain_confirmed_set` | bool | True/False | evid | locus belongs to class `domain_confirmed_set` |
| `in_class_domain_confirmed_set_te_pass` | bool | True/False | evid | locus belongs to class `domain_confirmed_set_te_pass` |

**`negctrl/negctrl_search_counts.tsv`** -- verified against `results/loci_next/negctrl/negctrl_search_counts.tsv`. One row = sequence x metric (controls and the same contigs forward).

| column | type | values in the files | role | meaning |
|---|---|---|---|---|
| `sequence` | str | `dinuc_shuffled` \| `forward_same_contigs` \| `reversed` | key | reversed / dinuc_shuffled / forward_same_contigs (production WBPS restricted to the control contigs) |
| `dataset` | str | `negctrl_dsh` \| `negctrl_rev` \| `tsol_wbps` | key | assembly id (tsol_wbps | tsol_mex | tsol_hua | tsol_pun) |
| `metric` | str | text (25 distinct) | key | metric name (one row each) |
| `value` | int | 0 .. 10020689 | evid | value |
| `source` | str | text (3 distinct) | prov | where the count comes from: the control search + fixed-rule loci of the control view, or the production WBPS search restricted to the control contigs |

**`negctrl/negctrl_params_identity.tsv`** -- verified against `results/loci_next/negctrl/negctrl_params_identity.tsv`. One row = compared field (run.params / versions.txt) of a control run vs production.

| column | type | values in the files | role | meaning |
|---|---|---|---|---|
| `group` | str | `ALL` \| `c50` \| `self` | key | c50 / self (searches compared within a library) or a control run id; ALL = verdict row |
| `source` | str | `logs/versions.txt` \| `run.params` \| `verdict` | key | run.params / logs/versions.txt / summary / verdict |
| `field` | str | text (40 distinct) | key | compared field |
| `status` | str | `allowed_to_differ` \| `identical` \| `informational_differs` | **rule** | identical / allowed_to_differ (dataset id, genome sha256) / informational_differs / DIFFERS |
| `reference` | str | `data/search/tsol_wbps_c50` \| `data/search/tsol_wbps_self`; 1 empty | prov | reference search directory |
| `reference_value` | str | text (36 distinct) | evid | value in the reference |
| `runs` | str | text (4 distinct); 1 empty | prov | compared search directories |
| `run_values` | str | text (39 distinct); 1 empty | evid | their values (`;`) |

**`negctrl/negctrl_rule_identity.tsv`** -- verified against `results/loci_next/negctrl/negctrl_rule_identity.tsv`. One row = rule-defining file of the control view vs fixed_rule.json.

| column | type | values in the files | role | meaning |
|---|---|---|---|---|
| `dataset` | str | `negctrl_dsh` \| `negctrl_rev` | key | assembly id (tsol_wbps | tsol_mex | tsol_hua | tsol_pun) |
| `file` | str | text (32 distinct) | key | rule-defining file (or check) compared |
| `fixed_rule_sha256` | str | text (30 distinct) | evid | sha256 recorded in fixed_rule.json (or of the repository copy) |
| `view_sha256_as_run` | str | text (31 distinct) | evid | sha256 as run in the control view (RULE.json code_sha256_as_run) |
| `status` | str | text (2 distinct) | **rule** | identical / allowed (registry + appended control rows) / DIFFERS |

**`search_params_check.tsv`** -- verified against `results/loci_next/search_params_check.tsv`. One row = compared field of the four assemblies' searches (gate of run_post_driver.sh).

| column | type | values in the files | role | meaning |
|---|---|---|---|---|
| `group` | str | `ALL` \| `c50` \| `self` | key | c50 / self (searches compared within a library) or a control run id; ALL = verdict row |
| `source` | str | `logs/versions.txt` \| `run.params` \| `summary` \| `verdict` | key | run.params / logs/versions.txt / summary / verdict |
| `field` | str | text (40 distinct) | key | compared field |
| `status` | str | `allowed_to_differ` \| `identical` \| `informational_differs` | **rule** | identical / allowed_to_differ (dataset id, genome sha256) / informational_differs / DIFFERS |
| `reference` | str | `data/search/tsol_wbps_c50` \| `data/search/tsol_wbps_self`; 1 empty | prov | reference search directory |
| `reference_value` | str | text (38 distinct) | evid | value in the reference |
| `runs` | str | text (3 distinct); 1 empty | prov | compared search directories |
| `run_values` | str | text (36 distinct); 3 empty | evid | their values (`;`) |

**`table_S_locus_layer.tsv` (paper table)** -- verified against `results/loci_next/table_S_locus_layer.tsv`. One row per assembly (key `assembly`); make_table_s_locus_layer.py.

| column | type | values in the files | role | meaning |
|---|---|---|---|---|
| `assembly` | str | `tsol_hua` \| `tsol_mex` \| `tsol_pun` \| `tsol_wbps` | key | assembly id |
| `accession` | str | `GCA_001870725.1` \| `GCA_002082475.1` \| `GCA_002221735.1` \| `WBPS19 BioProject PRJNA170813` | evid | accession |
| `assembly_label` | str | text (4 distinct) | evid | assembly label |
| `genome_size_bp` | int | 114435280, 116377769, 122393951, 129649264 | evid | size of the searched FASTA |
| `n_contigs` | int | 11237, 12834, 17126, 17275 | evid | contigs |
| `orfs_searched` | int | 2320762, 2362006, 2488792, 2643628 | evid | ORFs searched (c50) |
| `orfs_with_hit` | int | 22849, 23223, 24126, 25701 | evid | ORFs with >= 1 hit |
| `hsps_c50` | int | 4423733, 4440344, 4487312, 4554641 | evid | HSPs vs c50 |
| `hsps_self` | int | 26303, 26811, 27461, 28936 | evid | HSPs vs self set |
| `anchor_hsps` | int | 850448, 857957, 868081, 890473 | evid | fixed-rule anchor HSPs |
| `loci` | int | 5232, 5340, 5715, 6253 | **rule** | loci (fixed rule) |
| `loci_clean` | int | 3742, 3751, 3771, 3818 | **rule** | clean loci |
| `loci_high_confidence` | int | 1069, 1098, 1450, 1485 | **rule** | high-confidence loci (v1) |
| `domain_confirmed_loci` | int | 273, 287, 293, 301 | **rule** | domain-confirmed loci |
| `domain_confirmed_set` | int | 227, 235, 241, 244 | **rule** | high_confidence AND domain_confirmed |
| `domain_confirmed_set_by_family` | str | text (4 distinct) | evid | `family:n;...` (requested for the paper table; CHECK against the no-per-family-counts policy of section 3.9 before publishing) |
| `loci_without_gene_model` | str | `1957` \| `2731` \| `not_applicable_no_annotation` | **rule** | novel loci (not_applicable_no_annotation if unannotated) |
| `loci_without_gene_model_hc` | str | `128` \| `47` \| `not_applicable_no_annotation` | **rule** | of which hc |
| `domain_confirmed_set_without_gene_model` | str | `22` \| `39` \| `not_applicable_no_annotation` | **rule** | novel domain_confirmed_set loci BEFORE the TE filter |
| `domain_confirmed_set_without_gene_model_te_pass` | str | `11` \| `22` \| `not_applicable_no_annotation` | **rule** | ... AFTER the TE/repeat filter |
| `loci_without_gene_model_hc_te_pass` | str | `22` \| `63` \| `not_applicable_no_annotation` | **rule** | novel hc loci passing the TE filter |
| `orfs_saturated_pass1` | int | 1464, 1489, 1516, 1657 | evid | ORFs saturating the pass-1 cap |
| `orfs_researched_pass2` | int | 1464, 1489, 1516, 1657 | evid | ORFs re-searched uncapped in pass 2 |
| `max_hits_among_not_researched` | int | 1492 | evid | production statistic |
| `deepest_accepted_rank_among_not_researched` | int | 1999 | evid | production statistic |
| `positive_controls_found` | str | text (1 distinct) | evid | TSOL18/TSOL16/TSOL45/Tso31 found (yes/no) |
| `locus_rule_id` | str | `bits63_43_supportv1_domainfamily_r2` | **rule** | fixed rule id |
| `saturation_uncapped_orfs_with_hits_sampled` | str | `1099` \| `874` \| `not_run` | evid | ORFs with hits re-searched uncapped (not_run if no check) |
| `saturation_uncapped_orfs_lost_fixed_anchor` | str | `0` \| `19` \| `not_run` | evid | of which lost a fixed-rule anchor |
| `saturation_stratified_ub95_frac_orfs_with_hits` | str | `0.024399` \| `0.069414` \| `not_run` | **rule** | stratified one-sided 95 % bound (fraction of ORFs with hits) |
| `crossasm_not_assessable_frac_by_target` | str | text (4 distinct) | evid | `target:fraction;...` of this assembly's loci not_assessable in each other assembly |
| `crossasm_not_assessable_frac_max` | float | 0.0497, 0.0715, 0.1045, 0.1634 | evid | maximum of the above |
| `negctrl_false_hc_loci_ub95_per_genome` | float | 17.11, 17.4, 18.3, 19.38 | **rule** | negative control: one-sided 95 % upper bound of false high-confidence loci per genome of this assembly (pending until run) |
| `negctrl_false_domain_confirmed_set_ub95_per_genome` | float | 17.11, 17.4, 18.3, 19.38 | **rule** | same for domain_confirmed_set |
| `negctrl_control_used` | str | `combined (20.041378 Mb)` | prov | control row used (combined if both controls ran) |

**`migration_preflight.tsv`** -- verified against `results/loci_next/migration_preflight.tsv`. One row = a test whose outcome differs between the preflight runs, or a `__summary__:` row.

| column | type | values in the files | role | meaning |
|---|---|---|---|---|
| `test` | str | text (54 distinct) | key | pytest node id, or `__summary__:<key>` |
| `baseline` | str | `failed` \| `failed 11, passed 291, skipped 28` \| `passed` \| `skipped`; 10 empty | evid | outcome on the unmigrated scratch copy |
| `migrated` | str | `failed` \| `failed 15, passed 287, skipped 28` \| `skipped`; 10 empty | evid | after path rewrite + MIGRATION.md |
| `migrated_with_legacy_patch` | str | `failed` \| `failed 12, passed 290, skipped 28` \| `passed` \| `skipped`; 10 empty | evid | + three-assert legacy-test patch |
| `migrated_with_legacy_patch_and_e2e_retarget` | str | `failed` \| `failed 11, passed 291, skipped 28` \| `passed` \| `skipped`; 10 empty | evid | + test_next_e2e retarget patch |
| `classification` | str | text (10 distinct) | **rule** | attribution of the change (or the summary value) |

## 4. `data/loci_next/<ds>/RULE.json`

One JSON object per assembly (written by `rule_manifest.py dataset` at the end of `rederive_fixed_rule.sh`).

| key | type | meaning |
|---|---|---|
| all keys of `fixed_rule.json` (`locus_rule_id`, `developed_on`, `anchor`, `member`, `chaining_and_loci`, `db_residues`, `support_clusters`, `high_confidence`, `family_assignment`, `te_filter`, `module10_rule_file`, `pfam_release`, `threads`, `frozen_at`, `rule_file_sha256`, `report_file_sha256_at_freeze`, `amendments`) | as in fixed_rule.json | copy of the frozen rule |
| `dataset` | str | assembly id |
| `written_at` | ISO time | time of writing |
| `input_hits_sha256` | {file: sha256} | hit tables the loci were called from (`<ds>_{c50,self}.hits.tsv.gz`) |
| `input_hits_sha256_matches_production` | {file: bool} | equal to the production tables under `data/search/` |
| `code_sha256_as_run` | {path: sha256} | rule-defining files as run |
| `report_code_sha256` | {path: sha256} | benchmark/report code as run |
| `code_matches_fixed_rule` | bool | **must be true**: code as run == `fixed_rule.json:rule_file_sha256` (after amendments) |
| `code_mismatches` | list | files that differ (must be empty) |
| `tool_versions` | {tool: version} | python, pandas, numpy, pyhmmer, MMseqs2 (module-10), HMMER, BLAST+, ... |

## 5. `crossasm/` -- cross-assembly comparison (parallel agent; contract as specified -- the files present are profiled in 3.12)

`crossasm/<A>.locus_presence_matrix.tsv`: one row per locus of assembly A (fixed-rule loci; key `locus_id`, must
match A's `loci_final.tsv` by id AND coordinates).

| column | type | values | meaning |
|---|---|---|---|
| `locus_id`, `contig`, `start`, `end`, `strand` | key | as loci_final | A locus |
| `high_confidence`, `domain_confirmed_set`, `family_locus` | bool/bool/str | as loci_final | pass-through from A |
| `locus_rule_id` | str | `bits63_43_supportv1_domainfamily_r2` | must equal the rule id |
| `crossasm_mode` | str | `reciprocal_wga_r2` (constant) | comparison mode |
| `state__<B>` (every other assembly B) | str | `present` \| `present_degraded` \| `absent` \| `not_assessable` | four-state call; only `present*` and `absent` are biological statements |
| `reason__<B>` | str | `CROSS_ASSEMBLY.md` decision table | why |
| `subtype__<B>` | str | reciprocal / locus_in_B_not_reciprocal / sequence_only_no_locus_in_B / multi_copy / ... | subtype of present |
| `reciprocal__<B>` | bool | True/False | reciprocal best placement with a B locus |
| `locus_id__<B>` | str | B locus id(s) or empty | B's fixed-rule locus (ids of B's table, same rule) |
| `wga__<B>` | str | `cross_assembly.WGA_STATES` (e.g. `wga_spanned_contiguous`, `wga_spanned_deletion`, `wga_unaligned`) | whole-assembly-alignment state of the site |
| `n_present`, `n_present_degraded`, `n_absent`, `n_not_assessable` | int | 0..3 | counts over the other assemblies; `n_present` INCLUDES present_degraded (`n_present_degraded` is a subset) |

Never convert the states to a boolean; a "present in X but not Y" statement needs `absent` plus the same-isolate
calibration. `crossasm/<A>__vs__<B>.summary.tsv`: summary cells per (region, subset, state, reason) with `n`,
`n_loci`, `frac` (layout of `cross_assembly.py`; **to be verified**). `crossasm/calibration_same_isolate.tsv`:
WBPS vs Mexico (same isolate) discordance = method + assembly error rate (**columns to be verified**).

## 6. `saturation/saturation_stratified_bound.tsv` (parallel agent; **to be verified**)

Stratified saturation bound (S3-09: ~2.5 % of ORFs with hits, replacing the pooled zero). Columns not specified
in the brief: document from the file.

## 7. `negctrl/` -- production-equivalent GPU negative control (phase B; columns profiled in 3.13)

Written by `workflow/04_loci_next/negctrl_r2_summary.py summarize` (called by `run_post_driver.sh` step negctrl).
`negctrl_summary.tsv`: one row = control (`reversed` | `dinuc_shuffled` | `combined`) x class (`all`, `clean`,
`high_confidence`, `domain_confirmed`, `domain_confirmed_set`, `domain_confirmed_set_te_pass`); n false loci, Mb
searched, rate per Mb with exact (Garwood) Poisson limits, per-genome extrapolations to WBPS19 and to every assembly
of `assembly_summary.tsv`, the ONE-SIDED 95 % upper bound (the bound to quote) and the observed counts of the same
class among loci without a gene model in the annotated assemblies. `README.md` in that directory is generated from
the tables (design, numbers, what the control bounds and does not bound).

## 8. `SUMMARY.md` (written in phase B)

Human-readable summary of the four assemblies under the fixed rule, generated by `workflow/04_loci_next/make_summary_r2.py`
only from `assembly_summary.tsv`, `table_S_locus_layer.tsv`, `r2_key_numbers.tsv`, `negctrl/`, `crossasm/`,
`saturation/` and the migration verdict (no hand-typed numbers); marked INTERIM until all phase-B steps are done.

## 9. Working directory `data/loci_next/<ds>/` (not a deliverable; paths for provenance)

`rerun/loci_{bits,evalue}/` (`<ds>.loci.tsv`, `.loci_annotated.tsv`, `.chains.tsv`, `.locus_protein.faa`,
`.locus_pfam.tsv`, `.locus_domains.tsv`, `.params.json`, `.qc.tsv`, `validation/`), `units_{bits,evalue}/`
(module-10 unit tables), `family_{bits,evalue}/` (`<ds>.loci_final_pre_te.tsv`, `<ds>.locus_family.json`),
`te_filter/`, `logs/`, `RULE.json`. Only `bits` is the fixed rule; `evalue` = sensitivity.
