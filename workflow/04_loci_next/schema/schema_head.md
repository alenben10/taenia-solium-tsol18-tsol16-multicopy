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
| rule id | `{RULE_ID}` |
| where it is defined | `workflow/04_loci_next/fixed_rule.json`, top-level key **`locus_rule_id`** (keys: {FR_KEYS}); prose `FIXED_RULE.md` |
| per locus | `loci_final.locus_rule_id` must be that single value in every row (also `domain_confirmed_loci`, `novel_loci`, `assembly_summary.locus_rule_id`) |
| per assembly | `data/loci_next/<ds>/RULE.json`: `locus_rule_id` equal AND `code_matches_fixed_rule == true` (`code_mismatches` empty); extra keys beyond fixed_rule.json: {RJ_KEYS} |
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

