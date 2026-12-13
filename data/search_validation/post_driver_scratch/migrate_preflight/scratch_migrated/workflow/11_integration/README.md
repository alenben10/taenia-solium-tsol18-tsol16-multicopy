# workflow/11_integration — reconciling modules 01–10 into one result set

This module does not generate new biology. It (i) fixes **one** canonical definition of the taeniid
oncosphere-antigen family (OAF) and recomputes every number that depended on it, (ii) validates the crosswalk
between the two *T. solium* annotations by sequence and genomic position, (iii) builds the per-gene master table,
the single source of truth for every quoted number, and (iv) audits the modules
against each other. Locus-level results of the still-running genome search (modules 03/04/07) are joined in later by
`join_loci.py`.

## Re-run

```bash
cd <repo root>
conda activate adhesome   # python 3.11, pandas, scipy, statsmodels, diamond; conda must be on PATH
bash workflow/11_integration/run_all.sh --skip-mapping   # whole module incl. 11a, ~1 min with the caches
```

`run_all.sh` reproduces the whole module in dependency order; no step reads a file of the output tree before the step
that writes it in the same run, so the module runs from an EMPTY output directory (see "Clean state" below; review
points S3-01 / S3-02), and a second run is byte-identical (all files under `results/integrated/` except the `work/` directories, the manifests and the three
response files; R3-28). It first runs the gene-model sub-module (stage `11a_gene_models`,
`gene_models/run_all.sh`, WITHOUT `--clean`, i.e. with its DeepSig / TMbed / PredGPI cache in
`results/integrated/gene_models/work/`); it stops with a message if conda or the envs `adhesome`, `adhesome-deepsig`,
`adhesome-tmbed` are missing (nothing is skipped silently). `--skip-mapping` is passed to `join_loci.py` (cached
minimap2 placements; minimap2 is not in env `adhesome`). Steps run under `nice -n 10`, CPU only, with at most 2
threads. Individual steps (each one is idempotent; all paths are relative to the repository root), in the order of
`run_all.sh`:

| step | script | writes |
|---|---|---|
| 11a | `gene_models/run_all.sh` (own README; no `--clean`; not run with `--outdir`) | `results/integrated/gene_models/`: evidence-graded model per family gene / locus (`model_selection.tsv`), features, integrity, descriptive `family_member_table.tsv`, `models_for_manual_review.tsv`, `WPE_REPORT.md`; its own tests |
| 0 | `00_static_inputs.py` | verifies `config/frozen/round0_baseline/SHA256SUMS` and materialises the frozen files that belong to the output tree (`superseded_round0/*`, `work/adhesion_families.tsv.before_integrin_merge`): copied if absent, otherwise required byte-identical (never rewritten); with `--outdir` also seeds the declared tool caches (`--seed-cache diamond`, and `mapping` with `--skip-mapping`), sha256-checked against `cache_inputs.sha256` |
| 1 | `01_validate_crosswalk.py` | `data/proteomes/tsol_gb__tsol_wbps.crosswalk.validated.tsv`, `results/integrated/crosswalk_validation_summary.tsv`, `crosswalk_wbps_side.tsv` |
| 2 | `02_antigen_reconcile.py` | `antigen_family_reconciliation.tsv`, `antigen_family_counts_by_species.tsv`, `antigen_family_gb_wbps_consistency.tsv` |
| 3 | `03_recompute_adhesome.py` | `work/all_species_adhesome_canonical.tsv`, `adhesome_counts_canonical.tsv`, `family_counts_by_species_canonical.tsv`, `comparative_stats_canonical.tsv` (descriptive, no tests), `work/recompute_regression.tsv` |
| 3b | `03b_comparative_effects.py` | calls `workflow/08_adhesome/51_comparative_effects.py` on the canonical table: `comparative_effects_canonical.tsv`, `work/m08_51_canonical/*` (incl. `compare_with_module08_primary.tsv`) |
| 4 | `04_build_master.py` | `tsol_adhesome_master.tsv` (models via the WP-E plug-in), `model_plugin_effect.tsv` (per row: phase-1 round-0 rule vs evidence-graded models) |
| 4b | `04b_data_dictionary.py` | `tsol_adhesome_master.data_dictionary.tsv` (fails if a column is undocumented) |
| 5 | `join_loci.py [--skip-mapping]` | locus columns of the master; `loci_join_summary.tsv`, `wbps_adhesome_set_loci.tsv`, `wbps_novel_loci.tsv` (`--skip-mapping` reuses cached minimap2 placements; otherwise `MINIMAP2_BIN`) |
| 6 | `05_orthology_recompute.py` | `parasite_specific_adhesion_canonical.tsv` (+ `_dropped_vs_module09.tsv`), `adhesion_phyletic_x_host_canonical.tsv`, `adhesion_enrichment_prespecified_canonical.tsv` (calls `workflow/09_orthology/13_enrichment_prespecified.py`), `oaf_orthogroup_composition.tsv` |
| 7 | `07_consistency_checks.py` | `consistency_issues.tsv` (statuses computed from the current files, e.g. C13 / C37 from the module-10 SUMMARY and the summary-fix manifest, C38 by re-scanning every current use of the withdrawn label) |
| 8 | `08_key_numbers.py` | `key_numbers.tsv` (written atomically; existing keys are never renamed or removed), `key_numbers_removed.tsv`, `key_numbers_changes.tsv` (old -> new against the frozen round-0 table `config/frozen/round0_baseline/key_numbers.tsv`, computed in memory: the step never reads its own outputs, S3-01); reads only STATIC sources of later steps (`response_to_reviewers.src.tsv`, `summary_number_claims.tsv`, `numbers_lint_allowlist.tsv`, `manifests/integration_summary_fixes.tsv`) |
| 9a | `09_inventory_manifest.py --plan` | `figure_table_plan.tsv` |
| 10 | `10_render_synthesis.py` | numbers lint of the template first (exit 3 on a literal), then `SYNTHESIS.md`, `old_vs_new.tsv` |
| 11 | `11_lint_summaries.py` | checks the numbers claimed in module summaries (`summary_number_claims.tsv`) against `key_numbers.tsv`: `numbers_lint_report.tsv`, `numbers_lint_summary.tsv` |
| 12 | `12_render_response.py` (evidence paths written by the later step 9b, `LATER_STEP_OUTPUTS`, are not checked here) | `reviews/round1/response_to_reviewers.tsv`, `response_status_counts.tsv`, `response_summary.md` from `response_to_reviewers.src.tsv` and `response_summary_template.md` (same numbers lint; allow-list `response_allowlist.tsv`); the summary-lint statistics are read here directly from `numbers_lint_summary.tsv` |
| 9b | `09_inventory_manifest.py --manifest` | `manifests/integration_outputs.tsv` (path, bytes, lines, sha256, producing step of every output: `results/integrated/` incl. `gene_models/`, `superseded_round0/`, the lint reports; the three response files; the two files written outside the module) and `integration_versions.tsv`; tool caches and logs (`gene_models/work/`, `work/assembly_map/`, `work/crosswalk/`, `*.log`) are not listed |
| - | tests | `python -m pytest -q -p no:cacheprovider workflow/11_integration/tests workflow/11_integration/gene_models/tests` |

`list_keys.py` prints key numbers by topic or name pattern for the synthesis writer
(`python workflow/11_integration/list_keys.py --topics`, `--topic gene_models`, `--grep '^wpe_tsol18' --full`).

`06_candidate_tiers.py` is **withdrawn in round 1** (a stub, not in `run_all.sh`). The round-0 tier tables were moved,
unchanged, to `results/integrated/superseded_round0/` (README there: withdrawn on R1-33 / R2-25 / R3-16 because the
criteria selected the family by construction and the stage criterion had no basis); they are replaced by the
descriptive `results/integrated/gene_models/family_member_table.tsv`. Their tracked, checksummed home is now
`config/frozen/round0_baseline/superseded_round0/` (S3-02): step 00 materialises them into `results/integrated/
superseded_round0/`, and step 08 reads `candidate_tier_counts.tsv` (key `withdrawn_r0__tier1_oaf`) from the frozen copy.
No other step, test or plan of this module reads them
(`tests/test_model_plugin.py::test_no_candidate_tier_path_is_read`). The same directory holds the frozen round-0 master
`tsol_adhesome_master.round0.tsv` (md5 and origin in its README), from which `workflow/06_expression/17_egg_evidence_classes.py`
reads the pre-revision family sets; nothing in module 11 reads it (step 00 copies it, verified, from the frozen home).

### Clean state, output-root override, strict numbers lint (round 2: S3-01, S3-02, S3-05, S3-29)

```bash
bash workflow/11_integration/run_all.sh --outdir /path/outside/the/repo [--skip-mapping] [--strict]
make integration-clean      # = ADHESOME_RUN_SLOW=1 pytest workflow/11_integration/tests/test_clean_state.py
```

* **Output-root override** (`--outdir DIR` = environment variable `ADHESOME_INTEGRATED_OUT=DIR`; `outroot.py`): EVERY
  file the module writes goes into DIR with a fixed layout: `DIR/` = `results/integrated/`;
  `DIR/_outside/manifests/integration_{outputs,versions}.tsv`; `DIR/_outside/reviews/round1/response_{to_reviewers,
  status_counts}.tsv`, `response_summary.md`; `DIR/_outside/data/proteomes/tsol_gb__tsol_wbps.crosswalk.validated.tsv`.
  All recorded paths (key `source_file`, manifests, run jsons) stay the logical repository paths, so a run into DIR
  is byte-identical to a normal run. DIR must lie outside the repository's `results/`, `manifests/`, `reviews/`,
  `data/`, `workflow/` and `config/` (refused before anything is created). Without the override nothing changes.
  In override mode the gene-model sub-module (stage 11a, another team's code) is NOT run: its outputs are read from
  `results/integrated/gene_models/` or from `ADHESOME_GENE_MODELS_DIR`. Module 08's `51_comparative_effects.py` and
  module 09's `13_enrichment_prespecified.py` derive their root from their own file and read / write fixed paths under
  it (`results/integrated/...`, `results/orthology/`); in override mode 03b / 05 run byte copies of them from a
  temporary shadow root inside DIR (`intlib.shadow_root`), so nothing is written into the repository and they read
  THIS run's tables.
* **Clean state**: `run_all.sh --outdir <empty dir>` needs no file of a previous run. Inventory of what the module
  reads from its own output tree (round-1 code) and how each is handled: (a) self-dependencies, fixed: step 08 read
  its own `key_numbers_removed.tsv` / `key_numbers_changes.tsv` (now computed in memory), step 12 required
  `manifests/integration_outputs.tsv` of step 9b (now declared as a later-step output); (b) static frozen inputs,
  moved to the tracked `config/frozen/round0_baseline/` (README, `SHA256SUMS`, verified on every load,
  `intlib.frozen`): the round-0 `key_numbers.tsv` and `consistency_issues.tsv` (were read from the git-ignored
  `reviews/round1/reviewer3/scratch/repo/`), `superseded_round0/*`, `work/adhesion_families.tsv.before_integrin_merge`
  (was in the git-ignored `work/`); (c) outputs of stage 11a: `results/integrated/gene_models/` (input, read in place);
  (d) tool caches: the DIAMOND tables `work/crosswalk/{gb2wb,wb2gb}.tsv` (whole-proteome search; step 01 never
  re-validates them) are always seeded in override mode, sha256-checked against the tracked `cache_inputs.sha256`;
  the minimap2 alignments `work/crosswalk/gb_cds_vs_wbps.sam` and `work/assembly_map/*.sam` are recomputed (minimap2
  from `MINIMAP2_BIN`, else `tool_minimap2` of `config/paths.yml`; ~25 s with 2 threads; identical alignments to the
  cache) or, with `--skip-mapping`, seeded the same way (`join_loci.py` still re-maps if the query rows changed).
  Cache source: `ADHESOME_INTEGRATED_CACHE` (default `results/integrated/work/`); re-declare the checksums after a
  deliberate cache change with `python workflow/11_integration/00_static_inputs.py --write-cache-sums`.
* **Tests**: `tests/test_output_root.py` (fast: override resolution, the step-order check - an AST scan of every step
  that fails if a step reads an output-tree file before an earlier step wrote it -, frozen checksums, materialisation
  and cache seeding), `tests/test_lint_strict.py` (fast), `tests/test_clean_state.py` (slow, opt-in:
  `ADHESOME_RUN_SLOW=1` or `make integration-clean`; runs the module into an empty temporary directory and requires
  every produced file to be byte-identical to `results/integrated/`, the manifests and the response files).
* **Strict numbers lint** (`--strict` or `ADHESOME_LINT_STRICT=1`; step 11): the same reports are written, then the
  run fails (exit 4) with a to-do list if (i) a module `SUMMARY.md` has no registered claim, or none of its claims is
  linked, (ii) a `known_mismatch_not_editable` claim still mismatches (status `linked_mismatch_known`), (iii) a key of
  `key_numbers.tsv` has status `from_report_text`. Default behaviour is unchanged; the final integration must clear the
  list before the strict run can pass.

**Key statuses** (`key_numbers.tsv` column `status`): `ok`; `pending` (data not yet available); `from_report_text`;
`external_literal`; `legacy_rule` (a legacy threshold rule or a superseded membership rule, not a finding); `withdrawn`
(a round-0 value of a withdrawn claim, or a key whose statement is withdrawn or superseded, e.g. the assembly-based
isolate SNVs, the round-0 model labels of the 15 assessable loci, the assembled TSOL18 / TSOL16 loci per assembly, the
interim egg rule). Status changes are made in `08_key_numbers.py` `STATUS_OVERRIDES` (reason appended to the
definition); the template test allows `withdrawn` keys only in the claims-withdrawn and old -> new sections.

**Independent audit of the round-1 synthesis** (`manifests/integration_independent_audit.md` / `.tsv`): resolved by
template wording and by keys added in `08_key_numbers.py` `audit_r1_keys()` (added keys only; each read from the primary
table and filter the auditor used: member table, `fn3_*` cluster tables, phylogeny clade stability, membership sweep,
OG0000011 composition, secretory-family assessment, locus-benchmark curated set, negative control, canonical enrichment
run). The renderer shows `adhesome_strict_per10k` / `adhesome_permissive_per10k` with one decimal (display only).

**Manifests of the integration** (`manifests/integration_*`): `integration_outputs.tsv` / `integration_versions.tsv`
(step 9b); `integration_summary_fixes.tsv` (every edit of a module summary, summary renderer, README or other module's
file made by the integration, with old and new text; read by steps 07 and 08); `integration_round2_observations.tsv`
(inconsistencies the integration could not remove; quoted in SYNTHESIS section 9); `integration_stale_summary_inventory.tsv`
and `integration_safe_deletion_candidates.tsv` (clean-up inventories, nothing deleted).

**Inputs that are other modules' markdown** (keys with status `from_report_text` in `key_numbers.tsv`; a change of
wording there can break the parser, and the number is only as good as the note): `manifests/library_summary.md`
(reference-library sizes, `library_*`), `config/adhesion_families.README.md` (PF20805/6 entry counts,
`integrin_pfam_*`), `results/read_based/variants_family_headlines.md` (L013 deletion size,
`read_l013_deletion_bp_report`). The consistency audit (step 07) additionally QUOTES statements from module
SUMMARY/README files and review notes as claims; their current values are always computed from tables.

`intlib.py` holds the shared paths and helpers: `INPUTS` declares every upstream table and the columns each step reads
(`read_input()` fails with file + column; `tests/test_schema.py` checks all of them), the counting rule, the R3-30
issue-count helper and the WP-E plug-in (`INPUTS['wpe_*']` declare the gene-model tables and columns it reads). Steps run under `nice -n 10` with at most 2 threads; no step writes into
`data/search/`, `data/loci/` or another module's directories (03b and 05 call module-08/09 scripts and move their
prefixed outputs out of `results/adhesome/` / `results/orthology/`).

## Decisions this module makes (revision round 1)

1. **Canonical OAF definition = the module-10 round-1 unit-level rule** (`results/antigen_family/family_union_genes.tsv`):
   every FnIII-like unit is classified against reference units of other species with fixed bit floors and a 10-bit
   margin. The round-0 whole-protein test, the module-08 homology label and the module-09 profile rule are superseded
   (kept for comparison in `antigen_family_reconciliation.tsv`).
2. **Counting rule** (`intlib.COUNTING_RULE`): every gene is counted once, in one of `OAF_only` (family_class
   OAF_member), `OAF_oncA_mixed`, `oncA_like_only` (family_class oncA_like). "OAF unit-bearing genes" = OAF_only +
   mixed (the family's gene count; T. solium WBPS 39 + 3 = 42); "oncA-like unit-bearing genes" = oncA_like_only + mixed
   (15 + 3 = 18); the union = the three classes (57). The two unit-bearing counts overlap by the mixed genes and are
   never added; a table showing both also shows the mixed count. `family_associated_noFnIII` genes (3) are not members.
   Module 10's own column `OAF_only` is an architecture (no generic unit either) and differs from the class.
3. **Adhesome:** OAF unit-bearing genes carry the `taeniid_onco_antigen` family (module-08 class rule, imported
   verbatim); oncA-like-only genes get no family label and enter only through their own domain evidence (Pfam fn3 ...),
   as in module 08; the `oncA_like_FnIII_group` count row = oncA-like unit-bearing genes. The rebuilt table gives the
   same counts as module 08's membership patch (03b compares: 0 differences), so module 08's round-1 stability and
   decision tables stand without a re-run.
4. **Two topologies, named everywhere (R3-31):** `in_strict` = module-08 gene-level topology (T. solium only);
   `in_strict_uniform` = uniform DeepSig + Kyte-Doolittle topology used for every cross-species range; the cross-species
   permissive set excludes T. solium secretome-only InterPro genes. Key numbers carry `__strict_uniform_xspecies` /
   `__permissive_xspecies` and a `definition_set` column; `tests/test_definitions.py` checks that a T. solium value
   quoted next to a range has the range's definition.
5. **Withdrawn statistics:** cross-species rank-test p/q values, standardised scores, the effect-size statistic, the
   outlier flag (all withdrawn) and the 21 enrichment tests. Kept: counts, rates, ranges, log2 ratios, module 08's
   stability calls (`call_stability.tsv`, `depletion_statements_decision.tsv`), `51_comparative_effects.py` output and
   ONE pre-specified odds ratio with its exact CI (`13_enrichment_prespecified.py`, called on the canonical table).
6. **Calibrated expression:** egg evidence = `egg_rna_evidence` (spliced fragments per library) of
   `results/expression/egg_evidence_genes.tsv` (`egg_evidence_class` only with `recommended_use`); activation =
   `activation_response.tsv` (6 successive-phase contrasts, |LFC| > 1 test, one BH). The TPM >= 1 egg flag, exon-RPM egg
   evidence and the 5-contrast rule are retired; egg TPM columns are raw values documented as not evidence.
7. **Gene models: evidence-graded rule, no source wins by default (WP-E plug-in).** All model-dependent logic of step 04
   is behind `intlib.load_model_overrides()` (`# WP-E PLUG-IN POINT`; columns in `intlib.MODEL_OVERRIDE_COLUMNS`), which
   reads `results/integrated/gene_models/{model_selection,model_features_all,model_integrity,family_member_table}.tsv`
   keyed on the WBPS gene id and the module-10 locus id, and fails with file + column if a required column is missing.
   Rule (`gene_models/definitions.tsv` E2_selection): the annotated / round-0 model is kept unless (i) it is
   contradicted by RNA or (ii) a candidate has strictly more introns with NON-marginal RNA support and keeps every
   RNA-supported intron of it; the candidate must have no read conflict, and marginal-only support (exactly 2
   fragments, or caveat-library ESTs only) never triggers a replacement. The round-0 rule "a complete curated module-10
   model replaces a WBPS19 model that module 10 labels wrong" is RETIRED (RNA contradicts several curated models, among
   them L084 and L060; key `wpe_curated_models_contradicted`). Every family / oncA-like / family-associated row carries `model_used` (selected model id),
   `model_selected_source` (WBPS / curated / locus_model / read_corrected_automatic / hybrid_automatic),
   `model_evidence_class`, `model_support_strength`, `model_evidence_sources`, `needs_manual_review`, integrity and
   `corrected_name`; effective length / SP / topology / secretion-anchor prediction / `surface_candidate_effective` come
   from the selected model. `surface_candidate_effective` is a LEGACY NAME for "adhesion-type domain predicted
   extracellular" (a prediction, not localisation). Rows whose selected protein differs from WBPS19 carry
   `wbps19_columns_caveat` (expression, host similarity, orthology and cross-species columns were computed on the WBPS19
   protein / transcript). Where RNA is silent the round-0 incumbent is kept: some genes keep a curated model without RNA
   support (`wpe_genes_curated_incumbent_without_rna_support`; consistency C42, undecided, round 2). `model_plugin_effect.tsv` lists every row whose
   model or model-dependent call differs from phase 1; strict membership is unchanged (all genes with a changed protein
   are in the topology-independent OAF architecture class; the step asserts it).
8. **The crosswalk is used in its validated form only** (1:1 relations) for the UniProt cross-check.

## Changes made outside this module's directories (the two that were authorised)

* `config/adhesion_families.tsv`: PF20805/PF20806 (+ IPR048285/IPR048286) added to `integrin`, merging
  `workflow/08_adhesome/family_definition_supplement.tsv`. Accessions checked against `data/pfam/Pfam-A.hmm.dat.gz`
  and the InterPro API. The row as it was before is kept in
  `results/integrated/work/adhesion_families.tsv.before_integrin_merge`; the rationale, the library impact and the
  "no rebuild needed" argument are in `config/adhesion_families.README.md`.
* `data/proteomes/tsol_gb__tsol_wbps.crosswalk.validated.tsv`: new file. The original crosswalk is untouched.

## join_loci.py (locus join, round 1)

```bash
MINIMAP2_BIN=/path/to/minimap2 python workflow/11_integration/join_loci.py   # place rows + join finished datasets
python workflow/11_integration/join_loci.py --skip-mapping                   # reuse placements if rows unchanged
```

* A dataset is joined only when `data/loci/<ds>/<ds>.loci_final.tsv` exists (07_run/validate_loci.py:
  `high_confidence`, `hc_fail_reasons`, `adhesome_set`, domain confirmation); otherwise it is `pending`. No fallback to
  `loci_annotated` / `loci.tsv`, no recomputed high-confidence rule (MIGRATION item 5). Round 1: only `tsol_wbps`
  (production E-value-anchor loci: 5,912 loci, 1,467 high-confidence, 281 adhesome-set, 15 novel; positive controls
  6/6); `tsol_mex`, `tsol_hua`, `tsol_pun` are pending. The bit-score rule of `workflow/04_loci_next` is not migrated;
  the validation team's numbers under it are reported in `loci_join_summary.tsv` (`reported_bits_v*`).
* The inherited best-target family label (6.3 % precision) is never joined: only `domain_family` /
  `family_domain_status` (`unverified_no_pfam_signature` for families without a Pfam signature) and `adhesome_set`.
* Cross-assembly presence = the validation team's sequence-placement state (present / present_degraded /
  not_assessable), tagged `sequence_placement_only_reciprocal_pending`; never a boolean.
* minimap2 placements (`cds_maps_to__<ds>`) are keyed by gene / locus id and reused only if the query FASTA is unchanged.
* `wbps_adhesome_set_loci.tsv` / `wbps_novel_loci.tsv` join the validation team's per-locus verdicts by locus id
  (bit-rule survival, support rules v0/v1/v2 as reported, TE/copy-number filter, intact ORF, cross-assembly states).

**Tests** (`python -m pytest -q -p no:cacheprovider workflow/11_integration/tests workflow/11_integration/gene_models/tests`):
join_loci (synthetic production schema, pending without loci_final, raw label never emitted, three-state presence,
real WBPS numbers), counting rule, definitions (R3-31), consistency counts (R3-30), schema of every declared input, the
WP-E plug-in (`test_model_plugin.py`: a missing column fails with file + column; TSOL18 uses the curated RNA-supported
model; the L084 / L060 hybrids are used and predicted GPI-anchored; TsM_000085200 keeps its WBPS19 model; no round-0
model columns; no candidate-tier path is read), the grep for withdrawn statistics / the retired egg flag, the numbers
lint (`test_numbers_lint.py`, incl. `test_template_is_clean`, which passes on the round-1 template, the wording rules
outside the claims-withdrawn section and `withdrawn` keys only in sections 5 / 6), the generated synthesis tables, the
module-summary lint, the response checks (`test_response.py`) and the step order (`test_manifest_order.py`: 08 < 09
--plan < 10 < 11 < 12 < 09 --manifest; 11a first, without `--clean`; step 08 never reads a rendered output of step 11
or 12; manifest fixed point); plus the gene-model sub-module's own tests.

## Outputs

See the file table at the end of `results/integrated/SYNTHESIS.md`, and `manifests/integration_outputs.tsv` for sizes
and sha256 of each one. The synthesis is generated: do not edit `SYNTHESIS.md`, edit `synthesis_template.md` (every
`{{name}}` must exist in `key_numbers.tsv`, otherwise rendering fails).
