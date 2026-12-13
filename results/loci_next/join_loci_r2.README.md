# `join_loci_r2.patch` -- module-11 locus join on the FIXED round-2 rule (not applied)

Delivered by the loci team for the integration lead. Nothing under `workflow/11_integration/` or
`results/integrated/` was edited or written. Contract of the input tables: `results/loci_next/SCHEMA.md`.
Triage items closed by it: S3-07 / R1-29 / R1-32 (WP2-E: "join_loci.py silently falls back to an old rule";
"module 11 join_loci.py must read the set, the domain family and te_domain").

| item | value |
|---|---|
| base file | `workflow/11_integration/join_loci.py` |
| base sha256 | `853e15b1e24c1faa8612667b8d08237ea65aa8cc86129e56d77294d735fb21f4` |
| base mtime | 2026-12-12 09:10:54.886 -0500 (24,438 bytes; re-checked unchanged at the end of this work) |
| patched copy | `data/loci_next/join_loci_patch/join_loci.py` (base copy: `join_loci.base.py`) |
| patch | `results/loci_next/join_loci_r2.patch` (`diff -u`, paths `a/`/`b/workflow/11_integration/join_loci.py`) |
| tests | `tests/v2/test_next_join_contract.py` (42 tests; loads the patched copy by path) |

## What the patch does

1. Reads ONLY `results/loci_next/<ds>/<ds>.loci_final.tsv` (default `--loci-root results/loci_next`); a root under
   `data/loci` is refused; no class is recomputed. The old score-vote columns are excluded at read time
   (`usecols` without `library_*`), so they cannot reach any output.
2. Fails (exit != 0, `[join_loci] ERROR: ...`, exception `LocusContractError`) -- never falls back, never marks
   pending silently -- when: a required column is missing (`REQUIRED`: coordinates/segments/scores used,
   `annotation_status`, `high_confidence`, `hc_rule`, `hc_fail_reasons`, `locus_rule_id`, `family_locus`,
   `family_locus_basis`, `families_on_locus`, `fn3_unit_class`, `domain_confirmed`, `domain_confirmed_set`,
   `high_confidence_v0/_v2`, `domain_confirmed_set_v0/_v2`, `te_domain`, `te_class`, `copy_number_80`,
   `orf_intact_over_domain`, `novel_locus_filter`, `te_filter_reasons`, the six flags); an old-rule column is present
   (`family`, `family_vote_frac`, `best_target_family`, `family_cluster`, `family_confirmed`, `family_domain_status`,
   `domain_family`, `adhesome_set*`); `locus_rule_id` is not the single value `LOCUS_RULE_ID =
   bits63_43_supportv1_domainfamily_r2`; `hc_rule` is not support rule v1; `workflow/04_loci_next/fixed_rule.json`
   is readable and its `locus_rule_id` differs from the constant (unreadable: warning, constant only);
   `data/loci_next/<ds>/RULE.json` is missing, names another rule, or has `code_matches_fixed_rule` != true.
3. A dataset without a fixed-rule table is an error; with the new flag `--allow-pending` it is `pending`
   (interim runs: today tsol_hua, tsol_pun). `tsol_wbps` missing is always an error. The final integration run must
   be made WITHOUT `--allow-pending`.
4. Family per row = `family_locus` (+ `family_locus_basis`); set = `domain_confirmed_set`. Summary carries no
   per-family locus count (`n_loci_adhesome_set_no_pfam_signature` -- in effect an OAF count -- is dropped).
5. Cross-assembly: reads `results/loci_next/crossasm/tsol_wbps.locus_presence_matrix.tsv` (`--presence`); checks
   columns (`state__/reason__/reciprocal__/wga__<B>`), `locus_rule_id`, `crossasm_mode == reciprocal_wga_r2`, the
   four states, and that its locus ids AND coordinates equal the WBPS fixed-rule table; writes
   `locus_presence__<B>` = `<state> [reciprocal_wga_r2]` (`no_wbps_locus` if the row has no WBPS locus); an assembly
   not in the matrix (or no matrix) is an error, `pending` with `--allow-pending`.
6. `wbps_domain_confirmed_set_loci.tsv` replaces `wbps_adhesome_set_loci.tsv`; every per-locus verdict comes from the
   fixed-rule table itself. The round-1 side tables (`read_input`: `loci_bit_effect`, `loci_novel_hc`,
   `loci_v2_evalue`, `te_filter`, `crossasm_matrix`, `loci_controls`, `loci_classes`) carry PRODUCTION-rule locus ids
   and are no longer read. `locus_membership` (module-10 r1 loci) is still joined by coordinates.
7. Sensitivity rows (`reported_<tag>_*`, tags `bits_v0/v1/v2`, `evalue_v0/v2`) for every available assembly from
   `results/loci_next/<ds>/<ds>.sensitivity_rules.tsv`; positive controls from
   `results/loci_next/tsol_wbps/tsol_wbps.positive_controls.tsv` (method `gene_model`).
8. Unchanged: placement (`wbps_blocks`, `query_fasta`, `map_rows`, `sam_blocks`, minimap2 call), `assign`
   (MIN_OV 30 bp, best = highest `best_chain_bits`), `--skip-mapping/--no-mapping/--threads`, outputs via intlib
   `OUT` (so `ADHESOME_INTEGRATED_OUT` works). Unused imports `numpy`, `INPUTS` removed.

## Apply and test

```bash
cd <repo>
sha256sum workflow/11_integration/join_loci.py          # must be 853e15b1...; otherwise re-make the patch
patch -p1 --dry-run < results/loci_next/join_loci_r2.patch    # or: git apply --check results/loci_next/join_loci_r2.patch
patch -p1 < results/loci_next/join_loci_r2.patch
PYTHONDONTWRITEBYTECODE=1 python -B -m pytest -q -p no:cacheprovider tests/v2/test_next_join_contract.py
# interim run (2 of 4 assemblies, no presence matrix yet):
python workflow/11_integration/join_loci.py --skip-mapping --allow-pending
# final run (all four tables + presence matrix present):
python workflow/11_integration/join_loci.py --skip-mapping
```
`test_patch_applies_to_current_join_loci` applies the patch to a temp copy of the CURRENT file and compares it with
the patched copy (passes trivially once applied) -- it fails immediately if `join_loci.py` changes again.
After applying, `workflow/11_integration/tests/test_join_loci.py` will fail (it is written for the round-1 schema);
`tests/v2/test_next_join_contract.py` is its replacement (the patched copy path `PATCHED` in it can then point to
`workflow/11_integration/join_loci.py`).

## Column mapping

Master (`tsol_adhesome_master.tsv`, per assembly `<ds>`; the patched `join()` drops the obsolete names if present):

| old column | new column | reason |
|---|---|---|
| `locus_ids__<ds>`, `locus_best__<ds>` | unchanged | same meaning |
| `locus_domain_family__<ds>` | `locus_family__<ds>` | value = `family_locus` (config family, `oncA_like_fn3` or `family_unconfirmed`); `unverified_no_pfam_signature` no longer exists (OAF loci are confirmed by the unit rule) |
| -- | `locus_family_basis__<ds>` (new) | `pfam_domain` / `oaf_unit_rule` / `oncA_like_unit_rule` / `none` |
| `locus_family_domain_status__<ds>` | dropped | described the OLD label's confirmation |
| `locus_annotation_status__<ds>` | unchanged | new value `not_applicable_no_annotation` (tsol_hua, tsol_pun) |
| `locus_n_nonself_targets__`, `locus_best_tcov__` (=`best_chain_tcov`), `locus_best_evalue__` (=`best_chain_evalue`, per-ORF, own DB) | unchanged | same source columns (hc itself uses `best_tcov` / `best_chain_evalue_std`) |
| `locus_high_confidence__<ds>` | unchanged | same definition (validate_loci v1), now from the fixed-rule table |
| `locus_in_adhesome_set__<ds>` | `locus_in_domain_confirmed_set__<ds>` | set = hc AND domain_confirmed (old: hc AND (old label confirmed OR no Pfam signature)) |
| `locus_flags__<ds>`, `locus_overlap__<ds>`, `locus_data_status`, `cds_maps_to__<ds>`, `cds_map_identity__<ds>` | unchanged | (`locus_data_status` never says "search running" any more) |
| `locus_presence_seqplacement__<B>` | `locus_presence__<B>` | four states, mode `reciprocal_wga_r2` instead of the three-state sequence placement |

`loci_join_summary.tsv` (one row per assembly):

| old column | new column | reason |
|---|---|---|
| `dataset`, `status`, `locus_file`, `note` | unchanged | |
| -- | `rule_json` (new) | path of the checked RULE.json |
| `locus_rule` | unchanged name | text = rule id + one-line description from `fixed_rule.json` |
| `n_loci`, `n_loci_clean`, `n_loci_high_confidence`, `n_loci_novel_high_confidence` | unchanged | `not_applicable_no_annotation` for novel counts of unannotated assemblies |
| `n_loci_family_domain_confirmed` | `n_loci_domain_confirmed` | family confirmed on the locus (new definition) |
| `n_loci_adhesome_set` | `n_loci_domain_confirmed_set` | set changed |
| `n_loci_adhesome_set_novel` | `n_loci_domain_confirmed_set_novel` | set changed |
| `n_loci_adhesome_set_no_pfam_signature` | dropped | per-family count (OAF) -- paper policy |
| -- | `n_loci_domain_confirmed_set_novel_te_pass` (new) | was `te_filter_verdict` of `wbps_novel_loci.tsv` (key `loci_novel_adhesome_set_te_filter_pass`) |
| `master_adhesome_genes`, `..._with_locus`, `..._with_hc_locus`, `master_oaf_unit_bearing_rows(_with_locus)` | unchanged | |
| `master_adhesome_genes_with_adhesome_set_locus` | `master_adhesome_genes_with_domain_confirmed_set_locus` | set changed |
| `master_adhesome_genes_domain_family_agrees` | `master_adhesome_genes_locus_family_agrees` | family source changed; = the key name 08 already uses |
| `positive_controls_recovered(_high_confidence)` | unchanged | source `results/loci_next/tsol_wbps/tsol_wbps.positive_controls.tsv` |
| `adhesome_set_loci_surviving_bit_rule` | dropped | the fixed rule IS the bit rule |
| `reported_bits_v{0,1,2}_loci`, `..._high_confidence` | unchanged | now every available assembly, from `sensitivity_rules.tsv` |
| `reported_bits_v*_adhesome_set(_novel)` | `reported_bits_v*_domain_confirmed_set(_novel)` | set changed |
| -- | `reported_evalue_v0_*`, `reported_evalue_v2_*` (new) | production E-value rule as sensitivity row |
| `reported_source` | unchanged | `results/loci_next/<ds>/<ds>.sensitivity_rules.tsv` |

Side files:

| old | new | reason |
|---|---|---|
| `wbps_adhesome_set_loci.tsv` | `wbps_domain_confirmed_set_loci.tsv` | set changed; the old file is NOT deleted by the script (remove the stale copy) |
| `wbps_novel_loci.tsv` | unchanged name | = novel rows of the new table |
| cols `domain_family`, `family_domain_status` | `family_locus`, `family_locus_basis`, `families_on_locus`, `fn3_unit_class` | |
| `bit_rule_63_43_survives`, `bit_rule_status_changes`, `hc_support_v0/_v1/_v2`, `support_rule_source`, `hc_support_v2_evalue_anchors` | `high_confidence` (= v1), `high_confidence_v0`, `high_confidence_v2`, `domain_confirmed_set_v0`, `domain_confirmed_set_v2` | production-rule ids; replaced by columns of the fixed-rule table |
| `te_filter_class`, `te_filter_copy_number`, `intact_orf_over_domain`, `te_filter_verdict`, `te_filter_reasons` | unchanged names | values from the fixed-rule table (`te_class`, `copy_number_80`, `orf_intact_over_domain`, `novel_locus_filter`, `te_filter_reasons`) |
| `presence_seqplacement__<B>`, `presence_reason__<B>` | `presence__<B>`, `presence_reason__<B>`, `presence_reciprocal__<B>`, `presence_wga__<B>` | new matrix (only B present in it) |
| -- | `best_chain_evalue_std`, `best_tcov`, `te_domain` (new) | the hc inputs |
| `locus_rule` | unchanged name | = rule id |

## Downstream code in module 11 that must be adjusted (not edited by us)

| file:line | what |
|---|---|
| `04_build_master.py:53-62` | `LOCUS_COLS`: rename `locus_domain_family__`→`locus_family__`, add `locus_family_basis__`, drop `locus_family_domain_status__`, `locus_in_adhesome_set__`→`locus_in_domain_confirmed_set__`, `locus_presence_seqplacement__`→`locus_presence__` (otherwise the new columns are appended at the end of the master; join drops the old ones) |
| `04b_data_dictionary.py:32-33` | `LOC` source → `results/loci_next/<dataset>/<dataset>.loci_final.tsv` (fixed rule); `XA` → `results/loci_next/crossasm/tsol_wbps.locus_presence_matrix.tsv` (four states) |
| `04b_data_dictionary.py:147, 157-169` | patterns for the renamed/new/dropped columns above; `locus_annotation_status` add `not_applicable_no_annotation`; `locus_high_confidence` text (fixed-rule table, not 07_run) |
| `08_key_numbers.py:502-515` | `n_loci_adhesome_set(_novel)` → `n_loci_domain_confirmed_set(_novel)`; `master_adhesome_genes_with_adhesome_set_locus` → `..._domain_confirmed_set_locus`; `src_col` special case (513) no longer needed; descriptions ("production E-value anchor rule", "adhesome-set") |
| `08_key_numbers.py:516-521` | `reported_{st}_adhesome_set(_novel)` → `reported_{st}_domain_confirmed_set(_novel)`; sources `results/loci/wbps_controls.tsv`, `classes_confidence_tsol_wbps.tsv` → `results/loci_next/...positive_controls.tsv`, `sensitivity_rules.tsv` |
| `08_key_numbers.py:523-552` | `locval_*` keys read PRODUCTION-rule benchmark tables (`*_production_evalue.tsv`, `negctrl_summary.tsv`, `te_filter_tsol_wbps_summary.tsv`): fixed-rule equivalents are `results/loci_next/benchmark/*` and `r2_key_numbers.tsv` (decision for the integration lead) |
| `08_key_numbers.py:555-560` | `wbps_adhesome_set_loci.tsv` → `wbps_domain_confirmed_set_loci.tsv`; `presence_seqplacement__<B>` → `presence__<B>` (`str.startswith("present")` still works; `absent` now possible); key names `loci_adhesome_set_*`; `te_filter_verdict` unchanged |
| `08_key_numbers.py:973-979` | `reported_bits_{v}_adhesome_set(_novel)` → `..._domain_confirmed_set(_novel)`; "bit-score rule (not migrated)" wording |
| `08_key_numbers.py:980-984` | `locval_crossasm_genome__<ds>` reads `results/loci_validation/crossasm_tsol_wbps__vs__<ds>_summary.tsv` (round-1 production loci, three-state): → `results/loci_next/crossasm/tsol_wbps__vs__<ds>.summary.tsv` |
| `08_key_numbers.py:1304` | removed-key regex: add the retired `loci__n_loci_adhesome_set*` / `loci_bit_rule__*adhesome_set*` keys |
| `10_render_synthesis.py:276-278` | `t_loci` renames `n_loci_adhesome_set(_novel)` → new names (label "adhesion-domain set" can stay) |
| `07_consistency_checks.py:371-376` | C30 text ("adhesome_set flag only (281 loci, 15 novel)") |
| `07_consistency_checks.py:412-415` | C35 reads `adhesome_set_v1` of a production-era table |
| `09_inventory_manifest.py:154` | output name `wbps_adhesome_set_loci.tsv` → `wbps_domain_confirmed_set_loci.tsv` |
| `intlib.py:361-385` | INPUTS `loci_final_wbps`, `loci_controls`, `loci_classes`, `loci_novel_hc`, `loci_v2_evalue`, `loci_bit_effect`, `te_filter`, `crossasm_matrix` are no longer read by join_loci (only `loci_bit_effect_summary`, `family_precision` remain used by 07/08) |
| `run_all.sh:95` | add `--allow-pending` for interim runs only; none for the final run |
| `README.md:39, 203-225` | join_loci section (round-1 text) |
| `synthesis_template.md:396-421, 495-496, 552`; `response_summary_template.md:62, 159` | keys `loci__n_loci_adhesome_set*`, `loci_bit_rule__*adhesome_set*`, `loci_novel_adhesome_set_te_filter_pass`, `locval_crossasm_genome__*`, wording "not migrated" |
| `summary_number_claims.tsv:223-228` | claims C217-C222 tie `results/loci/wbps_validation.md` (production numbers) to `loci__*` keys that will now carry fixed-rule values |
| `tests/test_join_loci.py` (whole file) | round-1 schema (`family`, `adhesome_set`, `domain_family`), `locus_presence_seqplacement__`, `test_real_wbps_join_numbers` reads `data/loci/`: replace by `tests/v2/test_next_join_contract.py` |

## Scratch run (done; no shared file written)

`ADHESOME_INTEGRATED_OUT=<session scratchpad outside the repo> PYTHONPATH=workflow/11_integration python -B
data/loci_next/join_loci_patch/join_loci.py --master data/loci_next/join_loci_patch/scratch/master_copy.tsv
--no-mapping --allow-pending` (copy of `results/integrated/tsol_adhesome_master.tsv`, 422 rows). `find results
workflow tests config manifests reviews data -newer <stamp>` before/after: nothing outside
`data/loci_next/join_loci_patch/`; the real master's sha256 unchanged. Outputs copied to
`data/loci_next/join_loci_patch/scratch/scratch_out/`:

| | tsol_wbps | tsol_mex | tsol_hua / tsol_pun |
|---|---|---|---|
| status | available | available | pending |
| loci / clean / hc | 5,715 / 3,771 / 1,450 | 6,253 / 3,818 / 1,485 | -- |
| novel hc | 47 | 128 | -- |
| domain_confirmed / domain_confirmed_set | 293 / 244 | 301 / 241 | -- |
| domain_confirmed_set novel / of which TE-filter pass | 22 / 11 | 39 / 22 | -- |
| adhesome genes (356) with locus / hc locus / set locus / family agrees | 344 / 318 / 252 / 230 | 0 (rows not placed: `--no-mapping`) | -- |
| OAF unit-bearing rows (85) with locus | 62 | 0 (`--no-mapping`) | -- |
| positive controls recovered / hc | 6/6 / 5/6 | -- | -- |
| sensitivity hc v0 / v2, set v0 / v2 | 1,453 / 1,427; 245 / 227 | 1,489 / 1,456; 241 / 211 | -- |

All counts equal `results/loci_next/assembly_summary.tsv`. `wbps_domain_confirmed_set_loci.tsv` 244 rows,
`wbps_novel_loci.tsv` 22 rows (11 pass). Run 1: no presence matrix yet, `locus_presence__*` = `pending`.
Run 2 (same command, after `crossasm/tsol_wbps.locus_presence_matrix.tsv` appeared at 15:02; outputs in
`scratch/scratch_out2/`, master `scratch/master_copy2.tsv`): the matrix passed every check (rule id, mode, states,
ids + coordinates = WBPS table); `locus_presence__tsol_mex`: 389 `present [reciprocal_wga_r2]`, 1
`present_degraded [reciprocal_wga_r2]`, 32 `no_wbps_locus`; tsol_hua / tsol_pun `pending` (not in the matrix);
244 set loci: 242 present / 2 present_degraded in Mexico (WGA: 179 spanned contiguous, 61 locus aligned partial,
3 flanks discordant, 1 A flank short); summary identical to run 1.

## Not tested

* minimap2 placement on the other assemblies (`map_rows`; unchanged code) -- the scratch run used `--no-mapping`,
  so Mexico master counts are 0 there.
* The presence matrix with the Peruvian assemblies (today it holds tsol_mex only); `wga__<B>` values are passed
  through unchecked.
* tsol_hua / tsol_pun tables (unannotated path tested on synthetic tables only).
* A run without `--allow-pending` on real data (needs all four tables + matrix).
* Module-11 consumers (04/04b/07/08/09/10, templates, their tests) after the rename -- listed above, not run.
