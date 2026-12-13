# Round 2 implementation report — WP2-E, locus layer of the genome-wide translated search

Team lead report, 12 December 2026, 16:30 local. Scope: S3-07, S3-08, S3-09 (reduced), R1-32, R1-29.
The locus layer is a supplementary resource and a methods validation (ruling 2). It cannot count genes.

**Phase A is finished and verified. Phase B has NOT run: the production driver is still searching `tsol_hua`
(PID 1132378 alive at 16:26; `tsol_pun` follows; expected end 07:00–10:00 on 13 December).** Nothing in
`data/search/`, `data/loci/`, `workflow/03_search/`, `workflow/04_loci/`, `workflow/07_run/` was written or edited,
no GPU job was started, no process of the driver was touched. No commit.

## 0. Numbers first

All numbers are in `results/loci_next/r2_key_numbers.tsv` (187 rows: name, value, definition, source file).
Fixed rule id: `bits63_43_supportv1_domainfamily_r2` (`workflow/04_loci_next/FIXED_RULE.md`, `fixed_rule.json`).

| question | round 1 | round 2 (fixed rule) | file |
|---|---|---|---|
| Family-label precision, WBPS (clean annotated loci in Pfam-defined families that sit on a gene carrying that family's Pfam domain) | 6.3 % (196 / 3,108; library vote) | **96.3 % (155 / 161; domain on the locus)** — the denominator shrinks from 3,108 to 161 because the label is now given only where a domain is found on the locus | `benchmark/bench_family_precision_tsol_wbps.tsv` |
| Recall of the 249 WBPS genes with a Pfam-GA adhesion domain, clean loci | any locus 240 / 249 (96.4 %); vote label strict 85.5 %, lenient 93.6 % | any locus 240 / 249 (96.4 %; high-confidence loci 246 / 249); a locus confirming one of the gene's families 215 / 249 (86.3 %); `family_locus` equal to the gene's primary family 173 / 249 (69.5 %) | `benchmark/bench_family_recall_tsol_wbps.tsv` |
| Curated oncosphere-antigen loci (71 WBPS rows of module 10) | 50 found; labelled fn3 38, antigen family 12 | 50 found (41 clean, 23 high-confidence); **all 50 labelled OAF** by the module-10 unit rule (not independent: the same rule defined the curated set) | `benchmark/bench_curated_family_*_tsol_wbps.tsv` |
| Loci, WBPS | 5,912 (production E-value rule); high-confidence 1,467; "adhesome set" 281; 15 of them without a gene model | **5,715 loci; clean 3,771; high-confidence 1,450; domain-confirmed set 244; 22 of them without a gene model (11 pass the TE filter)** | `assembly_summary.tsv` |
| Loci, Mexico (GCA_001870725.1) | not available | **6,253 loci; clean 3,818; high-confidence 1,485; domain-confirmed set 241; 39 without a GenBank gene model (22 pass the TE filter)** | `assembly_summary.tsv` |
| Same-isolate calibration of "absent" (WBPS ↔ Mexico) | one direction, placement only: 0 absent of 5,912 | reciprocal, with whole-assembly alignment: **0 absent in both directions** (0 / 5,506 and 0 / 5,649 assessable loci; one-sided 95 % upper bound 0.054 % and 0.053 %; high-confidence loci ≤ 0.21 %); not assessable 3.7 % and 9.7 %; reciprocal locus pairs for 94.3 % and 92.4 % of placed loci | `crossasm/calibration_same_isolate.tsv` |
| Saturation, WBPS | "0 of 2,099 ORFs" (pooled) | 0 fixed-rule anchors lost; stratified one-sided 95 % bound 552 ORFs = 2.4 % of the 22,610 non-re-searched ORFs with hits (2.5 % of the 22,101 in sampled strata; the referee's figures reproduced exactly), 0.30 % of hit-less ORFs | `saturation/saturation_stratified_bound.tsv` |
| Saturation, Mexico (new, run today on CPU) | – | **19 of 874 sampled ORFs with hits lost a fixed-rule anchor** (25 anchor HSPs; 15 of the ORFs in the census near-boundary stratum); stratified bound 1,669 ORFs = 6.9 %; hit-less ORFs 0 / 500 (≤ 0.60 %). Loci re-called with all 250 lost HSPs: 1 extra locus (not high-confidence), 0 changes in the high-confidence or domain-confirmed set | same file, `saturation/README.md` |
| Negative control, production-equivalent | CPU lower bound only | **pending (phase B, GPU)**; the post-search half was smoke-tested on the round-1 CPU tables | §4 |

Sensitivity rows (the rule was fixed before these were looked at; they are reported, not adopted), high-confidence /
domain-confirmed set / high-confidence without gene model: WBPS fixed rule 1,450 / 244 / 47; bit anchors + v0
1,453 / 245 / 50; bit anchors + v2 1,427 / 227 / 24; production E-value anchors + v0 (5,912 loci) 1,467 / 247 / 50;
E-value + v2 1,441 / 229 / 24. Mexico: fixed 1,485 / 241 / 128; v0 1,489 / 241 / 132; v2 1,456 / 211 / 99; E-value + v0
(6,486 loci) 1,500 / 245 / 138. (`results/loci_next/<ds>/<ds>.sensitivity_rules.tsv`.)

## 1. Status per triage id

| id | status | what was done | evidence |
|---|---|---|---|
| **R1-32** family from the domain on the locus | done (WBPS, Mexico); Peruvian assemblies in phase B by the same command | `workflow/04_loci_next/locus_family.py`: `family_locus` = highest-precedence adhesion family with a GA-passing Pfam domain on the translated locus (families and precedence of `config/adhesion_families.tsv`, `b_route == yes`; legacy rows never confirm), or the frozen module-10 unit rule on the locus protein (≥ 1 OAF unit → `taeniid_onco_antigen`; oncA-like unit only → `oncA_like_fn3`, ranked just before `fn3`); otherwise `family_unconfirmed`. The library vote survives only as `library_vote_family`, `library_vote_frac`, `library_best_target_family`. The final table has no column `family`, `adhesome_set`, `family_confirmed` or `family_domain_status`; `domain_confirmed_set` = `high_confidence` AND `domain_confirmed`. 28 unit tests. | `results/loci_next/benchmark/`, `tests/v2/test_next_family.py`, `FIXED_RULE.md` §3 |
| **S3-07** one rule, one code version, re-derivation | done for WBPS and Mexico; migration prepared and pre-flighted on a scratch copy, not applied (driver alive) | Rule frozen in `fixed_rule.json` at 14:14, on WBPS only, before any Mexican locus was computed (sha256 of every rule file; two recorded amendments: a crash fix in the TE filter found on Mexico — WBPS outputs byte-identical before and after — and the cross-assembly tool, which does not define loci). `rederive_fixed_rule.sh <ds>`: copies of the kept hit tables (sha256-checked) → loci, classes, locus Pfam scan, module-10 units, family, TE filter, loci without gene model, tidy exports, `RULE.json`, one row in `assembly_summary.tsv`. WBPS 1,445 s / 3.8 GB, Mexico 1,664 s / 4.6 GB, one thread. The WBPS fixed-rule loci are byte-identical to the round-1 bit-rule loci (5,715; high-confidence 1,450; 47 without gene model); the E-value mode reproduces production for both assemblies. | `results/loci_next/<ds>/`, `data/loci_next/<ds>/RULE.json`, `assembly_summary.tsv` |
| **S3-09** reduced | done for WBPS and Mexico; production statistics per assembly; no leave-taxon-out recall, no GenBank benchmark (as ruled) | `saturation_stratified_bound.py` (exact Clopper–Pearson bound per stratum × stratum size, summed; census strata contribute their observed count; anchors recounted under the fixed rule). Mexico: 1,379 ORFs re-searched uncapped on CPU (census of both near-boundary strata, 50 per other stratum, 500 hit-less, 5 saturated controls identical to production pass 2; every pass-1 row reproduced). Positive controls (TSOL18, TSOL16, TSOL45 family, Tso31) found in both assemblies. | `results/loci_next/saturation/` |
| **R1-29** cross-assembly, with `not_assessable` | done for the same-isolate pair; four-way script ready | `cross_assembly.py`: reads the new columns; whole-assembly alignment (minimap2 asm5, asm10 as sensitivity) gives a site state per locus; `absent` now needs both the flank-spanned deletion of round 1 and a contiguous whole-genome alignment across the site; reciprocal mode run on real loci for the first time. `run_cross_assembly_r2.sh <ds…>` (pair: 253 s at one thread). | `results/loci_next/crossasm/` |
| **S3-08** GPU negative control | **prepared, not run** (needs the GPU after the driver) | step `negctrl` of `run_post_driver.sh`: 10.02 Mb reversed + the same 906 contigs dinucleotide-shuffled (checked: dinucleotide counts identical per contig; generator reproduces both files byte for byte), searched by the production script itself with a field-by-field proof of parameter identity, loci under the fixed rule as for an unannotated assembly, exact Poisson bounds per class. | §4 |

## 2. Benchmarks in detail (WBPS; all files under `results/loci_next/benchmark/`)

* **Precision per family, new label** (clean annotated loci): igsf 45 / 46, cadherin 27 / 28, egf 22 / 22, fn3 12 / 14,
  protocadherin 11 / 12, tsp1 7 / 7, ldla 6 / 6, laminin 5 / 5, cub 4 / 4, integrin 4 / 4, vinculin_talin 4 / 4,
  collagen 2 / 2, lectin_ctype 2 / 2, vwa 2 / 2, claudin 1 / 2, adhesion_gpcr 1 / 1. Old label for comparison:
  igsf 51 / 826, lectin_ctype 3 / 347, collagen 2 / 288, fn3 37 / 294 (fixed-rule loci). The new measure compares Pfam on the locus with
  Pfam on the gene model: it measures agreement between locus and gene model, not independent truth, and it
  rises mainly because the locus abstains (`family_unconfirmed`) where no domain is found.
* **Recall per family** (clean loci; gene has family F / a locus confirms F): cadherin 45 / 46, igsf 57 / 65,
  fn3 59 / 64, egf 27 / 34, ldla 11 / 12, protocadherin 11 / 11, tsp1 8 / 8, cub 5 / 5, laminin 5 / 5,
  vinculin_talin 5 / 5, integrin 4 / 5, vwa 2 / 2, lectin_ctype 2 / 3, **collagen 2 / 11** (the collagen loci are
  flagged low-complexity, as in round 1), **adhesion_gpcr 1 / 3, claudin 1 / 2, galectin 0 / 1**.
  The fall of primary-family recall (85.5 % → 69.5 %) is mostly by design: 26 fn3 genes are covered by loci that the
  unit rule calls OAF (14) or oncA-like (12), which rank before `fn3`.
* **Curated antigen loci**: of the 51 module-10 OAF / oncA-like / mixed genes that have a locus, 50 get the
  matching group (one oncA-like gene is called OAF). 51 further unit-route loci lie outside the curated rows
  (17 OAF, 34 oncA-like; 26 without a gene model) — they are listed, not interpreted
  (`bench_unit_route_loci_outside_curated_tsol_wbps.tsv`).
* **Not improved, and said so**: gene boundaries (both ends within 30 nt for 35 % of one-to-one pairs), short first
  exons (36.8 % of first exons under 90 nt recovered), merged loci (34 % of clean loci on truth genes) are unchanged —
  the fixed rule is the round-1 bit rule; round 2 changed the label, not the caller. Families whose route is
  InterPro-only or name-only (selectin, catenin, alpha_catulin, cam_named, lectin_other) cannot be confirmed on a
  locus: only Pfam is scanned (InterProScan on all loci was out of budget).
* If the low-complexity excuse of the high-confidence rule used `domain_confirmed` instead of the old vote-family
  confirmation, 0 loci would change class in WBPS and 0 in Mexico (reported, not adopted).

## 3. Per-assembly table and the loci without a gene model

`results/loci_next/assembly_summary.tsv` and the paper table `results/loci_next/table_S_locus_layer.tsv`
(two rows today; four after phase B).

| | WBPS19 | Mexico GenBank |
|---|---|---|
| size, contigs | 122,393,951 bp, 11,237 | 129,649,264 bp, 12,834 |
| ORFs searched / with a hit | 2,488,792 / 24,126 | 2,643,628 / 25,701 |
| HSPs c50 / self set | 4,487,312 / 27,461 | 4,554,641 / 28,936 |
| anchor HSPs / chains | 868,081 / 778,527 | 890,473 / 797,783 |
| loci / clean / high-confidence | 5,715 / 3,771 / 1,450 | 6,253 / 3,818 / 1,485 |
| domain-confirmed loci / set | 293 / 244 | 301 / 241 |
| without gene model: all / high-confidence / set | 1,957 / 47 / 22 | 2,731 / 128 / 39 |
| ... after the TE filter | 74 / 22 / 11 | 237 / 63 / 22 |
| saturated ORFs re-searched in pass 2 | 1,516 | 1,657 |

* The 22 WBPS set loci without a gene model are 10 Pfam-route loci (9 pass the TE filter) and 12 unit-route loci
  (6 OAF, 6 oncA-like; 2 pass). **The TE filter is not informative for unit-route loci**: it requires an intact ORF
  over a non-TE Pfam domain, which OAF loci do not have. Mexico: 15 Pfam-route (12 pass) and 24 unit-route (10 pass).
* Mexico has more loci without a gene model (2,731 against 1,957). I did not check locus by locus that this is the
  sparser GenBank annotation; the two counts must not be compared.
* The per-family string (`domain_confirmed_set_by_family`) is in the table file for quality control only; the paper
  reports no per-family locus counts (triage position).

## 4. Phase B — status and launch

**Not run.** At 16:26 the driver was in `tsol_hua` (pass-1 chunk 10). Launch when `data/search/driver.status` reads
`… all exited rc=0`:

```bash
cd <repository root>      # taenia-solium-adhesome-v2, branch redesign, env adhesome is activated by the script
DRY_RUN=1 bash workflow/03_search_next/run_post_driver.sh        # optional: evaluates every gate, changes nothing
nohup setsid bash workflow/03_search_next/run_post_driver.sh > /dev/null 2>&1 < /dev/null &
tail -f data/search_validation/post_driver/run.log
```

| step | what | wall clock | GPU |
|---|---|---|---|
| `gate` | driver PID dead, lock free, status and log say finished with rc 0, four `.done` markers, hit tables match their sha256, `run.params` identical across the four assemblies (→ `search_params_check.tsv`), no mmseqs, GPU free (≥ 4,096 MiB; the production search held about 805 MiB) | ~2 min | – |
| `negctrl` | reversed and dinucleotide-shuffled 10.02 Mb, each against `library_c50` and `self_set` with the production script; parameter-identity proof; fixed-rule loci; `results/loci_next/negctrl/` | 1.7–2.4 h | 1.6–2.3 h |
| `rederive` | `tsol_hua`, `tsol_pun` (alongside `negctrl`) | 25–28 min each | – |
| `crossasm` | four-way reciprocal comparison, 4 threads | ~10 min | – |
| `migrate` | default `MIGRATE=preflight`: scratch copy only | ~2 min | – |
| `final` | four-row summary and paper table, `SCHEMA.md`, `SUMMARY.md` | ~2 min | – |

Total about 2–2.7 h, of which 1.6–2.3 h on the GPU. A re-launch resumes (markers per step; the searches resume by
chunk; `FORCE=<step>` redoes one). Every refusal has its own exit code (script header). The gate stops with code 16
if a structure-prediction job is on the GPU (ruling: structure prediction first) — the operator decides;
`WAIT_FOR_GPU_MIN=<n>` waits instead.

**One decision is left to the operator / integration lead: applying the migration.** Copying the `_next` code into
`workflow/04_loci` breaks four existing tests that assert the old E-value rule through the production path
(`test_loci.py::test_different_targets_same_gene_one_locus`, `test_chaining.py::test_normalise_minus_strand_and_thresholds`,
`test_chaining.py::test_chain_requires_an_anchor`, `test_next_e2e.py::test_legacy_equivalence_on_synthetic_fixtures`).
My team may not edit existing test files, so the default only pre-flights the migration on a scratch copy
(today's verdict `GREEN_WITH_E2E_RETARGET`: with the two staged test patches nothing that passed before fails;
`results/loci_next/migration_preflight_verdict.md`). To apply it for real (backup tarball, real test run,
automatic rollback on any regression):

```bash
STEPS=migrate MIGRATE=apply ALLOW_LEGACY_TEST_PATCH=1 ALLOW_E2E_RETARGET=1 bash workflow/03_search_next/run_post_driver.sh
```

Applied, it touches: six files of the staged path rewrite (`workflow/03_search/{README.md,lib/common.sh}`,
`workflow/07_run/{README.md,run_all_genomes.sh,run_completeness.sh,postprocess_domains.sh}`), the seven migrated code
files (old versions kept in `workflow/04_loci/superseded_production_evalue/`), and — outside the three driver
directories — `data/library/clusters/support_clusters_c50.tsv.gz`, `manifests/search_code_manifest.tsv`,
`tests/v2/test_loci.py`, `test_chaining.py`, `test_next_e2e.py`. Until it is applied the fixed rule runs from
`workflow/04_loci_next`, which `MIGRATION.md` itself recommends; every number in this report is independent of the
migration.

Tested today: dry run on the real tree (gate refuses with code 10); 13 gate tests on fake search roots (each refusal
code); the post-search half of the control on the round-1 CPU hit tables (smoke only: 8 false loci, 3 clean,
0 high-confidence, 0 domain-confirmed in 10.02 Mb — the round-1 figures; 113 s); exact Poisson arithmetic; the
migration pre-flight. **Never executed for real:** the GPU control searches and the two-control summary, the
re-derivation of the Peruvian assemblies through this script, the four-way comparison, migration apply and rollback,
the final step with four assemblies.

## 5. Contract for `workflow/11_integration/join_loci.py` (patch, not applied)

Schema: `results/loci_next/SCHEMA.md` (every column of every table, generated from the real files by
`workflow/04_loci_next/schema/make_schema.py`). Patch: `results/loci_next/join_loci_r2.patch` (547 lines;
`patch -p1 --dry-run` and `git apply --check` pass on the current file, sha256 `853e15b1…5fb21f4`, unchanged since
09:10), patched copy `data/loci_next/join_loci_patch/join_loci.py`, notes `results/loci_next/join_loci_r2.README.md`,
42 tests in `tests/v2/test_next_join_contract.py` (one fails as soon as the base file changes).

What the patched script does:

1. Reads only `results/loci_next/<ds>/<ds>.loci_final.tsv`; a root under `data/loci` is refused; no class is recomputed.
2. **Fails** — no fallback, no silent `pending` — when a required column is missing; when an old-rule column is
   present (`family`, `adhesome_set*`, `family_domain_status`, `domain_family`, …); when `locus_rule_id` is not
   `bits63_43_supportv1_domainfamily_r2` or differs from `fixed_rule.json`; when `hc_rule` is not v1; when
   `data/loci_next/<ds>/RULE.json` is missing or `code_matches_fixed_rule` is not true; when a dataset's table is
   missing (allowed only with the new flag `--allow-pending`, for interim runs; `tsol_wbps` never).
3. Family per row = `family_locus` (+ basis); set = `domain_confirmed_set`; `library_vote_*` is never read.
4. Cross-assembly: `results/loci_next/crossasm/tsol_wbps.locus_presence_matrix.tsv`, four states, written as
   `<state> [reciprocal_wga_r2]`, never a boolean.
5. No per-family locus count in any summary.

| old column / file | new | 
|---|---|
| `locus_domain_family__<ds>` | `locus_family__<ds>` + `locus_family_basis__<ds>` |
| `locus_family_domain_status__<ds>` | dropped |
| `locus_in_adhesome_set__<ds>` | `locus_in_domain_confirmed_set__<ds>` |
| `locus_presence_seqplacement__<B>` | `locus_presence__<B>` |
| summary `n_loci_adhesome_set*`, `n_loci_family_domain_confirmed` | `n_loci_domain_confirmed_set*`, `n_loci_domain_confirmed` |
| `master_adhesome_genes_with_adhesome_set_locus`, `…_domain_family_agrees` | `…_with_domain_confirmed_set_locus`, `…_locus_family_agrees` |
| `n_loci_adhesome_set_no_pfam_signature`, `adhesome_set_loci_surviving_bit_rule` | dropped |
| `wbps_adhesome_set_loci.tsv` | `wbps_domain_confirmed_set_loci.tsv` (the old file must be deleted by hand) |
| round-1 side tables joined by production locus id | replaced by columns of the fixed-rule table (`high_confidence_v0/_v2`, TE columns, presence matrix) |

Unchanged: `locus_ids`, `locus_best`, `locus_annotation_status` (new value `not_applicable_no_annotation`),
`locus_n_nonself_targets`, `locus_best_tcov`, `locus_best_evalue`, `locus_high_confidence`, `locus_flags`,
`locus_overlap`, `locus_data_status`, the placement code.

Module-11 files the integration lead must adjust with it (details in the README): `04_build_master.py:53-62`,
`04b_data_dictionary.py:32-33,147,157-169`, `08_key_numbers.py:502-560,973-984,1304`, `10_render_synthesis.py:276-278`,
`07_consistency_checks.py:371-376,412-415`, `09_inventory_manifest.py:154`, `intlib.py:361-385`, `run_all.sh:95`,
`README.md`, the two templates, `summary_number_claims.tsv:223-228`, and `tests/test_join_loci.py` (assumes the
round-1 schema throughout). A scratch run of the patched copy (`--no-mapping --allow-pending`, copy of the master,
output outside the repository) gave: WBPS 5,715 / 3,771 / 1,450 / 244 and Mexico 6,253 / 3,818 / 1,485 / 241,
equal to `assembly_summary.tsv`; 344 master adhesion genes with a WBPS locus, 318 with a high-confidence locus,
252 with a set locus, 230 where the locus family is one of the gene's families.
Note: `triage_feasibility.md` says WP2-E owns `join_loci.py`; my task says another team owns it this round. I followed
the task and did not edit it.

## 6. What the paper may say (and what it may not)

Methods (supplementary section):

1. "Each assembly was searched as translated stop-to-stop ORFs against the 50 %-clustered library and a set of 318
   *T. solium* proteins (MMseqs2-GPU, one parameter set for all four assemblies). Alignments were chained into loci.
   A locus needs at least one anchor alignment (bit score ≥ 63, identity ≥ 30 %, ≥ 50 aligned residues; 63 bits
   corresponds to a per-ORF E-value of about 1e-10 against this library for a 150-codon ORF); further alignments join
   a chain from 43 bits. Thresholds were set on a 5.1-Mb pilot slice of the WBPS assembly, and the rule was fixed on
   that assembly before the other three were examined."
2. "A locus is a genomic interval with protein-level similarity; it is not a gene model. Loci were not used to
   count genes, to place gene boundaries, or to infer signal peptides or topology: both gene ends lay within 30 nt
   for 35 % of one-to-one locus–gene pairs (46 of 133), and first exons shorter than 90 nt were recovered in 37 %
   of cases (32 of 87)."
3. "The family of a locus is the adhesion family whose Pfam domain is found on the translated locus at the
   gathering threshold, or, for the oncosphere-antigen family, an FnIII-like unit assigned by the family rule;
   loci without such a domain carry no family. Against gene models this label agreed with the gene's domain for
   155 of 161 clean annotated loci; the label inherited from the best library protein had agreed for 196 of 3,108."
4. "High-confidence loci: best chain E ≤ 1e-20, chained target coverage ≥ 0.30, not mitochondrial, repeat-like,
   low-complexity (unless the family domain is found on the locus) or supported only by *T. solium* entries; loci without a gene model additionally need three independent support
   clusters, no transposon domain and no antisense gene model."
5. "Recall was measured on genes whose own proteins or close orthologues are in the library and is an upper
   estimate."
6. "In an uncapped re-search of a stratified sample of ORFs not re-searched by the two-pass procedure, no anchor
   alignment was lost in the WBPS assembly (0 of 1,099 ORFs with hits; upper 95 % bound 2.4 % of such ORFs) and 19
   of 874 ORFs lost one in the Mexican assembly (bound 6.9 %), mostly in low-complexity collagen-like regions;
   re-calling loci with the lost alignments added one low-scoring locus and changed no high-confidence locus."
7. "Between the two assemblies of the Mexican isolate no locus was called absent in either direction (0 of 5,506 and
   0 of 5,649 assessable loci; upper 95 % bound 0.05 %), 3.7 % and 9.7 % of loci were not assessable, and 92–94 % of
   placed loci formed reciprocal pairs."

Census paragraph, one sentence:

* Now: "A genome-wide translated search recovered 240 of the 249 gene models with a Pfam-defined adhesion domain as
  loci passing quality filters (246 as high-confidence loci)."
* Only after the GPU control has run, with n and m read from `results/loci_next/negctrl/negctrl_summary.tsv`:
  "In the WBPS assembly 22 high-confidence loci with a confirmed adhesion domain lie outside gene models
  (10 defined by a Pfam domain, 12 by an FnIII-like unit of the antigen family or the oncA-like group); the
  reversed- and shuffled-sequence controls bound false loci of this class at m per genome (upper 95 %)."
  If the control shows false loci of that class, or has not run: no statement about loci without a gene model.

Limitations: "Genome-wide loci carry no gene count and no boundaries; presence or absence of a locus between
assemblies was not assessed beyond sequence placement, and no locus was callable as absent."

Not to be written: per-family locus counts; "n novel adhesion genes"; any comparison of locus numbers between
assemblies (annotation and contiguity differ); presence/absence between isolates; "published thresholds";
the 6.3 % → 96.3 % change as an accuracy gain without its denominators.

## 7. Failed, deferred, unverified

* **Phase B not run** (driver alive). Everything in §4 marked "never executed" is untested on real data, including
  the only GPU step.
* **Mexico loses anchors where WBPS loses none.** The lost alignments sit beyond prefilter rank 4,000 (ranks 4,003 to
  158,355) mostly on collagen-like, low-complexity ORFs (12 of the 13 loci that gain support are flagged low-complexity,
  several are called on both strands); for three of the strongest lost targets WBPS has no hit above 56 bits anywhere, so the
  ORFs are in sequence that WBPS lacks or assembles differently. I did not establish why the two assemblies of one
  isolate differ here. The Mexican bound (6.9 %) is wide mainly because only 50 ORFs per stratum were sampled.
  The extra locus found in the re-call was not passed through the Pfam and TE steps (it cannot be high-confidence:
  E 1.4e-9).
* **The new precision figure is not an independent accuracy measure**, and the 50 / 50 OAF labels are circular with
  module 10. Recall by family is poor for collagen (2 / 11) and for families with one to three genes.
* **oncA-like naming differs from the gene-level tables**: in module 11 oncA-like-only genes carry no family of
  their own (they enter through their Pfam domain, usually fn3); here `oncA_like_fn3` is a locus family ranked
  before `fn3`, and loci with both unit types are OAF. Kept as briefed; the integration lead should map
  `oncA_like_fn3` to the "oncA-like FnIII group" when joining.
* **Sensitivity row not produced**: E-value anchors with support rule v1 (the E-value loci are built without support
  clusters).
* **Unannotated assemblies**: `annotation_status` will read `not_applicable_no_annotation`; the high-confidence
  rule then applies the stricter "no gene model" criteria to every locus, so their high-confidence counts are not
  comparable with WBPS or Mexico.
* **TE filter**: unit-route loci fail it by construction (no Pfam domain); one WBPS TE-filter run peaked at 10.2 GB
  for about three minutes before the queries were chunked (now 1.3 GB, identical table).
* **Cross-assembly**: no real `absent` call exists, so the new whole-assembly-alignment requirement was exercised
  only on synthetic records and one end-to-end case; one Mexican `present` locus has no placement coordinates;
  `n_present` in the matrix includes `present_degraded`.
* **Writes outside my directories**: one — a dry run of the path rewriter rewrote
  `manifests/repo_abs_paths_dryrun_files.txt` with content identical to git HEAD (timestamp only). The stage scanner
  does not see that `run_post_driver.sh` reads `data/loci_next`; the integration lead should declare it in
  `workflow/stages.tsv`.
* **Tests**: `tests/v2` 305 passed, 9 skipped, 2 failed at 16:24; both failures are other teams'
  (`test_family_membership.py::test_no_direct_membership_readers` — `workflow/17_conservation`;
  `test_repo_paths.py::test_no_new_machine_paths` — `workflow/18_figures`). The results directory of round 1 was moved
  by another team from `results/loci_validation/` to `results/loci/loci_validation/`; the Mexico saturation report
  was therefore re-run with its prefix under `results/loci_next/saturation/`.
* Not re-checked by me (agent-reported only): the per-family recall rows beyond the clean set, the two hand-inspected
  WGA discordances, the 13 gate tests' individual refusal paths (I ran the suite, not each case by hand), the
  module-11 line numbers in §5.

## 8. Files

Code: `workflow/04_loci_next/` — `locus_family.py`, `rederive_fixed_rule.sh`, `assemblies_r2.tsv`,
`export_fixed_rule.py`, `rule_manifest.py`, `fixed_rule.json`, `FIXED_RULE.md`, `key_numbers.py`,
`validation/benchmark_family.py`, `cross_assembly.py` (changed), `run_cross_assembly_r2.sh`, `negctrl_fixed_rule.sh`,
`negctrl_r2_summary.py`, `make_table_s_locus_layer.py`, `make_summary_r2.py`, `schema/`, `migration_staging/`,
`README.md`, `CROSS_ASSEMBLY.md`, `MIGRATION.md` (sections added); `workflow/03_search_next/` — `run_post_driver.sh`,
`search_params_check.py`, `post_driver_checks.py`, `post_driver_migrate.py`, `saturation_stratified_bound.py`,
`sat_loci_recheck_fixed.py`.
Tests (new files only): `tests/v2/test_next_family.py`, `test_next_crossasm_r2.py`, `test_next_saturation_bound.py`,
`test_next_join_contract.py`, `test_next_post_driver.py`, `test_next_negctrl_r2.py`, `test_next_migration_state.py`.
Results: `results/loci_next/` — `SUMMARY.md` (interim), `SCHEMA.md`, `assembly_summary.tsv`,
`table_S_locus_layer.tsv`, `r2_key_numbers.tsv`, `tsol_wbps/`, `tsol_mex/`, `benchmark/`, `crossasm/`, `saturation/`,
`join_loci_r2.patch`, `join_loci_r2.README.md`, `migration_preflight.tsv`, `migration_preflight_verdict.md`.
Data: `data/loci_next/` (3.4 GB), `data/search_validation/` (11 GB in total, 2.7 GB added today).

## Appendix — `join_loci_r2.patch`

The full diff is `results/loci_next/join_loci_r2.patch` (547 lines); it is kept as a file, not pasted here, so that
the copy that is applied is the copy that is tested (`tests/v2/test_next_join_contract.py` applies it to the current
base file and compares the result with the patched copy).
