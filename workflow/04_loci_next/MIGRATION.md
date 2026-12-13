# MIGRATION: `workflow/04_loci_next` → `workflow/04_loci` (+ `07_run/validate_loci.py`)

Do this **only after the production driver (`workflow/07_run/run_all_genomes.sh`, PID in
`data/search/driver.pid`) has finished all four assemblies** — the driver reads `workflow/04_loci/*.py` and its own
script while it runs. Nothing in this directory touches `data/search/` or `data/loci/`.

## 1. File replacement

| new file (`workflow/04_loci_next/`) | replaces | notes |
|---|---|---|
| `loci_lib.py` | `workflow/04_loci/loci_lib.py` | bits/evalue anchor modes, `standardise_evalues`, `annotate_loci_v2`, `build_chains(with_anchor_bits=)` |
| `hsp_to_loci.py` | `workflow/04_loci/hsp_to_loci.py` | new options below; default = bits mode |
| `annotate_loci.py` | `workflow/04_loci/annotate_loci.py` | copied so the directory is self-contained; since 13 Dec (FIXED_RULE.md amendment 3) it also writes a schema-correct table for zero loci |
| `validate_synth.py` | `workflow/04_loci/validate_synth.py` | unchanged |
| `README.md` | `workflow/04_loci/README.md` | wording: no "published thresholds"; bit-score derivation; support clusters |
| `validate_loci.py` | `workflow/07_run/validate_loci.py` | **rebased on the production version of 12 Dec 02:18** (all operator changes merged, see §5); on top: hc v0/v1/v2 (+ `adhesome_set_v0/v1/v2`), standardised E, `--hc-tcov-column`, `--locus-domains`, `--te-desc-regex`, region split, path-configurable, no hard-wired `data/loci` write |
| `locus_domains.py` | `workflow/07_run/locus_domains.py` | byte-identical to production on 12 Dec; since 13 Dec (FIXED_RULE.md amendment 3) zero loci give header-only tables instead of a crash |
| `rerun_dataset.sh` step 3b | `workflow/07_run/postprocess_domains.sh` | `locus_domains.py` (1 hmmer thread, `DOMAIN_CPUS`) on each mode's loci before validation |
| `derive_bitscore_thresholds.py`, `build_support_clusters.py`, `compare_loci_runs.py`, `support_report.py`, `threshold_sweep.py`, `rerun_dataset.sh` | (new) | move to `workflow/04_loci/` (or keep as `04_loci_next` tools); they import `loci_lib`, `hsp_to_loci`, `annotate_loci`, `validate_loci` from their own directory |

If the scripts move into `workflow/04_loci/`, `validate_loci.py` must move with them (`threshold_sweep.py` imports
it from its own directory) and `rerun_dataset.sh`'s `NEXT=workflow/04_loci_next` must be edited. `tests/v2/test_next_*.py`
load the modules from `workflow/04_loci_next/` by path: after the move, point `NEXT` in those three files to the
new directory (or keep a `04_loci_next` symlink). The existing tests (`test_loci.py`, `test_chaining.py`,
`test_synth_validation.py`) keep passing with the new `loci_lib.py`/`hsp_to_loci.py` **only if** the
old default is requested: `test_chaining.py::test_normalise_minus_strand_and_thresholds` asserts the E-value anchor
rule with default `Params()` and `Params(min_bits=250)` as an *extra* filter. After migration either pass
`anchor_mode="evalue"` / `evalue_mode_min_bits=250` there, or keep those asserts as they are by leaving
`workflow/04_loci/` untouched and running the new code from `04_loci_next` (recommended until the paper's numbers
are frozen). The synthetic validation passes in bits mode too (`test_next_e2e.py::test_bits_mode_outputs_and_synthetic_truth`).

Support clusters are a library-level artefact: move
`data/search_validation/support_clusters/support_clusters.tsv.gz` to
`data/library/clusters/support_clusters_c50.tsv.gz` (or rebuild: `build_support_clusters.py --outdir …`, one
thread, 7.5–11.5 min, 2.5 GB RAM; deterministic — two builds gave identical assignments).

## 2. Driver command (`run_all_genomes.sh`, step 4 "HSPs -> chains -> loci")

Old (as running now):
```bash
"${PY}" workflow/04_loci/hsp_to_loci.py \
  --hits "${SEARCH_ROOT}/${MAIN_ID}/${MAIN_ID}.hits.tsv.gz" \
  --hits "self=${SEARCH_ROOT}/${SELF_ID}/${SELF_ID}.hits.tsv.gz" \
  --metadata "${META_MAIN}" --metadata "${META_SELF}" \
  --genome "${GENOME}" --mito-contigs "${SEARCH_ROOT}/${DS}.mito_contigs.txt" \
  --outdir "${OUTL}.staging" --prefix "${DS}"
```
New:
```bash
PILOT_ARG=(); [[ "${DS}" == tsol_wbps ]] && PILOT_ARG=(--pilot-contigs data/search_validation/pilot/pilot_contigs.txt)
"${PY}" workflow/04_loci/hsp_to_loci.py \
  --hits "${SEARCH_ROOT}/${MAIN_ID}/${MAIN_ID}.hits.tsv.gz" \
  --hits "self=${SEARCH_ROOT}/${SELF_ID}/${SELF_ID}.hits.tsv.gz" \
  --metadata "${META_MAIN}" --metadata "${META_SELF}" \
  --genome "${GENOME}" --mito-contigs "${SEARCH_ROOT}/${DS}.mito_contigs.txt" \
  --anchor-mode bits --min-bits 63 --member-min-bits 43 \
  --db-residues main=268904741 --db-residues self=237604 --ref-db-residues 268904741 \
  --support-clusters data/library/clusters/support_clusters_c50.tsv.gz "${PILOT_ARG[@]}" \
  --outdir "${OUTL}.staging" --prefix "${DS}"
```
(The explicit threshold/residue options equal the new defaults; they are spelled out so the params are visible in
the driver log. The pilot contig ids exist only in the WBPS assembly.) Step 5 (`annotate_loci.py`) is unchanged.
Add a step 6 for the validation table that 11_integration reads (`loci_final.tsv` in `data/loci/<ds>/`). Since
12 Dec the definition needs the locus Pfam scan first (what `07_run/postprocess_domains.sh` does after the driver):
```bash
"${PY}" workflow/04_loci/locus_domains.py --dataset "${DS}" --genome "${GENOME}" --loci-dir "${OUTL}" --cpus "${THREADS:-1}"
"${PY}" workflow/04_loci/validate_loci.py --dataset "${DS}" --loci-dir "${OUTL}" \
  --search-dirs "main=${SEARCH_ROOT}/${MAIN_ID},self=${SEARCH_ROOT}/${SELF_ID}" \
  --gff3 "${GFF:-none}" --pfam "$([[ ${DS} == tsol_wbps ]] && echo results/domains/tsol_wbps.pfam.tsv || echo none)" \
  --controls "$([[ ${DS} == tsol_wbps ]] && echo default || echo none)" "${PILOT_ARG[@]}" \
  --outdir results/loci --prefix "${DS}" --final-out "${OUTL}/${DS}.loci_final.tsv" --hc-support-rule v1
```

## 3. Re-deriving the loci of all four assemblies (no re-search)

The hit tables are kept (`data/search/<ds>_{c50,self}/<..>.hits.tsv.gz`); locus calling re-reads them. Measured:
pilot slice (0.37 M HSPs) 20 s per `hsp_to_loci` run, the whole `rerun_dataset.sh` (both modes, validation, both
sweeps, legacy check) 158–197 s, 1.8 GB peak RSS; partial WBPS genome (2.19 M HSPs, c50 only): `hsp_to_loci`
70 s, whole script 954 s (anchor sweep 697 s), 3.9 GB peak RSS (the sweep), one thread
(`data/search_validation/rerun_wbps_partial/logs/rerun_timing.tsv`). Expect ~25–35 min and ~5 GB for the full
WBPS tables; `SWEEP=0` skips the anchor sweep (~3–4 min then). One command per assembly:
```bash
for ds in tsol_wbps tsol_mex tsol_hua tsol_pun; do
  GFF=none; [[ $ds == tsol_wbps ]] && GFF=data/annotation/raw/wbps/taenia_solium.PRJNA170813/taenia_solium.PRJNA170813.WBPS19.annotations.gff3.gz
  MITO=data/search/${ds}.mito_contigs.txt PILOT_CONTIGS=$([[ $ds == tsol_wbps ]] && echo data/search_validation/pilot/pilot_contigs.txt || echo none) \
  SEARCH_DIRS=main=data/search/${ds}_c50,self=data/search/${ds}_self \
  workflow/04_loci_next/rerun_dataset.sh ${ds} data/search/${ds}_c50/${ds}_c50.hits.tsv.gz \
      data/search/${ds}_self/${ds}_self.hits.tsv.gz <genome of ${ds}> ${GFF} data/search_validation/${ds}_final
done
```
For WBPS add `ORIG_LOCI=data/loci/tsol_wbps ORIG_PREFIX=tsol_wbps` to check that `--anchor-mode evalue
--output-columns legacy` reproduces the driver's original loci byte-for-byte
(`results/loci_validation/thresholds_legacy_equivalence_<ds>.tsv`).

## 4. Output columns (downstream readers)

`<ds>.loci.tsv` / `.loci_annotated.tsv`: **all original columns are kept, in the same order and with the same
meaning**; new columns are appended after them (`--output-columns legacy` drops them):
`best_chain_best_hsp_bits, best_chain_evalue_db, best_chain_evalue_std, best_nonself_best_hsp_bits,
best_nonself_evalue, best_nonself_tcov, n_nonself_clusters, n_nonself_taxon_groups,
n_nonself_taxon_groups_platy_merged, n_nonself_platy_targets, n_nonself_nonplaty_targets, best_nonplaty_target,
best_nonplaty_bits, best_nonplaty_taxon_group, family_cluster, family_vote_frac_cluster,
family_distribution_topk_cluster, region`. `<ds>.chains.tsv` gains `best_evalue_std`. New files:
`<ds>.summary_region.tsv`, `<ds>.summary_family_cluster.tsv`. `params.json` gains `anchor_mode`, `anchor_rule`,
`search_space_statement`, `db_residues`, `ref_db_residues`, `evalue_columns`, `support_clusters`,
`pilot_contigs`, `output_columns`; `params.min_bits` now means the bits-mode anchor threshold (the old optional
extra bit filter is `evalue_mode_min_bits`).
**What changes in value:** the locus *set* (bits anchors; e.g. pilot 267 → 254 loci, self-only 75 → 60), hence
`locus_id`s (numbered by position) are not stable across modes — join by coordinates, never by id.
`best_chain_evalue` keeps its meaning (per-ORF E in its own database) — use `best_chain_evalue_std` for comparisons.

`validate_loci.py` → `loci_final.tsv` has every production column (`tier`, `clean`, locus-domain columns,
`family_confirmed`, `te_domain`, `hc_fail_reasons`, `high_confidence`, `adhesome_set`) and adds
`high_confidence_v0/v1/v2`, `hc_fail_reasons_v0/v1/v2`, `adhesome_set_v0/v1/v2`, `novel_support_v0/v1/v2`,
`hc_rule`, `region`; `high_confidence`/`hc_fail_reasons` = the chosen rule (default
v1) and the E criterion uses `best_chain_evalue_std` (self-set best chains are judged in the c50 search space).

`workflow/11_integration/join_loci.py` reads (REQUIRED) `locus_id contig start end strand segments best_chain_bits
best_chain_evalue best_chain_tcov n_nonself_targets family family_vote_frac`, the flag columns
`low_complexity mito_contig self_only repeat_like frame_shift_or_stop partial_at_contig_edge`,
`annotation_status` and `high_confidence` (from `loci_final.tsv` when present): **all survive unchanged in name and
type.** Two caveats for that script (not edited here; owned by the integration team):
(i) when `loci_final.tsv` is absent it recomputes `high_confidence` with the *pre-12-Dec* rule (clean, per-ORF
`best_chain_evalue <= 1e-20`, `best_chain_tcov >= 0.30`, `n_nonself_targets >= 3`; no LC excuse, no TE/antisense
block, `best_chain_tcov` instead of `best_tcov`) — so write `loci_final.tsv` into `data/loci/<ds>/` (step 6 above)
or its numbers will silently differ from production *and* from validate_loci v1; (ii) it reads `high_confidence`
only — **not `adhesome_set`, `family_confirmed` or `te_domain`** (checked 12 Dec, `join_loci.py` lines 82–104), so
the 281-locus adhesome set does not reach 11_integration unless that team adds the column; (iii) it reports
`family` (per-target vote); if the paper adopts the cluster-level vote it should read `family_cluster` instead.

## 5. Production changes of 12 Dec 02:18 (merged into this copy)

The production operator changed `workflow/07_run/validate_loci.py` and added `07_run/postprocess_domains.sh`
(see `07_run/README.md`, `results/loci/wbps_validation.md` §6). `high_confidence` is now: not mito/self_only/
repeat_like; not low_complexity unless the family is domain-confirmed on the translated locus; best chain
E <= 1e-20; `best_tcov` (best chained coverage over ALL targets) >= 0.30; for novel loci additionally the support
rule, no transposon Pfam domain (`te_domain`, regex `TE_PFAM` on `pfam_architecture`) and not antisense to a gene
model; `adhesome_set` = hc AND (family_confirmed OR family without Pfam signature). All of this is in the `_next`
copy (`hc_versions()`; reason strings and their order identical). **Acceptance test** (12 Dec): `_next` on the
evalue-mode loci with rule v0, `--hc-evalue-column best_chain_evalue` and the production domain tables reproduces
`data/loci/tsol_wbps/tsol_wbps.loci_final.tsv` for all 5,912 loci (high_confidence 1,467 / novel 50 / adhesome 281 /
novel adhesome 15 / te_domain 121; 0 mismatches in high_confidence, hc_fail_reasons, adhesome_set, te_domain,
family_confirmed): `validation/production_equivalence.py` →
`results/loci_validation/classes_production_equivalence_tsol_wbps.tsv`. Only deliberate difference: the
informational `te_like_description` column of the novel table uses a word-bounded description regex
(`--te-desc-regex production` restores the old pattern); it never enters `high_confidence`.
`threshold_sweep.py hc` and `support_report.py` were adjusted to the same definition (sweep coverage = `best_tcov`;
an LC locus that is hc counts as high_confidence, not flagged).

Re-run on 12 Dec with the rebased code (`data/search_validation/rerun_tsol_wbps/logs/rebase_chain.sh`): bits-loci
`locus_domains.py` (1 thread, 389 s for 5,715 loci), validation, `classes_*`, `support_class_changes_tsol_wbps.tsv`,
`sweep_hc_tsol_wbps.tsv` (coverage = `best_tcov`), benchmarks of both modes with `SWEEP=0` and `make_summary.py`.
**Not rebased:** `bench_sweep_recall_precision_tsol_wbps.tsv` (03:46) — its `hc_v1` rows come from the anchor-sweep
settings' tables, which were validated with the old definition and have no locus-domain scan (rebasing them needs
`locus_domains.py` per setting, ~6 min each); its `all`/`clean` rows do not depend on hc.
TE filter and cross-assembly placement were repeated on the bits loci (tag `tsol_wbps_bits`;
`data/search_validation/te_filter/run_tsol_wbps_bits.sh`).

## 6. Post-driver migration as staged (2026-12-12; executed by `workflow/03_search_next/run_post_driver.sh` step `migrate`)

The migration is a deterministic copy/patch driven by `migration_staging/STAGING_MANIFEST.tsv` (every target with the
sha256 of the base it applies to and of the result; the step refuses on any mismatch; regenerate the staging with
`migration_staging/make_staging_manifest.py` if a base or `_next` source changes). Order: (a) path rewrite R3-02
group 3 (`rewrite_abs_paths.py --apply --allow-driver-dirs --only 'workflow/03_search/*' --only 'workflow/07_run/*'`),
(b) the file replacement of section 1 + the staged driver files, (c) the legacy-test patch, (d) optional retarget of
the legacy-equivalence test. Default `MIGRATE=preflight` only touches scratch copies. Deviations from sections 1-2:
* step 6 calls `workflow/07_run/locus_domains.py` and `workflow/07_run/validate_loci.py` (section 1 puts them in
  07_run; the `04_loci/` paths of section 2 do not exist after the migration);
* the pilot/rest split is optional in the driver (`PILOT_CONTIGS=<list>`; default none): the list is a
  03_search_next output and a literal default would be an undeclared back edge of `workflow/stages.tsv`
  (`tests/v2/test_stage_graph.py` fails on it). It only adds the `region` reporting column;
* the superseded production files go to `workflow/04_loci/superseded_production_evalue/` (README with sha256); the
  two 07_run scripts there carry the suffix `.superseded` (not scanned as stage-04 code); the pre-rewrite driver
  scripts are NOT copied there (machine paths), only into the backup tarball;
* `tests/v2/test_next_e2e.py::test_legacy_equivalence_on_synthetic_fixtures` compares `workflow/04_loci/hsp_to_loci.py`
  with the `_next` legacy mode; after the migration it must point at the superseded caller
  (`migration_staging/next_e2e_old_code_path.patch`, needs `ALLOW_E2E_RETARGET=1`). The preflight of 12 Dec
  (`results/loci_next/migration_preflight.tsv`) shows exactly the three predicted legacy failures plus this one,
  and none with both patches;
* after the path rewrite the driver takes mmseqs from `MMSEQS_BIN`, else `ADHESOME_TOOL_MMSEQS`, else `mmseqs` on
  PATH: set `ADHESOME_TOOL_MMSEQS` to the GPU build before re-running the driver.
