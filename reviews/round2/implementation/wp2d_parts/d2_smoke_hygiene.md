# WP2-D / d2_smoke_hygiene — module-11 smoke bundle (S3-26) and repository hygiene (S3-23, S3-06; S3-22 context)

SCRATCH = `<scratchpad>/wp2d/d2_smoke_hygiene/` (logs kept; bulky copies deleted; full machine path in the final message).
No git write; nothing under `results/` regenerated; protected directories untouched (`find workflow/03_search
workflow/04_loci workflow/07_run -newer <start marker>`: empty); `results/integrated/key_numbers.tsv` untouched.

## Tests (default `pytest`, 1 thread, env adhesome)
* Before (15:03): **730 passed, 9 failed, 10 skipped** (`pytest_before.log`; the 9 known failures: test_response x3,
  test_schema x6, moved `results/loci_validation`).
* After (15:45): **911 passed, 17 failed, 12 skipped** (`pytest_after.log`). The 9 known failures persist. The 8 others
  are caused by concurrent work of other teams, none by a file of mine (re-run individually, assertion texts in the log):
  `test_family_membership::test_no_direct_membership_readers` (new `workflow/17_conservation/2[01]_*.py`,
  `repo_tools/check_outputs_consistency.py`), `test_stage_graph` x2 (gene_models `e15_r2_mixed_architecture.py`, stage
  17), `test_outputs_consistency` (new `results/conservation/`), `test_audit_r1`, `test_model_plugin`,
  `test_schema::test_model_plugin_columns` (WP-E gene-model tables disagree: WP2-C in progress), and
  `test_repo_paths::test_no_new_machine_paths` (mine; ran before the last `docs/COMMIT_PLAN.md` fix; passes now:
  `tests/v2/test_repo_paths.py` 11 passed, 1 skipped (pyyaml)). My new tests: 5+1 (smoke) and 3 (paths), all pass.
* Collection outside an activated conda shell (`env -i`, env python by path): **922 collected, no error**
  (`collect_noconda.log`); with the T0 version of `31_egg_bam_evidence.py` it aborts with `KeyError: 'CONDA_EXE'`.

## S3-26 — minimal bundle + smoke test: GREEN (choice 2: bundle is a deposit item)
* **Closure** (`workflow/repo_tools/build_smoke_bundle.py`, new): module 11 is run once
  (`run_all.sh --outdir <tmp> --skip-mapping`) under a Python audit-hook tracer (open / stat / glob results /
  listdir / symlink creation; the shadow roots of 03b/05 are removed before the run ends, so their symlinks are
  recorded and followed back). Closure = 460 files: **72 code** files under `workflow/` (tracked/candidate; taken from
  the clone, `tests/smoke/CODE.sha256`, drift = warning only) and **388 inputs, 512.2 MB** (225 tracked, 15 commit
  candidates, 112 git-ignored + docs). Documents under `workflow/` (`README*.md`, `docs/*.md`) are INPUTS (module 11's
  label scan reads them; key `label_TSO45_4B_wrong_lines__document` changed 1 -> 4 through other teams' README edits),
  so they are frozen in the bundle and removed from the clone's copy. Largest inputs: comparator proteomes 129 MB,
  Pfam tables 80 MB, expression 68 MB (de_results 49 MB), topology 53 MB, WBPS genome 38.5 MB. No reduced extracts:
  module 11 aggregates over whole proteomes/tables; code paths unchanged.
* **Size**: tar.xz (deterministic, xz -6) **139.2 MB** > 25 MB -> deposit item `data/smoke/adhesome_smoke_bundle.tar.xz`
  (git-ignored by `data/**`; row `data/smoke/*.tar.xz` appended to `workflow/repo_tools/deposit_blocks.tsv`, record
  Z5 — **lead: run `make deposit-manifest`**). In git: `tests/smoke/` = 416 KB (MANIFEST.sha256, CODE.sha256,
  CLOSURE.tsv with git class per file, BUNDLE.tsv, expected/{key_numbers.tsv, outputs.sha256 (11 outputs), outcome.tsv},
  run_smoke.sh, smoke.py).
* **Cut** (consistent state): T0 `results/ manifests/ reviews/ docs/` + REPO `data/` (all 85 data files of the closure
  have mtime < T0, `data_newer_than_T0.txt` empty) + current `workflow/` and `config/` (freeze1), built by
  `mkcut.sh` in SCRATCH. Key values vs T0 `key_numbers.tsv`: identical except `label_TSO45_4B_wrong_lines__document`
  (1 -> 4, documents) — expected values come from the cut run, not from T0. **Step 11 exits 1** in that state (anchor_missing
  C092, C094, C096 on the T0 antigen-family SUMMARY): recorded with its reason as the expected outcome; steps 12/9b and the
  module tests are therefore not reached by this cut.
* **Runner** (`make smoke` -> `tests/smoke/run_smoke.sh` -> `smoke.py`): bundle sha256 -> temp run root (copy of
  `workflow/` code + extracted bundle) -> per-file MANIFEST check -> `run_all.sh --outdir <empty> --skip-mapping` with
  all `ADHESOME_*` overrides removed -> outcome, 1,029 key values, 11 output sha256 -> PASS/FAIL table + wall time;
  temp removed; exit 0/1/2 (2 = bundle missing, prints where to get it; nothing is fetched).
* **Proof** (fresh-clone emulation = copy of `git ls-files -co --exclude-standard`, 3,264 files, + bundle; env adhesome):
  run 1 and run 2 PASS, identical apart from timings, **40 s** wall (31-34 s module 11) (`clone_smoke_run{1,2}.log`);
  clone `results/` and `data/` (except the bundle) removed -> still PASS (self-contained, `clone_smoke_noresults.log`);
  one byte changed in an extracted bundle file -> FAIL at **manifest** (`CHANGED results/integrated/work/crosswalk/gb2wb.tsv`);
  corrupted archive -> FAIL at **bundle** sha256; expected `oaf_class_module08__tsol_wbps` altered 40 -> 41 -> FAIL at
  **values**. `make smoke` in REPO after all my edits: PASS (47 s). The verification run inside the cutter caught one
  closure gap (files read through removed shadow roots) before the fix.
* **Figure data**: `workflow/18_figures/check_numbers.py` is NOT part of the smoke run: it compares lint records under
  `figures/`, `tables/` with the live key-number tables at fixed repository paths (no output-root override) and those
  records did not exist at the cut. The figure/table plan (09 --plan) and the numbers lint (11) are compared.
* Docs: README anchor `<!-- WP2D:SMOKE -->` (8 lines); `docs/REPRODUCE.md` section "Smoke test of the integration"
  (stages, sizes, closure, re-cut, legitimate failures). Tests: `tests/v2/test_smoke_bundle.py` (5 fast + 1 slow behind
  `ADHESOME_RUN_SLOW=1`, slow run passed in 37 s). Make: `smoke`, `smoke-local`, `smoke-bundle`, `smoke-check`.
* **For the final-integration lead**: after re-anchoring the claims and the final regeneration run `make smoke-bundle`
  (traces the working tree, ~5 min incl. 3.5 min xz; replaces `tests/smoke/` only if its own verification passes), then
  commit `tests/smoke/` and deposit the new archive. Until then `make smoke` fails legitimately if module-11 code (or
  08 `51_comparative_effects.py`, 09 `13_enrichment_prespecified.py`) changes a key value or a listed output, or if
  step 11 starts passing. `make smoke-local` re-packs only while all inputs still match MANIFEST.sha256.

## S3-23 (part now) — absolute paths and environment names
* **Audit tool** `workflow/repo_tools/abs_path_audit.py` (new): scope = `git ls-files -co --exclude-standard` minus
  03_search/04_loci/07_run and data/search|loci; patterns derived at run time (repo root, home, conda prefix, user name
  under /home|/media|..., session scratch), so the tool holds no machine path; inventory masked (`<REPO>`, `~`, ...).
  Exceptions with class/max/reason/action: `manifests/repo_abs_paths_exceptions.tsv`.
  New test `tests/v2/test_repo_paths.py::test_no_new_machine_paths` fails on any hit outside the exceptions (and on a
  code/config/doc exception that is not a pending patch).
* **Counts** (`manifests/repo_abs_paths_counts.tsv`, inventory `_inventory.tsv` 410 rows): before (15:30 copy of the
  candidates) 530 lines / 115 files: code 17, config 10, documentation 10, records 367, manifest columns 76, pattern
  definitions 29, review records 15, locks 4. After: **410 lines / 91 files; code+config+documentation of files I may
  edit = 0**; remaining code 11 + documentation 8 lines all sit in other teams' files with prepared patches; the rest are
  justified records (logs 137, run records 177, sessionInfo 3, version 1, audit records 4, tool-binary path column 2 of
  `search_code_manifest.tsv`, conda `prefix:` lines 4, rewriter patterns 29, review records 34).
  Rewritten: `docs/REPRODUCE.md`, `docs/COMMIT_PLAN.md`, `config/paths.local.yml.example` (`~/...`, verified to
  resolve to the same values as the git-ignored local file), `envs/EXTERNAL_TOOLS.md`, legacy `scripts/{run_mmseqs_gpu,
  build_mmseqs_db}.sh` (`${HOME}/bin/mmseqs`, `bash -n` OK), `manifests/repo_search_provenance.md`, `repo_test_run.txt`;
  `results/integrated/gene_models/work/` dropped out by `.gitignore`.
* **Driver directories (lead, after the driver)**: dry run verified today (6 files, 8 lines; `--apply` refuses:
  "driver lock is held"): `python -B workflow/repo_tools/rewrite_abs_paths.py --only 'workflow/03_search/*' --only
  'workflow/07_run/*'` then the same with `--apply --quiet --allow-driver-dirs`, then
  `python -B workflow/repo_tools/write_search_code_manifest.py`. Plan files refreshed (`repo_abs_paths_rewrite_plan.tsv`,
  `repo_abs_paths_dryrun_files.txt`). Do NOT use the rewriter for `workflow/18_figures` (its rule for
  `check_inputs_tsv.py` is circular); use the patch.
* **Environment names**: inventory `manifests/repo_env_name_inventory.tsv` (103 lines: 27 fixed, 17 patch, 18 list,
  32 list-no-change (guarded uses), 9 keep). Helper `workflow/lib/adhesome_paths.py` gained `conda_base()`,
  `env_prefix()`, `env_bin()`, `env_tool()` (additive; key `conda_base` > `$CONDA_EXE` > `conda info --base`; env names
  from `env_*`; `env_tool` never raises). Fixed: module 14 `31_egg_bam_evidence.py` (import-time KeyError ->
  `_ap.env_tool("samtools", "adhesome-antigen")`), module 06 (4 .py + 15 .sh lines), module 13 (2 .py + 5 .sh lines):
  Python through `_ap.env_bin("adhesome-quant")`, shell `envs/${ADHESOME_ENV_ADHESOME_QUANT:-adhesome-quant}/bin`
  (exported by `workflow/lib/paths.sh` under `workflow/run_all.sh`). Identity verified: all 20 shell expressions give
  the same path with the variable unset (and the override with it set); Python old vs new expression equal with
  CONDA_EXE set. Patches (all `patch --dry-run -p1` OK from REPO; apply with `patch -p1 < <file>`):
  `s323_module09_env_names.patch` (09: CAFE5 path), `s323_module10_env_names.patch` (10: 11 import-time CONDA_EXE lines,
  WP2-A), `s323_abs_paths_module12.patch` (12 docstrings/READMEs, WP2-B), `s323_abs_paths_module10_docs.patch`,
  `s323_abs_paths_module15.patch` (env prefix default, WP2-A), `s323_abs_paths_module17.patch` (stage 17),
  `s323_abs_paths_module18.patch` (figures: build_all.sh, Makefile, check_inputs_tsv.py, 3 docs),
  `s323_abs_paths_results_loci_validation_doc.patch` (`results/loci/loci_validation/negctrl_design.md`).
  List only: `08/00_install_interproscan.sh`, `09/12_manifest.py`, `10/06_call_loci.py`, `10/07_*.sh`, `10/11_*.sh`,
  `11/09_inventory_manifest.py:173` (guarded), `12/_env.sh`, `17/tests/test_conservation.py`,
  `18/tests/test_figstyle.py:688` (globs a session scratch path; owner decides).
* **Env adhesome, ONLY after the driver ends** (it runs from this env):
  `conda install -n adhesome --dry-run --freeze-installed -c conda-forge -c bioconda minimap2=2.28 pyyaml=6.0.2`, then
  without `--dry-run`, then `python -B workflow/repo_tools/sync_envs.py --write && python -B workflow/repo_tools/sync_envs.py --check`.
  `envs/proposed/adhesome.yml` (+ `.diff`) lacked pyyaml: added (diff still reproduces the file).

## S3-06 preparation — .gitignore, candidates, commit plan
* `.gitignore` appended (3 rules): `results/integrated/gene_models/work/` (64 files, 34 MB, logs with machine paths),
  `*.lock`, `results/expression/splice_evidence/junctions_genomewide.tsv.gz` (30.7 MB > 10 MB policy). Checks:
  `git ls-files -ci --exclude-standard` = 0 (no tracked file affected); `git check-ignore --no-index` on every file of
  `config/frozen`, `tests/smoke`, `manifests`, `workflow`: only the long-ignored `manifests/rnaseq_est_records.tsv`;
  candidates 3,264 -> 3,198 (exactly the 66 intended).
* `workflow/repo_tools/commit_candidates.py` rewritten for the checkpoint: `git diff --name-status db8a989` + untracked
  not-ignored (no `git add -n`), columns status/bytes/owner/recommendation/note; nothing under data/search stat-ed
  while the driver lives. `manifests/repo_commit_candidates.tsv`: 1,403 paths, 172.8 MB (1,026 new, 174 modified,
  202 deleted, 1 type change); commit 1,104 / 82.3 MB, too large 5 / 73.1 MB, scratch 91 / 17.3 MB
  (`workflow/18_figures/tests/out/`), resolve first 202 (`results/loci_validation` move), check 1 (symlink).
  `manifests/repo_ignored_notable.tsv` refreshed (128 rows). No pycache/BAM/secret/> 50 MB file among the candidates.
* `docs/COMMIT_PLAN.md` rewritten: safety, changes since db8a989, decisions table, ignore rules, commit order 1-5
  with the tag, legacy relocation as a separate owner commit, driver-directory rewrite and env install after the driver.

## search_code_manifest
`write_search_code_manifest.py --check` before: 17 differences, **0 in files the driver executes or reads** (all in
`config/`: paths.README.md changed, 15 new frozen/curated files). Regenerated (tool only reads the driver dirs;
`-B`): the 22 protected rows keep path/bytes/sha256/mtime; only their `run_record` evidence grew (tsol_hua_c50 and
tsol_mex_self runs now also match). `--check` after: 85 rows, 0 differences. The lead must regenerate again at the tag
(config/ keeps changing).

## Pre-existing defect
`workflow/11_integration/tests/test_schema.py::test_read_input_names_file_and_column` now uses `tmp_path` (no file in
`results/integrated/work/`; directory mtime unchanged by the test).

## Files in REPO
Created: `workflow/repo_tools/build_smoke_bundle.py`, `workflow/repo_tools/abs_path_audit.py`, `tests/smoke/**`
(run_smoke.sh, smoke.py, MANIFEST.sha256, CODE.sha256, CLOSURE.tsv, BUNDLE.tsv, expected/*), `tests/v2/test_smoke_bundle.py`,
`manifests/repo_abs_paths_exceptions.tsv`, `manifests/repo_env_name_inventory.tsv`, 8 patches `patches/s323_*.patch`,
this report; git-ignored deposit item `data/smoke/adhesome_smoke_bundle.tar.xz`.
Changed: `Makefile` (4 targets appended), `README.md` (SMOKE anchor), `docs/REPRODUCE.md` (step 5, smoke section,
scratch path), `docs/COMMIT_PLAN.md`, `.gitignore` (appended), `workflow/repo_tools/commit_candidates.py`,
`workflow/repo_tools/deposit_blocks.tsv` (1 row), `workflow/lib/adhesome_paths.py` (4 functions), `tests/v2/test_repo_paths.py`
(3 tests + import), `workflow/14_host_interface/31_egg_bam_evidence.py`, `workflow/06_expression/{12_egg_reference,
16_host_decoy_compare,24_collect_pass1,27_est_align}.py` + 14 `.sh`, `workflow/13_xspecies_expression/{06_locus_counts,
11_egra_library_composition}.py` + 5 `.sh`, `workflow/11_integration/tests/test_schema.py`, `config/paths.local.yml.example`,
`envs/EXTERNAL_TOOLS.md`, `envs/proposed/adhesome.yml(.diff)`, `scripts/{run_mmseqs_gpu,build_mmseqs_db}.sh`,
`manifests/{search_code_manifest.tsv, repo_abs_paths_{inventory,counts,rewrite_plan}.tsv, repo_abs_paths_dryrun_files.txt,
repo_commit_candidates.tsv, repo_ignored_notable.tsv, repo_search_provenance.md, repo_test_run.txt}`.

## Not done / unverified
* The smoke cut stops at step 11 (stale anchors); 12, 9b and the module tests are covered only after the re-cut.
* The final fresh-clone emulation preceded the Part-B edits (the smoke files themselves did not change afterwards;
  `make smoke` in REPO re-run green at the end).
* Patches for 09/10/15/17/18 are syntax- and dry-run-checked, not executed (the scripts need data/tools).
* `make deposit-manifest` not run (writes `manifests/deposit_manifest.tsv`, not mine).

## Late finding (15:55) — the new guard test fires
`tests/v2/test_repo_paths.py::test_no_new_machine_paths` now FAILS on two files the figures team created at 15:45-15:46:
`workflow/18_figures/fig3_tsol18_locus.py:21` and `workflow/18_figures/fig6_stage.py:26`
(`sys.path.insert(0, "<absolute repository path>")`). This is the intended behaviour (a NEW machine path outside the
exceptions), not a defect of the test. Fix for the figures team (not applied: their files):
`sys.path.insert(0, str(Path(__file__).resolve().parents[2]))`. Do not add these files to the exceptions.
