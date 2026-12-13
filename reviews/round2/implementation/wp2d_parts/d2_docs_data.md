# WP2-D / d2_docs_data — v2 documentation, legacy decoupling, accession table, deposit manifest, unscripted statements

Scope: S3-12, S3-25, S3-24, S3-28 (context S3-06, S3-23). SCRATCH = `<scratchpad>/wp2d/d2_docs_data/` (logs kept;
bulky scratch copies deleted). No git write in REPO; nothing under `workflow/<module>/`, `data/`, `results/` written;
no file under `workflow/03_search|04_loci|07_run` touched; `key_numbers.tsv` untouched.

## Tests (default `pytest`, CPU, 1 thread)
* Before (14:10): 540 passed, 16 failed, 7 skipped (`pytest_before.log`).
* After (15:00): **660 passed, 9 failed, 7 skipped** (`pytest_after.log`). The 9 failures are all in the "before" failure
  set (test_response x3, test_schema x6: moved `results/loci_validation`); other teams fixed the 7 gene-model ones
  and added ~100 tests meanwhile. My 12 new tests all pass. No new failure (`comm` of failure sets: empty).

## S3-12 top-level documentation and legacy
* **Test decoupling.** `tests/conftest.py` (legacy, ancestor conftest of `tests/v2`) imported `src.blast_parser` at
  module level -> import moved into `make_hsp_record()` (+ `TYPE_CHECKING` import). Root `conftest.py`: comment,
  `RELOCATED_LEGACY_DIR`, a `pytest_configure` warning when `ADHESOME_RUN_LEGACY=1` is set after the move.
  Legacy tests unchanged: 128 passed, 1 skipped (before and after).
* **Proof in a scratch copy** (`copyA`: full working tree, results files <= 20 MB copied / larger symlinked, `data/*`
  symlinked; `src analysis scripts notebooks`, `tests/test_*.py`, `tests/conftest.py`, legacy data/config/env files
  moved to `legacy/2024/`): default pytest **9 failed, 658 passed, 9 skipped** vs REPO run right after **9 failed,
  660 passed, 7 skipped**; the only differences are 2 of my tests that skip by design in the copy (no git work tree;
  no legacy conftest) — `outcomes_diff_final.txt`. (A first run also differed in 2 `18_figures` tests edited
  concurrently by another team and in 1 test caused by a symlinked `reviews/`; both vanished after re-sync/copy.)
* **No v2 code imports or calls legacy code** (evidence `legacy_import_grep.log`): no `import src|analysis` in
  `workflow/`, `tests/v2`, root conftest; no reference to legacy scripts/inputs outside `workflow/repo_tools`; driver
  dirs 03/04/07 no `sys.path`/PYTHONPATH to legacy. Now also a permanent test (`tests/v2/test_legacy_independence.py`,
  6 tests: AST import scan, path scan, legacy conftest imports with `src` blocked, no legacy module in the session,
  banners, relocation dry run changes nothing).
* **Relocation script** `workflow/repo_tools/relocate_legacy_2024.sh` (dry run default; `--execute [--verify]`;
  idempotent; refuses `--execute` while moved/edited files are uncommitted; stages but never commits). 19 `git mv`
  (src, analysis, scripts, notebooks, tests/conftest.py + 5 tests, data/demo, datasets.json, data/README.md, 2
  .gitkeep, config/parameters.json, environment.yml, requirements.txt, pyproject.toml); writes
  `legacy/2024/{pytest.ini,conftest.py}` (self-contained legacy pytest project) and `legacy/2024/{README.md,CITATION.cff}`
  from `db8a989`; swaps `<!-- LEGACY-LOCATION -->` blocks in README.md, docs/LEGACY.md, tests/README.md,
  ENVIRONMENTS.md; rewrites the 4 legacy output rules of `.gitignore`. Root conftest/pytest.ini/Makefile need no edit
  (both layouts handled). **Tested on a scratch `git clone --no-hardlinks`** with the working-tree versions overlaid and
  committed in the clone (`relocation_clone_run1.log`, `run2.log`): execute+verify OK; 45 renames, 4 added, 5 modified;
  default collect-only identical before/after (493 nodes); `pytest legacy/2024`, `cd legacy/2024 && pytest`,
  `ADHESOME_RUN_LEGACY=1 pytest legacy/2024`, `make test-legacy`: 128 passed, 1 skipped; second dry run / execute: 0
  moves, 0 files, `git status` and staged diff unchanged; `src/config.py` resolves `legacy/2024/config/parameters.json`;
  `git check-ignore` OK; my new tests in the relocated clone: 5 passed, 1 skipped.
* **Banners.** `superseded_banner.py --check` exit 0 (it targets module summaries; no targets). Gaps found and fixed:
  23 legacy entry points had no per-file banner (src/*.py, analysis/*.py, scripts/*.sh: one `# SUPERSEDED` comment line
  added, after the shebang for scripts); notebook: first markdown cell. `config/parameters.json`, `data/datasets.json`:
  JSON, no banner (documented). Test checks all banners in either layout.
* **Top-level environment files: choice = header comments + a top-level `ENVIRONMENTS.md`.** Readers of the root
  see a file named after the question; readers who open `environment.yml`/`requirements.txt`/`pyproject.toml` see a
  2-line pointer to `envs/` (the old pointer named `workflow/00_env`). Nothing in v2 reads these files (only legacy
  `scripts/setup_env.sh`); `sync_envs.py`/`environments.tsv` use `workflow/*/environment*.yml`; YAML/TOML still parse.
* **README.md** rewritten for v2 (binding terminology; no result numbers; repository map; quick start; reproduce by
  stage; anchors `<!-- WP2D:TWO_PASS -->` and `<!-- WP2D:SMOKE -->` with one placeholder sentence each; hardware/runtime
  table copied by script from `stages.tsv` columns `wall_time`/`hardware`; regenerating numbers (`run_all.sh`,
  `--outdir`, `make integration-clean`); where the numbers are; `config/frozen/`; environments; data availability;
  licence; cite; legacy). Authorship/DOIs/funding: TODO(owner).
* **CITATION.cff**: v2 draft, version 2.0.0 unreleased, authors copied from the 2024 file and flagged TODO(owner),
  DOIs as comments, preferred-citation and data references as TODO stubs. Validated against the official CFF 1.2.0
  JSON schema (downloaded once) with yaml+jsonschema of the base env: required keys present, 0 errors (`cff_validation.log`).
* **Licences**: `docs/DATA_LICENCES.md` (facts only where a repo file records them: UniProt CC BY 4.0 from the tracked
  `RELEASE.metalink` files; Pfam CC0 from `data/pfam/relnotes.txt`; InterProScan Apache-2.0 / PredGPI GPL-3 / TMbed
  Apache-2.0 from `envs/EXTERNAL_TOOLS.md`; WBPS, INSDC/SRA, InterPro member DBs, AlphaFold DB: "to be confirmed by the
  owner"). Found: `data/reads/meta/pubmed_abstracts.txt` (PubMed abstracts) is tracked in git — owner to decide.
  `LICENSE-DATA.md`: DRAFT proposal (recommends CC BY 4.0, reasons; CC0 alternative), not in force.
* `docs/LEGACY.md` rewritten (status, banners, decoupling, why kept — "2024 draft never posted", relocation steps).

## S3-25 accession table
`workflow/repo_tools/build_public_data_accessions.py` -> `manifests/public_data_accessions.tsv` (**525 rows**, 16
columns incl. md5/sha256, consuming_stage, included, citation, source_manifest); `--check` OK; `--summary`;
`--verify-online N` (ENA md5; run with N=2: 2/2 ok, `verify_online.log`). 10 adapters over: data_manifest (+bioproject
choice), outgroup_manifest, antigen_genome_fetch(+_r1), rnaseq_samples (36 rows, 33 included), xspecies_samples (26,
included = runs.txt), reads_runs + results/read_based/reads_provenance.tsv (30 candidate runs, 7 used), reads_xspecies_runs
(9, WP2-B), rnaseq_est_records (aggregated: 7 EST libraries = 74,730 records), antigen_published_sequences (93 GenBank
records), antigen_uniprot_seed_set (166), gp50 seeds, reads/xspecies aux records, UniProtKB 2026_04 release, Pfam/InterPro
releases, BUSCO lineages (from envs/EXTERNAL_TOOLS.md + completeness.tsv), 15 AlphaFold DB models, ESMFold weights.
Test `tests/v2/test_public_data_accessions.py` (6: schema, no duplicate key, every run present, counts per source,
`included`/md5 = rnaseq_samples, freshness). Spot check: 121/121 rows (rnaseq, xspecies, data_manifest) equal their source.
**For the lead:** after any team adds runs/records, `make accessions` (the freshness test fails until then). Note:
`manifests/rnaseq_est_records.tsv` is git-ignored; without it the EST rows are carried over from the existing table.
**Gaps (no manifest):** Ensembl 116 pig/human cDNA/ncRNA/genomes and GenBank AB086256.1, MW718881.1, U13369.1, Taenia
rRNA esearch (06_expression/01_prepare_refs.sh; 12_reads/05_host_screen.sh, md5 only in git-ignored
`data/reads/host/host_checksums_verified.tsv`); ProtT5 weights (only EXTERNAL_TOOLS.md); stages 15/17/18 are not rows
of `stages.tsv` (consuming_stage = directory name). Owners of 06/12 should write manifests; then add an adapter.

## S3-24 deposit
`workflow/repo_tools/build_deposit_manifest.py` + `workflow/repo_tools/deposit_blocks.tsv` -> `manifests/deposit_manifest.tsv`
(4,416 rows; 4,402 files, 15.1 GB: core 7.44 GB, optional 7.68 GB; columns record, record_doi=TODO(owner), block,
core/optional, path, bytes, sha256, sha256_status, mtime, licence, regenerable, source_stage, note). sha256 of every
file <= 500 MB (2,220 hashed, 2,178 reused from the round-1 manifest by path+size+mtime); 3 files > 500 MB "pending at
upload"; `data/search/driver.log` never hashed while the driver lives; `tsol_hua` (running) / `tsol_pun` (not started):
nothing listed or read under their search/loci dirs, 14 pending rows. Includes family BAMs, VCFs, callable/static masks,
FCS-cleaned genomes, proteomes + gene maps, UniProt library (flag: upload first), search+loci of wbps/mex, gene models,
key tables, `config/frozen/`, 33 + 26 salmon runs, structure data. Checks: 6 random + 1 large row re-hashed = OK; run's
own `.sha256` for wbps/mex hits = manifest. `make deposit-manifest` now calls the new script. Old
`repo_deposit_{manifest,blocks,summary}.tsv` + `deposit_manifest.py` kept: named by
`workflow/11_integration/response_to_reviewers.src.tsv` (R3-32 evidence, path-checked by module 11) and `docs/REPRODUCE.md`
line 30. `docs/DEPOSIT_PLAN.md` rewritten (records Z1-Z5, measured sizes, 26 runs, upload order).

## S3-28 unscripted statements
`manifests/unscripted_statements.tsv` (26 rows; file, line, sentence, analysis, has_command, evidence, action).
No command: salmon `--minScoreFraction` re-mapping, BLAST of unassigned egg reads, 500-protein InterProScan test, c70
pilot + c50/c70 locus comparison, Swiss-Prot bench runtimes. With command: StringTie (command in both GTF headers),
IQ-TREE (round-1 seed; round-0 script kept), c50 pilot, cap simulation, production InterProScan runtimes.
`docs/METHODS_STATEMENTS.md`: checklist replaced by a status table ("not quoted in the manuscript; no recorded
command"), evidence pointers to the new manifests, data-licence placeholder TODO(owner). Patches (dry-run OK from REPO):
`patches/s328_06_expression_unscripted_statements.patch`, `s328_08_adhesome_...`, `s328_07_run_...`,
`s328_03_search_...` (apply 07/03 only after the driver ends: `patch -p1 < <file>`). No sentence in SYNTHESIS.md,
its template or key_numbers.tsv quotes these analyses (grep).

## Files in REPO
Created: `workflow/repo_tools/{relocate_legacy_2024.sh, build_public_data_accessions.py, build_deposit_manifest.py,
deposit_blocks.tsv}`, `tests/v2/{test_legacy_independence.py, test_public_data_accessions.py}`,
`manifests/{public_data_accessions.tsv, deposit_manifest.tsv, unscripted_statements.tsv}`, `docs/DATA_LICENCES.md`,
`LICENSE-DATA.md` (draft), `ENVIRONMENTS.md`, the 4 patches, this report.
Changed: `README.md` (v2), `CITATION.cff` (v2 draft), `docs/{LEGACY,DEPOSIT_PLAN}.md` (rewritten),
`docs/METHODS_STATEMENTS.md` (S3-28 block, evidence pointers, licence placeholder), `tests/README.md` (legacy block,
independence note, count note), `conftest.py`, `pytest.ini` (comment), `Makefile` (`deposit-manifest` line; new
`accessions`, `accessions-check`, `test-legacy`), `tests/conftest.py` (lazy import), header comments of
`environment.yml`/`requirements.txt`/`pyproject.toml`, one banner line in 23 legacy files (`src/*.py`, `analysis/*.py`,
`scripts/*.sh`) and a banner cell in `notebooks/01_...ipynb`.

## Open / for the lead and the owner
* Owner: approve and run `relocate_legacy_2024.sh --execute --verify` after committing; licence choice
  (`LICENSE-DATA.md`); confirm the "to be confirmed" rows of `docs/DATA_LICENCES.md`; PubMed abstracts in git; authors,
  DOIs, preferred citation in `CITATION.cff` / README; LICENSE copyright line for v2.
* Lead: fill the two README anchors; `make accessions` and `make deposit-manifest` at the final tag and after the
  driver (pending rows); apply the S3-28 patches (06/08 now, 03/07 after the driver); add 15/17/18 to `stages.tsv`;
  `docs/REPRODUCE.md` line 30 could point to `manifests/deposit_manifest.tsv`; `docs/COMMIT_PLAN.md` should list the new files.
* Unverified: legacy notebook not executed after the banner cell (JSON valid, 9-line diff); third-party terms marked
  "to be confirmed".
