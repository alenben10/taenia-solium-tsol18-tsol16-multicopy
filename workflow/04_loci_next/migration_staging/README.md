# Staged post-driver migration (do not apply by hand)

Applied only by `workflow/03_search_next/run_post_driver.sh` step `migrate` (`MIGRATE=apply ALLOW_LEGACY_TEST_PATCH=1`
[`ALLOW_E2E_RETARGET=1`]) through `workflow/03_search_next/post_driver_migrate.py`, after a green preflight, with a
backup tarball and automatic rollback. See `../MIGRATION.md` section 6.

| file | what |
|---|---|
| `STAGING_MANIFEST.tsv` | every file touched: phase, action, base sha256, source, result sha256 |
| `make_staging_manifest.py` | regenerates the manifest (needs a scratch copy on which the path rewrite was applied) |
| `files/workflow/07_run/run_all_genomes.sh` | driver after the path rewrite + MIGRATION section 2 (fixed-rule step 4, step 6 validation) |
| `files/workflow/07_run/postprocess_domains.sh` | after the path rewrite; explicit `--loci-dir`, comment on step 6 |
| `files/workflow/04_loci/superseded_production_evalue/README.md` | what the preserved production files are, with sha256 |
| `legacy_tests_evalue_mode.patch` | the three legacy tests request `anchor_mode="evalue"` (phase c) |
| `next_e2e_old_code_path.patch` | legacy-equivalence test runs the superseded production caller (phase d) |
