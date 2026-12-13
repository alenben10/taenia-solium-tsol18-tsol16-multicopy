# Migration preflight -- verdict GREEN_WITH_E2E_RETARGET

Run 2026-12-12T16:17:48-05:00 by `workflow/03_search_next/post_driver_migrate.py --mode preflight` on scratch copies under `data/search_validation/post_driver_scratch/migrate_preflight` (code only; the real tree was not modified).

| run | test outcomes |
|---|---|
| baseline (unmigrated copy) | failed 10, passed 246, skipped 60 |
| migrated (path rewrite + MIGRATION) | failed 14, passed 242, skipped 60 |
| migrated + legacy-test patch | failed 11, passed 245, skipped 60 |
| migrated + legacy-test patch + test_next_e2e retarget | failed 10, passed 246, skipped 60 |

GREEN = the three-assert legacy-test patch suffices; GREEN_WITH_E2E_RETARGET = also needs `next_e2e_old_code_path.patch` (ALLOW_E2E_RETARGET=1); RED = apply refused.

* Tests that passed in the baseline and fail after the migration: tests/v2/test_chaining.py::test_chain_requires_an_anchor;tests/v2/test_chaining.py::test_normalise_minus_strand_and_thresholds;tests/v2/test_loci.py::test_different_targets_same_gene_one_locus;tests/v2/test_next_e2e.py::test_legacy_equivalence_on_synthetic_fixtures
* ... of which NOT among the three expected legacy E-value asserts: tests/v2/test_next_e2e.py::test_legacy_equivalence_on_synthetic_fixtures
* ... after the migration + the three-assert legacy-test patch: tests/v2/test_next_e2e.py::test_legacy_equivalence_on_synthetic_fixtures
* ... after the migration + legacy patch + e2e retarget: none
* Expected legacy failures observed: tests/v2/test_chaining.py::test_chain_requires_an_anchor;tests/v2/test_chaining.py::test_normalise_minus_strand_and_thresholds;tests/v2/test_loci.py::test_different_targets_same_gene_one_locus
* Problems (base sha256, rewrite, copy, patch): none
* Files the path rewriter changed in the copy: workflow/03_search/README.md, workflow/03_search/lib/common.sh, workflow/07_run/README.md, workflow/07_run/postprocess_domains.sh, workflow/07_run/run_all_genomes.sh, workflow/07_run/run_completeness.sh
* Files the step touches in the real tree when applied (STAGING_MANIFEST.tsv): `workflow/03_search/README.md`, `workflow/03_search/lib/common.sh`, `workflow/07_run/README.md`, `workflow/07_run/postprocess_domains.sh`, `workflow/07_run/run_all_genomes.sh`, `workflow/07_run/run_completeness.sh`, `workflow/04_loci/superseded_production_evalue/04_loci/loci_lib.py`, `workflow/04_loci/superseded_production_evalue/04_loci/hsp_to_loci.py`, `workflow/04_loci/superseded_production_evalue/04_loci/annotate_loci.py`, `workflow/04_loci/superseded_production_evalue/04_loci/validate_synth.py`, `workflow/04_loci/superseded_production_evalue/04_loci/README.md`, `workflow/04_loci/superseded_production_evalue/07_run/validate_loci.py.superseded`, `workflow/04_loci/superseded_production_evalue/07_run/locus_domains.py.superseded`, `workflow/04_loci/superseded_production_evalue/README.md`, `workflow/04_loci/loci_lib.py`, `workflow/04_loci/hsp_to_loci.py`, `workflow/04_loci/annotate_loci.py`, `workflow/04_loci/validate_synth.py`, `workflow/04_loci/README.md`, `workflow/07_run/validate_loci.py`, `workflow/07_run/locus_domains.py`, `workflow/07_run/run_all_genomes.sh`, `workflow/07_run/postprocess_domains.sh`, `data/library/clusters/support_clusters_c50.tsv.gz`, `tests/v2/test_chaining.py`, `tests/v2/test_loci.py`, `tests/v2/test_next_e2e.py`
* Outside workflow/03_search, 04_loci, 07_run and our own directories, apply ALSO writes: `data/library/clusters/support_clusters_c50.tsv.gz` (copy), `manifests/search_code_manifest.tsv` (code-manifest regeneration by `workflow/repo_tools/write_search_code_manifest.py`), `tests/v2/test_loci.py` and `tests/v2/test_chaining.py` (legacy-test patch), `tests/v2/test_next_e2e.py` (only with ALLOW_E2E_RETARGET=1), and its own backup/log files under data/search_validation/post_driver/.
* Code-manifest drift reported on the migrated copy (`--check --code-only`): see `data/search_validation/post_driver_scratch/migrate_preflight/code_manifest_check_migrated.txt`.

