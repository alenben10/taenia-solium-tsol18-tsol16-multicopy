# Thin convenience layer over workflow/run_all.sh and the repository tools (review point R3-02).
# Nothing here runs a pipeline stage: `make dry-run` only reports. Real execution: workflow/run_all.sh --execute.
# All targets run with CUDA_VISIBLE_DEVICES="" (no GPU) and PYTHONDONTWRITEBYTECODE=1.

SHELL := /bin/bash
PYTHON ?= python3
export CUDA_VISIBLE_DEVICES :=
export PYTHONDONTWRITEBYTECODE := 1

.PHONY: help list dry-run check-tools paths-check test demo manifest-check envs-check external-check rewrite-dry-run deposit-manifest

help:  ## this list
	@grep -E '^[a-z-]+:.*## ' $(MAKEFILE_LIST) | awk -F':.*## ' '{printf "  make %-18s %s\n", $$1, $$2}'

list:  ## stage table (workflow/stages.tsv)
	@bash workflow/run_all.sh --list

dry-run:  ## per stage: env, command, inputs present/missing, outputs present, tools (runs nothing)
	@bash workflow/run_all.sh --dry-run

check-tools:  ## tools and conda envs as resolved by config/paths.yml
	@bash workflow/run_all.sh --check-tools

paths-check:  ## every key of config/paths.yml: source, value, exists, tool version
	@$(PYTHON) -B workflow/lib/adhesome_paths.py --check

test:  ## default safe pytest collection (tests/v2 + workflow/*/tests; legacy and GPU tests skipped, pytest.ini)
	pytest

demo:  ## 5-minute synthetic demo: synthetic truth set through the CPU search/locus code (no GPU, no data/)
	pytest tests/v2 -q -k synth

manifest-check:  ## sha256 of the code executed by the production driver vs manifests/search_code_manifest.tsv
	$(PYTHON) -B workflow/repo_tools/write_search_code_manifest.py --check

envs-check:  ## envs/ copies vs module spec files and vs the live conda envs (exit 1 on drift)
	$(PYTHON) -B workflow/repo_tools/sync_envs.py --check

external-check:  ## MMseqs2-GPU, InterProScan, PredGPI, ProtT5, Pfam, compleasm lineages: version/commit/checksum
	bash envs/install_external_tools.sh --check

rewrite-dry-run:  ## diffs of the staged absolute-path rewrite (applies nothing)
	$(PYTHON) -B workflow/repo_tools/rewrite_abs_paths.py

deposit-manifest:  ## refresh manifests/deposit_manifest.tsv (S3-24; per file: size, sha256 of files <= 500 MB, record, licence)
	nice -n 10 $(PYTHON) -B workflow/repo_tools/build_deposit_manifest.py

.PHONY: integration-clean
integration-clean:  ## module 11 from an EMPTY output dir (temp, --outdir), compared byte for byte with results/integrated (S3-01; minutes; env adhesome)
	ADHESOME_RUN_SLOW=1 nice -n 10 $(PYTHON) -B -m pytest -q -p no:cacheprovider workflow/11_integration/tests/test_clean_state.py

.PHONY: accessions accessions-check test-legacy
accessions:  ## regenerate manifests/public_data_accessions.tsv from the manifests (S3-25; re-run after any team adds runs)
	$(PYTHON) -B workflow/repo_tools/build_public_data_accessions.py

accessions-check:  ## exit 1 if manifests/public_data_accessions.tsv is stale
	$(PYTHON) -B workflow/repo_tools/build_public_data_accessions.py --check

test-legacy:  ## 2024 BLASTX pipeline tests only (superseded; before or after the move to legacy/2024, docs/LEGACY.md)
	@if [ -f legacy/2024/pytest.ini ]; then pytest legacy/2024; else ADHESOME_RUN_LEGACY=1 pytest tests/test_*.py; fi

.PHONY: smoke smoke-local smoke-bundle smoke-check
smoke:  ## module 11 from the frozen input bundle into an empty temp dir; key values vs tests/smoke/expected (S3-26; ~1 min; env adhesome)
	bash tests/smoke/run_smoke.sh

smoke-local:  ## re-pack the bundle from this working tree (inputs must still equal tests/smoke/MANIFEST.sha256), then make smoke
	nice -n 10 $(PYTHON) -B workflow/repo_tools/build_smoke_bundle.py --pack-only && ADHESOME_SMOKE_ACCEPT_REPACK=1 bash tests/smoke/run_smoke.sh

smoke-bundle:  ## RE-CUT the bundle from this working tree (trace module 11, new expected values, verify); final-integration lead, at the tag
	nice -n 10 $(PYTHON) -B workflow/repo_tools/build_smoke_bundle.py

smoke-check:  ## consistency of tests/smoke (manifest, expected files, BUNDLE.tsv); no run
	$(PYTHON) -B workflow/repo_tools/build_smoke_bundle.py --check

.PHONY: regenerate-dry-run consistency
regenerate-dry-run:  ## what workflow/regenerate_all.sh would run after a freeze (pre-checks, passes 1 / 2 / verify); runs NOTHING (workflow/REGENERATE.md)
	bash workflow/regenerate_all.sh --dry-run

consistency:  ## module outputs vs frozen membership / key numbers / freeze stamp / retired labels (S3-04); STRICT=1: known-stale list must be empty
	$(PYTHON) -B workflow/repo_tools/check_outputs_consistency.py $(if $(STRICT),--strict,)
