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

deposit-manifest:  ## refresh manifests/repo_deposit_manifest.tsv (sizes, sha256 of files <= 500 MB)
	nice -n 10 $(PYTHON) -B workflow/repo_tools/deposit_manifest.py
