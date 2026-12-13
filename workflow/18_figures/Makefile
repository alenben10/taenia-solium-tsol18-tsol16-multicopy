# Figures and tables of the paper. Usage from the repository root (whose Makefile is not ours):
#     make -C workflow/18_figures <target>          e.g.  make -C workflow/18_figures all ONLY=Fig2,Table1
# Every target runs niced, on one thread, in the conda env adhesome (activated by build_all.sh / $(RUN)).
SHELL := /bin/bash
.SHELLFLAGS := -o pipefail -c
HERE := $(abspath $(dir $(lastword $(MAKEFILE_LIST))))
REPO := $(abspath $(HERE)/../..)
# conda through the shared resolver (config/paths.yml via workflow/lib/paths.sh): no machine path in this file
CONDA := { [[ "$${CONDA_DEFAULT_ENV:-}" == adhesome ]] || { source $(REPO)/workflow/lib/paths.sh && adhesome_activate adhesome; }; }
ENVV := OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1 MPLBACKEND=Agg CUDA_VISIBLE_DEVICES= PYTHONPATH=$(HERE)
RUN := $(CONDA) && cd $(HERE) && $(ENVV) nice -n 10 python -B
PROFILE := $(or $(FIG_PROFILE),$(shell awk -F'\t' '$$1=="profile"{print $$2}' $(HERE)/build_config.tsv 2>/dev/null))
ONLY ?=
ONLYARG := $(if $(ONLY),--only $(ONLY),)

.PHONY: help all draft figures tables legends validate numbers status check style test

help:  ## this list
	@grep -E '^[a-z-]+:.*## ' $(MAKEFILE_LIST) | awk -F':.*## ' '{printf "  make -C workflow/18_figures %-9s %s\n", $$1, $$2}'

all:  ## derived tables, every figure and table, validation, legends, numbers check, BUILD_STATUS.tsv (ONLY=Fig2,Table1)
	$(HERE)/build_all.sh $(ONLYARG)

draft:  ## as all, with FIG_DRAFT=1 (stale inputs render to figures/draft, tables/draft)
	$(HERE)/build_all.sh --draft $(ONLYARG)

figures:  ## derived tables + figures (with validation, legends, numbers check)
	$(HERE)/build_all.sh --kind figures $(ONLYARG)

tables:  ## derived tables + tables
	$(HERE)/build_all.sh --kind tables $(ONLYARG)

legends:  ## assemble and check figures/legends.md from figures/legends/<key>.md (map order; 0 errors expected)
	$(RUN) build_legends.py

validate:  ## python -m figstyle.validate on figures/final (and on figures/draft when it holds figures; not fatal)
	$(RUN) -m figstyle.validate $(REPO)/figures/final --manifest $(HERE)/figures.tsv --profile $(or $(PROFILE),plos)
	@if ls $(REPO)/figures/draft/*.pdf >/dev/null 2>&1; then $(RUN) -m figstyle.validate $(REPO)/figures/draft --manifest $(HERE)/figures.tsv --profile $(or $(PROFILE),plos) || echo "(draft validation failures are reported, not fatal)"; fi

numbers:  ## recorded key numbers of every *.lint.json versus the current key-number tables
	$(RUN) check_numbers.py

status:  ## state of every registry input and product; the last BUILD_STATUS.tsv
	$(RUN) figio.py --check
	@echo; if [[ -f $(REPO)/figures/BUILD_STATUS.tsv ]]; then echo "# figures/BUILD_STATUS.tsv"; cut -f1-4,6 $(REPO)/figures/BUILD_STATUS.tsv | column -t -s$$'\t'; fi

check: status  ## alias of status

style:  ## copy figures/style/palette.tsv into figstyle/data/ (never edited there)
	mkdir -p $(HERE)/figstyle/data
	cp -p $(REPO)/figures/style/palette.tsv $(HERE)/figstyle/data/palette.tsv

test:  ## pytest of tests/ (no __pycache__, no .pytest_cache)
	$(CONDA) && cd $(HERE) && $(ENVV) nice -n 10 python -B -m pytest -q -p no:cacheprovider tests/
