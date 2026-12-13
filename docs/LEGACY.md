# The 2024 pipeline: what is legacy, why it is kept, how it is moved (R3-34 -> S3-12)

<!-- LEGACY-LOCATION:BEGIN (workflow/repo_tools/relocate_legacy_2024.sh swaps this block) -->
**Status 2026-12-12 (round 2): labelled, decoupled, NOT moved.** The files below stay where they are until the owner
approves the restructuring commit (triage S3-12). The move is one prepared, tested script:
`workflow/repo_tools/relocate_legacy_2024.sh` (dry run by default; `--execute` after the v2 tree is committed).
<!-- LEGACY-LOCATION:AFTER
**Status: moved to `legacy/2024/`** by `workflow/repo_tools/relocate_legacy_2024.sh` (S3-12), with `git mv` (history
kept). `legacy/2024/` is a self-contained pytest project (`legacy/2024/pytest.ini`, `legacy/2024/conftest.py`); the
2024 README and citation metadata are `legacy/2024/README.md` and `legacy/2024/CITATION.cff`. The paths in the table
below are the pre-move paths; prefix them with `legacy/2024/`.
LEGACY-LOCATION:AFTER-END -->
<!-- LEGACY-LOCATION:END -->

## What is legacy

The 2024 BLASTX pipeline: version 1.0.0, commits `c7b3960`…`d812e27` (the last 2024-only commit), untagged.

| Path (before the move) | Content | Banner |
|---|---|---|
| `src/` | parsers, HSP filters, family keyword matching, `config.py` (`REPO_ROOT = parent.parent`, reads `config/parameters.json`) | `src/LEGACY.md` + a `# SUPERSEDED` line at the top of every file |
| `analysis/` | HSP filtering, best-HSP counts, windows, crossover, summaries | `analysis/LEGACY.md` + `# SUPERSEDED` line in every file |
| `scripts/` | download, BLAST/MMseqs2 DB build, BLASTX / MMseqs2-GPU search, `run_pipeline.sh` | `scripts/LEGACY.md` + `# SUPERSEDED` line after the shebang of every script |
| `notebooks/` | demo notebook on `data/demo/` | `notebooks/LEGACY.md` + a SUPERSEDED markdown cell first |
| `tests/test_*.py`, `tests/conftest.py` | 129 tests (marker `legacy`), incl. the GPU end-to-end test | comment banner at the top of each file |
| `data/README.md`, `data/demo/`, `data/datasets.json`, `data/raw/.gitkeep`, `data/analysis/.gitkeep` | 2024 inputs/outputs layout and demo set | banner in `data/README.md` |
| `config/parameters.json` | 2024 thresholds | **no banner** (JSON has no comments); listed here |
| `environment.yml`, `requirements.txt`, `pyproject.toml` | 2024 environment and packaging (v1.0.0) | comment lines at the top pointing to `envs/` and `ENVIRONMENTS.md` |
| 2024 `README.md`, `CITATION.cff` | replaced at the root by the v2 versions in round 2; the 2024 versions are `git show db8a989:README.md` / `db8a989:CITATION.cff` (copied to `legacy/2024/` by the relocation script) | — |
| `legacy/notion_2024/` | 2024 lab notes (already under `legacy/`) | — |

The banner check is a test: `tests/v2/test_legacy_independence.py::test_legacy_entry_points_carry_superseded_banner`
(either layout).

## The v2 study does not use any of it (checked)

* No Python file under `workflow/` or `tests/v2` (nor the root `conftest.py`) imports `src` or `analysis`; no v2 script
  calls a legacy script or reads `config/parameters.json`, `data/datasets.json` or `data/demo/`; the running
  production driver (`workflow/07_run`, `03_search`, `04_loci`) does not either. Checked by grep on 2026-12-12
  (`reviews/round2/implementation/wp2d_parts/d2_docs_data.md`) and on every test run by
  `tests/v2/test_legacy_independence.py`. `workflow/02_library` reads its own copy of the 2024 keywords
  (`workflow/02_library/legacy_keywords_2024.tsv`).
* **Test decoupling (S3-12).** `tests/conftest.py` (legacy) is an ancestor conftest of `tests/v2`, so pytest loads it
  for every v2 run. Its module-level `from src.blast_parser import HspRecord` made the default collection abort when
  `src/` was absent (a referee's scratch copy: exit 4, `ModuleNotFoundError: No module named 'src'`). The import is now
  done inside the one helper that needs it; the v2 collection imports no legacy module (tested). Proof: a scratch copy
  of the repository with `src/ analysis/ scripts/ notebooks/`, the legacy tests and `tests/conftest.py` moved to
  `legacy/2024/` gives the same default pass/fail set as the repository
  (`reviews/round2/implementation/wp2d_parts/d2_docs_data.md`).

## Why it is kept

* It is the code of the 2024 draft (never posted or circulated; owner decision 2026-12-12, `reviews/round2/triage/
  orchestrator_rulings.md`); the v2 library comparison (`manifests/library_legacy_comparison.tsv`) refers to its
  keyword set, and the comparison with the 2024 approach is at most one Methods paragraph and a supplementary table.
* Its 128 non-GPU tests pass (2026-12-12: `make test-legacy` -> 128 passed, 1 skipped), so the 2024 numbers stay
  reproducible.

## Tests

<!-- LEGACY-LOCATION:BEGIN (workflow/repo_tools/relocate_legacy_2024.sh swaps this block) -->
Not collected by default (`pytest.ini`, root `conftest.py`). Run them with `make test-legacy`
(= `ADHESOME_RUN_LEGACY=1 pytest tests/test_*.py`) or by naming the files. The GPU end-to-end test needs
`ADHESOME_RUN_GPU=1` and `ADHESOME_RUN_LEGACY_GPU=1`. See `tests/README.md`.
<!-- LEGACY-LOCATION:AFTER
`pytest legacy/2024` (or `cd legacy/2024 && pytest`, or `make test-legacy`): legacy/2024 has its own `pytest.ini` and
`conftest.py`, so the root configuration is not involved. The GPU end-to-end test needs `ADHESOME_RUN_GPU=1` and
`ADHESOME_RUN_LEGACY_GPU=1`. The default `pytest` at the root collects the v2 tests only.
LEGACY-LOCATION:AFTER-END -->
<!-- LEGACY-LOCATION:END -->

## The move to `legacy/2024/` (owner approval required)

Run, after the v2 tree is committed:

    bash workflow/repo_tools/relocate_legacy_2024.sh                      # dry run: every git mv, file and diff
    bash workflow/repo_tools/relocate_legacy_2024.sh --execute --verify   # git mv + edits + both test collections

then review `git status` and commit (one commit, nothing else in it). What the script does (header of the script):

1. `git mv` of `src analysis scripts notebooks`, `tests/conftest.py tests/test_*.py`, `data/demo data/datasets.json
   data/README.md data/raw/.gitkeep data/analysis/.gitkeep`, `config/parameters.json`, `environment.yml
   requirements.txt pyproject.toml` to `legacy/2024/` with the same relative layout, so `src/config.py`
   (`REPO_ROOT = parent of src/`), the scripts' `REPO_ROOT`, the notebook and the legacy tests resolve
   `config/parameters.json`, `data/demo`, `data/raw|analysis` inside `legacy/2024` without code changes;
2. writes `legacy/2024/pytest.ini` + `legacy/2024/conftest.py` (binds `tests.conftest` to the legacy file, keeps the
   GPU gate), and `legacy/2024/README.md` / `CITATION.cff` from git revision `db8a989`;
3. swaps the `LEGACY-LOCATION` blocks of `README.md`, `docs/LEGACY.md`, `tests/README.md` and `ENVIRONMENTS.md`;
4. rewrites the four 2024 output rules of `.gitignore` (`data/raw/*`, `data/analysis/*` and their `.gitkeep`
   exceptions) to `legacy/2024/data/...`.

The root `conftest.py`, `pytest.ini` and `Makefile` already handle both layouts. `pyproject.toml` keeps
`where = ["."]`, `include = ["src*", "analysis*"]`, which is valid inside `legacy/2024`; the v2 workflow is not a
Python package. The `.gitignore` whitelist lines for `data/demo/**`, `data/README.md`, `data/datasets.json` then match
nothing and can stay. Tested on a scratch `git clone` (report `reviews/round2/implementation/wp2d_parts/d2_docs_data.md`).

Alternative: tag `v1.0.0` on `d812e27` and delete the files from the default branch (cheaper; readers then find the
2024 pipeline at the tag). Either is the owner's choice.
