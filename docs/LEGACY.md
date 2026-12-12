# The 2024 pipeline: what is legacy, why it is kept, how it will be moved (R3-34)

Status 2026-12-12: the files are **labelled** now and stay where they are. The physical move happens in
revision round 2, after the production search has finished and the v2 tree has been committed
(`docs/COMMIT_PLAN.md`). Moving them now would change paths that the owner has not yet committed, while
the production driver is running.

## What is legacy

The 2024 BLASTX pipeline: version 1.0.0, commits `c7b3960`…`d812e27` on `main`/`redesign`, untagged. These
45 files are all that git tracks today.

| Path | Content | Banner |
|---|---|---|
| `src/` | parsers, HSP filters, family keyword matching, `config.py` (`REPO_ROOT = parent.parent`, reads `config/parameters.json`) | `src/LEGACY.md` |
| `analysis/` | HSP filtering, best-HSP counts, windows, crossover, summaries | `analysis/LEGACY.md` |
| `scripts/` | download, BLAST/MMseqs2 DB build, BLASTX / MMseqs2-GPU search, `run_pipeline.sh` | `scripts/LEGACY.md` |
| `notebooks/` | demo notebook on `data/demo/` | `notebooks/LEGACY.md` |
| `tests/test_*.py`, `tests/conftest.py` | 129 tests (marker `legacy`), incl. the GPU end-to-end test | comment banner at the top of each file |
| `README.md` | 2024 title, BLASTX description | banner block at the top |
| `environment.yml`, `requirements.txt`, `pyproject.toml`, `CITATION.cff` | 2024 environment, packaging (v1.0.0, date 2025-01-01, BLASTX keywords) | comment lines at the top; values unchanged |
| `data/README.md`, `data/demo/`, `data/raw/.gitkeep`, `data/analysis/.gitkeep` | 2024 inputs/outputs layout and demo set | banner in `data/README.md` |
| `config/parameters.json`, `data/datasets.json` | 2024 thresholds and input list | **no banner** (JSON has no comments); listed here and in each `LEGACY.md` |
| `legacy/notion_2024/` | 2024 lab notes (already under `legacy/`) | — |

The v2 study does not use any of these: no file in `workflow/` or `tests/v2` imports `src`/`analysis`,
calls `scripts/`, or reads `config/parameters.json`, `data/datasets.json` or `data/demo/`. Checked with
`grep -rn "from src|import src|from analysis|scripts/run_|scripts/build_|config/parameters.json|data/datasets.json|data/demo" workflow tests/v2`
(no hits). `workflow/02_library` reads its own copy of the 2024 keywords (`workflow/02_library/legacy_keywords_2024.tsv`).

## Why it is kept

* It is the code of the 2024 manuscript (Landa et al.); the v2 library comparison
  (`manifests/library_legacy_comparison.tsv`) refers to its keyword set.
* Its 128 non-GPU tests still pass (2026-12-12, by explicit path: 128 passed, 1 skipped), so the 2024
  numbers stay reproducible.

## Tests

Not collected by default (`pytest.ini`, root `conftest.py`). Run them with `ADHESOME_RUN_LEGACY=1 pytest` or
by naming the files. The GPU end-to-end test needs `ADHESOME_RUN_GPU=1` and `ADHESOME_RUN_LEGACY_GPU=1`.
See `tests/README.md`.

## Plan for the move to `legacy/2024/` (round 2, owner approval required)

Use `git mv`, so that history is kept, in one commit with no other changes:
`src analysis scripts notebooks tests/test_*.py tests/conftest.py data/demo data/README.md data/datasets.json config/parameters.json environment.yml requirements.txt`
→ `legacy/2024/...`, with the same relative layout. The old `README.md`, `pyproject.toml` and `CITATION.cff`
go to `legacy/2024/` too, and v2 versions replace them at the root.

What would break today if the files were simply moved, and what to fix in the same commit:

1. **Test imports.** The legacy tests use `from src...`, `from analysis...` and `from tests.conftest import ...`.
   These need `legacy/2024` on `sys.path` (a `legacy/2024/pytest.ini` or `conftest.py`), and the package
   name `tests` would become ambiguous with the root `tests/`. Rename it, e.g. to `legacy_tests`, and update
   the two `from tests.conftest import` lines (in `test_extended_features.py` and `test_hsp_filters.py`).
2. **Root conftest and pytest.ini.** `conftest.py` sets `LEGACY_TEST_DIR = REPO/"tests"`, and
   `_bind_legacy_conftest_module` maps `tests.conftest`. Point both at the new location, or drop the legacy
   hooks and give `legacy/2024` its own pytest configuration. The `legacy` entry in `norecursedirs` keeps
   the default run clean.
3. **`tests/conftest.py` is an ancestor conftest of `tests/v2`.** Today every v2 run imports
   `src.blast_parser` through it. After the move, `tests/v2` no longer depends on legacy code; this is
   intended (no v2 test uses its fixtures).
4. **`src/config.py`.** It sets `REPO_ROOT = Path(__file__).resolve().parent.parent`, which becomes
   `legacy/2024`. `config/parameters.json`, `data/demo/`, `data/raw/` and `data/analysis/` must move with it,
   or `REPO_ROOT` must be changed.
5. **`tests/test_mmseqs_gpu.py` and `test_original_parity.py`.** They build paths as `REPO_ROOT/"data"/"demo"`
   and `REPO_ROOT/"scripts"/...`; these work if the layout is kept under `legacy/2024`.
6. **`scripts/run_pipeline.sh`.** It sets `REPO_ROOT="$SCRIPT_DIR/.."` and defaults to `config/parameters.json`
   and `data/raw|analysis/<dataset>`. These stay consistent under `legacy/2024`. The defaults in
   `build_*_db.sh` and `run_blastx.sh` are cwd-relative (`data/raw/...`), so they must be run from
   `legacy/2024`.
7. **`pyproject.toml`.** `[tool.setuptools.packages.find] where = ["."]`, `include = ["src*", "analysis*"]`
   would find nothing. Either move the 2024 packaging to `legacy/2024/pyproject.toml` with `where = ["."]`
   there, or drop the installable package. The v2 workflow is not a Python package.
8. **`.gitignore`.** Change the `data/raw/*`, `data/analysis/*` and `.gitkeep` rules to `legacy/2024/data/...`.
9. **Notebook.** It uses paths relative to the repository root (`data/analysis/demo/...`) and must be run
   from `legacy/2024`.
10. **README badges/links** (`tests/`, `environment.yml`, `pyproject.toml`) belong to the old README, which
    moves with them.

Alternative to the move: tag `v1.0.0` on `d812e27` (the last 2024-only commit) and delete the files from
the default branch. Readers then find the 2024 pipeline at the tag. This is cheaper, but the deletion has to
be in the same commit that adds the v2 README.
