# Tests

Configuration: `pytest.ini` and `conftest.py` at the repository root (review point R3-37).

## Default: `pytest` at the repository root

Collects the **v2 study only** and never touches a GPU:

| Path | What | Tests (2026-12-12) |
|---|---|---|
| `tests/v2/` | 03_search helpers + CPU two-pass search, 04_loci chaining/locus rules, synthetic truth set | 47 (1 `gpu` test skipped) |
| `workflow/*/tests/`, `workflow/*/*/tests/` | module-internal tests (08_adhesome, 08_adhesome/outgroups, 09_orthology, 10_antigen_family, 11_integration, 14_host_interface; new module test directories are picked up automatically) | 132 |

Result on 2026-12-12 (CPU only, `CUDA_VISIBLE_DEVICES=""`, one core): 179 collected, 178 passed, 1 skipped
(`tests/v2/test_search.py:156`, GPU). Evidence: `manifests/repo_test_run.txt`.

`tests/v2` runs the CPU mmseqs tests (marker `mmseqs`) when an `mmseqs` binary is found; they take about 2 min.

## Opt-in switches

| Variable | Effect |
|---|---|
| `ADHESOME_RUN_GPU=1` | run tests marked `gpu` (v2: real MMseqs2-GPU search on the synthetic set) |
| `ADHESOME_RUN_SLOW=1` | run tests marked `slow` (v2) |
| `ADHESOME_RUN_LEGACY=1` | also collect the 2024 pipeline tests `tests/test_*.py` (marker `legacy`, 129 tests) |
| `ADHESOME_RUN_LEGACY_GPU=1` | together with `ADHESOME_RUN_GPU=1` only: the legacy end-to-end test `tests/test_mmseqs_gpu.py::test_mmseqs_gpu_end_to_end_pipeline`, which launches a real MMseqs2-GPU search (`scripts/run_mmseqs_gpu.sh --gpu 1`) |

Never set the GPU switches while a production search runs on the same machine (`data/search/driver.pid`).

## Legacy 2024 tests (`tests/test_*.py`, `tests/conftest.py`)

SUPERSEDED: they test the 2024 BLASTX pipeline (`src/`, `analysis/`, `scripts/`), kept for provenance
(see `docs/LEGACY.md`). They are not collected by default; run them with

    ADHESOME_RUN_LEGACY=1 pytest            # everything, legacy included
    pytest tests/test_families.py ...       # or name the files explicitly

128 pass and the GPU end-to-end test is skipped (2026-12-12). Note: `pytest tests` collects only
`tests/v2` (the legacy files are not named explicitly).

## Bytecode and caches

The root `conftest.py` sets `sys.dont_write_bytecode = True` and `pytest.ini` disables the cache provider,
so a test run writes no `__pycache__`/`.pytest_cache` into `workflow/03_search`, `workflow/04_loci` or
`workflow/07_run` (read by the production driver). Only the root `conftest.py` itself is byte-compiled
into `./__pycache__/` (git-ignored) unless `PYTHONDONTWRITEBYTECODE=1` is set. Recommended invocation:

    PYTHONDONTWRITEBYTECODE=1 CUDA_VISIBLE_DEVICES="" pytest -q
