"""Repository-level pytest hooks (loaded before any test module; see pytest.ini and tests/README.md).

1. No bytecode: tests/v2 puts workflow/04_loci and workflow/03_search/lib on sys.path, and module tests
   import workflow/05_domains and 08_adhesome code. Writing __pycache__ there would modify directories that
   the production driver (workflow/07_run/run_all_genomes.sh) reads, so bytecode writing is switched off
   for the whole session, whatever PYTHONDONTWRITEBYTECODE says.
2. Legacy 2024 tests (tests/test_*.py, marker `legacy`) are not collected by default; set
   ADHESOME_RUN_LEGACY=1 or name a legacy file explicitly (`pytest tests/test_families.py`).
3. GPU gate, independent of tests/v2/conftest.py (which is not loaded when only legacy files are run):
   marker `gpu` -> skipped unless ADHESOME_RUN_GPU=1; `gpu` + `legacy` -> additionally needs
   ADHESOME_RUN_LEGACY_GPU=1.
"""
from __future__ import annotations

import os
import sys
from pathlib import Path

import pytest

sys.dont_write_bytecode = True

REPO = Path(__file__).resolve().parent
# Legacy tests BEFORE the relocation of S3-12 (tests/test_*.py + tests/conftest.py). After
# workflow/repo_tools/relocate_legacy_2024.sh --execute they live in legacy/2024/tests, a self-contained pytest
# project with its own pytest.ini and conftest.py (run: `pytest legacy/2024` or `make test-legacy`); the hooks
# below then find no legacy file and do nothing. The default v2 collection never imports src/ or analysis/
# (tests/v2/test_legacy_independence.py).
LEGACY_TEST_DIR = REPO / "tests"
RELOCATED_LEGACY_DIR = REPO / "legacy" / "2024"


def _is_legacy_test_file(path: Path) -> bool:
    return path.parent == LEGACY_TEST_DIR and path.name.startswith("test_") and path.suffix == ".py"


def _explicit_paths(config) -> set[Path]:
    out = set()
    for a in config.invocation_params.args:
        a = str(a).split("::", 1)[0]
        if not a or a.startswith("-"):
            continue
        p = Path(a)
        if not p.is_absolute():
            p = Path(config.invocation_params.dir) / p
        out.add(p.resolve())
    return out


def _bind_legacy_conftest_module():
    """Legacy tests do `from tests.conftest import ...`. `tests` is a namespace package, and module tests
    (e.g. workflow/08_adhesome/tests/conftest.py) put other directories that contain a `tests/` folder on
    sys.path first, so `tests.conftest` could resolve to the wrong file. Bind it to tests/conftest.py."""
    import importlib.util

    target = LEGACY_TEST_DIR / "conftest.py"
    mod = sys.modules.get("tests.conftest")
    if mod is not None and Path(getattr(mod, "__file__", "")).resolve() == target:
        return
    spec = importlib.util.spec_from_file_location("tests.conftest", target)
    mod = importlib.util.module_from_spec(spec)
    sys.modules["tests.conftest"] = mod
    spec.loader.exec_module(mod)


def pytest_ignore_collect(collection_path, config):
    p = Path(collection_path).resolve()
    if not _is_legacy_test_file(p):
        return None
    if os.environ.get("ADHESOME_RUN_LEGACY") == "1" or p in _explicit_paths(config):
        _bind_legacy_conftest_module()
        return None
    return True


def pytest_configure(config):
    if (os.environ.get("ADHESOME_RUN_LEGACY") == "1" and (RELOCATED_LEGACY_DIR / "pytest.ini").is_file()
            and not any(LEGACY_TEST_DIR.glob("test_*.py"))):
        config.issue_config_time_warning(pytest.PytestConfigWarning(
            "ADHESOME_RUN_LEGACY=1: the 2024 tests were relocated to legacy/2024/ (S3-12); run them with "
            "`pytest legacy/2024` (own pytest.ini) or `make test-legacy`. This run collects the v2 tests only."),
            stacklevel=2)


def pytest_collection_modifyitems(config, items):
    gpu_ok = os.environ.get("ADHESOME_RUN_GPU") == "1"
    legacy_gpu_ok = gpu_ok and os.environ.get("ADHESOME_RUN_LEGACY_GPU") == "1"
    for it in items:
        if "gpu" not in it.keywords:
            continue
        if "legacy" in it.keywords and not legacy_gpu_ok:
            it.add_marker(pytest.mark.skip(
                reason="legacy GPU test: needs ADHESOME_RUN_GPU=1 and ADHESOME_RUN_LEGACY_GPU=1"))
        elif not gpu_ok:
            it.add_marker(pytest.mark.skip(reason="GPU test: set ADHESOME_RUN_GPU=1"))
