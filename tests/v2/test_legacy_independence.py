"""The v2 study does not depend on the superseded 2024 pipeline (review point S3-12 / R3-34).

* no Python file of the v2 tree imports the legacy packages `src` / `analysis`;
* no v2 script calls a legacy script or reads a legacy input;
* the legacy tests/conftest.py (an ancestor conftest of tests/v2 until the relocation) imports without src/;
* a default test session (legacy tests not collected) has not imported any legacy module;
* every legacy entry point carries the SUPERSEDED banner, in either layout (before or after
  workflow/repo_tools/relocate_legacy_2024.sh);
* the relocation script's dry run changes nothing and reports a consistent plan.
Read-only; writes nothing into the repository.
"""
from __future__ import annotations

import ast
import json
import os
import re
import subprocess
import sys
from pathlib import Path

import pytest

REPO = Path(__file__).resolve().parents[2]
V2_ROOTS = [REPO / "workflow", REPO / "tests" / "v2"]
LEGACY_PACKAGES = {"src", "analysis"}
LEGACY_PATH_RE = re.compile(
    r"scripts/(run_blastx|run_mmseqs_gpu|run_pipeline|build_blast_db|build_mmseqs_db|download_data|setup_env)\.sh"
    r"|config/parameters\.json|data/datasets\.json|data/demo/"
    r"|\bsrc/(blast_parser|config|families|hsp_filters|prepare_raw_metrics|prepare_reference_db)\.py"
    r"|\banalysis/(filter_hsps|count_best_hsp|count_hits_and_hsps|summarize_adhesome|extract_coordinates"
    r"|extract_multifasta_windows|cross_genomic_transcriptomic|compare_datasets)\.py")
SKIP_PARTS = {"__pycache__", ".git", "work", "scratch"}


def _v2_files(suffixes):
    for root in V2_ROOTS:
        for p in root.rglob("*"):
            if p.suffix in suffixes and p.is_file() and not (SKIP_PARTS & set(p.relative_to(REPO).parts)):
                yield p


def test_no_v2_python_imports_legacy_packages():
    bad = []
    for p in list(_v2_files({".py"})) + [REPO / "conftest.py"]:
        try:
            tree = ast.parse(p.read_text(encoding="utf-8", errors="replace"))
        except SyntaxError:
            continue
        for node in ast.walk(tree):
            mods = []
            if isinstance(node, ast.Import):
                mods = [a.name for a in node.names]
            elif isinstance(node, ast.ImportFrom) and node.level == 0 and node.module:
                mods = [node.module]
            for m in mods:
                if m.split(".")[0] in LEGACY_PACKAGES:
                    bad.append(f"{p.relative_to(REPO)}:{node.lineno}: {m}")
    assert not bad, "v2 code imports the legacy 2024 packages:\n" + "\n".join(bad)


def test_no_v2_script_calls_legacy_code_or_inputs():
    bad = []
    for p in _v2_files({".py", ".sh", ".R", ".r", ".smk", ".mk"}):
        if p.parts[len(REPO.parts):][:2] == ("workflow", "repo_tools") or p == Path(__file__).resolve():
            continue  # repository tools may name legacy paths (relocation script, commit planning)
        for i, line in enumerate(p.read_text(encoding="utf-8", errors="replace").splitlines(), 1):
            if LEGACY_PATH_RE.search(line):
                bad.append(f"{p.relative_to(REPO)}:{i}: {line.strip()[:120]}")
    mk = REPO / "Makefile"
    for i, line in enumerate(mk.read_text(encoding="utf-8").splitlines(), 1):
        if LEGACY_PATH_RE.search(line):
            bad.append(f"Makefile:{i}: {line.strip()[:120]}")
    assert not bad, "v2 code refers to legacy scripts or inputs:\n" + "\n".join(bad)


def test_legacy_conftest_imports_without_src():
    legacy_conftest = REPO / "tests" / "conftest.py"
    if not legacy_conftest.exists():
        pytest.skip("legacy tests already relocated to legacy/2024 (no ancestor conftest of tests/v2)")
    code = ("import sys, importlib.util\n"
            "sys.dont_write_bytecode = True\n"
            "sys.modules['src'] = None  # any `import src...` now raises ImportError\n"
            "sys.modules['analysis'] = None\n"
            f"spec = importlib.util.spec_from_file_location('legacy_conftest_probe', {str(legacy_conftest)!r})\n"
            "mod = importlib.util.module_from_spec(spec); spec.loader.exec_module(mod)\n"
            "print('ok')\n")
    r = subprocess.run([sys.executable, "-B", "-c", code], capture_output=True, text=True, cwd=str(REPO / "tests" / "v2"),
                       env={**os.environ, "PYTHONDONTWRITEBYTECODE": "1"})
    assert r.returncode == 0 and r.stdout.strip() == "ok", r.stderr[-2000:]


def test_default_session_did_not_import_legacy_modules(request):
    if any("legacy" in it.keywords for it in request.session.items):
        pytest.skip("legacy tests are part of this session")
    legacy_dirs = [REPO / d for d in ("src", "analysis")] + [REPO / "legacy" / "2024"]
    loaded = []
    for name, mod in list(sys.modules.items()):
        f = getattr(mod, "__file__", None)
        if not f:
            continue
        fp = Path(f).resolve()
        if any(fp.is_relative_to(d) for d in legacy_dirs):
            loaded.append(f"{name} ({fp.relative_to(REPO)})")
    assert not loaded, "legacy modules imported in a v2 session: " + ", ".join(loaded)


def _legacy_root():
    for root in (REPO / "legacy" / "2024", REPO):
        if (root / "src" / "blast_parser.py").exists():
            return root
    return None


def test_legacy_entry_points_carry_superseded_banner():
    root = _legacy_root()
    if root is None:
        pytest.skip("legacy pipeline not present in this tree")
    files = (sorted((root / "src").glob("*.py")) + sorted((root / "analysis").glob("*.py"))
             + sorted((root / "scripts").glob("*.sh")) + sorted((root / "tests").glob("test_*.py"))
             + [root / "tests" / "conftest.py"])
    missing = [str(f.relative_to(REPO)) for f in files
               if "SUPERSEDED" not in "".join(f.read_text(encoding="utf-8").splitlines(True)[:6])]
    for d in ("src", "analysis", "scripts", "notebooks"):
        if not (root / d / "LEGACY.md").exists():
            missing.append(f"{(root / d).relative_to(REPO)}/LEGACY.md")
    legacy_nb = root / "notebooks" / "01_taenia_solium_adhesome_pipeline_demo.ipynb"
    if legacy_nb.exists():
        first = json.loads(legacy_nb.read_text(encoding="utf-8"))["cells"][0]
        if "SUPERSEDED" not in "".join(first["source"]):
            missing.append(f"{legacy_nb.relative_to(REPO)} (first cell)")
    for f in ("environment.yml", "requirements.txt", "pyproject.toml"):
        p = root / f
        if p.exists() and "SUPERSEDED" not in p.read_text(encoding="utf-8").splitlines()[0]:
            missing.append(str(p.relative_to(REPO)))
    assert not missing, "legacy entry points without the SUPERSEDED banner: " + ", ".join(missing)


def test_relocation_script_dry_run_changes_nothing():
    script = REPO / "workflow" / "repo_tools" / "relocate_legacy_2024.sh"
    if not (REPO / ".git").exists():
        pytest.skip("not a git work tree")
    before = subprocess.run(["git", "status", "--porcelain", "--untracked-files=all", "--", "legacy", "src", "tests"],
                            cwd=REPO, capture_output=True, text=True).stdout
    r = subprocess.run(["bash", str(script), "--repo", str(REPO)], capture_output=True, text=True,
                       env={**os.environ, "PYTHONDONTWRITEBYTECODE": "1"})
    after = subprocess.run(["git", "status", "--porcelain", "--untracked-files=all", "--", "legacy", "src", "tests"],
                           cwd=REPO, capture_output=True, text=True).stdout
    assert r.returncode == 0, r.stdout[-1500:] + r.stderr[-1500:]
    assert "DRY RUN" in r.stdout
    assert before == after
