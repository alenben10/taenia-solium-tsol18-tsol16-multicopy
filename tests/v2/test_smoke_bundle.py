"""Smoke bundle of the integration (S3-26, reduced form; tests/smoke/, `make smoke`).

Fast (always collected): tests/smoke is internally consistent (MANIFEST.sha256 / CODE.sha256 / CLOSURE.tsv /
BUNDLE.tsv / expected/ agree, relative paths only, no machine-specific file packed, no absolute path), the runner and
the cutter apply the same code/document rule, and none of the smoke files is git-ignored.
Slow (ADHESOME_RUN_SLOW=1; ~1 min; env adhesome; needs the bundle archive, a deposit item): the full smoke run
(tests/smoke/run_smoke.sh) must PASS. Nothing is written into the repository (the runner uses a temp dir).
"""
from __future__ import annotations

import csv
import importlib.util
import os
import shutil
import subprocess
import sys
from pathlib import Path

import pytest

REPO = Path(__file__).resolve().parents[2]
SMOKE = REPO / "tests" / "smoke"


def _load(name: str, path: Path):
    spec = importlib.util.spec_from_file_location(name, path)
    mod = importlib.util.module_from_spec(spec)
    sys.dont_write_bytecode = True
    spec.loader.exec_module(mod)
    return mod


bsb = _load("build_smoke_bundle", REPO / "workflow" / "repo_tools" / "build_smoke_bundle.py")
smoke = _load("smoke_runner", SMOKE / "smoke.py")


def test_smoke_dir_is_consistent():
    errs = bsb.check()
    assert not errs, "\n".join(errs)


def test_expected_key_numbers_and_outcome():
    rows = list(csv.DictReader(open(SMOKE / "expected" / "key_numbers.tsv", newline=""), delimiter="\t"))
    assert len(rows) > 500 and {"name", "value"} <= set(rows[0])
    outcome = bsb.read_kv(SMOKE / "expected" / "outcome.tsv")
    assert outcome["run_all_exit"].lstrip("-").isdigit()
    # a run stopped by a failing step records that module-11 script; a complete run (bundle re-cut at the
    # close of round 2: exit 0, all steps) records the final step `tests`
    assert outcome["last_step"].startswith("workflow/11_integration/") or (
        outcome["last_step"] == "tests" and outcome["run_all_exit"] == "0")
    if outcome["run_all_exit"] != "0":
        assert outcome.get("note"), "a non-zero expected exit must carry an explanation (note)"
    outs = bsb.read_sums(SMOKE / "expected" / "outputs.sha256")
    assert set(outs) <= set(bsb.EXPECTED_OUTPUTS)
    for must in ("family_counts_by_species_canonical.tsv", "tsol_adhesome_master.tsv", "figure_table_plan.tsv"):
        assert must in outs


def test_bundle_inputs_are_not_code_and_code_is_tracked_workflow():
    man = bsb.read_sums(SMOKE / "MANIFEST.sha256")
    code = bsb.read_sums(SMOKE / "CODE.sha256")
    assert all(r.startswith("workflow/") and not bsb.is_doc(r) for r in code)
    gitc = {r["path"]: r["git"] for r in csv.DictReader(open(SMOKE / "CLOSURE.tsv", newline=""), delimiter="\t")}
    for r in man:   # an input under workflow/ is a scanned document or a file a clone would not have
        if r.startswith("workflow/"):
            assert bsb.is_doc(r) or gitc.get(r) == "ignored-or-absent", r
    assert not (set(man) & bsb.NEVER_PACK)
    info = bsb.read_kv(SMOKE / "BUNDLE.tsv")
    assert not os.path.isabs(info["default_location"]) and info["default_location"].startswith("data/")


def test_runner_and_cutter_share_the_document_rule(tmp_path):
    names = ["README.md", "README_depth.md", "synthesis_template.md", "response_summary_template.md", "x.py", "y.sh",
             "z.tsv", "__pycache__", "a.pyc"]
    for n in names:
        (tmp_path / n).mkdir() if n == "__pycache__" else (tmp_path / n).write_text("")
    skipped = smoke.code_only(str(tmp_path), names)
    for n in names:
        if n == "__pycache__" or n.endswith(".pyc"):
            assert n in skipped
        else:
            assert (n in skipped) == bsb.is_doc("workflow/m/" + n), n


@pytest.mark.skipif(shutil.which("git") is None or not (REPO / ".git").exists(), reason="no git work tree")
def test_smoke_files_are_not_git_ignored():
    files = [str(p.relative_to(REPO)) for p in SMOKE.rglob("*") if p.is_file() and "__pycache__" not in p.parts]
    files += ["workflow/repo_tools/build_smoke_bundle.py", "tests/v2/test_smoke_bundle.py"]
    p = subprocess.run(["git", "check-ignore", "--no-index", *files], cwd=REPO, capture_output=True, text=True)
    assert p.stdout.strip() == "", f"git-ignored smoke files: {p.stdout}"
    info = bsb.read_kv(SMOKE / "BUNDLE.tsv")
    q = subprocess.run(["git", "check-ignore", "-q", "--no-index", info["default_location"]], cwd=REPO)
    assert q.returncode == 0, "the bundle archive (a deposit item) must stay git-ignored"


@pytest.mark.slow
@pytest.mark.skipif(os.environ.get("ADHESOME_RUN_SLOW") != "1", reason="slow test: set ADHESOME_RUN_SLOW=1")
def test_full_smoke_run(tmp_path):
    env = dict(os.environ, ADHESOME_SMOKE_TMP=str(tmp_path))
    p = subprocess.run(["bash", str(SMOKE / "run_smoke.sh")], cwd=REPO, env=env, capture_output=True, text=True)
    if p.returncode == 2 and "NOT RUN" in (p.stdout + p.stderr):
        pytest.skip("smoke bundle archive not present (deposit item; `make smoke-local` on the study machine)")
    assert p.returncode == 0, (p.stdout + p.stderr)[-4000:]
    assert "== PASS" in p.stdout
