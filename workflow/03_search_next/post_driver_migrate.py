#!/usr/bin/env python3
"""Step `migrate` of run_post_driver.sh: the staged path rewrite (R3-02 group 3) + the MIGRATION.md file replacement,
as a deterministic copy/patch driven by workflow/04_loci_next/migration_staging/STAGING_MANIFEST.tsv.

  post_driver_migrate.py --mode preflight --workdir data/search_validation/post_driver/migrate   (DEFAULT mode)
  post_driver_migrate.py --mode apply --allow-legacy-test-patch --workdir ...                   (operator decision)
  post_driver_migrate.py --mode plan                                                             (print, write nothing)

preflight  (never modifies the repository): builds two scratch copies of the code tree (workflow/, tests/, config/,
           envs/, src/, manifests/, docs/ and the top-level files; never data/ or results/) under --workdir,
           runs the test suite on the unmigrated copy (baseline), applies phase a (path rewrite with the copy's own
           rewrite_abs_paths.py --root <copy> --allow-driver-dirs) and phase b (MIGRATION.md; the data copy of the
           support clusters is skipped: no data in a scratch copy) to the second copy, runs the suite (expect exactly
           the three legacy E-value tests to fail), applies phase c (legacy-test patch), runs it again (expect no
           test that passed in the baseline to fail). Writes results/loci_next/migration_preflight.tsv (every test
           whose outcome differs between the three runs + summary rows) and migration_preflight_verdict.md.
apply      preflight first; only if its verdict is GREEN and --allow-legacy-test-patch is given: checks every base
           sha256 of the real tree, runs the real suite (baseline), backs up every file it will touch (tarball +
           list of files it will create under --workdir/backup/), applies a + b (incl. the support-cluster copy) +
           the code-manifest regeneration (manifests/search_code_manifest.tsv, the teammate's tool) + c, re-runs the
           real suite and ROLLS BACK automatically if any test that passed in the baseline does not pass. Writes
           results/loci_next/migration_apply_verdict.md.
Verdicts: GREEN (the three-assert legacy-test patch suffices), GREEN_WITH_E2E_RETARGET (the legacy-equivalence test of
tests/v2/test_next_e2e.py must also be pointed at the superseded production caller: next_e2e_old_code_path.patch,
--allow-e2e-retarget), RED.
Exit: 0 green / applied; 50 preflight RED; 51 applied but rolled back; 52 a base sha256 differs (nothing
applied); 53 apply refused (no --allow-legacy-test-patch); 54 rollback failed (tree needs manual restore from the
backup tarball); 2 usage.
"""
from __future__ import annotations

import argparse
import csv
import datetime as dt
import hashlib
import os
import shutil
import subprocess
import sys
import tarfile
import xml.etree.ElementTree as ET
from pathlib import Path

sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent
REPO_DEFAULT = HERE.parents[1]
STAGING_REL = "workflow/04_loci_next/migration_staging"
EXPECTED_LEGACY_FAILURES = {
    "tests/v2/test_loci.py::test_different_targets_same_gene_one_locus",
    "tests/v2/test_chaining.py::test_normalise_minus_strand_and_thresholds",
    "tests/v2/test_chaining.py::test_chain_requires_an_anchor",
}
COPY_DIRS = ["workflow", "tests", "config", "envs", "src", "manifests", "docs"]
EXCLUDE = {"__pycache__", ".pytest_cache", ".git"}
REWRITE_ONLY = ["workflow/03_search/*", "workflow/07_run/*"]


def sha(p: Path) -> str:
    h = hashlib.sha256()
    with open(p, "rb") as fh:
        for b in iter(lambda: fh.read(1 << 22), b""):
            h.update(b)
    return h.hexdigest()


def now() -> str:
    return dt.datetime.now().astimezone().isoformat(timespec="seconds")


class Log:
    def __init__(self, path: Path):
        self.path = path
        path.parent.mkdir(parents=True, exist_ok=True)

    def __call__(self, msg: str):
        line = f"[migrate {dt.datetime.now().strftime('%H:%M:%S')}] {msg}"
        print(line, flush=True)
        with open(self.path, "a") as fh:
            fh.write(line + "\n")


def load_manifest(repo: Path) -> list[dict]:
    with open(repo / STAGING_REL / "STAGING_MANIFEST.tsv") as fh:
        return sorted(csv.DictReader(fh, delimiter="\t"), key=lambda r: int(r["order"]))


# ------------------------------------------------------------------------------------------------ scratch copy
def make_scratch(repo: Path, dest: Path):
    if dest.exists():
        shutil.rmtree(dest)
    dest.mkdir(parents=True)
    ign = shutil.ignore_patterns(*EXCLUDE)
    for d in COPY_DIRS:
        if (repo / d).is_dir():
            shutil.copytree(repo / d, dest / d, symlinks=True, ignore=ign)
    for f in repo.iterdir():
        if f.is_file() and f.stat().st_size < 5_000_000:
            shutil.copy2(f, dest / f.name)


# ------------------------------------------------------------------------------------------------ checks
def check_bases(tree: Path, rows: list[dict], phases: str, repo: Path, with_data: bool) -> list[str]:
    """every target's current sha256 must equal the recorded base (phase a: pre-rewrite; b: post-rewrite / ABSENT;
    c: current test file); every source must equal the recorded new_sha256 (for copies)."""
    bad = []
    rewritten = {r["target"] for r in rows if r["phase"] == "a"}
    for r in rows:
        if r["phase"] not in phases:
            continue
        if r["action"] == "copy_data" and not with_data:
            continue
        t = tree / r["target"]
        base = r["base_sha256"]
        if r["phase"] == "b" and r["target"] in rewritten and "a" in phases:
            pass  # base of phase b = result of phase a; checked after phase a
        elif base == "ABSENT":
            if t.exists():
                bad.append(f"{r['target']}: expected ABSENT, exists")
        elif not t.exists():
            bad.append(f"{r['target']}: missing")
        elif sha(t) != base:
            bad.append(f"{r['target']}: sha256 {sha(t)[:12]} != base {base[:12]}")
        if r["action"] in ("replace", "create", "copy_data"):
            src = (repo if r["action"] == "copy_data" else tree) / r["source"]
            if not src.exists() or sha(src) != r["new_sha256"]:
                bad.append(f"{r['source']}: source missing or sha256 != recorded new_sha256 (re-stage the migration)")
        if r["action"] == "preserve":
            src = tree / r["source"]
            if not src.exists() or sha(src) != r["new_sha256"]:
                bad.append(f"{r['source']}: file to preserve differs from the recorded production version")
    return bad


def syntax_check(tree: Path, files: list[str]) -> list[str]:
    bad = []
    for f in files:
        p = tree / f
        if f.endswith(".sh"):
            r = subprocess.run(["bash", "-n", str(p)], capture_output=True, text=True)
            if r.returncode:
                bad.append(f"bash -n {f}: {r.stderr.strip()}")
        elif f.endswith(".py"):
            try:
                compile(p.read_text(), str(p), "exec")  # syntax only, no bytecode written
            except SyntaxError as e:
                bad.append(f"compile {f}: {e}")
    return bad


# ------------------------------------------------------------------------------------------------ phases
def phase_a(tree: Path, rows, log: Log, workdir: Path, py: str) -> list[str]:
    tool = tree / "workflow/repo_tools/rewrite_abs_paths.py"
    cmd = [py, "-B", str(tool), "--root", str(tree), "--apply", "--quiet", "--allow-driver-dirs",
           "--list-out", str(workdir / f"rewrite_list_{tree.name}.txt")]
    for g in REWRITE_ONLY:
        cmd += ["--only", g]
    log("phase a: " + " ".join(cmd))
    r = subprocess.run(cmd, capture_output=True, text=True, cwd=str(tree))
    log(f"  rc={r.returncode} {r.stderr.strip()}")
    if r.returncode:
        return [f"rewrite_abs_paths.py failed: {r.stderr.strip()}"]
    bad = []
    for x in rows:
        if x["phase"] == "a" and sha(tree / x["target"]) != x["new_sha256"]:
            bad.append(f"{x['target']}: rewritten sha256 differs from the staged result (rewriter or base changed)")
    return bad + syntax_check(tree, [x["target"] for x in rows if x["phase"] == "a"])


def phase_b(tree: Path, repo: Path, rows, log: Log, with_data: bool) -> list[str]:
    bad = []
    for x in rows:
        if x["phase"] != "b":
            continue
        t = tree / x["target"]
        if x["action"] == "replace" and sha(t) != x["base_sha256"]:
            bad.append(f"{x['target']}: base sha256 differs before replace")
            continue
        if x["action"] == "copy_data":
            if not with_data:
                log(f"  skip (no data in this tree): copy {x['source']} -> {x['target']}")
                continue
            src = repo / x["source"]
        else:
            src = tree / x["source"]
        t.parent.mkdir(parents=True, exist_ok=True)
        shutil.copyfile(src, t)
        if x["target"].endswith(".sh") and (src.stat().st_mode & 0o111):
            t.chmod(t.stat().st_mode | 0o111)
        if sha(t) != x["new_sha256"]:
            bad.append(f"{x['target']}: copied file sha256 != recorded")
        log(f"  {x['action']:9s} {x['target']}")
    return bad + syntax_check(tree, [x["target"] for x in rows if x["phase"] == "b" and x["action"] != "copy_data"])


PATCH_FILES = {"c": "legacy_tests_evalue_mode.patch", "d": "next_e2e_old_code_path.patch"}


def phase_c(tree: Path, repo: Path, rows, log: Log, phase: str = "c") -> list[str]:
    patch = repo / STAGING_REL / PATCH_FILES[phase]
    for x in rows:
        if x["phase"] == phase and sha(tree / x["target"]) != x["base_sha256"]:
            return [f"{x['target']}: base sha256 differs before patch"]
    if shutil.which("patch"):
        cmd = ["patch", "-s", "-p1", "-d", str(tree), "-i", str(patch)]
    else:  # git apply also works outside a git work tree
        cmd = ["git", "-C", str(tree), "apply", "-p1", str(patch)]
    log(f"phase {phase}: " + " ".join(cmd))
    r = subprocess.run(cmd, capture_output=True, text=True)
    if r.returncode:
        return [f"patch failed: {r.stdout} {r.stderr}"]
    return [f"{x['target']}: patched sha256 != recorded" for x in rows
            if x["phase"] == phase and sha(tree / x["target"]) != x["new_sha256"]]


# ------------------------------------------------------------------------------------------------ tests
def run_tests(tree: Path, junit: Path, log: Log, py: str) -> dict:
    env = dict(os.environ, PYTHONDONTWRITEBYTECODE="1", CUDA_VISIBLE_DEVICES="", OMP_NUM_THREADS="1")
    cmd = ["nice", "-n", "10", py, "-B", "-m", "pytest", "tests/v2", "-q", "-p", "no:cacheprovider",
           f"--junitxml={junit}"]
    log(f"tests in {tree}: {' '.join(cmd)}")
    r = subprocess.run(cmd, capture_output=True, text=True, cwd=str(tree), env=env)
    (junit.with_suffix(".log")).write_text(r.stdout + r.stderr)
    tail = [l for l in r.stdout.splitlines() if l.strip()][-1:] or ["(no output)"]
    log(f"  rc={r.returncode} {tail[0]}")
    out = {}
    if not junit.exists():
        return out
    for tc in ET.parse(junit).getroot().iter("testcase"):
        cls, name = tc.get("classname", ""), tc.get("name", "")
        f = cls.replace(".", "/") + ".py" if cls else tc.get("file", "")
        nid = f"{f}::{name}"
        st = "passed"
        for child in tc:
            if child.tag in ("failure", "error"):
                st = "failed" if child.tag == "failure" else "error"
            elif child.tag == "skipped":
                st = "skipped"
        out[nid] = st
    return out


def counts(res: dict) -> str:
    c = {}
    for v in res.values():
        c[v] = c.get(v, 0) + 1
    return ", ".join(f"{k} {c[k]}" for k in sorted(c))


# ------------------------------------------------------------------------------------------------ preflight
def _rel(path, repo):
    """repo-relative path when `path` is inside the repository (results/ must not carry machine paths)."""
    try:
        return str(Path(path).resolve().relative_to(Path(repo).resolve()))
    except ValueError:
        return str(path)


def preflight(repo: Path, workdir: Path, resdir: Path, log: Log, py: str) -> tuple[bool, dict]:
    rows = load_manifest(repo)
    A, B = workdir / "scratch_baseline", workdir / "scratch_migrated"
    log(f"preflight: scratch copies {A} and {B} (code only, no data)")
    make_scratch(repo, A)
    make_scratch(repo, B)
    problems = check_bases(B, rows, "abcd", repo, with_data=False)
    if problems:
        log("base sha256 problems: " + "; ".join(problems))
    r0 = run_tests(A, workdir / "junit_baseline.xml", log, py)
    pa = phase_a(B, rows, log, workdir, py)
    pb = phase_b(B, repo, rows, log, with_data=False) if not pa else ["phase a failed"]
    cm = subprocess.run([py, "-B", str(B / "workflow/repo_tools/write_search_code_manifest.py"), "--check", "--code-only"],
                        capture_output=True, text=True, cwd=str(B))
    (workdir / "code_manifest_check_migrated.txt").write_text(cm.stdout + cm.stderr)
    log(f"code manifest --check --code-only on the migrated copy: rc={cm.returncode} (drift expected for the changed files)")
    r1 = run_tests(B, workdir / "junit_migrated.xml", log, py)
    pc = phase_c(B, repo, rows, log, "c")
    r2 = run_tests(B, workdir / "junit_migrated_patched.xml", log, py)
    pd_ = phase_c(B, repo, rows, log, "d")
    r3 = run_tests(B, workdir / "junit_migrated_patched_retarget.xml", log, py)
    tests = sorted(set(r0) | set(r1) | set(r2) | set(r3))
    out_rows = []
    reg1, reg2, reg3 = set(), set(), set()
    for t in tests:
        a, b, c, d = r0.get(t, "absent"), r1.get(t, "absent"), r2.get(t, "absent"), r3.get(t, "absent")
        if a == "passed" and b != "passed":
            reg1.add(t)
        if a == "passed" and c != "passed":
            reg2.add(t)
        if a == "passed" and d != "passed":
            reg3.add(t)
        if len({a, b, c, d}) > 1 or "passed" not in (a,):
            if t in EXPECTED_LEGACY_FAILURES:
                cls = "expected_legacy_evalue_assert (fixed by the legacy-test patch)" if c == "passed" else "EXPECTED_LEGACY_STILL_FAILING_AFTER_PATCH"
            elif a not in ("passed",) and b == a and c == a and d == a:
                cls = f"pre-existing in baseline ({a}); not attributable to the migration"
            elif a == "passed" and d == "passed" and c != "passed":
                cls = "fixed only by the test_next_e2e retarget patch (phase d)"
            elif a == "passed" and (b != "passed" or c != "passed" or d != "passed"):
                cls = "REGRESSION_ATTRIBUTABLE_TO_MIGRATION"
            elif a == "absent":
                cls = f"new test in the migrated tree ({b}/{c})"
            else:
                cls = "outcome changed (not a regression)"
            out_rows.append(dict(test=t, baseline=a, migrated=b, migrated_with_legacy_patch=c,
                                 migrated_with_legacy_patch_and_e2e_retarget=d, classification=cls))
    clean = not problems and not pa and not pb and not pc and not pd_ and bool(r0) and bool(r2) and bool(r3)
    if clean and not reg2:
        verdict = "GREEN"
    elif clean and not reg3:
        verdict = "GREEN_WITH_E2E_RETARGET"
    else:
        verdict = "RED"
    summ = dict(baseline=counts(r0), migrated=counts(r1), migrated_with_legacy_patch=counts(r2),
                migrated_with_legacy_patch_and_e2e_retarget=counts(r3),
                regressions_migrated=";".join(sorted(reg1)) or "none",
                regressions_migrated_with_patch=";".join(sorted(reg2)) or "none",
                regressions_migrated_with_patch_and_retarget=";".join(sorted(reg3)) or "none",
                expected_failures_observed=";".join(sorted(reg1 & EXPECTED_LEGACY_FAILURES)) or "none",
                unexpected_failures_after_migration=";".join(sorted(reg1 - EXPECTED_LEGACY_FAILURES)) or "none",
                problems="; ".join(problems + pa + pb + pc + pd_) or "none", verdict=verdict)
    green = verdict
    resdir.mkdir(parents=True, exist_ok=True)
    with open(resdir / "migration_preflight.tsv", "w") as fh:
        cols = ["test", "baseline", "migrated", "migrated_with_legacy_patch", "migrated_with_legacy_patch_and_e2e_retarget",
                "classification"]
        fh.write("\t".join(cols) + "\n")
        for k, v in summ.items():
            fh.write("\t".join([f"__summary__:{k}"] + [v if k == c else "" for c in cols[1:5]]
                                + [v if k not in cols else "counts"]) + "\n")
        for r in out_rows:
            fh.write("\t".join(r[c] for c in cols) + "\n")
    rw = (workdir / f"rewrite_list_{B.name}.txt")
    touched = [x["target"] for x in rows]
    md = [f"# Migration preflight -- verdict {summ['verdict']}", "",
          f"Run {now()} by `workflow/03_search_next/post_driver_migrate.py --mode preflight` on scratch copies under "
          f"`{_rel(workdir, repo)}` (code only; the real tree was not modified).", "",
          "| run | test outcomes |", "|---|---|",
          f"| baseline (unmigrated copy) | {summ['baseline']} |", f"| migrated (path rewrite + MIGRATION) | {summ['migrated']} |",
          f"| migrated + legacy-test patch | {summ['migrated_with_legacy_patch']} |",
          f"| migrated + legacy-test patch + test_next_e2e retarget | {summ['migrated_with_legacy_patch_and_e2e_retarget']} |", "",
          "GREEN = the three-assert legacy-test patch suffices; GREEN_WITH_E2E_RETARGET = also needs "
          "`next_e2e_old_code_path.patch` (ALLOW_E2E_RETARGET=1); RED = apply refused.", "",
          f"* Tests that passed in the baseline and fail after the migration: {summ['regressions_migrated']}",
          f"* ... of which NOT among the three expected legacy E-value asserts: {summ['unexpected_failures_after_migration']}",
          f"* ... after the migration + the three-assert legacy-test patch: {summ['regressions_migrated_with_patch']}",
          f"* ... after the migration + legacy patch + e2e retarget: {summ['regressions_migrated_with_patch_and_retarget']}",
          f"* Expected legacy failures observed: {summ['expected_failures_observed']}",
          f"* Problems (base sha256, rewrite, copy, patch): {summ['problems']}",
          f"* Files the path rewriter changed in the copy: {', '.join(l.split(chr(9))[0] for l in rw.read_text().splitlines()) if rw.exists() else 'n/a'}",
          "* Files the step touches in the real tree when applied (STAGING_MANIFEST.tsv): " + ", ".join(f"`{t}`" for t in touched),
          "* Outside workflow/03_search, 04_loci, 07_run and our own directories, apply ALSO writes: "
          "`data/library/clusters/support_clusters_c50.tsv.gz` (copy), `manifests/search_code_manifest.tsv` "
          "(code-manifest regeneration by `workflow/repo_tools/write_search_code_manifest.py`), "
          "`tests/v2/test_loci.py` and `tests/v2/test_chaining.py` (legacy-test patch), `tests/v2/test_next_e2e.py` "
          "(only with ALLOW_E2E_RETARGET=1), and its own backup/log files "
          "under data/search_validation/post_driver/.",
          "* Code-manifest drift reported on the migrated copy (`--check --code-only`): see "
          f"`{_rel(workdir / 'code_manifest_check_migrated.txt', repo)}`.", ""]
    (resdir / "migration_preflight_verdict.md").write_text("\n".join(md) + "\n")
    log(f"preflight verdict {summ['verdict']}; {resdir / 'migration_preflight.tsv'}")
    return verdict, summ


# ------------------------------------------------------------------------------------------------ apply
def apply(repo: Path, workdir: Path, resdir: Path, log: Log, py: str, retarget: bool) -> int:
    rows = load_manifest(repo)
    if not retarget:
        rows = [r for r in rows if r["phase"] != "d"]
    problems = check_bases(repo, rows, "abcd", repo, with_data=True)
    if problems:
        log("REFUSING: " + "; ".join(problems))
        return 52
    r0 = run_tests(repo, workdir / "junit_real_baseline.xml", log, py)
    touch = sorted({x["target"] for x in rows} | {"manifests/search_code_manifest.tsv"})
    existing = [t for t in touch if (repo / t).exists()]
    created = [t for t in touch if not (repo / t).exists()]
    bk = workdir / "backup"
    bk.mkdir(parents=True, exist_ok=True)
    stamp = dt.datetime.now().strftime("%Y%m%dT%H%M%S")
    tarp = bk / f"pre_migration_{stamp}.tar.gz"
    with tarfile.open(tarp, "w:gz") as tf:
        for t in existing:
            tf.add(repo / t, arcname=t)
    (bk / f"pre_migration_{stamp}.created.txt").write_text("\n".join(created) + "\n")
    (bk / f"pre_migration_{stamp}.sha256.tsv").write_text("".join(f"{t}\t{sha(repo / t)}\n" for t in existing))
    log(f"backup {tarp} ({len(existing)} files; {len(created)} to be created)")

    def rollback(reason: str) -> int:
        log(f"ROLLING BACK: {reason}")
        with tarfile.open(tarp) as tf:
            tf.extractall(repo)
        for t in created:
            p = repo / t
            if p.is_file():
                p.unlink()
        sup = repo / "workflow/04_loci/superseded_production_evalue"
        if "workflow/04_loci/superseded_production_evalue/README.md" in created and sup.exists():
            shutil.rmtree(sup)
        ok = all(sha(repo / l.split("\t")[0]) == l.split("\t")[1].strip()
                 for l in (bk / f"pre_migration_{stamp}.sha256.tsv").read_text().splitlines() if l)
        ok &= not any((repo / t).exists() for t in created)
        log("rollback verified: every touched file has its pre-migration sha256" if ok else
            "ROLLBACK INCOMPLETE: restore manually from " + str(tarp))
        return 51 if ok else 54

    try:
        pa = phase_a(repo, rows, log, workdir, py)
        if pa:
            return rollback("phase a: " + "; ".join(pa))
        pb = phase_b(repo, repo, rows, log, with_data=True)
        if pb:
            return rollback("phase b: " + "; ".join(pb))
        cm = subprocess.run([py, "-B", str(repo / "workflow/repo_tools/write_search_code_manifest.py")],
                            capture_output=True, text=True, cwd=str(repo))
        (workdir / "code_manifest_regeneration.txt").write_text(cm.stdout + cm.stderr)
        log(f"code manifest regenerated: rc={cm.returncode}")
        if cm.returncode:
            return rollback("write_search_code_manifest.py failed")
        pc = phase_c(repo, repo, rows, log, "c")
        if pc:
            return rollback("phase c: " + "; ".join(pc))
        if retarget:
            pd_ = phase_c(repo, repo, rows, log, "d")
            if pd_:
                return rollback("phase d: " + "; ".join(pd_))
        rm = subprocess.run([py, "-B", str(repo / "workflow/04_loci_next/rule_manifest.py"), "check"],
                            capture_output=True, text=True, cwd=str(repo))
        if rm.returncode:
            return rollback("rule_manifest.py check not green after migration: " + rm.stdout.strip())
        r1 = run_tests(repo, workdir / "junit_real_migrated.xml", log, py)
        reg = sorted(t for t, v in r0.items() if v == "passed" and r1.get(t) != "passed")
        if reg or not r1:
            return rollback("tests that passed before fail now: " + (", ".join(reg) or "no test result"))
    except Exception as e:  # noqa: BLE001
        return rollback(f"exception {e.__class__.__name__}: {e}")
    md = [f"# Migration APPLIED {now()}", "", f"Backup: `{tarp}` (+ `.created.txt`, `.sha256.tsv`).",
          f"Real-tree tests before: {counts(r0)}; after: {counts(r1)}; no test that passed before fails.",
          "Files changed/created: " + ", ".join(f"`{t}`" for t in touch), ""]
    (resdir / "migration_apply_verdict.md").write_text("\n".join(md) + "\n")
    log("migration applied")
    return 0


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--mode", choices=["preflight", "apply", "plan"], default="preflight")
    ap.add_argument("--repo", default=str(REPO_DEFAULT))
    ap.add_argument("--workdir", required=True)
    ap.add_argument("--resdir", default=None, help="default <repo>/results/loci_next")
    ap.add_argument("--allow-legacy-test-patch", action="store_true")
    ap.add_argument("--allow-e2e-retarget", action="store_true",
                    help="also apply next_e2e_old_code_path.patch (needed when the preflight verdict is GREEN_WITH_E2E_RETARGET)")
    ap.add_argument("--python", default=sys.executable)
    a = ap.parse_args(argv)
    repo = Path(a.repo).resolve()
    workdir = Path(a.workdir).resolve()
    resdir = Path(a.resdir).resolve() if a.resdir else repo / "results/loci_next"
    if a.mode == "plan":
        for r in load_manifest(repo):
            print(f"{r['order']:>2} {r['phase']} {r['action']:9s} {r['target']}  base={r['base_sha256'][:12]} "
                  f"<- {r['source']}  new={r['new_sha256'][:12]}")
        print("preflight: scratch copies + 4 test runs (baseline / migrated / + legacy patch / + e2e retarget); apply: preflight + backup + real apply + real tests + automatic rollback")
        return 0
    workdir.mkdir(parents=True, exist_ok=True)
    log = Log(workdir / "migrate.log")
    verdict, summ = preflight(repo, workdir, resdir, log, a.python)
    if a.mode == "preflight":
        return 0 if verdict != "RED" else 50
    if verdict == "RED":
        log("apply refused: preflight verdict RED")
        return 50
    if not a.allow_legacy_test_patch:
        log("apply refused: the legacy-test patch needs the operator's decision (ALLOW_LEGACY_TEST_PATCH=1)")
        return 53
    if verdict == "GREEN_WITH_E2E_RETARGET" and not a.allow_e2e_retarget:
        log("apply refused: the preflight needs the test_next_e2e retarget patch too (ALLOW_E2E_RETARGET=1)")
        return 53
    return apply(repo, workdir, resdir, log, a.python, retarget=verdict == "GREEN_WITH_E2E_RETARGET")


if __name__ == "__main__":
    sys.exit(main())
