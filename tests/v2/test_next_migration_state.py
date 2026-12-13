"""State of the post-driver migration (workflow/04_loci_next -> workflow/04_loci + workflow/07_run; MIGRATION.md,
workflow/04_loci_next/migration_staging/STAGING_MANIFEST.tsv, run_post_driver.sh step `migrate`).

* tree NOT migrated (workflow/04_loci/loci_lib.py differs from the _next copy): reported as "not migrated" (skip);
  the staging itself is still checked: every staged base sha256 matches the current tree (otherwise the migration
  would refuse to apply and the staging must be regenerated).
* tree migrated: every migrated file is byte-identical to its source (_next file or staged file), the superseded
  production files are preserved with the recorded sha256, and the fixed-rule manifest check passes.
Read-only."""
from __future__ import annotations

import csv
import hashlib
import subprocess
import sys
from pathlib import Path

import pytest

REPO = Path(__file__).resolve().parents[2]
NEXT = REPO / "workflow" / "04_loci_next"
STAGING = NEXT / "migration_staging" / "STAGING_MANIFEST.tsv"


def sha(p: Path) -> str:
    return hashlib.sha256(p.read_bytes()).hexdigest()


def manifest():
    with open(STAGING) as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def migrated() -> bool:
    return (REPO / "workflow/04_loci/loci_lib.py").read_bytes() == (NEXT / "loci_lib.py").read_bytes()


@pytest.mark.skipif(not STAGING.exists(), reason="no migration staging in this tree")
def test_unmigrated_tree_matches_staged_bases():
    if migrated():
        pytest.skip("tree is migrated (see test_migrated_tree_is_byte_identical_to_sources)")
    bad = []
    rows = manifest()
    rewritten = {r["target"] for r in rows if r["phase"] == "a"}
    for r in rows:
        t = REPO / r["target"]
        check_base = r["action"] in ("rewrite", "patch") or (r["action"] == "replace" and r["target"] not in rewritten)
        if check_base and (not t.exists() or sha(t) != r["base_sha256"]):
            bad.append(f"{r['target']}: current sha256 != staged base (re-stage: make_staging_manifest.py)")
        if r["action"] in ("preserve", "create", "copy_data") and t.exists():
            bad.append(f"{r['target']}: exists although the tree is not migrated")
    assert not bad, "\n".join(bad)
    pytest.skip("not migrated: workflow/04_loci/loci_lib.py differs from workflow/04_loci_next/loci_lib.py "
                "(staging consistent with the current tree)")


@pytest.mark.skipif(not STAGING.exists(), reason="no migration staging in this tree")
def test_migrated_tree_is_byte_identical_to_sources():
    if not migrated():
        pytest.skip("not migrated: workflow/04_loci/loci_lib.py differs from workflow/04_loci_next/loci_lib.py")
    bad = []
    for r in manifest():
        t = REPO / r["target"]
        if r["phase"] == "a":
            continue  # superseded by phase b for the two driver scripts; checked via new_sha256 of phase b/README
        if r["phase"] in ("c", "d") and t.exists() and sha(t) == r["base_sha256"]:
            continue  # test patches are separate operator decisions (ALLOW_LEGACY_TEST_PATCH / ALLOW_E2E_RETARGET)
        if r["action"] == "copy_data" and not (REPO / r["source"]).exists():
            continue
        if not t.exists():
            bad.append(f"{r['target']}: missing")
        elif sha(t) != r["new_sha256"]:
            bad.append(f"{r['target']}: sha256 != recorded result of the migration")
        if r["action"] == "replace" and not r["source"].startswith("workflow/04_loci_next/migration_staging"):
            if t.read_bytes() != (REPO / r["source"]).read_bytes():
                bad.append(f"{r['target']}: not byte-identical to {r['source']}")
    a_only = [r for r in manifest() if r["phase"] == "a" and r["target"] not in
              {x["target"] for x in manifest() if x["phase"] == "b"}]
    for r in a_only:
        if sha(REPO / r["target"]) != r["new_sha256"]:
            bad.append(f"{r['target']}: path rewrite result differs from the staged one")
    assert not bad, "\n".join(bad)
    data_files = ["data/pfam/Pfam-A.hmm.gz", "data/search_validation/support_clusters/support_clusters.tsv.gz"]
    if not all((REPO / f).exists() for f in data_files):
        pytest.skip("rule-defining data not in this tree (code-only copy): rule manifest check not possible")
    r = subprocess.run([sys.executable, "-B", str(NEXT / "rule_manifest.py"), "check"], capture_output=True, text=True)
    assert r.returncode == 0, r.stdout + r.stderr
