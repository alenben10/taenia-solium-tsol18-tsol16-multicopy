#!/usr/bin/env python3
"""Write STAGING_MANIFEST.tsv: every file the post-driver migration touches, the sha256 of the BASE it applies to
and the sha256 of the result. Run ONCE while staging (2026-12-12, driver still running, nothing applied):

    python -B workflow/04_loci_next/migration_staging/make_staging_manifest.py --rewritten-tree <scratch copy after rewrite>

<scratch copy after rewrite> = a copy of workflow/ on which `rewrite_abs_paths.py --root <copy> --apply --allow-driver-dirs
--only 'workflow/03_search/*' --only 'workflow/07_run/*'` was run (gives the post-rewrite sha256 of the six files of
group 3). The migration step (workflow/03_search_next/post_driver_migrate.py) refuses to apply anything when a
base sha256 differs; it never regenerates this manifest.

Phases (in order):  a = path rewrite (R3-02 group 3); b = MIGRATION.md (preserve, replace, create, copy_data);
                    c = legacy-test patch (three tests request anchor_mode="evalue");
                    d = test_next_e2e.py legacy-equivalence test retargeted to the superseded production caller.
"""
from __future__ import annotations

import argparse
import hashlib
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent
REPO = HERE.parents[2]
NEXT = "workflow/04_loci_next"
STAGED = HERE / "files"
SUP = "workflow/04_loci/superseded_production_evalue"
REWRITE = ["workflow/03_search/README.md", "workflow/03_search/lib/common.sh", "workflow/07_run/README.md",
           "workflow/07_run/postprocess_domains.sh", "workflow/07_run/run_all_genomes.sh", "workflow/07_run/run_completeness.sh"]
REPLACE_NEXT = [("workflow/04_loci/loci_lib.py", "loci_lib.py"), ("workflow/04_loci/hsp_to_loci.py", "hsp_to_loci.py"),
                ("workflow/04_loci/annotate_loci.py", "annotate_loci.py"),
                ("workflow/04_loci/validate_synth.py", "validate_synth.py"), ("workflow/04_loci/README.md", "README.md"),
                ("workflow/07_run/validate_loci.py", "validate_loci.py"),
                ("workflow/07_run/locus_domains.py", "locus_domains.py")]
STAGED_DRIVER = ["workflow/07_run/run_all_genomes.sh", "workflow/07_run/postprocess_domains.sh"]
SC_SRC = "data/search_validation/support_clusters/support_clusters.tsv.gz"
SC_DST = "data/library/clusters/support_clusters_c50.tsv.gz"
PATCH = HERE / "legacy_tests_evalue_mode.patch"
PATCHED = ["tests/v2/test_chaining.py", "tests/v2/test_loci.py"]
PATCH_D = HERE / "next_e2e_old_code_path.patch"
PATCHED_D = ["tests/v2/test_next_e2e.py"]
COLS = ["order", "phase", "action", "target", "base_sha256", "source", "new_sha256", "note"]


def sha(p: Path) -> str:
    return hashlib.sha256(p.read_bytes()).hexdigest()


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--rewritten-tree", required=True)
    ap.add_argument("--out", default=str(HERE / "STAGING_MANIFEST.tsv"))
    a = ap.parse_args(argv)
    rt = Path(a.rewritten_tree)
    rows = []

    def add(phase, action, target, base, source, new, note=""):
        rows.append(dict(order=len(rows) + 1, phase=phase, action=action, target=target, base_sha256=base,
                         source=source, new_sha256=new, note=note))
    post = {}
    for f in REWRITE:
        post[f] = sha(rt / f)
        add("a", "rewrite", f, sha(REPO / f), "workflow/repo_tools/rewrite_abs_paths.py", post[f],
            "R3-02 group 3 (docs/REPRODUCE.md); result must equal new_sha256")
    for tgt, src in REPLACE_NEXT:
        suffix = ".superseded" if tgt.startswith("workflow/07_run/") else ""  # not scanned as stage-04 code
        add("b", "preserve", f"{SUP}/{tgt.split('/')[1]}/{Path(tgt).name}{suffix}", "ABSENT", tgt, sha(REPO / tgt),
            "byte-identical copy of the superseded production file")
    add("b", "create", f"{SUP}/README.md", "ABSENT", str((STAGED / SUP / "README.md").relative_to(REPO)),
        sha(STAGED / SUP / "README.md"), "what the superseded files are, with sha256")
    for tgt, src in REPLACE_NEXT:
        add("b", "replace", tgt, sha(REPO / tgt), f"{NEXT}/{src}", sha(REPO / NEXT / src),
            "MIGRATION.md section 1 (byte-identical copy of the _next file)")
    for f in STAGED_DRIVER:
        add("b", "replace", f, post[f], str((STAGED / f).relative_to(REPO)), sha(STAGED / f),
            "MIGRATION.md section 2 (step 4 fixed-rule command, step 6 validation)" if f.endswith("run_all_genomes.sh")
            else "locus_domains.py --loci-dir explicit; comment: driver step 6 now runs the scan")
    add("b", "copy_data", SC_DST, "ABSENT", SC_SRC, sha(REPO / SC_SRC),
        "MIGRATION.md section 1: support clusters are a library-level artefact read by the new driver command")
    tmp = Path(tempfile.mkdtemp(prefix="stage_patch_", dir=str(REPO / "data/search_validation/post_driver_scratch")))
    try:
        for f in PATCHED:
            (tmp / f).parent.mkdir(parents=True, exist_ok=True)
            shutil.copy2(REPO / f, tmp / f)
        subprocess.run(["patch", "-s", "-p1", "-d", str(tmp), "-i", str(PATCH)], check=True)
        for f in PATCHED:
            add("c", "patch", f, sha(REPO / f), str(PATCH.relative_to(REPO)), sha(tmp / f),
                "legacy tests request anchor_mode=\"evalue\" explicitly (MIGRATION.md section 1); needs ALLOW_LEGACY_TEST_PATCH=1")
        for f in PATCHED_D:
            (tmp / f).parent.mkdir(parents=True, exist_ok=True)
            shutil.copy2(REPO / f, tmp / f)
        subprocess.run(["patch", "-s", "-p1", "-d", str(tmp), "-i", str(PATCH_D)], check=True)
        for f in PATCHED_D:
            add("d", "patch", f, sha(REPO / f), str(PATCH_D.relative_to(REPO)), sha(tmp / f),
                "legacy-equivalence test runs the superseded production caller (OLD = superseded copy; MIGRATION.md "
                "section 1 'point NEXT/OLD to the new directory'); needs ALLOW_E2E_RETARGET=1")
    finally:
        shutil.rmtree(tmp, ignore_errors=True)
    with open(a.out, "w") as fh:
        fh.write("\t".join(COLS) + "\n")
        for r in rows:
            fh.write("\t".join(str(r[c]) for c in COLS) + "\n")
    print(f"wrote {a.out}: {len(rows)} rows")
    return 0


if __name__ == "__main__":
    sys.exit(main())
