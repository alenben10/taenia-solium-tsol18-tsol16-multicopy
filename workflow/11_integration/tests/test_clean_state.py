"""Module 11 from a CLEAN state (review points S3-01 / S3-02; opt-in, takes minutes).

Runs `bash workflow/11_integration/run_all.sh --outdir <empty tmp dir> --skip-mapping` on the current inputs (output-root
override: nothing is written into the repository; the gene-model sub-module is not run, its outputs are read in place;
the declared tool caches are seeded, sha256-checked) and requires exit 0. Then every produced file must be
byte-identical to the committed-candidate outputs of the repository:
    <tmp>/                          vs results/integrated/          (except gene_models/, which is an input here)
    <tmp>/_outside/<path>           vs <path>  (manifests/integration_outputs.tsv, integration_versions.tsv, the three
                                                reviews/round1/response_* files, the validated crosswalk)
and every output file of the repository tree must have been produced (except gene_models/, the tool caches
work/crosswalk/ and work/assembly_map/, and logs). Exempt fields: EXEMPT (empty: the module writes no timestamp, host
or absolute path into any output; keep it that way).
With ADHESOME_CLEAN_TEST_REMAP=1 the minimap2 placements are recomputed instead of seeded (needs MINIMAP2_BIN or
tool_minimap2 of config/paths.yml).

Run: ADHESOME_RUN_SLOW=1 python -B -m pytest -q -p no:cacheprovider workflow/11_integration/tests/test_clean_state.py
     (or `make integration-clean`), from the repository root, with env adhesome active.
"""
import os
import subprocess
import sys
from pathlib import Path

import pytest

sys.dont_write_bytecode = True
D = Path(__file__).resolve().parents[1]
REPO = D.parents[1]
sys.path.insert(0, str(D))
import outroot  # noqa: E402

EXEMPT = {}     # {logical path: (reason, function(ref_bytes, new_bytes) -> bool)}; none needed at present
NOT_PRODUCED_IN_OVERRIDE = ("gene_models/", "work/crosswalk/", "work/assembly_map/")

pytestmark = [
    pytest.mark.slow,
    pytest.mark.skipif(os.environ.get("ADHESOME_RUN_SLOW") != "1", reason="slow test: set ADHESOME_RUN_SLOW=1"),
    pytest.mark.skipif(bool(os.environ.get(outroot.ENV_OUT)), reason="inside an override run (no recursion)"),
]


def _files(root):
    return {p.relative_to(root).as_posix() for p in root.rglob("*") if p.is_file()}


def test_module11_from_empty_output_dir_matches_repository(tmp_path):
    out = tmp_path / "integrated_clean"
    env = {k: v for k, v in os.environ.items() if k not in (outroot.ENV_OUT, "ADHESOME_LINT_STRICT")}
    env.update(PYTHONDONTWRITEBYTECODE="1", CUDA_VISIBLE_DEVICES="")
    args = ["bash", str(D / "run_all.sh"), "--outdir", str(out)]
    if os.environ.get("ADHESOME_CLEAN_TEST_REMAP") != "1":
        args.append("--skip-mapping")
    p = subprocess.run(args, cwd=REPO, env=env, capture_output=True, text=True)
    log = tmp_path / "run_all.log"
    log.write_text(p.stdout + p.stderr)
    assert p.returncode == 0, f"run_all.sh --outdir exited {p.returncode}; log {log}:\n{p.stderr[-3000:]}"

    new = {f for f in _files(out) if not f.endswith(".log") and not f.startswith(("work/crosswalk/", "work/assembly_map/"))}
    diffs, missing = [], []
    for f in sorted(new):
        logical = f[len(outroot.OUTSIDE) + 1:] if f.startswith(outroot.OUTSIDE + "/") else f"results/integrated/{f}"
        ref = REPO / logical
        a, b = (ref.read_bytes() if ref.exists() else None), (out / f).read_bytes()
        if a == b:
            continue
        if logical in EXEMPT and a is not None and EXEMPT[logical][1](a, b):
            continue
        diffs.append(logical + ("" if a is not None else "  (not in the repository)"))
    ref_tree = REPO / "results/integrated"
    for f in sorted(_files(ref_tree)):
        if f.startswith(NOT_PRODUCED_IN_OVERRIDE) or f.endswith((".log", ".tmp")) or "__pycache__" in f:
            continue
        if f not in new:
            missing.append(f"results/integrated/{f}")
    for rel in outroot.OUTSIDE_OUTPUTS:
        if f"{outroot.OUTSIDE}/{rel}" not in new:
            missing.append(rel)
    assert diffs == [] and missing == [], (f"differing: {diffs}\nin the repository but not produced: {missing}\n"
                                          f"(log: {log})")
