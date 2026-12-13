#!/usr/bin/env python3
"""Smoke test of the integration (module 11) from the frozen input bundle (S3-26, reduced form). Run via
tests/smoke/run_smoke.sh or `make smoke`; documentation: docs/REPRODUCE.md ("Smoke test of the integration").

Stages (each prints PASS/FAIL; the first FAIL stops the run, exit 1):
  1 bundle    locate the archive (ADHESOME_SMOKE_BUNDLE, else the default location in tests/smoke/BUNDLE.tsv,
              relative to the repository) and compare its sha256 with BUNDLE.tsv; missing -> exit 2 (NOT RUN) with
              instructions. A directory holding an already extracted bundle is accepted too.
  2 manifest  materialise a run root in a NEW temporary directory: a copy of this clone's workflow/ (code) plus the
              extracted bundle (all inputs, at their repository-relative paths); every bundle file must match
              tests/smoke/MANIFEST.sha256. Code that differs from tests/smoke/CODE.sha256 is listed (WARN, not fatal).
  3 run       `bash workflow/11_integration/run_all.sh --outdir <empty temp dir> --skip-mapping` in the run root
              (env without any ADHESOME_* override: every input comes from the verified bundle, never from the
              live results/ or data/ of the clone); exit status and last step must equal expected/outcome.tsv.
  4 values    every key VALUE of key_numbers.tsv equals tests/smoke/expected/key_numbers.tsv (missing / extra /
              changed keys listed).
  5 outputs   sha256 of the outputs in tests/smoke/expected/outputs.sha256 (family counts, adhesome classes, master
              table, figure/table plan, numbers-lint reports, synthesis).
The repository is never written; the temporary directory is removed (kept with --keep). Exit 0 = PASS.
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import os
import re
import shutil
import subprocess
import sys
import tarfile
import tempfile
import time
from pathlib import Path

sys.dont_write_bytecode = True
REPO = Path(__file__).resolve().parents[2]
SMOKE = Path(os.environ.get("ADHESOME_SMOKE_DIR") or (REPO / "tests" / "smoke"))
RUN_CMD = ["bash", "workflow/11_integration/run_all.sh", "--outdir", "{out}", "--skip-mapping"]


def sha256(p: Path) -> str:
    h = hashlib.sha256()
    with open(p, "rb") as fh:
        for blk in iter(lambda: fh.read(1 << 20), b""):
            h.update(blk)
    return h.hexdigest()


def read_kv(path: Path) -> dict:
    out = {}
    if path.is_file():
        for row in csv.reader(open(path, newline=""), delimiter="\t"):
            if len(row) >= 2 and row[0] != "key" and not row[0].startswith("#"):
                out[row[0]] = row[1]
    return out


def read_sums(path: Path) -> dict:
    out = {}
    if path.is_file():
        for line in path.read_text().splitlines():
            m = re.match(r"^([0-9a-f]{64}) [ *](.+)$", line)
            if m:
                out[m.group(2)] = m.group(1)
    return out


def key_values(path: Path) -> dict:
    return {r["name"]: r["value"] for r in csv.DictReader(open(path, newline=""), delimiter="\t")}


def steps_of(text: str) -> list[str]:
    return [(m.group(1) + m.group(2)).strip() for m in (re.match(r"^== (\S+)(.*)$", ln) for ln in text.splitlines()) if m]


class Report:
    def __init__(self):
        self.rows, self.t0 = [], time.time()

    def stage(self, name: str, ok: bool, detail: str):
        self.rows.append((name, "PASS" if ok else "FAIL", detail))
        print(f"[smoke] {name:<9} {'PASS' if ok else 'FAIL'}  {detail}", flush=True)
        return ok

    def summary(self, verdict: str) -> None:
        print("\n== smoke test summary (module 11 from the frozen bundle)")
        for name, st, detail in self.rows:
            print(f"   {st}  {name:<9} {detail}")
        print(f"== {verdict}  (wall time {time.time() - self.t0:.0f} s)", flush=True)


def safe_extract(tar: tarfile.TarFile, dest: Path) -> None:
    for m in tar.getmembers():
        n = m.name
        if n.startswith("/") or ".." in Path(n).parts or not (m.isfile() or m.isdir()):
            raise SystemExit(f"unsafe or unexpected member in the bundle: {n!r}")
    try:
        tar.extractall(dest, filter="data")       # Python >= 3.11.4
    except TypeError:
        tar.extractall(dest)                      # members checked above


def code_only(d, names):
    """copytree filter for the clone's workflow/: no byte-code, no documents (README*.md, docs/*.md ...: module 11
    scans them as inputs, so they come from the bundle; same rule as build_smoke_bundle.is_doc); templates are code."""
    return {n for n in names if n == "__pycache__" or n.endswith((".pyc", ".pyo"))
            or (n.endswith(".md") and "template" not in n and os.path.isfile(os.path.join(d, n)))}


def link_or_copy(src: Path, dst: Path) -> None:
    for dp, dns, fns in os.walk(src):
        rel = Path(dp).relative_to(src)
        (dst / rel).mkdir(parents=True, exist_ok=True)
        for f in fns:
            s, d = Path(dp) / f, dst / rel / f
            try:
                os.link(s, d)
            except OSError:
                shutil.copy2(s, d)


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--bundle", default=os.environ.get("ADHESOME_SMOKE_BUNDLE", ""), help="archive or extracted dir")
    ap.add_argument("--keep", action="store_true", help="keep the temporary run root")
    ap.add_argument("--tmp", default=os.environ.get("ADHESOME_SMOKE_TMP") or None, help="parent of the temp dir")
    a = ap.parse_args(argv)
    rep = Report()
    info = read_kv(SMOKE / "BUNDLE.tsv")
    man = read_sums(SMOKE / "MANIFEST.sha256")
    code = read_sums(SMOKE / "CODE.sha256")
    exp_out = read_sums(SMOKE / "expected" / "outputs.sha256")
    outcome = read_kv(SMOKE / "expected" / "outcome.tsv")
    if not (info and man and outcome and (SMOKE / "expected" / "key_numbers.tsv").is_file()):
        print(f"[smoke] tests/smoke is incomplete ({SMOKE}); re-cut with `make smoke-bundle`", file=sys.stderr)
        return 2

    # ---- 1 bundle
    bundle = Path(a.bundle) if a.bundle else REPO / info.get("default_location", "")
    if not bundle.exists():
        print(f"[smoke] NOT RUN: bundle not found: {bundle}\n"
              f"        The bundle ({info.get('archive')}, {int(info.get('archive_bytes', 0)) / 1e6:.0f} MB, sha256 "
              f"{info.get('archive_sha256', '')[:16]}...) is a deposit item (docs/DEPOSIT_PLAN.md; "
              f"record: TODO(owner)). Put it at {info.get('default_location')} or set ADHESOME_SMOKE_BUNDLE=<path>.\n"
              f"        On the study machine: `make smoke-local` packs it from the working tree (only while the inputs"
              f" still equal tests/smoke/MANIFEST.sha256) and runs the smoke test.", file=sys.stderr)
        return 2
    if bundle.is_file():
        got = sha256(bundle)
        ok = got == info.get("archive_sha256") or os.environ.get("ADHESOME_SMOKE_ACCEPT_REPACK") == "1"
        if not rep.stage("bundle", ok, f"{bundle.name}: {bundle.stat().st_size / 1e6:.1f} MB, sha256 "
                         f"{'= BUNDLE.tsv' if got == info.get('archive_sha256') else got[:16] + '... != BUNDLE.tsv' + (' (re-pack accepted; files checked next)' if ok else '')}"):
            rep.summary("FAIL")
            return 1
    else:
        rep.stage("bundle", True, f"extracted bundle directory {bundle.name}/ (files checked next)")

    tmp = Path(tempfile.mkdtemp(prefix="adhesome_smoke_", dir=a.tmp))
    root, out = tmp / "root", tmp / "out"
    verdict = "FAIL"
    try:
        # ---- 2 manifest
        root.mkdir()
        shutil.copytree(REPO / "workflow", root / "workflow", symlinks=True, ignore=code_only)
        if bundle.is_file():
            with tarfile.open(bundle, "r:*") as tar:
                safe_extract(tar, root)
        else:
            link_or_copy(bundle, root)
        bad = []
        for rel, h in sorted(man.items()):
            p = root / rel
            if not p.is_file():
                bad.append(f"MISSING {rel}")
            elif sha256(p) != h:
                bad.append(f"CHANGED {rel}")
        drift = [rel for rel, h in sorted(code.items()) if not (root / rel).is_file() or sha256(root / rel) != h]
        if not rep.stage("manifest", not bad, f"{len(man) - len(bad)}/{len(man)} bundle files match MANIFEST.sha256"
                         + (f"; first: {bad[0]}" if bad else "")):
            for b in bad[:20]:
                print("          " + b)
            rep.summary("FAIL")
            return 1
        if drift:
            print(f"[smoke] WARN      {len(drift)} code file(s) differ from the cut (tests/smoke/CODE.sha256); values are "
                  f"compared anyway: {', '.join(drift[:8])}{' ...' if len(drift) > 8 else ''}")

        # ---- 3 run
        env = {k: v for k, v in os.environ.items() if not k.startswith("ADHESOME_") and k != "PYTHONPATH"}
        env.update(CUDA_VISIBLE_DEVICES="", PYTHONDONTWRITEBYTECODE="1", PYTHONHASHSEED="0")
        cmd = [c.replace("{out}", str(out)) for c in RUN_CMD]
        t1 = time.time()
        p = subprocess.run(cmd, cwd=root, env=env, capture_output=True, text=True)
        text = p.stdout + p.stderr
        (tmp / "run.log").write_text(text)
        steps = steps_of(text)
        last = steps[-1] if steps else ""
        same = str(p.returncode) == outcome.get("run_all_exit") and last == outcome.get("last_step")
        note = "" if p.returncode == 0 else f" (expected state of the bundle cut: {outcome.get('note', 'see BUNDLE.tsv')})"
        if not rep.stage("run", same, f"run_all.sh exit {p.returncode}, {len(steps)} steps, last `{last}`, "
                         f"{time.time() - t1:.0f} s" + (note if same else f"; expected exit {outcome.get('run_all_exit')},"
                                                       f" last `{outcome.get('last_step')}`")):
            print("\n".join(text.splitlines()[-25:]))
            rep.summary("FAIL")
            return 1

        # ---- 4 values
        exp = key_values(SMOKE / "expected" / "key_numbers.tsv")
        kn = out / "key_numbers.tsv"
        got = key_values(kn) if kn.is_file() else {}
        missing = sorted(set(exp) - set(got))
        extra = sorted(set(got) - set(exp))
        changed = sorted(k for k in set(exp) & set(got) if exp[k] != got[k])
        ok = not (missing or extra or changed)
        rep.stage("values", ok, f"{len(exp) - len(missing) - len(changed)}/{len(exp)} key values equal"
                  + ("" if ok else f"; {len(changed)} changed, {len(missing)} missing, {len(extra)} extra"))
        for k in changed[:30]:
            print(f"          CHANGED {k}: expected {exp[k]!r}, got {got[k]!r}")
        for k in missing[:10]:
            print(f"          MISSING {k}")
        for k in extra[:10]:
            print(f"          EXTRA   {k} = {got[k]!r}")

        # ---- 5 outputs
        diff = [n for n, h in sorted(exp_out.items()) if not (out / n).is_file() or sha256(out / n) != h]
        ok5 = rep.stage("outputs", not diff, f"{len(exp_out) - len(diff)}/{len(exp_out)} listed outputs byte-identical"
                        + (f"; differ: {', '.join(diff)}" if diff else ""))
        verdict = "PASS" if ok and ok5 else "FAIL"
        rep.summary(verdict)
        return 0 if verdict == "PASS" else 1
    finally:
        if a.keep or os.environ.get("ADHESOME_SMOKE_KEEP") == "1":
            print(f"[smoke] kept: {tmp}")
        else:
            shutil.rmtree(tmp, ignore_errors=True)


if __name__ == "__main__":
    sys.exit(main())
