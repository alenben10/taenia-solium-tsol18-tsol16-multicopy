#!/usr/bin/env python3
"""Implementation of workflow/run_all.sh (the single entry point of the v2 workflow; review point R3-02).

Reads the stage table (default workflow/stages.tsv: one row per stage in execution order, declared inputs,
outputs, environment, dependencies). Modes (exactly one; default --dry-run):
  --list         table of the stages
  --dry-run      per selected stage: env, command, declared inputs present/missing, outputs already present,
                 required path keys/tools as resolved by workflow/lib/adhesome_paths.py, guards. Runs nothing.
  --check-tools  every tool_* key and conda env: resolved path, version
  --execute      run the selected stages' commands in order inside the stage's conda env (first env listed),
                 stop at the first failure. Refuses: stages without a single command; GPU stages without --gpu;
                 stages 03_*/07_* while the production driver lock is held; stages with an unset required path key.
Selection: --stage ID (repeatable), --from ID, --to ID, --pass 1|2 (default: all).
Two-pass order (S3-03): column `pass` (1, 2, 1+2) and `feedback_inputs` (inputs written by a LATER stage: stage-11
outputs read by pass-2 steps, and step-level back edges); --list and --dry-run print the pass sequence. The cheap
regeneration of every table after a membership freeze is workflow/regenerate_all.sh (workflow/REGENERATE.md).
"""
from __future__ import annotations

import argparse
import csv
import glob
import os
import shlex
import subprocess
import sys
from pathlib import Path

LIB = Path(__file__).resolve().parent
sys.path.insert(0, str(LIB))
import adhesome_paths as ap  # noqa: E402
from driver_guard import lock_status  # noqa: E402

REPO = ap.repo_root(LIB)
GUARDED_PREFIXES = ("03_", "07_")
NO_COMMAND_STATUS = ("no single command",)


def read_stages(path: Path) -> list[dict]:
    with open(path, newline="") as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))
    need = {"stage_id", "command", "conda_env", "needs_gpu", "inputs", "outputs", "status"}
    missing = need - set(rows[0].keys() if rows else need)
    if missing:
        raise SystemExit(f"{path}: missing columns {sorted(missing)}")
    return rows


def split_list(s: str | None) -> list[str]:
    return [x.strip() for x in (s or "").split(";") if x.strip() and x.strip() != "-"]


def passes(r: dict) -> set[str]:
    """{'1'}, {'2'}, {'1', '2'} or set() ('-' / missing column: a stage outside the two-pass sequence)"""
    return {x for x in (r.get("pass") or "").split("+") if x in ("1", "2")}


def two_pass_lines(rows) -> list[str]:
    p1 = [r["stage_id"] for r in rows if "1" in passes(r)]
    p2 = [r["stage_id"] for r in rows if "2" in passes(r)]
    if not p1 and not p2:
        return []
    out = [f"# pass 1 (row order; feedback inputs taken from the previous state or skipped): {' -> '.join(p1) or '-'}",
           f"# pass 2 (after the first 11_integration; re-runs the steps that read stage-11 outputs, then 11 again): "
           f"{' -> '.join(p2) or '-'}",
           "# verify: a third pass must change nothing (workflow/regenerate_all.sh --pass verify; workflow/REGENERATE.md)"]
    fb = [(r["stage_id"], x) for r in rows for x in split_list(r.get("feedback_inputs"))]
    if fb:
        out.append(f"# feedback inputs (column feedback_inputs): {len(fb)} in {len({s for s, _ in fb})} stages; "
                   f"details: --dry-run, manifests/stage_graph_edges.tsv")
    return out


def select(rows, stages, frm, to):
    ids = [r["stage_id"] for r in rows]
    for s in (stages or []) + [x for x in (frm, to) if x]:
        if s not in ids:
            raise SystemExit(f"unknown stage {s!r}; known: {' '.join(ids)}")
    if stages:
        return [r for r in rows if r["stage_id"] in stages]
    i0 = ids.index(frm) if frm else 0
    i1 = ids.index(to) if to else len(ids) - 1
    return rows[i0:i1 + 1]


def resolve(p: str, root: Path) -> list[str]:
    full = p if os.path.isabs(p) else str(root / p)
    if any(ch in full for ch in "*?["):
        return sorted(glob.glob(full))
    return [full] if os.path.exists(full) else []


def conda_base(P: ap.Paths) -> str | None:
    v, _ = P.lookup("conda_base")
    if v:
        return v
    exe = os.environ.get("CONDA_EXE")
    if exe:
        return str(Path(exe).resolve().parent.parent)
    try:
        return subprocess.run(["conda", "info", "--base"], capture_output=True, text=True, timeout=60).stdout.strip() or None
    except (OSError, subprocess.TimeoutExpired):
        return None


def env_present(P: ap.Paths, base: str | None, logical: str) -> str:
    if logical in ("", "-"):
        return "n/a"
    name = P.env_name(logical)
    if base and os.path.isdir(os.path.join(base, "envs", name)):
        return "yes"
    return "NO" if base else "unknown (conda not found)"


def stage_lookup(P: ap.Paths, base: str | None, envs: list[str], key: str):
    """Resolve a path key; an unset tool_* key is also looked up in the bin/ of the stage's conda envs
    (what a PATH lookup gives after `conda activate <env>`)."""
    v, src = P.lookup(key)
    if v is None and key in ap.TOOL_EXE and base:
        for e in envs:
            cand = os.path.join(base, "envs", P.env_name(e), "bin", ap.TOOL_EXE[key])
            if os.access(cand, os.X_OK):
                return cand, f"PATH of env {e}"
    return v, src


def driver_guard(P: ap.Paths, probe: bool) -> tuple[bool, str]:
    lock = P.get("driver_lock")
    pid = P.get("driver_pid")
    return lock_status(lock, pid, probe=probe)


def cmd_list(rows):
    w = [max(len(r["stage_id"]) for r in rows), 22, 6, 4, 18]
    print(f"{'stage':<{w[0]}}  {'pass':<4}  {'env':<{w[1]}}  {'gpu':<{w[2]}}  {'net':<{w[3]}}  {'status':<{w[4]}}  depends_on")
    for r in rows:
        print(f"{r['stage_id']:<{w[0]}}  {r.get('pass') or '-':<4}  {r['conda_env']:<{w[1]}}  {r['needs_gpu']:<{w[2]}}  "
              f"{r.get('needs_network', ''):<{w[3]}}  {r['status'][:w[4]]:<{w[4]}}  {r.get('depends_on', '')}")
    print(f"# {len(rows)} stages (workflow/stages.tsv; details: --dry-run)")
    for ln in two_pass_lines(rows):
        print(ln)
    return 0


def cmd_dry_run(rows, P: ap.Paths, root: Path):
    base = conda_base(P)
    n_missing_inputs, no_cmd = [], []
    for r in rows:
        sid = r["stage_id"]
        print(f"== {sid} [{r['status']}] {r.get('purpose', '')}")
        envs = split_list(r["conda_env"])
        print(f"   env: {r['conda_env'] or '-'}  (present: "
              f"{', '.join(f'{e}={env_present(P, base, e)}' for e in envs) or 'n/a'})   "
              f"gpu: {r['needs_gpu']}   network: {r.get('needs_network', '')}")
        print(f"   command: {r['command']}")
        if r["status"] in NO_COMMAND_STATUS:
            no_cmd.append(sid)
            print("   NOTE: no single command; --execute refuses this stage")
        print(f"   depends on: {r.get('depends_on') or '-'}")
        if "pass" in r:
            print(f"   pass: {r.get('pass') or '-'}")
            for x in split_list(r.get("feedback_inputs")):
                print(f"   feedback input: {x}")
        ins = split_list(r["inputs"])
        miss = [p for p in ins if not resolve(p, root)]
        print(f"   inputs: {len(ins) - len(miss)}/{len(ins)} present")
        for p in miss:
            print(f"     MISSING input: {p}")
        if miss:
            n_missing_inputs.append(sid)
        outs = split_list(r["outputs"])
        have = [p for p in outs if resolve(p, root)]
        print(f"   outputs already present: {len(have)}/{len(outs)}" + (f"  (absent: {', '.join(p for p in outs if p not in have)})" if len(have) < len(outs) else ""))
        for k in split_list(r.get("path_keys")):
            v, src = stage_lookup(P, base, envs, k)
            flag = ""
            if v is None:
                flag = "  <-- UNSET: --execute refuses"
            elif k == "tool_mmseqs" and src == "PATH" and r["needs_gpu"] == "y":
                flag = "  <-- WARNING: from PATH (may be the CPU build); set ADHESOME_TOOL_MMSEQS to the GPU build"
            elif not k.startswith(("env_",)) and not os.path.exists(str(v)):
                flag = "  <-- path does not exist"
            print(f"   path key {k} = {v if v is not None else '(unset)'} [{src}]{flag}")
        if sid.startswith(GUARDED_PREFIXES):
            held, why = driver_guard(P, probe=False)
            print(f"   driver lock: {'HELD (' + why + ') -> --execute refuses' if held else 'free'}")
        if r.get("wall_time"):
            print(f"   wall time: {r['wall_time']}" + (f"  [{r['hardware']}]" if r.get("hardware") not in (None, "", "-") else ""))
    print(f"# dry run: {len(rows)} stage(s); with missing inputs: {len(n_missing_inputs)} "
          f"({' '.join(n_missing_inputs) or '-'}); without a single command: {len(no_cmd)} ({' '.join(no_cmd) or '-'}). "
          f"Nothing was executed.")
    for ln in two_pass_lines(rows):
        print(ln)
    return 0


def cmd_check_tools(P: ap.Paths):
    base = conda_base(P)
    print(f"conda base: {base or '(not found)'}")
    print("key\tsource\tvalue\tversion")
    for k in ap.TOOL_EXE:
        v, src = P.lookup(k)
        print(f"{k}\t{src}\t{v or ''}\t{ap.tool_version(v) if v and os.path.exists(v) else ''}")
    for k in P.keys():
        if k.startswith("env_"):
            logical = k[4:].replace("_", "-")
            print(f"{k}\tconfig\t{P.env_name(logical)}\tpresent={env_present(P, base, logical)}")
    return 0


def cmd_execute(rows, P: ap.Paths, root: Path, gpu: bool):
    # all refusals are checked for every selected stage BEFORE anything runs
    problems = []
    base = conda_base(P)
    for r in rows:
        sid = r["stage_id"]
        if r["status"] in NO_COMMAND_STATUS or not r["command"].strip() or r["command"].lstrip().startswith("("):
            problems.append(f"{sid}: no single command (status '{r['status']}'); run it as documented in its README")
        if r["needs_gpu"] == "y" and not gpu:
            problems.append(f"{sid}: needs a GPU; pass --gpu to allow it")
        if sid.startswith(GUARDED_PREFIXES):
            held, why = driver_guard(P, probe=True)
            if held:
                problems.append(f"{sid}: production driver lock is held ({why})")
        for k in split_list(r.get("path_keys")):
            if stage_lookup(P, base, split_list(r["conda_env"]), k)[0] is None:
                problems.append(f"{sid}: path key {k!r} is unset (export {ap.env_var(k)}=... or config/paths.local.yml)")
    if problems:
        for p in problems:
            print(f"refusing: {p}", file=sys.stderr)
        return 5
    paths_sh = REPO / "workflow" / "lib" / "paths.sh"
    for r in rows:
        sid = r["stage_id"]
        envs = split_list(r["conda_env"])
        act = f"adhesome_activate {shlex.quote(envs[0])} && " if envs else ""
        script = f"set -eo pipefail; source {shlex.quote(str(paths_sh))} && {act}cd {shlex.quote(str(root))} && {r['command']}"
        print(f"== executing {sid}: {r['command']}", file=sys.stderr, flush=True)
        rc = subprocess.run(["bash", "-c", script]).returncode
        if rc != 0:
            print(f"stage {sid} failed (rc={rc}); stopping (later stages not run)", file=sys.stderr)
            return rc
        print(f"== {sid} done", file=sys.stderr, flush=True)
    return 0


def main(argv=None) -> int:
    a = argparse.ArgumentParser(prog="workflow/run_all.sh", description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    m = a.add_mutually_exclusive_group()
    m.add_argument("--list", action="store_true")
    m.add_argument("--dry-run", action="store_true")
    m.add_argument("--check-tools", action="store_true")
    m.add_argument("--execute", action="store_true")
    a.add_argument("--stage", action="append", default=None, metavar="ID")
    a.add_argument("--from", dest="frm", default=None, metavar="ID")
    a.add_argument("--to", default=None, metavar="ID")
    a.add_argument("--pass", dest="pass_", choices=("1", "2"), default=None,
                   help="only the stages of this pass (column `pass`; '1+2' is in both)")
    a.add_argument("--gpu", action="store_true", help="allow stages that need a GPU (with --execute)")
    a.add_argument("--stages", type=Path, default=REPO / "workflow" / "stages.tsv",
                   help="stage table (default workflow/stages.tsv; tests use a toy table)")
    a.add_argument("--root", type=Path, default=REPO, help="directory the stage commands run in (default: repo root)")
    args = a.parse_args(argv)
    rows = select(read_stages(args.stages), args.stage, args.frm, args.to)
    if args.pass_:
        rows = [r for r in rows if args.pass_ in passes(r)]
    P = ap.Paths(REPO)
    if args.list:
        return cmd_list(rows)
    if args.check_tools:
        return cmd_check_tools(P)
    if args.execute:
        return cmd_execute(rows, P, args.root.resolve(), args.gpu)
    return cmd_dry_run(rows, P, args.root.resolve())


if __name__ == "__main__":
    sys.exit(main())
