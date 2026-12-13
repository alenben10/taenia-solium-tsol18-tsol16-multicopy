"""Build orchestrator behind build_all.sh (run it through build_all.sh or the Makefile, not directly).

    build_all.sh [--draft] [--only Fig2,FigS5,Table1] [--no-validate] [--kind all|figures|tables]

1. derived tables: every inputs.tsv row whose producer starts with derive/ is (re)computed, in dependency order,
   when its file is missing or older than its sources (note: from=<name,...>) or its script;
2. every script of figures.tsv and tables.tsv runs in its own process (exit 0 rendered, 3 PENDING, 4 STALE, else
   ERROR); one failing product never stops the others; a product that is not rendered has its old export files
   moved to figures/superseded/<build id>/;
3. python -m figstyle.validate on every output directory that received figures;
4. build_legends.py and check_numbers.py;
5. figures/BUILD_STATUS.tsv (strict runs) or figures/BUILD_STATUS_draft.tsv (--draft runs) and a summary table.
   Each file carries the other mode's last status beside its own (BUILD_STATUS.tsv: draft_status, draft_rendered,
   draft_outdir, draft_reason, draft_time; BUILD_STATUS_draft.tsv: strict_status, strict_reason, strict_time), so the
   honest strict status and the draft render are read from one row. Planned products (figures/plan/figure_plan.tsv,
   tables_plan.tsv) without a manifest row are listed as NOT SCRIPTED.
Exit 0 only if nothing is ERROR and no FINAL figure fails validation or carries a stale key number.
"""
from __future__ import annotations

import argparse
import json
import os
import re
import shlex
import subprocess
import sys
import time
from datetime import datetime
from pathlib import Path

_HERE = Path(__file__).resolve().parent
if str(_HERE) not in sys.path:
    sys.path.insert(0, str(_HERE))
import figio  # noqa: E402

STATUS_COLUMNS = ["product_id", "kind", "status", "reason", "stale_or_missing_inputs", "validator", "outdir",
                  "script", "time", "freeze_id"]
CROSS_COLUMNS = {"strict": ["draft_status", "draft_rendered", "draft_outdir", "draft_reason", "draft_time"],
                 "draft": ["strict_status", "strict_reason", "strict_time"]}
STATUS_FILES = {"strict": "BUILD_STATUS.tsv", "draft": "BUILD_STATUS_draft.tsv"}
RENDERED = ("FINAL", "DRAFT")
KIND_ORDER = {"derived": 0, "figure": 1, "table": 2, "extra": 3}
EXTRAS = "extras.tsv"        # products outside Fig<n>/FigS<n>/Table<n> (e.g. GraphicalAbstract), each in its own directory
TIMEOUT = int(os.environ.get("FIG_TIMEOUT", "1800"))


def log(msg: str) -> None:
    print(msg, flush=True)


def read_manifest(name: str, id_col: str) -> list[dict]:
    p = figio.figdir() / name
    if not p.exists():
        log(f"WARNING {figio.rel(p)} not found")
        return []
    rows, header = [], None
    for ln in p.read_text(encoding="utf-8").splitlines():
        if not ln.strip() or ln.startswith("#"):
            continue
        f = ln.split("\t")
        if header is None:
            header = [c.strip() for c in f]
            continue
        r = dict(zip(header, [x.strip() for x in f] + [""] * (len(header) - len(f))))
        if r.get(id_col):
            rows.append(r)
    ids = [r[id_col] for r in rows]
    dup = sorted({i for i in ids if ids.count(i) > 1})
    if dup:
        raise SystemExit(f"{figio.rel(p)}: duplicate ids {dup}")
    return rows


def child_env(draft: bool, build_id: str) -> dict:
    env = os.environ.copy()
    paths = [str(figio.figdir()), str(_HERE)]
    paths = list(dict.fromkeys(paths))
    if env.get("PYTHONPATH"):
        paths.append(env["PYTHONPATH"])
    env.update(PYTHONPATH=os.pathsep.join(paths), FIG_BUILD_ID=build_id, FIG_DRAFT="1" if draft else "0",
               PYTHONDONTWRITEBYTECODE="1", OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1", MKL_NUM_THREADS="1",
               NUMEXPR_NUM_THREADS="1", MPLBACKEND="Agg", CUDA_VISIBLE_DEVICES="")
    if str(figio.REPO) != str(_HERE.parents[1]):
        env["FIG_REPO"] = str(figio.REPO)
    return env


def run(cmd: list[str], env: dict, logfile: Path, cwd: Path) -> tuple[int, str, str, float]:
    logfile.parent.mkdir(parents=True, exist_ok=True)
    t0 = time.time()
    try:
        r = subprocess.run(cmd, cwd=cwd, env=env, capture_output=True, text=True, timeout=TIMEOUT)
        rc, out, err = r.returncode, r.stdout, r.stderr
    except subprocess.TimeoutExpired as e:
        rc = -999
        out = e.stdout.decode() if isinstance(e.stdout, bytes) else (e.stdout or "")
        err = (e.stderr.decode() if isinstance(e.stderr, bytes) else (e.stderr or "")) + f"\nTIMEOUT after {TIMEOUT} s"
    except OSError as e:
        rc, out, err = -998, "", f"cannot run {cmd}: {e}"
    dt = time.time() - t0
    logfile.write_text(f"$ {' '.join(shlex.quote(c) for c in cmd)}\n# cwd {cwd}\n# exit {rc} after {dt:.1f} s\n"
                       f"--- stdout\n{out}\n--- stderr\n{err}\n", encoding="utf-8")
    return rc, out, err, dt


def last_line(*texts: str) -> str:
    for t in texts:
        lines = [ln.strip() for ln in (t or "").splitlines() if ln.strip()]
        if lines:
            return lines[-1][:300]
    return ""


def _set(s: str) -> list[str]:
    return [x.strip() for x in (s or "").split(",") if x.strip()]


# --------------------------------------------------------------------------------------------------- derived tables
def derive_step(env, only: set | None, products: list[dict], logs: Path) -> list[dict]:
    reg = figio.registry()
    derived = {n: r for n, r in reg.items() if figio.is_derived(r)}
    if not derived:
        return []
    if only is not None:
        wanted = set()
        man_inputs = {p["id"]: set(_set(p.get("inputs", ""))) for p in products}
        for n, r in derived.items():
            if set(_set(r["used_by"])) & only or any(n in man_inputs.get(i, set()) for i in only):
                wanted.add(n)
        stack = list(wanted)
        while stack:
            for s in figio.derived_sources(derived[stack.pop()]):
                if s in derived and s not in wanted:
                    wanted.add(s)
                    stack.append(s)
        derived = {n: r for n, r in derived.items() if n in wanted}
    # topological order over derived-on-derived dependencies
    order, state = [], {}

    def visit(n, trail=()):
        if state.get(n) == 2:
            return
        if state.get(n) == 1:
            raise SystemExit(f"derived-table cycle: {' -> '.join(trail + (n,))}")
        state[n] = 1
        for s in figio.derived_sources(derived[n]):
            if s in derived:
                visit(s, trail + (n,))
        state[n] = 2
        order.append(n)
    for n in derived:
        visit(n)
    results, rerun_scripts, regenerated = [], {}, set()
    for n in order:
        r = derived[n]
        script = figio.producer_script(r)
        args = shlex.split(r["producer"])[1:]
        res = dict(product_id=n, kind="derived", script=figio.rel(script), outdir=str(Path(r["path"]).parent),
                   validator="n/a", stale_or_missing_inputs="", time=figio.now_iso())
        out = figio.REPO / r["path"] if r["path"] else None
        why = []
        pending = []
        newest_src = 0.0
        for s in figio.derived_sources(r):
            if s not in reg:
                pending.append(f"{s} (not registered)")
                continue
            try:
                files = figio._files(reg[s])
                newest_src = max([newest_src] + [f.stat().st_mtime for f in files])
            except figio.PendingInput as e:
                pending.append(f"{s} ({e.reason})")
            if s in regenerated:
                why.append(f"source {s} regenerated in this build")
        if not script.exists():
            results.append(res | dict(status="ERROR", reason=f"derive script {figio.rel(script)} not found"))
            continue
        if pending:
            results.append(res | dict(status="PENDING", reason="sources pending: " + "; ".join(pending),
                                      stale_or_missing_inputs=",".join(p.split(" ")[0] for p in pending)))
            continue
        if out is None:
            results.append(res | dict(status="ERROR", reason="derived row has no path"))
            continue
        if not out.exists():
            why.append("output missing")
        else:
            mt = out.stat().st_mtime
            if mt < newest_src:
                why.append("output older than a source")
            if mt < script.stat().st_mtime:
                why.append("output older than its script")
        if not why:
            results.append(res | dict(status="CURRENT", reason="up to date"))
            continue
        key = (str(script), tuple(args))
        if key in rerun_scripts:          # one script writing several registered tables runs once
            rc, out_txt, err_txt = rerun_scripts[key]
        else:
            log(f"[derive] {n}: {'; '.join(why)} -> {figio.rel(script)}")
            rc, out_txt, err_txt, _ = run([sys.executable, "-B", str(script), *args], env,
                                          logs / f"derive_{script.stem}.log", figio.REPO)
            rerun_scripts[key] = (rc, out_txt, err_txt)
        if rc == 0:
            if out.exists() and out.stat().st_mtime >= newest_src:
                regenerated.add(n)
                results.append(res | dict(status="UPDATED", reason="; ".join(why)))
            else:
                results.append(res | dict(status="ERROR", reason=f"{figio.rel(script)} exited 0 but did not write "
                                                                  f"{r['path']}"))
        elif rc == figio.EXIT_PENDING:
            results.append(res | dict(status="PENDING", reason=last_line(out_txt, err_txt)))
        elif rc == figio.EXIT_STALE:
            results.append(res | dict(status="STALE", reason=last_line(out_txt, err_txt)))
        else:
            results.append(res | dict(status="ERROR", reason=f"exit {rc}: {last_line(err_txt, out_txt)}"))
    return results


# --------------------------------------------------------------------------------------------------- products
def run_product(p: dict, env, logs: Path, n: int, total: int) -> dict:
    pid, kind = p["id"], p["kind"]
    script = figio.figdir() / p["script"] if p["script"] else None
    res = dict(product_id=pid, kind=kind, script=figio.rel(script) if script else "", validator="n/a" if kind ==
               "table" else "", outdir="", stale_or_missing_inputs="", time=figio.now_iso())
    if script is None or not script.exists():
        figio.supersede(pid)
        res.update(status="ERROR", reason=f"script {p['script'] or '(none)'} not found")
        log(f"[{n:>2}/{total}] {pid:<8} ERROR   {res['reason']}")
        return res
    status_file = figio.status_dir() / f"{pid}.json"
    t_start = time.time()
    rc, out, err, dt = run([sys.executable, "-B", str(script)], env, logs / f"{pid}.log", figio.figdir())
    rec = None
    if status_file.exists() and status_file.stat().st_mtime >= t_start - 1:
        try:
            rec = json.loads(status_file.read_text(encoding="utf-8"))
        except ValueError:
            rec = None
    if rec:
        res["outdir"] = rec.get("outdir", "")
        bad = [rec.get("pending_input"), rec.get("stale_input")]
        bad += [u["name"] for u in rec.get("inputs", []) if not u.get("fresh", True)]
        res["stale_or_missing_inputs"] = ",".join(dict.fromkeys(b for b in bad if b))
    if rc == 0:
        if rec is None:
            res.update(status="ERROR", reason="exit 0 but no status record written in this run (use "
                                              "figio.main_guard / figio.report)")
        elif rec.get("status") not in ("FINAL", "DRAFT"):
            res.update(status="ERROR", reason=f"exit 0 but status record says {rec.get('status')}")
        elif not rec.get("outputs"):
            res.update(status="ERROR", reason=f"no export files for {pid} in {rec.get('outdir')}")
        else:
            res.update(status=rec["status"], reason="; ".join(rec.get("reasons", [])))
    elif rc == figio.EXIT_PENDING:
        res.update(status="PENDING", reason=_tagged_line(out, "PENDING", pid) or last_line(out, err))
    elif rc == figio.EXIT_STALE:
        res.update(status="STALE", reason=_tagged_line(out, "STALE", pid) or last_line(out, err))
    else:
        res.update(status="ERROR", reason=f"exit {rc}: {last_line(err, out)} (log: {figio.rel(logs / (pid + '.log'))})")
    if res["status"] not in ("FINAL", "DRAFT"):
        figio.supersede(pid)              # idempotent: main_guard has normally done it already
        res["outdir"] = ""
    if res["status"] in ("PENDING", "STALE"):
        reported = [x for x in res["stale_or_missing_inputs"].split(",") if x]
        more = static_problems(pid, p["script"], reported)
        if more:
            res["stale_or_missing_inputs"] = ",".join(reported + more)
    log(f"[{n:>2}/{total}] {pid:<8} {res['status']:<7} {dt:6.1f} s  {res['reason'][:150]}")
    return res


def _tagged_line(out: str, tag: str, pid: str) -> str:
    for ln in (out or "").splitlines():
        if ln.startswith(f"{tag} {pid}:"):
            return ln[len(f"{tag} {pid}:"):].strip()
    return ""


# --------------------------------------------------------------------------------------------------- validation
def validate_step(results: list[dict], env, logs: Path) -> list[str]:
    msgs = []
    figs = [r for r in results if r["kind"] == "figure" and r["status"] in ("FINAL", "DRAFT")]
    for outdir in sorted({r["outdir"] for r in figs}):
        d = figio.REPO / outdir
        cmd = [sys.executable, "-B", "-m", "figstyle.validate", str(d), "--manifest", str(figio.figdir() / "figures.tsv"),
               "--profile", figio.profile()]
        rc, out, err, _ = run(cmd, env, logs / f"validate_{d.name}.log", figio.figdir())
        text = (out or "") + "\n" + (err or "")
        unavailable = "No module named" in text and "figstyle" in text
        msgs.append(f"validate {outdir}: exit {rc}" + (" (figstyle.validate not importable)" if unavailable else ""))
        for r in figs:
            if r["outdir"] != outdir:
                continue
            if unavailable:
                r["validator"] = "not run: figstyle.validate not importable"
                continue
            pat = re.compile(rf"(?<![A-Za-z0-9]){re.escape(r['product_id'])}(?![A-Za-z0-9])")
            lines = [ln.strip() for ln in text.splitlines() if pat.search(ln)]
            fails = [ln for ln in lines if re.search(r"\b(FAIL|FAILED|ERROR)\b", ln)]
            if fails:
                r["validator"] = f"FAIL: {fails[0][:200]}" + (f" (+{len(fails) - 1} more)" if len(fails) > 1 else "")
            elif lines or rc == 0:
                r["validator"] = "pass"
            else:
                r["validator"] = f"unknown: validator exit {rc}, no line for {r['product_id']}"
    return msgs + validate_extras(results, env, logs)


def validate_extras(results: list[dict], env, logs: Path) -> list[str]:
    """extras.tsv products: figstyle.validate on their own directory with extras.tsv as the manifest; the 'names'
    check (journal file names Fig<n>.<ext>) does not apply to them and is not counted"""
    msgs = []
    ex = [r for r in results if r["kind"] == "extra" and r["status"] in ("FINAL", "DRAFT")]
    for r in ex:
        d = figio.REPO / r["outdir"]
        cmd = [sys.executable, "-B", "-m", "figstyle.validate", str(d), "--manifest", str(figio.figdir() / EXTRAS),
               "--profile", figio.profile()]
        rc, out, err, _ = run(cmd, env, logs / f"validate_{r['product_id']}.log", figio.figdir())
        pat = re.compile(rf"^{re.escape(r['product_id'])}\t(\S+)\t(PASS|FAIL|SKIP)\t(.*)$")
        checks = [m.groups() for ln in (out or "").splitlines() if (m := pat.match(ln.strip()))]
        fails = [f"{c}: {det}" for c, st, det in checks if st == "FAIL" and c != "names"]
        if not checks:
            r["validator"] = f"unknown: validator exit {rc}, no line for {r['product_id']}"
        elif fails:
            r["validator"] = f"FAIL: {fails[0][:200]}" + (f" (+{len(fails) - 1} more)" if len(fails) > 1 else "")
        else:
            r["validator"] = f"pass ({len(checks) - 1} checks; names n/a for an extra product)"
        msgs.append(f"validate {r['outdir']} ({r['product_id']}): {r['validator']}")
    return msgs


def numbers_step(results: list[dict], env, logs: Path) -> tuple[int, list[str]]:
    rc, out, err, _ = run([sys.executable, "-B", str(_HERE / "check_numbers.py")], env, logs / "check_numbers.log",
                          figio.figdir())
    lines = [ln for ln in out.splitlines() if ln.startswith("STALE NUMBER")]
    byid = {r["product_id"]: r for r in results}
    for ln in lines:
        m = re.match(r"STALE NUMBER (\S+?)\.lint\.json", ln)
        if m:
            pid = Path(m.group(1)).name
            if pid in byid:
                r = byid[pid]
                tag = "stale key number(s)"
                if tag not in r["validator"]:
                    r["validator"] = (r["validator"] + "; " if r["validator"] and r["validator"] not in ("n/a",) else "") + tag
    if rc not in (0, 1):
        lines.append(f"check_numbers.py failed (exit {rc}): {last_line(err, out)}")
    return rc, lines


def legends_step(env, logs: Path) -> tuple[int, list[str]]:
    rc, out, err, _ = run([sys.executable, "-B", str(_HERE / "build_legends.py")], env, logs / "build_legends.log",
                          figio.figdir())
    lines = [ln for ln in out.splitlines() if ln.startswith("legends:")]
    if rc not in (0, 1):
        lines.append(f"build_legends.py failed (exit {rc}): {last_line(err, out)}")
    return rc, lines


# --------------------------------------------------------------------------------------------------- plan / static
def planned_ids() -> list[tuple[str, str]]:
    """(product id, kind) of every product of the binding map figures/FIGURE_SET_FINAL.tsv (figures, the graphical
    abstract, tables); the old plan files (figures/plan/figure_plan.tsv, tables_plan.tsv) only without the map"""
    out = []
    fsp = figio.REPO / "figures" / "FIGURE_SET_FINAL.tsv"
    if fsp.exists():
        lines = [ln for ln in fsp.read_text(encoding="utf-8").splitlines() if ln.strip() and not ln.startswith("#")]
        header = lines[0].split("\t") if lines else []
        if "new_id" in header and "kind" in header:
            j, k = header.index("new_id"), header.index("kind")
            for ln in lines[1:]:
                f = ln.split("\t")
                if len(f) > max(j, k) and f[j].strip():
                    kind = "table" if "table" in f[k] else ("extra" if f[k].strip() == "extra" else "figure")
                    out.append((f[j].strip(), kind))
            return out
    for name, col, kind in (("figure_plan.tsv", "figure_id", "figure"), ("tables_plan.tsv", "table_id", "table")):
        p = figio.REPO / "figures" / "plan" / name
        if not p.exists():
            continue
        lines = p.read_text(encoding="utf-8").splitlines()
        header = lines[0].split("\t") if lines else []
        if col not in header:
            continue
        j = header.index(col)
        for ln in lines[1:]:
            f = ln.split("\t")
            if len(f) > j and f[j].strip():
                pid = re.sub(r"\s+", "", f[j].strip())
                if (pid, kind) not in out:
                    out.append((pid, kind))
    return out


def not_scripted(products: list[dict], only: set | None, skip: set) -> list[dict]:
    have = {p["id"] for p in products}
    out = []
    for pid, kind in planned_ids():
        if pid in have or pid in skip or (only is not None and pid not in only):
            continue
        out.append(dict(product_id=pid, kind=kind, status="NOT SCRIPTED", validator="n/a", outdir="", script="",
                        stale_or_missing_inputs="", time=figio.now_iso(),
                        reason=f"planned in figures/plan/{'figure' if kind == 'figure' else 'tables'}_plan.tsv; "
                               f"no row in {'figures' if kind == 'figure' else 'tables'}.tsv yet"))
    return out


def static_problems(pid: str, script: str, reported: list[str]) -> list[str]:
    """inputs of a script (static reading, inventory/script_inputs.py) that are not READY now, other than those the run
    reported: a product stopped by its first pending input (or by a team-report gate) still names the others"""
    try:
        sys.path.insert(0, str(_HERE / "inventory"))
        import script_inputs as si  # noqa: PLC0415
        reg = figio.registry()
        names = si.script_names(figio.figdir() / script, set(reg), si.helper_functions(set(reg)))
    except Exception as e:  # noqa: BLE001
        return [f"(static input check failed: {type(e).__name__})"]
    out = []
    for n in sorted(names):
        if n in reported:
            continue
        st, _, _ = figio.row_state(n)
        if st != "READY":
            out.append(f"{n}({st})")
    return out


# --------------------------------------------------------------------------------------------------- status table
def _sort_key(r):
    m = re.fullmatch(r"(Fig|Table)(S?)(\d+)(.*)", r["product_id"])
    k = (m.group(2), int(m.group(3)), m.group(4)) if m else ("~", 0, r["product_id"])
    return (KIND_ORDER.get(r["kind"], 9), k)


def status_path(mode: str) -> Path:
    return figio.REPO / "figures" / STATUS_FILES[mode]


def read_status(mode: str) -> dict:
    """rows of BUILD_STATUS.tsv (strict) or BUILD_STATUS_draft.tsv by (kind, product_id); own columns only"""
    p = status_path(mode)
    rows = {}
    if not p.exists():
        return rows
    lines = p.read_text(encoding="utf-8").splitlines()
    if not lines:
        return rows
    header = lines[0].split("\t")
    if header[:len(STATUS_COLUMNS)] != STATUS_COLUMNS:
        return rows
    for ln in lines[1:]:
        f = ln.split("\t")
        r = dict(zip(header, f + [""] * (len(header) - len(f))))
        rows[(r["kind"], r["product_id"])] = {c: r.get(c, "") for c in STATUS_COLUMNS}
    return rows


def _cross(mode: str, own: dict, other: dict) -> dict:
    """the other mode's columns for one row"""
    if mode == "strict":
        if other is None:
            return dict(draft_status="not run", draft_rendered="no", draft_outdir="", draft_reason="", draft_time="")
        return dict(draft_status=other["status"], draft_rendered="yes" if other["status"] in RENDERED else "no",
                    draft_outdir=other["outdir"], draft_reason=other["reason"], draft_time=other["time"])
    if other is None:
        return dict(strict_status="not run", strict_reason="", strict_time="")
    return dict(strict_status=other["status"], strict_reason=other["reason"], strict_time=other["time"])


def _write_one(mode: str, rows: dict, other_rows: dict) -> Path:
    p = status_path(mode)
    cols = STATUS_COLUMNS + CROSS_COLUMNS[mode]
    out = ["\t".join(cols)]
    for r in sorted(rows.values(), key=_sort_key):
        o = other_rows.get((r["kind"], r["product_id"]))
        full = dict(r, **_cross(mode, r, o))
        out.append("\t".join(str(full.get(c, "")).replace("\t", " ").replace("\n", " ") for c in cols))
    p.parent.mkdir(parents=True, exist_ok=True)
    tmp = p.with_suffix(".tsv.tmp")
    tmp.write_text("\n".join(out) + "\n", encoding="utf-8")
    os.replace(tmp, p)
    return p


def write_status(results: list[dict], freeze: str, merge: bool, draft: bool = False) -> Path:
    """write the status file of this run's mode (BUILD_STATUS.tsv strict, BUILD_STATUS_draft.tsv draft) and refresh
    the cross-mode columns of the other file. merge=True (partial build): rows of products not run now are kept;
    False (full build): the file of this mode is rewritten"""
    mode, other = ("draft", "strict") if draft else ("strict", "draft")
    rows = read_status(mode) if merge else {}
    for r in results:
        r = dict(r, freeze_id=freeze)
        rows[(r["kind"], r["product_id"])] = {c: str(r.get(c, "")).replace("\t", " ").replace("\n", " ")
                                              for c in STATUS_COLUMNS}
    other_rows = read_status(other)
    p = _write_one(mode, rows, other_rows)
    if other_rows:
        _write_one(other, other_rows, rows)
    return p


def print_summary(results: list[dict]) -> None:
    if not results:
        log("(no products)")
        return
    w = max([len(r["product_id"]) for r in results] + [7])
    log(f"{'product':<{w}}  {'kind':<7} {'status':<8} {'validator':<30} reason")
    log("-" * (w + 100))
    for r in sorted(results, key=_sort_key):
        log(f"{r['product_id']:<{w}}  {r['kind']:<7} {r['status']:<8} {(r['validator'] or '-')[:30]:<30} "
            f"{r['reason'][:160]}")
    counts = {}
    for r in results:
        counts[r["status"]] = counts.get(r["status"], 0) + 1
    log("totals: " + ", ".join(f"{k} {v}" for k, v in sorted(counts.items())))


# --------------------------------------------------------------------------------------------------- main
def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description="render every figure and table from the registry")
    ap.add_argument("--draft", action="store_true", help="FIG_DRAFT=1: stale inputs load; products go to draft")
    ap.add_argument("--only", default="", help="comma-separated product ids (Fig2,FigS5,Table1)")
    ap.add_argument("--no-validate", action="store_true")
    ap.add_argument("--kind", choices=("all", "figures", "tables"), default="all")
    ap.add_argument("--skip", default="", help="comma-separated product ids NOT to run (e.g. a script another coder is "
                                                 "still writing); their status rows are kept")
    a = ap.parse_args(argv)
    draft = a.draft or figio.draft_mode()
    build_id = os.environ.get("FIG_BUILD_ID") or datetime.now().strftime("%Y%m%dT%H%M%S")
    env = child_env(draft, build_id)
    logs = figio.REPO / "figures" / "logs"
    only = set(_set(a.only)) or None
    skip = set(_set(a.skip))
    try:
        fr = figio.current_freeze()
        freeze = fr["id"]
        log(f"# build {build_id}: freeze {freeze} (created {fr['created']}), final freeze {figio.final_freeze_id()}, "
            f"{'DRAFT mode (FIG_DRAFT=1)' if draft else 'strict mode'}, repo {figio.REPO}")
    except Exception as e:  # noqa: BLE001
        freeze = f"unknown ({e})"
        log(f"# build {build_id}: freeze record problem: {e}")
    _, problems = figio._read_registry()
    for pr in problems:
        log(f"REGISTRY: {pr}")
    products = []
    if a.kind in ("all", "figures"):
        products += [dict(id=r["figure_id"], kind="figure", script=r.get("script", ""), inputs=r.get("inputs", ""))
                     for r in read_manifest("figures.tsv", "figure_id")]
        if (figio.figdir() / EXTRAS).exists():
            products += [dict(id=r["figure_id"], kind="extra", script=r.get("script", ""), inputs=r.get("inputs", ""))
                         for r in read_manifest(EXTRAS, "figure_id")]
    if a.kind in ("all", "tables"):
        products += [dict(id=r["table_id"], kind="table", script=r.get("script", ""), inputs=r.get("inputs", ""))
                     for r in read_manifest("tables.tsv", "table_id")]
    if only is not None:
        unknown = sorted(only - {p["id"] for p in products} - set(figio.registry()))
        if unknown:
            log(f"WARNING --only ids not in the manifests: {unknown}")
        products = [p for p in products if p["id"] in only]
    if skip:
        log(f"# skipped (--skip): {', '.join(sorted(skip))}")
        products = [p for p in products if p["id"] not in skip]
        if only is None:          # derived tables used only by skipped products are not run either
            only = {p["id"] for p in products}

    results = derive_step(env, only, products, logs)
    for r in results:
        log(f"[derive] {r['product_id']:<30} {r['status']:<8} {r['reason'][:150]}")
    for i, p in enumerate(products, 1):
        results.append(run_product(p, env, logs, i, len(products)))
    results += not_scripted(products, set(_set(a.only)) or None, skip)

    notes = []
    if a.no_validate:
        for r in results:
            if r["kind"] in ("figure", "extra") and r["status"] in ("FINAL", "DRAFT"):
                r["validator"] = "skipped (--no-validate)"
    else:
        notes += validate_step(results, env, logs)
    nrc, nnotes = numbers_step(results, env, logs)
    notes += nnotes
    status_file = write_status(results, freeze, merge=bool(only) or bool(skip) or a.kind != "all", draft=draft)
    if a.kind in ("all", "figures"):          # after the status files: legends.md shows strict and draft status
        lrc, lnotes = legends_step(env, logs)
        notes += lnotes

    log("")
    print_summary(results)
    for n_ in notes:
        log(n_)
    log(f"status table: {figio.rel(status_file)}; logs: {figio.rel(logs)}/")
    errors = [r for r in results if r["status"] == "ERROR"]
    bad_final = [r for r in results if r["kind"] in ("figure", "extra") and r["status"] == "FINAL"
                 and not (r["validator"].startswith("pass") or r["validator"].startswith("skipped"))]
    bad_tables = [r for r in results if r["kind"] == "table" and r["status"] == "FINAL"
                  and "stale key number" in r["validator"]]
    if errors or bad_final or bad_tables or nrc != 0:
        log(f"BUILD FAILED: {len(errors)} ERROR, {len(bad_final) + len(bad_tables)} FINAL product(s) failing "
            f"validation or key-number check: {', '.join(r['product_id'] for r in errors + bad_final + bad_tables)}")
        return 1
    log("BUILD OK (PENDING / STALE / DRAFT products are listed above; they are not errors)")
    return 0


if __name__ == "__main__":
    sys.exit(main())
