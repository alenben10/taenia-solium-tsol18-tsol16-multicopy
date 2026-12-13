#!/usr/bin/env bash
# workflow/regenerate_all.sh - regenerate every per-gene table, figure-data file and key number ONCE, from caches,
# after a membership freeze (review points S3-03, S3-04, S3-05, S3-27; procedure: workflow/REGENERATE.md).
#
#   bash workflow/regenerate_all.sh --list                     # the step table (workflow/regenerate_steps.tsv)
#   bash workflow/regenerate_all.sh [--dry-run] [--pass P]     # DEFAULT: pre-checks + what would run; runs NOTHING
#   bash workflow/regenerate_all.sh --execute --pass 1         # PRE checks, then pass 1 (no stage-11 feedback), module 11
#   bash workflow/regenerate_all.sh --execute --pass 2         # all cheap steps again incl. the feedback steps, module 11
#   bash workflow/regenerate_all.sh --execute --pass verify    # third pass: must change NOTHING; strict checks; stamp
#   options: --from STEP | --only STEP (repeatable) | --skip STEP (repeatable) | --threads N (default 2, max 2)
#            --keep-going (verify: run every check, report all failures) | --run-id ID
#            --allow-driver-running (TESTS IN A SCRATCH COPY ONLY: a step marked needs_driver_finished runs anyway)
#            --loci-allow-pending (INTERIM runs only: step 11.integration gets run_all.sh --loci-allow-pending, so the
#                assemblies without a fixed-rule table under results/loci_next/ are `pending_phase_B`; DEFAULT OFF =
#                final behaviour, all four fixed-rule tables + the four-way presence matrix are required)
#            --loci-pending DS (INTERIM only, with --loci-allow-pending; repeatable): 11.integration gets run_all.sh
#                --loci-pending DS, i.e. assembly DS (tsol_hua / tsol_pun) stays `pending_phase_B` although phase B has
#                already written its fixed-rule table (phase B still running; final integration 2026-12-13)
#
# Nothing runs without --execute. Every step runs under `nice -n 10` with OMP/OPENBLAS/MKL threads = --threads, in the
# conda env of its row, from the repository root; per-step log in data/regeneration/logs/<run id>/, one timing row per
# step (wall s, threads, peak RSS) in manifests/regeneration_timings.tsv; after each successful step of pass 1/2 its
# rows in manifests/regeneration_stamp.tsv are replaced (freeze id, sha256 of config/frozen/family_membership.tsv,
# finish time, sha256 of every key output). Stops at the first failure and points to REGENERATE.md "Troubleshooting".
# --execute refuses to start when: freeze_membership.py --check fails; a required patch (REQUIRED_PATCHES below) is
# not applied; a cache a selected step needs is missing (never falls back to recomputation); a selected step is of kind
# expensive_never; a step marked needs_driver_finished is selected while the production driver holds
# data/search/driver.lock (module 11 is NOT such a step since 2026-12-13: it reads only results/loci_next); --threads > 2;
# module 11 is selected and results/loci_validation/ or the fixed-rule locus tables of results/loci_next are missing
# (tsol_wbps + tsol_mex always; all four + the four-way presence matrix unless --loci-allow-pending).
# Implementation: the Python program below (stdlib only; runs with any python3 >= 3.8; no conda env needed for
# --list / --dry-run).
set -euo pipefail
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
PY="${ADHESOME_PYTHON:-$(command -v python3 || command -v python)}"
export PYTHONDONTWRITEBYTECODE=1
exec "${PY}" -B - "${HERE}" "$@" <<'PYEOF'
import argparse, csv, datetime as dt, hashlib, os, re, shlex, shutil, subprocess, sys, tempfile
from pathlib import Path

HERE = Path(sys.argv[1]); ARGV = sys.argv[2:]
REPO = HERE.parent
sys.path.insert(0, str(HERE / "lib"))
STEPS_TSV = HERE / "regenerate_steps.tsv"
TIMINGS = REPO / "manifests" / "regeneration_timings.tsv"
STAMP = REPO / "manifests" / "regeneration_stamp.tsv"
LOGROOT = REPO / "data" / "regeneration" / "logs"
MEMBERSHIP = REPO / "config" / "frozen" / "family_membership.tsv"
MAX_THREADS = int(os.environ.get("ADHESOME_REGEN_MAX_THREADS", "2"))
TROUBLE = "workflow/REGENERATE.md, section 8 'Troubleshooting'"
PATCHDIR = "reviews/round2/implementation/wp2d_parts/patches"
# patches of OTHER teams that must be applied before the named steps can run. Detected by CONTENT (a later patch may
# touch the same lines, so `patch -R --dry-run` is not reliable): (patch, file, regex that must match, steps, why).
# If an owner fixed the problem differently, check the step by hand and pass --accept-patch <patch>.
REQUIRED_PATCHES = [
    ("module11_membership_loader.rebased_on_d1.patch", "workflow/11_integration/03b_comparative_effects.py",
     r"--membership", ["11.integration"], "11's 03b/05 pass --membership to 08/51, 09/13"),
    ("module09_20_reconciliation_count_class.patch", "workflow/09_orthology/20_gene_annotation_table.py",
     r"count_class\.isin", ["09b.round1_screens"], "09/20 reads the round-1 reconciliation layout (no canonical_member)"),
    ("module06_17_loci_only_without_egg_detected.patch", "workflow/06_expression/17_egg_evidence_classes.py",
     r'"egg_detected" in join\.columns', ["06.17_egg_classes_loci_only"], "08's expression join no longer has egg_detected"),
    ("module06_17_30_content_id_not_file_time.patch", "workflow/06_expression/17_egg_evidence_classes.py",
     r'"sha256:" \+ hashlib', ["06.17_egg_classes_loci_only"],
     "17 and 30 write the FILE TIME of splice_evidence/loci.tsv into a table and SUMMARY.md: never a fixed point"),
    ("module13_10_summary_mixed_counted_twice.patch", "workflow/13_xspecies_expression/10_summary_tables.py",
     r'replace\("_all", "_only_all"\)', ["13.10_summary_tables"],
     "since the switch OAF_all includes the mixed genes; without the patch SUMMARY.md counts them twice (tmul 43/68 "
     "instead of 39/64) and module 11's numbers lint fails on claims C166-C171"),
]
# patches that SHOULD be applied before freeze 2 (reported, not enforced: their absence does not break a step)
ADVISED_PATCHES = ["module11_after_module08_switch.patch", "module10_tso45_labels.patch",
                   "module12_membership_loader.patch", "module15_membership_loader.patch",
                   "gene_models_membership_loader.patch", "s328_06_expression_unscripted_statements.patch",
                   "s328_08_adhesome_unscripted_statements.patch"]
TIMING_HDR = ["run_id", "pass", "order", "step_id", "stage", "start", "end", "wall_s", "user_s", "sys_s", "max_rss_kb",
              "threads", "exit", "log"]
STAMP_HDR = ["step_id", "stage", "pass", "run_id", "freeze_id", "membership_sha256", "finished", "output", "sha256"]
EXEC_KINDS = ("cheap_resummary", "check")
LOCI_DS = ("tsol_wbps", "tsol_mex", "tsol_hua", "tsol_pun")     # fixed-rule locus tables read by module 11 (join_loci.py)
LOCI_ALWAYS = ("tsol_wbps", "tsol_mex")                          # required even for an interim (--loci-allow-pending) run
LOCI_PRESENCE = "results/loci_next/crossasm/tsol_wbps.locus_presence_matrix.tsv"
LOCI_STEPS = ("11.integration",)                                 # steps that get --loci-allow-pending when it is given
LOCI_ALLOW_PENDING = False                                       # set from --loci-allow-pending in main()
LOCI_PENDING = []                                                # set from --loci-pending in main()


def read_steps():
    with open(STEPS_TSV, newline="") as fh:
        rows = [r for r in csv.DictReader((ln for ln in fh if not ln.startswith("#")), delimiter="\t")]
    for r in rows:
        r["order_i"] = int(r["order"])
    return sorted(rows, key=lambda r: r["order_i"])


def split(s):
    return [x.strip() for x in (s or "").split(";") if x.strip() and x.strip() != "-"]


def in_pass(r, p):
    ps = set(r["pass"].split("+"))
    if p == "verify":
        return bool(ps & {"1", "2", "verify"}) and r.get("verify_command", "") != "-"
    return p in ps


def sha256(p: Path):
    h = hashlib.sha256()
    with open(p, "rb") as fh:
        for b in iter(lambda: fh.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


def expand(globs):
    out = []
    for g in globs:
        hits = sorted(REPO.glob(g)) if any(c in g for c in "*?[") else [REPO / g]
        for h in hits:
            if h.is_dir():
                out += sorted(x for x in h.rglob("*") if x.is_file())
            elif h.is_file():
                out.append(h)
    return out


def freeze_info():
    try:
        import family_membership as fm
        return fm.freeze_id(), sha256(MEMBERSHIP)
    except Exception as e:  # noqa: BLE001
        return f"unavailable ({e})", sha256(MEMBERSHIP) if MEMBERSHIP.exists() else ""


def patch_state(name):
    p = REPO / PATCHDIR / name
    if not p.exists():
        return "missing"
    def ok(*a):
        return subprocess.run(["patch", "--dry-run", "-p1", "-s", "-f", *a, "-i", str(p)], cwd=REPO,
                              capture_output=True).returncode == 0
    if ok("-R"):
        return "applied"
    if ok():
        return "NOT applied"
    return "conflict"


def driver_held():
    try:
        import adhesome_paths as ap
        from driver_guard import lock_status
        P = ap.Paths(REPO)
        return lock_status(P.get("driver_lock"), P.get("driver_pid"), probe=False)
    except Exception as e:  # noqa: BLE001
        return False, f"guard unavailable: {e}"


def prechecks(sel, a, execute):
    """returns (problems, warnings) for the selected steps"""
    problems, warns = [], []
    if a.threads > MAX_THREADS:
        problems.append(f"--threads {a.threads} > allowed {MAX_THREADS} (shared machine; ADHESOME_REGEN_MAX_THREADS)")
    r = subprocess.run([sys.executable, "-B", "workflow/lib/freeze_membership.py", "--check"], cwd=REPO,
                       capture_output=True, text=True)
    (warns if not execute else problems).append(f"freeze check FAILED: {(r.stdout + r.stderr).strip()[-400:]}") \
        if r.returncode else None
    ids = {s["step_id"] for s in sel}
    for name, f, rx, steps, why in REQUIRED_PATCHES:
        ok = (REPO / f).exists() and re.search(rx, (REPO / f).read_text(encoding="utf-8", errors="replace"))
        st = "applied" if ok or name in (a.accept_patch or []) else "NOT applied (content check)"
        if st != "applied" and ids & set(steps):
            (problems if execute else warns).append(f"patch {PATCHDIR}/{name} is {st} (needed by {', '.join(steps)}: {why})")
    for name in ADVISED_PATCHES:
        st = patch_state(name)
        if st != "applied":
            warns.append(f"advised patch {name}: {st} (REGENERATE.md step 0)")
    for s in sel:
        if s["kind"] == "expensive_never":
            problems.append(f"{s['step_id']}: kind expensive_never - never re-run during regeneration ({s['note']})")
        if s["kind"] in EXEC_KINDS:
            miss = [c for c in split(s["caches"]) if not expand([c])]
            if miss:
                problems.append(f"{s['step_id']}: missing cache(s) {', '.join(miss)} - producer is an expensive step; "
                                f"NOT recomputed here")
        if s.get("needs_driver_finished") == "yes" and s["kind"] in EXEC_KINDS:
            held, why = driver_held()
            if held and not a.allow_driver_running:
                problems.append(f"{s['step_id']}: production driver still running ({why}); this step needs the "
                                f"finished search - wait for the driver to end")
            elif held:
                warns.append(f"{s['step_id']}: driver running, --allow-driver-running given (scratch test only)")
    if ids & set(LOCI_STEPS):
        lv = REPO / "results" / "loci_validation"
        if not (lv / "bench_boundary_tsol_wbps_bits.tsv").exists():
            problems.append("results/loci_validation/ not found or incomplete (module 11 step 08 reads its fixed-rule "
                            "benchmark tables there; REGENERATE.md step 0.2)")
        need = LOCI_ALWAYS if a.loci_allow_pending else LOCI_DS
        for ds in LOCI_DS:
            t = REPO / "results/loci_next" / ds / f"{ds}.loci_final.tsv"
            rj = REPO / "data/loci_next" / ds / "RULE.json"
            if t.exists() and rj.exists():
                continue
            miss = ", ".join(x.relative_to(REPO).as_posix() for x in (t, rj) if not x.exists())
            if ds in need:
                problems.append(f"11.integration: fixed-rule locus table of {ds} missing ({miss})"
                                + ("" if a.loci_allow_pending or ds in LOCI_ALWAYS else
                                   "; phase B not finished - for an INTERIM run add --loci-allow-pending"))
            else:
                warns.append(f"11.integration: {ds} has no fixed-rule table yet ({miss}): pending_phase_B "
                             "(--loci-allow-pending, interim run)")
        pm = REPO / LOCI_PRESENCE
        cols = pm.open().readline().rstrip("\n").split("\t") if pm.exists() else []
        lack = [ds for ds in LOCI_DS[1:] if f"state__{ds}" not in cols]
        if lack and not a.loci_allow_pending:
            problems.append(f"11.integration: {LOCI_PRESENCE} lacks {', '.join(lack)} (four-way comparison of phase B "
                            "not run) - for an INTERIM run add --loci-allow-pending")
        elif lack:
            warns.append(f"11.integration: presence matrix lacks {', '.join(lack)}: pending_phase_B (interim run)")
        if a.loci_allow_pending:
            warns.append("--loci-allow-pending: INTERIM run of module 11 - the final integration run must be made "
                         "without it" + (f" (held pending although present: {', '.join(a.loci_pending)})"
                                         if a.loci_pending else ""))
    return problems, warns


def select(rows, a):
    p = a.pass_ or "all"
    sel = [r for r in rows if p == "all" or in_pass(r, p) or (r["pass"] == "pre")]
    if a.only:
        unknown = [x for x in a.only if x not in {r["step_id"] for r in rows}]
        if unknown:
            raise SystemExit(f"unknown step(s): {unknown}")
        sel = [r for r in sel if r["step_id"] in a.only or r["pass"] == "pre"]
    if a.frm:
        ids = [r["step_id"] for r in sel]
        if a.frm not in ids:
            raise SystemExit(f"--from {a.frm}: not a step of this selection")
        k = ids.index(a.frm)
        sel = [r for r in sel if r["pass"] == "pre"] + [r for r in sel[k:] if r["pass"] != "pre"]
    if a.skip:
        sel = [r for r in sel if r["step_id"] not in a.skip]
    return sel


def cmd_of(r, p, vdir):
    c = r["command"]
    if p == "verify" and r.get("verify_command") not in (None, ""):
        c = r["verify_command"]
    if LOCI_ALLOW_PENDING and r["step_id"] in LOCI_STEPS:
        c += " --loci-allow-pending" + "".join(f" --loci-pending {shlex.quote(d)}" for d in LOCI_PENDING)
    return c.replace("{VERIFY_DIR}", str(vdir) if vdir else "{VERIFY_DIR}")


def append_tsv(path, hdr, row):
    path.parent.mkdir(parents=True, exist_ok=True)
    new = not path.exists()
    with open(path, "a", newline="") as fh:
        w = csv.DictWriter(fh, hdr, delimiter="\t", lineterminator="\n")
        if new:
            w.writeheader()
        w.writerow(row)


def update_stamp(r, p, run_id):
    fid, msha = freeze_info()
    rows = []
    if STAMP.exists():
        with open(STAMP, newline="") as fh:
            rows = [x for x in csv.DictReader(fh, delimiter="\t") if x["step_id"] != r["step_id"]]
    now = dt.datetime.now().astimezone().isoformat(timespec="seconds")
    outs = expand(split(r["key_outputs"]))
    for o in outs or [None]:
        rows.append(dict(step_id=r["step_id"], stage=r["stage"], pass_=p, run_id=run_id, freeze_id=fid,
                         membership_sha256=msha, finished=now, output=o.relative_to(REPO).as_posix() if o else "-",
                         sha256=sha256(o) if o else "-"))
    for x in rows:
        if "pass_" in x:
            x["pass"] = x.pop("pass_")
    tmp = STAMP.with_suffix(".tmp")
    with open(tmp, "w", newline="") as fh:
        w = csv.DictWriter(fh, STAMP_HDR, delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
    tmp.replace(STAMP)


def run_step(r, p, a, run_id, vdir):
    logdir = LOGROOT / run_id
    logdir.mkdir(parents=True, exist_ok=True)
    log = logdir / f"{p}_{r['order']}_{r['step_id']}.log"
    tfile = logdir / f".{r['step_id']}.time"
    env = dict(os.environ, OMP_NUM_THREADS=str(a.threads), OPENBLAS_NUM_THREADS=str(a.threads),
               MKL_NUM_THREADS=str(a.threads), NUMEXPR_NUM_THREADS=str(a.threads), CUDA_VISIBLE_DEVICES="",
               PYTHONDONTWRITEBYTECODE="1", PYTHONHASHSEED="0", ADHESOME_REGEN_THREADS=str(a.threads),
               ADHESOME_REGEN_PASS=p)
    envs = split(r["conda_env"])
    act = f"adhesome_activate {shlex.quote(envs[0])} && " if envs else ""
    c = cmd_of(r, p, vdir)
    script = f"set -eo pipefail; source workflow/lib/paths.sh && {act}cd {shlex.quote(str(REPO))} && {c}"
    timer = ["/usr/bin/time", "-v", "-o", str(tfile)] if os.path.exists("/usr/bin/time") else []
    start = dt.datetime.now().astimezone()
    print(f"== [{p}] {r['order']} {r['step_id']}: {c}", flush=True)
    with open(log, "w") as fh:
        fh.write(f"# {r['step_id']} pass {p} run {run_id} start {start.isoformat(timespec='seconds')}\n# {c}\n")
        fh.flush()
        rc = subprocess.run(timer + ["nice", "-n", "10", "bash", "-c", script], cwd=REPO, env=env,
                            stdout=fh, stderr=subprocess.STDOUT).returncode
    end = dt.datetime.now().astimezone()
    t = {}
    if tfile.exists():
        for ln in tfile.read_text().splitlines():
            k, _, v = ln.strip().partition(": ")
            t[k] = v
        tfile.unlink()
    append_tsv(TIMINGS, TIMING_HDR, dict(
        run_id=run_id, **{"pass": p}, order=r["order"], step_id=r["step_id"], stage=r["stage"],
        start=start.isoformat(timespec="seconds"), end=end.isoformat(timespec="seconds"),
        wall_s=f"{(end - start).total_seconds():.1f}", user_s=t.get("User time (seconds)", ""),
        sys_s=t.get("System time (seconds)", ""), max_rss_kb=t.get("Maximum resident set size (kbytes)", ""),
        threads=a.threads, exit=rc, log=log.relative_to(REPO).as_posix()))
    print(f"   exit {rc}, {(end - start).total_seconds():.1f} s, peak RSS {t.get('Maximum resident set size (kbytes)', '?')} KB"
          f"  (log {log.relative_to(REPO)})", flush=True)
    return rc, log


def snapshot(sel):
    globs = sorted({g for r in sel for g in split(r["writes"])})
    return {f.relative_to(REPO).as_posix(): sha256(f) for f in expand(globs)}, globs


def compare_dirs(a_dir, b_dir, ignore):
    diffs = []
    fa = {p.relative_to(a_dir).as_posix() for p in a_dir.rglob("*") if p.is_file()}
    fb = {p.relative_to(b_dir).as_posix() for p in b_dir.rglob("*") if p.is_file()}
    for rel in sorted(fa | fb):
        if any(re.search(x, rel) for x in ignore):
            continue
        if rel not in fa or rel not in fb:
            diffs.append(f"only in {'verify' if rel in fb else 'results'}: {rel}")
        elif sha256(a_dir / rel) != sha256(b_dir / rel):
            diffs.append(f"differs: {rel}")
    return diffs


def key_value_diffs(a_tsv, b_tsv):
    def load(p):
        with open(p, newline="") as fh:
            return {r["name"]: r.get("value", "") for r in csv.DictReader(fh, delimiter="\t")}
    A, B = load(a_tsv), load(b_tsv)
    return [f"{k}: {A.get(k)} -> {B.get(k)}" for k in sorted(set(A) | set(B)) if A.get(k) != B.get(k)]


def main():
    ap = argparse.ArgumentParser(prog="workflow/regenerate_all.sh", description="cheap regeneration after a freeze")
    m = ap.add_mutually_exclusive_group()
    m.add_argument("--list", action="store_true")
    m.add_argument("--dry-run", action="store_true")
    m.add_argument("--execute", action="store_true")
    ap.add_argument("--pass", dest="pass_", choices=("1", "2", "verify"), default=None)
    ap.add_argument("--from", dest="frm", default=None)
    ap.add_argument("--only", action="append", default=None)
    ap.add_argument("--skip", action="append", default=None)
    ap.add_argument("--threads", type=int, default=2)
    ap.add_argument("--keep-going", action="store_true")
    ap.add_argument("--run-id", default=None)
    ap.add_argument("--allow-driver-running", action="store_true")
    ap.add_argument("--loci-allow-pending", action="store_true",
                    help="INTERIM: module 11 joins the assemblies without a fixed-rule table as pending_phase_B")
    ap.add_argument("--loci-pending", action="append", default=[], choices=("tsol_hua", "tsol_pun"),
                    help="INTERIM (with --loci-allow-pending): hold this phase-B assembly pending_phase_B in module 11")
    ap.add_argument("--accept-patch", action="append", default=None, help="treat this required patch as applied")
    a = ap.parse_args(ARGV)
    global LOCI_ALLOW_PENDING, LOCI_PENDING
    LOCI_ALLOW_PENDING = a.loci_allow_pending
    LOCI_PENDING = list(a.loci_pending)
    if LOCI_PENDING and not LOCI_ALLOW_PENDING:
        print("--loci-pending needs --loci-allow-pending (interim runs only)", file=sys.stderr)
        return 2
    rows = read_steps()
    if a.list:
        print(f"{'order':>5}  {'pass':<6} {'stage':<22} {'step_id':<34} {'kind':<16} {'tested':<6} owner")
        for r in rows:
            print(f"{r['order']:>5}  {r['pass']:<6} {r['stage']:<22} {r['step_id']:<34} {r['kind']:<16} "
                  f"{r['tested_by_wp2d'].split(' ')[0]:<6} {r['owner']}")
        print(f"# {len(rows)} steps ({STEPS_TSV.relative_to(REPO)}); kinds: "
              + ", ".join(f"{k} {sum(r['kind'] == k for r in rows)}" for k in sorted({r['kind'] for r in rows})))
        print("# order: PRE checks -> pass 1 -> module 11 -> pass 2 (feedback steps) -> module 11 -> verify (must change "
              "nothing) -> strict checks, stamp; procedure: workflow/REGENERATE.md")
        return 0
    if not a.execute and not a.pass_:
        print("# no --pass given: showing every pass")
    sel = select(rows, a)
    run_ps = [a.pass_] if a.pass_ else ["1", "2", "verify"]
    problems, warns = prechecks([r for r in sel if r["pass"] != "pre"], a, a.execute)
    for w in warns:
        print(f"WARNING: {w}")
    if not a.execute:
        for p in run_ps:
            print(f"== pass {p}")
            for r in sel:
                if r["pass"] == "pre" or not in_pass(r, p):
                    continue
                tag = {"cheap_resummary": "run", "check": "run (check)"}.get(r["kind"], f"NOT run ({r['kind']})")
                print(f"   {r['order']:>5} {r['step_id']:<34} [{r['conda_env'] or '-'}] {tag}: {cmd_of(r, p, None)}")
        for x in problems:
            print(f"WOULD REFUSE: {x}")
        print(f"# dry run: nothing was executed ({len(problems)} refusal(s) for --execute). Use --execute --pass 1|2|verify.")
        return 0
    if not a.pass_:
        print("--execute needs --pass 1, 2 or verify", file=sys.stderr)
        return 2
    if problems:
        for x in problems:
            print(f"refusing: {x}", file=sys.stderr)
        print(f"nothing was run. See {TROUBLE}.", file=sys.stderr)
        return 5
    p = a.pass_
    run_id = a.run_id or dt.datetime.now().strftime("%Y%m%dT%H%M%S")
    todo = [r for r in sel if r["pass"] != "pre" and in_pass(r, p)]
    for r in [r for r in todo if r["kind"] not in EXEC_KINDS]:
        print(f"-- {r['step_id']}: kind {r['kind']}, not run by this driver ({r['note']})")
    todo = [r for r in todo if r["kind"] in EXEC_KINDS]
    vdir = None
    before = {}
    if p == "verify":
        vdir = Path(tempfile.mkdtemp(prefix="regen_verify_"))
        before, globs = snapshot(todo)
        print(f"# verify: {len(before)} files under {len(globs)} declared output paths hashed; module 11 -> {vdir}")
    failures = []
    for r in todo:
        rc, log = run_step(r, p, a, run_id, vdir)
        if rc != 0:
            failures.append(f"{r['step_id']} (exit {rc}; log {log.relative_to(REPO)})")
            if not a.keep_going:
                print(f"STOPPED: step {r['step_id']} failed (exit {rc}); later steps not run. Log: {log.relative_to(REPO)}; "
                      f"see {TROUBLE}.", file=sys.stderr)
                return rc
        elif p in ("1", "2") and r["kind"] == "cheap_resummary":
            update_stamp(r, p, run_id)
    if p == "verify":
        after, _ = snapshot(todo)
        changed = sorted(k for k in set(before) | set(after) if before.get(k) != after.get(k))
        ign = [x for r in todo for x in split(r.get("verify_ignore", ""))]
        changed = [c for c in changed if not any(re.search(x, c) for x in ign)]
        out11 = vdir / "integrated"
        d11, kv = [], []
        if out11.is_dir() and (out11 / "key_numbers.tsv").exists():
            d11 = compare_dirs(REPO / "results" / "integrated", out11, [r"^_outside/", r"^work/", r"^gene_models/"] + ign)
            kv = key_value_diffs(REPO / "results/integrated/key_numbers.tsv", out11 / "key_numbers.tsv")
        rep = REPO / "data" / "regeneration" / "logs" / run_id / "verify_fixed_point.txt"
        rep.parent.mkdir(parents=True, exist_ok=True)
        rep.write_text("\n".join([f"in-place outputs changed by the verify pass: {len(changed)}", *changed,
                                  f"module 11 (--outdir) vs results/integrated: {len(d11)} file(s) differ", *d11,
                                  f"key values that differ: {len(kv)}", *kv]) + "\n")
        print(f"# fixed point: {len(changed)} in-place file(s) changed; module 11: {len(d11)} file(s), {len(kv)} key "
              f"value(s) differ (report {rep.relative_to(REPO)})")
        fid, msha = freeze_info()
        ok = not changed and not d11 and not kv and not failures
        rows_ = []
        if STAMP.exists():
            with open(STAMP, newline="") as fh:
                rows_ = [x for x in csv.DictReader(fh, delimiter="\t") if x["step_id"] != "verify.fixed_point"]
        rows_.append(dict(step_id="verify.fixed_point", stage="-", **{"pass": "verify"}, run_id=run_id, freeze_id=fid,
                          membership_sha256=msha, finished=dt.datetime.now().astimezone().isoformat(timespec="seconds"),
                          output=rep.relative_to(REPO).as_posix(), sha256="PASS" if ok else "FAIL"))
        with open(STAMP, "w", newline="") as fh:
            w = csv.DictWriter(fh, STAMP_HDR, delimiter="\t", lineterminator="\n")
            w.writeheader()
            w.writerows(rows_)
        shutil.rmtree(vdir, ignore_errors=True) if ok else print(f"# verify output kept for inspection: {vdir}")
        if failures:
            print("FAILED steps: " + "; ".join(failures), file=sys.stderr)
        if not ok:
            print(f"VERIFY FAILED: the third pass is not a fixed point or a check failed; see {rep.relative_to(REPO)} and "
                  f"{TROUBLE}.", file=sys.stderr)
            return 1
        print("VERIFY PASSED: the third pass changed nothing; strict checks passed.")
    elif failures:
        print("FAILED steps: " + "; ".join(failures), file=sys.stderr)
        return 1
    return 0


sys.exit(main())
PYEOF
