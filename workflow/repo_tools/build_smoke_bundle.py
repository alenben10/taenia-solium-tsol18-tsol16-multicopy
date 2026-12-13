#!/usr/bin/env python3
"""Cut, pack and check the module-11 smoke bundle (review point S3-26, reduced form; tests/smoke/, `make smoke`).

The smoke test runs workflow/11_integration (canonical family counts, adhesome classes, master table, key numbers,
figure/table plan, numbers lint) from a FROZEN, checksummed bundle of its inputs into an empty output directory and
compares every key value with tests/smoke/expected/key_numbers.tsv (tests/smoke/run_smoke.sh). This tool makes the
bundle:

  cut (default)  run module 11 once on SOURCE_ROOT (default: this working tree) with
                 `bash workflow/11_integration/run_all.sh --outdir <temp> --skip-mapping` under a Python file-access
                 tracer; the READ CLOSURE (every file opened, stat-ed or matched by a glob below SOURCE_ROOT, symlinks
                 of the shadow roots followed back into SOURCE_ROOT) is split into
                   code  : tracked/commit-candidate files under workflow/ (taken from the clone at smoke time;
                           tests/smoke/CODE.sha256, drift is reported, not fatal), and
                   input : everything else (results/, data/, manifests/, reviews/, config/ ...; tracked or git-ignored),
                           packed into ONE deterministic tar.xz (the bundle; data/smoke/ by default, git-ignored) and
                           listed in tests/smoke/MANIFEST.sha256 (`sha256sum -c` format);
                 the expected outcome (exit status, last step), key numbers and the sha256 of a short list of outputs
                 go to tests/smoke/expected/; tests/smoke/CLOSURE.tsv lists every closure file with its git class;
                 tests/smoke/BUNDLE.tsv records the archive (name, bytes, sha256) and the cut. The new bundle is then
                 verified with tests/smoke/run_smoke.sh from a staging copy; tests/smoke/ is replaced only on PASS.
  --pack-only    re-pack the archive from SOURCE_ROOT using the existing tests/smoke/MANIFEST.sha256 (every file must
                 still have the recorded sha256; nothing is re-traced) -- `make smoke-local`.
  --check        consistency of tests/smoke/ (manifest/expected/BUNDLE.tsv agree; no absolute path) -- no run.

    python -B workflow/repo_tools/build_smoke_bundle.py                       # re-cut from the working tree (make smoke-bundle)
    python -B workflow/repo_tools/build_smoke_bundle.py --source-root DIR     # cut from another tree (e.g. a snapshot)
    python -B workflow/repo_tools/build_smoke_bundle.py --pack-only           # rebuild the archive only (make smoke-local)
    python -B workflow/repo_tools/build_smoke_bundle.py --check

Needs env `adhesome` (python, pandas, numpy, scipy, statsmodels); no minimap2, GPU or network. Writes nothing under
SOURCE_ROOT (module 11 runs in override mode; the tracer refuses a closure in which the module wrote into the tree).
Machine-specific files (config/paths.local.yml) are never packed.
"""
from __future__ import annotations

import argparse
import csv
import datetime as dt
import hashlib
import io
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
SMOKE = REPO / "tests" / "smoke"
DEFAULT_BUNDLE = "data/smoke/adhesome_smoke_bundle.tar.xz"
NEVER_PACK = {"config/paths.local.yml"}           # git-ignored machine configuration
CODE_PREFIX = "workflow/"


def is_doc(rel: str) -> bool:
    """documents under workflow/ (README*.md, docs/*.md, round-0 SYNTHESIS.md ...): module 11 SCANS them as inputs
    (label scan of intlib), so they are frozen in the bundle and never taken from the clone; the module-11
    templates (*template*.md) are code. tests/smoke/smoke.py applies the same rule."""
    return rel.startswith(CODE_PREFIX) and rel.endswith(".md") and "template" not in rel.rsplit("/", 1)[-1]
# short list of outputs whose sha256 is compared (logical paths relative to the output directory = results/integrated/)
EXPECTED_OUTPUTS = [
    "family_counts_by_species_canonical.tsv",        # canonical family counts
    "adhesome_counts_canonical.tsv",                 # adhesome classes per species
    "tsol_adhesome_master.tsv",                      # master table
    "tsol_adhesome_master.data_dictionary.tsv",
    "comparative_stats_canonical.tsv",
    "antigen_family_counts_by_species.tsv",
    "consistency_issues.tsv",
    "figure_table_plan.tsv",                         # figure/table plan (09 --plan)
    "numbers_lint_report.tsv",                       # numbers lint of the module summaries (11)
    "numbers_lint_summary.tsv",
    "SYNTHESIS.md",
]
RUN_CMD = ["bash", "workflow/11_integration/run_all.sh", "--outdir", "{out}", "--skip-mapping"]

TRACER = r'''# file-access tracer of build_smoke_bundle.py (written to a temporary directory; never part of the repository)
import os, sys
_log = os.environ.get("ADH_TRACE_LOG")
if _log:
    _fd = os.open(_log, os.O_WRONLY | os.O_APPEND | os.O_CREAT, 0o644)
    _busy = [False]

    def _w(ev, extra, p):
        os.write(_fd, ("%d\t%s\t%s\t%s\n" % (os.getpid(), ev, extra, p)).encode("utf-8", "surrogateescape"))

    def _ap(x):
        return os.path.abspath(os.fsdecode(x))

    def _hook(ev, args):
        if _busy[0] or ev not in ("open", "os.listdir", "os.scandir", "shutil.copyfile", "os.rename", "os.replace",
                                  "os.symlink"):
            return
        _busy[0] = True
        try:
            a0 = args[0] if args else None
            if a0 is None or isinstance(a0, int):
                return
            extra = ""
            if ev == "open":
                mode, flags = args[1], args[2]
                if mode is None:
                    w = bool(flags & (os.O_WRONLY | os.O_RDWR | os.O_CREAT | os.O_APPEND | os.O_TRUNC))
                else:
                    w = any(c in str(mode) for c in "wax+")
                extra = "W" if w else "R"
            elif ev in ("shutil.copyfile", "os.rename", "os.replace"):
                extra = _ap(args[1])
            elif ev == "os.symlink":           # (target, link): shadow roots are removed before the run ends
                link = _ap(args[1])
                tgt = os.fsdecode(a0)
                _w(ev, link, os.path.normpath(os.path.join(os.path.dirname(link), tgt)))
                return
            _w(ev, extra, _ap(a0))
        except Exception:
            pass
        finally:
            _busy[0] = False

    sys.addaudithook(_hook)
    _stat = os.stat

    def _traced_stat(path, *a, **k):
        r = _stat(path, *a, **k)          # a missing path raises and is not logged (absence is reproduced anyway)
        if not _busy[0] and not isinstance(path, int):
            _busy[0] = True
            try:
                _w("stat", "", _ap(path))
            except Exception:
                pass
            finally:
                _busy[0] = False
        return r
    os.stat = _traced_stat

    import glob as _g, pathlib as _pl
    _iglob0 = _g.iglob

    def _iglob(pathname, *a, **k):
        rd = k.get("root_dir")
        for x in _iglob0(pathname, *a, **k):
            try:
                _w("glob", "", _ap(os.path.join(os.fsdecode(rd), os.fsdecode(x)) if rd else x))
            except Exception:
                pass
            yield x
    _g.iglob = _iglob
    _pglob0, _prglob0 = _pl.Path.glob, _pl.Path.rglob

    def _pglob(self, *a, **k):
        for x in _pglob0(self, *a, **k):
            try:
                _w("glob", "", _ap(x))
            except Exception:
                pass
            yield x

    def _prglob(self, *a, **k):
        for x in _prglob0(self, *a, **k):
            try:
                _w("glob", "", _ap(x))
            except Exception:
                pass
            yield x
    _pl.Path.glob, _pl.Path.rglob = _pglob, _prglob
'''


# ------------------------------------------------------------------------------------------------------ helpers
def sha256(p: Path) -> str:
    h = hashlib.sha256()
    with open(p, "rb") as fh:
        for blk in iter(lambda: fh.read(1 << 20), b""):
            h.update(blk)
    return h.hexdigest()


def git_sets(repo: Path):
    """(tracked, untracked-not-ignored) path sets of the repository (read-only git commands)."""
    def ls(*args):
        p = subprocess.run(["git", "-c", "core.quotepath=off", "ls-files", "-z", *args], cwd=repo,
                           capture_output=True, check=False)
        return set(p.stdout.decode("utf-8", "surrogateescape").split("\0")) - {""} if p.returncode == 0 else set()
    return ls(), ls("-o", "--exclude-standard")


def read_kv(path: Path) -> dict:
    out = {}
    if path.is_file():
        for row in csv.reader(open(path, newline=""), delimiter="\t"):
            if len(row) >= 2 and not row[0].startswith("#") and row[0] != "key":
                out[row[0]] = row[1]
    return out


def write_kv(path: Path, items):
    with open(path, "w", newline="") as fh:
        fh.write("key\tvalue\n")
        for k, v in items:
            fh.write(f"{k}\t{v}\n")


def read_sums(path: Path) -> dict:
    """`sha256sum` format -> {relpath: sha256}"""
    out = {}
    if path.is_file():
        for line in path.read_text().splitlines():
            m = re.match(r"^([0-9a-f]{64}) [ *](.+)$", line)
            if m:
                out[m.group(2)] = m.group(1)
    return out


def write_sums(path: Path, d: dict):
    path.write_text("".join(f"{d[k]}  {k}\n" for k in sorted(d)))


def clean_env(extra: dict | None = None) -> dict:
    """the caller's environment without any ADHESOME_* override (the run must see only the tree it is given)."""
    env = {k: v for k, v in os.environ.items() if not k.startswith("ADHESOME_") and k not in ("PYTHONPATH",)}
    env.update(CUDA_VISIBLE_DEVICES="", PYTHONDONTWRITEBYTECODE="1", PYTHONHASHSEED="0", OMP_NUM_THREADS="2",
               OPENBLAS_NUM_THREADS="2", MKL_NUM_THREADS="2")
    env.update(extra or {})
    return env


def steps_of(log_text: str) -> list[str]:
    """the steps run_all.sh started, in order ('== <script> <args>' lines; tests line included)."""
    out = []
    for line in log_text.splitlines():
        m = re.match(r"^== (\S+)(.*)$", line)
        if m:
            out.append((m.group(1) + m.group(2)).strip())
    return out


# ------------------------------------------------------------------------------------------------- closure
class Closure:
    def __init__(self, root: Path, out: Path):
        self.root, self.out = str(root), str(out)
        self.how: dict[str, set] = {}       # logical relpath -> {read, stat, glob, listdir, copy}
        self.written: set[str] = set()      # relpaths below root written by the run (must be empty)
        self.rev = self._reverse_links()
        self._cache: dict[str, str | None] = {}
        self.links: dict[str, str] = {}     # symlinks created during the run (link -> absolute target)

    def _reverse_links(self):
        """realpath of every symlink below root (not descending into links) -> its logical path."""
        rev = {}
        for dp, dns, fns in os.walk(self.root):
            if dp == self.out or dp.startswith(self.out + "/"):
                dns[:] = []
                continue
            for n in dns + fns:
                p = os.path.join(dp, n)
                if os.path.islink(p):
                    rev[os.path.realpath(p)] = p
            dns[:] = [d for d in dns if not os.path.islink(os.path.join(dp, d)) and d not in ("__pycache__", ".git")]
        return rev

    def _inside(self, p, base):
        return p == base or p.startswith(base + "/")

    def logical(self, p: str):
        """logical path below root for a traced path, or None (outside, or an output of the run)."""
        if p not in self._cache:
            self._cache[p] = self._logical(p)
        return self._cache[p]

    def _logical(self, p: str):
        for _ in range(64):
            if self._inside(p, self.root) and not self._inside(p, self.out):
                return p
            parts = p.split("/")
            hop = None
            for i in range(2, len(parts) + 1):
                pre = "/".join(parts[:i])
                tgt = self.links.get(pre)
                if tgt is None and os.path.islink(pre):
                    tgt = os.path.normpath(os.path.join(os.path.dirname(pre), os.readlink(pre)))
                if tgt is not None:
                    hop = tgt + ("/" + "/".join(parts[i:]) if i < len(parts) else "")
                    break
            if hop is not None:
                p = hop
                continue
            best = max((r for r in self.rev if self._inside(p, r)), key=len, default=None)
            if best is not None:
                return self.rev[best] + p[len(best):]
            return None
        return None

    def add_trace(self, log: Path):
        for line in open(log, encoding="utf-8", errors="surrogateescape"):
            f = line.rstrip("\n").split("\t")
            if len(f) == 4 and f[1] == "os.symlink":
                self.links[f[2]] = f[3]
        for line in open(log, encoding="utf-8", errors="surrogateescape"):
            f = line.rstrip("\n").split("\t")
            if len(f) != 4:
                continue
            _, ev, extra, p = f
            if ev == "open" and extra == "W":
                q = p if (self._inside(p, self.root) and not self._inside(p, self.out)) else None
                if q is not None:
                    self.written.add(os.path.relpath(q, self.root))
                continue
            kind = {"open": "read", "stat": "stat", "glob": "glob", "os.listdir": "listdir", "os.scandir": "listdir",
                    "shutil.copyfile": "copy"}.get(ev)
            if kind is None:
                continue
            q = self.logical(p)
            if q is None:
                continue
            rel = os.path.relpath(q, self.root)
            if rel == "." or rel.startswith("../"):
                continue
            self.how.setdefault(rel, set()).add(kind)

    def entries(self):
        """(files, dirs): relpaths of regular files and of directories in the closure."""
        files, dirs = {}, set()
        for rel, how in self.how.items():
            parts = rel.split("/")
            if "__pycache__" in parts or rel.endswith((".pyc", ".pyo")) or ".git" in parts:
                continue
            p = os.path.join(self.root, rel)
            if os.path.isfile(p):
                files[rel] = how
            elif os.path.isdir(p):
                dirs.add(rel)
        return files, dirs


# ----------------------------------------------------------------------------------------------------- pack
def pack(root: Path, files: list[str], dirs: list[str], dest: Path) -> tuple[int, str]:
    """deterministic tar.xz (sorted, uid/gid 0, mode 644/755, original mtime) -> (bytes, sha256)."""
    dest.parent.mkdir(parents=True, exist_ok=True)
    tmp = dest.with_name(dest.name + ".part")
    alldirs = set(dirs)
    for f in files:
        d = os.path.dirname(f)
        while d:
            alldirs.add(d)
            d = os.path.dirname(d)
    with tarfile.open(tmp, "w:xz", preset=6, format=tarfile.PAX_FORMAT) as tar:
        for d in sorted(alldirs):
            ti = tarfile.TarInfo(d)
            ti.type, ti.mode, ti.mtime = tarfile.DIRTYPE, 0o755, 0
            ti.uid = ti.gid = 0
            ti.uname = ti.gname = ""
            tar.addfile(ti)
        for f in sorted(files):
            p = root / f
            st = os.stat(p)
            ti = tarfile.TarInfo(f)
            ti.size, ti.mode, ti.mtime = st.st_size, 0o644, int(st.st_mtime)
            ti.uid = ti.gid = 0
            ti.uname = ti.gname = ""
            with open(p, "rb") as fh:
                tar.addfile(ti, fh)
    os.replace(tmp, dest)
    return dest.stat().st_size, sha256(dest)


def read_dirs() -> list[str]:
    p = SMOKE / "CLOSURE.tsv"
    if not p.is_file():
        return []
    return [r["path"] for r in csv.DictReader(open(p, newline=""), delimiter="\t") if r["class"].startswith("dir")]


# -------------------------------------------------------------------------------------------------- commands
def cmd_cut(a) -> int:
    root = Path(a.source_root).resolve()
    bundle = Path(a.bundle) if os.path.isabs(a.bundle) else REPO / a.bundle
    tracked, cand = git_sets(REPO)
    work = Path(tempfile.mkdtemp(prefix="adhesome_smoke_cut_", dir=a.tmp))
    try:
        (work / "tracer").mkdir()
        (work / "tracer" / "sitecustomize.py").write_text(TRACER)
        out, log, trace = work / "out", work / "run.log", work / "trace.tsv"
        env = clean_env({"PYTHONPATH": str(work / "tracer"), "ADH_TRACE_LOG": str(trace)})
        cmd = [c.replace("{out}", str(out)) for c in RUN_CMD]
        print(f"[cut] module 11 on {root} (traced) -> {out}", file=sys.stderr)
        t0 = time.time()
        with open(log, "w") as lf:
            rc = subprocess.run(cmd, cwd=root, env=env, stdout=lf, stderr=subprocess.STDOUT).returncode
        wall = time.time() - t0
        text = log.read_text(errors="replace")
        steps = steps_of(text)
        print(f"[cut] exit {rc} after {wall:.0f} s; last step: {steps[-1] if steps else '-'}", file=sys.stderr)
        if not (out / "key_numbers.tsv").is_file():
            print(text[-4000:], file=sys.stderr)
            print("[cut] no key_numbers.tsv: module 11 did not get far enough; nothing written", file=sys.stderr)
            return 1
        cl = Closure(root, out)
        cl.add_trace(trace)
        if cl.written:
            print(f"[cut] REFUSED: the run wrote into the source tree: {sorted(cl.written)[:10]}", file=sys.stderr)
            return 1
        files, dirs = cl.entries()
        code, inputs, rows = {}, {}, []
        for rel in sorted(files):
            if rel in NEVER_PACK:
                rows.append((rel, os.path.getsize(root / rel), "", "excluded (machine-specific)", "-", ",".join(sorted(files[rel]))))
                continue
            gitc = "tracked" if rel in tracked else ("candidate" if rel in cand else "ignored-or-absent")
            h = sha256(root / rel)
            is_code = rel.startswith(CODE_PREFIX) and not is_doc(rel) and gitc != "ignored-or-absent"
            (code if is_code else inputs)[rel] = h
            rows.append((rel, os.path.getsize(root / rel), h, "code (from the clone)" if is_code else "input (bundle)",
                         gitc, ",".join(sorted(files[rel]))))
        in_dirs = sorted(d for d in dirs if not d.startswith(CODE_PREFIX.rstrip("/")))
        raw = sum(os.path.getsize(root / f) for f in inputs)
        print(f"[cut] closure: {len(files)} files ({len(inputs)} inputs, {raw / 1e6:.1f} MB; {len(code)} code), "
              f"{len(dirs)} directories", file=sys.stderr)

        # stage tests/smoke content
        stage = work / "smoke"
        (stage / "expected").mkdir(parents=True)
        write_sums(stage / "MANIFEST.sha256", inputs)
        write_sums(stage / "CODE.sha256", code)
        with open(stage / "CLOSURE.tsv", "w", newline="") as fh:
            fh.write("path\tbytes\tsha256\tclass\tgit\taccess\n")
            for r in rows:
                fh.write("\t".join(str(x) for x in r) + "\n")
            for d in in_dirs:
                fh.write(f"{d}\t\t\tdir (bundle)\t-\t{','.join(sorted(cl.how.get(d, ())))}\n")
        shutil.copyfile(out / "key_numbers.tsv", stage / "expected" / "key_numbers.tsv")
        exp = {}
        for name in EXPECTED_OUTPUTS:
            if (out / name).is_file():
                exp[name] = sha256(out / name)
        write_sums(stage / "expected" / "outputs.sha256", exp)
        write_kv(stage / "expected" / "outcome.tsv", [
            ("run_all_exit", rc),
            ("last_step", steps[-1] if steps else ""),
            ("n_steps", len(steps)),
            ("n_key_numbers", sum(1 for _ in open(out / "key_numbers.tsv")) - 1),
        ] + ([("note", a.outcome_note or f"module 11 stopped at its last step with exit {rc} in the cut run as well")]
             if rc != 0 else []))
        print(f"[cut] packing {len(inputs)} files into {bundle} (xz -6, one thread) ...", file=sys.stderr)
        t1 = time.time()
        nbytes, bsha = pack(root, list(inputs), in_dirs, bundle)
        print(f"[cut] archive {nbytes / 1e6:.1f} MB, sha256 {bsha[:16]}..., {time.time() - t1:.0f} s", file=sys.stderr)
        head = subprocess.run(["git", "rev-parse", "--short", "HEAD"], cwd=REPO, capture_output=True, text=True).stdout.strip()
        try:
            import json
            frz_id = json.loads((root / "config" / "frozen" / "VERSION").read_text()).get("freeze_id") or "unknown"
        except (OSError, ValueError):
            frz_id = "unknown"
        write_kv(stage / "BUNDLE.tsv", [
            ("archive", bundle.name),
            ("default_location", os.path.relpath(bundle, REPO) if str(bundle).startswith(str(REPO) + "/") else bundle.name),
            ("archive_bytes", nbytes),
            ("archive_sha256", bsha),
            ("n_input_files", len(inputs)),
            ("input_bytes_uncompressed", raw),
            ("n_input_dirs", len(in_dirs)),
            ("n_code_files", len(code)),
            ("cut_source", a.source_label or ("working tree" if root == REPO else root.name)),
            ("cut_git_head", head or "unknown"),
            ("cut_freeze", frz_id),
            ("cut_date", dt.datetime.now().astimezone().isoformat(timespec="seconds")),
            ("cut_python", sys.version.split()[0]),
            ("cut_run_exit", rc),
            ("cut_run_seconds", f"{wall:.0f}"),
            ("command", " ".join(RUN_CMD).replace("{out}", "<empty temp dir>")),
        ])
        if a.no_verify:
            print("[cut] --no-verify: tests/smoke NOT updated", file=sys.stderr)
            print(f"[cut] staged in {stage}", file=sys.stderr)
            a.keep = True
            return 0
        print("[cut] verifying the new bundle with tests/smoke/run_smoke.sh (staged copy) ...", file=sys.stderr)
        venv = dict(os.environ, ADHESOME_SMOKE_DIR=str(stage), ADHESOME_SMOKE_BUNDLE=str(bundle))
        v = subprocess.run(["bash", str(SMOKE / "run_smoke.sh")], cwd=REPO, env=venv)
        if v.returncode != 0:
            print(f"[cut] verification FAILED (exit {v.returncode}); tests/smoke NOT updated; staged in {stage}",
                  file=sys.stderr)
            a.keep = True
            return 1
        for name in ("MANIFEST.sha256", "CODE.sha256", "CLOSURE.tsv", "BUNDLE.tsv"):
            shutil.copyfile(stage / name, SMOKE / name)
        (SMOKE / "expected").mkdir(exist_ok=True)
        for f in (stage / "expected").iterdir():
            shutil.copyfile(f, SMOKE / "expected" / f.name)
        print(f"[cut] tests/smoke updated; bundle {bundle} ({nbytes / 1e6:.1f} MB)", file=sys.stderr)
        return 0
    finally:
        if a.keep:
            print(f"[cut] work directory kept: {work}", file=sys.stderr)
        else:
            shutil.rmtree(work, ignore_errors=True)


def cmd_pack_only(a) -> int:
    root = Path(a.source_root).resolve()
    bundle = Path(a.bundle) if os.path.isabs(a.bundle) else REPO / a.bundle
    man = read_sums(SMOKE / "MANIFEST.sha256")
    info = read_kv(SMOKE / "BUNDLE.tsv")
    if not man:
        print("no tests/smoke/MANIFEST.sha256", file=sys.stderr)
        return 2
    bad = []
    for rel, h in sorted(man.items()):
        p = root / rel
        if not p.is_file():
            bad.append(f"MISSING  {rel}")
        elif sha256(p) != h:
            bad.append(f"CHANGED  {rel}")
    if bad:
        print(f"[pack-only] {len(bad)} of {len(man)} bundle inputs in {root} differ from tests/smoke/MANIFEST.sha256:",
              file=sys.stderr)
        for b in bad[:30]:
            print("  " + b, file=sys.stderr)
        print("[pack-only] the inputs changed since the cut: re-cut with `make smoke-bundle` (new expected values)",
              file=sys.stderr)
        return 1
    nbytes, bsha = pack(root, list(man), read_dirs(), bundle)
    ok = bsha == info.get("archive_sha256")
    print(f"[pack-only] {bundle}: {nbytes / 1e6:.1f} MB, sha256 {bsha[:16]}... "
          f"({'identical to' if ok else 'DIFFERENT from'} BUNDLE.tsv archive_sha256)", file=sys.stderr)
    if not ok:
        print("[pack-only] note: the archive bytes differ (e.g. file mtimes or directory entries); the smoke run "
              "verifies every file against MANIFEST.sha256 and accepts it with ADHESOME_SMOKE_ACCEPT_REPACK=1",
              file=sys.stderr)
    return 0


ABS_RE = re.compile(r"(?<![\w.])/(?:home|media|mnt|tmp|Users|scratch)/")


def check() -> list[str]:
    """consistency of tests/smoke (used by tests/v2/test_smoke_bundle.py)."""
    errs = []
    man, code = read_sums(SMOKE / "MANIFEST.sha256"), read_sums(SMOKE / "CODE.sha256")
    info = read_kv(SMOKE / "BUNDLE.tsv")
    exp_o = read_sums(SMOKE / "expected" / "outputs.sha256")
    outc = read_kv(SMOKE / "expected" / "outcome.tsv")
    for name, d in (("MANIFEST.sha256", man), ("CODE.sha256", code), ("expected/outputs.sha256", exp_o)):
        if not d:
            errs.append(f"{name}: empty or missing")
    for rel in list(man) + list(code):
        if rel.startswith("/") or ".." in rel.split("/"):
            errs.append(f"not a relative path: {rel}")
    if set(man) & set(code):
        errs.append("files listed both as input and as code")
    if any(not r.startswith(CODE_PREFIX) for r in code):
        errs.append("CODE.sha256 lists a file outside workflow/")
    if NEVER_PACK & set(man):
        errs.append("a machine-specific file is in the bundle")
    rows = list(csv.DictReader(open(SMOKE / "CLOSURE.tsv"), delimiter="\t")) if (SMOKE / "CLOSURE.tsv").is_file() else []
    ins = {r["path"]: r["sha256"] for r in rows if r["class"].startswith("input")}
    cds = {r["path"]: r["sha256"] for r in rows if r["class"].startswith("code")}
    if ins != man:
        errs.append("CLOSURE.tsv inputs != MANIFEST.sha256")
    if cds != code:
        errs.append("CLOSURE.tsv code != CODE.sha256")
    try:
        if int(info.get("n_input_files", -1)) != len(man):
            errs.append("BUNDLE.tsv n_input_files != MANIFEST.sha256 rows")
        if int(info.get("input_bytes_uncompressed", -1)) != sum(int(r["bytes"]) for r in rows if r["path"] in man):
            errs.append("BUNDLE.tsv input_bytes_uncompressed != sum of CLOSURE.tsv bytes")
    except ValueError:
        errs.append("BUNDLE.tsv: non-integer counts")
    if not re.fullmatch(r"[0-9a-f]{64}", info.get("archive_sha256", "")):
        errs.append("BUNDLE.tsv: archive_sha256 missing")
    kn = SMOKE / "expected" / "key_numbers.tsv"
    if not kn.is_file():
        errs.append("expected/key_numbers.tsv missing")
    else:
        kr = list(csv.DictReader(open(kn, newline=""), delimiter="\t"))
        names = [r.get("name") for r in kr]
        if not kr or "value" not in kr[0]:
            errs.append("expected/key_numbers.tsv: no name/value columns")
        if len(names) != len(set(names)):
            errs.append("expected/key_numbers.tsv: duplicate key names")
        if str(len(kr)) != outc.get("n_key_numbers"):
            errs.append("expected/outcome.tsv n_key_numbers != rows of expected/key_numbers.tsv")
    if "run_all_exit" not in outc or "last_step" not in outc:
        errs.append("expected/outcome.tsv incomplete")
    for f in sorted(SMOKE.rglob("*")):
        if f.is_file() and f.suffix in (".tsv", ".sha256", ".sh", ".py", ".md") and f.stat().st_size < 5_000_000:
            for i, line in enumerate(f.read_text(errors="replace").splitlines(), 1):
                if ABS_RE.search(line):
                    errs.append(f"absolute path in {f.relative_to(REPO)}:{i}")
                    break
    return errs


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--source-root", default=str(REPO), help="tree to run module 11 on / pack from (default: this repo)")
    ap.add_argument("--source-label", default="", help="free text recorded as cut_source in BUNDLE.tsv")
    ap.add_argument("--bundle", default=os.environ.get("ADHESOME_SMOKE_BUNDLE") or DEFAULT_BUNDLE,
                    help=f"archive path (default {DEFAULT_BUNDLE}, relative to the repository; git-ignored)")
    ap.add_argument("--tmp", default=None, help="parent of the temporary work directory (default: system temp)")
    ap.add_argument("--pack-only", action="store_true", help="re-pack from SOURCE_ROOT per tests/smoke/MANIFEST.sha256")
    ap.add_argument("--check", action="store_true", help="consistency of tests/smoke only")
    ap.add_argument("--no-verify", action="store_true", help="cut without the verification run (tests/smoke untouched)")
    ap.add_argument("--keep", action="store_true", help="keep the temporary work directory")
    ap.add_argument("--outcome-note", default="", help="explanation recorded when the cut run exits non-zero")
    a = ap.parse_args(argv)
    if a.check:
        errs = check()
        for e in errs:
            print(e)
        print(f"tests/smoke: {'OK' if not errs else str(len(errs)) + ' problem(s)'}")
        return 1 if errs else 0
    if a.pack_only:
        return cmd_pack_only(a)
    return cmd_cut(a)


if __name__ == "__main__":
    sys.exit(main())
