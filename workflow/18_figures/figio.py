"""figio: the ONE inputs-registry loader of the figure and table scripts (CONTRIBUTING.md section 3).

    import sys; from pathlib import Path; HERE = Path(__file__).resolve().parent; sys.path.insert(0, str(HERE))
    import figio
    df = figio.load("logical_name")          # DataFrame; path, required columns and freshness checked
    p  = figio.path("logical_name")          # same checks, for non-tabular inputs (Newick, FASTA, JSON, text)
    ps = figio.paths("logical_name")         # kind=glob: every matching file, each checked
    out = figio.outdir()                     # figures/final or figures/draft (table_outdir(): tables or tables/draft)
    figio.report("Fig2")                     # figures/status/Fig2.json (FINAL / DRAFT + reasons + input checksums)
    if __name__ == "__main__": figio.main_guard(main, "Fig2")   # exit 3 PENDING, 4 STALE, 1 ERROR

Registry: workflow/18_figures/inputs.tsv (tab-separated; '#' lines are comments), columns
    name | path | kind | required_columns | depends_on_freeze | not_before | producer | status | used_by | note
Freshness (a file that fails one of these is STALE):
  * not_before set and file mtime < not_before (naive times are local time);
  * depends_on_freeze = 1 and file mtime < `created` of the current freeze (config/frozen/VERSION), or the table has a
    `freeze_id` column holding any value other than the current freeze id;
  * derived table (producer starts with "derive/"): older than its producing script or than any registry input named
    in its note as `from=<name1>,<name2>`, or any such input is itself stale (transitively).
Missing path / missing file / missing required columns / unregistered name -> PendingInput.
FIG_DRAFT=1: a StaleInput is not raised; the input loads, a warning goes to stderr, and the product goes to draft.

Final versus draft: outdir() is figures/final only if every input loaded in this process was fresh AND (no loaded
input depends on the freeze OR the current freeze id equals `final_freeze_id` of build_config.tsv).

Test-only overrides: FIG_REPO=<dir> (another repository root with the same layout); FIG_BUILD_ID (name of the
figures/superseded/<id>/ folder, set by build_all.sh so one build moves into one folder).

Command line:
    python figio.py --check [--draft]   one line per registry row (READY / STALE / PENDING + reason), summary per product
    python figio.py --row NAME          details of one row, including the columns found
    python figio.py --supersede ID      move the export files of product ID out of final/ and draft/
"""
from __future__ import annotations

import argparse
import glob as _glob
import hashlib
import csv
import json
import os
import re
import shlex
import shutil
import sys
import traceback
from datetime import datetime, timezone
from pathlib import Path

import pandas as pd

HERE = Path(__file__).resolve().parent
REPO = Path(os.environ["FIG_REPO"]).resolve() if os.environ.get("FIG_REPO") else HERE.parents[1]

REGISTRY_COLUMNS = ["name", "path", "kind", "required_columns", "depends_on_freeze", "not_before", "producer",
                    "status", "used_by", "note"]
KINDS = ("tsv", "csv", "newick", "fasta", "json", "text", "glob")
TABULAR = ("tsv", "csv")
EXIT_OK, EXIT_ERROR, EXIT_PENDING, EXIT_STALE = 0, 1, 3, 4
READ_BASED_PREFIX = "results/read_based/"     # inputs of the reads/locus team: gate require_report(READ_BASED_TEAM)
READ_BASED_TEAM = "reads_locus"
FROM_RE = re.compile(r"(?:^|[\s;,(])from=([A-Za-z0-9_]+(?:\s*,\s*[A-Za-z0-9_]+)*)")
# read_csv keywords that change how the header is parsed (passed on to the header check); all others are not
_HEADER_KW = ("sep", "delimiter", "comment", "skiprows", "header", "names", "encoding", "compression", "quoting",
              "quotechar", "escapechar", "engine", "skip_blank_lines", "doublequote", "lineterminator")


class FigioError(Exception):
    """base class of figio errors"""


class PendingInput(FigioError):
    """an input that does not exist yet (no path, file missing, required columns missing, not registered)"""

    def __init__(self, name: str, reason: str):
        super().__init__(f"{name}: {reason}")
        self.name, self.reason = name, reason


class StaleInput(FigioError):
    """an input that exists but is older than its freshness rule allows"""

    def __init__(self, name: str, reason: str):
        super().__init__(f"{name}: {reason}")
        self.name, self.reason = name, reason


class RegistryError(FigioError):
    """inputs.tsv / build_config.tsv / the freeze record is malformed"""


# --------------------------------------------------------------------------------------------- state of the process
_USED: list[dict] = []
_NOTES: list[str] = []
_DRAFT_REASONS: list[str] = []
_OUTDIRS_GIVEN: dict[str, str] = {}      # "figure"/"table" -> status implied when outdir() was called
_REPORTED: set[str] = set()
_GATES: list[dict] = []                  # team-report gates checked (require_report)
_CACHE: dict = {}


def reset() -> None:
    """forget every input loaded in this process (tests; a script never needs it)"""
    _USED.clear(); _NOTES.clear(); _DRAFT_REASONS.clear(); _OUTDIRS_GIVEN.clear(); _REPORTED.clear(); _CACHE.clear()
    _GATES.clear()


def _repo() -> Path:
    return Path(REPO)


# ------------------------------------------------------------------------------------------ the set map (key -> id)
def set_map_path() -> Path:
    """figures/FIGURE_SET_FINAL.tsv: the binding map of product keys to current ids (DECLUTTER.md)"""
    return _repo() / "figures" / "FIGURE_SET_FINAL.tsv"


def set_map() -> dict[str, dict]:
    """{key: row} of FIGURE_SET_FINAL.tsv (re-read when the file changes)"""
    p = set_map_path()
    if not p.exists():
        raise RegistryError(f"{rel(p)} does not exist: product ids come from it")
    mt = p.stat().st_mtime
    if _CACHE.get("set_map_mtime") != mt:
        with open(p, newline="", encoding="utf-8") as fh:
            rows = [r for r in csv.DictReader((ln for ln in fh if not ln.startswith("#")), delimiter="\t")
                    if (r.get("key") or "").strip()]
        out = {}
        for r in rows:
            k = r["key"].strip()
            if k in out and out[k].get("new_id", "").strip() != r.get("new_id", "").strip():
                raise RegistryError(f"{rel(p)}: key {k!r} has two ids")
            out[k] = r
        _CACHE["set_map"], _CACHE["set_map_mtime"] = out, mt
    return _CACHE["set_map"]


def product_id(key: str) -> str:
    """current product id of a stable key ('design' -> 'Fig1', 's_material' -> 'FigS1', 'graphical_abstract' ->
    'GraphicalAbstract'); every script takes its id from here (FIG_KEY = "<key>"; FIG_ID = figio.product_id(FIG_KEY))"""
    m = set_map()
    if key not in m:
        raise RegistryError(f"key {key!r} is not in {rel(set_map_path())}")
    pid = (m[key].get("new_id") or "").strip().replace(" ", "")
    if not pid:
        raise RegistryError(f"key {key!r} has no new_id in {rel(set_map_path())}")
    return pid


def product_key(pid: str) -> str:
    """stable key of a current product id ('Fig1' -> 'design'); RegistryError if the id is not in the map"""
    pid = str(pid).strip().replace(" ", "")
    for k, r in set_map().items():
        if (r.get("new_id") or "").strip().replace(" ", "") == pid:
            return k
    raise RegistryError(f"id {pid!r} is not in {rel(set_map_path())}")


def figdir() -> Path:
    """workflow/18_figures of the repository (registry, manifests, scripts, derive/)"""
    return _repo() / "workflow" / "18_figures"


def rel(p) -> str:
    """path relative to REPO when inside it"""
    p = Path(p)
    try:
        return str(p.resolve().relative_to(_repo().resolve()))
    except ValueError:
        return str(p)


def now_iso() -> str:
    return datetime.now().astimezone().isoformat(timespec="seconds")


def draft_mode() -> bool:
    return os.environ.get("FIG_DRAFT", "").strip().lower() in ("1", "true", "yes", "on")


def note(text: str) -> None:
    """add a free-text note to the status record of the product (for example: which wording checker ran)"""
    if text not in _NOTES:
        _NOTES.append(text)


def mark_draft(reason: str) -> None:
    """force the product of this process to draft (for example: wording violations accepted with strict=False)"""
    if reason not in _DRAFT_REASONS:
        _DRAFT_REASONS.append(reason)


# --------------------------------------------------------------------------------------------- times and checksums
def _mtime(p: Path) -> datetime:
    return datetime.fromtimestamp(p.stat().st_mtime, tz=timezone.utc)


def parse_time(s: str) -> datetime:
    """ISO-8601; a naive time (or a bare date) is local time; returned aware"""
    s = s.strip()
    try:
        t = datetime.fromisoformat(s)
    except ValueError as e:
        raise RegistryError(f"not an ISO-8601 time: {s!r}") from e
    if t.tzinfo is None:
        t = t.astimezone()          # naive -> interpreted as local time
    return t


def _fmt_time(t: datetime) -> str:
    return t.astimezone().isoformat(timespec="seconds")


def sha256(p: Path) -> str:
    st = p.stat()
    key = ("sha", str(p), st.st_size, st.st_mtime_ns)
    if key not in _CACHE:
        h = hashlib.sha256()
        with open(p, "rb") as fh:
            for blk in iter(lambda: fh.read(1 << 20), b""):
                h.update(blk)
        _CACHE[key] = h.hexdigest()
    return _CACHE[key]


# --------------------------------------------------------------------------------------------- configuration
def _config_file(name: str) -> Path:
    p = figdir() / name
    return p if p.exists() else HERE / name


def build_config() -> dict:
    """key/value pairs of build_config.tsv ('#' lines are comments)"""
    p = _config_file("build_config.tsv")
    if not p.exists():
        raise RegistryError(f"{rel(p)} missing")
    out = {}
    for ln in p.read_text(encoding="utf-8").splitlines():
        if not ln.strip() or ln.lstrip().startswith("#"):
            continue
        parts = ln.split("\t")
        if parts[0] == "key":
            continue
        if len(parts) < 2:
            raise RegistryError(f"{rel(p)}: line without a tab-separated value: {ln!r}")
        out[parts[0].strip()] = parts[1].strip()
    return out


def final_freeze_id() -> str:
    v = build_config().get("final_freeze_id", "")
    if not v:
        raise RegistryError("build_config.tsv has no final_freeze_id")
    return v


def profile() -> str:
    """journal profile for the validator; same resolution as figstyle.use(): env FIG_PROFILE, else build_config.tsv"""
    return os.environ.get("FIG_PROFILE", "").strip() or build_config().get("profile", "plos")


def frozen_dir() -> Path:
    return _repo() / "config" / "frozen"


def current_freeze() -> dict:
    """dict(id, created) of the current membership freeze (config/frozen/VERSION).
    In the real repository the record is read through workflow/lib/family_membership.py, which also verifies the
    frozen tables against SHA256SUMS; with FIG_REPO (tests) VERSION is read directly."""
    d = frozen_dir()
    lib = _repo() / "workflow" / "lib"
    if (lib / "family_membership.py").exists() and not os.environ.get("FIG_REPO"):
        if str(lib) not in sys.path:
            sys.path.insert(0, str(lib))
        import family_membership as fm   # noqa: E402  (the one membership loader)
        if Path(fm.frozen_dir()).resolve() == d.resolve():
            prov = fm.provenance()
            return dict(id=prov["freeze_id"], created=prov["created"])
    p = d / "VERSION"
    if not p.exists():
        raise RegistryError(f"{rel(p)} missing: no membership freeze")
    st = p.stat()
    key = ("freeze", str(p), st.st_mtime_ns, st.st_size)
    if key not in _CACHE:
        v = json.loads(p.read_text(encoding="utf-8"))
        if "freeze_id" not in v or "created" not in v:
            raise RegistryError(f"{rel(p)} lacks freeze_id or created")
        _CACHE[key] = dict(id=v["freeze_id"], created=v["created"])
    return dict(_CACHE[key])


# --------------------------------------------------------------------------------------------- registry
def registry_path() -> Path:
    return figdir() / "inputs.tsv"


def _read_registry() -> tuple[dict, list[str]]:
    """rows by name, and the list of problems found in the registry (not raised here)"""
    p = registry_path()
    if not p.exists():
        return {}, [f"registry {rel(p)} not found"]
    st = p.stat()
    key = ("registry", str(p), st.st_mtime_ns, st.st_size)
    if key in _CACHE:
        return _CACHE[key]
    rows, problems, header = {}, [], None
    for i, ln in enumerate(p.read_text(encoding="utf-8").splitlines(), 1):
        if not ln.strip() or ln.startswith("#"):
            continue
        f = ln.split("\t")
        if header is None:
            header = [c.strip() for c in f]
            miss = [c for c in REGISTRY_COLUMNS if c not in header]
            if miss:
                problems.append(f"{rel(p)}: header lacks columns {miss}; found {header}")
            continue
        f = f + [""] * (len(header) - len(f))
        r = {c: (f[header.index(c)].strip() if c in header else "") for c in REGISTRY_COLUMNS}
        r["_line"] = i
        n = r["name"]
        bad = []
        if not n:
            problems.append(f"line {i}: empty name"); continue
        if not re.fullmatch(r"[a-z0-9_]+", n):
            bad.append("name is not snake_case")
        if n in rows:
            problems.append(f"line {i}: duplicate name {n!r} (first on line {rows[n]['_line']})"); continue
        if r["kind"] not in KINDS:
            bad.append(f"kind {r['kind']!r} not in {KINDS}")
        if r["depends_on_freeze"] not in ("", "0", "1"):
            bad.append(f"depends_on_freeze {r['depends_on_freeze']!r} is not 0/1")
        if r["not_before"]:
            try:
                parse_time(r["not_before"])
            except RegistryError as e:
                bad.append(str(e))
        if r["kind"] != "glob" and any(ch in r["path"] for ch in "*?["):
            bad.append("path contains a glob but kind is not glob")
        if r["producer"].startswith("derive/") and not derived_sources(r):
            bad.append("derived table without from=<name,...> in its note")
        r["_problems"] = bad
        problems += [f"{n}: {b}" for b in bad]
        rows[n] = r
    _CACHE[key] = (rows, problems)
    return rows, problems


def registry() -> dict:
    """rows of inputs.tsv by name (dicts of the registry columns)"""
    return {k: {c: v[c] for c in REGISTRY_COLUMNS} for k, v in _read_registry()[0].items()}


def derived_sources(row: dict) -> list[str]:
    m = FROM_RE.search(row.get("note", "") or "")
    return [s.strip() for s in m.group(1).split(",") if s.strip()] if m else []


def is_derived(row: dict) -> bool:
    return (row.get("producer", "") or "").startswith("derive/")


def producer_script(row: dict) -> Path | None:
    if not is_derived(row):
        return None
    return figdir() / shlex.split(row["producer"])[0]


def _row(name: str) -> dict:
    rows, problems = _read_registry()
    if name not in rows:
        if not registry_path().exists():
            raise PendingInput(name, f"registry {rel(registry_path())} not found")
        raise PendingInput(name, f"not registered in {rel(registry_path())}")
    r = rows[name]
    if r["_problems"]:
        raise RegistryError(f"registry row {name!r} (line {r['_line']}): " + "; ".join(r["_problems"]))
    return r


# --------------------------------------------------------------------------------------------- checks
def _header_kwargs(kind: str, kw: dict) -> dict:
    out = {k: v for k, v in kw.items() if k in _HEADER_KW}
    if "sep" not in out and "delimiter" not in out:
        out["sep"] = "\t" if kind == "tsv" else ","
    return out


def _columns_and_freeze_ids(p: Path, kind: str, kw: dict) -> tuple[list[str], list[str]]:
    st = p.stat()
    hk = _header_kwargs(kind, kw)
    key = ("cols", str(p), st.st_mtime_ns, st.st_size, repr(sorted(hk.items())))
    if key not in _CACHE:
        cols = [str(c) for c in pd.read_csv(p, nrows=0, **hk).columns]
        fids: list[str] = []
        if "freeze_id" in cols:
            s = pd.read_csv(p, usecols=["freeze_id"], dtype=str, keep_default_na=False, **hk)["freeze_id"]
            fids = sorted({str(v).strip() for v in s.tolist() if str(v).strip()})
        _CACHE[key] = (cols, fids)
    return _CACHE[key]


def _files(r: dict) -> list[Path]:
    name = r["name"]
    if not r["path"]:
        raise PendingInput(name, "no path in the registry yet" + (f" (producer: {r['producer']})" if r["producer"] else ""))
    if r["kind"] == "glob":
        hits = sorted(Path(h) for h in _glob.glob(str(_repo() / r["path"]), recursive=True) if Path(h).is_file())
        if not hits:
            raise PendingInput(name, f"no file matches {r['path']}" + (f" (producer: {r['producer']})" if r["producer"] else ""))
        return hits
    p = _repo() / r["path"]
    if not p.exists():
        raise PendingInput(name, f"file {r['path']} not found" + (f" (producer: {r['producer']})" if r["producer"] else ""))
    if not p.is_file():
        raise PendingInput(name, f"{r['path']} is not a file")
    return [p]


def _check(name: str, kw: dict | None = None, _visiting: tuple = ()) -> dict:
    """all checks of one registry row; raises PendingInput / RegistryError; returns stale reasons (not raised)"""
    if name in _visiting:
        raise RegistryError(f"derived-table cycle: {' -> '.join(_visiting + (name,))}")
    kw = kw or {}
    r = _row(name)
    files = _files(r)
    stale: list[str] = []
    columns: list[str] = []
    freeze_dep = r["depends_on_freeze"] == "1"
    # required columns and freeze_id column (tabular kinds)
    if r["kind"] in TABULAR:
        try:
            columns, fids = _columns_and_freeze_ids(files[0], r["kind"], kw)
        except Exception as e:      # unreadable / empty file: it does not exist as a table yet
            raise PendingInput(name, f"{r['path']} cannot be read as {r['kind']}: {type(e).__name__}: {e}") from e
        req = [c.strip() for c in r["required_columns"].split(",") if c.strip()]
        miss = [c for c in req if c not in columns]
        if miss:
            raise PendingInput(name, f"{r['path']} lacks required columns {miss}; columns found: {columns}")
        if freeze_dep and fids:
            cur = current_freeze()["id"]
            other = [f for f in fids if f != cur]
            if other:
                stale.append(f"freeze_id column holds {fids}, current freeze is {cur}")
    # not_before
    if r["not_before"]:
        nb = parse_time(r["not_before"])
        for f in files:
            if _mtime(f) < nb:
                stale.append(f"{rel(f)} modified {_fmt_time(_mtime(f))}, older than not_before {_fmt_time(nb)}")
    # membership freeze
    if freeze_dep:
        fr = current_freeze()
        created = parse_time(fr["created"])
        for f in files:
            if _mtime(f) < created:
                stale.append(f"{rel(f)} modified {_fmt_time(_mtime(f))}, older than freeze {fr['id']} "
                             f"(created {fr['created']})")
    # derived tables
    sources = []
    if is_derived(r):
        scr = producer_script(r)
        rerun = f"re-run {rel(scr)}" if scr else "re-run its derive script"
        newest_out = min(_mtime(f) for f in files)
        if scr is not None and scr.exists() and _mtime(scr) > newest_out:
            stale.append(f"derived table is older than its script {rel(scr)}; {rerun}")
        for s in derived_sources(r):
            try:
                sc = _check(s, None, _visiting + (name,))
            except PendingInput as e:
                raise PendingInput(name, f"source {s} of this derived table is pending ({e.reason})") from e
            sources.append(s)
            freeze_dep = freeze_dep or sc["depends_on_freeze"]
            for sf in sc["files"]:
                if _mtime(sf) > newest_out:
                    stale.append(f"derived table is older than its source {s} ({rel(sf)}); {rerun}")
            if sc["stale"]:
                stale.append(f"source {s} is stale ({'; '.join(sc['stale'])}); refresh it, then {rerun}")
    return dict(row=r, files=files, stale=stale, columns=columns, depends_on_freeze=freeze_dep, sources=sources)


def _record(chk: dict) -> None:
    r = chk["row"]
    for f in chk["files"]:
        _USED.append(dict(name=r["name"], path=rel(f), kind=r["kind"], sha256=sha256(f),
                          mtime=_fmt_time(_mtime(f)), fresh=not chk["stale"], stale_reasons=list(chk["stale"]),
                          depends_on_freeze=bool(chk["depends_on_freeze"]), producer=r["producer"]))


def _apply(chk: dict) -> None:
    """record the input; raise StaleInput unless FIG_DRAFT=1"""
    _record(chk)
    if chk["stale"]:
        name, reason = chk["row"]["name"], "; ".join(chk["stale"])
        if not draft_mode():
            raise StaleInput(name, reason)
        print(f"WARNING stale input {name}: {reason} (FIG_DRAFT=1: loaded; the product goes to draft)",
              file=sys.stderr)


# --------------------------------------------------------------------------------------------- public loaders
def load(name: str, **read_csv_kwargs) -> pd.DataFrame:
    """DataFrame of a tsv / csv / json registry input, after every check"""
    chk = _check(name, read_csv_kwargs)
    kind = chk["row"]["kind"]
    if kind not in TABULAR + ("json",):
        raise TypeError(f"{name} is kind {kind}: use figio.path() / figio.paths(), not load()")
    _apply(chk)
    p = chk["files"][0]
    if kind == "json":
        df = pd.read_json(p, **read_csv_kwargs)
        req = [c.strip() for c in chk["row"]["required_columns"].split(",") if c.strip()]
        miss = [c for c in req if c not in df.columns]
        if miss:
            _USED.pop()
            raise PendingInput(name, f"{rel(p)} lacks required columns {miss}; columns found: {list(df.columns)}")
        return df
    kw = dict(read_csv_kwargs)
    if "sep" not in kw and "delimiter" not in kw:
        kw["sep"] = "\t" if kind == "tsv" else ","
    return pd.read_csv(p, **kw)


def path(name: str) -> Path:
    """Path of a single-file registry input, after every check"""
    chk = _check(name)
    if chk["row"]["kind"] == "glob":
        raise TypeError(f"{name} is kind glob: use figio.paths()")
    _apply(chk)
    return chk["files"][0]


def paths(name: str) -> list[Path]:
    """every file of a registry input (kind glob: all matches, sorted), after every check"""
    chk = _check(name)
    _apply(chk)
    return list(chk["files"])


def used() -> list[dict]:
    """inputs loaded in this process: name, path, sha256, mtime, fresh, stale_reasons, depends_on_freeze"""
    return [dict(u, stale_reasons=list(u["stale_reasons"])) for u in _USED]


# --------------------------------------------------------------------------------------------- team-report gates
def reports_path() -> Path:
    return figdir() / "reports.tsv"


def reports() -> dict:
    """rows of reports.tsv by team: dict(team, path, note) ('#' lines are comments; header team, path, note)"""
    p = reports_path()
    if not p.exists():
        raise RegistryError(f"{rel(p)} missing: the team-report gates are not defined")
    st = p.stat()
    key = ("reports", str(p), st.st_mtime_ns, st.st_size)
    if key not in _CACHE:
        out, header = {}, None
        for ln in p.read_text(encoding="utf-8").splitlines():
            if not ln.strip() or ln.lstrip().startswith("#"):
                continue
            f = [x.strip() for x in ln.split("\t")]
            if header is None:
                header = f
                if header[:2] != ["team", "path"]:
                    raise RegistryError(f"{rel(p)}: header must start with team, path; found {header}")
                continue
            r = dict(zip(header, f + [""] * (len(header) - len(f))))
            if not r["team"] or not r["path"]:
                raise RegistryError(f"{rel(p)}: row without team or path: {ln!r}")
            if r["team"] in out:
                raise RegistryError(f"{rel(p)}: duplicate team {r['team']!r}")
            out[r["team"]] = r
        _CACHE[key] = out
    return dict(_CACHE[key])


def require_report(team: str) -> dict:
    """gate on a team report (reports.tsv; CONTRIBUTING 6.6): results of the team are provisional until its report
    exists. Strict mode: PendingInput("report:<team>", "team report not yet written: <path>") when the file is
    missing. FIG_DRAFT=1: no exception; the reason is recorded, the product goes to draft (never final), and the reason
    is written into its status record and into BUILD_STATUS. Call it at the start of main(), before figio.outdir()."""
    rows = reports()
    if team not in rows:
        raise RegistryError(f"team {team!r} is not in {rel(reports_path())}")
    rp = rows[team]["path"]
    f = _repo() / rp
    rec = dict(team=team, path=rp, present=f.is_file())
    if f.is_file():
        rec.update(sha256=sha256(f), mtime=_fmt_time(_mtime(f)))
    if rec not in _GATES:
        _GATES.append(rec)
    if f.is_file():
        return rec
    reason = f"team report not yet written: {rp}"
    if not draft_mode():
        raise PendingInput(f"report:{team}", reason)
    mark_draft(f"report:{team}: {reason}")
    print(f"WARNING report:{team}: {reason} (FIG_DRAFT=1: rendered as DRAFT)", file=sys.stderr)
    return rec


def gates() -> list[dict]:
    """team-report gates checked in this process (require_report)"""
    return [dict(g) for g in _GATES]


# --------------------------------------------------------------------------------------------- final or draft
def state() -> tuple[str, list[str]]:
    """("FINAL" | "DRAFT", reasons) for what has been loaded so far"""
    reasons = []
    seen = set()
    for u in _USED:
        if not u["fresh"] and u["name"] not in seen:
            seen.add(u["name"])
            reasons.append(f"stale input {u['name']}: {'; '.join(u['stale_reasons'])}")
    dep = sorted({u["name"] for u in _USED if u["depends_on_freeze"]})
    if dep:
        cur, fin = current_freeze()["id"], final_freeze_id()
        if cur != fin:
            reasons.append(f"membership freeze is {cur}, not the final freeze {fin} (freeze-dependent inputs: "
                           f"{', '.join(dep)})")
    reasons += _DRAFT_REASONS
    return ("DRAFT" if reasons else "FINAL"), reasons


def kind_of(product_id: str) -> str:
    return "table" if product_id.startswith("Table") else "figure"


def _dirs(kind: str) -> dict:
    if kind == "table":
        return {"FINAL": _repo() / "tables", "DRAFT": _repo() / "tables" / "draft"}
    return {"FINAL": _repo() / "figures" / "final", "DRAFT": _repo() / "figures" / "draft"}


def outdir() -> Path:
    """figures/final if every input loaded so far is fresh and the freeze rule allows it, else figures/draft"""
    st, _ = state()
    _OUTDIRS_GIVEN["figure"] = st
    d = _dirs("figure")[st]
    d.mkdir(parents=True, exist_ok=True)
    return d


def table_outdir() -> Path:
    """tables/ or tables/draft/ by the rule of outdir()"""
    st, _ = state()
    _OUTDIRS_GIVEN["table"] = st
    d = _dirs("table")[st]
    d.mkdir(parents=True, exist_ok=True)
    return d


def status_dir() -> Path:
    return _repo() / "figures" / "status"


def outputs_of(product_id: str, d: Path) -> list[Path]:
    if not d.is_dir():
        return []
    return sorted(f for f in d.iterdir() if f.is_file() and
                  (f.name.startswith(product_id + ".") or f.name.startswith(product_id + "_")))


def supersede(product_id: str, which=("FINAL", "DRAFT"), build_id: str | None = None) -> list[str]:
    """move the export files of a product out of final/ and/or draft/ into figures/superseded/<build id>/<dir>/"""
    bid = build_id or os.environ.get("FIG_BUILD_ID") or datetime.now().strftime("%Y%m%dT%H%M%S")
    moved = []
    for st in which:
        d = _dirs(kind_of(product_id))[st]
        for f in outputs_of(product_id, d):
            dest = _repo() / "figures" / "superseded" / bid / rel(d) / f.name
            dest.parent.mkdir(parents=True, exist_ok=True)
            if dest.exists():
                dest = dest.with_name(f"{f.name}.{datetime.now().strftime('%H%M%S%f')}")
            shutil.move(str(f), str(dest))
            moved.append(f"{rel(f)} -> {rel(dest)}")
    for m in moved:
        print(f"superseded {m}", file=sys.stderr)
    return moved


def _script() -> str:
    s = sys.argv[0] if sys.argv and sys.argv[0] else ""
    return rel(Path(s)) if s and Path(s).exists() else s


def _write_status(product_id: str, status: str, reasons: list[str], extra: dict | None = None) -> Path:
    kind = kind_of(product_id)
    try:
        fr = current_freeze()
    except Exception as e:      # the status record must still be written
        fr = dict(id=f"unknown ({type(e).__name__}: {e})", created="")
    try:
        ffid = final_freeze_id()
    except Exception as e:
        ffid = f"unknown ({e})"
    rec = dict(product_id=product_id, kind=kind, status=status, reasons=reasons, inputs=used(), notes=list(_NOTES),
               report_gates=gates(), script=_script(), time=now_iso(), freeze_id=fr["id"], final_freeze_id=ffid,
               draft_mode=draft_mode(), outdir="", outputs=[])
    if extra:
        rec.update(extra)
    d = status_dir()
    d.mkdir(parents=True, exist_ok=True)
    p = d / f"{product_id}.json"
    tmp = p.with_suffix(".json.tmp")
    tmp.write_text(json.dumps(rec, indent=1, ensure_ascii=False) + "\n", encoding="utf-8")
    os.replace(tmp, p)
    return p


def report(product_id: str) -> dict:
    """write figures/status/<product_id>.json with status FINAL or DRAFT; move older copies of the product's files
    out of the other directory (a product rendered to draft never leaves a current-looking copy in final/)"""
    kind = kind_of(product_id)
    st, reasons = state()
    given = _OUTDIRS_GIVEN.get(kind)
    if given is not None and given != st:
        raise RuntimeError(f"{product_id}: outdir() was called while the product was {given}, but it is now {st} "
                           f"({'; '.join(reasons)}): load every input before calling outdir()")
    d = _dirs(kind)[st]
    outs = [rel(f) for f in outputs_of(product_id, d)]
    other = "DRAFT" if st == "FINAL" else "FINAL"
    moved = supersede(product_id, which=(other,))
    _write_status(product_id, st, reasons, dict(outdir=rel(d), outputs=outs, superseded=moved))
    _REPORTED.add(product_id)
    msg = f"{st} {product_id} -> {rel(d)}"
    print(msg + (": " + "; ".join(reasons) if reasons else ""), file=sys.stderr)
    return dict(status=st, reasons=reasons, outdir=rel(d), outputs=outs)


def report_extra(product_id: str, d: Path) -> dict:
    """status record of a product of extras.tsv (not a Fig<n>/FigS<n>): its files live in its own directory `d`
    (FINAL and DRAFT renders go to the same directory; the record says which); nothing is moved"""
    st, reasons = state()
    outs = [rel(f) for f in outputs_of(product_id, Path(d))]
    _write_status(product_id, st, reasons, dict(outdir=rel(Path(d)), outputs=outs, superseded=[], extra_product=True))
    _REPORTED.add(product_id)
    print(f"{st} {product_id} -> {rel(Path(d))}" + (": " + "; ".join(reasons) if reasons else ""), file=sys.stderr)
    return dict(status=st, reasons=reasons, outdir=rel(Path(d)), outputs=outs)


def _pending_number(exc: BaseException) -> tuple[str, str] | None:
    """(key, message) if exc is a KeyError raised inside figstyle/numbers.py for a key that is absent, not ok, or
    inconsistent between the key-number tables (a pending input); a misuse ("not numeric; use value()") is not"""
    if not isinstance(exc, KeyError):
        return None
    msg = str(exc.args[0]) if exc.args else str(exc)
    if "not numeric" in msg:
        return None
    tb = exc.__traceback__
    while tb is not None:
        fn = tb.tb_frame.f_code.co_filename.replace("\\", "/")
        if fn.endswith("figstyle/numbers.py"):
            m = re.search(r"key number '([^']+)'", msg)
            return (m.group(1) if m else msg), msg
        tb = tb.tb_next
    return None


def main_guard(main_callable, product_id: str):
    """run main; PENDING -> exit 3, STALE -> exit 4, any other exception -> exit 1; always writes the status record"""
    try:
        rv = main_callable()
        if product_id not in _REPORTED:
            report(product_id)
        return rv
    except PendingInput as e:
        print(f"PENDING {product_id}: {e.name}: {e.reason}")
        moved = supersede(product_id)
        _write_status(product_id, "PENDING", [f"{e.name}: {e.reason}"],
                      dict(pending_input=e.name, superseded=moved))
        sys.exit(EXIT_PENDING)
    except StaleInput as e:
        print(f"STALE {product_id}: {e.name}: {e.reason}")
        moved = supersede(product_id)
        _write_status(product_id, "STALE", [f"{e.name}: {e.reason}"], dict(stale_input=e.name, superseded=moved))
        sys.exit(EXIT_STALE)
    except SystemExit as e:
        if e.code in (0, None):
            if product_id not in _REPORTED:
                report(product_id)
            raise
        moved = supersede(product_id)
        _write_status(product_id, "ERROR", [f"script exited with status {e.code}"], dict(superseded=moved))
        raise
    except Exception as e:  # noqa: BLE001
        pn = _pending_number(e)
        if pn is not None:
            key, msg = pn
            print(f"PENDING {product_id}: num:{key}: {msg}")
            moved = supersede(product_id)
            _write_status(product_id, "PENDING", [f"num:{key}: {msg}"],
                          dict(pending_input=f"num:{key}", superseded=moved))
            sys.exit(EXIT_PENDING)
        traceback.print_exc()
        moved = supersede(product_id)
        _write_status(product_id, "ERROR", [f"{type(e).__name__}: {e}"], dict(superseded=moved))
        sys.exit(EXIT_ERROR)


# --------------------------------------------------------------------------------------------- command line
def row_state(name: str) -> tuple[str, str, dict | None]:
    """("READY" | "STALE" | "PENDING" | "ERROR", reason, check dict) without recording anything"""
    try:
        chk = _check(name)
    except PendingInput as e:
        return "PENDING", e.reason, None
    except FigioError as e:
        return "ERROR", str(e), None
    except Exception as e:  # noqa: BLE001
        return "ERROR", f"{type(e).__name__}: {e}", None
    if chk["stale"]:
        return "STALE", "; ".join(chk["stale"]), chk
    return "READY", "", chk


def _check_cli(draft: bool) -> int:
    rows, problems = _read_registry()
    for pr in problems:
        print(f"REGISTRY ERROR  {pr}")
    try:
        fr = current_freeze()
        cur, ffid = fr["id"], final_freeze_id()
        print(f"# membership freeze {cur} (created {fr['created']}); final freeze {ffid}; "
              f"{'draft' if draft else 'strict'} mode")
    except Exception as e:  # noqa: BLE001
        cur, ffid = None, None
        print(f"# freeze / build_config problem: {e}")
    products: dict[str, list] = {}
    gated: dict[str, set] = {}
    w = max([len(n) for n in rows] + [4])
    for n, r in rows.items():
        st, why, chk = row_state(n)
        print(f"{st:<8} {n:<{w}}  [registry: {r['status'] or '-'}]  {why}")
        dep = bool(chk and chk["depends_on_freeze"]) or r["depends_on_freeze"] == "1"
        for pid in [p.strip() for p in r["used_by"].split(",") if p.strip()]:
            products.setdefault(pid, []).append((n, st, dep))
            if r["path"].startswith(READ_BASED_PREFIX):
                gated.setdefault(pid, set()).add(READ_BASED_TEAM)
    print()
    print("# products (from used_by; team-report gates from reports.tsv for read-based inputs)")
    try:
        rep = reports()
    except FigioError as e:
        rep = {}
        print(f"# report gates: {e}")
    # every product of the binding map (figures/FIGURE_SET_FINAL.tsv) by its new id, with its key
    keys = {}
    fsp = _repo() / "figures" / "FIGURE_SET_FINAL.tsv"
    if fsp.exists():
        with open(fsp, newline="", encoding="utf-8") as fh:
            for r in csv.DictReader((ln for ln in fh if not ln.startswith("#")), delimiter="\t"):
                if r.get("key") and r.get("new_id"):
                    keys[r["new_id"].strip()] = r["key"].strip()
    for pid in keys:
        products.setdefault(pid, [])
    for pid in sorted(products, key=_product_sort_key):
        ins = products[pid]
        tag = (f" [{keys[pid]}]" if pid in keys else " [not in FIGURE_SET_FINAL.tsv]") if keys else ""
        if not ins:
            print(f"NO INPUTS {pid}{tag}: no registry row names it in used_by")
            continue
        sts = {s for _, s, _ in ins}
        bad = lambda s: [n for n, x, _ in ins if x == s]  # noqa: E731
        missing_reports = [f"report:{t} ({rep[t]['path']})" for t in sorted(gated.get(pid, ()))
                           if t in rep and not (_repo() / rep[t]["path"]).is_file()]
        if "PENDING" in sts or "ERROR" in sts:
            line = f"PENDING  {pid}: pending inputs {bad('PENDING') + bad('ERROR')}"
        elif "STALE" in sts:
            line = (f"DRAFT    {pid}: stale inputs {bad('STALE')} (FIG_DRAFT=1)" if draft
                    else f"STALE    {pid}: stale inputs {bad('STALE')}")
        elif any(d for _, _, d in ins) and cur is not None and cur != ffid:
            line = f"DRAFT    {pid}: all inputs ready; freeze {cur} is not the final freeze {ffid}"
        else:
            line = f"READY    {pid}: all {len(ins)} inputs ready"
        if missing_reports and not line.startswith("PENDING"):
            rest = line[9:].split(": ", 1)[-1]
            line = (f"DRAFT    {pid}: team report missing {missing_reports} (FIG_DRAFT=1); " if draft
                    else f"PENDING  {pid}: team report missing {missing_reports}; ") + rest
        elif missing_reports:
            line += f"; team report missing {missing_reports}"
        print(line.replace(f" {pid}:", f" {pid}{tag}:", 1))
    return 0


def _row_cli(name: str) -> int:
    rows, _ = _read_registry()
    if name not in rows:
        print(f"{name}: not registered in {rel(registry_path())}")
        return 0
    r = rows[name]
    for c in REGISTRY_COLUMNS:
        print(f"{c:>18}: {r[c]}")
    if r["_problems"]:
        print(f"{'registry problems':>18}: {r['_problems']}")
    st, why, chk = row_state(name)
    print(f"{'state':>18}: {st}{(': ' + why) if why else ''}")
    try:
        files = _files(r)
    except PendingInput:
        files = []
    for f in files:
        print(f"{'file':>18}: {rel(f)}  mtime {_fmt_time(_mtime(f))}  {f.stat().st_size} bytes  sha256 {sha256(f)}")
    if r["kind"] in TABULAR and files:
        try:
            cols, fids = _columns_and_freeze_ids(files[0], r["kind"], {})
            print(f"{'columns found':>18}: {cols}")
            req = [c.strip() for c in r["required_columns"].split(",") if c.strip()]
            print(f"{'required missing':>18}: {[c for c in req if c not in cols]}")
            if fids:
                print(f"{'freeze_id values':>18}: {fids}")
        except Exception as e:  # noqa: BLE001
            print(f"{'columns':>18}: unreadable ({type(e).__name__}: {e})")
    if is_derived(r):
        print(f"{'derive script':>18}: {rel(producer_script(r))}")
        print(f"{'derived from':>18}: {derived_sources(r)}")
    if chk:
        print(f"{'freeze-dependent':>18}: {chk['depends_on_freeze']}")
    return 0


def _product_sort_key(pid: str):
    m = re.fullmatch(r"(Fig|Table)(S?)(\d+)(.*)", pid)
    if not m:
        return (9, pid, 0, "")
    return (0 if m.group(1) == "Fig" else 1, m.group(2), int(m.group(3)), m.group(4))


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    g = ap.add_mutually_exclusive_group(required=True)
    g.add_argument("--check", action="store_true", help="state of every registry row and every product")
    g.add_argument("--row", metavar="NAME", help="details of one registry row")
    g.add_argument("--supersede", metavar="PRODUCT_ID", help="move a product's export files to figures/superseded/")
    ap.add_argument("--draft", action="store_true", help="with --check: show what FIG_DRAFT=1 would render")
    a = ap.parse_args(argv)
    if a.check:
        return _check_cli(a.draft or draft_mode())
    if a.row:
        return _row_cli(a.row)
    supersede(a.supersede)
    return 0


if __name__ == "__main__":
    sys.exit(main())
