#!/usr/bin/env python3
"""Generic keyed-document renderer (module 11, step 13; round-2 close-out).

Renders every document registered in `workflow/11_integration/keyed_docs/registry.tsv` from a source file with
`{{key}}` placeholders. Values come from ONE key table, `results/integrated/key_numbers.tsv` (read through the
output-root convention of `outroot.py`: with ADHESOME_INTEGRATED_OUT=DIR the table is DIR/key_numbers.tsv; `--keys`
overrides both). Nothing is typed: every number of a rendered document is a key value or a count computed here from
another rendered document.

Registry (TSV, comment lines '#'; one row per document, rendered in registry order):
  doc_id      short id, referenced by derived placeholders of later documents
  kind        md   text; placeholders substituted anywhere
              tsv  tab-separated table; placeholders substituted cell by cell (a value with a tab, newline or
                   carriage return is an error: cells are written unquoted, csv.QUOTE_NONE)
              counts  no source text: counts of a column of an earlier tsv document, by dimensions (options)
  source      repository-relative source path (md / tsv) or the doc_id of the counted document (counts)
  output      repository-relative LOGICAL output path
  validator   optional: name of a structural check of the rendered rows (VALIDATORS below), e.g. response_r2
  options     optional, `name=value;name=value` (counts: `value=<column>;dims=<col>,<col>+<col>,...`)

Placeholders (regex shared with numbers_lint.PLACEHOLDER_RX / 10_render_synthesis.py):
  {{key}}               value of the key. Status `pending_phase_B` (or value `pending_phase_B`) renders as the
                        literal text `pending (phase B)`. Status in FORBIDDEN_STATUSES (withdrawn, not_reported)
                        is an error: such a key must not be quoted in a current document.
  {{old:key}}           old value of a changed key (results/integrated/key_numbers_changes.tsv, column old_value)
  {{removed:key}}       old value of a removed key (results/integrated/key_numbers_removed.tsv, column old_value)
  derived (from an EARLIER registered tsv document; filters `col=v1|v2`, `col!=v`, `col!=` (non-empty),
  `col=` (empty), several joined by `,`):
  {{count:DOC}} / {{count:DOC:FILTERS}}             number of rows
  {{ids:DOC:FILTERS}}                                first-column values of the matching rows, ', '-joined ('none')
  {{TABLE:crosstab:DOC:ROWCOL:COLCOL[:ORDER]}}       Markdown cross-table with totals; ROWCOL may join columns
                                                     with '+' (e.g. round+reviewer); ORDER = `a|b|c` column order
  {{TABLE:rows:DOC:COL,COL,...}} / {{TABLE:rows:DOC:COL,...:FILTERS}}   Markdown table of the matching rows
An unknown key (or unknown derived reference) is an error; ALL unknown keys of all documents are listed together
(exit 2). `--allow-missing` renders them as `[[MISSING KEY: name]]` instead (interim use only; listed, exit 0).

Side records: for each output `<output>.keys.tsv` (key, value, status) under
`results/integrated/work/keyed_docs/<output path>.keys.tsv` (follows the output-root override; never in reviews/).
Outputs: the registered path; under an output-root override (ADHESOME_INTEGRATED_OUT=DIR) a path below
results/integrated goes to DIR/..., any other path to DIR/_outside/<path> (the repository is not written); with
`--outdir D` every output and side record goes to D/<logical path>.
`--check`: renders in memory and exits 1 if any output or side record on disk differs (nothing is written).
Exit codes: 0 ok; 1 check differences or validator violations; 2 unknown / forbidden keys or registry errors.

CLI: python -B workflow/11_integration/13_render_keyed_docs.py [--check] [--only DOC_ID ...] [--keys PATH]
                                                             [--outdir DIR] [--registry PATH] [--allow-missing]
stdlib only; deterministic (two runs give identical bytes; a rendered output contains no placeholder).
"""
from __future__ import annotations

import argparse
import csv
import glob
import io
import re
import sys
from collections import Counter, OrderedDict
from pathlib import Path, PurePosixPath

sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import numbers_lint as nl  # noqa: E402  (constants and a tokenizer only; no side effects at import)
import outroot  # noqa: E402

ROOT = HERE.parents[1]
REGISTRY = "workflow/11_integration/keyed_docs/registry.tsv"
KEYS = "results/integrated/key_numbers.tsv"
KEYS_CHANGED = "results/integrated/key_numbers_changes.tsv"
KEYS_REMOVED = "results/integrated/key_numbers_removed.tsv"
SIDE_DIR = "results/integrated/work/keyed_docs"
PENDING_STATUSES = frozenset({"pending_phase_B"})
PENDING_TEXT = "pending (phase B)"
FORBIDDEN_STATUSES = frozenset({"withdrawn", "not_reported"})
MISSING_FMT = "[[MISSING KEY: {}]]"
PLACEHOLDER = re.compile(nl.PLACEHOLDER_RX)
REG_COLUMNS = ["doc_id", "kind", "source", "output", "validator", "options"]
KINDS = ("md", "tsv", "counts")


class RenderError(Exception):
    """registry / source / reference error (exit 2)."""


# ------------------------------------------------------------------------------------------------ reading
def read_tsv_text(text: str, comment: bool = True, pad: bool = False) -> tuple[list[str], list[dict]]:
    """header + rows of a tab-separated text (comment lines '#' skipped when comment=True; no quoting). pad=True
    accepts rows whose trailing empty cells were stripped by an editor (registry only)."""
    lines = [ln for ln in text.split("\n") if ln != "" and not (comment and ln.startswith("#"))]
    if not lines:
        return [], []
    head = lines[0].rstrip("\r").split("\t")
    rows = []
    for i, ln in enumerate(lines[1:], start=2):
        cells = ln.rstrip("\r").split("\t")
        if pad and len(cells) < len(head):
            cells += [""] * (len(head) - len(cells))
        if len(cells) != len(head):
            raise RenderError(f"line {i}: {len(cells)} cells, header has {len(head)}")
        rows.append(OrderedDict(zip(head, cells)))
    return head, rows


def load_registry(path: Path) -> list[dict]:
    head, rows = read_tsv_text(Path(path).read_text(encoding="utf-8"), pad=True)
    miss = [c for c in REG_COLUMNS[:4] if c not in head]
    if miss:
        raise RenderError(f"{path}: registry lacks columns {miss}")
    seen, outs = set(), set()
    for r in rows:
        for c in REG_COLUMNS:
            r[c] = (r.get(c) or "").strip()
        if r["kind"] not in KINDS:
            raise RenderError(f"registry {r['doc_id']}: kind {r['kind']!r} not in {KINDS}")
        if r["doc_id"] in seen:
            raise RenderError(f"registry: doc_id {r['doc_id']} twice")
        if r["output"] in outs:
            raise RenderError(f"registry: output {r['output']} twice")
        if r["validator"] and r["validator"] not in VALIDATORS:
            raise RenderError(f"registry {r['doc_id']}: unknown validator {r['validator']!r}")
        for p in (r["output"],) + ((r["source"],) if r["kind"] != "counts" else ()):
            if p.startswith("/") or ".." in PurePosixPath(p).parts:
                raise RenderError(f"registry {r['doc_id']}: path must be repository-relative: {p}")
        seen.add(r["doc_id"])
        outs.add(r["output"])
    return rows


def parse_options(s: str) -> dict:
    out = {}
    for part in [p for p in (s or "").split(";") if p.strip()]:
        if "=" not in part:
            raise RenderError(f"option {part!r} is not name=value")
        k, v = part.split("=", 1)
        out[k.strip()] = v.strip()
    return out


def load_keys(keys_path: Path, changed: Path | None = None, removed: Path | None = None) -> dict:
    """{name: (value, status)}; old:/removed: namespaces from the change tables when they exist."""
    keys = {}
    _, rows = read_tsv_text(Path(keys_path).read_text(encoding="utf-8"), comment=False)
    for r in rows:
        keys[r["name"]] = (r.get("value", ""), r.get("status", "") or "ok")
    for ns, p in (("old", changed), ("removed", removed)):
        if p is not None and Path(p).exists():
            _, rr = read_tsv_text(Path(p).read_text(encoding="utf-8"), comment=False)
            for r in rr:
                if "name" in r and "old_value" in r:
                    keys[f"{ns}:{r['name']}"] = (r["old_value"], f"{ns}_value")
    return keys


# ------------------------------------------------------------------------------------------------ locations
def _is_repo(root) -> bool:
    return Path(root).resolve() == ROOT.resolve()


def keys_location(keys_arg: Path | None = None, env=None, root: Path = ROOT) -> tuple[Path, Path, Path]:
    if keys_arg is not None:
        k = Path(keys_arg)
        return k, k.with_name("key_numbers_changes.tsv"), k.with_name("key_numbers_removed.tsv")
    if not _is_repo(root) and outroot.out_dir(env) is None:      # a test root without override: its own tree
        return Path(root) / KEYS, Path(root) / KEYS_CHANGED, Path(root) / KEYS_REMOVED
    return outroot.path(KEYS, env), outroot.path(KEYS_CHANGED, env), outroot.path(KEYS_REMOVED, env)


def out_location(rel: str, outdir: Path | None = None, env=None, root: Path = ROOT) -> Path:
    """actual path of a LOGICAL output path (see module docstring); without override relative to `root`."""
    rel = PurePosixPath(rel).as_posix()
    if outdir is not None:
        return Path(outdir) / rel
    d = outroot.out_dir(env)
    if d is None:
        return Path(root) / rel
    if rel == outroot.INTEGRATED or rel.startswith(outroot.INTEGRATED + "/"):
        return outroot.path(rel, env)
    return d / outroot.OUTSIDE / rel


def side_logical(output_rel: str) -> str:
    return f"{SIDE_DIR}/{PurePosixPath(output_rel).as_posix()}.keys.tsv"


def evidence_location(rel: str, env=None, root: Path = ROOT) -> Path:
    """where an evidence path of the repository is found (module-11 outputs follow the override)."""
    return outroot.path(rel, env) if _is_repo(root) else Path(root) / rel


# ------------------------------------------------------------------------------------------------ filters
FILTER = re.compile(r"^([A-Za-z0-9_]+)(!=|=)(.*)$")


def parse_filters(s: str) -> list[tuple]:
    out = []
    for part in [p for p in (s or "").split(",") if p != ""]:
        m = FILTER.match(part.strip())
        if not m:
            raise RenderError(f"bad filter {part!r} (col=v1|v2, col!=v, col!=, col=)")
        col, op, val = m.groups()
        out.append((col, op, val.split("|") if val != "" else []))
    return out


def match(row: dict, filters: list[tuple]) -> bool:
    for col, op, vals in filters:
        if col not in row:
            raise RenderError(f"filter column {col!r} not in the table")
        v = row[col]
        if op == "=":
            ok = (v == "") if not vals else (v in vals)
        else:
            ok = (v != "") if not vals else (v not in vals)
        if not ok:
            return False
    return True


def md_escape(s: str) -> str:
    return s.replace("|", "\\|")


def crosstab(head: list[str], rows: list[dict], rowspec: str, colcol: str, order: str = "") -> str:
    """rows = groups of ROWCOL (columns joined by '+'; empty group shown as '(none)'), columns = values of COLCOL in
    the given order (`a|b|c`; values not listed follow in order of appearance; a value absent from the table is
    not shown)."""
    rcols = rowspec.split("+")
    for c in rcols + [colcol]:
        if c not in head:
            raise RenderError(f"crosstab column {c!r} not in the table")
    rkey = lambda r: " / ".join(r[c] or "(none)" for c in rcols)  # noqa: E731
    groups = list(OrderedDict.fromkeys(rkey(r) for r in rows))
    seen = list(OrderedDict.fromkeys(r[colcol] for r in rows))
    pref = [x for x in order.split("|") if x] if order else []
    cols = [x for x in pref if x in seen] + [x for x in seen if x not in pref]
    c = Counter((rkey(r), r[colcol]) for r in rows)
    lines = ["| " + " / ".join(rcols) + " | " + " | ".join(md_escape(x) for x in cols) + " | total |",
             "|---|" + "---:|" * (len(cols) + 1)]
    for g in groups:
        n = [c.get((g, x), 0) for x in cols]
        lines.append(f"| {md_escape(g)} | " + " | ".join(str(v) for v in n) + f" | {sum(n)} |")
    tot = [sum(c.get((g, x), 0) for g in groups) for x in cols]
    lines.append("| all | " + " | ".join(str(v) for v in tot) + f" | {sum(tot)} |")
    return "\n".join(lines)


def rows_table(head: list[str], rows: list[dict], cols: list[str]) -> str:
    for c in cols:
        if c not in head:
            raise RenderError(f"table column {c!r} not in the table")
    lines = ["| " + " | ".join(cols) + " |", "|" + "---|" * len(cols)]
    for r in rows:
        lines.append("| " + " | ".join(md_escape(r[c]) for c in cols) + " |")
    if not rows:
        lines.append("| " + " | ".join(["(none)"] + [""] * (len(cols) - 1)) + " |")
    return "\n".join(lines)


# ------------------------------------------------------------------------------------------------ substitution
class Resolver:
    """resolves placeholders; records every key used (key, value, status) and every unknown key."""

    def __init__(self, keys: dict, docs: dict, allow_missing: bool = False):
        self.keys, self.docs, self.allow_missing = keys, docs, allow_missing
        self.used: "OrderedDict[str, tuple]" = OrderedDict()
        self.unknown: list[str] = []
        self.forbidden: list[str] = []

    def _doc(self, doc_id: str):
        if doc_id not in self.docs:
            raise RenderError(f"derived placeholder names document {doc_id!r}, which is not a tsv document "
                              "rendered earlier in the registry")
        return self.docs[doc_id]

    def resolve(self, raw: str) -> str:
        k = raw.strip()
        parts = k.split(":")
        if parts[0] == "count" and len(parts) in (2, 3):
            head, rows = self._doc(parts[1])
            v = str(sum(match(r, parse_filters(parts[2] if len(parts) == 3 else "")) for r in rows))
            self.used[k] = (v, "derived")
            return v
        if parts[0] == "ids" and len(parts) in (2, 3):
            head, rows = self._doc(parts[1])
            f = parse_filters(parts[2] if len(parts) == 3 else "")
            v = ", ".join(r[head[0]] for r in rows if match(r, f)) or "none"
            self.used[k] = (v, "derived")
            return v
        if parts[0] == "TABLE" and len(parts) >= 3:
            if parts[1] == "crosstab" and len(parts) in (5, 6):
                head, rows = self._doc(parts[2])
                v = crosstab(head, rows, parts[3], parts[4], parts[5] if len(parts) == 6 else "")
            elif parts[1] == "rows" and len(parts) in (4, 5):
                head, rows = self._doc(parts[2])
                f = parse_filters(parts[4] if len(parts) == 5 else "")
                v = rows_table(head, [r for r in rows if match(r, f)], parts[3].split(","))
            else:
                raise RenderError(f"bad table placeholder {{{{{k}}}}}")
            self.used[k] = (f"<table {len(v.splitlines()) - 2} rows>", "derived")
            return v
        if k not in self.keys:
            if k not in self.unknown:
                self.unknown.append(k)
            if self.allow_missing:
                self.used[k] = ("", "missing")
                return MISSING_FMT.format(k)
            return ""
        value, status = self.keys[k]
        if status in FORBIDDEN_STATUSES:
            if k not in self.forbidden:
                self.forbidden.append(k)
            return ""
        if status in PENDING_STATUSES or value in PENDING_STATUSES:
            self.used[k] = (PENDING_TEXT, status)
            return PENDING_TEXT
        self.used[k] = (value, status)
        return value

    def sub(self, text: str) -> str:
        return PLACEHOLDER.sub(lambda m: self.resolve(m.group(1)), text)


def render_tsv(src_text: str, res: Resolver, where: str) -> tuple[list[str], list[dict], str]:
    head, rows = read_tsv_text(src_text)
    out_rows = []
    for i, r in enumerate(rows, start=1):
        o = OrderedDict()
        for c in head:
            v = res.sub(r[c])
            if any(ch in v for ch in "\t\n\r"):
                raise RenderError(f"{where}: row {i}, column {c}: a substituted value contains a tab or newline")
            o[c] = v
        out_rows.append(o)
    buf = "\t".join(head) + "\n" + "".join("\t".join(r[c] for c in head) + "\n" for r in out_rows)
    return head, out_rows, buf


def render_counts(head: list[str], rows: list[dict], opts: dict, where: str) -> str:
    value = opts.get("value")
    dims = [d for d in opts.get("dims", "").split(",") if d]
    if not value or value not in head:
        raise RenderError(f"{where}: counts option value={value!r} is not a column of the counted table")
    levels = list(OrderedDict.fromkeys(r[value] for r in rows))
    order = opts.get("order", "")
    if order:
        pref = order.split("|")
        levels = [x for x in pref if x in levels] + [x for x in levels if x not in pref]
    out = ["dimension\tgroup\t" + value + "\tn"]
    for dim in ["overall"] + dims:
        cols = [] if dim == "overall" else dim.split("+")
        for c in cols:
            if c not in head:
                raise RenderError(f"{where}: counts dimension column {c!r} not in the table")
        g = (lambda r: "all") if dim == "overall" else (lambda r, cols=cols: " / ".join(r[c] for c in cols))
        groups = list(OrderedDict.fromkeys(g(r) for r in rows))
        cnt = Counter((g(r), r[value]) for r in rows)
        for grp in groups:
            for lv in levels:
                if cnt.get((grp, lv)):
                    out.append(f"{dim}\t{grp}\t{lv}\t{cnt[(grp, lv)]}")
            out.append(f"{dim}\t{grp}\ttotal\t{sum(cnt.get((grp, lv), 0) for lv in levels)}")
    return "\n".join(out) + "\n"


def side_record(res: Resolver) -> str:
    lines = ["key\tvalue\tstatus"]
    for k, (v, s) in res.used.items():
        lines.append("\t".join(x.replace("\t", " ").replace("\n", " ") for x in (k, v, s)))
    return "\n".join(lines) + "\n"


def literal_tokens(text: str) -> int:
    """number-like literals outside placeholders (information only; numbers_lint tokenizer)."""
    return len(nl.tokens(PLACEHOLDER.sub(" ", text)))


# ------------------------------------------------------------------------------------------------ validators
RESPONSE_R2_COLUMNS = ["id", "round", "reviewer", "severity", "short_point", "final_decision", "work_package",
                       "merged_with", "decision", "what_was_done", "evidence", "status", "status_after_phase_B",
                       "remaining", "outcome_vs_referee"]
RESPONSE_R2_STATUSES = ["done", "done_differently", "partly", "not_done_ruled_out", "writing_stage", "figure_stage",
                        "limitation", "owner_decision", "superseded", "rejected", "pending_phase_B"]
RESPONSE_R2_ALLOWED = {
    "implement_round2": {"done", "done_differently", "partly", "not_done_ruled_out", "pending_phase_B",
                         "figure_stage", "writing_stage", "owner_decision"},
    "writing_stage": {"writing_stage"},
    "figure_stage": {"figure_stage"},
    "limitation": {"limitation"},
    "reject": {"rejected"},
    "owner_decision": {"owner_decision"},
    "superseded": {"superseded"},
}
RESPONSE_R2_NEED_REMAINING = {"partly", "writing_stage", "figure_stage", "owner_decision", "pending_phase_B",
                              "limitation"}
TRIAGE_R2 = "reviews/round2/triage/triage_final.tsv"
POINTS_R2 = ["reviews/round2/reviewer1/points.tsv", "reviews/round2/reviewer2/points.tsv",
             "reviews/round2/reviewer3/points.tsv"]
POINTS_R1 = ["reviews/round1/reviewer1/points.tsv", "reviews/round1/reviewer2/points.tsv",
             "reviews/round1/reviewer3/points.tsv"]
SUPERSEDED_BY = re.compile(r"superseded_by=([A-Z0-9-]+(?:;\s*[A-Z0-9-]+)*)")


def _read_table(root: Path, rel: str) -> list[dict]:
    return read_tsv_text((Path(root) / rel).read_text(encoding="utf-8"), comment=False)[1]


def check_response_r2(head: list[str], rows: list[dict], root: Path = ROOT, env=None) -> list[str]:
    """structural checks of the round-2 response table (exactly the triage ids, in triage order; columns from the
    triage and the point files; status vocabulary; evidence paths exist; writing-stage guidance verbatim; merged
    points say where they are answered; pending rows carry the status to set after phase B)."""
    errs = []
    if head != RESPONSE_R2_COLUMNS:
        return [f"columns {head} != {RESPONSE_R2_COLUMNS}"]
    tri = OrderedDict((t["id"], t) for t in _read_table(root, TRIAGE_R2))
    pts = {}
    for rel in POINTS_R2 + POINTS_R1:
        for p in _read_table(root, rel):
            pts.setdefault(p["id"], p)
    ids = [r["id"] for r in rows]
    for i, n in Counter(ids).items():
        if n > 1:
            errs.append(f"{i}: id appears {n} times")
    if [i for i in tri if i not in ids]:
        errs.append(f"ids missing: {[i for i in tri if i not in ids]}")
    if [i for i in ids if i not in tri]:
        errs.append(f"ids not in the triage: {[i for i in ids if i not in tri]}")
    if not errs and ids != list(tri):
        errs.append("rows are not in triage order")
    for r in rows:
        i, t = r["id"], tri.get(r["id"])
        if t is None:
            continue
        rnd = "2" if i.startswith("S") else "1_carried_over"
        exp = {"round": rnd, "reviewer": "R" + i[1], "final_decision": t["final_decision"],
               "work_package": t["work_package"], "merged_with": t["merged_with"],
               "severity": pts.get(i, {}).get("severity", "")}
        for k, v in exp.items():
            if r[k] != v:
                errs.append(f"{i}: {k} = {r[k]!r}, source says {v!r}")
        st = r["status"]
        if st not in RESPONSE_R2_STATUSES:
            errs.append(f"{i}: status {st!r} not in the vocabulary")
        elif st not in RESPONSE_R2_ALLOWED.get(t["final_decision"], set()):
            errs.append(f"{i}: status {st!r} not allowed for decision {t['final_decision']!r}")
        for c in ("short_point", "decision", "what_was_done", "evidence"):
            if not r[c].strip():
                errs.append(f"{i}: empty {c}")
        if len(r["short_point"].split()) > 30:
            errs.append(f"{i}: short_point longer than 30 words")
        if st in RESPONSE_R2_NEED_REMAINING and not r["remaining"].strip():
            errs.append(f"{i}: status {st} but remaining is empty")
        if st == "pending_phase_B" and not r["status_after_phase_B"].strip():
            errs.append(f"{i}: pending_phase_B without status_after_phase_B")
        if r["status_after_phase_B"].strip():
            first = r["status_after_phase_B"].split()[0].rstrip(":;,")
            if first not in RESPONSE_R2_STATUSES:
                errs.append(f"{i}: status_after_phase_B must start with a status of the vocabulary")
        g = t.get("guidance_for_writers_or_figures", "").strip()
        if st == "writing_stage" and g and g not in r["remaining"]:
            errs.append(f"{i}: writing_stage row does not carry the triage guidance verbatim in remaining")
        m = SUPERSEDED_BY.search(t["merged_with"])
        if m:
            for sid in [s.strip() for s in m.group(1).split(";") if s.strip()]:
                if sid not in r["decision"] + " " + r["what_was_done"]:
                    errs.append(f"{i}: merged into {sid} but decision / what_was_done does not name it")
        for e in [e.strip() for e in r["evidence"].split(";") if e.strip()]:
            if e.startswith("/") or ".." in PurePosixPath(e).parts:
                errs.append(f"{i}: evidence path must be repository-relative: {e}")
            elif any(ch in e for ch in "*?["):
                if not glob.glob(str(evidence_location(e, env, root))):
                    errs.append(f"{i}: evidence glob matches nothing: {e}")
            elif not evidence_location(e, env, root).exists():
                errs.append(f"{i}: evidence path does not exist: {e}")
    return errs


VALIDATORS = {"response_r2": check_response_r2}


# ------------------------------------------------------------------------------------------------ driver
def render_all(registry: list[dict], keys: dict, root: Path = ROOT, allow_missing: bool = False,
               only: list[str] | None = None, env=None) -> tuple[OrderedDict, dict]:
    """renders every document in memory. Returns ({logical output: text}, report)."""
    outputs: "OrderedDict[str, str]" = OrderedDict()
    docs: dict = {}
    unknown, forbidden, violations, literals = OrderedDict(), OrderedDict(), [], {}
    for reg in registry:
        did, kind, opts = reg["doc_id"], reg["kind"], parse_options(reg["options"])
        res = Resolver(keys, docs, allow_missing)
        if kind == "counts":
            if reg["source"] not in docs:
                raise RenderError(f"{did}: counts source {reg['source']!r} is not an earlier tsv document")
            head, rows = docs[reg["source"]]
            text = render_counts(head, rows, opts, did)
        else:
            src = Path(root) / reg["source"]
            if not src.exists():
                raise RenderError(f"{did}: source {reg['source']} does not exist")
            src_text = src.read_text(encoding="utf-8")
            literals[did] = literal_tokens(src_text)
            if kind == "md":
                text = res.sub(src_text)
            else:
                head, rows, text = render_tsv(src_text, res, did)
                docs[did] = (head, rows)
                if reg["validator"]:
                    violations += [f"{did}: {e}" for e in VALIDATORS[reg["validator"]](head, rows, root, env)]
        for k in res.unknown:
            unknown.setdefault(k, []).append(did)
        for k in res.forbidden:
            forbidden.setdefault(k, []).append(did)
        if PLACEHOLDER.search(text) and kind != "counts":
            leftover = [m.group(0) for m in PLACEHOLDER.finditer(text)]
            violations.append(f"{did}: rendered text still contains placeholders (from key values?): {leftover[:5]}")
        if only and did not in only:
            continue
        outputs[reg["output"]] = text
        if kind != "counts":
            outputs[side_logical(reg["output"])] = side_record(res)
    report = {"unknown": unknown, "forbidden": forbidden, "violations": violations, "literals": literals}
    return outputs, report


def run(root: Path = ROOT, registry_path: Path | None = None, keys_path: Path | None = None,
        outdir: Path | None = None, check: bool = False, allow_missing: bool = False,
        only: list[str] | None = None, quiet: bool = False, env=None) -> int:
    say = (lambda *a, **k: None) if quiet else print
    registry = load_registry(Path(registry_path) if registry_path else Path(root) / REGISTRY)
    kp, kc, kr = keys_location(keys_path, env, root)
    if not kp.exists():
        print(f"ERROR: key table not found: {kp}", file=sys.stderr)
        return 2
    keys = load_keys(kp, kc, kr)
    say(f"key table: {kp} ({sum(1 for k in keys if ':' not in k)} keys)")
    outputs, rep = render_all(registry, keys, root, allow_missing, only, env)
    if rep["forbidden"]:
        for k, d in rep["forbidden"].items():
            print(f"FORBIDDEN KEY (status {keys[k][1]}): {k}  in {', '.join(d)}", file=sys.stderr)
    if rep["unknown"]:
        for k, d in rep["unknown"].items():
            print(f"{'MISSING' if allow_missing else 'UNKNOWN'} KEY: {k}  in {', '.join(d)}", file=sys.stderr)
        print(f"{len(rep['unknown'])} unknown key(s)", file=sys.stderr)
    if rep["forbidden"] or (rep["unknown"] and not allow_missing):
        return 2
    for v in rep["violations"]:
        print("VIOLATION:", v, file=sys.stderr)
    if rep["violations"]:
        print(f"{len(rep['violations'])} violation(s)", file=sys.stderr)
        return 1
    for did, n in rep["literals"].items():
        say(f"  {did}: {n} literal number-like token(s) outside placeholders (information; structural ids, dates)")
    if check:
        diff = []
        for rel, text in outputs.items():
            p = out_location(rel, outdir, env, root)
            if not p.exists() or p.read_text(encoding="utf-8") != text:
                diff.append(rel)
        for rel in diff:
            print(f"DIFFERS: {rel} ({out_location(rel, outdir, env, root)})", file=sys.stderr)
        say(f"check: {len(outputs)} file(s), {len(diff)} differ")
        return 1 if diff else 0
    for rel, text in outputs.items():
        p = out_location(rel, outdir, env, root)
        p.parent.mkdir(parents=True, exist_ok=True)
        if not p.exists() or p.read_text(encoding="utf-8") != text:
            p.write_text(text, encoding="utf-8")
        say(f"wrote {p}")
    if rep["unknown"]:
        say(f"WARNING: rendered with {len(rep['unknown'])} [[MISSING KEY]] marker(s) (--allow-missing)")
    return 0


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--root", type=Path, default=ROOT, help=argparse.SUPPRESS)
    ap.add_argument("--registry", type=Path, help="registry TSV (default: keyed_docs/registry.tsv)")
    ap.add_argument("--keys", type=Path, help="key table (default: results/integrated/key_numbers.tsv via outroot)")
    ap.add_argument("--outdir", type=Path, help="write every output under DIR/<logical path>")
    ap.add_argument("--check", action="store_true", help="render in memory; exit 1 if a file on disk differs")
    ap.add_argument("--allow-missing", action="store_true", help="render unknown keys as [[MISSING KEY: k]] markers")
    ap.add_argument("--only", nargs="+", help="write / check only these doc_ids (all are still rendered)")
    a = ap.parse_args(argv)
    try:
        return run(a.root, a.registry, a.keys, a.outdir, a.check, a.allow_missing, a.only)
    except (RenderError, outroot.OverrideError) as e:
        print(f"ERROR: {e}", file=sys.stderr)
        return 2


if __name__ == "__main__":
    sys.exit(main())
