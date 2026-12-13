#!/usr/bin/env python3
"""Status table of every planned figure and table (for figures/README.md, between <!-- STATUS:BEGIN --> and
<!-- STATUS:END -->).

One row per product of the binding map figures/FIGURE_SET_FINAL.tsv, in its order (Fig 1-8, graphical abstract, Fig
S1-S25, Table 1-3, Table S1-S28): id, key, short content, status, what it waits for, whether a draft was rendered, and
the size of a figure in mm. Sources, read only:
  figures/FIGURE_SET_FINAL.tsv    products, keys and order (the map)
  figures/status/<id>.json        status of the LAST run of each script (newer than the build files when a script was
                                  re-run after the build); else
  figures/BUILD_STATUS.tsv        strict status, reason, non-READY inputs, draft_rendered (last strict build)
  figures/BUILD_STATUS_draft.tsv  draft status (when the strict file has no draft column for a product)
  workflow/18_figures/figures.tsv, extras.tsv   width class and height of each figure
  figures/legends/<key>.md        caption title (short content of a figure; the legend's first line)
  tables/<id>.md, tables/draft/   title written by the table script (short content of a table); the working title
                                  of figures/plan/tables_plan.tsv only when the table was never rendered

    python status_table.py --markdown          # Markdown table (default)
    python status_table.py --tsv               # the same rows, tab-separated
    python status_table.py --markdown --write  # also replace the block between the markers in figures/README.md
"""
from __future__ import annotations

import argparse
import csv
import json
import re
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import figio  # noqa: E402

REPO = figio.REPO


def planned() -> list[tuple[str, str]]:
    """[(new id, key)] of every product of figures/FIGURE_SET_FINAL.tsv in map order"""
    rows_ = read_tsv(REPO / "figures" / "FIGURE_SET_FINAL.tsv")
    return [(r["new_id"].strip(), r["key"].strip()) for r in rows_ if r.get("new_id") and r.get("key")]
WIDTH_MM = {"W1": 85, "W15": 132, "W2": 170}
BEGIN, END = "<!-- STATUS:BEGIN -->", "<!-- STATUS:END -->"


def read_tsv(path: Path) -> list[dict]:
    if not path.exists():
        return []
    with path.open(encoding="utf-8") as fh:
        rows = [ln for ln in fh if ln.strip() and not ln.startswith("#")]
    return list(csv.DictReader(rows, delimiter="\t"))


def by_id(rows: list[dict], key: str) -> dict:
    return {r[key].strip(): r for r in rows if r.get(key)}


def figure_title(key: str) -> str:
    p = REPO / "figures" / "legends" / f"{key}.md"
    if not p.exists():
        return "(no legend fragment)"
    first = p.read_text(encoding="utf-8").splitlines()[0].strip()
    m = re.fullmatch(r"\*\*(?:Fig S?\d+\.\s*)?(.+?)\*\*", first)
    return (m.group(1) if m else first).replace("|", "/")


def table_title(tid: str, plan: dict) -> str:
    """the title the table script writes (first line of tables/<id>.md, else tables/draft/<id>.md); the plan's
    working title only when no rendering exists, and never one that names the 2024 draft"""
    for d in (REPO / "tables", REPO / "tables" / "draft"):
        p = d / f"{tid}.md"
        if p.exists():
            lines = p.read_text(encoding="utf-8").splitlines()
            first = lines[0].strip() if lines else ""
            m = re.fullmatch(r"\*\*Table S?\d+\.?\*\*\.?\s*(.+)", first)
            if m:
                return m.group(1).strip().replace("|", "/")
    # not rendered: the title of the binding map (the plan's table numbers are the old ones)
    for r in read_tsv(REPO / "figures" / "FIGURE_SET_FINAL.tsv"):
        if r.get("new_id", "").strip() == tid and r.get("panels", "").startswith("title: "):
            return r["panels"][7:].strip().replace("|", "/") + " (map title; not rendered yet)"
    return "(not rendered yet)"


def freeze_dependent(pid: str) -> bool:
    p = figio.status_dir() / f"{pid}.json"
    if not p.exists():
        return False
    try:
        rec = json.loads(p.read_text(encoding="utf-8"))
    except (OSError, ValueError):
        return False
    inputs = rec.get("inputs") or []
    if isinstance(inputs, dict):
        inputs = list(inputs.values())
    return any(isinstance(i, dict) and i.get("depends_on_freeze") for i in inputs) or \
        any("not the final freeze" in str(x) for x in rec.get("reasons", []))


def waiting_for(row: dict | None, pid: str) -> str:
    """short list of what keeps a product from FINAL"""
    if row is None:
        return "not built"
    status = row.get("status", "")
    if status == "FINAL":
        return ""
    out = []
    items = [x for x in (row.get("stale_or_missing_inputs") or "").split(",") if x]
    for k, item in enumerate(items):
        m = re.fullmatch(r"(.+?)\((STALE|PENDING)\)", item)
        name, kind = (m.group(1), m.group(2)) if m else (item, status if k == 0 else "")
        if name.startswith("report:"):
            out.append(f"team report {name.split(':', 1)[1]}")
        elif kind == "STALE":
            out.append(f"{name} (stale)")
        else:
            out.append(f"{name} (missing)")
    reason = row.get("reason", "")
    if not items and status in ("DRAFT", "PENDING", "STALE", "ERROR"):
        m = re.search(r"pending: ([a-z0-9_]+):", reason)
        if m:
            out.append(f"{m.group(1)} (missing)")
        elif status == "ERROR":
            out.append("script error (see figures/logs)")
    if freeze_dependent(pid) or "not the final freeze" in reason:
        out.append("freeze 2")
    return "; ".join(dict.fromkeys(out))


def last_run(pid: str) -> dict | None:
    """status record of the last run of a product's script (figures/status/<id>.json) as a BUILD_STATUS-like row"""
    p = figio.status_dir() / f"{pid}.json"
    if not p.exists():
        return None
    try:
        rec = json.loads(p.read_text(encoding="utf-8"))
    except (OSError, ValueError):
        return None
    reasons = rec.get("reasons") or []
    return dict(status=rec.get("status", ""), reason="; ".join(map(str, reasons)), time=rec.get("time", ""),
                draft_rendered="yes" if rec.get("status") == "DRAFT" else "")


def rows() -> list[dict]:
    strict = by_id(read_tsv(REPO / "figures" / "BUILD_STATUS.tsv"), "product_id")
    draft = by_id(read_tsv(REPO / "figures" / "BUILD_STATUS_draft.tsv"), "product_id")
    figs = by_id(read_tsv(HERE / "figures.tsv") + read_tsv(HERE / "extras.tsv"), "figure_id")
    tabs = by_id(read_tsv(HERE / "tables.tsv"), "table_id")
    plan = by_id(read_tsv(REPO / "figures" / "plan" / "tables_plan.tsv"), "table_id")
    out = []
    for pid, key in planned():
        s = strict.get(pid)
        lr = last_run(pid)
        if lr:          # every run (build or single script) writes this record: it is the newest status
            s = {**(s or {}), **lr}
            if lr["status"] == "FINAL":
                s["stale_or_missing_inputs"] = ""
        d = draft.get(pid)
        is_fig = not pid.startswith("Table")
        scripted = pid in (figs if is_fig else tabs)
        status = (s or {}).get("status") or ("NOT SCRIPTED" if not scripted else "not built")
        rendered = (s or {}).get("draft_rendered") or ("yes" if d and d.get("status") in ("DRAFT", "FINAL") else "no")
        if status == "FINAL":
            rendered = "final"
        size = ""
        if is_fig and pid in figs:
            f = figs[pid]
            size = f"{WIDTH_MM.get(f.get('width_class', ''), '?')} × {f.get('height_mm', '?')}"
        out.append(dict(id=pid, key=key, content=figure_title(key) if is_fig else table_title(pid, plan), status=status,
                        waiting=waiting_for(s, pid) if scripted else "script", draft=rendered, size=size))
    return out


def markdown(rs: list[dict]) -> str:
    lines = ["| id | key | content | status (last run) | waiting for | draft rendered | size (mm) |",
             "|---|---|---|---|---|---|---|"]
    for r in rs:
        lines.append(f"| {r['id']} | `{r['key']}` | {r['content']} | {r['status']} | {r['waiting'] or '–'} | {r['draft']} | "
                     f"{r['size'] or '–'} |")
    counts: dict = {}
    for r in rs:
        kind = "tables" if r["id"].startswith("Table") else "figures"
        counts.setdefault(kind, {}).setdefault(r["status"], 0)
        counts[kind][r["status"]] += 1
    summ = "; ".join(f"{k}: " + ", ".join(f"{s} {n}" for s, n in sorted(v.items())) for k, v in counts.items())
    src = REPO / "figures" / "BUILD_STATUS.tsv"
    stamp = ""
    if src.exists():
        times = [r.get("time", "") for r in read_tsv(src) if r.get("time")]
        stamp = f" Last strict build row written {max(times)}." if times else ""
    return "\n".join(lines) + f"\n\nTotals ({summ}).{stamp}\n"


def write_readme(md: str) -> None:
    p = REPO / "figures" / "README.md"
    text = p.read_text(encoding="utf-8")
    if BEGIN not in text or END not in text:
        raise SystemExit(f"status_table: markers {BEGIN} / {END} not found in {figio.rel(p)}")
    head, rest = text.split(BEGIN, 1)
    _old, tail = rest.split(END, 1)
    p.write_text(f"{head}{BEGIN}\n{md}{END}{tail}", encoding="utf-8")
    print(f"status_table: block replaced in {figio.rel(p)}", file=sys.stderr)


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description="status table of every planned figure and table")
    g = ap.add_mutually_exclusive_group()
    g.add_argument("--markdown", action="store_true", help="Markdown table (default)")
    g.add_argument("--tsv", action="store_true", help="tab-separated rows")
    ap.add_argument("--write", action="store_true", help="replace the marked block of figures/README.md")
    a = ap.parse_args(argv)
    rs = rows()
    if a.tsv:
        w = csv.DictWriter(sys.stdout, fieldnames=list(rs[0]), delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rs)
        return 0
    md = markdown(rs)
    print(md, end="")
    if a.write:
        write_readme(md)
    return 0


if __name__ == "__main__":
    sys.exit(main())
