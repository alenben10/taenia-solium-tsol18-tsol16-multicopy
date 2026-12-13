#!/usr/bin/env python3
"""Render and check the response-to-reviewers table of revision round 1 (module 11, step 12).

Inputs (all relative to the repository root):
  workflow/11_integration/response_to_reviewers.src.tsv   hand-maintained, one row per referee point (comment lines '#')
  reviews/round1/triage/triage_final.tsv                  the 132 triaged points (id, final_decision, work_package, merged_with)
  reviews/round1/reviewer{1,2,3}/points.tsv               severity of each point
  results/integrated/key_numbers.tsv                      values of {{key}} placeholders (read only)
  results/integrated/key_numbers_changes_round0.tsv              {{old:key}} = round-0 value of a changed key
  results/integrated/key_numbers_removed_round0.tsv              {{removed:key}} = round-0 value of a removed key
  workflow/11_integration/response_summary_template.md    template of the two-page response summary
  workflow/11_integration/response_allowlist.tsv          numbers-lint allow-list of that template (numbers_lint.py format)

Outputs:
  reviews/round1/response_to_reviewers.tsv    the table with placeholders resolved
  reviews/round1/response_status_counts.tsv   status counts: overall, by reviewer, by work package, by decision
  reviews/round1/response_summary.md          rendered summary

Placeholders: {{key}} (key_numbers.tsv), {{old:key}}, {{removed:key}}; in the summary template also the counts
generated here ({{response_status__<status>}}, {{response_status__<R1|R2|R3>__<status>}}, {{response_points__<R1|R2|R3>}},
{{response_status__total}}, {{response_literal_cells}}, {{response_round1_*}}, {{response_round2_*}},
{{response_conclusion_changed}}), the module-summary lint statistics of this run ({{summary_lint__<stat>}}, read from
results/integrated/numbers_lint_summary.tsv, written by step 11 before this step) and generated tables ({{TABLE:status_by_reviewer}},
{{TABLE:status_by_decision}}, {{TABLE:status_by_wp}}). An unknown placeholder is an error. A '[[MISSING KEY: ...]]'
marker in the template is reported (not an error): the integration lead resolves it.

Checks (any violation -> exit 1; template numbers-lint findings -> exit 3; allow-list errors -> exit 2):
  * exactly the ids of the triage table, each once, in triage order;
  * reviewer / severity / final_decision / work_package / canonical_or_merged equal to the source tables;
  * status in the closed vocabulary and consistent with the decision; partly / deferred rows say what remains;
  * every evidence path exists (glob patterns must match); no empty what_was_done or evidence; an evidence path that is
    written by a LATER step of run_all.sh (LATER_STEP_OUTPUTS: the integration manifests of 09 --manifest) is not
    checked here - that step writes it in the same run (S3-01: a run from an empty output tree must not depend on a
    previous run);
  * point_short <= 25 words; changed_conclusion starts with yes / no;
  * a merged point does not claim more than its canonical point (done > partly > deferred_round2);
  * the summary template passes the module-11 numbers lint and the rendered text passes its rendered-text check.
Reported, not enforced: the number of cells with literal (non-placeholder) numbers (numbers_lint tokenizer, after
masking structural tokens such as 'round 1', referee ids and work-package names).

CLI: python workflow/11_integration/12_render_response.py [--check-only] [--show-literals] [--root R]
Output-root override (outroot.py): with the default root, the module's own outputs (results/integrated/..., the three
response files, the manifests) are read from / written to ADHESOME_INTEGRATED_OUT when it is set.
"""
from __future__ import annotations

import argparse
import csv
import glob
import re
import sys
from collections import Counter, OrderedDict
from pathlib import Path

sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import numbers_lint as nl  # noqa: E402
import outroot  # noqa: E402

ROOT = HERE.parents[1]
SRC = "workflow/11_integration/response_to_reviewers.src.tsv"
TRIAGE = "reviews/round1/triage/triage_final.tsv"
POINTS = ["reviews/round1/reviewer1/points.tsv", "reviews/round1/reviewer2/points.tsv",
          "reviews/round1/reviewer3/points.tsv"]
KEYS = "results/integrated/key_numbers.tsv"
KEYS_CHANGED = "results/integrated/key_numbers_changes_round0.tsv"
KEYS_REMOVED = "results/integrated/key_numbers_removed_round0.tsv"
TEMPLATE = "workflow/11_integration/response_summary_template.md"
ALLOWLIST = "workflow/11_integration/response_allowlist.tsv"
OUT = "reviews/round1/response_to_reviewers.tsv"
COUNTS = "reviews/round1/response_status_counts.tsv"
SUMMARY = "reviews/round1/response_summary.md"
# evidence paths produced by a step that runs AFTER this one in run_all.sh (not checked here; S3-01)
LATER_STEP_OUTPUTS = {"manifests/integration_outputs.tsv": "09_inventory_manifest.py --manifest",
                      "manifests/integration_versions.tsv": "09_inventory_manifest.py --manifest"}


def loc(root: Path, rel: str) -> Path:
    """actual location of a repository-relative path: the module's outputs follow the output-root override when the
    root is the repository itself (tests that pass their own root are unaffected)."""
    if outroot.active() and Path(root).resolve() == ROOT.resolve():
        return outroot.path(rel)
    return Path(root) / rel

COLUMNS = ["id", "reviewer", "severity", "point_short", "final_decision", "work_package", "canonical_or_merged",
           "status", "what_was_done", "result_in_brief", "evidence", "remaining", "changed_conclusion"]
TEXT_COLUMNS = ["point_short", "what_was_done", "result_in_brief", "remaining", "changed_conclusion"]
STATUSES = ["done", "partly", "deferred_round2", "writing_stage", "owner_decision", "rejected"]
ALLOWED = {
    "implement_round1": {"done", "partly", "deferred_round2"},
    "implement_round2": {"partly", "deferred_round2"},
    "writing_stage": {"writing_stage"},
    "owner_decision": {"owner_decision"},
    "reject": {"rejected"},
}
RANK = {"done": 3, "partly": 2, "deferred_round2": 1}
PLACEHOLDER = re.compile(nl.PLACEHOLDER_RX)
MISSING_MARKER = re.compile(r"\[\[MISSING KEY:[^\]]*\]\]")
# structural tokens that are not result numbers (masked before the literal count; ids glued to letters are
# already exempt in the numbers_lint tokenizer)
STRUCTURAL = re.compile(
    r"\b(?i:round)[- ]?[0-9]\b|\b(?i:phase) [12]\b|\b[Rr]eviewer [123]\b|\bR[123]-\d{2}\b|\bWP-[A-J]\b|"
    r"\b[Mm]odules?[- ]?\d{2}[a-z]?\b|\b[Ss]tep ?\d+[a-z]?\b|\b[Ss]teps? \d{2}(?:[-/, ]+\d{2})*\b|\bC\d{1,2}\b|"
    r"§\s?\d+(?:\.\d+)*|\b[Ss]ection \d+(?:\.\d+)*\b|\bitems? \d+\b|\bclaim \d\b|\bparts? \(\d\)-\(\d\)|"
    r"\b(?:19|20)\d{2}\b|\bL\d{3}\b|\bO\d{3}\b|\b\d+-kDa\b|\b\d{2}K\b|\bper 10k\b|\bper 10,000\b|"
    r"\b(?:InterPro|Pfam|InterProScan|UniProt) \d+(?:\.\d+)*\b|\bE <= 1e-\d+|\|LFC\| > 1|\bv[0-2]\b|"
    r"\bTier[ -]?[123]\b|\b[A-Z]{1,3}\d?-?\d+[A-Za-z]\b")


class Violation(Exception):
    pass


# ---------------------------------------------------------------------------------------------------- loading
def read_tsv(path: Path, comment: bool = False) -> list[dict]:
    with open(path, newline="", encoding="utf-8") as fh:
        lines = (ln for ln in fh if not (comment and ln.startswith("#")))
        return list(csv.DictReader(lines, delimiter="\t", quoting=csv.QUOTE_NONE))


def load_src(path: Path) -> list[dict]:
    rows = read_tsv(path, comment=True)
    if rows and set(COLUMNS) - set(rows[0].keys()):
        raise Violation(f"{path}: missing columns {sorted(set(COLUMNS) - set(rows[0].keys()))}")
    for r in rows:
        for k in COLUMNS:
            r[k] = (r.get(k) or "").strip()
    return rows


def load_triage(root: Path) -> list[dict]:
    return read_tsv(root / TRIAGE)


def load_points(root: Path) -> dict:
    out = {}
    for p in POINTS:
        for r in read_tsv(root / p):
            out[r["id"]] = r
    return out


def load_keys(root: Path) -> dict:
    keys = {}
    for r in read_tsv(loc(root, KEYS)):
        keys[r["name"]] = r["value"]
    for ns, rel in (("old", KEYS_CHANGED), ("removed", KEYS_REMOVED)):
        p = loc(root, rel)
        if p.exists():
            for r in read_tsv(p):
                keys[f"{ns}:{r['name']}"] = r["old_value"]
    return keys


def canonical_of(row_id: str, merged_with: str) -> str:
    m = re.search(r"canonical=(\S+?)(?:;|$)", merged_with or "")
    if not m or m.group(1) == "self":
        return row_id
    return m.group(1)


# ---------------------------------------------------------------------------------------------------- checks
def check(rows: list[dict], triage: list[dict], points: dict, keys: dict, root: Path) -> list[str]:
    errs = []
    tri = OrderedDict((t["id"], t) for t in triage)
    ids = [r["id"] for r in rows]
    cnt = Counter(ids)
    for i, n in cnt.items():
        if n > 1:
            errs.append(f"{i}: id appears {n} times")
    missing = [i for i in tri if i not in cnt]
    extra = [i for i in cnt if i not in tri]
    if missing:
        errs.append(f"ids missing from the response table: {missing}")
    if extra:
        errs.append(f"ids not in the triage table: {extra}")
    if not missing and not extra and len(ids) == len(tri) and ids != list(tri):
        errs.append("rows are not in triage id order")
    by_id = {r["id"]: r for r in rows}
    for r in rows:
        i = r["id"]
        t = tri.get(i)
        if t is None:
            continue
        p = points.get(i, {})
        exp = {"reviewer": i.split("-")[0], "severity": p.get("severity", ""), "final_decision": t["final_decision"],
               "work_package": t["work_package"], "canonical_or_merged": t["merged_with"]}
        for k, v in exp.items():
            if r[k] != v:
                errs.append(f"{i}: {k} = {r[k]!r}, source table says {v!r}")
        st = r["status"]
        if st not in STATUSES:
            errs.append(f"{i}: status {st!r} not in {STATUSES}")
        elif st not in ALLOWED.get(t["final_decision"], set()):
            errs.append(f"{i}: status {st!r} inconsistent with decision {t['final_decision']!r} "
                        f"(allowed: {sorted(ALLOWED.get(t['final_decision'], set()))})")
        if not r["what_was_done"]:
            errs.append(f"{i}: empty what_was_done")
        if st in ("partly", "deferred_round2", "writing_stage", "owner_decision") and not r["remaining"]:
            errs.append(f"{i}: status {st} but 'remaining' is empty")
        if len(r["point_short"].split()) > 25:
            errs.append(f"{i}: point_short has {len(r['point_short'].split())} words (> 25)")
        if not re.match(r"^(yes|no)\b", r["changed_conclusion"]):
            errs.append(f"{i}: changed_conclusion must start with yes / no")
        ev = [e.strip() for e in r["evidence"].split(";") if e.strip()]
        if not ev:
            errs.append(f"{i}: empty evidence")
        for e in ev:
            if e.startswith("/") or ".." in Path(e).parts:
                errs.append(f"{i}: evidence path must be repo-relative: {e}")
                continue
            if e in LATER_STEP_OUTPUTS:
                continue
            if any(c in e for c in "*?["):
                if not glob.glob(str(loc(root, e))):
                    errs.append(f"{i}: evidence glob matches nothing: {e}")
            elif not loc(root, e).exists():
                errs.append(f"{i}: evidence path does not exist: {e}")
        for col in COLUMNS:
            for m in PLACEHOLDER.finditer(r[col]):
                k = m.group(1).strip()
                if k not in keys:
                    errs.append(f"{i}: unknown key {{{{{k}}}}} in {col}")
            if "\t" in r[col] or "\n" in r[col]:
                errs.append(f"{i}: tab or newline inside {col}")
    for r in rows:
        c = canonical_of(r["id"], r["canonical_or_merged"])
        if c != r["id"] and c in by_id:
            a, b = r["status"], by_id[c]["status"]
            if a in RANK and b in RANK and RANK[a] > RANK[b]:
                errs.append(f"{r['id']}: status {a} claims more than its canonical point {c} ({b})")
    return errs


def literal_tokens(text: str) -> list[str]:
    masked = PLACEHOLDER.sub(" ", text)
    masked = STRUCTURAL.sub(lambda m: "x" * len(m.group()), masked)
    return [f.literal for f in nl.tokens(masked) if f.kind != "word"]


def literal_cells(rows: list[dict]) -> list[tuple]:
    out = []
    for r in rows:
        for col in TEXT_COLUMNS:
            toks = literal_tokens(r[col])
            if toks:
                out.append((r["id"], col, toks))
    return out


# ---------------------------------------------------------------------------------------------------- rendering
def substitute(text: str, keys: dict) -> str:
    def sub(m):
        k = m.group(1).strip()
        if k not in keys:
            raise Violation(f"unknown key {{{{{k}}}}}")
        return keys[k]
    return PLACEHOLDER.sub(sub, text)


def counts(rows: list[dict]) -> list[dict]:
    out = []
    groups = [("overall", lambda r: "all"), ("reviewer", lambda r: r["reviewer"]),
              ("work_package", lambda r: r["work_package"]), ("final_decision", lambda r: r["final_decision"])]
    for dim, f in groups:
        c = Counter((f(r), r["status"]) for r in rows)
        for g in sorted({f(r) for r in rows}):
            for s in STATUSES:
                if c.get((g, s)):
                    out.append({"dimension": dim, "group": g, "status": s, "n": c[(g, s)]})
            out.append({"dimension": dim, "group": g, "status": "total", "n": sum(c.get((g, s), 0) for s in STATUSES)})
    return out


LINT_SUMMARY = "results/integrated/numbers_lint_summary.tsv"   # written by 11_lint_summaries.py (step 11, before this step)


def lint_keys(root: Path) -> dict:
    """{{summary_lint__*}}: statistics of the module-summary lint of THIS run, read directly from its per-file table
    (quoted only here, never in key_numbers.tsv, so step 08 does not depend on step 11); 'pending' if absent."""
    names = ("files", "tokens", "claims_checked", "linked_ok", "linked_mismatch", "linked_mismatch_known", "anchor_missing",
             "flagged_unlinked")
    p = loc(root, LINT_SUMMARY)
    if not p.exists():
        return {f"summary_lint__{n}": "pending" for n in names}
    t = read_tsv(p)
    s = lambda c: sum(int(r[c]) for r in t)  # noqa: E731
    k = {"summary_lint__files": len(t), "summary_lint__tokens": s("n_tokens"), "summary_lint__linked_ok": s("n_linked_ok"),
         "summary_lint__linked_mismatch": s("n_linked_mismatch"), "summary_lint__linked_mismatch_known": s("n_linked_mismatch_known"),
         "summary_lint__anchor_missing": s("n_anchor_missing"), "summary_lint__flagged_unlinked": s("n_flagged_unlinked")}
    k["summary_lint__claims_checked"] = (k["summary_lint__linked_ok"] + k["summary_lint__linked_mismatch"]
                                         + k["summary_lint__linked_mismatch_known"] + k["summary_lint__anchor_missing"])
    return {a: f"{b:,}" for a, b in k.items()}


def count_keys(rows: list[dict], n_literal_cells: int) -> dict:
    k = {"response_status__total": str(len(rows)), "response_literal_cells": str(n_literal_cells)}
    for s in STATUSES:
        k[f"response_status__{s}"] = str(sum(r["status"] == s for r in rows))
        for rv in ("R1", "R2", "R3"):
            k[f"response_status__{rv}__{s}"] = str(sum(r["status"] == s and r["reviewer"] == rv for r in rows))
    for rv in ("R1", "R2", "R3"):
        k[f"response_points__{rv}"] = str(sum(r["reviewer"] == rv for r in rows))
    r1 = [r for r in rows if r["final_decision"] == "implement_round1"]
    k["response_round1_points"] = str(len(r1))
    k["response_round1_done"] = str(sum(r["status"] == "done" for r in r1))
    k["response_round1_not_done"] = str(sum(r["status"] != "done" for r in r1))
    k["response_round1_not_done_ids"] = ", ".join(r["id"] for r in r1 if r["status"] != "done") or "none"
    r2 = [r for r in rows if r["final_decision"] == "implement_round2"]
    k["response_round2_points"] = str(len(r2))
    k["response_round2_partly"] = str(sum(r["status"] == "partly" for r in r2))
    k["response_conclusion_changed"] = str(sum(r["changed_conclusion"].startswith("yes") for r in rows))
    return k


def md_cross(rows: list[dict], key: str, order=None) -> str:
    groups = order or sorted({r[key] for r in rows})
    used = [s for s in STATUSES if any(r["status"] == s for r in rows)]
    head = "| " + key + " | " + " | ".join(used) + " | total |"
    sep = "|---|" + "---:|" * (len(used) + 1)
    lines = [head, sep]
    for g in groups:
        sub = [r for r in rows if r[key] == g]
        lines.append("| " + g + " | " + " | ".join(str(sum(r["status"] == s for r in sub)) for s in used)
                     + f" | {len(sub)} |")
    lines.append("| all | " + " | ".join(str(sum(r["status"] == s for r in rows)) for s in used) + f" | {len(rows)} |")
    return "\n".join(lines)


def tables(rows: list[dict]) -> dict:
    return {
        "status_by_reviewer": (md_cross(rows, "reviewer", ["R1", "R2", "R3"]), [OUT]),
        "status_by_decision": (md_cross(rows, "final_decision", ["implement_round1", "implement_round2",
                                                                 "writing_stage", "owner_decision", "reject"]), [OUT]),
        "status_by_wp": (md_cross(rows, "work_package"), [OUT]),
    }


def render_template(text: str, keys: dict, tabs: dict, marked: bool):
    def sub(m):
        k = m.group(1).strip()
        if k.startswith("TABLE:"):
            tid = k.split(":", 1)[1]
            if tid not in tabs:
                raise Violation(f"unknown table {k}")
            content, srcs = tabs[tid]
            content = content + "\n\n*(generated table; source: " + ", ".join(f"`{s}`" for s in srcs) + ")*"
            return nl.mark_table(k, content) if marked else content
        if k not in keys:
            raise Violation(f"summary template: unknown key {{{{{k}}}}}")
        return nl.mark_value(k, keys[k]) if marked else keys[k]
    return PLACEHOLDER.sub(sub, text)


def write_tsv(path: Path, rows: list[dict], cols: list[str]):
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w", newline="", encoding="utf-8") as fh:      # cells never hold tabs / newlines (checked)
        fh.write("\t".join(cols) + "\n")
        for r in rows:
            fh.write("\t".join(str(r[c]) for c in cols) + "\n")


# ---------------------------------------------------------------------------------------------------- main
def run(root: Path = ROOT, src: Path | None = None, out: Path | None = None, counts_out: Path | None = None,
        template: Path | None = None, allowlist: Path | None = None, summary_out: Path | None = None,
        check_only: bool = False, show_literals: bool = False, quiet: bool = False) -> int:
    root = Path(root)
    src = Path(src) if src else root / SRC
    say = (lambda *a, **k: None) if quiet else print
    rows = load_src(src)
    triage, points, keys = load_triage(root), load_points(root), load_keys(root)
    errs = check(rows, triage, points, keys, root)
    lit = literal_cells(rows)
    n_tokens = sum(len(t) for _, _, t in lit)
    if errs:
        for e in errs:
            print("VIOLATION:", e, file=sys.stderr)
        print(f"{len(errs)} violation(s)", file=sys.stderr)
        return 1
    # summary template: lint first (literal numbers must be keys), then render twice and check the rendered text
    template = Path(template) if template else root / TEMPLATE
    allowlist = Path(allowlist) if allowlist else root / ALLOWLIST
    summary_text = None
    markers = []
    if template.exists():
        ttext = template.read_text(encoding="utf-8")
        try:
            allow = nl.load_allowlist(allowlist) if allowlist.exists() else []
            findings = nl.lint(ttext, allow)
        except nl.AllowlistError as e:
            print(f"ALLOW-LIST ERROR: {e}", file=sys.stderr)
            return 2
        if findings:
            for f in findings:
                print(f.format(template.name), file=sys.stderr)
            print(f"{len(findings)} numbers-lint finding(s) in {template.name}", file=sys.stderr)
            return 3
        k2 = dict(keys)
        ck = count_keys(rows, len(lit))
        for k, v in ck.items():          # 08_key_numbers.py re-exposes the counts written here: report staleness
            if k in keys and keys[k] != v:
                print(f"WARNING: key_numbers.tsv has {k} = {keys[k]!r}, this run counts {v!r} (re-run step 08)",
                      file=sys.stderr)
        k2.update(ck)
        k2.update(lint_keys(root))
        resolved = []
        for r in rows:
            r2 = dict(r)
            for c in COLUMNS:
                r2[c] = substitute(r[c], keys)
            resolved.append(r2)
        tabs = tables(resolved)
        summary_text = render_template(ttext, k2, tabs, marked=False)
        marked = render_template(ttext, k2, tabs, marked=True)
        bad = nl.check_rendered(marked, ttext)
        if bad:
            for f in bad:
                print(f.format("response_summary.md (rendered)"), file=sys.stderr)
            return 3
        markers = MISSING_MARKER.findall(ttext)
    resolved = []
    for r in rows:
        r2 = dict(r)
        for c in COLUMNS:
            r2[c] = substitute(r[c], keys)
        resolved.append(r2)
    cts = counts(resolved)
    if not check_only:
        write_tsv(Path(out) if out else loc(root, OUT), resolved, COLUMNS)
        write_tsv(Path(counts_out) if counts_out else loc(root, COUNTS), cts, ["dimension", "group", "status", "n"])
        if summary_text is not None:
            p = Path(summary_out) if summary_out else loc(root, SUMMARY)
            p.parent.mkdir(parents=True, exist_ok=True)
            p.write_text(summary_text, encoding="utf-8")
    say(f"rows: {len(rows)}; checks passed")
    say("status counts: " + ", ".join(f"{c['status']} {c['n']}" for c in cts if c["dimension"] == "overall"))
    for dim in ("reviewer", "final_decision"):
        for g in sorted({c["group"] for c in cts if c["dimension"] == dim}):
            say(f"  {dim} {g}: " + ", ".join(f"{c['status']} {c['n']}" for c in cts
                                              if c["dimension"] == dim and c["group"] == g))
    say(f"cells with literal (non-placeholder) numbers: {len(lit)} ({n_tokens} tokens); by column: "
        + ", ".join(f"{c} {sum(1 for _, cc, _ in lit if cc == c)}" for c in TEXT_COLUMNS))
    if show_literals:
        for i, col, toks in lit:
            say(f"  {i}\t{col}\t{' | '.join(toks)}")
    if markers:
        say(f"[[MISSING KEY]] markers left in the template: {len(markers)}")
        for m in markers:
            say("  " + m)
    return 0


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--root", type=Path, default=ROOT)
    ap.add_argument("--src", type=Path)
    ap.add_argument("--check-only", action="store_true", help="run all checks, write nothing")
    ap.add_argument("--show-literals", action="store_true", help="list the cells with literal numbers")
    a = ap.parse_args(argv)
    try:
        return run(a.root, a.src, check_only=a.check_only, show_literals=a.show_literals)
    except Violation as e:
        print(f"VIOLATION: {e}", file=sys.stderr)
        return 1


if __name__ == "__main__":
    sys.exit(main())
