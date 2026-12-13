#!/usr/bin/env python
"""Numbers check of every module summary against results/integrated/key_numbers.tsv (R3-27 (iii)).

    python workflow/11_integration/11_lint_summaries.py [--claims F] [--key-numbers F] [--results-dir D] [--out-dir D]

Summaries: every results/**/SUMMARY.md (incl. results/expression/splice_evidence/SUMMARY.md); results/integrated/ is
skipped (SYNTHESIS.md is checked by 10_render_synthesis.py, and this step must run without it). Summary-like documents
without a SUMMARY.md (EXTRA_DOCS: results/read_based/*_headlines.md, results/loci/wbps_validation.md) are linted too;
they are not owned by the integration team, so a claim on them may carry note `known_mismatch_not_editable...`, which
turns a mismatch there into the non-failing status linked_mismatch_known (on a SUMMARY.md it still fails).
Registered claims: summary_number_claims.tsv (file, claim_id, anchor_regex with ONE capture group for the number,
key_name, transform, note). For each claim the anchored number is extracted (first match in the file) and compared
with the key value after the transform:
  as-is     numbers equal after removing thousands separators / unit signs (ranges: both ends equal; '–' == '-')
  round-N   the key value rounded to N decimals equals the anchored number (N = 0, 1, 2, ...)
  percent   the key value (a fraction) x 100, rounded to the decimals of the anchored number
  nth-K[,T] the K-th number (1-based) of a compound key value ('13 / 217', '4.5 (4.0-6.5)', '2/223 vs 120/7438'),
            then transform T (default as-is)
Statuses (results/integrated/numbers_lint_report.tsv: file, line, col, literal, kind, status, claim_id, key_name,
key_value, context): linked_ok, linked_mismatch, linked_mismatch_known (EXTRA_DOCS only, see above), anchor_missing (one row per claim whose anchor is not found or whose
key is missing), flagged_unlinked (every other number-like token, same tokenizer and built-in exemptions as the
template lint, numbers_lint.tokens). Per-file counts: results/integrated/numbers_lint_summary.tsv.
Exit 1 if any linked_mismatch or anchor_missing; flagged_unlinked numbers do not fail (module-internal numbers are
checked by the modules' own tests, e.g. workflow/10_antigen_family/tests/check_summary_numbers.py).
Strict mode (S3-05 / S3-29 items 2-4; opt-in: --strict or ADHESOME_LINT_STRICT=1; run_all.sh passes it on): the same
outputs are written, then the run FAILS (exit 4, after the exit-1 conditions) and prints a to-do list if
  (i)   a module SUMMARY.md has no registered claim, or none of its registered claims is linked (anchor found);
  (ii)  any known mismatch remains (status linked_mismatch_known, i.e. a claim allow-listed with note
        `known_mismatch_not_editable...`);
  (iii) any key of key_numbers.tsv is parsed from another module's prose (status from_report_text).
Default paths follow the output-root override (outroot.py): key_numbers.tsv is read from, and the two reports are
written to, results/integrated/ or ADHESOME_INTEGRATED_OUT.

Documents outside results/ (round 2; figure legends and table renderings of the figure team, READ-ONLY here):
    python -B workflow/11_integration/11_lint_summaries.py --docs figures/legends.md 'tables/*.md' --out-dir DIR
lints exactly those files (globs relative to the repository root) instead of the module summaries: registered claims
on them (summary_number_claims.tsv) are checked as above, and every number-like token that equals the OLD value of a
key that was removed or changed against the committed round-1 table (key_numbers_removed.tsv / key_numbers_changes.tsv,
non-trivial values only) is reported as `stale_value` (the key name and its current value / replacement are given).
Reports go to DIR/numbers_lint_docs_report.tsv and DIR/numbers_lint_docs_summary.tsv (DIR must be given and must not
lie under figures/ or tables/); exit 0 (information) unless --strict, then exit 4 on any mismatch / stale value.
"""
import argparse
import csv
import os
import re
import sys
from pathlib import Path

sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import numbers_lint as nl  # noqa: E402
import outroot  # noqa: E402

REPO = HERE.parents[1]
CLAIM_COLS = ["file", "claim_id", "anchor_regex", "key_name", "transform", "note"]
REPORT_COLS = ["file", "line", "col", "literal", "kind", "status", "claim_id", "key_name", "key_value", "context"]
SUMMARY_COLS = ["file", "n_tokens", "n_linked_ok", "n_linked_mismatch", "n_anchor_missing", "n_flagged_unlinked",
                "n_linked_mismatch_known"]
EXTRA_DOCS = ["read_based/r2_*_headlines.md", "loci/wbps_validation.md",   # summary-like documents (relative to results/)
              "integrated/gene_models/R2_GENE_MODELS_REPORT.md"]
# round 2: documents that strict mode treats like a module SUMMARY.md (must carry registered, linked claims)
STRICT_REQUIRED_EXTRA = ["integrated/gene_models/R2_GENE_MODELS_REPORT.md"]
PENDING_B = "pending_phase_B"           # claim note prefix: phase B (four assemblies) rewrites the document
PHASE_B_DONE = ("results/loci_next/tsol_hua/tsol_hua.loci_final.tsv", "results/loci_next/tsol_pun/tsol_pun.loci_final.tsv",
                "results/loci_next/negctrl/negctrl_summary.tsv")
KNOWN = "known_mismatch_not_editable"
ENV_STRICT = "ADHESOME_LINT_STRICT"
STRICT_EXIT = 4
NUM_RX = re.compile(r"\d{1,3}(?:,\d{3})+(?:\.\d+)?|\d+(?:\.\d+)?")


def read_tsv(path):
    with open(path, newline="", encoding="utf-8") as fh:
        return list(csv.DictReader((ln for ln in fh if not ln.startswith("#")), delimiter="\t"))


def find_summaries(results_dir: Path):
    found = {p for p in results_dir.rglob("SUMMARY.md") if p.relative_to(results_dir).parts[0] != "integrated"
             and not any(x.startswith("superseded") for x in p.relative_to(results_dir).parts)}   # superseded*/: exempt
    for pat in EXTRA_DOCS:
        found |= set(results_dir.glob(pat))
    return sorted(found)


def _nums(s: str):
    s = s.replace("−", "-").replace("—", "–")
    parts = re.split(r"\s*(?:–|(?<=\d)-(?=\d)|\bto\b)\s*", s.strip())
    out = []
    for x in parts:
        x = re.sub(r"[,\s%×~≈]", "", x)
        x = re.sub(r"(?:x|-fold)$", "", x)
        out.append(float(x))
    return out


def _decimals(s: str) -> int:
    m = re.search(r"\.(\d+)", s.replace(",", ""))
    return len(m.group(1)) if m else 0


def compare(claimed: str, key_value: str, transform: str) -> bool:
    m = re.fullmatch(r"nth-(\d+)(?:,(.+))?", (transform or "").strip())
    if m:                                              # K-th number of a compound key value, then transform T
        nums = NUM_RX.findall(key_value)
        k = int(m.group(1))
        return 1 <= k <= len(nums) and compare(claimed, nums[k - 1], m.group(2) or "as-is")
    try:
        c = _nums(claimed)
        k = _nums(key_value)
    except ValueError:
        return claimed.strip() == key_value.strip()
    if len(c) != len(k):
        return False
    t = (transform or "as-is").strip()
    if t == "as-is":
        return all(abs(a - b) < 1e-9 for a, b in zip(c, k))
    m = re.fullmatch(r"round-(\d+)", t)
    if m:
        n = int(m.group(1))
        return all(abs(a - round(b, n)) < 1e-9 for a, b in zip(c, k))
    if t == "percent":
        n = _decimals(claimed)
        return all(abs(a - round(100 * b, n)) < 1e-9 for a, b in zip(c, k))
    raise ValueError(f"unknown transform {transform!r} (as-is, round-N, percent)")


def line_col(text: str, pos: int):
    line = text.count("\n", 0, pos) + 1
    return line, pos - (text.rfind("\n", 0, pos) + 1) + 1


def phase_b_done(root: Path) -> bool:
    return all((root / p).exists() for p in PHASE_B_DONE)


def lint_summaries(claims, keys: dict, summaries, root: Path):
    report = []
    pend_ok = not phase_b_done(root)        # pending_phase_B claims are non-failing only while phase B is incomplete
    by_file = {}
    for c in claims:
        miss = [k for k in CLAIM_COLS[:5] if not (c.get(k) or "").strip()]
        if miss:
            raise SystemExit(f"claims row {c.get('claim_id')!r}: empty {miss}")
        by_file.setdefault(c["file"], []).append(c)
    unknown = sorted(set(by_file) - {str(p.relative_to(root)) for p in summaries})
    for f in unknown:                                  # a claim on a file that is not a summary (or is missing)
        for c in by_file[f]:
            report.append(dict(file=f, line="", col="", literal="", kind="", status="anchor_missing",
                               claim_id=c["claim_id"], key_name=c["key_name"], key_value=keys.get(c["key_name"], ""),
                               context="file not found among results/**/SUMMARY.md and EXTRA_DOCS"))
    for p in summaries:
        rel = str(p.relative_to(root))
        text = p.read_text(encoding="utf-8")
        toks = nl.tokens(text)
        starts = []
        lines = text.split("\n")
        offs = [0]
        for ln in lines:
            offs.append(offs[-1] + len(ln) + 1)
        linked = {}
        for c in by_file.get(rel, []):
            kv = keys.get(c["key_name"])
            m = re.search(c["anchor_regex"], text, re.M)
            pend = pend_ok and (c.get("note") or "").strip().startswith(PENDING_B)
            if m is None or kv is None or m.lastindex is None:
                report.append(dict(file=rel, line="", col="", literal="", kind="", status=PENDING_B if pend else "anchor_missing",
                                   claim_id=c["claim_id"], key_name=c["key_name"], key_value=kv or "",
                                   context=("key not in key_numbers.tsv" if kv is None else "anchor_regex not found")
                                   + f": {c['anchor_regex']}"))
                continue
            a, b = m.span(1)
            ok = compare(m.group(1), kv, c["transform"])
            line, col = line_col(text, a)
            linked[(a, b)] = (c, kv, ok)
            starts.append((a, b))
            known = p.name != "SUMMARY.md" and (c.get("note") or "").strip().startswith(KNOWN)
            report.append(dict(file=rel, line=line, col=col, literal=m.group(1), kind="claim",
                               status="linked_ok" if ok else (PENDING_B if pend else ("linked_mismatch_known" if known else "linked_mismatch")),
                               claim_id=c["claim_id"],
                               key_name=c["key_name"], key_value=kv, context=lines[line - 1].strip()[:200]))
        for t in toks:
            a = offs[t.line - 1] + t.col - 1
            b = a + len(t.literal)
            if any(x <= a < y or x < b <= y for x, y in starts):
                continue                               # the anchored number itself (reported above)
            report.append(dict(file=rel, line=t.line, col=t.col, literal=t.literal, kind=t.kind, status="flagged_unlinked",
                               claim_id="", key_name="", key_value="", context=nl.excerpt(t, 60)))
    return report


def summarise(report, summaries, root):
    rows = []
    files = [str(p.relative_to(root)) for p in summaries] + sorted({r["file"] for r in report} -
                                                                   {str(p.relative_to(root)) for p in summaries})
    for f in files:
        rr = [r for r in report if r["file"] == f]
        st = lambda s: sum(r["status"] == s for r in rr)  # noqa: E731
        rows.append(dict(file=f, n_tokens=sum(r["status"] not in ("anchor_missing", PENDING_B) or r["kind"] == "claim" for r in rr), n_linked_ok=st("linked_ok"),
                         n_linked_mismatch=st("linked_mismatch"), n_anchor_missing=st("anchor_missing"),
                         n_flagged_unlinked=st("flagged_unlinked"), n_linked_mismatch_known=st("linked_mismatch_known")))
    return rows


def write(path: Path, rows, cols):
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=cols, delimiter="\t", lineterminator="\n", extrasaction="ignore")
        w.writeheader()
        for r in rows:
            w.writerow({k: str(r.get(k, "")).replace("\t", " ").replace("\n", " ") for k in cols})


def strict_findings(report, summaries, root, key_rows):
    """to-do list of strict mode: [(kind, item, detail)] for (i) summaries without registered / linked claims,
    (ii) remaining known mismatches, (iii) keys parsed from another module's prose (status from_report_text)."""
    todo = []
    for p in summaries:
        rel = str(p.relative_to(root))
        if p.name != "SUMMARY.md" and not any(rel == f"results/{x}" for x in STRICT_REQUIRED_EXTRA):
            continue
        rr = [r for r in report if r["file"] == rel and r["claim_id"]]
        linked = [r for r in rr if r["status"].startswith("linked_")]
        if not rr:
            todo.append(("summary_without_claims", rel, "no registered claim in summary_number_claims.tsv"))
        elif not linked:
            todo.append(("summary_without_linked_claims", rel, f"{len(rr)} registered claim(s), none anchored"))
    for r in report:
        if r["status"] == "linked_mismatch_known":
            todo.append(("known_mismatch", f"{r['file']}:{r['line']} claim {r['claim_id']}",
                         f"{r['key_name']} = {r['key_value']!r}; text says {r['literal']!r}"))
    for k in key_rows:
        if (k.get("status") or "").strip() == "from_report_text":
            todo.append(("key_from_prose", k["name"], f"value {k.get('value', '')!r} parsed from {k.get('source_file', '')}"))
    return todo


def strict_requested(flag: bool, env=None) -> bool:
    return bool(flag) or (os.environ if env is None else env).get(ENV_STRICT, "").strip() not in ("", "0")


def _nontrivial(v: str) -> bool:
    v = v.strip()
    if not v or not re.search(r"\d", v):
        return False
    if re.fullmatch(r"-?\d+", v.replace(",", "")):
        return abs(int(v.replace(",", ""))) >= 100
    return len(v) >= 4


def stale_values(out_dir: Path, keys: dict):
    """{old value: (key, replacement or current value)} of keys removed / changed against db8a989 (round 2). A removed
    key whose value lives on unchanged (renamed key, or a duplicate of the same quantity in the duplicate audit) is not
    stale."""
    old = {}
    rm, ch = out_dir / "key_numbers_removed.tsv", out_dir / "key_numbers_changes.tsv"
    alive = {}
    au = out_dir / "key_duplicate_quantity_audit.tsv"
    if au.exists():
        for r in read_tsv(au):
            if (r.get("table_a") or "").startswith("integrated (") and (r.get("value_b") or "").strip() == (r.get("value_a") or "").strip():
                alive[r["key_a"]] = r["key_b"]
    if rm.exists():
        for r in read_tsv(rm):
            if r["name"] in alive or (r.get("replaced_by") and keys.get(r["replaced_by"], "").strip() == r.get("old_value", "").strip()):
                continue
            if _nontrivial(r.get("old_value", "")):
                old.setdefault(r["old_value"].strip(), (r["name"], "removed; " + (r.get("replaced_by") or r.get("reason", ""))[:80]))
    if ch.exists():
        for r in read_tsv(ch):
            if r.get("change") == "value_changed" and _nontrivial(r.get("old_value", "")):
                old.setdefault(r["old_value"].strip(), (r["name"], "now " + r.get("new_value", "")[:80]))
    return old


def lint_docs(claims, keys, docs, root: Path, stale: dict):
    """registered claims on the given documents + stale-value tokens (read-only)."""
    report = lint_summaries(claims, keys, docs, root)
    rels = {str(p.relative_to(root)) for p in docs}
    report = [r for r in report if r["file"] in rels]
    for p in docs:
        rel = str(p.relative_to(root))
        text = p.read_text(encoding="utf-8")
        for v, (k, now) in stale.items():
            for m in re.finditer(r"(?<![\w.])" + re.escape(v) + r"(?![\w])", text):
                line, col = line_col(text, m.start())
                report.append(dict(file=rel, line=line, col=col, literal=v, kind="stale", status="stale_value", claim_id="",
                                   key_name=k, key_value=now, context=text.split("\n")[line - 1].strip()[:200]))
    return report


def main_docs(a) -> int:
    root = a.root.resolve()
    if a.out_dir is None:
        raise SystemExit("--docs needs --out-dir (reports are never written next to the documents)")
    out = a.out_dir.resolve()
    if any(str(out).startswith(str(root / d)) for d in ("figures", "tables")):
        raise SystemExit(f"--out-dir {out} lies under figures/ or tables/ (read-only for this lint)")
    docs = sorted({p.resolve() for g in a.docs for p in root.glob(g) if p.is_file()})
    if not docs:
        raise SystemExit(f"--docs matched no file: {a.docs}")
    kdir = a.key_numbers.parent
    keys = {r["name"]: r["value"] for r in read_tsv(a.key_numbers)}
    report = lint_docs(read_tsv(a.claims), keys, docs, root, stale_values(kdir, keys))
    summ = summarise(report, docs, root)
    for r in summ:
        r["n_stale_value"] = sum(x["status"] == "stale_value" and x["file"] == r["file"] for x in report)
    write(out / "numbers_lint_docs_report.tsv", report, REPORT_COLS)
    write(out / "numbers_lint_docs_summary.tsv", summ, SUMMARY_COLS + ["n_stale_value"])
    tot = {s: sum(r["status"] == s for r in report) for s in ("linked_ok", "linked_mismatch", "anchor_missing", "stale_value", "flagged_unlinked")}
    for r in report:
        if r["status"] in ("linked_mismatch", "anchor_missing", "stale_value"):
            print(f"{r['file']}:{r['line']}: {r['status']}: {r['literal']!r} ({r['key_name']}: {r['key_value']})", file=sys.stderr)
    print(f"11_lint_summaries --docs: {len(docs)} documents; {tot} (information only)", file=sys.stderr)
    bad = tot["linked_mismatch"] + tot["anchor_missing"] + tot["stale_value"]
    return STRICT_EXIT if (bad and strict_requested(a.strict)) else 0


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    out_default = outroot.integrated_dir()
    ap.add_argument("--claims", type=Path, default=HERE / "summary_number_claims.tsv")
    ap.add_argument("--key-numbers", type=Path, default=out_default / "key_numbers.tsv")
    ap.add_argument("--results-dir", type=Path, default=REPO / "results")
    ap.add_argument("--root", type=Path, default=REPO, help="paths in the claims file are relative to this")
    ap.add_argument("--out-dir", type=Path, default=None)
    ap.add_argument("--docs", nargs="+", default=None, help="lint these documents (globs relative to the repository "
                    "root, e.g. figures/legends.md 'tables/*.md') instead of the module summaries; read-only; needs --out-dir")
    ap.add_argument("--strict", action="store_true", help=f"fail on summaries without claims, known mismatches and "
                    f"keys parsed from prose (also: {ENV_STRICT}=1)")
    a = ap.parse_args(argv)
    if a.docs:
        return main_docs(a)
    if a.out_dir is None:
        a.out_dir = out_default
    claims = read_tsv(a.claims)
    keys = {r["name"]: r["value"] for r in read_tsv(a.key_numbers)}
    summaries = find_summaries(a.results_dir)
    report = lint_summaries(claims, keys, summaries, a.root.resolve())
    summ = summarise(report, summaries, a.root.resolve())
    write(a.out_dir / "numbers_lint_report.tsv", report, REPORT_COLS)
    write(a.out_dir / "numbers_lint_summary.tsv", summ, SUMMARY_COLS)
    bad = [r for r in report if r["status"] in ("linked_mismatch", "anchor_missing")]
    for r in bad:
        print(f"{r['file']}:{r['line']}: {r['status']}: claim {r['claim_id']} ({r['key_name']} = {r['key_value']!r}); "
              f"found {r['literal']!r}  {r['context'][:120]}", file=sys.stderr)
    for r in report:
        if r["status"] == PENDING_B:
            print(f"{r['file']}:{r['line']}: {PENDING_B} (not failing until phase B is complete): claim {r['claim_id']} "
                  f"({r['key_name']} = {r['key_value']!r}); found {r['literal']!r}", file=sys.stderr)
        if r["status"] == "linked_mismatch_known":
            print(f"{r['file']}:{r['line']}: linked_mismatch_known (not failing; not editable here, report to the owner): "
                  f"claim {r['claim_id']} ({r['key_name']} = {r['key_value']!r}); found {r['literal']!r}", file=sys.stderr)
    tot = {s: sum(r["status"] == s for r in report)
           for s in ("linked_ok", "linked_mismatch", "linked_mismatch_known", "anchor_missing", PENDING_B, "flagged_unlinked")}
    print(f"11_lint_summaries: {len(summaries)} summaries, {len(claims)} claims; {tot}", file=sys.stderr)
    if bad:
        return 1
    if strict_requested(a.strict):
        todo = strict_findings(report, summaries, a.root.resolve(), read_tsv(a.key_numbers))
        for kind, item, detail in todo:
            print(f"STRICT\t{kind}\t{item}\t{detail}", file=sys.stderr)
        print(f"11_lint_summaries --strict: {len(todo)} item(s) to clear "
              f"({', '.join(f'{k} {sum(t[0] == k for t in todo)}' for k in dict.fromkeys(t[0] for t in todo))})"
              if todo else "11_lint_summaries --strict: clean", file=sys.stderr)
        return STRICT_EXIT if todo else 0
    return 0


if __name__ == "__main__":
    sys.exit(main())
