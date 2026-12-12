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
"""
import argparse
import csv
import re
import sys
from pathlib import Path

sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import numbers_lint as nl  # noqa: E402

REPO = HERE.parents[1]
CLAIM_COLS = ["file", "claim_id", "anchor_regex", "key_name", "transform", "note"]
REPORT_COLS = ["file", "line", "col", "literal", "kind", "status", "claim_id", "key_name", "key_value", "context"]
SUMMARY_COLS = ["file", "n_tokens", "n_linked_ok", "n_linked_mismatch", "n_anchor_missing", "n_flagged_unlinked",
                "n_linked_mismatch_known"]
EXTRA_DOCS = ["read_based/*_headlines.md", "loci/wbps_validation.md"]     # summary-like documents (relative to results/)
KNOWN = "known_mismatch_not_editable"
NUM_RX = re.compile(r"\d{1,3}(?:,\d{3})+(?:\.\d+)?|\d+(?:\.\d+)?")


def read_tsv(path):
    with open(path, newline="", encoding="utf-8") as fh:
        return list(csv.DictReader((ln for ln in fh if not ln.startswith("#")), delimiter="\t"))


def find_summaries(results_dir: Path):
    found = {p for p in results_dir.rglob("SUMMARY.md") if p.relative_to(results_dir).parts[0] != "integrated"}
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


def lint_summaries(claims, keys: dict, summaries, root: Path):
    report = []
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
            if m is None or kv is None or m.lastindex is None:
                report.append(dict(file=rel, line="", col="", literal="", kind="", status="anchor_missing",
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
                               status="linked_ok" if ok else ("linked_mismatch_known" if known else "linked_mismatch"),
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
        rows.append(dict(file=f, n_tokens=sum(r["status"] != "anchor_missing" for r in rr), n_linked_ok=st("linked_ok"),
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


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--claims", type=Path, default=HERE / "summary_number_claims.tsv")
    ap.add_argument("--key-numbers", type=Path, default=REPO / "results/integrated/key_numbers.tsv")
    ap.add_argument("--results-dir", type=Path, default=REPO / "results")
    ap.add_argument("--root", type=Path, default=REPO, help="paths in the claims file are relative to this")
    ap.add_argument("--out-dir", type=Path, default=REPO / "results/integrated")
    a = ap.parse_args(argv)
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
        if r["status"] == "linked_mismatch_known":
            print(f"{r['file']}:{r['line']}: linked_mismatch_known (not failing; not editable here, report to the owner): "
                  f"claim {r['claim_id']} ({r['key_name']} = {r['key_value']!r}); found {r['literal']!r}", file=sys.stderr)
    tot = {s: sum(r["status"] == s for r in report)
           for s in ("linked_ok", "linked_mismatch", "linked_mismatch_known", "anchor_missing", "flagged_unlinked")}
    print(f"11_lint_summaries: {len(summaries)} summaries, {len(claims)} claims; {tot}", file=sys.stderr)
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main())
