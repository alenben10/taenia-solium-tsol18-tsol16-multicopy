#!/usr/bin/env python3
"""PROTOTYPE numbers lint for workflow/11_integration/synthesis_template.md (review point R3-27).

Claim being enforced: "every number in SYNTHESIS.md comes from results/integrated/key_numbers.tsv or from a
generated table". The lint therefore reports every number-like literal in the TEMPLATE that is not
  (a) inside a renderer placeholder  {{name}}  or  {{TABLE:<id>}}  (syntax of 10_render_synthesis.py:117),
  (b) covered by a built-in exemption (below), or
  (c) inside a span matched by a row of the reviewed allow-list (--allowlist).

What is a "number" (each reported with a `kind`):
  digit   a digit run, optionally with thousands separators, decimals, scientific notation, a sign or an
          approximation prefix (~ ≈ < > ≤ ≥), and a trailing unit-ish suffix (%, ×, x, -fold);
  range   NUM–NUM / NUM-NUM / NUM to NUM            (56–86 %, 1–119, 10–20, "8 to 24")
  ratio   NUM/NUM[/NUM]                              (7,896/7,896, 90/70/50)
  word    written-out cardinal / multiplicative words (one … twenty, thirty … ninety, hundred, thousand, dozen,
          twice, twofold … tenfold, half) -- they carry results too ("Two of the 14", "three TSO45-type genes")
  code_number   an inline code span whose content is only a number (`0.051`): code spans are otherwise exempt
  stat_symbol   (only with --forbid-stat-symbols) "p =", "q =", "z =", "BH q", "|z|" in prose or around a placeholder:
          review M7 removes p/q/z from text and tables, so they must not come back through the template.
  stat_key      (only with --forbid-stat-symbols) a placeholder whose key names a p/q/z statistic
          ({{oaf_mwu_bh_q}}, {{adhesome_z_tsol__strict}}, ...). Values that embed "p = ..." inside a key
          (enrich_lineage__*) can only be caught on the rendered text; the integrated lint must check that too.

Built-in exemptions (not configurable; they are syntax, not content):
  - renderer placeholders {{...}};
  - inline code spans `...` (file names, column names) and fenced code blocks, except `code_number` above;
  - URLs (http/https/ftp) and the target of Markdown links  ](...)  ;
  - Markdown heading numbers "## 3." and ordered-list markers "1. ";
  - identifiers: a digit run glued (no space, no hyphen) to a letter or underscore, e.g. TsM_000390400, PF20805,
    GCA_001870725.1, PRJNA170813, WBPS19, TSOL18, metazoa_odb12, log2, F2, C05, 2026_04 -- EXCEPT when the token is
    number+unit (13x, 8kb, 151aa, 10k, 2Mb), which is reported as a digit literal.

Allow-list (TSV, header required): id, class, pattern, reason
  class   closed vocabulary: identifier software_version database_release date section_ref method_threshold
          method_parameter unit study_design legacy_parameter structural_word
          ("result" is not a class: result-bearing numbers must become key_numbers.tsv keys, never allow-list rows)
  pattern Python regular expression searched in the raw template line; a literal is exempt when its whole span lies
          inside one match. A pattern must anchor on context: every one of its matches in the template must contain
          a letter or one of § ≤ ≥ < > = ' -- a bare-number pattern (e.g. 0\\.051) is rejected (exit 2).
  An allow-list row that matches nothing in the template is reported as `unused` (exit 2 with --strict-allowlist).

Usage (read-only; writes only --tsv):
  python -B workflow/repo_tools/numbers_lint_prototype.py --template workflow/11_integration/synthesis_template.md \
      --allowlist workflow/repo_tools/numbers_lint_allowlist.draft.tsv [--tsv out.tsv] [--forbid-stat-symbols]
Exit: 0 clean, 1 offending literals, 2 bad allow-list.
The integration team should move this logic into 10_render_synthesis.py (run before rendering) and own the
allow-list (workflow/11_integration/numbers_lint_allowlist.tsv); see reviews/round1/implementation/
spec_integration_items.md.
"""
from __future__ import annotations

import argparse
import csv
import re
import sys
from dataclasses import dataclass
from pathlib import Path

sys.dont_write_bytecode = True

CLASSES = {"identifier", "software_version", "database_release", "date", "section_ref", "method_threshold",
           "method_parameter", "unit", "study_design", "legacy_parameter", "structural_word"}

PLACEHOLDER = re.compile(r"\{\{[^}]+\}\}")                      # 10_render_synthesis.py:117
CODE_SPAN = re.compile(r"`[^`]*`")
URL = re.compile(r"(?:https?|ftp)://\S+|\]\([^)]*\)")
HEADING_NUM = re.compile(r"^(#{1,6}\s+)(\d+(?:\.\d+)*\.?)(?=\s)")
OLIST = re.compile(r"^(\s*)(\d+\.)(?=\s)")

_NUM = r"(?:\d{1,3}(?:,\d{3})+|\d+)(?:\.\d+)*(?:[eE][-−]?\d+)?"
_PRE = r"(?:[~≈]\s?|[<>≤≥]\s?|[-−+])?"
_SUF = r"(?:\s?%|\s?×|x\b|-fold\b)?"
# ratio first (7,896/7,896; 90/70/50), then single number or range (56–86, 1–119, 8 to 24)
NUMBER = re.compile(rf"{_PRE}{_NUM}(?:/{_NUM})+{_SUF}|{_PRE}{_NUM}(?:\s?(?:–|—|-|to)\s?{_NUM})?{_SUF}")
UNIT_TOKEN = re.compile(r"^\d+(?:\.\d+)?(?:x|kb|Mb|Gb|bp|aa|nt|k|M|kDa)$")
WORDS = ("one two three four five six seven eight nine ten eleven twelve thirteen fourteen fifteen sixteen "
         "seventeen eighteen nineteen twenty thirty forty fifty sixty seventy eighty ninety hundred thousand "
         "dozen twice half twofold threefold fourfold fivefold tenfold").split()
WORD = re.compile(r"\b(" + "|".join(WORDS) + r")\b", re.IGNORECASE)
STAT = re.compile(r"(?:\b[pqz]\s*(?:=|<|≤)|\bBH q\b|\|z\|)")
STAT_KEY = re.compile(r"\{\{\s*([^}]*(?:_z_|_z(?=\s*\})|z_tsol|bh_q|_q(?=\s*\})|_p(?=\s*\})|mwu|pvalue|fisher_p)[^}]*)\}\}")
ANCHOR = re.compile(r"[A-Za-z§≤≥<>=']")


@dataclass
class Finding:
    line: int
    col: int
    literal: str
    kind: str
    context: str


def mask(s: str, spans) -> str:
    out = list(s)
    for a, b in spans:
        for i in range(a, b):
            out[i] = "\0"
    return "".join(out)


def load_allowlist(path: Path):
    rows, errors = [], []
    with open(path, newline="") as fh:
        rd = csv.DictReader(fh, delimiter="\t")
        need = {"id", "class", "pattern", "reason"}
        if not need <= set(rd.fieldnames or []):
            raise SystemExit(f"allow-list {path} needs columns {sorted(need)}")
        for r in rd:
            if not r["id"] or r["id"].startswith("#"):
                continue
            if r["class"] not in CLASSES:
                errors.append(f"{r['id']}: class {r['class']!r} not in {sorted(CLASSES)}")
            if not r["reason"].strip():
                errors.append(f"{r['id']}: empty reason")
            try:
                r["rx"] = re.compile(r["pattern"])
            except re.error as e:
                errors.append(f"{r['id']}: bad regex ({e})")
                continue
            rows.append(r)
    return rows, errors


def lint(text: str, allow, forbid_stats=False):
    findings, used, bad_anchor = [], {r["id"]: 0 for r in allow}, set()
    in_fence = False
    for ln, raw in enumerate(text.splitlines(), 1):
        if raw.lstrip().startswith("```"):
            in_fence = not in_fence
            continue
        if in_fence:
            continue
        spans = []
        for rx in (PLACEHOLDER, URL):
            spans += [m.span() for m in rx.finditer(raw)]
        for m in CODE_SPAN.finditer(raw):
            inner = m.group()[1:-1].strip()
            if re.fullmatch(_PRE + _NUM + _SUF, inner):
                findings.append(Finding(ln, m.start() + 1, m.group(), "code_number", raw.strip()))
            spans.append(m.span())
        for rx in (HEADING_NUM, OLIST):
            m = rx.match(raw)
            if m:
                spans.append(m.span(2))
        allowed = []
        for r in allow:
            for m in r["rx"].finditer(raw):
                if m.end() == m.start():
                    continue
                used[r["id"]] += 1
                if not ANCHOR.search(m.group()):
                    bad_anchor.add(r["id"])
                allowed.append(m.span())
        s = mask(raw, spans)

        def exempt(a, b):
            return any(x <= a and b <= y for x, y in allowed)

        for m in NUMBER.finditer(s):
            a, b = m.span()
            lit = m.group()
            if lit[0] in "-−" and a > 0 and s[a - 1].isalnum():   # "module-08": a hyphen, not a minus sign
                a, lit = a + 1, lit[1:]
            core = re.sub(r"^[~≈<>≤≥\-−+]\s?", "", lit)
            # identifier: glued to a letter/underscore (or a dot-version of such a token), unless number+unit
            left = s[a - 1] if a > 0 else " "
            right = s[b] if b < len(s) else " "
            token = re.search(r"[A-Za-z0-9_.]*$", s[:a]).group() + core + re.match(r"[A-Za-z0-9_]*", s[b:]).group()
            glued = bool(re.match(r"[A-Za-z_]", left)) or bool(re.match(r"[A-Za-z_]", right)) or \
                (left == "." and re.search(r"[A-Za-z_]\S*\.$", s[:a]) is not None)
            if glued:
                if UNIT_TOKEN.match(token.strip(".")):
                    pass                                   # number + unit glued: still a literal
                else:
                    continue
            if "\0" in lit:
                continue
            if exempt(a, b):
                continue
            kind = "range" if re.search(r"\d\s?(?:–|—|-|to)\s?\d", lit) else ("ratio" if "/" in lit else "digit")
            findings.append(Finding(ln, a + 1, lit.strip(), kind, raw.strip()))
        for m in WORD.finditer(s):
            if exempt(*m.span()):
                continue
            findings.append(Finding(ln, m.start() + 1, m.group(), "word", raw.strip()))
        if forbid_stats:
            for m in STAT.finditer(mask(raw, [p.span() for p in CODE_SPAN.finditer(raw)])):
                findings.append(Finding(ln, m.start() + 1, m.group(), "stat_symbol", raw.strip()))
            for m in STAT_KEY.finditer(raw):
                findings.append(Finding(ln, m.start() + 1, m.group(), "stat_key", raw.strip()))
    findings.sort(key=lambda f: (f.line, f.col))
    return findings, used, bad_anchor


def ctx(f: Finding, width=50):
    i = f.col - 1
    s = f.context
    j = s.find(f.literal)
    i = j if j >= 0 else 0
    return s[max(0, i - width): i + len(f.literal) + width].replace("\t", " ")


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--template", required=True, type=Path)
    ap.add_argument("--allowlist", required=True, type=Path)
    ap.add_argument("--tsv", type=Path, help="write findings table here")
    ap.add_argument("--forbid-stat-symbols", action="store_true")
    ap.add_argument("--strict-allowlist", action="store_true", help="unused allow-list rows are an error")
    a = ap.parse_args(argv)
    allow, errors = load_allowlist(a.allowlist)
    text = a.template.read_text(encoding="utf-8")
    findings, used, bad_anchor = lint(text, allow, a.forbid_stat_symbols)
    for rid in sorted(bad_anchor):
        errors.append(f"{rid}: pattern matches a bare number in the template (no context anchor)")
    unused = [rid for rid, n in used.items() if n == 0]
    if a.tsv:
        with open(a.tsv, "w", newline="") as fh:
            w = csv.writer(fh, delimiter="\t", lineterminator="\n", quoting=csv.QUOTE_NONE, escapechar="\\")
            w.writerow(["line", "col", "literal", "kind", "context"])
            for f in findings:
                w.writerow([f.line, f.col, f.literal, f.kind, ctx(f)])
    for f in findings:
        print(f"{a.template}:{f.line}:{f.col}: {f.kind}: {f.literal!r}  …{ctx(f, 35)}…")
    by = {}
    for f in findings:
        by[f.kind] = by.get(f.kind, 0) + 1
    print(f"\n{len(findings)} offending literal(s) {by}; allow-list rows {len(allow)}, unused {len(unused)}"
          + (f" {unused}" if unused else ""), file=sys.stderr)
    for e in errors:
        print("ALLOW-LIST ERROR:", e, file=sys.stderr)
    if errors or (a.strict_allowlist and unused):
        return 2
    return 1 if findings else 0


if __name__ == "__main__":
    sys.exit(main())
