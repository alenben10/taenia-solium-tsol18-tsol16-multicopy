#!/usr/bin/env python3
"""Numbers lint for module 11 (review point R3-27; spec: reviews/round1/implementation/spec_integration_items.md).

Claim enforced: "every number in SYNTHESIS.md comes from results/integrated/key_numbers.tsv or from a generated
table". Three checks share ONE tokenizer and ONE set of built-in exemptions (this module):

1. Template lint (`lint_file`, run first by 10_render_synthesis.py): every number-like literal of
   synthesis_template.md that is not inside a renderer placeholder, not covered by a built-in exemption and not
   inside a span matched by a row of the reviewed allow-list (numbers_lint_allowlist.tsv) is a finding.
2. Rendered-text check (`check_rendered`, run by 10_render_synthesis.py after substitution): see its docstring.
3. Module-summary tokens (`tokens`, used by 11_lint_summaries.py): the same tokenizer without an allow-list.

What counts as a number (kind):
  digit        digit run (thousands separators, decimals, multi-dot, scientific notation, sign, approximation or
               comparison prefix ~ ≈ < > ≤ ≥, unit suffix % × x -fold); a number glued to a unit (13x, 8kb, 151aa,
               10k, 2Mb, 18kDa) is a digit, not an identifier
  range        NUM–NUM, NUM-NUM, NUM—NUM, NUM to NUM
  ratio        NUM/NUM[/NUM...]
  word         one ... twenty, thirty ... ninety, hundred, thousand, dozen, twice, half, twofold ... tenfold
  code_number  an inline code span whose whole content is a number (`0.051`)
  stat_symbol  p =, q =, z =, p <, BH q, |z| in prose (forbidden by default: the statistics were withdrawn, M7)
  stat_key     a placeholder whose key names a p/q/z statistic (_z_, z_tsol, bh_q, _q, _p, mwu, pvalue, fisher_p)
Built-in exemptions (syntax, not content; not configurable): renderer placeholders (PLACEHOLDER_RX, shared with
10_render_synthesis.py), inline code spans and fenced code blocks (except code_number), URLs and Markdown link
targets, Markdown heading numbers and ordered-list markers, identifiers (a digit run glued to a letter or
underscore, plus its dotted version suffix: TsM_000390400, PF20805, GCA_001870725.1, WBPS19, log2, 2026_04).
HTML comments are NOT exempt.

Allow-list (TSV: id, class, pattern, reason). `class` is a closed vocabulary (CLASSES) without a `result` class;
`pattern` is a regex searched in the raw line, and a literal is exempt only if its whole span lies inside one match;
every match must carry context (a letter or one of § ≤ ≥ < > = '), so a bare-number pattern is rejected; an
allow-list row that matches nothing is an error; `reason` must be non-empty. Allow-list errors raise
AllowlistError (exit 2 of the CLI and of the renderer); literal findings give exit 1 (CLI) / 3 (renderer).
No inline pragmas (decision of the spec). Deterministic; reads only the template and the allow-list.

CLI:  python workflow/11_integration/numbers_lint.py [--template T] [--allowlist A] [--tsv out.tsv]
"""
from __future__ import annotations

import argparse
import csv
import re
import sys
from dataclasses import dataclass
from pathlib import Path

HERE = Path(__file__).resolve().parent
TEMPLATE = HERE / "synthesis_template.md"
ALLOWLIST = HERE / "numbers_lint_allowlist.tsv"

CLASSES = frozenset({"identifier", "software_version", "database_release", "date", "section_ref", "method_threshold",
                     "method_parameter", "unit", "study_design", "legacy_parameter", "structural_word"})

PLACEHOLDER_RX = r"\{\{([^}]+)\}\}"            # the renderer's substitution regex (10_render_synthesis.py)
PLACEHOLDER = re.compile(PLACEHOLDER_RX)
CODE_SPAN = re.compile(r"`[^`]*`")
URL = re.compile(r"(?:https?|ftp)://\S+|\]\([^)]*\)")
HEADING_NUM = re.compile(r"^(#{1,6}\s+)(\d+(?:\.\d+)*\.?)(?=\s)")
OLIST = re.compile(r"^(\s*)(\d+\.)(?=\s)")

_NUM = r"(?:\d{1,3}(?:,\d{3})+|\d+)(?:\.\d+)*(?:[eE][-−]?\d+)?"
_PRE = r"(?:[~≈]\s?|[<>≤≥]\s?|[-−+])?"
_SUF = r"(?:\s?%|\s?×|x\b|-fold\b)?"
NUMBER = re.compile(rf"{_PRE}{_NUM}(?:/{_NUM})+{_SUF}|{_PRE}{_NUM}(?:\s?(?:–|—|-|to)\s?{_NUM})?{_SUF}")
UNIT_TOKEN = re.compile(r"^\d+(?:\.\d+)?(?:x|kb|Mb|Gb|bp|aa|nt|k|M|kDa)$")
WORDS = ("one two three four five six seven eight nine ten eleven twelve thirteen fourteen fifteen sixteen "
         "seventeen eighteen nineteen twenty thirty forty fifty sixty seventy eighty ninety hundred thousand "
         "dozen twice half twofold threefold fourfold fivefold tenfold").split()
WORD = re.compile(r"\b(" + "|".join(WORDS) + r")\b", re.IGNORECASE)
STAT = re.compile(r"(?:\b[pqz]\s*(?:=|<|≤)|\bBH q\b|\|z\|)")
STAT_KEY = re.compile(r"\{\{\s*([^}]*(?:_z_|_z(?=\s*\})|z_tsol|bh_q|_q(?=\s*\})|_p(?=\s*\})|mwu|pvalue|fisher_p)[^}]*)\}\}")
ANCHOR = re.compile(r"[A-Za-z§≤≥<>=']")
NUMERIC_KINDS = ("digit", "range", "ratio", "word", "code_number")

# sentinels used by the renderer to mark substituted values and generated tables (never in template or values)
V_OPEN, V_SEP, V_CLOSE = "\x02", "\x1f", "\x03"
T_OPEN, T_SEP, T_CLOSE = "\x0e", "\x1f", "\x0f"
SENTINELS = (V_OPEN, V_CLOSE, T_OPEN, T_CLOSE, V_SEP)


class AllowlistError(ValueError):
    """The allow-list itself is invalid (bad class, bare-number pattern, unused row, ...)."""


@dataclass(frozen=True)
class Finding:
    line: int
    col: int
    literal: str
    kind: str
    context: str

    def format(self, name: str = "synthesis_template.md") -> str:
        return f"{name}:{self.line}:{self.col}: {self.kind}: {self.literal!r}  …{excerpt(self, 35)}…"


def excerpt(f: Finding, width: int = 50) -> str:
    s = f.context
    i = s.find(f.literal)
    i = max(i, 0)
    return s[max(0, i - width): i + len(f.literal) + width].replace("\t", " ")


def _mask(s: str, spans) -> str:
    out = list(s)
    for a, b in spans:
        for i in range(a, b):
            out[i] = "\0"
    return "".join(out)


def load_allowlist(path) -> list[dict]:
    """Read and validate the allow-list (static checks). Raises AllowlistError."""
    path = Path(path)
    rows, errors = [], []
    with open(path, newline="", encoding="utf-8") as fh:
        rd = csv.DictReader((ln for ln in fh if not ln.startswith("#")), delimiter="\t")
        need = {"id", "class", "pattern", "reason"}
        if not need <= set(rd.fieldnames or []):
            raise AllowlistError(f"allow-list {path} needs columns {sorted(need)}")
        seen = set()
        for r in rd:
            rid = (r.get("id") or "").strip()
            if not rid:
                continue
            if rid in seen:
                errors.append(f"{rid}: duplicate id")
            seen.add(rid)
            if r["class"] not in CLASSES:
                errors.append(f"{rid}: class {r['class']!r} is not allowed (closed vocabulary: {sorted(CLASSES)}; "
                              "result-bearing numbers must be key_numbers.tsv keys)")
            if not (r.get("reason") or "").strip():
                errors.append(f"{rid}: empty reason")
            try:
                r["rx"] = re.compile(r["pattern"])
            except re.error as e:
                errors.append(f"{rid}: bad regex ({e})")
                continue
            if r["rx"].fullmatch("") is not None:
                errors.append(f"{rid}: pattern matches the empty string")
            for probe in ("0.051", "17", "2.5×", "56–86 %", "1,066,030"):
                if r["rx"].fullmatch(probe):
                    errors.append(f"{rid}: pattern matches the bare number {probe!r} (no context anchor)")
                    break
            rows.append(r)
    if errors:
        raise AllowlistError("; ".join(errors))
    return rows


def _scan_line(raw: str, ln: int, allow, forbid_stats: bool, used: dict, bad_anchor: set) -> list[Finding]:
    found = []
    spans = []
    for rx in (PLACEHOLDER, URL):
        spans += [m.span() for m in rx.finditer(raw)]
    for m in CODE_SPAN.finditer(raw):
        inner = m.group()[1:-1].strip()
        if re.fullmatch(_PRE + _NUM + _SUF, inner):
            found.append(Finding(ln, m.start() + 1, m.group(), "code_number", raw.strip()))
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
            used[r["id"]] = used.get(r["id"], 0) + 1
            if not ANCHOR.search(m.group()):
                bad_anchor.add(r["id"])
            allowed.append(m.span())
    s = _mask(raw, spans)

    def exempt(a, b):
        return any(x <= a and b <= y for x, y in allowed)

    for m in NUMBER.finditer(s):
        a, b = m.span()
        lit = m.group()
        if lit[0] in "-−" and a > 0 and s[a - 1].isalnum():    # "module-08": a hyphen, not a minus sign
            a, lit = a + 1, lit[1:]
        core = re.sub(r"^[~≈<>≤≥\-−+]\s?", "", lit)
        left = s[a - 1] if a > 0 else " "
        right = s[b] if b < len(s) else " "
        token = re.search(r"[A-Za-z0-9_.]*$", s[:a]).group() + core + re.match(r"[A-Za-z0-9_]*", s[b:]).group()
        glued = bool(re.match(r"[A-Za-z_]", left)) or bool(re.match(r"[A-Za-z_]", right)) or \
            (left == "." and re.search(r"[A-Za-z_]\S*\.$", s[:a]) is not None)
        if glued and not UNIT_TOKEN.match(token.strip(".")):
            continue                                            # identifier
        if "\0" in lit or exempt(a, b):
            continue
        kind = "range" if re.search(r"\d\s?(?:–|—|-|to)\s?\d", lit) else ("ratio" if "/" in lit else "digit")
        found.append(Finding(ln, a + 1, lit.strip(), kind, raw.strip()))
    for m in WORD.finditer(s):
        if not exempt(*m.span()):
            found.append(Finding(ln, m.start() + 1, m.group(), "word", raw.strip()))
    if forbid_stats:
        for m in STAT.finditer(_mask(raw, [p.span() for p in CODE_SPAN.finditer(raw)])):
            found.append(Finding(ln, m.start() + 1, m.group(), "stat_symbol", raw.strip()))
        for m in STAT_KEY.finditer(raw):
            found.append(Finding(ln, m.start() + 1, m.group(), "stat_key", raw.strip()))
    return found


def lint(text: str, allow=(), forbid_stats: bool = True, strict_allowlist: bool = True) -> list[Finding]:
    """Lint one text. Raises AllowlistError when an allow-list row matches a bare number or (strict) nothing."""
    findings, used, bad_anchor = [], {r["id"]: 0 for r in allow}, set()
    in_fence = False
    for ln, raw in enumerate(text.splitlines(), 1):
        if raw.lstrip().startswith("```"):
            in_fence = not in_fence
            continue
        if in_fence:
            continue
        findings += _scan_line(raw, ln, allow, forbid_stats, used, bad_anchor)
    errors = [f"{rid}: pattern matches a bare number in the text (no context anchor)" for rid in sorted(bad_anchor)]
    if strict_allowlist:
        errors += [f"{rid}: allow-list row matches nothing (remove it)" for rid, n in sorted(used.items()) if n == 0]
    if errors:
        raise AllowlistError("; ".join(errors))
    findings.sort(key=lambda f: (f.line, f.col, f.kind))
    return findings


def lint_file(template=TEMPLATE, allowlist=ALLOWLIST, forbid_stats: bool = True,
              strict_allowlist: bool = True) -> list[Finding]:
    allow = load_allowlist(allowlist) if allowlist else []
    return lint(Path(template).read_text(encoding="utf-8"), allow, forbid_stats, strict_allowlist)


def tokens(text: str) -> list[Finding]:
    """Every number-like token of a text (same tokenizer and built-in exemptions, no allow-list, no stat checks)."""
    return [f for f in lint(text, (), forbid_stats=False, strict_allowlist=False) if f.kind in NUMERIC_KINDS]


# --------------------------------------------------------------------------------------- rendered-text check
def mark_value(key: str, value: str) -> str:
    return f"{V_OPEN}{key}{V_SEP}{value}{V_CLOSE}"


def mark_table(tid: str, content: str) -> str:
    return f"{T_OPEN}{tid}{T_SEP}{content}{T_CLOSE}"


_VAL = re.compile(re.escape(V_OPEN) + r"([^" + V_SEP + r"]*)" + re.escape(V_SEP) + r"([^" + V_CLOSE + r"]*)" + re.escape(V_CLOSE))
_TAB = re.compile(re.escape(T_OPEN) + r"([^" + T_SEP + r"]*)" + re.escape(T_SEP) + r"(.*?)" + re.escape(T_CLOSE), re.S)


def strip_marks(marked: str) -> str:
    """The real output: sentinels removed, values and tables kept."""
    out = _TAB.sub(lambda m: m.group(2), marked)
    return _VAL.sub(lambda m: m.group(2), out)


def check_rendered(marked: str, template_text: str) -> list[Finding]:
    """Second pass on the rendered text (spec R3-27 c.3 and "every number in the prose is a substituted value").

    The renderer renders twice from the same substitution function: once plainly and once with every substituted
    value wrapped as V_OPEN key V_SEP value V_CLOSE and every generated table as T_OPEN id T_SEP table T_CLOSE
    (key / id = the raw placeholder content, e.g. `TABLE:loci`).
    Why this is rigorous (exact, not heuristic):
      (a) replacing every marked value by `{{key}}` and every marked table by `{{TABLE:id}}` must give back the
          template byte for byte (kind `render_mismatch` otherwise). Hence the rendered prose differs from the
          template ONLY at substituted values (which are key_numbers.tsv values) and generated tables; since the
          template itself passed the literal lint, the rendered prose minus substituted values contains no
          result literal. This also catches any number a table function or a later edit might leak into prose.
      (b) a statistic symbol (p =, q =, z =, BH q, |z|) must not appear in the rendered text outside generated
          tables, values included: a key value such as "OR 0.55 (p = 4.7e-04)" reaches the prose only through a
          placeholder and only the rendered text shows it (kind `rendered_stat_symbol`).
    Generated tables are produced by code from result tables; the renderer appends the source file(s) of each
    table under it, so their provenance is in SYNTHESIS.md itself."""
    found = []
    for s in SENTINELS:
        if s in template_text:
            found.append(Finding(0, 0, repr(s), "render_mismatch", "sentinel character in the template"))
    back = _TAB.sub(lambda m: "{{" + m.group(1) + "}}", marked)          # id = raw placeholder content
    back = _VAL.sub(lambda m: "{{" + m.group(1) + "}}", back)
    if back != template_text:
        bl, tl = back.splitlines(), template_text.splitlines()
        for i, (x, y) in enumerate(zip(bl, tl), 1):
            if x != y:
                found.append(Finding(i, 1, x[:80], "render_mismatch", f"template line: {y[:120]}"))
                break
        else:
            found.append(Finding(min(len(bl), len(tl)) + 1, 1, "(length)", "render_mismatch",
                                 f"rendered {len(bl)} lines vs template {len(tl)} lines"))
    prose = _TAB.sub(lambda m: "\n" * m.group(2).count("\n"), marked)        # keep line numbers
    prose = _VAL.sub(lambda m: m.group(2), prose)
    in_fence = False
    for ln, raw in enumerate(prose.splitlines(), 1):
        if raw.lstrip().startswith("```"):
            in_fence = not in_fence
            continue
        if in_fence:
            continue
        for m in STAT.finditer(_mask(raw, [p.span() for p in CODE_SPAN.finditer(raw)])):
            found.append(Finding(ln, m.start() + 1, m.group(), "rendered_stat_symbol", raw.strip()))
    return found


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--template", type=Path, default=TEMPLATE)
    ap.add_argument("--allowlist", type=Path, default=ALLOWLIST)
    ap.add_argument("--tsv", type=Path, help="write the findings table here")
    ap.add_argument("--allow-stat-symbols", action="store_true",
                    help="do NOT check p/q/z symbols and statistic keys (they are forbidden by default)")
    a = ap.parse_args(argv)
    try:
        found = lint_file(a.template, a.allowlist, forbid_stats=not a.allow_stat_symbols)
    except AllowlistError as e:
        print(f"ALLOW-LIST ERROR: {e}", file=sys.stderr)
        return 2
    if a.tsv:
        with open(a.tsv, "w", newline="", encoding="utf-8") as fh:
            w = csv.writer(fh, delimiter="\t", lineterminator="\n", quoting=csv.QUOTE_MINIMAL)
            w.writerow(["line", "col", "literal", "kind", "context"])
            for f in found:
                w.writerow([f.line, f.col, f.literal, f.kind, excerpt(f)])
    for f in found:
        print(f.format(a.template.name), file=sys.stderr)
    by = {}
    for f in found:
        by[f.kind] = by.get(f.kind, 0) + 1
    print(f"{len(found)} finding(s) {by}", file=sys.stderr)
    return 1 if found else 0


if __name__ == "__main__":
    sys.exit(main())
