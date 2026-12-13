"""tablelib: journal tables by script from the same inputs registry as the figures.

    import sys; from pathlib import Path; sys.path.insert(0, str(Path(__file__).resolve().parents[1]))   # in tables/
    import figio, tablelib
    def main():
        df = figio.load("some_input")
        ...                                            # build the table frame from registry inputs only
        tablelib.write_table("TableS4", out, title="... {num:key} ... {ref:fig_family}",
                             notes=(tablelib.Note("definition of the column", header="rate"),
                                    tablelib.Note("why this row is special", key="zam")),   # cells: Mark(v, "zam")
                             abbreviations="GA IIx, Illumina Genome Analyzer IIx",
                             column_labels={...}, species_columns=("species",), number_formats={"rate": 1},
                             group_column="group", cell_states=states)
    if __name__ == "__main__": figio.main_guard(main, "TableS4")

One table = one or more parts (Part); each part is its own grid with its own columns (A-102), and rows of a part can
be grouped by `group_column`, printed as bold spanner rows instead of a repeated first column (A-099, A-102).

write_table writes, into figio.table_outdir() (tables/ or tables/draft/) unless outdir is given:
  <TableID>.tsv        machine-readable raw values (a cell with a state and no value holds the state words); one TSV
                       per part when a table has parts with different columns (<TableID>_A.tsv ...)
  <TableID>.xlsx       the journal rendering of a long table (more than LONG_ROWS rows): sheet per part + 'About'
                       sheet (title, column dictionary, notes); written by the built-in OOXML writer (the env has
                       neither openpyxl nor xlsxwriter)
  <TableID>.md         GitHub Markdown: title, part headings, spanner rows, superscript note letters, notes
  <TableID>.docx       built from the script-generated template tables/template/reference.docx (Arial 8 pt, title
                       9 pt bold, three rules, repeated header row, widths per column, portrait unless the table needs
                       landscape, notes with superscript letters directly under the table, decimal tabs); a long
                       table's DOCX carries the title, the column dictionary and (if asked) the first rows
  <TableID>.lint.json  key numbers, references, names backend, wording findings, layout, open-test result
Cell conventions (A-101): not applicable -> en dash, not assessed -> "NA" (both defined in ONE note line, with the
abbreviations, last); not detected stays in words. Every printed text passes the wording check
(figstyle.wording), the class-name check (figstyle.names), the process-word check (textlib) and, for authored text,
the typed-reference check; violations raise WordingError (strict) or send the table to draft. Species, genera and
gene / transcript names are italic everywhere (textlib.italic_spans, the shared name registry); protein spellings
are italic only in gene_columns. After writing, open_test() re-opens the DOCX (and XLSX) and checks the three rules,
fonts, repeated header, no shading, no vertical rules and no forbidden string; a failure fails the table.
"""
from __future__ import annotations

import json
import math
import numbers as _numbers
import re
import shutil
import subprocess
import sys
import tempfile
import zipfile
from dataclasses import dataclass, field
from pathlib import Path
from xml.etree import ElementTree as ET
from xml.sax.saxutils import escape as _xesc

import numpy as np
import pandas as pd

_HERE = str(Path(__file__).resolve().parent)
if _HERE not in sys.path:
    sys.path.insert(0, _HERE)
import figio  # noqa: E402
import textlib  # noqa: E402

EN_DASH, MINUS = "–", "−"
STATE_KEYS = {"not_seen": "not_seen", "not seen": "not_seen",           # a published variant in a library
              "not_detected": "not_detected", "not detected": "not_detected",
              "not_assessed": "not_assessed", "not assessed": "not_assessed",
              "not_applicable": "not_applicable", "not applicable": "not_applicable"}
STATE_WORDS = {"not_detected": "not detected", "not_assessed": "not assessed", "not_applicable": "not applicable"}
STATE_SYMBOL = {"not_detected": "not detected", "not_assessed": "NA", "not_applicable": EN_DASH}
SYMBOL_NOTE = {"not_applicable": f"{EN_DASH}, not applicable", "not_assessed": "NA, not assessed"}
OK_STATES = ("", "ok", None)


def _strip_symbol_defs(t: str) -> str:
    """the one note line that defines the en dash and NA may spell the states out"""
    for v in SYMBOL_NOTE.values():
        t = t.replace(v, " ")
    return t
TABLE_ID = re.compile(r"Table(S?)(\d+)")
LONG_ROWS = 60                       # above this a table is delivered as XLSX + TSV (A-104)
PT_MM = 25.4 / 72
FONT_PT, TITLE_PT = 8.0, 9.0
PAGE = {"portrait": dict(w=11906, h=16838, margin=1134), "landscape": dict(w=16838, h=11906, margin=850)}
TWIP_MM = 25.4 / 1440
CELL_PAD_MM = 2 * 57 * TWIP_MM       # left + right cell margin
TEMPLATE_REL = Path("tables") / "template" / "reference.docx"
W_NS = "http://schemas.openxmlformats.org/wordprocessingml/2006/main"
FONT = "Arial"


class WordingError(ValueError):
    pass


class TableError(RuntimeError):
    pass


def product_id(key: str) -> str:
    """the product (file) id of a table key, from figures/FIGURE_SET_FINAL.tsv: 'ts_variant_reads' -> 'TableS6'"""
    pid = textlib.product_id(key)
    if not TABLE_ID.fullmatch(pid):
        raise TableError(f"key {key!r} maps to {pid!r}, not a table id")
    return pid


def display_id(table_id: str) -> str:
    m = TABLE_ID.fullmatch(table_id)
    return f"Table {m.group(1)}{m.group(2)}" if m else table_id


# =============================================================================================== cell values
@dataclass
class Note:
    """a table note. With header=<column> (or a tuple of columns) its letter goes on that header cell; with key=...
    on every cell or spanner value wrapped as Mark(value, key); with title=True on the title. Without any of these
    it is a general note (no letter), printed before the lettered notes."""
    text: str
    key: str | None = None
    header: str | tuple | None = None
    part: str | None = None
    title: bool = False


class Mark:
    """a cell value that carries note keys: Mark(0, "zambia") prints 0 with the note letter of Note(key="zambia")"""

    def __init__(self, value, *keys: str):
        self.value, self.keys = value, tuple(keys)

    def __repr__(self):
        return f"Mark({self.value!r}, {', '.join(self.keys)})"


@dataclass
class Part:
    """one grid of a table (A-102: one grid per part when the columns differ)"""
    df: pd.DataFrame
    title: str = ""
    key: str = ""
    column_labels: dict = field(default_factory=dict)
    cell_states: object = None
    number_formats: dict = field(default_factory=dict)
    italic_columns: tuple = ()
    species_columns: tuple = ()
    gene_columns: tuple = ()
    group_column: str | None = None
    column_widths: dict = field(default_factory=dict)     # mm, optional per column
    column_notes: dict = field(default_factory=dict)      # definitions for the column dictionary
    align: dict = field(default_factory=dict)             # column -> left | decimal | center
    printed: object = "auto"                              # auto | all | dictionary | int | DataFrame (subset)
    printed_states: object = None
    identifier_columns: tuple = ()                        # identifiers / paths: exempt from the process-word check
    hidden_columns: tuple = ()                            # key columns: TSV / XLSX only, never printed
    verbatim_columns: tuple = ()                          # source text quoted verbatim: XLSX / TSV only, exempt from
                                                          # the wording checks; findings counted in the lint


def _is_empty(x) -> bool:
    if x is None:
        return True
    if isinstance(x, (tuple, list, Mark)):
        return False
    if isinstance(x, str):
        return x.strip() == ""
    try:
        return bool(pd.isna(x))
    except (TypeError, ValueError):
        return False


def _minus(s: str) -> str:
    return re.sub(r"(?<![\w])-(?=\d)", MINUS, s)


def _fmt_int(x) -> str:
    return _minus(f"{int(x):,}")


def _fmt_number(x, spec, col: str) -> str:
    """one numeric value; spec: None (integers only), int (decimals), str format, callable"""
    if callable(spec):
        return str(spec(x))
    if isinstance(spec, int) and not isinstance(spec, bool):
        return _minus(f"{float(x):,.{spec}f}")
    if isinstance(spec, str) and spec not in ("range",):
        return _minus(spec.format(x))
    xf = float(x)
    if math.isfinite(xf) and xf.is_integer():
        return _fmt_int(xf)
    raise TableError(f"column {col!r} holds the non-integer value {x!r}: give number_formats[{col!r}] "
                     f"(decimals, a format string or a callable); nothing is rounded silently")


def _parse_range(v):
    if isinstance(v, (tuple, list)) and len(v) == 2:
        return v[0], v[1]
    if isinstance(v, str):
        m = re.fullmatch(r"\s*(-?[\d.,]+)\s*(?:-|–|\.\.|to)\s*(-?[\d.,]+)\s*", v)
        if m:
            return m.group(1).replace(",", ""), m.group(2).replace(",", "")
    raise TableError(f"not a range (two values): {v!r}")


def _as_number(v):
    if isinstance(v, (bool, np.bool_)):
        return None
    if isinstance(v, _numbers.Number):
        return v
    if isinstance(v, str):
        try:
            return float(v.replace(",", "")) if re.fullmatch(r"\s*-?[\d,]*\.?\d+(e-?\d+)?\s*", v) else None
        except ValueError:
            return None
    return None


def _num_or_str(v):
    n = _as_number(v) if isinstance(v, str) else v
    return n if n is not None else v


def format_cell(v, col: str, spec=None) -> str:
    """display text of one non-empty raw value"""
    if spec == "range" or isinstance(v, (tuple, list)):
        lo, hi = _parse_range(v)
        inner = spec if spec not in (None, "range") else None
        return f"{format_cell(_num_or_str(lo), col, inner)}{EN_DASH}{format_cell(_num_or_str(hi), col, inner)}"
    if isinstance(v, (bool, np.bool_)):
        return "yes" if v else "no"
    if isinstance(v, _numbers.Number):
        return _fmt_number(v, spec, col)
    if spec is not None and isinstance(v, str) and _as_number(v) is not None:
        return _fmt_number(_as_number(v), spec, col)
    return str(v)


def fmt_mb(bp) -> str:
    """number_formats callable: bases -> '25.8 Mb' (A-105)"""
    return textlib.mb(bp, 1)


PERCENT_SPACE = re.compile(r"(\d)[    ]+%")


def unspace_percent(s: str) -> str:
    """digit + spaces + '%' -> digit + '%' (the paper writes per cent unspaced); '(%)' stays"""
    return PERCENT_SPACE.sub(r"\1%", s)


# =============================================================================================== rich text
# a segment: (text, italic, bold, superscript); a cell line: list of segments; a cell: list of lines
def _segments(text: str, *, italic_all=False, bold=False, gene_context=False) -> list[tuple]:
    if not text:
        return []
    if italic_all:
        return [(text, True, bold, False)]
    spans = textlib.italic_spans(text, gene_context=gene_context)
    out, k = [], 0
    for a, b in spans:
        if a > k:
            out.append((text[k:a], False, bold, False))
        out.append((text[a:b], True, bold, False))
        k = b
    if k < len(text):
        out.append((text[k:], False, bold, False))
    return out


def _plain(lines) -> str:
    return "\n".join("".join(s[0] for s in ln) for ln in lines)


def _sup(letters: list[str], bold=False) -> list[tuple]:
    return [(",".join(letters), False, bold, True)] if letters else []


# =============================================================================================== widths
# Helvetica / Arial advance widths (1/1000 em), ASCII 32-126; other characters 556
_W = [278, 278, 355, 556, 556, 889, 667, 191, 333, 333, 389, 584, 278, 333, 278, 278] + [556] * 10 + \
     [278, 278, 584, 584, 584, 556, 1015, 667, 667, 722, 722, 667, 611, 778, 722, 278, 500, 667, 556, 833, 722, 778,
      667, 778, 722, 667, 611, 722, 667, 944, 667, 667, 611, 278, 278, 278, 469, 556, 333, 556, 556, 500, 556, 556,
      278, 556, 556, 222, 222, 500, 222, 833, 556, 556, 556, 556, 333, 500, 278, 556, 500, 722, 500, 500, 500, 334,
      260, 334, 584]


def text_mm(s: str, pt: float = FONT_PT, bold: bool = False) -> float:
    u = sum(_W[ord(c) - 32] if 32 <= ord(c) <= 126 else 556 for c in s)
    return u / 1000 * pt * PT_MM * (1.07 if bold else 1.0)


def _words_mm(s: str, bold=False) -> float:
    return max((text_mm(w, bold=bold) for w in re.split(r"\s+", s) if w), default=0.0)


def _wrap_lines(s: str, width_mm: float, bold=False) -> int:
    n = 0
    for para in s.split("\n"):
        line, cnt = 0.0, 1
        for w in para.split(" "):
            ww = text_mm(w + " ", bold=bold)
            if line > 0 and line + ww > width_mm:
                cnt += 1
                line = ww
            else:
                line += ww
        n += cnt
    return n


# =============================================================================================== the grid model
@dataclass
class Cell:
    lines: list                      # list of lines; a line is a list of segments
    raw: object = None
    decimal: bool = False


@dataclass
class Row:
    kind: str                        # data | spanner
    cells: list


@dataclass
class Grid:
    key: str
    title_lines: list
    columns: list                    # displayed column names
    header: list                     # list of Cell
    rows: list                       # list of Row
    decimal_cols: set
    widths_mm: list = field(default_factory=list)
    n_data_rows: int = 0
    tsv: pd.DataFrame | None = None
    xlsx_rows: list | None = None    # list of lists of (value, numfmt) for the XLSX sheet
    xlsx_header: list | None = None
    dictionary: list | None = None   # (label, definition)
    printed: str = "all"
    excerpt: int | None = None
    full_rows: int = 0


_NUM = r"[−\-]?(?:\d{1,3}(?:,\d{3})+|\d+)(?:\.\d+)?"
_UNIT = r"(?:%| Mb| kb| bp| nt| aa| Gb)?"
_NUMERIC_PATTERNS = [re.compile(p) for p in (
    rf"^{_NUM}{_UNIT}(?: \({_NUM}{_UNIT}(?:–{_NUM}{_UNIT})?\))?$",
    rf"^\({_NUM}{_UNIT}–{_NUM}{_UNIT}\)$",
    rf"^{_NUM}–{_NUM}{_UNIT}$",
    rf"^{_NUM}/{_NUM}(?: \([^()]*\))?$",
    rf"^{_NUM} \(not detected\)$",
    r"^(?:–|NA|not detected)$")]


def _is_numeric_text(t: str) -> bool:
    t = t.strip()
    return bool(t) and any(p.match(t) for p in _NUMERIC_PATTERNS)


# =============================================================================================== write_table
def write_table(table_id: str, df: pd.DataFrame | None = None, *, title: str, footnotes=(), notes=(),
                abbreviations: str = "", parts: list | None = None, outdir=None, strict: bool = True,
                docx: bool = True, orientation: str | None = None, allow_words: tuple = (), **part_kw) -> dict:
    """write <outdir>/<TableID>.tsv/.md/.docx/.lint.json (+ .xlsx for long tables); returns paths and checks.
    df + part keywords (column_labels, cell_states, number_formats, italic_columns, species_columns, gene_columns,
    group_column, column_widths, column_notes, align, printed, printed_states) describe a one-part table; `parts`
    (list of Part) a table of several grids. footnotes: general notes (strings); notes: Note objects (lettered or
    general); abbreviations: printed last, after the en dash / NA definitions."""
    if not TABLE_ID.fullmatch(table_id):
        raise TableError(f"table id {table_id!r} does not match Table<N> / TableS<N>")
    if parts is None:
        if not isinstance(df, pd.DataFrame):
            raise TableError("df must be a pandas DataFrame (or give parts=)")
        parts = [Part(df=df, **part_kw)]
    elif df is not None or part_kw:
        raise TableError("give either df with part keywords or parts=, not both")
    if not parts:
        raise TableError("a table needs at least one part")
    is_main = not table_id.startswith("TableS")
    ctx = _Ctx(table_id, is_main, allow_words)
    all_notes = [Note(f) if isinstance(f, str) else f for f in list(footnotes) + list(notes)]
    for n in all_notes:
        if not isinstance(n, Note):
            raise TableError(f"notes must be Note objects or strings, got {n!r}")

    # 1 title and notes text (authored)
    title_txt = ctx.authored(str(title), "title")
    grids = [_build_grid(ctx, p, i, len(parts)) for i, p in enumerate(parts)]

    # 2 note letters in order of appearance
    letters = _assign_letters(ctx, all_notes, grids)
    title_lines = [_segments(title_txt, bold=True) + _sup([letters[id(n)] for n in all_notes if n.title], bold=True)]
    for g in grids:
        _apply_marks(ctx, g, all_notes, letters)
    general = [n for n in all_notes if id(n) not in letters]
    lettered = sorted([n for n in all_notes if id(n) in letters], key=lambda n: letters[id(n)])
    note_lines = []
    for n in general:
        note_lines.append(_segments(ctx.authored(n.text, "note")))
    for n in lettered:
        note_lines.append(_sup([letters[id(n)]]) + [(" ", False, False, False)] +
                          _segments(ctx.authored(n.text, f"note {letters[id(n)]}")))
    sym = [SYMBOL_NOTE[k] for k in ("not_applicable", "not_assessed") if k in ctx.symbols_used]
    last = "; ".join(sym + ([ctx.authored(abbreviations, "abbreviations")] if abbreviations else []))
    if last:
        note_lines.append(_segments(last.rstrip(".") + "."))
    unused = [n.key for n in all_notes if n.key and id(n) not in letters]
    if unused:
        raise TableError(f"{table_id}: notes with key {unused} are not referenced by any Mark")

    # 3 wording: findings over every printed text
    ctx.check_all(title_txt, note_lines, grids)
    if ctx.ref_errors:
        raise TableError(f"{table_id}: unresolved cross-references: {'; '.join(ctx.ref_errors)}")
    if ctx.unresolved:
        key = ctx.unresolved[0].split(":", 2)
        raise figio.PendingInput(f"num:{key[1]}" if len(key) > 1 else ctx.unresolved[0],
                                 f"{table_id}: unresolved key number(s): {'; '.join(ctx.unresolved)}")
    if ctx.findings:
        if strict:
            raise WordingError(f"{table_id}: wording violations:\n  " + "\n  ".join(ctx.findings))
        figio.mark_draft(f"{len(ctx.findings)} wording violation(s) accepted with strict=False")
        for f in ctx.findings:
            print(f"tablelib: WORDING {table_id}: {f}", file=sys.stderr)
    if ctx.refs_used and not ctx.ref_map_present:
        figio.mark_draft("cross-reference map figures/FIGURE_SET_FINAL.tsv absent: references printed as keys")

    # 4 layout
    orient = _layout(grids, orientation)

    # 5 write
    od = Path(outdir) if outdir is not None else figio.table_outdir()
    od.mkdir(parents=True, exist_ok=True)
    for f in od.glob(f"{table_id}[._]*"):
        if f.suffix in (".tsv", ".md", ".docx", ".xlsx") and f.is_file() and \
                re.fullmatch(rf"{table_id}(_[A-Z])?\.(tsv|md|docx|xlsx)", f.name):
            f.unlink()
    out = dict(md=od / f"{table_id}.md", docx=od / f"{table_id}.docx" if docx else None,
               lint=od / f"{table_id}.lint.json", tsv=[], xlsx=None)
    same_cols = len({tuple(g.tsv.columns) for g in grids}) == 1
    if len(grids) == 1 or same_cols:
        t = pd.concat([g.tsv.assign(**({"part": g.key} if len(grids) > 1 else {})) for g in grids], ignore_index=True)
        if len(grids) > 1:
            t = t[["part"] + [c for c in t.columns if c != "part"]]
        p = od / f"{table_id}.tsv"
        t.to_csv(p, sep="\t", index=False, na_rep="", lineterminator="\n")
        out["tsv"].append(p)
    else:
        for g in grids:
            p = od / f"{table_id}_{g.key}.tsv"
            g.tsv.to_csv(p, sep="\t", index=False, na_rep="", lineterminator="\n")
            out["tsv"].append(p)
    long_form = any(g.printed != "all" for g in grids)
    if long_form:
        out["xlsx"] = od / f"{table_id}.xlsx"
        write_xlsx(out["xlsx"], table_id, title_txt, grids, note_lines)
    md_text = render_markdown(table_id, title_lines, grids, note_lines, ctx)
    out["md"].write_text(md_text, encoding="utf-8")
    docx_info = None
    lint = dict(table_id=table_id, title=title_txt, parts=[dict(key=g.key, title=_plain(g.title_lines),
                                                               n_rows=g.full_rows, n_columns=len(g.tsv.columns),
                                                               printed=g.printed, excerpt=g.excerpt,
                                                               columns=list(g.tsv.columns),
                                                               widths_mm=[round(w, 1) for w in g.widths_mm])
                                                          for g in grids],
                n_rows=sum(g.full_rows for g in grids), orientation=orient, long_form=long_form,
                numbers={k: (v.item() if hasattr(v, "item") else v) for k, v in ctx.numbers.items()},
                numbers_backend=textlib.numbers_backend(), wording_backend=textlib.wording_backend(),
                names_backend=textlib.names_backend(), refs=sorted(set(ctx.refs_used)),
                ref_map_present=ctx.ref_map_present, wording_findings=ctx.findings, strict=strict,
                verbatim_columns_findings=ctx.verbatim_findings,
                notes=dict(lettered={letters[id(n)]: n.text for n in lettered}, general=[n.text for n in general]),
                inputs=figio.used(), time=figio.now_iso())
    if docx:
        tpl = ensure_template()
        write_docx(out["docx"], tpl, title_lines, grids, note_lines, orient, table_id)
        docx_info = open_test(out["docx"], allow_ref_placeholders=not ctx.ref_map_present)
        lint["docx"] = dict(template=figio.rel(tpl), orientation=orient, open_test=docx_info)
    if out["xlsx"] is not None:
        xi = open_test_xlsx(out["xlsx"], [g for g in grids])
        lint["xlsx"] = dict(file=out["xlsx"].name, open_test=xi)
    out["lint"].write_text(json.dumps(lint, indent=1, ensure_ascii=False, default=str) + "\n", encoding="utf-8")
    figio.note(f"{table_id}: wording check: {textlib.wording_backend()}; names: {textlib.names_backend()}; "
               f"key numbers: {textlib.numbers_backend()}")
    bad = []
    if docx_info and not docx_info["ok"]:
        bad += [f"docx: {p}" for p in docx_info["problems"]]
    if out["xlsx"] is not None and not lint["xlsx"]["open_test"]["ok"]:
        bad += [f"xlsx: {p}" for p in lint["xlsx"]["open_test"]["problems"]]
    if bad:
        raise TableError(f"{table_id}: open-test failed:\n  " + "\n  ".join(bad))
    return dict(tsv=out["tsv"][0], tsvs=out["tsv"], md=out["md"], docx=out["docx"], xlsx=out["xlsx"],
                lint=out["lint"], wording_backend=textlib.wording_backend(), wording_findings=ctx.findings,
                numbers=dict(ctx.numbers), landscape=orient == "landscape", orientation=orient, letters=letters,
                grids=grids)


class _Ctx:
    """per-table state: key numbers, references, findings, symbols used"""

    def __init__(self, table_id, is_main, allow_words):
        self.table_id, self.is_main, self.allow = table_id, is_main, tuple(allow_words)
        self.numbers, self.unresolved, self.refs_used, self.ref_errors = {}, [], [], []
        self.ref_map_present = textlib.ref_map() is not None
        self.findings, self.symbols_used = [], set()
        self.verbatim_findings = {}
        self.texts = []          # (where, text, authored)

    def resolve(self, s: str, typography: bool = True) -> str:
        out, used, errs = textlib.substitute(s)
        self.numbers.update(used)
        self.unresolved.extend(errs)
        out, refs, rerrs, present = textlib.resolve_refs(out)
        self.refs_used += refs
        self.ref_errors += rerrs
        return textlib.typography(out) if typography else out

    def authored(self, s: str, where: str) -> str:
        for f in textlib.typed_ref_findings(s or ""):
            self.findings.append(f"{where}: {f}")
        return self.resolve(s or "")

    def check_all(self, title_txt, note_lines, grids):
        texts = [("title", title_txt)] + [(f"note {i + 1}", _plain([ln])) for i, ln in enumerate(note_lines)]
        for g in grids:
            texts.append((f"part {g.key} title", _plain(g.title_lines)))
            texts += [(f"part {g.key} header {c!r}", _plain(h.lines)) for c, h in zip(g.columns, g.header)]
            for (c, t) in g._all_texts:
                if c in g._verbatim_cols:      # quoted source wording: counted, not hidden
                    n = len(textlib.check_text(t, context="table", species=None, main_figure=self.is_main)) + \
                        len(textlib.process_word_findings(t))
                    self.verbatim_findings[f"part {g.key} column {c!r}"] = \
                        self.verbatim_findings.get(f"part {g.key} column {c!r}", 0) + n
                    continue
                texts.append((f"part {g.key} column {c!r}" + (" (identifier)" if c in g._identifier_cols else ""), t))
            if g.dictionary:
                texts += [(f"part {g.key} dictionary", f"{a}: {b}") for a, b in g.dictionary]
        for where, t in texts:
            if not t:
                continue
            for a in self.allow:          # exact quotations from a source, declared by the script
                t = t.replace(a, " ")
            for msg in textlib.check_text(t, context="table", species=None, main_figure=self.is_main):
                self.findings.append(f"{where}: {msg}")
            if not where.endswith("(identifier)"):
                for msg in textlib.process_word_findings(t, allow=self.allow):
                    self.findings.append(f"{where}: {msg}")
            if not where.endswith("(identifier)"):
                for msg in textlib.class_name_findings(t, context="table"):
                    self.findings.append(f"{where}: {msg}")
            m = textlib.STATE_PHRASES.search(_strip_symbol_defs(t))
            if m:
                self.findings.append(f"{where}: {m.group(0)!r} spelled out: use the cell state (en dash / NA)")


def _states_frame(df: pd.DataFrame, cell_states) -> list[list]:
    out = [[None] * df.shape[1] for _ in range(df.shape[0])]
    if cell_states is None:
        return out
    cols = list(df.columns)
    if isinstance(cell_states, pd.DataFrame):
        extra = [c for c in cell_states.columns if c not in cols]
        if extra:
            raise TableError(f"cell_states has columns not in the table: {extra}")
        st = cell_states.reindex(index=df.index, columns=df.columns)
        for i in range(df.shape[0]):
            for j in range(df.shape[1]):
                v = st.iat[i, j]
                out[i][j] = None if _is_empty(v) else str(v).strip()
        return out
    for (i, c), v in dict(cell_states).items():
        if c not in cols:
            raise TableError(f"cell_states names column {c!r}, not in the table")
        if not 0 <= int(i) < df.shape[0]:
            raise TableError(f"cell_states names row position {i}, table has {df.shape[0]} rows")
        out[int(i)][cols.index(c)] = None if _is_empty(v) else str(v).strip()
    return out


def _xlsx_fmt(v, spec) -> str:
    if isinstance(spec, int) and not isinstance(spec, bool):
        return "#,##0" + ("." + "0" * spec if spec else "")
    dec = getattr(v, "dec", None)
    if dec is not None:
        return "#,##0" + ("." + "0" * dec if dec else "")
    try:
        if float(v).is_integer():
            return "#,##0"
    except (TypeError, ValueError):
        pass
    return "General"


def _build_grid(ctx: _Ctx, p: Part, index: int, n_parts: int) -> Grid:
    df = p.df
    if not isinstance(df, pd.DataFrame):
        raise TableError(f"part {index}: df must be a DataFrame")
    if df.columns.duplicated().any():
        raise TableError(f"duplicate column names: {list(df.columns[df.columns.duplicated()])}")
    cols = list(df.columns)
    italic = set(p.italic_columns) | set(p.species_columns)
    for name, cs in (("column_labels", p.column_labels), ("number_formats", p.number_formats), ("italic", italic),
                     ("gene_columns", p.gene_columns), ("column_widths", p.column_widths),
                     ("column_notes", p.column_notes), ("align", p.align)):
        bad = [c for c in cs if c not in cols]
        if bad:
            raise TableError(f"{name} names columns not in the table: {bad}")
    if p.group_column is not None and p.group_column not in cols:
        raise TableError(f"group_column {p.group_column!r} not in the table")
    key = p.key or (chr(ord("A") + index) if n_parts > 1 else "")
    hidden = set(p.hidden_columns) | set(p.verbatim_columns)
    bad = [c for c in hidden if c not in cols]
    if bad:
        raise TableError(f"hidden / verbatim columns not in the table: {bad}")
    shown = [c for c in cols if c != p.group_column and c not in hidden]

    def build_rows(frame: pd.DataFrame, states_in):
        states = _states_frame(frame, states_in)
        raw_rows, disp = [], []
        for i in range(frame.shape[0]):
            rr, dr = [], []
            for j, c in enumerate(cols):
                v = frame.iat[i, j]
                keys = ()
                if isinstance(v, Mark):
                    keys, v = v.keys, v.value
                stt = states[i][j]
                if stt not in OK_STATES and stt not in STATE_KEYS:
                    raise TableError(f"row {i}, column {c!r}: unknown cell state {stt!r} "
                                     f"(allowed: not_detected, not_assessed, not_applicable, ok)")
                sk = STATE_KEYS.get(stt) if stt not in OK_STATES else None
                if _is_empty(v):
                    if sk == "not_seen":
                        raise TableError(f"row {i}, column {c!r}: 'not seen' needs the count k/n as the value")
                    if sk is None:
                        raise TableError(f"row {i}, column {c!r} is empty without an explicit state: pass cell_states "
                                         f"(not_detected / not_assessed / not_applicable); zero, not detected and "
                                         f"not assessed are different statements")
                    ctx.symbols_used.add(sk)
                    rr.append((STATE_SYMBOL[sk], None, STATE_WORDS[sk]))
                    dr.append(([[(STATE_SYMBOL[sk], False, False, False)]], keys, True))
                    continue
                if isinstance(v, str):
                    v = ctx.resolve(v, typography=False)     # the TSV keeps the raw text
                txt = format_cell(v, c, p.number_formats.get(c))
                txt = textlib.typography(_minus(txt) if isinstance(v, _numbers.Number) else txt)
                if sk == "not_seen":                 # consistency rules: 'not seen in (with k/n)'
                    txt = f"not seen ({txt})"
                elif sk is not None:
                    ctx.symbols_used.add(sk)
                    txt = f"{txt} ({STATE_SYMBOL[sk]})"
                lines = [_segments(t, italic_all=c in italic, gene_context=c in p.gene_columns)
                         for t in txt.split("\n")]
                if isinstance(v, (tuple, list)):
                    rr.append((f"{v[0]}{EN_DASH}{v[1]}", None, f"{v[0]}{EN_DASH}{v[1]}"))
                elif isinstance(v, (bool, np.bool_)):
                    rr.append(("yes" if v else "no", None, "yes" if v else "no"))
                elif isinstance(v, _numbers.Number):
                    fv = float(v)
                    num = (int(fv) if fv.is_integer() and not getattr(v, "dec", None) else
                           (v.item() if isinstance(v, np.generic) else float(v)))
                    rr.append((num, _xlsx_fmt(v, p.number_formats.get(c)), num))
                else:                       # XLSX: the printed text; TSV: the raw text
                    rr.append((txt.replace("\n", " "), None, str(v)))
                dr.append((lines, keys, False))
            raw_rows.append(rr)
            disp.append(dr)
        return raw_rows, disp

    raw_rows, disp = build_rows(df, p.cell_states)
    n_full = df.shape[0]
    # printed form (A-104)
    printed, excerpt = p.printed, None
    if isinstance(printed, pd.DataFrame):
        pr_raw, pr_disp = build_rows(printed[cols], p.printed_states)
        printed_mode, excerpt = "excerpt", printed.shape[0]
    else:
        if printed == "auto":
            printed = "all" if n_full <= LONG_ROWS else "dictionary"
        if isinstance(printed, int) and not isinstance(printed, bool):
            printed_mode, excerpt = "excerpt", min(printed, n_full)
            pr_disp = disp[:excerpt]
        elif printed in ("all", "dictionary"):
            printed_mode = printed
            pr_disp = disp if printed == "all" else []
        else:
            raise TableError(f"printed must be auto, all, dictionary, an int or a DataFrame, not {printed!r}")

    # header
    labels = {c: ctx.authored(str(p.column_labels.get(c, c)), f"header {c!r}") for c in cols}
    header = []
    for c in shown:
        header.append(Cell(lines=[_segments(t, bold=True) for t in labels[c].split("\n")], raw=c))
    # rows with spanners
    gi = cols.index(p.group_column) if p.group_column else None
    rows, last_group = [], object()
    for dr in pr_disp:
        if gi is not None:
            glines, gkeys, _ = dr[gi]
            gtxt = _plain(glines)
            if gtxt != last_group:
                rows.append(Row("spanner", [Cell(lines=[[(s[0], s[1], True, s[3]) for s in ln] for ln in glines],
                                                 raw=gkeys)]))
                last_group = gtxt
        cells = []
        for j, c in enumerate(cols):
            if j == gi or c in hidden:
                continue
            lines, keys, is_state = dr[j]
            cells.append(Cell(lines=lines, raw=keys))
        rows.append(Row("data", cells))
    # decimal columns: every displayed line of the column is numeric text
    dec = set()
    for k, c in enumerate(shown):
        if p.align.get(c) == "decimal":
            dec.add(k)
            continue
        if p.align.get(c) in ("left", "center"):
            continue
        texts = ["".join(sg[0] for sg in ln if not sg[3]) for r in rows if r.kind == "data" for ln in r.cells[k].lines]
        if texts and all(_is_numeric_text(t) for t in texts) and any(re.search(r"\d", t) for t in texts):
            dec.add(k)
    for r in rows:
        if r.kind == "data":
            for k, cell in enumerate(r.cells):
                cell.decimal = k in dec
    tsv = pd.DataFrame([[x[2] for x in rr] for rr in raw_rows], columns=cols, dtype=object)
    title_lines = [_segments(ctx.authored(p.title, f"part {key} title"), bold=True)] if p.title else []
    dictionary = None
    if printed_mode != "all":
        dictionary = []
        for c in cols:
            lab = labels[c].replace("\n", " ")
            d = ctx.authored(str(p.column_notes.get(c, "")), f"dictionary {c!r}") if c in p.column_notes else ""
            dictionary.append((lab, d))
    g = Grid(key=key, title_lines=title_lines, columns=shown, header=header, rows=rows, decimal_cols=dec, tsv=tsv,
             xlsx_rows=raw_rows, xlsx_header=[labels[c].replace("\n", " ") for c in cols],
             dictionary=dictionary, printed=printed_mode, excerpt=excerpt, full_rows=n_full,
             n_data_rows=sum(1 for r in rows if r.kind == "data"))
    g._widths_req = {shown.index(c): w for c, w in p.column_widths.items() if c in shown}
    # every displayed text of the FULL table (the XLSX / TSV carry the rows that are not printed)
    g._all_texts = {}
    for dr in disp:
        for j, c in enumerate(cols):
            t = _plain(dr[j][0])
            if t:
                g._all_texts.setdefault((c, t), None)
    g._identifier_cols = set(p.identifier_columns) | set(p.hidden_columns)
    g._verbatim_cols = set(p.verbatim_columns)
    g._all_keys = [k for dr in disp for (_l, keys, _s) in dr for k in keys]
    g._header_notes = {}
    return g


def _assign_letters(ctx, notes, grids) -> dict:
    """letters a, b, c ... in order of appearance: title, then each part's header (left to right) and body (top to
    bottom, left to right)"""
    letters, order = {}, []

    def take(n):
        if id(n) not in letters:
            letters[id(n)] = None
            order.append(n)
    for n in notes:
        if n.title:
            take(n)
    by_key = {}
    for n in notes:
        if n.key:
            if n.key in by_key:
                raise TableError(f"two notes with key {n.key!r}")
            by_key[n.key] = n
    for g in grids:
        for c in g.columns:
            for n in notes:
                hdr = n.header if isinstance(n.header, (tuple, list)) else ((n.header,) if n.header else ())
                if c in hdr and (n.part is None or n.part == g.key):
                    take(n)
        for r in g.rows:
            for cell in r.cells:
                for k in (cell.raw or ()) if isinstance(cell.raw, tuple) else ():
                    if k not in by_key:
                        raise TableError(f"Mark key {k!r} has no Note(key={k!r})")
                    take(by_key[k])
        for k in getattr(g, "_all_keys", []):       # rows that are only in the XLSX / TSV of a long table
            if k not in by_key:
                raise TableError(f"Mark key {k!r} has no Note(key={k!r})")
            take(by_key[k])
    for i, n in enumerate(order):
        if i >= 26:
            raise TableError("more than 26 lettered notes")
        letters[id(n)] = chr(ord("a") + i)
    return letters


def _apply_marks(ctx, g: Grid, notes, letters):
    by_key = {n.key: n for n in notes if n.key}
    for k, c in enumerate(g.columns):
        ls = []
        for n in notes:
            hdr = n.header if isinstance(n.header, (tuple, list)) else ((n.header,) if n.header else ())
            if c in hdr and (n.part is None or n.part == g.key):
                ls.append(letters[id(n)])
        if ls:
            g.header[k].lines[-1] = g.header[k].lines[-1] + _sup(ls, bold=True)
    for r in g.rows:
        for cell in r.cells:
            keys = cell.raw if isinstance(cell.raw, tuple) else ()
            ls = [letters[id(by_key[k])] for k in keys]
            if ls:
                cell.lines[-1] = cell.lines[-1] + _sup(ls, bold=r.kind == "spanner")


# =============================================================================================== layout
def _text_width_mm(orient: str) -> float:
    pg = PAGE[orient]
    return (pg["w"] - 2 * pg["margin"]) * TWIP_MM


def _col_measures(g: Grid):
    n = len(g.columns)
    mins, nats = [0.0] * n, [0.0] * n
    for k in range(n):
        for ln in g.header[k].lines:
            t = "".join(s[0] for s in ln)
            mins[k] = max(mins[k], _words_mm(t, bold=True))
            nats[k] = max(nats[k], min(text_mm(t, bold=True), 45.0))
        for r in g.rows:
            if r.kind != "data":
                continue
            for ln in r.cells[k].lines:
                t = "".join(s[0] for s in ln)
                mins[k] = max(mins[k], min(_words_mm(t), 40.0))
                nats[k] = max(nats[k], text_mm(t))
    mins = [m + CELL_PAD_MM + 0.6 for m in mins]
    nats = [max(min(x, 85.0), 0) + CELL_PAD_MM + 0.6 for x in nats]
    nats = [max(a, b) for a, b in zip(nats, mins)]
    return mins, nats


def _distribute(mins, nats, avail, req) -> list[float]:
    n = len(mins)
    w = [req.get(k, mins[k]) for k in range(n)]
    free = [k for k in range(n) if k not in req]
    left = avail - sum(w)
    if left <= 0 or not free:
        return w
    want = {k: max(nats[k] - w[k], 0.0) for k in free}
    tot = sum(want.values())
    if tot >= left:
        for k in free:
            w[k] += left * want[k] / tot if tot else left / len(free)
        return w
    for k in free:
        w[k] += want[k]
    left = avail - sum(w)
    base = sum(w[k] for k in free)
    for k in free:
        w[k] += left * w[k] / base
    return w


def _height_lines(g: Grid, widths) -> int:
    n = 0
    for r in g.rows:
        if r.kind == "spanner":
            n += 1
            continue
        n += max(sum(_wrap_lines("".join(s[0] for s in ln), max(widths[k] - CELL_PAD_MM, 3)) for ln in c.lines)
                 for k, c in enumerate(r.cells))
    n += max(sum(_wrap_lines("".join(s[0] for s in ln), max(widths[k] - CELL_PAD_MM, 3), bold=True)
                 for ln in h.lines) for k, h in enumerate(g.header))
    return n


def _layout(grids, orientation) -> str:
    """portrait unless the columns cannot fit, or landscape saves at least a third of the pages"""
    meas = [_col_measures(g) for g in grids]
    if orientation in ("portrait", "landscape"):
        orient = orientation
    else:
        pages, fits, lines_by = {}, {}, {}
        ncol = max(len(g.columns) for g in grids)
        for o in ("portrait", "landscape"):
            avail = _text_width_mm(o)
            lines, ok = 0, True
            for g, (mins, nats) in zip(grids, meas):
                if sum(g._widths_req.get(k, mins[k]) for k in range(len(mins))) > avail * 1.001:
                    ok = False
                w = _distribute(mins, nats, avail, g._widths_req)
                lines += _height_lines(g, w)
            fits[o] = ok
            lines_by[o] = lines
            page_h = (PAGE[o]["h"] - 2 * PAGE[o]["margin"]) * TWIP_MM
            pages[o] = lines * 3.6 / page_h
        if not fits["portrait"] and fits["landscape"]:
            orient = "landscape"
        elif (ncol >= 6 and lines_by["portrait"] > 1.5 * lines_by["landscape"]) or \
                (ncol >= 8 and lines_by["portrait"] > 1.3 * lines_by["landscape"]):
            orient = "landscape"            # portrait would wrap the cells into many more lines
        elif fits["portrait"] and math.ceil(pages["landscape"]) < math.ceil(pages["portrait"]) and \
                pages["landscape"] < 0.67 * pages["portrait"]:
            orient = "landscape"
        else:
            orient = "portrait"
    avail = _text_width_mm(orient)
    for g, (mins, nats) in zip(grids, meas):
        g.widths_mm = _distribute(mins, nats, avail, g._widths_req)
        if sum(g.widths_mm) > avail * 1.001:
            scale = avail / sum(g.widths_mm)
            g.widths_mm = [w * scale for w in g.widths_mm]
    return orient


# =============================================================================================== Markdown
def _md_seg(seg) -> str:
    t, it, bd, sup = seg
    s = t.replace("\\", "\\\\").replace("|", "\\|").replace("*", "\\*").replace("<", "&lt;").replace("_", "\\_")
    if sup:
        return f"<sup>{s}</sup>"
    if not s.strip():
        return s
    lead = s[:len(s) - len(s.lstrip())]
    trail = s[len(s.rstrip()):]
    core = s.strip()
    if it and bd:
        core = f"***{core}***"
    elif it:
        core = f"*{core}*"
    elif bd:
        core = f"**{core}**"
    return lead + core + trail


def _md_line(ln) -> str:
    return "".join(_md_seg(s) for s in ln)


def _md_cell(cell: Cell) -> str:
    return "<br>".join(_md_line(ln) for ln in cell.lines)


def render_markdown(table_id, title_lines, grids, note_lines, ctx) -> str:
    out = [f"**{display_id(table_id)}.** " + _md_line([(s[0], s[1], False, s[3]) for s in title_lines[0]]), ""]
    for g in grids:
        if g.title_lines:
            out += [_md_line(g.title_lines[0]), ""]
        if g.printed != "all":
            out += [f"The complete table ({g.full_rows:,} rows) is supplied as a spreadsheet (XLSX) and as a "
                    f"tab-separated file; " + ("its columns are:" if g.printed == "dictionary" else
                                               f"its columns are listed below, followed by the first "
                                               f"{g.excerpt:,} rows."), "",
                    "| Column | Content |", "|:---|:---|"]
            for lab, d in g.dictionary:
                out.append(f"| {_md_line(_segments(lab))} | {_md_line(_segments(d)) if d else ''} |")
            out.append("")
            if g.printed == "dictionary":
                continue
        out.append("| " + " | ".join("<br>".join(_md_line([(x[0], x[1], False, x[3]) for x in ln]) for ln in h.lines)
                                     for h in g.header) + " |")
        out.append("|" + "|".join("---:" if k in g.decimal_cols else ":---" for k in range(len(g.columns))) + "|")
        for r in g.rows:
            if r.kind == "spanner":
                out.append("| " + _md_cell(r.cells[0]) + " |" + " |" * (len(g.columns) - 1))
            else:
                out.append("| " + " | ".join(_md_cell(c) for c in r.cells) + " |")
        out.append("")
    for ln in note_lines:
        out += [_md_line(ln), ""]
    out.append(f"<!-- generated by {figio.rel(Path(sys.argv[0])) if sys.argv and sys.argv[0] else 'tablelib'} via "
               f"workflow/18_figures/tablelib.py at {figio.now_iso()}; wording check: {textlib.wording_backend()}; "
               f"names: {textlib.names_backend()}; key numbers: {textlib.numbers_backend()}; do not edit -->")
    return "\n".join(out) + "\n"


# =============================================================================================== DOCX
def _run_xml(seg, size=None) -> str:
    t, it, bd, sup = seg
    rpr = ""
    if bd:
        rpr += "<w:b/><w:bCs/>"
    if it:
        rpr += "<w:i/><w:iCs/>"
    if size:
        rpr += f'<w:sz w:val="{size}"/><w:szCs w:val="{size}"/>'
    if sup:
        rpr += '<w:vertAlign w:val="superscript"/>'
    rpr = f"<w:rPr>{rpr}</w:rPr>" if rpr else ""
    parts = t.split("\t")
    xs = []
    for i, ptxt in enumerate(parts):
        if i:
            xs.append("<w:tab/>")
        if ptxt:
            xs.append(f'<w:t xml:space="preserve">{_xesc(ptxt)}</w:t>')
    return f"<w:r>{rpr}{''.join(xs)}</w:r>"


def _para_xml(segs, style, *, jc=None, keep_next=False, tabs=None, spacing_before=None, lead_tab=False) -> str:
    ppr = f'<w:pStyle w:val="{style}"/>'
    if keep_next:
        ppr += "<w:keepNext/>"
    if tabs:
        ppr += "<w:tabs>" + "".join(f'<w:tab w:val="{v}" w:pos="{int(p)}"/>' for v, p in tabs) + "</w:tabs>"
    if spacing_before is not None:
        ppr += f'<w:spacing w:before="{int(spacing_before)}" w:after="0"/>'
    if jc:
        ppr += f'<w:jc w:val="{jc}"/>'
    runs = ('<w:r><w:tab/></w:r>' if lead_tab else "") + "".join(_run_xml(s) for s in segs)
    return f"<w:p><w:pPr>{ppr}</w:pPr>{runs}</w:p>"


_BORDER = '<w:{side} w:val="single" w:sz="{sz}" w:space="0" w:color="000000"/>'
_NIL = '<w:{side} w:val="nil"/>'


def _decimal_tab(cell_lines_all, width_tw) -> int:
    """decimal tab position (twips from the cell's text start) centring the column's numbers on the point"""
    pre, post = 0.0, 0.0
    for ln in cell_lines_all:
        t = "".join(s[0] for s in ln if not s[3])
        k = t.find(".")
        if k < 0:
            pre = max(pre, text_mm(t))
        else:
            pre = max(pre, text_mm(t[:k]))
            post = max(post, text_mm(t[k:]))
    inner = width_tw - 2 * 57
    used = (pre + post) / TWIP_MM
    pos = (inner - used) / 2 + pre / TWIP_MM
    return int(max(min(pos, inner - post / TWIP_MM), pre / TWIP_MM))


def _table_xml(g: Grid, widths_tw: list[int]) -> str:
    n = len(g.columns)
    tw = sum(widths_tw)
    x = ['<w:tbl><w:tblPr><w:tblStyle w:val="ThreeRuleTable"/>',
         f'<w:tblW w:w="{tw}" w:type="dxa"/>',
         "<w:tblBorders>" + _BORDER.format(side="top", sz=8) + _NIL.format(side="left") +
         _BORDER.format(side="bottom", sz=8) + _NIL.format(side="right") + _NIL.format(side="insideH") +
         _NIL.format(side="insideV") + "</w:tblBorders>",
         '<w:tblLayout w:type="fixed"/>',
         '<w:tblCellMar><w:top w:w="14" w:type="dxa"/><w:left w:w="57" w:type="dxa"/>'
         '<w:bottom w:w="14" w:type="dxa"/><w:right w:w="57" w:type="dxa"/></w:tblCellMar>',
         '<w:tblLook w:val="0020" w:firstRow="1" w:lastRow="0" w:firstColumn="0" w:lastColumn="0" '
         'w:noHBand="1" w:noVBand="1"/>',
         "</w:tblPr><w:tblGrid>" + "".join(f'<w:gridCol w:w="{w}"/>' for w in widths_tw) + "</w:tblGrid>"]
    dec_tabs = {}
    for k in g.decimal_cols:
        lines = [ln for r in g.rows if r.kind == "data" for ln in r.cells[k].lines]
        dec_tabs[k] = _decimal_tab(lines, widths_tw[k])
    # header row (repeated on every page)
    x.append('<w:tr><w:trPr><w:cantSplit/><w:tblHeader/></w:trPr>')
    for k, h in enumerate(g.header):
        jc = "center" if k in g.decimal_cols else "left"
        paras = "".join(_para_xml(ln, "TableHeader", jc=jc, keep_next=True) for ln in h.lines)
        x.append(f'<w:tc><w:tcPr><w:tcW w:w="{widths_tw[k]}" w:type="dxa"/><w:tcBorders>'
                 + _BORDER.format(side="top", sz=8) + _NIL.format(side="left") + _BORDER.format(side="bottom", sz=4)
                 + _NIL.format(side="right") + '</w:tcBorders><w:vAlign w:val="bottom"/></w:tcPr>' + paras + "</w:tc>")
    x.append("</w:tr>")
    first = True
    for i, r in enumerate(g.rows):
        last = i == len(g.rows) - 1
        bottom = _BORDER.format(side="bottom", sz=8) if last else _NIL.format(side="bottom")
        if r.kind == "spanner":
            paras = "".join(_para_xml(ln, "TableCell", keep_next=True, spacing_before=0 if first else 60)
                            for ln in r.cells[0].lines)
            x.append(f'<w:tr><w:trPr><w:cantSplit/></w:trPr><w:tc><w:tcPr><w:tcW w:w="{tw}" w:type="dxa"/>'
                     f'<w:gridSpan w:val="{n}"/><w:tcBorders>' + _NIL.format(side="top") + _NIL.format(side="left")
                     + bottom + _NIL.format(side="right") + f"</w:tcBorders></w:tcPr>{paras}</w:tc></w:tr>")
        else:
            x.append('<w:tr><w:trPr><w:cantSplit/></w:trPr>')
            for k, c in enumerate(r.cells):
                if k in dec_tabs:
                    paras = "".join(_para_xml(ln, "TableCell", tabs=[("decimal", dec_tabs[k])], lead_tab=True)
                                    for ln in c.lines)
                else:
                    paras = "".join(_para_xml(ln, "TableCell") for ln in c.lines) or _para_xml([], "TableCell")
                x.append(f'<w:tc><w:tcPr><w:tcW w:w="{widths_tw[k]}" w:type="dxa"/><w:tcBorders>'
                         + _NIL.format(side="top") + _NIL.format(side="left") + bottom + _NIL.format(side="right")
                         + "</w:tcBorders></w:tcPr>" + paras + "</w:tc>")
            x.append("</w:tr>")
        first = False
    if not g.rows:      # header only: the bottom rule under the header row is the table's bottom rule
        pass
    x.append("</w:tbl>")
    return "".join(x)


def _dict_grid(g: Grid) -> Grid:
    rows = [Row("data", [Cell(lines=[_segments(a)]), Cell(lines=[_segments(b)])]) for a, b in g.dictionary]
    return Grid(key=g.key, title_lines=[], columns=["column", "content"],
                header=[Cell(lines=[_segments("Column", bold=True)]), Cell(lines=[_segments("Content", bold=True)])],
                rows=rows, decimal_cols=set())


def _sect_xml(orient: str) -> str:
    pg = PAGE[orient]
    o = ' w:orient="landscape"' if orient == "landscape" else ""
    m = pg["margin"]
    return (f'<w:sectPr><w:pgSz w:w="{pg["w"]}" w:h="{pg["h"]}"{o}/><w:pgMar w:top="{m}" w:right="{m}" '
            f'w:bottom="{m}" w:left="{m}" w:header="567" w:footer="567" w:gutter="0"/><w:cols w:space="720"/>'
            f"</w:sectPr>")


def _document_xml(body: str, orient: str) -> str:
    return ('<?xml version="1.0" encoding="UTF-8" standalone="yes"?>'
            f'<w:document xmlns:w="{W_NS}" '
            'xmlns:r="http://schemas.openxmlformats.org/officeDocument/2006/relationships">'
            f"<w:body>{body}{_sect_xml(orient)}</w:body></w:document>")


def write_docx(path: Path, template: Path, title_lines, grids, note_lines, orient: str, table_id: str = "") -> None:
    avail_tw = int(_text_width_mm(orient) / TWIP_MM)
    label = [(f"{display_id(table_id)}. ", False, True, False)] if table_id else []
    body = [_para_xml(label + [(s[0], s[1], True, s[3]) for s in title_lines[0]], "TableTitle", keep_next=True)]
    for g in grids:
        if g.title_lines:
            body.append(_para_xml(g.title_lines[0], "TablePart", keep_next=True))
        if g.printed != "all":
            body.append(_para_xml(_segments(
                f"The complete table ({g.full_rows:,} rows) is supplied as a spreadsheet (XLSX) and as a tab-separated "
                f"file; " + ("its columns are:" if g.printed == "dictionary" else
                             f"its columns are listed below, followed by the first {g.excerpt:,} rows.")),
                "TableNote", keep_next=True))
            dg = _dict_grid(g)
            w1 = min(max(text_mm(a, bold=True) for a, _ in g.dictionary) + CELL_PAD_MM + 1, 0.4 * _text_width_mm(orient))
            ws = [int(w1 / TWIP_MM), avail_tw - int(w1 / TWIP_MM)]
            body.append(_table_xml(dg, ws))
            if g.printed == "dictionary":
                continue
            body.append(_para_xml([], "TableNote"))
        ws = [int(w / TWIP_MM) for w in g.widths_mm]
        ws[-1] += max(0, min(avail_tw - sum(ws), 20))
        body.append(_table_xml(g, ws))
    for i, ln in enumerate(note_lines):
        body.append(_para_xml(ln, "TableNote", spacing_before=80 if i == 0 else 0))
    doc = _document_xml("".join(body), orient)
    tmp = path.with_suffix(".docx.tmp")
    with zipfile.ZipFile(template) as zin, zipfile.ZipFile(tmp, "w", zipfile.ZIP_DEFLATED) as zout:
        for it in zin.infolist():
            data = doc.encode("utf-8") if it.filename == "word/document.xml" else zin.read(it.filename)
            zout.writestr(it, data)
    tmp.replace(path)


# ----------------------------------------------------------------------------------------------- template
_STYLES = {
    "TableTitle": ("paragraph", "Table Title",
                   '<w:pPr><w:keepNext/><w:spacing w:before="0" w:after="120" w:line="240" w:lineRule="auto"/></w:pPr>'
                   f'<w:rPr><w:rFonts w:ascii="{FONT}" w:hAnsi="{FONT}" w:eastAsia="{FONT}" w:cs="{FONT}"/><w:b/>'
                   '<w:bCs/><w:sz w:val="18"/><w:szCs w:val="18"/></w:rPr>'),
    "TablePart": ("paragraph", "Table Part",
                  '<w:pPr><w:keepNext/><w:spacing w:before="160" w:after="60" w:line="240" w:lineRule="auto"/></w:pPr>'
                  f'<w:rPr><w:rFonts w:ascii="{FONT}" w:hAnsi="{FONT}" w:eastAsia="{FONT}" w:cs="{FONT}"/><w:b/>'
                  '<w:bCs/><w:sz w:val="16"/><w:szCs w:val="16"/></w:rPr>'),
    "TableCell": ("paragraph", "Table Cell",
                  '<w:pPr><w:spacing w:before="0" w:after="0" w:line="240" w:lineRule="auto"/></w:pPr>'
                  f'<w:rPr><w:rFonts w:ascii="{FONT}" w:hAnsi="{FONT}" w:eastAsia="{FONT}" w:cs="{FONT}"/>'
                  '<w:sz w:val="16"/><w:szCs w:val="16"/></w:rPr>'),
    "TableHeader": ("paragraph", "Table Header",
                    '<w:pPr><w:keepNext/><w:spacing w:before="0" w:after="0" w:line="240" w:lineRule="auto"/></w:pPr>'
                    f'<w:rPr><w:rFonts w:ascii="{FONT}" w:hAnsi="{FONT}" w:eastAsia="{FONT}" w:cs="{FONT}"/><w:b/>'
                    '<w:bCs/><w:sz w:val="16"/><w:szCs w:val="16"/></w:rPr>'),
    "TableNote": ("paragraph", "Table Note",
                  '<w:pPr><w:spacing w:before="0" w:after="20" w:line="240" w:lineRule="auto"/></w:pPr>'
                  f'<w:rPr><w:rFonts w:ascii="{FONT}" w:hAnsi="{FONT}" w:eastAsia="{FONT}" w:cs="{FONT}"/>'
                  '<w:sz w:val="16"/><w:szCs w:val="16"/></w:rPr>'),
}
_TABLE_STYLE = (
    '<w:style w:type="table" w:customStyle="1" w:styleId="ThreeRuleTable"><w:name w:val="Three-rule table"/>'
    '<w:basedOn w:val="TableNormal"/><w:uiPriority w:val="99"/><w:qFormat/>'
    '<w:pPr><w:spacing w:before="0" w:after="0"/></w:pPr>'
    f'<w:rPr><w:rFonts w:ascii="{FONT}" w:hAnsi="{FONT}" w:eastAsia="{FONT}" w:cs="{FONT}"/><w:sz w:val="16"/>'
    '<w:szCs w:val="16"/></w:rPr>'
    "<w:tblPr><w:tblBorders>" + _BORDER.format(side="top", sz=8) + _NIL.format(side="left") +
    _BORDER.format(side="bottom", sz=8) + _NIL.format(side="right") + _NIL.format(side="insideH") +
    _NIL.format(side="insideV") + "</w:tblBorders>"
    '<w:tblCellMar><w:top w:w="14" w:type="dxa"/><w:left w:w="57" w:type="dxa"/><w:bottom w:w="14" w:type="dxa"/>'
    '<w:right w:w="57" w:type="dxa"/></w:tblCellMar></w:tblPr>'
    '<w:tblStylePr w:type="firstRow"><w:rPr><w:b/><w:bCs/></w:rPr><w:tblPr/><w:trPr><w:tblHeader/></w:trPr>'
    "<w:tcPr><w:tcBorders>" + _BORDER.format(side="bottom", sz=4) + "</w:tcBorders></w:tcPr></w:tblStylePr>"
    "</w:style>")
_TABLE_NORMAL = ('<w:style w:type="table" w:default="1" w:styleId="TableNormal"><w:name w:val="Normal Table"/>'
                 '<w:uiPriority w:val="99"/><w:semiHidden/><w:unhideWhenUsed/><w:tblPr><w:tblInd w:w="0" '
                 'w:type="dxa"/><w:tblCellMar><w:top w:w="0" w:type="dxa"/><w:left w:w="108" w:type="dxa"/>'
                 '<w:bottom w:w="0" w:type="dxa"/><w:right w:w="108" w:type="dxa"/></w:tblCellMar></w:tblPr>'
                 "</w:style>")


def template_path() -> Path:
    return figio.REPO / TEMPLATE_REL


def build_template(path: Path | None = None) -> Path:
    """tables/template/reference.docx, by script: pandoc's default reference.docx with Arial 8 pt defaults, the theme
    fonts set to Arial, the table styles (Table Title 9 pt bold, Table Part, Table Header, Table Cell, Table Note,
    three-rule table style) and a one-table sample body with an A4 portrait section (2 cm margins). Usable as
    pandoc --reference-doc and as the package of every table DOCX."""
    path = Path(path) if path is not None else template_path()
    if shutil.which("pandoc") is None:
        raise TableError("pandoc not found on PATH: the table template cannot be generated")
    path.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(prefix="tablelib_tpl_") as td:
        ref = Path(td) / "ref.docx"
        r = subprocess.run(["pandoc", "-o", str(ref), "--print-default-data-file", "reference.docx"],
                           capture_output=True, text=True)
        if r.returncode != 0:
            raise TableError(f"pandoc --print-default-data-file failed: {r.stderr.strip()}")
        tmp = path.with_suffix(".docx.tmp")
        with zipfile.ZipFile(ref) as zin, zipfile.ZipFile(tmp, "w", zipfile.ZIP_DEFLATED) as zout:
            for it in zin.infolist():
                b = zin.read(it.filename)
                if it.filename == "word/styles.xml":
                    b = _template_styles(b.decode("utf-8")).encode("utf-8")
                elif it.filename == "word/theme/theme1.xml":
                    s = b.decode("utf-8")
                    s = re.sub(r'(<a:(?:major|minor)Font>\s*<a:latin typeface=")[^"]*(")', rf"\g<1>{FONT}\2", s)
                    b = s.encode("utf-8")
                elif it.filename == "word/document.xml":
                    b = _template_body().encode("utf-8")
                zout.writestr(it, b)
        tmp.replace(path)
    return path


def _template_styles(s: str) -> str:
    s = re.sub(r"\s+w:(?:ascii|hAnsi|eastAsia|cs)[Tt]heme=\"[^\"]*\"", "", s)
    dd = ("<w:docDefaults><w:rPrDefault><w:rPr>"
          f'<w:rFonts w:ascii="{FONT}" w:hAnsi="{FONT}" w:eastAsia="{FONT}" w:cs="{FONT}"/>'
          '<w:sz w:val="16"/><w:szCs w:val="16"/><w:lang w:val="en-GB" w:eastAsia="en-GB" w:bidi="ar-SA"/>'
          "</w:rPr></w:rPrDefault><w:pPrDefault><w:pPr><w:spacing w:after=\"0\" w:line=\"240\" "
          "w:lineRule=\"auto\"/></w:pPr></w:pPrDefault></w:docDefaults>")
    s, n = re.subn(r"<w:docDefaults>.*?</w:docDefaults>", dd, s, count=1, flags=re.S)
    if n != 1:
        raise TableError("template: styles.xml has no docDefaults")
    s = re.sub(r"<w:rFonts\s*/>", "", s)
    add = ""
    for sid, (typ, name, body) in _STYLES.items():
        s = re.sub(rf'<w:style [^>]*w:styleId="{sid}".*?</w:style>', "", s, flags=re.S)
        add += (f'<w:style w:type="{typ}" w:customStyle="1" w:styleId="{sid}"><w:name w:val="{name}"/>'
                f'<w:basedOn w:val="Normal"/><w:qFormat/>{body}</w:style>')
    if 'w:styleId="TableNormal"' not in s:
        add += _TABLE_NORMAL
    s = re.sub(r'<w:style [^>]*w:styleId="ThreeRuleTable".*?</w:style>', "", s, flags=re.S)
    add += _TABLE_STYLE
    return s.replace("</w:styles>", add + "</w:styles>")


def _template_body() -> str:
    g = Grid(key="", title_lines=[], columns=["a", "b"],
             header=[Cell(lines=[_segments("Measure", bold=True)]), Cell(lines=[_segments("Value", bold=True)])],
             rows=[Row("spanner", [Cell(lines=[_segments("Group (spanner row)", bold=True)])]),
                   Row("data", [Cell(lines=[_segments("Read depth")]),
                                Cell(lines=[_segments("4.10"), _segments("(3.38–4.59)")], decimal=True)])],
             decimal_cols={1})
    body = (_para_xml(_segments("Table 0. Template of the paper's tables", bold=True), "TableTitle", keep_next=True)
            + _table_xml(g, [4000, 2000])
            + _para_xml([("a", False, False, True), (" A note tied to a cell.", False, False, False)], "TableNote",
                        spacing_before=80))
    return _document_xml(body, "portrait")


def ensure_template() -> Path:
    """the template, regenerated when absent or older than this module"""
    p = template_path()
    if not p.exists() or p.stat().st_mtime < Path(__file__).stat().st_mtime:
        build_template(p)
    return p


# ----------------------------------------------------------------------------------------------- open-test
def _q(tag):
    return f"{{{W_NS}}}{tag}"


def docx_text(path: Path) -> str:
    with zipfile.ZipFile(path) as z:
        root = ET.fromstring(z.read("word/document.xml"))
    paras = []
    for p in root.iter(_q("p")):
        paras.append("".join(t.text or "" for t in p.iter(_q("t"))))
    return "\n".join(paras)


def open_test(path: Path, *, allow_ref_placeholders: bool = False, pandoc: bool = True) -> dict:
    """re-open a table DOCX: package and XML parse; Arial 8 pt defaults and the 9 pt bold title style; per table
    a top and a bottom rule, a rule under the header, no vertical rule, no inside rule, no cell shading, a repeated
    header row; no run that overrides the font; no forbidden string in the text; pandoc can read it"""
    probs, checks = [], {}
    try:
        z = zipfile.ZipFile(path)
        names = set(z.namelist())
        for need in ("[Content_Types].xml", "word/document.xml", "word/styles.xml", "_rels/.rels"):
            if need not in names:
                probs.append(f"package lacks {need}")
        doc = ET.fromstring(z.read("word/document.xml"))
        sty = ET.fromstring(z.read("word/styles.xml"))
    except Exception as e:  # noqa: BLE001
        return dict(ok=False, problems=[f"cannot open: {type(e).__name__}: {e}"], checks={})
    rf = sty.find(f"{_q('docDefaults')}/{_q('rPrDefault')}/{_q('rPr')}/{_q('rFonts')}")
    sz = sty.find(f"{_q('docDefaults')}/{_q('rPrDefault')}/{_q('rPr')}/{_q('sz')}")
    checks["default_font"] = rf.get(_q("ascii")) if rf is not None else None
    checks["default_size_halfpt"] = sz.get(_q("val")) if sz is not None else None
    if checks["default_font"] not in ("Arial", "Liberation Sans"):
        probs.append(f"default font {checks['default_font']!r} is not Arial")
    if checks["default_size_halfpt"] != "16":
        probs.append(f"default size {checks['default_size_halfpt']!r} half-points, not 16 (8 pt)")
    styles = {s.get(_q("styleId")): s for s in sty.iter(_q("style"))}
    tt = styles.get("TableTitle")
    if tt is None or tt.find(f"{_q('rPr')}/{_q('sz')}") is None or \
            tt.find(f"{_q('rPr')}/{_q('sz')}").get(_q("val")) != "18" or tt.find(f"{_q('rPr')}/{_q('b')}") is None:
        probs.append("style TableTitle is not 9 pt bold")
    for sid in ("TableCell", "TableHeader", "TableNote"):
        s = styles.get(sid)
        if s is None or s.find(f"{_q('rPr')}/{_q('sz')}") is None or \
                s.find(f"{_q('rPr')}/{_q('sz')}").get(_q("val")) != "16":
            probs.append(f"style {sid} is not 8 pt")
    for r in doc.iter(_q("rFonts")):
        a = r.get(_q("ascii"))
        if a and a not in ("Arial", "Liberation Sans"):
            probs.append(f"a run sets the font {a!r}")
            break
    for s_ in doc.iter(_q("sz")):
        if s_.get(_q("val")) not in ("16", "18"):
            probs.append(f"a run sets size {s_.get(_q('val'))} half-points")
            break
    for shd in doc.iter(_q("shd")):
        if (shd.get(_q("fill")) or "auto").upper() not in ("AUTO", "FFFFFF"):
            probs.append(f"cell shading {shd.get(_q('fill'))}")
            break
    tbls = list(doc.iter(_q("tbl")))
    checks["tables"] = len(tbls)
    if not tbls:
        probs.append("no table in the document")
    for ti, tb in enumerate(tbls):
        bd = tb.find(f"{_q('tblPr')}/{_q('tblBorders')}")
        sides = {c.tag.split("}")[1]: c.get(_q("val")) for c in bd} if bd is not None else {}
        if sides.get("top") != "single" or sides.get("bottom") != "single":
            probs.append(f"table {ti + 1}: no top and bottom rule ({sides})")
        for side in ("left", "right", "insideV", "insideH", "start", "end"):
            if sides.get(side) not in (None, "nil", "none"):
                probs.append(f"table {ti + 1}: {side} border {sides.get(side)}")
        rows = tb.findall(_q("tr"))
        if not rows:
            probs.append(f"table {ti + 1}: no rows")
            continue
        h = rows[0].find(f"{_q('trPr')}/{_q('tblHeader')}")
        if h is None:
            probs.append(f"table {ti + 1}: header row not marked to repeat")
        hb = [tc.find(f"{_q('tcPr')}/{_q('tcBorders')}/{_q('bottom')}") for tc in rows[0].findall(_q("tc"))]
        if not hb or any(b is None or b.get(_q("val")) != "single" for b in hb):
            probs.append(f"table {ti + 1}: no rule under the header")
        for tc in tb.iter(_q("tc")):
            tcb = tc.find(f"{_q('tcPr')}/{_q('tcBorders')}")
            if tcb is not None:
                for c in tcb:
                    nm = c.tag.split("}")[1]
                    if nm in ("left", "right", "start", "end", "insideV") and c.get(_q("val")) not in ("nil", "none"):
                        probs.append(f"table {ti + 1}: vertical rule in a cell")
                        break
        last = rows[-1].findall(_q("tc"))
        if len(rows) > 1 and any((tc.find(f"{_q('tcPr')}/{_q('tcBorders')}/{_q('bottom')}") is None or
                                  tc.find(f"{_q('tcPr')}/{_q('tcBorders')}/{_q('bottom')}").get(_q("val")) != "single")
                                 for tc in last):
            probs.append(f"table {ti + 1}: last row has no bottom rule")
    text = docx_text(path)
    bad_words = []
    for ln in text.splitlines():
        if not allow_ref_placeholders and "[ref:" in ln:
            bad_words.append("[ref:")
        for f in textlib.process_word_findings(ln.replace("[ref:", "(ref ") if allow_ref_placeholders else ln):
            if not f.startswith(("snake_case identifier", "internal locus label")):   # checked per column at write
                bad_words.append(f)
        m = textlib.STATE_PHRASES.search(_strip_symbol_defs(ln))
        if m:
            bad_words.append(m.group(0))
        if "[[UNRESOLVED" in ln:
            bad_words.append("[[UNRESOLVED")
    if bad_words:
        probs.append(f"forbidden strings in the text: {sorted(set(bad_words))[:5]}")
    if pandoc and shutil.which("pandoc"):
        r = subprocess.run(["pandoc", "-f", "docx", "-t", "plain", str(path)], capture_output=True, text=True)
        checks["pandoc_read"] = "ok" if r.returncode == 0 else f"exit {r.returncode}: {r.stderr.strip()[:200]}"
        if r.returncode != 0:
            probs.append(f"pandoc cannot read it: {r.stderr.strip()[:200]}")
    return dict(ok=not probs, problems=probs, checks=checks)


# =============================================================================================== XLSX
def _col_letter(i: int) -> str:
    s = ""
    i += 1
    while i:
        i, r = divmod(i - 1, 26)
        s = chr(65 + r) + s
    return s


def _xlsx_cell(ref: str, v, style: int) -> str:
    if v is None or (isinstance(v, float) and not math.isfinite(v)):
        return ""
    if isinstance(v, (int, float, np.integer, np.floating)) and not isinstance(v, (bool, np.bool_)):
        return f'<c r="{ref}" s="{style}"><v>{repr(float(v)) if isinstance(v, float) else int(v)}</v></c>'
    s = str(v)
    s = re.sub(r"[\x00-\x08\x0b\x0c\x0e-\x1f]", "", s)
    return f'<c r="{ref}" t="inlineStr" s="{style}"><is><t xml:space="preserve">{_xesc(s)}</t></is></c>'


def write_xlsx(path: Path, table_id: str, title: str, grids, note_lines) -> None:
    """a minimal, standard SpreadsheetML workbook: one sheet per part (header row bold and frozen, numbers as numbers
    with thousands separators), and an 'About' sheet (title, column dictionary, notes)"""
    fmts = ["General"]
    for g in grids:
        for rr in g.xlsx_rows:
            for v, f, _raw in rr:
                if f and f not in fmts:
                    fmts.append(f)
    numfmt_id = {f: (0 if f == "General" else 164 + i) for i, f in enumerate(fmts)}
    # cellXfs: 0 default; 1 bold; 2.. number formats
    xfs = ['<xf numFmtId="0" fontId="0" fillId="0" borderId="0" xfId="0"/>',
           '<xf numFmtId="0" fontId="1" fillId="0" borderId="0" xfId="0" applyFont="1"/>']
    style_of = {}
    for f in fmts:
        style_of[f] = len(xfs)
        xfs.append(f'<xf numFmtId="{numfmt_id[f]}" fontId="0" fillId="0" borderId="0" xfId="0" '
                   f'applyNumberFormat="1"/>')
    numfmts = "".join(f'<numFmt numFmtId="{numfmt_id[f]}" formatCode="{_xesc(f)}"/>' for f in fmts if f != "General")
    styles = ('<?xml version="1.0" encoding="UTF-8" standalone="yes"?>'
              '<styleSheet xmlns="http://schemas.openxmlformats.org/spreadsheetml/2006/main">'
              + (f'<numFmts count="{len(fmts) - 1}">{numfmts}</numFmts>' if len(fmts) > 1 else "") +
              '<fonts count="2"><font><sz val="10"/><name val="Arial"/><family val="2"/></font>'
              '<font><b/><sz val="10"/><name val="Arial"/><family val="2"/></font></fonts>'
              '<fills count="2"><fill><patternFill patternType="none"/></fill><fill><patternFill patternType="gray125"/>'
              '</fill></fills><borders count="1"><border><left/><right/><top/><bottom/><diagonal/></border></borders>'
              '<cellStyleXfs count="1"><xf numFmtId="0" fontId="0" fillId="0" borderId="0"/></cellStyleXfs>'
              f'<cellXfs count="{len(xfs)}">{"".join(xfs)}</cellXfs>'
              '<cellStyles count="1"><cellStyle name="Normal" xfId="0" builtinId="0"/></cellStyles>'
              "</styleSheet>")
    sheets = []
    for g in grids:
        rows_xml = []
        hdr = "".join(_xlsx_cell(f"{_col_letter(j)}1", h, 1) for j, h in enumerate(g.xlsx_header))
        rows_xml.append(f'<row r="1">{hdr}</row>')
        for i, rr in enumerate(g.xlsx_rows, start=2):
            cs = "".join(_xlsx_cell(f"{_col_letter(j)}{i}", v, style_of.get(f or "General", 0) if f else 0)
                         for j, (v, f, _raw) in enumerate(rr))
            rows_xml.append(f'<row r="{i}">{cs}</row>')
        widths = []
        for j, h in enumerate(g.xlsx_header):
            vals = [len(str(rr[j][0])) for rr in g.xlsx_rows[:500]] + [len(h)]
            widths.append(min(max(vals) + 2, 60))
        cols = "".join(f'<col min="{j + 1}" max="{j + 1}" width="{w}" customWidth="1"/>' for j, w in enumerate(widths))
        name = (f"Part {g.key}" if g.key else "Table")
        sheets.append((name, '<?xml version="1.0" encoding="UTF-8" standalone="yes"?>'
                       '<worksheet xmlns="http://schemas.openxmlformats.org/spreadsheetml/2006/main">'
                       '<sheetViews><sheetView workbookViewId="0"><pane ySplit="1" topLeftCell="A2" activePane="bottomLeft"'
                       ' state="frozen"/></sheetView></sheetViews>'
                       f"<cols>{cols}</cols><sheetData>{''.join(rows_xml)}</sheetData></worksheet>"))
    about = [(f"{display_id(table_id)}. {title}", 1)]
    for g in grids:
        if g.title_lines:
            about.append(("", 0))
            about.append((_plain(g.title_lines), 1))
        about.append(("Column", 1))
        for j, h in enumerate(g.xlsx_header):
            d = dict(g.dictionary or []).get(h, "")
            about.append((f"{h}: {d}" if d else h, 0))
    about.append(("", 0))
    about.append(("Notes", 1))
    about += [(_plain([ln]), 0) for ln in note_lines]
    arows = "".join(f'<row r="{i}">{_xlsx_cell(f"A{i}", t, s)}</row>' for i, (t, s) in enumerate(about, start=1))
    sheets.append(("About", '<?xml version="1.0" encoding="UTF-8" standalone="yes"?>'
                   '<worksheet xmlns="http://schemas.openxmlformats.org/spreadsheetml/2006/main">'
                   '<cols><col min="1" max="1" width="120" customWidth="1"/></cols>'
                   f"<sheetData>{arows}</sheetData></worksheet>"))
    wb = ('<?xml version="1.0" encoding="UTF-8" standalone="yes"?>'
          '<workbook xmlns="http://schemas.openxmlformats.org/spreadsheetml/2006/main" '
          'xmlns:r="http://schemas.openxmlformats.org/officeDocument/2006/relationships"><sheets>'
          + "".join(f'<sheet name="{_xesc(n)}" sheetId="{i}" r:id="rId{i}"/>' for i, (n, _) in enumerate(sheets, 1))
          + "</sheets></workbook>")
    wbrels = ('<?xml version="1.0" encoding="UTF-8" standalone="yes"?>'
              '<Relationships xmlns="http://schemas.openxmlformats.org/package/2006/relationships">'
              + "".join(f'<Relationship Id="rId{i}" Type="http://schemas.openxmlformats.org/officeDocument/2006/'
                        f'relationships/worksheet" Target="worksheets/sheet{i}.xml"/>' for i in range(1, len(sheets) + 1))
              + f'<Relationship Id="rId{len(sheets) + 1}" Type="http://schemas.openxmlformats.org/officeDocument/2006/'
                f'relationships/styles" Target="styles.xml"/></Relationships>')
    ct = ('<?xml version="1.0" encoding="UTF-8" standalone="yes"?>'
          '<Types xmlns="http://schemas.openxmlformats.org/package/2006/content-types">'
          '<Default Extension="rels" ContentType="application/vnd.openxmlformats-package.relationships+xml"/>'
          '<Default Extension="xml" ContentType="application/xml"/>'
          '<Override PartName="/xl/workbook.xml" '
          'ContentType="application/vnd.openxmlformats-officedocument.spreadsheetml.sheet.main+xml"/>'
          '<Override PartName="/xl/styles.xml" '
          'ContentType="application/vnd.openxmlformats-officedocument.spreadsheetml.styles+xml"/>'
          + "".join(f'<Override PartName="/xl/worksheets/sheet{i}.xml" '
                    'ContentType="application/vnd.openxmlformats-officedocument.spreadsheetml.worksheet+xml"/>'
                    for i in range(1, len(sheets) + 1)) + "</Types>")
    rels = ('<?xml version="1.0" encoding="UTF-8" standalone="yes"?>'
            '<Relationships xmlns="http://schemas.openxmlformats.org/package/2006/relationships">'
            '<Relationship Id="rId1" Type="http://schemas.openxmlformats.org/officeDocument/2006/relationships/'
            'officeDocument" Target="xl/workbook.xml"/></Relationships>')
    tmp = path.with_suffix(".xlsx.tmp")
    with zipfile.ZipFile(tmp, "w", zipfile.ZIP_DEFLATED) as z:
        z.writestr("[Content_Types].xml", ct)
        z.writestr("_rels/.rels", rels)
        z.writestr("xl/workbook.xml", wb)
        z.writestr("xl/_rels/workbook.xml.rels", wbrels)
        z.writestr("xl/styles.xml", styles)
        for i, (_n, xml) in enumerate(sheets, 1):
            z.writestr(f"xl/worksheets/sheet{i}.xml", xml)
    tmp.replace(path)


def open_test_xlsx(path: Path, grids) -> dict:
    """re-open the XLSX: package, XML parse of every sheet, one row per table row plus the header"""
    probs = []
    ns = "{http://schemas.openxmlformats.org/spreadsheetml/2006/main}"
    try:
        with zipfile.ZipFile(path) as z:
            for i, g in enumerate(grids, 1):
                root = ET.fromstring(z.read(f"xl/worksheets/sheet{i}.xml"))
                n = len(root.findall(f"{ns}sheetData/{ns}row"))
                if n != g.full_rows + 1:
                    probs.append(f"sheet {i}: {n} rows, expected {g.full_rows + 1}")
            ET.fromstring(z.read("xl/workbook.xml"))
            ET.fromstring(z.read("xl/styles.xml"))
    except Exception as e:  # noqa: BLE001
        probs.append(f"cannot open: {type(e).__name__}: {e}")
    return dict(ok=not probs, problems=probs)




# =============================================================================================== proof that DOCX open
# child order of the WordprocessingML complex types this module writes (ECMA-376 part 1, schema sequences)
_ORDER = {
    "pPr": ["pStyle", "keepNext", "keepLines", "pageBreakBefore", "framePr", "widowControl", "numPr",
            "suppressLineNumbers", "pBdr", "shd", "tabs", "suppressAutoHyphens", "kinsoku", "wordWrap", "overflowPunct",
            "topLinePunct", "autoSpaceDE", "autoSpaceDN", "bidi", "adjustRightInd", "snapToGrid", "spacing", "ind",
            "contextualSpacing", "mirrorIndents", "suppressOverlap", "jc", "textDirection", "textAlignment",
            "textboxTightWrap", "outlineLvl", "divId", "cnfStyle", "rPr", "sectPr", "pPrChange"],
    "rPr": ["rStyle", "rFonts", "b", "bCs", "i", "iCs", "caps", "smallCaps", "strike", "dstrike", "outline", "shadow",
            "emboss", "imprint", "noProof", "snapToGrid", "vanish", "webHidden", "color", "spacing", "w", "kern",
            "position", "sz", "szCs", "highlight", "u", "effect", "bdr", "shd", "fitText", "vertAlign", "rtl", "cs",
            "em", "lang", "eastAsianLayout", "specVanish", "oMath"],
    "tblPr": ["tblStyle", "tblpPr", "tblOverlap", "bidiVisual", "tblStyleRowBandSize", "tblStyleColBandSize", "tblW",
              "jc", "tblCellSpacing", "tblInd", "tblBorders", "shd", "tblLayout", "tblCellMar", "tblLook",
              "tblCaption", "tblDescription"],
    "tcPr": ["cnfStyle", "tcW", "gridSpan", "hMerge", "vMerge", "tcBorders", "shd", "noWrap", "tcMar",
             "textDirection", "tcFitText", "vAlign", "hideMark"],
    "tblBorders": ["top", "left", "start", "bottom", "right", "end", "insideH", "insideV"],
    "tcBorders": ["top", "left", "start", "bottom", "right", "end", "insideH", "insideV", "tl2br", "tr2bl"],
    "sectPr": ["headerReference", "footerReference", "footnotePr", "endnotePr", "type", "pgSz", "pgMar", "paperSrc",
               "pgBorders", "lnNumType", "pgNumType", "cols", "formProt", "vAlign", "noEndnote", "titlePg",
               "textDirection", "bidi", "rtlGutter", "docGrid", "printerSettings"],
    "tbl": ["bookmarkStart", "tblPr", "tblGrid", "tr"],
    "tr": ["tblPrEx", "trPr", "tc"],
    "tc": ["tcPr", "p", "tbl"],
}
_PKG = "http://schemas.openxmlformats.org/package/2006/"


def docx_proof(path: Path, lint: dict | None = None) -> dict:
    """independent evidence that a DOCX opens in Word-compatible software, without Word: (1) package: every part
    has a content type, every internal relationship target exists, the main-document relationship points at
    word/document.xml, the required parts exist, every XML part is well-formed; (2) schema order: the children of
    pPr, rPr, tblPr, tcPr, tblBorders, tcBorders, sectPr, tbl, tr and tc follow the ECMA-376 sequences; (3) pandoc
    -f docx -t html: per printed grid, a table with a header row, one row per TSV row plus one per spanner row, and as
    many columns as the printed grid has"""
    import posixpath
    res = dict(file=Path(path).name, package="ok", xml_parser="", schema_order="ok", pandoc_html="", problems=[])
    try:
        from lxml import etree as LX           # noqa: F401  (not in env adhesome: stdlib parser otherwise)
        parse = LX.fromstring
        res["xml_parser"] = "lxml"
    except ImportError:
        parse = ET.fromstring
        res["xml_parser"] = "xml.etree (lxml not installed)"
    with zipfile.ZipFile(path) as z:
        names = set(z.namelist())
        for need in ("[Content_Types].xml", "_rels/.rels", "word/document.xml", "word/styles.xml",
                     "word/_rels/document.xml.rels"):
            if need not in names:
                res["problems"].append(f"missing part {need}")
        for n in names:
            if n.endswith((".xml", ".rels")):
                try:
                    parse(z.read(n))
                except Exception as e:  # noqa: BLE001
                    res["problems"].append(f"{n} not well-formed: {e}")
        ct = ET.fromstring(z.read("[Content_Types].xml"))
        defaults = {d.get("Extension").lower() for d in ct if d.tag.endswith("Default")}
        overrides = {o.get("PartName").lstrip("/") for o in ct if o.tag.endswith("Override")}
        for n in names:
            if n == "[Content_Types].xml" or n.endswith("/"):
                continue
            if n not in overrides and n.rsplit(".", 1)[-1].lower() not in defaults:
                res["problems"].append(f"no content type for {n}")
        if "word/document.xml" not in overrides:
            res["problems"].append("word/document.xml has no main-document content type")
        for rel in [n for n in names if n.endswith(".rels")]:
            base = posixpath.dirname(posixpath.dirname(rel))
            for r in ET.fromstring(z.read(rel)):
                if r.get("TargetMode") == "External":
                    continue
                t = r.get("Target", "")
                tgt = t.lstrip("/") if t.startswith("/") else posixpath.normpath(posixpath.join(base, t))
                if tgt not in names:
                    res["problems"].append(f"{rel}: target {t} not in the package")
                if rel == "_rels/.rels" and r.get("Type", "").endswith("/officeDocument") and tgt != "word/document.xml":
                    res["problems"].append("officeDocument relationship does not point at word/document.xml")
        doc = ET.fromstring(z.read("word/document.xml"))
    if res["problems"]:
        res["package"] = "FAILED"
    bad = []
    for el in doc.iter():
        tag = el.tag.split("}")[1] if "}" in el.tag else el.tag
        seq = _ORDER.get(tag)
        if not seq:
            continue
        kids = [c.tag.split("}")[1] for c in el]
        idx = [seq.index(k) for k in kids if k in seq]
        unknown = [k for k in kids if k not in seq]
        if idx != sorted(idx) or unknown:
            bad.append(f"{tag}: {kids}")
    if bad:
        res["schema_order"] = f"FAILED ({len(bad)}): {bad[:3]}"
        res["problems"] += bad[:3]
    if shutil.which("pandoc"):
        r = subprocess.run(["pandoc", "-f", "docx", "-t", "html", str(path)], capture_output=True, text=True)
        if r.returncode != 0:
            res["pandoc_html"] = f"FAILED: {r.stderr.strip()[:200]}"
            res["problems"].append(res["pandoc_html"])
        else:
            html = r.stdout
            tables = re.findall(r"<table.*?</table>", html, flags=re.S)
            info = []
            for t in tables:
                head = re.search(r"<thead>(.*?)</thead>", t, flags=re.S)
                body = re.search(r"<tbody>(.*?)</tbody>", t, flags=re.S)
                rows = re.findall(r"<tr.*?</tr>", body.group(1) if body else "", flags=re.S)
                span = sum(1 for x in rows if re.search(r'colspan="\d+"', x))
                ncol = len(re.findall(r"<t[hd][ >]", re.findall(r"<tr.*?</tr>", head.group(1), flags=re.S)[0])) \
                    if head else 0
                info.append(dict(header=bool(head), rows=len(rows) - span, spanners=span, columns=ncol))
            res["pandoc_tables"] = info
            # compare, in order, with what the lint record says each part prints
            if lint is not None:
                expect = []
                for p in lint["parts"]:
                    ncol = len(p["widths_mm"])
                    if p["printed"] != "all":
                        expect.append((p["key"], "dictionary", len(p["columns"]), 2))
                    if p["printed"] == "all":
                        expect.append((p["key"], "grid", p["n_rows"], ncol))
                    elif p["printed"] == "excerpt":
                        expect.append((p["key"], "excerpt", p["excerpt"], ncol))
                if len(expect) != len(info):
                    res["problems"].append(f"pandoc: {len(info)} tables, expected {len(expect)}")
                for (k, what, nrow, ncol), t in zip(expect, info):
                    if not t["header"]:
                        res["problems"].append(f"part {k or '-'} {what}: no header row after pandoc")
                    if t["rows"] != nrow or t["columns"] != ncol:
                        res["problems"].append(f"part {k or '-'} {what}: {t['rows']} rows x {t['columns']} columns "
                                               f"after pandoc, expected {nrow} x {ncol} (TSV rows / printed columns)")
                res["pandoc_html"] = (f"{len(info)} tables; " + "; ".join(
                    f"{k or '-'} {what} {t['rows']}x{t['columns']}" for (k, what, _r, _c), t in zip(expect, info)))
            else:
                res["pandoc_html"] = f"{len(info)} tables (no lint record to compare)"
    res["ok"] = not res["problems"]
    return res


def proof_all(outdir: Path | None = None) -> Path:
    """docx_proof for every table DOCX (tables/ and tables/draft/); writes tables/template/proof/docx_proof.tsv"""
    od = Path(outdir) if outdir else figio.REPO / "tables" / "template" / "proof"
    od.mkdir(parents=True, exist_ok=True)
    rows = []
    for d in (figio.REPO / "tables", figio.REPO / "tables" / "draft"):
        for f in sorted(d.glob("Table*.docx")):
            lj = f.with_suffix(".lint.json")
            lint = json.loads(lj.read_text(encoding="utf-8")) if lj.exists() else None
            r = docx_proof(f, lint)
            rows.append(dict(file=figio.rel(f), ok=r["ok"], package=r["package"], xml_parser=r["xml_parser"],
                             schema_order=r["schema_order"], pandoc_html=r["pandoc_html"],
                             problems="; ".join(r["problems"])))
    out = od / "docx_proof.tsv"
    pd.DataFrame(rows).to_csv(out, sep="\t", index=False)
    return out


if __name__ == "__main__":
    if sys.argv[1:] == ["--proof"]:
        print(figio.rel(proof_all()))
    elif sys.argv[1:] == ["--template"]:
        print(figio.rel(build_template()))
    elif len(sys.argv) == 3 and sys.argv[1] == "--open-test":
        print(json.dumps(open_test(Path(sys.argv[2])), indent=1))
    else:
        print("usage: tablelib.py --template | --open-test <file.docx>", file=sys.stderr)
        sys.exit(2)
