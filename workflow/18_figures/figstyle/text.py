"""Species, gene and protein names; number formats; plain log and position axes (module_spec.md section 5).

Gene and protein names are checked against results/integrated/gene_models/nomenclature_synonyms.tsv when the
function is called (never at import): a name that is not in the table raises, naming the table.
"""
from __future__ import annotations

import csv
import math
import re
from typing import Sequence

from matplotlib.ticker import FixedLocator, FuncFormatter, LogLocator, MaxNLocator, NullFormatter

from . import _state
from . import semantics as S

MINUS = "−"
EN_DASH = "–"
THIN = " "
SYNONYM_TABLE = _state.REPO / "results" / "integrated" / "gene_models" / "nomenclature_synonyms.tsv"


# ================================================================================================ numbers
def num(x: float, decimals: int = 0) -> str:
    """thousands comma from 1,000; U+2212 minus; fixed decimals"""
    if x is None or (isinstance(x, float) and math.isnan(x)):
        raise ValueError("num() of a missing value")
    s = f"{abs(float(x)):,.{decimals}f}"
    neg = float(x) < 0 and float(s.replace(",", "")) != 0
    return (MINUS if neg else "") + s


def pct(x: float, decimals: int = 0) -> str:
    """fraction -> '25%'"""
    return num(100 * float(x), decimals) + "%"


def rng(lo: float, hi: float, unit: str = "", decimals: int = 0) -> str:
    """'4–5', '28–32 bits' (en dash, no spaces)"""
    s = f"{num(lo, decimals)}{EN_DASH}{num(hi, decimals)}"
    return f"{s} {unit}" if unit else s


def n_label(n: int) -> str:
    """'n = 26'"""
    return f"n = {num(n)}"


def kb(bp: float, decimals: int = 1) -> str:
    """'5.36 kb'; Mb above 1,000 kb"""
    if abs(bp) >= 1e6:
        return f"{num(bp / 1e6, decimals)} Mb"
    return f"{num(bp / 1e3, decimals)} kb"


# ================================================================================================ species
def _math_escape(s: str) -> str:
    return (s.replace("\\", r"\\").replace("{", r"\{").replace("}", r"\}").replace("_", r"\_")
            .replace("%", r"\%").replace("$", r"\$").replace("#", r"\#").replace("&", r"\&"))


def species(tag_or_name: str, *, short: bool = True, qualifier: str | None = None, bold: bool = False) -> str:
    """Italic species name for a mixed string (mathtext); thin space after an abbreviated genus; qualifier roman."""
    sp = S.species_entry(tag_or_name)
    name = sp.short if short else sp.full
    if ". " in name:
        g, rest = name.split(". ", 1)
        body = _math_escape(g) + r".\," + r"\ ".join(_math_escape(w) for w in rest.split(" "))
    else:
        body = r"\ ".join(_math_escape(w) for w in name.split(" "))
    cmd = r"\mathbfit" if bold else r"\mathit"
    out = f"${cmd}{{{body}}}$"
    if qualifier:
        out += f" ({qualifier})"
    return out


def species_plain(tag_or_name: str, *, short: bool = True) -> str:
    """plain display string (to be set in italics by the caller's text properties, e.g. via set_species_labels)"""
    sp = S.species_entry(tag_or_name)
    return sp.short if short else sp.full


def set_species_labels(axis, tags: Sequence[str], *, short: bool = True, qualifiers: Sequence[str | None] | None = None
                       ) -> None:
    """Tick labels as plain italic strings; the focal species bold. axis: ax.xaxis or ax.yaxis (ticks already placed)."""
    _state.require_use()
    labels = []
    for i, t in enumerate(tags):
        s = species_plain(t, short=short)
        labels.append(s)
    axis.set_ticklabels(labels)
    _style_ticks(axis, [dict(fontstyle="italic", fontweight="bold" if S.species_entry(t).focal else "normal")
                        for t in tags])
    if qualifiers:
        raise NotImplementedError("qualifiers on tick labels: write them as a second tick row or in the legend")


def _style_ticks(axis, props) -> None:
    """apply per-tick text properties to label1 AND label2 of the major ticks (labels moved to the top or right with
    tick_top()/tick_right() keep their style)"""
    for tick, pr in zip(axis.get_major_ticks(), props):
        for lab in (tick.label1, tick.label2):
            lab.set(**pr)


def italic_text(text_artist, *, bold: bool = False):
    """make an existing text artist italic (species or gene labels written as plain strings)"""
    text_artist.set_fontstyle("italic")
    if bold:
        text_artist.set_fontweight("bold")
    return text_artist


# ========================================================================================= gene / protein
_SYN: dict | None = None
_ID_TOKEN = re.compile(r"[A-Za-z][A-Za-z0-9]*(?:[-.][A-Za-z0-9]+)*")


def _expand(name: str) -> list[str]:
    """identifier tokens of one 'name' cell: 'Tso22a-e' -> Tso22a..e; 'TSO45-A1..A7' -> TSO45-A1..A7;
    'A (B)' -> A, B; 'oncA / oncB' -> oncA, oncB; 'TSO45-1 gene' -> TSO45-1"""
    out = []
    s = re.sub(r"\((?:[^()]*\s[^()]*)\)", " ", name)          # parenthetical notes with spaces
    s = s.replace(" gene", " ").replace("(", " ").replace(")", " ")
    for part in re.split(r"\s*/\s*|,\s*|\s+and\s+|\s+", s):
        part = part.strip()
        if not part:
            continue
        m = re.match(r"^([A-Za-z]+\d+)([a-z])-([a-z])$", part)           # Tso22a-e
        if m:
            out += [m.group(1) + chr(c) for c in range(ord(m.group(2)), ord(m.group(3)) + 1)]
            continue
        m = re.match(r"^(.*-)([A-Z])(\d+)\.\.[A-Z]?(\d+)$", part)        # TSO45-A1..A7
        if m:
            out += [f"{m.group(1)}{m.group(2)}{i}" for i in range(int(m.group(3)), int(m.group(4)) + 1)]
            continue
        m = re.match(r"^([A-Za-z]+)(\d+)/(\d+)$", part)                  # ToW5/7
        if m:
            out += [m.group(1) + m.group(2), m.group(1) + m.group(3)]
            continue
        if re.search(r"\d", part) or part in ("oncA", "oncB"):
            out.append(part.rstrip(".,;"))
    return out


def _synonyms() -> dict:
    """{'gene': set, 'protein': set}; read on first use, re-read when the file changes"""
    global _SYN
    p = SYNONYM_TABLE
    if not p.exists():
        raise FileNotFoundError(f"gene/protein names are checked against {p}, which does not exist")
    mt = p.stat().st_mtime
    if _SYN is not None and _SYN.get("_mtime") == mt:
        return _SYN
    genes, proteins = set(), set()
    with open(p, newline="") as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))
    prefixes = set()
    for r in rows:
        name, kind = r.get("name", ""), (r.get("name_type") or "").lower()
        toks = _expand(name)
        toks.append(name.strip())
        is_prot = "protein" in kind or "synonym" in kind
        is_gene = any(w in kind for w in ("gene", "transcript", "descriptive"))
        for t in toks:
            prefixes.add(re.match(r"[A-Za-z]+", t).group(0) if re.match(r"[A-Za-z]+", t) else "")
            if is_prot:
                proteins.add(t)
            if is_gene:
                genes.add(t)
        # type-level and published short forms written in the convention column ("TSOL16 for the type", "Tso31 as
        # published"), restricted to the prefixes of the name column
        conv = r.get("convention_adopted", "") or ""
        for t in re.findall(r"\b[A-Za-z]+\d+[A-Za-z0-9]*(?:-\d+[A-Za-z]?)?\b", conv):
            pre = re.match(r"[A-Za-z]+", t).group(0)
            if any(pre == q for q in prefixes) and not t.endswith("-n"):
                (proteins if is_prot else genes).add(t)
                genes.add(t)
    # a gene or locus label may carry the protein spelling in italics (STYLE_GUIDE 3.3: *TSOL18*, *TSOL16*)
    genes |= proteins
    _SYN = {"gene": genes, "protein": proteins, "_mtime": mt}
    return _SYN


def _mathit(name: str) -> str:
    # hyphens stay hyphens (mathtext would print a minus): \text{-}
    parts = name.split("-")
    return "$" + r"\text{-}".join(r"\mathit{%s}" % _math_escape(p) if p else "" for p in parts) + "$"


def gene(name: str) -> str:
    """italic gene / locus / transcript name (mathtext); the name must be in the synonym table"""
    syn = _synonyms()
    if name not in syn["gene"]:
        raise KeyError(f"gene name {name!r} is not in {SYNONYM_TABLE} (gene, locus or transcript names; "
                       f"the figure module adds nothing to that table)")
    return _mathit(name)


def gene_plain(name: str) -> str:
    """the checked gene name as a plain string (for tick labels set italic with set_tick_labels(kind='gene'))"""
    gene(name)
    return name


def protein(name: str) -> str:
    """roman protein / antigen name; must be in the synonym table as a protein"""
    syn = _synonyms()
    if name not in syn["protein"]:
        raise KeyError(f"protein name {name!r} is not in {SYNONYM_TABLE} as a protein")
    return name


def set_tick_labels(axis, labels: Sequence[str], *, kind: str = "plain") -> None:
    """tick labels of one kind: 'plain', 'gene' (italic, checked), 'protein' (roman, checked), 'species' (italic)"""
    _state.require_use()
    if kind == "species":
        return set_species_labels(axis, labels)
    if kind == "gene":
        labels = [gene_plain(n) for n in labels]
    elif kind == "protein":
        labels = [protein(n) for n in labels]
    elif kind != "plain":
        raise ValueError(f"unknown label kind {kind!r}")
    axis.set_ticklabels(list(labels))
    if kind == "gene":
        _style_ticks(axis, [dict(fontstyle="italic")] * len(labels))


# ============================================================================================ axes formats
def _plain(v, _pos=None):
    if v == 0:
        return "0"
    if abs(v) >= 1:
        return num(v, 0) if abs(v - round(v)) < 1e-9 else num(v, 1)
    d = max(0, -int(math.floor(math.log10(abs(v)))))
    return num(v, d)


def plain_log_axis(axis, *, ticks: Sequence[float] | None = None) -> None:
    """Log axis (STYLE_AMENDMENTS 12): decades labelled with plain numbers (0.1, 1, 10, 100, 1,000; never 10^n),
    2 and 5 of every decade as unlabelled minor ticks, at most six labels. Only an axis that shows fewer than two
    decades labels 1-2-5. `ticks` sets the labelled ticks explicitly (they must follow the same rule: lint
    10 log-ticks)."""
    _state.require_use()
    lo, hi = sorted(axis.get_view_interval())
    if ticks is not None:
        axis.set_major_locator(FixedLocator(list(ticks)))
    else:
        n_dec = (math.floor(math.log10(hi)) - math.ceil(math.log10(lo)) + 1) if lo > 0 and hi > 0 else 3
        axis.set_major_locator(LogLocator(base=10, subs=(1.0,) if n_dec >= 2 else (1.0, 2.0, 5.0)))
    axis.set_minor_locator(LogLocator(base=10, subs=(2.0, 5.0)))
    axis.set_major_formatter(FuncFormatter(_plain))
    axis.set_minor_formatter(NullFormatter())


def frac(k: int, n: int, upper: float | None = None, *, note: str | None = None) -> str:
    """read fraction 'k/n' without spaces (A-012); with `upper` (a fraction, e.g. the Wilson upper bound of a 0/n
    row): '0/122 (at most 3.1%)'; `note` is appended inside the brackets ('one-sided 95%')"""
    from .names import frac as _f
    s = _f(k, n)
    if upper is not None:
        u = 100 * float(upper)
        b = f"at most {num(u, 1 if u < 10 else 0)}%"
        s += f" ({b}{', ' + note if note else ''})"
    return s


def compact_num(v: float) -> str:
    """cell numerals of at most four characters (STYLE_GUIDE 5.6): 0.4, 12, 850, 1.2k, 12k, 120k; U+2212 minus"""
    a = abs(float(v))
    if a < 10:
        s = num(a, 1) if a % 1 else num(a, 0)
    elif a < 1000:
        s = num(a, 0)
    elif a < 10_000:
        s = f"{a / 1000:.1f}k".replace(".0k", "k")
    elif a < 1_000_000:
        s = f"{a / 1000:.0f}k"
    else:
        s = f"{a / 1e6:.1f}M".replace(".0M", "M")
    return (MINUS if float(v) < 0 and s != "0" else "") + s


def ref(key_panel: str) -> str:
    """'Fig 4A'-style cross-reference of a product key from figures/FIGURE_SET_FINAL.tsv (textlib.resolve_refs):
    ref('copy_number.C') -> 'Fig 4C'. Text in figures never types a figure number (CONTRIBUTING 7.3)."""
    import textlib  # noqa: PLC0415  (workflow/18_figures is on sys.path in every figure script)
    out, _used, errors, present = textlib.resolve_refs("{ref:" + key_panel + "}")
    if errors or not present:
        raise KeyError(f"cross-reference {key_panel!r}: {'; '.join(errors) or 'FIGURE_SET_FINAL.tsv missing'}")
    return out


def position_axis(ax, start_bp: int, end_bp: int, *, unit_on_last_tick: bool = True, nbins: int = 6) -> float:
    """x axis in kb (Mb above 1,000 kb) from start to end; returns the divisor (1e3 or 1e6) for data in bp.
    The unit is printed on the last tick label ('12 kb') or, with unit_on_last_tick=False, as the axis title."""
    _state.require_use()
    div = 1e6 if (end_bp - start_bp) > 1e6 else 1e3
    unit = "Mb" if div == 1e6 else "kb"
    lo, hi = start_bp / div, end_bp / div
    ax.set_xlim(lo, hi)
    loc = MaxNLocator(nbins=nbins, steps=[1, 2, 5, 10])
    ticks = [t for t in loc.tick_values(lo, hi) if lo - 1e-9 <= t <= hi + 1e-9]
    ax.set_xticks(ticks)
    step = ticks[1] - ticks[0] if len(ticks) > 1 else 1
    dec = max(0, -int(math.floor(math.log10(step) + 1e-9))) if step < 1 else 0
    labs = [num(t, dec) for t in ticks]
    if unit_on_last_tick and labs:
        labs[-1] = f"{labs[-1]} {unit}"
    else:
        ax.set_xlabel(f"Position ({unit})")
    ax.set_xticklabels(labs)
    return div
