"""Shared helpers of the supplementary-table scripts tableS14.py ... tableS26.py (workflow/18_figures/tables/).

Only presentation helpers live here: cell states, per-value decimals, display names and orders taken from
figstyle.semantics (the one module that holds the canonical orders of consistency_rules.md), and a writer for long
tables (full TSV; Markdown/DOCX restricted to a display subset with a footnote). Data are read by each script through
figio.load / figio.path only; nothing here reads a file or types a number that is printed.
"""
from __future__ import annotations

import json
import re
import shutil
import sys
import tempfile
from pathlib import Path

import pandas as pd

HERE = Path(__file__).resolve().parent
FIGDIR = HERE.parent
for _p in (str(FIGDIR), str(HERE)):
    if _p not in sys.path:
        sys.path.insert(0, _p)

import figio  # noqa: E402
import tablelib  # noqa: E402
import textlib  # noqa: E402
from figstyle import semantics as sem  # noqa: E402


# --------------------------------------------------------------------------------------------- cell states
class _State:
    def __init__(self, key: str):
        self.key = key

    def __repr__(self):
        return f"<{self.key}>"


NA = _State("not_applicable")      # the measure does not exist for this row
ND = _State("not_detected")        # measured, nothing found
NS = _State("not_assessed")        # could have been measured, was not


class Ann:
    """a value printed together with an explicit state, e.g. Ann(0, 'not_detected') -> '0 (not detected)'"""

    def __init__(self, value, state: "_State"):
        self.value, self.state = value, state


def zero_nd(n):
    """a count; zero is printed '0 (not detected)'"""
    n = integer(n)
    return Ann(0, ND) if n == 0 else n


class Fx(float):
    """a float that carries its own number of decimals (one column can then hold rates and fractions)"""

    def __new__(cls, v, dec: int):
        o = float.__new__(cls, float(v))
        o.dec = int(dec)
        return o


def fx(v, dec: int):
    """Fx(v, dec), or NS for a missing value"""
    if v is None or (isinstance(v, float) and pd.isna(v)):
        return NS
    try:
        if pd.isna(v):
            return NS
    except (TypeError, ValueError):
        pass
    return Fx(v, dec)


def fx_format(x) -> str:
    """number_formats callable for columns holding Fx values (plain ints are printed as integers)"""
    if isinstance(x, Fx):
        return textlib.format_number(float(x), x.dec)
    xf = float(x)
    if xf.is_integer():
        return textlib.format_number(xf, 0)
    raise tablelib.TableError(f"value {x!r} has no declared decimals (use _suppB.fx(value, decimals))")


def ival(lo, hi, dec: int):
    """an interval cell (lo, hi) printed 'lo–hi' with the column's decimals; NS if a bound is missing"""
    if lo is None or hi is None or pd.isna(lo) or pd.isna(hi):
        return NS
    return (Fx(lo, dec), Fx(hi, dec))


def ival_format(dec: int):
    return dec


def integer(v):
    """int, or NS for a missing value"""
    if v is None:
        return NS
    try:
        if pd.isna(v):
            return NS
    except (TypeError, ValueError):
        pass
    f = float(v)
    if not f.is_integer():
        raise ValueError(f"expected an integer count, got {v!r}")
    return int(f)


def frame(rows: list[dict], columns: list[str]) -> pd.DataFrame:
    """DataFrame of object columns (keeps Fx and tuples); a key missing from a row is an error"""
    for i, r in enumerate(rows):
        miss = [c for c in columns if c not in r]
        if miss:
            raise KeyError(f"row {i} lacks {miss}: {r}")
    return pd.DataFrame({c: pd.Series([r[c] for r in rows], dtype=object) for c in columns})


def finalize(df: pd.DataFrame) -> tuple[pd.DataFrame, pd.DataFrame]:
    """replace state markers by empty cells and return (df, cell_states)"""
    out = df.copy()
    st = pd.DataFrame("", index=df.index, columns=df.columns, dtype=object)
    for j, c in enumerate(df.columns):
        for i in range(df.shape[0]):
            v = df.iat[i, j]
            if isinstance(v, tablelib.Mark) and isinstance(v.value, (_State, Ann)):
                inner = v.value
                out.iat[i, j] = tablelib.Mark(None if isinstance(inner, _State) else inner.value, *v.keys)
                st.iat[i, j] = inner.key if isinstance(inner, _State) else inner.state.key
                continue
            if isinstance(v, _State):
                out.iat[i, j] = None
                st.iat[i, j] = v.key
            elif isinstance(v, Ann):
                out.iat[i, j] = v.value
                st.iat[i, j] = v.state.key
    return out, st


def write(table_id: str, df: pd.DataFrame, *, display: pd.DataFrame | None = None, display_note: str = "",
          **kw) -> dict:
    """tablelib.write_table with state markers resolved. A column 'part' becomes spanner rows (A-102) unless
    group_column is given. With `display`, the printed table (Markdown / DOCX) holds the display rows while the TSV
    and the XLSX hold every row of df (A-104); display_note is ignored (the printed form says it)."""
    d, s = finalize(df)
    if "part" in d.columns and "group_column" not in kw:
        kw["group_column"] = "part"
    if display is not None:
        dd, ds = finalize(display)
        kw["printed"] = dd[list(d.columns)]
        kw["printed_states"] = ds[list(d.columns)]
    return tablelib.write_table(table_id, d, cell_states=s, **kw)


# --------------------------------------------------------------------------------------------- display names
def species_name(tag: str) -> str:
    """full binomial (italic through species_columns)"""
    return sem.species_entry(tag).full


SUBROW_ORDER = ["tsol_wbps", "tsol_gb", "tsol_mex", "tsol_hua", "tsol_pun"]


def gene_set_label(tag: str) -> str:
    """sub-row label of a gene set or assembly tag: T. solium sub-rows of consistency_rules 1/2, else 'gene set'"""
    if tag in sem.TSOL_SUBROWS:
        return sem.TSOL_SUBROWS[tag]
    if sem.species_entry(tag).heldout:
        return "gene set (held-out specificity set)"
    if tag == "hdim_wbps":
        return "WormBase ParaSite gene set"
    if tag == "hdim":
        return "gene set (second annotation)"
    return "gene set"


def species_key(tag: str) -> tuple:
    """sort key: canonical species order, then the T. solium sub-row order"""
    sp = sem.species_entry(tag)
    sub = SUBROW_ORDER.index(tag) if tag in SUBROW_ORDER else (0 if tag == sp.key or tag == sp.tag else 1)
    return (sp.order, sub, tag)


def assembly_label(tag: str) -> str:
    return sem.ASSEMBLY[tag].label


def library_label(acc: str, with_run: bool = True) -> str:
    lib = sem.LIBRARY[acc]
    return f"{lib.label} ({acc})" if with_run else lib.label


def library_order(acc: str) -> int:
    return sem.LIBRARY[acc].order


FAMILY_CLASS_WORDS = {
    "OAF_member": "OAF units only",
    "OAF_oncA_mixed": "mixed (OAF and oncA-like units)",
    "oncA_like": "oncA-like units only",
    "family_associated_noFnIII": "no FnIII unit (associated with the family, not counted)",
}


def type_label(v) -> str:
    """display name of a rule-based named type / class label (figstyle.semantics.family_of)"""
    return sem.family_of(v).label


def type_order(v) -> int:
    return sem.family_of(v).order


EGG_CLASS = {k: lv.label for k, lv in sem.EGG_EVIDENCE.items()}
EGG_CLASS_ORDER = {k: lv.order for k, lv in sem.EGG_EVIDENCE.items()}
MODEL_CLASS = {k: lv.label for k, lv in sem.MODEL_EVIDENCE.items()}


# --------------------------------------------------------------------------------------------- retired words
_RETIRED = [
    (re.compile(r"\bTaeniidae[- ](?:restricted|specific)\b", re.I), "found only in taeniid gene sets"),
    (re.compile(r"\bsurface[_ ]candidates?\b", re.I), "adhesion-type domain predicted extracellular"),
    (re.compile(r"\badhesomes?\b", re.I), "adhesion-domain repertoire"),
    (re.compile(r"\bfixed differences?\b", re.I), "homozygous differences between the two sequenced genotypes"),
    (re.compile(r"\bisolates\b", re.I), "genotypes"),
    (re.compile(r"\bisolate\b", re.I), "genotype"),
    (re.compile(r"\bpre-?specified\b", re.I), "defined in response to review"),
]


def retire(text: str) -> str:
    """translate the retired labels listed in inventory/SUMMARY.md item 14 inside free text"""
    s = str(text)
    for rx, rep in _RETIRED:
        s = rx.sub(rep, s)
    return s


def tsol_n(df: pd.DataFrame, col: str = "tag") -> pd.DataFrame:
    return df[df[col] == "tsol_wbps"]
