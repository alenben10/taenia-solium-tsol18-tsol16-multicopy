"""Shared presentation helpers of table1.py ... table3.py and tableS1.py ... tableS13.py (workflow/18_figures/tables/).

Nothing here reads a data file or types a number that is printed: data come through figio.load / figio.path in each
script; display names and canonical orders come from figstyle.semantics (consistency_rules.md sections 1-5).
What lives here:
  * cell-state markers (ND not detected, NS not assessed, NA not applicable) and frame()/write() that turn them into
    tablelib cell_states;
  * number helpers that carry their decimals (Fx) and interval strings with an en dash;
  * display names: species, gene sets, assemblies, libraries, genotypes, family types and classes;
  * translate(): the retired labels that still sit inside the data (inventory SUMMARY "Retired labels inside data").
"""
from __future__ import annotations

import re
import sys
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

EN = "–"


# --------------------------------------------------------------------------------------------- cell states
class _State:
    def __init__(self, key: str):
        self.key = key

    def __repr__(self):
        return f"<{self.key}>"


ND = _State("not_detected")       # measured, nothing found
NS = _State("not_assessed")       # could have been measured, was not (or the input is not there yet)
NA = _State("not_applicable")     # the measure does not exist for this row
NSEEN = _State("not_seen")        # a published variant not seen in a library: printed 'not seen (0/n)'


class WithState:
    """a value printed together with its state, e.g. 0 (not detected)"""

    def __init__(self, value, state: _State):
        self.value, self.state = value, state


def zero_nd(v):
    """a count; zero is printed '0 (not detected)'"""
    if missing(v):
        return NS
    v = int(float(v))
    return WithState(0, ND) if v == 0 else v


def missing(v) -> bool:
    if v is None:
        return True
    if isinstance(v, (_State, WithState)):
        return False
    try:
        return bool(pd.isna(v))
    except (TypeError, ValueError):
        return False


class Fx(float):
    """a float that carries its own number of decimals"""

    def __new__(cls, v, dec: int):
        o = float.__new__(cls, float(v))
        o.dec = int(dec)
        return o


def fx(v, dec: int, state=NS):
    return state if missing(v) else Fx(v, dec)


def fx_format(x) -> str:
    """number_formats callable: Fx with its decimals; plain integers as integers"""
    if isinstance(x, Fx):
        return textlib.format_number(float(x), x.dec)
    xf = float(x)
    if xf.is_integer():
        return textlib.format_number(xf, 0)
    raise tablelib.TableError(f"value {x!r} has no declared decimals")


def num(v, dec: int = 0) -> str:
    """formatted number (thousands comma, U+2212 minus)"""
    return textlib.format_number(v, dec)


def integer(v, state=NS):
    if missing(v):
        return state
    f = float(v)
    if not f.is_integer():
        raise ValueError(f"expected an integer, got {v!r}")
    return int(f)


def ci(v, lo, hi, dec: int = 2) -> str:
    """'4.53 (3.82–4.87)'"""
    return f"{num(v, dec)} ({num(lo, dec)}{EN}{num(hi, dec)})"


def rng(lo, hi, dec: int = 2) -> str:
    return f"{num(lo, dec)}{EN}{num(hi, dec)}"


def parse_range(s) -> tuple[float, float]:
    """'3.31-7.95' -> (3.31, 7.95)"""
    m = re.fullmatch(r"\s*(-?[\d.]+)\s*[-–]\s*(-?[\d.]+)\s*", str(s))
    if not m:
        raise ValueError(f"not a range: {s!r}")
    return float(m.group(1)), float(m.group(2))


def frame(rows: list[dict], columns: list[str]) -> pd.DataFrame:
    for i, r in enumerate(rows):
        miss = [c for c in columns if c not in r]
        if miss:
            raise KeyError(f"row {i} lacks {miss}")
    return pd.DataFrame({c: pd.Series([r[c] for r in rows], dtype=object) for c in columns})


def finalize(df: pd.DataFrame) -> tuple[pd.DataFrame, pd.DataFrame]:
    out = df.copy()
    st = pd.DataFrame("", index=df.index, columns=df.columns, dtype=object)
    for j in range(df.shape[1]):
        for i in range(df.shape[0]):
            v = df.iat[i, j]
            if isinstance(v, tablelib.Mark) and isinstance(v.value, (_State, WithState)):
                inner = v.value
                out.iat[i, j] = tablelib.Mark(None if isinstance(inner, _State) else inner.value, *v.keys)
                st.iat[i, j] = inner.key if isinstance(inner, _State) else inner.state.key
                continue
            if isinstance(v, _State):
                out.iat[i, j] = None
                st.iat[i, j] = v.key
            elif isinstance(v, WithState):
                out.iat[i, j] = v.value
                st.iat[i, j] = v.state.key
            elif isinstance(v, str):
                out.iat[i, j] = translate(v)
            elif missing(v):
                raise tablelib.TableError(f"row {i}, column {df.columns[j]!r}: missing value without a state")
    return out, st


def write(table_id: str, df: pd.DataFrame, **kw) -> dict:
    """tablelib.write_table with state markers resolved; a column 'part' becomes spanner rows (A-102) unless
    group_column is given"""
    d, s = finalize(df)
    if "part" in d.columns and "group_column" not in kw:
        kw["group_column"] = "part"
    return tablelib.write_table(table_id, d, cell_states=s, **kw)


def numeric_formats(df: pd.DataFrame) -> dict:
    """fx_format for every column that holds an Fx value"""
    return {c: fx_format for c in df.columns if any(isinstance(v, Fx) for v in df[c])}


# --------------------------------------------------------------------------------------------- display names
def species_name(tag: str) -> str:
    """full binomial; the table's species column is italic"""
    return sem.species_entry(tag).full


def species_order(tag: str) -> int:
    return sem.species_entry(tag).order


SUBROW_ORDER = ["tsol_wbps", "tsol_gb", "tsol_mex", "tsol_hua", "tsol_pun"]


def subrow_label(tag: str) -> str:
    """sub-row of a gene set or genome: T. solium sub-rows of consistency_rules 1/2; otherwise generic words"""
    if tag in sem.TSOL_SUBROWS:
        return sem.TSOL_SUBROWS[tag]
    if tag == "hdim_wbps":
        return "WormBase ParaSite gene set"
    if tag == "hdim":
        return "GenBank gene set"
    return "gene set"


def row_key(tag: str) -> tuple:
    sp = sem.species_entry(tag)
    sub = SUBROW_ORDER.index(tag) if tag in SUBROW_ORDER else (0 if tag in (sp.key, sp.tag) else 1)
    return (sp.order, sub, tag)


def group_label(tag: str) -> str:
    return sem.GROUP[sem.species_entry(tag).group].label


def assembly_label(tag: str) -> str:
    return sem.ASSEMBLY[tag].label


LIBRARIES = list(sem.LIBRARY_ORDER)                 # nine libraries in the fixed order
FIVE = list(sem.FIVE_INTERPRETABLE)                 # five interpretable libraries
THREE = list(sem.THREE_ILLUMINA)                    # three Illumina libraries
GENOMIC = [a for a in LIBRARIES if sem.LIBRARY[a].kind == "genomic"]


def library_label(acc: str, with_run: bool = False) -> str:
    lib = sem.LIBRARY[acc]
    return f"{lib.label} ({acc})" if with_run else lib.label


def genotype_label(acc: str) -> str:
    return sem.LIBRARY[acc].genotype_label


def type_label(v) -> str:
    return sem.family_of(v).label


def type_order(v) -> int:
    return sem.family_of(v).order


def named_type_cell(named_type_call, nearest) -> str:
    """rule-based named type; 'divergent, nearest type X' for unnamed OAF with a nearest type"""
    s = "" if missing(named_type_call) else str(named_type_call)
    if s and s not in ("divergent_unnamed", "unnamed", "none", "NA"):
        return type_label(s)
    if not missing(nearest) and str(nearest) not in ("", "none", "NA"):
        return sem.nearest(str(nearest)).label
    return sem.FAMILY["oaf"].label


COUNT_CLASS = {"OAF_only": "OAF-only", "OAF_oncA_mixed": "mixed (OAF and oncA-like units)",
               "oncA_like_only": "oncA-like only",
               "family_associated_noFnIII": "family-associated, no FnIII unit (not counted)",
               "not_member": "not in either group"}
COUNT_CLASS_ORDER = ["OAF_only", "OAF_oncA_mixed", "oncA_like_only", "family_associated_noFnIII", "not_member"]

MODEL_EVIDENCE = {k: v.label for k, v in sem.MODEL_EVIDENCE.items()}
# round-2 evidence classes (six) -> display words (the scale of consistency_rules has five; the sixth is the
# fragment class of the gene-model team, printed in its own words)
R2_EVIDENCE = {"RNA_supported_complete": "RNA-supported",
               "RNA_supported_partial": "RNA-supported in part",
               "contradicted": "contradicted by RNA",
               "homology_only": "homology only",
               "single_exon_not_assessable": "single exon, not assessable",
               "fragment_of_gene_split_across_contigs": "fragment of a gene split across contigs"}
FRAGMENT_FLAG = {"proven_by_transcript": "fragment of the same gene (shown by a transcript)",
                 "probable": "probable fragment of the same gene",
                 "possible_contig_edge_only": "possible fragment (contig edge only)",
                 "none": "none"}
EGG_EVIDENCE = {k: v.label for k, v in sem.EGG_EVIDENCE.items()}
EGG_EVIDENCE[sem.EGG_NOT_MEASURED.key] = sem.EGG_NOT_MEASURED.label


# --------------------------------------------------------------------------------------------- retired labels
_RETIRED = [
    (re.compile(r"pathogen_TSM_"), ""),
    (re.compile(r"TSO45-4B \((?:edge|contig edge)\)"), "TSO45-4-type two-FnIII product (contig-edge model)"),
    (re.compile(r"\bTSO45-like\b"), "TSO45-type"),
    (re.compile(r"\(probable pseudogene\)"), "(model fails the integrity check)"),
    (re.compile(r"\bprobable[_ ]pseudogene(?:_module10)?\b"), "integrity failure (module 10)"),
    (re.compile(r"\bisolates?\b"), "genotype"),
    (re.compile(r"\bHuancayo\b|\bPuno\b|\bpooled Peru\b"), "Peruvian material"),
    (re.compile(r"\bTsM \(Mexico\)|\bMexico TsM\b"), "Mexican reference genotype"),
    (re.compile(r"\bOAF18\b"), "18K type"), (re.compile(r"\bOAF16\b"), "16K type"),
    (re.compile(r"\bOAF45W\b"), "45W type"), (re.compile(r"\bOAF31\b"), "Tso31 type"),
    (re.compile(r"\bOAF95\b"), "EG95 type"), (re.compile(r"\bOAFhtB\b"), "oncB type"),
    (re.compile(r"\bOAFhtA\b"), "oncA-like FnIII group"),
    (re.compile(r"\b18-kDa type\b"), "18K type"),
    (re.compile(r"\btandem_unit\b"), "unit"),
    (re.compile(r"\bMexico (reference )?(genotype|pool)\b"), r"Mexican \1\2"),
    (re.compile(r"\bPeru ?(genotype|1|2)\b"), lambda m: "Peruvian genotype" + (
        "" if m.group(1) == "genotype" else f" {m.group(1)}")),
    (re.compile(r"\b2024 draft manuscript\b"), "2024 approach (unpublished manuscript)"),
    (re.compile(r"\b2024 draft\b"), "2024 approach"),
    (re.compile(r"\bwrong_exon_boundaries\b"), "different exon boundaries"),
    (re.compile(r"(?<![\w.])(\d+(?:\.\d+)?)x\b"), r"\1 times single-copy depth"),
    # build vocabulary that sits inside module data (CONTRIBUTING 7.4)
    (re.compile(r"\bfrozen rule\b"), "rule used in this study"), (re.compile(r"\bthe frozen\b"), "the"),
    (re.compile(r"\bfrozen\b"), "fixed"), (re.compile(r"\bround-[0-9] comparator\b"), "comparator"),
    (re.compile(r"\bdirect test of\b"), "direct check of"), (re.compile(r"\bduplication test\b"), "duplication check"),
    (re.compile(r"\bcyst noncultured china\b"), "cysticercus, not cultured, second study"),
    (re.compile(r"\bcyst noncultured\b"), "cysticercus, not cultured"),
    (re.compile(r"(?<![\w.,/])(\d[\d,]*) of (\d[\d,]*)(?![\w.,])"), r"\1/\2"),
]
# genus initials other than Taenia / Echinococcus are written out (consistency_rules section 1)
for _sp in sem.SPECIES.values():
    _g, _e = _sp.full.split(" ", 1)
    if _g not in ("Taenia", "Echinococcus"):
        _RETIRED.append((re.compile(rf"\b{_g[0]}\. ?{re.escape(_e)}\b"), _sp.full))


def translate(s) -> str:
    out = str(s)
    for pat, rep in _RETIRED:
        out = pat.sub(rep, out)
    return out


def contig(s) -> str:
    return str(s).replace("pathogen_TSM_", "")


# --------------------------------------------------------------------------------------------- inputs
def optional(name: str, **kw):
    """figio.load of an input that is expected but not essential; None while it is PENDING"""
    try:
        return figio.load(name, **kw)
    except figio.PendingInput:
        return None


def freeze_counts() -> dict:
    """per-tag gene counts of the current membership freeze (config/frozen/VERSION through the registry)"""
    import json
    v = json.loads(figio.path("freeze_version").read_text(encoding="utf-8"))
    return v["gene_counts_by_tag"], v["locus_counts_by_tag"], v["freeze_id"]


def check(cond: bool, reason: str) -> None:
    """a consistency check between sources: never silent; a failure sends the table to draft"""
    if not cond:
        print(f"CHECK FAILED: {reason}", file=sys.stderr)
        figio.mark_draft(f"consistency check failed: {reason}")
