"""Shared text helpers of the build: key numbers ({num:key} placeholders) and the wording check.

Both prefer the figstyle implementation and fall back to a minimal built-in one only when figstyle cannot be
imported (or FIGIO_NO_FIGSTYLE=1, tests only). Which one ran is returned by numbers_backend() / wording_backend()
and stated in every output that uses it.

Key numbers: figstyle.numbers.num(key, *, decimals=0) -> str and figstyle.numbers.value(key). Fallback: the tables
listed in numbers_tables.tsv (columns path, name_col, value_col, status_col; paths relative to REPO), looked for in
workflow/18_figures/ and workflow/18_figures/figstyle/data/; without that file, results/integrated/key_numbers.tsv
(name, value, status). A key is usable only with status "ok".

Names (italics): names() returns the shared name registry. It prefers figstyle.names (the matplotlib-free registry of
species, class and gene names) and falls back to a thin adapter that reads the species list of
figures/plan/consistency_rules.md (section 1) and the nomenclature table
results/integrated/gene_models/nomenclature_synonyms.tsv. names_backend() says which one ran. italic_spans(text)
returns the character spans a table, legend or figure prints in italics (species and genera everywhere; gene,
locus and transcript names everywhere; protein names only where the caller says the text names a gene).

Cross-references: {ref:key} / {ref:key.C} placeholders are resolved from figures/FIGURE_SET_FINAL.tsv (columns key,
new_id, ...) by resolve_refs(); figures, legends and tables never type "Fig 4" or "Table S13".

Process words: process_word_findings(text) lists build vocabulary that must never reach a reader ("round-2",
"freeze", "frozen", "module 12", "registry", "read team", "plotted-data table", "test", "draft", "pending" ...).
"""
from __future__ import annotations

import os
import re
import sys
from pathlib import Path

import pandas as pd

_HERE = str(Path(__file__).resolve().parent)
if _HERE not in sys.path:
    sys.path.insert(0, _HERE)
import figio  # noqa: E402

PLACEHOLDER = re.compile(r"\{num:([^{}:\s]+)(?::(\d+|rng|text))?\}")
MINUS = "−"
_STATE: dict = {}


def _no_figstyle() -> bool:
    return os.environ.get("FIGIO_NO_FIGSTYLE", "").strip() in ("1", "true", "yes")


# ------------------------------------------------------------------------------------------------ key numbers
def _figstyle_numbers():
    if "fsn" not in _STATE:
        if _no_figstyle():
            _STATE["fsn"], _STATE["fsn_why"] = None, "FIGIO_NO_FIGSTYLE=1"
        else:
            try:
                import figstyle.numbers as fsn  # noqa: PLC0415
                if not (hasattr(fsn, "num") and hasattr(fsn, "value")):
                    raise ImportError("figstyle.numbers lacks num() or value()")
                _STATE["fsn"], _STATE["fsn_why"] = fsn, ""
            except Exception as e:  # noqa: BLE001  (figstyle is being written concurrently)
                _STATE["fsn"], _STATE["fsn_why"] = None, f"{type(e).__name__}: {e}"
    return _STATE["fsn"]


def numbers_backend() -> str:
    if _figstyle_numbers() is not None:
        return "figstyle.numbers"
    return f"built-in fallback reader of the key-number tables (figstyle.numbers not used: {_STATE['fsn_why']})"


def numbers_tables_config() -> list[dict]:
    for p in (figio.figdir() / "numbers_tables.tsv", figio.figdir() / "figstyle" / "data" / "numbers_tables.tsv",
              figio.HERE / "numbers_tables.tsv", figio.HERE / "figstyle" / "data" / "numbers_tables.tsv"):
        if p.exists():
            df = pd.read_csv(p, sep="\t", dtype=str, keep_default_na=False, comment="#")
            miss = [c for c in ("path", "name_col", "value_col", "status_col") if c not in df.columns]
            if miss:
                raise figio.RegistryError(f"{figio.rel(p)} lacks columns {miss}")
            return [dict(r) for r in df.to_dict("records")]
    return [dict(path="results/integrated/key_numbers.tsv", name_col="name", value_col="value", status_col="status")]


def key_numbers() -> dict:
    """{key: dict(value, status, source)} from the current key-number tables (first table wins on duplicates)"""
    out: dict = {}
    for t in numbers_tables_config():
        p = figio.REPO / t["path"]
        if not p.exists():
            continue
        df = pd.read_csv(p, sep="\t", dtype=str, keep_default_na=False)
        for c in (t["name_col"], t["value_col"]):
            if c not in df.columns:
                raise figio.RegistryError(f"{t['path']} lacks column {c}")
        sc = t.get("status_col") or ""
        for rec in df.to_dict("records"):
            k = str(rec[t["name_col"]]).strip()
            if k and k not in out:
                out[k] = dict(value=str(rec[t["value_col"]]),
                              status=str(rec[sc]).strip() if sc and sc in rec else "ok", source=t["path"])
    return out


def format_number(v, decimals: int = 0) -> str:
    """thousands comma, U+2212 minus; a non-numeric value is returned unchanged"""
    try:
        x = float(str(v).replace(",", ""))
    except ValueError:
        return str(v)
    s = f"{x:,.{decimals}f}"
    return s.replace("-", MINUS)


def value(key: str):
    """raw value of a key number; figio.PendingInput if absent or not ok"""
    fsn = _figstyle_numbers()
    if fsn is not None:
        try:
            return fsn.value(key)
        except KeyError as e:
            raise figio.PendingInput(f"num:{key}", f"key number absent or not ok ({e})") from e
    kn = key_numbers()
    if key not in kn:
        raise figio.PendingInput(f"num:{key}", "key number not in the key-number tables")
    if kn[key]["status"] != "ok":
        raise figio.PendingInput(f"num:{key}", f"key number has status {kn[key]['status']!r} in {kn[key]['source']}")
    return kn[key]["value"]


def num(key: str, *, decimals: int = 0) -> str:
    """formatted key number; figio.PendingInput if absent or not ok"""
    fsn = _figstyle_numbers()
    if fsn is not None:
        try:
            return fsn.num(key, decimals=decimals)
        except KeyError as e:
            raise figio.PendingInput(f"num:{key}", f"key number absent or not ok ({e})") from e
    v = value(key)
    try:
        float(str(v).replace(",", ""))
    except ValueError:
        raise figio.PendingInput(f"num:{key}", f"key number is not numeric ({v!r})") from None
    return format_number(v, decimals)


def rng(key: str) -> str:
    """a range-valued key ('0.497-0.503') as '0.497–0.503' (figstyle.numbers.rng; fallback: the raw value with an
    en dash)"""
    fsn = _figstyle_numbers()
    if fsn is not None and hasattr(fsn, "rng"):
        try:
            return fsn.rng(key)
        except KeyError as e:
            raise figio.PendingInput(f"num:{key}", f"key number absent, not ok or not a range ({e})") from e
    return typography(str(value(key)))


def text(key: str) -> str:
    """a text- or set-valued key verbatim (figstyle.numbers.text; fallback: the raw value)"""
    fsn = _figstyle_numbers()
    if fsn is not None and hasattr(fsn, "text"):
        try:
            return fsn.text(key)
        except KeyError as e:
            raise figio.PendingInput(f"num:{key}", f"key number absent or not ok ({e})") from e
    return str(value(key))


text_key = text


def substitute(text: str) -> tuple[str, dict, list[str]]:
    """resolve {num:key} / {num:key:decimals}; returns (text, {key: raw value}, unresolved-key messages).
    An unresolved placeholder stays visible as [[UNRESOLVED num:key]]."""
    used: dict = {}
    errors: list[str] = []

    def rep(m):
        key, opt = m.group(1), m.group(2)
        try:
            if opt in ("rng", "text"):
                s = rng(key) if opt == "rng" else text_key(key)
            else:
                try:
                    s = num(key, decimals=int(opt or 0))
                except figio.PendingInput as e:   # a range- or text-valued key cited as {num:key}
                    if "not numeric" not in str(e.reason):
                        raise
                    try:
                        s = rng(key)
                    except figio.PendingInput:
                        s = text_key(key)
            used[key] = value(key) if opt not in ("rng", "text") else s
            return s
        except figio.PendingInput as e:
            errors.append(f"num:{key}: {e.reason}")
            return f"[[UNRESOLVED num:{key}]]"
    return PLACEHOLDER.sub(rep, text or ""), used, errors


# ------------------------------------------------------------------------------------------------ wording
# Minimal fallback list (CONTRIBUTING.md 4.5, STYLE_GUIDE.md 8.3, consistency_rules.md 6); figstyle.wording is binding.
_FALLBACK_RULES = [
    (r"\babsen(t|ce)\b", "'absent'/'absence': write 'not detected'"),
    (r"\badhesome\b", "'adhesome' is not used"),
    (r"(?<![\w-])[pqz]\s*[=<>≤]", "p/q/z values are not reported"),
    (r"\bsignifican(t|tly|ce)\b", "'significant' is not used"),
    (r"\btandem arrays?\b", "'tandem array': write 'unit joined head to tail'"),
    (r"\bfixed differences?\b", "'fixed difference': write 'homozygous differences between the two sequenced genotypes'"),
    (r"\bisolates?\b", "'isolate': write 'genotype'"),
    (r"\bpopulations?\b", "'population' is not used"),
    (r"\brestricted\b", "'restricted' is not used"),
    (r"\bspecific to\b", "'specific to' is not used"),
    (r"\bpre-specified\b", "'pre-specified': write 'one comparison defined in response to review'"),
]


def _figstyle_wording():
    if "fsw" not in _STATE:
        if _no_figstyle():
            _STATE["fsw"], _STATE["fsw_why"] = None, "FIGIO_NO_FIGSTYLE=1"
        else:
            try:
                from figstyle.wording import check_text  # noqa: PLC0415
                _STATE["fsw"], _STATE["fsw_why"] = check_text, ""
            except Exception as e:  # noqa: BLE001
                _STATE["fsw"], _STATE["fsw_why"] = None, f"{type(e).__name__}: {e}"
    return _STATE["fsw"]


def wording_backend() -> str:
    if _figstyle_wording() is not None:
        return "figstyle.wording.check_text"
    return (f"built-in minimal fallback list ({len(_FALLBACK_RULES)} rules; figstyle.wording not used: "
            f"{_STATE['fsw_why']})")


def check_text(text: str, *, context: str = "figure", species: str | None = None, main_figure: bool = True) -> list[str]:
    fn = _figstyle_wording()
    if fn is not None:
        return list(fn(text, context=context, species=species, main_figure=main_figure))
    out = []
    for pat, msg in _FALLBACK_RULES:
        m = re.search(pat, text or "", flags=re.IGNORECASE)
        if m:
            out.append(f"{msg} (found {m.group(0)!r})")
    return out


# ------------------------------------------------------------------------------------------------ typography
_ISO_DATE = re.compile(r"\b\d{4}-\d{2}-\d{2}\b")
_NUM_RANGE = re.compile(r"(?<![\w.,\-/])(\d[\d,]*(?:\.\d+)?)-(\d[\d,]*(?:\.\d+)?)(?![\w\-])")
_COORD = re.compile(r"(?<=:)(\d{4,})[-–](\d{4,})\b|(?<=:)(\d{1,3})[-–](\d{4,})\b|(?<=:)(\d{4,})[-–](\d{1,3})\b")
_TIMES = re.compile(r"(?<=\d)\s+x\s+(?=\d)")


def _sep(n: str) -> str:
    return f"{int(n):,}"


def typography(s: str) -> str:
    """house typography for any printed text (tables, legends): hyphen between two numbers -> en dash (ISO dates
    stay), genomic coordinates 'contig:1843-2986' -> 'contig:1,843–2,986', '2 x 150' -> '2 × 150', '+/-' -> '±',
    a space before '%' after a digit removed (the paper writes per cent unspaced)"""
    if not s:
        return s
    dates = {}

    def keep(m):
        k = f"\x00{len(dates)}\x00"
        dates[k] = m.group(0)
        return k
    out = _ISO_DATE.sub(keep, s)

    def coord(m):
        a = m.group(1) or m.group(3) or m.group(5)
        b = m.group(2) or m.group(4) or m.group(6)
        return f"{_sep(a)}–{_sep(b)}"
    out = _COORD.sub(coord, out)
    out = _NUM_RANGE.sub(lambda m: f"{m.group(1)}–{m.group(2)}", out)
    out = _TIMES.sub(" × ", out)
    out = out.replace("+/-", "±").replace("+-", "±")
    out = re.sub(r"(\d)[    ]+%", r"\1%", out)
    for k, v in dates.items():
        out = out.replace(k, v)
    return out


def frac(k, n) -> str:
    """'k/n' without spaces (A-012)"""
    return f"{format_number(k)}/{format_number(n)}"


def mb(bp, decimals: int = 1) -> str:
    """bases as 'x.y Mb' (A-105: 'N50 25.8 Mb', never '25,815.3 kb')"""
    return f"{format_number(float(bp) / 1e6, decimals)} Mb"


def kb_or_mb(bp, decimals: int = 1) -> str:
    """'x.y kb' below 1 Mb, 'x.y Mb' from 1 Mb"""
    b = float(bp)
    return mb(b, decimals) if b >= 1e6 else f"{format_number(b / 1e3, decimals)} kb"


def pct(x, decimals: int = 1) -> str:
    """per cent, unspaced"""
    return f"{format_number(x, decimals)}%"


def interval(v, lo, hi, decimals: int = 2) -> str:
    """'4.53 (3.82–4.87)'"""
    return f"{format_number(v, decimals)} ({format_number(lo, decimals)}–{format_number(hi, decimals)})"


def value_range(lo, hi, decimals: int = 0, unit: str = "") -> str:
    """'190–236 Mb'"""
    u = f" {unit}" if unit and unit != "%" else unit
    return f"{format_number(lo, decimals)}–{format_number(hi, decimals)}{u}"


# ------------------------------------------------------------------------------------------------ process words
# build vocabulary that never reaches a reader (CONTRIBUTING 7.4; art editor A-009, A-103, A-107)
PROCESS_WORDS = [
    (r"\bround[- ]?[0-3]\b", "process word 'round-N'"),
    (r"\bmembership freeze\b|\bfreeze[- ]?[0-9]\b|\bfreeze\b", "process word 'freeze'"),
    (r"\bfrozen\b", "process word 'frozen'"),
    (r"\bmodule[- ]?\d+\b|\bmodule-\d+\b", "process word 'module N'"),
    (r"\bregistry\b|\bregistered\b", "process word 'registry'"),
    (r"\b(?:read|gene-model|expression|integration|figure|planning) team\b|\bthe lead\b", "process word 'team'"),
    (r"\blocus L\d{3}\b", "internal locus label 'locus Lnnn' as a process label (write the gene name; the locus "
                          "identifier in parentheses)"),
    (r"\bplotted[- ]data\b", "process word 'plotted-data table'"),
    (r"(?<!ratio )(?<!difference )(?<!Mann-Whitney )\btest(?:s|ed|ing)?\b", "process word 'test'"),
    (r"\bdrafts?\b", "process word 'draft'"),
    (r"\bpending\b", "process word 'pending'"),
    (r"\bTODO\b|\bFIXME\b|\bTBD\b", "placeholder"),
    (r"UNRESOLVED|\[ref:", "unresolved placeholder"),
    (r"\bWP\d|\b[SR][1-3]-\d\d\b", "work-package or triage identifier"),
    (r"\bnot checked against a k-mer spectrum\b", "superseded statement (ruling 13)"),
    (r"(?<![\w.])(?!contig_|scaffold_|contig\d)[a-z][a-z0-9]*_[a-z0-9_]+\b", "snake_case identifier"),
]
_CASE_SENSITIVE = {"snake_case identifier", "placeholder", "unresolved placeholder", "work-package or triage identifier"}
_PROCESS_RX = [(re.compile(p, 0 if m in _CASE_SENSITIVE else re.IGNORECASE), m) for p, m in PROCESS_WORDS]
TYPED_REF = re.compile(r"\b(?:Fig(?:ure)?s?\.?|Tables?)\s+S?\d+[A-Z]?\b")
STATE_PHRASES = re.compile(r"\bnot applicable\b|\bnot assessed\b", re.IGNORECASE)


def process_word_findings(text: str, *, allow: tuple = ()) -> list[str]:
    """build vocabulary found in a printed text (empty list = clean); `allow` lists exact substrings exempted
    (e.g. a published title quoted from a record)"""
    t = text or ""
    for a in allow:
        t = t.replace(a, " ")
    out = []
    for rx, msg in _PROCESS_RX:
        m = rx.search(t)
        if m:
            out.append(f"{msg} (found {m.group(0)!r})")
    return out


def typed_ref_findings(text: str) -> list[str]:
    """a typed figure or table number in authored text (titles, notes, headers): write {ref:key} instead"""
    m = TYPED_REF.search(text or "")
    return [f"typed cross-reference {m.group(0)!r}: write {{ref:<key>}} (CONTRIBUTING 7.3)"] if m else []


# ------------------------------------------------------------------------------------------------ cross-references
REF = re.compile(r"\{ref:([A-Za-z0-9_\-]+)(?:\.([A-Za-z0-9,\-–]+))?\}")


def figure_set_path() -> Path:
    return figio.REPO / "figures" / "FIGURE_SET_FINAL.tsv"


def display_id(new_id: str) -> str:
    """'Fig4' / 'Figure 4' / 'Fig 4' -> 'Fig 4'; 'FigS10' -> 'Fig S10'; 'TableS13' -> 'Table S13'"""
    s = str(new_id).strip()
    m = re.fullmatch(r"(Fig(?:ure)?|Table)\s*(S?)\s*(\d+)", s, flags=re.IGNORECASE)
    if not m:
        return s
    kind = "Fig" if m.group(1).lower().startswith("fig") else "Table"
    return f"{kind} {m.group(2).upper()}{m.group(3)}"


def ref_map(path: Path | None = None) -> dict | None:
    """{key: display id} from FIGURE_SET_FINAL.tsv (columns key, new_id); None if the file does not exist"""
    p = Path(path) if path is not None else figure_set_path()
    if not p.exists():
        return None
    mt = p.stat().st_mtime
    ck = ("refmap", str(p))
    if ck in _STATE and _STATE[ck][0] == mt:
        return _STATE[ck][1]
    df = pd.read_csv(p, sep="\t", dtype=str, keep_default_na=False, comment="#")
    miss = [c for c in ("key", "new_id") if c not in df.columns]
    if miss:
        raise figio.RegistryError(f"{figio.rel(p)} lacks columns {miss} (found {list(df.columns)})")
    out = {}
    for k, v in zip(df["key"], df["new_id"]):
        k, v = k.strip(), v.strip()
        if not k:
            continue
        if k in out and out[k] != display_id(v):
            raise figio.RegistryError(f"{figio.rel(p)}: key {k!r} has two ids ({out[k]!r}, {v!r})")
        if v:
            out[k] = display_id(v)
    _STATE[ck] = (mt, out)
    return out


def product_id(key: str, path: Path | None = None) -> str:
    """file / product id of a figure or table key from FIGURE_SET_FINAL.tsv: 'ts_variant_reads' -> 'TableS6'"""
    m = ref_map(path)
    if m is None:
        raise figio.RegistryError(f"{figio.rel(figure_set_path())} does not exist: product ids come from it")
    if key not in m:
        raise figio.RegistryError(f"key {key!r} is not in {figio.rel(figure_set_path())}")
    return m[key].replace(" ", "")


def _panel_text(base: str, panel: str | None) -> str:
    if not panel:
        return base
    ps = [x for x in re.split(r"[,]", panel) if x]
    if len(ps) == 1 and re.fullmatch(r"[A-Za-z]+[\-–][A-Za-z]+", ps[0]):
        a, b = re.split(r"[\-–]", ps[0])
        return f"{base}{a.upper()}–{b.upper()}"
    if len(ps) == 1:
        return f"{base}{ps[0].upper()}"
    return f"{base}{ps[0].upper()}" + "".join(f", {base.split()[-1]}{x.upper()}" for x in ps[1:-1]) + \
        f" and {base.split()[-1]}{ps[-1].upper()}"


def resolve_refs(text: str, *, path: Path | None = None) -> tuple[str, list[str], list[str], bool]:
    """resolve {ref:key} / {ref:key.C} / {ref:key.C,D} / {ref:key.C-E}.
    Returns (text, keys used, errors, map_present). Without the map file every placeholder stays visible as
    '[ref:key]' and map_present is False (the caller sends the product to draft); with the map an unknown key is an
    error (the caller fails the product)."""
    m = ref_map(path)
    used, errors = [], []

    def rep(mm):
        key, panel = mm.group(1), mm.group(2)
        used.append(key)
        if m is None:
            return f"[ref:{key}{'.' + panel if panel else ''}]"
        if key not in m:
            errors.append(f"ref:{key}: key not in {figio.rel(figure_set_path() if path is None else Path(path))}")
            return f"[ref:{key}]"
        return _panel_text(m[key], panel)
    out = REF.sub(rep, text or "")
    return out, used, errors, m is not None


# ------------------------------------------------------------------------------------------------ names (italics)
_EXTRA_TAXA = ("Cysticercus cellulosae",)   # larval-stage name used by older records (A-100)


class _NameAdapter:
    """thin adapter used until figstyle.names exists: species of consistency_rules section 1; gene, transcript and
    protein names of the nomenclature table (figstyle.names holds no gene names: those are read here in both cases)"""
    source = "built-in adapter (consistency_rules.md section 1 + nomenclature_synonyms.tsv)"

    def __init__(self, species=None):
        if species is None:
            species = []      # (full, short)
            rules = figio.REPO / "figures" / "plan" / "consistency_rules.md"
            if rules.exists():
                for ln in rules.read_text(encoding="utf-8").splitlines():
                    mm = re.match(r"\|\s*\d+\s*\|[^|]*\|\s*\*([A-Z][a-z]+ [a-z]+)\*\s*\|", ln)
                    if mm:
                        full = mm.group(1)
                        g, e = full.split(" ", 1)
                        species.append((full, f"{g[0]}. {e}" if g in ("Taenia", "Echinococcus") else None))
        self.species = list(species)
        for t in _EXTRA_TAXA:
            if t not in {f for f, _ in self.species}:
                self.species.append((t, None))
        self.genera = sorted({f.split(" ")[0] for f, _ in self.species})
        self.genes, self.proteins = set(), set()
        nom = figio.REPO / "results" / "integrated" / "gene_models" / "nomenclature_synonyms.tsv"
        if nom.exists():
            df = pd.read_csv(nom, sep="\t", dtype=str, keep_default_na=False)
            for name, cls in zip(df["name"], df.get("name_class", df.get("name_type", ""))):
                c = str(cls).lower()
                for tok in _expand_names(name):
                    if not re.search(r"[A-Za-z]", tok):
                        continue
                    if c in ("gene", "transcript"):
                        self.genes.add(tok)
                    elif c in ("protein", "laboratory synonym"):
                        self.proteins.add(tok)
        self.genes -= {"TAF"}


def _expand_names(name: str) -> list[str]:
    """identifier tokens of one 'name' cell (same reading as figstyle.text: 'Tso22a-e' -> Tso22a..e,
    'TSO45-A1..A7' -> TSO45-A1..A7, 'A (B)' -> A, B, 'TSO45-1 gene' -> TSO45-1)"""
    out = []
    s = re.sub(r"\((?:[^()]*\s[^()]*)\)", " ", str(name))
    s = s.replace(" gene", " ").replace("(", " ").replace(")", " ")
    for part in re.split(r"\s*/\s*|,\s*|\s+and\s+|\s+", s):
        part = part.strip().rstrip(".,;")
        if not part:
            continue
        mm = re.match(r"^([A-Za-z]+\d+)([a-z])-([a-z])$", part)
        if mm:
            out += [mm.group(1) + chr(c) for c in range(ord(mm.group(2)), ord(mm.group(3)) + 1)]
            continue
        mm = re.match(r"^(.*-)([A-Z])(\d+)\.\.[A-Z]?(\d+)$", part)
        if mm:
            out += [f"{mm.group(1)}{mm.group(2)}{i}" for i in range(int(mm.group(3)), int(mm.group(4)) + 1)]
            continue
        mm = re.match(r"^([A-Za-z]+)(\d+)/(\d+)$", part)
        if mm:
            out += [mm.group(1) + mm.group(2), mm.group(1) + mm.group(3)]
            continue
        if re.search(r"\d", part) or part in ("oncA", "oncB"):
            out.append(part)
    return out


class _RegistryNames(_NameAdapter):
    """species from figstyle.names (SPECIES_FULL / species_short); gene and protein names from the nomenclature
    table, which figstyle.names does not hold"""

    def __init__(self, mod):
        full = getattr(mod, "SPECIES_FULL", None)
        short = getattr(mod, "species_short", None)
        if not full or not callable(short):
            raise ImportError("figstyle.names lacks SPECIES_FULL / species_short")
        sp = []
        for f in full.values():
            s_ = short(f)
            sp.append((f, s_ if s_ != f else None))
        super().__init__(species=sp)
        self.source = "figstyle.names (species) + nomenclature_synonyms.tsv (gene, transcript and protein names)"
        self.check = getattr(mod, "check", None)


def names():
    """the name registry used for italics: figstyle.names when importable without matplotlib, else the adapter"""
    if "names" not in _STATE:
        reg, why = None, ""
        if not _no_figstyle():
            try:
                import importlib  # noqa: PLC0415
                import importlib.util  # noqa: PLC0415
                spec = importlib.util.find_spec("figstyle.names")
                if spec is None:
                    raise ImportError("figstyle.names does not exist yet")
                mod = importlib.import_module("figstyle.names")
                reg = _RegistryNames(mod)
            except Exception as e:  # noqa: BLE001  (written concurrently by the style engineer)
                why = f"{type(e).__name__}: {e}"
        if reg is None:
            reg = _NameAdapter()
            reg.check = None
            reg.source += f" (figstyle.names not used: {why or 'FIGIO_NO_FIGSTYLE=1'})"
        _STATE["names"] = reg
        _STATE.pop("name_rx", None)
    return _STATE["names"]


def names_backend() -> str:
    return names().source


def _name_regex():
    if "name_rx" not in _STATE:
        reg = names()
        taxa = set()
        for full, short in reg.species:
            taxa.add(full)
            if short:
                taxa.add(short)
        taxa |= set(reg.genera)
        tx = sorted(taxa, key=len, reverse=True)
        taxa_rx = re.compile(r"(?<![\w-])(?:" + "|".join(re.escape(t).replace(r"\ ", r"\s") for t in tx) +
                             r")(?![\w-])")
        gn = sorted(reg.genes, key=len, reverse=True)
        pr = sorted(reg.proteins - reg.genes, key=len, reverse=True)
        gene_rx = re.compile(r"(?<![\w-])(?:" + "|".join(re.escape(g) for g in gn) + r")(?![\w-])") if gn else None
        prot_rx = re.compile(r"(?<![\w-])(?:" + "|".join(re.escape(g) for g in pr) + r")(?![\w-])") if pr else None
        _STATE["name_rx"] = (taxa_rx, gene_rx, prot_rx)
    return _STATE["name_rx"]


def italic_spans(text: str, *, gene_context: bool = False) -> list[tuple[int, int]]:
    """character spans of `text` printed in italics: species and genus names; gene / locus / transcript names;
    with gene_context=True (a cell that names a gene model or locus) also the protein spellings of genes
    (STYLE_GUIDE 3.3: *TSOL18*, *TSOL16A* as gene labels). Protein names in running text stay roman."""
    taxa_rx, gene_rx, prot_rx = _name_regex()
    spans = [m.span() for m in taxa_rx.finditer(text or "")]
    for rx in ([gene_rx] + ([prot_rx] if gene_context else [])):
        if rx is not None:
            spans += [m.span() for m in rx.finditer(text or "")]
    spans.sort()
    out = []
    for a, b in spans:
        if out and a <= out[-1][1]:
            out[-1] = (out[-1][0], max(out[-1][1], b))
        else:
            out.append((a, b))
    return out


def class_name_findings(text: str, *, context: str = "table") -> list[str]:
    """spellings of registered class names that are not the registry form (figstyle.names.check); [] with the
    adapter (no class-name registry)"""
    fn = getattr(names(), "check", None)
    return list(fn(text, context=context)) if fn else []


# ------------------------------------------------------------------------------------------------ study names
def _studies() -> dict:
    """{study code or paper string: display form} from figstyle/data/studies.tsv (matplotlib-free data of the
    name registry): ONE form for tables, figures and legends ('Sadlowski et al. 2021')"""
    if "studies" not in _STATE:
        p = figio.HERE / "figstyle" / "data" / "studies.tsv"
        out = {}
        if p.exists():
            df = pd.read_csv(p, sep="\t", dtype=str, keep_default_na=False, comment="#")
            for r in df.to_dict("records"):
                for k in (r["study_code"], r["citation"], r["display"]):
                    out[k] = r["display"]
        _STATE["studies"] = out
    return _STATE["studies"]


def study_name(code_or_paper: str) -> str:
    """the one display form of an RNA-seq study ('Sadlowski2021_egg' or 'Sadlowski H et al. 2021 PLoS ...' ->
    'Sadlowski et al. 2021'); KeyError for an unregistered study"""
    s = str(code_or_paper).strip()
    st = _studies()
    if s in st:
        return st[s]
    for k, v in st.items():
        if s.startswith(k):
            return v
    raise KeyError(f"study {s!r} is not in figstyle/data/studies.tsv")
