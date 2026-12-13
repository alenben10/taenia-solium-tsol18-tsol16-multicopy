"""Key numbers for text inside figures (STYLE_GUIDE 8.3; CONTRIBUTING section 3).

The tables are listed in workflow/18_figures/numbers_tables.tsv (columns path, name_col, value_col, status_col; paths
relative to REPO; an empty status_col means every row is usable). A key

* that is absent from every table                -> KeyError (figio reports the figure as PENDING),
* whose status is not "ok"                       -> KeyError,
* that occurs in two tables with different values -> KeyError (the tables disagree; nothing is printed).

Every key used in this process is recorded with its raw value; `figstyle.save` writes them into <id>.lint.json, and
`python -m figstyle.validate` reports a figure whose recorded value no longer equals the table ("STALE NUMBER").
"""
from __future__ import annotations

import csv
import hashlib
import math
import re
from pathlib import Path

from . import _state

CONFIG = _state.FIGDIR / "numbers_tables.tsv"


class NumberError(KeyError):
    """a key number that may not be printed (absent, status not ok, or conflicting tables)"""


_CACHE: dict | None = None
_USED: dict = {}
_FORMATTED: list[tuple[str, str]] = []      # (key, string handed out)


def tables_config() -> list[dict]:
    if not CONFIG.exists():
        raise FileNotFoundError(f"{CONFIG} lists the key-number tables; it is missing")
    with open(CONFIG, newline="") as fh:
        rows = [r for r in csv.DictReader((ln for ln in fh if not ln.startswith("#")), delimiter="\t")]
    for r in rows:
        for c in ("path", "name_col", "value_col", "status_col"):
            r[c] = (r.get(c) or "").strip()
    return rows


def _sha(p: Path) -> str:
    return hashlib.sha256(p.read_bytes()).hexdigest()


def load(*, force: bool = False) -> dict:
    """{'values': {key: [(table, value, status)]}, 'tables': {path: sha256}}"""
    global _CACHE
    if _CACHE is not None and not force:
        return _CACHE
    values: dict[str, list[tuple[str, str, str]]] = {}
    tables = {}
    for cfg in tables_config():
        p = _state.REPO / cfg["path"]
        if not p.exists():
            tables[cfg["path"]] = None
            continue
        tables[cfg["path"]] = _sha(p)
        with open(p, newline="") as fh:
            rd = csv.DictReader(fh, delimiter="\t")
            for r in rd:
                k = (r.get(cfg["name_col"]) or "").strip()
                if not k or k == cfg["name_col"]:
                    continue
                v = (r.get(cfg["value_col"]) or "").strip()
                st = (r.get(cfg["status_col"]) or "").strip() if cfg["status_col"] else "ok"
                values.setdefault(k, []).append((cfg["path"], v, st))
    _CACHE = {"values": values, "tables": tables}
    return _CACHE


def _ok(status: str, allow: tuple = ("ok",)) -> bool:
    """status in `allow`, also with '; <how it was derived>' (results/read_based/r2_key_numbers.tsv)"""
    s = str(status).strip().split(";")[0].strip()
    return s in allow


_THIN = ("\u2009", "\u202f", "\u00a0")


def _norm(v) -> str:
    """a table value for comparison: no thousands comma or thin space, U+2212 and en dash as ASCII hyphen,
    'lo-hi' ranges with the hyphen, surrounding spaces stripped"""
    s = str(v).strip()
    for c in _THIN:
        s = s.replace(c, "")
    s = re.sub(r"(?<=\d),(?=\d{3}\b)", "", s)
    return s.replace("\u2212", "-").replace("\u2013", "-").replace(" - ", "-")


def _same(a, b) -> bool:
    """equal after normalisation (5,363 == 5363; 1–4 == 1-4); numbers compared as numbers"""
    a, b = _norm(a), _norm(b)
    if a == b:
        return True
    try:
        return math.isclose(float(a), float(b), rel_tol=0, abs_tol=0)
    except ValueError:
        return False


def lookup(key: str, *, record: bool = True, fresh: bool = False, allow: tuple = ("ok",)) -> str:
    """raw value (string) of a key after the three checks; records the key unless record=False. `allow`: the
    statuses that may be printed (value()/num(): 'ok'; rng(): 'ok', 'range'; text(): 'ok', 'text', 'set')"""
    data = load(force=fresh)
    hits = data["values"].get(key)
    if not hits:
        raise NumberError(f"key number {key!r} is in none of the tables of {CONFIG.name}")
    bad = [h for h in hits if not _ok(h[2], allow)]
    if bad:
        raise NumberError(f"key number {key!r} has status {bad[0][2]!r} in {bad[0][0]} (only 'ok' may be printed)")
    vals = {h[1] for h in hits}
    if len(hits) > 1 and not all(_same(hits[0][1], h[1]) for h in hits[1:]):
        raise NumberError(f"key number {key!r} differs between tables: "
                          + "; ".join(f"{h[0]}={h[1]}" for h in hits))
    v = hits[0][1]
    if record:
        _USED[key] = _typed(v)
    return v


def _typed(v: str):
    """the table cell as a number when it is one (int when integral), else the string"""
    try:
        x = float(v.replace(",", ""))
    except (ValueError, AttributeError):
        return v
    if math.isfinite(x) and x == int(x) and re.fullmatch(r"[-+]?[\d,]+(?:\.0*)?", v.strip()):
        return int(x)
    return x


def value(key: str):
    """raw value of a key: int / float when numeric, else the string. NumberError (a KeyError) when the key is absent,
    has status != 'ok', or differs between two tables. The key and value are recorded for <id>.lint.json."""
    return _typed(lookup(key))


def num(key: str, *, decimals: int = 0) -> str:
    """formatted value (text.num: thousands comma, U+2212 minus)"""
    from .text import num as _fmt
    v = lookup(key)
    try:
        x = float(str(v).replace(",", ""))
    except ValueError:
        raise NumberError(f"key number {key!r} is not numeric ({v!r}); use value()") from None
    s = _fmt(x, decimals)
    _FORMATTED.append((key, s))
    return s


_RANGE = re.compile(r"^\s*([−-]?[\d.,\u2009\u202f]+)\s*(?:-|–|−|to)\s*([−-]?[\d.,\u2009\u202f]+)\s*(.*)$")


def rng(key: str, *, decimals: int | None = None, unit: str = "") -> str:
    """a range-valued key ('0.497-0.503', '1-4', status 'range' or 'ok') as text: en dash, thousands comma, U+2212
    minus ('0.497–0.503'); `decimals` None keeps the decimals of the table. Recorded for <id>.lint.json like num();
    the lint's typed-number oracle accepts both ends."""
    from .text import num as _fmt
    v = lookup(key, allow=("ok", "range"))
    m = _RANGE.match(v)
    if not m:
        raise NumberError(f"key number {key!r} is not a range ({v!r}); use value() or text()")
    lo, hi, rest = m.group(1), m.group(2), (m.group(3) or "").strip()

    def f(x):
        x = _norm(x)
        d = decimals if decimals is not None else (len(x.split(".")[1]) if "." in x else 0)
        return _fmt(float(x), d)
    s = f"{f(lo)}\u2013{f(hi)}"
    if unit or rest:
        s += f" {unit or rest}"
    _FORMATTED.append((key, s))
    return s


def text(key: str) -> str:
    """a text- or set-valued key (status 'text', 'set' or 'ok') verbatim, recorded for <id>.lint.json; the wording
    check of the figure, legend or table still applies to it"""
    v = lookup(key, allow=("ok", "text", "set"))
    _FORMATTED.append((key, v))
    return v


def used() -> dict:
    """{key: raw value (int / float / str)} of every key used in this process (written to <id>.lint.json 'numbers')"""
    return dict(_USED)


def used_keys() -> list[str]:
    return sorted(_USED)


def formatted() -> list[tuple[str, str]]:
    return list(_FORMATTED)


def reset() -> None:
    """forget the keys used so far (tests; one figure per process otherwise)"""
    global _CACHE
    _USED.clear()
    _FORMATTED.clear()
    _CACHE = None


def stale(recorded: dict[str, str]) -> list[str]:
    """keys whose recorded value differs from the current tables, or that can no longer be printed"""
    out = []
    load(force=True)
    for k, v in recorded.items():
        try:
            cur = lookup(k, record=False)
        except KeyError as e:
            out.append(f"{k}: {e.args[0]}")
            continue
        if not _same(str(cur), str(v)):
            out.append(f"{k}: recorded {v}, table now {cur}")
    return out
