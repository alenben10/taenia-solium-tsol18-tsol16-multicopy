"""Assemble figures/legends.md from the fragments figures/legends/<key>.md and check every legend.

Order and display ids come from the map figures/FIGURE_SET_FINAL.tsv (rows of kind main, extra, supplementary, in the
order of the file: Fig 1 ... Fig 8, the graphical abstract, Fig S1 ... Fig S25). A fragment is named by the product's
key (never by its number): its first line is the caption title in bold, then one paragraph per lettered panel
("(A) ...", "(B, C) ...", "(D–F) ...") in the order of the letters on the figure, then optionally one paragraph of
abbreviations. A single-panel figure has no letters.

Placeholders: {num:key}, {num:key:decimals}, {num:key:rng}, {num:key:text} (key numbers, textlib.substitute);
{ref:key} and {ref:key.panel} (cross-references, textlib.resolve_refs). The output holds only the resolved legends
(no build notes); the check results go to stdout and figures/logs/legends_check.tsv.

Checks (ERROR = exit status 1):
- ERROR  missing fragment for a key of the map; a fragment whose key is not in the map
- ERROR  unresolved {num:} or {ref:} placeholder
- ERROR  wording (textlib.check_text, context "legend"), process words (textlib.process_word_findings), a typed
         "Fig N" / "Table SN" in the fragment (CONTRIBUTING 7.3)
- ERROR  more words than the limit of its kind (main 150, supplementary 120, graphical abstract 60; title and
         abbreviations included; never above 300); caption title over 15 words
- ERROR  panel letters named at the start of the legend's paragraphs differ from the letters drawn on the figure
         (read from the `panel` column of the figure's plotted-data table; a figure whose only letter is A is a
         single-panel figure and its legend names no letter), or are not in alphabetical order
- WARN   length below the usual minimum (main 60, supplementary 30, graphical abstract 20 words)
- WARN   a number in the legend that is neither produced by a {num:} key nor found in the figure's plotted data
         (each is listed; the legend editor checks them by hand)
- WARN   supplementary products first cited out of the order of their numbers (FIGURE_SET_FINAL.md section 4)

    python build_legends.py [--out figures/legends.md] [--quiet]
"""
from __future__ import annotations

import argparse
import re
import sys
from pathlib import Path

import pandas as pd

_HERE = str(Path(__file__).resolve().parent)
if _HERE not in sys.path:
    sys.path.insert(0, _HERE)
import figio  # noqa: E402
import textlib  # noqa: E402

FIGURE_KINDS = ("main", "extra", "supplementary")
MAX_WORDS = 300                 # absolute ceiling for any product
LIMITS = {"main": 300, "supplementary": 300, "extra": 300}   # per kind, ERROR above (owner decision, DECLUTTER.md)
TITLE_MAX = 15
TARGETS = {"main": (60, 150), "supplementary": (30, 120), "extra": (20, 60)}
LETTER_HEAD = re.compile(r"^\(([A-H](?:\s*(?:[,–\-]|and)\s*[A-H])*)\)\s")
NUMBER = re.compile(r"(?<![\w.])(?:\d{1,3}(?:,\d{3})+|\d+)(?:\.\d+)?(?![\w])")


# ------------------------------------------------------------------------------------------------ map
def figure_map() -> pd.DataFrame:
    """figure rows of the map; an empty frame without the map (every fragment is then reported as not in the map)"""
    p = textlib.figure_set_path()
    if not p.exists():
        return pd.DataFrame(columns=["key", "new_id", "kind"])
    df = pd.read_csv(p, sep="\t", dtype=str, keep_default_na=False, comment="#")
    return df[df["kind"].isin(FIGURE_KINDS)].reset_index(drop=True)


def product_dirs() -> list[Path]:
    f = figio.REPO / "figures"
    return [f / "final", f / "graphical_abstract", f / "draft"]


def plotted_data(new_id: str) -> Path | None:
    for d in product_dirs():
        p = d / f"{new_id}_data.tsv"
        if p.exists():
            return p
    return None


# ------------------------------------------------------------------------------------------------ letters
def _expand(spec: str) -> list[str]:
    out = []
    for part in re.split(r"\s*,\s*|\s+and\s+", spec.strip()):
        m = re.fullmatch(r"([A-H])\s*[–\-]\s*([A-H])", part)
        if m:
            out += [chr(c) for c in range(ord(m.group(1)), ord(m.group(2)) + 1)]
        elif re.fullmatch(r"[A-H]", part):
            out.append(part)
    return out


def drawn_letters(new_id: str) -> list[str] | None:
    """letters drawn on the figure, from the `panel` column of its plotted data ('A (statement)', 'B_genome_size',
    'A,B,C', 'C, columns', 'A–C' -> letters; 'SG001', 'per gene (...)', 'verdict (not drawn)', '-' -> none).
    [] for a single-panel figure (only 'A'), None without plotted data or panel column."""
    p = plotted_data(new_id)
    if p is None:
        return None
    df = pd.read_csv(p, sep="\t", dtype=str, keep_default_na=False, usecols=lambda c: c == "panel")
    if "panel" not in df.columns:
        return None
    letters = set()
    for cell in set(df["panel"]):
        for tok in re.split(r"\s*,\s*", cell):
            m = re.match(r"^([A-H])(?:\s*[–\-]\s*([A-H]))?(?=$|[\s_(])", tok.strip())
            if m:
                letters.update(_expand(m.group(0)))
    letters = sorted(letters)
    return [] if letters in ([], ["A"]) else letters


def legend_letters(body: str) -> list[str]:
    out = []
    for para in [x.strip() for x in body.split("\n") if x.strip()]:
        m = LETTER_HEAD.match(para)
        if m:
            out += _expand(m.group(1))
    return out


# ------------------------------------------------------------------------------------------------ numbers
def _norm(s: str) -> str:
    return s.replace(",", "").replace("−", "-")


def data_numbers(new_id: str) -> set[str]:
    """every number written in the figure's plotted data, as strings (also rounded forms of decimals)"""
    p = plotted_data(new_id)
    if p is None:
        return set()
    txt = p.read_text(encoding="utf-8")
    out = set()
    for m in re.finditer(r"-?\d+(?:\.\d+)?(?:e-?\d+)?", txt.replace(",", "")):
        s = m.group(0).lstrip("-")
        out.add(s)
        try:
            x = float(s)
        except ValueError:
            continue
        for d in range(0, 4):
            out.add(f"{x:.{d}f}")
        if abs(x) <= 1:                      # fractions printed as per cent
            for d in range(0, 3):
                out.add(f"{100 * x:.{d}f}")
    return out


def unverified_numbers(text_with_keys: str, new_id: str, known: set[str]) -> list[str]:
    """numbers of the resolved legend not traceable to the plotted data; numbers produced by {num:} keys and
    {ref:} ids are removed first (they are replaced by a marker before this function sees the text)"""
    out = []
    for m in NUMBER.finditer(text_with_keys):
        s = _norm(m.group(0))
        if s not in known:
            out.append(m.group(0))
    return list(dict.fromkeys(out))


# ------------------------------------------------------------------------------------------------ words
def words(text: str) -> int:
    t = re.sub(r"[*_`]", "", text)
    return len([w for w in re.split(r"\s+", t) if re.search(r"[\w\d]", w)])


def split_title(text: str) -> tuple[str, str]:
    lines = text.strip().split("\n", 1)
    title = lines[0].strip()
    body = lines[1].strip() if len(lines) > 1 else ""
    return title, body


# ------------------------------------------------------------------------------------------------ build
def check_one(key: str, row: dict, raw: str) -> dict:
    new_id, kind = row["new_id"], row["kind"]
    errors, warns = [], []
    title, body = split_title(raw)
    if not (title.startswith("**") and title.endswith("**")):
        errors.append("first line is not the bold caption title")
    errors += [f"typed cross-reference: {x}" for x in textlib.typed_ref_findings(raw)]
    # numbers: keys resolved; a marker copy hides key values and ref ids for the number check
    txt, used, num_err = textlib.substitute(raw)
    errors += [f"unresolved {e}" for e in num_err]
    marked = textlib.PLACEHOLDER.sub(" ", raw)
    txt, _refs, ref_err, have_map = textlib.resolve_refs(txt)
    marked = textlib.REF.sub(" ", marked)
    errors += [f"unresolved {e}" for e in ref_err]
    if not have_map:
        errors.append("FIGURE_SET_FINAL.tsv missing: {ref:} not resolved")
    plain = re.sub(r"[*_]", "", txt)
    for f in textlib.check_text(plain, context="legend", species=None, main_figure=(kind == "main")):
        errors.append(f"wording: {f}")
    for f in textlib.process_word_findings(plain):
        errors.append(f"process word: {f}")
    t_title, _ = split_title(txt)
    nt, nw = words(t_title), words(txt)
    if nt > TITLE_MAX:
        errors.append(f"caption title has {nt} words (maximum {TITLE_MAX})")
    lim = min(LIMITS.get(kind, MAX_WORDS), MAX_WORDS)
    if nw > lim:
        errors.append(f"{nw} words (limit {lim} for a {kind} figure)")
    lo, hi = TARGETS.get(kind, (0, MAX_WORDS))
    if not lo <= nw <= hi:
        warns.append(f"{nw} words (target {lo}-{hi})")
    drawn = drawn_letters(new_id)
    named = legend_letters(body)
    if drawn is None:
        warns.append("no plotted data with a panel column: panel letters not checked")
    elif named != sorted(set(named)) or named != drawn:
        errors.append(f"panel letters in the legend {named or 'none'} != drawn {drawn or 'none (single panel)'}")
    known = data_numbers(new_id)
    unv = unverified_numbers(re.sub(r"[*_]", "", marked), new_id, known)
    if unv:
        warns.append("numbers not in the plotted data: " + ", ".join(unv))
    return dict(key=key, new_id=new_id, kind=kind, text=txt, words=nw, title_words=nt, errors=errors,
                warnings=warns, keys_used=sorted(used), letters=named, drawn=drawn)


def citation_order(results: list[dict], fmap: pd.DataFrame) -> list[str]:
    """supplementary figures and tables must be numbered in the order of their first citation in the main
    legends (main figures in order, panels in order)"""
    if not textlib.figure_set_path().exists():
        return []
    full = pd.read_csv(textlib.figure_set_path(), sep="\t", dtype=str, keep_default_na=False, comment="#")
    supp = {r["key"]: r["new_id"] for r in full.to_dict("records") if r["kind"].startswith("supplementary")}
    seen = []
    for r in results:
        if r["kind"] != "main":
            continue
        raw = (figio.REPO / "figures" / "legends" / f"{r['key']}.md").read_text(encoding="utf-8")
        for m in textlib.REF.finditer(raw):
            k = m.group(1)
            if k in supp and k not in seen:
                seen.append(k)
    out = []
    for kind in ("Fig", "Table"):
        ks = [k for k in seen if supp[k].startswith(kind)]
        nums = [int(re.sub(r"\D", "", supp[k])) for k in ks]
        for i in range(1, len(nums)):
            if nums[i] < nums[i - 1]:
                out.append(f"{ks[i]} ({supp[ks[i]]}) is first cited after {ks[i - 1]} ({supp[ks[i - 1]]})")
        missing = [k for k, v in supp.items() if v.startswith(kind) and k not in seen]
        if missing and kind == "Fig":
            out.append("supplementary figures not cited by any main legend: " + ", ".join(missing))
    return out


def display(new_id: str) -> str:
    return "Graphical abstract" if new_id == "GraphicalAbstract" else textlib.display_id(new_id)


def build(out: Path | None = None, log: Path | None = None) -> dict:
    fmap = figure_map()
    src = figio.REPO / "figures" / "legends"
    frags = {p.stem: p for p in sorted(src.glob("*.md"))} if src.is_dir() else {}
    frags.pop("METHODS_NOTES", None)
    keys = list(fmap["key"])
    missing = [k for k in keys if k not in frags]
    stray = sorted(k for k in frags if k not in keys)
    results, blocks = [], []
    for row in fmap.to_dict("records"):
        k = row["key"]
        if k not in frags:
            continue
        r = check_one(k, row, frags[k].read_text(encoding="utf-8"))
        results.append(r)
        title, body = split_title(r["text"])
        t = (title[2:-2] if title.startswith("**") and title.endswith("**") else title).strip().rstrip(".")
        blocks.append(f"**{display(row['new_id'])}. {t}.**\n\n{body}")
    order_warn = citation_order(results, fmap)
    lines = [f"<!-- generated by workflow/18_figures/build_legends.py at {figio.now_iso()} from "
             f"figures/legends/<key>.md and figures/FIGURE_SET_FINAL.tsv; edit the fragments, never this file -->",
             "", "# Figure legends", ""]
    lines += ["\n\n".join(blocks), ""]
    out = out or (figio.REPO / "figures" / "legends.md")
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text("\n".join(lines), encoding="utf-8")
    log = log or (figio.REPO / "figures" / "logs" / "legends_check.tsv")
    log.parent.mkdir(parents=True, exist_ok=True)
    rows = []
    for r in results:
        rows += [dict(key=r["key"], new_id=r["new_id"], level="ERROR", message=e) for e in r["errors"]]
        rows += [dict(key=r["key"], new_id=r["new_id"], level="WARN", message=w) for w in r["warnings"]]
        rows.append(dict(key=r["key"], new_id=r["new_id"], level="INFO",
                         message=f"{r['words']} words; title {r['title_words']}; letters {''.join(r['letters']) or '-'}"
                                 f"; keys {', '.join(r['keys_used']) or '-'}"))
    rows += [dict(key=k, new_id="", level="ERROR", message="fragment missing") for k in missing]
    rows += [dict(key=k, new_id="", level="ERROR", message="fragment not in the map") for k in stray]
    if not textlib.figure_set_path().exists():
        rows.append(dict(key="", new_id="", level="ERROR", message="figures/FIGURE_SET_FINAL.tsv missing"))
    rows += [dict(key="", new_id="", level="WARN", message=w) for w in order_warn]
    pd.DataFrame(rows, columns=["key", "new_id", "level", "message"]).to_csv(log, sep="\t", index=False)
    return dict(out=out, log=log, results=results, missing=missing, stray=stray, order=order_warn,
                n_errors=sum(len(r["errors"]) for r in results) + len(missing) + len(stray)
                + (0 if textlib.figure_set_path().exists() else 1))


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description="assemble and check figures/legends.md")
    ap.add_argument("--out", type=Path, default=None)
    ap.add_argument("--quiet", action="store_true", help="print errors and the summary only")
    a = ap.parse_args(argv)
    r = build(a.out)
    for k in r["missing"]:
        print(f"ERROR {k}: fragment missing")
    for k in r["stray"]:
        print(f"ERROR {k}: fragment not in the map")
    for x in r["results"]:
        for e in x["errors"]:
            print(f"ERROR {x['new_id']} {x['key']}: {e}")
        if not a.quiet:
            for w in x["warnings"]:
                print(f"WARN  {x['new_id']} {x['key']}: {w}")
    if not a.quiet:
        for w in r["order"]:
            print(f"WARN  citation order: {w}")
    n = [x["words"] for x in r["results"]]
    if n:
        s = sorted(n)
        print(f"legends: {len(n)} assembled -> {figio.rel(r['out'])}; words min {s[0]}, median "
              f"{s[len(s) // 2]}, max {s[-1]}; {r['n_errors']} errors; check log {figio.rel(r['log'])}")
    return 1 if r["n_errors"] else 0


if __name__ == "__main__":
    sys.exit(main())
