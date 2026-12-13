"""Forbidden wording (STYLE_GUIDE 8.3, consistency_rules section 6, CONTRIBUTING 4.5) for figures, legends and tables.

The rules are the rows of data/forbidden_words.tsv: regex (Python), hint, scope, id, species, source.

scope     comma list of: figure (any figure text), main (main figures only), legend, table
species   optional regex on the species key/tag of the panel or table row (e.g. '^egra$': "enriched" is wrong only for
          E. granulosus). Such rules are applied only when `species` is given.

    check_text("absent in T. ovis")                       -> ['absent: "absent" ... write "not detected" ...']
    check_text("L050", context="table", allowed_ids={"L050"})   -> []
"""
from __future__ import annotations

import csv
import re
from dataclasses import dataclass
from typing import Iterable

from . import _state
from . import names as NM

TSV = _state.DATA / "forbidden_words.tsv"
CONTEXTS = ("figure", "legend", "table")


@dataclass(frozen=True)
class Rule:
    id: str
    regex: re.Pattern
    hint: str
    contexts: frozenset
    species: re.Pattern | None
    source: str


def _load() -> list[Rule]:
    out = []
    with open(TSV, newline="") as fh:
        for r in csv.DictReader(fh, delimiter="\t", quoting=csv.QUOTE_NONE):
            out.append(Rule(r["id"], re.compile(r["regex"]), r["hint"],
                            frozenset(c.strip() for c in r["scope"].split(",") if c.strip()),
                            re.compile(r["species"]) if r["species"].strip() else None, r["source"]))
    return out


RULES: list[Rule] = _load()
FORBIDDEN: list[tuple[str, str, str]] = [(r.regex.pattern, r.hint, ",".join(sorted(r.contexts))) for r in RULES]
_ID_RULES = {"internal_id", "internal_og"}


def _strip_math(text: str) -> str:
    """mathtext -> the words a reader sees: '$\\mathit{T.\\,solium}$' -> 'T. solium'"""
    def repl(m):
        s = m.group(1)
        s = re.sub(r"\\text\{(.*?)\}", r"\1", s)
        s = re.sub(r"\\math[a-z]+\{", "{", s)
        s = s.replace(r"\,", " ").replace(r"\ ", " ").replace(r"\_", "_").replace(r"\%", "%")
        s = s.replace("{", "").replace("}", "")
        s = re.sub(r"\\[A-Za-z]+", "", s)
        return s
    return re.sub(r"\$(.*?)\$", repl, text)


def applies(rule: Rule, context: str, main_figure: bool, species: str | None) -> bool:
    if context == "figure":
        ok = "figure" in rule.contexts or ("main" in rule.contexts and main_figure)
    else:
        ok = context in rule.contexts
    if not ok:
        return False
    if rule.species is not None:
        if not species:
            return False
        try:
            k = NM.species_key(species)
            tags = {species, k, *next(r[3] for r in NM.SPECIES_ROWS if r[0] == k)}
        except KeyError:
            tags = {species}
        return any(rule.species.search(t) for t in tags)
    return True


def id_allowlist(figure_id: str | None) -> set:
    """identifiers a supplementary figure may print because its companion table (FIGURE_SET_FINAL.tsv) prints them
    (data/supplementary_id_allowlist.tsv: figure_id, identifier, table, note); empty for main figures"""
    if not figure_id or not str(figure_id).startswith("FigS"):
        return set()
    p = _state.DATA / "supplementary_id_allowlist.tsv"
    if not p.exists():
        return set()
    with open(p, newline="") as fh:
        return {r["identifier"].strip() for r in csv.DictReader((ln for ln in fh if not ln.startswith("#")),
                                                                 delimiter="\t")
                if r.get("figure_id", "").strip() == figure_id and r.get("identifier")}


def check_text(text: str, *, context: str = "figure", species: str | None = None, main_figure: bool = True,
               allowed_ids: Iterable[str] | None = None) -> list[str]:
    """Human-readable violations of the forbidden-wording list in one text element.

    context      "figure" (any text artist), "legend" or "table" (cells; internal locus IDs allowed there when they are
                 in `allowed_ids`, i.e. used by a supplementary table; p-values stay forbidden everywhere)
    species      key or tag of the panel's species (enables species-specific rules: "enriched" for E. granulosus ...)
    main_figure  False for supplementary figures (internal locus IDs allowed when the supplementary table uses them)
    """
    if context not in CONTEXTS:
        raise ValueError(f"context must be one of {CONTEXTS}")
    if not text or not str(text).strip():
        return []
    plain = _strip_math(str(text))
    ids = set(allowed_ids) if allowed_ids is not None else None
    out = []
    for rule in RULES:
        if not applies(rule, context, main_figure, species):
            continue
        for m in rule.regex.finditer(plain):
            hit = m.group(0).strip()
            if rule.id in _ID_RULES and ids is not None and hit in ids:
                continue
            out.append(f'{rule.id}: "{hit}" in "{plain}": {rule.hint}')
            break
    out += NM.check(text, context=context)          # registry spellings (figstyle.names)
    if context in ("table", "legend") and ids is not None:
        # internal IDs in tables/legends are allowed only if the supplementary tables use them
        for m in re.finditer(r"\b(?:L\d{3}|SG\d{3}|OG\d{7})\b", plain):
            if m.group(0) not in ids:
                out.append(f'internal_id: "{m.group(0)}" in "{plain}": not in the supplementary tables')
    return out
