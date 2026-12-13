#!/usr/bin/env python3
"""Check forbidden wording, required ruled statements, topology 'predicted' rule,
species/gene formatting, word counts, and figure/table citation order across sections.
"""
from __future__ import annotations

import csv
import re
import sys
from pathlib import Path

ROOT = Path("/media/berg/ba5636bc-c880-4dcb-99bf-7ff8711e8633/taenia-solium-adhesome-v2")
SECTIONS_DIR = ROOT / "manuscript/sections"
FIG_MAP = ROOT / "figures/FIGURE_SET_FINAL.tsv"

MAIN_ORDER = [
    "00_titles.md",
    "00_abstract.md",
    "01_introduction.md",
    "02_methods.md",
    "03_results.md",
    "04_discussion.md",
]

FORBIDDEN_PATTERNS = [
    ("absent/absence outside Taeniidae", r"\babsen(?:t|ce)\b"),
    ("Taeniidae-specific/-restricted", r"\b(?:taeniid(?:ae)?[- ]?(?:specific|restricted)|restricted to (?:the )?taeniid(?:ae)?)\b"),
    ("tandem array of five / N=5", r"\btandem array of (?:five|5)\b|\bN\s*=\s*5\b"),
    ("single-copy TSOL18/TSOL16", r"\bsingle[- ]copy\b[^.\n]{0,40}\b(?:TSOL18|TSOL16)\b|\b(?:TSOL18|TSOL16)\b[^.\n]{0,40}\bsingle[- ]copy\b"),
    ("tandem TSOL16", r"\btandem(?:ly)?\b[^.\n]{0,40}\bTSOL16\b|\bTSOL16\b[^.\n]{0,40}\btandem(?:ly)?\b"),
    ("adhesin/arsenal", r"\badhesins?\b|\barsenal\b"),
    ("adhesome (prose check)", r"\badhesome\b"),
    ("drug target", r"\bdrug targets?\b"),
    ("p/q/z value", r"(?:\*?[pqz]\*?\s*[<>=]\s*0?\.\d+|\bp-values?\b|\bq-values?\b|\bz-values?\b)"),
    ("larval transcriptome", r"\blarval transcriptomes?\b"),
    ("earlier/2024 draft reference", r"\b(?:earlier|previous|2024)\s+draft\b"),
    ("zero false positives", r"\bzero false positives?\b"),
    ("bare recall 0.051", r"\b0\.051\b"),
    ("monophyly", r"\bmonophyl(?:y|etic)\b"),
    ("EG95-type in Taenia", r"\bEG95[- ]type\b[^.\n]{0,30}\bTaenia\b"),
    ("copies, not alleles / not alleles", r"\bcopies,?\s+not alleles\b|\bnot alleles\b"),
    ("in every isolate", r"\b(?:in|present in)\s+every\s+isolate\b"),
    ("re-interpreted", r"\bre-?interpreted\b"),
    ("only TSOL18 expressed in eggs", r"\bonly\s+\*?TSOL18\*?\s+is\s+expressed\b"),
    ("bare 42 genes", r"\b42\s+genes\b"),
    ("restored models", r"\brestored\b"),
    ("surface protein/antigen/candidate", r"\bsurface\s+(?:proteins?|antigens?|candidates?|patches?)\b"),
    ("no host homologue", r"\bno\s+(?:host|human)\s+homologues?\b"),
    ("depletion in parasitic flatworms", r"\bdepletion\s+in\s+(?:parasitic\s+flatworms|Neodermata)\b"),
    ("pre-specified", r"\bpre-?specified\b"),
    ("published thresholds", r"\bpublished\s+thresholds?\b"),
    ("egg-detected", r"\begg[-_]detected\b"),
    ("fixed differences", r"\bfixed\s+differences?\b"),
    ("Tier 1 / ranking", r"\bTier\s*1\b"),
    ("activated T. multiceps oncosphere", r"activated[^.\n]{0,35}T\.\s*multiceps|T\.\s*multiceps[^.\n]{0,35}activated"),
    ("enriched E. granulosus", r"enriched[^.\n]{0,40}E\.\s*granulosus|E\.\s*granulosus[^.\n]{0,40}enriched"),
]

TOPOLOGY_TERMS = re.compile(
    r"\b(signal peptides?|GPI[- ]anchor(?:ed|ing)?(?:\s+signal)?|transmembrane\s+(?:domain|helix|helices|segment)s?|secreted)\b",
    re.IGNORECASE,
)


def expand_citation_range(kind: str, body: str) -> list[str]:
    # Handles e.g. "1", "S5–S7", "S8-S10", "S6–S7", "1A–C", "S2B"
    body = body.replace("\u2013", "-").replace("\u2014", "-")
    m = re.match(r"^(S?)(\d+)(?:[A-Z](?:-[A-Z])?)?-(?:S?)(\d+)$", body)
    if m:
        pref, a, b = m.group(1), int(m.group(2)), int(m.group(3))
        return [f"{kind}{pref}{i}" for i in range(a, b + 1)]
    m2 = re.match(r"^(S?)(\d+)", body)
    if m2:
        return [f"{kind}{m2.group(1)}{m2.group(2)}"]
    return []


def check_citations(files: list[str]) -> None:
    expected: dict[str, set[str]] = {"Fig": set(), "FigS": set(), "Table": set(), "TableS": set()}
    with FIG_MAP.open("r", encoding="utf-8", newline="") as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            nid = row["new_id"]
            if nid.startswith("FigS"):
                expected["FigS"].add(nid)
            elif nid.startswith("Fig"):
                expected["Fig"].add(nid)
            elif nid.startswith("TableS"):
                expected["TableS"].add(nid)
            elif nid.startswith("Table"):
                expected["Table"].add(nid)

    seen_order: dict[str, list[tuple[str, str]]] = {"Fig": [], "FigS": [], "Table": [], "TableS": []}
    seen_sets: dict[str, set[str]] = {"Fig": set(), "FigS": set(), "Table": set(), "TableS": set()}

    pat = re.compile(r"\b(Fig|Table)\s+(S?\d+(?:[A-Z](?:[\u2013-][A-Z])?)?(?:[\u2013-]S?\d+)?)\b")
    for fname in files:
        if fname in ("00_titles.md", "00_abstract.md"):
            continue
        text = (SECTIONS_DIR / fname).read_text(encoding="utf-8")
        for m in pat.finditer(text):
            kind, body = m.group(1), m.group(2)
            for item in expand_citation_range(kind, body):
                cat = f"{kind}S" if item.startswith(f"{kind}S") else kind
                if item not in seen_sets[cat]:
                    seen_sets[cat].add(item)
                    seen_order[cat].append((item, fname))

    print("\n=== FIGURE & TABLE CITATION AUDIT ===")
    for cat in ("Fig", "Table", "FigS", "TableS"):
        nums = [int(re.search(r"\d+", x[0]).group(0)) for x in seen_order[cat]]
        missing = sorted(expected[cat] - seen_sets[cat], key=lambda s: int(re.search(r"\d+", s).group(0)))
        extra = sorted(seen_sets[cat] - expected[cat])
        out_of_order = []
        max_so_far = 0
        for item, fname in seen_order[cat]:
            n = int(re.search(r"\d+", item).group(0))
            if n < max_so_far:
                out_of_order.append(f"{item} ({fname}, after max {max_so_far})")
            else:
                max_so_far = n
        print(f"  {cat}: cited {len(seen_sets[cat])}/{len(expected[cat])}")
        if missing:
            print(f"    NEVER CITED: {', '.join(missing)}")
        if extra:
            print(f"    INVALID IDs: {', '.join(extra)}")
        if out_of_order:
            print(f"    OUT OF ORDER: {'; '.join(out_of_order)}")
        else:
            print("    ORDER: strictly ascending")


def word_count(text: str) -> int:
    # Strip {key:...}, [ref:...], markdown headings
    t = re.sub(r"\{key:[^}]+\}", "", text)
    t = re.sub(r"\[ref:[^\]]+\]", "", t)
    t = re.sub(r"^#+\s+.*$", "", t, flags=re.MULTILINE)
    return len(re.findall(r"\S+", t))


def main() -> int:
    print("=== WORD COUNTS (tags stripped) ===")
    all_sec_files = MAIN_ORDER + [
        "05_main_figure_legends.md",
        "02_methods_supplementary.md",
        "03_results_supplementary_notes.md",
        "04_discussion_supplementary_notes.md",
    ]
    for fname in all_sec_files:
        p = SECTIONS_DIR / fname
        txt = p.read_text(encoding="utf-8")
        if fname == "00_abstract.md":
            parts = txt.split("## Author Summary")
            wc = word_count(parts[0])
            print(f"  00_abstract (Abstract): {wc} ({'OK <= 250' if wc <= 250 else 'OVER 250!'})")
            if len(parts) > 1:
                print(f"  00_abstract (Author Summary): {word_count(parts[1])}")
        else:
            print(f"  {fname}: {word_count(txt)}")

    print("\n=== FORBIDDEN WORDING SCAN ===")
    for fname in all_sec_files:
        txt = (SECTIONS_DIR / fname).read_text(encoding="utf-8")
        for label, pat in FORBIDDEN_PATTERNS:
            for m in re.finditer(pat, txt, re.IGNORECASE):
                ctx = txt[max(0, m.start() - 45) : min(len(txt), m.end() + 45)].replace("\n", " ")
                if label == "adhesome (prose check)" and fname in ("02_methods.md", "02_methods_supplementary.md"):
                    if re.search(r"adhesome[-./_`]", ctx):
                        continue
                ln = txt.count("\n", 0, m.start()) + 1
                print(f"  [{label}] {fname}:{ln} -> ...{ctx}...")

    print("\n=== TOPOLOGY TERMS WITHOUT 'predicted' ===")
    for fname in MAIN_ORDER + ["05_main_figure_legends.md"]:
        txt = (SECTIONS_DIR / fname).read_text(encoding="utf-8")
        for m in TOPOLOGY_TERMS.finditer(txt):
            pre = txt[max(0, m.start() - 35) : m.start()].lower()
            if "predicted" not in pre and "secretory" not in pre:
                ln = txt.count("\n", 0, m.start()) + 1
                ctx = txt[max(0, m.start() - 40) : min(len(txt), m.end() + 40)].replace("\n", " ")
                print(f"  [NO_PREDICTED] {fname}:{ln} -> ...{ctx}...")

    print("\n=== INLINE [CHECK]/[PENDING] MARKER SCAN ===")
    for fname in all_sec_files:
        txt = (SECTIONS_DIR / fname).read_text(encoding="utf-8")
        for m in re.finditer(r"\[(?:CHECK|PENDING)[^\]]*\]", txt):
            ln = txt.count("\n", 0, m.start()) + 1
            print(f"  [MARKER] {fname}:{ln} -> {m.group(0)}")

    print("\n=== REFERENCE INTEGRITY VS references_completed.tsv ===")
    ref_tsv = ROOT / "manuscript/final/references_completed.tsv"
    with ref_tsv.open("r", encoding="utf-8", newline="") as fh:
        ref_rows = list(csv.DictReader(fh, delimiter="\t"))
    valid_keys = {r["key"] for r in ref_rows}
    cited_keys: set[str] = set()
    for fname in all_sec_files:
        txt = (SECTIONS_DIR / fname).read_text(encoding="utf-8")
        for m in re.finditer(r"\[ref:([^\]]+)\]", txt):
            cited_keys.add(m.group(1).strip())
    missing_in_tsv = sorted(cited_keys - valid_keys)
    uncited_in_tsv = sorted(valid_keys - cited_keys)
    print(f"  Cited unique keys: {len(cited_keys)} | In references_completed.tsv: {len(valid_keys)}")
    print(f"  Missing from references_completed.tsv: {missing_in_tsv}")
    print(f"  Uncited in references_completed.tsv: {uncited_in_tsv}")

    check_citations(MAIN_ORDER)
    return 0


if __name__ == "__main__":
    sys.exit(main())
