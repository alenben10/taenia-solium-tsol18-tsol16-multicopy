#!/usr/bin/env python3
"""Stage 'superseded by results/integrated' banners on module summaries and figure directories (R3-29).

Targets are listed in superseded_targets.tsv (next to this script):
  kind=markdown    a banner block is prepended to the file (idempotent: an existing block is replaced in place)
  kind=figure_dir  a SUPERSEDED.md file is written into the directory (images are never edited)
The old -> canonical values come from results/integrated/old_vs_new.tsv (rows whose old_source starts with one
of the target's prefixes).

    python -B workflow/repo_tools/superseded_banner.py --check                 # list targets lacking a current banner
    python -B workflow/repo_tools/superseded_banner.py --apply --root <dir>    # apply to a copy under <dir>
    python -B workflow/repo_tools/superseded_banner.py --apply                 # apply in the repository (owners only)

--check exits 1 if any target lacks the banner or carries an out-of-date one.
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import sys
from pathlib import Path

sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
TARGETS = HERE / "superseded_targets.tsv"
OLD_NEW = REPO / "results" / "integrated" / "old_vs_new.tsv"
BEGIN = "<!-- SUPERSEDED-BANNER (workflow/repo_tools/superseded_banner.py; do not edit by hand) -->"
END = "<!-- /SUPERSEDED-BANNER -->"


def load_rows(old_new: Path):
    return list(csv.DictReader(open(old_new), delimiter="\t"))


def banner(target: dict, rows: list, old_new: Path) -> str:
    prefixes = [p for p in target["old_source_prefixes"].split("|") if p]
    sel = [r for r in rows if any(r["old_source"].startswith(p) for p in prefixes)]
    sha = hashlib.sha256(old_new.read_bytes()).hexdigest()[:12]
    what = "this file" if target["kind"] == "markdown" else "the figures in this directory"
    out = [BEGIN, "> [!WARNING]",
           f"> **Superseded values.** The numbers in {what} come from module-level tables that have since been",
           "> replaced by the canonical tables in `results/integrated/` (review point R3-29). Quote the canonical",
           "> values only:", ">",
           "> | quantity | old value (here) | canonical value | canonical source |", "> |---|---:|---:|---|"]
    for r in sel:
        out.append(f"> | {r['definition']} (`{r['name']}`) | {r['old_value']} | **{r['value']}** | `{r['source_file']}` |")
    if not sel:
        out.append("> | (no row of old_vs_new.tsv matches this target) | | | |")
    out += [">", f"> Source: `results/integrated/old_vs_new.tsv` (sha256 {sha}…). This banner will be removed when",
            "> the module output is regenerated from the canonical tables.", END, ""]
    return "\n".join(out) + "\n"


def strip_banner(text: str) -> str:
    if text.startswith(BEGIN) and END in text:
        return text.split(END, 1)[1].lstrip("\n")
    return text


def target_file(t: dict, root: Path) -> Path:
    p = root / t["target"]
    return p / "SUPERSEDED.md" if t["kind"] == "figure_dir" else p


def figure_listing(d: Path, wanted: str) -> str:
    figs = sorted(x.name for x in d.iterdir() if x.suffix in (".png", ".pdf", ".svg"))
    keep = None if wanted.strip() in ("", "*") else {w.strip() for w in wanted.split("|")}
    stems = sorted({Path(f).stem for f in figs if keep is None or Path(f).stem in keep})
    return ("# Superseded figures\n\nFigures in this directory that show superseded values"
            " (images are not edited; regenerate them from `results/integrated/`):\n\n"
            + "\n".join(f"* `{s}` ({', '.join(sorted(f.split('.')[-1] for f in figs if Path(f).stem == s))})"
                        for s in stems) + "\n")


def state(t: dict, root: Path, rows, old_new) -> str:
    f = target_file(t, root)
    if not f.parent.exists():
        return "MISSING_TARGET"
    if not f.exists():
        return "NO_BANNER"
    txt = f.read_text()
    if not txt.startswith(BEGIN):
        return "NO_BANNER"
    return "CURRENT" if txt.startswith(banner(t, rows, old_new)) else "OUTDATED"


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    g = ap.add_mutually_exclusive_group(required=True)
    g.add_argument("--check", action="store_true")
    g.add_argument("--apply", action="store_true")
    ap.add_argument("--root", default=str(REPO), help="directory the target paths are resolved against")
    ap.add_argument("--old-new", default=str(OLD_NEW))
    a = ap.parse_args()
    root, old_new = Path(a.root).resolve(), Path(a.old_new)
    rows = load_rows(old_new)
    targets = list(csv.DictReader(open(TARGETS), delimiter="\t"))
    bad = 0
    for t in targets:
        s = state(t, root, rows, old_new)
        f = target_file(t, root)
        if a.check:
            print(f"{s}\t{t['target']}\t{t['kind']}")
            bad += s != "CURRENT"
            continue
        if s == "MISSING_TARGET":
            print(f"skip (target missing)\t{t['target']}")
            continue
        b = banner(t, rows, old_new)
        if t["kind"] == "markdown":
            body = strip_banner(f.read_text())
        else:
            body = figure_listing(f.parent, t.get("figures", ""))
        new = b + "\n" + body
        if f.exists() and f.read_text() == new:
            print(f"unchanged\t{f}")
            continue
        tmp = f.with_name(f.name + ".tmp_banner")
        tmp.write_text(new)
        tmp.replace(f)
        print(f"{'updated' if s == 'OUTDATED' else 'stamped'}\t{f}")
    sys.exit(1 if (a.check and bad) else 0)


if __name__ == "__main__":
    main()
