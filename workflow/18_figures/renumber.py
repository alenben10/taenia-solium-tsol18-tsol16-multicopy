#!/usr/bin/env python3
"""Bring ids on disk in line with the set map (figures/FIGURE_SET_FINAL.tsv: stable key -> current id).

    cd workflow/18_figures && nice -n 10 python -B renumber.py [--check] [--skip fig1_design.py,...]

Default (apply):
  (i)   figures.tsv: `figure_id` of every row is set from the map, matched by script name (the map's `script` column
        starts with the file name); a manifest script that is not in the map is reported;
  (ii)  every existing figure script: the typed id (`FIG = "FigS4"`, `PID = "GraphicalAbstract"`) becomes
        `FIG_KEY = "<key>"` / `FIG_ID = figio.product_id(FIG_KEY)` / `FIG = FIG_ID`; f-strings that print the script's
        own id use `{FIG_ID}`; the id at the start of the module docstring is dropped (the key stays). Each edited
        script must still compile;
  (iii) exports in figures/final and figures/draft whose id no longer belongs to the script recorded in their
        <id>.lint.json move to figures/superseded/<timestamp>/<final|draft>/ (with their previews);
  map keys without a script on disk are reported as "not scripted".
--check: change nothing, report every mismatch, exit 1 if there is one.
--skip: scripts that are not edited in (ii) (their coders do it), still checked.
"""
from __future__ import annotations

import argparse
import csv
import json
import py_compile
import re
import shutil
import sys
import tempfile
from datetime import datetime
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import figio  # noqa: E402

ID_RE = r"(?:Fig(?:S)?\d+|GraphicalAbstract)"
ASSIGN = re.compile(rf'^(?P<var>FIG|PID|FIG_ID)\s*=\s*"(?P<id>{ID_RE})"\s*$', re.M)
TYPED = re.compile(rf'["\']{ID_RE}\b')


def script_map() -> dict[str, tuple[str, str]]:
    """{script file name: (key, current id)} from the set map"""
    out = {}
    for k, r in figio.set_map().items():
        if "table" in (r.get("kind") or ""):
            continue
        m = re.match(r"^\s*([\w.]+\.py)", r.get("script") or "")
        if m:
            out[m.group(1)] = (k, figio.product_id(k))
    return out


def typed_ids(text: str) -> list[tuple[int, str]]:
    """lines with a typed id literal outside comments"""
    hits = []
    for i, ln in enumerate(text.splitlines(), 1):
        code = ln.split("#", 1)[0] if not ln.lstrip().startswith(('"', "'", "f\"", "f'")) else ln
        if ln.lstrip().startswith("#"):
            continue
        if TYPED.search(code) and "figio.product_id" not in code:
            hits.append((i, ln.strip()))
    return hits


def edit_script(text: str, key: str, own: str) -> str:
    """the mechanical id edit (idempotent)"""
    m = ASSIGN.search(text)
    if m:
        var = m.group("var")
        repl = f'FIG_KEY = "{key}"\nFIG_ID = figio.product_id(FIG_KEY)'
        if var != "FIG_ID":
            repl += f"\n{var} = FIG_ID"
        text = text[:m.start()] + repl + text[m.end():]
        # figio must be imported before the assignment
        imp = re.search(r"^import figio\b.*$", text, re.M)
        at = text.index('FIG_KEY = "')
        if imp is None or imp.start() > at:
            text = text[:at] + "import figio  # noqa: E402\n" + text[at:]
    # the module docstring starts with the id: keep the key only
    text = re.sub(rf'^(""")({ID_RE})\s+(\(?`?{re.escape(key)}`?\)?)', r"\1\3", text, count=1, flags=re.M)
    text = re.sub(rf'^(""")({ID_RE})\s+', r"\1", text, count=1, flags=re.M)
    # f-strings that print an id (the script's own, or a stale one): the current id
    text = re.sub(rf'(f["\']){ID_RE}(?=[:\s,])', r"\1{FIG_ID}", text)
    return text


def compiles(text: str) -> bool:
    with tempfile.TemporaryDirectory() as td:
        p = Path(td) / "s.py"
        p.write_text(text)
        try:
            py_compile.compile(str(p), doraise=True)
            return True
        except py_compile.PyCompileError:
            return False


def manifest_rows(path: Path):
    lines = path.read_text().splitlines(keepends=True)
    head = [ln for ln in lines if ln.startswith("#")]
    body = [ln for ln in lines if not ln.startswith("#")]
    rows = list(csv.DictReader(body, delimiter="\t"))
    return head, rows, (rows[0].keys() if rows else [])


def main(argv=None) -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--check", action="store_true")
    ap.add_argument("--skip", default="")
    a = ap.parse_args(argv)
    skip = {s.strip() for s in a.skip.split(",") if s.strip()}
    smap = script_map()
    problems = []
    # (i) figures.tsv
    man = HERE / "figures.tsv"
    head, rows, cols = manifest_rows(man)
    changed = False
    for r in rows:
        sc = r["script"].strip()
        if sc not in smap:
            problems.append(f"figures.tsv: {sc} is not in the set map")
            continue
        if r["figure_id"].strip() != smap[sc][1]:
            problems.append(f"figures.tsv: {sc} has id {r['figure_id']} (map: {smap[sc][1]})")
            r["figure_id"] = smap[sc][1]
            changed = True
    if changed and not a.check:
        with open(man, "w", newline="") as fh:
            fh.writelines(head)
            w = csv.DictWriter(fh, fieldnames=list(cols), delimiter="\t", lineterminator="\n")
            w.writeheader()
            w.writerows(rows)
    # (ii) scripts
    for sc, (key, pid) in sorted(smap.items()):
        p = HERE / sc
        if not p.exists():
            print(f"not scripted\t{key}\t{pid}\t{sc}")
            continue
        text = p.read_text()
        if sc not in skip and not a.check:
            new = edit_script(text, key, pid)
            if new != text:
                if not compiles(new):
                    problems.append(f"{sc}: the id edit does not compile; left unchanged")
                else:
                    p.write_text(new)
                    text = new
                    print(f"edited\t{key}\t{pid}\t{sc}")
        for ln, s in typed_ids(text):
            problems.append(f"{sc}:{ln}: typed id: {s[:90]}")
        if 'FIG_KEY = "' not in text:
            problems.append(f"{sc}: no FIG_KEY")
        elif f'FIG_KEY = "{key}"' not in text:
            problems.append(f"{sc}: FIG_KEY is not {key!r}")
    # (iii) exports
    stamp = datetime.now().strftime("%Y%m%dT%H%M%S")
    owner = {sc: pid for sc, (_k, pid) in smap.items()}
    for d in ("final", "draft"):
        root = figio.REPO / "figures" / d
        if not root.is_dir():
            continue
        for lj in sorted(root.glob("*.lint.json")):
            fid = lj.name[: -len(".lint.json")]
            try:
                sc = Path(json.loads(lj.read_text()).get("script") or "").name
            except ValueError:
                continue
            want = owner.get(sc)
            if want is None or want == fid:
                continue
            problems.append(f"figures/{d}/{fid}: exported by {sc}, whose id is now {want}")
            if a.check:
                continue
            dest = figio.REPO / "figures" / "superseded" / stamp / d
            dest.mkdir(parents=True, exist_ok=True)
            files = [f for f in root.iterdir() if f.is_file() and (f.name.startswith(fid + ".") or
                                                                   f.name.startswith(fid + "_"))]
            prev = root / "previews"
            files += [f for f in prev.glob(f"{fid}.*")] if prev.is_dir() else []
            for f in files:
                tgt = dest / ("previews" if f.parent.name == "previews" else "") / f.name
                tgt.parent.mkdir(parents=True, exist_ok=True)
                shutil.move(str(f), str(tgt))
            print(f"superseded\tfigures/{d}/{fid}.*\t({sc} is now {want})")
    for pr in problems:
        print(("MISMATCH\t" if a.check else "note\t") + pr)
    return 1 if (a.check and problems) else 0


if __name__ == "__main__":
    sys.exit(main())
