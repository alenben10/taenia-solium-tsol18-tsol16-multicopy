#!/usr/bin/env python3
"""Keyed upsert into results/loci_next/r2_key_numbers.tsv (columns name, value, definition, source_file).

Rows are keyed by `name`: an upsert replaces the row with that name and keeps every other row (rows written by other
scripts or agents are never dropped). The file is rewritten atomically under an exclusive lock (fcntl on
<file>.lock), sorted by name.

  python -B workflow/04_loci_next/key_numbers.py upsert --name wbps_loci_fixed_rule --value 5715 \
      --definition "loci under the fixed rule ..." --source results/loci_next/tsol_wbps/tsol_wbps.loci_final.tsv
  python -B workflow/04_loci_next/key_numbers.py upsert-tsv rows.tsv     # bulk (same four columns, header)
  python -B workflow/04_loci_next/key_numbers.py get --name wbps_loci_fixed_rule
  python -B workflow/04_loci_next/key_numbers.py delete --name <row you wrote and withdraw>
"""
from __future__ import annotations

import argparse
import csv
import fcntl
import os
import sys
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]
DEFAULT = REPO / "results/loci_next/r2_key_numbers.tsv"
COLS = ["name", "value", "definition", "source_file"]


def _fmt(v) -> str:
    if isinstance(v, bool):
        return str(v)
    if isinstance(v, float):
        if v != v:
            return "NA"
        return str(int(v)) if v.is_integer() and abs(v) < 1e15 else f"{v:.6g}"
    return str(v)


def read(path=DEFAULT) -> dict:
    path = Path(path)
    if not path.exists() or not path.stat().st_size:
        return {}
    with open(path, newline="") as fh:
        r = csv.DictReader(fh, delimiter="\t", quoting=csv.QUOTE_NONE)
        return {row["name"]: {c: row.get(c, "") for c in COLS} for row in r}


def delete(names, path=DEFAULT) -> int:
    """remove rows by name (only for rows the caller itself wrote and withdrew); returns rows removed"""
    path = Path(path)
    with open(str(path) + ".lock", "w") as lk:
        fcntl.flock(lk, fcntl.LOCK_EX)
        cur = read(path)
        gone = [n for n in names if n in cur]
        for n in gone:
            del cur[n]
        _write(cur, path)
        fcntl.flock(lk, fcntl.LOCK_UN)
    return len(gone)


def _write(cur: dict, path: Path):
    tmp = path.with_name(path.name + f".tmp{os.getpid()}")
    with open(tmp, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=COLS, delimiter="\t", lineterminator="\n", quoting=csv.QUOTE_NONE,
                           escapechar=None, quotechar="\x00")
        w.writeheader()
        for k in sorted(cur):
            w.writerow(cur[k])
    os.replace(tmp, path)


def upsert_many(rows, path=DEFAULT) -> int:
    """rows: iterable of dicts with name, value, definition, source_file. Returns number of rows written."""
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    rows = list(rows)
    for r in rows:
        for c in COLS:
            if c not in r:
                raise ValueError(f"missing {c} in {r}")
            if any(ch in _fmt(r[c]) for ch in "\t\n"):
                raise ValueError(f"tab/newline in {c} of {r['name']}")
    with open(str(path) + ".lock", "w") as lk:
        fcntl.flock(lk, fcntl.LOCK_EX)
        cur = read(path)
        for r in rows:
            cur[str(r["name"])] = {c: _fmt(r[c]) for c in COLS}
        _write(cur, path)
        fcntl.flock(lk, fcntl.LOCK_UN)
    return len(rows)


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--file", default=str(DEFAULT))
    sp = ap.add_subparsers(dest="cmd", required=True)
    u = sp.add_parser("upsert")
    u.add_argument("--name", required=True)
    u.add_argument("--value", required=True)
    u.add_argument("--definition", required=True)
    u.add_argument("--source", required=True, help="source_file")
    t = sp.add_parser("upsert-tsv")
    t.add_argument("tsv")
    dl = sp.add_parser("delete", help="remove rows by name (only rows you wrote yourself)")
    dl.add_argument("--name", action="append", required=True)
    g = sp.add_parser("get")
    g.add_argument("--name", required=True)
    a = ap.parse_args(argv)
    if a.cmd == "upsert":
        upsert_many([dict(name=a.name, value=a.value, definition=a.definition, source_file=a.source)], a.file)
    elif a.cmd == "upsert-tsv":
        with open(a.tsv, newline="") as fh:
            upsert_many(list(csv.DictReader(fh, delimiter="\t", quoting=csv.QUOTE_NONE)), a.file)
    elif a.cmd == "delete":
        print(f"removed {delete(a.name, a.file)} row(s)")
    else:
        r = read(a.file).get(a.name)
        if r is None:
            return 1
        print("\t".join(r[c] for c in COLS))
    return 0


if __name__ == "__main__":
    sys.exit(main())
