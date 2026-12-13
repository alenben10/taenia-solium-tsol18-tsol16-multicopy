"""Compare the key numbers recorded in every *.lint.json with the current key-number tables.

Scans figures/final, figures/draft, tables and tables/draft. A lint file may record `numbers` as {key: value},
{key: {"value": v, ...}} or a list of keys (then only presence and status are checked); a file without `numbers` is
skipped. Prints one line per problem:
    STALE NUMBER <file>: <key>: recorded <old>, current <new>
    STALE NUMBER <file>: <key>: <why it is no longer usable>
Exit status 1 if any problem is found in figures/final or tables (the final directories); 0 otherwise.

    python check_numbers.py [--quiet]
"""
from __future__ import annotations

import argparse
import json
import math
import sys
from pathlib import Path

_HERE = str(Path(__file__).resolve().parent)
if _HERE not in sys.path:
    sys.path.insert(0, _HERE)
import figio  # noqa: E402
import textlib  # noqa: E402

UNCHECKED = object()


def lint_dirs() -> list[tuple[Path, bool]]:
    r = figio.REPO
    return [(r / "figures" / "final", True), (r / "figures" / "draft", False),
            (r / "tables", True), (r / "tables" / "draft", False)]


def same(a, b) -> bool:
    try:
        fa, fb = float(str(a).replace(",", "")), float(str(b).replace(",", ""))
        return math.isclose(fa, fb, rel_tol=1e-9, abs_tol=1e-12) or (math.isnan(fa) and math.isnan(fb))
    except (TypeError, ValueError):
        return str(a).strip() == str(b).strip()


def recorded(rec) -> dict:
    nums = rec.get("numbers")
    if nums is None:
        return {}
    if isinstance(nums, list):
        return {str(k): UNCHECKED for k in nums}
    out = {}
    for k, v in dict(nums).items():
        out[str(k)] = v.get("value", UNCHECKED) if isinstance(v, dict) else v
    return out


def check() -> tuple[list[tuple[str, bool]], int]:
    problems, n_files = [], 0
    for d, is_final in lint_dirs():
        if not d.is_dir():
            continue
        for f in sorted(d.glob("*.lint.json")):
            n_files += 1
            try:
                rec = json.loads(f.read_text(encoding="utf-8"))
            except (OSError, ValueError) as e:
                problems.append((f"STALE NUMBER {figio.rel(f)}: lint file unreadable ({e})", is_final))
                continue
            for k, old in recorded(rec).items():
                try:
                    cur = textlib.value(k)
                except figio.PendingInput as e:
                    problems.append((f"STALE NUMBER {figio.rel(f)}: {k}: {e.reason}", is_final))
                    continue
                if old is not UNCHECKED and not same(old, cur):
                    problems.append((f"STALE NUMBER {figio.rel(f)}: {k}: recorded {old}, current {cur}", is_final))
    return problems, n_files


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description="recorded key numbers versus the current key-number tables")
    ap.add_argument("--quiet", action="store_true")
    a = ap.parse_args(argv)
    problems, n = check()
    for line, _ in problems:
        print(line)
    if not a.quiet:
        print(f"check_numbers: {n} lint files, {len(problems)} problem(s), "
              f"{sum(1 for _, fin in problems if fin)} in final directories; key numbers: {textlib.numbers_backend()}")
    return 1 if any(fin for _, fin in problems) else 0


if __name__ == "__main__":
    sys.exit(main())
