#!/usr/bin/env python3
"""File manifest of the planned data deposit (review point R3-32; docs/DEPOSIT_PLAN.md).

    python workflow/repo_tools/deposit_manifest.py                 # blocks -> manifest (sha256 of files <= 500 MB)
    python workflow/repo_tools/deposit_manifest.py --hash-large    # also hash files > 500 MB (slow)
    python workflow/repo_tools/deposit_manifest.py --sizes-only    # no hashing at all

Input : manifests/repo_deposit_blocks.tsv  (block, pattern, note; repo-relative glob, `**` recursive; a pattern starting
        with `!` excludes matching files from that block). A file is assigned to the FIRST block that matches it.
Output: manifests/repo_deposit_manifest.tsv (block, path, bytes, sha256, mtime_iso; sha256 empty = not hashed)
        manifests/repo_deposit_summary.tsv  (block, n_files, bytes, GB, n_hashed, n_unhashed_large, patterns_without_files)
Read-only on the data: files are only opened for reading; symlinks are not followed; directories under data/search
that the running driver writes are not listed in the blocks (only finished datasets).
"""
from __future__ import annotations

import argparse
import datetime as dt
import glob
import hashlib
import os
import sys
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]
LARGE = 500 * 1024 * 1024


def sha256(p: Path) -> str:
    h = hashlib.sha256()
    with open(p, "rb") as fh:
        for b in iter(lambda: fh.read(1 << 22), b""):
            h.update(b)
    return h.hexdigest()


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--blocks", type=Path, default=REPO / "manifests/repo_deposit_blocks.tsv")
    ap.add_argument("--out", type=Path, default=REPO / "manifests/repo_deposit_manifest.tsv")
    ap.add_argument("--summary", type=Path, default=REPO / "manifests/repo_deposit_summary.tsv")
    ap.add_argument("--hash-large", action="store_true", help="also hash files > 500 MB")
    ap.add_argument("--sizes-only", action="store_true", help="do not hash anything")
    ap.add_argument("--root", type=Path, default=REPO)
    a = ap.parse_args(argv)
    root = a.root.resolve()

    blocks: dict[str, dict] = {}
    for ln in a.blocks.read_text().splitlines()[1:]:
        if not ln.strip() or ln.startswith("#"):
            continue
        f = ln.split("\t")
        b = blocks.setdefault(f[0], {"inc": [], "exc": []})
        (b["exc"] if f[1].startswith("!") else b["inc"]).append(f[1].lstrip("!"))

    assigned: dict[str, str] = {}
    empty: dict[str, list[str]] = {k: [] for k in blocks}
    for name, b in blocks.items():
        excl = set()
        for pat in b["exc"]:
            excl.update(glob.glob(str(root / pat), recursive=True))
        for pat in b["inc"]:
            hits = [p for p in glob.glob(str(root / pat), recursive=True)
                    if os.path.isfile(p) and not os.path.islink(p) and p not in excl]
            if not hits:
                empty[name].append(pat)
            for p in sorted(hits):
                rel = os.path.relpath(p, root)
                if "/__pycache__/" in rel or rel.endswith((".lock",)):
                    continue
                assigned.setdefault(rel, name)

    rows = []
    for rel, name in sorted(assigned.items(), key=lambda kv: (kv[1], kv[0])):
        p = root / rel
        st = p.stat()
        h = ""
        if not a.sizes_only and (st.st_size <= LARGE or a.hash_large):
            h = sha256(p)
        rows.append((name, rel, st.st_size, h, dt.datetime.fromtimestamp(st.st_mtime).astimezone().isoformat(timespec="seconds")))

    a.out.parent.mkdir(parents=True, exist_ok=True)
    with open(a.out, "w") as fh:
        fh.write("block\tpath\tbytes\tsha256\tmtime_iso\n")
        for r in rows:
            fh.write("\t".join(map(str, r)) + "\n")
    with open(a.summary, "w") as fh:
        fh.write("block\tn_files\tbytes\tGB\tn_hashed\tn_unhashed_large\tpatterns_without_files\n")
        tot = 0
        for name in blocks:
            rr = [r for r in rows if r[0] == name]
            by = sum(r[2] for r in rr)
            tot += by
            fh.write(f"{name}\t{len(rr)}\t{by}\t{by / 1e9:.3f}\t{sum(1 for r in rr if r[3])}\t"
                     f"{sum(1 for r in rr if not r[3])}\t{';'.join(empty[name])}\n")
        fh.write(f"TOTAL\t{len(rows)}\t{tot}\t{tot / 1e9:.3f}\t{sum(1 for r in rows if r[3])}\t"
                 f"{sum(1 for r in rows if not r[3])}\t\n")
    print(f"{len(rows)} files, {sum(r[2] for r in rows) / 1e9:.2f} GB -> {a.out.relative_to(REPO) if a.out.is_relative_to(REPO) else a.out}; "
          f"summary {a.summary.name}; generated {dt.datetime.now().astimezone().isoformat(timespec='seconds')}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
