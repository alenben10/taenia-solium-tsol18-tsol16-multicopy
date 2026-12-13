#!/usr/bin/env python3
"""File manifest of the planned data deposit (S3-24; successor of deposit_manifest.py / repo_deposit_manifest.tsv).

    nice -n 10 python -B workflow/repo_tools/build_deposit_manifest.py              # sha256 of files <= 500 MB
    nice -n 10 python -B workflow/repo_tools/build_deposit_manifest.py --hash-large # also files > 500 MB (slow)
    nice -n 10 python -B workflow/repo_tools/build_deposit_manifest.py --sizes-only # no hashing
    make deposit-manifest                                                           # = the first command

Re-run it at the tagged commit, right before uploading (docs/DEPOSIT_PLAN.md). Uploads, records and DOIs are the
owner's (record_doi = TODO(owner)).

Input : workflow/repo_tools/deposit_blocks.tsv (record, block, deposit core|optional, repo-relative glob pattern
        with `**` recursion, licence, regenerable, source_stage, note). '{ds}' patterns are expanded for the four
        assemblies; a file belongs to the FIRST block that matches; '!pattern' excludes files from its block.
Output: manifests/deposit_manifest.tsv, one row per file (or one `pending` row per assembly directory that the
        production search has not finished), columns:
        record, record_doi, block, deposit, path, bytes, sha256, sha256_status, mtime_iso, licence, regenerable,
        source_stage, note
        sha256_status: hashed | cached (same path, bytes and mtime as in the previous manifest or in
        manifests/repo_deposit_manifest.tsv) | pending: > 500 MB, hash at upload (--hash-large) | not hashed (--sizes-only)
        | pending: search running | pending: not started.
Safety: read-only on the data (files are opened for reading only; symlinks are not followed). For an assembly
        whose search has no `data/search/<ds>.done` marker NOTHING under data/search/<ds>_* or data/loci/<ds> is
        listed, stat-ed or read: one pending row per directory is written instead.
Per-block totals are printed (and written with --summary-out FILE).
"""
from __future__ import annotations

import argparse
import csv
import datetime as dt
import glob
import hashlib
import os
import sys
from collections import OrderedDict
from pathlib import Path

sys.dont_write_bytecode = True
REPO = Path(__file__).resolve().parents[2]
BLOCKS = Path(__file__).resolve().parent / "deposit_blocks.tsv"
OUT = REPO / "manifests" / "deposit_manifest.tsv"
OLD = REPO / "manifests" / "repo_deposit_manifest.tsv"
LARGE = 500 * 1024 * 1024
DATASETS = ["tsol_wbps", "tsol_mex", "tsol_hua", "tsol_pun"]
COLS = ["record", "record_doi", "block", "deposit", "path", "bytes", "sha256", "sha256_status", "mtime_iso", "licence",
        "regenerable", "source_stage", "note"]
SKIP_NAMES = ("__pycache__",)
LIVE_FILES = {"data/search/driver.log"}  # written by the running driver: never hashed while it is alive


def sha256(p: Path) -> str:
    h = hashlib.sha256()
    with open(p, "rb") as fh:
        for b in iter(lambda: fh.read(1 << 22), b""):
            h.update(b)
    return h.hexdigest()


def mtime_iso(st) -> str:
    return dt.datetime.fromtimestamp(st.st_mtime).astimezone().isoformat(timespec="seconds")


def driver_alive(root: Path) -> bool:
    pid = root / "data/search/driver.pid"
    try:
        os.kill(int(pid.read_text().strip()), 0)
        return True
    except Exception:
        return False


def load_cache(paths) -> dict:
    cache = {}
    for p in paths:
        if not p.exists():
            continue
        with open(p, encoding="utf-8", newline="") as fh:
            for r in csv.DictReader(fh, delimiter="\t"):
                if r.get("sha256") and len(r["sha256"]) == 64:
                    cache[(r["path"], str(r["bytes"]), r["mtime_iso"])] = r["sha256"]
    return cache


def read_blocks(path: Path) -> list[dict]:
    with open(path, encoding="utf-8", newline="") as fh:
        lines = [ln for ln in fh if not ln.startswith("#")]
    return list(csv.DictReader(lines, delimiter="\t"))


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--blocks", type=Path, default=BLOCKS)
    ap.add_argument("--out", type=Path, default=OUT)
    ap.add_argument("--root", type=Path, default=REPO, help="tree to scan (default: this repository)")
    ap.add_argument("--hash-large", action="store_true")
    ap.add_argument("--sizes-only", action="store_true")
    ap.add_argument("--summary-out", type=Path)
    a = ap.parse_args(argv)
    root = a.root.resolve()
    alive = driver_alive(root)
    done = {ds: (root / f"data/search/{ds}.done").exists() for ds in DATASETS}

    # expand blocks
    blocks: "OrderedDict[str, dict]" = OrderedDict()
    pending = []
    for b in read_blocks(a.blocks):
        dss = DATASETS if "{ds}" in b["pattern"] or "{ds}" in b["block"] else [None]
        for ds in dss:
            name = b["block"].replace("{ds}", ds) if ds else b["block"]
            pat = b["pattern"].replace("{ds}", ds) if ds else b["pattern"]
            meta = {k: (b[k].replace("{ds}", ds) if ds else b[k]) for k in ("record", "deposit", "licence", "regenerable",
                                                                              "source_stage", "note")}
            blk = blocks.setdefault(name, {"inc": [], "exc": [], "meta": meta})
            if ds and not done[ds]:
                comps = b["pattern"].split("/")
                i = next(j for j, c in enumerate(comps) if "{ds}" in c)
                d = "/".join(comps[:i + 1]).replace("{ds}", ds) + ("/" if i + 1 < len(comps) else "")
                key = (name, d)
                if key not in [(p[0], p[1]) for p in pending]:
                    pending.append((name, d, meta, ds))
                continue
            (blk["exc"] if pat.startswith("!") else blk["inc"]).append(pat.lstrip("!"))

    assigned: "OrderedDict[str, str]" = OrderedDict()
    empty = {k: [] for k in blocks}
    for name, b in blocks.items():
        excl = set()
        for pat in b["exc"]:
            excl.update(glob.glob(str(root / pat), recursive=True))
        for pat in b["inc"]:
            hits = [p for p in glob.glob(str(root / pat), recursive=True)
                    if p not in excl and os.path.isfile(p) and not os.path.islink(p)]
            if not hits:
                empty[name].append(pat)
            for p in sorted(hits):
                rel = os.path.relpath(p, root)
                if any(s in rel.split("/") for s in SKIP_NAMES) or rel.endswith(".lock") or rel == "manifests/deposit_manifest.tsv":
                    continue
                assigned.setdefault(rel, name)

    cache = load_cache([a.out, OLD])
    rows, n_hashed, n_cached = [], 0, 0
    for rel, name in assigned.items():
        p = root / rel
        st = p.stat()
        mt = mtime_iso(st)
        h, status = "", ""
        if alive and rel in LIVE_FILES:
            status = "pending: search running (file still being written)"
        elif a.sizes_only:
            status = "not hashed (--sizes-only)"
        elif st.st_size > LARGE and not a.hash_large:
            c = cache.get((rel, str(st.st_size), mt))
            h, status = (c, "cached") if c else ("", "pending: > 500 MB, hash at upload (--hash-large)")
        else:
            c = cache.get((rel, str(st.st_size), mt))
            if c:
                h, status = c, "cached"
                n_cached += 1
            else:
                h, status = sha256(p), "hashed"
                n_hashed += 1
        m = blocks[name]["meta"]
        rows.append({"record": m["record"], "record_doi": "TODO(owner)", "block": name, "deposit": m["deposit"], "path": rel,
                     "bytes": str(st.st_size), "sha256": h, "sha256_status": status, "mtime_iso": mt,
                     "licence": m["licence"], "regenerable": m["regenerable"], "source_stage": m["source_stage"],
                     "note": m["note"]})
    for name, d, m, ds in pending:
        status = "pending: search running" if alive and (root / f"data/search/{ds}_c50").exists() else "pending: not started"
        rows.append({"record": m["record"], "record_doi": "TODO(owner)", "block": name, "deposit": m["deposit"], "path": d,
                     "bytes": "", "sha256": "", "sha256_status": status, "mtime_iso": "", "licence": m["licence"],
                     "regenerable": m["regenerable"], "source_stage": m["source_stage"],
                     "note": f"{ds}: no data/search/{ds}.done yet; re-run this script after the driver finishes"})
    order = {n: i for i, n in enumerate(blocks)}
    rows.sort(key=lambda r: (r["record"], order.get(r["block"], 999), r["path"]))

    a.out.parent.mkdir(parents=True, exist_ok=True)
    with open(a.out, "w", encoding="utf-8") as fh:
        fh.write("\t".join(COLS) + "\n")
        for r in rows:
            fh.write("\t".join(r[c] for c in COLS) + "\n")

    summ = ["record\tblock\tdeposit\tn_files\tbytes\tGB\tn_sha256\tn_pending\tpatterns_without_files"]
    tot_b = tot_n = 0
    for name, b in blocks.items():
        rr = [r for r in rows if r["block"] == name]
        if not rr and not b["inc"]:
            continue
        by = sum(int(r["bytes"] or 0) for r in rr)
        nf = sum(1 for r in rr if r["bytes"])
        tot_b += by
        tot_n += nf
        summ.append(f"{b['meta']['record']}\t{name}\t{b['meta']['deposit']}\t{nf}\t{by}\t{by / 1e9:.3f}\t"
                    f"{sum(1 for r in rr if r['sha256'])}\t{sum(1 for r in rr if r['sha256_status'].startswith('pending'))}\t"
                    f"{';'.join(empty.get(name, []))}")
    summ.append(f"TOTAL\t\t\t{tot_n}\t{tot_b}\t{tot_b / 1e9:.3f}\t{sum(1 for r in rows if r['sha256'])}\t"
                f"{sum(1 for r in rows if r['sha256_status'].startswith('pending'))}\t")
    text = "\n".join(summ) + "\n"
    if a.summary_out:
        a.summary_out.write_text(text)
    print(text)
    print(f"{len(rows)} rows ({n_hashed} hashed now, {n_cached} from cache) -> "
          f"{a.out.relative_to(REPO) if a.out.is_relative_to(REPO) else a.out}; driver alive: {alive}; "
          f"done: {', '.join(k for k, v in done.items() if v) or 'none'}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
