#!/usr/bin/env python3
"""Audit of machine-specific absolute paths in everything a commit would contain (S3-23 / R3-02; round 2).

Scope: `git ls-files -co --exclude-standard` (tracked + commit candidates) except the driver-protected directories
workflow/03_search, workflow/04_loci, workflow/07_run and the run directories data/search, data/loci (their rewrite
waits for the end of the production run: docs/REPRODUCE.md). Text files only (no NUL byte, <= 20 MB, not .gz).

Patterns are derived at run time from THIS machine, so no machine path is written here: the repository root, the
home directory, the conda prefix (of $CONDA_EXE), the user name under /home, /Users, /media, /mnt, /run/media, and
session scratch directories (/tmp/claude-<uid>). Every hit is classified (code / config / documentation / log or
provenance record / manifest column / review record / pattern definition) and checked against the documented
exceptions in manifests/repo_abs_paths_exceptions.tsv (fnmatch pattern on the repo-relative path, class, maximum
number of hit lines per file or `*`, reason, action). A hit outside the exceptions fails --check and the default test
tests/v2/test_repo_paths.py::test_no_new_machine_paths.

    python -B workflow/repo_tools/abs_path_audit.py --check                    # exit 1 on a hit outside the exceptions
    python -B workflow/repo_tools/abs_path_audit.py --write                    # manifests/repo_abs_paths_{inventory,counts}.tsv
    python -B workflow/repo_tools/abs_path_audit.py --root DIR --files-from LIST --counts-only   # another tree
The inventory masks every machine path (<REPO>, <MOUNT>, ~, <CONDA>, <SCRATCH>), so it contains none itself.
"""
from __future__ import annotations

import argparse
import csv
import fnmatch
import getpass
import os
import re
import subprocess
import sys
from collections import Counter, defaultdict
from pathlib import Path

sys.dont_write_bytecode = True
REPO = Path(__file__).resolve().parents[2]
EXCEPTIONS = REPO / "manifests" / "repo_abs_paths_exceptions.tsv"
OUT_INV = REPO / "manifests" / "repo_abs_paths_inventory.tsv"
OUT_CNT = REPO / "manifests" / "repo_abs_paths_counts.tsv"
EXCLUDED = ("workflow/03_search/", "workflow/04_loci/", "workflow/07_run/", "data/search/", "data/loci/")
MAX_BYTES = 20_000_000
CODE_SUFFIX = {".py", ".sh", ".R", ".r", ".bash", ".mk", ".pl", ".awk"}
CONFIG_SUFFIX = {".yml", ".yaml", ".json", ".toml", ".ini", ".cfg", ".example", ".tsv"}
DOC_SUFFIX = {".md", ".txt", ".rst", ".cff", ".html", ".ipynb"}


def machine_patterns(root: Path) -> list[tuple[str, str]]:
    """(regex, mask) pairs, most specific first; derived from this machine."""
    pats = []
    try:
        user = getpass.getuser()
    except Exception:  # noqa: BLE001
        user = os.environ.get("USER", "")
    home = str(Path.home())
    conda = os.path.dirname(os.path.dirname(os.environ["CONDA_EXE"])) if os.environ.get("CONDA_EXE") else ""
    for p, mask in ((str(root.resolve()), "<REPO>"), (str(REPO), "<REPO>"), (conda, "<CONDA>"), (home, "~")):
        if p and len(p) >= 8 and p != "/":
            pats.append((re.escape(p) + r"(?![\w.-])", mask))
    if user and len(user) >= 3:
        pats.append((r"/(?:media|mnt|run/media)/" + re.escape(user) + r"/[0-9A-Fa-f-]{8,}", "<MOUNT>"))
        pats.append((r"/(?:home|Users|media|mnt|run/media|scratch)/" + re.escape(user) + r"(?![\w.-])", "~"))
    pats.append((r"/tmp/claude-\d+(?:/[^\s'\"`)]*)?", "<SCRATCH>"))
    seen, out = set(), []
    for rx, m in pats:
        if rx not in seen:
            seen.add(rx)
            out.append((rx, m))
    return out


def any_regex(pats) -> re.Pattern:
    return re.compile("|".join(f"(?:{rx})" for rx, _ in pats))


def mask(text: str, pats) -> str:
    for rx, m in pats:
        text = re.sub(rx, m, text)
    return text


def scope(root: Path, files_from: str | None) -> list[str]:
    if files_from:
        files = [ln.strip() for ln in open(files_from) if ln.strip()]
    else:
        p = subprocess.run(["git", "-c", "core.quotepath=off", "ls-files", "-z", "-co", "--exclude-standard"],
                           cwd=root, capture_output=True, check=True)
        files = [f for f in p.stdout.decode("utf-8", "surrogateescape").split("\0") if f]
    return sorted(f for f in set(files) if not f.startswith(EXCLUDED))


def classify(rel: str, line: str) -> str:
    name = rel.rsplit("/", 1)[-1]
    suf = Path(name).suffix
    if rel.startswith("reviews/"):
        return "review record"
    if rel.startswith(("data/", "figures/logs/")) or suf == ".log" or name in ("VERSIONS.txt", "versions.txt") \
            or "sessionInfo" in name or "/work/" in rel or rel.endswith("repo_test_run.txt"):
        return "log or provenance record"
    if name.endswith(".lock.yml") and line.lstrip().startswith("prefix:"):
        return "conda export lock"
    if rel in ("workflow/repo_tools/rewrite_abs_paths.py", "tests/v2/test_repo_rewriter.py"):
        return "pattern definition"
    if rel.startswith("manifests/"):
        return "manifest column" if suf == ".tsv" else "manifest record"
    if suf in CODE_SUFFIX or name in ("Makefile", "Snakefile", "conftest.py"):
        return "code"
    if rel.startswith("config/") or suf in CONFIG_SUFFIX:
        return "config"
    if suf in DOC_SUFFIX or name.startswith(("README", "LICENSE")):
        return "documentation"
    return "other"


def read_exceptions(path: Path = EXCEPTIONS) -> list[dict]:
    if not path.is_file():
        return []
    rows = [r for r in csv.DictReader((ln for ln in open(path, newline="") if not ln.startswith("#")), delimiter="\t")]
    return [r for r in rows if r.get("pattern")]


def match_exception(rel: str, exc: list[dict]):
    for r in exc:
        if fnmatch.fnmatchcase(rel, r["pattern"]):
            return r
    return None


def audit(root: Path = REPO, files_from: str | None = None):
    """-> (hits, problems): hits = [dict(file, line, class, masked text)], problems = [str]."""
    pats = machine_patterns(root)
    rx = any_regex(pats)
    exc = read_exceptions()
    hits, per_file = [], defaultdict(int)
    for rel in scope(root, files_from):
        p = root / rel
        if rel.endswith((".gz", ".bz2", ".xz", ".zip", ".png", ".pdf", ".svg", ".jpg", ".bam")) or not p.is_file():
            continue
        try:
            if p.stat().st_size > MAX_BYTES:
                continue
            data = p.read_bytes()
        except OSError:
            continue
        if b"\0" in data[:8192]:
            continue
        text = data.decode("utf-8", "replace")
        if not rx.search(text):
            continue
        for i, line in enumerate(text.splitlines(), 1):
            if rx.search(line):
                per_file[rel] += 1
                hits.append(dict(file=rel, line=i, cls=classify(rel, line), text=mask(line.strip(), pats)[:220]))
    problems = []
    for rel, n in sorted(per_file.items()):
        e = match_exception(rel, exc)
        if e is None:
            problems.append(f"{rel}: {n} line(s) with a machine path, not a documented exception "
                            f"(manifests/repo_abs_paths_exceptions.tsv)")
        elif e["max"] != "*" and n > int(e["max"]):
            problems.append(f"{rel}: {n} line(s) with a machine path, exception allows {e['max']} ({e['class']})")
    for h in hits:
        e = match_exception(h["file"], exc)
        h["exception"] = e["class"] if e else "NONE"
        h["action"] = e["action"] if e else "rewrite"
    return hits, problems


def counts(hits) -> list[dict]:
    by = defaultdict(lambda: [0, set()])
    for h in hits:
        k = (h["cls"], h["exception"])
        by[k][0] += 1
        by[k][1].add(h["file"])
    return [dict(cls=c, exception=e, lines=n, files=len(fs)) for (c, e), (n, fs) in sorted(by.items())]


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--root", type=Path, default=REPO)
    ap.add_argument("--files-from", default=None, help="list of repo-relative files instead of git ls-files")
    ap.add_argument("--check", action="store_true", help="exit 1 on a machine path outside the exceptions")
    ap.add_argument("--write", action="store_true", help="write manifests/repo_abs_paths_{inventory,counts}.tsv")
    ap.add_argument("--counts-only", action="store_true", help="print the counts table only")
    ap.add_argument("--label", default="", help="text for the counts header (e.g. 'before', 'after')")
    ap.add_argument("--before-root", type=Path, default=None, help="with --write: a copy of the tree before the rewrite")
    ap.add_argument("--before-files", default=None, help="with --before-root: its file list (git ls-files -co then)")
    ap.add_argument("--before-label", default="before", help="text describing the before state (counts header)")
    a = ap.parse_args(argv)
    hits, problems = audit(a.root.resolve(), a.files_from)
    cnt = counts(hits)
    tot = Counter(h["cls"] for h in hits)
    print(f"# machine paths {a.label}: {len(hits)} line(s) in {len({h['file'] for h in hits})} file(s); by class: "
          + ", ".join(f"{k} {v}" for k, v in sorted(tot.items())))
    print("class\texception\tlines\tfiles")
    for r in cnt:
        print(f"{r['cls']}\t{r['exception']}\t{r['lines']}\t{r['files']}")
    if a.write:
        with open(OUT_INV, "w", newline="") as fh:
            fh.write("file\tline\tclass\texception\taction\ttext_masked\n")
            for h in hits:
                fh.write(f"{h['file']}\t{h['line']}\t{h['cls']}\t{h['exception']}\t{h['action']}\t"
                         f"{h['text'].replace(chr(9), ' ')}\n")
        before = {}
        if a.before_root:
            bh, _ = audit(a.before_root.resolve(), a.before_files)
            for h in bh:
                before.setdefault(h["cls"], [0, set()])
                before[h["cls"]][0] += 1
                before[h["cls"]][1].add(h["file"])
        with open(OUT_CNT, "w", newline="") as fh:
            fh.write("# machine-specific absolute paths per class (workflow/repo_tools/abs_path_audit.py --write; scope: "
                     "tracked + commit candidates, without workflow/03_search|04_loci|07_run and data/search|loci). "
                     "Rows with exception NONE must be 0 (tests/v2/test_repo_paths.py).\n")
            if before:
                fh.write(f"# before = {a.before_label}; per class: " + "; ".join(
                    f"{c} {n} lines / {len(fs)} files" for c, (n, fs) in sorted(before.items())) +
                    f"; total {sum(n for n, _ in before.values())} lines\n")
            fh.write(f"# after = {a.label or 'this run'}; total {len(hits)} lines in {len({h['file'] for h in hits})} files\n")
            fh.write("class\texception\tlines\tfiles\n")
            for r in cnt:
                fh.write(f"{r['cls']}\t{r['exception']}\t{r['lines']}\t{r['files']}\n")
        print(f"wrote {OUT_INV.relative_to(REPO)} ({len(hits)} rows) and {OUT_CNT.relative_to(REPO)}")
    for p in problems:
        print("PROBLEM\t" + p)
    if a.check:
        return 1 if problems else 0
    return 0


if __name__ == "__main__":
    sys.exit(main())
