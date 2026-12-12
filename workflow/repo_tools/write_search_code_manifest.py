#!/usr/bin/env python3
"""Pin the running production search (workflow/07_run/run_all_genomes.sh) to exact code and inputs (R3-01).

The driver logs `git=d812e27`, a commit that contains none of workflow/. This script writes one row per file
with sha256, size and mtime for
  * every file under workflow/03_search, workflow/04_loci, workflow/07_run and config/ (no __pycache__),
  * the driver's library, genome, annotation, mitochondrial-reference and target-DB inputs,
  * the mmseqs binary and the Python interpreter of the `adhesome` environment,
and compares each with the hashes the run recorded itself (data/search/*/run.params, */logs/versions.txt,
data/search/targetdb/*.manifest.tsv) and with manifests/data_manifest.tsv (module 01).

Read-only on everything except the output TSV. Never imports code from the driver's directories.

    python -B workflow/repo_tools/write_search_code_manifest.py            # (re)write manifests/search_code_manifest.tsv
    python -B workflow/repo_tools/write_search_code_manifest.py --check    # compare tree with manifest; exit 1 on drift
    python -B workflow/repo_tools/write_search_code_manifest.py --check --code-only   # only the code/config rows (fast)
"""
from __future__ import annotations

import argparse
import csv
import datetime as dt
import hashlib
import os
import re
import subprocess
import sys
from pathlib import Path

sys.dont_write_bytecode = True

REPO = Path(__file__).resolve().parents[2]
OUT = REPO / "manifests" / "search_code_manifest.tsv"
CODE_DIRS = ["workflow/03_search", "workflow/04_loci", "workflow/07_run", "config"]
# git-ignored machine configuration (config/paths.README.md): never fingerprinted, never reported as NEW
NOT_FINGERPRINTED = {"config/paths.local.yml"}
# Production tool paths, resolved through config/paths.yml (env ADHESOME_<KEY> > config/paths.local.yml > PATH;
# workflow/lib/adhesome_paths.py). They must resolve to the binaries the driver ran (tool_mmseqs = the MMSEQS GPU
# build, conda_base = the conda prefix of env `adhesome`), otherwise --check reports the tool rows as different.
# (Hand-corrected after rewrite_abs_paths.py, 2026-12-12: its generic rule would have fallen back to the CPU
# `mmseqs` on PATH and to $CONDA_EXE.)
sys.path.insert(0, str(REPO / "workflow" / "lib"))
import adhesome_paths as _ap  # noqa: E402

MMSEQS = _ap.tool("mmseqs", required=False) or "mmseqs"
_CONDA_BASE = (_ap.get("conda_base") or
               (os.path.dirname(os.path.dirname(os.environ["CONDA_EXE"])) if os.environ.get("CONDA_EXE") else ""))
PYTHON = os.path.join(_CONDA_BASE, "envs", _ap.get("env_adhesome") or "adhesome", "bin", "python")

# inputs named in run_all_genomes.sh (LIB_TAG=c50) and in its README
INPUTS = [
    ("data/library/clusters/library_c50.fasta.gz", "input_library", "source FASTA of target DB library_c50"),
    ("data/library/clusters/library_c50_members.tsv.gz", "input_library", "c50 cluster membership (provenance of the representatives)"),
    ("data/library/library_metadata.tsv.gz", "input_library", "META_MAIN, read by hsp_to_loci.py"),
    ("data/library/self_set.fasta", "input_library", "source FASTA of target DB self_set"),
    ("data/library/self_set_metadata.tsv", "input_library", "META_SELF, read by hsp_to_loci.py"),
    ("data/genomes/raw/wbps/taenia_solium.PRJNA170813.WBPS19.genomic.fa.gz", "input_genome", "tsol_wbps"),
    ("data/genomes/tsol_mex.GCA_001870725.1.fcs_clean.fna.gz", "input_genome", "tsol_mex"),
    ("data/genomes/tsol_hua.GCA_002082475.1.fcs_clean.fna.gz", "input_genome", "tsol_hua"),
    ("data/genomes/tsol_pun.GCA_002221735.1.fcs_clean.fna.gz", "input_genome", "tsol_pun"),
    ("data/annotation/raw/wbps/taenia_solium.PRJNA170813/taenia_solium.PRJNA170813.WBPS19.annotations.gff3.gz",
     "input_annotation", "GFF3 for tsol_wbps (annotate_loci.py)"),
    ("data/annotation/raw/ncbi/GCA_001870725.1/GCA_001870725.1_MEX_genome_complete.1-6-13_genomic.gff.gz",
     "input_annotation", "GFF for tsol_mex (annotate_loci.py)"),
    ("data/search/ref/NC_004022.1.fasta", "input_reference", "MITO_REF (identify_mito_contigs.py)"),
]
TARGETDB_SUFFIXES = ["", ".dbtype", ".index", ".lookup", "_h", "_h.dbtype", "_h.index", ".source",
                     ".manifest.tsv", ".build.log", ".done"]
TARGETDBS = ["data/search/targetdb/library_c50", "data/search/targetdb/self_set"]

NOT_READ = {"data/library/clusters/library_c50_members.tsv.gz"}

# which driver step executes / reads which code file (static reading of run_all_genomes.sh and
# run_translated_search.sh); everything else under the code dirs is not executed by the driver
DRIVER_USE = {
    "workflow/07_run/run_all_genomes.sh": "yes: the driver itself; whole body is inside main(), parsed once by bash at start",
    "workflow/03_search/identify_mito_contigs.py": "yes: step mito, once per dataset (python -I)",
    "workflow/03_search/run_translated_search.sh": "yes: steps search and self, invoked anew per dataset and target DB",
    "workflow/03_search/lib/common.sh": "yes: sourced by run_translated_search.sh at each invocation",
    "workflow/03_search/lib/search_tools.py": "yes: called by run_translated_search.sh (hash, chunk-stats, select, report)",
    "workflow/04_loci/hsp_to_loci.py": "yes: step loci, once per dataset (python, no -B)",
    "workflow/04_loci/loci_lib.py": "yes: imported by hsp_to_loci.py and annotate_loci.py",
    "workflow/04_loci/annotate_loci.py": "yes: step annot, tsol_wbps and tsol_mex only",
}


def sha256(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for blk in iter(lambda: fh.read(1 << 20), b""):
            h.update(blk)
    return h.hexdigest()


def sha256_concat(paths) -> str:
    h = hashlib.sha256()
    for p in paths:
        with open(p, "rb") as fh:
            for blk in iter(lambda: fh.read(1 << 20), b""):
                h.update(blk)
    return h.hexdigest()


def iso(ts: float) -> str:
    return dt.datetime.fromtimestamp(ts).astimezone().isoformat(timespec="seconds")


def driver_start() -> dt.datetime | None:
    log = REPO / "data" / "search" / "driver.log"
    if not log.exists():
        return None
    for line in log.read_text().splitlines():
        m = re.match(r"\[(\S+)\] driver start", line)
        if m:
            return dt.datetime.strptime(m.group(1), "%Y-%m-%dT%H:%M:%S%z")
    return None


def rel(p: Path) -> str:
    try:
        return str(p.resolve().relative_to(REPO)) if not p.is_symlink() else str(p.relative_to(REPO))
    except ValueError:
        return str(p)


def kv_file(path: Path) -> dict:
    out = {}
    if path.exists():
        for line in path.read_text().splitlines():
            if "=" in line and not line.startswith("#"):
                k, v = line.split("=", 1)
                out[k.strip()] = v.strip()
    return out


def tsv_kv(path: Path) -> dict:
    out = {}
    if path.exists():
        for row in csv.reader(open(path), delimiter="\t"):
            if len(row) >= 2 and row[0] != "key":
                out[row[0]] = row[1]
    return out


def run_records():
    """{abs_path_str: [(source, key, sha256), ...]} from the run's own records."""
    rec: dict[str, list] = {}

    def add(path, source, key, value):
        if value and re.fullmatch(r"[0-9a-f]{64}", value):
            rec.setdefault(str(Path(path).resolve()), []).append((source, key, value))

    sroot = REPO / "data" / "search"
    for tdb in sorted((sroot / "targetdb").glob("*.manifest.tsv")):
        m = tsv_kv(tdb)
        src = rel(tdb)
        if "fasta_path" in m:
            add(m["fasta_path"], src, "fasta_sha256", m.get("fasta_sha256"))
        prefix = m.get("db_prefix", str(tdb)[: -len(".manifest.tsv")])
        add(prefix + ".index", src, "db_index_sha256", m.get("db_index_sha256"))
        add(prefix + ".lookup", src, "db_lookup_sha256", m.get("db_lookup_sha256"))
        if "mmseqs_path" in m:
            add(m["mmseqs_path"], src, "mmseqs_sha256", m.get("mmseqs_sha256"))
    for rp in sorted(sroot.glob("*/run.params")):
        d = rp.parent
        params, paths = kv_file(rp), kv_file(d / "run.paths")
        src = rel(rp)
        if "genome_path" in paths:
            add(paths["genome_path"], src, "genome_sha256", params.get("genome_sha256"))
        if "target_db_prefix" in paths:
            pre = paths["target_db_prefix"]
            m = tsv_kv(Path(pre + ".manifest.tsv"))
            if "fasta_path" in m:
                add(m["fasta_path"], src, "target_db_fasta_sha256", params.get("target_db_fasta_sha256"))
            # composite: search_tools.py hash <prefix>.index <prefix>.dbtype <prefix>.lookup
            rec.setdefault(str(Path(pre + ".index").resolve()), []).append(
                (src, "target_db_index_sha256(index+dbtype+lookup)", params.get("target_db_index_sha256", "")))
        vt = d / "logs" / "versions.txt"
        if vt.exists():
            for line in vt.read_text().splitlines():
                for key, target in (("script_sha256", "workflow/03_search/run_translated_search.sh"),
                                    ("tools_sha256", "workflow/03_search/lib/search_tools.py")):
                    m2 = re.search(key + r"=([0-9a-f]{64})", line)
                    if m2:
                        add(REPO / target, rel(vt), key, m2.group(1))
                m3 = re.match(r"mmseqs=(\S+) .*sha256=([0-9a-f]{64})", line)
                if m3:
                    add(m3.group(1), rel(vt), "mmseqs sha256", m3.group(2))
    return rec


def data_manifest():
    out = {}
    p = REPO / "manifests" / "data_manifest.tsv"
    if p.exists():
        for row in csv.DictReader(open(p), delimiter="\t"):
            if row.get("sha256"):
                out[str((REPO / row["local_path"]).resolve())] = row["sha256"]
    return out


def collect_files():
    rows = []
    for d in CODE_DIRS:
        for p in sorted((REPO / d).rglob("*")):
            if p.is_dir() or "__pycache__" in p.parts or rel(p) in NOT_FINGERPRINTED:
                continue
            r = rel(p)
            if r.startswith("config/"):
                cat = "config"
            elif p.suffix == ".md":
                cat = "doc"
            elif r in DRIVER_USE:
                cat = "driver_code"
            else:
                cat = "workflow_code"
            rows.append((p, cat, ""))
    for path, cat, note in INPUTS:
        rows.append((REPO / path, cat, note))
    for pre in TARGETDBS:
        for suf in TARGETDB_SUFFIXES:
            p = REPO / (pre + suf)
            if p.exists():
                cat = "targetdb_manifest" if suf == ".manifest.tsv" else "targetdb"
                rows.append((p, cat, "target DB read by every search step" if suf in ("", "_h", ".index", ".lookup", ".dbtype") else ""))
    rows.append((Path(MMSEQS), "tool_binary", ""))
    rows.append((Path(PYTHON), "tool_binary", "PY of run_all_genomes.sh (conda env adhesome)"))
    return rows


def tool_note(path: Path) -> str:
    try:
        if path == Path(MMSEQS):
            v = subprocess.run([MMSEQS, "version"], capture_output=True, text=True, timeout=30).stdout.strip()
            return f"symlink -> {os.path.realpath(MMSEQS)}; mmseqs version {v}"
        if path == Path(PYTHON):
            v = subprocess.run([PYTHON, "-I", "-c",
                                "import sys,importlib.metadata as m;print(sys.version.split()[0],"
                                "'numpy',m.version('numpy'),'pandas',m.version('pandas'))"],
                               capture_output=True, text=True, timeout=60).stdout.strip()
            return f"symlink -> {os.path.realpath(PYTHON)}; python {v}" if path.is_symlink() else f"python {v}"
    except Exception as e:  # noqa: BLE001
        return f"version query failed: {e}"
    return ""


COLS = ["path", "category", "bytes", "mtime_iso", "sha256", "modified_after_driver_start", "executed_by_driver",
        "matches_run_record", "run_record", "matches_data_manifest", "note"]


def build(start):
    rec, dman = run_records(), data_manifest()
    out = []
    for p, cat, note in collect_files():
        if not p.exists():
            out.append({"path": rel(p), "category": cat, "bytes": "", "mtime_iso": "", "sha256": "MISSING",
                        "modified_after_driver_start": "", "executed_by_driver": "", "matches_run_record": "",
                        "run_record": "", "matches_data_manifest": "", "note": "file missing"})
            continue
        st = p.stat()  # follows symlinks
        h = sha256(p)
        key = str(p.resolve())
        checks, srcs = [], []
        for src, k, v in rec.get(key, []):
            if k.startswith("target_db_index_sha256"):
                pre = str(p)[: -len(".index")]
                parts = [Path(pre + s) for s in (".index", ".dbtype", ".lookup")]
                got = sha256_concat(parts) if all(x.exists() for x in parts) else ""
            else:
                got = h
            checks.append(got == v)
            srcs.append(f"{src}:{k}={'match' if got == v else 'MISMATCH(' + v[:12] + ')'}")
        mrr = "na" if not checks else ("yes" if all(checks) else "NO")
        dm = dman.get(key)
        mdm = "na" if dm is None else ("yes" if dm == h else "NO")
        after = ""
        if start is not None:
            after = "yes" if st.st_mtime > start.timestamp() else "no"
        r = rel(p)
        exe = DRIVER_USE.get(r, "no" if r.startswith(("workflow/", "config/")) else "read as input")
        if r in NOT_READ or r.endswith((".build.log", ".source")):
            exe = "no (provenance only)"
        elif r.endswith(".manifest.tsv"):
            exe = "read (fasta_sha256 copied into run.params)"
        elif r.endswith(".done"):
            exe = "existence checked at driver start"
        if cat == "tool_binary":
            exe = "yes"
            note = "; ".join(x for x in (note, tool_note(p)) if x)
        out.append({"path": r, "category": cat, "bytes": st.st_size, "mtime_iso": iso(st.st_mtime), "sha256": h,
                    "modified_after_driver_start": after, "executed_by_driver": exe, "matches_run_record": mrr,
                    "run_record": "; ".join(srcs), "matches_data_manifest": mdm, "note": note})
    return out


def check(code_only: bool) -> int:
    if not OUT.exists():
        print(f"no manifest at {OUT}", file=sys.stderr)
        return 2
    rows = list(csv.DictReader(open(OUT), delimiter="\t"))
    drift, n = [], 0
    listed = set()
    for r in rows:
        listed.add(r["path"])
        if code_only and r["category"] not in ("driver_code", "workflow_code", "doc", "config"):
            continue
        p = Path(r["path"]) if r["path"].startswith("/") else REPO / r["path"]
        n += 1
        tag = f"{r['category']}; executed_by_driver={r['executed_by_driver']}"
        if not p.exists():
            drift.append(f"MISSING\t{r['path']}\t{tag}")
            continue
        if str(p.stat().st_size) != r["bytes"] or sha256(p) != r["sha256"]:
            drift.append(f"CHANGED\t{r['path']}\t{r['sha256'][:12]} -> {sha256(p)[:12]}\t{tag}")
    for d in CODE_DIRS:
        for p in sorted((REPO / d).rglob("*")):
            if p.is_file() and "__pycache__" not in p.parts and rel(p) not in listed and rel(p) not in NOT_FINGERPRINTED:
                drift.append(f"NEW\t{rel(p)}")
    n_drv = sum(("executed_by_driver=yes" in d) or ("read as input" in d) for d in drift)
    print(f"checked {n} of {len(rows)} manifest rows against the tree ({'code/config only' if code_only else 'all'}); "
          f"{len(drift)} difference(s), {n_drv} in files the driver executes or reads")
    for d in drift:
        print(d)
    return 1 if drift else 0


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--check", action="store_true", help="compare the tree with the manifest; exit 1 on drift")
    ap.add_argument("--code-only", action="store_true", help="with --check: only code/config rows")
    ap.add_argument("--out", default=str(OUT))
    a = ap.parse_args()
    if a.check:
        sys.exit(check(a.code_only))
    start = driver_start()
    rows = build(start)
    tmp = Path(a.out + ".tmp")
    with open(tmp, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=COLS, delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
    tmp.replace(a.out)
    n_rr = sum(r["matches_run_record"] == "yes" for r in rows)
    bad = [r["path"] for r in rows if r["matches_run_record"] == "NO" or r["matches_data_manifest"] == "NO"]
    late = [r["path"] for r in rows if r["modified_after_driver_start"] == "yes"]
    print(f"wrote {a.out}: {len(rows)} rows; driver start {start.isoformat() if start else 'unknown'}; "
          f"{n_rr} rows match a hash recorded by the run; mismatches: {bad or 'none'}; "
          f"modified after driver start: {late or 'none'}")


if __name__ == "__main__":
    main()
