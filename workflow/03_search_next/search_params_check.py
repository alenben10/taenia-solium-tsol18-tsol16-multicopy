#!/usr/bin/env python3
"""Field-by-field identity of translated-search runs (run.params + logs/versions.txt of run_translated_search.sh).

Two uses (both read-only on the search directories; the only file written is --out):

  # (1) the four production assemblies: "four assemblies under one search" (one script, one library, one parameter set)
  search_params_check.py assemblies --search-root data/search --datasets tsol_wbps tsol_mex tsol_hua tsol_pun \
      --out results/loci_next/search_params_check.tsv
  # (2) proof that a control run used EXACTLY the production parameters (negative control, S3-08)
  search_params_check.py identity --reference data/search/tsol_wbps_c50 --run <ctrl>_c50 \
      --reference data/search/tsol_wbps_self --run <ctrl>_self --out negctrl_params_identity.tsv

Fields compared
  run.params (every line; result-affecting parameters + input checksums, hashed by the search script itself):
    ALLOWED to differ:  dataset (the run id), genome_sha256 (the genome is the thing that differs)
    MUST be identical:  everything else -- target DB index/FASTA sha256 and size, mmseqs version (commit), gpu, evalue,
                        pass-1 cap, saturation rule, pass 2, ORF/prefilter/alignment parameters, output columns
  logs/versions.txt (provenance written at every (re)start of the search script; the LAST block is compared):
    MUST be identical:  script_sha256 (the search script itself), tools_sha256 (lib/search_tools.py), the mmseqs
                        binary path and sha256, threads (THREADS=12 in production), keep_work
    informational:      python version, bash/kernel, host, git commit, dirty-file count, genome/target paths
  The library and self-set searches are compared within their own group (c50 vs c50, self vs self).
A field missing in one run but present in the reference counts as a difference. Exit status: 0 = identical up to the
allowed fields, 1 = at least one difference (rows with status DIFFERS), 2 = usage / missing files.
"""
from __future__ import annotations

import argparse
import csv
import re
import sys
from pathlib import Path

sys.dont_write_bytecode = True

ALLOWED_PARAMS = {"dataset", "genome_sha256"}
VERSION_MUST = ("script_sha256", "tools_sha256", "mmseqs", "mmseqs_version", "mmseqs_sha256", "threads", "keep_work")
VERSION_INFO = ("python", "bash", "kernel", "host", "user", "git_commit", "dirty_files_in_03_search", "genome",
                "genome_sha256_versions", "target_db", "target_db_n")


def read_params(d: Path) -> dict:
    p = d / "run.params"
    if not p.exists():
        raise FileNotFoundError(p)
    out = {}
    for ln in p.read_text().splitlines():
        if "=" in ln:
            k, v = ln.split("=", 1)
            out[k] = v
    return out


def read_versions(d: Path) -> dict:
    """last provenance block of logs/versions.txt -> flat dict"""
    p = d / "logs" / "versions.txt"
    if not p.exists():
        return {}
    blocks, cur = [], []
    for ln in p.read_text().splitlines():
        if ln.startswith("### "):
            if cur:
                blocks.append(cur)
            cur = [ln]
        elif cur:
            cur.append(ln)
    if cur:
        blocks.append(cur)
    if not blocks:
        return {}
    b = blocks[-1]
    out = {}
    for ln in b[1:]:
        if ln.startswith("mmseqs="):
            m = re.match(r"mmseqs=(\S+) version=(\S+) sha256=(\S+)", ln)
            if m:
                out.update(mmseqs=m.group(1), mmseqs_version=m.group(2), mmseqs_sha256=m.group(3))
            continue
        if ln.startswith("python="):
            out["python"] = ln.split(" ", 1)[1] if " " in ln else ln
            continue
        if ln.startswith("genome="):
            m = re.match(r"genome=(\S+) sha256=(\S+)", ln)
            if m:
                out.update(genome=m.group(1), genome_sha256_versions=m.group(2))
            continue
        if ln.startswith("target_db="):
            m = re.match(r"target_db=(\S+) n=(\S+)", ln)
            if m:
                out.update(target_db=m.group(1), target_db_n=m.group(2))
            continue
        for tok in ln.split():
            if "=" in tok:
                k, v = tok.split("=", 1)
                out[k] = v
    return out


def compare(groups: list[tuple[str, Path, list[Path]]]) -> list[dict]:
    """groups: (label, reference_dir, [other dirs]) -> rows"""
    rows = []
    for label, ref, others in groups:
        rp, rv = read_params(ref), read_versions(ref)
        runs = [(o, read_params(o), read_versions(o)) for o in others]
        keys = list(dict.fromkeys(list(rp) + [k for _, p, _ in runs for k in p]))
        for k in keys:
            vals = [rp.get(k, "MISSING")] + [p.get(k, "MISSING") for _, p, _ in runs]
            same = len(set(vals)) == 1
            if same:
                st = "identical"
            elif k in ALLOWED_PARAMS and "MISSING" not in vals:
                st = "allowed_to_differ"
            else:
                st = "DIFFERS"
            rows.append(dict(group=label, source="run.params", field=k, status=st, reference=str(ref),
                             reference_value=vals[0], runs=";".join(str(o) for o, _, _ in runs),
                             run_values=";".join(vals[1:])))
        for k in VERSION_MUST + VERSION_INFO:
            vals = [rv.get(k, "MISSING")] + [v.get(k, "MISSING") for _, _, v in runs]
            if all(x == "MISSING" for x in vals):
                continue
            same = len(set(vals)) == 1
            st = "identical" if same else ("DIFFERS" if k in VERSION_MUST else "informational_differs")
            rows.append(dict(group=label, source="logs/versions.txt", field=k, status=st, reference=str(ref),
                             reference_value=vals[0], runs=";".join(str(o) for o, _, _ in runs),
                             run_values=";".join(vals[1:])))
    return rows


REPO = Path(__file__).resolve().parents[2]


def portable(v) -> str:
    """no machine path in the written record (guard tests/v2/test_repo_paths.py): repository paths relative to the
    repository root, the home directory as '~'. Applied only when writing; every comparison uses the raw values."""
    s = str(v)
    for root in {str(REPO), str(Path(str(REPO)).absolute())}:
        s = s.replace(root + "/", "").replace(root, ".")
    return s.replace(str(Path.home()) + "/", "~/")


def write(rows, out: Path, summary: list[dict]):
    out.parent.mkdir(parents=True, exist_ok=True)
    cols = ["group", "source", "field", "status", "reference", "reference_value", "runs", "run_values"]
    tmp = out.with_name(out.name + ".tmp")
    with open(tmp, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=cols, delimiter="\t", lineterminator="\n")
        w.writeheader()
        for r in summary + rows:
            w.writerow({c: portable(r.get(c, "")) for c in cols})
    tmp.replace(out)


def verdict(rows, what):
    bad = [r for r in rows if r["status"] == "DIFFERS"]
    must = [r for r in rows if r["status"] in ("identical", "allowed_to_differ", "DIFFERS")]
    return dict(group="ALL", source="verdict", field=what, status="DIFFERS" if bad else "identical",
                reference="", reference_value=f"{len(must) - len(bad)} of {len(must)} compared fields identical or "
                                              f"allowed (dataset id, genome sha256)",
                runs="", run_values=";".join(f"{r['group']}:{r['field']}" for r in bad)), bad


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)
    a1 = sub.add_parser("assemblies")
    a1.add_argument("--search-root", required=True)
    a1.add_argument("--datasets", nargs="+", required=True)
    a1.add_argument("--libs", nargs="+", default=["c50", "self"])
    a1.add_argument("--out", required=True)
    a2 = sub.add_parser("identity")
    a2.add_argument("--reference", action="append", required=True, help="production search dir (repeatable)")
    a2.add_argument("--run", action="append", required=True, help="control search dir, paired with --reference")
    a2.add_argument("--out", required=True)
    a = ap.parse_args(argv)
    try:
        if a.cmd == "assemblies":
            root = Path(a.search_root)
            groups = []
            for lib in a.libs:
                dirs = [root / f"{d}_{lib}" for d in a.datasets]
                groups.append((lib, dirs[0], dirs[1:]))
            rows = compare(groups)
            v, bad = verdict(rows, "four assemblies under one search script, one library, one parameter set")
            lib_rows = []
            for lib in a.libs:
                p0 = read_params(root / f"{a.datasets[0]}_{lib}")
                lib_rows.append(dict(group=lib, source="summary", field="target_db", status=v["status"],
                                     reference=str(root / f"{a.datasets[0]}_{lib}"),
                                     reference_value=f"index_sha256={p0.get('target_db_index_sha256')} "
                                                     f"fasta_sha256={p0.get('target_db_fasta_sha256')} "
                                                     f"n={p0.get('target_db_n_sequences')}",
                                     runs=",".join(a.datasets), run_values=""))
            write(rows, Path(a.out), [v] + lib_rows)
        else:
            if len(a.reference) != len(a.run):
                print("--reference and --run must be paired", file=sys.stderr)
                return 2
            groups = [(Path(r).name.rsplit("_", 1)[-1], Path(r), [Path(x)]) for r, x in zip(a.reference, a.run)]
            rows = compare(groups)
            v, bad = verdict(rows, "control search parameters identical to production (up to dataset id and genome)")
            write(rows, Path(a.out), [v])
    except FileNotFoundError as e:
        print(f"missing: {e}", file=sys.stderr)
        return 2
    print(f"{v['status']}: {v['reference_value']}" + (f"; DIFFERS: {v['run_values']}" if bad else ""))
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main())
