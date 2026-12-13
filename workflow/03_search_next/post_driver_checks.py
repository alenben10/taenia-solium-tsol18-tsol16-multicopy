#!/usr/bin/env python3
"""Read-only verification helpers of run_post_driver.sh (each prints one line per check; exit 1 if any check fails).

  post_driver_checks.py gpu --csv <nvidia-smi --query-compute-apps=pid,process_name,used_memory csv> \
      --free-mib N --min-free-mib M [--tolerated "dorado_basecall_server gmx"]
        exit 0 ok | 15 an mmseqs process holds the GPU | 16 another, non-tolerated compute process (e.g. a structure-
        prediction job) | 18 not enough free GPU memory
  post_driver_checks.py rederive --results results/loci_next --loci-next data/loci_next --datasets tsol_hua tsol_pun
        assembly_summary row, locus_rule_id = fixed id, RULE.json code_matches_fixed_rule, positive controls and
        production saturation statistics present
  post_driver_checks.py crossasm --results results/loci_next --datasets tsol_wbps tsol_mex tsol_hua tsol_pun
        one presence matrix per assembly, one state column per other assembly, every state in the allowed set
  post_driver_checks.py summary --results results/loci_next --datasets ... [--expect 4]
        assembly_summary.tsv has exactly the expected datasets, all with the fixed locus_rule_id
"""
from __future__ import annotations

import argparse
import csv
import json
import sys
from pathlib import Path

sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
ALLOWED_STATES = {"present", "present_degraded", "absent", "not_assessable"}


def fixed_rule_id(repo: Path) -> str:
    return json.loads((repo / "workflow/04_loci_next/fixed_rule.json").read_text())["locus_rule_id"]


def read_tsv(p: Path) -> list[dict]:
    with open(p, newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def gpu(a) -> int:
    tolerated = a.tolerated.split()
    rows = []
    for ln in Path(a.csv).read_text().splitlines():
        parts = [x.strip() for x in ln.split(",")]
        if len(parts) >= 3 and parts[0]:
            rows.append(parts)
    rc = 0
    for pid, name, mem in (r[:3] for r in rows):
        base = Path(name).name
        if "mmseqs" in base:
            print(f"FAIL gpu: mmseqs process pid {pid} holds {mem} on the GPU")
            rc = rc or 15
        elif not any(t in base for t in tolerated):
            print(f"FAIL gpu: non-tolerated compute process on the GPU: pid {pid} {name} {mem} "
                  f"(structure prediction or another team's job? the operator decides; GPU_TOLERATED to accept)")
            rc = rc or 16
        else:
            print(f"ok   gpu: tolerated long-running process pid {pid} {base} {mem}")
    if a.free_mib < a.min_free_mib:
        print(f"FAIL gpu: {a.free_mib} MiB free < required {a.min_free_mib} MiB")
        rc = rc or 18
    else:
        print(f"ok   gpu: {a.free_mib} MiB free >= required {a.min_free_mib} MiB")
    return rc


def rederive(a) -> int:
    R, L = Path(a.results), Path(a.loci_next)
    rid = fixed_rule_id(REPO)
    bad = 0
    S = {r["dataset"]: r for r in read_tsv(R / "assembly_summary.tsv")} if (R / "assembly_summary.tsv").exists() else {}
    for ds in a.datasets:
        checks = []
        r = S.get(ds)
        checks.append(("assembly_summary row", r is not None))
        checks.append(("locus_rule_id fixed", bool(r) and r.get("locus_rule_id") == rid))
        rj = L / ds / "RULE.json"
        ok = False
        if rj.exists():
            j = json.loads(rj.read_text())
            ok = j.get("code_matches_fixed_rule") is True and j.get("locus_rule_id") == rid
        checks.append(("RULE.json code_matches_fixed_rule", ok))
        pc = R / ds / f"{ds}.positive_controls.tsv"
        ctl = {x["control"] for x in read_tsv(pc)} if pc.exists() else set()
        checks.append(("positive controls TSOL18/TSOL16/TSOL45/Tso31 evaluated",
                       {"TSOL18", "TSOL16", "TSOL45 family", "Tso31"} <= ctl))
        sat = R / ds / f"{ds}.saturation.tsv"
        checks.append(("production saturation statistics", sat.exists() and len(read_tsv(sat)) > 0))
        lf = R / ds / f"{ds}.loci_final.tsv"
        if lf.exists():
            with open(lf) as fh:
                hdr = fh.readline().rstrip("\n").split("\t")
                i = hdr.index("locus_rule_id") if "locus_rule_id" in hdr else None
                ids = {ln.rstrip("\n").split("\t")[i] for ln in fh} if i is not None else set()
            checks.append(("loci_final locus_rule_id column = fixed id", ids == {rid}))
        else:
            checks.append(("loci_final present", False))
        for name, ok in checks:
            print(f"{'ok  ' if ok else 'FAIL'} {ds}: {name}")
            bad += not ok
    return 1 if bad else 0


def crossasm(a) -> int:
    R = Path(a.results) / "crossasm"
    bad = 0
    for ds in a.datasets:
        p = R / f"{ds}.locus_presence_matrix.tsv"
        if not p.exists():
            print(f"FAIL {ds}: missing {p}")
            bad += 1
            continue
        rows = read_tsv(p)
        others = [o for o in a.datasets if o != ds]
        cols = [f"state__{o}" for o in others]
        miss = [c for c in cols if not rows or c not in rows[0]]
        states = {r[c] for r in rows for c in cols if c in r}
        extra = states - ALLOWED_STATES
        ok = not miss and not extra and len(rows) > 0
        print(f"{'ok  ' if ok else 'FAIL'} {ds}: {len(rows)} loci; state columns {len(cols) - len(miss)}/{len(cols)}"
              f"{'; missing ' + ','.join(miss) if miss else ''}; states {sorted(states)}"
              f"{'; NOT ALLOWED ' + ','.join(sorted(extra)) if extra else ''}")
        bad += not ok
    return 1 if bad else 0


def summary(a) -> int:
    p = Path(a.results) / "assembly_summary.tsv"
    rows = read_tsv(p) if p.exists() else []
    rid = fixed_rule_id(REPO)
    got = [r["dataset"] for r in rows]
    ok = sorted(got) == sorted(a.datasets) and all(r.get("locus_rule_id") == rid for r in rows)
    print(f"{'ok  ' if ok else 'FAIL'} assembly_summary.tsv: {len(rows)} rows {got} (expected {a.datasets}); "
          f"locus_rule_id {sorted({r.get('locus_rule_id') for r in rows})}")
    return 0 if ok else 1


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)
    g = sub.add_parser("gpu")
    g.add_argument("--csv", required=True)
    g.add_argument("--free-mib", type=int, required=True)
    g.add_argument("--min-free-mib", type=int, required=True)
    g.add_argument("--tolerated", default="dorado_basecall_server gmx")
    r = sub.add_parser("rederive")
    r.add_argument("--results", default=str(REPO / "results/loci_next"))
    r.add_argument("--loci-next", required=True, help="the data/loci_next directory (RULE.json per dataset)")
    r.add_argument("--datasets", nargs="+", required=True)
    c = sub.add_parser("crossasm")
    c.add_argument("--results", default=str(REPO / "results/loci_next"))
    c.add_argument("--datasets", nargs="+", required=True)
    s = sub.add_parser("summary")
    s.add_argument("--results", default=str(REPO / "results/loci_next"))
    s.add_argument("--datasets", nargs="+", required=True)
    a = ap.parse_args(argv)
    return {"gpu": gpu, "rederive": rederive, "crossasm": crossasm, "summary": summary}[a.cmd](a)


if __name__ == "__main__":
    sys.exit(main())
