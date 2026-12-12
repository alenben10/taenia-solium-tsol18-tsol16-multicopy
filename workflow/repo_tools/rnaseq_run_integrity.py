#!/usr/bin/env python3
"""Per-run integrity evidence of the 33 public RNA-seq runs of workflow/06_expression (review point R3-33).

Reads (never writes) manifests/rnaseq_samples.tsv (included runs), manifests/rnaseq_ena_filereport.tsv (ENA
read_count, fastq_md5), data/rnaseq/fastq/<run>/.provenance.tsv (NCBI SDL .sra md5 + spot count of the
fallback download), data/rnaseq/fastq/<run>/<run>.produced_fastq.md5, data/rnaseq/meta/ena_spotcheck_union.tsv
(06_expression spot check, passes 1-2) and any extra spot-check tables given with --extra (written by
workflow/repo_tools/ena_spotcheck_runs.sh). Writes manifests/repo_rnaseq_run_integrity.tsv.

    python -B workflow/repo_tools/rnaseq_run_integrity.py [--extra TSV ...]
"""
from __future__ import annotations

import argparse
import csv
import json
import re
import sys
from collections import defaultdict
from pathlib import Path

sys.dont_write_bytecode = True
REPO = Path(__file__).resolve().parents[2]
SAMPLES = REPO / "manifests" / "rnaseq_samples.tsv"
FILEREPORT = REPO / "manifests" / "rnaseq_ena_filereport.tsv"
FQ = REPO / "data" / "rnaseq" / "fastq"
UNION = REPO / "data" / "rnaseq" / "meta" / "ena_spotcheck_union.tsv"
OUT = REPO / "manifests" / "repo_rnaseq_run_integrity.tsv"


def tsv(p):
    return list(csv.DictReader(open(p), delimiter="\t"))


def provenance(run):
    p = FQ / run / ".provenance.tsv"
    out = {"source": "", "sra_md5": "", "sra_md5_status": "", "spots": "", "spots_note": "", "date": ""}
    if not p.exists():
        return out
    for line in p.read_text().splitlines():
        c = line.split("\t")
        if c[0] == "source":
            out["source"] = c[1]
        elif c[0] == "sra_md5":
            if re.fullmatch(r"[0-9a-f]{32}", c[1]):
                out["sra_md5"], out["sra_md5_status"] = c[1], (c[2] if len(c) > 2 else "")
            else:
                out["sra_md5_status"] = c[1]
        elif c[0] == "sdl":
            try:
                f = json.loads(c[1])["result"][0]["files"][0]
                out["sra_md5"] = out["sra_md5"] or f.get("md5", "")
            except (ValueError, KeyError, IndexError):
                pass
        elif c[0] == "spots":
            out["spots"], out["spots_note"] = c[1], (c[2] if len(c) > 2 else "")
        elif c[0] == "date":
            out["date"] = c[1]
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--extra", nargs="*", default=[], help="extra spot-check TSVs (ena_spotcheck_runs.sh)")
    a = ap.parse_args()
    runs = [r for r in tsv(SAMPLES) if r["included"] == "yes"]
    fr = {r["run_accession"]: r for r in tsv(FILEREPORT)}
    spot = defaultdict(dict)  # run -> mate -> (n, identical, source)
    for r in tsv(UNION):
        spot[r["run"]][r["mate"]] = (int(r["n_reads_compared"]), r["identical_sequences"], f"06_expression {r['pass']}")
    for x in a.extra:
        for r in tsv(x):
            n = int(r["n_reads_compared"] or 0)
            if n > 0 and r["mate"] not in spot[r["run"]]:
                spot[r["run"]][r["mate"]] = (n, r["identical_sequences"],
                                             f"repo_tools/ena_spotcheck_runs.sh {r['date_utc'][:10]}")
    rows = []
    for s in runs:
        run = s["run"]
        e = fr.get(run, {})
        pv = provenance(run)
        md5f = FQ / run / f"{run}.produced_fastq.md5"
        local = ";".join(l.split()[0] for l in md5f.read_text().splitlines()) if md5f.exists() else ""
        mates = [str(i + 1) for i in range(len((e.get("fastq_md5") or "").split(";")))] or ["1"]
        sc, compared = [], 0
        for m in mates:
            if m in spot[run]:
                n, ident, src = spot[run][m]
                sc.append(f"mate{m}:{n} reads {'identical' if ident.startswith('yes') else ident} ({src})")
                compared += 1
            else:
                sc.append(f"mate{m}:not compared")
        all_ident = all(spot[run][m][1].startswith("yes") for m in spot[run]) if spot[run] else None
        status = ("not attempted successfully (ENA unreachable)" if compared == 0 else
                  f"{compared}/{len(mates)} mates compared, all identical" if all_ident else
                  f"{compared}/{len(mates)} mates compared, MISMATCH")
        spots_equal = "yes" if pv["spots"] and pv["spots"] == e.get("read_count") else ("no" if pv["spots"] else "")
        rows.append({
            "run": run, "study": f"{s['bioproject']} ({s['study']})", "layout": s["library_layout"],
            "spots_ncbi_fasterq_dump": pv["spots"], "read_count_ena": e.get("read_count", ""), "spots_equal": spots_equal,
            "ncbi_sra_md5": pv["sra_md5"] or "not recorded on disk (NCBI SDL query on 2026-12-12 returned HTTP 500)",
            "ncbi_sra_md5_check": pv["sra_md5_status"],
            "ena_fastq_md5": e.get("fastq_md5", ""), "local_fastq_md5_produced": local,
            "local_vs_ena_fastq_md5": ("identical" if local and local == e.get("fastq_md5") else
                                       "differ (expected: fasterq-dump output is not byte-identical to ENA FASTQ)" if local else ""),
            "ena_spotcheck": "; ".join(sc), "ena_spotcheck_status": status,
            "download_source": pv["source"], "download_date_utc": pv["date"],
        })
    cols = list(rows[0].keys())
    with open(OUT, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=cols, delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
    n = len(rows)
    n_md5 = sum(len(r["ncbi_sra_md5"]) == 32 for r in rows)
    n_sp = sum(r["spots_equal"] == "yes" for r in rows)
    n_none = sum(r["ena_spotcheck_status"].startswith("not attempted") for r in rows)
    n_mates = sum(r["ena_spotcheck"].count("mate") for r in rows)
    n_mc = sum(r["ena_spotcheck"].count("reads identical") for r in rows)
    print(f"{n} runs: NCBI .sra md5 recorded {n_md5}, spots == ENA read_count {n_sp}; ENA spot check: "
          f"{n_mc}/{n_mates} mates compared (100k reads each, all identical: "
          f"{all('MISMATCH' not in r['ena_spotcheck_status'] for r in rows)}), runs with no mate compared: {n_none} "
          f"({', '.join(r['run'] for r in rows if r['ena_spotcheck_status'].startswith('not attempted')) or '-'})")
    print(f"wrote {OUT}")


if __name__ == "__main__":
    main()
