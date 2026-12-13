#!/usr/bin/env python
"""94: verdict record of the T. multiceps positive control of the cross-species copy number (orchestrator ruling 11,
2026-12-13; final integration of round 2).

The verdict itself is a decision of the orchestrator, not a measurement: this script copies it from the binding rulings
file (and fails if the ruling text is not there), and puts beside it the evidence the ruling cites, each number read from
a result table, so that the record can be checked by hand.

Output: results/read_based/r2_positive_control_verdict.tsv (one row per control; columns control, verdict, verdict_text,
        caveat, ruling, evidence, evidence_tables). Read by 90_r2_key_numbers.py (key r2read_positive_control_tmul).
        The figure gate (workflow/18_figures fig4 / figS13: registry row xsp_reconcile_headlines) reads the same verdict
        line in results/read_based/r2_xspecies_reconcile_thyd_headlines.md.
Inputs: reviews/round2/triage/orchestrator_rulings.md (ruling 11), results/read_based/r2_tmul_array_reconciliation.tsv,
        r2_tmul_pacbio_units_per_read.tsv, r2_xsp_kmer_qc.tsv, r2_tmul_pacbio_read_stats.tsv
Command (repo root): nice -n 10 python -I -B workflow/12_reads/94_r2_control_verdict.py      (seconds; idempotent)
"""
from __future__ import annotations

import re
import sys
from pathlib import Path

import pandas as pd

REPO = Path(__file__).resolve().parents[2]
RES = REPO / "results/read_based"
RULINGS = REPO / "reviews/round2/triage/orchestrator_rulings.md"
OUT = RES / "r2_positive_control_verdict.tsv"


def last_numbers(text):
    out = []
    for part in str(text).split(";"):
        m = re.search(r"(\d+\.\d+)\s*$", part.strip())
        if m:
            out.append(float(m.group(1)))
    return out


def main():
    txt = RULINGS.read_text(encoding="utf-8")
    m = re.search(r"^11\. (Cross-species copy number is included.*)$", txt, flags=re.M)
    if not m or "positive control is accepted as passed" not in m.group(1):
        sys.exit("94: ruling 11 (positive control accepted as passed) not found in " + str(RULINGS.relative_to(REPO)))
    ruling = m.group(1)
    cav = re.search(r"with the caveat, stated on the figure/legend and in the text, that (.*)$", ruling)
    if not cav:
        sys.exit("94: caveat of ruling 11 not found")
    caveat = cav.group(1).rstrip(".").replace("–", "-").replace(" and that ", "; ")
    rc = pd.read_csv(RES / "r2_tmul_array_reconciliation.tsv", sep="\t", comment="#")
    c = rc[rc.section.astype(str).str.startswith("c.") & (rc.quantity == "array units per haploid genome")]
    pb = last_numbers(c[c.technology == "PacBio"].estimate.iloc[0])
    il = last_numbers(c[c.technology == "Illumina"].estimate.iloc[0])[:4]
    u = pd.read_csv(RES / "r2_tmul_pacbio_units_per_read.tsv", sep="\t")
    q = pd.read_csv(RES / "r2_xsp_kmer_qc.tsv", sep="\t")
    s = pd.read_csv(RES / "r2_tmul_pacbio_read_stats.tsv", sep="\t")
    f1 = lambda x: f"{x:.1f}"  # noqa: E731
    evidence = (f"short-read 25-mer array units {f1(min(il))}-{f1(max(il))} (Illumina, four definitions); long-read depth "
                f"{f1(min(pb))}-{f1(max(pb))} (PacBio of the assembled isolate); up to {int(u.max_head_to_tail_units.max())} "
                f"consecutive head-to-tail units on single molecules; runs: T. multiceps "
                f"{int((q.species == 'tmul').sum())} short-read + {int((s.run.astype(str) != 'all').sum())} PacBio, "
                f"T. saginata {int((q.species == 'tsag').sum())}, T. asiatica {int((q.species == 'tasi').sum())} short-read")
    row = dict(control="positive_control_tmul",
               verdict="accepted_as_passed_with_caveat (orchestrator ruling 11, 2026-12-13)",
               verdict_text=("the T. multiceps positive control is accepted as passed - short-read 25-mer estimates agree "
                             "with long-read depth from the assembled isolate and single molecules carry up to 6 "
                             "consecutive head-to-tail units."),
               caveat=caveat,
               ruling="reviews/round2/triage/orchestrator_rulings.md ruling 11 (2026-12-13)",
               evidence=evidence,
               evidence_tables=("results/read_based/r2_tmul_array_reconciliation.tsv (section c.); "
                                "r2_tmul_pacbio_units_per_read.tsv; r2_xsp_kmer_qc.tsv; r2_tmul_pacbio_read_stats.tsv"))
    if f"up to {int(u.max_head_to_tail_units.max())} consecutive" not in evidence or "up to 6 consecutive" not in ruling:
        sys.exit("94: the table no longer shows the 6 consecutive units the ruling cites")
    pd.DataFrame([row]).to_csv(OUT, sep="\t", index=False, lineterminator="\n")
    print(f"[94] {OUT.relative_to(REPO)}: {row['verdict']}; evidence: {evidence}")


if __name__ == "__main__":
    main()
