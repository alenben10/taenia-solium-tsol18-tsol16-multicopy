#!/usr/bin/env python3
"""Crosswalk between the two T. solium gene sets (tsol_gb <-> tsol_wbps).

    python -I workflow/01_data/crosswalk_tsol.py

The NCBI GenBank annotation of GCA_001870725.1 keeps the original TsM transcript names
(`geneTsM_000991600.1`) as transcript ids, so the link to WBPS TsM_* genes is by
identifier; protein sequences are then compared. Writes
data/proteomes/tsol_gb__tsol_wbps.crosswalk.tsv.
"""
import csv
import os
import re
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]
P = REPO / "data" / "proteomes"


def faa(path):
    d, k = {}, None
    for line in open(path):
        if line.startswith(">"):
            k = line[1:].strip().split("|")[1]
            d[k] = []
        else:
            d[k].append(line.strip())
    return {k: "".join(v) for k, v in d.items()}


def main():
    gb, wb = faa(P / "tsol_gb.longest_isoform.faa"), faa(P / "tsol_wbps.longest_isoform.faa")
    rows = []
    with open(P / "tsol_gb.gene_map.tsv") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            if r["selected"] != "1":
                continue
            m = re.match(r"gene(TsM_\d+)", r["transcript_id"])
            tsm = m.group(1) if m else ""
            a, b = gb.get(r["gene_id"], ""), wb.get(tsm, "")
            status = ("no_TsM_id" if not tsm else "TsM_not_in_wbps" if not b else
                      "identical" if a == b else "same_length_differs" if len(a) == len(b) else "length_differs")
            rows.append([r["gene_id"], r["protein_id"], tsm, len(a), len(b) if b else "", status])
    out = P / "tsol_gb__tsol_wbps.crosswalk.tsv"
    with open(str(out) + ".tmp", "w") as fh:
        fh.write("tsol_gb_gene\ttsol_gb_protein\ttsol_wbps_gene\tlen_gb\tlen_wbps\tstatus\n")
        for r in rows:
            fh.write("\t".join(map(str, r)) + "\n")
    os.replace(str(out) + ".tmp", out)
    from collections import Counter
    c = Counter(r[-1] for r in rows)
    linked = {r[2] for r in rows if r[2] and r[-1] != "TsM_not_in_wbps"}
    print(dict(c), f"wbps genes without gb counterpart: {len(set(wb) - linked)}")


if __name__ == "__main__":
    main()
