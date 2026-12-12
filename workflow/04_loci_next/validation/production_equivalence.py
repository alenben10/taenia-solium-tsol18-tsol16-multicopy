#!/usr/bin/env python3
"""Acceptance test of the rebased validate_loci (04_loci_next) against the production loci_final table.

  python -B workflow/04_loci_next/validation/production_equivalence.py \
      --production data/loci/tsol_wbps/tsol_wbps.loci_final.tsv \
      --next data/search_validation/rerun_tsol_wbps/loci_evalue/validation/tsol_wbps_loci_final.tsv \
      --out results/loci_validation/classes_production_equivalence_tsol_wbps.tsv

Joins on contig/start/end/strand and compares high_confidence, hc_fail_reasons, adhesome_set (and te_domain,
family_confirmed). Output: one 'summary' block (counts in both tables, n mismatches per column) followed by one row
per mismatching locus (none expected). Exit code 1 if any locus or column differs.
"""
import argparse
import sys

import pandas as pd

KEY = ["contig", "start", "end", "strand"]
COLS = ["high_confidence", "hc_fail_reasons", "adhesome_set", "te_domain", "family_confirmed"]


def norm(s):
    if s.dtype == bool:
        return s.astype(str)
    x = s.fillna("").astype(str)
    return x.replace({"true": "True", "false": "False", "1": "True", "0": "False"}) if x.isin(["True", "False", "true", "false"]).all() else x


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--production", required=True)
    ap.add_argument("--next", required=True)
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    P = pd.read_csv(a.production, sep="\t", low_memory=False, keep_default_na=False, na_values=[""])
    N = pd.read_csv(a.next, sep="\t", low_memory=False, keep_default_na=False, na_values=[""])
    M = P[KEY + ["locus_id", "annotation_status"] + COLS].merge(N[KEY + ["locus_id"] + COLS], on=KEY, how="outer",
                                                             suffixes=("_prod", "_next"), indicator=True)
    rows = []
    add = lambda item, value: rows.append(dict(section="summary", item=item, value=value))  # noqa: E731
    add("loci_production", len(P)); add("loci_next", len(N))
    add("loci_only_in_production", int((M._merge == "left_only").sum()))
    add("loci_only_in_next", int((M._merge == "right_only").sum()))
    B = M[M._merge == "both"].copy()
    for t, D in (("production", P), ("next", N)):
        hc = norm(D.high_confidence).eq("True"); ad = norm(D.adhesome_set).eq("True"); nv = D.annotation_status.eq("novel")
        add(f"{t}:high_confidence", int(hc.sum())); add(f"{t}:high_confidence_novel", int((hc & nv).sum()))
        add(f"{t}:adhesome_set", int(ad.sum())); add(f"{t}:adhesome_set_novel", int((ad & nv).sum()))
        add(f"{t}:te_domain", int(norm(D.te_domain).eq("True").sum()))
    mism = []
    for c in COLS:
        d = norm(B[f"{c}_prod"]) != norm(B[f"{c}_next"])
        add(f"mismatches:{c}", int(d.sum()))
        for r in B[d].itertuples():
            mism.append(dict(section="mismatch", item=c, value="", locus_id=r.locus_id_prod, contig=r.contig, start=r.start,
                             end=r.end, strand=r.strand, production=getattr(r, f"{c}_prod"), next=getattr(r, f"{c}_next")))
    ok = all(r["value"] == 0 for r in rows if r["item"].startswith(("mismatches:", "loci_only")))
    add("identical", "yes" if ok else "no")
    pd.DataFrame(rows + mism).to_csv(a.out, sep="\t", index=False)
    print(pd.DataFrame(rows).to_string(index=False))
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
