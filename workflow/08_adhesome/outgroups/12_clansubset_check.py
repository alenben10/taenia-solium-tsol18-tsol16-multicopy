#!/usr/bin/env python3
"""Prove that the clan-complete subset scan equals the full Pfam-A scan for every family in T.

    python -I workflow/08_adhesome/outgroups/12_clansubset_check.py

For each calibration gene set (tsol_wbps, smed, hsap) compare
  full:   results/domains/<tag>.pfam[.raw].tsv restricted to pfam_acc in T
  subset: results/adhesome/outgroups/clansubset_validation/<tag>.pfam.clansubset[.raw].tsv
at two levels:
  domain_rows      key = (seq_id, pfam_acc, env_from, env_to); 'identical' = key present in both AND every
                   other column equal as written (scores, E-values, coordinates, GA); 'value_mismatch' = same key,
                   some column different; 'missing' = in full only; 'extra' = in subset only.
  family_gene_sets per family in T: set of gene_ids carrying >= 1 domain; n_families_differing.
Output: results/adhesome/outgroups/clansubset_vs_full_check.tsv (+ clansubset_vs_full_mismatches.tsv listing
any differing row; header only when there are none).
"""
from __future__ import annotations

import csv
import sys
from collections import defaultdict
from pathlib import Path

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[2]
T_TABLE = REPO / "results" / "adhesome" / "outgroups" / "clansubset_families.tsv"
VAL = REPO / "results" / "adhesome" / "outgroups" / "clansubset_validation"
OUT = REPO / "results" / "adhesome" / "outgroups" / "clansubset_vs_full_check.tsv"
MIS = REPO / "results" / "adhesome" / "outgroups" / "clansubset_vs_full_mismatches.tsv"
TAGS = ["tsol_wbps", "smed", "hsap"]
KEY = ("seq_id", "pfam_acc", "env_from", "env_to")


def read_rows(p: Path, keep: set | None = None) -> list[dict]:
    with open(p) as fh:
        return [r for r in csv.DictReader(fh, delimiter="\t") if keep is None or r["pfam_acc"] in keep]


def compare(full: list[dict], sub: list[dict]):
    fk = {tuple(r[k] for k in KEY): r for r in full}
    sk = {tuple(r[k] for k in KEY): r for r in sub}
    if len(fk) != len(full) or len(sk) != len(sub):
        raise RuntimeError("duplicate domain keys")
    ident = mism = 0
    mismatches = []
    for k in fk.keys() & sk.keys():
        if fk[k] == sk[k]:
            ident += 1
        else:
            mism += 1
            diff = [c for c in fk[k] if fk[k][c] != sk[k].get(c)]
            mismatches.append((k, "value_mismatch:" + ",".join(diff)))
    missing = sorted(fk.keys() - sk.keys())
    extra = sorted(sk.keys() - fk.keys())
    mismatches += [(k, "missing_in_subset") for k in missing] + [(k, "extra_in_subset") for k in extra]
    return ident, mism, len(missing), len(extra), mismatches


def fam_genes(rows):
    d = defaultdict(set)
    for r in rows:
        d[r["pfam_acc"]].add(r["gene_id"])
    return d


def main() -> int:
    with open(T_TABLE) as fh:
        T = {r["pfam_acc"] for r in csv.DictReader(fh, delimiter="\t")}
    out, mis_rows = [], []
    for tag in TAGS:
        for table, suf in (("resolved", ".pfam.tsv"), ("raw", ".pfam.raw.tsv")):
            fp = REPO / "results" / "domains" / f"{tag}{suf}"
            sp = VAL / f"{tag}{suf.replace('.pfam', '.pfam.clansubset')}"
            if not sp.exists():
                print(f"missing {sp}", file=sys.stderr)
                continue
            full, sub = read_rows(fp, T), read_rows(sp)
            outside = sum(1 for r in sub if r["pfam_acc"] not in T)
            ident, mism, miss, extra, mm = compare(full, sub)
            out.append(dict(species_tag=tag, table=table, level="domain_rows", n_full_rows_in_T=len(full),
                            n_subset_rows=len(sub), identical=ident, value_mismatch=mism, missing=miss, extra=extra,
                            n_families_in_T=len(T), n_families_with_hits_full=len(fam_genes(full)),
                            n_families_with_gene_set_difference="", subset_rows_outside_T=outside,
                            full_table=str(fp.relative_to(REPO)), subset_table=str(sp.relative_to(REPO))))
            ff, sf = fam_genes(full), fam_genes(sub)
            ndiff = sum(1 for f in T if ff.get(f, set()) != sf.get(f, set()))
            out.append(dict(species_tag=tag, table=table, level="family_gene_sets",
                            n_full_rows_in_T=sum(len(v) for v in ff.values()),
                            n_subset_rows=sum(len(v) for v in sf.values()),
                            identical=sum(1 for f in T if ff.get(f, set()) == sf.get(f, set())),
                            value_mismatch="", missing="", extra="", n_families_in_T=len(T),
                            n_families_with_hits_full=len(ff), n_families_with_gene_set_difference=ndiff,
                            subset_rows_outside_T=outside, full_table=str(fp.relative_to(REPO)),
                            subset_table=str(sp.relative_to(REPO))))
            for k, why in mm:
                mis_rows.append(dict(species_tag=tag, table=table, seq_id=k[0], pfam_acc=k[1], env_from=k[2],
                                     env_to=k[3], issue=why))
    cols = list(out[0].keys())
    with open(OUT, "w") as fh:
        w = csv.DictWriter(fh, fieldnames=cols, delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(out)
    with open(MIS, "w") as fh:
        w = csv.DictWriter(fh, fieldnames=["species_tag", "table", "seq_id", "pfam_acc", "env_from", "env_to",
                                           "issue"], delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(mis_rows)
    for r in out:
        print("\t".join(str(r[c]) for c in cols[:10]))
    bad = sum(1 for r in out if r["level"] == "domain_rows" and (r["value_mismatch"] or r["missing"] or r["extra"]))
    print("ALL IDENTICAL" if not bad and out else f"DIFFERENCES in {bad} comparisons (see {MIS.relative_to(REPO)})")
    return 0


if __name__ == "__main__":
    sys.exit(main())
