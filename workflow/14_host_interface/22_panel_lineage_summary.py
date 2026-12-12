#!/usr/bin/env python3
"""Lineage summary of the host-interface panel (and the two antigen-team reference rows).

    python -I workflow/14_host_interface/22_panel_lineage_summary.py

Input: results/host_interface/panel_counts_by_species.tsv (definition 'signature').
Per family: gene counts in each of the 20 gene sets (n_<tag>; tsol_gb shown but never used in a statistic);
number of sets with >= 1 gene per clade (Taenia 4, Taeniidae 7, other cestodes 2, trematodes 2, monogenean 1,
free-living flatworms 2, lophotrochozoan outgroups 3, hosts 2) as 'k/n' ('NA' where not assessed);
phyletic_distribution = a DESCRIPTIVE string of where the family is present/absent (no expansion or
lineage-specificity call is made here: agent B's rule library is applied to these counts);
Taeniidae and other-flatworm ranges of counts and per-10k rates; log2(mean Taeniidae rate + 0.5) /
(mean other-flatworm rate + 0.5) with the module-08 pseudo-count 0.5 per 10k, for the module-08 comparison
set (hmic mcor sman smed mlig), the same without M. lignano, and the set extended with the two new
neodermatans (gsal, fhep).
Output: results/host_interface/panel_lineage_summary.tsv
"""
from __future__ import annotations

import sys

sys.dont_write_bytecode = True   # never write __pycache__ next to imported read-only modules
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import hilib  # noqa: E402

REPO = hilib.REPO
OUT = REPO / "results" / "host_interface"
STATSETS = [t for t in hilib.ALL20 if t != "tsol_gb"]


def describe(present: dict) -> str:
    """present: clade -> (k, n) or None (not assessed)."""
    def has(c):
        return present[c] is not None and present[c][0] > 0
    assessed = [c for c, _ in hilib.CLADES if present[c] is not None]
    pos = [c for c, _ in hilib.CLADES if has(c)]
    if not pos:
        return "absent from all assessed gene sets"
    cest = {"Taenia", "Taeniidae", "other_cestodes"}
    neod = cest | {"trematodes", "monogenean"}
    flat = neod | {"free_living_flatworms"}
    if set(pos) <= {"Taenia"} | {"Taeniidae"}:
        scope = "Taeniidae only"
    elif set(pos) <= cest:
        scope = "cestodes only"
    elif set(pos) <= neod:
        scope = "Neodermata only"
    elif set(pos) <= flat:
        scope = "flatworms only"
    elif set(pos) <= flat | {"lophotrochozoan_outgroups"}:
        scope = "flatworms + lophotrochozoan outgroups; absent from hosts"
    else:
        scope = "present in hosts and invertebrates"
    detail = ", ".join(f"{c} {present[c][0]}/{present[c][1]}" for c, _ in hilib.CLADES if present[c] is not None)
    na = [c for c, _ in hilib.CLADES if present[c] is None]
    return f"{scope} [{detail}]" + (f"; not assessed: {', '.join(na)}" if na else "")


def rng(v: list) -> str:
    v = [x for x in v if x is not None]
    if not v:
        return "NA"
    lo, hi = min(v), max(v)
    f = (lambda x: str(int(x))) if all(float(x).is_integer() for x in v) else (lambda x: f"{x:.2f}")
    return f(lo) if lo == hi else f"{f(lo)}-{f(hi)}"


def main() -> int:
    rows = [r for r in hilib.read_tsv(OUT / "panel_counts_by_species.tsv") if r["definition"] == "signature"]
    fams = []
    for r in rows:
        if r["family_id"] not in [f[0] for f in fams]:
            fams.append((r["family_id"], r["tier"], r["row_type"]))
    out = []
    for fid, tier, rtype in fams:
        n, rate = {}, {}
        for r in rows:
            if r["family_id"] == fid:
                n[r["species_tag"]] = None if r["n_genes"] == "NA" else int(r["n_genes"])
                rate[r["species_tag"]] = None if r["per_10k_genes"] == "NA" else float(r["per_10k_genes"])
        present = {}
        for c, members in hilib.CLADES:
            vals = [n[t] for t in members]
            present[c] = None if all(v is None for v in vals) else (sum(1 for v in vals if v), sum(1 for v in vals if v is not None))
        row = dict(family_id=fid, panel_group=tier, row_type=rtype,
                   **{f"n_{t}": ("NA" if n[t] is None else n[t]) for t in hilib.ALL20},
                   **{f"present_{c}": ("NA" if present[c] is None else f"{present[c][0]}/{present[c][1]}")
                      for c, _ in hilib.CLADES},
                   phyletic_distribution=describe(present),
                   taeniidae_count_range=rng([n[t] for t in hilib.TAEN]),
                   other_flatworm_count_range=rng([n[t] for t in hilib.OTHERFLAT]),
                   new_neodermatan_counts=f"gsal={n['gsal'] if n['gsal'] is not None else 'NA'};fhep={n['fhep'] if n['fhep'] is not None else 'NA'}",
                   lophotrochozoan_count_range=rng([n[t] for t in hilib.LOPHO]),
                   host_count_range=rng([n[t] for t in hilib.HOSTS]),
                   taeniidae_rate_range=rng([rate[t] for t in hilib.TAEN]),
                   other_flatworm_rate_range=rng([rate[t] for t in hilib.OTHERFLAT]),
                   tsol_rate=rate["tsol_wbps"])
        tv = [rate[t] for t in hilib.TAEN]
        for key, ref in (("log2_taeniid_vs_otherflat", hilib.OTHERFLAT),
                         ("log2_taeniid_vs_otherflat_excl_mlig", [t for t in hilib.OTHERFLAT if t != "mlig"]),
                         ("log2_taeniid_vs_otherflat_incl_gsal_fhep", hilib.OTHERFLAT_EXT)):
            rv = [rate[t] for t in ref]
            row[key] = ("NA" if any(v is None for v in tv + rv) else round(hilib.log2_ratio(tv, rv), 3))
        out.append(row)
    hilib.write_tsv(OUT / "panel_lineage_summary.tsv", out, list(out[0].keys()))
    for r in out:
        print(r["family_id"], r["taeniidae_count_range"], r["other_flatworm_count_range"],
              r["log2_taeniid_vs_otherflat"], r["phyletic_distribution"][:70])
    return 0


if __name__ == "__main__":
    sys.exit(main())
