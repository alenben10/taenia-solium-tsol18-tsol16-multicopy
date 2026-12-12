#!/usr/bin/env python
"""Record WHY the Mann-Whitney p/q, z-scores and Cliff's delta were withdrawn (R1-26, R3-12, R1-15, R3-13).
Output results/adhesome/withdrawn_statistics.tsv documents the design floor; it must NOT be quoted as results.

Items
  min_exact_two_sided_p        smallest exact two-sided Mann-Whitney p for n1 = 7 Taeniidae vs n2 = 5 other
                               flatworm sets = 2 / C(12, 5) = 2/792 (complete separation)
  n_families_in_bh_family      families that entered the old BH adjustment (per definition; families with a
                               p-value, excluding ALL_ADHESOME and the derived rows, as in the old code)
  min_bh_q_single_separated    m x p_min: the smallest BH q a single completely separated family can reach
  min_bh_q_all_separated       p_min: the floor if every family were completely separated
  mwu_method_used              per family: what scipy's default ('auto') did -- exact when there are no ties,
                               asymptotic normal approximation with tie correction when there are ties -- i.e.
                               one BH family mixed exact and asymptotic p-values; the old q is copied for the record
  oaf_z_vs_11_other_flatworms  old 'oaf_z_tsol' (T. solium rate vs the 11 other flatworm sets, five of them zero)
  oaf_z_vs_6_other_taeniidae   the same z computed against the other Taeniidae only
  oaf_tsol_rank                T. solium's rank among the 7 Taeniidae and the 4 Taenia (per 10k genes)
Inputs: results/adhesome/family_counts_by_species_v2.tsv (per 10k, M. lignano RAW = old layout), and for the
record the old values in results/integrated/comparative_stats_canonical.tsv (read-only, module 11).
"""
import math
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import mannwhitneyu

R = Path(__file__).resolve().parents[2]
TAEN = ["tsol_wbps", "tsag", "tasi", "tmul", "htae", "emul", "egra"]
TAENIA = TAEN[:4]
OTHERFLAT = ["hmic", "mcor", "sman", "smed", "mlig"]
DERIVED = {"ALL_ADHESOME", "fn3_excl_onco_antigen", "fn3_excl_oaf_and_oncA_like", "oncA_like_FnIII_group"}


def min_exact_p(n1, n2):
    """Smallest exact two-sided Mann-Whitney p (complete separation): 2 / C(n1 + n2, n1)."""
    return 2.0 / math.comb(n1 + n2, n1)


def min_bh_q(p_min, m, n_separated=1):
    """Smallest BH-adjusted q of a completely separated family when n_separated of m families share p_min and
    all others have larger p: q = m * p_min / n_separated (capped at 1)."""
    return min(1.0, m * p_min / n_separated)


def mwu_method(a, b):
    """What scipy's method='auto' uses for these samples (scipy >= 1.7: exact if no ties and both n <= 8)."""
    ties = len(set(list(a) + list(b))) < len(a) + len(b)
    return "asymptotic(tie-corrected)" if ties or max(len(a), len(b)) > 8 else "exact"


def main():
    c = pd.read_csv(R / "results/adhesome/family_counts_by_species_v2.tsv", sep="\t")
    c = c[c.count_mode.isin(["multilabel", "genes"])]
    r0p = R / "results/adhesome/membership_round0.family_counts_by_species_v2.tsv"
    c0 = pd.read_csv(r0p, sep="\t") if r0p.exists() else None
    if c0 is not None:
        c0 = c0[c0.count_mode.isin(["multilabel", "genes"])]
    old = pd.read_csv(R / "results/integrated/comparative_stats_canonical.tsv", sep="\t").set_index(["definition", "family_id"])
    pmin = min_exact_p(len(TAEN), len(OTHERFLAT))
    rows = [dict(item="min_exact_two_sided_p", definition="", family_id="", value=round(pmin, 6),
                 detail=f"2 / C({len(TAEN) + len(OTHERFLAT)}, {len(TAEN)}) = 2/{math.comb(12, 7)}")]
    for d in ("permissive", "strict"):
        x = c[c.definition == d]
        fams = [f for f in dict.fromkeys(x.family_id) if f not in DERIVED]
        tested = []
        for f in fams:
            v = x[x.family_id == f].set_index("species_tag").per_10k_genes
            a, b = [v[t] for t in TAEN], [v[t] for t in OTHERFLAT]
            if sum(a) + sum(b) == 0:
                continue
            tested.append(f)
            p = mannwhitneyu(a, b, alternative="two-sided").pvalue
            q_old = old.mwu_bh_q_exploratory.get((d, f), np.nan) if (d, f) in old.index else np.nan
            rows.append(dict(item="mwu_method_used", definition=d, family_id=f, value=round(float(p), 6),
                             detail=f"scipy auto -> {mwu_method(a, b)}; old BH q = {q_old:.4f}" if q_old == q_old
                             else f"scipy auto -> {mwu_method(a, b)}"))
        m = len(tested)
        rows += [dict(item="n_families_in_bh_family", definition=d, family_id="", value=m,
                      detail="families with >= 1 gene in a flatworm set (derived rows and ALL_ADHESOME excluded, as before)"),
                 dict(item="min_bh_q_single_separated", definition=d, family_id="", value=round(min_bh_q(pmin, m), 4),
                      detail=f"{m} x {pmin:.5f}: q < 0.05 is unattainable for a single separated family"),
                 dict(item="min_bh_q_all_separated", definition=d, family_id="", value=round(pmin, 6),
                      detail="floor if every tested family were completely separated")]
        for mlab, cc in (("r1 (primary)", c), ("round0 (the membership the old statistics used)", c0)):
            if cc is None:
                continue
            rows += oaf_rows(cc[cc.definition == d], d, old, mlab)
    out = pd.DataFrame(rows)
    out.insert(0, "warning", "DOCUMENTS A WITHDRAWN ANALYSIS - NOT A RESULT")
    out["membership"] = out["membership"].fillna("") if "membership" in out.columns else ""
    out.to_csv(R / "results/adhesome/withdrawn_statistics.tsv", sep="\t", index=False)
    print(out[out.item != "mwu_method_used"].to_string())


def oaf_rows(x, d, old, mlab):
    rows = []
    if True:
        v = x[x.family_id == "taeniid_onco_antigen"].set_index("species_tag").per_10k_genes
        others11 = [v[t] for t in TAEN + OTHERFLAT if t != "tsol_wbps"]
        oth6 = [v[t] for t in TAEN if t != "tsol_wbps"]
        z11 = (v["tsol_wbps"] - np.mean(others11)) / np.std(others11, ddof=1)
        z6 = (v["tsol_wbps"] - np.mean(oth6)) / np.std(oth6, ddof=1)
        zold = old.z_tsol_vs_flatworms.get((d, "taeniid_onco_antigen"), np.nan)
        rk7 = 1 + sum(v[t] > v["tsol_wbps"] for t in TAEN if t != "tsol_wbps")
        rk4 = 1 + sum(v[t] > v["tsol_wbps"] for t in TAENIA if t != "tsol_wbps")
        rows += [dict(item="oaf_z_vs_11_other_flatworms", definition=d, family_id="taeniid_onco_antigen", value=round(z11, 2),
                      membership=mlab,
                      detail=f"old key number oaf_z_tsol = {zold}; reference set = 11 other flatworm sets, "
                             f"{sum(1 for o in others11 if o == 0)} of them zero"),
                 dict(item="oaf_z_vs_6_other_taeniidae", definition=d, family_id="taeniid_onco_antigen", value=round(z6, 2),
                      membership=mlab,
                      detail="same z against the six other Taeniidae only (what the old text claimed)"),
                 dict(item="oaf_tsol_rank", definition=d, family_id="taeniid_onco_antigen", value=f"{rk7}/7; {rk4}/4",
                      membership=mlab,
                      detail=(f"T. solium {v['tsol_wbps']:.1f} per 10k; other Taeniidae {min(oth6):.1f}-{max(oth6):.1f}; "
                              f"other Taenia {min(v[t] for t in TAENIA[1:]):.1f}-{max(v[t] for t in TAENIA[1:]):.1f} "
                              "(1 = highest)"))]
    return rows


if __name__ == "__main__":
    main()
