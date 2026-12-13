#!/usr/bin/env python3
"""Stratified upper bound on the number of ORFs that lose an anchor HSP through the pass-1 prefilter cap
(reviewer point S3-09 iii; round 2).

The uncapped CPU re-search (saturation_uncapped_check.sh) re-searches a stratified sample of the ORFs that the
production search did NOT re-search in pass 2.  A pooled "0 of n" hides that the strata differ in size by orders of
magnitude, so the bound is computed per stratum and summed:

  per stratum h (n_h re-searched, k_h ORFs that lost >= 1 anchor, population N_h):
      UB_h  = exact one-sided 95 % Clopper-Pearson upper bound of k_h / n_h (k_h = 0: 1 - 0.05^(1/n_h))
      bound_h = UB_h x N_h ORFs  (census strata, n_h = N_h: bound_h = k_h exactly, no sampling uncertainty)
  stratified bound = sum_h bound_h  (separately for ORFs with pass-1 hits and for hit-less ORFs), as a number of
      ORFs and as a fraction of the population of that class.  Summing per-stratum 95 % bounds is conservative
      (the joint coverage is >= 95 %).
  pooled naive = Clopper-Pearson bound of (sum k_h) / (sum n_h), for comparison only (it ignores the stratification).

"Anchor" = the FIXED locus rule (workflow/04_loci_next/fixed_rule.json): bit score >= 63, identity >= 30 %,
alignment length >= 50 aa.  The round-1 report tables (sat_report.py) flag the E rule and bits >= 60/68/75, so the
lost HSPs are recounted here from the lost-HSP tables.  The `saturated` stratum (positive controls, re-searched in
pass 2) is reported but excluded from the bound.

  python -B saturation_stratified_bound.py recount --dataset tsol_wbps \\
      --check  run1_check.tsv topup_check.tsv run3_check.tsv --lost run1_lost.tsv topup_lost.tsv run3_lost.tsv \\
      [--population pooled.tsv --population-col N_population_final_dataset] --out per_stratum.tsv
  python -B saturation_stratified_bound.py bound --table per_stratum_wbps.tsv per_stratum_mex.tsv --out bound.tsv
"""
from __future__ import annotations

import argparse
import json
import os
from pathlib import Path

import pandas as pd

REPO = Path(__file__).resolve().parents[2]
FIXED_RULE = REPO / "workflow" / "04_loci_next" / "fixed_rule.json"
CONTROL_STRATA = ("saturated",)
HITLESS_STRATA = ("hitless",)


def fixed_anchor() -> dict:
    a = json.loads(FIXED_RULE.read_text())["anchor"]
    return dict(min_bits=float(a["min_bits"]), min_pident=float(a["min_pident"]), min_alnlen=float(a["min_alnlen_aa"]))


def cp_upper(k: int, n: int, conf: float = 0.95) -> float:
    """exact one-sided Clopper-Pearson upper bound for k events in n trials."""
    if n <= 0:
        return float("nan")
    if k <= 0:
        return 1.0 - (1.0 - conf) ** (1.0 / n)
    if k >= n:
        return 1.0
    from scipy.stats import beta
    return float(beta.ppf(conf, k + 1, n - k))


def is_fixed_anchor(df: pd.DataFrame, rule: dict | None = None) -> pd.Series:
    r = rule or fixed_anchor()
    return (df.bits >= r["min_bits"]) & (df.pident >= r["min_pident"]) & (df.alnlen >= r["min_alnlen"])


def hit_class(stratum: str) -> str:
    if stratum in CONTROL_STRATA:
        return "saturated_control"
    return "hitless" if stratum in HITLESS_STRATA else "with_hits"


def recount(dataset: str, checks: list[pd.DataFrame], losts: list[pd.DataFrame],
            population: dict | None = None, rule: dict | None = None) -> pd.DataFrame:
    """per-stratum table from the per-run check tables (n_done, N_population, pass1_rows_not_reproduced) and the
    per-run lost-HSP tables; runs are pooled per stratum (their samples are disjoint by construction)."""
    rule = rule or fixed_anchor()
    ck = pd.concat([c[~c.stratum.astype(str).str.startswith("ALL")] for c in checks], ignore_index=True)
    for col in ("n_done", "N_population", "pass1_rows_not_reproduced"):
        ck[col] = pd.to_numeric(ck[col], errors="coerce").fillna(0).astype(int)
    lost = pd.concat(losts, ignore_index=True) if losts else pd.DataFrame(
        columns=["orf_key", "stratum", "bits", "pident", "alnlen"])
    lost["fixed_anchor"] = is_fixed_anchor(lost, rule)
    rows = []
    for st, g in ck.groupby("stratum", sort=False):
        L = lost[lost.stratum == st]
        N = int(population[st]) if population and st in population else int(g.N_population.max())
        n = int(g.n_done.sum())
        rows.append(dict(dataset=dataset, stratum=st, hit_class=hit_class(st), census=bool(n >= N),
                         n_runs=len(g), n_sampled=n, N_population=N,
                         pass1_rows_not_reproduced=int(g.pass1_rows_not_reproduced.sum()),
                         n_orfs_lost_any=int(L.orf_key.nunique()), lost_hsps=len(L),
                         lost_hsps_bits_ge63=int((L.bits >= rule["min_bits"]).sum()),
                         lost_hsps_fixed_anchor=int(L.fixed_anchor.sum()),
                         n_orfs_lost_anchor=int(L.loc[L.fixed_anchor, "orf_key"].nunique()),
                         best_lost_bits=float(L.bits.max()) if len(L) else float("nan")))
    return pd.DataFrame(rows)


def bound(per: pd.DataFrame, conf: float = 0.95) -> pd.DataFrame:
    """per-stratum bounds + per dataset x class totals (stratified) + pooled naive rows."""
    p = per.copy()
    ub, bo, est = [], [], []
    for r in p.itertuples(index=False):
        if r.census:
            u = r.n_orfs_lost_anchor / r.N_population if r.N_population else 0.0
            ub.append(u); bo.append(float(r.n_orfs_lost_anchor))
        else:
            u = cp_upper(r.n_orfs_lost_anchor, r.n_sampled, conf)
            ub.append(u); bo.append(u * r.N_population)
        est.append(r.n_orfs_lost_anchor / r.n_sampled * r.N_population if r.n_sampled else float("nan"))
    p["row_type"] = "stratum"
    p["ub95_frac"] = [round(x, 6) for x in ub]
    p["ub95_orfs"] = [round(x, 2) for x in bo]
    p["est_orfs"] = [round(x, 2) for x in est]
    out = [p]
    tot = []
    for ds, g in p.groupby("dataset", sort=False):
        g = g[g.hit_class != "saturated_control"]
        for cls, sel in (("with_hits", g[g.hit_class == "with_hits"]), ("hitless", g[g.hit_class == "hitless"]),
                         ("all_not_saturated", g)):
            if sel.empty:
                continue
            N = int(sel.N_population.sum())
            sampled = sel[~sel.census]
            row = dict(dataset=ds, stratum=f"TOTAL_{cls}", hit_class=cls, row_type="total_stratified",
                       census=bool(sel.census.all()), n_runs=int(sel.n_runs.max()), n_sampled=int(sel.n_sampled.sum()),
                       N_population=N, pass1_rows_not_reproduced=int(sel.pass1_rows_not_reproduced.sum()),
                       n_orfs_lost_any=int(sel.n_orfs_lost_any.sum()), lost_hsps=int(sel.lost_hsps.sum()),
                       lost_hsps_bits_ge63=int(sel.lost_hsps_bits_ge63.sum()),
                       lost_hsps_fixed_anchor=int(sel.lost_hsps_fixed_anchor.sum()),
                       n_orfs_lost_anchor=int(sel.n_orfs_lost_anchor.sum()),
                       best_lost_bits=float(sel.best_lost_bits.max()),
                       ub95_orfs=round(float(sel.ub95_orfs.sum()), 2), est_orfs=round(float(sel.est_orfs.sum()), 2))
            row["ub95_frac"] = round(row["ub95_orfs"] / N, 6) if N else float("nan")
            row["N_sampled_strata"] = int(sampled.N_population.sum())
            # bound over the sampled (non-census) strata only, divided by their population
            row["ub95_frac_of_sampled_strata"] = round(float(sampled.ub95_orfs.sum()) / row["N_sampled_strata"], 6) \
                if row["N_sampled_strata"] else float("nan")
            tot.append(row)
            k, n = row["n_orfs_lost_anchor"], row["n_sampled"]
            naive = dict(row, stratum=f"POOLED_NAIVE_{cls}", row_type="pooled_naive",
                         ub95_frac=round(cp_upper(k, n, conf), 6),
                         ub95_orfs=round(cp_upper(k, n, conf) * N, 2), est_orfs=float("nan"))
            tot.append(naive)
    out.append(pd.DataFrame(tot))
    res = pd.concat(out, ignore_index=True)
    first = ["dataset", "row_type", "stratum", "hit_class", "census", "n_sampled", "N_population", "n_orfs_lost_any",
             "lost_hsps", "lost_hsps_bits_ge63", "lost_hsps_fixed_anchor", "n_orfs_lost_anchor", "best_lost_bits",
             "ub95_frac", "ub95_orfs", "est_orfs", "N_sampled_strata", "ub95_frac_of_sampled_strata",
             "pass1_rows_not_reproduced", "n_runs"]
    return res[[c for c in first if c in res.columns] + [c for c in res.columns if c not in first]]


PROD_METRICS = ["n_target_sequences", "n_orfs_searched", "n_orfs_with_hit", "n_alignments", "pass1_max_seqs",
                "pass1_n_orfs_saturated", "pass2_n_orfs_researched", "pass2_max_seqs", "pass2_alignments_gained",
                "max_hits_per_orf_final", "max_hits_among_not_researched", "deepest_accepted_rank_among_not_researched"]


def production(tables: list[pd.DataFrame], search_suffix: str = "_c50") -> pd.DataFrame:
    """one row per dataset from results/loci_next/<ds>/<ds>.saturation.tsv (main library search only) + derived
    populations: ORFs with hits not re-searched in pass 2 (= with hit - saturated) and hit-less ORFs."""
    rows = []
    for t in tables:
        t = t[t.search.astype(str).str.endswith(search_suffix)]
        if t.empty:
            continue
        d = dict(zip(t.metric, t.value))
        r = {"dataset": t.dataset.iloc[0], "search": t.search.iloc[0]}
        for m in PROD_METRICS:
            r[m] = d.get(m, "")
        r["saturation_rule"] = d.get("saturation_rule", "")
        wh, sat, srch = int(d["n_orfs_with_hit"]), int(d["pass1_n_orfs_saturated"]), int(d["n_orfs_searched"])
        r["orfs_with_hit_not_researched"] = wh - sat
        r["orfs_hitless"] = srch - wh
        r["frac_orfs_with_hit_saturated"] = round(sat / wh, 4) if wh else float("nan")
        rows.append(r)
    return pd.DataFrame(rows)


SHORT = {"tsol_wbps": "wbps", "tsol_mex": "mex", "tsol_hua": "hua", "tsol_pun": "pun"}


def key_number_rows(res: pd.DataFrame, source: str) -> list[dict]:
    rows = []
    for ds, g in res.groupby("dataset", sort=False):
        t = g.set_index("stratum")
        sh = SHORT.get(ds, ds)
        pre = f"saturation_{sh}_stratified_ub95"
        w, h = t.loc["TOTAL_with_hits"], t.loc["TOTAL_hitless"]
        lab = f"{ds}: uncapped CPU re-search of a stratified sample of ORFs not re-searched in pass 2"
        rows += [
            dict(name=f"{pre}_orfs_with_hits", value=f"{w.ub95_orfs:.0f}",
                 definition=f"{lab}; stratified bound = sum over strata of (one-sided 95 % Clopper-Pearson upper bound x "
                            f"stratum population) on the number of ORFs with pass-1 hits losing >= 1 fixed-rule anchor "
                            f"(bits >= 63, identity >= 30 %, >= 50 aa); census strata contribute their observed count"),
            dict(name=f"{pre}_orfs_with_hits_frac", value=f"{w.ub95_frac:.4g}",
                 definition=f"{lab}; the same bound as a fraction of all {int(w.N_population)} ORFs with hits not "
                            f"re-searched in pass 2"),
            dict(name=f"{pre}_orfs_with_hits_sampled_strata_frac", value=f"{w.ub95_frac_of_sampled_strata:.4g}",
                 definition=f"{lab}; the same bound as a fraction of the {int(w.N_sampled_strata)} ORFs in sampled "
                            f"(non-census) strata with hits (the reviewer's denominator)"),
            dict(name=f"{pre}_hitless_frac", value=f"{h.ub95_frac:.4g}",
                 definition=f"{lab}; one-sided 95 % upper bound on the fraction of the {int(h.N_population)} hit-less "
                            f"ORFs that would gain a fixed-rule anchor uncapped ({int(h.n_sampled)} re-searched)"),
            dict(name=f"saturation_{sh}_anchors_lost", value=str(int(w.lost_hsps_fixed_anchor + h.lost_hsps_fixed_anchor)),
                 definition=f"{lab}; lost HSPs (in the uncapped result, not in pass 1) that are anchors under the "
                            f"fixed rule, all non-saturated strata"),
            dict(name=f"saturation_{sh}_lost_hsps", value=str(int(w.lost_hsps + h.lost_hsps)),
                 definition=f"{lab}; all lost HSPs in non-saturated strata ({int(w.n_sampled + h.n_sampled)} ORFs)"),
            dict(name=f"saturation_{sh}_lost_hsps_bits63", value=str(int(w.lost_hsps_bits_ge63 + h.lost_hsps_bits_ge63)),
                 definition=f"{lab}; lost HSPs with bit score >= 63 regardless of identity / length"),
        ]
        for r in rows[-7:]:
            r["source_file"] = source
    return rows


def _read(p):
    return pd.read_csv(p, sep="\t", low_memory=False)


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sp = ap.add_subparsers(dest="cmd", required=True)
    r = sp.add_parser("recount")
    r.add_argument("--dataset", required=True)
    r.add_argument("--check", nargs="+", required=True, help="check_per_stratum tables of the runs")
    r.add_argument("--lost", nargs="+", required=True, help="lost_hsps tables of the same runs")
    r.add_argument("--population", help="table with stratum + population column (overrides N_population)")
    r.add_argument("--population-col", default="N_population_final_dataset")
    r.add_argument("--out", required=True)
    b = sp.add_parser("bound")
    b.add_argument("--table", nargs="+", required=True)
    b.add_argument("--out", required=True)
    kn = sp.add_parser("keynumbers", help="key-number rows (upsert-tsv format) from a bound table")
    kn.add_argument("--bound", required=True); kn.add_argument("--out", required=True)
    kn.add_argument("--dataset", nargs="*", help="restrict to these datasets")
    pr = sp.add_parser("production", help="per-dataset production saturation statistics table")
    pr.add_argument("--saturation", nargs="+", required=True, help="results/loci_next/<ds>/<ds>.saturation.tsv")
    pr.add_argument("--out", required=True)
    a = ap.parse_args(argv)
    if a.cmd == "keynumbers":
        res = _read(a.bound)
        if a.dataset:
            res = res[res.dataset.isin(a.dataset)]
        pd.DataFrame(key_number_rows(res, a.bound), columns=["name", "value", "definition", "source_file"]).to_csv(
            a.out, sep="\t", index=False)
        return
    if a.cmd == "production":
        res = production([_read(x) for x in a.saturation])
        Path(a.out).parent.mkdir(parents=True, exist_ok=True)
        res.to_csv(a.out, sep="\t", index=False)
        print(res.T.to_string())
        return
    if a.cmd == "recount":
        pop = None
        if a.population:
            t = _read(a.population)
            pop = dict(zip(t.stratum, t[a.population_col]))
        per = recount(a.dataset, [_read(x) for x in a.check], [_read(x) for x in a.lost], pop)
        Path(a.out).parent.mkdir(parents=True, exist_ok=True)
        per.to_csv(a.out, sep="\t", index=False)
        print(per.to_string(index=False))
    else:
        res = bound(pd.concat([_read(x) for x in a.table], ignore_index=True))
        Path(a.out).parent.mkdir(parents=True, exist_ok=True)
        tmp = a.out + ".tmp"
        res.to_csv(tmp, sep="\t", index=False)
        os.replace(tmp, a.out)
        print(res[res.row_type != "stratum"].to_string(index=False))


if __name__ == "__main__":
    main()
