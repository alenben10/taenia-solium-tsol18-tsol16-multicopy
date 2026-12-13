"""workflow/03_search_next/saturation_stratified_bound.py: Clopper-Pearson arithmetic, the fixed-rule anchor recount,
census handling, the stratified sum (reviewer S3-09: ~552 ORFs = 2.5 % of the 22,101 WBPS ORFs with hits in sampled
strata, 0.3 % of the 2.46 M hit-less ORFs) and the pooled naive comparison row."""
from __future__ import annotations

import sys
from pathlib import Path

import pandas as pd
import pytest

REPO = Path(__file__).resolve().parents[2]
sys.dont_write_bytecode = True


def _load(name, path):
    import importlib.util
    if name in sys.modules:
        return sys.modules[name]
    spec = importlib.util.spec_from_file_location(name, path)
    mod = importlib.util.module_from_spec(spec)
    sys.modules[name] = mod
    spec.loader.exec_module(mod)
    return mod


SB = _load("saturation_stratified_bound", REPO / "workflow" / "03_search_next" / "saturation_stratified_bound.py")

# WBPS pooled round-1 strata: (stratum, n re-searched, population N, census)
WBPS = [("nb_acc", 45, 45, True), ("nb_rank", 464, 464, True), ("acc100_999_deep", 105, 219, False),
        ("acc10_99_deep", 95, 290, False), ("acc1_9_deep", 95, 129, False), ("acc100_999_shallow", 65, 323, False),
        ("acc10_99_shallow", 105, 3898, False), ("acc1_9_shallow", 125, 17242, False),
        ("hitless", 1000, 2464666, False)]


def per_table(rows, k=None):
    k = k or {}
    return pd.DataFrame([dict(dataset="d", stratum=s, hit_class=SB.hit_class(s), census=c, n_runs=1, n_sampled=n,
                              N_population=N, pass1_rows_not_reproduced=0, n_orfs_lost_any=0, lost_hsps=0,
                              lost_hsps_bits_ge63=0, lost_hsps_fixed_anchor=0, n_orfs_lost_anchor=k.get(s, 0),
                              best_lost_bits=float("nan")) for s, n, N, c in rows])


def test_cp_upper_values():
    assert SB.cp_upper(0, 125) == pytest.approx(1 - 0.05 ** (1 / 125))
    assert SB.cp_upper(0, 1000) == pytest.approx(0.0029912, abs=1e-7)
    from scipy.stats import binom
    for k, n in ((1, 50), (3, 105), (10, 464)):
        u = SB.cp_upper(k, n)
        assert binom.cdf(k, n, u) == pytest.approx(0.05, abs=1e-9)
    assert SB.cp_upper(4, 4) == 1.0


def test_reviewer_figures_reproduced():
    res = SB.bound(per_table(WBPS))
    t = res[res.row_type == "total_stratified"].set_index("stratum")
    w = t.loc["TOTAL_with_hits"]
    assert w.ub95_orfs == pytest.approx(552, abs=1.0)               # reviewer: ~552 ORFs
    assert w.N_sampled_strata == 22101 and w.ub95_frac_of_sampled_strata == pytest.approx(0.025, abs=5e-4)
    assert w.N_population == 22610                                  # incl. the two census strata (contribute 0)
    assert t.loc["TOTAL_hitless"].ub95_frac == pytest.approx(0.003, abs=1e-4)
    naive = res[res.stratum == "POOLED_NAIVE_with_hits"].iloc[0]
    assert naive.ub95_frac == pytest.approx(SB.cp_upper(0, 1099), abs=1e-6) and naive.ub95_frac < w.ub95_frac


def test_census_contributes_observed_count_and_sampled_strata_scale():
    res = SB.bound(per_table([("nb_rank", 464, 464, True), ("acc1_9_shallow", 50, 17000, False)],
                             k={"nb_rank": 2, "acc1_9_shallow": 1})).set_index("stratum")
    assert res.loc["nb_rank", "ub95_orfs"] == 2.0                   # census: exact, no sampling uncertainty
    assert res.loc["acc1_9_shallow", "ub95_orfs"] == pytest.approx(SB.cp_upper(1, 50) * 17000, abs=0.01)
    assert res.loc["acc1_9_shallow", "est_orfs"] == pytest.approx(340.0)
    assert res.loc["TOTAL_with_hits", "ub95_orfs"] == pytest.approx(2 + SB.cp_upper(1, 50) * 17000, abs=0.02)


def test_saturated_controls_excluded():
    res = SB.bound(per_table([("saturated", 10, 1311, False), ("hitless", 500, 1000000, False)],
                             k={"saturated": 1}))
    tot = res[res.row_type == "total_stratified"]
    assert set(tot.hit_class) == {"hitless", "all_not_saturated"}
    assert tot.n_orfs_lost_anchor.sum() == 0


def test_recount_fixed_rule_anchor():
    rule = dict(min_bits=63, min_pident=30, min_alnlen=50)
    check = pd.DataFrame(dict(stratum=["nb_rank", "hitless", "ALL_NOT_SATURATED_weighted"], n_done=[3, 10, 13],
                              N_population=[3, 1000, 1003], pass1_rows_not_reproduced=[0, 0, 0]))
    lost = pd.DataFrame(dict(orf_key=[1, 1, 2, 3], stratum="nb_rank", bits=[70, 63, 62, 80],
                             pident=[28.3, 30.0, 40.0, 35.0], alnlen=[395, 50, 200, 49]))
    per = SB.recount("d", [check], [lost], rule=rule).set_index("stratum")
    r = per.loc["nb_rank"]
    # 70 bits at 28.3 % fails identity; 63 bits / 30 % / 50 aa passes; 62 bits fails; 80 bits / 49 aa fails length
    assert (r.lost_hsps, r.lost_hsps_bits_ge63, r.lost_hsps_fixed_anchor, r.n_orfs_lost_anchor) == (4, 3, 1, 1)
    assert bool(r.census) and not bool(per.loc["hitless", "census"]) and "ALL_NOT_SATURATED_weighted" not in per.index
    # the rule file is the frozen fixed rule
    assert SB.fixed_anchor() == dict(min_bits=63.0, min_pident=30.0, min_alnlen=50.0)


def test_recount_pools_runs_and_uses_population_override():
    c1 = pd.DataFrame(dict(stratum=["acc1_9_shallow"], n_done=[100], N_population=[14313], pass1_rows_not_reproduced=[0]))
    c2 = pd.DataFrame(dict(stratum=["acc1_9_shallow"], n_done=[25], N_population=[17242], pass1_rows_not_reproduced=[0]))
    empty = pd.DataFrame(columns=["orf_key", "stratum", "bits", "pident", "alnlen"])
    per = SB.recount("d", [c1, c2], [empty], population={"acc1_9_shallow": 17242})
    assert int(per.n_sampled.iloc[0]) == 125 and int(per.N_population.iloc[0]) == 17242 and int(per.n_runs.iloc[0]) == 2
