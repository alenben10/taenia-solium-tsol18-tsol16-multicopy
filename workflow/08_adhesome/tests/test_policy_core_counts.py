"""M. lignano collapsing, leave-one-out flatworm core, membership override, denominators, withdrawn-statistics
arithmetic and Clopper-Pearson intervals."""
import math

import numpy as np
import pandas as pd
import pytest
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
from adhesome08_testutils import load_script  # noqa: E402


# ------------------------------------------------------------------ M. lignano collapsing
def _genes():
    return pd.DataFrame([
        # cluster C1: g1 strict claudin, g2 permissive-only claudin+egf  -> 1 claudin cluster (strict too)
        dict(species_tag="mlig", gene_id="g1", families="claudin", high_conf_families="claudin", primary_family="claudin",
             in_strict_uniform=1, architecture_class_uniform="classical_cam"),
        dict(species_tag="mlig", gene_id="g2", families="claudin;egf", high_conf_families="claudin;egf",
             primary_family="egf", in_strict_uniform=0, architecture_class_uniform="uncertain"),
        # cluster C2: g3 egf only, not strict, uncertain
        dict(species_tag="mlig", gene_id="g3", families="egf", high_conf_families="egf", primary_family="egf",
             in_strict_uniform=0, architecture_class_uniform="uncertain"),
        # g4 egf (cluster C2 as well)
        dict(species_tag="mlig", gene_id="g4", families="egf", high_conf_families="", primary_family="egf",
             in_strict_uniform=0, architecture_class_uniform="classical_cam"),
    ])


def test_mlig_collapse_any_member_rule(lib):
    g = _genes()
    cm = {"g1": "C1", "g2": "C1", "g3": "C2", "g4": "C2"}
    c = lib.collapse_mlig(g, cm)
    assert sorted(c.gene_id) == ["C1", "C2"]
    r1 = c.set_index("gene_id").loc["C1"]
    assert set(r1.families.split(";")) == {"claudin", "egf"} and r1.in_strict_uniform == 1
    assert r1._strict_hc == "claudin"            # only strict members contribute to the strict definition


def test_mlig_collapsed_counts_and_denominator(lib):
    g = _genes()
    cm = {"g1": "C1", "g2": "C1", "g3": "C2", "g4": "C2"}
    gc = lib.collapse_mlig(g, cm)
    allg = pd.concat([g, gc], ignore_index=True)
    tier = {"claudin": "core_adhesion", "egf": "core_adhesion"}
    prec = {"claudin": 8, "egf": 26}
    cnt = lib.count_long(allg, {"mlig": 4, "mlig_c95": 2}, ["claudin", "egf"], tier, {}, set(), prec)
    k = cnt.set_index(["species_tag", "definition", "count_mode", "family_id"]).n_genes
    assert k[("mlig", "permissive", "multilabel", "egf")] == 3
    assert k[("mlig_c95", "permissive", "multilabel", "egf")] == 2      # both clusters carry egf
    assert k[("mlig_c95", "permissive", "multilabel", "claudin")] == 1
    assert k[("mlig_c95", "strict", "multilabel", "claudin")] == 1
    assert k[("mlig_c95", "strict", "multilabel", "egf")] == 0         # no strict member carries egf
    assert k[("mlig_c95", "permissive", "genes", "ALL_ADHESOME")] == 2
    # primary: lowest precedence among members -> C1 claudin, C2 egf
    assert k[("mlig_c95", "permissive", "primary", "claudin")] == 1
    # R1-37 range for raw mlig, egf: strict 0; + uncertain high-confidence egf genes g2, g3 -> 2
    m = cnt[(cnt.species_tag == "mlig") & (cnt.family_id == "egf") & (cnt.count_mode == "multilabel")]
    assert m.n_genes_strict_lower.iloc[0] == 0 and m.n_genes_strict_upper.iloc[0] == 2
    # collapsed: C1 already strict for claudin (not added), C2 adds egf once
    m = cnt[(cnt.species_tag == "mlig_c95") & (cnt.family_id == "egf") & (cnt.count_mode == "multilabel")]
    assert m.n_genes_strict_upper.iloc[0] == 2


def _mem_table():
    return pd.DataFrame([
        # x: round-0 member that is NOT a member any more, no other family -> leaves the adhesome
        dict(species_tag="tsag", gene_id="x", families="taeniid_onco_antigen", high_conf_families="taeniid_onco_antigen",
             primary_family="taeniid_onco_antigen", in_strict_uniform=1, architecture_class_uniform="taeniid_onco_antigen"),
        # w: former member with another family -> stays, non-strict, primary fn3
        dict(species_tag="tsag", gene_id="w", families="taeniid_onco_antigen;fn3", high_conf_families="taeniid_onco_antigen;fn3",
             primary_family="taeniid_onco_antigen", in_strict_uniform=1, architecture_class_uniform="taeniid_onco_antigen"),
        # y: generic fn3 gene that becomes a member -> OAF label, strict, primary OAF
        dict(species_tag="tsag", gene_id="y", families="fn3", high_conf_families="fn3", primary_family="fn3",
             in_strict_uniform=0, architecture_class_uniform="uncertain")])


def test_membership_override(lib):
    out, missing, rep = lib.apply_membership(_mem_table(), {("tsag", "y"), ("tsag", "z")}, {("tsag", "y")},
                                             {"taeniid_onco_antigen": 1, "fn3": 25})
    o = out.set_index("gene_id")
    assert "x" not in o.index                                       # former member without other family: dropped
    assert o.loc["w", "families"] == "fn3" and o.loc["w", "in_strict_uniform"] == 0 and o.loc["w", "primary_family"] == "fn3"
    assert o.loc["y", "families"] == "fn3;taeniid_onco_antigen"
    assert o.loc["y", "in_strict_uniform"] == 1 and o.loc["y", "primary_family"] == "taeniid_onco_antigen"
    assert missing == [("tsag", "z")]
    assert o.loc["z", "families"] == "taeniid_onco_antigen" and o.loc["z", "in_strict_uniform"] == 1
    assert set(rep.change) == {"former_member", "new_member_in_per_gene_table", "new_member_missing_from_per_gene_table",
                               "OAF_oncA_mixed (in both tables)"}


def test_mixed_genes_counted_in_both_rows(lib):
    out, _, _ = lib.apply_membership(_mem_table(), {("tsag", "y")}, {("tsag", "y")}, {"taeniid_onco_antigen": 1, "fn3": 25})
    tier = {"taeniid_onco_antigen": "core_adhesion", "fn3": "core_adhesion"}
    cnt = lib.count_long(out, {"tsag": 10000}, ["taeniid_onco_antigen", "fn3"], tier, {}, {("tsag", "y")},
                         {"taeniid_onco_antigen": 1, "fn3": 25})
    k = cnt[cnt.count_mode != "primary"].set_index(["definition", "family_id"]).n_genes
    for d in ("permissive", "strict"):
        assert k[(d, "taeniid_onco_antigen")] == 1 and k[(d, "oncA_like_FnIII_group")] == 1
    assert k[("permissive", "fn3_excl_onco_antigen")] == 1           # w only (y is OAF)
    assert k[("permissive", "fn3_excl_oaf_and_oncA_like")] == 1      # w only
    assert k[("permissive", "ALL_ADHESOME")] == 2 and k[("strict", "ALL_ADHESOME")] == 1


def test_denominators(lib):
    f = lib.unit_factors(proteome_genes=12500, busco_c=0.5, core_complete=2000)
    assert f["per_10k_genes"] == pytest.approx(0.8)
    assert f["per_10k_complete_adj"] == pytest.approx(1.6)
    assert f["per_1k_busco_complete"] == pytest.approx(1000 / (0.5 * 672))
    assert f["per_1k_core_complete"] == pytest.approx(0.5)
    h = lib.unit_factors(20000, 1.0, float("nan"))
    assert math.isnan(h["per_1k_core_complete"])


# ------------------------------------------------------------------ flatworm core
@pytest.fixture(scope="module")
def core():
    return load_script("07_flatworm_core.py")


def test_core_leave_one_out_excludes_focal(core):
    others = [f"s{i}" for i in range(10)]
    hogs = {
        "H1": {**{s: ["g"] for s in others}, "X": []},                       # single in 10/10 others, X missing
        "H2": {**{s: ["g"] for s in others[:8]}, **{s: [] for s in others[8:]}, "X": ["x"]},   # 8/10 -> not core
        "H3": {**{s: ["g"] for s in others[:9]}, others[9]: ["a", "b"], "X": ["x1", "x2"]},   # 9/10 -> core
    }
    c = core.core_hogs(hogs, others, 9)
    assert c == ["H1", "H3"]
    # all-species version with X included as reference: H1 has X = 0 -> 10/11 single -> core at >= 10
    assert core.core_hogs(hogs, others + ["X"], 10) == ["H1"]


def test_core_status_classification(core):
    assert core.classify(0, np.nan, [100, 100])[0] == "missing"
    assert core.classify(2, np.nan, [100, 100])[0] == "duplicated"
    assert core.classify(1, 59, [100, 100])[0] == "fragmented"
    assert core.classify(1, 60, [100, 100])[0] == "complete"         # ratio exactly 0.6 is not fragmented
    st, r = core.classify(1, 150, [80, 100, 120])
    assert st == "complete" and r == pytest.approx(1.5)


# ------------------------------------------------------------------ withdrawn statistics
def test_minimum_exact_p_and_q():
    w = load_script("53_withdrawn_statistics.py")
    p = w.min_exact_p(7, 5)
    assert p == pytest.approx(2 / 792)
    assert w.min_bh_q(p, 20) == pytest.approx(0.0505, abs=5e-5)
    assert w.min_bh_q(p, 20, n_separated=20) == pytest.approx(p)
    from scipy.stats import mannwhitneyu
    assert mannwhitneyu([5, 6, 7, 8, 9, 10, 11], [0.1, 0.2, 0.3, 0.4, 0.5], method="exact").pvalue == pytest.approx(p)
    assert w.mwu_method([1, 2, 3], [0, 0, 4]) == "asymptotic(tie-corrected)"
    assert w.mwu_method([1, 2, 3], [5, 6, 7]) == "exact"


def test_clopper_pearson():
    a = load_script("55_ips_ascertainment.py")
    lo, hi = a.clopper_pearson(0, 10)
    assert lo == 0 and hi == pytest.approx(1 - 0.025 ** (1 / 10))
    lo, hi = a.clopper_pearson(9, 10)
    assert lo == pytest.approx(0.5550, abs=1e-4) and hi == pytest.approx(0.99747, abs=1e-4)
    from statsmodels.stats.proportion import proportion_confint
    assert a.clopper_pearson(7, 23) == pytest.approx(proportion_confint(7, 23, method="beta"))
