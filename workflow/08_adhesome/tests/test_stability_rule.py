"""The call-stability rule on synthetic families (every gene set has 10,000 gene models, so per-10k = count)."""
import pandas as pd

TAGS = ["tsol_wbps", "tsag", "tasi", "tmul", "htae", "emul", "egra", "hmic", "mcor", "sman", "smed", "mlig",
        "mlig_c95", "hsap", "sscr"]
TAEN = TAGS[:7]


def make(lib, fam_counts, busco=None, core=None):
    """fam_counts: {(family, definition): {tag: n}} -> long table with all denominators."""
    rows = []
    for (f, d), n in fam_counts.items():
        for t in TAGS:
            rows.append(dict(family_id=f, tier="x", species_tag=t, group="", definition=d, count_mode="multilabel",
                             n_genes=n[t], proteome_genes=10000))
    busco = busco or {t: 0.8 for t in TAGS}
    core = core or {t: 2000 for t in TAGS if t not in ("hsap", "sscr")}
    cnt, U = lib.add_denominators(pd.DataFrame(rows), busco, core)
    ps = lib.pseudo_counts(U, [t for t in TAGS if t != "mlig"])
    return cnt, ps


def counts(taen, other, smed, mlig, hosts):
    d = {t: taen for t in TAEN}
    d.update(hmic=other, mcor=other, sman=other, smed=smed, mlig=mlig, mlig_c95=mlig, hsap=hosts, sscr=hosts)
    return d


def final(S, f):
    x = S[S.family_id == f].call_stable.unique()
    assert len(x) == 1
    return x[0]


def test_stable_depletion(lib, policy):
    c = counts(1, 1, 20, 20, 30)
    cnt, ps = make(lib, {("A", "strict"): c, ("A", "permissive"): c})
    L, S = lib.stability_table(cnt, policy, ps)
    assert final(S, "A") == "depleted_vs_freeliving_and_hosts_stable"
    assert (S.n_pass == S.n_conditions).all()


def test_flips_under_completeness_adjustment(lib, policy):
    # per 10k: Taeniidae 4.5, free-living 10 -> log2(5/10.5) = -1.07 (depleted); hosts 40
    # BUSCO C: Taeniidae 0.5, free-living 0.95 -> adjusted 9 vs 10.5 -> log2 = -0.2 (not depleted)
    c = {t: 4.5 for t in TAEN}
    c.update(hmic=4, mcor=4, sman=4, smed=10, mlig=10, mlig_c95=10, hsap=40, sscr=40)
    busco = {t: (0.5 if t in TAEN else 0.95) for t in TAGS}
    busco["mlig"] = 0.95
    cnt, ps = make(lib, {("B", "strict"): c, ("B", "permissive"): c}, busco=busco)
    L, S = lib.stability_table(cnt, policy, ps)
    r = S[(S.family_id == "B") & (S.definition == "strict")].iloc[0]
    assert r.call_per_10k_genes == "depleted"
    assert r.call_per_10k_complete_adj == "none"
    assert final(S, "B") == "call_not_stable"
    assert "per_10k_complete_adj" in r.failing_conditions


def test_flips_between_strict_and_permissive(lib, policy):
    strict = counts(1, 1, 20, 20, 30)
    perm = counts(15, 15, 20, 20, 30)     # permissive: no depletion
    cnt, ps = make(lib, {("C", "strict"): strict, ("C", "permissive"): perm})
    L, S = lib.stability_table(cnt, policy, ps)
    assert final(S, "C") == "call_not_stable"
    rs = S[(S.family_id == "C") & (S.definition == "strict")].iloc[0]
    assert rs.stable_within_this_definition == "yes"
    assert "definition: permissive=" in rs.failing_conditions and "strict=" not in rs.failing_conditions.split("|")[1]


def test_depends_on_mlig_only(lib, policy):
    # depleted relative to M. lignano only: Taeniidae 3, smed 3, mlig 40 -> with mlig excluded no call
    c = counts(3, 3, 3, 40, 40)
    cnt, ps = make(lib, {("D", "strict"): c, ("D", "permissive"): c})
    L, S = lib.stability_table(cnt, policy, ps)
    r = S[S.definition == "strict"].iloc[0]
    assert r.call_mlig_collapsed == "depleted" and r.call_mlig_excluded == "none"
    assert final(S, "D") == "call_not_stable"


def test_stable_expansion_and_leave_one_out(lib, policy):
    c = counts(30, 2, 2, 2, 2)
    cnt, ps = make(lib, {("E", "strict"): c, ("E", "permissive"): c})
    L, S = lib.stability_table(cnt, policy, ps)
    assert final(S, "E") == "expanded_in_taeniids_stable"
    # one taeniid with a low count breaks 'every Taeniidae value > max other flatworm' unless it is left out
    c2 = dict(c); c2["egra"] = 1
    cnt, ps = make(lib, {("F", "strict"): c2, ("F", "permissive"): c2})
    L, S = lib.stability_table(cnt, policy, ps)
    r = S[S.definition == "strict"].iloc[0]
    assert r.call_drop_egra == "expanded" and r.call_base_collapsed == "none"
    assert final(S, "F") == "call_not_stable"


def test_absent_everywhere(lib, policy):
    c = counts(0, 0, 0, 0, 0)
    cnt, ps = make(lib, {("G", "strict"): c, ("G", "permissive"): c})
    L, S = lib.stability_table(cnt, policy, ps)
    assert final(S, "G") == "absent_everywhere"


def test_legacy_rule_thresholds(lib):
    # exactly at the threshold: log2((1+0.5)/(2.5+0.5)) = -1 -> depleted (<= -1)
    v = {"t": 1.0, "f": 2.5, "h": 2.5, "o": 2.0}
    r = lib.legacy_rule(v, ["t"], ["o"], ["f"], ["h"], 0.5)
    assert abs(r["log2_T_vs_free"] + 1) < 1e-12 and r["call"] == "depleted"
    # expansion takes precedence (legacy order) and requires strict separation: min T == max O -> no expansion
    v = {"t": 1.0, "f": 2.5, "h": 2.5, "o": 0.0}
    assert lib.legacy_rule(v, ["t"], ["o"], ["f"], ["h"], 0.5)["call"] == "expanded"
    v = {"t": 4.0, "o": 4.0, "f": 0, "h": 0}
    assert lib.legacy_rule(v, ["t"], ["o"], ["f"], ["h"], 0.5)["call"] == "none"
