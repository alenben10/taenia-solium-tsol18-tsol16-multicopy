"""Hand-checked cases for the round-1 screen rules (screenlib). Run:
    python -m pytest -q workflow/09_orthology/tests
No network, no heavy compute; only te_pfam_accessions.tsv and the module-08 rule source are read."""
import math
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import screenlib as sl  # noqa: E402


# ------------------------------------------------------------------ TE flag
@pytest.fixture(scope="module")
def te():
    flag, ctx, tab = sl.load_te_accessions()
    return flag, ctx, tab


def test_te_table_is_well_formed(te):
    flag, ctx, tab = te
    assert tab.pfam_acc.is_unique
    assert set(tab.rule) == {"flag", "rt_context_only", "no"}
    assert {"PF00078", "PF00665", "PF14214", "PF05699", "PF13843"} <= flag     # RVT_1, rve, Helitron, hAT, piggyBac
    assert "PF05485" not in flag                                                # THAP excluded (cellular TFs)
    assert tab.reason.str.len().min() > 10                                      # every row has a reason


def test_te_flag_gene_cases(te):
    flag, ctx, _ = te
    assert sl.te_flag_gene({"PF00078"}, flag, ctx)                       # reverse transcriptase alone
    assert sl.te_flag_gene({"PF00078", "PF00075"}, flag, ctx)            # RT + RNase H
    assert not sl.te_flag_gene({"PF00075"}, flag, ctx)                   # RNase H alone (cellular RNASEH1)
    assert not sl.te_flag_gene({"PF03372"}, flag, ctx)                   # Exo_endo_phos alone (APEX etc.)
    assert not sl.te_flag_gene({"PF05485", "PF00096"}, flag, ctx)        # THAP + zf-C2H2: no
    assert not sl.te_flag_gene(set(), flag, ctx)


def test_te_unit_any_member():
    assert sl.te_flag_unit([False, False, True])
    assert not sl.te_flag_unit([False, False])
    assert not sl.te_flag_unit([])


def test_te_suspect_no_domain():
    assert sl.te_suspect_no_domain(100, 85, 60)          # 85 % domain-less, 60 copies
    assert not sl.te_suspect_no_domain(100, 85, 55)      # too small (boundary 56)
    assert sl.te_suspect_no_domain(100, 80, 56)          # both boundaries inclusive
    assert not sl.te_suspect_no_domain(100, 79, 200)     # enough domains
    assert not sl.te_suspect_no_domain(0, 0, 0)


# ------------------------------------------------------------------ size bins and shares
def test_size_bin_boundaries():
    assert sl.size_bin(1) == ""
    assert sl.size_bin(6) == "2-6" and sl.size_bin(7) == "7-13"
    assert sl.size_bin(55) == "28-55" and sl.size_bin(56) == ">=56"


def test_share_arithmetic_on_toy_table():
    c = pd.DataFrame({"A": [2, 1, 0], "B": [2, 3, 0]}, index=["u1", "u2", "u3"])
    sh = sl.share_matrix(c)
    assert sh.loc["u1", "A"] == 0.5 and sh.loc["u2", "A"] == 0.25
    assert np.isnan(sh.loc["u3", "A"])
    bs = sl.bin_summary(c.iloc[:2], pd.Series(["x", "x"], index=["u1", "u2"]))
    a = bs[bs.species == "A"].iloc[0]
    assert a.pooled_share == pytest.approx(3 / 8)          # (2+1)/(4+4)
    assert a.median_share == pytest.approx((0.5 + 0.25) / 2)
    assert a.relative_yield == pytest.approx(2 * 3 / 8)    # 2 species -> parity 1
    assert a.n_units == 2 and a.copies_total == 8


def test_size_matched_expectation():
    # reference: 10 units of total 10 where A always holds 2 (20 %), plus far-away units of total 1000
    ref = pd.DataFrame({"A": [2] * 10 + [900] * 5, "B": [8] * 10 + [100] * 5})
    res, win = sl.size_matched_expectation({"A": 4, "B": 6}, ref, k=10)
    assert win == dict(n_matched=10, matched_total_min=10, matched_total_max=10)
    a = res.set_index("species").loc["A"]
    assert a.observed_share == pytest.approx(0.4)
    assert a.matched_median_share == pytest.approx(0.2)
    assert a.ratio_obs_to_matched_pooled == pytest.approx(2.0)
    assert a.percentile_in_matched == pytest.approx(100.0)   # higher than every matched unit
    assert a.expected_copies_from_pooled == pytest.approx(2.0)
    res2, _ = sl.size_matched_expectation({"A": 2, "B": 8}, ref, k=10)
    assert res2.set_index("species").loc["A"].percentile_in_matched == pytest.approx(50.0)   # all ties -> mid-rank


# ------------------------------------------------------------------ expansion classes
def cnt(**kw):
    d = {s: 0 for s in sl.SPECIES}
    d.update(kw)
    return d


def test_taeniid_restricted_multicopy():
    c = sl.expansion_calls(cnt(tsol_wbps=3, tsag=4, emul=1))
    assert c["restriction_level"] == "Taeniidae" and c["taeniid_restricted_multicopy"]
    assert c["Taenia_restricted_multicopy"] is False
    # only one species multi-copy -> not multicopy
    c = sl.expansion_calls(cnt(tsol_wbps=3, tsag=1, emul=1))
    assert not c["taeniid_restricted_multicopy"]
    # one H. microstoma gene -> not restricted (negative)
    c = sl.expansion_calls(cnt(tsol_wbps=3, tsag=4, hmic=1))
    assert c["restriction_level"] == "broader" and not c["taeniid_restricted_multicopy"]


def test_taenia_and_tsolium_restricted():
    c = sl.expansion_calls(cnt(tsol_wbps=2, tmul=5))
    assert c["restriction_level"] == "Taenia"
    assert c["Taenia_restricted_multicopy"] and c["taeniid_restricted_multicopy"]
    c = sl.expansion_calls(cnt(tsol_wbps=2))
    assert c["restriction_level"] == "Tsolium" and c["Tsolium_restricted_multicopy"]
    assert not c["Taenia_restricted_multicopy"]           # needs >= 2 Taenia species with >= 2
    c = sl.expansion_calls(cnt(tsol_wbps=1))
    assert not c["Tsolium_restricted_multicopy"]          # single copy (negative)


def test_expanded_in_taeniids():
    # every taeniid 3, refs 1/1/1/0 -> min 3 > max 1, fold (3.5)/(1.25) = 2.8
    c = sl.expansion_calls(cnt(tsol_wbps=3, tsag=3, tasi=3, tmul=3, htae=3, emul=3, egra=3,
                               hmic=1, mcor=1, sman=1, smed=0))
    assert c["expanded_taeniid"] and c["expanded_Taenia"]
    assert c["fold_taeniid_vs_ref"] == pytest.approx(3.5 / 1.25)
    # Echinococcus equal to the reference max -> taeniid rule fails, Taenia rule passes
    c = sl.expansion_calls(cnt(tsol_wbps=6, tsag=6, tasi=6, tmul=6, htae=3, emul=2, egra=2,
                               hmic=2, mcor=1, sman=1, smed=1))
    assert not c["expanded_taeniid"] and c["expanded_Taenia"]
    # above the max but ratio < 2 -> no (negative): taeniid 5, refs 4,4,4,4: 5.5/4.5
    c = sl.expansion_calls(cnt(**{s: 5 for s in sl.TAENIIDAE}, hmic=4, mcor=4, sman=4, smed=4))
    assert not c["expanded_taeniid"]
    # M. lignano is not a reference species: a huge mlig count does not block the call
    c = sl.expansion_calls(cnt(**{s: 4 for s in sl.TAENIIDAE}, mlig=40, sman=1))
    assert c["expanded_taeniid"]


def test_normalised_counts():
    n = sl.normalise_counts({"tsol_wbps": 4, "tmul": 4, "hsap": 2}, {"tsol_wbps": 0.5, "tmul": 2.0})
    assert n == {"tsol_wbps": 8.0, "tmul": 2.0, "hsap": 2}


# ------------------------------------------------------------------ superfamily merge rule on a toy graph
def test_superfamily_merge_rule():
    # OG1 (4 cestode members) - OG2 (2 members): both OG2 members linked (frac smaller = 1) -> merge
    # OG3 (2 members) - OG1: only 1 of 2 linked through a single gene pair -> 50 % but 1 pair -> no merge
    # OG4 (1 member) - OG5 (10 members): single member linked once -> merge (1 pair suffices)
    og_of = {"a1": "OG1", "a2": "OG1", "a3": "OG1", "a4": "OG1", "b1": "OG2", "b2": "OG2", "c1": "OG3", "c2": "OG3",
             "d1": "OG4", **{f"e{i}": "OG5" for i in range(10)}}
    n = {"OG1": 4, "OG2": 2, "OG3": 2, "OG4": 1, "OG5": 10}
    links = pd.DataFrame({"gene_a": ["a1", "a2", "a1", "d1"], "gene_b": ["b1", "b2", "c1", "e3"]})
    pt = sl.og_pair_support(links, og_of, n)
    r = pt.set_index(["og_a", "og_b"])
    assert r.loc[("OG1", "OG2"), "frac_linked_smaller"] == 1.0
    assert r.loc[("OG1", "OG2"), "frac_linked_larger"] == 0.5
    m = sl.superfamily_components(sorted(n), pt, min_frac_smaller=0.5, min_frac_larger=0.0, min_pairs=2)
    assert m["OG1"] == m["OG2"] == "SF:OG1"
    assert m["OG3"] == "SF:OG3"
    assert m["OG4"] == m["OG5"] == "SF:OG4"
    # stricter larger-side requirement splits OG4/OG5 (1/10 linked < 0.2)
    m2 = sl.superfamily_components(sorted(n), pt, min_frac_smaller=0.5, min_frac_larger=0.2, min_pairs=2)
    assert m2["OG4"] != m2["OG5"] and m2["OG1"] == m2["OG2"]


def test_superfamily_ignores_within_og_links():
    og_of = {"a1": "OG1", "a2": "OG1"}
    pt = sl.og_pair_support(pd.DataFrame({"gene_a": ["a1"], "gene_b": ["a2"]}), og_of, {"OG1": 2})
    assert pt.empty


# ------------------------------------------------------------------ tandem arrangement
def test_tandem_clusters():
    g = pd.DataFrame({"gene_id": ["g1", "g2", "g3", "g4", "g5"],
                      "contig": ["c1", "c1", "c1", "c2", "c1"],
                      "start": [100, 5000, 60000, 100, 200000],
                      "end": [2000, 6000, 61000, 900, 201000],
                      "rank": [0, 1, 7, 0, 30]})
    # g1-g2 adjacent (rank diff 1); g2-g3 gap 54 kb and rank diff 6 -> not tandem; g5 far; g4 other contig
    assert sl.tandem_clusters(g) == (2, 1, 2)
    g.loc[2, "start"] = 25000          # now gap g2-g3 = 19 kb <= 20 kb -> cluster of 3
    assert sl.tandem_clusters(g) == (3, 1, 3)


# ------------------------------------------------------------------ uniform topology (module-08 rule)
def test_uniform_topology_rule():
    rules = sl.load_module08_rules()
    hyd = "L" * 22
    body = "MKT" + "S" * 40 + "EDKRN" * 20
    # SP, no TM -> secreted
    assert sl.uniform_topology(body, 20, None, rules)[3] == "secreted"
    # SP + C-terminal hydrophobic tail + PredGPI 0.9 -> gpi_anchored (tail is the GPI signal, not a TM)
    seq = body + "SGSA" + hyd + "K"
    sp, gpi, segs, tcl = sl.uniform_topology(seq, 20, 0.9, rules)
    assert gpi and tcl == "gpi_anchored" and segs == []
    # same protein with PredGPI 0.6 -> the tail counts as TM -> type I
    assert sl.uniform_topology(seq, 20, 0.6, rules)[3] == "type_I_single_pass"
    # no SP, no Met -> unknown N-terminus
    assert sl.uniform_topology("A" + body[1:], None, None, rules)[3] == "unknown_nterm_incomplete"
    assert sl.secreted_or_surface_pred("yes", "multi_pass") == "sp_tm"
    assert sl.secreted_or_surface_pred("no", "multi_pass") == "tm_no_sp"


# ------------------------------------------------------------------ wave 2: explanations and assessment rule
def test_explain_calls_gp50_like():
    # GP50 panel counts: cestode-restricted (H. microstoma 41), Taenia min 25 <= ref max 41 -> not expanded
    c = cnt(tsol_wbps=25, tsag=83, tasi=75, tmul=56, htae=9, emul=24, egra=7, hmic=41)
    e = sl.explain_calls(c)
    assert "restriction=broader" in e and "hmic 41" in e
    assert "expanded_Taenia: fail" in e and "min Taenia 25 <= ref max 41 (hmic)" in e
    assert not sl.expansion_calls(c)["expanded_Taenia"]


def test_explain_calls_pass_and_restricted():
    e = sl.explain_calls(cnt(tsol_wbps=4, tsag=4, tasi=4, tmul=4, htae=1, emul=1, egra=1, hmic=1))
    assert "expanded_Taenia: PASS" in e and "expanded_taeniid: fail" in e
    e = sl.explain_calls(cnt(tsol_wbps=3, tsag=2))
    assert "restriction=Taenia" in e and "2 taeniid species with >= 2 copies" in e


def test_assessment_rule():
    import importlib.util
    spec = importlib.util.spec_from_file_location("s24", Path(__file__).resolve().parents[1] /
                                                  "24_restricted_secretory_families.py")
    m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    A = m.assess
    assert A(True, True, True, False, False, True) == "credible secreted family"
    assert A(True, True, True, True, False, True) == "probable repeat / TE-derived"         # TE wins
    assert A(True, False, True, False, True, True) == "probable annotation artefact"
    assert A(True, False, True, False, False, True) == "cannot tell (missing: transcription)"
    assert A(True, True, True, False, True, True).startswith("cannot tell (artefact-flagged")
    assert A(True, True, True, False, False, False) == "cannot tell (no T. solium member)"
