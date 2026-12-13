"""Round 2 family assignment from the domain on the locus (workflow/04_loci_next/locus_family.py) + key_numbers.py.

Synthetic fixtures only (the real config/adhesion_families.tsv is read; it is a small repository file). The checks on
the real WBPS re-derivation are skipped when results/loci_next/tsol_wbps/ does not exist."""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

REPO = Path(__file__).resolve().parents[2]
NEXT = REPO / "workflow" / "04_loci_next"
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


LF = _load("locus_family_next", NEXT / "locus_family.py")
KN = _load("key_numbers_next", NEXT / "key_numbers.py")
CFG = LF.load_config(REPO / "config" / "adhesion_families.tsv")
SPECTRIN = "PF00435"  # dystrophin (legacy_not_adhesion) signature
VIMENTIN = "PF00038"


# ------------------------------------------------------------------------------------------------ configuration
def test_config_routes_match_gene_level_truth_set():
    fam = pd.read_csv(REPO / "config" / "adhesion_families.tsv", sep="\t")
    pf = {r.family_id: set(str(r.pfam_accessions).split(";")) - {"nan", ""} for r in fam.itertuples()}
    broute = {r.family_id for r in fam.itertuples() if str(r.b_route).lower() == "yes" and pf[r.family_id]}
    assert set(CFG["pfam_route"]) == broute  # same definition as benchmark_gene_models.pfam_truth
    legacy = set(fam.family_id[fam.tier == "legacy_not_adhesion"])
    assert legacy and not (legacy & set(CFG["pfam_route"]))
    assert legacy <= set(CFG["info_route"])
    for f in ("selectin", "catenin", "alpha_catulin", "cam_named", "lectin_other"):
        assert f in CFG["no_route"]
    assert LF.OAF_FAMILY not in CFG["pfam_route"] and LF.OAF_FAMILY in CFG["unit_route"]


def test_oncA_precedence_just_before_fn3():
    p = CFG["precedence"]
    assert p["igsf"] < p[LF.ONCA_FAMILY] < p["fn3"]
    assert not any(p["fn3"] - 1 < v < p["fn3"] for f, v in p.items() if f != LF.ONCA_FAMILY)
    assert p[LF.OAF_FAMILY] == min(p.values())


# ------------------------------------------------------------------------------------------------ the rule
@pytest.mark.parametrize("accs,n_oaf,n_onca,prim,basis,fams,info", [
    ({"PF00041"}, 0, 0, "fn3", "pfam_domain", "fn3", ""),
    ({"PF00041", "PF00028"}, 0, 0, "cadherin", "pfam_domain", "cadherin;fn3", ""),           # precedence
    ({"PF00041", "PF00047"}, 0, 0, "igsf", "pfam_domain", "igsf;fn3", ""),
    ({SPECTRIN}, 0, 0, LF.UNCONFIRMED, "none", "", "dystrophin"),                              # legacy never confirms
    ({SPECTRIN, "PF00041"}, 0, 0, "fn3", "pfam_domain", "fn3", "dystrophin"),
    ({VIMENTIN, "PF00169"}, 0, 0, LF.UNCONFIRMED, "none", "", "vimentin;ph_domain"),
    (set(), 1, 0, LF.OAF_FAMILY, "oaf_unit_rule", LF.OAF_FAMILY, ""),
    ({"PF00041", "PF00028"}, 2, 0, LF.OAF_FAMILY, "oaf_unit_rule", f"{LF.OAF_FAMILY};cadherin;fn3", ""),
    (set(), 0, 1, LF.ONCA_FAMILY, "oncA_like_unit_rule", LF.ONCA_FAMILY, ""),
    ({"PF00041"}, 0, 2, LF.ONCA_FAMILY, "oncA_like_unit_rule", f"{LF.ONCA_FAMILY};fn3", ""),
    ({"PF00028"}, 0, 1, "cadherin", "pfam_domain", f"cadherin;{LF.ONCA_FAMILY}", ""),       # cadherin wins over oncA
    (set(), 1, 1, LF.OAF_FAMILY, "oaf_unit_rule", LF.OAF_FAMILY, ""),                         # mixed: OAF, no oncA group
    (set(), 0, 0, LF.UNCONFIRMED, "none", "", ""),
    ({"PF99999"}, 0, 0, LF.UNCONFIRMED, "none", "", ""),                                       # non-adhesion domain
])
def test_assign_one(accs, n_oaf, n_onca, prim, basis, fams, info):
    d = LF.assign_one(accs, n_oaf, n_onca, CFG)
    assert d["family_locus"] == prim
    assert d["family_locus_basis"] == basis
    assert d["families_on_locus"] == fams
    assert d["domain_confirmed"] == (prim != LF.UNCONFIRMED)
    assert d["non_adhesion_config_families_on_locus"] == info


def _units():
    """synthetic module-10 classifier output for 6 locus proteins"""
    P = pd.DataFrame([
        dict(protein="L1", family_class="OAF_member", family_class_incl_same_species="OAF_member", n_units=1, n_OAF_units=1, n_oncA_like_units=0),
        dict(protein="L2", family_class="oncA_like", family_class_incl_same_species="oncA_like", n_units=2, n_OAF_units=0, n_oncA_like_units=2),
        dict(protein="L3", family_class="generic_FnIII", family_class_incl_same_species="generic_FnIII", n_units=1, n_OAF_units=0, n_oncA_like_units=0),
        dict(protein="L4", family_class="FnIII_ambiguous", family_class_incl_same_species="OAF_member", n_units=1, n_OAF_units=0, n_oncA_like_units=0),
        dict(protein="L5", family_class="family_associated_noFnIII", family_class_incl_same_species="family_associated_noFnIII", n_units=0, n_OAF_units=0, n_oncA_like_units=0),
    ])
    U = pd.DataFrame([
        dict(protein="L1", unit_class="OAF", top_class="OAF", best_bits=60.0, margin=25.0),
        dict(protein="L2", unit_class="oncA_like", top_class="oncA_like", best_bits=70.0, margin=30.0),
        dict(protein="L2", unit_class="oncA_like", top_class="oncA_like", best_bits=80.0, margin=12.0),
        dict(protein="L3", unit_class="generic_FnIII", top_class="generic_FnIII", best_bits=40.0, margin=15.0),
        dict(protein="L4", unit_class="unassigned", top_class="OAF", best_bits=35.0, margin=4.0),
    ])
    return P, U


def _loci(ids, vote):
    return pd.DataFrame(dict(locus_id=ids, family=vote, family_vote_frac=0.8, best_target_family=vote))


def test_unit_route_and_unit_classes_recorded():
    P, U = _units()
    US = LF.unit_summary(P, U)
    L = _loci(["L1", "L2", "L3", "L4", "L5", "L6"], ["fn3", "fn3", "fn3", "igsf", "taeniid_onco_antigen", "selectin"])
    pf = pd.DataFrame(dict(seq_id=["L3", "L2"], pfam_acc=["PF00041.30", "PF00041.30"]))
    F = LF.assign(L, pf, US, CFG).set_index("locus_id")
    assert F.loc["L1", "family_locus"] == LF.OAF_FAMILY and F.loc["L1", "family_locus_basis"] == "oaf_unit_rule"
    assert F.loc["L1", "best_oaf_unit_bits"] == 60.0
    assert F.loc["L2", "family_locus"] == LF.ONCA_FAMILY and F.loc["L2", "families_on_locus"] == f"{LF.ONCA_FAMILY};fn3"
    assert F.loc["L2", "best_oncA_like_unit_bits"] == 80.0 and F.loc["L2", "n_oncA_like_units"] == 2
    # generic unit confirms nothing; fn3 only through PF00041
    assert F.loc["L3", "family_locus"] == "fn3" and F.loc["L3", "family_locus_basis"] == "pfam_domain"
    assert F.loc["L3", "fn3_unit_class"] == "generic_FnIII"
    # ambiguous (sub-margin OAF top class) and noFnIII: unconfirmed, class recorded
    assert F.loc["L4", "family_locus"] == LF.UNCONFIRMED and F.loc["L4", "fn3_unit_class"] == "FnIII_ambiguous"
    assert F.loc["L4", "fn3_unit_class_incl_same_species"] == "OAF_member"
    assert F.loc["L4", "best_family_unit_top_class"] == "OAF" and F.loc["L4", "best_family_unit_margin"] == 4.0
    assert F.loc["L5", "family_locus"] == LF.UNCONFIRMED and F.loc["L5", "fn3_unit_class"] == "family_associated_noFnIII"
    assert F.loc["L6", "fn3_unit_class"] == "none" and not F.loc["L6", "domain_confirmed"]
    # library columns: vote agreement only where confirmed; confirmability of the vote family
    assert F.loc["L3", "library_vote_agrees"] == True  # noqa: E712
    assert F.loc["L1", "library_vote_agrees"] == False  # noqa: E712
    assert pd.isna(F.loc["L4", "library_vote_agrees"])
    assert not F.loc["L6", "library_vote_family_confirmable_on_locus"]  # selectin: name-only
    assert F.loc["L5", "library_vote_family_confirmable_on_locus"]       # unit route


# ------------------------------------------------------------------------------------------------ final table
def _loci_final():
    n = 6
    return pd.DataFrame(dict(
        locus_id=[f"L{i}" for i in range(1, n + 1)], family=["fn3", "fn3", "cadherin", "igsf", "collagen", "fn3"],
        family_vote_frac=0.9, best_target_family="fn3", family_cluster="fn3", family_vote_frac_cluster=0.9,
        family_distribution_topk="fn3:1", tier="core_adhesion", family_domain_status="confirmed",
        family_confirmed=[True, False, True, False, True, False], adhesome_set=True, adhesome_set_v0=True,
        adhesome_set_v1=True, adhesome_set_v2=False, domain_family="fn3", adhesion_families_with_domain="fn3",
        high_confidence=[True, True, False, True, True, False], high_confidence_v0=True, high_confidence_v1=[True, True, False, True, True, False],
        high_confidence_v2=False, clean=True, annotation_status="annotated"))


def test_build_final_renames_drops_and_domain_confirmed_set():
    L = _loci_final()
    fam = pd.DataFrame(dict(locus_id=L.locus_id, family_locus=["fn3", LF.UNCONFIRMED, "cadherin", LF.UNCONFIRMED, "collagen", LF.OAF_FAMILY],
                            domain_confirmed=[True, False, True, False, True, True], library_vote_family=L.family))
    F = LF.build_final(L, fam)
    assert LF.forbidden_columns(F.columns) == []
    for c in ("family", "family_vote_frac", "best_target_family", "family_cluster", "adhesome_set", "family_confirmed",
              "family_domain_status", "adhesome_set_v1", "domain_family"):
        assert c not in F.columns
    for c in ("library_vote_family", "library_vote_frac", "library_best_target_family", "library_vote_family_cluster",
              "library_vote_family_domain_confirmed", "library_vote_family_domain_status", "library_vote_tier"):
        assert c in F.columns
    assert list(F.library_vote_family) == list(L.family)
    assert list(F.high_confidence) == list(L.high_confidence)  # hc untouched
    assert list(F.domain_confirmed_set) == [True, False, False, False, True, False]
    assert list(F.domain_confirmed_set_v1) == list(F.domain_confirmed_set)
    assert (F.locus_rule_id == LF.LOCUS_RULE_ID).all()
    G = LF.build_final(L, fam, annotated=False)
    assert set(G.annotation_status) == {"not_applicable_no_annotation"}
    assert set(G.annotation_status_validate) == {"annotated"}


def test_build_final_refuses_forbidden_column():
    L = _loci_final()
    fam = pd.DataFrame(dict(locus_id=L.locus_id, family_locus="fn3", domain_confirmed=True, family_confirmed_x=1))
    fam = fam.rename(columns={"family_confirmed_x": "adhesome_set_new"})
    with pytest.raises(AssertionError):
        LF.build_final(L, fam)


# ------------------------------------------------------------------------------------------------ hc unchanged
def _hc_frame():
    """loci for validate_loci.hc_versions: L1 LC + vote-confirmed (excused), L2 LC not confirmed, L3 clean,
    L4 novel without support clusters, L5 E too weak, L6 LC + vote-confirmed but no domain_confirmed."""
    n = 6
    L = pd.DataFrame(dict(
        locus_id=[f"L{i}" for i in range(1, n + 1)], best_chain_evalue=1e-50, best_chain_evalue_std=[1e-50] * 4 + [1e-5, 1e-50],
        best_tcov=0.8, annotation_status=["annotated"] * 3 + ["novel"] + ["annotated"] * 2,
        family_domain_status="confirmed", family_confirmed=[True, False, False, False, False, True], te_domain=False,
        antisense_genes="", n_nonself_targets=5, n_nonself_clusters=[5, 5, 5, 1, 5, 5], n_nonself_taxon_groups_platy_merged=2,
        n_nonself_nonplaty_targets=1, mito_contig=False, self_only=False, repeat_like=False,
        low_complexity=[True, True, False, False, False, True]))
    V = LF._validate_module()
    X = L.copy()
    V.hc_versions(X, LF.hc_args())
    L["high_confidence"] = X.high_confidence
    return L


def test_hc_reproduced_and_lc_excuse_sensitivity():
    L = _hc_frame()
    assert list(L.high_confidence) == [True, False, True, False, False, True]
    dom = pd.Series([True, False, False, False, False, False])  # L6: vote-confirmed, not domain-confirmed
    s = LF.hc_excuse_sensitivity(L, dom)
    assert s["hc_recomputed_equals_file"]
    assert s["hc_file"] == 3 and s["hc_with_domain_confirmed_excuse"] == 2
    assert s["n_changed"] == 1 and s["n_loss"] == 1 and s["lost_loci"] == "L6"
    dom2 = pd.Series([True, True, False, False, False, True])  # L2 gains
    s2 = LF.hc_excuse_sensitivity(L, dom2)
    assert s2["n_gain"] == 1 and s2["gained_loci"] == "L2"


# ------------------------------------------------------------------------------------------------ key numbers
def test_key_numbers_upsert_keeps_other_rows(tmp_path):
    f = tmp_path / "k.tsv"
    KN.upsert_many([dict(name="other_agent_row", value=7, definition="kept", source_file="x")], f)
    KN.upsert_many([dict(name="wbps_a", value=0.0634, definition='a "quoted" def', source_file="y")], f)
    KN.upsert_many([dict(name="wbps_a", value=2.0, definition="replaced", source_file="y")], f)
    r = KN.read(f)
    assert set(r) == {"other_agent_row", "wbps_a"}
    assert r["wbps_a"]["value"] == "2" and r["wbps_a"]["definition"] == "replaced"
    assert r["other_agent_row"]["value"] == "7"
    with pytest.raises(ValueError):
        KN.upsert_many([dict(name="bad", value=1, definition="tab\there", source_file="z")], f)


# ------------------------------------------------------------------------------------------------ real data
FINAL_WBPS = REPO / "results" / "loci_next" / "tsol_wbps" / "tsol_wbps.loci_final.tsv"


@pytest.mark.skipif(not FINAL_WBPS.exists(), reason="WBPS fixed-rule re-derivation not present")
def test_real_wbps_final_table():
    F = pd.read_csv(FINAL_WBPS, sep="\t", low_memory=False)
    assert LF.forbidden_columns(F.columns) == []
    hc = F.high_confidence.astype(str).str.lower().eq("true")
    assert hc.sum() == 1450 and (hc & F.annotation_status.eq("novel")).sum() == 47  # round-1 bits/v1, unchanged
    assert F.locus_rule_id.nunique() == 1 and F.locus_rule_id.iloc[0] == LF.LOCUS_RULE_ID
    dc = F.domain_confirmed.astype(str).str.lower().eq("true")
    assert (F.domain_confirmed_set.astype(str).str.lower().eq("true") == (hc & dc)).all()
    assert (dc == F.family_locus.ne(LF.UNCONFIRMED)).all()
    assert set(F.family_locus_basis) <= {"pfam_domain", "oaf_unit_rule", "oncA_like_unit_rule", "none"}
    assert set(F.fn3_unit_class) <= set(LF.FN3_UNIT_CLASSES)
    legacy = {"dystrophin", "vimentin", "ph_domain"}
    assert not (set(F.family_locus) & legacy)
    assert F.novel_locus_filter.isin(["pass", "fail"]).all()


DATASETS = ("tsol_wbps", "tsol_mex", "tsol_hua", "tsol_pun")


@pytest.mark.parametrize("ds", DATASETS)
def test_real_final_tables_contract(ds):
    f = REPO / "results" / "loci_next" / ds / f"{ds}.loci_final.tsv"
    if not f.exists():
        pytest.skip(f"{ds} not re-derived")
    F = pd.read_csv(f, sep="\t", low_memory=False)
    assert LF.forbidden_columns(F.columns) == []
    for c in ("family_locus", "family_locus_basis", "families_on_locus", "domain_confirmed", "fn3_unit_class",
              "n_oaf_units", "n_oncA_like_units", "non_adhesion_config_families_on_locus", "library_vote_family",
              "library_vote_frac", "library_best_target_family", "library_vote_agrees", "domain_confirmed_set",
              "high_confidence", "hc_fail_reasons", "hc_rule", "te_domain", "novel_locus_filter", "region", "locus_rule_id"):
        assert c in F.columns, c
    assert set(F.locus_rule_id) == {LF.LOCUS_RULE_ID}
    b = lambda c: F[c].astype(str).str.lower().eq("true")  # noqa: E731
    assert (b("domain_confirmed_set") == (b("high_confidence") & b("domain_confirmed"))).all()
    assert F.locus_id.is_unique
    rule = REPO / "data" / "loci_next" / ds / "RULE.json"
    if rule.exists():
        import json
        j = json.loads(rule.read_text())
        assert j["locus_rule_id"] == LF.LOCUS_RULE_ID
        assert all(j.get("input_hits_sha256_matches_production", {}).values())


def test_assembly_summary_one_row_per_dataset():
    f = REPO / "results" / "loci_next" / "assembly_summary.tsv"
    if not f.exists():
        pytest.skip("no assembly summary yet")
    S = pd.read_csv(f, sep="\t", dtype=str)
    assert S.dataset.is_unique and set(S.dataset) <= set(DATASETS)
    assert set(S.locus_rule_id) == {LF.LOCUS_RULE_ID}


# ------------------------------------------------------------------------------------------------ TE filter, no baseline
TE = _load("te_repeat_filter_next", NEXT / "te_repeat_filter.py")


def test_te_filter_empty_baseline(tmp_path):
    """assemblies without WBPS-style gene models: empty baseline blast table -> empty copy-number table (round-2 bug
    found on tsol_mex: the merge crashed), and a non-empty baseline still gets 0 for genes without placements."""
    f = tmp_path / "baseline_genes_cds.blastn.tsv"
    f.write_text("")
    cn = TE.copy_numbers(f, {})
    B0 = TE.baseline_table([], cn)
    assert len(B0) == 0 and list(B0.columns) == ["qseqid", "copy_number_50", "copy_number_80"]
    assert B0.copy_number_50.quantile([0.5]).isna().all()
    B1 = TE.baseline_table(["g1|c|1|10", "g2|c|20|30"], pd.DataFrame(dict(qseqid=["g2|c|20|30"], copy_number_50=[2],
                                                                           copy_number_80=[1])))
    assert list(B1.copy_number_50) == [0, 2]
