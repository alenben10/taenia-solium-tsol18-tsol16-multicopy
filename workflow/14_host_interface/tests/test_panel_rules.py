"""Hand-checked tests of the host-interface panel rules (no network, no heavy compute).

Run: python -m pytest -q workflow/14_host_interface/tests
"""
import importlib.util
import math
import sys
from pathlib import Path

import pytest

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
import hilib  # noqa: E402

REPO = hilib.REPO


def dom(acc, a=1, b=100, score=50.0, name=None):
    return dict(pfam_acc=acc, pfam_name=name or acc, env_from=a, env_to=b, domain_score=score)


# ------------------------------------------------------------------ membership rule
def test_single_pfam_membership():
    c = hilib.parse_expression("PF00335")
    assert hilib.is_member({"PF00335"}, c)
    assert hilib.is_member({"PF00335", "PF00001"}, c)          # extra domains do not matter
    assert not hilib.is_member({"PF00001"}, c)
    assert not hilib.is_member(set(), c)


def test_or_membership_enolase():
    c = hilib.parse_expression("PF03952 OR PF00113")
    assert c == [{"PF03952", "PF00113"}]
    assert hilib.is_member({"PF00113"}, c)                     # C-terminal fragment only still counts
    assert hilib.is_member({"PF03952"}, c)
    assert not hilib.is_member({"PF13378"}, c)                 # MR_MLE_C (same clan) is not enolase


def test_architecture_membership_neurexin_iv_caspr():
    c = hilib.parse_expression("PF00754 AND (PF02210 OR PF00054)")
    assert c == [{"PF00754"}, {"PF02210", "PF00054"}]
    assert hilib.is_member({"PF00754", "PF02210", "PF00008"}, c)              # Caspr: discoidin + LamG + EGF
    assert hilib.is_member({"PF00754", "PF00054"}, c)
    assert not hilib.is_member({"PF02210", "PF00008"}, c)                      # classical neurexin: LamG + EGF only
    assert not hilib.is_member({"PF00754", "PF00008"}, c)                      # discoidin without LamG (e.g. F5/F8)


def test_caspr_rule_selects_exactly_the_human_cntnap_genes():
    """Hand-checked on the real human Pfam table: the 7 hits are CNTNAP1 (HGNC:8011), CNTNAP2 (13830),
    CNTNAP3 (13834), CNTNAP4 (18747), CNTNAP5 (18748), CNTNAP3B (32035), CNTNAP3C (53878)."""
    panel = {r["family_id"]: r for r in hilib.load_panel()}
    doms = hilib.load_domains("hsap")
    got = hilib.members(doms, panel["neurexin_iv_caspr"]["clauses"])
    assert got == sorted(f"HGNC:{i}" for i in (8011, 13830, 13834, 18747, 18748, 32035, 53878))


def test_bad_expression_rejected():
    for bad in ("", "tetraspanin", "PF00335 AND name:GP50", "PF0033"):
        with pytest.raises(ValueError):
            hilib.parse_expression(bad)


def test_panel_config_is_domain_defined_and_separate_from_adhesion_config():
    panel = hilib.load_panel()           # also checks expression == pfam_accessions for every row
    adh = hilib.read_tsv(REPO / "config/adhesion_families.tsv")
    assert not {r["family_id"] for r in panel} & {r["family_id"] for r in adh}
    for r in panel:
        assert r["definition_type"] in {"pfam", "pfam_architecture", "profile_hmm"}
        assert "[PMID " in r["key_reference"], r["family_id"]
        assert r["panel_group"] in {"host_interface", "adhesion_candidate_not_in_config", "junction_context",
                                    "moonlighting_context"}
    must = {"tetraspanin", "gp50", "taeniidae_antigen_8kDa", "kunitz", "papain_c1", "fasciclin", "glypican",
            "syndecan", "cd36", "innexin", "enolase", "annexin", "protein_14_3_3"}
    assert must <= {r["family_id"] for r in panel}


# ------------------------------------------------------------------ counting rule
def test_counting_is_multilabel_gene_level():
    doms = {"g1": [dom("PF00335"), dom("PF00335", 120, 200)],        # two tetraspanin domains = ONE gene
            "g2": [dom("PF00014"), dom("PF00335", 300, 400)],        # in both families
            "g3": [dom("PF00014")],
            "g4": [dom("PF00001")]}
    tsp = hilib.members(doms, hilib.parse_expression("PF00335"))
    kun = hilib.members(doms, hilib.parse_expression("PF00014"))
    assert tsp == ["g1", "g2"] and kun == ["g2", "g3"]
    assert hilib.member_evidence(doms["g1"], hilib.parse_expression("PF00335")) == (50.0, 2)
    assert hilib.per_10k(len(tsp), 12356) == pytest.approx(1.6186, abs=1e-4)


def test_log2_ratio_pseudocount():
    # module-08 statistic: log2((mean Taeniidae + 0.5) / (mean other + 0.5)), rates per 10k genes
    assert hilib.log2_ratio([10, 10], [0, 0]) == pytest.approx(math.log2(21))
    assert hilib.log2_ratio([1, 3], [2, 2]) == pytest.approx(0.0)
    assert hilib.log2_ratio([0], [1.5]) == pytest.approx(-2.0)


def test_architecture_string():
    ds = [dom("a", 1, 10, name="Inhibitor_I29"), dom("b", 20, 200, name="Peptidase_C1"),
          dom("c", 210, 300, name="EGF"), dom("c", 310, 350, name="EGF")]
    assert hilib.architecture_string(ds) == "Inhibitor_I29-Peptidase_C1-EGFx2"
    assert hilib.architecture_string([]) == "none"


# ------------------------------------------------------------------ GP50 / taeniid-seeded threshold rule
def test_seeded_family_ceiling_margin():
    assert hilib.ceiling_margin(27.4, 12.0) == dict(margin=15.4, status="ga_above_ceiling")
    assert hilib.ceiling_margin(27.4, None) == dict(margin="NA", status="no_noncestode_hit")
    assert hilib.ceiling_margin(20.0, 25.5) == dict(margin=-5.5, status="noncestode_reaches_GA")
    assert hilib.ceiling_margin(20.0, 20.0)["status"] == "noncestode_reaches_GA"


# ------------------------------------------------------------------ uniform topology (module-08 functions)
TM = "LLLLVVVVIIIILLLLVVVVAA"   # 22 strongly hydrophobic residues


def test_kd_segments_and_topo_from_module08():
    seq = "M" + "S" * 59 + TM + "K" * 60
    segs = hilib.kd_segments(seq)
    assert len(segs) == 1 and segs[0][0] > 30
    assert hilib.kd_segments("M" + TM + "K" * 100) == []          # first 30 aa ignored (signal anchor / SP)
    assert hilib.topo("yes", False, [], 200)[0] == "secreted"
    assert hilib.topo("yes", True, [], 200)[0] == "gpi_anchored"
    assert hilib.topo("unknown", False, [], 200)[0] == "unknown_nterm_incomplete"
    assert hilib.topo("no", False, [(50, 70, "?"), (90, 110, "?")], 200)[0] == "multi_pass"


def test_uniform_topology_calls():
    seq = "M" + "S" * 59 + TM + "K" * 60
    sp = {"p1": (1, 20, 0.9)}
    t = hilib.uniform_topology("p1", seq, sp, {})                  # SP + 1 TM
    assert t["topology_class_uniform"] == "type_I_single_pass" and t["secreted_or_membrane"] == "yes"
    t = hilib.uniform_topology("p2", "M" + "S" * 150, sp, {})      # no SP, no TM, has Met
    assert t["topology_class_uniform"] == "no_sp_no_tm" and t["secreted_or_membrane"] == "no"
    t = hilib.uniform_topology("p3", "S" * 150, sp, {})            # no Met: N-terminus incomplete
    assert t["topology_class_uniform"] == "unknown_nterm_incomplete" and t["secreted_or_membrane"] == "no"
    # GPI: PredGPI >= 0.70 with SP; the C-terminal hydrophobic GPI signal is not a TM anchor
    gseq = "M" + "S" * 100 + "K" * 9 + TM
    t = hilib.uniform_topology("p4", gseq, {"p4": (1, 20, 0.9)}, {"p4": (100, 110, 0.95)})
    assert t["topology_class_uniform"] == "gpi_anchored" and t["n_tm_kd"] == 0
    t = hilib.uniform_topology("p5", gseq, {}, {"p5": (100, 110, 0.95)})   # GPI without SP is not called
    assert t["gpi_call_uniform"] == "no"
