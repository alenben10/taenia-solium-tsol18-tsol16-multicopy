"""Decision-status rule (56_depletion_decision.py) and panel restriction classes (57_panel_same_rules.py)."""
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
from adhesome08_testutils import load_script  # noqa: E402

D = load_script("56_depletion_decision.py")
PN = load_script("57_panel_same_rules.py")


def test_retained_as_call_needs_stability_and_loss():
    assert D.decide_status(True, "loss_on_neodermatan_stem", ["strict", "permissive"], "no") == "retained_as_call"
    # stable but polarity ambiguous -> not a call; no single-definition dependence -> dropped
    assert D.decide_status(True, "ambiguous", ["strict", "permissive"], "no") == "dropped"


def test_descriptive_only_needs_object_difference():
    assert D.decide_status(False, "loss_on_neodermatan_stem", ["strict"], "yes") == "retained_as_descriptive_only"
    assert D.decide_status(False, "loss_on_neodermatan_stem", ["strict"], "no") == "dropped"
    assert D.decide_status(False, "ambiguous", [], "yes") == "dropped"           # stable in no definition


def test_descriptive_candidate():
    assert D.decide_status(False, "ambiguous", [], "", descriptive_candidate=True) == "retained_as_descriptive_only"


def test_restriction_classes():
    t = {k: 0 for k in PN.SHOW}
    a = dict(t, tsol_wbps=5, tsag=3)
    assert PN.restriction(a) == "Taeniidae-restricted"
    assert PN.restriction(dict(a, hmic=41)) == "cestode-restricted"
    assert PN.restriction(dict(a, gsal=1)) == "Neodermata-restricted"
    assert PN.restriction(dict(a, smed=2)) == "flatworm-restricted"
    assert PN.restriction(dict(a, hsap=1)) == "widespread (also outside flatworms)"
    assert PN.restriction(dict(t, mlig_c95=3, tsol_gb=2)) == "absent"          # neither counts as a data point
    assert PN.restriction(dict(t, tsol_wbps=float("nan"))) == "absent"
