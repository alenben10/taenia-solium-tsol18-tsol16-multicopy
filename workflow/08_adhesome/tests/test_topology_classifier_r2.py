"""Topology / architecture classifier of module 08 (40_topology_classify.py; review point S3-22, reduced form).

Part 1: the rule functions (topo, surf, arch_class, tm_segments, kd_segments and the class constants) are extracted
by AST exactly as workflow/11_integration/intlib.py::load_module08_rules does, and checked on hand-built inputs:
one case per architecture-class rule (first matching rule wins), per topology class and per precedence case.
Part 2: the per-gene code of the script (SP call, TM segments outside the SP, the GPI rule, incomplete N-terminus)
is run on the hand-designed toy proteins of adhesome08_toyrepo (fixture toy08) and every call is compared with the
hand-worked expectation. No tool is run; nothing is written outside tmp_path.
"""
import ast
import re
from pathlib import Path

import pytest

SCRIPT = Path(__file__).resolve().parents[1] / "40_topology_classify.py"
FUNCS = ("tm_segments", "kd_segments", "topo", "surf", "arch_class")
CONSTS = ("HIGH", "PROMISCUOUS", "CATALYTIC", "INTRACELLULAR", "RECEPTOR_SIG", "STRICT_CLASSES", "KD")


@pytest.fixture(scope="module")
def m8():
    tree = ast.parse(SCRIPT.read_text())
    keep = [n for n in tree.body if (isinstance(n, ast.FunctionDef) and n.name in FUNCS) or
            (isinstance(n, ast.Assign) and any(isinstance(t, ast.Name) and t.id in CONSTS for t in n.targets))]
    ns = {"re": re}
    exec(compile(ast.Module(body=keep, type_ignores=[]), str(SCRIPT), "exec"), ns)   # only these globals: as module 11
    assert all(n in ns for n in FUNCS + CONSTS)
    return ns


def ac(m8, fe, P=(), ntm=0, sp="yes", gpi=False, tclass=None, L=400):
    """arch_class with the inputs derived as in the script: hi = families with high-confidence evidence."""
    P = set(P)
    hi = {f for f, e in fe.items() if e in m8["HIGH"]}
    cat = sorted(m8["CATALYTIC"][a] for a in P if a in m8["CATALYTIC"])
    intr = bool(P & m8["INTRACELLULAR"])
    if tclass is None:
        tclass = m8["topo"](sp, gpi, [(100 + 30 * i, 120 + 30 * i, "H") for i in range(ntm)], L)[0]
    return m8["arch_class"](fe, hi, P, cat, intr, ntm, sp, gpi, tclass, L)


G, S_ = "pfam_ga", "oaf_canonical"
# (id, family evidence, Pfam set, n TM, sp_call, gpi, length, expected class)  - one per rule, in rule order
ARCH = [
    ("r1_OAF", {"taeniid_onco_antigen": S_}, (), 0, "yes", False, 400, "taeniid_onco_antigen"),
    ("r1_OAF_module11_alias", {"taeniid_onco_antigen": "antigen_hom_strong"}, (), 0, "yes", False, 400, "taeniid_onco_antigen"),
    ("r1_OAF_beats_fn3_cam", {"taeniid_onco_antigen": S_, "fn3": G}, (), 1, "yes", False, 400, "taeniid_onco_antigen"),
    ("r1_not_weak_homology", {"taeniid_onco_antigen": "antigen_hom_weak"}, (), 0, "yes", False, 400, "uncertain"),
    ("r1_OAF_with_kinase_TM", {"taeniid_onco_antigen": S_}, ("PF00069",), 1, "yes", False, 400,
     "receptor_with_adhesion_ectodomain_enzyme"),
    ("r2_aGPCR_7tm2", {"adhesion_gpcr": G}, ("PF00002",), 7, "yes", False, 900, "adhesion_gpcr"),
    ("r2_aGPCR_5TM", {"adhesion_gpcr": G}, (), 5, "no", False, 900, "adhesion_gpcr"),
    ("r2b_GPS_1TM", {"adhesion_gpcr": G}, (), 1, "yes", False, 900, "receptor_with_adhesion_ectodomain"),
    ("r2b_GPS_noTM", {"adhesion_gpcr": G}, (), 0, "yes", False, 900, "uncertain"),
    ("r3_kinase_TM", {"igsf": G}, ("PF07714",), 1, "yes", False, 900, "receptor_with_adhesion_ectodomain_enzyme"),
    ("r3_RPTP_fragment_noTM", {"fn3": G}, ("PF00102",), 0, "no", False, 900, "receptor_with_adhesion_ectodomain_enzyme"),
    ("r4_intracellular_marker", {"igsf": G}, ("PF00069",), 0, "no", False, 900, "intracellular_with_promiscuous_domain"),
    ("r4_giant_Ig_FnIII", {"igsf": G, "fn3": G}, (), 0, "no", False, 1500, "intracellular_with_promiscuous_domain"),
    ("r4_giant_boundary_1499", {"igsf": G, "fn3": G}, (), 0, "no", False, 1499, "uncertain"),
    ("r4_vwa_only", {"vwa": G}, (), 0, "no", False, 400, "intracellular_with_promiscuous_domain"),
    ("r4_needs_no_SP", {"igsf": G}, ("PF00069",), 0, "yes", False, 900, "secreted_with_adhesion_module"),
    ("r5_junction", {"catenin": G}, (), 0, "no", False, 900, "junction_cytoplasmic"),
    ("r6_lectin", {"galectin": G}, (), 0, "no", False, 300, "lectin"),
    ("r7_cadherin", {"cadherin": G}, (), 0, "no", False, 900, "classical_cam"),
    ("r7_igsf_TM", {"igsf": G}, (), 1, "yes", False, 900, "classical_cam"),
    ("r7_fn3_GPI", {"fn3": G}, (), 0, "yes", True, 900, "classical_cam"),
    ("r7_receptor_signature_excluded", {"igsf": G}, ("PF01403",), 1, "yes", False, 900, "receptor_with_adhesion_ectodomain"),
    ("r8_collagen", {"collagen": G}, (), 0, "no", False, 900, "ecm_component"),
    ("r8_secreted_two_modules", {"egf": G, "tsp1": G}, (), 0, "yes", False, 900, "ecm_component"),
    ("r9_TM_egf", {"egf": G}, (), 1, "yes", False, 900, "receptor_with_adhesion_ectodomain"),
    ("r10_secreted_one_module", {"cub": G}, (), 0, "yes", False, 900, "secreted_with_adhesion_module"),
    ("r11_subGA_only", {"egf": "pfam_subga"}, (), 0, "yes", False, 900, "uncertain"),
    ("r11_no_sp_no_tm", {"egf": G}, (), 0, "no", False, 900, "uncertain"),
]


@pytest.mark.parametrize("case", ARCH, ids=[c[0] for c in ARCH])
def test_architecture_class_rules(m8, case):
    _, fe, P, ntm, sp, gpi, L, exp = case
    assert ac(m8, fe, P, ntm, sp, gpi, L=L) == exp


def test_strict_classes_and_high_evidence(m8):
    assert m8["STRICT_CLASSES"] == {"taeniid_onco_antigen", "adhesion_gpcr", "classical_cam", "ecm_component", "lectin",
                                    "junction_cytoplasmic"}
    assert m8["HIGH"] == {"pfam_ga", "ipr_other", "oaf_canonical"}       # homology is no longer an evidence level


TOPO = [  # sp_call, gpi_call, segments, expected topology class
    ("yes", True, [], "gpi_anchored"),
    ("yes", True, [(150, 170, "H")], "type_I_single_pass"),   # a TM left after the GPI-signal rule beats GPI
    ("yes", False, [], "secreted"),
    ("yes", False, [(150, 170, "H")], "type_I_single_pass"),
    ("no", False, [(150, 170, "H")], "other_single_pass"),
    ("unknown", False, [(150, 170, "H")], "other_single_pass"),  # TM beats the incomplete N-terminus
    ("yes", False, [(150, 170, "H"), (200, 220, "h")], "multi_pass"),
    ("unknown", False, [], "unknown_nterm_incomplete"),
    ("no", False, [], "no_sp_no_tm"),
]


@pytest.mark.parametrize("sp,gpi,segs,exp", TOPO)
def test_topology_classes(m8, sp, gpi, segs, exp):
    assert m8["topo"](sp, gpi, segs, 400)[0] == exp


def test_sides_and_surface(m8):
    topo, surf = m8["topo"], m8["surf"]
    t, side = topo("yes", False, [(200, 220, "h")], 400)          # type I (SP, helix out->in): ectodomain before the TM
    assert t == "type_I_single_pass" and side[100] == "out" and side[210] == "tm" and side[300] == "in"
    assert surf([100], side, t, 400) == "yes"
    t, side = topo("no", False, [(200, 220, "H")], 400)           # no SP, first helix in->out: N-term inside
    assert side[100] == "in" and side[300] == "out"
    assert surf([100], side, t, 400) == "no" and surf([300], side, t, 400) == "yes"
    t, side = topo("unknown", False, [], 400)
    assert surf([100], side, t, 400) == "unknown"                  # incomplete N-terminus without TM
    t, side = topo("no", False, [], 400)
    assert surf([100], side, t, 400) == "no"


def test_tm_segments_and_kd(m8):
    assert m8["tm_segments"]("SSSS....HHHHH...hhhh..") == [(9, 13, "H"), (17, 20, "h")]
    seq = "M" + "S" * 99 + "L" * 21 + "S" * 100
    # 21 L at 101-121: every 19-residue window with >= 13 L has mean >= 2.2 (4.6 k >= 57); windows 95-113 .. 109-127
    assert m8["kd_segments"](seq) == [(95, 127, "?")]
    assert m8["kd_segments"]("M" + "L" * 25 + "S" * 100) == []        # within the first 30 residues: ignored
    assert m8["kd_segments"](seq, start_after=110) == []              # starts inside the SP


# ---- Part 2: the script's per-gene code on hand-designed proteins (toy08 fixture, conftest.py)
E2E = {  # gene: (sp_call, n_tm, gpi_call, topology_class, architecture_class, surface_candidate, in_strict)
    "TsT_GPI": ("yes", "0", "yes", "gpi_anchored", "classical_cam", "yes", "1"),          # C-terminal TM = GPI signal
    "TsT_GPILOW": ("yes", "1", "no", "type_I_single_pass", "classical_cam", "yes", "1"),  # PredGPI 0.50 < 0.70: TM kept
    "TsT_GPINOSP": ("no", "1", "no", "other_single_pass", "classical_cam", "no", "1"),    # GPI needs an SP
    "TsT_SPNTM": ("yes", "0", "no", "secreted", "secreted_with_adhesion_module", "yes", "0"),  # SP beats N-term TM
    "TsT_NOMET": ("unknown", "0", "no", "unknown_nterm_incomplete", "uncertain", "unknown", "0"),
    "TsT_NOMETTM": ("unknown", "1", "no", "other_single_pass", "classical_cam", "yes", "1"),
    "TsT_IGTM_NTERM": ("no", "1", "no", "other_single_pass", "classical_cam", "yes", "1"),
    "TsT_RECENZ": ("yes", "1", "no", "type_I_single_pass", "receptor_with_adhesion_ectodomain_enzyme", "yes", "0"),
    "TsT_INTRA": ("no", "0", "no", "no_sp_no_tm", "intracellular_with_promiscuous_domain", "no", "0"),
    "TsT_CADTM": ("yes", "1", "no", "type_I_single_pass", "classical_cam", "yes", "1"),
    "TsT_SEC": ("yes", "0", "no", "secreted", "ecm_component", "yes", "1"),
    "TsT_OAF": ("yes", "0", "no", "secreted", "taeniid_onco_antigen", "yes", "1"),
    "TsT_OAFNOHOM": ("yes", "0", "no", "secreted", "taeniid_onco_antigen", "yes", "1"),     # surface: protein midpoint
    "TsT_OAFCAT": ("yes", "1", "no", "type_I_single_pass", "receptor_with_adhesion_ectodomain_enzyme", "yes", "0"),
    "TsT_SUBGA": ("no", "0", "no", "no_sp_no_tm", "uncertain", "no", "0"),
}
COLS = ["sp_call", "n_tm", "gpi_call", "topology_class", "architecture_class", "surface_candidate", "in_strict"]


@pytest.mark.parametrize("gene", sorted(E2E))
def test_per_gene_calls_on_toy_proteins(toy08, gene):
    assert tuple(toy08["tsol"].loc[gene, COLS]) == E2E[gene]


def test_uncertain_reasons_and_uniform_topology(toy08):
    t = toy08["tsol"]
    assert t.loc["TsT_NOMET", "uncertain_reason"] == "nterm_incomplete_no_tm"
    assert t.loc["TsT_SUBGA", "uncertain_reason"] == "low_confidence_evidence_only"
    # uniform cross-species topology (DeepSig + Kyte-Doolittle on the sequence) agrees on these toy proteins
    assert (t.topology_class_uniform == t.topology_class).all()
    assert (t.in_strict_uniform == t.in_strict).all()
    assert t.loc["TsT_SEC", ["uniprot_acc", "up_sp"]].tolist() == ["A0TOY1", "yes"]   # crosswalk -> UniProt SignalP
