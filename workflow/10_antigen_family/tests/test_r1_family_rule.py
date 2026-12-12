"""Hand-checked cases for the R1 domain-level family rule (22_classify_units.py).

Run ONLY with the explicit path (never plain `pytest` at the repository root):
    source "$(conda info --base)/etc/profile.d/conda.sh" && conda activate adhesome
    nice -n 10 python3 -I -m pytest -q workflow/10_antigen_family/tests/test_r1_family_rule.py
Needs the r1 reference set (20_-24_ already run).  Runtime ~1-2 min at 2 CPU.
"""
import importlib.util
from pathlib import Path
import pandas as pd
import pytest

ROOT = Path(__file__).resolve().parents[3]
spec = importlib.util.spec_from_file_location("r1c", ROOT / "workflow/10_antigen_family/22_classify_units.py")
C = importlib.util.module_from_spec(spec); spec.loader.exec_module(C)

TSOL = {"TsM_000390400": "OAF_member",                    # TSOL18 (WBPS model)
        "TsM_000130200": "OAF_member",                    # TSOL16 (WBPS model, correct)
        "TsM_000308000": "family_associated_noFnIII",     # 58 aa, signal peptide + 45W-type tail, no FnIII
        "TsM_000235800": "family_associated_noFnIII",     # 81 aa, same architecture -> SAME class
        "TsM_000580600": "oncA_like",                     # egg-specific oncA-like gene
        "TsM_001066600": "OAF_member",                    # 'usherin-like' control: N-terminal unit is 18K-type
                                                          # (42.5 bits to TSOL18 vs <= 16 to any generic unit),
                                                          # 2nd unit generic -> OAF_member + possible_merged_model
        "TsM_000497000": "oncA_like"}                     # oncA-like gene with a Pfam fn3-GA domain
HUMAN = {"HGNC:3778": "generic_FnIII",                    # fibronectin FN1
         "HGNC:12403": "generic_FnIII",                   # titin
         "HGNC:6091": "generic_FnIII"}                    # insulin receptor (receptor-type FnIII, oncA-related MCL cluster)
OTHER = {("egra", "ECG_05808"): "generic_FnIII",          # 2,363-aa multi-FnIII receptor; was 'oncA_like' under MCL references
         ("mcor", "MCU_013283"): "FnIII_ambiguous"}       # M. corti 139 aa: best OAF 29.3 bits < min_bits_OAF 32 -> not a member


def _subset(tag, genes, path):
    s = C.read_fasta(ROOT / f"data/proteomes/{tag}.longest_isoform.faa")
    sub = {k: v for k, v in s.items() if k.split("|")[1] in genes}
    assert len(sub) == len(genes)
    C.write_fasta(sub, path)


@pytest.fixture(scope="module")
def tsol(tmp_path_factory):
    d = tmp_path_factory.mktemp("tsol")
    _subset("tsol_wbps", TSOL, d / "in.faa")
    U, P = C.classify(d / "in.faa", "tsol_wbps", d / "out")
    return U, P.set_index("gene_id")


@pytest.fixture(scope="module")
def human(tmp_path_factory):
    d = tmp_path_factory.mktemp("hsap")
    _subset("hsap", HUMAN, d / "in.faa")
    U, P = C.classify(d / "in.faa", "hsap", d / "out")
    return U, P.set_index("gene_id")


@pytest.mark.parametrize("gene,expected", list(TSOL.items()))
def test_tsol_cases(tsol, gene, expected):
    assert tsol[1].loc[gene, "family_class"] == expected


def test_no_fn3_genes_same_class(tsol):
    P = tsol[1]
    assert P.loc["TsM_000308000", "family_class"] == P.loc["TsM_000235800", "family_class"]
    assert P.loc["TsM_000308000", "n_units"] == 0 and P.loc["TsM_000235800", "n_units"] == 0


def test_usherin_like_control_units(tsol):
    """hand-checked: unit 1 (28-123) OAF, unit 2 (124-216) generic; flagged as possible merged model"""
    U, P = tsol
    u = U[U.protein.str.contains("TsM_001066600")].sort_values("unit_start")
    assert list(u.unit_class) == ["OAF", "generic_FnIII"]
    assert "possible_merged_model" in P.loc["TsM_001066600", "integrity_flags"]


def test_tsol18_unit_is_oaf(tsol):
    U = tsol[0]
    u = U[U.protein.str.contains("TsM_000390400")]
    assert len(u) == 1 and u.unit_class.iloc[0] == "OAF"
    assert 15 <= u.unit_start.iloc[0] <= 30 and 110 <= u.unit_end.iloc[0] <= 125


@pytest.mark.parametrize("gene,expected", list(HUMAN.items()))
def test_human_generic(human, gene, expected):
    P, U = human[1], human[0]
    assert P.loc[gene, "family_class"] == expected
    u = U[U.protein.str.contains(gene)]
    assert len(u) >= 2 and not u.unit_class.isin(["OAF", "oncA_like"]).any()


def test_insr_unit_receptor_type_generic(human):
    U = human[0]
    u = U[U.protein.str.contains("HGNC:6091\\|")]
    assert (u.unit_class == "generic_FnIII").all() and "receptor_type_oncA_related" in set(u.generic_subtype)


@pytest.mark.parametrize("key,expected", list(OTHER.items()))
def test_other_species_cases(tmp_path, key, expected):
    tag, gene = key
    _subset(tag, [gene], tmp_path / "in.faa")
    U, P = C.classify(tmp_path / "in.faa", tag, tmp_path / "out")
    P = P.set_index("gene_id")
    assert P.loc[gene, "family_class"] == expected
    assert P.loc[gene, "family_class"] not in ("OAF_member", "oncA_like", "OAF_oncA_mixed")


def test_mcu013283_in_candidate_table():
    T = pd.read_csv(Path(C.RESDIR) / "nontaeniid_OAF_like_candidates.tsv", sep="\t")
    r = T[T.gene_id == "MCU_013283"]
    assert len(r) == 1 and r.candidate_status.iloc[0].startswith("sub-threshold OAF-like candidate")


def test_per_class_minimum_equals_measured_LG():
    import math
    R = C.rule()
    G = pd.read_csv(Path(C.RESDIR) / "fn3_group_discreteness.tsv", sep="\t").set_index("group")
    for g in G.index:
        assert int(R[f"min_bits_{g}"]) == math.ceil(G.loc[g, "L_G_bits"])


def test_margin_and_minimum_enforced_exactly():
    R = C.rule()
    m = R["margin_bits"]
    B = pd.DataFrame({"OAF": [100.0, 100.0, R["min_bits_OAF"] - 0.1, R["min_bits_OAF"]],
                      "oncA_M": [0.0] * 4, "oncA_N+oncA_C": [0.0] * 4,
                      "generic_FnIII": [100.0 - m, 100.0 - m - 0.1, 0.0, 0.0]}, index=["eq", "above", "low", "atmin"])
    cls, top, best, marg, sub = C.call_units(B, R)
    assert cls["atmin"] == "OAF"
    assert cls["eq"] == "unassigned"        # margin must be strictly greater than margin_bits
    assert cls["above"] == "OAF"
    assert cls["low"] == "unassigned"       # below class_min_bits
