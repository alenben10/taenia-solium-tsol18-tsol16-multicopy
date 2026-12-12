"""Independent audit of the round-1 synthesis (manifests/integration_independent_audit.*): the two wrong statements
must not come back, and the audit keys must agree with their primary tables."""
import re
from pathlib import Path

import pandas as pd
import pytest

D = Path(__file__).resolve().parents[1]
REPO = D.parents[1]
OUT = REPO / "results" / "integrated"
TPL = (D / "synthesis_template.md").read_text(encoding="utf-8")
RESP = [(D / "response_to_reviewers.src.tsv").read_text(encoding="utf-8"),
        (D / "response_summary_template.md").read_text(encoding="utf-8")]


def _keys():
    p = OUT / "key_numbers.tsv"
    if not p.exists():
        pytest.skip("key_numbers.tsv not produced yet")
    return pd.read_csv(p, sep="\t", dtype=str, keep_default_na=False).set_index("name")


def test_predicted_extracellular_key_not_labelled_secreted_or_gpi():
    """blocker 1: oaf_surface_effective counts genes whose OAF region is predicted extracellular (incl. single-pass
    membrane genes); it must never be worded as 'predicted secreted or GPI-anchored'."""
    for txt in [TPL] + RESP:
        for m in re.finditer(r"\{\{oaf_surface_effective\}\}", txt):
            after = txt[m.end(): m.end() + 60]
            assert not re.match(r"\s*predicted secreted or GPI", after), after
    assert "{{wpe_oaf_secreted_or_gpi}} predicted secreted or GPI-anchored" in TPL


def test_no_many_to_many_claim_for_t_multiceps():
    """blocker 2: the T. multiceps relations of the OAF genes are not 'mostly many-to-many'."""
    for txt in [TPL] + RESP:
        assert not re.search(r"mostly\s+many-to-many", txt)
    K = _keys()
    assert K.value["wpe_oaf_orthology_types__tmul"].endswith("many:many 0")


def test_secreted_or_gpi_matches_member_table():
    K = _keys()
    T = pd.read_csv(OUT / "gene_models" / "family_member_table.tsv", sep="\t", dtype=str, keep_default_na=False)
    g = T[(T.row_type == "gene") & T.family_class.isin(["OAF_member", "OAF_oncA_mixed"])]
    n = int(g.secretion_prediction.str.match(r"predicted (secreted|GPI-anchored)").sum())
    assert K.value["wpe_oaf_secreted_or_gpi"] == f"{n} / {len(g)}"
    sec = int(K.value["wpe_oaf_prediction__predicted_secreted_signal_peptide_no_TM_segment"])
    gpi = int(K.value["wpe_oaf_prediction__predicted_GPI_anchored_signal_peptide_PredGPI_omega_site"])
    assert sec + gpi == n


def test_cyst_only_rows_split_adds_up():
    K = _keys()
    parts = [int(K.value[f"wpe_members_cyst_spliced_no_egg__{k}"]) for k in
             ("oaf_genes", "oaf_loci_without_gene_model", "oncA_like_only_genes")]
    assert sum(parts) <= int(K.value["wpe_members_cyst_spliced_no_egg"])


def test_floor_is_rounded_up_join_level():
    """major 1: the template says the OAF floor is the join level rounded up; check it against the keys."""
    import math
    K = _keys()
    assert int(K.value["unit_rule_min_bits_OAF"]) == math.ceil(float(K.value["unit_discreteness_bits__OAF"]))
