"""Counting rule (intlib.COUNTING_RULE): one gene = one class; unit-bearing counts overlap by the mixed genes and
are never added. Fails if a gene is counted twice or if OAF + oncA-like exceeds the union."""
import sys
from pathlib import Path

import pandas as pd
import pytest

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
import intlib as I  # noqa: E402

OUT = I.OUT


def _u(rows):
    return pd.DataFrame(rows, columns=["tag", "gene_id", "family_class", "canonical_small_antigen"])


def test_synthetic_counts_and_identities():
    u = _u([("t", "a", "OAF_member", True), ("t", "b", "OAF_oncA_mixed", False), ("t", "c", "oncA_like", False),
            ("t", "d", "family_associated_noFnIII", False)])
    u["count_class"] = u.family_class.map(I.COUNT_CLASS)
    c = I.family_class_counts(u).set_index("tag").loc["t"]
    assert (c.OAF_only, c.OAF_oncA_mixed, c.oncA_like_only) == (1, 1, 1)
    assert c.OAF_unit_bearing == 2 and c.oncA_like_unit_bearing == 2 and c.union_members == 3
    assert c.OAF_unit_bearing + c.oncA_like_unit_bearing > c.union_members      # why they must not be added
    assert c.family_associated_noFnIII == 1 and c.OAF_canonical_small_antigen == 1


def test_duplicate_gene_rejected(tmp_path, monkeypatch):
    real = pd.read_csv(I.INPUTS["family_union"][0], sep="\t", nrows=5)
    dup = pd.concat([real, real.iloc[[0]]])
    p = tmp_path / "u.tsv"; dup.to_csv(p, sep="\t", index=False)
    monkeypatch.setitem(I.INPUTS, "family_union", (p, I.INPUTS["family_union"][1]))
    with pytest.raises(ValueError, match="twice"):
        I.load_family_union()


def test_real_membership_counted_once():
    U = I.load_family_union()
    assert not U.duplicated(["tag", "gene_id"]).any()
    assert set(U.count_class) <= set(I.COUNT_CLASS.values())
    fc = I.family_class_counts(U).set_index("tag")
    for t, c in fc.iterrows():
        assert c.OAF_only + c.OAF_oncA_mixed + c.oncA_like_only == c.union_members
        assert c.OAF_unit_bearing + c.oncA_like_unit_bearing - c.OAF_oncA_mixed == c.union_members
    w = fc.loc["tsol_wbps"]
    assert (w.OAF_only, w.OAF_oncA_mixed, w.oncA_like_only, w.union_members) == (39, 3, 15, 57)


def test_outputs_follow_the_rule():
    C = pd.read_csv(OUT / "antigen_family_counts_by_species.tsv", sep="\t")
    g = C[C.row_kind == "gene_set"]
    assert (g.OAF_only + g.OAF_oncA_mixed + g.oncA_like_only == g.union_members).all()
    assert (g.OAF_unit_bearing + g.oncA_like_unit_bearing - g.OAF_oncA_mixed == g.union_members).all()
    K = pd.read_csv(OUT / "key_numbers.tsv", sep="\t", dtype=str).set_index("name").value
    for t in I.TAGS:
        o, a, m, u = (int(K[f"{k}__{t}"]) for k in ("oaf_members", "oncA_like_unit_bearing", "oaf_oncA_mixed", "family_union"))
        assert o + a - m == u and o <= u and a <= u
    M = pd.read_csv(OUT / "tsol_adhesome_master.tsv", sep="\t", low_memory=False)
    genes = M[M.gene_id.notna()]
    assert not genes.gene_id.duplicated().any()
    mem = genes[genes.count_class.isin(I.MEMBER_CLASSES)]
    assert len(mem) == 57
