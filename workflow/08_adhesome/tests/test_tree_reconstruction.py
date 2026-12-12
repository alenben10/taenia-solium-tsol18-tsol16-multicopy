"""Dollo (presence/absence) and Wagner (linear count) parsimony on hand-worked trees."""
import math


def T(lib, s):
    return lib.parse_newick(s)


# ------------------------------------------------------------------ newick
def test_newick_branch_lengths_and_labels(lib):
    t = T(lib, "((a:1,b:2.5)X:0.3,c)R;")
    assert [n.name for n in t.preorder()] == ["R", "X", "a", "b", "c"]
    assert t.children[0].children[1].length == 2.5
    assert sorted(t.tips()) == ["a", "b", "c"]


def test_newick_unlabelled_root_named_root(lib):
    t = T(lib, "((a,b),c);")
    assert t.name == "root"
    assert t.children[0].name == "n0"


def test_real_species_tree_parses(lib):
    t = T(lib, open(lib.R / "results/orthology/species_tree_inferred.nwk").read())
    assert len(t.tips()) == 14 and "N7" in {n.name for n in t.preorder()}
    n7 = next(n for n in t.preorder() if n.name == "N7")
    assert sorted(n7.tips()) == sorted(["tsol_wbps", "tsag", "tasi", "tmul", "htae", "emul", "egra"])


# ------------------------------------------------------------------ Dollo
def test_dollo_single_clade_gain_no_loss(lib):
    t = T(lib, "((a,b)X,(c,d)Y)R;")
    st, gain, loss = lib.dollo(t, {"a", "b"})
    assert gain == "X" and loss == []
    assert st == {"R": 0, "X": 1, "a": 1, "b": 1, "Y": 0, "c": 0, "d": 0}


def test_dollo_gain_at_root_two_losses(lib):
    # present in a and c only: one gain at the root (MRCA), losses on b and d
    t = T(lib, "((a,b)X,(c,d)Y)R;")
    st, gain, loss = lib.dollo(t, {"a", "c"})
    assert gain == "R" and sorted(loss) == ["b", "d"]
    assert st["X"] == 1 and st["Y"] == 1 and st["b"] == 0


def test_dollo_nested_loss(lib):
    # (((a,b)X,c)Z,d)R with {a,c}: gain on Z, one loss on b
    t = T(lib, "(((a,b)X,c)Z,d)R;")
    st, gain, loss = lib.dollo(t, {"a", "c"})
    assert gain == "Z" and loss == ["b"]
    assert st["X"] == 1 and st["d"] == 0 and st["R"] == 0


def test_dollo_absent_everywhere(lib):
    t = T(lib, "((a,b)X,c)R;")
    st, gain, loss = lib.dollo(t, set())
    assert gain is None and loss == [] and set(st.values()) == {0}


def test_dollo_single_tip(lib):
    t = T(lib, "((a,b)X,c)R;")
    st, gain, loss = lib.dollo(t, {"c"})
    assert gain == "c" and loss == []


# ------------------------------------------------------------------ Wagner
def test_wagner_two_clades(lib):
    # ((1,1),(3,3)): cost 2; X = 1, Y = 3; root ambiguous in [1,3], chosen = lowest (1) -> +2 on Y
    t = T(lib, "((a,b)X,(c,d)Y)R;")
    w = lib.wagner(t, {"a": 1, "b": 1, "c": 3, "d": 3})
    assert w["cost"] == 2
    assert w["mpr_set"]["R"] == (1, 3)
    assert w["mpr_set"]["X"] == (1, 1) and w["mpr_set"]["Y"] == (3, 3)
    assert w["state"]["R"] == 1 and w["change"]["Y"] == 2 and w["change"]["X"] == 0


def test_wagner_unique_internal_state(lib):
    # ((0,2)X,2)R: hand-worked: R = 2 uniquely, X = 2 uniquely, cost 2 (one loss of 2 on a)
    t = T(lib, "((a,b)X,c)R;")
    w = lib.wagner(t, {"a": 0, "b": 2, "c": 2})
    assert w["cost"] == 2
    assert w["mpr_set"]["R"] == (2, 2) and w["mpr_set"]["X"] == (2, 2)
    assert w["change"]["a"] == -2 and w["change"]["b"] == 0


def test_wagner_cherry(lib):
    # (0,4): any root state 0..4 is optimal (cost 4)
    t = T(lib, "(a,b)R;")
    w = lib.wagner(t, {"a": 0, "b": 4})
    assert w["cost"] == 4 and w["mpr_set"]["R"] == (0, 4)
    assert w["state"]["R"] == 0 and w["change"]["b"] == 4


def test_wagner_reconstruction_cost_matches(lib):
    t = T(lib, "(((a,b)X,c)Z,(d,e)Y)R;")
    counts = {"a": 5, "b": 7, "c": 2, "d": 0, "e": 1}
    w = lib.wagner(t, counts)
    total = sum(abs(v) for k, v in w["change"].items() if not (isinstance(v, float) and math.isnan(v)))
    assert total == w["cost"]
    for tip, v in counts.items():
        assert w["state"][tip] == v


def test_newick_rejects_unbalanced(lib):
    import pytest
    with pytest.raises(ValueError):
        lib.parse_newick("((a,b)X,c))R;")
