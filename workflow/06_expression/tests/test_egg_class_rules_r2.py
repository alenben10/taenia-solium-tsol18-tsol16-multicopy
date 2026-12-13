"""Egg evidence class rules of module 06 (17_egg_evidence_classes.py; review point S3-22, reduced form).

The rule functions are taken from the script by AST extraction (the script imports 12_egg_reference.py and reads
results/ at import time, so it is not imported): `combine` (egg_evidence_class, nine classes, precedence top-down),
`library_class`, `rna_levels` (egg_rna_evidence, six levels) and the three per-library flags of
`evidence_for_models` (spliced / above_background / coverage_not_local), whose expressions are compiled from the
script's own source. A hand-checked 10-gene fixture covers every class and the boundaries (count == threshold,
threshold - 1). No file is read except the script source; nothing is written.
"""
import ast
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

SCRIPT = Path(__file__).resolve().parents[1] / "17_egg_evidence_classes.py"
FUNCS = ("combine", "library_class", "rna_levels")
CONSTS = ("CLASS_DEF", "EVIDENCE_ORDER", "RNA_DEF", "RNA_ORDER", "RECOMMENDED_USE")
FLAGS = ("above_background", "coverage_not_local", "spliced")


@pytest.fixture(scope="module")
def rules():
    tree = ast.parse(SCRIPT.read_text())
    keep, flags = [], {}
    for node in tree.body:
        if isinstance(node, ast.FunctionDef) and node.name in FUNCS:
            keep.append(node)
        elif isinstance(node, ast.Assign) and any(isinstance(t, ast.Name) and t.id in CONSTS for t in node.targets):
            keep.append(node)
        elif isinstance(node, ast.FunctionDef) and node.name == "evidence_for_models":
            for call in ast.walk(node):            # rows.append(dict(..., above_background=..., spliced=...))
                if isinstance(call, ast.Call) and getattr(call.func, "id", "") == "dict":
                    for kw in call.keywords:
                        if kw.arg in FLAGS:
                            flags[kw.arg] = compile(ast.Expression(kw.value), f"{SCRIPT.name}[{kw.arg}]", "eval")
    ns = {"np": np, "pd": pd}
    exec(compile(ast.Module(body=keep, type_ignores=[]), str(SCRIPT), "exec"), ns)
    assert set(FUNCS) <= set(ns) and set(CONSTS) <= set(ns) and set(flags) == set(FLAGS)
    ns["FLAGS"] = flags
    return ns


def flags_for(rules, nu, n_spliced, enr, t_joint=6, q99=8, S=1):
    """per-library flags exactly as evidence_for_models computes them (expressions compiled from the script)."""
    env = dict(nu=nu, suni=set(range(n_spliced)), S=S, enr=enr, q99=q99, lab="egg_rep1", lc="L1",
               nullq={("egg_rep1", "L1"): {"t_joint": t_joint, "q99": q99}})
    return {k: bool(eval(code, {}, env)) for k, code in rules["FLAGS"].items()}


# hand-checked fixture: per library (unique exon fragments, unique spliced fragments, locally_enriched);
# t_joint = 6, global q99 = 8, S = 1. Expected class worked out by hand from the rule text of CLASS_DEF.
GENES = [
    # gene, assessable, n_exons, rep1 (nu, spliced, enr), rep2, expected class
    ("g01_f", "not_assessable", 3, (50, 9, "yes"), (50, 9, "yes"), "f_not_assessable"),   # f wins over everything
    ("g02_a", "assessable", 3, (6, 1, "yes"), (7, 2, "yes"), "a_spliced_replicated"),      # nu == t_joint boundary
    ("g03_b1", "assessable", 3, (5, 1, "yes"), (40, 3, "yes"), "b1_spliced_both_exon_not_above_background"),  # 5 = t-1
    ("g04_b2", "assessable", 3, (40, 0, "yes"), (40, 1, "yes"), "b2_spliced_one_library"),  # spliced beats coverage
    ("g05_c1", "assessable", 2, (6, 0, "yes"), (9, 0, "yes"), "c1_unspliced_replicated_multiexon"),
    ("g06_c2", "assessable", 1, (6, 0, "yes"), (9, 0, "yes"), "c2_unspliced_replicated_singleexon"),
    ("g07_d", "assessable", 4, (6, 0, "yes"), (5, 0, "yes"), "d_unspliced_one_library"),
    ("g08_e1_q99", "assessable", 4, (9, 0, "no"), (0, 0, "no"), "e1_coverage_not_above_local_background"),  # > q99, not local
    ("g09_e1_tj", "assessable", 4, (6, 0, "not_assessable"), (2, 0, "no"), "e1_coverage_not_above_local_background"),
    ("g10_e", "assessable", 4, (5, 0, "no"), (0, 0, "yes"), "e_not_above_background"),      # 5 = t_joint - 1
]


def fixture_frame(rules):
    rows = []
    for gid, ass, nex, r1, r2, exp in GENES:
        row = dict(gene_id=gid, assess=ass, n_exons=nex, expected=exp)
        for s, (nu, nsp, enr) in (("rep1", r1), ("rep2", r2)):
            f = flags_for(rules, nu, nsp, enr)
            row.update({f"{k}_{s}": v for k, v in f.items()})
            row[f"spliced_unique_{s}"] = nsp
        rows.append(row)
    return pd.DataFrame(rows)


def test_fixture_covers_every_class(rules):
    assert {g[-1] for g in GENES} == set(rules["EVIDENCE_ORDER"]) and len(GENES) == 10


def test_per_library_flags_boundaries(rules):
    f = lambda *a, **k: flags_for(rules, *a, **k)  # noqa: E731
    assert f(6, 0, "yes")["above_background"] and not f(5, 0, "yes")["above_background"]   # nu >= t_joint
    assert not f(50, 0, "no")["above_background"]                                          # needs local enrichment
    assert f(9, 0, "no", t_joint=10)["coverage_not_local"]                                 # nu > q99 (q99 = 8) ...
    assert not f(8, 0, "no", t_joint=10)["coverage_not_local"]                             # ... nu == q99 is not
    assert f(6, 0, "no")["coverage_not_local"] and not f(6, 0, "yes")["coverage_not_local"]
    assert f(0, 1, "no")["spliced"] and not f(0, 0, "no")["spliced"]                       # S = 1
    assert f(0, 1, "no", S=2)["spliced"] is False and f(0, 2, "no", S=2)["spliced"]


def test_egg_evidence_class_table(rules):
    d = fixture_frame(rules)
    got = rules["combine"](d, n_exons_col="n_exons", assess_col="assess")
    assert dict(zip(d.gene_id, got)) == dict(zip(d.gene_id, d.expected))


def test_library_class(rules):
    d = fixture_frame(rules)
    lc = dict(zip(d.gene_id, rules["library_class"](d, "rep1")))
    assert lc["g02_a"] == "spliced" and lc["g05_c1"] == "above_background_unspliced"
    assert lc["g08_e1_q99"] == "coverage_not_above_local_background" and lc["g10_e"] == "not_above_background"


def test_recommended_use_is_spliced_classes_only(rules):
    yes = {c for c, u in rules["RECOMMENDED_USE"].items() if u == "yes"}
    assert yes == {"a_spliced_replicated", "b1_spliced_both_exon_not_above_background", "b2_spliced_one_library"}


# egg_rna_evidence: (assessable, multi-exon, min unique spliced over the 2 libraries, max, expected); S = 1, K = 5
RNA = [
    (False, True, 9, 9, "not_assessable"),
    (True, False, 0, 0, "not_assessable_single_exon"),
    (True, True, 5, 7, "spliced_replicated_strong"),        # min == K
    (True, True, 4, 50, "spliced_replicated"),              # min == K - 1
    (True, True, 1, 1, "spliced_replicated"),               # min == S
    (True, True, 0, 1, "spliced_one_library"),              # max == S
    (True, True, 0, 0, "no_spliced_read_multiexon"),
]


def test_rna_levels_table(rules):
    a, m, mn, mx, exp = map(list, zip(*RNA))
    got = rules["rna_levels"](a, m, np.array(mn), np.array(mx), 1, 5)
    assert list(got) == exp
    assert set(exp) == set(rules["RNA_ORDER"])


def test_rna_levels_with_S2_documents_rule_text_gap(rules):
    """Hand check (reported, not changed): the definition of no_spliced_read_multiexon says '0 unique spliced
    fragments in both libraries', but the code assigns it to every multi-exon gene with max < S. With the current
    S = 1 the two agree; with S >= 2 a gene with 1 spliced fragment would be called no_spliced_read_multiexon."""
    got = rules["rna_levels"]([True], [True], np.array([0]), np.array([1]), 2, 5)
    assert list(got) == ["no_spliced_read_multiexon"]
