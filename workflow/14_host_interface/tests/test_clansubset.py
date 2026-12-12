"""Clan-subset equality on a tiny hand-made fixture.

The production proof on real data is results/adhesome/outgroups/clansubset_vs_full_check.tsv
(12_clansubset_check.py); this test shows WHY clan closure is required and sufficient, using the real
clan-resolution function of workflow/05_domains/pfam_scan.py and the real closure function of
workflow/08_adhesome/outgroups/10_clansubset_families.py.
"""
import importlib.util
from pathlib import Path

REPO = Path(__file__).resolve().parents[3]


def load(name, rel):
    spec = importlib.util.spec_from_file_location(name, REPO / rel)
    m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    return m


ps = load("pfam_scan05", "workflow/05_domains/pfam_scan.py")
cs = load("clansubset10", "workflow/08_adhesome/outgroups/10_clansubset_families.py")


def row(acc, clan, a, b, iev, score, sid="p1"):
    return dict(seq_id=sid, pfam_acc=acc, clan_acc=clan, env_from=a, env_to=b, i_evalue=iev, domain_score=score)


FULL = [row("A", "X", 10, 100, 1e-20, 80.0),     # best in clan X
        row("B", "X", 50, 150, 1e-10, 40.0),     # overlaps A, same clan -> removed in a full scan
        row("C", "Y", 60, 120, 1e-5, 25.0),      # other clan: never competes with X
        row("D", "", 10, 100, 1e-3, 22.0),       # no clan: never resolved
        row("E", "X", 200, 300, 1e-3, 30.0),     # clan X, no overlap -> kept
        row("N", "X", 20, 90, 1e-4, 26.0),       # clan X, overlaps A but NE-nested with A -> kept
        row("B", "X", 10, 90, 1e-8, 45.0, "p2")]  # B alone in another protein -> kept
NESTED = {"N": {"A"}, "A": {"N"}}


def keys(rows, fams=None):
    return sorted((r["seq_id"], r["pfam_acc"], r["env_from"]) for r in rows if fams is None or r["pfam_acc"] in fams)


def test_full_resolution_reference():
    assert keys(ps.resolve(FULL, NESTED)) == [("p1", "A", 10), ("p1", "C", 60), ("p1", "D", 10),
                                              ("p1", "E", 200), ("p1", "N", 20), ("p2", "B", 10)]


def test_clan_closed_subset_equals_full_scan():
    clan_members = {"X": {"A", "B", "E", "N"}, "Y": {"C"}}
    fam2clan = {f: (c, c) for c, fs in clan_members.items() for f in fs}
    T = set(cs.closure(["B"], fam2clan, clan_members, NESTED))      # target family B -> whole clan X
    assert T == {"A", "B", "E", "N"}
    sub = ps.resolve([r for r in FULL if r["pfam_acc"] in T], NESTED)
    assert keys(sub) == keys(ps.resolve(FULL, NESTED), T)          # identical for every family in T


def test_non_closed_subset_overcounts():
    # searching only the target family B (no clan closure) keeps the B domain that A out-competes in a full scan
    sub = ps.resolve([r for r in FULL if r["pfam_acc"] in {"B"}], NESTED)
    assert ("p1", "B", 50) in keys(sub)
    assert ("p1", "B", 50) not in keys(ps.resolve(FULL, NESTED))


def test_nesting_closure_adds_cross_clan_partners():
    clan_members = {"X": {"A", "B"}}
    fam2clan = {"A": ("X", "X"), "B": ("X", "X")}
    T = cs.closure(["B"], fam2clan, clan_members, {"A": {"Q"}, "Q": {"A"}})
    assert set(T) == {"A", "B", "Q"} and T["Q"].startswith("nesting")
