"""Nested-family exemption of workflow/05_domains/pfam_scan.py (round-1 fix, 2026-12-12).

`#=GF NE` lines of Pfam-A.hmm.dat name the nested family by its ID; load_clans() must translate the ID to the
accession so that resolve() (which compares accessions) keeps both members of a nested same-clan pair.
The module is loaded by file path exactly as workflow/07_run/locus_domains.py does.
"""
from __future__ import annotations

import gzip
import importlib.util
from pathlib import Path

import pytest

REPO = Path(__file__).resolve().parents[3]


def _load():
    spec = importlib.util.spec_from_file_location("pfam_scan_t05", REPO / "workflow/05_domains/pfam_scan.py")
    ps = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(ps)
    return ps


ps = _load()

DAT = """# STOCKHOLM 1.0
#=GF ID   FamA
#=GF AC   PF00001.5
#=GF DE   outer family
#=GF GA   20; 20;
#=GF TP   Domain
#=GF ML   300
#=GF NE   FamN
#=GF CL   CL9001
//
# STOCKHOLM 1.0
#=GF ID   FamN
#=GF AC   PF00002.3
#=GF DE   nested family
#=GF GA   20; 20;
#=GF TP   Domain
#=GF ML   100
#=GF CL   CL9001
//
# STOCKHOLM 1.0
#=GF ID   FamB
#=GF AC   PF00003.1
#=GF DE   same clan, not nested
#=GF GA   20; 20;
#=GF TP   Domain
#=GF ML   100
#=GF CL   CL9001
//
"""
CLANS = ("PF00001\tCL9001\tToyClan\tFamA\touter family\n"
         "PF00002\tCL9001\tToyClan\tFamN\tnested family\n"
         "PF00003\tCL9001\tToyClan\tFamB\tsame clan, not nested\n")


@pytest.fixture()
def toy_pfam(tmp_path, monkeypatch):
    with gzip.open(tmp_path / "Pfam-A.hmm.dat.gz", "wt") as fh:
        fh.write(DAT)
    with gzip.open(tmp_path / "Pfam-A.clans.tsv.gz", "wt") as fh:
        fh.write(CLANS)
    monkeypatch.setattr(ps, "PFAM", tmp_path)
    return tmp_path


def row(acc, s, e, ev, sc, sid="p1"):
    return dict(seq_id=sid, pfam_acc=acc, clan_acc="CL9001", env_from=s, env_to=e, i_evalue=ev, domain_score=sc)


def keys(rows):
    return sorted((r["seq_id"], r["pfam_acc"], r["env_from"]) for r in rows)


def test_load_clans_translates_ne_ids_to_accessions(toy_pfam):
    fam2clan, nested = ps.load_clans()
    assert fam2clan["PF00002"] == ("CL9001", "ToyClan")
    assert nested["PF00001"] == {"PF00002"} and nested["PF00002"] == {"PF00001"}
    assert "FamN" not in nested and all(a.startswith("PF") for v in nested.values() for a in v)


def test_nested_same_clan_pair_both_kept(toy_pfam):
    _, nested = ps.load_clans()
    rows = [row("PF00001", 10, 300, 1e-30, 120.0), row("PF00002", 100, 200, 1e-12, 60.0)]
    assert keys(ps.resolve(rows, nested)) == [("p1", "PF00001", 10), ("p1", "PF00002", 100)]


def test_non_nested_same_clan_overlap_resolved_as_before(toy_pfam):
    _, nested = ps.load_clans()
    rows = [row("PF00001", 10, 300, 1e-30, 120.0), row("PF00003", 100, 200, 1e-12, 60.0),   # dropped (overlap)
            row("PF00003", 400, 480, 1e-9, 40.0)]                                           # kept (no overlap)
    assert keys(ps.resolve(rows, nested)) == [("p1", "PF00001", 10), ("p1", "PF00003", 400)]
    # the better domain wins whatever the input order; tie on i-Evalue -> higher bit score
    rows = [row("PF00003", 100, 200, 1e-30, 60.0), row("PF00001", 10, 300, 1e-30, 120.0)]
    assert keys(ps.resolve(rows, nested)) == [("p1", "PF00001", 10)]


def test_old_behaviour_would_have_dropped_the_nested_partner(toy_pfam):
    """Regression guard: with the raw NE ID (pre-fix behaviour) the exemption does not fire."""
    rows = [row("PF00001", 10, 300, 1e-30, 120.0), row("PF00002", 100, 200, 1e-12, 60.0)]
    old_nested = {"PF00001": {"FamN"}, "FamN": {"PF00001"}}
    assert keys(ps.resolve(rows, old_nested)) == [("p1", "PF00001", 10)]


@pytest.mark.skipif(not (REPO / "data/pfam/Pfam-A.hmm.dat.gz").exists(), reason="data/pfam not present")
def test_real_pfam_nested_pairs_are_accessions():
    fam2clan, nested = ps.load_clans()
    assert "PF02826" in nested["PF00389"]            # 2-Hacid_dh / 2-Hacid_dh_C, both clan CL0063
    assert all(a.startswith("PF") for v in nested.values() for a in v)
