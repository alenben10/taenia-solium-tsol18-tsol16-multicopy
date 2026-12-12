"""workflow/04_loci_next/cross_assembly.py: every state/reason on hand-made evidence, flank synteny in both
orientations, copy grouping, PAF parsing, reciprocity (1:1, many:1, strand mismatch), presence matrix, and one
end-to-end minimap2 case (skipped when minimap2 is absent; set MINIMAP2_BIN)."""
from __future__ import annotations

import os
import random
import shutil
import sys
from pathlib import Path

import pandas as pd
import pytest

REPO = Path(__file__).resolve().parents[2]
sys.dont_write_bytecode = True
def _load(name, path):
    """import a module from its file without touching sys.path (keeps loci_lib resolution of other tests intact)"""
    import importlib.util
    if name in sys.modules:
        return sys.modules[name]
    spec = importlib.util.spec_from_file_location(name, path)
    mod = importlib.util.module_from_spec(spec)
    sys.modules[name] = mod
    spec.loader.exec_module(mod)
    return mod


CA = _load("cross_assembly", REPO / "workflow" / "04_loci_next" / "cross_assembly.py")

P = CA.Params()


def fl(contig="b1", strand="+", start=1, end=2000, status="ok", tlen=100000):
    return dict(status=status, contig=contig, strand=strand, start=start, end=end, qs=0, qe=2000, qlen=2000,
                qcov=1.0, ident=1.0, n_equiv=1, tlen=tlen)


def site(L, R, a_len=1000, gaps=None):
    return CA.assess_site(L, R, a_len, gaps or {}, P)


def ev(site_, nuc=(), prot=(), **kw):
    d = dict(mito=False, repeat_or_lc=False, a_frameshift=False, a_len=1000, nuc=list(nuc), prot=list(prot), site=site_)
    d.update(kw)
    return d


def nucp(contig="b1", start=2001, end=3000, cov=1.0, ident=1.0, strand="+", tlen=100000):
    return dict(contig=contig, strand=strand, start=start, end=end, exon_cov=cov, ident=ident, tlen=tlen)


SPANNED_PRESENT = site(fl(start=1, end=2000), fl(start=3001, end=5000))
SPANNED_DELETED = site(fl(start=1, end=2000), fl(start=2001, end=4000))


# ---------------------------------------------------------------------------------- site / synteny

def test_site_spanned_forward_and_reverse():
    s = SPANNED_PRESENT
    assert s["site_status"] == "spanned" and (s["site_start"], s["site_end"], s["site_len"]) == (2001, 3000, 1000)
    # B contig reverse-complemented: R maps before L on the minus strand
    r = site(fl(strand="-", start=3001, end=5000), fl(strand="-", start=1, end=2000))
    assert r["site_status"] == "spanned" and r["site_len"] == 1000


@pytest.mark.parametrize("L,R,reason", [
    (None, fl(), "a_flank_missing"),
    (dict(fl(), n_equiv=3, status="repetitive"), fl(start=3001, end=5000), "flank_repetitive"),
    (dict(status="unaligned"), fl(start=3001, end=5000), "flank_unaligned"),
    (fl(contig="b1"), fl(contig="b2", start=1, end=2000), "flanks_different_b_contigs"),
    (fl(strand="+"), fl(strand="-", start=3001, end=5000), "flanks_not_collinear"),
    (fl(start=9001, end=11000), fl(start=1, end=2000), "flanks_not_collinear"),          # wrong order
    (fl(start=1, end=2000), fl(start=80001, end=82000), "flanks_not_collinear"),         # too far apart
])
def test_site_reasons(L, R, reason):
    assert site(L, R)["site_status"] == reason


def test_b_contig_end_vs_unaligned():
    # left flank ends exactly at the B contig end -> locus would lie beyond it
    s = site(fl(start=98001, end=100000, tlen=100000), dict(status="unaligned"))
    assert s["site_status"] == "b_contig_end"
    s = site(fl(start=50001, end=52000), dict(status="unaligned"))
    assert s["site_status"] == "flank_unaligned"


def test_n_gap_in_site():
    s = site(fl(start=1, end=2000), fl(start=3001, end=5000), gaps={"b1": [(2500, 2600)]})
    assert s["site_status"] == "n_gap_in_b_site" and s["site_n_bp"] == 101


# ---------------------------------------------------------------------------------- states

def test_present_syntenic_and_multicopy():
    c = CA.classify_locus(ev(SPANNED_PRESENT, nuc=[nucp()]), P)
    assert (c["state"], c["reason"], c["subtype"]) == ("present", "placed_syntenic", "")
    c = CA.classify_locus(ev(SPANNED_PRESENT, nuc=[nucp(), nucp(start=3001, end=4000, cov=0.95)]), P)
    assert c["state"] == "present" and c["subtype"] == "multi_copy" and c["n_copies"] == 2


def test_present_nonsyntenic_relocated():
    c = CA.classify_locus(ev(SPANNED_DELETED, nuc=[nucp(contig="b9", start=10, end=1000)]), P)
    assert (c["state"], c["reason"], c["synteny"]) == ("present", "placed_nonsyntenic", "nonsyntenic")


def test_present_one_flank_and_unassessed():
    s = site(None, fl(start=1001, end=3000))
    c = CA.classify_locus(ev(s, nuc=[nucp(start=1, end=1000)]), P)
    assert c["reason"] == "placed_syntenic_one_flank"
    c = CA.classify_locus(ev(site(None, None), nuc=[nucp()]), P)
    assert c["reason"] == "placed_site_unassessed"


def test_protein_only_and_low_identity_protein_ignored():
    pr = dict(contig="b1", strand="+", start=2001, end=3000, qcov=0.9, ident=0.95, fs_stop=0)
    c = CA.classify_locus(ev(SPANNED_DELETED, prot=[pr]), P)
    assert (c["state"], c["reason"]) == ("present", "placed_protein_only")
    para = dict(pr, ident=0.6)  # paralogue-level identity does not count as placement
    assert CA.classify_locus(ev(SPANNED_DELETED, prot=[para]), P)["state"] == "absent"


def test_present_degraded_partial_and_fs():
    c = CA.classify_locus(ev(SPANNED_PRESENT, nuc=[nucp(cov=0.6)]), P)
    assert (c["state"], c["reason"]) == ("present_degraded", "partial_placement")
    c = CA.classify_locus(ev(SPANNED_PRESENT, nuc=[nucp(cov=0.3)]), P)
    assert (c["state"], c["reason"]) == ("present_degraded", "partial_placement")
    pr = dict(contig="b1", strand="+", start=2001, end=3000, qcov=1.0, ident=0.95, fs_stop=2)
    c = CA.classify_locus(ev(SPANNED_PRESENT, nuc=[nucp(ident=0.95)], prot=[pr]), P)
    assert (c["state"], c["reason"]) == ("present_degraded", "b_copy_frameshift_or_stop")
    # near-identical full-length nucleotide copy: the stop is shared with A -> present
    c = CA.classify_locus(ev(SPANNED_PRESENT, nuc=[nucp(ident=0.995)], prot=[pr]), P)
    assert c["state"] == "present"
    # A itself has a frameshift -> no degraded call from fs
    c = CA.classify_locus(ev(SPANNED_PRESENT, nuc=[nucp(ident=0.95)], prot=[pr], a_frameshift=True), P)
    assert c["state"] == "present"


def test_partial_at_b_contig_end_is_present():
    c = CA.classify_locus(ev(site(fl(), dict(status="unaligned")), nuc=[nucp(start=2001, end=2500, cov=0.5, tlen=2500)]), P)
    assert (c["state"], c["reason"]) == ("present", "partial_at_b_contig_end")
    c = CA.classify_locus(ev(site(fl(), dict(status="unaligned")), nuc=[nucp(start=2001, end=2300, cov=0.3, tlen=2300)]), P)
    assert (c["state"], c["reason"]) == ("present", "partial_at_b_contig_end")


def test_repeat_locus_placed_elsewhere_is_not_assessable():
    far = nucp(contig="b9", start=10, end=1000)
    c = CA.classify_locus(ev(SPANNED_DELETED, nuc=[far], repeat_or_lc=True), P)
    assert (c["state"], c["reason"]) == ("not_assessable", "repeat_or_low_complexity_locus")
    c = CA.classify_locus(ev(SPANNED_PRESENT, nuc=[nucp()], repeat_or_lc=True), P)
    assert (c["state"], c["reason"]) == ("present", "placed_syntenic")


def test_absent_clean_deletion_and_divergent():
    c = CA.classify_locus(ev(SPANNED_DELETED), P)
    assert (c["state"], c["reason"]) == ("absent", "clean_deletion")
    # flanks spanned but B interval as long as the locus, sequence not matching -> not assessable
    c = CA.classify_locus(ev(SPANNED_PRESENT), P)
    assert (c["state"], c["reason"]) == ("not_assessable", "site_spanned_sequence_divergent")
    # interval just above the 50 % bound
    s = site(fl(start=1, end=2000), fl(start=2601, end=4600))
    assert CA.classify_locus(ev(s), P)["state"] == "not_assessable"
    s = site(fl(start=1, end=2000), fl(start=2401, end=4400))
    assert CA.classify_locus(ev(s), P)["state"] == "absent"


@pytest.mark.parametrize("site_,kw,reason", [
    (SPANNED_DELETED, dict(mito=True), "mito_contig"),
    (SPANNED_DELETED, dict(repeat_or_lc=True), "repeat_or_low_complexity_locus"),
    (site(None, fl()), {}, "a_flank_missing"),
    (site(dict(fl(), status="repetitive"), fl(start=2001, end=4000)), {}, "flank_repetitive"),
    (site(dict(status="unaligned"), fl(start=2001, end=4000)), {}, "flank_unaligned"),
    (site(fl(start=98001, end=100000), dict(status="unaligned")), {}, "b_contig_end"),
    (site(fl(), fl(contig="b2")), {}, "flanks_different_b_contigs"),
    (site(fl(), fl(strand="-", start=2001, end=4000)), {}, "flanks_not_collinear"),
    (site(fl(), fl(start=2101, end=4100), gaps={"b1": [(2050, 2060)]}), {}, "n_gap_in_b_site"),
])
def test_not_assessable_reasons(site_, kw, reason):
    c = CA.classify_locus(ev(site_, **kw), P)
    assert c["state"] == "not_assessable" and c["reason"] == reason


def test_every_reason_documented():
    import inspect
    src = inspect.getsource(CA.classify_locus) + inspect.getsource(CA.assess_site)
    for r in CA.REASONS:
        assert r in src or r in ("placed_syntenic", "placed_syntenic_one_flank", "placed_site_unassessed",
                                 "placed_nonsyntenic"), r


# ---------------------------------------------------------------------------------- helpers

def paf(rows):
    out = []
    for q, ql, qs, qe, st, t, tl, ts, te, nm, bl, AS in rows:
        out.append("\t".join(map(str, [q, ql, qs, qe, st, t, tl, ts, te, nm, bl, 60, "tp:A:P", f"AS:i:{AS}", "fs:i:1"])))
    return CA.parse_paf(out)


def test_parse_paf_tags():
    d = paf([("L1|fp", 1000, 0, 1000, "+", "b1", 5000, 100, 1100, 990, 1000, 980)])
    assert d.iloc[0].AS == 980 and d.iloc[0].fs == 1 and d.iloc[0].tp == "P"


def test_place_nucleotide_joins_split_alignment_and_separates_tandem_copies():
    ex = [(0, 1000)]
    split = paf([("q", 1000, 0, 500, "+", "b1", 100000, 1000, 1500, 500, 500, 500),
                 ("q", 1000, 500, 1000, "+", "b1", 100000, 3000, 3500, 500, 500, 490)])
    pl = CA.place_nucleotide(split, ex, P)
    assert len(pl) == 1 and pl[0]["exon_cov"] == 1.0
    tandem = paf([("q", 1000, 0, 1000, "+", "b1", 100000, 1000, 2000, 1000, 1000, 1000),
                  ("q", 1000, 0, 1000, "+", "b1", 100000, 2000, 3000, 1000, 1000, 1000)])
    assert len(CA.place_nucleotide(tandem, ex, P)) == 2


def test_flank_hit_repetitive():
    d = paf([("x|L", 2000, 0, 2000, "+", "b1", 100000, 0, 2000, 2000, 2000, 2000),
             ("x|L", 2000, 0, 2000, "+", "b7", 100000, 0, 2000, 1990, 2000, 1950)])
    assert CA.flank_hit(d, P)["status"] == "repetitive"
    assert CA.flank_hit(d.iloc[:1], P)["status"] == "ok"
    short = paf([("x|L", 2000, 0, 900, "+", "b1", 100000, 0, 900, 900, 900, 900)])
    assert CA.flank_hit(short, P)["status"] == "unaligned"


def _corr(rows):
    base = dict(state="present", subtype="", best_strand_b="+")
    return pd.DataFrame([{**base, **r} for r in rows])


def test_reciprocal_links():
    la = pd.DataFrame(dict(locus_id=["a1", "a2", "a3"], contig=["A"] * 3, start=[100, 5000, 9000], end=[900, 5900, 9900],
                           strand=["+", "+", "+"]))
    lb = pd.DataFrame(dict(locus_id=["b1", "b2"], contig=["B", "B"], start=[100, 5000], end=[900, 5900], strand=["+", "-"]))
    corr = _corr([dict(locus_id="a1", best_contig_b="B", best_start_b=100, best_end_b=900),
                  dict(locus_id="a2", best_contig_b="B", best_start_b=5000, best_end_b=5900),
                  dict(locus_id="a3", best_contig_b="B", best_start_b=5100, best_end_b=5800)])
    back = pd.DataFrame(dict(locus_id=["b1", "b2"], contig=["A", "A"], start=[100, 5000], end=[900, 5900], strand=["+", "+"]))
    out = CA.reciprocal_links(corr, la, lb, back).set_index("locus_id")
    assert out.loc["a1", "reciprocal"] and out.loc["a1", "subtype"] == "reciprocal" and out.loc["a1", "copy_relation"] == "1:1"
    # strand mismatch (b2 on '-' but placement '+') -> not reciprocal
    assert not out.loc["a2", "reciprocal"] and out.loc["a2", "subtype"] == "locus_in_B_not_reciprocal"
    # a2 and a3 both point at b2 -> many:1 (collapsed copies in B)
    assert out.loc["a3", "copy_relation"] == "many:1"


def test_presence_matrix():
    t1 = pd.DataFrame(dict(locus_id=["a", "b"], assembly_b="X", state=["present", "absent"], reason=["r", "s"],
                           subtype=["", ""], locus_id_b=["x1", ""]))
    t2 = pd.DataFrame(dict(locus_id=["a", "b"], assembly_b="Y", state=["not_assessable", "present_degraded"],
                           reason=["f", "g"], subtype=["", ""], locus_id_b=["", ""]))
    m = CA.presence_matrix([t1, t2]).set_index("locus_id")
    assert list(m.loc["a", ["state__X", "state__Y", "n_present", "n_not_assessable"]]) == ["present", "not_assessable", 1, 1]
    assert m.loc["b", "n_absent"] == 1 and m.loc["b", "n_present"] == 1


# ---------------------------------------------------------------------------------- end-to-end (tool)

MM = os.environ.get("MINIMAP2_BIN") or "minimap2"


@pytest.mark.skipif(shutil.which(MM) is None, reason="minimap2 not found (set MINIMAP2_BIN)")
def test_end_to_end_minimap2(tmp_path):
    rng = random.Random(3)
    a = "".join(rng.choice("ACGT") for _ in range(40000))
    loci = pd.DataFrame(dict(locus_id=["k1", "k2"], contig=["c1", "c1"], start=[10001, 25001], end=[11500, 26500],
                             strand=["+", "-"], segments=["10001-10400,11001-11500", "25001-26500"]))
    b = {"del": a[:10000] + a[11500:24000], "keep": a[24000:]}
    CA.write_fasta(b.items(), tmp_path / "B.fa")
    corr = CA.correspond(loci, {"c1": a}, str(tmp_path / "B.fa"), tmp_path, "A", "B", P,
                         gaps_b={k: CA.n_gaps(v) for k, v in b.items()}).set_index("locus_id")
    assert (corr.loc["k1", "state"], corr.loc["k1", "reason"]) == ("absent", "clean_deletion")
    assert corr.loc["k2", "state"] == "present"
