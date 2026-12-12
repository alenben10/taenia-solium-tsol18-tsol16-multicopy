"""workflow/04_loci_next/te_repeat_filter.py: rule logic on hand-made evidence rows, copy-number clustering,
domain->genome mapping for the intact-ORF check, six-frame translation, and integrity of te_pfam_domains.tsv
against Pfam-A.hmm.dat.gz (skipped when the Pfam file is absent)."""
from __future__ import annotations

import gzip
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


T = _load("te_repeat_filter", REPO / "workflow" / "04_loci_next" / "te_repeat_filter.py")

GOOD = dict(te_strong_locus="", te_strong_flank="", te_target_frac=0.0, copy_number_50=0, domain_present=True,
            orf_intact_over_domain=True)


@pytest.mark.parametrize("change,cls,verdict,reason", [
    ({}, "none", "pass", ""),
    (dict(te_strong_locus="RVT_1"), "te_domain_locus", "fail", "te_domain_locus"),
    (dict(te_strong_flank="rve"), "te_domain_flank", "fail", "te_domain_flank"),
    (dict(te_target_frac=0.5), "te_domain_targets", "fail", "te_domain_targets"),
    (dict(te_target_frac=0.29), "none", "pass", ""),
    (dict(te_target_frac=1.0, te_targets_n=1), "none", "pass", ""),          # a single TE-carrying target
    (dict(te_target_frac=0.5, te_targets_n=2), "te_domain_targets", "fail", "te_domain_targets"),
    (dict(copy_number_50=3), "multicopy", "fail", "multicopy"),
    (dict(copy_number_50=2), "none", "pass", ""),
    (dict(domain_present=False, orf_intact_over_domain=False), "none", "fail", "no_pfam_domain"),
    (dict(orf_intact_over_domain=False), "none", "fail", "orf_not_intact_over_domain"),
    (dict(te_strong_locus="RVT_1", copy_number_50=50), "te_domain_locus+multicopy", "fail", "te_domain_locus;multicopy"),
    (dict(copy_number_50=float("nan")), "none", "fail", "copy_number_missing"),
])
def test_rule(change, cls, verdict, reason):
    row = {**GOOD, **change}
    c, v, r = T.classify(row, max_copies=2, te_target_frac=0.3)
    assert (c, v, r) == (cls, verdict, reason)


def test_weak_te_domain_alone_does_not_fail():
    row = {**GOOD, "te_weak_locus": "zf-CCHC", "te_weak_flank": "Chromo"}
    assert T.classify(row, 2, 0.3)[1] == "pass"


def test_te_hits_split_strong_weak():
    te = T.load_te_list()
    s, w = T.te_hits({"PF00078", "PF00098", "PF00041"}, te)
    assert s == ["RVT_1"] and w == ["zf-CCHC"]


def hsps(rows):
    return pd.DataFrame(rows, columns=["sseqid", "pident", "qstart", "qend", "sstart", "send"])


def test_count_placements_excludes_own_site_and_clusters_exons():
    h = hsps([("c1", 100, 1, 500, 1001, 1500),          # own site
              ("c2", 95, 1, 250, 5001, 5250),            # copy 1, exon 1
              ("c2", 95, 251, 500, 9001, 9250),          # copy 1, exon 2 (4 kb downstream: same placement)
              ("c3", 85, 1, 200, 100, 299),              # partial copy (40 %)
              ("c4", 70, 1, 500, 1, 500)])               # below 80 % identity
    covs = T.count_placements(h, 500, ("c1", 1001, 1500))
    assert sorted(round(c, 2) for c in covs) == [0.4, 1.0]


def test_count_placements_separates_distant_copies_and_strands():
    h = hsps([("c2", 99, 1, 500, 1, 500), ("c2", 99, 1, 500, 100001, 100500), ("c2", 99, 1, 500, 200500, 200001)])
    assert len(T.count_placements(h, 500, None)) == 3


def test_six_frames_and_translate():
    assert T.translate("ATGGCCTAA") == "MA*"
    fr = dict(T.six_frames("ATGGCCTAA"))
    assert fr["+0"] == "MA*" and fr["-0"] == "LGH"


def test_domain_intact_maps_envelope_to_genome():
    class R:  # minimal locus row: two exons on '+', domain in exon 2 only
        segments = "1-300,1001-1300"; start = 1; end = 1300; strand = "+"; frame_shift_or_stop = False
    pf = pd.DataFrame(dict(pfam_acc=["PF00041"], pfam_name=["fn3"], domain_score=[50.0], env_from=[110], env_to=[190]))
    dp, ok, name = T.domain_intact(R, pf, [], "M" * 200, set(), {"PF00041"})
    assert dp and ok and name == "fn3"
    # a frameshifted chain over exon 2 breaks the domain; one over exon 1 does not
    assert not T.domain_intact(R, pf, [[(1100, 1200)]], "M" * 200, set(), set())[1]
    assert T.domain_intact(R, pf, [[(10, 200)]], "M" * 200, set(), set())[1]
    # stop codon inside the envelope
    assert not T.domain_intact(R, pf, [], "M" * 150 + "*" + "M" * 49, set(), set())[1]
    # only TE domains -> no domain to check
    assert T.domain_intact(R, pf, [], "M" * 200, {"PF00041"}, set())[0] is False


def test_domain_intact_minus_strand():
    class R:
        segments = "1-300,1001-1300"; start = 1; end = 1300; strand = "-"; frame_shift_or_stop = False
    # protein runs 1300->1001 then 300->1; aa 1-100 = 1300..1001
    pf = pd.DataFrame(dict(pfam_acc=["PF1"], pfam_name=["d"], domain_score=[1.0], env_from=[1], env_to=[50]))
    assert not T.domain_intact(R, pf, [[(1200, 1250)]], "M" * 200, set(), set())[1]
    assert T.domain_intact(R, pf, [[(10, 50)]], "M" * 200, set(), set())[1]


DAT = REPO / "data" / "pfam" / "Pfam-A.hmm.dat.gz"


def test_te_list_wellformed():
    te = T.load_te_list()
    assert te.pfam_acc.is_unique and set(te.strength) == {"strong", "weak"}
    assert te.pfam_acc.str.match(r"^PF\d{5}$").all()
    for core in ("RVT_1", "RVT_2", "rve", "RVP", "Helitron_like_N", "Tnp_P_element", "MULE", "DDE_Tnp_1_7"):
        assert te.set_index("pfam_name").loc[core, "strength"] == "strong"
    for weak in ("Exo_endo_phos", "zf-CCHC", "Chromo"):
        assert te.set_index("pfam_name").loc[weak, "strength"] == "weak"


@pytest.mark.skipif(not DAT.exists(), reason="Pfam-A.hmm.dat.gz not present")
def test_te_list_matches_pfam_dat():
    acc2id = {}
    with gzip.open(DAT, "rt") as fh:
        cur = None
        for ln in fh:
            if ln.startswith("#=GF ID"):
                cur = ln.split()[2]
            elif ln.startswith("#=GF AC"):
                acc2id[ln.split()[2].split(".")[0]] = cur
    te = T.load_te_list()
    bad = [(a, n, acc2id.get(a)) for a, n in zip(te.pfam_acc, te.pfam_name) if acc2id.get(a) != n]
    assert not bad, bad


def test_vectorised_placements_equal_reference():
    import random
    rng = random.Random(5)
    rows = []
    for q in ("q1", "q2"):
        for _ in range(60):
            c = rng.choice(["c1", "c2", "c3"]); s = rng.randint(1, 200000); L = rng.randint(50, 300)
            qs = rng.randint(1, 400); st = (s, s + L) if rng.random() < 0.5 else (s + L, s)
            rows.append(dict(qseqid=q, sseqid=c, pident=rng.choice([75.0, 85.0, 99.0]), qstart=qs, qend=qs + L,
                             sstart=st[0], send=st[1], qlen=500))
    b = pd.DataFrame(rows)
    own = {"q1": ("c1", 1000, 50000)}
    vec = T.placement_cov_table(b, own)
    for q in ("q1", "q2"):
        ref = sorted(round(x, 6) for x in T.count_placements(b[b.qseqid == q], 500, own.get(q)))
        got = sorted(round(x, 6) for x in vec[vec.qseqid == q]["cov"])
        assert ref == got
