"""Unit tests: chains -> loci, family vote, flags (workflow/04_loci/loci_lib.py)."""
from __future__ import annotations

import random

import pandas as pd
import pytest

import loci_lib as LL
from test_chaining import hsp


def run(rows, meta=None, genome=None, **kw):
    p = LL.Params(**kw)
    h = LL.normalise_hsps(pd.DataFrame(rows), p)
    ch = LL.build_chains(h, p)
    loci, ch = LL.build_loci(ch, p)
    ann = LL.annotate_loci(loci, ch, meta, genome, {}, p)
    return ann, ch


def gene(target, base, exons, tlen, bits=100.0, strand="+", pident=80.0):
    """exons: list of (offset_nt, len_nt, tstart, tend)"""
    rows = []
    for off, ln, ts, te in exons:
        s, e = base + off, base + off + ln - 1
        q = (s, e) if strand == "+" else (e, s)
        rows.append(hsp(target=target, qstart=q[0], qend=q[1], tstart=ts, tend=te, tlen=tlen, bits=bits,
                        pident=pident))
    return rows


EX3 = [(0, 210, 1, 70), (600, 270, 71, 160), (1200, 300, 161, 260)]


def test_different_targets_same_gene_one_locus():
    rows = gene("T1", 1000, EX3, 260) + gene("T2", 1000, EX3, 260, bits=60)
    ann, _ = run(rows, anchor_mode="evalue")
    assert len(ann) == 1 and ann.iloc[0].n_supporting_targets == 2 and ann.iloc[0].best_target == "T1"


def test_opposite_strands_never_merge():
    rows = gene("T1", 1000, [(0, 900, 1, 300)], 300) + gene("T2", 1300, [(0, 900, 1, 300)], 300, strand="-")
    ann, _ = run(rows)
    assert sorted(ann["strand"]) == ["+", "-"]


def test_nested_same_strand_gene_in_intron_stays_separate():
    host = gene("H", 1000, [(0, 300, 1, 100), (5000, 300, 101, 200)], 200)
    nested = gene("N", 2500, [(0, 600, 1, 200)], 200)
    ann, _ = run(host + nested)
    assert len(ann) == 2


def test_tandem_paralogues_split_despite_bridging_fused_target():
    rows = []
    for k, base in enumerate([2000, 6000, 10000]):
        rows += gene("O1", base, EX3, 260, bits=120 - 5 * k)      # close homologue: one chain per copy
        rows += gene("O2", base, EX3, 260, bits=90)
    # fused two-copy target from a distant species aligning copy 2 (first half) + copy 3 (second half)
    rows += gene("F", 6000, EX3, 530, bits=60)
    rows += [hsp(target="F", qstart=10000 + o, qend=10000 + o + ln - 1, tstart=ts + 270, tend=te + 270, tlen=530,
                 bits=60) for o, ln, ts, te in EX3]
    ann, ch = run(rows)
    assert len(ann) == 3
    assert list(ann["start"]) == [2000, 6000, 10000]
    assert list(ann["end"]) == [3499, 7499, 11499]


def test_repeated_domain_gene_not_split_when_same_architecture_homologue_scores_best():
    # one gene, 4 exons each encoding one copy of a domain
    ex = [(0, 300, 1, 100), (800, 300, 101, 200), (1700, 300, 201, 300), (2500, 300, 301, 400)]
    rows = gene("MULTI", 1000, ex, 400, bits=150)        # same-architecture homologue (4 domains)
    for k, (o, ln, ts, te) in enumerate(ex):            # single-domain protein hits every exon
        rows.append(hsp(target="SINGLE", qstart=1000 + o, qend=1000 + o + ln - 1, tstart=1, tend=100, tlen=110,
                        bits=110))
    ann, _ = run(rows)
    assert len(ann) == 1
    # if the single-domain explanation clearly scores better, the copies are split (documented behaviour)
    rows = gene("MULTI", 1000, ex, 400, bits=50) + rows[4:]
    ann, _ = run(rows)
    assert len(ann) == 4


def test_multidomain_gene_with_fused_target_is_one_locus_and_two_families():
    A = [(0, 300, 1, 100), (700, 300, 101, 200)]
    B = [(1400, 300, 1, 100), (2100, 300, 101, 200)]
    rows = gene("FN_a", 1000, A, 210, bits=150) + gene("CAD_b", 1000, B, 210, bits=160)
    rows += gene("FUSED", 1000, [(0, 300, 1, 100), (700, 300, 101, 200), (1400, 300, 216, 315),
                                 (2100, 300, 316, 415)], 420, bits=90)
    meta = pd.DataFrame({"primary_family": ["FN3", "CADHERIN", "FN3"], "taxon_group": ["A", "B", "C"],
                         "organism": "", "description": "", "is_self_meta": False},
                        index=["FN_a", "CAD_b", "FUSED"])
    ann, _ = run(rows, meta=meta)
    assert len(ann) == 1
    r = ann.iloc[0]
    assert r.family == "FN3"                     # FN3: 300 (FN_a) + 360 (FUSED) bits vs CADHERIN 320
    assert r.family_distribution_topk == "FN3:0.673;CADHERIN:0.327"
    assert r.best_target == "FUSED" and r.best_target_family == "FN3"
    assert r.n_supporting_targets == 3


def test_family_vote_excludes_self_and_self_only_fallback():
    rows = gene("SELF1", 1000, [(0, 900, 1, 300)], 300, bits=500) + gene("X", 1000, [(0, 900, 1, 300)], 300, bits=100)
    rows += gene("SELF2", 50000, [(0, 900, 1, 300)], 300, bits=300)
    meta = pd.DataFrame({"primary_family": ["LECTIN", "FN3", "IG"], "taxon_group": ["Cestoda", "Vert", "Cestoda"],
                         "organism": ["Taenia solium", "", "Taenia solium"], "description": "",
                         "is_self_meta": [True, False, True]}, index=["SELF1", "X", "SELF2"])
    ann, _ = run(rows, meta=meta)
    a, b = ann.iloc[0], ann.iloc[1]
    assert a.best_target == "SELF1" and a.family == "FN3" and a.best_nonself_target == "X" and not a.self_only
    assert a.taxon_group_best == "Vert" and a.family_basis == "nonself"
    assert b.self_only and b.family == "IG" and b.family_basis == "self_only"


def test_low_complexity_measure():
    p = LL.Params()
    rnd = random.Random(1)
    AA = "ACDEFGHIKLMNPQRSTVWY"
    rand = "".join(rnd.choice(AA) for _ in range(300))
    coll = "".join("G" + rnd.choice("PPPAEKLRQDS") + rnd.choice("PPPAEKLRQDS") for _ in range(100))
    stp = "".join(rnd.choice("STPSTPSTPAGEQ") for _ in range(300))
    assert LL.low_complexity_fraction(rand, p) < 0.1
    assert LL.low_complexity_fraction(coll, p) >= p.lc_flag_frac
    assert LL.low_complexity_fraction(stp, p) >= p.lc_flag_frac
    assert LL.low_complexity_fraction("Q" * 50, p) == 1.0


def test_translate_segment_both_strands():
    seq = "ATGGCTTGGTAA"
    assert LL.translate_segment(seq, 1, 12, "+") == "MAW*"
    rc = seq.translate(str.maketrans("ACGT", "TGCA"))[::-1]
    assert LL.translate_segment(rc, 1, 12, "-") == "MAW*"


def test_partial_at_contig_edge_and_mito():
    # gene truncated by the contig end: target C-terminal half missing, locus 300 nt from the end
    rows = [hsp(contig="ctgA", qstart=9001, qend=9600, tstart=1, tend=200, tlen=400, qlen=9900)]
    rows += [hsp(contig="ctgB", qstart=5001, qend=6200, tstart=1, tend=400, tlen=400, qlen=50000)]
    p = LL.Params()
    h = LL.normalise_hsps(pd.DataFrame(rows), p)
    loci, ch = LL.build_loci(LL.build_chains(h, p), p)
    ann = LL.annotate_loci(loci, ch, None, None, {"ctgA": "ctgA nuclear", "ctgB": "ctgB mitochondrion complete"}, p)
    a = ann.set_index("contig")
    assert a.loc["ctgA", "partial_at_contig_edge"] and not a.loc["ctgB", "partial_at_contig_edge"]
    assert a.loc["ctgB", "mito_contig"] and not a.loc["ctgA", "mito_contig"]


def test_seg_overlap_and_merge():
    assert LL.seg_overlap([(1, 10), (20, 30)], [(5, 25)]) == 6 + 6
    assert LL._merge_intervals([(5, 10), (1, 3), (4, 4), (20, 22)]) == [(1, 10), (20, 22)]
    assert LL._union_len([(1, 10), (5, 12)]) == 12


def test_repeat_like_flag():
    # one library protein whose 60-aa segment hits 12 places genome-wide (TE-like) + one real gene
    rows = [hsp(target="REP", qstart=10_000 * k + 1, qend=10_000 * k + 180, tstart=100, tend=159, tlen=2500)
            for k in range(12)]
    rows += gene("REAL", 500_000, [(0, 900, 1, 300)], 300)
    ann, _ = run(rows)
    assert ann["repeat_like"].sum() == 12 and not ann.loc[ann.best_target == "REAL", "repeat_like"].any()
