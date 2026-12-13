"""Unit tests: HSP normalisation and chaining (workflow/04_loci/loci_lib.py)."""
from __future__ import annotations

import pandas as pd
import pytest

import loci_lib as LL


def hsp(contig="c1", target="T1", qstart=1000, qend=1299, tstart=1, tend=100, tlen=300, evalue=1e-30, bits=200.0,
        pident=80.0, alnlen=None, frame=None, qlen=100_000):
    alnlen = alnlen if alnlen is not None else tend - tstart + 1
    if frame is None:
        frame = (min(qstart, qend) - 1) % 3 + 1
        frame = frame if qstart <= qend else -frame
    return dict(query=contig, target=target, evalue=evalue, bits=bits, pident=pident, alnlen=alnlen,
                qstart=qstart, qend=qend, qframe=frame, qorfstart=qstart, qorfend=qend, qlen=qlen,
                tstart=tstart, tend=tend, tlen=tlen, theader=f"sp|{target}|X desc OS=Org OX=1", qheader=contig)


def chains_of(rows, **kw):
    p = LL.Params(**kw)
    h = LL.normalise_hsps(pd.DataFrame(rows), p)
    return LL.build_chains(h, p)


def test_normalise_minus_strand_and_thresholds():
    p = LL.Params(anchor_mode="evalue")
    h = LL.normalise_hsps(pd.DataFrame([hsp(qstart=2000, qend=1701, evalue=1e-5),
                                        hsp(pident=29.9), hsp(alnlen=49), hsp()]), p)
    assert h.loc[0, "strand"] == "-" and h.loc[0, "gstart"] == 1701 and h.loc[0, "gend"] == 2000
    assert list(h["anchor"]) == [False, False, False, True]   # E, identity, length thresholds
    assert list(h["member"]) == [True, True, True, True]      # all pass the permissive member E
    p2 = LL.Params(anchor_mode="evalue", evalue_mode_min_bits=250)
    assert not LL.normalise_hsps(pd.DataFrame([hsp()]), p2)["anchor"].any()


def test_three_exon_chain_plus_strand():
    rows = [hsp(qstart=1000, qend=1269, tstart=1, tend=90), hsp(qstart=1870, qend=2109, tstart=91, tend=170),
            hsp(qstart=2710, qend=3348, tstart=171, tend=383, tlen=383)]
    for r in rows:
        r["tlen"] = 383
    c = chains_of(rows)
    assert len(c) == 1
    r = c.iloc[0]
    assert r.n_hsps == 3 and r.gstart == 1000 and r.gend == 3348
    assert r.chain_tcov == pytest.approx(1.0)
    assert r.n_fs_stop == 0 and r.max_intron == 600


def test_three_exon_chain_minus_strand():
    # gene on minus strand: transcription order = descending genomic coordinate
    rows = [hsp(qstart=3348, qend=3079, tstart=1, tend=90), hsp(qstart=2478, qend=2239, tstart=91, tend=170),
            hsp(qstart=1638, qend=1000, tstart=171, tend=383)]
    for r in rows:
        r["tlen"] = 383
    c = chains_of(rows)
    assert len(c) == 1 and c.iloc[0].n_hsps == 3 and c.iloc[0].strand == "-"


def test_intron_longer_than_max_breaks_chain():
    rows = [hsp(qstart=1000, qend=1299, tstart=1, tend=100), hsp(qstart=20_000, qend=20_299, tstart=101, tend=200)]
    assert len(chains_of(rows, max_intron=10_000)) == 2
    assert len(chains_of(rows, max_intron=20_000)) == 1


def test_target_restart_gives_separate_chains():
    # two tandem copies of a single-exon gene matching the same target
    rows = [hsp(qstart=5000, qend=5899, tstart=1, tend=300), hsp(qstart=9000, qend=9899, tstart=1, tend=300)]
    assert len(chains_of(rows)) == 2


def test_restart_guard_does_not_chain_across_tandem_copies():
    # copies A and B, 3 exons each; copy A scores higher. Without the guard the DP links
    # A.e1 -> A.e2 -> B.e3 (collinear on the target, gap < max_intron).
    rows = []
    for base, bits in [(1000, 100.0), (7000, 80.0)]:
        rows += [hsp(qstart=base, qend=base + 209, tstart=1, tend=70, bits=bits),
                 hsp(qstart=base + 600, qend=base + 869, tstart=71, tend=160, bits=bits),
                 hsp(qstart=base + 1200, qend=base + 1499, tstart=161, tend=260, bits=bits)]
    for r in rows:
        r["tlen"] = 260
    c = chains_of(rows)
    assert sorted(c["n_hsps"]) == [3, 3]
    assert sorted(c["gstart"]) == [1000, 7000]


def test_frameshift_and_stop_detection():
    # in-frame stop: HSPs separated by one codon, target gap 1 aa
    rows = [hsp(qstart=1000, qend=1359, tstart=1, tend=120), hsp(qstart=1363, qend=2073, tstart=122, tend=358)]
    c = chains_of(rows)
    assert len(c) == 1 and c.iloc[0].n_fs_stop == 1
    # frameshift: next HSP starts 1 nt earlier/later in another frame, no target gap
    rows = [hsp(qstart=1000, qend=1449, tstart=1, tend=150), hsp(qstart=1449, qend=1988, tstart=151, tend=330)]
    assert chains_of(rows).iloc[0].n_fs_stop == 1
    # a real (short) intron is not a frameshift
    rows = [hsp(qstart=1000, qend=1449, tstart=1, tend=150), hsp(qstart=1500, qend=2039, tstart=151, tend=330)]
    assert chains_of(rows).iloc[0].n_fs_stop == 0


def test_chain_requires_an_anchor():
    weak = [hsp(qstart=1000, qend=1299, evalue=1e-5, tstart=1, tend=100),
            hsp(qstart=1900, qend=2199, evalue=1e-6, tstart=101, tend=200)]
    assert chains_of(weak, anchor_mode="evalue").empty
    # a strong exon rescues weak exons of the same gene (members)
    rows = weak + [hsp(qstart=2800, qend=3099, tstart=201, tend=300, evalue=1e-40)]
    c = chains_of(rows, anchor_mode="evalue")
    assert len(c) == 1 and c.iloc[0].n_hsps == 3 and c.iloc[0].n_anchor == 1
    # strict mode: only anchors are chained
    c = chains_of(rows, anchor_mode="evalue", strict_members=True)
    assert len(c) == 1 and c.iloc[0].n_hsps == 1


def test_large_target_overlap_not_chained():
    rows = [hsp(qstart=1000, qend=1299, tstart=1, tend=100), hsp(qstart=1600, qend=1899, tstart=40, tend=140)]
    assert len(chains_of(rows)) == 2
