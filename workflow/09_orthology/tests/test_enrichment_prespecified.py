"""Mantel-Haenszel common OR (hand-computed 2x2x2) and the like-for-like 2x2 construction of
13_enrichment_prespecified.py."""
import importlib.util
import math
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

W = Path(__file__).resolve().parents[1]
spec = importlib.util.spec_from_file_location("enrich13", W / "13_enrichment_prespecified.py")
E = importlib.util.module_from_spec(spec)
spec.loader.exec_module(E)


def test_mantel_haenszel_hand_computed():
    # stratum 1: a=10 b=20 c=5 d=40 (n=75); stratum 2: a=3 b=7 c=6 d=24 (n=40)
    # MH OR = (10*40/75 + 3*24/40) / (20*5/75 + 7*6/40) = (5.3333 + 1.8) / (1.3333 + 1.05) = 7.1333/2.3833 = 2.993
    t = [[[10, 20], [5, 40]], [[3, 7], [6, 24]]]
    orr, lo, hi = E.mantel_haenszel(t)
    assert orr == pytest.approx(7.133333 / 2.383333, rel=1e-5)
    from statsmodels.stats.contingency_tables import StratifiedTable
    st = StratifiedTable([np.array(x) for x in t])
    assert orr == pytest.approx(st.oddsratio_pooled)
    clo, chi = st.oddsratio_pooled_confint()
    assert lo == pytest.approx(clo, rel=1e-6) and hi == pytest.approx(chi, rel=1e-6)


def test_mantel_haenszel_single_stratum_equals_sample_or():
    orr, lo, hi = E.mantel_haenszel([[[4, 226], [120, 7318]]])
    assert orr == pytest.approx(4 * 7318 / (226 * 120))
    assert lo < orr < hi


def test_mantel_haenszel_identical_strata():
    t = [[2, 8], [4, 16]]
    orr, _, _ = E.mantel_haenszel([t, t])
    assert orr == pytest.approx(1.0)


def test_like_for_like_filter():
    # genes: p1..p4 have a Pfam-GA domain, n1..n2 do not; p1 adhesion (Pfam-GA), p2 OAF, p3 oncA-like
    idx = pd.Index(["p1", "p2", "p3", "p4", "n1", "n2"])
    feat = pd.Series([True, True, True, False, True, False], index=idx)
    pf = pd.Series([True, True, True, True, False, False], index=idx)
    adh = pd.Series([True, False, True, False, False, False], index=idx)      # p3 also has an adhesion Pfam (fn3)
    oaf = pd.Series([False, True, False, False, False, False], index=idx)
    onca = pd.Series([False, False, True, False, False, False], index=idx)
    # primary: universe = Pfam-GA genes minus OAF and oncA-like -> {p1, p4}; test = {p1}
    assert E.table2x2(adh, feat, pf & ~oaf & ~onca) == [[1, 0], [0, 1]]
    # genes without Pfam-GA never enter the primary universe; excluding OAF only keeps p3 in the test set
    assert E.table2x2(adh, feat, pf & ~oaf) == [[2, 0], [0, 1]]


def test_holm():
    assert E.holm([0.01, 0.04]) == pytest.approx([0.02, 0.04])
    assert E.holm([0.04, 0.01]) == pytest.approx([0.04, 0.02])
    assert E.holm([0.6, 0.9]) == pytest.approx([1.0, 1.0])     # 2 x 0.6 = 1.2, capped at 1
