"""workflow/04_loci_next: bit-score vs E-value anchor rule, standardised E-values (R3-04).

The _next modules are loaded under distinct module names (both directories contain loci_lib.py and the
conftest puts workflow/04_loci on sys.path); end-to-end tests run the _next scripts in a subprocess.
"""
from __future__ import annotations

import importlib.util
import math
import sys
from pathlib import Path

import pandas as pd
import pytest

from test_chaining import hsp

REPO = Path(__file__).resolve().parents[2]
NEXT = REPO / "workflow" / "04_loci_next"


def load_next(name):
    spec = importlib.util.spec_from_file_location(f"next_{name}", NEXT / f"{name}.py")
    mod = importlib.util.module_from_spec(spec)
    sys.modules[spec.name] = mod            # dataclasses need the module registered (distinct name: next_*)
    spec.loader.exec_module(mod)
    return mod


NL = load_next("loci_lib")
N_C50, N_SELF = 268_904_741, 237_604


def norm(rows, source="main", **kw):
    return NL.normalise_hsps(pd.DataFrame(rows), NL.Params(**kw), source)


def test_defaults_are_bits_mode():
    p = NL.Params()
    assert p.anchor_mode == "bits" and p.min_bits == 63.0 and p.member_min_bits == 43.0
    assert p.min_pident == 30.0 and p.min_alnlen == 50


def test_self_hit_anchor_by_evalue_but_not_by_bits():
    # 55-bit alignment to a self-set protein: per-ORF E ~1e-12 against the 0.24 M-residue self set passes E <= 1e-10,
    # but the same alignment against c50 would have E ~1e-9 (10 bits more) -> no anchor by the bit rule
    r = [hsp(evalue=1e-12, bits=55.0, pident=60.0, tstart=1, tend=80)]
    assert norm(r, "self", anchor_mode="evalue")["anchor"].tolist() == [True]
    assert norm(r, "self", anchor_mode="bits")["anchor"].tolist() == [False]
    assert norm(r, "self", anchor_mode="bits")["member"].tolist() == [True]     # 55 >= 43: may join a chain


def test_long_orf_library_hit_anchor_by_bits_but_not_by_evalue():
    # 66 bits on a 1000-codon ORF against c50: per-ORF E ~3e-9 (> 1e-10) although the score is above 63 bits
    r = [hsp(evalue=3e-9, bits=66.0, pident=45.0, tstart=1, tend=90)]
    assert norm(r, "main", anchor_mode="evalue")["anchor"].tolist() == [False]
    assert norm(r, "main", anchor_mode="bits")["anchor"].tolist() == [True]


def test_identity_and_length_rules_kept_in_bits_mode_and_members():
    rows = [hsp(bits=200.0, pident=29.9), hsp(bits=200.0, alnlen=49), hsp(bits=63.0), hsp(bits=62.0),
            hsp(bits=42.0, evalue=1e-4)]
    h = norm(rows, anchor_mode="bits")
    assert h["anchor"].tolist() == [False, False, True, False, False]
    assert h["member"].tolist() == [True, True, True, True, False]
    he = norm(rows, anchor_mode="evalue")
    assert bool(he["member"].iloc[-1])                                   # E 1e-4 <= 1e-3: member in E mode


def test_legacy_min_bits_filter_only_in_evalue_mode():
    r = [hsp(evalue=1e-30, bits=200.0)]
    assert not norm(r, anchor_mode="evalue", evalue_mode_min_bits=250)["anchor"].any()
    assert norm(r, anchor_mode="evalue")["anchor"].all()
    with pytest.raises(ValueError):
        norm(r, anchor_mode="foo")


def _loci(rows_main, rows_self, **kw):
    p = NL.Params(**kw)
    h = pd.concat([NL.normalise_hsps(pd.DataFrame(rows_main), p, "main") if rows_main else None,
                   NL.normalise_hsps(pd.DataFrame(rows_self), p, "self") if rows_self else None])
    ch = NL.build_chains(h, p)
    loci, ch = NL.build_loci(ch, p)
    ann = NL.annotate_loci(loci, ch, None, None, {}, p) if len(loci) else pd.DataFrame()
    return ann, ch


def test_self_only_locus_disappears_in_bits_mode_library_locus_appears():
    self_rows = [hsp(target="S1", qstart=5000, qend=5269, tstart=1, tend=90, evalue=4e-12, bits=56.0, pident=55.0)]
    main_rows = [hsp(target="L1", qstart=20000, qend=20299, tstart=1, tend=100, evalue=2e-9, bits=67.0, pident=40.0)]
    e_ann, _ = _loci(main_rows, self_rows, anchor_mode="evalue")
    b_ann, _ = _loci(main_rows, self_rows, anchor_mode="bits")
    assert e_ann["self_only"].tolist() == [True]                     # only the self-set hit anchors in E mode
    assert b_ann["self_only"].tolist() == [False] and b_ann.iloc[0].best_target == "L1"


def test_standardised_evalue():
    ch = pd.DataFrame({"source": ["main", "self", "other"], "best_evalue": [1e-20, 1e-12, 1e-5]})
    std = NL.standardise_evalues(ch, {"main": N_C50, "self": N_SELF}, N_C50)
    assert math.isclose(std[0], 1e-20, rel_tol=1e-3)
    assert math.isclose(std[1], 1e-12 * N_C50 / N_SELF, rel_tol=1e-3)     # ~1.13e-9: 10.1 bits
    assert math.isnan(std[2])                                             # unknown database size
    assert NL.standardise_evalues(ch, {"main": N_C50}, None).isna().all()


def test_alp_model_reproduces_mmseqs_evalues():
    """derive_bitscore_thresholds: the fitted ALP model maps bits <-> per-ORF E for both database sizes."""
    D = load_next("derive_bitscore_thresholds")
    lam2, log2K = 0.394749, -4.4730
    P = [1.6043, -21.80, 30.81, -665.9]           # fit on the real pilot c50 table (thresholds_bitscore_derivation)
    b100, _ = D.bits_for_evalue(1e-10, 100, N_C50, P, lam2, log2K)
    b100s, _ = D.bits_for_evalue(1e-10, 100, N_SELF, P, lam2, log2K)
    assert 60 < b100 < 62.5 and abs((b100 - b100s) - math.log2(N_C50 / N_SELF)) < 1.5
    b150, _ = D.bits_for_evalue(1e-10, 150, N_C50, P, lam2, log2K)
    assert round(b150) == 63                                              # the default --min-bits
    # per-contig BLASTX space is much larger: E 1e-10 needs > 75 bits on a 68-kb contig
    bb, raw, ell, space = D.blastx_bits_for_evalue(1e-10, 68000, 1066030 * 737.4, 1066030)
    assert bb > 75 and 100 < ell < 250
