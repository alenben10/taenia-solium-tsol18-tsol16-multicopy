"""Hand-checked cases for the interim egg tier rule, spliced-support and discordance rules
(workflow/14_host_interface/30_egg_specific_table.py). Run:
    python -m pytest -q workflow/14_host_interface/tests/test_30_egg_tiers.py"""
import importlib.util
from pathlib import Path

import numpy as np
import pytest

HERE = Path(__file__).resolve().parents[1]
spec = importlib.util.spec_from_file_location("egg30", HERE / "30_egg_specific_table.py")
egg = importlib.util.module_from_spec(spec)
spec.loader.exec_module(egg)
R = egg.INTERIM_RULE
L1, L2 = egg.L1, egg.L2


def g(t1, t2, n1, n2, cmax, smax=0.0):
    return {f"egg_TPM_{L1}": t1, f"egg_TPM_{L2}": t2, f"egg_NumReads_{L1}": n1, f"egg_NumReads_{L2}": n2,
            "cyst_max_TPM": cmax, "egg_mean_TPM": (t1 + t2) / 2, "cyst_max_stage_mean_TPM": smax}


def test_strict_tier():
    assert egg.tier_of(g(10, 10, 10, 10, 1.99), R) == "egg_specific_strict"       # all boundaries inclusive
    assert egg.tier_of(g(500, 300, 200, 150, 0), R) == "egg_specific_strict"
    # one cyst library at 2 TPM -> not egg-specific; egg mean 10 >= 8 x stage mean 1 -> enriched
    assert egg.tier_of(g(10, 10, 10, 10, 2.0, smax=1.0), R) == "egg_enriched"


def test_count_floor_moves_genes_down():
    # 12 TPM in both, but only 4 fragments in library 2 -> fails strict, passes lenient on library 1
    assert egg.tier_of(g(12, 12, 15, 4, 0.5), R) == "egg_specific_lenient"
    # short model: 30 TPM on 3 + 3 fragments -> no egg-specific tier; enriched also needs >= 10 reads in sum
    assert egg.tier_of(g(30, 30, 3, 3, 0.0), R) == "none"


def test_lenient_tier():
    assert egg.tier_of(g(0, 653, 0, 284, 0.3), R) == "egg_specific_lenient"        # TsM_000140700-like
    assert egg.tier_of(g(9.99, 400, 50, 9, 0.0), R) == "none" or \
        egg.tier_of(g(9.99, 400, 50, 9, 0.0), R) == "egg_enriched"                 # lib2 fails count floor
    assert egg.tier_of(g(9.99, 400, 50, 9, 0.0), R) != "egg_specific_lenient"
    assert egg.tier_of(g(40, 0, 20, 0, 1.5), R) == "egg_specific_lenient"


def test_enriched_tier():
    # expressed in cysts (max 30 TPM in one library) but egg mean 400 >= 8 x highest stage mean 20
    assert egg.tier_of(g(500, 300, 300, 200, 30, smax=20), R) == "egg_enriched"
    # fold 7.5 < 8 -> none
    assert egg.tier_of(g(160, 140, 100, 100, 30, smax=20), R) == "none"
    # egg mean 9 < 10 -> none
    assert egg.tier_of(g(9, 9, 50, 50, 5, smax=0.1), R) == "none"


def test_missing_expression_is_no_call():
    assert egg.tier_of(g(np.nan, 10, 10, 10, 0), R) == "none"


def test_spliced_support():
    assert egg.spliced_support(0, 500) == "NA"            # single-exon model
    assert egg.spliced_support(3, 2) == "yes"
    assert egg.spliced_support(3, 1) == "no"
    assert egg.spliced_support(1, 0) == "no"


def test_discordance():
    assert egg.discordant(5, 0.0)                          # 5 spliced reads at the locus, salmon ~0
    assert not egg.discordant(4, 0.0)
    assert not egg.discordant(500, 1.0)                    # salmon >= 1 TPM: concordant
