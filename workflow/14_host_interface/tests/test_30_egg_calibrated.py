"""Calibrated egg-evidence mode of workflow/14_host_interface/30_egg_specific_table.py (hand-checked cases).
Run: python -m pytest -q workflow/14_host_interface/tests/test_30_egg_calibrated.py"""
import importlib.util
from pathlib import Path

import numpy as np
import pytest

HERE = Path(__file__).resolve().parents[1]
spec = importlib.util.spec_from_file_location("egg30cal", HERE / "30_egg_specific_table.py")
egg = importlib.util.module_from_spec(spec)
spec.loader.exec_module(egg)
CL = egg.CAL_DEFAULT_CLASSES


def test_class_counts_as_egg_evidence_only_if_listed():
    assert egg.calibrated_tier("a_spliced_replicated", 0.6, CL) == "a_spliced_replicated"       # TSOL18-like
    assert egg.calibrated_tier("b2_spliced_one_library", 0.0, CL) == "b2_spliced_one_library"
    # round 1: unspliced coverage classes are not RNA evidence (recommended_use == no)
    assert egg.calibrated_tier("d_unspliced_one_library", 0.0, CL) == "none"
    assert egg.calibrated_tier("c1_unspliced_replicated_multiexon", 0.0, CL) == "none"
    assert egg.calibrated_tier("c2_unspliced_replicated_singleexon", 0.0, CL) == "none"   # TsM_000027300-like
    assert egg.calibrated_tier("e_not_above_background", 0.0, CL) == "none"                     # 8,897 TPM gene can still be 'e'
    assert egg.calibrated_tier("e1_coverage_not_above_local_background", 0.0, CL) == "none"
    assert egg.calibrated_tier("f_not_assessable", 0.0, CL) == "none"
    assert egg.calibrated_tier("", 0.0, CL) == "none"
    assert egg.calibrated_tier(np.nan, 0.0, CL) == "none"


def test_cyst_criterion_is_ours_and_strict_below_threshold():
    assert egg.calibrated_tier("b1_spliced_both_exon_not_above_background", 1.99, CL) != "none"
    assert egg.calibrated_tier("b1_spliced_both_exon_not_above_background", 2.0, CL) == "none"   # boundary: < 2
    assert egg.calibrated_tier("a_spliced_replicated", 50.0, CL) == "none"                       # expressed in cysts
    assert egg.calibrated_tier("a_spliced_replicated", 3.0, CL, max_cyst_tpm=5) != "none"        # parameter
    assert egg.calibrated_tier("a_spliced_replicated", np.nan, CL) == "none"                      # no cyst data


def test_class_list_from_definitions(tmp_path):
    p = tmp_path / "defs.tsv"
    p.write_text("egg_evidence_class\tevidence_strength\trecommended_use\n"
                 "f_not_assessable\tnone\tno\n"
                 "a_spliced_replicated\tsolid\tyes\n"
                 "b2_spliced_one_library\tmoderate-weak (not replicated)\tyes\n"
                 "e_not_above_background\tnone\tno\n"
                 "d_unspliced_one_library\tweak (unspliced coverage only)\tno\n")
    assert egg.egg_evidence_classes(p) == ["a_spliced_replicated", "b2_spliced_one_library"]
    assert egg.class_selection_method(p).startswith("recommended_use")
    # a definitions table without recommended_use (the frozen 01:19 copy) no longer falls back to evidence_strength
    q = tmp_path / "defs_old.tsv"
    q.write_text("egg_evidence_class\tevidence_strength\n"
                 "a_spliced_replicated\tsolid\nd_unspliced_one_library\tweak (unspliced coverage only)\n")
    assert egg.egg_evidence_classes(q) == CL
    # explicit list wins; missing file falls back to the default (a, b1, b2)
    assert egg.egg_evidence_classes(p, "a_spliced_replicated") == ["a_spliced_replicated"]
    assert egg.egg_evidence_classes(tmp_path / "absent.tsv") == CL
    assert CL == ["a_spliced_replicated", "b1_spliced_both_exon_not_above_background", "b2_spliced_one_library"]


def test_replicated_classes_are_a_b1():
    assert egg.CAL_REPLICATED == {"a_spliced_replicated", "b1_spliced_both_exon_not_above_background"}


DEFS = HERE.parents[1] / "results/expression/egg_evidence_class_definitions.tsv"


@pytest.mark.skipif(not DEFS.exists(), reason="expression results not present")
def test_default_equals_expression_team_recommended_use():
    assert egg.egg_evidence_classes(DEFS) == CL
