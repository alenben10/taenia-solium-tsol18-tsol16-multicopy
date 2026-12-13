"""Selected-model egg class of workflow/14_host_interface/30_egg_specific_table.py (final integration, review S-006):
in calibrated mode the class counted on the SELECTED gene model of a WBPS19 family gene (module 06 step 31,
egg_evidence_class_selected_model) replaces the external class (WBPS19 introns); every other gene keeps the external
class; --no-selected-models and a missing file leave the table unchanged. Toy tables only; nothing is written to the repo.
Run: python -m pytest -q -p no:cacheprovider workflow/14_host_interface/tests/test_30_selected_model_override.py"""
import importlib.util
from pathlib import Path
from types import SimpleNamespace

import pandas as pd

HERE = Path(__file__).resolve().parents[1]
spec = importlib.util.spec_from_file_location("egg30sel", HERE / "30_egg_specific_table.py")
egg = importlib.util.module_from_spec(spec)
spec.loader.exec_module(egg)

B2, B1, E = "b2_spliced_one_library", "b1_spliced_both_exon_not_above_background", "e_not_above_background"


def _a():
    return pd.DataFrame(dict(gene_id=["G1", "G2", "G3"], egg_evidence_class=[B2, E, B2], cyst_max_TPM=[0.1, 0.0, 0.5]))


def _sel(tmp_path):
    p = tmp_path / "classes.tsv"
    pd.DataFrame(dict(unit_id=["G1", "G2", "tsol_wbps:L1"], row_type=["gene", "gene", "locus_without_gene_model"],
                      gene_id=["G1", "G2", ""], egg_evidence_class_selected_model=[B1, E, "not_measured_no_WBPS_gene"],
                      egg_rna_evidence_selected_model=["spliced_replicated", "no_spliced_read_multiexon", "no_spliced_read_multiexon"])
                 ).to_csv(p, sep="\t", index=False)
    return p


def test_family_genes_take_the_selected_model_class(tmp_path):
    a = _a()
    rec = egg.selected_model_override(a, SimpleNamespace(no_selected_models=False, egg_evidence_selected_models=str(_sel(tmp_path))))
    x = a.set_index("gene_id")
    assert x.loc["G1", "egg_evidence_class"] == B1 and x.loc["G1", "egg_evidence_class_wbps19_introns"] == B2
    assert x.loc["G2", "egg_evidence_class"] == E
    assert x.loc["G3", "egg_evidence_class"] == B2 and x.loc["G3", "egg_evidence_class_basis"] == "wbps19_introns"
    assert x.loc["G3", "egg_rna_evidence_selected_model"] == "not_family_unit"
    assert rec["applied"] and rec["n_genes_replaced"] == 2 and rec["changed"] == {"G1": f"{B2} -> {B1}"}
    # the calibrated tier follows the replaced class
    cls = ["a_spliced_replicated", B1, B2]
    assert [egg.calibrated_tier(c, m, cls) for c, m in zip(a.egg_evidence_class, a.cyst_max_TPM)] == [B1, "none", B2]


def test_switch_off_and_missing_file_leave_the_table_unchanged(tmp_path):
    for args in (SimpleNamespace(no_selected_models=True, egg_evidence_selected_models=str(_sel(tmp_path))),
                 SimpleNamespace(no_selected_models=False, egg_evidence_selected_models=str(tmp_path / "absent.tsv"))):
        a = _a()
        rec = egg.selected_model_override(a, args)
        assert not rec["applied"]
        pd.testing.assert_frame_equal(a, _a())
