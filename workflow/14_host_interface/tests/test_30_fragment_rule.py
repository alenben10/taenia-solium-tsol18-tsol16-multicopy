"""Fragment rule of workflow/14_host_interface/30_egg_specific_table.py (final integration, freeze 2): a gene whose frozen
annotation says sp_gpi_topology_call_r2 == not_called_fragment gets no signal-peptide / GPI / TM / topology call and is in
neither egg-specific secretion subset; every other cell keeps its bytes.
Run: python -m pytest -q -p no:cacheprovider workflow/14_host_interface/tests/test_30_fragment_rule.py"""
import importlib.util
import io
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

HERE = Path(__file__).resolve().parents[1]
REPO = HERE.parents[1]
spec = importlib.util.spec_from_file_location("egg30frag", HERE / "30_egg_specific_table.py")
egg = importlib.util.module_from_spec(spec)
spec.loader.exec_module(egg)


def _toy():
    return pd.DataFrame(dict(gene_id=["G1", "G2", "G3"], secreted_or_surface_pred=["gpi", "tm_no_sp", "secreted"],
                             sp_deepsig=["yes", "no", "yes"], sp_deepsig_end=[16.0, np.nan, 21.0],
                             predgpi_score=[0.123456789, np.nan, 1.0], secretory_sp=[1, 0, 1], n_tm_uniform=[0, 1, 0],
                             topology_class_uniform=["gpi_anchored", "other_single_pass", "secreted"]))


def _tsv(df):
    buf = io.StringIO()
    df.to_csv(buf, sep="\t", index=False, float_format="%.5g", lineterminator="\n")
    return buf.getvalue().splitlines()


def test_mask_only_the_fragment_gene_and_keep_other_bytes():
    a = _toy()
    before = _tsv(a)
    m = egg.mask_fragment_calls(a.copy(), ["G2"])
    after = _tsv(m)
    assert after[0] == before[0] and after[1] == before[1] and after[3] == before[3]
    row = m.set_index("gene_id").loc["G2"]
    for c in ("secreted_or_surface_pred", "sp_deepsig", "predgpi_score", "secretory_sp", "n_tm_uniform",
              "topology_class_uniform"):
        assert row[c] == egg.NOT_CALLED, c
    assert int((m.secretory_sp.eq(1)).sum()) == 2              # integer column still compares as numbers
    sec = m.secreted_or_surface_pred.isin(["secreted", "gpi"])
    tm = m.secreted_or_surface_pred.isin(["sp_tm", "tm_no_sp"])
    assert not (sec | tm)[m.gene_id == "G2"].any()


def test_no_fragment_no_change():
    a = _toy()
    assert _tsv(egg.mask_fragment_calls(a.copy(), [])) == _tsv(a)


@pytest.mark.skipif(not (REPO / "results/host_interface/egg_specific_secreted.calibrated.tsv").exists(), reason="run 30_ first")
def test_outputs_follow_the_frozen_annotation():
    frag = egg.fragment_genes()
    assert "TsM_000120000" in frag
    for f in ("egg_specific_secreted.tsv", "egg_specific_secreted.calibrated.tsv"):
        s = pd.read_csv(REPO / "results/host_interface" / f, sep="\t", dtype=str)
        assert not set(s.gene_id) & set(frag), f
    g = pd.read_csv(REPO / "results/host_interface/egg_specific_genes.calibrated.tsv", sep="\t", dtype=str)
    r = g.set_index("gene_id").loc["TsM_000120000"]
    assert r.secreted_or_surface_pred == egg.NOT_CALLED and r.topology_class_uniform == egg.NOT_CALLED
