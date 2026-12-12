"""Round-1 expression flags of module 08 (60_expression_join.py -> 70_build_outputs.py).

Module 08 must READ the egg RNA evidence and the activation flag from the expression module and must not write the
retired round-0 flags (egg_detected: TPM >= 1 in an egg library; the 5-contrast activation rule). Data-dependent:
skipped when the module outputs are absent (fresh clone)."""
from pathlib import Path

import pandas as pd
import pytest

REPO = Path(__file__).resolve().parents[3]
MASTER = REPO / "results/adhesome/tsol_adhesome_genes.tsv"
EGG = REPO / "results/expression/egg_evidence_genes.tsv"
ACT = REPO / "results/expression/activation_response.tsv"
pytestmark = pytest.mark.skipif(not (MASTER.exists() and EGG.exists() and ACT.exists()),
                                reason="module 06/08 outputs not present")


@pytest.fixture(scope="module")
def master():
    return pd.read_csv(MASTER, sep="\t", dtype=str, keep_default_na=False)


def test_retired_flags_absent(master):
    retired = {"egg_detected", "egg_libraries_TPM_ge1", "mean_TPM__egg",   # flags retired in round 1
               "egg_log2FC_vs_mean_of_other_stage_groups_DESCRIPTIVE"}
    assert not retired & set(master.columns)
    assert not [c for c in master.columns if c.startswith(("log2FC__PRE_", "log2FC__EV_", "log2FC__POST_"))]


def test_egg_evidence_read_from_expression_module(master):
    ev = pd.read_csv(EGG, sep="\t", dtype=str, usecols=["gene_id", "egg_rna_evidence", "egg_evidence_class"])
    ev = ev.set_index("gene_id")
    m = master.set_index("gene_id")
    inn = m.index.intersection(ev.index)
    assert (m.loc[inn, "egg_rna_evidence"] == ev.loc[inn, "egg_rna_evidence"]).all()
    assert (m.loc[inn, "egg_evidence_class"] == ev.loc[inn, "egg_evidence_class"]).all()
    # recommended use: spliced-RNA classes a, b1, b2 only; replicated = a, b1
    use = m.egg_rna_evidence_use == "yes"
    assert set(m.loc[use, "egg_evidence_class"].str[:2]) <= {"a_", "b1", "b2"}
    rep = m.egg_rna_evidence_replicated == "yes"
    assert set(m.loc[rep, "egg_evidence_class"].str[:2]) <= {"a_", "b1"}
    assert (rep <= use).all()


def test_activation_read_from_expression_module(master):
    act = pd.read_csv(ACT, sep="\t", dtype=str, keep_default_na=False,
                      usecols=["gene_id", "activation_responsive", "activation_direction"]).set_index("gene_id")
    m = master.set_index("gene_id")
    inn = m.index.intersection(act.index)
    assert (m.loc[inn, "activation_responsive"] == act.loc[inn, "activation_responsive"]).all()
    assert (m.loc[m.index.difference(act.index), "activation_responsive"] == "not_tested").all()
