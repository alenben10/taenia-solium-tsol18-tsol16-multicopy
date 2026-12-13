"""WP-E plug-in (intlib.load_model_overrides): the master table takes every family / oncA-like / family-associated
model from the evidence-graded gene-model tables; a missing column fails loudly; named cases; the withdrawn candidate
tiers are read by no step, test or plan of module 11."""
import re
import sys
from pathlib import Path

import pandas as pd
import pytest

HERE = Path(__file__).resolve().parent
D = HERE.parent
sys.path.insert(0, str(D))
import intlib as I  # noqa: E402

MASTER = I.OUT / "tsol_adhesome_master.tsv"
needs_master = pytest.mark.skipif(not MASTER.exists(), reason="run 04_build_master.py first")


def test_missing_column_fails_with_file_and_column(tmp_path, monkeypatch):
    path, cols = I.INPUTS["wpe_selection"]
    S = pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False).drop(columns=["model_support_strength"])
    p = tmp_path / "model_selection.tsv"
    S.to_csv(p, sep="\t", index=False)
    monkeypatch.setitem(I.INPUTS, "wpe_selection", (p, cols))
    with pytest.raises(KeyError, match="model_support_strength") as e:
        I.load_model_overrides()
    assert "model_selection.tsv" in str(e.value)


def test_missing_table_fails(tmp_path, monkeypatch):
    path, cols = I.INPUTS["wpe_integrity"]
    monkeypatch.setitem(I.INPUTS, "wpe_integrity", (tmp_path / "model_integrity.tsv", cols))
    with pytest.raises(FileNotFoundError, match="gene_models/run_all.sh"):
        I.load_model_overrides()


def test_plugin_keys_and_columns():
    g, l_ = I.load_model_overrides()
    assert list(g.columns) == list(I.MODEL_OVERRIDE_COLUMNS) == list(l_.columns)
    U = I.load_family_union(["tsol_wbps"])
    assert set(g.gene_id) == set(U.gene_id)            # every WBPS family gene (incl. family_associated_noFnIII)
    assert l_.locus_id_module10.str.startswith("tsol_wbps:").all()
    assert set(g.model_selected_source) | set(l_.model_selected_source) <= {
        "WBPS", "curated", "locus_model", "read_corrected_automatic", "hybrid_automatic",
        # round 2 (gene-model plug-in e17): joined / fragment / completed models
        "round2_joined", "round2_fragment", "round2_completed_from_other_assembly"}
    nocall = pd.concat([g, l_])
    nocall = nocall[nocall.sp_call_selected.isin(["not_called_fragment", "not_presented_unresolved"])]
    assert (nocall.n_tm_selected.astype(str) == nocall.sp_call_selected).all()   # marker kept, no number invented


@needs_master
def test_named_cases_in_master():
    M = pd.read_csv(MASTER, sep="\t", dtype=str, keep_default_na=False)
    G = M[M.gene_id != ""].set_index("gene_id")
    t18 = G.loc["TsM_000390400"]
    assert t18.model_used == "curated:tsol_wbps:L050" and t18.model_selected_source == "curated"
    assert t18.model_evidence_class == "RNA_supported" and int(float(t18.protein_length_effective)) == 130
    S = pd.read_csv(I.INPUTS["wpe_selection"][0], sep="\t", dtype=str, keep_default_na=False).set_index("unit_id")
    # L060: the hybrid model (curated 5' part + RNA-supported final WBPS19 exon), predicted GPI-anchored
    r = G.loc["TsM_000334200"]
    assert r.model_selected_source == "hybrid_automatic" and r.needs_manual_review == "yes"
    assert r.topology_class_effective == "gpi_anchored" and "GPI-anchored" in r.secretion_prediction_effective
    assert r.wbps19_columns_caveat != ""
    # round 2: L084 / TsM_000120000 is a proven 3' fragment of a gene split across contigs - NO signal-peptide,
    # GPI or topology value anywhere in the master (triage section 8), and never "restored"
    r = G.loc["TsM_000120000"]
    assert r.model_used == S.model_selected["TsM_000120000"] and r.model_selected_source == "round2_fragment"
    assert r.topology_class_effective == "not_called_fragment" and r.sp_effective == "not_called_fragment"
    assert r.secretion_prediction_effective.startswith("not_called_fragment")
    assert not re.search(r"predicted (secreted|GPI)", r.secretion_prediction_effective)
    assert r.surface_candidate_effective in ("not_called_fragment", "not_applicable")
    # round 2: TsM_000085200 carries the joined model (5' end unresolved, not a protein prediction)
    r = G.loc["TsM_000085200"]
    assert r.model_used == S.model_selected["TsM_000085200"] and r.model_used.startswith("r2:joined:")
    assert r.model_support_strength == S.model_support_strength["TsM_000085200"]
    assert r.selected_protein_differs_from_wbps19 == "yes" and r.wbps19_columns_caveat != ""
    assert r.secretion_prediction_effective.startswith("not presented")
    assert not M.apply(lambda x: x.astype(str).str.contains(r"\brestored\b", regex=True)).any().any()


@needs_master
def test_master_has_no_round0_curated_rule():
    M = pd.read_csv(MASTER, sep="\t", dtype=str, keep_default_na=False)
    assert not M.model_used.isin(["module10_curated", "WBPS19"]).any()
    assert not M.model_selection_basis.str.contains("round-0 rule").any()
    for c in ("model_tier", "existing_model_class", "curated_protein", "curated_sp"):
        assert c not in M.columns, c
    fam = M[M.count_class.isin(["OAF_only", "OAF_oncA_mixed", "oncA_like_only", "family_associated_noFnIII"]) & (M.gene_id != "")]
    for c in ("model_used", "model_selected_source", "model_evidence_class", "model_support_strength", "model_evidence_sources",
              "needs_manual_review", "protein_length_effective", "secretion_prediction_effective", "integrity_pass",
              "integrity_fail_reasons", "corrected_name"):
        assert c in M.columns, c
    for c in ("model_used", "model_evidence_class", "model_support_strength", "needs_manual_review", "integrity_pass", "corrected_name"):
        assert (fam[c] != "").all() and not fam[c].str.startswith("not_assessed").any(), c
    # every row whose selected protein differs from WBPS19 carries the WBPS19-columns caveat
    d = M[M.selected_protein_differs_from_wbps19 == "yes"]
    assert len(d) and (d.wbps19_columns_caveat.str.contains("computed on the WBPS19")).all()
    DD = pd.read_csv(I.OUT / "tsol_adhesome_master.data_dictionary.tsv", sep="\t")
    assert list(DD.column) == list(M.columns)


def test_no_candidate_tier_path_is_read():
    """no step, test or plan of module 11 reads the withdrawn tier files at their old location"""
    bad = re.compile(r"results/integrated/candidate_tier|OUT\s*/\s*[\"']candidate_tier|\bcandidate_tier\w*\.tsv[\"']\s*\)")
    files = [p for p in D.glob("*.py")] + [D / "run_all.sh"] + [p for p in (D / "tests").glob("*.py") if p.name != Path(__file__).name]
    files += [p for p in (D / "gene_models").glob("*.py")]
    hits = []
    for p in files:
        for n, line in enumerate(p.read_text().splitlines(), 1):
            if bad.search(line) and "superseded_round0" not in line and "SNAP" not in line:
                hits.append(f"{p.name}:{n}: {line.strip()}")
    assert hits == []
    assert "06_candidate_tiers" not in (D / "run_all.sh").read_text()
    for f in ("candidate_tiers.tsv", "candidate_tier_counts.tsv", "candidate_tier_sensitivity.tsv"):
        assert not (I.OUT / f).exists(), f
        assert (I.OUT / "superseded_round0" / f).exists(), f
    assert (I.OUT / "superseded_round0" / "README.md").exists()
