"""Round-2 (S2-03 / S2-04 / S2-18) tests on the r2_* outputs and the round-2 columns of the member table (no network,
no external tools). Run: python -m pytest -q -p no:cacheprovider workflow/11_integration/gene_models/tests"""
import re
import sys
import warnings
from pathlib import Path

import pandas as pd
import pytest

HERE = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(HERE))
import gmlib as G  # noqa: E402
import r2lib as L  # noqa: E402

OUT = G.OUT
SIX = {"RNA_supported_complete", "RNA_supported_partial", "homology_only", "contradicted",
       "fragment_of_gene_split_across_contigs", "single_exon_not_assessable"}
HYBRID_L084 = "revised:TsM_000120000:curated5p_WBPS3p:tsol_wbps:L084"
PARTNER_KINDS = ("partner_model_in_tsol_wbps", "partner_contig_in_tsol_wbps_without_model",
                 "partner_not_assembled_in_tsol_wbps", "unknown")
needs_out = pytest.mark.skipif(not (OUT / "r2_model_evidence_classes.tsv").exists(), reason="run run_all.sh first")


def t(name):
    return pd.read_csv(OUT / name, sep="\t", low_memory=False)


@needs_out
def test_six_class_vocabulary_and_flags():
    U = t("r2_model_evidence_classes.tsv")
    assert set(U.r2_evidence_class) <= SIX
    assert set(U.r2_within_contig_class) <= SIX - {"fragment_of_gene_split_across_contigs"}
    assert set(U.fragment_flag) <= {"proven_by_transcript", "probable", "possible_contig_edge_only", "none"}
    assert set(U.protein_prediction_status) <= {"complete_protein", "fragment_no_protein_prediction", "unresolved"}
    assert set(U.override_basis) <= {"a", "b", "none"}
    ov = U.override_basis.isin(["a", "b"])
    assert (U[ov].r2_evidence_class == "fragment_of_gene_split_across_contigs").all()
    assert (U[~ov].r2_evidence_class == U[~ov].r2_within_contig_class).all()
    assert (U[U.override_basis == "a"].fragment_flag == "proven_by_transcript").all()
    assert (U[U.override_basis == "b"].fragment_flag == "probable").all()


@needs_out
def test_one_row_per_unit():
    U = t("r2_model_evidence_classes.tsv")
    S = G.read_round1("model_selection.tsv")
    assert len(U) == len(S) == 95
    assert U.unit_id.is_unique and set(U.unit_id) == set(S.unit_id)


@needs_out
def test_fragment_partners_partner_status_and_evidence_exist():
    U = t("r2_model_evidence_classes.tsv")
    X = t("r2_cross_contig_evidence.tsv")
    ids, units = set(X.evidence_id), set(U.unit_id)
    for r in U.itertuples():
        if r.fragment_flag in ("proven_by_transcript", "probable"):
            assert isinstance(r.partner_status, str) and r.partner_status != "NA"
            assert any(k in r.partner_status for k in PARTNER_KINDS), r.unit_id
            for p in str(r.fragment_partners).split(";"):
                assert p in units or p.startswith(("contig_only:", "other_assembly:", "not_assembled:", "paralogue-level")), p
            for e in str(r.fragment_evidence).split(";"):
                assert e == "none" or e in ids, e
            assert r.colinearity_check != "NA"
        if r.fragment_flag == "proven_by_transcript":
            assert r.fragment_evidence != "none"
    assert t("r2_gene_groups.tsv").n_units.sum() == 95


@needs_out
def test_read_pairs_and_soft_clips_never_link_units():
    X = t("r2_cross_contig_evidence.tsv")
    rx = X[X.evidence_type.isin(["rnaseq_mate_pair_group", "rnaseq_softclip_group"])]
    assert not (rx.verdict == "supports_cross_contig_transcript").any()
    U = t("r2_model_evidence_classes.tsv").set_index("unit_id")
    read_ids = set(rx.evidence_id)
    for r in U.itertuples():
        assert not (set(str(r.fragment_evidence).split(";")) & read_ids), r.Index
    # complete, RNA-supported ORFs with only read links keep their class and protein status
    for u in ("TsM_000833000", "tsol_wbps:L106"):
        assert U.loc[u, "fragment_flag"] == "none", u
        assert U.loc[u, "r2_evidence_class"] == U.loc[u, "r2_within_contig_class"] == "RNA_supported_complete", u
        assert U.loc[u, "protein_prediction_status"] == "complete_protein", u
        assert U.loc[u, "contig_link_note"] != "none", u


@needs_out
def test_gene_groups_only_from_links_passing_colinearity():
    GG = t("r2_gene_groups.tsv")
    X = t("r2_cross_contig_evidence.tsv")
    passing = X[(X.verdict == "supports_cross_contig_transcript") &
                ~X.evidence_type.isin(["rnaseq_mate_pair_group", "rnaseq_softclip_group"])]
    for r in GG[GG.n_units > 1].itertuples():
        for lk in r.links.split(";"):
            a, b = lk.split("+", 1)
            both = passing[(passing.units_at_a.astype(str).str.contains(a, regex=False) & passing.units_at_b.astype(str).str.contains(b, regex=False)) |
                           (passing.units_at_a.astype(str).str.contains(b, regex=False) & passing.units_at_b.astype(str).str.contains(a, regex=False))]
            assert len(both[both.evidence_type != "query_runs_off_contig_end"]) >= 1, lk
        assert r.merge_basis == "transcript_link_passing_colinearity_test"
    # the paralogue cross-hit L111 / contig_02230 does not merge, TsM_000308000 is untouched
    U = t("r2_model_evidence_classes.tsv").set_index("unit_id")
    assert U.loc["TsM_000308000", "fragment_flag"] == "none"
    assert U.loc["TsM_000308000", "gene_group_id"] != U.loc["TsM_000819700", "gene_group_id"]
    assert "paralogous copy" in U.loc["TsM_000308000", "r2_note"]
    assert U.loc["TsM_000085200", "gene_group_id"] == U.loc["TsM_000120000", "gene_group_id"]
    assert U.loc["TsM_000833000", "gene_group_id"] != U.loc["TsM_001033600", "gene_group_id"]
    assert U.loc["tsol_wbps:L064", "gene_group_id"] != U.loc["TsM_001033600", "gene_group_id"]
    assert "partner_not_assembled_in_tsol_wbps(complete_on tsol_mex:MIEF01008406.1)" in U.loc["TsM_000819700", "partner_status"]
    pe = X[(X["query"] == "GT891899.1") & (X.evidence_type == "EST_split")]
    assert (pe.verdict == "paralog_exon_cross-hit_true_partner_not_in_tsol_wbps").all()
    M = t("membership_change_requests.tsv")
    assert not ((M.key.str.contains("TsM_000308000")) & (M.column == "family_class")).any()


@needs_out
def test_withdrawn_model_not_selected_anywhere():
    W = t("r2_withdrawn_models.tsv")
    assert HYBRID_L084 in set(W.model_id)
    U = t("r2_model_evidence_classes.tsv")
    assert not set(U.r2_model) & set(W.model_id)
    for f in ("r2_joined_models.tsv", "r2_changed_model_features.tsv", "intermediate/r2_model_catalogue.tsv"):
        assert HYBRID_L084 not in set(t(f).model_id)
    T = t("family_member_table.tsv")
    assert not set(T.model_selected) & set(W.model_id)
    assert not set(T.r2_model) & set(W.model_id)
    u = U.set_index("unit_id").loc["TsM_000120000"]
    assert u.protein_prediction_status == "fragment_no_protein_prediction"
    F = t("r2_changed_model_features.tsv").set_index("model_id")
    assert F.loc[u.r2_model, "sp_call"] == "not_called_fragment" and F.loc[u.r2_model, "gpi_call"] == "not_called_fragment"


@needs_out
def test_TsM_000120000_has_no_signal_peptide_or_gpi_call_in_member_table():
    T = pd.read_csv(OUT / "family_member_table.tsv", sep="\t", dtype=str, keep_default_na=False).set_index("unit_id")
    r = T.loc["TsM_000120000"]
    for c in ("sp_call", "sp_deepsig", "sp_tmbed", "gpi_call_predgpi", "predgpi_omega_probability", "n_tm"):
        assert r[c] == "not_called_fragment", c
    txt = " ".join(str(v) for v in r.values).lower()
    for bad in ("predicted gpi-anchored", "predicted secreted", "omega site", "signal peptide + predgpi"):
        assert bad not in txt, bad
    assert r.secretion_prediction_wording.startswith("fragment: no signal-peptide / GPI call")
    # every fragment: no call; unresolved round-2 models: not presented
    for u, x in T.iterrows():
        if x.protein_prediction_status == "fragment_no_protein_prediction":
            assert x.sp_call == x.gpi_call_predgpi == "not_called_fragment", u
        if x.protein_prediction_status == "unresolved" and x.model_selected.startswith("r2:"):
            assert x.sp_call == "not_presented_unresolved", u


@needs_out
def test_member_table_round2_columns_and_unchanged_rows():
    T = pd.read_csv(OUT / "family_member_table.tsv", sep="\t", dtype=str, keep_default_na=False)
    U = pd.read_csv(OUT / "r2_model_evidence_classes.tsv", sep="\t", dtype=str, keep_default_na=False).set_index("unit_id")
    for c in ("r2_model", "r2_evidence_class", "r2_within_contig_class", "fragment_flag", "fragment_partners", "partner_status",
              "gene_group_id", "protein_prediction_status", "model_withdrawn_round2", "published_name",
              "published_immunisation_result", "published_immunisation_reference", "published_localisation_stage",
              "published_localisation_reference", "published_results_verification_level", "secretion_prediction_wording"):
        assert c in T.columns, c
    assert len(T) == 95 and T.unit_id.is_unique
    S = G.read_round1("model_selection.tsv", dtype=str, keep_default_na=False).set_index("unit_id")
    for r in T.itertuples():
        assert r.r2_model == U.loc[r.unit_id, "r2_model"]
        assert r.fragment_flag == U.loc[r.unit_id, "fragment_flag"]
        changed = U.loc[r.unit_id, "r2_model"] != S.loc[r.unit_id, "model_selected"]
        if not changed:
            assert r.model_selected == S.loc[r.unit_id, "model_selected"], r.unit_id
        else:
            assert r.model_selected == U.loc[r.unit_id, "r2_model"], r.unit_id
    D = pd.read_csv(OUT / "family_member_table.data_dictionary.tsv", sep="\t")
    assert list(D.column) == list(T.columns)
    # the curated published-results file is joined if present (absent file / gene -> NA)
    pub = G.ROOT / "config/published_experimental_results.tsv"
    if not pub.exists():
        warnings.warn("config/published_experimental_results.tsv absent: published_* columns are NA")
        assert (T.published_name == "NA").all()
    else:
        P = pd.read_csv(pub, sep="\t", dtype=str, keep_default_na=False).drop_duplicates("gene_id").set_index("gene_id")
        for r in T.itertuples():
            if r.unit_id in P.index and P.loc[r.unit_id, "published_name"] not in ("", "NA"):
                assert r.published_name == P.loc[r.unit_id, "published_name"], r.unit_id


@needs_out
def test_joined_and_completed_cds_translate_to_protein():
    prot = G.read_fasta(OUT / "r2_joined_models.faa")
    cds = G.read_fasta(OUT / "r2_joined_models.cds.fna")
    assert set(prot) == set(cds) and prot
    for k, nt in cds.items():
        assert len(nt) % 3 == 0 and nt[:3] == "ATG" and nt[-3:] in G.STOPS
        assert G.translate(nt[:-3]) == prot[k]
    E = t("r2_joined_models.tsv")
    seq = G.read_fasta(L.BUNDLE / "genome_segments.fa")
    for kk, v in G.read_fasta(L.BUNDLE / "other_assembly_segments.fa").items():
        seq[kk.split("|", 1)[1]] = v
    for k, nt in cds.items():
        ex = E[E.model_id == k].sort_values("exon_order")
        s = ""
        for r in ex.itertuples():
            for part in str(r.cds_part).split(";"):
                if part == "none":
                    continue
                a, b = map(int, part.split("-"))
                x = seq[r.contig][a - 1:b].upper()
                s += G.revcomp(x) if r.strand == "-" else x
        assert s == nt, k
    # TsM_000819700 completed from tsol_mex: 156 aa, identical to the earlier joined protein (same tail exon)
    k = "r2:TsM_000819700:completed_from_tsol_mex_MIEF01008406.1"
    assert k in prot and len(prot[k]) == 156
    assert set(E[E.model_id == k].assembly) == {"tsol_wbps", "tsol_mex"}


@needs_out
def test_key_numbers_recomputed():
    K = t("r2_key_numbers.tsv").set_index("name").value.astype(str)
    U = t("r2_model_evidence_classes.tsv")
    for c in SIX:
        assert int(K[f"r2_units_{c}"]) == int((U.r2_evidence_class == c).sum())
    for f in ("proven_by_transcript", "probable", "possible_contig_edge_only", "none"):
        assert int(K[f"r2_fragment_flag_{f}"]) == int((U.fragment_flag == f).sum())
    P = pd.read_csv(G.AF / "proteome_family_members.tsv", sep="\t")
    oaf = set(P[(P.tag == "tsol_wbps") & P.family_class.isin(["OAF_member", "OAF_oncA_mixed"])].gene_id)
    assert int(K["n_OAF_annotated_gene_models"]) == len(oaf) == 42
    Ui = U.set_index("unit_id")
    assert int(K["n_OAF_annotated_gene_models_with_fragment_flag_proven"]) == int(Ui.loc[sorted(oaf)].fragment_flag.eq("proven_by_transcript").sum())
    CR = t("r2_cdna_records.tsv")
    assert int(K["n_family_relevant_records"]) == len(CR)
    assert int(K["n_ESTs_examined"]) == len(t("r2_est_examination.tsv"))
    assert int(K["n_membership_change_requests"]) == len(t("membership_change_requests.tsv"))
    CS = t("r2_gene_complement_statement.tsv")
    r = CS[(CS.table_part == "per_set_summary") & CS.set.str.startswith("OAF unit-bearing")].iloc[0]
    assert K[f"distinct_genes_range[{r.set}]"] == f"{int(r.distinct_genes_lower_bound)}-{int(r.distinct_genes_upper_bound)}"
    assert r.distinct_genes_lower_bound <= r.distinct_genes_upper_bound <= r.n_models_or_loci
    GG = t("r2_gene_groups.tsv")
    merges = sum(len([u for u in g.split(";") if u in oaf]) - 1 for g in GG.units if sum(u in oaf for u in g.split(";")) > 1)
    assert int(r.distinct_genes_lower_bound) == 42 - merges


@needs_out
def test_cdna_records_key_cases():
    C = t("r2_cdna_records.tsv").set_index("accession")
    gu = C.loc["GU338867.1"]
    for a in L.ASSEMBLIES:
        assert gu[f"split_or_single_contig_{a}"].startswith("split("), a
    assert "internal Met" in gu.annotated_start_check and "TsM_000085200" in gu.annotated_start_check
    assert gu.annotated_cds_form.startswith("cds1:B-type") and "A-type" in gu.transcript_form_supported
    assert C.loc["AF267124.1", "split_or_single_contig_tsol_wbps"].startswith("runs_off_contig_end(nt 1-1301 of 1815")


def test_cs_walk_and_window():
    runs = L.cs_walk(":10*ag:5+tt:3-c:4", "+", 0, 24, 100)
    assert runs[0] == ("=", 1, 10, 101, 110) and runs[1] == ("*", 11, 11, 111, 111)
    assert runs[3] == ("+", 17, 18, 116, 116) and runs[5][0] == "-"
    rr = L.cs_walk(":10", "-", 0, 10, 0)
    assert rr[0] == ("=", 1, 10, 1, 10)


@needs_out
def test_wording_rules():
    bad = ("restored gene", "42 genes")
    for f in ("R2_GENE_MODELS_REPORT.md", "WPE_REPORT.md"):
        txt = (OUT / f).read_text()
        txt = re.sub(r'[Nn]ever "42 genes"', "", txt)
        for b in bad:
            assert b not in txt, (f, b)
        assert "restored" not in txt.lower(), f
    F = t("r2_changed_model_features.tsv")
    for w in F.prediction_wording.astype(str):
        assert ("predicted" in w) or w.startswith(("fragment", "no signal", "unknown", "N-terminus unresolved", "exons beyond"))
