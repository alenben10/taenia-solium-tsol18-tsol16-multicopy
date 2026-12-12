"""Fast tests of WP-E (no network, no external tools).
Run: python -m pytest -q -p no:cacheprovider workflow/11_integration/gene_models/tests"""
import sys
from pathlib import Path

import pandas as pd
import pytest

HERE = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(HERE))
import gmlib as G  # noqa: E402

OUT = G.OUT


def ev(max1=0, est=0, est_clean=0, contra=False):
    return dict(max_unique_one_library=max1, est_exact_all=est, est_exact_excl_caveat=est_clean, contradicted=contra)


# ------------------------------------------------------------------ intron / model rules
def test_intron_class_rule():
    assert G.intron_class(ev(5))["intron_evidence"] == "RNA_supported"
    assert G.intron_class(ev(1))["intron_evidence"] == "no_RNA_evidence"
    assert G.intron_class(ev(0, est=1, est_clean=1))["intron_evidence"] == "RNA_supported"
    k = G.intron_class(ev(2))
    assert k["support_marginal"] and k["marginal_reason"] == "exactly_2_unique_fragments_in_best_library"
    k = G.intron_class(ev(0, est=3, est_clean=0))
    assert k["support_marginal"] and "caveat" in k["marginal_reason"]
    assert G.intron_class(ev(50, contra=True))["intron_evidence"] == "contradicted_by_RNA"
    k = G.intron_class(ev(3, est=1, est_clean=0))
    assert k["supported_by_rnaseq"] and k["supported_by_est"] and not k["support_marginal"]


def test_model_class_rule():
    assert G.model_class([]) == "not_assessable_single_exon"
    assert G.model_class(["RNA_supported"] * 2) == "RNA_supported"
    assert G.model_class(["RNA_supported", "no_RNA_evidence"]) == "RNA_partially_supported"
    assert G.model_class(["no_RNA_evidence"]) == "homology_only"
    assert G.model_class(["RNA_supported", "contradicted_by_RNA"]) == "contradicted_by_RNA"


def cand(src, cls, ns=0, nc=0, conf=0, complete=True, shared=0, elig=True, marg=0, sup=None):
    return dict(source=src, model_evidence_class=cls, n_supported=ns, n_contradicted=nc, n_read_conflicts=conf + nc,
                complete_orf=complete, n_shared_with_homology=shared, eligible=elig, n_supported_nonmarginal=ns - marg,
                supported_introns=set(sup) if sup is not None else {(i, i) for i in range(ns)})


def test_selection_contradicted_curated_supported_wbps():
    c = [cand("curated:L", "contradicted_by_RNA", 0, 1), cand("WBPS:g", "RNA_partially_supported", 1)]
    best, why, _ = G.select_model(c, "curated:L")
    assert best["source"] == "WBPS:g" and why.startswith("a_i_")


def test_selection_homology_never_overrules_rna():
    c = [cand("WBPS:g", "RNA_supported", 2), cand("curated:L", "homology_only", 0)]
    assert G.select_model(c, "WBPS:g")[0]["source"] == "WBPS:g"
    assert G.select_model(c, "curated:L")[0]["source"] == "WBPS:g"


def test_selection_keeps_round0_without_rna():
    c = [cand("WBPS:g", "homology_only"), cand("curated:L", "homology_only")]
    best, why, _ = G.select_model(c, "curated:L")
    assert best["source"] == "curated:L" and why.startswith("c_")
    c = [cand("WBPS:g", "contradicted_by_RNA", 1, 1), cand("curated:L", "homology_only")]
    best, why, _ = G.select_model(c, "WBPS:g")
    assert best["source"] == "WBPS:g" and "unresolved" in why


def test_selection_homology_tiebreak_and_ineligible_hybrid():
    c = [cand("WBPS:g", "RNA_partially_supported", 1), cand("revised:h", "RNA_partially_supported", 1, shared=1)]
    assert G.select_model(c, "curated:L")[0]["source"] == "revised:h"
    c[1]["eligible"] = False
    assert G.select_model(c, "curated:L")[0]["source"] == "WBPS:g"


def test_selection_marginal_only_never_replaces_case_TsM_000085200():
    """lead review, exact case: WBPS19 model (194 aa) RNA_supported by ONE caveat-library EST on its only intron;
    locus model L028 (333 aa) RNA_partially_supported, its two supported introns each resting on ONE caveat-library EST
    (one of them the WBPS intron), third intron without evidence. The annotation must be kept."""
    wbps = cand("WBPS:TsM_000085200", "RNA_supported", ns=1, marg=1, sup=[(24581, 24803)])
    l028 = cand("locus_model:tsol_wbps:L028", "RNA_partially_supported", ns=2, marg=2,
                sup=[(24048, 24277), (24581, 24803)])
    best, why, why_not = G.select_model([wbps, l028], "WBPS:TsM_000085200")
    assert best["source"] == "WBPS:TsM_000085200" and why == "a_keep_round0_model_RNA_supported"
    assert why_not["locus_model:tsol_wbps:L028"].startswith("marginal_only")
    # the same marginal-only candidate does not replace a contradicted model either (model stays unresolved)
    wbps_c = cand("WBPS:TsM_000085200", "contradicted_by_RNA", ns=0, nc=1)
    best, why, why_not = G.select_model([wbps_c, l028], "WBPS:TsM_000085200")
    assert best["source"] == "WBPS:TsM_000085200" and why.startswith("b_") and "unresolved" in why


def test_selection_rule_ii_strictly_better_and_keeps_supported_introns():
    r0 = cand("WBPS:g", "RNA_partially_supported", ns=1, sup=[(10, 20)])
    better = cand("curated:L", "RNA_supported", ns=2, sup=[(10, 20), (30, 40)])
    assert G.select_model([r0, better], "WBPS:g")[0]["source"] == "curated:L"
    equal = cand("curated:L", "RNA_supported", ns=1, sup=[(12, 20)])
    best, _, why_not = G.select_model([r0, equal], "WBPS:g")
    assert best["source"] == "WBPS:g" and why_not["curated:L"].startswith("not_strictly_better")
    drops = cand("curated:L", "RNA_supported", ns=2, sup=[(30, 40), (50, 60)])
    best, _, why_not = G.select_model([r0, drops], "WBPS:g")
    assert best["source"] == "WBPS:g" and why_not["curated:L"].startswith("lacks_round0_supported_intron")
    # a homology-only / single-exon annotation is replaced by a non-marginal RNA-supported model (rule ii)
    h = cand("WBPS:g", "not_assessable_single_exon")
    rc = cand("revised:g:read_corrected:WBPS:g", "RNA_supported", ns=1)
    best, why, _ = G.select_model([h, rc], "WBPS:g")
    assert best["source"].startswith("revised:") and why.startswith("a_ii_")


def test_support_strength_and_sources():
    assert G.support_strength(0, 0, 0) == "not_assessable"
    assert G.support_strength(2, 0, 0) == "none"
    assert G.support_strength(2, 2, 0) == "robust"
    assert G.support_strength(3, 2, 1) == "includes_marginal"
    assert G.support_strength(3, 2, 2) == "marginal_only"
    i = lambda ev, rs, est, estc, cd: dict(intron_evidence=ev, supported_by_rnaseq=rs, supported_by_est=est,  # noqa: E731
                                           supported_by_est_excl_caveat=estc, supported_by_published_cDNA=cd)
    assert G.evidence_sources([]) == "not_assessable_single_exon"
    assert G.evidence_sources([i("no_RNA_evidence", False, False, False, False)]) == "none"
    assert G.evidence_sources([i("RNA_supported", False, False, False, True)] * 2) == "published_cDNA"
    assert G.evidence_sources([i("RNA_supported", False, True, False, False)]) == "EST_caveat_library_only"
    assert G.evidence_sources([i("RNA_supported", True, True, True, False), i("contradicted_by_RNA", True, False, False, False)]) == "RNAseq+EST"
    assert G.model_construction("revised:x:read_corrected:WBPS:x", "revised") == "read_corrected_automatic"
    assert G.model_construction("revised:x:curated5p_WBPS3p:tsol_wbps:L1", "revised") == "hybrid_automatic"
    assert G.model_construction("WBPS:x", "WBPS") == "WBPS"


# ------------------------------------------------------------------ ORF helpers on both strands
@pytest.fixture
def toy_genome(tmp_path):
    # + strand gene: ATG AAA | intron GT..AG | TTT TAA ; placed at 11..
    exon1, intron, exon2 = "ATGAAA", "GTAAGTTTTTTCAG", "TTTTAA"
    plus = "C" * 10 + exon1 + intron + exon2 + "C" * 10
    minus = G.revcomp(plus)
    fa = tmp_path / "g.fa"
    seqs = {"cplus": plus, "cminus": minus}
    lines, fai, off = [], [], 0
    for n, s in seqs.items():
        h = f">{n}\n"
        off += len(h)
        fai.append(f"{n}\t{len(s)}\t{off}\t{len(s)}\t{len(s) + 1}\n")
        lines.append(h + s + "\n")
        off += len(s) + 1
    fa.write_text("".join(lines))
    (tmp_path / "g.fa.fai").write_text("".join(fai))
    return G.Genome(fa), len(plus), len(exon1), len(intron)


def test_orf_plus_and_minus(toy_genome):
    gen, L, l1, li = toy_genome
    ex_plus = [(11, 10 + l1), (11 + l1 + li, 10 + l1 + li + 6)]
    o = G.orf_check(gen, "cplus", "+", ex_plus)
    assert o["protein"] == "MKF" and o["has_start_met"] and o["stop_in_cds"] and o["internal_stops"] == 0
    assert G.intron_dinuc(gen, "cplus", "+", 11 + l1, 10 + l1 + li) == "GT-AG"
    ex_minus = [(L - b + 1, L - a + 1) for a, b in ex_plus]
    o = G.orf_check(gen, "cminus", "-", ex_minus)
    assert o["protein"] == "MKF" and o["has_stop"]
    s, e = L - (10 + l1 + li) + 1, L - (11 + l1) + 1
    assert G.intron_dinuc(gen, "cminus", "-", s, e) == "GT-AG"
    # stop codon just outside the CDS is detected
    o = G.orf_check(gen, "cplus", "+", [(11, 10 + l1), (11 + l1 + li, 10 + l1 + li + 3)])
    assert o["stop_after_cds"] and not o["stop_in_cds"]
    prot, stop, cds = G.orf_in_transcript(gen, "cminus", "-", sorted(ex_minus), ex_minus[0][1])
    assert prot == "MKF" and stop is not None


def test_translate_revcomp():
    assert G.translate("ATGTGGTAA") == "MW*"
    assert G.revcomp("AACGTT") == "AACGTT" and G.revcomp("ATGC") == "GCAT"


# ------------------------------------------------------------------ output tables
needs_out = pytest.mark.skipif(not (OUT / "family_member_table.tsv").exists(), reason="run run_all.sh first")


@needs_out
def test_member_table_one_row_per_gene():
    T = pd.read_csv(OUT / "family_member_table.tsv", sep="\t")
    U = pd.read_csv(G.AF / "family_union_genes.tsv", sep="\t")
    U = U[U.tag == "tsol_wbps"]
    g = T[T.row_type == "gene"]
    assert sorted(g.gene_id) == sorted(U.gene_id) and g.gene_id.is_unique
    a, b = g.set_index("gene_id").family_class.sort_index(), U.set_index("gene_id").family_class.sort_index()
    assert (a == b).all()
    loc = T[T.row_type == "locus_without_gene_model"]
    assert loc.module10_loci.is_unique
    assert set(T.family_class) <= {"OAF_member", "OAF_oncA_mixed", "oncA_like", "family_associated_noFnIII"}


@needs_out
def test_no_forbidden_columns_and_dictionary_complete():
    T = pd.read_csv(OUT / "family_member_table.tsv", sep="\t")
    for c in T.columns:
        assert not any(w in c.lower() for w in ("tier", "score", "rank", "egg_detected")), c
    D = pd.read_csv(OUT / "family_member_table.data_dictionary.tsv", sep="\t")
    assert list(D.column) == list(T.columns)
    assert D.definition.notna().all() and D.source.notna().all()


@needs_out
def test_forbidden_words_absent_from_values():
    # the wording-rules table and the list of label occurrences in other teams' files quote the forbidden words by design
    exempt = {"nomenclature_wording_rules.tsv", "nomenclature_label_occurrences.tsv"}
    for p in sorted(OUT.rglob("*.tsv")):
        if p.name in exempt or "work" in p.relative_to(OUT).parts:
            continue
        txt = pd.read_csv(p, sep="\t", dtype=str).fillna("").to_csv(sep="\t", index=False, header=False).lower()
        assert "surface" not in txt, p.name
        assert "no host homologue" not in txt, p.name


@needs_out
def test_selected_models_translate_to_stored_proteins():
    C = pd.read_csv(OUT / "checks/check_translation_selected_models.tsv", sep="\t")
    x = C[~C.model_selected.str.startswith(("locus_model:", "revised:"))]
    assert (x.identical.astype(str) == "True").all()


@needs_out
def test_restored_genes_not_curated():
    S = pd.read_csv(OUT / "model_selection.tsv", sep="\t").set_index("unit_id")
    for g in ("TsM_000120000", "TsM_000334200"):
        assert not S.loc[g, "model_selected"].startswith("curated:")
    assert S.loc["TsM_000390400", "model_selected"] == "curated:tsol_wbps:L050"


@needs_out
def test_lead_review_fixbacks_on_outputs():
    S = pd.read_csv(OUT / "model_selection.tsv", sep="\t").set_index("unit_id")
    assert S.loc["TsM_000085200", "model_selected"] == "WBPS:TsM_000085200"
    assert S.loc["TsM_000085200", "model_support_strength"] == "marginal_only"
    assert S.loc["TsM_000085200", "needs_manual_review"] == "yes"
    for u in ("TsM_000195700", "TsM_000501100", "TsM_000833000", "TsM_001169900", "tsol_wbps:L106"):
        assert S.loc[u, "model_selected_source"] == "read_corrected_automatic" and S.loc[u, "needs_manual_review"] == "yes", u
    for u in ("TsM_000120000", "TsM_000334200"):
        assert S.loc[u, "model_selected_source"] == "hybrid_automatic" and S.loc[u, "needs_manual_review"] == "yes", u
    assert not (S.model_selected_source == "revised").any()
    assert set(S.model_support_strength) <= set(G.SUPPORT_STRENGTHS)
    # Tso31: published cDNAs only, no RNA-seq spliced read
    assert "RNAseq" not in S.loc["TsM_000203200", "model_evidence_sources"]
    assert "published_cDNA" in S.loc["TsM_000203200", "model_evidence_sources"]
    # no selected model that replaced the round-0 model rests on marginal-only support
    rep = S[(S.model_changed_vs_round0 == "yes")]
    assert not (rep.model_support_strength == "marginal_only").any()
    A = pd.read_csv(OUT / "alternative_models_not_selected.tsv", sep="\t")
    x = A[(A.unit_id == "TsM_000085200") & (A.alternative_model == "locus_model:tsol_wbps:L028")]
    assert len(x) == 1 and x.reason_not_selected.iloc[0].startswith("marginal_only")
    R = pd.read_csv(OUT / "models_for_manual_review.tsv", sep="\t")
    assert set(R.unit_id) == set(S.index[S.needs_manual_review == "yes"])
    T = pd.read_csv(OUT / "family_member_table.tsv", sep="\t")
    for c in ("model_evidence_sources", "model_support_strength", "needs_manual_review"):
        assert c in T.columns and T[c].notna().all()
