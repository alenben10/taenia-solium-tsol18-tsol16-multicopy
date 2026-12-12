"""workflow/04_loci_next: independent-support counting (support clusters), cluster-level family vote and the
three high_confidence rules of the _next validate_loci (R3-11, review M6; R3-10)."""
from __future__ import annotations

import importlib.util
import sys
from argparse import Namespace
from pathlib import Path

import pandas as pd

from test_loci import gene

REPO = Path(__file__).resolve().parents[2]
NEXT = REPO / "workflow" / "04_loci_next"


def load_next(name):
    spec = importlib.util.spec_from_file_location(f"next_{name}", NEXT / f"{name}.py")
    mod = importlib.util.module_from_spec(spec)
    sys.modules[spec.name] = mod
    spec.loader.exec_module(mod)
    return mod


NL = load_next("loci_lib")
NV = load_next("validate_loci")
EX = [(0, 300, 1, 100), (900, 300, 101, 200)]


def run_v2(rows, meta, support):
    p = NL.Params()
    h = NL.normalise_hsps(pd.DataFrame(rows), p, "main")
    ch = NL.build_chains(h, p)
    loci, ch = NL.build_loci(ch, p)
    ann = NL.annotate_loci(loci, ch, meta, None, {}, p)
    ch["best_evalue_std"] = NL.standardise_evalues(ch, {"main": 268904741}, 268904741)
    return NL.annotate_loci_v2(ann, loci, ch, meta, support, p, pilot_contigs={"c1"})


def meta_df(rows):
    m = pd.DataFrame(rows, columns=["accession", "primary_family", "taxon_group"]).set_index("accession")
    m["organism"] = ""
    m["description"] = ""
    m["is_self_meta"] = False
    return m


def test_redundant_flatworm_orthologues_count_once_and_vote_once():
    # 4 cestode orthologues (one support cluster) labelled 'famA' outscore 2 independent non-flatworm proteins
    # labelled 'famB' (each its own cluster): per-target vote -> famA; one vote per cluster -> famB
    rows = []
    for k, t in enumerate(["P1", "P2", "P3", "P4"]):
        rows += gene(t, 1000, EX, 200, bits=150 - k)
    rows += gene("V1", 1000, EX, 200, bits=145) + gene("V2", 1000, EX, 200, bits=144)
    meta = meta_df([("P1", "famA", "Platyhelminthes-Cestoda"), ("P2", "famA", "Platyhelminthes-Cestoda"),
                    ("P3", "famA", "Platyhelminthes-other"), ("P4", "famA", "Platyhelminthes-other"),
                    ("V1", "famB", "Chordata-Mammalia"), ("V2", "famB", "Arthropoda")])
    support = pd.Series({"P1": "P:P1", "P2": "P:P1", "P3": "P:P1", "P4": "P:P1", "V1": "V1", "V2": "V2"})
    ann = run_v2(rows, meta, support)
    assert len(ann) == 1
    r = ann.iloc[0]
    assert r.n_nonself_targets == 6 and r.n_nonself_clusters == 3
    assert r.n_nonself_platy_targets == 4 and r.n_nonself_nonplaty_targets == 2
    assert r.n_nonself_taxon_groups == 4 and r.n_nonself_taxon_groups_platy_merged == 3
    assert r.family == "famA" and r.family_cluster == "famB"
    assert r.best_nonplaty_target == "V1" and r.best_nonplaty_taxon_group == "Chordata-Mammalia"
    assert r.region == "pilot" and r.best_chain_evalue_db == "main"
    # without a support-cluster table: cluster columns undefined, cluster vote = target vote
    ann0 = run_v2(rows, meta, None)
    assert pd.isna(ann0.iloc[0].n_nonself_clusters) and ann0.iloc[0].family_cluster == "famA"


def hc_frame():
    base = dict(low_complexity=False, mito_contig=False, self_only=False, repeat_like=False,
                best_chain_tcov=0.6, best_tcov=0.6, best_chain_evalue=1e-40, best_chain_evalue_std=1e-40)
    rows = [
        # novel, 4 flatworm orthologues in one cluster: v0 yes, v1 no, v2 no
        dict(locus_id="L1", annotation_status="novel", n_nonself_targets=4, n_nonself_clusters=1,
             n_nonself_taxon_groups_platy_merged=1, n_nonself_nonplaty_targets=0),
        # novel, 3 independent clusters, all flatworm: v0 yes, v1 yes, v2 no
        dict(locus_id="L2", annotation_status="novel", n_nonself_targets=3, n_nonself_clusters=3,
             n_nonself_taxon_groups_platy_merged=1, n_nonself_nonplaty_targets=0),
        # novel, 1 non-flatworm target: v0 no, v1 no, v2 yes
        dict(locus_id="L3", annotation_status="novel", n_nonself_targets=1, n_nonself_clusters=1,
             n_nonself_taxon_groups_platy_merged=1, n_nonself_nonplaty_targets=1),
        # annotated locus: support rule does not apply
        dict(locus_id="L4", annotation_status="annotated", n_nonself_targets=1, n_nonself_clusters=1,
             n_nonself_taxon_groups_platy_merged=1, n_nonself_nonplaty_targets=0),
        # self-set E-value standardised: 1e-22 per-ORF vs self = 1.1e-19 vs c50 -> fails E <= 1e-20
        dict(locus_id="L5", annotation_status="annotated", n_nonself_targets=5, n_nonself_clusters=5,
             n_nonself_taxon_groups_platy_merged=2, n_nonself_nonplaty_targets=3, best_chain_evalue=1e-22,
             best_chain_evalue_std=1.13e-19),
        # flagged locus
        dict(locus_id="L6", annotation_status="annotated", n_nonself_targets=5, n_nonself_clusters=5,
             n_nonself_taxon_groups_platy_merged=2, n_nonself_nonplaty_targets=3, repeat_like=True),
    ]
    return pd.DataFrame([{**base, **r} for r in rows])


def hc_args(**kw):
    d = dict(hc_evalue=1e-20, hc_evalue_column="auto", hc_tcov=0.30, hc_min_targets=3, hc_min_clusters=3,
             hc_min_taxon_groups=2, hc_min_nonplaty=1, hc_support_rule="v1")
    d.update(kw)
    return Namespace(**d)


def test_three_high_confidence_rules():
    L = hc_frame()
    ecol = NV.hc_versions(L, hc_args())
    assert ecol == "best_chain_evalue_std"
    hc = L.set_index("locus_id")[["high_confidence_v0", "high_confidence_v1", "high_confidence_v2"]]
    assert hc.loc["L1"].tolist() == [True, False, False]
    assert hc.loc["L2"].tolist() == [True, True, False]
    assert hc.loc["L3"].tolist() == [False, False, True]
    assert hc.loc["L4"].tolist() == [True, True, True]
    assert hc.loc["L5"].tolist() == [False, False, False]          # standardised E fails
    assert hc.loc["L6"].tolist() == [False, False, False]
    assert (L.high_confidence == L.high_confidence_v1).all()       # default rule v1
    assert "novel_with_<3_nonself_support_clusters" in L.set_index("locus_id").hc_fail_reasons["L1"]
    # the raw per-ORF E-value column restores the original E criterion for L5
    L2 = hc_frame()
    NV.hc_versions(L2, hc_args(hc_evalue_column="best_chain_evalue", hc_support_rule="v0"))
    assert bool(L2.set_index("locus_id").high_confidence["L5"]) and (L2.high_confidence == L2.high_confidence_v0).all()


# ---- rebased (production 12 Dec 02:18) definition ----
def rebased_frame():
    base = dict(low_complexity=False, mito_contig=False, self_only=False, repeat_like=False, best_chain_tcov=0.6,
                best_tcov=0.6, best_chain_evalue=1e-40, best_chain_evalue_std=1e-40, n_nonself_targets=5,
                n_nonself_clusters=5, n_nonself_taxon_groups_platy_merged=2, n_nonself_nonplaty_targets=3,
                antisense_genes=None, pfam_architecture="", family_domain_status="not_confirmed")
    rows = [
        # LC annotated collagen whose family is domain-confirmed: excused -> hc and in the adhesome set
        dict(locus_id="C1", annotation_status="annotated", low_complexity=True, pfam_architecture="Collagen;Collagen",
             family_domain_status="confirmed"),
        # LC annotated, family not confirmed: still blocked
        dict(locus_id="C2", annotation_status="annotated", low_complexity=True),
        # novel with a TE Pfam domain: blocked; the same on an annotated locus: not blocked
        dict(locus_id="T1", annotation_status="novel", pfam_architecture="RVT_1;rve", family_domain_status="no_pfam_signature"),
        dict(locus_id="T2", annotation_status="annotated", pfam_architecture="RVT_1", family_domain_status="no_pfam_signature"),
        # novel antisense to a gene model: blocked; annotated antisense: not blocked
        dict(locus_id="A1", annotation_status="novel", antisense_genes="gene:TsM_1"),
        dict(locus_id="A2", annotation_status="annotated", antisense_genes="gene:TsM_1"),
        # coverage: production uses best_tcov (all targets), not the best chain's coverage
        dict(locus_id="V1", annotation_status="annotated", best_chain_tcov=0.1, best_tcov=0.5),
        dict(locus_id="V2", annotation_status="annotated", best_chain_tcov=0.5, best_tcov=0.2),
        # novel, everything fine, no Pfam signature family -> hc and adhesome set under every rule
        dict(locus_id="N1", annotation_status="novel", family_domain_status="no_pfam_signature"),
        # novel, 4 flatworm targets in 1 cluster, no TE: the three support rules differ
        dict(locus_id="N2", annotation_status="novel", n_nonself_targets=4, n_nonself_clusters=1,
             n_nonself_taxon_groups_platy_merged=1, n_nonself_nonplaty_targets=0, family_domain_status="confirmed"),
    ]
    return pd.DataFrame([{**base, **r} for r in rows])


def test_rebased_definition_lc_te_antisense_tcov_adhesome():
    L = rebased_frame()
    NV.hc_versions(L, hc_args(hc_evalue_column="best_chain_evalue", hc_support_rule="v0"))
    X = L.set_index("locus_id")
    hc = X.high_confidence.to_dict()
    assert hc["C1"] and not hc["C2"]
    assert X.hc_fail_reasons["C2"] == "low_complexity"
    assert not hc["T1"] and hc["T2"] and X.te_domain["T1"] and X.te_domain["T2"]
    assert X.hc_fail_reasons["T1"] == "novel_te_domain"
    assert not hc["A1"] and hc["A2"] and X.hc_fail_reasons["A1"] == "novel_antisense_to_gene"
    assert hc["V1"] and not hc["V2"] and X.hc_fail_reasons["V2"] == "tcov<0.3"
    assert hc["N1"] and hc["N2"]
    ad = X.adhesome_set.to_dict()
    assert ad["C1"] and ad["N1"] and ad["N2"] and ad["T2"]      # confirmed or no_pfam_signature
    assert not ad["A2"] and not ad["V1"]                         # hc but family not confirmed
    assert not ad["T1"] and not ad["C2"]                         # not hc
    # three support rules on N2 + per-rule adhesome sets
    assert X.loc["N2", ["high_confidence_v0", "high_confidence_v1", "high_confidence_v2"]].tolist() == [True, False, False]
    assert X.loc["N2", ["adhesome_set_v0", "adhesome_set_v1", "adhesome_set_v2"]].tolist() == [True, False, False]
    # reason order as production: flags, LC, E, tcov, then novel: support, TE, antisense
    M = rebased_frame().iloc[[2]].copy()
    M["repeat_like"] = True
    M["low_complexity"] = True
    M["best_tcov"] = 0.1
    M["n_nonself_targets"] = 1
    M["antisense_genes"] = "gene:x"
    NV.hc_versions(M, hc_args(hc_evalue_column="best_chain_evalue", hc_support_rule="v0"))
    assert M.hc_fail_reasons.iloc[0] == ("repeat_like;low_complexity;tcov<0.3;novel_with_<3_nonself_targets;"
                                         "novel_te_domain;novel_antisense_to_gene")


def test_rebased_te_description_regex_bounded():
    assert NV.TE_RX_PRODUCTION.search("hidden Markov protein") and not NV.TE_RX.search("hidden Markov protein")
    assert NV.TE_RX.search("Gag polyprotein") or NV.TE_RX.search("gag protein")
    assert NV.TE_RX.search("Transposable element Tc1 transposase")
