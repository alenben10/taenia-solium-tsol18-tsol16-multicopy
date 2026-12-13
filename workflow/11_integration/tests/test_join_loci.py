"""Module-11 tests of workflow/11_integration/join_loci.py on the FIXED round-2 locus rule (round 2, 2026-12-13).

The full contract of the applied patch (required / forbidden columns, rule id, RULE.json, presence-matrix checks) is
tests/v2/test_next_join_contract.py (it loads this same file). This file tests what module 11 adds or relies on:
  * the interim switch: a missing assembly is an error unless --allow-pending, and then every master cell and every
    summary cell of that assembly reads `pending_phase_B` (never empty, never 0);
  * the oncA-like naming: locus family `oncA_like_fn3` is written as `oncA-like FnIII group` and agrees with a gene
    that carries an oncA-like unit;
  * the placeholder columns of 04_build_master.py are exactly the columns join_loci.py writes (no round-1 names);
  * real numbers: a join on the real fixed-rule tables reproduces results/loci_next/assembly_summary.tsv, and the
    joined summary of the current output root (if it is already of the round-2 schema) does too;
  * the placement helpers (SAM parsing, segment parser) are unchanged.
Run:  python -B -m pytest -q -p no:cacheprovider workflow/11_integration/tests/test_join_loci.py
"""
from __future__ import annotations

import importlib.util
import json
import sys
from pathlib import Path

import pandas as pd
import pytest

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[2]
sys.path.insert(0, str(HERE.parent))
import join_loci as J  # noqa: E402
from intlib import OUT  # noqa: E402

RULE_ID = "bits63_43_supportv1_domainfamily_r2"
SUMMARY_OLD_NAMES = ("n_loci_adhesome_set", "n_loci_adhesome_set_novel", "n_loci_family_domain_confirmed",
                     "master_adhesome_genes_with_adhesome_set_locus", "master_adhesome_genes_domain_family_agrees")


# ----------------------------------------------------------------------------- fixtures
def _final(rows):
    base = dict(best_chain_bits=100.0, best_chain_evalue=1e-30, best_chain_evalue_std=1e-30, best_chain_tcov=0.8,
                best_tcov=0.8, n_nonself_targets=5, annotation_status="annotated", gene_ids="gene:G1",
                pfam_architecture="I-set", high_confidence=True,
                hc_rule="v1;E(best_chain_evalue_std)<=1e-20;best_tcov>=0.3", hc_fail_reasons="",
                locus_rule_id=RULE_ID, family_locus="igsf", family_locus_basis="pfam_domain", families_on_locus="igsf",
                fn3_unit_class="none", domain_confirmed=True, domain_confirmed_set=True, high_confidence_v0=True,
                high_confidence_v2=True, domain_confirmed_set_v0=True, domain_confirmed_set_v2=True, te_domain=False,
                te_class="none", copy_number_80=1, orf_intact_over_domain=True, novel_locus_filter="pass",
                te_filter_reasons="", **{c: False for c in J.FLAG_COLS})
    L = pd.DataFrame([{**base, **r} for r in rows])
    L["segments"] = [f"{s}-{e}" for s, e in zip(L.start, L.end)]
    return L


def _write(root, ds, L):
    d = root / ds
    d.mkdir(parents=True, exist_ok=True)
    L.to_csv(d / f"{ds}.loci_final.tsv", sep="\t", index=False)
    (d / "RULE.json").write_text(json.dumps(dict(locus_rule_id=RULE_ID, code_matches_fixed_rule=True)))


def _master(rows):
    base = dict(row_type="adhesome_gene", gene_id="", locus_id_module10="", families="fn3", oaf_unit_bearing=0,
                oncA_like_unit_bearing=0)
    return pd.DataFrame([{**base, **r} for r in rows])


def _two(root):
    _write(root, "tsol_wbps", _final([dict(locus_id="L1", contig="c1", start=100, end=400, strand="+",
                                          family_locus="oncA_like_fn3", family_locus_basis="oncA_like_unit_rule",
                                          fn3_unit_class="oncA_like"),
                                     dict(locus_id="L2", contig="c2", start=100, end=400, strand="+",
                                          family_locus="fn3", families_on_locus="fn3")]))
    _write(root, "tsol_mex", _final([dict(locus_id="M1", contig="m1", start=1, end=500, strand="-")]))
    return {"tsol_wbps": {0: [("c1", 120, 390, "+")], 1: [("c1", 120, 390, "+")], 2: [("c2", 120, 390, "+")]},
            "tsol_mex": {0: [("m1", 10, 400, "-")]}}


# ----------------------------------------------------------------------------- interim switch
def test_missing_assembly_is_an_error_without_the_switch(tmp_path):
    pl = _two(tmp_path)
    with pytest.raises(J.LocusContractError, match="tsol_hua.*--allow-pending"):
        J.join(_master([dict(gene_id="g")]), pl, tmp_path, None, False, tmp_path, {})


def test_pending_phase_b_everywhere_with_the_switch(tmp_path):
    pl = _two(tmp_path)
    M, S, _ = J.join(_master([dict(gene_id="g")]), pl, tmp_path, None, True, tmp_path, {})
    assert J.PENDING == "pending_phase_B"
    for ds in ("tsol_hua", "tsol_pun"):
        for f in J.LOCUS_FIELDS:
            assert (M[f"{f}__{ds}"] == J.PENDING).all(), f
        assert (M[f"locus_presence__{ds}"] == J.PENDING).all()
        row = S.set_index("dataset").loc[ds]
        assert row.status == J.PENDING
        assert row.notna().all() and (row.astype(str) != "").all()     # no empty cell that could read as zero
        for c in ("n_loci", "n_loci_domain_confirmed_set", "master_adhesome_genes_with_locus"):
            assert row[c] == J.PENDING
    assert M.locus_data_status.iloc[0].endswith(f"tsol_hua,tsol_pun {J.PENDING}")
    assert not [c for c in S.columns if c in SUMMARY_OLD_NAMES or "adhesome_set" in c]


def test_run_all_switch_is_off_by_default():
    sh = (HERE.parent / "run_all.sh").read_text()
    assert 'LOCI_ARG=""' in sh and '--loci-allow-pending) LOCI_ARG="--allow-pending"' in sh
    assert "join_loci.py ${MAP_ARG:+$MAP_ARG} ${LOCI_ARG:+$LOCI_ARG}" in sh


# ----------------------------------------------------------------------------- oncA-like naming
def test_onca_like_named_and_agrees_with_onca_gene(tmp_path):
    pl = _two(tmp_path)
    M = _master([dict(gene_id="gA", oncA_like_unit_bearing=1), dict(gene_id="gB", oncA_like_unit_bearing=0),
                 dict(gene_id="gC", families="fn3")])
    M2, S, loci = J.join(M, pl, tmp_path, None, True, tmp_path, {})
    assert M2.loc[0, "locus_family__tsol_wbps"] == "oncA-like FnIII group"
    assert M2.loc[0, "locus_family_basis__tsol_wbps"] == "oncA_like_unit_rule"
    assert "oncA_like_fn3" not in M2.astype(str).to_csv(sep="\t")
    assert M2.loc[2, "locus_family__tsol_wbps"] == "fn3"
    # agreement: gA (oncA-like unit) and gC (fn3 gene, fn3 locus) agree, gB does not
    assert S.set_index("dataset").loc["tsol_wbps", "master_adhesome_genes_locus_family_agrees"] == 2
    assert J.family_agrees("oncA-like FnIII group", dict(oncA_like_unit_bearing="1", families=""))
    assert not J.family_agrees("oncA-like FnIII group", dict(oncA_like_unit_bearing="0", families="fn3"))
    assert set(loci["tsol_wbps"].family_locus) == {"oncA_like_fn3", "fn3"}      # raw value kept per locus


# ----------------------------------------------------------------------------- master placeholders
def test_master_placeholders_equal_join_columns():
    spec = importlib.util.spec_from_file_location("build_master_04", HERE.parent / "04_build_master.py")
    m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    want = [f"{f}__{ds}" for ds in J.DATASETS for f in J.LOCUS_FIELDS] + \
           [f"locus_presence__{ds}" for ds in J.DATASETS[1:]] + ["locus_data_status"]
    assert m.LOCUS_COLS == want
    assert not [c for c in m.LOCUS_COLS if c.startswith(J.OBSOLETE_PREFIXES)]


# ----------------------------------------------------------------------------- real fixed-rule tables (read-only)
def _real_root():
    root = REPO / "results/loci_next"
    if not (root / "tsol_wbps/tsol_wbps.loci_final.tsv").exists() or not (REPO / "data/loci_next/tsol_wbps/RULE.json").exists():
        pytest.skip("real fixed-rule WBPS table absent")
    return root


def test_real_join_reproduces_assembly_summary():
    root = _real_root()
    A = pd.read_csv(root / "assembly_summary.tsv", sep="\t").set_index("dataset")
    M, S, loci = J.join(_master([dict(gene_id="g")]), {}, root, None, True)
    s = S.set_index("dataset")
    for ds in A.index:     # compared as text: phase B adds rows whose novel-locus cells are text (no annotation)
        assert s.loc[ds, "status"] == "available"
        for a_, b_ in (("n_loci", "loci"), ("n_loci_clean", "loci_clean"), ("n_loci_high_confidence", "loci_hc_v1"),
                       ("n_loci_domain_confirmed", "domain_confirmed_loci"), ("n_loci_domain_confirmed_set", "domain_confirmed_set"),
                       ("n_loci_domain_confirmed_set_novel", "novel_loci_domain_confirmed_set")):
            assert str(s.loc[ds, a_]) == str(A.loc[ds, b_]), (ds, a_)
    for ds in set(J.DATASETS) - set(A.index):
        assert s.loc[ds, "status"] == J.PENDING


def test_current_join_summary_if_round2_schema():
    """the summary of the current output root (results/integrated or ADHESOME_INTEGRATED_OUT) equals the fixed-rule
    tables; skipped while the in-place results/integrated still holds the round-1 summary (regenerated by the lead)"""
    p = OUT / "loci_join_summary.tsv"
    if not p.exists():
        pytest.skip(f"{p} absent")
    S = pd.read_csv(p, sep="\t", dtype=str).set_index("dataset")
    if "n_loci_domain_confirmed_set" not in S.columns:
        pytest.skip(f"{p} is still the round-1 summary (not yet regenerated with the round-2 join)")
    assert not [c for c in S.columns if c in SUMMARY_OLD_NAMES or "adhesome_set" in c]
    A = pd.read_csv(REPO / "results/loci_next/assembly_summary.tsv", sep="\t", dtype=str).set_index("dataset")
    for ds in S.index:
        if ds in A.index and S.loc[ds, "status"] == J.PENDING:
            # interim run (final integration 2026-12-13): a phase-B table that exists but is held pending (--pending)
            assert "held pending by --pending" in str(S.loc[ds, "note"]) and ds not in J.LOCI_ALWAYS
        elif ds in A.index:
            assert S.loc[ds, "status"] == "available"
            assert S.loc[ds, "n_loci"] == A.loc[ds, "loci"]
            assert S.loc[ds, "n_loci_domain_confirmed_set"] == A.loc[ds, "domain_confirmed_set"]
        else:
            assert (S.loc[ds].drop(["locus_file", "note"], errors="ignore") == J.PENDING).any()
            assert S.loc[ds, "status"] == J.PENDING
    T = pd.read_csv(OUT / "wbps_domain_confirmed_set_loci.tsv", sep="\t", dtype=str)
    assert len(T) == int(A.loc["tsol_wbps", "domain_confirmed_set"])
    assert not (OUT / "wbps_adhesome_set_loci.tsv").exists()


# ----------------------------------------------------------------------------- placement helpers (unchanged)
def test_sam_blocks_spliced(tmp_path):
    sam = tmp_path / "t.sam"
    sam.write_text("@HD\tVN:1.6\n@SQ\tSN:c1\tLN:10000\n"
                   "TsM_000000300\t0\tc1\t101\t60\t10S50M200N40M2I8M\t*\t0\t0\t*\t*\tNM:i:3\n"
                   "TsM_000000400\t2064\tc1\t5000\t60\t30M\t*\t0\t0\t*\t*\tNM:i:0\n"
                   "tsol_wbps:L005\t16\tc1\t900\t60\t20M\t*\t0\t0\t*\t*\tNM:i:0\n")
    r = J.sam_blocks(sam)
    assert set(r) == {"TsM_000000300", "tsol_wbps:L005"}           # supplementary alignment ignored
    assert r["TsM_000000300"][0] == [("c1", 101, 150, "+"), ("c1", 351, 398, "+")]
    assert r["tsol_wbps:L005"][0] == [("c1", 900, 919, "-")]
    assert r["TsM_000000300"][2] == round(100 / 110, 3)


def test_segments_parser_matches_04_loci_next():
    sys.path.insert(0, str(REPO / "workflow/04_loci_next"))
    try:
        import loci_lib
    finally:
        sys.path.remove(str(REPO / "workflow/04_loci_next"))
    s = "10-20,30-45"
    assert J.parse_segments(s) == [tuple(x) for x in loci_lib.parse_segments(s)]


def test_production_root_refused():
    with pytest.raises(J.LocusContractError, match="production"):
        J.locus_file(REPO / "data/loci", "tsol_wbps")
