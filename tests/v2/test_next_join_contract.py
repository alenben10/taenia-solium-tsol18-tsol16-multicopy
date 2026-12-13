"""Contract tests for the round-2 join_loci.py patch (fixed-rule loci; results/loci_next/join_loci_r2.README.md).

The patch was APPLIED on 2026-12-13 by the final integration (A1): PATCHED now points at the applied file
workflow/11_integration/join_loci.py (loaded by path; workflow/11_integration on sys.path for intlib; bytecode off).
After the patch the integration added the interim marker PENDING = `pending_phase_B` (was `pending`) and the oncA-like
naming (`oncA_like_fn3` -> `oncA-like FnIII group` in the master); the delivered patched copy
data/loci_next/join_loci_patch/join_loci.py is kept as the record of the delivered version. Nothing here writes outside pytest's tmp_path: intlib's output root is redirected with
ADHESOME_INTEGRATED_OUT before the first import, join() is called directly (it writes no file) and the real
results/loci_next tables are only read. Skips cleanly when the copy, intlib or the real tables are absent.
"""
from __future__ import annotations

import importlib.util
import json
import os
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

import pandas as pd
import pytest

sys.dont_write_bytecode = True
REPO = Path(__file__).resolve().parents[2]
PATCHED = REPO / "workflow/11_integration/join_loci.py"              # the applied file (was the patched copy)
DELIVERED = REPO / "data/loci_next/join_loci_patch/join_loci.py"     # the copy delivered with the patch (record)
ROUND1_SHA256 = "853e15b1e24c1faa8612667b8d08237ea65aa8cc86129e56d77294d735fb21f4"   # base of the patch
PATCH = REPO / "results/loci_next/join_loci_r2.patch"
BASE = REPO / "workflow/11_integration/join_loci.py"
INTDIR = REPO / "workflow/11_integration"
RULE_ID = "bits63_43_supportv1_domainfamily_r2"
SENTINEL = "lectin_ctype"            # old vote label planted in library_vote_* columns; must never reach an output


@pytest.fixture(scope="module")
def J():
    if not PATCHED.exists() or not (INTDIR / "intlib.py").exists():
        pytest.skip("patched copy or workflow/11_integration/intlib.py absent")
    # a PRIVATE intlib/outroot whose output root is a temp dir (intlib mkdirs OUT / WORK on import); the session's
    # own intlib/outroot modules and the environment are restored afterwards
    env, saved = os.environ.get("ADHESOME_INTEGRATED_OUT"), {k: sys.modules.pop(k, None) for k in ("intlib", "outroot")}
    os.environ["ADHESOME_INTEGRATED_OUT"] = tempfile.mkdtemp(prefix="join_contract_out_")
    sys.path.insert(0, str(INTDIR))
    try:
        spec = importlib.util.spec_from_file_location("join_loci_r2_patched", PATCHED)
        m = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(m)
    finally:
        sys.path.remove(str(INTDIR))
        if env is None:
            os.environ.pop("ADHESOME_INTEGRATED_OUT", None)
        else:
            os.environ["ADHESOME_INTEGRATED_OUT"] = env
        for k, v in saved.items():
            sys.modules.pop(k, None)
            if v is not None:
                sys.modules[k] = v
    assert not str(m.OUT).startswith(str(REPO))
    return m


# ----------------------------------------------------------------------------- fixtures
def _final(rows, J):
    """minimal fixed-rule loci_final table with every column the patched script requires"""
    base = dict(best_chain_bits=100.0, best_chain_evalue=1e-30, best_chain_evalue_std=1e-30, best_chain_tcov=0.8,
                best_tcov=0.8, n_nonself_targets=5, annotation_status="annotated", gene_ids="gene:G1",
                pfam_architecture="I-set", high_confidence=True,
                hc_rule="v1;E(best_chain_evalue_std)<=1e-20;best_tcov>=0.3", hc_fail_reasons="",
                locus_rule_id=RULE_ID, family_locus="igsf", family_locus_basis="pfam_domain", families_on_locus="igsf",
                fn3_unit_class="none", domain_confirmed=True, domain_confirmed_set=True, high_confidence_v0=True,
                high_confidence_v2=True, domain_confirmed_set_v0=True, domain_confirmed_set_v2=True, te_domain=False,
                te_class="none", copy_number_80=1, orf_intact_over_domain=True, novel_locus_filter="pass",
                te_filter_reasons="", library_vote_family=SENTINEL, library_vote_frac=0.9,
                library_best_target_family=SENTINEL, library_vote_distribution_topk=f"{SENTINEL}:0.9",
                **{c: False for c in J.FLAG_COLS})
    L = pd.DataFrame([{**base, **r} for r in rows])
    if "segments" not in L.columns:
        L["segments"] = [f"{s}-{e}" for s, e in zip(L.start, L.end)]
    return L


def _write(root, ds, L, rule=True, code_ok=True, rule_id=RULE_ID):
    d = root / ds
    d.mkdir(parents=True, exist_ok=True)
    L.to_csv(d / f"{ds}.loci_final.tsv", sep="\t", index=False)
    if rule:
        (d / "RULE.json").write_text(json.dumps(dict(locus_rule_id=rule_id, code_matches_fixed_rule=code_ok,
                                                     code_mismatches=[] if code_ok else ["x.py"])))
    return d / f"{ds}.loci_final.tsv"


def _master(rows, J):
    """master with the placeholder columns of the CURRENT 04_build_master.py (old names included)"""
    base = dict(row_type="adhesome_gene", gene_id="", locus_id_module10="", families="igsf", oaf_unit_bearing=0)
    M = pd.DataFrame([{**base, **r} for r in rows])
    for ds in J.DATASETS:
        for c in ("ids", "best", "domain_family", "family_domain_status", "annotation_status", "n_nonself_targets",
                  "best_tcov", "best_evalue", "high_confidence", "in_adhesome_set", "flags", "overlap"):
            M[f"locus_{c}__{ds}"] = "pending"
    for ds in J.DATASETS[1:]:
        M[f"locus_presence_seqplacement__{ds}"] = "pending"
    M["locus_data_status"] = "pending"
    return M


def _two(tmp_path, J, wbps_rows=None, mex_rows=None):
    wb = wbps_rows or [dict(locus_id="L1", contig="c1", start=100, end=400, strand="+", best_chain_bits=90),
                       dict(locus_id="L2", contig="c1", start=150, end=380, strand="+", best_chain_bits=50,
                            family_locus="family_unconfirmed", family_locus_basis="none", families_on_locus="",
                            domain_confirmed=False, domain_confirmed_set=False)]
    mx = mex_rows or [dict(locus_id="L9", contig="m1", start=1, end=500, strand="-", annotation_status="novel")]
    _write(tmp_path, "tsol_wbps", _final(wb, J))
    _write(tmp_path, "tsol_mex", _final(mx, J))
    pl = {"tsol_wbps": {0: [("c1", 120, 390, "+")]}, "tsol_mex": {0: [("m1", 10, 400, "-")]}}
    return pl


# ----------------------------------------------------------------------------- the patch itself
def test_patch_applied_to_join_loci(tmp_path):
    """join_loci.py is no longer the round-1 base of the patch, and the delivered patch still turns that base into the
    delivered copy (the record the applied file was made from)"""
    import hashlib
    assert hashlib.sha256(BASE.read_bytes()).hexdigest() != ROUND1_SHA256, "join_loci.py is still the round-1 version"
    assert f'LOCUS_RULE_ID = "{RULE_ID}"' in BASE.read_text()
    exe = shutil.which("patch")
    base_copy = REPO / "data/loci_next/join_loci_patch/join_loci.base.py"
    if exe is None or not PATCH.exists() or not DELIVERED.exists() or not base_copy.exists():
        pytest.skip("patch binary, patch file, delivered copy or its base absent")
    assert hashlib.sha256(base_copy.read_bytes()).hexdigest() == ROUND1_SHA256
    d = tmp_path / "workflow/11_integration"
    d.mkdir(parents=True)
    shutil.copy2(base_copy, d / "join_loci.py")
    r = subprocess.run([exe, "-p1", "--forward", "--batch", "-i", str(PATCH)], cwd=tmp_path, capture_output=True,
                       text=True)
    assert r.returncode == 0, r.stdout + r.stderr
    assert (d / "join_loci.py").read_bytes() == DELIVERED.read_bytes()


# ----------------------------------------------------------------------------- table contract
@pytest.mark.parametrize("col", ["family_locus", "family_locus_basis", "domain_confirmed", "domain_confirmed_set",
                                 "high_confidence", "hc_rule", "locus_rule_id", "te_domain", "novel_locus_filter",
                                 "annotation_status", "segments", "start", "best_chain_bits", "mito_contig"])
def test_required_columns_enforced(tmp_path, J, col):
    p = _write(tmp_path, "tsol_wbps", _final([dict(locus_id="L1", contig="c1", start=1, end=500, strand="+")], J)
               .drop(columns=[col]))
    with pytest.raises(J.LocusContractError, match=col):
        J.load_loci(p)


@pytest.mark.parametrize("col", ["family", "adhesome_set", "adhesome_set_v1", "family_domain_status", "domain_family"])
def test_old_rule_columns_rejected(tmp_path, J, col):
    L = _final([dict(locus_id="L1", contig="c1", start=1, end=500, strand="+")], J)
    L[col] = "igsf"
    with pytest.raises(J.LocusContractError, match="old-rule"):
        J.load_loci(_write(tmp_path, "tsol_wbps", L))


def test_production_rule_table_rejected(tmp_path, J):
    prod = REPO / "data/loci/tsol_wbps/tsol_wbps.loci_final.tsv"
    if not prod.exists():
        pytest.skip("production-rule table absent")
    head = pd.read_csv(prod, sep="\t", nrows=3, low_memory=False)       # read-only; a 3-row copy in tmp
    with pytest.raises(J.LocusContractError, match="old-rule"):
        J.load_loci(_write(tmp_path, "tsol_wbps", head))
    with pytest.raises(J.LocusContractError, match="production"):
        J.locus_file(REPO / "data/loci", "tsol_wbps")                    # the production root is refused outright


@pytest.mark.parametrize("bad", [dict(locus_rule_id="evalue_production_r1"), dict(hc_rule="v0;E<=1e-20")])
def test_wrong_rule_rejected(tmp_path, J, bad):
    L = _final([dict(locus_id="L1", contig="c1", start=1, end=500, strand="+"),
                dict(locus_id="L2", contig="c2", start=1, end=500, strand="+", **bad)], J)
    with pytest.raises(J.LocusContractError, match="locus_rule_id|hc_rule"):
        J.load_loci(_write(tmp_path, "tsol_wbps", L))


def test_fixed_rule_json(tmp_path, J):
    assert J.LOCUS_RULE_ID == RULE_ID
    real = REPO / "workflow/04_loci_next/fixed_rule.json"
    if real.exists():
        assert json.loads(real.read_text())["locus_rule_id"] == J.LOCUS_RULE_ID
        assert J.fixed_rule(real)["locus_rule_id"] == RULE_ID
    other = tmp_path / "fixed_rule.json"
    other.write_text(json.dumps(dict(locus_rule_id="some_new_rule")))
    with pytest.raises(J.LocusContractError, match="some_new_rule"):
        J.fixed_rule(other)
    assert J.fixed_rule(tmp_path / "unreadable.json") == {}              # unreadable: constant only (warning)


@pytest.mark.parametrize("kind", ["missing", "code_mismatch", "other_rule"])
def test_rule_json_required(tmp_path, J, kind):
    _two(tmp_path, J)
    p = tmp_path / "tsol_mex/RULE.json"
    if kind == "missing":
        p.unlink()
    elif kind == "code_mismatch":
        p.write_text(json.dumps(dict(locus_rule_id=RULE_ID, code_matches_fixed_rule=False, code_mismatches=["a.py"])))
    else:
        p.write_text(json.dumps(dict(locus_rule_id="old", code_matches_fixed_rule=True)))
    with pytest.raises(J.LocusContractError, match="RULE.json"):
        J.join(_master([dict(gene_id="g")], J), {}, tmp_path, None, True, tmp_path, {})


# ----------------------------------------------------------------------------- pending / allow-pending
def test_missing_dataset_error_without_flag(tmp_path, J):
    pl = _two(tmp_path, J)
    with pytest.raises(J.LocusContractError, match="tsol_hua.*--allow-pending"):
        J.join(_master([dict(gene_id="g")], J), pl, tmp_path, None, False, tmp_path, {})


def test_missing_dataset_pending_with_flag(tmp_path, J):
    pl = _two(tmp_path, J)
    M2, S, loci = J.join(_master([dict(gene_id="g")], J), pl, tmp_path, None, True, tmp_path, {})
    s = S.set_index("dataset")
    assert s.status.to_dict() == {"tsol_wbps": "available", "tsol_mex": "available", "tsol_hua": J.PENDING,
                                  "tsol_pun": J.PENDING}
    for ds in ("tsol_hua", "tsol_pun"):
        assert all((M2[f"{f}__{ds}"] == J.PENDING).all() for f in J.LOCUS_FIELDS)
        assert (M2[f"locus_presence__{ds}"] == J.PENDING).all()
    assert M2.locus_data_status.iloc[0] == f"partial: tsol_wbps,tsol_mex available; tsol_hua,tsol_pun {J.PENDING}"
    assert set(loci) == {"tsol_wbps", "tsol_mex"}


def test_wbps_missing_is_always_an_error(tmp_path, J):
    _write(tmp_path, "tsol_mex", _final([dict(locus_id="L9", contig="m1", start=1, end=500, strand="-")], J))
    with pytest.raises(J.LocusContractError, match="tsol_wbps.*always required"):
        J.join(_master([dict(gene_id="g")], J), {}, tmp_path, None, True, tmp_path, {})


# ----------------------------------------------------------------------------- outputs
def test_join_new_columns_and_no_vote_label(tmp_path, J):
    pl = _two(tmp_path, J)
    M2, S, loci = J.join(_master([dict(gene_id="g1"), dict(gene_id="g2")], J), pl, tmp_path, None, True, tmp_path, {})
    w = M2.loc[0]
    assert w["locus_best__tsol_wbps"] == "L1" and w["locus_ids__tsol_wbps"] == "L1;L2"
    assert w["locus_family__tsol_wbps"] == "igsf" and w["locus_family_basis__tsol_wbps"] == "pfam_domain"
    assert w["locus_in_domain_confirmed_set__tsol_wbps"] == "yes" and w["locus_high_confidence__tsol_wbps"] is True
    assert M2.loc[1, "locus_overlap__tsol_wbps"] == "row_not_placed_on_assembly"
    assert M2.loc[0, "locus_annotation_status__tsol_mex"] == "novel"
    for pre in J.OBSOLETE_PREFIXES:                                      # round-1 names are gone
        assert not [c for c in M2.columns if c.startswith(pre)]
    s = S.set_index("dataset")
    assert s.loc["tsol_wbps", "n_loci_domain_confirmed_set"] == 1 and s.loc["tsol_wbps", "n_loci_domain_confirmed"] == 1
    assert s.loc["tsol_mex", "n_loci_domain_confirmed_set_novel"] == 1
    assert s.loc["tsol_wbps", "master_adhesome_genes_locus_family_agrees"] == 1
    assert s.loc["tsol_wbps", "locus_rule"].startswith(RULE_ID)
    # no per-family counts and no old set in the summary; the vote label nowhere
    assert not [c for c in S.columns if "adhesome_set" in c or "igsf" in c or c.startswith("n_loci_family")]
    for T in (M2, S):
        assert SENTINEL not in T.astype(str).to_csv(sep="\t")
    for L in loci.values():
        assert not [c for c in L.columns if c.startswith("library_")]


def test_unannotated_assembly_counts_not_applicable(tmp_path, J):
    pl = _two(tmp_path, J, mex_rows=[dict(locus_id="L9", contig="m1", start=1, end=500, strand="-",
                                          annotation_status=J.NA_ANN)])
    _, S, _ = J.join(_master([dict(gene_id="g")], J), pl, tmp_path, None, True, tmp_path, {})
    s = S.set_index("dataset")
    for c in ("n_loci_novel_high_confidence", "n_loci_domain_confirmed_set_novel",
              "n_loci_domain_confirmed_set_novel_te_pass"):
        assert s.loc["tsol_mex", c] == J.NA_ANN


def _matrix(others=("tsol_mex",), **over):
    P = pd.DataFrame([dict(locus_id="L1", contig="c1", start=100, end=400, strand="+"),
                      dict(locus_id="L2", contig="c1", start=150, end=380, strand="+")])
    P["high_confidence"] = True
    P["domain_confirmed_set"] = True
    P["family_locus"] = "igsf"
    P["locus_rule_id"] = RULE_ID
    P["crossasm_mode"] = "reciprocal_wga_r2"
    for b in others:
        P[f"state__{b}"] = ["absent", "present"]
        P[f"reason__{b}"] = ["clean_deletion", "placed_syntenic"]
        P[f"subtype__{b}"] = ["", "reciprocal"]
        P[f"reciprocal__{b}"] = [False, True]
        P[f"locus_id__{b}"] = ["", "L9"]
        P[f"wga__{b}"] = ["spanned", "aligned"]
    for k, v in over.items():
        P[k] = v
    return P


def test_presence_four_states(tmp_path, J):
    pl = _two(tmp_path, J)
    M = _master([dict(gene_id="g1"), dict(gene_id="g2")], J)
    M2, _, _ = J.join(M, pl, tmp_path, _matrix(), True, tmp_path, {})
    assert M2.loc[0, "locus_presence__tsol_mex"] == "absent [reciprocal_wga_r2]"
    assert M2.loc[1, "locus_presence__tsol_mex"] == "no_wbps_locus"
    assert (M2["locus_presence__tsol_hua"] == J.PENDING).all()
    with pytest.raises(J.LocusContractError, match="tsol_hua"):          # not in the matrix, no flag
        J.join(M, pl, tmp_path, _matrix(("tsol_mex", "tsol_pun")), False, tmp_path, {})
    for s in J.STATES:
        assert J.presence_label(s) == f"{s} [reciprocal_wga_r2]"
    for bad in ("True", "False", "yes", ""):
        assert J.presence_label(bad) == ""


@pytest.mark.parametrize("over,match", [(dict(crossasm_mode="sequence_placement"), "crossasm_mode"),
                                        (dict(locus_rule_id="old"), "locus_rule_id"),
                                        (dict(start=[101, 150]), "coordinates"),
                                        (dict(state__tsol_mex=["absent", "True"]), "unknown state")])
def test_presence_matrix_contract(tmp_path, J, over, match):
    pl = _two(tmp_path, J)
    with pytest.raises(J.LocusContractError, match=match):
        J.join(_master([dict(gene_id="g")], J), pl, tmp_path, _matrix(**over), True, tmp_path, {})


# ----------------------------------------------------------------------------- real fixed-rule tables (read-only)
def _real(ds):
    p = REPO / f"results/loci_next/{ds}/{ds}.loci_final.tsv"
    if not p.exists() or not (REPO / f"data/loci_next/{ds}/RULE.json").exists():
        pytest.skip(f"real fixed-rule table of {ds} absent")
    return p


@pytest.mark.parametrize("ds", ["tsol_wbps", "tsol_mex", "tsol_hua", "tsol_pun"])
def test_real_tables_satisfy_contract(J, ds):
    L = J.load_loci(_real(ds))
    J.check_rule_json(ds)
    A = pd.read_csv(REPO / "results/loci_next/assembly_summary.tsv", sep="\t").set_index("dataset")
    assert len(L) == A.loc[ds, "loci"]
    assert int(L.high_confidence.sum()) == A.loc[ds, "loci_hc_v1"]
    assert int(L.domain_confirmed_set.sum()) == A.loc[ds, "domain_confirmed_set"]
    assert (L.domain_confirmed_set == (L.high_confidence & L.domain_confirmed)).all()
    assert not [c for c in L.columns if c.startswith("library_")]


def test_real_wbps_join_tiny_master(J):
    p = _real("tsol_wbps")
    L = J.load_loci(p)
    b = L[L.domain_confirmed_set].sort_values("best_chain_bits", ascending=False).iloc[0]
    root = REPO / "results/loci_next"
    pm = root / "crossasm/tsol_wbps.locus_presence_matrix.tsv"
    P = pd.read_csv(pm, sep="\t", keep_default_na=False, na_values=[""], low_memory=False) if pm.exists() else None
    M2, S, _ = J.join(_master([dict(gene_id="g")], J),
                      {"tsol_wbps": {0: [(b.contig, int(b.start), int(b.end), b.strand)]}}, root, P, True)
    assert M2.loc[0, "locus_in_domain_confirmed_set__tsol_wbps"] == "yes"
    best = L.set_index("locus_id").loc[M2.loc[0, "locus_best__tsol_wbps"]]
    assert M2.loc[0, "locus_family__tsol_wbps"] == J.FAMILY_NAME.get(best.family_locus, best.family_locus)
    s = S.set_index("dataset")
    assert s.loc["tsol_wbps", "n_loci_domain_confirmed_set"] == int(L.domain_confirmed_set.sum())
    assert s.loc["tsol_wbps", "status"] == "available"
    v = M2.loc[0, "locus_presence__tsol_mex"]
    assert v == J.PENDING if P is None else (v.endswith(" [reciprocal_wga_r2]") and v.split(" [")[0] in J.STATES)
