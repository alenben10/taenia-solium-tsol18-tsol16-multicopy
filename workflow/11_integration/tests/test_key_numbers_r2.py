"""Round 2 (final integration): key_numbers.tsv is the single source of truth.

* the seven module key tables (six of round 2 + module 06's egg splice table of the final integration, S-006) are
  imported BY REFERENCE (same name, value, definition, source_file as the module table on
  disk; sha256 / row counts in key_numbers_imports.tsv), superseded / withdrawn module rows are not imported;
* no duplicated name, no empty value; integrated keys that a module key supersedes are gone;
* per-tag membership keys equal the frozen membership (loader); the freeze id / sha256 keys equal config/frozen;
* the duplicate-quantity audit has no disagreement among kept keys;
* old -> new against the committed round-1 table (db8a989) documents every removed / renamed key with a reason;
* retired key names are gone; S3-10 host-class keys are never quoted in the synthesis template.
"""
import hashlib
import re
import sys
from pathlib import Path

import pandas as pd
import pytest

HERE = Path(__file__).resolve().parent
D = HERE.parent
sys.path.insert(0, str(D))
import intlib as I  # noqa: E402

REPO = I.REPO
OUT = I.OUT
KN = OUT / "key_numbers.tsv"
needs_keys = pytest.mark.skipif(not (KN.exists() and (OUT / "key_numbers_imports.tsv").exists()),
                                reason="run 08_key_numbers.py (round-2 version) first")
TABLES = ["results/antigen_family/r2_key_numbers.tsv", "results/read_based/r2_key_numbers.tsv",
          "results/integrated/gene_models/r2_key_numbers.tsv", "results/conservation/r2_key_numbers.tsv",
          "results/loci_next/r2_key_numbers.tsv", "results/structure/r2_key_numbers.tsv",
          "results/expression/r2_egg_splice_key_numbers.tsv"]
COLS = {"results/expression/r2_egg_splice_key_numbers.tsv": {"key": "name", "source": "source_file"}}   # renamed on read


def _k():
    return pd.read_csv(KN, sep="\t", dtype=str, keep_default_na=False)


def _path(rel):
    return I.GENEMODELS / "r2_key_numbers.tsv" if "gene_models" in rel else REPO / rel


@needs_keys
def test_columns_names_values():
    K = _k()
    assert {"key_table", "module_status"} <= set(K.columns)
    assert not K.name.duplicated().any()
    assert (K.value.str.strip() != "").all()
    assert set(K.key_table) <= set(TABLES) | {"integrated"}


@needs_keys
def test_module_tables_imported_by_reference():
    """every importable row of every module table is in key_numbers.tsv unchanged (skipped when a module rewrote its
    table after the last module-11 run: the manifest sha256 then differs and the run must simply be repeated)."""
    K = _k().set_index("name")
    man = pd.read_csv(OUT / "key_numbers_imports.tsv", sep="\t", dtype=str).set_index("key_table")
    assert list(man.index) == TABLES
    for rel in TABLES:
        p = _path(rel)
        if hashlib.sha256(p.read_bytes()).hexdigest() != man.sha256[rel]:
            pytest.skip(f"{rel} changed after the last module-11 run")
        t = pd.read_csv(p, sep="\t", dtype=str, keep_default_na=False).rename(columns=COLS.get(rel, {}))
        st = t.status if "status" in t.columns else pd.Series("", index=t.index)
        imp = t[~st.str.contains("superseded|withdrawn", case=False)]
        assert int(man.n_rows[rel]) == len(t) and int(man.n_imported[rel]) == len(imp)
        k = K.loc[imp.name]
        assert (k.key_table == rel).all(), rel
        assert (k.value.values == imp.value.values).all(), rel
        assert (k.source_file.values == imp.source_file.values).all(), rel


@needs_keys
def test_superseded_integrated_keys_are_gone():
    K = _k()
    rd = pd.read_csv(REPO / "results/read_based/r2_key_numbers.tsv", sep="\t", dtype=str, keep_default_na=False)
    old = {x.strip() for v in rd.get("supersedes", pd.Series(dtype=str)) for x in re.split(r"[;,]", v) if x.strip()}
    assert not (set(K[K.key_table == "integrated"].name) & old)
    # declared supersessions of tables without a `supersedes` column (S-006: WBPS19-intron fragment counts)
    assert not (set(K.name) & {"tsol18_egg_spliced_fragments", "tsol16a_egg_spliced_fragments"})
    eg = K.set_index("name")
    assert eg.status["egg_tsol18_wbps19_introns_unique_rep1"] == "superseded_basis"
    assert eg.status["egg_tsol18_coding_plus_utr_unique_rep1"] == "ok"


@needs_keys
def test_membership_keys_equal_the_freeze():
    sys.path.insert(0, str(REPO / "workflow" / "lib"))
    import family_membership as FM
    K = _k().set_index("name").value
    c = FM.counts()
    for _, r in c.iterrows():
        t = r["tag"]
        assert int(K[f"oaf_members__{t}"]) == int(r.OAF), t
        assert int(K[f"oncA_like_unit_bearing__{t}"]) == int(r.oncA_like), t
        assert int(K[f"oaf_oncA_mixed__{t}"]) == int(r.mixed), t
        assert int(K[f"family_union__{t}"]) == int(r.union), t
    prov = FM.provenance()
    assert K["membership_freeze_id"] == prov["freeze_id"]
    assert K["membership_freeze_sha256__family_membership"] == prov["sha256"]
    oaf = FM.load("tsol_wbps")
    oaf = oaf[oaf.in_OAF.astype(str) == "True"]
    assert int(K["oaf_canonical_small_antigen_excl_fragments__tsol_wbps"]) == int(oaf.canonical_small_antigen_r2.astype(str).eq("True").sum())
    assert sum(int(K[f"oaf_models_evidence_class_r2__{c_}"]) for c_ in
               ("RNA_supported_complete", "RNA_supported_partial", "homology_only", "contradicted",
                "fragment_of_gene_split_across_contigs", "single_exon_not_assessable")) == len(oaf)


@needs_keys
def test_duplicate_audit_agrees():
    A = pd.read_csv(OUT / "key_duplicate_quantity_audit.tsv", sep="\t", dtype=str, keep_default_na=False)
    kept = A[~A.agree.str.startswith(("n/a", "gated", "different", "one key")) & ~A.agree.str.contains("keys,")]
    assert kept.agree.str.startswith("yes").all(), kept[~kept.agree.str.startswith("yes")]


@needs_keys
def test_old_new_against_db8a989_is_complete():
    base = pd.read_csv(D / "frozen_round1/key_numbers.db8a989.tsv", sep="\t", dtype=str, keep_default_na=False)
    K = _k()
    rm = pd.read_csv(OUT / "key_numbers_removed.tsv", sep="\t", dtype=str, keep_default_na=False)
    gone = set(base.name) - set(K.name)
    assert gone == set(rm.name)
    assert (rm.reason.str.strip() != "").all() and "unexplained" not in set(rm.reason_class)
    ren = rm[rm.reason_class == "renamed"]
    assert ren.replaced_by.isin(K.name).all()
    assert "lineage_comparison_review_or" in set(ren.replaced_by)


@needs_keys
def test_retired_names_gone_and_host_classes_not_quoted():
    K = _k()
    own = K[K.key_table == "integrated"]
    assert not own.name.str.contains(r"restored|prespecified|_compatible_N|^withdrawn_r0__|tier1|egg_detected").any()
    assert not own.value.astype(str).str.fullmatch(r"0\.051").any()
    sup = set(K.name[K.status == "supplementary_sensitivity"])
    assert {"adhesome_host__no_detectable_host_homologue", "genome_no_host_homologue"} <= sup
    tpl = (D / "synthesis_template.md").read_text(encoding="utf-8")
    used = set(re.findall(r"\{\{([^}:]+)\}\}", tpl))
    assert not (used & sup), sorted(used & sup)
    # no strict cross-species value in the main text of the template (S3-11)
    supp = set(K.name[K.status == "supplement_only"])
    assert not (used & supp), sorted(used & supp)
