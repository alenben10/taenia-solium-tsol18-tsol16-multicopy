"""Family assignment of module 08 (30_assign_families.py; review points S3-22 and S3-04).

Runs the script (and 40_topology_classify.py) on the hand-designed toy repository (fixture toy08, conftest.py;
adhesome08_toyrepo.py) and checks, gene by gene: the Pfam-GA / InterPro / sub-GA routes and the evidence ranking,
legacy-only genes, the OAF label taken ONLY from the frozen membership (OAF_only, OAF_oncA_mixed, a member without
any homology hit, a member with a catalytic domain), oncA-like-only genes (no family label), genes that the
superseded homology route would have called (no label now; the homology call survives only as the descriptive column
onco_homology_label), the descriptive frozen count class, and strict vs permissive.
"""
import pytest

ONCO = "taeniid_onco_antigen"

# gene: (families, family_evidence, best_evidence, primary_family, high_conf_families, family_count_class,
#        onco_homology_label, in_strict)   -- hand-worked from the toy inputs (adhesome08_toyrepo.PROTEINS / FROZEN)
EXPECTED = {
    "TsT_SEC": ("fn3;egf", "fn3:pfam_ga;egf:pfam_ga", "pfam_ga", "fn3", "fn3;egf", "", "", "1"),
    "TsT_IPR": ("fn3", "fn3:ipr_other", "ipr_other", "fn3", "fn3", "", "", "0"),
    "TsT_SUBGA": ("egf", "egf:pfam_subga", "pfam_subga", "egf", "", "", "", "0"),
    "TsT_OAF": (ONCO, f"{ONCO}:oaf_canonical", "oaf_canonical", ONCO, ONCO, "OAF_only", "antigen_hom_strong", "1"),
    "TsT_OAFNOHOM": (ONCO, f"{ONCO}:oaf_canonical", "oaf_canonical", ONCO, ONCO, "OAF_only", "", "1"),
    "TsT_MIXED": (f"{ONCO};fn3", f"{ONCO}:oaf_canonical;fn3:pfam_ga", "pfam_ga", ONCO, f"{ONCO};fn3",
                  "OAF_oncA_mixed", "antigen_hom_weak", "1"),
    "TsT_OAFCAT": (ONCO, f"{ONCO}:oaf_canonical", "oaf_canonical", ONCO, ONCO, "OAF_only", "", "0"),
    "TsT_ONCAONLY": ("fn3", "fn3:pfam_ga", "pfam_ga", "fn3", "fn3", "oncA_like_only", "antigen_hom_weak", "0"),
    "TsT_OLDHOMFN3": ("fn3", "fn3:pfam_ga", "pfam_ga", "fn3", "fn3", "", "antigen_hom_strong", "0"),
    "TsT_SPNTM": ("fn3", "fn3:pfam_ga", "pfam_ga", "fn3", "fn3", "family_associated_noFnIII", "", "0"),
}
COLS = ["families", "family_evidence", "best_evidence", "primary_family", "high_conf_families", "family_count_class",
        "onco_homology_label", "in_strict"]


@pytest.mark.parametrize("gene", sorted(EXPECTED))
def test_family_assignment_table(toy08, gene):
    assert tuple(toy08["tsol"].loc[gene, COLS]) == EXPECTED[gene]


def test_genes_outside_the_adhesome(toy08):
    t = toy08["tsol"]
    assert "TsT_LEGACY" not in t.index           # legacy_not_adhesion family only: never in the adhesome
    assert "TsT_ONCANODOM" not in t.index        # oncA-like-only without own adhesion domain: no family label
    assert "TsT_OLDHOM" not in t.index           # strong homology, not in the freeze: the old route called it OAF


def test_oaf_label_equals_frozen_set(toy08):
    import adhesome08_toyrepo as ty
    t = toy08["tsol"]
    oaf_frozen = {g for g, c in ty.FROZEN.items() if c in ("OAF_only", "OAF_oncA_mixed")}
    labelled = {g for g, f in t.families.items() if ONCO in f.split(";")}
    assert labelled == oaf_frozen
    others = toy08["genes"][toy08["genes"].species_tag != ty.T]
    assert not others.families.str.contains(ONCO).any()     # no freeze entry for these sets: no label at all
    assert set(t.index[t.family_count_class != ""]) == set(ty.FROZEN) - {"TsT_ONCANODOM"}


def test_permissive_vs_strict(toy08):
    t = toy08["tsol"]
    assert (t.in_permissive == "1").all()
    strict = set(t.index[t.in_strict == "1"])
    # strict = >= 1 high-confidence family AND a strict architecture class
    assert strict == {"TsT_SEC", "TsT_GPI", "TsT_GPILOW", "TsT_GPINOSP", "TsT_NOMETTM", "TsT_IGTM_NTERM", "TsT_CADTM",
                      "TsT_OAF", "TsT_OAFNOHOM", "TsT_MIXED"}
    assert t.loc["TsT_SUBGA", "high_conf_families"] == "" and t.loc["TsT_SUBGA", "in_strict"] == "0"


def test_antigen_region_rows_only_for_members(toy08):
    d = toy08["domains"]
    rows = d[d.source.str.startswith("antigen_hom")]
    assert set(rows.gene_id) == {"TsT_OAF", "TsT_MIXED"}       # members with a homology hit; none for non-members
    assert dict(zip(rows.gene_id, rows.source)) == {"TsT_OAF": "antigen_hom_strong", "TsT_MIXED": "antigen_hom_weak"}


def test_freeze_recorded(toy08):
    fm = toy08["summary"]["family_membership"]
    assert fm["freeze_id"] == "toyfreeze" and fm["path"] == "config/frozen/family_membership.tsv"


def test_module08_outputs_follow_the_freeze():
    """S3-04 consistency test (i) on the REAL outputs: every OAF label of module 08's per-gene tables is the frozen OAF
    set, per gene set, and the count class column equals the freeze. Skipped until module 08 has been regenerated
    with the membership switch (tables without the column family_count_class are pre-switch outputs)."""
    import sys
    from pathlib import Path
    import pandas as pd
    repo = Path(__file__).resolve().parents[3]
    sys.path.insert(0, str(repo / "workflow" / "lib"))
    import family_membership as fm
    paths = [repo / "results/adhesome/all_species_adhesome_genes.tsv",
             repo / "data/interpro/adhesome_work/all_species_adhesome_genes.tsv"]
    if not all(p.exists() for p in paths):
        pytest.skip("module-08 outputs not present")
    for p in paths:
        g = pd.read_csv(p, sep="\t", dtype=str, keep_default_na=False, usecols=lambda c: c in (
            "species_tag", "gene_id", "families", "family_count_class"))
        if "family_count_class" not in g.columns:
            pytest.skip(f"{p.name}: pre-switch output (no family_count_class); regenerate module 08 "
                        "(workflow/08_adhesome/regenerate_from_cache.sh)")
        freeze = fm.load()
        for tag in set(g.species_tag) | set(freeze.tag):
            x = g[g.species_tag == tag]
            assert set(x.gene_id[x.families.str.split(";").apply(lambda s: ONCO in s)]) == fm.gene_sets(tag)["OAF"], (p, tag)
            cc = dict(zip(freeze.gene_id[freeze.tag == tag], freeze.count_class[freeze.tag == tag]))
            assert list(x.family_count_class) == [cc.get(gid, "") for gid in x.gene_id], (p, tag)
