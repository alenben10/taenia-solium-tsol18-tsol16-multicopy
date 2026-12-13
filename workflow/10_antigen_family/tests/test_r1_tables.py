"""Cheap consistency checks of the round-1 deliverable tables of module 10 (reads files only; < 10 s).

Written after revision round 1 to catch the integration problems of that round (a round-0 script overwriting the
new member tables, a lost r1 column set in family_loci.tsv, counts that disagree between tables, outgroup genes in
a family table, the 58/81-aa no-FnIII pair split across classes, changed miniprot queries -> unstable locus ids).

Run ONLY with the explicit path (never plain `pytest` at the repository root):
    source "$(conda info --base)/etc/profile.d/conda.sh" && conda activate adhesome
    nice -n 10 python3 -I -m pytest -q -p no:cacheprovider workflow/10_antigen_family/tests/test_r1_tables.py
Needs 25-28 run (results/antigen_family/) and 04b run (data/antigen_family/search/round0_rule/).
"""
import hashlib
from pathlib import Path
import pandas as pd
import pytest

ROOT = Path(__file__).resolve().parents[3]
RES = ROOT / "results/antigen_family"
SNAP = ROOT / "data/antigen_family/round0_snapshot/results_antigen_family"
R0RULE = ROOT / "data/antigen_family/search/round0_rule"
OAF = {"OAF_member", "OAF_oncA_mixed"}
ONCA = {"oncA_like", "OAF_oncA_mixed"}
NONCESTODE = {"hsap", "sscr", "sman", "smed", "mlig"}   # human, pig, S. mansoni, planarian S. mediterranea, M. lignano
R1_LOCI_COLS = ["family_class_r1", "architecture_r1", "canonical_small_antigen_r1", "unit_order_r1", "nearest_named_type_r1",
                "nearest_named_type_bits_r1", "named_type_call_r1", "in_final_OAF_set", "in_final_oncA_like_set"]
QUERIES_MD5 = "32138fb36680f18173a4740877582925"   # data/antigen_family/search/family_queries.fa (524 queries, round 0)


def tsv(p, **k):
    return pd.read_csv(p, sep="\t", **k)


@pytest.fixture(scope="module")
def members():
    return tsv(RES / "proteome_family_members.tsv")


@pytest.fixture(scope="module")
def onca():
    return tsv(RES / "proteome_oncA_like.tsv")


@pytest.fixture(scope="module")
def loci():
    return tsv(RES / "family_loci.tsv", dtype=str, keep_default_na=False)


def test_member_tables_have_round1_schema(members, onca):
    # a re-run of the round-0 rule (04b into results/) would bring back best_core_bits / confidence and drop these
    for t in (members, onca):
        assert {"family_class", "n_OAF_units", "n_oncA_like_units", "named_type_call"} <= set(t.columns)
        assert not {"best_core_bits", "confidence", "best_subfamily_hmm"} & set(t.columns)
    assert set(members.family_class) <= OAF and set(onca.family_class) <= ONCA


def test_keys_unique(members, onca, loci):
    for t in (members, onca, tsv(RES / "family_union_genes.tsv"), tsv(RES / "profile_specificity.tsv")):
        assert not t.protein.duplicated().any()
        assert not t.duplicated(["tag", "gene_id"]).any()
        assert (t.protein.str.split("|").str[0] == t.tag).all()
    add = tsv(RES / "family_loci_r1_additions.tsv")
    lm = tsv(RES / "locus_membership_r1.tsv")
    assert not loci.locus.duplicated().any() and not add.locus.duplicated().any() and not lm.locus.duplicated().any()
    assert not set(add.locus) & set(loci.locus)
    assert set(add.locus) <= set(lm.locus) and set(loci.locus) <= set(lm.locus)


def test_every_member_has_an_OAF_unit(members, onca):
    assert (members.n_OAF_units >= 1).all()
    assert (onca.n_oncA_like_units >= 1).all()
    mixed = members[members.family_class == "OAF_oncA_mixed"]
    assert (mixed.n_oncA_like_units >= 1).all()
    assert set(mixed.protein) == set(onca[onca.family_class == "OAF_oncA_mixed"].protein)


def test_no_noncestode_gene_in_family_tables(members, onca):
    for t in (members, onca):
        assert not set(t.tag) & NONCESTODE
    u = tsv(RES / "family_union_genes.tsv")
    assert not set(u.tag) & NONCESTODE
    add = tsv(RES / "family_loci_r1_additions.tsv")
    assert not set(add.tag) & NONCESTODE


def test_no_FnIII_pair_shares_one_class():
    # 58-aa TsM_000308000 and 81-aa TsM_000235800: same architecture (signal peptide + 45W-type tail, no FnIII)
    for f in ("family_union_genes.tsv", "profile_specificity.tsv"):
        t = tsv(RES / f)
        cls = t[(t.tag == "tsol_wbps") & t.gene_id.isin(["TsM_000308000", "TsM_000235800"])].set_index("gene_id").family_class
        assert len(cls) == 2, f
        assert cls.nunique() == 1, (f, cls.to_dict())


def test_family_loci_round0_part_and_r1_columns(loci):
    snap = tsv(SNAP / "family_loci.tsv", dtype=str, keep_default_na=False)
    assert len(loci) == 954 and len(snap.columns) == 55
    assert list(loci.columns) == list(snap.columns) + R1_LOCI_COLS     # 15 (round-0 columns) then 28 (r1 columns)
    # final integration: the retired label in model_basis was relabelled cell by cell (r2_relabel_tso45.py); apply the
    # same documented substitutions to the snapshot - every other round-0 cell must still be identical
    import importlib.util
    spec = importlib.util.spec_from_file_location("relabel", ROOT / "workflow/10_antigen_family/r2_relabel_tso45.py")
    rl = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(rl)
    snap = snap.copy()
    for rel, kind, col, kcol, kval, old, new in rl.RULES:
        if rel == "results/antigen_family/family_loci.tsv" and kind == "tsv":
            sel = snap[col] == old if kcol is None else (snap[col] == old) & (snap[kcol] == kval)
            snap.loc[sel, col] = new
    assert loci[list(snap.columns)].equals(snap)
    assert set(loci.in_final_OAF_set) <= {"True", "False"}
    assert (loci.in_final_OAF_set == "True").equals(loci.family_class_r1.isin(OAF))


def test_counts_by_species_match_member_tables(members, onca):
    c = tsv(RES / "family_counts_by_species_r1.tsv").set_index("tag")
    nm = members.groupby("tag").size().reindex(c.index, fill_value=0)
    no = onca.groupby("tag").size().reindex(c.index, fill_value=0)
    assert (c.OAF_genes_total == nm).all()
    assert (c.final_OAF_sensu_stricto_incl_mixed == nm).all()
    assert (c.oncA_like_genes_total == no).all()
    assert (c.final_oncA_like_incl_mixed == no).all()
    assert (c.final_OAF_member + c.final_OAF_oncA_mixed == nm).all()
    assert (c.final_oncA_like + c.final_OAF_oncA_mixed == no).all()


def test_profile_specificity_consistent_with_member_tables(members, onca):
    p = tsv(RES / "profile_specificity.tsv")
    assert set(p[p.family_class.isin(OAF)].protein) == set(members.protein)
    assert set(p[p.family_class.isin(ONCA)].protein) == set(onca.protein)


def test_round0_nomination_kept_out_of_results_and_queries_stable():
    # 04b writes the round-0 candidate tables here (identical to the round-0 snapshot), never into results/
    for new, old in [("proteome_candidates_round0.tsv", "proteome_family_members.tsv"),
                     ("proteome_oncA_like_round0.tsv", "proteome_oncA_like.tsv"),
                     ("profile_specificity_round0.tsv", "profile_specificity.tsv")]:
        assert (R0RULE / new).read_bytes() == (SNAP / old).read_bytes(), new
    q = ROOT / "data/antigen_family/search/family_queries.fa"
    assert hashlib.md5(q.read_bytes()).hexdigest() == QUERIES_MD5, "miniprot queries changed: locus ids L### would change"
