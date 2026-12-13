"""Frozen family membership (review point S3-04): freeze integrity, counting rule, agreement with the canonical
keys of module 11, loader behaviour, `freeze_membership.py --check`, and a static check that no module script reads
the module-10 member tables directly. Fast (< 10 s); never writes into the repository (tmp_path only)."""
from __future__ import annotations

import ast
import importlib
import re
import shutil
import sys
from pathlib import Path

import pandas as pd
import pytest

REPO = Path(__file__).resolve().parents[2]
LIB = REPO / "workflow" / "lib"
if str(LIB) not in sys.path:
    sys.path.insert(0, str(LIB))
import family_membership as fm  # noqa: E402
import freeze_membership as fz  # noqa: E402

FROZEN = REPO / "config" / "frozen"
KEYS = REPO / "results" / "integrated" / "key_numbers.tsv"
COUNTS = REPO / "results" / "integrated" / "antigen_family_counts_by_species.tsv"


@pytest.fixture(autouse=True)
def _clean(monkeypatch):
    monkeypatch.delenv(fm.TEST_ENV, raising=False)
    fm._reset_cache()
    yield
    fm._reset_cache()


def _gene_table():
    return pd.read_csv(FROZEN / fz.GENE_TABLE, sep="\t", dtype=str, keep_default_na=False)


# ------------------------------------------------------------------------------------------- the freeze itself
def test_frozen_files_match_sha256sums():
    assert fz.check_frozen(FROZEN) == []
    v = fz.read_version(FROZEN)
    assert v["freeze_id"] and v["rule_document_sha256"] and set(v["sources"]) == set(fz.SOURCES)


def test_each_gene_once_and_rule_columns_consistent():
    g = _gene_table()
    assert not g.duplicated(["tag", "gene_id"]).any()
    assert set(g.count_class) <= set(fz.COUNT_CLASS_ORDER)
    assert (g.count_class == g.family_class.map(fz.COUNT_CLASS)).all()
    assert (g.in_OAF == g.count_class.isin(fz.OAF_CC).map(fz.b)).all()
    assert (g.in_oncA_like == g.count_class.isin(fz.ONCA_CC).map(fz.b)).all()
    assert (g.in_union == g.count_class.isin(fz.OAF_CC + fz.ONCA_CC).map(fz.b)).all()
    assert (g.freeze_id == fz.read_version(FROZEN)["freeze_id"]).all()


def test_sets_sha_recorded():
    g = _gene_table()
    assert fz.sets_sha256(g) == fz.read_version(FROZEN)["sets_sha256"]


# ------------------------------------------------------------------------------------------- canonical keys
def _keys():
    k = pd.read_csv(KEYS, sep="\t", dtype=str, keep_default_na=False)
    return dict(zip(k.name, k.value))


def test_counts_equal_key_numbers_every_tag():
    keys = _keys()
    v = fz.read_version(FROZEN)["gene_counts_by_tag"]
    checked = 0
    for name, q in (("oaf_members", "OAF"), ("oncA_like_unit_bearing", "oncA_like"),
                    ("oaf_oncA_mixed", "mixed"), ("family_union", "union")):
        for key, val in keys.items():
            m = re.fullmatch(name + r"__([a-z_]+)", key)
            if not m or m.group(1).startswith("extra"):
                continue
            tag = m.group(1)
            got = fm.counts(tag)[q] if tag in v and v[tag]["rows"] else 0
            assert got == int(val), (key, val, got)
            checked += 1
    assert checked >= 4 * 15


def test_counts_equal_integrated_counts_table():
    c = pd.read_csv(COUNTS, sep="\t", dtype=str, keep_default_na=False)
    c = c[c.row_kind == "gene_set"]
    assert len(c) >= 15
    for r in c.itertuples():
        n = fm.counts(r.tag) if r.tag in set(fm.load().tag) else dict.fromkeys(fm.SET_NAMES, 0)
        assert (n["OAF_only"], n["mixed"], n["oncA_like_only"], n["OAF"], n["oncA_like"], n["union"]) == (
            int(r.OAF_only), int(r.OAF_oncA_mixed), int(r.oncA_like_only), int(r.OAF_unit_bearing),
            int(r.oncA_like_unit_bearing), int(r.union_members)), r.tag


def test_tsol_headline_and_loci():
    assert fm.counts("tsol_wbps") == dict(OAF=42, oncA_like=18, mixed=3, OAF_only=39, oncA_like_only=15, union=57,
                                          family_associated_noFnIII=3)
    lo = fm.loci("tsol_wbps")
    assert lo.in_OAF.sum() == 88 and lo[lo.in_OAF].round0_listed.sum() == 66
    assert (fm.loci("tsol_wbps", include_supplement=True).r1_status.str.startswith("r1_supplement")).any()


def test_compat_views_and_round0():
    oaf, onc = fm.oaf_members_frame("tsol_wbps"), fm.onca_like_frame("tsol_wbps")
    assert list(oaf.columns) == fm.LEGACY_COLUMNS and len(oaf) == 42 and len(onc) == 18
    assert set(oaf.gene_id) & set(onc.gene_id) == fm.gene_sets("tsol_wbps")["mixed"]
    r0 = fm.gene_sets("tsol_wbps", version="round0")
    assert len(r0["OAF"]) == 34 and len(r0["oncA_like"]) == 18 and not r0["mixed"]
    with pytest.raises(ValueError):
        fm.load(version="/some/path")


# ------------------------------------------------------------------------------------------- counting rule (toy)
TOY_COLS = ["protein", "tag", "gene_id", "length", "family_class", "canonical_small_antigen"]


def _toy_sources(d: Path, drop_mixed_from_onca=False):
    d.mkdir(parents=True, exist_ok=True)
    rows = [("t|A|A", "t", "A", "100", "OAF_member", "True"), ("t|B|B", "t", "B", "400", "OAF_oncA_mixed", "False"),
            ("t|C|C", "t", "C", "300", "oncA_like", "False"), ("t|D|D", "t", "D", "60", "family_associated_noFnIII", "False")]
    u = pd.DataFrame(rows, columns=TOY_COLS)
    u.insert(3, "species", "Toy species")
    u[["gene_id", "tag", "species", "protein", "length", "family_class", "canonical_small_antigen"]].to_csv(
        d / "family_union_genes.tsv", sep="\t", index=False)
    m = u[u.family_class.isin(["OAF_member", "OAF_oncA_mixed"])][TOY_COLS]
    o = u[u.family_class.isin(["oncA_like"] + ([] if drop_mixed_from_onca else ["OAF_oncA_mixed"]))][TOY_COLS]
    m.to_csv(d / "proteome_family_members.tsv", sep="\t", index=False)
    o.to_csv(d / "proteome_oncA_like.tsv", sep="\t", index=False)
    pd.DataFrame(dict(protein=["t|B|B"], tag=["t"], gene_id=["B"])).to_csv(d / "oaf_oncA_mixed_architecture.tsv",
                                                                            sep="\t", index=False)
    pd.DataFrame(dict(tag=["t"], final_OAF_member=[1], final_OAF_oncA_mixed=[1], final_oncA_like=[1],
                      final_family_associated_noFnIII=[1], final_OAF_sensu_stricto_incl_mixed=[2],
                      final_oncA_like_incl_mixed=[2], final_union_OAF_oncA=[3])).to_csv(
        d / "family_counts_by_species_r1.tsv", sep="\t", index=False)


def test_counting_rule_toy(tmp_path):
    _toy_sources(tmp_path)
    problems = []
    g = fz.build_gene_table(tmp_path, "toy", problems)
    fz.validate_counts(g, tmp_path, problems)
    assert problems == []
    cc = dict(zip(g.gene_id, g.count_class))
    assert cc == dict(A="OAF_only", B="OAF_oncA_mixed", C="oncA_like_only", D="family_associated_noFnIII")
    sel = lambda c: set(g.gene_id[g[c] == "True"])  # noqa: E731
    assert sel("in_OAF") == {"A", "B"} and sel("in_oncA_like") == {"B", "C"} and sel("in_union") == {"A", "B", "C"}
    # loader on a toy frozen directory: the mixed gene is in both unit-bearing sets and once in the union
    fdir = tmp_path / "frozen"
    fdir.mkdir()
    g.to_csv(fdir / fz.GENE_TABLE, sep="\t", index=False, lineterminator="\n")
    (fdir / fz.LOCUS_TABLE).write_text("tag\tlocus\tr1_status\n")
    sums = "".join(f"{fz.sha256(fdir / n)}  {n}\n" for n in fz.FROZEN_TABLES)
    (fdir / "SHA256SUMS").write_text(sums)
    (fdir / "VERSION").write_text('{"freeze_id": "toy", "created": "x", "tables": {}, "sets_sha256": ""}\n')
    import os
    os.environ[fm.TEST_ENV] = str(fdir)
    try:
        fm._reset_cache()
        s = fm.gene_sets("t")
        assert s["OAF"] == {"A", "B"} and s["oncA_like"] == {"B", "C"} and s["mixed"] == {"B"}
        assert s["union"] == {"A", "B", "C"} and s["family_associated_noFnIII"] == {"D"}
        assert fm.counts("t")["union"] == 3 and fm.freeze_id() == "toy"
    finally:
        del os.environ[fm.TEST_ENV]


def test_validation_fails_loudly_toy(tmp_path):
    _toy_sources(tmp_path, drop_mixed_from_onca=True)
    problems = []
    g = fz.build_gene_table(tmp_path, "toy", problems)
    assert any("BOTH member tables" in p for p in problems)
    assert any("proteome_oncA_like.tsv vs family_union_genes.tsv" in p for p in problems)


def test_annotation_does_not_change_sets(tmp_path):
    _toy_sources(tmp_path)
    problems = []
    g = fz.build_gene_table(tmp_path, "toy", problems)
    before = fz.sets_sha256(g)
    pd.DataFrame(dict(tag=["t"], gene_id=["A"], fragment_flag=["probable_fragment"])).to_csv(
        tmp_path / "ann.tsv", sep="\t", index=False)
    g2, cols = fz.apply_annotation(g, tmp_path / "ann.tsv", problems)
    assert problems == [] and cols == ["fragment_flag"] and fz.sets_sha256(g2) == before
    assert list(g2.columns)[-1] == "freeze_id" and dict(zip(g2.gene_id, g2.fragment_flag))["B"] == "NA"


# ------------------------------------------------------------------------------------------- tampering / --check
def _copy_frozen(tmp_path):
    d = tmp_path / "frozen"
    d.mkdir(parents=True)
    for n in fz.FROZEN_TABLES + ("SHA256SUMS", "VERSION"):
        shutil.copyfile(FROZEN / n, d / n)
    return d


def test_loader_refuses_tampered_table(tmp_path, monkeypatch):
    d = _copy_frozen(tmp_path)
    monkeypatch.setenv(fm.TEST_ENV, str(d))
    fm._reset_cache()
    assert fm.counts("tsol_wbps")["OAF"] == 42           # intact copy loads
    txt = (d / fz.GENE_TABLE).read_text().replace("\tOAF_only\tTrue\t", "\toncA_like_only\tTrue\t", 1)
    (d / fz.GENE_TABLE).write_text(txt)
    fm._reset_cache()
    with pytest.raises(fm.FrozenMembershipError):
        fm.load()


def test_check_cli(tmp_path):
    d = _copy_frozen(tmp_path)
    assert fz.main(["--check", "--frozen-only", "--frozen-dir", str(d)]) == 0
    (d / fz.LOCUS_TABLE).write_text((d / fz.LOCUS_TABLE).read_text() + "x\n")
    assert fz.main(["--check", "--frozen-only", "--frozen-dir", str(d)]) == 1
    # a changed module-10 source is reported (sources taken from a copy, never modified in place)
    src = tmp_path / "src"
    shutil.copytree(REPO / fz.SRC_DIR_REL, src, ignore=lambda p, names: [n for n in names if n not in fz.SOURCES],
                    copy_function=shutil.copyfile)
    d2 = _copy_frozen(tmp_path / "b")
    rc_same = fz.main(["--check", "--frozen-dir", str(d2), "--source-dir", str(src)])
    with open(src / "proteome_oncA_like.tsv", "a") as fh:
        fh.write("\n")
    assert fz.main(["--check", "--frozen-dir", str(d2), "--source-dir", str(src)]) == 1
    assert rc_same in (0, 1)        # 0 unless module 10 changed its tables since the freeze (then: cut a new freeze)


def test_new_freeze_refuses_existing_id(tmp_path):
    d = _copy_frozen(tmp_path)
    fid = fz.read_version(d)["freeze_id"]
    assert fz.main(["--new-freeze", fid, "--out-dir", str(d)]) == 1


def test_reproduce_byte_identical(tmp_path):
    if fz.check_sources(FROZEN):
        pytest.skip("module-10 sources changed since the freeze: cut a new freeze (freeze_membership.py --check)")
    out = tmp_path / "re"
    assert fz.main(["--reproduce", "--out-dir", str(out)]) == 0
    for n in fz.FROZEN_TABLES + ("SHA256SUMS", "VERSION", "README.md"):
        assert (out / n).read_bytes() == (FROZEN / n).read_bytes(), n


# ------------------------------------------------------------------------------------------- static: no direct readers
FORBIDDEN = ("proteome_family_members.tsv", "proteome_oncA_like.tsv", "family_union_genes.tsv", "membership_inputs/")
EXEMPT_DIRS = ("workflow/10_antigen_family/",           # module 10 writes the sources
               "workflow/03_search/", "workflow/04_loci/", "workflow/07_run/")   # running production driver: no edits
EXEMPT_FILES = {"workflow/lib/freeze_membership.py", "workflow/lib/family_membership.py"}
# call sites owned by other teams, covered by patches in reviews/round2/implementation/wp2d_parts/patches/.
# The final-integration lead must EMPTY this list (apply the patches, then delete the entries).
# Final integration, agent B (freeze 2): the gene-model code (e01, e04, e05, e08, e09, e13) and module 17 (20, 21) read
# membership through workflow/lib/family_membership.py; their entries are removed. The three module-12 entries below
# belong to agent C (module 12; patch module12_membership_loader.patch) and are removed by agent C.
# Agent C (2026-12-13): patch applied; the three module-12 entries are removed - the list is now empty.
ALLOW = {
}
# A string constant on a source line carrying LABEL_ONLY names a module-10 table as the TARGET of a recorded change
# request (e.g. membership_change_requests.tsv rows written by e13); such a line must not read a file.
LABEL_ONLY = "# label-only:"
READ_CALL = re.compile(r"read_csv|read_tsv|read_table|open\(|Path\(|\.read_text|\.read_bytes")


def _py_hits(path: Path):
    tree = ast.parse(path.read_text())
    doc = set()
    for node in ast.walk(tree):
        if isinstance(node, (ast.Module, ast.FunctionDef, ast.AsyncFunctionDef, ast.ClassDef)) and node.body:
            first = node.body[0]
            if isinstance(first, ast.Expr) and isinstance(first.value, ast.Constant):
                doc.add(id(first.value))
    lines = path.read_text().splitlines()
    hits = []
    for node in ast.walk(tree):
        if isinstance(node, ast.Constant) and isinstance(node.value, str) and id(node) not in doc:
            if any(f in node.value for f in FORBIDDEN):
                src = lines[node.lineno - 1] if node.lineno - 1 < len(lines) else ""
                if LABEL_ONLY in src and not READ_CALL.search(src.split(LABEL_ONLY)[0]):
                    continue
                hits.append(node.lineno)
    return hits


def _txt_hits(path: Path):
    return [i for i, line in enumerate(path.read_text(errors="replace").splitlines(), 1)
            if not line.lstrip().startswith("#") and any(f in line for f in FORBIDDEN)]


def _direct_readers():
    out = {}
    for p in sorted((REPO / "workflow").rglob("*")):
        rel = p.relative_to(REPO).as_posix()
        if not p.is_file() or p.suffix not in (".py", ".sh", ".R", ".r"):
            continue
        if rel in EXEMPT_FILES or rel.startswith(EXEMPT_DIRS) or "/superseded" in rel or "/tests/" in rel \
                or "__pycache__" in rel:
            continue
        hits = _py_hits(p) if p.suffix == ".py" else _txt_hits(p)
        if hits:
            out[rel] = hits
    return out


def test_no_direct_membership_readers():
    found = _direct_readers()
    unexpected = {k: v for k, v in found.items() if k not in ALLOW}
    assert not unexpected, ("scripts read module-10 member tables directly; use workflow/lib/family_membership.py: "
                            f"{unexpected}")


def test_tso45_label_of_module13_matches_module11():
    def literal(path, name):
        for node in ast.walk(ast.parse(path.read_text())):
            if isinstance(node, ast.Assign) and any(getattr(t, "id", None) == name for t in node.targets):
                return ast.literal_eval(node.value)
        raise AssertionError(name)
    m11 = literal(REPO / "workflow/11_integration/intlib.py", "NAMED_ANTIGENS")
    m13 = literal(REPO / "workflow/13_xspecies_expression/08_stage_analysis.py", "NAMED_TSOL")
    assert m13["TsM_001089500"] == m11["TsM_001089500"] and "TSO45-4B" not in m13["TsM_001089500"]


# ------------------------------------------------------------------------------- freeze 2 (final integration, agent B)
def test_several_annotation_files_and_locus_annotation_toy(tmp_path):
    _toy_sources(tmp_path)
    problems = []
    g = fz.build_gene_table(tmp_path, "toy", problems)
    before = fz.sets_sha256(g)
    pd.DataFrame(dict(tag=["t"], gene_id=["A"], fragment_flag=["probable"])).to_csv(tmp_path / "a1.tsv", sep="\t", index=False)
    pd.DataFrame(dict(tag=["t", "t"], gene_id=["B", "C"], mixed_architecture_verification_r2=["verified", "NA"])).to_csv(
        tmp_path / "a2.tsv", sep="\t", index=False)
    g1, c1 = fz.apply_annotation(g, tmp_path / "a1.tsv", problems)
    g2, c2 = fz.apply_annotation(g1, tmp_path / "a2.tsv", problems)
    assert problems == [] and c1 == ["fragment_flag"] and c2 == ["mixed_architecture_verification_r2"]
    assert fz.sets_sha256(g2) == before and list(g2.columns)[-1] == "freeze_id"
    assert list(g2.gene_id) == list(g.gene_id)                          # row order kept
    # the same column twice is refused
    g3, c3 = fz.apply_annotation(g2, tmp_path / "a1.tsv", problems)
    assert c3 == [] and any("already in the table" in p for p in problems)
    # locus table: keyed on tag, locus; the locus set columns never change
    T = pd.DataFrame(dict(tag=["t", "t"], locus=["t:L1", "t:L2"], count_class=["OAF_only", "not_member"],
                          in_OAF=["True", "False"], in_oncA_like=["False", "False"], in_union=["True", "False"],
                          family_class=["OAF_member", "none"], r1_status=["r1_addition", "not_listed"], freeze_id="toy"))
    pd.DataFrame(dict(tag=["t"], locus=["t:L1"], gene_models_linked_r2=["A"])).to_csv(tmp_path / "l.tsv", sep="\t", index=False)
    p2 = []
    T2, lc = fz.apply_annotation(T, tmp_path / "l.tsv", p2, key=("tag", "locus"), set_columns=fz.LOCUS_SET_COLUMNS)
    assert p2 == [] and lc == ["gene_models_linked_r2"] and list(T2.gene_models_linked_r2) == ["A", "NA"]
    pd.DataFrame(dict(tag=["t"], locus=["t:L9"], x=["1"])).to_csv(tmp_path / "bad.tsv", sep="\t", index=False)
    fz.apply_annotation(T, tmp_path / "bad.tsv", p2, key=("tag", "locus"), set_columns=fz.LOCUS_SET_COLUMNS)
    assert any("keys not in the frozen table" in p for p in p2)


def test_label_only_pragma_does_not_hide_reads(tmp_path):
    p = tmp_path / "x.py"
    p.write_text('t = "results/antigen_family/family_union_genes.tsv"  # label-only: target name\n'
                 'd = pd.read_csv("results/antigen_family/family_union_genes.tsv")  # label-only: wrong\n'
                 'e = "results/antigen_family/proteome_oncA_like.tsv"\n')
    assert sorted(_py_hits(p)) == [2, 3]


V = fz.read_version(FROZEN)
is_freeze2 = pytest.mark.skipif(V["freeze_id"] == "freeze1", reason="freeze 1 has no annotation columns")


@is_freeze2
def test_freeze2_annotation_columns_and_history():
    g = _gene_table()
    for c in ("fragment_flag", "fragment_partner_status", "fragment_partners", "gene_group_id_r2", "model_evidence_class_r2",
              "protein_prediction_status_r2", "canonical_small_antigen_r2", "gene_level_architecture_r2",
              "gene_level_n_OAF_units_r2", "sp_gpi_topology_call_r2", "mixed_architecture_verification_r2"):
        assert c in g.columns and c in V["annotation_columns"], c
    for f in V["annotation_files"] + V.get("locus_annotation_files", []):
        assert fz.sha256(REPO / f["path"]) == f["sha256"], f["path"]      # annotation inputs unchanged since the cut
    prev = FROZEN / "history" / V["previous_freeze_id"]
    pv = fz.read_version(prev)
    assert fz.check_frozen(prev) == [] and pv["sets_sha256"] == V["sets_sha256"]
    assert pv["gene_counts_by_tag"] == V["gene_counts_by_tag"]


@is_freeze2
def test_freeze2_fragment_flags_and_counts():
    g = _gene_table()
    t = g[g.tag == "tsol_wbps"]
    o = t[t.in_OAF == "True"]
    assert len(o) == 42 and len(t) == 60
    assert o.fragment_flag.value_counts().to_dict() == {"none": 35, "proven_by_transcript": 4,
                                                         "possible_contig_edge_only": 2, "probable": 1}
    assert (g[g.tag != "tsol_wbps"].fragment_flag == "NA").all()
    # per-model unit fields unchanged; the gene-level reading is in the annotation columns
    r = t.set_index("gene_id")
    assert r.loc["TsM_000120000", "n_OAF_units"] == "1" and r.loc["TsM_000120000", "unit_order"] == "OAF"
    assert r.loc["TsM_000120000", "gene_level_unit_order_r2"] == "OAF-gen-OAF"
    assert r.loc["TsM_000120000", "canonical_small_antigen"] == "True"
    assert r.loc["TsM_000120000", "canonical_small_antigen_r2"] == "False"
    assert int((o.canonical_small_antigen == "True").sum()) == 33
    frag = o.model_evidence_class_r2 == "fragment_of_gene_split_across_contigs"
    assert int((o.canonical_small_antigen_r2 == "True").sum()) == int(((o.canonical_small_antigen == "True") & ~frag).sum())
    assert r.loc["TsM_000120000", "sp_gpi_topology_call_r2"] == "not_called_fragment"
    # mixed genes: every one carries an S1-14 status, every other gene NA; still counted once
    mx = g[g.count_class == "OAF_oncA_mixed"]
    assert len(mx) == 24 and set(mx.mixed_architecture_verification_r2) <= {"verified", "partly", "untested", "contradicted"}
    assert (g[g.count_class != "OAF_oncA_mixed"].mixed_architecture_verification_r2 == "NA").all()


@is_freeze2
def test_freeze2_locus_annotation_explains_gene_less_loci():
    lo = fm.loci("tsol_wbps")
    o = lo[lo.in_OAF]
    assert len(o) == 88 and int((o.member_genes.fillna("") == "").sum()) == 46
    assert int((o.graded_as_locus_without_gene_model_r2.astype(str) == "True").sum()) == 35
    x = o.set_index("locus")
    assert x.loc["tsol_wbps:L084", "gene_models_linked_r2"] == "TsM_000120000"
