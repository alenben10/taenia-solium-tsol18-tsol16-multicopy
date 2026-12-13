"""Generated tables of SYNTHESIS.md (10_render_synthesis.py, round 1): compact, descriptive (no tier / score / rank
column for genes), consistent with key_numbers.tsv and the counting rule, and every table names its source."""
import importlib.util
import re
import sys
from pathlib import Path

import pandas as pd
import pytest

D = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(D))
import outroot  # noqa: E402

OUT = outroot.integrated_dir()          # results/integrated, or the --outdir / ADHESOME_INTEGRATED_OUT tree of this run
GM = outroot.gene_models_dir()          # results/integrated/gene_models, or ADHESOME_GENE_MODELS_DIR


@pytest.fixture(scope="module")
def r10():
    spec = importlib.util.spec_from_file_location("render10_tables", D / "10_render_synthesis.py")
    m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    return m


@pytest.fixture(scope="module")
def K():
    p = OUT / "key_numbers.tsv"
    if not p.exists():
        pytest.skip("key_numbers.tsv not built")
    return pd.read_csv(p, sep="\t", dtype=str, keep_default_na=False)


def rows(md):
    return [l for l in md.splitlines() if l.startswith("| ")][1:]          # data rows (header excluded)


def header(md):
    return [c.strip() for c in md.splitlines()[0].strip("|").split("|")]


# final synthesis (round-2 close-out): the generated tables of the template; the round-1 tables round2_items,
# owner_decisions and figures (round-1 triage / figure plan) are no longer used
RESULT_TABLES = ["oaf_species", "oaf_loci", "named_members", "egg_selected_models", "old_new", "consistency_open", "loci"]
SYNTHESIS_TABLES = ["status"] + RESULT_TABLES + ["figure_build_status"]


@pytest.mark.parametrize("tid", RESULT_TABLES)
def test_tables_compact_and_sourced(r10, K, tid):
    fn, src = r10.TABLES[tid]
    md = fn(K, {})
    assert 1 <= len(rows(md)) <= 17, (tid, len(rows(md)))
    assert src and all(re.match(r"(results|reviews)/", s) for s in src)
    for s in src:                                    # every named source exists
        f = s.split(" ")[0]                              # results/integrated/* of THIS run (in place or --outdir)
        assert (D.parents[1] / f).exists() or (f.startswith("results/integrated/") and (OUT / f[len("results/integrated/"):]).exists()), s


@pytest.mark.parametrize("tid", ["named_members", "oaf_species", "oaf_loci"])
def test_no_ranking_columns(r10, K, tid):
    cols = " ".join(header(r10.TABLES[tid][0](K, {}))).lower()
    assert not re.search(r"\b(tier|score|rank|priority|candidate)\b", cols), cols


def test_template_uses_no_withdrawn_table(r10):
    tpl = (D / "synthesis_template.md").read_text()
    used = set(re.findall(r"\{\{TABLE:([^}]+)\}\}", tpl))
    assert used <= set(r10.TABLES) and not used & {"tier1", "tier2_non_oaf", "sensitivity"}
    assert used == set(SYNTHESIS_TABLES)


def test_status_and_figure_status_tables(r10, K):
    st = r10.t_status(K, {})
    assert "membership freeze" in st and "key table" in st and st.count("phase B") >= 3
    fs = r10.t_figure_build_status(K, {})
    assert fs.startswith("| product |") or "not found" in fs          # read at render time; never typed


def test_named_members_use_selected_model_egg_class_and_no_ga_iix_range(r10, K):
    md = r10.t_named_members(K, {})
    assert "egg RNA evidence (selected model" in header(md)[6]
    t18 = [l for l in rows(md) if l.startswith("| TSOL18 |")][0]
    assert "range" not in t18 and "median" not in t18 and "not an allele" not in t18 and "every isolate" not in t18


def test_oaf_species_counting_rule(r10, K):
    md = r10.t_oaf_species(K, {})
    h = header(md)
    for ln in rows(md):
        c = dict(zip(h, [x.strip() for x in ln.strip("|").split("|")]))
        assert int(c["OAF unit-bearing"]) == int(c["OAF only"]) + int(c["mixed"]), c
        assert int(c["oncA-like unit-bearing"]) == int(c["oncA-like only"]) + int(c["mixed"]), c
    v = K.set_index("name").value
    assert f"| T. solium (WBPS) | {v['oaf_only__tsol_wbps']} | {v['oaf_oncA_mixed__tsol_wbps']} |" in md


def test_named_members_match_member_table(r10, K):
    T = pd.read_csv(GM / "family_member_table.tsv", sep="\t", keep_default_na=False)
    md = r10.t_named_members(K, {})
    assert len(rows(md)) == int((T.corrected_name != "unnamed").sum())
    assert "TSOL18" in md and "TSO45-4B" not in md and "absent" not in md
    t18 = [l for l in rows(md) if l.startswith("| TSOL18 |")][0]
    assert "curated; RNA_supported" in t18 and "spliced_replicated_strong" in t18


def test_old_vs_new_side_output_schema(r10, K):
    side = {}
    md = r10.t_old_new(K, side)
    full = side["old_vs_new"]
    ch = pd.read_csv(OUT / "key_numbers_changes_round0.tsv", sep="\t", dtype=str, keep_default_na=False)
    rm = pd.read_csv(OUT / "key_numbers_removed_round0.tsv", sep="\t", dtype=str, keep_default_na=False)
    assert len(full) == len(ch) + len(rm)
    # columns read by workflow/repo_tools/superseded_banner.py
    assert {"name", "old_value", "value", "definition", "old_source", "source_file"} <= set(full.columns)
    assert f"Keys changed: {len(ch)}; keys removed: {len(rm)}" in md


def test_consistency_open_rows_and_sentences(r10, K):
    C = pd.read_csv(OUT / "consistency_issues.tsv", sep="\t", keep_default_na=False)
    open_ = C[(C.parent_id == "") & C.status.isin(["open_round2", "recorded_not_fixable"])]
    md = r10.t_consistency_open(K, {})
    assert [l.split("|")[1].strip() for l in rows(md)] == list(open_.id)
    for ln in rows(md):
        res = ln.strip("|").split("|")[-1].strip()
        assert res.endswith((".", ";", "?", "!", "(full text in the TSV)")), res


def test_loci_table_uses_accessions_for_peruvian_assemblies(r10, K):
    md = r10.t_loci(K, {})
    assert "GCA_002082475.1" in md and "GCA_002221735.1" in md
    assert not re.search(r"Huancayo|Puno", md)
