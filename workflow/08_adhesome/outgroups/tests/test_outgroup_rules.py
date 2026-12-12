"""Hand-checked tests of the outgroup-layer rules (no network, no heavy compute).

Run: python -m pytest -q workflow/08_adhesome/outgroups/tests
"""
import importlib.util
import sys
from pathlib import Path

sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent
REPO = HERE.parents[3]


def load(name, rel):
    spec = importlib.util.spec_from_file_location(name, REPO / rel)
    m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    return m


fin = load("og_finalize", "workflow/08_adhesome/outgroups/03_finalize.py")
bld = load("og_build", "workflow/08_adhesome/outgroups/01_build_proteomes.py")
cnt = load("og_counts", "workflow/08_adhesome/outgroups/20_pfam_only_counts.py")
hilib = cnt.hilib


# ------------------------------------------------------------ F. hepatica BioProject choice rule
def cand(bp, c, n50):
    return dict(bioproject=bp, busco_C=c, annot_seq_n50_bp=str(n50))


def test_choice_by_completeness():
    best, why = fin.choose_candidate([cand("A", 80.0, 1000), cand("B", 70.0, 10 ** 8)])
    assert best["bioproject"] == "A" and why.startswith("higher compleasm")


def test_choice_tie_broken_by_n50():
    best, why = fin.choose_candidate([cand("A", 80.0, 1000), cand("B", 79.5, 10 ** 8)])   # within 1 point
    assert best["bioproject"] == "B" and "N50" in why


def test_choice_exactly_one_point_is_not_a_tie():
    best, _ = fin.choose_candidate([cand("A", 79.0, 10 ** 8), cand("B", 80.0, 1000)])
    assert best["bioproject"] == "B"


# ------------------------------------------------------------ low-complexity artefact filter
def test_top_residue_fraction():
    assert bld.top_residue("DDDDDDA") == ("D", 6 / 7)
    assert bld.top_residue("ACDEFGHIKL")[1] == 0.1
    poly_d = "M" + "D" * 60 + "Y" * 10            # 61/71 > 0.5 -> removed
    collagen_like = "GPP" * 30                     # Gly 1/3, Pro 2/3 -> 'P' 0.667 > 0.5 -> removed
    normal = "MKTAYIAKQRQISFVKSHFSRQ" * 5
    assert bld.top_residue(poly_d)[1] > bld.LC_MAX_FRACTION
    assert bld.top_residue(collagen_like)[1] > bld.LC_MAX_FRACTION
    assert bld.top_residue(normal)[1] <= bld.LC_MAX_FRACTION


def test_lowcomplexity_filter_on_fixture(tmp_path):
    (tmp_path / "x.longest_isoform.faa").write_text(">x|g1|p1\nMKTAYIAKQRQISFVKSHFSRQ\n>x|g2|p2\nMDDDDDDDDDDDDDDDDDDK\n")
    (tmp_path / "x.gene_map.tsv").write_text("species_tag\tgene_id\ttranscript_id\tprotein_id\tprotein_length\tselected\t"
                                             "terminal_stop_stripped\tinternal_stops\tmap_method\tflags\tsource\n"
                                             "x\tg1\t\tp1\t22\t1\t0\t0\tm\t\ts\nx\tg2\t\tp2\t20\t1\t0\t0\tm\t\ts\n")
    (tmp_path / "x.flagged.tsv").write_text("species_tag\tgene_id\ttranscript_id\tprotein_id\tlength\tissue\taction\n")
    assert bld.lowcomplexity_filter(tmp_path, "x") == 1
    assert (tmp_path / "x.longest_isoform.faa").read_text().count(">") == 1
    assert "gene_excluded_low_complexity" in (tmp_path / "x.flagged.tsv").read_text()
    gm = (tmp_path / "x.gene_map.tsv").read_text().splitlines()
    assert gm[2].split("\t")[5] == "0" and "low_complexity_excluded" in gm[2]
    assert (tmp_path / "x.longest_isoform.unfiltered.faa").read_text().count(">") == 2


# ------------------------------------------------------------ Pfam-only counting rows
def test_config_families_without_pfam_are_listed_not_counted():
    rows, notc = cnt.config_rows()
    counted = {r["family_id"] for r in rows}
    listed = {r["family_id"] for r in notc}
    assert {"taeniid_onco_antigen", "catenin", "selectin", "alpha_catulin"} <= listed
    assert {"claudin", "lectin_ctype", "vwa", "tsp1", "cub", "ldla", "adhesion_gpcr"} <= counted
    assert not counted & listed
    integrin = next(r for r in rows if r["family_id"] == "integrin")
    assert "PF20805" in integrin["expr"] and "PF20806" in integrin["expr"]       # module-08 supplement included


def test_adhesion_gpcr_architecture_rule():
    expr = dict((a, c) for a, _, c in cnt.ARCH)["adhesion_gpcr_7tm2_gps"]
    cl = hilib.parse_expression(expr)
    assert hilib.is_member({"PF00002", "PF01825"}, cl)          # 7tm_2 + GPS
    assert hilib.is_member({"PF00002", "PF16489"}, cl)          # 7tm_2 + GAIN subdomain A
    assert not hilib.is_member({"PF00002"}, cl)                 # secretin-family GPCR without GAIN/GPS
    assert not hilib.is_member({"PF01825", "PF00008"}, cl)      # GPS without 7TM (e.g. polycystin/REJ)


def test_tree_has_19_species_and_balanced_parentheses():
    for nwk in (cnt.NWK, cnt.NWK_ALT):
        assert nwk.count("(") == nwk.count(")") and nwk.endswith(";")
        tips = {t for t in hilib.ALL20 if t != "tsol_gb"}
        for t in tips:
            assert f"({t}," in nwk or f",{t})" in nwk or f",{t}," in nwk, t
        assert "tsol_gb" not in nwk
