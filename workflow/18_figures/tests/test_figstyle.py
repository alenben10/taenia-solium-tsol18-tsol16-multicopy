"""Tests of the figure style module figstyle (figures/style/module_spec.md section 11, plus the lead's brief).

    cd workflow/18_figures && PYTHONDONTWRITEBYTECODE=1 nice -n 10 python -B -m pytest -q -p no:cacheprovider \
        tests/test_figstyle.py
"""
from __future__ import annotations

import csv
import glob
import io
import json
import os
import re
import shutil
import subprocess
import sys
from pathlib import Path

import pytest

HERE = Path(__file__).resolve().parent
FIGDIR = HERE.parent
sys.path.insert(0, str(FIGDIR))
sys.path.insert(0, str(HERE))

import matplotlib  # noqa: E402

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

import figstyle as fs  # noqa: E402
from figstyle import _state, export, numbers as NUM, palette as P, semantics as S, validate as V, wording as W  # noqa

REPO = _state.REPO
CONSISTENCY = REPO / "figures" / "plan" / "consistency_rules.md"
STYLE = REPO / "figures" / "style"


@pytest.fixture(autouse=True)
def _fresh():
    fs.use()
    yield
    plt.close("all")


def rules(findings, level="error"):
    return {f.rule for f in findings if f.level == level}


def clean_figure(height=130):
    """the clean sample: copy-number dots with library markers and a range (GENOTYPE), lettered, no findings"""
    fig, axes = fs.figure(fs.W2, height, cols=2, gutter_mm=10)   # DECLUTTER: >= 8-mm gutters
    a, b = axes
    vals = {"SRR522869": 4.4, "SRR524725": 4.8, "SRR522868": 4.6, "SRR646564": 4.1, "SRR650708": 4.3}
    fs.band(a, 0.6, 1.5, "single-copy band")
    fs.ref_line(a, 1.0, None)
    fs.library_points(a, 0, vals)
    a.set_yscale("log")
    a.set_ylim(0.4, 12)
    fs.text.plain_log_axis(a.yaxis, ticks=[1, 10])          # decades labelled; 2 and 5 are minors
    a.set_xticks([0])
    fs.set_tick_labels(a.xaxis, ["TSOL18"], kind="gene")
    a.tick_params(axis="x", length=0)
    a.set_ylabel("Depth relative to\nsingle-copy depth")
    fs.binomial_row(b, 0, 34, 131, accession="SRR524725", scale=100, show_counts=False)   # no counts in main figures
    b.set_xlim(0, 60)
    b.set_xticks([0, 20, 40, 60])
    b.set_yticks([0])
    b.set_yticklabels([fs.LIBRARY["SRR524725"].platform_label])
    b.set_xlabel("Reads with Y69 (%)")
    fs.key(fig, "GENOTYPE", present=list(vals), ncol=3, short=True)          # <= 5 entries of <= 3 words
    fs.panel_letters([a, b])
    data = pd.DataFrame([dict(library=k, depth_ratio=v) for k, v in vals.items()] + [dict(library="SRR524725", k=34,
                                                                                            n=131)])
    return fig, data


# =============================================================================== module_spec section 11, test 1
def test_use_requires_arial_or_liberation(monkeypatch):
    from matplotlib import font_manager
    keep = [f for f in font_manager.fontManager.ttflist if f.name not in ("Arial", "Liberation Sans")]
    monkeypatch.setattr(font_manager.fontManager, "ttflist", keep)
    with pytest.raises(RuntimeError, match="Liberation Sans"):
        fs.use()
    monkeypatch.undo()
    fs.use()
    assert matplotlib.rcParams["font.sans-serif"][0] in ("Arial", "Liberation Sans")


def test_functions_refuse_before_use():
    _state.STATE["used"] = False
    try:
        with pytest.raises(_state.FigstyleError):
            fs.figure(fs.W1, 60)
    finally:
        fs.use()


# =============================================================================== test 2: registries
def test_every_registry_colour_is_in_the_palette():
    pal = set(P.PALETTE.values())
    for c in S.all_registry_colours():
        assert c in pal or c in P.TINTS, f"{c} is neither in palette.tsv nor a registered tint"
        assert c in P.ALLOWED


def _md_table_rows(section_title):
    txt = CONSISTENCY.read_text()
    sec = txt[txt.index(section_title):]
    out = []
    for ln in sec.splitlines()[1:]:
        if ln.startswith("## ") and out:
            break
        if ln.startswith("|") and not set(ln) <= set("|- "):
            out.append([c.strip() for c in ln.strip("|").split("|")])
    return out


def test_species_registry_follows_consistency_rules():
    rows = [r for r in _md_table_rows("## 1. Species") if r[0].isdigit()]
    assert len(rows) == 28 == len(S.SPECIES_ORDER)
    for r, key in zip(rows, S.SPECIES_ORDER):
        sp = S.SPECIES[key]
        assert sp.full == r[2].strip("*"), (sp.full, r[2])
        assert S.GROUP[sp.group].label == r[1].strip("*")
        genus = sp.full.split()[0]
        assert sp.short == (f"{genus[0]}. {sp.full.split(' ', 1)[1]}" if genus in ("Taenia", "Echinococcus")
                            else sp.full)
    assert [g.label for g in S.GROUP.values()] == ["Taenia", "other Taeniidae", "other cestodes",
                                                   "trematodes and monogeneans", "free-living flatworms",
                                                   "outgroups", "hosts"]
    for word, key in (("Taeniidae", None), ("other cestode", "cestode_other"), ("trematode", "trematode"),
                      ("monogenean", "trematode"), ("free-living", "freeliving"),
                      ("lophotrochozoan outgroup", "outgroup"), ("host", "host")):
        if key is None:
            assert S.group_of(word, tag="tsag").key == "taenia" and S.group_of(word, tag="egra").key == \
                "taeniidae_other"
        else:
            assert S.group_of(word).key == key
    # neutral ramp: Taenia and other Taeniidae ink, then n700, n500, n300, n200, white with a 0.35-pt n700 edge
    # seven distinct steps (STYLE_AMENDMENTS 14, follow-up 2): one swatch and one key entry per group
    assert [g.colour for g in S.GROUP.values()] == [P.INK, P.N700, P.N500, P.N300, P.N200, P.N100, P.WHITE]
    assert len({g.colour for g in S.GROUP.values()}) == 7
    assert all(g.edge == P.N700 and g.edge_lw == 0.35 for g in S.GROUP.values())


def test_library_and_assembly_registry_follows_consistency_rules():
    rows = _md_table_rows("### Genomic libraries")[1:]
    expect = []
    for r in rows:
        labels, runs = r[1], r[2]
        if "," in runs:
            base = labels.rsplit(" ", 1)[0].rsplit(",", 1)[0]
            for i, run in enumerate(x.strip() for x in runs.split(",")):
                expect.append((run, f"Zambian egg library {i + 1}", r[5], r[6]))
        else:
            expect.append((runs, labels, r[5], r[6]))
    assert [e[0] for e in expect] == S.LIBRARY_ORDER
    for run, label, five, three in expect:
        lib = S.LIBRARY[run]
        assert lib.label == label
        assert lib.in_five_interpretable == (five == "yes")
        assert lib.in_three_illumina == (three == "yes")
    assert S.DEPTH_LIBRARIES == ["SRR522869", "SRR524725", "SRR522868", "SRR646564", "SRR650708"]
    assert [a.label for a in S.ASSEMBLY.values()] == ["WBPS19 (PRJNA170813)", "GCA_001870725.1",
                                                      "GCA_002082475.1", "GCA_002221735.1"]
    # GENOTYPE colours of STYLE_GUIDE 4.4; library identity = shape + colour (lead's ruling 2026-12-12: unique
    # shape+colour per library, so that GA IIx and Peruvian paired-end differ in greyscale); fill is free for the
    # method / zero reads: default filled for the five interpretable libraries, open for the other four
    want = {"SRR522869": ("^", P.INK), "SRR524725": ("D", P.OLIVE), "SRR522868": ("v", P.INK),
            "SRR646564": ("o", P.PLUM), "SRR650708": ("s", P.PLUM), "SRR644531": ("^", P.N500),
            "SRR14668031": ("o", P.N500), "SRR14668032": ("s", P.N500), "SRR14668033": ("s", P.N500)}
    for acc, (m, c) in want.items():
        assert (S.LIBRARY[acc].marker, S.LIBRARY[acc].colour) == (m, c), acc
        assert S.LIBRARY[acc].filled == S.LIBRARY[acc].in_five_interpretable, acc
    assert len({(S.LIBRARY[a].marker, S.LIBRARY[a].colour) for a in S.FIVE_INTERPRETABLE}) == 5
    assert S.library_style("SRR650708", filled=False)["markerfacecolor"] == P.WHITE
    assert S.library_style("SRR644531", filled=True)["markerfacecolor"] == P.N500


def test_family_registry_follows_consistency_rules():
    rows = [r for r in _md_table_rows("### Order of types") if r[0].isdigit()]
    assert [r[1] for r in rows] == [f.label for f in S.FAMILY.values()]
    assert S.FAMILY["tso31"].colour == P.TEAL and S.FAMILY["tso31"].needs_direct_label
    assert S.FAMILY["oncb"].colour == P.PLUM and S.FAMILY["oncb"].needs_direct_label
    d = S.divergent("18k")
    assert d.colour == P.tint(P.ORANGE, S.DIVERGENT_TINT) and d.label == "divergent, nearest type 18K"
    assert S.family_of("divergent_18k") == d
    m = S.FAMILY["mixed"]
    assert (m.colour, m.colour2) == (P.BLUE, P.LAVENDER)
    assert S.FAMILY["unassigned"].colour == P.N200 and S.FAMILY["unassigned"].edge == P.N700
    u = S.FAMILY["undecided"]
    assert u.colour == P.WHITE and u.edge == P.INK and u.hatch and u.marker == "D" and not u.filled


def test_stage_and_class_registries():
    lst = re.findall(r"^\d\. (.+?) \(`(.+?)`\)", CONSISTENCY.read_text(), flags=re.M)
    assert [(lab, val) for lab, val in lst] == [(s.label, s.value) for s in S.TSOL_STAGES]
    comp = {r[0].strip("*"): [x.strip() for x in r[1].split(";")] for r in _md_table_rows("### Comparator species")
            if r[0].startswith("*")}
    assert [s.label for s in S.stages("tmul")] == comp["T. multiceps"]
    assert [s.label for s in S.stages("emul")] == comp["E. multilocularis"]
    assert [s.label for s in S.stages("egra")] == comp["E. granulosus"]
    assert [lv.label for lv in S.EGG_EVIDENCE.values()] == [
        "spliced, both libraries, strong", "spliced, both libraries", "spliced, one library", "no spliced read",
        "single exon, not assessable"]
    assert [lv.label for lv in S.MODEL_EVIDENCE.values()] == [
        "RNA-supported", "RNA-supported in part", "contradicted by RNA", "homology only",
        "single exon, not assessable"]
    contra = S.MODEL_EVIDENCE["contradicted_by_RNA"]
    assert contra.colour == P.WHITE and contra.edge == P.INK and contra.hatch      # stands out without a hue
    for scale in ("JUNCTION", "READ_TYPE", "METHOD"):
        for lv in S.SCALES[scale].values():
            assert P.hue_of(lv.colour) is None, f"{scale} {lv.key} uses a hue"
    assert S.level("MODEL_EVIDENCE", "RNA_supported_complete").key == "RNA_supported"
    with pytest.raises(KeyError):
        S.level("JUNCTION", "sideways")


LABEL_COLUMNS = re.compile(
    r"^(family_class(_r1|_incl_same_species|_of_selected_protein)?|count_class|named_type_call(_r1)?|"
    r"nearest_named_type(_r1)?|second_named_type|unit_classes?|named_types?|architecture|subfamily(_hmm|_bestseed)?|"
    r"best_subfamily_hmm|locus_subfamily|old_subfamily|final_groups|cluster_derived_class|types|allowed_types)$")
TYPE_FILES = {"r2_recall_curve.tsv", "r2_recall_pairs.tsv", "recall_simulated_divergence.tsv",
              "recall_vs_identity.tsv", "type18_type16_array_structure.tsv", "type18_type16_copies_by_species.tsv",
              "type18_type16_copies_detail.tsv", "type18_type16_copy_pairs.tsv", "figG_array_synteny_data.tsv"}


def test_family_of_resolves_every_label_of_the_result_tables():
    files = [REPO / "config/frozen/family_membership.tsv", REPO / "results/read_based/family_dosage.tsv",
             REPO / "results/integrated/gene_models/family_member_table.tsv"]
    files += sorted((REPO / "results/antigen_family").glob("*.tsv"))
    files += sorted((REPO / "results/xspecies_expression").glob("*.tsv"))
    files = [f for f in files if f.exists()]
    if not files:
        pytest.skip("result tables not present")
    csv.field_size_limit(10 ** 9)
    bad, n = {}, 0
    for f in files:
        with open(f, newline="") as fh:
            rd = csv.DictReader((ln for ln in fh if not ln.startswith("#")), delimiter="\t")
            rows = list(rd)
        if not rows:
            continue
        for c in rows[0]:
            if not c or not (LABEL_COLUMNS.match(c) or (c == "type" and f.name in TYPE_FILES)):
                continue
            for cell in {r[c] for r in rows}:
                if S.is_null_label(cell) or cell == "anchor":
                    continue
                for lab in (cell.split(";") if ";" in cell else [cell]):    # list-valued cells: their elements
                    if S.is_null_label(lab) or lab.strip() == "anchor":
                        continue
                    n += 1
                    try:
                        cls = S.family_of(lab)
                        assert cls.key in S.FAMILY or cls.divergent_of
                    except KeyError:
                        bad.setdefault(f"{f.name}:{c}", set()).add(lab)
    assert n > 1000
    assert not bad, bad


def test_family_of_examples():
    for lab, key in (("OAF18", "18k"), ("18K", "18k"), ("OAF45W", "45w"), ("45W_d1", "45w"), ("Tso31_d2", "tso31"),
                     ("OAF95", "eg95"), ("OAFhtB", "oncb"), ("oncB", "oncb"), ("oncA_like", "onca"),
                     ("OAFhtA", "onca"), ("OAF_oncA_mixed", "mixed"), ("generic_FN1", "generic"),
                     ("FnIII_ambiguous", "unassigned"), ("MCOR_FAM", "undecided"), ("45W_d2+Tso31", "45w"),
                     ("EG95+oncB", "eg95"), ("OAF_plus_oncA_plus_generic_FnIII", "mixed"),
                     ("oncA-like (separate group)", "onca"), ("divergent_unnamed", "oaf"),
                     ("OAF45W,divergent", "oaf"), ("r0clade:EG95_sensu_stricto", "eg95")):
        assert S.family_of(lab).key == key, lab
    for lab in ("none", "NA", "", "bogus_type", "anchor"):
        with pytest.raises(KeyError):
            S.family_of(lab)


# =============================================================================== test 3: geometry
def test_figure_refuses_bad_sizes():
    with pytest.raises(ValueError):
        fs.figure(100 * fs.MM, 60)
    with pytest.raises(ValueError):
        fs.figure(fs.W2, 217)
    with pytest.raises(ValueError):
        fs.figure(fs.W1, 62)
    fig, axes = fs.figure(fs.W15, 215)
    assert abs(fig.get_figwidth() * 25.4 - 132) < 1e-9


def test_lint_geometry_rule():
    fig, axes = fs.figure(fs.W1, 60)
    fig.set_size_inches(100 / 25.4, 61 / 25.4)
    assert "1 size" in rules(fs.lint(fig))


# =============================================================================== test 4: lint
def _bad(mutate):
    fig, data = clean_figure()
    ax = fig.axes[0]
    mutate(fig, ax)
    return rules(fs.lint(fig, colour_scale="GENOTYPE", data=data))


@pytest.mark.parametrize("mutate, rule", [
    (lambda fig, ax: ax.set_title("A title"), "7 title"),
    (lambda fig, ax: fig.suptitle("A title"), "7 title"),
    (lambda fig, ax: ax.text(0, 3, "small", fontsize=6), "2 font-size"),
    (lambda fig, ax: ax.plot([0, 0.2], [2, 3], alpha=0.5), "6 alpha"),
    (lambda fig, ax: ax.plot([0, 0.2], [2, 3], color="#ff0000"), "5 colour"),
    (lambda fig, ax: ax.plot([0, 0.2], [2, 3], linewidth=0.2), "4 line-width"),
    (lambda fig, ax: ax.plot([0, 0.2], [2, 3], color=fs.ORANGE), "8 scale"),
    (lambda fig, ax: ax.text(-0.3, 8, "absent"), "10 wording"),
    (lambda fig, ax: ax.text(-0.3, 8, "gene_id"), "10 wording"),
    (lambda fig, ax: ax.text(-0.3, 8, "T. solium"), "10 species-italic"),
    (lambda fig, ax: ax.text(-0.3, 8, "n = 17"), "10 typed-number"),
])
def test_lint_catches(mutate, rule):
    assert rule in _bad(mutate)


def test_lint_family_and_genotype_scales_together():
    fig, data = clean_figure()
    fig.axes[1].plot([10, 20], [0.3, 0.3], color=fs.colour("fam.16k"))       # brick next to olive
    found = rules(fs.lint(fig, colour_scale="GENOTYPE", data=data))
    assert "8 scale" in found


def test_lint_clean_sample_passes():
    fig, data = clean_figure()
    errs = [f for f in fs.lint(fig, colour_scale="GENOTYPE", data=data) if f.level == "error"]
    assert not errs, errs


def test_lint_bar_on_log_axis_and_twin():
    fig, axes = fs.figure(fs.W1, 60)
    axes[0].bar([0, 1], [10, 100])
    axes[0].set_yscale("log")
    axes[0].twinx()
    found = rules(fs.lint(fig, check_numbers=False))
    assert "12 bars-axes" in found


# =============================================================================== typed numeric literal (rule E)
def _number_figure(text):
    fig, axes = fs.figure(fs.W1, 60)
    axes[0].text(0.5, 0.5, text)
    return fig


def test_typed_literal_refused_without_a_source():
    fig = _number_figure("42 annotated gene models")
    assert "10 typed-number" in rules(fs.lint(fig, data=pd.DataFrame({"x": [1]})))


def test_typed_literal_explained_by_data_frame_formatting():
    for text, df in (("42 annotated gene models", {"n": [42]}), ("12,356", {"n": [12356]}),
                     ("3.1", {"v": [3.14159]}), ("25%", {"f": [0.25]}), ("−0.25", {"d": [-0.25]}),
                     ("5.36-kb unit", {"bp": [5360]})):
        fig = _number_figure(text)
        assert "10 typed-number" not in rules(fs.lint(fig, data=pd.DataFrame(df))), text
        plt.close(fig)


def test_typed_literal_explained_by_declare_and_numbers_and_patterns():
    fs.declare_number(17, source="test: a scale-bar length")
    fig = _number_figure("17 bp")
    assert "10 typed-number" not in rules(fs.lint(fig, data=pd.DataFrame({"x": [1]})))
    s = fs.numbers.num("genes_tsol_wbps")
    fig = _number_figure(f"{s} gene models")
    assert "10 typed-number" not in rules(fs.lint(fig, data=pd.DataFrame({"x": [1]})))
    for text in ("TSOL18", "TSO45-1A", "18K type", "45W type", "EG95", "Tso31", "FnIII", "GA IIx", "454 Titanium",
                 "HiSeq 2000", "BGISEQ-500", "SRR522869", "GCA_001870725.1", "TsM_000390400", "contig_01408",
                 "AF017788.1", "log2(TPM + 1)", "log10", "H69Y", "WBPS19"):
        fig = _number_figure(text)
        assert "10 typed-number" not in rules(fs.lint(fig, data=pd.DataFrame({"x": [1]}))), text
        plt.close(fig)
    with pytest.raises(_state.FigstyleError):
        fs.declare_number(3, source="")


def test_tick_labels_and_panel_letters_are_not_typed_literals():
    fig, axes = fs.figure(fs.W1, 60)
    axes[0].set_xlim(0, 1234)
    axes[0].set_xticks([0, 617, 1234])
    fs.panel_letters([axes[0]])
    assert "10 typed-number" not in rules(fs.lint(fig, data=pd.DataFrame({"x": [1]})))


# =============================================================================== overlap lint (rule 9)
def test_overlap_lint_finds_overlapping_texts_and_canvas_exit():
    fig, axes = fs.figure(fs.W1, 60)
    axes[0].text(0.5, 0.5, "first label")
    axes[0].text(0.52, 0.5, "second label")
    axes[0].text(1.3, 0.5, "far outside the page on the right", clip_on=False)
    found = [f for f in fs.lint(fig, check_numbers=False) if f.rule == "9 overlap"]
    msgs = " ".join(f.message for f in found)
    assert "overlaps or touches text" in msgs and "leaves the canvas" in msgs


def test_overlap_lint_clean_with_rotated_heads_and_adjacent_axes():
    fig, axes = fs.figure(fs.W2, 70, cols=3)
    norm = fs.seq_norm(0, 5)
    fs.heatmap(axes[0], np.array([[1.0, 2, 3, 4], [0, 1, 2, 3]]), norm=norm, annotate=False,
               row_labels=["tsol", "tsag"], row_kind="species",
               col_labels=["oncosphere", "metacestode", "adult", "egg"])
    for ax in axes[1:]:
        ax.plot([0, 1000], [0, 1000])
        ax.set_xlim(0, 1000)
        ax.set_ylim(0, 1000)
        ax.set_xticks([0, 250, 500, 750, 1000])
    fs.panel_letters(list(axes))
    found = [f for f in fs.lint(fig, check_numbers=False) if f.rule == "9 overlap"]
    assert not found, found


def test_overlap_lint_text_on_marker():
    fig, axes = fs.figure(fs.W1, 60)
    fs.dots(axes[0], [0.5], [0.5])
    axes[0].set_xlim(0, 1)
    axes[0].set_ylim(0, 1)
    axes[0].text(0.5, 0.5, "on the dot", ha="center", va="center")
    assert any("marker" in f.message for f in fs.lint(fig, check_numbers=False) if f.rule == "9 overlap")


# =============================================================================== panel letters (rule I)
def test_panel_letters_with_subfigures_freeze_the_layout():
    fig, _ = fs.figure(fs.W2, 100, rows=0)
    top, bottom = fs.subfigures(fig, 2, 1)
    a, b = top.subplots(1, 2)
    c = bottom.subplots()
    for ax in (a, b, c):
        ax.set_ylabel("Long axis title")
    letters = fs.panel_letters([a, b, c])
    pos = [ax.get_position().bounds for ax in (a, b, c)]
    fig.draw_without_rendering()
    assert [ax.get_position().bounds for ax in (a, b, c)] == pos               # nothing moves after placement
    r = fig.canvas.get_renderer()
    for L, ax in zip(letters, (a, b, c)):
        assert L.get_fontsize() == 12 and L.get_fontweight() in ("bold", 700)
        x_letter = L.get_window_extent(r).x0
        assert abs(x_letter - max(ax.get_tightbbox(r).x0, 0.6 / 25.4 * fig.dpi)) < 2.0
    assert [t.get_text() for t in letters] == ["A", "B", "C"]
    with pytest.raises(_state.FigstyleError):
        fs.panel_letters([a])
    assert "11 letters" not in rules(fs.lint(fig, check_numbers=False))


def test_bmc_profile_lower_case_letters():
    fs.use("bmc")
    fig, axes = fs.figure(fs.W1, 60)
    assert fs.panel_letters([axes[0]])[0].get_text() == "a"


def test_profile_resolution(monkeypatch, tmp_path):
    """explicit argument > FIG_PROFILE > build_config.tsv `profile` > "plos"; bmc gives lower-case letters"""
    monkeypatch.delenv("FIG_PROFILE", raising=False)
    monkeypatch.delenv("FIG_REPO", raising=False)
    fs.use()                                              # default: the repository's build_config.tsv (plos)
    assert fs._state.STATE["profile"] == fs.resolve_profile() == "plos"
    fig, axes = fs.figure(fs.W1, 60)
    assert fs.panel_letters([axes[0]])[0].get_text() == "A"
    monkeypatch.setenv("FIG_PROFILE", "bmc")
    fs.use()
    assert fs._state.STATE["profile"] == "bmc"
    fig, axes = fs.figure(fs.W1, 60)
    assert fs.panel_letters([axes[0]])[0].get_text() == "a"
    fs.use("plos")                                        # an explicit argument wins over the environment
    assert fs._state.STATE["profile"] == "plos"
    monkeypatch.delenv("FIG_PROFILE")
    cfg = tmp_path / "workflow" / "18_figures"
    cfg.mkdir(parents=True)
    (cfg / "build_config.tsv").write_text("key\tvalue\nprofile\telsevier\n", encoding="utf-8")
    monkeypatch.setenv("FIG_REPO", str(tmp_path))
    assert fs.resolve_profile() == "elsevier"
    monkeypatch.setenv("FIG_PROFILE", "nonsense")
    with pytest.raises(KeyError):
        fs.resolve_profile()
    monkeypatch.delenv("FIG_PROFILE")
    monkeypatch.delenv("FIG_REPO")
    fs.use()


# =============================================================================== text: species, genes, numbers
def test_gene_and_protein_names_checked_against_synonym_table():
    if not fs.text.SYNONYM_TABLE.exists():
        pytest.skip("synonym table not present")
    assert "mathit" in fs.gene("TSOL18")
    assert fs.protein("TSOL16A") == "TSOL16A"
    fs.gene("TSO45-1A")
    fs.gene("Tso31")
    with pytest.raises(KeyError, match="nomenclature_synonyms.tsv"):
        fs.gene("TSOL99")
    with pytest.raises(KeyError, match="nomenclature_synonyms.tsv"):
        fs.protein("TSO45-1A")          # a transcript, not a protein


def test_number_formats():
    assert fs.num(12356) == "12,356" and fs.num(-0.25, 2) == "−0.25"
    assert fs.pct(0.25) == "25%" and fs.rng_text(4, 5) == "4–5" and fs.n_label(26) == "n = 26"
    assert fs.kb(5360, 2) == "5.36 kb" and fs.kb(2_500_000) == "2.5 Mb"
    assert fs.species("tsol") == r"$\mathit{T.\,solium}$"
    assert "Hydatigera" in fs.species("htae")


# =============================================================================== wording
WORDING_PASS = ["not detected", "no candidate in 604 kb", "single-copy depth", "absenteeism", "genotype",
                "Mexican genotype A, GA IIx", "unit joined head to tail", "4–5 complete units per haploid genome",
                "about four copies", "predicted secreted", "predicted GPI-anchored", "contradicted by RNA",
                "divergent, nearest type 18K", "TSO45-4B (152 aa)", "0 = not detected", "n = 26", "1 in 4",
                "head-to-tail repeated unit", "tandemly repeated unit", "TM-score difference", "copy",
                "egg RNA evidence class (unique spliced fragments)", "stable bipartition", "bit score (bits)",
                "sequence dosage", "paralogous sequence variant", "probable fragment of the same gene",
                "found only in taeniid gene sets", "undecided by sequence and by predicted structure",
                "homozygous differences between the two sequenced genotypes", "RNA-supported in part"]
WORDING_FAIL = ["absent", "Absence of TSOL18", "adhesome", "p = 0.01", "q < 0.05", "z = 2", "significant",
                "tandem array", "a single array", "fixed differences", "isolate", "population", "restricted to",
                "specific to Taenia", "Taeniidae-specific", "TSO45-4B", "N = 5", "5 copies", "L050", "SG001",
                "OG0000011", "gene_id", "Mexico genotype A", "Huancayo", "Hym. microstoma", "H. microstoma",
                "surface", "secreted", "restored model", "egg-expressed", "paralogue", "allele", "pseudogene",
                "subfamily", "supported clade", "2 of 3 arrays", "pre-specified", "E-value", "TAF",
                "antigen family", "OAFhtA", "18-kDa type", "42 genes", "members", "coverage ratio", "duplicated",
                "gene copies", "data.tsv", "HMMER", "4–6.5 copies", "30x", "TSOL16 tandem copies", "signal peptide",
                "18K clade", "wrong_exon_boundaries", "**", "only TSOL18 is expressed in eggs",
                "draft of 2024"]


@pytest.mark.parametrize("text", WORDING_PASS)
def test_wording_allows(text):
    assert W.check_text(text) == []


@pytest.mark.parametrize("text", WORDING_FAIL)
def test_wording_refuses(text):
    assert W.check_text(text), text


def test_wording_contexts_and_species():
    assert not W.check_text("activated oncospheres", species="egra")
    assert not W.check_text("activated oncospheres", species="emul")
    assert W.check_text("activated oncospheres", species="tmul")
    assert W.check_text("activated oncospheres", species="tsol")
    assert W.check_text("enriched in oncospheres", species="egra") and not W.check_text("enriched", species="tmul")
    assert not W.check_text("not seen in 0/13", context="legend")
    assert not W.check_text("L050", context="table")
    # supplementary figures: an internal ID only if the same-numbered supplementary table uses it (allow-list file)
    assert W.check_text("L050", main_figure=False)
    assert not W.check_text("L050", main_figure=False, allowed_ids={"L050"})
    assert W.check_text("p = 0.01", context="table") and W.check_text("p = 0.01", context="legend")
    assert W.check_text("candidate member", species="mcor")
    assert not W.check_text("predicted signal peptide", context="legend")
    with pytest.raises(ValueError):
        W.check_text("x", context="caption")
    with open(W.TSV, newline="") as fh:
        assert next(csv.reader(fh, delimiter="\t"))[:3] == ["regex", "hint", "scope"]


# =============================================================================== numbers
@pytest.fixture
def number_tables(tmp_path, monkeypatch):
    a = tmp_path / "a.tsv"
    b = tmp_path / "b.tsv"
    a.write_text("name\tvalue\tstatus\nn_genes\t12356\tok\nshared\t5\tok\nconflict\t1\tok\npending\t3\tpending\n"
                 "frac\t0.255\tok\nword\tabc\tok\n")
    b.write_text("name\tvalue\nshared\t5\nconflict\t2\n")
    cfg = tmp_path / "numbers_tables.tsv"
    cfg.write_text(f"path\tname_col\tvalue_col\tstatus_col\n{a}\tname\tvalue\tstatus\n{b}\tname\tvalue\t\n")
    monkeypatch.setattr(NUM, "CONFIG", cfg)
    NUM.reset()
    yield
    NUM.reset()


def test_numbers_value_num_used(number_tables):
    assert NUM.value("n_genes") == 12356 and NUM.num("n_genes") == "12,356"
    assert NUM.num("frac", decimals=2) == "0.26" and NUM.value("shared") == 5
    assert NUM.value("word") == "abc"
    assert NUM.used() == {"n_genes": 12356, "frac": 0.255, "shared": 5, "word": "abc"}
    with pytest.raises(TypeError):
        NUM.num("n_genes", 2)                   # decimals is keyword-only


@pytest.mark.parametrize("key, why", [("absent_key", "none of the tables"), ("pending", "status"),
                                      ("conflict", "differs")])
def test_numbers_refused(number_tables, key, why):
    with pytest.raises(NUM.NumberError, match=why):
        NUM.value(key)
    assert issubclass(NUM.NumberError, KeyError)


def test_numbers_stale(number_tables):
    NUM.value("n_genes")
    assert NUM.stale({"n_genes": 12356}) == []
    assert NUM.stale({"n_genes": 12000}) and NUM.stale({"absent_key": 1})


# =============================================================================== tree (rule J)
NEWICK = "(((a:0.1,b:0.1):0.2,(c:0.1,d:0.1):0.2):0.3,((e:0.1,f:0.1):0.1,g:0.2):0.3);"


def _tree():
    from Bio import Phylo
    return Phylo.read(io.StringIO(NEWICK), "newick")


def test_collapsed_tree_refuses_unstable_clade():
    fig, axes = fs.figure(fs.W1, 60)
    stable = {frozenset("ab"), frozenset("cd"), frozenset("ef")}
    ok = [fs.CladeSpec("18K type", "18k", frozenset("ab")), fs.CladeSpec("16K type", "16k", frozenset("cd"))]
    res = fs.collapsed_tree(axes[0], _tree(), clades=ok, stable_splits=stable,
                            tip_group={t: "taenia" for t in "abcdefg"})
    assert set(res["n"]) == {"18K type", "16K type"} and res["n"]["18K type"] == 2
    fig2, axes2 = fs.figure(fs.W1, 60)
    with pytest.raises(ValueError, match="not a stable bipartition"):
        fs.collapsed_tree(axes2[0], _tree(), clades=[fs.CladeSpec("x", "oaf", frozenset("abc"))],
                          stable_splits=stable)


# =============================================================================== test 5: save
def test_save_writes_files_with_fonts_sizes_and_tiff(tmp_path):
    # module_spec test 5 names 170.0 x 128.0 mm; 128 mm breaks the 5-mm height rule (STYLE_GUIDE 2.1, lint rule 1),
    # so the test uses 130 mm (figures/DEVIATIONS.md)
    fig, data = clean_figure(height=130)
    paths = fs.save(fig, "FigS1", data=data, outdir=tmp_path, colour_scale="GENOTYPE", inputs=[])
    pdf = Path(paths["pdf"])
    w, h, n = V.pdf_page_mm(pdf)
    assert (round(w, 1), round(h, 1), n) == (170.0, 130.0, 1)
    fonts = V.pdf_fonts(pdf)
    assert fonts and all(f["emb"] == "yes" and f["type"] in ("CID TrueType", "TrueType") for f in fonts)
    assert all("LiberationSans" in f["name"] or "Arial" in f["name"] for f in fonts)
    assert set(round(s, 2) for s in V.pdf_font_sizes(pdf)) == {8.0, 12.0}
    assert not V.pdf_alpha_below_one(pdf)
    assert b"CreationDate" not in pdf.read_bytes()
    from PIL import Image
    im = Image.open(paths["tif"])
    assert im.mode == "RGB" and im.info["compression"] == "tiff_lzw" and im.width == 4015
    assert float(im.info["dpi"][0]) == 600
    svg = Path(paths["svg"]).read_text()
    assert "<text" in svg                                        # text stays text
    rec = json.loads(Path(paths["lint"]).read_text())
    assert rec["n_errors"] == 0 and rec["numbers"] == {} and rec["font_sizes"] == [8.0, 12.0]
    assert sorted(p.name for p in tmp_path.iterdir()) == ["FigS1.lint.json", "FigS1.pdf", "FigS1.png", "FigS1.svg",
                                                         "FigS1.tif", "FigS1_data.tsv", "previews"]
    assert sorted(p.name for p in (tmp_path / "previews").iterdir()) == [
        "FigS1.deutan.png", "FigS1.grey.png", "FigS1.protan.png"]


def test_save_strict_and_lenient(tmp_path):
    fig, data = clean_figure()
    fig.axes[0].text(0, 3, "absent")
    with pytest.raises(export.LintError):
        fs.save(fig, "Fig9", data=data, outdir=tmp_path, colour_scale="GENOTYPE", inputs=[])
    assert not list(tmp_path.iterdir())                          # nothing written on a strict failure
    fig, data = clean_figure()
    fig.axes[0].text(0, 3, "absent")
    p = fs.save(fig, "Fig9", data=data, outdir=tmp_path, colour_scale="GENOTYPE", strict=False, inputs=[])
    rec = json.loads(Path(p["lint"]).read_text())
    assert rec["n_errors"] >= 1 and any(f["rule"] == "10 wording" for f in rec["findings"])
    with pytest.raises(TypeError):
        fs.save(fig, "Fig9", data=data)                          # outdir is required


def test_save_records_key_numbers(tmp_path):
    fig, axes = fs.figure(fs.W1, 60)
    axes[0].text(0.1, 0.5, fs.numbers.num("genes_tsol_wbps") + " gene models")
    p = fs.save(fig, "Fig8", data=pd.DataFrame({"x": [1]}), outdir=tmp_path, inputs=[])
    rec = json.loads(Path(p["lint"]).read_text())
    assert rec["numbers"] == {"genes_tsol_wbps": fs.numbers.value("genes_tsol_wbps")}


# =============================================================================== validate (rule G)
LINE = re.compile(r"^(Fig(S)?\d+)\t[a-z-]+\t(PASS|FAIL|SKIP)\t.*$")


def _validate(argv, capsys):
    rc = V.main([str(a) for a in argv])
    out = capsys.readouterr().out
    return rc, out.splitlines()


def test_validate_on_demo_outputs(tmp_path, capsys):
    import demo_sample2
    fig, df = demo_sample2.build_single()
    fs.save(fig, "FigS902", data=df, outdir=tmp_path, colour_scale="GENOTYPE", inputs=[])
    rc, lines = _validate([tmp_path], capsys)
    assert rc == 0, "\n".join(lines)
    body = lines[:-1]
    assert body and all(LINE.match(ln) for ln in body), body
    assert {ln.split("\t")[1] for ln in body} == {"lint", "page-size", "fonts", "font-sizes", "raster", "alpha",
                                                  "tiff", "file-size", "names", "wording", "numbers", "data-table",
                                                  "min-font", "collisions"}
    assert not any(re.search(r"\b(FAIL|FAILED|ERROR)\b", ln) for ln in lines)
    assert (tmp_path / "validate_report.tsv").exists()
    # a stray preview in the delivery directory breaks check 8; a changed key number is STALE NUMBER
    shutil.copy(tmp_path / "FigS902.png", tmp_path / "FigS902.grey.png")
    lj = tmp_path / "FigS902.lint.json"
    rec = json.loads(lj.read_text())
    rec["numbers"] = {"genes_tsol_wbps": -1}
    lj.write_text(json.dumps(rec))
    rc, lines = _validate([tmp_path], capsys)
    assert rc == 1
    assert any(ln.startswith("FigS902\tnames\tFAIL\t") and "stray file" in ln for ln in lines)
    assert any(ln.startswith("FigS902\tnumbers\tFAIL\tSTALE NUMBER") for ln in lines)


def test_validate_empty_dir_and_unrendered_manifest(tmp_path, capsys):
    rc, lines = _validate([tmp_path], capsys)
    assert rc == 0 and "0 figure(s)" in lines[-1]
    man = tmp_path / "figures.tsv"
    man.write_text("figure_id\tscript\twidth_class\theight_mm\tcolour_scale\tallow_raster\tinputs\n"
                   "Fig7\tfig7.py\tW2\t150\tFAMILY\t0\t\n")
    rc, lines = _validate([tmp_path, "--manifest", man], capsys)
    assert rc == 0
    assert lines[0].startswith("Fig7\trendered\tSKIP\tnot rendered")
    assert not re.search(r"\b(FAIL|ERROR)\b", lines[0])


def test_validate_runs_as_module(tmp_path):
    env = dict(os.environ, PYTHONDONTWRITEBYTECODE="1")
    r = subprocess.run([sys.executable, "-B", "-m", "figstyle.validate", str(tmp_path)], cwd=FIGDIR, env=env,
                       capture_output=True, text=True, timeout=120)
    assert r.returncode == 0, r.stderr


# =============================================================================== test 6: palette
def _dataviz_scripts():
    env = os.environ.get("FIGSTYLE_DATAVIZ_SCRIPTS")
    cands = ([Path(env)] if env else []) + [Path(p) for p in
                                            glob.glob("/tmp/claude-*/bundled-skills/*/*/dataviz/scripts")]
    return next((c for c in cands if (c / "validate_palette.py").exists()), None)


def test_palette_copy_and_build_palette_reproduces_validation(tmp_path):
    assert (_state.DATA / "palette.tsv").read_bytes() == (STYLE / "palette.tsv").read_bytes()
    scripts = _dataviz_scripts()
    if scripts is None:
        pytest.skip("dataviz skill scripts (validate_palette.py) not found; set FIGSTYLE_DATAVIZ_SCRIPTS to rerun "
                    "build_palette.py; the palette copy was checked byte for byte")
    shutil.copy(STYLE / "build_palette.py", tmp_path)            # writes next to itself: run a copy, never in style/
    env = dict(os.environ, PYTHONDONTWRITEBYTECODE="1")
    r = subprocess.run([sys.executable, "-B", str(tmp_path / "build_palette.py"), str(scripts)], cwd=tmp_path,
                       env=env, capture_output=True, text=True, timeout=600)
    assert r.returncode == 0, r.stderr[-2000:]
    assert (tmp_path / "palette_validation.txt").read_bytes() == (STYLE / "palette_validation.txt").read_bytes()
    assert (tmp_path / "palette.tsv").read_bytes() == (STYLE / "palette.tsv").read_bytes()


def test_colour_maps_and_tints():
    assert P.SEQ_BLUE(0.0)[:3] == pytest.approx(matplotlib.colors.to_rgb("#f1f5fc"), abs=1 / 255)
    t = P.tint(P.BLUE)
    assert t == "#c7d7ef" and t in P.ALLOWED          # = tint25.blue of palette.tsv
    with pytest.raises(KeyError):
        P.tint("#123456")
    n = P.div_norm(2.0)
    assert (n.vmin, n.vmax) == (-2.0, 2.0)
    assert P.text_on(P.BLUE) == P.WHITE and P.text_on(P.N300) == P.INK


# =============================================================================== WP-STYLE: amended rules
# One failing and one passing case per rule of figures/STYLE_AMENDMENTS.md (lint ids in brackets).

def _rules_of(fig, level="error", **kw):
    kw.setdefault("check_numbers", False)
    return rules(fs.lint(fig, **kw), level)


def _ink(style, dpi=2400):
    f = plt.figure(figsize=(0.3, 0.3), dpi=dpi)
    a = f.add_axes([0, 0, 1, 1])
    a.set_axis_off()
    a.set_xlim(-1, 1)
    a.set_ylim(-1, 1)
    st = dict(style)
    st.update(markerfacecolor="#000000" if st["markerfacecolor"] != P.WHITE else P.WHITE,
              markeredgecolor=P.WHITE if st["markerfacecolor"] != P.WHITE else "#000000")
    a.plot([0], [0], **{k: v for k, v in st.items() if k != "color"})
    f.canvas.draw()
    x = np.asarray(f.canvas.buffer_rgba())[..., 0].astype(float)
    plt.close(f)
    return ((255 - x) / 255).sum()


def test_marker_ink_equal_within_5_percent():
    """A-001: the five library marks carry the ink of the circle (filled, and open), +-5 %"""
    for filled in (True, False):
        ref = _ink(S.library_style("SRR646564", filled=filled))            # circle
        for acc in ("SRR522869", "SRR524725", "SRR522868", "SRR650708"):    # up, diamond, down, square
            r = _ink(S.library_style(acc, filled=filled)) / ref
            assert 0.95 <= r <= 1.05, (acc, filled, round(r, 3))
    # the old nominal sizes fail the same test (triangles about half the ink)
    st = S.library_style("SRR522869")
    st["markersize"] = fs.MS
    assert _ink(st) / _ink(S.library_style("SRR646564")) < 0.6


def test_marker_shape_lint():
    fig, axes = fs.figure(fs.W1, 60)
    axes[0].plot([0.5], [0.5], marker="^", markersize=fs.MS, linestyle="none", color=fs.INK)
    assert "4 marker-shape" in _rules_of(fig, raster=False)
    fig, axes = fs.figure(fs.W1, 60)
    fs.dots(axes[0], [0.5], [0.5], marker="^")
    fs.library_points(axes[0], 0.2, {"SRR522869": 0.3, "SRR524725": 0.4})
    assert "4 marker-shape" not in _rules_of(fig, raster=False)


def test_column_heads_pitch_and_bracket_heads():
    fig, axes = fs.figure(fs.W2, 80)
    ax = axes[0]
    ax.set_xlim(0, 40)
    with pytest.raises(_state.FigstyleError, match="5.1"):
        fs.column_heads(ax, np.arange(40) + 0.5, [f"long column head {i}" for i in range(40)])
    hs = fs.bracket_heads(ax, [(0, 20, "sequences and gene sets"), (20, 40, "reads")])
    assert all(t.get_rotation() == 0 for t in hs)
    fig, axes = fs.figure(fs.W2, 80)
    ax = axes[0]
    ax.set_xlim(0, 8)
    heads = fs.column_heads(ax, np.arange(8) + 0.5, [f"long column head {i}" for i in range(8)])
    assert all(t.get_rotation() == 45 and t.get_ha() == "left" for t in heads)          # pitch about 20 mm
    short = fs.column_heads(ax, np.arange(8) + 0.5, list("ABCDEFGH"), top=False)
    assert all(t.get_rotation() == 0 for t in short)                                  # fits: horizontal


def test_rotated_heads_lint_pitch_and_direction():
    fig, axes = fs.figure(fs.W2, 70)
    fs.heatmap(axes[0], np.ones((2, 60)), norm=fs.seq_norm(0, 2), annotate=False,
               col_labels=[f"head {i}" for i in range(60)])
    assert "9 rotated-heads" in _rules_of(fig, raster=False)
    fig, axes = fs.figure(fs.W2, 70)
    axes[0].text(0.5, 0.5, "downward", rotation=-45)
    assert "9 rotated-heads" in _rules_of(fig, raster=False)
    fig, axes = fs.figure(fs.W2, 70)
    fs.heatmap(axes[0], np.ones((2, 6)), norm=fs.seq_norm(0, 2), annotate=False,
               col_labels=[f"head {i}" for i in range(6)])
    assert "9 rotated-heads" not in _rules_of(fig, raster=False)


def test_text_on_by_wcag_and_contrast_lint():
    """A-003: white only where WCAG contrast >= 4.2 (seq_blue anchor 5 upward), ink otherwise"""
    assert [P.text_on(c) for c in P.SEQ_ANCHORS] == [P.INK] * 5 + [P.WHITE] * 5
    assert P.text_on(P.ORANGE) == P.INK and P.text_on(P.BLUE) == P.WHITE and P.text_on(P.TEAL) == P.INK
    fig, axes = fs.figure(fs.W1, 60)
    ax = axes[0]
    ax.add_patch(matplotlib.patches.Rectangle((0.2, 0.3), 0.6, 0.4, facecolor=P.SEQ_ANCHORS[4], linewidth=0))
    ax.text(0.5, 0.5, "11", ha="center", va="center", color=P.WHITE)
    ax.set_axis_off()
    assert "9 text-contrast" in _rules_of(fig)
    fig, axes = fs.figure(fs.W1, 60)
    ax = axes[0]
    ax.add_patch(matplotlib.patches.Rectangle((0.2, 0.3), 0.6, 0.4, facecolor=P.SEQ_ANCHORS[4], linewidth=0))
    ax.text(0.5, 0.5, "11", ha="center", va="center", color=P.text_on(P.SEQ_ANCHORS[4]))
    ax.set_axis_off()
    assert not {"9 text-contrast", "9 raster-ink"} & _rules_of(fig)


def _locus(height=150, n=5, ymax=7.0, divergent=False, key=False):
    fig, _ = fs.figure(fs.W2, height, rows=0)
    loc = fs.LocusFigure(fig, 0, 10_000)
    x = np.arange(0, 10_000, 500)
    for acc in fs.semantics.DEPTH_LIBRARIES[:n]:
        loc.depth(acc, x, np.full(len(x), 3.0), ymax=ymax)
    fam = "divergent_18k" if divergent else "18k"
    loc.genes([fs.GeneModel("TSOL18", fam, "+", ((2000, 2400), (2900, 3300)))])
    axes = loc.finish()
    if key:
        fs.legend(fig, loc.gene_handles)
    fs.panel_letters([axes[0]])
    return fig, loc, axes


def test_depth_rows_outside_labels_ticks_and_height():
    fig, loc, axes = _locus(height=150)
    lab = [t for t in axes[0].texts if getattr(t, "_fs_row_label", False)][0]
    fig.draw_without_rendering()
    r = fig.canvas.get_renderer()
    assert lab.get_window_extent(r).x0 >= axes[0].get_window_extent(r).x1           # outside the row
    assert list(axes[0].get_yticks()) == [0, 2, 4, 6]
    assert fs.LocusFigure.depth_ticks(9) == [0, 4, 8]
    assert "13 min-size" not in _rules_of(fig, raster=False)
    fig, loc, axes = _locus(height=60)                                                # rows of about 7 mm
    assert "13 min-size" in _rules_of(fig, raster=False)


def test_gene_rows_exon_glyph_and_divergent_key():
    fig, loc, axes = _locus(divergent=True)
    assert "8 key-missing" in _rules_of(fig, raster=False)
    fig, loc, axes = _locus(divergent=True, key=True)
    assert "8 key-missing" not in _rules_of(fig, raster=False)
    gax = axes[-1]
    assert sum(isinstance(p, matplotlib.patches.Rectangle) for p in gax.patches) >= 2   # two exon boxes
    assert any(len(ln.get_xdata()) == 2 for ln in gax.lines)                          # the intron line


def test_splice_arcs_capped_zero_flat_and_model_styles():
    fig, axes = fs.figure(fs.W2, 80)
    gs = fs.GeneStructure(axes[0], 0, 3000)
    m = fs.GeneModel("TSOL18", "18k", "+", ((100, 400), (900, 1200), (2600, 2900)))
    gs.model(m, 0, style="supported", row_label="curated")
    gs.model(m, -1, style="rival", row_label="WBPS19")
    with pytest.raises(ValueError):
        gs.model(m, -2, style="evidence")
    gs.splice_arcs([(400, 900, 3264), (400, 2600, 0), (1200, 2600, 12)], 0)
    axes[0].set_ylim(-2, 1.5)
    fig.draw_without_rendering()
    from matplotlib.patches import PathPatch
    arcs = [p for p in axes[0].patches if isinstance(p, PathPatch)]
    assert len(arcs) == 2                                         # the zero-read junction is not an arc
    flat = [ln for ln in axes[0].lines if ln.get_linestyle() not in ("-", "None") and len(ln.get_xdata()) == 4]
    assert len(flat) == 1
    for p in arcs:
        ext = p.get_path().transformed(p.get_transform()).get_extents()
        assert ext.height / fig.dpi * 25.4 <= 9.0 + 3.0 / 2 + 0.6     # apex <= 9 mm above the exon top
    fig2, axes2 = fs.figure(fs.W2, 80)
    gs2 = fs.GeneStructure(axes2[0], 0, 3000)
    gs2.splice_arcs([(400, 900, 5)], 0, height_pt=40)
    assert "13 min-size" in _rules_of(fig2, raster=False)


def test_junction_panel_heading_and_stubs():
    fig, _ = fs.figure(fs.W2, 120, rows=0)
    loc = fs.LocusFigure(fig, 0, 20_000)
    loc.depth("SRR646564", np.arange(0, 20_000, 1000), np.ones(20))
    loc.junctions([(2000, 8000, "5.29 (3.64–8.01)", "head_to_tail"), (9000, None, "contig_05397\n0.64", "other_contig")])
    loc.finish()
    assert "10 junction-heading" in _rules_of(fig, raster=False)
    fig, _ = fs.figure(fs.W2, 120, rows=0)
    loc = fs.LocusFigure(fig, 0, 20_000)
    loc.depth("SRR646564", np.arange(0, 20_000, 1000), np.ones(20))
    jax = loc.junctions([(2000, 8000, "5.29", "head_to_tail"), (9000, None, "contig_05397", "other_contig")],
                        heading="Junction copies per\nhaploid genome (95% interval)")
    loc.finish()
    assert "10 junction-heading" not in _rules_of(fig, raster=False)
    stubs = [ln for ln in jax.lines if len(ln.get_xdata()) == 2 and ln.get_xdata()[0] == ln.get_xdata()[1]]
    assert len(stubs) == 1                                         # vertical stub, no diagonal leader


def test_array_plot_loci_never_hairlines_and_reversed_arrow():
    fig, axes = fs.figure(fs.W2, 60)
    rows = [fs.ArrayRow("tmul", "LG1", 0, 2_000_000, anchors=(10_000, 1_500_000), loci=((700_000, 700_300, "18k"),)),
            fs.ArrayRow("hmic", "chromosome 2", 0, 2_000_000, reversed=True, anchors=(20_000,))]
    fs.array_plot(axes[0], rows, [], scale_bar_bp=500_000)
    bars = [ln for ln in axes[0].lines if getattr(ln, "_fs_locus_bar", False)]
    assert bars and all(ln.get_linewidth() >= 0.75 for ln in bars)
    arrows = [t for t in axes[0].texts if t.get_text() == "←"]
    assert len(arrows) == 1 and isinstance(fs.reversed_handle().get_label(), str)


def test_colour_scale_registry_and_lint():
    fig, axes = fs.figure(fs.W2, 80, cols=2)
    sc = fs.scale(fig, "Mean TPM", 0, 100)
    assert fs.scale(fig, "Mean TPM", 0, 100) is sc
    with pytest.raises(_state.FigstyleError, match="one colour scale"):
        fs.scale(fig, "Mean TPM", 0, 50)
    fs.heatmap(axes[0], np.full((3, 6), 10.0), norm=sc, annotate=False)
    fs.heatmap(axes[1], np.full((3, 6), 20.0), norm=sc, annotate=False)
    cax = sc.colourbar(fig, axes[1], ticks=[0, 50, 100])
    assert not cax.yaxis.label.get_text() and any(getattr(t, "_fs_cb_title", False) for t in cax.texts)
    with pytest.raises(_state.FigstyleError):
        sc.colourbar(fig, axes[1], ticks=[0, 50, 100])
    assert "8 colour-scale" not in _rules_of(fig, raster=False)
    fig, axes = fs.figure(fs.W2, 80, cols=2)
    fs.heatmap(axes[0], np.ones((3, 6)), norm=fs.seq_norm(0, 10), quantity="Mean TPM", annotate=False)
    fs.heatmap(axes[1], np.ones((3, 6)), norm=fs.seq_norm(0, 5), quantity="Mean TPM", annotate=False)
    fs.colourbar(fig, axes[1], cmap="seq_blue", norm=fs.seq_norm(0, 5), label="Mean TPM", ticks=[0, 5], orient="h")
    found = [f for f in fs.lint(fig, check_numbers=False, raster=False) if f.rule == "8 colour-scale"]
    msgs = " ".join(f.message for f in found)
    assert "different colour scales" in msgs and "vertical" in msgs


def test_heatmap_minimum_cells_and_wrap():
    fig, axes = fs.figure(fs.W2, 60)
    fs.heatmap(axes[0], np.ones((4, 120)), norm=fs.seq_norm(0, 2), annotate=False)
    assert "13 min-size" in _rules_of(fig, raster=False)
    fig, axes = fs.figure(fs.W2, 100)
    fs.heatmap(axes[0], np.ones((4, 120)), norm=fs.seq_norm(0, 2), annotate=False, wrap=40)
    assert "13 min-size" not in _rules_of(fig, raster=False)


def test_density_one_hexagon_size():
    x, y = fs.RNG().normal(size=(2, 2000))
    fig, axes = fs.figure(fs.W1, 85)
    fs.density(axes[0], x, y, gridsize=12)
    assert "14 hexagon" in _rules_of(fig, raster=False)
    fig, axes = fs.figure(fs.W1, 85)
    pc = fs.density(axes[0], x, y)
    assert "14 hexagon" not in _rules_of(fig, raster=False) and pc._fs_density[1] == fs.HEX_MM


def test_key_inside_axes_and_key_handles():
    fig, axes = fs.figure(fs.W1, 85)
    fs.dots(axes[0], [0.2, 0.8], [0.2, 0.8])
    axes[0].legend(handles=fs.key_handles("METHOD"), loc="center")
    assert "8 key-inside" in _rules_of(fig, raster=False)
    fig, axes = fs.figure(fs.W1, 85)
    fs.dots(axes[0], [0.2, 0.8], [0.2, 0.8], marker="D", filled=False)
    fs.legend(fig, [matplotlib.lines.Line2D([], [], label="excluded", **S.FAMILY["undecided"].marker_kw()),
                    matplotlib.lines.Line2D([], [], label="kept", linestyle="none", marker="D", markersize=3.6,
                                            markerfacecolor=fs.N500, markeredgecolor=fs.WHITE)])
    found = rules(fs.lint(fig, check_numbers=False, raster=False))
    assert "8 key-handles" in found and "8 key-inside" not in found            # A-094: filled diamond not drawn
    fig, axes = fs.figure(fs.W1, 85)
    fs.library_points(axes[0], 0, {"SRR522869": 1.0, "SRR646564": 1.2})
    fs.key(fig, "GENOTYPE", present=["SRR522869", "SRR646564"])
    assert not {"8 key-handles", "8 key-inside"} & _rules_of(fig, raster=False)


def test_key_position_below_or_right():
    fig, axes = fs.figure(fs.W1, 85)
    fs.dots(axes[0], [0.5], [0.5])
    fs.key(fig, "METHOD", present=["depth"], where="upper center")
    assert "8 key-position" in _rules_of(fig, raster=False)


def test_family_key_one_entry_per_colour():
    labs = [h.get_label() for h in fs.key_handles("FAMILY", present=["45w", "tso31", "eg95", "oncb", "onca"])]
    assert labs == ["45W/Tso31 type", "EG95/oncB type", "oncA-like FnIII group"]


def test_direct_line_labels_spread_and_limit():
    fig, axes = fs.figure(fs.W1, 85)
    ax = axes[0]
    x = np.linspace(0, 10, 11)
    ends = {}
    for i, lab in enumerate(["18K type", "16K type", "oncA-like", "other genes", "all OAF loci"]):
        ax.plot(x, x * 0.1 + i * 0.01)
        ends[lab] = 1.0 + i * 0.01
    ax.set_xlim(0, 10)
    ax.set_ylim(0, 1.2)
    fs.direct_line_labels(ax, 10, ends)
    fs.compact(ax, reason="test")
    assert not {"9 overlap", "9 raster-text"} & _rules_of(fig)
    with pytest.raises(ValueError):
        fs.direct_line_labels(ax, 10, {str(i): i for i in range(6)})


def test_unlettered_subplot_warning():
    fig, axes = fs.figure(fs.W2, 80, cols=2)
    ins = axes[0].inset_axes([0.6, 0.6, 0.35, 0.35])
    ins.plot([0, 1], [0, 1])
    fs.panel_letters(list(axes))
    assert "11 letters" in rules(fs.lint(fig, check_numbers=False, raster=False), "warning")
    fig, axes = fs.figure(fs.W2, 80, cols=2)
    ins = axes[0].inset_axes([0.6, 0.6, 0.35, 0.35])
    ins.plot([0, 1], [0, 1])
    fs.panel_letters([axes[0], ins, axes[1]])
    assert "11 letters" not in rules(fs.lint(fig, check_numbers=False, raster=False), "warning")


def test_line_spacing_default_and_lint():
    fig, axes = fs.figure(fs.W1, 60)
    t = axes[0].text(0.1, 0.5, "two\nlines")
    assert t._linespacing == 1.05
    assert "2 line-spacing" not in _rules_of(fig, raster=False)
    t.set_linespacing(0.9)
    assert "2 line-spacing" in _rules_of(fig, raster=False)


def test_capitals_rule():
    fig, axes = fs.figure(fs.W1, 85)
    axes[0].set_xlabel("completeness (%)")
    fs.legend(fig, [matplotlib.lines.Line2D([], [], color=fs.INK, label="Other genes")])
    axes[0].plot([0, 1], [0, 1])
    found = [f for f in fs.lint(fig, check_numbers=False, raster=False) if f.rule == "10 capitals"]
    assert len(found) == 2
    fig, axes = fs.figure(fs.W1, 85)
    axes[0].set_xlabel("BUSCO completeness (%)")
    axes[0].plot([0, 1], [0, 1])
    fs.legend(fig, [matplotlib.lines.Line2D([], [], color=fs.INK, label="other genes"),
                    matplotlib.lines.Line2D([], [], color=fs.INK, label="Mexican genotype A, GA IIx"),
                    matplotlib.lines.Line2D([], [], color=fs.INK, label="TSOL18 unit")])
    assert "10 capitals" not in _rules_of(fig, raster=False)


def test_head_statement_warning():
    fig, axes = fs.figure(fs.W1, 60)
    axes[0].text(0.1, 0.5, "45W/Tso31 array shared among Taenia species".replace("Taenia", "taeniid"),
                 fontweight="bold")
    assert "10 head-statement" in rules(fs.lint(fig, check_numbers=False, raster=False), "warning")
    fig, axes = fs.figure(fs.W1, 60)
    axes[0].text(0.1, 0.5, "45W/Tso31 array", fontweight="bold")
    assert "10 head-statement" not in rules(fs.lint(fig, check_numbers=False, raster=False), "warning")


@pytest.mark.parametrize("text", ["round-2 model", "membership freeze 1", "frozen rule", "module 12", "registry marks",
                                  "read team", "plotted-data table", "test draft", "SG001", "L050 (TSOL18)", "O158",
                                  "HMN_02_pilon", "N7.HOG0001", "gene_id", "0 / 187", "25 of 61",
                                  "45W or Tso31 type", "EG95_1", "Copies relative to single-copy depth",
                                  "TSP1 repeat", "chosen K", "non-cultured cyst library"])
def test_process_words_ids_fractions_and_names_refused(text):
    assert W.check_text(text), text


@pytest.mark.parametrize("text", ["8/30", "45W/Tso31 type", "EG95-1", "chosen k", "1 in 5",
                                  "Copies per haploid genome", "link-module proteins", "TSP1-repeat proteins",
                                  "cysticercus, not cultured"])
def test_registry_forms_pass(text):
    assert W.check_text(text) == [], text


def test_supplementary_id_allowlist_entries_are_in_their_tables():
    p = _state.DATA / "supplementary_id_allowlist.tsv"
    with open(p, newline="") as fh:
        rows = list(csv.DictReader((ln for ln in fh if not ln.startswith("#")), delimiter="\t"))
    from figstyle import make_id_allowlist as MK
    companions = MK.companions()
    tokens = {}
    for r in rows:
        assert r["figure_id"].startswith("FigS"), r
        comp = companions.get(r["figure_id"])
        assert comp and re.match(rf"^(?:draft/)?{comp}(?:_[A-Z])?\.tsv$", r["table"]), r     # its companion table
        if r["table"] not in tokens:
            f = REPO / "tables" / r["table"]
            tokens[r["table"]] = set(re.findall(r"[A-Za-z0-9.]+", f.read_text())) if f.exists() else None
        if tokens[r["table"]] is None:
            continue                     # the table is being re-rendered; make_id_allowlist regenerates the list
        assert r["identifier"] in tokens[r["table"]], r
    assert W.id_allowlist("Fig2") == set()


def test_make_id_allowlist_takes_key_columns_only(tmp_path):
    from figstyle import make_id_allowlist as MK
    t = tmp_path / "TableS9.tsv"
    t.write_text("locus\tnote\nL050\tsee L999 in the text\nL051; L052\tfree text\n")
    got = MK.key_column_ids(t)
    assert got == {"locus": {"L050", "L051", "L052"}}           # L999 stands in free text: not allowed
    assert "figure_id\tidentifier" in MK.render([("FigS9", "L050", "TableS9.tsv", "key column 'locus'")])
    t2 = tmp_path / "TableS4.tsv"
    t2.write_text("unit\tnote\nHOG0000869\tx\nOG0000177\ty\n")
    assert MK.key_column_ids(t2) == {"unit": {"HOG0000869", "OG0000177"}}       # HOG ids recognised
    fs_set = tmp_path / "set.tsv"
    fs_set.write_text("key\tnew_id\tkind\tcompanion_table\nfig_a\tFigS9\tsupplementary\tts_a\n"
                      "fig_b\tFigS4\tsupplementary\t\nts_a\tTableS4\tsupplementary table\t\n")
    assert MK.companions(fs_set) == {"FigS9": "TableS4"}                          # by key, not by number
    rows = MK.build(tmp_path, fs_set)
    assert {(r[0], r[1]) for r in rows} == {("FigS9", "HOG0000869"), ("FigS9", "OG0000177")}
    assert W.check_text("HOG0000869", main_figure=False)


def test_copy_axis_wording():
    fig, axes = fs.figure(fs.W1, 85)
    axes[0].set_xlabel("Copies relative to single-copy depth")
    assert "10 copy-axis" in _rules_of(fig, raster=False)
    fig, axes = fs.figure(fs.W1, 85)
    axes[0].set_xlabel(fs.names.COPY_AXES["copies"])
    assert "10 copy-axis" not in _rules_of(fig, raster=False)
    assert fs.frac(8, 30) == "8/30" and fs.frac(1234, 5678) == "1,234/5,678"


def test_log_axis_decades():
    fig, axes = fs.figure(fs.W1, 85)
    ax = axes[0]
    ax.set_xscale("log")
    ax.set_xlim(0.1, 100)
    fs.text.plain_log_axis(ax.xaxis, ticks=[0.1, 0.2, 0.5, 1, 2, 5, 10, 20, 50])
    assert "10 log-ticks" in _rules_of(fig, raster=False)
    fig, axes = fs.figure(fs.W1, 85)
    ax = axes[0]
    ax.set_xscale("log")
    ax.set_xlim(0.1, 100)
    fs.text.plain_log_axis(ax.xaxis)
    assert "10 log-ticks" not in _rules_of(fig, raster=False)
    assert [t.get_text() for t in ax.get_xticklabels() if t.get_text() and 0.1 <= t.get_position()[0] <= 100] == \
        ["0.1", "1", "10", "100"]


def test_focal_species_bold_italic():
    fig, axes = fs.figure(fs.W1, 60)
    axes[0].set_xlabel(fs.species("tsol") + " unit (kb)")
    assert "10 focal-species" in _rules_of(fig, raster=False)
    fig, axes = fs.figure(fs.W1, 60)
    axes[0].set_xlabel(fs.species("tsol", bold=True) + " unit (kb)")
    assert "10 focal-species" not in _rules_of(fig, raster=False)


def test_gene_protein_one_class_per_row():
    if not fs.text.SYNONYM_TABLE.exists():
        pytest.skip("synonym table not present")
    fig, axes = fs.figure(fs.W1, 60)
    axes[0].set_xticks([0, 1])
    fs.set_tick_labels(axes[0].xaxis, ["TSOL18", "TSOL16A"], kind="gene")
    axes[0].get_xticklabels()[1].set_fontstyle("normal")
    assert "10 gene-protein" in _rules_of(fig, raster=False)
    fig, axes = fs.figure(fs.W1, 60)
    axes[0].set_xticks([0, 1])
    fs.set_tick_labels(axes[0].xaxis, ["TSOL18", "TSOL16A"], kind="gene")
    assert "10 gene-protein" not in _rules_of(fig, raster=False)


def test_main_figure_height_by_id():
    # 2026-12-13 (owner): a main figure may grow to 215 mm (_state.HMAIN_MM), the page limit of every figure
    assert _state.HMAIN_MM == 215
    fig, axes = fs.figure(fs.W2, 215)
    assert "1 size" not in _rules_of(fig, raster=False, figure_id="Fig2")
    fig, axes = fs.figure(fs.W2, 185)
    assert "1 size" not in _rules_of(fig, raster=False, figure_id="FigS2", main_figure=False)
    fig, axes = fs.figure(fs.W2, 180)
    assert "1 size" not in _rules_of(fig, raster=False, figure_id="Fig2")


def test_xy_data_area_and_compact():
    fig, axes = fs.figure(fs.W2, 40, cols=5)
    for ax in axes:
        ax.plot([0, 1], [0, 1])
    assert "13 min-size" in _rules_of(fig, raster=False)
    for ax in axes:
        fs.compact(ax, reason="small multiples with shared axes")
    assert "13 min-size" not in _rules_of(fig, raster=False)
    with pytest.raises(_state.FigstyleError):
        fs.compact(axes[0], reason="")


def test_raster_text_over_line_and_fill():
    """A-016: text crossing a line is an error; text on a uniform fill passes; text on text; page margin"""
    fig, axes = fs.figure(fs.W1, 60)
    ax = axes[0]
    ax.step([0, 1, 2, 3], [0.2, 0.6, 0.5, 0.9], where="mid")
    ax.text(1.5, 0.55, "GA IIx", ha="center", va="center")
    ax.set_xlim(0, 3)
    ax.set_ylim(0, 1)
    assert "9 raster-ink" in _rules_of(fig)
    fig, axes = fs.figure(fs.W1, 60)
    ax = axes[0]
    fs.band(ax, 0.2, 0.8, None)
    ax.text(0.5, 0.5, "single-copy band", ha="center", va="center", transform=ax.get_yaxis_transform())
    ax.set_ylim(0, 1)
    assert not {"9 raster-ink", "9 text-contrast"} & _rules_of(fig)
    fig, axes = fs.figure(fs.W1, 60)
    axes[0].text(0.3, 0.5, "first label")
    axes[0].text(0.34, 0.49, "second label")
    assert "9 raster-text" in _rules_of(fig)
    fig, axes = fs.figure(fs.W1, 60)
    t = axes[0].text(0.0, 1.0, "edge", transform=fig.transFigure, ha="left", va="top")
    t.set_in_layout(False)
    assert "9 margin" in _rules_of(fig)


def test_raster_test_finds_old_depth_label_collision():
    """the Fig 3A fault: a library label inside the row where the trace runs through it (old module behaviour)"""
    fig, _ = fs.figure(fs.W2, 100, rows=0)
    loc = fs.LocusFigure(fig, 0, 10_000)
    x = np.arange(0, 10_000, 250)
    ax = loc.depth("SRR524725", x, np.where(x > 8000, 6.6, 2.0))
    loc.finish()
    ax.text(0.997, 0.97, "Mexican genotype A\nGA IIx", transform=ax.transAxes, ha="right", va="top")
    assert "9 raster-ink" in _rules_of(fig)


def test_validate_raster_check_is_independent_of_save_lint(tmp_path, capsys, monkeypatch):
    fig, axes = fs.figure(fs.W1, 60)
    ax = axes[0]
    ax.plot([0, 1], [0, 1])
    ax.text(0.5, 0.5, "on the line", ha="center", va="center")
    fs.compact(ax, reason="test")
    monkeypatch.setenv("FIG_LINT_REPORT_ONLY", "1")
    monkeypatch.delenv("FIG_LINT_REPORT_DIR", raising=False)
    p = fs.save(fig, "FigS7", data=pd.DataFrame({"x": [1]}), outdir=tmp_path, inputs=[])
    rec = json.loads(Path(p["lint"]).read_text())
    assert rec["report_only"] and any(f["rule"] == "9 raster-ink" for f in rec["findings"])
    rc, lines = _validate([tmp_path], capsys)
    assert rc == 1 and any(ln.startswith("FigS7\tcollisions\tFAIL") for ln in lines)
    # strip the lint record: the file-level check still fails
    rec["findings"] = []
    Path(p["lint"]).write_text(json.dumps(rec))
    rc, lines = _validate([tmp_path], capsys)
    assert any(ln.startswith("FigS7\tcollisions\tFAIL") for ln in lines)


def test_report_only_switch_redirects_and_never_raises(tmp_path, monkeypatch):
    fig, data = clean_figure()
    fig.axes[0].text(0, 3, "absent")
    monkeypatch.setenv("FIG_LINT_REPORT_ONLY", "1")
    monkeypatch.setenv("FIG_LINT_REPORT_DIR", str(tmp_path / "survey"))
    p = fs.save(fig, "Fig9", data=data, outdir=tmp_path / "final", colour_scale="GENOTYPE", inputs=[])
    assert Path(p["pdf"]).parent == tmp_path / "survey" and not (tmp_path / "final").exists()
    monkeypatch.delenv("FIG_LINT_REPORT_ONLY")
    fig, data = clean_figure()
    fig.axes[0].text(0, 3, "absent")
    with pytest.raises(export.LintError):
        fs.save(fig, "Fig9", data=data, outdir=tmp_path / "final", colour_scale="GENOTYPE", inputs=[])


def test_extra_product_still_saves(tmp_path):
    fig, axes = fs.figure(fs.W2, 55)
    axes[0].plot([0, 1], [0, 1])
    fs.compact(axes[0], reason="graphical abstract strip")
    p = fs.save(fig, "GraphicalAbstract", data=pd.DataFrame({"x": [1]}), outdir=tmp_path, inputs=[],
                extra_product=True)
    assert Path(p["pdf"]).exists()


def test_names_registry_is_pure_and_shared():
    """figstyle.names (and the wording check) import without matplotlib; semantics takes its words from it"""
    code = ("import sys; sys.modules['matplotlib'] = None; sys.path.insert(0, %r)\n"
            "import figstyle.names as N, figstyle.wording as W\n"
            "assert N.key_label('tso31') == '45W/Tso31 type' and N.family('onca').long == 'oncA-like FnIII group'\n"
            "assert W.check_text('45W or Tso31 type', context='table')\n"
            "assert N.adhesion_family('tsp1') == 'TSP1-repeat proteins'\n"
            "print('ok')" % str(FIGDIR))
    r = subprocess.run([sys.executable, "-B", "-c", code], capture_output=True, text=True, timeout=120,
                       env=dict(os.environ, PYTHONDONTWRITEBYTECODE="1"))
    assert r.returncode == 0 and "ok" in r.stdout, r.stderr[-2000:]
    assert S.FAMILY["onca"].key_label == fs.names.FAMILY["onca"].long
    assert [s.label for s in S.TSOL_STAGES] == [r[1] for r in fs.names.TSOL_STAGES]
    assert S.LIBRARY["SRR524725"].label == fs.names.LIBRARIES["SRR524725"][0]
    assert S.level("JUNCTION", "inverted").label == fs.names.JUNCTION["inverted"]
    assert fs.names.check("Thrombospondin type-1 repeat proteins") and fs.names.check("Taenia solium")
    assert not fs.names.check("Taenia solium", context="legend")


def test_text_helpers_requested_by_the_briefs():
    assert fs.frac(0, 122, 0.031) == "0/122 (at most 3.1%)"
    assert [fs.text.compact_num(v) for v in (0.4, 12, 850, 1234, 12345)] == ["0.4", "12", "850", "1.2k", "12k"]
    if (REPO / "figures" / "FIGURE_SET_FINAL.tsv").exists():
        assert fs.text.ref("copy_number.C").startswith("Fig ")
        with pytest.raises(KeyError):
            fs.text.ref("no_such_key")
    assert NUM._ok("ok; derived by 90") and not NUM._ok("range")


def test_not_applicable_is_a_fourth_cell_mark():
    fig, axes = fs.figure(fs.W1, 60)
    V = np.array([[0.0, 1.0, np.nan, 2.0]])
    na = np.array([[False, False, False, True]])
    fs.heatmap(axes[0], V, norm=fs.seq_norm(0, 2), not_applicable=na, annotate=False)
    rules_ = [ln for ln in axes[0].lines if ln.get_color() == fs.N500 and len(ln.get_xdata()) == 2]
    assert len(rules_) == 1                                   # the short rule of the not-applicable cell
    assert [h.get_label() for h in fs.key_handles("CELL", present=["zero", "not_applicable"])] == \
        ["0 = measured zero", "not applicable"]


def test_strip_box_from_n50_and_even_spread():
    fig, axes = fs.figure(fs.W1, 85)
    fs.strip(axes[0], 0, fs.RNG().normal(size=80))
    assert any(isinstance(p, matplotlib.patches.Rectangle) and p.get_fill() is False or
               (isinstance(p, matplotlib.patches.Rectangle) and P.to_hex(p.get_edgecolor()) == fs.INK)
               for p in axes[0].patches)
    fs.strip(axes[0], 1, [1.0, 1.0, 1.0, 1.0, 1.0])
    xs = axes[0].lines[-2].get_xdata() if len(axes[0].lines[-1].get_xdata()) == 2 else axes[0].lines[-1].get_xdata()
    assert len(set(np.round(xs, 6))) == 5                     # coincident values stand side by side


def test_locus_feature_bracket_and_data_wording(tmp_path):
    fig, _ = fs.figure(fs.W2, 100, rows=0)
    loc = fs.LocusFigure(fig, 0, 10_000)
    ax = loc.depth("SRR646564", np.arange(0, 10_000, 500), np.ones(20))
    loc.bracket(0, 2000, "flank")
    loc.finish()
    assert any(t.get_text() == "flank" for t in ax.texts)
    found = export._data_wording(pd.DataFrame({"target": ["UNIT|TSOL18_tandem_array|x", "flank"]}))
    assert found and found[0].rule == "10 data-wording" and found[0].level == "warning"


# =============================================================================== WP-STYLE follow-up (coders' reports)
def _rows_figure(pitch_mm, n=8):
    fig, axes = fs.figure(fs.W1, 85)
    ax = axes[0]
    fig.draw_without_rendering()
    h = fs.axes_size_mm(ax)[1]
    ax.set_ylim(0, h / pitch_mm)
    ys = np.arange(n) + 0.5
    ax.set_yticks(ys)
    ax.set_yticklabels(["gypq row" if i % 2 else "HHH row" for i in range(n)])     # descenders alternate
    ax.set_xticks([])
    return fig


def test_row_pitch_measured_from_anchors():
    assert "13 min-size" not in _rules_of(_rows_figure(3.6), raster=False)
    assert "13 min-size" in _rules_of(_rows_figure(3.2), raster=False)


def test_italic_genus_is_not_a_gene_in_the_class_rule():
    if not fs.text.SYNONYM_TABLE.exists():
        pytest.skip("synonym table not present")
    fig, axes = fs.figure(fs.W1, 60)
    axes[0].set_yticks([0, 1])
    axes[0].set_yticklabels(["EG95 type, within " + fs.species("egra").split(r"\,")[0].replace("E.", "Echinococcus")
                             .replace("$\\mathit{Echinococcus", "$\\mathit{Echinococcus}$"), "EG95 type, across genera"])
    assert "10 gene-protein" not in _rules_of(fig, raster=False)
    fig, axes = fs.figure(fs.W1, 60)
    axes[0].set_yticks([0, 1])
    axes[0].set_yticklabels([fs.gene("TSOL18"), "TSOL16A"])
    assert "10 gene-protein" in _rules_of(fig, raster=False)


def test_species_context_from_the_text_itself():
    fig, axes = fs.figure(fs.W1, 60)
    axes[0].text(0.1, 0.8, fs.species("tsol", bold=True), fontweight="bold")
    axes[0].text(0.1, 0.4, "EG95 type")
    assert "10 wording" not in _rules_of(fig, raster=False)          # the T. solium head does not make it Taenia
    fig, axes = fs.figure(fs.W1, 60)
    fs.declare_species(axes[0], "tsol")
    axes[0].text(0.1, 0.4, "EG95 type")
    assert "10 wording" in _rules_of(fig, raster=False)              # declared: EG95 type is refused for Taenia
    assert W.check_text("EG95 type in " + fs.species("tsag"), species="tsag")


def test_stale_check_normalises_number_formats(number_tables):
    NUM.value("n_genes")
    assert NUM.stale({"n_genes": "12,356"}) == [] and NUM.stale({"n_genes": "12\u2009356"}) == []
    assert NUM._same("1–4", "1-4") and NUM._same("−0.5", "-0.5") and not NUM._same("1–4", "1-5")
    assert NUM.stale({"n_genes": 12357})


def test_locus_bracket_label_passes_its_own_raster_test():
    def build(lpt):
        fig, _ = fs.figure(fs.W2, 100, rows=0)
        loc = fs.LocusFigure(fig, 0, 10_000)
        loc.depth("SRR646564", np.arange(0, 10_000, 500), np.ones(20))
        loc.bracket(0, 4000, "flank gypq", label_pt=lpt)
        loc.finish()
        return fig
    assert "9 raster-ink" not in _rules_of(build(None))
    assert "9 raster-ink" in _rules_of(build(3.0))


def test_capitals_accepts_registered_italic_names_at_the_start():
    if not fs.text.SYNONYM_TABLE.exists():
        pytest.skip("synonym table not present")
    fig, axes = fs.figure(fs.W1, 60)
    axes[0].set_xticks([0, 1])
    axes[0].set_xticklabels([fs.gene("Tso31") + "-like locus", fs.species("tsol", bold=True) + " unit"])
    assert "10 capitals" not in _rules_of(fig, raster=False)
    fig, axes = fs.figure(fs.W1, 60)
    axes[0].set_xticks([0, 1])
    axes[0].set_xticklabels(["$\\mathit{Xyz}$-like locus", "Unit flank"])
    assert "10 capitals" in _rules_of(fig, raster=False)


def test_lines_of_one_text_touching():
    """at 1.05 a descender and the next line's ascender keep >= 1 px (0.24 pt) at 300 dpi: 'gp gy' over 'High lift'
    passes; glyphs above the cap height or below the descender line (an accent over the second line) touch"""
    fig, axes = fs.figure(fs.W1, 60)
    axes[0].text(0.2, 0.5, "type (a_b)\nÅ high")
    fs.compact(axes[0], "test")
    found = [f for f in fs.lint(fig, check_numbers=False) if f.rule == "9 raster-text"]
    assert found and "lines 1 and 2" in found[0].message
    fig, axes = fs.figure(fs.W1, 60)
    axes[0].text(0.2, 0.5, "gp gy, type_1\nHigh lift")
    fs.compact(axes[0], "test")
    assert "9 raster-text" not in _rules_of(fig)


def test_amplified_only_in_copy_number_contexts():
    assert W.check_text("amplified gene family") and W.check_text("amplified locus")
    assert not W.check_text("amplified libraries") and not W.check_text("whole-genome amplified DNA library")


def test_range_and_text_keys(number_tables, tmp_path, monkeypatch):
    c = tmp_path / "c.tsv"
    c.write_text("name\tvalue\tstatus\nr\t0.497-0.503\trange\nn\t1,200-3,400\trange; derived\nt\tspacer of 13 nt\ttext\n"
                 "bad\t5\tpending\n")
    cfg = tmp_path / "cfg.tsv"
    cfg.write_text(f"path\tname_col\tvalue_col\tstatus_col\n{c}\tname\tvalue\tstatus\n")
    monkeypatch.setattr(NUM, "CONFIG", cfg)
    NUM.reset()
    assert NUM.rng("r") == "0.497–0.503" and NUM.rng("n") == "1,200–3,400" and NUM.text("t") == "spacer of 13 nt"
    assert set(NUM.used()) == {"r", "n", "t"}
    with pytest.raises(NUM.NumberError):
        NUM.value("r")                                    # a range is not a number
    with pytest.raises(NUM.NumberError):
        NUM.rng("t")
    with pytest.raises(NUM.NumberError):
        NUM.text("bad")
    fig = _number_figure("ratio " + NUM.rng("r"))
    assert "10 typed-number" not in rules(fs.lint(fig, data=pd.DataFrame({"x": [1]}), raster=False))


def test_species_matrix_columns_strip_between_heads_and_cells_and_key():
    counts = pd.DataFrame({"oaf": [3, 4, 0, 1], "onca": [1, 0, 2, 5]}, index=["tsol", "tsag", "emul", "hmic"])
    fig, _ = fs.figure(fs.W2, 120, rows=0)
    res = fs.species_matrix(fig, counts, species_as="columns", vmax=5, cb_ticks=[0, 5])
    ax = res["matrix"]
    fig.draw_without_rendering()
    r = fig.canvas.get_renderer()
    strip = [p for p in ax.patches if getattr(p, "_fs_group_strip", False)]
    top = ax.get_window_extent(r).y1
    heads = [t for t in ax.get_xticklabels() if t.get_text()]
    assert len(strip) == 4 and all(p.get_window_extent(r).y0 > top for p in strip)
    assert min(t.get_window_extent(r).y0 for t in heads) > max(p.get_window_extent(r).y1 for p in strip) - 1
    labels = {t.get_text() for lg in fig.legends for t in lg.get_texts()}
    assert {"Taenia", "other Taeniidae", "other cestodes"} <= labels
    assert not res["group_labels"] and "8 key-missing" not in _rules_of(fig, raster=False)


# =============================================================================== WP-STYLE follow-up 2
def test_group_key_has_one_entry_per_group():
    hs = fs.group_key_handles(["tsol", "tsag", "htae", "egra", "hmic", "sman", "smed", "ctel", "hsap"])
    assert [h.get_label() for h in hs] == list(fs.names.GROUPS.values())
    assert len({P.to_hex(h.get_facecolor()) for h in hs}) == 7          # no two groups share a swatch
    fig, _ = fs.figure(fs.W2, 120, rows=0)
    counts = pd.DataFrame({"oaf": [3, 4]}, index=["tsol", "egra"])
    fs.species_matrix(fig, counts, species_as="columns", vmax=5, cb_ticks=[0, 5])
    labels = [t.get_text() for lg in fig.legends for t in lg.get_texts()]
    assert labels.count("Taenia") == 1 and labels.count("other Taeniidae") == 1


def test_junction_class_to_unassembled_sequence():
    lv = S.level("JUNCTION", "unassembled")
    assert lv.label == "to unassembled sequence" and P.hue_of(lv.colour) is None
    assert lv.linestyle != S.level("JUNCTION", "other_contig").linestyle
    assert "to unassembled sequence" in [h.get_label() for h in fs.key_handles("JUNCTION")]
    fig, _ = fs.figure(fs.W2, 120, rows=0)
    loc = fs.LocusFigure(fig, 0, 20_000)
    loc.depth("SRR646564", np.arange(0, 20_000, 1000), np.ones(20))
    jax = loc.junctions([(9000, None, "0.57", "unassembled"), (15000, None, "contig_05397", "other_contig")],
                        heading="Junction copies")
    loc.finish()
    stubs = [ln for ln in jax.lines if len(ln.get_xdata()) == 2 and ln.get_xdata()[0] == ln.get_xdata()[1]]
    assert len(stubs) == 2 and stubs[0]._unscaled_dash_pattern != stubs[1]._unscaled_dash_pattern
    with pytest.raises(KeyError):
        S.level("JUNCTION", "sideways")


def test_study_names_registry_and_lint():
    if not fs.names.studies():
        pytest.skip("figstyle/data/studies.tsv not present")
    code, disp = next(iter(fs.names.studies().items()))
    assert fs.names.study(code) == disp
    if " et al. " in disp:
        author, year = disp.split(" et al. ")
        assert W.check_text(f"{author} {year}", context="legend")              # 'et al.' missing
        assert W.check_text(f"{author} ({year})")
        assert not W.check_text(disp) and not W.check_text(f"{disp}, n = 3")
    with pytest.raises(KeyError):
        fs.names.study("Nobody1999")


# =============================================================================== DECLUTTER budget rules (15 budget-*)
def _budget(fig, fid="Fig9", level="error", **kw):
    kw.setdefault("check_numbers", False)
    kw.setdefault("raster", False)
    return rules(fs.lint(fig, figure_id=fid, main_figure=not fid.startswith("FigS"), **kw), level)


def _panels(n, *, width=fs.W2, height=180, cols=None, gutter=10, small_last=False):
    cols = cols or n
    fig, axes = fs.figure(width, height, cols=cols, rows=int(np.ceil(n / cols)), gutter_mm=gutter)
    axes = list(np.ravel(axes))[:n]
    for ax in axes:
        ax.plot([0, 1], [0, 1])
        fs.compact(ax, reason="strip")
    if small_last:
        fs.small_panel(axes[-1], shares_axis_with=axes[-2])
    fs.panel_letters(axes)
    return fig


def test_budget_panels():
    # relaxed (CONTRIBUTING 8): at most six panels, a warning only
    assert "15 budget-panels" in _budget(_panels(7, cols=4), level="warning")
    assert "15 budget-panels" not in _budget(_panels(7, cols=4))
    assert "15 budget-panels" not in _budget(_panels(6, cols=3), level="warning")
    assert "15 budget-panels" not in _budget(_panels(6, cols=3), fid="FigS3", level="warning")
    assert "15 budget-panels" in _budget(_panels(7, cols=4), fid="FigS3", level="warning")


def test_budget_gutter():
    # an ERROR in main figures, a warning in supplementary ones (CONTRIBUTING 8)
    assert "15 budget-gutter" in _budget(_panels(2, gutter=None))
    assert "15 budget-gutter" not in _budget(_panels(2, gutter=10))
    assert "15 budget-gutter" not in _budget(_panels(2, gutter=None), fid="FigS3")
    assert "15 budget-gutter" in _budget(_panels(2, gutter=None), fid="FigS3", level="warning")


def test_budget_data_area_and_compact_reasons():
    fig, axes = fs.figure(fs.W2, 180, cols=4, gutter_mm=10)
    for ax in axes:
        ax.plot([0, 1], [0, 1])
    assert "15 budget-area" in _budget(fig, level="warning") and "15 budget-area" not in _budget(fig)
    fig, axes = fs.figure(fs.W2, 100, cols=2, gutter_mm=10)
    for ax in axes:
        ax.plot([0, 1], [0, 1])
    assert "15 budget-area" not in _budget(fig, level="warning")
    fig, axes = fs.figure(fs.W2, 60, cols=4, gutter_mm=10)
    for ax in axes:
        ax.plot([0, 1], [0, 1])
        fs.compact(ax, reason="free text")
    assert "15 budget-area" not in _budget(fig) and "15 budget-area" in _budget(fig, level="warning")


def test_budget_words_and_counted_texts_recorded(tmp_path):
    fig, axes = fs.figure(fs.W2, 100)
    ax = axes[0]
    ax.plot([0, 1], [0, 1])
    for i in range(12):
        ax.text(0.05, i / 12, f"label number {i} here")          # 3 words each (the number is not a word)
    found = _budget(fig, level="warning")                        # words are reported (warning), never an error
    assert "15 budget-words" not in found                         # 36 words: within the main budget of 40
    ax.text(0.5, 0.5, "two more words")
    ax.text(0.5, 0.3, "and three more")
    assert "15 budget-words" in _budget(fig, level="warning") and "15 budget-words" not in _budget(fig)   # 42
    rec = fig._fs_budget
    assert rec["words"] == 42 and len(rec["counted_texts"]) == 14
    # category names, axis titles, ticks, numbers do not count
    fig, axes = fs.figure(fs.W2, 100)
    ax = axes[0]
    ax.plot([0, 1], [0, 1])
    ax.set_xlabel("A very long axis title that names the measured quantity")
    for i in range(20):
        fs.category_label(ax.text(0.05, i / 20, "a category name of words"))
    ax.text(0.5, 0.5, "12.5 kb")
    assert "15 budget-words" not in _budget(fig, level="warning") and fig._fs_budget["words"] == 0
    assert "15 budget-words" in _budget(_panels_words(70), fid="FigS3", level="warning")
    assert "15 budget-words" not in _budget(_panels_words(58), fid="FigS3", level="warning")


def _panels_words(n):
    fig, axes = fs.figure(fs.W2, 100)
    axes[0].plot([0, 1], [0, 1])
    for i in range(n // 2):
        axes[0].text(0.05, i / (n / 2), "two words")
    return fig


def test_budget_annotation_length():
    fig, axes = fs.figure(fs.W2, 100)
    axes[0].plot([0, 1], [0, 1])
    # relaxed (CONTRIBUTING 8): annotations, key entries and heads up to eight words; longer ones are a warning
    axes[0].text(0.1, 0.5, "nine words in one label is one too many")
    assert "15 budget-annotation" in _budget(fig, level="warning") and "15 budget-annotation" not in _budget(fig)
    fig, axes = fs.figure(fs.W2, 100)
    axes[0].plot([0, 1], [0, 1])
    axes[0].text(0.1, 0.5, "eight words per label are still within budget")
    axes[0].text(0.1, 0.2, "a head of eight words is still allowed", fontweight="bold")
    fs.legend(fig, [matplotlib.lines.Line2D([], [], color=fs.INK, label="an entry of five words")])
    assert "15 budget-annotation" not in _budget(fig, level="warning")
    fs.legend(fig, [matplotlib.lines.Line2D([], [], color=fs.N500, label="a key entry of nine words is too long")],
              where="right upper")
    assert "15 budget-annotation" in _budget(fig, level="warning")


def test_budget_keys():
    def fig_with(n, keys=1):
        fig, axes = fs.figure(fs.W2, 100)
        axes[0].plot([0, 1], [0, 1], color=fs.INK)
        for k in range(keys):
            fs.legend(fig, [matplotlib.lines.Line2D([], [], color=fs.INK, label=f"entry {i}") for i in range(n)],
                      where=["lower center", "right upper"][k])
        return fig
    assert "15 budget-key" in _budget(fig_with(6), level="warning") and "15 budget-key" not in _budget(fig_with(6))
    assert "15 budget-key" not in _budget(fig_with(5), level="warning")
    assert "15 budget-key" in _budget(fig_with(2, keys=2), level="warning")


@pytest.mark.parametrize("text, bad", [("TSOL18 is transcribed", True), ("copies, not resolved.", True),
                                       ("unit band; read depth", True), ("not detected", False),
                                       ("Sadlowski et al.", False), ("not seen", False)])
def test_budget_sentence_detector(text, bad):
    fig, axes = fs.figure(fs.W2, 100)
    axes[0].plot([0, 1], [0, 1])
    axes[0].text(0.1, 0.5, text)
    assert ("15 budget-sentence" in _budget(fig, level="warning")) == bad
    assert "15 budget-sentence" not in _budget(fig)                       # a warning only (CONTRIBUTING 8)


def test_budget_printed_numbers():
    fig, axes = fs.figure(fs.W2, 100)
    axes[0].plot([0, 1], [0, 1])
    axes[0].text(0.1, 0.5, "8/30")
    assert "15 budget-numbers" in _budget(fig, level="warning") and "15 budget-numbers" not in _budget(fig)
    assert "15 budget-numbers" not in _budget(fig, fid="FigS3", level="warning")   # supplementary: counts allowed
    fig, axes = fs.figure(fs.W2, 100)
    axes[0].plot([0, 1], [0, 1])
    for i in range(7):
        axes[0].text(0.1, i / 7, f"{i}.5")
    assert "15 budget-numbers" in _budget(fig, level="warning")
    fig, axes = fs.figure(fs.W2, 120)
    fs.heatmap(axes[0], np.ones((12, 6)), norm=fs.seq_norm(0, 2), annotate=True)
    assert "15 budget-numbers" not in _budget(fig, level="warning")        # numerals of a small matrix: allowed
    fig, axes = fs.figure(fs.W2, 120)
    fs.heatmap(axes[0], np.ones((13, 6)), norm=fs.seq_norm(0, 2), annotate=False)
    assert "15 budget-numbers" in _budget(fig, level="warning")


def test_budget_main_height_through_fig9_and_cli(tmp_path, capsys):
    fig, axes = fs.figure(fs.W2, 215)
    assert "1 size" not in _budget(fig, fid="Fig9")                        # main figures up to 215 mm
    fig = _panels(2)
    p = fs.save(fig, "Fig9", data=pd.DataFrame({"x": [1]}), outdir=tmp_path, inputs=[])
    rec = json.loads(Path(p["lint"]).read_text())
    assert rec["budget"]["panels"] == 2 and rec["budget"]["gutter_mm"] >= 8
    from figstyle import budget as B
    assert B.main([p["lint"]]) == 0
    out = capsys.readouterr().out
    assert out.startswith("Fig9\tpanels 2\t") and out.rstrip().endswith("PASS")
