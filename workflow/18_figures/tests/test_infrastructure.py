"""Tests of the build infrastructure of workflow/18_figures (figio, tablelib, build_legends, check_numbers,
build_all.sh). Every test works in a fixture repository in a temporary directory; nothing depends on figstyle
(FIGIO_NO_FIGSTYLE=1 forces the built-in fallbacks) or on the real inputs registry.

    cd workflow/18_figures && nice -n 10 python -B -m pytest -q -p no:cacheprovider tests/test_infrastructure.py
"""
from __future__ import annotations

import json
import os
import shutil
import subprocess
import sys
import textwrap
import zipfile
from datetime import datetime, timedelta, timezone
from pathlib import Path

import pandas as pd
import pytest

sys.dont_write_bytecode = True
CODE = Path(__file__).resolve().parents[1]
if str(CODE) not in sys.path:
    sys.path.insert(0, str(CODE))
import build_legends  # noqa: E402
import check_numbers  # noqa: E402
import figio  # noqa: E402
import tablelib  # noqa: E402
import textlib  # noqa: E402

HEADER = figio.REGISTRY_COLUMNS
FREEZE_CREATED = datetime.now(timezone(timedelta(hours=-5))).replace(microsecond=0) - timedelta(hours=2)


# ------------------------------------------------------------------------------------------------ fixtures
def write_version(repo: Path, fid: str = "freeze1", created: datetime = FREEZE_CREATED) -> None:
    d = repo / "config" / "frozen"
    d.mkdir(parents=True, exist_ok=True)
    (d / "VERSION").write_text(json.dumps({"freeze_id": fid, "created": created.isoformat(), "other": [1, 2]}))


def write_registry(repo: Path, rows: list[dict], comment: str = "# fixture registry\n") -> None:
    lines = [comment.rstrip("\n"), "\t".join(HEADER)]
    for r in rows:
        lines.append("\t".join(str(r.get(c, "")) for c in HEADER))
    (repo / "workflow" / "18_figures" / "inputs.tsv").write_text("\n".join(lines) + "\n")


def write_tsv(repo: Path, rel: str, df: pd.DataFrame, mtime: datetime | None = None) -> Path:
    p = repo / rel
    p.parent.mkdir(parents=True, exist_ok=True)
    df.to_csv(p, sep="\t", index=False)
    if mtime is not None:
        set_mtime(p, mtime)
    return p


def set_mtime(p: Path, t: datetime) -> None:
    ts = t.timestamp()
    os.utime(p, (ts, ts))


def row(name, path="", kind="tsv", cols="", dep="0", nb="", producer="module x", status="ready", used_by="",
        note=""):
    return dict(name=name, path=path, kind=kind, required_columns=cols, depends_on_freeze=dep, not_before=nb,
                producer=producer, status=status, used_by=used_by, note=note)


@pytest.fixture
def repo(tmp_path, monkeypatch):
    r = tmp_path / "repo"
    (r / "workflow" / "18_figures").mkdir(parents=True)
    (r / "workflow" / "18_figures" / "build_config.tsv").write_text(
        "# fixture\nkey\tvalue\nfinal_freeze_id\tfreeze2\nprofile\tplos\n")
    write_version(r)
    (r / "results" / "integrated").mkdir(parents=True)
    (r / "results" / "integrated" / "key_numbers.tsv").write_text(
        "name\tvalue\tdefinition\tstatus\n"
        "n_genes\t12356\tgenes\tok\n"
        "delta\t-0.25\ta difference\tok\n"
        "pend\t3\tnot yet\tpending\n")
    monkeypatch.setattr(figio, "REPO", r)
    monkeypatch.setenv("FIG_REPO", str(r))
    monkeypatch.setenv("FIGIO_NO_FIGSTYLE", "1")
    monkeypatch.delenv("FIG_DRAFT", raising=False)
    monkeypatch.delenv("FIG_BUILD_ID", raising=False)
    figio.reset()
    textlib._STATE.clear()
    yield r
    figio.reset()
    textlib._STATE.clear()


NOW = datetime.now(timezone.utc)
OLD = FREEZE_CREATED - timedelta(days=1)      # before the freeze


# ------------------------------------------------------------------------------------------------ registry
def test_registry_parsing_and_problems(repo):
    write_registry(repo, [
        row("good", "results/a.tsv", cols="x,y"),
        row("good", "results/b.tsv"),                         # duplicate
        row("badkind", "results/c.xlsx", kind="xlsx"),
        row("globby", "results/*.tsv", kind="tsv"),
        row("badtime", "results/d.tsv", nb="next tuesday"),
        row("derived_nofrom", "results/e.tsv", producer="derive/e.py"),
        row("NotSnake", "results/f.tsv"),
    ])
    rows, problems = figio._read_registry()
    assert set(rows) == {"good", "badkind", "globby", "badtime", "derived_nofrom", "NotSnake"}
    joined = "\n".join(problems)
    for frag in ("duplicate name 'good'", "kind 'xlsx'", "path contains a glob", "not an ISO-8601 time",
                 "without from=", "not snake_case"):
        assert frag in joined, frag
    assert rows["good"]["required_columns"] == "x,y"
    with pytest.raises(figio.RegistryError):
        figio.load("badkind")
    with pytest.raises(figio.PendingInput, match="not registered"):
        figio.load("nope")


def test_registry_absent_is_pending(repo):
    with pytest.raises(figio.PendingInput, match="registry .* not found"):
        figio.load("anything")
    assert figio.main(["--check"]) == 0


# ------------------------------------------------------------------------------------------------ pending
def test_pending_reasons(repo):
    write_tsv(repo, "results/t.tsv", pd.DataFrame({"a": [1], "b": [2]}))
    write_registry(repo, [row("nopath", "", producer="team WP2-B"), row("missing", "results/none.tsv"),
                          row("cols", "results/t.tsv", cols="a,c,d")])
    with pytest.raises(figio.PendingInput, match="no path in the registry yet.*WP2-B"):
        figio.load("nopath")
    with pytest.raises(figio.PendingInput, match="results/none.tsv not found"):
        figio.load("missing")
    with pytest.raises(figio.PendingInput) as e:
        figio.load("cols")
    assert "['c', 'd']" in e.value.reason and "columns found: ['a', 'b']" in e.value.reason
    assert e.value.name == "cols"


def test_load_path_paths_and_kinds(repo):
    write_tsv(repo, "results/t.tsv", pd.DataFrame({"a": [1, 2]}))
    (repo / "results" / "tree.nwk").write_text("(a,b);\n")
    for i in range(3):
        (repo / "results" / "parts").mkdir(exist_ok=True)
        (repo / "results" / "parts" / f"p{i}.txt").write_text(str(i))
    write_registry(repo, [row("t", "results/t.tsv", cols="a"), row("tree", "results/tree.nwk", kind="newick"),
                          row("parts", "results/parts/p*.txt", kind="glob"),
                          row("noparts", "results/parts/q*.txt", kind="glob")])
    df = figio.load("t")
    assert list(df["a"]) == [1, 2]
    assert figio.path("tree").name == "tree.nwk"
    assert [p.name for p in figio.paths("parts")] == ["p0.txt", "p1.txt", "p2.txt"]
    with pytest.raises(TypeError):
        figio.load("tree")
    with pytest.raises(TypeError):
        figio.path("parts")
    with pytest.raises(figio.PendingInput, match="no file matches"):
        figio.paths("noparts")
    u = figio.used()
    assert {x["name"] for x in u} == {"t", "tree", "parts"}
    assert all(len(x["sha256"]) == 64 and x["fresh"] for x in u)
    assert u[0]["path"] == "results/t.tsv"


# ------------------------------------------------------------------------------------------------ stale
def test_not_before_strict_and_draft(repo, monkeypatch, capsys):
    write_tsv(repo, "results/r1.tsv", pd.DataFrame({"a": [1]}), mtime=NOW - timedelta(days=3))
    nb = (NOW - timedelta(days=1)).astimezone().replace(tzinfo=None).isoformat(timespec="seconds")   # naive local
    write_registry(repo, [row("r1", "results/r1.tsv", nb=nb)])
    with pytest.raises(figio.StaleInput, match="older than not_before"):
        figio.load("r1")
    figio.reset()
    monkeypatch.setenv("FIG_DRAFT", "1")
    df = figio.load("r1")
    assert len(df) == 1
    assert "WARNING stale input r1" in capsys.readouterr().err
    assert figio.used()[0]["fresh"] is False
    assert figio.outdir() == repo / "figures" / "draft"
    st, reasons = figio.state()
    assert st == "DRAFT" and "stale input r1" in reasons[0]


def test_not_before_fresh_when_newer(repo):
    write_tsv(repo, "results/r1.tsv", pd.DataFrame({"a": [1]}))
    write_registry(repo, [row("r1", "results/r1.tsv", nb=(NOW - timedelta(days=1)).isoformat())])
    figio.load("r1")
    assert figio.outdir() == repo / "figures" / "final"
    assert figio.table_outdir() == repo / "tables"


def test_freeze_rule_mtime_and_final_freeze(repo):
    write_tsv(repo, "results/old.tsv", pd.DataFrame({"g": [1]}), mtime=OLD)
    write_tsv(repo, "results/new.tsv", pd.DataFrame({"g": [1]}))
    write_registry(repo, [row("old", "results/old.tsv", dep="1"), row("new", "results/new.tsv", dep="1")])
    with pytest.raises(figio.StaleInput, match="older than freeze freeze1"):
        figio.load("old")
    figio.reset()
    figio.load("new")
    # fresh, but the current freeze is not the final one -> draft
    assert figio.outdir() == repo / "figures" / "draft"
    assert "not the final freeze freeze2" in figio.state()[1][0]
    # the final freeze is cut (after the file was written): the file is now older than the new freeze -> stale
    write_version(repo, "freeze2", datetime.now(timezone.utc) + timedelta(seconds=5))
    figio.reset()
    with pytest.raises(figio.StaleInput, match="older than freeze freeze2"):
        figio.load("new")
    # regenerated after freeze2 -> FINAL
    write_version(repo, "freeze2", datetime.now(timezone.utc) - timedelta(minutes=1))
    figio.reset()
    figio.load("new")
    assert figio.outdir() == repo / "figures" / "final"


def test_freeze_id_column(repo):
    write_tsv(repo, "results/f.tsv", pd.DataFrame({"g": [1, 2], "freeze_id": ["freeze1", "freeze0"]}))
    write_tsv(repo, "results/ok.tsv", pd.DataFrame({"g": [1, 2], "freeze_id": ["freeze1", "freeze1"]}))
    write_tsv(repo, "results/nodep.tsv", pd.DataFrame({"g": [1], "freeze_id": ["freeze0"]}))
    write_registry(repo, [row("f", "results/f.tsv", dep="1"), row("ok", "results/ok.tsv", dep="1"),
                          row("nodep", "results/nodep.tsv", dep="0")])
    with pytest.raises(figio.StaleInput, match=r"freeze_id column holds \['freeze0', 'freeze1'\]"):
        figio.load("f")
    figio.load("ok")
    figio.load("nodep")          # freeze_id column ignored for inputs that do not depend on the freeze
    assert all(u["fresh"] for u in figio.used()[-2:])


def test_non_freeze_inputs_go_final(repo):
    write_tsv(repo, "results/x.tsv", pd.DataFrame({"a": [1]}), mtime=OLD)
    write_registry(repo, [row("x", "results/x.tsv", dep="0")])
    figio.load("x")
    assert figio.state() == ("FINAL", [])


def test_outdir_called_too_early_is_an_error(repo, monkeypatch):
    write_tsv(repo, "results/a.tsv", pd.DataFrame({"a": [1]}))
    write_tsv(repo, "results/b.tsv", pd.DataFrame({"a": [1]}), mtime=OLD)
    write_registry(repo, [row("a", "results/a.tsv"), row("b", "results/b.tsv", dep="1")])
    monkeypatch.setenv("FIG_DRAFT", "1")
    figio.load("a")
    figio.outdir()                      # FINAL at this moment
    figio.load("b")                     # stale -> DRAFT
    with pytest.raises(RuntimeError, match="load every input before calling outdir"):
        figio.report("Fig1")


# ------------------------------------------------------------------------------------------------ derived tables
def test_derived_staleness(repo):
    d = repo / "workflow" / "18_figures" / "derive"
    d.mkdir()
    (d / "mk.py").write_text("# derive script\n")
    set_mtime(d / "mk.py", NOW - timedelta(days=5))
    src = write_tsv(repo, "results/src.tsv", pd.DataFrame({"a": [1]}), mtime=NOW - timedelta(hours=1))
    der = write_tsv(repo, "figures/derived/der.tsv", pd.DataFrame({"a": [1]}), mtime=NOW - timedelta(hours=2))
    write_registry(repo, [row("src", "results/src.tsv"),
                          row("der", "figures/derived/der.tsv", producer="derive/mk.py", note="sum; from=src")])
    with pytest.raises(figio.StaleInput, match=r"older than its source src .*re-run workflow/18_figures/derive/mk.py"):
        figio.load("der")
    set_mtime(der, NOW)
    figio.reset()
    figio.load("der")
    assert figio.used()[0]["fresh"]
    # source itself stale (not_before) -> derived stale too
    write_registry(repo, [row("src", "results/src.tsv", nb=NOW.isoformat()),
                          row("der", "figures/derived/der.tsv", producer="derive/mk.py", note="from=src")])
    figio.reset()
    with pytest.raises(figio.StaleInput, match="source src is stale"):
        figio.load("der")
    # derive script edited after the table -> stale
    write_registry(repo, [row("src", "results/src.tsv"),
                          row("der", "figures/derived/der.tsv", producer="derive/mk.py", note="from=src")])
    set_mtime(d / "mk.py", NOW + timedelta(seconds=30))
    figio.reset()
    with pytest.raises(figio.StaleInput, match="older than its script"):
        figio.load("der")
    # source missing -> pending
    set_mtime(d / "mk.py", NOW - timedelta(days=5))
    src.unlink()
    figio.reset()
    with pytest.raises(figio.PendingInput, match="source src of this derived table is pending"):
        figio.load("der")


def test_derived_inherits_freeze_dependence(repo):
    (repo / "workflow" / "18_figures" / "derive").mkdir()
    (repo / "workflow" / "18_figures" / "derive" / "mk.py").write_text("")
    set_mtime(repo / "workflow" / "18_figures" / "derive" / "mk.py", NOW - timedelta(days=1))
    write_tsv(repo, "results/src.tsv", pd.DataFrame({"a": [1]}), mtime=NOW - timedelta(minutes=10))
    write_tsv(repo, "figures/derived/der.tsv", pd.DataFrame({"a": [1]}))
    write_registry(repo, [row("src", "results/src.tsv", dep="1"),
                          row("der", "figures/derived/der.tsv", producer="derive/mk.py", note="from=src")])
    figio.load("der")
    assert figio.used()[0]["depends_on_freeze"] is True
    assert figio.state()[0] == "DRAFT"     # freeze1 != freeze2


# ------------------------------------------------------------------------------------------------ main_guard
def _guard(fn, pid):
    with pytest.raises(SystemExit) as e:
        figio.main_guard(fn, pid)
    return e.value.code


def test_main_guard_exit_codes_and_status(repo, capsys, monkeypatch):
    write_tsv(repo, "results/ok.tsv", pd.DataFrame({"a": [1]}))
    write_tsv(repo, "results/old.tsv", pd.DataFrame({"a": [1]}), mtime=OLD)
    write_registry(repo, [row("ok", "results/ok.tsv"), row("old", "results/old.tsv", dep="1"),
                          row("missing", "results/none.tsv")])
    status = repo / "figures" / "status"
    # an earlier rendering of Fig7 sits in final/: it must not stay there once Fig7 is pending
    fin = repo / "figures" / "final"
    fin.mkdir(parents=True)
    for n in ("Fig7.pdf", "Fig7_data.tsv", "Fig7.lint.json", "Fig70.pdf"):
        (fin / n).write_text("old")
    monkeypatch.setenv("FIG_BUILD_ID", "B1")

    def pending():
        figio.load("ok")
        figio.load("missing")
    assert _guard(pending, "Fig7") == 3
    out = capsys.readouterr().out
    assert "PENDING Fig7: missing: file results/none.tsv not found" in out
    rec = json.loads((status / "Fig7.json").read_text())
    assert rec["status"] == "PENDING" and rec["pending_input"] == "missing" and rec["freeze_id"] == "freeze1"
    assert rec["inputs"][0]["name"] == "ok"
    assert not (fin / "Fig7.pdf").exists() and (fin / "Fig70.pdf").exists()
    assert (repo / "figures" / "superseded" / "B1" / "figures" / "final" / "Fig7.pdf").exists()

    figio.reset()
    assert _guard(lambda: figio.load("old"), "Fig3") == 4
    assert "STALE Fig3: old:" in capsys.readouterr().out
    assert json.loads((status / "Fig3.json").read_text())["status"] == "STALE"

    figio.reset()

    def boom():
        raise ValueError("boom")
    assert _guard(boom, "Fig4") == 1
    assert "ValueError: boom" in capsys.readouterr().err
    assert json.loads((status / "Fig4.json").read_text())["status"] == "ERROR"

    figio.reset()

    def good():
        figio.load("ok")
        d = figio.outdir()
        (d / "Fig5.pdf").write_text("x")
        (d / "Fig5_data.tsv").write_text("a\n1\n")
    figio.main_guard(good, "Fig5")         # returns normally (exit 0)
    rec = json.loads((status / "Fig5.json").read_text())
    assert rec["status"] == "FINAL" and rec["outdir"] == "figures/final"
    assert rec["outputs"] == ["figures/final/Fig5.pdf", "figures/final/Fig5_data.tsv"]
    assert rec["inputs"][0]["sha256"]

    # later Fig5 has a stale input and renders in draft mode: the final copy is moved away
    figio.reset()
    monkeypatch.setenv("FIG_DRAFT", "1")
    monkeypatch.setenv("FIG_BUILD_ID", "B2")

    def drafty():
        figio.load("old")
        d = figio.outdir()
        (d / "Fig5.pdf").write_text("y")
    figio.main_guard(drafty, "Fig5")
    rec = json.loads((status / "Fig5.json").read_text())
    assert rec["status"] == "DRAFT" and rec["outputs"] == ["figures/draft/Fig5.pdf"]
    assert not (fin / "Fig5.pdf").exists()
    assert (repo / "figures" / "superseded" / "B2" / "figures" / "final" / "Fig5_data.tsv").exists()


def test_pending_key_number_from_figstyle_is_pending(repo, capsys, tmp_path):
    # a KeyError raised inside a module named figstyle/numbers.py is reported as PENDING
    pkg = tmp_path / "fakepkg" / "figstyle"
    pkg.mkdir(parents=True)
    (pkg / "__init__.py").write_text("")
    (pkg / "numbers.py").write_text(
        "def num(key, *, decimals=0):\n"
        "    raise KeyError(f'key number {key!r} has status \\'pending\\' in x.tsv')\n"
        "def bad(key):\n"
        "    raise KeyError(f'key number {key!r} is not numeric (\\'a\\'); use value()')\n")
    sys.path.insert(0, str(tmp_path / "fakepkg"))
    saved = {k: sys.modules.pop(k) for k in list(sys.modules) if k == "figstyle" or k.startswith("figstyle.")}
    try:
        import figstyle.numbers as fsn
        assert _guard(lambda: fsn.num("x_key"), "Fig6") == 3
        assert "PENDING Fig6: num:x_key: key number 'x_key' has status 'pending'" in capsys.readouterr().out
        figio.reset()
        assert _guard(lambda: fsn.bad("y_key"), "Fig6") == 1          # misuse, not a pending number
    finally:
        sys.path.remove(str(tmp_path / "fakepkg"))
        for k in [k for k in sys.modules if k == "figstyle" or k.startswith("figstyle.")]:
            del sys.modules[k]
        sys.modules.update(saved)


# ------------------------------------------------------------------------------------------------ command line
def test_check_and_row_cli(repo, capsys):
    write_tsv(repo, "results/ok.tsv", pd.DataFrame({"a": [1], "b": [2]}))
    write_tsv(repo, "results/old.tsv", pd.DataFrame({"a": [1]}), mtime=OLD)
    write_registry(repo, [row("ok", "results/ok.tsv", cols="a", used_by="Fig1,Table2"),
                          row("old", "results/old.tsv", dep="1", used_by="Fig2"),
                          row("dep_ok", "results/ok.tsv", dep="1", used_by="Fig3"),
                          row("none", "", used_by="Fig1")])
    assert figio.main(["--check"]) == 0
    out = capsys.readouterr().out
    assert "READY    ok" in out and "STALE    old" in out and "PENDING  none" in out
    assert "PENDING  Fig1: pending inputs ['none']" in out
    assert "STALE    Fig2" in out and "READY    Table2" in out
    assert "DRAFT    Fig3: all inputs ready; freeze freeze1 is not the final freeze freeze2" in out
    assert figio.main(["--check", "--draft"]) == 0
    assert "DRAFT    Fig2: stale inputs ['old'] (FIG_DRAFT=1)" in capsys.readouterr().out
    assert figio.main(["--row", "ok"]) == 0
    out = capsys.readouterr().out
    assert "columns found: ['a', 'b']" in out and "sha256" in out
    assert figio.used() == []          # the command line records nothing


# ------------------------------------------------------------------------------------------------ tablelib
W = "{http://schemas.openxmlformats.org/wordprocessingml/2006/main}"


def _table_df():
    return pd.DataFrame({
        "species": ["T. solium", "E. granulosus", "Hymenolepis microstoma"],
        "genes": [12356, 10345, None],
        "rate": [1.2345, -0.5, 0.0],
        "interval": [(4, 5), (28, 32), None],
        "flag": [True, False, True],
    })


def _doc(path):
    import xml.etree.ElementTree as ET
    with zipfile.ZipFile(path) as z:
        return ET.fromstring(z.read("word/document.xml")), ET.fromstring(z.read("word/styles.xml"))


def _names_fixture(repo: Path) -> None:
    """minimal name registry sources for the adapter: two species rows of consistency_rules and three names"""
    (repo / "figures" / "plan").mkdir(parents=True, exist_ok=True)
    (repo / "figures" / "plan" / "consistency_rules.md").write_text(
        "| # | group | species | tag |\n|---|---|---|---|\n| 1 | *Taenia* | *Taenia solium* | `tsol` |\n"
        "| 2 | other cestodes | *Hymenolepis microstoma* | `hmic` |\n")
    gm = repo / "results" / "integrated" / "gene_models"
    gm.mkdir(parents=True, exist_ok=True)
    (gm / "nomenclature_synonyms.tsv").write_text(
        "name\tname_type\tname_class\nTSOL18\tprotein (vaccine antigen)\tprotein\nTSO45-1A\ttranscript\ttranscript\n"
        "TSOL45-1A\tprotein\tprotein\n")


def test_tablelib_outputs(repo):
    df = _table_df()
    states = {(2, "genes"): "not_assessed", (2, "interval"): "not_detected"}
    res = tablelib.write_table("TableS4", df, title="Family complement ({num:n_genes} genes)",
                               footnotes=("Difference {num:delta:2}.", "Ranges are ranges over libraries."),
                               column_labels={"species": "Species", "genes": "Gene models", "rate": "Rate",
                                              "interval": "Range", "flag": "Assembled"},
                               species_columns=("species",), number_formats={"rate": 2, "interval": "range"},
                               cell_states=states)
    md = res["md"].read_text()
    assert res["md"].parent == repo / "tables"
    assert md.startswith("**Table S4.** Family complement (12,356 genes)")
    assert "| *T. solium* | 12,356 | 1.23 | 4–5 | yes |" in md
    assert "−0.50" in md                                    # U+2212 minus
    assert "| NA |" in md and "not detected" in md          # A-101: NA for not assessed; not detected in words
    assert "NA, not assessed." in md and md.count("not assessed") == 1
    assert "Difference −0.25." in md
    assert "wording check: built-in minimal fallback" in md       # the fallback is stated in the output
    tsv = pd.read_csv(res["tsv"], sep="\t", dtype=str, keep_default_na=False)
    assert tsv.loc[0, "genes"] == "12356" and tsv.loc[2, "genes"] == "not assessed"
    assert tsv.loc[0, "rate"] == "1.2345" and tsv.loc[1, "interval"] == "28–32"
    lint = json.loads(res["lint"].read_text())
    assert lint["numbers"] == {"n_genes": "12356", "delta": "-0.25"}
    assert "fallback" in lint["wording_backend"]
    assert lint["docx"]["open_test"]["ok"], lint["docx"]["open_test"]
    plain = subprocess.run(["pandoc", "-t", "plain", str(res["docx"])], capture_output=True, text=True, check=True)
    assert "Table S4. Family complement" in plain.stdout and "12,356" in plain.stdout
    assert res["landscape"] is False


def test_unspace_percent_rule():
    u = tablelib.unspace_percent
    assert u("95 % interval") == "95% interval"
    assert u("2.5–97.5 %") == "2.5–97.5%"
    assert u("44.0 %, 15.0–16.4 %") == "44.0%, 15.0–16.4%"
    assert u("95 % and 5 % and 7 %") == "95% and 5% and 7%"
    assert u("12,356  %") == "12,356%"
    for keep in ("Share (%)", "Collapsed (%)", "% of reads", "a % b", "50%", "x %", "per cent"):
        assert u(keep) == keep


def test_typography_and_formatters():
    t = textlib.typography
    assert t("contig_01408:1843-2986") == "contig_01408:1,843–2,986"
    assert t("5.3-6.0 Mb on 2026-12-13") == "5.3–6.0 Mb on 2026-12-13"      # ISO dates keep their hyphens
    assert t("TSO45-1A and 2 x 150 nt, +/- 2, 95 % interval") == "TSO45-1A and 2 × 150 nt, ± 2, 95% interval"
    assert textlib.frac(19, 77) == "19/77" and textlib.mb(25815300) == "25.8 Mb"
    assert textlib.interval(4.28, 3.56, 5.2, 1) == "4.3 (3.6–5.2)" and textlib.pct(15.04) == "15.0%"


def test_tablelib_percent_unspaced_in_md_and_docx_not_tsv(repo):
    df = pd.DataFrame({"what": ["95 % interval", "rate"], "share": ["44.0 %", "15.0–16.4 %"]})
    res = tablelib.write_table("TableS5", df, title="Shares in per cent (95 % interval)",
                               footnotes=("Range 2.5–97.5 %; column (%) unchanged.",),
                               column_labels={"what": "Quantity", "share": "Share (%)"})
    md = res["md"].read_text()
    assert "(95% interval)" in md and "| 95% interval | 44.0% |" in md and "| rate | 15.0–16.4% |" in md
    assert "Range 2.5–97.5%; column (%) unchanged." in md and "| Quantity | Share (%) |" in md
    assert not tablelib.PERCENT_SPACE.search(md)
    plain = subprocess.run(["pandoc", "-t", "plain", str(res["docx"])], capture_output=True, text=True, check=True)
    assert "95% interval" in plain.stdout and "95 % interval" not in plain.stdout
    tsv = pd.read_csv(res["tsv"], sep="\t", dtype=str, keep_default_na=False)
    assert tsv.loc[0, "what"] == "95 % interval" and tsv.loc[1, "share"] == "15.0–16.4 %"   # raw values untouched


def test_template_rules(repo):
    p = tablelib.build_template()
    assert p == repo / "tables" / "template" / "reference.docx"
    doc, sty = _doc(p)
    rf = sty.find(f"{W}docDefaults/{W}rPrDefault/{W}rPr/{W}rFonts")
    assert rf.get(f"{W}ascii") == "Arial"
    assert sty.find(f"{W}docDefaults/{W}rPrDefault/{W}rPr/{W}sz").get(f"{W}val") == "16"
    ids = {x.get(f"{W}styleId"): x for x in sty.iter(f"{W}style")}
    for sid in ("TableTitle", "TableCell", "TableHeader", "TableNote", "TablePart", "ThreeRuleTable"):
        assert sid in ids
    assert ids["TableTitle"].find(f"{W}rPr/{W}sz").get(f"{W}val") == "18"
    assert ids["TableTitle"].find(f"{W}rPr/{W}b") is not None
    sect = doc.find(f"{W}body/{W}sectPr")
    assert sect.find(f"{W}pgSz").get(f"{W}w") == "11906"                      # A4 portrait
    assert 850 <= int(sect.find(f"{W}pgMar").get(f"{W}left")) <= 1134         # 1.5-2 cm
    assert tablelib.open_test(p)["ok"]
    subprocess.run(["pandoc", "-f", "docx", "-t", "plain", str(p)], capture_output=True, check=True)


def test_docx_three_rules_header_repeat_and_open_test(repo):
    res = tablelib.write_table("Table1", pd.DataFrame({"a": ["x", "y"], "b": [1, 2]}), title="t")
    doc, _ = _doc(res["docx"])
    tbl = doc.find(f".//{W}tbl")
    bd = {c.tag.split("}")[1]: c.get(f"{W}val") for c in tbl.find(f"{W}tblPr/{W}tblBorders")}
    assert bd["top"] == "single" and bd["bottom"] == "single" and bd["insideV"] == "nil" and bd["left"] == "nil"
    rows = tbl.findall(f"{W}tr")
    assert rows[0].find(f"{W}trPr/{W}tblHeader") is not None
    assert all(tc.find(f"{W}tcPr/{W}tcBorders/{W}bottom").get(f"{W}val") == "single" for tc in rows[0].findall(f"{W}tc"))
    assert [g.get(f"{W}w") for g in tbl.find(f"{W}tblGrid")]                    # widths set per column
    assert not list(doc.iter(f"{W}shd"))
    # a broken file fails the open-test
    bad = res["docx"].with_name("bad.docx")
    with zipfile.ZipFile(res["docx"]) as zin, zipfile.ZipFile(bad, "w") as zout:
        for it in zin.infolist():
            b = zin.read(it.filename)
            if it.filename == "word/document.xml":
                b = b.replace(b'<w:top w:val="single" w:sz="8" w:space="0" w:color="000000"/>', b"", 1)
                b = b.replace(b">x<", b">membership freeze 1<")
            zout.writestr(it, b)
    ot = tablelib.open_test(bad)
    assert not ot["ok"]
    assert any("top and bottom rule" in p for p in ot["problems"]) and any("forbidden" in p for p in ot["problems"])


def test_dash_na_footnote_and_not_detected(repo):
    df = pd.DataFrame({"a": ["r1", "r2", "r3"], "v": [None, None, 0]})
    st = {(0, "v"): "not_applicable", (1, "v"): "not_assessed", (2, "v"): "not_detected"}
    res = tablelib.write_table("TableS6", df, title="t", cell_states=st, abbreviations="GA IIx, Genome Analyzer IIx")
    md = res["md"].read_text()
    assert "| r1 | – |" in md and "| r2 | NA |" in md and "| r3 | 0 (not detected) |" in md
    lines = [ln for ln in md.splitlines() if "not applicable" in ln or "not assessed" in ln]
    assert lines == ["–, not applicable; NA, not assessed; GA IIx, Genome Analyzer IIx."]   # one line, last
    with pytest.raises(tablelib.WordingError, match="spelled out"):
        tablelib.write_table("TableS6", pd.DataFrame({"a": ["not applicable"]}), title="t")


def test_italics_from_the_name_registry(repo):
    _names_fixture(repo)
    textlib._STATE.clear()
    df = pd.DataFrame({"name": ["TSOL18", "TSO45-1A"], "text": ["protein TSOL45-1A of Taenia solium",
                                                                "transcript TSO45-1A in Hymenolepis microstoma"]})
    res = tablelib.write_table("TableS7", df, title="Antigens of Taenia solium", gene_columns=("name",),
                               footnotes=("Seen in T. solium only as TSOL18.",))
    md = res["md"].read_text()
    assert "*Taenia solium*" in md.splitlines()[0]                               # title
    assert "| *TSOL18* |" in md                                                  # gene column: gene spelling italic
    assert "protein TSOL45-1A of *Taenia solium*" in md                          # protein roman in running text
    assert "transcript *TSO45-1A* in *Hymenolepis microstoma*" in md
    assert "Seen in *T. solium* only as TSOL18." in md                           # notes, protein roman
    doc, _ = _doc(res["docx"])
    it = ["".join(t.text for t in r.iter(f"{W}t")) for r in doc.iter(f"{W}r") if r.find(f"{W}rPr/{W}i") is not None]
    assert "Taenia solium" in it and "TSO45-1A" in it and "TSOL45-1A" not in it


def test_spanner_rows_parts_and_note_letters(repo):
    df = pd.DataFrame({"grp": ["G1", "G1", "G2"], "m": ["depth", tablelib.Mark("k-mers", "km"), "depth"],
                       "v": [1, 2, 3]})
    p2 = tablelib.Part(df=pd.DataFrame({"x": ["a"], "y": ["b"]}), title="B. Second grid")
    res = tablelib.write_table("TableS8", parts=[tablelib.Part(df=df, title="A. First grid", group_column="grp"), p2],
                               title="t", notes=(tablelib.Note("on the header", header="v"),
                                                 tablelib.Note("on a cell", key="km"), "a general note"))
    md = res["md"].read_text()
    assert "| **G1** | |" in md and "| **G2** | |" in md and md.count("G1") == 1     # one spanner row per group
    assert "| v<sup>a</sup> |" in md and "k-mers<sup>b</sup>" in md             # letters in order of appearance
    assert md.index("a general note") < md.index("<sup>a</sup> on the header")
    assert "**A. First grid**" in md and "**B. Second grid**" in md
    assert {p.name for p in res["tsvs"]} == {"TableS8_A.tsv", "TableS8_B.tsv"}     # one grid per part
    doc, _ = _doc(res["docx"])
    assert len(doc.findall(f".//{W}tbl")) == 2
    assert any(tc.find(f"{W}tcPr/{W}gridSpan") is not None for tc in doc.iter(f"{W}tc"))
    with pytest.raises(tablelib.TableError, match="not referenced"):
        tablelib.write_table("TableS8", pd.DataFrame({"a": [1]}), title="t", notes=(tablelib.Note("x", key="k"),))


def test_decimal_alignment(repo):
    df = pd.DataFrame({"m": ["a", "b"], "v": ["4.10\n(3.38–4.59)", "12.5\n(1.0–20.0)"], "n": [5, 1234]})
    res = tablelib.write_table("TableS9", df, title="t")
    md = res["md"].read_text()
    assert "|:---|---:|---:|" in md and "4.10<br>(3.38–4.59)" in md
    doc, _ = _doc(res["docx"])
    tabs = [t for t in doc.iter(f"{W}tab") if t.get(f"{W}val") == "decimal"]
    assert len(tabs) >= 4                                                       # every line of the numeric cells


def test_long_table_rule(repo):
    short = pd.DataFrame({"k": [f"r{i}" for i in range(tablelib.LONG_ROWS)], "v": range(tablelib.LONG_ROWS)})
    r1 = tablelib.write_table("TableS10", short, title="t")
    assert r1["xlsx"] is None and "| r59 | 59 |" in r1["md"].read_text()
    long = pd.DataFrame({"k": [f"r{i}" for i in range(tablelib.LONG_ROWS + 1)], "v": range(tablelib.LONG_ROWS + 1)})
    r2 = tablelib.write_table("TableS11", long, title="t", column_notes={"k": "row key", "v": "a count"})
    md = r2["md"].read_text()
    assert "supplied as a spreadsheet (XLSX)" in md and "| k | row key |" in md and "| r60 |" not in md
    assert r2["xlsx"].exists() and tablelib.open_test_xlsx(r2["xlsx"], r2["grids"])["ok"]
    with zipfile.ZipFile(r2["xlsx"]) as z:
        assert {"xl/worksheets/sheet1.xml", "xl/worksheets/sheet2.xml"} <= set(z.namelist())   # table + About
    assert len(pd.read_csv(r2["tsv"], sep="\t")) == tablelib.LONG_ROWS + 1
    r3 = tablelib.write_table("TableS12", long, title="t", printed=5)
    assert "first 5 rows" in r3["md"].read_text() and "| r4 | 4 |" in r3["md"].read_text()
    if shutil.which("soffice"):          # LibreOffice Calc opens the workbook
        out = r2["xlsx"].parent / "lo"
        subprocess.run(["soffice", "--headless", "--norestore", f"-env:UserInstallation=file://{out}/profile",
                        "--convert-to", "csv", "--outdir", str(out), str(r2["xlsx"])], capture_output=True, timeout=180)
        csv = out / "TableS11.csv"
        if csv.exists():
            assert len(csv.read_text().splitlines()) == tablelib.LONG_ROWS + 2


def test_cross_reference_resolver(repo):
    m = repo / "figures" / "FIGURE_SET_FINAL.tsv"
    m.parent.mkdir(parents=True, exist_ok=True)
    assert textlib.resolve_refs("see {ref:copy_number.C}") == ("see [ref:copy_number.C]", ["copy_number"], [], False)
    m.write_text("key\tnew_id\tkind\ncopy_number\tFig4\tmain\nts_variant_reads\tTableS6\tsupplementary table\n")
    textlib._STATE.clear()
    out, used, errs, present = textlib.resolve_refs("{ref:copy_number.C}, {ref:copy_number.B,C}, "
                                                    "{ref:ts_variant_reads} and {ref:copy_number}")
    assert out == "Fig 4C, Fig 4B and 4C, Table S6 and Fig 4" and not errs and present
    assert textlib.product_id("ts_variant_reads") == "TableS6" and tablelib.product_id("ts_variant_reads") == "TableS6"
    _, _, errs, _ = textlib.resolve_refs("{ref:nokey}")
    assert errs and "nokey" in errs[0]
    with pytest.raises(tablelib.TableError, match="unresolved cross-references"):
        tablelib.write_table("TableS1", pd.DataFrame({"a": [1]}), title="t", footnotes=("as in {ref:nokey}",))
    res = tablelib.write_table("TableS1", pd.DataFrame({"a": [1]}), title="t", footnotes=("as in {ref:copy_number.C}",))
    assert "as in Fig 4C" in res["md"].read_text()


def test_wording_process_words_and_typed_refs(repo):
    for bad, msg in (("the round-2 model of locus L050", "round-N"), ("membership freeze 1", "freeze"),
                     ("frozen list", "frozen"), ("module 12 output", "module N"), ("read team", "team"),
                     ("plotted-data table", "plotted-data"), ("a test draft", "test"), ("pending", "pending"),
                     ("tsol_wbps", "snake_case")):
        assert any(msg in f for f in textlib.process_word_findings(bad)), bad
    assert textlib.process_word_findings("contig_01408 and scaffold_00806; likelihood-ratio test") == []
    with pytest.raises(tablelib.WordingError, match="typed cross-reference"):
        tablelib.write_table("Table2", pd.DataFrame({"a": [1]}), title="as in Fig 4B")
    with pytest.raises(tablelib.WordingError, match="process word"):
        tablelib.write_table("Table2", pd.DataFrame({"a": ["round-2 model"]}), title="t")
    res = tablelib.write_table("Table2", pd.DataFrame({"a": ["tsol_wbps:L050"]}), title="t",
                               identifier_columns=("a",))                        # identifiers are exempt
    assert res["md"].exists()


def test_tablelib_landscape_and_errors(repo):
    wide = pd.DataFrame({f"column {i}": ["a rather long descriptive cell text " * 3] * 4 for i in range(10)})
    res = tablelib.write_table("Table2", wide, title="Wide table")
    xml = zipfile.ZipFile(res["docx"]).read("word/document.xml").decode()
    assert 'w:orient="landscape"' in xml and res["landscape"]
    narrow = tablelib.write_table("Table2", pd.DataFrame({f"c{i}": [i] for i in range(9)}), title="Narrow")
    assert not narrow["landscape"]                     # landscape only when the table needs it
    subprocess.run(["pandoc", "-t", "plain", str(res["docx"])], capture_output=True, check=True)
    with pytest.raises(tablelib.TableError, match="empty without an explicit state"):
        tablelib.write_table("Table3", pd.DataFrame({"a": [1, None]}), title="t")
    with pytest.raises(tablelib.TableError, match="non-integer value"):
        tablelib.write_table("Table3", pd.DataFrame({"a": [1.5]}), title="t")
    with pytest.raises(figio.PendingInput, match="num:pend"):
        tablelib.write_table("Table3", pd.DataFrame({"a": [1]}), title="t {num:pend}")
    with pytest.raises(figio.PendingInput, match="num:nokey"):
        tablelib.write_table("Table3", pd.DataFrame({"a": [1]}), title="t", footnotes=("{num:nokey}",))
    with pytest.raises(tablelib.WordingError, match="absent"):
        tablelib.write_table("Table3", pd.DataFrame({"a": ["absent in E. granulosus"]}), title="t")
    with pytest.raises(tablelib.TableError):
        tablelib.write_table("Tab3", pd.DataFrame({"a": [1]}), title="t")
    assert not (repo / "tables" / "Table3.md").exists()


def test_tablelib_nonstrict_goes_to_draft(repo):
    res = tablelib.write_table("Table3", pd.DataFrame({"a": ["a tandem array"]}), title="t", strict=False)
    assert res["md"].parent == repo / "tables" / "draft"
    assert res["wording_findings"]
    assert figio.state()[0] == "DRAFT"


def test_hidden_verbatim_and_not_seen(repo):
    df = pd.DataFrame({"key": ["L012", "L013"], "name": ["Tso31", "Tso31-like locus"], "k": ["5/20", "0/13"],
                       "src": ["round-2 module 10 wording", "frozen list"]})
    st = {(1, "k"): "not_seen"}
    res = tablelib.write_table("TableS2", df, title="t", cell_states=st, hidden_columns=("key",),
                               verbatim_columns=("src",))
    md = res["md"].read_text()
    assert "L012" not in md and "round-2" not in md                      # key / verbatim: TSV and XLSX only
    assert "| Tso31-like locus | not seen (0/13) |" in md                 # a variant in a library: 'not seen (k/n)'
    tsv = pd.read_csv(res["tsv"], sep="\t", dtype=str)
    assert list(tsv.key) == ["L012", "L013"] and tsv.k[1] == "0/13" and tsv.src[0].startswith("round-2")
    lint = json.loads(res["lint"].read_text())
    assert sum(lint["verbatim_columns_findings"].values()) >= 2          # counted, not suppressed silently


def test_num_placeholder_text_and_range_keys(repo):
    kn = repo / "results" / "integrated" / "key_numbers.tsv"
    kn.write_text(kn.read_text() + "g_range\t245-253\trange\tok\ng_text\tone form only\ttext\tok\n")
    textlib._STATE.clear()
    out, used, errs = textlib.substitute("{num:g_range:rng} Mb; {num:g_text}; {num:n_genes}")
    assert out == "245–253 Mb; one form only; 12,356" and not errs


def test_study_names_one_form(repo):
    d = repo / "workflow" / "18_figures" / "figstyle" / "data"
    d.mkdir(parents=True, exist_ok=True)
    (d / "studies.tsv").write_text("study_code\tdisplay\tcitation\tauthors_three_or_more\n"
                                   "Sadlowski2021_egg\tSadlowski et al. 2021\tSadlowski H et al. 2021 PLoS\tyes\n")
    textlib._STATE.clear()
    assert textlib.study_name("Sadlowski2021_egg") == "Sadlowski et al. 2021"
    assert textlib.study_name("Sadlowski H et al. 2021 PLoS Negl Trop Dis 15:e0009787") == "Sadlowski et al. 2021"
    with pytest.raises(KeyError):
        textlib.study_name("Nobody2020_x")


def test_docx_proof(repo):
    res = tablelib.write_table("Table1", pd.DataFrame({"g": ["A", "A", "B"], "a": ["x", "y", "z"], "b": [1, 2, 3]}),
                               title="t", group_column="g")
    r = tablelib.docx_proof(res["docx"], json.loads(res["lint"].read_text()))
    assert r["ok"], r["problems"]
    assert r["pandoc_tables"][0] == dict(header=True, rows=3, spanners=2, columns=2)


def test_every_table_script_uses_a_key_of_the_map():
    """table scripts name their product by the key of FIGURE_SET_FINAL.tsv, never by a typed number"""
    import re as _re
    here = Path(__file__).resolve().parents[1] / "tables"
    for f in sorted(here.glob("t*.py")):
        src = f.read_text()
        assert _re.search(r'^KEY = "t[s]?_[a-z0-9_]+"$', src, flags=_re.M), f.name
        assert "product_id(KEY)" in src, f.name
        assert not _re.search(r'"Table[S]?\d+"', src), f"{f.name} types a table number"


# ------------------------------------------------------------------------------------------------ legends, numbers
def test_legends_by_key_checks(repo):
    """legends are fragments named by key, assembled in map order; refs and nums resolved; word count, panel letters
    (against the plotted data), wording, typed references and missing fragments are errors"""
    f = repo / "figures"
    (f / "legends").mkdir(parents=True)
    (f / "final").mkdir(parents=True)
    (f / "FIGURE_SET_FINAL.tsv").write_text(
        "key\tnew_id\tkind\n"
        "design\tFig1\tmain\n"
        "locus\tFig2\tmain\n"
        "s_contigs\tFigS1\tsupplementary\n"
        "s_single\tFigS2\tsupplementary\n"
        "t_material\tTable1\tmain table\n")
    (f / "final" / "Fig1_data.tsv").write_text("panel\tvalue\nA\t1\nB (note)\t12356\n")
    (f / "final" / "Fig2_data.tsv").write_text("panel\tvalue\nA\t2\nB\t3\n")
    (f / "final" / "FigS2_data.tsv").write_text("panel\tvalue\nA\t4\n")
    body = " ".join(["word"] * 120)
    (f / "legends" / "design.md").write_text(
        f"**Design**\n\n(A) n = {{num:n_genes}} genes; {body}.\n\n(B) shift {{num:delta:1}}; see {{ref:locus.B}} "
        "and {ref:t_material}.\n")
    (f / "legends" / "locus.md").write_text("**Locus**\n\n(A) Only A, but B is drawn; nothing absent; 777.\n")
    (f / "legends" / "s_single.md").write_text("**Single**\n\n(A) a single-panel figure names no letter; Fig 3 typed.\n")
    (f / "legends" / "stray.md").write_text("**Stray**\n")
    r = build_legends.build()
    text = (f / "legends.md").read_text()
    assert [x["key"] for x in r["results"]] == ["design", "locus", "s_single"]
    assert text.index("**Fig 1. Design.**") < text.index("**Fig 2. Locus.**") < text.index("**Fig S2. Single.**")
    assert "n = 12,356 genes" in text and "see Fig 2B and Table 1" in text
    assert "status" not in text and "UNRESOLVED" not in text
    res = {x["key"]: x for x in r["results"]}
    assert not res["design"]["errors"], res["design"]["errors"]
    assert any("panel letters" in e for e in res["locus"]["errors"])
    assert any("absent" in e for e in res["locus"]["errors"])
    assert any("777" in w for w in res["locus"]["warnings"])           # a number not in the plotted data
    assert any("panel letters" in e for e in res["s_single"]["errors"])
    assert any("typed cross-reference" in e for e in res["s_single"]["errors"])
    assert r["missing"] == ["s_contigs"] and r["stray"] == ["stray"]
    (f / "legends" / "locus.md").write_text("**Locus**\n\n(A, B) " + " ".join(["w"] * 320) + ".\n")
    r = build_legends.build()
    assert any("limit 300" in e for x in r["results"] if x["key"] == "locus" for e in x["errors"])   # 300 for every kind
    assert build_legends.main([]) == 1


def test_check_numbers(repo, capsys):
    fin, dr = repo / "figures" / "final", repo / "figures" / "draft"
    fin.mkdir(parents=True)
    dr.mkdir(parents=True)
    (fin / "Fig1.lint.json").write_text(json.dumps({"numbers": {"n_genes": "12356", "delta": -0.25}}))
    (fin / "Fig2.lint.json").write_text(json.dumps({"fonts": []}))          # no numbers field: tolerated
    (dr / "Fig3.lint.json").write_text(json.dumps({"numbers": {"n_genes": 12000}}))
    assert check_numbers.main([]) == 0
    assert "STALE NUMBER figures/draft/Fig3.lint.json: n_genes: recorded 12000, current 12356" in capsys.readouterr().out
    (fin / "Fig4.lint.json").write_text(json.dumps({"numbers": {"n_genes": {"value": 1}, "pend": 3}}))
    assert check_numbers.main([]) == 1
    out = capsys.readouterr().out
    assert "figures/final/Fig4.lint.json: n_genes: recorded 1, current 12356" in out
    assert "figures/final/Fig4.lint.json: pend: key number has status 'pending'" in out


# ------------------------------------------------------------------------------------------------ build_all.sh
FIG_SCRIPT = """\
import json, sys
import figio

def main():
    {body}

if __name__ == "__main__":
    figio.main_guard(main, "{pid}")
"""
GOOD_BODY = """df = figio.load("{inp}")
    out = figio.outdir()
    (out / "{pid}.pdf").write_bytes(b"%PDF-1.4 fixture")
    df.to_csv(out / "{pid}_data.tsv", sep="\\t", index=False)
    (out / "{pid}.lint.json").write_text(json.dumps({{"numbers": {{"n_genes": "12356"}}}}))"""
TABLE_SCRIPT = """\
import figio, tablelib

def main():
    df = figio.load("src_ok")
    tablelib.write_table("Table1", df, title="Material ({num:n_genes} genes)")

if __name__ == "__main__":
    figio.main_guard(main, "Table1")
"""
DERIVE_SCRIPT = """\
import figio
df = figio.load("src_ok")
df["b"] = df["a"] * 2
out = figio.REPO / "figures" / "derived" / "der.tsv"
out.parent.mkdir(parents=True, exist_ok=True)
df.to_csv(out, sep="\\t", index=False)
"""


def _setup_build(repo: Path) -> None:
    fd = repo / "workflow" / "18_figures"
    write_tsv(repo, "results/src_ok.tsv", pd.DataFrame({"a": [1, 2]}), mtime=NOW - timedelta(minutes=30))
    write_tsv(repo, "results/src_old.tsv", pd.DataFrame({"a": [1]}), mtime=OLD)
    write_registry(repo, [
        row("src_ok", "results/src_ok.tsv", cols="a", used_by="FigA,Table1"),
        row("src_old", "results/src_old.tsv", dep="1", used_by="FigC"),
        row("src_missing", "", producer="team WP2-B", status="pending", used_by="FigB"),
        row("der", "figures/derived/der.tsv", cols="a,b", producer="derive/mk_der.py", used_by="FigE",
            note="doubles a; from=src_ok"),
    ])
    (fd / "derive").mkdir()
    (fd / "derive" / "mk_der.py").write_text(DERIVE_SCRIPT)
    set_mtime(fd / "derive" / "mk_der.py", NOW - timedelta(hours=1))
    scripts = {"FigA": GOOD_BODY.format(inp="src_ok", pid="FigA"),
               "FigB": 'figio.load("src_missing")',
               "FigC": 'figio.load("src_old")',
               "FigD": 'figio.load("src_ok"); raise RuntimeError("drawing failed")',
               "FigE": GOOD_BODY.format(inp="der", pid="FigE")}
    lines = ["figure_id\tscript\twidth_class\theight_mm\tcolour_scale\tallow_raster\tinputs\tplan_status\tnote"]
    for pid, body in scripts.items():
        (fd / f"{pid.lower()}.py").write_text(FIG_SCRIPT.format(body=body, pid=pid))
        lines.append(f"{pid}\t{pid.lower()}.py\tW2\t100\tnone\t0\t\tplanned\t")
    lines.append("FigZ\tfigz_missing.py\tW2\t100\tnone\t0\t\tplanned\t")
    (fd / "figures.tsv").write_text("\n".join(lines) + "\n")
    (fd / "tables").mkdir()
    (fd / "tables" / "table1.py").write_text(TABLE_SCRIPT)
    (fd / "tables.tsv").write_text("table_id\tscript\tinputs\tnote\nTable1\ttables/table1.py\tsrc_ok\t\n")
    lg = repo / "figures" / "legends"
    lg.mkdir(parents=True)
    (repo / "figures" / "FIGURE_SET_FINAL.tsv").write_text(
        "key\tnew_id\tkind\n" + "".join(f"fig_{x.lower()}\tFig{x}\tmain\n" for x in "ABCDEZ")
        + "t_one\tTable1\tmain table\n")
    (lg / "fig_a.md").write_text("**Legend A**\n\nWith {num:n_genes} genes.")
    # an earlier rendering of FigB (now pending) sits in final/
    (repo / "figures" / "final").mkdir(parents=True)
    (repo / "figures" / "final" / "FigB.pdf").write_text("old FigB")


def _run_build(repo: Path, *args: str) -> subprocess.CompletedProcess:
    env = os.environ.copy()
    env.update(FIG_REPO=str(repo), FIGIO_NO_FIGSTYLE="1", PYTHONDONTWRITEBYTECODE="1")
    env.pop("FIG_DRAFT", None)
    env.pop("FIG_BUILD_ID", None)
    return subprocess.run(["bash", str(CODE / "build_all.sh"), *args], env=env, capture_output=True, text=True,
                          timeout=600)


STATUS_COLS = ["product_id", "kind", "status", "reason", "stale_or_missing_inputs", "validator", "outdir", "script",
               "time", "freeze_id"]


def _status(repo: Path, mode: str = "strict") -> dict:
    name = "BUILD_STATUS.tsv" if mode == "strict" else "BUILD_STATUS_draft.tsv"
    df = pd.read_csv(repo / "figures" / name, sep="\t", dtype=str, keep_default_na=False)
    cross = (["draft_status", "draft_rendered", "draft_outdir", "draft_reason", "draft_time"] if mode == "strict"
             else ["strict_status", "strict_reason", "strict_time"])
    assert list(df.columns) == STATUS_COLS + cross
    return {r["product_id"]: r for r in df.to_dict("records")}


def test_build_all_fixture(repo):
    _setup_build(repo)
    p = _run_build(repo, "--no-validate")
    assert p.returncode == 1, p.stdout + p.stderr          # FigD and FigZ are ERROR
    st = _status(repo)
    assert st["der"]["status"] == "UPDATED" and st["der"]["kind"] == "derived"
    assert st["FigA"]["status"] == "FINAL" and st["FigA"]["outdir"] == "figures/final"
    assert st["FigA"]["validator"].startswith("skipped")
    assert st["FigB"]["status"] == "PENDING" and "src_missing" in st["FigB"]["reason"]
    assert st["FigB"]["stale_or_missing_inputs"] == "src_missing"
    assert st["FigC"]["status"] == "STALE" and st["FigC"]["stale_or_missing_inputs"] == "src_old"
    assert st["FigD"]["status"] == "ERROR" and "drawing failed" in st["FigD"]["reason"]
    assert st["FigE"]["status"] == "FINAL"
    assert st["FigZ"]["status"] == "ERROR" and "not found" in st["FigZ"]["reason"]
    assert st["Table1"]["status"] == "FINAL" and st["Table1"]["outdir"] == "tables"
    assert all(r["freeze_id"] == "freeze1" for r in st.values())
    for ext in ("tsv", "md", "docx", "lint.json"):
        assert (repo / "tables" / f"Table1.{ext}").exists()
    assert not (repo / "figures" / "final" / "FigB.pdf").exists()
    assert list((repo / "figures" / "superseded").glob("*/figures/final/FigB.pdf"))
    assert "12,356" in (repo / "figures" / "legends.md").read_text()
    assert "BUILD FAILED" in p.stdout and "FigD" in p.stdout
    assert not list(repo.rglob("__pycache__"))

    # second build: the derived table is current; FigA's input becomes stale -> its final files are moved away;
    # a key number changed -> check_numbers reports the FigE lint record in final/
    write_registry(repo, [
        row("src_ok", "results/src_ok.tsv", cols="a", used_by="FigA,Table1"),
        row("src_old", "results/src_old.tsv", dep="1", used_by="FigC"),
        row("src_missing", "", used_by="FigB"),
        row("der", "figures/derived/der.tsv", cols="a,b", producer="derive/mk_der.py", used_by="FigE",
            note="from=src_ok"),
    ])
    nb_reg = (repo / "workflow" / "18_figures" / "inputs.tsv").read_text().replace(
        "src_ok\tresults/src_ok.tsv\ttsv\ta\t0\t\t", f"src_ok\tresults/src_ok.tsv\ttsv\ta\t0\t{NOW.isoformat()}\t")
    (repo / "workflow" / "18_figures" / "inputs.tsv").write_text(nb_reg)
    p2 = _run_build(repo, "--no-validate", "--only", "FigA,FigE")
    st2 = _status(repo)
    assert st2["der"]["status"] == "CURRENT", p2.stdout
    assert st2["FigA"]["status"] == "STALE"
    assert not (repo / "figures" / "final" / "FigA.pdf").exists()
    assert len(list((repo / "figures" / "superseded").glob("*/figures/final/FigA.pdf"))) == 1
    assert st2["FigD"]["status"] == "ERROR"            # rows of products not rebuilt are kept
    # draft mode: FigA renders to draft from its stale input; der is stale (its source is stale) -> FigE draft too
    p3 = _run_build(repo, "--no-validate", "--draft", "--only", "FigA,FigE")
    st3 = _status(repo, "draft")
    assert st3["FigA"]["status"] == "DRAFT" and st3["FigA"]["outdir"] == "figures/draft", p3.stdout
    assert st3["FigE"]["status"] == "DRAFT"
    assert st3["FigA"]["strict_status"] == "STALE"          # the honest strict status beside the draft render
    assert not (repo / "figures" / "final" / "FigE.pdf").exists()
    assert p3.returncode == 0, p3.stdout + p3.stderr
    # the strict file keeps the strict status and shows the draft render beside it
    st4 = _status(repo, "strict")
    assert st4["FigA"]["status"] == "STALE" and st4["FigA"]["draft_status"] == "DRAFT"
    assert st4["FigA"]["draft_rendered"] == "yes" and st4["FigA"]["draft_outdir"] == "figures/draft"
    assert st4["FigB"]["draft_status"] == "not run" and st4["FigB"]["draft_rendered"] == "no"


# ------------------------------------------------------------------------------------------------ report gate
REPORT_FIG = """\
import json, sys
import figio

def main():
    figio.require_report("reads_locus")
    df = figio.load("src_ok")
    out = figio.outdir()
    (out / "FigR.pdf").write_bytes(b"%PDF-1.4 fixture")

if __name__ == "__main__":
    figio.main_guard(main, "FigR")
"""


def _setup_report(repo: Path) -> Path:
    fd = repo / "workflow" / "18_figures"
    write_tsv(repo, "results/read_based/src_ok.tsv", pd.DataFrame({"a": [1, 2]}))
    write_registry(repo, [row("src_ok", "results/read_based/src_ok.tsv", cols="a", used_by="FigR")])
    (fd / "reports.tsv").write_text("# gates\nteam\tpath\tnote\n"
                                    "reads_locus\treviews/round2/implementation/team_reads_locus.md\tfixture\n")
    (fd / "figr.py").write_text(REPORT_FIG)
    return fd / "figr.py"


def _run_script(repo: Path, script: Path, draft: bool) -> subprocess.CompletedProcess:
    env = os.environ.copy()
    env.update(FIG_REPO=str(repo), FIGIO_NO_FIGSTYLE="1", PYTHONDONTWRITEBYTECODE="1", PYTHONPATH=str(CODE),
               FIG_DRAFT="1" if draft else "0")
    return subprocess.run([sys.executable, "-B", str(script)], env=env, capture_output=True, text=True, timeout=120,
                          cwd=script.parent)


def test_require_report_strict_draft_and_present(repo, monkeypatch):
    script = _setup_report(repo)
    # in process: strict raises PendingInput named report:<team>; draft records the reason and goes to draft
    with pytest.raises(figio.PendingInput) as e:
        figio.require_report("reads_locus")
    assert e.value.name == "report:reads_locus"
    assert e.value.reason == "team report not yet written: reviews/round2/implementation/team_reads_locus.md"
    with pytest.raises(figio.RegistryError):
        figio.require_report("no_such_team")
    monkeypatch.setenv("FIG_DRAFT", "1")
    figio.reset()
    figio.require_report("reads_locus")
    figio.load("src_ok")
    st, reasons = figio.state()
    assert st == "DRAFT" and any("report:reads_locus: team report not yet written" in r for r in reasons)
    monkeypatch.delenv("FIG_DRAFT")
    figio.reset()
    # as a script: strict exit 3 PENDING with no files in final/; draft exit 0 DRAFT with the reason in the record
    p = _run_script(repo, script, draft=False)
    assert p.returncode == figio.EXIT_PENDING, p.stdout + p.stderr
    assert "PENDING FigR: report:reads_locus: team report not yet written" in p.stdout
    rec = json.loads((repo / "figures" / "status" / "FigR.json").read_text())
    assert rec["status"] == "PENDING" and rec["pending_input"] == "report:reads_locus"
    assert not (repo / "figures" / "final" / "FigR.pdf").exists()
    p = _run_script(repo, script, draft=True)
    assert p.returncode == 0, p.stdout + p.stderr
    rec = json.loads((repo / "figures" / "status" / "FigR.json").read_text())
    assert rec["status"] == "DRAFT" and rec["outdir"] == "figures/draft"
    assert any("report:reads_locus" in r for r in rec["reasons"])
    assert rec["report_gates"][0]["present"] is False
    assert (repo / "figures" / "draft" / "FigR.pdf").exists() and not (repo / "figures" / "final" / "FigR.pdf").exists()
    # the report exists: strict run goes to final, the draft copy is moved away
    rp = repo / "reviews" / "round2" / "implementation" / "team_reads_locus.md"
    rp.parent.mkdir(parents=True)
    rp.write_text("# report\n")
    p = _run_script(repo, script, draft=False)
    assert p.returncode == 0, p.stdout + p.stderr
    rec = json.loads((repo / "figures" / "status" / "FigR.json").read_text())
    assert rec["status"] == "FINAL" and rec["report_gates"][0]["present"] is True and rec["report_gates"][0]["sha256"]
    assert not (repo / "figures" / "draft" / "FigR.pdf").exists()


def test_check_cli_shows_report_gate(repo, capsys):
    _setup_report(repo)
    assert figio.main(["--check"]) == 0
    out = capsys.readouterr().out
    assert "PENDING  FigR: team report missing ['report:reads_locus" in out
    assert figio.main(["--check", "--draft"]) == 0
    assert "DRAFT    FigR: team report missing" in capsys.readouterr().out


def test_build_reports_gate_not_scripted_and_both_modes(repo):
    _setup_build(repo)
    _setup_report(repo)
    lines = (repo / "workflow" / "18_figures" / "figures.tsv").read_text().splitlines()
    lines = [ln for ln in lines if not ln.startswith(("FigD", "FigZ"))] + ["FigR\tfigr.py\tW2\t100\tnone\t0\t\tplanned\t"]
    (repo / "workflow" / "18_figures" / "figures.tsv").write_text("\n".join(lines) + "\n")
    write_registry(repo, [
        row("src_ok", "results/read_based/src_ok.tsv", cols="a", used_by="FigA,FigR,Table1"),
        row("src_old", "results/src_old.tsv", dep="1", used_by="FigC"),
        row("src_missing", "", producer="team WP2-B", status="pending", used_by="FigB"),
        row("der", "figures/derived/der.tsv", cols="a,b", producer="derive/mk_der.py", used_by="FigE",
            note="from=src_ok"),
    ])
    # planned products come from the binding map (FigQ and TableS9 have no script yet)
    m = repo / "figures" / "FIGURE_SET_FINAL.tsv"
    m.write_text(m.read_text() + "fig_q\tFigQ\tmain\nfig_r\tFigR\tmain\nts_nine\tTableS9\tsupplementary table\n")
    p = _run_build(repo, "--no-validate")
    st = _status(repo)
    assert st["FigR"]["status"] == "PENDING" and "report:reads_locus" in st["FigR"]["stale_or_missing_inputs"], p.stdout
    assert st["FigQ"]["status"] == "NOT SCRIPTED" and st["TableS9"]["status"] == "NOT SCRIPTED"
    assert st["FigA"]["status"] == "FINAL" and "Table1" in st and st["Table1"]["status"] == "FINAL"
    assert not (repo / "figures" / "final" / "FigR.pdf").exists()
    assert p.returncode == 0, p.stdout + p.stderr           # PENDING / STALE / NOT SCRIPTED are not errors
    p = _run_build(repo, "--no-validate", "--draft")
    sd = _status(repo, "draft")
    assert sd["FigR"]["status"] == "DRAFT" and sd["FigR"]["strict_status"] == "PENDING"
    assert "report:reads_locus" in sd["FigR"]["reason"]
    st = _status(repo)
    assert st["FigR"]["status"] == "PENDING" and st["FigR"]["draft_rendered"] == "yes"
    assert (repo / "figures" / "draft" / "FigR.pdf").exists() and not (repo / "figures" / "final" / "FigR.pdf").exists()
    assert (repo / "figures" / "legends.md").exists()         # legends only; statuses are in BUILD_STATUS / status_table
    # --skip: a product another coder is writing is not run, its row is kept
    p = _run_build(repo, "--no-validate", "--skip", "FigR")
    assert "skipped (--skip): FigR" in p.stdout
    assert _status(repo)["FigR"]["status"] == "PENDING"


def test_real_read_based_scripts_call_the_report_gate():
    """every figure/table script of the real repository that reads results/read_based/ (directly or through a derived
    table) calls figio.require_report("reads_locus") as the first statement of main() (CONTRIBUTING 6.6)"""
    import ast
    sys.path.insert(0, str(CODE / "inventory"))
    import script_inputs as si
    if os.environ.get("FIG_REPO"):
        pytest.skip("FIG_REPO points at another repository")
    rb = si.read_based_products()
    assert {"Fig3", "Fig4", "Table2", "TableS6"} <= set(rb)
    prods = si.products()
    bad = []
    for pid in rb:
        tree = ast.parse((CODE / prods[pid]).read_text())
        main = [n for n in tree.body if isinstance(n, ast.FunctionDef) and n.name == "main"]
        body = main[0].body if main else []
        if body and isinstance(body[0], ast.Expr) and isinstance(body[0].value, ast.Constant):
            body = body[1:]
        first = ast.unparse(body[0]) if body else ""
        if first != "figio.require_report('reads_locus')":
            bad.append(f"{pid} ({prods[pid]}): first statement of main() is {first!r}")
    assert not bad, "\n".join(bad)
