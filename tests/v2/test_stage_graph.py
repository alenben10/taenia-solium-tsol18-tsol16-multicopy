"""The stage table describes the REAL graph (review points S3-03, S3-27; WP2-D).

Driven by the scripted scan workflow/repo_tools/scan_stage_graph.py (string literals / path joins of every stage
script; limits in its docstring). Fast (a few seconds), reads only; writes nothing into the repository.
FOR THE FINAL-INTEGRATION LEAD: ALLOW must be emptied (fix the script or declare the edge), see workflow/REGENERATE.md.
"""
from __future__ import annotations

import importlib.util
import re
from pathlib import Path

import pytest

REPO = Path(__file__).resolve().parents[2]
_spec = importlib.util.spec_from_file_location("scan_stage_graph", REPO / "workflow/repo_tools/scan_stage_graph.py")
sg = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(sg)

# (reader script, via_path): edges that violate the declared graph TODAY, owned by other teams or false positives of
# the scan. Emptied by the final integration (R, 2026-12-13): the one former entry (52_joint_copy_number.py naming
# results/integrated/key_numbers.tsv as the old_file of its superseded-files register, not a read) is declared as a
# label-only feedback input of 12_reads in workflow/stages.tsv (column feedback_inputs), so the scan classifies it
# `feedback` and it no longer needs an exemption.
ALLOW: dict = {}


# stage-11 outputs read by a stage that is NOT re-run in pass 2, with the reason
NOT_PASS2 = {
    ("10_antigen_family", "data/proteomes/tsol_gb__tsol_wbps.crosswalk.validated.tsv"):
        "module 10 defines membership and is not regenerated (changes only through a new freeze); the crosswalk is "
        "module 11 step 01 and depends only on the 01 proteomes, not on any membership",
}


@pytest.fixture(scope="module")
def table():
    return sg.read_stage_table(REPO / "workflow/stages.tsv")


@pytest.fixture(scope="module")
def edges():
    e, _ = sg.scan(REPO)
    return e


def test_every_dependency_exists_and_is_earlier(table):
    ids = [r["stage_id"] for r in table]
    assert len(ids) == len(set(ids))
    for i, r in enumerate(table):
        for d in sg.split_list(r["depends_on"]):
            assert d in ids, (r["stage_id"], d)
            assert ids.index(d) < i, f"{r['stage_id']} depends on the later row {d}"


def test_declared_graph_without_feedback_is_acyclic(table):
    deps = {r["stage_id"]: set(sg.split_list(r["depends_on"])) for r in table}
    state = {}

    def visit(s, path=()):
        if state.get(s) == 1:
            raise AssertionError("cycle: " + " -> ".join(path + (s,)))
        if state.get(s) == 2:
            return
        state[s] = 1
        for d in deps.get(s, ()):
            visit(d, path + (s,))
        state[s] = 2
    for s in deps:
        visit(s)


def test_pass_and_feedback_columns(table):
    for r in table:
        assert r.get("pass") in ("1", "2", "1+2", "-"), (r["stage_id"], r.get("pass"))
        fbs = sg.parse_feedback(r.get("feedback_inputs"))
        assert len(fbs) == len(sg.split_list(r.get("feedback_inputs"))), f"{r['stage_id']}: unparsable feedback_inputs"
        ids = {x["stage_id"] for x in table}
        for path, writer, steps in fbs:
            assert writer in ids and steps, (r["stage_id"], path, writer)
            if writer == "11_integration" and (r["stage_id"], path) not in NOT_PASS2:   # a stage-11 input is a pass-2 input
                assert "2" in r["pass"], f"{r['stage_id']} reads stage-11 output {path} but is not in pass 2"


def test_every_feedback_edge_is_declared(edges):
    bad = [e for e in edges if e["kind"] == "feedback_undeclared"
           and (e["script_line"].rsplit(":", 1)[0], e["via_path"]) not in ALLOW]
    assert not bad, "feedback edges not in feedback_inputs:\n" + "\n".join(
        f"{e['from_stage']} -> {e['to_stage']} {e['via_path']} ({e['script_line']})" for e in bad)


def test_scripts_read_only_ancestors_or_declared_feedback(edges):
    bad = [e for e in edges if e["kind"] in ("undeclared", "feedback_undeclared")
           and (e["script_line"].rsplit(":", 1)[0], e["via_path"]) not in ALLOW]
    assert not bad, "reads of non-ancestor stages (add to depends_on or feedback_inputs):\n" + "\n".join(
        f"{e['from_stage']} -> {e['to_stage']} {e['via_path']} ({e['script_line']})" for e in bad[:30])


def test_allow_list_entries_still_exist(edges):
    seen = {(e["script_line"].rsplit(":", 1)[0], e["via_path"]) for e in edges}
    stale = [k for k in ALLOW if k not in seen]
    assert not stale, f"remove from ALLOW (no longer found): {stale}"


def test_every_stage_directory_has_a_row(table):
    dirs = {r["directory"] for r in table}
    missing = [p.name for p in (REPO / "workflow").iterdir()
               if p.is_dir() and re.match(r"\d\d", p.name) and f"workflow/{p.name}" not in dirs]
    assert not missing, f"workflow directories without a row in workflow/stages.tsv: {missing}"


def test_two_pass_order_is_printed():
    import subprocess
    p = subprocess.run(["bash", str(REPO / "workflow/run_all.sh"), "--list"], capture_output=True, text=True, timeout=120)
    assert p.returncode == 0, p.stderr
    assert "# pass 1" in p.stdout and "# pass 2" in p.stdout and "pass" in p.stdout.splitlines()[0]


def test_classify_toy():
    rows = [dict(stage_id="a", depends_on="", feedback_inputs=""),
            dict(stage_id="b", depends_on="a", feedback_inputs="results/c/x.tsv <- c [s1]"),
            dict(stage_id="c", depends_on="b", feedback_inputs="")]
    anc = sg.ancestors(rows)
    fb = {r["stage_id"]: sg.parse_feedback(r["feedback_inputs"]) for r in rows}
    assert sg.classify("b", "a", "results/a/y", anc, fb) == "declared"
    assert sg.classify("b", "c", "results/c/x.tsv", anc, fb) == "feedback"
    assert sg.classify("a", "c", "results/c/z", anc, fb) == "feedback_undeclared"
    assert sg.classify("c", "a", "results/a/z", anc, fb) == "declared"


def test_scanner_sees_joins_constants_and_shell(tmp_path):
    src = ('from pathlib import Path\nR = Path(".")\nOUT = R / "results" / "integrated"\n'
           'def f():\n    """results/adhesome/doc.tsv is a docstring"""\n    x = OUT / "tsol_adhesome_master.tsv"\n'
           '    y = R / f"results/orthology/{1}.tsv"\n')
    refs, _ = sg.scan_python(src)
    paths = {p for p, _, _ in refs}
    assert "results/integrated/tsol_adhesome_master.tsv" in paths and "results/orthology/{}.tsv" in paths
    assert not any("doc.tsv" in p for p in paths)
    refs, _ = sg.scan_text('D=results/expression\nwc -l "$D/x.tsv" > data/rnaseq/out.txt\n# results/no/comment\n', "sh")
    got = {(p, a) for p, _, a in refs}
    assert ("results/expression/x.tsv", "read") in got and ("data/rnaseq/out.txt", "write") in got
    assert not any("results/no" in p for p, _ in got)
