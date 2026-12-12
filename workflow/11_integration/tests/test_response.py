"""Tests of the response-to-reviewers renderer (workflow/11_integration/12_render_response.py).

Runs every check on the real source table (nothing is written into the repository), and two synthetic failures:
a missing referee point and an evidence path that does not exist.
Run: python -m pytest -q -p no:cacheprovider workflow/11_integration/tests/test_response.py
"""
import importlib.util
import sys
from pathlib import Path

sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parents[1]
ROOT = HERE.parents[1]
_spec = importlib.util.spec_from_file_location("render_response", HERE / "12_render_response.py")
rr = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(rr)


def _inputs():
    return rr.load_triage(ROOT), rr.load_points(ROOT), rr.load_keys(ROOT)


def _src_lines():
    return (ROOT / rr.SRC).read_text(encoding="utf-8").split("\n")


def test_real_table_passes_all_checks():
    rows = rr.load_src(ROOT / rr.SRC)
    triage, points, keys = _inputs()
    assert rr.check(rows, triage, points, keys, ROOT) == []
    assert [r["id"] for r in rows] == [t["id"] for t in triage]
    assert len(rows) == 132


def test_real_run_check_only_exit_zero(tmp_path):
    # full run incl. the summary-template lint and the rendered-text check, outputs redirected to tmp
    rc = rr.run(ROOT, out=tmp_path / "r.tsv", counts_out=tmp_path / "c.tsv", summary_out=tmp_path / "s.md",
                check_only=False, quiet=True)
    assert rc == 0
    out = (tmp_path / "r.tsv").read_text(encoding="utf-8")
    assert "{{" not in out                                   # every placeholder resolved
    assert len(out.strip().split("\n")) == 133
    counts = (tmp_path / "c.tsv").read_text(encoding="utf-8").split("\n")
    total = [ln for ln in counts if ln.startswith("overall\tall\ttotal\t")]
    assert total == ["overall\tall\ttotal\t132"]


def test_status_consistent_with_decision():
    rows = rr.load_src(ROOT / rr.SRC)
    for r in rows:
        assert r["status"] in rr.ALLOWED[r["final_decision"]], r["id"]


def test_missing_id_is_reported(tmp_path):
    lines = _src_lines()
    drop = next(i for i, ln in enumerate(lines) if ln.startswith("R2-13\t"))
    src = tmp_path / "src.tsv"
    src.write_text("\n".join(lines[:drop] + lines[drop + 1:]), encoding="utf-8")
    rows = rr.load_src(src)
    errs = rr.check(rows, *_inputs(), ROOT)
    assert any("missing" in e and "R2-13" in e for e in errs), errs
    assert rr.run(ROOT, src=src, check_only=True, quiet=True) == 1


def test_nonexistent_evidence_path_is_reported(tmp_path):
    lines = _src_lines()
    hdr = next(i for i, ln in enumerate(lines) if ln.startswith("id\t"))
    col = lines[hdr].split("\t").index("evidence")
    i = next(i for i, ln in enumerate(lines) if ln.startswith("R1-04\t"))
    f = lines[i].split("\t")
    f[col] = f[col] + "; results/antigen_family/no_such_file_r1.tsv"
    lines[i] = "\t".join(f)
    src = tmp_path / "src.tsv"
    src.write_text("\n".join(lines), encoding="utf-8")
    errs = rr.check(rr.load_src(src), *_inputs(), ROOT)
    assert errs == ["R1-04: evidence path does not exist: results/antigen_family/no_such_file_r1.tsv"]
    assert rr.run(ROOT, src=src, check_only=True, quiet=True) == 1


def test_merged_point_cannot_claim_more_than_canonical(tmp_path):
    lines = _src_lines()
    hdr = next(i for i, ln in enumerate(lines) if ln.startswith("id\t"))
    cols = lines[hdr].split("\t")
    i = next(i for i, ln in enumerate(lines) if ln.startswith("R2-34\t"))      # merged into R1-21 (partly)
    f = lines[i].split("\t")
    assert f[cols.index("final_decision")] == "implement_round2"
    f[cols.index("status")] = "partly"
    lines[i] = "\t".join(f)
    j = next(i for i, ln in enumerate(lines) if ln.startswith("R1-21\t"))
    g = lines[j].split("\t")
    g[cols.index("status")] = "deferred_round2"
    lines[j] = "\t".join(g)
    src = tmp_path / "src.tsv"
    src.write_text("\n".join(lines), encoding="utf-8")
    errs = rr.check(rr.load_src(src), *_inputs(), ROOT)
    assert any(e.startswith("R2-34: status partly claims more than its canonical point R1-21") for e in errs), errs


def test_unknown_key_is_reported(tmp_path):
    lines = _src_lines()
    hdr = next(i for i, ln in enumerate(lines) if ln.startswith("id\t"))
    col = lines[hdr].split("\t").index("result_in_brief")
    i = next(i for i, ln in enumerate(lines) if ln.startswith("R1-05\t"))
    f = lines[i].split("\t")
    f[col] = f[col] + " {{no_such_key_xyz}}"
    lines[i] = "\t".join(f)
    src = tmp_path / "src.tsv"
    src.write_text("\n".join(lines), encoding="utf-8")
    errs = rr.check(rr.load_src(src), *_inputs(), ROOT)
    assert any("unknown key {{no_such_key_xyz}}" in e for e in errs), errs


def test_summary_template_passes_numbers_lint():
    allow = rr.nl.load_allowlist(ROOT / rr.ALLOWLIST)
    text = (ROOT / rr.TEMPLATE).read_text(encoding="utf-8")
    assert rr.nl.lint(text, allow) == []
