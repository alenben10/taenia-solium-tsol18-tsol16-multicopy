"""Tests of the generic keyed-document renderer (workflow/11_integration/13_render_keyed_docs.py) and of the round-2
response source it renders (workflow/11_integration/keyed_docs/).

Synthetic documents live in tmp_path (nothing is written into the repository). The real-source tests parse the
registered sources and run the structural validator of the response table without needing the key table; the
key-coverage test runs only against a round-2 key table (column key_table present) and lists every missing key.
Run: python -B -m pytest -q -p no:cacheprovider workflow/11_integration/tests/test_keyed_docs.py
"""
import importlib.util
import re
import sys
from pathlib import Path

import pytest

sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parents[1]
ROOT = HERE.parents[1]
_spec = importlib.util.spec_from_file_location("render_keyed_docs", HERE / "13_render_keyed_docs.py")
kd = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(kd)

KEY_HEAD = "name\tvalue\tdefinition\tsource_file\tscript\tstatus\n"
GUARDED = [ROOT, ROOT / "reviews" / "round2", ROOT / "results" / "integrated" / "work"]


def _listing():
    side = ROOT / kd.SIDE_DIR
    return ({str(d): sorted(p.name for p in d.iterdir()) for d in GUARDED if d.exists()},
            sorted(str(p) for p in side.rglob("*")) if side.exists() else [])


@pytest.fixture(autouse=True)
def _nothing_written_into_the_repository():
    before = _listing()
    yield
    assert _listing() == before, "a test wrote into the repository"


def write(p: Path, text: str) -> Path:
    p.parent.mkdir(parents=True, exist_ok=True)
    p.write_text(text, encoding="utf-8")
    return p


def keytable(path: Path, rows) -> Path:
    return write(path, KEY_HEAD + "".join(f"{n}\t{v}\td\ts\tx\t{st}\n" for n, v, st in rows))


def make_root(tmp_path: Path, docs, keys=None) -> Path:
    """tmp repository: registry + sources; docs = [(doc_id, kind, source_rel, source_text|None, output, validator,
    options)]."""
    root = tmp_path / "repo"
    reg = ["doc_id\tkind\tsource\toutput\tvalidator\toptions"]
    for did, kind, src, text, out, val, opt in docs:
        if text is not None:
            write(root / src, text)
        reg.append("\t".join([did, kind, src, out, val, opt]))
    write(root / kd.REGISTRY, "# test registry\n" + "\n".join(reg) + "\n")
    keytable(root / "keys.tsv", keys or [("n_genes", "42", "ok"), ("loci_hua", "pending_phase_B", "pending_phase_B"),
                                         ("gated", "17", "pending_phase_B"), ("old_key", "7", "withdrawn"),
                                         ("percounts", "3", "not_reported"), ("sentence", 'a "quoted" text', "ok")])
    return root


def run(root, **kw):
    kw.setdefault("quiet", True)
    kw.setdefault("env", {})
    return kd.run(root, keys_path=root / "keys.tsv", **kw)


# ------------------------------------------------------------------------------------------------ placeholders
def test_known_and_pending_keys(tmp_path):
    root = make_root(tmp_path, [("d", "md", "src/d.md", "A {{n_genes}} B {{ loci_hua }} C {{gated}}\n", "out/d.md", "", "")])
    assert run(root) == 0
    assert (root / "out/d.md").read_text() == "A 42 B pending (phase B) C pending (phase B)\n"
    side = (root / kd.side_logical("out/d.md")).read_text()
    assert side.splitlines()[0] == "key\tvalue\tstatus"
    assert "loci_hua\tpending (phase B)\tpending_phase_B" in side and "n_genes\t42\tok" in side


def test_unknown_keys_are_all_listed_and_nothing_is_written(tmp_path, capsys):
    root = make_root(tmp_path, [("a", "md", "a.md", "{{nope_1}} {{n_genes}}\n", "out/a.md", "", ""),
                                ("b", "md", "b.md", "{{nope_2}} {{nope_1}}\n", "out/b.md", "", "")])
    assert kd.run(root, keys_path=root / "keys.tsv", quiet=False, env={}) == 2
    err = capsys.readouterr().err
    assert "UNKNOWN KEY: nope_1  in a, b" in err and "UNKNOWN KEY: nope_2  in b" in err and "2 unknown key(s)" in err
    assert not (root / "out/a.md").exists()


def test_allow_missing_renders_markers(tmp_path):
    root = make_root(tmp_path, [("a", "md", "a.md", "x {{nope}} y\n", "out/a.md", "", "")])
    assert run(root, allow_missing=True) == 0
    assert (root / "out/a.md").read_text() == "x [[MISSING KEY: nope]] y\n"


@pytest.mark.parametrize("key", ["old_key", "percounts"])
def test_forbidden_status_is_an_error(tmp_path, key):
    root = make_root(tmp_path, [("a", "md", "a.md", "{{" + key + "}}\n", "out/a.md", "", "")])
    assert run(root) == 2
    assert not (root / "out/a.md").exists()


def test_old_and_removed_namespaces(tmp_path):
    root = make_root(tmp_path, [("a", "md", "a.md", "{{old:n_genes}} -> {{n_genes}}; {{removed:gone}}\n", "o.md", "", "")])
    write(root / "key_numbers_changes.tsv", "name\told_name\told_value\tnew_value\nn_genes\tn_genes\t40\t42\n")
    write(root / "key_numbers_removed.tsv", "name\told_value\told_status\nGone\t1\tok\ngone\t9\tok\n")
    assert run(root) == 0
    assert (root / "o.md").read_text() == "40 -> 42; 9\n"


# ------------------------------------------------------------------------------------------------ tsv documents
def test_tsv_cells_substituted_and_quotes_kept_raw(tmp_path):
    src = "# comment line\nid\ttext\nA\tn = {{n_genes}}; {{sentence}}\nB\t\n"
    root = make_root(tmp_path, [("t", "tsv", "t.src.tsv", src, "out/t.tsv", "", "")])
    assert run(root) == 0
    assert (root / "out/t.tsv").read_text() == 'id\ttext\nA\tn = 42; a "quoted" text\nB\t\n'


@pytest.mark.parametrize("bad", ["two\tcells", "two\nlines"])
def test_tsv_value_with_tab_or_newline_is_an_error(bad):
    # a tab or newline inside a value cannot come through a TSV key table; the cell check is exercised directly
    res = kd.Resolver({"v": (bad, "ok")}, {})
    with pytest.raises(kd.RenderError):
        kd.render_tsv("id\ttext\nA\t{{v}}\n", res, "t")


def test_tsv_row_with_wrong_cell_count_is_an_error(tmp_path):
    root = make_root(tmp_path, [("t", "tsv", "t.tsv", "id\ttext\nA\tx\textra\n", "o.tsv", "", "")])
    with pytest.raises(kd.RenderError):
        run(root)


# ------------------------------------------------------------------------------------------------ derived
def test_counts_crosstab_rows_and_ids(tmp_path):
    tsv = "id\tround\tstatus\tnote\nP1\t2\tdone\t\nP2\t2\tpartly\tx\nP3\t1\tdone\ty\nP4\t1\tlimitation\t\n"
    md = ("{{count:t}} {{count:t:status=done}} {{count:t:status=done|partly,round=2}} {{count:t:note!=}} "
          "{{count:t:note=}} {{ids:t:status!=done}} {{ids:t:status=rejected}}\n"
          "{{TABLE:crosstab:t:round:status:partly|done}}\n{{TABLE:rows:t:id,note:note!=}}\n")
    root = make_root(tmp_path, [("t", "tsv", "t.tsv", tsv, "o/t.tsv", "", ""),
                                ("c", "counts", "t", None, "o/c.tsv", "", "value=status;dims=round;order=partly|done"),
                                ("s", "md", "s.md", md, "o/s.md", "", "")])
    assert run(root) == 0
    out = (root / "o/s.md").read_text().split("\n")
    assert out[0] == "4 2 2 2 2 P2, P4 none"
    assert out[1] == "| round | partly | done | limitation | total |"
    assert "| 2 | 1 | 1 | 0 | 2 |" in out and "| 1 | 0 | 1 | 1 | 2 |" in out and "| all | 1 | 2 | 1 | 4 |" in out
    assert "| P2 | x |" in out and "| P3 | y |" in out
    c = (root / "o/c.tsv").read_text().splitlines()
    assert c[0] == "dimension\tgroup\tstatus\tn"
    assert c[1:5] == ["overall\tall\tpartly\t1", "overall\tall\tdone\t2", "overall\tall\tlimitation\t1", "overall\tall\ttotal\t4"]
    assert "round\t1\ttotal\t2" in c


def test_derived_reference_to_later_document_is_an_error(tmp_path):
    root = make_root(tmp_path, [("s", "md", "s.md", "{{count:t}}\n", "o/s.md", "", ""),
                                ("t", "tsv", "t.tsv", "id\nP1\n", "o/t.tsv", "", "")])
    with pytest.raises(kd.RenderError):
        run(root)


# ------------------------------------------------------------------------------------------------ idempotence, check
def test_idempotent_and_check_mode(tmp_path):
    root = make_root(tmp_path, [("t", "tsv", "t.tsv", "id\tv\nA\t{{n_genes}}\n", "o/t.tsv", "", ""),
                                ("s", "md", "s.md", "n {{n_genes}}, {{count:t}} rows\n", "o/s.md", "", "")])
    assert run(root, check=True) == 1                      # nothing on disk yet
    assert not (root / "o/s.md").exists()                  # check mode writes nothing
    assert run(root) == 0
    first = {p: p.read_bytes() for p in root.rglob("*") if p.is_file()}
    assert run(root) == 0
    assert first == {p: p.read_bytes() for p in root.rglob("*") if p.is_file()}
    assert run(root, check=True) == 0
    (root / "o/s.md").write_text("edited by hand\n")
    assert run(root, check=True) == 1
    # a rendered output, used as a source, renders to itself (no placeholder left)
    out = (root / "o/t.tsv").read_text()
    assert kd.render_tsv(out, kd.Resolver({}, {}), "x")[2] == out


def test_value_containing_a_placeholder_is_not_expanded_and_is_flagged(tmp_path):
    root = make_root(tmp_path, [("a", "md", "a.md", "{{v}}\n", "o.md", "", "")],
                     keys=[("v", "{{n_genes}}", "ok"), ("n_genes", "42", "ok")])
    assert run(root) == 1
    assert not (root / "o.md").exists()


def test_output_root_override_and_outdir(tmp_path):
    root = make_root(tmp_path, [("a", "md", "a.md", "{{n_genes}}\n", "reviews/x/a.md", "", ""),
                                ("b", "md", "b.md", "{{n_genes}}\n", "results/integrated/b.md", "", "")])
    d = tmp_path / "override"
    keytable(d / "key_numbers.tsv", [("n_genes", "43", "ok")])
    env = {kd.outroot.ENV_OUT: str(d)}
    assert kd.run(root, quiet=True, env=env) == 0           # key table read from the override directory
    assert (d / "_outside/reviews/x/a.md").read_text() == "43\n"
    assert (d / "b.md").read_text() == "43\n"
    assert (d / "work/keyed_docs/reviews/x/a.md.keys.tsv").exists()
    assert not (root / "reviews").exists()
    o = tmp_path / "outdir"
    assert run(root, outdir=o) == 0
    assert (o / "reviews/x/a.md").read_text() == "42\n" and (o / kd.side_logical("reviews/x/a.md")).exists()


def test_registry_errors(tmp_path):
    root = make_root(tmp_path, [("a", "pdf", "a.md", "x\n", "o.md", "", "")])
    with pytest.raises(kd.RenderError):
        run(root)
    root2 = make_root(tmp_path / "2", [("a", "md", "a.md", "x\n", "o.md", "", ""), ("b", "md", "a.md", None, "o.md", "", "")])
    with pytest.raises(kd.RenderError):
        run(root2)
    root3 = make_root(tmp_path / "3", [("a", "md", "a.md", "x\n", "/abs/o.md", "", "")])
    with pytest.raises(kd.RenderError):
        run(root3)


# ------------------------------------------------------------------------------------------------ real sources
def _real_registry():
    return kd.load_registry(ROOT / kd.REGISTRY)


def _response_rows(sub=lambda k: "X"):
    reg = {r["doc_id"]: r for r in _real_registry()}
    text = (ROOT / reg["response_r2"]["source"]).read_text(encoding="utf-8")
    text = kd.PLACEHOLDER.sub(lambda m: sub(m.group(1)), text)
    head, rows = kd.read_tsv_text(text)
    return head, rows


def test_real_registry_and_placeholders_are_well_formed():
    reg = _real_registry()
    assert [r["doc_id"] for r in reg][:3] == ["response_r2", "response_r2_counts", "response_r2_summary"]
    for r in reg:
        if r["kind"] != "counts":
            text = (ROOT / r["source"]).read_text(encoding="utf-8")
            assert "{{" not in kd.PLACEHOLDER.sub("", text) and "}}" not in kd.PLACEHOLDER.sub("", text), r["source"]


def test_real_response_source_passes_the_structural_validator():
    head, rows = _response_rows()
    assert len(rows) == 114
    assert kd.check_response_r2(head, rows, ROOT, env={}) == []


def test_real_response_validator_catches_violations():
    head, rows = _response_rows()
    bad = [dict(r) for r in rows[1:]]                                    # one id missing
    assert any("ids missing" in e for e in kd.check_response_r2(head, bad, ROOT, env={}))
    bad = [dict(r) for r in rows]
    i = next(n for n, r in enumerate(bad) if r["status"] == "writing_stage")
    bad[i]["remaining"] = "Writers: see the triage."                     # guidance not verbatim
    j = next(n for n, r in enumerate(bad) if r["final_decision"] == "superseded")
    bad[j]["status"] = "done"                                            # status not allowed for the decision
    bad[0]["evidence"] = "results/does/not/exist.tsv"
    k = next(n for n, r in enumerate(bad) if r["id"] == "S3-07")       # a locus-layer row (final status after phase B: done)
    bad[k]["status"] = "pending_phase_B"
    bad[k]["status_after_phase_B"] = ""
    errs = kd.check_response_r2(head, bad, ROOT, env={})
    assert any("guidance verbatim" in e for e in errs)
    assert any("not allowed for decision 'superseded'" in e for e in errs)
    assert any("evidence path does not exist" in e for e in errs)
    assert any("pending_phase_B without status_after_phase_B" in e for e in errs)


def test_real_response_statuses_true_to_the_rulings():
    head, rows = _response_rows()
    by = {r["id"]: r for r in rows}
    phase_b_done = (ROOT / "results/loci_next/negctrl/negctrl_summary.tsv").exists() and all(
        (ROOT / f"results/loci_next/{d}/{d}.loci_final.tsv").exists() for d in ("tsol_hua", "tsol_pun"))
    for i in ("S3-07", "S3-08", "S3-09", "R1-29", "R1-32"):              # locus layer: pending until phase B, then done
        assert by[i]["status"] == ("done" if phase_b_done else "pending_phase_B"), i
    assert by["S1-24"]["status"] == "writing_stage" and by["R1-19"]["status"] == "limitation"   # ruling 7
    assert by["S3-06"]["status"] == "owner_decision"


def test_every_referenced_key_exists_in_a_round2_key_table():
    kp = kd.keys_location()[0]
    if not kp.exists():
        pytest.skip(f"no key table at {kp}")
    head = kp.read_text(encoding="utf-8").split("\n", 1)[0].split("\t")
    if "key_table" not in head:
        pytest.skip("key table is the round-1 table (no key_table column): run module 11 first")
    keys = kd.load_keys(kp)
    refs = set()
    for r in _real_registry():
        if r["kind"] != "counts":
            for m in kd.PLACEHOLDER.finditer((ROOT / r["source"]).read_text(encoding="utf-8")):
                k = m.group(1).strip()
                if not re.match(r"^(count|ids|TABLE):", k):
                    refs.add(k)
    missing = sorted(k for k in refs if k not in keys)
    assert not missing, f"{len(missing)} referenced key(s) missing from {kp}: {missing}"
