"""Strict mode of the module-summary numbers lint (11_lint_summaries.py --strict / ADHESOME_LINT_STRICT=1; S3-05 and
S3-29 items 2-4), on toy inputs in tmp_path: default behaviour unchanged; strict fails (exit 4) on (i) a SUMMARY.md
without registered / linked claims, (ii) a remaining known mismatch, (iii) a key parsed from another module's prose."""
import importlib.util
import sys
from pathlib import Path

import pytest

sys.dont_write_bytecode = True
D = Path(__file__).resolve().parents[1]
spec = importlib.util.spec_from_file_location("lint11_strict_test", D / "11_lint_summaries.py")
L = importlib.util.module_from_spec(spec)
spec.loader.exec_module(L)

CLAIMS_HDR = "file\tclaim_id\tanchor_regex\tkey_name\ttransform\tnote\n"
KEYS_HDR = "name\tvalue\tdefinition\tsource_file\tscript\tstatus\tdefinition_set\n"


def setup(tmp_path, summaries, claims, keys):
    """summaries: {relative path under results/: text}; keys: {name: (value, status)}"""
    res = tmp_path / "results"
    for rel, text in summaries.items():
        (res / rel).parent.mkdir(parents=True, exist_ok=True)
        (res / rel).write_text(text)
    c = tmp_path / "claims.tsv"
    c.write_text(CLAIMS_HDR + "".join("\t".join(r) + "\n" for r in claims))
    k = tmp_path / "key_numbers.tsv"
    k.write_text(KEYS_HDR + "".join(f"{n}\t{v}\tdef\tsrc/{n}.md\ts.py\t{st}\tna\n" for n, (v, st) in keys.items()))
    return ["--claims", str(c), "--key-numbers", str(k), "--results-dir", str(res), "--root", str(tmp_path),
            "--out-dir", str(tmp_path / "out")]


@pytest.fixture(autouse=True)
def _no_env(monkeypatch):
    monkeypatch.delenv(L.ENV_STRICT, raising=False)


def clean_case(tmp_path):
    return setup(tmp_path, {"mod/SUMMARY.md": "We find 42 genes.\n"},
                 [("results/mod/SUMMARY.md", "C1", r"find (\d+) genes", "n_genes", "as-is", "")],
                 {"n_genes": ("42", "ok")})


def test_clean_inputs_pass_strict(tmp_path):
    args = clean_case(tmp_path)
    assert L.main(args) == 0
    assert L.main(args + ["--strict"]) == 0


def test_summary_without_claims_fails_only_in_strict(tmp_path, capsys):
    args = setup(tmp_path, {"mod/SUMMARY.md": "We find 42 genes.\n", "other/SUMMARY.md": "Nothing registered: 7.\n"},
                 [("results/mod/SUMMARY.md", "C1", r"find (\d+) genes", "n_genes", "as-is", "")],
                 {"n_genes": ("42", "ok")})
    assert L.main(args) == 0                                     # default: unchanged
    assert L.main(args + ["--strict"]) == L.STRICT_EXIT
    err = capsys.readouterr().err
    assert "STRICT\tsummary_without_claims\tresults/other/SUMMARY.md" in err


def test_known_mismatch_fails_only_in_strict(tmp_path, capsys):
    args = setup(tmp_path, {"mod/SUMMARY.md": "We find 42 genes.\n", "read_based/r2_x_headlines.md": "block 4,585 bp\n"},
                 [("results/mod/SUMMARY.md", "C1", r"find (\d+) genes", "n_genes", "as-is", ""),
                  ("results/read_based/r2_x_headlines.md", "C2", r"block ([\d,]+) bp", "blk", "as-is",
                   "known_mismatch_not_editable: owner to fix")],
                 {"n_genes": ("42", "ok"), "blk": ("4582", "ok")})
    assert L.main(args) == 0
    assert L.main(args + ["--strict"]) == L.STRICT_EXIT
    assert "STRICT\tknown_mismatch\tresults/read_based/r2_x_headlines.md:1 claim C2" in capsys.readouterr().err


def test_key_from_prose_fails_only_in_strict(tmp_path, monkeypatch, capsys):
    args = setup(tmp_path, {"mod/SUMMARY.md": "We find 42 genes.\n"},
                 [("results/mod/SUMMARY.md", "C1", r"find (\d+) genes", "n_genes", "as-is", "")],
                 {"n_genes": ("42", "ok"), "library_size": ("1234", "from_report_text")})
    assert L.main(args) == 0
    monkeypatch.setenv(L.ENV_STRICT, "1")                        # the environment switch (honoured by run_all.sh)
    assert L.main(args) == L.STRICT_EXIT
    assert "STRICT\tkey_from_prose\tlibrary_size" in capsys.readouterr().err
    monkeypatch.setenv(L.ENV_STRICT, "0")
    assert L.main(args) == 0


def test_strict_does_not_mask_a_real_mismatch(tmp_path):
    args = setup(tmp_path, {"mod/SUMMARY.md": "We find 41 genes.\n"},
                 [("results/mod/SUMMARY.md", "C1", r"find (\d+) genes", "n_genes", "as-is", "")],
                 {"n_genes": ("42", "ok")})
    assert L.main(args + ["--strict"]) == 1                      # the ordinary failure (exit 1) comes first


def test_strict_outputs_identical_to_default(tmp_path):
    args = setup(tmp_path, {"mod/SUMMARY.md": "We find 42 genes.\n", "other/SUMMARY.md": "x 7\n"},
                 [("results/mod/SUMMARY.md", "C1", r"find (\d+) genes", "n_genes", "as-is", "")],
                 {"n_genes": ("42", "ok")})
    L.main(args)
    first = [(tmp_path / "out" / f).read_bytes() for f in ("numbers_lint_report.tsv", "numbers_lint_summary.tsv")]
    L.main(args + ["--strict"])
    assert first == [(tmp_path / "out" / f).read_bytes() for f in ("numbers_lint_report.tsv", "numbers_lint_summary.tsv")]
