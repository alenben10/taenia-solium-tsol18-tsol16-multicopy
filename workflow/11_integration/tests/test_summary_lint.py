"""11_lint_summaries.py (R3-27 (iii)): registered claims in module summaries vs key_numbers.tsv."""
import importlib.util
import sys
from pathlib import Path

import pytest

D = Path(__file__).resolve().parents[1]
spec = importlib.util.spec_from_file_location("lint11_test", D / "11_lint_summaries.py")
L = importlib.util.module_from_spec(spec)
spec.loader.exec_module(L)

CLAIMS_HDR = "file\tclaim_id\tanchor_regex\tkey_name\ttransform\tnote\n"


def setup(tmp_path, summary_text, claims, keys):
    res = tmp_path / "results"
    (res / "mod").mkdir(parents=True)
    (res / "integrated").mkdir()
    (res / "mod" / "SUMMARY.md").write_text(summary_text)
    (res / "integrated" / "SUMMARY.md").write_text("ignored 99\n")
    c = tmp_path / "claims.tsv"
    c.write_text(CLAIMS_HDR + "".join("\t".join(r) + "\n" for r in claims))
    k = tmp_path / "key_numbers.tsv"
    k.write_text("name\tvalue\n" + "".join(f"{a}\t{b}\n" for a, b in keys.items()))
    out = tmp_path / "out"
    args = ["--claims", str(c), "--key-numbers", str(k), "--results-dir", str(res), "--root", str(tmp_path),
            "--out-dir", str(out)]
    return args, out


def report(out):
    lines = (out / "numbers_lint_report.tsv").read_text().splitlines()
    h = lines[0].split("\t")
    return [dict(zip(h, ln.split("\t"))) for ln in lines[1:]]


def test_linked_ok_and_flagged(tmp_path):
    args, out = setup(tmp_path, "Scope: 12,356 genes in 14 proteomes; 3 other numbers 7.\n",
                      [("results/mod/SUMMARY.md", "C1", r"Scope: ([\d,]+) genes", "genes", "as-is", "")],
                      {"genes": "12356"})
    assert L.main(args) == 0
    r = report(out)
    assert [(x["literal"], x["status"]) for x in r if x["status"] == "linked_ok"] == [("12,356", "linked_ok")]
    assert sorted(x["literal"] for x in r if x["status"] == "flagged_unlinked") == ["14", "3", "7"]
    s = (out / "numbers_lint_summary.tsv").read_text().splitlines()
    assert s[1].split("\t") == ["results/mod/SUMMARY.md", "4", "1", "0", "0", "3", "0"]
    assert "integrated" not in (out / "numbers_lint_report.tsv").read_text()


def test_mismatch_fails(tmp_path):
    args, out = setup(tmp_path, "Strict set: 167 genes.\n",
                      [("results/mod/SUMMARY.md", "C1", r"Strict set: (\d+) genes", "strict", "as-is", "")],
                      {"strict": "163"})
    assert L.main(args) == 1
    assert [x["status"] for x in report(out)] == ["linked_mismatch"]


def test_anchor_missing_fails(tmp_path):
    args, out = setup(tmp_path, "nothing here\n",
                      [("results/mod/SUMMARY.md", "C1", r"Strict set: (\d+) genes", "strict", "as-is", "")],
                      {"strict": "163"})
    assert L.main(args) == 1
    assert [x["status"] for x in report(out)] == ["anchor_missing"]


def test_missing_key_is_anchor_missing(tmp_path):
    args, out = setup(tmp_path, "Strict set: 163 genes.\n",
                      [("results/mod/SUMMARY.md", "C1", r"Strict set: (\d+) genes", "nokey", "as-is", "")], {})
    assert L.main(args) == 1


@pytest.mark.parametrize("claimed,key,transform,ok", [
    ("96", "96.3", "round-0", True), ("96.3", "96.3", "as-is", True), ("96", "96.3", "as-is", False),
    ("56–76", "56-76", "as-is", True), ("56–77", "56-76", "as-is", False), ("44.2", "0.4421", "percent", True),
    ("1,066,030", "1066030", "as-is", True), ("12.1", "12.06", "round-1", True),
    ("13", "13 / 217", "nth-1", True), ("217", "13 / 217", "nth-2", True), ("13", "13 / 217", "nth-2", False),
    ("4.0-6.5", "4.5 (4.0-6.5)", "nth-2", False), ("6.5", "4.5 (4.0-6.5)", "nth-3", True),
    ("7,438", "2/223 vs 120/7438", "nth-4", True), ("0.55", "0.552 (95 % CI 0.066-2.062)", "nth-1,round-2", True),
    ("5", "13 / 217", "nth-3", False)])
def test_transforms(claimed, key, transform, ok):
    assert L.compare(claimed, key, transform) is ok


def test_runs_without_synthesis(tmp_path):
    args, out = setup(tmp_path, "x 1\n", [], {})
    assert L.main(args) == 0
    assert not (tmp_path / "results" / "integrated" / "SYNTHESIS.md").exists()


def test_extra_docs_and_known_mismatch(tmp_path):
    args, out = setup(tmp_path, "Strict set: 163 genes.\n",
                      [("results/read_based/r2_x_headlines.md", "C1", r"loci: (\d+)", "loci", "as-is",
                        "known_mismatch_not_editable: round-0 list"),
                       ("results/mod/SUMMARY.md", "C2", r"Strict set: (\d+) genes", "strict", "as-is", "")],
                      {"loci": "88", "strict": "163"})
    (tmp_path / "results" / "read_based").mkdir()
    (tmp_path / "results" / "read_based" / "r2_x_headlines.md").write_text("all OAF loci: 71\n")
    assert L.main(args) == 0                       # the known mismatch in a non-editable document does not fail
    st = {x["claim_id"]: x["status"] for x in report(out) if x["claim_id"]}
    assert st == {"C1": "linked_mismatch_known", "C2": "linked_ok"}


def test_known_mismatch_note_does_not_excuse_a_summary(tmp_path):
    args, out = setup(tmp_path, "Strict set: 167 genes.\n",
                      [("results/mod/SUMMARY.md", "C1", r"Strict set: (\d+) genes", "strict", "as-is",
                        "known_mismatch_not_editable")], {"strict": "163"})
    assert L.main(args) == 1
    assert [x["status"] for x in report(out)] == ["linked_mismatch"]


def test_real_claims_are_well_formed():
    rows = L.read_tsv(D / "summary_number_claims.tsv")
    assert 60 <= len(rows) <= 250
    assert len({r["claim_id"] for r in rows}) == len(rows)
    for r in rows:
        assert set(L.CLAIM_COLS) <= set(r) and r["claim_id"] and r["key_name"]
        t = r["transform"]
        assert t in ("as-is", "percent") or t.startswith("round-") or t.startswith("nth-")
        assert L.re.compile(r["anchor_regex"]).groups == 1, r["claim_id"]
