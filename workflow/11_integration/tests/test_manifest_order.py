"""Step order of module 11 (R3-28; spec section (d)): plan before rendering, manifest after rendering, fixed point."""
import hashlib
import importlib.util
import re
import sys
from pathlib import Path

import pytest

D = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(D))
import numbers_lint as nl  # noqa: E402


def load09():
    spec = importlib.util.spec_from_file_location("inv09_test", D / "09_inventory_manifest.py")
    m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    return m


def run_lines():
    return [ln.strip() for ln in (D / "run_all.sh").read_text().splitlines() if re.match(r"\s*run \$D/", ln)]


def test_run_all_order():
    lines = run_lines()
    idx = lambda s: next(i for i, ln in enumerate(lines) if ln.startswith(f"run $D/{s}"))  # noqa: E731
    assert idx("08_key_numbers.py") < idx("09_inventory_manifest.py --plan") < idx("10_render_synthesis.py") \
        < idx("11_lint_summaries.py") < idx("12_render_response.py") < idx("09_inventory_manifest.py --manifest")
    assert sum("09_inventory_manifest.py" in ln for ln in lines) == 2         # no bare (both-parts) call left
    txt = (D / "run_all.sh").read_text()
    assert "set -euo pipefail" in txt
    # the gene-model sub-module runs first, with its tool cache (never --clean), and its tests run at the end
    sub = [ln for ln in txt.splitlines() if "gene_models/run_all.sh" in ln and ln.strip().startswith("nice")]
    assert len(sub) == 1 and "--clean" not in sub[0] and txt.index(sub[0]) < txt.index("run $D/01_validate_crosswalk.py")
    assert "$D/gene_models/tests" in txt


def test_key_numbers_do_not_read_step12_outputs():
    """no circularity: step 08 reads the static response SOURCE, never the rendered response or the summary lint."""
    src = (D / "08_key_numbers.py").read_text()
    assert "response_to_reviewers.src.tsv" in src
    assert "reviews/round1/response_to_reviewers.tsv" not in src and "numbers_lint_summary" not in src


def test_plan_self_row():
    m = load09()
    assert m.exists("results/integrated/SYNTHESIS.md (claims section)") == "this document"
    assert m.exists("(new)") == "new"


def test_plan_text_has_no_result_numbers():
    """I-6: content and status of the plan carry no number literals (slot labels and file names are exempt)."""
    m = load09()
    allow = nl.load_allowlist(D / "numbers_lint_allowlist.tsv")       # the plan is rendered into SYNTHESIS.md
    bad = [(slot, f.literal) for slot, _files, content, status in m.PLAN
           for f in nl.lint(f"{content} | {status}", allow, strict_allowlist=False)]
    assert bad == []


def test_plan_has_no_withdrawn_or_moved_slots():
    m = load09()
    files = " ".join(p[1] for p in m.PLAN)
    assert "candidate_tiers" not in files and "figA_fn3_tree" not in files and "figS_family_specificity" not in files
    for new in ("phylogeny_r1_tree_figure", "figE_fn3_unit_clustering", "figF_recall_calibration", "figG_array_synteny",
                "results/read_based/fig_", "fig_egg_evidence", "fig_family_stage_heatmap", "results/host_interface/",
                "fig_large_family_share", "fig_counts_on_tree", "family_member_table"):
        assert new in files, new


@pytest.fixture()
def sandbox(tmp_path, monkeypatch):
    m = load09()
    out, man = tmp_path / "results" / "integrated", tmp_path / "manifests"
    out.mkdir(parents=True)
    man.mkdir()
    monkeypatch.setattr(m, "OUT", out)
    monkeypatch.setattr(m, "MAN", man)
    monkeypatch.setattr(m, "REPO", tmp_path)
    return m, out, man


def test_manifest_requires_rendered_outputs(sandbox):
    m, out, man = sandbox
    (out / "key_numbers.tsv").write_text("name\tvalue\n")
    (out / "figure_table_plan.tsv").write_text("slot\n")
    (out / "old_vs_new.tsv").write_text("name\n")
    with pytest.raises(SystemExit):
        m.write_manifest()                      # SYNTHESIS.md missing
    assert not (man / "integration_outputs.tsv").exists()


def test_manifest_fixed_point(sandbox):
    m, out, man = sandbox
    for name, txt in [("key_numbers.tsv", "name\tvalue\nx\t1\n"), ("SYNTHESIS.md", "# S\nx = 1\n"),
                      ("old_vs_new.tsv", "name\n"), ("figure_table_plan.tsv", "slot\nFig. 1\n")]:
        (out / name).write_text(txt)
    m.write_manifest()
    first = (man / "integration_outputs.tsv").read_bytes(), (man / "integration_versions.tsv").read_bytes()
    m.write_manifest()
    second = (man / "integration_outputs.tsv").read_bytes(), (man / "integration_versions.tsv").read_bytes()
    assert first == second
    rows = [ln.split("\t") for ln in first[0].decode().splitlines()]
    col = rows[0].index("sha256")
    rec = {r[0]: r[col] for r in rows[1:]}
    assert rec["results/integrated/SYNTHESIS.md"] == hashlib.sha256((out / "SYNTHESIS.md").read_bytes()).hexdigest()
    assert "results/integrated/old_vs_new.tsv" in rec
    assert not any(p.startswith("manifests/") for p in rec)
