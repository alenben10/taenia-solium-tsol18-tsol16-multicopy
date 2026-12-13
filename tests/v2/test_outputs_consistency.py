"""Repository-wide consistency of module outputs with the frozen membership and the key numbers (S3-04 i-iv, S3-05).

workflow/repo_tools/check_outputs_consistency.py with a RATCHET: tests/v2/data/known_stale_outputs.tsv lists today's
violations; this test fails on any NEW violation. The final-integration lead empties the list after the regeneration
(`--strict`, `make consistency STRICT=1`, workflow/REGENERATE.md). Toy cases run in tmp_path; nothing is written into
the repository.
"""
from __future__ import annotations

import csv
import hashlib
import importlib.util
import shutil
from pathlib import Path

import pytest

REPO = Path(__file__).resolve().parents[2]
_spec = importlib.util.spec_from_file_location("check_outputs_consistency",
                                               REPO / "workflow/repo_tools/check_outputs_consistency.py")
cc = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(cc)


# DATA SIDE (final integration, 2026-12-13): figures/ and tables/ belong to the figure team (mid-revision); their rows are
# checked by the figure team's own run of the checker without --exclude-prefix (workflow/REGENERATE.md section 5.2)
DATA_SIDE = ["--exclude-prefix", "figures/", "--exclude-prefix", "tables/"]


def test_real_repository_has_no_new_violation(capsys):
    rc = cc.main(["--root", str(REPO), *DATA_SIDE])
    out = capsys.readouterr().out
    assert rc == 0, "NEW consistency violations (fix them, or - only if they are expected staleness - add them with " \
                    "--write-known and review):\n" + "\n".join(ln for ln in out.splitlines() if ln.startswith("NEW"))


def test_known_list_is_well_formed():
    p = REPO / cc.KNOWN_DEFAULT
    rows = cc.tsv_rows(p)
    with open(p) as fh:                     # the list may be EMPTY (header only) after the final regeneration
        hdr = next(ln for ln in fh if not ln.startswith("#")).rstrip("\n").split("\t")
    assert hdr == cc.KNOWN_HDR
    keys = [(r["check_id"], r["file"], r["detail"]) for r in rows]
    assert len(keys) == len(set(keys))
    assert all(r["reason"] and r["owner"] and r["to_be_fixed_by"] for r in rows)


# ------------------------------------------------------------------------------------------------ toy repository
def _toy(tmp_path: Path) -> Path:
    root = tmp_path / "repo"
    (root / "workflow/lib").mkdir(parents=True)
    for f in ("family_membership.py", "adhesome_paths.py"):
        if (REPO / "workflow/lib" / f).exists():
            shutil.copy(REPO / "workflow/lib" / f, root / "workflow/lib" / f)
    shutil.copytree(REPO / "config/frozen", root / "config/frozen")
    (root / "results/integrated").mkdir(parents=True)
    (root / "results/integrated/key_numbers.tsv").write_text("name\tvalue\tstatus\noaf_members__tsol_wbps\t42\tok\n")
    (root / "results/adhesome").mkdir(parents=True)
    (root / "manifests").mkdir()
    (root / "manifests/regeneration_stamp.tsv").write_text(
        "step_id\tstage\tpass\trun_id\tfreeze_id\tmembership_sha256\tfinished\toutput\tsha256\n"
        "verify.fixed_point\t-\tverify\tx\tfreeze1\t-\t-\t-\tPASS\n")
    return root


def _oaf():
    import sys
    sys.path.insert(0, str(REPO / "workflow/lib"))
    import family_membership as fm
    return sorted(fm.gene_sets("tsol_wbps")["OAF"])


def _write_tsol(root, genes):
    with open(root / "results/adhesome/tsol_adhesome_genes.tsv", "w") as fh:
        fh.write("gene_id\tfamilies\n")
        for g in genes:
            fh.write(f"{g}\ttaeniid_onco_antigen;fn3\n")
        fh.write("TsM_999999999\tcadherin\n")


def _found(root):
    c = cc.run(root)
    return {(v[0], v[1]) for v in c.v}, c


def test_toy_clean_membership_passes_strict(tmp_path):
    root = _toy(tmp_path)
    _write_tsol(root, _oaf())
    found, _ = _found(root)
    assert found == set(), found
    known = tmp_path / "known.tsv"
    known.write_text("\t".join(cc.KNOWN_HDR) + "\n")
    assert cc.main(["--root", str(root), "--known", str(known), "--strict"]) == 0


def test_toy_extra_member_is_a_violation_and_ratchet(tmp_path):
    root = _toy(tmp_path)
    _write_tsol(root, _oaf() + ["TsM_000000001"])
    found, c = _found(root)
    assert ("i.m08_tsol_oaf_label", "results/adhesome/tsol_adhesome_genes.tsv") in found
    known = tmp_path / "known.tsv"
    known.write_text("\t".join(cc.KNOWN_HDR) + "\n")
    assert cc.main(["--root", str(root), "--known", str(known)]) == 1           # new violation
    assert cc.main(["--root", str(root), "--known", str(known), "--write-known"]) == 0
    assert cc.main(["--root", str(root), "--known", str(known)]) == 0           # now listed
    assert cc.main(["--root", str(root), "--known", str(known), "--strict"]) == 1   # strict: list must be empty
    _write_tsol(root, _oaf())                                                   # fixed, but still listed
    assert cc.main(["--root", str(root), "--known", str(known)]) == 0
    assert cc.main(["--root", str(root), "--known", str(known), "--strict"]) == 1


def test_toy_retired_label_rule(tmp_path):
    root = _toy(tmp_path)
    _write_tsol(root, _oaf())
    (root / "results/x").mkdir()
    (root / "results/x/a.tsv").write_text("gene\tlabel\nTsM_001089500\tTSO45-4B\n")
    (root / "results/x/b.tsv").write_text("record\tlabel\nAF267119\tTSO45-4B (152-aa transcript)\n")
    (root / "results/x/c.tsv").write_text("gene_id\tegg_detected\nx\tyes\n")
    (root / "results/x/d.tsv").write_text("gene_id\told_egg_detected_tpm1\nx\t1\n")
    (root / "results/x/superseded").mkdir()
    (root / "results/x/superseded/e.tsv").write_text("gene\tlabel\nTsM_001089500\tTSO45-4B\n")
    found, _ = _found(root)
    assert ("iv.label_TSO45_4B", "results/x/a.tsv") in found
    assert not any(f in ("results/x/b.tsv", "results/x/d.tsv", "results/x/superseded/e.tsv") for _, f in found)
    assert ("iv.egg_detected_column", "results/x/c.tsv") in found


def test_toy_published_record_lines_and_exclude_prefix(tmp_path, capsys):
    """final integration: a line about the published record (UniProt Q9BKD7 / GenBank AF267124) quotes its own name
    (correct), unless it also names TsM_001089500 / L011; --exclude-prefix drops a prefix from the counted rows."""
    root = _toy(tmp_path)
    _write_tsol(root, _oaf())
    (root / "results/x").mkdir()
    (root / "results/x/f.tsv").write_text("best_control\tcontrol_label\nQ9BKD7\tTSO45-4B (TSOL45 family)\n")
    (root / "results/x/g.tsv").write_text("pub_id\tproduct\nAF267124.1\tTSO45-4B\n")
    (root / "results/x/h.tsv").write_text("gene\trecord\tlabel\nTsM_001089500\tAF267124\tTSO45-4B\n")
    (root / "figures").mkdir()
    (root / "figures/i.md").write_text("TsM_001089500 is TSO45-4B\n")
    found, _ = _found(root)
    assert not any(f in ("results/x/f.tsv", "results/x/g.tsv") for _, f in found)
    assert ("iv.label_TSO45_4B", "results/x/h.tsv") in found
    assert ("iv.label_TSO45_4B", "figures/i.md") in found
    known = tmp_path / "known.tsv"
    known.write_text("\t".join(cc.KNOWN_HDR) + "\n")
    rc = cc.main(["--root", str(root), "--known", str(known), "--strict", "--exclude-prefix", "figures/"])
    out = capsys.readouterr().out
    assert rc == 1 and "EXCLUDED: iv.label_TSO45_4B  figures/i.md" in out     # h.tsv still counts


def test_toy_stamp_detects_changed_output(tmp_path):
    root = _toy(tmp_path)
    _write_tsol(root, _oaf())
    m = hashlib.sha256((root / "config/frozen/family_membership.tsv").read_bytes()).hexdigest()
    out = root / "results/adhesome/tsol_adhesome_genes.tsv"
    with open(root / "manifests/regeneration_stamp.tsv", "a") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(["08.x", "08_adhesome", "2", "r", "freeze1", m, "t", "results/adhesome/tsol_adhesome_genes.tsv",
                    hashlib.sha256(out.read_bytes()).hexdigest()])
        w.writerow(["08.y", "08_adhesome", "2", "r", "freeze1", "0" * 64, "t", "-", "-"])
    found, _ = _found(root)
    assert ("iii.stamp_freeze", "-") in found and not any(c == "iii.stamp_output" for c, _ in found)
    out.write_text(out.read_text() + "TsM_1\tcadherin\n")
    found, _ = _found(root)
    assert ("iii.stamp_output", "results/adhesome/tsol_adhesome_genes.tsv") in found
