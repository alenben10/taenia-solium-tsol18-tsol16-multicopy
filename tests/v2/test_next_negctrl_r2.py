"""Round-2 negative control (S3-08): Poisson arithmetic of negctrl_r2_summary.py, the field-by-field parameter
identity check (search_params_check.py) and the frozen control genomes. Pure Python on tmp trees + read-only checks of
the committed control genome files; nothing in the repository is written."""
from __future__ import annotations

import csv
import gzip
import hashlib
import importlib.util
import math
import sys
from pathlib import Path

import pytest

REPO = Path(__file__).resolve().parents[2]


def load(name, rel):
    spec = importlib.util.spec_from_file_location(name, REPO / rel)
    m = importlib.util.module_from_spec(spec)
    sys.dont_write_bytecode = True
    spec.loader.exec_module(m)
    return m


NS = load("negctrl_r2_summary", "workflow/04_loci_next/negctrl_r2_summary.py")
SPC = load("search_params_check", "workflow/03_search_next/search_params_check.py")


def test_poisson_zero_events_one_sided_bound():
    ub = NS.poisson_upper_one_sided(0)
    assert ub == pytest.approx(-math.log(0.05), rel=1e-9)  # 2.9957
    # 0 events in 10.02 Mb, scaled to WBPS19 (122.393951 Mb): ~36.6 per genome (the brief's number)
    assert ub / 10.020689 * 122.393951 == pytest.approx(36.59, abs=0.01)
    lo, hi = NS.poisson_two_sided(0)
    assert lo == 0.0 and hi == pytest.approx(3.6889, abs=1e-4)


@pytest.mark.parametrize("n,lo,hi,ub", [
    (1, 0.0253, 5.5716, 4.7439),
    (3, 0.6187, 8.7673, 7.7537),
    (8, 3.4538, 15.7632, 14.4347),
])
def test_poisson_exact_limits_against_tabulated_values(n, lo, hi, ub):
    l, h = NS.poisson_two_sided(n)
    assert l == pytest.approx(lo, abs=1e-3) and h == pytest.approx(hi, abs=1e-3)
    assert NS.poisson_upper_one_sided(n) == pytest.approx(ub, abs=1e-3)


def test_poisson_bounds_are_monotone_and_cover_n():
    prev = 0
    for n in range(0, 30):
        l, h = NS.poisson_two_sided(n)
        u = NS.poisson_upper_one_sided(n)
        assert l <= n <= h and n <= u < h and u > prev
        prev = u


def test_round1_cpu_smoke_numbers_reproduce_round1_intervals():
    """round 1 (negctrl_design.md): 3 clean false loci on 10.021 Mb -> 37 [7.6, 107] per 122.4 Mb genome"""
    scale = 122.393951 / 10.020689
    l, h = NS.poisson_two_sided(3)
    assert 3 * scale == pytest.approx(36.64, abs=0.05)
    assert l * scale == pytest.approx(7.56, abs=0.05) and h * scale == pytest.approx(107.1, abs=0.2)


PARAMS = ("dataset={id}\ngenome_sha256={g}\ntarget_db_index_sha256=T\ntarget_db_fasta_sha256=F\ntarget_db_n_sequences=444769\n"
          "mmseqs_version=ae60\ngpu={gpu}\nevalue=1e-3\npass1_max_seqs=4000\n")
VERS = ("### 2026-12-13T08:00:00-0500 invocation: x\nhost=h user=u threads={thr} keep_work=0\n"
        "mmseqs=/bin/mm version=ae60 sha256=abc\npython=/p Python 3.11.18\nbash=5 kernel=6\n"
        "genome=/g sha256={g}\ntarget_db=/t n=444769\ngit_commit=c dirty_files_in_03_search=0\n"
        "script_sha256={ss} tools_sha256=tt\n")


def mk(root: Path, id_, g="g1", gpu="1", thr="12", ss="S"):
    d = root / id_
    (d / "logs").mkdir(parents=True)
    (d / "run.params").write_text(PARAMS.format(id=id_, g=g, gpu=gpu))
    (d / "logs" / "versions.txt").write_text(VERS.format(thr=thr, g=g, ss=ss))
    return d


def rows(p):
    with open(p) as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def test_identity_passes_up_to_dataset_and_genome(tmp_path):
    ref = mk(tmp_path, "tsol_wbps_c50", g="gw")
    run = mk(tmp_path, "negctrl_rev_c50", g="gr")
    out = tmp_path / "id.tsv"
    assert SPC.main(["identity", "--reference", str(ref), "--run", str(run), "--out", str(out)]) == 0
    R = rows(out)
    assert R[0]["status"] == "identical"
    st = {r["field"]: r["status"] for r in R if r["source"] == "run.params"}
    assert st["dataset"] == st["genome_sha256"] == "allowed_to_differ" and st["evalue"] == "identical"


@pytest.mark.parametrize("kw,field", [(dict(gpu="0"), "gpu"), (dict(thr="1"), "threads"), (dict(ss="OTHER"), "script_sha256")])
def test_identity_fails_on_any_other_difference(tmp_path, kw, field):
    ref = mk(tmp_path, "tsol_wbps_c50", g="gw")
    run = mk(tmp_path, "negctrl_rev_c50", g="gr", **kw)
    out = tmp_path / "id.tsv"
    assert SPC.main(["identity", "--reference", str(ref), "--run", str(run), "--out", str(out)]) == 1
    bad = [r["field"] for r in rows(out) if r["status"] == "DIFFERS"]
    assert field in bad


def test_identity_missing_run_params_is_usage_error(tmp_path):
    ref = mk(tmp_path, "tsol_wbps_c50")
    assert SPC.main(["identity", "--reference", str(ref), "--run", str(tmp_path / "nope"), "--out", str(tmp_path / "x.tsv")]) == 2


GEN = REPO / "data/search_validation/negctrl_r2/genome"


@pytest.mark.skipif(not (GEN / "genome_manifest.tsv").exists(), reason="control genomes not present (code-only copy)")
def test_frozen_control_genomes_match_manifest():
    for r in rows(GEN / "genome_manifest.tsv"):
        p = GEN / r["file"]
        assert hashlib.sha256(p.read_bytes()).hexdigest() == r["sha256"], r["file"]
        n = bp = 0
        with gzip.open(p, "rt") as fh:
            for ln in fh:
                if ln.startswith(">"):
                    n += 1
                else:
                    bp += len(ln.strip())
        assert (n, bp) == (int(r["contigs"]), int(r["bp"]))
