"""manifests/public_data_accessions.tsv (S3-25): schema, uniqueness, completeness against the source manifests, and
freshness (the committed table equals a rebuild by workflow/repo_tools/build_public_data_accessions.py).
Read-only; writes nothing."""
from __future__ import annotations

import csv
import importlib.util
import re
import sys
from collections import Counter
from pathlib import Path

import pytest

REPO = Path(__file__).resolve().parents[2]
TABLE = REPO / "manifests" / "public_data_accessions.tsv"
SCRIPT = REPO / "workflow" / "repo_tools" / "build_public_data_accessions.py"


def _read(path: Path, comment: str | None = "#"):
    with open(path, encoding="utf-8", newline="") as fh:
        lines = [ln for ln in fh if not (comment and ln.startswith(comment))]
    return list(csv.DictReader(lines, delimiter="\t"))


@pytest.fixture(scope="module")
def builder():
    sys.dont_write_bytecode = True
    spec = importlib.util.spec_from_file_location("build_public_data_accessions", SCRIPT)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


@pytest.fixture(scope="module")
def rows():
    assert TABLE.exists(), "run: python -B workflow/repo_tools/build_public_data_accessions.py"
    return _read(TABLE, comment=None)


def test_schema(rows, builder):
    with open(TABLE, encoding="utf-8") as fh:
        header = fh.readline().rstrip("\n").split("\t")
    assert header == builder.COLUMNS
    stages = {r["stage_id"] for r in _read(REPO / "workflow" / "stages.tsv")}
    stages |= {p.name for p in (REPO / "workflow").iterdir() if p.is_dir()}
    for r in rows:
        assert r["data_type"] and r["accession"] and r["consuming_stage"] and r["source_manifest"], r
        assert r["consuming_stage"] in stages, r["consuming_stage"]
        assert r["included"] == "yes" or re.match(r"^no: \S", r["included"]), r["included"]
        assert r["citation"], r
        for m in filter(None, r["md5"].split(";")):
            assert re.fullmatch(r"[0-9a-f]{32}", m), (r["accession"], m)
        if r["sha256"]:
            assert re.fullmatch(r"[0-9a-f]{64}", r["sha256"]), r["accession"]


def test_no_duplicate_key(rows):
    c = Counter((r["data_type"], r["accession"], r["consuming_stage"]) for r in rows)
    assert not [k for k, v in c.items() if v > 1]


def test_every_run_of_the_source_manifests_is_present(rows):
    have = {(r["accession"], r["consuming_stage"]) for r in rows}
    expected = {(r["run"], "06_expression") for r in _read(REPO / "manifests/rnaseq_samples.tsv")}
    expected |= {(r["run"], "13_xspecies_expression") for r in _read(REPO / "manifests/xspecies_samples.tsv")}
    expected |= {(r["run"], "12_reads") for r in _read(REPO / "manifests/reads_runs.tsv")}
    for opt in ("manifests/reads_xspecies_runs.tsv", "results/read_based/reads_provenance.tsv"):
        if (REPO / opt).exists():
            expected |= {(r["run"], "12_reads") for r in _read(REPO / opt)}
    assert not sorted(expected - have)


def test_counts_match_source_manifests(rows):
    by_src = Counter(r["source_manifest"] for r in rows)
    rnaseq = _read(REPO / "manifests/rnaseq_samples.tsv")
    assert by_src["manifests/rnaseq_samples.tsv"] == len(rnaseq)
    assert by_src["manifests/xspecies_samples.tsv"] == len(_read(REPO / "manifests/xspecies_samples.tsv"))
    dm = [r for r in _read(REPO / "manifests/data_manifest.tsv") if r["kind"] == "download"]
    assert by_src["manifests/data_manifest.tsv"] == len(dm)
    pub = {r["accession"] for r in _read(REPO / "manifests/antigen_published_sequences.tsv")}
    assert by_src["manifests/antigen_published_sequences.tsv"] == len(pub)
    assert by_src["manifests/antigen_uniprot_seed_set.tsv"] == len(_read(REPO / "manifests/antigen_uniprot_seed_set.tsv"))
    est = REPO / "manifests/rnaseq_est_records.tsv"
    est_rows = [r for r in rows if r["data_type"] == "est_library"]
    assert est_rows, "EST libraries missing"
    if est.exists():  # git-ignored 22.8 MB table; present on the study machine
        n = sum(1 for _ in open(est, encoding="utf-8")) - 1
        assert sum(int(r["n_records"]) for r in est_rows) == n


def test_included_consistent_with_rnaseq_manifest(rows):
    man = {r["run"]: r for r in _read(REPO / "manifests/rnaseq_samples.tsv")}
    tab = {r["accession"]: r for r in rows if r["consuming_stage"] == "06_expression" and r["accession"] in man}
    assert set(tab) == set(man)
    for run, m in man.items():
        assert (tab[run]["included"] == "yes") == (m["included"] == "yes"), run
        assert tab[run]["md5"] == m["fastq_md5"], run
    assert sum(r["included"] == "yes" for r in tab.values()) == sum(m["included"] == "yes" for m in man.values())


def test_table_is_fresh(builder):
    existing = builder.read_existing(TABLE)
    text = builder.render(builder.build(existing))
    assert TABLE.read_text(encoding="utf-8") == text, (
        "manifests/public_data_accessions.tsv is stale: python -B workflow/repo_tools/build_public_data_accessions.py")
