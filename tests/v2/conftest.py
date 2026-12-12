"""Fixtures for the v2 search (workflow/03_search) and locus (workflow/04_loci) tests.

Markers
  mmseqs : needs the mmseqs binary (CPU only; skipped if not found)
  gpu    : needs mmseqs + a CUDA GPU; skipped unless ADHESOME_RUN_GPU=1
  slow   : > ~1 min; skipped unless ADHESOME_RUN_SLOW=1
"""
from __future__ import annotations

import hashlib
import os
import shutil
import subprocess
import sys
from pathlib import Path

import pytest

REPO = Path(__file__).resolve().parents[2]
V2 = Path(__file__).resolve().parent
LOCI_DIR = REPO / "workflow" / "04_loci"
SEARCH_DIR = REPO / "workflow" / "03_search"
for p in (LOCI_DIR, SEARCH_DIR / "lib", V2 / "synth"):
    if str(p) not in sys.path:
        sys.path.insert(0, str(p))

# sha256 of the synthetic genome / library the frozen hit fixtures were computed from
SYNTH_GENOME_SHA256 = "5d247dc3a6ace0bdfe39088a6a7d1a2a0f79e235814e178effc53c9baa428960"
SYNTH_DB_SHA256 = "0ff3cf54009cfb2b2f425855c9bff6c1d80cf97fb3ae12f84bbedcb5bbd1c989"


def mmseqs_bin():
    for c in (os.environ.get("MMSEQS_BIN"), shutil.which("mmseqs"), os.environ.get("ADHESOME_TOOL_MMSEQS", "mmseqs")):
        if c and Path(c).exists() and os.access(c, os.X_OK):
            return c
    return None


def pytest_configure(config):
    for m in ("mmseqs: needs the mmseqs binary", "gpu: needs a CUDA GPU (ADHESOME_RUN_GPU=1)",
              "slow: long-running (ADHESOME_RUN_SLOW=1)"):
        config.addinivalue_line("markers", m)


def pytest_collection_modifyitems(config, items):
    has_mm = mmseqs_bin() is not None
    for it in items:
        if "mmseqs" in it.keywords and not has_mm:
            it.add_marker(pytest.mark.skip(reason="mmseqs not found"))
        if "gpu" in it.keywords and (os.environ.get("ADHESOME_RUN_GPU") != "1" or not has_mm):
            it.add_marker(pytest.mark.skip(reason="GPU test: set ADHESOME_RUN_GPU=1"))
        if "slow" in it.keywords and os.environ.get("ADHESOME_RUN_SLOW") != "1":
            it.add_marker(pytest.mark.skip(reason="slow test: set ADHESOME_RUN_SLOW=1"))


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for b in iter(lambda: fh.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


@pytest.fixture(scope="session")
def synth_dir(tmp_path_factory):
    """Synthetic truth set regenerated deterministically (make_synth_v2.py, seed 42)."""
    d = tmp_path_factory.mktemp("synth")
    subprocess.run([sys.executable, str(V2 / "synth" / "make_synth_v2.py"), str(d)], check=True,
                   stdout=subprocess.DEVNULL)
    return d


@pytest.fixture(scope="session")
def synth_fixture_ok(synth_dir):
    g, db = sha256(synth_dir / "genome.fna"), sha256(synth_dir / "db.faa")
    if g != SYNTH_GENOME_SHA256 or db != SYNTH_DB_SHA256:
        pytest.fail("make_synth_v2.py output changed: regenerate tests/v2/data/synth_*.hits.tsv.gz with "
                    "tests/v2/synth/regen_fixture.sh (GPU) and update the sha256 constants in conftest.py")
    return synth_dir
