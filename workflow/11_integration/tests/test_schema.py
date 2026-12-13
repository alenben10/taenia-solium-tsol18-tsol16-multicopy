"""Every upstream column a module-11 step reads (intlib.INPUTS) exists in the current upstream files, so the next
schema change fails here with the file and column name. Also the WP-E plug-in returns its documented columns."""
import re
import sys
from pathlib import Path

import pandas as pd
import pytest

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
import intlib as I  # noqa: E402


@pytest.mark.parametrize("key", sorted(I.INPUTS))
def test_declared_columns_exist(key):
    path, cols = I.INPUTS[key]
    assert Path(path).exists(), f"{key}: {path} missing"
    head = set(pd.read_csv(path, sep="\t", nrows=0).columns)
    miss = [c for c in cols if c not in head]
    assert not miss, f"{Path(path).relative_to(I.REPO)}: missing column(s) {miss}"


def test_read_input_names_file_and_column(tmp_path, monkeypatch):
    p = tmp_path / "x.tsv"          # never inside results/integrated/work/ (the test writes nothing into the repository)
    p.write_text("a\tb\n1\t2\n")
    monkeypatch.setitem(I.INPUTS, "_t", (p, ["a", "zz"]))
    with pytest.raises(KeyError, match="zz"):
        I.read_input("_t")


def test_model_plugin_columns():
    g, l_ = I.load_model_overrides()
    assert list(g.columns) == list(I.MODEL_OVERRIDE_COLUMNS) == list(l_.columns)
    assert not g.gene_id.duplicated().any() and not l_.locus_id_module10.duplicated().any()


def test_no_retired_flags_in_module11_code():
    """brief: grep for the withdrawn statistics / retired egg flag in module-11 code returns only lines that say so"""
    own = [p for p in HERE.parent.glob("*.py")
           if p.name not in ("09_inventory_manifest.py", "10_render_synthesis.py", "numbers_lint.py")]
    pat = re.compile(r"mannwhitney|cliff|zscore|z_tsol|bh_q|outlier|egg_detected", re.I)
    for p in own:
        for n, line in enumerate(p.read_text().splitlines(), 1):
            if pat.search(line):
                assert re.search(r"withdrawn|retired", line, re.I), f"{p.name}:{n}: {line.strip()}"
