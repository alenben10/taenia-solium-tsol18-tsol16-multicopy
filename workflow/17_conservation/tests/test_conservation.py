"""Tests of the S2-19 conservation table (workflow/17_conservation/21_taenia_conservation.py outputs).

Run from the repository root:  python3 -m pytest -q workflow/17_conservation/tests/test_conservation.py
Three identities are recomputed independently with EMBOSS needle 6.6 (env adhesome-antigen; override with
ADHESOME_TOOL_NEEDLE) and our own identity code on its gapped output; skipped if needle is not found.
"""
import hashlib
import json
import os
import re
import shutil
import subprocess
import tempfile
from pathlib import Path

import pandas as pd
import pytest

ROOT = Path(__file__).resolve().parents[3]
OUT = ROOT / "results/conservation"
SP = ["tsag", "tasi", "tmul"]
NAMED = {"TSOL18", "TSOL16A", "TSOL45-1A_d1", "TSOL45-1A_d2", "TSO45-4", "Tso31", "Tsol15"}
PUBLISHED_ROWS = {"published:AF017788.1", "published:AY147841.1", "published:AF267115.1", "published:AF267124.1",
                  "published:AY752889.1", "published:GU338867.1"}


def tsv(p):
    return pd.read_csv(p, sep="\t", dtype=str, keep_default_na=False)


@pytest.fixture(scope="module")
def LT():
    return tsv(OUT / "conservation_table.tsv")


@pytest.fixture(scope="module")
def WT():
    return tsv(OUT / "conservation_table_wide.tsv")


@pytest.fixture(scope="module")
def NT():
    return tsv(OUT / "named_antigens_conservation.tsv")


def num(s):
    return pd.to_numeric(s, errors="coerce")


def test_definitions_written_and_parse():
    d = tsv(OUT / "conservation_definitions.tsv")
    par = {r.parameter: float(r.value) for r in d.itertuples() if r.parameter}
    for k in ("min_cov_shorter", "min_cov_longer", "within_points", "min_unit_cov", "contig_edge_bp", "gap_open",
              "gap_extend", "pair_max_drop"):
        assert k in par
    run = json.load(open(OUT / "run.json"))
    assert run["inputs"]["results/conservation/conservation_definitions.tsv"] == hashlib.md5(
        (OUT / "conservation_definitions.tsv").read_bytes()).hexdigest()


def test_one_row_per_unit_and_species(LT, WT):
    assert not LT.duplicated(["unit_id", "species"]).any()
    per = LT.groupby("unit_id").species.apply(lambda s: sorted(s))
    assert all(v == sorted(SP) for v in per)
    assert set(WT.unit_id) == set(LT.unit_id) and len(WT) == WT.unit_id.nunique()


def test_scope_matches_member_table(LT):
    mtp = ROOT / "results/integrated/gene_models/family_member_table.tsv"
    run = json.load(open(OUT / "run.json"))
    if hashlib.md5(mtp.read_bytes()).hexdigest() != run["member_table_md5_at_start"]:
        pytest.skip("member table changed since the run: re-run 21_taenia_conservation.py")
    mt = tsv(mtp)
    scope = set(mt[mt.family_class.isin(["OAF_member", "OAF_oncA_mixed"])].unit_id) | {"TsM_000501100"}
    rows = set(LT[LT.block != "published_reference"].unit_id)
    assert rows == scope
    assert set(LT[LT.block == "published_reference"].unit_id) == PUBLISHED_ROWS
    assert not set(mt[mt.family_class == "oncA_like"].unit_id) & set(LT.unit_id)


def test_identities_in_range(LT, WT):
    cols = ["pct_identity_FnIII_unit", "pct_identity_FnIII_d2", "pct_identity_pair_mean", "pct_identity_full_length"]
    for c in cols:
        v = num(LT[c]).dropna()
        assert ((v >= 0) & (v <= 100)).all(), c
    for c in [c for c in WT.columns if c.startswith("pct_identity") or c.endswith("pct_identity_unit")]:
        v = num(WT[c]).dropna()
        assert ((v >= 0) & (v <= 100)).all(), c
    for c in ["unit_coverage_tsol", "unit_coverage_counterpart"]:
        v = num(LT[c]).dropna()
        assert ((v >= 0) & (v <= 1)).all(), c
    # full length only where the T. solium protein is complete
    inc = LT[~LT.tsol_protein_prediction_status.isin(["complete_protein", "published_complete_cds"])]
    assert (inc.pct_identity_full_length == "NA").all()


def test_reciprocal_and_call_consistent(LT):
    c = LT[LT.orthology_call == "clear_orthologue_or_clade_mate"]
    assert (c.reciprocal_best == "yes").all()
    assert ((c.same_named_type == "yes") | (c.same_stable_clade == "yes")).all()
    n = LT[LT.orthology_call == "no_clear_counterpart"]
    assert ((n.reciprocal_best == "no") | ((n.same_named_type == "no") & (n.same_stable_clade != "yes"))).all()
    assert set(LT.orthology_call) <= {"clear_orthologue_or_clade_mate", "no_clear_counterpart"}
    # the counterpart is always listed, also when there is no clear counterpart
    assert (LT.counterpart != "NA").all()
    # n within 2 points counts the listed ids
    assert (num(LT.n_counterparts_within_2pct) == LT.counterparts_within_2pct.str.count(r"\(")).all()
    assert (num(LT.n_counterparts_within_2pct) >= 1).all()


def test_named_antigens_present(NT, LT):
    assert set(NT.antigen) == NAMED
    for t in SP:
        assert (NT[f"{t}_counterpart_of_published_protein"] != "NA").all()
    r = NT.set_index("antigen")
    # TSOL18 / TSOL16A published homologues of T. saginata are in the table
    assert "X95983.2" in r.loc["TSOL18", "tsag_published_homologue"]
    assert "JX489220.1" in r.loc["TSOL16A", "tsag_published_homologue"]
    assert r.loc["TSOL16A", "tasi_published_homologue"] == "none published"


def _needle():
    exe = os.environ.get("ADHESOME_TOOL_NEEDLE") or shutil.which("needle")
    if not exe:
        base = os.environ.get("ADHESOME_CONDA_BASE") or (
            os.path.dirname(os.path.dirname(os.environ["CONDA_EXE"])) if os.environ.get("CONDA_EXE") else
            os.path.expanduser("~/anaconda3"))
        cand = os.path.join(base, "envs/adhesome-antigen/bin/needle")
        exe = cand if os.path.exists(cand) else None
    return exe


def _fa(p, key=lambda h: h.split()[0]):
    d, k = {}, None
    for line in open(p):
        if line.startswith(">"):
            k = key(line[1:].strip())
            d[k] = []
        else:
            d[k].append(line.strip())
    return {a: "".join(b) for a, b in d.items()}


def _needle_identity(exe, a, b):
    wd = ROOT / "data/conservation/taenia"
    wd.mkdir(parents=True, exist_ok=True)
    env = dict(os.environ, PATH=os.path.dirname(exe) + os.pathsep + os.environ.get("PATH", ""))
    with tempfile.TemporaryDirectory(dir=wd) as td:
        pa, pb, po = Path(td, "a.fa"), Path(td, "b.fa"), Path(td, "o.fa")
        pa.write_text(">a\n" + a + "\n")
        pb.write_text(">b\n" + b + "\n")
        subprocess.run([exe, "-asequence", str(pa), "-bsequence", str(pb), "-gapopen", "10", "-gapextend", "0.5",
                        "-aformat3", "fasta", "-outfile", str(po), "-auto"], check=True, capture_output=True, env=env)
        al = _fa(po)
    x, y = al["a"], al["b"]
    both = [i for i in range(len(x)) if x[i] != "-" and y[i] != "-"]
    i0, i1 = both[0], both[-1]
    cols = i1 - i0 + 1
    ident = sum(1 for i in range(i0, i1 + 1) if x[i] == y[i] and x[i] != "-")
    return 100.0 * ident / cols


def _unit(seq, coords):
    m = re.search(r"(\d+)-(\d+)", coords)
    return seq[int(m.group(1)) - 1:int(m.group(2))]


@pytest.mark.parametrize("row,species,pubkey,pub_units", [
    ("published:AF017788.1", "tsag", "AF017788.1_cds1", "22-118"),
    ("published:AY147841.1", "tasi", "AY147841.1_cds1", "28-124"),
    ("published:AY752889.1", "tmul", "AY752889.1_cds1", "27-123"),
])
def test_spot_check_identity_with_needle(LT, row, species, pubkey, pub_units):
    exe = _needle()
    if not exe:
        pytest.skip("EMBOSS needle not found")
    r = LT[(LT.unit_id == row) & (LT.species == species)].iloc[0]
    pub = _fa(ROOT / "data/antigen_family/refseqs/published_proteins.faa")[pubkey]
    prot = _fa(ROOT / f"data/proteomes/{species}.longest_isoform.faa", key=lambda h: "|".join(h.split("|")[:2]))
    assert r.counterpart_kind == "gene_model"
    cseq = prot[r.counterpart]
    cu = r.counterpart_units_compared.split(";")[0]
    a, b = _unit(pub, pub_units), _unit(cseq, cu.split(":", 1)[1])
    got = _needle_identity(exe, a, b)
    assert abs(got - float(r.pct_identity_FnIII_unit)) <= 1.0, (got, r.pct_identity_FnIII_unit)
