"""Unit tests for workflow/11_integration/join_loci.py against the documented locus schema (round 1).

Fixtures:
  * the synthetic truth genome of tests/v2 (make_synth_v2.py) + the frozen MMseqs2 hit tables, run through the real
    workflow/04_loci/hsp_to_loci.py and annotate_loci.py; a loci_final table is then derived from loci_annotated (the
    columns validate_loci.py adds), so the join is tested on files with the production schema;
  * small hand-made tables for edge cases.
Round-1 rules tested: a dataset without <ds>.loci_final.tsv is `pending` (no fallback, no recomputed hc); the
inherited best-target family label never reaches the master; cross-assembly presence is three-state.
Run:  python -m pytest -q -p no:cacheprovider workflow/11_integration/tests
"""
from __future__ import annotations

import json
import subprocess
import sys
from pathlib import Path

import pandas as pd
import pytest

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[2]
sys.path.insert(0, str(HERE.parent))
sys.path.insert(0, str(REPO / "workflow/04_loci"))
import join_loci as J  # noqa: E402

SYNTH_DATA = REPO / "tests/v2/data"
SYNTH_SHA = "5d247dc3a6ace0bdfe39088a6a7d1a2a0f79e235814e178effc53c9baa428960"


def _master(rows):
    base = dict(row_type="adhesome_gene", gene_id="", locus_id_module10="", families="fn3", oaf_unit_bearing=0,
                wbps_contig="", wbps_start=0, wbps_end=0, wbps_strand="+")
    M = pd.DataFrame([{**base, **r} for r in rows])
    for ds in J.DATASETS:
        for c in ("ids", "best", "domain_family", "family_domain_status", "annotation_status", "n_nonself_targets",
                  "best_tcov", "best_evalue", "high_confidence", "in_adhesome_set", "flags", "overlap"):
            M[f"locus_{c}__{ds}"] = "pending"
    for ds in J.DATASETS[1:]:
        M[f"locus_presence_seqplacement__{ds}"] = "pending"
    M["locus_data_status"] = "pending"
    return M


def _final(rows):
    """loci_final-like table (columns of 07_run/validate_loci.py)."""
    base = dict(best_chain_bits=100.0, best_chain_evalue=1e-30, best_chain_tcov=0.8, n_nonself_targets=5,
                family="igsf", family_vote_frac=1.0, low_complexity=False, mito_contig=False, self_only=False,
                repeat_like=False, frame_shift_or_stop=False, partial_at_contig_edge=False,
                annotation_status="annotated", high_confidence=True, adhesome_set=False, domain_family="",
                family_domain_status="not_confirmed")
    L = pd.DataFrame([{**base, **r} for r in rows])
    L["segments"] = L.apply(lambda r: r.get("segments") if isinstance(r.get("segments"), str) else f"{r.start}-{r.end}",
                            axis=1)
    return L


def _write(root, ds, L, name=None):
    d = root / ds
    d.mkdir(parents=True, exist_ok=True)
    L.to_csv(d / (name or f"{ds}.loci_final.tsv"), sep="\t", index=False)


# ----------------------------------------------------------------------------- synthetic production-schema run
@pytest.fixture(scope="module")
def synth_loci(tmp_path_factory):
    import hashlib
    import annotate_loci
    import hsp_to_loci
    s = tmp_path_factory.mktemp("synth")
    subprocess.run([sys.executable, str(REPO / "tests/v2/synth/make_synth_v2.py"), str(s)], check=True,
                   capture_output=True)
    if hashlib.sha256((s / "genome.fna").read_bytes()).hexdigest() != SYNTH_SHA:
        pytest.skip("synthetic genome differs from the frozen hit fixtures")
    root = tmp_path_factory.mktemp("loci_root")
    d = root / "tsol_wbps"
    d.mkdir()
    rc = hsp_to_loci.main(["--hits", str(SYNTH_DATA / "synth_main.hits.tsv.gz"),
                           "--hits", f"self={SYNTH_DATA / 'synth_self.hits.tsv.gz'}",
                           "--metadata", str(s / "library_metadata.tsv.gz"), "--genome", str(s / "genome.fna"),
                           "--outdir", str(d), "--prefix", "tsol_wbps"])
    assert rc == 0
    annotate_loci.main(["--loci", str(d / "tsol_wbps.loci.tsv"), "--gff3", str(s / "truth_models.gff3"),
                        "--out-prefix", str(d / "tsol_wbps")])
    truth = json.load(open(s / "truth.json"))
    return root, truth


def test_annotated_only_is_pending_then_joined_from_loci_final(synth_loci):
    root, truth = synth_loci
    genes = [t for t in truth if t["cls"] == "gene"]
    M = _master([dict(gene_id=t["id"]) for t in genes])
    placements = {"tsol_wbps": {i: [(t["contig"], e[0], e[1], t["strand"]) for e in t["exons"]]
                                for i, t in enumerate(genes)}}
    # (1) only loci_annotated exists: the dataset is pending (no fallback, no recomputed high_confidence)
    assert J.locus_file(root, "tsol_wbps") is None
    M1, S1, _ = J.join(M.copy(), placements, root)
    assert (M1["locus_overlap__tsol_wbps"] == "pending").all()
    assert S1.set_index("dataset").loc["tsol_wbps", "status"] == "pending"
    # (2) a loci_final with the validate_loci columns appears: the join recovers every synthetic gene
    A = pd.read_csv(root / "tsol_wbps/tsol_wbps.loci_annotated.tsv", sep="\t", keep_default_na=False)
    A["high_confidence"] = True
    A["adhesome_set"] = False
    A["domain_family"] = ""
    A["family_domain_status"] = "not_confirmed"
    A.to_csv(root / "tsol_wbps/tsol_wbps.loci_final.tsv", sep="\t", index=False)
    try:
        M2, S, _ = J.join(M.copy(), placements, root)
        assert (M2["locus_overlap__tsol_wbps"] == "yes").all(), M2.loc[M2["locus_overlap__tsol_wbps"] != "yes", "gene_id"].tolist()
        L = J.load_loci(J.locus_file(root, "tsol_wbps")).set_index("locus_id")
        for i, t in enumerate(genes):
            b = L.loc[M2.loc[i, "locus_best__tsol_wbps"]]
            assert b.contig == t["contig"] and b.strand == t["strand"]
            assert b.start <= t["span"][1] and b.end >= t["span"][0]
        for ds in ("tsol_mex", "tsol_hua", "tsol_pun"):
            assert (M2[f"locus_overlap__{ds}"] == "pending").all()
        assert M2.locus_data_status.iloc[0].startswith("partial: tsol_wbps available")
        s = S.set_index("dataset")
        assert s.loc["tsol_wbps", "status"] == "available" and s.loc["tsol_mex", "status"] == "pending"
        assert s.loc["tsol_wbps", "master_adhesome_genes_with_locus"] == len(genes)
    finally:
        (root / "tsol_wbps/tsol_wbps.loci_final.tsv").unlink()


# ----------------------------------------------------------------------------- edge cases
def test_pending_when_loci_final_missing(tmp_path):
    L = _final([dict(locus_id="x", contig="c1", start=1, end=500, strand="+")])
    for name in ("tsol_mex.loci.tsv", "tsol_mex.loci_annotated.tsv"):        # partial products only
        _write(tmp_path, "tsol_mex", L.drop(columns=["high_confidence", "adhesome_set"]), name)
    M2, S, loci = J.join(_master([dict(gene_id="g")]), {"tsol_mex": {0: [("c1", 10, 400, "+")]}}, tmp_path)
    assert J.locus_file(tmp_path, "tsol_mex") is None
    assert "tsol_mex" not in loci
    assert (M2[[c for c in M2.columns if c.endswith("__tsol_mex") and c.startswith("locus_")]] == "pending").all().all()
    assert set(S.status) == {"pending"}


def test_strand_overlap_and_best_by_bits(tmp_path):
    L = _final([dict(locus_id="a", contig="c1", start=100, end=400, strand="+", best_chain_bits=50),
                dict(locus_id="b", contig="c1", start=150, end=380, strand="+", best_chain_bits=90,
                     domain_family="igsf", family_domain_status="confirmed", adhesome_set=True),
                dict(locus_id="m", contig="c1", start=100, end=400, strand="-", best_chain_bits=500),
                dict(locus_id="tiny", contig="c1", start=395, end=420, strand="+", best_chain_bits=999)])
    _write(tmp_path, "tsol_hua", L)
    M2, _, _ = J.join(_master([dict(gene_id="g1")]), {"tsol_hua": {0: [("c1", 120, 410, "+")]}}, tmp_path)
    assert M2.loc[0, "locus_best__tsol_hua"] == "b"            # highest bits among same-strand overlaps
    assert M2.loc[0, "locus_ids__tsol_hua"] == "b;a"           # 'm' wrong strand, 'tiny' overlap 16 bp < MIN_OV
    assert M2.loc[0, "locus_domain_family__tsol_hua"] == "igsf"
    assert M2.loc[0, "locus_in_adhesome_set__tsol_hua"] == "yes"
    assert M2.loc[0, "locus_high_confidence__tsol_hua"] is True   # read from the file, never recomputed


def test_raw_family_label_never_emitted(tmp_path):
    L = _final([dict(locus_id="x1", contig="c1", start=1, end=500, strand="+", family="lectin_ctype",
                     domain_family="", family_domain_status="not_confirmed"),
                dict(locus_id="x2", contig="c2", start=1, end=500, strand="+", family="taeniid_onco_antigen",
                     domain_family="", family_domain_status="no_pfam_signature", adhesome_set=True)])
    _write(tmp_path, "tsol_wbps", L)
    M = _master([dict(gene_id="g1", families="fn3"), dict(gene_id="g2", families="fn3")])
    M2, S, loci = J.join(M, {"tsol_wbps": {0: [("c1", 10, 400, "+")], 1: [("c2", 10, 400, "+")]}}, tmp_path)
    text = M2.astype(str).to_csv(sep="\t")
    assert "lectin_ctype" not in text and "taeniid_onco_antigen" not in text
    assert M2.loc[0, "locus_domain_family__tsol_wbps"] == ""
    assert M2.loc[1, "locus_domain_family__tsol_wbps"] == J.NOSIG
    assert "family" not in loci["tsol_wbps"].columns and "family_vote_frac" not in loci["tsol_wbps"].columns


def test_three_state_presence():
    for s in ("present", "present_degraded", "not_assessable"):
        v = J.presence_label(s)
        assert v.startswith(s + " [") and v.endswith(J.PRESENCE_TAG + "]")
    assert J.presence_label("absent").startswith("absent [")       # passed through if it ever occurs
    for bad in ("True", "False", "yes", "no", ""):
        assert J.presence_label(bad) == ""                          # never a boolean


def test_presence_joined_by_best_wbps_locus(tmp_path):
    _write(tmp_path, "tsol_wbps", _final([dict(locus_id="L1", contig="c1", start=1, end=500, strand="+")]))
    P = pd.DataFrame([dict(locus_id="L1", state__tsol_mex="present", state__tsol_hua="not_assessable",
                           state__tsol_pun="present_degraded")])
    M2, _, _ = J.join(_master([dict(gene_id="g"), dict(gene_id="h")]),
                      {"tsol_wbps": {0: [("c1", 10, 400, "+")], 1: [("c9", 10, 400, "+")]}}, tmp_path, P)
    assert M2.loc[0, "locus_presence_seqplacement__tsol_hua"].startswith("not_assessable [")
    assert M2.loc[0, "locus_presence_seqplacement__tsol_pun"].startswith("present_degraded [")
    assert M2.loc[1, "locus_presence_seqplacement__tsol_mex"] == "no_wbps_locus"


def test_absent_and_unplaced_rows(tmp_path):
    _write(tmp_path, "tsol_pun", _final([dict(locus_id="x", contig="c9", start=1, end=500, strand="+")]))
    M2, _, _ = J.join(_master([dict(gene_id="g1"), dict(gene_id="g2")]), {"tsol_pun": {0: [("c1", 1, 300, "+")]}}, tmp_path)
    assert M2.loc[0, "locus_overlap__tsol_pun"] == "no"
    assert M2.loc[1, "locus_overlap__tsol_pun"] == "row_not_placed_on_assembly"


def test_missing_documented_columns_raise(tmp_path):
    L = _final([dict(locus_id="x", contig="c1", start=1, end=5, strand="+")]).drop(columns=["adhesome_set"])
    p = tmp_path / "bad.tsv"
    L.to_csv(p, sep="\t", index=False)
    with pytest.raises(ValueError, match="adhesome_set"):
        J.load_loci(p)


def test_sam_blocks_spliced(tmp_path):
    sam = tmp_path / "t.sam"
    sam.write_text("@HD\tVN:1.6\n@SQ\tSN:c1\tLN:10000\n"
                   "TsM_000000300\t0\tc1\t101\t60\t10S50M200N40M2I8M\t*\t0\t0\t*\t*\tNM:i:3\n"
                   "TsM_000000400\t2064\tc1\t5000\t60\t30M\t*\t0\t0\t*\t*\tNM:i:0\n"
                   "tsol_wbps:L005\t16\tc1\t900\t60\t20M\t*\t0\t0\t*\t*\tNM:i:0\n")
    r = J.sam_blocks(sam)
    assert set(r) == {"TsM_000000300", "tsol_wbps:L005"}           # supplementary alignment ignored
    assert r["TsM_000000300"][0] == [("c1", 101, 150, "+"), ("c1", 351, 398, "+")]
    assert r["tsol_wbps:L005"][0] == [("c1", 900, 919, "-")]
    assert r["TsM_000000300"][2] == round(100 / 110, 3)


def test_segments_parser_matches_04_loci():
    import loci_lib
    s = "10-20,30-45"
    assert J.parse_segments(s) == [tuple(x) for x in loci_lib.parse_segments(s)]


def test_real_wbps_join_numbers():
    """the joined WBPS numbers equal the production loci_final (281 adhesome-set loci, 15 novel)"""
    p = REPO / "data/loci/tsol_wbps/tsol_wbps.loci_final.tsv"
    s = REPO / "results/integrated/loci_join_summary.tsv"
    if not p.exists() or not s.exists():
        pytest.skip("production loci or join summary not present")
    L = pd.read_csv(p, sep="\t", usecols=["adhesome_set", "annotation_status", "high_confidence"], low_memory=False)
    S = pd.read_csv(s, sep="\t").set_index("dataset")
    a = L.adhesome_set.astype(str) == "True"
    assert S.loc["tsol_wbps", "n_loci_adhesome_set"] == a.sum()
    assert S.loc["tsol_wbps", "n_loci_adhesome_set_novel"] == (a & (L.annotation_status == "novel")).sum()
    assert S.loc["tsol_wbps", "n_loci_high_confidence"] == (L.high_confidence.astype(str) == "True").sum()
    for ds in ("tsol_mex", "tsol_hua", "tsol_pun"):
        assert S.loc[ds, "status"] == "pending"
