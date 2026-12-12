"""End-to-end locus validation on the synthetic truth set (no GPU: uses the frozen MMseqs2-GPU
hit tables in tests/v2/data, produced by run_translated_search.sh on make_synth_v2.py output)."""
from __future__ import annotations

import json
from pathlib import Path

import pandas as pd
import pytest

import annotate_loci
import hsp_to_loci
import validate_synth

DATA = Path(__file__).parent / "data"


@pytest.fixture(scope="module")
def loci_run(synth_fixture_ok, tmp_path_factory):
    s = synth_fixture_ok
    out = tmp_path_factory.mktemp("loci")
    rc = hsp_to_loci.main(["--hits", str(DATA / "synth_main.hits.tsv.gz"),
                           "--hits", f"self={DATA / 'synth_self.hits.tsv.gz'}",
                           "--metadata", str(s / "library_metadata.tsv.gz"), "--genome", str(s / "genome.fna"),
                           "--outdir", str(out), "--prefix", "syn", "--chunksize", "500"])  # small chunks: streaming
    assert rc == 0
    loci = pd.read_csv(out / "syn.loci.tsv", sep="\t", keep_default_na=False, na_values=[""])
    truth = json.load(open(s / "truth.json"))
    return s, out, loci, truth


def test_locus_level_metrics(loci_run):
    s, out, loci, truth = loci_run
    per, m = validate_synth.evaluate(loci, truth)
    assert m["recall"] == 1.0 and m["precision"] == 1.0
    assert m["n_merged_loci"] == 0
    assert m["split_genes"] == ["multidomain_LEC_INT_nofused"]          # documented known-hard case
    assert m["boundary_frac_both_within_tol"] >= 0.85
    assert set(m["boundary_off_genes"]) <= {"geneC_tandem_domains_one_ORF", "collagen_like", "mito_cox1",
                                            "repeat_domain_gene"}
    assert m["family_accuracy"] == 1.0
    for f in validate_synth.FLAGS:
        a, b = m[f"flag_{f}_sensitivity"].split("/")
        assert a == b, f
        assert m[f"flag_{f}_false"] == [], f


def test_tandem_paralogues_and_nested_genes(loci_run):
    _, _, loci, truth = loci_run
    t = {x["id"]: x for x in truth}
    c7 = loci[loci["contig"] == "contig7"].sort_values("start")
    assert len(c7) == 3
    for (_, r), k in zip(c7.iterrows(), [1, 2, 3]):
        s, e = t[f"paralog{k}_FN3"]["span"]
        assert abs(r.start - s) <= 30 and abs(r.end - e) <= 30
    c8 = loci[loci["contig"] == "contig8"]
    assert sorted(c8["strand"]) == ["+", "-"]


def test_outputs_and_qc(loci_run):
    _, out, loci, _ = loci_run
    for suf in ["chains.tsv", "loci.tsv", "loci.bed", "loci.gff3", "summary_family.tsv", "summary_taxon.tsv",
                "qc.tsv", "params.json"]:
        assert (out / f"syn.{suf}").exists(), suf
    qc = dict(l.rstrip("\n").split("\t") for l in open(out / "syn.qc.tsv"))
    assert int(qc["loci_total"]) == len(loci)
    bed = pd.read_csv(out / "syn.loci.bed", sep="\t", header=None)
    assert (bed[1] == loci["start"] - 1).all() and (bed[2] == loci["end"]).all()
    big = loci[loci["contig"] == "contig15"].iloc[0]
    assert big.n_supporting_targets > 2000                 # > pass-1 cap of the fixture search (100)


def test_annotation_against_gene_models(loci_run):
    s, out, loci, truth = loci_run
    genes = annotate_loci.parse_gff3(s / "truth_models.gff3")
    ann, gh = annotate_loci.annotate(loci, genes)
    per, _ = validate_synth.evaluate(loci, truth)
    want = {"full": "annotated", "partial": "partially_annotated", "none": "novel"}
    t = {x["id"]: x for x in truth}
    st = ann.set_index("locus_id")["annotation_status"]
    n = 0
    for r in per.itertuples():
        for lid in str(r.loci).split(","):
            if lid and lid != "nan":
                assert st[lid] == want[t[r.truth_id]["annot"]], (r.truth_id, lid)
                n += 1
    assert n >= 28
    nested = ann[(ann["contig"] == "contig8") & (ann["strand"] == "+")].iloc[0]
    assert "geneQ_minus_nested" in nested.antisense_genes
    split = gh[gh["gene_id"] == "gene:multidomain_LEC_INT_nofused"].iloc[0]
    assert split.n_loci == 2                                 # reverse table exposes the split gene
