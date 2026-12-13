"""workflow/04_loci_next end-to-end on the synthetic truth set (frozen MMseqs2 hit fixtures, no GPU):
legacy equivalence with workflow/04_loci, bits-mode synthetic validation, the _next validate_loci (controls,
filter counts, three high_confidence versions, pilot/rest split) and both threshold sweeps.
All _next scripts run in subprocesses (their `import loci_lib` must not see workflow/04_loci/loci_lib.py)."""
from __future__ import annotations

import gzip
import json
import os
import subprocess
import sys
from pathlib import Path

import pandas as pd
import pytest

import validate_synth

REPO = Path(__file__).resolve().parents[2]
NEXT = REPO / "workflow" / "04_loci_next"
OLD = REPO / "workflow" / "04_loci" / "superseded_production_evalue" / "04_loci"  # production code after the migration
DATA = Path(__file__).parent / "data"
ENV = dict(os.environ, PYTHONDONTWRITEBYTECODE="1", CUDA_VISIBLE_DEVICES="")
LEGACY_FILES = ["loci.tsv", "chains.tsv", "loci.bed", "loci.gff3", "summary_family.tsv", "summary_taxon.tsv",
                "summary_family_taxon.tsv"]


def py(script, *args):
    r = subprocess.run([sys.executable, "-B", str(script), *map(str, args)], env=ENV, capture_output=True, text=True)
    assert r.returncode == 0, f"{script} failed:\n{r.stdout[-2000:]}\n{r.stderr[-4000:]}"
    return r


def hsp_args(s):
    return ["--hits", DATA / "synth_main.hits.tsv.gz", "--hits", f"self={DATA / 'synth_self.hits.tsv.gz'}",
            "--metadata", s / "library_metadata.tsv.gz", "--genome", s / "genome.fna", "--chunksize", 500]


@pytest.fixture(scope="module")
def run(synth_fixture_ok, tmp_path_factory):
    s = synth_fixture_ok
    w = tmp_path_factory.mktemp("next_e2e")
    # support clusters for the synthetic library: all Platyhelminthes proteins of one family form one cluster
    md = pd.read_csv(s / "library_metadata.tsv.gz", sep="\t", dtype=str)
    md["support_cluster"] = [f"P:{f}" if t == "Platyhelminthes" else a
                             for a, f, t in zip(md.accession, md.primary_family, md.taxon_group)]
    md["is_protected"] = md.taxon_group.eq("Platyhelminthes")
    md[["accession", "support_cluster", "is_protected", "taxon_group"]].to_csv(w / "sc.tsv.gz", sep="\t", index=False)
    (w / "pilot.txt").write_text("contig1\ncontig13\n")
    py(OLD / "hsp_to_loci.py", *hsp_args(s), "--outdir", w / "orig", "--prefix", "syn")
    py(NEXT / "hsp_to_loci.py", *hsp_args(s), "--outdir", w / "legacy", "--prefix", "syn", "--anchor-mode", "evalue",
       "--output-columns", "legacy")
    py(NEXT / "hsp_to_loci.py", *hsp_args(s), "--outdir", w / "bits", "--prefix", "syn", "--support-clusters",
       w / "sc.tsv.gz", "--pilot-contigs", w / "pilot.txt")
    py(NEXT / "annotate_loci.py", "--loci", w / "bits" / "syn.loci.tsv", "--gff3", s / "truth_models.gff3",
       "--out-prefix", w / "bits" / "syn")
    # tiny Pfam table of the synthetic gene models (validate_loci Pfam-concordance section)
    pd.DataFrame([("geneA_plus_3exons", "PF00041", "fn3"), ("paralog1_FN3", "PF00041", "fn3"),
                  ("collagen_like", "PF01391", "Collagen")], columns=["gene_id", "pfam_acc", "pfam_name"]) \
        .to_csv(w / "pfam.tsv", sep="\t", index=False)
    py(NEXT / "validate_loci.py", "--dataset", "syn", "--loci-dir", w / "bits", "--search-dirs", "none",
       "--gff3", s / "truth_models.gff3", "--pfam", w / "pfam.tsv", "--pfam-subga", "none",
       "--metadata", s / "library_metadata.tsv.gz",
       "--controls", "ctlA:geneA_plus_3exons,ctlSelf:selfonly_X1,ctlMissing:not_a_gene",
       "--pilot-contigs", w / "pilot.txt", "--outdir", w / "val", "--prefix", "syn")
    return s, w


def test_legacy_equivalence_on_synthetic_fixtures(run):
    _, w = run
    for f in LEGACY_FILES:
        assert (w / "orig" / f"syn.{f}").read_bytes() == (w / "legacy" / f"syn.{f}").read_bytes(), f
    strip = lambda p: [l for l in p.read_text().splitlines() if not l.startswith("seconds_")]  # noqa: E731
    assert strip(w / "orig" / "syn.qc.tsv") == strip(w / "legacy" / "syn.qc.tsv")


def test_bits_mode_outputs_and_synthetic_truth(run):
    s, w = run
    loci = pd.read_csv(w / "bits" / "syn.loci.tsv", sep="\t", keep_default_na=False, na_values=[""])
    orig = pd.read_csv(w / "orig" / "syn.loci.tsv", sep="\t", keep_default_na=False, na_values=[""])
    assert list(loci.columns[:len(orig.columns)]) == list(orig.columns)        # v2 columns are appended
    for c in ["best_chain_evalue_std", "best_chain_evalue_db", "n_nonself_clusters", "family_cluster", "region"]:
        assert c in loci.columns
    assert set(loci.region) == {"pilot", "rest"}
    prm = json.load(open(w / "bits" / "syn.params.json"))
    assert prm["anchor_mode"] == "bits" and prm["params"]["min_bits"] == 63.0 and "per ORF" in prm["search_space_statement"]
    per, m = validate_synth.evaluate(loci, json.load(open(s / "truth.json")))
    assert m["recall"] == 1.0 and m["precision"] == 1.0 and m["family_accuracy"] == 1.0
    for f in validate_synth.FLAGS:
        a, b = m[f"flag_{f}_sensitivity"].split("/")
        assert a == b, f
    # big family: 3001 redundant homologues of which the Platyhelminthes ones collapse into one support cluster
    big = loci[loci.contig == "contig15"].iloc[0]
    assert big.n_nonself_clusters < big.n_nonself_targets


def test_validate_loci_next_controls_and_filter_rows(run):
    _, w = run
    fc = pd.read_csv(w / "val" / "syn_filter_counts.tsv", sep="\t").set_index("metric")
    loci = pd.read_csv(w / "bits" / "syn.loci_annotated.tsv", sep="\t")
    assert fc.loc["loci", "value"] == len(loci) == fc.loc["loci_total", "value"]
    assert fc.loc["loci", "value_pilot"] + fc.loc["loci", "value_rest"] == fc.loc["loci", "value"]
    assert fc.loc["loci_self_only", "value"] >= 1 and fc.loc["loci_low_complexity", "value"] >= 1
    assert fc.loc["loci_mito_contig", "value"] >= 1
    for v in ("v0", "v1", "v2"):
        assert f"loci_high_confidence_novel_{v}" in fc.index
    assert fc.loc["loci_high_confidence", "value"] == fc.loc["loci_high_confidence_v1", "value"]
    ctl = pd.read_csv(w / "val" / "syn_controls.tsv", sep="\t").set_index("control")
    assert ctl.loc["ctlA", "locus_status"] == "annotated" and ctl.loc["ctlA", "locus_region"] == "pilot"
    assert "self_only" in ctl.loc["ctlSelf", "locus_flags"]
    assert ctl.loc["ctlMissing", "gene_coords"] == "gene_not_in_gff3"
    fin = pd.read_csv(w / "val" / "syn_loci_final.tsv", sep="\t")
    assert {"high_confidence_v0", "high_confidence_v1", "high_confidence_v2", "hc_fail_reasons_v1", "hc_rule"} <= set(fin.columns)
    assert len(fin) == len(loci)
    sens = pd.read_csv(w / "val" / "syn_pfam_sensitivity.tsv", sep="\t")
    assert (sens.pfam == "PF00041").any()
    summ = json.load(open(w / "val" / "syn_summary.json"))
    assert summ["v1_support_clusters_available"] is True


def test_sweeps_and_reports(run):
    s, w = run
    py(NEXT / "threshold_sweep.py", "anchor", "--hits", DATA / "synth_main.hits.tsv.gz",
       "--hits", f"self={DATA / 'synth_self.hits.tsv.gz'}", "--metadata", s / "library_metadata.tsv.gz",
       "--genome", s / "genome.fna", "--gff3", s / "truth_models.gff3", "--support-clusters", w / "sc.tsv.gz",
       "--pilot-contigs", w / "pilot.txt", "--bits", "40:63:23", "--dataset", "syn", "--outdir", w / "sweep",
       "--summary", w / "sweep_anchor.tsv")
    sw = pd.read_csv(w / "sweep_anchor.tsv", sep="\t")
    assert set(sw.setting) == {"anchor_evalue_1e-10", "anchor_bits_40", "anchor_bits_63"}
    assert set(sw.region) == {"all", "pilot", "rest"}
    # the sweep's 63-bit setting == the default hsp_to_loci run (filtering chains by max anchor bits is exact)
    a = pd.read_csv(w / "sweep" / "anchor_bits_63" / "syn.loci_annotated.tsv", sep="\t")
    b = pd.read_csv(w / "bits" / "syn.loci_annotated.tsv", sep="\t")
    pd.testing.assert_frame_equal(a[b.columns], b, check_dtype=False)
    a40 = pd.read_csv(w / "sweep" / "anchor_bits_40" / "syn.loci_annotated.tsv", sep="\t")
    assert len(a40) >= len(a)
    py(NEXT / "threshold_sweep.py", "hc", "--loci", w / "val" / "syn_loci_final.tsv", "--pilot-contigs", w / "pilot.txt",
       "--dataset", "syn", "--summary", w / "sweep_hc.tsv")
    hc = pd.read_csv(w / "sweep_hc.tsv", sep="\t")
    assert len(hc) == 5 * 4 * 11 * 3
    x = hc[(hc.region == "all") & (hc.hc_tcov == 0.3) & (hc.novel_support_rule == "targets>=1")].set_index("hc_evalue").n_hc
    assert x[1e-10] >= x[1e-30]                                    # monotone in the E threshold
    py(NEXT / "support_report.py", "--loci-final", w / "val" / "syn_loci_final.tsv", "--dataset", "syn",
       "--out", w / "support.tsv")
    sr = pd.read_csv(w / "support.tsv", sep="\t")
    assert {"redundancy", "novel_support", "confidence_v0_v1", "family_vote"} <= set(sr.section)
