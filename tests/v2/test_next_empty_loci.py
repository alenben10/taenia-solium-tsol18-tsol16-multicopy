"""Zero loci is a RESULT, not a failure (round-2 phase B: the dinucleotide-shuffled negative control gave
154 HSPs -> 0 chains -> 0 loci and the fixed-rule chain crashed on a header-less loci.tsv).

Through the real _next scripts (subprocesses, no external tools: no hmmsearch / mmseqs / blastn):
  (a) an empty hit table (header only) and (b) HSPs without any anchor (synthetic hits, --min-pident 101)
  -> hsp_to_loci.py (bits and E-value mode) -> annotate_loci.py -> validate_loci.py -> locus_family.py empty-units /
  assign -> te_repeat_filter.py filter, asserting header-only outputs whose columns equal those of a NON-empty run
  on the synthetic truth set. A missing or truncated input must still fail."""
from __future__ import annotations

import gzip
import importlib.util
import os
import subprocess
import sys
from pathlib import Path

import pandas as pd
import pytest

REPO = Path(__file__).resolve().parents[2]
NEXT = REPO / "workflow" / "04_loci_next"
DATA = Path(__file__).parent / "data"
ENV = dict(os.environ, PYTHONDONTWRITEBYTECODE="1", CUDA_VISIBLE_DEVICES="", OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1",
           MKL_NUM_THREADS="1")
HIT_HEADER = ("query\ttarget\tevalue\tbits\traw\tpident\tfident\tnident\talnlen\tmismatch\tgapopen\tqstart\tqend\tqframe\t"
              "qorfstart\tqorfend\tqlen\ttstart\ttend\ttlen\tqcov\ttcov\tcigar\tqheader\ttheader\n")
SUMMARIES = ["summary_family", "summary_taxon", "summary_family_taxon", "summary_region", "summary_family_cluster"]


def py(script, *args, ok=True):
    r = subprocess.run([sys.executable, "-B", str(script), *map(str, args)], env=ENV, capture_output=True, text=True,
                       cwd=REPO)
    if ok:
        assert r.returncode == 0, f"{script} failed:\n{r.stdout[-2000:]}\n{r.stderr[-4000:]}"
    return r


def header(p: Path) -> list[str]:
    return p.read_text().split("\n", 1)[0].split("\t")


def nrows(p: Path) -> int:
    return len(pd.read_csv(p, sep="\t"))


def _load(name):
    spec = importlib.util.spec_from_file_location(f"_empty_{name}", NEXT / f"{name}.py")
    m = importlib.util.module_from_spec(spec)
    sys.path.insert(0, str(NEXT))
    try:
        spec.loader.exec_module(m)
    finally:
        sys.path.remove(str(NEXT))
    return m


@pytest.fixture(scope="module")
def chain(synth_fixture_ok, tmp_path_factory):
    """runs the chain on the non-empty synthetic hits (reference schema) and on the two empty cases."""
    s = synth_fixture_ok
    w = tmp_path_factory.mktemp("next_empty")
    md = pd.read_csv(s / "library_metadata.tsv.gz", sep="\t", dtype=str)
    md.assign(support_cluster=md.accession)[["accession", "support_cluster"]].to_csv(w / "sc.tsv.gz", sep="\t", index=False)
    with gzip.open(w / "empty.hits.tsv.gz", "wt") as fh:
        fh.write(HIT_HEADER)
    pd.DataFrame(columns=["gene_id", "pfam_acc", "pfam_name"]).to_csv(w / "pfam.tsv", sep="\t", index=False)
    ld = _load("locus_domains")
    ps_spec = importlib.util.spec_from_file_location("_empty_pfam_scan", REPO / "workflow/05_domains/pfam_scan.py")
    ps = importlib.util.module_from_spec(ps_spec)
    ps_spec.loader.exec_module(ps)
    cases = {"ref": ["--hits", DATA / "synth_main.hits.tsv.gz", "--hits", f"self={DATA / 'synth_self.hits.tsv.gz'}"],
             "empty_table": ["--hits", w / "empty.hits.tsv.gz"],
             "no_anchor": ["--hits", DATA / "synth_main.hits.tsv.gz", "--hits", f"self={DATA / 'synth_self.hits.tsv.gz'}",
                           "--min-pident", 101]}  # no HSP can be an anchor (identity >= 101 %)
    for case, hits in cases.items():
        for mode in ("bits", "evalue"):
            d = w / case / mode
            extra = ["--support-clusters", w / "sc.tsv.gz"] if mode == "bits" else []
            py(NEXT / "hsp_to_loci.py", *hits, "--metadata", s / "library_metadata.tsv.gz", "--genome", s / "genome.fna",
               "--anchor-mode", mode, *extra, "--chunksize", 500, "--outdir", d, "--prefix", "x")
            py(NEXT / "annotate_loci.py", "--loci", d / "x.loci.tsv", "--gff3", s / "truth_models.gff3", "--out-prefix", d / "x")
            # locus Pfam tables as locus_domains.py writes them (its hmmsearch over Pfam-A is not run here): the
            # zero-locus case is exercised for real by the negative control; here only its schema is used
            pd.DataFrame(columns=ld.LOCUS_DOMAINS_COLS).to_csv(d / "x.locus_domains.tsv", sep="\t", index=False)
            ps.write_tsv(d / "x.locus_pfam.tsv", [])
            (d / "x.locus_protein.faa").write_text("")
            rule = ["--hc-support-rule", "v1", "--hc-evalue-column", "auto"] if mode == "bits" else \
                ["--hc-support-rule", "v0", "--hc-evalue-column", "best_chain_evalue"]
            py(NEXT / "validate_loci.py", "--dataset", "x", "--loci-dir", d, "--search-dirs", "none",
               "--gff3", s / "truth_models.gff3", "--pfam", w / "pfam.tsv", "--pfam-subga", "none",
               "--metadata", s / "library_metadata.tsv.gz", "--controls", "none", "--outdir", d / "validation",
               "--prefix", "x", *rule)
            if case != "ref":
                py(NEXT / "locus_family.py", "empty-units", "--faa", d / "x.locus_protein.faa",
                   "--loci-final", d / "validation/x_loci_final.tsv", "--out", d / "units/x.loci")
            py(NEXT / "locus_family.py", "assign", "--dataset", "x", "--loci-final", d / "validation/x_loci_final.tsv",
               "--locus-pfam", d / "x.locus_pfam.tsv", "--units-prefix", d / "units/x.loci", "--annotated", "yes", *rule,
               "--out-family", d / "x.locus_family.tsv", "--out-final", d / "x.loci_final_pre_te.tsv",
               "--out-json", d / "x.locus_family.json")
    return s, w


@pytest.mark.parametrize("case", ["empty_table", "no_anchor"])
@pytest.mark.parametrize("mode", ["bits", "evalue"])
def test_header_only_outputs_with_reference_schema(chain, case, mode):
    _, w = chain
    ref, d = w / "ref" / mode, w / case / mode
    assert nrows(ref / "x.loci.tsv") > 0  # the reference really is non-empty
    for f in ["loci.tsv", "chains.tsv", "loci_annotated.tsv"] + [f"{s}.tsv" for s in SUMMARIES]:
        assert header(d / f"x.{f}") == header(ref / f"x.{f}"), f
    for f in ["loci.tsv", "chains.tsv", "loci_annotated.tsv", "summary_family.tsv"]:
        assert nrows(d / f"x.{f}") == 0, f
    reg = pd.read_csv(d / "x.summary_region.tsv", sep="\t")
    assert reg.to_dict("records")[0]["n_loci"] == 0 and len(reg) == 1
    assert (d / "x.loci.bed").read_text() == ""
    assert (d / "x.loci.gff3").read_text() == "##gff-version 3\n"
    qc = pd.read_csv(d / "x.qc.tsv", sep="\t").set_index("metric").value
    assert int(qc["loci_total"]) == 0 and int(qc["chains_total"]) == 0
    if case == "no_anchor":
        assert int(qc["main.hsps_total"]) > 0  # HSPs were read, none anchored
    # validate_loci: every table has the columns of the non-empty run
    for p in sorted((ref / "validation").glob("x_*.tsv")):
        e = d / "validation" / p.name
        assert e.exists(), p.name
        assert header(e) == header(p), p.name
    for f in ["x_loci_final.tsv", "x_loci_slim.tsv", "x_family_counts.tsv", "x_tier_counts.tsv", "x_novel.tsv",
              "x_distributions.tsv", "x_taxon.tsv", "x_bacterial.tsv"]:
        assert nrows(d / "validation" / f) == 0, f
    fc = pd.read_csv(d / "validation/x_filter_counts.tsv", sep="\t").set_index("metric").value
    assert fc["loci"] == 0 and fc["loci_high_confidence"] == 0
    # family assignment
    for f in ["x.locus_family.tsv", "x.loci_final_pre_te.tsv"]:
        assert header(d / f) == header(ref / f) and nrows(d / f) == 0, f
    assert nrows(d / "units/x.loci.units.tsv") == 0 and nrows(d / "units/x.loci.proteins.tsv") == 0


def test_unit_placeholder_schema_equals_classifier_zero_unit_schema():
    """the header-only classifier outputs = the frozen classifier's own zero-unit schema (written by it for the
    reversed control, which has proteins but no FnIII-like unit) when that run exists on this machine."""
    lf = _load("locus_family")
    ub = REPO / "data/search_validation/negctrl_r2/view/data/loci_next/negctrl_rev/units_bits/negctrl_rev.loci"
    wb = REPO / "data/loci_next/tsol_wbps/units_bits/tsol_wbps.loci.proteins.tsv"
    if wb.exists():
        assert header(wb) == lf.PROTEINS_EMPTY_COLS
    if not Path(f"{ub}.units.tsv").exists():
        pytest.skip("reversed-control classifier output not on this machine")
    assert header(Path(f"{ub}.units.tsv")) == lf.UNITS_EMPTY_COLS
    assert header(Path(f"{ub}.proteins.tsv")) == lf.PROTEINS_EMPTY_COLS


def test_te_filter_zero_loci(chain, tmp_path):
    """te_repeat_filter.py filter on zero loci: header-only evidence table with the explicit EV columns; the files
    `run` writes for zero loci (comment-only domtbl, empty blastn tables; no external tool is called) are used."""
    s, w = chain
    d = w / "no_anchor" / "bits"
    te = tmp_path / "te"
    te.mkdir()
    (te / "flanks_te.domtbl").write_text("# no flank sequences in flanks_6frame.faa (prep): nothing searched\n")
    for f in ["loci_exonic.blastn.tsv", "baseline_genes_cds.blastn.tsv", "baseline_genes_cds.fa"]:
        (te / f).write_text("")
    md = pd.read_csv(s / "library_metadata.tsv.gz", sep="\t", dtype=str)  # library_metadata columns the filter reads
    md.assign(protein_name=md.description, pfam="")[["accession", "protein_name", "pfam"]].to_csv(
        tmp_path / "meta.tsv", sep="\t", index=False)
    py(NEXT / "te_repeat_filter.py", "filter", "--loci", d / "x.loci_final_pre_te.tsv", "--locus-pfam", d / "x.locus_pfam.tsv",
       "--locus-protein", d / "x.locus_protein.faa", "--chains", d / "x.chains.tsv",
       "--metadata", tmp_path / "meta.tsv", "--outdir", te, "--family-column", "family_locus", "--max-copies", 3,
       "--out-loci", te / "x.te_filter_loci.tsv", "--out-summary", te / "x.te_filter_summary.tsv")
    tf = _load("te_repeat_filter")
    E = pd.read_csv(te / "x.te_filter_loci.tsv", sep="\t")
    assert len(E) == 0 and "locus_id" in E.columns and set(tf.EV_COLS) <= set(E.columns)
    S = pd.read_csv(te / "x.te_filter_summary.tsv", sep="\t")
    assert (S[S.subset == "all"].n_loci == 0).all() and S.criterion.eq("max_copies").any()


def test_failed_inputs_still_fail(chain, tmp_path):
    """an empty RESULT is header-only; a missing / truncated input must still make the step fail."""
    s, w = chain
    d = w / "no_anchor" / "bits"
    (tmp_path / "zero.hits.tsv.gz").write_bytes(gzip.compress(b""))
    r = py(NEXT / "hsp_to_loci.py", "--hits", tmp_path / "zero.hits.tsv.gz", "--outdir", tmp_path / "o", "--prefix", "x", ok=False)
    assert r.returncode != 0  # a 0-byte hit table is not an empty result
    (tmp_path / "trunc.loci.tsv").write_text("\n")
    r = py(NEXT / "locus_family.py", "empty-units", "--faa", d / "x.locus_protein.faa", "--loci-final",
           tmp_path / "trunc.loci.tsv", "--out", tmp_path / "u/x", ok=False)
    assert r.returncode != 0 and not (tmp_path / "u/x.units.tsv").exists()
    r = py(NEXT / "locus_family.py", "empty-units", "--faa", tmp_path / "missing.faa", "--loci-final",
           d / "validation/x_loci_final.tsv", "--out", tmp_path / "u/x", ok=False)
    assert r.returncode != 0
    ref = w / "ref" / "bits"
    r = py(NEXT / "locus_family.py", "empty-units", "--faa", d / "x.locus_protein.faa", "--loci-final",
           ref / "validation/x_loci_final.tsv", "--out", tmp_path / "u/x", ok=False)
    assert r.returncode != 0 and "not a header-only" in r.stderr  # loci present -> the classifier must run
    (tmp_path / "x.faa").write_text(">L1\nMKV\n")
    r = py(NEXT / "locus_family.py", "empty-units", "--faa", tmp_path / "x.faa", "--loci-final",
           d / "validation/x_loci_final.tsv", "--out", tmp_path / "u/x", ok=False)
    assert r.returncode != 0 and "holds sequences" in r.stderr


def test_negctrl_zero_count_bound():
    nr = _load("negctrl_r2_summary")
    assert round(nr.poisson_upper_one_sided(0), 3) == 2.996
    F = pd.DataFrame(columns=["clean", "high_confidence", "domain_confirmed", "domain_confirmed_set", "novel_locus_filter"])
    for _, _, mask in nr.CLASSES:
        assert int(mask(F).sum()) == 0
