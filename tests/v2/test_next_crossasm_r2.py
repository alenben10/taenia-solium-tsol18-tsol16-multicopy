"""Round 2 of workflow/04_loci_next/cross_assembly.py (R1-29): whole-assembly-alignment (WGA) site states on synthetic
PAF records (both strands, one and two chains, N-gaps, partial / one-sided / multi / short A flank), the rule that
`absent` needs WGA support, pass-through of the round-2 columns and the matrix contract, the Clopper-Pearson
calibration arithmetic, and the driver's DRY_RUN / refusal behaviour."""
from __future__ import annotations

import os
import random
import shutil
import subprocess
import sys
from pathlib import Path

import pandas as pd
import pytest

REPO = Path(__file__).resolve().parents[2]
sys.dont_write_bytecode = True


def _load(name, path):
    import importlib.util
    if name in sys.modules:
        return sys.modules[name]
    spec = importlib.util.spec_from_file_location(name, path)
    mod = importlib.util.module_from_spec(spec)
    sys.modules[name] = mod
    spec.loader.exec_module(mod)
    return mod


CA = _load("cross_assembly", REPO / "workflow" / "04_loci_next" / "cross_assembly.py")
P = CA.Params()

# A contig of 20 kb, locus 5001-6000 (1 kb); WGA windows WL = 4001-5000, WR = 6001-7000
S, E, CLEN = 5001, 6000, 20000


def rec(qs, qe, ts, te, cg, strand="+", t="b1", tlen=100000, tp="P"):
    return CA.WgaRec("a1", CLEN, qs, qe, strand, t, tlen, ts, te, tp, cg)


def state(recs, gaps=None, s=S, e=E, clen=CLEN):
    return CA.wga_site_state(recs, s, e, clen, gaps or {}, P)


# ---------------------------------------------------------------------------------- CIGAR helpers

def test_cigar_aligned_and_project_plus_and_minus():
    r = rec(0, 20000, 0, 19000, "5000M1000I14000M")
    assert r.aligned(5000, 6000) == 0 and r.aligned(4000, 5000) == 1000 and r.aligned(0, 20000) == 19000
    assert r.project(4999) == 4999 and r.project(6000) == 5000 and r.project(5500) == 4999   # inside the insertion
    m = rec(0, 20000, 0, 19000, "14000M1000I5000M", strand="-", tlen=19000)
    assert m.aligned(5000, 6000) == 0 and m.aligned(6000, 7000) == 1000
    assert m.project(19999) == 0 and m.project(0) == 18999 and m.project(4999) == 14000 and m.project(6000) == 13999
    d = rec(0, 20000, 0, 21000, "5000M1000D15000M")
    assert d.project(5000) == 6000 and d.aligned(0, 20000) == 20000
    # PAF without CIGAR: treated as one gap-free block
    assert rec(100, 1100, 0, 1000, "").aligned(0, 2000) == 1000


def test_read_wga_paf_lines():
    ln = "\t".join(map(str, ["a1", CLEN, 0, 20000, "+", "b1", 100000, 0, 20000, 20000, 20000, 60, "tp:A:P",
                             "cg:Z:20000M"]))
    d = CA.wga_records_from_lines([ln, "short\tline"])
    assert list(d) == ["a1"] and d["a1"][0].cg == "20000M" and d["a1"][0].primary


# ---------------------------------------------------------------------------------- WGA states

def test_spanned_contiguous_both_strands():
    w = state([rec(0, 20000, 0, 20000, "20000M")])
    assert w["wga_state"] == "wga_spanned_contiguous" and w["wga_site_len_b"] == 1000
    assert (w["wga_site_start"], w["wga_site_end"]) == (5001, 6000) and w["wga_locus_aligned_frac"] == 1.0
    w = state([rec(0, 20000, 0, 20000, "20000M", strand="-", tlen=20000)])
    assert w["wga_state"] == "wga_spanned_contiguous" and w["wga_site_len_b"] == 1000


def test_spanned_deletion_one_chain_both_strands_and_two_chains():
    w = state([rec(0, 20000, 0, 19000, "5000M1000I14000M")])
    assert w["wga_state"] == "wga_spanned_deletion" and w["wga_site_len_b"] == 0
    w = state([rec(0, 20000, 0, 19000, "14000M1000I5000M", strand="-", tlen=19000)])
    assert w["wga_state"] == "wga_spanned_deletion" and w["wga_site_len_b"] == 0
    two = [rec(0, 5000, 0, 5000, "5000M"), rec(6000, 20000, 5000, 19000, "14000M")]
    w = state(two)
    assert w["wga_state"] == "wga_spanned_deletion" and w["wga_n_chains"] == 2 and w["wga_site_len_b"] == 0


def test_two_chains_locus_aligned_and_discordant():
    two = [rec(0, 5600, 0, 5600, "5600M"), rec(5600, 20000, 5800, 20200, "14400M")]
    w = state(two)
    assert w["wga_state"] == "wga_spanned_two_chains" and w["wga_locus_aligned_frac"] == 1.0
    w = state([rec(0, 5000, 0, 5000, "5000M"), rec(6000, 20000, 0, 14000, "14000M", t="b2")])
    assert w["wga_state"] == "wga_flanks_discordant"
    w = state([rec(0, 5000, 0, 5000, "5000M"), rec(6000, 20000, 90000, 104000, "14000M", tlen=200000)])
    assert w["wga_state"] == "wga_flanks_discordant"          # collinear contig but > |F| + 20 kb apart


def test_n_gap_and_replacement():
    w = state([rec(0, 20000, 0, 19000, "5000M1000I14000M")], gaps={"b1": [(4990, 5010)]})
    assert w["wga_state"] == "wga_n_gap_in_site" and w["wga_site_n_bp"] == 21
    w = state([rec(0, 20000, 0, 20000, "5000M1000I1000D14000M")])
    assert w["wga_state"] == "wga_flanks_collinear_site_unaligned" and w["wga_site_len_b"] == 1000


def test_not_spanned_states():
    # chain runs into the B contig end inside the locus
    assert state([rec(0, 5500, 0, 5500, "5500M", tlen=5500)])["wga_state"] == "wga_locus_aligned_partial"
    assert state([rec(0, 5000, 0, 5000, "5000M", tlen=5000)])["wga_state"] == "wga_flank_only_one_side"
    assert state([])["wga_state"] == "wga_unaligned"
    multi = [rec(5000, 6000, 100, 1100, "1000M"), rec(5000, 6000, 100, 1100, "1000M", t="b2", tp="S")]
    assert state(multi)["wga_state"] == "wga_multi"
    # secondary alignments never span
    assert state([rec(0, 20000, 0, 20000, "20000M", tp="S")])["wga_state"] != "wga_spanned_contiguous"
    # locus 501-1500: no 1 kb on the left
    assert state([], s=501, e=1500)["wga_state"] == "wga_a_flank_short"


def test_every_wga_state_reachable_in_source():
    import inspect
    src = inspect.getsource(CA.wga_site_state)
    for k in CA.WGA_STATES:
        assert k in src or k == "wga_not_run", k


# ---------------------------------------------------------------------------------- decision rule

def fl(contig="b1", strand="+", start=1, end=2000, status="ok", tlen=100000):
    return dict(status=status, contig=contig, strand=strand, start=start, end=end, qs=0, qe=2000, qlen=2000,
                qcov=1.0, ident=1.0, n_equiv=1, tlen=tlen)


SPANNED_DELETED = CA.assess_site(fl(start=1, end=2000), fl(start=2001, end=4000), 1000, {}, P)
SPANNED_PRESENT = CA.assess_site(fl(start=1, end=2000), fl(start=3001, end=5000), 1000, {}, P)


def ev(site_, nuc=(), **kw):
    d = dict(mito=False, repeat_or_lc=False, a_frameshift=False, a_len=1000, nuc=list(nuc), prot=[], site=site_)
    d.update(kw)
    return d


@pytest.mark.parametrize("wga", ["wga_unaligned", "wga_spanned_contiguous", "wga_flank_only_one_side", "wga_multi",
                                 "wga_n_gap_in_site", "wga_flanks_discordant", "wga_locus_aligned_partial"])
def test_absent_needs_wga_deletion(wga):
    c = CA.classify_locus(ev(SPANNED_DELETED, wga=wga), P)
    assert (c["state"], c["reason"], c["reason_pre_wga"]) == ("not_assessable", "wga_not_spanning", "clean_deletion")


def test_absent_with_wga_support_and_site_check():
    assert CA.classify_locus(ev(SPANNED_DELETED), P)["state"] == "absent"                    # round-1 behaviour
    assert CA.classify_locus(ev(SPANNED_DELETED, wga="wga_spanned_deletion"), P)["state"] == "absent"
    ok = dict(wga_state="wga_spanned_deletion", wga_contig="b1", wga_site_start=2001, wga_site_end=2000)
    assert CA.classify_locus(ev(SPANNED_DELETED, wga=ok), P)["state"] == "absent"
    far = dict(ok, wga_site_start=50001, wga_site_end=50000)
    assert CA.classify_locus(ev(SPANNED_DELETED, wga=far), P)["reason"] == "wga_site_discordant"
    other = dict(ok, wga_contig="b7")
    assert CA.classify_locus(ev(SPANNED_DELETED, wga=other), P)["reason"] == "wga_site_discordant"


def test_present_unchanged_by_wga():
    nuc = [dict(contig="b1", strand="+", start=2001, end=3000, exon_cov=1.0, ident=1.0, tlen=100000)]
    for w in ("wga_unaligned", "wga_spanned_deletion", "wga_spanned_contiguous"):
        c = CA.classify_locus(ev(SPANNED_PRESENT, nuc=nuc, wga=w), P)
        assert (c["state"], c["reason"]) == ("present", "placed_syntenic")


# ---------------------------------------------------------------------------------- calibration arithmetic

def test_cp_upper():
    assert CA.cp_upper(0, 100) == pytest.approx(1 - 0.05 ** (1 / 100))
    assert CA.cp_upper(0, 3000) == pytest.approx(0.000998, abs=2e-6)
    from scipy.stats import beta, binom
    u = CA.cp_upper(1, 100)
    assert u == pytest.approx(beta.ppf(0.95, 2, 99)) and u == pytest.approx(0.04656, abs=1e-4)
    assert binom.cdf(1, 100, u) == pytest.approx(0.05, abs=1e-9)       # definition of the exact upper bound
    assert CA.cp_upper(5, 5) == 1.0 and CA.cp_upper(0, 0) != CA.cp_upper(0, 0)


def _corr(states, **cols):
    n = len(states)
    d = dict(locus_id=[f"L{i}" for i in range(n)], assembly_a="tsol_wbps", assembly_b="tsol_mex", contig="c",
             state=states, reason="r", subtype="", reciprocal=[False] * n, n_loci_b=[0] * n,
             best_contig_b=["b"] * n, clean=[True] * n, high_confidence=[False] * n, domain_confirmed_set=[False] * n,
             state_flank_rule=states, wga_state="wga_spanned_contiguous")
    d.update(cols)
    return pd.DataFrame(d)


def test_calibration_rows():
    states = ["present"] * 6 + ["present_degraded", "absent", "not_assessable", "not_assessable"]
    c = _corr(states, reciprocal=[True] * 4 + [False] * 6, n_loci_b=[1] * 5 + [0] * 5,
              high_confidence=[True] * 3 + [False] * 7)
    cal = CA.calibration(c).set_index("subset")
    r = cal.loc["all"]
    assert (r.n_loci, r.present, r.present_degraded, r.absent, r.not_assessable, r.assessable) == (10, 6, 1, 1, 2, 8)
    assert r.false_absent_rate == pytest.approx(1 / 8) and r.false_absent_ub95 == pytest.approx(CA.cp_upper(1, 8), abs=1e-6)
    assert r.frac_not_assessable == pytest.approx(0.2)
    # reciprocity among the 7 present* loci: 4 reciprocal, 1 B locus not reciprocal, 2 sequence only
    assert (r.reciprocal, r.locus_in_b_not_reciprocal, r.sequence_only_no_locus_in_b) == (4, 1, 2)
    assert r.reciprocal_frac_of_present == pytest.approx(4 / 7, abs=1e-6)
    h = cal.loc["high_confidence"]
    assert h.n_loci == 3 and h.absent == 0 and h.false_absent_ub95 == pytest.approx(1 - 0.05 ** (1 / 3), abs=1e-6)
    kn = {r["name"]: r["value"] for r in CA.key_number_rows(c, {"tsol_wbps": "wbps", "tsol_mex": "mex"}, "x")}
    assert kn["crossasm_wbps_vs_mex_absent"] == "1" and kn["crossasm_wbps_vs_mex_hc_absent"] == "0"
    assert "crossasm_wbps_vs_mex_false_absent_ub95" in kn and "crossasm_wbps_vs_mex_reciprocal_frac" in kn


def test_summary_has_no_family_subsets_by_default():
    c = _corr(["present", "absent"], family_locus=["fn3", "family_unconfirmed"])
    s = CA.summarise(c)
    assert set(s.subset) == {"all", "clean"} and set(s.region) == {"all"}
    assert any(x.startswith("family:") for x in CA.summarise(c, family_col="family_locus").subset)


def test_matrix_contract_columns():
    loci = pd.DataFrame(dict(locus_id=["a", "b"], contig="c", start=[1, 10], end=[5, 20], strand="+",
                             high_confidence=[True, False], domain_confirmed_set=[True, False],
                             family_locus=["fn3", "family_unconfirmed"], locus_rule_id="r", extra=[1, 2]))
    t = pd.DataFrame(dict(locus_id=["a", "b"], assembly_b="tsol_mex", state=["present_degraded", "not_assessable"],
                          reason=["x", "y"], subtype=["reciprocal", ""], reciprocal=["True", "False"],
                          locus_id_b=["L9", ""], wga_state=["wga_spanned_contiguous", "wga_unaligned"]))
    m = CA.presence_matrix([t], loci, CA.CROSSASM_MODE)
    assert list(m.columns) == ["locus_id", "contig", "start", "end", "strand", "high_confidence", "domain_confirmed_set",
                               "family_locus", "locus_rule_id", "crossasm_mode", "state__tsol_mex", "reason__tsol_mex",
                               "subtype__tsol_mex", "reciprocal__tsol_mex", "locus_id__tsol_mex", "wga__tsol_mex",
                               "n_present", "n_present_degraded", "n_absent", "n_not_assessable"]
    m = m.set_index("locus_id")
    assert m.loc["a", "reciprocal__tsol_mex"] == True and m.loc["a", "n_present"] == 1  # noqa: E712
    assert m.loc["a", "n_present_degraded"] == 1 and m.loc["b", "n_not_assessable"] == 1
    assert (m.crossasm_mode == "reciprocal_wga_r2").all()


def test_pass_columns():
    for c in ("family_locus", "domain_confirmed", "domain_confirmed_set", "locus_rule_id", "high_confidence", "clean"):
        assert c in CA.PASS


# ---------------------------------------------------------------------------------- end-to-end CLI (minimap2)

MM = os.environ.get("MINIMAP2_BIN") or "minimap2"


@pytest.mark.skipif(shutil.which(MM) is None, reason="minimap2 not found (set MINIMAP2_BIN)")
def test_cli_place_with_wga_and_pass_through(tmp_path):
    rng = random.Random(5)
    a = "".join(rng.choice("ACGT") for _ in range(40000))
    loci = pd.DataFrame(dict(locus_id=["k1", "k2"], contig=["c1", "c1"], start=[10001, 25001], end=[11500, 26500],
                             strand=["+", "-"], segments=["10001-10400,11001-11500", "25001-26500"],
                             family_locus=["fn3", "family_unconfirmed"], domain_confirmed=[True, False],
                             domain_confirmed_set=[True, False], high_confidence=[True, False], clean=[True, True],
                             locus_rule_id="bits63_43_supportv1_domainfamily_r2"))
    lp = tmp_path / "A.loci.tsv"
    loci.to_csv(lp, sep="\t", index=False)
    CA.write_fasta([("c1", a)], tmp_path / "A.fa")
    b = {"del": a[:11500 - 1500] + a[11500:24000], "keep": a[24000:]}      # k1 deleted, k2 kept
    CA.write_fasta(b.items(), tmp_path / "B.fa")
    paf = tmp_path / "wga.paf"
    with open(paf, "w") as fh:
        subprocess.run([MM, "-t", "1", "-x", "asm5", "-c", "--secondary=yes", "-N", "5", str(tmp_path / "B.fa"),
                        str(tmp_path / "A.fa")], stdout=fh, stderr=subprocess.DEVNULL, check=True)
    out = tmp_path / "out"
    CA.main(["place", "--loci-a", str(lp), "--genome-a", str(tmp_path / "A.fa"), "--genome-b", str(tmp_path / "B.fa"),
             "--name-a", "A", "--name-b", "B", "--outdir", str(out), "--wga-paf", str(paf), "--wga-paf-sens", str(paf),
             "--concordance-out", str(out / "conc.tsv")])
    corr = pd.read_csv(out / "A__vs__B.locus_correspondence.tsv", sep="\t").set_index("locus_id")
    assert (corr.loc["k1", "state"], corr.loc["k1", "wga_state"]) == ("absent", "wga_spanned_deletion")
    assert corr.loc["k2", "state"] == "present" and corr.loc["k2", "wga_state"] == "wga_spanned_contiguous"
    assert corr.loc["k1", "family_locus"] == "fn3" and bool(corr.loc["k1", "domain_confirmed_set"])
    assert (corr.locus_rule_id == "bits63_43_supportv1_domainfamily_r2").all()
    assert corr.loc["k1", "state_if_wga_asm10"] == "absent" and corr.loc["k1", "state_flank_rule"] == "absent"
    conc = pd.read_csv(out / "conc.tsv", sep="\t")
    assert set(conc.evidence) <= {"concordant", "discordant", "uninformative"}
    # without WGA support the same deletion is not assessable
    paf2 = tmp_path / "empty.paf"
    paf2.write_text("")
    CA.main(["place", "--loci-a", str(lp), "--genome-a", str(tmp_path / "A.fa"), "--genome-b", str(tmp_path / "B.fa"),
             "--name-a", "A", "--name-b", "B", "--outdir", str(out), "--wga-paf", str(paf2)])
    corr = pd.read_csv(out / "A__vs__B.locus_correspondence.tsv", sep="\t").set_index("locus_id")
    assert (corr.loc["k1", "state"], corr.loc["k1", "reason"]) == ("not_assessable", "wga_not_spanning")


# ---------------------------------------------------------------------------------- driver

SCRIPT = REPO / "workflow" / "04_loci_next" / "run_cross_assembly_r2.sh"
HAVE_LOCI = all((REPO / f"results/loci_next/{d}/{d}.loci_final.tsv").exists() for d in ("tsol_wbps", "tsol_mex"))


@pytest.mark.skipif(not HAVE_LOCI, reason="fixed-rule loci of tsol_wbps / tsol_mex not present")
def test_driver_dry_run():
    env = dict(os.environ, DRY_RUN="1", PYTHONDONTWRITEBYTECODE="1")
    r = subprocess.run(["bash", str(SCRIPT), "tsol_wbps", "tsol_mex"], cwd=REPO, env=env, capture_output=True,
                       text=True, timeout=300)
    assert r.returncode == 0, r.stderr
    for step in ("[genome.tsol_wbps]", "[wga.tsol_wbps__vs__tsol_mex.asm5]", "[wga.tsol_mex__vs__tsol_wbps.asm10]",
                 "[place.tsol_wbps__vs__tsol_mex]", "[place.tsol_mex__vs__tsol_wbps]", "[matrix.tsol_mex]",
                 "[calibration]", "--loci-b results/loci_next/tsol_mex/tsol_mex.loci_final.tsv"):
        assert step in r.stdout, step


def test_driver_refuses_bad_arguments():
    env = dict(os.environ, DRY_RUN="1", PYTHONDONTWRITEBYTECODE="1")
    r = subprocess.run(["bash", str(SCRIPT), "tsol_wbps"], cwd=REPO, env=env, capture_output=True, text=True)
    assert r.returncode == 2
    r = subprocess.run(["bash", str(SCRIPT), "tsol_wbps", "tsol_nonexistent"], cwd=REPO, env=env, capture_output=True,
                       text=True)
    assert r.returncode in (2, 3) and "refusing" in r.stderr
