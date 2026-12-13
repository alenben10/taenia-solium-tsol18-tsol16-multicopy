"""Egg splice evidence on the SELECTED gene models (31_egg_splice_selected_models.py; final integration, review S-006).

End-to-end on a hand-built fixture: every input table of step 31 is written to a temporary directory and the
module's path constants are pointed at it; nothing under the repository is read except the rule file, the source of
17_egg_evidence_classes.py (rna_levels / combine) and the frozen membership; nothing in the repository is written.
The expected values were worked out by hand from workflow/06_expression/docs/r2_egg_splice_rule.md:
  R3 coding introns; R4.1 3' / 5' windows of 2 kb, truncated at the next SAME-strand gene (an opposite-strand gene
  does not truncate); R4.2 canonical dinucleotides on the gene strand; R4.3 >= 2 unique fragments in >= 1 library
  (10 M egg subsets excluded); R4.4 one intron per overlapping set; R5 other junctions listed, not classed;
  R6 class on distinct fragments over coding + UTR introns (S = 1, K = 5), coding-only class beside it, single-exon
  models not scored, round-2 models (CDS split by cds_length, no 5' window without a start Met).
"""
import gzip
import importlib.util
from pathlib import Path

import pandas as pd
import pytest

SCRIPT = Path(__file__).resolve().parents[1] / "31_egg_splice_selected_models.py"
T, U = "pathogen_TSM_contig_T", "pathogen_TSM_contig_U"


def tsv(p, rows, cols=None):
    p.parent.mkdir(parents=True, exist_ok=True)
    pd.DataFrame(rows, columns=cols).to_csv(p, sep="\t", index=False, compression="gzip" if str(p).endswith(".gz") else None)


@pytest.fixture(scope="module")
def run(tmp_path_factory):
    d = tmp_path_factory.mktemp("s31")
    res, gm, cal, se = d / "res", d / "gm", d / "cal", d / "res/splice_evidence"
    # ---- units and models
    tsv(gm / "r2_model_evidence_classes.tsv", [
        dict(unit_id="TsM_T1", row_type="gene", gene_id="TsM_T1", locus_ids="tsol_wbps:L901", family_class="OAF_member", r2_model="WBPS:TsM_T1", fragment_flag="none", gene_group_id="g1"),
        dict(unit_id="TsM_T4", row_type="gene", gene_id="TsM_T4", locus_ids="", family_class="OAF_member", r2_model="WBPS:TsM_T4", fragment_flag="none", gene_group_id="g4"),
        dict(unit_id="tsol_wbps:L903", row_type="locus_without_gene_model", gene_id="", locus_ids="tsol_wbps:L903", family_class="OAF_member",
             r2_model="curated:tsol_wbps:L903", fragment_flag="none", gene_group_id="g3"),
        dict(unit_id="TsM_T5", row_type="gene", gene_id="TsM_T5", locus_ids="", family_class="OAF_member",
             r2_model="r2:TsM_T5:3prime_fragment", fragment_flag="proven_by_transcript", gene_group_id="g5"),
        # shares TsM_T5's exons (as a joined model shares the fragment it contains): must not truncate TsM_T5's window (D1)
        dict(unit_id="tsol_wbps:L906", row_type="locus_without_gene_model", gene_id="NA", locus_ids="tsol_wbps:L906", family_class="OAF_member",
             r2_model="revised:tsol_wbps:L906", fragment_flag="none", gene_group_id="g5")])
    ma = [dict(model_id="WBPS:TsM_T1", model_source="WBPS", contig=T, strand="+", cds_exons="1000-1100,1301-1400,1601-1700",
               has_start_met="True", has_stop="True", stop_after_cds="False"),
          dict(model_id="WBPS:TsM_T4", model_source="WBPS", contig=U, strand="+", cds_exons="500-800", has_start_met="True", has_stop="True", stop_after_cds="False"),
          dict(model_id="curated:tsol_wbps:L903", model_source="curated", contig=U, strand="-", cds_exons="3000-3100,3301-3400",
               has_start_met="True", has_stop="True", stop_after_cds="False"),
          dict(model_id="revised:tsol_wbps:L906", model_source="revised", contig=U, strand="-", cds_exons="4910-5004,5223-5537",
               has_start_met="False", has_stop="True", stop_after_cds="False")]
    tsv(gm / "intermediate/models_all.tsv", ma)
    tsv(gm / "intermediate/r2_model_catalogue.tsv", [dict(model_id="r2:TsM_T5:3prime_fragment",
        exons=f"{U}:5223-5537(-);{U}:4695-5004(-)", cds_length=408, starts_with_met="False", stop_codon_found="True")])
    # ---- WBPS19 genes (spans, old classes, coverage flags)
    def g(gid, ctg, s, e, st, sp1, sp2, cls, ncls, nex):
        return dict(gene_id=gid, contig=ctg, start=s, end=e, strand=st, n_exons=nex, assessable="assessable",
                    spliced_frag_unique_rep1=sp1, spliced_frag_unique_rep2=sp2, egg_rna_evidence=cls, egg_evidence_class=ncls,
                    above_background_rep1=False, above_background_rep2=False, coverage_not_local_rep1=False, coverage_not_local_rep2=False)
    tsv(res / "egg_evidence_genes.tsv", [
        g("TsM_T1", T, 1000, 1700, "+", 3, 1, "spliced_replicated", "b1_spliced_both_exon_not_above_background", 3),
        g("TsM_T2", T, 3000, 3500, "+", 0, 0, "no_spliced_read_multiexon", "e_not_above_background", 2),     # same strand: truncates
        g("TsM_T3", T, 1740, 1800, "-", 0, 0, "no_spliced_read_multiexon", "e_not_above_background", 2),     # opposite strand: does not
        g("TsM_T4", U, 500, 800, "+", 0, 0, "not_assessable_single_exon", "e_not_above_background", 1),
        g("TsM_T5", U, 4695, 5537, "-", 0, 0, "no_spliced_read_multiexon", "e_not_above_background", 2)])
    tsv(res / "egg_evidence_family_loci.tsv", [dict(locus="tsol_wbps:L901", model_type="wbps", model="TsM_T1", egg_rna_evidence="spliced_replicated"),
                                               dict(locus="tsol_wbps:L903", model_type="curated", model="tsol_curated.gff3", egg_rna_evidence="spliced_one_library")])
    tsv(res / "gene_stage_summary.tsv", [dict(gene_id=x, mean_TPM__egg=1.5) for x in ("TsM_T1", "TsM_T2", "TsM_T3", "TsM_T4", "TsM_T5")])
    tsv(res / "egg_family_evidence_by_class.tsv", [dict(unit="WBPS_gene", membership="current", gene_set="fixture", n_in_set=2, scale="egg_rna_evidence",
                                                        level="spliced_replicated", n=1, ids="TsM_T1"),
                                                   dict(unit="WBPS_gene", membership="current", gene_set="fixture", n_in_set=2, scale="egg_rna_evidence",
                                                        level="not_assessable_single_exon", n=1, ids="TsM_T4")])
    tsv(res / "egg_spliced_threshold.tsv", [dict(library="egg_rep1", S_chosen=1), dict(library="egg_rep2", S_chosen=1)])
    tsv(res / "egg_spliced_support_ladder.tsv", [dict(k=k, chosen_K=(k == 5)) for k in (1, 2, 3, 5, 10)])
    # ---- splice-evidence junction table (per library, unique fragments)
    tsv(se / "libraries.tsv", [dict(library="E1_full", stage_group="egg", depth="full_depth_existing_bam"),
                               dict(library="E2_full", stage_group="egg", depth="full_depth_existing_bam"),
                               dict(library="E1", stage_group="egg", depth="first_10M_pairs"),
                               dict(library="C1", stage_group="cyst_noncultured", depth="first_10M_pairs")])
    def j(lib, ctg, s, e, st, din, n):
        return dict(library=lib, contig=ctg, intron_start=s, intron_end=e, strand=st, xs_plus=n if st == "+" else 0,
                    xs_minus=n if st == "-" else 0, dinuc_fwd=din, fragments_unique=n)
    tsv(se / "junctions_genomewide.tsv.gz", [
        j("E1_full", T, 1101, 1300, "+", "GT-AG", 2), j("C1", T, 1101, 1300, "+", "GT-AG", 7),
        j("E1_full", T, 1401, 1600, "+", "GT-AG", 2),
        j("E2_full", T, 1751, 1850, "+", "GT-AG", 5), j("C1", T, 1751, 1850, "+", "GT-AG", 3),     # UTR intron (pooled 8)
        j("E1_full", T, 1760, 1900, "+", "GT-AG", 1), j("C1", T, 1760, 1900, "+", "GT-AG", 2),     # overlaps it (pooled 3)
        j("E1_full", T, 2100, 2200, "+", "GA-AG", 3),                                              # non-canonical
        j("E1_full", T, 2300, 2400, "+", "GT-AG", 1), j("E1", T, 2300, 2400, "+", "GT-AG", 9),    # 1 + a 10 M egg subset (excluded)
        j("E1_full", T, 2500, 2600, "-", "GT-AG", 3),                                              # strand call opposite to the gene
        j("C1", T, 3100, 3200, "+", "GT-AG", 9),                                                   # beyond the truncated window
        j("E2_full", T, 1150, 1250, "+", "GT-AG", 1),                                              # inside the coding span
        j("E1_full", U, 900, 1000, "+", "GT-AG", 5), j("E2_full", U, 900, 1000, "+", "GT-AG", 5),  # UTR of the single-exon model
        j("E1_full", U, 3101, 3300, "-", "CT-AC", 1),
        j("E2_full", U, 2500, 2600, "-", "CT-AC", 4),                                              # 3' UTR of the minus-strand locus
        j("E1_full", U, 4810, 4901, "-", "CT-AC", 2), j("E2_full", U, 4810, 4901, "-", "CT-AC", 1),
        j("E1_full", U, 5600, 5700, "-", "CT-AC", 3)])                                             # 5' of a fragment without Met
    # ---- egg fragment-level junction tables (step 10 convention)
    def f(ctg, s, e, frag, uq=1):
        return dict(contig=ctg, intron_start=s, intron_end=e, frag=frag, unique=uq, xs="+", min_anchor=20)
    r1 = [f(T, 1101, 1300, 1), f(T, 1101, 1300, 2), f(T, 1101, 1300, 50, 0),   # frag 50 not unique: ignored
          f(T, 1401, 1600, 2), f(T, 1401, 1600, 3),                          # frag 2 spans both coding introns
          f(T, 1751, 1850, 3),                                               # frag 3: coding + UTR
          f(T, 1760, 1900, 30), f(T, 2100, 2200, 32), f(T, 2300, 2400, 31), f(T, 2500, 2600, 33),
          f(U, 900, 1000, 60), f(U, 900, 1000, 61), f(U, 900, 1000, 62), f(U, 900, 1000, 63), f(U, 900, 1000, 64),
          f(U, 3101, 3300, 70), f(U, 4810, 4901, 80), f(U, 4810, 4901, 81), f(U, 5600, 5700, 82)]
    r2 = [f(T, 1101, 1300, 10)] + [f(T, 1751, 1850, x) for x in range(20, 25)] + [f(T, 1150, 1250, 40)] + \
         [f(U, 900, 1000, x) for x in range(90, 95)] + [f(U, 2500, 2600, x) for x in range(100, 104)] + [f(U, 4810, 4901, 110)]
    tsv(cal / "egg_rep1.junction_fragments.tsv.gz", r1)
    tsv(cal / "egg_rep2.junction_fragments.tsv.gz", r2)
    tsv(cal / "reference/contigs.tsv", [dict(contig=T, length=20000, contig_class="nuclear"), dict(contig=U, length=20000, contig_class="nuclear")])
    # ---- run
    spec = importlib.util.spec_from_file_location("s31_fixture", SCRIPT)
    m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    m.RES, m.GM, m.CAL, m.SE = res, gm, cal, se
    m.main()
    out = dict(classes=pd.read_csv(res / "r2_egg_splice_selected_models_classes.tsv", sep="\t", dtype=str, keep_default_na=False).set_index("unit_id"),
               introns=pd.read_csv(res / "r2_egg_splice_selected_models_introns.tsv", sep="\t", dtype=str, keep_default_na=False),
               lib=pd.read_csv(res / "r2_egg_splice_selected_models.tsv", sep="\t", dtype=str, keep_default_na=False),
               stage=pd.read_csv(res / "gene_stage_summary.tsv", sep="\t", dtype=str, keep_default_na=False),
               byclass=pd.read_csv(res / "egg_family_evidence_by_class.tsv", sep="\t", dtype=str, keep_default_na=False),
               res=res, m=m)
    return out


def cat(run, unit, s, e):
    x = run["introns"]
    x = x[(x.unit_id == unit) & (x.intron_start == str(s)) & (x.intron_end == str(e))]
    return (x.category.iloc[0], x.reason.iloc[0]) if len(x) else None


def test_coding_introns_and_distinct_fragments(run):
    c = run["classes"].loc["TsM_T1"]
    assert cat(run, "TsM_T1", 1101, 1300)[0] == "coding" and cat(run, "TsM_T1", 1401, 1600)[0] == "coding"
    assert (c.egg_spliced_coding_unique_rep1, c.egg_spliced_coding_unique_rep2) == ("3", "1")     # frags 1,2,3 / 10
    assert (c.coding_introns_per_intron_sum_rep1, c.coding_introns_per_intron_sum_rep2) == ("4", "1")   # frag 2 twice
    assert (c.egg_spliced_utr_unique_rep1, c.egg_spliced_utr_unique_rep2) == ("1", "5")
    assert (c.egg_spliced_coding_plus_utr_unique_rep1, c.egg_spliced_coding_plus_utr_unique_rep2) == ("3", "6")   # frag 3 once


def test_utr_rules(run):
    assert cat(run, "TsM_T1", 1751, 1850) == ("utr_3p", "UTR intron (R4)")                       # opposite-strand gene ignored
    assert cat(run, "TsM_T1", 1760, 1900) == ("other", "alternative_utr_junction")              # R4.4: lower pooled support
    assert cat(run, "TsM_T1", 2100, 2200) == ("other", "utr_window_not_gene_strand_or_noncanonical")
    assert cat(run, "TsM_T1", 2300, 2400) == ("other", "utr_window_below_support")              # 10 M egg subset not counted
    assert cat(run, "TsM_T1", 2500, 2600) == ("other", "utr_window_not_gene_strand_or_noncanonical")   # strand call "-"
    assert cat(run, "TsM_T1", 3100, 3200) is None                                               # window truncated at TsM_T2 (3000)
    assert cat(run, "TsM_T1", 1150, 1250) == ("other", "inside_coding_span_not_model_intron")
    assert run["classes"].loc["TsM_T1"].utr_windows == f"3p:{T}:1701-2999;5p:{T}:1-999"
    x = run["introns"]
    assert x[(x.unit_id == "TsM_T1") & (x.category == "utr_3p")].distance_from_cds_end_bp.iloc[0] == "50"


def test_classes_same_thresholds(run):
    c = run["classes"]
    assert c.loc["TsM_T1", "egg_rna_evidence_selected_model"] == "spliced_replicated"           # min 3 < K = 5
    assert c.loc["TsM_T1", "class_coding_introns_only"] == "spliced_replicated"
    assert c.loc["TsM_T1", "egg_rna_evidence_wbps19_introns"] == "spliced_replicated"
    assert c.loc["TsM_T1", "class_changed"] == "False"
    # single-exon model: UTR fragments reported, never classed
    assert c.loc["TsM_T4", "egg_rna_evidence_selected_model"] == "not_assessable_single_exon"
    assert c.loc["TsM_T4", "class_coding_introns_only"] == "not_assessable_single_exon"
    assert (c.loc["TsM_T4", "egg_spliced_utr_unique_rep1"], c.loc["TsM_T4", "egg_spliced_utr_unique_rep2"]) == ("5", "5")


def test_minus_strand_locus_and_gene_less_row(run):
    c = run["classes"].loc["tsol_wbps:L903"]
    assert cat(run, "tsol_wbps:L903", 3101, 3300)[0] == "coding"
    assert cat(run, "tsol_wbps:L903", 2500, 2600)[0] == "utr_3p"
    assert (c.egg_spliced_coding_plus_utr_unique_rep1, c.egg_spliced_coding_plus_utr_unique_rep2) == ("1", "4")
    assert c.egg_rna_evidence_selected_model == "spliced_replicated"
    assert c.class_coding_introns_only == "spliced_one_library"
    assert c.egg_rna_evidence_wbps19_introns == "not_measured_no_WBPS_gene"
    assert c.class_changed == "not_comparable_no_WBPS_gene"


def test_round2_fragment_model(run):
    c = run["classes"].loc["TsM_T5"]
    assert cat(run, "TsM_T5", 5005, 5222)[0] == "coding"            # CDS 5537..4912 (408 nt) spans the gap
    assert cat(run, "TsM_T5", 4810, 4901)[0] == "utr_3p"            # downstream of the stop at 4912
    assert cat(run, "TsM_T5", 5600, 5700) is None                   # no 5' window without a start Met
    x = run["introns"]
    assert x[(x.unit_id == "TsM_T5") & (x.category == "utr_3p")].distance_from_cds_end_bp.iloc[0] == "10"
    assert c.egg_rna_evidence_selected_model == "spliced_replicated"
    assert c.class_coding_introns_only == "no_spliced_read_multiexon"
    assert c.selected_differs_from_wbps19 == "True" and c.fragment_flag == "proven_by_transcript"
    assert "no_spliced_read_multiexon -> spliced_replicated" in c.change_reason


def test_units_sharing_a_model_do_not_block_each_other(run):
    c = run["classes"]
    assert cat(run, "tsol_wbps:L906", 4810, 4901)[0] == "utr_3p"
    assert c.loc["TsM_T5", "shared_evidence_units"] == "tsol_wbps:L906" and c.loc["tsol_wbps:L906", "shared_evidence_units"] == "TsM_T5"
    assert c.loc["TsM_T5", "evidence_group"] == c.loc["tsol_wbps:L906", "evidence_group"]
    # source gene_id "NA" of a locus row = no WBPS19 gene
    assert c.loc["tsol_wbps:L906", "gene_id"] == "" and c.loc["tsol_wbps:L906", "selected_differs_from_wbps19"] == "not_applicable_no_WBPS_gene"
    assert c.loc["tsol_wbps:L906", "change_reason"].startswith("gene-less locus: first class on its selected model; UTR introns counted")
    sm = pd.read_csv(run["res"] / "r2_egg_splice_selected_models_summary.tsv", sep="\t", keep_default_na=False)
    x = sm[(sm.unit_set == "all_95_units") & (sm.scale == "new_selected_model_coding_plus_utr") & (sm.level == "spliced_replicated")].iloc[0]
    assert (int(float(x.n_units_at_level)), int(float(x.n_distinct_genes_at_level))) == (4, 3)   # T1, L903, T5 + L906 (one gene)


def test_propagation_appends_only(run):
    st = run["stage"]
    assert list(st.columns[:2]) == ["gene_id", "mean_TPM__egg"] and set(st.mean_TPM__egg) == {"1.5"}
    s = st.set_index("gene_id")
    assert s.loc["TsM_T1", "egg_rna_evidence_selected_model"] == "spliced_replicated"
    assert s.loc["TsM_T2", "egg_rna_evidence_selected_model"] == "not_family_unit"
    b = run["byclass"]
    assert len(b[b.scale == "egg_rna_evidence"]) == 2                 # pre-existing rows kept
    assert set(b.scale) >= {"egg_rna_evidence_selected_model", "egg_rna_evidence_selected_model_coding_introns_only"}


def test_rerun_is_byte_identical(run):
    files = sorted(p for p in run["res"].iterdir() if p.is_file())
    before = {p.name: p.read_bytes() for p in files}
    run["m"].main()
    assert {p.name: p.read_bytes() for p in files} == before
