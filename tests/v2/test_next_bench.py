"""workflow/04_loci_next/validation: benchmark arithmetic on tiny hand-made gene models + loci with known answers
(gene recall any/strict/lenient, exon recall by length class and position, 1:1 boundary deltas, splice deltas,
split / merge, missed-gene reasons from an HSP table, precision classes, curated-locus mapping incl. tandem merge)."""
from __future__ import annotations

import gzip
import sys
from pathlib import Path

import pandas as pd
import pytest

REPO = Path(__file__).resolve().parents[2]
VAL = REPO / "workflow" / "04_loci_next" / "validation"
sys.dont_write_bytecode = True
sys.path.insert(0, str(VAL))
import bench_lib as B  # noqa: E402
import benchmark_curated as BC  # noqa: E402
import benchmark_gene_models as BG  # noqa: E402

GFF = """##gff-version 3
c1\tt\tgene\t1001\t1800\t.\t+\t.\tID=gene:A;biotype=protein_coding
c1\tt\tmRNA\t1001\t1800\t.\t+\t.\tID=transcript:A;Parent=gene:A
c1\tt\tCDS\t1001\t1060\t.\t+\t0\tParent=transcript:A
c1\tt\tCDS\t1201\t1320\t.\t+\t0\tParent=transcript:A
c1\tt\tCDS\t1501\t1800\t.\t+\t0\tParent=transcript:A
c1\tt\tgene\t5001\t5850\t.\t-\t.\tID=gene:Bg;biotype=protein_coding
c1\tt\tmRNA\t5001\t5850\t.\t-\t.\tID=transcript:Bg;Parent=gene:Bg
c1\tt\tCDS\t5001\t5300\t.\t-\t0\tParent=transcript:Bg
c1\tt\tCDS\t5501\t5600\t.\t-\t0\tParent=transcript:Bg
c1\tt\tCDS\t5801\t5850\t.\t-\t0\tParent=transcript:Bg
c1\tt\tgene\t10001\t10800\t.\t+\t.\tID=gene:C;biotype=protein_coding
c1\tt\tmRNA\t10001\t10800\t.\t+\t.\tID=transcript:C;Parent=gene:C
c1\tt\tCDS\t10001\t10300\t.\t+\t0\tParent=transcript:C
c1\tt\tCDS\t10501\t10800\t.\t+\t0\tParent=transcript:C
c1\tt\tgene\t20001\t20300\t.\t+\t.\tID=gene:D;biotype=protein_coding
c1\tt\tmRNA\t20001\t20300\t.\t+\t.\tID=transcript:D;Parent=gene:D
c1\tt\tCDS\t20001\t20300\t.\t+\t0\tParent=transcript:D
c1\tt\tgene\t20501\t20800\t.\t+\t.\tID=gene:E;biotype=protein_coding
c1\tt\tmRNA\t20501\t20800\t.\t+\t.\tID=transcript:E;Parent=gene:E
c1\tt\tCDS\t20501\t20800\t.\t+\t0\tParent=transcript:E
c1\tt\tgene\t30001\t30300\t.\t+\t.\tID=gene:F;biotype=protein_coding
c1\tt\tmRNA\t30001\t30300\t.\t+\t.\tID=transcript:F;Parent=gene:F
c1\tt\tCDS\t30001\t30300\t.\t+\t0\tParent=transcript:F
c1\tt\tgene\t40001\t40300\t.\t-\t.\tID=gene:G;biotype=protein_coding
c1\tt\tmRNA\t40001\t40300\t.\t-\t.\tID=transcript:G;Parent=gene:G
c1\tt\tCDS\t40001\t40300\t.\t-\t0\tParent=transcript:G
c1\trepeatmasker\trepeat_region\t60001\t60300\t.\t+\t.\tName=x
"""
PFAM = {"A": "PF00041", "Bg": "PF00028", "C": "PF00047", "D": "PF00008", "F": "PF00059", "G": "PF01391"}
FAMS = [("fn3", "PF00041"), ("cadherin", "PF00028"), ("igsf", "PF00047"), ("egf", "PF00008"), ("lectin_ctype", "PF00059"),
        ("collagen", "PF01391"), ("protocadherin", "PF08266")]
# locus_id, start, end, strand, segments, family, status
LOCI = [
    ("L1", 1195, 1800, "+", "1195-1325,1501-1790", "fn3", "annotated"),
    ("L2", 5001, 5600, "-", "5001-5300,5501-5600", "protocadherin", "annotated"),
    ("L3", 10001, 10300, "+", "10001-10300", "igsf", "annotated"),
    ("L4", 10501, 10800, "+", "10501-10800", "igsf", "annotated"),
    ("L5", 20001, 20800, "+", "20001-20300,20501-20800", "egf", "annotated"),
    ("L6", 40001, 40300, "+", "40001-40300", "collagen", "novel"),
    ("L7", 60001, 60300, "+", "60001-60300", "fn3", "novel"),
]


@pytest.fixture(scope="module")
def setup(tmp_path_factory):
    d = tmp_path_factory.mktemp("bench")
    (d / "g.gff3").write_text(GFF)
    pd.DataFrame([dict(gene_id=g, pfam_acc=p) for g, p in PFAM.items()]).to_csv(d / "pfam.tsv", sep="\t", index=False)
    pd.DataFrame([dict(family_id=f, b_route="yes", pfam_accessions=p) for f, p in FAMS]).to_csv(d / "fam.tsv", sep="\t", index=False)
    L = pd.DataFrame([dict(locus_id=l, contig="c1", start=s, end=e, strand=st, segments=sg, family=f, annotation_status=a,
                           low_complexity=False, mito_contig=False, self_only=False, repeat_like=False,
                           high_confidence_v0=True, high_confidence_v1=l != "L4", high_confidence_v2=True,
                           gene_ids="", region="pilot" if l in ("L1", "L2") else "rest")
                      for l, s, e, st, sg, f, a in LOCI])
    L.loc[L.locus_id == "L1", "gene_ids"] = "gene:A"
    L.loc[L.locus_id == "L2", "gene_ids"] = "gene:Bg"
    L.loc[L.locus_id == "L5", "gene_ids"] = "gene:D,gene:E"
    L.loc[L.locus_id.isin(["L3", "L4"]), "gene_ids"] = "gene:C"
    L = B.prepare_loci(L)
    genes, rep = B.read_gff(d / "g.gff3")
    truth, gene_dom, fam_pf, broute = BG.pfam_truth(d / "pfam.tsv", d / "fam.tsv", genes)
    idx = B.overlap_index(genes, L)
    return dict(d=d, L=L, genes=genes, rep=rep, truth=truth, gene_dom=gene_dom, fam_pf=fam_pf, broute=broute, idx=idx)


def test_gff_and_truth(setup):
    g = setup["genes"]
    assert set(g) == {"A", "Bg", "C", "D", "E", "F", "G"}
    assert g["A"]["cds_bp"] == 60 + 120 + 300
    assert set(setup["truth"]) == {"A", "Bg", "C", "D", "F", "G"}  # E has no Pfam
    assert setup["truth"]["Bg"] == {"cadherin"}
    ex = B.exon_rows(g["Bg"])  # minus strand: transcript order = descending genomic
    assert [(e["exon_start"], e["position"], e["len_class"]) for e in ex] == [(5801, "first", "<90"), (5501, "internal", "90-150"),
                                                                              (5001, "last", ">150")]
    assert setup["rep"]["c1"] == [(60001, 60300)]


def test_gene_recall_split_merge(setup):
    s = setup
    gl, lg, anti, foot = s["idx"]
    G = BG.gene_tables(s["genes"], s["truth"], s["L"], gl, lg, pilot={"c1"} and set())
    a = G[G.locus_set == "all"].set_index("gene_id")
    assert a.found_any.sum() == 4 and a.found_strict.sum() == 3 and a.found_lenient.sum() == 4
    assert bool(a.loc["Bg", "found_lenient"]) and not bool(a.loc["Bg", "found_strict"])  # protocadherin locus on cadherin gene
    assert a.split.sum() == 1 and bool(a.loc["C", "split"])
    assert bool(a.loc["D", "merged_locus"]) and len(lg["L5"]) == 2
    assert a.loc["A", "cds_cov"] == pytest.approx((120 + 290) / 480, abs=1e-4)
    h = G[G.locus_set == "hc_v1"].set_index("gene_id")  # L4 not hc -> C no longer split
    assert not bool(h.loc["C", "split"]) and bool(h.loc["C", "found_any"])
    R = pd.DataFrame(BG.recall_summary(G, "t"))
    r = R[(R.family == "ALL") & (R.locus_set == "all") & (R.region == "all")].iloc[0]
    assert (r.n_genes, r.found_any, r.n_split) == (6, 4, 1)
    assert anti["L6"] == {"G": 300}


def test_exon_recall_and_boundaries(setup):
    s = setup
    gl, lg, anti, foot = s["idx"]
    E, SB = BG.exon_tables(s["genes"], s["truth"], s["L"], gl, set())
    e = E[E.locus_set == "all"]
    by = e.groupby("len_class").recovered_any.agg(["sum", "count"])
    assert tuple(by.loc["<90"]) == (0, 2) and tuple(by.loc["90-150"]) == (2, 2) and tuple(by.loc[">150"]) == (5, 7)
    first = e[e.position == "first"]
    assert first.recovered_any.sum() == 1 and len(first) == 3  # A e1 and Bg e1 (short) missed, C e1 found
    P = BG.boundary_pairs(s["genes"], s["truth"], s["L"], gl, lg, set())
    p = P[P.locus_set == "all"].set_index("gene_id")
    assert set(p.index) == {"A", "Bg"}  # C split, D merged -> not 1:1
    assert (p.loc["A", "delta5_signed"], p.loc["A", "delta3_signed"]) == (194, 0)
    assert (p.loc["Bg", "delta5_signed"], p.loc["Bg", "delta3_signed"]) == (250, 0)  # minus strand: 5' end = 5850
    sa = SB[(SB.locus_set == "all") & (SB.gene_id == "A")].set_index("exon_rank")
    assert sa.loc[2].set_index("kind").delta_signed.to_dict() == {"splice_acceptor": 6, "splice_donor": 5}
    assert sa.loc[[3]].delta_signed.tolist() == [0]  # exon 3: left boundary only (right = CDS end)
    S = pd.DataFrame(BG.boundary_summary(P, SB))
    r = S[(S.locus_set == "all") & (S.region == "all") & (S.kind == "gene_5prime")].iloc[0]
    assert r.n == 2 and r.frac_abs_le_30 == 0.0


def test_missed_reasons_from_hits(setup, tmp_path):
    s = setup
    gl, lg, anti, foot = s["idx"]
    G = BG.gene_tables(s["genes"], s["truth"], s["L"], gl, lg, set())
    cols = ["query", "target", "evalue", "bits", "pident", "alnlen", "qstart", "qend"]
    rows = [("c1", "T1", 1e-5, 50, 60.0, 80, 30010, 30250),   # F: same strand, below 63 bits
            ("c1", "T2", 1e-30, 120, 60.0, 80, 40250, 40010)]  # G: minus-strand HSP (gene is '-') strong -> anchor present
    f = tmp_path / "h.tsv.gz"
    with gzip.open(f, "wt") as fh:
        fh.write("\t".join(cols) + "\n")
        for r in rows:
            fh.write("\t".join(map(str, r)) + "\n")
    miss = {g: s["truth"][g] for g in ("F", "G")}
    stat = BG.stream_hits([f], {g: s["genes"][g] for g in miss}, dict(anchor_mode="bits", min_bits=63, min_pident=30, min_alnlen=50))
    ab = {"G": {"L6"}}
    M = BG.missed_table(G, s["genes"], miss, s["L"], gl, foot, ab, stat, set(), {}).set_index("gene_id")
    assert M.loc["F", "reason_primary"].startswith("same_strand_hsps_below_anchor_score")
    assert M.loc["G", "reason_primary"].startswith("anchor_hsp_present_but_no_cds_locus")
    assert "locus_on_opposite_strand(L6)" in M.loc["G", "reasons"]


def test_precision_classes(setup):
    s = setup
    gl, lg, anti, foot = s["idx"]
    PR, FP, Lc = BG.precision_tables(s["L"], s["genes"], s["gene_dom"], s["fam_pf"], anti, set(), pf_fams=s["broute"])
    r = PR[(PR.locus_set == "all") & (PR.region == "all")].iloc[0]
    assert (r.n_loci, r.annotated, r.antisense_only, r.novel) == (7, 5, 1, 1)
    f = FP[(FP.locus_set == "all") & (FP.region == "all") & (FP.family == "ALL_pfam_defined")].iloc[0]
    # L1 fn3 on A (fn3: yes), L2 protocadherin on Bg (PF00028 only: strict no, lenient yes), L3/L4 igsf on C (yes), L5 egf on D,E (yes)
    assert (f.n_annotated_loci, f.gene_has_family_pfam_strict, f.gene_has_family_pfam_lenient) == (5, 4, 5)


def test_curated_mapping(tmp_path):
    T = pd.DataFrame([
        dict(locus="K1", contig="c2", start=70001, end=70300, strand="+", exons="70001-70300"),
        dict(locus="K2", contig="c2", start=70501, end=70800, strand="+", exons="70501-70800"),
        dict(locus="K3", contig="c2", start=80001, end=80600, strand="+", exons="80001-80100,80301-80600"),
        dict(locus="K4", contig="c2", start=90001, end=90300, strand="-", exons="90001-90300"),
    ])
    for c, v in dict(source="miniprot", completeness="complete", model_tier="x", model_basis="", subfamily="", existing_model="",
                     existing_model_class="", contig_edge=False, pseudogene_flag=False).items():
        T[c] = v
    L = B.prepare_loci(pd.DataFrame([
        dict(locus_id="M1", contig="c2", start=70001, end=70800, strand="+", segments="70001-70300,70501-70800", family="taeniid_onco_antigen"),
        dict(locus_id="M2", contig="c2", start=80301, end=80600, strand="+", segments="80301-80600", family="fn3"),
        dict(locus_id="M3", contig="c2", start=90001, end=90300, strand="+", segments="90001-90300", family="fn3"),
    ]).assign(best_target="t", annotation_status="novel"))
    D, E = BC.curated_rows(T, L, set())
    d = D[D.locus_set == "all"].set_index("curated_locus")
    assert d.loc["K1", "mapping"] == "merged" and d.loc["K2", "mapping"] == "merged"
    assert d.loc["K3", "mapping"] == "1:1" and (d.loc["K3", "delta5_signed"], d.loc["K3", "delta3_signed"]) == (300, 0)
    assert d.loc["K4", "mapping"] == "none" and not d.loc["K4", "found"]  # opposite strand
    e = E[(E.locus_set == "all") & (E.curated_locus == "K3")].set_index("exon_rank")
    assert (bool(e.loc[1, "recovered"]), e.loc[1, "len_class"], bool(e.loc[2, "recovered"])) == (False, "90-150", True)
    S = BC.summarise(D, E)
    r = S[(S.group == "all") & (S.locus_set == "all") & (S.region == "all")].iloc[0]
    assert (r.n_curated, r.found, r.map_1to1, r.map_merged) == (4, 3, 1, 2)
