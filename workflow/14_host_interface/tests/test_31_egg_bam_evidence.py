"""Intron-support counting on a tiny synthetic record set (workflow/14_host_interface/31_egg_bam_evidence.py).
Run: python -m pytest -q workflow/14_host_interface/tests/test_31_egg_bam_evidence.py"""
import importlib.util
from pathlib import Path

HERE = Path(__file__).resolve().parents[1]
spec = importlib.util.spec_from_file_location("egg31", HERE / "31_egg_bam_evidence.py")
m = importlib.util.module_from_spec(spec)
spec.loader.exec_module(m)

# gene: exons 100-199, 300-399, 500-599 -> annotated introns (200,299), (400,499)
GENE = dict(gene_id="g", start=100, end=599, exons=[(100, 199), (300, 399), (500, 599)],
            intron_set={(200, 299), (400, 499)})


def inc(pos, cigar):
    b, j = m.read_blocks(pos, cigar)
    return m.gene_increments(GENE, b, j)


def test_read_blocks():
    assert m.read_blocks(100, "10M5N10M") == ([(100, 109), (115, 124)], [(110, 114)])
    # soft clip and insertion do not consume reference; deletion extends the block
    assert m.read_blocks(100, "5S10M2D3M1I4M200N6M3S") == ([(100, 118), (319, 324)], [(119, 318)])


def test_annotated_junction():
    r = inc(150, "50M100N50M")            # 150-199 | intron 200-299 | 300-349
    assert r["span"] == r["exon"] == r["annot"] == 1 and r["unannot"] == 0
    assert r["introns"] == {(200, 299)}


def test_two_annotated_junctions_one_read():
    r = inc(190, "10M100N100M100N10M")    # spans both introns
    assert r["annot"] == 1 and r["introns"] == {(200, 299), (400, 499)}


def test_unannotated_junction_inside_span():
    r = inc(150, "30M150N50M")            # 150-179 | 180-329 (not annotated) | 330-379
    assert r["annot"] == 0 and r["unannot"] == 1 and r["exon"] == 1


def test_intronic_unspliced_read():
    r = inc(220, "50M")                   # inside intron 1: span yes, exon no, no junction
    assert (r["span"], r["exon"], r["annot"], r["unannot"]) == (1, 0, 0, 0)


def test_read_outside_gene():
    r = inc(700, "20M50N20M")
    assert r["span"] == 0 and r["introns"] == set()


def test_junction_leaving_gene_is_not_counted_as_internal():
    r = inc(580, "20M500N20M")            # junction 600-1099 extends beyond the gene end
    assert r["span"] == 1 and r["annot"] == 0 and r["unannot"] == 0
