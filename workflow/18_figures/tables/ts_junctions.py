"""ts_junctions - Junctions at the TSOL18 locus.

Numbers behind Fig 3B. Part A: the junction census (tsol18_junction_census = results/read_based/
r2_tsol18_junction_census.tsv): every junction, calibration and control breakend x library x evidence type, with
both breakends, orientation, inserted nucleotides, reads (non-duplicate templates) and copies per haploid genome with
the 95 % negative-binomial interval; junction k-mer copies of the three k-mer-usable Illumina libraries are added from
tsol18_junction_kmers. Part B: every clip cluster and discordant-pair cluster on contig_01408
(tsol18_clip_clusters), including those judged noise, with reads per library, landing, verdict and reason.
Copies are not given for the two libraries not usable for depth (Peruvian genotype 2, 454; Zambian genomic run).
The order of the units at the locus is unresolved.
"""
from __future__ import annotations

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import _tablesA as A  # noqa: E402
from _tablesA import NA, NS, figio, sem  # noqa: E402
import tablelib  # noqa: E402

KEY = "ts_junctions"
TID = tablelib.product_id(KEY)   # file / product id from figures/FIGURE_SET_FINAL.tsv

TITLE = "Junctions at the TSOL18 locus"
CLASS = {"HT": "head-to-tail", "EF": "unit-to-flank", "INV_4610": "inverted flank-unit",
         "INV_5061": "inverted flank-unit", "SPACER": "to unassembled spacer sequence",
         "CONTIG_END": "to another contig", "REF": "reference sequence read through (calibration)",
         "CONTROL": "single-copy control breakend (calibration)", "UNCLASSIFIED": "other reads at the breakend",
         "CENTER_PAIRS": "read pairs across two inverted partial unit ends", "LINKAGE": "reads linking two junctions"}
CLASS_ORDER = ["HT", "EF", "INV_4610", "INV_5061", "CONTIG_END", "SPACER", "CENTER_PAIRS", "LINKAGE", "REF", "CONTROL",
               "UNCLASSIFIED"]
EVIDENCE = {"split_reads": "split reads", "read_pairs": "read pairs", "split_read_chain": "single reads spanning both"}


def _bp(contig, pos, side) -> str:
    if A.missing(pos):
        return "unassembled" if str(contig) == "unassembled" else NA
    if A.missing(side):
        return f"{A.contig(contig)}:{A.num(pos)}"
    side_w = {"L": "left end", "R": "right end"}.get(str(side), f"{side} pair")
    return f"{A.contig(contig)}:{A.num(pos)} ({side_w})"


def main():
    figio.require_report("reads_locus")   # reads results/read_based/ (CONTRIBUTING 6.6)
    cen = figio.load("tsol18_junction_census")
    km = figio.load("tsol18_junction_kmers")
    cl = figio.load("tsol18_clip_clusters")
    kmj = km[(km.feature_type == "junction") & (km.kmer_usable.astype(str) == "yes")]
    kmer = {(r.feature, r.library): r for r in kmj.itertuples()}
    unknown = sorted(set(cen.junction_class) - set(CLASS))
    if unknown:
        raise ValueError(f"junction classes without display words: {unknown}")
    rows = []
    for r in cen.itertuples():
        lib = sem.LIBRARY[r.library]
        usable = lib.usable_for_depth
        if A.missing(r.copies):
            cop = NA
        elif not usable:
            cop = NA
        else:
            cop = A.ci(r.copies, r.copies_lo95, r.copies_hi95, 2) if not A.missing(r.copies_lo95) else A.num(r.copies, 2)
        k = kmer.get((r.junction_id, r.library))
        kc = A.ci(k.copies, k.copies_lo95, k.copies_hi95, 2) if (k is not None and r.evidence_type == "split_reads"
                                                                     and not A.missing(k.copies)) else NA
        note = []
        if lib.note.startswith("GC-linked"):
            note.append("GA IIx library: GC-linked excess at the TSOL18 locus")
        if not usable:
            note.append("library not usable for depth: counts only")
        if not A.missing(r.pair_geometry):
            note.append(A.translate(str(r.pair_geometry)))
        rows.append(dict(_k=(0, CLASS_ORDER.index(r.junction_class), r.junction_id, lib.order, r.evidence_type),
                         part="A. Junction census", junction=r.junction_id.replace("pathogen_TSM_", ""),
                         cls=CLASS[r.junction_class], bp1=_bp(r.bp1_contig, r.bp1_pos, r.bp1_side),
                         bp2=_bp(r.bp2_contig, r.bp2_pos, r.bp2_side) if not A.missing(r.bp2_contig) else NA,
                         orient=r.orientation if not A.missing(r.orientation) else NA,
                         insert=A.integer(r.insert_nt, NA), library=lib.label,
                         evidence=EVIDENCE.get(r.evidence_type, r.evidence_type), reads=int(r.n), copies=cop,
                         kmer=kc, verdict="; ".join(note) if note else NA))
    for r in cl.itertuples():
        per = [f"{a} {int(getattr(r, 'n_' + a))}" for a in A.GENOMIC if int(getattr(r, "n_" + a)) > 0]
        land = (_bp(r.landing_contig, r.landing_pos, r.landing_side) if not A.missing(r.landing_contig) and
                not A.missing(r.landing_pos) else (A.contig(r.landing_contig) if not A.missing(r.landing_contig) else NA))
        rows.append(dict(_k=(1, r.pos_mode, r.cluster_id, 0, ""), part="B. Clip and pair clusters",
                         junction=r.cluster_id.replace("tsol18_", ""),
                         cls="clipped reads" if r.evidence_type == "clip_cluster" else "discordant read pairs",
                         bp1=_bp(r.contig, r.pos_mode, r.side), bp2=land,
                         orient=r.orientation if not A.missing(r.orientation) else NA,
                         insert=A.integer(r.landing_insert, NA), library="; ".join(per) if per else A.ND,
                         evidence="clipped reads" if r.evidence_type == "clip_cluster" else "read pairs",
                         reads=sum(int(getattr(r, "n_" + a)) for a in A.GENOMIC), copies=NA, kmer=NA,
                         verdict=f"{r.verdict}: {A.translate(r.reason)}"))
    rows.sort(key=lambda d: d["_k"])
    df = A.frame(rows, ["part", "junction", "cls", "bp1", "bp2", "orient", "insert", "library", "evidence", "reads",
                        "copies", "kmer", "verdict"])
    labels = {"part": "Part", "junction": "Junction or cluster", "cls": "Class", "bp1": "Breakend 1",
              "bp2": "Breakend 2 or landing", "orient": "Orientation", "insert": "Inserted nucleotides (n)",
              "library": "Library (Part B: reads per run)", "evidence": "Evidence", "reads": "Reads (n)",
              "copies": "Copies per haploid genome (95 % interval)",
              "kmer": "Junction k-mer copies (95 % interval)", "verdict": "Verdict, reason or note"}
    foot = (
        "Copies per haploid genome: junction reads divided by the reads expected at a single-copy breakend of the "
        "same library (95 % interval from a negative-binomial model of single-copy breakends); not given for the "
        "Peruvian genotype 2 454 library and the Zambian genomic run, which are not usable for depth. Junction "
        "k-mer copies: median count of k-mers spanning the junction over the single-copy k-mer baseline, "
        "95 % interval from the 2.5th and 97.5th percentiles of single-copy k-mer medians; three Illumina libraries only.",
        "Junctions: head-to-tail (unit end joined to unit start), unit-to-flank, two inverted flank-unit junctions, "
        "the flank end continuing into two other contigs and two ends into unassembled spacer sequence. Reference "
        "and control breakends calibrate the single-copy expectation. The order of the units at the locus is "
        "unresolved.",
        "Part B lists every cluster of clipped reads or discordant pairs on contig_01408, including clusters judged "
        "noise, with the reason. NB, negative binomial; GA IIx, Illumina Genome Analyzer IIx.",
    )
    A.write(TID, df, title=TITLE, footnotes=foot, column_labels=labels)


if __name__ == "__main__":
    figio.main_guard(main, TID)
