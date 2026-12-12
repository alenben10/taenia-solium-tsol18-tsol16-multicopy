#!/usr/bin/env python3
"""Fix-back B, item 3 (helper of 29b_check_thread_determinism.sh): compare the -p 1 and -p 2 HISAT2 runs of one
library subset.

Alignment records: every BAM record is reduced to (QNAME, FLAG, RNAME, POS, MAPQ, CIGAR, RNEXT, PNEXT, TLEN, NH, XS);
the two multisets are compared (records only in one run; read pairs with any differing record).  Typical cause of a
difference: a short overhang aligned across an intron (e.g. 5M34N145M) in one run and soft-clipped in the other.
Junctions: the two 22_junctions.py tables (shared convention: primary alignments, >= 8 aligned bases on each side,
one count per fragment) are outer-joined on (contig, intron_start, intron_end); reported are the junctions whose
fragment or unique-fragment count differs, the total absolute difference, and the junctions with >= 2 fragments
(or >= 2 unique fragments) in one run and < 2 in the other.
Output: results/expression/splice_evidence/check_thread_determinism.tsv (metric, value, description) and
        check_thread_determinism_junctions.tsv (every junction with a difference).
Usage: python3 -I 29b_compare_thread_runs.py REPO_ROOT RUN NPAIRS
"""
import collections, sys
from pathlib import Path
import pandas as pd
import pysam

ROOT, RUN, NPAIRS = Path(sys.argv[1]).resolve(), sys.argv[2], int(sys.argv[3])
D = ROOT / "data/rnaseq/hisat2/thread_check"; SE = ROOT / "results/expression/splice_evidence"


def records(bam, full=False):
    c = collections.Counter()
    with pysam.AlignmentFile(str(bam), "rb") as f:
        for r in f.fetch(until_eof=True):
            if full:   # the complete SAM line incl. every optional tag (AS, XS, ZS, XN, XM, XO, XG, NM, YS, YT, MD, NH, ...)
                c[r.to_string()] += 1; continue
            c[(r.query_name, r.flag, r.reference_name, r.reference_start, r.mapping_quality, r.cigarstring,
               r.next_reference_name, r.next_reference_start, r.template_length,
               r.get_tag("NH") if r.has_tag("NH") else None, r.get_tag("XS") if r.has_tag("XS") else None)] += 1
    return c


def main():
    c1, c2 = records(D / f"{RUN}.p1.bam"), records(D / f"{RUN}.p2.bam")
    only1, only2 = c1 - c2, c2 - c1
    f1, f2 = records(D / f"{RUN}.p1.bam", True), records(D / f"{RUN}.p2.bam", True)
    fo1, fo2 = f1 - f2, f2 - f1
    pairs_diff = {k[0] for k in only1} | {k[0] for k in only2}
    n1, n2 = sum(c1.values()), sum(c2.values())
    k = ["contig", "intron_start", "intron_end"]
    j1 = pd.read_csv(D / f"{RUN}.p1.junctions.tsv.gz", sep="\t")[k + ["fragments", "fragments_unique"]]
    j2 = pd.read_csv(D / f"{RUN}.p2.junctions.tsv.gz", sep="\t")[k + ["fragments", "fragments_unique"]]
    J = j1.merge(j2, on=k, how="outer", suffixes=("_p1", "_p2")).fillna(0)
    for c in J.columns[3:]:
        J[c] = J[c].astype(int)
    J["diff_fragments"] = J.fragments_p2 - J.fragments_p1
    J["diff_unique"] = J.fragments_unique_p2 - J.fragments_unique_p1
    Jd = J[(J.diff_fragments != 0) | (J.diff_unique != 0)].sort_values(k)
    ge2 = lambda a, b: int(((J[a] >= 2) != (J[b] >= 2)).sum())
    rows = [
        ("library", RUN, "library re-aligned"),
        ("read_pairs_input", NPAIRS, "first N read pairs (hisat2 -u N), pass-1 options otherwise identical"),
        ("bam_records_p1", n1, "alignment records, hisat2 -p 1"),
        ("bam_records_p2", n2, "alignment records, hisat2 -p 2"),
        ("records_only_in_p1", sum(only1.values()), "records not identical in the other run"),
        ("records_only_in_p2", sum(only2.values()), "records not identical in the other run"),
        ("records_differing_pct", round(100 * (sum(only1.values()) + sum(only2.values())) / (n1 + n2), 3),
         "(only_in_p1 + only_in_p2) / (records_p1 + records_p2) x 100"),
        ("read_names_with_any_differing_record", len(pairs_diff), "read pairs affected"),
        ("records_differing_pct_full_sam_line", round(100 * (sum(fo1.values()) + sum(fo2.values())) / (n1 + n2), 3),
         "same, comparing the complete SAM line incl. all optional tags (alignment scores, mismatch strings)"),
        ("junctions_p1", len(j1), "junctions with >= 1 fragment (shared convention), -p 1"),
        ("junctions_p2", len(j2), "junctions with >= 1 fragment (shared convention), -p 2"),
        ("junctions_union", len(J), "junctions in either run"),
        ("junctions_count_differs", int((J.diff_fragments != 0).sum()), "fragment count differs"),
        ("junctions_unique_count_differs", int((J.diff_unique != 0).sum()), "unique-fragment count differs"),
        ("sum_abs_diff_fragments", int(J.diff_fragments.abs().sum()), "summed over junctions"),
        ("sum_abs_diff_unique", int(J.diff_unique.abs().sum()), "summed over junctions"),
        ("junctions_cross_ge2_fragments", ge2("fragments_p1", "fragments_p2"),
         ">= 2 fragments in one run and < 2 in the other"),
        ("junctions_cross_ge2_unique", ge2("fragments_unique_p1", "fragments_unique_p2"),
         ">= 2 unique fragments in one run and < 2 in the other (the support threshold of this module)"),
        ("junctions_ge2_vs_0_fragments", int((((J.fragments_p1 >= 2) & (J.fragments_p2 == 0)) |
                                              ((J.fragments_p2 >= 2) & (J.fragments_p1 == 0))).sum()),
         ">= 2 fragments in one run and absent from the other (appear / disappear)"),
        ("max_abs_diff_one_junction", int(J.diff_fragments.abs().max()) if len(J) else 0, "largest single difference"),
    ]
    pd.DataFrame(rows, columns=["metric", "value", "description"]).to_csv(SE / "check_thread_determinism.tsv", sep="\t", index=False)
    Jd.to_csv(SE / "check_thread_determinism_junctions.tsv", sep="\t", index=False)
    for r in rows:
        print(f"{r[0]}\t{r[1]}")


if __name__ == "__main__":
    main()
