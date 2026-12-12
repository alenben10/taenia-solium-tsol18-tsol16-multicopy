#!/usr/bin/env python
"""31_regions: calling regions for 31_call_family.sh (agent C2).
calling_regions.bed  = every OAF locus / oncA-like gene +- 2 kb (clipped) U whole contigs 01408, 02541, 00794, 01377
named_regions.bed    = whole contigs of the named antigens (freebayes cross-check)
regions_loci.tsv     = locus table used (locus, kind, contig, start, end, strand, exons, ...)
"""
import importlib.util
from pathlib import Path

_s = importlib.util.spec_from_file_location("fc", Path(__file__).with_name("39_family_common.py"))
fc = importlib.util.module_from_spec(_s)
_s.loader.exec_module(fc)


def write_bed(iv, path):
    iv.sort()
    m = []
    for c, s, e, n in iv:
        if m and m[-1][0] == c and s <= m[-1][2]:
            m[-1][2] = max(m[-1][2], e)
            m[-1][3] |= {n}
        else:
            m.append([c, s, e, {n}])
    with open(path, "w") as fh:
        for c, s, e, n in m:
            fh.write(f"{c}\t{s}\t{e}\t{','.join(sorted(n))}\n")
    return m


def main():
    fc.VARDIR.mkdir(parents=True, exist_ok=True)
    L = fc.all_loci()
    L.to_csv(fc.VARDIR / "regions_loci.tsv", sep="\t", index=False)
    lens = fc.fai_lengths()
    iv = [(r.contig, max(0, r.start - 1 - 2000), min(lens[r.contig], r.end + 2000), r.locus) for r in L.itertuples()]
    iv += [(c, 0, lens[c], "whole_contig") for c in fc.WHOLE_CONTIGS]
    m = write_bed(iv, fc.VARDIR / "calling_regions.bed")
    print(len(m), "calling regions,", sum(e - s for c, s, e, n in m), "bp")
    named_contigs = sorted({r.contig for r in L.itertuples() if r.locus in fc.NAMED})
    write_bed([(c, 0, lens[c], "named") for c in named_contigs], fc.VARDIR / "named_regions.bed")
    print("named contigs:", named_contigs)


if __name__ == "__main__":
    main()
