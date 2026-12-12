#!/usr/bin/env python3
"""Brief B, step 22: genome-wide splice-junction table and fragment statistics of ONE HISAT2 BAM.

Junction counting convention (shared with agent A; identical code path for every BAM in this module):
  * only primary alignments of mapped reads are used (flag 0x4, 0x100, 0x800 all unset);
  * every CIGAR `N` operation defines an intron [start, end], 1-based inclusive first and last intronic base
    (start = reference position after the preceding aligned bases, end = start + len(N) - 1);
  * anchor of a junction in a read = number of aligned read bases (CIGAR M, =, X) in the exon block on each side
    of that N, i.e. from the N to the next N or to the end of the alignment (soft clips excluded, I/D do not end
    the block, I does not count, D does not count); a junction is counted only if BOTH anchors are >= 8;
  * a fragment (read pair, or unpaired read) supports the intron once, even if both mates span it
    (de-duplicated by read name within each intron; a trailing /1 or /2 is removed from the name first);
  * unique = the supporting alignment has NH:i:1 (HISAT2 reports NH for the pair; if mates disagree, the
    fragment is unique only if every supporting mate has NH:i:1);
  * strand from the XS tag (majority over supporting fragments; '.' if none / tie); xs_plus / xs_minus given;
  * max_anchor = maximum over supporting fragments of min(left anchor, right anchor).
Fragment statistics (per BAM): primary mapped fragments = primary mapped R1 + primary mapped R2 whose mate is
unmapped + primary mapped unpaired reads (same definition as data/antigen_family/rnaseq/*.mapped_fragments.tsv);
unique fragments = same with NH:i:1; also the maximum SRA spot number seen (to verify the first-N-pairs input rule).

Usage: python3 -I 22_junctions.py BAM LABEL OUTPREFIX
Output: OUTPREFIX.junctions.tsv.gz (contig, intron_start, intron_end, strand, xs_plus, xs_minus, dinuc_fwd,
        dinuc_strand, fragments, fragments_unique, max_anchor) and OUTPREFIX.fragstats.tsv
"""
import argparse, collections, gzip, re
from pathlib import Path
import pysam

ROOT = Path(__file__).resolve().parents[2]
FA = ROOT / "data/antigen_family/genomes_tsol/tsol_wbps.fa"
RC = str.maketrans("ACGTN", "TGCAN")
MIN_ANCHOR = 8
SPOT = re.compile(r"^[A-Z]RR\d+\.(\d+)")


def qname(read):
    """fragment id: read name without a trailing /1 or /2 (the existing egg BAMs keep these mate suffixes, so the
    two mates of a pair would otherwise have different names)."""
    q = read.query_name
    return q[:-2] if q.endswith(("/1", "/2")) else q


def junctions_of(read):
    """yield (start1, end1, left_anchor, right_anchor) for every N in the alignment."""
    ct = read.cigartuples
    pos = read.reference_start  # 0-based
    blocks = []  # list of (aligned_bases_in_block) separated by N; also N positions
    js = []
    cur = 0
    for op, n in ct:
        if op in (0, 7, 8):      # M = X
            cur += n; pos += n
        elif op == 2:            # D
            pos += n
        elif op == 3:            # N
            blocks.append(cur); cur = 0
            js.append((pos + 1, pos + n)); pos += n
        # I (1), S (4), H (5), P (6): no reference advance; not counted as aligned
    blocks.append(cur)
    for i, (s, e) in enumerate(js):
        yield s, e, blocks[i], blocks[i + 1]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("bam"); ap.add_argument("label"); ap.add_argument("outprefix")
    a = ap.parse_args()
    fa = pysam.FastaFile(str(FA))
    J = collections.defaultdict(dict)  # (contig,s,e) -> {qname: [unique_bool, xs, minanchor]}
    nf = nfu = 0; maxspot = 0; nrec = 0
    with pysam.AlignmentFile(a.bam, "rb") as bam:
        for r in bam.fetch(until_eof=True):
            nrec += 1
            if r.is_unmapped or r.is_secondary or r.is_supplementary:
                continue
            nh = r.get_tag("NH") if r.has_tag("NH") else 1
            if (not r.is_paired) or r.is_read1 or r.mate_is_unmapped:
                nf += 1; nfu += (nh == 1)
            m = SPOT.match(r.query_name)
            if m:
                sp = int(m.group(1)); maxspot = sp if sp > maxspot else maxspot
            if "N" not in r.cigarstring:
                continue
            xs = r.get_tag("XS") if r.has_tag("XS") else "."
            for s, e, la, ra in junctions_of(r):
                if la < MIN_ANCHOR or ra < MIN_ANCHOR:
                    continue
                d = J[(r.reference_name, s, e)]
                q = qname(r)
                mn = min(la, ra)
                if q in d:
                    o = d[q]; o[0] = o[0] and nh == 1; o[2] = max(o[2], mn)
                    if o[1] == ".": o[1] = xs
                else:
                    d[q] = [nh == 1, xs, mn]
    out = Path(a.outprefix); out.parent.mkdir(parents=True, exist_ok=True)
    with gzip.open(str(out) + ".junctions.tsv.gz", "wt") as f:
        f.write("library\tcontig\tintron_start\tintron_end\tstrand\txs_plus\txs_minus\tdinuc_fwd\tdinuc_strand\t"
                "fragments\tfragments_unique\tmax_anchor\n")
        for (c, s, e) in sorted(J):
            d = J[(c, s, e)]
            xp = sum(1 for v in d.values() if v[1] == "+"); xm = sum(1 for v in d.values() if v[1] == "-")
            st = "+" if xp > xm else "-" if xm > xp else "."
            don = fa.fetch(c, s - 1, s + 1).upper(); acc = fa.fetch(c, e - 2, e).upper()
            fwd = f"{don}-{acc}"
            ds = fwd if st != "-" else f"{acc.translate(RC)[::-1]}-{don.translate(RC)[::-1]}"
            f.write(f"{a.label}\t{c}\t{s}\t{e}\t{st}\t{xp}\t{xm}\t{fwd}\t{ds}\t{len(d)}\t"
                    f"{sum(1 for v in d.values() if v[0])}\t{max(v[2] for v in d.values())}\n")
    with open(str(out) + ".fragstats.tsv", "w") as f:
        f.write("library\tbam\tbam_records\tprimary_mapped_fragments\tprimary_mapped_fragments_unique\t"
                "max_spot_number\tjunctions\tjunctions_ge2_unique\n")
        f.write(f"{a.label}\t{a.bam}\t{nrec}\t{nf}\t{nfu}\t{maxspot}\t{len(J)}\t"
                f"{sum(1 for d in J.values() if sum(1 for v in d.values() if v[0]) >= 2)}\n")
    print(f"{a.label}: records {nrec}, fragments {nf} (unique {nfu}), junctions {len(J)}, max spot {maxspot}")


if __name__ == "__main__":
    main()
