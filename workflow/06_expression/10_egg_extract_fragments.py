#!/usr/bin/env python3
"""Brief A, step 10: one pass over a HISAT2 BAM -> compact fragment/segment/junction arrays.

Input: a coordinate-sorted HISAT2 BAM of module 10 (data/antigen_family/rnaseq/<run>.tsol_wbps.bam; read-only).
Only primary alignments of mapped reads are used (flags 0x4, 0x100, 0x800 unset).

* Fragment = read pair (or a single mapped mate / unpaired read). Mates are joined by read name AFTER removing
  a trailing "/1" or "/2" (the two egg BAMs carry these suffixes; the cyst BAMs do not).
  The number of fragments equals the definition of data/antigen_family/rnaseq/*.mapped_fragments.tsv
  (primary mapped R1 + primary mapped R2 whose mate is unmapped); it is checked and reported.
* Segment = a contiguous aligned reference stretch of one mate (CIGAR M/=/X/D), split at every N.
  Stored 0-based half-open, with the fragment index, the mate's MAPQ and NH.
* Fragment attributes: unique (every primary mate NH == 1), max MAPQ, spliced (any N with both anchors >= 8),
  summed NM edit distance and aligned read bases over its mates (mismatch rate = foreign-read diagnostic).
* Junctions: convention shared with agent B (22_junctions.py): an N operation defines the intron
  [start, end] 1-based inclusive; anchor = aligned M/=/X bases of the block between that N and the next N (or
  the alignment end) on each side; counted only if both anchors >= 8; one count per fragment per intron;
  a fragment is unique for an intron only if every supporting mate has NH:i:1; XS strand kept per fragment.

Output: OUTDIR/<label>.fragments.npz and OUTDIR/<label>.junction_fragments.tsv.gz
(contig, intron_start, intron_end, frag, unique, xs, min_anchor) and OUTDIR/<label>.extract_stats.tsv.
Usage: python3 -I 10_egg_extract_fragments.py BAM LABEL OUTDIR
"""
import array, gzip, sys, time
from pathlib import Path
import numpy as np
import pysam

MIN_ANCHOR = 8


def main():
    bam_path, label, outdir = sys.argv[1], sys.argv[2], Path(sys.argv[3])
    outdir.mkdir(parents=True, exist_ok=True)
    t0 = time.time()
    seg_ctg, seg_s, seg_e, seg_f = array.array("i"), array.array("i"), array.array("i"), array.array("i")
    seg_mq, seg_nh = array.array("B"), array.array("H")
    f_unique, f_mq, f_spliced, f_ctg, f_mates = (array.array("B"), array.array("B"), array.array("B"),
                                                 array.array("i"), array.array("B"))
    f_nm, f_alen = array.array("H"), array.array("H")  # summed NM (edit distance) and aligned bases over mates
    pending = {}
    jout = gzip.open(outdir / f"{label}.junction_fragments.tsv.gz", "wt", compresslevel=3)
    jout.write("contig\tintron_start\tintron_end\tfrag\tunique\txs\tmin_anchor\n")
    jseen = {}  # (fid, ctg, s, e) -> index in jrows for mate merging; flushed per contig
    jrows = []
    n_def = 0  # fragments by the 07 definition
    nrec = 0
    with pysam.AlignmentFile(bam_path, "rb") as bam:
        names = list(bam.references)
        cur_tid = None
        for r in bam.fetch(until_eof=True):
            if r.flag & 0x904:
                continue
            nrec += 1
            tid = r.reference_id
            if tid != cur_tid:
                for row in jrows:
                    jout.write("\t".join(map(str, row)) + "\n")
                jrows.clear(); jseen.clear(); cur_tid = tid
            q = r.query_name
            if q.endswith("/1") or q.endswith("/2"):
                q = q[:-2]
            nh = r.get_tag("NH") if r.has_tag("NH") else 1
            mq = r.mapping_quality
            if (not r.is_paired) or r.is_read1 or r.mate_is_unmapped:
                n_def += 1
            fid = pending.pop(q, None)
            if fid is None:
                fid = len(f_unique)
                f_unique.append(1); f_mq.append(0); f_spliced.append(0); f_ctg.append(tid); f_mates.append(0)
                f_nm.append(0); f_alen.append(0)
                if r.is_paired and not r.mate_is_unmapped:
                    pending[q] = fid
            f_mates[fid] += 1
            f_nm[fid] = min(65535, f_nm[fid] + (r.get_tag("NM") if r.has_tag("NM") else 0))
            f_alen[fid] = min(65535, f_alen[fid] + r.query_alignment_length)
            if nh != 1:
                f_unique[fid] = 0
            if mq > f_mq[fid]:
                f_mq[fid] = mq
            pos = r.reference_start; s0 = pos; cur = 0; blocks = []; js = []
            for op, n in r.cigartuples:
                if op in (0, 7, 8):
                    cur += n; pos += n
                elif op == 2:
                    pos += n
                elif op == 3:
                    seg_ctg.append(tid); seg_s.append(s0); seg_e.append(pos); seg_f.append(fid)
                    seg_mq.append(mq); seg_nh.append(min(nh, 65535))
                    blocks.append(cur); cur = 0
                    js.append((pos + 1, pos + n)); pos += n; s0 = pos
            seg_ctg.append(tid); seg_s.append(s0); seg_e.append(pos); seg_f.append(fid)
            seg_mq.append(mq); seg_nh.append(min(nh, 65535))
            if js:
                blocks.append(cur)
                xs = r.get_tag("XS") if r.has_tag("XS") else "."
                for i, (s, e) in enumerate(js):
                    la, ra = blocks[i], blocks[i + 1]
                    if la < MIN_ANCHOR or ra < MIN_ANCHOR:
                        continue
                    f_spliced[fid] = 1
                    key = (fid, s, e)
                    k = jseen.get(key)
                    if k is None:
                        jseen[key] = len(jrows)
                        jrows.append([names[tid], s, e, fid, int(nh == 1), xs, min(la, ra)])
                    else:  # second mate on the same intron: merge (unique only if both unique)
                        row = jrows[k]
                        row[4] = int(row[4] and nh == 1)
                        if row[5] == ".":
                            row[5] = xs
                        row[6] = max(row[6], min(la, ra))
        for row in jrows:
            jout.write("\t".join(map(str, row)) + "\n")
    jout.close()
    nfrag = len(f_unique)
    np.savez_compressed(outdir / f"{label}.fragments.npz",
                        contigs=np.array(names), seg_ctg=np.frombuffer(seg_ctg, dtype=np.int32),
                        seg_s=np.frombuffer(seg_s, dtype=np.int32), seg_e=np.frombuffer(seg_e, dtype=np.int32),
                        seg_f=np.frombuffer(seg_f, dtype=np.int32), seg_mq=np.frombuffer(seg_mq, dtype=np.uint8),
                        seg_nh=np.frombuffer(seg_nh, dtype=np.uint16),
                        f_unique=np.frombuffer(f_unique, dtype=np.uint8), f_mq=np.frombuffer(f_mq, dtype=np.uint8),
                        f_spliced=np.frombuffer(f_spliced, dtype=np.uint8), f_ctg=np.frombuffer(f_ctg, dtype=np.int32),
                        f_mates=np.frombuffer(f_mates, dtype=np.uint8), f_nm=np.frombuffer(f_nm, dtype=np.uint16),
                        f_alen=np.frombuffer(f_alen, dtype=np.uint16))
    with open(outdir / f"{label}.extract_stats.tsv", "w") as f:
        f.write("label\tbam\tprimary_mapped_records\tfragments\tfragments_07_definition\tfragments_unique\t"
                "fragments_spliced\tsegments\tunpaired_pending_at_end\tseconds\n")
        f.write(f"{label}\t{bam_path}\t{nrec}\t{nfrag}\t{n_def}\t{sum(f_unique)}\t{sum(f_spliced)}\t{len(seg_s)}\t"
                f"{len(pending)}\t{time.time() - t0:.0f}\n")
    print(f"{label}: records {nrec}, fragments {nfrag} (07 definition {n_def}), pending {len(pending)}")
    if nfrag != n_def:
        print(f"WARNING {label}: fragment count differs from the 07 definition", file=sys.stderr)


if __name__ == "__main__":
    main()
