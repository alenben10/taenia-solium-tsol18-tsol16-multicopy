#!/usr/bin/env python3
"""Round 2, evidence layer, step 3: RNA-seq read evidence linking contigs (pysam, env adhesome-reads).

BAMs: 33 HISAT2 pass-1 BAMs (first 10 M pairs, whole tsol_wbps genome, data/rnaseq/hisat2/pass1/*.bam) and the two
full-depth egg BAMs (data/antigen_family/rnaseq/SRR1466803{2,3}.tsol_wbps.bam); library names as in
results/expression/splice_evidence/libraries.tsv (full-depth BAMs: <run>_full).
Regions: every family feature of data/gene_models_r2/regions.tsv +- 300 bp (merged per contig).
Per library and feature:
  * fragments (read names, primary alignments, not QC-fail/duplicate) with >= 1 read in the region; of these,
    fragments whose mate is mapped to ANOTHER contig (mate contig / position / this read's MAPQ), and fragments whose
    mate is unmapped -> rnaseq_region_counts.tsv, rnaseq_mate_links.tsv (one row per fragment).
  * soft clips >= 15 nt (primary alignments): clip position, side, clipped sequence -> grouped by (contig, position,
    side) in rnaseq_softclip_groups.tsv; the longest clipped sequence of every group with >= 2 reads is searched with
    blastn -task blastn-short (word 11, evalue 1) against tsol_wbps -> softclip_hits.tsv.
Junction-spanning reads: for every candidate cross-contig junction proposed by an EST / GenBank record
(r2lib.candidate_junctions on data/gene_models_r2/alignment_blocks.tsv + piece_hits.tsv), the junction sequence
(<= 60 nt of genome on each side, query orientation) is built and every read of the two exon-end windows (+-200 bp,
incl. unmapped mates placed there; mapped reads only if soft-clipped >= 5 nt or NM >= 2) is tested in both orientations: ungapped match to the
junction sequence covering >= 8 nt on each side, <= 1 mismatch per 20 nt of overlap, and more matches than to either
unspliced genomic continuation. Per library: spanning fragments, and the fragments that could have shown it (a read
covering the last / first 8 exon nt adjacent to the junction on either contig).
"""
import sys
from collections import defaultdict
from pathlib import Path

import pandas as pd
import pysam

sys.path.insert(0, str(Path(__file__).resolve().parent))
import gmlib as G  # noqa: E402
import r2lib as L  # noqa: E402

D = G.ROOT / "data/gene_models_r2"
FLANK = 300
WIN = 200


def bams():
    out = []
    for p in sorted((G.ROOT / "data/rnaseq/hisat2/pass1").glob("*.bam")):
        out.append((p.stem, p))
    for r in ("SRR14668032", "SRR14668033"):
        out.append((f"{r}_full", G.ROOT / f"data/antigen_family/rnaseq/{r}.tsol_wbps.bam"))
    return out


def merged_regions(R):
    out = []
    for c, g in R.groupby("contig"):
        iv = sorted((max(1, int(s) - FLANK), int(e) + FLANK) for s, e in zip(g.start, g.end))
        cur = list(iv[0])
        for s, e in iv[1:]:
            if s <= cur[1] + 1:
                cur[1] = max(cur[1], e)
            else:
                out.append((c, *cur)); cur = [s, e]
        out.append((c, *cur))
    return sorted(out)


def ok(r):
    return not (r.is_secondary or r.is_supplementary or r.is_qcfail or r.is_duplicate)


def scan_regions(R, feat):
    counts, links, clips = [], [], defaultdict(lambda: defaultdict(int))
    clipseq = {}
    regs = merged_regions(R)
    for lib, p in bams():
        bam = pysam.AlignmentFile(str(p))
        for contig, a, b in regs:
            frag_all, frag_other, frag_unm = defaultdict(set), defaultdict(set), defaultdict(set)
            for r in bam.fetch(contig, a - 1, b):
                if not ok(r) or r.is_unmapped:
                    continue
                pos1, pos2 = r.reference_start + 1, r.reference_end
                fs = feat.hit(contig, pos1, pos2, FLANK)
                for f in fs:
                    frag_all[f].add(r.query_name)
                if r.is_paired and r.mate_is_unmapped:
                    for f in fs:
                        frag_unm[f].add(r.query_name)
                elif r.is_paired and r.next_reference_name != contig:
                    for f in fs:
                        if r.query_name not in frag_other[f]:
                            frag_other[f].add(r.query_name)
                            links.append(dict(library=lib, feature_id=f, contig=contig, read_pos=pos1, read_end=pos2,
                                              read_mapq=r.mapping_quality, read_nh=(r.get_tag("NH") if r.has_tag("NH") else -1),
                                              read_reverse=r.is_reverse, mate_contig=r.next_reference_name,
                                              mate_pos=r.next_reference_start + 1, fragment=r.query_name))
                cig = r.cigartuples or []
                seq = r.query_sequence or ""
                if cig and cig[0][0] == 4 and cig[0][1] >= L.MIN_PIECE:
                    k = (contig, pos1, "left")
                    clips[k][lib] += 1
                    s = seq[:cig[0][1]]
                    if len(s) > len(clipseq.get(k, "")) or (len(s) == len(clipseq.get(k, "")) and s < clipseq[k]):
                        clipseq[k] = s
                if cig and cig[-1][0] == 4 and cig[-1][1] >= L.MIN_PIECE:
                    k = (contig, pos2, "right")
                    clips[k][lib] += 1
                    s = seq[-cig[-1][1]:]
                    if len(s) > len(clipseq.get(k, "")) or (len(s) == len(clipseq.get(k, "")) and s < clipseq[k]):
                        clipseq[k] = s
            for f in sorted(frag_all):
                counts.append(dict(library=lib, feature_id=f, n_fragments=len(frag_all[f]),
                                   n_fragments_mate_other_contig=len(frag_other[f]),
                                   n_fragments_mate_unmapped=len(frag_unm[f])))
        bam.close()
        print(f"  scanned {lib}", file=sys.stderr)
    rows = []
    for (c, pos, side), d in clips.items():
        rows.append(dict(contig=c, clip_pos=pos, clip_side=side, features=";".join(feat.hit(c, pos, pos, FLANK)) or "NA",
                         n_reads=sum(d.values()), n_libraries=len(d),
                         reads_by_library=";".join(f"{k}:{v}" for k, v in sorted(d.items())),
                         representative_clip=clipseq[(c, pos, side)], clip_len=len(clipseq[(c, pos, side)])))
    return pd.DataFrame(counts), pd.DataFrame(links), pd.DataFrame(rows)


def blast_clips(C):
    sub = C[C.n_reads >= 2]
    body = {f"{r.contig}|{r.clip_pos}|{r.clip_side}": r.representative_clip for r in sub.itertuples()}
    fa = D / "align/softclips_wbps.fa"
    out = D / "align/softclips_vs_tsol_wbps.blast.tsv"
    if not fa.exists() or G.read_fasta(fa) != body or not out.exists():
        G.write_fasta(body, fa)
        db = D / "blastdb/tsol_wbps"
        G.run_in_env("adhesome-reads", f"nice -n 10 blastn -task blastn-short -word_size 11 -evalue 1 -dust no "
                                       f"-max_target_seqs 10 -max_hsps 2 -num_threads 1 -query '{fa}' -db '{db}' -outfmt "
                                       f"'6 qseqid sseqid pident length mismatch gapopen qstart qend sstart send evalue bitscore slen'"
                                       f" > '{out}.part' && mv '{out}.part' '{out}'", extra_env={"OMP_NUM_THREADS": "1"})
    H = pd.read_csv(out, sep="\t", names=["clip_id", "sseqid", "pident", "length", "mismatch", "gapopen", "qstart", "qend",
                                          "sstart", "send", "evalue", "bitscore", "slen"])
    H["contig"] = H.sseqid.astype(str).str.replace("lcl|", "", regex=False).str.strip("|")
    return H.drop(columns=["sseqid"])


# ------------------------------------------------------------------ junction-spanning reads
def kmers(s, k=10):
    d = defaultdict(list)
    for i in range(len(s) - k + 1):
        d[s[i:i + k]].append(i)
    return d


def best_ungapped(read, ref, idx, k=10):
    """best ungapped placement of read on ref via k-mer seeds: (offset, n_match, n_overlap, mism, start_in_ref, end_in_ref)."""
    diags = set()
    for i in range(len(read) - k + 1):
        for j in idx.get(read[i:i + k], ()):
            diags.add(j - i)
    best = None
    for dg in diags:
        a = max(0, dg); b = min(len(ref), dg + len(read))
        if b <= a:
            continue
        mm = sum(1 for x in range(a, b) if ref[x] != read[x - dg])
        cand = (b - a - mm, -(mm), dg, a, b)
        if best is None or cand > best:
            best = cand
    if best is None:
        return None
    m, negmm, dg, a, b = best
    return dict(match=m, mism=-negmm, ref_start=a, ref_end=b)


def junction_reads(J):
    rows = []
    if J.empty:
        return pd.DataFrame()
    genome = G.Genome()
    for j in J.itertuples():
        A = genome.fetch(j.contig_a, j.a_t1, j.a_t2)
        B = genome.fetch(j.contig_b, j.b_t1, j.b_t2)
        Acont = genome.fetch(j.contig_a, j.a_t2 + 1, j.a_t2 + 60) if j.strand_a == "+" else None
        if j.strand_a == "-":
            A = G.revcomp(A); Acont = G.revcomp(genome.fetch(j.contig_a, j.a_t1 - 60, j.a_t1 - 1))
        if j.strand_b == "+":
            Bpre = genome.fetch(j.contig_b, j.b_t1 - 60, j.b_t1 - 1)
        else:
            B = G.revcomp(B); Bpre = G.revcomp(genome.fetch(j.contig_b, j.b_t2 + 1, j.b_t2 + 60))
        A, B = A[-60:], B[:60]
        jseq = A + B
        jpos = len(A)
        gA, gB = A + Acont, Bpre + B
        ij, igA, igB = kmers(jseq), kmers(gA), kmers(gB)
        # prefilter: a spanning read carries >= 8 nt of each side; it must contain an 8-mer of the side that is
        # NOT on the contig it was fetched from (exact 8-mer; reads with a mismatch inside the 8 nt are lost)
        k8 = {"A": {A[i:i + 8] for i in range(len(A) - 7)}, "B": {B[i:i + 8] for i in range(len(B) - 7)}}
        # exon-end windows: last 8 nt of A (genome) and first 8 nt of B
        a_end = (j.a_t2 - 7, j.a_t2) if j.strand_a == "+" else (j.a_t1, j.a_t1 + 7)
        b_beg = (j.b_t1, j.b_t1 + 7) if j.strand_b == "+" else (j.b_t2 - 7, j.b_t2)
        for lib, p in bams():
            bam = pysam.AlignmentFile(str(p))
            span, could = set(), set()
            seen = set()
            for contig, (w1, w2), other in ((j.contig_a, a_end, "B"), (j.contig_b, b_beg, "A")):
                for r in bam.fetch(contig, max(0, w1 - WIN - 1), w2 + WIN):
                    if r.is_secondary or r.is_supplementary or r.is_qcfail:
                        continue
                    key = (r.query_name, r.is_read1, r.query_sequence)
                    if not r.is_unmapped and r.reference_name == contig and r.reference_start < w2 and r.reference_end >= w1:
                        # covers the 8 exon nt adjacent to the junction
                        if any(s < w2 and e >= w1 for s, e in r.get_blocks()):
                            could.add(r.query_name)
                    if key in seen or not r.query_sequence:
                        continue
                    if not r.is_unmapped:
                        # a read placed on one side can span the junction only if its junction-side part is clipped
                        # (>= 5 nt soft clip) or forced into the intron / UTR with mismatches (NM >= 2)
                        cig = r.cigartuples or []
                        clipped = bool(cig) and ((cig[0][0] == 4 and cig[0][1] >= 5) or (cig[-1][0] == 4 and cig[-1][1] >= 5))
                        if not clipped and (r.get_tag("NM") if r.has_tag("NM") else 0) < 2:
                            continue
                    seen.add(key)
                    s0 = r.query_sequence
                    s0r = G.revcomp(s0)
                    if not any(x[i:i + 8] in k8[other] for x in (s0, s0r) for i in range(len(x) - 7)):
                        continue
                    for s in (s0, G.revcomp(s0)):
                        h = best_ungapped(s, jseq, ij)
                        if h is None:
                            continue
                        ov = h["ref_end"] - h["ref_start"]
                        if h["ref_start"] > jpos - 8 or h["ref_end"] < jpos + 8:
                            continue
                        if h["mism"] > max(1, ov // 20):
                            continue
                        ha, hb = best_ungapped(s, gA, igA), best_ungapped(s, gB, igB)
                        if (ha and ha["match"] >= h["match"]) or (hb and hb["match"] >= h["match"]):
                            continue
                        span.add(r.query_name)
                        break
            bam.close()
            rows.append(dict(junction_id=j.junction_id, library=lib, n_fragments_spanning=len(span),
                             n_fragments_could_show=len(could | span)))
        print(f"  junction {j.junction_id}", file=sys.stderr)
    return pd.DataFrame(rows)


def main():
    R = G.read_tsv(D / "regions.tsv")
    feat = L.Features(R)
    B = G.read_tsv(D / "alignment_blocks.tsv")
    H = G.read_tsv(D / "piece_hits.tsv")
    P = G.read_tsv(D / "unaligned_pieces.tsv")
    J = L.candidate_junctions(B, H, P, assembly="tsol_wbps")
    G.write_tsv(J, D / "candidate_junctions.tsv", sort=["junction_id"])
    K = L.junction_keys(J, feat)
    G.write_tsv(K, D / "junction_keys_counted.tsv", sort=["junction_id"])
    JR = junction_reads(K)
    G.write_tsv(JR, D / "rnaseq_junction_span.tsv", sort=["junction_id", "library"])
    C, M, S = scan_regions(R, feat)
    G.write_tsv(C, D / "rnaseq_region_counts.tsv", sort=["feature_id", "library"])
    G.write_tsv(M, D / "rnaseq_mate_links.tsv", sort=["feature_id", "library", "read_pos", "fragment"])
    G.write_tsv(S, D / "rnaseq_softclip_groups.tsv", sort=["contig", "clip_pos", "clip_side"])
    SH = blast_clips(S)
    G.write_tsv(SH, D / "softclip_hits.tsv", sort=["clip_id", "contig", "sstart", "send"])


if __name__ == "__main__":
    main()
