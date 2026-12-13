#!/usr/bin/env python3
"""C4 / R2-05 evidence step: per-gene read and splice evidence in the two egg libraries from the HISAT2 genome
BAMs (data/antigen_family/rnaseq/SRR1466803{2,3}.tsol_wbps.bam; another team's files, read-only).

For every WBPS19 gene (GFF3 exons, union over transcripts; annotated introns = gaps between consecutive exons of
each transcript) and every PRIMARY alignment (samtools view -F 0x904: no unmapped, secondary or supplementary;
paired-end mates are counted separately; libraries are unstranded so strand is ignored):
  span_reads                 alignments overlapping the gene span (any base)
  exon_reads                 alignments with >= 1 aligned base on an exon of the gene
  *_mapq10                   the same, MAPQ >= 10 only (HISAT2 gives 0/1 to multi-mapped reads)
  annot_junction_reads       alignments with >= 1 'N' gap whose ends match an annotated intron exactly
  n_annotated_introns_supported  annotated introns with >= 1 such alignment
  unannot_junction_reads     alignments with >= 1 'N' gap lying inside the gene span that matches no annotated
                             intron of the gene
Single-exon genes have no annotated intron (their intron support is NA downstream, flag single_exon_model).
Runs samtools (env adhesome-antigen, 1 thread, nice 10) restricted to gene spans (-M -L bed).
Output: data/orthology/egg_evidence/<run>.gene_bam_evidence.tsv (+ <run>.bam_evidence.json).
"""
import os  # added by rewrite_abs_paths.py (path resolution, R3-02)
import argparse
import bisect
import json
import re
import subprocess
import sys
import time
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO / "workflow/09_orthology"))
import screenlib as sl  # noqa: E402
sys.path.insert(0, str(REPO / "workflow/lib"))
import adhesome_paths as _ap  # noqa: E402

# ADHESOME_TOOL_SAMTOOLS > tool_samtools (config/paths*.yml) > <conda base>/envs/<env_adhesome_antigen>/bin/samtools;
# resolved without raising, so importing this module never needs CONDA_EXE (S3-23)
SAMTOOLS = _ap.env_tool("samtools", "adhesome-antigen")
OUTDIR = REPO / "data/orthology/egg_evidence"
BAMS = [REPO / f"data/antigen_family/rnaseq/{r}.tsol_wbps.bam" for r in sl.EGG_LIBS]
CIG = re.compile(r"(\d+)([MIDNSHP=X])")


def read_blocks(pos, cigar):
    """1-based leftmost POS + CIGAR -> (aligned blocks [(s,e)], junctions [(intron_start, intron_end)]).
    M/=/X are aligned; D extends the current block (deletion inside an aligned segment); N is a splice gap."""
    blocks, junc = [], []
    cur = pos
    bstart = None
    for n, op in CIG.findall(cigar):
        n = int(n)
        if op in "M=X":
            if bstart is None:
                bstart = cur
            cur += n
        elif op == "D":
            if bstart is None:
                bstart = cur
            cur += n
        elif op == "N":
            if bstart is not None:
                blocks.append((bstart, cur - 1))
                bstart = None
            junc.append((cur, cur + n - 1))
            cur += n
    if bstart is not None:
        blocks.append((bstart, cur - 1))
    return blocks, junc


def overlaps(a, b, c, d):
    return a <= d and c <= b


def gene_increments(gene, blocks, junc):
    """evidence one alignment contributes to one gene: dict with span/exon/annot/unannot (0/1) and the set of
    annotated introns it supports"""
    s, e = gene["start"], gene["end"]
    rs, re_ = blocks[0][0], blocks[-1][1]
    inc = dict(span=0, exon=0, annot=0, unannot=0, introns=set())
    if not overlaps(rs, re_, s, e):
        return inc
    inc["span"] = 1
    if any(overlaps(a, b, x, y) for a, b in blocks for x, y in gene["exons"]):
        inc["exon"] = 1
    intr = gene["intron_set"]
    for j in junc:
        if j in intr:
            inc["annot"] = 1
            inc["introns"].add(j)
        elif j[0] >= s and j[1] <= e:
            inc["unannot"] = 1
    return inc


def prepare_genes(models):
    by_contig = {}
    for g, m in models.items():
        ex = sl.merge_intervals(m["exons"]) if m["exons"] else [(m["start"], m["end"])]
        rec = dict(gene_id=g, start=m["start"], end=m["end"], exons=ex, intron_set=set(m["introns"]),
                   n_exons=len(ex), n_introns=len(m["introns"]))
        by_contig.setdefault(m["contig"], []).append(rec)
    idx = {}
    for c, v in by_contig.items():
        v.sort(key=lambda r: (r["start"], r["end"], r["gene_id"]))
        idx[c] = dict(genes=v, starts=[r["start"] for r in v], maxlen=max(r["end"] - r["start"] + 1 for r in v))
    return idx


def process(bam, idx, models, bed, threads=1):
    stats = {g: dict(span=0, span_q=0, exon=0, exon_q=0, annot=0, unannot=0, introns=set()) for g in models}
    cmd = ["nice", "-n", "10", SAMTOOLS, "view", "-@", str(max(threads - 1, 0)), "-F", "0x904", "-M", "-L", str(bed),
           str(bam)]
    p = subprocess.Popen(cmd, stdout=subprocess.PIPE, text=True, bufsize=1 << 20)
    n = 0
    for line in p.stdout:
        f = line.split("\t", 6)
        n += 1
        c = idx.get(f[2])
        if c is None:
            continue
        blocks, junc = read_blocks(int(f[3]), f[5])
        if not blocks:
            continue
        rs, re_ = blocks[0][0], blocks[-1][1]
        mq = int(f[4])
        st = c["starts"]
        i = bisect.bisect_right(st, re_) - 1
        lo = rs - c["maxlen"]
        while i >= 0 and st[i] >= lo:
            gene = c["genes"][i]
            if gene["end"] >= rs:
                inc = gene_increments(gene, blocks, junc)
                if inc["span"]:
                    s = stats[gene["gene_id"]]
                    s["span"] += 1
                    s["exon"] += inc["exon"]
                    if mq >= 10:
                        s["span_q"] += 1
                        s["exon_q"] += inc["exon"]
                    s["annot"] += inc["annot"]
                    s["unannot"] += inc["unannot"]
                    s["introns"] |= inc["introns"]
            i -= 1
    if p.wait() != 0:
        raise RuntimeError(f"samtools failed on {bam}")
    return stats, n


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--bam", nargs="*", default=[str(b) for b in BAMS])
    ap.add_argument("--outdir", default=str(OUTDIR))
    ap.add_argument("--force", action="store_true")
    a = ap.parse_args()
    out = Path(a.outdir)
    out.mkdir(parents=True, exist_ok=True)
    models = sl.wbps_gene_models()
    idx = prepare_genes(models)
    bed = out / "wbps19_gene_spans.bed"
    with open(bed, "w") as fh:
        for c in sorted(idx):
            for r in idx[c]["genes"]:
                fh.write(f"{c}\t{r['start'] - 1}\t{r['end']}\t{r['gene_id']}\n")
    ver = subprocess.run([SAMTOOLS, "--version"], capture_output=True, text=True).stdout.splitlines()[:2]
    for bam in a.bam:
        run = Path(bam).name.split(".")[0]
        tsv = out / f"{run}.gene_bam_evidence.tsv"
        if tsv.exists() and not a.force:
            print(f"{tsv} exists; skip (use --force)", file=sys.stderr)
            continue
        t0 = time.time()
        stats, n = process(bam, idx, models, bed)
        rows = ["gene_id\tn_exons\tn_annotated_introns\tspan_reads\tspan_reads_mapq10\texon_reads\t"
                "exon_reads_mapq10\tannot_junction_reads\tn_annotated_introns_supported\tunannot_junction_reads"]
        for g in sorted(stats):
            s = stats[g]
            ex = sl.merge_intervals(models[g]["exons"]) if models[g]["exons"] else [1]
            rows.append(f"{g}\t{len(ex)}\t{len(models[g]['introns'])}\t{s['span']}\t{s['span_q']}\t{s['exon']}\t"
                        f"{s['exon_q']}\t{s['annot']}\t{len(s['introns'])}\t{s['unannot']}")
        tmp = tsv.with_name(tsv.name + ".tmp")
        tmp.write_text("\n".join(rows) + "\n")
        tmp.replace(tsv)
        meta = dict(run=run, bam=str(Path(bam).relative_to(REPO)), bam_size_bytes=Path(bam).stat().st_size,
                    primary_alignments_in_gene_spans=n, samtools=ver, filter="-F 0x904 -M -L gene spans",
                    runtime_s=round(time.time() - t0))
        (out / f"{run}.bam_evidence.json").write_text(json.dumps(meta, indent=1, sort_keys=True) + "\n")
        print(f"{run}: {n} primary alignments in gene spans; {time.time() - t0:.0f} s", file=sys.stderr)


if __name__ == "__main__":
    main()
