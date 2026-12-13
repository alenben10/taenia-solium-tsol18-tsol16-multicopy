#!/usr/bin/env python3
"""Intersect loci (hsp_to_loci.py output) with a gene-model GFF3 (self-contained; no bedtools).

  annotate_loci.py --loci mexico.loci.tsv --gff3 taenia_solium.PRJNA170813.WBPS19.annotations.gff3.gz \
                   --out-prefix data/loci/mexico/mexico

Per locus, the aligned bases (the locus `segments`: union of the defining chains' HSP segments)
are intersected with the CDS of every gene on the SAME strand:
  annotated            >= --min-cds-frac (default 0.5) of the locus aligned bases fall in CDS of
                       same-strand gene(s)
  partially_annotated  some, but < min-cds-frac, aligned bases in same-strand CDS, or the locus
                       overlaps a same-strand gene span (intron/UTR) without CDS overlap
  novel                no same-strand gene overlap (opposite-strand overlaps are reported in
                       `antisense_genes` but do not count)
Gene CDS = union of CDS of all transcripts of the gene (CDS -> mRNA/transcript -> gene via Parent).

Outputs: <prefix>.loci_annotated.tsv (loci + annotation columns) and <prefix>.genes_hit.tsv
(reverse table: every gene overlapped by >= 1 locus on its strand, with the loci, their families
and the fraction of the gene's CDS covered by locus aligned bases).
"""
from __future__ import annotations

import argparse
import bisect
import gzip
import sys
from collections import defaultdict
from pathlib import Path
from urllib.parse import unquote

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
from loci_lib import _merge_intervals, parse_segments, seg_overlap  # noqa: E402


def parse_gff3(path):
    op = gzip.open if str(path).endswith(".gz") else open
    feat_parent, genes, cds_by_parent = {}, {}, defaultdict(list)
    with op(path, "rt") as fh:
        for line in fh:
            if line.startswith("##FASTA"):
                break
            if line.startswith("#") or not line.strip():
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 9:
                continue
            attrs = {}
            for kv in f[8].split(";"):
                if "=" in kv:
                    k, v = kv.split("=", 1)
                    attrs[k] = unquote(v)
            typ, s, e, strand = f[2], int(f[3]), int(f[4]), f[6]
            fid, par = attrs.get("ID"), attrs.get("Parent", "").split(",")[0] or None
            if typ in ("gene", "pseudogene", "ncRNA_gene"):
                genes[fid] = dict(gene_id=fid, contig=f[0], start=s, end=e, strand=strand,
                                  name=attrs.get("Name", fid), biotype=attrs.get("biotype", typ), cds=[])
            elif typ == "CDS":
                cds_by_parent[par].append((s, e))
            elif fid and par:
                feat_parent[fid] = par
    for par, ivs in cds_by_parent.items():
        g = par
        seen = 0
        while g not in genes and g in feat_parent and seen < 5:
            g = feat_parent[g]
            seen += 1
        if g in genes:
            genes[g]["cds"].extend(ivs)
        else:  # CDS whose parent chain lacks a gene feature: make a pseudo-gene from the parent
            s = min(a for a, _ in ivs)
            e = max(b for _, b in ivs)
            genes[par] = dict(gene_id=par, contig="?", start=s, end=e, strand="?", name=par, biotype="orphan_cds", cds=ivs)
    for g in genes.values():
        g["cds"] = _merge_intervals(g["cds"])
    return genes


class GeneIndex:
    def __init__(self, genes):
        self.by_contig = defaultdict(list)
        for g in genes.values():
            self.by_contig[g["contig"]].append(g)
        self.starts, self.maxlen = {}, {}
        for c, lst in self.by_contig.items():
            lst.sort(key=lambda g: g["start"])
            self.starts[c] = [g["start"] for g in lst]
            self.maxlen[c] = max(g["end"] - g["start"] + 1 for g in lst)

    def overlapping(self, contig, s, e):
        lst = self.by_contig.get(contig)
        if not lst:
            return []
        hi = bisect.bisect_right(self.starts[contig], e)
        lo = bisect.bisect_left(self.starts[contig], s - self.maxlen[contig])
        return [g for g in lst[lo:hi] if g["end"] >= s]


def annotate(loci: pd.DataFrame, genes: dict, min_cds_frac=0.5):
    idx = GeneIndex(genes)
    rows = []
    gene_hits = defaultdict(list)
    for r in loci.itertuples(index=False):
        segs = parse_segments(r.segments)
        alen = sum(e - s + 1 for s, e in segs)
        cand = idx.overlapping(r.contig, r.start, r.end)
        same = [g for g in cand if g["strand"] == r.strand]
        anti = [g for g in cand if g["strand"] != r.strand]
        per_gene = []
        for g in same:
            o = seg_overlap(segs, g["cds"])
            per_gene.append((g, o))
            gene_hits[g["gene_id"]].append((r.locus_id, segs, getattr(r, "family", ""), o))
        all_cds = _merge_intervals([iv for g in same for iv in g["cds"]])
        tot = seg_overlap(segs, all_cds) if all_cds else 0
        frac = tot / alen if alen else 0.0
        if same and frac >= min_cds_frac:
            status = "annotated"
        elif same:
            status = "partially_annotated"
        else:
            status = "novel"
        cds_genes = [(g, o) for g, o in per_gene if o > 0]
        rows.append(dict(locus_id=r.locus_id, annotation_status=status, cds_overlap_frac=round(frac, 4),
                         gene_ids=",".join(g["gene_id"] for g, o in sorted(cds_genes, key=lambda x: -x[1])),
                         gene_cds_overlap_bp=",".join(str(o) for g, o in sorted(cds_genes, key=lambda x: -x[1])),
                         n_genes_cds_overlap=len(cds_genes),
                         genes_span_only=",".join(g["gene_id"] for g, o in per_gene if o == 0),
                         antisense_genes=",".join(g["gene_id"] for g in anti)))
    ann = pd.DataFrame(rows, columns=["locus_id", "annotation_status", "cds_overlap_frac", "gene_ids", "gene_cds_overlap_bp",
                                      "n_genes_cds_overlap", "genes_span_only", "antisense_genes"])  # zero loci: same schema
    out = loci.merge(ann, on="locus_id", how="left")
    grows = []
    for gid, hits in gene_hits.items():
        g = genes[gid]
        cds_len = sum(e - s + 1 for s, e in g["cds"])
        lsegs = _merge_intervals([s for _, segs, _, _ in hits for s in segs])
        cov = seg_overlap(lsegs, g["cds"]) if g["cds"] else 0
        grows.append(dict(gene_id=gid, name=g["name"], biotype=g["biotype"], contig=g["contig"], start=g["start"],
                          end=g["end"], strand=g["strand"], cds_bp=cds_len,
                          n_loci=len(hits), n_loci_cds_overlap=sum(1 for h in hits if h[3] > 0),
                          loci=",".join(h[0] for h in hits),
                          families=",".join(sorted(set(str(h[2]) for h in hits))),
                          cds_covered_frac=round(cov / cds_len, 4) if cds_len else 0.0))
    gh = pd.DataFrame(grows, columns=["gene_id", "name", "biotype", "contig", "start", "end", "strand", "cds_bp",
                                      "n_loci", "n_loci_cds_overlap", "loci", "families", "cds_covered_frac"])
    return out, gh


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--loci", required=True)
    ap.add_argument("--gff3", required=True)
    ap.add_argument("--out-prefix", required=True)
    ap.add_argument("--min-cds-frac", type=float, default=0.5)
    a = ap.parse_args(argv)
    loci = pd.read_csv(a.loci, sep="\t", keep_default_na=False, na_values=[""])
    genes = parse_gff3(a.gff3)
    out, gh = annotate(loci, genes, a.min_cds_frac)
    out.to_csv(a.out_prefix + ".loci_annotated.tsv", sep="\t", index=False)
    gh.sort_values(["contig", "start"]).to_csv(a.out_prefix + ".genes_hit.tsv", sep="\t", index=False)
    vc = out["annotation_status"].value_counts().to_dict()
    print(f"[annotate_loci] {len(out)} loci: {vc}; {len(gh)} genes hit (of {len(genes)} in GFF3)", file=sys.stderr)
    return 0


if __name__ == "__main__":
    sys.exit(main())
