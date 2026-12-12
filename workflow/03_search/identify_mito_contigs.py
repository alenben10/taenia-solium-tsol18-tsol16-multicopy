#!/usr/bin/env python3
"""Identify mitochondrial contigs in a genome assembly (standard library only).

Cestode mitochondrial genes use the flatworm mitochondrial code (NCBI table 9: TGA=Trp,
AGA/AGG=Ser, AAA=Asn); the nuclear search uses table 1, so mito contigs would be mis-translated
(spurious stops/frameshifts). They are therefore identified here and flagged (`mito_contig`) /
excluded downstream rather than searched with the wrong code.

A contig is called mitochondrial if >= --min-containment of its sampled 25-mers (both strands)
occur in the mitochondrial reference (e.g. T. solium NC_004022.1), or its FASTA header matches
--header-regex. Contigs with a smaller but non-trivial k-mer match (possible NUMTs / chimeras)
are reported with is_mito=0 and a non-zero n_kmer_hits for manual review.

  identify_mito_contigs.py genome.fna[.gz] NC_004022.1.fasta > mito_contigs.tsv
  awk -F'\\t' 'NR>1 && $6==1 {print $1}' mito_contigs.tsv > mito_contigs.txt   # -> hsp_to_loci.py --mito-contigs
"""
from __future__ import annotations

import argparse
import gzip
import re
import sys

COMP = str.maketrans("ACGTacgt", "TGCAtgca")


def fasta(path):
    op = gzip.open if path.endswith(".gz") else open
    name, hdr, buf = None, None, []
    with op(path, "rt") as fh:
        for line in fh:
            if line.startswith(">"):
                if name is not None:
                    yield name, hdr, "".join(buf).upper()
                hdr = line[1:].rstrip("\n")
                name = hdr.split()[0]
                buf = []
            else:
                buf.append(line.strip())
    if name is not None:
        yield name, hdr, "".join(buf).upper()


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("genome")
    ap.add_argument("mito_reference")
    ap.add_argument("-k", type=int, default=25)
    ap.add_argument("--step", type=int, default=7, help="sample every N-th k-mer of the contigs")
    ap.add_argument("--min-containment", type=float, default=0.5)
    ap.add_argument("--header-regex", default=r"mitochondri|\bmtDNA\b|\bchrM\b")
    a = ap.parse_args()
    k = a.k
    ref = set()
    for _, _, s in fasta(a.mito_reference):
        circ = s + s[:k - 1]  # circular genome
        for seq in (circ, circ.translate(COMP)[::-1]):
            ref.update(seq[i:i + k] for i in range(len(seq) - k + 1))
    rx = re.compile(a.header_regex, re.I) if a.header_regex else None
    out = sys.stdout
    out.write("contig\tlength\tn_kmers_sampled\tn_kmer_hits\tcontainment\tis_mito\theader_match\n")
    for name, hdr, s in fasta(a.genome):
        n = hits = 0
        for i in range(0, len(s) - k + 1, a.step):
            n += 1
            hits += s[i:i + k] in ref
        cont = hits / n if n else 0.0
        hm = bool(rx and rx.search(hdr))
        is_mito = int(cont >= a.min_containment or hm)
        if hits or hm:
            out.write(f"{name}\t{len(s)}\t{n}\t{hits}\t{cont:.4f}\t{is_mito}\t{int(hm)}\n")


if __name__ == "__main__":
    main()
