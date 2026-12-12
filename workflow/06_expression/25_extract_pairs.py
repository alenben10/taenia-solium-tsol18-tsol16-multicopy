#!/usr/bin/env python3
"""Brief B, helper of step 25: extract both mates of the read pairs named in NAMES from the raw gzipped FASTQs.

Single-threaded (Python gzip).  Reads only the first NREC records of each mate (NREC = 0: all records), i.e. the
same input as pass 1.  Read ID = first word of the header without a trailing /1 or /2 (as HISAT2 reports it).
Mates are written in FASTQ order, so the two outputs stay paired; the script verifies that the IDs of both
mates agree record by record and that every name was found exactly once in each mate file.
Usage: python3 -I 25_extract_pairs.py NAMES NREC R1.fastq.gz R2.fastq.gz OUT1.fq OUT2.fq
Prints a small TSV (names, mate1, mate2) to stdout; exits non-zero on any mismatch.
"""
import gzip, sys

names_f, nrec, r1, r2, o1, o2 = sys.argv[1], int(sys.argv[2]), *sys.argv[3:7]
names = set(l.strip() for l in open(names_f) if l.strip())


def rid(h):
    w = h[1:].split(None, 1)[0]
    return w[:-2] if w.endswith(("/1", "/2")) else w


def scan(fin, fout):
    got = []
    with gzip.open(fin, "rt") as f, open(fout, "w") as out:
        n = 0
        while True:
            h = f.readline()
            if not h:
                break
            s, p, q = f.readline(), f.readline(), f.readline()
            n += 1
            i = rid(h)
            if i in names:
                out.write(h + s + p + q); got.append(i)
            if nrec and n >= nrec:
                break
    return got


g1 = scan(r1, o1); g2 = scan(r2, o2)
print(f"names\t{len(names)}\nmate1\t{len(g1)}\nmate2\t{len(g2)}")
if not (g1 == g2 and len(g1) == len(set(g1)) == len(names)):
    sys.exit("extraction mismatch")
