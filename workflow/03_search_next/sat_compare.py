#!/usr/bin/env python3
"""Compare the uncapped re-search of sampled ORFs with the production pass-1 (and pass-2) ORF-level alignments.

  sat_compare.py --sample sample.tsv --batches DIR --pass1-aln D/aln/pass1_orf [--pass2-aln D/aln/pass2_orf]
                 --lost-db OUT/lost_orf --out-orf OUT/per_orf.tsv
  sat_compare.py --list-lost-orfs per_orf.tsv          (print ORF keys with >= 1 lost HSP)

Per ORF: n_uncapped, n_pass1, pass1_rows_not_reproduced (pass-1 rows absent from the uncapped result,
compared as full text lines; must be 0 -- same binary, same DB, same parameters), n_lost (uncapped HSPs
absent from pass 1, matched on target + qstart,qend,tstart,tend). Lost HSPs are written to
<out-orf dir>/lost_hsps_orf.tsv and to an MMseqs alignment DB (--lost-db) for offsetalignment.
For ORFs of the 'saturated' control stratum the comparison with pass 2 (if given) is also reported.
"""
import argparse
import glob
import os
import re
import struct
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from mmdb import MMseqsDB, parse_aln, hsp_key  # noqa: E402


def alnlen_from_cigar(c):
    return sum(int(n) for n, op in re.findall(r"(\d+)([MID])", c))


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--sample")
    ap.add_argument("--batches")
    ap.add_argument("--pass1-aln")
    ap.add_argument("--pass2-aln", default="")
    ap.add_argument("--lost-db")
    ap.add_argument("--out-orf")
    ap.add_argument("--list-lost-orfs", default="")
    a = ap.parse_args()
    if a.list_lost_orfs:
        with open(a.list_lost_orfs) as fh:
            h = fh.readline().rstrip("\n").split("\t")
            for line in fh:
                f = dict(zip(h, line.rstrip("\n").split("\t")))
                if int(f["n_lost"]) > 0:
                    print(f["orf_key"])
        return
    sample = {}
    with open(a.sample) as fh:
        h = fh.readline().rstrip("\n").split("\t")
        for line in fh:
            f = dict(zip(h, line.rstrip("\n").split("\t")))
            sample[int(f["orf_key"])] = f
    # uncapped results of finished batches
    unc = {}
    for ok in sorted(glob.glob(os.path.join(a.batches, "b_*.ok"))):
        b = ok[:-3]
        keys = [int(l) for l in open(b + ".keys") if l.strip()]
        db = MMseqsDB(b + ".aln", keys)
        for k in keys:
            unc[k] = db.lines(k)
        db.close()
    keys = sorted(unc)
    p1 = MMseqsDB(a.pass1_aln, keys)
    p2 = MMseqsDB(a.pass2_aln, keys) if a.pass2_aln and os.path.exists(a.pass2_aln + ".index") else None
    outdir = os.path.dirname(os.path.abspath(a.out_orf))
    lost_rows, lost_db = [], {}
    tot = {"orfs": 0, "not_repr": 0, "lost": 0}
    with open(a.out_orf + ".tmp", "w") as fo:
        fo.write("orf_key\tstratum\tweight\tn_uncapped\tn_pass1\tpass1_rows_not_reproduced\tpass1_hsps_not_reproduced\t"
                 "n_pass2\tpass2_rows_not_in_uncapped\tuncapped_rows_not_in_pass2\tn_lost\n")
        for k in keys:
            s = sample[k]
            U = unc[k]
            P = p1.lines(k)
            su, sp = set(U), set(P)
            ukeys = {hsp_key(parse_aln(l)) for l in U}
            pkeys = {hsp_key(parse_aln(l)) for l in P}
            lost = [l for l in U if hsp_key(parse_aln(l)) not in pkeys]
            n2 = d2a = d2b = ""
            if p2 is not None and k in p2.idx:
                P2 = p2.lines(k)
                n2, d2a, d2b = len(P2), len(set(P2) - su), len(su - set(P2))
            fo.write(f"{k}\t{s['stratum']}\t{s['weight']}\t{len(U)}\t{len(P)}\t{len(sp - su)}\t{len(pkeys - ukeys)}\t"
                     f"{n2}\t{d2a}\t{d2b}\t{len(lost)}\n")
            tot["orfs"] += 1
            tot["not_repr"] += len(sp - su)
            tot["lost"] += len(lost)
            if lost:
                lost_db[k] = lost
                for l in lost:
                    r = parse_aln(l)
                    lost_rows.append((k, s["stratum"], s["weight"], r, alnlen_from_cigar(r["cigar"])))
    os.replace(a.out_orf + ".tmp", a.out_orf)
    with open(os.path.join(outdir, "lost_hsps_orf.tsv"), "w") as fh:
        fh.write("orf_key\tstratum\tweight\ttarget_key\tbits\tseqid\tevalue\tqstart\tqend\tqlen\ttstart\ttend\ttlen\talnlen\tcigar\n")
        for k, st, w, r, al in lost_rows:
            fh.write(f"{k}\t{st}\t{w}\t{r['target']}\t{r['bits']}\t{r['seqid']}\t{r['evalue']:.4g}\t{r['qstart']}\t{r['qend']}\t"
                     f"{r['qlen']}\t{r['tstart']}\t{r['tend']}\t{r['tlen']}\t{al}\t{r['cigar']}\n")
    # lost alignments as an MMseqs alignment DB (dbtype 5) for offsetalignment/convertalis
    with open(a.lost_db, "wb") as fd, open(a.lost_db + ".index", "w") as fi:
        off = 0
        for k in sorted(lost_db):
            payload = ("\n".join(lost_db[k]) + "\n").encode() + b"\0"
            fd.write(payload)
            fi.write(f"{k}\t{off}\t{len(payload)}\n")
            off += len(payload)
    with open(a.lost_db + ".dbtype", "wb") as fh:
        fh.write(struct.pack("<i", 5))
    print(f"compared {tot['orfs']} ORFs; pass-1 rows not reproduced: {tot['not_repr']}; lost HSPs: {tot['lost']} "
          f"in {len(lost_db)} ORFs")


if __name__ == "__main__":
    main()
