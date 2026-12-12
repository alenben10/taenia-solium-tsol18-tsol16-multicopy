#!/usr/bin/env python3
"""Write an MMseqs2 prefilter-result DB in which EVERY query lists EVERY target (truly uncapped).

    make_full_pref.py <query_keys.txt> <target_db_prefix> <out_prefix>

Each query entry is the same block of lines 'target_key<TAB>0<TAB>0\\n' for all keys in
<target_db_prefix>.index (in index order), terminated by NUL. Given to `mmseqs align` with the
production ALN_ARGS (--max-accept/--max-rejected unlimited, full Smith-Waterman, -e 1e-3), the
result is the complete set of alignments with E <= 1e-3 against the whole library, independent of
any prefilter ranking. `align` does not use the prefilter score/diagonal in this mode (verified by
reproducing the production pass-1 records of test ORFs exactly; see saturation_uncapped_check.sh).
"""
import struct
import sys


def main():
    keys_file, tdb, out = sys.argv[1:4]
    qkeys = [int(l.split()[0]) for l in open(keys_file) if l.strip()]
    tkeys = [l.split("\t", 1)[0] for l in open(tdb + ".index")]
    block = ("".join(f"{t}\t0\t0\n" for t in tkeys)).encode() + b"\0"
    n = len(block)
    with open(out, "wb") as fd, open(out + ".index", "w") as fi:
        off = 0
        for q in sorted(qkeys):
            fd.write(block)
            fi.write(f"{q}\t{off}\t{n}\n")
            off += n
    with open(out + ".dbtype", "wb") as fh:
        fh.write(struct.pack("<i", 7))  # Parameters::DBTYPE_PREFILTER_RES
    print(f"{len(qkeys)} queries x {len(tkeys)} targets -> {out} ({off/1e6:.1f} MB)", file=sys.stderr)


if __name__ == "__main__":
    main()
