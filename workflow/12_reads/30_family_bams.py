#!/usr/bin/env python
"""30: permanent family BAMs (agent C2).

For each of the 7 runs, extract ALL alignments (duplicates, MAPQ 0, supplementary; flags unchanged)
overlapping the family regions: every contig carrying an OAF locus (all 71 tsol_wbps rows of
family_loci.tsv) or an oncA-like gene (union of the current list and the depth-target list, 20 genes):
whole contig if <= 100 kb, else locus +- 10 kb.  `samtools view -M -L` (multi-region iterator: a read
overlapping two regions is written once).  Mates are kept when they overlap a region themselves
(their own record is then selected); mates elsewhere are not fetched (flags/mate fields unchanged).

Outputs: data/reads/bam_family/<RUN>.family.bam(.bai), data/reads/bam_family/family_regions.bed,
manifests/reads_family_bams.tsv.  Run: nice -n 10 python -I workflow/12_reads/30_family_bams.py
"""
import hashlib
import importlib.util
import subprocess
import sys
import time
from pathlib import Path

_s = importlib.util.spec_from_file_location("fc", Path(__file__).with_name("39_family_common.py"))
fc = importlib.util.module_from_spec(_s)
_s.loader.exec_module(fc)

SAM = f"{fc.ENVBIN}/samtools"


def md5(p):
    h = hashlib.md5()
    with open(p, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def main():
    fc.FAMBAMDIR.mkdir(parents=True, exist_ok=True)
    L = fc.all_loci()
    lens = fc.fai_lengths()
    iv = []
    for r in L.itertuples():
        cl = lens[r.contig]
        if cl <= 100_000:
            iv.append((r.contig, 0, cl, r.locus))
        else:
            iv.append((r.contig, max(0, r.start - 1 - 10_000), min(cl, r.end + 10_000), r.locus))
    iv.sort()
    merged = []
    for c, s, e, n in iv:
        if merged and merged[-1][0] == c and s <= merged[-1][2]:
            merged[-1][2] = max(merged[-1][2], e)
            merged[-1][3].add(n)
        else:
            merged.append([c, s, e, {n}])
    bed = fc.FAMBAMDIR / "family_regions.bed"
    with open(bed, "w") as fh:
        for c, s, e, n in merged:
            mode = "whole_contig" if (s == 0 and e == lens[c]) else "locus_pm10kb"
            fh.write(f"{c}\t{s}\t{e}\t{','.join(sorted(n))}|{mode}\n")
    tot = sum(e - s for c, s, e, n in merged)
    print(f"{len(merged)} regions, {tot} bp, {len(L)} loci", flush=True)

    rows = []
    for run in fc.RUNS:
        t0 = time.time()
        src = fc.BAMDIR / f"{run}.bam"
        out = fc.FAMBAMDIR / f"{run}.family.bam"
        subprocess.run(["nice", "-n", "10", SAM, "view", "-@", "0", "-b", "-M", "-L", str(bed),
                        "-o", str(out), str(src)], check=True)
        subprocess.run(["nice", "-n", "10", SAM, "index", str(out)], check=True)
        subprocess.run([SAM, "quickcheck", str(out)], check=True)
        n = int(subprocess.run([SAM, "view", "-c", str(out)], capture_output=True, text=True,
                               check=True).stdout.strip())
        # cross-check: same count directly from the source BAM over the same regions
        n_src = int(subprocess.run([SAM, "view", "-c", "-M", "-L", str(bed), str(src)], capture_output=True,
                                   text=True, check=True).stdout.strip())
        ndup = int(subprocess.run([SAM, "view", "-c", "-f", "1024", str(out)], capture_output=True, text=True,
                                  check=True).stdout.strip())
        nq0 = int(subprocess.run([SAM, "view", "-c", "-e", "mapq==0", "-F", "4", str(out)], capture_output=True,
                                 text=True, check=True).stdout.strip())
        if n != n_src:
            sys.exit(f"count mismatch {run}: {n} vs {n_src}")
        rows.append(dict(run=run, label=fc.RUN_LABEL[run], path=str(out.relative_to(fc.ROOT)),
                         size_bytes=out.stat().st_size, md5=md5(out),
                         bai_md5=md5(str(out) + ".bai"), n_alignments=n, n_alignments_source_check=n_src,
                         n_duplicate_flagged=ndup, n_mapq0_mapped=nq0,
                         source_bam=str(src.relative_to(fc.ROOT)),
                         regions_file=str(bed.relative_to(fc.ROOT)), regions_n=len(merged), regions_bp=tot,
                         command=f"samtools view -b -M -L {bed.relative_to(fc.ROOT)} {src.relative_to(fc.ROOT)}",
                         seconds=round(time.time() - t0, 1)))
        print(rows[-1], flush=True)
    import pandas as pd
    man = fc.ROOT / "manifests/reads_family_bams.tsv"
    pd.DataFrame(rows).to_csv(man, sep="\t", index=False)
    print("wrote", man)


if __name__ == "__main__":
    main()
