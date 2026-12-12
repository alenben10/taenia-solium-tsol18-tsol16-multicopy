#!/usr/bin/env python
"""15_sim_mappability.py - simulated-read mappability for the family/oncA-like loci (agent B).

Complements the exact-k-mer uniqueness of 10_targets.py (which ignores near-identical copies that
differ by a few mismatches): error-free reads of 74 and 100 bp are tiled every 2 bp (alternating
strand) over every OAF / oncA-like locus +-2 kb, the array windows and the contigs carrying the named
antigens, and mapped single-end with the same mapper as the real data (bwa-mem2 mem, default
scoring, 1 thread) to data/reads/ref/tsol_wbps_mt.fa. For each target (family/oncA-like targets of
targets.tsv) we report, over the simulated reads whose START lies in the target:
  sim{k}_correct_q20 : fraction placed at the true origin (+-5 bp) with MAPQ >= 20
  sim{k}_mapq0       : fraction with MAPQ 0 (multi-mapped)
  sim{k}_misplaced   : fraction placed elsewhere (any MAPQ)
Single-end, error-free reads give an optimistic upper bound for real paired 74-100 bp reads with
errors, except that mate rescue of real pairs can place some reads that single-end reads cannot.
Output: results/read_based/sim_mappability_family.tsv
"""
from __future__ import annotations

import importlib.util
import subprocess
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd

_spec = importlib.util.spec_from_file_location("dc", Path(__file__).with_name("19_depth_common.py"))
dc = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(dc)
STEP = 2
OUT = dc.TGT / "sim_mappability"


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    T = pd.read_csv(dc.RES / "targets.tsv", sep="\t", low_memory=False)
    codes, fai = dc.load_concat(dc.REF)
    off = dict(zip(fai.contig, fai.offset))
    clen = dict(zip(fai.contig, fai.length))
    fam_cls = ["OAF_modelled", "OAF_orf_fragment", "oncA_like"]
    reg = T[(T["class"].isin(fam_cls) & (T.feature_type == "gene_span")) | T["class"].isin(["array_window", "antigen_contig"])]
    iv = {}
    for c, a, b in zip(reg.contig, reg.start0, reg.end):
        iv.setdefault(c, []).append((max(0, int(a) - 2000), min(clen[c], int(b) + 2000)))
    tr = bytes.maketrans(b"\x00\x01\x02\x03\x04", b"NACGT")
    comp = bytes.maketrans(b"ACGTN", b"TGCAN")
    res = {}
    for k in (74, 100):
        fq = OUT / f"sim_k{k}.fq"
        bam = OUT / f"sim_k{k}.tsv"
        if not bam.exists():
            n = 0
            with open(fq, "w") as fh:
                for c, lst in iv.items():
                    for a, b in dc.merge_blocks(lst):
                        for p in range(a, b - k + 1, STEP):
                            s = codes[off[c] + p: off[c] + p + k].tobytes().translate(tr)
                            if b"N" in s:
                                continue
                            strand = "+" if (p // STEP) % 2 == 0 else "-"
                            if strand == "-":
                                s = s.translate(comp)[::-1]
                            fh.write(f"@{c}:{p}:{strand}\n{s.decode()}\n+\n{'I' * k}\n")
                            n += 1
            t0 = time.time()
            # keep only name, flag, contig, pos, mapq
            cmd = (f"nice -n 10 {dc.ENVBIN}/bwa-mem2 mem -t 1 {dc.REF} {fq} 2> {OUT}/bwa_k{k}.log | "
                   f"{dc.ENVBIN}/samtools view -F 0x900 - | cut -f1-5 > {bam}.tmp && mv {bam}.tmp {bam}")
            subprocess.run(cmd, shell=True, check=True)
            print(f"k={k}: {n} reads mapped in {time.time()-t0:.0f}s", file=sys.stderr)
            fq.unlink()
        d = pd.read_csv(bam, sep="\t", header=None, names=["name", "flag", "rc", "pos", "mapq"])
        nm = d.name.str.split(":", expand=True)
        d["oc"] = nm[0]
        d["op"] = nm[1].astype(int)
        d["correct"] = (d.rc == d.oc) & ((d.pos - 1 - d.op).abs() <= 5)
        d["mapped"] = (d.flag & 4) == 0
        res[k] = d
    rows = []
    tt = T[T["class"].isin(fam_cls + ["array_window", "antigen_contig"])]
    for r in tt.itertuples():
        rec = dict(target_id=r.target_id)
        bl = dc.str_to_blocks(r.blocks) if isinstance(r.blocks, str) else []
        for k, d in res.items():
            sub = d[d.oc == r.contig]
            m = np.zeros(len(sub), bool)
            for a, b in bl:
                m |= (sub.op.values >= a - k // 2) & (sub.op.values < b - k // 2)  # read centre in block
            s = sub[m]
            rec[f"sim{k}_n"] = len(s)
            if len(s):
                rec[f"sim{k}_correct_q20"] = float((s.correct & (s.mapq >= 20)).mean())
                rec[f"sim{k}_mapq0"] = float((s.mapped & (s.mapq == 0)).mean())
                rec[f"sim{k}_misplaced"] = float((s.mapped & ~s.correct).mean())
        rows.append(rec)
    pd.DataFrame(rows).to_csv(dc.RES / "sim_mappability_family.tsv", sep="\t", index=False, float_format="%.4f")


if __name__ == "__main__":
    main()
