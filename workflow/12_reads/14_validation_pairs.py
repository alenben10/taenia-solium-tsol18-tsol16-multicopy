#!/usr/bin/env python
"""14_validation_pairs.py - choose assembled near-identical duplicated segment pairs for the in-silico
collapse spike-in, and build the masked reference (agent B).

1. Self-alignment of the reference with repeat-annotated bases (WBPS repeatmasker/dust/trf) hard-masked:
     minimap2 -t 1 -c -x asm20 -DP --dual=no masked.fa masked.fa
2. Candidate pairs: both copies >= 1 kb aligned, alignment identity = matches / alignment-block length
   (PAF col10/col11), copies on different contigs or >= 5 kb apart, neither copy overlapping another
   alignment (>= 80 % identity, >= 300 bp) => exactly two assembled copies; not mitochondrial,
   mito-like or rDNA. Pairs are binned by identity and up to PER_BIN per bin are taken (longest first,
   one pair per contig). Duplicated BUSCO (odb10) genes are added as their own category, and pairs of
   assembled OAF/oncA-like loci if any qualify.
3. Masked reference: copy B of every pair replaced by N (data/reads/targets/spikein/ref_masked.fa) and
   indexed with bwa-mem2 (1 thread).
Outputs: data/reads/targets/spikein/{pairs.tsv, regions.bed, ref_masked.fa(+index)},
         results/read_based/spikein_pairs.tsv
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
SP = dc.TGT / "spikein"
BINS = [(0.86, 0.92), (0.92, 0.95), (0.95, 0.97), (0.97, 0.985), (0.985, 0.995), (0.995, 1.0001)]
PER_BIN = 4
MINLEN = 1000


def log(*a):
    print(time.strftime("%H:%M:%S"), *a, file=sys.stderr, flush=True)


def write_fa(path, codes, fai, mask=None):
    tr = bytes.maketrans(b"\x00\x01\x02\x03\x04", b"NACGT")
    with open(path, "w") as fh:
        for c, o, L in zip(fai.contig, fai.offset, fai.length):
            s = codes[o:o + L].copy()
            if mask is not None:
                s[mask[o:o + L]] = 0
            seq = s.tobytes().translate(tr).decode()
            fh.write(f">{c}\n")
            for i in range(0, L, 80):
                fh.write(seq[i:i + 80] + "\n")


def main():
    SP.mkdir(parents=True, exist_ok=True)
    T = pd.read_csv(dc.RES / "targets.tsv", sep="\t", low_memory=False)
    codes, fai = dc.load_concat(dc.REF)
    off = dict(zip(fai.contig, fai.offset))
    clen = dict(zip(fai.contig, fai.length))
    rep = np.load(dc.TGT / "repeat_mask.npy")
    paf = SP / "self_asm20.paf"
    if not paf.exists():
        mfa = SP / "ref_repeatmasked.fa"
        write_fa(mfa, codes, fai, mask=rep)
        t0 = time.time()
        with open(str(paf) + ".tmp", "w") as fh:
            subprocess.run(["nice", "-n", "10", str(dc.ENVBIN / "minimap2"), "-t", "1", "-c", "-x", "asm20", "-DP",
                            "--dual=no", str(mfa), str(mfa)], stdout=fh, stderr=open(SP / "self_asm20.log", "w"), check=True)
        Path(str(paf) + ".tmp").rename(paf)
        log(f"self-alignment {time.time()-t0:.0f}s")
        mfa.unlink()
    cols = ["q", "ql", "qs", "qe", "strand", "t", "tl", "ts", "te", "match", "blen", "mapq"]
    P = pd.read_csv(paf, sep="\t", header=None, usecols=range(12), names=cols)
    P = P[~((P.q == P.t) & (P.qs == P.ts))]
    P["ident"] = P.match / P.blen
    log(f"{len(P):,} self-alignment records")
    excl = set(T[T["class"].isin(["mito", "mito_like_wbps", "rDNA", "rRNA_like_other"])].contig)
    # interval index of all >= 80 % / >= 300 bp alignments, both sides
    strong = P[(P.ident >= 0.8) & (P.blen >= 300)]
    iv = {}
    for k, r in enumerate(strong.itertuples()):
        iv.setdefault(r.q, []).append((r.qs, r.qe, k))
        iv.setdefault(r.t, []).append((r.ts, r.te, k))

    def n_other(c, a, b, k):
        return sum(1 for x, y, kk in iv.get(c, ()) if kk != k and x < b and a < y and min(b, y) - max(a, x) > 100)

    fam = T[T["class"].isin(["OAF_modelled", "OAF_orf_fragment", "oncA_like"]) & (T.feature_type == "gene_span")]

    def fam_ovl(c, a, b):
        f = fam[(fam.contig == c) & (fam.start0 < b) & (fam.end > a)]
        return ",".join(f.parent.astype(str))

    cand = []
    for k, r in enumerate(strong.itertuples()):
        if r.qe - r.qs < MINLEN or r.te - r.ts < MINLEN or r.q in excl or r.t in excl:
            continue
        if r.q == r.t and not (r.qe + 5000 < r.ts or r.te + 5000 < r.qs):
            continue
        if n_other(r.q, r.qs, r.qe, k) or n_other(r.t, r.ts, r.te, k):
            continue
        ra = rep[off[r.q] + r.qs: off[r.q] + r.qe].mean()
        rb = rep[off[r.t] + r.ts: off[r.t] + r.te].mean()
        cand.append(dict(a_contig=r.q, a_start0=r.qs, a_end=r.qe, b_contig=r.t, b_start0=r.ts, b_end=r.te,
                         strand=r.strand, identity=r.ident, aln_block=r.blen, a_repeat_frac=ra, b_repeat_frac=rb,
                         family_a=fam_ovl(r.q, r.qs, r.qe), family_b=fam_ovl(r.t, r.ts, r.te)))
    C = pd.DataFrame(cand)
    log(f"{len(C)} clean two-copy candidates >= {MINLEN} bp")
    C.to_csv(SP / "candidates.tsv", sep="\t", index=False)
    chosen, used = [], set()
    for lo, hi in BINS:
        sub = C[(C.identity >= lo) & (C.identity < hi)].sort_values("aln_block", ascending=False)
        n = 0
        for r in sub.itertuples():
            if r.a_contig in used or r.b_contig in used:
                continue
            chosen.append(dict(r._asdict(), category=f"segdup_id_{lo:.3f}-{min(hi,1):.3f}"))
            used |= {r.a_contig, r.b_contig}
            n += 1
            if n >= PER_BIN:
                break
    famc = C[(C.family_a != "") | (C.family_b != "")]
    for r in famc.itertuples():
        if r.a_contig in used or r.b_contig in used:
            continue
        chosen.append(dict(r._asdict(), category="family_locus_pair"))
        used |= {r.a_contig, r.b_contig}
    # duplicated BUSCO genes (odb10): pair the two copies of each gene; identity from the self-alignment
    db = T[(T["class"] == "busco10_duplicated") & (T.feature_type == "gene_span")]
    for g, grp in db.groupby("parent"):
        if len(grp) != 2:
            continue
        a, b = grp.iloc[0], grp.iloc[1]
        if a.contig in used or b.contig in used:
            continue
        hit = P[(((P.q == a.contig) & (P.t == b.contig)) | ((P.q == b.contig) & (P.t == a.contig)))]
        if len(hit):
            h = hit.sort_values("blen", ascending=False).iloc[0]
            ident, blen = h.ident, h.blen
            if h.q == a.contig:
                aa, bb = (h.qs, h.qe), (h.ts, h.te)
            else:
                aa, bb = (h.ts, h.te), (h.qs, h.qe)
            # restrict to the aligned part overlapping the genes
            A0, A1 = max(int(a.start0), aa[0]), min(int(a.end), aa[1])
            B0, B1 = max(int(b.start0), bb[0]), min(int(b.end), bb[1])
            if A1 - A0 < 300 or B1 - B0 < 300:
                A0, A1, B0, B1 = int(a.start0), int(a.end), int(b.start0), int(b.end)
        else:
            ident, blen = np.nan, 0
            A0, A1, B0, B1 = int(a.start0), int(a.end), int(b.start0), int(b.end)
        chosen.append(dict(a_contig=a.contig, a_start0=A0, a_end=A1, b_contig=b.contig, b_start0=B0, b_end=B1,
                           strand="", identity=ident, aln_block=blen, a_repeat_frac=np.nan, b_repeat_frac=np.nan,
                           family_a="", family_b="", category=f"busco10_duplicated:{g}"))
        used |= {a.contig, b.contig}
    S = pd.DataFrame(chosen)
    S.insert(0, "pair_id", [f"P{i+1:02d}" for i in range(len(S))])
    S = S.drop(columns=[c for c in ("Index",) if c in S])
    S.to_csv(SP / "pairs.tsv", sep="\t", index=False)
    S.to_csv(dc.RES / "spikein_pairs.tsv", sep="\t", index=False, float_format="%.4f")
    with open(SP / "regions.bed", "w") as fh:
        for r in S.itertuples():
            fh.write(f"{r.a_contig}\t{r.a_start0}\t{r.a_end}\t{r.pair_id}_A\n")
            fh.write(f"{r.b_contig}\t{r.b_start0}\t{r.b_end}\t{r.pair_id}_B\n")
    with open(SP / "regions_A.bed", "w") as fh:
        for r in S.itertuples():
            fh.write(f"{r.a_contig}\t{r.a_start0}\t{r.a_end}\t{r.pair_id}_A\n")
    log(S[["pair_id", "category", "identity", "aln_block"]].to_string())
    # masked reference
    mask = np.zeros(len(codes), dtype=bool)
    for r in S.itertuples():
        mask[off[r.b_contig] + int(r.b_start0): off[r.b_contig] + int(r.b_end)] = True
    mref = SP / "ref_masked.fa"
    write_fa(mref, codes, fai, mask=mask)
    t0 = time.time()
    subprocess.run(["nice", "-n", "10", str(dc.ENVBIN / "bwa-mem2"), "index", str(mref)], check=True,
                   stdout=open(SP / "bwa_index.log", "w"), stderr=subprocess.STDOUT)
    subprocess.run([str(dc.ENVBIN / "samtools"), "faidx", str(mref)], check=True)
    (SP / "INDEX.done").touch()
    log(f"masked reference indexed in {time.time()-t0:.0f}s; {mask.sum():,} bases masked")


if __name__ == "__main__":
    main()
