#!/usr/bin/env python
"""74: mapping-based check of the named-type loci (round 2, S2-06 / S1-16): bait regions (stage 'regions', run by 73
before mapping) and depth ratios target / BUSCO baseline from the baited whole-genome BAMs (stage 'depth').

regions  Bait reference for one species = union of
           (i)  every OAF locus with a named type (18K, 16K, 45W_d1/d2, Tso31_d1/d2; locus_membership_r1) +- 20 kb,
                every 18K unit / flank hit (r2_xsp_18K_unit_hits.tsv; T. multiceps: the unit table, LG5:18.09-18.28 Mb
                with arms, J segments and spacer) +- 20 kb;
           (ii) 300 compleasm 'Single' BUSCO genes (random, seed 20261212, among genes with >= 100 assembly-unique CDS
                25-mers in 70/72 and not within 50 kb of a family locus), gene span (first-last CDS base) +- 2 kb.
         The SAME rule (any read pair with one minimap2 -x sr hit to the bait) applies to both, then all baited pairs
         are mapped to the WHOLE assembly (73), so the baseline and the targets are treated identically.
         Outputs: data/reads_xspecies/<sp>/bait/{bait_regions.bed, bait.fa, depth_targets.tsv, depth_blocks.bed}
depth    samtools bedcov (-G default: unmapped, secondary, QC-fail, duplicates excluded; -j: deletions not counted) at
         MAPQ >= 0 and >= 20 over each depth target's blocks (BUSCO: CDS blocks; loci: span and CDS; 18K: each unit copy,
         J segments, spacer, flank).  mean depth = summed depth / bases.  baseline = median of the 300 BUSCO genes'
         mean CDS depth (same MAPQ class); ratio = target / baseline; null = per-gene ratios 2.5-97.5 % (also 5-95 %).
         Per run and for the pooled runs of a species (bedcov sums of the run BAMs / sum of baselines).
         Also: heterozygous-site signal at the 300 BUSCO CDS (MAPQ >= 20, base quality >= 20, duplicates excluded;
         sites with depth >= 20; minor allele = second most frequent base; 'het-like' = minor count >= 3 and
         fraction >= 0.2) -> sites per kb and the distribution of minor-allele fractions (10 % bins).
         Outputs: results/read_based/r2_xsp_named_type_depth.tsv (per target), r2_xsp_depth_qc.tsv (baseline, null,
         het signal per run), data/reads_xspecies/<sp>/bam/<RUN>.depth_targets.tsv
Command (repo root): nice -n 10 python workflow/12_reads/74_xsp_depth_named.py regions <sp>
                     nice -n 10 python workflow/12_reads/74_xsp_depth_named.py depth <sp> [<sp> ...]
"""
from __future__ import annotations

import argparse
import importlib.util
import io
import random
import subprocess
import sys
from collections import Counter
from pathlib import Path

import numpy as np
import pandas as pd
import pysam

_s = importlib.util.spec_from_file_location("cn", Path(__file__).with_name("79_xsp_cn_common.py"))
cn = importlib.util.module_from_spec(_s)
_s.loader.exec_module(cn)

PAD_NAMED = 20000
PAD_BUSCO = 2000
N_BUSCO = 300
OUT = cn.RES / "r2_xsp_named_type_depth.tsv"
OUT_QC = cn.RES / "r2_xsp_depth_qc.tsv"


def log(*a):
    print("[74]", *a, file=sys.stderr, flush=True)


def bdir(sp):
    p = cn.wdir(sp) / "bait"
    p.mkdir(parents=True, exist_ok=True)
    return p


def merge(iv):
    out = []
    for c, a, e in sorted(iv):
        if out and out[-1][0] == c and a <= out[-1][2] + 1:
            out[-1] = (c, out[-1][1], max(out[-1][2], e))
        else:
            out.append((c, a, e))
    return out


def regions(sp):
    cfg = cn.SPECIES[sp]
    fa = pysam.FastaFile(str(cfg["fa"]))
    clen = {c: fa.get_reference_length(c) for c in fa.references}
    K = cn.kdir(sp)
    T = pd.read_csv(K / "targets.tsv", sep="\t", keep_default_na=False, na_values=["", "NA", "<NA>"])
    KM = pd.read_csv(K / "kmers.tsv.gz", sep="\t")
    asm = pd.read_csv(K / "asm.counts", sep=" ", header=None, names=["kmer", "n"])
    uniq = set(asm.kmer[asm.n == 1])
    bus_unique = KM[KM.target_id.str.startswith("BUSCO|")]
    bus_unique = bus_unique[bus_unique.kmer.isin(uniq)].groupby("target_id").size()
    named = T[(T.named_type.isin(cn.NAMED)) & (T.feature.isin(["span", "unit", "segment"]))]
    iv = []
    for _, r in named.iterrows():
        bl = cn.parse_blocks(r.blocks)
        iv.append((r.contig, max(1, bl[0][0] - PAD_NAMED), min(clen[r.contig], bl[-1][1] + PAD_NAMED)))
    if sp == "tmul":
        iv.append(("LG5", 18090001, 18280000))
    fam = T[T.target_class.isin(["OAF_member", "oncA_like"])]
    famiv = [(r.contig, cn.parse_blocks(r.blocks)[0][0], cn.parse_blocks(r.blocks)[-1][1]) for _, r in fam.iterrows()]
    B = T[(T.target_class == "busco_cds")].copy()
    B["n_unique"] = B.target_id.map(bus_unique).fillna(0).astype(int)
    B = B[B.n_unique >= 100]
    ok = []
    for _, r in B.iterrows():
        bl = cn.parse_blocks(r.blocks)
        s, e = bl[0][0], bl[-1][1]
        if any(c == r.contig and a - 50000 <= e and s <= b + 50000 for c, a, b in famiv):
            continue
        ok.append(r.target_id)
    rng = random.Random(cn.SEED)
    rng.shuffle(ok)
    chosen = set(ok[:N_BUSCO])
    B = B[B.target_id.isin(chosen)]
    for _, r in B.iterrows():
        bl = cn.parse_blocks(r.blocks)
        iv.append((r.contig, max(1, bl[0][0] - PAD_BUSCO), min(clen[r.contig], bl[-1][1] + PAD_BUSCO)))
    iv = merge(iv)
    D = bdir(sp)
    with open(D / "bait_regions.bed", "w") as fh:
        for c, a, e in iv:
            fh.write(f"{c}\t{a - 1}\t{e}\n")
    with open(D / "bait.fa", "w") as fh:
        for c, a, e in iv:
            fh.write(f">{c}:{a}-{e}\n{fa.fetch(c, a - 1, e)}\n")
    # depth targets
    dt = []
    for _, r in B.iterrows():
        dt.append(dict(target_id=r.target_id, target_class="busco_cds", feature="CDS", named_type="", locus=r.locus,
                       contig=r.contig, blocks=r.blocks, at_scaffold_end=r.at_scaffold_end, note=""))
    for _, r in T[(T.named_type.isin(cn.NAMED))].iterrows():
        dt.append(dict(target_id=r.target_id, target_class=r.target_class, feature=r.feature, named_type=r.named_type,
                       locus=r.locus, contig=r.contig, blocks=r.blocks, at_scaffold_end=r.at_scaffold_end,
                       note=r.note))
    for _, r in T[T.target_class.isin(["mito", "rDNA"])].iterrows():
        pass   # not baited: high-copy controls are k-mer only
    DT = pd.DataFrame(dt)
    DT.to_csv(D / "depth_targets.tsv", sep="\t", index=False)
    with open(D / "depth_blocks.bed", "w") as fh:
        for _, r in DT.iterrows():
            for a, e in cn.parse_blocks(r.blocks):
                fh.write(f"{r.contig}\t{a - 1}\t{e}\t{r.target_id}\n")
    tot = sum(e - a + 1 for _, a, e in iv)
    log(f"{sp}: {len(iv)} bait regions, {tot:,} bp; {len(B)} BUSCO genes; {len(DT) - len(B)} named-type targets")


def bedcov(bam, bed, mapq):
    out = cn.run([cn.tool("samtools"), "bedcov", "-Q", str(mapq), "-j", bed, bam])
    d = pd.read_csv(io.StringIO(out), sep="\t", header=None, names=["contig", "s0", "e", "target_id", "sumdepth"])
    return d


def het_signal(bam, DT):
    b = pysam.AlignmentFile(str(bam))
    sites = het = 0
    fr = []
    for _, r in DT[DT.target_class == "busco_cds"].iterrows():
        for a, e in cn.parse_blocks(r.blocks):
            for col in b.pileup(r.contig, a - 1, e, truncate=True, min_base_quality=20, min_mapping_quality=20,
                                stepper="all", max_depth=100000):
                c = Counter()
                for pr in col.pileups:
                    if pr.is_del or pr.is_refskip:
                        continue
                    c[pr.alignment.query_sequence[pr.query_position]] += 1
                n = sum(c.values())
                if n < 20:
                    continue
                sites += 1
                mc = c.most_common(2)
                if len(mc) > 1 and mc[1][1] >= 3 and mc[1][1] / n >= 0.2:
                    het += 1
                    fr.append(mc[1][1] / n)
    hist = np.histogram(fr, bins=np.arange(0.2, 0.55, 0.05))[0] if fr else []
    return sites, het, list(hist), (float(np.median(fr)) if fr else np.nan)


def depth(species):
    rows, qrows = [], []
    for sp in species:
        D = bdir(sp)
        DT = pd.read_csv(D / "depth_targets.tsv", sep="\t", keep_default_na=False, na_values=["", "NA"])
        bed = D / "depth_blocks.bed"
        lens = {}
        for _, r in DT.iterrows():
            lens[r.target_id] = sum(e - a + 1 for a, e in cn.parse_blocks(r.blocks))
        bams = {run: cn.wdir(sp) / "bam" / f"{run}.bam" for run in cn.SPECIES[sp]["runs"]}
        bams = {k: v for k, v in bams.items() if v.exists()}
        if not bams:
            log(f"{sp}: no BAM")
            continue
        sums = {}
        for run, bam in bams.items():
            for mq in (0, 20):
                d = bedcov(str(bam), str(bed), mq).groupby("target_id").sumdepth.sum()
                sums[(run, mq)] = d
        sets = [(run, [run]) for run in bams] + ([("pooled", list(bams))] if len(bams) > 1 else [])
        for label, rl in sets:
            for mq in (0, 20):
                s = sum(sums[(r, mq)] for r in rl)
                mean = pd.Series({t: s.get(t, 0) / lens[t] for t in lens})
                bus = DT[DT.target_class == "busco_cds"].target_id
                base = float(np.median(mean[bus]))
                gr = (mean[bus] / base).to_numpy()
                lo, hi = np.percentile(gr, [2.5, 97.5])
                l5, h95 = np.percentile(gr, [5, 95])
                qrows.append(dict(species=sp, run=label, mapq_min=mq, n_busco_genes=len(gr), baseline_mean_depth=base,
                                  null_q2_5=lo, null_q5=l5, null_q50=float(np.median(gr)), null_q95=h95, null_q97_5=hi))
                for _, r in DT[DT.target_class != "busco_cds"].iterrows():
                    ratio = mean[r.target_id] / base
                    rows.append(dict(species=sp, run=label, mapq_min=mq, target_id=r.target_id,
                                     target_class=r.target_class, feature=r.feature, named_type=r.named_type,
                                     locus=r.locus, contig=r.contig, blocks=r.blocks, length=lens[r.target_id],
                                     at_scaffold_end=r.at_scaffold_end, mean_depth=mean[r.target_id],
                                     baseline_mean_depth=base, depth_ratio=ratio, null_lo=lo, null_hi=hi,
                                     interval_lo=ratio / hi, interval_hi=ratio / lo,
                                     call=("above" if ratio > hi else "below" if ratio < lo else "within"),
                                     note=r.note))
                # 18K unit-equivalents = sum over unit copies of (depth ratio x copy length) / unit length
                U = DT[DT.target_class == "18K_unit_copy"]
                if len(U):
                    ulen = 5366 if sp == "tmul" else max(lens[t] for t in U.target_id)
                    groups = {"all unit-like copies": list(U.target_id)}
                    if sp == "tmul":
                        groups["array arm 1 (A1-1..A1-5)"] = [t for t in U.target_id if "|A1-" in t]
                        groups["array arm 2 (A2-1..A2-5)"] = [t for t in U.target_id if "|A2-" in t]
                        groups["both arms (array units)"] = [t for t in U.target_id if "|A" in t]
                    for g, ts in groups.items():
                        e = float(sum(mean[t] / base * lens[t] for t in ts) / ulen)
                        asm = float(sum(lens[t] for t in ts) / ulen)
                        rows.append(dict(species=sp, run=label, mapq_min=mq, target_id=f"UNITEQ|{g}",
                                         target_class="18K_unit_equivalents", feature="sum", named_type="18K",
                                         locus=g, length=int(sum(lens[t] for t in ts)), mean_depth=np.nan,
                                         baseline_mean_depth=base, depth_ratio=e, null_lo=lo, null_hi=hi,
                                         interval_lo=e / hi, interval_hi=e / lo, call="",
                                         note=f"unit-equivalents in reads = sum(ratio x length)/{ulen}; "
                                              f"assembly holds {asm:.2f} unit-equivalents in these copies"))
        for run, bam in bams.items():
            si, he, hist, med = het_signal(bam, DT)
            for q_ in qrows:
                if q_["species"] == sp and q_["run"] == run:
                    q_.update(het_callable_sites=si, het_like_sites=he,
                              het_like_per_kb=(1000 * he / si if si else np.nan),
                              het_minor_fraction_median=med,
                              het_minor_fraction_hist_0_2_to_0_55_by_0_05=",".join(map(str, hist)))
            log(f"{sp} {run}: het-like sites {he} of {si} callable BUSCO CDS sites")
    R = pd.DataFrame(rows)
    Q = pd.DataFrame(qrows)
    for df, path in ((R, OUT), (Q, OUT_QC)):
        if path.exists():
            old = pd.read_csv(path, sep="\t", low_memory=False)
            df = pd.concat([old[~old.species.isin(species)], df], ignore_index=True)
        df.to_csv(path, sep="\t", index=False, float_format="%.4g", na_rep="NA")
    log("written", OUT.name, OUT_QC.name)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("stage", choices=["regions", "depth"])
    ap.add_argument("species", nargs="+")
    a = ap.parse_args()
    if a.stage == "regions":
        for sp in a.species:
            regions(sp)
    else:
        depth(a.species)


if __name__ == "__main__":
    main()
