#!/usr/bin/env python
"""41: mapping-free check of every TSOL18 junction with 25-mers (round 2, S1-01 / S1-02 / S1-03).

prepare   Junction consensus sequences BY SCRIPT from the reads classified by 40 (data/reads/r2_locus/
          junction_reads.tsv.gz): for each junction, the outward sequences of its reads at breakend b1 give the
          right half, the outward sequences at b2 (reverse-complemented) the left half; column-majority over the
          pooled Illumina libraries (454 reads only if < 3 Illumina reads: homopolymer indels shift columns);
          per-column depth, majority fraction and second base are written.  If b2 is not in the assembly
          (spacer) or is a reference adjacency (REF/CONTROL), the left half is the reference retained arm.
          -> results/read_based/r2_tsol18_junction_sequences.fa, r2_tsol18_junction_sequence_support.tsv
          Target 25-mers (canonical): all 25-mers of the single-copy BUSCO odb10 CDS (step 1); every 25-mer of
          contig_01408, contig_02541 (TSOL16), the Tso31 locus L012 (contig_00794:15174-17366), the contigs linked
          to the TSOL18 flank end (05389, 05397, scaffold_02621) and to TSOL16 (02522, 03498, 03187, 03405, 03471,
          01496 if <= 60 kb); 10 junction-spanning 25-mers per junction (>= 8 nt on each side of the breakpoint);
          the 25 25-mers covering contig_01408:2240 with the reference base and with the alternative base
          (alternative = most frequent non-reference base at 2240 in the Illumina BAMs); 25-mers of the
          unassembled spacer sequence (outward consensus of SPACER_* breakends beyond the breakpoint).
          -> data/reads/r2_locus/kmers/targets.fa, targets.tsv
count     jellyfish 2.3.1 `count -m 25 -C -s 4M -t 1 --if targets.fa` on the reference (assembly counts) and on
          the trimmed reads of each run (`zcat <RUN>_1.fastq.gz <RUN>_2.fastq.gz | jellyfish ... /dev/stdin`;
          454 runs: <RUN>.fastq.gz; the unpaired files are not used, as in the referee's prototype), then
          `jellyfish dump -c`.  Existing dumps are reused unless --force.  ~5-15 min per library, 1 thread + zcat.
summarise Baseline = median count of BUSCO-CDS 25-mers that occur once in the assembly.  Null for a junction = the
          distribution, over 5000 random windows of 10 consecutive unique BUSCO 25-mers (seed 20261212), of
          window median / baseline; junction copies = median of its 10 k-mers / baseline, interval = copies /
          [q97.5, q2.5] of that null.  Per-gene spread (median of each gene with >= 20 k-mers) also reported.
          -> results/read_based/r2_tsol18_junction_kmer_copies.tsv, r2_tsol18_kmer_window_profile.tsv
Command (repo root): nice -n 10 python workflow/12_reads/41_junction_kmers.py all [--runs ...] [--force]

Round-2 extension (sub-team B1-copy-number, for 52_joint_copy_number.py; the steps above are unchanged):
extra     k-mers of loci that the main target set lacks (TSO45-type CDS unions L119, O185, O186, L011, L014, L047
          from results/read_based/targets.tsv), counted in a SEPARATE pass (data/reads/r2_locus/kmers/
          extra_targets.fa -> <RUN>.extra.counts, same jellyfish options) so that the existing dumps and outputs
          are untouched; baseline = the run's BUSCO baseline from the main dumps.  Illumina runs only by default.
          Locus copies = median over ALL 25-mers of the CDS union (not only assembly-unique ones: a k-mer count is
          the number of copies genome-wide, which is the quantity wanted for multi-mapping groups) / baseline; the
          median over assembly-unique k-mers is also given.
          -> results/read_based/r2_copy_number_kmer_extra.tsv
          Command: nice -n 10 python workflow/12_reads/41_junction_kmers.py extra [--runs SRR646564 SRR524725 SRR650708]
"""
from __future__ import annotations

import argparse
import gzip
import importlib.util
import subprocess
import sys
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np
import pandas as pd

_s = importlib.util.spec_from_file_location("lc", Path(__file__).with_name("49_r2_locus_common.py"))
lc = importlib.util.module_from_spec(_s)
_s.loader.exec_module(lc)

K = 25
SIDE_MIN = 8
KDIR = lc.WORK / "kmers"
SEED = 20261212
OUT_FA = lc.RES / "r2_tsol18_junction_sequences.fa"
OUT_SUP = lc.RES / "r2_tsol18_junction_sequence_support.tsv"
OUT_COP = lc.RES / "r2_tsol18_junction_kmer_copies.tsv"
OUT_WIN = lc.RES / "r2_tsol18_kmer_window_profile.tsv"
KMER_RUNS = ["SRR646564", "SRR524725", "SRR650708", "SRR522869", "SRR522868", "SRR644531", "SRR14668031"]
LINKED18 = ["pathogen_TSM_contig_05389", "pathogen_TSM_contig_05397", "pathogen_TSM_scaffold_02621"]
LINKED16 = ["pathogen_TSM_contig_02522", "pathogen_TSM_contig_03498", "pathogen_TSM_contig_03187",
            "pathogen_TSM_contig_03405", "pathogen_TSM_contig_03471", "pathogen_TSM_contig_01496"]
COMP = str.maketrans("ACGT", "TGCA")


def canon(k: str) -> str:
    r = k.translate(COMP)[::-1]
    return min(k, r)


def col_consensus(seqs, n):
    out, sup = [], []
    for i in range(n):
        c = Counter(s[i] for s in seqs if len(s) > i and s[i] in "ACGT")
        t = sum(c.values())
        if t == 0:
            break
        mc = c.most_common(2)
        out.append(mc[0][0])
        sup.append(dict(depth=t, majority=mc[0][0], majority_frac=mc[0][1] / t,
                        second=(mc[1][0] if len(mc) > 1 else ""), second_n=(mc[1][1] if len(mc) > 1 else 0)))
    return "".join(out), sup


# ============================================================================================ prepare
def junction_sequences(half: int = 40):
    clusters = pd.read_csv(lc.RES / "r2_tsol18_clip_clusters.tsv", sep="\t")
    J = lc.catalogue(clusters)
    rd = pd.read_csv(lc.WORK / "junction_reads.tsv.gz", sep="\t")
    rd = rd[(rd.jid.notna()) & (rd.jid != "") & (rd.dup == 0)]
    seqs, sup_rows = {}, []
    for j in J:
        jid = j["jid"]
        bs = lambda b: f"{b[0].replace('pathogen_TSM_', '')}:{b[1]}{b[2]}"
        sub = rd[rd.jid == jid]

        def pool(bkey):
            x = sub[sub.breakend == bkey]
            ill = x[x.run.isin(lc.ILLUMINA)]
            use = ill if len(ill) >= 3 else x
            return [o for o in use.outward.astype(str)], len(use), ",".join(sorted(use.run.unique()))

        right, n1, runs1 = pool(bs(j["b1"]))
        rcons, rsup = col_consensus(right, half)
        if j["b2"] is not None and j["cls"] not in ("REF", "CONTROL"):
            left, n2, runs2 = pool(bs(j["b2"]))
            lcons, lsup = col_consensus(left, half + j["ins"])
            lseq = lc.rc(lcons)
            lsup = lsup[::-1]
            if j["ins"] > 0:   # the non-template insert lies between b1 and b2: it is already the start of the
                lseq = lseq[:-j["ins"]]   # right half, so drop it from the end of the left half
                lsup = lsup[:-j["ins"]]
            lsrc = "reads at b2"
        else:  # retained arm from the reference
            c, p, s = j["b1"]
            lseq = fill_n(c, p - half, p) if s == "R" else lc.rc(fill_n(c, p - 1, p - 1 + half))
            lsup = [dict(depth=0, majority=b, majority_frac=np.nan, second="", second_n=0) for b in lseq]
            n2, runs2, lsrc = 0, "", "reference"
        if len(rcons) < SIDE_MIN or len(lseq) < SIDE_MIN:
            continue
        seqs[jid] = (lseq, rcons, n1, n2, runs1, runs2, lsrc)
        for i, d in enumerate(lsup):
            sup_rows.append(dict(junction_id=jid, half="left (retained arm of b1)", source=lsrc,
                                 offset=i - len(lsup), **d))
        for i, d in enumerate(rsup):
            sup_rows.append(dict(junction_id=jid, half="right (continuation beyond b1)", source="reads at b1",
                                 offset=i, **d))
    with open(OUT_FA, "w") as fh:
        for jid, (l, r, n1, n2, r1, r2, src) in seqs.items():
            fh.write(f">{jid} breakpoint_after={len(l)} left_reads={n2} ({src}) right_reads={n1} "
                     f"runs_left={r2 or 'reference'} runs_right={r1}\n{l}{r}\n")
    sup = pd.DataFrame(sup_rows)
    sup["heterogeneous"] = (sup.second_n >= 2) & (sup.majority_frac < 0.9)
    lc.write_tsv(sup, OUT_SUP)
    return seqs


def fill_n(contig, a0, e0) -> str:
    """Reference sequence [a0, e0) with each N replaced by the majority read state at that position in the
    Illumina BAMs (a base, or nothing when most reads carry a deletion there)."""
    s = list(lc.fasta().fetch(contig, a0, e0).upper())
    for i, b in enumerate(s):
        if b != "N":
            continue
        cnt = Counter()
        for run in lc.ILLUMINA:
            for col in lc.bam(run).pileup(contig, a0 + i, a0 + i + 1, truncate=True, stepper="nofilter",
                                          min_base_quality=0, max_depth=100000):
                for pr in col.pileups:
                    if pr.alignment.is_duplicate or pr.alignment.is_secondary:
                        continue
                    cnt["-" if pr.is_del else pr.alignment.query_sequence[pr.query_position]] += 1
        top = cnt.most_common(1)[0][0] if cnt else "N"
        s[i] = "" if top == "-" else top
    return "".join(s)


def h69y_bases():
    cnt = Counter()
    for run in lc.ILLUMINA:
        b = lc.bam(run)
        for col in b.pileup(lc.C18, lc.H69Y_POS - 1, lc.H69Y_POS, truncate=True, min_base_quality=13,
                            stepper="nofilter", max_depth=100000):
            for pr in col.pileups:
                a = pr.alignment
                if a.is_secondary or a.is_supplementary or a.is_duplicate or pr.is_del or pr.is_refskip:
                    continue
                cnt[a.query_sequence[pr.query_position]] += 1
    ref = lc.seq(lc.C18)[lc.H69Y_POS - 1]
    alt = [b for b, _ in cnt.most_common() if b != ref][0]
    return ref, alt, dict(cnt)


def prepare():
    KDIR.mkdir(parents=True, exist_ok=True)
    seqs = junction_sequences()
    rows = []   # kmer, label, pos (0-based start on the source), source
    targets = lc.pd.read_csv(lc.TARGETS, sep="\t", usecols=["class", "feature_type", "contig", "blocks", "parent"])
    bus = targets[(targets["class"] == "busco10_single") & (targets.feature_type == "CDS_union")]
    for _, r in bus.iterrows():
        off = 0
        for blk in r.blocks.split(";"):
            a, e = map(int, blk.split("-"))
            s = lc.fasta().fetch(r.contig, a, e).upper()
            for i in range(len(s) - K + 1):
                rows.append((s[i:i + K], f"BUSCO|{r.parent}", off + i))
            off += len(s)
    for c in [lc.C18, lc.C16] + LINKED18 + LINKED16:
        s = lc.seq(c)
        if len(s) > 60000:
            continue
        for i in range(len(s) - K + 1):
            rows.append((s[i:i + K], f"CONTIG|{c}", i))
    c, a, e = lc.L012
    s = lc.fasta().fetch(c, a - 1, e).upper()
    for i in range(len(s) - K + 1):
        rows.append((s[i:i + K], "L012|span", a - 1 + i))
    for jid, (l, r, *_x) in seqs.items():
        j = l + r
        bp = len(l)
        for st in range(bp - (K - SIDE_MIN), bp - SIDE_MIN + 1):
            rows.append((j[st:st + K], f"JUNC|{jid}", st - bp))
        if jid.startswith("SPACER"):   # k-mers wholly inside the unassembled spacer sequence
            for st in range(0, len(r) - K + 1):
                rows.append((r[st:st + K], f"SPACERSEQ|{jid}", st))
    ref, alt, cnt = h69y_bases()
    s = lc.seq(lc.C18)
    p = lc.H69Y_POS - 1
    for b, lab in ((ref, "H69Y|ref_" + ref), (alt, "H69Y|alt_" + alt)):
        w = s[p - (K - 1):p] + b + s[p + 1:p + K]
        for i in range(K):
            rows.append((w[i:i + K], lab, i))
    d = pd.DataFrame(rows, columns=["kmer", "label", "pos"])
    d = d[~d.kmer.str.contains("[^ACGT]")].copy()
    d["canon"] = d.kmer.map(canon)
    d.to_csv(KDIR / "targets.tsv.gz", sep="\t", index=False, compression="gzip")
    u = d.canon.unique()
    with open(KDIR / "targets.fa", "w") as fh:
        for i, k in enumerate(u):
            fh.write(f">{i}\n{k}\n")
    with open(KDIR / "h69y_bases.txt", "w") as fh:
        fh.write(f"ref={ref}\talt={alt}\tilluminacounts={cnt}\n")
    print(f"[prepare] {len(d)} target k-mer rows, {len(u)} distinct canonical; H69Y ref {ref} alt {alt} {cnt}",
          file=sys.stderr)


# ============================================================================================ count
def jf(cmd_inputs: str, out: Path, force: bool):
    dump = out.with_suffix(".counts")
    if dump.exists() and not force:
        return
    j = lc.ENVBIN / "jellyfish"
    cmd = (f"set -o pipefail; {cmd_inputs} | nice -n 10 {j} count -m {K} -C -s 4M -t 1 "
           f"--if {KDIR / 'targets.fa'} -o {out} /dev/stdin && {j} dump -c {out} > {dump}.tmp && "
           f"mv {dump}.tmp {dump} && rm -f {out}")
    subprocess.run(["bash", "-c", cmd], check=True)


def count(runs, force=False):
    jf(f"cat {lc.REF}", KDIR / "asm.jf", force)
    for run in runs:
        if run in lc.R454:
            fq = f"{lc.TRIMDIR / (run + '.fastq.gz')}"
        else:
            fq = f"{lc.TRIMDIR / (run + '_1.fastq.gz')} {lc.TRIMDIR / (run + '_2.fastq.gz')}"
        print(f"[count] {run}", file=sys.stderr)
        jf(f"nice -n 10 zcat {fq}", KDIR / f"{run}.jf", force)


# ============================================================================================ summarise
def load_counts(path):
    d = pd.read_csv(path, sep=" ", header=None, names=["canon", "n"])
    return dict(zip(d.canon, d.n))


def summarise(runs):
    t = pd.read_csv(KDIR / "targets.tsv.gz", sep="\t")
    asm = load_counts(KDIR / "asm.counts")
    t["asm"] = t.canon.map(asm).fillna(0).astype(int)
    rng = np.random.default_rng(SEED)
    bus = t[t.label.str.startswith("BUSCO|") & (t.asm == 1)].copy()
    # windows of 10 consecutive unique BUSCO k-mers
    genes = {g: x.sort_values("pos") for g, x in bus.groupby("label") if len(x) >= 40}
    gnames = sorted(genes)
    wins = []
    for _ in range(5000):
        g = genes[gnames[rng.integers(len(gnames))]]
        i = rng.integers(len(g) - 10)
        wins.append(g.canon.values[i:i + 10])
    with open(KDIR / "h69y_bases.txt") as fh:
        h = fh.readline()
    cop_rows, win_rows = [], []
    s18 = lc.seq(lc.C18)
    for run in runs:
        cp = KDIR / f"{run}.counts"
        if not cp.exists():
            print(f"[summarise] no counts for {run}", file=sys.stderr)
            continue
        cnt = load_counts(cp)
        t["n"] = t.canon.map(cnt).fillna(0).astype(int)
        b = t[t.label.str.startswith("BUSCO|") & (t.asm == 1)]
        base = float(np.median(b.n))
        gmed = b.groupby("label").n.median()
        gmed = gmed[b.groupby("label").size() >= 20]
        wmed = np.array([np.median([cnt.get(k, 0) for k in w]) for w in wins]) / base if base > 0 else np.array([np.nan])
        q_lo, q_hi = np.nanpercentile(wmed, [2.5, 97.5])
        g_lo, g_hi = np.percentile(gmed / base, [2.5, 97.5]) if base > 0 else (np.nan, np.nan)
        usable = (run in lc.ILLUMINA[:3]) and base >= 8   # Illumina PE / MP with baseline >= 8 (null width reported)
        common = dict(library=run, platform=lc.LIB[run]["platform"], busco_kmer_baseline=base,
                      busco_kmers_n=len(b), busco_gene_median_q2_5=g_lo, busco_gene_median_q97_5=g_hi,
                      null10_q2_5=q_lo, null10_q97_5=q_hi,
                      kmer_usable=("yes" if usable else "no: " + ("454 homopolymer errors and <= 9x depth"
                                                                   if run in lc.R454 else "0.43x" if run == "SRR14668031"
                                                                   else "low baseline")))
        for lab, x in t[t.label.str.startswith(("JUNC|", "H69Y|", "SPACERSEQ|"))].groupby("label"):
            v = x.n.values
            med = float(np.median(v))
            c = med / base if base > 0 else np.nan
            kind, name = lab.split("|", 1)
            cop_rows.append(dict(common, feature=name, feature_type={"JUNC": "junction", "H69Y": "H69Y allele",
                                                                       "SPACERSEQ": "unassembled spacer sequence"}[kind],
                                 n_kmers=len(v), n_kmers_in_assembly=int((x.asm > 0).sum()),
                                 kmer_counts=",".join(map(str, sorted(v))), median_count=med, copies=c,
                                 copies_lo95=c / q_hi if q_hi > 0 else np.nan,
                                 copies_hi95=c / q_lo if q_lo > 0 else np.nan))
        # window profiles (unique-in-assembly k-mers)
        for cname, lab, L in [(lc.C18, f"CONTIG|{lc.C18}", len(s18)), (lc.C16, f"CONTIG|{lc.C16}", len(lc.seq(lc.C16)))] + \
                             [(c, f"CONTIG|{c}", len(lc.seq(c))) for c in LINKED18 + LINKED16]:
            x = t[(t.label == lab) & (t.asm == 1)]
            if len(x) == 0:
                continue
            wins_def = [(a, min(a + 500, L)) for a in range(0, L, 500)] if cname in (lc.C18, lc.C16) else []
            wins_def += [(0, L)]
            for a, e in wins_def:
                y = x[(x.pos >= a) & (x.pos + K <= e)]
                win_rows.append(dict(common, contig=cname, start1=a + 1, end=e, window_type=("contig" if (a, e) == (0, L) else "500bp"),
                                     segment="", n_unique_kmers=len(y),
                                     median_count=float(np.median(y.n)) if len(y) else np.nan,
                                     copies=float(np.median(y.n)) / base if len(y) and base > 0 else np.nan,
                                     copies_iqr_lo=float(np.percentile(y.n, 25)) / base if len(y) and base > 0 else np.nan,
                                     copies_iqr_hi=float(np.percentile(y.n, 75)) / base if len(y) and base > 0 else np.nan,
                                     gc=lc.gc_frac(lc.fasta().fetch(cname, a, e))))
        x = t[(t.label == f"CONTIG|{lc.C18}") & (t.asm == 1)]
        for seg, a, e in SEGMENTS18:
            y = x[(x.pos >= a - 1) & (x.pos + K <= e)]
            win_rows.append(dict(common, contig=lc.C18, start1=a, end=e, window_type="segment", segment=seg,
                                 n_unique_kmers=len(y), median_count=float(np.median(y.n)) if len(y) else np.nan,
                                 copies=float(np.median(y.n)) / base if len(y) and base > 0 else np.nan,
                                 copies_iqr_lo=float(np.percentile(y.n, 25)) / base if len(y) and base > 0 else np.nan,
                                 copies_iqr_hi=float(np.percentile(y.n, 75)) / base if len(y) and base > 0 else np.nan,
                                 gc=lc.gc_frac(s18[a - 1:e])))
        y = t[(t.label == "L012|span") & (t.asm == 1)]
        win_rows.append(dict(common, contig=lc.C31, start1=lc.L012[1], end=lc.L012[2], window_type="segment",
                             segment="Tso31 L012 (single-copy control)", n_unique_kmers=len(y),
                             median_count=float(np.median(y.n)), copies=float(np.median(y.n)) / base if base else np.nan,
                             copies_iqr_lo=float(np.percentile(y.n, 25)) / base if base else np.nan,
                             copies_iqr_hi=float(np.percentile(y.n, 75)) / base if base else np.nan,
                             gc=lc.gc_frac(lc.fasta().fetch(lc.C31, lc.L012[1] - 1, lc.L012[2]))))
        print(f"[summarise] {run}: baseline {base}, null10 {q_lo:.2f}-{q_hi:.2f}", file=sys.stderr)
    cop = pd.DataFrame(cop_rows)
    cop["note"] = "H69Y bases from the Illumina BAMs: " + h.strip()
    cop.loc[cop.feature_type != "H69Y allele", "note"] = ""
    lc.write_tsv(cop, OUT_COP)
    lc.write_tsv(pd.DataFrame(win_rows), OUT_WIN)


SEGMENTS18 = [
    ("unit 1-5363 (whole)", 1, 5363), ("unit body 1-4609", 1, 4609), ("unit 1-500", 1, 500),
    ("TSOL18 CDS region 1843-2986", 1843, 2986), ("unit end 4611-5061", 4611, 5061),
    ("unit end 5063-5363", 5063, 5363), ("unit end 4600-5338 (referee window)", 4600, 5338),
    ("flank 5365-9204", 5365, 9204), ("flank piece 9205-9235", 9205, 9235), ("flank 9236-10749", 9236, 10749),
    ("flank piece 10750-10859", 10750, 10859), ("flank 10860-18098", 10860, 18098),
    ("flank 5365-18098 (whole)", 5365, 18098),
]


# ============================================================================================ extra (round 2)
EXTRA_LOCI = ["tsol_wbps:L119", "tsol_wbps:O185", "tsol_wbps:O186", "tsol_wbps:L011", "tsol_wbps:L014",
              "tsol_wbps:L047"]
EXTRA_RUNS = ["SRR646564", "SRR524725", "SRR650708"]
OUT_EXTRA = lc.RES / "r2_copy_number_kmer_extra.tsv"


def prepare_extra():
    KDIR.mkdir(parents=True, exist_ok=True)
    T = pd.read_csv(lc.TARGETS, sep="\t", usecols=["target_id", "class", "feature_type", "contig", "blocks", "parent"])
    rows = []
    for loc in EXTRA_LOCI:
        r = T[(T.parent == loc) & (T.feature_type == "CDS_union")].iloc[0]
        off = 0
        for blk in str(r.blocks).split(";"):
            a, e = map(int, blk.split("-"))
            sq = lc.fasta().fetch(r.contig, a, e).upper()
            for i in range(len(sq) - K + 1):
                rows.append((sq[i:i + K], f"CDS|{loc}", off + i, r.contig, a + i))
            off += len(sq)
    d = pd.DataFrame(rows, columns=["kmer", "label", "pos", "contig", "pos0"])
    d = d[~d.kmer.str.contains("[^ACGT]")].copy()
    d["canon"] = d.kmer.map(canon)
    d.to_csv(KDIR / "extra_targets.tsv.gz", sep="\t", index=False, compression="gzip")
    with open(KDIR / "extra_targets.fa", "w") as fh:
        for i, k in enumerate(d.canon.unique()):
            fh.write(f">{i}\n{k}\n")
    print(f"[extra] {len(d)} k-mer rows, {d.canon.nunique()} distinct", file=sys.stderr)


def jf_extra(cmd_inputs: str, out: Path, force: bool):
    dump = out.with_suffix(".extra.counts")
    if dump.exists() and not force:
        return
    j = lc.ENVBIN / "jellyfish"
    cmd = (f"set -o pipefail; {cmd_inputs} | nice -n 10 {j} count -m {K} -C -s 1M -t 1 "
           f"--if {KDIR / 'extra_targets.fa'} -o {out} /dev/stdin && {j} dump -c {out} > {dump}.tmp && "
           f"mv {dump}.tmp {dump} && rm -f {out}")
    subprocess.run(["bash", "-c", cmd], check=True)


def count_extra(runs, force=False):
    jf_extra(f"cat {lc.REF}", KDIR / "asm_x.jf", force)
    for run in runs:
        fq = (f"{lc.TRIMDIR / (run + '.fastq.gz')}" if run in lc.R454 else
              f"{lc.TRIMDIR / (run + '_1.fastq.gz')} {lc.TRIMDIR / (run + '_2.fastq.gz')}")
        print(f"[extra count] {run}", file=sys.stderr)
        jf_extra(f"nice -n 10 zcat {fq}", KDIR / f"{run}_x.jf", force)


def summarise_extra(runs):
    t = pd.read_csv(KDIR / "targets.tsv.gz", sep="\t")
    asm = load_counts(KDIR / "asm.counts")
    t["asm"] = t.canon.map(asm).fillna(0).astype(int)
    x = pd.read_csv(KDIR / "extra_targets.tsv.gz", sep="\t")
    xasm = load_counts(KDIR / "asm_x.extra.counts")
    x["asm"] = x.canon.map(xasm).fillna(0).astype(int)
    rows = []
    for run in runs:
        cnt = load_counts(KDIR / f"{run}.counts")
        b = t[t.label.str.startswith("BUSCO|") & (t.asm == 1)]
        base = float(np.median(b.canon.map(cnt).fillna(0)))
        xc = load_counts(KDIR / f"{run}_x.extra.counts")
        x["n"] = x.canon.map(xc).fillna(0).astype(int)
        for lab, y in x.groupby("label", sort=False):
            u = y[y.asm == 1]
            rows.append(dict(library=run, platform=lc.LIB[run]["platform"], busco_kmer_baseline=base, feature=lab,
                             contig=y.contig.iloc[0], n_kmers=len(y), n_kmers_unique_in_assembly=len(u),
                             frac_kmers_multicopy_in_assembly=float((y.asm > 1).mean()),
                             median_count_all=float(np.median(y.n)), copies_all_kmers=float(np.median(y.n)) / base,
                             copies_iqr_lo=float(np.percentile(y.n, 25)) / base,
                             copies_iqr_hi=float(np.percentile(y.n, 75)) / base,
                             copies_unique_kmers=(float(np.median(u.n)) / base if len(u) else np.nan),
                             kmer_usable=("yes" if run in lc.ILLUMINA[:3] and base >= 8 else "no")))
    lc.write_tsv(pd.DataFrame(rows), OUT_EXTRA)
    print(f"[extra] wrote {OUT_EXTRA}", file=sys.stderr)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("step", nargs="?", default="all", choices=["all", "prepare", "count", "summarise", "extra"])
    ap.add_argument("--runs", nargs="*", default=None)
    ap.add_argument("--force", action="store_true")
    a = ap.parse_args()
    if a.step == "extra":
        runs = a.runs or EXTRA_RUNS
        prepare_extra()
        count_extra(runs, a.force)
        summarise_extra(runs)
        return
    a.runs = a.runs or KMER_RUNS
    if a.step in ("all", "prepare"):
        prepare()
    if a.step in ("all", "count"):
        count(a.runs, a.force)
    if a.step in ("all", "summarise"):
        summarise(a.runs)


if __name__ == "__main__":
    main()
