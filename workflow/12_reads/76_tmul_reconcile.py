#!/usr/bin/env python
"""76: T. multiceps To18 (18K) array - reconcile long-read (PacBio) and short-read (Illumina) copy numbers, and the
cross-species architecture of the 18K locus (round 2, sub-team B2-hydatigena+reconciliation; referee items S1-05,
S1-17, S2-05, S2-06).  Rewritten on 2026-12-12 after the 17:53 host restart killed the first version (the as-found
file is not reused; every intermediate written after 17:30 was deleted and regenerated, see deleted_files.tsv).

Stages (repo root; each re-runnable, finished intermediates are reused):
  probe2        all PacBio subreads (SRR6902695-97, streamed from the .sra) -> minimap2 -x map-pb -c -t 1 against a
                small probe set: the J/R ("spacer") family copies, the J_arm2 J, the X2/X3 region, unit A1-2 and the 40
                single-copy control windows of script 64 -> data/reads_xspecies/tmul_reconcile/probe2/<RUN>.probe2.paf.gz
                (assembly-independent coverage: reads are placed only among the probes, not in the whole genome).
                ~10-15 min, run detached (systemd-run, see README_r2_xspecies_reconcile_thyd.md).
  main          Task 1 tables: r2_tmul_spacer_copies.tsv, r2_tmul_array_reconciliation.tsv (+ work files).
  architecture  Task 2 tables: r2_xsp_18K_architecture_comparison.tsv, r2_fig_xsp_18K_locus_alignment.tsv and the
                quick-look r2_fig_xsp_18K_locus_alignment.png.

Inputs (all finished before 15:00 on 2026-12-12 by scripts 60-75; md5 listed in the README):
  data/antigen_family/genomes/{tmul,tsag,tasi}.fa; data/reads/ref/tsol_wbps_mt.fa; data/reads_xspecies/sra/SRR69026*.sra
  data/reads_xspecies/tmul_pacbio/{paf/<RUN>.genome.paf.gz, probe/<RUN>.probe.paf.gz, ref/{probes.fa,
      control_windows.tsv, tmul.map-pb.mmi, tmul.asm20.mmi}, baited/tmul_18K_baited.fq.gz, read_lengths/*.len.tsv.gz}
  data/reads_xspecies/tmul/kmer/{targets.tsv, kmers.tsv.gz, asm.counts, SRR3103080.counts.gz,
      SRR3103080.per_target.tsv.gz}; data/reads_xspecies/tmul/bam/SRR3103080.bam
  results/read_based/{r2_xsp_kmer_qc.tsv, r2_xsp_depth_qc.tsv, r2_xsp_named_type_depth.tsv, r2_xsp_18K_tmul_units.tsv,
      r2_xsp_18K_unit_hits.tsv, r2_fig_xsp_copy_number.tsv, r2_tmul_pacbio_array_summary.tsv,
      r2_fig_tsol18_models_schematic.tsv, r2_tsol18_junction_census.tsv}
Outputs: see the stage list; work files in data/reads_xspecies/tmul_reconcile/.

DEFINITIONS (fixed before the regenerated numbers were computed; the first, killed version had shown the as-found
values, so these definitions are not blind to them - stated in the README):
  PacBio genome depth   per-base depth of the genome PAF alignments (minimap2 map-pb --secondary=no; primary and
                        supplementary) / 64.907 (median BUSCO-gene depth, r2_tmul_array_depth.tsv); MAPQ >= 0/1/20.
  PacBio placements     baited reads re-mapped with secondaries (-N 20 -p 0.5): reads with a primary/supplementary
                        (tp:A:P) alignment over a base, reads with only a secondary (tp:A:S) one, and reads with any.
  PacBio probe coverage median per-base coverage of a probe by primary (tp:A:P) hits of >= 500 aligned columns /
                        median over the 40 control windows of their own median coverage (same reads, same command).
                        family coverage of a 1-kb window = own probe + the homologous intervals of its other assembled
                        copies (>= 0.97 identity over >= 500 columns) in the other probes.
  PacBio aligned bases  unit estimator closest to the Illumina k-mer one: sum of unit-probe aligned target bases
                        (non-overlapping hits per read, script-66 rule) / 5,366 = unit-equivalents of read sequence;
                        divided by the aligned bases per bp of the control windows after masking control positions whose
                        coverage exceeds 2 x that window's median (repeats that attract reads from elsewhere) =
                        "alignable fraction" correction (the same reads align with the same error profile to both).
  Illumina k-mers       g = read count / 39 (median count of assembly-unique BUSCO-CDS 25-mers); c = count in the
                        assembly; all_g = median g over all 25-mers (genome copies identical at 25-mer level);
                        g_c1 = median g over c = 1 25-mers (copies of THIS assembled copy's own variants).
  Illumina mapping      mean depth (MAPQ >= 0 / >= 20; no duplicates, secondary, QC-fail) / 44.87 / 44.63.
  baseline offset       non-coding single-copy sequence relative to the BUSCO-CDS baseline: median over the 500
                        random 2-kb windows of script 72 of (PacBio depth / 64.907) and of the Illumina k-mer ratio.
  barrier model         expected depth fraction at distance d before a point that no aligned molecule crosses:
                        r(d) = sum(min(L, d)) / sum(L) over all subread lengths L.
  Nulls                 PacBio per-gene BUSCO 5-95 % (0.785-1.238); PacBio segment null = medians of random sub-windows
                        of the segment's length in repeat-masked control windows; Illumina per-gene 2.5-97.5 % and a
                        segment-length-matched null from BUSCO-CDS unique 25-mers.  No p-values, q-values or z-scores.
Command (repo root): nice -n 10 "$(conda info --base)/envs/adhesome-reads/bin/python" workflow/12_reads/76_tmul_reconcile.py <stage>
Threads: 1 (minimap2 -t 1; fastq-dump in the probe2 pipe). RAM < 3 GB.
"""
from __future__ import annotations

import collections
import csv
import gzip
import importlib.util
import json
import subprocess
import sys
from pathlib import Path

import numpy as np
import pysam

HERE = Path(__file__).resolve().parent
_s = importlib.util.spec_from_file_location("xsp", HERE / "69_xsp_common.py")
X = importlib.util.module_from_spec(_s); _s.loader.exec_module(X)

REPO = X.REPO
RES = X.RES
XD = X.XDIR
OUT = XD / "tmul_reconcile"; OUT.mkdir(parents=True, exist_ok=True)
P2 = OUT / "probe2"
PB = XD / "tmul_pacbio"
IL = XD / "tmul"
G = X.TMUL
TSOL_FA = X.TSOL_REF
C1408 = X.TSOL_CONTIG
RUNS = ["SRR6902695", "SRR6902696", "SRR6902697"]
IRUN = "SRR3103080"
SEED = 20261212
UL = 5366
PB_BASE = 64.907
PB_NULL = (50.93 / 64.907, 80.36 / 64.907)          # per-gene BUSCO 5-95 % (r2_tmul_array_depth.tsv note)
REGIONS = {"LG5_18": ("LG5", 18050000, 18350000), "LG5_15": ("LG5", 15380000, 15480000),
           "tig413": ("tig00000413_pilon", 0, 67323)}
J_ARM1 = (18205497, 18210544); SPACER = (18210545, 18229559); J_ARM2 = (18229660, 18234753)
GAP1 = (18229560, 18229659); GAP2 = (18260104, 18260203)
J_LEFT = (18172122, 18177140)
# probe set of stage probe2 (genome + strand, 1-based inclusive); no probe contains a unit copy except unit_A1u2
PROBES2 = [("inner_Jarm1_spacer", "LG5", 18205497, 18229559), ("outer_R_Jleft", "LG5", 18120001, 18177140),
           ("x1_J_R", "LG5", 15446416, 15466000), ("x1_upstream", "LG5", 15405001, 15420000),
           ("tig413_a", "tig00000413_pilon", 1, 61554), ("tig413_b", "tig00000413_pilon", 65669, 67323),
           ("J_arm2", "LG5", 18229660, 18234753), ("x23_region", "LG5", 18090001, 18119999),
           ("unit_A1u2", "LG5", 18184033, 18189398)]


def log(*a):
    print("[76]", *a, file=sys.stderr, flush=True)


def tsv(path, rows, cols, comment=None):
    """write_tsv with NaN written as NA and floats with 4 significant decimals."""
    clean = []
    for r in rows:
        d = {}
        for c in cols:
            v = r.get(c)
            if isinstance(v, (float, np.floating)):
                v = None if not np.isfinite(v) else round(float(v), 4)
            elif isinstance(v, (np.integer,)):
                v = int(v)
            d[c] = v
        clean.append(d)
    path = Path(path)
    with open(path, "w") as fh:
        if comment:
            for ln in comment.strip().splitlines():
                fh.write(f"# {ln}\n")
        fh.write("\t".join(cols) + "\n")
        for d in clean:
            fh.write("\t".join("NA" if d[c] is None else str(d[c]) for c in cols) + "\n")


def nz(x, d=2):
    return "NA" if x is None or (isinstance(x, float) and not np.isfinite(x)) else f"{x:.{d}f}"


def merge_iv(iv):
    out = []
    for a, b in sorted(iv):
        if out and a <= out[-1][1]:
            out[-1] = (out[-1][0], max(out[-1][1], b))
        else:
            out.append((a, b))
    return out


def blocks(s):
    return [tuple(map(int, b.split("-"))) for b in str(s).split(";") if b]


# ====================================================================== stage probe2
def stage_probe2():
    P2.mkdir(parents=True, exist_ok=True)
    fa = P2 / "probes2.fa"
    if not fa.exists():
        recs = [(n, X.faidx(G, f"{c}:{s}-{e}")) for n, c, s, e in PROBES2]
        ctrl = X.read_fasta(PB / "ref" / "probes.fa")
        recs += [(k, v) for k, v in ctrl.items() if k.startswith("ctrl_")]
        X.write_fasta(str(fa) + ".tmp", recs)
        Path(str(fa) + ".tmp").rename(fa)
        log(f"probes2.fa: {len(recs)} probes")
    fqd, mm = str(Path(X.ENVBIN) / "fastq-dump"), str(Path(X.ENVBIN) / "minimap2")
    for r in RUNS:
        done = P2 / f"{r}.probe2.done"
        if done.exists():
            log(f"probe2 {r}: done before"); continue
        out = P2 / f"{r}.probe2.paf.gz"
        cmd = (f"set -o pipefail; nice -n 10 {fqd} -Z --defline-seq '@$ac.$si' --defline-qual '+' "
               f"{XD / 'sra' / (r + '.sra')} 2>>{P2 / (r + '.fastq-dump.log')} | nice -n 10 {mm} -x map-pb -c -t 1 "
               f"{fa} - 2>>{P2 / (r + '.minimap2.log')} | gzip -1 > {out}.tmp && mv {out}.tmp {out}")
        log(f"probe2 {r} start")
        subprocess.run(["bash", "-c", cmd], check=True)
        done.touch()
        log(f"probe2 {r} end")


# ====================================================================== PacBio unit-probe coverage (script-65 PAF)
def probe_cov():
    """Unit-probe hits per read (script-66 rule: hits sorted by AS, a hit is kept unless it overlaps a kept hit on the
    read by >= 30 % of its length) and primary control-window hits. Returns a dict of arrays and per-read hits."""
    hits = collections.defaultdict(list)
    ctrl = collections.defaultdict(lambda: np.zeros(UL + 1))
    for r in RUNS:
        with gzip.open(PB / "probe" / f"{r}.probe.paf.gz", "rt") as fh:
            for ln in fh:
                f = ln.rstrip("\n").split("\t")
                tags = {x.split(":", 2)[0]: x.split(":", 2)[2] for x in f[12:]}
                ts, te = int(f[7]), int(f[8])
                if f[5].startswith("ctrl_"):
                    if tags.get("tp") == "P":
                        ctrl[f[5]][ts] += 1; ctrl[f[5]][te] -= 1
                elif f[5] == "tmul_unit_A1u2":
                    hits[f[0]].append(dict(AS=int(tags.get("AS", 0)), qs=int(f[2]), qe=int(f[3]), ts=ts, te=te,
                                           st=f[4], ql=int(f[1]), ident=int(f[9]) / int(f[10])))
    cov = np.zeros(UL + 1); cov80 = np.zeros(UL + 1)
    clean = {}
    ab = ab80 = 0
    for rd, L in hits.items():
        keep = []
        for h in sorted(L, key=lambda h: -h["AS"]):
            if all(min(h["qe"], k["qe"]) - max(h["qs"], k["qs"]) < 0.3 * (h["qe"] - h["qs"]) for k in keep):
                keep.append(h)
        clean[rd] = sorted(keep, key=lambda h: h["qs"])
        for h in keep:
            cov[h["ts"]] += 1; cov[h["te"]] -= 1; ab += h["te"] - h["ts"]
            if h["ident"] >= 0.80:
                cov80[h["ts"]] += 1; cov80[h["te"]] -= 1; ab80 += h["te"] - h["ts"]
    c = np.cumsum(cov)[:UL]; c80 = np.cumsum(cov80)[:UL]
    cc = {k: np.cumsum(v)[:UL] for k, v in ctrl.items()}
    wmed = {k: float(np.median(v)) for k, v in cc.items()}
    cmed = float(np.median(list(wmed.values())))
    # repeat mask: control positions above 2 x their window median attract reads from repeats elsewhere
    masked = {k: v <= 2 * wmed[k] for k, v in cc.items()}
    wmean_m = {k: float(cc[k][masked[k]].mean()) for k in cc}
    pooled_m = float(sum(cc[k][masked[k]].sum() for k in cc) / sum(masked[k].sum() for k in cc))
    frac_masked = float(1 - sum(masked[k].sum() for k in cc) / sum(len(v) for v in cc.values()))
    return dict(c=c, c80=c80, cc=cc, wmed=wmed, cmed=cmed, masked=masked, wmean_m=wmean_m, pooled_m=pooled_m,
                frac_masked=frac_masked, ab=ab, ab80=ab80, clean=clean)


# ====================================================================== one pass over the genome PAFs
def genome_scan(unit_reads):
    """(1) region PAF (reads with an alignment in REGIONS); (2) genome alignments of the unit-probe reads;
    (3) PacBio mean depth (MAPQ >= 0 / >= 1) over the Illumina BUSCO-CDS targets and the 500 random windows of 72;
    (4) molecule-end fraction at the 40 control windows. Cached (genome_scan.json)."""
    import bisect
    import re
    cache, rpaf, upaf = OUT / "genome_scan.json", OUT / "region_reads.genome.paf.gz", OUT / "unit_reads.genome.paf.gz"
    if cache.exists() and rpaf.exists() and upaf.exists():
        return json.loads(cache.read_text())
    per = {}
    with gzip.open(IL / "kmer" / f"{IRUN}.per_target.tsv.gz", "rt") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            if r["target_class"] in ("random_window", "busco_cds"):
                per[r["target_id"]] = r
    wins = [r for r in per.values() if r["target_class"] == "random_window"
            and int(float(r["n_unique"])) / int(float(r["n_kmers"])) >= 0.9]
    wins.sort(key=lambda r: int(re.search(r"random order (\d+)", r["note"]).group(1)))
    wins = wins[:500]
    bus = [r for r in per.values() if r["target_class"] == "busco_cds" and int(float(r["n_unique"])) >= 100]
    tl = wins + bus
    flat = collections.defaultdict(list)
    tlen = np.zeros(len(tl))
    for i, r in enumerate(tl):
        for a, b in blocks(r["blocks"]):
            flat[r["contig"]].append((a - 1, b, i)); tlen[i] += b - a + 1
    starts, maxl = {}, {}
    for c in flat:
        flat[c].sort(); starts[c] = [x[0] for x in flat[c]]; maxl[c] = max(x[1] - x[0] for x in flat[c])
    ov0 = np.zeros(len(tl)); ov1 = np.zeros(len(tl))
    cw = collections.defaultdict(list)
    for w in csv.DictReader(open(PB / "ref" / "control_windows.tsv"), delimiter="\t"):
        mid = (int(w["win_start"]) + int(w["win_end"])) // 2
        cw[w["contig"]].append((mid - 500, mid + 499))
    cends = cov_n = 0
    tmp_r, tmp_u = str(rpaf) + ".tmp", str(upaf) + ".tmp"
    with gzip.open(tmp_r, "wt") as outr, gzip.open(tmp_u, "wt") as outu:
        for run in RUNS:
            with gzip.open(PB / "paf" / f"{run}.genome.paf.gz", "rt") as fh:
                for ln in fh:
                    f = ln.split("\t", 12)
                    c, ts, te, mq = f[5], int(f[7]), int(f[8]), int(f[11])
                    for rc, rs, re_ in REGIONS.values():
                        if c == rc and te > rs and ts < re_:
                            outr.write(ln); break
                    if f[0] in unit_reads:
                        outu.write(ln)
                    if c in starts:
                        st = starts[c]
                        j = bisect.bisect_left(st, ts - maxl[c])
                        while j < len(st) and st[j] < te:
                            a, b, i = flat[c][j]
                            o = min(b, te) - max(a, ts)
                            if o > 0:
                                ov0[i] += o
                                if mq >= 1:
                                    ov1[i] += o
                            j += 1
                    if c in cw:
                        ql, qs, qe, strand = int(f[1]), int(f[2]), int(f[3]), f[4]
                        for ws, we in cw[c]:
                            if ts < we and te >= ws:
                                cov_n += 1
                                over = (ql - qe) if strand == "+" else qs
                                if ws <= te <= we and over < 300:
                                    cends += 1
    # region PAF: keep every line of the reads that have one region line (their other alignments matter)
    ids = set()
    with gzip.open(tmp_r, "rt") as fh:
        for ln in fh:
            ids.add(ln.split("\t", 1)[0])
    with gzip.open(str(rpaf) + ".tmp2", "wt") as out:
        for run in RUNS:
            with gzip.open(PB / "paf" / f"{run}.genome.paf.gz", "rt") as fh:
                for ln in fh:
                    if ln.split("\t", 1)[0] in ids:
                        out.write(ln)
    Path(tmp_r).unlink(); Path(str(rpaf) + ".tmp2").rename(rpaf); Path(tmp_u).rename(upaf)
    d0, d1 = ov0 / tlen, ov1 / tlen
    res = dict(ctrl_end_frac=cends / cov_n if cov_n else None, ctrl_cov_n=cov_n, n_region_reads=len(ids),
               windows=[dict(target_id=r["target_id"], gc=float(r["gc"]), il_ratio=float(r["ratio_unique"]),
                             pb_d0=float(d0[i]), pb_d1=float(d1[i])) for i, r in enumerate(wins)],
               busco=[dict(target_id=r["target_id"], gc=float(r["gc"]), il_ratio=float(r["ratio_unique"]),
                           pb_d0=float(d0[len(wins) + i]), pb_d1=float(d1[len(wins) + i])) for i, r in enumerate(bus)])
    cache.write_text(json.dumps(res))
    return res


def load_paf_lines(path):
    al = collections.defaultdict(list)
    with gzip.open(path, "rt") as fh:
        for ln in fh:
            f = ln.rstrip("\n").split("\t")
            al[f[0]].append(dict(read=f[0], ql=int(f[1]), qs=int(f[2]), qe=int(f[3]), st=f[4], t=f[5], ts=int(f[7]),
                                 te=int(f[8]), mq=int(f[11])))
    return al


def depth_arrays(al):
    D = {k: {m: np.zeros(e - s, dtype=np.int32) for m in (0, 1, 20)} for k, (c, s, e) in REGIONS.items()}
    for lst in al.values():
        for a in lst:
            for k, (c, s, e) in REGIONS.items():
                if a["t"] == c and a["te"] > s and a["ts"] < e:
                    lo, hi = max(a["ts"], s) - s, min(a["te"], e) - s
                    for m in (0, 1, 20):
                        if a["mq"] >= m:
                            D[k][m][lo:hi] += 1
    return D


def pb_mean(D, c, s1, e1, m=0):
    """mean PacBio depth ratio over a 1-based inclusive interval; NaN if outside the depth regions."""
    for k, (rc, rs, re_) in REGIONS.items():
        if c == rc and s1 - 1 >= rs and e1 <= re_:
            return float(D[k][m][s1 - 1 - rs:e1 - rs].mean()) / PB_BASE
    return float("nan")


def placements():
    """Baited reads re-mapped with secondaries (minimap2 -x map-pb -N 20 -p 0.5 --secondary=yes, 1 thread).
    Returns three depth dicts in REGIONS frame: reads with a tp:A:P alignment over a base (primary or supplementary),
    reads whose only alignment over the base is secondary (tp:A:S), reads with any alignment (each read once)."""
    paf = OUT / "baited_vs_genome.secondary.paf.gz"
    if not paf.exists():
        out = X.run(["minimap2", "-x", "map-pb", "-N", "20", "-p", "0.5", "--secondary=yes", "-t", "1",
                     PB / "ref" / "tmul.map-pb.mmi", PB / "baited" / "tmul_18K_baited.fq.gz"])
        with gzip.open(str(paf) + ".tmp", "wt") as fh:
            fh.write(out)
        Path(str(paf) + ".tmp").rename(paf)
    per = collections.defaultdict(lambda: ([], []))
    n_p = n_s = 0
    with gzip.open(paf, "rt") as fh:
        for ln in fh:
            f = ln.rstrip("\n").split("\t")
            tp = [x for x in f[12:] if x.startswith("tp:A:")][0][-1]
            per[(f[0], f[5])][0 if tp == "P" else 1].append((int(f[7]), int(f[8])))
            n_p += tp == "P"; n_s += tp != "P"
    DP = {k: np.zeros(e - s, dtype=np.int32) for k, (c, s, e) in REGIONS.items()}
    DS = {k: np.zeros(e - s, dtype=np.int32) for k, (c, s, e) in REGIONS.items()}
    DA = {k: np.zeros(e - s, dtype=np.int32) for k, (c, s, e) in REGIONS.items()}
    for (rd, c), (pv, sv) in per.items():
        for k, (rc, rs, re_) in REGIONS.items():
            if c != rc:
                continue
            mp = np.zeros(re_ - rs, dtype=bool); ms = np.zeros(re_ - rs, dtype=bool)
            for a, b in pv:
                if b > rs and a < re_:
                    mp[max(a, rs) - rs:min(b, re_) - rs] = True
            for a, b in sv:
                if b > rs and a < re_:
                    ms[max(a, rs) - rs:min(b, re_) - rs] = True
            DP[k] += mp; DS[k] += ms & ~mp; DA[k] += mp | ms
    return DP, DS, DA, n_p, n_s


def barrier_model():
    L = []
    for r in RUNS:
        with gzip.open(PB / "read_lengths" / f"{r}.len.tsv.gz", "rt") as fh:
            for ln in fh:
                f = ln.split()
                if f and f[-1].isdigit():
                    L.append(int(f[-1]))
    L = np.sort(np.array(L, dtype=np.int64)); cs = np.concatenate([[0], np.cumsum(L)]); tot = cs[-1]

    def r(d):
        i = np.searchsorted(L, d)
        return float((cs[i] + d * (len(L) - i)) / tot)
    return r, len(L)


# ====================================================================== assembled copies of 1-kb windows
def windows():
    w = []
    for (a, b, seg) in ((J_ARM1[0], SPACER[1], "J_arm1+spacer"), (J_ARM2[0], J_ARM2[1], "J_arm2")):
        s = a
        while s <= b:
            e = min(s + 999, b)
            if b - e < 300:
                e = b
            if seg == "J_arm2":
                name = "J_arm2"
            elif e <= J_ARM1[1]:
                name = "J_arm1"
            elif s <= J_ARM1[1] < e:
                name = "J_arm1|spacer"
            else:
                name = "spacer"
            w.append(("LG5", s, e, name))
            s = e + 1
    return w


def copy_class(c, s, e):
    if c == "tig00000413_pilon":
        return "tig00000413_pilon (X5 contig)"
    if c == "LG5":
        if 15400000 <= s <= 15470000:
            return "X1 neighbourhood (LG5:15.40-15.47 Mb)"
        if 18110000 <= s <= J_LEFT[1]:
            return "outer inverted R copy left of arm 1 incl. J_left (LG5:18.11-18.18 Mb)"
        if J_ARM1[0] <= s <= J_ARM1[1] + 300:
            return "J_arm1"
        if J_ARM2[0] - 100 <= s <= J_ARM2[1]:
            return "J_arm2"
        if 18080000 <= s < 18110000:
            return "X2/X3 neighbourhood (LG5:18.08-18.11 Mb)"
        if SPACER[0] <= s <= SPACER[1]:
            return "spacer"
    return f"{c}:{s / 1e6:.3f} Mb"


def window_copies(W):
    fa, paf = OUT / "windows.fa", OUT / "windows_vs_genome.paf"
    if not paf.exists():
        X.write_fasta(fa, [(f"{c}:{s}-{e}", X.faidx(G, f"{c}:{s}-{e}")) for c, s, e, _ in W])
        out = X.run(["minimap2", "-x", "asm20", "-c", "--eqx", "-N", "50", "-p", "0.05", "-t", "1",
                     PB / "ref" / "tmul.asm20.mmi", fa])
        Path(str(paf) + ".tmp").write_text(out); Path(str(paf) + ".tmp").rename(paf)
    hits = collections.defaultdict(list)
    for h in X.parse_paf(paf):
        c, rng = h["qname"].split(":"); s, e = map(int, rng.split("-"))
        if h["tname"] == c and h["tstart"] < e and h["tend"] >= s:
            continue
        if h["alen"] < 500 or h["identity"] < 0.90:
            continue
        hits[h["qname"]].append(dict(t=h["tname"], ts=h["tstart"] + 1, te=h["tend"], strand=h["strand"],
                                     ident=h["identity"], alen=h["alen"], cls=copy_class(h["tname"], h["tstart"] + 1, h["tend"])))
    for k, lst in hits.items():
        lst.sort(key=lambda d: -d["ident"] * d["alen"])
        keep = []
        for d in lst:
            if not any(d["t"] == o["t"] and d["ts"] < o["te"] and d["te"] > o["ts"] for o in keep):
                keep.append(d)
        hits[k] = keep
    return hits


# ====================================================================== probe2 coverage
def probe2_cov():
    """per-probe per-base coverage by primary hits >= 500 columns; control median; also per-read probe assignment."""
    fa = X.read_fasta(P2 / "probes2.fa")
    cov = {k: np.zeros(len(v) + 1) for k, v in fa.items()}
    n_lines = n_used = 0
    for r in RUNS:
        with gzip.open(P2 / f"{r}.probe2.paf.gz", "rt") as fh:
            for ln in fh:
                f = ln.rstrip("\n").split("\t")
                n_lines += 1
                if "tp:A:P" not in f[12:] or int(f[10]) < 500:
                    continue
                n_used += 1
                cov[f[5]][int(f[7])] += 1; cov[f[5]][int(f[8])] -= 1
    cov = {k: np.cumsum(v)[:-1] for k, v in cov.items()}
    wmed = {k: float(np.median(v)) for k, v in cov.items() if k.startswith("ctrl_")}
    cmed = float(np.median(list(wmed.values())))
    q = np.percentile(np.array(list(wmed.values())) / cmed, [5, 95])
    return dict(cov=cov, cmed=cmed, null=(float(q[0]), float(q[1])), n_lines=n_lines, n_used=n_used)


def probe_of(c, s1, e1):
    """probe holding genome interval (1-based) -> (probe, 0-based start, end) clipped, or None."""
    for n, pc, ps, pe in PROBES2:
        if pc == c and s1 <= pe and e1 >= ps:
            return n, max(s1, ps) - ps, min(e1, pe) - ps + 1, (s1 >= ps and e1 <= pe)
    return None


# ====================================================================== Illumina helpers
def illumina_kmers(target_ids):
    kq = collections.defaultdict(list)
    with gzip.open(IL / "kmer" / "kmers.tsv.gz", "rt") as fh:
        next(fh)
        for ln in fh:
            t, o, k = ln.rstrip("\n").split("\t")
            if t in target_ids:
                kq[t].append((int(o), k))
    need = {k for L in kq.values() for _, k in L}
    asm, rd = {}, {}
    with open(IL / "kmer" / "asm.counts") as fh:
        for ln in fh:
            k, c = ln.split()
            if k in need:
                asm[k] = int(c)
    with gzip.open(IL / "kmer" / f"{IRUN}.counts.gz", "rt") as fh:
        for ln in fh:
            k, c = ln.split()
            if k in need:
                rd[k] = int(c)
    return kq, asm, rd


def kqc():
    r = [x for x in csv.DictReader(open(RES / "r2_xsp_kmer_qc.tsv"), delimiter="\t") if x["species"] == "tmul"][0]
    return (float(r["baseline_kmer_count"]), float(r["gene_null_q2_5"]), float(r["gene_null_q97_5"]),
            float(r["window_null_q50"]))


def busco_segment_null(n, base, rng, ndraw=1000):
    """median g of random contiguous runs of n assembly-unique 25-mers inside BUSCO CDS targets."""
    tids = [r["target_id"] for r in csv.DictReader(open(IL / "kmer" / "targets.tsv"), delimiter="\t")
            if r["target_class"] == "busco_cds"]
    kq, asm, rd = illumina_kmers(set(tids))
    arrs = []
    for t in tids:
        v = [rd.get(k, 0) / base for _, k in sorted(kq[t]) if asm.get(k, 0) == 1]
        if len(v) >= n + 10:
            arrs.append(np.array(v))
    out = []
    for _ in range(ndraw):
        a = arrs[rng.integers(len(arrs))]
        i = rng.integers(0, len(a) - n)
        out.append(float(np.median(a[i:i + n])))
    return np.array(out)


def il_baselines():
    b = {}
    for r in csv.DictReader(open(RES / "r2_xsp_depth_qc.tsv"), delimiter="\t"):
        if r["species"] == "tmul":
            b[int(r["mapq_min"])] = (float(r["baseline_mean_depth"]), float(r["null_q2_5"]), float(r["null_q97_5"]))
    return b


def il_depth(bam, c, s1, e1, mq):
    cov = np.zeros(e1 - s1 + 1, dtype=np.int32)
    for r in bam.fetch(c, s1 - 1, e1):
        if r.is_unmapped or r.is_secondary or r.is_duplicate or r.is_qcfail or r.mapping_quality < mq:
            continue
        for a, b in r.get_blocks():
            lo, hi = max(a, s1 - 1), min(b, e1)
            if hi > lo:
                cov[lo - (s1 - 1):hi - (s1 - 1)] += 1
    return float(cov.mean())


# ====================================================================== stage main, part 1: spacer and J
REC = []


def add(section, quantity, tech, method, est, null, definition, source):
    REC.append(dict(section=section, quantity=quantity, technology=tech, method=method, estimate=est,
                    null_or_interval=null, definition=definition, source=source))


def spacer_part(ctx):
    D, DP, DSo, DA, WC, W, P2C, rfun = (ctx[k] for k in ("D", "DP", "DSo", "DA", "WC", "W", "P2C", "rfun"))
    bam, ib, ibase, inull_lo, inull_hi = ctx["bam"], ctx["ib"], ctx["ibase"], ctx["inull_lo"], ctx["inull_hi"]
    al, GS = ctx["al"], ctx["GS"]
    kq, asm, rd = illumina_kmers({"J18|J_arm1", "SPACER18|arm1_to_gap1", "J18|J_arm2"})
    tstart = {"J18|J_arm1": J_ARM1[0], "SPACER18|arm1_to_gap1": SPACER[0], "J18|J_arm2": J_ARM2[0]}
    kpos = np.array([(tstart[t] + o, rd.get(k, 0) / ibase, asm.get(k, 0)) for t, L in kq.items() for o, k in L])
    # molecule ends per window (genome PAF, gap-side = genome-right end of the alignment)
    ends, covering = collections.Counter(), collections.Counter()
    spacer_end_rows = []
    for rdname, lst in al.items():
        for a in lst:
            if a["t"] != "LG5":
                continue
            over = (a["ql"] - a["qe"]) if a["st"] == "+" else a["qs"]
            for (c, s, e, nm) in W:
                if a["ts"] < e and a["te"] >= s:
                    covering[(s, e)] += 1
                    if s <= a["te"] <= e and over < 300:
                        ends[(s, e)] += 1
            if SPACER[0] + 9000 <= a["te"] <= SPACER[1] and a["ts"] >= 18150000:
                others = [b for b in lst if b is not a]
                spacer_end_rows.append(dict(read=rdname, read_len=a["ql"], strand=a["st"], aln_start=a["ts"] + 1,
                                            aln_end=a["te"], mapq=a["mq"], dist_to_gap1=GAP1[0] - 1 - a["te"],
                                            unaligned_read_bp_beyond_gap_side_end=over,
                                            other_alignments_of_read=";".join(
                                                f"{b['qs']}-{b['qe']}:{b['st']}:{b['t']}:{b['ts'] + 1}-{b['te']}:mq{b['mq']}"
                                                for b in sorted(others, key=lambda b: b["qs"])) or "none"))
    cov2, cm2 = P2C["cov"], P2C["cmed"]

    def p2(c, s1, e1):
        p = probe_of(c, s1, e1)
        if not p:
            return float("nan"), False
        n, a, b, full = p
        return float(np.median(cov2[n][a:b])) / cm2, full

    rows = []
    for (c, s, e, nm) in W:
        key = f"{c}:{s}-{e}"
        cps = WC.get(key, [])
        cp97 = [d for d in cps if d["ident"] >= 0.97]
        pb0, pb1, pb20 = (pb_mean(D, c, s, e, m) for m in (0, 1, 20))
        dP = pb_mean({k: {0: v} for k, v in DP.items()}, c, s, e)
        dS = pb_mean({k: {0: v} for k, v in DSo.items()}, c, s, e)
        dA = pb_mean({k: {0: v} for k, v in DA.items()}, c, s, e)
        dgap = (GAP1[0] - 1) - (s + e) / 2 if e < GAP1[0] else None
        rexp = rfun(dgap) if dgap is not None else None
        each = [(d, pb_mean(D, d["t"], d["ts"], d["te"], 0)) for d in cps]
        fam = pb0 + sum(v for d, v in each if d["ident"] >= 0.97)
        own2, _ = p2(c, s, e)
        f97 = own2; f90 = own2; complete = True
        for d in cps:
            v, full = p2(d["t"], d["ts"], d["te"])
            complete &= full and np.isfinite(v)
            if np.isfinite(v):
                f90 += v
                if d["ident"] >= 0.97:
                    f97 += v
        sel = kpos[(kpos[:, 0] >= s) & (kpos[:, 0] <= e - 24)]
        g, cc = sel[:, 1], sel[:, 2]
        u = g[cc == 1]
        il0 = il_depth(bam, c, s, e, 0) / ib[0][0]
        il20 = il_depth(bam, c, s, e, 20) / ib[20][0]
        ilfam = il0 + sum(il_depth(bam, d["t"], d["ts"], d["te"], 0) / ib[0][0] for d in cp97)
        rows.append(dict(
            window=key, segment=nm, start=s, end=e, length=e - s + 1,
            n_assembled_copies_ge0_99=1 + sum(d["ident"] >= 0.99 for d in cps),
            n_assembled_copies_ge0_97=1 + len(cp97), n_assembled_copies_ge0_90=1 + len(cps),
            other_copies=";".join(f"{d['cls']}|{d['t']}:{d['ts']}-{d['te']}({d['strand']})|id={d['ident']:.4f}|cols={d['alen']}"
                                  f"|pb_depth={v:.2f}" for d, v in each) or "none",
            pb_depth_mq0=pb0, pb_depth_mq1=pb1, pb_depth_mq20=pb20,
            pb_baited_reads_primary_or_suppl=dP, pb_baited_reads_secondary_only=dS, pb_baited_reads_any_alignment=dA,
            dist_to_gap1=dgap, pb_barrier_expected_fraction=rexp,
            pb_depth_mq0_barrier_corrected=(pb0 / rexp) if rexp else None,
            pb_copies_family_sum_ge0_97=fam, pb_copies_per_assembled_copy=fam / (1 + len(cp97)),
            pb_probe2_own=own2, pb_probe2_family_ge0_97=f97, pb_probe2_family_ge0_90=f90,
            pb_probe2_all_copies_in_probe_set=complete,
            pb_reads_covering=covering[(s, e)], pb_molecule_ends_in_window=ends[(s, e)],
            pb_end_fraction=ends[(s, e)] / covering[(s, e)] if covering[(s, e)] else None,
            pb_end_fraction_control=GS["ctrl_end_frac"],
            il_n_kmers=len(g), il_kmer_c_median=float(np.median(cc)) if len(cc) else None,
            il_copies_all_kmers=float(np.median(g)) if len(g) else None,
            il_n_unique_kmers=int(len(u)), il_copies_unique_kmers=float(np.median(u)) if len(u) >= 20 else None,
            il_read_copies_per_asm_copy=float(np.median(g / np.maximum(cc, 1))) if len(g) else None,
            il_map_depth_mq0=il0, il_map_depth_mq20=il20, il_map_family_sum_mq0_ge0_97=ilfam))
    cols = list(rows[0].keys())
    tsv(RES / "r2_tmul_spacer_copies.tsv", rows, cols,
        "76_tmul_reconcile.py main: 1-kb windows of J_arm1 + spacer (LG5:18,205,497-18,229,559, gap 1 follows) and J_arm2 "
        "(18,229,660-18,234,753). Column dictionary: workflow/12_reads/README_r2_xspecies_reconcile_thyd.md.")
    tsv(OUT / "spacer_end_reads.tsv", spacer_end_rows, list(spacer_end_rows[0].keys()) if spacer_end_rows else ["read"],
        "PacBio reads (genome PAF) whose alignment ends in the last 10.5 kb of the spacer before gap 1 (any MAPQ).")
    ctx["rows"] = rows
    # ---------------- segment summaries
    med = lambda L, k: float(np.nanmedian([np.nan if r[k] is None else r[k] for r in L])) if L else float("nan")
    spl = [r for r in rows if r["segment"] in ("spacer", "J_arm1|spacer")]
    j1 = [r for r in rows if r["segment"] == "J_arm1"]; j2 = [r for r in rows if r["segment"] == "J_arm2"]
    pbn = f"PacBio per-gene BUSCO null 5-95 % {PB_NULL[0]:.2f}-{PB_NULL[1]:.2f}"
    p2n = f"PacBio probe2 control-window null 5-95 % {P2C['null'][0]:.2f}-{P2C['null'][1]:.2f}"
    iln = f"Illumina k-mer per-gene null 2.5-97.5 % {inull_lo:.2f}-{inull_hi:.2f}"
    ilm = f"Illumina mapping per-gene null 2.5-97.5 % {ib[0][1]:.2f}-{ib[0][2]:.2f}"
    S = "a. spacer"
    n97 = [r["n_assembled_copies_ge0_97"] for r in spl]; n99 = [r["n_assembled_copies_ge0_99"] for r in spl]
    add(S, "spacer (LG5:18,210,545-18,229,559): assembled copies of its sequence per 1-kb window", "assembly",
        "minimap2 asm20 of 1-kb windows vs the whole assembly (>= 500 columns)",
        f">= 0.97 identity: {min(n97)}-{max(n97)} copies (median {np.median(n97):.0f}); >= 0.99: {min(n99)}-{max(n99)}; "
        f"{sum(x == 1 for x in n97)} of {len(spl)} windows have no other copy >= 0.97", "assembly",
        "copies = the window + other assembled segments; classes and coordinates in r2_tmul_spacer_copies.tsv other_copies",
        "r2_tmul_spacer_copies.tsv")
    cls = collections.Counter(seg.split("|")[0] for r in spl for seg in r["other_copies"].split(";")
                              if seg != "none" and float(seg.split("|id=")[1].split("|")[0]) >= 0.97)
    add(S, "spacer: which assembled copies are >= 0.97 identical (windows with such a copy)", "assembly", "as above",
        "; ".join(f"{k}: {v} windows" for k, v in cls.most_common()), "count", "", "r2_tmul_spacer_copies.tsv")
    for lab, L in (("whole spacer", spl), ("spacer-specific windows (no other copy >= 0.97)",
                                           [r for r in spl if r["n_assembled_copies_ge0_97"] == 1]),
                   ("windows with >= 1 other copy >= 0.97", [r for r in spl if r["n_assembled_copies_ge0_97"] > 1])):
        if not L:
            continue
        add(S, f"{lab}: depth of reads placed at the assembled spacer copy", "PacBio", "genome PAF, MAPQ >= 0 / >= 1 / >= 20",
            f"{med(L, 'pb_depth_mq0'):.2f} / {med(L, 'pb_depth_mq1'):.2f} / {med(L, 'pb_depth_mq20'):.2f} (median of {len(L)} windows)",
            pbn, "assembly- and placement-dependent", "r2_tmul_spacer_copies.tsv")
        add(S, f"{lab}: placements of baited reads (primary+supplementary / secondary only / any)", "PacBio",
            "baited reads re-mapped with -N 20 -p 0.5",
            f"{med(L, 'pb_baited_reads_primary_or_suppl'):.2f} / {med(L, 'pb_baited_reads_secondary_only'):.2f} / "
            f"{med(L, 'pb_baited_reads_any_alignment'):.2f}", pbn,
            "secondary-only = reads whose primary placement is another copy", "r2_tmul_spacer_copies.tsv")
        add(S, f"{lab}: depth summed over the copy and its assembled copies >= 0.97", "PacBio", "genome PAF MAPQ >= 0",
            f"{med(L, 'pb_copies_family_sum_ge0_97'):.2f} for {med(L, 'n_assembled_copies_ge0_97'):.0f} assembled copies "
            f"({med(L, 'pb_copies_per_assembled_copy'):.2f} per assembled copy)", pbn,
            "placement-independent within the copy family", "r2_tmul_spacer_copies.tsv")
        add(S, f"{lab}: probe coverage, own copy / family >= 0.97 / family >= 0.90", "PacBio",
            "probe2 (reads vs J/R-family probes + 40 control windows only)",
            f"{med(L, 'pb_probe2_own'):.2f} / {med(L, 'pb_probe2_family_ge0_97'):.2f} / {med(L, 'pb_probe2_family_ge0_90'):.2f}; "
            f"all copies inside the probe set in {sum(bool(r['pb_probe2_all_copies_in_probe_set']) for r in L)} of {len(L)} windows",
            p2n, "assembly-independent placement (reads see only the probes)", "r2_tmul_spacer_copies.tsv")
        add(S, f"{lab}: 25-mers (all / own c = 1 / per assembled copy)", "Illumina", "k-mers, median of windows",
            f"{med(L, 'il_copies_all_kmers'):.2f} / {med(L, 'il_copies_unique_kmers'):.2f} / {med(L, 'il_read_copies_per_asm_copy'):.2f} "
            f"(assembly c median {med(L, 'il_kmer_c_median'):.0f})", iln,
            "all = genome copies of the sequence; own = copies of this copy's variants", "r2_tmul_spacer_copies.tsv")
        add(S, f"{lab}: mapping depth at the copy (MAPQ >= 0 / >= 20) and family sum", "Illumina", "bwa-mem2 baited pairs",
            f"{med(L, 'il_map_depth_mq0'):.2f} / {med(L, 'il_map_depth_mq20'):.2f}; family sum {med(L, 'il_map_family_sum_mq0_ge0_97'):.2f}",
            ilm, "MAPQ >= 20 keeps reads only where copies differ", "r2_tmul_spacer_copies.tsv")
    # spacer's own 25-mers pooled
    sk = kpos[(kpos[:, 0] >= SPACER[0]) & (kpos[:, 0] <= SPACER[1] - 24) & (kpos[:, 2] == 1)]
    e = float(np.median(sk[:, 1]))
    add(S, "spacer: its own (assembly-unique) 25-mers, pooled", "Illumina", "median g of c = 1 25-mers",
        f"{e:.2f} (n = {len(sk)}; fraction with 0 reads {np.mean(sk[:, 1] == 0):.2f})",
        f"{iln}; interval {e / inull_hi:.2f}-{e / inull_lo:.2f}", "this is the value quoted earlier as '1.21'",
        "kmers.tsv.gz / SRR3103080.counts.gz")
    # barrier / ramp
    bc = np.array([r["pb_depth_mq0_barrier_corrected"] for r in spl])
    last = [r for r in spl if r["start"] >= SPACER[1] - 9999]
    first = [r for r in spl if r["end"] <= SPACER[0] + 8999]
    add(S, "gap-1 ramp: depth at the copy in the first 9 kb vs the last 10 kb of the spacer", "PacBio", "genome PAF MAPQ >= 0",
        f"{med(first, 'pb_depth_mq0'):.2f} vs {med(last, 'pb_depth_mq0'):.2f}; family sums {med(first, 'pb_copies_family_sum_ge0_97'):.2f} "
        f"vs {med(last, 'pb_copies_family_sum_ge0_97'):.2f}", pbn,
        "a ramp at the copy with a flat family sum = reads crossing the true junction are placed at another copy", "this table")
    add(S, "spacer depth at the copy divided by the barrier expectation r(d)", "PacBio",
        "r(d) = sum(min(L, d)) / sum(L), all subread lengths; d = distance to gap 1",
        f"median {np.median(bc):.2f} (windows {bc.min():.2f}-{bc.max():.2f}); r(1 kb) {rfun(1000):.2f}, r(5 kb) {rfun(5000):.2f}, "
        f"r(10 kb) {rfun(10000):.2f}, r(19 kb) {rfun(19000):.2f}", pbn,
        "model: no aligned molecule continues past gap 1 at this copy", "r2_tmul_spacer_copies.tsv")
    rr = [r for r in spl if r["start"] >= SPACER[1] - 9999]
    n_tail = sum(r["unaligned_read_bp_beyond_gap_side_end"] >= 1000 for r in spacer_end_rows)
    tail_to = collections.Counter()
    for r in spacer_end_rows:
        if r["unaligned_read_bp_beyond_gap_side_end"] >= 1000:
            oth = [o.split(":") for o in r["other_alignments_of_read"].split(";") if o != "none"]
            oth = [o for o in oth if int(o[0].split("-")[1]) - int(o[0].split("-")[0]) >= 1000]
            tail_to["; ".join(sorted({copy_class(o[2], int(o[3].split("-")[0]), 0) for o in oth})) or "no other alignment >= 1 kb"] += 1
    add(S, "molecule ends in the last 10 kb before gap 1", "PacBio", "alignments ending in a window with < 300 read bp beyond",
        f"{sum(r['pb_molecule_ends_in_window'] for r in rr)} ends; end fraction per window "
        f"{min(r['pb_end_fraction'] for r in rr):.2f}-{max(r['pb_end_fraction'] for r in rr):.2f}",
        f"control: {GS['ctrl_end_frac']:.3f} of reads covering a 1-kb control window end in it", "", "spacer_end_reads.tsv")
    add(S, "reads ending in the last 10.5 kb before gap 1 with >= 1 kb of read beyond the alignment", "PacBio", "genome PAF",
        f"{n_tail} of {len(spacer_end_rows)} reads; their next alignment: " +
        ("; ".join(f"{k} {v}" for k, v in tail_to.items()) or "none"), "count",
        "a read continuing past the assembled spacer end would carry a tail", "spacer_end_reads.tsv")
    # baseline definition
    w = GS["windows"]; b = GS["busco"]
    pbw = np.array([x["pb_d0"] for x in w]) / PB_BASE; pbb = np.array([x["pb_d0"] for x in b]) / PB_BASE
    ilw = np.array([x["il_ratio"] for x in w])
    ok = ilw > 0
    add(S, "baseline definition: non-coding single-copy windows relative to the BUSCO-CDS baseline", "both",
        "500 random 2-kb windows of script 72 (>= 90 % unique 25-mers), PacBio genome depth MAPQ >= 0",
        f"PacBio windows {np.median(pbw):.3f} (5-95 % {np.percentile(pbw, 5):.2f}-{np.percentile(pbw, 95):.2f}); PacBio on the "
        f"Illumina BUSCO-CDS set {np.median(pbb):.3f}; Illumina k-mer windows {np.median(ilw):.3f} "
        f"(5-95 % {np.percentile(ilw, 5):.2f}-{np.percentile(ilw, 95):.2f}); per-window Illumina / PacBio "
        f"{np.median(ilw[ok] / pbw[ok]):.3f}", "spread given",
        "a technology-specific offset of non-coding sequence relative to CDS shifts every ratio of that technology",
        "genome_scan.json")
    ctx["baseline"] = dict(pb_win=float(np.median(pbw)), pb_busco=float(np.median(pbb)), il_win=float(np.median(ilw)),
                           il_over_pb=float(np.median(ilw[ok] / pbw[ok])))
    # J
    for t, (a_, b_) in (("J18|J_arm1", J_ARM1), ("J18|J_arm2", J_ARM2)):
        xk = np.array([(rd.get(k, 0) / ibase, asm.get(k, 0)) for _, k in kq[t]])
        uu = xk[xk[:, 1] == 1, 0]
        add(S, f"{t.split('|')[1]}: its own (assembly-unique) 25-mers", "Illumina", "median g of c = 1 25-mers",
            f"{np.median(uu):.2f} (n = {len(uu)})", iln, "copies of this assembled J's own variants", "kmers.tsv.gz")
    add(S, "inner J: depth at J_arm1 + J_arm2 (reads split between the two assembled inner J copies)", "PacBio",
        "genome PAF MAPQ >= 0", f"{med(j1, 'pb_depth_mq0') + med(j2, 'pb_depth_mq0'):.2f} (J_arm1 {med(j1, 'pb_depth_mq0'):.2f} "
        f"+ J_arm2 {med(j2, 'pb_depth_mq0'):.2f}); probe2 family >= 0.97 J_arm1 windows {med(j1, 'pb_probe2_family_ge0_97'):.2f}",
        pbn, "", "r2_tmul_spacer_copies.tsv")
    js = {r["key"]: r for r in csv.DictReader((ln for ln in open(RES / "r2_tmul_pacbio_array_summary.tsv")
                                                if not ln.startswith("#")), delimiter="\t")}
    add(S, "inner J typed on reads (script 66)", "PacBio", "J typing of whole read segments, score margin >= 30",
        "; ".join(f"{k.replace('jtype_reads_', '')}: {js[k]['value']} reads ({js[k]['definition']})"
                  for k in js if k.startswith("jtype_reads_")), "count", "", "r2_tmul_pacbio_array_summary.tsv")


# ====================================================================== stage main, part 2: units
NONARRAY = {"X1": 0.7665, "X4": 0.3004, "X2": 0.3038, "X3": 0.9678}   # refunit_coverage, r2_xsp_18K_tmul_units.tsv


def unit_part(ctx):
    rng = ctx["rng"]; PC = ctx["PC"]; bam = ctx["bam"]; ibase = ctx["ibase"]
    inull_lo, inull_hi = ctx["inull_lo"], ctx["inull_hi"]
    c, c80, cc, cmed, clean = PC["c"], PC["c80"], PC["cc"], PC["cmed"], PC["clean"]
    U = {d["unit_id"]: d for d in csv.DictReader((ln for ln in open(RES / "r2_xsp_18K_tmul_units.tsv")
                                                   if not ln.startswith("#")), delimiter="\t")}
    for k in NONARRAY:
        assert abs(float(U[k]["refunit_coverage"]) - NONARRAY[k]) < 1e-3, k
    iln = f"Illumina k-mer per-gene null 2.5-97.5 % {inull_lo:.2f}-{inull_hi:.2f}"
    S = "b. array units"
    # ---- whole-unit estimators
    ukq, uasm, urd = illumina_kmers({"UNIT18|A1-2"})
    u = np.array([(o + 1, urd.get(k, 0) / ibase, uasm.get(k, 0)) for o, k in ukq["UNIT18|A1-2"]])
    wm = np.array(list(PC["wmean_m"].values())) / PC["pooled_m"]
    ue_all = PC["ab"] / UL / PC["pooled_m"]; ue80 = PC["ab80"] / UL / PC["pooled_m"]
    pq = np.percentile(wm, [5, 95])
    add(S, "all unit-like sequence, unit-equivalents (whole unit)", "PacBio",
        "aligned bases on the unit probe / 5,366 / control aligned bases per bp (repeat-masked)",
        f"{ue_all:.2f} (hits >= 0.80 identity {ue80:.2f}); interval from the control spread 5-95 % "
        f"{ue_all / pq[1]:.2f}-{ue_all / pq[0]:.2f}; median-coverage version {np.median(c) / cmed:.2f}",
        f"control windows (masked means / pooled) 5-95 % {pq[0]:.2f}-{pq[1]:.2f}; {PC['frac_masked']:.3f} of control "
        "positions masked as repeats", "estimator closest to the Illumina all-25-mer one (mean over the unit)",
        "tmul_pacbio/probe/*.probe.paf.gz")
    add(S, "all unit-like sequence identical at 25-mer level (whole unit)", "Illumina", "25-mers of A1-2: median / mean g",
        f"{np.median(u[:, 1]):.2f} / {np.mean(u[:, 1]):.2f} (assembly c median {np.median(u[:, 2]):.0f}, mean {np.mean(u[:, 2]):.2f})",
        f"{iln}; interval of the median {np.median(u[:, 1]) / inull_hi:.2f}-{np.median(u[:, 1]) / inull_lo:.2f}",
        "copies > ~4 % diverged (X2 0.89, X3 0.91 to the unit) share few 25-mers and are not counted", "tmul/kmer/*")
    # array units by subtraction of the single non-array copies (each at one copy; X5 = 0 reads, not real)
    pb_arr = ue_all - sum(NONARRAY.values()); pb_arr80 = ue80 - NONARRAY["X1"] - NONARRAY["X4"]
    il_arr = np.mean(u[:, 1]) - NONARRAY["X1"] - NONARRAY["X4"]
    add(S, "array units = unit-equivalents minus the single non-array copies", "PacBio", "aligned-bases estimator",
        f"{pb_arr:.2f} (all hits minus X1 0.77 + X4 0.30 + X2 0.30 + X3 0.97); {pb_arr80:.2f} (hits >= 0.80, "
        f"minus X1 + X4 only)", f"control spread 5-95 % -> {pb_arr / pq[1]:.2f}-{pb_arr / pq[0]:.2f}",
        "one definition for both technologies: whole-unit equivalents minus non-array copies seen by that technology",
        "this table")
    add(S, "array units = unit-equivalents minus the single non-array copies", "Illumina", "mean g of A1-2 25-mers",
        f"{il_arr:.2f} (minus X1 0.77 + X4 0.30; X2/X3 not counted by 25-mers)",
        f"{iln} -> {il_arr / inull_hi:.2f}-{il_arr / inull_lo:.2f}", "as above", "this table")
    ctx["ue"] = dict(pb_all=ue_all, pb80=ue80, il_med=float(np.median(u[:, 1])), il_mean=float(np.mean(u[:, 1])),
                     pb_arr=pb_arr, pb_arr80=pb_arr80, il_arr=float(il_arr), pq=pq)
    # ---- segments (unit positions of the T. multiceps reference unit A1-2)
    segs = [(1, 172, "complete array units only"), (173, 1253, "+ A1-1 (from 173) + X3 (0.91, from 174)"),
            (1254, 1475, "+ X1 and X5 (from 1254)"), (1476, 3736, "+ A2-1 (assembled from 1476)"),
            (3755, 5366, "+ X2 (from 3737) + X4 (from 3755)")]
    cvals = [(k, v, PC["masked"][k]) for k, v in cc.items()]
    useg = []
    for a, b, lab in segs:
        n_pos = b - a + 1
        nul = []
        while len(nul) < 2000:
            k, v, m = cvals[rng.integers(len(cvals))]
            i = int(rng.integers(0, len(v) - n_pos))
            if not m[i:i + n_pos].all():
                continue
            nul.append(float(np.median(v[i:i + n_pos])) / cmed)
        nul = np.array(nul)
        x = u[(u[:, 0] >= a) & (u[:, 0] + 24 <= b)]
        inul = busco_segment_null(len(x), ibase, rng, 1000) if len(x) >= 20 else np.array([np.nan])
        useg.append(dict(unit_positions=f"{a}-{b}", classes=lab, n_positions=n_pos,
                         pacbio_copies=float(np.median(c[a - 1:b])) / cmed,
                         pacbio_copies_identity_ge0_80=float(np.median(c80[a - 1:b])) / cmed,
                         pacbio_null_q5=float(np.percentile(nul, 5)), pacbio_null_q95=float(np.percentile(nul, 95)),
                         illumina_n_kmers=len(x), illumina_copies_all_kmers=float(np.median(x[:, 1])),
                         illumina_c_asm_median=float(np.median(x[:, 2])),
                         illumina_null_q2_5=float(np.nanpercentile(inul, 2.5)),
                         illumina_null_q97_5=float(np.nanpercentile(inul, 97.5))))
    tsv(OUT / "unit_segments.tsv", useg, list(useg[0].keys()),
        "unit-position segments of A1-2: PacBio probe coverage (median) / control median; Illumina median g of A1-2 25-mers "
        "inside the segment; segment-length-matched nulls (PacBio: repeat-masked control sub-windows 5-95 %; Illumina: "
        "BUSCO-CDS unique 25-mer runs 2.5-97.5 %)")
    for d in useg:
        add(S, f"unit positions {d['unit_positions']} ({d['classes']})", "PacBio", "unit-probe coverage (median), all reads",
            f"{d['pacbio_copies']:.2f} (hits >= 0.80: {d['pacbio_copies_identity_ge0_80']:.2f})",
            f"segment null 5-95 % {d['pacbio_null_q5']:.2f}-{d['pacbio_null_q95']:.2f}", "", "unit_segments.tsv")
        add(S, f"unit positions {d['unit_positions']} ({d['classes']})", "Illumina", "25-mers of A1-2 (median)",
            f"{d['illumina_copies_all_kmers']:.2f} (assembly c {d['illumina_c_asm_median']:.0f}; n = {d['illumina_n_kmers']})",
            f"segment null 2.5-97.5 % {d['illumina_null_q2_5']:.2f}-{d['illumina_null_q97_5']:.2f}", "", "unit_segments.tsv")
    Sg = {d["unit_positions"]: d for d in useg}
    ctx["useg"] = Sg
    # ---- per-position profile: is the Illumina excess position-specific?
    useq = X.faidx(G, "LG5:18184033-18189398")
    flank = X.faidx(G, "LG5:18183533-18189898")         # +-500 bp so that bins near the unit ends get a full GC window
    W = [(x["gc"], x["il_ratio"], x["pb_d0"] / PB_BASE) for x in ctx["GS"]["windows"] if x["il_ratio"] > 0]
    gcw = np.array([w[0] for w in W]); lw_il = np.log2([w[1] for w in W]); lw_pb = np.log2([max(w[2], 1e-3) for w in W])
    s_il, i_il = np.polyfit(gcw, lw_il, 1); s_pb, i_pb = np.polyfit(gcw, lw_pb, 1)
    prof = []
    for bs in range(0, UL, 100):
        be = min(bs + 100, UL)
        x = u[(u[:, 0] > bs) & (u[:, 0] <= be)]
        mid = 500 + (bs + be) // 2
        win = flank[max(0, mid - 200):mid + 200]
        g = (win.count("G") + win.count("C")) / max(1, len(win) - win.count("N"))
        il = float(np.median(x[:, 1])) if len(x) else float("nan")
        prof.append(dict(bin_start=bs + 1, bin_end=be, gc_400bp=g, pacbio_copies=float(np.median(c[bs:be])) / cmed,
                         pacbio_copies_ge0_80=float(np.median(c80[bs:be])) / cmed, illumina_copies=il,
                         illumina_expected_single_copy_at_gc=2 ** (i_il + s_il * g),
                         illumina_copies_gc_corrected=il / 2 ** (i_il + s_il * g) if np.isfinite(il) else float("nan"),
                         c_asm_median=float(np.median(x[:, 2])) if len(x) else float("nan"),
                         illumina_over_pacbio=il / (float(np.median(c[bs:be])) / cmed) if np.isfinite(il) else float("nan")))
    tsv(OUT / "unit_profile_bins.tsv", prof, list(prof[0].keys()),
        "100-bp bins of the T. multiceps reference unit (A1-2): PacBio probe coverage / control median, Illumina median g, GC "
        "of a 400-bp window (fragment scale), Illumina single-copy expectation at that GC from the 500 random windows "
        f"(log2 ratio = {i_il:.3f} + {s_il:.3f} x GC; PacBio {i_pb:.3f} + {s_pb:.3f} x GC)")
    P = np.array([[p["pacbio_copies"], p["illumina_copies"], p["gc_400bp"], p["c_asm_median"],
                   p["illumina_copies_gc_corrected"]] for p in prof])
    okb = np.isfinite(P[:, 1])
    r_pi = float(np.corrcoef(P[okb, 0], P[okb, 1])[0, 1])
    rr = P[okb, 1] / P[okb, 0]
    add(S, "per-100-bp-bin profile along the unit: Illumina / PacBio", "both", "54 bins; unit_profile_bins.tsv",
        f"Illumina/PacBio median {np.median(rr):.2f} (bins 5-95 % {np.percentile(rr, 5):.2f}-{np.percentile(rr, 95):.2f}); "
        f"PacBio bins {np.min(P[okb, 0]):.2f}-{np.max(P[okb, 0]):.2f}, Illumina bins {np.min(P[okb, 1]):.2f}-{np.max(P[okb, 1]):.2f}; "
        f"Pearson r between the two profiles {r_pi:.2f}", "descriptive",
        "a uniform ratio = a scale difference; a varying one = position-specific bias of one technology", "unit_profile_bins.tsv")
    gcu = (useq.count("G") + useq.count("C")) / len(useq)
    add(S, "GC: unit vs random windows; expected Illumina single-copy ratio at the unit's GC", "both",
        "least squares log2(ratio) on GC over the 500 random windows (Illumina k-mers, PacBio depth)",
        f"unit GC {gcu:.3f}; window GC median {np.median(gcw):.3f}; Illumina expected {2 ** (i_il + s_il * gcu):.2f}, PacBio "
        f"expected {2 ** (i_pb + s_pb * gcu):.2f}; GC-corrected Illumina bins: median {np.nanmedian(P[okb, 4]):.2f}",
        "descriptive", "a GC effect would make the Illumina/PacBio bin ratio follow bin GC", "unit_profile_bins.tsv")
    ctx["gc"] = dict(unit=gcu, il_exp=2 ** (i_il + s_il * gcu), pb_exp=2 ** (i_pb + s_pb * gcu), r_pi=r_pi,
                     ratio_med=float(np.median(rr)))
    # ---- unit-only reads: are they lost by the genome mapping?
    ualn = load_paf_lines(OUT / "unit_reads.genome.paf.gz")
    uo = []
    for rdn, hs in clean.items():
        covd = sum(b - a for a, b in merge_iv([(h["qs"], h["qe"]) for h in hs]))
        if covd >= 0.8 * hs[0]["ql"]:
            uo.append(rdn)
    n_map = sum(1 for r in uo if r in ualn)
    in_arr = sum(1 for r in uo if any(a["t"] == "LG5" and a["te"] > 18177141 and a["ts"] < 18260203 for a in ualn.get(r, [])))
    elsewhere = collections.Counter(copy_class(a["t"], a["ts"] + 1, a["te"]) for r in uo for a in ualn.get(r, [])
                                    if not (a["t"] == "LG5" and a["te"] > 18177141 and a["ts"] < 18260203))
    aligned_frac = [sum(b - a for a, b in merge_iv([(x["qs"], x["qe"]) for x in ualn[r]])) / ualn[r][0]["ql"]
                    for r in uo if r in ualn]
    add(S, "reads made of unit sequence only (unit hits cover >= 80 % of the read)", "PacBio",
        "unit-probe hits vs genome PAF of the same reads",
        f"{len(uo)} reads; {n_map} with a genome alignment ({n_map / max(1, len(uo)):.3f}); {in_arr} placed in the assembled "
        f"array; elsewhere: " + ("; ".join(f"{k} {v}" for k, v in elsewhere.most_common(5)) or "none") +
        f"; median aligned fraction of read {np.median(aligned_frac) if aligned_frac else float('nan'):.2f}", "count",
        "the probe estimator uses all reads (no bait, no genome mapping), so a mapping loss lowers only the "
        "assembly-based depth (5.42)", "unit_reads.genome.paf.gz")
    # ---- junctions on PacBio reads
    ht = x4 = inv_other = 0; ht_mol, x4_mol = set(), set(); inv_desc = []
    for rdn, hs in clean.items():
        for h1, h2 in zip(hs, hs[1:]):
            if h2["qs"] - h1["qe"] > 300:
                continue
            if h1["st"] == h2["st"]:
                end1, start2 = (h1["te"], h2["ts"]) if h1["st"] == "+" else (h2["te"], h1["ts"])
                if end1 >= UL - 150 and start2 <= 150 and h1["te"] - h1["ts"] >= 1000 and h2["te"] - h2["ts"] >= 1000:
                    ht += 1; ht_mol.add(rdn)
            else:
                ps = sorted([h1, h2], key=lambda h: h["ts"])
                if 3600 <= ps[1]["ts"] <= 3900 and 100 <= ps[0]["ts"] <= 300:
                    x4 += 1; x4_mol.add(rdn)
                else:
                    inv_other += 1; inv_desc.append(f"{rdn}:{h1['ts']}-{h1['te']}{h1['st']}|{h2['ts']}-{h2['te']}{h2['st']}")
    tot = collections.Counter()
    for r in RUNS:
        with gzip.open(PB / "probe" / f"{r}.probe.paf.gz", "rt") as fh:
            for ln in fh:
                f = ln.split("\t")
                if f[5].startswith("ctrl_") and "tp:A:P" in ln:
                    mid = int(f[6]) // 2
                    if int(f[7]) <= mid - 1000 and int(f[8]) >= mid + 1000:
                        tot[f[5]] += 1
    sp = np.array([tot.get(k, 0) for k in cc.keys()], dtype=float)
    exp = float(np.median(sp))
    ctx["ht"] = ht / exp
    add(S, "head-to-tail unit|unit junctions on reads", "PacBio", "consecutive same-strand unit hits >= 1 kb, end >= 5,216 -> start <= 150",
        f"{ht} junctions ({len(ht_mol)} reads) = {ht / exp:.2f} junction copies -> array units {ht / exp + 1:.2f}",
        f"single-copy expectation {exp:.0f} reads spanning a control point by >= 1 kb each side (5-95 % "
        f"{np.percentile(sp, 5):.0f}-{np.percentile(sp, 95):.0f})", "an array of n units has n - 1 junctions", "probe PAF")
    add(S, "X4-type inverted junctions (unit ~3,755 | unit ~173) on reads", "PacBio", "adjacent opposite-strand unit hits",
        f"{x4} ({len(x4_mol)} reads) = {x4 / exp:.2f} junction copies (X4|A1-1 + X2|X3, both assembled)",
        f"single-copy expectation {exp:.0f}", "", "probe PAF")
    add(S, "other inverted unit|unit junctions on reads", "PacBio", "adjacent (< 300 bp) opposite-strand unit hits",
        f"{inv_other} ({'; '.join(inv_desc[:5])})", "count", "a second inverted arm meeting arm 1 would add such junctions", "probe PAF")

    def span_reads(cn_, pos, mq=0):
        n = 0
        for r in bam.fetch(cn_, pos - 1, pos):
            if r.is_unmapped or r.is_secondary or r.is_duplicate or r.mapping_quality < mq:
                continue
            if r.reference_start <= pos - 31 and r.reference_end >= pos + 30:
                n += 1
        return n
    ht_pos = [int(U[f"A1-{i}"]["aln_end"]) for i in range(1, 5)] + [int(U[f"A2-{i}"]["aln_start"]) - 1 for i in range(2, 6)]
    ht_reads = sum(span_reads("LG5", p + 1) for p in ht_pos)
    bpts = []
    for r in csv.DictReader(open(IL / "kmer" / "targets.tsv"), delimiter="\t"):
        if r["target_class"] == "busco_cds":
            bl = blocks(r["blocks"]); a, b = bl[len(bl) // 2]; bpts.append((r["contig"], (a + b) // 2))
    bvals = np.array([span_reads(cn_, p) for cn_, p in bpts[:300]], dtype=float)
    bexp = float(np.median(bvals)); bq = np.percentile(bvals / bexp, [2.5, 97.5])
    ctx["ht_il"] = ht_reads / bexp
    add(S, "head-to-tail junctions (8 assembled), reads spanning >= 30 bp each side", "Illumina", "bwa-mem2, MAPQ >= 0",
        f"{ht_reads} reads = {ht_reads / bexp:.2f} junction copies -> array units {ht_reads / bexp + 1:.2f}",
        f"BUSCO point expectation {bexp:.0f} reads; point null 2.5-97.5 % {bq[0]:.2f}-{bq[1]:.2f}", "", "tmul/bam")
    # ---- mapping decomposition
    nd = [r for r in csv.DictReader((ln for ln in open(RES / "r2_xsp_named_type_depth.tsv") if not ln.startswith("#")),
                                    delimiter="\t") if r["species"] == "tmul" and r["mapq_min"] == "0"
          and r["target_id"].startswith("UNITEQ|")]
    nd = {r["target_id"].split("|", 1)[1]: float(r["depth_ratio"]) for r in nd}
    asm_all = sum(float(d["refunit_coverage"]) for d in U.values())
    asm_arms = sum(float(d["refunit_coverage"]) for k, d in U.items() if k.startswith("A"))
    ctx["map"] = dict(all=nd["all unit-like copies"], arms=nd["both arms (array units)"], asm_all=asm_all, asm_arms=asm_arms)
    add(S, "mapping 'both arms' value vs all unit-like copies x assembled share", "Illumina", "r2_xsp_named_type_depth.tsv, MAPQ >= 0",
        f"both arms {nd['both arms (array units)']:.2f}; all unit-like {nd['all unit-like copies']:.2f} x assembled share "
        f"{asm_arms:.2f}/{asm_all:.2f} = {nd['all unit-like copies'] * asm_arms / asm_all:.2f}", "descriptive",
        "MAPQ-0 reads are placed at random among identical copies, so the arm sum is the total scaled by the assembly's "
        "arm share and is not an independent count of array units", "r2_xsp_named_type_depth.tsv; r2_xsp_18K_tmul_units.tsv")
    # ---- Illumina soft clips and discordant mates along the unit: do the position-specific Illumina excesses have edges?
    clip = np.zeros(UL + 2); disc = np.zeros(UL + 2); tot_r = np.zeros(UL + 2)
    arms = [k for k in U if k.startswith("A")]
    for k in arms:
        d = U[k]; a0, b0, st = int(d["aln_start"]), int(d["aln_end"]), d["strand"]
        q0, q1 = int(d["refunit_q_start"]), int(d["refunit_q_end"])

        def upos(g):
            return q0 + (g - a0) if st == "+" else q1 - (g - a0)
        for r in bam.fetch("LG5", a0 - 1, b0):
            if r.is_unmapped or r.is_secondary or r.is_supplementary or r.is_duplicate:
                continue
            if not (a0 <= r.reference_start + 1 and r.reference_end <= b0):
                continue
            mid = upos((r.reference_start + r.reference_end) // 2)
            if 1 <= mid <= UL:
                tot_r[mid] += 1
                if r.is_paired and not r.mate_is_unmapped and (r.next_reference_name != "LG5" or
                                                                 not (18090000 <= r.next_reference_start <= 18270000)):
                    disc[mid] += 1
            ct = r.cigartuples
            for side, (op, n) in (("L", ct[0]), ("R", ct[-1])):
                if op == 4 and n >= 20:
                    g = r.reference_start + 1 if side == "L" else r.reference_end
                    p = upos(g)
                    if 1 <= p <= UL:
                        clip[p] += 1
    cp = [dict(bin_start=bs + 1, reads=int(tot_r[bs + 1:bs + 101].sum()), clipped_reads_with_clip_point_in_bin=int(clip[bs + 1:bs + 101].sum()),
               pairs_with_mate_outside_the_18K_region=int(disc[bs + 1:bs + 101].sum())) for bs in range(0, UL, 100)]
    for x, p in zip(cp, prof):
        x["illumina_over_pacbio"] = p["illumina_over_pacbio"]
    tsv(OUT / "unit_clip_profile.tsv", cp, list(cp[0].keys()),
        "Illumina SRR3103080 reads inside the 10 assembled array units, by unit position (reference-unit frame): reads "
        "(primary, not duplicate) by midpoint, soft clips >= 20 bp by clip point, pairs whose mate maps outside "
        "LG5:18.09-18.27 Mb by read midpoint")
    cr = np.array([x["clipped_reads_with_clip_point_in_bin"] for x in cp], float)
    dr = np.array([x["pairs_with_mate_outside_the_18K_region"] / max(1, x["reads"]) for x in cp])
    hi_bins = [x["bin_start"] for x in cp if np.isfinite(x["illumina_over_pacbio"]) and x["illumina_over_pacbio"] >= 1.3]
    inner_b = [i for i, x in enumerate(cp) if 300 < x["bin_start"] < 5100]       # bins away from the unit ends
    nr = np.array([cp[i]["reads"] for i in inner_b], float)
    r_map_il = float(np.corrcoef(nr, [prof[i]["illumina_copies"] for i in inner_b])[0, 1])
    r_map_pb = float(np.corrcoef(nr, [prof[i]["pacbio_copies"] for i in inner_b])[0, 1])
    ctx["bump"] = dict(r_map_il=r_map_il, r_map_pb=r_map_pb, bins=hi_bins)
    add(S, "Illumina excess bins (Illumina/PacBio >= 1.3): soft-clip points and mates outside the 18K region", "Illumina",
        "bwa-mem2 reads inside the 10 assembled array units, by unit position",
        f"excess bins {', '.join(map(str, hi_bins))}; clip points per bin: median {np.median(cr):.0f} (max {cr.max():.0f} at "
        f"{cp[int(cr.argmax())]['bin_start']}); in excess bins {np.median([cr[(b - 1) // 100] for b in hi_bins]):.0f}; mates "
        f"outside per read: median {np.median(dr):.3f}, excess bins {np.median([dr[(b - 1) // 100] for b in hi_bins]):.3f}; "
        f"Pearson r of mapped reads per bin (bins 301-5100) with the Illumina k-mer profile {r_map_il:.2f}, with the PacBio "
        f"profile {r_map_pb:.2f}",
        "descriptive", "unassembled partial copies would leave clip points / outside mates at the edges of the excess bins",
        "unit_clip_profile.tsv")
    # ---- own k-mers of the non-array copies
    okq, oasm, ord_ = illumina_kmers({f"UNIT18|{k}" for k in ("X1", "X2", "X3", "X4", "X5")})
    for t in ("X1", "X2", "X3", "X4", "X5"):
        v = np.array([ord_.get(k, 0) / ibase for _, k in okq[f"UNIT18|{t}"] if oasm.get(k, 0) == 1])
        add(S, f"{t}: its own (assembly-unique) 25-mers", "Illumina", "median g of c = 1 25-mers",
            f"{np.median(v):.2f} (n = {len(v)})" if len(v) >= 20 else f"not measurable (n = {len(v)})", iln,
            "copies of this assembled copy's own variants", "tmul/kmer/*")


def reconcile(ctx):
    S = "c. reconciled"
    Sg, ue, b, gc, mp = ctx["useg"], ctx["ue"], ctx["baseline"], ctx["gc"], ctx["map"]
    p1 = Sg["1-172"]["pacbio_copies"] + 1; i1 = Sg["1-172"]["illumina_copies_all_kmers"] + 1
    p173 = Sg["173-1253"]["pacbio_copies_identity_ge0_80"]; i173 = Sg["173-1253"]["illumina_copies_all_kmers"]
    pb_vals = {"positions 1-172 + 1": p1, "HT junctions + 1": ctx["ht"] + 1, "aligned bases minus non-array": ue["pb_arr"],
               "aligned bases (>= 0.80) minus X1, X4": ue["pb_arr80"]}
    il_vals = {"positions 1-172 + 1": i1, "HT junction reads + 1": ctx["ht_il"] + 1,
               "mean 25-mer g minus X1, X4": ue["il_arr"], "positions 173-1253": i173}
    add(S, "array units per haploid genome", "PacBio", "four definitions",
        "; ".join(f"{k} {v:.2f}" for k, v in pb_vals.items()) + "; assembly-based depth (script 66) 5.42",
        "per definition above", "", "this table")
    add(S, "array units per haploid genome", "Illumina", "four definitions + mapping",
        "; ".join(f"{k} {v:.2f}" for k, v in il_vals.items()) +
        f"; mapping 'both arms' {mp['arms']:.2f} (= all unit-like {mp['all']:.2f} x {mp['asm_arms']:.2f}/{mp['asm_all']:.2f})",
        "per definition above", "", "this table")
    il_win = b["il_win"]; pb_win = b["pb_win"]
    add(S, "array units, Illumina values re-expressed on a non-coding (random-window) baseline", "Illumina",
        f"value / {il_win:.3f} (Illumina random windows relative to BUSCO CDS); PacBio values / {pb_win:.3f}",
        "Illumina " + "; ".join(f"{k} {v / il_win:.2f}" for k, v in il_vals.items()) + " | PacBio " +
        "; ".join(f"{k} {v / pb_win:.2f}" for k, v in pb_vals.items()), "as above",
        "tests whether the offset is a baseline-definition effect", "this table")
    lo = min(list(pb_vals.values()) + list(il_vals.values())); hi = max(list(pb_vals.values()) + list(il_vals.values()))
    add(S, "array units: reconciled range", "both", "range over the eight definitions",
        f"{lo:.1f}-{hi:.1f}; same definition (1-172 + 1): PacBio {p1:.1f}, Illumina {i1:.1f}; whole unit minus non-array: "
        f"PacBio {ue['pb_arr']:.1f}, Illumina {ue['il_arr']:.1f}; Illumina/PacBio profile ratio {gc['ratio_med']:.2f}",
        "each value carries its technology's null (+-25-35 %)", "see README / headlines for the statement", "this table")
    ctx["recon"] = dict(lo=lo, hi=hi, p1=p1, i1=i1, pb_vals=pb_vals, il_vals=il_vals)


def stage_main():
    ctx = dict(rng=np.random.default_rng(SEED))
    ctx["ibase"], ctx["inull_lo"], ctx["inull_hi"], ctx["iwin50"] = kqc()
    ctx["ib"] = il_baselines()
    ctx["bam"] = pysam.AlignmentFile(str(IL / "bam" / f"{IRUN}.bam"))
    log("probe coverage (65 PAF)")
    ctx["PC"] = probe_cov()
    log("genome scan")
    ctx["GS"] = genome_scan(set(ctx["PC"]["clean"]))
    ctx["al"] = load_paf_lines(OUT / "region_reads.genome.paf.gz")
    ctx["D"] = depth_arrays(ctx["al"])
    log("placements (baited re-map with secondaries)")
    ctx["DP"], ctx["DSo"], ctx["DA"], n_p, n_s = placements()
    ctx["rfun"], n_sub = barrier_model()
    ctx["W"] = windows(); ctx["WC"] = window_copies(ctx["W"])
    log("probe2 coverage")
    ctx["P2C"] = probe2_cov()
    spacer_part(ctx)
    log("units")
    unit_part(ctx)
    reconcile(ctx)
    cols = ["section", "quantity", "technology", "method", "estimate", "null_or_interval", "definition", "source"]
    tsv(RES / "r2_tmul_array_reconciliation.tsv", REC, cols,
        "76_tmul_reconcile.py main: reconciliation of PacBio (SRR6902695-97) and Illumina (SRR3103080) at the T. multiceps "
        "To18 array; copy numbers per haploid genome with their nulls; definitions in the script header and the README "
        f"(README_r2_xspecies_reconcile_thyd.md). Baited re-map: {n_p} primary/supplementary and {n_s} secondary lines; "
        f"probe2: {ctx['P2C']['n_used']} of {ctx['P2C']['n_lines']} PAF lines used (primary, >= 500 columns); "
        f"{n_sub} subreads in the barrier model.")
    json.dump(dict(recon=ctx["recon"], ue={k: (list(v) if isinstance(v, np.ndarray) else v) for k, v in ctx["ue"].items()},
                   baseline=ctx["baseline"], gc=ctx["gc"], map=ctx["map"], ht=ctx["ht"], ht_il=ctx["ht_il"],
                   bump=ctx["bump"]),
              open(OUT / "main_summary.json", "w"), indent=1, default=float)
    log(f"wrote {len(ctx['rows'])} windows and {len(REC)} reconciliation rows")


# ====================================================================== stage architecture (Task 2)
GEN = {"tmul": G, "tsag": REPO / "data/antigen_family/genomes/tsag.fa", "tasi": REPO / "data/antigen_family/genomes/tasi.fa",
       "tsol_mex": REPO / "data/antigen_family/genomes_tsol/tsol_mex.fa"}
SPN = {"tmul": "T. multiceps", "tsag": "T. saginata", "tasi": "T. asiatica", "tsol_mex": "T. solium (Mexico assembly)"}


def t2q(rec, tpos):
    """1-based target position -> 1-based query position through the cg tag (deleted target base -> next query base)."""
    ops = X.cigar_ops(rec["cg"]); t = rec["tstart"]
    q = rec["qstart"] if rec["strand"] == "+" else rec["qend"]
    for n, op in ops:
        if op in "M=X":
            if t < tpos <= t + n:
                return q + (tpos - t) if rec["strand"] == "+" else q - (tpos - t) + 1
            q = q + n if rec["strand"] == "+" else q - n
            t += n
        elif op == "I":
            q = q + n if rec["strand"] == "+" else q - n
        elif op in "DN":
            if t < tpos <= t + n:
                return q + 1 if rec["strand"] == "+" else q
            t += n
    return None


def local_ident(rec, a, b):
    """matches / columns of the part of an --eqx alignment whose target lies in [a, b] (1-based)."""
    ops = X.cigar_ops(rec["cg"]); t = rec["tstart"]; m = cols = 0
    for n, op in ops:
        if op in "=X":
            lo, hi = max(t + 1, a), min(t + n, b)
            if hi >= lo:
                cols += hi - lo + 1; m += (hi - lo + 1) if op == "=" else 0
            t += n
        elif op == "I":
            if a <= t <= b:
                cols += n
        elif op in "DN":
            lo, hi = max(t + 1, a), min(t + n, b)
            if hi >= lo:
                cols += hi - lo + 1
            t += n
    return m / cols if cols else float("nan"), cols


def census(jid, lib="SRR646564", ev="split_reads"):
    for r in csv.DictReader(open(RES / "r2_tsol18_junction_census.tsv"), delimiter="\t"):
        if r["junction_id"] == jid and r["library"] == lib and r["evidence_type"] == ev:
            return (f"{r['n']} split reads, {float(r['copies']):.2f} junction copies [{float(r['copies_lo95']):.2f}-"
                    f"{float(r['copies_hi95']):.2f}] (Peru PE SRR646564)")
    return "NA"


def blast_pair(q_seq, s_seq, task="dc-megablast"):
    qa, sa = OUT / "arch_q.fa", OUT / "arch_s.fa"
    X.write_fasta(qa, [("q", q_seq)]); X.write_fasta(sa, [("s", s_seq)])
    out = X.run(["blastn", "-task", task, "-query", qa, "-subject", sa, "-evalue", "1e-5", "-outfmt",
                 "6 qstart qend sstart send pident length bitscore"])
    qa.unlink(); sa.unlink()
    h = [ln.split("\t") for ln in out.splitlines() if ln.strip()]
    return [dict(qs=int(x[0]), qe=int(x[1]), ss=int(x[2]), se=int(x[3]), pid=float(x[4]) / 100, alen=int(x[5]),
                 bits=float(x[6])) for x in h]


def hit_segments(genome, contig):
    """ordered segments of one assembly scaffold from the minimap2 rows of r2_xsp_18K_unit_hits.tsv (T. solium unit
    and flank probes, T. multiceps reference unit for the T. multiceps unit frame); gaps between hits = 'other'."""
    H = [r for r in csv.DictReader((ln for ln in open(RES / "r2_xsp_18K_unit_hits.tsv") if not ln.startswith("#")),
                                   delimiter="\t")
         if r["genome"] == genome and r["contig"] == contig and r["method"].startswith("minimap2")]
    for r in H:
        for k in ("t_start", "t_end", "q_start", "q_end", "aln_columns", "contig_length"):
            r[k] = int(r[k])
        r["identity"] = float(r["identity"])
    clen = H[0]["contig_length"]
    ts = [r for r in H if r["probe"] in ("tsol_unit", "tsol_flank")]
    sel = []
    for h in sorted(ts, key=lambda h: -h["aln_columns"] * h["identity"]):
        if all(min(h["t_end"], o["t_end"]) - max(h["t_start"], o["t_start"]) < 0.2 * min(h["t_end"] - h["t_start"],
                                                                                         o["t_end"] - o["t_start"]) for o in sel):
            sel.append(h)
    sel.sort(key=lambda h: h["t_start"])
    main = max([h for h in sel if h["probe"] == "tsol_unit"], key=lambda h: h["aln_columns"])
    tm = [r for r in H if r["probe"] == "tmul_refunit"]
    seq = pysam.FastaFile(str(GEN[genome])).fetch(contig)
    segs = []
    prev_end = max(0, sel[0]["t_start"] - 1 - 0)
    pieces = []
    if sel[0]["t_start"] > 1:
        pieces.append(("scaffold start", 1, sel[0]["t_start"] - 1, None))
    for i, h in enumerate(sel):
        if i and h["t_start"] > sel[i - 1]["t_end"] + 1:
            pieces.append(("other", sel[i - 1]["t_end"] + 1, h["t_start"] - 1, None))
        pieces.append(("hit", h["t_start"], h["t_end"], h))
    if sel[-1]["t_end"] < clen:
        pieces.append(("scaffold end", sel[-1]["t_end"] + 1, clen, None))
    for kind, a, b, h in pieces:
        nN = seq[a - 1:b].upper().count("N")
        if kind == "hit":
            ul = h["q_end"] - h["q_start"] + 1
            if h["probe"] == "tsol_unit":
                typ = "unit" if ul >= 0.9 * 5363 else "partial unit"
                tsc = f"contig_01408:{h['q_start']}-{h['q_end']}"
                upos = f"T. solium {h['q_start']}-{h['q_end']}"
                ov = [t for t in tm if min(t["t_end"], b) - max(t["t_start"], a) > 0.5 * (b - a)]
                if ov:
                    t = max(ov, key=lambda t: min(t["t_end"], b) - max(t["t_start"], a))
                    upos += f"; T. multiceps frame {t['q_start']}-{t['q_end']} (id {t['identity']:.3f} to the T. multiceps unit)"
            else:
                typ = "flank homolog"
                tsc = f"contig_01408:{5363 + h['q_start']}-{5363 + h['q_end']} (flank {h['q_start']}-{h['q_end']})"
                upos = "NA"
            rel = "same as the main unit" if h["strand"] == main["strand"] else "inverted relative to the main unit"
            segs.append(dict(segment_type=typ, orientation=f"{h['strand']} ({rel})", contig=contig, start=a, end=b,
                             tsol_coords=tsc, unit_positions=upos, identity_to_tsol=h["identity"],
                             note=f"minimap2 asm20 {h['tp']} hit, {h['aln_columns']} columns"
                                  + (f"; {nN} N" if nN else "")))
        else:
            segs.append(dict(segment_type=("gap" if nN > 0.5 * (b - a + 1) else
                                           ("other (no T. solium unit/flank homology)" if kind == "other" else kind)),
                             orientation="NA", contig=contig, start=a, end=b, tsol_coords="NA", unit_positions="NA",
                             identity_to_tsol=None, note=f"{b - a + 1} bp" + (f"; {nN} N" if nN else "")))
    if main["strand"] == "-":
        segs = segs[::-1]
    return segs, main, seq


def stage_architecture():
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    rows = []

    def seg(species, evidence, order, typ, orient, contig, start, end, tsc, upos, ident, note):
        rows.append(dict(species=species, evidence_level=evidence, segment_order=order, segment_type=typ,
                         orientation=orient, contig=contig, start=start, end=end,
                         length=(end - start + 1) if isinstance(start, int) and isinstance(end, int) else None,
                         tsol_homologous_coords=tsc, unit_positions_covered=upos, identity_to_tsol=ident, note=note))
    # ---------------- projection T. multiceps unit frame -> T. solium unit frame
    tmu = X.faidx(G, "LG5:18184033-18189398"); tsu = X.faidx(TSOL_FA, f"{C1408}:1-5363")
    fq, ft = OUT / "arch_tmul_refunit.fa", OUT / "arch_tsol_unit.fa"
    X.write_fasta(fq, [("tmul_refunit", tmu)]); X.write_fasta(ft, [("tsol_unit", tsu)])
    pa = max(X.parse_paf(X.run(["minimap2", "-x", "asm20", "-c", "--eqx", "-t", "1", ft, fq])), key=lambda h: h["alen"])

    def tsolpos(p):
        pr = X.project(pa, p)
        return pr[0] if pr else None
    proj = {p: tsolpos(p) for p in (36, 169, 173, 174, 1254, 1476, 3737, 3755, 3756, 4613, 5065, 5366)}
    # ---------------- T. multiceps: probes vs LG5:18,150,001-18,270,000
    OFF = 18150000
    win = OUT / "arch_tmul_LG5_18.15-18.27.fa"
    X.write_fasta(win, [("LG5w", X.faidx(G, "LG5:18150001-18270000"))])
    pr = OUT / "arch_tsol_probes.fa"
    X.write_fasta(pr, [("tsol_unit", tsu), ("tsol_flank", X.faidx(TSOL_FA, f"{C1408}:5364-18098"))])
    ah = X.parse_paf(X.run(["minimap2", "-x", "asm20", "-c", "--eqx", "-N", "1000", "-p", "0", "-t", "1", win, pr]))
    # swap roles: we need assembly coordinates as 'target' -> the window is the target here already (query = probes)
    U = {d["unit_id"]: d for d in csv.DictReader((ln for ln in open(RES / "r2_xsp_18K_tmul_units.tsv")
                                                   if not ln.startswith("#")), delimiter="\t")}
    flank_hits = [h for h in ah if h["qname"] == "tsol_flank" and h["alen"] >= 1000]
    unit_hits = [h for h in ah if h["qname"] == "tsol_unit" and h["alen"] >= 500]

    def hom(a, b, hits, qoff=0, qlab="contig_01408"):
        best, bo = None, 0
        for h in hits:
            o = min(b, h["tend"] + OFF) - max(a, h["tstart"] + 1 + OFF) + 1
            if o > bo:
                best, bo = h, o
        if not best or bo < 100:
            return "none", None, ""
        lo, hi = max(a, best["tstart"] + 1 + OFF), min(b, best["tend"] + OFF)
        q1, q2 = t2q(best, lo - OFF), t2q(best, hi - OFF)
        idv, cols = local_ident(best, lo - OFF, hi - OFF)
        qq = sorted([q1 + qoff, q2 + qoff])
        return (f"{qlab}:{qq[0]}-{qq[1]} ({'direct' if best['strand'] == '+' else 'inverted'} relative to contig_01408)",
                idv, f"homology over LG5:{lo}-{hi}; {cols} columns")
    # read support from the PacBio region PAF (stage main)
    alr = load_paf_lines(OUT / "region_reads.genome.paf.gz")

    def spanning(pos, flank=500):
        n = n20 = 0
        for lst in alr.values():
            hit = [x for x in lst if x["t"] == "LG5" and x["ts"] <= pos - flank and x["te"] >= pos + flank]
            if hit:
                n += 1; n20 += max(x["mq"] for x in hit) >= 20
        return n, n20
    sumj = json.loads((OUT / "main_summary.json").read_text())
    fh_all = sorted(flank_hits, key=lambda h: h["tstart"])
    outer = [h for h in fh_all if h["tstart"] + 1 + OFF < J_LEFT[0]]
    inner = [h for h in fh_all if h["tstart"] + 1 + OFF >= SPACER[0] - 1000 and h["tend"] + OFF <= SPACER[1]]
    R_out = (min(h["tstart"] for h in outer) + 1 + OFF, max(h["tend"] for h in outer) + OFF)
    R_in = (min(h["tstart"] for h in inner) + 1 + OFF, max(h["tend"] for h in inner) + OFF)
    # identity between the two R copies
    ro = X.faidx(G, f"LG5:{R_out[0] - 25000}-{R_out[1]}"); ri = X.faidx(G, f"LG5:{SPACER[0]}-{SPACER[1]}")
    X.write_fasta(OUT / "arch_Rout.fa", [("R_outer", ro)]); X.write_fasta(OUT / "arch_Rin.fa", [("R_inner", ri)])
    rr = X.parse_paf(X.run(["minimap2", "-x", "asm20", "-c", "--eqx", "-t", "1", OUT / "arch_Rout.fa", OUT / "arch_Rin.fa"]))
    rr_cols = sum(h["alen"] for h in rr); rr_m = sum(h["nmatch"] for h in rr)
    rr_desc = "; ".join(f"spacer {h['qstart'] + SPACER[0]}-{h['qend'] + SPACER[0] - 1} ~ LG5:{h['tstart'] + R_out[0] - 25000}-"
                        f"{h['tend'] + R_out[0] - 25001} ({h['strand']}, {h['identity']:.4f}, {h['alen']} columns)"
                        for h in sorted(rr, key=lambda h: -h["alen"])[:3])
    R_far = min(h["tstart"] for h in rr) + R_out[0] - 25000      # outer-copy homolog of the spacer end at gap 1
    spw = [r for r in csv.DictReader((ln for ln in open(RES / "r2_tmul_spacer_copies.tsv") if not ln.startswith("#")),
                                     delimiter="\t") if r["segment"] in ("spacer", "J_arm1|spacer")]
    nw = len(spw)
    n97w = sum(any(seg.startswith("outer") and float(seg.split("|id=")[1].split("|")[0]) >= 0.97
                   for seg in r["other_copies"].split(";")) for r in spw)
    TM = "T. multiceps"
    LR = "long reads (PacBio molecules of the assembled isolate)"
    tm_segs = [("other (no T. solium homology; outer-copy homolog of the spacer end next to gap 1, >= 0.99)", "-", R_far,
                R_out[0] - 1, "none"),
               ("flank homolog R (outer copy)", "-", R_out[0], R_out[1], "flank"),
               ("J (J_left)", "-", R_out[1] + 1, J_LEFT[1], "none"),
               ("partial unit X4", "-", int(U["X4"]["aln_start"]), int(U["X4"]["aln_end"]), "unit"),
               ("linker", "NA", int(U["X4"]["aln_end"]) + 1, int(U["A1-1"]["aln_start"]) - 1, "none"),
               ("partial unit A1-1 (first array unit)", "+", int(U["A1-1"]["aln_start"]), int(U["A1-1"]["aln_end"]), "unit")]
    tm_segs += [(f"unit {k}", "+", int(U[k]["aln_start"]), int(U[k]["aln_end"]), "unit") for k in ("A1-2", "A1-3", "A1-4", "A1-5")]
    tm_segs += [("J (inner; reads carry the J_arm2 allele here)", "+", J_ARM1[0], R_in[0] - 1, "none"),
                ("flank homolog R (inner copy = spacer)", "+", R_in[0], R_in[1], "flank"),
                ("spacer: other (no T. solium homology; >= 0.99 to the outer R / tig00000413_pilon)", "+", R_in[1] + 1, SPACER[1], "none"),
                ("gap", "NA", GAP1[0], GAP1[1], "none")]
    tm_segs = [x for x in tm_segs if x]
    arm2 = [("J (J_arm2, assembled)", "-", J_ARM2[0], J_ARM2[1], "none")] + \
           [(f"unit {k} (assembled)", "-", int(U[k]["aln_start"]), int(U[k]["aln_end"]), "unit")
            for k in ("A2-5", "A2-4", "A2-3", "A2-2", "A2-1")] + [("gap", "NA", GAP2[0], GAP2[1], "none")]
    order = 0
    for lab, ori, a, b, kind in tm_segs + arm2:
        order += 1
        is2 = (a >= GAP1[0])
        ev = ("assembled, not supported by reads" if is2 and lab != "gap" else
              ("gap run (N)" if lab == "gap" else LR))
        tsc, idv, hn = hom(a, b, unit_hits if kind == "unit" else flank_hits,
                           qoff=0 if kind == "unit" else 5363) if kind != "none" else ("none", None, "")
        if kind == "none":
            t1, i1, h1 = hom(a, b, flank_hits, 5363)
            if t1 != "none":
                tsc, idv, hn = t1, i1, h1
        uid = [k for k, d in U.items() if int(d["aln_start"]) == a and int(d["aln_end"]) == b]
        upos = (f"T. multiceps frame {U[uid[0]]['refunit_q_start']}-{U[uid[0]]['refunit_q_end']}; T. solium frame "
                f"{tsolpos(int(U[uid[0]]['refunit_q_start'])) or str(pa['tstart'] + 1) + ' (first aligned T. solium base)'}-"
                f"{tsolpos(int(U[uid[0]]['refunit_q_end']))}"
                if uid else "NA")
        n, n20 = spanning(a) if lab != "gap" and a > 18150000 + 600 else (None, None)
        note = (hn + ("; " if hn else "") + (f"adjacency to the previous segment spanned by {n} reads ({n20} at MAPQ >= 20)"
                                               if n is not None else ""))
        if lab.startswith("J (inner"):
            note += "; J typing: 0 reads of the assembled J_arm1 allele (r2_tmul_pacbio_array_summary.tsv)"
        if lab.startswith("unit A1-2"):
            note += (f"; units A1-2..A1-5 + A1-1 stand for the read-supported direct array: array units by the "
                     f"reconciliation {sumj['recon']['lo']:.1f}-{sumj['recon']['hi']:.1f}; >= 6 head-to-tail units on single molecules")
        if is2 and lab != "gap":
            note += "; identical units between arms: reads placed here at random (MAPQ 0)"
        seg(TM, ev, order, lab, ori, "LG5", a, b, tsc, upos, idv, note)
    # ---------------- T. solium: read-supported model M4 (schematic of script 5x) + the Mexico assembly
    TS = "T. solium"
    sch = [r for r in csv.DictReader(open(RES / "r2_fig_tsol18_models_schematic.tsv"), delimiter="\t") if r["model"] == "M4_N4"]
    order = 0; seenU = set()
    for r in sch:
        if r["piece"] == "UNK":
            continue
        if r["piece"] == "U":
            if r["strand"] in seenU:
                continue
            seenU.add(r["strand"])
        order += 1
        piece = r["piece"]
        typ = {"U": "unit (x a, a >= 1)" if r["strand"] == "-" else "unit (x b, b >= 1)", "F": "flank (F)",
               "Ue4611": "partial unit (unit end from 4,611)", "Ue5062": "partial unit (unit end from 5,062)",
               "Fp10750": "spacer: flank piece", "Fp9205": "spacer: flank piece", "SP": "spacer: unassembled sequence",
               "X89": "continuation contig_05389", "X97": "continuation contig_05397"}[piece]
        # the schematic stores some coordinates in rounded scientific notation (e.g. 1.81e+04): rebuild them exactly
        s0 = int(float(r["start1"])) if r["start1"] != "NA" else None
        e0 = int(float(r["end"])) if r["end"] != "NA" else None
        if piece == "F":
            e0 = X.TSOL_CONTIG_LEN
        elif s0 is not None and "e" in r["end"] and "e" not in r["length"]:
            e0 = s0 + int(float(r["length"])) - 1
        up = f"T. solium {s0}-{e0}" if piece.startswith("U") else "NA"
        ev_note = {"F": "flank at ~2 copies (both arms end outward in a flank copy)",
                   "Ue4611": "INV_4610: " + census("INV_4610"), "Ue5062": "INV_5061: " + census("INV_5061"),
                   "U": "HT: " + census("HT") + "; EF (unit end -> flank): " + census("EF"),
                   "X89": "END_05389: " + census("END_05389"), "X97": "END_05397: " + census("END_05397")}.get(piece, "")
        seg(TS, "short reads; model M4: compatible, not resolved", order, typ, r["strand"], r["source"], s0, e0,
            f"{r['source']}:{s0}-{e0}" if s0 else "NA", up, 1.0 if s0 else None,
            ev_note + "; a + b = 4-5 complete units, the split a/b is not resolved")
    mex, mmain, mseq = hit_segments("tsol_mex", "MIEF01007865.1")
    for i, d in enumerate(mex, 1):
        seg("T. solium (Mexico assembly)", "assembly only", i, d["segment_type"], d["orientation"], d["contig"], d["start"],
            d["end"], d["tsol_coords"], d["unit_positions"], d["identity_to_tsol"], d["note"])
    # what lies between the Mexico inverted unit end and the direct unit
    mx_other = [d for d in mex if d["segment_type"].startswith("other")]
    mx_b = []
    for d in mx_other:
        mx_b = blast_pair(mseq[d["start"] - 1:d["end"]], X.faidx(TSOL_FA, C1408), task="blastn-short" if d["end"] - d["start"] < 50 else "blastn")
        rows[-len(mex) + mex.index(d)]["note"] += "; blastn to contig_01408: " + (
            "; ".join(f"{h['qs']}-{h['qe']} ~ contig_01408:{min(h['ss'], h['se'])}-{max(h['ss'], h['se'])} "
                      f"({'+' if h['se'] > h['ss'] else '-'}, {h['pid']:.3f})" for h in mx_b[:4]) or "no hit")
    # ---------------- T. saginata / T. asiatica assemblies
    other = {}
    for g, contigs in (("tsag", ["Scaffold00136"]), ("tasi", ["Scaffold01640", "Scaffold00375"])):
        for c in contigs:
            ss, mn, sq = hit_segments(g, c)
            other[(g, c)] = (ss, sq)
            for i, d in enumerate(ss, 1):
                seg(SPN[g], "assembly only; copy number from reads: " + ("T. saginata ~5-6 unit copies" if g == "tsag"
                                                                          else "T. asiatica ~14-16 unit copies"),
                    i, d["segment_type"], d["orientation"], c, d["start"], d["end"], d["tsol_coords"], d["unit_positions"],
                    d["identity_to_tsol"], d["note"])
    # ---------------- shared-feature tests
    CMP = "comparison"
    def test(order, typ, note, ident=None, upos="NA", tsc="NA"):
        seg(CMP, "test", order, typ, "NA", "NA", None, None, tsc, upos, ident, note)
    per = [int(U[f"A1-{i + 1}"]["aln_start"]) - int(U[f"A1-{i}"]["aln_start"]) for i in range(2, 5)]
    test(1, "(i) unit length and boundaries",
         f"T. solium unit 5,363 bp; T. multiceps period {', '.join(map(str, per))} bp (A1-2..A1-5 starts); T. multiceps reference "
         f"unit 1-5,366 aligns to T. solium {pa['tstart'] + 1}-{pa['tend']} ({pa['identity']:.4f} over {pa['alen']} columns); "
         f"T. multiceps positions 36 -> T. solium {proj[36]}, 5,366 -> {proj[5366]}: the unit end coincides; " + "; ".join(
             f"{SPN[g]} {d['contig']}:{d['start']}-{d['end']} ({d['end'] - d['start'] + 1} bp on the scaffold; {d['tsol_coords']}; "
             f"identity {d['identity_to_tsol']:.3f})" for (g, c), (ss, sq) in other.items() for d in ss if d["segment_type"] == "unit"),
         pa["identity"],
         "T. multiceps 1-5,366 / T. solium 1-5,363")
    bp = {"T. solium M4 inverted ends (spacer junctions)": "4,611 and 5,062 (T. solium frame; read-supported, model compatible)",
          "T. solium Mexico assembly MIEF01007865.1": f"inverted unit end {[d for d in mex if d['segment_type'] == 'partial unit'][0]['tsol_coords']} | "
              + " | ".join(f"{h['qe'] - h['qs'] + 1} bp ~ contig_01408:{min(h['ss'], h['se'])}-{max(h['ss'], h['se'])} ({h['pid']:.2f})"
                           for h in sorted(mx_b, key=lambda h: h["qs"])[:3]) + " | direct unit from position 1",
          "T. multiceps X4|A1-1": f"inverted partial from 3,755 (T. solium {proj[3755]}) | 86-bp linker | direct from 173 (T. solium {proj[173]})",
          "T. multiceps X2|X3 (LG5:18.10 Mb)": f"inverted partial from 3,737 (T. solium {proj[3737]}) | direct from 174 (T. solium {proj[174]})",
          "T. asiatica Scaffold01640": f"inverted partial from 3,756 (T. multiceps frame; T. solium {proj[3756]}), truncated at the scaffold start | 85 bp | direct from 169 (T. solium 174)"}
    test(2, "(ii) inverted partial copy of the unit end at one end of the array: breakpoints",
         "; ".join(f"{k}: {v}" for k, v in bp.items()) +
         ". The X4-type breakpoint (inverted unit from ~3,751-3,752 in the T. solium frame | direct unit from 173-174, "
         "85-86-bp linker) is shared by T. multiceps (X4|A1-1 and X2|X3) and T. asiatica (Scaffold01640). The T. solium "
         "breakpoints (inverted ends from 4,611 and 5,062; the Mexico assembly independently carries the 5,062/5,063 end "
         "next to flank sequence of the 9.2-9.4-kb region, as in the M4 spacer piece 9,205-9,235) lie 860-1,310 bp further "
         "into the unit end and join flank pieces, not a unit start: different positions and different junctions.",
         None, "see note")
    test(3, "(iii) flank-homologous sequence on both sides of the array, inverted",
         f"T. multiceps: outer R LG5:{R_out[0]}-{R_out[1]} (-) and inner R LG5:{R_in[0]}-{R_in[1]} (+) around the direct "
         f"array; spacer vs outer copy {rr_m}/{rr_cols} = {rr_m / max(1, rr_cols):.4f} overall ({rr_desc}); per 1-kb spacer "
         f"window {n97w} of {nw} have the outer copy at >= 0.97 (r2_tmul_spacer_copies.tsv); "
         f"T. solium: flank copies at both outer ends of the M4 arms in opposite orientation (model, not resolved); "
         f"T. saginata Scaffold00136 and T. asiatica Scaffold00375: one flank homolog, colinear with the unit (unit -> J -> "
         "flank), the other side is the scaffold end.", None)
    jseq = X.faidx(G, f"LG5:{J_ARM2[0]}-{J_ARM2[1]}")
    jt = []
    for (g, c), (ss, sq) in other.items():
        for d in ss:
            if d["segment_type"].startswith("other") or d["segment_type"] == "scaffold end":
                if d["end"] - d["start"] + 1 >= 1500:
                    hb = blast_pair(sq[d["start"] - 1:d["end"]], jseq, task="megablast")
                    cov = sum(h["alen"] for h in hb[:3]); pid = (sum(h["pid"] * h["alen"] for h in hb[:3]) / cov) if cov else 0
                    jt.append(f"{SPN[g]} {c}:{d['start']}-{d['end']} ({d['end'] - d['start'] + 1} bp): {cov} bp aligned to "
                              f"the T. multiceps J at {pid:.3f}")
    tsj = blast_pair(X.faidx(TSOL_FA, f"{C1408}:5364-6328"), jseq)
    jt.append("T. solium contig_01408:5,364-6,328 (965 bp between unit end and the R-homologous flank): " +
              ("; ".join(f"{h['qs'] + 5363}-{h['qe'] + 5363} ~ J {h['ss']}-{h['se']} ({h['pid']:.3f}, {h['alen']} bp)"
                         for h in tsj[:3]) or "no blastn (dc-megablast) hit to the T. multiceps J"))
    test(4, "(iv) J segment between unit end and flank",
         f"T. multiceps J {R_in[0] - J_ARM1[0]} bp (inner; unit end to flank homology), J_left {J_LEFT[1] - R_out[1]} bp; " + "; ".join(jt), None)
    test(5, "wording",
         "Supported: 'a repeated 18K unit predates the divergence of T. solium and T. multiceps' (unit length, boundaries, "
         "88 % identity, flank homology). Shared in form: an array of head-to-tail units flanked on both sides by inverted "
         "copies of flank-homologous sequence, with inverted unit-end material at the array. Different: the inversion "
         "breakpoints (T. solium 4,611/5,062 vs the X4-type ~3,755|173 shared by T. multiceps and T. asiatica), the junction "
         "sequences (326-bp flank-piece spacer vs 86-bp linker), and J (4.8 kb between unit end and flank homology in "
         "T. multiceps, T. saginata and T. asiatica, 0.95 identical among them; T. solium has 965 bp there, homologous to the "
         "unit-proximal ~1 kb of J at 0.76). The "
         "inverted arrangement is therefore not shown to be homologous between the two species.", None)
    cols = ["species", "evidence_level", "segment_order", "segment_type", "orientation", "contig", "start", "end", "length",
            "tsol_homologous_coords", "unit_positions_covered", "identity_to_tsol", "note"]
    tsv(RES / "r2_xsp_18K_architecture_comparison.tsv", rows, cols,
        "76_tmul_reconcile.py architecture: ordered segments of the 18K locus (one row per segment; species 'comparison' = "
        "shared-feature tests). Identity = matches / alignment columns (minimap2 asm20 --eqx; blastn pident where stated). "
        f"T. multiceps unit positions projected to the T. solium frame through the reference-unit alignment: {proj}. "
        "Column dictionary: README_r2_xspecies_reconcile_thyd.md.")
    # ---------------- figure data: contig_01408 vs T. multiceps LG5:18.15-18.27 Mb
    cfa = OUT / "arch_tsol_contig01408.fa"
    X.write_fasta(cfa, [(C1408, X.faidx(TSOL_FA, C1408))])
    al = X.parse_paf(X.run(["minimap2", "-x", "asm20", "-c", "--eqx", "-N", "50", "-p", "0.1", "-t", "1", win, cfa]))

    def support(s, e):
        if s >= GAP1[0]:
            return "assembled, not supported by reads (arm 2)"
        if e <= SPACER[1]:
            return "supported by long reads"
        return "assembly only"
    frows = []
    for h in sorted(al, key=lambda h: h["qstart"]):
        a, b = h["tstart"] + 1 + OFF, h["tend"] + OFF
        frows.append(dict(track="alignment", tsol_contig=C1408, tsol_start=h["qstart"] + 1, tsol_end=h["qend"],
                          tsol_part="unit" if h["qend"] <= 5363 else ("unit+flank" if h["qstart"] < 5363 else "flank"),
                          tmul_contig="LG5", tmul_start=a, tmul_end=b, strand=h["strand"], identity=h["identity"],
                          aln_columns=h["alen"], tmul_feature="", read_support=support(a, b)))
    for r in rows:
        if r["species"] == TM:
            frows.append(dict(track="tmul_feature", tsol_contig="NA", tsol_start=None, tsol_end=None, tsol_part="NA",
                              tmul_contig="LG5", tmul_start=r["start"], tmul_end=r["end"], strand=r["orientation"],
                              identity=r["identity_to_tsol"], aln_columns=None, tmul_feature=r["segment_type"],
                              read_support=("gap" if r["segment_type"] == "gap" else support(r["start"], r["end"]))))
    for h in frows:
        if h["track"] == "alignment":
            ov = [r for r in rows if r["species"] == TM and r["start"] <= h["tmul_end"] and r["end"] >= h["tmul_start"]]
            h["tmul_feature"] = ",".join(r["segment_type"].split(" (")[0] for r in ov[:4]) + ("..." if len(ov) > 4 else "")
    tsv(RES / "r2_fig_xsp_18K_locus_alignment.tsv", frows, list(frows[0].keys()),
        "76_tmul_reconcile.py architecture: T. solium contig_01408 (WBPS19) aligned to T. multiceps LG5:18,150,001-18,270,000 "
        "(minimap2 asm20 -c --eqx -N 50 -p 0.1), and the T. multiceps segment track. read_support: 'supported by long reads' "
        "(left of gap 1), 'assembled, not supported by reads (arm 2)' (right of gap 1: draw dashed / grey), 'gap'.")
    # quick-look PNG
    fig, ax = plt.subplots(figsize=(10, 5.2))
    col = {"supported by long reads": "#2a6fbb", "assembled, not supported by reads (arm 2)": "#b0b0b0", "assembly only": "#d08a2c"}
    for h in frows:
        if h["track"] == "alignment":
            xs = [h["tmul_start"] / 1e6, h["tmul_end"] / 1e6]
            ys = [h["tsol_start"] / 1e3, h["tsol_end"] / 1e3] if h["strand"] == "+" else [h["tsol_end"] / 1e3, h["tsol_start"] / 1e3]
            ax.plot(xs, ys, lw=2, color=col.get(h["read_support"], "k"),
                    ls="-" if h["read_support"].startswith("supported") else "--")
    for h in frows:
        if h["track"] == "tmul_feature":
            ft = h["tmul_feature"]
            c = "#444" if ft == "gap" else ("#2a6fbb" if "unit" in ft else ("#6aa84f" if "flank" in ft else "#cccccc"))
            if h["read_support"].startswith("assembled"):
                c = "#dddddd"
            ax.add_patch(plt.Rectangle((h["tmul_start"] / 1e6, -1.6), (h["tmul_end"] - h["tmul_start"]) / 1e6, 0.9, color=c))
    ax.axhline(5.363, color="#888", lw=0.6, ls=":")
    ax.text(18.151, 5.5, "T. solium unit end (5,363)", fontsize=7, color="#555")
    ax.axvline(GAP1[0] / 1e6, color="#444", lw=0.6); ax.axvline(GAP2[0] / 1e6, color="#444", lw=0.6)
    ax.set_xlim(18.15, 18.27); ax.set_ylim(-2, 18.5)
    ax.set_xlabel("T. multiceps LG5 (Mb)"); ax.set_ylabel("T. solium contig_01408 (kb)")
    ax.set_title("T. solium contig_01408 vs T. multiceps 18K locus; solid = read-supported, dashed grey = assembled arm 2",
                 fontsize=9)
    ax.text(18.152, -1.95, "track: blue unit, green flank homolog, grey J/other, black gap; pale = arm 2 (not supported)",
            fontsize=6.5)
    fig.tight_layout(); fig.savefig(RES / "r2_fig_xsp_18K_locus_alignment.png", dpi=150)
    for f in ("arch_Rout.fa", "arch_Rin.fa"):
        (OUT / f).unlink(missing_ok=True)
    log(f"architecture: {len(rows)} rows, {len(frows)} figure rows; proj {proj}")


if __name__ == "__main__":
    st = sys.argv[1] if len(sys.argv) > 1 else "main"
    if st == "probe2":
        stage_probe2()
    elif st == "main":
        stage_main()
    elif st == "architecture":
        stage_architecture()
    else:
        sys.exit(f"unknown stage {st}")
