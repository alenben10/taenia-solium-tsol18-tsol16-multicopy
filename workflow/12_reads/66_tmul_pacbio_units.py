#!/usr/bin/env python
"""66_tmul_pacbio_units.py - Task 3 (round 2, sub-team B2): the T. multiceps To18 array tested with PacBio long reads.

Inputs (written by 60, 61, 64, 65):
  data/reads_xspecies/tmul_pacbio/read_lengths/<RUN>.len.tsv.gz     spot, read length (vdb-dump)
  data/reads_xspecies/tmul_pacbio/paf/<RUN>.genome.paf.gz           all reads vs genome (map-pb, chaining coordinates)
  data/reads_xspecies/tmul_pacbio/probe/<RUN>.probe.paf.gz          all reads vs unit probes + 40 control windows (-c)
  data/reads_xspecies/tmul_pacbio/baited/tmul_18K_baited.fq.gz      baited reads
  data/reads_xspecies/tmul_pacbio/bam/baited_vs_genome.bam          baited reads, base-level, whole genome (-Y)
  data/reads_xspecies/tmul_pacbio/ref/control_windows.tsv           single-copy control windows
  data/reads_xspecies/unit_align/arm_differences_sites.tsv          arm-1 vs arm-2 differences (61)
  results/read_based/r2_xsp_18K_tmul_units.tsv                      unit catalogue (61)
  data/interpro/compleasm/tmul/full_table.tsv + WBPS19 GFF3          single-copy BUSCO genes (depth baseline)
Definitions:
  read = one SRA spot = one PacBio subread (READTYPE=SUBREAD in the BAM header; ZMW names were not kept by SRA).
  molecule = maximal run of consecutive spot numbers of one run among unit-carrying reads (consecutive spots of one
    run are subreads of one ZMW: tested genome-wide here, see read_stats 'consecutive_pairs_*').
  unit hit = alignment of the T. multiceps reference unit (5,366 bp) to a read (minimap2 -x map-pb -c, read = query);
    complete = >= 95 % of the probe; head-to-tail = consecutive hits of the same orientation separated by <= 500 bp of
    read whose probe coordinates continue (end >= 5,216 then start <= 150, in reading direction).
  period on a read = distance on the read between the projections of probe position 3,000 of consecutive head-to-tail units.
  depth = per-base count of aligned read spans (PAF of all reads; MAPQ classes >= 0, >= 1, >= 20); baseline = median of
    per-gene mean depth over compleasm 'Single' BUSCO genes on LG1-LG7 (spread: 5th-95th percentile).
  copy number (assembly-independent) = unit-probe aligned probe bases / median control-window aligned probe bases;
    null = control_i / median(control) (40 windows); range = CN / q95 .. CN / q05.
  J segments = the ~5-kb non-unit segments next to the arms: J_arm1 LG5:18,205,497-18,210,544 (after arm-1 unit 5),
    J_arm2 LG5:18,229,660-18,234,753 (between gap 1 and arm-2 unit 5), J_left LG5:18,172,122-18,177,140 (left of the
    inverted partial unit X4). Each read is aligned to the three J sequences; the best one with an alignment-score
    margin >= 30 and >= 2,000 aligned columns gives the read's J type.
Outputs (results/read_based/):
  r2_tmul_pacbio_read_stats.tsv, r2_tmul_pacbio_units_per_read.tsv, r2_tmul_pacbio_array_ends.tsv,
  r2_tmul_pacbio_array_summary.tsv, r2_tmul_array_arm_differences.tsv, r2_tmul_array_depth.tsv,
  r2_tmul_array_depth_windows.tsv, r2_tmul_pacbio_gap_edges.tsv, r2_fig_tmul_array_longreads.tsv,
  r2_fig_tmul_array_longreads.png
Command: $(conda info --base)/envs/adhesome-reads/bin/python workflow/12_reads/66_tmul_pacbio_units.py  (1 thread + minimap2 2 threads; ~10 min; ~4 GB RAM)
"""
from __future__ import annotations

import collections
import csv
import gzip
import importlib.util
import statistics
from pathlib import Path

import numpy as np
import pysam

spec = importlib.util.spec_from_file_location("xsp", Path(__file__).with_name("69_xsp_common.py"))
X = importlib.util.module_from_spec(spec); spec.loader.exec_module(X)

P = X.XDIR / "tmul_pacbio"
RES = X.RES
RUNS = ["SRR6902695", "SRR6902696", "SRR6902697"]
UL = 5366
G = X.TMUL
GFF = X.REPO / "data/annotation/raw/wbps/taenia_multiceps.PRJNA307624/taenia_multiceps.PRJNA307624.WBPS19.annotations.gff3.gz"
FEAT = [("LG5", 18097000, 18112000, "X2/X3 locus (diverged unit + flank pieces)"),
        ("LG5", 18159675, 18172121, "inverted flank copy left of arm 1"),
        ("LG5", 18172122, 18177140, "J_left"),
        ("LG5", 18177141, 18178838, "X4 inverted partial unit"),
        ("LG5", 18178839, 18205496, "arm 1 units"),
        ("LG5", 18205497, 18210544, "J_arm1"),
        ("LG5", 18210545, 18229559, "spacer unique part"),
        ("LG5", 18229560, 18229659, "gap 1"),
        ("LG5", 18229660, 18234753, "J_arm2"),
        ("LG5", 18234754, 18260103, "arm 2 units"),
        ("LG5", 18260104, 18260203, "gap 2"),
        ("LG5", 18260204, 18300000, "right of gap 2 (40 kb)"),
        ("LG5", 15430000, 15470000, "X1 locus L357 (unit + flank, LG5:15.44 Mb)"),
        ("tig00000413_pilon", 1, 10 ** 9, "X5 tig00000413_pilon")]
GAP_EDGES = [("gap1_left_edge", 18229559, "left"), ("gap1_right_edge", 18229660, "right"),
             ("gap2_left_edge", 18260103, "left"), ("gap2_right_edge", 18260204, "right")]


def label(ctg, pos):
    for c, s, e, lab in FEAT:
        if ctg == c and s <= pos <= e:
            return lab
    if ctg == "LG5" and 17900000 <= pos <= 18460000:
        return "LG5 array neighbourhood (17.90-18.46 Mb), other"
    return "elsewhere"


def pct(a, q):
    return float(np.percentile(np.asarray(a, dtype=float), q)) if len(a) else float("nan")


# ------------------------------------------------------------------------------------------------ read stats
def n50(lens):
    s = sorted(lens, reverse=True); tot = sum(s); acc = 0
    for v in s:
        acc += v
        if acc >= tot / 2:
            return v
    return 0


def read_lengths():
    L = {}
    for r in RUNS:
        a = []
        with gzip.open(P / "read_lengths" / f"{r}.len.tsv.gz", "rt") as fh:
            for ln in fh:
                f = ln.split()
                if len(f) == 2:
                    a.append(int(f[1]))
        L[r] = np.array(a, dtype=np.int64)
    return L


# ------------------------------------------------------------------------------------------------ genome PAF pass
def genome_pass(clen):
    """depth difference arrays (3 MAPQ classes) for every contig, per-read longest alignment, mapped counts."""
    diff = {c: [np.zeros(n + 2, dtype=np.int32) for _ in range(3)] for c, n in clen.items()}
    best = {r: {} for r in RUNS}
    for r in RUNS:
        with gzip.open(P / "paf" / f"{r}.genome.paf.gz", "rt") as fh:
            for ln in fh:
                f = ln.split("\t", 12)
                c, s, e, mq = f[5], int(f[7]), int(f[8]), int(f[11])
                d = diff[c]
                for k, thr in enumerate((0, 1, 20)):
                    if mq >= thr:
                        d[k][s] += 1; d[k][e] -= 1
                spot = int(f[0].rsplit(".", 1)[1]); alen = int(f[10])
                b = best[r].get(spot)
                if b is None or alen > b[4]:
                    best[r][spot] = (c, s, e, f[4], alen, mq)
    depth = {}
    for c, arrs in diff.items():
        depth[c] = [np.cumsum(a)[:-1].astype(np.int32) for a in arrs]  # 0-based position index
    return depth, best


def mean_depth(depth, c, s, e):
    """1-based inclusive interval -> (mean mapq>=0, >=1, >=20)"""
    return tuple(float(depth[c][k][s - 1:e].mean()) for k in range(3))


def subread_test(best):
    out = {}
    for r in RUNS:
        b = best[r]
        res = collections.Counter()
        for lag, tag in ((1, "consecutive"), (1000, "lag1000")):
            for spot, x in b.items():
                y = b.get(spot + lag)
                if not y:
                    continue
                res[f"{tag}_pairs_both_mapped"] += 1
                if x[0] == y[0]:
                    ov = min(x[2], y[2]) - max(x[1], y[1])
                    if ov > 0.5 * min(x[2] - x[1], y[2] - y[1]):
                        res[f"{tag}_overlap_{'opposite' if x[3] != y[3] else 'same'}_strand"] += 1
        out[r] = res
    return out


# ------------------------------------------------------------------------------------------------ BUSCO baseline
def busco_genes():
    single = set()
    for ln in open(X.REPO / "data/interpro/compleasm/tmul/full_table.tsv"):
        f = ln.rstrip("\n").split("\t")
        if not ln.startswith("#") and len(f) > 2 and f[1] == "Single":
            single.add(f[2].split("|")[1])
    genes = []
    with gzip.open(GFF, "rt") as fh:
        for ln in fh:
            f = ln.split("\t")
            if len(f) > 8 and f[2] == "gene" and "ID=gene:" in f[8]:
                gid = f[8].split("ID=gene:")[1].split(";")[0]
                if gid in single and f[0].startswith("LG"):
                    genes.append((gid, f[0], int(f[3]), int(f[4])))
    return genes


# ------------------------------------------------------------------------------------------------ probe PAF
def probe_hits():
    """{read: {'unit': [...], 'tsol': [...]}} and control bases per control window"""
    hits = collections.defaultdict(lambda: collections.defaultdict(list))
    ctrl = collections.Counter(); unit_bases = collections.Counter()
    cov = collections.defaultdict(lambda: np.zeros(UL + 1, dtype=np.int64))   # per-base probe coverage (difference array)
    for r in RUNS:
        with gzip.open(P / "probe" / f"{r}.probe.paf.gz", "rt") as fh:
            for ln in _iter_paf(fh):
                t = ln["tname"]
                if t.startswith("ctrl_"):
                    if ln.get("tp") == "P":
                        ctrl[t] += ln["tend"] - ln["tstart"]
                        cov[t][ln["tstart"]] += 1; cov[t][ln["tend"]] -= 1
                    continue
                key = "unit" if t == "tmul_unit_A1u2" else "tsol"
                hits[ln["qname"]][key].append(ln)
    # non-overlapping hits per read and probe (greedy by alignment score)
    clean = {}
    for rd, dd in hits.items():
        clean[rd] = {}
        for key, lst in dd.items():
            keep = []
            for h in sorted(lst, key=lambda h: -h.get("AS", 0)):
                if all(min(h["qend"], k["qend"]) - max(h["qstart"], k["qstart"]) < 0.3 * (h["qend"] - h["qstart"]) for k in keep):
                    keep.append(h)
            clean[rd][key] = sorted(keep, key=lambda h: h["qstart"])
            unit_bases[key] += sum(h["tend"] - h["tstart"] for h in keep)
            for h in keep:
                cov[key][h["tstart"]] += 1; cov[key][h["tend"]] -= 1
    covd = {k: np.cumsum(v)[:-1] for k, v in cov.items()}
    return clean, ctrl, unit_bases, covd


def tsol_probe_on_baited():
    """T. solium unit probe alone against the baited reads (reads = queries): per-base probe coverage.
    (In the combined probe pass the T. solium hits were mostly secondary to the T. multiceps hits and filtered.)"""
    paf = X.run(["minimap2", "-x", "map-pb", "-c", "-t", "2", X.XDIR / "unit_align" / "tsol_unit.fa",
                 P / "baited" / "tmul_18K_baited.fq.gz"])
    (P / "probe" / "baited_vs_tsol_unit.paf").write_text(paf)
    per = collections.defaultdict(list)
    for h in X.parse_paf(paf):
        per[h["qname"]].append(h)
    c = np.zeros(5364, dtype=np.int64); nb = 0; nh = 0
    for rd, lst in per.items():
        keep = []
        for h in sorted(lst, key=lambda h: -h.get("AS", 0)):
            if all(min(h["qend"], k["qend"]) - max(h["qstart"], k["qstart"]) < 0.3 * (h["qend"] - h["qstart"]) for k in keep):
                keep.append(h)
        for h in keep:
            c[h["tstart"]] += 1; c[h["tend"]] -= 1; nb += h["tend"] - h["tstart"]; nh += 1
    return np.cumsum(c)[:-1], nb, nh, len(per)


def _iter_paf(fh):
    for ln in fh:
        recs = X.parse_paf(ln)
        if recs:
            yield recs[0]


def project_probe_to_read(h, ppos):
    """probe (target) position -> read (query) position for a read-vs-probe record (strand-aware)."""
    if not (h["tstart"] < ppos <= h["tend"]):
        return None
    ops = X.cigar_ops(h["cg"])
    t = h["tstart"]
    if h["strand"] == "+":
        q = h["qstart"]
        for n, op in ops:
            if op in "M=X":
                if t < ppos <= t + n:
                    return q + (ppos - t)
                q += n; t += n
            elif op == "I":
                q += n
            elif op in "DN":
                if t < ppos <= t + n:
                    return q
                t += n
    else:
        q = h["qend"]
        for n, op in ops:
            if op in "M=X":
                if t < ppos <= t + n:
                    return q - (ppos - t) + 1
                q -= n; t += n
            elif op == "I":
                q -= n
            elif op in "DN":
                if t < ppos <= t + n:
                    return q
                t += n
    return None


# ------------------------------------------------------------------------------------------------ BAM segments
def bam_segments(bam):
    seg = collections.defaultdict(list)
    with pysam.AlignmentFile(bam) as fh:
        for a in fh.fetch(until_eof=True):
            if a.is_unmapped or a.is_secondary:
                continue
            L = a.infer_read_length()
            qs, qe = a.query_alignment_start, a.query_alignment_end
            if a.is_reverse:
                qs, qe = L - qe, L - qs
            seg[a.query_name].append(dict(qs=qs, qe=qe, ctg=a.reference_name, rs=a.reference_start + 1, re=a.reference_end,
                                          strand="-" if a.is_reverse else "+", mapq=a.mapping_quality,
                                          supp=a.is_supplementary, rlen=L))
    return seg


def where(segs, a, b):
    """genome placement of read interval [a,b) from its BAM segments (largest overlap)."""
    best, bo = None, 0
    for s in segs:
        o = min(b, s["qe"]) - max(a, s["qs"])
        if o > bo:
            best, bo = s, o
    if not best or bo < 0.3 * (b - a):
        return "unaligned", None
    mid = (max(a, best["qs"]) + min(b, best["qe"])) // 2
    frac = (mid - best["qs"]) / max(1, best["qe"] - best["qs"])
    gpos = int(best["rs"] + frac * (best["re"] - best["rs"])) if best["strand"] == "+" else int(best["re"] - frac * (best["re"] - best["rs"]))
    return label(best["ctg"], gpos), f"{best['ctg']}:{gpos}({best['strand']},mq{best['mapq']})"


# ------------------------------------------------------------------------------------------------ J panel
def j_panel():
    W = P / "jpanel"; W.mkdir(exist_ok=True)
    recs = [("J_arm1", X.faidx(G, "LG5:18205497-18210544")), ("J_arm2", X.faidx(G, "LG5:18229660-18234753")),
            ("J_left", X.faidx(G, "LG5:18172122-18177140"))]
    X.write_fasta(W / "j_panel.fa", recs)
    paf = X.run(["minimap2", "-x", "map-pb", "-c", "-N", "10", "-p", "0.3", "-t", "2", W / "j_panel.fa",
                 P / "baited" / "tmul_18K_baited.fq.gz"])
    (W / "baited_vs_jpanel.paf").write_text(paf)
    per = collections.defaultdict(lambda: collections.defaultdict(list))
    for h in X.parse_paf(paf):
        per[h["qname"]][h["tname"]].append(h)
    calls = collections.defaultdict(list)
    # per read: group hits by read interval (J copies on one read at different positions), classify each group
    for rd, dd in per.items():
        allh = sorted([h for lst in dd.values() for h in lst], key=lambda h: -h["AS"])
        used = []
        for h in allh:
            if any(min(h["qend"], u["qend"]) - max(h["qstart"], u["qstart"]) > 0.5 * (h["qend"] - h["qstart"]) for u in used):
                continue
            used.append(h)
            # competing scores of the other J targets over the same read interval
            sc = {}
            for t, lst in dd.items():
                ov = [x for x in lst if min(h["qend"], x["qend"]) - max(h["qstart"], x["qstart"]) > 0.5 * (h["qend"] - h["qstart"])]
                sc[t] = max((x["AS"] for x in ov), default=0)
            ordered = sorted(sc.items(), key=lambda x: -x[1])
            margin = ordered[0][1] - (ordered[1][1] if len(ordered) > 1 else 0)
            ok = margin >= 30 and h["alen"] >= 2000
            calls[rd].append(dict(jtype=ordered[0][0] if ok else "J_ambiguous", qs=h["qstart"], qe=h["qend"],
                                  strand=h["strand"], tstart=h["tstart"], tend=h["tend"], tlen=h["tlen"], alen=h["alen"],
                                  margin=margin, scores=";".join(f"{t}:{v}" for t, v in ordered)))
    return calls


# ------------------------------------------------------------------------------------------------ main
def main():
    clen = {ln.split("\t")[0]: int(ln.split("\t")[1]) for ln in open(str(G) + ".fai")}
    gsize = sum(clen.values())
    units_cat = list(csv.DictReader(open(RES / "r2_xsp_18K_tmul_units.tsv"), delimiter="\t"))

    # ---------------- read stats + depth
    RL = read_lengths()
    print("genome PAF pass ...", flush=True)
    depth, best = genome_pass(clen)
    st = subread_test(best)
    rows = []
    for r in RUNS + ["all"]:
        a = np.concatenate([RL[x] for x in RUNS]) if r == "all" else RL[r]
        nm = sum(len(best[x]) for x in RUNS) if r == "all" else len(best[r])
        t = collections.Counter()
        for x in (RUNS if r == "all" else [r]):
            t.update(st[x])
        rows.append(dict(run=r, n_reads=len(a), total_bases=int(a.sum()), mean_len=round(float(a.mean()), 1),
                         median_len=int(np.median(a)), n50=n50(a.tolist()), max_len=int(a.max()), min_len=int(a.min()),
                         n_ge_10kb=int((a >= 10000).sum()), n_ge_20kb=int((a >= 20000).sum()), n_ge_30kb=int((a >= 30000).sum()),
                         n_ge_40kb=int((a >= 40000).sum()), coverage_x_of_assembly=round(float(a.sum()) / gsize, 2),
                         n_reads_mapped=nm, frac_mapped=round(nm / len(a), 4),
                         consecutive_pairs_both_mapped=t["consecutive_pairs_both_mapped"],
                         consecutive_pairs_overlapping_opposite_strand=t["consecutive_overlap_opposite_strand"],
                         consecutive_pairs_overlapping_same_strand=t["consecutive_overlap_same_strand"],
                         lag1000_pairs_both_mapped=t["lag1000_pairs_both_mapped"],
                         lag1000_pairs_overlapping=t["lag1000_overlap_opposite_strand"] + t["lag1000_overlap_same_strand"],
                         read_type="PacBio Sequel subreads (BAM header READTYPE=SUBREAD); ZMW names not kept by SRA"))
    X.write_tsv(RES / "r2_tmul_pacbio_read_stats.tsv", rows, list(rows[0].keys()))
    print(rows[-1], flush=True)

    genes = busco_genes()
    gd = np.array([mean_depth(depth, c, s, e) for _, c, s, e in genes])
    base = [float(np.median(gd[:, k])) for k in range(3)]
    q05 = [pct(gd[:, k], 5) for k in range(3)]; q95 = [pct(gd[:, k], 95) for k in range(3)]
    q25 = [pct(gd[:, k], 25) for k in range(3)]; q75 = [pct(gd[:, k], 75) for k in range(3)]
    ctrlw = list(csv.DictReader(open(P / "ref" / "control_windows.tsv"), delimiter="\t"))
    cd = np.array([mean_depth(depth, w["contig"], int(w["win_start"]), int(w["win_end"])) for w in ctrlw])

    drows = []
    for k, cls in enumerate(("mapq>=0", "mapq>=1", "mapq>=20")):
        drows.append(dict(feature=f"BASELINE single-copy BUSCO genes (n={len(genes)}), median of per-gene mean depth",
                          contig="LG1-LG7", start="NA", end="NA", length="NA", mapq_class=cls, mean_depth=round(base[k], 3),
                          ratio_to_baseline=1.0, note=f"IQR {q25[k]:.2f}-{q75[k]:.2f}; 5th-95th pct {q05[k]:.2f}-{q95[k]:.2f}"))
        drows.append(dict(feature=f"control windows (n={len(ctrlw)}), median", contig="LG1-LG7", start="NA", end="NA",
                          length=UL, mapq_class=cls, mean_depth=round(float(np.median(cd[:, k])), 3),
                          ratio_to_baseline=round(float(np.median(cd[:, k])) / base[k], 4),
                          note=f"min-max {cd[:, k].min():.2f}-{cd[:, k].max():.2f}"))
    feats = [(u["unit_id"] + " unit copy", u["contig"], int(u["aln_start"]), int(u["aln_end"])) for u in units_cat]
    feats += [(lab, c, s, min(e, clen[c])) for c, s, e, lab in FEAT if c == "LG5" and not lab.startswith("X1")]
    feats += [("arm 1 + J_arm1 (inverted self-hit, arm 1 side)", "LG5", 18180142, 18210544),
              ("arm 2 + J_arm2 (inverted self-hit, arm 2 side)", "LG5", 18229660, 18260103),
              ("X5 tig00000413_pilon whole contig", "tig00000413_pilon", 1, clen["tig00000413_pilon"])]
    for name, c, s, e in feats:
        md = mean_depth(depth, c, s, e)
        for k, cls in enumerate(("mapq>=0", "mapq>=1", "mapq>=20")):
            drows.append(dict(feature=name, contig=c, start=s, end=e, length=e - s + 1, mapq_class=cls,
                              mean_depth=round(md[k], 3), ratio_to_baseline=round(md[k] / base[k], 4), note=""))
    # assembly-based unit dosage
    arr = [u for u in units_cat if u["unit_id"].startswith("A")]
    for k, cls in enumerate(("mapq>=0", "mapq>=1", "mapq>=20")):
        for nm, sel in (("array units A1-1..A2-1", arr), ("all unit copies in the catalogue", units_cat)):
            tot = sum(mean_depth(depth, u["contig"], int(u["aln_start"]), int(u["aln_end"]))[k] * (int(u["aln_end"]) - int(u["aln_start"]) + 1) for u in sel)
            asm_eq = sum(int(u["aln_end"]) - int(u["aln_start"]) + 1 for u in sel) / UL
            drows.append(dict(feature=f"UNIT DOSAGE from depth: {nm}", contig="NA", start="NA", end="NA", length="NA",
                              mapq_class=cls, mean_depth="NA", ratio_to_baseline=round(tot / (UL * base[k]), 3),
                              note=f"sum(depth x length) / (5,366 x baseline); assembly holds {asm_eq:.2f} unit-equivalents; "
                                   f"null range (baseline 95th..5th pct) {tot / (UL * q95[k]):.2f}-{tot / (UL * q05[k]):.2f}"))
    X.write_tsv(RES / "r2_tmul_array_depth.tsv", drows,
                ["feature", "contig", "start", "end", "length", "mapq_class", "mean_depth", "ratio_to_baseline", "note"])
    wrows = []
    for s in range(18090001, 18300001, 1000):
        md = mean_depth(depth, "LG5", s, s + 999)
        wrows.append(dict(contig="LG5", start=s, end=s + 999, feature=label("LG5", s + 500), depth_mapq0=round(md[0], 2),
                          depth_mapq1=round(md[1], 2), depth_mapq20=round(md[2], 2),
                          ratio_mapq0=round(md[0] / base[0], 3), ratio_mapq1=round(md[1] / base[1], 3)))
    X.write_tsv(RES / "r2_tmul_array_depth_windows.tsv", wrows, list(wrows[0].keys()))

    # ---------------- probe-based copy number
    print("probe pass ...", flush=True)
    hits, ctrl, ubases, pcov = probe_hits()
    # (a) total aligned probe bases (sensitive to repeats inside a control window)
    cvals = np.array([ctrl.get(f"ctrl_{w['gene']}", 0) for w in ctrlw], dtype=float)
    cmed = float(np.median(cvals)); null_tot = cvals / cmed
    cn_unit_tot = ubases["unit"] / cmed
    # (b) median per-base coverage along the probe (robust to a repeat inside a window): main estimator
    cmeds = np.array([float(np.median(pcov[f"ctrl_{w['gene']}"])) if f"ctrl_{w['gene']}" in pcov else 0.0 for w in ctrlw])
    cmm = float(np.median(cmeds)); null = cmeds / cmm
    cn_unit = float(np.median(pcov["unit"])) / cmm
    n05, n95 = pct(null, 5), pct(null, 95)
    tcov, tsol_bases, tsol_hits, tsol_reads = tsol_probe_on_baited()
    cn_tsol = float(np.median(tcov)) / cmm
    unit_cov_profile = pcov["unit"]

    # ---------------- per-read structure
    seg = bam_segments(P / "bam" / "baited_vs_genome.bam")
    jcalls = j_panel()
    rl = {}
    with gzip.open(P / "baited" / "tmul_18K_baited.fq.gz", "rt") as fh:
        for i, ln in enumerate(fh):
            if i % 4 == 0:
                name = ln[1:].split()[0]
            elif i % 4 == 1:
                rl[name] = len(ln.strip())
    unit_reads = sorted([r for r, d in hits.items() if d.get("unit")], key=lambda r: (r.split(".")[0], int(r.split(".")[1])))
    # molecules: consecutive spots of one run
    mol, prev = {}, None
    for r in unit_reads:
        run, sp = r.split(".")[0], int(r.split(".")[1])
        if prev and prev[0] == run and sp == prev[1] + 1:
            mol[r] = mol[prev[2]]
        else:
            mol[r] = r
        prev = (run, sp, r)
    per_read, ends, figsegs = [], [], {}
    for r in unit_reads:
        H = hits[r]["unit"]
        L = rl.get(r) or H[0]["qlen"]
        cover = [(h["qstart"], h["qend"]) for h in H]
        comp = [h for h in H if (h["tend"] - h["tstart"]) >= 0.95 * UL]
        # head-to-tail chains and periods
        chains, cur, periods, inv_junc, jclass = [], 1, [], [], []
        for a, b in zip(H, H[1:]):
            gap = b["qstart"] - a["qend"]
            if a["strand"] == b["strand"] and gap <= 500 and (
                    (a["strand"] == "+" and a["tend"] >= UL - 150 and b["tstart"] <= 150) or
                    (a["strand"] == "-" and a["tstart"] <= 150 and b["tend"] >= UL - 150)):
                cur += 1
                pa, pb = project_probe_to_read(a, 3000), project_probe_to_read(b, 3000)
                if pa and pb:
                    periods.append(abs(pb - pa))
            else:
                chains.append(cur); cur = 1
            if a["strand"] != b["strand"]:
                inv_junc.append(f"{a['strand']}{b['strand']}@read{a['qend']}-{b['qstart']}(probe {a['tstart']+1}-{a['tend']}|{b['tstart']+1}-{b['tend']})")
                # probe coordinate of each hit at the junction, junction class and genome placement of the full-unit side
                pa = a["tend"] if a["strand"] == "+" else a["tstart"] + 1
                pb = b["tstart"] + 1 if b["strand"] == "+" else b["tend"]
                cl = lambda q: "end" if q > UL - 200 else ("start" if q < 300 else ("partial-edge~3750" if 3650 < q < 3850 else f"internal~{q // 100 * 100}"))
                ca, cb = cl(pa), cl(pb)
                if {ca, cb} == {"partial-edge~3750", "start"}:
                    full = b if cb == "start" else a
                    jt = "X4-type (inverted partial unit edge ~3,750 | unit start ~170)"
                elif ca == cb == "end":
                    full = a; jt = "tail-to-tail (unit end | unit end)"
                elif ca == cb == "start":
                    full = a; jt = "head-to-head (unit start | unit start)"
                else:
                    full = a; jt = f"other ({ca} | {cb})"
                lab, loc = where(seg.get(r, []), full["qstart"], full["qend"])
                jclass.append(f"{jt} @ {lab}" + (f" [{loc}]" if loc else "") + f"; read gap {b['qstart'] - a['qend']}")
        chains.append(cur)
        o = "".join(h["strand"] for h in H)
        mirror = o == "".join("+" if c == "-" else "-" for c in o[::-1])
        artefact = "possible missed-adapter subread (unit orientations mirror-symmetric with an end|end or start|start junction)" \
            if mirror and any(("tail-to-tail" in j or "head-to-head" in j) for j in jclass) else "no"
        # non-unit segments >= 300 bp
        nonu, pos = [], 0
        for s, e in cover + [(L, L)]:
            if s - pos >= 300:
                nonu.append((pos, s))
            pos = max(pos, e)
        js = jcalls.get(r, [])
        nonu_desc = []
        for a, b in nonu:
            lab, loc = where(seg.get(r, []), a, b)
            jj = [j for j in js if min(b, j["qe"]) - max(a, j["qs"]) > 0.5 * (j["qe"] - j["qs"])]
            nonu_desc.append(f"{a}-{b}:{lab}" + (f"[{loc}]" if loc else "") + ("{" + ",".join(j["jtype"] for j in jj) + "}" if jj else ""))
        # array ends: unit hit adjacent (<= 300 bp) to non-unit segment >= 1000 bp
        for i, h in enumerate(H):
            for side in ("left", "right"):
                if side == "left":
                    a, b = (H[i - 1]["qend"] if i > 0 else 0), h["qstart"]
                else:
                    a, b = h["qend"], (H[i + 1]["qstart"] if i + 1 < len(H) else L)
                if b - a < 1000:
                    continue
                if side == "left":
                    probe_side = ("5' (probe start)" if h["strand"] == "+" else "3' (probe end)")
                    bpos = h["tstart"] + 1 if h["strand"] == "+" else h["tend"]
                    na, nb = max(a, b - 3000), b
                else:
                    probe_side = ("3' (probe end)" if h["strand"] == "+" else "5' (probe start)")
                    bpos = h["tend"] if h["strand"] == "+" else h["tstart"] + 1
                    na, nb = a, min(b, a + 3000)
                lab, loc = where(seg.get(r, []), na, nb)
                jj = [j for j in js if min(nb, j["qe"]) - max(na, j["qs"]) > 0.3 * (nb - na)]
                ends.append(dict(read=r, molecule=mol[r], read_len=L, unit_strand=h["strand"], unit_probe_boundary=bpos,
                                 unit_side=probe_side, nonunit_read_interval=f"{a}-{b}", nonunit_len=b - a,
                                 nonunit_label=lab, nonunit_location=loc or "NA",
                                 nonunit_jtype=",".join(j["jtype"] for j in jj) or "none",
                                 end_class=f"unit {probe_side} @~{int(round(bpos, -2))} -> " +
                                 (",".join(j["jtype"] for j in jj) if jj else lab)))
        per_read.append(dict(read=r, molecule=mol[r], run=r.split(".")[0], read_len=L, n_unit_hits=len(H),
                             n_complete_units=len(comp), n_partial_units=len(H) - len(comp),
                             orientations="".join(h["strand"] for h in H),
                             both_orientations="yes" if len({h["strand"] for h in H}) > 1 else "no",
                             max_head_to_tail_units=max(chains), periods_on_read=";".join(map(str, periods)) or "NA",
                             unit_hits=";".join(f"{h['qstart']}-{h['qend']}:{h['strand']}:{h['tstart']+1}-{h['tend']}:{h['identity']:.3f}" for h in H),
                             inverted_junctions=";".join(inv_junc) or "none",
                             inverted_junction_classes=" || ".join(jclass) or "none", artefact_flag=artefact,
                             unit_hit_locations=";".join((lambda w: w[0] + (f"[{w[1]}]" if w[1] else ""))(where(seg.get(r, []), h["qstart"], h["qend"])) for h in H),
                             j_segments=";".join(f"{j['qs']}-{j['qe']}:{j['jtype']}:{j['strand']}:m{j['margin']}" for j in js) or "none",
                             nonunit_segments=";".join(nonu_desc) or "none",
                             tsol_probe_hits=len(hits[r].get("tsol", []))))
        figsegs[r] = (L, H, js, nonu, seg.get(r, []))
    X.write_tsv(RES / "r2_tmul_pacbio_units_per_read.tsv", per_read, list(per_read[0].keys()))
    X.write_tsv(RES / "r2_tmul_pacbio_array_ends.tsv", ends, list(ends[0].keys()) if ends else ["read"])

    # J-typed reads (all baited reads, with or without units)
    jcount = collections.Counter(); jmol = collections.defaultdict(set)
    for rd, lst in jcalls.items():
        for j in lst:
            jcount[j["jtype"]] += 1
    # molecules for J reads: consecutive spots
    jreads = sorted(jcalls, key=lambda r: (r.split(".")[0], int(r.split(".")[1])))
    jm, prev = {}, None
    for r in jreads:
        run, sp = r.split(".")[0], int(r.split(".")[1])
        jm[r] = jm[prev[2]] if prev and prev[0] == run and sp == prev[1] + 1 else r
        prev = (run, sp, r)
    for rd, lst in jcalls.items():
        for j in lst:
            jmol[j["jtype"]].add(jm[rd])

    # ---------------- arm-difference sites: read support
    sites = list(csv.DictReader(open(X.XDIR / "unit_align" / "arm_differences_sites.tsv"), delimiter="\t"))
    out_sites = []
    with pysam.AlignmentFile(P / "bam" / "baited_vs_genome.bam") as bam:
        def pile(pos, minmq):
            c = collections.Counter()
            for col in bam.pileup("LG5", pos - 1, pos, truncate=True, min_base_quality=0, min_mapping_quality=minmq,
                                  ignore_orphans=False, stepper="nofilter", max_depth=100000):
                for pr in col.pileups:
                    if pr.is_del or pr.is_refskip:
                        c["-"] += 1
                    else:
                        c[pr.alignment.query_sequence[pr.query_position]] += 1
            return c
        for s in sites:
            d = dict(s)
            if s["type"] != "SNV":
                d.update(assessed="no (indel; raw PacBio indel error too high)")
                out_sites.append(d); continue
            a1, a2 = int(s["arm1_pos"]), int(s["arm2_pos"])
            al1, al2_1o = s["arm1_allele"], s["arm2_allele_in_arm1_orientation"]
            al2, al1_2o = s["arm2_allele_in_genome_orientation"], X.revcomp(s["arm1_allele"])
            for mq, tag in ((0, "mq0"), (1, "mq1")):
                c1, c2 = pile(a1, mq), pile(a2, mq)
                d[f"arm1pos_depth_{tag}"] = sum(c1.values()); d[f"arm1pos_arm1allele_{tag}"] = c1[al1]
                d[f"arm1pos_arm2allele_{tag}"] = c1[al2_1o]
                d[f"arm2pos_depth_{tag}"] = sum(c2.values()); d[f"arm2pos_arm2allele_{tag}"] = c2[al2]
                d[f"arm2pos_arm1allele_{tag}"] = c2[al1_2o]
            d["assessed"] = "yes"
            d["both_arm_alleles_supported_mq1"] = "yes" if (d["arm1pos_arm1allele_mq1"] > d["arm1pos_arm2allele_mq1"] and
                                                            d["arm2pos_arm2allele_mq1"] > d["arm2pos_arm1allele_mq1"]) else "no"
            out_sites.append(d)
    cols = list(sites[0].keys()) + ["assessed"] + [f"{p}_{t}" for t in ("mq0", "mq1") for p in
            ("arm1pos_depth", "arm1pos_arm1allele", "arm1pos_arm2allele", "arm2pos_depth", "arm2pos_arm2allele", "arm2pos_arm1allele")] + ["both_arm_alleles_supported_mq1"]
    X.write_tsv(RES / "r2_tmul_array_arm_differences.tsv", out_sites, cols)
    snv = [d for d in out_sites if d["assessed"] == "yes"]

    # ---------------- gap edges
    # one row per read whose alignment ends <= 10 kb before a gap edge (facing the gap) with >= 1 kb soft-clipped towards
    # the gap; plus one summary row per edge (reads spanning the edge with one alignment, reads ending there)
    grows = []
    with pysam.AlignmentFile(P / "bam" / "baited_vs_genome.bam") as bam:
        for name, pos, side in GAP_EDGES:
            n_span = 0; rows_e = []
            lo, hi = (pos - 10000, pos) if side == "left" else (pos, pos + 10000)
            for a in bam.fetch("LG5", lo - 1, hi):
                if a.is_secondary or a.is_unmapped:
                    continue
                if a.reference_start < pos - 500 and a.reference_end > pos + 500:
                    n_span += 1
                endp = a.reference_end if side == "left" else a.reference_start + 1
                if not (lo <= endp <= hi):
                    continue
                cig = a.cigartuples
                clip = (cig[-1][1] if cig[-1][0] == 4 else 0) if side == "left" else (cig[0][1] if cig[0][0] == 4 else 0)
                if clip < 1000:
                    continue
                L = a.infer_read_length()
                qs, qe = a.query_alignment_start, a.query_alignment_end
                if a.is_reverse:
                    qs, qe = L - qe, L - qs
                if (side == "left") != a.is_reverse:
                    ca, cb = qe, L
                else:
                    ca, cb = 0, qs
                others = [s2 for s2 in seg.get(a.query_name, []) if not (s2["qs"] == qs and s2["qe"] == qe)]
                lab, loc = where(others, ca, cb)
                u = [h for h in hits.get(a.query_name, {}).get("unit", []) if min(cb, h["qend"]) - max(ca, h["qstart"]) > 500]
                jj = [j for j in jcalls.get(a.query_name, []) if min(cb, j["qe"]) - max(ca, j["qs"]) > 500]
                rows_e.append(dict(edge=name, position=pos, read=a.query_name, read_len=L, aln_end_at=endp,
                                   dist_to_edge=abs(endp - pos), mapq=a.mapping_quality, clipped_bp=clip,
                                   clipped_part_maps_to=lab, clipped_part_location=loc or "NA",
                                   unit_hits_in_clipped_part=len(u), J_in_clipped_part=",".join(j["jtype"] for j in jj) or "none",
                                   reads_spanning_edge_by_one_alignment=""))
            grows.append(dict(edge=name, position=pos, read="SUMMARY", read_len="", aln_end_at="", dist_to_edge="",
                              mapq="", clipped_bp="", clipped_part_maps_to=f"{len(rows_e)} reads end within 10 kb with >= 1 kb clip",
                              clipped_part_location="", unit_hits_in_clipped_part=sum(1 for x in rows_e if x["unit_hits_in_clipped_part"]),
                              J_in_clipped_part="", reads_spanning_edge_by_one_alignment=n_span))
            grows += rows_e
    X.write_tsv(RES / "r2_tmul_pacbio_gap_edges.tsv", grows, list(grows[0].keys()))

    # ---------------- summary
    nmol = len(set(mol.values()))
    upr = [p["n_unit_hits"] for p in per_read]
    mh = [p["max_head_to_tail_units"] for p in per_read]
    allper = [int(x) for p in per_read for x in p["periods_on_read"].split(";") if x != "NA"]
    endc = collections.Counter(); endm = collections.defaultdict(set)
    for e in ends:
        endc[e["end_class"]] += 1; endm[e["end_class"]].add(e["molecule"])
    S = []

    def add(k, v, d):
        S.append(dict(key=k, value=v, definition=d))
    add("reads_total", rows[-1]["n_reads"], "SRA spots (subreads) in SRR6902695-97")
    add("bases_total", rows[-1]["total_bases"], "")
    add("read_N50", rows[-1]["n50"], ""); add("read_max", rows[-1]["max_len"], "")
    add("coverage_x", rows[-1]["coverage_x_of_assembly"], f"total bases / assembly length {gsize}")
    add("baseline_depth_busco_mq0", round(base[0], 2), f"median per-gene mean depth, {len(genes)} single-copy BUSCO genes; 5-95 pct {q05[0]:.2f}-{q95[0]:.2f}")
    add("baseline_depth_busco_mq1", round(base[1], 2), f"as above, MAPQ>=1; 5-95 pct {q05[1]:.2f}-{q95[1]:.2f}")
    add("unit_reads", len(per_read), "reads with >= 1 hit of the T. multiceps unit probe")
    add("unit_molecules", nmol, "unit reads collapsed to molecules (consecutive spots of a run)")
    add("unit_hits_total", sum(upr), "")
    add("units_per_read_distribution", ";".join(f"{k}:{v}" for k, v in sorted(collections.Counter(upr).items())), "n_unit_hits:n_reads")
    add("max_head_to_tail_distribution", ";".join(f"{k}:{v}" for k, v in sorted(collections.Counter(mh).items())), "longest head-to-tail chain per read:n_reads")
    add("max_head_to_tail_units_one_read", max(mh) if mh else 0, "")
    add("reads_ge3_head_to_tail", sum(1 for x in mh if x >= 3), "")
    add("molecules_ge3_head_to_tail", len({p["molecule"] for p in per_read if p["max_head_to_tail_units"] >= 3}), "")
    add("period_on_reads_median", int(np.median(allper)) if allper else "NA",
        f"n={len(allper)}; 5-95 pct {pct(allper, 5):.0f}-{pct(allper, 95):.0f} (raw-read indels included)")
    ratios = [(h["qend"] - h["qstart"]) / (h["tend"] - h["tstart"]) for r_ in unit_reads for h in hits[r_]["unit"]
              if (h["tend"] - h["tstart"]) >= 0.95 * UL]
    rmed = float(np.median(ratios)) if ratios else float("nan")
    add("read_span_per_probe_bp_complete_units_median", round(rmed, 4),
        f"read bases per probe base over complete unit hits (n={len(ratios)}); raw-read insertion excess")
    add("period_on_reads_calibrated_median", round(float(np.median(allper)) / rmed) if allper else "NA",
        "median period on reads / median read-per-probe ratio (expected 5,366 if the period equals one probe length)")
    seven = sorted({p_["molecule"] for p_ in per_read if p_["max_head_to_tail_units"] >= 6})
    add("molecules_with_6_head_to_tail_units", len(seven), ";".join(seven) + " (terminal units truncated by the read ends are counted: "
        "each is a separate copy abutting its neighbour head to tail)")
    add("reads_with_both_orientations", sum(1 for p in per_read if p["both_orientations"] == "yes"), "unit hits of both orientations on one read")
    add("cn_unit_probe", round(cn_unit, 2), "ALL unit-like copies (array + X1-X5): median per-base coverage of the T. multiceps unit probe over all reads / "
        f"median over 40 control windows of their median per-base coverage ({cmm:.1f}); null control_i/median 5-95 pct {n05:.3f}-{n95:.3f}")
    add("cn_unit_probe_range", f"{cn_unit / n95:.2f}-{cn_unit / n05:.2f}", "CN / q95 .. CN / q05 of the control null")
    add("cn_unit_probe_null_minmax", f"{null.min():.3f}-{null.max():.3f}", "control_i / median(control), median-coverage version")
    add("cn_unit_probe_coverage_profile_5_50_95", f"{pct(unit_cov_profile, 5):.0f};{np.median(unit_cov_profile):.0f};{pct(unit_cov_profile, 95):.0f}",
        "per-base coverage along the unit probe (5th pct; median; 95th pct)")
    add("cn_unit_probe_totalbases_version", round(cn_unit_tot, 2), f"total aligned probe bases / median control total; control null 5-95 pct "
        f"{pct(null_tot, 5):.2f}-{pct(null_tot, 95):.2f} (inflated by repeats inside some windows; not used)")
    add("cn_tsol_probe", round(cn_tsol, 2), f"T. solium unit probe alone against the baited reads ({tsol_reads} reads, {tsol_hits} hits): "
        "median per-base coverage / control median coverage")
    # array copy number by probe segment: subtract the single-copy non-array copies that cover each segment
    # (catalogue, refunit coordinates: X3 173-5366; X1 and X5 1254-5366; X2 and X4 3755-5366; X5 not counted, see depth)
    for a, b, sub, who in ((200, 1200, 1, "X3"), (1300, 3700, 2, "X1, X3"), (3800, 5300, 4, "X1, X2, X3, X4")):
        seg_cn = float(np.median(unit_cov_profile[a - 1:b])) / cmm
        add(f"cn_probe_segment_{a}_{b}", round(seg_cn, 2), f"median per-base coverage of probe positions {a}-{b} / control median; "
            f"copies covering this segment: array units + {who}")
        add(f"cn_array_from_segment_{a}_{b}", round(seg_cn - sub, 2),
            f"segment CN minus {sub} single-copy non-array copies ({who}); range {seg_cn / n95 - sub:.2f}-{seg_cn / n05 - sub:.2f} (control null)")
    for jt in ("J_arm1", "J_arm2", "J_left", "J_ambiguous"):
        add(f"jtype_reads_{jt}", jcount.get(jt, 0), f"read segments assigned to {jt}; molecules {len(jmol.get(jt, ()))}")
    for k2, v in endc.most_common():
        add(f"array_end:{k2}", v, f"reads; molecules {len(endm[k2])}")
    add("arm_diff_SNV_sites_assessed", len(snv), "SNV differences between arm 1 and arm 2 (mirror register)")
    add("arm_diff_SNV_both_supported_mq1", sum(1 for d in snv if d["both_arm_alleles_supported_mq1"] == "yes"),
        "majority at arm-1 position = arm-1 allele AND majority at arm-2 position = arm-2 allele (MAPQ>=1)")
    if snv:
        add("arm_diff_median_depth_arm1pos_mq1", float(np.median([d["arm1pos_depth_mq1"] for d in snv])), "")
        add("arm_diff_median_depth_arm2pos_mq1", float(np.median([d["arm2pos_depth_mq1"] for d in snv])), "")
        f1 = [d["arm1pos_arm1allele_mq1"] / max(1, d["arm1pos_depth_mq1"]) for d in snv]
        f2 = [d["arm2pos_arm2allele_mq1"] / max(1, d["arm2pos_depth_mq1"]) for d in snv]
        add("arm_diff_median_own_allele_fraction_arm1pos", round(float(np.median(f1)), 3), "")
        add("arm_diff_median_own_allele_fraction_arm2pos", round(float(np.median(f2)), 3), "")
    for gr in grows:
        if gr["read"] == "SUMMARY":
            lands = collections.Counter(x["clipped_part_maps_to"] + (f" ({x['clipped_part_location'].split('(')[0]})" if x["clipped_part_location"] != "NA" else "")
                                        for x in grows if x["edge"] == gr["edge"] and x["read"] != "SUMMARY")
            add(f"gap_edge:{gr['edge']}", f"spanning_by_one_alignment={gr['reads_spanning_edge_by_one_alignment']}; "
                f"{gr['clipped_part_maps_to']}; with unit hits in the clipped part: {gr['unit_hits_in_clipped_part']}",
                "; ".join(f"{k} x{v}" for k, v in lands.most_common()) or "none")
    # reads spanning segments of the assembled region by one alignment (base-level BAM, primary or supplementary)
    with pysam.AlignmentFile(P / "bam" / "baited_vs_genome.bam") as bam:
        for nm, (a_, b_) in (("J_left..X4..A1-1..A1-3 (18175000-18192000)", (18175000, 18192000)),
                             ("A1-4..A1-5..J_arm1..spacer 2 kb (18196000-18212500)", (18196000, 18212500)),
                             ("whole arm 1 from X4 to J_arm1 (18177500-18206500)", (18177500, 18206500)),
                             ("spacer unique part (18212000-18228000)", (18212000, 18228000)),
                             ("J_arm2..A2-5..A2-3 (18230000-18246000)", (18230000, 18246000)),
                             ("A2-3..A2-1 (18246000-18259000)", (18246000, 18259000)),
                             ("right of gap 2 (18261000-18270000)", (18261000, 18270000))):
            al = [x for x in bam.fetch("LG5", a_, a_ + 1) if not x.is_secondary and x.reference_start < a_ and x.reference_end > b_]
            add(f"reads_spanning:{nm}", len(al), f"one alignment covers the whole interval; MAPQ>=1: {sum(x.mapping_quality >= 1 for x in al)}; "
                f"MAPQ>=20: {sum(x.mapping_quality >= 20 for x in al)}")
    # inverted junction classes (molecules), artefacts
    jcl = collections.Counter(); jclm = collections.defaultdict(set)
    for p_ in per_read:
        if p_["inverted_junction_classes"] == "none":
            continue
        for j in p_["inverted_junction_classes"].split(" || "):
            k = j.split(" [")[0].split("; read gap")[0]
            jcl[k] += 1; jclm[k].add(p_["molecule"])
    for k, v in jcl.most_common():
        add(f"inverted_junction:{k}", v, f"reads; molecules {len(jclm[k])}")
    add("reads_flagged_missed_adapter", sum(1 for p_ in per_read if p_["artefact_flag"] != "no"),
        ";".join(p_["read"] for p_ in per_read if p_["artefact_flag"] != "no") or "none")
    if snv:
        add("arm_diff_SNV_majority_arm2allele_at_arm1pos_mq1", sum(1 for d in snv if d["arm1pos_arm2allele_mq1"] > d["arm1pos_arm1allele_mq1"]),
            "SNV sites where reads aligned at the ARM-1 position carry the ARM-2 allele in the majority")
        add("arm_diff_SNV_majority_arm2allele_at_arm2pos_mq1", sum(1 for d in snv if d["arm2pos_arm2allele_mq1"] > d["arm2pos_arm1allele_mq1"]),
            "SNV sites where reads aligned at the arm-2 position carry the arm-2 allele in the majority")
        add("arm_diff_reads_total_arm1allele_mq1", sum(d["arm1pos_arm1allele_mq1"] + d["arm2pos_arm1allele_mq1"] for d in snv),
            "sum over SNV sites and both positions of read bases equal to the arm-1 allele")
        add("arm_diff_reads_total_arm2allele_mq1", sum(d["arm1pos_arm2allele_mq1"] + d["arm2pos_arm2allele_mq1"] for d in snv),
            "same for the arm-2 allele")
    X.write_tsv(RES / "r2_tmul_pacbio_array_summary.tsv", S, ["key", "value", "definition"])

    # ---------------- figure data: 30 most informative reads
    def score(p):
        return (p["max_head_to_tail_units"], p["n_unit_hits"], p["j_segments"] != "none", p["read_len"])
    reps, seenm = [], set()
    for p in sorted(per_read, key=score, reverse=True):
        if p["molecule"] in seenm:
            continue
        seenm.add(p["molecule"]); reps.append(p)
        if len(reps) >= 30:
            break
    # add reads that carry an array end of each class not yet represented
    for k2 in endc:
        if not any(e["read"] in {r["read"] for r in reps} and e["end_class"] == k2 for e in ends):
            e = next(e for e in ends if e["end_class"] == k2)
            p = next(p for p in per_read if p["read"] == e["read"])
            if p not in reps:
                reps.append(p)
    fig = []
    for i, p in enumerate(reps):
        L, H, js, nonu, sg = figsegs[p["read"]]
        for h in H:
            fig.append(dict(read=p["read"], read_rank=i + 1, read_len=L, seg_start=h["qstart"], seg_end=h["qend"],
                            seg_type=f"unit{h['strand']}", detail=f"probe {h['tstart']+1}-{h['tend']} id {h['identity']:.3f}"))
        for j in js:
            fig.append(dict(read=p["read"], read_rank=i + 1, read_len=L, seg_start=j["qs"], seg_end=j["qe"],
                            seg_type=j["jtype"], detail=f"strand {j['strand']} margin {j['margin']}"))
        for a, b in nonu:
            lab, loc = where(sg, a, b)
            fig.append(dict(read=p["read"], read_rank=i + 1, read_len=L, seg_start=a, seg_end=b,
                            seg_type="non-unit", detail=f"{lab} {loc or ''}".strip()))
    X.write_tsv(RES / "r2_fig_tmul_array_longreads.tsv", fig, list(fig[0].keys()))
    plot(fig, reps)
    for s in S:
        print(s["key"], "=", s["value"], "|", s["definition"])


def plot(fig, reps):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    col = {"unit+": "tab:blue", "unit-": "tab:red", "J_arm1": "tab:green", "J_arm2": "tab:purple", "J_left": "tab:orange",
           "J_ambiguous": "grey", "non-unit": "lightgrey"}
    n = len(reps)
    fig_, ax = plt.subplots(figsize=(13, 0.32 * n + 1.5))
    for i, p in enumerate(reps):
        y = n - i
        ax.plot([0, p["read_len"] / 1000], [y, y], color="black", lw=0.5)
        for f in fig:
            if f["read"] != p["read"]:
                continue
            h = 0.35 if f["seg_type"].startswith("unit") else (0.22 if f["seg_type"].startswith("J") else 0.1)
            ax.add_patch(plt.Rectangle((f["seg_start"] / 1000, y - h), (f["seg_end"] - f["seg_start"]) / 1000, 2 * h,
                                       color=col.get(f["seg_type"], "lightgrey"), lw=0))
        ax.text(-0.3, y, p["read"], ha="right", va="center", fontsize=6)
    ax.set_xlabel("position on read (kb)"); ax.set_yticks([]); ax.set_xlim(left=-0.5)
    handles = [plt.Rectangle((0, 0), 1, 1, color=c) for c in col.values()]
    ax.legend(handles, ["unit (+)", "unit (-)", "J_arm1", "J_arm2", "J_left", "J ambiguous", "other non-unit"], fontsize=7,
              loc="lower right")
    ax.set_title("T. multiceps PacBio subreads carrying 18K units (most informative molecules)", fontsize=9)
    fig_.tight_layout()
    fig_.savefig(RES / "r2_fig_tmul_array_longreads.png", dpi=130)


if __name__ == "__main__":
    main()
