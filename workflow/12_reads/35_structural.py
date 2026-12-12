#!/usr/bin/env python
"""35: structural differences at family loci (agent C2).

A. Zero-coverage blocks (agent B, results/read_based/zero_coverage_blocks.tsv) of the three Illumina runs
   only (BLOCK_RUNS / --block-runs; the table now also holds the 454 runs and Zambia, which are not used to
   define blocks: low-depth gaps) within +-2 kb of an OAF / oncA-like locus, plus one reference junction
   found in 33 (scaffold_01048 ~24,495 at L147, not spanned by any read).  Per block and run (7 runs):
   * mean depth in the block (dups excluded, all MAPQ) and its ratio to the run's BUSCO baseline;
   * soft-clip pile-ups (clip >= 15 bp) within +-30 bp of each block edge, and where the clipped
     sequences land (exact 20-mer search of the clip adjacent to the clip point in the contig and in
     the whole reference? -> contig only; plus SA-tag targets);
   * split reads (SA tag) joining the left flank to the right flank;
   * spanning pairs: one mate in [s-1500, s), the other in (e, e+1500], same contig, any orientation;
     their apparent insert (TLEN) is compared with the library insert + block length;
   * the Peruvian / GCA-Mexico assemblies: minimap2 -cx asm10 of the WBPS contig against tsol_hua,
     tsol_pun, tsol_mex; block covered? flanks joined across the block on one target contig?
   Classification rule (column `classification`):
   * homozygous_deletion_relative_to_reference: block without reads in every run of one isolate,
     reads present in the other isolate, AND (spanning pairs with insert ~ library + block length, or
     split reads joining the flanks, or an assembly of that isolate joining the flanks without the block);
   * divergent_haplotype: no reads but flanks are NOT joined (assembly has a different, non-aligning
     sequence between the flanks, or clipped reads land elsewhere);
   * assembly_artefact_in_reference: no / almost no reads in the reference isolate's own runs (Mexico);
   * unresolved otherwise.
B. Tandem-junction search at TSOL18 (contig_01408; collapsed segment from the contig start to the
   depth step at ~5.3 kb) and TSOL16 (contig_02541, whole contig collapsed): soft-clipped reads at the
   segment ends whose clipped part lands at the other end of the segment, SA-tag split reads joining
   the two ends, and outward-facing (RF) pairs in the FR libraries (SRR524725, SRR646564) spanning the
   two ends; mates of reads near the contig ends that map to other contigs (top partners).
Output: results/read_based/structural_family_loci.tsv, results/read_based/tandem_junction_evidence.tsv,
data/reads/variants/family/structural/ (PAFs).

Usage: 35_structural.py [--block-runs SRR524725,SRR646564,SRR650708] [--res-dir DIR] [--work-dir DIR]
  --block-runs  runs whose zero-coverage blocks define the candidate blocks (default BLOCK_RUNS = the 3 Illumina runs)
  --res-dir     where the two tables are written (default results/read_based)
  --work-dir    where block_contigs.fa and the PAFs are written (default data/reads/variants/family/structural)
All 7 runs are still measured at every block.
"""
from __future__ import annotations

import argparse
import importlib.util
import re
import subprocess
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np
import pandas as pd
import pysam
from pyfaidx import Fasta

_s = importlib.util.spec_from_file_location("fc", Path(__file__).with_name("39_family_common.py"))
fc = importlib.util.module_from_spec(_s)
_s.loader.exec_module(fc)
OUT = fc.VARDIR / "structural"
# Runs whose zero-coverage blocks define the candidate blocks (the committed outputs were made from these three;
# agent B2 later added the 454 runs and Zambia to zero_coverage_blocks.tsv - 49 instead of 3 blocks if they were used).
BLOCK_RUNS = ["SRR524725", "SRR646564", "SRR650708"]
RES = fc.RES
REF = Fasta(str(fc.REF))
SKIP = 0x4 | 0x100 | 0x200 | 0x400
BAMS = {r: pysam.AlignmentFile(str(fc.FAMBAMDIR / f"{r}.family.bam")) for r in fc.RUNS}
FULLBAMS = {r: pysam.AlignmentFile(str(fc.BAMDIR / f"{r}.bam")) for r in fc.RUNS}
BASE = pd.read_csv(fc.VARDIR / "baselines_all_runs_bedcov.tsv", sep="\t").set_index("run").baseline_bedcov.to_dict()
INSERT = {"SRR524725": 506, "SRR646564": 307, "SRR650708": 2540, "SRR14668031": 189}
ASM = {"tsol_hua": fc.ROOT / "data/antigen_family/genomes_tsol/tsol_hua.fa",
       "tsol_pun": fc.ROOT / "data/antigen_family/genomes_tsol/tsol_pun.fa",
       "tsol_mex": fc.ROOT / "data/antigen_family/genomes_tsol/tsol_mex.fa"}


def mean_depth(run, contig, s0, e):
    tot = 0
    for col in BAMS[run].pileup(contig, s0, e, truncate=True, stepper="nofilter", min_base_quality=0,
                                ignore_overlaps=False, flag_filter=SKIP, max_depth=10_000_000):
        tot += col.get_num_aligned()
    return tot / max(1, e - s0)


def clip_info(rd):
    """(left_clip_len, right_clip_len) of soft clips."""
    c = rd.cigartuples
    lc = c[0][1] if c[0][0] == 4 else 0
    rc = c[-1][1] if c[-1][0] == 4 else 0
    return lc, rc


def locate(seq, contig_seq, k=20):
    """positions (1-based, strand) where the first k bases of seq occur exactly in contig_seq."""
    if len(seq) < k:
        return []
    q = seq[:k].upper()
    hits = [(m.start() + 1, "+") for m in re.finditer(f"(?={q})", contig_seq)]
    rq = fc.revcomp(q)
    hits += [(m.start() + 1, "-") for m in re.finditer(f"(?={rq})", contig_seq)]
    return hits


def edge_clips(run, contig, pos, side, w=30, minclip=15):
    """reads with a soft clip >= minclip whose clip point lies within pos+-w.  side='right' -> clip at the
    read's right end (sequence continues beyond the left edge of a block / end of a segment);
    'left' -> clip at the read's left end."""
    cseq = str(REF[contig][:]).upper()
    pts, lands = Counter(), Counter()
    n = 0
    for rd in BAMS[run].fetch(contig, max(0, pos - w - 600), pos + w + 600):
        if rd.flag & SKIP or rd.cigartuples is None:
            continue
        lc, rc = clip_info(rd)
        if side == "right" and rc >= minclip and abs(rd.reference_end - pos) <= w:
            n += 1
            pts[rd.reference_end] += 1
            clip = rd.query_sequence[-rc:]
            for h in locate(clip, cseq)[:3]:
                lands[f"{h[0]}{h[1]}"] += 1
            if not locate(clip, cseq):
                lands["not_on_contig"] += 1
        if side == "left" and lc >= minclip and abs(rd.reference_start + 1 - pos) <= w:
            n += 1
            pts[rd.reference_start + 1] += 1
            clip = rd.query_sequence[:lc]
            # the part adjacent to the clip point is the END of the clipped sequence
            for h in locate(fc.revcomp(clip), cseq)[:3]:
                lands[f"rc_end:{h[0]}{h[1]}"] += 1
            if not locate(fc.revcomp(clip), cseq):
                lands["not_on_contig"] += 1
    return n, pts, lands


def sa_targets(run, contig, lo, hi):
    tg = Counter()
    for rd in BAMS[run].fetch(contig, lo, hi):
        if rd.flag & SKIP or not rd.has_tag("SA"):
            continue
        for sa in rd.get_tag("SA").rstrip(";").split(";"):
            c, p, st, cig, mq, nm = sa.split(",")
            tg[f"{c}:{int(p) // 100 * 100}{st}"] += 1
    return tg


def spanning_pairs(run, contig, s, e, flank=1500):
    """pairs with one mate in [s-flank, s) and the other in (e, e+flank]."""
    tl, orient = [], Counter()
    for rd in FULLBAMS[run].fetch(contig, max(0, s - flank), s):
        if rd.flag & (SKIP | 0x800) or not rd.is_paired or rd.mate_is_unmapped:
            continue
        if rd.next_reference_name != contig or rd.reference_start >= s:
            continue
        if e < rd.next_reference_start <= e + flank:
            tl.append(abs(rd.template_length))
            o = ("F" if not rd.is_reverse else "R") + ("R" if rd.mate_is_reverse else "F")
            orient[o] += 1
    return len(tl), (int(np.median(tl)) if tl else None), orient


def assembly_check(contig, s, e):
    """align the WBPS contig to each other assembly; is [s,e) covered? are the flanks joined?"""
    res = {}
    for name, fa in ASM.items():
        paf = OUT / f"blockcontigs_vs_{name}.paf"
        al = []
        for line in open(paf):
            f = line.split("\t")
            if f[0] != contig:
                continue
            cg = next((t[5:] for t in f[12:] if t.startswith("cg:Z:")), "")
            al.append(dict(qs=int(f[2]), qe=int(f[3]), strand=f[4], t=f[5], ts=int(f[7]), te=int(f[8]),
                           ident=int(f[9]) / max(1, int(f[10])), alen=int(f[10]), mapq=int(f[11]), cg=cg))
        # query (WBPS) bases inside [s, e) that are ALIGNED (M) vs inside large insertions (I >= 500 bp =
        # sequence absent from the other assembly), from the CIGAR; query coordinates run forward for
        # '+' and backward for '-' alignments.
        aligned, big_ins = 0, []
        for a in al:
            if a["mapq"] < 1:
                continue
            ops = re.findall(r"(\d+)([MID])", a["cg"])
            if a["strand"] == "-":
                ops = ops[::-1]
            q = a["qs"]
            for n, op in ops:
                n = int(n)
                if op == "M":
                    aligned += max(0, min(q + n, e) - max(q, s))
                    q += n
                elif op == "I":
                    if n >= 500:
                        big_ins.append(f"{a['t']}:{q}-{q + n}({n} bp absent)")
                    q += n
        cov = min(1.0, aligned / (e - s))  # overlapping alignments (paralogous hits) can double-count
        left = [a for a in al if a["qs"] < s - 200 and a["qe"] > s - 1000]
        right = [a for a in al if a["qe"] > e + 200 and a["qs"] < e + 1000]
        joined = ""
        for a in left:
            for b in right:
                if a["t"] == b["t"] and a["strand"] == b["strand"]:
                    if a["strand"] == "+":
                        gap = b["ts"] - a["te"] - (b["qs"] - a["qe"])
                    else:
                        gap = a["ts"] - b["te"] - (b["qs"] - a["qe"])
                    tgap = (b["ts"] - a["te"]) if a["strand"] == "+" else (a["ts"] - b["te"])
                    joined = f"{a['t']}: flanks on one contig, target gap {tgap} bp vs query gap {b['qs'] - a['qe']} bp"
        # within-alignment check: one alignment spanning the block with a big deletion
        span = [a for a in al if a["qs"] < s - 100 and a["qe"] > e + 100]
        res[name] = dict(frac_block_aligned=round(cov, 3), large_gaps_in_this_assembly=";".join(big_ins), flanks_joined=joined,
                         spanning_alignment=";".join(f"{a['t']}:{a['ts']}-{a['te']}({a['strand']},id {a['ident']:.3f})" for a in span),
                         left_flank_targets=";".join(sorted({f"{a['t']}:{a['ts']}-{a['te']}{a['strand']}" for a in left})),
                         right_flank_targets=";".join(sorted({f"{a['t']}:{a['ts']}-{a['te']}{a['strand']}" for a in right})))
    return res


def block_rows(block_runs=BLOCK_RUNS):
    Z = pd.read_csv(fc.RES / "zero_coverage_blocks.tsv", sep="\t")
    Z = Z[Z.sample_id.isin(block_runs)]
    L = fc.all_loci()
    blocks = defaultdict(list)
    for z in Z.itertuples():
        for l in L[L.contig == z.contig].itertuples():
            if z.start0 < l.end + 2000 and z.end > l.start - 1 - 2000:
                blocks[(z.contig, l.locus)].append((z.start0, z.end, z.sample_id))
    out = []
    for (contig, locus), bl in blocks.items():
        s = min(b[0] for b in bl)
        e = max(b[1] for b in bl)
        out.append(dict(contig=contig, locus=locus, s0=s, e=e, zero_runs=",".join(sorted({b[2] for b in bl})),
                        agentB_blocks=";".join(f"{b[2]}:{b[0]}-{b[1]}" for b in sorted(bl, key=lambda x: (x[2], x[0])))))
    # reference junction at L147 (no read spans; found by 33)
    out.append(dict(contig="pathogen_TSM_scaffold_01048", locus="tsol_wbps:L147", s0=24494, e=24496,
                     zero_runs="(no spanning reads; not a zero-depth block)", agentB_blocks="", kind="junction"))
    return out


def main():
    global OUT, RES
    ap = argparse.ArgumentParser(description="35: structural differences at family loci (see module docstring)")
    ap.add_argument("--block-runs", default=",".join(BLOCK_RUNS),
                    help="comma-separated runs whose zero-coverage blocks define the candidates (default: %(default)s)")
    ap.add_argument("--res-dir", default=str(RES), help="output directory of the two tables (default: %(default)s)")
    ap.add_argument("--work-dir", default=str(OUT), help="directory for block_contigs.fa and PAFs (default: %(default)s)")
    args = ap.parse_args()
    OUT, RES = Path(args.work_dir), Path(args.res_dir)
    OUT.mkdir(parents=True, exist_ok=True)
    RES.mkdir(parents=True, exist_ok=True)
    rows = []
    blocks = block_rows([r for r in args.block_runs.split(",") if r])
    q = OUT / "block_contigs.fa"
    with open(q, "w") as fh:
        for c in sorted({b["contig"] for b in blocks}):
            fh.write(f">{c}\n{str(REF[c][:])}\n")
    for name, fa in ASM.items():
        paf = OUT / f"blockcontigs_vs_{name}.paf"
        with open(paf, "w") as fh:
            subprocess.run(["nice", "-n", "10", f"{fc.ENVBIN}/minimap2", "-t", "1", "-cx", "asm10", str(fa), str(q)],
                           stdout=fh, stderr=subprocess.DEVNULL, check=True)
    for b in blocks:
        contig, s, e = b["contig"], b["s0"], b["e"]
        L = e - s
        asm = assembly_check(contig, s, e)
        base = dict(b)
        base["block_len"] = L
        for run in fc.RUNS:
            r = dict(base)
            r["run"] = run
            r["origin"] = fc.RUN_ORIGIN[run]
            md = mean_depth(run, contig, s, e)
            r["mean_depth_block"] = round(md, 2)
            r["ratio_block"] = round(md / BASE[run], 3)
            r["mean_depth_left_flank_1kb"] = round(mean_depth(run, contig, max(0, s - 1000), s), 2)
            r["mean_depth_right_flank_1kb"] = round(mean_depth(run, contig, e, min(len(REF[contig]), e + 1000)), 2)
            nl, ptl, ll = edge_clips(run, contig, s, "right")
            nr, ptr, lr = edge_clips(run, contig, e + 1, "left")
            r["clips_at_left_edge"] = nl
            r["left_edge_clip_points"] = ";".join(f"{k}:{v}" for k, v in ptl.most_common(3))
            r["left_edge_clip_lands"] = ";".join(f"{k}:{v}" for k, v in ll.most_common(4))
            r["clips_at_right_edge"] = nr
            r["right_edge_clip_points"] = ";".join(f"{k}:{v}" for k, v in ptr.most_common(3))
            r["right_edge_clip_lands"] = ";".join(f"{k}:{v}" for k, v in lr.most_common(4))
            sa = sa_targets(run, contig, max(0, s - 100), s + 100)
            r["SA_targets_near_left_edge"] = ";".join(f"{k}:{v}" for k, v in sa.most_common(4))
            if run in INSERT:
                n, med, o = spanning_pairs(run, contig, s, e)
                r["spanning_pairs"] = n
                r["spanning_pairs_median_tlen"] = med
                r["spanning_pairs_orientation"] = ";".join(f"{k}:{v}" for k, v in o.items())
                r["expected_tlen_if_deleted"] = INSERT[run] + L if run != "SRR650708" else f"FR ~225+{L} / RF ~2540+{L}"
            for name, a in asm.items():
                for k, v in a.items():
                    r[f"{name}_{k}"] = v
            rows.append(r)
    S = pd.DataFrame(rows)
    # classification per block
    cls = {}
    for (contig, locus, s0), g in S.groupby(["contig", "locus", "s0"]):
        g = g.set_index("run")
        mex = [g.loc[r, "ratio_block"] for r in ("SRR524725", "SRR522869", "SRR522868")]
        per = [g.loc[r, "ratio_block"] for r in ("SRR646564", "SRR650708")]
        span_ok = any((g.loc[r, "spanning_pairs"] or 0) >= 2 for r in ("SRR646564", "SRR650708"))
        asm_join = any(str(g.iloc[0][f"{a}_large_gaps_in_this_assembly"]) not in ("", "nan") and
                       g.iloc[0][f"{a}_frac_block_aligned"] < 0.2 for a in ("tsol_hua", "tsol_pun"))
        asm_cov = [g.iloc[0][f"{a}_frac_block_aligned"] for a in ("tsol_hua", "tsol_pun")]
        if g.iloc[0].get("kind", "") == "junction":
            c = ("reference consensus error: no read spans 24493-24495 in any run, but read pairs span it with normal "
                 "insert sizes; clipped sequences show ~48 bp (CT-rich, tandem-repeat-like) present in the reads of every "
                 "run and missing from the WBPS consensus, inside the 3'-most coding exon of L147 (24357-24513, minus "
                 "strand); not an isolate difference")
        elif max(per) < 0.1 and min(mex[:1]) > 0.5:
            if span_ok or asm_join:
                c = "homozygous_deletion_relative_to_reference (Peruvian material); supported by " + \
                    ", ".join(x for x, y in (("spanning pairs", span_ok), ("Peruvian assembly joins flanks", asm_join)) if y)
            elif max(asm_cov) < 0.2:
                c = "absent from Peruvian reads and assemblies; no junction evidence -> deletion or divergent haplotype (unresolved)"
            else:
                c = "unresolved"
        elif mex[0] < 0.1:
            c = "assembly_artefact_in_reference or unmappable sequence (no reads in the reference isolate)"
        else:
            c = "unresolved"
        cls[(contig, locus, s0)] = c
    S["classification"] = [cls[(r.contig, r.locus, r.s0)] for r in S.itertuples()]
    S.to_csv(RES / "structural_family_loci.tsv", sep="\t", index=False)
    print(S[["contig", "locus", "s0", "e", "run", "mean_depth_block", "ratio_block", "clips_at_left_edge",
             "clips_at_right_edge", "spanning_pairs", "spanning_pairs_median_tlen", "tsol_hua_frac_block_aligned",
             "tsol_pun_frac_block_aligned", "tsol_mex_frac_block_aligned", "classification"]].to_string())
    tandem()


def depth_step(contig, run, lo, hi):
    """position of the largest drop in 200-bp mean depth (all alignments) between lo and hi."""
    f = fc.ROOT / f"data/reads/depth/{run}/family_contigs_perbase.tsv.gz"
    d = pd.read_csv(f, sep="\t", usecols=["contig", "pos1", "depth_all"])
    d = d[d.contig == contig].set_index("pos1").depth_all
    v = d.reindex(range(1, len(REF[contig]) + 1), fill_value=0).values.astype(float)
    best, bp = 0, None
    for p in range(lo, hi):
        a, b = v[max(0, p - 200):p].mean(), v[p:p + 200].mean()
        if a - b > best:
            best, bp = a - b, p
    return bp, round(v[max(0, bp - 200):bp].mean(), 1), round(v[bp:bp + 200].mean(), 1)


def tandem():
    rows = []
    segs = {}
    for run in fc.ILLUMINA:
        bp, a, b = depth_step("pathogen_TSM_contig_01408", run, 4500, 6500)
        segs[run] = bp
        rows.append(dict(locus="tsol_wbps:L050 (TSOL18)", contig="pathogen_TSM_contig_01408", run=run,
                         evidence="depth step (largest drop of 200-bp mean depth in 4.5-6.5 kb)",
                         value=f"pos {bp}: {a} -> {b} reads"))
    ends = {"pathogen_TSM_contig_01408": (1, int(np.median(list(segs.values())))),
            "pathogen_TSM_contig_02541": (1, len(REF["pathogen_TSM_contig_02541"]))}
    for contig, (s1, e1) in ends.items():
        lab = "tsol_wbps:L050 (TSOL18)" if "01408" in contig else "tsol_wbps:L079 (TSOL16)"
        cseq = str(REF[contig][:]).upper()
        for run in fc.RUNS:
            # clips at the segment end (right clips) and at the segment start (left clips)
            n_e, pts_e, land_e = edge_clips(run, contig, e1, "right", w=60)
            n_s, pts_s, land_s = edge_clips(run, contig, s1, "left", w=60)
            sa_e = sa_targets(run, contig, max(0, e1 - 300), e1)
            sa_s = sa_targets(run, contig, 0, s1 + 300)
            # outward pairs (FR libraries): forward read near the segment end, reverse mate near the start
            outward, partners = 0, Counter()
            for rd in FULLBAMS[run].fetch(contig, max(0, e1 - 800), min(len(cseq), e1 + 50)):
                if rd.flag & (SKIP | 0x800) or not rd.is_paired or rd.mate_is_unmapped:
                    continue
                if rd.next_reference_name != contig:
                    partners[rd.next_reference_name] += 1
                    continue
                if not rd.is_reverse and rd.mate_is_reverse and rd.next_reference_start < s1 + 800 and \
                        rd.next_reference_start < rd.reference_start:
                    outward += 1
            partners_s = Counter()
            for rd in FULLBAMS[run].fetch(contig, 0, s1 + 800):
                if rd.flag & (SKIP | 0x800) or not rd.is_paired or rd.mate_is_unmapped:
                    continue
                if rd.next_reference_name != contig:
                    partners_s[rd.next_reference_name] += 1
            rows.append(dict(locus=lab, contig=contig, run=run, segment=f"{s1}-{e1}",
                             evidence="soft clips >= 15 bp at segment end (right clips) and where the clipped 20-mer lands on the contig",
                             value=f"n={n_e}; clip points {dict(pts_e.most_common(3))}; lands {dict(land_e.most_common(4))}"))
            rows.append(dict(locus=lab, contig=contig, run=run, segment=f"{s1}-{e1}",
                             evidence="soft clips >= 15 bp at segment start (left clips; contig start = edge)",
                             value=f"n={n_s}; clip points {dict(pts_s.most_common(3))}; lands {dict(land_s.most_common(4))}"))
            rows.append(dict(locus=lab, contig=contig, run=run, segment=f"{s1}-{e1}",
                             evidence="SA-tag (split read) targets near segment end / start",
                             value=f"end: {dict(sa_e.most_common(4))}; start: {dict(sa_s.most_common(4))}"))
            rows.append(dict(locus=lab, contig=contig, run=run, segment=f"{s1}-{e1}",
                             evidence="outward-facing pairs (F read near end, R mate near start)" +
                                      (" - NOT diagnostic: mate-pair library is RF by construction" if run == "SRR650708" else ""),
                             value=str(outward)))
            rows.append(dict(locus=lab, contig=contig, run=run, segment=f"{s1}-{e1}",
                             evidence="mates on other contigs: reads within 800 bp of segment end / of contig start",
                             value=f"end: {dict(partners.most_common(4))}; start: {dict(partners_s.most_common(4))}"))
    T = pd.DataFrame(rows)
    T.to_csv(RES / "tandem_junction_evidence.tsv", sep="\t", index=False)
    pd.set_option("display.width", 250)
    pd.set_option("display.max_colwidth", 160)
    print(T.to_string())


if __name__ == "__main__":
    main()
