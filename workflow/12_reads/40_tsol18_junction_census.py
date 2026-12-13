#!/usr/bin/env python
"""40: complete junction census at the TSOL18 locus (pathogen_TSM_contig_01408), every library (round 2, S1-01).

Stage 1 - unbiased discovery (all 7 runs; full BAMs data/reads/bam/<RUN>.bam):
  * every primary/supplementary alignment on contig_01408 with a soft/hard clip >= 15 nt contributes a clip
    position (side R = clipped at its right end, i.e. the read continues to the right into something else;
    side L = clipped at its left end).  Positions are pooled over runs and single-linked (gap <= 3 bp).
    A cluster is kept when >= 4 non-duplicate reads in at least one run support it (CLUSTER_MIN).
  * where the clipped sequence continues: column-majority consensus of the outward clipped sequences of the
    Illumina reads (454 excluded: homopolymer indels shift columns; 454 is used when no Illumina read exists),
    blastn -task blastn-short (word 7, dust no, e <= 1e-3) against the whole reference, plus a tally of SA tags;
  * discordant / inter-contig read pairs (paired runs): mate on another contig, or same contig with RF / FF /
    RR orientation or an insert beyond the library's 99.5 % quantile (MP library: RF expected), binned 500 bp.
  Output results/read_based/r2_tsol18_clip_clusters.tsv (every cluster, incl. those judged noise, with the
  reason), data/reads/r2_locus/clip_events.tsv.gz, data/reads/r2_locus/clip_consensus.fa.
Stage 2 - census: a catalogue of junctions (pairs of breakends) is built from the clusters judged real and
  from the fixed classes (HT, EF, controls); every read near each breakend is classified by its OUTWARD sequence
  against all candidate continuations at that breakend (reference continuation included) with the anchor rule
  m nt aligned on the retained side and m nt matching the continuation (m = 15 Illumina, 25 for 454; edit
  distance <= 15 % / 20 % of the first 30 / 40 nt).  A read that crosses a junction is seen at both breakends
  (clipped on one side, aligned on the other); templates are counted once per junction (query name).  Read
  pairs with the two mates on the two retained segments, pointing at the breakends (FR; RF for the mate-pair
  library), with implied insert inside the library's 0.5-99.5 % insert range, are counted separately.
  Single-copy expectation: the same code at ~3000 evenly spaced reference adjacencies inside the 678
  single-copy BUSCO odb10 gene spans (mean, median, variance/mean, gamma-Poisson shape); copies per haploid
  genome = count / mean; 95 % interval by inverting count ~ NB(mean c*E, shape k from the controls).
  Output results/read_based/r2_tsol18_junction_census.tsv, r2_superseded_files.tsv,
  data/reads/r2_locus/controls_<RUN>.tsv.gz, data/reads/r2_locus/junction_reads.tsv.gz (per-read calls).

Inputs: data/reads/bam/<RUN>.bam(+.bai), data/reads/ref/tsol_wbps_mt.fa, BUSCO odb10 full_table.tsv,
data/reads/r2_locus/blastdb (made by `makeblastdb -in data/reads/ref/tsol_wbps_mt.fa -dbtype nucl -out
data/reads/r2_locus/blastdb/tsol_wbps_mt -parse_seqids`; made automatically if absent).
Command (repo root): nice -n 10 python workflow/12_reads/40_tsol18_junction_census.py [--stage all|discover|census]
Deterministic (no sampling).  1 thread.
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
import pysam

_s = importlib.util.spec_from_file_location("lc", Path(__file__).with_name("49_r2_locus_common.py"))
lc = importlib.util.module_from_spec(_s)
_s.loader.exec_module(lc)

CLIP_MIN = 15
CLUSTER_MIN = 4
LINK_GAP = 3
CONS_MIN_DEPTH = 3
CONS_MIN_FRAC = 0.6
CONS_MAXLEN = 60
OUT_CLUSTERS = lc.RES / "r2_tsol18_clip_clusters.tsv"
OUT_CENSUS = lc.RES / "r2_tsol18_junction_census.tsv"
WORK = lc.WORK


# ============================================================================================ helpers
def ensure_blastdb():
    if not Path(str(lc.BLASTDB) + ".nsq").exists() and not Path(str(lc.BLASTDB) + ".00.nsq").exists():
        lc.BLASTDB.parent.mkdir(parents=True, exist_ok=True)
        subprocess.run([str(lc.ENVBIN / "makeblastdb"), "-in", str(lc.REF), "-dbtype", "nucl", "-out",
                        str(lc.BLASTDB), "-parse_seqids"], check=True, capture_output=True)


def blast_short(queries: dict) -> pd.DataFrame:
    """queries name -> seq.  Returns all HSPs (outfmt 6 + qlen)."""
    if not queries:
        return pd.DataFrame()
    ensure_blastdb()
    fa = WORK / "tmp_blast_query.fa"
    with open(fa, "w") as fh:
        for k, v in queries.items():
            fh.write(f">{k}\n{v}\n")
    cols = "qseqid sseqid pident length mismatch gapopen qstart qend sstart send evalue bitscore qlen"
    r = subprocess.run([str(lc.ENVBIN / "blastn"), "-task", "blastn-short", "-db", str(lc.BLASTDB), "-query",
                        str(fa), "-outfmt", "6 " + cols, "-evalue", "1e-3", "-dust", "no", "-word_size", "7",
                        "-max_target_seqs", "20", "-num_threads", "1"], check=True, capture_output=True, text=True)
    rows = [l.split("\t") for l in r.stdout.strip().split("\n") if l]
    d = pd.DataFrame(rows, columns=cols.split())
    for c in cols.split()[2:]:
        d[c] = pd.to_numeric(d[c])
    return d


def consensus(seqs: list, maxlen: int = CONS_MAXLEN):
    """Column-majority consensus of sequences aligned at offset 0.  Returns (cons, depth list, frac list,
    per-column counts) - stops when depth < CONS_MIN_DEPTH or majority fraction < CONS_MIN_FRAC."""
    cons, dep, frac, cols = [], [], [], []
    for i in range(maxlen):
        c = Counter(s[i] for s in seqs if len(s) > i and s[i] in "ACGT")
        n = sum(c.values())
        if n < CONS_MIN_DEPTH:
            break
        b, k = c.most_common(1)[0]
        if k / n < CONS_MIN_FRAC:
            break
        cons.append(b)
        dep.append(n)
        frac.append(k / n)
        cols.append(dict(c))
    return "".join(cons), dep, frac, cols


def consensus_haplotypes(seqs: list, depth: int = 0, maxdepth: int = 3):
    """Consensus; where it stops at a column with >= 2 bases each carried by >= 3 reads, the reads are split by
    that base and each group is resolved recursively.  Returns [(consensus, n_reads), ...] largest first."""
    cons, dep, frac, cols = consensus(seqs)
    i = len(cons)
    if len(cons) < CONS_MAXLEN and depth < maxdepth:
        c = Counter(s[i] for s in seqs if len(s) > i and s[i] in "ACGT")
        top = [b for b, k in c.most_common(3) if k >= CONS_MIN_DEPTH]
        if len(top) >= 2:
            out = []
            for b in top:
                sub = [s for s in seqs if len(s) > i and s[i] == b]
                out += consensus_haplotypes(sub, depth + 1, maxdepth)
            return sorted(out, key=lambda x: -x[1])
    return [(cons, len(seqs))]


def landing_from_blast(hits: pd.DataFrame, qname: str, qlen: int):
    """Best landing breakend of an outward consensus: (contig, pos, side, pident, alen, n_equal_best, note)."""
    h = hits[hits.qseqid == qname] if len(hits) else hits
    if len(h) == 0:
        return None
    h = h.sort_values(["bitscore", "length"], ascending=False)
    best = h.iloc[0]
    neq = int((h.bitscore >= best.bitscore - 1e-6).sum())
    plus = best.send >= best.sstart
    # partner breakend = subject position of the first aligned outward base; outward bases before qstart are a
    # non-reference insert between the two breakends (micro-insertion or a copy diverged from the reference)
    pos = int(best.sstart)
    side = "L" if plus else "R"
    return dict(contig=best.sseqid.replace("lcl|", ""), pos=pos, side=side, pident=float(best.pident),
                alen=int(best.length), qstart=int(best.qstart), n_equal_best=neq, bitscore=float(best.bitscore),
                second=float(h.iloc[1].bitscore) if len(h) > 1 else 0.0)


def orientation_of(side1: str, side2: str) -> str:
    return "direct" if side1 != side2 else "inverted"


# ============================================================================================ stage 1
def scan_run(run: str, contig: str, L: int):
    """clip events and pair records for one run on one contig."""
    b = lc.bam(run)
    kind = lc.LIB[run]["kind"]
    ev, pairs = [], []
    cov = np.zeros(L + 2, dtype=np.int32)
    for r in b.fetch(contig):
        if r.flag & lc.SKIP or r.cigartuples is None:
            continue
        if not r.is_supplementary and not r.is_duplicate:
            cov[r.reference_start + 1:r.reference_end + 1] += 1  # read-start/end coverage proxy (1-based)
        lcl, rcl, lh, rh = lc.clip_lens(r)
        q = r.query_sequence.upper() if r.query_sequence else ""
        sa = r.get_tag("SA").split(";")[0] if r.has_tag("SA") else ""
        common = dict(run=run, qname=r.query_name, dup=int(r.is_duplicate), supp=int(r.is_supplementary),
                      strand="-" if r.is_reverse else "+", mapq=r.mapping_quality, sa=sa)
        if lcl >= CLIP_MIN:
            ev.append(dict(side="L", pos=r.reference_start + 1, clip=lcl, hard=int(lh),
                           outward=(lc.rc(q[:lcl]) if not lh else ""), **common))
        if rcl >= CLIP_MIN:
            ev.append(dict(side="R", pos=r.reference_end, clip=rcl, hard=int(rh),
                           outward=(q[len(q) - rcl:] if not rh else ""), **common))
        if kind in ("PE", "MP") and r.is_paired and not r.is_supplementary and not r.mate_is_unmapped:
            pairs.append(dict(run=run, qname=r.query_name, dup=int(r.is_duplicate), pos=r.reference_start + 1,
                              end=r.reference_end, strand="-" if r.is_reverse else "+",
                              mate_contig=r.next_reference_name, mate_pos=r.next_reference_start + 1,
                              mate_strand="-" if r.mate_is_reverse else "+", tlen=r.template_length,
                              mapq=r.mapping_quality))
    return ev, pairs, cov


def cluster_positions(ev: pd.DataFrame):
    out = []
    for side, g in ev.groupby("side"):
        ps = sorted(g.pos.unique())
        cur = [ps[0]]
        for p in ps[1:]:
            if p - cur[-1] <= LINK_GAP:
                cur.append(p)
            else:
                out.append((side, cur))
                cur = [p]
        out.append((side, cur))
    return out


def pair_orientation(p) -> str:
    if p["mate_contig"] != p["contig"]:
        return "inter"
    a_left = p["pos"] <= p["mate_pos"]
    s1, s2 = (p["strand"], p["mate_strand"]) if a_left else (p["mate_strand"], p["strand"])
    return {("+", "-"): "FR", ("-", "+"): "RF", ("+", "+"): "FF", ("-", "-"): "RR"}[(s1, s2)]


def insert_stats(run: str, npts: int = 400) -> dict:
    """Empirical insert range of the run from proper-orientation pairs at BUSCO control points."""
    kind = lc.LIB[run]["kind"]
    if kind == "SE":
        return {}
    pts = lc.busco_points()
    pts = pts.iloc[np.linspace(0, len(pts) - 1, npts).astype(int)]
    b = lc.bam(run)
    fr, rf = [], []
    seen = set()
    for c, p in zip(pts.contig, pts.pos):
        for r in b.fetch(c, p - 1, p):
            if r.flag & (lc.SKIP | 0x400 | 0x800) or not r.is_paired or r.mate_is_unmapped:
                continue
            if r.next_reference_name != c or r.template_length <= 0 or r.query_name in seen:
                continue
            seen.add(r.query_name)
            if not r.is_reverse and r.mate_is_reverse:
                fr.append(r.template_length)
            elif r.is_reverse and not r.mate_is_reverse:
                rf.append(r.template_length)
    use = rf if kind == "MP" else fr
    lo, hi, med = lc.insert_bounds(use, kind)
    return dict(run=run, kind=kind, n_fr=len(fr), n_rf=len(rf), frac_rf=len(rf) / max(1, len(fr) + len(rf)),
                ins_lo=lo, ins_hi=hi, ins_med=med,
                fr_q995=float(np.percentile(fr, 99.5)) if len(fr) > 50 else float("nan"))


def discover(contig: str = lc.C18, out_clusters: Path = OUT_CLUSTERS, tag: str = "tsol18"):
    L = len(lc.seq(contig))
    WORK.mkdir(parents=True, exist_ok=True)
    allev, allpairs, covs = [], [], {}
    for run in lc.RUNS:
        ev, pairs, cov = scan_run(run, contig, L)
        allev += ev
        allpairs += pairs
        covs[run] = cov
        print(f"[discover] {run}: {len(ev)} clip events, {len(pairs)} paired records", file=sys.stderr)
    ev = pd.DataFrame(allev)
    with gzip.open(WORK / f"{tag}_clip_events.tsv.gz", "wt") as fh:
        ev.drop(columns=["outward"]).to_csv(fh, sep="\t", index=False)
    ins = pd.DataFrame([insert_stats(r) for r in lc.RUNS if lc.LIB[r]["kind"] != "SE"])
    lc.write_tsv(ins, WORK / "insert_stats.tsv")
    insd = ins.set_index("run").to_dict("index")

    rows, queries = [], {}
    for side, ps in cluster_positions(ev):
        g = ev[(ev.side == side) & ev.pos.isin(ps)]
        nd = g[g.dup == 0]
        per_run = {r: nd[nd.run == r].qname.nunique() for r in lc.RUNS}
        if max(per_run.values()) < CLUSTER_MIN:
            continue
        mode = int(nd.pos.mode().iloc[0]) if len(nd) else int(g.pos.mode().iloc[0])
        cid = f"{tag}_{side}{mode}"
        # outward sequences re-anchored at the cluster mode position
        ill = nd[(nd.hard == 0) & nd.run.isin(lc.ILLUMINA)]
        src = ill if len(ill) >= CONS_MIN_DEPTH else nd[nd.hard == 0]
        seqs = []
        for pos, o in zip(src.pos, src.outward):
            d = (pos - mode) if side == "R" else (mode - pos)  # >0: read aligned d bases past the mode
            if d > 0:
                continue  # aligned past the mode: its outward from the mode would need the aligned bases
            seqs.append(o[-d:] if d < 0 else o)
        haps = consensus_haplotypes(seqs)
        cons = haps[0][0]
        _, dep, frac, _ = consensus([x for x in seqs if x.startswith(cons[:min(len(cons), 20)])] or seqs)
        alt = [(h, n) for h, n in haps[1:] if len(h) >= 18]
        coh_n = sum(1 for s in seqs if len(s) >= 15)
        coh_k = sum(1 for s in seqs if len(s) >= 15 and any(len(h) >= 15 and lc.hamming(s[:15], h[:15]) <= 2
                                                            for h, _ in [haps[0]] + alt))
        sa = Counter()
        for s in g.sa:
            if s:
                c, p, st = s.split(",")[:3]
                sa[f"{c.replace('pathogen_TSM_', '')}:{int(p) // 50 * 50}{st}"] += 1
        row = dict(cluster_id=cid, contig=contig, evidence_type="clip_cluster", side=side, pos_mode=mode,
                   pos_min=min(ps), pos_max=max(ps), n_libraries_ge2=sum(v >= 2 for v in per_run.values()),
                   **{f"n_{r}": per_run[r] for r in lc.RUNS},
                   **{f"ndup_{r}": g[(g.dup == 1) & (g.run == r)].qname.nunique() for r in lc.RUNS},
                   **{f"depth_{r}": int(covs[r][mode]) for r in lc.RUNS},
                   n_supplementary=int(nd.supp.sum()), consensus_outward=cons, consensus_len=len(cons),
                   consensus_n_reads=haps[0][1], n_haplotypes=1 + len(alt),
                   alt_consensus=";".join(f"{h}({n})" for h, n in alt),
                   consensus_min_depth=min(dep) if dep else 0, consensus_min_frac=round(min(frac), 3) if frac else 0,
                   coherence=f"{coh_k}/{coh_n}", coherence_frac=coh_k / coh_n if coh_n else 0.0,
                   sa_top=";".join(f"{k}x{v}" for k, v in sa.most_common(4)))
        rows.append(row)
        if len(cons) >= 18:
            queries[cid] = cons
        for j, (h, n) in enumerate(alt):
            queries[f"{cid}__alt{j + 1}"] = h
    hits = blast_short(queries)
    with open(WORK / f"{tag}_clip_consensus.fa", "w") as fh:
        for k, v in queries.items():
            fh.write(f">{k}\n{v}\n")
    for row in rows:
        land = landing_from_blast(hits, row["cluster_id"], row["consensus_len"]) if row["cluster_id"] in queries else None
        if land:
            row.update(landing_contig=land["contig"], landing_pos=land["pos"], landing_side=land["side"],
                       landing_insert=land["qstart"] - 1,
                       landing_pident=land["pident"], landing_alen=land["alen"], landing_bitscore=land["bitscore"],
                       landing_second_bitscore=land["second"], landing_n_equal_best=land["n_equal_best"],
                       orientation=orientation_of(row["side"], land["side"]))
        alts = []
        for j in range(1, 6):
            la = landing_from_blast(hits, f"{row['cluster_id']}__alt{j}", 0) if f"{row['cluster_id']}__alt{j}" in queries else None
            if la:
                alts.append(f"{la['contig'].replace('pathogen_TSM_', '')}:{la['pos']}{la['side']}"
                            f"(id {la['pident']:.0f}%, {la['alen']} nt, insert {la['qstart'] - 1})")
        row["alt_landings"] = ";".join(alts)
        row.update(verdict_and_reason(row, land, contig, L))
    cl = pd.DataFrame(rows)
    # discordant / inter-contig pairs
    pr = pd.DataFrame(allpairs)
    prow = []
    if len(pr):
        pr["contig"] = contig
        pr["orient"] = [pair_orientation(x) for x in pr.to_dict("records")]
        for run, g in pr.groupby("run"):
            kind = lc.LIB[run]["kind"]
            hi = insd[run]["ins_hi"] if run in insd else 1e9
            g = g[g.dup == 0]
            if kind == "MP":
                disc = (g.orient == "inter") | g.orient.isin(["FF", "RR"]) | ((g.orient == "RF") & (g.tlen.abs() > hi))
            else:
                disc = (g.orient == "inter") | g.orient.isin(["RF", "FF", "RR"]) | ((g.orient == "FR") & (g.tlen.abs() > hi))
            gd = g[disc].copy()
            gd["bin"] = (gd.pos - 1) // 500 * 500 + 1
            gd["mbin"] = (gd.mate_pos - 1) // 500 * 500 + 1
            for (bn, mc, mb, o), h in gd.groupby(["bin", "mate_contig", "mbin", "orient"]):
                n = h.qname.nunique()
                if n < 3:
                    continue
                prow.append(dict(cluster_id=f"{tag}_pairs_{run}_{bn}_{mc.replace('pathogen_TSM_', '')}_{mb}_{o}",
                                 contig=contig, evidence_type="discordant_pairs", side=o, pos_mode=int(bn),
                                 pos_min=int(h.pos.min()), pos_max=int(h.end.max()),
                                 **{f"n_{r}": (n if r == run else 0) for r in lc.RUNS},
                                 landing_contig=mc, landing_pos=int(h.mate_pos.median()),
                                 orientation=o, pair_run=run,
                                 note=f"read strands {dict(Counter(h.strand))}; mate strands {dict(Counter(h.mate_strand))}; "
                                      f"median |tlen| {int(h.tlen.abs().median()) if mc == contig else 'NA'}",
                                 verdict="pairs", reason=pair_reason(run, kind, o, mc, contig, bn, int(h.mate_pos.median()))))
    out = pd.concat([cl, pd.DataFrame(prow)], ignore_index=True, sort=False)
    lc.write_tsv(out, out_clusters)
    print(f"[discover] {len(cl)} clip clusters, {len(prow)} pair clusters -> {out_clusters}", file=sys.stderr)
    return out


def pair_reason(run, kind, o, mc, contig, bn, mpos):
    if kind == "MP" and o in ("FR",):
        return "mate-pair library: FR pairs are short-insert contamination"
    if o == "inter":
        return "mates on another contig"
    if o == "RF":
        return "everted pair (head-to-tail duplication signature)" if kind != "MP" else "MP pair with RF insert > 99.5 % quantile"
    if o in ("FF", "RR"):
        return "same-strand pair (inversion signature)"
    return "FR pair with insert > 99.5 % quantile (deletion signature)"


def verdict_and_reason(row, land, contig, L):
    runs_hit = [r for r in lc.RUNS if row[f"n_{r}"] >= 2]
    only_mp = runs_hit == ["SRR650708"] or (row["n_SRR650708"] >= CLUSTER_MIN and
                                            all(row[f"n_{r}"] < 2 for r in lc.RUNS if r != "SRR650708"))
    if row["consensus_len"] < 18:
        if only_mp:
            return dict(verdict="noise", reason="mate-pair library only; clipped sequences have no consensus >= 18 nt "
                                                 "(circularisation-junction chimeras / adapter remnants)")
        return dict(verdict="noise", reason=f"clipped sequences have no consensus >= 18 nt (coherence {row['coherence']}; "
                                             "sequencing errors / heterogeneous chimeras)")
    coh_k = int(str(row["coherence"]).split("/")[0])
    if only_mp:
        return dict(verdict="noise", reason="mate-pair library only (>= 2 reads in no other library): "
                                             "circularisation-junction chimeras are expected in this library")
    if row["coherence_frac"] < 0.6 or coh_k < 3:
        return dict(verdict="noise", reason=f"clipped sequences incoherent ({row['coherence']} agree with the consensus)")
    if land is None:
        return dict(verdict="unplaced", reason="consensus has no blastn-short hit (e <= 1e-3): continues into unassembled sequence")
    if land["n_equal_best"] > 1 and not (land["contig"] == contig):
        return dict(verdict="unplaced", reason=f"consensus hits {land['n_equal_best']} places equally well (repeat)")
    if only_mp:
        same = land["contig"] == contig and 500 <= abs(land["pos"] - row["pos_mode"]) <= 8000
        return dict(verdict="noise", reason="mate-pair library only" + ("; lands 0.5-8 kb away on the same contig "
                                                                        "(circularisation-junction chimera)" if same else ""))
    if len(runs_hit) < 2 and row["n_libraries_ge2"] < 2:
        return dict(verdict="weak", reason="supported in one library only")
    return dict(verdict="junction", reason=f"coherent consensus ({row['coherence']}), placed by blastn-short, "
                                            f"supported in {len(runs_hit)} libraries")



# ============================================================================================ stage 2
def junction_orientation_flag(read, side: str, at_b2: bool) -> str:
    """'fwd' if the read reads the junction in the b1 -> b2 direction."""
    fwd = (not read.is_reverse) if side == "R" else read.is_reverse
    if at_b2:
        fwd = not fwd
    return "fwd" if fwd else "rev"


def breakend_table(J: list) -> dict:
    """breakend -> {jid: (candidate continuation, is_b2)}."""
    bt = defaultdict(dict)
    for j in J:
        bt[j["b1"]][j["jid"]] = (j["cand1"], False)
        if j["b2"] is not None and j["cand2"] is not None and j["cls"] not in ("REF", "CONTROL"):
            bt[j["b2"]][j["jid"]] = (j["cand2"], True)
    return bt


_LOOKUP = {}


def unhardclip(r, bamf):
    """A hard-clipped supplementary record rebuilt with soft clips, using the sequence of its primary alignment
    (found through the SA tag, with a SEPARATE file handle so that the caller's iterator is not disturbed);
    None if the primary cannot be found."""
    if not r.has_tag("SA"):
        return None
    c, p = r.get_tag("SA").split(";")[0].split(",")[:2]
    fn = bamf.filename
    if fn not in _LOOKUP:
        _LOOKUP[fn] = pysam.AlignmentFile(fn)
    for x in _LOOKUP[fn].fetch(c, int(p) - 1, int(p)):
        if (x.query_name == r.query_name and not x.is_supplementary and not x.is_secondary
                and x.is_read1 == r.is_read1 and x.query_sequence):
            sq = x.query_sequence if x.is_reverse == r.is_reverse else lc.rc(x.query_sequence)
            y = pysam.AlignedSegment(bamf.header)
            y.query_name = r.query_name
            y.flag = r.flag
            y.reference_id = r.reference_id
            y.reference_start = r.reference_start
            y.mapping_quality = r.mapping_quality
            y.cigartuples = [(4 if op == 5 else op, ln) for op, ln in r.cigartuples]
            y.query_sequence = sq
            if sum(ln for op, ln in y.cigartuples if op in (0, 1, 4, 7, 8)) != len(sq):
                return None
            return y
    return None


def classify_breakend(run: str, b, cands: dict, bamf, rows: list):
    contig, pos, side = b
    m = lc.ANCHOR[run]
    names = {k: v[0] for k, v in cands.items()}
    seen = set()
    for r in bamf.fetch(contig, max(0, pos - 1 - lc.TOL), pos + lc.TOL):
        if r.flag & lc.SKIP or r.cigartuples is None:
            continue
        key = (r.query_name, r.is_read1, r.is_supplementary, r.reference_start)
        if key in seen:
            continue
        seen.add(key)
        if r.is_supplementary and any(op == 5 for op, _ in r.cigartuples):
            r2 = unhardclip(r, bamf)
            if r2 is None:
                continue
            r = r2
        o = lc.read_outward(r, pos, side, m)
        if o is None:
            continue
        outward, k, kept, mode = o
        pre = lc.retained_prefix(contig, pos, side, k)
        best, be, se, L = lc.classify_outward(outward, pre, names, run)
        if best is None and L < m:
            continue
        jid = best if best not in (None, "ambiguous") else None
        rows.append(dict(run=run, qname=r.query_name, mate=1 if r.is_read1 or not r.is_paired else 2,
                         breakend=f"{contig.replace('pathogen_TSM_', '')}:{pos}{side}", jid=jid or "",
                         call=best if best else "other", err=be, err_second=se, cmp_len=L, mode=mode,
                         kept=kept, dup=int(r.is_duplicate), supp=int(r.is_supplementary),
                         orient=(junction_orientation_flag(r, side, cands[jid][1]) if jid else ""),
                         outward=outward[:60]))


def pair_hits(run: str, b, imax: float, bamf) -> dict:
    """qname -> list of (mate number, distance to breakend, dup) for reads lying on the retained side of b and
    pointing at it (FR) / away from it (MP)."""
    kind = lc.LIB[run]["kind"]
    contig, pos, side = b
    out = defaultdict(list)
    lo = max(0, pos - 1 - int(imax)) if side == "R" else max(0, pos - 1 - lc.TOL)
    hi = pos + lc.TOL if side == "R" else pos + int(imax)
    for r in bamf.fetch(contig, lo, hi):
        if r.flag & (lc.SKIP | 0x800) or not r.is_paired or r.mate_is_unmapped:
            continue
        d = lc.points_into(r, pos, side, imax, kind)
        if d is not None:
            out[r.query_name].append((1 if r.is_read1 else 2, d, int(r.is_duplicate)))
    return out


def count_pairs(h1: dict, h2: dict, ins_lo: float, ins_hi: float, gap: int = 0):
    n = nd = 0
    for q in set(h1) & set(h2):
        ok = False
        dup = 0
        for m1, d1, du1 in h1[q]:
            for m2, d2, du2 in h2[q]:
                if m1 != m2 and ins_lo <= d1 + d2 + gap <= ins_hi:
                    ok = True
                    dup = max(du1, du2)
        if ok:
            if dup:
                nd += 1
            else:
                n += 1
    return n, nd


def center_pairs(run: str, bamf, ins_lo: float, ins_hi: float, S: int = lc.SPACER_LEN):
    """Same-strand pairs with both mates in the unit, consistent with two partial unit ends (4611-5363 and
    5062-5363, each followed head-to-tail by complete units) facing each other across an S-bp spacer:
    implied insert = dA + dB + S, with d measured along each arm from its partial start."""
    kind = lc.LIB[run]["kind"]
    want_rev = kind != "MP"   # FR library: both reads point at the centre -> both '-'; MP (RF): both '+'
    mates = defaultdict(list)
    for r in bamf.fetch(lc.C18, 0, lc.UNIT_END):
        if r.flag & (lc.SKIP | 0x800) or not r.is_paired or r.mate_is_unmapped:
            continue
        if r.next_reference_name != lc.C18 or r.is_reverse != want_rev or r.mate_is_reverse != want_rev:
            continue
        if r.reference_end > lc.UNIT_END + lc.TOL:
            continue
        mates[r.query_name].append((r.is_read1, r.reference_start + 1, r.reference_end, int(r.is_duplicate)))

    def arm_d(start, end, s):
        if start >= s - lc.TOL:
            return end - s + 1
        return (lc.UNIT_END - s + 1) + end

    n = nd = 0
    for q, v in mates.items():
        if len(v) != 2 or v[0][0] == v[1][0]:
            continue
        a, b = v
        ok = any(ins_lo <= arm_d(x[1], x[2], sA) + arm_d(y[1], y[2], sB) + S <= ins_hi
                 for x, y in ((a, b), (b, a)) for sA, sB in ((5062, 4611),))
        if ok:
            if a[3] or b[3]:
                nd += 1
            else:
                n += 1
    return n, nd


def control_counts(run: str, pts: pd.DataFrame, ins: dict) -> pd.DataFrame:
    """Spanning templates and spanning pairs at BUSCO points, with the code used for junctions."""
    bamf = lc.bam(run)
    rows = []
    kind = lc.LIB[run]["kind"]
    do_pairs = kind in ("PE", "MP") and "ins_hi" in ins and np.isfinite(ins["ins_hi"])
    for i, (c, p, gc) in enumerate(zip(pts.contig, pts.pos, pts.gc300)):
        b1, b2 = (c, p, "R"), (c, p + 1, "L")
        cand = {"REF": lc.continuation(c, p + 1, "L")}
        recs = []
        classify_breakend(run, b1, {"REF": (cand["REF"], False)}, bamf, recs)
        q = set(x["qname"] for x in recs if x["jid"] == "REF" and not x["dup"])
        qd = set(x["qname"] for x in recs if x["jid"] == "REF" and x["dup"]) - q
        row = dict(run=run, contig=c, pos=p, gc300=gc, n_split=len(q), n_split_dup=len(qd))
        if do_pairs and (kind != "MP" or i % 5 == 0):
            for gap, tag in ((0, ""), (lc.SPACER_LEN, "_gapS")):
                h1 = pair_hits(run, b1, ins["ins_hi"], bamf)
                h2 = pair_hits(run, (c, p + 1 + gap, "L"), ins["ins_hi"], bamf)
                row[f"n_pairs{tag}"], row[f"n_pairs_dup{tag}"] = count_pairs(h1, h2, ins["ins_lo"], ins["ins_hi"], gap)
        rows.append(row)
    return pd.DataFrame(rows)


def expectation(ctrl: pd.DataFrame, col: str, gc: float | None = None):
    v = ctrl[col].dropna()
    if gc is not None and np.isfinite(gc):
        for w in (0.03, 0.05, 0.08):
            sel = ctrl.loc[(ctrl.gc300 - gc).abs() <= w, col].dropna()
            if len(sel) >= 100:
                return float(sel.mean()), len(sel)
        return float("nan"), 0
    mu, med, disp, k = lc.nb_shape_from_controls(v)
    return mu, med, disp, k, len(v)


def run_census():
    clusters = pd.read_csv(OUT_CLUSTERS, sep="\t")
    J = lc.catalogue(clusters)
    bt = breakend_table(J)
    ins = pd.read_csv(WORK / "insert_stats.tsv", sep="\t").set_index("run").to_dict("index")
    pts = lc.busco_points()
    lc.write_tsv(pts, WORK / "busco_control_points.tsv")
    all_reads, out = [], []
    for run in lc.RUNS:
        bamf = lc.bam(run)
        cpath = WORK / f"controls_{run}.tsv.gz"
        ctrl = control_counts(run, pts, ins.get(run, {}))   # always recomputed (~5 s per library)
        with gzip.open(cpath, "wt") as fh:
            ctrl.to_csv(fh, sep="\t", index=False)
        recs = []
        for b, cands in bt.items():
            classify_breakend(run, b, cands, bamf, recs)
        rd = pd.DataFrame(recs)
        all_reads.append(rd)
        E = {col: expectation(ctrl, col) for col in ("n_split", "n_pairs", "n_pairs_gapS") if col in ctrl}
        for j in J:
            sub = rd[rd.jid == j["jid"]] if len(rd) else rd
            nd_q = set(sub[sub.dup == 0].qname)
            dup_q = set(sub[sub.dup == 1].qname) - nd_q
            nd_sub = sub[sub.qname.isin(nd_q)].drop_duplicates("qname")
            seen1 = sub[sub.breakend == f"{j['b1'][0].replace('pathogen_TSM_', '')}:{j['b1'][1]}{j['b1'][2]}"].qname.nunique()
            gc_j = local_gc(j)
            base = dict(junction_id=j["jid"], junction_class=j["cls"],
                        bp1_contig=j["b1"][0], bp1_pos=j["b1"][1], bp1_side=j["b1"][2],
                        bp2_contig=j["b2"][0] if j["b2"] else "unassembled",
                        bp2_pos=j["b2"][1] if j["b2"] else np.nan, bp2_side=j["b2"][2] if j["b2"] else "",
                        orientation=(orientation_of(j["b1"][2], j["b2"][2]) if j["b2"] else "unplaced"),
                        partner=(f"{j['b2'][0].replace('pathogen_TSM_', '')}:{j['b2'][1]}{j['b2'][2]}" if j["b2"] else "unassembled sequence"),
                        insert_nt=j["ins"], library=run, platform=lc.LIB[run]["platform"], library_label=lc.LIB[run]["label"],
                        local_gc=gc_j)
            mu, med, disp, k, npts = E["n_split"]
            n = len(nd_q)
            lo, hi = lc.nb_copy_interval(n, mu, k)
            egc, ngc = expectation(ctrl, "n_split", gc_j)
            out.append(dict(base, evidence_type="split_reads",
                            anchor_rule=f">= {lc.ANCHOR[run]} nt aligned on the retained side and >= {lc.ANCHOR[run]} nt matching the continuation (edit distance <= {int(lc.MAX_ERR[run] * 100)} % of the first <= {lc.CMP_LEN[run]} nt); templates counted once",
                            n=n, n_fwd=int((nd_sub.orient == "fwd").sum()), n_rev=int((nd_sub.orient == "rev").sum()),
                            n_dup=len(dup_q), n_seen_bp1=seen1, n_seen_bp2=sub.qname.nunique() - seen1 if j["b2"] else 0,
                            sc_expect_mean=mu, sc_expect_median=med, sc_dispersion=disp, sc_nb_shape=k, sc_n_points=npts,
                            copies=n / mu if mu > 0 else np.nan, copies_lo95=lo, copies_hi95=hi,
                            sc_expect_gcmatched=egc, sc_n_points_gcmatched=ngc,
                            copies_gcmatched=n / egc if egc and egc > 0 else np.nan, note=j["note"]))
            if run in ins and j["b2"] is not None and j["cls"] not in ("CONTIG_END",):
                ii = ins[run]
                bamf2 = lc.bam(run)
                h1 = pair_hits(run, j["b1"], ii["ins_hi"], bamf)
                h2 = pair_hits(run, j["b2"], ii["ins_hi"], bamf2)
                n_p, n_pd = count_pairs(h1, h2, ii["ins_lo"], ii["ins_hi"], j["ins"])
                mu_p, med_p, disp_p, k_p, np_p = E["n_pairs"]
                lo_p, hi_p = lc.nb_copy_interval(n_p, mu_p, k_p)
                geom = pair_geometry(j, bt, ii["ins_hi"])
                out.append(dict(base, evidence_type="read_pairs",
                                anchor_rule=f"mates on the two retained segments, {'RF (mate-pair)' if lc.LIB[run]['kind'] == 'MP' else 'FR'} orientation towards the breakends, implied insert {ii['ins_lo']:.0f}-{ii['ins_hi']:.0f} bp (0.5-99.5 % of the library)",
                                n=n_p, n_dup=n_pd, sc_expect_mean=mu_p, sc_expect_median=med_p, sc_dispersion=disp_p,
                                sc_nb_shape=k_p, sc_n_points=np_p, copies=n_p / mu_p if mu_p > 0 else np.nan,
                                copies_lo95=lo_p, copies_hi95=hi_p, pair_geometry=geom,
                                note=j["note"] + ("" if geom == "clean" else "; pair count is NOT a copy number (see pair_geometry)")))
        if run in ins:
            ii = ins[run]
            n_c, n_cd = center_pairs(run, bamf, ii["ins_lo"], ii["ins_hi"])
            mu_c, med_c, disp_c, k_c, np_c = E["n_pairs_gapS"]
            lo_c, hi_c = lc.nb_copy_interval(n_c, mu_c, k_c)
            out.append(dict(junction_id="CENTER_4611_5062", junction_class="CENTER_PAIRS", bp1_contig=lc.C18, bp1_pos=4611,
                            bp1_side="L", bp2_contig=lc.C18, bp2_pos=5062, bp2_side="L", orientation="inverted",
                            partner="01408:5062L across a 326-bp spacer", insert_nt=lc.SPACER_LEN, library=run,
                            platform=lc.LIB[run]["platform"], library_label=lc.LIB[run]["label"], evidence_type="read_pairs",
                            anchor_rule=f"both mates in the unit (1-5363), same strand ({'++ (mate-pair, RF)' if lc.LIB[run]['kind'] == 'MP' else '-- (FR)'}), implied insert dA + dB + 326 within {ii['ins_lo']:.0f}-{ii['ins_hi']:.0f} bp, arms = 5062-5363 and 4611-5363 each continued head-to-tail into unit 1-",
                            n=n_c, n_dup=n_cd, sc_expect_mean=mu_c, sc_expect_median=med_c, sc_dispersion=disp_c,
                            sc_nb_shape=k_c, sc_n_points=np_c, copies=n_c / mu_c if mu_c > 0 else np.nan,
                            copies_lo95=lo_c, copies_hi95=hi_c,
                            note="pairs across the centre of two inverted partial unit ends (spacer 4611<-326 bp->5062); single-copy expectation = pairs spanning a 326-bp interval at BUSCO points"))
        # unclassified reads with a long enough outward sequence at each breakend ('other')
        for b in bt:
            bs = f"{b[0].replace('pathogen_TSM_', '')}:{b[1]}{b[2]}"
            sub = rd[(rd.breakend == bs) & (rd.call.isin(["other", "ambiguous"]))] if len(rd) else rd
            qn = set(sub[sub.dup == 0].qname)
            mu, med, disp, k, npts = E["n_split"]
            lo, hi = lc.nb_copy_interval(len(qn), mu, k)
            out.append(dict(junction_id=f"OTHER_at_{bs}", junction_class="UNCLASSIFIED", bp1_contig=b[0], bp1_pos=b[1],
                            bp1_side=b[2], bp2_contig="", bp2_pos=np.nan, bp2_side="", orientation="",
                            partner="no candidate continuation matched", library=run, platform=lc.LIB[run]["platform"],
                            library_label=lc.LIB[run]["label"], evidence_type="split_reads",
                            anchor_rule=f"as split_reads; outward >= {lc.ANCHOR[run]} nt matching none of the candidates",
                            n=len(qn), n_dup=len(set(sub[sub.dup == 1].qname) - qn), sc_expect_mean=mu,
                            sc_expect_median=med, sc_dispersion=disp, sc_nb_shape=k, sc_n_points=npts,
                            copies=len(qn) / mu if mu > 0 else np.nan, copies_lo95=lo, copies_hi95=hi,
                            note=("reads entering the unit START from non-unit sequence" if bs == "01408:1L" else
                                  "reads at this breakend whose continuation matches no catalogued junction")))
        print(f"[census] {run}: {len(rd)} classified read records", file=sys.stderr)
    ch = read_chains()
    for _, r in ch[ch.link_class.isin(["SPACER_BOTH", "ARMS_BOTH"])].iterrows():
        out.append(dict(junction_id=f"LINK_{r.link_class}", junction_class="LINKAGE", bp1_contig=lc.C18,
                        bp1_pos=4611, bp1_side="L", bp2_contig=lc.C18, bp2_pos=5062, bp2_side="L",
                        orientation="inverted", partner="one molecule", library=r.run,
                        platform=lc.LIB[r.run]["platform"], library_label=lc.LIB[r.run]["label"],
                        evidence_type="split_read_chain", n=r.n_reads,
                        anchor_rule="primary + SA alignments of one read; see r2_tsol18_split_read_chains.tsv",
                        note=("one read aligned to both spacer flank pieces (9205-9235 and 10750-10859)"
                              if r.link_class == "SPACER_BOTH" else
                              "one read aligned to unit segments starting at 4611 and at 5062 (across the whole spacer)")))
    res = pd.DataFrame(out)
    res["library_note"] = res.library.map(LIB_NOTE)
    lc.write_tsv(res, OUT_CENSUS)
    reads = pd.concat(all_reads, ignore_index=True)
    with gzip.open(WORK / "junction_reads.tsv.gz", "wt") as fh:
        reads.to_csv(fh, sep="\t", index=False)
    write_superseded()
    print(f"[census] -> {OUT_CENSUS}", file=sys.stderr)


def _qspan(cig: str, strand: str):
    import re
    ops = re.findall(r"(\d+)([MIDNSHP=X])", cig)
    lead = int(ops[0][0]) if ops[0][1] in "SH" else 0
    tail = int(ops[-1][0]) if ops[-1][1] in "SH" else 0
    alnq = sum(int(n) for n, o in ops if o in "MI=X")
    reflen = sum(int(n) for n, o in ops if o in "MDN=X")
    a = lead if strand == "+" else tail
    return a, a + alnq, reflen


def read_chains():
    """Ordered alignment segments (primary + SA) of every primary non-duplicate read on contig_01408 with an SA tag,
    in read coordinates.  Link classes: SPACER_BOTH = one read aligned to both flank pieces 9205-9235 and
    10750-10859; ARMS_BOTH = one read aligned to a unit segment starting at 4611 (+-5) and to one starting at 5062
    (+-5), i.e. across the whole spacer; INV_4610 / INV_5061 = the read carries that junction."""
    rows, summ = [], []
    for run in lc.RUNS:
        cnt = Counter()
        for r in lc.bam(run).fetch(lc.C18):
            if r.flag & (lc.SKIP | 0x400 | 0x800) or not r.has_tag("SA"):
                continue
            st = "-" if r.is_reverse else "+"
            a, e, rl = _qspan(r.cigarstring, st)
            segs = [(a, e, r.reference_name, r.reference_start + 1, r.reference_end, st)]
            for x in r.get_tag("SA").rstrip(";").split(";"):
                c, p, s2, cig = x.split(",")[:4]
                a2, e2, rl2 = _qspan(cig, s2)
                segs.append((a2, e2, c, int(p), int(p) + rl2 - 1, s2))
            segs.sort()
            on = [g for g in segs if g[2] == lc.C18]
            piece = lambda lo, hi: any(g[3] <= hi and g[4] >= lo for g in on)
            starts = lambda p0: any(abs(g[3] - p0) <= 5 for g in on)
            cls = []
            if piece(9205, 9235) and piece(10750, 10859):
                cls.append("SPACER_BOTH")
            if starts(4611) and starts(5062):
                cls.append("ARMS_BOTH")
            if starts(4611) and piece(10750, 10859):
                cls.append("INV_4610")
            if starts(5062) and piece(9205, 9235):
                cls.append("INV_5061")
            if not cls:
                continue
            for c_ in cls:
                cnt[c_] += 1
            rows.append(dict(run=run, qname=r.query_name, read_len=r.infer_read_length(), classes=";".join(cls),
                             chain=" > ".join(f"[{g[0]}-{g[1]}]{g[2].replace('pathogen_TSM_', '')}:{g[3]}-{g[4]}{g[5]}"
                                              for g in segs)))
        for c_ in ("INV_4610", "INV_5061", "SPACER_BOTH", "ARMS_BOTH"):
            summ.append(dict(run=run, link_class=c_, n_reads=cnt[c_]))
    lc.write_tsv(pd.DataFrame(rows), lc.RES / "r2_tsol18_split_read_chains.tsv")
    return pd.DataFrame(summ)


LIB_NOTE = {
    "SRR524725": "GA IIx: locus-specific GC-linked excess (see r2_gc_diagnostic_summary.tsv); report beside the GC diagnostic only",
    "SRR646564": "reference library for copy number (flat depth along the locus)",
    "SRR650708": "mate-pair: RF pairs ~2.5 kb plus FR short-insert contamination; many circularisation chimeras",
    "SRR522869": "454 Titanium, 9x: homopolymer indels; anchor 25 nt",
    "SRR522868": "454 GS20 pool, 5x, ~104-nt reads: few anchored reads",
    "SRR644531": "454, 4x, very uneven coverage (BUSCO null 0.04-3.99): counts not interpretable as copy number",
    "SRR14668031": "MiSeq 0.43x: single reads only, not interpretable as copy number",
}


SHORT_PARTNER = {"INV_4610": "partner segment 10750-10859 is only 110 bp (spacer piece)",
                 "INV_5061": "partner segment 9205-9235 is only 31 bp (spacer piece)"}


def pair_geometry(j, bt, imax) -> str:
    """'clean' when no other catalogued breakend lies within the insert range of the junction's breakends."""
    if j["jid"] in SHORT_PARTNER:
        return "confounded: " + SHORT_PARTNER[j["jid"]]
    own = {j["b1"], j["b2"]}
    near = set()
    for b in bt:
        if b in own or b[0] != j["b1"][0]:
            continue
        if j["cls"] in ("REF", "CONTROL") and abs(b[1] - j["b1"][1]) <= 1:
            continue
        for x in own:
            if x is not None and x[0] == b[0] and 1 < abs(b[1] - x[1]) <= imax:
                near.add(f"{b[1]}{b[2]}")
    return "clean" if not near else "confounded: breakend(s) " + ",".join(sorted(near, key=lambda z: int(z[:-1]))) + " within the insert range"


def local_gc(j) -> float:
    c, p, s = j["b1"]
    a = lc.fasta().fetch(c, max(0, p - 151), p + 150).upper()
    return lc.gc_frac(a)


def write_superseded():
    rows = [
        ("results/read_based/tandem_junction_evidence.tsv", "all rows (TSOL18 and TSOL16)",
         "results/read_based/r2_tsol18_junction_census.tsv; r2_tsol18_clip_clusters.tsv; r2_tsol16_clip_clusters.tsv; r2_tsol16_mate_links.tsv",
         "Its framing ('tandem-junction search', TSOL18 = one collapsed 'tandem' segment, TSOL16 tested as a tandem of the contig) is superseded: "
         "TSOL18 units are joined head to tail but the locus also has two unit-to-flank ends, two inverted partial-unit junctions and a short spacer "
         "(order unresolved; no 'tandem array of N units'); 'tandem' is not applied to TSOL16. Raw counts in that file are not wrong but use family BAMs, other anchors and no normalisation."),
        ("results/read_based/structural_family_loci.tsv", "rows/columns about the TSOL18 tandem segment, if any",
         "results/read_based/r2_tsol18_junction_census.tsv", "superseded for TSOL18 / TSOL16 arrangement statements"),
        ("results/read_based/af_depth_compatibility.tsv", "integer-N compatibility rows for TSOL18 (readcn_tsol18_unit_compatible_N_*)",
         "results/read_based/r2_tsol18_arrangement_fit.tsv", "the integer 'N copies of the whole unit' model is misspecified (partial unit-end copies); see the arrangement fit"),
        # text kept identical to the row that 95_r2_evidence_tables.py maintains (final integration, 2026-12-13)
        ("results/read_based/copy_number_cross_library.tsv", "target_id 'UNIT|TSOL18_tandem_unit|...' (name only)",
         "results/read_based/copy_number_cross_library.tsv (target_id 'UNIT|TSOL18_unit|pathogen_TSM_contig_01408:1-5363'); r2_tsol18_junction_census.tsv; r2_tsol18_kmer_window_profile.tsv",
         "identifier renamed at its source (16_cross_library.py; review S-050, 2026-12-13): only the target_id changed, every value is identical; also in af_depth_compatibility.tsv. Read the unit as 'head-to-tail repeated unit (1-5363)'; the GA IIx values there appear only beside r2_gc_diagnostic_summary.tsv"),
        ("results/read_based/SUMMARY.md", "sentences describing TSOL18 as a tandem array of five units / integer N = 5",
         "results/read_based/r2_locus_headlines.md", "wording superseded (orchestrator ruling 4)"),
    ]
    # final integration (R, 2026-12-13; C2 open issue 4): the register is shared with 50 / 52 / 56 / 92 / 95; a re-run of
    # this script must not drop their rows, so it replaces-or-appends ITS rows through the byte-stable helper of
    # 49_r2_locus_common.py (keyed by old_file + old_rows_or_columns) instead of rewriting the file with "w"
    reg = lc.RES / "r2_superseded_files.tsv"
    if not reg.exists():
        reg.write_text("\t".join(lc._REG_COLS) + "\n")
    lc.register_superseded([dict(zip(lc._REG_COLS, r)) for r in rows], reg)


# ============================================================================================ main
def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--stage", default="all", choices=["all", "discover", "census"])
    a = ap.parse_args()
    if a.stage in ("all", "discover"):
        discover()
    if a.stage in ("all", "census"):
        run_census()


if __name__ == "__main__":
    main()
