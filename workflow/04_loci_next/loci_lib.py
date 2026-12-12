"""Core logic of workflow/04_loci_next (revision copy of workflow/04_loci): HSPs -> chains -> loci.

Changes vs workflow/04_loci/loci_lib.py (all reachable by Params; anchor_mode='evalue' +
output_columns='legacy' + no support clusters reproduces the original output byte-for-byte):
  * anchor_mode 'bits' (default): anchor = bits >= min_bits (63) & identity & length; member = bits >=
    member_min_bits (43). 'evalue' = the original per-ORF E-value rule (E <= 1e-10 / member E <= 1e-3, plus
    the optional legacy bit filter evalue_mode_min_bits). Derivation: derive_bitscore_thresholds.py.
  * chains carry best_evalue_std = per-ORF E rescaled to the reference (c50) database size.
  * loci carry bit scores as primary, source-labelled E-values, support-cluster counts, cluster-level family
    vote and taxon-diversity counts (annotate_loci, v2 columns appended after the legacy columns).

Pure functions on pandas DataFrames / numpy arrays so they can be unit-tested; the streaming
driver is hsp_to_loci.py. Dependencies: numpy, pandas (both in the `adhesome` env and the
legacy .venv).

Coordinate conventions (all outputs): 1-based, inclusive, start <= end on the contig; strand '+'/'-'.
For chaining, HSPs are mapped onto a transcription-oriented axis: '+' a=gstart,b=gend;
'-' a=-gend, b=-gstart, so that "downstream" is always increasing a.
"""
from __future__ import annotations

import math
import re
from collections import Counter, defaultdict
from dataclasses import dataclass, field

import numpy as np
import pandas as pd

# ------------------------------------------------------------------------------------------------
# parameters
# ------------------------------------------------------------------------------------------------


@dataclass
class Params:
    # HSP-level thresholds. anchor_mode 'bits' (default): database-size independent bit scores (63 bits = E 1e-10
    # per 150-codon ORF vs c50; 43 bits = E 1e-3 idem). 'evalue': original rule on per-ORF, per-database
    # MMseqs2 E-values (E <= 1e-10; these are NOT the 2024 per-contig BLASTX E-values).
    anchor_mode: str = "bits"
    min_bits: float = 63.0                 # bits mode: anchor bit score
    member_min_bits: float = 43.0          # bits mode: member bit score
    evalue: float = 1e-10                  # evalue mode: anchor per-ORF E-value
    evalue_mode_min_bits: float | None = None   # evalue mode: optional extra bit filter (= legacy --min-bits)
    min_pident: float = 30.0
    min_alnlen: int = 50
    # members: HSPs allowed into a chain besides anchors (a chain needs >=1 anchor HSP)
    member_evalue: float = 1e-3            # evalue mode: member per-ORF E-value
    member_min_pident: float = 0.0
    strict_members: bool = False          # True: chains are built from anchor HSPs only
    # chaining
    max_intron: int = 10_000              # nt; >99.9th pct of T. solium WBPS introns (max 19.3 kb)
    max_genomic_overlap: int = 30         # nt allowed between consecutive HSPs (frameshift/edge slop)
    max_target_overlap_aa: int = 15       # aa allowed between consecutive HSPs on the target ...
    max_target_overlap_frac: float = 0.3  # ... or this fraction of the shorter HSP (whichever larger)
    # loci
    min_exon_overlap_frac: float = 0.2    # chains overlap if shared exon bases >= frac * shorter chain
    split_min_tile_tcov: float = 0.5      # tiles must be near-complete gene alignments to split a component
    split_score_margin: float = 1.0       # split if best tiling score > margin * best single chain score
    top_k: int = 10                       # family vote among top-k non-self chains of a locus
    # flags
    fs_max_gap_nt: int = 60               # frameshift/stop: consecutive HSPs within this genomic gap ...
    fs_codon_tol_nt: int = 15             # ... and |ggap - 3*tgap| <= tol (skipped codons are present)
    edge_nt: int = 2000                   # partial_at_contig_edge: locus within this distance of an end
    edge_missing_frac: float = 0.1        # ... and the best target misses >this fraction on that side
    lc_window: int = 12
    lc_entropy: float = 2.2               # SEG K1 for window 12
    lc_top3_window: int = 20
    lc_top3_frac: float = 0.75
    lc_flag_frac: float = 0.4             # flag low_complexity if >= this fraction of aligned residues LC
    repeat_min_loci: int = 10             # repeat_like: best target is the best target of >= this many loci ...
    repeat_max_tcov: float = 0.2          # ... and the locus covers < this fraction of it (repeat/TE fragment)
    mito_regex: str = r"mitochondri|\bmtDNA\b|\bchrM\b|\bMT\b"


HIT_DTYPES = {
    "query": "string", "target": "string", "evalue": "float64", "bits": "float64", "raw": "float64",
    "pident": "float64", "fident": "float64", "nident": "int64", "alnlen": "int64", "mismatch": "int64",
    "gapopen": "int64", "qstart": "int64", "qend": "int64", "qframe": "int64", "qorfstart": "int64",
    "qorfend": "int64", "qlen": "int64", "tstart": "int64", "tend": "int64", "tlen": "int64",
    "qcov": "float64", "tcov": "float64", "cigar": "string", "qheader": "string", "theader": "string",
}
NEEDED = ["query", "target", "evalue", "bits", "pident", "alnlen", "qstart", "qend", "qframe",
          "qorfstart", "qorfend", "qlen", "tstart", "tend", "tlen", "theader", "qheader"]


# ------------------------------------------------------------------------------------------------
# 1. normalisation + thresholds
# ------------------------------------------------------------------------------------------------


def normalise_hsps(df: pd.DataFrame, p: Params, source: str = "main") -> pd.DataFrame:
    """Return HSPs with strand/frame/ordered coordinates and anchor/member flags.

    MMseqs2 translated output: qstart/qend are nt on the original contig; minus strand has
    qstart > qend. qorfstart/qorfend likewise. tstart/tend are 1-based aa on the target.
    No query-coverage filter (qcov of a genomic query = HSP length / contig length: meaningless).
    """
    out = pd.DataFrame({
        "contig": df["query"].astype(str).values,
        "target": df["target"].astype(str).values,
        "source": source,
    })
    qs, qe = df["qstart"].to_numpy(np.int64), df["qend"].to_numpy(np.int64)
    plus = qs <= qe
    out["strand"] = np.where(plus, "+", "-")
    out["gstart"] = np.minimum(qs, qe)
    out["gend"] = np.maximum(qs, qe)
    out["frame"] = df["qframe"].to_numpy(np.int64)
    os_, oe = df["qorfstart"].to_numpy(np.int64), df["qorfend"].to_numpy(np.int64)
    out["orf_start"] = np.minimum(os_, oe)
    out["orf_end"] = np.maximum(os_, oe)
    out["contig_len"] = df["qlen"].to_numpy(np.int64)
    out["tstart"] = df["tstart"].to_numpy(np.int64)
    out["tend"] = df["tend"].to_numpy(np.int64)
    out["tlen"] = df["tlen"].to_numpy(np.int64)
    out["evalue"] = df["evalue"].to_numpy(np.float64)
    out["bits"] = df["bits"].to_numpy(np.float64)
    pid = df["pident"].to_numpy(np.float64)
    if len(pid) and np.nanmax(pid) <= 1.0:   # fident given instead of percent
        pid = pid * 100.0
    out["pident"] = pid
    out["alnlen"] = df["alnlen"].to_numpy(np.int64)
    out["theader"] = df["theader"].astype(str).values if "theader" in df else ""
    if p.anchor_mode == "evalue":
        anchor = (out["evalue"] <= p.evalue) & (out["pident"] >= p.min_pident) & (out["alnlen"] >= p.min_alnlen)
        if p.evalue_mode_min_bits is not None:
            anchor &= out["bits"] >= p.evalue_mode_min_bits
        member = (out["evalue"] <= p.member_evalue) & (out["pident"] >= p.member_min_pident)
    elif p.anchor_mode == "bits":
        anchor = (out["bits"] >= p.min_bits) & (out["pident"] >= p.min_pident) & (out["alnlen"] >= p.min_alnlen)
        member = (out["bits"] >= p.member_min_bits) & (out["pident"] >= p.member_min_pident)
    else:
        raise ValueError(f"anchor_mode must be 'bits' or 'evalue', not {p.anchor_mode!r}")
    if p.strict_members:
        member = anchor.copy()
    out["anchor"] = anchor.to_numpy()
    out["member"] = (member | anchor).to_numpy()
    return out


# ------------------------------------------------------------------------------------------------
# 2. chaining
# ------------------------------------------------------------------------------------------------


def _chain_group(a, b, ts, te, bits, frame, p: Params):
    """DP over HSPs of one (contig, strand, target), sorted by a. Returns list of index lists.

    j may follow i iff: a_j > a_i, b_j > b_i, a_j - b_i - 1 <= max_intron, a_j >= b_i + 1 - max_genomic_overlap,
    ts_j > ts_i, te_j > te_i, target overlap (te_i - ts_j + 1) <= max(max_target_overlap_aa,
    frac * min(target lengths of i, j)), and no other HSP of the same target lies between i and j
    with a target start outside [te_i - tol, ts_j + tol] (restart guard against chaining across
    tandem gene copies). Score = sum of bits. Chains are extracted best-first
    by backtracking; a backtrack stops at an HSP already used by a better chain.
    """
    n = len(a)
    if n == 1:
        return [[0]]
    score = bits.astype(np.float64).copy()
    prev = np.full(n, -1, dtype=np.int64)
    tl = (te - ts + 1).astype(np.int64)
    for j in range(1, n):
        i = np.arange(j)
        gap = a[j] - b[i] - 1
        tov = te[i] - ts[j] + 1
        tov_lim = np.maximum(p.max_target_overlap_aa, p.max_target_overlap_frac * np.minimum(tl[i], tl[j]))
        ok = ((a[j] > a[i]) & (b[j] > b[i]) & (gap <= p.max_intron) & (gap >= -p.max_genomic_overlap)
              & (ts[j] > ts[i]) & (te[j] > te[i]) & (tov <= tov_lim))
        if ok.any():
            # restart guard: i -> j must not jump over another HSP of the same target lying between
            # them whose target start is inconsistent with the i..j link (a new gene copy starts in
            # between: target coordinates restart, or j's target region is already covered closer).
            for k in sorted(np.flatnonzero(ok), key=lambda k: -score[k]):
                btw = np.arange(k + 1, j)
                if len(btw):
                    btw = btw[(a[btw] > b[k] - p.max_genomic_overlap) & (b[btw] < a[j] + p.max_genomic_overlap)]
                if len(btw) and np.any((ts[btw] < te[k] - p.max_target_overlap_aa) |
                                       (ts[btw] > ts[j] + p.max_target_overlap_aa)):
                    continue
                score[j] = bits[j] + score[k]
                prev[j] = k
                break
    used = np.zeros(n, dtype=bool)
    chains = []
    for end in np.argsort(-score, kind="stable"):
        if used[end]:
            continue
        idx = []
        k = int(end)
        while k >= 0 and not used[k]:
            idx.append(k)
            used[k] = True
            k = int(prev[k])
        chains.append(idx[::-1])
    return chains


def _union_len(intervals):
    """Total length of the union of closed integer intervals [(s, e), ...]."""
    if not intervals:
        return 0
    iv = sorted(intervals)
    tot, cs, ce = 0, iv[0][0], iv[0][1]
    for s, e in iv[1:]:
        if s > ce + 1:
            tot += ce - cs + 1
            cs, ce = s, e
        else:
            ce = max(ce, e)
    return tot + ce - cs + 1


def _merge_intervals(intervals):
    if not intervals:
        return []
    iv = sorted(intervals)
    out = [list(iv[0])]
    for s, e in iv[1:]:
        if s <= out[-1][1] + 1:
            out[-1][1] = max(out[-1][1], e)
        else:
            out.append([s, e])
    return [tuple(x) for x in out]


def build_chains(h: pd.DataFrame, p: Params, with_anchor_bits: bool = False) -> pd.DataFrame:
    """HSPs (normalised, one or more contigs) -> one row per chain. Only member HSPs are used and
    only chains containing >= 1 anchor HSP are returned. with_anchor_bits (threshold_sweep.py): add
    column max_anchor_bits = best bit score among the chain's anchor HSPs (the chain survives an anchor
    bit threshold t iff max_anchor_bits >= t, because chaining itself only uses member HSPs)."""
    h = h[h["member"]]
    cols_out = CHAIN_COLS + (["max_anchor_bits"] if with_anchor_bits else [])
    if h.empty:
        return pd.DataFrame(columns=cols_out)
    a_all = np.where(h["strand"].to_numpy() == "+", h["gstart"].to_numpy(), -h["gend"].to_numpy())
    h = h.assign(_a=a_all).sort_values(["contig", "strand", "source", "target", "_a", "tstart"], kind="stable")
    key = (h["contig"] + "\t" + h["strand"] + "\t" + h["source"] + "\t" + h["target"]).to_numpy()
    cols = {c: h[c].to_numpy() for c in ["gstart", "gend", "tstart", "tend", "tlen", "bits", "evalue",
                                         "pident", "alnlen", "frame", "anchor", "contig_len", "orf_start", "orf_end"]}
    strand_arr = h["strand"].to_numpy()
    contig_arr = h["contig"].to_numpy()
    target_arr = h["target"].to_numpy()
    source_arr = h["source"].to_numpy()
    theader_arr = h["theader"].to_numpy()
    a_arr = h["_a"].to_numpy()
    bnd = np.flatnonzero(np.r_[True, key[1:] != key[:-1], True])
    rows = []
    for gi in range(len(bnd) - 1):
        s0, s1 = bnd[gi], bnd[gi + 1]
        if s1 - s0 == 1:
            groups = [[0]]
        else:
            sl = slice(s0, s1)
            plus = strand_arr[s0] == "+"
            b = a_arr[sl] + (cols["gend"][sl] - cols["gstart"][sl])
            groups = _chain_group(a_arr[sl], b, cols["tstart"][sl], cols["tend"][sl], cols["bits"][sl],
                                  cols["frame"][sl], p)
        for g in groups:
            idx = [s0 + k for k in g]
            if not cols["anchor"][idx].any():
                continue
            rec = _chain_record(idx, cols, strand_arr[s0], contig_arr[s0], target_arr[s0], source_arr[s0],
                                theader_arr[s0], p)
            if with_anchor_bits:
                rec.append(float(cols["bits"][idx][cols["anchor"][idx]].max()))
            rows.append(rec)
    return pd.DataFrame(rows, columns=cols_out)


CHAIN_COLS = ["contig", "strand", "source", "target", "gstart", "gend", "n_hsps", "n_anchor", "segments",
              "tsegments", "frames", "tlen", "t_union_aa", "chain_tcov", "aligned_aa", "sum_bits", "best_bits",
              "best_evalue", "pident_w", "pident_max", "max_intron", "n_fs_stop", "contig_len", "theader",
              "tstart_min", "tend_max"]


def _chain_record(idx, cols, strand, contig, target, source, theader, p: Params):
    gs, ge = cols["gstart"][idx], cols["gend"][idx]
    ts, te = cols["tstart"][idx], cols["tend"][idx]
    fr = cols["frame"][idx]
    order = np.argsort(gs) if strand == "+" else np.argsort(-ge)   # transcription order
    gs, ge, ts, te, fr = gs[order], ge[order], ts[order], te[order], fr[order]
    alnlen = cols["alnlen"][idx]
    pid = cols["pident"][idx]
    tlen = int(cols["tlen"][idx][0])
    tint = list(zip(ts.tolist(), te.tolist()))
    tunion = _union_len(tint)
    # frameshift / premature stop evidence between consecutive HSPs of the chain
    n_fs = 0
    max_intr = 0
    for k in range(1, len(gs)):
        if strand == "+":
            ggap = int(gs[k] - ge[k - 1] - 1)
        else:
            ggap = int(gs[k - 1] - ge[k] - 1)
        tgap = int(ts[k] - te[k - 1] - 1)
        max_intr = max(max_intr, ggap)
        if ggap <= p.fs_max_gap_nt and abs(ggap - 3 * tgap) <= p.fs_codon_tol_nt:
            n_fs += 1
    segs = sorted(zip(gs.tolist(), ge.tolist()))
    return [contig, strand, source, target, int(gs.min()), int(ge.max()), len(idx),
            int(cols["anchor"][idx].sum()),
            ",".join(f"{s}-{e}" for s, e in segs),
            ",".join(f"{s}-{e}" for s, e in tint),
            ",".join(str(int(x)) for x in fr), tlen, tunion, round(tunion / tlen, 4) if tlen else 0.0,
            int(alnlen.sum()), float(cols["bits"][idx].sum()), float(cols["bits"][idx].max()),
            float(cols["evalue"][idx].min()), round(float((pid * alnlen).sum() / max(1, alnlen.sum())), 3),
            float(pid.max()), max_intr, n_fs, int(cols["contig_len"][idx][0]), theader,
            int(ts.min()), int(te.max())]


# ------------------------------------------------------------------------------------------------
# 3. loci
# ------------------------------------------------------------------------------------------------


def parse_segments(s: str):
    return [tuple(int(x) for x in seg.split("-")) for seg in s.split(",") if seg]


def seg_overlap(A, B) -> int:
    """Shared bases between two sorted lists of disjoint closed intervals."""
    i = j = tot = 0
    while i < len(A) and j < len(B):
        s = max(A[i][0], B[j][0])
        e = min(A[i][1], B[j][1])
        if e >= s:
            tot += e - s + 1
        if A[i][1] < B[j][1]:
            i += 1
        else:
            j += 1
    return tot


def _seglen(A):
    return sum(e - s + 1 for s, e in A)


def build_loci(chains: pd.DataFrame, p: Params) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Collapse chains (all targets, all sources) into loci per contig and strand.

    1. Clustering: sweep along each (contig, strand); a chain joins an open cluster when the bases
       it shares with the cluster's exon segments (union of member chains' HSP segments) are
       >= min_exon_overlap_frac x min(chain aligned bases, cluster exon bases). Several matched
       clusters are merged. Different strands never merge; a gene nested in another gene's
       intron does not share exon bases and stays separate.
    2. Over-merge guard (tandem paralogues), see _split_component.
    Returns (loci, chains_with_locus_id).
    """
    chains = chains.reset_index(drop=True).copy()
    chains["locus_id"] = ""
    chains["bridging"] = False
    if chains.empty:
        return pd.DataFrame(), chains
    segs_all = [parse_segments(s) for s in chains["segments"]]
    slen_all = np.array([_seglen(s) for s in segs_all])
    G = dict(gs=chains["gstart"].to_numpy(), ge=chains["gend"].to_numpy(), score=chains["sum_bits"].to_numpy(),
             tcov=chains["chain_tcov"].to_numpy(), segs=segs_all, slen=slen_all,
             target=(chains["source"] + ":" + chains["target"]).to_numpy())
    th = p.min_exon_overlap_frac

    def ov(i, j):
        if G["ge"][i] < G["gs"][j] or G["ge"][j] < G["gs"][i]:
            return False
        o = seg_overlap(segs_all[i], segs_all[j])
        return o > 0 and o >= th * min(slen_all[i], slen_all[j])

    loci_members = []   # (contig, strand, member_idx list, defining idx list)
    for (contig, strand), grp in chains.groupby(["contig", "strand"], sort=False):
        idx = grp.index.to_numpy()[np.argsort(grp["gstart"].to_numpy(), kind="stable")]
        open_cl, done = [], []
        for i in idx:
            i = int(i)
            still = []
            for c in open_cl:
                (done if c["end"] < G["gs"][i] else still).append(c)
            open_cl = still
            hits = []
            for c in open_cl:
                o = seg_overlap(segs_all[i], c["segs"])
                if o > 0 and o >= th * min(slen_all[i], c["slen"]):
                    hits.append(c)
            if not hits:
                c = dict(end=int(G["ge"][i]), segs=list(segs_all[i]), slen=int(slen_all[i]), members=[i])
                open_cl.append(c)
                continue
            base = hits[0]
            for c in hits[1:]:
                base["members"] += c["members"]
                base["segs"] += c["segs"]
                base["end"] = max(base["end"], c["end"])
                open_cl.remove(c)
            base["members"].append(i)
            base["segs"] = _merge_intervals(base["segs"] + segs_all[i])
            base["slen"] = _seglen(base["segs"])
            base["end"] = max(base["end"], int(G["ge"][i]))
        done += open_cl
        for c in done:
            for members, defining in _split_component(c["members"], G, ov, p):
                loci_members.append((contig, strand, members, defining))
    recs = []
    for contig, strand, members, defining in loci_members:
        dseg = _merge_intervals([s for i in defining for s in segs_all[i]])
        recs.append((contig, dseg[0][0], max(e for _, e in dseg), strand, members, defining, dseg))
    contig_order = {c: k for k, c in enumerate(dict.fromkeys(chains["contig"]))}
    recs.sort(key=lambda r: (contig_order[r[0]], r[1], r[2], r[3]))
    loc_id = np.empty(len(chains), dtype=object)
    bridging = np.zeros(len(chains), dtype=bool)
    loci_rows = []
    for n, (contig, start, end, strand, members, defining, dseg) in enumerate(recs, 1):
        lid = f"L{n:06d}"
        loc_id[members] = lid
        dset = set(defining)
        bridging[[m for m in members if m not in dset]] = True
        loci_rows.append(dict(locus_id=lid, contig=contig, start=start, end=end, strand=strand,
                              n_segments=len(dseg), segments=",".join(f"{s}-{e}" for s, e in dseg),
                              member_idx=members, defining_idx=defining))
    chains["locus_id"] = loc_id
    chains["bridging"] = bridging
    return pd.DataFrame(loci_rows), chains


def _split_component(comp, G, ov, p: Params):
    """Yield (member_idx, defining_idx) per locus for one cluster of chains.

    Tiles = greedy (by chained score) set of mutually non-overlapping *complete* chains
    (chain_tcov >= split_min_tile_tcov). A tile that itself overlaps >= 2 mutually disjoint complete
    chains is a potential bridge (fused / multi-copy target spanning several gene copies): it is
    excluded and the tiling recomputed. The cluster is split into one locus per tile iff there are
    >= 2 tiles and the tiles together score more than split_score_margin x the best single chain
    (i.e. no single collinear target alignment explains the region as well as separate copies do).
    Other chains join the tile they overlap most; chains overlapping >= 2 tiles are 'bridging' and
    do not define locus boundaries.
    """
    if len(comp) == 1:
        yield comp, comp
        return
    score, tcov = G["score"], G["tcov"]
    order = sorted(comp, key=lambda i: -score[i])
    complete = [i for i in order if tcov[i] >= p.split_min_tile_tcov]

    def is_bridge(t):
        chosen = []
        for j in complete:
            if j != t and ov(t, j) and all(not ov(j, c) for c in chosen):
                chosen.append(j)
                if len(chosen) >= 2:
                    return True
        return False

    bridges = set()
    while True:
        tiles = []
        for i in complete:
            if i not in bridges and all(not ov(i, j) for j in tiles):
                tiles.append(i)
        nb = [t for t in tiles if is_bridge(t)]
        if not nb:
            break
        bridges.update(nb)
    best_single = float(score[order[0]])
    tile_score = float(sum(score[t] for t in tiles))
    evidence = False
    if len(tiles) >= 2:
        # copy evidence (target-coordinate restart): the same target has separate chains on >= 2 tiles,
        # required for every tile (multidomain genes whose parts are hit by different targets stay whole)
        tgt = G["target"]
        tile_targets = {t: set() for t in tiles}
        for i in comp:
            hit = [t for t in tiles if ov(i, t)]
            if len(hit) == 1:
                tile_targets[hit[0]].add(tgt[i])
        evidence = all(any(tile_targets[t] & tile_targets[u] for u in tiles if u != t) for t in tiles)
    if len(tiles) < 2 or not evidence or tile_score <= p.split_score_margin * best_single:
        yield comp, list(comp)
        return
    assign = {t: [t] for t in tiles}
    defining = {t: [t] for t in tiles}
    for i in comp:
        if i in assign:
            continue
        hits = [t for t in tiles if ov(i, t)]
        if hits:
            t = max(hits, key=lambda t: seg_overlap(G["segs"][i], G["segs"][t]))
        else:  # connected only through the cluster union: nearest tile by footprint distance
            t = min(tiles, key=lambda t: max(0, G["gs"][t] - G["ge"][i], G["gs"][i] - G["ge"][t]))
        assign[t].append(i)
        if len(hits) <= 1:
            defining[t].append(i)
    for t in tiles:
        yield assign[t], defining[t]


# ------------------------------------------------------------------------------------------------
# 4. locus annotation: family vote, flags
# ------------------------------------------------------------------------------------------------


def shannon(window: str) -> float:
    c = Counter(window)
    n = len(window)
    return -sum(v / n * math.log2(v / n) for v in c.values())


def low_complexity_fraction(prot: str, p: Params) -> float:
    """Fraction of residues inside low-complexity windows (SEG-like entropy window OR a
    top-3-residue composition window). Self-contained substitute for seg/tantan."""
    prot = prot.replace("*", "").replace("X", "")
    n = len(prot)
    if n == 0:
        return 0.0
    mask = np.zeros(n, dtype=bool)
    w = p.lc_window
    if n >= w:
        for i in range(n - w + 1):
            if shannon(prot[i:i + w]) < p.lc_entropy:
                mask[i:i + w] = True
    w2 = p.lc_top3_window
    if n >= w2:
        for i in range(n - w2 + 1):
            top3 = sum(v for _, v in Counter(prot[i:i + w2]).most_common(3))
            if top3 >= p.lc_top3_frac * w2:
                mask[i:i + w2] = True
    return float(mask.mean())


CODON = {}
_b = "TCAG"
_aa = "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"
for _i, _x in enumerate(_b):
    for _j, _y in enumerate(_b):
        for _k, _z in enumerate(_b):
            CODON[_x + _y + _z] = _aa[16 * _i + 4 * _j + _k]
_COMP = str.maketrans("ACGTNacgtn", "TGCANtgcan")


def translate_segment(seq: str, start: int, end: int, strand: str) -> str:
    """Translate contig[start..end] (1-based inclusive) on strand, codon-aligned from the
    transcription start of the segment."""
    s = seq[start - 1:end].upper()
    if strand == "-":
        s = s.translate(_COMP)[::-1]
    return "".join(CODON.get(s[i:i + 3], "X") for i in range(0, len(s) - 2, 3))


def family_vote(sub: pd.DataFrame, p: Params):
    """sub: chains of one locus with columns target, sum_bits, is_self, primary_family.

    Rule: one chain per target (its best); among the top-k NON-SELF targets by chained bit score,
    family = argmax over primary_family of the summed chained bit scores (ties -> family of the best
    non-self target). If the locus is supported only by self (T. solium) entries, the same vote is
    taken over the self targets and family_basis = 'self_only'.
    Returns (family, vote_fraction, family_basis, distribution_topk, distribution_all).
    """
    dd = sub.sort_values("sum_bits", ascending=False).drop_duplicates("target")
    ns = dd[~dd["is_self"]]
    basis = "nonself"
    if ns.empty:
        ns, basis = dd, "self_only"
    top = ns.head(p.top_k)
    w = top.groupby("primary_family", sort=False)["sum_bits"].sum().sort_values(ascending=False, kind="stable")
    tot = w.sum()
    best_fam = top.iloc[0]["primary_family"]
    win = w.index[0]
    if len(w) > 1 and math.isclose(w.iloc[0], w.iloc[1]) and best_fam in w.index[:2]:
        win = best_fam
    dist_top = ";".join(f"{f}:{v / tot:.3f}" for f, v in w.items())
    wa = ns.groupby("primary_family", sort=False)["sum_bits"].sum().sort_values(ascending=False, kind="stable")
    dist_all = ";".join(f"{f}:{v / wa.sum():.3f}" for f, v in wa.items())
    return win, round(float(w.iloc[0] / tot), 4), basis, dist_top, dist_all


def annotate_loci(loci: pd.DataFrame, chains: pd.DataFrame, meta: pd.DataFrame | None, genome: dict | None,
                  contig_headers: dict, p: Params) -> pd.DataFrame:
    """Add support, best target, family vote, taxon, and QC flags to each locus."""
    if loci.empty:
        return loci
    ch = chains.copy()
    if meta is not None and len(meta):
        ch = ch.merge(meta, how="left", left_on="target", right_index=True)
    for c, d in [("primary_family", "UNASSIGNED"), ("taxon_group", "NA"), ("organism", ""), ("description", ""),
                 ("is_self_meta", False)]:
        if c not in ch:
            ch[c] = d
        ch[c] = ch[c].fillna(d)
    ch["is_self"] = (ch["source"] == "self") | ch["is_self_meta"].astype(bool)
    mito_re = re.compile(p.mito_regex, re.I) if p.mito_regex else None
    out = []
    by_locus = {k: v for k, v in ch.groupby("locus_id", sort=False)}
    for r in loci.itertuples(index=False):
        sub = by_locus[r.locus_id]
        dsub = sub.loc[[i for i in r.defining_idx]]
        best = dsub.sort_values("sum_bits", ascending=False).iloc[0]
        ns = sub[~sub["is_self"]].sort_values("sum_bits", ascending=False)
        best_ns = ns.iloc[0] if len(ns) else None
        fam, frac, basis, dist_top, dist_all = family_vote(sub, p)
        segs = parse_segments(best["segments"])
        # flags
        lc = float("nan")
        if genome is not None and r.contig in genome:
            prot = "".join(translate_segment(genome[r.contig], s, e, r.strand) for s, e in segs)
            lc = low_complexity_fraction(prot, p)
        clen = int(best["contig_len"])
        tlen = int(best["tlen"])
        miss_n = (best["tstart_min"] - 1) / tlen
        miss_c = (tlen - best["tend_max"]) / tlen
        near_lo = r.start <= p.edge_nt
        near_hi = r.end >= clen - p.edge_nt + 1
        if r.strand == "+":
            partial = (near_lo and miss_n > p.edge_missing_frac) or (near_hi and miss_c > p.edge_missing_frac)
        else:
            partial = (near_hi and miss_n > p.edge_missing_frac) or (near_lo and miss_c > p.edge_missing_frac)
        hdr = contig_headers.get(r.contig, r.contig)
        top_chains = sub[sub["sum_bits"] >= 0.5 * best["sum_bits"]]
        out.append(dict(
            locus_id=r.locus_id, contig=r.contig, start=r.start, end=r.end, strand=r.strand,
            length_nt=r.end - r.start + 1, contig_len=clen,
            n_segments=r.n_segments, n_exons_best_chain=int(best["n_hsps"]),
            n_chains=len(sub), n_supporting_targets=sub["target"].nunique(),
            n_nonself_targets=sub.loc[~sub["is_self"], "target"].nunique(),
            n_bridging_chains=int(sub["bridging"].sum()),
            best_target=best["target"], best_target_source=best["source"],
            best_target_description=best["description"] or _desc_from_header(best["theader"]),
            best_target_organism=best["organism"] or _os_from_header(best["theader"]),
            best_chain_bits=round(float(best["sum_bits"]), 1), best_chain_evalue=best["best_evalue"],
            best_chain_tcov=best["chain_tcov"], best_chain_pident=best["pident_w"],
            best_pident=float(sub["pident_max"].max()), best_tcov=float(sub["chain_tcov"].max()),
            best_nonself_target=best_ns["target"] if best_ns is not None else "",
            best_nonself_bits=round(float(best_ns["sum_bits"]), 1) if best_ns is not None else float("nan"),
            family=fam, family_vote_frac=frac, family_basis=basis,
            best_target_family=best_ns["primary_family"] if best_ns is not None else "NA",
            taxon_group_best=best_ns["taxon_group"] if best_ns is not None else "NA",
            family_distribution_topk=dist_top, family_distribution_all=dist_all,
            lc_fraction=round(lc, 3) if lc == lc else lc,
            low_complexity=bool(lc == lc and lc >= p.lc_flag_frac),
            mito_contig=bool(mito_re.search(hdr)) if mito_re else False,
            self_only=bool(sub["is_self"].all()),
            frame_shift_or_stop=bool((top_chains["n_fs_stop"] > 0).any()),
            partial_at_contig_edge=bool(partial),
            segments=r.segments, best_chain_segments=best["segments"],
        ))
    df = pd.DataFrame(out)
    # distance to the nearest neighbouring locus on the same strand (possible split gene / tandem copy)
    df["dist_prev_same_strand"] = np.nan
    df["dist_next_same_strand"] = np.nan
    for _, g in df.groupby(["contig", "strand"], sort=False):
        g = g.sort_values("start")
        prev_end = g["end"].shift(1)
        next_start = g["start"].shift(-1)
        df.loc[g.index, "dist_prev_same_strand"] = (g["start"] - prev_end - 1).to_numpy()
        df.loc[g.index, "dist_next_same_strand"] = (next_start - g["end"] - 1).to_numpy()
    # repeat_like: many short loci genome-wide share one best target (e.g. a TE/repeat-derived segment of
    # a library protein); real multi-copy families normally cover their best target substantially
    df["n_loci_same_best_target"] = df.groupby("best_target")["locus_id"].transform("size")
    df["repeat_like"] = (df["n_loci_same_best_target"] >= p.repeat_min_loci) & (df["best_chain_tcov"] < p.repeat_max_tcov)
    return df


# ------------------------------------------------------------------------------------------------
# 5. revision (v2) columns: standardised E-values, independent-support counts, cluster-level vote
# ------------------------------------------------------------------------------------------------

V2_CHAIN_COLS = ["best_evalue_std"]
V2_LOCUS_COLS = ["best_chain_best_hsp_bits", "best_chain_evalue_db", "best_chain_evalue_std",
                 "best_nonself_best_hsp_bits", "best_nonself_evalue", "best_nonself_tcov",
                 "n_nonself_clusters", "n_nonself_taxon_groups", "n_nonself_taxon_groups_platy_merged",
                 "n_nonself_platy_targets", "n_nonself_nonplaty_targets", "best_nonplaty_target", "best_nonplaty_bits",
                 "best_nonplaty_taxon_group", "family_cluster", "family_vote_frac_cluster",
                 "family_distribution_topk_cluster", "region"]


def is_platy(taxon_group: pd.Series) -> np.ndarray:
    return taxon_group.astype(str).str.startswith("Platyhelminthes").to_numpy()


def standardise_evalues(chains: pd.DataFrame, db_residues: dict, ref_residues: float | None) -> pd.Series:
    """Per-ORF E-value rescaled to the reference database size: E_std = E * N_ref / N_source.
    Exact under the MMseqs2/ALP model, where the database enters the E-value only as the factor N
    (verified on the real pilot tables, derive_bitscore_thresholds.py). NaN if a source size is unknown."""
    if not ref_residues or chains.empty:
        return pd.Series(np.nan, index=chains.index, dtype=float)
    f = chains["source"].map({k: ref_residues / v for k, v in db_residues.items()}).astype(float)
    return (chains["best_evalue"].astype(float) * f).map(_sig)


def _vote(dd: pd.DataFrame, p: Params):
    """family vote over rows already reduced to one chain per counting unit (sorted by sum_bits desc)."""
    top = dd.head(p.top_k)
    w = top.groupby("primary_family", sort=False)["sum_bits"].sum().sort_values(ascending=False, kind="stable")
    tot = w.sum()
    best_fam = top.iloc[0]["primary_family"]
    win = w.index[0]
    if len(w) > 1 and math.isclose(w.iloc[0], w.iloc[1]) and best_fam in w.index[:2]:
        win = best_fam
    dist_top = ";".join(f"{f}:{v / tot:.3f}" for f, v in w.items())
    return win, round(float(w.iloc[0] / tot), 4), dist_top


def family_vote_cluster(sub: pd.DataFrame, p: Params):
    """Same rule as family_vote, but one chain per SUPPORT CLUSTER (50 % identity clustering that includes the
    protected flatworm sequences): redundant orthologues of one cluster cast one vote (their best chain)."""
    dd = sub.sort_values("sum_bits", ascending=False)
    ns = dd[~dd["is_self"]]
    if ns.empty:
        ns = dd
    ns = ns.drop_duplicates("support_cluster")
    return _vote(ns, p)


def _sig(x, digits=4):
    x = float(x)
    return float(f"{x:.{digits}g}") if x == x else x


def annotate_loci_v2(ann: pd.DataFrame, loci: pd.DataFrame, chains: pd.DataFrame, meta: pd.DataFrame | None,
                     support: pd.Series | None, p: Params, pilot_contigs: set | None = None) -> pd.DataFrame:
    """Append the revision columns (V2_LOCUS_COLS) to the legacy locus table `ann` (same row order).

    support: Series accession -> support_cluster (build_support_clusters.py); None -> cluster columns NaN and
    the cluster vote falls back to one vote per target (= legacy vote).
    n_nonself_taxon_groups counts the library's taxon_group labels (Platyhelminthes-Cestoda and
    Platyhelminthes-other distinct); *_platy_merged counts all Platyhelminthes as one group.
    """
    if ann.empty:
        return ann
    ch = chains.copy()
    if meta is not None and len(meta):
        ch = ch.merge(meta, how="left", left_on="target", right_index=True)
    for c, d in [("primary_family", "UNASSIGNED"), ("taxon_group", "NA"), ("is_self_meta", False)]:
        if c not in ch:
            ch[c] = d
        ch[c] = ch[c].fillna(d)
    ch["is_self"] = (ch["source"] == "self") | ch["is_self_meta"].astype(bool)
    ch["is_platy"] = is_platy(ch["taxon_group"])
    ch["taxon_known"] = ~ch["taxon_group"].astype(str).isin(["NA", "", "nan"])
    if support is not None:
        ch["support_cluster"] = ch["target"].map(support)
        ch["support_cluster"] = ch["support_cluster"].fillna("T:" + ch["target"].astype(str))
    else:
        ch["support_cluster"] = "T:" + ch["target"].astype(str)
    ch["tg_merged"] = np.where(ch["is_platy"], "Platyhelminthes", ch["taxon_group"].astype(str))
    if "best_evalue_std" not in ch:
        ch["best_evalue_std"] = np.nan
    by_locus = {k: v for k, v in ch.groupby("locus_id", sort=False)}
    rows = []
    assert list(ann["locus_id"]) == list(loci["locus_id"])
    for r, lr in zip(ann.itertuples(index=False), loci.itertuples(index=False)):
        sub = by_locus[r.locus_id]
        best = sub.loc[list(lr.defining_idx)].sort_values("sum_bits", ascending=False).iloc[0]  # = legacy best chain
        ns = sub[~sub["is_self"]].sort_values("sum_bits", ascending=False)
        nsd = ns.drop_duplicates("target")
        np_ = nsd[nsd["taxon_known"] & ~nsd["is_platy"]]
        bns = ns.iloc[0] if len(ns) else None
        fam_c, frac_c, dist_c = family_vote_cluster(sub, p)
        rows.append(dict(
            best_chain_best_hsp_bits=float(best["best_bits"]),
            best_chain_evalue_db=best["source"],
            best_chain_evalue_std=_sig(best["best_evalue_std"]),
            best_nonself_best_hsp_bits=float(bns["best_bits"]) if bns is not None else np.nan,
            best_nonself_evalue=float(bns["best_evalue"]) if bns is not None else np.nan,
            best_nonself_tcov=float(bns["chain_tcov"]) if bns is not None else np.nan,
            n_nonself_clusters=int(nsd["support_cluster"].nunique()) if support is not None else np.nan,
            n_nonself_taxon_groups=int(nsd.loc[nsd["taxon_known"], "taxon_group"].nunique()),
            n_nonself_taxon_groups_platy_merged=int(nsd.loc[nsd["taxon_known"], "tg_merged"].nunique()),
            n_nonself_platy_targets=int(nsd["is_platy"].sum()),
            n_nonself_nonplaty_targets=int(len(np_)),
            best_nonplaty_target=np_.iloc[0]["target"] if len(np_) else "",
            best_nonplaty_bits=round(float(np_.iloc[0]["sum_bits"]), 1) if len(np_) else np.nan,
            best_nonplaty_taxon_group=np_.iloc[0]["taxon_group"] if len(np_) else "NA",
            family_cluster=fam_c, family_vote_frac_cluster=frac_c, family_distribution_topk_cluster=dist_c,
            region=("pilot" if r.contig in pilot_contigs else "rest") if pilot_contigs is not None else "",
        ))
    extra = pd.DataFrame(rows, columns=V2_LOCUS_COLS, index=ann.index)
    return pd.concat([ann, extra], axis=1)


_OS = re.compile(r"\bOS=(.+?)(?:\s+[A-Z]{2}=|$)")


def _os_from_header(h: str) -> str:
    m = _OS.search(h or "")
    return m.group(1) if m else ""


def _desc_from_header(h: str) -> str:
    if not h:
        return ""
    parts = h.split(" ", 1)
    d = parts[1] if len(parts) > 1 else ""
    return re.split(r"\s+[A-Z]{2}=", d)[0]
