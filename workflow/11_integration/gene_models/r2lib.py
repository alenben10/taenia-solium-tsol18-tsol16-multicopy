#!/usr/bin/env python3
"""Round-2 helpers shared by the evidence layer (r2a_*) and the grading layer (e10_*-e13_*): PAF / cs parsing into
exon blocks, family-feature lookup. Pure Python (no external tools). 1-based inclusive coordinates everywhere."""
from __future__ import annotations

import gzip
import re
from collections import defaultdict
from pathlib import Path

import pandas as pd

HERE = Path(__file__).resolve().parent
BUNDLE = HERE / "inputs_round2"
ASSEMBLIES = ("tsol_wbps", "tsol_mex", "tsol_hua", "tsol_pun")
MIN_PIECE = 15          # unaligned query ends / soft clips examined from this length on
CANON_DONOR = ("GT", "GC", "AT")
CANON_ACC = ("AG", "AC")

PAF_COLS = ["qname", "qlen", "qstart", "qend", "strand", "tname", "tlen", "tstart", "tend", "nmatch", "alen", "mapq"]


def open_any(p):
    return gzip.open(p, "rt") if str(p).endswith(".gz") else open(p)


def parse_cs(cs, strand, qstart0, qend, tstart0):
    """Exon blocks of one minimap2 alignment from its cs tag (short or long form).
    Returns list of dict(q1, q2, t1, t2, matches, mism, ins, dels, ident) in TARGET order (ascending genome);
    q1..q2 are 1-based query coordinates on the query's forward strand (q1 <= q2)."""
    blocks = []
    t = tstart0                          # 0-based next target base
    q = qstart0 if strand == "+" else qend   # forward: 0-based next query base; reverse: query end (exclusive)
    cur = None

    def new():
        return dict(t1=t + 1, qa=q, m=0, x=0, i=0, d=0)

    cur = new()
    toks = re.findall(r"(:[0-9]+|\*[a-z][a-z]|=[A-Za-z]+|\+[A-Za-z]+|-[A-Za-z]+|~[a-z]{2}[0-9]+[a-z]{2})", cs)
    for tok in toks:
        c = tok[0]
        if c == ":" or c == "=":
            n = int(tok[1:]) if c == ":" else len(tok) - 1
            cur["m"] += n; t += n; q = q + n if strand == "+" else q - n
        elif c == "*":
            cur["x"] += 1; t += 1; q = q + 1 if strand == "+" else q - 1
        elif c == "+":
            n = len(tok) - 1
            cur["i"] += n; q = q + n if strand == "+" else q - n
        elif c == "-":
            n = len(tok) - 1
            cur["d"] += n; t += n
        elif c == "~":
            n = int(re.findall(r"[0-9]+", tok)[0])
            blocks.append(_close(cur, t, q, strand))
            t += n
            cur = new()
    blocks.append(_close(cur, t, q, strand))
    return blocks


def _close(cur, t, q, strand):
    qa, qb = cur["qa"], q
    if strand == "+":
        q1, q2 = qa + 1, qb
    else:
        q1, q2 = qb + 1, qa
    aln = cur["m"] + cur["x"] + cur["i"] + cur["d"]
    return dict(t1=cur["t1"], t2=t, q1=q1, q2=q2, matches=cur["m"], mism=cur["x"], ins=cur["i"], dels=cur["d"],
                ident=round(cur["m"] / aln, 4) if aln else 0.0)


def read_paf(p, assembly=None):
    """one row per alignment (with tags tp, cs, ts); 1-based target / query coordinates."""
    rows = []
    with open_any(p) as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            d = dict(zip(PAF_COLS, f[:12]))
            for x in f[12:]:
                k, _, v = x.split(":", 2)
                d[k] = v
            for k in ("qlen", "qstart", "qend", "tlen", "tstart", "tend", "nmatch", "alen", "mapq"):
                d[k] = int(d[k])
            d["ident"] = round(d["nmatch"] / d["alen"], 4) if d["alen"] else 0.0
            d["q1"], d["q2"], d["t1"], d["t2"] = d["qstart"] + 1, d["qend"], d["tstart"] + 1, d["tend"]
            d["assembly"] = assembly
            rows.append(d)
    return rows


def blocks_of(a):
    if "cs" in a:
        return parse_cs(a["cs"], a["strand"], a["qstart"], a["qend"], a["tstart"])
    return [dict(t1=a["t1"], t2=a["t2"], q1=a["q1"], q2=a["q2"], ident=a["ident"])]


def blocks_str(bl):
    return ",".join(f"{b['t1']}-{b['t2']}" for b in sorted(bl, key=lambda b: b["t1"]))


class Features:
    """family units and loci (round-1 tables) for coordinate lookup on tsol_wbps."""

    def __init__(self, regions: pd.DataFrame):
        self.by_contig = defaultdict(list)
        for r in regions.itertuples():
            self.by_contig[r.contig].append((int(r.start), int(r.end), r.feature_id, r.kind))

    def hit(self, contig, a, b, flank=0):
        out = []
        for s, e, fid, kind in self.by_contig.get(contig, []):
            if a <= e + flank and b >= s - flank:
                out.append(fid)
        return sorted(set(out))


# ------------------------------------------------------------------ cross-contig junctions proposed by one query
SENSE_PAIRS = {("GT", "AG"): "GT-AG", ("GC", "AG"): "GC-AG", ("AT", "AC"): "AT-AC"}
ANTI_PAIRS = {("CT", "AC"): "GT-AG(antisense_query)", ("CT", "GC"): "GC-AG(antisense_query)",
              ("GT", "AT"): "AT-AC(antisense_query)"}
MAX_OVERLAP = 12
MAX_GAP = 20
PIECE_MIN_PIDENT = 95.0


def slide(a, b):
    """breakpoint between upstream segment a and downstream segment b (query orientation).
    Returns (k, m, donor_dinuc, acceptor_dinuc, splice_call): a is shortened by k nt at its query-3' end, b by m at its
    query-5' start. Canonical sense pairs first, then antisense, else k = overlap (b kept whole)."""
    ov = a["q2"] - b["q1"] + 1
    if ov < 0:
        return 0, 0, "NA", "NA", f"unaligned_gap_{-ov}nt"
    ov = min(ov, MAX_OVERLAP)
    opts = []
    for k in range(ov + 1):
        m = ov - k
        don = (a["last12"] + a["post12"])[12 - k:12 - k + 2]
        acc = (b["pre12"] + b["first12"])[12 + m - 2:12 + m]
        call = SENSE_PAIRS.get((don, acc)) or ANTI_PAIRS.get((don, acc))
        rank = 0 if (don, acc) == ("GT", "AG") else (1 if (don, acc) in SENSE_PAIRS else
                                                     (2 if (don, acc) == ("CT", "AC") else (3 if call else 9)))
        opts.append((rank, k, m, don, acc, call or "noncanonical"))
    rank, k, m, don, acc, call = sorted(opts)[0]
    if rank == 9:
        k, m = ov, 0
        don = (a["last12"] + a["post12"])[12 - k:12 - k + 2]
        acc = (b["pre12"] + b["first12"])[10:12]
    return k, m, don, acc, call


def query_segments(B, H, P, query, assembly):
    """primary alignments (exon chains) and accepted second-pass piece hits of one query, in query order."""
    segs = []
    b = B[(B["query"] == query) & (B.assembly == assembly) & (B.tp == "P")]
    for aid, g in b.groupby("aln_id"):
        g = g.sort_values("q1")
        first, last = g.iloc[0], g.iloc[-1]
        segs.append(dict(kind="alignment", seg_id=aid, contig=first.contig, strand=first.strand,
                         q1=int(first.q1), q2=int(last.q2), ident=float(first.aln_ident),
                         exons=";".join(f"{int(r.t1)}-{int(r.t2)}" for r in g.itertuples()),
                         first_t=(int(first.t1), int(first.t2)), last_t=(int(last.t1), int(last.t2)),
                         pre12=str(first.genome_pre12), first12=str(first.block_first12),
                         last12=str(last.block_last12), post12=str(last.genome_post12), contig_len=int(first.contig_len)))
    for pc in P[(P["query"] == query) & (P.assembly == assembly)].itertuples():
        h = H[(H.piece_id == pc.piece_id)].sort_values(["bitscore", "contig", "t1"], ascending=[False, True, True])
        if h.empty:
            continue
        top = h.iloc[0]
        second = h[(h.contig != top.contig) | (h.t1 != top.t1)]
        unique = second.empty or float(second.iloc[0].bitscore) < float(top.bitscore)
        L0 = int(pc.piece_len)
        touches = (pc.side == "5p_end" and int(top.piece_qend) >= L0 - 3) or \
                  (pc.side == "3p_end" and int(top.piece_qstart) <= 4) or \
                  (pc.side == "internal" and (int(top.piece_qend) >= L0 - 3 or int(top.piece_qstart) <= 4))
        if not (float(top.pident) >= PIECE_MIN_PIDENT and int(top.length) >= MIN_PIECE and unique and touches):
            continue
        q1 = int(pc.piece_q1) + int(top.piece_qstart) - 1
        q2 = int(pc.piece_q1) + int(top.piece_qend) - 1
        segs.append(dict(kind="piece_hit", seg_id=pc.piece_id, contig=top.contig, strand=top.strand, q1=q1, q2=q2,
                         ident=round(float(top.pident) / 100, 4), exons=f"{int(top.t1)}-{int(top.t2)}",
                         first_t=(int(top.t1), int(top.t2)), last_t=(int(top.t1), int(top.t2)),
                         pre12=str(top.genome_pre12), first12=str(top.hit_first12), last12=str(top.hit_last12),
                         post12=str(top.genome_post12), contig_len=int(top.contig_len), evalue=float(top.evalue)))
    return sorted(segs, key=lambda s: (s["q1"], s["q2"], s["contig"]))


def candidate_junctions(B, H, P, assembly="tsol_wbps"):
    """every pair of consecutive segments of one query (query order) that are on different contigs, or on the same
    contig in different alignments (distant or other strand), with gap <= MAX_GAP and overlap <= MAX_OVERLAP."""
    rows = []
    for q in sorted(set(B["query"])):
        segs = query_segments(B, H, P, q, assembly)
        for a, b in zip(segs, segs[1:]):
            gap = b["q1"] - a["q2"] - 1
            if gap > MAX_GAP or -gap > MAX_OVERLAP:
                continue
            k, m, don, acc, call = slide(a, b)
            at1, at2 = a["last_t"]
            bt1, bt2 = b["first_t"]
            if a["strand"] == "+":
                at2 -= k
            else:
                at1 += k
            if b["strand"] == "+":
                bt1 += m
            else:
                bt2 -= m
            rows.append(dict(junction_id=f"{q}|{assembly}|q{a['q2'] - k}", query=q, assembly=assembly,
                             seg_a=a["seg_id"], seg_a_kind=a["kind"], contig_a=a["contig"], strand_a=a["strand"],
                             a_q1=a["q1"], a_q2=a["q2"] - k, a_t1=at1, a_t2=at2, a_ident=a["ident"], a_exons=a["exons"],
                             a_contig_len=a["contig_len"],
                             seg_b=b["seg_id"], seg_b_kind=b["kind"], contig_b=b["contig"], strand_b=b["strand"],
                             b_q1=b["q1"] + m, b_q2=b["q2"], b_t1=bt1, b_t2=bt2, b_ident=b["ident"], b_exons=b["exons"],
                             b_contig_len=b["contig_len"],
                             query_gap=max(gap, 0), query_overlap=max(-gap, 0), donor_dinuc_query_orientation=don,
                             acceptor_dinuc_query_orientation=acc, splice_call=call,
                             same_contig=a["contig"] == b["contig"]))
    return pd.DataFrame(rows)


JX_FEATURE_FLANK = 1000


def jkey(r):
    """coordinate key of a junction: upstream exon end and downstream exon start (query orientation)."""
    a_end = r.a_t2 if r.strand_a == "+" else r.a_t1
    b_beg = r.b_t1 if r.strand_b == "+" else r.b_t2
    return f"{r.contig_a}:{a_end}{r.strand_a}>{r.contig_b}:{b_beg}{r.strand_b}"


def junction_keys(J, feat):
    """unique cross-contig junction coordinates of candidate junctions that touch a family feature (+-1 kb) on at
    least one side and are not 'same contig' joins; the first proposing query (sorted) gives the exon windows."""
    if J.empty:
        return J
    J = J.copy()
    J["junction_key"] = [jkey(r) for r in J.itertuples()]
    J["fam_a"] = [";".join(feat.hit(r.contig_a, r.a_t1, r.a_t2, JX_FEATURE_FLANK)) for r in J.itertuples()]
    J["fam_b"] = [";".join(feat.hit(r.contig_b, r.b_t1, r.b_t2, JX_FEATURE_FLANK)) for r in J.itertuples()]
    K = J[(~J.same_contig) & ((J.fam_a != "") | (J.fam_b != ""))].sort_values(["junction_key", "query"])
    out = K.drop_duplicates("junction_key").copy()
    n = K.groupby("junction_key")["query"].apply(lambda x: ";".join(sorted(x)))
    out["proposed_by"] = out.junction_key.map(n)
    out["junction_id"] = out.junction_key
    return out.reset_index(drop=True)


# ------------------------------------------------------------------ assembly colinearity (bundle contig_colinearity.tsv)
SAME_LOCUS_ID = 0.985    # transcript / record identity on a unit's side for a same-locus call (97-98.5 % = paralogue-level)
COLIN_ID = 0.99          # tsol_wbps contig window colinear with another assembly's contig
COLIN_FLANK = 150        # a block is tested with >= 150 bp of flank (intron / UTR sequence) on each side
EDGE_REACH = 20          # an alignment 'reaches' a contig end within 20 bp
MIN_BEYOND = 100         # another assembly's contig continues >= 100 bp beyond the mapped tsol_wbps contig end (hua / pun contigs overlap by ~56 bp)
ARBITER_ORDER = ("tsol_mex", "tsol_hua", "tsol_pun")


def cs_walk(cs, strand, qstart0, qend, tstart0):
    """aligned columns of a minimap2 cs tag as runs: (kind, q_lo, q_hi, t_lo, t_hi), 1-based forward coordinates;
    kind = '=' (matches), '*' (mismatch), '+' (insertion: query only), '-' (deletion: target only)."""
    t = tstart0
    q = qstart0 if strand == "+" else qend
    out = []
    for tok in re.findall(r"(:[0-9]+|\*[a-z][a-z]|=[A-Za-z]+|\+[A-Za-z]+|-[A-Za-z]+|~[a-z]{2}[0-9]+[a-z]{2})", str(cs)):
        c = tok[0]
        if c in ":=*":
            n = 1 if c == "*" else (int(tok[1:]) if c == ":" else len(tok) - 1)
            ql, qh = (q + 1, q + n) if strand == "+" else (q - n + 1, q)
            out.append(("=" if c != "*" else "*", ql, qh, t + 1, t + n))
            t += n
            q = q + n if strand == "+" else q - n
        elif c == "+":
            n = len(tok) - 1
            ql, qh = (q + 1, q + n) if strand == "+" else (q - n + 1, q)
            out.append(("+", ql, qh, t, t))
            q = q + n if strand == "+" else q - n
        elif c == "-":
            n = len(tok) - 1
            qq = q if strand == "+" else q + 1
            out.append(("-", qq, qq, t + 1, t + n))
            t += n
        else:
            n = int(re.findall(r"[0-9]+", tok)[0])
            t += n
    return out


class Colinearity:
    """whole-contig alignments tsol_wbps <-> tsol_mex / tsol_hua / tsol_pun (minimap2 -x asm10, --secondary=no)."""

    def __init__(self, C, wbps_len):
        self.C = C
        self.L = wbps_len
        self.fw = {q: g for q, g in C[C.direction == "wbps_vs_other"].groupby("query")}
        self.bk = {(a, q): g for (a, q), g in C[C.direction == "other_vs_wbps"].groupby(["query_assembly", "query"])}
        self._runs = {}

    def runs(self, r):
        k = (r.direction, r.query, r.target, r.q1, r.t1)
        if k not in self._runs:
            self._runs[k] = cs_walk(r.cs, r.strand, int(r.q1) - 1, int(r.q2), int(r.t1) - 1)
        return self._runs[k]

    def window(self, r, w1, w2):
        """identity / coverage of alignment r restricted to query window [w1, w2]; mapped target range."""
        m = cols = cov = 0
        tl, th = None, None
        for kind, ql, qh, t1, t2 in self.runs(r):
            if kind == "-":
                if w1 <= ql <= w2:
                    cols += t2 - t1 + 1
                continue
            lo, hi = max(ql, w1), min(qh, w2)
            if hi < lo:
                continue
            n = hi - lo + 1
            cols += n
            cov += n
            if kind == "=":
                m += n
            if kind in "=*":
                if r.strand == "+":
                    a, b = t1 + (lo - ql), t1 + (hi - ql)
                else:
                    a, b = t1 + (qh - hi), t1 + (qh - lo)
                tl = a if tl is None else min(tl, a)
                th = b if th is None else max(th, b)
        return dict(ident=round(m / cols, 4) if cols else 0.0, covered=cov, t_lo=tl, t_hi=th)

    def map_pos(self, contig, x, asm, target):
        """position x of a tsol_wbps contig on (asm, target) through the colinear alignment, or None."""
        g = self.fw.get(contig)
        if g is None:
            return None
        for r in g[(g.target_assembly == asm) & (g.target == target)].itertuples():
            for kind, ql, qh, t1, t2 in self.runs(r):
                if kind in "=*" and ql <= x <= qh:
                    return t1 + (x - ql) if r.strand == "+" else t1 + (qh - x)
        return None

    def colinear(self, contig, x1, x2, asm, target, t_expect=None, flank=COLIN_FLANK, min_id=COLIN_ID):
        """is window [x1 - flank, x2 + flank] (clipped to the contig) of a tsol_wbps contig aligned to (asm, target) at
        >= min_id over >= 90 % of its length (and, if t_expect = (lo, hi) is given, onto that target range +-200 bp)?
        Returns (bool, description)."""
        g = self.fw.get(contig)
        L0 = self.L.get(contig, x2 + flank)
        w1, w2 = max(1, x1 - flank), min(L0, x2 + flank)
        if g is None:
            return False, f"{contig}:{w1}-{w2} not aligned to {asm}"
        best = None
        for r in g[(g.target_assembly == asm) & (g.target == target)].itertuples():
            w = self.window(r, w1, w2)
            if w["covered"] and (best is None or w["covered"] > best[0]["covered"]):
                best = (w, r)
        if best is None:
            prim = g[g.target_assembly == asm]
            hits = []
            for r in prim.itertuples():
                w = self.window(r, w1, w2)
                if w["covered"]:
                    hits.append(f"{r.target}:{w['t_lo']}-{w['t_hi']}({w['ident']})")
            return False, (f"{contig}:{w1}-{w2} is not aligned to {asm}:{target}; its {asm} placement: "
                           + (";".join(hits) or "none"))
        w, r = best
        frac = w["covered"] / (w2 - w1 + 1)
        ok = w["ident"] >= min_id and frac >= 0.9
        if ok and t_expect is not None:
            ok = w["t_lo"] <= t_expect[1] + 200 and w["t_hi"] >= t_expect[0] - 200
        return ok, (f"{contig}:{w1}-{w2} -> {asm}:{target}:{w['t_lo']}-{w['t_hi']} identity {w['ident']} over "
                    f"{frac:.2f} of the window")

    def continuation(self, contig, end, asms=ARBITER_ORDER, window=1000):
        """other-assembly contigs that carry the last `window` bp of a tsol_wbps contig end ('left' / 'right') at
        >= COLIN_ID and continue >= MIN_BEYOND bp beyond the mapped end. One dict per assembly (best)."""
        g = self.fw.get(contig)
        L0 = self.L.get(contig)
        out = []
        if g is None or L0 is None:
            return out
        w1, w2 = (1, min(L0, window)) if end == "left" else (max(1, L0 - window + 1), L0)
        for asm in asms:
            best = None
            for r in g[g.target_assembly == asm].itertuples():
                reach = (int(r.q1) - 1) if end == "left" else (L0 - int(r.q2))
                if reach > EDGE_REACH:
                    continue
                w = self.window(r, w1, w2)
                if not w["covered"] or w["covered"] < 0.9 * min(w2 - w1 + 1, int(r.q2) - int(r.q1) + 1):
                    continue
                # target coordinate of the contig end and direction 'beyond'
                qend = int(r.q1) if end == "left" else int(r.q2)
                tpos = self.map_pos(contig, qend, asm, r.target)
                if tpos is None:
                    continue
                outward = (-1 if end == "left" else 1) * (1 if r.strand == "+" else -1)
                beyond = (int(r.tlen) - tpos) if outward > 0 else (tpos - 1)
                d = dict(asm=asm, target=r.target, tlen=int(r.tlen), strand=r.strand, end_pos=tpos, outward=outward,
                         beyond=beyond, ident=w["ident"], reach=reach,
                         ok=bool(w["ident"] >= COLIN_ID and beyond >= MIN_BEYOND))
                if best is None or (d["ok"], d["ident"], d["beyond"]) > (best["ok"], best["ident"], best["beyond"]):
                    best = d
            if best is not None:
                out.append(best)
        return out

    def map_back(self, asm, target, a, b, min_id=COLIN_ID):
        """segments of (asm, target):[a, b] aligned back to tsol_wbps (other_vs_wbps) at >= min_id:
        list of (target_lo, target_hi, wbps_contig, wbps_lo, wbps_hi, ident); the uncovered parts are not in tsol_wbps
        at the asm10 alignment level."""
        g = self.bk.get((asm, target))
        out = []
        if g is None:
            return out
        for r in g.itertuples():
            w = self.window(r, a, b)
            if w["covered"] and w["ident"] >= min_id:
                lo, hi = max(a, int(r.q1)), min(b, int(r.q2))
                out.append((lo, hi, r.target, w["t_lo"], w["t_hi"], w["ident"]))
        return sorted(out)

    def primary_target(self, contig, x1, x2, asm):
        """(target, t_lo, t_hi, ident) of the tsol_wbps window on assembly asm (best covered alignment)."""
        g = self.fw.get(contig)
        if g is None:
            return None
        best = None
        for r in g[g.target_assembly == asm].itertuples():
            w = self.window(r, x1, x2)
            if w["covered"] and (best is None or w["covered"] > best[4]):
                best = (r.target, w["t_lo"], w["t_hi"], w["ident"], w["covered"])
        return best


def span_of(block):
    """'contig:1-2;3-4(+)' / 'contig:5(left_clip)' -> (contig, lowest, highest coordinate)"""
    if ":" not in str(block):
        return str(block), 0, 0
    c, rest = str(block).split(":", 1)
    nums = [int(x) for x in re.findall(r"[0-9]+", rest.split("(")[0])]
    return c, (min(nums) if nums else 0), (max(nums) if nums else 0)
