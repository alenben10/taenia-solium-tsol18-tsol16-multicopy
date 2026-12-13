"""49: shared helpers for the round-2 locus scripts 40-45 (sub-team B1-locus).

Imported by 40_tsol18_junction_census.py, 41_junction_kmers.py, 42_tsol18_arrangement_models.py,
43_gc_diagnostic.py, 44_fig_tsol18_locus_data.py and 45_tsol16_links.py via importlib
(spec_from_file_location), so the scripts also run under `python -I`.  Not a stand-alone script.

Coordinates: 1-based inclusive unless a name ends in 0 (0-based).  A *breakend* is (contig, pos, side):
side 'R' = the retained segment ENDS at pos (the read continues to the right of pos into something else);
side 'L' = the retained segment STARTS at pos (the read continues to the left of pos).  A junction is a pair
of breakends; it is *direct* (same-strand join) when the two sides differ (R<->L) and *inverted* when they
are equal (R<->R tail-to-tail, L<->L head-to-head).  The 'outward' sequence of a read at a breakend is the
read sequence beyond the breakend read away from the retained segment (for side 'L' that is the reverse
complement of the bases left of pos).
"""
from __future__ import annotations

import functools
from collections import defaultdict
import importlib.util
import math
import os
from pathlib import Path

import numpy as np
import pandas as pd
import pysam

for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ.setdefault(_v, "1")

REPO = Path(__file__).resolve().parents[2]
_es = importlib.util.spec_from_file_location("_env", Path(__file__).with_name("_env.py"))
_env = importlib.util.module_from_spec(_es)
_es.loader.exec_module(_env)
ENVBIN = Path(_env.ENVBIN)  # override: ADHESOME_READS_BIN

REF = REPO / "data/reads/ref/tsol_wbps_mt.fa"
BAMDIR = REPO / "data/reads/bam"
TRIMDIR = REPO / "data/reads/trimmed"
RES = REPO / "results/read_based"
WORK = REPO / "data/reads/r2_locus"
BLASTDB = WORK / "blastdb/tsol_wbps_mt"
BUSCO10 = REPO / "data/assembly_qc/tsol_wbps.metazoa_odb10/metazoa_odb10/full_table.tsv"
TARGETS = RES / "targets.tsv"
BASELINES = RES / "sample_baselines.tsv"
GC_CURVES = RES / "gc_bias_curves.tsv"
CURATED_GFF = REPO / "results/antigen_family/tsol_curated.gff3"
TMUL_PAF = REPO / "reviews/round2/reviewer1/verification/tsol_contig01408_vs_tmul_To18_array.paf"

C18 = "pathogen_TSM_contig_01408"   # TSOL18 (L050)
C16 = "pathogen_TSM_contig_02541"   # TSOL16 (L079)
C31 = "pathogen_TSM_contig_00794"   # Tso31 (L012) single-copy control
L012 = (C31, 15174, 17366)
UNIT_END = 5363                     # read-defined unit = contig_01408:1-5363
H69Y_POS = 2240
TSOL18_CDS = [(1843, 1894), (2088, 2393), (2952, 2986)]
TSOL16_CDS = [(3245, 3314), (4563, 4868), (5724, 5749)]

RUNS = ["SRR524725", "SRR646564", "SRR650708", "SRR522869", "SRR522868", "SRR644531", "SRR14668031"]
ILLUMINA = ["SRR524725", "SRR646564", "SRR650708", "SRR14668031"]
R454 = ["SRR522869", "SRR522868", "SRR644531"]
LIB = {
    "SRR524725": dict(label="Mexico GA IIx PE 2x74", kind="PE", platform="Illumina GA IIx"),
    "SRR646564": dict(label="Peru1 HiSeq PE 2x100", kind="PE", platform="Illumina HiSeq 2000"),
    "SRR650708": dict(label="Peru1 HiSeq mate-pair ~3.5 kb", kind="MP", platform="Illumina HiSeq 2000"),
    "SRR522869": dict(label="Mexico 454 Titanium", kind="SE", platform="454 GS FLX Titanium"),
    "SRR522868": dict(label="Mexico 454 GS20 (pool)", kind="SE", platform="454 GS20"),
    "SRR644531": dict(label="Peru2 454", kind="SE", platform="454 GS FLX"),
    "SRR14668031": dict(label="Zambia MiSeq 0.43x", kind="PE", platform="Illumina MiSeq"),
}
# anchor rule: m nt aligned on the retained side AND m nt of outward sequence matching the continuation
ANCHOR = {r: (25 if r in R454 else 15) for r in RUNS}
# outward bases compared with each candidate continuation, and max error fraction (edit distance / length)
CMP_LEN = {r: (40 if r in R454 else 30) for r in RUNS}
MAX_ERR = {r: (0.20 if r in R454 else 0.15) for r in RUNS}
TOL = 4          # breakend position tolerance (bp) for clipped reads (micro-homology, edge mismatches)
SKIP = 0x4 | 0x100 | 0x200   # unmapped, secondary, QC-fail (duplicates are counted separately)

_COMP = str.maketrans("ACGTNacgtn", "TGCANtgcan")


def rc(s: str) -> str:
    return s.translate(_COMP)[::-1]


_FA = None


def fasta() -> pysam.FastaFile:
    global _FA
    if _FA is None:
        _FA = pysam.FastaFile(str(REF))
    return _FA


def seq(contig: str) -> str:
    return fasta().fetch(contig).upper()


def gc_frac(s: str) -> float:
    s = s.upper()
    a = sum(s.count(c) for c in "ACGT")
    return (s.count("G") + s.count("C")) / a if a else float("nan")


def bam(run: str) -> pysam.AlignmentFile:
    return pysam.AlignmentFile(str(BAMDIR / f"{run}.bam"))


def baselines() -> dict:
    d = pd.read_csv(BASELINES, sep="\t")
    return dict(zip(d.sample_id, d.baseline_all))


# --------------------------------------------------------------------------------------------- alignment
def semiglobal_ed(s: str, t: str) -> int:
    """Edit distance of the whole of s against the best PREFIX of t (free gap at the end of t)."""
    n, m = len(s), len(t)
    prev = list(range(m + 1))  # row 0: aligning empty s to t[:j] costs j (prefix must start at t[0])
    for i in range(1, n + 1):
        cur = [i] + [0] * m
        si = s[i - 1]
        for j in range(1, m + 1):
            cur[j] = min(prev[j - 1] + (si != t[j - 1]), prev[j] + 1, cur[j - 1] + 1)
        prev = cur
    return min(prev)


def hamming(s: str, t: str) -> int:
    return sum(1 for a, b in zip(s, t) if a != b) + max(0, len(s) - len(t))


def query_index_at(read, ref0: int):
    """query index aligned to reference position ref0 (0-based); None if deleted/outside."""
    q = read.query_alignment_start  # soft clips are in query_sequence; walk cigar
    r = read.reference_start
    qi = 0
    for op, ln in read.cigartuples:
        if op in (0, 7, 8):  # M = X
            if r <= ref0 < r + ln:
                return qi + (ref0 - r)
            r += ln
            qi += ln
        elif op in (1, 4):  # I, S
            qi += ln
        elif op in (2, 3):  # D, N
            if r <= ref0 < r + ln:
                return None
            r += ln
        elif op == 5:  # H
            pass
    return None


def query_split(read, boundary0: int):
    """Number of query bases (soft clips included) aligned to reference positions < boundary0 (0-based), with
    insertions immediately before the boundary counted on the left.  None if the alignment does not reach
    boundary0 on both sides (it must have aligned bases on each side)."""
    r = read.reference_start
    qi = 0
    if r >= boundary0 or read.reference_end <= boundary0:
        return None
    for op, ln in read.cigartuples:
        if op in (0, 7, 8):
            if r + ln > boundary0:
                return qi + (boundary0 - r)
            r += ln
            qi += ln
        elif op in (1, 4):
            qi += ln
        elif op in (2, 3):
            r += ln
            if r > boundary0:  # deletion spanning the boundary: split at the next aligned base
                return qi
    return None


def clip_lens(read):
    ct = read.cigartuples
    lc = ct[0][1] if ct[0][0] in (4, 5) else 0
    rc_ = ct[-1][1] if ct[-1][0] in (4, 5) else 0
    lh = ct[0][0] == 5
    rh = ct[-1][0] == 5
    return lc, rc_, lh, rh


def continuation(contig: str, pos: int, side: str, n: int = 80) -> str:
    """Sequence entered when a junction arrives at breakend (contig,pos,side), read INTO its retained segment.
    side 'L' (segment starts at pos): ref[pos..pos+n-1]; side 'R' (segment ends at pos): rc(ref[pos-n+1..pos])."""
    s = fasta().fetch(contig, max(0, pos - n if side == "R" else pos - 1),
                      pos if side == "R" else pos - 1 + n).upper()
    return s if side == "L" else rc(s)


def ref_outward(contig: str, pos: int, side: str, n: int = 80) -> str:
    """Reference continuation beyond the breakend (the unbroken reference), in the outward frame."""
    if side == "R":
        return fasta().fetch(contig, pos, pos + n).upper()
    return rc(fasta().fetch(contig, max(0, pos - 1 - n), pos - 1).upper())


def read_outward(read, pos: int, side: str, m: int, tol: int = TOL):
    """Outward sequence of `read` at breakend (pos, side), plus the bases of the retained segment that the read
    did not align (prefix to prepend to every candidate).  Returns (outward, pre_from_ref_len, kept_len, mode)
    or None when the read does not reach the breakend with >= m retained aligned bases.
    mode: 'through' (aligned across pos) or 'clip' (clipped within +-tol of pos)."""
    if read.cigartuples is None or read.query_sequence is None:
        return None
    q = read.query_sequence.upper()
    lc, rcl, lh, rh = clip_lens(read)
    rs, re_ = read.reference_start, read.reference_end  # 0-based start, 1-based last aligned
    if side == "R":
        if rs + 1 > pos:  # read starts right of the breakend
            return None
        if re_ > pos + tol or (re_ > pos and rcl == 0):  # aligned beyond pos
            if re_ <= pos:
                return None
            qs = query_split(read, pos)
            if qs is None:
                return None
            kept = pos - rs
            return (q[qs:], 0, kept, "through") if kept >= m else None
        # clipped near pos (right clip, soft only: hard-clipped records carry no sequence)
        if rcl == 0 or rh or re_ < pos - tol:
            return None
        kept = min(pos, re_) - rs
        if kept < m:
            return None
        out = q[len(q) - rcl:]
        if re_ <= pos:  # unaligned retained bases ref[re_+1..pos] (if any) precede the continuation
            return out, pos - re_, kept, "clip"
        # aligned past pos by d bases: those d read bases are the first d bases of the outward sequence
        qs = query_split(read, pos)
        if qs is None:
            return None
        return q[qs:], 0, kept, "clip"
    else:  # side L
        if re_ < pos:
            return None
        if rs + 1 < pos - tol or (rs + 1 < pos and lc == 0):
            if rs + 1 >= pos:
                return None
            qs = query_split(read, pos - 1)
            if qs is None:
                return None
            kept = re_ - pos + 1
            return (rc(q[:qs]), 0, kept, "through") if kept >= m else None
        if lc == 0 or lh or rs + 1 > pos + tol:
            return None
        kept = re_ - max(pos, rs + 1) + 1
        if kept < m:
            return None
        out = rc(q[:lc])
        if rs + 1 >= pos:
            return out, rs + 1 - pos, kept, "clip"
        qs = query_split(read, pos - 1)
        if qs is None:
            return None
        return rc(q[:qs]), 0, kept, "clip"


def retained_prefix(contig: str, pos: int, side: str, k: int) -> str:
    """The k retained-segment bases next to the breakend, in the outward frame (used when a read is clipped
    k bases before the breakend: those bases come first in its outward sequence)."""
    if k <= 0:
        return ""
    if side == "R":
        return fasta().fetch(contig, pos - k, pos).upper()
    return rc(fasta().fetch(contig, pos - 1, pos - 1 + k).upper())


def classify_outward(outward: str, prefix: str, cands: dict, run: str):
    """Assign an outward sequence to one of the candidate continuations (dict name -> outward-frame string).
    Returns (best_name or None, best_err, second_err, L).  None if shorter than the anchor or no candidate
    passes the error rule, 'ambiguous' if the two best are equally good."""
    m = ANCHOR[run]
    L = min(len(outward), CMP_LEN[run], min(len(prefix + c) for c in cands.values()))
    if L < m:
        return None, None, None, L
    s = outward[:L]
    maxe = math.floor(MAX_ERR[run] * L)
    errs = {}
    for nm, c in cands.items():
        t = (prefix + c)[:L + 4]
        h = hamming(s, t[:L])
        errs[nm] = h if (h <= 1 or len(cands) == 1 and h <= maxe) else min(h, semiglobal_ed(s, t))
    order = sorted(errs.items(), key=lambda x: x[1])
    b, be = order[0]
    se = order[1][1] if len(order) > 1 else None
    if be > maxe:
        return None, be, se, L
    if se is not None and se == be:
        return "ambiguous", be, se, L
    return b, be, se, L


# --------------------------------------------------------------------------------------------- pairs
def insert_bounds(tlens: list, kind: str):
    a = np.asarray(tlens, dtype=float)
    if len(a) < 50:
        return None
    return float(np.percentile(a, 0.5)), float(np.percentile(a, 99.5)), float(np.median(a))


def points_into(read, pos: int, side: str, imax: float, kind: str, tol: int = TOL) -> int | None:
    """Distance (bp) from the read's outer end to the breakend if the read lies on the retained side of the
    breakend and points towards it (FR libraries) / away from it (MP, RF orientation); else None."""
    rs, re_ = read.reference_start, read.reference_end
    fwd_needed = (side == "R") if kind != "MP" else (side == "L")
    if read.is_reverse == fwd_needed:
        return None
    if side == "R":
        if re_ > pos + tol or rs + 1 > pos:
            return None
        d = pos - rs
    else:
        if rs + 1 < pos - tol or re_ < pos:
            return None
        d = re_ - pos + 1
    return d if d <= imax else None


# --------------------------------------------------------------------------------------------- NB interval
def nb_shape_from_controls(counts) -> tuple:
    """mean, median, var/mean, gamma-Poisson shape k (var = mu + mu^2/k; inf if var <= mean)."""
    c = np.asarray(counts, dtype=float)
    mu, var = c.mean(), c.var(ddof=1)
    disp = var / mu if mu > 0 else float("nan")
    k = mu * mu / (var - mu) if var > mu else float("inf")
    return mu, float(np.median(c)), disp, k


def nb_copy_interval(n: int, e: float, k: float, level: float = 0.95, cmax: float = 60.0):
    """Interval for the copy number c given an observed count n, single-copy expectation e and gamma-Poisson
    shape k (count ~ NB(mean c*e, shape k), i.e. the single-copy over-dispersion scaled multiplicatively).
    Exact test inversion on a grid of c (step 0.01)."""
    from scipy.stats import nbinom, poisson
    if not np.isfinite(e) or e <= 0:
        return float("nan"), float("nan")
    a = (1 - level) / 2
    grid = np.arange(0.0, cmax, 0.01)
    mu = np.maximum(grid * e, 1e-9)
    if np.isfinite(k):
        p = k / (k + mu)
        upper_tail = nbinom.sf(n - 1, k, p) if n > 0 else np.ones_like(mu)   # P(N >= n)
        lower_tail = nbinom.cdf(n, k, p)                                       # P(N <= n)
    else:
        upper_tail = poisson.sf(n - 1, mu) if n > 0 else np.ones_like(mu)
        lower_tail = poisson.cdf(n, mu)
    ok = (upper_tail > a) & (lower_tail > a)
    if not ok.any():
        return float("nan"), float("nan")
    return float(grid[ok].min()), float(grid[ok].max())


# --------------------------------------------------------------------------------------------- BUSCO points
def busco_genes() -> pd.DataFrame:
    b = pd.read_csv(BUSCO10, sep="\t")
    b = b[b.Status == "Single"].copy()
    b["start"] = b["Gene Start"].astype(int)
    b["end"] = b["Gene End"].astype(int)
    return b


@functools.lru_cache(maxsize=4)
def busco_points(n_target: int = 3000, edge: int = 300):
    """Evenly spaced points (1-based) inside the single-copy BUSCO odb10 gene spans, >= edge bp from contig
    ends, no N within +-50 bp.  Returns DataFrame(contig, pos, busco, in_cds, gc300)."""
    b = busco_genes()
    fai = dict((l.split("\t")[0], int(l.split("\t")[1])) for l in open(str(REF) + ".fai"))
    total = int((b.end - b.start + 1).sum())
    step = total / n_target
    rows = []
    acc = step / 2
    for _, g in b.sort_values(["Sequence", "start"]).iterrows():
        L = g.end - g.start + 1
        cds = []
        for blk in str(g.Codons).split("|"):
            p = blk.split("_")
            if len(p) >= 2:
                a, e = int(p[0]), int(p[1])
                cds.append((min(a, e), max(a, e)))
        while acc < L:
            pos = int(g.start + acc)
            acc += step
            if pos < edge or pos > fai[g.Sequence] - edge:
                continue
            s = fasta().fetch(g.Sequence, pos - 151, pos + 150).upper()
            if "N" in s[100:201]:
                continue
            rows.append(dict(contig=g.Sequence, pos=pos, busco=g.Gene,
                             in_cds=any(a <= pos <= e for a, e in cds), gc300=gc_frac(s)))
        acc -= L
    return pd.DataFrame(rows)


def write_tsv(df: pd.DataFrame, path: Path, float_fmt: str = "%.4g"):
    path.parent.mkdir(parents=True, exist_ok=True)
    df.to_csv(path, sep="\t", index=False, float_format=float_fmt, na_rep="NA")


# --------------------------------------------------------------------------------------------- catalogue
C05397 = "pathogen_TSM_contig_05397"
C05389 = "pathogen_TSM_contig_05389"
SPACER_LEN = 326   # 4611<->5062 spacer, from 454 reads spanning both inverted junctions (see 40 docstring)
CONTROL_POS = {    # reference adjacencies (pos R <-> pos+1 L) counted exactly like junctions
    "CTRL_unit_2500": (C18, 2500, "unit body (1-4610)"),
    "CTRL_unit_4800": (C18, 4800, "unit end segment 4611-5061"),
    "CTRL_unit_5200": (C18, 5200, "unit end segment 5062-5363"),
    "CTRL_flank_7000": (C18, 7000, "flank 5365-9204"),
    "CTRL_flank_12000": (C18, 12000, "flank 10860-18098"),
    "CTRL_flank_15000": (C18, 15000, "flank 10860-18098"),
    "CTRL_flank_10800": (C18, 10800, "flank piece 10750-10859 (also in the spacer)"),
    "CTRL_Tso31_L012_16000": (C31, 16000, "Tso31 L012, single-copy control locus"),
}


def _cluster_cons(clusters: pd.DataFrame, side: str, pos: int, tol: int = TOL):
    c = clusters[(clusters.evidence_type == "clip_cluster") & (clusters.side == side) &
                 ((clusters.pos_mode - pos).abs() <= tol)]
    if len(c) == 0 or not isinstance(c.iloc[0].consensus_outward, str):
        return None, None
    r = c.iloc[0]
    return r.consensus_outward, r


def catalogue(clusters: pd.DataFrame) -> list:
    """Junction catalogue of the TSOL18 locus.  Fixed classes (positions from the stage-1 discovery output;
    the consensus continuations of the inverted / spacer / end junctions are taken from that output) plus
    every other cluster judged 'junction', 'unplaced' or 'weak' (EXTRA_*).  Each entry: jid, cls, b1, b2
    (None = partner not in the assembly), cand1 (continuation seen from b1), cand2 (from b2), ins (non-template
    nt between the breakends, for pair geometry), note."""
    J = []

    def add(jid, cls, b1, b2, cand1, cand2, ins=0, note=""):
        J.append(dict(jid=jid, cls=cls, b1=b1, b2=b2, cand1=cand1, cand2=cand2, ins=ins, note=note))

    add("HT", "HT", (C18, 5363, "R"), (C18, 1, "L"), continuation(C18, 1, "L"), continuation(C18, 5363, "R"),
        note="unit end -> unit start (head to tail); the contig N at 5364 is not part of the junction")
    add("EF", "EF", (C18, 5363, "R"), (C18, 5365, "L"), continuation(C18, 5365, "L"), continuation(C18, 5363, "R"),
        note="unit end -> flank, read straight through 5363->5365 (1-bp deletion of the contig N at 5364)")
    used = {("L", 1), ("R", 5364), ("R", 5363)}
    for jid, cls, (p1, s1), (p2, s2), note in [
            ("INV_4610", "INV_4610", (4611, "L"), (10750, "L"),
             "unit 4611->(+) joined head-to-head to flank 10750->(+) (flank piece read reversed), short non-reference insert between"),
            ("INV_5061", "INV_5061", (5062, "L"), (9205, "L"),
             "unit 5062->(+) joined head-to-head to flank 9205-9235 (read reversed), non-reference insert between")]:
        c1, r1 = _cluster_cons(clusters, s1, p1)
        c2, r2 = _cluster_cons(clusters, s2, p2)
        if c1 is None or c2 is None:
            continue
        ins = int(r1.landing_insert) if pd.notna(r1.get("landing_insert", np.nan)) else 0
        add(jid, cls, (C18, p1, s1), (C18, p2, s2), c1, c2, ins=ins, note=note)
        used |= {(s1, p1), (s2, p2)}
    for jid, (p1, s1), note in [("SPACER_9235", (9235, "R"), "flank 9235 -> unassembled spacer sequence"),
                                ("SPACER_10859", (10859, "R"), "flank 10859 -> unassembled spacer sequence")]:
        c1, r1 = _cluster_cons(clusters, s1, p1)
        if c1 is None:
            continue
        add(jid, "SPACER", (C18, p1, s1), None, c1, None, note=note)
        used.add((s1, p1))
    L18 = len(seq(C18))
    add("END_05397", "CONTIG_END", (C18, L18, "R"), (C05397, 1, "L"), continuation(C05397, 1, "L"),
        continuation(C18, L18, "R"), note="contig_01408 end -> contig_05397 start (direct)")
    add("END_05389", "CONTIG_END", (C18, L18, "R"), (C05389, len(seq(C05389)), "R"),
        continuation(C05389, len(seq(C05389)), "R"), continuation(C18, L18, "R"),
        note="contig_01408 end -> contig_05389 end (reverse-complement; contig orientation is arbitrary)")
    used.add(("R", L18))
    # reference continuity at each breakend inside the contig (the 'other allele' at that position)
    for jid, cls, (p1, s1) in [("REF_4611", "REF", (4611, "L")), ("REF_5062", "REF", (5062, "L")),
                               ("REF_9205", "REF", (9205, "L")), ("REF_9235", "REF", (9235, "R")),
                               ("REF_10750", "REF", (10750, "L")), ("REF_10859", "REF", (10859, "R"))]:
        b2 = (C18, p1 - 1, "R") if s1 == "L" else (C18, p1 + 1, "L")
        add(jid, cls, (C18, p1, s1), b2, continuation(*b2), continuation(C18, p1, s1),
            note="reference sequence read straight through the breakend position")
    for jid, (c, p, note) in CONTROL_POS.items():
        add(jid, "CONTROL", (c, p, "R"), (c, p + 1, "L"), continuation(c, p + 1, "L"), continuation(c, p, "R"),
            note=note)
    # any other discovered cluster
    cl = clusters[(clusters.evidence_type == "clip_cluster") & clusters.verdict.isin(["junction", "unplaced", "weak"])]
    for _, r in cl.iterrows():
        if any(r.side == s and abs(r.pos_mode - p) <= TOL for s, p in used):
            continue
        b2 = None
        if isinstance(r.landing_contig, str):
            b2 = (r.landing_contig, int(r.landing_pos), r.landing_side)
        add(f"EXTRA_{r.side}{int(r.pos_mode)}", "OTHER", (C18, int(r.pos_mode), r.side), b2, r.consensus_outward,
            None, note=f"discovered cluster ({r.verdict}): {r.reason}")
    return J


# --------------------------------------------------------------------------------------------- depth arrays
DEPTHDIR = REPO / "data/reads/depth"
OFFSETS = REPO / "data/reads/targets/genome_offsets.tsv"
_OFF = None
_CURVES = None


def contig_depth(run: str, contig: str, mode: str = "q0") -> np.ndarray:
    """Per-base depth of a contig from the module's mosdepth arrays (q0: all MAPQ, duplicates/secondary/QC-fail
    excluded, supplementary kept; q20: MAPQ >= 20)."""
    global _OFF
    if _OFF is None:
        o = pd.read_csv(OFFSETS, sep="\t")
        _OFF = dict(zip(o.contig, zip(o.offset, o.length)))
    off, L = _OFF[contig]
    a = np.load(DEPTHDIR / run / f"{mode}.depth.npy", mmap_mode="r")
    return np.asarray(a[off:off + L], dtype=np.float64)


def module_gc_factor(run: str, gc, mode: str = "all") -> np.ndarray:
    """The module's window-scale GC curve (gc_bias_curves.tsv; LOWESS on single-copy BUSCO windows, clamped
    to the fitted GC range) - the factor by which raw ratios are divided."""
    global _CURVES
    if _CURVES is None:
        _CURVES = pd.read_csv(GC_CURVES, sep="\t")
    cv = _CURVES[(_CURVES.sample_id == run) & (_CURVES["mode"] == mode) & (_CURVES.scale == "window")]
    lo, hi = cv.gc_fit_range_lo.iloc[0], cv.gc_fit_range_hi.iloc[0]
    return np.interp(np.clip(gc, lo, hi), cv.gc.values, cv.fitted_ratio.values)


def context_gc(contig: str, starts, ends, ctx: int = 1000) -> np.ndarray:
    """GC of a ctx-bp window centred on each bin (as the module's depth tracks)."""
    s = seq(contig)
    L = len(s)
    out = []
    for a, e in zip(starts, ends):
        m = (a + e) // 2
        out.append(gc_frac(s[max(0, m - ctx // 2):min(L, m + ctx // 2)]))
    return np.array(out)


def clip_clusters_simple(run: str, contig: str, min_reads: int = 4, clip_min: int = 15, gap: int = 3):
    """Clip clusters (positions single-linked within gap bp) with >= min_reads non-duplicate reads in this run.
    Returns list of (side, mode_pos, n)."""
    b = bam(run)
    ev = defaultdict(set)
    for r in b.fetch(contig):
        if r.flag & SKIP or r.is_duplicate or r.cigartuples is None:
            continue
        lcl, rcl, _, _ = clip_lens(r)
        if lcl >= clip_min:
            ev[("L", r.reference_start + 1)].add(r.query_name)
        if rcl >= clip_min:
            ev[("R", r.reference_end)].add(r.query_name)
    out = []
    for side in ("L", "R"):
        ps = sorted(p for s_, p in ev if s_ == side)
        if not ps:
            continue
        groups, cur = [], [ps[0]]
        for p in ps[1:]:
            if p - cur[-1] <= gap:
                cur.append(p)
            else:
                groups.append(cur)
                cur = [p]
        groups.append(cur)
        for g in groups:
            names = set().union(*[ev[(side, p)] for p in g])
            if len(names) >= min_reads:
                mode = max(g, key=lambda p: len(ev[(side, p)]))
                out.append((side, mode, len(names)))
    return out


# ------------------------------------------------------------------------------------------ superseded-files register
SUPERSEDED_REGISTER = RES / "r2_superseded_files.tsv"
_REG_COLS = ("old_file", "old_rows_or_columns", "superseded_by", "note")


def register_superseded(entries, path=SUPERSEDED_REGISTER):
    """Replace-or-append rows of the hand-maintained register r2_superseded_files.tsv AS PLAIN TEXT (no quoting), keyed
    by (old_file, old_rows_or_columns): a row that exists keeps its position and is rewritten in place, a new row is
    appended; every other row is kept byte for byte, so a re-run is a byte-level fixed point (final integration,
    2026-12-13; a pandas round trip re-quotes fields containing '"')."""
    path = Path(path)
    lines = path.read_text().rstrip("\n").split("\n")
    if lines[0].split("\t") != list(_REG_COLS):
        raise SystemExit(f"register_superseded: unexpected header in {path}")
    for e in entries:
        vals = [str(e[c]) for c in _REG_COLS]
        if any(("\t" in v) or ("\n" in v) for v in vals):
            raise SystemExit(f"register_superseded: tab or newline in an entry for {vals[0]}")
        line = "\t".join(vals)
        hits = [i for i, ln in enumerate(lines) if i > 0 and tuple(ln.split("\t")[:2]) == (vals[0], vals[1])]
        if hits:
            lines[hits[0]] = line
            lines = [ln for i, ln in enumerate(lines) if i not in hits[1:]]
        else:
            lines.append(line)
    new = "\n".join(lines) + "\n"
    if new != path.read_text():
        path.write_text(new)
