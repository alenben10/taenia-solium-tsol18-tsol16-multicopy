#!/usr/bin/env python3
"""Cross-assembly locus correspondence with an explicit `not_assessable` state (R1-29).

Specification: workflow/04_loci_next/CROSS_ASSEMBLY.md.  For every locus of assembly A and one other
assembly B the script calls ONE state:

  present           the locus sequence is placed in B (nucleotide: >= --min-exon-cov of its exonic bp at
                    >= --min-nuc-ident, or protein: miniprot of the translated locus >= --min-prot-qcov at
                    >= --min-prot-ident).  subtype: reciprocal | locus_in_B_not_reciprocal |
                    sequence_only_no_locus_in_B | sequence_only_no_locus_table | multi_copy
  present_degraded  only a partial placement (exonic coverage in [--degraded-min-cov, --min-exon-cov)), or the
                    B copy carries frameshift/stop codons (miniprot fs/st) that the A locus does not have
  absent            no placement anywhere in B at either level AND both flanks align uniquely, contiguously
                    and collinearly to ONE B contig AND the B interval between them has no N-gap AND is
                    shorter than the A footprint by more than --absent-frac
  not_assessable    anything else, with a reason code (see REASONS)

Only `present*` and `absent` are biological statements.  Pure functions (parse_*, place_*, classify_locus,
reciprocal_links, summarise, presence_matrix) are unit-tested in tests/v2/test_next_crossasm.py; the
external tools are minimap2 (env MINIMAP2_BIN, default `minimap2` on PATH) and miniprot (env MINIPROT_BIN,
default `miniprot`).  All tools are run with one thread.

Subcommands
  place    A loci -> B genome (sequence-placement mode; --loci-b adds the reciprocal locus mode)
  matrix   combine several <A>__vs__<B>.locus_correspondence.tsv into locus_presence_matrix.tsv
  edges    distance of each A locus to its contig ends (how many loci cannot have both flanks)
"""
from __future__ import annotations

import argparse
import gzip
import os
import re
import shutil
import subprocess
import sys
from dataclasses import dataclass, asdict, field
from pathlib import Path

import numpy as np
import pandas as pd

STATES = ("present", "present_degraded", "absent", "not_assessable")
REASONS = {
    # present / present_degraded / absent
    "placed_syntenic": "placed between its own flanks in B",
    "placed_syntenic_one_flank": "placed next to the single alignable flank (locus near an A or B contig end)",
    "placed_nonsyntenic": "placed in B, but away from its aligned flank(s) (relocated copy / rearrangement)",
    "placed_site_unassessed": "placed in B; no flank aligned, synteny unknown",
    "placed_protein_only": "placed only by miniprot (diverged/rearranged nucleotide sequence)",
    "partial_placement": "only part of the exonic sequence placed (present_degraded)",
    "partial_at_b_contig_end": "partial placement that runs into a B contig end (present; rest beyond the end)",
    "b_copy_frameshift_or_stop": "B copy has frameshift/stop not present in A (present_degraded)",
    "clean_deletion": "flanks spanned contiguously in B, inter-flank interval short, no N (absent)",
    # not_assessable
    "mito_contig": "A locus on a mitochondrial contig",
    "repeat_or_low_complexity_locus": "A locus flagged repeat_like/low_complexity and not placed at its own site",
    "a_flank_missing": "A locus within --min-flank of an A contig end (one flank cannot be built)",
    "flank_repetitive": "a flank maps to >= 2 places in B with near-equal score",
    "flank_unaligned": "one or both flanks do not align (>= --min-flank-cov of their length) in B",
    "b_contig_end": "the one aligned flank runs into a B contig end on the locus side",
    "flanks_different_b_contigs": "flanks align to different B contigs (assembly break at the site)",
    "flanks_not_collinear": "flanks on one B contig but wrong order/strand or too far apart",
    "n_gap_in_b_site": "the B interval between the flanks contains an N-gap",
    "site_spanned_sequence_divergent": "flanks spanned but the inter-flank B interval is not shorter than the locus; "
                                       "sequence there does not match (replacement, not a deletion)",
}


# ----------------------------------------------------------------------------------------------- IO

def read_fasta(path: str | Path, keep: set | None = None) -> dict[str, str]:
    op = gzip.open if str(path).endswith(".gz") else open
    seqs, name, buf = {}, None, []
    with op(path, "rt") as fh:
        for line in fh:
            if line.startswith(">"):
                if name is not None and (keep is None or name in keep):
                    seqs[name] = "".join(buf)
                name, buf = line[1:].split()[0], []
            else:
                buf.append(line.strip())
    if name is not None and (keep is None or name in keep):
        seqs[name] = "".join(buf)
    return seqs


def write_fasta(recs, path):
    with open(path, "w") as fh:
        for n, s in recs:
            fh.write(f">{n}\n")
            for i in range(0, len(s), 80):
                fh.write(s[i:i + 80] + "\n")


def n_gaps(seq: str, min_n: int = 1) -> list[tuple[int, int]]:
    """1-based inclusive N-runs (case-insensitive) of length >= min_n."""
    return [(m.start() + 1, m.end()) for m in re.finditer(r"[Nn]+", seq) if m.end() - m.start() >= min_n]


def parse_segments(s) -> list[tuple[int, int]]:
    if not isinstance(s, str) or not s:
        return []
    out = []
    for p in s.split(","):
        a, b = p.split("-")
        out.append((int(a), int(b)))
    return out


def union(iv):
    iv = sorted(iv)
    out = []
    for a, b in iv:
        if out and a <= out[-1][1] + 1:
            out[-1] = (out[-1][0], max(out[-1][1], b))
        else:
            out.append((a, b))
    return out


def overlap_bp(A, B) -> int:
    A, B = union(A), union(B)
    i = j = tot = 0
    while i < len(A) and j < len(B):
        lo, hi = max(A[i][0], B[j][0]), min(A[i][1], B[j][1])
        if hi >= lo:
            tot += hi - lo + 1
        if A[i][1] < B[j][1]:
            i += 1
        else:
            j += 1
    return tot


def tot_bp(A) -> int:
    return sum(b - a + 1 for a, b in union(A))


PAF_COLS = ["qname", "qlen", "qs", "qe", "strand", "tname", "tlen", "ts", "te", "nmatch", "blen", "mapq"]


def parse_paf(path_or_lines) -> pd.DataFrame:
    """minimap2/miniprot PAF -> DataFrame; qs/ts 0-based half-open (as in PAF); tags AS, tp, fs, st parsed."""
    lines = path_or_lines
    if isinstance(path_or_lines, (str, Path)):
        with open(path_or_lines) as fh:
            lines = fh.read().splitlines()
    rows = []
    for ln in lines:
        if not ln or ln.startswith("#"):
            continue
        f = ln.rstrip("\n").split("\t")
        if len(f) < 12:
            continue
        r = dict(zip(PAF_COLS, f[:12]))
        for k in ("qlen", "qs", "qe", "tlen", "ts", "te", "nmatch", "blen", "mapq"):
            r[k] = int(r[k])
        tags = {t[:2]: t[5:] for t in f[12:] if len(t) > 5 and t[2] == ":"}
        r["AS"] = int(tags.get("AS", r["nmatch"]))
        r["tp"] = tags.get("tp", "P")
        r["fs"] = int(tags.get("fs", 0))
        r["st"] = int(tags.get("st", 0))
        rows.append(r)
    cols = PAF_COLS + ["AS", "tp", "fs", "st"]
    return pd.DataFrame(rows, columns=cols)


# -------------------------------------------------------------------------------------- query build

@dataclass
class Params:
    flank: int = 2000             # flank length built on each side of the A footprint
    min_flank: int = 1000         # shorter available flank -> a_flank_missing
    min_flank_cov: float = 0.8    # flank must align over >= this fraction of its length (one alignment)
    min_flank_ident: float = 0.9
    flank_equiv: float = 0.9      # a second flank hit with AS >= this x best -> flank_repetitive
    min_exon_cov: float = 0.5     # nucleotide placement: exonic bp covered by one placement
    min_nuc_ident: float = 0.9
    full_exon_cov: float = 0.8    # below this (but placed) + no full protein placement -> present_degraded
    degraded_min_cov: float = 0.2  # partial placement floor (present_degraded)
    copy_rel: float = 0.8         # a 2nd placement counts as a copy if its exonic cov >= this x best
    min_prot_qcov: float = 0.5
    min_prot_ident: float = 0.85
    absent_frac: float = 0.5      # absent if B inter-flank interval < (1 - absent_frac) x A footprint
    max_site_extra: int = 20000   # flanks further apart than A footprint + this -> flanks_not_collinear
    edge_slop: int = 200          # "runs into a B contig end": within this of the end
    collinear_slop: int = 500     # allowed overlap of the two flank alignments in B
    identical_ident: float = 0.98  # nucleotide identity above which a full-length B copy counts as the same sequence


def build_queries(loci: pd.DataFrame, genome: dict[str, str], p: Params):
    """Footprint (fp) and left/right flank (L/R, contig orientation) queries; returns records + per-locus info."""
    recs, info = [], {}
    for r in loci.itertuples(index=False):
        seq = genome.get(r.contig)
        if seq is None:
            info[r.locus_id] = dict(a_left_avail=np.nan, a_right_avail=np.nan, fp_len=0)
            continue
        clen = len(seq)
        s, e = int(r.start), int(r.end)
        recs.append((f"{r.locus_id}|fp", seq[s - 1:e]))
        la, ra = s - 1, clen - e
        if la >= p.min_flank:
            recs.append((f"{r.locus_id}|L", seq[max(0, s - 1 - p.flank):s - 1]))
        if ra >= p.min_flank:
            recs.append((f"{r.locus_id}|R", seq[e:e + p.flank]))
        info[r.locus_id] = dict(a_left_avail=la, a_right_avail=ra, fp_len=e - s + 1, contig_len_a=clen)
    return recs, info


# -------------------------------------------------------------------------------------- placement

def exon_query_intervals(segments, start: int):
    """genomic exonic segments -> 0-based half-open intervals on the footprint query (contig orientation)."""
    return [(a - start, b - start + 1) for a, b in union(segments)]


def place_nucleotide(aln: pd.DataFrame, exons_q, p: Params) -> list[dict]:
    """Group footprint alignments into placements (copies) and score each by exonic coverage.

    An alignment joins an existing placement when it lies on the same target/strand within
    query-length + 5 kb and adds mostly new query sequence (split alignment of one copy); otherwise it
    opens a new placement (another copy, e.g. a tandem duplicate)."""
    if aln.empty:
        return []
    ex_bp = max(1, sum(b - a for a, b in exons_q))
    exq = [(a + 1, b) for a, b in exons_q]  # 1-based inclusive for overlap_bp
    pl = []
    for r in aln.sort_values("AS", ascending=False).itertuples(index=False):
        qiv = (r.qs + 1, r.qe)
        joined = False
        for P in pl:
            if P["contig"] != r.tname or P["strand"] != r.strand:
                continue
            if r.ts > P["end"] + r.qlen + 5000 or r.te < P["start"] - r.qlen - 5000:
                continue
            if overlap_bp([qiv], P["q"]) > 0.2 * (r.qe - r.qs):
                continue
            P["q"].append(qiv); P["start"] = min(P["start"], r.ts + 1); P["end"] = max(P["end"], r.te)
            P["nmatch"] += r.nmatch; P["blen"] += r.blen
            joined = True
            break
        if not joined:
            pl.append(dict(contig=r.tname, strand=r.strand, start=r.ts + 1, end=r.te, q=[qiv],
                           nmatch=r.nmatch, blen=r.blen, tlen=r.tlen))
    out = []
    for P in pl:
        out.append(dict(contig=P["contig"], strand=P["strand"], start=P["start"], end=P["end"], tlen=P["tlen"],
                        exon_cov=round(overlap_bp(exq, P["q"]) / ex_bp, 4),
                        ident=round(P["nmatch"] / max(1, P["blen"]), 4)))
    return sorted(out, key=lambda d: (-d["exon_cov"], -d["ident"]))


def place_protein(aln: pd.DataFrame) -> list[dict]:
    out = []
    for r in aln.itertuples(index=False):
        out.append(dict(contig=r.tname, strand=r.strand, start=r.ts + 1, end=r.te,
                        qcov=round((r.qe - r.qs) / max(1, r.qlen), 4),
                        ident=round(r.nmatch / max(1, r.blen), 4), fs_stop=int(r.fs + r.st)))
    return sorted(out, key=lambda d: (-d["qcov"] * d["ident"]))


def flank_hit(aln: pd.DataFrame, p: Params) -> dict:
    """Best alignment of one flank + uniqueness. status: ok | unaligned | repetitive"""
    if aln.empty:
        return dict(status="unaligned")
    a = aln.sort_values("AS", ascending=False)
    b = a.iloc[0]
    qcov = (b.qe - b.qs) / max(1, b.qlen)
    ident = b.nmatch / max(1, b.blen)
    n_equiv = int((a.AS >= p.flank_equiv * b.AS).sum())
    d = dict(contig=b.tname, strand=b.strand, start=int(b.ts) + 1, end=int(b.te), qs=int(b.qs), qe=int(b.qe),
             qlen=int(b.qlen), qcov=round(qcov, 4), ident=round(ident, 4), n_equiv=n_equiv, tlen=int(b.tlen))
    if n_equiv >= 2:
        d["status"] = "repetitive"
    elif qcov < p.min_flank_cov or ident < p.min_flank_ident:
        d["status"] = "unaligned"
    else:
        d["status"] = "ok"
    return d


def assess_site(L: dict | None, R: dict | None, a_len: int, b_gaps: dict, p: Params) -> dict:
    """Synteny of the A site in B from its two flanks (L = contig-left, R = contig-right in A).

    Returns dict(site_status, site_contig, site_start, site_end, site_len, site_n_bp, orient)."""
    out = dict(site_status=None, site_contig=None, site_start=np.nan, site_end=np.nan, site_len=np.nan,
               site_n_bp=np.nan, orient=None)
    Ls = None if L is None else L["status"]
    Rs = None if R is None else R["status"]
    out["ok_flanks"] = [h for h in (L, R) if h is not None and h["status"] == "ok"]
    if L is None or R is None:
        out["site_status"] = "a_flank_missing"
        return out
    if "repetitive" in (Ls, Rs):
        out["site_status"] = "flank_repetitive"
        return out
    if Ls != "ok" or Rs != "ok":
        one = L if Ls == "ok" else (R if Rs == "ok" else None)
        if one is not None and _runs_into_end(one, is_left=(one is L), p=p):
            out["site_status"] = "b_contig_end"
        else:
            out["site_status"] = "flank_unaligned"
        return out
    if L["contig"] != R["contig"]:
        out["site_status"] = "flanks_different_b_contigs"
        return out
    if L["strand"] != R["strand"]:
        out["site_status"] = "flanks_not_collinear"
        return out
    if L["strand"] == "+":
        lo, hi = L["end"] + 1, R["start"] - 1     # L before R
    else:
        lo, hi = R["end"] + 1, L["start"] - 1     # reverse: R maps before L
    if hi - lo + 1 < -p.collinear_slop or hi - lo + 1 > a_len + p.max_site_extra:
        out["site_status"] = "flanks_not_collinear"
        return out
    site_len = max(0, hi - lo + 1)
    nbp = overlap_bp([(lo, hi)], b_gaps.get(L["contig"], [])) if site_len > 0 else 0
    out.update(site_contig=L["contig"], site_start=lo, site_end=hi, site_len=site_len, site_n_bp=nbp,
               orient=L["strand"])
    out["site_status"] = "n_gap_in_b_site" if nbp > 0 else "spanned"
    return out


def _runs_into_end(h: dict, is_left: bool, p: Params) -> bool:
    """Would the locus lie beyond the B contig end next to this flank alignment?"""
    # left flank on + strand: locus follows its end; on - strand the locus precedes its start
    toward_end = (h["strand"] == "+") == is_left
    if toward_end:
        return h["tlen"] - h["end"] <= p.edge_slop
    return h["start"] - 1 <= p.edge_slop


def _at_b_end(x: dict, p: Params) -> bool:
    return "tlen" in x and (x["start"] - 1 <= p.edge_slop or x["tlen"] - x["end"] <= p.edge_slop)


def classify_locus(ev: dict, p: Params) -> dict:
    """Decide state/subtype/reason for one locus x assembly B from its evidence dict.

    ev keys: mito (bool), repeat_or_lc (bool), a_frameshift (bool), a_len (int), nuc (list of placements),
             prot (list), site (assess_site output)."""
    site = ev["site"]
    nuc = [x for x in ev.get("nuc", []) if x["ident"] >= p.min_nuc_ident]
    prot = [x for x in ev.get("prot", []) if x["ident"] >= p.min_prot_ident and x["qcov"] >= p.min_prot_qcov]
    nuc_placed = [x for x in nuc if x["exon_cov"] >= p.min_exon_cov]
    nuc_partial = [x for x in nuc if p.degraded_min_cov <= x["exon_cov"] < p.min_exon_cov]
    if ev.get("mito"):
        return dict(state="not_assessable", subtype="", reason="mito_contig", synteny="", n_copies=0)

    def syntenic(x):
        """True = between both flanks; 'one' = adjacent to the single aligned flank; False = elsewhere;
        None = no flank evidence."""
        if site.get("site_status") in ("spanned", "n_gap_in_b_site"):
            lo, hi = site["site_start"], site["site_end"]
            return x["contig"] == site["site_contig"] and x["start"] <= hi + p.collinear_slop and x["end"] >= lo - p.collinear_slop
        ok = site.get("ok_flanks") or []
        if not ok:
            return None
        for h in ok:
            if x["contig"] == h["contig"] and x["start"] <= h["end"] + 1000 and x["end"] >= h["start"] - 1000:
                return "one"
        return False

    def syn_label(syn):
        if any(s is True for s in syn):
            return "syntenic"
        if any(s == "one" for s in syn):
            return "syntenic_one_flank"
        if all(s is None for s in syn):
            return "unknown"
        return "nonsyntenic"

    if nuc_placed or prot:
        best = nuc_placed[0] if nuc_placed else None
        n_copies = len([x for x in nuc_placed if x["exon_cov"] >= p.copy_rel * nuc_placed[0]["exon_cov"]]) if nuc_placed else \
            len(prot)
        synteny = syn_label([syntenic(x) for x in (nuc_placed or prot)])
        reason = {"syntenic": "placed_syntenic", "syntenic_one_flank": "placed_syntenic_one_flank",
                  "unknown": "placed_site_unassessed", "nonsyntenic": "placed_nonsyntenic"}[synteny]
        if not nuc_placed:
            reason = "placed_protein_only"
        if ev.get("repeat_or_lc") and synteny not in ("syntenic", "syntenic_one_flank"):
            # a repeat-like / low-complexity locus "placed" away from its own site only shows that the repeat
            # exists in B (semi-synthetic: all false presents on deleted loci were such cases)
            return dict(state="not_assessable", subtype="", reason="repeat_or_low_complexity_locus", synteny=synteny,
                        n_copies=n_copies)
        full_prot = [x for x in prot if x["qcov"] >= p.full_exon_cov]
        state = "present"
        if best is not None and best["exon_cov"] < p.full_exon_cov and not full_prot:
            if _at_b_end(best, p):
                reason = "partial_at_b_contig_end"     # the rest lies beyond a B contig end: assembly, not biology
            else:
                state, reason = "present_degraded", "partial_placement"
        elif not ev.get("a_frameshift") and prot and all(x["fs_stop"] > 0 for x in prot) and \
                (best is None or best["exon_cov"] < p.full_exon_cov or best["ident"] < p.identical_ident):
            # a near-identical full-length nucleotide copy shares any fs/stop with A (translation artefact)
            state, reason = "present_degraded", "b_copy_frameshift_or_stop"
        return dict(state=state, subtype="multi_copy" if n_copies >= 2 else "", reason=reason, synteny=synteny,
                    n_copies=n_copies)
    if nuc_partial and not ev.get("repeat_or_lc"):
        if any(_at_b_end(x, p) for x in nuc_partial):
            return dict(state="present", subtype="", reason="partial_at_b_contig_end", synteny=syn_label(
                [syntenic(x) for x in nuc_partial]), n_copies=1)
        synteny = syn_label([syntenic(x) for x in nuc_partial])
        return dict(state="present_degraded", subtype="", reason="partial_placement", synteny=synteny, n_copies=1)
    if ev.get("repeat_or_lc"):
        return dict(state="not_assessable", subtype="", reason="repeat_or_low_complexity_locus", synteny="", n_copies=0)
    st = site.get("site_status")
    if st != "spanned":
        return dict(state="not_assessable", subtype="", reason=st, synteny="", n_copies=0)
    if site["site_len"] < (1 - p.absent_frac) * ev["a_len"]:
        return dict(state="absent", subtype="", reason="clean_deletion", synteny="spanned", n_copies=0)
    return dict(state="not_assessable", subtype="", reason="site_spanned_sequence_divergent", synteny="spanned",
                n_copies=0)


# -------------------------------------------------------------------------------------- reciprocity

def loci_overlapping(loci_b: pd.DataFrame, contig: str, start: int, end: int) -> list[str]:
    s = loci_b[(loci_b.contig == contig) & (loci_b.start <= end) & (loci_b.end >= start)]
    return list(s.locus_id)


def reciprocal_links(corr_ab: pd.DataFrame, loci_a: pd.DataFrame, loci_b: pd.DataFrame,
                     best_ba: pd.DataFrame) -> pd.DataFrame:
    """Add locus_id_b / reciprocal / copy_relation to an A->B correspondence table.

    corr_ab: one row per A locus with best_nuc_* (or best_prot_*) placement columns.
    best_ba: best placement of every B locus in A (columns locus_id, contig, start, end, strand).
    A pair (a, b) is reciprocal when a's best placement overlaps b, b's best placement overlaps a and the
    relative orientation agrees (strand_a x placement strand == strand_b)."""
    la = loci_a.set_index("locus_id")
    lb = loci_b.set_index("locus_id")
    back = best_ba.set_index("locus_id") if not best_ba.empty else pd.DataFrame()
    ids_b, recip, n_b = [], [], []
    for r in corr_ab.itertuples(index=False):
        c, s, e, ps = r.best_contig_b, r.best_start_b, r.best_end_b, r.best_strand_b
        if not isinstance(c, str):
            ids_b.append(""); recip.append(False); n_b.append(0)
            continue
        hits = loci_overlapping(loci_b, c, int(s), int(e))
        ok = []
        for b in hits:
            if b not in back.index:
                continue
            bb = back.loc[b]
            a = la.loc[r.locus_id]
            back_ok = bb.contig == a.contig and bb.start <= a.end and bb.end >= a.start
            want = a.strand if ps == "+" else ("-" if a.strand == "+" else "+")
            if back_ok and lb.loc[b].strand == want:
                ok.append(b)
        ids_b.append(";".join(hits)); recip.append(bool(ok)); n_b.append(len(hits))
    out = corr_ab.copy()
    out["locus_id_b"], out["n_loci_b"], out["reciprocal"] = ids_b, n_b, recip
    # many:1 = several A loci point at the same B locus
    cnt = {}
    for v in ids_b:
        for b in filter(None, v.split(";")):
            cnt[b] = cnt.get(b, 0) + 1
    rel = []
    for v, n in zip(ids_b, n_b):
        if not v:
            rel.append("")
            continue
        many_a = any(cnt[b] > 1 for b in v.split(";"))
        rel.append({(False, False): "1:1", (False, True): "many:1", (True, False): "1:many",
                    (True, True): "many:many"}[(n > 1, many_a)])
    out["copy_relation"] = rel
    has_place = out.best_contig_b.apply(lambda x: isinstance(x, str))
    pres = out.state.str.startswith("present")
    sub = out.subtype.copy()
    sub[pres & out.reciprocal & (sub != "multi_copy")] = "reciprocal"
    sub[pres & ~out.reciprocal & (out.n_loci_b > 0) & (sub != "multi_copy")] = "locus_in_B_not_reciprocal"
    sub[pres & (out.n_loci_b == 0) & has_place & (sub != "multi_copy")] = "sequence_only_no_locus_in_B"
    out["subtype"] = sub
    return out


# -------------------------------------------------------------------------------------- tools

def tool(name: str, env: str) -> str:
    exe = os.environ.get(env) or name
    if shutil.which(exe) is None:
        raise SystemExit(f"{name} not found (set {env} or put it on PATH)")
    return exe


def run(cmd, out_path, log):
    with open(out_path, "w") as fo, open(log, "a") as fl:
        fl.write(" ".join(map(str, cmd)) + "\n")
        subprocess.run(list(map(str, cmd)), stdout=fo, stderr=fl, check=True)


def minimap2_map(target, queries_fa, out_paf, log, preset="asm10", extra=()):
    mm = tool("minimap2", "MINIMAP2_BIN")
    run([mm, "-t", "1", "-x", preset, "-c", "--secondary=yes", "-N", "20", "-p", "0.5", "-s", "80", *extra,
         target, queries_fa], out_paf, log)


def miniprot_map(target, prot_fa, out_paf, log):
    mp = tool("miniprot", "MINIPROT_BIN")
    run([mp, "-t", "1", "-N", "10", "-p", "0.5", "--outs=0.3", target, prot_fa], out_paf, log)


# -------------------------------------------------------------------------------------- driver

def correspond(loci_a: pd.DataFrame, genome_a: dict, genome_b_path: str, workdir: Path, name_a: str, name_b: str,
               p: Params, protein_a: str | None = None, target_b_nuc: str | None = None,
               target_b_prot: str | None = None, gaps_b: dict | None = None, preset: str = "asm10",
               log: Path | None = None) -> pd.DataFrame:
    workdir.mkdir(parents=True, exist_ok=True)
    log = log or workdir / f"{name_a}__vs__{name_b}.log"
    recs, info = build_queries(loci_a, genome_a, p)
    qfa = workdir / f"{name_a}__vs__{name_b}.queries.fa"
    write_fasta(recs, qfa)
    paf = workdir / f"{name_a}__vs__{name_b}.nuc.paf"
    minimap2_map(target_b_nuc or genome_b_path, qfa, paf, log, preset=preset)
    aln = parse_paf(paf)
    aln["locus_id"] = aln.qname.str.rsplit("|", n=1).str[0]
    aln["part"] = aln.qname.str.rsplit("|", n=1).str[1]
    prot_aln = pd.DataFrame(columns=PAF_COLS + ["AS", "tp", "fs", "st"])
    if protein_a:
        ids = set(loci_a.locus_id)
        pr = [(n, s) for n, s in read_fasta(protein_a).items() if n in ids and len(s.replace("X", "").replace("*", "")) >= 30]
        pfa = workdir / f"{name_a}__vs__{name_b}.prot.faa"
        write_fasta(pr, pfa)
        ppaf = workdir / f"{name_a}__vs__{name_b}.prot.paf"
        miniprot_map(target_b_prot or genome_b_path, pfa, ppaf, log)
        prot_aln = parse_paf(ppaf)
    if gaps_b is None:
        gaps_b = {c: n_gaps(s) for c, s in read_fasta(genome_b_path).items()}
    by = {k: g for k, g in aln.groupby(["locus_id", "part"])}
    pby = {k: g for k, g in prot_aln.groupby("qname")} if not prot_aln.empty else {}
    empty = aln.iloc[0:0]
    rows = []
    for r in loci_a.itertuples(index=False):
        inf = info[r.locus_id]
        segs = parse_segments(getattr(r, "segments", "")) or [(int(r.start), int(r.end))]
        exq = exon_query_intervals(segs, int(r.start))
        nuc = place_nucleotide(by.get((r.locus_id, "fp"), empty), exq, p)
        prot = place_protein(pby[r.locus_id]) if r.locus_id in pby else []
        L = flank_hit(by.get((r.locus_id, "L"), empty), p) if inf.get("a_left_avail", 0) >= p.min_flank else None
        R = flank_hit(by.get((r.locus_id, "R"), empty), p) if inf.get("a_right_avail", 0) >= p.min_flank else None
        site = assess_site(L, R, int(r.end) - int(r.start) + 1, gaps_b, p)
        ev = dict(mito=bool(getattr(r, "mito_contig", False)),
                  repeat_or_lc=bool(getattr(r, "repeat_like", False)) or bool(getattr(r, "low_complexity", False)),
                  a_frameshift=bool(getattr(r, "frame_shift_or_stop", False)),
                  a_len=int(r.end) - int(r.start) + 1, nuc=nuc, prot=prot, site=site)
        c = classify_locus(ev, p)
        bn = next((x for x in nuc if x["ident"] >= p.min_nuc_ident), nuc[0] if nuc else None)
        bp = prot[0] if prot else None
        best = bn if (bn and bn["exon_cov"] >= p.degraded_min_cov) else (bp if bp and bp["ident"] >= p.min_prot_ident else None)
        row = dict(locus_id=r.locus_id, assembly_a=name_a, assembly_b=name_b, contig=r.contig, start=int(r.start),
                   end=int(r.end), strand=r.strand, length_nt=int(r.end) - int(r.start) + 1, exonic_nt=tot_bp(segs),
                   a_left_avail=inf.get("a_left_avail"), a_right_avail=inf.get("a_right_avail"),
                   **c,
                   n_nuc_placements=len([x for x in nuc if x["exon_cov"] >= p.min_exon_cov and x["ident"] >= p.min_nuc_ident]),
                   nuc_contig=bn["contig"] if bn else None, nuc_start=bn["start"] if bn else np.nan,
                   nuc_end=bn["end"] if bn else np.nan, nuc_strand=bn["strand"] if bn else None,
                   nuc_exon_cov=bn["exon_cov"] if bn else 0.0, nuc_ident=bn["ident"] if bn else np.nan,
                   n_prot_placements=len([x for x in prot if x["ident"] >= p.min_prot_ident and x["qcov"] >= p.min_prot_qcov]),
                   prot_contig=bp["contig"] if bp else None, prot_start=bp["start"] if bp else np.nan,
                   prot_end=bp["end"] if bp else np.nan, prot_qcov=bp["qcov"] if bp else 0.0,
                   prot_ident=bp["ident"] if bp else np.nan, prot_fs_stop=bp["fs_stop"] if bp else np.nan,
                   best_contig_b=best["contig"] if best else None, best_start_b=best["start"] if best else np.nan,
                   best_end_b=best["end"] if best else np.nan, best_strand_b=best["strand"] if best else None)
        for side, h in (("L", L), ("R", R)):
            h = h or dict(status="no_flank_in_A")
            row.update({f"flank{side}_status": h["status"], f"flank{side}_contig": h.get("contig"),
                        f"flank{side}_start": h.get("start", np.nan), f"flank{side}_end": h.get("end", np.nan),
                        f"flank{side}_strand": h.get("strand"), f"flank{side}_qcov": h.get("qcov", np.nan),
                        f"flank{side}_ident": h.get("ident", np.nan), f"flank{side}_n_equiv": h.get("n_equiv", 0)})
        row.update(site_status=site["site_status"], site_contig=site["site_contig"], site_start=site["site_start"],
                   site_end=site["site_end"], site_len_b=site["site_len"], site_n_bp=site["site_n_bp"])
        row["len_ratio_b_over_a"] = round(site["site_len"] / row["length_nt"], 4) if site["site_len"] == site["site_len"] else np.nan
        rows.append(row)
    out = pd.DataFrame(rows)
    out["subtype"] = np.where(out.state.str.startswith("present") & (out.subtype == ""), "sequence_only_no_locus_table",
                              out.subtype)
    out["locus_id_b"], out["n_loci_b"], out["reciprocal"], out["copy_relation"] = "", 0, False, ""
    return out


PASS = ["clean", "high_confidence", "adhesome_set", "family", "domain_family", "annotation_status", "repeat_like",
        "low_complexity", "self_only", "partial_at_contig_edge", "frame_shift_or_stop", "mito_contig"]


def best_placements_back(loci_b, genome_b, genome_a_target, workdir, name_b, name_a, p, preset):
    """nucleotide-only best placement of each B locus in A (for reciprocity)."""
    recs, info = build_queries(loci_b, genome_b, Params(**{**asdict(p), "min_flank": 10 ** 12}))
    qfa = workdir / f"{name_b}__to__{name_a}.fp.fa"
    write_fasta(recs, qfa)
    paf = workdir / f"{name_b}__to__{name_a}.nuc.paf"
    minimap2_map(genome_a_target, qfa, paf, workdir / f"{name_b}__to__{name_a}.log", preset=preset)
    aln = parse_paf(paf)
    if aln.empty:
        return pd.DataFrame(columns=["locus_id", "contig", "start", "end", "strand"])
    aln["locus_id"] = aln.qname.str.rsplit("|", n=1).str[0]
    rows = []
    lb = loci_b.set_index("locus_id")
    for lid, g in aln.groupby("locus_id"):
        r = lb.loc[lid]
        segs = parse_segments(r.get("segments", "")) or [(int(r.start), int(r.end))]
        pl = [x for x in place_nucleotide(g, exon_query_intervals(segs, int(r.start)), p) if x["ident"] >= p.min_nuc_ident]
        if pl and pl[0]["exon_cov"] >= p.min_exon_cov:
            rows.append(dict(locus_id=lid, contig=pl[0]["contig"], start=pl[0]["start"], end=pl[0]["end"],
                             strand=pl[0]["strand"]))
    return pd.DataFrame(rows, columns=["locus_id", "contig", "start", "end", "strand"])


def summarise(corr: pd.DataFrame, pilot: set | None = None, family_col: str = "family") -> pd.DataFrame:
    """state x reason counts for subsets all / clean / high_confidence / adhesome_set / each family, split by region."""
    c = corr.copy()
    c["region"] = np.where(c.contig.isin(pilot or set()), "pilot", "rest")
    subsets = {"all": np.ones(len(c), bool)}
    for col in ("clean", "high_confidence", "adhesome_set"):
        if col in c:
            subsets[col] = c[col].fillna(False).astype(bool).values
    rows = []
    for region in ("all", "pilot", "rest"):
        rm = np.ones(len(c), bool) if region == "all" else (c.region == region).values
        sets = dict(subsets)
        if family_col in c:
            for f in sorted(c[family_col].dropna().unique()):
                sets[f"family:{f}"] = (c[family_col] == f).values
        for sname, m in sets.items():
            sub = c[m & rm]
            n = len(sub)
            if n == 0:
                continue
            for (st, rs), k in sub.groupby(["state", "reason"]).size().items():
                rows.append(dict(region=region, subset=sname, n_loci=n, state=st, reason=rs, n=int(k),
                                 frac=round(k / n, 4)))
            for st, k in sub.state.value_counts().items():
                rows.append(dict(region=region, subset=sname, n_loci=n, state=st, reason="ALL", n=int(k),
                                 frac=round(k / n, 4)))
    return pd.DataFrame(rows)


def presence_matrix(tables: list[pd.DataFrame]) -> pd.DataFrame:
    """wide matrix: one row per A locus, state__<B>, reason__<B>, subtype__<B>, locus_id__<B>."""
    out = None
    for t in tables:
        b = t.assembly_b.iloc[0]
        w = t[["locus_id", "state", "reason", "subtype", "locus_id_b"]].rename(columns={
            "state": f"state__{b}", "reason": f"reason__{b}", "subtype": f"subtype__{b}", "locus_id_b": f"locus_id__{b}"})
        out = w if out is None else out.merge(w, on="locus_id", how="outer")
    sc = [c for c in out.columns if c.startswith("state__")]
    out["n_present"] = out[sc].apply(lambda r: sum(str(v).startswith("present") for v in r), axis=1)
    out["n_absent"] = (out[sc] == "absent").sum(axis=1)
    out["n_not_assessable"] = (out[sc] == "not_assessable").sum(axis=1)
    return out


def edge_table(loci: pd.DataFrame, contig_len: dict) -> pd.DataFrame:
    d = loci[["locus_id", "contig", "start", "end"]].copy()
    d["contig_len"] = d.contig.map(contig_len)
    d["dist_left"] = d.start - 1
    d["dist_right"] = d.contig_len - d.end
    d["dist_end_min"] = d[["dist_left", "dist_right"]].min(axis=1)
    return d


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sp = ap.add_subparsers(dest="cmd", required=True)
    a = sp.add_parser("place")
    a.add_argument("--loci-a", required=True); a.add_argument("--genome-a", required=True)
    a.add_argument("--genome-b", required=True); a.add_argument("--name-a", required=True)
    a.add_argument("--name-b", required=True); a.add_argument("--outdir", required=True)
    a.add_argument("--protein-a", help="translated loci of A (locus_protein.faa) for the miniprot level")
    a.add_argument("--index-b", help="prebuilt minimap2 index of B (.mmi, same preset)")
    a.add_argument("--miniprot-index-b", help="prebuilt miniprot index of B (.mpi)")
    a.add_argument("--loci-b", help="loci table of B -> reciprocal mode (also needs --genome-a placements)")
    a.add_argument("--index-a", help="prebuilt minimap2 index of A for the B->A back-placement")
    a.add_argument("--ids", help="file with A locus_ids to restrict to"); a.add_argument("--preset", default="asm10")
    a.add_argument("--pilot-contigs"); a.add_argument("--summary-out")
    for k, v in asdict(Params()).items():
        a.add_argument(f"--{k.replace('_', '-')}", type=type(v), default=v)
    m = sp.add_parser("matrix")
    m.add_argument("--tables", nargs="+", required=True); m.add_argument("--out", required=True)
    e = sp.add_parser("edges")
    e.add_argument("--loci-a", required=True); e.add_argument("--genome-a", required=True)
    e.add_argument("--out", required=True)
    args = ap.parse_args(argv)

    if args.cmd == "matrix":
        presence_matrix([pd.read_csv(t, sep="\t") for t in args.tables]).to_csv(args.out, sep="\t", index=False)
        return
    if args.cmd == "edges":
        loci = pd.read_csv(args.loci_a, sep="\t")
        cl = {k: len(v) for k, v in read_fasta(args.genome_a).items()}
        d = edge_table(loci, cl)
        rows = []
        for cut in (2000, 5000, 10000):
            for sname, msk in (("all", np.ones(len(loci), bool)), ("clean", loci.get("clean", pd.Series(True, index=loci.index)).astype(bool).values),
                               ("high_confidence", loci.get("high_confidence", pd.Series(True, index=loci.index)).astype(bool).values)):
                dd = d[msk]
                rows.append(dict(subset=sname, n_loci=len(dd), within_nt=cut, n_within=int((dd.dist_end_min < cut).sum()),
                                 frac=round(float((dd.dist_end_min < cut).mean()), 4),
                                 n_contig_shorter_than_locus_plus_2x=int((dd.contig_len < (dd.end - dd.start + 1) + 2 * cut).sum())))
        pd.DataFrame(rows).to_csv(args.out, sep="\t", index=False)
        print(pd.DataFrame(rows).to_string(index=False))
        return

    p = Params(**{k: getattr(args, k) for k in asdict(Params())})
    loci = pd.read_csv(args.loci_a, sep="\t")
    if args.ids:
        keep = set(Path(args.ids).read_text().split())
        loci = loci[loci.locus_id.isin(keep)].copy()
    out = Path(args.outdir)
    out.mkdir(parents=True, exist_ok=True)
    ga = read_fasta(args.genome_a)
    gb = read_fasta(args.genome_b)
    gaps_b = {c: n_gaps(s) for c, s in gb.items()}
    corr = correspond(loci, ga, args.genome_b, out, args.name_a, args.name_b, p, protein_a=args.protein_a,
                      target_b_nuc=args.index_b, target_b_prot=args.miniprot_index_b, gaps_b=gaps_b, preset=args.preset)
    if args.loci_b:
        lb = pd.read_csv(args.loci_b, sep="\t")
        back = best_placements_back(lb, gb, args.index_a or args.genome_a, out, args.name_b, args.name_a, p, args.preset)
        corr = reciprocal_links(corr, loci, lb, back)
    for c in PASS:
        if c in loci.columns:
            corr[c] = corr.locus_id.map(loci.set_index("locus_id")[c])
    pilot = set(Path(args.pilot_contigs).read_text().split()) if args.pilot_contigs else set()
    corr["region"] = np.where(corr.contig.isin(pilot), "pilot", "rest")
    fn = out / f"{args.name_a}__vs__{args.name_b}.locus_correspondence.tsv"
    corr.to_csv(fn, sep="\t", index=False)
    s = summarise(corr, pilot)
    s.to_csv(args.summary_out or out / f"{args.name_a}__vs__{args.name_b}.summary.tsv", sep="\t", index=False)
    print(fn)
    print(corr.groupby(["state", "reason"]).size().to_string())


if __name__ == "__main__":
    main()
