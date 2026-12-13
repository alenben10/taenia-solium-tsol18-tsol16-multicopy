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
    # round 2: whole-assembly alignment (WGA) required for `absent`
    "wga_not_spanning": "flank rule says clean deletion, but the whole-assembly alignment does not span the site "
                        "with the locus deleted (state other than wga_spanned_deletion)",
    "wga_site_discordant": "flank rule and whole-assembly alignment both say deletion, but at different B sites",
}

# Whole-assembly alignment (WGA) site states (round 2; CROSS_ASSEMBLY.md "Round 2").  Window W = the A locus
# footprint F = [start, end] plus --wga-flank bp on each side; WL / WR = the two flank windows.  Only primary
# alignments (PAF tp:A:P / tp:A:I) are used for spanning; a window is "covered" by an alignment when >= --wga-min-flank-frac
# of its bases are aligned (CIGAR M/=/X) in that alignment.  Evaluated in this order:
WGA_STATES = {
    "wga_not_run": "no whole-assembly alignment given",
    "wga_n_gap_in_site": "W spanned (one chain or two collinear chains) but the B interval contains an N-gap",
    "wga_spanned_contiguous": "ONE primary chain covers WL and WR on one B contig and aligns >= --wga-locus-frac of F",
    "wga_spanned_deletion": "WL and WR collinear on one B contig (one chain, or two chains <= F + max-site-extra apart), "
                            "< --wga-locus-frac of F aligned, B interval between them < (1 - absent-frac) x |F|, no N",
    "wga_spanned_two_chains": "WL and WR covered by two collinear chains on one B contig; >= --wga-locus-frac of F aligned",
    "wga_flanks_collinear_site_unaligned": "WL and WR collinear, F not aligned, but the B interval is not shorter "
                                           "(replacement / unalignable insertion, not a deletion)",
    "wga_flanks_discordant": "WL and WR covered by chains on different B contigs / strands / not collinear",
    "wga_multi": "not spanned; F aligned (>= 0.8) by >= 2 alignments (primary or secondary) = several equivalent B copies",
    "wga_a_flank_short": "not spanned; the A locus lies < --wga-flank from an A contig end (W cannot be built; "
                         "wga_locus_aligned_frac still tells whether F itself aligned)",
    "wga_locus_aligned_partial": "not spanned; >= degraded-min-cov of F aligned by primary chains (a chain ends inside "
                                 "W, e.g. at a B contig end or a break in the alignment)",
    "wga_flank_only_one_side": "not spanned; F not aligned; only one of WL / WR covered",
    "wga_unaligned": "no primary chain covers WL, WR or F",
}
WGA_PRESENT_STATES = ("wga_spanned_contiguous", "wga_spanned_two_chains")
WGA_ABSENT_STATE = "wga_spanned_deletion"
CROSSASM_MODE = "reciprocal_wga_r2"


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
    wga_flank: int = 1000          # round 2: WGA window = footprint +- this
    wga_min_flank_frac: float = 0.8  # a WGA flank window is covered if >= this fraction is aligned by one chain
    wga_locus_frac: float = 0.5    # >= this fraction of the footprint aligned -> locus aligned in the WGA
    wga_copy_frac: float = 0.8     # an alignment covering >= this fraction of the footprint counts as a WGA copy
    wga_site_tol: int = 2000       # WGA site and flank-rule site must agree within this (bp) for `absent`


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
        wga = ev.get("wga")
        if wga is not None:
            # round 2 (R1-29): `absent` also needs a contiguous whole-assembly alignment spanning the site with the
            # locus deleted; otherwise the flank evidence alone is not enough -> not_assessable
            wst = wga if isinstance(wga, str) else wga.get("wga_state")
            if wst != WGA_ABSENT_STATE:
                return dict(state="not_assessable", subtype="", reason="wga_not_spanning", synteny="spanned",
                            n_copies=0, reason_pre_wga="clean_deletion")
            if isinstance(wga, dict) and wga.get("wga_contig") is not None and (
                    wga["wga_contig"] != site["site_contig"]
                    or abs(wga["wga_site_start"] - site["site_start"]) > p.wga_site_tol
                    or abs(wga["wga_site_end"] - site["site_end"]) > p.wga_site_tol):
                return dict(state="not_assessable", subtype="", reason="wga_site_discordant", synteny="spanned",
                            n_copies=0, reason_pre_wga="clean_deletion")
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


# -------------------------------------------------------------------------------------- whole-assembly alignment

_CG = re.compile(r"(\d+)([MIDNSHP=X])")


class WgaRec:
    """One PAF record of a whole-assembly alignment (query = assembly A, target = assembly B) with its CIGAR.

    Coordinates as in PAF: 0-based half-open.  For a '-' record the CIGAR walks the target forwards and the query
    backwards from qe - 1 (minimap2 convention)."""
    __slots__ = ("qname", "qlen", "qs", "qe", "strand", "tname", "tlen", "ts", "te", "tp", "cg", "_bl")

    def __init__(self, qname, qlen, qs, qe, strand, tname, tlen, ts, te, tp="P", cg=""):
        self.qname, self.qlen, self.qs, self.qe, self.strand = qname, int(qlen), int(qs), int(qe), strand
        self.tname, self.tlen, self.ts, self.te, self.tp, self.cg = tname, int(tlen), int(ts), int(te), tp, cg
        self._bl = None

    @property
    def primary(self) -> bool:
        return self.tp in ("P", "I")

    def blocks(self):
        """aligned (M/=/X) blocks as arrays (query offset along the CIGAR walk, target offset, length)."""
        if self._bl is None:
            if not self.cg:   # no CIGAR (PAF without -c): treat the record as one gap-free block
                n = min(self.qe - self.qs, self.te - self.ts)
                self._bl = (np.array([0]), np.array([0]), np.array([n]))
            else:
                qo = to = 0
                Q, T, L = [], [], []
                for n, op in _CG.findall(self.cg):
                    n = int(n)
                    if op in "M=X":
                        Q.append(qo); T.append(to); L.append(n); qo += n; to += n
                    elif op == "I":
                        qo += n
                    elif op in "DN":
                        to += n
                self._bl = (np.array(Q, dtype=np.int64), np.array(T, dtype=np.int64), np.array(L, dtype=np.int64))
        return self._bl

    def _walk(self, lo, hi):
        return (lo - self.qs, hi - self.qs) if self.strand == "+" else (self.qe - hi, self.qe - lo)

    def aligned(self, lo: int, hi: int) -> int:
        """number of query bases of [lo, hi) (0-based, forward query coordinates) aligned (M) in this record."""
        lo, hi = max(lo, self.qs), min(hi, self.qe)
        if hi <= lo:
            return 0
        a, b = self._walk(lo, hi)
        Q, _, L = self.blocks()
        ov = np.minimum(Q + L, b) - np.maximum(Q, a)
        return int(ov[ov > 0].sum())

    def project(self, q: int) -> int:
        """0-based target position of query base q (forward query coordinate; clipped to the record).  A base inside
        an insertion maps to the last aligned target base before it (in CIGAR-walk order)."""
        q = min(max(q, self.qs), self.qe - 1)
        o = q - self.qs if self.strand == "+" else self.qe - 1 - q
        Q, T, L = self.blocks()
        i = int(np.searchsorted(Q, o, side="right")) - 1
        if i < 0:
            return self.ts
        if o < Q[i] + L[i]:
            return int(self.ts + T[i] + (o - Q[i]))
        return int(self.ts + T[i] + L[i] - 1)


def read_wga_paf(path: str | Path, contigs: set | None = None) -> dict[str, list[WgaRec]]:
    """PAF (plain or .gz) -> {A contig: [WgaRec, ...]} (all records, primary and secondary)."""
    op = gzip.open if str(path).endswith(".gz") else open
    out: dict[str, list[WgaRec]] = {}
    with op(path, "rt") as fh:
        for ln in fh:
            f = ln.rstrip("\n").split("\t")
            if len(f) < 12 or (contigs is not None and f[0] not in contigs):
                continue
            tags = {t[:2]: t[5:] for t in f[12:] if len(t) > 5 and t[2] == ":"}
            out.setdefault(f[0], []).append(WgaRec(f[0], f[1], f[2], f[3], f[4], f[5], f[6], f[7], f[8],
                                                   tags.get("tp", "P"), tags.get("cg", "")))
    return out


def wga_records_from_lines(lines) -> dict[str, list[WgaRec]]:
    """same as read_wga_paf for in-memory PAF lines (tests)."""
    out: dict[str, list[WgaRec]] = {}
    for ln in lines:
        f = ln.rstrip("\n").split("\t")
        if len(f) < 12:
            continue
        tags = {t[:2]: t[5:] for t in f[12:] if len(t) > 5 and t[2] == ":"}
        out.setdefault(f[0], []).append(WgaRec(f[0], f[1], f[2], f[3], f[4], f[5], f[6], f[7], f[8],
                                               tags.get("tp", "P"), tags.get("cg", "")))
    return out


def wga_site_state(recs: list[WgaRec], start: int, end: int, contig_len: int, gaps_b: dict, p: Params) -> dict:
    """WGA state of the A locus [start, end] (1-based inclusive) on an A contig of length contig_len, from the
    whole-assembly alignment records of that contig.  See WGA_STATES for the definitions and their order."""
    W = p.wga_flank
    F0 = (start - 1, end)                       # 0-based half-open footprint
    WL, WR = (start - 1 - W, start - 1), (end, end + W)
    flen = end - start + 1
    need = p.wga_min_flank_frac * W
    a_short = start - 1 < W or contig_len - end < W
    out = dict(wga_state="wga_unaligned", wga_contig=None, wga_strand=None, wga_site_start=np.nan,
               wga_site_end=np.nan, wga_site_len_b=np.nan, wga_site_n_bp=np.nan, wga_locus_aligned_frac=0.0,
               wga_n_copies=0, wga_n_chains=0)
    near = [r for r in recs if r.qe > WL[0] and r.qs < WR[1]]
    prim = [r for r in near if r.primary]
    out["wga_n_copies"] = sum(1 for r in near if r.aligned(*F0) >= p.wga_copy_frac * flen)
    lf_union = min(1.0, sum(r.aligned(*F0) for r in prim) / flen)
    out["wga_locus_aligned_frac"] = round(lf_union, 4)

    def finish(state, rl, rr, tl, tr, w_lo, w_hi, lf, n_chains):
        """tl / tr: 0-based B positions of the last base of WL and the first base of WR."""
        lo, hi = sorted((tl, tr))
        gap = hi - lo - 1
        site_len = max(0, gap)
        wlo, whi = sorted((w_lo, w_hi))
        nbp = overlap_bp([(wlo + 1, whi + 1)], gaps_b.get(rl.tname, []))
        out.update(wga_contig=rl.tname, wga_strand=rl.strand, wga_site_start=lo + 2, wga_site_end=hi,
                   wga_site_len_b=site_len, wga_site_n_bp=nbp, wga_locus_aligned_frac=round(min(1.0, lf), 4),
                   wga_n_chains=n_chains)
        if nbp > 0:
            out["wga_state"] = "wga_n_gap_in_site"
        elif lf >= p.wga_locus_frac:
            out["wga_state"] = state
        elif site_len < (1 - p.absent_frac) * flen:
            out["wga_state"] = "wga_spanned_deletion"
        else:
            out["wga_state"] = "wga_flanks_collinear_site_unaligned"
        return out

    Ls = Rs = []
    if not a_short:
        both = [r for r in prim if r.aligned(*WL) >= need and r.aligned(*WR) >= need]
        if both:
            r = max(both, key=lambda x: (x.aligned(*F0), x.aligned(*WL) + x.aligned(*WR)))
            return finish("wga_spanned_contiguous", r, r, r.project(start - 2), r.project(end),
                          r.project(WL[0]), r.project(WR[1] - 1), r.aligned(*F0) / flen, 1)
        Ls = [r for r in prim if r.aligned(*WL) >= need]
        Rs = [r for r in prim if r.aligned(*WR) >= need]
        if Ls and Rs:
            rl = max(Ls, key=lambda x: x.aligned(*WL))
            rr = max(Rs, key=lambda x: x.aligned(*WR))
            tl, tr = rl.project(start - 2), rr.project(end)
            gap = (tr - tl - 1) if rl.strand == "+" else (tl - tr - 1)
            if rl.tname != rr.tname or rl.strand != rr.strand or gap < -p.collinear_slop or \
                    gap > flen + p.max_site_extra:
                out.update(wga_state="wga_flanks_discordant", wga_contig=rl.tname, wga_strand=rl.strand, wga_n_chains=2)
                return out
            return finish("wga_spanned_two_chains", rl, rr, tl, tr, rl.project(WL[0]), rr.project(WR[1] - 1),
                          (rl.aligned(*F0) + rr.aligned(*F0)) / flen, 2)
    best = max(prim, key=lambda x: x.aligned(*F0)) if prim else None
    if best is not None and best.aligned(*F0) > 0:
        out.update(wga_contig=best.tname, wga_strand=best.strand)
    if out["wga_n_copies"] >= 2:
        out["wga_state"] = "wga_multi"
    elif a_short:
        out["wga_state"] = "wga_a_flank_short"
    elif lf_union >= p.degraded_min_cov:
        out["wga_state"] = "wga_locus_aligned_partial"
    elif Ls or Rs:
        r = (Ls or Rs)[0]
        out.update(wga_state="wga_flank_only_one_side", wga_contig=r.tname, wga_strand=r.strand)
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
               log: Path | None = None, wga: dict | None = None, wga_sens: dict | None = None) -> pd.DataFrame:
    """wga / wga_sens: {A contig: [WgaRec]} of the whole-assembly alignment A -> B (decision: wga, e.g. asm5;
    sensitivity: wga_sens, e.g. asm10).  Without wga the round-1 decision is used (wga_state = wga_not_run)."""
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
        c0 = classify_locus(ev, p)                                   # flank / placement evidence only (round 1)
        clen_a = inf.get("contig_len_a", 0)
        w5 = wga_site_state(wga.get(r.contig, []), int(r.start), int(r.end), clen_a, gaps_b, p) if wga is not None \
            else dict(wga_state="wga_not_run")
        w10 = wga_site_state(wga_sens.get(r.contig, []), int(r.start), int(r.end), clen_a, gaps_b, p) \
            if wga_sens is not None else None
        c = classify_locus({**ev, "wga": w5}, p) if wga is not None else c0
        c10 = classify_locus({**ev, "wga": w10}, p) if w10 is not None else None
        c.pop("reason_pre_wga", None)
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
        row.update(state_flank_rule=c0["state"], reason_flank_rule=c0["reason"])
        for k in ("wga_state", "wga_contig", "wga_strand", "wga_site_start", "wga_site_end", "wga_site_len_b",
                  "wga_site_n_bp", "wga_locus_aligned_frac", "wga_n_copies", "wga_n_chains"):
            row[k] = w5.get(k, np.nan if k not in ("wga_state",) else "wga_not_run")
        row["wga_asm10_state"] = w10["wga_state"] if w10 is not None else "wga_not_run"
        row["state_if_wga_asm10"] = c10["state"] if c10 is not None else ""
        row["reason_if_wga_asm10"] = c10["reason"] if c10 is not None else ""
        rows.append(row)
    out = pd.DataFrame(rows)
    out["subtype"] = np.where(out.state.str.startswith("present") & (out.subtype == ""), "sequence_only_no_locus_table",
                              out.subtype)
    out["locus_id_b"], out["n_loci_b"], out["reciprocal"], out["copy_relation"] = "", 0, False, ""
    return out


PASS = ["clean", "high_confidence", "domain_confirmed", "domain_confirmed_set", "family_locus", "locus_rule_id",
        "annotation_status", "repeat_like", "low_complexity", "self_only", "partial_at_contig_edge",
        "frame_shift_or_stop", "mito_contig",
        # round-1 columns, passed through only when the loci table still has them
        "adhesome_set", "family", "domain_family"]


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


SUBSETS = ("clean", "high_confidence", "domain_confirmed_set", "adhesome_set")


def summarise(corr: pd.DataFrame, pilot: set | None = None, family_col: str | None = None,
              subsets: tuple = SUBSETS) -> pd.DataFrame:
    """state x reason counts for subsets all + `subsets` (boolean columns present in corr), split by region
    (all / pilot / rest; only `all` when no pilot contigs are given).  Per-family subsets only with family_col
    (round 2: off for anything that goes to results/ -- the paper reports no per-family locus counts)."""
    c = corr.copy()
    c["region"] = np.where(c.contig.isin(pilot or set()), "pilot", "rest")
    sets0 = {"all": np.ones(len(c), bool)}
    for col in subsets:
        if col in c:
            sets0[col] = _as_bool(c[col]).values
    rows = []
    for region in (("all", "pilot", "rest") if pilot else ("all",)):
        rm = np.ones(len(c), bool) if region == "all" else (c.region == region).values
        sets = dict(sets0)
        if family_col and family_col in c:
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


def _as_bool(s: pd.Series) -> pd.Series:
    if s.dtype == bool:
        return s
    return s.map(lambda v: str(v).strip().lower() in ("true", "1", "yes")).astype(bool)


def wga_concordance(corr: pd.DataFrame, subsets: tuple = SUBSETS) -> pd.DataFrame:
    """placement/flank state (final) x WGA state, per subset: concordance of the two lines of evidence."""
    rows = []
    sets = {"all": np.ones(len(corr), bool)}
    for col in subsets:
        if col in corr:
            sets[col] = _as_bool(corr[col]).values
    for sname, m in sets.items():
        sub = corr[m]
        n = len(sub)
        if n == 0:
            continue
        for (st, ws), k in sub.groupby(["state", "wga_state"]).size().items():
            agree = ("concordant" if (st.startswith("present") and ws in WGA_PRESENT_STATES) or
                     (st == "absent" and ws == WGA_ABSENT_STATE) else
                     "discordant" if (st.startswith("present") and ws == WGA_ABSENT_STATE) or
                     (st == "absent" and ws in WGA_PRESENT_STATES) else "uninformative")
            rows.append(dict(subset=sname, n_loci=n, state=st, wga_state=ws, n=int(k), frac=round(k / n, 4),
                             evidence=agree))
    return pd.DataFrame(rows)


MATRIX_BASE = ["locus_id", "contig", "start", "end", "strand", "high_confidence", "domain_confirmed_set",
               "family_locus", "locus_rule_id"]


def presence_matrix(tables: list[pd.DataFrame], loci_a: pd.DataFrame | None = None,
                    mode: str | None = None) -> pd.DataFrame:
    """wide matrix: one row per A locus; per B: state__, reason__, subtype__, reciprocal__, locus_id__, wga__ (when
    the tables have them); n_present (= present + present_degraded, as in round 1), n_present_degraded (subset of
    n_present), n_absent, n_not_assessable.  With loci_a the A columns MATRIX_BASE (+ crossasm_mode) come first."""
    out = None
    for t in tables:
        b = t.assembly_b.iloc[0]
        ren = {"state": f"state__{b}", "reason": f"reason__{b}", "subtype": f"subtype__{b}",
               "reciprocal": f"reciprocal__{b}", "locus_id_b": f"locus_id__{b}", "wga_state": f"wga__{b}"}
        keep = [k for k in ren if k in t.columns]
        w = t[["locus_id"] + keep].rename(columns=ren)
        if f"reciprocal__{b}" in w:
            w[f"reciprocal__{b}"] = _as_bool(w[f"reciprocal__{b}"])
        out = w if out is None else out.merge(w, on="locus_id", how="outer")
    if loci_a is not None:
        base = loci_a[[c for c in MATRIX_BASE if c in loci_a.columns]].copy()
        if mode:
            base["crossasm_mode"] = mode
        out = base.merge(out, on="locus_id", how="left")
    sc = [c for c in out.columns if c.startswith("state__")]
    out["n_present"] = out[sc].apply(lambda r: sum(str(v).startswith("present") for v in r), axis=1)
    out["n_present_degraded"] = (out[sc] == "present_degraded").sum(axis=1)
    out["n_absent"] = (out[sc] == "absent").sum(axis=1)
    out["n_not_assessable"] = (out[sc] == "not_assessable").sum(axis=1)
    return out


def cp_upper(k: int, n: int, conf: float = 0.95) -> float:
    """exact one-sided Clopper-Pearson upper confidence bound for k events in n trials (k = 0: 1 - (1-conf)^(1/n))."""
    if n <= 0:
        return float("nan")
    if k <= 0:
        return 1.0 - (1.0 - conf) ** (1.0 / n)
    if k >= n:
        return 1.0
    from scipy.stats import beta
    return float(beta.ppf(conf, k + 1, n - k))


CALIB_SUBSETS = ("all", "clean", "high_confidence", "domain_confirmed_set")


def calibration(corr: pd.DataFrame, subsets: tuple = CALIB_SUBSETS) -> pd.DataFrame:
    """same-isolate calibration rows for one direction (A -> B): every `absent` between two assemblies of one isolate
    lineage is a method / assembly error, so absent / assessable is the false-absent rate."""
    a, b = corr.assembly_a.iloc[0], corr.assembly_b.iloc[0]
    rows = []
    for sname in subsets:
        m = np.ones(len(corr), bool) if sname == "all" else _as_bool(corr[sname]).values if sname in corr else None
        if m is None:
            continue
        s = corr[m]
        n = len(s)
        k = {st: int((s.state == st).sum()) for st in STATES}
        assess = k["present"] + k["present_degraded"] + k["absent"]
        pres = s.state.astype(str).str.startswith("present").astype(bool)
        rec = _as_bool(s.reciprocal) if "reciprocal" in s else pd.Series(False, index=s.index)
        nlb = s.n_loci_b.fillna(0).astype(int) if "n_loci_b" in s else pd.Series(0, index=s.index)
        placed = (s.best_contig_b.apply(lambda x: isinstance(x, str)).astype(bool) if "best_contig_b" in s else pres)
        n_pres = int(pres.sum())
        row = dict(direction=f"{a}__vs__{b}", assembly_a=a, assembly_b=b, subset=sname, n_loci=n,
                   present=k["present"], present_degraded=k["present_degraded"], absent=k["absent"],
                   not_assessable=k["not_assessable"], assessable=assess,
                   false_absent_rate=round(k["absent"] / assess, 6) if assess else np.nan,
                   false_absent_ub95=round(cp_upper(k["absent"], assess), 6) if assess else np.nan,
                   frac_not_assessable=round(k["not_assessable"] / n, 6) if n else np.nan,
                   absent_flank_rule_only=int((s.state_flank_rule == "absent").sum()) if "state_flank_rule" in s else np.nan,
                   absent_if_wga_asm10=int((s.state_if_wga_asm10 == "absent").sum()) if "state_if_wga_asm10" in s else np.nan,
                   n_present_any=n_pres,
                   reciprocal=int((pres & rec).sum()),
                   locus_in_b_not_reciprocal=int((pres & ~rec & (nlb > 0)).sum()),
                   sequence_only_no_locus_in_b=int((pres & (nlb == 0) & placed).sum()),
                   present_no_placement_coords=int((pres & ~placed).sum()))
        row["reciprocal_frac_of_present"] = round(row["reciprocal"] / n_pres, 6) if n_pres else np.nan
        if "wga_state" in s:
            row["wga_spanned_contiguous"] = int((s.wga_state == "wga_spanned_contiguous").sum())
            row["present_and_wga_present"] = int((pres & s.wga_state.isin(WGA_PRESENT_STATES)).sum())
            row["present_and_wga_deletion"] = int((pres & (s.wga_state == WGA_ABSENT_STATE)).sum())
        rows.append(row)
    return pd.DataFrame(rows)


def edge_table(loci: pd.DataFrame, contig_len: dict) -> pd.DataFrame:
    d = loci[["locus_id", "contig", "start", "end"]].copy()
    d["contig_len"] = d.contig.map(contig_len)
    d["dist_left"] = d.start - 1
    d["dist_right"] = d.contig_len - d.end
    d["dist_end_min"] = d[["dist_left", "dist_right"]].min(axis=1)
    return d


SAME_ISOLATE = frozenset({"tsol_wbps", "tsol_mex"})   # WBPS19 and GCA_001870725.1: one isolate lineage (TsM)


def key_number_rows(corr: pd.DataFrame, short: dict, source: str) -> list[dict]:
    """rows for results/loci_next/r2_key_numbers.tsv for one ordered pair (subsets all and high_confidence)."""
    a, b = corr.assembly_a.iloc[0], corr.assembly_b.iloc[0]
    cal = calibration(corr, subsets=("all", "high_confidence")).set_index("subset")
    same = {a, b} <= SAME_ISOLATE
    rows = []
    for sname, tag, label in (("all", "", "all loci"), ("high_confidence", "_hc", "high_confidence loci")):
        if sname not in cal.index:
            continue
        r = cal.loc[sname]
        pre = f"crossasm_{short.get(a, a)}_vs_{short.get(b, b)}{tag}"
        what = f"{a} loci ({label}, fixed rule) placed in {b} (cross_assembly.py, mode {CROSSASM_MODE})"
        vals = [("n_loci", int(r.n_loci), f"{what}: number of loci"),
                ("present", int(r.present), f"{what}: state present"),
                ("present_degraded", int(r.present_degraded), f"{what}: state present_degraded"),
                ("absent", int(r.absent), f"{what}: state absent (flank-spanned clean deletion AND whole-assembly "
                                          f"alignment wga_spanned_deletion)"),
                ("not_assessable", int(r.not_assessable), f"{what}: state not_assessable"),
                ("not_assessable_frac", round(float(r.frac_not_assessable), 4),
                 f"{what}: fraction not_assessable"),
                ("absent_ub95", round(float(r.false_absent_ub95), 6),
                 f"{what}: one-sided 95 % Clopper-Pearson upper bound of absent / assessable"),
                ("reciprocal_frac", round(float(r.reciprocal_frac_of_present), 4),
                 f"{what}: fraction of present/present_degraded loci whose best B placement overlaps a B locus that "
                 f"maps back onto the A locus with consistent strand (reciprocal locus pair)")]
        if same:
            vals.append(("false_absent_ub95", round(float(r.false_absent_ub95), 6),
                         f"{what}: same isolate lineage, so every absent call is a method/assembly error; one-sided "
                         f"95 % Clopper-Pearson upper bound of the false-absent rate absent / assessable"))
        for k, v, d in vals:
            val = str(int(v)) if isinstance(v, (int, np.integer)) else f"{float(v):.6g}"
            rows.append(dict(name=f"{pre}_{k}", value=val, definition=d, source_file=source))
    return rows


def _write_tsv(df: pd.DataFrame, path) -> None:
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_name(path.name + ".tmp")
    df.to_csv(tmp, sep="\t", index=False)
    os.replace(tmp, path)


def _read_loci(path) -> pd.DataFrame:
    return pd.read_csv(path, sep="\t", low_memory=False)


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
    a.add_argument("--wga-paf", help="round 2: whole-assembly alignment A (query) -> B (target), PAF with cg "
                                     "(minimap2 -c), plain or .gz; makes `absent` require wga_spanned_deletion")
    a.add_argument("--wga-paf-sens", help="sensitivity WGA (e.g. asm10): reported as wga_asm10_state / "
                                          "state_if_wga_asm10, not used for the decision")
    a.add_argument("--concordance-out", help="placement state x WGA state table (needs --wga-paf)")
    a.add_argument("--family-summaries", action="store_true",
                   help="add per-family subsets to the summary (off: no per-family locus counts in results/)")
    for k, v in asdict(Params()).items():
        a.add_argument(f"--{k.replace('_', '-')}", type=type(v), default=v)
    m = sp.add_parser("matrix")
    m.add_argument("--tables", nargs="+", required=True); m.add_argument("--out", required=True)
    m.add_argument("--loci-a", help="A loci table: adds the A columns of the round-2 contract first")
    m.add_argument("--mode", default=None, help=f"crossasm_mode value (round 2: {CROSSASM_MODE})")
    c = sp.add_parser("calibrate", help="same-isolate calibration table from correspondence tables (both directions)")
    c.add_argument("--tables", nargs="+", required=True); c.add_argument("--out", required=True)
    k = sp.add_parser("keynumbers", help="key-number rows (name value definition source_file) for upsert-tsv")
    k.add_argument("--tables", nargs="+", required=True); k.add_argument("--out", required=True)
    k.add_argument("--short", action="append", default=[], help="dataset=short name, e.g. tsol_wbps=wbps")
    k.add_argument("--source", default="results/loci_next/crossasm/calibration_same_isolate.tsv")
    e = sp.add_parser("edges")
    e.add_argument("--loci-a", required=True); e.add_argument("--genome-a", required=True)
    e.add_argument("--out", required=True)
    args = ap.parse_args(argv)

    if args.cmd == "keynumbers":
        short = dict(x.split("=", 1) for x in args.short)
        rows = []
        for t in args.tables:
            corr = pd.read_csv(t, sep="\t", low_memory=False)
            a, b = corr.assembly_a.iloc[0], corr.assembly_b.iloc[0]
            src = args.source if {a, b} <= SAME_ISOLATE else f"results/loci_next/crossasm/{a}__vs__{b}.summary.tsv"
            rows += key_number_rows(corr, short, src)
        _write_tsv(pd.DataFrame(rows, columns=["name", "value", "definition", "source_file"]), args.out)
        return

    if args.cmd == "matrix":
        loci_a = _read_loci(args.loci_a) if args.loci_a else None
        _write_tsv(presence_matrix([pd.read_csv(t, sep="\t", low_memory=False) for t in args.tables], loci_a,
                                   args.mode), args.out)
        return
    if args.cmd == "calibrate":
        cal = pd.concat([calibration(pd.read_csv(t, sep="\t", low_memory=False)) for t in args.tables],
                        ignore_index=True)
        _write_tsv(cal, args.out)
        print(cal.to_string(index=False))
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
    loci = _read_loci(args.loci_a)
    if args.ids:
        keep = set(Path(args.ids).read_text().split())
        loci = loci[loci.locus_id.isin(keep)].copy()
    out = Path(args.outdir)
    out.mkdir(parents=True, exist_ok=True)
    ga = read_fasta(args.genome_a)
    gb = read_fasta(args.genome_b)
    gaps_b = {c: n_gaps(s) for c, s in gb.items()}
    contigs_a = set(loci.contig)
    wga = read_wga_paf(args.wga_paf, contigs_a) if args.wga_paf else None
    wga_sens = read_wga_paf(args.wga_paf_sens, contigs_a) if args.wga_paf_sens else None
    corr = correspond(loci, ga, args.genome_b, out, args.name_a, args.name_b, p, protein_a=args.protein_a,
                      target_b_nuc=args.index_b, target_b_prot=args.miniprot_index_b, gaps_b=gaps_b, preset=args.preset,
                      wga=wga, wga_sens=wga_sens)
    if args.loci_b:
        lb = _read_loci(args.loci_b)
        back = best_placements_back(lb, gb, args.index_a or args.genome_a, out, args.name_b, args.name_a, p, args.preset)
        corr = reciprocal_links(corr, loci, lb, back)
    for c in PASS:
        if c in loci.columns:
            corr[c] = corr.locus_id.map(loci.set_index("locus_id")[c])
    pilot = set(Path(args.pilot_contigs).read_text().split()) if args.pilot_contigs else set()
    corr["region"] = np.where(corr.contig.isin(pilot), "pilot", "rest")
    corr["crossasm_mode"] = CROSSASM_MODE if (args.wga_paf and args.loci_b) else \
        ("placement_wga" if args.wga_paf else ("placement_reciprocal" if args.loci_b else "placement"))
    fn = out / f"{args.name_a}__vs__{args.name_b}.locus_correspondence.tsv"
    s = summarise(corr, pilot, family_col="family_locus" if args.family_summaries else None)
    _write_tsv(s, args.summary_out or out / f"{args.name_a}__vs__{args.name_b}.summary.tsv")
    if args.concordance_out and args.wga_paf:
        _write_tsv(wga_concordance(corr), args.concordance_out)
    _write_tsv(corr, fn)        # written last: its presence marks a finished run
    print(fn)
    print(corr.groupby(["state", "reason"]).size().to_string())
    if args.wga_paf:
        print(corr.groupby(["state", "wga_state"]).size().to_string())


if __name__ == "__main__":
    main()
