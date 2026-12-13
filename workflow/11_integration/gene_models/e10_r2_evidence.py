#!/usr/bin/env python3
"""Round 2 grading, step 1 (pure Python, reads only the bundle inputs_round2/ and round-1 tables): cross-contig
evidence items for the family units and loci.

Writes (results/integrated/gene_models/):
  r2_cross_contig_evidence.tsv   one row per evidence item (rules: r2_definitions.tsv, items X1-X6)
  r2_est_examination.tsv         one row per examined EST (every EST aligned within 1 kb of a family feature)
  intermediate/r2_segments.tsv   aligned segments (primary alignments + accepted second-pass pieces) per query/assembly
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
import gmlib as G  # noqa: E402
import r2lib as L  # noqa: E402

BU = L.BUNDLE
MIN_ID_SUPPORT = 0.97      # both sides of a supporting split (Sanger EST error ~1 %; paralogs of the family >= 3 % apart)
MIN_SIDE_NT = 20
FAM_FLANK = 1000
EDGE_NT = 20               # a genomic-record block 'reaches a contig end' within this distance
MATE_MIN_FRAG = 5          # unique (MAPQ >= 10) fragments, in >= 2 non-egg libraries
MATE_MIN_MAPQ = 10
CLIP_MIN_PIDENT = 95.0
CLIP_MAX_EVALUE = 1e-5     # ~25 nt exact: shorter clipped parts (poly-A, adaptor, 15-20 nt) are not placed uniquely
PARALOG_MIN_MISM = 3
PARALOG_DELTA = 0.01       # a single contig elsewhere carrying both sides >= 1 % more identical = the wbps split pairs a paralog
UNIT_FLANK = 300           # an evidence block is assigned to a unit if within 300 bp of the unit's selected CDS exons
HUB_MIN_CONTIGS = 5        # a mate target bin reached from >= 5 different contigs = repeat / contaminant hub


def load():
    d = {}
    for k in ("regions", "alignment_blocks", "unaligned_pieces", "piece_hits", "genbank_records_all_tsol",
              "est_family_metadata", "rnaseq_junction_span", "junction_keys_counted", "rnaseq_region_counts",
              "rnaseq_mate_links", "rnaseq_softclip_groups", "softclip_hits", "contig_lengths", "rnaseq_libraries",
              "contig_colinearity"):
        d[k] = G.read_tsv(BU / f"{k}.tsv")
    return d


SPLIT_TYPES = {"cDNA_split", "cDNA_short_terminal_piece", "EST_split", "EST_short_terminal_piece", "genomic_record_split"}


def _rng(s):
    a, b = str(s).split("-")[:2]
    return int(a), int(b)


def side_on_target(g, lo, hi):
    """query range [lo, hi] on the blocks g of one target contig: (covered nt, weighted identity, t_lo, t_hi)."""
    cov, num, tl, th = set(), 0.0, None, None
    for r in g.itertuples():
        s, e = max(int(r.q1), lo), min(int(r.q2), hi)
        if e < s:
            continue
        cov.update(range(s, e + 1))
        num += float(r.block_ident) * (e - s + 1)
        if r.strand == "+":
            a, b = int(r.t1) + (s - int(r.q1)), int(r.t1) + (e - int(r.q1))
        else:
            a, b = int(r.t2) - (e - int(r.q1)), int(r.t2) - (s - int(r.q1))
        tl = a if tl is None else min(tl, a)
        th = b if th is None else max(th, b)
    return len(cov), (round(num / len(cov), 4) if cov else 0.0), tl, th


def same_locus_single_contigs(B, q, a_rng, b_rng):
    """other-assembly contigs (primary or secondary alignments) carrying BOTH query ranges (>= 80 % each) at
    >= SAME_LOCUS_ID on each side, in arbiter order (tsol_mex first), best per assembly."""
    out = []
    b = B[(B["query"] == q) & (B.assembly != "tsol_wbps")]
    for asm in L.ARBITER_ORDER:
        best = None
        for contig, g in b[b.assembly == asm].groupby("contig"):
            sa = side_on_target(g, *a_rng)
            sb = side_on_target(g, *b_rng)
            if sa[0] < 0.8 * (a_rng[1] - a_rng[0] + 1) or sb[0] < 0.8 * (b_rng[1] - b_rng[0] + 1):
                continue
            if min(sa[1], sb[1]) < L.SAME_LOCUS_ID:
                continue
            c = dict(asm=asm, contig=contig, ident_a=sa[1], ident_b=sb[1], ta=(sa[2], sa[3]), tb=(sb[2], sb[3]))
            if best is None or min(sa[1], sb[1]) > min(best["ident_a"], best["ident_b"]):
                best = c
        if best:
            out.append(best)
    return out


def pair_judgements(X, B, COL):
    """F1 per tsol_wbps contig pair (all supporting split rows of the pair together: single ESTs are short and carry
    Sanger errors, so the decision is made once per pair): per-contig best side identity, single-contig same-locus
    placements of any of the pair's transcripts in tsol_mex / tsol_hua / tsol_pun (arbiter order), colinearity of each
    contig's blocks (union, +-150 bp) with that contig C."""
    sel = X[X.evidence_type.isin(SPLIT_TYPES) & (X.verdict == "supports_cross_contig_transcript")]
    pairs = {}
    for r in sel.itertuples():
        ca, a1, a2 = L.span_of(r.block_a)
        cb, b1, b2 = L.span_of(r.block_b)
        if ca == cb:
            continue
        pairs.setdefault(frozenset((ca, cb)), []).append(r)
    out = {}
    for key, rows in pairs.items():
        side = {}          # contig -> dict(ident=max, lo, hi, C-candidates)
        cands = []
        for r in rows:
            for blk, idt, qr in ((r.block_a, r.block_a_ident, r.block_a_query), (r.block_b, r.block_b_ident, r.block_b_query)):
                c, x1, x2 = L.span_of(blk)
                d = side.setdefault(c, dict(ident=0.0, lo=x1, hi=x2))
                d["ident"] = max(d["ident"], float(idt))
                d["lo"], d["hi"] = min(d["lo"], x1), max(d["hi"], x2)
            ca = L.span_of(r.block_a)[0]
            for c in same_locus_single_contigs(B, r.query, _rng(r.block_a_query), _rng(r.block_b_query)):
                cands.append((L.ARBITER_ORDER.index(c["asm"]), -min(c["ident_a"], c["ident_b"]), r.query, c, ca))
        c1, c2 = sorted(key)
        sl = {c: side[c]["ident"] >= L.SAME_LOCUS_ID for c in (c1, c2)}
        res = dict(contigs=(c1, c2), same_locus=sl, n_rows=len(rows),
                   placements=";".join(sorted({f"{c['asm']}:{c['contig']}({q})" for _, _, q, c, _ in cands})) or "none",
                   test="NA", status=None, true_contig=None, partner_on_other="NA")
        if not (sl[c1] and sl[c2]):
            res["true_contig"] = c1 if sl[c1] else (c2 if sl[c2] else None)
            res["status"] = ("paralogue_level_side:" + (c2 if sl[c1] else c1)) if res["true_contig"] else "neither_side_same_locus"
        elif not cands:
            res["status"] = "passes_F1(no_other_assembly_carries_the_transcript_on_one_contig_at_>=98.5%)"
            res["test"] = "no single-contig placement at >= 98.5 % on both sides in tsol_mex / tsol_hua / tsol_pun"
        else:
            _, _, q, c, ca = sorted(cands, key=lambda x: (x[0], x[1], x[2]))[0]
            t_of = {ca: c["ta"]}
            other = c2 if ca == c1 else c1
            t_of[other] = c["tb"]
            ok, txt = {}, {}
            for cc in (c1, c2):
                ok[cc], txt[cc] = COL.colinear(cc, side[cc]["lo"], side[cc]["hi"], c["asm"], c["contig"], t_expect=t_of[cc])
            res["test"] = (f"reference {c['asm']}:{c['contig']} (carries {q} on one contig: {t_of[ca][0]}-{t_of[ca][1]} / "
                           f"{t_of[other][0]}-{t_of[other][1]}); " +
                           "; ".join(f"{cc}: {txt[cc]} [{'colinear' if ok[cc] else 'NOT colinear'}]" for cc in (c1, c2)))
            if ok[c1] and ok[c2]:
                res["status"] = f"passes_F1(both_blocks_colinear_with_{c['asm']}:{c['contig']})"
            elif ok[c1] or ok[c2]:
                res["true_contig"] = c1 if ok[c1] else c2
                nc = c2 if ok[c1] else c1
                res["status"] = f"block_on_{nc}_not_colinear_with_{c['asm']}:{c['contig']}"
                res["partner_on_other"] = f"{c['asm']}:{c['contig']}:{t_of[nc][0]}-{t_of[nc][1]}"
            else:
                res["status"] = f"neither_block_colinear_with_{c['asm']}:{c['contig']}(copy_not_assembled_in_tsol_wbps)"
        out[key] = res
    return out


def colinearity_pass(X, B, COL):
    """F1 of the round-2 fix-back: a transcript split between tsol_wbps contigs A and B links them only if no other
    assembly carries the transcript on one contig C at same-locus identity (>= 98.5 % on both sides), or both blocks
    (+-150 bp of flank) are colinear with C at >= 99 %. Otherwise: verdict paralog_exon_cross-hit_true_partner_not_in_
    tsol_wbps (the unit on the colinear / same-locus side is a fragment whose partner is not assembled in tsol_wbps; the
    unit on the other side is untouched), or compatible_paralog_cross-hit (neither side). Decided once per contig pair
    (pair_judgements); records the test on every split / runs-off row and re-labels the verdict."""
    PJ = pair_judgements(X, B, COL)
    cols = {k: [] for k in ("side_a_same_locus", "side_b_same_locus", "single_contig_same_locus_elsewhere",
                            "colinearity_test", "link_status", "true_partner_on_other_assembly")}
    new_verdict, new_reason = [], []
    for r in X.itertuples():
        v, why = r.verdict, r.verdict_reason
        out = dict(side_a_same_locus="NA", side_b_same_locus="NA", single_contig_same_locus_elsewhere="NA",
                   colinearity_test="NA", link_status="not_applicable", true_partner_on_other_assembly="NA")
        ca = L.span_of(r.block_a)[0]
        cb = L.span_of(r.block_b)[0]
        pj = PJ.get(frozenset((ca, cb))) if r.evidence_type in SPLIT_TYPES else None
        if pj is not None and v == "supports_cross_contig_transcript":
            out.update(side_a_same_locus=pj["same_locus"][ca], side_b_same_locus=pj["same_locus"][cb],
                       single_contig_same_locus_elsewhere=pj["placements"], colinearity_test=pj["test"])
            if pj["status"].startswith("passes_F1"):
                out["link_status"] = pj["status"]
            elif pj["true_contig"]:
                v = "paralog_exon_cross-hit_true_partner_not_in_tsol_wbps"
                sd = "a" if pj["true_contig"] == ca else "b"
                out["link_status"] = f"true_locus_side_{sd}({pj['status']})"
                out["true_partner_on_other_assembly"] = pj["partner_on_other"]
                why += f";contig_pair_judgement:{pj['status']}"
            else:
                v = "compatible_paralog_cross-hit"
                out["link_status"] = pj["status"]
                why += f";contig_pair_judgement:{pj['status']}"
        elif r.evidence_type == "query_runs_off_contig_end" and v == "supports_cross_contig_transcript":
            ca, a1, a2 = L.span_of(r.block_a)
            qa, qb = _rng(r.block_a_query), _rng(r.block_b_query)
            ia = float(r.block_a_ident)
            out["side_a_same_locus"] = ia >= L.SAME_LOCUS_ID
            if ia < L.SAME_LOCUS_ID:
                v = "compatible_paralog_cross-hit"
                why += f";unit_side_identity_{ia}<{L.SAME_LOCUS_ID}(paralogue-level)"
                out["link_status"] = "unit_side_paralogue-level"
            cs = same_locus_single_contigs(B, r.query, qa, qb)
            out["single_contig_same_locus_elsewhere"] = ";".join(
                f"{c['asm']}:{c['contig']}(on-contig part {c['ident_a']}; beyond part {c['ident_b']})" for c in cs) or "none"
            if v == "supports_cross_contig_transcript":
                if not cs:
                    out["link_status"] = "beyond_part_not_placed_on_one_contig_elsewhere"
                else:
                    c = cs[0]
                    oka, ta = COL.colinear(ca, a1, a2, c["asm"], c["contig"], t_expect=c["ta"])
                    segs = COL.map_back(c["asm"], c["contig"], c["tb"][0], c["tb"][1])
                    rec = []
                    for lo, hi, wc, wl, wh, idt in segs:
                        okw, _ = COL.colinear(wc, wl, wh, c["asm"], c["contig"], flank=0)
                        rec.append((okw, f"{c['asm']}:{c['contig']}:{lo}-{hi} = {wc}:{wl}-{wh} ({idt}; "
                                         f"{'colinear (same locus)' if okw else 'not reciprocal: that tsol_wbps region is placed elsewhere in ' + c['asm'] + ' (collapsed / paralogous copy)'})"))
                    cov = sum(hi - lo + 1 for (lo, hi, *_), (okw, _) in zip(segs, rec) if okw)
                    blen = c["tb"][1] - c["tb"][0] + 1
                    out["colinearity_test"] = (f"unit side: {ta} [{'colinear' if oka else 'NOT colinear'}]; beyond part on "
                                               f"{c['asm']}:{c['contig']}:{c['tb'][0]}-{c['tb'][1]}: "
                                               + ("; ".join(t for _, t in rec) or "not aligned back to tsol_wbps at >= 99 %"))
                    if not oka:
                        out["link_status"] = "unit_side_not_colinear"
                        v = "compatible_paralog_cross-hit"
                        why += f";unit_block_not_colinear_with_{c['asm']}:{c['contig']}"
                    elif cov >= 0.5 * blen:
                        out["link_status"] = "continuation_assembled_in_tsol_wbps:" + ";".join(
                            f"{s[2]}:{s[3]}-{s[4]}" for s, (okw, _) in zip(segs, rec) if okw)
                    else:
                        out["link_status"] = f"continuation_not_assembled_in_tsol_wbps(on {c['asm']}:{c['contig']})"
                        out["true_partner_on_other_assembly"] = f"{c['asm']}:{c['contig']}:{c['tb'][0]}-{c['tb'][1]}"
        for k in cols:
            cols[k].append(out[k])
        new_verdict.append(v)
        new_reason.append(why)
    X = X.copy()
    X["verdict"], X["verdict_reason"] = new_verdict, new_reason
    for k, vals in cols.items():
        X[k] = vals
    return X


def mex_order(COL, c1, c2):
    """how two tsol_wbps contigs linked by reads lie in tsol_mex (both on one tsol_mex contig = adjacency)."""
    p1 = COL.fw.get(c1)
    p2 = COL.fw.get(c2)
    if p1 is None or p2 is None:
        return "NA (contig not in the colinearity set)"
    m1 = p1[(p1.target_assembly == "tsol_mex") & (p1.alen >= 300)]
    m2 = p2[(p2.target_assembly == "tsol_mex") & (p2.alen >= 300)]
    shared = sorted(set(m1.target) & set(m2.target))
    if not shared:
        return ("different tsol_mex contigs: " + ";".join(sorted(set(m1.target))) + " / " + ";".join(sorted(set(m2.target))))
    t = shared[0]
    a = m1[m1.target == t].iloc[0]
    b = m2[m2.target == t].iloc[0]
    dist = max(int(a.t1), int(b.t1)) - min(int(a.t2), int(b.t2)) - 1
    return (f"both on tsol_mex {t}: {c1}:{int(a.q1)}-{int(a.q2)} at {int(a.t1)}-{int(a.t2)}, {c2}:{int(b.q1)}-{int(b.q2)} at "
            f"{int(b.t1)}-{int(b.t2)} ({'overlapping' if dist < 0 else str(dist) + ' bp apart'})")


def qtype(q, REC, EST):
    if q in EST.index:
        return "EST"
    mt = REC.mol_type.get(q, "NA")
    return "cDNA_mRNA" if mt == "mRNA" else "genomic_record"


def best_single_contig(B, q, a_rng, b_rng):
    """best single contig (any of the four assemblies; primary or secondary alignments) whose alignments cover
    >= 80 % of BOTH query ranges (side a, side b): (identity, assembly, contig, ident_side_a, ident_side_b) or None.
    Identities = block identities weighted by aligned length (overall and per side)."""
    b = B[B["query"] == q]
    best = None
    for (asm, contig), g in b.groupby(["assembly", "contig"]):
        ok, num, den, side = True, 0.0, 0, []
        for lo, hi in (a_rng, b_rng):
            cov, n1, d1 = set(), 0.0, 0
            for r in g.itertuples():
                s, e = max(int(r.q1), lo), min(int(r.q2), hi)
                if e >= s:
                    cov.update(range(s, e + 1))
                    n1 += float(r.block_ident) * (e - s + 1); d1 += e - s + 1
            if len(cov) < 0.8 * (hi - lo + 1):
                ok = False
            num += n1; den += d1
            side.append(round(n1 / d1, 4) if d1 else 0.0)
        if ok and den:
            c = (round(num / den, 4), asm, contig, side[0], side[1])
            if best is None or c > best:
                best = c
    return best


def paralog_side(bsc, a, b):
    """True if the single-contig placement is better than the tsol_wbps placement on one side by > PARALOG_DELTA
    identity AND >= PARALOG_MIN_MISM more matching bases (a Sanger EST differs from an allele by 1-2 nt; the
    family's paralogues differ by >= 3 %)."""
    if bsc is None:
        return False
    for ib, seg in ((bsc[3], a), (bsc[4], b)):
        L0 = seg["q2"] - seg["q1"] + 1
        if ib - seg["ident"] > PARALOG_DELTA and (ib - seg["ident"]) * L0 >= PARALOG_MIN_MISM:
            return True
    return False


class UnitExons:
    """units by their round-1 SELECTED model CDS exons (model_selection.tsv), for the unit links of an evidence item."""

    def __init__(self):
        S = G.read_round1("model_selection.tsv")
        self.ex = {}
        for r in S.itertuples():
            for a, b in G.exons_from_str(r.cds_exons):
                self.ex.setdefault(r.contig, []).append((a, b, r.unit_id))

    def near(self, contig, a, b, flank=UNIT_FLANK):
        return sorted({u for s, e, u in self.ex.get(contig, []) if a <= e + flank and b >= s - flank})


def main():
    d = load()
    UX = UnitExons()
    B, P, H = d["alignment_blocks"], d["unaligned_pieces"], d["piece_hits"]
    REC = d["genbank_records_all_tsol"].set_index("accession")
    EST = d["est_family_metadata"].set_index("accession")
    feat = L.Features(d["regions"])
    CL = dict(zip(d["contig_lengths"].contig, d["contig_lengths"].length))
    queries = sorted(set(B["query"]))
    rows, segrows = [], []
    for q in queries:
        qt = qtype(q, REC, EST)
        lib = EST.clone_lib.get(q, "NA") if qt == "EST" else f"GenBank:{REC.mol_type.get(q, 'NA')}"
        caveat = "yes" if (qt == "EST" and str(EST.est_stage_caveat.get(q, "")) not in ("", "nan", "NA")) else "no"
        for asm in L.ASSEMBLIES:
            segs = L.query_segments(B, H, P, q, asm)
            for s in segs:
                segrows.append(dict(query=q, assembly=asm, **{k: v for k, v in s.items() if k not in ("first_t", "last_t")}))
            if asm != "tsol_wbps":
                continue
            hi = [s for s in segs if s["ident"] >= MIN_ID_SUPPORT]
            pairs = {}
            for lst in (segs, hi):
                for a, b in zip(lst, lst[1:]):
                    if a["q2"] - b["q1"] + 1 > L.MAX_OVERLAP:
                        continue
                    if lst is segs and b["q1"] - a["q2"] - 1 > L.MAX_GAP:
                        continue
                    pairs[(a["seg_id"], b["seg_id"])] = (a, b)
            for (ia, ib), (a, b) in sorted(pairs.items()):
                same = a["contig"] == b["contig"]
                fa = feat.hit(a["contig"], min(a["first_t"] + a["last_t"]), max(a["first_t"] + a["last_t"]), FAM_FLANK)
                fb = feat.hit(b["contig"], min(b["first_t"] + b["last_t"]), max(b["first_t"] + b["last_t"]), FAM_FLANK)
                if not (fa or fb):
                    continue
                if same and a["kind"] == "alignment" and b["kind"] == "alignment" and a["strand"] == b["strand"] and \
                        abs(min(b["first_t"]) - max(a["last_t"])) < 20000:
                    continue      # two alignments of one locus (minimap2 split at a long gap) are not cross-contig
                gap = b["q1"] - a["q2"] - 1
                if gap <= 0:
                    k, m, don, acc, call = L.slide(a, b)
                else:
                    k, m = 0, 0
                    don, acc = a["post12"][:2], b["pre12"][-2:]
                    pair = (don, acc)
                    call = (L.SENSE_PAIRS.get(pair) or L.ANTI_PAIRS.get(pair) or "noncanonical") + f"_ends_with_{gap}nt_unaligned_between"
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
                a_end = at2 if a["strand"] == "+" else at1
                b_beg = bt1 if b["strand"] == "+" else bt2
                key = f"{a['contig']}:{a_end}{a['strand']}>{b['contig']}:{b_beg}{b['strand']}"
                side_a, side_b = a["q2"] - k - a["q1"] + 1, b["q2"] - (b["q1"] + m) + 1
                mid = min(a["ident"], b["ident"])
                bsc = best_single_contig(B, q, (a["q1"], a["q2"]), (b["q1"], b["q2"]))
                # coding sequence of the record on both sides (records only; record coordinates)
                cds_both = "NA"
                if qt != "EST":
                    spans = [tuple(int(x) for x in m) for m in __import__("re").findall(r"([0-9]+)\.\.([0-9]+)", str(REC.cds_spans.get(q, "")))]
                    if spans:
                        ov = lambda lo, hi: any(x <= hi and y >= lo for x, y in spans)
                        cds_both = "yes" if (ov(a["q1"], a["q2"]) and ov(b["q1"], b["q2"])) else "no"
                gap_hit = "NA"
                if gap > 0:
                    gh = [s for s in segs if s["q1"] <= b["q1"] - 1 and s["q2"] >= a["q2"] + 1 and s not in (a, b)]
                    gap_hit = ";".join(f"{s['contig']}:{s['exons']}({s['ident']})" for s in gh) or "none"
                # record-level geometry: genomic records split at contig ends (assembly gap)
                a_dist_end = (CL.get(a["contig"], a["contig_len"]) - at2) if a["strand"] == "+" else at1 - 1
                b_dist_end = (bt1 - 1) if b["strand"] == "+" else (CL.get(b["contig"], b["contig_len"]) - bt2)
                canonical = call.split("_ends_with_")[0] in set(L.SENSE_PAIRS.values()) | set(L.ANTI_PAIRS.values())
                if qt == "EST":
                    etype = "EST_short_terminal_piece" if "piece_hit" in (a["kind"], b["kind"]) else "EST_split"
                elif qt == "cDNA_mRNA":
                    etype = "cDNA_short_terminal_piece" if "piece_hit" in (a["kind"], b["kind"]) else "cDNA_split"
                else:
                    etype = "genomic_record_split"
                # verdict (r2_definitions X2)
                reason = []
                if same:
                    reason.append("same_contig_other_alignment")
                if mid < MIN_ID_SUPPORT:
                    reason.append(f"side_identity_{mid}<{MIN_ID_SUPPORT}")
                para = paralog_side(bsc, a, b)
                if para:
                    reason.append(f"better_single_contig_placement_{bsc[1]}:{bsc[2]}({bsc[0]})")
                if min(side_a, side_b) < MIN_SIDE_NT:
                    reason.append(f"side_shorter_than_{MIN_SIDE_NT}nt")
                if etype == "genomic_record_split":
                    geom_ok = gap > 0 and a_dist_end <= EDGE_NT and b_dist_end <= EDGE_NT
                    if not geom_ok:
                        reason.append("genomic_record_blocks_do_not_end_at_contig_ends")
                else:
                    geom_ok = canonical and (gap <= 3 or (gap > 0 and canonical))
                    if not canonical:
                        reason.append("noncanonical_or_unknown_splice_sites")
                if (mid < MIN_ID_SUPPORT or para) and not same:
                    verdict = "compatible_paralog_cross-hit"
                elif not reason:
                    verdict = "supports_cross_contig_transcript"
                else:
                    verdict = "noise"
                rows.append(dict(evidence_type=etype, query=q, query_type=qt, source_library=lib, caveat_library=caveat,
                                 assembly=asm,
                                 block_a=f"{a['contig']}:{a['exons']}({a['strand']})", block_a_ident=a["ident"],
                                 block_a_query=f"{a['q1']}-{a['q2'] - k}", block_a_kind=a["kind"],
                                 block_b=f"{b['contig']}:{b['exons']}({b['strand']})", block_b_ident=b["ident"],
                                 block_b_query=f"{b['q1'] + m}-{b['q2']}", block_b_kind=b["kind"],
                                 breakpoint=key, query_gap_nt=max(gap, 0), query_overlap_nt=max(-gap, 0),
                                 gap_best_hits=gap_hit,
                                 splice_dinuc_donor_side=don, splice_dinuc_acceptor_side=acc, splice_call=call,
                                 a_distance_to_contig_end=a_dist_end, b_distance_to_contig_end=b_dist_end,
                                 units_loci_a=";".join(fa) or "none", units_loci_b=";".join(fb) or "none",
                                 best_single_contig_placement=(f"{bsc[1]}:{bsc[2]}({bsc[0]})" if bsc else "none"),
                                 record_cds_on_both_sides=cds_both,
                                 same_gene_intact_on_one_contig=(f"{bsc[1]}:{bsc[2]}({bsc[0]})" if (
                                     bsc and bsc[1] != "tsol_wbps" and not para and mid >= MIN_ID_SUPPORT) else "none"),
                                 library="NA", n_reads_by_library="NA", n_reads_total=np.nan, n_could_show_total=np.nan,
                                 verdict=verdict, verdict_reason=";".join(reason) or "all_criteria_met"))
    # ---- a family transcript / gene record whose primary tsol_wbps alignment reaches a contig end while >= 30 nt
    #      of the query continue beyond it (the gene continues past the contig edge)
    for q in queries:
        qt = qtype(q, REC, EST)
        b = B[(B["query"] == q) & (B.assembly == "tsol_wbps") & (B.tp == "P")]
        segs = L.query_segments(B, H, P, q, "tsol_wbps")
        for aid, g in b.groupby("aln_id"):
            g = g.sort_values("q1")
            c, st, qlen = g.contig.iloc[0], g.strand.iloc[0], int(g.qlen.iloc[0])
            clen = CL.get(c, int(g.contig_len.iloc[0]))
            t_lo, t_hi = int(g.t1.min()), int(g.t2.max())
            q_lo, q_hi = int(g.q1.min()), int(g.q2.max())
            ident = float(g.aln_ident.iloc[0])
            # (query side beyond, n nt of query beyond, distance of the alignment to the contig end it faces)
            ends = []
            if st == "+":
                ends += [("3p", qlen - q_hi, clen - t_hi), ("5p", q_lo - 1, t_lo - 1)]
            else:
                ends += [("3p", qlen - q_hi, t_lo - 1), ("5p", q_lo - 1, clen - t_hi)]
            for side, n_beyond, dist in ends:
                if n_beyond < 30 or dist > EDGE_NT or ident < MIN_ID_SUPPORT:
                    continue
                rng = (q_hi + 1, qlen) if side == "3p" else (1, q_lo - 1)
                other = [x for x in segs if x["seg_id"] != aid and x["q1"] <= rng[1] and x["q2"] >= rng[0]]
                oth = ";".join(f"{x['contig']}:{x['exons']}({x['strand']},{x['ident']})" for x in other) or "not_placed_in_tsol_wbps"
                bsc = best_single_contig(B, q, (q_lo, q_hi), rng)
                fa = feat.hit(c, t_lo, t_hi, FAM_FLANK)
                if not fa:
                    continue
                cds_beyond = "NA"
                if qt != "EST":
                    spans = [tuple(int(x) for x in m) for m in __import__("re").findall(r"([0-9]+)\.\.([0-9]+)", str(REC.cds_spans.get(q, "")))]
                    if spans:
                        cds_beyond = "yes" if any(x <= rng[1] and y >= rng[0] for x, y in spans) else "no"
                rows.append(dict(evidence_type="query_runs_off_contig_end", query=q, query_type=qt,
                                 source_library=(EST.clone_lib.get(q, "NA") if qt == "EST" else f"GenBank:{REC.mol_type.get(q, 'NA')}"),
                                 caveat_library=("yes" if (qt == "EST" and str(EST.est_stage_caveat.get(q, "")) not in ("", "nan", "NA")) else "no"),
                                 assembly="tsol_wbps", block_a=f"{c}:{','.join(f'{x}-{y}' for x, y in zip(g.t1, g.t2))}({st})",
                                 block_a_ident=ident, block_a_query=f"{q_lo}-{q_hi}", block_a_kind="alignment",
                                 block_b=f"query {rng[0]}-{rng[1]} beyond the contig end: {oth}", block_b_ident=np.nan,
                                 block_b_query=f"{rng[0]}-{rng[1]}", block_b_kind="beyond_contig_end",
                                 breakpoint=f"{c}:{'end' if ((st == '+') == (side == '3p')) else 'start'}", query_gap_nt=np.nan,
                                 query_overlap_nt=np.nan, gap_best_hits="NA", splice_dinuc_donor_side="NA",
                                 splice_dinuc_acceptor_side="NA", splice_call="NA", a_distance_to_contig_end=dist,
                                 b_distance_to_contig_end=np.nan, units_loci_a=";".join(fa), units_loci_b="none",
                                 best_single_contig_placement=(f"{bsc[1]}:{bsc[2]}({bsc[0]})" if bsc else "none"),
                                 record_cds_on_both_sides=cds_beyond,
                                 same_gene_intact_on_one_contig=(f"{bsc[1]}:{bsc[2]}({bsc[0]})" if (bsc and bsc[1] != "tsol_wbps" and bsc[0] >= MIN_ID_SUPPORT) else "none"),
                                 library="NA", n_reads_by_library="NA", n_reads_total=np.nan, n_could_show_total=np.nan,
                                 verdict="supports_cross_contig_transcript",
                                 verdict_reason=f"{n_beyond}_nt_of_the_query_beyond_a_contig_end_{dist}_bp_away;alignment_identity_{ident}"))
    X = pd.DataFrame(rows)
    COL = L.Colinearity(d["contig_colinearity"], CL)
    X = colinearity_pass(X, B, COL)
    # gap rows (unaligned nt between the blocks) sharing a breakpoint with a supporting row inherit 'supports'
    sup_keys = set(X[(X.verdict == "supports_cross_contig_transcript")].breakpoint)
    pe_keys = set(X[(X.verdict == "paralog_exon_cross-hit_true_partner_not_in_tsol_wbps")].breakpoint)
    # ---- junction-spanning RNA-seq reads (per junction key counted in the evidence layer)
    JS = d["rnaseq_junction_span"]
    for key, g in JS.groupby("junction_id"):
        g = g.sort_values("library")
        prop = d["junction_keys_counted"].set_index("junction_id").loc[key]
        rows_sup = X[X.breakpoint == key]
        n_sp = int(g.n_fragments_spanning.sum())
        if n_sp >= 2 and key in sup_keys:
            v = "supports_cross_contig_transcript"
        elif n_sp >= 2 and key in pe_keys:
            v = "paralog_exon_cross-hit_true_partner_not_in_tsol_wbps"
        else:
            v = "noise"
        X = pd.concat([X, pd.DataFrame([dict(
            evidence_type="rnaseq_junction_spanning_reads", query=prop.proposed_by, query_type="RNAseq",
            source_library="35 libraries (33 x first 10 M pairs + 2 full-depth egg)", caveat_library="no", assembly="tsol_wbps",
            block_a=f"{prop.contig_a}:{prop.a_t1}-{prop.a_t2}({prop.strand_a})", block_a_ident=np.nan, block_a_query="NA",
            block_a_kind="junction_side", block_b=f"{prop.contig_b}:{prop.b_t1}-{prop.b_t2}({prop.strand_b})",
            block_b_ident=np.nan, block_b_query="NA", block_b_kind="junction_side", breakpoint=key, query_gap_nt=np.nan,
            query_overlap_nt=np.nan, gap_best_hits="NA", splice_dinuc_donor_side=prop.donor_dinuc_query_orientation,
            splice_dinuc_acceptor_side=prop.acceptor_dinuc_query_orientation, splice_call=prop.splice_call,
            a_distance_to_contig_end=np.nan, b_distance_to_contig_end=np.nan,
            units_loci_a=prop.fam_a if isinstance(prop.fam_a, str) else "none",
            units_loci_b=prop.fam_b if isinstance(prop.fam_b, str) else "none", best_single_contig_placement="NA",
            record_cds_on_both_sides="NA", same_gene_intact_on_one_contig="NA",
            library="all", n_reads_by_library=";".join(f"{r.library}:{int(r.n_fragments_spanning)}/{int(r.n_fragments_could_show)}"
                                                       for r in g.itertuples()),
            n_reads_total=int(g.n_fragments_spanning.sum()), n_could_show_total=int(g.n_fragments_could_show.sum()),
            verdict=v, verdict_reason=("ge2_spanning_fragments_at_a_transcript_supported_junction" if v.startswith("supports") else
                                       (f"{n_sp}_spanning_fragments_prove_the_spliced_transcript_not_the_contig_pairing:"
                                        "the_transcript_rows_of_this_junction_fail_the_colinearity_test" if v.startswith("paralog") else
                                        f"{n_sp}_spanning_fragments_of_{int(g.n_fragments_could_show.sum())}_that_could_show_it" +
                                        ("" if key in sup_keys else ";junction_not_supported_by_a_transcript_row"))),
            link_status=("inherits_the_transcript_rows_of_this_junction" if v != "noise" else "not_applicable"))])])
    # ---- read pairs with the mate on another contig (grouped by feature contig x mate contig x 1 kb bin)
    M = d["rnaseq_mate_links"].copy()
    LB = d["rnaseq_libraries"]
    full_runs = set(LB[LB.depth == "full_depth_existing_bam"].run)
    sub10 = set(LB[(LB.depth == "first_10M_pairs") & LB.run.isin(full_runs)].library)
    M = M[~M.library.isin(sub10)]      # the 10 M egg BAMs are subsets of the full-depth egg BAMs (pool rule)
    RG = d["regions"]
    feat_of = {r.feature_id: (r.contig, r.start, r.end) for r in RG.itertuples()}
    if len(M):
        M["mate_bin"] = (M.mate_pos // 1000) * 1000
        M["read_bin"] = (M.read_pos // 1000) * 1000
        M["frag_key"] = M.library + "|" + M.fragment
        hubs = M.groupby(["mate_contig", "mate_bin"]).contig.nunique()
        hubs = set(hubs[hubs >= HUB_MIN_CONTIGS].index)
        tx_pairs = set()
        for r in X[X.verdict == "supports_cross_contig_transcript"].itertuples():
            ca, cb = L.span_of(r.block_a)[0], L.span_of(r.block_b)[0]
            tx_pairs |= {(ca, cb), (cb, ca)}
        egg_libs = set(LB[LB.stage_group == "egg"].library)
        for (c, rb, mc, mb), g in M.groupby(["contig", "read_bin", "mate_contig", "mate_bin"]):
            frags = g.drop_duplicates("frag_key")
            uniq = frags[frags.read_mapq >= MATE_MIN_MAPQ]
            fams = sorted(set(g.feature_id))
            mfam = feat.hit(mc, int(mb) + 1, int(mb) + 1000, 300)
            mlen = CL.get(mc, np.nan)
            near_end = bool(pd.notna(mlen) and (mb <= 1000 or mb + 1000 >= mlen - 1000))
            rd_lo, rd_hi = int(g.read_pos.min()), int(g.read_end.max())
            clen = CL.get(c, np.nan)
            rd_near_end = bool(pd.notna(clen) and (rd_lo <= 1000 or rd_hi >= clen - 1000))
            v = "noise"
            nlib = uniq.library.nunique()
            n_nonegg = uniq[~uniq.library.isin(egg_libs)].library.nunique()
            reason = f"{len(uniq)}_fragments_MAPQ>={MATE_MIN_MAPQ}_in_{nlib}_libraries({n_nonegg}_non-egg)"
            if (mc, mb) in hubs:
                reason += ";mate_target_is_a_hub_reached_from_>=5_contigs(repeat_or_contaminant)"
            elif len(uniq) >= MATE_MIN_FRAG and n_nonegg < 2:
                reason += ";fewer_than_2_non-egg_libraries(egg_coverage_is_dominated_by_genomic_DNA:_pairs_may_be_genomic)"
            elif len(uniq) >= MATE_MIN_FRAG and n_nonegg >= 2 and (mfam or (near_end and rd_near_end) or (c, mc) in tx_pairs):
                v = "contig_link_only"
                reason += (";mate_at_family_feature" if mfam else
                           (";both_reads_within_1kb_of_contig_ends" if (near_end and rd_near_end) else
                            ";contig_pair_joined_by_a_supporting_transcript_row"))
            elif len(uniq) >= MATE_MIN_FRAG:
                reason += ";fewer_than_2_libraries_or_mate_not_at_family_feature_or_contig_end"
            byl = frags.groupby("library").size()
            X = pd.concat([X, pd.DataFrame([dict(
                evidence_type="rnaseq_mate_pair_group", query="NA", query_type="RNAseq",
                source_library=";".join(sorted(set(g.library))), caveat_library="no", assembly="tsol_wbps",
                block_a=f"{c}:{int(rb) + 1}-{int(rb) + 1000}", block_a_ident=np.nan, block_a_query=f"reads_{rd_lo}-{rd_hi}",
                block_a_kind="read_bin",
                block_b=f"{mc}:{int(mb) + 1}-{int(mb) + 1000}", block_b_ident=np.nan, block_b_query="NA",
                block_b_kind="mates", breakpoint=f"{c}>{mc}", query_gap_nt=np.nan, query_overlap_nt=np.nan,
                gap_best_hits="NA", splice_dinuc_donor_side="NA", splice_dinuc_acceptor_side="NA", splice_call="NA",
                a_distance_to_contig_end=(min(rd_lo - 1, clen - rd_hi) if pd.notna(clen) else np.nan),
                b_distance_to_contig_end=(min(int(mb), mlen - int(mb) - 1000) if pd.notna(mlen) else np.nan),
                units_loci_a=";".join(fams), units_loci_b=";".join(mfam) or "none", best_single_contig_placement="NA",
                record_cds_on_both_sides="NA", same_gene_intact_on_one_contig="NA",
                library="by_library", n_reads_by_library=";".join(f"{k}:{v2}" for k, v2 in byl.items()),
                n_reads_total=len(frags), n_could_show_total=np.nan, verdict=v, verdict_reason=reason,
                link_status="read_link_note_only", tsol_mex_order=(mex_order(COL, c, mc) if v != "noise" else "NA"))])])
    # ---- soft-clip groups at exon boundaries whose clipped part maps to another contig
    SC, SH = d["rnaseq_softclip_groups"], d["softclip_hits"]
    MA = G.read_round1("intermediate/models_all.tsv")
    bounds = {}
    for m in MA.itertuples():
        for a, b in G.exons_from_str(m.cds_exons):
            bounds.setdefault(m.contig, set()).update({a, b})
    for r in d["junction_keys_counted"].itertuples():
        for c, x in ((r.contig_a, r.a_t1), (r.contig_a, r.a_t2), (r.contig_b, r.b_t1), (r.contig_b, r.b_t2)):
            bounds.setdefault(c, set()).add(int(x))
    for r in SC.itertuples():
        bset = bounds.get(r.contig, set())
        at_bound = any(abs(int(r.clip_pos) - x) <= 3 for x in bset)
        clen_c = CL.get(r.contig, np.nan)
        at_end = bool(int(r.clip_pos) <= 3 or (pd.notna(clen_c) and int(r.clip_pos) >= clen_c - 3))
        if str(r.features) == "NA":
            continue
        cid = f"{r.contig}|{r.clip_pos}|{r.clip_side}"
        h = SH[(SH.clip_id == cid)].sort_values(["bitscore", "contig", "sstart"], ascending=[False, True, True])
        h = h[(h.contig != r.contig) & (h.pident >= CLIP_MIN_PIDENT) & (h.length >= 0.9 * r.clip_len) & (h.length >= L.MIN_PIECE)]
        if h.empty:
            continue
        top = h.iloc[0]
        s1, s2 = sorted((int(top.sstart), int(top.send)))
        tfam = feat.hit(top.contig, s1, s2, FAM_FLANK)
        n_top = int((h.bitscore == top.bitscore).sum())
        if r.n_reads >= 2 and n_top == 1 and top.pident >= 98 and top.evalue <= CLIP_MAX_EVALUE:
            v = "contig_link_only"
        elif top.pident < 98 and top.evalue <= CLIP_MAX_EVALUE:
            v = "compatible_paralog_cross-hit"
        else:
            v = "noise"
        X = pd.concat([X, pd.DataFrame([dict(
            evidence_type="rnaseq_softclip_group", query="NA", query_type="RNAseq", source_library=r.reads_by_library,
            caveat_library="no", assembly="tsol_wbps", block_a=f"{r.contig}:{r.clip_pos}({r.clip_side}_clip)",
            block_a_ident=np.nan, block_a_query="NA", block_a_kind="clip_position",
            block_b=f"{top.contig}:{s1}-{s2}({'+' if int(top.send) >= int(top.sstart) else '-'})",
            block_b_ident=round(float(top.pident) / 100, 4), block_b_query=f"{int(top.qstart)}-{int(top.qend)}/{r.clip_len}",
            block_b_kind="clipped_part_hit", breakpoint=f"{r.contig}:{r.clip_pos}>{top.contig}:{s1}-{s2}",
            query_gap_nt=np.nan, query_overlap_nt=np.nan, gap_best_hits=f"n_equal_best_hits={n_top}",
            splice_dinuc_donor_side="NA", splice_dinuc_acceptor_side="NA", splice_call="NA",
            a_distance_to_contig_end=np.nan, b_distance_to_contig_end=np.nan, units_loci_a=r.features,
            units_loci_b=";".join(tfam) or "none", best_single_contig_placement="NA", record_cds_on_both_sides="NA",
            same_gene_intact_on_one_contig="NA", library="by_library",
            n_reads_by_library=r.reads_by_library, n_reads_total=int(r.n_reads), n_could_show_total=np.nan,
            verdict=v, verdict_reason=f"{'clip_at_model_exon_boundary' if at_bound else ('clip_at_contig_end' if at_end else 'clip_inside_family_region')};{int(r.n_reads)}_reads;hit_pident_{top.pident};evalue_{top.evalue:.2g};n_equal_best_{n_top}",
            link_status="read_link_note_only", tsol_mex_order=(mex_order(COL, r.contig, top.contig) if v != "noise" else "NA"))])])
    # gap rows sharing a supporting breakpoint
    m = (X.verdict == "noise") & X.breakpoint.isin(sup_keys) & X.splice_call.astype(str).str.contains("unaligned_gap")
    X.loc[m, "verdict"] = "supports_cross_contig_transcript"
    X.loc[m, "verdict_reason"] = "same_breakpoint_as_a_canonical_supporting_row(1-3_nt_unaligned_at_the_junction)"
    X.loc[m, "link_status"] = "inherits_the_canonical_rows_of_this_breakpoint(passes_F1)"
    m = (X.verdict == "noise") & X.breakpoint.isin(pe_keys) & X.splice_call.astype(str).str.contains("unaligned_gap")
    X.loc[m, "verdict"] = "paralog_exon_cross-hit_true_partner_not_in_tsol_wbps"
    X.loc[m, "verdict_reason"] = "same_breakpoint_as_a_canonical_row_that_fails_the_colinearity_test"
    X.loc[m, "link_status"] = "inherits_the_canonical_rows_of_this_breakpoint"
    for k in ("tsol_mex_order",):
        if k not in X.columns:
            X[k] = "NA"
    X["link_status"] = X["link_status"].fillna("not_applicable")
    ua, ub = [], []
    for r in X.itertuples():
        ca, a1, a2 = L.span_of(r.block_a)
        cb, b1, b2 = L.span_of(r.block_b)
        ua.append(";".join(UX.near(ca, a1, a2)) or "none")
        ub.append(";".join(UX.near(cb, b1, b2)) or "none")
    X["units_at_a"], X["units_at_b"] = ua, ub
    order = {"cDNA_split": 0, "cDNA_short_terminal_piece": 1, "genomic_record_split": 2, "EST_split": 3,
             "EST_short_terminal_piece": 4, "query_runs_off_contig_end": 5, "rnaseq_junction_spanning_reads": 6,
             "rnaseq_mate_pair_group": 7, "rnaseq_softclip_group": 8}
    X["_o"] = X.evidence_type.map(order)
    X = X.sort_values(["_o", "breakpoint", "query", "block_a"], kind="mergesort").drop(columns="_o").reset_index(drop=True)
    X.insert(0, "evidence_id", [f"X{i + 1:04d}" for i in range(len(X))])
    G.write_tsv(X, "r2_cross_contig_evidence.tsv")
    G.write_tsv(pd.DataFrame(segrows), "intermediate/r2_segments.tsv", sort=["query", "assembly", "q1", "q2", "contig"])
    # ---- EST examination (one row per examined EST)
    er = []
    for q in sorted(EST.index):
        b = B[(B["query"] == q) & (B.assembly == "tsol_wbps")]
        pr = b[b.tp == "P"]
        qlen = int(EST.length.get(q, 0) or 0)
        cov = set()
        for r in pr.itertuples():
            cov.update(range(int(r.q1), int(r.q2) + 1))
        sc = 0.0
        for aid, g in b.groupby("aln_id"):
            sc = max(sc, (int(g.aln_q2.iloc[0]) - int(g.aln_q1.iloc[0]) + 1) / max(1, qlen))
        pc = P[(P["query"] == q) & (P.assembly == "tsol_wbps")]
        ph = H[H.piece_id.isin(set(pc.piece_id)) & (H.pident >= 95) & (H.length >= L.MIN_PIECE)]
        xr = X[(X["query"] == q)]
        er.append(dict(accession=q, length=qlen, clone_lib=EST.clone_lib.get(q), caveat_library=(
            "yes" if str(EST.est_stage_caveat.get(q, "")) not in ("", "nan", "NA") else "no"),
            n_primary_alignments_wbps=int(pr.aln_id.nunique()), primary_contigs=";".join(sorted(set(pr.contig))) or "none",
            query_coverage_primary=round(len(cov) / max(1, qlen), 4), best_single_alignment_coverage=round(sc, 4),
            n_unaligned_pieces_ge15=int((~pc.low_complexity.astype(bool)).sum()),
            n_pieces_low_complexity_not_searched=int(pc.low_complexity.astype(bool).sum()),
            n_pieces_with_hit_ge95pct=int(ph.piece_id.nunique()),
            evidence_ids=";".join(xr.evidence_id) or "none",
            verdicts=";".join(sorted(set(xr.verdict))) or "single_contig_or_unsplit"))
    G.write_tsv(pd.DataFrame(er), "r2_est_examination.tsv", sort=["accession"])
    print(X.groupby(["evidence_type", "verdict"]).size().to_string(), file=sys.stderr)


if __name__ == "__main__":
    main()
