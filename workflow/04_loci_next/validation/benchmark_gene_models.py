#!/usr/bin/env python3
"""Genome-wide benchmark of the locus caller against annotated gene models (WBPS19), independent of the search.

Truth set A ("pfam_ga"): protein-coding genes whose protein carries a Pfam domain at the GA threshold
(`results/domains/<ds>.pfam.tsv`) belonging to a Pfam-defined adhesion family (`b_route == yes` and non-empty
`pfam_accessions` in config/adhesion_families.tsv). A gene's family set = all such families whose Pfam it carries.
Truth sets B/C ("adhesome_permissive"/"adhesome_strict"): the canonical adhesome genes of
results/integrated/tsol_adhesome_master.tsv (row_type adhesome_gene; in_permissive / in_strict); family set = `families`.

Definitions (all on the same strand; loci of a locus set S = all / clean / hc_v0 / hc_v1 / hc_v2):
  * gene found (any)   : >= 1 nt of the locus's aligned segments (`segments`) inside the gene's CDS (longest-CDS transcript)
  * right family strict: the locus `family` is in the gene's family set
  * right family lenient: the locus `family` is in the union of LENIENT[f] over the gene's families (see LENIENT)
  * cds_cov            : CDS bases covered by the union of segments of the gene's S-loci / CDS bases (0 if missed)
  * split              : gene CDS overlapped by >= 2 S-loci;  merge: S-locus overlapping CDS of >= 2 protein-coding genes
  * exon recovered     : >= 1 nt of the exon covered by S-locus segments ("any") / >= 50 % of its bases ("half")
  * gene-end deltas    : for 1:1 pairs (gene has exactly 1 S-locus and that locus overlaps no other gene's CDS);
                         5' delta = distance from CDS start (start codon side) to locus footprint end on that side,
                         positive = locus truncated (starts inside the CDS), negative = locus extends beyond the CDS.
  * splice deltas      : for every internal CDS exon boundary of found genes covered by exactly one locus segment:
                         segment end - exon end on that side, positive = segment runs into the intron.
                         (bench_boundary: frac_signed_gt30 / frac_signed_lt_minus30 use these sign conventions, i.e. for
                         gene ends > 30 = truncated, for splice sites > 30 = runs into the intron; gene_both_ends =
                         max(|5'|, |3'|) per pair. Note the WBPS CDS includes the stop codon: a perfect locus ends 3 nt early.)
Missed genes: truth genes without any locus (set `all`), reason derived from the HSP table (streamed, restricted to the
genes), plus genes found only by flagged loci (set `clean`).
Novel clean loci classes (first match): antisense_or_misannotated_strand (CDS of an annotated gene on the opposite
strand overlaps the locus segments) > TE_derived (TE regex on the best / top-10 target descriptions, TE Pfam on those
targets or on the translated locus, or >= 50 % of the locus segments in WBPS repeatmasker repeat_region features) >
not_domain_scanned > unannotated_gene_with_intact_domain (GA Pfam domain on the translated locus, no frameshift/stop,
best-chain tcov >= 0.3) > pseudogene_or_fragment (frameshift/stop, contig edge, or a domain with tcov < 0.3) >
homology_supported_no_pfam_domain (tcov >= 0.3 and >= 3 support clusters) > low_evidence (rest).
Precision: loci of S by annotate_loci status (annotated / partially_annotated / novel), novel split into
antisense_only (novel, opposite-strand CDS overlap) and novel; family precision of annotated loci in Pfam-defined
families = their gene carries a GA Pfam of that family (strict) / of a family in LENIENT[family] (lenient).
Every summary is split by region: pilot contigs / rest / all.
"""
from __future__ import annotations

import argparse
import re
import subprocess
import sys
import time
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np
import pandas as pd

sys.dont_write_bytecode = True
sys.path.insert(0, str(Path(__file__).resolve().parent))
import bench_lib as B  # noqa: E402

REPO = Path(__file__).resolve().parents[3]

# lenient family mapping: gene family -> locus families accepted (validate_loci.py HEADLINE lenient sets for
# fn3 / cadherin / lectin_ctype; symmetric relatives added for protocadherin, igsf, laminin, egf; others = itself)
LENIENT = {
    "fn3": {"fn3", "igsf", "cam_named", "protocadherin", "cadherin", "adhesion_gpcr", "laminin", "taeniid_onco_antigen",
            "fibronectin_matrix", "icam"},
    "cadherin": {"cadherin", "protocadherin"},
    "protocadherin": {"protocadherin", "cadherin"},
    "lectin_ctype": {"lectin_ctype", "selectin"},
    "igsf": {"igsf", "cam_named", "icam", "fn3"},
    "laminin": {"laminin", "egf"},
    "egf": {"egf", "laminin"},
}


def lenient_of(fams) -> set:
    out = set()
    for f in fams:
        out |= LENIENT.get(f, {f})
    return out


def region_of(contig, pilot):
    return "pilot" if contig in pilot else "rest"


REGIONS = ("all", "pilot", "rest")


# ----------------------------------------------------------------------------------------------------------------
def gene_tables(genes, truth, L, gene_loci, locus_genes, pilot, sets=B.LOCUS_SETS):
    """per (truth gene, locus set) rows: found any/strict/lenient, cds_cov, n_loci, loci."""
    fam = L.set_index("locus_id").family.astype(str).to_dict()
    segs = L.set_index("locus_id").segs.to_dict()
    masks = {s: set(L.locus_id[B.locus_mask(L, s)]) for s in sets}
    rows = []
    for gid, gf in truth.items():
        g = genes[gid]
        gl = gene_loci.get(gid, {})
        for s in sets:
            ls = sorted(l for l in gl if l in masks[s])
            lf = [fam[l] for l in ls]
            cov = B.overlap_bp(B.merge([iv for l in ls for iv in segs[l]]), g["cds"]) / g["cds_bp"] if ls else 0.0
            rows.append(dict(gene_id=gid, contig=g["contig"], region=region_of(g["contig"], pilot), strand=g["strand"],
                             start=g["start"], end=g["end"], cds_bp=g["cds_bp"], n_cds_exons=len(g["cds"]),
                             gene_families=";".join(sorted(gf)), locus_set=s, n_loci=len(ls), loci=",".join(ls),
                             locus_families=",".join(lf), found_any=bool(ls),
                             found_strict=any(f in gf for f in lf), found_lenient=any(f in lenient_of(gf) for f in lf),
                             cds_cov=round(cov, 4), split=len(ls) >= 2,
                             merged_locus=any(len(locus_genes.get(l, {})) >= 2 for l in ls)))
    return pd.DataFrame(rows)


def recall_summary(G: pd.DataFrame, truth_name: str):
    rows = []
    fam_rows = G.assign(family=G.gene_families.str.split(";")).explode("family")
    for fam_label, D in [("ALL", G)] + sorted(fam_rows.groupby("family")):
        for (s, reg), d in _by_region(D):
            n = len(d)
            if not n:
                continue
            f = d[d.found_any]
            rows.append(dict(truth_set=truth_name, family=fam_label, locus_set=s, region=reg, n_genes=n,
                             found_any=int(d.found_any.sum()), found_strict=int(d.found_strict.sum()),
                             found_lenient=int(d.found_lenient.sum()),
                             recall_any=round(d.found_any.mean(), 4), recall_strict=round(d.found_strict.mean(), 4),
                             recall_lenient=round(d.found_lenient.mean(), 4),
                             cds_cov_mean_all=round(d.cds_cov.mean(), 4), cds_cov_median_found=round(f.cds_cov.median(), 4) if len(f) else np.nan,
                             n_split=int(d.split.sum()), split_rate_found=round(d.split.sum() / len(f), 4) if len(f) else np.nan,
                             n_found_by_merged_locus=int(d.merged_locus.sum())))
    return rows


def _by_region(D):
    for s, d in D.groupby("locus_set", sort=False):
        yield (s, "all"), d
        for reg in ("pilot", "rest"):
            yield (s, reg), d[d.region == reg]


def exon_tables(genes, truth, L, gene_loci, pilot, sets=B.LOCUS_SETS):
    segs = L.set_index("locus_id").segs.to_dict()
    masks = {s: set(L.locus_id[B.locus_mask(L, s)]) for s in sets}
    rows, brows = [], []
    for gid in truth:
        g = genes[gid]
        ex = B.exon_rows(g)
        gl = gene_loci.get(gid, {})
        for s in sets:
            ls = [l for l in gl if l in masks[s]]
            u = B.merge([iv for l in ls for iv in segs[l]])
            for e in ex:
                ov = B.overlap_bp(u, [(e["exon_start"], e["exon_end"])])
                rows.append(dict(e, contig=g["contig"], region=region_of(g["contig"], pilot), locus_set=s, gene_found=bool(ls),
                                 covered_bp=ov, recovered_any=ov > 0, recovered_half=ov >= 0.5 * e["length"]))
            if not ls:
                continue
            # splice-boundary deltas: exon covered by exactly one locus segment
            raw = [iv for l in ls for iv in segs[l]]
            for e in ex:
                hit = [iv for iv in raw if iv[0] <= e["exon_end"] and iv[1] >= e["exon_start"]]
                if len(hit) != 1:
                    continue
                ss, se = hit[0]
                left_is_splice = e["exon_start"] != g["cds"][0][0]
                right_is_splice = e["exon_end"] != g["cds"][-1][1]
                for side, ok, d in (("left", left_is_splice, e["exon_start"] - ss), ("right", right_is_splice, se - e["exon_end"])):
                    if not ok:
                        continue
                    # donor/acceptor naming in transcript orientation
                    kind = ("acceptor" if side == "left" else "donor") if g["strand"] == "+" else ("donor" if side == "left" else "acceptor")
                    brows.append(dict(gene_id=gid, locus_set=s, region=region_of(g["contig"], pilot), exon_rank=e["exon_rank"],
                                      exon_len=e["length"], kind=f"splice_{kind}", delta_signed=d))
    return pd.DataFrame(rows), pd.DataFrame(brows)


def exon_summary(E: pd.DataFrame):
    rows = []
    for (s, reg), d in _by_region(E):
        for pos in ("all", "first", "last", "internal", "single", "first_or_last"):
            dp = d if pos == "all" else (d[d.position.isin(["first", "last"])] if pos == "first_or_last" else d[d.position == pos])
            for lc in ("all",) + B.LEN_CLASSES:
                x = dp if lc == "all" else dp[dp.len_class == lc]
                if not len(x):
                    continue
                xf = x[x.gene_found]
                rows.append(dict(locus_set=s, region=reg, position=pos, len_class=lc, n_exons=len(x),
                                 recovered_any=int(x.recovered_any.sum()), recall_any=round(x.recovered_any.mean(), 4),
                                 recall_half=round(x.recovered_half.mean(), 4),
                                 n_exons_found_genes=len(xf), recall_any_found_genes=round(xf.recovered_any.mean(), 4) if len(xf) else np.nan,
                                 recall_half_found_genes=round(xf.recovered_half.mean(), 4) if len(xf) else np.nan))
    return rows


def boundary_pairs(genes, truth, L, gene_loci, locus_genes, pilot, sets=B.LOCUS_SETS):
    Lx = L.set_index("locus_id")
    masks = {s: set(L.locus_id[B.locus_mask(L, s)]) for s in sets}
    rows = []
    for gid in truth:
        g = genes[gid]
        cs, ce = g["cds"][0][0], g["cds"][-1][1]
        for s in sets:
            ls = [l for l in gene_loci.get(gid, {}) if l in masks[s]]
            if len(ls) != 1 or len(locus_genes.get(ls[0], {})) != 1:
                continue
            r = Lx.loc[ls[0]]
            ls_, le_ = int(r.start), int(r.end)
            if g["strand"] == "+":
                d5, d3 = ls_ - cs, ce - le_
            else:
                d5, d3 = ce - le_, ls_ - cs
            rows.append(dict(gene_id=gid, locus_id=ls[0], locus_set=s, region=region_of(g["contig"], pilot), strand=g["strand"],
                             cds_start=cs, cds_end=ce, locus_start=ls_, locus_end=le_, delta5_signed=d5, delta3_signed=d3,
                             n_cds_exons=len(g["cds"]), locus_n_segments=len(r.segs), family=r.family))
    return pd.DataFrame(rows)


def boundary_summary(P: pd.DataFrame, S: pd.DataFrame):
    rows = []
    if len(P):
        long = pd.concat([P.assign(kind="gene_5prime", delta_signed=P.delta5_signed),
                          P.assign(kind="gene_3prime", delta_signed=P.delta3_signed)])[["locus_set", "region", "kind", "delta_signed"]]
    else:
        long = pd.DataFrame(columns=["locus_set", "region", "kind", "delta_signed"])
    allb = pd.concat([long, S[["locus_set", "region", "kind", "delta_signed"]] if len(S) else long.iloc[:0]])
    if len(P):
        both = P.assign(kind="gene_both_ends", delta_signed=np.maximum(P.delta5_signed.abs(), P.delta3_signed.abs()))
        allb = pd.concat([allb, both[["locus_set", "region", "kind", "delta_signed"]]])
    for (s, reg), d in _by_region(allb):
        for kind, x in d.groupby("kind"):
            v = x.delta_signed.astype(float)
            rows.append(dict(locus_set=s, region=reg, kind=kind, n=len(v), abs_median=float(v.abs().median()),
                             abs_q75=float(v.abs().quantile(.75)), abs_q90=float(v.abs().quantile(.9)),
                             frac_abs_le_0=round(float((v.abs() == 0).mean()), 4), frac_abs_le_30=B.frac_le(v, 30),
                             frac_abs_le_90=B.frac_le(v, 90), frac_abs_le_300=B.frac_le(v, 300),
                             frac_signed_gt30=round(float((v > 30).mean()), 4) if kind != "gene_both_ends" else np.nan,
                             frac_signed_lt_minus30=round(float((v < -30).mean()), 4) if kind != "gene_both_ends" else np.nan))
    return rows


# ----------------------------------------------------------------------------------------------------------------
def load_chains(path, loci_ids):
    cols = ["contig", "strand", "target", "gstart", "gend", "segments", "tsegments", "tlen", "sum_bits", "chain_tcov",
            "tstart_min", "tend_max", "locus_id", "bridging"]
    C = pd.read_csv(path, sep="\t", usecols=lambda c: c in cols, low_memory=False)
    C = C[C.locus_id.isin(loci_ids)].copy()
    C["bridging"] = B.as_bool(C.bridging)
    return C


def _trange_in(chain_row, ivs):
    """target interval (min,max) of the chain's HSP segments that overlap the genomic intervals ivs."""
    gs = B.parse_segs(chain_row.segments)
    ts = B.parse_segs(chain_row.tsegments)
    if chain_row.strand == "-":  # chains.tsv lists genomic segments ascending and target segments ascending
        ts = ts[::-1]
    sel = [t for g, t in zip(gs, ts) if B.overlap_bp([g], ivs) > 0]
    if not sel:
        return None
    return min(t[0] for t in sel), max(t[1] for t in sel)


def classify_splits(G, genes, L, chains, max_intron=10000, lset="clean"):
    """for genes covered by >= 2 loci of `lset`: whose fault?"""
    out = []
    Lx = L.set_index("locus_id")
    d = G[(G.locus_set == lset) & G.split]
    for r in d.itertuples(index=False):
        g = genes[r.gene_id]
        ls = sorted(r.loci.split(","), key=lambda l: Lx.loc[l, "start"])
        if g["strand"] == "-":
            ls = ls[::-1]  # transcript order
        verdicts, evid = [], []
        for a, b in zip(ls, ls[1:]):
            ca = chains[(chains.locus_id == a) & ~chains.bridging]
            cb = chains[(chains.locus_id == b) & ~chains.bridging]
            shared = set(ca.target) & set(cb.target)
            # genomic gap between the two loci inside the gene, and gene introns there
            lo = min(Lx.loc[a, "end"], Lx.loc[b, "end"])
            hi = max(Lx.loc[a, "start"], Lx.loc[b, "start"])
            introns = [(e1 + 1, s2 - 1) for (s1, e1), (s2, e2) in zip(g["cds"], g["cds"][1:])]
            big = [i for i in introns if i[1] - i[0] + 1 > max_intron and i[0] >= lo - 1 and i[1] <= hi + 1]
            coll = rep = 0
            for t in shared:
                ra = ca[ca.target == t].sort_values("sum_bits", ascending=False).iloc[0]
                rb = cb[cb.target == t].sort_values("sum_bits", ascending=False).iloc[0]
                if ra.tend_max <= rb.tstart_min + 15:
                    coll += 1
                elif min(ra.tend_max, rb.tend_max) - max(ra.tstart_min, rb.tstart_min) > 15:
                    rep += 1
            if big:
                v = "caller_limit_gene_intron_gt_max_intron"
            elif rep and hi - lo < 0:
                # same-strand loci with overlapping footprints whose shared targets align the same target region in
                # both: the over-merge guard tiled one gene with internal repeats (or a gene model fusing tandem copies)
                v = "caller_probable_tile_split_of_repeat_gene(or_annotation_fused_tandem_copies)"
            elif coll:
                v = "caller_error_same_target_collinear_not_chained"
            elif rep:
                v = "ambiguous_same_target_region_twice(repeat_domains_or_annotation_fused_tandem_copies)"
            elif not shared:
                v = "caller_known_limitation_different_targets(multidomain)_or_annotation_fused_genes"
            else:
                v = "ambiguous_shared_target_noncollinear"
            verdicts.append(v)
            evid.append(f"{a}|{b}: shared_targets={len(shared)} collinear={coll} overlapping_trange={rep} gap_nt={hi - lo} "
                        f"big_introns={len(big)} best_targets={Lx.loc[a, 'best_target']}/{Lx.loc[b, 'best_target']}")
        fault = "caller" if any(v.startswith("caller_error") or v.startswith("caller_limit") for v in verdicts) else \
            ("caller_probable" if any(v.startswith("caller_probable") for v in verdicts) else
             ("caller_known_limitation_or_annotation" if all(v.startswith("caller_known") for v in verdicts) else "ambiguous"))
        out.append(dict(gene_id=r.gene_id, contig=r.contig, region=r.region, strand=r.strand, start=r.start, end=r.end,
                        cds_bp=r.cds_bp, n_cds_exons=r.n_cds_exons, gene_families=r.gene_families, loci=",".join(ls),
                        locus_families=r.locus_families, verdicts=";".join(verdicts), fault=fault, evidence=" || ".join(evid)))
    return pd.DataFrame(out)


def classify_merges(L, genes, locus_genes, chains, truth, lset_mask, gene_map_len=None):
    """for loci overlapping CDS of >= 2 genes (and >= 1 truth gene): annotation split vs caller merge."""
    out = []
    Lx = L.set_index("locus_id")
    for lid in L.locus_id[lset_mask]:
        gs = locus_genes.get(lid, {})
        if len(gs) < 2 or not (set(gs) & set(truth)):
            continue
        c = chains[(chains.locus_id == lid) & ~chains.bridging].sort_values("sum_bits", ascending=False)
        if not len(c):
            continue
        best = c.iloc[0]
        gl = sorted(gs, key=lambda x: genes[x]["start"])
        if genes[gl[0]]["strand"] == "-":
            gl = gl[::-1]
        tr = [_trange_in(best, genes[x]["cds"]) for x in gl]
        spanned = [x for x, t in zip(gl, tr) if t]
        collinear = len(spanned) >= 2 and all(t1[1] <= t2[0] + 15 for t1, t2 in zip([t for t in tr if t], [t for t in tr if t][1:]))
        # do other chains reach genes the best chain does not?
        other = set()
        for ch in c.iloc[1:].itertuples(index=False):
            for x in gl:
                if x not in spanned and _trange_in(ch, genes[x]["cds"]):
                    other.add(x)
        prot = [genes[x]["cds_bp"] // 3 for x in gl]
        tlen = int(best.tlen)
        if len(spanned) >= 2 and collinear:
            v = "one_target_spans_genes_collinearly"
            fault = "annotation_probable(gene_model_split)" if sum(prot) <= 1.3 * tlen else "ambiguous(gene_proteins_longer_than_target)"
        elif len(spanned) >= 2:
            v = "best_chain_spans_genes_noncollinear"
            fault = "ambiguous"
        else:
            v = "different_chains_joined_by_exon_overlap"
            fault = "caller_probable(cluster_merge)"
        out.append(dict(locus_id=lid, contig=Lx.loc[lid, "contig"], strand=Lx.loc[lid, "strand"], start=Lx.loc[lid, "start"],
                        end=Lx.loc[lid, "end"], region=Lx.loc[lid, "region"] if "region" in Lx else "",
                        family=Lx.loc[lid, "family"], best_target=best.target, best_target_len=tlen, best_chain_tcov=best.chain_tcov,
                        genes=",".join(gl), truth_genes=",".join(x for x in gl if x in truth), gene_cds_bp=",".join(str(genes[x]["cds_bp"]) for x in gl),
                        gene_protein_aa=",".join(map(str, prot)), best_chain_target_ranges_per_gene=";".join(f"{x}:{t[0]}-{t[1]}" if t else f"{x}:none" for x, t in zip(gl, tr)),
                        genes_reached_only_by_other_chains=",".join(sorted(other)), verdict=v, fault=fault))
    return pd.DataFrame(out)


# ----------------------------------------------------------------------------------------------------------------
def stream_hits(hit_files, truth_genes: dict, params: dict, chunksize=1_000_000):
    """per truth gene: same/opposite-strand HSPs overlapping its CDS; anchor-rule passes (rule of params.json)."""
    by = defaultdict(list)
    for g in truth_genes.values():
        by[g["contig"]].append(g)
    stat = {gid: dict(n_hsp_same=0, n_hsp_opp=0, max_bits_same=0.0, max_bits_opp=0.0, n_anchor_bits_or_e=0, n_anchor_full=0)
            for gid in truth_genes}
    mode = params.get("anchor_mode", "bits")
    mb, me = float(params.get("min_bits") or 63), float(params.get("evalue") or 1e-10)
    mp, ml = float(params.get("min_pident") or 30), float(params.get("min_alnlen") or 50)
    # original code (workflow/04_loci, params without anchor_mode): `min_bits` was the optional extra bit filter
    emb = params.get("evalue_mode_min_bits") if "evalue_mode_min_bits" in params else \
        (params.get("min_bits") if mode == "evalue" else None)
    cols = ["query", "evalue", "bits", "pident", "alnlen", "qstart", "qend"]
    for f in hit_files:
        for ch in pd.read_csv(f, sep="\t", usecols=cols, chunksize=chunksize, dtype={"query": str}):
            ch = ch[ch["query"].isin(by.keys())]
            if not len(ch):
                continue
            lo = np.minimum(ch.qstart.values, ch.qend.values)
            hi = np.maximum(ch.qstart.values, ch.qend.values)
            st = np.where(ch.qstart.values > ch.qend.values, "-", "+")
            ch = ch.assign(lo=lo, hi=hi, st=st)
            for contig, d in ch.groupby("query"):
                for g in by[contig]:
                    m = (d.lo.values <= g["cds"][-1][1]) & (d.hi.values >= g["cds"][0][0])
                    if not m.any():
                        continue
                    x = d[m]
                    keep = [B.overlap_bp([(a, b)], g["cds"]) > 0 for a, b in zip(x.lo, x.hi)]
                    x = x[keep]
                    if not len(x):
                        continue
                    s = stat[g["gene_id"]]
                    same = x[x.st == g["strand"]]
                    opp = x[x.st != g["strand"]]
                    s["n_hsp_same"] += len(same)
                    s["n_hsp_opp"] += len(opp)
                    if len(same):
                        s["max_bits_same"] = max(s["max_bits_same"], float(same.bits.max()))
                        prim = (same.bits >= mb) if mode == "bits" else ((same.evalue <= me) & ((same.bits >= float(emb)) if emb else True))
                        s["n_anchor_bits_or_e"] += int(prim.sum())
                        s["n_anchor_full"] += int((prim & (same.pident >= mp) & (same.alnlen >= ml)).sum())
                    if len(opp):
                        s["max_bits_opp"] = max(s["max_bits_opp"], float(opp.bits.max()))
    return stat


def missed_table(G, genes, truth, L, gene_loci, foot, anti_by_gene, stat, mito, params):
    rows = []
    Lx = L.set_index("locus_id")
    all_found = set(G[(G.locus_set == "all") & G.found_any].gene_id)
    clean_found = set(G[(G.locus_set == "clean") & G.found_any].gene_id)
    for gid in truth:
        if gid in clean_found:
            continue
        g = genes[gid]
        s = stat.get(gid, {}) if stat is not None else {}
        maxex = max(e - b + 1 for b, e in g["cds"])
        reasons = []
        if gid in all_found:
            fl = []
            for l in gene_loci.get(gid, {}):
                r = Lx.loc[l]
                fl.append(f"{l}:" + "+".join(f for f in B.FLAG_COLS if r[f]))
            level = "found_only_by_flagged_loci"
            reasons.append("only_flagged_loci(" + ",".join(fl) + ")")
        else:
            level = "no_locus"
            if g["contig"] in mito:
                reasons.append("mito_contig")
            if stat is None:
                reasons.append("hit_table_not_read")
            elif s["n_hsp_same"] == 0 and s["n_hsp_opp"] == 0:
                reasons.append("no_hsp_on_either_strand")
            elif s["n_hsp_same"] == 0:
                reasons.append(f"hsps_only_on_opposite_strand(max_bits={s['max_bits_opp']:.0f})")
            elif s["n_anchor_bits_or_e"] == 0:
                reasons.append(f"same_strand_hsps_below_anchor_score(n={s['n_hsp_same']},max_bits={s['max_bits_same']:.0f})")
            elif s["n_anchor_full"] == 0:
                reasons.append(f"anchor_score_ok_but_pident_or_alnlen_fails(max_bits={s['max_bits_same']:.0f})")
            else:
                reasons.append(f"anchor_hsp_present_but_no_cds_locus(n_anchor={s['n_anchor_full']})")
            if foot.get(gid):
                reasons.append("same_strand_locus_in_gene_span_outside_cds(" + ",".join(sorted(foot[gid])) + ")")
            if anti_by_gene.get(gid):
                reasons.append("locus_on_opposite_strand(" + ",".join(sorted(anti_by_gene[gid])) + ")")
        if maxex < 90:
            reasons.append("only_short_exons(<90nt)")
        rows.append(dict(gene_id=gid, contig=g["contig"], region=region_of(g["contig"], set()), strand=g["strand"],
                         start=g["start"], end=g["end"], cds_bp=g["cds_bp"], n_cds_exons=len(g["cds"]), longest_exon=maxex,
                         gene_families=";".join(sorted(truth[gid])), level=level,
                         n_hsp_same_strand=s.get("n_hsp_same"), max_bits_same_strand=s.get("max_bits_same"),
                         n_anchor_passing=s.get("n_anchor_full"), n_hsp_opposite=s.get("n_hsp_opp"),
                         reason_primary=reasons[0] if reasons else "", reasons=";".join(reasons)))
    return pd.DataFrame(rows)


# ----------------------------------------------------------------------------------------------------------------
def precision_tables(L, genes, gene_dom, fam_pf, anti, pilot, sets=("all", "clean", "hc_v0", "hc_v1", "hc_v2"), pf_fams=None):
    rows, frows = [], []
    st = L.annotation_status.astype(str)
    antisense_only = st.eq("novel") & L.locus_id.map(lambda l: bool(anti.get(l)))
    cat = np.where(antisense_only, "antisense_only", st)
    L = L.assign(cat=cat)
    if pf_fams is None:
        pf_fams = {f for f, s in fam_pf.items() if s}
    for s in sets:
        m = B.locus_mask(L, s)
        for reg in REGIONS:
            d = L[m & ((L.region == reg) if reg != "all" else True)]
            if not len(d):
                continue
            c = Counter(d.cat)
            rows.append(dict(locus_set=s, region=reg, n_loci=len(d), annotated=c.get("annotated", 0),
                             partially_annotated=c.get("partially_annotated", 0), antisense_only=c.get("antisense_only", 0),
                             novel=c.get("novel", 0), frac_annotated=round(c.get("annotated", 0) / len(d), 4),
                             frac_annotated_or_partial=round((c.get("annotated", 0) + c.get("partially_annotated", 0)) / len(d), 4),
                             frac_novel_incl_antisense=round((c.get("novel", 0) + c.get("antisense_only", 0)) / len(d), 4)))
            ann = d[(d.cat == "annotated") & d.family.isin(pf_fams)]
            for fam_label, x in [("ALL_pfam_defined", ann)] + sorted(ann.groupby("family")):
                if not len(x):
                    continue
                ok_s = ok_l = 0
                for r in x.itertuples(index=False):
                    gl = [g.replace("gene:", "") for g in str(r.gene_ids).split(",") if g and g != "nan"]
                    doms = set().union(*[gene_dom.get(g, set()) for g in gl]) if gl else set()
                    ok_s += bool(doms & fam_pf.get(r.family, set()))
                    ok_l += bool(doms & set().union(*[fam_pf.get(f, set()) for f in lenient_of({r.family})]))
                frows.append(dict(locus_set=s, region=reg, family=fam_label, n_annotated_loci=len(x), gene_has_family_pfam_strict=ok_s,
                                  gene_has_family_pfam_lenient=ok_l, family_precision_strict=round(ok_s / len(x), 4),
                                  family_precision_lenient=round(ok_l / len(x), 4)))
    return pd.DataFrame(rows), pd.DataFrame(frows), L


def confusion(G, lset="clean"):
    d = G[G.locus_set == lset]
    rows = Counter()
    for r in d.itertuples(index=False):
        lf = r.locus_families.split(",") if r.locus_families else ["NOT_FOUND"]
        for gf in r.gene_families.split(";"):
            for f in set(lf):
                rows[(gf, f)] += 1
    out = pd.DataFrame([dict(gene_family=a, locus_family=b, n_genes=n) for (a, b), n in rows.items()])
    if len(out):
        out["agree_strict"] = out.gene_family == out.locus_family
        out["agree_lenient"] = [b in lenient_of({a}) for a, b in zip(out.gene_family, out.locus_family)]
        out = out.sort_values(["gene_family", "n_genes"], ascending=[True, False])
    return out


# ----------------------------------------------------------------------------------------------------------------
def run_locus_domains(L_sub, chains_path, prefix, genome, workdir: Path, families):
    """run the 04_loci_next locus_domains.py copy (one hmmer thread) on a subset, in a bench work directory."""
    workdir.mkdir(parents=True, exist_ok=True)
    cols = [c for c in L_sub.columns if c not in ("segs", "cat")]
    L_sub[cols].to_csv(workdir / f"{prefix}.loci.tsv", sep="\t", index=False)
    C = pd.read_csv(chains_path, sep="\t", usecols=["locus_id", "segments", "bridging"], low_memory=False)
    C[C.locus_id.isin(set(L_sub.locus_id))].to_csv(workdir / f"{prefix}.chains.tsv", sep="\t", index=False)
    t0 = time.time()
    cmd = [sys.executable, "-B", str(REPO / "workflow/04_loci_next/locus_domains.py"), "--dataset", prefix, "--genome", str(genome),
           "--loci-dir", str(workdir), "--cpus", "1", "--families", str(families)]
    subprocess.run(cmd, check=True)
    return pd.read_csv(workdir / f"{prefix}.locus_domains.tsv", sep="\t"), time.time() - t0


def _support(r):
    """support clusters (bits runs) or, when absent (evalue runs without --support-clusters), non-self targets."""
    v = pd.to_numeric(getattr(r, "n_nonself_clusters", np.nan), errors="coerce")
    return float(r.n_nonself_targets) if pd.isna(v) else float(v)


def novel_table(L, anti, rep, chains, meta_pfam, meta_desc, ldom):
    rows = []
    for r in L.itertuples(index=False):
        c = chains[(chains.locus_id == r.locus_id) & ~chains.bridging].sort_values("sum_bits", ascending=False)
        tg = list(dict.fromkeys(c.target))[:10]
        te_desc = [t for t in tg if B.TE_RX.search(str(meta_desc.get(t, "")))]
        te_pf = [t for t in tg if set(str(meta_pfam.get(t, "")).replace(",", ";").split(";")) & B.TE_PFAM]
        rp = B.overlap_bp(r.segs, rep.get(r.contig, [])) / max(1, B.total_bp(r.segs))
        dom = ldom.get(r.locus_id) if ldom is not None else None
        has_dom = None if dom is None else bool(isinstance(dom.get("pfam_accessions"), str) and dom.get("pfam_accessions"))
        loc_te = bool(dom is not None and isinstance(dom.get("pfam_accessions"), str) and set(dom["pfam_accessions"].split(";")) & B.TE_PFAM)
        te = bool(B.TE_RX.search(str(r.best_target_description)) or te_desc or te_pf or loc_te or rp >= 0.5)
        if anti.get(r.locus_id):
            cls = "antisense_or_misannotated_strand"
        elif te:
            cls = "TE_derived"
        elif has_dom is None:
            cls = "not_domain_scanned"
        elif has_dom and not r.frame_shift_or_stop and float(r.best_chain_tcov) >= 0.3:
            cls = "unannotated_gene_with_intact_domain"
        elif r.frame_shift_or_stop or r.partial_at_contig_edge or has_dom:
            cls = "pseudogene_or_fragment"
        elif float(r.best_chain_tcov) >= 0.3 and _support(r) >= 3:
            cls = "homology_supported_no_pfam_domain"
        else:
            cls = "low_evidence"
        rows.append(dict(locus_id=r.locus_id, contig=r.contig, start=r.start, end=r.end, strand=r.strand, region=r.region,
                         family=r.family, best_target=r.best_target, best_target_description=r.best_target_description,
                         best_target_organism=r.best_target_organism, taxon_group_best=r.taxon_group_best,
                         best_chain_bits=r.best_chain_bits, best_chain_tcov=r.best_chain_tcov,
                         n_nonself_targets=r.n_nonself_targets, n_nonself_clusters=getattr(r, "n_nonself_clusters", np.nan),
                         high_confidence_v0=r.high_confidence_v0, high_confidence_v1=r.high_confidence_v1, high_confidence_v2=r.high_confidence_v2,
                         frame_shift_or_stop=r.frame_shift_or_stop, partial_at_contig_edge=r.partial_at_contig_edge,
                         antisense_genes=",".join(sorted(anti.get(r.locus_id, {}))), repeatmasker_frac=round(rp, 3),
                         te_hint_desc=",".join(te_desc), te_hint_target_pfam=",".join(te_pf), te_hint_locus_pfam=loc_te,
                         locus_pfam=None if dom is None else dom.get("pfam_architecture"),
                         locus_pfam_acc=None if dom is None else dom.get("pfam_accessions"),
                         locus_protein_aa=None if dom is None else dom.get("protein_aa"), novel_class=cls))
    return pd.DataFrame(rows)


# ----------------------------------------------------------------------------------------------------------------
def sweep_rows(sweep_dir: Path, prefix, genes, truth, pilot, gene_dom, fam_pf, covered, broute=None):
    rows = []
    for d in sorted(p for p in Path(sweep_dir).iterdir() if p.is_dir()):
        f = d / f"{prefix}.loci_annotated.tsv"
        if not f.exists():
            continue
        L = B.prepare_loci(pd.read_csv(f, sep="\t", low_memory=False))
        if covered:
            L = L[L.contig.isin(covered)]
        if "region" not in L:
            L["region"] = [region_of(c, pilot) for c in L.contig]
        gl, lg, anti, _ = B.overlap_index(genes, L)
        sets = ("all", "clean", "hc_v1")
        G = gene_tables(genes, truth, L, gl, lg, pilot, sets=sets)
        P, F, _ = precision_tables(L, genes, gene_dom, fam_pf, anti, pilot, sets=sets, pf_fams=broute)
        m = re.match(r"anchor_(bits|evalue)_(.+)", d.name)
        for s in sets:
            for reg in REGIONS:
                g = G[(G.locus_set == s) & ((G.region == reg) if reg != "all" else True)]
                p = P[(P.locus_set == s) & (P.region == reg)]
                fpr = F[(F.locus_set == s) & (F.region == reg) & (F.family == "ALL_pfam_defined")]
                lsets = B.locus_mask(L, s) & ((L.region == reg) if reg != "all" else True)
                split = int(g.split.sum())
                merges = sum(1 for l in L.locus_id[lsets] if len(lg.get(l, {})) >= 2)
                rows.append(dict(setting=d.name, anchor_mode=m.group(1) if m else "", anchor_threshold=m.group(2) if m else "",
                                 locus_set=s, region=reg, n_truth_genes=len(g), recall_any=round(g.found_any.mean(), 4) if len(g) else np.nan,
                                 recall_strict=round(g.found_strict.mean(), 4) if len(g) else np.nan,
                                 recall_lenient=round(g.found_lenient.mean(), 4) if len(g) else np.nan,
                                 n_split_genes=split, n_loci=int(p.n_loci.iloc[0]) if len(p) else 0,
                                 frac_annotated=float(p.frac_annotated.iloc[0]) if len(p) else np.nan,
                                 frac_annotated_or_partial=float(p.frac_annotated_or_partial.iloc[0]) if len(p) else np.nan,
                                 n_novel=int(p.novel.iloc[0]) if len(p) else 0, n_antisense_only=int(p.antisense_only.iloc[0]) if len(p) else 0,
                                 family_precision_strict=float(fpr.family_precision_strict.iloc[0]) if len(fpr) else np.nan,
                                 n_merge_loci_any_gene=merges))
        print(f"[sweep] {d.name}", file=sys.stderr)
    return pd.DataFrame(rows)


# ----------------------------------------------------------------------------------------------------------------
def pfam_truth(pfam_path, families_path, genes):
    fam = pd.read_csv(families_path, sep="\t")
    fam_pf = {r.family_id: set(str(r.pfam_accessions).split(";")) - {"nan", ""} for r in fam.itertuples()}
    broute = {r.family_id for r in fam.itertuples() if str(r.b_route).lower() == "yes" and fam_pf.get(r.family_id)}
    pf = pd.read_csv(pfam_path, sep="\t", usecols=["gene_id", "pfam_acc"])
    gene_dom = pf.groupby("gene_id").pfam_acc.apply(set).to_dict()
    acc2fam = defaultdict(set)
    for f in broute:
        for a in fam_pf[f]:
            acc2fam[a].add(f)
    truth = {}
    for g, doms in gene_dom.items():
        fs = set().union(*[acc2fam.get(a, set()) for a in doms])
        if fs and g in genes:
            truth[g] = fs
    return truth, gene_dom, fam_pf, broute


def master_truth(master_path, genes, which):
    m = pd.read_csv(master_path, sep="\t", low_memory=False)
    m = m[(m.row_type == "adhesome_gene") & (m[f"in_{which}"] == 1)]
    out = {}
    for r in m.itertuples(index=False):
        if r.gene_id in genes:
            out[r.gene_id] = set(str(r.families).replace(",", ";").split(";")) - {"", "nan"}
    return out, len(m)


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--dataset", required=True)
    ap.add_argument("--tag", required=True)
    ap.add_argument("--loci-dir", required=True)
    ap.add_argument("--prefix", required=True)
    ap.add_argument("--gff3", required=True)
    ap.add_argument("--pfam", required=True)
    ap.add_argument("--families", default=str(REPO / "config/adhesion_families.tsv"))
    ap.add_argument("--master", default=str(REPO / "results/integrated/tsol_adhesome_master.tsv"))
    ap.add_argument("--pilot-contigs", default="none")
    ap.add_argument("--mito-contigs", default="none")
    ap.add_argument("--covered-contigs", default="none", help="restrict genes and loci to these contigs (partial search)")
    ap.add_argument("--hits", action="append", default=[], help="HSP table(s) to stream for missed-gene reasons")
    ap.add_argument("--metadata", action="append", default=[])
    ap.add_argument("--genome", required=True)
    ap.add_argument("--sweep-dir", default="none")
    ap.add_argument("--domains", choices=["none", "novel", "novel+sample", "all", "auto"], default="auto")
    ap.add_argument("--domain-sample", type=int, default=500)
    ap.add_argument("--domain-budget-s", type=float, default=1500, help="time budget for the locus Pfam scan (~25 min)")
    ap.add_argument("--workdir", required=True)
    ap.add_argument("--outdir", default=str(REPO / "results/loci_validation"))
    ap.add_argument("--seed", type=int, default=20261212)
    ap.add_argument("--n-examples", type=int, default=10)
    a = ap.parse_args(argv)
    t0 = time.time()
    out = Path(a.outdir)
    out.mkdir(parents=True, exist_ok=True)
    wd = Path(a.workdir)
    wd.mkdir(parents=True, exist_ok=True)
    O = lambda name: out / f"bench_{name}_{a.dataset}_{a.tag}.tsv"  # noqa: E731
    loci_dir = Path(a.loci_dir)
    pilot = B.read_list(a.pilot_contigs)
    mito = B.read_list(a.mito_contigs)
    covered = B.read_list(a.covered_contigs)
    params = B.read_params(loci_dir, a.prefix)

    L, src = B.load_loci(loci_dir, a.prefix)
    hc_note = L.attrs.get("hc_note", "")
    n_loci_total = len(L)
    if covered:
        L = L[L.contig.isin(covered)].reset_index(drop=True)
    if "region" not in L:
        L["region"] = [region_of(c, pilot) for c in L.contig]
    genes, rep = B.read_gff(a.gff3, keep_contigs=covered or None)
    genes = {g: d for g, d in genes.items() if d["biotype"] in ("protein_coding", "")}
    truth, gene_dom, fam_pf, broute = pfam_truth(a.pfam, a.families, genes)
    print(f"[bench] {len(L)}/{n_loci_total} loci from {src}; {len(genes)} protein-coding genes; {len(truth)} Pfam-GA truth genes "
          f"({len(broute)} Pfam-defined families); covered contigs: {len(covered) or 'all'}", file=sys.stderr)

    gene_loci, locus_genes, anti, foot = B.overlap_index(genes, L)
    anti_by_gene = defaultdict(set)
    for l, gs in anti.items():
        for g in gs:
            anti_by_gene[g].add(l)

    # ---- gene-level recall: Pfam truth + adhesome master ----
    G = gene_tables(genes, truth, L, gene_loci, locus_genes, pilot)
    G.to_csv(O("gene_detail"), sep="\t", index=False)
    rec = recall_summary(G, "pfam_ga")
    master_info = {}
    for which in ("permissive", "strict"):
        mt, n_rows = master_truth(a.master, genes, which)
        master_info[which] = (len(mt), n_rows)
        if mt:
            GM = gene_tables(genes, mt, L, gene_loci, locus_genes, pilot)
            rec += recall_summary(GM, f"adhesome_{which}")
            GM.to_csv(O(f"gene_detail_adhesome_{which}"), sep="\t", index=False)
    R = pd.DataFrame(rec)
    R.insert(0, "dataset", a.dataset)
    R.insert(1, "tag", a.tag)
    R.to_csv(O("gene_recall"), sep="\t", index=False)
    confusion(G, "clean").to_csv(O("family_confusion"), sep="\t", index=False)

    # ---- exon-level recall, boundaries ----
    E, SB = exon_tables(genes, truth, L, gene_loci, pilot)
    pd.DataFrame(exon_summary(E)).to_csv(O("exon_recall"), sep="\t", index=False)
    P = boundary_pairs(genes, truth, L, gene_loci, locus_genes, pilot)
    P.to_csv(O("boundary_pairs"), sep="\t", index=False)
    pd.DataFrame(boundary_summary(P, SB)).to_csv(O("boundary"), sep="\t", index=False)

    # ---- split / merge ----
    need = set(G[(G.locus_set == "clean") & G.split].loci.str.split(",").explode()) | \
        {l for l, gs in locus_genes.items() if len(gs) >= 2}
    chains_path = loci_dir / f"{a.prefix}.chains.tsv"
    C = load_chains(chains_path, need)
    SP = classify_splits(G, genes, L, C, int(params.get("max_intron", 10000)))
    MG = classify_merges(L, genes, locus_genes, C, truth, B.locus_mask(L, "clean"))
    rng = np.random.default_rng(a.seed)
    for D in (SP, MG):
        if len(D):
            ex = rng.choice(len(D), size=min(a.n_examples, len(D)), replace=False)
            D["example"] = False
            D.loc[D.index[ex], "example"] = True
    SP.to_csv(O("splits"), sep="\t", index=False)
    MG.to_csv(O("merges"), sep="\t", index=False)
    smrows = []
    for s in B.LOCUS_SETS:
        m = B.locus_mask(L, s)
        for reg in REGIONS:
            mm = m & ((L.region == reg) if reg != "all" else True)
            ids = L.locus_id[mm]
            on_truth = [l for l in ids if set(locus_genes.get(l, {})) & set(truth)]
            on_any = [l for l in ids if locus_genes.get(l)]
            g = G[(G.locus_set == s) & ((G.region == reg) if reg != "all" else True)]
            nf = int(g.found_any.sum())
            row = dict(locus_set=s, region=reg, n_truth_genes_found=nf, n_split_genes=int(g.split.sum()),
                       split_rate=round(g.split.sum() / nf, 4) if nf else np.nan,
                       n_loci_on_truth_genes=len(on_truth), n_merge_loci_truth=sum(len(locus_genes[l]) >= 2 for l in on_truth),
                       merge_rate_truth=round(sum(len(locus_genes[l]) >= 2 for l in on_truth) / len(on_truth), 4) if on_truth else np.nan,
                       n_loci_on_any_gene=len(on_any), n_merge_loci_any=sum(len(locus_genes[l]) >= 2 for l in on_any),
                       merge_rate_any=round(sum(len(locus_genes[l]) >= 2 for l in on_any) / len(on_any), 4) if on_any else np.nan)
            if s == "clean":
                sp = SP[SP.region == reg] if reg != "all" else SP
                mg = MG[MG.region == reg] if reg != "all" else MG
                row["split_fault_counts"] = ";".join(f"{k}:{v}" for k, v in Counter(sp.fault).most_common()) if len(sp) else ""
                row["merge_fault_counts"] = ";".join(f"{k}:{v}" for k, v in Counter(mg.fault).most_common()) if len(mg) else ""
            smrows.append(row)
    pd.DataFrame(smrows).to_csv(O("split_merge"), sep="\t", index=False)
    print(f"[bench] recall/exons/boundaries/split-merge done {time.time() - t0:.0f}s", file=sys.stderr)

    # ---- missed genes (stream HSP tables restricted to truth genes) ----
    hit_files = [h for h in a.hits if h and h != "none" and Path(h).exists()]
    miss_ids = set(truth) - set(G[(G.locus_set == "clean") & G.found_any].gene_id)
    stat = stream_hits(hit_files, {g: genes[g] for g in miss_ids}, params) if hit_files else None
    M = missed_table(G, genes, {g: truth[g] for g in miss_ids}, L, gene_loci, foot, anti_by_gene, stat, mito, params)
    if len(M):
        M["region"] = [region_of(c, pilot) for c in M.contig]
    M.to_csv(O("missed"), sep="\t", index=False)
    print(f"[bench] missed genes {len(M)} ({time.time() - t0:.0f}s; hit tables: {hit_files})", file=sys.stderr)

    # ---- precision ----
    PR, FP, Lc = precision_tables(L, genes, gene_dom, fam_pf, anti, pilot, pf_fams=broute)
    PR.to_csv(O("precision"), sep="\t", index=False)
    FP.to_csv(O("family_precision"), sep="\t", index=False)

    # ---- novel loci: what are they ----
    novel = Lc[Lc.clean & Lc.annotation_status.eq("novel")].copy()
    ldom, dom_note = None, "not run"
    if a.domains != "none":
        rest = Lc[~Lc.locus_id.isin(novel.locus_id)]
        sample = pd.concat([novel, rest.sample(n=min(a.domain_sample, len(rest)), random_state=a.seed)])
        # timing on 200 loci, then the largest scope that fits the budget (auto: all > novel+sample > novel)
        pil = Lc.sample(n=min(200, len(Lc)), random_state=a.seed)
        D200, t200 = run_locus_domains(pil, chains_path, a.prefix, a.genome, wd / "locus_domains_200", a.families)
        per = t200 / max(1, len(pil))
        if a.domains == "all" or (a.domains == "auto" and per * len(Lc) <= a.domain_budget_s):
            scope, sub = "all", Lc
        elif a.domains in ("auto", "novel+sample") and per * len(sample) <= a.domain_budget_s:
            scope, sub = "novel+sample", sample
        else:
            scope, sub = "novel", novel
        DD, tt = run_locus_domains(sub, chains_path, a.prefix, a.genome, wd / "locus_domains", a.families)
        a.domains = scope
        ldom = DD.set_index("locus_id").to_dict("index")
        dom_note = (f"locus_domains.py on {len(sub)} loci ({a.domains}; {len(novel)} clean novel), one thread, {tt:.0f}s; "
                    f"200-locus pilot {t200:.0f}s")
        # domain-confirmed family label among scanned clean loci
        dd = DD.merge(Lc[["locus_id", "clean", "annotation_status", "region", "high_confidence_v0", "high_confidence_v1"]], on="locus_id")
        dd.to_csv(O("locus_domains"), sep="\t", index=False)
        crow = []
        for s in ("all_scanned", "clean", "hc_v0", "hc_v1"):
            x0 = dd if s == "all_scanned" else (dd[dd.clean] if s == "clean" else dd[dd[f"high_confidence_{s[3:]}"]])
            for st in ("any", "annotated", "novel"):
                x1 = x0 if st == "any" else x0[x0.annotation_status.eq(st)]
                for reg in REGIONS:
                    x = x1 if reg == "all" else x1[x1.region == reg]
                    sig = x[x.family_domain_status != "no_pfam_signature"]
                    c = Counter(x.family_domain_status)
                    crow.append(dict(scope=scope, locus_set=s, annotation_status=st, region=reg, n_scanned=len(x),
                                     n_with_any_pfam=int((x.n_pfam > 0).sum()), confirmed=c.get("confirmed", 0),
                                     not_confirmed=c.get("not_confirmed", 0), no_pfam_signature=c.get("no_pfam_signature", 0),
                                     frac_confirmed_of_pfam_defined=round(c.get("confirmed", 0) / len(sig), 4) if len(sig) else np.nan))
        pd.DataFrame(crow).to_csv(O("locus_domain_concordance"), sep="\t", index=False)
    meta_need = set()
    Cn = load_chains(chains_path, set(novel.locus_id))
    for lid, d in Cn.groupby("locus_id"):
        meta_need |= set(d.sort_values("sum_bits", ascending=False).target.head(10))
    meta_pfam, meta_desc = {}, {}
    for mf in a.metadata:
        if not Path(mf).exists():
            continue
        head = pd.read_csv(mf, sep="\t", nrows=0).columns
        dc = "protein_name" if "protein_name" in head else ("description" if "description" in head else None)
        uc = ["accession"] + [c for c in ("pfam", dc) if c and c in head]
        for ch in pd.read_csv(mf, sep="\t", usecols=uc, dtype=str, chunksize=500000):
            ch = ch[ch.accession.isin(meta_need)]
            for r in ch.itertuples(index=False):
                meta_pfam[r.accession] = getattr(r, "pfam", "") if "pfam" in uc else ""
                meta_desc[r.accession] = getattr(r, dc, "") if dc else ""
    NV = novel_table(novel, anti, rep, Cn, meta_pfam, meta_desc, ldom)
    NV.to_csv(O("novel_loci"), sep="\t", index=False)
    ncls = []
    for reg in REGIONS:
        d = NV if reg == "all" else NV[NV.region == reg]
        for hc in ("all_clean_novel", "hc_v0", "hc_v1"):
            x = d if hc == "all_clean_novel" else d[d[f"high_confidence_{hc.split('_')[1]}"]]
            for k, v in Counter(x.novel_class).most_common():
                ncls.append(dict(region=reg, subset=hc, novel_class=k, n=v, frac=round(v / len(x), 4)))
    pd.DataFrame(ncls).to_csv(O("novel_classes"), sep="\t", index=False)

    # ---- anchor sweep ----
    if a.sweep_dir != "none" and Path(a.sweep_dir).is_dir():
        SW = sweep_rows(Path(a.sweep_dir), a.prefix, genes, truth, pilot, gene_dom, fam_pf, covered, broute)
        SW.insert(0, "dataset", a.dataset)
        SW.to_csv(out / f"bench_sweep_recall_precision_{a.dataset}.tsv", sep="\t", index=False)

    # ---- run info ----
    info = dict(dataset=a.dataset, tag=a.tag, loci_source=src, hc_columns_note=hc_note or "v0/v1/v2 from validate_loci", n_loci_in_scope=len(L), n_loci_total=n_loci_total,
                covered_contigs=a.covered_contigs, n_covered_contigs=len(covered) or "all",
                n_protein_coding_genes=len(genes), n_truth_pfam_ga=len(truth),
                pfam_defined_families=",".join(sorted(broute)), adhesome_permissive_in_scope=master_info.get("permissive"),
                adhesome_strict_in_scope=master_info.get("strict"), anchor_mode=params.get("anchor_mode"),
                hit_tables=",".join(hit_files), locus_domains=dom_note, lenient_map=str(LENIENT), seconds=round(time.time() - t0))
    pd.DataFrame([dict(key=k, value=v) for k, v in info.items()]).to_csv(O("run_info"), sep="\t", index=False)
    print(f"[bench] done {time.time() - t0:.0f}s", file=sys.stderr)
    return 0


if __name__ == "__main__":
    sys.exit(main())
