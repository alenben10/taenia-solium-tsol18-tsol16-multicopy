#!/usr/bin/env python3
"""Curated oncosphere-antigen-family (OAF) loci of module 10 as an independent small truth set.

Truth = rows of results/antigen_family/family_loci.tsv with assembly_tag == <tag> (contig, start, end, strand, exons).
Per curated locus and locus set S (all / clean / hc_v0 / hc_v1):
  found        : >= 1 nt of an S-locus's aligned segments inside the curated exons, same strand
  found_foot   : same-strand overlap of footprints (locus start-end vs curated start-end)
  mapping      : none / 1:1 (one S-locus, which overlaps no other curated locus) / split (>= 2 S-loci) /
                 merged (the single S-locus also overlaps >= 1 other curated locus, e.g. a tandem copy) / split+merged
  deltas       : 5'/3' (transcript orientation) between curated start/end and the S-locus footprint, for 1:1 pairs;
                 positive = locus truncated, negative = locus extends beyond the curated model
  exons        : each curated exon recovered (>= 1 nt covered by segments of overlapping S-loci); by length class
                 (<90, 90-150, >150 nt) and position (first exon = signal-peptide exon in complete models)
  family class : taeniid_onco_antigen / fn3 / other / none for the overlapping S-loci
Groups: completeness (complete / partial = everything else), model_tier, cDNA-supported (model_tier ==
curated_cDNA_supported), source (miniprot / orf_only), all. Split by region (pilot / rest / all).
"""
from __future__ import annotations

import argparse
import sys
from collections import Counter
from pathlib import Path

import numpy as np
import pandas as pd

sys.dont_write_bytecode = True
sys.path.insert(0, str(Path(__file__).resolve().parent))
import bench_lib as B  # noqa: E402

REPO = Path(__file__).resolve().parents[3]
SETS = ("all", "clean", "hc_v0", "hc_v1")


def fam_class(f):
    return f if f in ("taeniid_onco_antigen", "fn3") else "other"


def curated_rows(T: pd.DataFrame, L: pd.DataFrame, pilot, sets=SETS):
    Lx = L.set_index("locus_id")
    byc = {c: d for c, d in L.groupby("contig")}
    T = T.copy()
    T["ex"] = [B.merge(B.parse_segs(e)) or [(int(s), int(t))] for e, s, t in zip(T.exons, T.start, T.end)]
    # locus -> curated loci it overlaps (segments vs curated exons, same strand), for merge detection
    loc2cur = {}
    cur2loc = {}
    for r in T.itertuples(index=False):
        d = byc.get(r.contig)
        hits, foot = {}, []
        if d is not None:
            for l in d.itertuples(index=False):
                if l.strand != r.strand or l.end < r.start or l.start > r.end:
                    continue
                foot.append(l.locus_id)
                bp = B.overlap_bp(l.segs, r.ex)
                if bp > 0:
                    hits[l.locus_id] = bp
                    loc2cur.setdefault(l.locus_id, set()).add(r.locus)
        cur2loc[r.locus] = (hits, foot)
    rows, erows = [], []
    masks = {s: set(L.locus_id[B.locus_mask(L, s)]) for s in sets}
    for r in T.itertuples(index=False):
        hits, foot = cur2loc[r.locus]
        reg = "pilot" if r.contig in pilot else "rest"
        tier = str(r.model_tier)
        comp = "complete" if str(r.completeness) == "complete" else "partial"
        for s in sets:
            ls = sorted((l for l in hits if l in masks[s]), key=lambda l: Lx.loc[l, "start"])
            lf = [l for l in foot if l in masks[s]]
            merged = any(len(loc2cur[l]) >= 2 for l in ls)
            mapping = "none" if not ls else ("split" if len(ls) >= 2 else "1:1")
            if merged:
                mapping = "merged" if mapping == "1:1" else ("split+merged" if mapping == "split" else mapping)
            d5 = d3 = np.nan
            if mapping == "1:1":
                ls_, le_ = int(Lx.loc[ls[0], "start"]), int(Lx.loc[ls[0], "end"])
                if r.strand == "+":
                    d5, d3 = ls_ - r.start, r.end - le_
                else:
                    d5, d3 = r.end - le_, ls_ - r.start
            u = B.merge([iv for l in ls for iv in Lx.loc[l, "segs"]])
            ex = r.ex if r.strand == "+" else list(reversed(r.ex))
            nrec = 0
            for i, (a, b) in enumerate(ex):
                ov = B.overlap_bp(u, [(a, b)])
                nrec += ov > 0
                pos = "single" if len(ex) == 1 else ("first" if i == 0 else ("last" if i == len(ex) - 1 else "internal"))
                erows.append(dict(curated_locus=r.locus, locus_set=s, region=reg, completeness=comp, model_tier=tier,
                                  exon_rank=i + 1, n_exons=len(ex), position=pos, length=b - a + 1, len_class=B.len_class(b - a + 1),
                                  recovered=ov > 0, covered_bp=ov))
            fams = [str(Lx.loc[l, "family"]) for l in ls]
            rows.append(dict(curated_locus=r.locus, contig=r.contig, start=r.start, end=r.end, strand=r.strand, region=reg,
                             source=r.source, completeness=str(r.completeness), completeness_group=comp, model_tier=tier,
                             cdna_supported=tier == "curated_cDNA_supported", model_basis=r.model_basis,
                             subfamily=r.subfamily, existing_model=r.existing_model, existing_model_class=r.existing_model_class,
                             contig_edge=r.contig_edge, pseudogene_flag=r.pseudogene_flag, n_curated_exons=len(ex),
                             locus_set=s, found=bool(ls), found_footprint_only=bool(lf) and not ls, n_loci=len(ls), loci=",".join(ls),
                             mapping=mapping, other_curated_in_same_locus=",".join(sorted(set().union(*[loc2cur[l] for l in ls]) - {r.locus})) if ls else "",
                             delta5_signed=d5, delta3_signed=d3, exons_recovered=nrec,
                             locus_families=",".join(fams), family_class=",".join(sorted({fam_class(f) for f in fams})) or "none",
                             locus_self_only=",".join(str(bool(Lx.loc[l, "self_only"])) for l in ls),
                             locus_contig_edge=",".join(str(bool(Lx.loc[l, "partial_at_contig_edge"])) for l in ls),
                             locus_clean=",".join(str(bool(Lx.loc[l, "clean"])) for l in ls),
                             locus_hc_v0=",".join(str(bool(Lx.loc[l, "high_confidence_v0"])) for l in ls),
                             locus_hc_v1=",".join(str(bool(Lx.loc[l, "high_confidence_v1"])) for l in ls),
                             locus_best_target=",".join(str(Lx.loc[l, "best_target"]) for l in ls),
                             locus_status=",".join(str(Lx.loc[l, "annotation_status"]) for l in ls) if "annotation_status" in Lx else ""))
    return pd.DataFrame(rows), pd.DataFrame(erows)


def summarise(D: pd.DataFrame, E: pd.DataFrame):
    rows = []
    groups = [("all", lambda d: d), ("complete", lambda d: d[d.completeness_group == "complete"]),
              ("partial", lambda d: d[d.completeness_group == "partial"]), ("cDNA_supported", lambda d: d[d.cdna_supported]),
              ("source_miniprot", lambda d: d[d.source == "miniprot"]), ("source_orf_only", lambda d: d[d.source == "orf_only"])]
    for gname, gf in groups:
        for s in SETS:
            for reg in ("all", "pilot", "rest"):
                d = gf(D[(D.locus_set == s) & ((D.region == reg) if reg != "all" else True)])
                if not len(d):
                    continue
                e = E[(E.locus_set == s) & E.curated_locus.isin(d.curated_locus)]
                mp = Counter(d.mapping)
                fc = Counter(x for v in d.family_class for x in v.split(","))
                v5 = d.delta5_signed.dropna()
                v3 = d.delta3_signed.dropna()
                row = dict(group=gname, locus_set=s, region=reg, n_curated=len(d), found=int(d.found.sum()),
                           recall=round(d.found.mean(), 4), found_footprint_only=int(d.found_footprint_only.sum()),
                           map_1to1=mp.get("1:1", 0), map_split=mp.get("split", 0), map_merged=mp.get("merged", 0),
                           map_split_merged=mp.get("split+merged", 0),
                           fam_taeniid_onco_antigen=fc.get("taeniid_onco_antigen", 0), fam_fn3=fc.get("fn3", 0), fam_other=fc.get("other", 0),
                           n_1to1_with_deltas=len(v5), delta5_abs_median=float(v5.abs().median()) if len(v5) else np.nan,
                           delta3_abs_median=float(v3.abs().median()) if len(v3) else np.nan,
                           both_ends_within_30=int(((v5.abs() <= 30) & (v3.abs() <= 30)).sum()) if len(v5) else 0,
                           n_exons=len(e), exons_recovered=int(e.recovered.sum()) if len(e) else 0)
                for pos in ("first", "last", "internal", "single"):
                    x = e[e.position == pos]
                    row[f"exon_{pos}_recovered"] = f"{int(x.recovered.sum())}/{len(x)}"
                for lc in B.LEN_CLASSES:
                    x = e[e.len_class == lc]
                    row[f"exon_{lc}_recovered"] = f"{int(x.recovered.sum())}/{len(x)}"
                rows.append(row)
    return pd.DataFrame(rows)


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--dataset", required=True)
    ap.add_argument("--tag", required=True)
    ap.add_argument("--loci-dir", required=True)
    ap.add_argument("--prefix", required=True)
    ap.add_argument("--family-loci", default=str(REPO / "results/antigen_family/family_loci.tsv"))
    ap.add_argument("--assembly-tag", default="tsol_wbps")
    ap.add_argument("--pilot-contigs", default="none")
    ap.add_argument("--covered-contigs", default="none")
    ap.add_argument("--outdir", default=str(REPO / "results/loci_validation"))
    a = ap.parse_args(argv)
    out = Path(a.outdir)
    out.mkdir(parents=True, exist_ok=True)
    pilot, covered = B.read_list(a.pilot_contigs), B.read_list(a.covered_contigs)
    L, src = B.load_loci(Path(a.loci_dir), a.prefix)
    T = pd.read_csv(a.family_loci, sep="\t", low_memory=False)
    T = T[T.assembly_tag == a.assembly_tag].copy()
    n_all = len(T)
    if covered:
        T = T[T.contig.isin(covered)]
        L = L[L.contig.isin(covered)]
    D, E = curated_rows(T, L, pilot)
    D.to_csv(out / f"bench_curated_detail_{a.dataset}_{a.tag}.tsv", sep="\t", index=False)
    E.to_csv(out / f"bench_curated_exons_{a.dataset}_{a.tag}.tsv", sep="\t", index=False)
    S = summarise(D, E)
    S.insert(0, "n_curated_in_assembly", n_all)
    S.insert(0, "dataset", a.dataset)
    S.to_csv(out / f"bench_curated_{a.dataset}_{a.tag}.tsv", sep="\t", index=False)
    print(f"[curated] {len(T)}/{n_all} curated loci in scope; loci from {src}", file=sys.stderr)
    return 0


if __name__ == "__main__":
    sys.exit(main())
