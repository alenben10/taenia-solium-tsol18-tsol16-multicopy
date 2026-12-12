#!/usr/bin/env python3
"""Compare two locus calls of the same hit tables (e.g. --anchor-mode evalue vs bits): counts per flag / family /
region and the list of loci that disappear or appear (with the reason).

  python workflow/04_loci_next/compare_loci_runs.py --old DIR_E/pilot --new DIR_B/pilot --dataset pilot \
      --pilot-contigs data/search_validation/pilot/pilot_contigs.txt \
      --out-prefix results/loci_validation/thresholds_effect_pilot

--old/--new are file prefixes: <prefix>.loci_annotated.tsv (or .loci.tsv) and <prefix>.chains.tsv are read.
Matching: same contig and strand and >= 1 shared exon-segment base (locus `segments`).
Outputs: <out-prefix>.tsv (metric x region: old, new, delta) and <out-prefix>_loci.tsv (unmatched loci, loci
whose clean/self_only/repeat_like status changed, with reasons).
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
from loci_lib import parse_segments, seg_overlap  # noqa: E402

FLAGS = ["low_complexity", "mito_contig", "self_only", "repeat_like", "frame_shift_or_stop", "partial_at_contig_edge"]


def load(prefix):
    for suf in (".loci_annotated.tsv", ".loci.tsv"):
        if Path(prefix + suf).exists():
            L = pd.read_csv(prefix + suf, sep="\t", keep_default_na=False, na_values=[""], low_memory=False)
            break
    else:
        raise SystemExit(f"no loci table for {prefix}")
    for f in FLAGS:
        L[f] = L[f].astype(str).str.lower().isin(["true", "1"])
    L["clean"] = ~L[["low_complexity", "mito_contig", "self_only", "repeat_like"]].any(axis=1)
    ch = pd.read_csv(prefix + ".chains.tsv", sep="\t", usecols=["locus_id", "source", "best_bits", "best_evalue", "n_anchor"],
                     low_memory=False)
    agg = ch.groupby("locus_id").agg(max_hsp_bits=("best_bits", "max"), min_hsp_evalue=("best_evalue", "min"))
    best_src = ch.sort_values("best_bits", ascending=False).drop_duplicates("locus_id").set_index("locus_id").source
    L = L.merge(agg, left_on="locus_id", right_index=True, how="left")
    L["max_hsp_bits_source"] = L.locus_id.map(best_src)
    L["segs"] = L.segments.map(parse_segments)
    return L


def match(A, B):
    """for each row of A: list of B locus_ids overlapping its exon segments (same contig/strand)."""
    out = {}
    idx = {k: g for k, g in B.groupby(["contig", "strand"], sort=False)}
    for r in A.itertuples(index=False):
        g = idx.get((r.contig, r.strand))
        hits = []
        if g is not None:
            c = g[(g.start <= r.end) & (g.end >= r.start)]
            for q in c.itertuples(index=False):
                if seg_overlap(r.segs, q.segs) > 0:
                    hits.append(q.locus_id)
        out[r.locus_id] = hits
    return out


def counts(L, region):
    d = L if region == "all" else L[L.region == region]
    r = {"loci_total": len(d), "loci_clean": int(d.clean.sum())}
    for f in FLAGS:
        r[f"loci_{f}"] = int(d[f].sum())
    r["loci_self_only_and_repeat_like"] = int((d.self_only & d.repeat_like).sum())
    if "annotation_status" in d:
        for s in ("annotated", "partially_annotated", "novel"):
            r[f"loci_{s}"] = int((d.annotation_status == s).sum())
            r[f"loci_clean_{s}"] = int((d.clean & (d.annotation_status == s)).sum())
    for fam, g in d.groupby("family"):
        r[f"family:{fam}:loci"] = len(g)
        r[f"family:{fam}:clean"] = int(g.clean.sum())
    return r


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--old", required=True)
    ap.add_argument("--new", required=True)
    ap.add_argument("--label-old", default="evalue_mode")
    ap.add_argument("--label-new", default="bits_mode")
    ap.add_argument("--dataset", default="")
    ap.add_argument("--pilot-contigs")
    ap.add_argument("--min-bits", type=float, default=63.0)
    ap.add_argument("--evalue", type=float, default=1e-10)
    ap.add_argument("--member-min-bits", type=float, default=43.0)
    ap.add_argument("--out-prefix", required=True)
    a = ap.parse_args(argv)
    A, B = load(a.old), load(a.new)
    pilot = set(l.strip() for l in open(a.pilot_contigs) if l.strip()) if a.pilot_contigs else set()
    for L in (A, B):
        L["region"] = np.where(L.contig.isin(pilot), "pilot", "rest")
    regions = ["all"] + [r for r in ("pilot", "rest") if a.pilot_contigs]
    rows = []
    for reg in regions:
        ca, cb = counts(A, reg), counts(B, reg)
        for k in sorted(set(ca) | set(cb), key=lambda k: (k.startswith("family:"), k)):
            o, n = ca.get(k, 0), cb.get(k, 0)
            rows.append(dict(dataset=a.dataset, region=reg, metric=k, **{a.label_old: o, a.label_new: n}, delta=n - o))
    mAB, mBA = match(A, B), match(B, A)
    for reg in regions:
        sa = A if reg == "all" else A[A.region == reg]
        sb = B if reg == "all" else B[B.region == reg]
        rows += [dict(dataset=a.dataset, region=reg, metric="loci_matched(old->new)",
                      **{a.label_old: int(sum(bool(mAB[x]) for x in sa.locus_id)), a.label_new: None}, delta=None),
                 dict(dataset=a.dataset, region=reg, metric="loci_disappeared(old,no_overlap_in_new)",
                      **{a.label_old: int(sum(not mAB[x] for x in sa.locus_id)), a.label_new: None}, delta=None),
                 dict(dataset=a.dataset, region=reg, metric="loci_appeared(new,no_overlap_in_old)",
                      **{a.label_old: None, a.label_new: int(sum(not mBA[x] for x in sb.locus_id))}, delta=None),
                 dict(dataset=a.dataset, region=reg, metric="loci_old_split_into_>=2_new",
                      **{a.label_old: int(sum(len(mAB[x]) >= 2 for x in sa.locus_id)), a.label_new: None}, delta=None),
                 dict(dataset=a.dataset, region=reg, metric="loci_new_merging_>=2_old",
                      **{a.label_old: None, a.label_new: int(sum(len(mBA[x]) >= 2 for x in sb.locus_id))}, delta=None)]
    # family changes of 1:1 matched loci
    Bi = B.set_index("locus_id")
    one = [(x, mAB[x][0]) for x in A.locus_id if len(mAB[x]) == 1 and len(mBA[mAB[x][0]]) == 1]
    Ai = A.set_index("locus_id")
    fam_changed = [(x, y) for x, y in one if Ai.family[x] != Bi.family[y]]
    rows.append(dict(dataset=a.dataset, region="all", metric="loci_1to1_matched", **{a.label_old: len(one), a.label_new: len(one)}, delta=0))
    rows.append(dict(dataset=a.dataset, region="all", metric="loci_1to1_family_changed",
                     **{a.label_old: len(fam_changed), a.label_new: len(fam_changed)}, delta=0))
    pre = Path(a.out_prefix)
    pre.parent.mkdir(parents=True, exist_ok=True)
    pd.DataFrame(rows).to_csv(f"{pre}.tsv", sep="\t", index=False)

    # ---- per-locus list ----
    def reason_gone(r):
        if not (r.max_hsp_bits >= a.min_bits):
            return (f"no HSP >= {a.min_bits:g} bits in any chain (best HSP {r.max_hsp_bits:g} bits, per-ORF E "
                    f"{r.min_hsp_evalue:.1e} vs {r.max_hsp_bits_source} db): anchored only by the per-ORF E-value rule")
        return ("an HSP >= min bits exists but no chain keeps an anchor (identity/length) or member set changed "
                "(chains re-formed)")

    def reason_new(r):
        bb = r.get("best_chain_best_hsp_bits", np.nan)
        ev = r.get("best_chain_evalue", np.nan)
        if bb >= a.min_bits and ev > a.evalue:
            return (f"anchor by bits ({bb:g} bits) but per-ORF E {ev:.1e} > {a.evalue:g} on its "
                    f"{r.get('best_chain_evalue_db', '?')} ORF (long ORF / finite-size effect)")
        if r.max_hsp_bits >= a.min_bits and r.min_hsp_evalue > a.evalue:
            return f"best anchor HSP {r.max_hsp_bits:g} bits but per-ORF E {r.min_hsp_evalue:.1e} > {a.evalue:g}"
        return "chain/locus re-formed (member threshold bits >= %g vs E <= 1e-3; split/merge)" % a.member_min_bits

    keep = ["locus_id", "contig", "start", "end", "strand", "region", "family", "clean", "self_only", "repeat_like",
            "low_complexity", "annotation_status", "n_supporting_targets", "n_nonself_targets", "best_target",
            "best_target_source", "best_target_description", "best_chain_bits", "best_chain_evalue", "max_hsp_bits",
            "min_hsp_evalue", "max_hsp_bits_source", "n_loci_same_best_target", "best_chain_tcov"]
    recs = []
    for r in A.to_dict("records"):
        if not mAB[r["locus_id"]]:
            recs.append(dict(change=f"disappeared(in {a.label_old} only)", **{k: r.get(k) for k in keep},
                             matched="", reason=reason_gone(pd.Series(r))))
        else:
            ms = [Bi.loc[x] for x in mAB[r["locus_id"]]]
            for f in ("clean", "self_only", "repeat_like"):
                newv = any(bool(m[f]) for m in ms)
                if bool(r[f]) != newv:
                    m0 = max(ms, key=lambda m: float(m["best_chain_bits"]))
                    why = []
                    for g in ("self_only", "repeat_like", "low_complexity", "mito_contig"):
                        if bool(r[g]) != bool(m0[g]):
                            why.append(f"{g} {bool(r[g])}->{bool(m0[g])}")
                    why.append(f"best_target {r['best_target']}({r['best_target_source']})->"
                               f"{m0['best_target']}({m0['best_target_source']})")
                    if bool(r["repeat_like"]) != bool(m0["repeat_like"]):
                        why.append(f"n_loci_same_best_target {r.get('n_loci_same_best_target')}->"
                                   f"{m0.get('n_loci_same_best_target')}, best_chain_tcov "
                                   f"{r.get('best_chain_tcov')}->{m0.get('best_chain_tcov')} (repeat_like = >= 10 loci "
                                   "share the best target and tcov < 0.2: depends on the genome-wide locus set)")
                    if bool(r["self_only"]) != bool(m0["self_only"]):
                        why.append(f"n_nonself_targets {r.get('n_nonself_targets')}->{m0.get('n_nonself_targets')}")
                    recs.append(dict(change=f"status_change:{f}:{bool(r[f])}->{newv}", **{k: r.get(k) for k in keep},
                                     matched=",".join(mAB[r["locus_id"]]), reason="; ".join(why)))
    for r in B.to_dict("records"):
        if not mBA[r["locus_id"]]:
            recs.append(dict(change=f"appeared(in {a.label_new} only)", **{k: r.get(k) for k in keep},
                             matched="", reason=reason_new(pd.Series(r))))
    pd.DataFrame(recs).to_csv(f"{pre}_loci.tsv", sep="\t", index=False)
    print(pd.DataFrame(rows).query("not metric.str.startswith('family:')", engine="python").to_string())
    return 0


if __name__ == "__main__":
    sys.exit(main())
