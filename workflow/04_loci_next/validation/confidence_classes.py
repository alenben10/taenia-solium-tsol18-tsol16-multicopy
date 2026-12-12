#!/usr/bin/env python3
"""Confidence classes under the rebased (production, 12 Dec 02:18) high_confidence definition:
production loci (evalue anchors, rule v0) vs bits-anchor loci under the three novel-support rules.

  python -B workflow/04_loci_next/validation/confidence_classes.py --dataset tsol_wbps \
      --production data/loci/tsol_wbps/tsol_wbps.loci_final.tsv \
      --bits data/search_validation/rerun_tsol_wbps/loci_bits/validation/tsol_wbps_loci_final.tsv \
      --bits-chains data/search_validation/rerun_tsol_wbps/loci_bits/tsol_wbps.chains.tsv \
      --support-clusters data/search_validation/support_clusters/support_clusters.tsv.gz \
      --pilot-contigs data/search_validation/pilot/pilot_contigs.txt --outdir results/loci_validation

Writes (outdir):
  classes_confidence_<ds>.tsv               rows = setting x region; class counts
  classes_transitions_<ds>.tsv              production hc -> bits v1 hc (locus level, matched by overlap), with reasons;
                                            family changes under the cluster-level vote
  classes_novel_hc_<ds>.tsv                 the production's novel hc loci, one row each: matched bits locus, hc
                                            under v0/v1/v2, reasons, non-self targets / protected (Platyhelminthes)
                                            targets / support clusters at 50 % identity
  classes_confidence_<ds>.md                numbers first
"""
from __future__ import annotations

import argparse
from pathlib import Path

import numpy as np
import pandas as pd


def b(s):
    return s.astype(str).str.lower().isin(["true", "1"])


def load(path, pilot):
    L = pd.read_csv(path, sep="\t", low_memory=False, keep_default_na=False, na_values=[""])
    for c in [c for c in L.columns if c.startswith(("high_confidence", "adhesome_set", "novel_support_"))] + \
            ["clean", "te_domain", "family_confirmed", "self_only", "repeat_like", "low_complexity", "mito_contig"]:
        if c in L:
            L[c] = b(L[c])
    L["region"] = np.where(L.contig.isin(pilot), "pilot", "rest")
    L["novel"] = L.annotation_status.eq("novel")
    return L


def row_counts(L, hc, ad, setting, anchors, rule):
    out = []
    for reg in ("all", "pilot", "rest"):
        m = pd.Series(True, index=L.index) if reg == "all" else L.region.eq(reg)
        out.append(dict(setting=setting, anchors=anchors, novel_support_rule=rule, region=reg, loci=int(m.sum()),
                        clean=int((m & L.clean).sum()), high_confidence=int((m & hc).sum()),
                        novel_high_confidence=int((m & hc & L.novel).sum()), adhesome_set=int((m & ad).sum()),
                        novel_adhesome_set=int((m & ad & L.novel).sum()),
                        family_domain_confirmed=int((m & L.family_confirmed).sum()), te_domain_loci=int((m & L.te_domain).sum()),
                        self_only=int((m & L.self_only).sum()), repeat_like=int((m & L.repeat_like).sum()),
                        novel_loci=int((m & L.novel).sum())))
    return out


def match(A, B):
    """for each row of A: best-overlapping row of B (same contig/strand) -> B index or -1, overlap bp"""
    res_i, res_o = np.full(len(A), -1), np.zeros(len(A), dtype=int)
    Bg = {k: g.sort_values("start") for k, g in B.groupby(["contig", "strand"])}
    for n, (c, s, st, en) in enumerate(zip(A.contig, A.strand, A.start, A.end)):
        g = Bg.get((c, s))
        if g is None:
            continue
        ov = np.minimum(en, g.end.values) - np.maximum(st, g.start.values) + 1
        k = int(np.argmax(ov))
        if ov[k] > 0:
            res_i[n], res_o[n] = g.index[k], ov[k]
    return res_i, res_o


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--dataset", required=True)
    ap.add_argument("--production", required=True)
    ap.add_argument("--bits", required=True)
    ap.add_argument("--bits-chains", required=True)
    ap.add_argument("--support-clusters", required=True)
    ap.add_argument("--pilot-contigs", required=True)
    ap.add_argument("--outdir", required=True)
    a = ap.parse_args()
    ds, out = a.dataset, Path(a.outdir)
    pilot = set(l.strip() for l in open(a.pilot_contigs) if l.strip())
    P = load(a.production, pilot)
    B = load(a.bits, pilot)

    rows = row_counts(P, P.high_confidence, P.adhesome_set, "production", "evalue (per-ORF E<=1e-10)", "v0")
    for v, lab in (("v0", "v0 (>=3 non-self targets)"), ("v1", "v1 (>=3 support clusters)"), ("v2", "v2 (taxon rule)")):
        rows += row_counts(B, B[f"high_confidence_{v}"], B[f"adhesome_set_{v}"], f"bits_{v}", "bits (>=63 bits)", lab)
    C = pd.DataFrame(rows)
    C.insert(0, "dataset", ds)
    C.insert(len(C.columns), "definition", "production 12 Dec 02:18: not mito/self_only/repeat_like; LC unless family "
             "domain-confirmed; best chain E<=1e-20 (evalue: per-ORF E; bits: standardised E); best_tcov>=0.30; novel: "
             "support rule + no TE Pfam domain + not antisense; adhesome_set = hc & (confirmed | no_pfam_signature)")
    C.to_csv(out / f"classes_confidence_{ds}.tsv", sep="\t", index=False)

    # ---- transitions production hc -> bits v1 hc ----
    T = []
    add = lambda sec, item, n, note="": T.append(dict(dataset=ds, section=sec, item=item, n=n, note=note))  # noqa
    pi, po = match(P, B)
    P["bits_idx"], P["bits_ov"] = pi, po
    bi, bo = match(B, P)
    B["prod_idx"] = bi
    for v in ("v1", "v2", "v0"):
        hcB = B[f"high_confidence_{v}"]
        ph = P[P.high_confidence]
        un = ph.bits_idx < 0
        mt = ph[~un]
        keep = hcB.reindex(mt.bits_idx.values).values
        add(f"prod_hc_to_bits_{v}", "production_hc", len(ph))
        add(f"prod_hc_to_bits_{v}", "kept_hc", int(keep.sum()))
        add(f"prod_hc_to_bits_{v}", "lost_hc(matched bits locus not hc)", int((~keep).sum()))
        add(f"prod_hc_to_bits_{v}", "unmatched(no overlapping bits locus)", int(un.sum()))
        lostr = B.loc[mt.bits_idx.values[~keep], f"hc_fail_reasons_{v}"]
        for r, n in lostr.str.split(";").explode().value_counts().items():
            add(f"prod_hc_to_bits_{v}", f"lost_reason:{r}", int(n), "reason on the bits locus (a locus can have several)")
        bh = B[hcB]
        unb = bh.prod_idx < 0
        mb = bh[~unb]
        was = P.high_confidence.reindex(mb.prod_idx.values).values
        add(f"prod_hc_to_bits_{v}", f"bits_{v}_hc", len(bh))
        add(f"prod_hc_to_bits_{v}", "gained_hc(matched production locus not hc)", int((~was).sum()))
        add(f"prod_hc_to_bits_{v}", "gained_unmatched(no overlapping production locus)", int(unb.sum()))
        gr = P.loc[mb.prod_idx.values[~was], "hc_fail_reasons"]
        for r, n in gr.str.split(";").explode().value_counts().items():
            add(f"prod_hc_to_bits_{v}", f"gained_prod_reason:{r}", int(n), "reason on the production locus")
        if v != "v1":
            continue
        # family label changes
        fam_t = B.family.astype(str)
        fam_c = B.family_cluster.astype(str)
        add("family_vote_bits", "bits_loci_family_changes_under_cluster_vote", int((fam_t != fam_c).sum()))
        add("family_vote_bits", "bits_v1_hc_loci_family_changes_under_cluster_vote", int(((fam_t != fam_c) & hcB).sum()))
        mm = P.bits_idx >= 0
        pf = P.family[mm].astype(str).values
        bf = B.family_cluster.reindex(P.bits_idx[mm].values).astype(str).values
        add("family_vote_matched", "production_loci_matched", int(mm.sum()))
        add("family_vote_matched", "production_family != bits family_cluster (matched loci)", int((pf != bf).sum()))
        hm = (P.high_confidence & mm).values[mm.values]
        add("family_vote_matched", "production hc loci: family != bits family_cluster", int(((pf != bf) & hm).sum()))

    # ---- novel hc loci of production ----
    sc = pd.read_csv(a.support_clusters, sep="\t", dtype=str).set_index("accession")
    ch = pd.read_csv(a.bits_chains, sep="\t", usecols=["locus_id", "source", "target"], low_memory=False)
    ch = ch[ch.source.eq("main")].drop_duplicates(["locus_id", "target"])
    ch["cluster"] = ch.target.map(sc.support_cluster).fillna(ch.target)
    ch["protected"] = ch.target.map(sc.is_protected).fillna("False").eq("True")
    ch["platy"] = ch.target.map(sc.taxon_group).fillna("").str.startswith("Platyhelminthes")
    N = []
    for r in P[P.high_confidence & P.novel].itertuples():
        d = dict(production_locus=r.locus_id, contig=r.contig, start=r.start, end=r.end, strand=r.strand, family=r.family,
                 prod_n_nonself_targets=r.n_nonself_targets, region=r.region)
        if r.bits_idx < 0:
            d.update(bits_locus=None, outcome_v1="unmatched", outcome_v2="unmatched")
        else:
            q = B.loc[r.bits_idx]
            c = ch[ch.locus_id.eq(q.locus_id)]
            d.update(bits_locus=q.locus_id, bits_annotation_status=q.annotation_status, overlap_bp=int(r.bits_ov),
                     bits_n_nonself_targets=q.n_nonself_targets, bits_n_nonself_clusters=q.n_nonself_clusters,
                     bits_n_nonself_platy_targets=q.n_nonself_platy_targets,
                     bits_n_nonself_nonplaty_targets=q.n_nonself_nonplaty_targets,
                     bits_n_taxon_groups_platy_merged=q.n_nonself_taxon_groups_platy_merged,
                     targets_protected=int(c.protected.sum()), targets_protected_platy=int((c.protected & c.platy).sum()),
                     clusters_of_targets=int(c.cluster.nunique()),
                     clusters_of_protected_targets=int(c[c.protected].cluster.nunique()),
                     protected_targets_collapsed=int(c.protected.sum() - c[c.protected].cluster.nunique()),
                     **{f"hc_{v}": bool(q[f"high_confidence_{v}"]) for v in ("v0", "v1", "v2")},
                     **{f"reasons_{v}": q[f"hc_fail_reasons_{v}"] for v in ("v0", "v1", "v2")},
                     outcome_v1="keeps_hc" if q.high_confidence_v1 else "loses_hc",
                     outcome_v2="keeps_hc" if q.high_confidence_v2 else "loses_hc")
        N.append(d)
    N = pd.DataFrame(N)
    N.to_csv(out / f"classes_novel_hc_{ds}.tsv", sep="\t", index=False)
    for v in ("v1", "v2"):
        for k, n in N[f"outcome_{v}"].value_counts().items():
            add(f"prod_novel_hc_to_bits_{v}", k, int(n))
        lost = N[N[f"outcome_{v}"].eq("loses_hc")]
        for rr, n in lost[f"reasons_{v}"].str.split(";").explode().value_counts().items():
            add(f"prod_novel_hc_to_bits_{v}", f"lost_reason:{rr}", int(n))
    lost1 = N[N.outcome_v1.eq("loses_hc") & N.reasons_v1.fillna("").str.contains("support_clusters")]
    if len(lost1):  # only the loci lost because of the v1 support rule
        add("prod_novel_hc_lost_v1_by_support_rule", "loci", len(lost1))
        add("prod_novel_hc_lost_v1_by_support_rule", "sum_nonself_targets", int(lost1.bits_n_nonself_targets.sum()))
        add("prod_novel_hc_lost_v1_by_support_rule", "sum_targets_protected_platyhelminthes", int(lost1.targets_protected_platy.sum()),
            "protected = kept as singleton c50 representatives in the library (flatworm sequences)")
        add("prod_novel_hc_lost_v1_by_support_rule", "sum_support_clusters(50% id)", int(lost1.clusters_of_targets.sum()))
        add("prod_novel_hc_lost_v1_by_support_rule", "sum_protected_targets_collapsed_at_50pct", int(lost1.protected_targets_collapsed.sum()))
        add("prod_novel_hc_lost_v1_by_support_rule", "loci_all_nonself_support_platy", int((lost1.bits_n_nonself_nonplaty_targets == 0).sum()))
    T = pd.DataFrame(T)
    T.to_csv(out / f"classes_transitions_{ds}.tsv", sep="\t", index=False)

    # ---- markdown ----
    A = C[C.region.eq("all")].set_index("setting")
    cols = ["loci", "clean", "high_confidence", "novel_high_confidence", "adhesome_set", "novel_adhesome_set",
            "family_domain_confirmed", "te_domain_loci", "self_only", "repeat_like"]
    md = [f"# Confidence classes, {ds} (rebased high_confidence definition)", "",
          "Numbers (all contigs; per-region split pilot/rest in the TSV):", "",
          "| setting | " + " | ".join(cols) + " |", "|" + "---|" * (len(cols) + 1)]
    for s, r in A.iterrows():
        md.append(f"| {s} | " + " | ".join(str(int(r[c])) for c in cols) + " |")
    md += ["", "Pilot / rest split (high_confidence, novel hc, adhesome set, novel adhesome):", ""]
    for s in A.index:
        parts = []
        for reg in ("pilot", "rest"):
            r = C[(C.setting == s) & (C.region == reg)].iloc[0]
            parts.append(f"{reg} {r.high_confidence}/{r.novel_high_confidence}/{r.adhesome_set}/{r.novel_adhesome_set}")
        md.append(f"- {s}: " + "; ".join(parts))
    md += ["", "Transitions (classes_transitions TSV):", ""]
    for r in T.itertuples():
        if r.section.startswith(("prod_hc_to_bits_v1", "prod_novel", "family_vote")):
            md.append(f"- {r.section}: {r.item} = {r.n}" + (f" ({r.note})" if r.note else ""))
    md += ["", "Definition: " + C.definition.iloc[0] + ".",
           "Rows: production = data/loci/<ds>/<ds>.loci_final.tsv (identical to the rebased _next validation of the "
           "evalue-anchor loci, see classes_production_equivalence); bits rows = rebased _next validate_loci on the "
           "bits-anchor loci (>= 63 bits; standardised E; locus_domains.py on the bits loci). Loci matched by largest "
           "same-strand overlap."]
    (out / f"classes_confidence_{ds}.md").write_text("\n".join(md) + "\n")
    print("\n".join(md))


if __name__ == "__main__":
    main()
