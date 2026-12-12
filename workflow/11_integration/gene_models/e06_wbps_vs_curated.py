#!/usr/bin/env python3
"""E3: what replaces "9 of 15 WBPS models have wrong exon boundaries" (R2-12).

For every module-10 curated model of the WBPS assembly (52 loci; the round-0 comparison set = the 15 loci with a
complete curated model, model_tier curated_cDNA_supported or complete_ORF_homology_model): relation of the WBPS19
model to the curated one (recomputed from the CDS coordinates) and the RNA verdict on the introns in which the two
models differ (gmlib.intron_class: RNA-seq, EST, published cDNA; contradicted = expression team's rule).
Introns of one model lying entirely outside the other model's CDS span (e.g. the TSOL18 3' UTR intron 3007-3084
that the WBPS model reads through) are listed separately and are not counted as a conflict.
Writes wbps_vs_curated_models.tsv and wbps_vs_curated_summary.tsv.
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
import gmlib as G  # noqa: E402


def relation(w, c):
    if w is None:
        return "no_WBPS_model"
    if sorted(w) == sorted(c):
        return "identical_CDS"
    wi, ci = set(G.introns_of(w)), set(G.introns_of(c))
    if wi == ci:
        return "same_introns_different_ends"
    return "different_introns"


def main():
    genome = G.Genome()
    FL = G.read_tsv(G.AF / "family_loci.tsv")
    FL = FL[FL.assembly_tag == "tsol_wbps"].copy()
    C = G.curated_models()
    genes = set()
    for x in FL.existing_model.dropna():
        genes |= set(str(x).split(","))
    W = G.wbps_cds_models(sorted(genes))
    JE = G.JunctionEvidence(sorted(set(v["contig"] for v in C.values())))
    from e02_intron_evidence import published_cdna_introns
    CD = published_cdna_introns()

    def cls(contig, s, e):
        ev = JE.intron(contig, s, e)
        k = G.intron_class(ev)
        cd = bool(CD.get((contig, s, e)))
        if cd and k["intron_evidence"] == "no_RNA_evidence":
            k["intron_evidence"] = "RNA_supported"
        src = [x for x, f in (("RNAseq", k["supported_by_rnaseq"]), ("EST", k["supported_by_est"]),
                              ("published_cDNA", cd)) if f]
        if k["intron_evidence"] == "RNA_supported" and k["support_marginal"] and not cd:
            src.append("marginal")
        return k["intron_evidence"], "+".join(src)

    rows = []
    for r in FL.sort_values("locus").itertuples():
        if r.locus not in C:
            continue
        cm = C[r.locus]
        cex = cm["cds"]
        gl = [g for g in str(r.existing_model).split(",") if g and g != "nan"]
        g0 = gl[0] if gl else None
        wex = W[g0]["cds"] if g0 in W else None
        rel = relation(wex, cex)
        m10 = r.existing_model_class if isinstance(r.existing_model_class, str) else "missing"
        if m10 in ("merged_with_neighbour", "split"):
            rel = f"{rel};module10:{m10}"
        complete15 = r.model_tier in ("curated_cDNA_supported", "complete_ORF_homology_model")
        cspan = (cex[0][0], cex[-1][1])
        d = dict(locus=r.locus, wbps_genes=",".join(gl) if gl else "", contig=cm["contig"], strand=cm["strand"],
                 curated_model_tier=r.model_tier, curated_completeness=r.completeness, in_round0_comparison_set_15=complete15,
                 module10_existing_model_class_round0=m10, relation_recomputed=rel,
                 curated_cds=G.exons_to_str(cex), wbps_cds=G.exons_to_str(wex) if wex else "")
        if wex is None:
            d.update(curated_only_introns="", wbps_only_introns="", wbps_introns_outside_curated_cds="",
                     curated_introns_outside_wbps_cds="", rna_verdict="not_assessable_no_WBPS_model")
            rows.append(d); continue
        wspan = (wex[0][0], wex[-1][1])
        ci, wi = set(G.introns_of(cex)), set(G.introns_of(wex))
        conly = sorted(ci - wi); wonly = sorted(wi - ci)
        w_out = [x for x in wonly if x[1] < cspan[0] or x[0] > cspan[1]]
        c_out = [x for x in conly if x[1] < wspan[0] or x[0] > wspan[1]]
        conly_in = [x for x in conly if x not in c_out]
        wonly_in = [x for x in wonly if x not in w_out]
        cc = {x: cls(cm["contig"], *x) for x in conly}
        wc = {x: cls(cm["contig"], *x) for x in wonly}
        fmt = lambda xs, k: ";".join(f"{a}-{b}:{k[(a, b)][0]}" + (f"[{k[(a, b)][1]}]" if k[(a, b)][1] else "") for a, b in xs)
        d.update(curated_only_introns=fmt(conly_in, cc), wbps_only_introns=fmt(wonly_in, wc),
                 wbps_introns_outside_curated_cds=fmt(w_out, wc), curated_introns_outside_wbps_cds=fmt(c_out, cc))
        c_sup = sum(cc[x][0] == "RNA_supported" for x in conly_in)
        c_con = sum(cc[x][0] == "contradicted_by_RNA" for x in conly_in)
        w_sup = sum(wc[x][0] == "RNA_supported" for x in wonly_in)
        w_con = sum(wc[x][0] == "contradicted_by_RNA" for x in wonly_in)
        if rel.startswith("identical_CDS"):
            v = "identical_models"
        elif c_con > 0 and w_con > 0:
            v = "both_contradicted"
        elif c_con > 0:
            v = "curated_contradicted"
        elif c_sup > 0 and w_sup > 0:
            v = "both_partially"
        elif c_sup > 0:
            v = "curated_RNA_supported"
        elif w_sup > 0 and w_con > 0:
            v = "WBPS_supported_in_part_and_contradicted_in_part"
        elif w_sup > 0:
            v = "WBPS_RNA_supported"
        elif w_con > 0:
            v = "WBPS_contradicted_curated_not_validated"
        else:
            v = "differs_from_homology_model_only"
        d["rna_verdict"] = v
        d.update(n_curated_only_supported=c_sup, n_curated_only_contradicted=c_con, n_wbps_only_supported=w_sup,
                 n_wbps_only_contradicted=w_con)
        rows.append(d)
    T = pd.DataFrame(rows)
    G.write_tsv(T, "wbps_vs_curated_models.tsv", sort=["locus"])

    summ = []
    for setname, X in (("round0_set_15_complete_curated", T[T.in_round0_comparison_set_15]),
                       ("all_52_curated_models", T)):
        n = len(X)
        def c(v): return int((X.rna_verdict == v).sum())
        summ.append(dict(comparison_set=setname, n_loci_compared=n,
                         n_identical_models=c("identical_models"),
                         n_differ_from_curated=n - c("identical_models") - c("not_assessable_no_WBPS_model"),
                         n_correction_of_WBPS_supported_by_RNA=c("curated_RNA_supported"),
                         loci_correction_supported=";".join(X[X.rna_verdict == "curated_RNA_supported"].locus),
                         loci_correction_support_sources=";".join(f"{a}:{b}" for a, b in zip(
                             X[X.rna_verdict == "curated_RNA_supported"].locus, X[X.rna_verdict == "curated_RNA_supported"].curated_only_introns)),
                         n_RNA_supports_WBPS_against_curated=c("WBPS_RNA_supported") + c("curated_contradicted"),
                         loci_RNA_supports_WBPS=";".join(X[X.rna_verdict.isin(["WBPS_RNA_supported", "curated_contradicted"])].locus),
                         n_curated_contradicted=c("curated_contradicted"),
                         n_both_partially=c("both_partially"),
                         n_both_contradicted=c("both_contradicted"),
                         loci_both_contradicted=";".join(X[X.rna_verdict == "both_contradicted"].locus),
                         n_WBPS_supported_in_part_and_contradicted_in_part=c("WBPS_supported_in_part_and_contradicted_in_part"),
                         n_WBPS_contradicted_curated_not_validated=c("WBPS_contradicted_curated_not_validated"),
                         n_differ_from_homology_model_only=c("differs_from_homology_model_only"),
                         n_not_assessable_no_WBPS_model=c("not_assessable_no_WBPS_model"),
                         n_round0_label_wrong_exon_boundaries=int((X.module10_existing_model_class_round0 == "wrong_exon_boundaries").sum())))
    G.write_tsv(pd.DataFrame(summ), "wbps_vs_curated_summary.tsv")
    print(pd.DataFrame(summ).T.to_string())


if __name__ == "__main__":
    main()
