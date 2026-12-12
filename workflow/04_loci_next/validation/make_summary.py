#!/usr/bin/env python3
"""One-page Markdown summary of the benchmark tables of one dataset (both rules: tags evalue and bits).

  python workflow/04_loci_next/validation/make_summary.py --dataset tsol_wbps [--tags evalue,bits] [--status final|development]
Reads results/loci_validation/bench_*_<dataset>_<tag>.tsv; writes results/loci_validation/bench_summary_<dataset>.md.
"""
from __future__ import annotations

import argparse
from collections import Counter
from pathlib import Path

import pandas as pd

REPO = Path(__file__).resolve().parents[3]


def md(df: pd.DataFrame, floatfmt=3) -> str:
    if df is None or not len(df):
        return "_(no rows)_\n"
    cols = list(df.columns)
    out = ["| " + " | ".join(map(str, cols)) + " |", "|" + "|".join("---" for _ in cols) + "|"]
    for r in df.itertuples(index=False):
        cells = []
        for v in r:
            if isinstance(v, float):
                cells.append("" if pd.isna(v) else (f"{v:.{floatfmt}f}" if abs(v) < 1000 else f"{v:.0f}"))
            else:
                cells.append(str(v))
        out.append("| " + " | ".join(cells) + " |")
    return "\n".join(out) + "\n"


def rd(res, name, ds, tag):
    p = res / f"bench_{name}_{ds}_{tag}.tsv"
    return pd.read_csv(p, sep="\t") if p.exists() and p.stat().st_size > 1 else pd.DataFrame()


def pct(a, b):
    return f"{a}/{b} = {a / b:.1%}" if b else "n/a"


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--dataset", required=True)
    ap.add_argument("--tags", default="evalue,bits")
    ap.add_argument("--status", default="final", help="final | development")
    ap.add_argument("--resdir", default=str(REPO / "results/loci_validation"))
    ap.add_argument("--note", default="")
    a = ap.parse_args()
    res = Path(a.resdir)
    ds = a.dataset
    tags = a.tags.split(",")
    T = {t: {n: rd(res, n, ds, t) for n in ("gene_recall", "exon_recall", "boundary", "split_merge", "splits", "merges", "missed",
                                             "precision", "family_precision", "novel_classes", "novel_loci", "curated", "miniprot",
                                             "run_info", "locus_domain_concordance")} for t in tags}
    L = []
    label = "FULL GENOME — final numbers" if a.status == "final" else "PARTIAL GENOME — development only (not for the paper)"
    L.append(f"# Locus-caller benchmark on the real genome: `{ds}` ({label})\n")
    if a.note:
        L.append(a.note + "\n")
    for t in tags:
        ri = T[t]["run_info"]
        if len(ri):
            d = dict(zip(ri.key, ri.value))
            L.append(f"* **{t}** rule: loci `{d.get('loci_source')}` ({d.get('n_loci_in_scope')} loci in scope); "
                     f"{d.get('n_protein_coding_genes')} protein-coding genes, {d.get('n_truth_pfam_ga')} Pfam-GA truth genes; "
                     f"HSP tables: `{d.get('hit_tables')}`; covered contigs: {d.get('n_covered_contigs')}; {d.get('locus_domains')}.")
    L.append("")

    # --- side by side with the synthetic set ---
    L.append("## Synthetic set said X — real genome says Y\n")
    rows = []
    for t in tags:
        R, P, SM, BD, FP = (T[t][k] for k in ("gene_recall", "precision", "split_merge", "boundary", "family_precision"))
        if not len(R):
            continue
        g = R[(R.truth_set == "pfam_ga") & (R.family == "ALL") & (R.region == "all")].set_index("locus_set")
        p = P[P.region == "all"].set_index("locus_set")
        s = SM[SM.region == "all"].set_index("locus_set")
        b = BD[(BD.region == "all") & (BD.kind == "gene_both_ends")].set_index("locus_set")
        f = FP[(FP.region == "all") & (FP.family == "ALL_pfam_defined")].set_index("locus_set")
        rows.append(dict(metric=f"gene recall, any family, clean loci [{t}]", synthetic="28/28 = 100 %",
                         real=pct(int(g.loc["clean", "found_any"]), int(g.loc["clean", "n_genes"]))))
        rows.append(dict(metric=f"gene recall, right family strict / lenient, clean [{t}]", synthetic="28/28 family correct",
                         real=f"{g.loc['clean', 'recall_strict']:.1%} / {g.loc['clean', 'recall_lenient']:.1%}"))
        hcr = "hc_v0" if t == "evalue" else "hc_v1"  # rule each run reports (evalue = original rule v0)
        rows.append(dict(metric=f"gene recall, any family, {hcr} loci [{t}]", synthetic="—",
                         real=pct(int(g.loc[hcr, "found_any"]), int(g.loc[hcr, "n_genes"]))))
        rows.append(dict(metric=f"precision: clean loci on annotated or partially annotated genes [{t}]", synthetic="29/29 = 100 %",
                         real=pct(int(p.loc["clean", "annotated"] + p.loc["clean", "partially_annotated"]), int(p.loc["clean", "n_loci"]))))
        if "clean" in f.index:
            rows.append(dict(metric=f"family precision: annotated clean loci of Pfam-defined families whose gene has that Pfam [{t}]",
                             synthetic="(not measured)", real=pct(int(f.loc["clean", "gene_has_family_pfam_strict"]), int(f.loc["clean", "n_annotated_loci"]))))
        rows.append(dict(metric=f"merge: clean loci on truth genes overlapping CDS of >= 2 genes [{t}]", synthetic="0",
                         real=pct(int(s.loc["clean", "n_merge_loci_truth"]), int(s.loc["clean", "n_loci_on_truth_genes"]))))
        rows.append(dict(metric=f"split: truth genes covered by >= 2 clean loci [{t}]", synthetic="1/28",
                         real=pct(int(s.loc["clean", "n_split_genes"]), int(s.loc["clean", "n_truth_genes_found"]))))
        if "clean" in b.index:
            rows.append(dict(metric=f"both gene ends within 30 nt (1:1 pairs, clean) [{t}]", synthetic="23/27 = 85 %",
                             real=f"{b.loc['clean', 'frac_abs_le_30']:.1%} of {int(b.loc['clean', 'n'])} (median max-end error {b.loc['clean', 'abs_median']:.0f} nt)"))
    L.append(md(pd.DataFrame(rows)))
    L.append("**Pilot (15 tuning contigs) vs rest** — clean loci:\n")
    prow = []
    for t in tags:
        R, P, SM, BD, E = (T[t][k] for k in ("gene_recall", "precision", "split_merge", "boundary", "exon_recall"))
        if not len(R):
            continue
        for reg in ("pilot", "rest", "all"):
            g = R[(R.truth_set == "pfam_ga") & (R.family == "ALL") & (R.locus_set == "clean") & (R.region == reg)]
            p = P[(P.locus_set == "clean") & (P.region == reg)]
            s_ = SM[(SM.locus_set == "clean") & (SM.region == reg)]
            b = BD[(BD.locus_set == "clean") & (BD.region == reg) & (BD.kind == "gene_both_ends")]
            e = E[(E.locus_set == "clean") & (E.region == reg) & (E.position == "all") & (E.len_class == "<90")]
            prow.append(dict(rule=t, region=reg, truth_genes=int(g.n_genes.iloc[0]) if len(g) else 0,
                             recall_any=g.recall_any.iloc[0] if len(g) else None, recall_strict=g.recall_strict.iloc[0] if len(g) else None,
                             exon_lt90_recall=e.recall_any.iloc[0] if len(e) else None,
                             split_rate=s_.split_rate.iloc[0] if len(s_) else None, merge_rate_truth=s_.merge_rate_truth.iloc[0] if len(s_) else None,
                             clean_loci=int(p.n_loci.iloc[0]) if len(p) else 0, frac_annot_or_partial=p.frac_annotated_or_partial.iloc[0] if len(p) else None,
                             both_ends_le30=b.frac_abs_le_30.iloc[0] if len(b) else None, n_1to1=int(b.n.iloc[0]) if len(b) else 0))
    L.append(md(pd.DataFrame(prow)))

    for t in tags:
        X = T[t]
        if not len(X["gene_recall"]):
            continue
        L.append(f"## Rule `{t}`\n")
        HC = "hc_v0" if t == "evalue" else "hc_v1"
        R = X["gene_recall"]
        L.append("**Gene-level recall** (truth = Pfam-GA genes of Pfam-defined families; adhesome = canonical master table, R1-31):\n")
        d = R[(R.family == "ALL")][["truth_set", "locus_set", "region", "n_genes", "recall_any", "recall_strict", "recall_lenient",
                                    "cds_cov_median_found", "n_split"]]
        d = d[d.locus_set.isin(["all", "clean", "hc_v0", "hc_v1"]) & ((d.region == "all") | ((d.truth_set == "pfam_ga") & (d.locus_set == "clean")))]
        L.append(md(d))
        fam = R[(R.truth_set == "pfam_ga") & (R.locus_set == "clean") & (R.region == "all") & (R.family != "ALL")]
        L.append("Per family (pfam_ga, clean loci, all contigs): " + "; ".join(
            f"{r.family} {r.found_any}/{r.n_genes} (strict {r.found_strict})" for r in fam.itertuples()) + "\n")
        E = X["exon_recall"]
        if len(E):
            e = E[(E.locus_set == "clean") & (E.region == "all") & E.position.isin(["all", "first", "last"])]
            L.append("**Exon-level recall** (clean loci; any = >= 1 nt covered; `_found_genes` = among exons of genes found):\n")
            L.append(md(e[["position", "len_class", "n_exons", "recall_any", "recall_half", "recall_any_found_genes"]]))
        BD = X["boundary"]
        if len(BD):
            L.append("**Boundary error** (1:1 gene–locus pairs; splice = internal CDS exon boundaries covered by one segment; positive = truncated / into intron):\n")
            L.append(md(BD[(BD.locus_set == "clean") & ((BD.region == "all") | (BD.kind == "gene_both_ends"))][["region", "kind", "n", "abs_median", "abs_q75", "abs_q90", "frac_abs_le_30",
                                                       "frac_abs_le_90", "frac_signed_gt30", "frac_signed_lt_minus30"]]))
        SM = X["split_merge"]
        if len(SM):
            L.append("**Splits and merges** (fault attribution = automatic classification from chain/target coordinates, see splits/merges tables):\n")
            L.append(md(SM[SM.locus_set.isin(["all", "clean", HC]) & ((SM.region == "all") | (SM.locus_set == "clean"))][["locus_set", "region", "n_split_genes", "split_rate", "n_merge_loci_truth",
                                                                         "merge_rate_truth", "merge_rate_any"] +
                                                                        [c for c in ("split_fault_counts", "merge_fault_counts") if c in SM]]))
        M = X["missed"]
        if len(M):
            c = Counter(r.split("(")[0] for r in M.reason_primary)
            L.append(f"**Missed truth genes** (no clean locus): {len(M)} — " + "; ".join(f"{k}: {v}" for k, v in c.most_common()) + "\n")
        P = X["precision"]
        if len(P):
            L.append("**Precision against gene models** (annotate_loci status; antisense_only = novel with opposite-strand CDS):\n")
            L.append(md(P[P.locus_set.isin(["all", "clean", "hc_v0", "hc_v1"]) & ((P.region == "all") | (P.locus_set == "clean"))]))
        FP = X["family_precision"]
        if len(FP):
            f = FP[(FP.locus_set == "clean") & (FP.region == "all")].sort_values("n_annotated_loci", ascending=False)
            L.append("**Family precision** (annotated clean loci; gene carries a GA Pfam of the locus family): " + "; ".join(
                f"{r.family} {r.gene_has_family_pfam_strict}/{r.n_annotated_loci}" for r in f.head(12).itertuples()) + "\n")
        DC = X["locus_domain_concordance"]
        if len(DC):
            d = DC[(DC.region == "all") & DC.locus_set.isin(["clean", HC]) & DC.annotation_status.isin(["any", "novel"])]
            L.append("**Locus family vs Pfam on the translated locus** (locus_domains.py; confirmed / not_confirmed among loci of Pfam-defined families):\n")
            L.append(md(d[["scope", "locus_set", "annotation_status", "n_scanned", "n_with_any_pfam", "confirmed", "not_confirmed",
                           "no_pfam_signature", "frac_confirmed_of_pfam_defined"]]))
        NC = X["novel_classes"]
        if len(NC):
            L.append("**What the novel clean loci are**:\n")
            L.append(md(NC[(NC.region == "all") & NC.subset.isin(["all_clean_novel", HC])]))
        C = X["curated"]
        if len(C):
            L.append("**Curated OAF loci** (module 10, independent truth):\n")
            c = C[(C.region == "all") & C.locus_set.isin(["all", "clean", HC]) & C.group.isin(["all", "complete", "partial", "cDNA_supported"])]
            L.append(md(c[["group", "locus_set", "n_curated", "found", "map_1to1", "map_split", "map_merged", "map_split_merged",
                           "fam_taeniid_onco_antigen", "fam_fn3", "fam_other", "delta5_abs_median", "delta3_abs_median",
                           "both_ends_within_30", "exon_first_recovered", "exon_last_recovered", "exon_<90_recovered"]]))
        MP = X["miniprot"]
        if len(MP):
            L.append("**miniprot agreement** (best target, ±30 kb window; definitions in benchmark_miniprot.py):\n")
            MP = MP[(MP.region == "all") & ((MP.stratum == "all") | MP.stratum.str.startswith(HC))] if "stratum" in MP else MP
            L.append(md(MP[["comparison"] + (["stratum"] if "stratum" in MP else []) + ["region", "n", "n_aligned", "frac_same_place", "frac_RO_ge_0_8", "frac_RO_ge_0_5",
                            "median_mp_exons_hit", "frac_both_ends_within_30", "frac_both_ends_within_90",
                            "frac_mp_extends_5p_gt30", "frac_mp_extra_first_exon", "frac_mp_extra_last_exon"]]))
    sp = res / f"bench_sweep_recall_precision_{ds}.tsv"
    if sp.exists():
        S = pd.read_csv(sp, sep="\t")
        s = S[(S.region == "all") & S.locus_set.isin(["clean"])].copy()
        s["_k"] = pd.to_numeric(s.anchor_threshold, errors="coerce")
        s = s.sort_values(["anchor_mode", "_k"])
        L.append("## Anchor sweep (recall / precision vs anchor threshold; all contigs)\n")
        L.append(md(s[["setting", "locus_set", "n_loci", "recall_any", "recall_strict", "frac_annotated_or_partial", "n_novel",
                       "n_antisense_only", "family_precision_strict", "n_split_genes", "n_merge_loci_any_gene"]]))
    L.append("""## Definitions and limitations
* Truth genes: WBPS19 protein-coding genes (longest-CDS transcript) whose protein has a GA-threshold Pfam domain of a
  `b_route == yes` family of `config/adhesion_families.tsv`. Found = >= 1 nt of locus aligned segments inside the CDS on
  the same strand. Strict family = locus `family` in the gene's family set; lenient = LENIENT map in
  `benchmark_gene_models.py` (validate_loci HEADLINE sets + cadherin/protocadherin, igsf/cam_named/icam/fn3, laminin/egf).
* The gene models are themselves imperfect (module 10 found 9/15 assessable OAF models with wrong exon boundaries);
  "merges" with `annotation_probable` fault (one library protein aligns collinearly across two WBPS genes, whose
  proteins together are no longer than 1.3x the target) are most likely fragmented gene models, not caller errors;
  that attribution is automatic and was not checked by hand for every case.
* Recall against Pfam-defined genes is circular to a degree: the library was assembled from proteins carrying these
  domains, so genes with these domains are the easiest case. Lineage-specific genes without a Pfam signature (e.g. the
  OAF) are covered only by the curated set.
* Boundary errors are measured on locus footprints (union of HSP segments); MMseqs2 does not search ORFs < 30 codons,
  so short first/last exons are expected to be missed (exon table, `first` rows).
* Pilot = the 15 contigs on which `repeat_like` and the high-confidence thresholds were tuned; every table has pilot / rest rows.
""")
    out = res / f"bench_summary_{ds}.md"
    out.write_text("\n".join(L))
    print(out)


if __name__ == "__main__":
    main()
