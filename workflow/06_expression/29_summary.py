#!/usr/bin/env python3
"""Brief B, step 29: checks, per-locus digest, figure data/figure and SUMMARY.md (all numbers from tables).

Checks:
 (i)   check_egg_vs_previous.tsv: at the two full-depth egg BAMs, recount every intron of
       results/antigen_family/rnaseq_intron_support.tsv (egg_rep1/2) with (a) the previous convention (primary
       read records with the exact N, no anchor rule, both mates counted) and (b) the shared fragment convention
       (22_junctions.py), and compare with the stored `spliced_reads` and with junctions_genomewide;
 (ii-iv) check_key_loci_introns.tsv / check_key_loci_coverage.tsv: L084 (TsM_000120000), L060 (TsM_000334200),
       L050 (TSOL18, TsM_000390400), L077 (TsM_001033600), every library + ESTs;
 (v)   check_housekeeping.tsv: 20 most highly and constitutively expressed multi-intron WBPS genes (rank by the
       minimum salmon TPM over the 31 non-egg libraries, results/expression/salmon_gene_tpm.tsv; >= 2 introns;
       egg libraries excluded from the selection only, because their parasite signal is mostly genomic DNA), fraction of their
       annotated introns with >= 2 unique fragments per library.
Digest: locus_evidence_digest.tsv (one row per locus x model) and locus_model_support.tsv (one row per locus).
  intron supported = >= 2 unique spliced fragments in >= 1 library (pass 1; pass-2 column given separately);
  contradicted = see 28_locus_evidence.py; model status: all_introns_supported / partially_supported /
  no_intron_supported / single_exon (no intron to test); these are evidence descriptions, not model grades.
  Model sets: WBPS, curated, locus_model (r1 additions), ORF. The locus category compares the WBPS set with the
  alternative model of the locus (curated, else locus_model -> category locus_model_supported_only).
Fix-back B additions: old_vs_new_counts.tsv (v1 tables in superseded_v1/ vs current), new_loci_evidence.tsv,
  est_caveat_tsol18_evidence.tsv; SUMMARY sections 0 (revision), 1 (thread count), 4 (vi) (thread check, from
  29b_check_thread_determinism.sh), 5.1 (EST stage caveat; paper sentences from 29c_est_paper_text.py, chosen by id in
  QUOTE_IDS / QUOTE_ROWS); housekeeping selection restricted to protein-coding WBPS genes.
Figure: fig_junction_support_by_stage.{png,pdf} from fig_junction_support_by_stage_data.tsv (PDF without CreationDate,
  so that re-runs are byte-identical).
Usage: python3 -I 29_summary.py [REPO_ROOT]       (run under slots.py 1)
"""
import collections, sys
from pathlib import Path
import numpy as np
import pandas as pd
import pysam

ROOT = Path(sys.argv[1]).resolve() if len(sys.argv) > 1 else Path(__file__).resolve().parents[2]
SE = ROOT / "results/expression/splice_evidence"; AF = ROOT / "results/antigen_family"
EGG = {"egg_rep1": "SRR14668032", "egg_rep2": "SRR14668033"}
KEY = {"tsol_wbps:L084": "TsM_000120000", "tsol_wbps:L060": "TsM_000334200", "tsol_wbps:L050": "TsM_000390400 (TSOL18)",
       "tsol_wbps:L077": "TsM_001033600"}


def recount(bam, contig, s, e):
    """(records_any_anchor, fragments_anchor8, fragments_anchor8_unique) for intron [s,e] in a BAM."""
    rec = 0; fr = {}
    with pysam.AlignmentFile(str(bam), "rb") as bf:
        for r in bf.fetch(contig, max(0, s - 2), e + 1):
            if r.is_unmapped or r.is_secondary or r.is_supplementary or "N" not in r.cigarstring:
                continue
            pos = r.reference_start; cur = 0; blocks = []; js = []
            for op, n in r.cigartuples:
                if op in (0, 7, 8): cur += n; pos += n
                elif op == 2: pos += n
                elif op == 3: blocks.append(cur); cur = 0; js.append((pos + 1, pos + n)); pos += n
            blocks.append(cur)
            for i, j in enumerate(js):
                if j == (s, e):
                    rec += 1
                    if blocks[i] >= 8 and blocks[i + 1] >= 8:
                        u = (r.get_tag("NH") if r.has_tag("NH") else 1) == 1
                        q = r.query_name[:-2] if r.query_name.endswith(("/1", "/2")) else r.query_name
                        fr[q] = fr.get(q, True) and u
    return rec, len(fr), sum(fr.values())


def md_table(df, n=None):
    d = df if n is None else df.head(n)
    cols = list(d.columns)
    out = ["| " + " | ".join(map(str, cols)) + " |", "|" + "---|" * len(cols)]
    for r in d.itertuples(index=False):
        out.append("| " + " | ".join("" if (isinstance(v, float) and np.isnan(v)) else str(v) for v in r) + " |")
    return "\n".join(out)


def main():
    L = pd.read_csv(SE / "loci.tsv", sep="\t")
    v1map = pd.read_csv(SE / "locus_id_map_v1_v2.tsv", sep="\t")
    C = pd.read_csv(SE / "candidate_introns.tsv", sep="\t")
    LONG = pd.read_csv(SE / "intron_support_by_library.tsv", sep="\t")
    W = pd.read_csv(SE / "intron_support_by_stage.tsv", sep="\t")
    COV = pd.read_csv(SE / "exon_coverage.tsv", sep="\t")
    LIB = pd.read_csv(SE / "libraries.tsv", sep="\t")
    RUNS = pd.read_csv(ROOT / "manifests/rnaseq_hisat2_runs.tsv", sep="\t")
    EST = pd.read_csv(SE / "est_intron_support.tsv", sep="\t")
    EH = pd.read_csv(SE / "est_locus_hits.tsv", sep="\t")
    ESUM = pd.read_csv(SE / "est_alignment_summary.tsv", sep="\t")
    ELIB = pd.read_csv(SE / "est_libraries.tsv", sep="\t")
    FL = pd.read_csv(AF / "family_loci.tsv", sep="\t"); FL = FL[FL.assembly_tag == "tsol_wbps"].set_index("locus")

    # ---------- (i) egg check
    old = pd.read_csv(AF / "rnaseq_intron_support.tsv", sep="\t")
    old = old[old.library.isin(EGG)].copy()
    gw = {}
    for lab, run in EGG.items():
        j = pd.read_csv(ROOT / f"data/rnaseq/hisat2/junctions/{run}_full.junctions.tsv.gz", sep="\t")
        gw[lab] = j.set_index(["contig", "intron_start", "intron_end"])
    rows = []
    for r in old.itertuples():
        c = FL.loc[r.locus, "contig"]
        bam = ROOT / f"data/antigen_family/rnaseq/{EGG[r.library]}.tsol_wbps.bam"
        rec, fr, fru = recount(bam, c, r.start, r.end)
        k = (c, r.start, r.end)
        g = gw[r.library]
        rows.append(dict(locus=r.locus, library=r.library, run=EGG[r.library], model=r.model, intron=r.intron, contig=c,
                         intron_start=r.start, intron_end=r.end, previous_spliced_reads=r.spliced_reads,
                         recount_previous_convention_records=rec, fragments_anchor8=fr, fragments_anchor8_unique=fru,
                         genomewide_table_fragments=int(g.fragments.get(k, 0)) if k in g.index else 0,
                         genomewide_table_unique=int(g.fragments_unique.get(k, 0)) if k in g.index else 0))
    E1 = pd.DataFrame(rows)
    E1["previous_reproduced"] = E1.previous_spliced_reads == E1.recount_previous_convention_records
    E1["genomewide_equals_recount"] = (E1.fragments_anchor8 == E1.genomewide_table_fragments) & (
        E1.fragments_anchor8_unique == E1.genomewide_table_unique)
    E1["difference_new_minus_previous"] = E1.fragments_anchor8 - E1.previous_spliced_reads
    E1.to_csv(SE / "check_egg_vs_previous.tsv", sep="\t", index=False)

    # ---------- (ii)-(iv) key loci
    keyloc = {}
    for oaf, lab in KEY.items():
        sub = L[L.oaf_loci.fillna("").str.split(",").apply(lambda x: oaf in x)]
        keyloc[sub.locus_id.iloc[0]] = f"{oaf} {lab}"
    K = LONG[LONG.locus_id.isin(keyloc)]
    K = K.assign(key_locus=K.locus_id.map(keyloc),
                 stage_column=np.where(K.depth == "first_10M_pairs", K.stage_group, K.stage_group + "_fulldepth"))
    K = K.merge(EST[["intron_row", "est_exact", "est_by_library"]], on="intron_row", how="left")
    K.to_csv(SE / "check_key_loci_introns.tsv", sep="\t", index=False)
    KC = COV[COV.locus_id.isin(keyloc)].assign(key_locus=lambda d: d.locus_id.map(keyloc))
    KC.to_csv(SE / "check_key_loci_coverage.tsv", sep="\t", index=False)

    # ---------- (v) housekeeping
    tpm = pd.read_csv(ROOT / "results/expression/salmon_gene_tpm.tsv", sep="\t").set_index("gene_id")
    noegg = [c for c in tpm.columns if c in set(LIB.run) and c not in EGG.values()]
    gwi = pd.read_csv(SE / "wbps_introns_genomewide.tsv.gz", sep="\t")
    gwi = gwi[gwi.biotype == "protein_coding"]   # selection unchanged by the added nontranslating_CDS models
    nint = gwi.groupby("gene").transcript.first()
    ints_per_gene = gwi.groupby("gene").size()
    elig = ints_per_gene[ints_per_gene >= 2].index
    t = tpm.loc[tpm.index.intersection(elig), noegg]
    hk = t.min(axis=1).sort_values(ascending=False).head(20)
    hki = gwi[gwi.gene.isin(hk.index)]
    hrows = []
    for lb in LIB[LIB.status == "ok"].library:
        j = pd.read_csv(ROOT / f"data/rnaseq/hisat2/junctions/{lb}.junctions.tsv.gz", sep="\t")
        j = j.set_index(["contig", "intron_start", "intron_end"]).fragments_unique
        for g, gi in hki.groupby("gene"):
            u = [int(j.get((c, s, e), 0)) for c, s, e in zip(gi.contig, gi.intron_start, gi.intron_end)]
            hrows.append(dict(gene=g, min_tpm_non_egg=round(hk[g], 1), library=lb, introns=len(u),
                              introns_ge2_unique=sum(x >= 2 for x in u), introns_ge1_unique=sum(x >= 1 for x in u),
                              median_unique_per_intron=float(np.median(u))))
    HK = pd.DataFrame(hrows).merge(LIB[["library", "stage_group"]], on="library")
    HK.to_csv(SE / "check_housekeeping.tsv", sep="\t", index=False)
    HKs = HK.groupby(["library", "stage_group"]).agg(introns=("introns", "sum"), supported=("introns_ge2_unique", "sum")).reset_index()
    HKs["fraction_supported"] = (HKs.supported / HKs.introns).round(3)

    # ---------- digest
    MI = C[C.model_source != "novel"]
    lu = LONG[LONG.model_source != "novel"]
    sup1 = lu.groupby("intron_row").p1_unique.max() >= 2
    sup2 = lu.groupby("intron_row").p2_unique.max() >= 2
    MI = MI.assign(sup_p1=MI.intron_row.map(sup1).fillna(False).astype(bool), sup_p2=MI.intron_row.map(sup2).fillna(False).astype(bool),
                   est=MI.intron_row.map(EST.set_index("intron_row").est_exact).fillna(0).astype(int),
                   est_nc=MI.intron_row.map(EST.set_index("intron_row").est_exact_excl_caveat_libs).fillna(0).astype(int))
    MI["contradicted_stage_groups"] = MI.contradicted_stage_groups.fillna("")
    MI["competitor_dominant_stage_groups"] = MI.competitor_dominant_stage_groups.fillna("")
    ME = pd.read_csv(SE / "model_exons.tsv", sep="\t")
    models = ME.groupby(["locus_id", "model_source", "model_id"]).agg(model_strand=("model_strand", "first"),
                                                                       n_exons=("exon_start", "size"),
                                                                       model_note=("model_note", "first")).reset_index()
    dg = []
    for m in models.itertuples():
        mi = MI[(MI.locus_id == m.locus_id) & (MI.model_source == m.model_source) & (MI.model_id == m.model_id)]
        n = len(mi); s1 = int(mi.sup_p1.sum()); s2 = int(mi.sup_p2.sum()); con = int(mi.contradicted.sum())
        status = ("orf_fragment_no_gene_model" if m.model_source.startswith("ORF:") else "single_exon" if n == 0 else "all_introns_supported" if s1 == n else
                  "partially_supported" if s1 > 0 else "no_intron_supported")
        lr = lu[lu.intron_row.isin(mi.intron_row)].groupby(["library", "stage_group"]).p1_unique.sum().reset_index()
        best = lr.sort_values("p1_unique", ascending=False).head(1)
        cv = COV[(COV.locus_id == m.locus_id) & (COV.model_source == m.model_source) & (COV.model_id == m.model_id)]
        cv10 = cv[cv.depth == "first_10M_pairs"]
        bys = cv10.groupby("stage_group").exon_rpm.mean()
        eh = EH[(EH.locus_id == m.locus_id) & EH.primary & EH.overlaps_exons_of.fillna("").str.split(";").apply(lambda x: m.model_source in x)]
        ehn = eh[eh.est_stage_caveat.fillna("") == ""]
        cgs = sorted({g for x in mi.contradicted_stage_groups for g in x.split(",") if g})
        dgs = sorted({g for x in mi.competitor_dominant_stage_groups for g in x.split(",") if g})
        dg.append(dict(locus_id=m.locus_id, model_source=m.model_source, model_id=m.model_id, model_strand=m.model_strand,
                       model_note=m.model_note, n_exons=m.n_exons, introns_total=n, introns_supported_p1=s1,
                       introns_supported_p2=s2, introns_contradicted=con,
                       introns_shared_with_other_model_set=int(mi.shared_wbps_curated.sum()),
                       introns_supported_list=";".join(str(int(x)) for x in mi[mi.sup_p1].intron_index_5p),
                       introns_contradicted_list=";".join(f"{int(i)}(vs {b}:{u})" for i, b, u in
                                                          zip(mi[mi.contradicted].intron_index_5p, mi[mi.contradicted].best_competitor,
                                                              mi[mi.contradicted].best_competitor_pooled_p1_unique)),
                       spliced_unique_pooled_p1=int(mi.pooled_p1_unique.sum()),
                       best_library=(best.library.iloc[0] if len(best) and best.p1_unique.iloc[0] > 0 else ""),
                       best_library_stage=(best.stage_group.iloc[0] if len(best) and best.p1_unique.iloc[0] > 0 else ""),
                       best_library_spliced_unique=(int(best.p1_unique.iloc[0]) if len(best) else 0),
                       max_exon_rpm_10M=round(cv10.exon_rpm.max(), 3) if len(cv10) else np.nan,
                       max_exon_rpm_library=(cv10.sort_values("exon_rpm").library.iloc[-1] if len(cv10) else ""),
                       best_stage_mean_exon_rpm=(bys.idxmax() if len(bys) else ""),
                       best_stage_mean_exon_rpm_value=(round(bys.max(), 3) if len(bys) else np.nan),
                       est_overlapping_exons=eh.accession.nunique(), introns_with_est=int((mi.est > 0).sum()),
                       est_spliced_any_intron=int(mi.est.sum()),
                       status_rnaseq=status,
                       introns_contradicted_any_stage_group=int(mi.contradicted_any_stage_group.sum()),
                       contradicted_stage_groups=",".join(cgs), competitor_dominant_stage_groups=",".join(dgs),
                       introns_contradicted_by_stage_group=";".join(
                           f"{int(i)}({g})" for i, g in zip(mi.intron_index_5p, mi.contradicted_stage_groups) if g),
                       est_overlapping_exons_excl_caveat_libs=ehn.accession.nunique(),
                       introns_with_est_excl_caveat_libs=int((mi.est_nc > 0).sum()),
                       est_spliced_any_intron_excl_caveat_libs=int(mi.est_nc.sum()),
                       est_stage_caveat=",".join(sorted(set(eh.est_stage_caveat.fillna("")) - {""}))))
    ANN = ["r1_addition_loci", "family_class_r1", "in_final_OAF_set", "in_final_oncA_like_set", "r1_additions_family_class",
           "union_genes_family_class", "current_OAF_locus", "current_oncA_like_locus", "prerevision_only", "prerevision_only_genes"]
    D = pd.DataFrame(dg).merge(L[["locus_id", "locus_key", "oaf_loci", "wbps_oaf_genes", "wbps_oncA_like_genes"] + ANN], on="locus_id")
    D = D[["locus_id", "locus_key", "oaf_loci", "wbps_oaf_genes", "wbps_oncA_like_genes"] + [c for c in D.columns if c not in
          ["locus_id", "locus_key", "oaf_loci", "wbps_oaf_genes", "wbps_oncA_like_genes"] + ANN] + ANN]
    D.to_csv(SE / "locus_evidence_digest.tsv", sep="\t", index=False)

    def setstat(sub):
        if not len(sub): return "absent"
        order = ["all_introns_supported", "partially_supported", "no_intron_supported", "single_exon"]
        return sorted(sub.status_rnaseq, key=order.index)[0]
    lrows = []
    for loc in L.itertuples():
        d = D[D.locus_id == loc.locus_id]
        w = d[d.model_source.str.startswith("WBPS:")]; c = d[d.model_source.str.startswith("curated:")]
        lm = d[d.model_source.str.startswith("locus_model:")]
        ws, cs, ls_ = setstat(w), setstat(c), setstat(lm)
        # the alternative (non-WBPS) model of a locus: the curated model, else the r1 locus model
        alt_is_lm = cs == "absent" and ls_ != "absent"
        cs_cat = ls_ if alt_is_lm else cs
        wcon = int(w.introns_contradicted.sum()); ccon = int(c.introns_contradicted.sum())
        nov = C[(C.locus_id == loc.locus_id) & (C.model_source == "novel")]
        nu = W.set_index("intron_row").reindex(nov.intron_row)
        good = lambda s: s == "all_introns_supported"
        if ws == "absent" and cs == "absent" and ls_ == "absent": cat = "no_gene_model_ORF_fragment_only"
        elif good(ws) and good(cs_cat): cat = "both_supported"
        elif good(ws) and not good(cs_cat): cat = "WBPS_supported_only"
        elif good(cs_cat) and not good(ws): cat = "locus_model_supported_only" if alt_is_lm else "curated_supported_only"
        elif "partially_supported" in (ws, cs_cat): cat = "partial_support_only"
        elif {ws, cs_cat} <= {"single_exon", "absent"}: cat = "no_intron_to_test"
        elif ((nov.pooled_p1_unique >= 2).any() or (C[C.locus_id == loc.locus_id].pooled_p1_unique >= 1).any()):
            cat = "neither_supported_other_junctions_observed"
        else: cat = "neither_supported_no_spliced_reads"
        lrows.append(dict(locus_id=loc.locus_id, locus_key=loc.locus_key, oaf_loci=loc.oaf_loci,
                          wbps_models=loc.wbps_models_tested, wbps_status=ws, wbps_introns_contradicted=wcon,
                          curated_status=cs, curated_introns_contradicted=ccon, category=cat,
                          wbps_introns=int(w.introns_total.sum()), wbps_introns_with_est=int(w.introns_with_est.sum()),
                          curated_introns=int(c.introns_total.sum()), curated_introns_with_est=int(c.introns_with_est.sum()),
                          novel_junctions=len(nov),
                          novel_junctions_ge10_unique_pooled=int((nov.pooled_p1_unique >= 10).sum()),
                          spliced_unique_pooled_all_models=int(d.spliced_unique_pooled_p1.sum()),
                          max_exon_rpm_10M=d.max_exon_rpm_10M.max() if len(d) else np.nan,
                          est_overlapping=EH[(EH.locus_id == loc.locus_id) & EH.primary].accession.nunique(),
                          locus_model_status=ls_, locus_model_introns_contradicted=int(lm.introns_contradicted.sum()),
                          locus_model_introns=int(lm.introns_total.sum()), locus_model_introns_with_est=int(lm.introns_with_est.sum()),
                          introns_contradicted_any_stage_group=int(d.introns_contradicted_any_stage_group.sum()),
                          est_overlapping_excl_caveat_libs=EH[(EH.locus_id == loc.locus_id) & EH.primary &
                                                              (EH.est_stage_caveat.fillna("") == "")].accession.nunique(),
                          model_introns_with_est=int(d.introns_with_est.sum()),
                          model_introns_with_est_excl_caveat_libs=int(d.introns_with_est_excl_caveat_libs.sum()),
                          r1_addition_loci=loc.r1_addition_loci, current_OAF_locus=loc.current_OAF_locus,
                          current_oncA_like_locus=loc.current_oncA_like_locus, prerevision_only=loc.prerevision_only,
                          in_v1_list=loc.locus_id in set(v1map[v1map.relation != "new_in_v2"].locus_id_v2),
                          v1_relation=",".join(sorted(set(v1map[v1map.locus_id_v2 == loc.locus_id].relation)))))
    LS = pd.DataFrame(lrows); LS.to_csv(SE / "locus_model_support.tsv", sep="\t", index=False)

    # ---------- figure (model introns, pooled unique pass-1 per stage group)
    stg = [c for c in W.columns if c.startswith("p1u__")]
    F = W[W.model_source != "novel"].melt(id_vars=["intron_row", "locus_id", "oaf_loci", "model_source", "intron_index_5p"],
                                          value_vars=stg, var_name="stage_group", value_name="unique_spliced_fragments")
    F["stage_group"] = F.stage_group.str.replace("p1u__", "", regex=False)
    F.to_csv(SE / "fig_junction_support_by_stage_data.tsv", sep="\t", index=False)
    try:
        import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
        P = F.pivot_table(index="intron_row", columns="stage_group", values="unique_spliced_fragments")
        P = P.loc[(P.sum(axis=1) > 0)]
        P = P.loc[sorted(P.index)]
        cols = [c for c in P.columns if c != "all_10M"]
        P = P[cols]
        fig, ax = plt.subplots(figsize=(1.0 + 0.45 * len(cols), 1.5 + 0.13 * len(P)))
        im = ax.imshow(np.log10(1 + P.values), aspect="auto", cmap="viridis")
        ax.set_xticks(range(len(cols))); ax.set_xticklabels(cols, rotation=60, ha="right", fontsize=7)
        lab = [f"{r.split('|')[0]} {r.split('|')[2]} {r.split('|')[1].split(':')[1]}" for r in P.index]
        ax.set_yticks(range(len(P))); ax.set_yticklabels(lab, fontsize=5)
        cb = fig.colorbar(im, ax=ax, shrink=0.4); cb.set_label("log10(1 + unique spliced fragments, pooled)", fontsize=7)
        ax.set_title("Model introns with >= 1 unique spliced fragment (pass 1)", fontsize=8)
        fig.tight_layout(); fig.savefig(SE / "fig_junction_support_by_stage.png", dpi=200); fig.savefig(SE / "fig_junction_support_by_stage.pdf", metadata={"CreationDate": None})
    except Exception as ex:  # figure is optional
        print("figure failed:", ex)

    # ---------- old (v1, pre-revision locus list) vs current
    OLD = SE / "superseded_v1"
    Do = pd.read_csv(OLD / "locus_evidence_digest.tsv", sep="\t"); LSo = pd.read_csv(OLD / "locus_model_support.tsv", sep="\t")
    Co = pd.read_csv(OLD / "candidate_introns.tsv", sep="\t"); Lo = pd.read_csv(OLD / "loci.tsv", sep="\t")

    def stats(Dx, LSx, Cx, Lx):
        r = {"merged loci": len(Lx)}
        st = Dx.assign(set=Dx.model_source.str.split(":").str[0])
        for k, g in st.groupby("set"):
            r[f"models {k}"] = len(g)
        for k, g in st[st.introns_total > 0].groupby("set"):
            r[f"models {k} with >= 1 intron"] = len(g)
            r[f"model introns tested {k}"] = int(g.introns_total.sum())
            r[f"model introns supported pass 1 {k}"] = int(g.introns_supported_p1.sum())
            r[f"model introns supported pass 2 {k}"] = int(g.introns_supported_p2.sum())
            r[f"model introns contradicted (pooled) {k}"] = int(g.introns_contradicted.sum())
            if "introns_contradicted_any_stage_group" in g:
                r[f"model introns contradicted in >= 1 stage group {k}"] = int(g.introns_contradicted_any_stage_group.sum())
            r[f"model introns with >= 1 exact EST {k}"] = int(g.introns_with_est.sum())
            if "introns_with_est_excl_caveat_libs" in g:
                r[f"model introns with >= 1 exact EST, flagged EST library excluded {k}"] = int(g.introns_with_est_excl_caveat_libs.sum())
        mc = Cx[Cx.model_source != "novel"]
        r["distinct model-intron coordinates"] = len(mc.drop_duplicates(["contig", "intron_start", "intron_end"]))
        r["novel junction rows"] = int((Cx.model_source == "novel").sum())
        for k, v in LSx.category.value_counts().items():
            r[f"loci: {k}"] = int(v)
        return r
    so, sn = stats(Do, LSo, Co, Lo), stats(D, LS, C, L)
    OVN = pd.DataFrame([dict(metric=k, v1_prerevision=so.get(k, ""), current=sn.get(k, "")) for k in
                        list(dict.fromkeys(list(sn) + list(so)))])
    OVN.to_csv(SE / "old_vs_new_counts.tsv", sep="\t", index=False)
    # loci that are new or whose interval changed, with their evidence
    sup_loc = D.groupby("locus_id").agg(model_introns_supported_p1=("introns_supported_p1", "sum"),
                                        model_introns=("introns_total", "sum")).reset_index()
    NEW = LS[LS.v1_relation != "identical_interval"].merge(sup_loc, on="locus_id", how="left")
    NEW = NEW[["locus_id", "locus_key", "v1_relation", "oaf_loci", "r1_addition_loci", "wbps_models", "category",
               "model_introns", "model_introns_supported_p1", "spliced_unique_pooled_all_models",
               "novel_junctions_ge10_unique_pooled", "max_exon_rpm_10M", "est_overlapping", "est_overlapping_excl_caveat_libs",
               "model_introns_with_est", "model_introns_with_est_excl_caveat_libs"]]
    NEW = NEW.assign(spliced_read_support=NEW.model_introns_supported_p1 > 0,
                     est_support=NEW.model_introns_with_est > 0)
    NEW.to_csv(SE / "new_loci_evidence.tsv", sep="\t", index=False)

    # ---------- EST caveat evidence (TSOL18)
    ESL = pd.read_csv(SE / "est_support_by_library.tsv", sep="\t")
    ESH = pd.read_csv(SE / "est_library_locus_share.tsv", sep="\t")
    k18 = [l for l, v in keyloc.items() if "L050" in v][0]
    t18 = tpm.loc["TsM_000390400", noegg] if "TsM_000390400" in tpm.index else pd.Series(dtype=float)
    l18 = LONG[(LONG.locus_id == k18) & (LONG.model_source == "WBPS:TsM_000390400") & (LONG.depth == "first_10M_pairs")
               & (LONG.stage_group != "egg")]
    c18 = COV[(COV.locus_id == k18) & (COV.model_source == "WBPS:TsM_000390400") & (COV.depth == "first_10M_pairs")
              & (COV.stage_group != "egg")]
    e18 = ESL[ESL.locus_id == k18]
    T18 = pd.DataFrame.from_records([dict(d, value=str(d["value"])) for d in [
        dict(metric="non-egg RNA-seq libraries (10 M pairs)", value=len(noegg), source="salmon_gene_tpm.tsv / libraries.tsv"),
        dict(metric="TsM_000390400 salmon TPM, maximum over these libraries", value=round(float(t18.max()), 3) if len(t18) else "",
             source="results/expression/salmon_gene_tpm.tsv"),
        dict(metric="TsM_000390400 salmon TPM, median over these libraries", value=round(float(t18.median()), 3) if len(t18) else "",
             source="results/expression/salmon_gene_tpm.tsv"),
        dict(metric="TsM_000390400 exon fragments, maximum per library (pass 1)", value=int(c18.exon_fragments.max()),
             source="exon_coverage.tsv"),
        dict(metric="TsM_000390400 unique spliced fragments, all introns, summed over these libraries (pass 1)",
             value=int(l18.p1_unique.sum()), source="intron_support_by_library.tsv"),
    ] + [dict(metric=f"ESTs at TSOL18 locus ({k18}) from {r.clone_lib}", value=int(r.ests), source="est_support_by_library.tsv")
         for r in e18.itertuples()]])
    T18.to_csv(SE / "est_caveat_tsol18_evidence.tsv", sep="\t", index=False)
    PS = pd.read_csv(SE / "est_paper_sentences.tsv", sep="\t").fillna("").set_index("sentence_id")

    # ---------- SUMMARY.md
    R10 = RUNS[RUNS.depth == "first_10M_pairs"]
    nstage = R10.groupby("stage_group").agg(n_libraries=("library", "size"), study=("study", "first"),
                                            mean_overall_alignment_pct=("overall_alignment_rate_pct", "mean"),
                                            mean_unique_fragments=("primary_mapped_fragments_unique", "mean")).reset_index()
    nstage["mean_overall_alignment_pct"] = nstage.mean_overall_alignment_pct.round(2)
    nstage["mean_unique_fragments"] = nstage.mean_unique_fragments.round(0).astype(int)
    srcs = L.sources.str.split(",").explode().value_counts().rename_axis("source").reset_index(name="n_loci")
    intr = C.model_source.str.split(":").str[0].value_counts().rename_axis("intron_source").reset_index(name="n_intron_rows")
    cs_ = C.assign(s=C.model_source.str.split(":").str[0]).groupby(["contig", "intron_start", "intron_end"]).s.agg(
        lambda x: "+".join(sorted(set(x))))
    intr_u = cs_.value_counts().rename_axis("intron_in").reset_index(name="n_distinct_coordinates")
    sup_cmp = D[D.introns_total > 0].assign(set=lambda d: d.model_source.str.split(":").str[0]).groupby("set").agg(
        models=("model_id", "size"), introns=("introns_total", "sum"), introns_supported_pass1=("introns_supported_p1", "sum"),
        introns_supported_pass2=("introns_supported_p2", "sum"), introns_contradicted=("introns_contradicted", "sum"),
        introns_contradicted_any_stage_group=("introns_contradicted_any_stage_group", "sum"),
        introns_with_est=("introns_with_est", "sum"),
        introns_with_est_excl_caveat_libs=("introns_with_est_excl_caveat_libs", "sum")).reset_index()
    ktw2 = K[K.model_source != "novel"].pivot_table(index=["key_locus", "model_source", "intron_index_5p", "intron_start", "intron_end"],
                                                     columns="stage_column", values="p2_unique", aggfunc="sum").reset_index()
    kss = KC[KC.stranded & (KC.depth == "first_10M_pairs")].groupby(["key_locus", "model_source", "stage_group"]).agg(
        n_lib=("library", "size"), exon_sense=("exon_sense", "sum"), exon_antisense=("exon_antisense", "sum"),
        exon_sense_mapq10=("exon_sense_mapq10", "sum")).reset_index()
    cats = LS.category.value_counts().rename_axis("category").reset_index(name="n_loci")
    dstat = D.assign(set=D.model_source.str.split(":").str[0]).groupby(["set", "status_rnaseq"]).size().reset_index(name="n_models")
    e1s = E1.groupby("library").agg(introns=("intron", "size"), previous_reproduced=("previous_reproduced", "sum"),
                                    genomewide_equals_recount=("genomewide_equals_recount", "sum"),
                                    previous_total=("previous_spliced_reads", "sum"),
                                    fragments_anchor8_total=("fragments_anchor8", "sum"),
                                    unique_total=("fragments_anchor8_unique", "sum")).reset_index()
    kt = K[K.model_source != "novel"].groupby(["key_locus", "model_source", "intron_index_5p", "intron_start", "intron_end",
                                               "stage_column"]).agg(p1_unique=("p1_unique", "sum"), p2_unique=("p2_unique", "sum")).reset_index()
    ktw = kt.pivot_table(index=["key_locus", "model_source", "intron_index_5p", "intron_start", "intron_end"],
                         columns="stage_column", values="p1_unique", aggfunc="sum").reset_index()
    kest = K.drop_duplicates("intron_row")[["key_locus", "model_source", "intron_start", "intron_end", "est_exact"]]
    ktw = ktw.merge(kest, on=["key_locus", "model_source", "intron_start", "intron_end"], how="left")
    knov = W[W.locus_id.isin(keyloc) & (W.model_source == "novel") & (W.pooled_p1_unique >= 10)][
        ["locus_id", "intron_start", "intron_end", "strand", "dinuc_strand", "novel_shares_start_with", "novel_shares_end_with",
         "pooled_p1_unique", "p1u__egg_fulldepth", "est_exact"]]
    kc = KC[KC.depth == "first_10M_pairs"].groupby(["key_locus", "model_source", "stage_group"]).agg(
        n_lib=("library", "size"), mean_exon_rpm=("exon_rpm", "mean"), mean_intron_rpm=("intron_rpm", "mean")).round(3).reset_index()
    EF = KC[KC.depth != "first_10M_pairs"][["key_locus", "model_source", "library", "exon_fragments", "exon_rpm", "intron_fragments"]]
    lists = {c: LS[LS.category == c] for c in ("WBPS_supported_only", "curated_supported_only", "locus_model_supported_only",
                                               "both_supported", "partial_support_only",
                                               "neither_supported_other_junctions_observed",
                                               "neither_supported_no_spliced_reads")}
    p2av = LONG.drop_duplicates("library")[["library", "pass2_available"]]
    TD = pd.read_csv(SE / "check_thread_determinism.tsv", sep="\t") if (SE / "check_thread_determinism.tsv").exists() else None
    INP = pd.read_csv(SE / "inputs_used.tsv", sep="\t")
    INP["rows_used"] = INP.rows_used.map(lambda v: "" if pd.isna(v) else str(int(v)))
    S = []
    S.append("# Spliced-read and EST evidence at OAF and oncA-like loci (WP-D, brief B; R2-13, evidence for R2-11/R2-12)\n")
    S.append("Generated by `workflow/06_expression/29_summary.py` from the tables in this directory; every number below is "
             "in one of those tables. Methods, parameters and re-run commands: `workflow/06_expression/README_splice_evidence.md`. "
             "This is evidence only: no gene model is re-graded or edited here (WP-E does that).\n")
    S.append("**Keys.** `locus_key` (contig:start-end of the merged locus span, WBPS19, 1-based inclusive) is the stable key "
             "of a locus; `locus_id` (SE###) is only a row label of one run and changes whenever the locus list is rebuilt. "
             "`locus_id_map_v1_v2.tsv` maps the ids of the first (pre-revision) run to the current ones. Introns are keyed by "
             "contig, intron_start, intron_end (first and last intronic base).\n")
    S.append("## 0. Revised family definition: old (v1, pre-revision locus list) vs current\n")
    S.append("The locus list follows the family membership revised on 12 Dec (02:30). Membership files used (md5 in "
             "`inputs_used.tsv`; step 21 takes them as command-line options, so a further revision is one re-run of steps "
             "21, 25, 28, 29):\n\n" + md_table(INP[["role", "path", "md5", "rows_used"]]) + "\n")
    S.append("Old vs current counts (`old_vs_new_counts.tsv`; v1 tables frozen in `superseded_v1/`):\n\n" + md_table(OVN) + "\n")
    S.append(f"Loci that are new or whose interval changed ({len(NEW)}; `new_loci_evidence.tsv`; spliced_read_support = "
             ">= 1 model intron with >= 2 unique fragments in >= 1 library; est_support = >= 1 model intron spliced exactly "
             "by >= 1 EST):\n\n" + md_table(NEW) + "\n")
    S.append(f"Pass 2 was re-run for the whole current locus list (all loci, new and old): pass2_available = True for "
             f"{int(p2av.pass2_available.sum())} of {len(p2av)} BAMs. The pass-2 run of the v1 list is kept in "
             "`data/rnaseq/hisat2/pass2_v1/`.\n")
    S.append("## 1. Libraries (pass 1, HISAT2, no annotation)\n")
    S.append(f"{int((RUNS.status == 'ok').sum())} BAMs: {len(R10[R10.status == 'ok'])} libraries x first 10,000,000 pairs "
             f"(input check ok: {int((R10.input_check == 'ok').sum())}) + 2 existing full-depth egg BAMs. "
             "Per-library numbers: `manifests/rnaseq_hisat2_runs.tsv` (column `hisat2_threads`: threads each library ran with).\n")
    S.append(md_table(nstage) + "\n")
    S.append(md_table(RUNS[["library", "stage_group", "pairs_in", "overall_alignment_rate_pct", "primary_mapped_fragments",
                            "primary_mapped_fragments_unique", "junctions_ge2_unique", "hisat2_threads"]]) + "\n")
    if TD is not None:
        tdv = TD.set_index("metric").value
        mx = lu.groupby("intron_row").p1_unique.max()
        marg = MI[MI.sup_p1 & MI.intron_row.map(mx).eq(2)]
        S.append(f"**Thread count.** {int((R10.hisat2_threads == 1).sum())} libraries ran with `hisat2 -p 1`, "
                 f"{int((R10.hisat2_threads == 2).sum())} with `-p 2`. HISAT2 learns splice sites while it aligns, so "
                 "results depend on read order across threads. Check (`29b_check_thread_determinism.sh`, "
                 f"`check_thread_determinism.tsv`): the first {tdv['read_pairs_input']} pairs of {tdv['library']} aligned with "
                 f"`-p 1` and `-p 2`: {tdv['records_differing_pct']} % of alignment records differ in position, CIGAR, flag, "
                 f"MAPQ, NH or XS ({tdv['records_differing_pct_full_sam_line']} % if every optional tag is compared; "
                 f"{tdv['read_names_with_any_differing_record']} read pairs). With the >= 8-base anchor rule "
                 f"{tdv['junctions_count_differs']} of {tdv['junctions_union']} junctions differ in fragment count "
                 f"(sum of absolute differences {tdv['sum_abs_diff_fragments']} fragments; largest single difference "
                 f"{tdv['max_abs_diff_one_junction']}) and {tdv['junctions_unique_count_differs']} in unique-fragment count "
                 f"(sum {tdv['sum_abs_diff_unique']}; NH changes when a multi-mapping alternative is found or lost). "
                 f"Junctions with >= 2 fragments in one run and none in the other: {tdv['junctions_ge2_vs_0_fragments']}; "
                 f"junctions crossing the >= 2 threshold (e.g. 2 vs 1): {tdv['junctions_cross_ge2_fragments']} (all fragments), "
                 f"{tdv['junctions_cross_ge2_unique']} (unique fragments). The effect is confined to junctions with a few "
                 "fragments, but it can move such a junction across the support threshold of this module; support calls "
                 f"that rest on exactly 2 unique fragments in the best library are marginal ({len(marg)} of "
                 f"{int(MI.sup_p1.sum())} supported model introns; `locus_evidence_digest.tsv` / `intron_support_by_library.tsv`).\n")
    S.append("## 2. Loci and introns tested\n")
    S.append(f"{len(L)} merged loci (`loci.tsv`), from these sources (a locus can have several; the names are the source files; "
             "`prerevision_v1_*` = the locus list and gene lists of the first run, `loci_v1.tsv`):\n\n" + md_table(srcs) + "\n")
    po = L[L.prerevision_only]
    S.append(f"prerevision_only loci (in the v1 list, in no current membership source; kept and flagged): {len(po)}: "
             + ", ".join(f"{a} [{b}]" for a, b in zip(po.locus_key, po.prerevision_only_genes.fillna(""))) + "\n")
    S.append("Current class of the loci (`current_OAF_locus`: family_loci in_final_OAF_set, or an addition / union gene of class "
             "OAF_member or OAF_oncA_mixed; `current_oncA_like_locus`: in_final_oncA_like_set or class oncA_like / OAF_oncA_mixed):\n\n"
             + md_table(L.groupby(["current_OAF_locus", "current_oncA_like_locus", "prerevision_only"]).size().reset_index(name="n_loci")) + "\n")
    S.append("Candidate intron rows (`candidate_introns.tsv`; a row is one intron of one model, or one novel junction; "
             "`locus_model` = the `exons` model of a `family_loci_r1_additions` locus):\n\n"
             + md_table(intr) + "\n\nDistinct intron coordinates, by the sets that contain them:\n\n" + md_table(intr_u) + "\n")
    S.append("## 3. Which model do spliced reads support (pass 1, >= 2 unique fragments in >= 1 library per intron)\n")
    S.append(md_table(dstat) + "\n\nIntrons supported in pass 1 (de novo) vs pass 2 (known + pooled novel splice sites), "
             "per model set (models with >= 1 intron; `locus_evidence_digest.tsv`):\n\n" + md_table(sup_cmp)
             + "\n\nPer locus (`locus_model_support.tsv`; the alternative model of a locus is its curated model, or for an "
             "r1 addition its locus model):\n\n" + md_table(cats) + "\n")
    for c, d in lists.items():
        S.append(f"**{c}** ({len(d)}): " + ", ".join(f"{a} {k} [{b}; {w}]" for a, k, b, w in
                                                     zip(d.locus_id, d.locus_key,
                                                         (d.oaf_loci.fillna("") + "," + d.r1_addition_loci.fillna("")).str.strip(",").replace("", "-"),
                                                         d.wbps_models.fillna("-"))) + "\n")
    S.append("Contradicted = a competing junction sharing one splice site has >= max(2, 10x) the unique fragments of the model "
             "intron, (a) pooled over all libraries (egg reads counted once) and (b) within a stage group (10 M libraries "
             "of the group summed; egg = the full-depth egg BAMs, `egg_fulldepth`). `competitor_dominant_stage_groups` = "
             "groups where the competitor has >= 2 unique fragments and more than the model intron. Models with an intron "
             "contradicted by either rule:\n\n" +
             md_table(D[(D.introns_contradicted > 0) | (D.introns_contradicted_any_stage_group > 0)][
                 ["locus_id", "oaf_loci", "r1_addition_loci", "model_source", "introns_total", "introns_supported_p1",
                  "introns_contradicted", "introns_contradicted_list", "introns_contradicted_any_stage_group",
                  "introns_contradicted_by_stage_group", "competitor_dominant_stage_groups"]]) + "\n")
    S.append("## 4. Checks\n")
    S.append("(i) Full-depth egg BAMs vs `results/antigen_family/rnaseq_intron_support.tsv` (`check_egg_vs_previous.tsv`). "
             "`previous_reproduced` = the stored value is reproduced exactly by counting primary read records (no anchor rule, "
             "both mates counted); the shared convention counts fragments once and requires >= 8 aligned bases on each side:\n\n"
             + md_table(e1s) + "\n\nIntrons where the new fragment count differs from the stored read count:\n\n"
             + md_table(E1[E1.difference_new_minus_previous != 0][["locus", "library", "model", "intron", "intron_start", "intron_end",
                                                                   "previous_spliced_reads", "recount_previous_convention_records",
                                                                   "fragments_anchor8", "fragments_anchor8_unique"]]) + "\n")
    S.append("(ii)-(iv) Key loci, unique spliced fragments (pass 1) summed per stage group, model introns "
             "(`check_key_loci_introns.tsv` has every library, all/unique, pass 2 and novel junctions):\n\n" + md_table(ktw) + "\n")
    S.append("Same, pass 2 (unique fragments):\n\n" + md_table(ktw2) + "\n")
    S.append("Novel junctions with >= 10 pooled unique fragments at the key loci:\n\n" + md_table(knov) + "\n")
    S.append("Strand of exon fragments in the stranded (ISR, dUTP) libraries at the key loci (summed per stage group):\n\n"
             + md_table(kss) + "\n")
    S.append("Exon / intron coverage at the key loci (mean RPM over the libraries of each stage group, 10 M pairs; "
             "`check_key_loci_coverage.tsv`):\n\n" + md_table(kc) + "\n\nFull-depth egg BAMs:\n\n" + md_table(EF) + "\n")
    S.append("(v) Housekeeping sanity check (`check_housekeeping.tsv`; 20 protein-coding genes, >= 2 introns, highest minimum TPM over "
             "the 31 non-egg libraries): fraction of their annotated introns with >= 2 unique fragments per library:\n\n"
             + md_table(HKs) + "\n")
    if TD is not None:
        S.append("(vi) Thread determinism (`check_thread_determinism.tsv`, differing junctions in "
                 "`check_thread_determinism_junctions.tsv`):\n\n" + md_table(TD) + "\n")
    S.append("## 5. ESTs\n")
    S.append(open(ROOT / "data/rnaseq/est/esearch_query.txt").read().replace("\n", "; ") + "\n\n" + md_table(ESUM[~ESUM.group.str.startswith("lib:")]) + "\n")
    S.append("EST libraries (`est_libraries.tsv`; `est_stage_caveat` defined in `27_est_align.py`):\n\n"
             + md_table(ELIB.drop(columns=["est_stage_caveat_note"], errors="ignore")) + "\n")
    S.append(f"EST alignments overlapping a locus window: {len(EH)} rows, {EH[EH.primary].accession.nunique()} ESTs "
             f"(primary) at {EH[EH.primary].locus_id.nunique()} loci (`est_locus_hits.tsv`); without the flagged library: "
             f"{EH[EH.primary & (EH.est_stage_caveat.fillna('') == '')].accession.nunique()} ESTs at "
             f"{EH[EH.primary & (EH.est_stage_caveat.fillna('') == '')].locus_id.nunique()} loci.\n")
    S.append("### 5.1 Stage caveat for EST library SAMN00168559\n")
    S.append("No EST library is labelled egg or oncosphere; one library labelled cysticercus has a content that is hard to "
             "reconcile with that label. This corrects the earlier statement that there are no egg or oncosphere ESTs. "
             "The library `SAMN00168559 Taenia solium cysticerca cDNA library` (dbEST dev_stage `Cysticerca`; Lundstrom et al. "
             "2010, PLoS Negl Trop Dis 4:e919, PMID 21200421) contains ESTs of TSOL18 and of other oncosphere-antigen loci, "
             "while the cyst RNA-seq libraries have almost no TSOL18 expression (`est_caveat_tsol18_evidence.tsv`):\n\n"
             + md_table(T18) + "\n")
    S.append("Share of each EST library's aligned ESTs (primary alignment) on exons of family models at current OAF / "
             "oncA-like loci and at TSOL18 (`est_library_locus_share.tsv`):\n\n" + md_table(ESH) + "\n")
    S.append("What the paper says (PMC3006133, full text via NCBI E-utilities; sentences verbatim from "
             "`est_paper_sentences.tsv`, made by `29c_est_paper_text.py`; section in brackets):\n")
    for sid in QUOTE_IDS:
        if sid in PS.index:
            S.append(f"- {sid} [{PS.loc[sid, 'section']}]: \"{PS.loc[sid, 'sentence']}\"")
    for a, b in QUOTE_ROWS:
        ids = [f"S{i:04d}" for i in range(int(a[1:]), int(b[1:]) + 1)]
        if all(i in PS.index for i in ids):
            S.append(f"- {a}-{b} [{PS.loc[a, 'section']}, Table 2 row: contig | putative identity | length (nt) | no. of ESTs | "
                     f"% of high-quality sequences]: " + " | ".join(PS.loc[i, "sentence"] for i in ids))
    S.append("")
    S.append("Reading: the paper states that the library was made from polyA+ mRNA of cysticerci isolated from the muscle of "
             "a naturally infected pig (cDNA library received from another laboratory), and it reports TSOL18/HP6, Tso31d "
             "and a 45W-like protein among the most abundant ESTs, describing genes proposed to be expressed at the "
             "oncosphere membrane as highly expressed in this cysticercus library. The paper does not discuss the "
             "possibility that the material contained oncospheres or eggs; the RNA-seq of this study does not show this "
             "expression in 31 cyst libraries. The conflict cannot be resolved from dbEST or the paper and is not resolved here.\n")
    S.append("**Use.** ESTs of SAMN00168559 are used as evidence for SPLICE STRUCTURE only, not for the stage of expression. "
             "\"Expressed in cysticerci\" for any OAF member must rest on the RNA-seq (e.g. TsM_001033600, `exon_coverage.tsv` "
             "and section 4), not on these ESTs. Every EST table carries `est_stage_caveat`; EST counts are given with and "
             "without this library (`*_excl_caveat_libs`).\n")
    EL = LS[LS.est_overlapping > 0][["locus_id", "locus_key", "oaf_loci", "r1_addition_loci", "wbps_models", "est_overlapping",
                                     "est_overlapping_excl_caveat_libs", "model_introns_with_est",
                                     "model_introns_with_est_excl_caveat_libs"]]
    S.append("Per-locus EST support with and without SAMN00168559 (`locus_model_support.tsv`; ESTs = primary alignments in "
             "the locus window; model introns = introns of all tested models spliced exactly by >= 1 EST):\n\n" + md_table(EL) + "\n")
    piv = ESL.assign(lib=ESL.clone_lib.str.split(" ").str[0]).pivot_table(index=["locus_id", "locus_key"], columns="lib",
                                                                           values="ests", aggfunc="sum", fill_value=0).reset_index()
    S.append("ESTs per locus and EST library (`est_support_by_library.tsv` also has spliced ESTs and introns supported per "
             "library):\n\n" + md_table(piv) + "\n")
    S.append("## 6. Tables (schemas)\n")
    S.append(SCHEMA)
    S.append("## 7. Limitations\n" + LIMITS)
    (SE / "SUMMARY.md").write_text("\n".join(S))
    print("SUMMARY written")


QUOTE_IDS = ["S0007", "S0012", "S0014", "S0043", "S0046", "S0050", "S0090", "S0126", "S0127", "S0326", "S0327", "S0333"]
QUOTE_ROWS = [("S0154", "S0158"), ("S0212", "S0216"), ("S0217", "S0221")]

SCHEMA = """
- `inputs_used.tsv`: role, path, md5, rows_used, filter of every membership / annotation input of step 21.
- `loci.tsv`: contig, start, end (merged source span, 1-based inclusive), locus_id (SE###, a row label of this run only),
  locus_key (contig:start-end; the stable key), strands, window_start/window_end (span incl. all tested models), sources
  (explicit source names: family_loci, family_loci_r1_additions, family_union_genes, prerevision_v1_locus,
  prerevision_v1_WBPS_OAF_gene, prerevision_v1_WBPS_oncA_like_gene), oaf_loci (family_loci.tsv loci), r1_addition_loci,
  wbps_oaf_genes / wbps_oncA_like_genes (CHANGED meaning: now the frozen membership config/frozen/family_membership.tsv
  (S3-04; module-10 round-1 classes), class OAF_member or OAF_oncA_mixed / oncA_like or OAF_oncA_mixed; v1: the module-10
  OAF / oncA-like member lists before the revision), wbps_noFnIII_genes, union_genes_family_class (gene:family_class), family_class_r1, in_final_OAF_set,
  in_final_oncA_like_set (family_loci.tsv), r1_additions_family_class, current_OAF_locus, current_oncA_like_locus,
  current_family_classes, in_current_membership, prerevision_only, prerevision_v1_locus_keys,
  prerevision_wbps_oaf_genes, prerevision_wbps_oncA_like_genes, prerevision_only_genes, wbps_models_tested (every WBPS
  gene overlapping the span, any strand, any biotype), wbps_nontranslating_models, family_loci_existing_model, n_models.
- `loci_v1.tsv`: the locus list of the first run (frozen input). `locus_id_map_v1_v2.tsv`: locus_id_v1, locus_key_v1,
  locus_id_v2, locus_key_v2, same_interval, relation (identical_interval / v2_contains_v1 / partial_overlap / new_in_v2),
  oaf_loci_v1, oaf_loci_v2, r1_addition_loci_v2, prerevision_only_v2. `superseded_v1/`: v1 result tables.
- `model_exons.tsv`, `model_introns.tsv`: exons / introns of every tested model (model_source WBPS:<gene>, curated:<locus>,
  locus_model:<locus> (r1 additions), ORF:<locus> (ORF fragments, no introns); model_id = WBPS transcript or locus;
  model_note: curated_gff3 / r1_addition_locus_model:<completeness> / orf_fragment_no_gene_model:<tier> / family_member
  (current membership) / prerevision_member_only / overlapping_non_member; model_biotype: protein_coding /
  nontranslating_CDS / curated / locus_model / orf_fragment), intron_index_genomic (left to right) and intron_index_5p
  (transcript order), dinucleotides, shared_wbps_curated (identical intron in a WBPS and a curated model), intron_in_sets
  (all model sets with the identical intron at the locus, e.g. WBPS+locus_model).
- `wbps_introns_genomewide.tsv.gz`: every intron of every WBPS19 transcript, incl. the nontranslating_CDS models (column
  biotype: protein_coding / nontranslating_CDS).
- `junctions_genomewide.tsv.gz` (pass 1, all 35 BAMs, long): library, contig, intron_start, intron_end (first/last
  intronic base), strand (XS majority), xs_plus, xs_minus, dinuc_fwd (genome + strand), dinuc_strand, fragments,
  fragments_unique (NH:i:1), max_anchor (max over fragments of the smaller anchor).
- `candidate_introns.tsv`: one row per model intron or novel junction per locus (+ novel_shares_start_with /
  novel_shares_end_with, pooled_p1_unique/all over the 31 non-egg 10 M BAMs + 2 full-depth egg BAMs (10 M egg BAMs
  left out: subset of the full-depth ones), best_competitor, best_competitor_pooled_p1_unique, contradicted (pooled),
  NEW: competitor_dominant_stage_groups, contradicted_stage_groups, contradicted_any_stage_group,
  competitor_by_stage_group (group:own vs competitor:count), intron_in_sets, model_biotype, r1_addition_loci,
  current_OAF_locus, current_oncA_like_locus, prerevision_only; intron_row key = locus_id|contig:start-end|model_source|model_id).
- `intron_support_by_library.tsv`: candidate row x library: p1_fragments, p1_unique (pass 1), p2_fragments, p2_unique
  (pass 2, NaN if not run), pass2_available, library, run, study, stage_group, depth, primary_mapped_fragments, intron_in_sets.
- `intron_support_by_stage.tsv`: candidate row (wide): p1u__/p1a__/p2u__<stage_group> (sums over the 10 M libraries of the
  group), nlib_p1u_ge2__<stage>, nlib__<stage> (n libraries), p1u_study__<study>, p1u__egg_fulldepth / p2u__egg_fulldepth
  (2 full-depth egg BAMs), p1u__all_10M, nlib_p1u_ge2__all, best library, EST columns (incl. est_exact_caveat_libs,
  est_exact_excl_caveat_libs, est_stage_caveat).
- `exon_coverage.tsv`: locus x model x library: exon_fragments (all / mapq10), exon_sense / exon_antisense (+ mapq10;
  stranded ISR libraries only), intron_fragments, flank5_500bp_fragments, flank3_500bp_fragments, each also as *_rpm
  (per million primary-mapped fragments of the library), exon_bp, intron_bp.
- `est_libraries.tsv` (+ est_stage_caveat, est_stage_caveat_note), `manifests/rnaseq_est_records.tsv` (per EST metadata,
  + est_stage_caveat, est_stage_caveat_note), `est_alignments.tsv.gz` (every minimap2 alignment), `est_junctions.tsv.gz`
  (introns of primary alignments, anchors), `est_alignment_summary.tsv`, `est_locus_hits.tsv` (EST alignment x locus:
  accession, clone_lib, stage_stated, stage_group_est, primary, coordinates, identity, query_coverage, mapq, introns,
  model_introns_spliced_exactly, overlaps_exons_of, NEW: est_stage_caveat, overlaps_family_model_exons, introns_in_window),
  `est_intron_support.tsv` (candidate row: est_exact, est_exact_mapq10, est__<stage>, est_by_library, est_accessions,
  NEW: est_exact_caveat_libs, est_exact_excl_caveat_libs, est_stage_caveat).
- `est_support_by_library.tsv` (NEW): locus x EST library (primary alignments in the locus window): ests,
  ests_on_family_model_exons, ests_spliced_in_window (>= 1 anchored intron within window +- 2 kb),
  model_introns_supported (distinct model-intron coordinates spliced exactly), model_introns_supported_by_set,
  model_introns_supported_list, other_introns_spliced, est_stage_caveat, locus annotation.
- `est_library_locus_share.tsv` (NEW): per EST library: n_est, aligned_primary, at_any_locus_window, at_family_model_exons,
  at_current_OAF_locus_exons, at_current_oncA_like_locus_exons, at_TSOL18_L050_exons, loci_hit_family_exons, pct_aligned_*
  (share of aligned ESTs), est_stage_caveat. `est_caveat_tsol18_evidence.tsv` (NEW): RNA-seq vs EST evidence at TSOL18.
  `est_paper_sentences.tsv` (NEW): sentence_id, section, kind, keywords, sentence of PMC3006133.
- `locus_evidence_digest.tsv`: locus x model: introns_total / supported_p1 / supported_p2 / contradicted (pooled), lists,
  pooled unique spliced fragments, best library and stage, max exon RPM, EST overlap and EST-spliced introns,
  status_rnaseq (all_introns_supported / partially_supported / no_intron_supported / single_exon /
  orf_fragment_no_gene_model); NEW: introns_contradicted_any_stage_group, contradicted_stage_groups,
  competitor_dominant_stage_groups, introns_contradicted_by_stage_group, est_overlapping_exons_excl_caveat_libs,
  introns_with_est_excl_caveat_libs, est_spliced_any_intron_excl_caveat_libs, est_stage_caveat and the locus
  annotation columns of loci.tsv (membership, classes, prerevision_only).
  `locus_model_support.tsv`: one row per locus with the WBPS, curated and (NEW) locus_model status (best model of each
  set) and a category: both_supported, WBPS_supported_only, curated_supported_only, locus_model_supported_only (NEW;
  r1 additions without a curated model), partial_support_only, neither_supported_other_junctions_observed (some junction
  with >= 2 pooled unique fragments within window +- 2 kb, or >= 1 on a model intron), neither_supported_no_spliced_reads,
  no_intron_to_test, no_gene_model_ORF_fragment_only; NEW: est_overlapping_excl_caveat_libs, model_introns_with_est(_excl_caveat_libs),
  introns_contradicted_any_stage_group, membership columns, in_v1_list, v1_relation.
- `old_vs_new_counts.tsv` (metric, v1_prerevision, current), `new_loci_evidence.tsv` (loci new or changed since v1).
- `check_*.tsv`: the checks of section 4 (`check_thread_determinism.tsv`: metric, value, description;
  `check_thread_determinism_junctions.tsv`: junctions whose counts differ). `fig_junction_support_by_stage*`: figure + tidy data.
"""

LIMITS = """
- 10 M pairs per library (egg: also the full-depth BAMs). Low-expressed members can have no spliced fragments simply
  for depth; `exon_coverage.tsv` shows whether a locus is expressed at all. Absence of support is not evidence against a
  model unless a competing junction is observed (`contradicted`).
- Egg libraries: 2 libraries of 2 stool-derived eggs whose parasite signal is mostly unevenly amplified genomic DNA
  (< 1 % of exon fragments spliced; `results/expression/SUMMARY.md` §1), so only spliced fragments are evidence of
  transcription there; Orrego libraries: rRNA depletion with human/mouse/rat probes; Wang (China) n = 1. n per stage group is given in section 1.
- Unique = NH:i:1 for the aligned read; reads from near-identical paralogues are multi-mapped and only counted in
  the `all` columns; classes here rest on unique fragments.
- `contradicted` (pooled) can call a stage-specific alternative isoform a contradiction; the per-stage-group columns show
  where the competing junction dominates. Check `intron_support_by_library.tsv` before acting on either.
- Pass 2 re-aligns only read pairs that had an alignment within locus +- 5 kb in pass 1 (pairs completely unaligned in
  pass 1 are not re-tried); its known splice sites are the introns of ALL model sets (WBPS, curated, locus_model) plus all
  pass-1 junctions.
- HISAT2 pass 1 ran with 1 or 2 threads depending on free CPU slots; counts are not bit-identical across thread counts
  (section 1, section 4 (vi)): junctions with few fragments can move across the >= 2 support threshold, so support that
  rests on exactly 2 unique fragments in one library is marginal.
- ESTs: Sanger single reads, unoriented; strand is inferred from splice dinucleotides; the EST stage is the deposited
  dev_stage / library name, not verified. The stage label of SAMN00168559 conflicts with the RNA-seq (section 5.1):
  its ESTs are evidence for splice structure only.
- The locus list depends on the family membership of 12 Dec (02:30); `inputs_used.tsv` records the md5 of each input.
"""

if __name__ == "__main__":
    main()
