#!/usr/bin/env python3
"""Round 2 (R1-32): family label of a locus -- old library vote vs family from the domain on the locus (WBPS only).

Reuses the round-1 benchmark code (benchmark_gene_models.py: gene models, Pfam-GA truth, CDS overlap, family
precision; benchmark_curated.py: curated OAF loci of module 10). Same denominators as round 1.

 a. family-label precision: clean loci with status `annotated` whose label is a Pfam-defined (route-B) family; a locus
    is correct when its gene model(s) carry a GA Pfam domain of that family (strict) / of a related family (lenient,
    round-1 LENIENT map). Old label = `library_vote_family` (= the old `family`); new label = `family_locus`.
    NOTE: the new label is itself Pfam on the locus protein, so for it this measures locus-versus-gene-model
    concordance of the same Pfam scan logic (two translations of overlapping sequence), not agreement with an
    independent truth. OAF / oncA-like loci (unit route) are outside the Pfam-defined denominator.
 b. family recall: the WBPS genes carrying a Pfam GA domain of a route-B family (249-gene truth set; a gene's primary
    family = its family of highest config precedence): fraction with (i) any same-strand CDS-overlapping locus,
    (ii) a locus with the family in `families_on_locus`, (iii) a locus whose `family_locus` equals the gene's primary
    family; old-label equivalents (vote in the gene's families = strict; in the lenient set; == primary).
    Locus sets all / clean / hc_v1.
 c. curated oncosphere-antigen loci (results/antigen_family/family_loci.tsv, assembly_tag tsol_wbps, 71 rows): for the
    found curated loci, family_locus / basis / fn3_unit_class vs the module-10 class of the curated row
    (`family_class_r1`) and vs the old label; why unconfirmed loci are unconfirmed.

  python -B workflow/04_loci_next/validation/benchmark_family.py --dataset tsol_wbps --workdir data/loci_next/tsol_wbps \
      --gff3 <WBPS19 gff3> --pfam results/domains/tsol_wbps.pfam.tsv --pilot-contigs <pilot> --outdir results/loci_next/benchmark
"""
from __future__ import annotations

import argparse
import json
import sys
from collections import Counter
from pathlib import Path

import numpy as np
import pandas as pd

sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE.parent))
import bench_lib as B  # noqa: E402
import benchmark_curated as BC  # noqa: E402
import benchmark_gene_models as BG  # noqa: E402
import key_numbers as KN  # noqa: E402
import locus_family as LF  # noqa: E402

REPO = HERE.parents[2]
SETS = ("all", "clean", "hc_v1")
NOTE_A = ("new label = Pfam on the locus protein vs Pfam on the gene model: locus-vs-gene-model concordance, "
          "not independent truth; unit-route families (taeniid_onco_antigen, oncA_like_fn3) are outside the denominator")


def load(path) -> pd.DataFrame:
    L = pd.read_csv(path, sep="\t", low_memory=False)
    L = B.prepare_loci(L)
    if "region" not in L or L.region.isna().all():
        L["region"] = "all"
    for c in ("domain_confirmed",):
        L[c] = B.as_bool(L[c])
    return L


# ------------------------------------------------------------------------------------------------ a. precision
def precision(L, label_col, genes, gene_dom, fam_pf, broute, anti, pilot, loci_rule, measure):
    X = L.assign(family=L[label_col].astype(str))
    _, FP, _ = BG.precision_tables(X, genes, gene_dom, fam_pf, anti, pilot, sets=SETS, pf_fams=broute)
    FP = FP[FP.region == "all"].copy()
    FP.insert(0, "measure", measure)
    FP.insert(0, "loci_rule", loci_rule)
    FP["label_column"] = label_col
    FP["note"] = NOTE_A if label_col == "family_locus" else "old library score vote (round-1 measure)"
    return FP


# ------------------------------------------------------------------------------------------------ b. recall
def recall(L, genes, truth, prec, gene_loci, loci_rule):
    fl = L.set_index("locus_id")
    on = fl.families_on_locus.fillna("").str.split(";").map(lambda x: set(x) - {""}).to_dict()
    flp = fl.family_locus.astype(str).to_dict()
    vote = fl.library_vote_family.astype(str).to_dict()
    masks = {s: set(L.locus_id[B.locus_mask(L, s)]) for s in SETS}
    rows = []
    for g, gf in truth.items():
        prim = min(gf, key=lambda f: (prec.get(f, 1e9), f))
        for s in SETS:
            ls = [l for l in gene_loci.get(g, {}) if l in masks[s]]
            for fam in ["ALL"] + sorted(gf):
                want = gf if fam == "ALL" else {fam}
                rows.append(dict(loci_rule=loci_rule, locus_set=s, family=fam, gene_id=g, primary_family=prim,
                                 found_any=bool(ls),
                                 found_family_on_locus=any(on.get(l, set()) & want for l in ls),
                                 found_primary_family_locus=any(flp.get(l) == prim for l in ls),
                                 old_vote_strict=any(vote.get(l) in gf for l in ls) if fam == "ALL" else any(vote.get(l) == fam for l in ls),
                                 old_vote_lenient=any(vote.get(l) in BG.lenient_of(gf) for l in ls) if fam == "ALL"
                                 else any(vote.get(l) in BG.lenient_of({fam}) for l in ls),
                                 old_vote_primary=any(vote.get(l) == prim for l in ls)))
    D = pd.DataFrame(rows)
    out = []
    for (r, s, f), d in D.groupby(["loci_rule", "locus_set", "family"], sort=False):
        n = len(d)
        row = dict(loci_rule=r, locus_set=s, family=f, n_truth_genes=n)
        for c in ("found_any", "found_family_on_locus", "found_primary_family_locus", "old_vote_strict", "old_vote_lenient",
                  "old_vote_primary"):
            row[c] = int(d[c].sum())
            row[f"recall_{c.replace('found_', '')}"] = round(d[c].mean(), 4)
        out.append(row)
    S = pd.DataFrame(out)
    S["note"] = ("found_family_on_locus: family F among the families confirmed on an overlapping locus (per-family rows) / "
                 "any of the gene's families (ALL); found_primary_family_locus: family_locus == the gene's primary family "
                 "(highest config precedence of its Pfam families); old_vote_strict/lenient = round-1 measure on the same loci")
    return S, D


# ------------------------------------------------------------------------------------------------ c. curated OAF loci
def group_of(fams):
    fams = [f for f in fams if f]
    if not fams:
        return "not_found"
    for g, key in (("OAF(taeniid_onco_antigen)", LF.OAF_FAMILY), ("oncA_like_fn3", LF.ONCA_FAMILY), ("fn3", "fn3")):
        if key in fams:
            return g
    other = [f for f in fams if f != LF.UNCONFIRMED]
    return f"other:{other[0]}" if other else "unconfirmed"


def old_group(fams):
    fams = [f for f in fams if f]
    if not fams:
        return "not_found"
    if "taeniid_onco_antigen" in fams:
        return "taeniid_onco_antigen"
    if "fn3" in fams:
        return "fn3"
    return f"other:{fams[0]}"


def why_unconfirmed(r) -> str:
    """for a curated locus found only by unconfirmed loci: the best evidence among its loci."""
    reasons = []
    for cls, incl, top, bits, marg, aa in r:
        if cls in ("none",):
            reasons.append(f"no_FnIII_unit_detected(locus_protein_{aa}aa)" if cls == "none" else cls)
        elif cls == "family_associated_noFnIII":
            reasons.append(f"no_FnIII_unit_only_full_length_HMM(locus_protein_{aa}aa)")
        elif incl in ("OAF_member", "oncA_like", "OAF_oncA_mixed"):
            reasons.append(f"same_species_exclusion(incl_same_species={incl})")
        elif top in ("OAF", "oncA_like"):
            fails = []
            if top == "OAF" and bits < 32:
                fails.append("below_floor32")
            if top == "oncA_like" and bits < 54:
                fails.append("below_floor(oncA_M 40 / oncA_N,C 54)")
            if marg <= 10:
                fails.append("margin<=10")
            reasons.append(f"unit_top_class_{top}_" + "+".join(fails or ["unassigned"]) + f"({bits:.1f}bits,margin {marg:.1f})")
        else:
            reasons.append(f"unit(s)_{cls}_no_family_top_class")
    return ";".join(sorted(set(reasons)))


def curated(L, fam_tab, ldom, T, pilot):
    Lc = L.assign(family=L.family_locus.astype(str))
    D, _ = BC.curated_rows(T, Lc, pilot, sets=SETS)
    fl = L.set_index("locus_id")
    ft = fam_tab.set_index("locus_id")
    aa = ldom.set_index("locus_id").protein_aa.to_dict()
    rows = []
    for r in D.itertuples(index=False):
        ls = [x for x in str(r.loci).split(",") if x and x != "nan"]
        fams = [str(fl.loc[l, "family_locus"]) for l in ls]
        cur = T.set_index("locus").loc[r.curated_locus]
        ev = [(ft.loc[l, "fn3_unit_class"], ft.loc[l, "fn3_unit_class_incl_same_species"], ft.loc[l, "best_family_unit_top_class"],
               float(ft.loc[l, "best_family_unit_bits"]) if pd.notna(ft.loc[l, "best_family_unit_bits"]) else np.nan,
               float(ft.loc[l, "best_family_unit_margin"]) if pd.notna(ft.loc[l, "best_family_unit_margin"]) else np.nan,
               aa.get(l)) for l in ls]
        g = group_of(fams)
        rows.append(dict(curated_locus=r.curated_locus, locus_set=r.locus_set, region=r.region, completeness=r.completeness,
                         model_tier=r.model_tier, named_type=cur.named_type_call_r1,
                         module10_class=cur.family_class_r1, curated_protein_aa=cur.protein_length,
                         found=r.found, mapping=r.mapping, loci=",".join(ls), locus_protein_aa=",".join(str(aa.get(l)) for l in ls),
                         family_locus=",".join(fams), family_locus_basis=",".join(str(fl.loc[l, "family_locus_basis"]) for l in ls),
                         fn3_unit_class=",".join(str(e[0]) for e in ev),
                         fn3_unit_class_incl_same_species=",".join(str(e[1]) for e in ev),
                         n_oaf_units=",".join(str(int(fl.loc[l, "n_oaf_units"])) for l in ls),
                         best_family_unit=",".join(f"{e[2]}:{e[3]:.1f}/{e[4]:.1f}" if isinstance(e[2], str) and e[2] else "-" for e in ev),
                         new_group=g, old_label=",".join(str(fl.loc[l, "library_vote_family"]) for l in ls),
                         old_group=old_group([str(fl.loc[l, "library_vote_family"]) for l in ls]),
                         why_unconfirmed=why_unconfirmed(ev) if g == "unconfirmed" else "",
                         locus_hc_v1=",".join(str(bool(fl.loc[l, "high_confidence_v1"])) for l in ls),
                         locus_clean=",".join(str(bool(fl.loc[l, "clean"])) for l in ls)))
    return pd.DataFrame(rows)


def curated_summary(C):
    rows = []
    for s in SETS:
        d = C[C.locus_set == s]
        f = d[d.found]
        row = dict(locus_set=s, n_curated=len(d), found=len(f))
        for k, v in Counter(f.old_group).items():
            row[f"old_{k}"] = v
        for k, v in Counter(f.new_group).items():
            row[f"new_{k}"] = v
        rows.append(row)
    S = pd.DataFrame(rows).fillna(0)
    reasons = Counter()
    for x in C[(C.locus_set == "all") & (C.new_group == "unconfirmed")].why_unconfirmed:
        for y in x.split(";"):
            reasons[y.split("(")[0]] += 1
    return S, reasons


# ------------------------------------------------------------------------------------------------ main
def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--dataset", default="tsol_wbps")
    ap.add_argument("--workdir", required=True)
    ap.add_argument("--gff3", required=True)
    ap.add_argument("--pfam", required=True)
    ap.add_argument("--families", default=str(REPO / "config/adhesion_families.tsv"))
    ap.add_argument("--family-loci", default=str(REPO / "results/antigen_family/family_loci.tsv"))
    ap.add_argument("--pilot-contigs", default="none")
    ap.add_argument("--outdir", required=True)
    ap.add_argument("--key-numbers", default=str(KN.DEFAULT))
    a = ap.parse_args(argv)
    W, out = Path(a.workdir).resolve(), Path(a.outdir).resolve()
    out.mkdir(parents=True, exist_ok=True)
    ds = a.dataset
    pilot = B.read_list(a.pilot_contigs)
    genes, _ = B.read_gff(a.gff3, repeats=False)
    genes = {g: d for g, d in genes.items() if d["biotype"] in ("protein_coding", "")}
    truth, gene_dom, fam_pf, broute = BG.pfam_truth(a.pfam, a.families, genes)
    cfg = LF.load_config(a.families)
    tabs = {"fixed_rule(bits63_43)": W / f"family_bits/{ds}.loci_final_pre_te.tsv",
            "production_rule(evalue)": W / f"family_evalue/{ds}.loci_final_pre_te.tsv"}
    P, R, KEY = [], [], []
    for rule, path in tabs.items():
        L = load(path)
        if not pilot:
            L["region"] = "all"
        gene_loci, _, anti, _ = B.overlap_index(genes, L)
        P.append(precision(L, "library_vote_family", genes, gene_dom, fam_pf, broute, anti, pilot, rule, "old_library_vote"))
        P.append(precision(L, "family_locus", genes, gene_dom, fam_pf, broute, anti, pilot, rule, "domain_family_locus"))
        S, _ = recall(L, genes, truth, cfg["precedence"], gene_loci, rule)
        R.append(S)
        if rule.startswith("fixed"):
            Lfix, gl_fix = L, gene_loci
    PR = pd.concat(P, ignore_index=True)
    PR.to_csv(out / f"bench_family_precision_{ds}.tsv", sep="\t", index=False)
    RC = pd.concat(R, ignore_index=True)
    RC.to_csv(out / f"bench_family_recall_{ds}.tsv", sep="\t", index=False)

    # ---- curated ----
    T = pd.read_csv(a.family_loci, sep="\t", low_memory=False)
    T = T[T.assembly_tag == ds].copy()
    fam_tab = pd.read_csv(W / f"family_bits/{ds}.locus_family.tsv", sep="\t", low_memory=False)
    ldom = pd.read_csv(W / f"rerun/loci_bits/{ds}.locus_domains.tsv", sep="\t", usecols=["locus_id", "protein_aa"])
    C = curated(Lfix, fam_tab, ldom, T, pilot)
    C.to_csv(out / f"bench_curated_family_detail_{ds}.tsv", sep="\t", index=False)
    CS, reasons = curated_summary(C)
    CS.to_csv(out / f"bench_curated_family_summary_{ds}.tsv", sep="\t", index=False)
    f_all = C[(C.locus_set == "all") & C.found]
    conf = pd.crosstab([f_all.module10_class], [f_all.new_group]).reset_index()
    conf.to_csv(out / f"bench_curated_family_confusion_{ds}.tsv", sep="\t", index=False)
    conf2 = pd.crosstab([f_all.module10_class, f_all.old_group], [f_all.new_group]).reset_index()
    conf2.to_csv(out / f"bench_curated_family_old_vs_new_{ds}.tsv", sep="\t", index=False)
    conf3 = pd.crosstab(f_all.module10_class, f_all.fn3_unit_class).reset_index()
    conf3.to_csv(out / f"bench_curated_family_unitclass_{ds}.tsv", sep="\t", index=False)
    pd.DataFrame([dict(reason=k, n_curated_loci=v) for k, v in reasons.most_common()], columns=["reason", "n_curated_loci"]).to_csv(
        out / f"bench_curated_family_unconfirmed_reasons_{ds}.tsv", sep="\t", index=False)
    # OAF / oncA-like loci that overlap no curated module-10 locus (what else the unit rule calls on the fixed-rule loci)
    cur_loci = set(x for v in C[C.locus_set == "all"].loci for x in str(v).split(",") if x and x != "nan")
    ext = Lfix[Lfix.family_locus.isin([LF.OAF_FAMILY, LF.ONCA_FAMILY]) & ~Lfix.locus_id.isin(cur_loci)]
    ext[["locus_id", "contig", "start", "end", "strand", "family_locus", "fn3_unit_class", "n_oaf_units", "n_oncA_like_units",
         "best_oaf_unit_bits", "best_oaf_unit_margin", "best_oncA_like_unit_bits", "annotation_status", "gene_ids", "clean",
         "self_only", "repeat_like", "high_confidence_v1", "library_vote_family", "best_target", "best_target_description"]].to_csv(
        out / f"bench_unit_route_loci_outside_curated_{ds}.tsv", sep="\t", index=False)
    # module-10 gene-level classes (frozen membership, workflow/lib/family_membership.py; tag = dataset) vs the loci
    sys.path.insert(0, str(REPO / "workflow" / "lib"))
    import family_membership as fm  # the only sanctioned reader of the module-10 member tables (S3-04)
    U = fm.load(tag=ds)
    if len(U):
        lfam = Lfix.set_index("locus_id")
        mrows = []
        for s_ in SETS:
            ids = set(Lfix.locus_id[B.locus_mask(Lfix, s_)])
            for r in U.itertuples(index=False):
                ls = [l for l in gl_fix.get(r.gene_id, {}) if l in ids]
                fams = sorted({str(lfam.loc[l, "family_locus"]) for l in ls})
                mrows.append(dict(locus_set=s_, gene_id=r.gene_id, module10_class=r.family_class, n_loci=len(ls),
                                  loci=",".join(ls), family_locus=",".join(fams),
                                  locus_group=group_of(fams) if ls else "no_locus"))
        MG = pd.DataFrame(mrows)
        MG.to_csv(out / f"bench_module10_genes_detail_{ds}.tsv", sep="\t", index=False)
        MX = pd.crosstab([MG.locus_set, MG.module10_class], MG.locus_group).reset_index()
        MX["membership_freeze_id"] = fm.freeze_id()
        MX.to_csv(out / f"bench_module10_genes_{ds}.tsv", sep="\t", index=False)
    # truth gene primary family x family_locus of its clean loci (fixed rule)
    flp = Lfix.set_index("locus_id").family_locus.astype(str).to_dict()
    clean_ids = set(Lfix.locus_id[Lfix.clean])
    cc = Counter()
    for g, gf in truth.items():
        prim = min(gf, key=lambda f: (cfg["precedence"].get(f, 1e9), f))
        ls = [l for l in gl_fix.get(g, {}) if l in clean_ids]
        for f in (sorted({flp[l] for l in ls}) or ["NO_CLEAN_LOCUS"]):
            cc[(prim, f)] += 1
    CF = pd.DataFrame([dict(gene_primary_family=a_, family_locus=b_, n_truth_genes=n) for (a_, b_), n in cc.items()])
    CF["agree"] = CF.gene_primary_family == CF.family_locus
    CF.sort_values(["gene_primary_family", "n_truth_genes"], ascending=[True, False]).to_csv(
        out / f"bench_family_confusion_domain_{ds}.tsv", sep="\t", index=False)

    # ---- key numbers ----
    def kp(rule, measure, s="clean"):
        x = PR[(PR.loci_rule == rule) & (PR.measure == measure) & (PR.locus_set == s) & (PR.family == "ALL_pfam_defined")]
        return (int(x.gene_has_family_pfam_strict.iloc[0]), int(x.n_annotated_loci.iloc[0])) if len(x) else (0, 0)
    src_p = str((out / f"bench_family_precision_{ds}.tsv").relative_to(REPO))
    src_r = str((out / f"bench_family_recall_{ds}.tsv").relative_to(REPO))
    src_c = str((out / f"bench_curated_family_summary_{ds}.tsv").relative_to(REPO))
    for rule, rk in (("production_rule(evalue)", "production_loci"), ("fixed_rule(bits63_43)", "fixed_loci")):
        for measure, mk in (("old_library_vote", "old_vote"), ("domain_family_locus", "domain")):
            n, d = kp(rule, measure)
            base = f"wbps_family_precision_{mk}" + ("" if (rk == "production_loci" and mk == "old_vote") or
                                                    (rk == "fixed_loci" and mk == "domain") else f"_{rk}")
            dd = (f"WBPS {rule}: clean annotated loci whose {'old vote label' if mk == 'old_vote' else 'family_locus'} is a "
                  f"Pfam-defined family and whose gene model carries that family's GA Pfam domain"
                  + ("" if mk == "old_vote" else " (locus-vs-gene-model Pfam concordance)"))
            KEY += [dict(name=base, value=round(n / d, 4) if d else "NA", definition=dd + " (fraction)", source_file=src_p),
                    dict(name=f"{base}_num", value=n, definition=dd + " (numerator)", source_file=src_p),
                    dict(name=f"{base}_den", value=d, definition=dd + " (denominator)", source_file=src_p)]
    for rule, rk in (("fixed_rule(bits63_43)", "fixed_loci"),):
        for s in ("clean", "all", "hc_v1"):
            x = RC[(RC.loci_rule == rule) & (RC.locus_set == s) & (RC.family == "ALL")].iloc[0]
            for c, d in (("recall_any", "any same-strand CDS-overlapping locus"),
                         ("recall_family_on_locus", "a locus confirming one of the gene's Pfam families"),
                         ("recall_primary_family_locus", "a locus whose family_locus is the gene's primary family"),
                         ("recall_old_vote_strict", "a locus whose OLD vote label is one of the gene's families"),
                         ("recall_old_vote_lenient", "a locus whose OLD vote label is in the lenient set")):
                KEY.append(dict(name=f"wbps_family_recall_{c.replace('recall_', '')}_{s}", value=x[c],
                                definition=f"WBPS fixed-rule {s} loci: fraction of the {int(x.n_truth_genes)} Pfam-GA truth genes with {d}",
                                source_file=src_r))
    for s in ("all",):
        r = CS[CS.locus_set == s].iloc[0].to_dict()
        KEY.append(dict(name="wbps_curated_oaf_found", value=int(r["found"]), definition=f"WBPS curated module-10 OAF loci ({int(r['n_curated'])}) "
                        "overlapped by a fixed-rule locus (curated exons, same strand)", source_file=src_c))
        for k in ("OAF(taeniid_onco_antigen)", "oncA_like_fn3", "fn3", "unconfirmed"):
            KEY.append(dict(name=f"wbps_curated_oaf_found_new_{k.split('(')[0]}", value=int(r.get(f"new_{k}", 0)),
                            definition=f"of the found curated OAF loci: overlapping loci's family_locus group = {k}", source_file=src_c))
        for k in ("taeniid_onco_antigen", "fn3"):
            KEY.append(dict(name=f"wbps_curated_oaf_found_old_{k}", value=int(r.get(f"old_{k}", 0)),
                            definition=f"of the found curated OAF loci: old vote label group = {k} (fixed-rule loci)", source_file=src_c))
    KN.upsert_many(KEY, a.key_numbers)
    print(PR[(PR.locus_set == "clean") & (PR.family == "ALL_pfam_defined")].to_string())
    print(RC[(RC.family == "ALL")].to_string())
    print(CS.to_string())
    print(reasons)
    return 0


if __name__ == "__main__":
    sys.exit(main())
