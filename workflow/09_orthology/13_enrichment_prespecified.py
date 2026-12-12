#!/usr/bin/env python3
"""ONE pre-specified lineage-specificity comparison with like-for-like ascertainment (R3-15). Replaces the block
of 21 uncorrected Fisher tests (including a circular one) of 10_family_and_antigen.py / module 11.

Pre-specified (written in workflow/09_orthology/README.md before any number was looked at):
  universe   T. solium (WBPS19) genes with >= 1 Pfam-GA domain (results/domains/tsol_wbps.pfam.tsv), minus the
             members of the oncosphere-antigen family (OAF) and of the oncA-like FnIII group (membership tables
             --oaf-members / --onca-like, tag tsol_wbps): both groups are DEFINED by lineage, so testing them for
             lineage-specificity would be circular.
  test set   adhesion-family genes defined by Pfam-GA evidence: a Pfam-GA domain of a non-legacy family of
             config/adhesion_families.tsv (+ workflow/08_adhesome/family_definition_supplement.tsv).
  background all other genes of the universe.
  feature    results/orthology/tsol_gene_orthology.tsv phyletic_class_robust in {Tsolium_specific,
             Taenia_specific, taeniid_specific, cestode_specific} ("cestode-specific or narrower"; orthogroup and
             DIAMOND presence agree).
  statistic  odds ratio with exact conditional 95 % CI and two-sided Fisher exact p. ONE primary comparison:
             no multiplicity correction.
Reported alongside (side by side, descriptive):
  stratum_no_pfam_ga   the same comparison among genes WITHOUT any Pfam-GA domain (adhesion genes = permissive
                       adhesome genes from the per-gene table --adhesome-table, tag tsol_wbps, that have no Pfam-GA
                       domain; same exclusions); shown because ascertainment differs between the strata
  mantel_haenszel      common OR over the two strata (Mantel-Haenszel, Robins-Breslow-Greenland 95 % CI) -- a
                       stratified summary of the same question, not an additional claim
Exactly two labelled SECONDARY rows (Holm-adjusted over the two):
  secondary_excl_OAF_only   as primary, but oncA-like genes stay in the universe (shows what that group adds)
  secondary_strict          test set restricted to strict adhesome genes (in_strict of the per-gene table)
Deleted (not computed any more): the test including the lineage-defined OAF (circular), comparisons against
'all other genes' (wrong background), the post-hoc family subsets and the 'no host homologue' features.
Output: results/orthology/adhesion_enrichment_prespecified.tsv (+ .run.json).
"""
import argparse
import hashlib
import json
import math
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import fisher_exact
from scipy.stats.contingency import odds_ratio as sp_odds_ratio
from scipy.stats import norm

R = Path(__file__).resolve().parents[2]
RES = R / "results/orthology"
LINEAGE = ["Tsolium_specific", "Taenia_specific", "taeniid_specific", "cestode_specific"]


def md5(p):
    return hashlib.md5(open(p, "rb").read()).hexdigest()


def table2x2(test, feature, universe):
    """[[a, b], [c, d]]: a = test & feature, b = test & ~feature, c = bg & feature, d = bg & ~feature,
    within the universe (boolean Series, same index)."""
    t, f, u = test & universe, feature, universe
    bg = u & ~test
    return [[int((t & f).sum()), int((t & ~f).sum())], [int((bg & f).sum()), int((bg & ~f).sum())]]


def or_ci(tab):
    """Sample OR, exact conditional 95 % CI (scipy), Fisher two-sided p."""
    (a, b), (c, d) = tab
    sample = (a * d) / (b * c) if b * c > 0 else (math.inf if a * d > 0 else math.nan)
    try:
        r = sp_odds_ratio(tab, kind="conditional")
        ci = r.confidence_interval(0.95)
        lo, hi, cond = float(ci.low), float(ci.high), float(r.statistic)
    except Exception:
        lo = hi = cond = math.nan
    p = fisher_exact(tab, alternative="two-sided")[1]
    return sample, cond, lo, hi, float(p)


def mantel_haenszel(tables, alpha=0.05):
    """Mantel-Haenszel common odds ratio over 2x2 strata with the Robins-Breslow-Greenland variance of log OR.
    tables: list of [[a, b], [c, d]]. Strata with n = 0 are skipped."""
    R_ = S_ = PR = PSQ = QS = 0.0
    for (a, b), (c, d) in tables:
        n = a + b + c + d
        if n == 0:
            continue
        r, s = a * d / n, b * c / n
        P, Q = (a + d) / n, (b + c) / n
        R_ += r; S_ += s
        PR += P * r; PSQ += P * s + Q * r; QS += Q * s
    if R_ == 0 or S_ == 0:
        return (R_ / S_ if S_ else math.inf), math.nan, math.nan
    orr = R_ / S_
    var = PR / (2 * R_ ** 2) + PSQ / (2 * R_ * S_) + QS / (2 * S_ ** 2)
    z = norm.ppf(1 - alpha / 2)
    return orr, math.exp(math.log(orr) - z * math.sqrt(var)), math.exp(math.log(orr) + z * math.sqrt(var))


def holm(ps):
    """Holm step-down adjusted p-values."""
    o = np.argsort(ps); m = len(ps); adj = np.empty(m); run = 0.0
    for k, i in enumerate(o):
        run = max(run, (m - k) * ps[i]); adj[i] = min(1.0, run)
    return adj.tolist()


def pfam_ga_families(pfam_tsv):
    fam = pd.read_csv(R / "config/adhesion_families.tsv", sep="\t", dtype=str).fillna("")
    fam = fam[fam.tier != "legacy_not_adhesion"]
    pf = {}
    for r in fam.itertuples():
        for a in filter(None, r.pfam_accessions.split(";")):
            pf.setdefault(a, set()).add(r.family_id)
    sup = pd.read_csv(R / "workflow/08_adhesome/family_definition_supplement.tsv", sep="\t", dtype=str).fillna("")
    for r in sup.itertuples():
        if r.family_id in set(fam.family_id):
            for a in filter(None, r.add_pfam_accessions.split(";")):
                pf.setdefault(a, set()).add(r.family_id)
    d = pd.read_csv(pfam_tsv, sep="\t", usecols=["gene_id", "pfam_acc"], dtype=str)
    has = set(d.gene_id)
    adh = set(d.gene_id[d.pfam_acc.isin(pf)])
    return has, adh


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--oaf-members", default=str(R / "results/antigen_family/proteome_family_members.tsv"))
    ap.add_argument("--onca-like", default=str(R / "results/antigen_family/proteome_oncA_like.tsv"))
    ap.add_argument("--adhesome-table", default=None,
                    help="per-gene all-species table (default: canonical results/integrated/work/"
                         "all_species_adhesome_canonical.tsv if present, else data/interpro/adhesome_work/all_species_adhesome_genes.tsv)")
    ap.add_argument("--out-tag", default="", help="suffix for sensitivity runs (another membership version)")
    a = ap.parse_args()
    tag = a.out_tag
    canon = R / "results/integrated/work/all_species_adhesome_canonical.tsv"
    adh_p = Path(a.adhesome_table) if a.adhesome_table else (canon if canon.exists() else
                                                            R / "data/interpro/adhesome_work/all_species_adhesome_genes.tsv")
    g = pd.read_csv(RES / "tsol_gene_orthology.tsv", sep="\t", usecols=["gene_id", "phyletic_class_robust"],
                    keep_default_na=False).set_index("gene_id")
    has_pfam, adh_pfam = pfam_ga_families(R / "results/domains/tsol_wbps.pfam.tsv")
    oaf = set(pd.read_csv(a.oaf_members, sep="\t", dtype=str).query("tag == 'tsol_wbps'").gene_id)
    onca = set(pd.read_csv(a.onca_like, sep="\t", dtype=str).query("tag == 'tsol_wbps'").gene_id)
    ad = pd.read_csv(adh_p, sep="\t", dtype=str, low_memory=False)
    ad = ad[ad.species_tag == "tsol_wbps"]
    if "removed_from_permissive" in ad.columns:
        ad = ad[ad.removed_from_permissive.fillna("0").astype(float).astype(int) != 1]
    perm = set(ad.gene_id)
    strict = set(ad.gene_id[pd.to_numeric(ad.in_strict, errors="coerce").fillna(0) == 1])
    idx = g.index
    S = lambda s: pd.Series(idx.isin(list(s)), index=idx)   # noqa: E731
    feat = pd.Series(g.phyletic_class_robust.isin(LINEAGE).values, index=idx)
    pf, ap_, isoaf, isonca, st_ = S(has_pfam), S(adh_pfam), S(oaf), S(onca), S(strict)
    nopf_adh = S(perm) & ~pf
    rows = []

    def add(row_id, role, label, test, universe, correction):
        tab = table2x2(test, feat, universe)
        orr, cond, lo, hi, p = or_ci(tab)
        (x, y), (z, w) = tab
        rows.append(dict(row_id=row_id, role=role, comparison=label, feature="phyletic_class_robust cestode-specific or narrower",
                         test_with=x, test_without=y, bg_with=z, bg_without=w,
                         frac_test=round(x / max(1, x + y), 4), frac_bg=round(z / max(1, z + w), 4),
                         odds_ratio_sample=round(orr, 3) if orr == orr else np.nan,
                         odds_ratio_conditional_mle=round(cond, 3) if cond == cond else np.nan,
                         or_ci95_lo=round(lo, 3) if lo == lo else np.nan, or_ci95_hi=round(hi, 3) if hi == hi else np.nan,
                         fisher_p_two_sided=p, multiplicity=correction))
        return tab
    t1 = add("primary", "primary (pre-specified; 1 comparison, no correction needed)",
             "Pfam-GA stratum: adhesion-family genes by Pfam-GA evidence vs all other Pfam-GA genes; OAF and oncA-like removed",
             ap_, pf & ~isoaf & ~isonca, "none (single primary comparison)")
    t2 = add("stratum_no_pfam_ga", "descriptive (second ascertainment stratum)",
             "no-Pfam-GA stratum: permissive adhesome genes without any Pfam-GA domain vs all other genes without Pfam-GA; OAF and oncA-like removed",
             nopf_adh, ~pf & ~isoaf & ~isonca, "descriptive; p not interpreted")
    mh, mlo, mhi = mantel_haenszel([t1, t2])
    from statsmodels.stats.contingency_tables import StratifiedTable
    bd = StratifiedTable([np.array(t1), np.array(t2)]).test_equal_odds()
    rows.append(dict(row_id="mantel_haenszel", role="stratified summary of the primary question (not an additional claim)",
                     comparison=("Mantel-Haenszel common OR over the Pfam-GA and no-Pfam-GA strata (RBG 95 % CI); "
                                 + (f"strata heterogeneous (Breslow-Day p = {bd.pvalue:.2g}), so the common OR is NOT a "
                                    "meaningful single summary: read the strata separately" if bd.pvalue < 0.05 else
                                    f"Breslow-Day p = {bd.pvalue:.2g} (no evidence of heterogeneity with these counts), but "
                                    "the strata are differently ascertained: read them separately")),
                     feature="phyletic_class_robust cestode-specific or narrower",
                     odds_ratio_sample=round(mh, 3), or_ci95_lo=round(mlo, 3), or_ci95_hi=round(mhi, 3),
                     multiplicity="none"))
    add("secondary_excl_OAF_only", "secondary (labelled; shows the oncA-like contribution)",
        "Pfam-GA stratum, OAF removed but oncA-like genes kept", ap_, pf & ~isoaf, "Holm over the 2 secondaries")
    add("secondary_strict", "secondary (labelled; strict adhesome)",
        "Pfam-GA stratum: strict adhesome genes with Pfam-GA adhesion-family evidence vs all other Pfam-GA genes; OAF and oncA-like removed",
        ap_ & st_, pf & ~isoaf & ~isonca, "Holm over the 2 secondaries")
    T = pd.DataFrame(rows)
    sec = T.row_id.str.startswith("secondary")
    T["p_adjusted"] = np.nan
    T.loc[sec, "p_adjusted"] = holm(T.loc[sec, "fisher_p_two_sided"].tolist())
    T.loc[T.row_id == "primary", "p_adjusted"] = T.loc[T.row_id == "primary", "fisher_p_two_sided"]
    T["n_comparisons_made"] = "1 primary + 2 secondary (+ 1 descriptive stratum, 1 MH summary)"
    T.to_csv(RES / f"adhesion_enrichment_prespecified{tag}.tsv", sep="\t", index=False)
    # reviewer's variant for the record (permissive adhesome restricted to genes with any Pfam-GA domain)
    rv = {}
    for lab, ts in (("excl_OAF", S(perm) & pf & ~isoaf), ("excl_OAF_and_oncA_like", S(perm) & pf & ~isoaf & ~isonca)):
        uni = pf & ~isoaf if lab == "excl_OAF" else pf & ~isoaf & ~isonca
        tab = table2x2(ts, feat, uni)
        rv[lab] = dict(table=tab, odds_ratio_sample=round(or_ci(tab)[0], 3))
    rel = lambda p_: str(Path(p_).resolve().relative_to(R)) if str(Path(p_).resolve()).startswith(str(R)) else str(p_)  # noqa: E731
    json.dump(dict(script=str(Path(__file__).relative_to(R)), adhesome_table=str(adh_p.relative_to(R)), adhesome_table_md5=md5(adh_p),
                   oaf_members=rel(a.oaf_members), oaf_members_md5=md5(a.oaf_members), onca_like=rel(a.onca_like),
                   onca_like_md5=md5(a.onca_like), n_oaf_tsol=len(oaf), n_onca_tsol=len(onca),
                   n_oaf_and_onca_overlap=len(oaf & onca),
                   reviewer_variant_permissive_adhesome_restricted_to_pfam_ga_genes=rv),
              open(RES / f"adhesion_enrichment_prespecified{tag}.run.json", "w"), indent=1)
    print(T.drop(columns=["comparison", "feature", "n_comparisons_made"]).to_string(), file=sys.stderr)
    print(json.dumps(rv), file=sys.stderr)


if __name__ == "__main__":
    main()
