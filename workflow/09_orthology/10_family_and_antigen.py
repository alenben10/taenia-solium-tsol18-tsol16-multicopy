#!/usr/bin/env python3
"""Family-level view (task 4) and oncosphere-antigen worked check (task 5).

Membership (default): Pfam GA scans (results/domains/<tag>.pfam.tsv) mapped to the
b_route=yes families of config/adhesion_families.tsv, plus the taeniid oncosphere-antigen
family defined by the profile search (06_antigen_profile_search.sh; T. solium genes with a
family-HMM or phmmer hit E <= 1e-5). Pass --adhesome to use
results/adhesome/tsol_adhesome_genes.tsv instead (orthlib.load_adhesome_table).

Outputs (results/orthology/):
  adhesion_family_summary.tsv          per family: n genes, phyletic & host-class composition
  adhesion_phyletic_x_host.tsv         cross-tab, adhesion-type genes vs genome background
  superseded/adhesion_enrichment_tests.tsv   WITHDRAWN descriptive Fisher tables (round 2, S3-17: moved to
                                       results/orthology/superseded/; a symlink at the old path is kept only for
                                       workflow/11_integration (intlib 'm09_enrich_old', consistency check C21) until
                                       it reads the new path); the circular test (incl. the lineage-defined antigen
                                       family) and the 'vs all other genes' (wrong background) rows were DELETED in
                                       round 1 (R3-15). The comparison that replaces them is 13_enrichment_prespecified.py
                                       -> adhesion_enrichment_review_comparison.tsv (one comparison defined in response
                                       to review; descriptive).
  candidates_parasite_specific_adhesion.tsv   (a) target class
  candidates_host_like_adhesion.tsv           (b) mimicry candidates
  candidates_adhesion_expansions.tsv          (c) lineage-specific expansions in adhesion families
  antigen_family_check.tsv, antigen_search_species_counts.tsv
"""
import argparse
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import fisher_exact

sys.path.insert(0, str(Path(__file__).resolve().parent))
from orthlib import (ANTIGEN_GENES, CLASS_ORDER, REPO, RES, SPECIES, SPECIFIC_FAMILIES,
                     adhesion_families, load_adhesome_table, pfam_membership)

LINEAGE = ["Tsolium_specific", "Taenia_specific", "taeniid_specific", "cestode_specific"]
HOSTCLS = ["no_detectable_host_homologue", "remote_domain_level", "moderate",
           "high_identity_full_length"]
AS = REPO / "data/orthology/antigen_search"


OUTGROUP = ["hsap", "sscr", "sman", "smed", "mlig"]   # non-cestode species
MARGIN = 5.0


def read_dom(p):
    """best domain bit score per target (over all queries / domains) from a --domtblout file"""
    rows = []
    for line in open(p):
        if line.startswith("#"):
            continue
        f = line.split()
        rows.append((f[0], f[3], float(f[6]), float(f[13]), float(f[12])))
    d = pd.DataFrame(rows, columns=["target", "query", "evalue", "dom_score", "dom_ievalue"])
    d = d[d.evalue <= 1e-5]
    d = d.sort_values("dom_score", ascending=False).drop_duplicates("target")
    d["species"] = d.target.str.split("|").str[0]
    d["gene_id"] = d.target.str.split("|").str[1]
    return d


def antigen_search():
    """Hits of the FnIII oncosphere-antigen searches (sequence E <= 1e-5), best domain score.

    Family membership ('member' = True): best domain score above the highest domain score
    reached by any host or non-cestode flatworm protein with the same method (+5 bits), i.e.
    closer to the antigens than any generic FnIII protein of the outgroups. jackhmmer is
    reported for completeness only: by iteration 2-3 it drifts into generic FnIII proteins
    (hosts included), so it cannot delimit the family.
    """
    out = {"phmmer": read_dom(AS / "phmmer.domtbl"), "familyHMM": read_dom(AS / "familyhmm.domtbl")}
    jk = [read_dom(p) for p in sorted(AS.glob("jackhmmer_*.domtbl"))]
    out["jackhmmer"] = pd.concat(jk).sort_values("dom_score", ascending=False).drop_duplicates("target")
    ceil = {}
    for k, d in out.items():
        c = d.loc[d.species.isin(OUTGROUP), "dom_score"].max()
        ceil[k] = 0.0 if pd.isna(c) else float(c)
        d["member"] = (d.dom_score > ceil[k] + MARGIN) if k != "jackhmmer" else False
    return out, ceil


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--adhesome", action="store_true")
    a = ap.parse_args()
    g = pd.read_csv(RES / "tsol_gene_orthology.tsv", sep="\t", keep_default_na=False)
    hs = pd.read_csv(RES / "tsol_host_similarity.tsv", sep="\t", keep_default_na=False)
    g = g.merge(hs[["gene_id", "max_shared_9mers_complex", "max_longest_exact", "max_aln_1mm_window",
                    "flag_high_identity_segment", "peptide_sharing_beyond_null", "host_pident", "host_qcov",
                    "host_scov"]],
                on="gene_id", how="left")
    hits, ceil = antigen_search()
    # ---------- antigen worked check ----------
    ag_tsol = set()
    for k in ("phmmer", "familyHMM"):
        h = hits[k]
        ag_tsol |= set(h.loc[(h.species == "tsol_wbps") & h.member, "gene_id"])
    ag_tsol_jk = set(hits["jackhmmer"].loc[hits["jackhmmer"].species == "tsol_wbps", "gene_id"])
    # ---------- membership ----------
    if a.adhesome:
        mem = load_adhesome_table()
        source = "results/adhesome/tsol_adhesome_genes.tsv"
    else:
        mem = pfam_membership("tsol_wbps")
        source = "Pfam GA (results/domains/tsol_wbps.pfam.tsv) + antigen profile search"
        extra = sorted(ag_tsol - set(mem.gene_id))
        mem = pd.concat([mem, pd.DataFrame({"gene_id": extra, "families": "taeniid_onco_antigen",
                                            "primary_family": "taeniid_onco_antigen"})])
        sel = mem.gene_id.isin(ag_tsol) & ~mem.families.str.contains("taeniid_onco_antigen")
        mem.loc[sel, "families"] = "taeniid_onco_antigen;" + mem.loc[sel, "families"]
        mem.loc[sel, "primary_family"] = "taeniid_onco_antigen"
    fam = adhesion_families().set_index("family_id")
    g = g.drop(columns=[c for c in ("adhesion_families", "adhesion_primary_family") if c in g.columns])
    g = g.merge(mem.rename(columns={"families": "adhesion_families",
                                    "primary_family": "adhesion_primary_family"}),
                on="gene_id", how="left").fillna({"adhesion_families": "", "adhesion_primary_family": ""})
    g["is_adhesion"] = g.adhesion_families != ""
    g["is_specific_family"] = g.adhesion_families.apply(
        lambda s: any(f in SPECIFIC_FAMILIES for f in s.split(";") if f))
    pf = pd.read_csv(REPO / "results/domains/tsol_wbps.pfam.tsv", sep="\t", usecols=["gene_id"])
    g["has_pfam"] = g.gene_id.isin(set(pf.gene_id))
    g["lineage_specific_og"] = g.phyletic_class.isin(LINEAGE)
    # robust: lineage-specific both by orthogroup and by the absence of any E <= 1e-5 DIAMOND hit
    # outside the lineage (phyletic_class_robust = older of the two calls)
    g["lineage_specific"] = g.phyletic_class_robust.isin(LINEAGE)
    g["is_antigen_family"] = g.adhesion_families.str.contains("taeniid_onco_antigen")
    g["is_pfam_adhesion"] = g.adhesion_families.str.replace("taeniid_onco_antigen", "").str.strip(";") != ""
    g["no_host"] = g.host_similarity_class == HOSTCLS[0]
    # ---------- family summary ----------
    rows = []
    long = g[g.is_adhesion].assign(family=g.adhesion_families.str.split(";")).explode("family")
    for f, sub in long.groupby("family"):
        r = {"family_id": f, "family_label": fam.loc[f, "family_label"] if f in fam.index else f,
             "tier": fam.loc[f, "tier"] if f in fam.index else "",
             "specific_signature": f in SPECIFIC_FAMILIES, "n_tsol_genes": len(sub),
             "n_primary": int((sub.adhesion_primary_family == f).sum())}
        for c in CLASS_ORDER:
            r[f"phyl_{c}"] = int((sub.phyletic_class == c).sum())
        for c in HOSTCLS:
            r[f"host_{c}"] = int((sub.host_similarity_class == c).sum())
        r["n_lineage_specific_og"] = int(sub.lineage_specific_og.sum())
        r["n_lineage_specific_robust"] = int(sub.lineage_specific.sum())
        r["n_lineage_specific_robust_no_host"] = int((sub.lineage_specific & sub.no_host).sum())
        r["n_expanded"] = int((sub.expansion_flag != "").sum())
        rows.append(r)
    fs = pd.DataFrame(rows).sort_values("n_tsol_genes", ascending=False)
    fs.insert(0, "membership_source", source)
    fs.to_csv(RES / "adhesion_family_summary.tsv", sep="\t", index=False)
    # ---------- cross-tabs vs background ----------
    spec_nonag_ = g.adhesion_families.apply(
        lambda x: any(f in SPECIFIC_FAMILIES - {"taeniid_onco_antigen"} for f in x.split(";") if f))
    sets = {"genome": g, "pfam_annotated": g[g.has_pfam], "adhesion_all": g[g.is_adhesion],
            "adhesion_pfam_no_antigen": g[g.is_pfam_adhesion & ~g.is_antigen_family],
            "adhesion_specific_signature": g[spec_nonag_ & ~g.is_antigen_family],
            "adhesion_promiscuous_only": g[g.is_adhesion & ~g.is_specific_family],
            "oncosphere_antigen_family": g[g.is_antigen_family]}
    ct = []
    for name, sub in sets.items():
        x = pd.crosstab(sub.phyletic_class, sub.host_similarity_class).reindex(
            index=CLASS_ORDER, columns=HOSTCLS, fill_value=0)
        x = x.stack().rename("n_genes").reset_index()
        x.insert(0, "gene_set", name)
        x["fraction_of_set"] = x.n_genes / len(sub)
        ct.append(x)
    pd.concat(ct).to_csv(RES / "adhesion_phyletic_x_host.tsv", sep="\t", index=False)
    # ---------- enrichment ----------
    tests = []
    other_pfam = g.has_pfam & ~g.is_adhesion
    spec_nonag = g.adhesion_families.apply(
        lambda x: any(f in SPECIFIC_FAMILIES - {"taeniid_onco_antigen"} for f in x.split(";") if f))
    # R3-15: rows against 'all other genes' (wrong background: genes without Pfam domains are lineage-specific
    # far more often) and the test including the lineage-defined antigen family (circular) are no longer computed.
    for label, test_set, bg in [
        ("Pfam-defined adhesion genes (antigen family excluded) vs other Pfam-annotated genes",
         g.is_pfam_adhesion & ~g.is_antigen_family, other_pfam),
        ("specific-signature families (antigen family excluded) vs other Pfam-annotated",
         spec_nonag & ~g.is_antigen_family, other_pfam),
        ("promiscuous-module families only vs other Pfam-annotated",
         g.is_adhesion & ~g.is_specific_family, other_pfam)]:
        for feat, col in [("lineage_specific_robust (cestode-or-younger; OG and DIAMOND agree)", "lineage_specific"),
                          ("lineage_specific_og (orthogroup only)", "lineage_specific_og"),
                          ("no_detectable_host_homologue", "no_host"),
                          ("lineage_specific_robust AND no_host", None)]:
            v = g[col] if col else (g.lineage_specific & g.no_host)
            a_, b_ = int((test_set & v).sum()), int((test_set & ~v).sum())
            c_, d_ = int((bg & v).sum()), int((bg & ~v).sum())
            orr, p = fisher_exact([[a_, b_], [c_, d_]])
            tests.append({"comparison": label, "feature": feat, "test_with": a_, "test_without": b_,
                          "bg_with": c_, "bg_without": d_, "frac_test": round(a_ / max(1, a_ + b_), 4),
                          "frac_bg": round(c_ / max(1, c_ + d_), 4), "odds_ratio": round(orr, 3),
                          "fisher_p_two_sided": p,
                          "status": "superseded descriptive table (uncorrected, post-hoc subsets); not a result - "
                                    "see adhesion_enrichment_review_comparison.tsv"})
    (RES / "superseded").mkdir(exist_ok=True)       # withdrawn table (S3-17); old path = symlink for module 11 only
    pd.DataFrame(tests).to_csv(RES / "superseded" / "adhesion_enrichment_tests.tsv", sep="\t", index=False)
    # ---------- candidate lists ----------
    keep = ["gene_id", "adhesion_primary_family", "adhesion_families", "protein_length", "hog_N0",
            "phyletic_class", "phyletic_support", "phyletic_class_blast", "phyletic_class_robust",
            "missing_expected_species"] + \
           [f"n_{s}" for s in SPECIES] + \
           ["host_similarity_class", "host_best_hit", "host_pident", "host_qcov", "host_scov",
            "max_shared_9mers_complex", "max_longest_exact", "max_aln_1mm_window",
            "peptide_sharing_beyond_null", "expansion_flag", "tsol_gb_genes"]
    keep = [c for c in keep if c in g.columns]
    A = g[g.is_adhesion & (g.lineage_specific | g.lineage_specific_og) &
          g.host_similarity_class.isin(HOSTCLS[:2])].copy()
    A["tier"] = np.where(A.lineage_specific & A.no_host,
                         "1_robust_lineage_specific_no_host_homologue",
                         np.where(A.no_host, "2_lineage_specific_orthogroup_no_host_but_flatworm_homologues",
                                  "3_lineage_specific_orthogroup_remote_host_similarity"))
    A["is_named_antigen"] = A.gene_id.map(ANTIGEN_GENES).fillna("")
    A = A.sort_values(["tier", "phyletic_class", "adhesion_primary_family"])
    A[["tier", "is_named_antigen"] + keep].to_csv(RES / "candidates_parasite_specific_adhesion.tsv",
                                                  sep="\t", index=False)
    B = g[g.is_adhesion & ((g.host_similarity_class == HOSTCLS[3]) | g.flag_high_identity_segment.astype(str).eq("True")
                           | g.peptide_sharing_beyond_null.astype(str).eq("True"))].copy()
    B = B.sort_values(["host_pident"], ascending=False)
    B[keep].to_csv(RES / "candidates_host_like_adhesion.tsv", sep="\t", index=False)
    C = g[g.is_adhesion & (g.expansion_flag != "")]
    C[keep + [c for c in ("expansion_detail", "expansion_artefact_check") if c in g.columns]].to_csv(
        RES / "candidates_adhesion_expansions.tsv", sep="\t", index=False)
    # ---------- antigen check ----------
    any_hit = set()
    for k in ("phmmer", "familyHMM"):
        any_hit |= set(hits[k].loc[hits[k].species == "tsol_wbps", "gene_id"])
    ids = sorted(set(ANTIGEN_GENES) | any_hit)
    ac = g[g.gene_id.isin(ids)].copy()
    ac["named_antigen"] = ac.gene_id.map(ANTIGEN_GENES).fillna("")
    for k in ("phmmer", "familyHMM", "jackhmmer"):
        h = hits[k][hits[k].species == "tsol_wbps"].set_index("gene_id")
        ac[f"{k}_best_dom_score"] = ac.gene_id.map(h.dom_score)
        ac[f"{k}_best_query"] = ac.gene_id.map(h["query"]).fillna("")
        if k != "jackhmmer":
            ac[f"{k}_member"] = ac.gene_id.map(h.member).fillna(False)
    ac["family_member"] = ac.phmmer_member | ac.familyHMM_member
    cols = ["gene_id", "named_antigen", "family_member", "phmmer_member", "phmmer_best_dom_score",
            "phmmer_best_query", "familyHMM_member", "familyHMM_best_dom_score", "jackhmmer_best_dom_score",
            "protein_length", "hog_N0", "og", "phyletic_class", "phyletic_support"] + \
           [f"n_{s}" for s in SPECIES] + ["host_similarity_class", "host_best_hit", "host_pident",
                                          "host_qcov", "adhesion_families", "tsol_gb_genes"]
    ac[[c for c in cols if c in ac.columns]].sort_values(["hog_N0", "gene_id"]).to_csv(
        RES / "antigen_family_check.tsv", sep="\t", index=False)
    # species counts per method, plus how the hits are distributed over N0 HOGs
    hog_of = {}
    n0 = pd.read_csv(REPO / "data/orthology/gene2hog.tsv", sep="\t")
    hog_of = dict(zip(n0.of_id, n0.hog_N0))
    rows = []
    for k, h in hits.items():
        for s in SPECIES + ["tsol_gb"]:
            sub = h[h.species == s]
            mem = sub[sub.member]
            hogs = [hog_of.get(x, "unassigned") for x in mem.target]
            rows.append({"method": k, "outgroup_ceiling_dom_score": ceil[k], "species": s,
                         "n_hits_E1e-5": len(sub), "n_family_members": len(mem),
                         "max_dom_score": sub.dom_score.max() if len(sub) else np.nan,
                         "members_n_distinct_N0_HOGs": len(set(x for x in hogs if x != "unassigned")),
                         "members_n_unassigned": hogs.count("unassigned"),
                         "member_HOGs": ";".join(sorted(set(hogs)))})
    pd.DataFrame(rows).to_csv(RES / "antigen_search_species_counts.tsv", sep="\t", index=False)
    # HOG-level view of the T. solium members
    tm = sorted(set(ac.loc[ac.family_member, "gene_id"]))
    hv = g[g.gene_id.isin(tm)].groupby("hog_N0").agg(
        n_tsol_members=("gene_id", "size"), genes=("gene_id", lambda x: ";".join(sorted(x))),
        phyletic_class=("phyletic_class", "first"), og=("og", "first"),
        **{f"n_{s}": (f"n_{s}", "first") for s in SPECIES}).reset_index()
    hv.to_csv(RES / "antigen_family_hogs.tsv", sep="\t", index=False)
    g[["gene_id", "adhesion_families", "adhesion_primary_family", "is_adhesion", "is_specific_family",
       "has_pfam"]].to_csv(REPO / "data/orthology/tsol_adhesion_membership.tsv", sep="\t", index=False)
    print(fs[["family_id", "n_tsol_genes", "n_lineage_specific_og", "n_lineage_specific_robust",
              "n_lineage_specific_robust_no_host"]].to_string(), file=sys.stderr)


if __name__ == "__main__":
    main()
