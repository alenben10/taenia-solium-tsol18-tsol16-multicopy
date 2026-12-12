#!/usr/bin/env python
"""Re-derive the orthology-layer results that depended on adhesome / antigen-family membership (round 1).

Module 09 computed its adhesion results on an INTERIM membership. Here the same module-09 rules
(workflow/09_orthology/10_family_and_antigen.py) are applied to the canonical permissive adhesome of step 03 with the
FINAL round-1 membership (intlib.load_family_union; counting rule in intlib.COUNTING_RULE).

The 21 enrichment tests of round 0 (incl. a circular one and a wrong-background one) are WITHDRAWN (team scope/stats,
R3-15). They are replaced by the ONE pre-specified like-for-like comparison of
workflow/09_orthology/13_enrichment_prespecified.py, CALLED here on the canonical table and the final membership
(--out-tag .integrated_canonical; outputs moved out of results/orthology/). Module 11 keeps only the primary odds
ratio with its exact 95 % CI (a descriptive effect size); the other rows are carried as counts and fractions only.

Outputs (results/integrated/)
  parasite_specific_adhesion_canonical.tsv     module-09 'parasite-specific' tiers on the canonical set
  adhesion_phyletic_x_host_canonical.tsv       phyletic class x host-similarity class per gene set
  adhesion_enrichment_prespecified_canonical.tsv  the pre-specified comparison (counts; OR + CI for the primary row)
  oaf_orthogroup_composition.tsv               how module-09 orthogroups split by round-1 count class
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import json
import os
import shutil
import subprocess

sys.path.insert(0, str(Path(__file__).resolve().parent))
from intlib import (AF, DOM, HOSTCLS, LINEAGE, NAMED_ANTIGENS, ORTH, OUT, REPO, WORK, load_family_union,  # noqa: E402
                    relpath, tsv, write_tsv)

sys.path.insert(0, str(REPO / "workflow/09_orthology"))
from orthlib import CLASS_ORDER, SPECIFIC_FAMILIES  # noqa: E402

ONCO = "taeniid_onco_antigen"


def main():
    g = tsv(ORTH / "tsol_gene_orthology.tsv", keep_default_na=False)
    hs = tsv(ORTH / "tsol_host_similarity.tsv", keep_default_na=False)
    g = g.merge(hs[["gene_id", "max_shared_9mers_complex", "max_longest_exact", "peptide_sharing_beyond_null",
                    "flag_high_identity_segment", "host_pident", "host_qcov", "host_scov"]], on="gene_id", how="left")
    M = tsv(OUT / "tsol_adhesome_master.tsv", keep_default_na=False)
    M = M[M.row_type == "adhesome_gene"]
    fam = dict(zip(M.gene_id, M.families)); strict = dict(zip(M.gene_id, M.in_strict.astype(int)))
    U = load_family_union(["tsol_wbps"])
    cc = dict(zip(U.gene_id, U.count_class))
    oaf = set(U.gene_id[U.count_class.isin(["OAF_only", "OAF_oncA_mixed"])])          # OAF unit-bearing
    oal = set(U.gene_id[U.count_class.isin(["oncA_like_only", "OAF_oncA_mixed"])])    # oncA-like unit-bearing
    g["adhesion_families"] = g.gene_id.map(fam).fillna("")
    g["is_adhesion"] = g.adhesion_families != ""
    g["is_strict"] = g.gene_id.map(strict).fillna(0).astype(int) == 1
    g["is_oaf"] = g.gene_id.isin(oaf)
    g["is_oncA_like"] = g.gene_id.isin(oal)
    g["is_specific_family"] = g.adhesion_families.apply(lambda s: any(f in SPECIFIC_FAMILIES for f in s.split(";") if f))
    g["has_pfam"] = g.gene_id.isin(set(tsv(DOM / "tsol_wbps.pfam.tsv", usecols=["gene_id"]).gene_id))
    g["lineage_specific_og"] = g.phyletic_class.isin(LINEAGE)
    g["lineage_specific"] = g.phyletic_class_robust.isin(LINEAGE)
    g["no_host"] = g.host_similarity_class == HOSTCLS[0]
    spec_nonoaf = g.adhesion_families.apply(lambda x: any(f in SPECIFIC_FAMILIES - {ONCO} for f in x.split(";") if f))

    # ---------------- parasite-specific tiers (module-09 rule, canonical membership)
    A = g[g.is_adhesion & (g.lineage_specific | g.lineage_specific_og) & g.host_similarity_class.isin(HOSTCLS[:2])].copy()
    A["tier"] = np.where(A.lineage_specific & A.no_host, "1_robust_lineage_specific_no_host_homologue",
                         np.where(A.no_host, "2_lineage_specific_orthogroup_no_host_but_flatworm_homologues",
                                  "3_lineage_specific_orthogroup_remote_host_similarity"))
    A["named_antigen"] = A.gene_id.map(NAMED_ANTIGENS).fillna("")
    A["count_class"] = A.gene_id.map(cc).fillna("not_member")
    old = tsv(ORTH / "candidates_parasite_specific_adhesion.tsv", keep_default_na=False)
    A["in_module09_list"] = A.gene_id.isin(set(old.gene_id))
    A["module09_tier"] = A.gene_id.map(dict(zip(old.gene_id, old.tier))).fillna("")
    keep = ["tier", "gene_id", "named_antigen", "count_class", "is_strict", "adhesion_families", "protein_length",
            "hog_N0", "phyletic_class", "phyletic_support", "phyletic_class_blast", "phyletic_class_robust",
            "host_similarity_class", "host_best_hit", "host_pident", "host_qcov", "in_module09_list", "module09_tier"]
    A = A.sort_values(["tier", "count_class", "gene_id"])
    write_tsv(A[keep], OUT / "parasite_specific_adhesion_canonical.tsv")
    gone = old[~old.gene_id.isin(set(A.gene_id))].copy()
    gone["why_dropped"] = gone.gene_id.map(lambda x: "not in canonical permissive adhesome (no adhesion-family evidence "
                                           "under the round-1 membership)" if x not in fam else "criteria not met")
    write_tsv(gone[["tier", "gene_id", "adhesion_primary_family", "why_dropped"]],
              OUT / "parasite_specific_adhesion_dropped_vs_module09.tsv")

    # ---------------- phyletic x host cross-tabs
    sets = {"genome": g, "pfam_annotated": g[g.has_pfam], "adhesome_permissive": g[g.is_adhesion],
            "adhesome_strict": g[g.is_strict], "adhesome_permissive_excl_OAF": g[g.is_adhesion & ~g.is_oaf],
            "adhesome_strict_excl_OAF": g[g.is_strict & ~g.is_oaf], "OAF_unit_bearing": g[g.is_oaf],
            "oncA_like_unit_bearing": g[g.is_oncA_like], "OAF_oncA_mixed": g[g.is_oaf & g.is_oncA_like]}
    ct = []
    for name, sub in sets.items():
        x = pd.crosstab(sub.phyletic_class_robust, sub.host_similarity_class).reindex(
            index=CLASS_ORDER, columns=HOSTCLS, fill_value=0).stack().rename("n_genes").reset_index()
        x.insert(0, "gene_set", name); x["n_set"] = len(sub); x["fraction_of_set"] = (x.n_genes / max(1, len(sub))).round(4)
        ct.append(x)
    write_tsv(pd.concat(ct), OUT / "adhesion_phyletic_x_host_canonical.tsv")

    # ---------------- the ONE pre-specified comparison (module-09 script 13, called; 21 round-0 tests withdrawn)
    tag = ".integrated_canonical"
    cmd = ["nice", "-n", "10", sys.executable, "-B", str(REPO / "workflow/09_orthology/13_enrichment_prespecified.py"),
           "--oaf-members", relpath(AF / "proteome_family_members.tsv"),
           "--onca-like", relpath(AF / "proteome_oncA_like.tsv"), "--out-tag", tag]
    print("+", " ".join(cmd), file=sys.stderr)
    subprocess.run(cmd, check=True, cwd=REPO, env=dict(os.environ, OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1"),
                   stderr=subprocess.DEVNULL)
    (WORK / "m09_13_canonical").mkdir(exist_ok=True)
    for ext in ("tsv", "run.json"):
        shutil.move(str(ORTH / f"adhesion_enrichment_prespecified{tag}.{ext}"),
                    str(WORK / "m09_13_canonical" / f"adhesion_enrichment_prespecified.{ext}"))
    run = json.load(open(WORK / "m09_13_canonical" / "adhesion_enrichment_prespecified.run.json"))
    if run["adhesome_table"] != "results/integrated/work/all_species_adhesome_canonical.tsv":
        raise SystemExit(f"13_enrichment_prespecified.py used {run['adhesome_table']}, not the canonical table")
    E = tsv(WORK / "m09_13_canonical" / "adhesion_enrichment_prespecified.tsv")
    keep_e = ["row_id", "role", "comparison", "feature", "test_with", "test_without", "bg_with", "bg_without",
              "frac_test", "frac_bg"]
    T = E[keep_e].copy()
    prim = E.row_id == "primary"
    T["odds_ratio_conditional_mle"] = np.where(prim, E.odds_ratio_conditional_mle, np.nan)
    T["or_ci95_lo"] = np.where(prim, E.or_ci95_lo, np.nan)
    T["or_ci95_hi"] = np.where(prim, E.or_ci95_hi, np.nan)
    T["note"] = np.where(prim, "the only inferential quantity kept: pre-specified odds ratio with exact conditional 95 % CI "
                         "(descriptive effect size; its p is in results/orthology/adhesion_enrichment_prespecified.tsv)",
                         "counts only (secondary / descriptive row of the pre-specified analysis; no test reported here)")
    T["n_oaf_tsol_input"] = run["n_oaf_tsol"]; T["n_onca_tsol_input"] = run["n_onca_tsol"]
    write_tsv(T, OUT / "adhesion_enrichment_prespecified_canonical.tsv")

    # ---------------- how module-09 antigen orthogroups split under the canonical definition
    afc = tsv(ORTH / "antigen_family_check.tsv", keep_default_na=False)
    mem09 = set(afc[afc.family_member.astype(str) == "True"].gene_id)
    rows = []
    for og, sub in g[g.gene_id.isin(mem09 | set(cc))].groupby("hog_N0"):
        rows.append(dict(hog_N0=og, phyletic_class=sub.phyletic_class.iloc[0], n_module09_members=int(sub.gene_id.isin(mem09).sum()),
                         n_OAF_only=int(sub.gene_id.map(cc).eq("OAF_only").sum()),
                         n_OAF_oncA_mixed=int(sub.gene_id.map(cc).eq("OAF_oncA_mixed").sum()),
                         n_oncA_like_only=int(sub.gene_id.map(cc).eq("oncA_like_only").sum()),
                         n_family_associated_noFnIII=int(sub.gene_id.map(cc).eq("family_associated_noFnIII").sum()),
                         n_not_member=int(sub.gene_id.map(lambda x: x not in cc).sum()),
                         copies_tsag_tasi_tmul_htae_emul_egra_hmic_mcor="/".join(str(sub[f"n_{s}"].iloc[0]) for s in
                                                                           "tsag tasi tmul htae emul egra hmic mcor".split()),
                         genes=";".join(sorted(sub.gene_id))))
    write_tsv(pd.DataFrame(rows).sort_values("n_module09_members", ascending=False), OUT / "oaf_orthogroup_composition.tsv")
    print(A.groupby(["tier", "count_class"]).size().to_string(), file=sys.stderr)
    print(T[["row_id", "test_with", "test_without", "bg_with", "bg_without", "odds_ratio_conditional_mle", "or_ci95_lo",
             "or_ci95_hi"]].to_string(), file=sys.stderr)


if __name__ == "__main__":
    main()
