#!/usr/bin/env python
"""Descriptive cross-species effects, denominators, tree reconstruction and call stability (revision round 1;
R1-24, R1-25, R1-26, R1-27, R3-12, R1-15, R3-13, R3-14, R1-37 range). Library: comparative_lib.py.

Sub-commands
  main  (default)  per-gene all-species table (module-08 layout) + OAF / oncA-like membership tables ->
        results/adhesome/family_counts_by_species_v2.tsv   long counts, all denominators, mlig raw + collapsed
        results/adhesome/comparative_effects.tsv           ranges/medians per clade, log2 ratios, T. solium rank,
                                                           presence pattern, Dollo/Wagner summary
        results/adhesome/call_stability.tsv                stability of the legacy calls (one row per family x def.)
        results/adhesome/call_stability_conditions.tsv     every condition evaluated (long)
        results/adhesome/tree_count_reconstruction.tsv     Dollo + Wagner per node (14-taxon OrthoFinder tree)
        results/adhesome/family_counts_v2_regression.tsv   absolute counts vs results/integrated/
                                                           family_counts_by_species_canonical.tsv
        results/adhesome/comparative_effects.run.json      inputs (path + md5), parameters, versions
        With --extra-counts FILE --out-prefix P the same rules are applied to a long counts table
        (family_id, tier, species_tag, group, definition, count_mode, n_genes, proteome_genes[, busco_C]) and
        written to results/adhesome/P.*.tsv (host-interface panel, Pfam-only outgroup counts).
  tree  Dollo/Wagner reconstruction only, for any tree + long counts table (e.g. agent A's 20-taxon tree with
        the Pfam-only counts); fails with exit code 2 and a clear message if an input is missing.

No p, q, z or Cliff's delta is computed. Deterministic (no randomness).
"""
import argparse
import json
import platform
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
import comparative_lib as cl  # noqa: E402

R = cl.R
O = R / "results/adhesome"
# default per-gene table = module 08's own (since S3-04 it carries the frozen OAF membership, i.e. equals module 11's
# results/integrated/work/all_species_adhesome_canonical.tsv, which is no longer read by default: no module-11 feedback)
MOD08 = R / "data/interpro/adhesome_work/all_species_adhesome_genes.tsv"


def rel(p):
    p = Path(p)
    try:
        return str(p.resolve().relative_to(R))
    except ValueError:
        return str(p)


def load_completeness(path):
    c = pd.read_csv(path, sep="\t")
    return {t: (v / 100.0 if v == v else np.nan) for t, v in zip(c.species_tag, c.busco_C)}


def load_core(path):
    c = pd.read_csv(path, sep="\t")
    out = {}
    for r in c.itertuples():
        if r.core_definition.startswith("loo") or r.species_tag in ("mlig", "mlig_c95"):
            out[r.species_tag] = r.complete_SD
    return out


def tree_14(path):
    t = cl.parse_newick(open(path).read())
    return t


def run_rules(cnt, policy, tree, prefix, inputs, extra_note=""):
    """Shared back end: denominators already added; writes effects, stability and reconstruction."""
    present = sorted(set(cnt.species_tag))
    U = {}
    for t, pg in cnt.groupby("species_tag").proteome_genes.first().items():
        b = cnt[cnt.species_tag == t].busco_C.iloc[0]
        k = cnt[cnt.species_tag == t].n_core_complete.iloc[0]
        U[t] = cl.unit_factors(pg, b, k)
    ps_tags = [t for t in present if t not in ("tsol_gb", "mlig") and t in policy.index.union(["mlig_c95"])
               and (t == "mlig_c95" or policy.loc[t, "outgroup_pfam_only"] != "yes")]
    ps = cl.pseudo_counts(U, ps_tags)
    rec, summ = (pd.DataFrame(), None)
    if tree is not None:
        tips = set(tree.tips())
        tagmap = {"mlig": None, "mlig_c95": "mlig", "tsol_gb": None}
        rec, summ = cl.reconstruct(cnt, tree, tagmap)
        rec.to_csv(O / f"{prefix}tree_count_reconstruction.tsv", sep="\t", index=False)
    eff = cl.effects_table(cnt, policy, ps, summ)
    eff.to_csv(O / f"{prefix}comparative_effects.tsv", sep="\t", index=False)
    L, S = cl.stability_table(cnt, policy, ps)
    # depletion shared by the other parasitic flatworms (H. microstoma, M. corti, S. mansoni): one Neodermata-wide
    # pattern = one event on one branch, never n species
    c = cnt[cnt.count_mode.isin(["multilabel", "genes"])]
    sh, nd = [], []
    for r in S.itertuples():
        x = c[(c.family_id == r.family_id) & (c.definition == r.definition)].set_index("species_tag").per_10k_genes
        opf = [x[t] for t in ("hmic", "mcor", "sman") if t in x.index]
        fl = [x[t] for t in ("smed", "mlig_c95") if t in x.index]
        if opf and fl:
            mo, mf = float(np.mean(opf)), float(np.mean(fl))
            sh.append("yes (Neodermata-wide pattern: one event on one branch)" if mo <= 0.5 * mf else "no")
            nd.append(f"{mo:.2f} vs {mf:.2f}")
        else:
            sh.append(""); nd.append("")
    S["depletion_shared_by_other_parasitic_flatworms"] = np.where(
        S.call_stable.str.startswith("depleted") | S.candidate_call.str.contains("depleted"), sh, "")
    S["mean_per10k_other_parasitic_vs_freeliving_collapsed"] = nd
    S["strict_permissive_same_by_construction"] = np.where(S.family_id == cl.ONCA, "yes (membership-table count)", "no")
    if summ is not None:
        S["wagner_change_on_neodermata_stem"] = [
            (rec[(rec.family_id == f) & (rec.definition == d) & (rec.node == "N4")].wagner_branch_change.iloc[0]
             if len(rec) and "N4" in set(rec.node) else np.nan) for f, d in zip(S.family_id, S.definition)]
    # R1-37 (record only, not part of the decision): the same conditions on the strict UPPER bound (strict + genes
    # of architecture class 'uncertain' that carry the family as a high-confidence family)
    if "n_genes_strict_upper" in cnt.columns and (cnt.definition == "strict").any():
        up = cnt[(cnt.definition == "strict") & cnt.n_genes_strict_upper.notna()].copy()
        if len(up):
            up["n_genes"] = up.n_genes_strict_upper.astype(int)
            up["definition"] = "strict_upper"
            up, _ = cl.add_denominators(up.drop(columns=cl.RATE_MEASURES + ["busco_C", "n_core_complete"]),
                                        {t: b for t, b in zip(cnt.species_tag.str.replace("_c95", "", regex=False), cnt.busco_C)},
                                        {t: k for t, k in zip(cnt.species_tag, cnt.n_core_complete)})
            Lu, Su = cl.stability_table(up, policy, ps)
            su = Su.set_index("family_id")
            S["strict_upper_call_stable_record_only"] = S.family_id.map(su.call_stable).fillna("")
            S["strict_upper_n_pass_of_conditions"] = [
                f"{int(su.n_pass[f])}/{int(su.n_conditions[f])}" if f in su.index else "" for f in S.family_id]
    ipc = O / "ips_ascertainment_call_check.tsv"
    if not prefix and ipc.exists():
        ic = pd.read_csv(ipc, sep="\t").set_index(["family_id", "definition"])
        S["ips_upper_bound_could_change_call"] = [ic.ips_upper_bound_could_change_call.get((f, d), "")
                                                  if (f, d) in ic.index else "" for f, d in zip(S.family_id, S.definition)]
    L.to_csv(O / f"{prefix}call_stability_conditions.tsv", sep="\t", index=False)
    S.to_csv(O / f"{prefix}call_stability.tsv", sep="\t", index=False)
    run = dict(script=rel(__file__), python=platform.python_version(), pandas=pd.__version__, numpy=np.__version__,
               inputs=inputs, pseudo_counts=ps, n_busco_metazoa_odb12=cl.N_BUSCO_METAZOA_ODB12,
               decision_rule=("call retained only if it holds under all 4 denominators, mlig collapsed AND excluded, "
                              "every leave-one-out variant and every definition present; mlig raw = record only"),
               core_denominator_host_arm="per_1k_busco_complete (no flatworm core is defined for hosts)",
               note=extra_note)
    json.dump(run, open(O / f"{prefix}comparative_effects.run.json", "w"), indent=1, default=str)
    return eff, S, L, rec


def main_cmd(a):
    policy = cl.load_policy()
    gt = Path(a.genes_table) if a.genes_table else MOD08
    g = pd.read_csv(gt, sep="\t", dtype={"gene_id": str}, low_memory=False)
    if "removed_from_permissive" in g.columns:
        g = g[g.removed_from_permissive.fillna(0).astype(int) != 1]
    for col in ("families", "high_conf_families", "architecture_class_uniform", "primary_family"):
        g[col] = g[col].fillna("").astype(str)
    g["in_strict_uniform"] = pd.to_numeric(g.in_strict_uniform, errors="coerce").fillna(0).astype(int)
    # uniformity exclusion as in module 08 (T. solium secretome-only InterPro genes)
    cand = pd.read_csv(R / "data/interpro/candidates/candidates.tsv", sep="\t")
    cand["gene_id"] = cand.seq_id.str.split("|").str[1]
    g = g.merge(cand[["species_tag", "gene_id", "reasons"]], on=["species_tag", "gene_id"], how="left")
    if "best_evidence" in g.columns:
        g = g[~((g.reasons == "deepsig_sp") & (g.best_evidence == "ipr_other"))]
    oaf = cl.load_membership(a.membership, "OAF")
    onca = cl.load_membership(a.membership, "oncA_like")
    famcfg = pd.read_csv(R / "config/adhesion_families.tsv", sep="\t", dtype=str).fillna("")
    g, missing, chg = cl.apply_membership(g, oaf, onca, dict(zip(famcfg.family_id, famcfg.precedence.astype(int))))
    if missing:
        print(f"WARNING: {len(missing)} OAF members are not in the per-gene table {gt.name} (membership newer than the "
              "table?): added as OAF-only genes (strict); listed in membership_changes.tsv and the run json", file=sys.stderr)
    P = a.main_prefix
    chg.to_csv(O / f"{P}membership_changes.tsv", sep="\t", index=False)
    cm = pd.read_csv(R / "data/orthology/mlig_clusters/mlig_cluster_map.tsv", sep="\t", dtype=str)
    cmap = dict(zip(cm.gene_id, cm.representative_gene_id))
    gc = cl.collapse_mlig(g, cmap)
    g_all = pd.concat([g, gc], ignore_index=True)
    psum = pd.read_csv(R / "manifests/data_proteome_summary.tsv", sep="\t")
    ng = dict(zip(psum.species_tag, psum.n_longest_isoform))
    ng["mlig_c95"] = int(cm.representative_gene_id.nunique())
    fam = pd.read_csv(R / "config/adhesion_families.tsv", sep="\t", dtype=str).fillna("")
    fam = fam[fam.tier != "legacy_not_adhesion"]
    fams = list(fam.family_id)
    tier = dict(zip(fam.family_id, fam.tier))
    prec = dict(zip(fam.family_id, fam.precedence.astype(int)))
    group = dict(zip(policy.index, policy.group)); group["mlig_c95"] = "free-living"
    order = [t for t in policy.index if t in ng] + ["mlig_c95"]
    g_all["species_tag"] = pd.Categorical(g_all.species_tag, categories=order, ordered=True)
    g_all = g_all.sort_values(["species_tag", "gene_id"])
    g_all["species_tag"] = g_all.species_tag.astype(str)
    cnt = cl.count_long(g_all, ng, fams, tier, group, onca, prec)
    busco = load_completeness(R / "results/adhesome/proteome_completeness.tsv")
    core = load_core(R / "results/adhesome/flatworm_core_completeness.tsv")
    cnt, _ = cl.add_denominators(cnt, busco, core)
    cnt["count_unit"] = np.where(cnt.species_tag == "mlig_c95", "clusters_95", "genes")
    cnt["in_comparisons"] = np.where(cnt.species_tag.isin(["tsol_gb", "mlig"]), "no (record only)", "yes")
    cnt.to_csv(O / f"{P}family_counts_by_species_v2.tsv", sep="\t", index=False)
    # regression against the canonical module-11 counts
    ref = R / "results/integrated/family_counts_by_species_canonical.tsv"
    if ref.exists():
        cf = pd.read_csv(ref, sep="\t")
        k = ["family_id", "species_tag", "definition", "count_mode"]
        m = cf[k + ["n_genes"]].merge(cnt[k + ["n_genes"]], on=k, how="outer", suffixes=("_canonical", "_v2"))
        m["status"] = np.where(m.n_genes_canonical.isna(), "new_in_v2",
                               np.where(m.n_genes_v2.isna(), "missing_in_v2",
                                        np.where(m.n_genes_canonical == m.n_genes_v2, "identical", "DIFFERENT")))
        m.to_csv(O / f"{P}family_counts_v2_regression.tsv", sep="\t", index=False)
        print("regression vs canonical:", m.status.value_counts().to_dict(), file=sys.stderr)
    inputs = dict(genes_table=rel(gt), genes_table_md5=cl.md5(gt),
                  family_membership=cl.membership_provenance(a.membership),
                  oaf_members_missing_from_genes_table=[list(x) for x in missing],
                  membership_changes=chg.change.value_counts().to_dict(),
                  membership_rules=("OAF members: OAF label + class taeniid_onco_antigen (strict, primary OAF); members "
                                    "missing from the per-gene table added as OAF-only genes; former members lose the "
                                    "label (leave the adhesome if no other family); OAF_oncA_mixed genes count in both "
                                    "rows and in neither fn3_excl_* row; oncA-like row = membership-table count"),
                  mlig_cluster_map_md5=cl.md5(R / "data/orthology/mlig_clusters/mlig_cluster_map.tsv"),
                  species_tree=rel(a.tree), species_policy_md5=cl.md5(R / "workflow/08_adhesome/species_policy.tsv"),
                  flatworm_core_md5=cl.md5(R / "results/adhesome/flatworm_core_completeness.tsv"))
    tree = cl.parse_newick(open(a.tree).read())
    run_rules(cnt, policy, tree, P, inputs)
    if a.extra_counts:
        extra_cmd(a, policy)


def _prep_extra(path, policy, completeness):
    x = pd.read_csv(path, sep="\t")
    need = {"family_id", "species_tag", "definition", "count_mode", "n_genes", "proteome_genes"}
    miss = need - set(x.columns)
    if miss:
        raise SystemExit(f"--extra-counts {path}: missing columns {sorted(miss)}")
    if "tier" not in x.columns:
        x["tier"] = x["row_type"] if "row_type" in x.columns else ""
    if "group" not in x.columns:
        x["group"] = x.species_tag.map(lambda t: policy.group.get(t, ""))
    busco = load_completeness(completeness) if completeness else {}
    if "busco_C" in x.columns:
        for t, b in x.groupby("species_tag").busco_C.first().items():
            busco.setdefault(t, b / 100.0 if b == b and b > 1 else b)
    core = load_core(R / "results/adhesome/flatworm_core_completeness.tsv")
    x = x.drop(columns=[c for c in cl.RATE_MEASURES + ["busco_C"] if c in x.columns])
    x, _ = cl.add_denominators(x, busco, core)
    return x


def extra_cmd(a, policy):
    p = Path(a.extra_counts)
    if not p.exists():
        print(f"ERROR: --extra-counts {p} does not exist (yet)", file=sys.stderr); sys.exit(2)
    x = _prep_extra(p, policy, a.completeness)
    tree = cl.parse_newick(open(a.extra_tree).read()) if a.extra_tree else None
    if tree is not None:
        missing = set(tree.tips()) - set(x.species_tag)
        if missing:
            tree = cl.prune(tree, set(x.species_tag))
            print(f"note: tree pruned to tips with counts (missing {sorted(missing)})", file=sys.stderr)
    run_rules(x, policy, tree, a.out_prefix + ".",
              dict(extra_counts=rel(p), extra_counts_md5=cl.md5(p), tree=(rel(a.extra_tree) if a.extra_tree else "")),
              extra_note="same rules as the main run, applied to an external long counts table")


def tree_cmd(a):
    for p in (a.tree, a.counts):
        if not Path(p).exists():
            print(f"ERROR: input {p} does not exist (yet); nothing written", file=sys.stderr); sys.exit(2)
    policy = cl.load_policy()
    x = pd.read_csv(a.counts, sep="\t")
    tree = cl.parse_newick(open(a.tree).read())
    if a.definition:
        x = x[x.definition == a.definition]
    tagmap = {"mlig": None, "mlig_c95": "mlig", "tsol_gb": None} if "mlig_c95" in set(x.species_tag) else {"tsol_gb": None}
    rec, summ = cl.reconstruct(x, tree, tagmap)
    rec.to_csv(a.out, sep="\t", index=False)
    pd.DataFrame([dict(family_id=f, definition=d, **v) for (f, d), v in summ.items()]).to_csv(
        str(a.out).replace(".tsv", ".summary.tsv"), sep="\t", index=False)
    print("written", a.out, len(rec), "rows", file=sys.stderr)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd")
    for sp in (ap, sub.add_parser("main")):
        sp.add_argument("--genes-table", default=None)
        sp.add_argument("--membership", default="current", choices=("current", "round0"),
                        help="family membership version (frozen loader workflow/lib/family_membership.py; S3-04)")
        sp.add_argument("--tree", default=str(R / "results/orthology/species_tree_inferred.nwk"))
        sp.add_argument("--extra-counts", default=None)
        sp.add_argument("--extra-tree", default=None)
        sp.add_argument("--completeness", default=None, help="completeness table for the extra-count tags")
        sp.add_argument("--out-prefix", default="extra")
        sp.add_argument("--extra-only", action="store_true", help="only process --extra-counts")
        sp.add_argument("--main-prefix", default="", help="prefix for the main outputs (sensitivity runs, e.g. "
                        "another membership version); default: none (the reported files)")
    t = sub.add_parser("tree")
    t.add_argument("--tree", required=True)
    t.add_argument("--counts", required=True)
    t.add_argument("--definition", default=None)
    t.add_argument("--out", default=str(O / "tree_count_reconstruction_20taxa.tsv"))
    a = ap.parse_args()
    if a.cmd == "tree":
        tree_cmd(a)
    elif getattr(a, "extra_only", False):
        extra_cmd(a, cl.load_policy())
    else:
        main_cmd(a)


if __name__ == "__main__":
    main()
