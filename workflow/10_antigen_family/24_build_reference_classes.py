#!/usr/bin/env python3
"""R1 step 3a: labelled reference unit set for the domain-level rule = prototype-anchored,
OUTGROUP-FREE single-linkage components of the family-agnostic unit graph (23_*).

ONE definition for every group G:
   G = OAF      prototypes = all named OAF-type prototype units together (18K, 16K, 45W d1/d2,
                Tso31 d1/d2, EG95/EM95, oncB: UniProt anchors of 03_build_profiles.py)
   G = oncA_N / oncA_M / oncA_C   prototypes = ONE unit of H. taeniaeformis oncA (P22080) each
                (N = 1-93, M = 141-204, C = 206-298); all three count as class oncA_like.
   L_G = bottleneck (minimax-path) bit score from the prototype(s) to the NEAREST non-cestode unit
         (hsap, sscr, sman, smed, mlig) on the maximum spanning tree of the unit graph
         = the highest single-linkage threshold at which G is joined by any non-cestode unit.
   component(G) = all units connected to the prototype(s) by a path whose weakest edge is > L_G
         (the maximal single-linkage component containing the prototypes and no non-cestode unit).
   Whether non-taeniid CESTODE units (hmic, mcor) fall inside is an outcome, reported, never a criterion.
Reference classes: OAF = component(OAF); oncA_like = union of component(oncA_*); every other unit =
generic_FnIII, with generic_subtype from the MCL I=2.0 partition: receptor_type_oncA_related (shares an
MCL cluster with an oncA unit), OAF_cluster_peripheral (shares one with an OAF prototype), other.
The per-class minimum unit score used by the rule is ceil(L_G); this script checks that the values in
r1_family_rule.tsv (min_bits_<G>) equal ceil(L_G) and stops otherwise.

Outputs: data/antigen_family/r1/reference/reference_units.{tsv,faa}, cluster_derived_classes.tsv
         results/antigen_family/fn3_group_discreteness.tsv, fn3_reference_vs_clusters.tsv
Run: nice -n 10 python3 -I workflow/10_antigen_family/24_build_reference_classes.py
"""
import importlib.util, math
import os
from pathlib import Path
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
# working roots (override for a clean re-run: R1_WORKDIR, R1_RESULTS)
R1 = Path(os.environ.get("R1_WORKDIR", ROOT / "data/antigen_family/r1"))
RESDIR = Path(os.environ.get("R1_RESULTS", ROOT / "results/antigen_family"))
RES = RESDIR
O = R1 / "reference"; O.mkdir(parents=True, exist_ok=True)
spec = importlib.util.spec_from_file_location("r1k", ROOT / "workflow/10_antigen_family/23_unit_clustering.py")
K = importlib.util.module_from_spec(spec); spec.loader.exec_module(K)
OAF_TYPES = ["18K", "16K", "45W_d1", "45W_d2", "Tso31_d1", "Tso31_d2", "EG95", "oncB"]
ONCA = {"oncA_N": "ref_uniprot|P22080|P22080/1-93", "oncA_M": "ref_uniprot|P22080|P22080/141-204",
        "oncA_C": "ref_uniprot|P22080|P22080/206-298"}
NONCESTODE = ["sman", "smed", "mlig", "hsap", "sscr"]
TAENIID = ["tsol_wbps", "tsol_gb", "tsag", "tasi", "tmul", "htae", "emul", "egra"]
TAGS = TAENIID + ["hmic", "mcor"] + NONCESTODE


def rule():
    r = pd.read_csv(ROOT / "workflow/10_antigen_family/r1_family_rule.tsv", sep="\t")
    return dict(zip(r.name, r.value))


def read_fasta(p):
    d, n = {}, None
    for l in open(p):
        l = l.rstrip()
        if l.startswith(">"):
            n = l[1:].split()[0]; d[n] = []
        elif n:
            d[n].append(l)
    return {k: "".join(v) for k, v in d.items()}


def derived_classes(A, g):
    cls = {}
    for cid, h in A.groupby(g):
        t = set(h.named_type.dropna())
        oaf, onca = bool(t & set(OAF_TYPES)), "oncA" in t
        cls[cid] = "OAF_oncA_joint" if oaf and onca else "OAF" if oaf else "oncA_like" if onca else "generic_FnIII"
    return A[g].map(cls)


def main():
    R = rule()
    A = pd.read_csv(RES / "fn3_unit_clusters.tsv", sep="\t")
    U = pd.read_csv(RES / "fn3_units.tsv", sep="\t").set_index("unit_id")
    gran = [c for c in A.columns if c.startswith(("mcl_", "single_linkage_", "average_linkage_"))]
    D = A[["unit_id"]].copy()
    for g in gran:
        D[g] = derived_classes(A, g).values
    D.to_csv(O / "cluster_derived_classes.tsv", sep="\t", index=False)
    # unit graph on representatives
    E = pd.read_csv(R1 / "cluster/unit_edges.tsv.gz", sep="\t")
    reps = sorted(set(A.rep_unit))
    ix = {r: k for k, r in enumerate(reps)}
    i = E.unit_a.map(ix).to_numpy(); j = E.unit_b.map(ix).to_numpy(); bits = E.bits.to_numpy()
    ev = {(min(a, b), max(a, b)): e for a, b, e in zip(i, j, E.evalue_fixedZ)}
    adj = K.mst_adj(len(reps), i, j, bits)
    rep_tags = A.groupby("rep_unit").tag.agg(set)
    nonc = [ix[r] for r, ts in rep_tags.items() if ts & set(NONCESTODE)]
    groups = {"OAF": sorted({ix[r] for r in A[A.named_type.isin(OAF_TYPES)].rep_unit})}
    rep_of = dict(zip(A.unit_id, A.rep_unit))
    for g, u in ONCA.items():
        groups[g] = [ix[rep_of[u]]]
    member = {}
    rows = []
    for g, src in groups.items():
        best, edge = K.path_min_from(adj, src)
        k = max(nonc, key=lambda t: best.get(t, -np.inf))
        L = best.get(k, -np.inf)
        comp = {t for t, v in best.items() if v > L}
        member[g] = comp
        u1, u2, _ = edge[k]
        cu = A[A.rep_unit.isin([reps[t] for t in comp])]
        r = dict(group=g, n_prototype_units=len(src), L_G_bits=round(L, 1), min_score_bits=math.ceil(round(L, 1)),
                 nearest_noncestode_unit=reps[k], bottleneck_edge=f"{reps[u1]} -- {reps[u2]}",
                 bottleneck_edge_evalue_fixedZ=f"{ev.get((min(u1, u2), max(u1, u2)), np.nan):.2g}",
                 n_component_units=len(cu), n_component_unique_sequences=len(comp),
                 n_reference_units=int(cu.tag.str.startswith("ref_").sum()))
        for t in TAGS:
            r[f"n_{t}"] = int((cu.tag == t).sum())
        r["n_taeniid"] = int(cu.tag.isin(TAENIID).sum())
        r["n_nontaeniid_cestode"] = int(cu.tag.isin(["hmic", "mcor"]).sum())
        r["n_noncestode"] = int(cu.tag.isin(NONCESTODE).sum())
        r["named_types_inside"] = ";".join(sorted(set(cu.named_type.dropna()))) or "NA"
        rows.append(r)
    G = pd.DataFrame(rows)
    # overlaps between components
    for a in groups:
        G[f"overlap_with_{a}"] = [len(member[g] & member[a]) for g in G.group]
    G.to_csv(RES / "fn3_group_discreteness.tsv", sep="\t", index=False)
    print(G[["group", "L_G_bits", "min_score_bits", "nearest_noncestode_unit", "n_component_units", "n_taeniid",
             "n_nontaeniid_cestode", "n_noncestode", "named_types_inside"]].to_string())
    for g in G.itertuples():
        key = f"min_bits_{g.group}"
        if key not in R or int(float(R[key])) != g.min_score_bits:
            raise SystemExit(f"r1_family_rule.tsv: {key} must be {g.min_score_bits} (ceil of measured L_G {g.L_G_bits}); "
                             f"found {R.get(key)}")
    assert not (member["OAF"] & (member["oncA_N"] | member["oncA_M"] | member["oncA_C"])), "OAF and oncA components overlap"
    sub = {}
    for g in ["oncA_N", "oncA_M", "oncA_C", "OAF"]:
        for t in member[g]:
            sub[reps[t]] = sub[reps[t]] + "+" + g if reps[t] in sub and g != "OAF" else g
    ref = A[["unit_id", "rep_unit", "tag", "species", "named_prototype", "named_type", "mcl_I2.0"]].copy()
    ref["ref_subclass"] = ref.rep_unit.map(sub).fillna("generic_FnIII")
    ref["ref_class"] = np.where(ref.ref_subclass == "OAF", "OAF",
                                np.where(ref.ref_subclass.str.startswith("oncA"), "oncA_like", "generic_FnIII"))
    mcl_onca = set(A[A.named_type == "oncA"]["mcl_I2.0"]); mcl_oaf = set(A[A.named_type.isin(OAF_TYPES)]["mcl_I2.0"])
    ref["generic_subtype"] = np.where(ref.ref_class != "generic_FnIII", "NA",
                                      np.where(ref["mcl_I2.0"].isin(mcl_onca), "receptor_type_oncA_related",
                                               np.where(ref["mcl_I2.0"].isin(mcl_oaf), "OAF_cluster_peripheral", "other")))
    # reference vs family-agnostic clusters (all catalogue units)
    rows = []
    for g in gran:
        t = pd.crosstab(ref.ref_class, D[g].values)
        for a in t.index:
            for b in t.columns:
                rows.append(dict(granularity=g, reference_class=a, cluster_derived_class=b, n_units=int(t.loc[a, b])))
    pd.DataFrame(rows).to_csv(RES / "fn3_reference_vs_clusters.tsv", sep="\t", index=False)
    ref.drop(columns="rep_unit").to_csv(O / "catalogue_unit_classes.tsv", sep="\t", index=False, na_rep="NA")
    ref["ref_seq_md5"] = ref.unit_id.map(U.unit_md5)
    ref = ref.rename(columns={"unit_id": "ref_unit", "species": "ref_species", "mcl_I2.0": "ref_mcl_I2.0"})
    ref = ref.sort_values(["named_prototype", "ref_unit"], na_position="last").drop_duplicates(["ref_seq_md5", "ref_species"])
    ref = ref.sort_values("ref_unit").drop(columns="rep_unit")
    ref["reference_definition"] = "outgroup_free_single_linkage_component"
    ref.to_csv(O / "reference_units.tsv", sep="\t", index=False, na_rep="NA")
    seqs = read_fasta(R1 / "units/fn3_units.faa")
    with open(O / "reference_units.faa", "w") as f:
        for u in ref.ref_unit:
            f.write(f">{u}\n{seqs[u]}\n")
    print(ref.groupby(["ref_subclass", "tag"]).size().unstack(fill_value=0).T.to_string())
    print(ref[ref.ref_class == "generic_FnIII"].generic_subtype.value_counts().to_string())


if __name__ == "__main__":
    main()
