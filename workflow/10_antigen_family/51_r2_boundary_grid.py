#!/usr/bin/env python3
"""Round 2 (S1-08 d-f, S1-19): membership across a band of the two rule parameters, the lower edge of the family
and the M. corti candidate group.  The frozen rule and every existing file stay unchanged; no search is re-run.

Scores: the per-unit subclass scores already stored by the production classifier (best_<subclass>_bits, same-species
reference units excluded; data/antigen_family/r1/classify/<tag>.units.tsv for the 15 proteomes, and
data/antigen_family/genome_search_r1/phase2b/classified/<tag>.proteome.units.tsv for the extra proteomes T.
crassiceps, H. diminuta (GCA, WBPS) and H. nana).  Decision = 22_classify_units.call_units (imported, unchanged) with
min_bits_OAF replaced by the grid floor and margin_bits by the grid margin; the oncA (54/40) and generic (25) floors
stay at their production values (they cannot turn a unit into or out of OAF: a unit is OAF iff its top class is OAF,
its OAF score >= floor and its margin > margin).  A gene is OAF if >= 1 unit is OAF (OAF_member + OAF_oncA_mixed).
Grid: floors {25, 28, 30, 32, 35, 40, 45, 50} x margins {0, 5, 10, 15, 20}; core band = floors 28-40 x margins 5-15.
Check: grid point (32, 10) must reproduce the frozen gene sets exactly (family_counts_by_species_r1.tsv,
proteome_family_members.tsv; extra proteomes: extra_species_family_counts.tsv) - the script stops otherwise.
Outputs: results/antigen_family/r2_boundary_floor_margin_grid.tsv, r2_boundary_member_robustness.tsv,
         r2_boundary_low_scoring_members.tsv, r2_boundary_mcorti_candidates.tsv
Run (repository root, env adhesome; after 50):  nice -n 10 python3 -I workflow/10_antigen_family/51_r2_boundary_grid.py
"""
import sys; sys.dont_write_bytecode = True  # never write __pycache__ into the module directory
import importlib.util, math
from pathlib import Path
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
RES = ROOT / "results/antigen_family"
R1 = ROOT / "data/antigen_family/r1"
PH = ROOT / "data/antigen_family/genome_search_r1/phase2b/classified"
OUT = ROOT / "data/antigen_family/r2/boundary"
spec = importlib.util.spec_from_file_location("r1c22", ROOT / "workflow/10_antigen_family/22_classify_units.py")
K = importlib.util.module_from_spec(spec); spec.loader.exec_module(K)
TAGS = ["tsol_wbps", "tsol_gb", "tsag", "tasi", "tmul", "htae", "emul", "egra", "hmic", "mcor", "sman", "smed", "mlig", "hsap", "sscr"]
EXTRA = {"tcra": "Taenia crassiceps", "hdim": "Hymenolepis diminuta", "hdim_wbps": "Hymenolepis diminuta", "hnan": "Hymenolepis nana"}
FLOORS = [25, 28, 30, 32, 35, 40, 45, 50]
MARGINS = [0, 5, 10, 15, 20]
CORE_F, CORE_M = [28, 30, 32, 35, 40], [5, 10, 15]
MCOR = ["MCU_013283", "MCU_000941", "MCU_014664", "MCU_005639", "MCU_013220", "MCU_005641"]
SPECIES = dict(K.SPECIES, **EXTRA)


def load():
    U, P = [], []
    for t in TAGS:
        U.append(pd.read_csv(R1 / f"classify/{t}.units.tsv", sep="\t").assign(input=t, source="production_proteome"))
        P.append(pd.read_csv(R1 / f"classify/{t}.proteins.tsv", sep="\t").assign(input=t))
    for t in EXTRA:
        U.append(pd.read_csv(PH / f"{t}.proteome.units.tsv", sep="\t").assign(input=t, source="extra_proteome_31c"))
        P.append(pd.read_csv(PH / f"{t}.proteome.proteins.tsv", sep="\t").assign(input=t))
    U = pd.concat(U, ignore_index=True); P = pd.concat(P, ignore_index=True)
    return U, P


def unit_oaf(U, R, floor, margin):
    subs = sorted(K.load_reference().ref_subclass.unique())
    B = U[[f"best_{c}_bits" for c in subs]].copy(); B.columns = subs
    R2 = dict(R); R2["min_bits_OAF"] = float(floor)
    cls = K.call_units(B.set_index(U.index), R2, margin=float(margin))[0]
    return cls.values == "OAF"


def main():
    R = K.rule()
    U, P = load()
    # production verification of the stored calls (the score columns reproduce unit_class at production settings)
    prod = unit_oaf(U, R, R["min_bits_OAF"], R["margin_bits"])
    assert (prod == (U.unit_class == "OAF").values).all(), "stored scores do not reproduce the production unit calls"
    grid = {}
    for f in FLOORS:
        for m in MARGINS:
            grid[(f, m)] = unit_oaf(U, R, f, m)
    U["gene"] = U.protein
    genes_at = {k: set(U.gene[v]) for k, v in grid.items()}
    # ---- check (32, 10) == frozen
    fz = pd.read_csv(RES / "proteome_family_members.tsv", sep="\t")
    fc = pd.read_csv(RES / "family_counts_by_species_r1.tsv", sep="\t").set_index("tag").OAF_genes_total
    ex = pd.read_csv(RES / "extra_species_family_counts.tsv", sep="\t")
    exc = ex[ex.level == "proteome"].set_index("tag").OAF_total if "tag" in ex.columns else None
    g32 = genes_at[(32, 10)]
    assert g32 & set(U.gene[U.input.isin(TAGS)]) == set(fz.protein), "grid (32,10) != proteome_family_members.tsv"
    for t in TAGS:
        n = sum(1 for g in g32 if g.split("|")[0] == t)
        assert n == fc[t], (t, n, fc[t])
    pe = P.set_index("protein")
    for t in EXTRA:
        n = len({g for g in g32 if U.loc[U.gene == g, "input"].iloc[0] == t})
        nf = int(pe[(pe.input == t)].family_class.isin(["OAF_member", "OAF_oncA_mixed"]).sum())
        assert n == nf, (t, n, nf)
        if exc is not None and t in exc.index:
            assert n == int(exc[t]), (t, n, exc[t])
    print("grid point (32, 10) reproduces the frozen OAF gene sets of all 19 proteomes")
    # ---- grid table
    inp_of_gene = U.drop_duplicates("gene").set_index("gene").input
    rows = []
    for t in TAGS + list(EXTRA):
        base = sum(1 for g in g32 if inp_of_gene[g] == t)
        for (f, m), v in grid.items():
            gs = {g for g in genes_at[(f, m)] if inp_of_gene[g] == t}
            rows.append(dict(tag=t, species=SPECIES[t], proteome_kind="production_15" if t in TAGS else "extra_31c",
                             floor_bits=f, margin_bits=m, frozen_point=(f == 32 and m == 10), core_band=(f in CORE_F and m in CORE_M),
                             n_OAF_genes=len(gs), n_OAF_units=int((v & (U.input == t).values).sum()),
                             delta_genes_vs_frozen=len(gs) - base,
                             n_lost_vs_frozen=len({g for g in g32 if inp_of_gene[g] == t} - gs),
                             n_gained_vs_frozen=len(gs - {g for g in g32 if inp_of_gene[g] == t})))
    Gt = pd.DataFrame(rows)
    Gt.to_csv(RES / "r2_boundary_floor_margin_grid.tsv", sep="\t", index=False)
    pv = Gt.pivot_table(index="tag", columns=["floor_bits", "margin_bits"], values="n_OAF_genes")
    print(Gt.groupby("tag").n_OAF_genes.agg(["min", "max"]).to_string())
    # ---- per-gene robustness
    U["top_is_OAF"] = U.top_class == "OAF"
    anyg = set().union(*genes_at.values())
    mc = {g for g in U.gene if g.split("|")[0] == "mcor" and g.split("|")[1] in MCOR}
    mem = pd.read_csv(RES / "proteome_family_members.tsv", sep="\t").set_index("protein")
    rows = []
    for g in sorted(anyg | mc):
        u = U[U.gene == g]
        b = u.sort_values("class_OAF_bits", ascending=False).iloc[0]
        others = {"oncA_like": b.class_oncA_like_bits, "generic_FnIII": b.class_generic_FnIII_bits}
        oc = max(others, key=others.get)
        pts = [(f, m) for (f, m) in grid if g in genes_at[(f, m)]]
        p = pe.loc[g]
        core = [(f, m) for (f, m) in pts if f in CORE_F and m in CORE_M]
        frozen = g in g32
        lost_f = next((f for f in FLOORS if g not in genes_at[(f, 10)]), np.nan) if frozen else np.nan
        lost_m = next((m for m in MARGINS if g not in genes_at[(32, m)]), np.nan) if frozen else np.nan
        if frozen:
            cls = "robust" if len(core) == len(CORE_F) * len(CORE_M) else "boundary"
        else:
            cls = "outside_gained" if core else ("outside_noncore_only" if pts else "never_OAF_in_grid")
        fl = str(p.integrity_flags)
        oafu = u[u.unit_class == "OAF"]
        rows.append(dict(species=SPECIES[u.input.iloc[0]], tag=u.input.iloc[0], gene_id=str(pe.loc[g].gene_id), protein=g,
                         protein_len=int(p.length), n_units=len(u), best_OAF_unit=b.unit_id, best_OAF_bits=round(b.class_OAF_bits, 1),
                         best_other_class=oc, best_other_bits=round(others[oc], 1), margin=round(b.class_OAF_bits - others[oc], 1),
                         top_class_of_best_OAF_unit=b.top_class, frozen_family_class=p.family_class, frozen_OAF_member=frozen,
                         n_grid_points_OAF=len(pts), n_core_points_OAF=len(core),
                         grid_points_OAF=";".join(f"{f}/{m}" for f, m in sorted(pts)) if len(pts) < len(grid) else "all",
                         lowest_grid_floor_lost_at_margin10=lost_f, lowest_grid_margin_lost_at_floor32=lost_m,
                         robustness_class=cls, integrity_flags=fl,
                         fragment_lt100aa="fragment" in fl, unit_truncated="unit_truncated" in fl,
                         possible_merged_model="possible_merged_model" in fl,
                         best_OAF_unit_coverage=round(b.unit_coverage, 2),
                         named_type_call=mem.named_type_call.get(g, "NA") if frozen else "NA",
                         nearest_named_type=mem.nearest_named_type.get(g, "NA") if frozen else "NA",
                         nearest_named_type_bits=mem.nearest_named_type_bits.get(g, np.nan) if frozen else np.nan))
    M = pd.DataFrame(rows)
    M.to_csv(RES / "r2_boundary_member_robustness.tsv", sep="\t", index=False, na_rep="NA")
    print(M.groupby(["tag", "robustness_class"]).size().unstack(fill_value=0).to_string())
    # ---- lower edge: OAF units (production) with best OAF score < 40 / < 50
    V = U[U.input.isin(TAGS) & (U.unit_class == "OAF")].copy()
    V["gflags"] = V.protein.map(pe.integrity_flags)
    V["protein_len"] = V.protein.map(pe.length)
    rows = []
    for t in TAGS:
        v = V[V.input == t]
        if not len(v):
            continue
        for thr in (40, 50):
            w = v[v.class_OAF_bits < thr]
            gl = set(w.protein)
            gbest = V[V.protein.isin(gl)].groupby("protein").class_OAF_bits.max()
            rows.append(dict(row_type="species_summary", tag=t, species=SPECIES[t], threshold_bits=thr, n_OAF_units=len(v),
                             n_OAF_units_below=len(w), n_genes_with_unit_below=len(gl),
                             n_genes_all_OAF_units_below=int((gbest < thr).sum()),
                             n_OAF_genes=v.protein.nunique(),
                             n_below_fragment_lt100aa=int(w.gflags.str.contains("fragment").sum()),
                             n_below_unit_truncated=int((w.unit_coverage < 0.7).sum()),
                             n_below_possible_merged_model=int(w.gflags.str.contains("possible_merged_model").sum()),
                             n_below_possible_split_model=int(w.gflags.str.contains("possible_split_model").sum()),
                             n_below_no_flag=int((w.gflags == "none").sum())))
    for thr in (40, 50):
        w = V[V.class_OAF_bits < thr]
        rows.append(dict(row_type="all_15_proteomes", tag="all", species="all", threshold_bits=thr, n_OAF_units=len(V),
                         n_OAF_units_below=len(w), n_genes_with_unit_below=w.protein.nunique(),
                         n_genes_all_OAF_units_below=int((V[V.protein.isin(set(w.protein))].groupby("protein").class_OAF_bits.max() < thr).sum()),
                         n_OAF_genes=V.protein.nunique(),
                         n_below_fragment_lt100aa=int(w.gflags.str.contains("fragment").sum()),
                         n_below_unit_truncated=int((w.unit_coverage < 0.7).sum()),
                         n_below_possible_merged_model=int(w.gflags.str.contains("possible_merged_model").sum()),
                         n_below_possible_split_model=int(w.gflags.str.contains("possible_split_model").sum()),
                         n_below_no_flag=int((w.gflags == "none").sum())))
    for r in V[V.class_OAF_bits < 50].sort_values(["input", "class_OAF_bits"]).itertuples():
        rows.append(dict(row_type="unit_below_50", tag=r.input, species=SPECIES[r.input], unit_id=r.unit_id, gene_id=r.protein.split("|")[1],
                         protein_len=int(r.protein_len), best_OAF_bits=round(r.class_OAF_bits, 1), margin=r.margin,
                         unit_coverage=r.unit_coverage, unit_truncated=r.unit_coverage < 0.7, integrity_flags=r.gflags,
                         gene_best_OAF_bits=round(V[V.protein == r.protein].class_OAF_bits.max(), 1),
                         named_type_call=mem.named_type_call.get(r.protein, "NA"),
                         robustness_class=M.set_index("protein").robustness_class.get(r.protein, "NA")))
    L = pd.DataFrame(rows)
    L.to_csv(RES / "r2_boundary_low_scoring_members.tsv", sep="\t", index=False, na_rep="NA")
    print(L[L.row_type != "unit_below_50"].to_string())
    # ---- M. corti candidates
    nm = pd.read_csv(OUT / "node_minimax.tsv", sep="\t").set_index("rep_unit")
    cu = pd.read_csv(RES / "fn3_unit_clusters.tsv", sep="\t", usecols=["unit_id", "rep_unit"]).set_index("unit_id").rep_unit
    rows = []
    for gid in MCOR:
        u = U[(U.input == "mcor") & (U.protein.str.split("|").str[1] == gid)]
        if not len(u):
            rows.append(dict(gene_id=gid, status="undecided_by_sequence", note="no FnIII-like unit in the production classifier table"))
            continue
        p = pe.loc[u.protein.iloc[0]]
        for b in u.sort_values("class_OAF_bits", ascending=False).itertuples():
            others = {"oncA_like": b.class_oncA_like_bits, "generic_FnIII": b.class_generic_FnIII_bits}
            oc = max(others, key=others.get)
            mg = b.class_OAF_bits - others[oc]
            rep = cu.get(b.unit_id)
            top_oaf = b.top_class == "OAF"
            rows.append(dict(gene_id=gid, protein=b.protein, protein_len=int(p.length), unit_id=b.unit_id, unit_coverage=b.unit_coverage,
                             detected_by=b.detected_by, best_OAF_bits=round(b.class_OAF_bits, 1), best_OAF_ref=b.best_OAF_ref,
                             best_other_class=oc, best_other_bits=round(others[oc], 1), margin=round(mg, 1), top_class=b.top_class,
                             frozen_unit_class=b.unit_class, frozen_gene_class=p.family_class,
                             passes_floor_32=b.class_OAF_bits >= 32, passes_margin_10=bool(top_oaf and mg > 10),
                             highest_integer_floor_called_at_margin10=(math.floor(b.class_OAF_bits) if (top_oaf and mg > 10) else "never (margin <= 10 or top class not OAF)"),
                             largest_margin_called_at_its_score=(round(mg, 1) if top_oaf else "never (top class not OAF)"),
                             single_linkage_join_level_to_prototypes_bits=nm.minimax_from_prototypes_bits.get(rep, np.nan) if rep else np.nan,
                             join_level_without_htae_bridge_bits=nm.minimax_without_htae_bridge_bits.get(rep, np.nan) if rep else np.nan,
                             signal_peptide_deepsig=p.signal_peptide_deepsig, gene_integrity_flags=p.integrity_flags,
                             status="undecided_by_sequence"))
    Mc = pd.DataFrame(rows)
    Mc.to_csv(RES / "r2_boundary_mcorti_candidates.tsv", sep="\t", index=False, na_rep="NA")
    print(Mc[["gene_id", "unit_id", "best_OAF_bits", "best_other_class", "best_other_bits", "margin", "passes_floor_32", "passes_margin_10",
              "single_linkage_join_level_to_prototypes_bits", "join_level_without_htae_bridge_bits"]].to_string())


if __name__ == "__main__":
    main()
