#!/usr/bin/env python3
"""R1 phase 2: locus-level deliverables under the FINAL (frozen) rule + nearest named type labels.

Needs 20-27 run (reads classifier outputs; runs no search).  Run after 25_ and 26_:
    nice -n 10 python3 -I workflow/10_antigen_family/28_locus_tables_r1.py

(c) nearest named type: for every OAF unit (proteomes and genome loci) the named OAF type (18K, 16K, 45W_d1,
    45W_d2, Tso31_d1, Tso31_d2, EG95, oncB) of the best-scoring cDNA-derived prototype unit (UniProt anchors),
    taken from the stored unit-vs-reference phmmer hits (fixed Z; same-species and identical hits INCLUDED so
    that e.g. the TSOL18 gene is labelled 18K); named_type_call = that type if its score >= named_type_min_bits
    and > named_type_margin_bits above the second-best named type, else divergent_unnamed
    (r1_named_type_label.tsv).  Gene / locus label = label of its OAF unit with the highest prototype score.
    These are SIMILARITY LABELS, not clades (clade-based names: round 2, R1-21).
    Columns nearest_named_type, nearest_named_type_bits, second_named_type, second_named_type_bits,
    named_type_call are added (idempotently) to proteome_family_members.tsv, proteome_oncA_like.tsv,
    family_union_genes.tsv and locus_membership_r1.tsv; unit level: oaf_unit_named_types.tsv.
(a) family_copy_number.tsv REGENERATED (same file name) + family_copy_number_old_vs_new.tsv.
(b) family_loci.tsv: all round-0 rows/columns kept, *_r1 columns added; family_loci_r1_additions.tsv
    (final-OAF loci that are not rows of family_loci.tsv) and family_loci_r1_not_OAF.tsv.
Completeness of a genome locus: round-0 curated completeness (data/antigen_family/curation/tsol_models.tsv) for
T. solium loci that were curated in round 0; for every other locus the round-0 automated rule of
15_compile_tables.py applied to all_loci.tsv fields: ORF_fragment (orf_only) / complete_alignment (miniprot,
qcov >= 0.8, no frameshift, no internal stop, stop codon present, not at a contig edge) / partial_contig_edge /
disrupted (frameshift or stop) / incomplete_alignment.  Column completeness_source says which.
"""
import importlib.util, math, os
from pathlib import Path
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
R1 = Path(os.environ.get("R1_WORKDIR", ROOT / "data/antigen_family/r1"))
RESDIR = Path(os.environ.get("R1_RESULTS", ROOT / "results/antigen_family"))
RES = RESDIR
OLD = ROOT / "data/antigen_family/round0_snapshot/results_antigen_family"
spec = importlib.util.spec_from_file_location("r1c", ROOT / "workflow/10_antigen_family/22_classify_units.py")
C = importlib.util.module_from_spec(spec); spec.loader.exec_module(C)
CL = R1 / "classify"
OAF_TYPES = ["18K", "16K", "45W_d1", "45W_d2", "Tso31_d1", "Tso31_d2", "EG95", "oncB"]
PROTEOMES = ["tsol_wbps", "tsol_gb", "tsag", "tasi", "tmul", "htae", "emul", "egra", "hmic", "mcor",
             "sman", "smed", "mlig", "hsap", "sscr"]
ASSEMBLIES = ["tsol_wbps", "tsol_mex", "tsol_hua", "tsol_pun", "tsag", "tasi", "tmul", "htae", "emul", "egra",
              "hmic", "mcor", "ssol"]
SPECIES = {"tsol_wbps": "Taenia solium", "tsol_mex": "Taenia solium", "tsol_hua": "Taenia solium", "tsol_pun": "Taenia solium",
           "tsag": "Taenia saginata", "tasi": "Taenia asiatica", "tmul": "Taenia multiceps", "htae": "Hydatigera taeniaeformis",
           "emul": "Echinococcus multilocularis", "egra": "Echinococcus granulosus", "hmic": "Hymenolepis microstoma",
           "mcor": "Mesocestoides corti", "ssol": "Schistocephalus solidus"}
PROT_TAG = {"tsol_wbps": "tsol_wbps", "tsol_mex": "tsol_gb", "tsag": "tsag", "tasi": "tasi", "tmul": "tmul", "htae": "htae",
            "emul": "emul", "egra": "egra", "hmic": "hmic", "mcor": "mcor"}
OAF_CLASSES = ["OAF_member", "OAF_oncA_mixed"]
ONCA_CLASSES = ["oncA_like", "OAF_oncA_mixed"]
NAMED_COLS = ["nearest_named_type", "nearest_named_type_bits", "second_named_type", "second_named_type_bits", "named_type_call"]
OLD2NEW = {"ALL": ["OAF_all"], "OAF18": ["OAF_named_18K"], "OAF16": ["OAF_named_16K"],
           "OAF45W": ["OAF_named_45W_d1", "OAF_named_45W_d2"], "OAF31": ["OAF_named_Tso31_d1", "OAF_named_Tso31_d2"],
           "OAF95": ["OAF_named_EG95"], "OAFhtB": ["OAF_named_oncB"], "divergent": ["OAF_divergent_unnamed"]}


def params():
    p = pd.read_csv(ROOT / "workflow/10_antigen_family/r1_named_type_label.tsv", sep="\t")
    return dict(zip(p.name, p.value))


# ------------------------------------------------------------------ (c) named types
def named_types(Pn, R):
    cat = pd.read_csv(RES / "fn3_units.tsv", sep="\t")
    named = cat[(cat.source == "reference_uniprot") & cat.named_type.isin(OAF_TYPES)]
    ntype = dict(zip(named.unit_id, named.named_type))
    # threshold check against the measured inter-type join levels
    B = pd.read_csv(RES / "fn3_type_bottlenecks.tsv", sep="\t")
    B = B[B.type_a.isin(OAF_TYPES) & B.type_b.isin(OAF_TYPES)]
    need = math.floor(B.bottleneck_bits.astype(float).max()) + 1  # strictly above the highest inter-type join level
    if int(float(Pn["named_type_min_bits"])) != need:
        raise SystemExit(f"named_type_min_bits must be {need} (smallest integer > max inter-type bottleneck)")
    tmin, marg = float(Pn["named_type_min_bits"]), float(Pn["named_type_margin_bits"])
    rows = []
    for pre in PROTEOMES + [f"loci_{t}" for t in ASSEMBLIES]:
        U = pd.read_csv(CL / f"{pre}.units.tsv", sep="\t")
        U = U[U.unit_class == "OAF"]
        if not len(U):
            continue
        h = C.phmmer_units(None, None, CL / f"{pre}.work/units_vs_ref.tbl", "1", R)
        h = h[h.ref_unit.isin(ntype) & h.unit_id.isin(U.unit_id)].copy()
        h["named_type"] = h.ref_unit.map(ntype)
        h = h.sort_values(["unit_id", "named_type", "bits", "ref_unit"], ascending=[True, True, False, True], kind="mergesort") \
             .drop_duplicates(["unit_id", "named_type"])
        best = {u: g.sort_values(["bits", "named_type"], ascending=[False, True], kind="mergesort") for u, g in h.groupby("unit_id")}
        for u in U.itertuples():
            g = best.get(u.unit_id)
            if g is None or not len(g):
                t1, b1, t2, b2, ref = "none", 0.0, "none", 0.0, "NA"
            else:
                t1, b1, ref = g.iloc[0].named_type, g.iloc[0].bits, g.iloc[0].ref_unit
                t2, b2 = (g.iloc[1].named_type, g.iloc[1].bits) if len(g) > 1 else ("none", 0.0)
            call = t1 if (b1 >= tmin and b1 - b2 > marg) else "divergent_unnamed"
            rows.append(dict(input=pre, protein=u.protein, unit_id=u.unit_id, unit_start=u.unit_start, unit_end=u.unit_end,
                             nearest_named_type=t1, nearest_named_type_bits=b1, nearest_named_prototype_unit=ref,
                             second_named_type=t2, second_named_type_bits=b2, named_type_call=call))
    N = pd.DataFrame(rows)
    N.to_csv(RES / "oaf_unit_named_types.tsv", sep="\t", index=False, na_rep="NA")
    G = N.sort_values(["protein", "nearest_named_type_bits", "unit_start"], ascending=[True, False, True], kind="mergesort") \
         .drop_duplicates("protein").set_index("protein")[NAMED_COLS]
    return N, G


def add_named(path, G, key="protein"):
    T = pd.read_csv(path, sep="\t")
    T = T.drop(columns=[c for c in NAMED_COLS if c in T.columns])
    T = T.join(G, on=key)
    T["named_type_call"] = T.named_type_call.fillna("NA")
    T.to_csv(path, sep="\t", index=False, na_rep="NA")
    return T


# ------------------------------------------------------------------ completeness
def completeness(L):
    cur = pd.read_csv(ROOT / "data/antigen_family/curation/tsol_models.tsv", sep="\t").set_index("locus")
    comp, src = [], []
    for r in L.itertuples():
        if r.locus in cur.index:
            c = cur.loc[r.locus, "completeness"]
            comp.append("complete" if c == "complete" else c); src.append("curated_round0")
            continue
        if r.source == "orf_only":
            comp.append("ORF_fragment")
        else:
            intact = r.qcov >= 0.8 and r.frameshift == 0 and r.stopcodon == 0 and bool(r.has_stop) and not r.contig_edge
            comp.append("complete_alignment" if intact else "partial_contig_edge" if r.contig_edge else
                        "disrupted" if (r.frameshift > 0 or r.stopcodon > 0) else "incomplete_alignment")
        src.append("derived_round0_automated_rule")
    return comp, src


def gene_group_masks(P):
    oaf = P.family_class.isin(OAF_CLASSES)
    m = {"OAF_all": oaf,
         "OAF_canonical_small_antigen": P.canonical_small_antigen.astype(str).eq("True"),
         "OAF_with_generic_or_mixed": oaf & ((P.n_generic_units.fillna(0) > 0) | (P.family_class == "OAF_oncA_mixed")),
         "oncA_like": P.family_class.isin(ONCA_CLASSES),
         "family_associated_noFnIII": P.family_class == "family_associated_noFnIII"}
    for t in OAF_TYPES:
        m[f"OAF_named_{t}"] = oaf & (P.named_type_call == t)
    m["OAF_divergent_unnamed"] = oaf & (P.named_type_call == "divergent_unnamed")
    return m


def main():
    R = C.rule(); Pn = params()
    N, G = named_types(Pn, R)
    for f in ["proteome_family_members.tsv", "proteome_oncA_like.tsv", "family_union_genes.tsv"]:
        add_named(RES / f, G)
    LM = pd.read_csv(RES / "locus_membership_r1.tsv", sep="\t")
    LM = LM.drop(columns=[c for c in NAMED_COLS if c in LM.columns]).join(G, on="locus")
    LM["named_type_call"] = LM.named_type_call.fillna("NA")
    LM.to_csv(RES / "locus_membership_r1.tsv", sep="\t", index=False, na_rep="NA")
    # ---- (a) copy number
    L = pd.read_csv(ROOT / "data/antigen_family/loci/all_loci.tsv", sep="\t")
    L["completeness"], L["completeness_source"] = completeness(L)
    L = L.merge(LM[["locus", "family_class", "canonical_small_antigen", "n_generic_units", "architecture", "unit_order",
                    "named_type_call", "nearest_named_type", "nearest_named_type_bits"]], on="locus", how="left")
    Pall = pd.concat([pd.read_csv(CL / f"{t}.proteins.tsv", sep="\t") for t in PROT_TAG.values()]).set_index("protein")
    Pall = Pall.join(G)
    Pall["named_type_call"] = Pall.named_type_call.fillna("NA")
    rows = []
    for tag in ASSEMBLIES:
        sub = L[L.tag == tag]
        lm = gene_group_masks(sub)
        pt = PROT_TAG.get(tag)
        P = Pall[Pall.tag == pt] if pt else None
        pm = gene_group_masks(P) if pt else None
        for grp in lm:
            s2 = sub[lm[grp].values]
            mini = s2[s2.source == "miniprot"]
            rows.append(dict(species=SPECIES[tag], assembly_tag=tag, group=grp, annotation_proteome=pt or "none",
                             annotation_genes=int(pm[grp].sum()) if pt else "NA",
                             genome_loci_total=len(mini),
                             genome_loci_complete=int(mini.completeness.isin(["complete", "complete_alignment"]).sum()),
                             genome_loci_partial_contig_edge=int((mini.completeness == "partial_contig_edge").sum()),
                             genome_loci_disrupted=int((mini.completeness == "disrupted").sum()),
                             genome_loci_incomplete_alignment=int((mini.completeness == "incomplete_alignment").sum()),
                             genome_orf_only_fragments=int((s2.source == "orf_only").sum()),
                             n_loci_completeness_curated_round0=int((s2.completeness_source == "curated_round0").sum()),
                             n_loci_completeness_derived=int((s2.completeness_source != "curated_round0").sum())))
    CN = pd.DataFrame(rows)
    ann_pos = ~CN.annotation_genes.astype(str).isin(["0", "NA"])
    CN = CN[~CN.group.str.startswith("OAF_named_") | (CN.genome_loci_total + CN.genome_orf_only_fragments > 0) | ann_pos]
    CN.to_csv(RES / "family_copy_number.tsv", sep="\t", index=False, na_rep="NA")
    old = pd.read_csv(OLD / "family_copy_number.tsv", sep="\t")
    full = pd.DataFrame(rows).set_index(["assembly_tag", "group"])
    comp = []
    for r in old.itertuples():
        grps = OLD2NEW.get(r.subfamily, [])
        new = full.loc[[(r.assembly_tag, g) for g in grps if (r.assembly_tag, g) in full.index]]
        ann = new.annotation_genes.replace("NA", np.nan).astype(float)
        comp.append(dict(species=r.species, assembly_tag=r.assembly_tag, round0_subfamily=r.subfamily,
                         final_groups="+".join(grps) or "NA",
                         round0_annotation_core_members=r.annotation_core_members,
                         final_annotation_genes=int(ann.sum()) if ann.notna().any() else "NA",
                         round0_genome_core_loci_total=r.genome_core_loci_total, final_genome_loci_total=int(new.genome_loci_total.sum()),
                         round0_genome_core_loci_complete=r.genome_core_loci_complete, final_genome_loci_complete=int(new.genome_loci_complete.sum()),
                         round0_partial_contig_edge=r.genome_core_loci_partial_contig_edge, final_partial_contig_edge=int(new.genome_loci_partial_contig_edge.sum()),
                         round0_disrupted=r.genome_core_loci_disrupted, final_disrupted=int(new.genome_loci_disrupted.sum()),
                         round0_incomplete_alignment=r.genome_core_loci_incomplete_alignment, final_incomplete_alignment=int(new.genome_loci_incomplete_alignment.sum()),
                         round0_orf_only_fragments=r.genome_orf_only_fragments, final_orf_only_fragments=int(new.genome_orf_only_fragments.sum()),
                         note="round-0 subfamily = best core seed >= 100 bits (whole protein); final = named_type_call of the best OAF unit "
                              "(>= %s bits, margin > %s); not one-to-one" % (Pn["named_type_min_bits"], Pn["named_type_margin_bits"])
                         if r.subfamily != "ALL" else "round-0 core OAF vs final OAF_all (OAF_member + OAF_oncA_mixed)"))
    pd.DataFrame(comp).to_csv(RES / "family_copy_number_old_vs_new.tsv", sep="\t", index=False, na_rep="NA")
    print(CN[CN.group.isin(["OAF_all", "OAF_canonical_small_antigen", "oncA_like", "family_associated_noFnIII"])]
          .pivot(index="assembly_tag", columns="group", values="genome_loci_total").reindex(ASSEMBLIES).to_string())
    # ---- (b) family_loci.tsv
    # read as text so that every round-0 column is written back byte-identical (empty cells stay empty)
    FL = pd.read_csv(RES / "family_loci.tsv", sep="\t", dtype=str, keep_default_na=False)
    r1cols = ["family_class_r1", "architecture_r1", "canonical_small_antigen_r1", "unit_order_r1", "nearest_named_type_r1",
              "nearest_named_type_bits_r1", "named_type_call_r1", "in_final_OAF_set", "in_final_oncA_like_set"]
    FL = FL.drop(columns=[c for c in r1cols if c in FL.columns])
    lm = LM.set_index("locus")
    FL["family_class_r1"] = FL.locus.map(lm.family_class).fillna("none")
    FL["architecture_r1"] = FL.locus.map(lm.architecture).fillna("NA")
    FL["canonical_small_antigen_r1"] = FL.locus.map(lm.canonical_small_antigen).fillna("NA")
    FL["unit_order_r1"] = FL.locus.map(lm.unit_order).fillna("NA")
    FL["nearest_named_type_r1"] = FL.locus.map(lm.nearest_named_type).fillna("NA")
    FL["nearest_named_type_bits_r1"] = FL.locus.map(lm.nearest_named_type_bits).map(lambda v: "NA" if pd.isna(v) else f"{v:g}")
    FL["named_type_call_r1"] = FL.locus.map(lm.named_type_call).fillna("NA")
    FL["in_final_OAF_set"] = FL.family_class_r1.isin(OAF_CLASSES)
    FL["in_final_oncA_like_set"] = FL.family_class_r1.isin(ONCA_CLASSES)
    FL["canonical_small_antigen_r1"] = FL.canonical_small_antigen_r1.astype(str)
    FL.to_csv(RES / "family_loci.tsv", sep="\t", index=False)
    notoaf = FL[~FL.in_final_OAF_set]
    notoaf[["assembly_tag", "locus", "source", "contig", "start", "end", "strand", "subfamily", "completeness", "protein_length",
            "family_class_r1", "architecture_r1", "unit_order_r1"]] \
        .to_csv(RES / "family_loci_r1_not_OAF.tsv", sep="\t", index=False, na_rep="NA")
    fin = L[L.family_class.isin(OAF_CLASSES) & ~L.locus.isin(FL.locus)]
    fin[["tag", "locus", "source", "contig", "contig_len", "start", "end", "strand", "n_exons", "exons", "best_query", "qcov",
         "contig_edge", "class", "completeness", "completeness_source", "family_class", "architecture", "unit_order",
         "canonical_small_antigen", "named_type_call", "nearest_named_type", "nearest_named_type_bits"]] \
        .rename(columns={"class": "round0_class"}).to_csv(RES / "family_loci_r1_additions.tsv", sep="\t", index=False, na_rep="NA")
    print("family_loci rows:", len(FL), "no longer OAF:", len(notoaf))
    print(notoaf.groupby(["assembly_tag", "family_class_r1"]).size().unstack(fill_value=0).to_string())
    print("final-OAF loci not in family_loci:", fin.groupby("tag").size().reindex(ASSEMBLIES).fillna(0).astype(int).to_dict())
    print(fin.groupby(["tag", "round0_class" if "round0_class" in fin else "class"]).size().to_string())
    # named type breakdown per proteome
    Pm = Pall[Pall.family_class.isin(OAF_CLASSES)]
    print(Pm.groupby(["tag", "named_type_call"]).size().unstack(fill_value=0).to_string())


if __name__ == "__main__":
    main()
