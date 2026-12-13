#!/usr/bin/env python3
"""Round 2 (S2-03 / S2-04 / S1-14) + final integration: annotation files for the second membership freeze.

Inputs of `workflow/lib/freeze_membership.py --new-freeze freeze2 --annotation <gene files> --locus-annotation <locus
file> --require-same-sets` (final-integration team). Annotation columns never enter the set-defining columns, so the
sets and every count stay those of the module-10 unit-level rule (floor 32 bits, margin 10; not re-tuned, ruling 6).
Pure pandas, deterministic. Writes (results/integrated/gene_models/, or WPE_OUT):

  r2_fragment_flags_for_freeze.tsv   one row per frozen tsol_wbps family gene (60): fragment_flag,
                                     fragment_partner_status, fragment_partners, gene_group_id_r2,
                                     model_evidence_class_r2, protein_prediction_status_r2 (r2_model_evidence_classes.tsv)
  r2_gene_annotation_for_freeze.tsv  one row per frozen tsol_wbps family gene (60), membership change requests
                                     (membership_change_requests.tsv) decided by the final integration:
    canonical_small_antigen_r2       module-10 canonical_small_antigen, except False for a gene whose round-2 evidence
                                     class is fragment_of_gene_split_across_contigs (proven or probable fragment: the
                                     annotated protein is not the whole gene, so its single-domain architecture is not
                                     established); canonical_small_antigen_r2_basis says which.
    gene_level_model_r2, gene_level_architecture_r2, gene_level_unit_order_r2, gene_level_n_OAF_units_r2,
    gene_level_protein_status_r2     the GENE-level reading: the round-2 joined model of the gene group when one joins
                                     >= 2 units of the group and carries a FnIII unit (TsM_000085200 + TsM_000120000:
                                     GU338867 type, 5' end unresolved - NOT a protein prediction), else the round-2
                                     completed model (complete on another assembly), else the annotated model
                                     (module-10 values). The per-model module-10 columns (n_OAF_units, unit_order,
                                     architecture) are NOT changed: they describe the annotated protein and feed the
                                     unit-level rule.
    sp_gpi_topology_call_r2          not_called_fragment when the protein prediction status is
                                     fragment_no_protein_prediction, or unresolved with a transcript-proven fragment
                                     flag (the annotated protein is a part of a gene split across contigs); else
                                     annotated_model_call (the module-08 / module-09 call on the WBPS19 protein stands,
                                     with its own caveats). Module 14 reads this column through the loader.
  r2_mixed_architecture_for_freeze.tsv  one row per mixed OAF / oncA-like gene model of every tag (24; S1-14,
                                     r2_mixed_architecture_evidence.tsv): mixed_architecture_verification_r2
                                     (verified | partly | untested | contradicted), mixed_architecture_class_r2.
  r2_locus_annotation_for_freeze.tsv one row per frozen tsol_wbps locus: the gene-model team's view of the locus
                                     (intermediate/final_family_loci_status.tsv, gene_locus_links.tsv):
    gene_models_linked_r2            WBPS19 family genes linked to the locus by coordinate overlap (same strand) or by
                                     the module-10 self-map ('none' otherwise). Freeze 1's member_genes uses the
                                     module-10 self-map only and misses genes whose model does not self-map at >= 95 %
                                     identity / 80 % coverage (TsM_000120000 at L084, TsM_001003000 at L093).
    gene_model_link_source_r2        link sources (gene_locus_links.tsv link_source)
    wpe_locus_status_r2              own_row (graded as a locus without a gene model) | linked_to_family_gene_row |
                                     ORF_only_fragment_no_gene_model | no_curated_or_locus_model_and_no_family_gene |
                                     not_a_final_family_locus
    graded_as_locus_without_gene_model_r2   True for the 35 own_row loci
"""
from __future__ import annotations

import json
import sys

import pandas as pd

import gmlib as g

COLS = ["tag", "gene_id", "fragment_flag", "fragment_partner_status", "fragment_partners", "gene_group_id_r2",
        "model_evidence_class_r2", "protein_prediction_status_r2"]
GENE_COLS = ["tag", "gene_id", "canonical_small_antigen_r2", "canonical_small_antigen_r2_basis", "gene_level_model_r2",
             "gene_level_architecture_r2", "gene_level_unit_order_r2", "gene_level_n_OAF_units_r2",
             "gene_level_protein_status_r2", "sp_gpi_topology_call_r2"]
MIXED_COLS = ["tag", "gene_id", "mixed_architecture_verification_r2", "mixed_architecture_class_r2"]
LOCUS_COLS = ["tag", "locus", "gene_models_linked_r2", "gene_model_link_source_r2", "wpe_locus_status_r2",
              "graded_as_locus_without_gene_model_r2"]
FRAGMENT_CLASS = "fragment_of_gene_split_across_contigs"
VERIFY = {"verified": "verified", "partly": "partly", "untested": "untested", "contradicted": "contradicted"}


def frozen_annotation_columns():
    """annotation columns of the current freeze (VERSION): they may already be in the frozen table"""
    v = json.loads((g.ROOT / "config" / "frozen" / "VERSION").read_text())
    return set(v.get("annotation_columns", [])) | set(v.get("locus_annotation_columns", []))


def check_clash(cols, frozen_cols, what):
    clash = sorted(set(cols) & (set(frozen_cols) - frozen_annotation_columns()))
    if clash:
        raise SystemExit(f"{what}: annotation column names already exist as module-10 columns of the frozen table: {clash}")


def main():
    cls = g.read_tsv(g.OUT / "r2_model_evidence_classes.tsv", dtype=str, keep_default_na=False)
    frozen_all = g.family_union(dtype=str, keep_default_na=False)
    frozen = frozen_all[frozen_all["tag"] == "tsol_wbps"]
    genes = cls[cls["row_type"] == "gene"].copy()
    missing = sorted(set(genes["gene_id"]) - set(frozen["gene_id"]))
    if missing:
        raise SystemExit(f"gene rows not in the frozen membership (tsol_wbps): {missing}")
    not_graded = sorted(set(frozen["gene_id"]) - set(genes["gene_id"]))
    if not_graded:
        raise SystemExit(f"frozen tsol_wbps family genes without a round-2 grade: {not_graded}")
    out = genes.assign(tag="tsol_wbps").rename(columns={
        "partner_status": "fragment_partner_status", "gene_group_id": "gene_group_id_r2",
        "r2_evidence_class": "model_evidence_class_r2", "protein_prediction_status": "protein_prediction_status_r2"})
    out = out[COLS].sort_values("gene_id").reset_index(drop=True)
    check_clash(COLS[2:], frozen.columns, "r2_fragment_flags_for_freeze.tsv")
    g.write_tsv(out, g.OUT / "r2_fragment_flags_for_freeze.tsv")
    print(out["fragment_flag"].value_counts().to_string())

    # ------------------------------------------------------------------ gene-level annotation (change requests)
    FE = g.read_tsv(g.OUT / "r2_changed_model_features.tsv", dtype=str, keep_default_na=False).set_index("model_id")
    GG = g.read_tsv(g.OUT / "r2_gene_groups.tsv", dtype=str, keep_default_na=False)
    U = cls.set_index("unit_id")
    fz = frozen.set_index("gene_id")
    group_units = {r.gene_group_id: set(r.units.split(";")) for r in GG.itertuples()}
    rows = []
    for gid in sorted(frozen["gene_id"]):
        u = U.loc[gid]
        f = fz.loc[gid]
        cs = f.canonical_small_antigen
        if u.r2_evidence_class == FRAGMENT_CLASS and cs == "True":
            cs_r2, basis = "False", (f"module-10 value True on the annotated protein; set False: round-2 evidence class "
                                     f"{FRAGMENT_CLASS} (fragment_flag {u.fragment_flag}), the annotated protein is not "
                                     f"the whole gene")
        else:
            cs_r2, basis = cs, ("module-10 value (annotated protein)" if u.r2_evidence_class != FRAGMENT_CLASS
                                else "module-10 value (already False)")
        units = group_units.get(u.gene_group_id, {gid})
        group_r2 = {U.r2_model[x] for x in units if x in U.index}
        joined = sorted(m for m in FE.index if m.startswith("r2:joined:") and m in group_r2
                        and gid in FE.unit_ids[m].split(";") and len(FE.unit_ids[m].split(";")) >= 2
                        and FE.family_class[m] != "family_associated_noFnIII")
        if joined:
            m = joined[0]
            lvl = (m, FE.architecture[m], FE.unit_order[m], FE.n_OAF_units[m], FE.protein_prediction_status[m])
        elif "completed_from" in str(u.r2_model) and u.r2_model in FE.index:
            m = u.r2_model
            lvl = (m, FE.architecture[m], FE.unit_order[m], FE.n_OAF_units[m], FE.protein_prediction_status[m])
        else:
            lvl = ("annotated_protein (module-10 columns)", f.architecture, f.unit_order, f.n_OAF_units,
                   u.protein_prediction_status)
        pps = u.protein_prediction_status
        call = ("not_called_fragment" if pps == "fragment_no_protein_prediction" or
                (pps == "unresolved" and u.fragment_flag == "proven_by_transcript") else "annotated_model_call")
        rows.append(dict(tag="tsol_wbps", gene_id=gid, canonical_small_antigen_r2=cs_r2,
                         canonical_small_antigen_r2_basis=basis, gene_level_model_r2=lvl[0],
                         gene_level_architecture_r2=lvl[1], gene_level_unit_order_r2=lvl[2],
                         gene_level_n_OAF_units_r2=lvl[3], gene_level_protein_status_r2=lvl[4],
                         sp_gpi_topology_call_r2=call))
    GA = pd.DataFrame(rows, columns=GENE_COLS)
    check_clash(GENE_COLS[2:], frozen.columns, "r2_gene_annotation_for_freeze.tsv")
    g.write_tsv(GA, g.OUT / "r2_gene_annotation_for_freeze.tsv")

    # ------------------------------------------------------------------ mixed architecture (S1-14), every tag
    MX = g.read_tsv(g.OUT / "r2_mixed_architecture_evidence.tsv", dtype=str, keep_default_na=False)
    mx = pd.DataFrame(dict(tag=MX.tag, gene_id=MX.gene_id,
                           mixed_architecture_verification_r2=[next((v for k, v in VERIFY.items() if c.startswith(k)), "NA")
                                                               for c in MX.mixed_class],
                           mixed_architecture_class_r2=MX.mixed_class))
    mixed_frozen = set(zip(frozen_all.tag[frozen_all.count_class == "OAF_oncA_mixed"],
                           frozen_all.gene_id[frozen_all.count_class == "OAF_oncA_mixed"]))
    if set(zip(mx.tag, mx.gene_id)) != mixed_frozen:
        raise SystemExit(f"S1-14 models differ from the frozen mixed genes: {sorted(set(zip(mx.tag, mx.gene_id)) ^ mixed_frozen)[:10]}")
    if (mx.mixed_architecture_verification_r2 == "NA").any():
        raise SystemExit("unknown mixed_class in r2_mixed_architecture_evidence.tsv")
    check_clash(MIXED_COLS[2:], frozen_all.columns, "r2_mixed_architecture_for_freeze.tsv")
    g.write_tsv(mx[MIXED_COLS], g.OUT / "r2_mixed_architecture_for_freeze.tsv", sort=["tag", "gene_id"])

    # ------------------------------------------------------------------ loci of tsol_wbps
    sys.path.insert(0, str(g.ROOT / "workflow" / "lib"))
    import family_membership as fm
    LO = fm.loci("tsol_wbps", include_supplement=True)
    ST = g.read_tsv(g.OUT / "intermediate/final_family_loci_status.tsv", dtype=str, keep_default_na=False).set_index("locus")
    GL = g.read_tsv(g.OUT / "intermediate/gene_locus_links.tsv", dtype=str, keep_default_na=False)
    lk = GL.groupby("locus").agg(genes=("gene_id", lambda x: ";".join(sorted(set(x)))),
                                 src=("link_source", lambda x: ";".join(sorted(set(";".join(x).split(";"))))))
    lrows = []
    for lc in sorted(LO.locus):
        st = ST.status[lc] if lc in ST.index else "not_a_final_family_locus"
        lrows.append(dict(tag="tsol_wbps", locus=lc, gene_models_linked_r2=lk.genes.get(lc, "none"),
                          gene_model_link_source_r2=lk.src.get(lc, "none"), wpe_locus_status_r2=st,
                          graded_as_locus_without_gene_model_r2=str(st == "own_row")))
    LA = pd.DataFrame(lrows, columns=LOCUS_COLS)
    check_clash(LOCUS_COLS[2:], LO.columns, "r2_locus_annotation_for_freeze.tsv")
    g.write_tsv(LA, g.OUT / "r2_locus_annotation_for_freeze.tsv")
    print(f"gene annotation: canonical_small_antigen_r2 False for {int(((GA.canonical_small_antigen_r2 == 'False') & (frozen.set_index('gene_id').canonical_small_antigen.reindex(GA.gene_id).values == 'True')).sum())} "
          f"module-10 canonical genes; sp_gpi_topology_call_r2 not_called_fragment: {int((GA.sp_gpi_topology_call_r2 == 'not_called_fragment').sum())}; "
          f"mixed rows {len(mx)}; locus rows {len(LA)} (graded own_row {int((LA.graded_as_locus_without_gene_model_r2 == 'True').sum())})")


if __name__ == "__main__":
    main()
