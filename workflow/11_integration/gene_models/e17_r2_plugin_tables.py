#!/usr/bin/env python3
"""Final integration (freeze 2): the module-11 PLUG-IN tables carry the round-2 gene-model selection.

Why: module 11 step 04 (workflow/11_integration/intlib.load_model_overrides) reads model_selection.tsv,
model_integrity.tsv, model_features_all.tsv, intermediate/models_all.tsv and family_member_table.tsv and refuses to
run when they name different selected models for a unit. e03 / e05 / e04 / e02 write the ROUND-1 selection; since
round 2 (S2-03) the member table (e08) carries the round-2 model of 7 units (the L084 hybrid and the read-corrected
TsM_000501100 model withdrawn; TsM_000085200 / TsM_000120000 joined gene with TsM_000120000 a 3' fragment;
TsM_000819700, TsM_001033600, TsM_001089500 completed from tsol_mex; L119 a 5' fragment). This step makes the four
plug-in tables agree with the member table, r2_model_evidence_classes.tsv, r2_gene_groups.tsv and
r2_withdrawn_models.tsv. It is the LAST step of run_all.sh (after e09).

What it writes (results/integrated/gene_models/, or WPE_OUT):
  intermediate/round1__model_selection.tsv, round1__model_integrity.tsv, round1__model_features_all.tsv,
  round1__intermediate__models_all.tsv  byte copies of the round-1 tables as e02-e05 wrote them in this run (scripts of
                                         this directory read them through gmlib.read_round1()).
  model_selection.tsv / model_integrity.tsv   one row per unit (95); the 7 changed units take the member-table values
                                         (model id, source, round-2 evidence class, support, review, unresolved, protein
                                         length, integrity re-applied to the round-2 model: e08.r2_model_columns);
                                         new last column plugin_round = round1_rule | round2_evidence_grading.
  model_features_all.tsv                 round-1 rows + one row per round-2 model (r2_changed_model_features.tsv). For a
                                         model that is not presentable as a protein prediction (fragment / unresolved)
                                         every signal-peptide / TM / GPI / topology cell is the member-table marker
                                         (not_called_fragment | not_presented_unresolved) and prediction_wording is the
                                         member-table secretion_prediction; raw tool output stays in
                                         r2_changed_model_features.tsv. plugin_round as above.
  intermediate/models_all.tsv            round-1 rows + one row per round-2 model (intermediate/r2_model_catalogue.tsv:
                                         protein, exons, contigs, ORF flags); plugin_round as above.
Checks (exit 1): every unit's selected model is the same in the four tables and the member table; no withdrawn model
(r2_withdrawn_models.tsv) is selected; every selected model has a features row and a protein; the selected model of a
unit equals r2_model_evidence_classes.tsv r2_model; the units of each round-2 joined model are in one gene group of
r2_gene_groups.tsv; TsM_000120000 carries no signal-peptide / GPI / topology call. Pure pandas; deterministic;
running it twice gives identical bytes (it always starts from the round-1 copies).
"""
from __future__ import annotations

import shutil
import sys

import pandas as pd

import gmlib as G

ROUND1, ROUND2 = "round1_rule", "round2_evidence_grading"
MASK = {"fragment_no_protein_prediction": "not_called_fragment", "unresolved": "not_presented_unresolved"}
CALL_COLS = ["sp_deepsig", "sp_deepsig_end", "sp_tmbed", "sp_call", "n_tm", "tm_segments", "predgpi_score", "gpi_call",
             "topology_class", "topology_class_uniform"]


def keep_round1_copies():
    """byte copies of the round-1 tables (only when the table on disk is still the round-1 version)"""
    for name in G.PLUGIN_TABLES:
        p = G.OUT / name
        with open(p) as fh:
            head = fh.readline().rstrip("\n").split("\t")
        if G.PLUGIN_COL not in head:
            c = G.round1_copy(name)
            c.parent.mkdir(parents=True, exist_ok=True)
            shutil.copyfile(p, c)


def main():
    keep_round1_copies()
    kw = dict(dtype=str, keep_default_na=False)
    S = G.read_round1("model_selection.tsv", **kw)
    I = G.read_round1("model_integrity.tsv", **kw)
    F = G.read_round1("model_features_all.tsv", **kw)
    MA = G.read_round1("intermediate/models_all.tsv", **kw)
    T = G.read_tsv(G.OUT / "family_member_table.tsv", **kw)
    U = G.read_tsv(G.OUT / "r2_model_evidence_classes.tsv", **kw).set_index("unit_id")
    FE = G.read_tsv(G.OUT / "r2_changed_model_features.tsv", **kw).set_index("model_id")
    CAT = G.read_tsv(G.OUT / "intermediate/r2_model_catalogue.tsv", **kw).set_index("model_id")
    W = G.read_tsv(G.OUT / "r2_withdrawn_models.tsv", **kw)
    GG = G.read_tsv(G.OUT / "r2_gene_groups.tsv", **kw)
    T["_unit"] = [g if rt == "gene" else l for rt, g, l in zip(T.row_type, T.gene_id, T.module10_loci)]
    Ti = T.set_index("_unit")

    problems = []
    # ------------------------------------------------------------------ model_selection.tsv
    S["plugin_round"] = ROUND1
    I["plugin_round"] = ROUND1
    Ii = I.set_index("unit_id")
    changed = []
    for k, r in S.iterrows():
        u = r.unit_id
        t = Ti.loc[u]
        if t.model_selected == r.model_selected:
            continue
        m = t.model_selected
        if m not in CAT.index:
            problems.append(f"{u}: member-table model {m} is neither the round-1 selection nor a round-2 model")
            continue
        c = CAT.loc[m]
        changed.append(u)
        old = r.model_selected
        wd = W[W.model_id == old]
        why = (f"withdrawn in round 2 (r2_withdrawn_models.tsv): {wd.reason.iloc[0][:160]}" if len(wd)
               else f"superseded in round 2 ({U.model_withdrawn[u]})")
        upd = dict(model_selected=m, model_selected_source=t.model_selected_source,
                   model_evidence_class=t.model_evidence_class, model_support_strength=t.model_support_strength,
                   model_evidence_sources=t.model_evidence_sources, needs_manual_review=t.needs_manual_review,
                   manual_review_reasons=t.manual_review_reasons, model_unresolved=t.model_unresolved,
                   n_introns=t.n_introns, n_introns_supported=t.n_introns_supported,
                   n_introns_supported_marginal=t.n_introns_supported_marginal,
                   n_introns_contradicted=t.n_introns_contradicted, n_introns_no_evidence="NA",
                   protein_length_selected=c.protein_length, complete_orf=c.complete_orf,
                   selection_reason=(f"round 2 (S2-03; r2_model_evidence_classes.tsv): {c.status}, protein "
                                     f"{c.protein_prediction_status}, evidence class {U.r2_evidence_class[u]}, fragment "
                                     f"flag {U.fragment_flag[u]}; round-1 selection {old} {why}"),
                   changed_vs_round0="yes", model_changed_vs_round0="yes",
                   start_vs_reads="NA (round-2 model)", stop_vs_reads="NA (round-2 model)", utr_junctions_3p="NA",
                   junctions_inside_coding_exons="NA", n_read_conflicts="NA",
                   introns_of_selected_model="NA (round-2 model; exons in intermediate/r2_model_catalogue.tsv)",
                   alternatives=f"round1:{old}", cds_exons=c.exons, plugin_round=ROUND2)
        for col, v in upd.items():
            if col in S.columns:
                S.at[k, col] = v
        # ------------------------------------------------------------------ model_integrity.tsv
        ii = I.index[I.unit_id == u][0]
        iupd = dict(model_selected=m, model_evidence_class=t.model_evidence_class, protein_length=c.protein_length,
                    start_codon="NA (round-2 model)", has_start_met=c.starts_with_met, has_stop_codon=c.stop_codon_found,
                    internal_stop_codons="NA", cds_length_multiple_of_3="NA", complete_orf=c.complete_orf,
                    unit_classes_in_selected_protein=FE.unit_order.get(m, "NA") if m in FE.index else "NA",
                    fn3_units_selected_protein=FE.fn3_units.get(m, "NA") if m in FE.index else "NA",
                    defining_unit_present="NA", defining_unit_truncated="NA",
                    family_class_of_selected_protein_rederived=FE.family_class.get(m, "NA") if m in FE.index else "NA",
                    cds_within_100bp_of_contig_end="NA", contig_edge_partial=str("contig_edge_partial" in t.integrity_fail_reasons),
                    integrity_flags_rederived="NA", model_unresolved_by_RNA="NA (round-2 model)",
                    integrity_pass=t.integrity_pass, integrity_fail_reasons=("" if t.integrity_fail_reasons == "NA"
                                                                              else t.integrity_fail_reasons),
                    plugin_round=ROUND2)
        for col, v in iupd.items():
            if col in I.columns:
                I.at[ii, col] = v

    # ------------------------------------------------------------------ model_features_all.tsv + models_all.tsv
    F["plugin_round"] = ROUND1
    MA["plugin_round"] = ROUND1
    pres = {}
    for _, t in T.iterrows():
        pres[t.model_selected] = t
    frows, mrows = [], []
    for m, f in FE.iterrows():
        d = {c: "NA" for c in F.columns}
        d.update({c: f[c] for c in F.columns if c in FE.columns})
        d["model_id"] = m
        d["protein_length"] = f.sequence_length
        d["topology_class_uniform"] = f.topology_class
        d["integrity_flags_module10_rule"] = "NA"
        if f.presentable_as_prediction != "yes":
            mk = MASK.get(f.protein_prediction_status, "not_presented_unresolved")
            for col in CALL_COLS:
                d[col] = mk
            d["prediction_wording"] = (pres[m].secretion_prediction if m in pres
                                       else ("not_called_fragment: signal peptide and C-terminal anchor not called "
                                             "(fragment; not a protein prediction)" if mk == "not_called_fragment"
                                             else "not presented as a protein prediction (round-2 gene model unresolved)"))
        d["plugin_round"] = ROUND2
        frows.append(d)
        c = CAT.loc[m]
        e = {col: "NA" for col in MA.columns}
        e.update(model_id=m, model_source="round2_" + str(c.status), unit_hint=c.unit_ids, contig=c.contigs,
                 cds_exons=c.exons, n_exons=c.n_exons, cds_len=c.cds_length, has_start_met=c.starts_with_met,
                 has_stop=c.stop_codon_found, protein=c.protein, protein_length=c.protein_length, plugin_round=ROUND2)
        mrows.append(e)
    F2 = pd.concat([F, pd.DataFrame(frows, columns=F.columns)], ignore_index=True)
    MA2 = pd.concat([MA, pd.DataFrame(mrows, columns=MA.columns)], ignore_index=True)
    if F2.model_id.duplicated().any() or MA2.model_id.duplicated().any():
        problems.append("a round-2 model id is already a round-1 model id")

    # ------------------------------------------------------------------ checks
    Si, Ij = S.set_index("unit_id"), I.set_index("unit_id")
    Fi, MAi = F2.set_index("model_id"), MA2.set_index("model_id")
    withdrawn = set(W.model_id)
    for u in Si.index:
        m = Si.model_selected[u]
        if not (m == Ij.model_selected[u] == Ti.model_selected[u] == U.r2_model[u]):
            problems.append(f"{u}: selected model differs between plug-in tables / member table / r2_model")
        if m in withdrawn:
            problems.append(f"{u}: withdrawn model {m} selected")
        if m not in Fi.index or m not in MAi.index:
            problems.append(f"{u}: no features row / protein for {m}")
        if Si.protein_length_selected[u] != Fi.protein_length[m]:
            problems.append(f"{u}: protein length differs between selection and features")
        if Ij.integrity_pass[u] != Ti.integrity_pass[u]:
            problems.append(f"{u}: integrity_pass differs from the member table")
    groups = [set(x.split(";")) for x in GG.units]
    for m in Si.model_selected.unique():
        if m.startswith("r2:joined:"):
            us = set(CAT.unit_ids[m].split(";"))
            if not any(us <= g for g in groups):
                problems.append(f"joined model {m}: units {sorted(us)} not in one gene group")
    f120 = Fi.loc[Si.model_selected["TsM_000120000"]]
    if any(f120[c] != "not_called_fragment" for c in ("sp_call", "gpi_call", "topology_class", "n_tm")):
        problems.append("TsM_000120000 carries a signal-peptide / GPI / topology call")
    if "restored" in " ".join(S.selection_reason) + " ".join(S.manual_review_reasons):
        problems.append("'restored' in a plug-in table")
    if problems:
        print("e17_r2_plugin_tables: FAILED\n  " + "\n  ".join(problems), file=sys.stderr)
        sys.exit(1)
    G.write_tsv(S, "model_selection.tsv")
    G.write_tsv(I, "model_integrity.tsv")
    G.write_tsv(F2, "model_features_all.tsv")
    G.write_tsv(MA2, "intermediate/models_all.tsv")
    print(f"plug-in tables: {len(changed)} units take the round-2 model ({', '.join(changed)}); "
          f"{len(frows)} round-2 models added to the features / models tables")


if __name__ == "__main__":
    main()
