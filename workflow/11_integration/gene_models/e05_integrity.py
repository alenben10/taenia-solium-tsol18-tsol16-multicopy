#!/usr/bin/env python3
"""E4: model-integrity criterion per family / oncA-like / family-associated gene or locus (selected model;
R1-34, R2-10).

integrity_pass = all of: complete ORF (ATG start, stop codon, no internal stop, CDS length a multiple of 3);
no frameshift / in-frame stop in module 10's homology alignment at the locus (family_loci.tsv frameshifts,
stop_codons_in_alignment; all_loci.tsv frameshift, stopcodon); the defining FnIII unit of its family class present
in the selected protein under the frozen unit rule (OAF unit for OAF_member, oncA unit for oncA_like, both for
OAF_oncA_mixed; family_associated_noFnIII has none by definition) and not truncated (module-10 flag
unit_truncated on the re-derived units); not a contig-edge partial (module-10 contig_edge flag of the locus, or
the CDS within 100 bp of a contig end with an incomplete ORF); not a probable pseudogene (module-10
pseudogene_flag / completeness = disrupted).
Writes model_integrity.tsv and named_integrity_checks.tsv.
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
import gmlib as G  # noqa: E402

DEFINING = {"OAF_member": {"OAF"}, "oncA_like": {"oncA_like"}, "OAF_oncA_mixed": {"OAF", "oncA_like"},
            "family_associated_noFnIII": set()}
NAMED = ["TsM_000308000", "TsM_000794200", "TsM_000819700", "TsM_001089500", "TsM_000235800", "TsM_000501100"]


def unit_classes(units_str):
    """'A/1-95:OAF;...' style strings of the classifier -> list of (class, truncated?)"""
    return str(units_str)


def main():
    S = G.read_tsv(G.OUT / "model_selection.tsv")
    F = G.read_tsv(G.OUT / "model_features_all.tsv").set_index("model_id")
    MA = G.read_tsv(G.OUT / "intermediate/models_all.tsv").set_index("model_id")
    FL = G.read_tsv(G.AF / "family_loci.tsv")
    FL = FL[FL.assembly_tag == "tsol_wbps"].set_index("locus")
    AL = G.read_tsv(G.ROOT / "data/antigen_family/loci/all_loci.tsv")
    AL = AL[AL.tag == "tsol_wbps"].set_index("locus")
    LM = G.read_tsv(G.AF / "locus_membership_r1.tsv")
    LM = LM[LM.tag == "tsol_wbps"].set_index("locus")
    SUP = G.read_tsv(G.AF / "locus_membership_r1_supplement.tsv")
    SUP = SUP[SUP.tag == "tsol_wbps"].set_index("locus")
    FU = G.read_tsv(G.AF / "family_union_genes.tsv")
    FU = FU[FU.tag == "tsol_wbps"].set_index("gene_id")
    genome = G.Genome()
    RULE = dict(pd.read_csv(G.MOD10 / "r1_family_rule.tsv", sep="\t").iloc[:, :2].values)
    # classifier unit table of the tool run (for truncation per unit class)
    prov = pd.read_csv(G.OUT / "checks/feature_tool_provenance.tsv", sep="\t").set_index("item")
    h = prov.loc["tool_input_fasta", "md5"]
    U = pd.read_csv(G.WORK / "classify" / f"proteins.{h}.units.tsv", sep="\t")
    rows = []
    for r in S.sort_values(["row_type", "unit_id"]).itertuples():
        m = MA.loc[r.model_selected]
        f = F.loc[r.model_selected]
        loci = [l for l in str(r.locus_ids).split(";") if l and l != "nan"]
        def num(v):
            try:
                v = float(v)
            except (TypeError, ValueError):
                return 0.0
            return 0.0 if np.isnan(v) else v
        fs = sum(num(FL.frameshifts.get(l)) for l in loci if l in FL.index) + \
            sum(num(AL.frameshift.get(l)) for l in loci if l in AL.index and l not in FL.index) + \
            sum(num(SUP.frameshift.get(l)) for l in loci if l in SUP.index)
        sc = sum(num(FL.stop_codons_in_alignment.get(l)) for l in loci if l in FL.index) + \
            sum(num(AL.stopcodon.get(l)) for l in loci if l in AL.index and l not in FL.index) + \
            sum(num(SUP.stopcodon.get(l)) for l in loci if l in SUP.index)
        pseudo = any(str(FL.pseudogene_flag.get(l, "")) == "True" or str(FL.completeness.get(l, "")) == "disrupted"
                     for l in loci if l in FL.index)
        r1_compl = [str(x) for x in G.read_tsv(G.AF / "family_loci_r1_additions.tsv").query("tag == 'tsol_wbps'")
                    .set_index("locus").completeness.reindex(loci).dropna()]
        pseudo = pseudo or any(x == "disrupted" for x in r1_compl)
        edge_m10 = any(str(FL.contig_edge.get(l, "")) == "True" for l in loci if l in FL.index) or \
            any(str(LM.contig_edge.get(l, "")) == "True" for l in loci if l in LM.index)
        ex = G.exons_from_str(m.cds_exons)
        L = genome.length(m.contig)
        near_edge = ex[0][0] <= 100 or ex[-1][1] >= L - 99
        complete = bool(m.has_start_met and m.has_stop and int(m.internal_stops) == 0 and m.frame_ok)
        edge_partial = bool((edge_m10 or near_edge) and not complete) or (near_edge and edge_m10)
        # defining unit
        fam = r.family_class
        need = DEFINING.get(fam, set())
        pid = f.protein_id
        uu = U[U.protein == pid]
        have = set(uu.unit_class)
        # defining unit = >= 1 unit of each required class; truncated = no unit of that class reaches the rule's
        # min_unit_coverage (0.7 of its detector model; the classifier's unit_truncated flag per unit)
        mincov = float(RULE["min_unit_coverage"])
        complete_cls = set(uu[uu.unit_coverage.astype(float) >= mincov].unit_class)
        defining_present = bool(need) and need <= have
        defining_trunc = bool(defining_present and not need <= complete_cls)
        m10_flags = (FU.integrity_flags.get(r.gene_id) if r.row_type == "gene" else
                     ";".join(str(LM.integrity_flags.get(l)) for l in loci if l in LM.index))
        reasons = []
        if not m.has_start_met:
            reasons.append("no_start_Met")
        if not m.has_stop:
            reasons.append("no_stop_codon")
        if int(m.internal_stops) > 0:
            reasons.append(f"internal_stop_codons:{int(m.internal_stops)}")
        if not m.frame_ok:
            reasons.append("CDS_length_not_multiple_of_3")
        # frameshift / in-frame stop in module 10's alignment: a fail only at the curated OAF loci of family_loci.tsv
        # (module 10 interprets them there: pseudogene_flag); the raw miniprot flags of the other loci (cross-species
        # query, not curated) are reported as a warning column
        fs_cur = sum(num(FL.frameshifts.get(l)) for l in loci if l in FL.index)
        sc_cur = sum(num(FL.stop_codons_in_alignment.get(l)) for l in loci if l in FL.index)
        if fs_cur > 0:
            reasons.append("frameshift_in_module10_curated_locus_alignment")
        if sc_cur > 0:
            reasons.append("stop_codon_in_module10_curated_locus_alignment")
        if fam == "family_associated_noFnIII":
            reasons.append("no_FnIII_unit_family_associated_class")
        elif not defining_present:
            reasons.append(f"defining_unit_missing_in_selected_protein(needs:{'+'.join(sorted(need))};has:{'+'.join(sorted(have)) or 'none'})")
        if defining_trunc:
            reasons.append("defining_unit_truncated")
        if edge_partial:
            reasons.append("contig_edge_partial")
        if pseudo:
            reasons.append("probable_pseudogene_module10")
        rows.append(dict(unit_id=r.unit_id, row_type=r.row_type, gene_id=r.gene_id, locus_ids=r.locus_ids,
                         family_class=fam, model_selected=r.model_selected, model_evidence_class=r.model_evidence_class,
                         protein_length=int(m.protein_length), start_codon=m.start_codon, has_start_met=bool(m.has_start_met),
                         has_stop_codon=bool(m.has_stop), internal_stop_codons=int(m.internal_stops),
                         cds_length_multiple_of_3=bool(m.frame_ok), complete_orf=complete,
                         module10_locus_frameshifts=int(fs), module10_locus_alignment_stop_codons=int(sc),
                         module10_raw_alignment_flags_warning=("frameshift_or_stop_in_uncurated_miniprot_alignment"
                                                               if (fs + sc) > (fs_cur + sc_cur) else ""),
                         defining_unit_classes_required="+".join(sorted(need)) or "none (no FnIII by definition)",
                         unit_classes_in_selected_protein="+".join(sorted(have)) or "none",
                         fn3_units_selected_protein=f.fn3_units, defining_unit_present=defining_present,
                         defining_unit_truncated=defining_trunc,
                         family_class_of_selected_protein_rederived=f.family_class,
                         contig_edge_module10=bool(edge_m10), cds_within_100bp_of_contig_end=bool(near_edge),
                         contig_edge_partial=edge_partial, probable_pseudogene_module10=bool(pseudo),
                         integrity_flags_module10=m10_flags, integrity_flags_rederived=f.integrity_flags_module10_rule,
                         model_unresolved_by_RNA=bool(r.model_unresolved),
                         integrity_pass=(len(reasons) == 0), integrity_fail_reasons=";".join(reasons) or ""))
    I = pd.DataFrame(rows)
    G.write_tsv(I, "model_integrity.tsv", sort=["row_type", "unit_id"])
    N = I[I.unit_id.isin(NAMED)].copy()
    G.write_tsv(N, "named_integrity_checks.tsv", sort=["unit_id"])
    print(pd.crosstab(I.family_class, I.integrity_pass).to_string())


if __name__ == "__main__":
    main()
