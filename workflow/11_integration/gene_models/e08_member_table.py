#!/usr/bin/env python3
"""E5: descriptive per-member table of the T. solium (WBPS assembly) OAF and oncA-like members (R1-33, R2-25,
R3-16). The candidate tiers are withdrawn as a finding; this table has NO ranking, tier, score or count of
criteria. One row per WBPS family gene (60: 39 OAF_member, 3 OAF_oncA_mixed, 15 oncA_like, 3
family_associated_noFnIII) plus one row per final-family locus without a WBPS gene model that has a curated or
locus model. Rows are ordered by family_class, named type, gene id / locus id.

Writes family_member_table.tsv, family_member_table.data_dictionary.tsv (the build fails if a column is not
documented), family_member_summary.tsv, family_member_unrowed_loci.tsv, old_tier1_fate.tsv.
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
import gmlib as G  # noqa: E402
from e08_dictionary import DICT  # noqa: E402

CLASS_ORDER = {"OAF_member": 0, "OAF_oncA_mixed": 1, "oncA_like": 2, "family_associated_noFnIII": 3}
TYPE_ORDER = {"18K": 0, "16K": 1, "45W_d1": 2, "45W_d2": 3, "Tso31_d1": 4, "Tso31_d2": 5, "EG95": 6, "oncB": 7,
              "divergent_unnamed": 8, "not_applicable_no_OAF_unit": 9}
NAMED_UNITS = {   # corrected names; justification = published T. solium sequences aligned to the locus (nomenclature_synonyms.tsv)
    "TsM_000390400": ("TSOL18", "HP6-Tsol; TSOL18 cDNA AF017788 / O96346; gene KY270461"),
    "TsM_000130200": ("TSOL16A", "TSOL16A mRNA AY147841 / gene AY147843; a TSOL16B-type copy (AY147842, T37M/Y38H) is collapsed onto this locus (read team)"),
    "TsM_000203200": ("Tso31 (Tso31a-d transcripts)", "Tso31a-d (Mayta et al.; DQ861410, AY752889-92)"),
    "TsM_001089500": ("TSO45-4-type two-FnIII product (contig-edge model)", "gene TSO45-4 (GenBank AF267124 'TSO45-4B (TSO45-4) gene'); NOT the 152-aa transcript TSO45-4B (AF267119)"),
    "tsol_wbps:L119": ("TSO45-1A/2A/3A/5A-type locus (collapsed)", "TSO45-1A (AF267115/AF267123) and 2A/3A/5A differences are read-supported copy differences at L119 (read team)"),
    "TsM_000794200": ("TSO45-type locus L014 (probable pseudogene)", "TSO45-4B/1C/W-C1 record differences are PSVs at L014 (read team); module-10 probable pseudogene"),
    "TsM_001089600": ("TSO45-like (contig_01377)", "module-10 label"),
    "TsM_000203100": ("Tso31-like (L013)", "module-10 label; locus deleted in Peruvian material (read team)"),
    "TsM_000819700": ("Tso31-like (L111, contig edge)", "module-10 label"),
}
WBPS_ROUND0_LABEL = {"TsM_001089500": "TSO45-4B (contig edge)"}


def first(x, default=np.nan):
    return x.iloc[0] if len(x) else default


def main():
    S = G.read_round1("model_selection.tsv")
    I = G.read_round1("model_integrity.tsv").set_index("unit_id")
    F = G.read_round1("model_features_all.tsv").set_index("model_id")
    ME = G.read_tsv(G.OUT / "model_evidence.tsv")
    IE = G.read_tsv(G.OUT / "model_intron_evidence.tsv")
    MA = G.read_round1("intermediate/models_all.tsv").set_index("model_id")
    FU = G.family_union()
    FU = FU[FU.tag == "tsol_wbps"].set_index("gene_id")
    LM = G.read_tsv(G.AF / "locus_membership_r1.tsv")
    LM = LM[LM.tag == "tsol_wbps"].set_index("locus")
    HS = G.read_tsv(G.ORTH / "tsol_host_similarity.tsv").set_index("gene_id")
    EG = G.read_tsv(G.EXPR / "egg_evidence_genes.tsv").set_index("gene_id")
    EFL = G.read_tsv(G.EXPR / "egg_evidence_family_loci.tsv")
    GS = G.read_tsv(G.EXPR / "gene_stage_summary.tsv").set_index("gene_id")
    AR = G.read_tsv(G.EXPR / "activation_response.tsv").set_index("gene_id")
    XS = G.read_tsv(G.XS / "tsol_stage_evidence_digest.tsv").set_index("gene_id")
    OR = G.read_tsv(G.ORTH / "tsol_gene_orthology.tsv").set_index("gene_id")
    CN = G.read_tsv(G.RB / "copy_number_cross_library.tsv")
    # final integration (R, 2026-12-13; ruling 10): no integer copy number. The former column
    # integer_copy_number_depth_and_allele_fraction (from the round-1 integer rows of af_depth_compatibility.tsv, no longer
    # written) is replaced by the read team's joint estimate, read from its key table
    RK = G.read_tsv(G.RB / "r2_key_numbers.tsv", dtype=str, keep_default_na=False).set_index("name").value
    JOINT_CN = {"TsM_000390400": ("TSOL18: " + RK["r2read_headline_tsol18_copy_number"]),
                "TsM_000130200": ("TSOL16: " + RK["r2read_jl__TSOL16_contig__depth_allele_fraction_five_libraries__continuous_N"]
                                  + " copies per haploid genome (joint estimate from read depth and the TSOL16B read fraction, "
                                  "five libraries; continuous N [95 % profile-likelihood interval])")}
    IG = G.read_tsv(G.RB / "isolate_genotypes.tsv")
    SF = G.read_tsv(G.RB / "structural_family_loci.tsv")
    PV = G.read_tsv(G.RB / "published_variant_read_support.tsv")
    NTC = G.read_tsv(G.AF / "oaf_named_type_counts_by_species.tsv").set_index("assembly_tag")
    POW = G.read_tsv(G.EXPR / "egg_detection_power.tsv")
    JC = G.read_tsv(G.OUT / "intermediate/junction_context.tsv")
    ESM = egg_selected_models()
    stage_cols = [c for c in GS.columns if c.startswith("mean_TPM__") and c != "mean_TPM__egg"]

    def power_text(exlen):
        bins = [(300, "300-499"), (500, "500-999"), (1000, "1000-1999"), (2000, "2000-3999")]
        b = bins[0]
        for lo, lab in bins:
            if exlen >= lo:
                b = (lo, lab)
        x = POW[(POW.depth_definition == "spliced_matched") & (POW.probability == 0.95) & (POW.length_class == b[1])
                & POW.library.isin(["egg_rep1", "egg_rep2"]) & POW.criterion.astype(str).str.startswith(">= 1 unique spliced")]
        p = x[x.approach == "analytic_poisson"].tpm_required
        nb = x[x.approach == "analytic_negative_binomial"].tpm_required
        note = "" if exlen >= 300 else f"; CDS {exlen} nt < 300 nt: detection power lower than the 300-nt bin"
        return (f"where no egg read is observed, absence is uninformative below the detection limit: >= 1 unique spliced fragment in one egg "
                f"library with 95 % probability needs {p.min():.0f}-{p.max():.0f} TPM (Poisson) or {nb.min():.0f}-{nb.max():.0f} TPM "
                f"(over-dispersion of the two libraries), {b[1]}-nt bin of egg_detection_power.tsv{note}")

    rows = []
    for r in S.itertuples():
        u = r.unit_id
        isgene = r.row_type == "gene"
        g = r.gene_id if isgene else None
        sel = r.model_selected
        fsel = F.loc[sel]
        wb = f"WBPS:{g}" if isgene else None
        cur_models = [m for m in ME[ME.unit_id == u].model_id if m.startswith("curated:")]
        cm = cur_models[0] if cur_models else None
        d = {}
        # 1 identity
        loci = r.locus_ids if isinstance(r.locus_ids, str) else ""
        ex = G.exons_from_str(r.cds_exons)
        fam = r.family_class
        if isgene:
            nt_call = FU.named_type_call.get(g)
            nt_near = FU.nearest_named_type.get(g)
            arch, uo, csa = FU.architecture.get(g), FU.unit_order.get(g), FU.canonical_small_antigen.get(g)
            m10_flags = FU.integrity_flags.get(g)
        else:
            l0 = loci.split(";")[0]
            nt_call = LM.named_type_call.get(l0)
            nt_near = LM.nearest_named_type.get(l0)
            arch, uo, csa = LM.architecture.get(l0), LM.unit_order.get(l0), LM.canonical_small_antigen.get(l0)
            m10_flags = LM.integrity_flags.get(l0)
        named_type = nt_call if isinstance(nt_call, str) and nt_call not in ("nan", "NA") else (
            "not_applicable_no_OAF_unit" if fam in ("oncA_like", "family_associated_noFnIII") else "divergent_unnamed")
        name, syn = NAMED_UNITS.get(u, ("", ""))
        d.update(row_type=r.row_type, gene_id=g if isgene else "", module10_loci=loci, contig=r.contig,
                 start=ex[0][0], end=ex[-1][1], strand=r.strand, family_class=fam, named_type=named_type,
                 nearest_named_type=nt_near if isinstance(nt_near, str) else "NA",
                 corrected_name=name or "unnamed", synonyms_and_records=syn or "NA",
                 round0_label=WBPS_ROUND0_LABEL.get(u, "NA"),
                 architecture=arch, unit_order=uo if isinstance(uo, str) else "NA", canonical_small_antigen=csa)
        # 2 model
        d.update(model_selected=sel, model_selected_source=r.model_selected_source, round0_model=r.round0_model,
                 changed_vs_round0=r.changed_vs_round0, model_evidence_class=r.model_evidence_class,
                 model_support_strength=r.model_support_strength, model_evidence_sources=r.model_evidence_sources,
                 needs_manual_review=r.needs_manual_review,
                 manual_review_reasons=r.manual_review_reasons if isinstance(r.manual_review_reasons, str) else "",
                 n_introns=r.n_introns, n_introns_supported=r.n_introns_supported,
                 n_introns_supported_marginal=r.n_introns_supported_marginal,
                 n_introns_contradicted=r.n_introns_contradicted, model_unresolved=r.model_unresolved,
                 protein_length=r.protein_length_selected,
                 family_class_of_selected_protein=fsel.family_class, unit_order_of_selected_protein=fsel.unit_order)
        # 3 integrity
        it = I.loc[u]
        d.update(integrity_pass=it.integrity_pass, integrity_fail_reasons=it.integrity_fail_reasons or "",
                 integrity_flags_module10=m10_flags if isinstance(m10_flags, str) else "NA")
        # 4 secretion / anchoring prediction
        def pred(m):
            return F.loc[m].prediction_wording if m and m in F.index else "NA"
        wpred, cpred = pred(wb), pred(cm)
        d.update(secretion_prediction=fsel.prediction_wording, sp_call=fsel.sp_call, sp_deepsig=fsel.sp_deepsig,
                 sp_tmbed=fsel.sp_tmbed, gpi_call_predgpi=fsel.gpi_call, predgpi_omega_probability=fsel.predgpi_score,
                 n_tm=fsel.n_tm, prediction_WBPS_model=wpred, prediction_curated_model=cpred,
                 prediction_differs_WBPS_vs_curated=("NA" if wpred == "NA" or cpred == "NA" else ("yes" if wpred != cpred else "no")),
                 prediction_basis="DeepSig 1.2.5 + TMbed 1.0.2 (CPU) + PredGPI >= 0.70 with SP; module-08 rule; prediction, not localisation")
        # 5 host similarity
        if isgene and g in HS.index:
            hc = HS.host_similarity_class[g]
            wording = {"no_detectable_host_homologue": "no host hit at E <= 1e-5 at sequence level (the fold is FnIII-like)",
                       "remote_domain_level": "remote, domain-level host hit only",
                       "moderate": "moderate host sequence similarity",
                       "high_identity_full_length": "high-identity full-length host hit"}.get(hc, hc)
            d.update(host_sequence_similarity=wording, host_best_hit_symbol=HS.host_best_hit_symbol.get(g),
                     host_similarity_note="module 09, computed on the WBPS19 protein")
        else:
            d.update(host_sequence_similarity="not_measured_no_WBPS_gene", host_best_hit_symbol="NA", host_similarity_note="NA")
        # 6 egg evidence
        exlen = sum(b - a + 1 for a, b in ex)
        if isgene and g in EG.index:
            e = EG.loc[g]
            d.update(egg_rna_evidence_gene=e.egg_rna_evidence, egg_spliced_unique_rep1=e.spliced_frag_unique_rep1,
                     egg_spliced_unique_rep2=e.spliced_frag_unique_rep2)
        else:
            d.update(egg_rna_evidence_gene="not_measured_no_WBPS_gene", egg_spliced_unique_rep1=np.nan, egg_spliced_unique_rep2=np.nan)
        # locus-level model types (curated / locus model) where they differ
        lv = []
        for l in loci.split(";"):
            x = EFL[(EFL.locus == l) & EFL.model_type.isin(["curated", "locus_model"])]
            for xr in x.itertuples():
                lv.append(f"{l}|{xr.model_type}:{xr.egg_rna_evidence}")
        d["egg_rna_evidence_other_models"] = ";".join(lv) or "NA"
        # egg evidence of the selected model (spliced fragments on its introns, full-depth egg BAMs). Final integration
        # (review S-006): read from module 06 step 31, which counts on the ROUND-2 selected model (r2_model; the
        # round-1 `sel` of this loop differs for the 7 units changed in round 2); same definition as before = sum over
        # the coding introns of the selected model of the per-intron unique fragments
        ie = IE[(IE.unit_id == u) & (IE.model_id == sel)]
        em = ESM.loc[u]
        d.update(egg_spliced_selected_model_rep1=int(em.coding_introns_per_intron_sum_rep1),
                 egg_spliced_selected_model_rep2=int(em.coding_introns_per_intron_sum_rep2))
        jc = JC[(JC.unit_id == u) & (JC.model_id == sel) & (JC.position_vs_cds != "in")]
        d["junctions_outside_selected_cds_gene_strand"] = ";".join(f"{a}:{b}:{c}" for a, b, c in
                                                                 zip(jc.position_vs_cds, jc.junction, jc.pooled_unique)) or "none"
        d["egg_absence_statement"] = power_text(exlen)
        # 7 other stages
        if isgene and g in GS.index:
            gs = GS.loc[g]
            mx = gs[stage_cols].astype(float)
            d.update(max_cyst_stage_mean_TPM=round(float(mx.max()), 2), max_cyst_stage=mx.idxmax().replace("mean_TPM__", ""))
        else:
            d.update(max_cyst_stage_mean_TPM=np.nan, max_cyst_stage="not_measured_no_WBPS_gene")
        cyst_sp = 0
        cyst_groups = set()
        for s in ie.stage_groups_with_reads.dropna():
            for kv in str(s).split(";"):
                if ":" in kv:
                    k, v = kv.rsplit(":", 1)
                    if not k.startswith("egg") and float(v) > 0:
                        cyst_sp += int(float(v)); cyst_groups.add(k)
        d.update(spliced_unique_non_egg_libraries_selected_model=cyst_sp,
                 non_egg_stage_groups_with_spliced_reads=";".join(sorted(cyst_groups)) or "none")
        wcls = ME[(ME.model_id == wb) & (ME.unit_id == u)].model_evidence_class.iloc[0] if isgene else "NA"
        if not isgene:
            rel = "not_measured_no_WBPS_gene"
        elif wcls == "contradicted_by_RNA":
            rel = "unreliable: TPM counted on the WBPS19 transcript, which is contradicted by RNA"
        elif sel != wb and MA.loc[sel].protein != MA.loc[wb].protein:
            rel = "unreliable: TPM counted on the WBPS19 transcript, which differs from the selected model"
        else:
            rel = "TPM counted on the WBPS19 transcript = selected model (not contradicted by RNA)"
        d["expression_reliability"] = rel
        d["activation_responsive"] = AR.activation_responsive.get(g, "not_tested") if isgene else "not_measured_no_WBPS_gene"
        d["activation_direction"] = AR.activation_direction.get(g, "NA") if isgene else "NA"
        # 8 cross-species
        for sp in ("tmul", "emul", "egra"):
            if isgene and g in XS.index:
                d[f"{sp}_oncosphere_call"] = XS[f"{sp}__call"].get(g)
                d[f"{sp}_orthology_type"] = XS[f"{sp}__orthology_type"].get(g)
                d[f"{sp}_n_orthologues"] = XS[f"{sp}__n_orthologues"].get(g)
            else:
                d[f"{sp}_oncosphere_call"] = "not_measured_no_WBPS_gene"; d[f"{sp}_orthology_type"] = "NA"; d[f"{sp}_n_orthologues"] = np.nan
        types = {d.get(f"{sp}_orthology_type") for sp in ("tmul", "emul", "egra")}
        d["xspecies_transfer_note"] = ("many:many relation: a call transfers to a subfamily, not to this gene" if "many:many" in types
                                       else "descriptive; n = 1 library per stage in most comparators")
        # 9 copy number (coordinate join with the read team's frozen targets)
        span = (ex[0][0], ex[-1][1])
        c = CN[(CN.contig == r.contig) & CN["class"].isin(["OAF_modelled", "OAF_orf_fragment", "oncA_like"])].copy()
        c["ov"] = [max(0, min(span[1], e2) - max(span[0], s0 + 1) + 1) for s0, e2 in zip(c.start0, c.end)]
        c = c[c.ov > 0].sort_values(["ov", "target_id"], ascending=[False, True])
        if len(c):
            b = c.iloc[0]
            d.update(copy_number_target=b.target_id, depth_ratio_median_5lib=round(b.median_5, 2),
                     depth_ratio_range_5lib=f"{b.min_5:.2f}-{b.max_5:.2f}", copy_number_call=b.call,
                     copy_number_uncertainty=b.uncertainty_statement)
        else:
            d.update(copy_number_target="not_measured", depth_ratio_median_5lib=np.nan, depth_ratio_range_5lib="NA",
                     copy_number_call="not_measured (not in the read team's frozen target list)", copy_number_uncertainty="NA")
        d["copy_number_joint_estimate_r2"] = JOINT_CN.get(u, "NA")
        # 10 isolate variation
        ig = IG[[any(l == x for x in loci.split(";")) or l == g for l in IG.locus]] if loci or g else IG.iloc[0:0]
        ill = ig[ig.run.isin(["SRR524725", "SRR646564", "SRR650708"])]
        if len(ill):
            d.update(variation_locus=";".join(sorted(set(ill.locus))),
                     n_PSV_candidate_sites_max_illumina=int(ill.n_PSV_candidate.max()),
                     n_fixed_mex_vs_peru_candidates=len({y for x in ill.candidate_fixed_mex_vs_peru.dropna()
                                                         for y in str(x).split(";") if y}),
                     n_sample_specific_in_collapsed_max=int(ill.n_sample_specific_in_collapsed.max()),
                     coding_changes_PSV=";".join(sorted(set(str(x) for x in ill.aa_changes_by_region.dropna()))) or "none",
                     variation_verdict_mexico=first(ill[ill.run == "SRR524725"].verdict, "NA"))
        else:
            d.update(variation_locus="not_measured", n_PSV_candidate_sites_max_illumina=np.nan,
                     n_fixed_mex_vs_peru_candidates=np.nan, n_sample_specific_in_collapsed_max=np.nan,
                     coding_changes_PSV="NA", variation_verdict_mexico="not_measured (not in the read team's locus list)")
        sf = SF[SF.locus.isin(loci.split(";"))]
        d["structural_difference"] = first(sf.classification, "none reported")
        pv = {"TsM_000390400": ("H69Y (AF017788): paralogous sequence variant within the genotypes where it is seen; Y69 not seen in a "
                                "second Peruvian genotype or in Zambian material (counts per library: "
                                "results/read_based/r2_variant_counts_summary.tsv)"),
              "TsM_000130200": ("TSOL16B-type T37M/Y38H (AY147842): paralogous sequence variant within the genotypes "
                                "where it is seen; the third, synonymous difference of the published sequence is in "
                                "no read (results/read_based/r2_variant_counts_summary.tsv)")}.get(u, "NA")
        d["published_variant_forms"] = pv
        # 11 conservation
        if isgene and g in OR.index:
            o = OR.loc[g]
            d.update(orthogroup=o.og, hog_N0=o.hog_N0, hog_Taenia=o.hog_Taenia,
                     **{f"n_{sp}_in_orthogroup": o[f"n_{sp}"] for sp in ("tsag", "tasi", "tmul", "htae", "emul", "egra")},
                     phyletic_class=o.phyletic_class_robust)
        else:
            d.update(orthogroup="not_measured_no_WBPS_gene", hog_N0="NA", hog_Taenia="NA",
                     **{f"n_{sp}_in_orthogroup": np.nan for sp in ("tsag", "tasi", "tmul", "htae", "emul", "egra")},
                     phyletic_class="NA")
        if named_type in ("18K", "16K", "45W_d1", "45W_d2", "Tso31_d1", "Tso31_d2", "EG95", "oncB"):
            col = "genes_" + named_type.split("_")[0]
            lcol = "loci_" + named_type.split("_")[0]
            d["named_type_copies_by_species"] = ";".join(
                f"{t}:{int(NTC.loc[t, lcol]) if pd.notna(NTC.loc[t, lcol]) else 'NA'} loci/"
                f"{int(NTC.loc[t, col]) if pd.notna(NTC.loc[t, col]) else 'NA'} genes"
                for t in ("tsol_wbps", "tsag", "tasi", "tmul", "htae", "emul", "egra"))
        else:
            d["named_type_copies_by_species"] = "NA (divergent / unnamed type)"
        d["_unit"] = u
        rows.append(d)
    T = pd.DataFrame(rows)
    T = round2_columns(T)
    T = egg_selected_model_columns(T, ESM)
    T["_c"] = T.family_class.map(CLASS_ORDER)
    T["_t"] = T.named_type.map(TYPE_ORDER).fillna(9)
    T["_k"] = np.where(T.row_type == "gene", T.gene_id, T.module10_loci)
    T = T.sort_values(["_c", "_t", "row_type", "_k"], kind="mergesort").drop(columns=["_c", "_t", "_k", "_unit"]).reset_index(drop=True)
    # data dictionary check
    miss = [c for c in T.columns if c not in DICT]
    if miss:
        raise SystemExit(f"undocumented columns in family_member_table.tsv: {miss}")
    extra = [c for c in DICT if c not in T.columns]
    if extra:
        raise SystemExit(f"data dictionary documents columns that do not exist: {extra}")
    bad = [c for c in T.columns if any(w in c.lower() for w in ("tier", "score", "rank", "egg_detected"))]
    if bad:
        raise SystemExit(f"forbidden column names: {bad}")
    G.write_tsv(T, "family_member_table.tsv")
    D = pd.DataFrame([dict(column=c, group=DICT[c][0], source=DICT[c][1], definition=DICT[c][2]) for c in T.columns])
    G.write_tsv(D, "family_member_table.data_dictionary.tsv")
    summaries(T)
    old_tier_fate(T)
    print(T.groupby(["family_class", "row_type"]).size().to_string())


# ---------------------------------------------------------------------------------------------- egg evidence on the selected model
# Final integration (review S-006): egg splice evidence of every unit counted on its SELECTED (round-2) gene model by
# workflow/06_expression/31_egg_splice_selected_models.py (rule workflow/06_expression/docs/r2_egg_splice_rule.md).
# The class columns are APPENDED; egg_rna_evidence_gene / egg_spliced_unique_rep1/2 keep their meaning (WBPS19 introns).
ESM_FILE = G.EXPR / "r2_egg_splice_selected_models_classes.tsv"
EGG_SEL_COLS = {   # member-table column -> column of ESM_FILE
    "egg_rna_evidence_selected_model": "egg_rna_evidence_selected_model",
    "egg_rna_evidence_selected_model_coding_introns_only": "class_coding_introns_only",
    "egg_spliced_selected_coding_unique_rep1": "egg_spliced_coding_unique_rep1",
    "egg_spliced_selected_coding_unique_rep2": "egg_spliced_coding_unique_rep2",
    "egg_spliced_selected_utr_unique_rep1": "egg_spliced_utr_unique_rep1",
    "egg_spliced_selected_utr_unique_rep2": "egg_spliced_utr_unique_rep2",
    "egg_spliced_selected_coding_plus_utr_unique_rep1": "egg_spliced_coding_plus_utr_unique_rep1",
    "egg_spliced_selected_coding_plus_utr_unique_rep2": "egg_spliced_coding_plus_utr_unique_rep2",
    "egg_utr_introns_selected_model": "utr_introns",
    "egg_other_junctions_selected_model": "other_junctions_with_egg_reads",
    "egg_evidence_shared_with_units": "shared_evidence_units",
    "egg_class_change_vs_wbps19": "change_reason",
}


def egg_selected_models():
    if not ESM_FILE.exists():
        raise SystemExit(f"missing {ESM_FILE}: run workflow/06_expression/31_egg_splice_selected_models.py first (module 06 step 31)")
    return G.read_tsv(ESM_FILE, dtype=str, keep_default_na=False).set_index("unit_id")


def egg_selected_model_columns(T, ESM):
    """append the selected-model egg columns. A unit whose model_selected differs from the model step 31 counted on
    (gene models changed since step 31 ran, e.g. in pass 1 of a regeneration) gets 'stale:...' in every egg column
    of this group and in egg_spliced_selected_model_rep1/2, with a warning; the next run of step 31 clears it."""
    import sys
    T = T.copy()
    bad = [u for u, m in zip(T._unit, T.model_selected) if ESM.selected_model.get(u) != m]
    for c, src in EGG_SEL_COLS.items():
        T[c] = T._unit.map(ESM[src]).astype(object)
    if bad:
        print(f"WARNING: {ESM_FILE.name} was counted on other models than model_selected for {bad}; their egg columns are "
              "marked stale: re-run workflow/06_expression/31_egg_splice_selected_models.py, then this chain", file=sys.stderr)
        m = T._unit.isin(bad)
        for c in list(EGG_SEL_COLS) + ["egg_spliced_selected_model_rep1", "egg_spliced_selected_model_rep2"]:
            T[c] = T[c].astype(object)
            T.loc[m, c] = "stale:rerun_module06_step31"
    return T


# ---------------------------------------------------------------------------------------------- round 2 (S2-03 / S2-04 / S2-18)
R2_COLS = ["unit_id", "r2_model", "r2_evidence_class", "r2_within_contig_class", "fragment_flag", "fragment_partners",
           "partner_status", "gene_group_id", "protein_prediction_status", "model_withdrawn_round2"]
PUB_COLS = ["published_name", "published_immunisation_result", "published_immunisation_reference",
            "published_localisation_stage", "published_localisation_reference", "published_results_verification_level"]
PUB_FILE = G.ROOT / "config/published_experimental_results.tsv"
PRED_COLS = ["sp_call", "sp_deepsig", "sp_tmbed", "gpi_call_predgpi", "predgpi_omega_probability", "n_tm"]
NOT_CALLED = "not_called_fragment"
# secretion_prediction keeps the round-1 vocabulary (workflow/11_integration/10_render_synthesis.py maps its values by
# substring: 'secreted', 'GPI', 'membrane', 'no signal', 'unknown'); the reworded vocabulary is secretion_prediction_wording
FRAGMENT_PRED = "not_called_fragment: signal peptide and C-terminal anchor not called (fragment; not a protein prediction)"
FRAGMENT_WORDING = "fragment: no signal-peptide / GPI call (not a protein prediction)"
UNRESOLVED_PRED = "not presented as a protein prediction (round-2 gene model unresolved)"
REWORD = {
    "predicted GPI-anchored (signal peptide + PredGPI omega site)":
        "predicted signal peptide; C-terminal hydrophobic segment, predicted GPI-anchor signal (PredGPI); anchoring not shown",
    "predicted secreted (signal peptide, no TM segment)": "predicted signal peptide, no predicted TM segment (predicted secreted)",
}


def wording_of(x):
    x = str(x)
    if x.startswith("predicted membrane"):
        return x.replace("predicted membrane (", "predicted membrane protein (predicted TM segment; ")
    return REWORD.get(x, x)


R2_MODEL_COLS = ["model_evidence_class", "model_support_strength", "model_evidence_sources", "needs_manual_review",
                 "manual_review_reasons", "n_introns", "n_introns_supported", "n_introns_supported_marginal",
                 "n_introns_contradicted", "model_unresolved", "integrity_pass", "integrity_fail_reasons"]
# round-1 integrity reasons that are facts of the module-10 LOCUS (not of the selected model): kept for a round-2 model
LOCUS_LEVEL_REASONS = ("frameshift_in_module10_curated_locus_alignment", "stop_codon_in_module10_curated_locus_alignment",
                       "no_FnIII_unit_family_associated_class", "probable_pseudogene_module10")
UNIT_BEARING = ("OAF_member", "OAF_oncA_mixed", "oncA_like")


def r2_model_columns(u, r2m, c, U, FE, round1_fail_reasons):
    """model-describing member-table / plug-in columns of a unit whose selected model changed in round 2 (rule written
    into definitions.tsv E5_round2_model_columns): evidence class = 'round2:' + r2_evidence_class (six-class vocabulary,
    marked so it is never pooled with the round-1 intron classes); support = graded per unit in round 2 (no intron
    strength); sources = round-2 evidence items; always needs manual review (automatic round-2 construction);
    model_unresolved unless a complete protein; intron counts not graded (NA). Integrity = the e05 criterion re-applied
    to the round-2 model: complete ORF (start Met, stop) of the round-2 model, module-10 LOCUS flags kept from round 1,
    defining unit present in the round-2 protein, contig-edge partial if the model is open at a contig edge, plus
    'round2_protein_prediction_status:<status>' when the model is not a complete protein."""
    pps = U.protein_prediction_status[u]
    reasons = []
    if str(c.starts_with_met) != "True":
        reasons.append("no_start_Met")
    if str(c.stop_codon_found) != "True":
        reasons.append("no_stop_codon")
    kept = [x for x in str(round1_fail_reasons).split(";") if x in LOCUS_LEVEL_REASONS]
    reasons += [x for x in kept if x != "no_FnIII_unit_family_associated_class"]
    fam = FE.family_class[r2m] if r2m in FE.index else "NA"
    if "no_FnIII_unit_family_associated_class" in kept or fam == "family_associated_noFnIII":
        reasons.append("no_FnIII_unit_family_associated_class")
    elif fam not in UNIT_BEARING:
        reasons.append(f"defining_unit_missing_in_selected_protein(round2:{fam})")
    if str(c.complete_orf) != "True" and str(U.contig_edge_truncated[u]) == "True":
        reasons.append("contig_edge_partial")
    if pps != "complete_protein":
        reasons.append(f"round2_protein_prediction_status:{pps}")
    reasons = list(dict.fromkeys(reasons))
    ev = str(U.fragment_evidence[u])
    return {"model_evidence_class": "round2:" + str(U.r2_evidence_class[u]),
            "model_support_strength": "round2_unit_grade",
            "model_evidence_sources": "round2_evidence:" + (ev if ev not in ("", "nan", "none", "NA") else "none"),
            "needs_manual_review": "yes",
            "manual_review_reasons": f"round2_model({c.status}):{pps}",
            "n_introns": "NA", "n_introns_supported": "NA", "n_introns_supported_marginal": "NA",
            "n_introns_contradicted": "NA",
            "model_unresolved": "False" if pps == "complete_protein" else "True",
            "integrity_pass": "False" if reasons else "True",
            "integrity_fail_reasons": ";".join(reasons) if reasons else "NA"}


def round2_columns(T):
    """round-2 columns (r2_model_evidence_classes.tsv) and, for units whose model changed in round 2 or that are now
    fragments, the model / prediction columns from the r2 tables; unchanged units keep their round-1 values."""
    U = G.read_tsv(G.OUT / "r2_model_evidence_classes.tsv").set_index("unit_id")
    CAT = G.read_tsv(G.OUT / "intermediate/r2_model_catalogue.tsv").set_index("model_id")
    FE = G.read_tsv(G.OUT / "r2_changed_model_features.tsv").set_index("model_id")
    T = T.copy()
    T["unit_id"] = T["_unit"]
    T["r2_model"] = T._unit.map(U.r2_model)
    for c in ("r2_evidence_class", "r2_within_contig_class", "fragment_flag", "fragment_partners", "partner_status",
              "gene_group_id", "protein_prediction_status"):
        T[c] = T._unit.map(U[c])
    T["model_withdrawn_round2"] = T._unit.map(U.model_withdrawn)
    T["secretion_prediction_wording"] = T.secretion_prediction.map(wording_of)
    for col in PRED_COLS + ["model_selected", "model_selected_source", "protein_length", "family_class_of_selected_protein",
                            "unit_order_of_selected_protein", "secretion_prediction", "prediction_WBPS_model",
                            "prediction_curated_model", "prediction_differs_WBPS_vs_curated", "prediction_basis"] + R2_MODEL_COLS:
        T[col] = T[col].astype(object)
    for i, r in T.iterrows():
        u = r._unit
        pps, r2m = U.protein_prediction_status[u], U.r2_model[u]
        changed = r2m != r.model_selected
        frag = pps == "fragment_no_protein_prediction"
        if not (changed or frag or U.r2_evidence_class[u] == "fragment_of_gene_split_across_contigs"):
            continue
        if changed and r2m in CAT.index:
            c = CAT.loc[r2m]
            T.at[i, "model_selected"] = r2m
            T.at[i, "model_selected_source"] = "round2_" + str(c.status).split("_")[0] + ("_from_other_assembly" if str(c.status).startswith("completed") else "")
            T.at[i, "protein_length"] = int(c.protein_length)
            if r2m in FE.index:
                T.at[i, "family_class_of_selected_protein"] = FE.family_class[r2m]
                T.at[i, "unit_order_of_selected_protein"] = FE.unit_order[r2m] if isinstance(FE.unit_order[r2m], str) else "NA"
            # final integration (freeze 2): the model-describing columns of a unit whose model changed in round 2
            # describe the ROUND-2 model, not the superseded / withdrawn round-1 model (round-1 values stay in
            # r2_model_evidence_classes.tsv round1_* and in intermediate/round1__model_selection.tsv)
            for col, v in r2_model_columns(u, r2m, c, U, FE, r.integrity_fail_reasons).items():
                T.at[i, col] = v
        if frag:
            T.at[i, "secretion_prediction"] = FRAGMENT_PRED
            T.at[i, "secretion_prediction_wording"] = FRAGMENT_WORDING
            for col in PRED_COLS:
                T.at[i, col] = NOT_CALLED
            T.at[i, "prediction_WBPS_model"] = T.at[i, "prediction_curated_model"] = \
                "not_called_fragment (round 2: the unit is a fragment of a gene split across contigs / truncated at a contig end)"
            T.at[i, "prediction_differs_WBPS_vs_curated"] = "NA"
            T.at[i, "prediction_basis"] = "not called (fragment)"
        elif pps == "unresolved" and changed:
            T.at[i, "secretion_prediction"] = UNRESOLVED_PRED
            T.at[i, "secretion_prediction_wording"] = UNRESOLVED_PRED + " (tool output for this model variant only in r2_changed_model_features.tsv)"
            T.at[i, "prediction_basis"] = "not presented (round-2 gene model unresolved)"
            T.at[i, "prediction_WBPS_model"] = T.at[i, "prediction_curated_model"] = \
                "not presented (round 2: the unit's gene model is unresolved; R2_GENE_MODELS_REPORT.md)"
            T.at[i, "prediction_differs_WBPS_vs_curated"] = "NA"
            for col in PRED_COLS:
                T.at[i, col] = "not_presented_unresolved"
        elif pps == "complete_protein" and changed and r2m in FE.index:
            f = FE.loc[r2m]
            T.at[i, "secretion_prediction"] = f.prediction_wording
            T.at[i, "secretion_prediction_wording"] = wording_of(f.prediction_wording) + " (round-2 model completed from another assembly)"
            for col, fc in (("sp_call", "sp_call"), ("sp_deepsig", "sp_deepsig"), ("sp_tmbed", "sp_tmbed"),
                            ("gpi_call_predgpi", "gpi_call"), ("predgpi_omega_probability", "predgpi_score"), ("n_tm", "n_tm")):
                T.at[i, col] = f[fc]
    # published experimental results (curated by another agent; absent file or missing gene -> NA)
    if PUB_FILE.exists():
        P = G.read_tsv(PUB_FILE, dtype=str).drop_duplicates("gene_id").set_index("gene_id")
        P = P.rename(columns={"verification_level": "published_results_verification_level"})
        for c in PUB_COLS:
            T[c] = T._unit.map(P[c]) if c in P.columns else np.nan
    else:
        for c in PUB_COLS:
            T[c] = np.nan
    return T


def summaries(T):
    out = []
    for dim in ("integrity_pass", "model_evidence_class", "model_support_strength", "model_evidence_sources",
                "model_evidence_class_x_support_strength", "model_selected_source", "needs_manual_review",
                "egg_rna_evidence_gene", "secretion_prediction", "copy_number_call_short", "egg_rna_evidence_selected_model"):
        X = T.copy()
        if dim == "copy_number_call_short":
            X[dim] = X.copy_number_call.str.split(":").str[0].str.split(" \\(").str[0]
        if dim == "model_evidence_class_x_support_strength":
            X[dim] = X.model_evidence_class + " x " + X.model_support_strength
        for (fc, rt, v), n in X.groupby(["family_class", "row_type", dim]).size().items():
            out.append(dict(dimension=dim, family_class=fc, row_type=rt, value=v, n=int(n)))
    S = pd.DataFrame(out)
    G.write_tsv(S, "family_member_summary.tsv", sort=["dimension", "family_class", "row_type", "value"])
    # loci without rows
    st = G.read_tsv(G.OUT / "intermediate/final_family_loci_status.tsv")
    st = st[st.status != "own_row"]
    G.write_tsv(st.groupby(["family_class", "status"]).size().reset_index(name="n_loci"), "family_member_unrowed_loci.tsv",
                sort=["family_class", "status"])


def old_tier_fate(T):
    ct = G.read_tsv(G.SNAP / "candidate_tiers.tsv")
    sel = ct[(ct.tier == "Tier1") | ((ct.tier == "Tier2") & (ct.oaf_status != "OAF_member"))]
    Ti = T[T.row_type == "gene"].set_index("gene_id")
    out = []
    for r in sel.itertuples():
        g = r.gene_id
        x = Ti.loc[g] if g in Ti.index else None
        out.append(dict(old_tier=r.tier, gene_id=g, old_label=r.named_antigen if isinstance(r.named_antigen, str) else "NA",
                        old_model_used=r.model_used, old_egg_TPM_flag_withdrawn=r.egg_detected,
                        in_member_table=x is not None,
                        family_class=x.family_class if x is not None else "not_a_family_member",
                        corrected_name=x.corrected_name if x is not None else "NA",
                        model_selected=x.model_selected if x is not None else "NA",
                        model_evidence_class=x.model_evidence_class if x is not None else "NA",
                        model_support_strength=x.model_support_strength if x is not None else "NA",
                        model_evidence_sources=x.model_evidence_sources if x is not None else "NA",
                        needs_manual_review=x.needs_manual_review if x is not None else "NA",
                        model_unresolved=x.model_unresolved if x is not None else "NA",
                        integrity_pass=x.integrity_pass if x is not None else "NA",
                        integrity_fail_reasons=x.integrity_fail_reasons if x is not None else "NA",
                        egg_rna_evidence=x.egg_rna_evidence_gene if x is not None else
                        G.read_tsv(G.EXPR / "egg_evidence_genes.tsv").set_index("gene_id").egg_rna_evidence.get(g, "NA"),
                        secretion_prediction=x.secretion_prediction if x is not None else "NA",
                        egg_rna_evidence_selected_model=x.egg_rna_evidence_selected_model if x is not None else "not_a_member_table_unit",
                        note="descriptive; tiers are withdrawn as a finding (R1-33/R2-25/R3-16); this is not a new ranking"))
    O = pd.DataFrame(out)
    G.write_tsv(O, "old_tier1_fate.tsv", sort=["old_tier", "gene_id"])


if __name__ == "__main__":
    main()
