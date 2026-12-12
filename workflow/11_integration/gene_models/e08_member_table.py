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
    S = G.read_tsv(G.OUT / "model_selection.tsv")
    I = G.read_tsv(G.OUT / "model_integrity.tsv").set_index("unit_id")
    F = G.read_tsv(G.OUT / "model_features_all.tsv").set_index("model_id")
    ME = G.read_tsv(G.OUT / "model_evidence.tsv")
    IE = G.read_tsv(G.OUT / "model_intron_evidence.tsv")
    MA = G.read_tsv(G.OUT / "intermediate/models_all.tsv").set_index("model_id")
    FU = G.read_tsv(G.AF / "family_union_genes.tsv")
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
    AFD = G.read_tsv(G.RB / "af_depth_compatibility.tsv")
    IG = G.read_tsv(G.RB / "isolate_genotypes.tsv")
    SF = G.read_tsv(G.RB / "structural_family_loci.tsv")
    PV = G.read_tsv(G.RB / "published_variant_read_support.tsv")
    NTC = G.read_tsv(G.AF / "oaf_named_type_counts_by_species.tsv").set_index("assembly_tag")
    POW = G.read_tsv(G.EXPR / "egg_detection_power.tsv")
    JC = G.read_tsv(G.OUT / "intermediate/junction_context.tsv")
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
        # egg evidence of the selected model (spliced fragments on its introns, full-depth egg BAMs)
        ie = IE[(IE.unit_id == u) & (IE.model_id == sel)]
        d.update(egg_spliced_selected_model_rep1=int(ie.egg_full_rep1_unique.sum()) if len(ie) else 0,
                 egg_spliced_selected_model_rep2=int(ie.egg_full_rep2_unique.sum()) if len(ie) else 0)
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
        ia = AFD[AFD.sample_id.astype(str).str.startswith("N compatible in each")]
        ant = {"TsM_000390400": "TSOL18", "TsM_000130200": "TSOL16"}.get(u)
        d["integer_copy_number_depth_and_allele_fraction"] = (
            "; ".join(f"{t}: {n}" for t, n in zip(ia[ia.antigen == ant].depth_target, ia[ia.antigen == ant].compatible_N))
            if ant else "NA")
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
        pv = {"TsM_000390400": "H69Y (AF017788) = read-supported collapsed copy (~1 in 4-5 copies) in every isolate, not an allele",
              "TsM_000130200": "TSOL16B T37M/Y38H (AY147842) = read-supported collapsed copy in every isolate"}.get(u, "NA")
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


def summaries(T):
    out = []
    for dim in ("integrity_pass", "model_evidence_class", "model_support_strength", "model_evidence_sources",
                "model_evidence_class_x_support_strength", "model_selected_source", "needs_manual_review",
                "egg_rna_evidence_gene", "secretion_prediction", "copy_number_call_short"):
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
                        note="descriptive; tiers are withdrawn as a finding (R1-33/R2-25/R3-16); this is not a new ranking"))
    O = pd.DataFrame(out)
    G.write_tsv(O, "old_tier1_fate.tsv", sort=["old_tier", "gene_id"])


if __name__ == "__main__":
    main()
