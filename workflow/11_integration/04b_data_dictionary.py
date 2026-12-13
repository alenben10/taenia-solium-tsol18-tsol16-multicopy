#!/usr/bin/env python
"""Data dictionary of results/integrated/tsol_adhesome_master.tsv (every column: meaning, source module, file).
Fails if a master column is undocumented. Writes results/integrated/tsol_adhesome_master.data_dictionary.tsv
"""
import re
import sys
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
from intlib import MODEL_OVERRIDE_COLUMNS, OUT, write_tsv

M08 = ("08 adhesome", "results/adhesome/tsol_adhesome_genes.tsv; data/interpro/adhesome_work/*")
M11R = ("11 integration (module-08 rules re-applied, round-1 OAF)", "results/integrated/work/all_species_adhesome_canonical.tsv")
M10 = ("10 antigen family (round 1)", "config/frozen/family_membership.tsv (frozen module-10 membership); results/antigen_family/profile_specificity.tsv; locus_membership_r1*.tsv")
WPE = ("11a gene models (WP-E, evidence-graded selection, via intlib.load_model_overrides)",
       "results/integrated/gene_models/model_selection.tsv; model_features_all.tsv; model_integrity.tsv; family_member_table.tsv")
M09 = ("09 orthology", "results/orthology/tsol_gene_orthology.tsv")
M09H = ("09 orthology (host similarity)", "results/orthology/tsol_host_similarity.tsv")
M09S = ("09 orthology (family-agnostic screen, round 1)", "results/orthology/taeniid_expansion_screen_units.tsv; taeniid_expansion_screen_ranks_long.tsv; taeniid_restricted_secretory_families.tsv")
M06 = ("06 expression", "results/expression/gene_stage_summary.tsv")
M06E = ("06 expression (calibrated egg evidence, round 1)", "results/expression/egg_evidence_genes.tsv; egg_evidence_class_definitions.tsv")
M06A = ("06 expression (activation, round 1)", "results/expression/activation_response.tsv")
M06D = ("06 expression (thresholded DE test, round 1)", "results/expression/de_results.tsv (padj_lfc1)")
M12 = ("12 reads (read depth)", "results/read_based/copy_number_cross_library.tsv")
M12V = ("12 reads (variants)", "results/read_based/variants_family_loci.tsv")
M13 = ("13 cross-species expression", "results/xspecies_expression/tsol_stage_evidence_digest.tsv")
M14 = ("14 host-interface panel", "results/host_interface/panel_tsol_genes.tsv")
M11 = ("11 integration", "workflow/11_integration/04_build_master.py")
M11C = ("11 integration (validated crosswalk)", "data/proteomes/tsol_gb__tsol_wbps.crosswalk.validated.tsv")
LOC = ("04_loci_next fixed rule via 11 join_loci.py",
       "results/loci_next/<dataset>/<dataset>.loci_final.tsv (rule bits63_43_supportv1_domainfamily_r2; only this file; "
       "an assembly without it is pending_phase_B in an interim run)")
XA = ("04_loci_next cross-assembly (reciprocal + whole-genome alignment, four states)",
      "results/loci_next/crossasm/tsol_wbps.locus_presence_matrix.tsv")
NE = "NOT evidence of egg expression"

D = {
    **{c: (WPE, d) for c, d in MODEL_OVERRIDE_COLUMNS.items() if c not in ("gene_id", "locus_id_module10")},
    "row_type": (M11, "adhesome_gene | family_gene_not_in_adhesome | family_locus_without_gene_model"),
    "gene_id": (M11, "WBPS19 gene id (TsM_*); empty for module-10 loci without a gene model"),
    "locus_id_module10": (WPE, "module-10 locus id(s) linked to the gene by WP-E (';'-joined; empty for genes outside the WP-E family set) or the locus of a family_locus_without_gene_model row"),
    "named_antigen": (M11, "published vaccine antigen at this gene (TSOL18, TSOL16A, Tso31a, TSO45 types)"),
    "count_class": (M10, "counting rule (intlib.COUNTING_RULE): OAF_only | OAF_oncA_mixed | oncA_like_only | family_associated_noFnIII (not a member) | not_member; one gene = one class"),
    "wbps_contig": (M11, "WBPS19 contig"), "wbps_start": (M11, "start (1-based, GFF3 gene or module-10 locus)"),
    "wbps_end": (M11, "end"), "wbps_strand": (M11, "strand"),
    "tsol_gb_validated": (M11C, "GenBank (TSMEX_) gene(s) whose validated primary partner is this WBPS gene"),
    "tsol_gb_validated_relation": (M11C, "identical | confirmed_variant | relinked | new_link | ambiguous_paralog | gb_spans_multiple_wbps_genes"),
    "tsol_gb_partial_partner": (M11C, "GenBank model that covers this gene only partly (GenBank fusion of >= 2 WBPS genes), with relation"),
    "tsol_gb_original_crosswalk": (("01 data", "data/proteomes/tsol_gb__tsol_wbps.crosswalk.tsv"), "GenBank gene(s) linked by the ORIGINAL locus-tag crosswalk"),
    "crosswalk_changed": (M11C, "validated counterpart differs from the original locus-tag link"),
    "uniprot_acc": (M11C, "UniProtKB accession (UP001732900, GenBank-annotation proteome) of the validated 1:1 GenBank partner"),
    "oaf_unit_bearing": (M10, "1 = OAF unit-bearing gene (count_class OAF_only or OAF_oncA_mixed) = member of the oncosphere-antigen family"),
    "oncA_like_unit_bearing": (M10, "1 = oncA-like unit-bearing gene (oncA_like_only or OAF_oncA_mixed); overlaps oaf_unit_bearing by the mixed genes"),
    "family_class_r1": (M10, "module-10 round-1 family_class (OAF_member, OAF_oncA_mixed, oncA_like, family_associated_noFnIII, generic_FnIII, FnIII_ambiguous, none)"),
    "family_class_r0": (("11 integration", "results/integrated/antigen_family_reconciliation.tsv"), "round-0 module-10 class (whole-protein test) for comparison"),
    "family_architecture_r1": (M10, "unit architecture of the round-1 rule (OAF_only = no other unit type; OAF_plus_generic_FnIII; ...); NB an architecture, not the count class"),
    "canonical_small_antigen": (M10, "round-1 flag: canonical small-antigen architecture"),
    "family_unit_order": (M10, "order of FnIII-like unit classes along the protein"),
    "family_integrity_flags": (M10, "possible_split_model / possible_merged_model / unit_truncated / fragment / mixed_group_units"),
    "family_named_type_call": (M10, "similarity label to a named antigen type (18K, 16K, 45W, Tso31, EG95, oncB, divergent_unnamed)"),
    "family_loci_r1": (M10, "round-1 module-10 family loci (locus_membership_r1*.tsv) overlapping a CDS block on the same strand, with class"),
    "protein_length": (M08, "WBPS19 protein length (aa)"), "starts_with_met": (M08, "1 if the WBPS19 protein starts with Met"),
    "model_quality_flags": (M11, "no_initiator_Met; adjacent same-family neighbour (possible split model); GenBank model differs; no validated GenBank counterpart; selected model differs from WBPS19 (source); model_unresolved_by_RNA; model_needs_manual_review; for locus rows the module-10 source and integrity flags"),
    "families": (M11R, "adhesion families (';', config precedence); taeniid_onco_antigen only for OAF unit-bearing genes"),
    "family_evidence": (M11R, "family:evidence (pfam_ga, ipr_other, oaf_canonical, pfam_subga)"),
    "primary_family": (M11R, "one additive family (precedence among high-confidence families)"),
    "primary_tier": (M11R, "tier of the primary family"),
    "evidence_level": (M11R, "best evidence class of the gene"),
    "high_conf_families": (M11R, "families with pfam_ga / ipr_other / oaf_canonical evidence"),
    "architecture": (M08, "domain architecture string (SP, domains in order, TM, GPI; * InterPro-only, ? sub-GA; OncoAg = OAF region)"),
    "architecture_class": (M11R, "rule-based class (40_topology_classify.py rules, imported verbatim)"),
    "uncertain_reason": (M11R, "why architecture_class is 'uncertain'"), "catalytic_domains": (M11R, "catalytic signalling domains (Pfam)"),
    "in_permissive": (M11R, "1 = permissive adhesome (>= 1 non-legacy family, any evidence)"),
    "in_strict": (M11R, "1 = strict adhesome, T. SOLIUM GENE-LEVEL TOPOLOGY of module 08 (TMbed + DeepSig + PredGPI): high-confidence family AND strict architecture class"),
    "in_strict_uniform": (M11R, "1 = strict adhesome, UNIFORM CROSS-SPECIES TOPOLOGY (DeepSig + Kyte-Doolittle); the definition of every cross-species range"),
    "in_strict_module08": (M08, "strict call of module 08 (round-0 OAF definition)"),
    "in_permissive_module08": (M08, "gene was in the module-08 permissive table"),
    "architecture_class_module08": (M08, "module-08 class (round-0 OAF definition)"),
    "uniform_pipeline": (M08, "0 = reached InterProScan only through the T. solium secretome route (excluded from cross-species counts)"),
    "sp_deepsig": (M08, "DeepSig 1.2.5 signal peptide"), "sp_tmbed": (M08, "TMbed 1.0.2 signal peptide"),
    "n_sp_tools": (M08, "number of local SP predictors calling an SP (0-2)"),
    "sp_call": (M08, "yes (>= 1 tool) / no / unknown (no Met, no SP call)"), "n_tm": (M08, "TM segments outside the SP"),
    "tm_segments": (M08, "TM segments start-end + TMbed orientation"), "tm_source": (M08, "TMbed / KD_hydropathy_fallback"),
    "gpi_call": (M08, "PredGPI >= 0.70 and SP"), "topology_class": (M08, "secreted / gpi_anchored / type_I_single_pass / ... (WBPS19 model)"),
    "surface_candidate": (M11R, "LEGACY NAME: adhesion-type domain predicted extracellular (prediction from topology; not localisation)"),
    "sp_call_conservative": (M11R, "SP only if both local tools, or one + UniProt SignalP (validated crosswalk)"),
    "topology_class_conservative": (M11R, "topology with the conservative SP call"),
    "surface_candidate_conservative": (M11R, "LEGACY NAME: adhesion-type domain predicted extracellular with the conservative SP call (prediction; not localisation)"),
    "surface_candidate_module08": (M08, "LEGACY NAME: module-08 prediction 'adhesion-type domain extracellular' (round-0 OAF / crosswalk)"),
    "protein_length_effective": (M11, "length (aa) of the selected model (WP-E rows: protein_length_selected; other genes: WBPS19 protein_length)"),
    "sp_effective": (M11, "SP call of the selected model: WP-E selected-protein call for family rows whose selected protein differs from WBPS19, for family genes outside the adhesome and for locus rows; module-08 sp_call otherwise; not_applicable_no_model for locus rows without a model"),
    "topology_class_effective": (M11, "module-08 topology class of the selected model (same source rule as sp_effective)"),
    "secretion_prediction_effective": (M11, "plain-language secretion / anchor prediction of the selected model (predicted secreted / GPI-anchored / membrane / no signal peptide predicted / unknown); a prediction, not localisation; for round-2 fragments / unresolved models the gene-model wording (no signal-peptide or anchor call)"),
    "surface_candidate_effective": (M11, "LEGACY NAME, meaning 'adhesion-type domain predicted extracellular' on the SELECTED model (prediction, not localisation): for adhesome rows whose selected protein differs from WBPS19, module-08 topo()/surf() on the selected protein with its OAF / oncA-like unit midpoints; otherwise surface_candidate; not_applicable outside the adhesome; the marker not_called_fragment / not_presented_unresolved for round-2 fragments and unresolved models (no call)"),
    "wbps19_columns_caveat": (M11, "non-empty when the selected protein differs from the WBPS19 protein: expression (TPM, egg evidence, activation), host-similarity, orthology and cross-species columns of the row were computed on the WBPS19 protein / transcript (with the WP-E reliability statement)"),
    "hog_N0": (M09, "root HOG / orthogroup"), "og": (M09, "orthogroup"), "phyletic_class": (M09, "orthogroup-based phyletic class"),
    "phyletic_support": (M09, "complete / one_missing / patchy"), "phyletic_class_blast": (M09, "DIAMOND presence/absence class"),
    "phyletic_class_robust": (M09, "older of orthogroup and DIAMOND classes (use for lineage claims)"),
    "missing_expected_species": (M09, "expected species lacking the gene"), "n_species": (M09, "species in the orthogroup"),
    "expansion_flag": (M09, "Tsolium / taeniid_lineage / lineage_specific_multicopy (CAFE5 nomination + rules; not a call)"),
    "expansion_artefact_check": (M09, "split-gene / tandem / dispersed verdict"), "hsap_orthologues": (M09, "human OrthoFinder orthologues"),
    "sscr_orthologues": (M09, "pig OrthoFinder orthologues"), "phyletic_missing_species_flag": (M11, "readable version of phyletic_support"),
    "host_similarity_class": (M09H, "module-09 class: no_detectable_host_homologue (no hit E <= 1e-5 at the search sensitivity used) / remote_domain_level / moderate / high_identity_full_length"),
    "host_best_hit": (M09H, "best host hit accession"), "host_best_symbol": (M09H, "best host hit gene symbol"),
    "hsap_best_hit_acc": (M09H, "best human hit"), "hsap_best_hit_symbol": (M09H, "symbol"), "hsap_pident": (M09H, "identity (%)"),
    "hsap_qcov": (M09H, "query coverage (%)"), "hsap_scov": (M09H, "subject coverage (%)"), "hsap_evalue": (M09H, "E-value"),
    "sscr_best_hit_acc": (M09H, "best pig hit"), "sscr_best_hit_symbol": (M09H, "symbol"), "sscr_pident": (M09H, "identity (%)"),
    "sscr_qcov": (M09H, "query coverage (%)"), "sscr_scov": (M09H, "subject coverage (%)"), "sscr_evalue": (M09H, "E-value"),
    "max_longest_exact_peptide_aa": (M09H, "longest identical peptide shared with either host (aa)"),
    "max_shared_9mers_complex": (M09H, "shared complex 9-mers (>= 5 distinct residues)"),
    "peptide_sharing_beyond_null": (M09H, "exceeds shuffled-proteome maxima (crude indicator, not an epitope prediction)"),
    "flag_high_identity_segment": (M09H, "high-identity aligned segment flag"),
    "screen_root_og_taeniid_restricted_multicopy": (M09S, "the gene's root orthogroup is one of the Taeniidae-restricted multi-copy root orthogroups of the family-agnostic screen (yes/no)"),
    "screen_root_og_rank_by_taeniid_copies": (M09S, "rank/total of the gene's root orthogroup among the Taeniidae-restricted multi-copy root orthogroups by total taeniid copies (filter all)"),
    "screen_restricted_secretory_family": (M09S, "selection and assessment of the gene's root orthogroup in taeniid_restricted_secretory_families.tsv (empty if not listed)"),
    "host_interface_panel_families": (M14, "host-interface comparator panel families of the gene (Pfam GA signatures; context, not adhesome)"),
    "host_interface_panel_groups": (M14, "panel group(s): host_interface / adhesion_candidate_not_in_config / junction_context / moonlighting_context"),
    "max_stage_group_CROSS_STUDY": (M06, "stage group of maximum mean TPM (cross-study, confounded)"), "max_mean_TPM": (M06, "its TPM"),
    "egg_rna_evidence": (M06E, "RECOMMENDED egg evidence: spliced_replicated_strong / spliced_replicated / spliced_one_library / no_spliced_read_multiexon (not detected; NOT evidence of absence) / not_assessable_single_exon / not_assessable"),
    "egg_spliced_unique_frag_rep1": (M06E, "unique spliced fragments on annotated introns, egg library 1 (SRR14668032)"),
    "egg_spliced_unique_frag_rep2": (M06E, "unique spliced fragments on annotated introns, egg library 2 (SRR14668033)"),
    "egg_evidence_class": (M06E, "nine-class scale (a, b1, b2, c1, c2, d, e1, e, f); read ONLY with egg_evidence_class_recommended_use"),
    "egg_evidence_class_recommended_use": (M06E, "yes = the class counts as RNA evidence (a, b1, b2); no = c1, c2, d (unspliced coverage, of the order the null predicts), e1, e, f"),
    "egg_contamination_flag": (M06E, "host-contamination screen flag (descriptive)"),
    "egg_TPM_rep1_not_evidence": (M06E, "salmon TPM, egg library 1: raw value, " + NE + " (signal mostly genomic DNA)"),
    "egg_TPM_rep2_not_evidence": (M06E, "salmon TPM, egg library 2: raw value, " + NE),
    "activation_responsive": (M06A, "yes/no: union-BH padj < 0.05 of the |LFC| > 1 test in >= 1 of the 6 successive-phase contrasts (PRE vs NC, EV vs PRE, POST vs EV in each taurocholate arm); not_tested = filtered out by module 06; describes an in-vitro culture series of pooled cysts"),
    "activation_direction": (M06A, "up / down / mixed (sign of shrunken LFC in significant contrasts)"),
    "activation_up_contrasts": (M06A, "contrasts with significant induction"), "activation_down_contrasts": (M06A, "contrasts with significant repression"),
    "activation_min_padj_union": (M06A, "smallest union-BH padj over the 6 contrasts (within-T. solium culture series)"),
    "taurocholate_responsive": (M06A, "same rule on the 3 TA+ vs TA- contrasts; separate flag"),
    "scolex_vs_bladderwall_lfc1": (M06D, "scolex_up / bladderwall_up / ns: padj_lfc1 < 0.05 (|LFC| > 1 test) of scolex_vs_vesicular (unpaired; pairing not verifiable)"),
    "salmon_collapsed_onto": (M06, "salmon collapsed this gene onto an identical retained gene (stage TPM and activation are those of the retained gene)"),
    "expression_reliability_flag": (M11, "why expression values of this row need care (WP-E: WBPS19 transcript contradicted by RNA or differing from the selected model -> salmon TPM unreliable; collapsed; no spliced read = not evidence of absence)"),
    "expression_note": (M11, "study-level caveats of the expression data"),
    "readcn_target": (M12, "read-depth target overlapping the row (locus CDS union of module 12) or not_measured"),
    "readcn_call": (M12, "module-12 copy-number call / uncertainty statement of that target"),
    "readcn_context": (M12, "overlapping context targets (contig, array window, tandem unit) with their five-library median ratio"),
    "readcn_median_5lib": (M12, "five-library median depth ratio (1.0 = single-copy BUSCO depth)"),
    "readcn_min_5lib": (M12, "minimum over the five interpretable libraries"), "readcn_max_5lib": (M12, "maximum over the five interpretable libraries"),
    "readcn_single_copy_all": (M12, "single copy in all libraries"), "readcn_ge1_5_all_five": (M12, ">= 1.5x in all five interpretable libraries"),
    "readvar_sites_illumina": (M12V, "distinct variable sites within the row span called in the three Illumina runs (only rows with a read-depth target)"),
    "readvar_n_PSV_candidate": (M12V, "of these, sites classed PSV_candidate (paralogous variation in collapsed sequence) in >= 1 Illumina run"),
    "readvar_n_polymorphic_single_copy": (M12V, "sites classed polymorphic_single_copy in >= 1 Illumina run"),
    "readvar_n_fixed_alt": (M12V, "sites classed fixed_alt in >= 1 Illumina run"),
    "readvar_n_sample_specific_in_collapsed": (M12V, "sites classed sample_specific_in_collapsed in >= 1 Illumina run"),
    "readvar_n_fixed_mex_vs_peru": (M12V, "candidate fixed Mexico-vs-Peru differences (site_fixed_mex_vs_peru)"),
    "locus_data_status": (LOC, "which assemblies have fixed-rule loci (complete (4/4 assemblies), or partial: the rest pending_phase_B)"),
    "wbps_protein": (("01 data", "data/proteomes/tsol_wbps.longest_isoform.faa"), "WBPS19 protein sequence"),
}
PATTERNS = [
    (r"mean_TPM__(egg)", M06, "mean salmon TPM in stage group {0}: raw value, " + NE),
    (r"mean_TPM__(.+)", M06, "mean salmon TPM (lengthScaledTPM) in stage group {0}"),
    (r"xspecies_oncosphere_call__(.+)", M13, "descriptive oncosphere-stage call of the {0} orthologue(s) (2-fold rule; n = 1 per stage; transfers to a subfamily, not a gene)"),
    (r"cds_maps_to__(.+)", ("11 integration (join_loci.py; minimap2 -x splice:hq)", "results/integrated/work/assembly_map/"),
     "WBPS sequence of the row aligns to assembly {0}: yes (>= 50 % of query aligned) / partial / no / not_placed"),
    (r"cds_map_identity__(.+)", ("11 integration (join_loci.py)", "results/integrated/work/assembly_map/"), "alignment identity (1 - NM / aligned length) on assembly {0}"),
    (r"locus_ids__(.+)", LOC, "all genome-wide loci overlapping the row on assembly {0} (pending_phase_B until its fixed-rule loci_final exists)"),
    (r"locus_best__(.+)", LOC, "best overlapping locus (highest chained bits), assembly {0}"),
    (r"locus_family__(.+)", LOC, "family of the best locus = family_locus of the fixed-rule table: the adhesion family whose Pfam domain is found on the translated locus at the gathering threshold, or the module-10 unit rule on the locus protein (taeniid_onco_antigen = OAF; oncA-like FnIII group, raw value oncA_like_fn3); family_unconfirmed otherwise; assembly {0}; the library score-vote label (library_vote_*) is never read"),
    (r"locus_family_basis__(.+)", LOC, "basis of locus_family: pfam_domain / oaf_unit_rule / oncA_like_unit_rule / none, best locus, assembly {0}"),
    (r"locus_annotation_status__(.+)", LOC, "annotated / partially_annotated / novel / not_applicable_no_annotation (assembly without gene models), assembly {0}"),
    (r"locus_n_nonself_targets__(.+)", LOC, "supporting non-T. solium library proteins, assembly {0}"),
    (r"locus_best_tcov__(.+)", LOC, "best chained target coverage, assembly {0}"),
    (r"locus_best_evalue__(.+)", LOC, "best chain E-value, assembly {0}"),
    (r"locus_high_confidence__(.+)", LOC, "high_confidence of the best locus (validate_loci support rule v1, column of the fixed-rule table; never recomputed), assembly {0}"),
    (r"locus_in_domain_confirmed_set__(.+)", LOC, "yes if any overlapping locus is in the domain_confirmed_set (high_confidence AND a family domain found on the locus), assembly {0}"),
    (r"locus_flags__(.+)", LOC, "QC flags of the best locus, assembly {0}"),
    (r"locus_overlap__(.+)", LOC, "yes / no / row_not_placed_on_assembly / pending_phase_B: a locus overlaps the row on assembly {0}"),
    (r"locus_presence__(.+)", XA, "cross-assembly state of the row's best WBPS locus in assembly {0}: present / present_degraded / absent / not_assessable, written '<state> [reciprocal_wga_r2]' (never a boolean; not a statement about isolates); no_wbps_locus if the row has none; pending_phase_B if assembly {0} is not yet in the presence matrix"),
]


def main():
    cols = pd.read_csv(OUT / "tsol_adhesome_master.tsv", sep="\t", nrows=0).columns
    rows, missing = [], []
    for c in cols:
        if c in D:
            (mod, f), desc = D[c]
        else:
            for pat, (mod, f), desc in PATTERNS:
                m = re.fullmatch(pat, c)
                if m:
                    desc = desc.format(m.group(1)); break
            else:
                missing.append(c); continue
        rows.append(dict(column=c, description=desc, source_module=mod, source_file=f))
    if missing:
        raise SystemExit(f"undocumented master columns: {missing}")
    write_tsv(pd.DataFrame(rows), OUT / "tsol_adhesome_master.data_dictionary.tsv")
    print(f"{len(rows)} columns documented", file=sys.stderr)


if __name__ == "__main__":
    main()
