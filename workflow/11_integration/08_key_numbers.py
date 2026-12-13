#!/usr/bin/env python
"""results/integrated/key_numbers.tsv: every number a manuscript would quote, READ from the source tables by code.

Columns: name, value, definition, source_file, script, status, definition_set, key_table, module_status.
  key_table       `integrated` for module 11's own keys; otherwise the module key table the row was IMPORTED from BY
                  REFERENCE at run time (round 2, single source of truth): results/antigen_family/r2_key_numbers.tsv,
                  results/read_based/..., results/integrated/gene_models/..., results/conservation/...,
                  results/loci_next/..., results/structure/r2_key_numbers.tsv, results/expression/r2_egg_splice_key_numbers.tsv
                  (module 06, egg splice evidence on the selected gene models, S-006; columns key/source read as
                  name/source_file). Imported rows keep the module's NAME,
                  value, definition and source_file; a name collision between tables, a duplicated name or an empty value
                  stops the run; module rows whose own status says superseded / withdrawn are not imported. sha256 and
                  row counts of the imported tables: results/integrated/key_numbers_imports.tsv.
  module_status   the module table's own status cell (read-based table: ok / range / set / text ...), '' otherwise.
  status          ok | pending (data not yet available) | from_report_text (the number exists only in a team's
                  markdown note; source_file is that note) | legacy_rule (descriptive legacy threshold rule, not a
                  finding) | external_literal (a number from outside the repository, e.g. the 2024 draft) |
                  withdrawn (round-0 value of a claim withdrawn in round 1, read from the change / removed-key tables
                  or a superseded table, or a current key whose statement is withdrawn; quoted only in the 'claims
                  withdrawn' and 'old -> new' sections of SYNTHESIS). Status changes of existing keys (withdrawn /
                  legacy_rule) are made in STATUS_OVERRIDES, which appends the reason to the definition.
Order: this step reads only STATIC sources of later steps (response_to_reviewers.src.tsv, summary_number_claims.tsv,
numbers_lint_allowlist.tsv, manifests/integration_summary_fixes.tsv), never their outputs, so 08 -> 10 -> 11 -> 12 has
no cycle; the summary-lint statistics of a run are quoted only by 12_render_response.py.
  definition_set  which definition a count/rate uses (R3-31): tsol_topology (module-08 gene-level topology, T. solium
                  only), uniform_xspecies (uniform DeepSig + Kyte-Doolittle topology on the cross-species set),
                  permissive_all (all permissive T. solium genes), permissive_xspecies (cross-species set: T. solium
                  secretome-only InterPro genes excluded), membership (family membership count; identical under every
                  adhesome definition), na
Withdrawn in round 1 (team scope/stats): rank-test p/q values, standardised scores, the effect-size statistic and the
outlier flag (all withdrawn) of cross-species comparisons, the 21 enrichment tests; (team expression) the TPM >= 1 egg flag, exon-RPM
egg evidence and the 5-contrast activation rule; the candidate tiers. Their keys are listed with the reason in
results/integrated/key_numbers_removed.tsv; key_numbers_changes.tsv lists old -> new for every key that changed,
against the frozen round-0 table (config/frozen/round0_baseline/key_numbers.tsv, sha256-checked on load; S3-02).
Clean state (S3-01): this step never reads its own outputs. The round-0 values quoted by the withdrawn_r0__* keys are
taken from the removed / changed tables computed IN MEMORY from the final key set (deferred values, filled in after all
keys exist), so a run on an empty results/integrated/ gives the same bytes as a re-run.
"""
import csv
import hashlib
import json
import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
from intlib import (ADH, AF, COUNTING_RULE, EXPR, GENEMODELS, HOSTCLS, HOSTIF, LINEAGE, LOCN, LOCV, MAN, ORTH, OUT, READS,  # noqa: E402
                    REPO, TAEN, TAGS, family_class_counts, frozen, issue_counts, load_family_union, read_input,
                    summary_fixes, top_level_issues, tso45_4b_occurrences, tsv, write_tsv)
import intlib  # noqa: E402

ROWS = []
SCRIPT = "workflow/11_integration/08_key_numbers.py"
PENDING_B = "pending_phase_B"     # interim value/status of a locus key whose assembly or control is phase B
LOCUS_DATASETS = ["tsol_wbps", "tsol_mex", "tsol_hua", "tsol_pun"]
R0_KEYS = intlib.FROZEN / intlib.R0_KEYS      # frozen round-0 key table (tracked; sha256-checked by intlib.frozen)
CR = "results/integrated/antigen_family_counts_by_species.tsv"
OTHERFLAT_ = ["hmic", "mcor", "sman", "smed", "mlig"]


def K(name, value, definition, source, status="ok", dset="na"):
    if isinstance(value, (float, np.floating)):
        value = float(value)
        value = int(value) if value.is_integer() and abs(value) > 1 else round(value, 4)
    if isinstance(value, (np.integer,)):
        value = int(value)
    if isinstance(value, (bool, np.bool_)):
        value = str(bool(value))
    ROWS.append(dict(name=name, value=value, definition=definition, source_file=source, script=SCRIPT, status=status,
                     definition_set=dset, key_table="integrated", module_status=""))


def fmt_range(a, b, d=1):
    return f"{a:.{d}f}-{b:.{d}f}"


def nN(mask, n_of=None):
    return f"{int(mask.sum())} / {len(mask) if n_of is None else n_of}"


def main():
    rel = lambda p: intlib.logical(p)  # noqa: E731  (logical repository-relative path; S3-01 override)
    # ================================================================== data
    ps = tsv(MAN / "data_proteome_summary.tsv").set_index("species_tag")
    NG = ps.n_longest_isoform.to_dict()
    K("genes_tsol_wbps", ps.loc["tsol_wbps", "n_longest_isoform"], "WBPS19 PRJNA170813 protein-coding genes (one protein per gene)", "manifests/data_proteome_summary.tsv")
    K("genes_tsol_gb", ps.loc["tsol_gb", "n_longest_isoform"], "GenBank annotation of GCA_001870725.1, genes", "manifests/data_proteome_summary.tsv")
    K("n_gene_sets", len(ps), "one-protein-per-gene sets compared (13 flatworm + human + pig; T. solium twice)", "manifests/data_proteome_summary.tsv")
    oq = tsv(ORTH / "orthofinder_qc_overall.tsv").set_index("statistic").value
    nsp = oq.get("Number of species")
    K("n_species_orthology", nsp if nsp is not None else 14, "species in OrthoFinder (T. solium WBPS only)", "results/orthology/orthofinder_qc_overall.tsv")
    smp = tsv(MAN / "rnaseq_samples.tsv"); inc = smp[smp.included == "yes"]
    K("rnaseq_runs", len(inc), "public T. solium RNA-seq runs quantified (all in INSDC)", "manifests/rnaseq_samples.tsv")
    for sg, n in inc.stage_group.value_counts().sort_index().items():
        K(f"rnaseq_runs__{sg}", n, f"runs in stage group {sg}", "manifests/rnaseq_samples.tsv")
    qc = tsv(EXPR / "qc_summary.tsv")
    egg = qc[qc.run.isin(inc[inc.stage_group == "egg"].run)] if "run" in qc.columns else qc.iloc[0:0]
    mcol = next((c for c in qc.columns if "mapping" in c.lower() and "pct" in c.lower()), None)
    if len(egg) and mcol:
        K("egg_salmon_mapping_pct_range", fmt_range(egg[mcol].min(), egg[mcol].max()), "salmon mapping rate of the 2 egg libraries (%)", rel(EXPR / "qc_summary.tsv"))
    aq = tsv(REPO / "results/assembly_qc/completeness.tsv")
    for _, r in aq[aq.lineage == "metazoa_odb12"].iterrows():
        K(f"assembly_size_mb__{r.genome}", round(r.total_bp / 1e6, 1), f"assembly size (Mb), {r.assembly}", "results/assembly_qc/completeness.tsv")
        K(f"assembly_n50_kb__{r.genome}", round(r.n50 / 1e3, 1), f"N50 (kb), {r.assembly}", "results/assembly_qc/completeness.tsv")
        K(f"assembly_n_seqs__{r.genome}", r.n_sequences, f"sequences, {r.assembly}", "results/assembly_qc/completeness.tsv")
        K(f"assembly_complete_pct_odb12__{r.genome}", r.complete_pct, "compleasm genome mode, metazoa_odb12, complete %", "results/assembly_qc/completeness.tsv")
    pc = tsv(ADH / "proteome_completeness.tsv").set_index("species_tag")
    K("proteome_complete_pct__tsol_wbps", pc.loc["tsol_wbps", "busco_C"], "compleasm protein mode, metazoa_odb12, complete % (WBPS gene set)", "results/adhesome/proteome_completeness.tsv")
    tae = pc.loc[TAEN, "busco_C"]
    K("proteome_complete_pct_range__Taeniidae", fmt_range(tae.min(), tae.max(), 0), "complete % range, 7 Taeniidae gene sets (metazoa_odb12)", "results/adhesome/proteome_completeness.tsv")
    K("proteome_duplicated_pct__mlig", pc.loc["mlig", "busco_D"], "M. lignano duplicated % (redundant gene set)", "results/adhesome/proteome_completeness.tsv")
    fco = read_input("flatworm_core")
    loo = fco[fco.core_definition.str.startswith("loo")].set_index("species_tag")
    K("flatworm_core_complete_pct__tsol_wbps", round(100 * loo.frac_complete_SD["tsol_wbps"], 1), "leave-one-out flatworm core set, complete (single + duplicated) %, T. solium WBPS", "results/adhesome/flatworm_core_completeness.tsv")
    tl = loo.loc[[t for t in TAEN if t in loo.index], "frac_complete_SD"] * 100
    K("flatworm_core_complete_pct_range__Taeniidae", fmt_range(tl.min(), tl.max(), 0), "flatworm core complete % range, 7 Taeniidae gene sets", "results/adhesome/flatworm_core_completeness.tsv")
    sp = read_input("species_policy").set_index("tag")
    K("species_policy__mlig", sp.count_unit.get("mlig", ""), "M. lignano count unit in comparisons (species policy)", "workflow/08_adhesome/species_policy.tsv")
    # ================================================================== library (S3-05: read from the JSON records of
    # workflow/02_library, not parsed from manifests/library_summary.md prose)
    la = json.loads((MAN / "library_assemble_stats.json").read_text())
    lc = json.loads((MAN / "library_cluster_stats.json").read_text())
    asrc, csrc_ = "manifests/library_assemble_stats.json", "manifests/library_cluster_stats.json"
    K("library_accessions", int(la["main"]), "UniProtKB 2026_04 reference library, accessions (T. solium removed; JSON field main)", asrc)
    K("library_nr100", int(lc["nr100"]["unique_sequences"]), "unique sequences (nr100)", csrc_)
    K("library_c90", int(lc["90"]["representatives"]), "90 % identity representatives", csrc_)
    K("library_c70", int(lc["70"]["representatives"]), "70 % identity representatives", csrc_)
    K("library_c50", int(lc["50"]["representatives"]), "50 % identity representatives (production search library)", csrc_)
    K("library_self_set", int(la["self"]), "T. solium UniProt entries searched separately (self set, taxid 6204)", asrc)
    K("draft2024_library_size", 1066030, "2024 draft library (keyword-defined; release/queries not recorded)", "2024 draft manuscript, Table 2 (not in the repository)", "external_literal")
    K("draft2024_filtered_hsps", 228995, "2024 draft: filtered HSPs over 3 assemblies", "2024 draft manuscript, Results (not in the repository)", "external_literal")
    # integrin_pfam_* (PF20805/6 entry counts) existed only as prose in config/adhesion_families.README.md (no table):
    # dropped in round 2 (S3-05 strict lint; key_numbers_removed.tsv)
    # ================================================================== crosswalk
    cw = tsv(OUT / "crosswalk_validation_summary.tsv").set_index("metric")
    for m in ["locus_tag_links_to_existing_wbps_gene", "locus_tag_links_confirmed", "locus_tag_links_wrong_or_incomplete",
              "locus_tag_links_wrong", "locus_tag_links_partial_gb_spans_multiple_wbps_genes", "locus_tag_links_uncertain_paralog",
              "wbps_genes_counterpart_changed_vs_original", "relation:identical", "relation:new_link", "relation:no_wbps_counterpart"]:
        K(f"crosswalk__{m.replace(':', '_')}", cw.loc[m, "n"], f"GenBank<->WBPS crosswalk: {m} (n)", "results/integrated/crosswalk_validation_summary.tsv")
    K("crosswalk_error_rate_pct", round(100 * cw.loc["locus_tag_links_wrong_or_incomplete", "fraction"], 2),
      "% of locus-tag links that are wrong or incomplete (sequence + genomic position)", "results/integrated/crosswalk_validation_summary.tsv")

    # ================================================================== family membership (counting rule)
    U = load_family_union()
    fc = family_class_counts(U).set_index("tag").reindex(TAGS, fill_value=0)
    K("family_counting_rule", "one gene = one class (OAF_only / OAF_oncA_mixed / oncA_like_only)", COUNTING_RULE, "workflow/11_integration/intlib.py")
    for t in TAGS:
        c = fc.loc[t]; ng = NG[t]
        d = f" ({t}; module-10 round-1 unit rule; {COUNTING_RULE.split(':')[0]})"
        K(f"oaf_members__{t}", c.OAF_unit_bearing, "OAF unit-bearing genes = OAF_only + OAF_oncA_mixed (the family's gene count)" + d, CR, dset="membership")
        K(f"oaf_only__{t}", c.OAF_only, "OAF_only genes (>= 1 OAF unit, no oncA-like unit; family_class OAF_member)" + d, CR, dset="membership")
        K(f"oaf_oncA_mixed__{t}", c.OAF_oncA_mixed, "OAF_oncA_mixed genes (both unit types; counted ONCE; part of both unit-bearing counts)" + d, CR, dset="membership")
        K(f"oncA_like__{t}", c.oncA_like_only, "oncA-like-only genes (family_class oncA_like; not OAF)" + d, CR, dset="membership")
        K(f"oncA_like_unit_bearing__{t}", c.oncA_like_unit_bearing, "oncA-like unit-bearing genes = oncA_like_only + OAF_oncA_mixed (overlaps oaf_members by the mixed genes; never add the two)" + d, CR, dset="membership")
        K(f"family_union__{t}", c.union_members, "union = OAF_only + OAF_oncA_mixed + oncA_like_only (each gene once)" + d, CR, dset="membership")
        K(f"oaf_canonical_small_antigen__{t}", c.OAF_canonical_small_antigen, "OAF unit-bearing genes with the canonical small-antigen architecture" + d, CR, dset="membership")
        K(f"oaf_members_per10k__{t}", round(1e4 * c.OAF_unit_bearing / ng, 1), f"OAF unit-bearing genes per 10,000 genes ({t})", CR, dset="membership")
        K(f"oncA_like_unit_bearing_per10k__{t}", round(1e4 * c.oncA_like_unit_bearing / ng, 1), f"oncA-like unit-bearing genes per 10,000 genes ({t})", CR, dset="membership")
        K(f"family_union_per10k__{t}", round(1e4 * c.union_members / ng, 1), f"union per 10,000 genes ({t})", CR, dset="membership")
    K("family_associated_noFnIII__tsol_wbps", fc.loc["tsol_wbps"].family_associated_noFnIII, "T. solium WBPS genes of class family_associated_noFnIII (NOT members; listed separately)", CR)
    oaf_t = [fc.loc[t].OAF_unit_bearing for t in TAEN]
    K("oaf_members_range__Taeniidae", f"{min(oaf_t)}-{max(oaf_t)}", "OAF unit-bearing genes per Taeniidae proteome (7 gene sets)", CR, dset="membership")
    K("oaf_members_nontaeniid_gene_sets_detected", int(sum(fc.loc[t].OAF_unit_bearing > 0 for t in TAGS if t not in TAEN + ["tsol_gb"])),
      "non-taeniid gene sets (of 7) with >= 1 OAF unit-bearing gene (0 = not detected; see detection limit keys; never 'absent')", CR, dset="membership")
    ex = read_input("extra_species_counts")
    for r in ex[ex.level.isin(["proteome", "genome"])].itertuples():
        nm = f"{r.tag}_{r.level}" + ("" if r.assembly_or_annotation in (r.tag, "all_contigs") else "_" + r.assembly_or_annotation)
        K(f"oaf_members__extra__{nm}", int(r.OAF_total), f"round-1 extra species: OAF unit-bearing {'genes' if r.level == 'proteome' else 'loci'}, {r.species} ({r.assembly_or_annotation})", "results/antigen_family/extra_species_family_counts.tsv", dset="membership")
    rec = tsv(OUT / "antigen_family_reconciliation.tsv")
    K("oaf_reconciliation_union", len(rec), "T. solium genes called by any module or round (08 label, 09 rule, 10 round 0 / round 1, round-1 family locus over the CDS)", "results/integrated/antigen_family_reconciliation.tsv")
    for s_, n in rec.count_class.value_counts().sort_index().items():
        K(f"oaf_reconciliation__{s_}", n, f"of these, round-1 count class {s_}", "results/integrated/antigen_family_reconciliation.tsv")
    K("oaf_reconciliation_all_calls_agree", int((rec.n_calls == 4).sum()), "genes called (as OAF or oncA-like) by all four: module-08 label, module-09 rule, module-10 round 0, module-10 round 1", "results/integrated/antigen_family_reconciliation.tsv")
    afo = read_input("m09_antigen_check")
    K("oaf_members_module09__tsol_wbps", int(afo.family_member.astype(str).eq("True").sum()), "module-09 profile-rule members (superseded)", "results/orthology/antigen_family_check.tsv")
    m08 = read_input("m08_tsol")
    K("oaf_class_module08__tsol_wbps", int((m08.architecture_class == "taeniid_onco_antigen").sum()), "module-08 OAF architecture class (superseded)", "results/adhesome/tsol_adhesome_genes.tsv")
    gb = read_input("gb_concordance")
    K("oaf_gb_wbps_pairs_concordant", f"{int(gb.concordant.astype(str).eq('True').sum())}/{len(gb)}", "WBPS/GenBank gene pairs with the same round-1 class", "results/antigen_family/membership_wbps_gb_concordance.tsv")
    # ---- loci per genome
    cn = read_input("family_copy_number")
    for grp, k in (("OAF_all", "oaf"), ("oncA_like", "oncA_like")):
        x = cn[cn.group == grp].set_index("assembly_tag")
        for t in ["tsol_wbps", "tsol_mex", "tsol_hua", "tsol_pun", "tsag", "tasi", "tmul", "htae", "emul", "egra"]:
            if t in x.index:
                K(f"{k}_genome_loci__{t}", int(x.genome_loci_total[t]), f"module-10 round-1 {grp} miniprot loci in assembly {t} (all completeness classes; not a copy number)", "results/antigen_family/family_copy_number.tsv")
                K(f"{k}_genome_loci_complete__{t}", int(x.genome_loci_complete[t]), "of which complete ORFs", "results/antigen_family/family_copy_number.tsv")
                K(f"{k}_genome_orf_only_fragments__{t}", int(x.genome_orf_only_fragments[t]), f"{grp} ORF-only fragments in {t}", "results/antigen_family/family_copy_number.tsv")
    nt = tsv(AF / "oaf_named_type_counts_by_species.tsv").set_index("assembly_tag")
    for ty in ("18K", "16K", "45W", "Tso31", "EG95", "oncB", "OAF_divergent"):
        K(f"oaf_wbps_named_type_loci__{ty}", int(nt.loc["tsol_wbps", f"loci_{ty}"]), f"WBPS loci of named type {ty} (similarity label)", "results/antigen_family/oaf_named_type_counts_by_species.tsv")
    fl = read_input("family_loci_r0"); w = fl[(fl.assembly_tag == "tsol_wbps") & (fl.source == "miniprot")]
    # oaf_wbps_assessable_* (round-0 model labels of the 15 assessable loci; status withdrawn in round 1): removed in
    # round 2 (key_numbers_removed.tsv); the RNA-graded comparison is wpe_15loci__* / wpe_52curated__*
    M = tsv(OUT / "tsol_adhesome_master.tsv", low_memory=False)
    LR = M[M.row_type == "family_locus_without_gene_model"]
    K("oaf_wbps_loci_without_model", int(LR.oaf_unit_bearing.eq(1).sum()), "round-1 WBPS OAF loci overlapping no WBPS19 CDS on the same strand (master rows)", "results/integrated/tsol_adhesome_master.tsv")
    K("oncA_like_wbps_loci_without_model", int(LR.oncA_like_unit_bearing.eq(1).sum()), "round-1 WBPS oncA-like loci overlapping no WBPS19 CDS on the same strand", "results/integrated/tsol_adhesome_master.tsv")
    t18 = w[w.existing_model == "TsM_000390400"].iloc[0]
    K("tsol18_curated_length", int(t18.protein_length), "curated TSOL18 protein length (aa; module-10 model; same quantity as wpe_tsol18_curated_length_aa, checked equal in key_duplicate_quantity_audit.tsv)", "results/antigen_family/family_loci.tsv")
    # isolate_snv_* (assembly-based isolate SNVs; withdrawn in round 1): removed in round 2; read-backed keys read_*
    # ---- calibration of the unit rule (detection limit)
    dl = read_input("detection_limit")
    fz = dl[dl.rule == "frozen_rule_r1_family_rule"]
    fp = fz[fz.source == "frozen_rule_false_positive"].set_index("type")
    g = fp.loc["noncestode_generic_FnIII_units"]
    K("unit_rule_false_positives_generic_FnIII", f"{int(g.n_detected)}/{int(g.n)}", "frozen unit rule: non-cestode generic FnIII units called OAF or oncA-like", "results/antigen_family/detection_limit.tsv")
    for ty in ("reversed_OAF_oncA_reference_units", "shuffled_OAF_oncA_reference_units"):
        K(f"unit_rule_false_positives_{ty.split('_')[0]}", f"{int(fp.loc[ty, 'n_detected'])}/{int(fp.loc[ty, 'n'])}", f"frozen unit rule: {ty.replace('_', ' ')} called", "results/antigen_family/detection_limit.tsv")
    lim = fz[fz.source == "frozen_rule_simulation_limits"].set_index("type").loc["all_OAF_core"]
    K("unit_rule_recall90_subs_per_site", lim.subs_per_site_at_recall90, "substitutions per site up to which a simulated diverged OAF unit is recalled with 90 % probability", "results/antigen_family/detection_limit.tsv")
    K("unit_rule_recall50_subs_per_site", lim.subs_per_site_at_recall50, "... with 50 % probability", "results/antigen_family/detection_limit.tsv")
    K("unit_rule_recall90_identity_pct", lim.identity_at_recall90, "identity (%) at 90 % recall", "results/antigen_family/detection_limit.tsv")
    K("unit_rule_recall50_identity_pct", lim.identity_at_recall50, "identity (%) at 50 % recall", "results/antigen_family/detection_limit.tsv")
    eo = fz[(fz.source == "frozen_rule_expected_orthologue_recall") & (fz.type == "all_OAF_core")].set_index("split")
    for sp_, k in (("Taeniidae-Hymenolepididae", "hymenolepididae"), ("Taeniidae-Mesocestoididae", "mesocestoididae")):
        K(f"unit_rule_expected_subs_per_site__{k}", eo.loc[sp_, "expected_subs_per_site"], f"expected substitutions per site of such an orthologue at the {sp_} split (interval {eo.loc[sp_, 'expected_interval']})", "results/antigen_family/detection_limit.tsv")
    # unit_rule_predicted_recall__* / _18K__* (round-1 point values without an interval, e.g. 0.051): removed in round 2;
    # the recall is quoted only with its bootstrap interval (unit_rule_predicted_recall_pct__*, S1-10 / S3-15)
    # round 2 (WP2-A): specificity on units that did not set the floor (S1-09) and the recall statement with its
    # bootstrap interval (S1-10 / S3-15); values from module 10's r2_key_numbers.tsv
    r2k = read_input("af_r2_keys").set_index("name").value
    r2src = "results/antigen_family/r2_key_numbers.tsv"
    K("unit_rule_heldout_specificity__noncestode", r2k["r2_spec_i_loso_calls"], f"OAF calls / units of the five non-cestode species, each held out of the floor derivation in turn (one-sided 95 % upper bound {100 * float(r2k['r2_spec_i_loso_upper95']):.2f} %; r2_spec_i_loso_calls)", r2src)
    K("unit_rule_heldout_specificity__outgroup_gene_sets", r2k["r2_spec_iii_outgroup_calls"], f"OAF calls / FnIII units of five outgroup gene sets never used to build the rule (one-sided 95 % upper bound {100 * float(r2k['r2_spec_iii_outgroup_upper95']):.2f} %)", r2src)
    K("unit_rule_heldout_specificity__nontaeniid_cestodes", r2k["r2_spec_iv_cestode_calls"], f"OAF calls / FnIII units of five non-taeniid cestode proteomes, frozen rule (one-sided 95 % upper bound {100 * float(r2k['r2_spec_iv_cestode_upper95']):.2f} %; an observation, not provably false calls)", r2src)
    K("unit_rule_predicted_recall_pct__hymenolepididae", f"{r2k['r2_recall_TaeHym_point_pct']} % (95 % bootstrap interval {r2k['r2_recall_TaeHym_boot95_pct']} %)", "predicted recall of an OAF orthologue at the Taeniidae-Hymenolepididae split at the family's median rate, with its species-pair cluster bootstrap interval (never quoted without the interval)", r2src)
    K("unit_rule_predicted_recall_pct__mesocestoididae", f"{r2k['r2_recall_TaeMes_point_pct']} % (95 % bootstrap interval {r2k['r2_recall_TaeMes_boot95_pct']} %)", "predicted recall at the Taeniidae-Mesocestoididae split at the median rate, with its bootstrap interval", r2src)
    dsc = read_input("fn3_discreteness").set_index("group")
    for gname in dsc.index:
        K(f"unit_discreteness_bits__{gname}", dsc.L_G_bits[gname], f"level (bits) at which a non-cestode unit joins the {gname} unit group (discreteness)", "results/antigen_family/fn3_group_discreteness.tsv")
    # ---- phylogeny / synteny
    ph = read_input("phylo_stability")
    ref = ph[ph.clade_kind == "reference"]
    K("phylogeny_runs", int(ref.n_runs.max()), "tree runs (3 aligners x 2 trimmings + LG+C20 PMSF)", "results/antigen_family/phylogeny_r1_clade_stability.tsv")
    K("phylogeny_reference_clades_stable", f"{int(ref.stable.astype(str).eq('True').sum())}/{len(ref)}", "predefined reference clades stable in all runs", "results/antigen_family/phylogeny_r1_clade_stability.tsv")
    K("phylogeny_reference_clades_stable_names", ", ".join(sorted(ref[ref.stable.astype(str) == "True"].clade)), "stable predefined clades", "results/antigen_family/phylogeny_r1_clade_stability.tsv")
    c18 = ref[ref.clade == "18K"].iloc[0]
    K("phylogeny_18K_clade", f"{c18.verdict} ({int(c18.n_runs_recovered)}/{int(c18.n_runs)} runs; min UFBoot {c18.min_ufb})", "18-kDa clade verdict", "results/antigen_family/phylogeny_r1_clade_stability.tsv")
    K("phylogeny_18K_clade_runs_recovered", int(c18.n_runs_recovered), "tree runs in which the predefined 18-kDa clade is recovered", "results/antigen_family/phylogeny_r1_clade_stability.tsv")
    K("phylogeny_18K_clade_runs_total", int(c18.n_runs), "tree runs examined for the 18-kDa clade", "results/antigen_family/phylogeny_r1_clade_stability.tsv")
    K("phylogeny_18K_clade_min_ufboot", int(c18.min_ufb) if float(c18.min_ufb).is_integer() else c18.min_ufb, "lowest UFBoot support of the 18-kDa clade over the runs (stability needs SH-aLRT >= 80 and UFBoot >= 95 in every run: 40_phylogeny_r1.py defaults --stable-sh / --stable-ufb)", "results/antigen_family/phylogeny_r1_clade_stability.tsv")
    sg = read_input("synteny_groups")
    pos = sg[sg.evidence_strength.isin(["strong", "moderate", "reference"])]
    K("synteny_groups_positional", int(pos.synteny_group.nunique()), "synteny groups with positional evidence (evidence_strength strong / moderate / reference only)", "results/antigen_family/synteny_groups.tsv")
    # S1-28 (round 2): genera are counted only over rows WITH positional evidence (the round-1 count used the group's
    # genera_with_OAF column over all rows, incl. inherited rows, and gave 3); table of module 10 (WP2-A)
    sp = read_input("synteny_positional_r2")
    multi = pd.to_numeric(sp.n_genera_positional_OAF, errors="coerce").fillna(0) >= 2
    K("synteny_groups_OAF_in_ge2_genera_positional", int(multi.sum()), "of the synteny groups with positional evidence, groups with OAF loci at rows with positional evidence (reference / strong / moderate) in >= 2 genera (" + ", ".join(sorted(sp.synteny_group[multi])) + ")", "results/antigen_family/r2_synteny_groups_positional.tsv")
    K("synteny_groups_all", int(sg.synteny_group.nunique()), "synteny groups of the module-10 table in all (every array, incl. arrays that could not be placed on T. multiceps coordinates, each its own group)", "results/antigen_family/synteny_groups.tsv")
    placed = sg[sg.evidence_strength != "unplaced"]
    K("synteny_groups_placed", int(placed.synteny_group.nunique()), "synteny groups placed on T. multiceps coordinates (evidence_strength other than unplaced; the family team's 'placed synteny groups')", "results/antigen_family/synteny_groups.tsv")
    K("synteny_groups_unplaced", int(sg.synteny_group.nunique() - placed.synteny_group.nunique()), "synteny groups consisting of an unplaced array only", "results/antigen_family/synteny_groups.tsv")
    # ---- To18 copies (C27)
    cp = read_input("type18_16_copies")
    x = cp[(cp.assembly_tag == "tmul") & (cp.type == "18K")].iloc[0]
    K("tmul_to18_genome_loci", int(x.n_genome_loci), "T. multiceps near-identical 18-kDa (To18)-type genome loci", "results/antigen_family/type18_type16_copies_by_species.tsv")
    arr = read_input("type18_16_arrays")
    a18 = arr[(arr.assembly_tag == "tmul") & (arr.type == "18K")].sort_values("n_loci", ascending=False).iloc[0]
    K("tmul_to18_palindromic_block", f"{int(a18.n_loci)} loci ({a18.strands.count('+')} + {a18.strands.count('-')}), {int(a18.n_gap_runs)} scaffold-gap runs", "largest T. multiceps To18 array (inverted halves; copy number 3 to the total depending on whether the palindrome is real)", "results/antigen_family/type18_type16_array_structure.tsv")
    K("tmul_to18_palindromic_block_loci", int(a18.n_loci), "To18-type loci in the largest T. multiceps To18 array (a palindromic block: two halves in opposite orientation)", "results/antigen_family/type18_type16_array_structure.tsv")
    K("tmul_to18_palindromic_block_forward", int(a18.strands.count("+")), "loci of that block on the + strand", "results/antigen_family/type18_type16_array_structure.tsv")
    K("tmul_to18_palindromic_block_reverse", int(a18.strands.count("-")), "loci of that block on the - strand (the inverted half)", "results/antigen_family/type18_type16_array_structure.tsv")
    K("tmul_to18_palindromic_block_gap_runs", int(a18.n_gap_runs), "scaffold-gap runs (N runs) bounding the inverted half of that block", "results/antigen_family/type18_type16_array_structure.tsv")
    K("tmul_to18_copies_if_palindrome_artefact", int(x.n_genome_loci) - int(a18.n_loci) + 1, "lower end of the T. multiceps To18-type copy number given by module 10: the palindromic block counted once plus the loci outside it (if the block is a misjoin or haplotig); the upper end is tmul_to18_genome_loci", "results/antigen_family/type18_type16_copies_by_species.tsv; type18_type16_array_structure.tsv")
    for ty in ("18K", "16K"):
        z = cp[(cp.type == ty) & cp.assembly_tag.str.startswith("tsol")]
        K(f"tsol_{ty}_loci_per_assembly", ",".join(str(int(v)) for v in z.n_genome_loci), f"T. solium {ty} loci per ASSEMBLY (WBPS, Mexico, Huancayo, Puno): the number of assembled loci, NOT a copy number - each assembly has collapsed the copies into one locus ('collapsed in all four assemblies'); copy number from reads: r2read_headline_tsol18_copy_number and the joint estimates of results/read_based/r2_key_numbers.tsv", "results/antigen_family/type18_type16_copies_by_species.tsv")

    # ================================================================== adhesome (canonical, round 1)
    cnt = tsv(OUT / "adhesome_counts_canonical.tsv").set_index("species_tag")
    G = M[M.row_type == "adhesome_gene"]
    ng = cnt.loc["tsol_wbps", "n_genes"]
    for k_, d, ds in [("permissive_new", "permissive adhesome, all T. solium genes (>= 1 adhesion family, any evidence)", "permissive_all"),
                      ("strict_new", "strict adhesome, T. SOLIUM GENE-LEVEL TOPOLOGY of module 08 (high-confidence family AND adhesion architecture class)", "tsol_topology"),
                      ("strict_uniform_new", "strict adhesome, UNIFORM CROSS-SPECIES TOPOLOGY (DeepSig + KD), all permissive T. solium genes", "uniform_xspecies"),
                      ("surface_new", "adhesion-type domain predicted extracellular (prediction; legacy key name), permissive", "permissive_all"),
                      ("surface_strict_new", "as above, strict (T. solium topology)", "tsol_topology"),
                      ("onco_class_new", "genes in the OAF architecture class (= OAF unit-bearing genes in the adhesome)", "membership")]:
        K(f"adhesome_{k_.replace('_new', '')}", cnt.loc["tsol_wbps", k_], d, "results/integrated/adhesome_counts_canonical.tsv", dset=ds)
    K("adhesome_strict_per10k", round(1e4 * cnt.loc["tsol_wbps", "strict_new"] / ng, 1), "strict adhesome per 10,000 genes, T. SOLIUM GENE-LEVEL TOPOLOGY (not comparable with the cross-species ranges)", "results/integrated/adhesome_counts_canonical.tsv", dset="tsol_topology")
    K("adhesome_permissive_per10k", round(1e4 * cnt.loc["tsol_wbps", "permissive_new"] / ng, 1), "permissive adhesome per 10,000 genes, all T. solium genes (not the cross-species set)", "results/integrated/adhesome_counts_canonical.tsv", dset="permissive_all")
    K("adhesome_surface_conservative", int((G.surface_candidate_conservative == "yes").sum()), "predicted extracellular adhesion domain, conservative SP rule", "results/integrated/tsol_adhesome_master.tsv", dset="permissive_all")
    K("adhesome_surface_conservative_strict", int(((G.surface_candidate_conservative == "yes") & (G.in_strict == 1)).sum()), "as above, strict (T. solium topology)", "results/integrated/tsol_adhesome_master.tsv", dset="tsol_topology")
    K("adhesome_surface_effective", int((G.surface_candidate_effective == "yes").sum()), "permissive adhesome genes whose adhesion-type domain is predicted extracellular on the SELECTED gene model (WP-E evidence-graded selection; prediction, not localisation; legacy column surface_candidate_effective)", "results/integrated/tsol_adhesome_master.tsv", dset="permissive_all")
    K("adhesome_surface_effective_strict", int(((G.surface_candidate_effective == "yes") & (G.in_strict == 1)).sum()), "as adhesome_surface_effective, strict adhesome (T. solium topology)", "results/integrated/tsol_adhesome_master.tsv", dset="tsol_topology")
    K("adhesome_surface_unknown", int((G.surface_candidate_effective == "unknown").sum()), "permissive adhesome genes whose predicted-extracellular status is unknown on the selected model (N-terminally incomplete model, no TM)", "results/integrated/tsol_adhesome_master.tsv", dset="permissive_all")
    S = G[G.in_strict == 1]
    for c, n in S.architecture_class.value_counts().sort_index().items():
        K(f"strict_class__{c}", n, f"strict adhesome genes (T. solium topology) of architecture class {c}", "results/integrated/tsol_adhesome_master.tsv", dset="tsol_topology")
    for c, n in G.architecture_class.value_counts().sort_index().items():
        K(f"permissive_class__{c}", n, f"permissive adhesome genes of class {c}", "results/integrated/tsol_adhesome_master.tsv", dset="permissive_all")
    for c, n in S.primary_family.value_counts().sort_index().items():
        K(f"strict_primary__{c}", n, f"strict genes (T. solium topology) with primary family {c}", "results/integrated/tsol_adhesome_master.tsv", dset="tsol_topology")
    for c, n in G.evidence_level.value_counts().sort_index().items():
        K(f"evidence__{re.sub(r'[^A-Za-z0-9]+', '_', c).strip('_')}", n, f"permissive genes whose best evidence is: {c}", "results/integrated/tsol_adhesome_master.tsv", dset="permissive_all")
    for cc in ("OAF_only", "OAF_oncA_mixed", "oncA_like_only", "not_member"):
        K(f"adhesome_permissive_count_class__{cc}", int((G.count_class == cc).sum()), f"permissive adhesome genes of count class {cc}", "results/integrated/tsol_adhesome_master.tsv", dset="permissive_all")
    K("integrins_tsol", int(G.families.str.contains("integrin").sum()), "integrin genes (alpha by PF20805/6 + beta)", "results/integrated/tsol_adhesome_master.tsv", dset="permissive_all")
    K("lectins_high_conf_tsol", int((G.high_conf_families.fillna("").str.contains("galectin|lectin_ctype")).sum()), "high-confidence lectin genes (galectin + C-type)", "results/integrated/tsol_adhesome_master.tsv", dset="permissive_all")
    K("agpcr_complete_tsol", int((G.architecture_class == "adhesion_gpcr").sum()), "complete adhesion GPCRs (GAIN/GPS + 7TM)", "results/integrated/tsol_adhesome_master.tsv", dset="permissive_all")
    # ---- cross-species (one definition per key; R3-31)
    st = tsv(OUT / "comparative_stats_canonical.tsv")

    def srow(d, f): return st[(st.definition == d) & (st.family_id == f)].iloc[0]
    src = "results/integrated/comparative_stats_canonical.tsv"
    for d, tag, ds in (("strict", "strict_uniform_xspecies", "uniform_xspecies"), ("permissive", "permissive_xspecies", "permissive_xspecies")):
        r = srow(d, "ALL_ADHESOME"); lab = r.definition_label
        K(f"adhesome_xspecies_n_tsol__{tag}", int(r.n_tsol_wbps), f"T. solium adhesome genes, {lab}", src, dset=ds)
        K(f"adhesome_xspecies_rate_tsol__{tag}", round(float(r.rate_tsol), 1), f"T. solium adhesome genes per 10k, {lab}", src, dset=ds)
        K(f"adhesome_rate_range_taeniidae__{tag}", r.taeniid_rate_range, f"genes per 10k, Taeniidae range, {lab}", src, dset=ds)
        K(f"adhesome_rate_range_otherflat__{tag}", r.otherflat_rate_range, f"genes per 10k, other flatworms range, {lab}", src, dset=ds)
        K(f"adhesome_log2_taeniid_vs_otherflat__{tag}", r.log2_taeniid_vs_otherflat, f"log2(mean Taeniidae rate / mean other-flatworm rate), {lab}", src, dset=ds)
        K(f"adhesome_log2_taeniid_vs_hosts__{tag}", r.log2_taeniid_vs_hosts, f"log2(Taeniidae / hosts), {lab}", src, dset=ds)
        K(f"adhesome_tsol_rank_taeniidae__{tag}", r.tsol_rank_among_taeniidae, f"T. solium rank among 7 Taeniidae (1 = highest rate), {lab}", src, dset=ds)
    r = srow("permissive", "taeniid_onco_antigen")
    K("oaf_rate_range_taeniidae", r.taeniid_rate_range, "OAF unit-bearing genes per 10k, 7 Taeniidae sets (membership count: same under every adhesome definition)", src, dset="membership")
    K("oaf_rate_range_otherflat", r.otherflat_rate_range, "OAF unit-bearing genes per 10k, 5 other flatworm sets", src, dset="membership")
    K("oaf_tsol_rank_taeniidae", r.tsol_rank_among_taeniidae, "T. solium OAF rate rank among 7 Taeniidae (replaces the withdrawn standardised score)", src, dset="membership")
    K("oaf_call", r.call_legacy_rule, "legacy module-08 threshold rule on the canonical counts (not a finding; see oaf_call_stable)", src, "legacy_rule", dset="membership")
    csb = read_input("call_stability").set_index(["family_id", "definition"])
    K("oaf_call_stable", csb.call_stable[("taeniid_onco_antigen", "permissive")], f"call retained under every condition ({csb.n_pass[('taeniid_onco_antigen', 'permissive')]}/{csb.n_conditions[('taeniid_onco_antigen', 'permissive')]})", "results/adhesome/call_stability.tsv", dset="membership")
    r = srow("permissive", "oncA_like_FnIII_group")
    K("oncA_like_rate_range_taeniidae", r.taeniid_rate_range, "oncA-like UNIT-BEARING genes per 10k, Taeniidae (incl. the mixed genes)", src, dset="membership")
    K("oncA_like_rate_range_otherflat", r.otherflat_rate_range, "oncA-like unit-bearing genes per 10k, other flatworms", src, dset="membership")
    r = srow("permissive", "fn3_excl_onco_antigen")
    K("fn3_outside_oaf_tsol", r.n_tsol_wbps, "FnIII-carrying genes outside the OAF, cross-species permissive set", src, dset="permissive_xspecies")
    K("fn3_outside_oaf_log2", r.log2_taeniid_vs_otherflat, "log2 Taeniidae / other flatworms, FnIII outside OAF, cross-species permissive set", src, dset="permissive_xspecies")
    K("fn3_outside_oaf_call", r.call_legacy_rule, "legacy rule on FnIII outside OAF", src, "legacy_rule", dset="permissive_xspecies")
    stab = csb.reset_index()
    exp_ = sorted(set(stab[stab.call_stable.astype(str).str.startswith("expanded")].family_id))
    K("expanded_families", ", ".join(exp_), "families whose 'expanded in Taeniidae' call is stable under all conditions (call_stability.tsv)", "results/adhesome/call_stability.tsv")
    dd = read_input("depletion_decision")
    for r in dd.itertuples():
        K(f"depletion_statement__{r.family_id}", r.statement_status, f"decision on the depletion statement: {r.label}", "results/adhesome/depletion_statements_decision.tsv")
    r = srow("permissive", "lectin_ctype")
    K("ctype_lectin_rate_range_taeniidae__permissive_xspecies", r.taeniid_rate_range, "C-type lectin genes per 10k, Taeniidae, cross-species permissive set", src, dset="permissive_xspecies")
    K("ctype_lectin_mean_rate_hosts__permissive_xspecies", round(r.mean_rate_hosts, 1), "C-type lectin genes per 10k, hosts mean, cross-species permissive set", src, dset="permissive_xspecies")
    ce = tsv(OUT / "comparative_effects_canonical.tsv")
    oe = ce[(ce.family_id == "taeniid_onco_antigen") & (ce.definition == "permissive")].iloc[0]
    K("oaf_presence_pattern", oe.presence_pattern, "OAF presence pattern (51_comparative_effects.py on the canonical table)", "results/integrated/comparative_effects_canonical.tsv", dset="membership")
    # ---- lineage-specific adhesion genes: the one comparison defined in response to review (S3-17: renamed from
    # lineage_enrichment_prespecified_* / lineage_enrichment_secondary_keep_oncA_*; descriptive, no test, no p value)
    pre = tsv(OUT / "adhesion_enrichment_prespecified_canonical.tsv")
    p0 = pre[pre.row_id == "primary"].iloc[0]
    K("lineage_comparison_review_counts", f"{int(p0.test_with)}/{int(p0.test_with + p0.test_without)} vs {int(p0.bg_with)}/{int(p0.bg_with + p0.bg_without)}",
      "one comparison defined in response to review; descriptive: cestode-specific-or-narrower genes among Pfam-GA adhesion-family genes vs other Pfam-GA genes (OAF and oncA-like removed)", "results/integrated/adhesion_enrichment_prespecified_canonical.tsv")
    K("lineage_comparison_review_or", f"{p0.odds_ratio_conditional_mle} (95 % CI {p0.or_ci95_lo}-{p0.or_ci95_hi})", "conditional MLE odds ratio with exact 95 % CI of the one comparison defined in response to review (descriptive effect size; no test, no p value)", "results/integrated/adhesion_enrichment_prespecified_canonical.tsv")
    s2 = pre[pre.row_id == "secondary_excl_OAF_only"].iloc[0]
    K("lineage_comparison_review_keep_oncA_counts", f"{int(s2.test_with)}/{int(s2.test_with + s2.test_without)} vs {int(s2.bg_with)}/{int(s2.bg_with + s2.bg_without)}", "labelled descriptive row, not read inferentially: counts with the OAF removed and the oncA-like genes kept (supplementary table only)", "results/integrated/adhesion_enrichment_prespecified_canonical.tsv")
    # ================================================================== orthology / host
    K("orthofinder_pct_in_orthogroups", oq.get("Percentage of genes in orthogroups"), "% of genes in orthogroups", "results/orthology/orthofinder_qc_overall.tsv")
    go = tsv(ORTH / "tsol_gene_orthology.tsv", keep_default_na=False)
    K("genome_no_host_homologue", f"{int((go.host_similarity_class == HOSTCLS[0]).sum())} ({100 * (go.host_similarity_class == HOSTCLS[0]).mean():.1f} %)", "T. solium genes without human/pig hit at E <= 1e-5 (module-09 class)", "results/orthology/tsol_gene_orthology.tsv")
    K("genome_lineage_specific_robust", int(go.phyletic_class_robust.isin(LINEAGE).sum()), "genes robustly cestode-specific or narrower", "results/orthology/tsol_gene_orthology.tsv")
    for c, n in G.host_similarity_class.value_counts().sort_index().items():
        K(f"adhesome_host__{c}", n, f"permissive adhesome genes, host class {c}", "results/integrated/tsol_adhesome_master.tsv", dset="permissive_all")
    for c, n in S.host_similarity_class.value_counts().sort_index().items():
        K(f"adhesome_strict_host__{c}", n, f"strict adhesome genes (T. solium topology), host class {c}", "results/integrated/tsol_adhesome_master.tsv", dset="tsol_topology")
    K("adhesome_high_identity_full_length", int((G.host_similarity_class == HOSTCLS[3]).sum()), "adhesion-domain (permissive adhesome) genes with high identity to a host protein over the full length: identity >= 60 % AND query and subject coverage >= 70 % of the best DIAMOND --ultra-sensitive hit (E <= 1e-5) in the human or pig UniProt reference proteome, each host separately (S3-10: the one host statement kept; definition results/orthology/r2_host_similarity_definition.tsv)", "results/integrated/tsol_adhesome_master.tsv", dset="permissive_all")
    K("adhesome_peptide_sharing_beyond_null", int(G.peptide_sharing_beyond_null.astype(str).eq("True").sum()), "adhesome genes exceeding the shuffled-null shared-peptide maxima", "results/integrated/tsol_adhesome_master.tsv", dset="permissive_all")
    for c, n in G.phyletic_class_robust.value_counts().sort_index().items():
        K(f"adhesome_phyletic__{c}", n, f"permissive adhesome genes, robust phyletic class {c}", "results/integrated/tsol_adhesome_master.tsv", dset="permissive_all")
    # parasite_specific_tier1* (module-09 'Tier 1' list = cestode-or-narrower AND no host hit at E <= 1e-5): removed in
    # round 2 (S3-10: the host class depends on database size; a 'Tier' list is not reported); the table
    # parasite_specific_adhesion_canonical.tsv stays as a supplementary sensitivity output of step 05
    # ---- family-agnostic screen (module 09, round 1)
    su = read_input("screen_units")
    ro = su[su.level == "root_OG"]
    K("screen_taeniid_restricted_multicopy_root_ogs", int(ro.taeniid_restricted_multicopy.astype(str).eq("True").sum()), "Taeniidae-restricted multi-copy root orthogroups (family-agnostic screen over all orthogroups)", "results/orthology/taeniid_expansion_screen_units.tsv")
    fs = read_input("screen_focal_summary")
    fsr = fs[(fs.membership == "round1_frozen") & (fs.focal_family == "OAF")].set_index(["level", "unit"])
    sf = [k for k in fsr.index if k[0] == "SF_strict"]
    if sf:
        r = fsr.loc[sf[0]]
        K("screen_oaf_superfamily_rank", f"{r.rank_all_a} by taeniid copies; secretory {r.rank_secretory_majority_a}", f"rank of the OAF superfamily {sf[0][1]} among Taeniidae-restricted multi-copy superfamilies", "results/orthology/taeniid_expansion_screen_focal_summary.tsv")
    rsf = read_input("restricted_secretory")
    sup_ = rsf[(rsf.level == "root_OG") & rsf.selection.str.startswith("class_i") & (rsf.n_tsol_wbps > 0) &
               rsf.assessment.astype(str).str.contains("credible") & ~rsf.unit.isin(["OG0000177", "OG0000282", "OG0000346"])]
    K("screen_other_supported_secretory_groups", ", ".join(sorted(sup_.unit)), "non-OAF Taeniidae-restricted secretory root orthogroups with T. solium members assessed 'credible' by module 09", "results/orthology/taeniid_restricted_secretory_families.tsv")
    # ---- host-interface panel (module 14)
    pcn = read_input("panel_counts")
    pcn = pcn[(pcn.definition == "signature")]
    for f, k in (("gp50", "gp50"), ("taeniidae_antigen_8kDa", "8kDa_antigen"), ("tetraspanin", "tetraspanin")):
        x = pcn[pcn.family_id == f].set_index("species_tag").n_genes
        K(f"panel_{k}__tsol_wbps", int(x["tsol_wbps"]), f"host-interface panel: {f} genes (Pfam GA signature), T. solium", "results/host_interface/panel_counts_by_species.tsv")
        tv = [int(x[t]) for t in TAEN]
        K(f"panel_{k}_range__Taeniidae", f"{min(tv)}-{max(tv)}", f"{f} genes, 7 Taeniidae gene sets", "results/host_interface/panel_counts_by_species.tsv")
        nc = [t for t in x.index if t not in TAEN + ["tsol_gb", "hmic", "mcor"]]
        K(f"panel_{k}_noncestode_sets_with_genes", f"{int(sum(x[t] > 0 for t in nc))}/{len(nc)}", f"non-cestode gene sets with >= 1 {f} gene", "results/host_interface/panel_counts_by_species.tsv")
        K(f"panel_{k}__hmic", int(x["hmic"]), f"{f} genes, H. microstoma", "results/host_interface/panel_counts_by_species.tsv")

    # ================================================================== master / models / expression (calibrated)
    K("master_rows", len(M), "rows of the master table", "results/integrated/tsol_adhesome_master.tsv")
    for c, n in M.row_type.value_counts().sort_index().items():
        K(f"master_rows__{c}", n, f"master rows of type {c}", "results/integrated/tsol_adhesome_master.tsv")
    K("curated_models_used", int((G.model_selected_source == "curated").sum()), "permissive adhesome genes whose selected gene model (WP-E evidence-graded rule) is a module-10 curated model (no source wins by default)", "results/integrated/tsol_adhesome_master.tsv")
    unrel = M.expression_reliability_flag.fillna("").str.contains("salmon TPM unreliable")
    K("genes_expression_unreliable_model", int((unrel & (M.row_type == "adhesome_gene")).sum()), "ADHESOME genes (permissive adhesome rows of the master) whose salmon TPM is unreliable because of the gene model (WBPS19 transcript contradicted by RNA or different from the selected model); the family-gene count is family_genes_expression_unreliable_model", "results/integrated/tsol_adhesome_master.tsv")
    fam_unrel = M[unrel & (M.row_type == "family_gene_not_in_adhesome")].gene_id
    K("family_genes_expression_unreliable_model", int((unrel & M.row_type.isin(["adhesome_gene", "family_gene_not_in_adhesome"]) & M.wpe_unit_id.fillna("").ne("")).sum()), "WBPS19 FAMILY genes (gene-model units of the member table: OAF, oncA-like, family-associated) whose salmon TPM is unreliable because of the gene model (member-table expression_reliability 'unreliable'); differs from genes_expression_unreliable_model by the family genes outside the adhesome (" + (", ".join(fam_unrel) or "none") + ") and by adhesome genes outside the family", "results/integrated/tsol_adhesome_master.tsv")
    eg = read_input("egg_evidence")
    for c, n in eg.egg_rna_evidence.value_counts().sort_index().items():
        K(f"genome_egg_rna_evidence__{c}", n, f"WBPS19 genes (all {len(eg)} GFF3 genes) with egg_rna_evidence {c}", "results/expression/egg_evidence_genes.tsv")
    # FAMILY genes: egg RNA class on the SELECTED gene model (coding + UTR introns; review S-006, agent D, rule
    # workflow/06_expression/docs/r2_egg_splice_rule.md), never on the WBPS19 introns (final integration, 2026-12-13).
    # Counted as DISTINCT genes (gene_group_id: the joined model TsM_000085200 + TsM_000120000 is one gene); the per-
    # annotated-model tallies are module 06's keys egg_class_oaf42_new_* / the WBPS19-intron tallies egg_class_oaf42_old_*
    # (results/expression/r2_egg_splice_key_numbers.tsv, imported by reference)
    sel_src = "results/expression/r2_egg_splice_selected_models_classes.tsv"
    sc = tsv(EXPR / "r2_egg_splice_selected_models_classes.tsv", dtype=str, keep_default_na=False)
    sc = sc[sc.row_type == "gene"].copy()
    sc["grp"] = sc.gene_group_id.where(sc.gene_group_id != "", sc.gene_id)
    gene_rows = M[M.gene_id.fillna("") != ""]
    for name, mask in (("oaf", gene_rows.oaf_unit_bearing == 1), ("oncA_like", gene_rows.oncA_like_unit_bearing == 1),
                       ("family_union", gene_rows.count_class.isin(["OAF_only", "OAF_oncA_mixed", "oncA_like_only"]))):
        ids = set(gene_rows[mask].gene_id)
        sub = sc[sc.gene_id.isin(ids)]
        if len(sub) != len(ids):
            raise ValueError(f"{name}: {len(ids) - len(sub)} family gene(s) of the master without a selected-model egg class in {sel_src}")
        n_all = sub.grp.nunique()
        for c, n in sub.groupby("egg_rna_evidence_selected_model").grp.nunique().sort_index().items():
            K(f"{name}_egg_rna_evidence__{c}", f"{n} / {n_all}", f"{name} (unit-bearing) T. solium WBPS genes ({len(ids)} annotated gene models = {n_all} distinct genes; gene_group_id) whose egg RNA class on the SELECTED gene model (coding + UTR introns; S-006) is {c}; the WBPS19-intron class is superseded for family statements", sel_src)
    # TSOL18 / TSOL16A fragment counts are module 06's keys egg_tsol18_* / egg_tsol16a_* (imported; the integrated
    # tsol18_/tsol16a_egg_spliced_fragments, counted on the WBPS19 introns, are superseded: SUPERSEDED_BY_MODULE_KEY)
    for g, nm in (("TsM_000390400", "tsol18"), ("TsM_000130200", "tsol16a"), ("TsM_000203200", "tso31")):
        e = sc[sc.gene_id == g].iloc[0]
        K(f"{nm}_egg_spliced_fragments", f"{int(e.egg_spliced_coding_plus_utr_unique_rep1)} / {int(e.egg_spliced_coding_plus_utr_unique_rep2)}", f"{nm.upper()} unique spliced egg fragments on the coding + UTR introns of the SELECTED gene model ({e.selected_model}), library 1 / 2 (class {e.egg_rna_evidence_selected_model}; S-006)", sel_src)
    surf = G[G.surface_candidate == "yes"]
    K("surface_egg_rna_evidence", nN(surf.egg_evidence_class_recommended_use == "yes"), "predicted-extracellular adhesome genes with spliced egg RNA evidence (classes a/b1/b2; absence is uninformative)", "results/integrated/tsol_adhesome_master.tsv", dset="permissive_all")
    K("surface_activation_responsive", nN(surf.activation_responsive == "yes"), "predicted-extracellular adhesome genes activation-responsive (fixed module-06 definition)", "results/integrated/tsol_adhesome_master.tsv", dset="permissive_all")
    act = read_input("activation")
    K("activation_responsive_genome", f"{int(act.activation_responsive.eq('yes').sum())} / {len(act)}", "genes activation-responsive (6 successive-phase contrasts, |LFC| > 1 test, one BH; in-vitro culture series)", "results/expression/activation_response.tsv")
    K("taurocholate_responsive_genome", int(act.taurocholate_responsive.eq("yes").sum()), "genes taurocholate-responsive (separate flag)", "results/expression/activation_response.tsv")
    K("activation_responsive_adhesome", int((G.activation_responsive == "yes").sum()), "permissive adhesome genes activation-responsive (fixed definition)", "results/integrated/tsol_adhesome_master.tsv", dset="permissive_all")
    oaf = G[G.oaf_unit_bearing == 1]
    K("oaf_surface_effective", nN(oaf.surface_candidate_effective == "yes"), "OAF unit-bearing adhesome genes whose OAF region is predicted extracellular (secreted / GPI-anchored / extracellular side) on the selected gene model (WP-E)", "results/integrated/tsol_adhesome_master.tsv", dset="membership")
    K("oaf_no_host", nN(oaf.host_similarity_class == HOSTCLS[0]), "OAF unit-bearing genes without a host hit (module-09 class)", "results/integrated/tsol_adhesome_master.tsv", dset="membership")
    K("oaf_moderate_with_host_hit", ", ".join(oaf[(oaf.host_similarity_class != HOSTCLS[0])].gene_id), "OAF unit-bearing genes with a detectable host homologue", "results/integrated/tsol_adhesome_master.tsv", dset="membership")
    t18m = G[G.gene_id == "TsM_000390400"].iloc[0]
    K("tsol18_max_cyst_tpm", round(float(t18m[[c for c in G.columns if c.startswith("mean_TPM__") and "egg" not in c]].astype(float).max()), 2), "TSOL18 highest mean TPM over cyst stage groups", "results/integrated/tsol_adhesome_master.tsv")
    for ds in ("tsol_mex", "tsol_hua", "tsol_pun"):
        K(f"adhesome_cds_maps__{ds}", int((G[f"cds_maps_to__{ds}"] == "yes").sum()), f"adhesome genes whose WBPS CDS aligns (>= 50 % of length) to {ds}", "results/integrated/tsol_adhesome_master.tsv", dset="permissive_all")
    # ---- cross-species oncosphere expression (module 13)
    xr = read_input("xsp_revised")
    for sp_ in ("tmul", "emul", "egra"):
        x = xr[(xr.species_tag == sp_) & (xr.grouping == "family_class") & xr.group.isin(["OAF_member", "OAF_oncA_mixed"])]
        if len(x):
            ne, nx, base = int(x.n_oncosphere_enriched.sum()), int(x.n_expressed.sum()), float(x.genome_frac_enriched_of_expressed.iloc[0])
            den = f"{nx} expressed of {int(x.n_members.sum())} OAF unit-bearing genes ({int(x.n_in_tpm_matrix.sum())} in the TPM matrix)"
            if sp_ == "egra":   # S3-18: never 'enriched' for E. granulosus (only an egg-containing adult library to compare)
                K("xspecies_oaf_expressed_activated_oncosphere__egra", f"{ne}/{nx} expressed ({100 * ne / max(nx, 1):.0f} %) vs genome {100 * base:.1f} %",
                  f"egra: OAF unit-bearing genes (member + mixed) expressed in activated oncospheres - higher in the activated-oncosphere library than in the only, egg-containing adult library (two-fold; one library per stage; descriptive, not a tested difference; never 'enriched'); denominator {den}; renamed from xspecies_oaf_oncosphere_enriched__egra (S3-18)", "results/xspecies_expression/family_calls_by_revised_class.tsv")
                continue
            K(f"xspecies_oaf_oncosphere_enriched__{sp_}", f"{ne}/{nx} expressed ({100 * ne / max(nx, 1):.0f} %) vs genome {100 * base:.1f} %",
              f"{sp_}: OAF unit-bearing genes (member + mixed) oncosphere-enriched among expressed (oncosphere-enriched = two-fold over every other stage; one library per stage; descriptive, not a tested difference), vs genome baseline; denominator {den}", "results/xspecies_expression/family_calls_by_revised_class.tsv")
    # ---- read-based copy number and variation (module 12)
    # Round 2: the round-0 / round-1 read-depth keys (readcn_tsol18_unit / _cds, readcn_tsol16_contig, readcn_tso31 =
    # five-library median (range) incl. ranges ending at the GA IIx value; readcn_*_compatible_N_all_libraries = integer
    # copy numbers; readcn_genome_frac_ge1_5, readcn_read_implied_genome_mb, readcn_family_dosage__* on the round-0 locus
    # list) are REMOVED: module 12's key table is imported by reference (results/read_based/r2_key_numbers.tsv; its
    # `supersedes` column names the round-1 key each replaces) and is the only source of read-based numbers.
    rv = read_input("read_variants")
    fx = rv[rv.site_fixed_mex_vs_peru.fillna("").astype(str) != ""].drop_duplicates(["contig", "pos"])
    K("read_fixed_mex_vs_peru_sites", len(fx), "candidate homozygous differences between the Mexican and the Peruvian genotypes at the family loci (read-backed; table column site_fixed_mex_vs_peru; a difference between two sequenced genotypes, not a population statement)", "results/read_based/variants_family_loci.tsv")
    K("read_fixed_mex_vs_peru_sites_in_cds", int(fx.consequence.fillna("").str.contains("synonymous|missense|nonsyn|frameshift|stop|inframe", case=False).sum()), "of these, in a CDS", "results/read_based/variants_family_loci.tsv")
    sf_ = pd.read_csv(READS / "structural_family_loci.tsv", sep="\t", usecols=["locus", "block_len"])
    l13 = sf_[sf_.locus == "tsol_wbps:L013"].block_len
    K("read_l013_zero_coverage_block_bp", int(l13.iloc[0]) if len(l13) else "NA", "Tso31-like L013: zero-coverage block in the Peruvian HiSeq material (bp; table)", "results/read_based/structural_family_loci.tsv")
    # read_l013_deletion_bp_report (4,585, parsed from the round-1 note variants_family_headlines.md; no table): removed in
    # round 2 (S3-05); the table value is read_l013_zero_coverage_block_bp
    ig = read_input("isolate_genotypes")
    K("read_isolate_loci_with_fixed_alt", int(ig[ig.n_fixed_alt > 0].locus.nunique()), "family loci with >= 1 homozygous-alternative site (table column n_fixed_alt) in >= 1 run (isolate genotypes)", "results/read_based/isolate_genotypes.tsv")
    sid = read_input("sample_identity")
    x = sid[(sid.metric == "opposite_homozygotes_per_kb")]
    if len(x):
        K("read_sample_identity_opposite_homozygotes_per_kb", "; ".join(f"{r.comparison}: {r.value}" for r in x.itertuples()), "opposite homozygotes per kb between Illumina samples (sample identity)", "results/read_based/sample_identity.tsv")

    # ================================================================== consistency audit (R3-30)
    ci = tsv(OUT / "consistency_issues.tsv")
    ic = issue_counts(ci)
    K("consistency_items", ic["distinct"], "cross-module consistency issues audited (distinct ids; per-species sub-rows not counted)", "results/integrated/consistency_issues.tsv")
    K("consistency_rows", ic["rows"], "rows in consistency_issues.tsv incl. per-species sub-rows", "results/integrated/consistency_issues.tsv")
    for s_, n in ic["by_status"].items():
        K(f"consistency__{s_}", n, f"distinct issues with status {s_}", "results/integrated/consistency_issues.tsv")
    K("consistency_status_breakdown", ", ".join(f"{n} {s_.replace('_', ' ')}" for s_, n in sorted(ic["by_status"].items(), key=lambda x: (-x[1], x[0]))),
      "distinct issues by status (sums to consistency_items)", "results/integrated/consistency_issues.tsv")

    # ================================================================== loci (fixed round-2 rule; join + validation)
    # Locus keys follow results/loci_next (rule bits63_43_supportv1_domainfamily_r2). Family of a locus = domain on the
    # locus (family_locus); no per-family locus count is emitted (paper policy). Assemblies without a fixed-rule table
    # (phase B: tsol_hua, tsol_pun) are PENDING_B, never 0 and never a production-rule value. Every statement about loci
    # WITHOUT a gene model is gated on the production-equivalent GPU negative control (S3-08, phase B): until
    # results/loci_next/negctrl/negctrl_summary.tsv exists those keys are PENDING_B as well.
    L = tsv(OUT / "loci_join_summary.tsv").set_index("dataset")
    NEGCTRL = LOCN / "negctrl/negctrl_summary.tsv"
    neg_ok = NEGCTRL.exists()
    gate_note = (" [gated on the GPU negative control (S3-08): no statement about loci without a gene model before "
                 "results/loci_next/negctrl/negctrl_summary.tsv exists]")
    lsrc = "results/integrated/loci_join_summary.tsv"
    for ds in LOCUS_DATASETS:
        avail = ds in L.index and L.status[ds] == "available"
        for col, d, gated in [
                ("n_loci", "genome-wide loci (fixed rule bits63_43_supportv1_domainfamily_r2)", False),
                ("n_loci_clean", "clean loci (no low-complexity / mito / self-only / repeat-like flag)", False),
                ("n_loci_high_confidence", "high-confidence loci (support rule v1)", False),
                ("n_loci_novel_high_confidence", "high-confidence loci without a gene model", True),
                ("n_loci_domain_confirmed", "loci with an adhesion-family domain found on the translated locus (Pfam GA or module-10 unit rule)", False),
                ("n_loci_domain_confirmed_set", "domain-confirmed set: high-confidence AND domain confirmed on the locus", False),
                ("n_loci_domain_confirmed_set_novel", "domain-confirmed set loci without a gene model", True),
                ("n_loci_domain_confirmed_set_novel_te_pass", "domain-confirmed set loci without a gene model passing the transposon / copy-number / intact-ORF filter (not informative for unit-route loci)", True),
                ("master_adhesome_genes_with_locus", "adhesion-domain genes of the master overlapped by a locus", False),
                ("master_adhesome_genes_with_hc_locus", "adhesion-domain genes overlapped by a high-confidence locus", False),
                ("master_adhesome_genes_with_domain_confirmed_set_locus", "adhesion-domain genes overlapped by a domain-confirmed-set locus", False),
                ("master_adhesome_genes_locus_family_agrees", "adhesion-domain genes whose locus family (domain on the locus; oncA-like FnIII group = gene with an oncA-like unit) is one of the gene's families", False)]:
            if not avail:
                K(f"loci__{col}__{ds}", PENDING_B, d + f" ({ds}; fixed-rule table not yet derived: phase B)", lsrc, PENDING_B)
            elif gated and not neg_ok:
                K(f"loci__{col}__{ds}", PENDING_B, d + f" ({ds})" + gate_note, lsrc, PENDING_B)
            else:
                K(f"loci__{col}__{ds}", L.loc[ds, col], d + f" ({ds})", lsrc, "requires_negctrl_review" if gated else "ok")
    if "tsol_wbps" in L.index and L.status["tsol_wbps"] == "available":
        w_ = L.loc["tsol_wbps"]
        psrc = "results/loci_next/tsol_wbps/tsol_wbps.positive_controls.tsv"
        K("loci_positive_controls_recovered__tsol_wbps", w_.positive_controls_recovered, "named-antigen positive controls (gene-model method: TSOL18, TSOL16, TSOL45 family, Tso31) overlapped by a fixed-rule locus", psrc)
        K("loci_positive_controls_recovered_high_confidence__tsol_wbps", w_.positive_controls_recovered_high_confidence, "... by high-confidence loci only", psrc)
    # sensitivity rows (reported, not adopted; written by 04_loci_next/export_fixed_rule.py): fixed = bits_v1
    for ds in LOCUS_DATASETS:
        avail = ds in L.index and L.status[ds] == "available"
        for tag, rule_txt in (("bits_v1", "fixed rule: bit-score anchors 63/43 + support rule v1"),
                              ("bits_v0", "bit-score anchors + support rule v0"), ("bits_v2", "bit-score anchors + support rule v2"),
                              ("evalue_v0", "production E-value anchors + support rule v0"),
                              ("evalue_v2", "production E-value anchors + support rule v2")):
            ssrc = f"results/loci_next/{ds}/{ds}.sensitivity_rules.tsv"
            for m_, col, d, gated in (("loci", f"reported_{tag}_loci", "loci", False),
                                      ("high_confidence", f"reported_{tag}_high_confidence", "high-confidence loci", False),
                                      ("domain_confirmed_set", f"reported_{tag}_domain_confirmed_set", "domain-confirmed set", False),
                                      ("domain_confirmed_set_without_gene_model", f"reported_{tag}_domain_confirmed_set_novel",
                                       "domain-confirmed set loci without a gene model", True)):
                name, dd = f"loci_sensitivity__{tag}__{m_}__{ds}", f"{d} under the {rule_txt} ({ds}; sensitivity row, reported not adopted)"
                if not avail or col not in L.columns:
                    K(name, PENDING_B, dd + " (phase B)", ssrc, PENDING_B)
                elif gated and not neg_ok:
                    K(name, PENDING_B, dd + gate_note, ssrc, PENDING_B)
                else:
                    K(name, L.loc[ds, col], dd, ssrc, "requires_negctrl_review" if gated else "ok")
    # validation headline numbers of the fixed-rule loci (WBPS; benchmark tables of the locus teams)
    rsrc_ = "results/loci_next/benchmark/bench_family_recall_tsol_wbps.tsv"
    gr = pd.read_csv(LOCN / "benchmark/bench_family_recall_tsol_wbps.tsv", sep="\t")
    for ls_, k in (("clean", "clean"), ("hc_v1", "hc")):
        r = gr[(gr.locus_set == ls_) & (gr.family == "ALL")].iloc[0]
        K(f"locval_recall_pfam_genes__{k}", f"{int(r.found_any)}/{int(r.n_truth_genes)}", f"WBPS genes with a Pfam-GA adhesion domain overlapped by a {ls_} fixed-rule locus (any family)", rsrc_)
        K(f"locval_recall_pfam_genes_family_on_locus__{k}", f"{int(r.found_family_on_locus)}/{int(r.n_truth_genes)}", f"... by a {ls_} locus on which one of the gene's families is confirmed", rsrc_)
    fp_ = read_input("family_precision")
    fsel = (fp_.locus_set == "clean") & (fp_.region == "all") & (fp_.family == "ALL_pfam_defined")
    psrc_ = "results/loci_next/benchmark/bench_family_precision_tsol_wbps.tsv"
    r = fp_[fsel & (fp_.loci_rule == "fixed_rule(bits63_43)") & (fp_.measure == "domain_family_locus")].iloc[0]
    K("locval_family_locus_precision", f"{100 * r.family_precision_strict:.1f} % ({int(r.gene_has_family_pfam_strict)}/{int(r.n_annotated_loci)})", "family_locus (domain found on the locus) agrees with the Pfam domain of the gene model (clean annotated loci of Pfam-defined families; the locus abstains where no domain is found, so the denominator is small; agreement between locus and gene model, not independent truth)", psrc_)
    r = fp_[fsel & (fp_.loci_rule == "production_rule(evalue)") & (fp_.measure == "old_library_vote")].iloc[0]
    K("locval_library_vote_label_precision", f"{100 * r.family_precision_strict:.1f} % ({int(r.gene_has_family_pfam_strict)}/{int(r.n_annotated_loci)})", "round-1 label for comparison only (library score vote, production-rule loci): agreement with the gene's Pfam domain; the label is no longer used", psrc_)
    bsrc_ = "results/loci_validation/bench_{}_tsol_wbps_bits.tsv"
    bd = pd.read_csv(LOCV / "bench_boundary_tsol_wbps_bits.tsv", sep="\t")
    r = bd[(bd.locus_set == "clean") & (bd.region == "all") & (bd.kind == "gene_both_ends")].iloc[0]
    K("locval_boundaries_both_ends_within_30nt", f"{100 * r.frac_abs_le_30:.1f} % of {int(r.n)}", "one-to-one gene-locus pairs (clean fixed-rule loci) with both gene ends within 30 nt", bsrc_.format("boundary"))
    er = pd.read_csv(LOCV / "bench_exon_recall_tsol_wbps_bits.tsv", sep="\t")
    for pos, k, d in (("all", "locval_exon_recall_lt90nt", "recall of exons < 90 nt (clean fixed-rule loci)"),
                      ("first", "locval_first_exon_recall_lt90nt", "recall of FIRST exons < 90 nt (clean fixed-rule loci)")):
        r = er[(er.locus_set == "clean") & (er.region == "all") & (er.position == pos) & (er.len_class == "<90")].iloc[0]
        K(k, f"{100 * r.recall_any:.1f} % ({int(r.recovered_any)}/{int(r.n_exons)})", d, bsrc_.format("exon_recall"))
    smg = pd.read_csv(LOCV / "bench_split_merge_tsol_wbps_bits.tsv", sep="\t")
    r = smg[(smg.locus_set == "clean") & (smg.region == "all")].iloc[0]
    K("locval_merges_on_truth_genes", f"{int(r.n_merge_loci_truth)}/{int(r.n_loci_on_truth_genes)} ({100 * r.merge_rate_truth:.1f} %)", "clean fixed-rule loci on truth genes that span >= 2 gene models", bsrc_.format("split_merge"))
    K("locval_splits", f"{int(r.n_split_genes)}/{int(r.n_truth_genes_found)}", "truth genes split over >= 2 clean fixed-rule loci", bsrc_.format("split_merge"))
    sat = pd.read_csv(LOCN / "saturation/saturation_stratified_bound.tsv", sep="\t")
    for ds, short in (("tsol_wbps", "wbps"), ("tsol_mex", "mex")):
        t_ = sat[(sat.dataset == ds) & (sat.row_type == "total_stratified") & (sat.stratum == "TOTAL_with_hits")]
        if len(t_):
            r = t_.iloc[0]
            K(f"locval_saturation__{ds}", f"{int(r.n_orfs_lost_anchor)} of {int(r.n_sampled)} sampled ORFs with hits lost a fixed-rule anchor; stratified one-sided 95 % bound {int(round(r.ub95_orfs)):,} ORFs ({100 * r.ub95_frac:.1f} % of {int(r.N_population):,})",
              f"uncapped re-search of a stratified sample of ORFs not re-searched by the two-pass procedure ({ds})", "results/loci_next/saturation/saturation_stratified_bound.tsv")
    _ncp = LOCN / "negctrl" / "negctrl_summary.tsv"
    _ncd = ("production-equivalent negative control of the fixed rule (10.02 Mb reversed + the same contigs dinucleotide-shuffled, "
            "GPU, production search script; S3-08): results/loci_next/negctrl/negctrl_summary.tsv")
    if _ncp.exists():
        _nc = pd.read_csv(_ncp, sep="\t").set_index(["control", "class"])
        def _n(c_, k__):
            return int(_nc.loc[(c_, k__), "n_false_loci"])
        _mb1 = float(_nc.loc[("reversed", "all"), "mb_searched"]); _mb2 = float(_nc.loc[("combined", "all"), "mb_searched"])
        K("locval_negative_control",
          "false loci (all / clean / high-confidence / domain-confirmed set): reversed "
          + " / ".join(str(_n("reversed", c_)) for c_ in ("all", "clean", "high_confidence", "domain_confirmed_set"))
          + "; dinucleotide-shuffled "
          + " / ".join(str(_n("dinuc_shuffled", c_)) for c_ in ("all", "clean", "high_confidence", "domain_confirmed_set"))
          + f" ({_mb1:.2f} Mb each)", _ncd + "; counts per control and class", "results/loci_next/negctrl/negctrl_summary.tsv")
        K("locval_negative_control_per_genome",
          f"{_n('combined', 'domain_confirmed_set')} false high-confidence domain-confirmed loci in {_mb2:.1f} Mb of control sequence; "
          f"one-sided 95 % upper bound {float(_nc.loc[('combined', 'domain_confirmed_set'), 'ub95_one_sided_per_genome_wbps19']):.1f} per genome",
          _ncd + "; exact one-sided 95 % Poisson upper bound for the domain-confirmed set, both controls pooled, scaled to the WBPS19 assembly "
          "(the bound is set by the size of the control, not by an observed false locus)", "results/loci_next/negctrl/negctrl_summary.tsv")
    else:
        for k_ in ("locval_negative_control", "locval_negative_control_per_genome"):
            K(k_, PENDING_B, _ncd + " (phase B: not yet run)", "results/loci_next/negctrl/negctrl_summary.tsv", PENDING_B)
    be = read_input("loci_bit_effect_summary")
    be = be[be.region == "all"].set_index("metric")
    for m_ in ("loci_total", "loci_clean", "loci_self_only", "loci_novel"):
        if m_ in be.index:
            K(f"locval_bit_rule__{m_}", f"{int(be.evalue_mode[m_])} -> {int(be.bits_mode[m_])}", f"{m_}: production E-value rule -> fixed bit-score rule (63/43 bits), WBPS", "results/loci_validation/thresholds_effect_tsol_wbps.tsv")
    T = tsv(OUT / "wbps_domain_confirmed_set_loci.tsv")
    tsrc = "results/integrated/wbps_domain_confirmed_set_loci.tsv"
    for ds in LOCUS_DATASETS[1:]:
        c_ = f"presence__{ds}"
        if c_ in T.columns:
            st = T[c_].astype(str).str.split(" ").str[0].value_counts()
            K(f"loci_domain_confirmed_set_crossasm__{ds}", "; ".join(f"`{x}` {int(st.get(x, 0))}" for x in ("present", "present_degraded", "absent", "not_assessable")) + f" (of {len(T)})",
              f"WBPS domain-confirmed-set loci by cross-assembly state in {ds} (reciprocal + whole-genome alignment; a state of the assemblies, not of isolates)", tsrc)
        else:
            K(f"loci_domain_confirmed_set_crossasm__{ds}", PENDING_B, f"WBPS domain-confirmed-set loci by cross-assembly state in {ds} (four-way presence matrix: phase B)", tsrc, PENDING_B)

    wpe_keys(M)
    review_keys()
    synthesis_r1_keys(M)
    polish_keys(M)
    audit_r1_keys(M)
    round2_keys()
    own = apply_status_overrides(pd.DataFrame(ROWS))
    dup = own.name[own.name.duplicated()].tolist()
    assert not dup, dup
    # ---- module key tables BY REFERENCE (single source of truth); superseded / same-name integrated keys dropped
    imp, man, sup, same_name = import_module_tables(own)
    drop = own.name.isin(set(sup) | set(same_name))
    own_dropped = own[drop].set_index("name").value.astype(str).to_dict()
    own = own[~drop]
    check_retired(own)
    D = pd.concat([own, imp], ignore_index=True)
    dup = D.name[D.name.duplicated()].tolist()
    assert not dup, dup
    empty = D.name[D.value.astype(str).str.strip() == ""].tolist()
    if empty:
        raise ValueError(f"empty key value(s): {empty[:10]}")
    base = pd.read_csv(frozen_round1(), sep="\t", dtype=str, keep_default_na=False)
    removed_r1, changed_r1 = old_new_round1(D, base, sup, same_name)
    audit = duplicate_audit(D, {**base.set_index("name").value.to_dict(), **own_dropped}, sup)
    ex = D.name.isin(EXACT_DUPLICATES) & (D.status == "duplicate")      # identical value: no reason to block its use
    D.loc[ex, "status"] = "ok"
    D.loc[ex, "definition"] = D.loc[ex, "definition"].str.replace(r" \[status duplicate: [^\]]*\]$", " [identical to the structure key of the same quantity; key_duplicate_quantity_audit.tsv]", regex=True)
    # round-0 old -> new (response to the round-1 referees and SYNTHESIS section 6 quote round-0 values)
    removed0, changed0 = removed_and_changed(D)
    write_tsv(D, OUT / "key_numbers.tsv")
    write_tsv(removed_r1, OUT / "key_numbers_removed.tsv")
    write_tsv(changed_r1, OUT / "key_numbers_changes.tsv")
    write_tsv(removed0, OUT / "key_numbers_removed_round0.tsv")
    write_tsv(changed0, OUT / "key_numbers_changes_round0.tsv")
    write_tsv(man, OUT / "key_numbers_imports.tsv")
    write_tsv(audit, OUT / "key_duplicate_quantity_audit.tsv")
    print(f"{len(D)} key numbers ({len(own)} integrated, {len(imp)} imported by reference); vs db8a989: "
          f"{len(changed_r1)} changed / renamed, {len(removed_r1)} removed", file=sys.stderr)


# ---------------------------------------------------------------------------------------------------- WP-E (gene models)
GM = "results/integrated/gene_models/"


def _slug(v):
    return re.sub(r"[^A-Za-z0-9]+", "_", str(v)).strip("_")


def _vc(prefix, series, definition, source, dset="na"):
    """one key per value of a categorical column: <prefix>__<value> = count."""
    for v, n in series.fillna("NA").astype(str).value_counts().sort_index().items():
        K(f"{prefix}__{_slug(v)}", int(n), definition.format(v=v), source, dset=dset)


def _frag(text, junction):
    m = re.search(re.escape(junction) + r": pooled unique (\d+), full-depth eggs (\d+)/(\d+).*?EST (\d+) \((\d+) outside", text)
    return m.groups() if m else None


def wpe_keys(M):
    """keys of the gene-model sub-module (WP-E): every value read from results/integrated/gene_models/ tables."""
    S = tsv(GENEMODELS / "model_selection.tsv", keep_default_na=False)
    T = tsv(GENEMODELS / "family_member_table.tsv", keep_default_na=False)
    E = tsv(GENEMODELS / "model_evidence.tsv", keep_default_na=False)
    IE = tsv(GENEMODELS / "model_intron_evidence.tsv", keep_default_na=False)
    IN = tsv(GENEMODELS / "model_integrity.tsv", keep_default_na=False)
    NI = tsv(GENEMODELS / "named_integrity_checks.tsv", keep_default_na=False)
    NC = tsv(GENEMODELS / "named_model_checks.tsv", keep_default_na=False)
    WS = read_input("wpe_wbps_vs_curated_summary", keep_default_na=False).set_index("comparison_set")
    RF = tsv(GENEMODELS / "revised_model_features.tsv", keep_default_na=False).set_index("unit_id")
    OT = tsv(GENEMODELS / "old_tier1_fate.tsv", keep_default_na=False)
    UR = tsv(GENEMODELS / "family_member_unrowed_loci.tsv", keep_default_na=False)
    NO = tsv(GENEMODELS / "nomenclature_label_occurrences.tsv", keep_default_na=False)
    LB = tsv(GENEMODELS / "label_TsM_001089500.tsv", keep_default_na=False)
    MR = tsv(GENEMODELS / "models_for_manual_review.tsv", keep_default_na=False)
    AL = tsv(GENEMODELS / "alternative_models_not_selected.tsv", keep_default_na=False)
    SC = tsv(GENEMODELS / "selection_changes_after_lead_review.tsv", keep_default_na=False)
    src_s, src_t = GM + "model_selection.tsv", GM + "family_member_table.tsv"
    RT = {"gene": "WBPS19 family genes", "locus_without_gene_model": "family loci without a WBPS19 gene model (curated or locus model)"}
    # ---- member table rows
    K("wpe_member_rows", len(T), "rows of the descriptive per-member table (T. solium WBPS assembly): one per WBPS19 family gene (OAF_member, OAF_oncA_mixed, oncA_like, family_associated_noFnIII) + one per final-family locus without a gene model that has a curated or locus model; no tier, score or rank", src_t)
    for rt in ("gene", "locus_without_gene_model"):
        x = T[T.row_type == rt]
        K(f"wpe_member_rows__{rt}", len(x), f"member-table rows of type {rt} ({RT[rt]})", src_t)
        _vc(f"wpe_member_rows__{rt}", x.family_class, f"member-table rows of type {rt} with family_class {{v}}", src_t)
    for r in UR.itertuples():
        K(f"wpe_unrowed_loci__{r.family_class}__{_slug(r.status)}", int(r.n_loci), f"final-family WBPS loci of class {r.family_class} WITHOUT a member-table row of their own, status {r.status}", GM + "family_member_unrowed_loci.tsv")
    # ---- selected models: evidence class, support strength, sources, source of the model
    for rt in ("gene", "locus_without_gene_model"):
        x = S[S.row_type == rt]
        _vc(f"wpe_models__{rt}", x.model_evidence_class, f"selected gene models of {RT[rt]} with model_evidence_class {{v}} (introns graded by RNA-seq spliced reads, ESTs and published cDNAs; definitions.tsv)", src_s)
        _vc(f"wpe_models_strength__{rt}", x.model_support_strength, f"selected gene models of {RT[rt]} with model_support_strength {{v}} (robust = every supported intron has non-marginal support; marginal = exactly 2 unique fragments or caveat-library ESTs only)", src_s)
        _vc(f"wpe_models_source__{rt}", x.model_selected_source, f"selected gene models of {RT[rt]} whose model source is {{v}} (WBPS19 annotation / module-10 curated / module-10 locus model / *_automatic = built by code, not manual curation)", src_s)
    _vc("wpe_models_class_x_strength", S.model_evidence_class + "__" + S.model_support_strength, "selected gene models (all member-table units) by evidence class __ support strength: {v}", src_s)
    _vc("wpe_models_sources", S.model_evidence_sources, "selected gene models (all units) whose RNA-supported introns rest on the sources {v} (RNAseq = >= 2 unique spliced fragments in >= 1 of 35 libraries; EST outside / EST_caveat_library_only inside the caveat library SAMN00168559; published_cDNA)", src_s)
    rs = S[S.model_evidence_class == "RNA_supported"]
    has_rs = rs.model_evidence_sources.str.contains("RNAseq")
    est_only = ~has_rs & rs.model_evidence_sources.str.startswith("EST") & ~rs.model_evidence_sources.str.contains("published_cDNA")
    cdna = ~has_rs & rs.model_evidence_sources.str.contains("published_cDNA")
    K("wpe_rna_supported_models", len(rs), "selected gene models that are RNA_supported (every intron supported, none contradicted), all units", src_s)
    K("wpe_rna_supported_models__with_rnaseq", int(has_rs.sum()), "of the RNA_supported selected models: supported by RNA-seq spliced reads on >= 1 intron", src_s)
    K("wpe_rna_supported_models__est_only", int(est_only.sum()), "of the RNA_supported selected models: supported by ESTs only (no RNA-seq read, no published cDNA)", src_s)
    K("wpe_rna_supported_models__est_caveat_library_only", int((rs.model_evidence_sources == "EST_caveat_library_only").sum()), "of the RNA_supported selected models: supported only by ESTs of the caveat library SAMN00168559 (marginal)", src_s)
    K("wpe_rna_supported_models__published_cdna_without_rnaseq", int(cdna.sum()), "of the RNA_supported selected models: supported by published T. solium cDNAs (with or without caveat-library ESTs) and no RNA-seq read", src_s)
    K("wpe_rna_supported_models__published_cdna_without_rnaseq_units", ", ".join(rs[cdna].unit_id), "units of wpe_rna_supported_models__published_cdna_without_rnaseq (TsM_000203200 = Tso31: 0 spliced reads in 35 libraries)", src_s)
    tso = IE[(IE.unit_id == "TsM_000203200") & (IE.model_id == S.set_index("unit_id").model_selected["TsM_000203200"])]
    K("wpe_tso31_selected_model_spliced_fragments_35_libraries", int(tso.pooled_unique.astype(int).sum()), "unique spliced RNA-seq fragments on the introns of the selected Tso31 model (curated L012), all 35 libraries pooled: its support is published cDNAs only", GM + "model_intron_evidence.tsv")
    # ---- curated models, unresolved, manual review, automatic models
    cur = E[E.model_source == "curated"]
    K("wpe_curated_models_tested", len(cur), "module-10 curated gene models of the WBPS assembly graded against RNA (all units)", GM + "model_evidence.tsv")
    K("wpe_curated_models_contradicted", int((cur.model_evidence_class == "contradicted_by_RNA").sum()), "module-10 curated gene models contradicted by RNA (a competing junction dominates one of their introns) - the round-0 rule 'curated models replace WBPS19 models' is retired", GM + "model_evidence.tsv")
    r0c = S[S.round0_model.str.startswith("curated:")]
    r0cc = r0c[r0c.round0_model_evidence_class == "contradicted_by_RNA"]
    K("wpe_round0_curated_models", len(r0c), "units for which round 0 used a module-10 curated model", src_s)
    K("wpe_round0_curated_models_contradicted", len(r0cc), "of these, curated models now contradicted by RNA", src_s)
    K("wpe_round0_curated_models_contradicted_units", ", ".join(r0cc.unit_id), "units whose round-0 curated model is contradicted by RNA", src_s)
    inc = S[(S.row_type == "gene") & (S.model_selected_source == "curated") & (S.model_selected == S.round0_model)
            & ~S.model_evidence_class.isin(["RNA_supported", "RNA_partially_supported"])]
    K("wpe_genes_curated_incumbent_without_rna_support", len(inc), "WBPS19 genes that keep a curated model WITHOUT RNA support only because round 0 used it (no candidate qualified to replace it; consistency C42, undecided)", src_s)
    K("wpe_genes_curated_incumbent_without_rna_support_units", ", ".join(f"{u} ({c})" for u, c in zip(inc.unit_id, inc.model_evidence_class)), "the genes of wpe_genes_curated_incumbent_without_rna_support with the evidence class of the kept curated model", src_s)
    un = S[S.model_unresolved.astype(str) == "True"]
    K("wpe_model_unresolved", len(un), "units whose selected model is contradicted by RNA or conflicts with a supported junction and no qualified alternative exists (model_unresolved)", src_s)
    K("wpe_model_unresolved_units", ", ".join(un.unit_id), "units of wpe_model_unresolved", src_s)
    K("wpe_model_unresolved__gene", int((un.row_type == "gene").sum()), "of wpe_model_unresolved, WBPS19 family genes", src_s)
    K("wpe_needs_manual_review", int((S.needs_manual_review == "yes").sum()), "units flagged needs_manual_review (automatic model, model_unresolved, or marginal-only support): round-2 work list models_for_manual_review.tsv", GM + "models_for_manual_review.tsv")
    reasons = {}
    for x in MR.manual_review_reasons:
        for y in str(x).split(";"):
            k_ = y.split(":")[0].split("(")[0]
            reasons[k_] = reasons.get(k_, 0) + 1
    for k_, n in sorted(reasons.items()):
        K(f"wpe_needs_manual_review__{k_}", n, f"units of the manual-review list with reason {k_} (a unit can have several reasons)", GM + "models_for_manual_review.tsv")
    au = S[S.model_selected_source.isin(["read_corrected_automatic", "hybrid_automatic"])]
    K("wpe_automatic_models", len(au), "selected models built by code (read_corrected_automatic from spliced junctions, hybrid_automatic = curated 5' + WBPS 3'): automatic constructions, not manual curation", src_s)
    K("wpe_automatic_models_units", ", ".join(f"{u} ({c})" for u, c in zip(au.unit_id, au.model_selected_source)), "units of wpe_automatic_models with their construction", src_s)
    K("wpe_selection_changed_after_lead_review", ", ".join(f"{r.unit_id}: {r.model_selected_phase1} -> {r.model_selected_now}" for r in SC.itertuples()) or "none",
      "units whose selected model changed when the stricter rule (marginal-only support never replaces the annotation) was applied in integration phase 2", GM + "selection_changes_after_lead_review.tsv")
    ch = S[S.changed_vs_round0 == "yes"]
    K("wpe_selected_protein_differs_from_round0", len(ch), "units whose selected protein differs from the protein used in round 0", src_s)
    K("wpe_selected_protein_differs_from_round0_units", ", ".join(ch.unit_id), "units of wpe_selected_protein_differs_from_round0", src_s)
    K("wpe_marginal_only_alternatives_not_selected", int(AL.reason_not_selected.str.startswith("marginal_only").sum()), "alternative models with marginal-only RNA support that were NOT allowed to replace the annotation (alternative_models_not_selected.tsv)", GM + "alternative_models_not_selected.tsv")
    # ---- the "15 loci" comparison (replaces '9 of 15 WBPS models have wrong exon boundaries')
    for cs, pre in (("round0_set_15_complete_curated", "wpe_15loci"), ("all_52_curated_models", "wpe_52curated")):
        r = WS.loc[cs]
        lab = "the 15 WBPS loci with a complete curated model (round-0 comparison set)" if pre == "wpe_15loci" else "all 52 module-10 curated models of the WBPS assembly"
        for col, d in (("n_loci_compared", "loci compared"), ("n_identical_models", "WBPS19 and curated CDS identical"),
                       ("n_differ_from_curated", "WBPS19 model differs from the curated (homology) model"),
                       ("n_correction_of_WBPS_supported_by_RNA", "RNA validates the curated correction of the WBPS19 model"),
                       ("n_RNA_supports_WBPS_against_curated", "RNA supports the WBPS19 model against the curated one"),
                       ("n_both_contradicted", "both models contradicted by RNA on the introns where they differ"),
                       ("n_WBPS_supported_in_part_and_contradicted_in_part", "WBPS19 model supported in part and contradicted in part"),
                       ("n_differ_from_homology_model_only", "models differ but no differing intron has RNA evidence either way"),
                       ("n_round0_label_wrong_exon_boundaries", "round-0 module-10 label 'wrong_exon_boundaries' (the withdrawn '9 of 15')")):
            K(f"{pre}__{col[2:]}", int(r[col]), f"{lab}: {d}", GM + "wbps_vs_curated_summary.tsv")
        for col, d in (("loci_correction_supported", "loci where RNA validates the correction"),
                       ("loci_correction_support_sources", "the validating intron and its sources per locus"),
                       ("loci_RNA_supports_WBPS", "loci where RNA supports the WBPS19 model against the curated one"),
                       ("loci_both_contradicted", "loci where both models are contradicted")):
            K(f"{pre}__{col}", str(r[col]).replace("tsol_wbps:", ""), f"{lab}: {d}", GM + "wbps_vs_curated_summary.tsv")
    # ---- TSOL18 (TsM_000390400, L050)
    nc = NC[NC.unit_id == "TsM_000390400"]
    ev = " ".join(nc.evidence)
    sel = S.set_index("unit_id").loc["TsM_000390400"]
    K("wpe_tsol18_selected_model", sel.model_selected, "selected TSOL18 model (curated L050 = KY270461 / AF017788 structure)", src_s)
    K("wpe_tsol18_curated_length_aa", int(sel.protein_length_selected), "TSOL18 protein length on the selected (curated, RNA-supported) model (aa)", src_s)
    K("wpe_tsol18_wbps_length_aa", int(RF.loc["TsM_000390400", "protein_length_round0_model"]) if RF.loc["TsM_000390400", "round0_model"].startswith("WBPS") else
      int(tsv(GENEMODELS / "model_features_all.tsv").set_index("model_id").protein_length["WBPS:TsM_000390400"]),
      "TSOL18 protein length on the WBPS19 model (aa): it reads through the true stop codon", GM + "model_features_all.tsv")
    for j, nm in (("2394-2951", "curated_intron"), ("2394-2956", "wbps_intron"), ("3007-3084", "utr_junction_major"),
                  ("3011-3084", "utr_junction_minor"), ("1895-2087", "intron1")):
        g = _frag(ev, j)
        if g:
            K(f"wpe_tsol18_{nm}_unique_fragments", int(g[0]), f"TSOL18 junction {j}: unique spliced fragments pooled over the libraries (egg full-depth libraries {g[1]} / {g[2]}; exact ESTs {g[3]}, {g[4]} outside the caveat library)", GM + "named_model_checks.tsv")
    m = re.search(r"stop codon at \((\d+), (\d+)\)", ev)
    K("wpe_tsol18_stop_codon", f"{m.group(1)}-{m.group(2)}" if m else "NA", "TSOL18 stop codon of the read-supported transcript (contig_01408): upstream of the 3007-3084 / 3011-3084 junctions, which are therefore 3'-UTR introns", GM + "named_model_checks.tsv")
    K("wpe_tsol18_acceptor_shift_nt", 2956 - 2951, "TSOL18 intron 2: the WBPS19 acceptor (intron end 2956) lies this many nt downstream of the read-supported curated acceptor (2951)", GM + "model_intron_evidence.tsv")
    # ---- L060 (TsM_000334200): hybrid model (curated 5' part + the RNA-supported final WBPS19 exon, built by code).
    # Round 2: the word "restored" is retired (W15) and the L084 gene TsM_000120000 is a proven 3' fragment of a gene
    # split across contigs (selected model r2:...3prime_fragment_FnIII_tail; NO signal-peptide / GPI / topology call);
    # wpe_restored_l084_* / wpe_restored_l060_* are removed (key_numbers_removed.tsv); L084 is described by the
    # gene-model team's keys (results/integrated/gene_models/r2_key_numbers.tsv, imported) and wpe_l084_* below.
    g, s_ = "TsM_000334200", S.set_index("unit_id").loc["TsM_000334200"]
    r = RF.loc[g]
    K("wpe_l060_hybrid_gene", g, "gene of the L060 hybrid model (curated 5' part + RNA-supported final WBPS19 exon, built by code)", src_s)
    K("wpe_l060_hybrid_length_round0_aa", int(r.protein_length_round0_model), f"{g}: protein length on the round-0 (curated, RNA-contradicted) model", GM + "revised_model_features.tsv")
    K("wpe_l060_hybrid_length_selected_aa", int(r.protein_length_selected), f"{g}: protein length on the selected hybrid model", GM + "revised_model_features.tsv")
    K("wpe_l060_hybrid_prediction_round0", r.prediction_wording_round0_model, f"{g}: secretion / anchor prediction on the round-0 curated model (prediction, not localisation)", GM + "revised_model_features.tsv")
    K("wpe_l060_hybrid_prediction_selected", r.prediction_wording_selected, f"{g}: secretion / anchor prediction on the selected hybrid model (prediction, not localisation)", GM + "revised_model_features.tsv")
    K("wpe_l060_hybrid_family_class_unchanged", str(r.family_class_round0_model == r.family_class_selected), f"{g}: family class of the selected protein equals that of the round-0 protein ({r.family_class_selected})", GM + "revised_model_features.tsv")
    K("wpe_l060_hybrid_model_evidence", f"{s_.model_evidence_class}, {s_.model_support_strength}, {s_.model_evidence_sources}", f"{g}: evidence class, support strength and sources of the selected hybrid", src_s)
    wi = IE[(IE.unit_id == g) & (IE.model_id == f"WBPS:{g}")]
    ci = IE[(IE.unit_id == g) & IE.model_id.str.startswith("curated:")]
    si = IE[(IE.unit_id == g) & (IE.model_id == s_.model_selected)]
    fin = si[si.apply(lambda x: ((wi.intron_start == x.intron_start) & (wi.intron_end == x.intron_end)).any()
                      and not ((ci.intron_start == x.intron_start) & (ci.intron_end == x.intron_end)).any(), axis=1)] if len(si) else si
    K("wpe_l060_hybrid_final_intron_fragments", "; ".join(f"{a}-{b}: {u} unique fragments" for a, b, u in zip(fin.intron_start, fin.intron_end, fin.pooled_unique)) or "none",
      f"{g}: the WBPS19 intron joining the final exon used by the hybrid (absent from the curated model) with pooled unique spliced fragments", GM + "model_intron_evidence.tsv")
    K("wpe_l060_hybrid_est_support", "; ".join(f"{a}-{b}: {e} EST ({c} outside the caveat library)" for a, b, e, c in zip(si.intron_start, si.intron_end, si.est_exact_all, si.est_exact_excl_caveat)),
      f"{g}: exact EST splices on each intron of the selected hybrid", GM + "model_intron_evidence.tsv")
    # ---- L084 (TsM_000120000): round-2 proven 3' fragment; statement keys only (no SP / GPI / topology value)
    l84 = S.set_index("unit_id").loc["TsM_000120000"]
    K("wpe_l084_gene", "TsM_000120000", "gene of the L084 locus: a proven 3' fragment of a two-domain 45W/Tso31-type gene split across contigs (upstream exons on contig_01079 = TsM_000085200 and on contig_08084); no signal-peptide, GPI or topology call is made for it", src_s)
    K("wpe_l084_selected_model", l84.model_selected, "selected round-2 model of TsM_000120000 (gene-model plug-in e17; model_selected_source " + str(l84.model_selected_source) + ")", src_s)
    K("wpe_l084_model_evidence_class", l84.model_evidence_class, "round-2 evidence class of TsM_000120000 (r2_model_evidence_classes.tsv)", src_s)
    jg = FM.load("tsol_wbps").set_index("gene_id").loc["TsM_000085200"]      # gene-level annotation of the joined gene
    K("wpe_l084_joined_gene_n_OAF_units", jg.gene_level_n_OAF_units_r2, "OAF units of the gene to which L084 belongs (joined round-2 model TsM_000085200 + TsM_000120000; frozen column gene_level_n_OAF_units_r2; 5' end unresolved, not a protein prediction)", "config/frozen/family_membership.tsv")
    K("wpe_l084_joined_gene_unit_order", jg.gene_level_unit_order_r2, "unit order of that joined gene (frozen column gene_level_unit_order_r2; OAF = OAF unit, gen = generic FnIII unit)", "config/frozen/family_membership.tsv")
    # ---- integrity
    for (fc, rt), x in IN.groupby(["family_class", "row_type"]):
        K(f"wpe_integrity_pass__{fc}__{rt}", f"{int((x.integrity_pass.astype(str) == 'True').sum())}/{len(x)}", f"units of family_class {fc}, row type {rt}, passing the integrity criterion (complete ORF, no frameshift / stop at a curated locus, defining FnIII unit present and >= 70 % complete, not contig-edge partial, not a probable pseudogene)", GM + "model_integrity.tsv")
    for r in NI.itertuples():
        K(f"wpe_integrity_named__{r.unit_id}", ("pass" if str(r.integrity_pass) == "True" else "fail: " + r.integrity_fail_reasons), f"integrity of {r.unit_id} (named by the referees), selected model {r.model_selected}, {r.protein_length} aa", GM + "named_integrity_checks.tsv")
    # ---- wpe_old_tier1_* (fate of the withdrawn round-0 Tier 1): removed in round 2 (no candidate-tier key)
    # ---- OAF unit-bearing genes of the member table
    TG = T[T.row_type == "gene"]
    oafg = TG[TG.family_class.isin(["OAF_member", "OAF_oncA_mixed"])]
    ip = oafg[oafg.integrity_pass.astype(str) == "True"]
    K("wpe_oaf_genes_integrity_pass", f"{len(ip)}/{len(oafg)}", "OAF unit-bearing WBPS19 genes (OAF_member + OAF_oncA_mixed) passing the integrity criterion", src_t, dset="membership")
    _vc("wpe_oaf_integrity_pass_egg_evidence", ip.egg_rna_evidence_selected_model, "integrity-passing OAF unit-bearing genes whose egg RNA class on the SELECTED gene model (coding + UTR introns; S-006; member-table column egg_rna_evidence_selected_model) is {v} (absence of spliced reads is not evidence of absence)", src_t, dset="membership")
    _vc("wpe_oaf_prediction", oafg.secretion_prediction, "OAF unit-bearing genes whose selected model is {v} (prediction, not localisation)", src_t, dset="membership")
    dif = oafg[oafg.prediction_differs_WBPS_vs_curated == "yes"]
    K("wpe_oaf_prediction_differs_wbps_vs_curated", f"{len(dif)}/{int((oafg.prediction_differs_WBPS_vs_curated != 'NA').sum())}", "OAF unit-bearing genes with both a WBPS19 and a curated model whose secretion / anchor predictions differ (n with both models in the denominator): the call depends on the model", src_t, dset="membership")
    K("wpe_oaf_prediction_differs_wbps_vs_curated_units", ", ".join(dif.gene_id), "genes of wpe_oaf_prediction_differs_wbps_vs_curated", src_t)
    _vc("wpe_member_copy_number_call", T.copy_number_call.str.split(":").str[0].str.split(" \\(").str[0], "member-table rows with read-depth copy-number call '{v}' (read team; coordinate join; not_measured = not in the frozen target list)", src_t)
    for sp_, nm in (("tmul", "T. multiceps"), ("emul", "E. multilocularis"), ("egra", "E. granulosus")):
        _vc(f"wpe_oaf_xspecies_call__{sp_}", oafg[f"{sp_}_oncosphere_call"], f"OAF unit-bearing genes whose {nm} orthologue(s) have the oncosphere-stage call '{{v}}' (descriptive; n = 1 library per stage)", src_t, dset="membership")
        _vc(f"wpe_oaf_orthology_type__{sp_}", oafg[f"{sp_}_orthology_type"], f"OAF unit-bearing genes with {nm} orthology type {{v}} (many:many calls transfer to a subfamily, not a gene)", src_t, dset="membership")
    egg0 = (T.egg_spliced_selected_model_rep1.astype(int) + T.egg_spliced_selected_model_rep2.astype(int)) == 0
    cyst = T.spliced_unique_non_egg_libraries_selected_model.astype(int) > 0
    K("wpe_members_cyst_spliced_no_egg", int((cyst & egg0).sum()), "member-table rows with >= 1 unique spliced fragment on the selected model's introns in cyst / scolex / bladder-wall libraries and none in the two full-depth egg libraries", src_t)
    ce = T[cyst & egg0]
    K("wpe_members_cyst_spliced_no_egg_units", ", ".join(np.where(ce.row_type == "gene", ce.gene_id, ce.module10_loci)), "rows of wpe_members_cyst_spliced_no_egg (gene id, or module-10 locus for loci without a gene model)", src_t)
    cg = ce[ce.row_type == "gene"]
    K("wpe_members_cyst_spliced_no_egg__gene", len(cg), "of wpe_members_cyst_spliced_no_egg, WBPS19 family genes", src_t)
    x = T[T.gene_id == "TsM_001033600"]
    if len(x):
        x = x.iloc[0]
        K("wpe_example_TsM_001033600", f"{x.spliced_unique_non_egg_libraries_selected_model} unique spliced fragments in {x.non_egg_stage_groups_with_spliced_reads}; egg {x.egg_spliced_selected_model_rep1}/{x.egg_spliced_selected_model_rep2}; egg_rna_evidence {x.egg_rna_evidence_gene}; model {x.model_selected} ({x.model_evidence_class}, model_unresolved {x.model_unresolved})",
          "TsM_001033600: spliced reads on the selected model outside eggs vs the two full-depth egg libraries", src_t)
    # ---- nomenclature
    K("wpe_label_TSO45_4B_occurrences", len(NO), "occurrences of the label 'TSO45-4B' in module-10 and round-0 integration files (each classified)", GM + "nomenclature_label_occurrences.tsv")
    _vc("wpe_label_TSO45_4B_occurrences", NO.classification, "occurrences of 'TSO45-4B' classified as {v}", GM + "nomenclature_label_occurrences.tsv")
    a = LB[(LB.model == "WBPS:TsM_001089500") & LB.reference.str.startswith("AF267124")].iloc[0]
    b = LB[(LB.model == "WBPS:TsM_001089500") & LB.reference.str.startswith("AF267119")].iloc[0]
    K("wpe_TsM_001089500_identity", f"identical to residues {a.subject_range} of {a.reference.split('_')[0]} ({a.reference_description}; identity {float(a.identity):.3f} over {a.aligned_columns} aa); vs the 4B transcript {b.reference.split('_')[0]}: {b.aligned_columns} of {b.model_length} aa aligned",
      "TsM_001089500 is the TSO45-4 gene product (contains the FnIII exon that the 152-aa 4B transcript skips), corrected name 'TSO45-4-type two-FnIII product (contig-edge model)'", GM + "label_TsM_001089500.tsv")


def review_keys():
    """counts of the referee points (triage table) and of the response statuses (static source table of step 12)."""
    tp = REPO / "reviews/round1/triage/triage_final.tsv"
    t = pd.read_csv(tp, sep="\t", keep_default_na=False)
    K("review_points", len(t), "referee points of revision round 1 (three reports) after triage", rel_(tp))
    for v, n in t.final_decision.value_counts().sort_index().items():
        K(f"review_points__decision__{_slug(v)}", int(n), f"referee points with final triage decision {v}", rel_(tp))
    for v, n in t.work_package.value_counts().sort_index().items():
        K(f"review_points__wp__{_slug(v) or 'none'}", int(n), f"referee points assigned to work package {v} ('-' = none)", rel_(tp))
    # statuses are static in the hand-maintained SOURCE table; reading it (not the rendered table of step 12) keeps
    # step 08 independent of step 12 (no circular dependency)
    rp = REPO / "workflow/11_integration/response_to_reviewers.src.tsv"
    r = _hash_tsv(rp, csv.QUOTE_NONE)                  # as 12_render_response.py reads it
    K("response_status_total", len(r), "referee points in the response-to-reviewers source table (one row per point)", rel_(rp))
    for v, n in r.status.value_counts().sort_index().items():
        K(f"response_status__{_slug(v)}", int(n), f"response rows with status {v} (source table; step 12 renders it into reviews/round1/)", rel_(rp))
    # corrections of module summaries at source (phase 3; R3-29) and the registered summary claims (R3-27)
    sf = summary_fixes()
    fsrc = "manifests/integration_summary_fixes.tsv"
    K("summary_fixes_total", len(sf), "rows of the summary-fix manifest (one per edit of a module summary, summary renderer or README, round-1 integration)", fsrc)
    for v in ("fixed", "not_fixed", "verified_no_change"):
        K(f"summary_fixes__{v}", int((sf.status == v).sum()), f"summary-fix rows with status {v}", fsrc)
    K("summary_fixes_files", int(sf.file.nunique()), "distinct files edited or checked in the summary-fix manifest", fsrc)
    cp = REPO / "workflow/11_integration/summary_number_claims.tsv"
    cl = _hash_tsv(cp, csv.QUOTE_MINIMAL)               # as 11_lint_summaries.py reads it
    K("summary_number_claims_total", len(cl), "registered numeric claims of module summaries linked to a key (checked by 11_lint_summaries.py; lint statistics of a run are quoted only in the response summary rendered by step 12)", rel_(cp))
    K("summary_number_claims_files", int(cl.file.nunique()), "module summaries / notes with >= 1 registered claim", rel_(cp))
    ap_ = REPO / "workflow/11_integration/numbers_lint_allowlist.tsv"
    al = _hash_tsv(ap_, csv.QUOTE_NONE)
    K("numbers_lint_allowlist_rows", len(al), "rows of the reviewed numbers-lint allow-list of the synthesis template (method constants, names, dates, quoted wording; no result class)", rel_(ap_))


def _hash_tsv(path, quoting):
    """TSV whose comment lines start with '#', read exactly as its consumer reads it (csv module)."""
    with open(path, newline="", encoding="utf-8") as fh:
        rows = list(csv.DictReader((ln for ln in fh if not ln.startswith("#")), delimiter="\t", quoting=quoting))
    return pd.DataFrame(rows, dtype=str)


def rel_(p):
    return intlib.logical(p)     # logical repository-relative path (identical to relative_to(REPO) in a normal run)


# ---------------------------------------------------------------------------------------------------- synthesis (round 1)
def _rng(vals, d=1, pct=False):
    vals = [float(v) for v in vals]
    f = (lambda x: f"{100 * x:.{d}f}") if pct else (lambda x: f"{x:.{d}f}")
    lo, hi = f(min(vals)), f(max(vals))
    return (lo if lo == hi else f"{lo}-{hi}") + (" %" if pct else "")


def synthesis_r1_keys(M):
    """keys added for the revised SYNTHESIS (integration phase 3). Every value is read from a result table by code;
    keys with status `withdrawn` hold round-0 values of withdrawn claims (old -> new and 'claims withdrawn' only).
    Added keys only: no existing key is renamed, removed or redefined here."""
    rel = lambda p: intlib.logical(p)  # noqa: E731  (logical repository-relative path; S3-01 override)
    # ---- design counts (data section)
    ps = tsv(MAN / "data_proteome_summary.tsv")
    src = "manifests/data_proteome_summary.tsv"
    K("n_taeniid_gene_sets", int(ps.species_tag.isin(TAEN).sum()), "Taeniidae gene sets in the comparison (T. solium WBPS counted once)", src)
    K("n_other_flatworm_gene_sets", int(ps.species_tag.isin(OTHERFLAT_).sum()), "non-taeniid flatworm gene sets in the comparison (two other cestodes, a trematode, two free-living flatworms)", src)
    K("n_host_gene_sets", int(ps.species_tag.isin(["hsap", "sscr"]).sum()), "host gene sets (human, pig): methodological control only", src)
    ab = tsv(AF / "absence_statement_by_species.tsv")
    nt = ab[~ab.family_order.astype(str).str.contains("Taeniidae")]
    K("oaf_nontaeniid_genomes_searched", len(nt), "non-taeniid species searched for OAF units (gene sets and / or genomes, incl. the round-1 cyclophyllideans and hosts)", "results/antigen_family/absence_statement_by_species.tsv")
    K("oaf_nontaeniid_species_searched", ", ".join(nt.species), "non-taeniid species searched (names)", "results/antigen_family/absence_statement_by_species.tsv")
    cyc = nt[nt.family_order.astype(str).str.contains("Cyclophyllidea")]
    K("oaf_nontaeniid_cyclophyllideans_searched", len(cyc), "of these, cyclophyllidean (non-taeniid) cestodes", "results/antigen_family/absence_statement_by_species.tsv")
    # oaf_dcan_* (659 contigs / 2.5 Mb / OAF loci on them, from absence_statement_by_species.tsv prose): removed in round 2;
    # the same quantities are module 17's dcan_* keys (results/conservation/r2_key_numbers.tsv, imported; S1-23)
    ca = tsv(AF / "nontaeniid_OAF_like_candidates.tsv")
    mc = ca[ca.tag == "mcor"].groupby("gene_id").best_OAF_bits.max()
    K("oaf_mcor_subthreshold_genes", len(mc), "M. corti genes with a sub-threshold OAF-like FnIII unit (best score against OAF reference units below the rule's floor)", "results/antigen_family/nontaeniid_OAF_like_candidates.tsv")
    K("oaf_mcor_subthreshold_bits_range", f"{mc.min():.1f}-{mc.max():.1f}", "their best OAF score range (bits)", "results/antigen_family/nontaeniid_OAF_like_candidates.tsv")
    fl = ca.candidate_status.astype(str).str.extract(r"min_bits_OAF (\d+)")[0].dropna()
    K("unit_rule_min_bits_OAF", int(fl.iloc[0]) if len(fl) else "NA", "score floor (bits) of the OAF unit rule as recorded in the candidate table", "results/antigen_family/nontaeniid_OAF_like_candidates.tsv")
    tp = tsv(AF / "phylogeny_r1_tips.tsv")
    K("phylogeny_tips", len(tp), "tips of the de-replicated round-1 trees (OAF + oncA-like + generic FnIII context)", "results/antigen_family/phylogeny_r1_tips.tsv")
    K("phylogeny_tips_oaf", int((tp.role == "ingroup").sum()), "OAF tips", "results/antigen_family/phylogeny_r1_tips.tsv")
    # ---- adhesion-domain census
    ia = tsv(ADH / "ips_ascertainment.tsv")
    a = ia[ia.layer == "a_uniprot_interpro_truth"]
    for st_, k in (("non_pfam_only", "interpro_only"), ("pfam_ga_hit", "pfam_ga")):
        g = a[a.stratum == st_].groupby("species_tag")[["n_truth", "n_in_candidates"]].sum()
        K(f"adhesome_ips_prefilter_recall__{k}", _rng(g.n_in_candidates / g.n_truth, 0, pct=True), f"recall of the InterProScan candidate prefilter against UniProt InterPro truth, stratum {st_} (range over {', '.join(g.index)})", "results/adhesome/ips_ascertainment.tsv")
    op = tsv(ADH / "outgroup_polarity.tsv")
    cnt = dict(x.split("=") for x in op[op.family_id == "lectin_ctype"].counts.iloc[0].split())
    tc = ["tsol_wbps", "tsag", "tasi", "tmul", "htae", "emul", "egra", "hmic", "mcor", "sman", "fhep"]
    K("ctype_lectin_pfamonly_range__trematodes_cestodes", f"{min(int(cnt[t]) for t in tc)}-{max(int(cnt[t]) for t in tc)}", "C-type lectin (PF00059) genes, Pfam-only layer, cestodes + trematodes (incl. F. hepatica)", "results/adhesome/outgroup_polarity.tsv")
    for t, nm in (("gsal", "the monogenean G. salaris (lower bound)"), ("smed", "S. mediterranea"), ("mlig_c95", "M. lignano 95 % clusters")):
        K(f"ctype_lectin_pfamonly__{t}", int(cnt[t]), f"C-type lectin genes, Pfam-only layer, {nm}", "results/adhesome/outgroup_polarity.tsv")
    K("ctype_lectin_pfamonly_range__lophotrochozoans", f"{min(int(cnt[t]) for t in ('mgig', 'lgig', 'ctel'))}-{max(int(cnt[t]) for t in ('mgig', 'lgig', 'ctel'))}", "C-type lectin genes, Pfam-only layer, three lophotrochozoan outgroups", "results/adhesome/outgroup_polarity.tsv")
    dd = read_input("depletion_decision")
    for s_ in ("retained_as_call", "retained_as_descriptive_only", "dropped"):
        K(f"depletion_families__{s_}", ", ".join(sorted(dd[dd.statement_status == s_].family_id)), f"families whose depletion statement is {s_} (stability over all conditions + outgroup polarity)", "results/adhesome/depletion_statements_decision.tsv")
    # ---- species differences are genome-wide (large-family share control)
    bb = tsv(ORTH / "large_family_share_by_bin.tsv")
    b = bb[(bb.level == "root_OG") & (bb.te_filter == "all") & (bb.size_bin == ">=56")].set_index("species")
    s_ = "results/orthology/large_family_share_by_bin.tsv"
    K("largefam_root_ogs_ge56", int(b.n_units["tsol_wbps"]), "root orthogroups with >= 56 taeniid copies (large-family share control)", s_)
    K("largefam_median_share__tsol_wbps", f"{b.median_share['tsol_wbps']:.3f}", "T. solium median share of the taeniid copies in these orthogroups", s_)
    K("largefam_median_share_range__other_taenia", _rng(b.median_share[["tsag", "tasi", "tmul"]], 3), "median share, other Taenia", s_)
    K("largefam_median_share_range__echinococcus", _rng(b.median_share[["emul", "egra"]], 3), "median share, Echinococcus", s_)
    ff = tsv(ORTH / "large_family_share_focal_families.tsv")
    f = ff[(ff.membership == "round1_frozen") & (ff.focal_family == "OAF") & (ff.reference == "N7_excl_TE_excl_focal")].set_index("species")
    s2 = "results/orthology/large_family_share_focal_families.tsv"
    K("oaf_size_matched_ratio__tsol_wbps", f"{f.ratio_obs_to_matched_pooled['tsol_wbps']:.2f}", "T. solium OAF count relative to its expected share in size-matched Taeniidae-level orthogroups (TE excluded)", s2)
    K("oaf_size_matched_percentile__tsol_wbps", int(f.percentile_in_matched["tsol_wbps"]), "percentile of the T. solium OAF share among the size-matched orthogroups", s2)
    K("oaf_size_matched_ratio_range__other_taenia", _rng(f.ratio_obs_to_matched_pooled[["tsag", "tasi", "tmul"]], 2), "the same ratio, other Taenia", s2)
    # ---- expression: data, egg libraries, detection power, comparators
    h = tsv(MAN / "rnaseq_hisat2_runs.tsv")
    K("rnaseq_hisat2_bams", len(h), "HISAT2 alignments for splice evidence (first 10 M pairs of every library + the full-depth egg libraries)", "manifests/rnaseq_hisat2_runs.tsv")
    el = tsv(EXPR / "splice_evidence/est_libraries.tsv")
    K("est_n", int(el.n_est.sum()), "public T. solium ESTs aligned for splice evidence", "results/expression/splice_evidence/est_libraries.tsv")
    K("est_libraries", len(el), "EST libraries", "results/expression/splice_evidence/est_libraries.tsv")
    cav = el[el.est_stage_caveat.astype(str).str.contains("conflict")]
    K("est_caveat_library", ", ".join(cav.clone_lib.str.split().str[0]), "EST library whose stage label conflicts with the RNA-seq (ESTs used for splice structure only)", "results/expression/splice_evidence/est_libraries.tsv")
    xs = tsv(MAN / "xspecies_samples.tsv")
    K("xspecies_runs", len(xs), "comparator RNA-seq runs (other cestodes) quantified with the module-06 settings", "manifests/xspecies_samples.tsv")
    K("xspecies_species_n", xs.species_tag.nunique(), "comparator species", "manifests/xspecies_samples.tsv")
    comp = tsv(EXPR / "egg_background_composition.tsv")
    ce_ = comp[comp.fragment_class == "CDS_exon"].set_index("library")
    K("egg_spliced_fraction_cds_exon", " / ".join(f"{100 * ce_.spliced_fraction[l_]:.2f} %" for l_ in ("egg_rep1", "egg_rep2")), "spliced fraction of fragments on CDS exons, egg library 1 / 2 (the egg signal is mostly genomic DNA)", "results/expression/egg_background_composition.tsv")
    cy_ = ce_[~ce_.index.str.startswith(("egg_", "gdna"))]
    K("cyst_spliced_fraction_cds_exon_range", _rng(cy_.spliced_fraction, 0, pct=True), f"spliced fraction of fragments on CDS exons in the clean cyst / scolex libraries aligned the same way ({len(cy_)} libraries)", "results/expression/egg_background_composition.tsv")
    dp = tsv(EXPR / "egg_detection_power.tsv")
    x = dp[(dp.approach == "analytic_poisson") & (dp.depth_definition == "spliced_matched") & (dp.exonic_length == 300)
           & (dp.probability == 0.95) & dp.criterion.str.startswith(">= 1 unique spliced") & dp.library.isin(["egg_rep1", "egg_rep2"])]
    K("egg_detection_power_tpm_300nt", _rng(x.tpm_required, 0), "TPM a 300-nt multi-exon transcript needs for >= 1 spliced egg fragment with 95 % probability, per library (Poisson, mRNA-equivalent depth; over-dispersion makes it far higher)", "results/expression/egg_detection_power.tsv")
    xr = read_input("xsp_revised")
    nm = xr[(xr.species_tag == "tmul") & (xr.grouping == "OAF:named_type_call")]
    nn, dv = nm[nm.group != "divergent_unnamed"], nm[nm.group == "divergent_unnamed"]
    K("xspecies_named_vs_divergent__tmul", f"named types {int(nn.n_oncosphere_enriched.sum())}/{int(nn.n_expressed.sum())} expressed genes oncosphere-enriched; divergent paralogues {int(dv.n_oncosphere_enriched.sum())}/{int(dv.n_expressed.sum())}",
      "T. multiceps OAF genes: oncosphere-enriched among expressed, named types vs divergent unnamed (n = 1 library per stage; descriptive)", "results/xspecies_expression/family_calls_by_revised_class.tsv")
    ac = tsv(EXPR / "activation_response_counts.tsv").set_index("gene_set")
    # ---- egg-specific secreted set (module 14, calibrated scale)
    eg = tsv(HOSTIF / "egg_specific_genes.calibrated.tsv")
    es = tsv(HOSTIF / "egg_specific_secreted.calibrated.tsv")
    sg = es[es.secretion_subset == "secreted_or_gpi"]
    s3 = "results/host_interface/egg_specific_genes.calibrated.tsv"
    K("egg_specific_calibrated_genes", len(eg), "genes with spliced egg RNA evidence (classes a, b1, b2) and < 2 TPM in every cyst library (egg-specific, calibrated scale)", s3)
    K("egg_specific_calibrated_class_a", ", ".join(eg[eg.egg_evidence_class.str.startswith("a_")].gene_id), "of these, class a (spliced in both libraries, exon coverage above background)", s3)
    K("egg_specific_calibrated_secreted_gpi", len(sg), "of these, predicted secreted or GPI-anchored", "results/host_interface/egg_specific_secreted.calibrated.tsv")
    K("egg_specific_calibrated_secreted_gpi_oaf", int(sg.oaf_member.astype(int).sum()), "of the secreted / GPI egg-specific genes, OAF members", "results/host_interface/egg_specific_secreted.calibrated.tsv")
    rep = sg[sg.egg_evidence_class.astype(str).str.match(r"^(a|b1)_")]          # replicated = classes a, b1 (module 14)
    K("egg_specific_calibrated_replicated_secreted_gpi", len(rep), "of the secreted / GPI egg-specific genes (calibrated scale), those in a replicated class (a, b1: spliced reads in both egg libraries; family genes on their selected gene models, S-006)", "results/host_interface/egg_specific_secreted.calibrated.tsv")
    K("egg_specific_calibrated_replicated_secreted_gpi_oaf", int(rep.oaf_member.astype(int).sum()), "of the replicated (a, b1) secreted / GPI egg-specific genes, OAF members", "results/host_interface/egg_specific_secreted.calibrated.tsv")
    # egg_specific_interim_strict_lenient, withdrawn_r0__egg_specific_incl_unspliced_classes,
    # withdrawn_r0__top_egg_transcript_interim (interim TPM rule / unspliced classes; withdrawn): removed in round 2
    # ---- family genes in the strongest egg class; the cyst-expressed example (member table)
    mt = tsv(GENEMODELS / "family_member_table.tsv", keep_default_na=False)
    ev = tsv(EXPR / "egg_evidence_genes.tsv", usecols=["gene_id", "egg_evidence_class"])
    fam = set(mt[mt.family_class.isin(["OAF_member", "OAF_oncA_mixed"]) & (mt.row_type == "gene")].gene_id)
    ca_ = sorted(set(ev[ev.egg_evidence_class.astype(str).str.startswith("a_")].gene_id) & fam)
    K("oaf_egg_class_a_genes", ", ".join(ca_) or "none", "OAF unit-bearing genes in egg evidence class a (spliced in both egg libraries AND exon coverage above the genomic-DNA background)", "results/expression/egg_evidence_genes.tsv")
    x = mt[mt.gene_id == "TsM_001033600"]
    if len(x):
        x = x.iloc[0]
        ng_ = len([g_ for g_ in str(x.non_egg_stage_groups_with_spliced_reads).split(";") if g_])
        K("wpe_example_TsM_001033600_short", f"{int(x.spliced_unique_non_egg_libraries_selected_model):,} unique spliced fragments in {ng_} cyst, scolex or bladder-wall stage groups; {x.egg_spliced_selected_model_rep1} / {x.egg_spliced_selected_model_rep2} in the egg libraries",
          "TsM_001033600: spliced reads on the selected model outside eggs vs the two full-depth egg libraries (short form of wpe_example_TsM_001033600)", "results/integrated/gene_models/family_member_table.tsv")
        K("wpe_example_TsM_001033600_model_status", f"model_unresolved {x.model_unresolved}; integrity {'pass' if str(x.integrity_pass) == 'True' else 'fail'}",
          "TsM_001033600: status of its selected gene model", "results/integrated/gene_models/family_member_table.tsv")
    # ---- read-based: libraries, gene-level collapse, sample identity, assembly-SNV check
    cs = read_input("collapsed_summary")
    ok = cs[~cs.genotype_group.astype(str).str.contains("unusable|not interpretable", case=False) & (cs.sample_id != "SRR644531")]
    K("read_libraries_total", len(cs), "public T. solium genomic read libraries examined", "results/read_based/collapsed_summary.tsv")
    K("read_libraries_interpretable", len(ok), "of these, interpretable for depth (two excluded: uneven coverage; 0.43x)", "results/read_based/collapsed_summary.tsv")
    # readcn_gene_frac_ge1_5__{all_genes,oaf_loci,oncA_like} (round-0 locus list): removed in round 2 (read table
    # r2read_prop_ge1_5__*; `supersedes`)
    si = tsv(READS / "sample_identity.tsv")
    pp = si[(si.metric == "opposite_homozygotes") & (si.comparison == "SRR646564 vs SRR650708")]
    K("read_identity_peru_pair_opposite_homozygotes", int(pp.value.iloc[0]) if len(pp) else "NA", "opposite homozygotes between the two Peruvian HiSeq libraries (same genotype)", "results/read_based/sample_identity.tsv")
    pool = si[(si.metric == "frac_sites_both_alleles") & (si.comparison == "SRR522868") & (si.test == "a_454_allele_presence") & (si.n_sites.astype(float) >= 100)]
    K("read_identity_mex_pool_both_alleles", _rng(pool.value, 0, pct=True), "Mexican 454 GS20 library SRR522868: fraction of genotype-informative sites (site sets with >= 100 sites) showing both alleles (a pool of >= 2 genotypes)", "results/read_based/sample_identity.tsv")
    sv = tsv(READS / "assembly_snv_read_check.tsv")
    pe = sv[sv.compared_assembly.isin(["tsol_hua", "tsol_pun"]) & (sv.type == "SNV") & ~sv.read_check.str.startswith("not_assessable")]
    K("read_assembly_snv_peru_placeable", len(pe), "Peruvian-assembly vs WBPS SNVs at family loci that can be placed on WBPS and checked with reads", "results/read_based/assembly_snv_read_check.tsv")
    K("read_assembly_snv_peru_assembly_errors", int(pe.read_check.str.startswith("Peruvian-assembly error").sum()), "of these, Peruvian-assembly errors (no Peruvian read carries the base)", "results/read_based/assembly_snv_read_check.tsv")
    K("read_assembly_snv_peru_confirmed_fixed", int(pe.read_check.str.contains(r"fixed difference", regex=True).sum() - pe.read_check.str.contains("not a fixed").sum()), "of these, confirmed by the reads as homozygous differences between the Mexican and the Peruvian genotype (table text 'fixed difference'; ruled wording: homozygous difference between two sequenced genotypes, not a population statement)", "results/read_based/assembly_snv_read_check.tsv")
    # ---- loci: cross-assembly comparison of ALL WBPS fixed-rule loci (reciprocal_wga_r2; four states)
    for ds in ("tsol_mex", "tsol_hua", "tsol_pun"):
        p_ = LOCN / f"crossasm/tsol_wbps__vs__{ds}.summary.tsv"
        xsrc = f"results/loci_next/crossasm/tsol_wbps__vs__{ds}.summary.tsv"
        if not p_.exists():
            K(f"locval_crossasm_genome__{ds}", PENDING_B, f"all WBPS fixed-rule loci by cross-assembly state in {ds} (phase B)", xsrc, PENDING_B)
            K(f"locval_crossasm_genome_absent__{ds}", PENDING_B, f"WBPS fixed-rule loci called absent in {ds} (phase B)", xsrc, PENDING_B)
            continue
        cx = tsv(p_)
        cx = cx[(cx.region == "all") & (cx.subset == "all") & (cx.reason == "ALL")].set_index("state").n
        K(f"locval_crossasm_genome__{ds}", f"`present` {int(cx.get('present', 0)):,}; `present_degraded` {int(cx.get('present_degraded', 0))}; `absent` {int(cx.get('absent', 0))}; `not_assessable` {int(cx.get('not_assessable', 0))}",
          f"all WBPS fixed-rule loci by cross-assembly state in {ds} (reciprocal + whole-genome alignment, four states; not a statement about isolates)", xsrc)
        K(f"locval_crossasm_genome_absent__{ds}", int(cx.get("absent", 0)), f"WBPS fixed-rule loci called absent in {ds}", xsrc)
    cal = LOCN / "crossasm/calibration_same_isolate.tsv"
    if cal.exists():
        C_ = tsv(cal)
        for r in C_[C_.subset == "all"].itertuples():
            K(f"locval_crossasm_same_isolate__{r.assembly_a}__vs__{r.assembly_b}",
              f"{int(r.absent)} of {int(r.assessable):,} assessable loci in state `absent` (one-sided 95 % upper bound {100 * float(r.false_absent_ub95):.3f} %); `not_assessable` {100 * float(r.frac_not_assessable):.1f} %; reciprocal pairs {100 * float(r.reciprocal_frac_of_present):.1f} % of placed loci",
              f"same-isolate calibration of the cross-assembly states, {r.assembly_a} loci in {r.assembly_b} (both assemblies of the Mexican isolate)", "results/loci_next/crossasm/calibration_same_isolate.tsv")
    # ---- withdrawn_r0__* (round-0 values of withdrawn claims): removed in round 2 (key_numbers_removed.tsv); the round-0
    # values stay in the round-0 old -> new tables (key_numbers_changes_round0.tsv / key_numbers_removed_round0.tsv)
    ac = tsv(EXPR / "activation_response_counts.tsv").set_index("gene_set")
    K("activation_responsive_triple", f"{int(ac.new_activation_responsive['genome'])} / {int(ac.new_activation_responsive['adhesome_356'])} / {int(ac.new_activation_responsive['surface_candidates_217'])}",
      "activation-responsive genes under the fixed definition: genome / adhesome / predicted-extracellular adhesome", "results/expression/activation_response_counts.tsv")


# ---------------------------------------------------------------------------------------------------- polish (phase 4)
def polish_keys(M):
    """keys added in the integration polish pass (round 1, phase 4). Every value is read from a result table by code;
    added keys only (no existing key renamed or removed)."""
    # ---- F6: detection limit at the length of the Tso31 coding sequence (selected model)
    T = tsv(GENEMODELS / "family_member_table.tsv", keep_default_na=False)
    tso = T[(T.row_type == "gene") & (T.gene_id == "TsM_000203200")].iloc[0]
    cds_nt = 3 * (int(tso.protein_length) + 1)
    msrc = "results/integrated/gene_models/family_member_table.tsv"
    K("tso31_selected_model_cds_nt", cds_nt, "Tso31 (TsM_000203200): coding sequence of the selected (curated) model incl. the stop codon, nt (3 x (protein length + 1))", msrc)
    dp = tsv(EXPR / "egg_detection_power.tsv")
    base = dp[(dp.depth_definition == "spliced_matched") & (dp.probability == 0.95)
              & dp.criterion.astype(str).str.startswith(">= 1 unique spliced") & dp.library.isin(["egg_rep1", "egg_rep2"])]
    lens = sorted(float(v) for v in base.exonic_length.dropna().unique())
    lo = max([v for v in lens if v <= cds_nt], default=lens[0])
    hi = min([v for v in lens if v >= cds_nt], default=lens[-1])
    dsrc = "results/expression/egg_detection_power.tsv"
    K("egg_detection_power_lengths__tso31", f"{int(lo):,}-{int(hi):,}" if lo != hi else f"{int(lo):,}", "the exonic lengths (nt) tabulated in egg_detection_power.tsv that bracket the Tso31 coding sequence (tso31_selected_model_cds_nt)", dsrc)
    for ap, k, d in (("analytic_poisson", "poisson", "ideal (Poisson) sampling"),
                     ("analytic_negative_binomial", "negbin", "negative binomial with the over-dispersion observed between the two egg libraries")):
        x = base[(base.approach == ap) & base.exonic_length.isin([lo, hi])].tpm_required.astype(float)
        K(f"egg_detection_power_tpm_{k}__tso31_lengths", f"{x.min():,.0f}-{x.max():,.0f}",
          f"TPM a multi-exon transcript of egg_detection_power_lengths__tso31 nt needs for >= 1 unique spliced egg fragment with 95 % probability, per egg library (range over the two lengths and both libraries; {d}; mRNA-equivalent depth matched on spliced fragments): zero spliced reads cannot exclude expression below about this level", dsrc)
    # ---- F7: readcn_large_orthogroup_min_tsol_genes / readcn_gene_frac_ge1_5__large_orthogroups removed in round 2
    # (read table r2read_prop_ge1_5__genes_in_orthogroups_ge10_tsol_nonfamily__range_five; `supersedes`)
    # ---- F8: egg-specific secreted / GPI genes on the selected (evidence-graded) gene models
    eg = tsv(HOSTIF / "egg_specific_genes.calibrated.tsv", dtype={"gene_id": str})
    es = tsv(HOSTIF / "egg_specific_secreted.calibrated.tsv", dtype={"gene_id": str})
    wbps_sg = set(es.gene_id[es.secretion_subset == "secreted_or_gpi"])
    TG = T[T.row_type == "gene"].set_index("gene_id")
    sel_sg, changed = set(), []
    for g_ in eg.gene_id:
        if g_ in TG.index and TG.model_selected_source[g_] != "WBPS":      # selected model differs from WBPS19
            on_sel = bool(re.search(r"secreted|GPI", str(TG.secretion_prediction[g_])))
            if on_sel != (g_ in wbps_sg):
                changed.append(g_)
            if on_sel:
                sel_sg.add(g_)
        elif g_ in wbps_sg:
            sel_sg.add(g_)
    oaf_ = set(eg.gene_id[eg.oaf_member.astype(int) == 1])
    hsrc = "results/host_interface/egg_specific_genes.calibrated.tsv; results/integrated/gene_models/family_member_table.tsv"
    ch_ = sorted(changed)
    K("egg_specific_calibrated_prediction_changed_on_selected_models", (", ".join(ch_[:-1]) + " and " + ch_[-1]) if len(ch_) > 1 else (ch_[0] if ch_ else "none"), "calibrated egg-specific genes whose secreted-or-GPI call changes when the WP-E selected model replaces the WBPS19 model (module 14 predicts on WBPS19 models)", hsrc)
    K("egg_specific_calibrated_secreted_gpi__selected_models", len(sel_sg), "calibrated egg-specific genes predicted secreted or GPI-anchored when every gene uses its WP-E selected model (prediction of the member table for genes whose selected model is not WBPS19, module-14 call otherwise)", hsrc)
    K("egg_specific_calibrated_secreted_gpi_oaf__selected_models", len(sel_sg & oaf_), "of these, OAF members (module-14 oaf_member flag)", hsrc)
    # ---- section 6: like-for-like round-0 consistency counts (the round-0 key counted rows)
    r0c = frozen(intlib.R0_CONSISTENCY)            # frozen round-0 audit (tracked; sha256-checked; S3-02)
    c0 = tsv(r0c)
    K("consistency_items_round0_distinct", int(top_level_issues(c0).id.nunique()), "round-0 consistency audit (frozen copy): distinct issue ids, per-species sub-rows (C03.tsag ...) not counted; the round-0 key consistency_items counted rows", rel_(r0c))
    K("consistency_rows_round0", len(c0), "round-0 consistency audit (frozen copy): rows incl. per-species sub-rows (= the round-0 value of consistency_items)", rel_(r0c))
    # ---- consistency C38: label 'TSO45-4B' still applied to the TSO45-4 gene (current files)
    LO = tso45_4b_occurrences()
    LW = LO[LO.use == "wrong"]
    for k, d in (("document", "module summaries, READMEs and docs (.md)"), ("code", "code (.py / .sh / .R)"),
                 ("table_or_figure_data", "result tables and figure data")):
        K(f"label_TSO45_4B_wrong_lines__{k}", int((LW.kind == k).sum()), f"lines that still apply the label 'TSO45-4B' to the TSO45-4 gene / TsM_001089500 / L011 in {d}, outside module 11 (intlib.tso45_4b_occurrences; current files)", "results/integrated/consistency_issues.tsv (C38)")


# ---------------------------------------------------------------------------------------------------- independent audit (round 1)
OAF_NAMED_TYPES = ["18K", "16K", "45W_d1", "45W_d2", "Tso31_d1", "Tso31_d2", "EG95", "oncB"]


def audit_r1_keys(M):
    """keys added to resolve the independent audit of the round-1 synthesis (manifests/integration_independent_audit.*).
    Every value is read from a result table by code, with the auditor's filter; added keys only (no existing key is
    renamed, removed or redefined)."""
    T = tsv(GENEMODELS / "family_member_table.tsv", keep_default_na=False)
    src_t = GM + "family_member_table.tsv"
    TG = T[T.row_type == "gene"]
    oafg = TG[TG.family_class.isin(["OAF_member", "OAF_oncA_mixed"])]
    # ---- blocker 1: predicted secreted or GPI-anchored (selected models) vs OAF region predicted extracellular
    sg = oafg.secretion_prediction.str.match(r"predicted (secreted|GPI-anchored)")
    K("wpe_oaf_secreted_or_gpi", f"{int(sg.sum())} / {len(oafg)}", "OAF unit-bearing genes (OAF_member + OAF_oncA_mixed) whose selected gene model is predicted secreted (signal peptide, no TM segment) or GPI-anchored (signal peptide + PredGPI omega site); prediction, not localisation. Not the same as oaf_surface_effective (OAF region predicted extracellular, which also counts single-pass membrane genes)", src_t, dset="membership")
    # ---- blocker 2: T. multiceps / Echinococcus orthology relations and outcome of the 42 OAF genes
    rel_order = ["1:1", "1:many", "many:1", "many:many"]
    for sp_, nm in (("tmul", "T. multiceps"), ("emul", "E. multilocularis"), ("egra", "E. granulosus")):
        ot = oafg[f"{sp_}_orthology_type"]
        K(f"wpe_oaf_with_orthologue__{sp_}", int((ot != "NA").sum()), f"OAF unit-bearing genes with >= 1 {nm} orthologue (member-table column {sp_}_orthology_type not NA)", src_t, dset="membership")
        K(f"wpe_oaf_orthology_types__{sp_}", ", ".join(f"{r_} {int((ot == r_).sum())}" for r_ in rel_order),
          f"OAF unit-bearing genes by {nm} orthology relation (all four relation types, zeros included)", src_t, dset="membership")
        K(f"wpe_oaf_orthology_several_tsol__{sp_}", int(ot.isin(["many:1", "many:many"]).sum()), f"OAF unit-bearing genes whose {nm} relation has several T. solium genes (many:1 or many:many): a call transfers to a group of T. solium genes, not to one gene", src_t, dset="membership")
    oc = oafg.tmul_oncosphere_call
    K("wpe_oaf_xspecies_call_other_stage_max__tmul", int(oc.str.startswith("other_stage_max").sum()), "OAF unit-bearing genes whose T. multiceps orthologue(s) are maximal in a stage other than the oncosphere (all other_stage_max:* calls; n = 1 library per stage)", src_t, dset="membership")
    for nm in ("TSOL18", "TSOL16A"):
        x = TG[TG.corrected_name == nm]
        K(f"wpe_tmul_orthology_type__{nm}", x.tmul_orthology_type.iloc[0] if len(x) else "NA", f"{nm}: orthology relation to T. multiceps (member-table column tmul_orthology_type)", src_t)
    # ---- major 2: rows with spliced reads outside eggs and none in eggs, by kind of row
    egg0 = (T.egg_spliced_selected_model_rep1.astype(int) + T.egg_spliced_selected_model_rep2.astype(int)) == 0
    ce = T[(T.spliced_unique_non_egg_libraries_selected_model.astype(int) > 0) & egg0]
    K("wpe_members_cyst_spliced_no_egg__oaf_genes", int(((ce.row_type == "gene") & ce.family_class.isin(["OAF_member", "OAF_oncA_mixed"])).sum()), "of wpe_members_cyst_spliced_no_egg: OAF unit-bearing WBPS19 genes", src_t)
    K("wpe_members_cyst_spliced_no_egg__oaf_loci_without_gene_model", int(((ce.row_type == "locus_without_gene_model") & ce.family_class.isin(["OAF_member", "OAF_oncA_mixed"])).sum()), "of wpe_members_cyst_spliced_no_egg: OAF loci without a WBPS19 gene model", src_t)
    K("wpe_members_cyst_spliced_no_egg__oncA_like_only_genes", int(((ce.row_type == "gene") & (ce.family_class == "oncA_like")).sum()), "of wpe_members_cyst_spliced_no_egg: oncA-like-only genes (not OAF)", src_t)
    # ---- major 3: the final WBPS19 exon of the L060 hybrid, per library (L084: round-2 fragment, no such key)
    S = tsv(GENEMODELS / "model_selection.tsv", keep_default_na=False).set_index("unit_id")
    IE = tsv(GENEMODELS / "model_intron_evidence.tsv", keep_default_na=False)
    for g, nm in (("TsM_000334200", "l060"),):
        wi = IE[(IE.unit_id == g) & (IE.model_id == f"WBPS:{g}")]
        ci = IE[(IE.unit_id == g) & IE.model_id.str.startswith("curated:")]
        si = IE[(IE.unit_id == g) & (IE.model_id == S.model_selected[g])]
        rs = si[si.apply(lambda x: ((wi.intron_start == x.intron_start) & (wi.intron_end == x.intron_end)).any()
                         and not ((ci.intron_start == x.intron_start) & (ci.intron_end == x.intron_end)).any(), axis=1)]
        noneg = [sum(int(p.split(":")[1]) for p in str(s_).split(";") if ":" in p and not p.startswith("egg"))
                 for s_ in rs.stage_groups_with_reads]
        K(f"wpe_{nm}_hybrid_final_intron_egg_libraries", "; ".join(f"{int(a)} / {int(b)}" for a, b in zip(rs.egg_full_rep1_unique, rs.egg_full_rep2_unique)) or "none",
          f"{g}: unique spliced fragments on the WBPS19 intron of the hybrid's final exon in egg library 1 / egg library 2 (full depth)", GM + "model_intron_evidence.tsv")
        K(f"wpe_{nm}_hybrid_final_intron_non_egg", sum(noneg), f"{g}: unique spliced fragments on the hybrid's final WBPS19 intron in all cyst, scolex and bladder-wall libraries together (stage_groups_with_reads without the egg groups)", GM + "model_intron_evidence.tsv")
    # ---- minor G015: egg RNA evidence classes are computed on WBPS19 models
    ni = pd.to_numeric(TG.n_introns.replace({"": "0", "NA": "0"}), errors="coerce").fillna(0)
    se = TG[(TG.egg_rna_evidence_gene == "not_assessable_single_exon") & (ni > 0)]
    K("wpe_egg_class_single_exon_but_selected_multiexon", len(se), "family genes whose egg_rna_evidence (computed on the WBPS19 model) is not_assessable_single_exon although the selected model has introns", src_t)
    K("wpe_egg_class_single_exon_but_selected_multiexon_units", ", ".join(se.gene_id) or "none", "genes of wpe_egg_class_single_exon_but_selected_multiexon", src_t)
    # ---- response R2-12: the locus where RNA supports the WBPS19 model in part
    wv = tsv(GENEMODELS / "wbps_vs_curated_models.tsv", keep_default_na=False)
    part = wv[(wv.in_round0_comparison_set_15.astype(str) == "True") & (wv.rna_verdict == "WBPS_supported_in_part_and_contradicted_in_part")]
    K("wpe_15loci__loci_WBPS_supported_in_part", ";".join(part.locus.str.replace("tsol_wbps:", "", regex=False)) or "none", "the 15 WBPS loci with a complete curated model: loci where RNA supports the WBPS19 model in part and contradicts it in part", GM + "wbps_vs_curated_models.tsv")
    # ---- major 1: discreteness - what supports it, what weakens it
    bt = tsv(AF / "fn3_type_bottlenecks.tsv")
    nb = bt[bt.type_a.isin(OAF_NAMED_TYPES) & (bt.type_b == "other_OAF_types")].bottleneck_bits.astype(float)
    K("unit_discreteness_named_types_join_bits", f"{nb.min():.1f}-{nb.max():.1f}", "single-linkage level (bits) at which each named OAF type joins the other OAF types (range over the named types)", "results/antigen_family/fn3_type_bottlenecks.tsv")
    lg = float(read_input("fn3_discreteness").set_index("group").L_G_bits["OAF"])
    rv = tsv(AF / "fn3_reference_vs_clusters.tsv")
    cs = tsv(AF / "fn3_cluster_summary.tsv")
    n_oaf = int(rv[(rv.granularity == rv.granularity.iloc[0]) & (rv.reference_class == "OAF")].n_units.sum())
    sl_ = []
    for gr in sorted(rv.granularity.unique()):
        m = re.fullmatch(r"single_linkage_(\d+)bits", gr)
        if not m or not (lg < int(m.group(1)) < nb.min()):
            continue
        x = rv[(rv.granularity == gr)]
        n_in = int(x[(x.reference_class == "OAF") & (x.cluster_derived_class == "OAF")].n_units.sum())
        oc_ = cs[(cs.granularity == gr) & cs.named_types.astype(str).str.contains("18K")]
        n_nt = int((oc_.n_nontaeniid_cestode_units.astype(int) + oc_.n_noncestode_units.astype(int)).sum())
        sl_.append((int(m.group(1)), n_in, n_nt))
    sl_.sort()
    K("fn3_single_linkage_oaf_component_between_levels", f"{' / '.join(str(a[1]) for a in sl_)} of {n_oaf} OAF units at {' / '.join(str(a[0]) for a in sl_)} bits; non-taeniid units {' / '.join(str(a[2]) for a in sl_)}",
      "single-linkage components between the non-cestode join level (unit_discreteness_bits__OAF) and the lowest named-type join level: OAF units in the OAF component and non-taeniid units in it, per threshold", "results/antigen_family/fn3_reference_vs_clusters.tsv; fn3_cluster_summary.tsv")
    mi = sorted({float(g[5:]) for g in cs.granularity if g.startswith("mcl_I")})
    loosest = f"mcl_I{mi[0]}"
    oc_ = cs[(cs.granularity == loosest) & cs.named_types.astype(str).str.contains("18K")]
    K("fn3_mcl_loosest_inflation", mi[0], "lowest MCL inflation of the family-agnostic unit clustering (coarsest clusters)", "results/antigen_family/fn3_cluster_summary.tsv")
    K("fn3_mcl_loosest_oaf_cluster_noncestode_units", int(oc_.n_noncestode_units.astype(int).sum()), "non-cestode units in the cluster holding the named OAF types at the lowest MCL inflation", "results/antigen_family/fn3_cluster_summary.tsv")
    ph = read_input("phylo_stability")
    oa = ph[(ph.clade_kind == "reference") & (ph.clade == "OAF_all")].iloc[0]
    K("phylogeny_OAF_all_runs_recovered", int(oa.n_runs_recovered), "tree runs in which all OAF units form a clade against the oncA-like and generic FnIII context units", "results/antigen_family/phylogeny_r1_clade_stability.tsv")
    K("phylogeny_OAF_all_runs_total", int(oa.n_runs), "tree runs examined for the OAF_all clade", "results/antigen_family/phylogeny_r1_clade_stability.tsv")
    sw = tsv(AF / "membership_minscore_sweep.tsv", keep_default_na=False)
    mc = sw[sw.tag == "mcor"]
    prod = mc[mc.production.astype(str) == "True"].iloc[0]
    flat = mc[(mc.same_species_reference_excluded == prod.same_species_reference_excluded) & mc.min_score.str.match(r"^\d+ bits")].copy()
    flat["b"] = flat.min_score.str.extract(r"^(\d+)")[0].astype(int)
    lo = flat.sort_values("b").iloc[0]
    K("membership_minscore_sweep_lowest_bits", int(lo.b), "lowest flat score floor of the module-10 membership sweep (all unit classes)", "results/antigen_family/membership_minscore_sweep.tsv")
    K("oaf_mcor_genes_called_at_lowest_floor", int(lo.n_OAF_sensu_stricto_incl_mixed), "M. corti genes called OAF unit-bearing at the lowest flat floor of the sweep (same reference exclusion as production; 0 under the production floors)", "results/antigen_family/membership_minscore_sweep.tsv")
    ab = tsv(AF / "absence_statement_by_species.tsv")
    K("oaf_best_unit_bits__hsap", float(ab[ab.tag == "hsap"].best_candidate_OAF_bits.iloc[0]), "best score (bits) of any human FnIII unit against the OAF reference units", "results/antigen_family/absence_statement_by_species.tsv")
    # ---- major 7: OG0000011 holds OAF, oncA-like and non-taeniid genes
    og = tsv(AF / "oaf_orthogroup_OG0000011_r1.tsv")
    ogsrc = "results/antigen_family/oaf_orthogroup_OG0000011_r1.tsv"
    oub = og.new_family_class.isin(["OAF_member", "OAF_oncA_mixed"])
    K("oaf_og11_oaf_unit_bearing_genes", int(oub.sum()), "OAF unit-bearing genes (OAF_member + OAF_oncA_mixed) in root orthogroup OG0000011, all gene sets of the table", ogsrc, dset="membership")
    K("oaf_og11_oncA_like_only_genes", int((og.new_family_class == "oncA_like").sum()), "oncA-like-only genes in OG0000011, all gene sets of the table", ogsrc, dset="membership")
    for sp_ in ("hmic", "mcor"):
        K(f"oaf_og11_genes__{sp_}", int((og.tag == sp_).sum()), f"{sp_} genes in OG0000011 (any class)", ogsrc)
    K("oaf_og11_nontaeniid_oaf_unit_bearing", int((oub & og.tag.isin(["hmic", "mcor"])).sum()), "non-taeniid genes in OG0000011 that carry an OAF unit", ogsrc)
    # ---- major 4 / N103: readcn_oaf_round0_list__* (round-0 locus list) and read_h69y_noninterpretable_library (pileup
    # reads, "0 of 15") removed in round 2; canonical fragment count r2read_var_H69Y__SRR644531__alt_over_total (read table)
    # ---- major 5: secretory groups of the screen - repeat masking, transcription evidence, filters
    rsf = tsv(ORTH / "taeniid_restricted_secretory_families.tsv")
    sup_ = rsf[(rsf.level == "root_OG") & rsf.selection.str.startswith("class_i") & (rsf.n_tsol_wbps > 0) &
               rsf.assessment.astype(str).str.contains("credible") & ~rsf.unit.isin(["OG0000177", "OG0000282", "OG0000346"])]
    rm = sup_[sup_.R1any_repeatmasked.astype(str) == "True"]
    ssrc = "results/orthology/taeniid_restricted_secretory_families.tsv"
    K("screen_secretory_groups_repeatmasked", ", ".join(sorted(rm.unit)) or "none", "of screen_other_supported_secretory_groups: groups whose T. solium members are >= 50 % RepeatMasker-masked (any repeat feature) in a majority, i.e. 'probable repeat / TE-derived' under the any-RepeatMasker rule (assessment_if_any_repeatmasker)", ssrc)
    if len(rm):
        r = rm.sort_values("unit").iloc[0]
        K("screen_og_repeatmasked_tsol_masked", f"{int(round(float(r.frac_tsol_repeatmasker_ge50pct) * int(r.n_tsol)))} of {int(r.n_tsol)}", f"{r.unit}: T. solium members with >= 50 % of exonic bp under WBPS19 RepeatMasker features", ssrc)
        K("screen_og_repeatmasked_assessment_any_rm", r.assessment_if_any_repeatmasker, f"{r.unit}: module-09 assessment under the any-RepeatMasker rule", ssrc)
        K("screen_og_repeatmasked_tsol_cyst_median_ge1", int(r.n_tsol_cyst_median_ge1), f"{r.unit}: T. solium members with median TPM >= 1 over the cyst libraries (basis of 'transcribed')", ssrc)
        K("screen_og_repeatmasked_tsol_spliced", int(r.n_tsol_spliced_support_yes), f"{r.unit}: T. solium members with spliced egg support", ssrc)
    fs = tsv(ORTH / "taeniid_expansion_screen_focal_summary.tsv")
    fsr = fs[(fs.membership == "round1_frozen") & (fs.focal_family == "OAF") & (fs.level == "SF_strict")]
    if len(fsr):
        r = fsr.iloc[0]
        for col, k in (("rank_clean_a", "clean"), ("rank_clean_strict_a", "clean_strict"), ("rank_secretory_clean_a", "secretory_clean")):
            K(f"screen_oaf_superfamily_rank__{k}", r[col], f"rank of the OAF superfamily {r.unit} by taeniid copies under the screen filter '{k}' (clean = not Pfam-TE-derived and not artefact-flagged; clean_strict = clean and not te_suspect_no_domain, >= 80 % of members without a Pfam-GA domain and >= 56 taeniid copies)", "results/orthology/taeniid_expansion_screen_focal_summary.tsv")
    # ---- major 6: the curated OAF loci in the locus-caller benchmark (fixed-rule loci)
    bc = pd.read_csv(LOCV / "bench_curated_tsol_wbps_bits.tsv", sep="\t")
    bsrc = "results/loci_validation/bench_curated_tsol_wbps_bits.tsv"
    a_ = bc[(bc.group == "all") & (bc.locus_set == "all") & (bc.region == "all")].iloc[0]
    c_ = bc[(bc.group == "all") & (bc.locus_set == "clean") & (bc.region == "all")].iloc[0]
    k_ = bc[(bc.group == "complete") & (bc.locus_set == "all") & (bc.region == "all")].iloc[0]
    K("locval_curated_oaf_found", f"{int(a_.found)}/{int(a_.n_curated)}", "module-10 curated OAF loci of the WBPS assembly (round-0 rows) overlapped by any fixed-rule locus", bsrc)
    K("locval_curated_oaf_found__clean", f"{int(c_.found)}/{int(c_.n_curated)}", "... by a clean fixed-rule locus", bsrc)
    K("locval_curated_oaf_complete_found", f"{int(k_.found)}/{int(k_.n_curated)}", "curated OAF loci with a complete model found by any fixed-rule locus", bsrc)
    cf = tsv(LOCN / "benchmark/bench_curated_family_summary_tsol_wbps.tsv").set_index("locus_set")
    csrc = "results/loci_next/benchmark/bench_curated_family_summary_tsol_wbps.tsv"
    K("locval_curated_oaf_family_locus_oaf", f"{int(cf.loc['all', 'new_OAF(taeniid_onco_antigen)'])}/{int(cf.loc['all', 'found'])}", "found curated OAF loci whose family_locus is the OAF (module-10 unit rule on the locus; not independent: the same rule defined the curated set)", csrc)
    K("locval_curated_oaf_library_vote_label_fn3", f"{int(cf.loc['all', 'old_fn3'])}/{int(cf.loc['all', 'found'])}", "round-1 label for comparison only: found curated OAF loci whose library score-vote label was generic fn3 (label no longer used)", csrc)
    # ---- F1: the lineage-specificity comparison with only the OAF removed (oncA-like genes kept)
    wp = OUT / "work/m09_13_canonical/adhesion_enrichment_prespecified.tsv"
    E = tsv(wp).set_index("row_id")
    can = tsv(OUT / "adhesion_enrichment_prespecified_canonical.tsv").set_index("row_id")
    s2 = E.loc["secondary_excl_OAF_only"]
    same = all(float(s2[c]) == float(can.loc["secondary_excl_OAF_only", c]) for c in ("test_with", "test_without", "bg_with", "bg_without"))
    K("lineage_comparison_review_keep_oncA_or", f"{s2.odds_ratio_conditional_mle} (95 % CI {s2.or_ci95_lo}-{s2.or_ci95_hi})" if same else "NA",
      "labelled descriptive row, not read inferentially (supplementary table only): conditional MLE odds ratio with exact 95 % CI with the OAF removed and the oncA-like genes kept (counts lineage_comparison_review_keep_oncA_counts), from the canonical run of 13_enrichment_prespecified.py; no test", rel_(wp))
    # ---- response R2-22: non-taeniid species searched as genomes vs as proteomes only
    nt = ab[~ab.family_order.astype(str).str.contains("Taeniidae")]
    gl = nt[nt.data_level.astype(str).str.contains("genome")]
    po = nt[~nt.data_level.astype(str).str.contains("genome")]
    K("oaf_nontaeniid_searched_genome_level", len(gl), "non-taeniid species searched at genome level (with or without a gene set)", "results/antigen_family/absence_statement_by_species.tsv")
    K("oaf_nontaeniid_searched_genome_level_species", ", ".join(gl.species), "names of these species", "results/antigen_family/absence_statement_by_species.tsv")
    K("oaf_nontaeniid_searched_proteome_only", len(po), "non-taeniid species searched as gene sets (proteomes) only", "results/antigen_family/absence_statement_by_species.tsv")
    K("oaf_nontaeniid_searched_proteome_only_species", ", ".join(po.species), "names of these species", "results/antigen_family/absence_statement_by_species.tsv")


# ---------------------------------------------------------------------------------------------------- round 2 (final integration)
sys.path.insert(0, str(REPO / "workflow" / "lib"))
import family_membership as FM  # noqa: E402  (frozen membership loader; verifies config/frozen/SHA256SUMS)

R2_EVIDENCE_CLASSES = ["RNA_supported_complete", "RNA_supported_partial", "homology_only", "contradicted",
                       "fragment_of_gene_split_across_contigs", "single_exon_not_assessable"]
R2_FRAGMENT_FLAGS = ["proven_by_transcript", "probable", "possible_contig_edge_only", "none"]


def round2_keys():
    """keys added in the round-2 final integration (A2). Every value is read from a table or the frozen membership."""
    prov = FM.provenance()
    fsrc = "config/frozen/VERSION"
    K("membership_freeze_id", prov["freeze_id"], f"identifier of the frozen family membership every count uses (created {prov['created']}; reader workflow/lib/family_membership.py)", fsrc)
    K("membership_freeze_sha256__family_membership", prov["sha256"], "sha256 of config/frozen/family_membership.tsv (gene table of the freeze)", "config/frozen/SHA256SUMS")
    K("membership_freeze_sha256__family_loci_membership", prov["loci_sha256"], "sha256 of config/frozen/family_loci_membership.tsv (locus table of the freeze)", "config/frozen/SHA256SUMS")
    K("membership_freeze_sets_sha256", prov["sets_sha256"], "sha256 over the set columns of the freeze (identical sets give an identical value; freeze 2 = freeze 1 sets)", fsrc)
    fz = FM.load("tsol_wbps")
    oaf = fz[fz.in_OAF.astype(str) == "True"]
    msrc = "config/frozen/family_membership.tsv"
    n = len(oaf)
    K("oaf_canonical_small_antigen_excl_fragments__tsol_wbps", int(oaf.canonical_small_antigen_r2.astype(str).eq("True").sum()),
      f"OAF unit-bearing T. solium WBPS gene models with the canonical small-antigen architecture AFTER removing proven / probable fragments of genes split across contigs (frozen column canonical_small_antigen_r2, in_OAF; rule canonical_small_antigen_r2_basis); by annotated architecture: oaf_canonical_small_antigen__tsol_wbps", msrc, dset="membership")
    for c in R2_EVIDENCE_CLASSES:
        K(f"oaf_models_evidence_class_r2__{c}", int((oaf.model_evidence_class_r2 == c).sum()), f"of the {n} annotated gene models carrying OAF units (T. solium WBPS), round-2 gene-model evidence class {c} (frozen column model_evidence_class_r2; S-025)", msrc, dset="membership")
    other = sorted(set(oaf.model_evidence_class_r2) - set(R2_EVIDENCE_CLASSES))
    assert not other, f"unexpected model_evidence_class_r2 values {other}"
    K("oaf_models_rna_supported_in_whole_or_part", f"{int(oaf.model_evidence_class_r2.isin(R2_EVIDENCE_CLASSES[:2]).sum())} / {n}", "annotated gene models carrying OAF units that are RNA-supported in whole or in part (RNA_supported_complete + RNA_supported_partial; frozen column model_evidence_class_r2)", msrc, dset="membership")
    for c in R2_FRAGMENT_FLAGS:
        K(f"oaf_models_fragment_flag__{c}", int((oaf.fragment_flag == c).sum()), f"of the {n} annotated gene models carrying OAF units, fragment flag {c} (frozen column fragment_flag)", msrc, dset="membership")
    assert int(oaf.fragment_flag.isin(R2_FRAGMENT_FLAGS).sum()) == n, "unexpected fragment_flag value"
    gc = tsv(GENEMODELS / "r2_gene_complement_statement.tsv", keep_default_na=False)
    r_ = gc[(gc.table_part == "per_set_summary") & gc.set.str.startswith("OAF unit-bearing WBPS19 gene models")].iloc[0]
    assert int(r_.n_models_or_loci) == n, f"r2_gene_complement_statement.tsv: {r_.n_models_or_loci} OAF models vs freeze {n}"
    K("oaf_distinct_genes_range", f"{r_.distinct_genes_lower_bound}-{r_.distinct_genes_upper_bound}", f"distinct genes represented by the {n} annotated gene models carrying OAF units (some are fragments of one gene on different contigs; a lower bound for copies)", "results/integrated/gene_models/r2_gene_complement_statement.tsv", dset="membership")
    # final integration, agent F (synthesis template): keys the final synthesis needs that no table key states
    can_any = oaf.canonical_small_antigen.astype(str).eq("True")
    can_r2 = oaf.canonical_small_antigen_r2.astype(str).eq("True")
    completed = can_any & ~can_r2 & oaf.gene_level_protein_status_r2.astype(str).eq("complete_protein")
    K("oaf_canonical_small_antigen_incl_completed__tsol_wbps", int((can_r2 | completed).sum()),
      "OAF unit-bearing T. solium WBPS gene models with the canonical small-antigen architecture if fragments whose gene-level protein is complete after completion from another assembly are counted (frozen columns: canonical_small_antigen_r2 True, or canonical_small_antigen True with gene_level_protein_status_r2 complete_protein); OWNER QUESTION (REPORT_B 13.3): report beside oaf_canonical_small_antigen__tsol_wbps (by annotated architecture) and oaf_canonical_small_antigen_excl_fragments__tsol_wbps", msrc, dset="membership")
    es = tsv(REPO / "results/expression/r2_egg_splice_selected_models_summary.tsv", keep_default_na=False)
    esrc = "results/expression/r2_egg_splice_selected_models_summary.tsv"
    eco = es[(es.unit_set == "OAF_42_annotated_gene_models") & (es.scale == "new_selected_model_coding_only")]
    n_genes = int(pd.to_numeric(eco.n_distinct_genes_at_level).sum())
    for lev in ("spliced_replicated_strong", "spliced_replicated", "spliced_one_library"):
        r_ = eco[eco.level == lev]
        assert len(r_) == 1, lev
        K(f"oaf_egg_rna_evidence_coding_only__{lev}", f"{int(float(r_.n_distinct_genes_at_level.iloc[0]))} / {n_genes}",
          f"distinct GENES among the annotated OAF gene models whose egg class on the selected gene model, counted on CODING introns only (the conservative reading beside the class basis coding + UTR introns; S-006), is {lev}; a joined model and its 3' fragment (TsM_000085200 + TsM_000120000) are one gene; per-model tallies: egg_class_oaf42_new_coding_only_{lev}", esrc, dset="membership")
    afk = tsv(REPO / "results/antigen_family/r2_key_numbers.tsv", keep_default_na=False).set_index("name").value
    lv = [float(x) for x in str(afk["r2_successive_removal_noncestode_bits"]).split(";")] + [float(afk["r2_L_mcorti_without_bridge"])]
    K("r2_boundary_band_bits", f"{int(np.floor(min(lv)))}-{int(np.ceil(max(lv)))}",
      "sensitivity band of the family boundary (bits): lowest and highest level at which the first unit outside the taeniid prototypes joins the OAF single-linkage component (successive removal of the joining units, r2_successive_removal_noncestode_bits, and the M. corti join without the bridging unit, r2_L_mcorti_without_bridge), rounded outward to whole bits; the frozen floor unit_rule_min_bits_OAF lies at its top (S1-08, ruling 6)",
      "results/antigen_family/r2_key_numbers.tsv", dset="membership")
    # S1-14: mixed-architecture verification (frozen column, every tag; NA for non-mixed genes)
    al = FM.load()
    mx = al[al.mixed_architecture_verification_r2.notna() & (al.mixed_architecture_verification_r2.astype(str) != "")]
    K("mixed_architecture_models_r2", len(mx), "gene models combining OAF and oncA-like units (count class OAF_oncA_mixed) over all tags of the freeze (frozen column mixed_architecture_verification_r2 not NA)", msrc)
    for v, k_ in mx.mixed_architecture_verification_r2.value_counts().sort_index().items():
        K(f"mixed_architecture_models_r2__{_slug(v)}", int(k_), f"of these, verification status {v} (verified = single transcript shown by spliced reads; partly = partly supported; untested = no expression or no transcript data)", msrc)
        K(f"mixed_architecture_models_r2__{_slug(v)}__by_tag", ", ".join(f"{t} {int(c)}" for t, c in mx[mx.mixed_architecture_verification_r2 == v].tag.value_counts().sort_index().items()), f"tags of the mixed models with verification status {v}", msrc)
    # S1-15: OAF count relative to size-matched orthogroups, all seven Taeniidae, with percentiles (primary + root-OG)
    lf = tsv(ORTH / "r2_large_family_share_oaf_table.tsv", keep_default_na=False)
    lsrc = "results/orthology/r2_large_family_share_oaf_table.tsv"
    for ref, k_ in (("N7_excl_TE_excl_focal", "taeniidae_og"), ("rootOG_excl_TE_excl_focal", "root_og")):
        x = lf[(lf.focal_family == "OAF") & (lf.reference == ref)]
        for r in x.itertuples():
            K(f"oaf_size_matched_ratio_pctl__{k_}__{r.species}", f"{r.ratio_obs_to_matched_pooled} (P{r.percentile_in_matched})",
              f"{r.species_name}: OAF genes observed / expected from the species' pooled share of size-matched {'Taeniidae-level' if k_ == 'taeniidae_og' else 'root-level'} orthogroups (reference {ref}; {r.reference_use}); P = percentile of the share among the matched orthogroups; assembled gene models only, no statement of relative family size between species (S1-15)", lsrc)
    # S3-10: the one host statement kept
    hd = tsv(ORTH / "r2_host_similarity_definition.tsv", keep_default_na=False).iloc[0]
    hsrc = "results/orthology/r2_host_similarity_definition.tsv"
    K("host_high_identity_full_length_genes_tested", int(hd.n_genes_tested), "adhesion-domain genes tested for high identity to a host protein over the full length (canonical permissive adhesome; human and pig UniProt reference proteomes)", hsrc)
    K("host_high_identity_full_length_n", int(hd.n_high_identity_full_length), f"of these, genes with high identity over the full length ({hd.definition})", hsrc)
    K("host_high_identity_full_length_n_fixed_ref_db", int(hd.n_high_identity_full_length_fixed_ref_db), "the same count under the database-size-independent rule (fixed reference database)", hsrc)
    K("host_best_hit_identity_max_pct", hd.max_identity_among_hits_E1e5, "highest identity (%) of any best host hit (E <= 1e-5) among the tested adhesion-domain genes", hsrc)
    # S3-11: the permissive (topology-independent) cross-species layer of the main text
    cl = tsv(ADH / "r2_cross_species_layers_summary.tsv", keep_default_na=False)
    csrc = "results/adhesome/r2_cross_species_layers_summary.tsv"
    for r in cl.itertuples():
        lay = "permissive" if r.layer.startswith("permissive") else "strict_uniform"
        st_ = "ok" if r.use == "main_text" else "supplement_only"
        K(f"xspecies_layer__{lay}__{r.statistic}", r.value, f"{r.layer}: {r.definition} (use: {r.use}; {r.caveat})", csrc, st_,
          dset="permissive_xspecies" if lay == "permissive" else "uniform_xspecies")


MODULE_KEY_TABLES = ["results/antigen_family/r2_key_numbers.tsv", "results/read_based/r2_key_numbers.tsv",
                     "results/integrated/gene_models/r2_key_numbers.tsv", "results/conservation/r2_key_numbers.tsv",
                     "results/loci_next/r2_key_numbers.tsv", "results/structure/r2_key_numbers.tsv",
                     "results/expression/r2_egg_splice_key_numbers.tsv"]
# module key tables whose columns are named differently (renamed on read; the file is never edited)
MODULE_TABLE_COLUMNS = {"results/expression/r2_egg_splice_key_numbers.tsv": {"key": "name", "source": "source_file"}}
EGG_TAB = "results/expression/r2_egg_splice_key_numbers.tsv"
# integrated keys superseded by a key of a module table that has no `supersedes` column (declared here; the integrated
# key is dropped, listed in key_numbers_removed.tsv with replaced_by, and in the duplicate-quantity audit)
SUPERSEDED_BY_MODULE_KEY = {   # integrated key -> (module key, module table)
    "tsol18_egg_spliced_fragments": ("egg_tsol18_coding_plus_utr_unique_rep1; egg_tsol18_coding_plus_utr_unique_rep2", EGG_TAB),
    "tsol16a_egg_spliced_fragments": ("egg_tsol16a_coding_plus_utr_unique_rep1; egg_tsol16a_coding_plus_utr_unique_rep2", EGG_TAB),
}
# integrated keys that state the same quantity as a module key OF THE SAME NAME: dropped from the integrated set when
# both values agree exactly (otherwise the run stops)
SAME_NAME_DROP = {"synteny_groups_OAF_in_ge2_genera_positional": "results/antigen_family/r2_key_numbers.tsv",
                  "synteny_groups_placed": "results/antigen_family/r2_key_numbers.tsv"}
# status of imported rows (module values are never edited): (table, regex on name, status, reason)
PER_FAMILY_LOCUS = r"^[a-z]+_domain_confirmed_set_(?!bits_v|evalue_v)[A-Za-z0-9_]+$"
IMPORT_STATUS = [
    ("results/loci_next/r2_key_numbers.tsv", PER_FAMILY_LOCUS, "not_reported",
     "per-family locus count: not reported (paper policy; triage section 8 'per-family locus counts')"),
    ("results/loci_next/r2_key_numbers.tsv", r"novel", "gated",
     "loci without a gene model: gated on the GPU negative control (S3-08)"),
    ("results/expression/r2_egg_splice_key_numbers.tsv", r"wbps19_introns|^egg_class_[a-z0-9]+_old_", "superseded_basis",
     "on WBPS19 introns (superseded): the old headline basis of the egg splice evidence; family statements use the class "
     "on the SELECTED gene model (S-006, egg_*_coding_plus_utr_* / egg_class_*_new_*); quote only as the old value of an "
     "old -> new statement"),
]


AF_TAB, ST_TAB = "results/antigen_family/r2_key_numbers.tsv", "results/structure/r2_key_numbers.tsv"
MODULE_DUPLICATES = {  # key in one module table -> (table, the key that is the single source); the copy gets status duplicate
    f"{a}": (AF_TAB, ST_TAB, b) for a, b in {
        "r2_struct_n_models": "struct_models_total", "r2_struct_gpu_wall_seconds": "struct_gpu_wall_seconds",
        "r2_struct_gpu_peak_GiB": "struct_gpu_peak_allocated_GiB", "r2_struct_confident_OAF": "struct_confident_n__OAF",
        "r2_struct_confident_generic": "struct_confident_n__generic_FnIII", "r2_struct_confident_oncA": "struct_confident_n__oncA_like",
        "r2_struct_confident_mcorti": "struct_confident_n__Mcorti_candidates", "r2_struct_confident_context": "struct_confident_n__context",
        "r2_struct_esmfold_vs_afdb_median_TM": "struct_predictor_median_TM", "r2_struct_esmfold_vs_afdb_n_pairs": "struct_predictor_n_pairs_used",
        "r2_struct_predictor_adequacy": "struct_predictor_adequacy", "r2_struct_n_pos_heldout_OAF": "struct_calibration_n_positives_heldout_OAF",
        "r2_struct_n_neg_heldout_generic": "struct_calibration_n_negatives_heldout_generic", "r2_struct_AUC": "struct_calibration_AUC",
        "r2_struct_AUC_LOTO": "struct_calibration_AUC_LOTO", "r2_struct_n_LOTO": "struct_calibration_n_positives_LOTO",
        "r2_struct_t_hi": "struct_calibration_t_hi", "r2_struct_t_lo": "struct_calibration_t_lo",
        "r2_struct_mcorti_delta_range": "struct_candidates_Delta_range", "r2_struct_mcorti_delta_above_heldout_generic": "struct_candidates_above_heldout_generic",
        "r2_struct_mcorti_outcomes": "struct_candidates_outcomes", "r2_struct_mcorti_verdict": "struct_verdict_Mcorti",
        "r2_mcorti_wording": "struct_verdict_Mcorti_with_sequence", "r2_struct_oncA_generic_like": "struct_oncA_generic_like",
        "r2_struct_oncA_OAF_like": "struct_oncA_OAF_like", "r2_struct_oncA_undecided": "struct_oncA_undecided",
        "r2_struct_oncA_verdict": "struct_verdict_oncA", "r2_struct_AUC_oncA_vs_generic": "struct_calibration_AUC_oncA_vs_heldout_generic",
        "r2_struct_decision_rule_sha256": "struct_decision_rule_sha256"}.items()}
WITHIN_TABLE_SAME = [  # same quantity twice inside ONE module table (owner's table; reported, both kept, must agree)
    ("ESMFold-model AUC oncA-like vs held-out generic units", "struct_calibration_AUC_oncA_vs_heldout_generic", "struct_oncA_AUC_vs_heldout_generic"),
    ("lower Delta threshold", "struct_calibration_t_lo", "struct_calibration_t_gen95"),
    ("upper Delta threshold", "struct_calibration_t_hi", "struct_calibration_t_oaf05"),
]


def _module_table_path(rel_):
    return GENEMODELS / "r2_key_numbers.tsv" if rel_ == "results/integrated/gene_models/r2_key_numbers.tsv" else REPO / rel_


def import_module_tables(own):
    """the module key tables, BY REFERENCE (read at run time; never copied values). Returns (imported rows, manifest
    rows, supersedes {integrated key -> module key}). Errors: missing table / column, duplicated name, empty value,
    collision between module tables, collision with an integrated key not declared in SAME_NAME_DROP."""
    neg_ok = (LOCN / "negctrl/negctrl_summary.tsv").exists()
    # assemblies held pending_phase_B by this run's locus join (join_loci.py: missing table, or --pending in an interim
    # run while phase B is still running): their loci_next keys (<hua|pun|mex>_*) get the status pending_phase_B (value
    # unchanged), so keys, master and synthesis agree (final integration, 2026-12-13)
    js = OUT / "loci_join_summary.tsv"
    jst = tsv(js, dtype=str, keep_default_na=False) if js.exists() else None
    pend_ds = set(jst.dataset[jst.status == PENDING_B]) if jst is not None else set()
    pend_pfx = tuple(p_ for ds_, p_ in (("tsol_mex", "mex_"), ("tsol_hua", "hua_"), ("tsol_pun", "pun_")) if ds_ in pend_ds)
    rows, man, sup, seen = [], [], {}, {}
    for rel_ in MODULE_KEY_TABLES:
        p = _module_table_path(rel_)
        if not p.exists():
            raise FileNotFoundError(f"module key table missing: {rel_}")
        raw = p.read_bytes()
        t = pd.read_csv(p, sep="\t", dtype=str, keep_default_na=False)
        t = t.rename(columns=MODULE_TABLE_COLUMNS.get(rel_, {}))
        miss = [c for c in ("name", "value", "definition", "source_file") if c not in t.columns]
        if miss:
            raise KeyError(f"{rel_}: missing column(s) {miss}")
        dup = sorted(set(t.name[t.name.duplicated()]))
        if dup:
            raise ValueError(f"{rel_}: duplicated key name(s) {dup[:10]}")
        st = t.status if "status" in t.columns else pd.Series("", index=t.index)
        skip = st.str.contains("superseded|withdrawn", case=False)
        empty = t.name[~skip & (t.value.str.strip() == "")].tolist()
        if empty:
            raise ValueError(f"{rel_}: empty value for key(s) {empty[:10]}")
        for r, s_ in zip(t[~skip].itertuples(), st[~skip]):
            if r.name in seen:
                raise ValueError(f"key name collision between module tables: {r.name} in {seen[r.name]} and {rel_}")
            seen[r.name] = rel_
            status, dfn = "ok", r.definition
            for tab, pat, st_, why in IMPORT_STATUS:
                if tab == rel_ and re.search(pat, r.name):
                    if st_ == "gated":
                        st_ = "requires_negctrl_review" if neg_ok else PENDING_B
                    status, dfn = st_, f"{dfn} [status {st_}: {why}]"
                    break
            if r.name in MODULE_DUPLICATES and MODULE_DUPLICATES[r.name][0] == rel_:
                _, tab2, k2 = MODULE_DUPLICATES[r.name]
                status, dfn = "duplicate", f"{dfn} [status duplicate: same quantity as {k2} of {tab2}, which is the single source; do not quote this copy]"
            if "pending" in r.value.lower():
                status = PENDING_B if "phase_b" in r.value.lower() else "pending"
            if pend_pfx and rel_ == "results/loci_next/r2_key_numbers.tsv" and r.name.startswith(pend_pfx):
                status, dfn = PENDING_B, (f"{dfn} [status {PENDING_B}: this assembly is held pending in this run's locus "
                                          "join (results/integrated/loci_join_summary.tsv); phase B not finished - the final "
                                          "four-assembly join is made after phase B and the migration]")
            rows.append(dict(name=r.name, value=r.value, definition=dfn, source_file=r.source_file, script=rel_,
                             status=status, definition_set="na", key_table=rel_, module_status=s_))
            if "supersedes" in t.columns and getattr(r, "supersedes", ""):
                for old in re.split(r"[;,]\s*", r.supersedes):
                    if old.strip():
                        sup[old.strip()] = (r.name, rel_)
        for old, (new_, tab_) in SUPERSEDED_BY_MODULE_KEY.items():
            if tab_ == rel_:
                miss_ = [x.strip() for x in new_.split(";") if x.strip() not in set(t.name)]
                if miss_:
                    raise KeyError(f"SUPERSEDED_BY_MODULE_KEY: {old} -> {miss_} not in {rel_}")
                sup[old] = (new_, rel_)
        man.append(dict(key_table=rel_, path=rel_, sha256=hashlib.sha256(raw).hexdigest(), n_rows=len(t),
                        n_imported=int((~skip).sum()), n_not_imported_superseded_or_withdrawn=int(skip.sum())))
    I_ = pd.DataFrame(rows)
    clash = sorted(set(I_.name) & set(own.name))
    bad = [c for c in clash if SAME_NAME_DROP.get(c) != seen[c]]
    if bad:
        raise ValueError(f"key name collision between module 11 and a module table (not declared in SAME_NAME_DROP): {bad}")
    for c in clash:
        a, b = str(own.set_index("name").value[c]), str(I_.set_index("name").value[c])
        if a != b:
            raise ValueError(f"{c}: integrated value {a!r} != module value {b!r} ({seen[c]}): same name, different value")
    return I_, pd.DataFrame(man), sup, clash


def _num(v):
    try:
        return float(str(v).replace(",", "").replace(" %", "").strip())
    except ValueError:
        return None


def _eq(a, b):
    na, nb = _num(a), _num(b)
    return (na is not None and nb is not None and abs(na - nb) < 1e-9) or str(a).strip() == str(b).strip()


def _numbers(v):
    return [float(x) for x in re.findall(r"-?\d+(?:\.\d+)?", str(v).replace(",", ""))]


def _fmt_equiv(a, b):
    """same quantity written differently: equal numbers (a shorter decimal is the rounding of the longer one), or one
    text contained in the other. Returns 'exact' / 'format' / 'rounding' / ''."""
    if str(a).strip() == str(b).strip():
        return "exact"
    na, nb = _numbers(a), _numbers(b)
    if na and nb:
        short, long_ = (na, nb) if len(na) <= len(nb) else (nb, na)
        if all(x == y for x, y in zip(short, long_)) and len(short) >= 1:
            return "format"
        def rnd(x, y, sx):
            d = len(sx.split(".")[1]) if "." in sx else 0
            return abs(x - y) <= 0.5 * 10 ** -d + 1e-12
        sa, sb = re.findall(r"-?\d+(?:\.\d+)?", str(a).replace(",", "")), re.findall(r"-?\d+(?:\.\d+)?", str(b).replace(",", ""))
        if len(na) == len(nb) and all(rnd(x, y, sx if len(sx) <= len(sy) else sy) for x, y, sx, sy in zip(na, nb, sa, sb)):
            return "rounding"
        return ""
    ta, tb = str(a).lower().strip(), str(b).lower().strip()
    return "format" if (ta and tb and (ta in tb or tb in ta)) else ""


def _frac(num_, den_):
    """'num/den' from a fraction 0.9627 + counts -> compare with an integrated '96.3 % (155/161)'."""
    return lambda a, kv: f"({kv[num_]}/{kv[den_]})" in str(a)


LOCUS_PAIRS = [  # (integrated key template, loci_next key template, quantity)  {ds}: tsol_wbps / tsol_mex, {s}: wbps / mex
    ("loci__n_loci__{ds}", "{s}_loci_fixed_rule", "fixed-rule loci"),
    ("loci__n_loci_clean__{ds}", "{s}_loci_clean", "clean loci"),
    ("loci__n_loci_high_confidence__{ds}", "{s}_loci_hc_v1", "high-confidence loci (support v1)"),
    ("loci__n_loci_domain_confirmed__{ds}", "{s}_domain_confirmed_loci", "domain-confirmed loci"),
    ("loci__n_loci_domain_confirmed_set__{ds}", "{s}_domain_confirmed_set", "domain-confirmed set"),
    ("loci__n_loci_novel_high_confidence__{ds}", "{s}_novel_loci_hc", "high-confidence loci without a gene model (gated)"),
    ("loci__n_loci_domain_confirmed_set_novel__{ds}", "{s}_novel_domain_confirmed_set", "domain-confirmed set without a gene model (gated)"),
    ("loci__n_loci_domain_confirmed_set_novel_te_pass__{ds}", "{s}_novel_domain_confirmed_set_te_pass", "... passing the TE filter (gated)"),
] + [(f"loci_sensitivity__{t}__high_confidence__{{ds}}", f"{{s}}_hc_{t}", f"high-confidence loci under {t}") for t in ("bits_v0", "bits_v1", "bits_v2", "evalue_v0", "evalue_v2")] \
  + [(f"loci_sensitivity__{t}__domain_confirmed_set__{{ds}}", f"{{s}}_domain_confirmed_set_{t}", f"domain-confirmed set under {t}") for t in ("bits_v0", "bits_v1", "bits_v2", "evalue_v0", "evalue_v2")]
SAME_QUANTITY = [  # (quantity, integrated / module key A, key B, comparator(a, b) or 'eq', resolution if both are kept)
    ("held-out specificity, five non-cestode species", "unit_rule_heldout_specificity__noncestode", "r2_spec_i_loso_calls", "eq", "both kept: the integrated key is read from the module key at run time and adds the upper bound to its definition"),
    ("held-out specificity, outgroup gene sets", "unit_rule_heldout_specificity__outgroup_gene_sets", "r2_spec_iii_outgroup_calls", "eq", "both kept (read by reference)"),
    ("held-out specificity, non-taeniid cestodes", "unit_rule_heldout_specificity__nontaeniid_cestodes", "r2_spec_iv_cestode_calls", "eq", "both kept (read by reference)"),
    ("predicted recall at the Taeniidae-Hymenolepididae split with its interval", "unit_rule_predicted_recall_pct__hymenolepididae", "r2_recall_TaeHym_point_pct",
     lambda a, b, kv: str(a).startswith(f"{b} % (95 % bootstrap interval {kv['r2_recall_TaeHym_boot95_pct']} %)"), "both kept: the integrated key = point + interval of the module keys"),
    ("predicted recall at the Taeniidae-Mesocestoididae split with its interval", "unit_rule_predicted_recall_pct__mesocestoididae", "r2_recall_TaeMes_point_pct",
     lambda a, b, kv: str(a).startswith(f"{b} % (95 % bootstrap interval {kv['r2_recall_TaeMes_boot95_pct']} %)"), "both kept (read by reference)"),
    ("annotated gene models carrying OAF units, T. solium WBPS", "oaf_members__tsol_wbps", "n_OAF_annotated_gene_models", "eq", "both kept: the same frozen set (freeze test); the paper says '42 annotated gene models'"),
    ("OAF gene models with fragment flag proven_by_transcript", "oaf_models_fragment_flag__proven_by_transcript", "n_OAF_annotated_gene_models_with_fragment_flag_proven", "eq", "both kept (freeze column = gene-model table)"),
    ("OAF gene models with fragment flag probable", "oaf_models_fragment_flag__probable", "n_OAF_annotated_gene_models_with_fragment_flag_probable", "eq", "both kept (freeze column = gene-model table)"),
    ("OAF gene models with fragment flag possible (contig edge only)", "oaf_models_fragment_flag__possible_contig_edge_only", "n_OAF_annotated_gene_models_with_fragment_flag_possible", "eq", "both kept (freeze column = gene-model table)"),
    ("distinct genes represented by the 42 OAF models", "oaf_distinct_genes_range", "distinct_genes_range[OAF unit-bearing WBPS19 gene models (OAF_member + OAF_oncA_mixed, frozen membership)]", "eq", "both kept (the integrated key reads the gene-model statement table)"),
    ("mixed-architecture models verified as single transcripts", "mixed_architecture_models_r2__verified", "mixed_n_verified_single_transcript", "eq", "both kept (freeze column = gene-model table)"),
    ("mixed-architecture models partly supported", "mixed_architecture_models_r2__partly", "mixed_n_partly_supported", "eq", "both kept (freeze column = gene-model table)"),
    ("mixed-architecture models untested", "mixed_architecture_models_r2__untested",
     "mixed_n_untested_no_expression", lambda a, b, kv: _eq(a, int(b) + int(kv["mixed_n_untested_no_transcript_data"])), "both kept: freeze 'untested' = gene-model no_expression + no_transcript_data"),
    ("synteny groups with OAF loci at positionally supported rows in >= 2 genera", "synteny_groups_OAF_in_ge2_genera_positional", "synteny_groups_OAF_in_ge2_genera_positional", "eq", "same name: integrated duplicate dropped, module key kept"),
    ("placed synteny groups", "synteny_groups_placed", "synteny_groups_placed", "eq", "same name: integrated duplicate dropped, module key kept"),
    ("family-locus precision (fixed rule, clean annotated loci)", "locval_family_locus_precision", "wbps_family_precision_domain", lambda a, b, kv: _frac("wbps_family_precision_domain_num", "wbps_family_precision_domain_den")(a, kv) and f"{100 * float(b):.1f} %" in str(a), "both kept (integrated = formatted fraction of the same benchmark row)"),
    ("library-vote label precision (production loci)", "locval_library_vote_label_precision", "wbps_family_precision_old_vote", lambda a, b, kv: _frac("wbps_family_precision_old_vote_num", "wbps_family_precision_old_vote_den")(a, kv) and f"{100 * float(b):.1f} %" in str(a), "both kept (same benchmark row)"),
    ("WBPS fixed-rule loci by cross-assembly state in Mexico: present", "locval_crossasm_genome__tsol_mex", "crossasm_wbps_vs_mex_present", lambda a, b, kv: f"`present` {int(b):,};" in str(a) and f"`not_assessable` {int(kv['crossasm_wbps_vs_mex_not_assessable'])}" in str(a), "both kept (same cross-assembly summary)"),
    ("held-out H69Y count in the non-interpretable Peruvian 454 library", "read_h69y_noninterpretable_library", "r2read_var_H69Y__SRR644531__alt_over_total", None, "integrated pileup-read key removed; canonical fragment count kept (REPORT_C)"),
    ("D. caninum contaminant contigs", "oaf_dcan_contaminant_contigs", "dcan_contaminant_contigs_n", None, "integrated key removed; module 17 key kept (S1-23)"),
    ("D. caninum contaminant contig size", "oaf_dcan_contaminant_mb", "dcan_contaminant_contigs_bp", None, "integrated key removed (2.5 Mb, rounded); module 17 key kept (bp)"),
    ("D. caninum OAF loci on the contaminant contigs", "oaf_dcan_loci_on_contaminant_contigs", "dcan_contaminant_OAF_oncA_loci", None, "integrated key removed; module 17 key kept"),
]
SAME_QUANTITY += [
    ("join level of the first non-cestode unit to the OAF unit group (bits)", "unit_discreteness_bits__OAF", "r2_L_OAF_all_units", "eq", "both kept (module-10 round-1 table and round-2 boundary table agree)"),
    ("expected substitutions per site of an OAF orthologue at the Taeniidae-Hymenolepididae split", "unit_rule_expected_subs_per_site__hymenolepididae", "r2_recall_TaeHym_expected_subs_per_site", "eq", "both kept (agree)"),
    ("T. hydatigena OAF loci", "oaf_members__extra__thyd_genome", "r2read_thyd_OAF_member_n_loci", "eq", "both kept: the same 715 loci (module-10 count; read team's self-alignment input)"),
    ("WBPS19 assembly size (Mb)", "assembly_size_mb__tsol_wbps", "r2read_assembly_size_Mb", "eq", "both kept (agree)"),
    ("WBPS19 assembly size", "assembly_size_mb__tsol_wbps", "wbps_genome_size_bp", lambda a, b, kv: abs(float(a) - int(b) / 1e6) < 0.05, "both kept: Mb (rounded) and bp of the same FASTA"),
    ("WBPS19 sequences", "assembly_n_seqs__tsol_wbps", "wbps_n_contigs", "eq", "both kept (agree)"),
    ("Mexico assembly sequences", "assembly_n_seqs__tsol_mex", "mex_n_contigs", "eq", "both kept (agree)"),
    ("genes whose salmon TPM is unreliable because of the gene model", "genes_expression_unreliable_model", "family_genes_expression_unreliable_model", "different",
     "NOT the same quantity (20 vs 21 in round 2): adhesome genes (master adhesome rows) vs WBPS19 family genes of the member table; they differ by the family gene(s) outside the adhesome named in the definition; both kept with exact definitions (figure-team item 4)"),
    ("TSOL18 curated protein length (aa)", "tsol18_curated_length", "wpe_tsol18_curated_length_aa", "eq", "both kept (agree exactly; the figure code reads tsol18_curated_length)"),
]
for _ds, _s, _o in (("tsol_wbps", "wbps", "mex"), ("tsol_mex", "mex", "wbps")):
    SAME_QUANTITY += [
        (f"fixed-rule loci placed in the other assembly ({_ds})", f"loci__n_loci__{_ds}", f"crossasm_{_s}_vs_{_o}_n_loci", "eq", "both kept (the cross-assembly denominator is all fixed-rule loci)"),
        (f"high-confidence loci placed in the other assembly ({_ds})", f"loci__n_loci_high_confidence__{_ds}", f"crossasm_{_s}_vs_{_o}_hc_n_loci", "eq", "both kept (agree)"),
        (f"high-confidence loci, support v1 ({_ds})", f"loci__n_loci_high_confidence__{_ds}", f"{_s}_loci_hc_v1", "eq", "both kept (agree)")]
    SAME_QUANTITY += [(f"fixed-rule loci under {t} ({_ds})", f"loci_sensitivity__{t}__loci__{_ds}", f"{_s}_loci_fixed_rule", "eq", "both kept (bit-score anchors: the support rule does not change the locus count)") for t in ("bits_v0", "bits_v1", "bits_v2")]
    SAME_QUANTITY += [(f"E-value-anchor loci under {t} ({_ds})", f"loci_sensitivity__{t}__loci__{_ds}", f"{_s}_loci_evalue_anchors", "eq", "both kept (agree)") for t in ("evalue_v0", "evalue_v2")]
for _ds, _s in (("tsol_wbps", "wbps"), ("tsol_mex", "mex")):
    if _ds == "tsol_wbps":    # module 11 emits the positive-control keys for WBPS only
        SAME_QUANTITY.append((f"positive controls found ({_ds})", f"loci_positive_controls_recovered__{_ds}", f"{_s}_positive_controls_found", "different",
                              "NOT the same quantity: integrated = gene models of the controls overlapped (gene-model method, n/n genes); module = control groups (TSOL18, TSOL16, TSOL45 family, Tso31) with >= 1 locus by any method; both kept, definitions say which"))
    for _a, _b, _q in LOCUS_PAIRS:
        SAME_QUANTITY.append((f"{_q} ({_ds})", _a.format(ds=_ds), _b.format(s=_s), "eq", "both kept: module 11's join summary and the locus team's key table read the same fixed-rule tables"))


EXACT_DUPLICATES = set()   # filled by duplicate_audit(): module-table copies whose value equals the single source exactly


PENDING_OWNER_CHECKS = [  # (quantity, regex on read-table key names) - report-only rows of the duplicate audit
    ("TSOL18 unit: joint estimate, read depth AND Y69 read fraction, five libraries (ruling 10 headline, 4.3 [3.6-5.2])",
     r"^r2read_(?:jl__TSOL18_unit_body__depth_allele_fraction_five_libraries__continuous_N|headline_tsol18_joint_estimate)$"),
    ("TSOL18 unit: joint estimate, read depth only, five libraries", r"^r2read_jl__TSOL18_unit_body__depth_five_libraries__continuous_N$"),
    ("TSOL18 unit: joint 25-mer estimate, three Illumina libraries", r"^r2read_jl__TSOL18_unit_body__k_mers_three_Illumina_libraries__continuous_N$"),
    ("T. multiceps OAF read-to-assembly ratio (0.95 vs 0.79 in round 2; C2 resolves)", r"^r2read_.*tmul.*(?:read_to_assembly|readvsasm|ratio_to_assembly)"),
]


def duplicate_audit(D, own_removed, sup):
    """results/integrated/key_duplicate_quantity_audit.tsv: every declared pair of keys stating the same quantity
    (integrated vs module tables and between module tables), checked at run time; plus the integrated keys removed
    because a module key supersedes them. A disagreement of two KEPT keys stops the run."""
    kv = D.set_index("name").value.astype(str).to_dict()
    kt = D.set_index("name").key_table.to_dict()
    rows = []
    for q, a, b, cmp_, res in SAME_QUANTITY:
        va, vb = kv.get(a), kv.get(b)
        if cmp_ is None:                                     # resolution = removal of key a (must be gone)
            if a in kv:
                raise ValueError(f"duplicate audit: {a} should have been removed ({res})")
            rows.append(dict(quantity=q, key_a=a, table_a="integrated (removed)", value_a=own_removed.get(a, ""), key_b=b,
                             table_b=kt.get(b, "MISSING"), value_b=vb if vb is not None else "MISSING",
                             agree="n/a (one removed)", resolution=res))
            if vb is None:
                raise ValueError(f"duplicate audit: the kept key {b} is missing")
            continue
        if va is None or vb is None:
            if a == b and vb is not None and a in own_removed:      # same-name integrated duplicate dropped
                va = own_removed[a]
                ok = _eq(va, vb)
                if not ok:
                    raise ValueError(f"duplicate audit: {a} integrated {va!r} != module {vb!r}")
                rows.append(dict(quantity=q, key_a=a, table_a="integrated (dropped)", value_a=va, key_b=b, table_b=kt[b],
                                 value_b=vb, agree="yes", resolution=res))
                continue
            raise ValueError(f"duplicate audit: key missing for '{q}': {a if va is None else b}")
        gated = PENDING_B in (va, ) or D.set_index("name").status.get(a) in (PENDING_B, "requires_negctrl_review")
        if gated and str(va) == PENDING_B:
            rows.append(dict(quantity=q, key_a=a, table_a=kt[a], value_a=va, key_b=b, table_b=kt[b], value_b=vb,
                             agree="gated", resolution="integrated key pending_phase_B until the negative control exists; module key carries the same gate status"))
            continue
        if cmp_ == "different":
            rows.append(dict(quantity=q, key_a=a, table_a=kt[a], value_a=va, key_b=b, table_b=kt[b], value_b=vb,
                             agree="different quantity", resolution=res))
            continue
        ok = _eq(va, vb) if cmp_ == "eq" else bool(cmp_(va, vb, kv))
        if not ok:
            raise ValueError(f"duplicate audit: '{q}': {a} = {va!r} ({kt[a]}) disagrees with {b} = {vb!r} ({kt[b]})")
        rows.append(dict(quantity=q, key_a=a, table_a=kt[a], value_a=va, key_b=b, table_b=kt[b], value_b=vb, agree="yes", resolution=res))
    for a, (ta, tb, b) in MODULE_DUPLICATES.items():
        va, vb = kv.get(a), kv.get(b)
        if va is None or vb is None:
            raise ValueError(f"duplicate audit: module duplicate pair {a} / {b} incomplete")
        how = _fmt_equiv(va, vb)
        if not how:
            raise ValueError(f"duplicate audit: {a} = {va!r} ({ta}) and {b} = {vb!r} ({tb}) state the same quantity and disagree")
        if how == "exact":
            EXACT_DUPLICATES.add(a)
        rows.append(dict(quantity=f"structure comparison: {b}", key_a=a, table_a=ta, value_a=va, key_b=b, table_b=tb, value_b=vb,
                         agree=f"yes ({how})", resolution=(f"both kept (identical values; the figure code may read {a})" if how == "exact" else
                                                           f"copy in {ta} imported with status duplicate (same number, other format); {b} ({tb}) is the single source")))
    for q, a, b in WITHIN_TABLE_SAME:
        va, vb = kv.get(a), kv.get(b)
        how = _fmt_equiv(va, vb) if va is not None and vb is not None else ""
        if not how:
            raise ValueError(f"duplicate audit: {a} / {b} ({q}) missing or disagree")
        rows.append(dict(quantity=q + " (twice in one module table)", key_a=a, table_a=kt[a], value_a=va, key_b=b, table_b=kt[b], value_b=vb,
                         agree=f"yes ({how})", resolution="both kept (owner's table; for the owner: one key per quantity)" if how != "exact" else "both kept (identical values, different definitions of the same threshold)"))
    # report-only (owner: agent C2, module 12): the three labelled TSOL18 estimates must each exist ONCE in the read table
    rd = D[D.key_table == "results/read_based/r2_key_numbers.tsv"]
    for q, pat in PENDING_OWNER_CHECKS:
        hit = rd[rd.name.str.contains(pat, regex=True)]
        vals = sorted(set(hit.value.astype(str)))
        rows.append(dict(quantity=q, key_a="; ".join(hit.name), table_a="results/read_based/r2_key_numbers.tsv",
                         value_a="; ".join(vals) or "MISSING", key_b="", table_b="", value_b="",
                         agree=("one key" if len(hit) == 1 else f"{len(hit)} keys, {len(vals)} value(s)"),
                         resolution="owner agent C2 (module 12): each labelled estimate ONCE with an exact definition (S-001 / S-002; ruling 10)" if len(hit) != 1 else "single key"))
    done = {r["key_a"] for r in rows}
    for old, (new, tab) in sorted(sup.items()):
        if old in done:
            continue
        rows.append(dict(quantity=f"superseded round-1 key ({tab} " + ("SUPERSEDED_BY_MODULE_KEY" if old in SUPERSEDED_BY_MODULE_KEY else "column supersedes") + ")", key_a=old, table_a="integrated (removed)",
                         value_a=own_removed.get(old, "(not produced in round 2)"), key_b=new, table_b=tab,
                         value_b="; ".join(kv.get(x.strip(), "MISSING") for x in new.split(";")),
                         agree="n/a (one removed)", resolution="round-1 integrated key removed; the module key is the single value"))
    return pd.DataFrame(rows)


STATUS_OVERRIDES = [  # (regex on key name, status, reason appended to the definition)
    (r"^oaf_(members_module09|class_module08)__tsol_wbps$", "legacy_rule",
     "superseded membership rule (module-09 profile rule / module-08 homology label); the canonical count is oaf_members__tsol_wbps"),
    # S3-10 (round 2): E-value-based host classes depend on the size of the reference database
    (r"^(genome_no_host_homologue|adhesome_host__.+|adhesome_strict_host__.+|oaf_no_host|oaf_moderate_with_host_hit|adhesome_peptide_sharing_beyond_null)$",
     "supplementary_sensitivity", "supplementary sensitivity; depends on database size; not for the main text (S3-10); the only host statement is adhesome_high_identity_full_length"),
    # S3-11 (round 2): strict cross-species values
    (r"^(adhesome_strict_uniform|adhesome_(xspecies_n_tsol|xspecies_rate_tsol|rate_range_taeniidae|rate_range_otherflat|log2_taeniid_vs_otherflat|log2_taeniid_vs_hosts|tsol_rank_taeniidae)__strict_uniform_xspecies)$",
     "supplement_only", "supplement only; topology by a hydrophobicity fallback calibrated on T. solium (S3-11); the main text uses the permissive, topology-independent layer"),
]


def apply_status_overrides(D):
    for pat, st, why in STATUS_OVERRIDES:
        m = D.name.str.match(pat)
        assert m.any(), f"status override matches no key: {pat}"
        D.loc[m, "status"] = st
        D.loc[m, "definition"] = D.loc[m, "definition"].astype(str) + f" [status {st}: {why}]"
    return D


# ---------------------------------------------------------------------------------------------------- old -> new
REMOVED = [  # (regex on the round-0 key, reason class, explanation)
    (r"^(adhesome_phyletic|adhesome_host|adhesome_strict_host|strict_class|permissive_class|strict_primary)__", "membership_r1",
     "category is empty under the round-1 membership (0 genes); keys are emitted for non-empty categories only"),
    (r"^consistency__recorded_", "schema", "round-0 status vocabulary replaced by the closed round-1 vocabulary (R3-30)"),
    (r"^adhesome_z_tsol__", "statistic_withdrawn", "standardised score of T. solium vs flatworms withdrawn (team scope/stats); replaced by adhesome_tsol_rank_taeniidae__*"),  # withdrawn statistic: listed as a removed key only
    (r"^oaf_cliffs_delta$", "statistic_withdrawn", "effect-size statistic of a 7 vs 5 comparison withdrawn; replaced by oaf_presence_pattern / oaf_call_stable"),  # withdrawn statistic: listed as a removed key only
    (r"^oaf_mwu_bh_q$", "statistic_withdrawn", "rank-test q value withdrawn (smallest attainable q 0.0505 with 20 families)"),  # withdrawn statistic: listed as a removed key only
    (r"^oaf_z_tsol$", "statistic_withdrawn", "standardised score withdrawn; replaced by oaf_tsol_rank_taeniidae"),  # withdrawn statistic: listed as a removed key only
    (r"^enrich_lineage__", "statistic_withdrawn", "21 enrichment tests withdrawn (R3-15); replaced by lineage_enrichment_prespecified_*"),
    (r"^adhesome_(log2_taeniid_vs_otherflat|log2_taeniid_vs_hosts|rate_range_taeniidae|rate_range_otherflat)__(strict|permissive)$", "schema",
     "renamed for R3-31: the definition is in the name (__strict_uniform_xspecies / __permissive_xspecies)"),
    (r"^ctype_lectin_(rate_range_taeniidae|mean_rate_hosts)$", "schema", "renamed for R3-31 (__permissive_xspecies)"),
    (r"^depleted_families_(strict|permissive)$", "statistic_withdrawn", "legacy-rule depletion lists replaced by the stability decision (depletion_statement__*)"),
    (r"^candidates_|^tier1_sensitivity__", "schema", "candidate tiers withdrawn as a finding (replaced by results/integrated/gene_models/family_member_table.tsv, WP-E)"),
    (r"^surface_egg_detected$|^genome_egg_detected_pct$|^oaf_egg_evidence$", "calibrated_expression", "TPM >= 1 egg flag / exon-RPM egg evidence retired; replaced by *_egg_rna_evidence* keys"),  # retired flag: listed as a removed key only
    (r"^tsol18_egg_exon_rpm$|^tsol18_egg_tpm$|^oaf_wbps_loci_egg_rpm_gt1_|^oaf_wbps_loci_cyst_only$", "calibrated_expression",
     "exon-RPM / TPM egg values are not evidence of egg expression; replaced by the spliced-fragment keys egg_tsol18_coding_plus_utr_unique_rep1/2 (results/expression/r2_egg_splice_key_numbers.tsv; selected gene model, S-006) and *_egg_rna_evidence__*"),
    (r"^oaf_members_high_conf__", "membership_r1", "round-0 confidence classes (bits over background) do not exist under the unit rule"),
    (r"^oaf_reconciliation__(OAF_member|oncA_like_FnIII|generic_FnIII|other)$|^oaf_reconciliation_all_three_agree$", "membership_r1",
     "round-0 canonical statuses replaced by the round-1 count classes (oaf_reconciliation__<count_class>, oaf_reconciliation_all_calls_agree)"),
    (r"^oaf_wbps_loci__", "schema", "round-0 subfamily labels removed by module 10; replaced by oaf_wbps_named_type_loci__*"),
    (r"^master_rows__oaf_", "schema", "round-0 master row types replaced (family_gene_not_in_adhesome, family_locus_without_gene_model)"),
    (r"^loci__n_loci_(adhesion_family_hc|adhesion_family_hc_novel|onco_family_hc)__", "schema",
     "counted loci by the inherited family label (6.3 % precision); replaced by the adhesome-set / domain-confirmed keys"),
    (r"^evidence__OAF_profile_reciprocal_test_module_10_only$", "membership_r1", "evidence label renamed with the round-1 rule (evidence__OAF_unit_rule_module_10_round_1_only)"),
    # round-1 locus keys retired by the round-2 join on the fixed rule (they never existed in round 0, so these patterns
    # document the retirement; the replacements are listed in workflow/11_integration/README.md "join_loci.py")
    (r"^loci__(n_loci_adhesome_set|n_loci_adhesome_set_novel|master_adhesome_genes_with_adhesome_set_locus)__|^loci_bit_rule__|"
     r"^loci_adhesome_set_crossasm_|^loci_novel_adhesome_set_te_filter_pass$", "locus_rule_r2",
     "production-rule adhesome set replaced by the fixed-rule domain_confirmed_set (loci__n_loci_domain_confirmed_set*, loci_sensitivity__*, loci_domain_confirmed_set_crossasm__*)"),
    (r"^locval_(family_label_precision|curated_oaf_label_fn3|curated_oaf_label_antigen_family|saturation_anchor_hsps_lost|te_filter_novel_hc_pass)$",
     "locus_rule_r2", "production-rule validation values replaced by the fixed-rule benchmark (locval_family_locus_precision, locval_library_vote_label_precision, locval_curated_oaf_*, locval_saturation__*, gated loci__* keys)"),
]
CHANGE_REASON = [  # (regex on key, reason class) for keys present in both versions
    (r"^curated_models_used$", "model_selection"),
    (r"activation", "activation_definition"),
    (r"egg", "calibrated_expression"),
    (r"^(oaf_|oncA_like|family_|adhesome|strict_|permissive_|evidence__|integrins|lectins|agpcr|fn3_|parasite_specific|master_rows|"
     r"curated_models|genes_expression|surface_|expanded_|lineage)", "membership_r1"),
    (r"^consistency", "schema"),
    (r"^loci__", "schema"),
]


def removed_and_changed(D):
    """(removed, changed) old -> new tables against the frozen round-0 key table, in memory (written by main())."""
    old = pd.read_csv(frozen(intlib.R0_KEYS), sep="\t", dtype=str, keep_default_na=False)
    new = D.assign(value=D.value.astype(str)).set_index("name")
    rows = []
    for r in old.itertuples():
        if r.name in new.index:
            continue
        hit = next(((c, e) for p, c, e in REMOVED if re.search(p, r.name)), ("schema", "key no longer produced"))
        rows.append(dict(name=r.name, old_value=r.value, old_definition=r.definition, reason_class=hit[0], reason=hit[1]))
    removed = pd.DataFrame(rows).sort_values("name")
    ch = []
    for r in old.itertuples():
        if r.name not in new.index:
            continue
        nv = str(new.value[r.name])
        if nv == r.value:
            continue
        cls = next((c for p, c in CHANGE_REASON if re.search(p, r.name)), "schema")
        if r.name == "consistency_items":
            note = ("R3-30: the round-0 value counted rows incl. per-species sub-rows (like for like: "
                    "consistency_items_round0_distinct -> consistency_items, consistency_rows_round0 -> consistency_rows); issues re-audited")
        elif r.name.startswith("consistency"):
            note = "R3-30: counted over distinct issue ids; issues re-audited"
        elif cls == "model_selection":
            note = "WP-E evidence-graded model selection replaced the round-0 rule 'a curated model replaces a WBPS19 model labelled wrong'"
        elif cls == "activation_definition":
            note = "fixed activation definition (6 successive-phase contrasts, |LFC| > 1 test, one BH) replaced the 5 hard-coded contrasts"
        elif r.name.startswith("oncA_like__"):
            note = "unit-level family rule; genes with both unit types are now the class OAF_oncA_mixed, so oncA-like-only excludes them"
        elif r.name.startswith("loci__"):
            note = ("locus join on the fixed round-2 rule (results/loci_next); assemblies or statements still waiting for "
                    "phase B read pending_phase_B")
        elif cls == "membership_r1":
            note = "final round-1 membership (unit rule) and canonical rebuild"
        else:
            note = ""
        ch.append(dict(name=r.name, old_value=r.value, new_value=nv, reason_class=cls, note=note,
                       new_definition=new.definition[r.name]))
    return removed, pd.DataFrame(ch).sort_values("name")



# ---------------------------------------------------------------------------------------------------- round 1 -> round 2
R1_KEYS = REPO / "workflow/11_integration/frozen_round1/key_numbers.db8a989.tsv"   # committed table of db8a989 (sha256)


def frozen_round1():
    """the committed round-1 key table (git show db8a989:results/integrated/key_numbers.tsv), sha256-checked."""
    want = dict(ln.split()[::-1] for ln in (R1_KEYS.parent / "SHA256SUMS").read_text().splitlines() if ln.strip())
    got = hashlib.sha256(R1_KEYS.read_bytes()).hexdigest()
    if want.get(R1_KEYS.name) != got:
        raise ValueError(f"{R1_KEYS}: sha256 {got} != SHA256SUMS")
    return R1_KEYS


RENAMED_R2 = {  # round-1 name -> round-2 name (reason)
    "lineage_enrichment_prespecified_counts": ("lineage_comparison_review_counts", "S3-17: never 'pre-specified'; one comparison defined in response to review"),
    "lineage_enrichment_prespecified_or": ("lineage_comparison_review_or", "S3-17"),
    "lineage_enrichment_secondary_keep_oncA_counts": ("lineage_comparison_review_keep_oncA_counts", "S3-17: labelled descriptive row"),
    "lineage_enrichment_secondary_keep_oncA_or": ("lineage_comparison_review_keep_oncA_or", "S3-17: labelled descriptive row"),
    "xspecies_oaf_oncosphere_enriched__egra": ("xspecies_oaf_expressed_activated_oncosphere__egra", "S3-18: 'expressed in activated oncospheres', never 'enriched' for E. granulosus"),
    "wpe_restored_l060_gene": ("wpe_l060_hybrid_gene", "W15: no 'restored' model label"),
    "wpe_restored_l060_length_round0_aa": ("wpe_l060_hybrid_length_round0_aa", "W15"),
    "wpe_restored_l060_length_selected_aa": ("wpe_l060_hybrid_length_selected_aa", "W15"),
    "wpe_restored_l060_prediction_round0": ("wpe_l060_hybrid_prediction_round0", "W15"),
    "wpe_restored_l060_prediction_selected": ("wpe_l060_hybrid_prediction_selected", "W15"),
    "wpe_restored_l060_family_class_unchanged": ("wpe_l060_hybrid_family_class_unchanged", "W15"),
    "wpe_restored_l060_model_evidence": ("wpe_l060_hybrid_model_evidence", "W15"),
    "wpe_restored_l060_restored_intron_fragments": ("wpe_l060_hybrid_final_intron_fragments", "W15"),
    "wpe_restored_l060_est_support": ("wpe_l060_hybrid_est_support", "W15"),
    "wpe_restored_l060_restored_intron_egg_libraries": ("wpe_l060_hybrid_final_intron_egg_libraries", "W15"),
    "wpe_restored_l060_restored_intron_non_egg": ("wpe_l060_hybrid_final_intron_non_egg", "W15"),
    "wpe_restored_l084_gene": ("wpe_l084_gene", "W15; TsM_000120000 is a proven 3' fragment in round 2 (no SP / GPI call)"),
}
RETIRED_R2 = [  # (regex on the round-1 key, reason_class, reason) for keys of db8a989 that round 2 no longer produces
    (r"^readcn_(tsol18_unit|tsol18_cds|tsol16_contig|tso31)$", "superseded_by_module_key",
     "round-1 five-library median (range) of a depth ratio, ranges ending at the GA IIx value; replaced by the joint estimates of results/read_based/r2_key_numbers.tsv (ruling 10)"),
    (r"_compatible_N_all_libraries$", "withdrawn", "integer copy numbers ('compatible N'): no single integer is reported (ruling 10)"),
    (r"^readcn_oaf_round0_list__", "withdrawn", "round-0 locus list of the read team (C36); the dosage groups are all_OAF_88 / oncA_like_38 / tier_* of the read table"),
    (r"^readcn_family_dosage__", "superseded_by_module_key", "round-0 dosage groups; repointed to r2read_dosage__* (results/read_based/r2_key_numbers.tsv, `supersedes`)"),
    (r"^readcn_(gene_frac_ge1_5__.+|genome_frac_ge1_5|read_implied_genome_mb|large_orthogroup_min_tsol_genes)$", "superseded_by_module_key",
     "round-1 read keys; replaced by r2read_prop_ge1_5__* / r2read_frac_assembly_ge1_5_five / r2read_depth_implied_genome_five (`supersedes`)"),
    (r"^read_h69y_noninterpretable_library$", "superseded_by_module_key", "pileup reads (0 of 15); canonical fragment count 0/13 = r2read_var_H69Y__SRR644531__alt_over_total (REPORT_C)"),
    (r"^read_l013_deletion_bp_report$", "withdrawn", "parsed from the prose of a round-1 note (S3-05); no table exists; the table value is read_l013_zero_coverage_block_bp"),
    (r"^(library_|integrin_pfam_)", "withdrawn", "parsed from markdown prose (S3-05): integrin_pfam_* have no table and are dropped; library_* are read from the JSON records (same values)"),
    (r"^unit_rule_predicted_recall(_18K)?__", "withdrawn", "round-1 point value without its interval ('0.051'); the recall is quoted only as unit_rule_predicted_recall_pct__* with its bootstrap interval"),
    (r"^withdrawn_r0__", "withdrawn", "round-0 value of a claim withdrawn in round 1 (candidate tiers, egg-detected flag, 5-contrast activation rule, circular enrichment test, ...); the round-0 values remain in key_numbers_removed_round0.tsv / key_numbers_changes_round0.tsv"),
    (r"^wpe_old_tier1_", "withdrawn", "fate of the withdrawn round-0 Tier 1: no candidate-tier key is reported"),
    (r"^parasite_specific_tier1", "withdrawn", "S3-10: 'Tier 1' list built on the E-value host class (depends on database size); not reported"),
    (r"^(isolate_snv_|oaf_wbps_assessable_)", "withdrawn", "status withdrawn in round 1 (assembly SNVs; round-0 model labels); removed in round 2"),
    (r"^egg_specific_interim_strict_lenient$|^screen_og_repeatmasked_tsol_egg_interim_tier$", "withdrawn", "interim TPM egg rule (withdrawn as egg evidence)"),
    (r"^oaf_dcan_", "superseded_by_module_key", "same quantity as module 17's dcan_* keys (results/conservation/r2_key_numbers.tsv, S1-23); integrated duplicate removed"),
    (r"^wpe_restored_l084_", "withdrawn", "W15 'restored' + round 2: TsM_000120000 is a proven 3' fragment (no signal-peptide / GPI / topology value); L084 described by the gene-model keys"),
    (r"^synteny_groups_(OAF_in_ge2_genera_positional|placed)$", "superseded_by_module_key", "same name and value in results/antigen_family/r2_key_numbers.tsv: integrated duplicate dropped"),
    (r"^(loci__|loci_|locval_)", "locus_rule_r2", "locus join on the fixed round-2 rule (results/loci_next; A1): renamed / retired production-rule key (README 'join_loci.py')"),
]
CHANGE_REASON_R2 = [  # (regex on key, reason_class, reason) for keys whose value changed against db8a989
    (r"^(loci__|loci_|locval_)", "locus_rule_r2", "locus join on the fixed round-2 rule (results/loci_next); phase-B assemblies pending_phase_B"),
    (r"^synteny_", "round2_result", "S1-28: genera counted over rows with positional evidence"),
    (r"^(oaf_class_module08|oaf_reconciliation)", "module08_switch", "module 08 takes the OAF label from the frozen membership (WP2-D)"),
    (r"^(wpe_|curated_models_used|genes_expression_unreliable)", "round2_result", "round-2 gene models (plug-in e17: 7 units carry the round-2 model; fragments / unresolved models without a protein call)"),
    (r"^(adhesome_host|adhesome_strict_host|genome_no_host|oaf_no_host|oaf_moderate_with_host_hit|adhesome_peptide_sharing)", "round2_result", "S3-10: status supplementary_sensitivity"),
    (r"strict_uniform", "round2_result", "S3-11: status supplement_only"),
    (r"^tsol_(18K|16K)_loci_per_assembly$", "round2_result", "status withdrawn -> ok: assembled loci per assembly (collapsed; not a copy number)"),
    (r"^(label_TSO45_4B|wpe_label_TSO45)", "round2_result", "module-10 relabel of TSO45-4B cells (agent B)"),
    (r"^library_", "round2_result", "S3-05: read from manifests/library_*_stats.json instead of the prose of library_summary.md (status from_report_text -> ok; same values)"),
    (r"^(summary_|numbers_lint|response_|review_points|consistency)", "round2_result", "integration bookkeeping (claims, allow-list, response table, consistency audit) of round 2"),
    (r"egg_rna_evidence__|_egg_spliced_fragments$|integrity_pass_egg_evidence__", "round2_result",
     "S-006 (final integration, agent D): family egg RNA class / spliced-fragment count on the SELECTED gene model (coding + UTR introns), no longer on the WBPS19 introns; class counts are distinct genes (gene_group_id)"),
    (r"(egg|activation)", "round2_result", "module-06 / module-14 tables of round 2 (fragment rule; calibrated egg evidence)"),
    (r"", "round2_result", "value recomputed from the round-2 state of its source table (source_file)"),
]


def old_new_round1(D, base, sup, same_name):
    """(removed, changed) against the committed round-1 table of db8a989, both with reasons. removed: every db8a989
    key that is no longer a key (renamed keys with replaced_by); changed: value changes of kept keys, plus renamed keys."""
    new = D.assign(value=D.value.astype(str)).set_index("name")
    rm, ch = [], []
    for r in base.itertuples():
        if r.name in new.index:
            if str(new.value[r.name]) != r.value or new.status[r.name] != r.status:
                cls, why = next((c, w) for p_, c, w in CHANGE_REASON_R2 if re.search(p_, r.name))
                ch.append(dict(name=r.name, old_name=r.name, old_value=r.value, new_value=new.value[r.name], old_status=r.status,
                               new_status=new.status[r.name], change="value_changed" if str(new.value[r.name]) != r.value else "status_changed",
                               reason_class=cls, reason=why, key_table=new.key_table[r.name]))
            continue
        if r.name in RENAMED_R2:
            nn, why = RENAMED_R2[r.name]
            assert nn in new.index, f"renamed key {r.name} -> {nn} missing"
            rm.append(dict(name=r.name, old_value=r.value, old_status=r.status, reason_class="renamed", reason=why, replaced_by=nn))
            ch.append(dict(name=nn, old_name=r.name, old_value=r.value, new_value=new.value[nn], old_status=r.status,
                           new_status=new.status[nn], change="renamed", reason_class="renamed", reason=why, key_table=new.key_table[nn]))
            continue
        if r.name in sup:
            k_, tab = sup[r.name]
            rm.append(dict(name=r.name, old_value=r.value, old_status=r.status, reason_class="superseded_by_module_key",
                           reason=f"superseded by {k_} ({tab}, " + ("declared in SUPERSEDED_BY_MODULE_KEY of 08_key_numbers.py: same quantity, now counted on the selected gene model (S-006)" if r.name in SUPERSEDED_BY_MODULE_KEY else "column supersedes") + ")", replaced_by=k_))
            continue
        if r.name in same_name:
            rm.append(dict(name=r.name, old_value=r.value, old_status=r.status, reason_class="superseded_by_module_key",
                           reason="same name and value in a module key table: integrated duplicate dropped; the module row is the key now", replaced_by=r.name))
            continue
        hit = next(((c, w) for p_, c, w in RETIRED_R2 if re.search(p_, r.name)), None)
        if hit is None:
            hit = ("round2_result", "data-driven key of a category that no longer occurs in the round-2 tables") if "__" in r.name else \
                  ("unexplained", "key no longer produced")
        rm.append(dict(name=r.name, old_value=r.value, old_status=r.status, reason_class=hit[0], reason=hit[1], replaced_by=""))
    bad = [x["name"] for x in rm if x["reason_class"] == "unexplained"]
    if bad:
        raise ValueError(f"keys of db8a989 removed without a documented reason (RETIRED_R2): {bad}")
    cols_rm = ["name", "old_value", "old_status", "reason_class", "reason", "replaced_by"]
    cols_ch = ["name", "old_name", "old_value", "new_value", "old_status", "new_status", "change", "reason_class", "reason", "key_table"]
    return (pd.DataFrame(rm, columns=cols_rm).sort_values("name"), pd.DataFrame(ch, columns=cols_ch).sort_values(["change", "name"]))


RETIRED_NAME = r"restored|prespecified|_compatible_N|^withdrawn_r0__|tier1|^candidates_|egg_detected|5contrast"
RETIRED_TEXT = [  # retired / withdrawn wording that module 11's own keys must not carry
                r"pre-specified", r"\bbest N\b", r"\brestored\b", r"copies, not alleles", r"tandem array of five",
                r"zero false positives", r"in every isolate", r"egg_detected"]   # retired / withdrawn wording


def check_retired(own):
    """module 11's own keys: no retired name, no retired wording in value / definition, no bare recall '0.051'."""
    bad = own.name[own.name.str.contains(RETIRED_NAME, case=False, regex=True)].tolist()
    for pat in RETIRED_TEXT:
        m = own.value.astype(str).str.contains(pat, regex=True) | own.definition.astype(str).str.contains(pat, regex=True)
        bad += [f"{n} ({pat})" for n in own.name[m]]
    bad += own.name[own.value.astype(str).str.strip().isin(["0.051"])].tolist()
    gm = own[own.name.str.contains("TsM_000120000|l084", regex=True) | own.value.astype(str).str.contains("TsM_000120000")]
    bad += [f"{n} (SP/GPI value for TsM_000120000)" for n, v in zip(gm.name, gm.value.astype(str))
            if re.search(r"signal peptide|GPI|secreted", v) and "not_called" not in v]
    if bad:
        raise ValueError(f"retired key names / wording in module-11 keys: {bad}")


if __name__ == "__main__":
    main()
