"""Shared paths and helpers for workflow/11_integration (integration of modules 01-10).

Every script in this directory reads other modules' outputs read-only and writes only to
results/integrated/, manifests/integration_* and (crosswalk fix) data/proteomes/*.validated.tsv.
Output-root override (S3-01): with ADHESOME_INTEGRATED_OUT=DIR every one of those writes goes into DIR (layout and
gene-model location in outroot.py); OUT / WORK / MAN_OUT / CROSSWALK_VALID / GENEMODELS below follow it.
"""
from __future__ import annotations

import ast
import gzip
import hashlib
import json
import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
import outroot  # noqa: E402

REPO = Path(__file__).resolve().parents[2]
OUT = outroot.integrated_dir()                      # results/integrated/ (or the override directory)
WORK = OUT / "work"
MAN = REPO / "manifests"                            # INPUT manifests (read-only)
MAN_OUT = outroot.path("manifests/integration_outputs.tsv").parent   # manifests/integration_{outputs,versions}.tsv
OUT.mkdir(parents=True, exist_ok=True)
WORK.mkdir(parents=True, exist_ok=True)
if outroot.active():                                # DIR/_outside/{manifests,reviews/round1,data/proteomes}/
    for _rel in outroot.OUTSIDE_OUTPUTS:
        outroot.path(_rel).parent.mkdir(parents=True, exist_ok=True)

# ---- module outputs (read-only)
ADH = REPO / "results" / "adhesome"
ADHW = REPO / "data" / "interpro" / "adhesome_work"
ORTH = REPO / "results" / "orthology"
AF = REPO / "results" / "antigen_family"
EXPR = REPO / "results" / "expression"
DOM = REPO / "results" / "domains"
PROT = REPO / "data" / "proteomes"
TOPO = REPO / "data" / "topology"
CONFIG = REPO / "config" / "adhesion_families.tsv"
AF_R0 = REPO / "data" / "antigen_family" / "round0_snapshot" / "results_antigen_family"
READS = REPO / "results" / "read_based"
HOSTIF = REPO / "results" / "host_interface"
XSP = REPO / "results" / "xspecies_expression"
LOCV = REPO / "results" / "loci_validation"        # round-1 locus validation (tracked; canonical path, read-only here)
LOCR = REPO / "results" / "loci"
LOCN = REPO / "results" / "loci_next"               # fixed round-2 locus rule (join_loci.py reads ONLY this for loci)
SEARCHVAL = REPO / "data" / "search_validation"      # validation team's per-locus tables (read-only here)
# data/loci (production E-value rule, written by the running search driver) is NOT read by module 11 any more
GENEMODELS = outroot.gene_models_dir()             # WP-E (gene-model agent; stage 11a); not written by this module
CROSSWALK_ORIG = PROT / "tsol_gb__tsol_wbps.crosswalk.tsv"
CROSSWALK_VALID = outroot.path("data/proteomes/tsol_gb__tsol_wbps.crosswalk.validated.tsv")   # written by step 01
WBPS_GFF = REPO / "data/annotation/raw/wbps/taenia_solium.PRJNA170813/taenia_solium.PRJNA170813.WBPS19.annotations.gff3.gz"
WBPS_GENOME = REPO / "data/genomes/raw/wbps/taenia_solium.PRJNA170813.WBPS19.genomic.fa.gz"
GB_GFF = REPO / "data/annotation/raw/ncbi/GCA_001870725.1/GCA_001870725.1_MEX_genome_complete.1-6-13_genomic.gff.gz"
GB_CDS = REPO / "data/annotation/raw/ncbi/GCA_001870725.1/GCA_001870725.1_MEX_genome_complete.1-6-13_cds_from_genomic.fna.gz"

TAGS = "tsol_wbps tsol_gb tsag tasi tmul htae emul egra hmic mcor sman smed mlig hsap sscr".split()
TAEN = "tsol_wbps tsag tasi tmul htae emul egra".split()
OTHERFLAT = "hmic mcor sman smed mlig".split()
FLAT = TAEN + OTHERFLAT
HOSTS = ["hsap", "sscr"]
SPECIES_NAME = {"tsol_wbps": "T. solium (WBPS)", "tsol_gb": "T. solium (GenBank annot.)", "tsag": "T. saginata",
                "tasi": "T. asiatica", "tmul": "T. multiceps", "htae": "H. taeniaeformis",
                "emul": "E. multilocularis", "egra": "E. granulosus", "hmic": "H. microstoma",
                "mcor": "M. corti", "sman": "S. mansoni", "smed": "S. mediterranea", "mlig": "M. lignano",
                "hsap": "H. sapiens", "sscr": "S. scrofa"}

NAMED_ANTIGENS = {"TsM_000390400": "TSOL18", "TsM_000130200": "TSOL16A", "TsM_000203200": "Tso31a",
                  "TsM_001089500": "TSO45-4-type two-FnIII product (contig-edge model)", "TsM_001089600": "TSO45-like (contig_01377)",
                  "TsM_000794200": "TSO45-like (probable pseudogene)"}

LINEAGE = ["Tsolium_specific", "Taenia_specific", "taeniid_specific", "cestode_specific"]
HOSTCLS = ["no_detectable_host_homologue", "remote_domain_level", "moderate", "high_identity_full_length"]


def tsv(path, **kw):
    kw.setdefault("sep", "\t")
    return pd.read_csv(path, **kw)


def write_tsv(df, path, **kw):
    path = Path(path)
    tmp = path.with_suffix(path.suffix + ".tmp")
    df.to_csv(tmp, sep="\t", index=False, **kw)
    tmp.replace(path)
    return path


def read_fasta(path):
    op = gzip.open if str(path).endswith(".gz") else open
    name, seq = None, []
    with op(path, "rt") as fh:
        for line in fh:
            line = line.rstrip("\n")
            if line.startswith(">"):
                if name is not None:
                    yield name, "".join(seq)
                name, seq = line[1:].split()[0], []
            else:
                seq.append(line.strip())
    if name is not None:
        yield name, "".join(seq)


def proteome(tag):
    """gene_id -> protein sequence for the one-protein-per-gene set (headers tag|gene|protein)."""
    return {n.split("|")[1]: s for n, s in read_fasta(PROT / f"{tag}.longest_isoform.faa")}


def proteome_seqids(tag):
    return {n.split("|")[1]: n for n, _ in read_fasta(PROT / f"{tag}.longest_isoform.faa")}


def gff_genes(path, idkey="ID", locus_tag=False):
    """gene_id -> (contig, start, end, strand). WBPS ids 'gene:TsM_..'; GenBank uses locus_tag."""
    out = {}
    with gzip.open(path, "rt") as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 9 or f[2] != "gene":
                continue
            if locus_tag:
                m = re.search(r"locus_tag=([^;]+)", f[8])
            else:
                m = re.search(r"ID=(?:gene:|gene-)?([^;]+)", f[8])
            if m:
                out[m.group(1)] = (f[0], int(f[3]), int(f[4]), f[6])
    return out


def wbps_cds_blocks():
    """WBPS gene -> list of (contig, start, end, strand) CDS blocks (union over its transcripts)."""
    tx2gene, blocks = {}, {}
    with gzip.open(WBPS_GFF, "rt") as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 9:
                continue
            if f[2] in ("mRNA", "transcript", "nontranslating_transcript"):
                tid = re.search(r"ID=(?:transcript:)?([^;]+)", f[8]).group(1)
                par = re.search(r"Parent=(?:gene:)?([^;]+)", f[8]).group(1)
                tx2gene[tid] = par
            elif f[2] == "CDS":
                par = re.search(r"Parent=(?:transcript:)?([^;]+)", f[8]).group(1)
                blocks.setdefault(par, []).append((f[0], int(f[3]), int(f[4]), f[6]))
    out = {}
    for tid, bl in blocks.items():
        g = tx2gene.get(tid, tid)
        out.setdefault(g, set()).update(bl)
    return {g: sorted(b) for g, b in out.items()}


# ---- module-08 rules, imported verbatim (AST) so that re-classification uses identical code
_M08_FUNCS = ("tm_segments", "kd_segments", "topo", "surf", "arch_class")
_M08_CONSTS = ("HIGH", "PROMISCUOUS", "CATALYTIC", "INTRACELLULAR", "RECEPTOR_SIG", "STRICT_CLASSES", "KD")


def load_module08_rules():
    src = (REPO / "workflow/08_adhesome/40_topology_classify.py").read_text()
    tree = ast.parse(src)
    keep = []
    for node in tree.body:
        if isinstance(node, ast.FunctionDef) and node.name in _M08_FUNCS:
            keep.append(node)
        elif isinstance(node, ast.Assign) and any(isinstance(t, ast.Name) and t.id in _M08_CONSTS
                                                   for t in node.targets):
            keep.append(node)
    mod = ast.Module(body=keep, type_ignores=[])
    ns = {"re": re}
    exec(compile(mod, "workflow/08_adhesome/40_topology_classify.py[rules]", "exec"), ns)
    missing = [n for n in _M08_FUNCS + _M08_CONSTS if n not in ns]
    if missing:
        raise RuntimeError(f"module-08 rules not found: {missing}")
    return ns


def families_config():
    f = tsv(CONFIG, dtype=str).fillna("")
    f["precedence"] = f.precedence.astype(int)
    return f


def parse_segments(s):
    """'12-34H;56-78h' -> [(12,34,'H'),(56,78,'h')]"""
    out = []
    if not isinstance(s, str) or not s:
        return out
    for x in s.split(";"):
        m = re.match(r"(\d+)-(\d+)(.)", x)
        if m:
            out.append((int(m.group(1)), int(m.group(2)), m.group(3)))
    return out


def save_json(obj, path):
    Path(path).write_text(json.dumps(obj, indent=1, default=str))


# =====================================================================================================================
# Round 1 (revision): declared upstream inputs, the family counting rule, consistency-count helpers, the WP-E plug-in
# =====================================================================================================================
# Every upstream table a step reads is declared here with the columns it uses. `read_input()` checks the header first
# and fails with the file and the missing column names; tests/test_schema.py checks every entry against the files on
# disk, so the next upstream schema change fails loudly instead of silently.
INPUTS = {
    # module 10 (antigen family), final round-1 membership
    # frozen membership (S3-04): the module-10 union table, frozen with count_class / in_* columns; read only after
    # the loader has verified config/frozen/SHA256SUMS (load_family_union)
    "family_union": (REPO / "config" / "frozen" / "family_membership.tsv",
                     ["gene_id", "tag", "species", "protein", "length", "family_class", "family_class_incl_same_species",
                      "call_depends_on_same_species_exclusion", "architecture", "canonical_small_antigen", "unit_order",
                      "n_units", "n_OAF_units", "n_oncA_like_units", "n_generic_units", "units", "integrity_flags",
                      "old_class", "old_confidence", "nearest_named_type", "named_type_call"]),
    "family_counts_r1": (AF / "family_counts_by_species_r1.tsv",
                         ["tag", "species", "genes_in_proteome", "round0_OAF_members", "round0_oncA_like",
                          "final_OAF_member", "final_oncA_like", "final_OAF_oncA_mixed",
                          "final_family_associated_noFnIII", "OAF_genes_total", "OAF_canonical_small_antigen",
                          "oncA_like_genes_total", "final_union_OAF_oncA"]),
    "extra_species_counts": (AF / "extra_species_family_counts.tsv",
                             ["tag", "species", "family_order", "level", "assembly_or_annotation",
                              "genes_or_loci_searched", "OAF_total", "OAF_canonical_small_antigen", "OAF_oncA_mixed",
                              "oncA_like_total", "family_associated_noFnIII"]),
    "family_copy_number": (AF / "family_copy_number.tsv",
                           ["species", "assembly_tag", "group", "annotation_genes", "genome_loci_total",
                            "genome_loci_complete", "genome_orf_only_fragments"]),
    "locus_membership": (AF / "locus_membership_r1.tsv",
                         ["locus", "tag", "source", "contig", "start", "end", "strand", "old_class", "family_class",
                          "architecture", "canonical_small_antigen", "unit_order", "integrity_flags", "named_type_call"]),
    "locus_membership_supp": (AF / "locus_membership_r1_supplement.tsv",
                              ["locus", "tag", "source", "contig", "start", "end", "strand", "members", "family_class",
                               "architecture", "canonical_small_antigen", "unit_order", "integrity_flags"]),
    "gb_concordance": (AF / "membership_wbps_gb_concordance.tsv",
                       ["tsol_gb_gene", "tsol_wbps_gene", "relation", "class_gb", "class_wbps", "concordant"]),
    "members_without_locus": (AF / "members_without_locus.tsv",
                              ["gene_id", "assembly", "family_class", "has_locus", "reason", "supplementary_locus",
                               "overlapping_loci"]),
    "membership_old_vs_new": (AF / "membership_old_vs_new.tsv", ["tag", "gene_id", "old_class", "family_class", "reason"]),
    "type18_16_copies": (AF / "type18_type16_copies_by_species.tsv",
                         ["assembly_tag", "species", "type", "n_annotated_genes_final", "n_genome_loci",
                          "n_genome_loci_complete", "n_contigs", "largest_array_n_loci", "contig_lengths"]),
    "type18_16_arrays": (AF / "type18_type16_array_structure.tsv",
                         ["assembly_tag", "type", "contig", "n_loci", "strands", "n_gap_runs", "gap_runs",
                          "longest_inverted_self_hit"]),
    "detection_limit": (AF / "detection_limit.tsv",
                        ["rule", "source", "type", "n", "recall", "subs_per_site_at_recall90", "subs_per_site_at_recall50",
                         "identity_at_recall90", "identity_at_recall50", "split", "expected_subs_per_site",
                         "expected_interval", "predicted_recall_interval", "n_detected"]),
    "fn3_discreteness": (AF / "fn3_group_discreteness.tsv", ["group", "L_G_bits", "n_taeniid", "n_nontaeniid_cestode",
                                                             "n_noncestode"]),
    "absence_statement": (AF / "absence_statement_by_species.tsv",
                          ["tag", "species", "family_order", "n_OAF_genes", "n_OAF_loci", "detection_limit_frozen_rule",
                           "expected_orthologue_distance", "predicted_recall_frozen_rule", "contamination_note"]),
    "phylo_stability": (AF / "phylogeny_r1_clade_stability.tsv",
                        ["clade_kind", "clade", "n_runs", "n_runs_recovered", "stable", "verdict", "min_ufb"]),
    # round-2 key table of module 10 (WP2-A: held-out specificity S1-09, recall statement S1-10 / S3-15)
    "af_r2_keys": (AF / "r2_key_numbers.tsv", ["name", "value", "definition", "source_file"]),
    # round-2 positional synteny count (WP2-A, S1-28): genera counted only over rows with positional evidence
    "synteny_positional_r2": (AF / "r2_synteny_groups_positional.tsv",
                              ["synteny_group", "genera_positional_OAF", "n_genera_positional_OAF"]),
    "synteny_groups": (AF / "synteny_groups.tsv", ["synteny_group", "tag", "evidence_strength", "genera_with_OAF",
                                                   "genera_with_oncA_like", "n_loci"]),
    "family_loci_r0": (AF / "family_loci.tsv",
                       ["assembly_tag", "locus", "source", "contig", "start", "end", "strand", "existing_model",
                        "existing_model_class", "model_tier", "completeness", "pseudogene_flag", "protein_length",
                        "protein", "sp_consensus", "fnIII_domains_OAF", "nglyc_sequons", "subfamily",
                        "family_class_r1", "in_final_OAF_set", "in_final_oncA_like_set"]),
    "profile_r1": (AF / "profile_specificity.tsv", ["tag", "gene_id", "family_class", "architecture", "units"]),
    "m08_tsol": (ADH / "tsol_adhesome_genes.tsv", ["gene_id", "families", "family_evidence", "architecture_class",
                                                   "in_strict", "in_strict_uniform", "architecture",
                                                   "adjacent_same_family_genes", "uniform_pipeline", "sp_deepsig",
                                                   "sp_tmbed", "surface_candidate", "onco_best_control",
                                                   "onco_full_evalue"]),
    "m09_antigen_check": (ORTH / "antigen_family_check.tsv", ["gene_id", "family_member", "phmmer_best_dom_score",
                                                              "familyHMM_best_dom_score", "hog_N0"]),
    "r0_profile": (AF_R0 / "profile_specificity.tsv", ["tag", "protein", "category", "core_minus_background_bits"]),
    # module 06 (expression), calibrated
    "egg_evidence": (EXPR / "egg_evidence_genes.tsv",
                     ["gene_id", "egg_rna_evidence", "egg_evidence_class", "spliced_frag_unique_rep1",
                      "spliced_frag_unique_rep2", "salmon_tpm_rep1", "salmon_tpm_rep2", "contamination_flag"]),
    "egg_class_defs": (EXPR / "egg_evidence_class_definitions.tsv", ["egg_evidence_class", "label", "recommended_use"]),
    "egg_rna_defs": (EXPR / "egg_rna_evidence_definitions.tsv", ["egg_rna_evidence", "rule", "recommended_use", "n_genes"]),
    "activation": (EXPR / "activation_response.tsv",
                   ["gene_id", "activation_tested_contrasts", "activation_responsive", "activation_direction",
                    "activation_up_contrasts", "activation_down_contrasts", "activation_min_padj_union",
                    "taurocholate_responsive", "taurocholate_direction"]),
    "stage_summary": (EXPR / "gene_stage_summary.tsv",
                      ["gene_id", "mean_TPM__egg", "mean_TPM__cyst_noncultured", "mean_TPM__cyst_activated_6h_nonevaginated",
                       "mean_TPM__cyst_evaginated_24-48h", "mean_TPM__cyst_evaginated_120h",
                       "mean_TPM__vesicular_cyst_bladderwall", "mean_TPM__scolex", "mean_TPM__racemose_cyst_bladderwall",
                       "mean_TPM__cyst_noncultured_china", "max_stage_group_CROSS_STUDY", "max_mean_TPM"]),
    "de_results": (EXPR / "de_results.tsv", ["contrast", "gene", "log2FC", "padj_lfc1"]),
    "salmon_collapsed": (EXPR / "salmon_collapsed_identical_genes.tsv", ["retained_gene_id", "collapsed_identical_gene_id"]),
    # module 08 (adhesome), round-1 replacements
    "call_stability": (ADH / "call_stability.tsv", ["family_id", "definition", "call_stable", "n_pass", "n_conditions"]),
    "depletion_decision": (ADH / "depletion_statements_decision.tsv",
                           ["family_id", "label", "statement_status", "polarity", "neodermata_wide"]),
    "flatworm_core": (ADH / "flatworm_core_completeness.tsv",
                      ["species_tag", "core_definition", "n_core", "frac_complete_SD", "busco_C"]),
    "species_policy": (REPO / "workflow/08_adhesome/species_policy.tsv", ["tag", "group", "taeniidae_vs_other_flatworms",
                                                                          "parasitic_vs_freeliving", "count_unit"]),
    "membership_changes_m08": (ADH / "membership_changes.tsv", ["species_tag", "gene_id", "change"]),
    # module 09 (orthology)
    "enrich_prespecified": (ORTH / "adhesion_enrichment_prespecified.tsv",
                            ["row_id", "role", "comparison", "test_with", "test_without", "bg_with", "bg_without",
                             "odds_ratio_conditional_mle", "or_ci95_lo", "or_ci95_hi"]),
    "screen_focal_summary": (ORTH / "taeniid_expansion_screen_focal_summary.tsv",
                             ["membership", "focal_family", "level", "unit", "rank_all_a", "rank_all_b",
                              "rank_secretory_majority_a"]),
    "screen_units": (ORTH / "taeniid_expansion_screen_units.tsv",
                     ["level", "unit", "root_ogs", "n_tsol_wbps", "total_taeniid", "taeniid_restricted_multicopy_og",
                      "taeniid_restricted_multicopy"]),
    "restricted_secretory": (ORTH / "taeniid_restricted_secretory_families.tsv",
                             ["level", "unit", "selection", "screen_class", "n_tsol_wbps", "total_taeniid", "root_ogs",
                              "assessment"]),
    "tsol_orthology": (ORTH / "tsol_gene_orthology.tsv", ["gene_id", "og", "hog_N0", "phyletic_class",
                                                         "phyletic_class_robust"]),
    # module 12 (reads)
    "readcn": (READS / "copy_number_cross_library.tsv",
               ["target_id", "class", "named_antigen", "parent", "feature_type", "contig", "start0", "end", "call",
                "median_5", "min_5", "max_5", "single_copy_in_all", "ge1.5_in_all_five", "discordant_between_libraries"]),
    "read_variants": (READS / "variants_family_loci.tsv",
                      ["contig", "pos", "run", "platform", "class", "site_fixed_mex_vs_peru", "consequence"]),
    "isolate_genotypes": (READS / "isolate_genotypes.tsv", ["locus", "kind", "named_antigen", "run", "origin",
                                                            "n_fixed_alt", "copy_call"]),
    "sample_identity": (READS / "sample_identity.tsv", ["test", "comparison", "metric", "value", "note"]),
    "collapsed_summary": (READS / "collapsed_summary.tsv",
                          ["sample_id", "genotype_group", "frac_assembly_ge1.5", "noise_floor_frac_busco_windows_ge1.5",
                           "read_implied_nuclear_Mb_gc"]),
    "af_depth": (READS / "af_depth_compatibility.tsv", ["antigen", "depth_target", "sample_id", "alt_reads", "ref_reads"]),   # integer columns removed (ruling 10, final integration)
    "family_dosage": (READS / "family_dosage.tsv", ["sample_id", "tier", "repeat_set", "group", "n_assembled_loci",
                                                    "dosage_ratio_calibrated_median", "dosage_ratio_calibrated_min",
                                                    "dosage_ratio_calibrated_max", "gene_equivalents_median",
                                                    "gene_equivalents_min", "gene_equivalents_max",
                                                    "assembled_gene_equivalents"]),
    # module 14 (host-interface panel)
    "panel_tsol": (HOSTIF / "panel_tsol_genes.tsv", ["gene_id", "families", "panel_groups"]),
    "panel_all": (HOSTIF / "panel_membership_all_species.tsv", ["species_tag", "gene_id", "family_id", "panel_group"]),
    "panel_counts": (HOSTIF / "panel_counts_by_species.tsv", ["family_id", "species_tag", "group", "definition",
                                                              "n_genes"]),
    # module 13 (cross-species expression)
    "xsp_digest": (XSP / "tsol_stage_evidence_digest.tsv",
                   ["gene_id", "tmul__call", "emul__call", "egra__call", "hmic__call"]),
    "xsp_family_baseline": (XSP / "family_vs_baseline.tsv",
                            ["species_tag", "threshold", "gene_set", "n_genes", "n_expressed", "n_enriched_expressed",
                             "frac_enriched_of_expressed", "genome_frac_enriched_of_expressed", "ratio_to_genome"]),
    "xsp_revised": (XSP / "family_calls_by_revised_class.tsv",
                    ["species_tag", "grouping", "group", "n_members", "n_in_tpm_matrix", "n_expressed", "n_oncosphere_enriched",
                     "genome_frac_enriched_of_expressed"]),
    "est_share": (EXPR / "splice_evidence/est_library_locus_share.tsv",
                  ["clone_lib", "est_stage_caveat", "stage_stated", "n_est", "at_current_OAF_locus_exons",
                   "at_TSOL18_L050_exons", "pct_aligned_current_OAF_locus_exons"]),
    # family-label precision of genome-wide loci: family_locus (domain on the locus) and, for comparison, the old
    # library score vote, both on the fixed-rule loci (04_loci_next benchmark)
    "family_precision": (LOCN / "benchmark/bench_family_precision_tsol_wbps.tsv",
                         ["loci_rule", "measure", "locus_set", "region", "family", "n_annotated_loci",
                          "gene_has_family_pfam_strict", "family_precision_strict"]),
    "og11_r1": (AF / "oaf_orthogroup_OG0000011_r1.tsv", ["hog_N0", "tag", "new_family_class"]),
    "m09_enrich_old": (ORTH / "superseded/adhesion_enrichment_tests.tsv", ["comparison", "feature", "status"]),
    "withdrawn_stats": (ADH / "withdrawn_statistics.tsv", []),
    # loci: join_loci.py reads the fixed-rule tables of results/loci_next itself (contract results/loci_next/SCHEMA.md);
    # the round-1 production-rule inputs loci_final_wbps (data/loci), loci_controls, loci_classes, loci_novel_hc,
    # loci_v2_evalue, loci_bit_effect, te_filter and crossasm_matrix were retired with the round-2 join (2026-12-13)
    "loci_bit_effect_summary": (LOCV / "thresholds_effect_tsol_wbps.tsv", ["region", "metric", "evalue_mode",
                                                                           "bits_mode"]),
    # WP-E gene models (workflow/11_integration/gene_models; run before step 04)
    "wpe_selection": (GENEMODELS / "model_selection.tsv",
                      ["unit_id", "row_type", "gene_id", "locus_ids", "family_class", "round0_model", "model_selected",
                       "model_selected_source", "model_evidence_class", "model_support_strength", "model_evidence_sources",
                       "needs_manual_review", "manual_review_reasons", "selection_reason", "changed_vs_round0",
                       "protein_length_selected", "model_unresolved", "n_introns", "n_introns_supported",
                       "n_introns_supported_marginal", "n_introns_contradicted"]),
    "wpe_features": (GENEMODELS / "model_features_all.tsv",
                     ["model_id", "protein_length", "starts_with_met", "sp_call", "n_tm", "tm_segments", "gpi_call",
                      "predgpi_score", "topology_class", "family_class", "fn3_units", "prediction_wording"]),
    "wpe_integrity": (GENEMODELS / "model_integrity.tsv",
                      ["unit_id", "model_selected", "complete_orf", "integrity_pass", "integrity_fail_reasons"]),
    "wpe_member_table": (GENEMODELS / "family_member_table.tsv",
                         ["row_type", "gene_id", "module10_loci", "model_selected", "corrected_name",
                          "expression_reliability", "egg_rna_evidence_gene", "secretion_prediction"]),
    "wpe_models_all": (GENEMODELS / "intermediate/models_all.tsv", ["model_id", "model_source", "protein"]),
    "wpe_wbps_vs_curated_summary": (GENEMODELS / "wbps_vs_curated_summary.tsv",
                                    ["comparison_set", "n_loci_compared", "n_identical_models", "n_differ_from_curated",
                                     "n_correction_of_WBPS_supported_by_RNA", "loci_correction_supported",
                                     "loci_correction_support_sources", "n_RNA_supports_WBPS_against_curated",
                                     "loci_RNA_supports_WBPS", "n_both_contradicted", "loci_both_contradicted",
                                     "n_WBPS_supported_in_part_and_contradicted_in_part",
                                     "n_differ_from_homology_model_only", "n_round0_label_wrong_exon_boundaries"]),
}


def read_input(key, usecols=True, **kw):
    """Read a declared upstream table; fail with file + missing columns if its header lacks a declared column.
    usecols=True reads only the declared columns (so an undeclared column cannot be used silently)."""
    path, cols = INPUTS[key]
    if not Path(path).exists():
        raise FileNotFoundError(f"input '{key}' missing: {path}")
    head = pd.read_csv(path, sep="\t", nrows=0).columns
    miss = [c for c in cols if c not in head]
    if miss:
        raise KeyError(f"{relpath(path)}: missing column(s) {miss} (declared in intlib.INPUTS['{key}'])")
    kw.setdefault("sep", "\t")
    kw.setdefault("low_memory", False)
    if usecols is True:
        kw["usecols"] = cols
    return pd.read_csv(path, **kw)


logical = outroot.logical       # actual path -> logical repository-relative path (results/integrated/... in every mode)


def shadow_root(name, code_dirs, integrated, out_dirs=(), outputs=()):
    """Override mode (S3-01) only: a temporary repository skeleton WORK/_shadow_<name> from which ANOTHER module's script
    is run, because such scripts derive their root from Path(__file__).resolve() and read / write fixed paths under it
    (e.g. <root>/results/integrated/..., <root>/results/orthology/...). Layout:
      code_dirs   repository-relative directories whose *.py files are COPIED byte for byte (so the script's root is the
                  shadow); their other entries are symlinks;
      integrated  logical results/integrated/... paths the script reads: symlinks to THIS run's files (outroot.path);
      out_dirs    directories the script writes into: real directories whose entries are symlinks to the repository's
                  entries; none of `outputs` (file names) may exist there (a write could otherwise go through a link);
      everything else: a symlink to the repository entry (read-only use).
    Remove it with shutil.rmtree (symlinks are unlinked, never followed)."""
    import shutil
    from pathlib import PurePosixPath
    sh = WORK / f"_shadow_{name}"
    if sh.exists():
        shutil.rmtree(sh)
    special = set(code_dirs) | set(out_dirs) | {outroot.INTEGRATED}

    def build(rel):
        src, dst = (REPO / rel if rel else REPO), (sh / rel if rel else sh)
        dst.mkdir(parents=True, exist_ok=True)
        for e in sorted(src.iterdir()):
            r = f"{rel}/{e.name}" if rel else e.name
            if r == outroot.INTEGRATED:
                continue
            if r in code_dirs:
                (dst / e.name).mkdir()
                for f in sorted(e.iterdir()):
                    if f.suffix == ".py" and f.is_file():
                        shutil.copyfile(f, dst / e.name / f.name)
                    elif f.name != "__pycache__":
                        (dst / e.name / f.name).symlink_to(f)
            elif r in out_dirs:
                (dst / e.name).mkdir()
                for f in sorted(e.iterdir()):
                    if f.name in outputs:
                        raise SystemExit(f"{f}: an output name of the shadowed script exists in the repository")
                    (dst / e.name / f.name).symlink_to(f)
            elif any(x.startswith(r + "/") for x in special):
                build(r)
            else:
                (dst / e.name).symlink_to(e)

    build("")
    for rel in integrated:
        t = sh / rel
        t.parent.mkdir(parents=True, exist_ok=True)
        t.symlink_to(outroot.path(rel))
    return sh


def relpath(p):
    try:
        return str(Path(p).resolve().relative_to(REPO))
    except ValueError:
        return str(p)


# ---- frozen, tracked static inputs (S3-02): config/frozen/round0_baseline/ with SHA256SUMS, verified on load ------
FROZEN = REPO / "config" / "frozen" / "round0_baseline"
_FROZEN_OK = {}


class FrozenInputError(RuntimeError):
    pass


def frozen_sums(root=None):
    """{relative path: sha256} of root/SHA256SUMS (sha256sum format: '<hex>  <path>')."""
    root = Path(root) if root else FROZEN
    sums = {}
    for ln in (root / "SHA256SUMS").read_text().splitlines():
        if ln.strip() and not ln.startswith("#"):
            h, name = ln.split(None, 1)
            sums[name.strip().lstrip("*")] = h.lower()
    return sums


def frozen(name, root=None):
    """path of a frozen static input after checking its sha256 against SHA256SUMS; fails loudly on any mismatch."""
    root = Path(root) if root else FROZEN
    key = (str(root), name)
    if key not in _FROZEN_OK:
        if not (root / "SHA256SUMS").exists():
            raise FrozenInputError(f"{root}/SHA256SUMS missing: the frozen inputs of module 11 are not available")
        sums = frozen_sums(root)
        if name not in sums:
            raise FrozenInputError(f"{name} is not listed in {root}/SHA256SUMS")
        p = root / name
        if not p.is_file():
            raise FrozenInputError(f"frozen input missing: {p}")
        h = hashlib.sha256(p.read_bytes()).hexdigest()
        if h != sums[name]:
            raise FrozenInputError(f"frozen input {p} has sha256 {h}, SHA256SUMS says {sums[name]}: the frozen "
                                   "baseline was modified; restore it from git (never edit it)")
        _FROZEN_OK[key] = p
    return _FROZEN_OK[key]


R0_KEYS = "key_numbers.tsv"                 # frozen round-0 key table (was reviews/round1/reviewer3/scratch/...)
R0_CONSISTENCY = "consistency_issues.tsv"   # frozen round-0 consistency audit


# ---- the counting rule (one gene = one class) -------------------------------------------------------------------
COUNT_CLASS = {"OAF_member": "OAF_only", "OAF_oncA_mixed": "OAF_oncA_mixed", "oncA_like": "oncA_like_only",
               "family_associated_noFnIII": "family_associated_noFnIII"}
MEMBER_CLASSES = ("OAF_only", "OAF_oncA_mixed", "oncA_like_only")
COUNTING_RULE = (
    "counting rule (module 11, round 1): every gene is counted once, in one of three mutually exclusive classes of the "
    "module-10 unit-level rule (frozen: config/frozen/family_membership.tsv): OAF_only (>= 1 OAF unit, no oncA-like unit; family_class "
    "OAF_member), OAF_oncA_mixed (both unit types), oncA_like_only (family_class oncA_like). 'OAF unit-bearing genes' "
    "= OAF_only + OAF_oncA_mixed (the family's gene count); 'oncA-like unit-bearing genes' = oncA_like_only + "
    "OAF_oncA_mixed; the two overlap by the mixed genes and are never added; union = OAF_only + OAF_oncA_mixed + "
    "oncA_like_only. family_associated_noFnIII genes are not members (listed separately). NB: module 10's own "
    "column 'OAF_only' is an ARCHITECTURE (no generic FnIII unit either) and is a different number.")


def load_family_union(tags=None):
    """Final round-1 membership with the exclusive counting class (`count_class`). Fails on duplicate genes or an
    unknown family_class."""
    import sys as _sys
    _sys.path.insert(0, str(REPO / "workflow" / "lib"))
    import family_membership as _fm
    _fm.freeze_id()                                  # verifies SHA256SUMS of the freeze; raises on mismatch
    u = read_input("family_union", dtype={"gene_id": str})
    if tags is not None:
        u = u[u.tag.isin(tags)]
    bad = sorted(set(u.family_class) - set(COUNT_CLASS))
    if bad:
        raise ValueError(f"frozen membership: unknown family_class {bad}")
    dup = u[u.duplicated(["tag", "gene_id"], keep=False)]
    if len(dup):
        raise ValueError(f"frozen membership: genes listed twice: {dup[['tag', 'gene_id']].values.tolist()[:5]}")
    u = u.copy()
    u["count_class"] = u.family_class.map(COUNT_CLASS)
    u["canonical_small_antigen"] = u.canonical_small_antigen.astype(str).str.lower().eq("true")
    return u


def family_class_counts(u):
    """Per tag: exclusive classes, unit-bearing aggregates, union (asserting the identities of the rule)."""
    rows = []
    for t, s in u.groupby("tag", sort=False):
        c = s.count_class.value_counts().to_dict()
        oo, mx, ao = c.get("OAF_only", 0), c.get("OAF_oncA_mixed", 0), c.get("oncA_like_only", 0)
        mem = s[s.count_class.isin(MEMBER_CLASSES)]
        r = dict(tag=t, OAF_only=oo, OAF_oncA_mixed=mx, oncA_like_only=ao,
                 OAF_unit_bearing=oo + mx, oncA_like_unit_bearing=ao + mx, union_members=oo + mx + ao,
                 family_associated_noFnIII=c.get("family_associated_noFnIII", 0),
                 OAF_canonical_small_antigen=int((s.canonical_small_antigen & s.count_class.isin(["OAF_only", "OAF_oncA_mixed"])).sum()))
        assert r["union_members"] == mem.gene_id.nunique() == len(mem), t
        assert r["OAF_unit_bearing"] + r["oncA_like_unit_bearing"] - r["OAF_oncA_mixed"] == r["union_members"], t
        rows.append(r)
    return pd.DataFrame(rows)


# ---- consistency-issue counts (R3-30) -----------------------------------------------------------------------------
def top_level_issues(ci):
    """Distinct issues: sub-rows such as C03.tsag carry a dot (or a parent_id) and are not issues of their own."""
    if "parent_id" in ci.columns:
        return ci[ci.parent_id.fillna("").astype(str) == ""]
    return ci[~ci.id.astype(str).str.contains(r"\.")]


def issue_counts(ci):
    """rows / distinct issues / status counts over distinct issues (one definition for 08 and 10)."""
    top = top_level_issues(ci)
    st = top.status.value_counts()
    return dict(rows=len(ci), distinct=top.id.nunique(), by_status={k: int(v) for k, v in st.sort_index().items()},
                resolved=int(top.status.astype(str).str.startswith("resolved").sum()))


SUMMARY_FIXES = MAN / "integration_summary_fixes.tsv"   # phase-3 corrections of module summaries at source


def summary_fixes():
    """manifests/integration_summary_fixes.tsv without its '#' comment lines (one row per edit; status column as
    the file names it: fixed / not_fixed / verified_no_change)."""
    if not SUMMARY_FIXES.exists():
        return pd.DataFrame(columns=["fix_id", "status", "file", "old_text", "new_text"])
    return pd.read_csv(SUMMARY_FIXES, sep="\t", comment=None, dtype=str, keep_default_na=False,
                       skiprows=[i for i, ln in enumerate(SUMMARY_FIXES.read_text(encoding="utf-8").splitlines())
                                 if ln.startswith("#")])


def fix_ids_for(file, phrase):
    """fix ids of rows marked `fixed` in integration_summary_fixes.tsv that removed `phrase` from `file`."""
    f = summary_fixes()
    hit = f[(f.status == "fixed") & (f.file == file) & f.old_text.str.contains(phrase, regex=False)
            & ~f.new_text.str.contains(phrase, regex=False)]
    return sorted(hit.fix_id)


# ---- label 'TSO45-4B' (consistency C38; nomenclature rule W4) ----------------------------------------------------
TSO45_4B = "TSO45-4B"
# a line that names the 152-aa transcript AF267119, or quotes the GenBank record title, uses the label correctly
TSO45_4B_CORRECT = re.compile(r"AF267119|152-aa|transcript|GenBank title|TSO45-4B \(TSO45-4\)")
# final integration (R, 2026-12-13): a line that is about the PUBLISHED RECORD itself - UniProt Q9BKD7 (the TSO45-4B
# protein; its UniProt name / description) or GenBank AF267124 (product / title field 'TSO45-4B') - quotes the record's
# own name and is a correct use, UNLESS the same line also names the misuse target (the gene model TsM_001089500 or its
# locus L011): config/nomenclature_synonyms_curated.tsv rows TSO45-4B / TSO45-4 gene
TSO45_4B_PUBLISHED_RECORD = re.compile(r"\bQ9BKD7\b|\bAF267124(?:\.1)?\b")
TSO45_4B_MISUSE_TARGET = re.compile(r"TsM_001089500|\bL011\b")


def tso45_4b_correct_use(line):
    """True if a line carrying 'TSO45-4B' uses it correctly (152-aa transcript / record title, or a line about the
    published record Q9BKD7 / AF267124 that does not name TsM_001089500 / L011)."""
    return bool(TSO45_4B_CORRECT.search(line) or
                (TSO45_4B_PUBLISHED_RECORD.search(line) and not TSO45_4B_MISUSE_TARGET.search(line)))
LABEL_SCAN_GLOBS = ("README.md", "docs/*.md", "results/*/*.md", "results/*/*/*.md", "workflow/*/README*.md",
                    "workflow/*/*/README*.md", "workflow/*/docs/*.md")
LABEL_SCAN_EXCLUDE = ("results/integrated/", "workflow/11_integration/", "reviews/")


def tso45_4b_occurrences():
    """Every CURRENT line carrying the label 'TSO45-4B' in (i) the files listed by the gene-model team's occurrence
    table and (ii) every module summary / README / docs markdown, outside module 11 and reviews/. kind = document
    (.md) / code (.py, .sh, .R) / table_or_figure_data (anything else); use = correct (the 152-aa transcript or the
    GenBank record title) / wrong (the label applied to the TSO45-4 gene, TsM_001089500 or L011)."""
    occ = GENEMODELS / "nomenclature_label_occurrences.tsv"
    files = set(tsv(occ, dtype=str, keep_default_na=False).file) if occ.exists() else set()
    for g in LABEL_SCAN_GLOBS:
        files |= {str(p.relative_to(REPO)) for p in REPO.glob(g)}
    rows = []
    for f in sorted(files):
        p = REPO / f
        if f.startswith(LABEL_SCAN_EXCLUDE) or not p.is_file():
            continue
        kind = "document" if p.suffix == ".md" else ("code" if p.suffix in (".py", ".sh", ".R") else "table_or_figure_data")
        with open(p, encoding="utf-8", errors="replace") as fh:
            for i, ln in enumerate(fh, 1):
                if TSO45_4B in ln:
                    rows.append(dict(file=f, line=i, kind=kind, use="correct" if tso45_4b_correct_use(ln) else "wrong"))
    return pd.DataFrame(rows, columns=["file", "line", "kind", "use"])


def whole_sentences(text, maxlen=400):
    """Leading whole sentences of `text` up to maxlen characters (never cut mid-word); full text if it fits; if the
    first sentence alone is longer, cut at the last word boundary and end with ' ...'."""
    text = re.sub(r"\s+", " ", str(text)).strip()
    if len(text) <= maxlen:
        return text
    parts = re.split(r"(?<=[.;!?])\s+(?=[A-Z0-9(])", text)
    out = ""
    for p in parts:
        if len(out) + len(p) + (1 if out else 0) > maxlen:
            break
        out = f"{out} {p}" if out else p
    if not out:
        out = text[:maxlen].rsplit(" ", 1)[0] + " ..."
    return out


# ---- WP-E PLUG-IN POINT: gene models ------------------------------------------------------------------------------
NA_NONFAMILY = "not_assessed (not a family gene; WBPS19 model)"
MODEL_OVERRIDE_COLUMNS = {
    "gene_id": "WBPS19 gene id the model applies to ('' for a locus without a gene model)",
    "locus_id_module10": "module-10 locus id(s) of the WP-E unit (';'-joined for genes; the locus itself for a locus row)",
    "wpe_unit_id": "WP-E unit id (gene id, or module-10 locus id for a locus without a gene model)",
    "model_used": "selected model id of the WP-E evidence-graded rule (WBPS:<gene> | curated:<locus> | locus_model:<locus> | "
                  "revised:<unit>:<construction>); results/integrated/gene_models/model_selection.tsv model_selected",
    "model_selected_source": "WBPS | curated | locus_model | read_corrected_automatic | hybrid_automatic (automatic = built "
                             "by code, not manual curation) | round 2 (gene-model plug-in e17, 7 units): round2_joined "
                             "(gene joined across a contig split; 5' end unresolved, not a protein prediction) | "
                             "round2_fragment (proven fragment of a gene split across contigs) | "
                             "round2_completed_from_other_assembly (completed from the Mexican assembly)",
    "model_evidence_class": "RNA_supported | RNA_partially_supported | homology_only | contradicted_by_RNA | "
                            "not_assessable_single_exon (intron evidence of the selected model) | round2:<class> for the "
                            "round-2 units (r2_model_evidence_classes.tsv, e.g. round2:fragment_of_gene_split_across_contigs)",
    "model_support_strength": "robust | includes_marginal | marginal_only | none | not_assessable",
    "model_evidence_sources": "sources supporting >= 1 intron: RNAseq / EST / EST_caveat_library_only / published_cDNA "
                              "('+'-joined); none; not_assessable_single_exon",
    "needs_manual_review": "yes for automatic models, model_unresolved units and marginal-only support; no otherwise",
    "manual_review_reasons": "why (';'-separated)",
    "model_unresolved": "True if the selected model is contradicted by RNA or in conflict with a supported junction",
    "model_selection_basis": "selection reason code of the evidence-graded rule (definitions.tsv E2_selection)",
    "protein_length_selected": "length (aa) of the selected protein",
    "selected_protein_differs_from_wbps19": "yes / no / no_WBPS19_model",
    "sp_call_selected": "module-08 SP call on the selected protein (DeepSig / TMbed; unknown without initiator Met)",
    "gpi_call_selected": "PredGPI >= 0.70 and SP on the selected protein",
    "n_tm_selected": "TMbed TM segments after the SP on the selected protein; the marker not_called_fragment / "
                     "not_presented_unresolved for round-2 fragments and unresolved joined models (no call made)",
    "tm_segments_selected": "TM segments start-end + orientation on the selected protein",
    "topology_class_selected": "module-08 topology class of the selected protein",
    "secretion_prediction_selected": "plain-language secretion / anchor prediction of the selected protein (prediction, not localisation)",
    "fn3_units_selected": "FnIII-like units (start-end:class:bits) on the selected protein, frozen module-10 unit rule",
    "family_class_of_selected_protein": "module-10 frozen unit rule re-applied to the selected protein",
    "integrity_pass": "WP-E integrity criterion on the selected model (model_integrity.tsv)",
    "integrity_fail_reasons": "reasons for failing integrity_pass",
    "corrected_name": "name under the adopted nomenclature (family_member_table.tsv; 'unnamed' otherwise)",
    "wbps19_columns_reliability": "whether expression / host-similarity / orthology / cross-species columns (all computed on "
                                  "the WBPS19 protein or transcript) apply to the selected model (member-table "
                                  "expression_reliability)",
    "model_protein_selected": "selected protein sequence",
}


def _wpe_read(key):
    """read a WP-E table; fail loudly with file + column (read_input) and a hint to run the sub-module first."""
    path, _ = INPUTS[key]
    if not Path(path).exists():
        raise FileNotFoundError(f"WP-E input '{key}' missing: {relpath(path)} -- run "
                                f"bash workflow/11_integration/gene_models/run_all.sh before step 04")
    return read_input(key, keep_default_na=False, dtype=str)


def load_model_overrides():
    """# WP-E PLUG-IN POINT -- the ONLY place where step 04 decides which gene model a row uses.

    Evidence-graded selection of the gene-model sub-module (results/integrated/gene_models/: model_selection.tsv,
    model_features_all.tsv, model_integrity.tsv, family_member_table.tsv; rule in definitions.tsv E2_selection): the
    round-0 / annotated model is kept unless the round-0 model is contradicted by RNA or a candidate has strictly better
    NON-marginal RNA support (no read conflict, no supported intron lost). No model source wins by default: a curated
    module-10 model is used only where this rule selects it.
    Returns (by_gene, by_locus): DataFrames with exactly the columns of MODEL_OVERRIDE_COLUMNS, keyed on WBPS `gene_id`
    (the 60 T. solium WBPS family genes) and on the module-10 locus id `locus_id_module10` (WP-E units without a gene
    model). Every other gene keeps its WBPS19 model (step 04 fills NA_NONFAMILY). Raises KeyError naming file and
    column if a required column is missing, FileNotFoundError if a table is missing.
    Retired (phase 1 / round 0): "a complete curated module-10 model replaces a WBPS19 model labelled
    wrong_exon_boundaries / correct_introns_diff_ends / merged_with_neighbour / split" -- RNA contradicts several of those
    curated models (L084, L060, ...); the phase-1 master columns are frozen in
    workflow/11_integration/gene_models/inputs_phase1/ for the comparison of step 04 (model_plugin_effect.tsv)."""
    S = _wpe_read("wpe_selection")
    F = _wpe_read("wpe_features").set_index("model_id")
    I_ = _wpe_read("wpe_integrity").set_index("unit_id")
    T = _wpe_read("wpe_member_table")
    MA = _wpe_read("wpe_models_all").set_index("model_id")
    T["_unit"] = [g if rt == "gene" else l for rt, g, l in zip(T.row_type, T.gene_id, T.module10_loci)]
    T = T.set_index("_unit")
    miss = sorted(set(S.model_selected) - set(F.index))
    if miss:
        raise KeyError(f"{relpath(INPUTS['wpe_features'][0])}: no features for selected model(s) {miss[:5]}")
    rows = []
    for r in S.itertuples():
        f = F.loc[r.model_selected]
        it = I_.loc[r.unit_id]
        t = T.loc[r.unit_id]
        if r.model_selected != it.model_selected or r.model_selected != t.model_selected:
            raise ValueError(f"WP-E tables disagree on the selected model of {r.unit_id}")
        isgene = r.row_type == "gene"
        wb = f"WBPS:{r.gene_id}"
        prot = MA.protein.get(r.model_selected, "")
        differs = ("no_WBPS19_model" if not isgene else ("yes" if prot != MA.protein.get(wb, "") else "no"))
        rows.append(dict(
            gene_id=r.gene_id if isgene else "",
            locus_id_module10=(r.locus_ids if isgene else r.unit_id),
            wpe_unit_id=r.unit_id, model_used=r.model_selected, model_selected_source=r.model_selected_source,
            model_evidence_class=r.model_evidence_class, model_support_strength=r.model_support_strength,
            model_evidence_sources=r.model_evidence_sources, needs_manual_review=r.needs_manual_review,
            manual_review_reasons=r.manual_review_reasons if r.manual_review_reasons != "NA" else "",
            model_unresolved=r.model_unresolved, model_selection_basis=r.selection_reason,
            protein_length_selected=int(r.protein_length_selected), selected_protein_differs_from_wbps19=differs,
            sp_call_selected=f.sp_call, gpi_call_selected=f.gpi_call, n_tm_selected=(int(float(f.n_tm)) if re.fullmatch(r"\d+(\.\d+)?", str(f.n_tm)) else f.n_tm),
            tm_segments_selected=f.tm_segments if f.tm_segments != "NA" else "",
            topology_class_selected=f.topology_class, secretion_prediction_selected=f.prediction_wording,
            fn3_units_selected=f.fn3_units, family_class_of_selected_protein=f.family_class,
            integrity_pass=it.integrity_pass, integrity_fail_reasons=it.integrity_fail_reasons if it.integrity_fail_reasons != "NA" else "",
            corrected_name=t.corrected_name, wbps19_columns_reliability=t.expression_reliability,
            model_protein_selected=prot))
    D = pd.DataFrame(rows, columns=list(MODEL_OVERRIDE_COLUMNS))
    g = D[D.gene_id != ""].sort_values("gene_id").reset_index(drop=True)
    l_ = D[D.gene_id == ""].sort_values("locus_id_module10").reset_index(drop=True)
    for name, d, k in (("by_gene", g, "gene_id"), ("by_locus", l_, "locus_id_module10")):
        if d[k].duplicated().any():
            raise ValueError(f"load_model_overrides: duplicated {k} in {name}")
    return g, l_


def wbps19_caveat(differs, reliability):
    """text for rows whose selected protein differs from the WBPS19 protein (expression / host / orthology columns)."""
    if differs != "yes":
        return ""
    return ("selected model differs from the WBPS19 model: expression (TPM, egg evidence, activation), host similarity, "
            "orthology and cross-species columns were computed on the WBPS19 protein / transcript (" + str(reliability) + ")")


def interval_index(rows):
    """rows: iterable of (key, contig, start, end, strand) -> {(contig): sorted list}."""
    idx = {}
    for k, c, s, e, st in rows:
        idx.setdefault(c, []).append((int(s), int(e), st, k))
    for c in idx:
        idx[c].sort()
    return idx


def overlaps(idx, contig, start, end, strand=None, min_bp=1):
    """keys of intervals overlapping [start, end] on contig by >= min_bp (same strand if strand is given)."""
    out = []
    for s, e, st, k in idx.get(contig, []):
        if s > end:
            break
        if e < start or (strand is not None and st not in (strand, ".", "")):
            continue
        if min(e, end) - max(s, start) + 1 >= min_bp:
            out.append(k)
    return out
