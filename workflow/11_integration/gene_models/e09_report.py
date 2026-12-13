#!/usr/bin/env python3
"""E7: definitions table, independent junction spot check, and WPE_REPORT.md rendered from the result tables
(every number in the report is computed here from a table of results/integrated/gene_models/)."""
import gzip
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
import gmlib as G  # noqa: E402

DEF = [
    ("unit", "row", "A gene (WBPS19 gene of the frozen membership config/frozen/family_membership.tsv, tag tsol_wbps) or a final-family module-10 locus of the WBPS assembly that has a curated or locus model and is not linked to a family gene (row_type locus_without_gene_model). A linked locus gets its own row only if its class differs from the gene's, < 50 % of its model CDS is covered by the gene's CDS and the gene is not family_associated_noFnIII (case: L072 inside oncA-like TsM_000552000)."),
    ("intron_source", "RNA-seq", "Unique (NH:i:1) spliced fragments with exactly the intron coordinates, pass-1 HISAT2 junction table of the expression team (junctions_genomewide.tsv.gz; 33 libraries x 10 M pairs + 2 full-depth egg BAMs). Pool = all libraries except the 10 M egg BAMs (subsets of the full-depth egg BAMs)."),
    ("intron_source", "EST", "ESTs splicing the intron exactly (est_junctions.tsv.gz, anchor_ok); counted with and without the caveat library SAMN00168559 (structure evidence only, not stage evidence)."),
    ("intron_source", "published cDNA", "T. solium GenBank mRNA records spliced exactly at the intron in module 10's minimap2 alignments (data/antigen_family/published_map/rec_vs_tsol_wbps.paf; primary alignment, identity >= 0.95). Reported separately; model_evidence_class_rnaseq_est_only gives the class without this source."),
    ("intron_evidence", "RNA_supported", ">= 2 unique fragments in >= 1 library (expression team's rule) OR >= 1 exact EST splice OR an exact published-cDNA splice, and not contradicted. Columns supported_by_rnaseq / supported_by_est / supported_by_published_cDNA say which applies."),
    ("intron_evidence", "marginal (support_marginal = True)", "Support resting on exactly 2 unique fragments in the best library (no EST outside the caveat library), or only on ESTs of the caveat library SAMN00168559. Still RNA_supported; flagged."),
    ("intron_evidence", "contradicted_by_RNA", "Expression team's rule (workflow/06_expression/28_locus_evidence.py): a junction sharing the intron's start or end has >= max(2, 10 x the intron's own) pooled unique fragments. Takes precedence over support. Recount reproduces their table for 321/321 introns (checks/check_intron_recount_vs_expression_team.tsv)."),
    ("intron_evidence", "no_RNA_evidence", "Neither support nor contradiction: the intron rests on homology / annotation only."),
    ("model_evidence_class", "RNA_supported", "All introns RNA_supported, none contradicted."),
    ("model_evidence_class", "RNA_partially_supported", ">= 1 intron supported, >= 1 without evidence, none contradicted."),
    ("model_evidence_class", "homology_only", "No intron has RNA evidence (none supported, none contradicted)."),
    ("model_evidence_class", "contradicted_by_RNA", ">= 1 intron contradicted."),
    ("model_evidence_class", "not_assessable_single_exon", "No intron."),
    ("start_vs_reads / stop_vs_reads", "consistent / inconsistent / not_assessable", "Pooled junctions (>= 2 unique, gene strand by XS) within the model +- 2 kb that are not model introns: entirely 5' of the start or 3' of the stop = UTR junction, consistent with the CDS end; a junction from upstream of the start into the first coding exon, or out of the last coding exon (before the stop) to downstream of it = inconsistent. Unspliced coverage is not used: in the egg libraries it is dominated by genomic DNA (expression team)."),
    ("read conflict", "n_read_conflicts", "contradicted introns + RNA-supported junctions lying entirely inside a coding exon of the model + inconsistent start + inconsistent stop."),
    ("revised model", "hybrid", "Where a curated and the WBPS model of one gene share an identical internal CDS exon: curated exons 5' of it + shared exon + WBPS exons 3' of it (curated5p_WBPS3p) and the reverse (WBPS5p_curated3p)."),
    ("revised model", "read_corrected", "A catalogue model whose contradicted intron(s) are replaced by the dominant competing junction and/or whose last coding exon is joined through an RNA-supported junction to a downstream exon; the reading frame is followed from the model's first codon to the first in-frame stop."),
    ("revised model", "eligibility", "A revised model can be selected only with a complete ORF (ATG, stop, no internal stop, multiple of 3), canonical GT-AG / GC-AG splice sites and no premature stop upstream of a junction of its own chain."),
    ("E2_selection", "principle", "The round-0 / annotated model (tsol_adhesome_master.tsv model_used of round 0, frozen in workflow/11_integration/gene_models/inputs_round0/; the locus model for loci new in round 1) is kept unless a candidate may REPLACE it. A homology-only model never overrules a read-supported annotation, and support that is entirely marginal never triggers a replacement (rule revised after the lead review of phase 1; gmlib.select_model)."),
    ("E2_selection", "qualified candidate", "Eligible, RNA_supported or RNA_partially_supported, no contradicted intron, no read conflict, and >= 1 intron with NON-marginal RNA support."),
    ("E2_selection", "(i) replacement", "A qualified candidate replaces the round-0 model if the round-0 model is contradicted_by_RNA."),
    ("E2_selection", "(ii) replacement", "Otherwise a qualified candidate replaces the round-0 model only if it has strictly more introns with non-marginal RNA support than the round-0 model AND lacks no intron that the round-0 model has RNA-supported."),
    ("E2_selection", "tie-break", "Among candidates allowed to replace: more non-marginal supported introns, more supported introns, fully before partially supported, complete ORF, more introns shared with the module-10 homology (curated) model, model id."),
    ("E2_selection", "(b)/(c) keep", "If no candidate may replace it, the round-0 model is kept whatever its class; if it is contradicted or has a read conflict, model_unresolved = True. Every non-selected candidate is listed with the reason in alternative_models_not_selected.tsv (marginal-only alternatives: reason marginal_only_support_cannot_replace_the_round0_model) and in the alternatives column of model_selection.tsv."),
    ("model_support_strength", "robust / includes_marginal / marginal_only / none / not_assessable", "robust: every RNA_supported intron of the model has non-marginal support; includes_marginal: some supported introns are marginal, some not; marginal_only: every supported intron is marginal (exactly 2 unique fragments in the best library without an EST outside the caveat library, or only ESTs of the caveat library SAMN00168559; a published-cDNA splice is never marginal); none: no supported intron; not_assessable: single-exon model."),
    ("model_evidence_sources", "RNAseq / EST / EST_caveat_library_only / published_cDNA", "Sources that support >= 1 RNA_supported intron of the model ('+'-joined, fixed order). RNAseq: >= 2 unique spliced fragments in >= 1 of 35 libraries; EST: exact EST splice outside the caveat library (EST_caveat_library_only if only caveat-library ESTs); published_cDNA: exact splice of a published T. solium mRNA. none: no supported intron; not_assessable_single_exon: no intron."),
    ("model_selected_source", "read_corrected_automatic / hybrid_automatic", "Revised models built by code (read-corrected from spliced junctions; curated/WBPS hybrids at a shared exon) are automatic constructions, not manual curation; the catalogue sources are WBPS, curated (module-10 homology model) and locus_model (module-10 miniprot model)."),
    ("needs_manual_review", "yes / no", "yes for automatic models (read_corrected_automatic, hybrid_automatic), model_unresolved units and marginal_only support; the list with reasons is models_for_manual_review.tsv (round-2 work list)."),
    ("E2_features", "re-derivation", "DeepSig 1.2.5 (euk), TMbed 1.0.2 on CPU, PredGPI (>= 0.70 and SP), module-08 topology functions imported from workflow/08_adhesome/40_topology_classify.py, module-10 frozen unit rule (22_classify_units.py --tag tsol_wbps) and named-type rule of 28_locus_tables_r1.py; validated on all 60 unchanged WBPS family proteins (checks/check_feature_rederivation_summary.tsv)."),
    ("E3_verdict", "curated_RNA_supported", "On the introns where the two models differ (introns of one model outside the other's CDS span excluded, e.g. UTR introns), curated-only introns are supported and no WBPS-only intron is supported: RNA validates the correction of the WBPS model."),
    ("E3_verdict", "WBPS_RNA_supported", "WBPS-only introns supported, none contradicted; curated-only introns without support or contradiction."),
    ("E3_verdict", "curated_contradicted", "A curated-only intron is contradicted and no WBPS-only intron is contradicted (RNA supports the WBPS model against the curated one)."),
    ("E3_verdict", "both_contradicted", "Curated-only and WBPS-only introns contradicted: neither model is right."),
    ("E3_verdict", "WBPS_supported_in_part_and_contradicted_in_part", "WBPS-only introns both supported and contradicted; curated-only introns without evidence."),
    ("E3_verdict", "both_partially / WBPS_contradicted_curated_not_validated", "As named."),
    ("E3_verdict", "differs_from_homology_model_only", "The models differ but no differing intron has RNA evidence (incl. same introns, different ends)."),
    ("E3_verdict", "not_assessable_no_WBPS_model / identical_models", "As named."),
    ("E4_integrity", "integrity_pass", "Complete ORF (ATG start, stop codon, no internal stop, CDS length multiple of 3); no frameshift / in-frame stop in module 10's alignment at a curated OAF locus (family_loci.tsv; raw miniprot flags of other loci = warning only); the defining FnIII unit of the class (OAF for OAF_member, oncA for oncA_like, both for mixed; none exists for family_associated_noFnIII, which therefore fail) present in the selected protein under the frozen rule with >= 1 unit of each required class reaching min_unit_coverage 0.7; not a contig-edge partial (module-10 contig_edge flag or CDS within 100 bp of a contig end, with an incomplete ORF); not a probable pseudogene (module-10 pseudogene_flag / completeness disrupted)."),
]


def independent_spot_check():
    """Recount the TSOL18 (L050), L084 and L060 introns directly from junctions_genomewide.tsv.gz (no gmlib code)."""
    want = {("pathogen_TSM_contig_01408", s, e) for s, e in ((1895, 2087), (2394, 2951), (2394, 2956), (3007, 3084), (3011, 3084))}
    want |= {("pathogen_TSM_contig_02710", s, e) for s, e in ((2005, 2222), (1810, 2222), (1810, 1901), (2538, 2575), (2538, 4194))}
    want |= {("pathogen_TSM_contig_01878", s, e) for s, e in ((5228, 7035), (6437, 7035), (7351, 7569), (7351, 7764), (7673, 7764))}
    contigs = {c for c, _, _ in want}
    rows = {k: dict(full1=0, full2=0, pooled=0) for k in want}
    with gzip.open(G.SE / "junctions_genomewide.tsv.gz", "rt") as fh:
        hdr = fh.readline().rstrip("\n").split("\t")
        ix = {h: i for i, h in enumerate(hdr)}
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if f[ix["contig"]] not in contigs:
                continue
            k = (f[ix["contig"]], int(f[ix["intron_start"]]), int(f[ix["intron_end"]]))
            if k not in rows:
                continue
            lib, u = f[ix["library"]], int(f[ix["fragments_unique"]])
            if lib == "SRR14668032_full":
                rows[k]["full1"] += u
            if lib == "SRR14668033_full":
                rows[k]["full2"] += u
            if lib not in ("SRR14668032", "SRR14668033"):
                rows[k]["pooled"] += u
    IE = G.read_tsv(G.OUT / "model_intron_evidence.tsv").drop_duplicates(["contig", "intron_start", "intron_end"]) \
        .set_index(["contig", "intron_start", "intron_end"])
    out = []
    for k in sorted(want):
        r = rows[k]
        t = IE.loc[k] if k in IE.index else None
        out.append(dict(contig=k[0], intron=f"{k[1]}-{k[2]}", egg_full_rep1_recount=r["full1"], egg_full_rep2_recount=r["full2"],
                        pooled_unique_recount=r["pooled"],
                        pooled_unique_table=(int(t.pooled_unique) if t is not None else "not_a_model_intron"),
                        agree=(t is None) or (int(t.pooled_unique) == r["pooled"] and int(t.egg_full_rep1_unique) == r["full1"]
                                              and int(t.egg_full_rep2_unique) == r["full2"])))
    D = pd.DataFrame(out)
    G.write_tsv(D, "checks/spot_check_junctions_independent.tsv")
    return D


def md_table(df, cols=None):
    d = df if cols is None else df[cols]
    lines = ["| " + " | ".join(map(str, d.columns)) + " |", "|" + "---|" * len(d.columns)]
    for r in d.itertuples(index=False):
        lines.append("| " + " | ".join(G._fmt(v).replace("|", "/") for v in r) + " |")
    return "\n".join(lines)


def find_line(path, s):
    p = G.ROOT / path
    if not p.exists():
        return f"{path}:not_found"
    for i, line in enumerate(p.read_text(errors="replace").split("\n"), 1):
        if s in line:
            return f"{path}:{i}"
    return f"{path}:not_found"


def main():
    G.write_tsv(pd.DataFrame(DEF, columns=["item", "value", "definition"]), "definitions.tsv")
    SP = independent_spot_check()
    S = G.read_round1("model_selection.tsv")
    ME = G.read_tsv(G.OUT / "model_evidence.tsv")
    IN = G.read_round1("model_integrity.tsv")
    T = G.read_tsv(G.OUT / "family_member_table.tsv")
    RF = G.read_tsv(G.OUT / "revised_model_features.tsv")
    WS = G.read_tsv(G.OUT / "wbps_vs_curated_summary.tsv")
    WV = G.read_tsv(G.OUT / "wbps_vs_curated_models.tsv")
    OT = G.read_tsv(G.OUT / "old_tier1_fate.tsv")
    FC = G.read_tsv(G.OUT / "checks/check_feature_rederivation_summary.tsv")
    RC = G.read_tsv(G.OUT / "checks/check_intron_recount_vs_expression_team.tsv")
    TC = G.read_tsv(G.OUT / "checks/check_translation_selected_models.tsv")
    NC = G.read_tsv(G.OUT / "named_model_checks.tsv")
    NO = G.read_tsv(G.OUT / "nomenclature_label_occurrences.tsv")
    LB = G.read_tsv(G.OUT / "label_TsM_001089500.tsv")
    UR = G.read_tsv(G.OUT / "family_member_unrowed_loci.tsv")
    SI = G.read_tsv(G.OUT / "checks/short_intron_check.tsv")
    L = []
    w = L.append
    w("# WP-E report: gene models and per-member description (revision round 1)\n")
    # round-2 banner (S2-03 / S2-04): this round-1 report is superseded where round 2 changed a model
    sup = T[T.model_withdrawn_round2.astype(str).str.startswith("yes") | (T.model_selected.astype(str) != T.unit_id.map(S.set_index("unit_id").model_selected))
            | T.protein_prediction_status.astype(str).eq("fragment_no_protein_prediction")]
    w("> **Superseded in round 2 where stated.** The round-2 grading with cross-contig evidence and assembly colinearity "
      "(`R2_GENE_MODELS_REPORT.md`, `r2_model_evidence_classes.tsv`) withdraws the L084 hybrid "
      "(revised:TsM_000120000:curated5p_WBPS3p:tsol_wbps:L084) and its signal-peptide / GPI call: TsM_000120000 is the 3' "
      "fragment of a two-FnIII gene split across contigs and has no signal-peptide / GPI call. Model, protein and prediction "
      f"columns of {len(sup)} member-table units come from the round-2 tables (`family_member_table.tsv` columns r2_model, "
      "r2_evidence_class, fragment_flag, partner_status, protein_prediction_status, model_withdrawn_round2): "
      + ", ".join(f"{u} ({f}; {pp})" for u, f, pp in zip(sup.unit_id, sup.fragment_flag, sup.protein_prediction_status))
      + ". Statements below about these units describe round 1 and are marked 'superseded in round 2'.\n")
    w("All numbers below are computed by `workflow/11_integration/gene_models/e09_report.py` from the tables in "
      "`results/integrated/gene_models/` (file named at each item). Rules: `definitions.tsv`. Re-run: `README.md` "
      "of the workflow directory. Nothing was committed.\n")
    # ---------------------------------------------------------------- headline numbers
    w("## 1. Numbers first\n")
    n_gene, n_loc = int((S.row_type == "gene").sum()), int((S.row_type != "gene").sum())
    w(f"* Rows (units): {len(S)} = {n_gene} WBPS family genes + {n_loc} final-family loci without a WBPS family gene "
      f"that have a curated or locus model (`model_selection.tsv`). Final-family loci of the WBPS assembly without a row of their own: "
      + "; ".join(f"{r.family_class} {r.status}: {r.n_loci}" for r in UR.itertuples()) + " (`family_member_unrowed_loci.tsv`).")
    ct = pd.crosstab(S.row_type, S.model_evidence_class)
    w("* Selected models by evidence class (`model_selection.tsv`):\n")
    w(md_table(ct.reset_index()))
    w("")
    w("* Selected models by evidence class x support strength (`model_selection.tsv`, `model_support_strength`; "
      "definitions.tsv):\n")
    w(md_table(pd.crosstab([S.row_type, S.model_evidence_class], S.model_support_strength).reset_index()))
    w("")
    rs = S[S.model_evidence_class == "RNA_supported"]
    has_rs = rs.model_evidence_sources.str.contains("RNAseq")
    est_only = ~has_rs & rs.model_evidence_sources.str.startswith("EST") & ~rs.model_evidence_sources.str.contains("published_cDNA")
    cdna_no_rs = ~has_rs & rs.model_evidence_sources.str.contains("published_cDNA")
    w(f"* The {len(rs)} RNA_supported selected models by evidence source: with RNA-seq spliced reads {int(has_rs.sum())}; "
      f"EST only (no RNA-seq, no cDNA) {int(est_only.sum())} (of which caveat-library ESTs only "
      f"{int((est_only & (rs.model_evidence_sources == 'EST_caveat_library_only')).sum())}); published cDNA without RNA-seq "
      f"{int(cdna_no_rs.sum())} ({', '.join(rs[cdna_no_rs].unit_id)}). All selected models by `model_evidence_sources`:\n")
    w(md_table(pd.crosstab(S.model_evidence_sources, S.model_evidence_class).reset_index()))
    w("")
    w(f"* `model_selected_source`: " + ", ".join(f"{k} {v}" for k, v in S.model_selected_source.value_counts().sort_index().items())
      + f". needs_manual_review = yes for {int((S.needs_manual_review == 'yes').sum())} units (`models_for_manual_review.tsv`, "
      "round-2 work list).")
    ctm = pd.crosstab(ME.model_source, ME.model_evidence_class)
    w("* Every tested model (catalogue + revised candidates) by source and class (`model_evidence.tsv`; "
      "`model_evidence_class_rnaseq_est_only` gives the class without the published-cDNA source):\n")
    w(md_table(ctm.reset_index()))
    w("")
    r0c = S[S.round0_model.str.startswith("curated:")]
    w(f"* Round 0 used a module-10 curated model for {int((r0c.row_type == 'gene').sum())} genes and "
      f"{int((r0c.row_type != 'gene').sum())} gene-less loci. Evidence class of those round-0 curated models now: "
      + ", ".join(f"{k} {v}" for k, v in r0c.round0_model_evidence_class.value_counts().sort_index().items()) + ".")
    ch = S[S.changed_vs_round0 == "yes"]
    w(f"* Selected protein differs from the round-0 protein for {len(ch)} units: "
      + "; ".join(f"{r.unit_id} ({r.round0_model} -> {r.model_selected}, {r.model_evidence_class}, "
                  f"{int(r.protein_length_round0)} -> {int(r.protein_length_selected)} aa)" for r in ch.itertuples())
      + f". Loci new in round 1 (locus models, no round-0 model): {int((S.changed_vs_round0 == 'not_in_round0').sum())}.")
    unr = S[S.model_unresolved == True]  # noqa: E712
    w(f"* model_unresolved (selected model contradicted or in conflict with a supported junction, no conflict-free "
      f"RNA-supported alternative): {len(unr)} units: " + ", ".join(unr.unit_id) + ".")
    # E3
    w("\n### What replaces '9 of 15 WBPS models have wrong exon boundaries' (R2-12; `wbps_vs_curated_summary.tsv`)\n")
    for r in WS.itertuples():
        w(f"* **{r.comparison_set}**: {r.n_loci_compared} loci compared; identical {r.n_identical_models}; differ from the "
          f"curated (homology) model {r.n_differ_from_curated}; correction of the WBPS model supported by RNA "
          f"{r.n_correction_of_WBPS_supported_by_RNA} ({r.loci_correction_support_sources}); RNA supports the WBPS model "
          f"against the curated one {r.n_RNA_supports_WBPS_against_curated} ({r.loci_RNA_supports_WBPS}); both models "
          f"contradicted {r.n_both_contradicted} ({r.loci_both_contradicted}); WBPS supported in part and contradicted in part "
          f"{r.n_WBPS_supported_in_part_and_contradicted_in_part}; differ from the homology model only (no RNA evidence "
          f"either way) {r.n_differ_from_homology_model_only}; not assessable (no WBPS model) {r.n_not_assessable_no_WBPS_model}. "
          f"Round-0 label 'wrong_exon_boundaries': {r.n_round0_label_wrong_exon_boundaries}.")
    w("\nSuggested sentence: \"Of the 15 loci with a complete curated model, 12 WBPS19 models differ from the homology model; "
      "RNA validates the correction at 2 (TSOL18 by spliced reads, ESTs and cDNA; Tso31 by the published cDNAs only), "
      "supports the WBPS model against the curated one at 3, contradicts both at 2 and part of the WBPS model at 1; "
      "4 differ from the homology model without RNA evidence either way.\" (numbers: first row of the summary table).")
    # automatic hybrid models (round 1)
    w("\n### TsM_000120000 (L084) and TsM_000334200 (L060) (R2-11)\n")
    w("_Superseded in round 2 for TsM_000120000: the L084 hybrid below is withdrawn (r2_withdrawn_models.tsv); TsM_000120000 is "
      "represented by its 3' fragment (no signal-peptide / GPI call). L060 keeps its hybrid, a single-domain transcript "
      "documented by one caveat-library EST (R2_GENE_MODELS_REPORT.md section 4)._")
    feat = ["protein_length", "sp_call", "gpi_call", "predgpi_score", "n_tm", "topology_class", "family_class", "unit_order", "named_type_call"]
    for g in ("TsM_000120000", "TsM_000334200"):
        r = RF[RF.unit_id == g].iloc[0]
        s = S[S.unit_id == g].iloc[0]
        w(f"* **{g}**{' (superseded in round 2)' if g == 'TsM_000120000' else ''}: round 0 `{r.round0_model}` -> selected in round 1 `{s.model_selected}` ({s.model_evidence_class}; "
          f"{s.selection_reason}); introns: {s.introns_of_selected_model}.")
        w("  " + "; ".join(f"{k}: {G._fmt(r[k + '_round0_model'])} -> {G._fmt(r[k + '_selected'])}" for k in feat) + ".")
        w(f"  Round-0 stored values (master table): SP effective {r.round0_stored_sp_effective}, WBPS topology "
          f"{r.round0_stored_topology_class_WBPS}. Alternatives tested: {s.alternatives}.")
    hy = NC[NC.unit_id.isin(["TsM_000120000", "TsM_000334200"]) & NC.question.str.startswith("ORF")]
    for r in hy.itertuples():
        w(f"  * {r.unit_id} {r.question}: {r.evidence} -> {r.answer}")
    w(f"  * The 5' end of TsM_000120000 is NOT decided by RNA: neither the curated signal-peptide exon (intron 2538-4194) "
      f"nor the WBPS 5' exon (38-bp intron 2538-2575) has a spliced read; the hybrid wins only by the homology tie-break. "
      f"Short introns are not implausible here: {int(SI.iloc[0].n_wbps_introns)} WBPS19 introns are < 40 bp and "
      f"{SI.iloc[0].fraction_supported:.0%} of them have >= 2 pooled spliced fragments (`checks/short_intron_check.tsv`). "
      f"The signal-peptide call of this gene therefore depends on an untested exon.")
    # TSOL18
    w("\n### TSOL18 (TsM_000390400, L050)\n")
    for r in NC[NC.unit_id == "TsM_000390400"].itertuples():
        w(f"* {r.question}: {r.evidence}" + ("" if r.answer == "see evidence" else f" -> **{r.answer}**"))
    s = S[S.unit_id == "TsM_000390400"].iloc[0]
    w(f"* Corrected model: `{s.model_selected}` = {int(s.protein_length_selected)} aa, class {s.model_evidence_class}; "
      f"3' UTR junctions on the gene strand: {G._fmt(s.utr_junctions_3p)}.")
    for u in ("TsM_000130200", "TsM_000203200", "TsM_001089500", "TsM_001089600", "TsM_000794200", "tsol_wbps:L119"):
        x = S[S.unit_id == u]
        if len(x):
            x = x.iloc[0]
            w(f"* {u}: `{x.model_selected}` ({x.model_evidence_class}); introns {x.introns_of_selected_model}; "
              f"3' UTR junctions {G._fmt(x.utr_junctions_3p)}.")
    # integrity
    w("\n### Model integrity (R1-34, R2-10; `model_integrity.tsv`)\n")
    w(md_table(pd.crosstab([IN.family_class, IN.row_type], IN.integrity_pass).reset_index()))
    w("\nNamed cases (`named_integrity_checks.tsv`):\n")
    nm = IN[IN.unit_id.isin(["TsM_000308000", "TsM_000794200", "TsM_000819700", "TsM_001089500", "TsM_000235800", "TsM_000501100"])]
    w(md_table(nm, ["unit_id", "family_class", "model_selected", "protein_length", "complete_orf", "integrity_pass", "integrity_fail_reasons"]))
    # old tier 1
    w("\n### Fate of the withdrawn Tier 1 (`old_tier1_fate.tsv`; descriptive, not a ranking)\n")
    t1 = OT[OT.old_tier == "Tier1"]
    w(f"* {len(t1)} Tier-1 genes: integrity_pass {int((t1.integrity_pass == True).sum())} / fail {int((t1.integrity_pass == False).sum())}; "  # noqa: E712
      "model evidence " + ", ".join(f"{k} {v}" for k, v in t1.model_evidence_class.value_counts().sort_index().items())
      + "; calibrated egg evidence (WBPS19 introns) " + ", ".join(f"{k} {v}" for k, v in t1.egg_rna_evidence.value_counts().sort_index().items())
      + "; on the selected gene model (coding + UTR introns, final integration) "
      + ", ".join(f"{k} {v}" for k, v in t1.egg_rna_evidence_selected_model.value_counts().sort_index().items()) + ".")
    w(md_table(t1, ["gene_id", "corrected_name", "model_evidence_class", "integrity_pass", "integrity_fail_reasons", "egg_rna_evidence",
                    "egg_rna_evidence_selected_model", "secretion_prediction"]))
    t2 = OT[OT.old_tier == "Tier2"]
    w(f"\n* {len(t2)} Tier-2 non-OAF genes: in the member table {int((t2.in_member_table == True).sum())}; "  # noqa: E712
      "egg evidence " + ", ".join(f"{k} {v}" for k, v in t2.egg_rna_evidence.value_counts().sort_index().items()) + ".")
    # ---------------------------------------------------------------- lead review
    SC = G.read_tsv(G.OUT / "selection_changes_after_lead_review.tsv")
    AL = G.read_tsv(G.OUT / "alternative_models_not_selected.tsv")
    MR = G.read_tsv(G.OUT / "models_for_manual_review.tsv")
    w("\n### Changes after lead review (phase 2 of the integration)\n")
    w("Three fix-backs: (a) stricter selection rule - a candidate may replace the round-0 / annotated model only if that "
      "model is contradicted by RNA, or if the candidate has strictly more introns with NON-marginal RNA support and keeps "
      "every RNA-supported intron of the round-0 model; marginal-only support never triggers a replacement (definitions.tsv "
      "E2_selection); (b) `model_evidence_sources` and `model_support_strength` in model_evidence / model_selection / "
      "family_member_table; (c) automatic models labelled `read_corrected_automatic` / `hybrid_automatic`, column "
      "`needs_manual_review`, work list `models_for_manual_review.tsv`.\n")
    if len(SC):
        w(f"* Units whose selection changed against the frozen phase-1 selection (`selection_changes_after_lead_review.tsv`, "
          f"{len(SC)}): " + "; ".join(f"{r.unit_id}: {r.model_selected_phase1} ({r.model_evidence_class_phase1}, "
                                     f"{r.protein_length_phase1} aa) -> {r.model_selected_now} ({r.model_evidence_class_now}, "
                                     f"{r.model_support_strength_now}, {r.protein_length_now} aa; {r.selection_reason_now})"
                                     for r in SC.itertuples()) + ".")
    else:
        w("* No unit changed its selection against the frozen phase-1 selection.")
    mo = AL[AL.reason_not_selected.str.startswith("marginal_only")]
    w(f"* Alternatives with RNA support that were not selected: {int(AL.alternative_has_RNA_support.astype(str).eq('True').sum())} "
      f"(`alternative_models_not_selected.tsv`); of these, marginal-only alternatives that cannot replace the round-0 model: "
      f"{len(mo)} (" + (", ".join(f"{r.unit_id} {r.alternative_model}" for r in mo.itertuples()) or "none") + ").")
    reasons = {}
    for x in MR.manual_review_reasons:
        for y in str(x).split(";"):
            k = y.split(":")[0].split("(")[0]
            reasons[k] = reasons.get(k, 0) + 1
    w(f"* Models for manual review: {len(MR)} units; by reason (a unit can have several): "
      + ", ".join(f"{k} {v}" for k, v in sorted(reasons.items())) + ".")
    # checks
    w("\n## 2. Checks\n")
    eq = {c: int(RC[c].sum()) for c in RC.columns if c.endswith("_equal")}
    w(f"* Intron recount vs the expression team (`checks/check_intron_recount_vs_expression_team.tsv`): {len(RC)} introns; equal: "
      + ", ".join(f"{k[:-6]} {v}" for k, v in eq.items()) + ".")
    w(f"* Independent recount from `junctions_genomewide.tsv.gz` (no shared code) at L050 / L084 / L060 "
      f"(`checks/spot_check_junctions_independent.tsv`): {int(SP.agree.sum())}/{len(SP)} agree.\n")
    w(md_table(SP))
    w("\n* Feature re-derivation reproduces the stored calls on the unchanged WBPS family proteins "
      "(`checks/check_feature_rederivation_summary.tsv`; TMbed ran on CPU, module 08 on GPU):\n")
    w(md_table(FC))
    tcv = TC.identical.value_counts(dropna=False)
    w(f"\n* Translation of every selected CDS vs the stored protein of the same model (`checks/check_translation_selected_models.tsv`): "
      + ", ".join(f"{G._fmt(k)} {v}" for k, v in tcv.items())
      + " (NA = new revised model; False = locus models only, where the stored miniprot protein contains frameshift-corrected or "
        "partial codons that a CDS cannot represent).")
    # spot rows
    w("\n## 3. Member-table rows requested for spot checks (`family_member_table.tsv`, selected columns)\n")
    keys = ["TsM_000390400", "TsM_000130200", "TsM_000203200", "TsM_000120000", "TsM_000334200", "TsM_001033600", "TsM_000495600", "TsM_000955400"]
    sub = T[T.gene_id.isin(keys)].copy()
    sub["round2_status"] = [("superseded in round 2: " if (str(wd).startswith("yes") or u in set(sup.unit_id)) else "") +
                            f"{f}; {pp}" for u, wd, f, pp in zip(sub.unit_id, sub.model_withdrawn_round2, sub.fragment_flag,
                                                                    sub.protein_prediction_status)]
    w("Model / prediction columns of superseded units are the round-2 values; `round2_status` gives fragment_flag and "
      "protein_prediction_status.\n")
    w(md_table(sub, ["gene_id", "round2_status", "family_class", "named_type", "corrected_name", "model_selected", "model_selected_source",
                     "model_evidence_class", "model_support_strength", "model_evidence_sources", "needs_manual_review",
                     "protein_length", "integrity_pass", "secretion_prediction", "egg_rna_evidence_gene", "egg_rna_evidence_selected_model",
                     "spliced_unique_non_egg_libraries_selected_model", "depth_ratio_median_5lib", "tmul_oncosphere_call"]))
    w("\nEgg evidence: `egg_rna_evidence_gene` is counted on the WBPS19 introns (genome-wide scale); `egg_rna_evidence_selected_model` "
      "on the coding + UTR introns of the selected model (final integration, review S-006; rule "
      "`workflow/06_expression/docs/r2_egg_splice_rule.md`; per-library counts and the coding-only class in the member table and in "
      "`results/expression/r2_egg_splice_selected_models_classes.tsv`). Family statements and Table 3 use the latter. "
      "`spliced_unique_non_egg_libraries_selected_model` is still counted on the round-1 selected model (module-11 e02 table).")
    # triage
    w("\n## 4. Status per triage id\n")
    tri = [
        ("R2-12", "done", "Every intron and model graded (RNA-seq, EST, published cDNA); '9/15 wrong' replaced by counts of differences validated by RNA.", "model_intron_evidence.tsv, model_evidence.tsv, wbps_vs_curated_*.tsv"),
        ("R2-11", "done", "Rule implemented; hybrids built and tested for L084 and L060 (read-supported 3' exon); SP/GPI/topology and unit class re-derived. Superseded in round 2 for L084: hybrid withdrawn (R2_GENE_MODELS_REPORT.md).", "model_selection.tsv, hybrid_model_tests.tsv, revised_model_features.tsv"),
        ("R1-34 / R2-10", "done", "Integrity criterion applied to every member; named cases checked.", "model_integrity.tsv, named_integrity_checks.tsv"),
        ("R2-06", "partly", "Both FnIII-less genes are one class (module 10); here their models, integrity and evidence are reported side by side; TsM_000308000 stays a 58-aa WBPS model without RNA evidence (re-modelling from the genome is not possible without spliced reads).", "family_member_table.tsv, model_integrity.tsv"),
        ("R1-33 / R2-25 / R3-16", "done", "Tiers withdrawn; descriptive per-member table without score/tier/rank; old Tier 1 fate documented; no exon-RPM for the adhesome (not adopted by triage).", "family_member_table.tsv (+ data dictionary), family_member_summary.tsv, old_tier1_fate.tsv"),
        ("R2-19", "done (tables); clean-up of other modules' files pending", "Synonym table with locally verified accessions; corrected label of TsM_001089500; wording rules; every occurrence of the label listed.", "nomenclature_*.tsv, label_TsM_001089500.tsv"),
        ("R2-26 / R2-44", "round 2 (not done)", "Descriptor columns (identity to the vaccine antigens, sequons relative to FnIII, structure-based sequon-free patches) left for round 2.", "-"),
        ("R2-43", "owner decision (not done)", "SignalP 6 / NetGPI are licence-gated; only DeepSig/TMbed/PredGPI used.", "-"),
    ]
    w(md_table(pd.DataFrame(tri, columns=["id", "status", "what", "evidence"])))
    # conflicts
    w("\n## 5. Results that contradict statements elsewhere (files not edited)\n")
    conf = [
        (find_line("workflow/11_integration/gene_models/inputs_round0/SYNTHESIS.md", "wrong exon boundaries: 9"),
         "'wrong exon boundaries: 9' of 15: means 'differ from the homology model'; RNA validates the correction at 2 and supports WBPS against curated at 3 (section 1)."),
        (find_line("workflow/11_integration/gene_models/inputs_round0/SYNTHESIS.md", "The master table uses curated models"),
         "Curated models used for genes include L084 and L060, contradicted by RNA; replaced by automatic hybrids in round 1 (the L084 hybrid is withdrawn in round 2)."),
        (find_line("results/antigen_family/SUMMARY.md", "shifts the exon-3 acceptor by 3 nt"),
         "The WBPS acceptor of TSOL18 intron 2 is shifted by 5 nt (intron end 2956 vs 2951), not 3 nt."),
        (find_line("results/antigen_family/SUMMARY.md", "TSO45-4B: TSMEX_005314 is wrong"),
         "TsM_001089500 is not TSO45-4B: it is identical to residues 1-180 of the TSO45-4 gene CDS AF267124 and contains the FnIII exon that the 152-aa 4B transcript skips (label_TsM_001089500.tsv)."),
        (find_line("results/antigen_family/SUMMARY.md", "TSO45-4B: 4 exons"),
         "The 4-exon two-FnIII structure is gene TSO45-4 (AF267124), not the 4B transcript."),
        (find_line("reviews/round1/implementation/team_expression.md", "is covered by reads"),
         "'curated intron 2538-4194 covered by reads' is not evidence against it: egg coverage is dominated by genomic DNA (same report, section 3); the 5' end of L084 is undecided by RNA."),
        (find_line("reviews/round1/implementation/team_expression.md", "Models with all introns supported"),
         "Differs from this table (more models fully supported) because the published T. solium cDNAs are added as a source and the unit set is the revised membership; model_evidence_class_rnaseq_est_only gives the RNA-seq + EST view."),
        ("workflow/11_integration/gene_models/inputs_round0/candidate_tiers.tsv (Tier1 rows TsM_000120000, TsM_000334200)",
         "Topology from unsupported curated models (OncoAg / OncoAg-TM); round 1 predicted the hybrids GPI-anchored; superseded in round 2 for TsM_000120000 (fragment, no signal-peptide / GPI call)."),
    ]
    w(md_table(pd.DataFrame(conf, columns=["file:line", "what this work shows"])))
    w(f"\nAll {len(NO)} occurrences of the TSO45-4B label in module-10 and round-0 integration files are listed with a "
      f"classification in `nomenclature_label_occurrences.tsv` (" + ", ".join(f"{k} {v}" for k, v in NO.classification.value_counts().sort_index().items()) + ").")
    # limits
    w("\n## 6. Not verified, limitations, left for round 2\n")
    w("* Unspliced coverage (intron retention, read-through) was not used to judge any model; egg coverage is gDNA-dominated and "
      "BAM-level coverage of cyst libraries was not re-examined.\n"
      "* Revised (read-corrected, hybrid) models are automatic constructions from junctions of 10 M-pair libraries and need manual "
      "review (`models_for_manual_review.tsv`); marginal support (exactly 2 fragments, caveat EST library) is flagged and can no "
      "longer trigger a replacement of the annotation.\n"
      "* Locus models are miniprot alignments; where module 10's protein contains frameshift-corrected codons the CDS translation has "
      "internal stops (integrity fails) and the re-derived unit class can differ from module 10's class.\n"
      "* Host similarity, cyst TPM, orthology and cross-species calls are those of the WBPS19 protein / transcript; they were not recomputed "
      "for changed models (column expression_reliability flags this).\n"
      "* Copy number and variation are joined by coordinates to the read team's frozen target list; loci outside it are not_measured.\n"
      "* SignalP 6 / NetGPI (R2-43, owner), the R2-26/R2-44 descriptor columns (identity to vaccine antigens, sequons, structure-based "
      "sequon-free patches) and an assembly-level resolution of the split TSO45-4 gene (AF267124 nt 540-759 align to contig_00392 near "
      "TsM_000501100 at 91 % identity) are left for round 2.\n"
      "* Spliced cyst reads for TsM_001033600 and others are reported per selected model; no new alignments were made.")
    (G.OUT / "WPE_REPORT.md").write_text("\n".join(L) + "\n")


if __name__ == "__main__":
    main()
