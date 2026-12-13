#!/usr/bin/env python3
"""Round 2 grading, step 5: joined-vs-published protein comparison, L084 decision table and R2_GENE_MODELS_REPORT.md,
rendered from the r2_* tables only (numbers first). Writes r2_joined_vs_published_proteins.tsv, r2_L084_decisions.tsv,
R2_GENE_MODELS_REPORT.md.
"""
import sys
from pathlib import Path

import pandas as pd
from Bio import SeqIO

sys.path.insert(0, str(Path(__file__).resolve().parent))
import gmlib as G  # noqa: E402
import r2lib as L  # noqa: E402


def best_ungapped(sub, full):
    """best ungapped placement of sub in full: (offset in full, n compared, n identical, mismatch list)."""
    best = None
    for off in range(-len(sub) + 1, len(full)):
        a, b = max(0, off), min(len(full), off + len(sub))
        if b - a < 10:
            continue
        idn = sum(full[i] == sub[i - off] for i in range(a, b))
        if best is None or idn > best[2]:
            best = (off, b - a, idn, [f"{sub[i - off]}{i - off + 1}{full[i]}" for i in range(a, b) if full[i] != sub[i - off]])
    return best


def md_table(df):
    cols = list(df.columns)
    out = ["| " + " | ".join(map(str, cols)) + " |", "|" + "---|" * len(cols)]
    for r in df.itertuples(index=False):
        out.append("| " + " | ".join(G._fmt(v) for v in r) + " |")
    return "\n".join(out)


def main():
    O = G.OUT
    U = G.read_tsv(O / "r2_model_evidence_classes.tsv")
    X = G.read_tsv(O / "r2_cross_contig_evidence.tsv")
    K = G.read_tsv(O / "r2_key_numbers.tsv").set_index("name")
    CAT = G.read_tsv(O / "intermediate/r2_model_catalogue.tsv").set_index("model_id")
    FE = G.read_tsv(O / "r2_changed_model_features.tsv").set_index("model_id")
    CS = G.read_tsv(O / "r2_gene_complement_statement.tsv")
    W = G.read_tsv(O / "r2_withdrawn_models.tsv")
    HC = G.read_tsv(O / "r2_hybrid_and_read_corrected_checks.tsv")
    GG = G.read_tsv(O / "r2_gene_groups.tsv")
    CR = G.read_tsv(O / "r2_cdna_records.tsv")
    MCR = G.read_tsv(O / "membership_change_requests.tsv")
    DC = G.read_tsv(O / "r2_downstream_consumers.tsv")
    OV = G.read_tsv(O / "r2_old_vs_new_classes.tsv")
    # ---------------- joined vs published proteins
    tr = {}
    for r in SeqIO.parse(str(L.BUNDLE / "genbank_family_records.gb"), "genbank"):
        for f in [f for f in r.features if f.type == "CDS"]:
            tr.setdefault(r.id, f.qualifiers.get("translation", [""])[0])
    rows = []
    for mid, c in CAT.iterrows():
        accs = [a.split("(")[0] for a in str(c.supporting_transcripts).split(";")]
        if str(c.status).startswith("completed_"):
            accs += sorted(CR[CR["units_in_tsol_wbps(>=98.5%)"].astype(str).str.contains(str(c.unit_ids), regex=False)].accession)
        for acc in dict.fromkeys(accs):
            if acc in tr and tr[acc]:
                b = best_ungapped(tr[acc], c.protein)
                rows.append(dict(model_id=mid, record=acc, record_protein_length=len(tr[acc]), model_protein_length=len(c.protein),
                                 model_status=c.status, aligned_residues=b[1], identical=b[2],
                                 identity=round(b[2] / b[1], 4) if b[1] else 0,
                                 record_start_in_model=b[0] + 1, differences_record_pos_model=";".join(b[3]) or "none"))
    JP = pd.DataFrame(rows)
    G.write_tsv(JP, "r2_joined_vs_published_proteins.tsv", sort=["model_id", "record"])
    # ---------------- L084 decision table
    def ev(cond):
        return ";".join(X[cond].evidence_id) or "none"
    Ui = U.set_index("unit_id")
    CRi = CR.set_index("accession")
    k1 = "pathogen_TSM_contig_01079:25121+>pathogen_TSM_contig_02710:2537-"
    k2 = "pathogen_TSM_contig_08084:388->pathogen_TSM_contig_02710:2537-"
    gu_start = CRi.annotated_start_check.get("GU338867.1", "NA")
    gu_place = "; ".join(f"{a}: {CRi.loc['GU338867.1', 'split_or_single_contig_' + a]}" for a in L.ASSEMBLIES) if "GU338867.1" in CRi.index else "NA"
    dec = [
        ("decided", "The round-1 hybrid revised:TsM_000120000:curated5p_WBPS3p:tsol_wbps:L084 is withdrawn: its defining intron 2538-4194 has no RNA evidence; transcripts join the FnIII exon acceptor (contig_02710:2537) to exons on other contigs.",
         ";".join(W[W.unit_id == "TsM_000120000"].evidence.astype(str)) or "none"),
        ("decided", "GU338867.1 (Tsol15) and GT892870.1 join contig_01079:25066-25121 (last exon of TsM_000085200; genome ...CGCACC ATG AAT GCA A | GTGAGT, donor GT at 25122) to contig_02710:2537 (acceptor ...TTTCAAAG|) and, across intron 2005-2222, to the tail exon: TsM_000085200 and TsM_000120000 are parts of one gene in at least one copy.",
         ev(X.breakpoint == k1)),
        ("decided", "Frame of GU338867.1 (F3): " + str(gu_start) + ". So the record's annotated 'complete cds' 54..473 (139 aa, one FnIII unit = B-type form as annotated) starts at an internal Met of the upstream FnIII(d1)-type exon of TsM_000085200 (the WBPS19 model reads that exon in the same frame: ...PPIRTMNASESE); as a transcript, GU338867.1 supports the two-FnIII (A-type) gene TsM_000085200 + TsM_000120000.",
         "r2_cdna_records.tsv (annotated_start_check, transcript_form_supported)"),
        ("decided", "Colinearity (F1): GU338867.1 lies on two contigs in all four assemblies (" + gu_place + "); contig_02710 = tsol_mex " +
         str(Ui.loc["TsM_000120000", "colinearity_check"]).split(" | ")[0].replace("tsol_mex: ", "") + ". The link passes the colinearity test (no other assembly carries the transcript on one contig).",
         ev((X.breakpoint == k1) & X.evidence_type.isin(["cDNA_short_terminal_piece", "EST_short_terminal_piece"]))),
        ("decided", "GT892185.1 joins contig_08084:386-692 (100 %; 92 % to the contig_01079 exon) to contig_02710:2276-2537 (100 %): a second transcript type whose upstream exon is not the contig_01079 copy; it lies on two contigs in every assembly (contig_08084 = tsol_mex MIEF01008269.1, an 816-bp contig of its own), so the link passes the colinearity test.",
         ev(X.breakpoint == k2)),
        ("decided", "The gene is of the two-FnIII (A-type) architecture: the joined GU338867-type model carries OAF units " +
         str(FE.unit_order.get("r2:joined:TsM_000085200+TsM_000120000:GU338867_type", "NA")) + "; TsM_000120000 is represented by its 3' fragment and gets no signal-peptide / GPI call of its own.",
         "r2_changed_model_features.tsv"),
        ("not decided", "One or two genes: two upstream exons that differ by ~8 % (contig_01079 vs contig_08084) are joined to one identical 3' half on contig_02710, which read depth shows as ~2 collapsed copies. Two paralogous genes whose 3' halves collapse in contig_02710 (only the contig_01079-type one has an annotated 5' model, TsM_000085200) is the parsimonious reading; one gene with alternative upstream exons is not excluded.",
         "r2_cross_contig_evidence.tsv; results/read_based/ (dosage)"),
        ("not decided", "N-terminus of the joined gene: exons upstream of contig_01079:25066 come from the WBPS19 model (start 24328; joined model 326 aa) or the module-10 locus model L028 (extra exon 23756-24047; 440 aa); the only EST over them (GT893206.1) matches exon 24804-25121 at 90.5 %, i.e. a paralogous copy. Neither variant is a protein prediction (both: no predicted signal peptide).",
         "r2_changed_model_features.tsv; inputs_round2/alignment_blocks.tsv (GT893206.1)"),
        ("not decided by RNA-seq", f"Junction-spanning RNA-seq fragments: contig_01079->02710 {K.value.get('junction_spanning_fragments_L084_contig_01079_to_02710_GU338867', 'NA')}; contig_08084->02710 {K.value.get('junction_spanning_fragments_L084_contig_08084_to_02710_GT892185', 'NA')} (spanning of covering). Egg reads at L084 are 3'-biased and no read pair links contig_02710 to contig_01079 or contig_08084 at the thresholds used.",
         ev(X.breakpoint.isin([k1, k2]) & (X.evidence_type == "rnaseq_junction_spanning_reads"))),
        ("not decided", "Upstream exons of the GT892185-type gene: GT892026.1 places an exon upstream of the contig_08084 exon that matches contig_00664 (L007) at 97.6-98.0 % only (paralogue-level) and lies with the contig_08084-type exon on one contig at 99.7-99.8 % in tsol_pun (JSUL01004291.1) and tsol_hua (AOMU01014585.1); the contig_00664 end is not colinear with JSUL01004291.1 (98.8 %): this copy is not assembled in tsol_wbps. L007 is not linked to it (its own flag comes from its contig end, see r2_model_evidence_classes.tsv).",
         ev(X["query"].astype(str) == "GT892026.1")),
    ]
    D = pd.DataFrame(dec, columns=["status", "statement", "evidence"])
    G.write_tsv(D, "r2_L084_decisions.tsv")
    # ---------------- report
    RC = G.read_tsv(O / "r2_contig_edge_reconciliation.tsv")
    CA = G.read_tsv(O / "r2_completion_attempts.tsv")
    L_ = []
    a = L_.append
    a("# Round 2 (S2-03 / S2-04): family gene models graded with cross-contig evidence and assembly colinearity")
    a("")
    a("Rendered by `workflow/11_integration/gene_models/e14_r2_report.py` from the `r2_*` tables in this directory; rules in "
      "`r2_definitions.tsv`; evidence collection `run_r2_evidence.sh` (r2a_01-r2a_05) -> bundle "
      "`workflow/11_integration/gene_models/inputs_round2/` (MANIFEST.tsv). Fix-back version: every cross-contig link is judged "
      "against the other assemblies (tsol_mex, another assembly of the same Mexican isolate, is the arbiter; whole-contig "
      "minimap2 -x asm10 alignments in `inputs_round2/contig_colinearity.tsv`). Topology terms are predictions. Counts of "
      "models are not gene counts.")
    a("")
    a("## 1. Numbers first")
    a("")
    ct = OV[OV.table_part == "crosstab_round1_class_x_r2_class"].pivot_table(index="round1_class", columns="r2_evidence_class",
                                                                           values="n_units", aggfunc="sum").fillna(0).astype(int)
    a("Units (95 = 60 WBPS19 family genes + 35 gene-less loci) by round-1 class (rows) and round-2 class (columns) "
      "(`r2_old_vs_new_classes.tsv`):")
    a("")
    a(md_table(ct.reset_index()))
    a("")
    fl = U.fragment_flag.value_counts()
    a(f"* fragment_flag (`r2_model_evidence_classes.tsv`): proven_by_transcript {fl.get('proven_by_transcript', 0)}, probable "
      f"{fl.get('probable', 0)}, possible_contig_edge_only {fl.get('possible_contig_edge_only', 0)}, none {fl.get('none', 0)}; "
      f"class override (fragment_of_gene_split_across_contigs) by basis a {int((U.override_basis == 'a').sum())}, "
      f"b {int((U.override_basis == 'b').sum())}.")
    a(f"* protein_prediction_status: " + ", ".join(f"{k2} {v}" for k2, v in U.protein_prediction_status.value_counts().sort_index().items()) + ".")
    for r in CS[CS.table_part == "per_set_summary"].itertuples():
        if pd.notna(r.distinct_genes_lower_bound):
            a(f"* {r.set}: {int(r.n_models_or_loci)} models/loci; fragment flags proven {int(r.n_fragment_proven_by_transcript)}, "
              f"probable {int(r.n_fragment_probable)}, possible {int(r.n_fragment_possible_contig_edge_only)} (by grade|partner_status: "
              f"{r.fragment_flags_by_grade_and_partner_status}); distinct genes they represent: "
              f"{int(r.distinct_genes_lower_bound)}-{int(r.distinct_genes_upper_bound)}.")
    a("")
    a("The 42 annotated gene models carrying OAF units, row by row (`r2_gene_complement_statement.tsv`, table_part OAF_reasoning_step):")
    a("")
    a(md_table(CS[CS.table_part == "OAF_reasoning_step"][["step", "effect_on_count", "units", "reasoning"]]))
    a("")
    a("* Wording: \"42 annotated gene models carrying OAF units (of them " +
      f"{K.value.get('n_OAF_annotated_gene_models_with_fragment_flag_proven')} transcript-proven and "
      f"{K.value.get('n_OAF_annotated_gene_models_with_fragment_flag_probable')} probable fragments of genes split across "
      "contigs or truncated at a contig end; they represent " + str(K.value.get(
          "distinct_genes_range[OAF unit-bearing WBPS19 gene models (OAF_member + OAF_oncA_mixed, frozen membership)]")) +
      " distinct genes; collapsed loci mean more copies than models - read-based dosage in results/read_based/)\". Never \"42 genes\".")
    a("")
    a("Contig edges: how each count is made (`r2_contig_edge_reconciliation.tsv`):")
    a("")
    a(md_table(RC))
    a("")
    a(f"* GenBank: {K.value.get('n_tsol_genbank_records_collected')} T. solium records parsed, "
      f"{K.value.get('n_family_relevant_records')} family-relevant ({K.value.get('n_family_relevant_mRNA_records')} mRNA); placement "
      "on the best chain (>= 95 %) + accepted pieces: " + "; ".join(
          f"{a2} split {K.value.get('n_records_split_' + a2)}, runs off a contig end {K.value.get('n_records_runs_off_contig_end_' + a2)}, "
          f"single contig {K.value.get('n_records_single_contig_' + a2)}" for a2 in L.ASSEMBLIES) + " (`r2_cdna_records.tsv`).")
    a(f"* ESTs examined: {K.value.get('n_ESTs_examined')}; with a passing cross-contig row "
      f"{K.value.get('n_ESTs_with_supports_cross_contig_transcript_row')} (touching a unit's exons: "
      f"{K.value.get('n_ESTs_split_or_terminal_piece_supporting_family_unit')}), paralogue-exon cross-hits "
      f"{K.value.get('n_ESTs_with_paralog_exon_cross-hit_true_partner_not_in_tsol_wbps_row')}, paralogue-level only "
      f"{K.value.get('n_ESTs_with_compatible_paralog_cross-hit_row')} (`r2_est_examination.tsv`).")
    a(f"* Evidence rows: {len(X)} (" + ", ".join(f"{k2} {v}" for k2, v in X.verdict.value_counts().sort_index().items()) + ").")
    a("")
    a("## 2. Re-judged cross-contig cases (colinearity test)")
    a("")
    case_units = ["TsM_000819700", "TsM_000308000", "TsM_001033600", "TsM_000833000", "tsol_wbps:L064", "tsol_wbps:L065",
                  "tsol_wbps:L106", "tsol_wbps:L007", "TsM_000085200", "TsM_000120000", "tsol_wbps:L119", "TsM_000501100",
                  "TsM_001089500"]
    prev = {"TsM_000819700": "proven; joined with TsM_000308000 (GG010)", "TsM_000308000": "proven; joined with TsM_000819700; change request to OAF_member",
            "TsM_001033600": "proven (GT890469.1 runs off); group GL033 with TsM_000833000 + L064", "TsM_000833000": "probable (read pairs / soft clips); fragment_no_protein_prediction",
            "tsol_wbps:L064": "probable; partner of TsM_000833000 / TsM_001033600", "tsol_wbps:L065": "probable (read pairs to contig_05482)",
            "tsol_wbps:L106": "probable (read pairs to contig_04359); fragment_no_protein_prediction", "tsol_wbps:L007": "probable (GT892026.1, paralogue-level)",
            "TsM_000085200": "proven (GU338867.1 / GT892870.1)", "TsM_000120000": "proven", "tsol_wbps:L119": "proven (TSO45-1)",
            "TsM_000501100": "proven (TSO45-1)", "TsM_001089500": "proven (AF267124.1 runs off)"}
    cu = U[U.unit_id.isin(case_units)].copy()
    cu["previous_agent_result"] = cu.unit_id.map(prev)
    a(md_table(cu[["unit_id", "previous_agent_result", "fragment_flag", "override_basis", "r2_evidence_class", "partner_status",
                   "protein_prediction_status", "r2_model", "fragment_evidence"]]))
    a("")
    a("Per-unit colinearity, read-link and assembly notes (same units):")
    a("")
    for r in cu.itertuples():
        a(f"* **{r.unit_id}** - colinearity_check: {r.colinearity_check}; contig_link_note: {r.contig_link_note}; "
          f"assembly_discordance: {r.assembly_discordance}; note: {r.r2_note}")
    a("")
    pe = X[(X.verdict == "paralog_exon_cross-hit_true_partner_not_in_tsol_wbps") & X.evidence_type.isin(
        ["EST_split", "EST_short_terminal_piece", "cDNA_split", "cDNA_short_terminal_piece", "genomic_record_split"])]
    a(f"Transcript rows judged paralog_exon_cross-hit_true_partner_not_in_tsol_wbps: {len(pe)} ("
      + "; ".join(f"{k2}: {v}" for k2, v in pe.groupby(["units_at_a", "units_at_b"]).size().items()) + "). Example test: "
      + (str(pe[pe.colinearity_test.fillna("NA") != "NA"].colinearity_test.iloc[0]) if len(pe[pe.colinearity_test.fillna("NA") != "NA"]) else "none")
      + ". True-locus-side units without a flag from these rows (no coding sequence shown beyond them, e.g. a genomic record "
        "whose CDS lies on one side only): " + (", ".join(sorted({u for r in pe.itertuples() for u in str(r.units_at_a if str(r.link_status).startswith("true_locus_side_a") else r.units_at_b).split(";")
                                                  if u != "none" and r.evidence_id not in str(Ui.fragment_evidence.get(u, ""))})) or "none") + ".")
    a("")
    a("Completion from another assembly (`r2_completion_attempts.tsv`):")
    a("")
    a(md_table(CA[["unit_id", "other_assembly", "transcript", "outcome", "reason"]]))
    a("")
    a("## 3. L084 (TsM_000120000) and its partners")
    a("")
    a(md_table(D))
    a("")
    a("Joined / partial / completed / fragment models (`r2_joined_models.tsv` with an assembly column; proteins of complete ORFs in `r2_joined_models.faa`):")
    a("")
    a(md_table(CAT.reset_index()[["model_id", "unit_ids", "exons", "protein_length", "complete_orf", "status",
                                  "protein_prediction_status"]]))
    a("")
    a("Features of changed models (`r2_changed_model_features.tsv`; fragments get no signal-peptide / TM / GPI call; "
      "presentable_as_prediction = no for unresolved models):")
    a("")
    a(md_table(FE.reset_index()[["model_id", "presentable_as_prediction", "sp_call", "gpi_call", "topology_class", "unit_order",
                                 "n_OAF_units", "named_type_call"]]))
    a("")
    a("Joined / completed proteins vs published translations (`r2_joined_vs_published_proteins.tsv`, best ungapped placement; "
      "rows with identity >= 0.9):")
    a("")
    a(md_table(JP[JP.identity >= 0.9][["model_id", "record", "aligned_residues", "identical", "identity", "differences_record_pos_model"]]) if len(JP) else "none")
    a("")
    a("## 4. L060 and the other automatic models")
    a("")
    a(md_table(HC[["unit_id", "model_id", "defining_introns", "decision"]]))
    a("")
    a("L060 (TsM_000334200): the signal-peptide exon junction (intron 5228-7035) rests on one EST, GT892284.1 (library SAMN00168559, "
      "caveat library: structure only), 100 % identity over all three exons (5159-5227, 7036-7350, 7570-7696), also on one contig "
      "in tsol_mex, tsol_hua and tsol_pun; no RNA-seq read spans that intron. Kept as a single-domain (B-type) transcript with a "
      "signal-peptide exon documented by one EST (an automatic hybrid model, not a curated gene).")
    a("")
    a("Withdrawn models (`r2_withdrawn_models.tsv`):")
    a("")
    a(md_table(W[["model_id", "reason", "replaced_by"]]))
    a("")
    a("## 5. The seven round-1 models kept although contradicted_by_RNA")
    a("")
    sev = U[U.unit_id.isin(["TsM_000303600", "TsM_000385700", "TsM_000551300", "TsM_000912200", "TsM_001003000",
                            "TsM_001033500", "TsM_001066600"])]
    a(md_table(sev[["unit_id", "round1_model", "r2_within_contig_class", "r2_evidence_class", "fragment_flag", "partner_status",
                    "protein_prediction_status", "model_withdrawn"]]))
    a("")
    a("They stay annotation coordinates, not presented as protein predictions. TsM_000551300 (oncA_like) is in addition truncated "
      "at a contig end with a colinear continuation in tsol_mex (probable fragment, class override b). (TsM_000912200: the 371 "
      "junction-spanning fragments at contig_01142 -> contig_01192:3612 belong to WBPS genes TsM_000524500 / TsM_000912100, "
      "outside its exons.)")
    a("")
    a("## 6. Gene groups and fragments")
    a("")
    a(md_table(GG[GG.n_units > 1][["gene_group_id", "units", "merge_basis", "links", "proven_evidence"]]))
    a("")
    fr = U[U.fragment_flag.isin(["proven_by_transcript", "probable"])]
    a(md_table(fr[["unit_id", "family_class", "fragment_flag", "override_basis", "partner_status", "fragment_partners", "fragment_evidence", "r2_model"]]))
    a("")
    a("## 7. Published records: annotated form, transcript form and placement")
    a("")
    a(md_table(CR[["accession", "mol_type", "annotated_cds_form", "transcript_form_supported", "split_or_single_contig_tsol_wbps",
                   "split_or_single_contig_tsol_mex", "verification_level"]]))
    a("")
    ist = CR[CR.annotated_start_check.astype(str).str.contains("internal Met")]
    a(f"Annotated start codons that are internal Mets of an upstream exon (annotated_start_check): {len(ist)} record(s): " +
      "; ".join(f"{r.accession}: {r.annotated_start_check}" for r in ist.itertuples()))
    a("")
    a("## 8. Requests to other owners")
    a("")
    a(f"* `membership_change_requests.tsv`: {len(MCR)} requested changes (frozen membership, egg-specific secreted set, "
      "integrated tables; not edited here): " + "; ".join(f"{t}: {n}" for t, n in MCR.groupby("table").size().items()) + ".")
    if "status_after_final_integration" in MCR.columns:
        a("* Decided by the final integration (membership freeze 2; reviews/round2/implementation/final_integration_parts/"
          "membership_change_decisions.tsv): " + "; ".join(f"{k.split(':')[0]}: {n}" for k, n in
                                                         MCR.status_after_final_integration.astype(str).str.split(":").str[0]
                                                         .str.split(" ").str[0].value_counts().sort_index().items()) + ".")
    a(f"* `r2_downstream_consumers.tsv`: {int(DC.now_wrong.astype(str).eq('True').sum())} lines in {DC[DC.now_wrong.astype(str) == 'True'].file.nunique()} files "
      "outside this directory carry a now-wrong signal-peptide / GPI statement for TsM_000120000 or outdated hybrid wording for TsM_000334200 (list only).")
    a("")
    a("## 9. Not decided / limitations")
    a("")
    a("* Junctions are proven only where an EST, a published cDNA / gene record or junction-spanning RNA-seq reads exist AND the "
      "contig pairing passes the colinearity test. Read pairs and soft clips never link units (contig_link_note only). Egg-only "
      "read pairs are not used (genomic DNA dominates egg coverage).")
    a("* Colinearity rests on whole-contig asm10 alignments with --secondary=no: a tsol_wbps region that is a collapsed copy "
      "is placed at one other-assembly locus only; a continuation in tsol_hua / tsol_pun (other isolates) at 99-99.7 % may be "
      "an allele or a close paralogue.")
    a("* Probable fragments from a continuation in another assembly (basis b) are not modelled unless an mRNA / EST on that "
      "contig extends the model's last exon (r2_completion_attempts.tsv); 5'-open models are not completed.")
    a("* TsM_001033600: the exons beyond the contig_02359 end follow paralogue-level ESTs (98.3 %) on tsol_mex MIEF01007566.1 "
      "(canonical splice sites, clean ORF): unresolved, not a protein prediction.")
    a("* The TSO45-1 gene (L119 + TsM_000501100) cannot be built from tsol_wbps: exon 3 lies partly in a 166-nt assembly gap; "
      "its A-form protein exists only in the published records; only the C-form transcript is modelled. contig_04413 has no "
      "same-locus placement in tsol_mex (97.3 %).")
    a("* Fragments flagged 'possible' are contig-edge truncated models without partner evidence.")
    a("* Copies: models are a lower bound for copies at collapsed loci; dosage is not computed here (results/read_based/).")
    (O / "R2_GENE_MODELS_REPORT.md").write_text("\n".join(L_) + "\n")


if __name__ == "__main__":
    main()
