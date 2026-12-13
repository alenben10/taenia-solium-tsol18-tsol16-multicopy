#!/usr/bin/env python3
"""Round 2 grading, step 4: re-grade every unit with the cross-contig evidence (S2-03 / S2-04), fix-back version
(assembly colinearity as arbiter, F1-F6 of the lead review).

Reads round-1 tables (model_selection, model_intron_evidence, model_integrity, intermediate/models_all; through
gmlib.read_round1), the frozen membership (workflow/lib/family_membership.py: config/frozen/family_membership.tsv,
tag tsol_wbps; read only), the round-2 tables
of e10-e12 and the bundle (incl. contig_colinearity.tsv). Writes (results/integrated/gene_models/):
  r2_definitions.tsv (written FIRST: the rules applied below), r2_model_evidence_classes.tsv (95 rows),
  r2_hybrid_and_read_corrected_checks.tsv, r2_gene_groups.tsv, r2_gene_complement_statement.tsv,
  r2_cdna_records.tsv, membership_change_requests.tsv, r2_downstream_consumers.tsv, r2_old_vs_new_classes.tsv,
  r2_key_numbers.tsv, r2_contig_edge_reconciliation.tsv
"""
import re
import sys
from collections import defaultdict
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
import gmlib as G  # noqa: E402
import r2lib as L  # noqa: E402

sys.path.insert(0, str(G.ROOT / "workflow" / "lib"))
import family_membership as FM  # noqa: E402

EDGE_DIST = 300            # an open model end within 300 bp of a contig end = contig-edge truncated
CLASSES = ["RNA_supported_complete", "RNA_supported_partial", "homology_only", "contradicted",
           "fragment_of_gene_split_across_contigs", "single_exon_not_assessable"]
FLAGS = ["proven_by_transcript", "probable", "possible_contig_edge_only", "none"]
SPLIT_TYPES = {"cDNA_split", "cDNA_short_terminal_piece", "EST_split", "EST_short_terminal_piece", "genomic_record_split"}
SEVEN = ["TsM_000303600", "TsM_000385700", "TsM_000551300", "TsM_000912200", "TsM_001003000", "TsM_001033500",
         "TsM_001066600"]
OAF = ["OAF_member", "OAF_oncA_mixed"]
SL = L.SAME_LOCUS_ID

DEFS = [
    ("r2_evidence_class", "RNA_supported_complete", "Within-contig: every intron of the unit's model RNA_supported (round-1 rule: >= 2 unique spliced fragments in >= 1 library, an exact EST splice or an exact published-cDNA splice; not contradicted), complete ORF (ATG ... stop) and not model_unresolved. Round-1 RNA_supported with a complete ORF maps here."),
    ("r2_evidence_class", "RNA_supported_partial", "Within-contig: >= 1 intron RNA_supported but not all, or all supported with an incomplete ORF or a read conflict (model_unresolved). Round-1 RNA_partially_supported, and RNA_supported without a complete ORF, map here."),
    ("r2_evidence_class", "homology_only", "Within-contig: no intron with RNA evidence. Round-1 homology_only maps here."),
    ("r2_evidence_class", "contradicted", "Within-contig: >= 1 intron contradicted_by_RNA (expression team's competing-junction rule). Round-1 contradicted_by_RNA maps here."),
    ("r2_evidence_class", "single_exon_not_assessable", "Within-contig: the model has no intron. Round-1 not_assessable_single_exon maps here."),
    ("r2_evidence_class", "fragment_of_gene_split_across_contigs", "OVERRIDES the within-contig class only if (a) a transcript or genomic record at same-locus identity (>= 98.5 % on the unit's side) shows coding sequence of the gene on another tsol_wbps contig through a link that passes the colinearity test (verdict supports_cross_contig_transcript), or beyond the unit's contig end (verdict paralog_exon_cross-hit_true_partner_not_in_tsol_wbps with the unit on the true-locus side, or query_runs_off_contig_end) - i.e. fragment_flag proven_by_transcript; or (b) the model lacks a start or a stop codon within 300 bp of a contig end AND another assembly carries that contig end colinearly (>= 99 % over the last 1 kb) on one contig that continues >= 100 bp beyond it (fragment_flag probable with override_basis b). Read pairs and soft clips never override a class. The within-contig class is kept in r2_within_contig_class."),
    ("r2_within_contig_class", "rule", "The class of the model that now stands for the unit (r2_model) on its own contig, by the five within-contig rules above. For a withdrawn / replaced model it is the class of the replacing fragment on the unit's contig."),
    ("same_locus_identity", f">= {SL}", "A transcript / genomic record block at >= 98.5 % identity to a tsol_wbps contig is taken as the same locus (Sanger ESTs carry ~1 % errors); 97-98.5 % = paralogue-level (the family's paralogues differ by >= 1.5-3 %); < 97 % = paralogue."),
    ("colinearity", f">= {L.COLIN_ID}", "A tsol_wbps block is colinear with another assembly's contig C if the block +- 150 bp of flank (intron / UTR sequence, clipped to the contig) is aligned to C (minimap2 -x asm10 whole-contig alignment, bundle contig_colinearity.tsv) at >= 99 % identity over >= 90 % of the window, onto C's coordinates of the same transcript block (+- 200 bp). tsol_mex (another assembly of the same Mexican isolate) is the arbiter; tsol_hua / tsol_pun are used when tsol_mex has no single-contig placement."),
    ("verdict", "supports_cross_contig_transcript", "Transcript rows: both sides >= 97 % identity, >= 20 nt each, canonical splice dinucleotides at the breakpoint (GT-AG / GC-AG / AT-AC, either orientation; slid over <= 12 nt of query overlap), no contig in any of the 4 assemblies carries both sides with > 1 % more identity and >= 3 more matching bases on one side, AND the colinearity test of the contig pair passes: both sides >= 98.5 % (pair best) and either no other assembly carries any of the pair's transcripts on one contig at >= 98.5 % on both sides, or both tsol_wbps blocks are colinear with that contig. Gene records: blocks end within 20 bp of contig ends (assembly gap) + the same test. Junction-spanning reads: >= 2 fragments at a junction whose transcript rows pass. Runs-off rows: >= 30 nt of the query beyond a contig end the alignment reaches (<= 20 bp), unit side >= 98.5 % and colinear with the other assembly's single-contig placement where one exists."),
    ("verdict", "paralog_exon_cross-hit_true_partner_not_in_tsol_wbps", "A transcript split between tsol_wbps contigs A and B where only one side is the transcript's locus: either the other side is only paralogue-level (< 98.5 %), or another assembly carries the transcript on one contig C and only one block is colinear with C. The unit on the true-locus side is a fragment whose partner is not assembled in tsol_wbps (complete / continuing on C); the unit on the other side is untouched (a paralogous copy with a similar or identical exon). Junction-spanning RNA-seq fragments at such a junction prove the spliced transcript, not the contig pairing."),
    ("verdict", "compatible_paralog_cross-hit", "One side < 97 % identity, a single contig (any assembly) carries both sides with > 1 % more identity, neither block colinear with the other assembly's single-contig placement, or (runs-off rows) unit side < 98.5 %: not evidence of a split gene in tsol_wbps."),
    ("verdict", "contig_link_only", "RNA-seq read pairs (>= 5 unique fragments, MAPQ >= 10, >= 2 non-egg libraries, mate at a family feature / both reads within 1 kb of contig ends / contig pair joined by a transcript row) or soft-clip groups (>= 2 reads, clipped part >= ~25 nt placed uniquely at >= 98 %, e-value <= 1e-5) linking two contigs. Never merge units into a gene group and never set a fragment flag or override a class: kept as contig_link_note, with the tsol_mex order of the two contigs (tsol_mex_order) where it explains them (adjacent contigs of one array / one locus)."),
    ("verdict", "noise", "Anything else (non-canonical splice sites, side < 20 nt, same-contig second alignments, low-complexity / repeat-hub mates, egg-only read pairs, fewer than the minimum reads)."),
    ("fragment_flag", "proven_by_transcript", "Rule (a) above: a same-locus transcript / genomic record (verdict supports_cross_contig_transcript with the unit on a same-locus side; or paralog_exon_cross-hit_true_partner_not_in_tsol_wbps with the unit on the true-locus side; or query_runs_off_contig_end supporting) shows coding sequence of the unit's gene beyond its exons on another contig or beyond the contig end. 'Coding': the record's annotated CDS lies on both sides / beyond the end, or (EST / mRNA without CDS on that side) the unit's model is open (no start / no stop) toward the junction, or the link passes the colinearity test with a GenBank cDNA / EST between two unit-bearing or contig-bearing tsol_wbps contigs. Genomic records need their CDS on both sides."),
    ("fragment_flag", "probable", "Not proven; the model is truncated at a contig end (no start or no stop codon with the open end <= 300 bp from the contig end) AND either another assembly carries that end colinearly and continues beyond it (override_basis b), or a paralogue-level transcript (97-98.5 %) links the unit's open end to further exons (override_basis none: within-contig class kept)."),
    ("fragment_flag", "possible_contig_edge_only", "Not proven or probable; the model is contig-edge truncated (open end <= 300 bp from a contig end, or round-1 model_integrity.tsv contig_edge_partial = True) and no other assembly / transcript shows a continuation. Partner unknown."),
    ("fragment_flag", "none", "None of the above."),
    ("override_basis", "rule", "a = proven by a same-locus transcript (F2 a); b = contig-end truncation + colinear continuation in another assembly (F2 b); none = flag without class override (paralogue-level transcript only, or no flag)."),
    ("partner_status", "rule", "Per partner of a proven / probable fragment (';'-separated): partner_model_in_tsol_wbps(<unit>) = the gene continues into another unit's model; partner_contig_in_tsol_wbps_without_model(<contig:range>) = it continues on a tsol_wbps contig without a family model; partner_not_assembled_in_tsol_wbps(complete_on <assembly:contig>) = the continuation is not assembled in tsol_wbps and the gene is complete on that other-assembly contig (completed model built, or a complete published CDS placed there); partner_not_assembled_in_tsol_wbps(continues_on <assembly:contig>) = continuation shown but not modelled; unknown = possible flags and paralogue-level-only links."),
    ("fragment_partners", "rule", "Partner units (round-1 unit ids), partner contigs (contig_only:<contig:range>) and other-assembly continuations (other_assembly:<assembly:contig:range>) of the evidence rows that set the flag."),
    ("colinearity_check", "rule", "For every unit with a proven / probable flag: what tsol_mex / tsol_hua / tsol_pun show for the unit's contig and its partner contigs (whole-contig placement, coordinates, identity), whether the transcript lies on one contig there, and the continuation beyond an open contig end."),
    ("contig_link_note", "rule", "Read-pair / soft-clip links of the unit's contig (verdict contig_link_only) with the tsol_mex order of the two contigs; descriptive only."),
    ("assembly_discordance", "rule", "The unit's model span is placed on >= 2 different tsol_mex contigs (asm10 alignments >= 200 bp): the locus spans a region assembled differently in tsol_mex (possible tsol_wbps misjoin or collapsed array copy)."),
    ("gene_group_id", "rule", "Units joined by links that pass the colinearity test (verdict supports_cross_contig_transcript of a transcript / record, units on both sides at same-locus identity) share a gene group (connected components). Read pairs, soft clips, paralogue-level links and continuations in other assemblies never merge units."),
    ("model_withdrawn", "rule", "yes: an automatic (hybrid / read-corrected) model whose defining junction lacks RNA support or whose start / end is contradicted by cross-contig transcripts; listed in r2_withdrawn_models.tsv with the replacing model. 'no: superseded_by_joined_model' / 'no: represented by' = annotated model kept as coordinates, the gene-level model is a joined / completed model. Catalogue (WBPS / curated / locus) models are never withdrawn here; contradicted ones are not presented as protein predictions."),
    ("protein_prediction_status", "complete_protein", "The r2_model has a complete ORF, is not a fragment (or is a complete joined / completed model whose joins and exons beyond the contig end rest on same-locus transcripts), is not contradicted and not model_unresolved."),
    ("protein_prediction_status", "fragment_no_protein_prediction", "The unit is a fragment (proven / probable with class override) without a complete gene-level model, or its r2_model is a fragment / partial model: its translation is not a protein prediction; no signal-peptide / GPI call."),
    ("protein_prediction_status", "unresolved", "Contradicted, model_unresolved, incomplete ORF without fragment evidence, a joined model whose N-terminus is not decided, or a model completed from another assembly with an exon structure taken from paralogue-level transcripts: not presented as a protein prediction."),
    ("annotated_cds_form", "A-type (two FnIII)", "Translation of the record's annotated CDS carries >= 2 OAF FnIII units (module-10 classifier), as the TSO45 A forms / 45W (Gauci & Lightowlers 2001)."),
    ("annotated_cds_form", "B-type (one FnIII)", "Exactly 1 OAF unit and nearest named type not 18K / 16K."),
    ("annotated_cds_form", "single-domain 18K/16K", "Exactly 1 OAF unit of named type 18K or 16K (TSOL18 / TSOL16 / HP6 / TS18-type records)."),
    ("annotated_cds_form", "C-type (no FnIII)", "No OAF unit; family_associated tail only (TSO45 C forms: signal-peptide exon spliced to the last exon)."),
    ("annotated_cds_form", "no_family_unit", "No OAF / oncA unit in the translation and not family-associated."),
    ("annotated_cds_form", "partial_CDS_no_unit_detectable", "The record's CDS is annotated partial (< or >) and its translation carries no unit (e.g. the 212-bp Tso31 isolate amplicons MK421576-85): no form assigned."),
    ("transcript_form_supported", "rule", "The gene form the record supports as a transcript: the unit order of the joined / partial / completed model it supports (intermediate/r2_model_catalogue.tsv supporting_transcripts), else its annotated CDS form. Differs from annotated_cds_form for a 5'-truncated cDNA whose annotated 'complete cds' starts at an internal Met (annotated_start_check)."),
    ("annotated_start_check", "rule", "For mRNA records with a CDS: the genome position of the annotated start codon (through the record's same-locus block on tsol_wbps) and whether it lies inside a CDS exon of a tsol_wbps model (WBPS / curated / locus model) that reads it in the same frame upstream of a splice donor: then the 'complete cds' starts at an internal Met of an upstream exon of a 5'-truncated cDNA."),
    ("split_or_single_contig", "rule", "Per assembly, on the best chain (the alignment with most query nt in blocks >= 95 % identity; else the best alignment, marked paralogue-level) plus accepted second-pass pieces (>= 15 nt, unique best hit >= 95 %) on other contigs: single_contig(<contig> nt a-b) / split(<contig> nt a-b (identity) + ...) / runs_off_contig_end(nt a-b of L on <contig>, which ends there; rest: placement or 'not placed') / partial / not_aligned. Secondary hits of paralogues are not counted."),
    ("complement", "annotated gene models carrying OAF units", "WBPS19 gene models of the frozen membership (config/frozen/family_membership.tsv, tag tsol_wbps, in_OAF: OAF_member + OAF_oncA_mixed). Not a gene count: collapsed loci (read depth > 1) mean more copies than models (dosage: results/read_based/), and fragments mean fewer genes than models."),
    ("selection_of_ESTs", "examined", "Every T. solium EST (data/rnaseq/est/tsol_est.fa, 74,730) with an alignment of the genome-wide minimap2 PAF within 1 kb of a family unit or final-family locus; re-aligned to the four assemblies with --cs, unaligned query pieces >= 15 nt searched with blastn-short (r2_est_examination.tsv)."),
    ("E5_round2_model_columns", "final integration (freeze 2)", "For the units whose selected model changed in round 2 (r2_model differs from the round-1 selection), the member table and the module-11 plug-in tables describe the ROUND-2 model: model_evidence_class = 'round2:' + r2_evidence_class (six-class vocabulary, never pooled with the round-1 intron classes); model_support_strength = round2_unit_grade; model_evidence_sources = round2_evidence:<evidence ids of r2_cross_contig_evidence.tsv>; needs_manual_review = yes; model_unresolved unless a complete protein; intron counts NA; integrity = the e05 criterion on the round-2 model (start Met, stop, module-10 LOCUS flags kept, defining unit, contig-edge partial if open at an edge, plus round2_protein_prediction_status when not a complete protein). e17_r2_plugin_tables.py writes the plug-in tables; round-1 versions in intermediate/round1__*."),
    ("library_caveat", "SAMN00168559", "ESTs of the 'cysticerca' library SAMN00168559 (caveat_library = yes) are used for structure only, not for stage."),
]


class UnitExons:
    def __init__(self, S):
        self.ex = {}
        for r in S.itertuples():
            for a, b in G.exons_from_str(r.cds_exons):
                self.ex.setdefault(r.contig, []).append((a, b, r.unit_id))

    def near(self, contig, a, b, flank=300):
        return sorted({u for s, e, u in self.ex.get(contig, []) if a <= e + flank and b >= s - flank})


def split_units(v):
    return [] if (not isinstance(v, str) or v in ("none", "NA", "")) else v.split(";")


def short(c):
    return str(c).replace("pathogen_TSM_", "")


def whole_contig_placement(COL, contig, asm):
    """largest asm10 alignment of a tsol_wbps contig on assembly asm: 'contig (len) = target:t1-t2 (ident; q1-q2)'."""
    g = COL.fw.get(contig)
    if g is None:
        return f"{short(contig)}: not in the colinearity set"
    g = g[g.target_assembly == asm]
    if g.empty:
        return f"{short(contig)}: not aligned to {asm}"
    r = g.sort_values(["alen", "target"], ascending=[False, True]).iloc[0]
    L0 = COL.L.get(contig, int(r.qlen))
    extra = len(g[(g.alen >= 300) & (g.target != r.target)])
    return (f"{short(contig)} ({L0} bp) = {r.target}:{int(r.t1)}-{int(r.t2)} ({r.strand}; identity {r.identity}; contig nt "
            f"{int(r.q1)}-{int(r.q2)})" + (f" + {extra} other {asm} contig(s)" if extra else ""))


def request_status(r) -> str:
    """what the final integration did with a membership change request (decisions: reviews/round2/implementation/
    final_integration_parts/membership_change_decisions.tsv); read from the current state, so a regenerated table
    reports the state it sees"""
    fz = FM.load("tsol_wbps")
    fid = FM.freeze_id()
    gid = r.key.split("gene_id=")[-1] if "gene_id=" in r.key else ""
    if r.table.startswith("results/antigen_family/"):
        if "fragment_flag" in r.column:
            if "fragment_flag" in fz.columns and gid in set(fz.gene_id):
                return f"applied_as_annotation: frozen gene table column fragment_flag ({fid}); module-10 table unchanged"
            return "open"
        if {"gene_level_unit_order_r2", "canonical_small_antigen_r2"} <= set(fz.columns):
            if r.column == "canonical_small_antigen":
                return (f"applied_as_annotation: frozen column canonical_small_antigen_r2 ({fid}); module-10 per-model value "
                        f"unchanged (it describes the annotated protein)")
            return (f"applied_as_annotation: gene-level reading in frozen columns gene_level_*_r2 ({fid}); per-model "
                    f"module-10 column unchanged (it describes the annotated protein and feeds the unit-level rule)")
        return "open"
    if r.table.startswith("results/host_interface/"):
        cur = str(r.current_value)
        return ("applied (module 14 fragment rule, frozen sp_gpi_topology_call_r2)" if
                cur.startswith(("not_called_fragment", "absent")) else "open")
    if r.table.startswith("results/integrated/"):
        return ("applied at the next module-11 run: plug-in rows model_selection.tsv / model_features_all.tsv of "
                "r2:TsM_000120000:3prime_fragment_FnIII_tail (sp_call / gpi_call / topology_class not_called_fragment)")
    return "open"


def main():
    G.write_tsv(pd.DataFrame(DEFS, columns=["item", "value", "definition"]), "r2_definitions.tsv")
    S = G.read_round1("model_selection.tsv")
    MI = G.read_round1("model_integrity.tsv").set_index("unit_id")
    MA = G.read_round1("intermediate/models_all.tsv").set_index("model_id")
    IE = G.read_tsv(G.OUT / "model_intron_evidence.tsv")
    X = G.read_tsv(G.OUT / "r2_cross_contig_evidence.tsv")
    CAT = G.read_tsv(G.OUT / "intermediate/r2_model_catalogue.tsv").set_index("model_id")
    FE = G.read_tsv(G.OUT / "r2_changed_model_features.tsv").set_index("model_id")
    W = G.read_tsv(G.OUT / "r2_withdrawn_models.tsv")
    CL = dict(zip(*[G.read_tsv(L.BUNDLE / "contig_lengths.tsv")[c] for c in ("contig", "length")]))
    COL = L.Colinearity(G.read_tsv(L.BUNDLE / "contig_colinearity.tsv"), CL)
    REC_ALL = G.read_tsv(L.BUNDLE / "genbank_records_all_tsol.tsv").set_index("accession")
    UX = UnitExons(S)
    units = list(S.unit_id)
    Sx = S.set_index("unit_id")

    # ------------------------------------------------ contig edges / truncation (which end is open)
    edge = {}
    for r in S.itertuples():
        ex = G.exons_from_str(r.cds_exons)
        lo, hi = ex[0][0], ex[-1][1]
        clen = int(CL.get(r.contig, MA.loc[r.model_selected, "contig_length"]))
        m = MA.loc[r.model_selected]
        has_start, has_stop = bool(m.has_start_met), bool(m.has_stop)
        five, three = (lo - 1, clen - hi) if r.strand == "+" else (clen - hi, lo - 1)
        side5, side3 = ("left", "right") if r.strand == "+" else ("right", "left")
        open_ends = []
        if not has_start and five <= EDGE_DIST:
            open_ends.append(("5p", side5))
        if not has_stop and three <= EDGE_DIST:
            open_ends.append(("3p", side3))
        r1edge = str(MI.contig_edge_partial.get(r.unit_id, "False")) == "True"
        edge[r.unit_id] = dict(contig_length=clen, dist_left=lo - 1, dist_right=clen - hi, dist_5p=five, dist_3p=three,
                               has_start=has_start, has_stop=has_stop, open_ends=open_ends,
                               edge_truncated=bool(open_ends or r1edge), r1_contig_edge_partial=r1edge)

    # ------------------------------------------------ completed / joined models per unit
    completed = {}
    for mid, c in CAT.iterrows():
        if str(c.status).startswith("completed_"):
            completed[str(c.unit_ids)] = mid

    # ------------------------------------------------ proven links (rule a)
    proven = defaultdict(set)
    partners = defaultdict(dict)       # unit -> partner label -> partner_status
    plinks = set()
    probable_para = defaultdict(set)   # paralogue-level transcript evidence (probable without override)
    XS = X[X.evidence_type.isin(SPLIT_TYPES)]

    def coding_ok(r, u, toward_b):
        """record CDS on both sides (records) or the unit's model open toward the junction (ESTs / mRNAs without CDS
        annotation on that side)."""
        if r.query_type == "genomic_record":
            return str(r.record_cds_on_both_sides) == "yes"
        if str(r.record_cds_on_both_sides) == "yes":
            return True
        e = edge[u]
        return (not e["has_stop"]) if toward_b else (not e["has_start"])

    for r in XS[XS.verdict == "supports_cross_contig_transcript"].itertuples():
        if r.evidence_type == "genomic_record_split" and str(r.record_cds_on_both_sides) != "yes":
            continue
        ua, ub = split_units(r.units_at_a), split_units(r.units_at_b)
        ca, a1, a2 = L.span_of(r.block_a)
        cb, b1, b2 = L.span_of(r.block_b)
        for side_u, other_u, oc, o1, o2 in ((ua, ub, cb, b1, b2), (ub, ua, ca, a1, a2)):
            for u in side_u:
                proven[u].add(r.evidence_id)
                for v in other_u:
                    if v != u:
                        plinks.add(tuple(sorted((u, v))))
                        partners[u][v] = f"partner_model_in_tsol_wbps({v})"
                if not other_u:
                    lab = f"contig_only:{oc}:{o1}-{o2}"
                    if not any(k.startswith(f"contig_only:{oc}:") for k in partners[u]):
                        partners[u][lab] = f"partner_contig_in_tsol_wbps_without_model({short(oc)}:{o1}-{o2})"
    for r in XS[XS.verdict == "paralog_exon_cross-hit_true_partner_not_in_tsol_wbps"].itertuples():
        ls = str(r.link_status)
        side = "a" if ls.startswith("true_locus_side_a") else ("b" if ls.startswith("true_locus_side_b") else None)
        if side is None:
            continue
        us = split_units(r.units_at_a if side == "a" else r.units_at_b)
        for u in us:
            if not coding_ok(r, u, toward_b=(side == "a")):
                continue
            proven[u].add(r.evidence_id)
            on = str(r.true_partner_on_other_assembly)
            if on not in ("NA", "nan"):
                asm, tg = on.split(":")[:2]
                partners[u][f"other_assembly:{on}"] = ("complete_on" if completed.get(u, "").endswith(f"{asm}_{tg}") else "continues_on", asm, tg)
            else:
                partners[u]["not_assembled:paralogue-level_partner_side"] = "partner_not_assembled_in_tsol_wbps(only a paralogous exon in tsol_wbps)"
    for r in X[(X.evidence_type == "query_runs_off_contig_end") & (X.verdict == "supports_cross_contig_transcript")].itertuples():
        beyond_cds = str(r.record_cds_on_both_sides)
        ls = str(r.link_status)
        for u in split_units(r.units_at_a):
            e = edge[u]
            if not (beyond_cds == "yes" or (beyond_cds in ("NA", "nan") and (not e["has_start"] or not e["has_stop"]))):
                continue
            proven[u].add(r.evidence_id)
            if ls.startswith("continuation_assembled_in_tsol_wbps:"):
                for seg in ls.split(":", 1)[1].split(";"):
                    c, rg = seg.rsplit(":", 1)
                    x, y = map(int, rg.split("-"))
                    vs = [v for v in UX.near(c, x, y) if v != u]
                    for v in vs:
                        plinks.add(tuple(sorted((u, v))))
                        partners[u][v] = f"partner_model_in_tsol_wbps({v})"
                        proven[v].add(r.evidence_id)
                        partners[v][u] = f"partner_model_in_tsol_wbps({u})"
                    if not vs:
                        partners[u][f"contig_only:{c}:{x}-{y}"] = f"partner_contig_in_tsol_wbps_without_model({short(c)}:{x}-{y})"
            elif ls.startswith("continuation_not_assembled_in_tsol_wbps"):
                on = str(r.true_partner_on_other_assembly)
                asm, tg = on.split(":")[:2]
                full = completed.get(u, "").endswith(f"{asm}_{tg}") or (r.query_type != "EST" and beyond_cds == "yes")
                if not any(k.startswith(f"other_assembly:{asm}:{tg}:") for k in partners[u]):
                    partners[u][f"other_assembly:{on}"] = ("complete_on" if full else "continues_on", asm, tg)
            else:
                # beyond part placed in tsol_wbps by the query's own alignments (same-locus identity)
                placed = False
                for mm in re.finditer(r"(pathogen_TSM_[a-z]+_[0-9]+):([0-9;\-]+)\(([+-]),([0-9.]+)\)", str(r.block_b)):
                    nums = [int(x) for x in re.findall(r"[0-9]+", mm.group(2))]
                    if float(mm.group(4)) >= SL and mm.group(1) != L.span_of(r.block_a)[0] and max(nums) - min(nums) + 1 >= 30:
                        c, x, y = mm.group(1), min(nums), max(nums)
                        vs = [v for v in UX.near(c, x, y) if v != u]
                        placed = True
                        for v in vs:
                            plinks.add(tuple(sorted((u, v))))
                            partners[u][v] = f"partner_model_in_tsol_wbps({v})"
                            proven[v].add(r.evidence_id)
                            partners[v][u] = f"partner_model_in_tsol_wbps({u})"
                        if not vs:
                            partners[u][f"contig_only:{c}:{x}-{y}"] = f"partner_contig_in_tsol_wbps_without_model({short(c)}:{x}-{y})"
                if not placed:
                    partners[u]["not_assembled:unplaced"] = "partner_not_assembled_in_tsol_wbps(not placed in any assembly at >= 98.5 %)"
    # junction-spanning RNA-seq fragments at passing junctions
    for r in X[(X.evidence_type == "rnaseq_junction_spanning_reads") & (X.verdict == "supports_cross_contig_transcript")].itertuples():
        for u in split_units(r.units_at_a) + split_units(r.units_at_b):
            if u in proven:
                proven[u].add(r.evidence_id)
    # paralogue-level transcripts touching a unit (probable without override, only for contig-edge truncated models)
    for r in X[X.verdict == "compatible_paralog_cross-hit"].itertuples():
        if r.evidence_type not in SPLIT_TYPES | {"query_runs_off_contig_end"}:
            continue
        for u in split_units(r.units_at_a) + split_units(r.units_at_b):
            if edge[u]["open_ends"]:
                ia = float(r.block_a_ident) if pd.notna(r.block_a_ident) else 0
                if ia >= 0.97 or r.evidence_type != "query_runs_off_contig_end":
                    probable_para[u].add(r.evidence_id)

    # ------------------------------------------------ continuation in other assemblies (rule b)
    contin = {}
    for u in units:
        e = edge[u]
        res = []
        for which, side in e["open_ends"]:
            for c in COL.continuation(Sx.loc[u, "contig"], side):
                if c["ok"]:
                    res.append(dict(c, which=which, side=side))
        contin[u] = res

    def continuation_partner(u, c):
        """partner_status of a continuation (other-assembly contig c beyond the unit's open contig end)."""
        if completed.get(u, "").endswith(f"{c['asm']}_{c['target']}"):
            return f"partner_not_assembled_in_tsol_wbps(complete_on {c['asm']}:{c['target']})"
        a, b = ((c["end_pos"] + 1, min(c["tlen"], c["end_pos"] + 3000)) if c["outward"] > 0 else
                (max(1, c["end_pos"] - 3000), c["end_pos"] - 1))
        segs = COL.map_back(c["asm"], c["target"], a, b)
        first = None
        for lo, hi, wc, wl, wh, idt in (segs if c["outward"] > 0 else segs[::-1]):
            if wc == Sx.loc[u, "contig"]:
                continue
            okw, _ = COL.colinear(wc, wl, wh, c["asm"], c["target"], flank=0)
            if okw:
                first = (lo, hi, wc, wl, wh, idt)
                break
        gap = None
        if first:
            gap = (first[0] - c["end_pos"] - 1) if c["outward"] > 0 else (c["end_pos"] - first[1] - 1)
        if first and gap <= 200:
            vs = [v for v in UX.near(first[2], first[3], first[4], 2000) if v != u]
            if vs:
                return f"partner_model_in_tsol_wbps({';'.join(vs)})"
            return f"partner_contig_in_tsol_wbps_without_model({short(first[2])}:{first[3]}-{first[4]} via {c['asm']}:{c['target']})"
        txt = f"continues_on {c['asm']}:{c['target']}; " + (
            f"the first {gap} bp beyond the contig end carry no colinear tsol_wbps contig, then {short(first[2])}:{first[3]}-{first[4]}" if first
            else "no tsol_wbps contig is placed colinearly (asm10, >= 99 %) in the next 3 kb")
        return f"partner_not_assembled_in_tsol_wbps({txt})"

    # ------------------------------------------------ r2 model per unit
    UNIT_MODEL = {"TsM_000120000": "r2:TsM_000120000:3prime_fragment_FnIII_tail",
                  "TsM_000085200": "r2:joined:TsM_000085200+TsM_000120000:GU338867_type",
                  "tsol_wbps:L119": "r2:tsol_wbps:L119:5prime_fragment_SP_FnIII",
                  "TsM_000501100": "r2:TsM_000501100:3prime_fragment"}
    UNIT_MODEL.update(completed)
    withdrawn = dict(zip(W.unit_id, W.model_id)) if len(W) else {}

    # ------------------------------------------------ automatic models: defining junction checks
    hc = []
    for r in S.itertuples():
        for m in [r.model_selected] + [a.split("=")[0] for a in str(r.alternatives).split(";") if a.startswith("revised:")]:
            if not m.startswith("revised:") or m not in MA.index:
                continue
            if ":read_corrected:" in m:
                base = m.split(":read_corrected:")[1]
            else:
                base = f"WBPS:{r.gene_id}" if f"WBPS:{r.gene_id}" in MA.index else None
            own = set(str(MA.loc[m, "introns"]).split(","))
            ref = set(str(MA.loc[base, "introns"]).split(",")) if base in MA.index else set()
            defining = sorted(x for x in own - ref if x and x != "nan")
            ev = IE[(IE.model_id == m)]
            cls = {f"{int(x.intron_start)}-{int(x.intron_end)}": x for x in ev.itertuples()}
            dtxt, all_sup = [], True
            for x in defining:
                e = cls.get(x)
                if e is None:
                    dtxt.append(f"{x}:not_evaluated"); all_sup = False; continue
                dtxt.append(f"{x}:{e.intron_evidence}(RNA-seq pooled unique {int(e.pooled_unique)}; EST {int(e.est_exact_all)}"
                            f" [{e.est_by_library if isinstance(e.est_by_library, str) else 'none'}])")
                all_sup &= e.intron_evidence == "RNA_supported"
            if m not in set(S.model_selected):
                continue
            wd = m in set(W.model_id)
            hc.append(dict(unit_id=r.unit_id, model_id=m, construction=G.model_construction(m, "revised"),
                           reference_model=base or "NA", defining_introns=";".join(dtxt) or "none (same introns, other ends)",
                           defining_introns_all_RNA_supported=all_sup,
                           decision=("withdrawn" if wd else ("kept" if all_sup else "kept_unsupported_defining_junction")),
                           reason=(W.set_index("model_id").reason.get(m) if wd else
                                   ("every defining intron RNA-supported; no cross-contig evidence against its ends" if all_sup
                                    else "defining intron without RNA support"))))
    G.write_tsv(pd.DataFrame(hc), "r2_hybrid_and_read_corrected_checks.tsv", sort=["unit_id", "model_id"])

    # ------------------------------------------------ notes: read links, assembly discordance, paralogous copies
    link_note = defaultdict(list)
    for r in X[X.verdict == "contig_link_only"].itertuples():
        ca, a1, a2 = L.span_of(r.block_a)
        cb, b1, b2 = L.span_of(r.block_b)
        us = set(split_units(r.units_at_a)) | set(split_units(str(r.units_loci_a)))
        for u in us & set(units):
            kind = "read pairs" if r.evidence_type == "rnaseq_mate_pair_group" else "soft-clipped reads"
            link_note[u].append(f"{r.evidence_id} {kind} {short(ca)}:{a1}-{a2} <-> {short(cb)}:{b1}-{b2} "
                                f"({int(r.n_reads_total)}); tsol_mex: {str(r.tsol_mex_order).replace('pathogen_TSM_', '')}")
        for u in (set(split_units(r.units_at_b)) | set(split_units(str(r.units_loci_b)))) & set(units) - us:
            kind = "read pairs" if r.evidence_type == "rnaseq_mate_pair_group" else "soft-clipped reads"
            link_note[u].append(f"{r.evidence_id} {kind} {short(cb)}:{b1}-{b2} <-> {short(ca)}:{a1}-{a2} "
                                f"({int(r.n_reads_total)}); tsol_mex: {str(r.tsol_mex_order).replace('pathogen_TSM_', '')}")
    discord = {}
    for r in S.itertuples():
        ex = G.exons_from_str(r.cds_exons)
        lo, hi = ex[0][0], ex[-1][1]
        g = COL.fw.get(r.contig)
        if g is None:
            continue
        g = g[(g.target_assembly == "tsol_mex") & (g.alen >= 200) & (g.q1 <= hi) & (g.q2 >= lo)]
        if g.target.nunique() >= 2:
            discord[r.unit_id] = ("locus spans a region assembled differently in tsol_mex (possible tsol_wbps misjoin or "
                                  "collapsed array copy): " + "; ".join(
                                      f"{short(r.contig)}:{int(x.q1)}-{int(x.q2)} -> {x.target}:{int(x.t1)}-{int(x.t2)} ({x.identity})"
                                      for x in g.sort_values("q1").itertuples()))
    para_note = {}
    for r in XS[XS.verdict == "paralog_exon_cross-hit_true_partner_not_in_tsol_wbps"].itertuples():
        ls = str(r.link_status)
        side = "a" if ls.startswith("true_locus_side_a") else ("b" if ls.startswith("true_locus_side_b") else None)
        if side is None:
            continue
        true_u = split_units(r.units_at_a if side == "a" else r.units_at_b)
        oth_u = split_units(r.units_at_b if side == "a" else r.units_at_a)
        blk, idt = (r.block_b, r.block_b_ident) if side == "a" else (r.block_a, r.block_a_ident)
        for v in oth_u:
            if v in para_note or v in true_u:
                continue
            c, x, y = L.span_of(blk)
            # the paralogous exon: the unit's own exon overlapping the block
            ex = [(a, b) for a, b in G.exons_from_str(Sx.loc[v, "cds_exons"]) if a <= y and b >= x]
            exs = f"{short(c)}:{ex[0][0]}-{ex[0][1]}" if ex else f"{short(c)}:{x}-{y}"
            tail = "tail " if ex and ex[0] == (G.exons_from_str(Sx.loc[v, "cds_exons"])[-1] if Sx.loc[v, "strand"] == "+" else G.exons_from_str(Sx.loc[v, "cds_exons"])[0]) else ""
            on = str(r.true_partner_on_other_assembly)
            identical = "identical" if float(idt) >= 0.999 else f"{float(idt) * 100:.1f} % identical"
            para_note[v] = (f"paralogous copy; its {tail}exon {exs} is {identical} (transcript block {short(blk)}) to the "
                            f"{tail}exon of the {'+'.join(true_u) or 'contig_only'} gene"
                            + (f" ({on.replace(':', ' ', 1)})" if on not in ("NA", "nan") else "")
                            + f"; transcripts joining it to {'+'.join(true_u)} fail the colinearity test (r2_cross_contig_evidence.tsv)")

    # ------------------------------------------------ classes
    def within(cls, complete, unresolved):
        if cls == "RNA_supported":
            return "RNA_supported_complete" if (complete and not unresolved) else "RNA_supported_partial"
        return {"RNA_partially_supported": "RNA_supported_partial", "homology_only": "homology_only",
                "contradicted_by_RNA": "contradicted", "not_assessable_single_exon": "single_exon_not_assessable"}[cls]

    rows = []
    for r in S.itertuples():
        u = r.unit_id
        e = edge[u]
        r2m = UNIT_MODEL.get(u, r.model_selected)
        if r2m in CAT.index and CAT.loc[r2m, "status"].startswith("fragment"):
            wc = "RNA_supported_partial"
        else:
            wc = within(r.model_evidence_class, str(r.complete_orf) == "True", str(r.model_unresolved) == "True")
        ok_cont = contin[u]
        if u in proven:
            flag, basis = "proven_by_transcript", "a"
            ps = []
            for k, v in sorted(partners[u].items()):
                t = f"partner_not_assembled_in_tsol_wbps({v[0]} {v[1]}:{v[2]})" if isinstance(v, tuple) else v
                if t not in ps:
                    ps.append(t)
            fp = sorted(partners[u])
            ev = sorted(proven[u])
        elif ok_cont:
            flag, basis = "probable", "b"
            ps = sorted({continuation_partner(u, c) for c in ok_cont[:1]})
            fp = [f"other_assembly:{c['asm']}:{c['target']}:{c['end_pos']}({c['which']} end continues {c['beyond']} bp, identity {c['ident']})" for c in ok_cont]
            ev = sorted(probable_para.get(u, set()))
        elif u in probable_para:
            flag, basis = "probable", "none"
            ps = ["unknown(paralogue-level transcript only)"]
            fp = []
            for xid in sorted(probable_para[u]):
                xr = X[X.evidence_id == xid].iloc[0]
                for blk, us in ((xr.block_a, xr.units_at_a), (xr.block_b, xr.units_at_b)):
                    if u not in split_units(us):
                        c, x1, x2 = L.span_of(blk)
                        if c.startswith("pathogen_TSM"):
                            fp.append(f"contig_only:{c}:{x1}-{x2}(paralogue-level)")
            fp = sorted(set(fp)) or ["paralogue-level transcript beyond the contig end (not placed)"]
            ev = sorted(probable_para[u])
        elif e["edge_truncated"]:
            flag, basis, ps, fp, ev = "possible_contig_edge_only", "none", ["unknown"], [], []
        else:
            flag, basis, ps, fp, ev = "none", "none", [], [], []
        override = basis in ("a", "b")
        r2c = "fragment_of_gene_split_across_contigs" if override else wc
        # protein status
        if r2m in CAT.index:
            pps = CAT.loc[r2m, "protein_prediction_status"]
        elif override:
            pps = "fragment_no_protein_prediction"
        elif wc == "contradicted" or str(r.model_unresolved) == "True" or str(r.complete_orf) != "True":
            pps = "unresolved"
        else:
            pps = "complete_protein"
        if u in withdrawn:
            wd = f"yes: {withdrawn[u]} withdrawn (r2_withdrawn_models.tsv)"
        elif r2m in CAT.index and CAT.loc[r2m, "status"].startswith("joined_"):
            wd = (f"no: superseded_by_joined_model ({r.model_selected} kept as coordinates"
                  + ("; joined model 5' end unresolved)" if "unresolved" in CAT.loc[r2m, "status"] else ")"))
        elif r2m != r.model_selected:
            wd = f"no: represented by {r2m} ({r.model_selected} kept as coordinates)"
        else:
            wd = "no"
        # colinearity check (units with a proven / probable flag)
        cc = "NA"
        if flag in ("proven_by_transcript", "probable"):
            parts = []
            contigs = [r.contig] + sorted({k.split(":")[1] for k in fp if k.startswith("contig_only:")} |
                                          {Sx.loc[k, "contig"] for k in fp if k in Sx.index} - {r.contig})
            for asm in L.ARBITER_ORDER:
                parts.append(f"{asm}: " + "; ".join(whole_contig_placement(COL, c, asm) for c in contigs))
            # transcript placement of the proving rows in the other assemblies
            tx = X[X.evidence_id.isin(ev) & X.evidence_type.isin(SPLIT_TYPES | {"query_runs_off_contig_end"})]
            if len(tx):
                sc = sorted({str(x) for x in tx.single_contig_same_locus_elsewhere if str(x) not in ("NA", "nan", "")})
                ls = sorted({str(x).split("(")[0] for x in tx.link_status if str(x) not in ("NA", "nan")})
                if not sc:
                    parts.append("transcript rows: paralogue-level only (" + ", ".join(sorted(set(tx["query"].astype(str)))) + ")")
                elif sc == ["none"] and all(x.startswith("passes_F1") for x in ls):
                    parts.append("transcript(s) lie on one contig in no other assembly at >= 98.5 %: same split in all four assemblies")
                else:
                    parts.append("single-contig placements of the transcript(s): " + "; ".join(sc) + "; link status: " + "; ".join(ls))
            for c in ok_cont:
                parts.append(f"{c['which']} end continues on {c['asm']}:{c['target']} beyond {c['end_pos']} for {c['beyond']} bp "
                             f"(terminal 1 kb identity {c['ident']})")
            cc = " | ".join(parts)
        ch = []
        if r2m != r.model_selected:
            ch.append(f"model {r.model_selected} -> {r2m}")
        rc = within(r.model_evidence_class, str(r.complete_orf) == "True", str(r.model_unresolved) == "True")
        if r2c != rc:
            ch.append(f"class {r.model_evidence_class} -> {r2c}")
        if flag != "none":
            ch.append(f"fragment_flag {flag}")
        if u in SEVEN:
            ch.append("contradicted model kept as coordinates only; not a protein prediction")
        rows.append(dict(unit_id=u, row_type=r.row_type, gene_id=r.gene_id, locus_ids=r.locus_ids,
                         family_class=r.family_class, contig=r.contig, strand=r.strand,
                         round1_model=r.model_selected, round1_class=r.model_evidence_class,
                         round1_support_strength=r.model_support_strength, round1_complete_orf=r.complete_orf,
                         round1_model_unresolved=r.model_unresolved,
                         r2_model=r2m, r2_evidence_class=r2c, r2_within_contig_class=wc,
                         fragment_flag=flag, override_basis=basis,
                         fragment_partners=";".join(fp) or "none",
                         partner_status=";".join(ps) or "NA",
                         fragment_evidence=";".join(ev) or "none",
                         colinearity_check=cc,
                         contig_link_note=" | ".join(link_note.get(u, [])) or "none",
                         assembly_discordance=discord.get(u, "none"),
                         r2_note=para_note.get(u, "none"),
                         contig_length=e["contig_length"],
                         contig_edge=f"left_end_{e['dist_left']}bp;right_end_{e['dist_right']}bp;5p_end_{e['dist_5p']}bp;3p_end_{e['dist_3p']}bp",
                         open_ends_at_contig_edge=";".join(f"{w}({s})" for w, s in e["open_ends"]) or "none",
                         model_has_start=e["has_start"], model_has_stop=e["has_stop"],
                         contig_edge_truncated=e["edge_truncated"],
                         model_withdrawn=wd, protein_prediction_status=pps,
                         change_vs_round1="; ".join(ch) or "none"))
    U = pd.DataFrame(rows)

    # ------------------------------------------------ gene groups (links that pass the colinearity test only)
    par = {u: u for u in units}

    def f(x):
        while par[x] != x:
            par[x] = par[par[x]]
            x = par[x]
        return x
    for a, b in plinks:
        par[f(a)] = f(b)
    comp = defaultdict(list)
    for u in units:
        comp[f(u)].append(u)
    groups = sorted([sorted(v) for v in comp.values()], key=lambda v: v[0])
    gid = {u: f"GG{i + 1:03d}" for i, c in enumerate(groups) for u in c}
    U["gene_group_id"] = U.unit_id.map(gid)
    G.write_tsv(U, "r2_model_evidence_classes.tsv", sort=["row_type", "unit_id"])
    Ui = U.set_index("unit_id")
    gg = []
    for c in groups:
        sub = Ui.loc[c]
        ev = sorted({x for u in c for x in proven.get(u, set())})
        lk = sorted(f"{a}+{b}" for a, b in plinks if a in c and b in c)
        gg.append(dict(gene_group_id=gid[c[0]], n_units=len(c), units=";".join(c),
                       n_OAF_gene_models=int(((sub.row_type == "gene") & sub.family_class.isin(OAF)).sum()),
                       family_classes=";".join(sorted(set(sub.family_class))),
                       merge_basis=("single_unit" if len(c) == 1 else "transcript_link_passing_colinearity_test"),
                       links=";".join(lk) or "none",
                       fragment_flags=";".join(f"{u}:{Ui.fragment_flag[u]}" for u in c),
                       partner_status=";".join(f"{u}:{Ui.partner_status[u]}" for u in c if Ui.partner_status[u] != "NA") or "NA",
                       proven_evidence=";".join(ev) or "none"))
    GGT = pd.DataFrame(gg)
    G.write_tsv(GGT, "r2_gene_groups.tsv", sort=["gene_group_id"])

    # ------------------------------------------------ complement statement
    # membership through the frozen-membership loader (S3-04; config/frozen/family_membership.tsv)
    PM = FM.oaf_members_frame("tsol_wbps")
    oaf_models = sorted(PM[PM.family_class.isin(OAF)].gene_id)
    FU = FM.load("tsol_wbps")
    cs = []

    def pstat_kind(v):
        v = str(v)
        out = []
        for k in ("partner_model_in_tsol_wbps", "partner_contig_in_tsol_wbps_without_model",
                  "partner_not_assembled_in_tsol_wbps", "unknown"):
            if k in v:
                out.append(k)
        return out or ["NA"]

    def statement(label, ids, basis):
        ids = [i for i in ids if i in Ui.index]
        sub = Ui.loc[ids]
        n = len(ids)
        fl = sub.fragment_flag.value_counts().to_dict()
        merged = n - len({gid[i] for i in ids})
        merges = "; ".join(f"{g}: {'+'.join(sorted(i for i in ids if gid[i] == g))}" for g in sorted({gid[i] for i in ids})
                           if sum(gid[i] == g for i in ids) > 1) or "none"
        bygrade = {}
        for fg in ("proven_by_transcript", "probable", "possible_contig_edge_only"):
            for u in sub[sub.fragment_flag == fg].index:
                for k in pstat_kind(sub.partner_status[u]):
                    bygrade[(fg, k)] = bygrade.get((fg, k), 0) + 1
        cs.append(dict(table_part="per_set_summary", set=label, basis=basis, n_models_or_loci=n,
                       n_fragment_proven_by_transcript=int(fl.get("proven_by_transcript", 0)),
                       n_fragment_probable=int(fl.get("probable", 0)),
                       n_fragment_possible_contig_edge_only=int(fl.get("possible_contig_edge_only", 0)),
                       n_no_fragment_flag=int(fl.get("none", 0)),
                       fragment_flags_by_grade_and_partner_status=";".join(f"{a}|{b}:{v}" for (a, b), v in sorted(bygrade.items())),
                       distinct_genes_lower_bound=n - merged, distinct_genes_upper_bound=n,
                       reasoning=(f"lower bound = {n} - {merged} merge(s) by transcript links that pass the colinearity test "
                                  f"({merges}); fragments whose partner is not assembled in tsol_wbps, is a contig without a "
                                  f"family model or is a gene-less locus do not reduce the count of models; 'possible' flags "
                                  f"(partner unknown) are assumed to be distinct genes. Upper bound = {n}: every model a distinct "
                                  f"gene (see the L084 row: the merged pair may stand for two collapsed genes)."),
                       copies_caveat="collapsed loci (read depth > 1 copy) mean more gene copies than models; dosage per locus: "
                                     "results/read_based/ (not computed here)",
                       wording=f"{n} annotated gene models / loci ({label}); not a gene count"))
    statement("OAF unit-bearing WBPS19 gene models (OAF_member + OAF_oncA_mixed, frozen membership)", oaf_models,
              "frozen membership (config/frozen/family_membership.tsv) tag tsol_wbps, in_OAF")
    statement("oncA_like WBPS19 gene models", sorted(FU[FU.family_class == "oncA_like"].gene_id),
              "frozen membership (config/frozen/family_membership.tsv) tag tsol_wbps, family_class oncA_like")
    statement("family_associated_noFnIII WBPS19 gene models", sorted(FU[FU.family_class == "family_associated_noFnIII"].gene_id),
              "frozen membership (config/frozen/family_membership.tsv) tag tsol_wbps, family_class family_associated_noFnIII")
    statement("gene-less final-family loci with a row (curated / locus model)", sorted(S[S.row_type != "gene"].unit_id),
              "model_selection.tsv row_type locus_without_gene_model")
    statement("all 95 units", units, "model_selection.tsv")
    # row-by-row reasoning for the 42 OAF models
    O = Ui.loc[oaf_models]
    step = []

    def st(k, eff, us, why):
        step.append(dict(table_part="OAF_reasoning_step", set="OAF unit-bearing WBPS19 gene models", step=k, effect_on_count=eff,
                         units=";".join(us) or "none", reasoning=why))
    st("start", f"{len(oaf_models)}", [], f"{len(oaf_models)} annotated gene models carrying OAF units (frozen membership); not a gene count")
    mg = [c for c in groups if sum(u in oaf_models for u in c) > 1]
    for c in mg:
        inside = [u for u in c if u in oaf_models]
        st("merge_by_transcript_link_passing_colinearity", f"-{len(inside) - 1}", inside,
           "parts of one gene in at least one copy: " + "; ".join(f"{u}: {Ui.fragment_evidence[u]}" for u in inside))
    for fg in ("proven_by_transcript", "probable"):
        for kind in ("partner_not_assembled_in_tsol_wbps", "partner_contig_in_tsol_wbps_without_model", "partner_model_in_tsol_wbps", "unknown"):
            us = [u for u in O.index if O.fragment_flag[u] == fg and kind in str(O.partner_status[u])
                  and not any(u in c for c in mg)]
            if us:
                st(f"{fg}|{kind}", "0", us,
                   {"partner_not_assembled_in_tsol_wbps": "fragment: its continuation is not assembled in tsol_wbps (shown on another assembly or by a transcript); the missing part is not one of the 42 models, so the count does not drop",
                    "partner_contig_in_tsol_wbps_without_model": "fragment: continues on a tsol_wbps contig without a family gene model; not one of the 42 models, so the count does not drop",
                    "partner_model_in_tsol_wbps": "fragment whose partner model is outside the 42 (gene-less locus or non-OAF model); the count does not drop",
                    "unknown": "paralogue-level evidence only; partner unknown, assumed distinct"}[kind])
    us = list(O[O.fragment_flag == "possible_contig_edge_only"].index)
    if us:
        st("possible_contig_edge_only", "0 (assumed)", us,
           "contig-edge truncated models without partner evidence: partner unknown. Assumed distinct genes for the lower "
           f"bound; if any two of them were parts of one gene the lower bound would drop by one per pair (at most {len(us) // 2}).")
    lo = len(oaf_models) - sum(len([u for u in c if u in oaf_models]) - 1 for c in mg)
    st("lower_bound", str(lo), [], "distinct genes represented by the 42 models, lower bound under the assumptions above")
    l084 = [u for u in ("TsM_000085200", "TsM_000120000") if u in oaf_models]
    st("upper_bound", str(len(oaf_models)), l084,
       "L084 (TsM_000120000's 3' exons on contig_02710) stands for ~2 collapsed copies (read depth) joined by transcripts to two "
       "different upstream exons: the contig_01079 type (GU338867.1 / GT892870.1, TsM_000085200) and the contig_08084 type "
       "(GT892185.1; its upstream exon(s) not assembled in tsol_wbps). These may be two genes of which only one "
       "(TsM_000085200 + TsM_000120000) has an annotated 5' model; then the 42 models represent 42 distinct genes (upper bound). Copies collapsed "
       "elsewhere add genes that no model represents (results/read_based/).")
    CS = pd.concat([pd.DataFrame(cs), pd.DataFrame(step)], ignore_index=True)
    # unrowed loci
    FL = G.read_tsv(G.OUT / "intermediate/final_family_loci_status.tsv")
    unr = FL[~FL.status.isin(["own_row", "linked_to_family_gene_row"])]
    hit = []
    for l in unr.itertuples():
        ids = X[(X.verdict == "supports_cross_contig_transcript") & (X.units_loci_a.astype(str).str.contains(l.locus, regex=False) |
                                                                     X.units_loci_b.astype(str).str.contains(l.locus, regex=False))]
        if len(ids):
            hit.append(f"{l.locus}:{';'.join(ids.evidence_id)}")
    CS = pd.concat([CS, pd.DataFrame([dict(table_part="per_set_summary",
                                           set="final-family loci without a row (ORF-only fragments, loci without model)",
                                           basis="intermediate/final_family_loci_status.tsv", n_models_or_loci=len(unr),
                                           reasoning="not graded as units (no model); supporting cross-contig evidence touching "
                                                     "them (+-1 kb): " + ("; ".join(hit) or "none"),
                                           copies_caveat="see results/read_based/", wording="loci, not genes")])],
                   ignore_index=True)
    G.write_tsv(CS, "r2_gene_complement_statement.tsv")

    # ------------------------------------------------ contig-edge reconciliation (17 vs our counts)
    LM = G.read_tsv(G.AF / "locus_membership_r1.tsv")
    LM = LM[LM.tag == "tsol_wbps"].set_index("locus")
    FLm = FL.copy()
    FLm["m10_contig_edge"] = FLm.locus.map(LM.contig_edge.astype(str))
    rc = []

    def rr(k, n, how):
        rc.append(dict(count=k, n=n, how_counted=how))
    rr("module10_OAF_final_family_loci_contig_edge", int(((FLm.family_class == "OAF_member") & (FLm.m10_contig_edge == "True")).sum()),
       "final-family OAF_member loci (intermediate/final_family_loci_status.tsv) whose module-10 locus touches a contig edge "
       "(locus_membership_r1.tsv contig_edge = True: locus within module-10's edge distance of a contig end)")
    for stt in sorted(set(FLm.status)):
        rr(f"  of which status {stt}", int(((FLm.family_class == "OAF_member") & (FLm.m10_contig_edge == "True") & (FLm.status == stt)).sum()), "")
    rr("OAF_units_open_model_end_within_300bp", int(sum(bool(edge[u]["open_ends"]) for u in units if Sx.loc[u, "family_class"] in OAF)),
       "units (95) of OAF classes whose selected model lacks a start / stop with that end <= 300 bp from a contig end")
    rr("OAF_units_contig_edge_truncated_incl_round1_flag", int(sum(edge[u]["edge_truncated"] for u in units if Sx.loc[u, "family_class"] in OAF)),
       "as above, or round-1 model_integrity.tsv contig_edge_partial = True")
    for fg in FLAGS[:3]:
        rr(f"all_units_flag_{fg}", int((U.fragment_flag == fg).sum()), "r2_model_evidence_classes.tsv, all 95 units (all classes)")
        rr(f"OAF_units_flag_{fg}", int(((U.fragment_flag == fg) & U.family_class.isin(OAF)).sum()), "r2_model_evidence_classes.tsv, OAF classes")
    n_open = int(sum(bool(edge[u]["open_ends"]) for u in units if Sx.loc[u, "family_class"] in OAF))
    rr("triage_text_17", 17, "triage S2-03 / S2-04 (reviewer 2, section 3.4): '17 OAF loci touch a contig edge'. "
       + (f"Reproduced by OAF_units_open_model_end_within_300bp ({n_open}): units of OAF classes whose selected model is open "
          "(no start / stop) within 300 bp of a contig end. " if n_open == 17 else
          f"Not reproduced exactly (OAF units with an open model end within 300 bp: {n_open}). ")
       + "The module-10 locus flag counts more (first row: it includes complete models close to an end and the ORF-only "
       "locus); the fragment flags count every class and also models without an open end (proven links of complete models, "
       "e.g. TsM_000085200; round-1 contig_edge_partial flags)")
    G.write_tsv(pd.DataFrame(rc), "r2_contig_edge_reconciliation.tsv")

    # ------------------------------------------------ cDNA records (F3)
    REC = REC_ALL[REC_ALL.family_relevant.astype(str) == "True"].reset_index()
    SEG = G.read_tsv(G.OUT / "intermediate/r2_segments.tsv")
    RA = G.read_tsv(G.OUT / "intermediate/r2_record_architecture.tsv")
    B = G.read_tsv(L.BUNDLE / "alignment_blocks.tsv")
    ev_by_query = defaultdict(list)
    for x in X.itertuples():
        for q in str(x.query).split(";") if isinstance(x.query, str) else []:
            ev_by_query[q].append(x.evidence_id)
    GW = G.Genome()

    def placement(acc, qlen, asm):
        b = B[(B["query"] == acc) & (B.assembly == asm) & (B.tp == "P")]
        if b.empty:
            pcs = SEG[(SEG["query"] == acc) & (SEG.assembly == asm) & (SEG.kind == "piece_hit")]
            if pcs.empty:
                return "not_aligned", None
        chains = []
        for aid, g in b.groupby("aln_id"):
            g = g.sort_values("q1")
            hi = g[g.block_ident >= 0.95]
            chains.append((int((hi.q2 - hi.q1 + 1).sum()), int((g.q2 - g.q1 + 1).sum()), aid, g))
        best = sorted(chains, key=lambda x: (-x[0], -x[1], x[2]))[0] if chains else None
        parts = []
        used = set()
        if best:
            g = best[3]
            q1, q2 = int(g.q1.min()), int(g.q2.max())
            used.update(range(q1, q2 + 1))
            idn = float(g.aln_ident.iloc[0])
            parts.append(dict(contig=g.contig.iloc[0], q1=q1, q2=q2, ident=idn, kind="chain",
                              t=(int(g.t1.min()), int(g.t2.max())), strand=g.strand.iloc[0], clen=int(g.contig_len.iloc[0])))
        for p in SEG[(SEG["query"] == acc) & (SEG.assembly == asm) & (SEG.kind == "piece_hit")].itertuples():
            rng = set(range(int(p.q1), int(p.q2) + 1))
            if len(rng - used) >= L.MIN_PIECE and float(p.ident) >= 0.95:
                parts.append(dict(contig=p.contig, q1=int(p.q1), q2=int(p.q2), ident=float(p.ident), kind="piece",
                                  t=tuple(map(int, str(p.exons).split("-")[:2])), strand=p.strand, clen=int(p.contig_len)))
                used |= rng
        # other primary alignments (>= 30 nt, >= 95 %) on other contigs covering uncovered query nt
        for cov, _, aid, g in chains:
            if best and aid == best[2]:
                continue
            hi = g[g.block_ident >= 0.95]
            rng = set()
            for x in hi.itertuples():
                rng |= set(range(int(x.q1), int(x.q2) + 1))
            if len(rng - used) >= 30:
                parts.append(dict(contig=g.contig.iloc[0], q1=min(rng), q2=max(rng), ident=float(g.aln_ident.iloc[0]),
                                  kind="other_alignment", t=(int(g.t1.min()), int(g.t2.max())), strand=g.strand.iloc[0],
                                  clen=int(g.contig_len.iloc[0])))
                used |= rng
        parts.sort(key=lambda x: x["q1"])

        def lab(p):
            lv = "" if p["ident"] >= 0.95 else ", paralogue-level"
            return f"{short(p['contig'])}:{p['t'][0]}-{p['t'][1]} nt {p['q1']}-{p['q2']} ({p['ident'] * 100:.2f} %{lv})"
        contigs = {p["contig"] for p in parts}
        main_p = [p for p in parts if p["kind"] == "chain"]
        if len(contigs) >= 2:
            return "split(" + " + ".join(lab(p) for p in parts) + ")", parts
        if main_p:
            p = main_p[0]
            # runs off a contig end?
            at_left = p["t"][0] <= L.EDGE_REACH + 1
            at_right = p["clen"] - p["t"][1] <= L.EDGE_REACH
            q_left_rest = p["q1"] - 1
            q_right_rest = qlen - p["q2"]
            # query side beyond the contig end
            beyond = []
            if at_left:
                beyond.append(q_left_rest if p["strand"] == "+" else q_right_rest)
            if at_right:
                beyond.append(q_right_rest if p["strand"] == "+" else q_left_rest)
            if beyond and max(beyond) >= 30:
                rest = []
                for oc, _, aid, g in chains:
                    if aid != best[2]:
                        rest.append(f"{short(g.contig.iloc[0])}:{int(g.t1.min())}-{int(g.t2.max())} nt {int(g.q1.min())}-{int(g.q2.max())} "
                                    f"({float(g.aln_ident.iloc[0]) * 100:.1f} %, not colinear: paralogous placement)")
                return (f"runs_off_contig_end(nt {p['q1']}-{p['q2']} of {qlen} on {short(p['contig'])}:{p['t'][0]}-{p['t'][1]} "
                        f"({p['ident'] * 100:.2f} %), which ends there; rest: " + ("; ".join(rest) or "not placed") + ")"), parts
            cov = (p["q2"] - p["q1"] + 1) / qlen
            if cov >= 0.8:
                return f"single_contig({lab(p)}; cov={cov:.2f})", parts
            return f"partial({lab(p)}; cov={cov:.2f})", parts
        return "partial(" + " + ".join(lab(p) for p in parts) + ")", parts

    # annotated start check
    MODELS_BY_CONTIG = defaultdict(list)
    for mid, m in MA.iterrows():
        MODELS_BY_CONTIG[m.contig].append((mid, m.strand, G.exons_from_str(m.cds_exons), m.protein))

    def start_check(acc, cds_spans, parts):
        spans = re.findall(r"([0-9]+)\.\.([0-9]+)", str(cds_spans))
        if not spans or not parts:
            return "NA"
        s0 = int(spans[0][0])
        p = [x for x in parts if x["q1"] <= s0 <= x["q2"] and x["ident"] >= SL]
        if not p:
            return f"annotated start nt {s0} not on a same-locus tsol_wbps block"
        p = p[0]
        if p["strand"] == "+":
            gpos = p["t"][0] + (s0 - p["q1"])
            cod = GW.fetch(p["contig"], gpos, gpos + 2)
            bend = p["t"][1]
            ctx_g = f"{GW.fetch(p['contig'], gpos - 6, gpos - 1)} {cod} ... {GW.fetch(p['contig'], bend - 5, bend)} | {GW.fetch(p['contig'], bend + 1, bend + 6)}"
        else:
            gpos = p["t"][1] - (s0 - p["q1"])
            cod = G.revcomp(GW.fetch(p["contig"], gpos - 2, gpos))
            bend = p["t"][0]
            ctx_g = (f"{G.revcomp(GW.fetch(p['contig'], gpos + 1, gpos + 6))} {cod} ... {G.revcomp(GW.fetch(p['contig'], bend, bend + 5))} | "
                     f"{G.revcomp(GW.fetch(p['contig'], bend - 6, bend - 1))}")
        res = []
        for mid, stn, exs, prot in MODELS_BY_CONTIG.get(p["contig"], []):
            if not mid.startswith(("WBPS:", "curated:", "locus_model:")):
                continue
            order = exs if stn == "+" else exs[::-1]
            cum = 0
            for k, (a, b) in enumerate(order):
                if a <= gpos <= b:
                    off = cum + ((gpos - a) if stn == "+" else (b - gpos))
                    if off % 3 == 0 and stn == p["strand"] and off > 0:
                        aa = off // 3
                        donor = (b + 1, b + 2) if stn == "+" else (a - 2, a - 1)
                        ctx = prot[max(0, aa - 6):aa + 6] if isinstance(prot, str) else "NA"
                        res.append(f"inside CDS exon {a}-{b} (exon {k + 1} of {len(order)}) of {mid}, read in the same frame "
                                   f"(residue {aa + 1} = {prot[aa] if isinstance(prot, str) and aa < len(prot) else '?'}; model "
                                   f"context ...{ctx}...)")
                    break
                cum += b - a + 1
        tx = (f"annotated start codon (record nt {s0}, {cod}) = {short(p['contig'])}:{gpos} ({p['strand']}); genome "
              f"(record orientation, start codon spaced, '|' = end of the record's block on this contig): {ctx_g}")
        if res:
            return tx + ": " + "; ".join(res) + (" -> the record starts inside an upstream exon of that model and its "
                                                 "annotated start is an internal Met of that exon: the 'complete cds' of a "
                                                 "5'-truncated cDNA")
        return tx + ": not an internal in-frame Met of a tsol_wbps model exon (start codon of the model or outside model CDS)"

    cr = []
    for r in REC.itertuples():
        d = {k: getattr(r, k) for k in ("accession", "mol_type", "definition", "organism", "length")}
        for k in [c for c in REC.columns if c.startswith("source_")]:
            d[k] = getattr(r, k)
        d.update(cds_spans=r.cds_spans, cds_products=r.cds_products, reference=r.reference, record_origin=r.record_origin,
                 retrieved_utc=r.retrieved_utc)
        wb = B[(B["query"] == r.accession) & (B.assembly == "tsol_wbps")]
        us = set()
        for x in wb.itertuples():
            if float(x.block_ident) >= SL:
                us.update(UX.near(x.contig, int(x.t1), int(x.t2), 300))
        d["units_in_tsol_wbps(>=98.5%)"] = ";".join(sorted(us)) or "none"
        d["gene_groups"] = ";".join(sorted({gid[u] for u in us})) or "none"
        parts_w = None
        for asm in L.ASSEMBLIES:
            txt, parts = placement(r.accession, int(r.length), asm)
            d[f"split_or_single_contig_{asm}"] = txt
            if asm == "tsol_wbps":
                parts_w = parts
        ra = RA[RA.accession == r.accession]
        forms = []
        for x in ra.itertuples():
            nt = str(x.nearest_named_type)
            if str(x.cds_partial) == "True" and int(x.n_OAF_units) == 0:
                fm = "partial_CDS_no_unit_detectable"
            elif int(x.n_OAF_units) >= 2:
                fm = "A-type (two FnIII)"
            elif int(x.n_OAF_units) == 1 and nt in ("18K", "16K"):
                fm = "single-domain 18K/16K"
            elif int(x.n_OAF_units) == 1:
                fm = "B-type (one FnIII)"
            elif str(x.family_class).startswith("family_associated"):
                fm = "C-type (no FnIII)"
            elif int(x.n_oncA_like_units) > 0:
                fm = "oncA-like (no OAF unit)"
            else:
                fm = "no_family_unit"
            forms.append(f"{x.record_cds.split('|')[1]}:{fm}[{x.unit_order};{nt}]")
        d["annotated_cds_form"] = ";".join(forms) or "no_CDS_translation_in_record"
        jm = [m for m, c in CAT.iterrows() if r.accession in str(c.supporting_transcripts).replace("(", ";").split(";")
              and m in FE.index]
        d["gene_level_form_of_joined_model"] = ";".join(
            f"{m}:{FE.loc[m, 'unit_order']}({int(FE.loc[m, 'n_OAF_units'])} OAF units; {CAT.loc[m, 'status']})" for m in sorted(jm)) or "NA"
        tforms = []
        for m in sorted(jm):
            n_u = int(FE.loc[m, "n_OAF_units"])
            if str(CAT.loc[m, "status"]).startswith(("joined", "partial")):
                tforms.append(f"{'A-type (two FnIII)' if n_u >= 2 else ('B-type (one FnIII)' if n_u == 1 else 'C-type (no FnIII)')} "
                              f"gene: transcript joins exons of {CAT.loc[m, 'unit_ids']} ({m}: {FE.loc[m, 'unit_order']})")
        d["transcript_form_supported"] = ";".join(tforms) or f"as annotated ({d['annotated_cds_form'].split(';')[0].split(':', 1)[-1]})"
        d["annotated_start_check"] = start_check(r.accession, r.cds_spans, parts_w) if r.mol_type == "mRNA" else "NA (not an mRNA)"
        wbs = d["split_or_single_contig_tsol_wbps"]
        idmax = float(B[(B["query"] == r.accession) & (B.assembly == "tsol_wbps") & (B.tp == "P")].aln_ident.max()) if len(wb) else np.nan
        if wbs.startswith("single_contig") and idmax >= 0.99:
            vl = "tsol_wbps: one contig, >= 99 % identity"
        elif wbs.startswith("single_contig"):
            vl = "tsol_wbps: one contig, 95-99 % identity (allelic or paralogous copy)"
        elif wbs.startswith("split"):
            vl = "tsol_wbps: split across contigs (see r2_cross_contig_evidence.tsv for the colinearity test)"
        elif wbs.startswith("runs_off"):
            vl = "tsol_wbps: runs off a contig end (rest not assembled colinearly)"
        elif wbs.startswith("partial"):
            vl = "tsol_wbps: partly placed; rest unassembled or only paralogous (< 95 %)"
        else:
            vl = "tsol_wbps: not placed at >= 95 %"
        d["verification_level"] = vl
        d["evidence_rows"] = ";".join(ev_by_query.get(r.accession, [])) or "none"
        cr.append(d)
    CR = pd.DataFrame(cr)
    G.write_tsv(CR, "r2_cdna_records.tsv", sort=["accession"])

    # ------------------------------------------------ membership change requests
    mcr = []
    PMi = PM.set_index("gene_id")
    FUi = FU.set_index("gene_id")
    for mid in sorted(CAT.index):
        c = CAT.loc[mid]
        if not str(c.status).startswith(("joined_", "completed_")) or mid not in FE.index or str(c.complete_orf) != "True":
            continue
        if "TSO45-1C" in mid or "L028_5prime" in mid:
            continue          # C-form transcript (no unit) / the L028 variant of the unresolved N-terminus: no request
        f = FE.loc[mid]
        for g in [x for x in str(c.unit_ids).split(";") if x.startswith("TsM_")]:
            for col, newv in (("architecture", f.architecture), ("unit_order", f.unit_order), ("n_OAF_units", f.n_OAF_units),
                              ("canonical_small_antigen", f.canonical_small_antigen)):
                cur = PMi[col].get(g, "not_a_member") if g in PMi.index else "not_a_member"
                if str(cur) != str(newv) and cur != "not_a_member":
                    mcr.append(dict(table="results/antigen_family/proteome_family_members.tsv", key=f"tag=tsol_wbps;gene_id={g}",  # label-only: names the request target, not a read
                                    column=col, current_value=cur, requested_value=newv,
                                    reason=f"gene-level model {mid} ({c.status}; protein {c.protein_prediction_status}"
                                           + ("; N-terminus not decided, L084 may represent two collapsed genes: request a "
                                              "gene-level flag rather than overwriting the WBPS19 protein's values"
                                              if c.protein_prediction_status != "complete_protein" else "") + ")",
                                    evidence_file="results/integrated/gene_models/r2_changed_model_features.tsv; r2_joined_models.tsv; r2_cross_contig_evidence.tsv"))
    for u in U.itertuples():
        if u.row_type == "gene" and u.fragment_flag in ("proven_by_transcript", "probable"):
            for t in ("results/antigen_family/proteome_family_members.tsv", "results/antigen_family/family_union_genes.tsv"):  # label-only: names the request target, not a read
                if t.endswith("proteome_family_members.tsv") and u.gene_id not in PMi.index:  # label-only: names the request target, not a read
                    continue
                if t.endswith("family_union_genes.tsv") and u.gene_id not in FUi.index:  # label-only: names the request target, not a read
                    continue
                mcr.append(dict(table=t, key=f"tag=tsol_wbps;gene_id={u.gene_id}", column="(new column) fragment_flag",
                                current_value="absent",
                                requested_value=f"{u.fragment_flag}; partner_status {u.partner_status}; gene_group {u.gene_group_id}",
                                reason=f"r2_evidence_class {u.r2_evidence_class} (override_basis {u.override_basis}); evidence {u.fragment_evidence}",
                                evidence_file="results/integrated/gene_models/r2_model_evidence_classes.tsv"))
    for p in sorted((G.ROOT / "results/host_interface").glob("egg_specific_secreted*.tsv")):
        T = G.read_tsv(p, dtype=str)
        # final integration: once module 14 applies the fragment rule the gene is no longer in the secreted table; the
        # request is still listed (with the value it has now in the matching egg_specific_genes table), so the record
        # keeps its 32 rows and column status_after_final_integration says what happened
        GT = p.with_name(p.name.replace("egg_specific_secreted", "egg_specific_genes"))
        GT = G.read_tsv(GT, dtype=str) if GT.exists() else pd.DataFrame(columns=["gene_id"])
        src_row = (T[T.gene_id == "TsM_000120000"] if "gene_id" in T.columns else T.iloc[0:0])
        in_secreted = len(src_row) > 0
        if not in_secreted and "TsM_000120000" in set(GT.gene_id):
            src_row = GT[GT.gene_id == "TsM_000120000"]
        if len(src_row):
            row = src_row.iloc[0]
            for col in ("secretion_subset", "secretory_sp", "sp_deepsig", "predgpi_score", "topology_class_uniform"):
                if col in T.columns:
                    cur = row.get(col, "NA") if (in_secreted or col != "secretion_subset") else "absent (not in the secreted / GPI or TM subset)"
                    mcr.append(dict(table=G.rel(p), key="gene_id=TsM_000120000", column=col, current_value=cur,
                                    requested_value=("remove TsM_000120000 from the egg-specific secreted / GPI set" if col == "secretion_subset"
                                                     else "not_called_fragment (no signal-peptide / GPI call)"),
                                    reason="TsM_000120000 is the 3' fragment of a cross-contig A-type gene (GU338867.1 / GT892870.1 / "
                                           "GT892185.1); the round-1 hybrid with the signal-peptide exon is withdrawn; no signal-peptide "
                                           "/ GPI call for it",
                                    evidence_file="results/integrated/gene_models/r2_withdrawn_models.tsv; r2_model_evidence_classes.tsv"))
    DM = G.read_tsv(L.BUNDLE / "downstream_mentions.tsv")
    DM = DM[~DM.file.str.startswith("results/integrated/gene_models/")].drop_duplicates(["file", "line"])
    bad = DM[DM.ids.str.contains("TsM_000120000") & DM.terms.astype(str).str.contains("signal_peptide|GPI|secreted")]
    for fn, g in bad[bad.file.str.startswith("results/integrated/") & bad.file.str.endswith(".tsv")].groupby("file"):
        mcr.append(dict(table=fn, key="rows mentioning TsM_000120000 (lines " + ",".join(map(str, g.line)) + ")",
                        column="signal-peptide / GPI / secreted value of TsM_000120000", current_value="as in the file (see inputs_round2/downstream_mentions.tsv)",
                        requested_value="no signal-peptide / GPI call for TsM_000120000 (fragment)",
                        reason="hybrid model withdrawn; TsM_000120000 is the 3' fragment of a cross-contig gene",
                        evidence_file="results/integrated/gene_models/r2_downstream_consumers.tsv; r2_withdrawn_models.tsv"))
    MCR = pd.DataFrame(mcr)
    MCR["status_after_final_integration"] = [request_status(r) for r in MCR.itertuples()]
    G.write_tsv(MCR, "membership_change_requests.tsv", sort=["table", "key", "column"])

    # ------------------------------------------------ downstream consumers (list only)
    DM["now_wrong"] = DM.apply(lambda x: ("TsM_000120000" in x.ids and x.terms != "none") or
                               ("TsM_000334200" in x.ids and "restored" in str(x.terms)), axis=1)
    DM["action_for_owner"] = np.where(DM.now_wrong, np.where(DM.ids.str.contains("TsM_000120000"),
                                      "remove signal-peptide / GPI / secreted / 'restored' statement for TsM_000120000 (3' fragment of a cross-contig A-type gene)",
                                      "replace 'restored' wording; L060 single-domain transcript rests on one caveat-library EST"),
                                      "check only (mention without a now-wrong term)")
    G.write_tsv(DM.drop(columns=["text"]), "r2_downstream_consumers.tsv", sort=["file", "line"])

    # ------------------------------------------------ old vs new
    U["round1_class_6"] = [within(r.round1_class, str(r.round1_complete_orf) == "True", str(r.round1_model_unresolved) == "True")
                           for r in U.itertuples()]
    ct = pd.crosstab(U.round1_class, U.r2_evidence_class).reindex(columns=CLASSES, fill_value=0)
    ctr = ct.reset_index().melt(id_vars="round1_class", var_name="r2_evidence_class", value_name="n_units")
    ctr["table_part"] = "crosstab_round1_class_x_r2_class"
    ch = U[U.change_vs_round1 != "none"][["unit_id", "round1_class", "r2_evidence_class", "fragment_flag", "change_vs_round1"]].copy()
    ch["table_part"] = "per_unit_change"
    OV = pd.concat([ctr, ch], ignore_index=True)[["table_part", "round1_class", "r2_evidence_class", "n_units", "unit_id",
                                                  "fragment_flag", "change_vs_round1"]]
    G.write_tsv(OV, "r2_old_vs_new_classes.tsv")

    # ------------------------------------------------ key numbers
    K = []

    def k(name, value, definition, src):
        K.append(dict(name=name, value=value, definition=definition, source_file=src))
    for c in ["RNA_supported", "RNA_partially_supported", "homology_only", "contradicted_by_RNA", "not_assessable_single_exon"]:
        k(f"round1_units_{c}", int((U.round1_class == c).sum()), "units by round-1 selected-model class", "model_selection.tsv")
    for c in CLASSES:
        k(f"round1_units_mapped_{c}", int((U.round1_class_6 == c).sum()), "round-1 class mapped to the six-class vocabulary (no cross-contig evidence)", "r2_model_evidence_classes.tsv (round1_* columns; rule r2_definitions.tsv)")
        k(f"r2_units_{c}", int((U.r2_evidence_class == c).sum()), "units by r2_evidence_class", "r2_model_evidence_classes.tsv")
    for fg in FLAGS:
        k(f"r2_fragment_flag_{fg}", int((U.fragment_flag == fg).sum()), "units by fragment_flag", "r2_model_evidence_classes.tsv")
    for c in ("complete_protein", "fragment_no_protein_prediction", "unresolved"):
        k(f"r2_protein_prediction_status_{c}", int((U.protein_prediction_status == c).sum()), "units by protein_prediction_status", "r2_model_evidence_classes.tsv")
    for _, c in CS[CS.table_part == "per_set_summary"].iterrows():
        if pd.notna(c.distinct_genes_lower_bound):
            k(f"distinct_genes_range[{c['set']}]", f"{int(c.distinct_genes_lower_bound)}-{int(c.distinct_genes_upper_bound)}",
              f"{int(c.n_models_or_loci)} models/loci; range of distinct genes they represent (not a gene count; copies: results/read_based/)",
              "r2_gene_complement_statement.tsv")
    k("n_OAF_annotated_gene_models", len(oaf_models), "OAF_member + OAF_oncA_mixed WBPS19 gene rows of the frozen membership",
      "config/frozen/family_membership.tsv (tag tsol_wbps, in_OAF)")
    for fg, nm in (("proven_by_transcript", "proven"), ("probable", "probable"), ("possible_contig_edge_only", "possible")):
        k(f"n_OAF_annotated_gene_models_with_fragment_flag_{nm}", int(Ui.loc[oaf_models].fragment_flag.eq(fg).sum()), "", "r2_model_evidence_classes.tsv")
    allrec = REC_ALL
    k("n_tsol_genbank_records_collected", len(allrec), "T. solium nucleotide records parsed (234 mRNA via esearch + module-10 published set on disk)", "inputs_round2/genbank_records_all_tsol.tsv")
    k("n_family_relevant_records", len(CR), "records with a primary tsol_wbps alignment within 1 kb of a family feature", "r2_cdna_records.tsv")
    k("n_family_relevant_mRNA_records", int((CR.mol_type == "mRNA").sum()), "", "r2_cdna_records.tsv")
    for asm in L.ASSEMBLIES:
        col = f"split_or_single_contig_{asm}"
        for st_ in ("split", "single_contig", "runs_off_contig_end"):
            k(f"n_records_{st_}_{asm}", int(CR[col].str.startswith(st_).sum()), "family records by placement (best chain at >= 95 % + accepted pieces)", "r2_cdna_records.tsv")
    EX = G.read_tsv(G.OUT / "r2_est_examination.tsv")
    k("n_ESTs_examined", len(EX), "ESTs with an alignment within 1 kb of a family feature", "r2_est_examination.tsv")
    estx = X[X.query_type == "EST"]
    for v in ("supports_cross_contig_transcript", "paralog_exon_cross-hit_true_partner_not_in_tsol_wbps", "compatible_paralog_cross-hit", "noise"):
        k(f"n_ESTs_with_{v}_row", int(estx[estx.verdict == v]["query"].nunique()), "distinct ESTs with >= 1 row of this verdict", "r2_cross_contig_evidence.tsv")
    k("n_ESTs_split_or_terminal_piece_supporting_family_unit", int(estx[(estx.verdict == "supports_cross_contig_transcript") &
                                                                        ((estx.units_at_a != "none") | (estx.units_at_b != "none"))]["query"].nunique()),
      "distinct ESTs whose passing cross-contig row touches a unit's selected exons", "r2_cross_contig_evidence.tsv")
    JS = X[X.evidence_type == "rnaseq_junction_spanning_reads"].set_index("breakpoint")
    for lab, key in (("L084_contig_01079_to_02710_GU338867", "pathogen_TSM_contig_01079:25121+>pathogen_TSM_contig_02710:2537-"),
                     ("L084_contig_08084_to_02710_GT892185", "pathogen_TSM_contig_08084:388->pathogen_TSM_contig_02710:2537-"),
                     ("L111_contig_03884_to_02230_paralogue_exon", "pathogen_TSM_contig_03884:2938+>pathogen_TSM_contig_02230:4115+"),
                     ("TSO45-1_contig_04413_to_00392", "pathogen_TSM_contig_04413:1034->pathogen_TSM_contig_00392:74817-")):
        if key in JS.index:
            k(f"junction_spanning_fragments_{lab}", f"{int(JS.loc[key, 'n_reads_total'])} of {int(JS.loc[key, 'n_could_show_total'])}",
              "RNA-seq fragments spanning the cross-contig junction (>= 8 nt each side) / fragments covering the 8 exon nt next to it, 35 BAMs", "r2_cross_contig_evidence.tsv (n_reads_by_library)")
    i60 = IE[(IE.model_id == "revised:TsM_000334200:curated5p_WBPS3p:tsol_wbps:L060")]
    for x in i60.itertuples():
        k(f"L060_hybrid_intron_{int(x.intron_start)}-{int(x.intron_end)}", f"RNA-seq pooled unique {int(x.pooled_unique)}; EST {int(x.est_exact_all)} ({int(x.est_exact_excl_caveat)} outside caveat library)",
          "support of the introns of the kept L060 hybrid", "model_intron_evidence.tsv")
    for g in SEVEN:
        x = Ui.loc[g]
        k(f"seven_contradicted_{g}", f"{x.r2_evidence_class}; flag {x.fragment_flag}; {x.protein_prediction_status}; withdrawn {x.model_withdrawn}",
          "round-1 model kept although contradicted_by_RNA", "r2_model_evidence_classes.tsv")
    k("n_withdrawn_models", len(W), "", "r2_withdrawn_models.tsv")
    k("n_joined_or_completed_models_complete_protein", int((CAT.protein_prediction_status == "complete_protein").sum()), "", "intermediate/r2_model_catalogue.tsv")
    k("n_gene_groups_multiunit", int(sum(len(c) > 1 for c in groups)), "groups with >= 2 units (links passing the colinearity test)", "r2_gene_groups.tsv")
    k("n_membership_change_requests", len(mcr), "", "membership_change_requests.tsv")
    G.write_tsv(pd.DataFrame(K), "r2_key_numbers.tsv")
    print(pd.crosstab(U.round1_class, U.r2_evidence_class).to_string(), file=sys.stderr)
    print(U.fragment_flag.value_counts().to_string(), file=sys.stderr)


if __name__ == "__main__":
    main()
