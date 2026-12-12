#!/usr/bin/env python3
"""E2: select / restore one model per gene or locus by the evidence rule (gmlib.select_model; R2-11), write the
revised model set, and analyse the named-antigen models (TSOL18 3' end, L084 / L060 hybrids, TSOL16A, Tso31,
TSO45-type loci) by ORF analysis of the read-supported transcript structure.

Writes model_selection.tsv, revised_models.gff3 / .faa / .cds.fna, named_model_checks.tsv,
hybrid_model_tests.tsv, checks/check_translation_selected_models.tsv, checks/short_intron_check.tsv.
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
import gmlib as G  # noqa: E402

CANONICAL = {"GT-AG", "GC-AG"}


def round0_model(unit, snap):
    """model used in round 0 (results/integrated/tsol_adhesome_master.tsv, frozen in inputs_round0/)."""
    if unit.row_type == "gene":
        r = snap.get(unit.gene_id)
        if r is not None and r["model_used"] == "module10_curated":
            loc = str(r["oaf_loci_module10"]).split(";")[0]
            return f"curated:tsol_wbps:{loc}"
        return f"WBPS:{unit.gene_id}"
    cands = unit.candidate_models.split(";")
    if f"curated:{unit.unit_id}" in cands:
        return f"curated:{unit.unit_id}"
    return "none_locus_new_in_round1"


def main():
    genome = G.Genome()
    UN = G.read_tsv(G.OUT / "intermediate/units_with_revised.tsv")
    MA = G.read_tsv(G.OUT / "intermediate/models_all.tsv").set_index("model_id")
    ME = G.read_tsv(G.OUT / "model_evidence.tsv")
    IE = G.read_tsv(G.OUT / "model_intron_evidence.tsv")
    snapdf = G.read_tsv(G.SNAP / "master_round0_model_columns.tsv", dtype=str)
    snap = {r.gene_id: r._asdict() for r in snapdf.itertuples() if isinstance(r.gene_id, str) and r.gene_id.startswith("TsM_")}

    rows, gff, faa, fna, hyb, alts = [], [], {}, {}, [], []
    for u in UN.sort_values(["row_type", "unit_id"]).itertuples():
        mev = ME[ME.unit_id == u.unit_id].set_index("model_id")
        r0 = round0_model(u, snap)
        base = r0 if r0 in mev.index else (f"locus_model:{u.unit_id}" if f"locus_model:{u.unit_id}" in mev.index else mev.index[0])
        cur = [m for m in mev.index if m.startswith("curated:")]
        cur_introns = set()
        for c in cur:
            cur_introns |= set(G.introns_of(G.exons_from_str(MA.loc[c].cds_exons)))
        cands = []
        for mid, r in mev.iterrows():
            ins = G.introns_of(G.exons_from_str(r.cds_exons))
            dn = str(MA.loc[mid].intron_dinucleotides) if isinstance(MA.loc[mid].intron_dinucleotides, str) else ""
            canon = all(x in CANONICAL for x in dn.split(";")) if dn else True
            ptc = str(MA.loc[mid].get("premature_stop_before_last_chain_junction", "False")) == "True"
            elig = True if r.model_source != "revised" else bool(r.complete_orf and canon and not ptc)
            ie_m = IE[(IE.unit_id == u.unit_id) & (IE.model_id == mid) & (IE.intron_evidence == "RNA_supported")]
            cands.append(dict(source=mid, model_evidence_class=r.model_evidence_class, n_supported=int(r.n_supported),
                              n_contradicted=int(r.n_contradicted), complete_orf=bool(r.complete_orf),
                              n_junctions_inside_coding_exons=int(r.n_junctions_inside_coding_exons),
                              n_read_conflicts=int(r.n_read_conflicts),
                              n_supported_nonmarginal=int(r.n_supported_nonmarginal),
                              supported_introns=set(zip(ie_m.intron_start.astype(int), ie_m.intron_end.astype(int))),
                              n_shared_with_homology=len(set(ins) & cur_introns), eligible=elig,
                              canonical_splice_sites=canon, construction=r.model_construction,
                              sources=r.model_evidence_sources, strength=r.model_support_strength,
                              protein_length=int(r.protein_length)))
            if r.model_source == "revised":
                hyb.append(dict(unit_id=u.unit_id, model_id=mid, cds_exons=r.cds_exons, shared_exon=MA.loc[mid].hybrid_shared_exon,
                                parts=MA.loc[mid].hybrid_parts, splice_dinucleotides=dn, canonical_splice_sites=canon,
                                premature_stop_before_last_chain_junction=ptc,
                                protein_length=int(r.protein_length), has_start_met=bool(r.has_start_met),
                                has_stop=bool(r.has_stop), internal_stops=int(r.internal_stops), frame_ok=bool(r.frame_ok),
                                complete_orf=bool(r.complete_orf), n_introns=int(r.n_introns),
                                n_supported=int(r.n_supported), n_contradicted=int(r.n_contradicted),
                                model_evidence_class=r.model_evidence_class, eligible=elig,
                                stop_vs_reads=r.stop_vs_reads, utr_junctions_3p=r.utr_junctions_3p,
                                protein=MA.loc[mid].protein))
        best, why, why_not = G.select_model(cands, base)
        sel = best["source"]
        m = MA.loc[sel]
        b = MA.loc[base] if base in MA.index else None
        changed = (b is None) or (m.protein != b.protein)
        # per-intron reasons of the selected model
        ie = IE[(IE.unit_id == u.unit_id) & (IE.model_id == sel)].sort_values("intron_index_5p")
        per_intron = ";".join(
            f"{r.intron_start}-{r.intron_end}:{r.intron_evidence}"
            + (f"[{r.support_basis}"
               + (f"; pooled {r.pooled_unique}, eggs {r.egg_full_rep1_unique}/{r.egg_full_rep2_unique}" if r.supported_by_rnaseq else "")
               + (f"; EST {r.est_exact_all} ({r.est_exact_excl_caveat} outside caveat lib)" if r.supported_by_est else "")
               + ("; marginal" if r.support_marginal else "") + "]" if r.intron_evidence == "RNA_supported" else "")
            + (f"[competitor {r.best_competitor}:{r.best_competitor_pooled_unique} vs own {r.pooled_unique}]"
               if r.intron_evidence == "contradicted_by_RNA" else "")
            for r in ie.itertuples())
        alt = ";".join(f"{c['source']}={c['model_evidence_class']}({c['n_supported']}s/{c['n_supported_nonmarginal']}nonmarginal/"
                       f"{c['n_contradicted']}c/{c['n_read_conflicts']}conf;{c['strength']};{why_not.get(c['source'], 'not_selected')})"
                       for c in cands if c["source"] != sel)
        for c in cands:
            if c["source"] == sel:
                continue
            alts.append(dict(unit_id=u.unit_id, row_type=u.row_type, gene_id=u.gene_id, locus_ids=u.loci,
                             model_selected=sel, alternative_model=c["source"], alternative_construction=c["construction"],
                             alternative_is_round0_model=(c["source"] == base),
                             alternative_model_evidence_class=c["model_evidence_class"],
                             alternative_support_strength=c["strength"], alternative_evidence_sources=c["sources"],
                             alternative_n_introns_supported=c["n_supported"],
                             alternative_n_introns_supported_nonmarginal=c["n_supported_nonmarginal"],
                             alternative_n_contradicted=c["n_contradicted"], alternative_n_read_conflicts=c["n_read_conflicts"],
                             alternative_eligible=c["eligible"], alternative_protein_length=c["protein_length"],
                             alternative_has_RNA_support=c["n_supported"] > 0,
                             reason_not_selected=why_not.get(c["source"], "not_selected")))
        sel_ev = mev.loc[sel]
        constr = sel_ev.model_construction
        unresolved = (why.startswith("b_") or sel_ev.model_evidence_class == "contradicted_by_RNA"
                      or int(sel_ev.n_read_conflicts) > 0)
        review = []
        if constr in G.AUTOMATIC_SOURCES:
            review.append(f"automatic_model({constr}):verify_exon_chain_and_ORF_manually")
        if unresolved:
            review.append("model_unresolved:selected_model_contradicted_or_in_read_conflict")
        if sel_ev.model_support_strength == "marginal_only":
            review.append("marginal_only_support:every_supported_intron_rests_on_exactly_2_fragments_or_caveat_library_ESTs")
        rows.append(dict(unit_id=u.unit_id, row_type=u.row_type, gene_id=u.gene_id, locus_ids=u.loci,
                         family_class=u.family_class, contig=u.contig, strand=m.strand,
                         round0_model=r0, round0_model_evidence_class=(mev.loc[base].model_evidence_class if base in mev.index else "NA"),
                         model_selected=sel, model_selected_source=constr,
                         model_evidence_class=sel_ev.model_evidence_class,
                         model_support_strength=sel_ev.model_support_strength,
                         model_evidence_sources=sel_ev.model_evidence_sources,
                         needs_manual_review="yes" if review else "no",
                         manual_review_reasons=";".join(review),
                         selection_reason=why,
                         changed_vs_round0=("not_in_round0" if r0 == "none_locus_new_in_round1" else ("yes" if changed else "no")),
                         model_changed_vs_round0=("not_in_round0" if r0 == "none_locus_new_in_round1" else ("yes" if sel != r0 else "no")),
                         protein_length_round0=(int(b.protein_length) if b is not None else np.nan),
                         protein_length_selected=int(m.protein_length),
                         n_introns=int(sel_ev.n_introns), n_introns_supported=int(sel_ev.n_supported),
                         n_introns_supported_marginal=int(sel_ev.n_supported_marginal),
                         n_introns_contradicted=int(sel_ev.n_contradicted), n_introns_no_evidence=int(sel_ev.n_no_evidence),
                         complete_orf=bool(sel_ev.complete_orf), start_vs_reads=sel_ev.start_vs_reads,
                         stop_vs_reads=sel_ev.stop_vs_reads, utr_junctions_3p=sel_ev.utr_junctions_3p,
                         junctions_inside_coding_exons=sel_ev.junctions_inside_coding_exons,
                         n_read_conflicts=int(sel_ev.n_read_conflicts),
                         model_unresolved=unresolved,
                         introns_of_selected_model=per_intron, alternatives=alt,
                         cds_exons=m.cds_exons))
        # sequences / GFF
        ex = G.exons_from_str(m.cds_exons)
        nt = G.spliced_seq(genome, m.contig, m.strand, ex)
        if m.has_stop and not nt.endswith(tuple(G.STOPS)) and m.stop_after_cds:
            # include the stop codon in the CDS feature (WBPS-style)
            ex = sorted(ex)
            if m.strand == "+":
                ex[-1] = (ex[-1][0], ex[-1][1] + 3)
            else:
                ex[0] = (ex[0][0] - 3, ex[0][1])
            nt = G.spliced_seq(genome, m.contig, m.strand, ex)
        fna[u.unit_id] = nt
        faa[u.unit_id] = G.translate(nt).rstrip("*")
        gid = u.unit_id
        attrs = (f"model_selected={sel};model_evidence_class={sel_ev.model_evidence_class};"
                 f"changed_vs_round0={rows[-1]['changed_vs_round0']};round0_model={r0};selection_reason={why}")
        lo, hi = min(a for a, _ in ex), max(b2 for _, b2 in ex)
        gff.append((m.contig, lo, f"{m.contig}\tWPE_selection\tgene\t{lo}\t{hi}\t.\t{m.strand}\t.\tID={gid};{attrs}"))
        gff.append((m.contig, lo, f"{m.contig}\tWPE_selection\tmRNA\t{lo}\t{hi}\t.\t{m.strand}\t.\tID={gid}.t1;Parent={gid};{attrs}"))
        done = 0
        for a, b2 in sorted(ex, reverse=(m.strand == "-")):
            phase = (3 - done % 3) % 3
            gff.append((m.contig, lo, f"{m.contig}\tWPE_selection\tCDS\t{a}\t{b2}\t.\t{m.strand}\t{phase}\tID={gid}.cds;Parent={gid}.t1"))
            done += b2 - a + 1
    S = pd.DataFrame(rows)
    G.write_tsv(S, "model_selection.tsv", sort=["row_type", "unit_id"])
    G.write_tsv(pd.DataFrame(alts), "alternative_models_not_selected.tsv", sort=["row_type", "unit_id", "alternative_model"])
    # round-2 work list: automatic models, unresolved units, marginal-only support
    R = S[S.needs_manual_review == "yes"][["unit_id", "row_type", "gene_id", "locus_ids", "family_class", "model_selected",
                                            "model_selected_source", "model_evidence_class", "model_support_strength",
                                            "model_evidence_sources", "model_unresolved", "protein_length_selected",
                                            "manual_review_reasons", "selection_reason", "introns_of_selected_model"]]
    G.write_tsv(R, "models_for_manual_review.tsv", sort=["row_type", "unit_id"])
    selection_changes(S)
    G.write_tsv(pd.DataFrame(hyb), "hybrid_model_tests.tsv", sort=["unit_id", "model_id"])
    with open(G.OUT / "revised_models.gff3", "w") as fh:
        fh.write("##gff-version 3\n# WP-E selected models (one per T. solium WBPS-assembly family gene or locus); "
                 "rule: definitions.tsv E2_selection\n")
        for _, _, line in sorted(gff, key=lambda x: (x[0], x[1])):
            fh.write(line + "\n")
    order = list(S.sort_values(["row_type", "unit_id"]).unit_id)
    G.write_fasta({k: faa[k] for k in order}, G.OUT / "revised_models.faa")
    G.write_fasta({k: fna[k] for k in order}, G.OUT / "revised_models.cds.fna")

    # ---- check: translation of every selected CDS vs the stored protein of the same model
    pr = G.read_fasta(G.PROTEOME, key=lambda h: h.split()[0].split("|")[1])
    cu = G.read_fasta(G.AF / "tsol_curated.faa")
    lp = G.read_fasta(G.ROOT / "data/antigen_family/loci/locus_proteins.faa")
    chk = []
    for r in S.itertuples():
        src = r.model_selected
        if src.startswith("WBPS:"):
            stored, where = pr.get(src[5:], ""), "data/proteomes/tsol_wbps.longest_isoform.faa"
        elif src.startswith("curated:"):
            stored, where = cu.get(src.split(":", 1)[1], "").rstrip("*"), "results/antigen_family/tsol_curated.faa"
        elif src.startswith("locus_model:"):
            stored, where = lp.get(src.split(":", 1)[1], "").rstrip("*"), "data/antigen_family/loci/locus_proteins.faa (miniprot)"
        else:
            stored, where = "", "none (new revised model)"
        chk.append(dict(unit_id=r.unit_id, model_selected=src, stored_protein_source=where,
                        translated_length=len(faa[r.unit_id]), stored_length=len(stored),
                        identical=(faa[r.unit_id] == stored) if stored else np.nan,
                        note=("" if not stored or faa[r.unit_id] == stored else
                              "differs: miniprot locus protein includes frameshift-corrected / partial codons" if src.startswith("locus_model:")
                              else "DIFFERS")))
    G.write_tsv(pd.DataFrame(chk), "checks/check_translation_selected_models.tsv", sort=["unit_id"])

    named_checks(genome, S, MA, IE)
    short_intron_check()
    print(S.groupby(["row_type", "model_selected_source", "model_evidence_class"]).size().to_string())
    print("changed vs round 0:", S[S.changed_vs_round0 == "yes"].unit_id.tolist())


def selection_changes(S):
    """every unit whose selected model differs from the frozen phase-1 selection (inputs_phase1/), i.e. the effect of
    the stricter rule of the lead review."""
    P = G.read_tsv(G.HERE / "inputs_phase1" / "model_selection_phase1.tsv", dtype=str, keep_default_na=False).set_index("unit_id")
    out = []
    for r in S.itertuples():
        p = P.loc[r.unit_id] if r.unit_id in P.index else None
        old = p.model_selected if p is not None else "not_in_phase1"
        out.append(dict(unit_id=r.unit_id, row_type=r.row_type, gene_id=r.gene_id,
                        model_selected_phase1=old,
                        model_evidence_class_phase1=p.model_evidence_class if p is not None else "NA",
                        protein_length_phase1=p.protein_length_selected if p is not None else "NA",
                        selection_reason_phase1=p.selection_reason if p is not None else "NA",
                        model_selected_now=r.model_selected, model_evidence_class_now=r.model_evidence_class,
                        model_support_strength_now=r.model_support_strength, protein_length_now=r.protein_length_selected,
                        selection_reason_now=r.selection_reason, changed=(old != r.model_selected)))
    C = pd.DataFrame(out)
    G.write_tsv(C[C.changed].drop(columns=["changed"]), "selection_changes_after_lead_review.tsv", sort=["row_type", "unit_id"])
    print("selection changed vs phase 1:", C[C.changed].unit_id.tolist())


def tx_orf(genome, contig, strand, tx_exons, start):
    prot, stop, cds = G.orf_in_transcript(genome, contig, strand, tx_exons, start)
    return prot, stop, cds


def named_checks(genome, S, MA, IE):
    """ORF analysis of the read-supported transcript structures at the named loci."""
    out = []
    JE = None

    def add(unit, question, evidence, answer, table="model_intron_evidence.tsv; intermediate/junction_context.tsv"):
        out.append(dict(unit_id=unit, question=question, evidence=evidence, answer=answer, evidence_tables=table))

    def iev(unit, model, s, e):
        x = IE[(IE.unit_id == unit) & (IE.model_id == model) & (IE.intron_start == s) & (IE.intron_end == e)]
        return x.iloc[0] if len(x) else None

    contigs = sorted(set(S.contig))
    JE = G.JunctionEvidence(contigs)

    def jtxt(c, s, e):
        ev = JE.intron(c, s, e)
        return (f"{s}-{e}: pooled unique {ev['pooled_unique']}, full-depth eggs {ev['egg_full_rep1_unique']}/"
                f"{ev['egg_full_rep2_unique']}, libraries >= 2: {ev['n_libraries_ge2_unique']}, EST {ev['est_exact_all']} "
                f"({ev['est_exact_excl_caveat']} outside caveat lib), competitor {ev['best_competitor'] or 'none'}:"
                f"{ev['best_competitor_pooled_unique']}, contradicted {ev['contradicted']}")

    # ---------------- TSOL18 (TsM_000390400, L050)
    c = "pathogen_TSM_contig_01408"
    for s, e in ((1895, 2087), (2394, 2951), (2394, 2956), (3007, 3084), (3011, 3084)):
        add("TsM_000390400", f"junction {s}-{e}", jtxt(c, s, e), "see evidence")
    # ORF through the read-supported transcript (curated acceptor 2952, then the UTR junction 3007-3084)
    tx = [(1843, 1894), (2088, 2393), (2952, 3006), (3085, 3400)]
    prot, stop, cds = tx_orf(genome, c, "+", tx, 1843)
    add("TsM_000390400", "ORF of the read-supported transcript (exons 1843-1894, 2088-2393, 2952-3006, 3085-...; ATG 1843)",
        f"protein {len(prot)} aa; stop codon at {stop}; CDS blocks {G.exons_to_str(cds)}",
        ("stop codon lies upstream of the 3007-3084 junction: that junction (and the alternative donor 3011-3084) is a "
         "3' UTR intron of the 130-aa product, not a coding intron" if stop and stop[1] < 3007 else
         "stop codon downstream of the 3007 donor: the junction is coding"))
    wb = MA.loc["WBPS:TsM_000390400"]
    add("TsM_000390400", "WBPS19 model (acceptor 2957, coding exon 3085-3132)",
        f"WBPS protein {int(wb.protein_length)} aa; intron 2394-2956 has 0 spliced fragments; the curated acceptor 2952 "
        f"(5 nt upstream) carries the reads",
        "WBPS reads through the true stop because of the shifted acceptor and continues across the UTR intron: 151 aa "
        "instead of 130 aa; corrected model = curated (KY270461 / AF017788 structure), RNA_supported (both introns), "
        "transcript with a spliced 3' UTR (3007-3084, minor donor 3011)")
    # ---------------- L084 / TsM_000120000
    c = "pathogen_TSM_contig_02710"
    for s, e in ((2005, 2222), (1810, 2222), (1810, 1901), (2538, 2575), (2538, 4194)):
        add("TsM_000120000", f"junction {s}-{e}", jtxt(c, s, e), "see evidence")
    for name, tx, start in (("hybrid curated 5' exon 4195-4264 + 2223-2537 + WBPS 3' exon (extended to 1810, then 1712-1809)",
                             [(4195, 4264), (2223, 2537), (1902, 2004), (1500, 1809)], 4264),
                            ("WBPS model (2576-2621 + 2223-2537 + 1902-2004, then 1500-1809)",
                             [(2576, 2621), (2223, 2537), (1902, 2004), (1500, 1809)], 2621)):
        prot, stop, cds = tx_orf(genome, c, "-", tx, start)
        add("TsM_000120000", f"ORF of {name}", f"protein {len(prot)} aa; stop {stop}; CDS {G.exons_to_str(cds) if cds else 'NA'}; "
            f"C-terminus ...{prot[-25:]}",
            ("stop codon upstream (5') of the 1810-1901 donor: 1810-1901 is a 3' UTR intron; the curated intron "
             "1810-2222 shares its acceptor-side coordinate (1810) and is not used (1 fragment vs 496)" if stop and stop[0] > 1901 else
             "stop not upstream of the junction"))
    # ---------------- L060 / TsM_000334200
    c = "pathogen_TSM_contig_01878"
    for s, e in ((5228, 7035), (6437, 7035), (7351, 7569), (7351, 7764), (7673, 7764)):
        add("TsM_000334200", f"junction {s}-{e}", jtxt(c, s, e), "see evidence")
    hy = S[S.unit_id == "TsM_000334200"].iloc[0]
    ex = G.exons_from_str(hy.cds_exons)
    tx = sorted(ex)
    tx[-1] = (tx[-1][0], tx[-1][1] + 600)
    prot, stop, cds = tx_orf(genome, c, "+", tx, tx[0][0])
    add("TsM_000334200", "ORF of the selected model, 3' exon extended by 600 bp", f"protein {len(prot)} aa; stop {stop}; C-terminus ...{prot[-25:]}",
        "stop codon upstream of 7673: the EST-only junction 7673-7764 would be a 3' UTR intron" if stop and stop[1] < 7673 else "see evidence")
    # ---------------- TSOL16A (L079), Tso31 (L012), TSO45-type loci
    for unit, c, juncs in (("TsM_000130200", "pathogen_TSM_contig_02541", ((3315, 4562), (4869, 5723), (5801, 5879))),
                           ("TsM_000203200", "pathogen_TSM_contig_00794", ((17074, 17281), (17062, 17281), (15779, 16785), (15272, 15487))),
                           ("TsM_001089500", "pathogen_TSM_contig_00794", ((1024, 1231), (181, 723), (181, 1231))),
                           ("TsM_001089600", "pathogen_TSM_contig_01377", ()),
                           ("TsM_000794200", "pathogen_TSM_contig_00794", ())):
        for s, e in juncs:
            add(unit, f"junction {s}-{e}", jtxt(c, s, e), "see evidence")
        r = S[S.unit_id == unit].iloc[0]
        add(unit, "selected model", f"{r.model_selected} ({r.model_evidence_class}); introns: {r.introns_of_selected_model}; "
            f"3' UTR junctions: {r.utr_junctions_3p}", r.selection_reason, "model_selection.tsv")
    for unit in ("tsol_wbps:L119",):
        if unit in set(S.unit_id):
            r = S[S.unit_id == unit].iloc[0]
            add(unit, "selected model", f"{r.model_selected} ({r.model_evidence_class}); introns: {r.introns_of_selected_model}",
                r.selection_reason, "model_selection.tsv")
    T = pd.DataFrame(out)
    T.insert(0, "check_index", range(1, len(T) + 1))
    G.write_tsv(T, "named_model_checks.tsv")


def short_intron_check():
    """How plausible is a 38-bp intron (WBPS TsM_000120000 2538-2575)? Genome-wide WBPS19 intron lengths and their
    spliced-read support (pooled unique fragments >= 2) from the expression team's tables."""
    W = pd.read_csv(G.SE / "wbps_introns_genomewide.tsv.gz", sep="\t")
    cols = list(W.columns)
    sc, ec = ("intron_start", "intron_end") if "intron_start" in cols else (cols[2], cols[3])
    W = W.drop_duplicates(["contig", sc, ec])
    W["length"] = W[ec] - W[sc] + 1
    J = pd.read_csv(G.SE / "junctions_genomewide.tsv.gz", sep="\t", usecols=["library", "contig", "intron_start", "intron_end", "fragments_unique"])
    L = G.libraries()
    J = J[J.library.isin(set(L[L.in_pool].library))]
    P = J.groupby(["contig", "intron_start", "intron_end"]).fragments_unique.sum()
    W["pooled_unique"] = [int(P.get((c, s, e), 0)) for c, s, e in zip(W.contig, W[sc], W[ec])]
    rows = []
    for lo, hi in ((1, 39), (40, 49), (50, 59), (60, 79), (80, 99999999)):
        x = W[(W.length >= lo) & (W.length <= hi)]
        rows.append(dict(length_bin=f"{lo}-{hi if hi < 99999999 else 'max'}", n_wbps_introns=len(x),
                         fraction_of_all=round(len(x) / len(W), 5), n_with_ge2_pooled_unique=int((x.pooled_unique >= 2).sum()),
                         fraction_supported=round(float((x.pooled_unique >= 2).mean()) if len(x) else np.nan, 4)))
    x = W[W.length <= 39]
    rows.append(dict(length_bin="shortest_supported_intron_length", n_wbps_introns=int(W[W.pooled_unique >= 2].length.min()),
                     fraction_of_all=np.nan, n_with_ge2_pooled_unique=np.nan, fraction_supported=np.nan))
    G.write_tsv(pd.DataFrame(rows), "checks/short_intron_check.tsv")


if __name__ == "__main__":
    main()
