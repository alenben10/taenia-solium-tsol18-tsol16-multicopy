#!/usr/bin/env python3
"""E1: evidence grade per intron and per model (R2-11, R2-12), plus the hybrid / revised models of E2.

For every model of every unit (intermediate/units.tsv) and for the hybrid models built here (curated 5' part +
WBPS 3' part and the reverse, wherever a curated and a WBPS model of one gene share an identical internal exon and
either model has an intron contradicted by RNA), every intron is graded from
  * spliced RNA-seq fragments (expression team, pass-1 genome-wide junction table, 35 BAMs),
  * ESTs splicing the intron exactly (all; without the caveat library SAMN00168559),
  * published T. solium mRNA/cDNA records (GenBank) spliced exactly (module-10 minimap2 alignments
    data/antigen_family/published_map/rec_vs_tsol_wbps.paf; primary alignment, identity >= 0.95),
with the rules in gmlib.intron_class / gmlib.model_class (stated in definitions.tsv). The recount is checked
against the expression team's candidate_introns.tsv / intron_support_by_stage.tsv for every intron they tested.

Writes model_intron_evidence.tsv, model_evidence.tsv, intermediate/models_all.tsv (catalogue + revised models),
intermediate/junction_context.tsv, checks/check_intron_recount_vs_expression_team.tsv.
"""
import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
import gmlib as G  # noqa: E402

WINDOW = 2000   # bp around a model for junctions outside the CDS (expression team: locus +- 2 kb)


def published_cdna_introns():
    """introns of T. solium mRNA records aligned to the WBPS genome by module 10 (primary, identity >= 0.95)."""
    P = G.read_tsv(G.PUB_SEQS, dtype=str)
    mrna = set(P[(P.organism == "Taenia solium") & (P.mol_type == "mRNA")].accession)
    names = P.drop_duplicates("accession").set_index("accession")["product"].to_dict()
    out = {}
    paf = G.ROOT / "data/antigen_family/published_map/rec_vs_tsol_wbps.paf"
    for line in open(paf):
        f = line.rstrip("\n").split("\t")
        q, ts = f[0], int(f[7])
        tags = dict((t[:2], t[5:]) for t in f[12:])
        if tags.get("tp") != "P" or q not in mrna:
            continue
        cg = tags.get("cg", "")
        ops = re.findall(r"(\d+)([MIDNX=])", cg)
        aln = sum(int(n) for n, o in ops if o in "MIDX=")
        nm = int(tags.get("NM", 0))
        ident = 1 - nm / max(1, aln)
        if ident < 0.95:
            continue
        pos = ts + 1
        for n, o in ops:
            n = int(n)
            if o == "N":
                out.setdefault((f[5], pos, pos + n - 1), set()).add(f"{q}({names.get(q, '')})")
            if o in "MDN=X":
                pos += n
    return out


def build_hybrids(models, units):
    """curated/WBPS hybrids for genes with both models sharing an identical internal CDS exon."""
    out = []
    M = models.set_index("model_id")
    for u in units[units.row_type == "gene"].itertuples():
        cands = u.candidate_models.split(";")
        w = f"WBPS:{u.gene_id}"
        for c in [x for x in cands if x.startswith("curated:")]:
            we, ce = G.exons_from_str(M.loc[w].cds_exons), G.exons_from_str(M.loc[c].cds_exons)
            st = M.loc[w].strand
            shared = sorted(set(we) & set(ce))
            # transcript order
            order = (lambda ex: sorted(ex, reverse=(st == "-")))
            for sh in shared:
                wo, co = order(we), order(ce)
                iw, ic = wo.index(sh), co.index(sh)
                for name, five, three in (("curated5p_WBPS3p", co[:ic], wo[iw + 1:]),
                                          ("WBPS5p_curated3p", wo[:iw], co[ic + 1:])):
                    ex = sorted(five + [sh] + three)
                    if ex in (sorted(we), sorted(ce)):
                        continue
                    mid = f"revised:{u.gene_id}:{name}:{c.split(':', 1)[1]}"
                    out.append(dict(model_id=mid, model_source="revised", unit_hint=u.gene_id, contig=u.contig,
                                    strand=st, cds_exons=G.exons_to_str(ex), n_exons=len(ex),
                                    hybrid_shared_exon=f"{sh[0]}-{sh[1]}", hybrid_parts=f"{name}:{c}+{w}",
                                    premature_stop_before_last_chain_junction=False))
    H = pd.DataFrame(out).drop_duplicates("model_id") if out else pd.DataFrame()
    return H


def build_read_corrected(models, units, JE, genome, ext=3000):
    """Read-corrected version of every catalogue model of a unit that has (i) an intron contradicted by RNA
    (replaced by its dominant competing junction, the expression team's best_competitor) and/or (ii) an
    RNA-supported junction leaving its last coding exon before the stop (the transcript continues to a downstream
    exon). The reading frame is then followed from the model's own first codon through the corrected exon chain
    (3' end extended by up to `ext` bp) to the first in-frame stop codon."""
    out = []
    M = models.set_index("model_id")
    for u in units.itertuples():
        for mid in [x for x in u.candidate_models.split(";") if x]:
            m = M.loc[mid]
            st, c = m.strand, m.contig
            ex = G.exons_from_str(m.cds_exons)
            lo, hi = ex[0][0], ex[-1][1]
            ins = G.introns_of(ex)
            new_ins, why = [], []
            for s, e in ins:
                ev = JE.intron(c, s, e)
                if ev["contradicted"] and ev["best_competitor"]:
                    cs, ce = map(int, ev["best_competitor"].split("-"))
                    new_ins.append((cs, ce)); why.append(f"{s}-{e}->{cs}-{ce}")
                else:
                    new_ins.append((s, e))
            # stop: supported junction from inside the last coding exon to downstream of the CDS end
            last = ex[-1] if st == "+" else ex[0]
            best = None
            for j in JE.junctions_in_window(c, lo - ext, hi + ext):
                if j["xs_strand"] not in (st, "."):
                    continue
                s, e = j["intron_start"], j["intron_end"]
                if (s, e) in set(new_ins):
                    continue
                ev = JE.intron(c, s, e)
                if ev["max_unique_one_library"] < G.SUPPORT_MIN_UNIQUE:
                    continue
                if st == "+" and e > hi and last[0] <= s - 1 <= last[1] - 1:
                    cand = (ev["pooled_unique"], s, e)
                elif st == "-" and s < lo and last[0] + 1 <= e + 1 <= last[1]:
                    cand = (ev["pooled_unique"], s, e)
                else:
                    continue
                best = max(best, cand) if best else cand
            if best:
                new_ins.append((best[1], best[2])); why.append(f"3p_extension_via_{best[1]}-{best[2]}")
            if not why:
                continue
            new_ins = sorted(set(new_ins))
            if any(new_ins[i][1] >= new_ins[i + 1][0] for i in range(len(new_ins) - 1)):
                continue   # overlapping introns: no single chain
            L = genome.length(c)
            tlo, thi = min(lo, new_ins[0][0] - 1), max(hi, new_ins[-1][1] + 1)
            if st == "+":
                thi = min(L, thi + ext)
            else:
                tlo = max(1, tlo - ext)
            bounds = [tlo] + [x for s, e in new_ins for x in (s - 1, e + 1)] + [thi]
            tx = [(bounds[i], bounds[i + 1]) for i in range(0, len(bounds), 2)]
            if any(b < a for a, b in tx):
                continue
            start = lo if st == "+" else hi
            prot, stop, cds = G.orf_in_transcript(genome, c, st, tx, start)
            if not cds or stop is None:
                continue
            # premature stop: a junction of the corrected chain lies 3' of the new stop codon, i.e. the
            # read-supported exon chain does not encode this ORF (NMD-type structure): recorded, never eligible
            n_cds_introns = len(G.introns_of(cds))
            ptc = n_cds_introns < len(new_ins)
            out.append(dict(model_id=f"revised:{u.unit_id}:read_corrected:{mid}", model_source="revised",
                            unit_hint=u.unit_id, contig=c, strand=st, cds_exons=G.exons_to_str(cds), n_exons=len(cds),
                            hybrid_shared_exon="", hybrid_parts=f"read_corrected:{mid}:" + ";".join(why),
                            premature_stop_before_last_chain_junction=bool(ptc)))
    return pd.DataFrame(out)


def main():
    (G.OUT / "checks").mkdir(parents=True, exist_ok=True)
    genome = G.Genome()
    M = G.read_tsv(G.OUT / "intermediate/models.tsv")
    UN = G.read_tsv(G.OUT / "intermediate/units.tsv")
    UN["candidate_models"] = UN.candidate_models.fillna("")
    C = G.read_tsv(G.SE / "intron_support_by_stage.tsv")
    contigs = sorted(set(M.contig) | set(C.contig))
    JE = G.JunctionEvidence(contigs)
    CD = published_cdna_introns()
    # ---- revised candidates (tested like any other model; selected or not by e03):
    #      hybrids (curated 5' + WBPS 3' and the reverse) and read-corrected versions of contradicted models
    H = pd.concat([build_hybrids(M, UN), build_read_corrected(M, UN, JE, genome)], ignore_index=True)
    if len(H):
        rows = []
        for r in H.itertuples():
            ex = G.exons_from_str(r.cds_exons)
            oc = G.orf_check(genome, r.contig, r.strand, ex)
            rows.append(dict(**r._asdict(), **oc))
        H = pd.DataFrame(rows).drop(columns=["Index"])
        H["span_start"] = H.cds_exons.map(lambda s: G.exons_from_str(s)[0][0])
        H["span_end"] = H.cds_exons.map(lambda s: G.exons_from_str(s)[-1][1])
        H["protein_length"] = H.protein.str.len()
        H["introns"] = H.cds_exons.map(lambda s: G.exons_to_str(G.introns_of(G.exons_from_str(s))))
        H["intron_dinucleotides"] = [";".join(G.intron_dinuc(genome, r.contig, r.strand, a, b)
                                              for a, b in G.introns_of(G.exons_from_str(r.cds_exons))) for r in H.itertuples()]
        H["contig_length"] = H.contig.map(genome.length)
        # identical CDS already in the catalogue -> drop
        known = set(zip(M.contig, M.strand, M.cds_exons))
        H = H[[(c, st, x) not in known for c, st, x in zip(H.contig, H.strand, H.cds_exons)]]
        H = H.drop_duplicates(["unit_hint", "cds_exons"])
        for u, g in H.groupby("unit_hint"):
            UN.loc[UN.unit_id == u, "candidate_models"] += ";" + ";".join(g.model_id)
    MA = pd.concat([M, H], ignore_index=True)
    G.write_tsv(MA, "intermediate/models_all.tsv", sort=["model_source", "model_id"])
    G.write_tsv(UN, "intermediate/units_with_revised.tsv", sort=["row_type", "unit_id"])
    MAi = MA.set_index("model_id")

    # ---- per unit x model x intron
    irows, mrows, jrows = [], [], []
    for u in UN.sort_values(["row_type", "unit_id"]).itertuples():
        for mid in [x for x in u.candidate_models.split(";") if x]:
            m = MAi.loc[mid]
            ex = G.exons_from_str(m.cds_exons)
            ins = G.introns_of(ex)
            order = sorted(range(len(ins)), key=lambda i: ins[i][0], reverse=(m.strand == "-"))
            classes = []
            for k5, i in enumerate(order, 1):
                s, e = ins[i]
                ev = JE.intron(m.contig, s, e)
                cd = sorted(CD.get((m.contig, s, e), set()))
                ev2 = dict(ev)
                cls = G.intron_class(ev2)
                if cd and cls["intron_evidence"] == "no_RNA_evidence":
                    cls.update(intron_evidence="RNA_supported", support_basis="published_cDNA_exact_splice")
                cls["supported_by_published_cDNA"] = bool(cd)
                if cd:   # support that also rests on an exact published cDNA splice is not marginal
                    cls["support_marginal"] = False
                    cls["marginal_reason"] = ""
                if cd and cls["support_basis"] not in ("published_cDNA_exact_splice",):
                    cls["support_basis"] = cls["support_basis"] + ";published_cDNA_exact_splice" if cls["support_basis"] != "none" else "published_cDNA_exact_splice"
                classes.append(cls["intron_evidence"])
                irows.append(dict(unit_id=u.unit_id, row_type=u.row_type, gene_id=u.gene_id, locus_ids=u.loci,
                                  model_id=mid, model_source=m.model_source, contig=m.contig, intron_start=s,
                                  intron_end=e, strand=m.strand, intron_length=e - s + 1, intron_index_5p=k5,
                                  n_introns_model=len(ins),
                                  splice_dinucleotides=G.intron_dinuc(genome, m.contig, m.strand, s, e),
                                  **{k: ev[k] for k in ("egg_full_rep1_unique", "egg_full_rep2_unique", "pooled_unique",
                                                        "pooled_all", "max_unique_one_library", "n_libraries_ge2_unique",
                                                        "best_stage_group", "best_stage_group_unique",
                                                        "stage_groups_with_reads", "est_exact_all",
                                                        "est_exact_excl_caveat", "est_by_library")},
                                  published_cdna_exact=";".join(cd),
                                  best_competitor=ev["best_competitor"],
                                  best_competitor_pooled_unique=ev["best_competitor_pooled_unique"],
                                  contradicted=ev["contradicted"], **cls))
            # junctions in the window, relative to this model
            lo, hi = min(a for a, _ in ex), max(b for _, b in ex)
            mset = set(ins)
            jun = JE.junctions_in_window(m.contig, lo - WINDOW, hi + WINDOW)
            n5 = n3 = nin = 0
            j5, j3, jin = [], [], []
            for j in jun:
                if (j["intron_start"], j["intron_end"]) in mset:
                    continue
                if j["xs_strand"] not in (m.strand, "."):
                    continue
                s, e = j["intron_start"], j["intron_end"]
                if m.strand == "+":
                    pos = "5p" if e < lo else ("3p" if s > hi else "in")
                else:
                    pos = "5p" if s > hi else ("3p" if e < lo else "in")
                tag = f"{s}-{e}:{j['pooled_unique']}"
                {"5p": j5, "3p": j3, "in": jin}[pos].append(tag)
                jrows.append(dict(unit_id=u.unit_id, model_id=mid, contig=m.contig, junction=f"{s}-{e}",
                                  xs_strand=j["xs_strand"], pooled_unique=j["pooled_unique"], position_vs_cds=pos))
            # start / stop consistency with spliced reads
            first = sorted(ex, reverse=(m.strand == "-"))[0]
            last = sorted(ex, reverse=(m.strand == "-"))[-1]
            start_flag = "not_assessable_no_junction_evidence"
            stop_flag = "not_assessable_no_junction_evidence"
            if j5:
                start_flag = "consistent_UTR_junction_upstream_of_start"
            if j3:
                stop_flag = "consistent_UTR_junction_downstream_of_stop"
            for t in jin:
                s, e = map(int, t.split(":")[0].split("-"))
                # junction from upstream of the start into the first coding exon, or out of the last coding exon
                # to downstream of the stop: the reading frame of the model cannot be the transcript's
                if m.strand == "+":
                    if s < lo and first[0] <= e + 1 <= first[1]:
                        start_flag = "inconsistent_junction_into_first_coding_exon"
                    if e > hi and last[0] <= s - 1 <= last[1]:
                        stop_flag = "inconsistent_junction_out_of_last_coding_exon"
                else:
                    if e > hi and first[0] <= s - 1 <= first[1]:
                        start_flag = "inconsistent_junction_into_first_coding_exon"
                    if s < lo and last[0] <= e + 1 <= last[1]:
                        stop_flag = "inconsistent_junction_out_of_last_coding_exon"
            # RNA-supported junctions (>= 2 pooled unique fragments, gene strand) lying entirely inside one coding
            # exon of this model: the model treats a spliced-out sequence as coding (not part of the 'contradicted'
            # rule of the expression team; used only as a tie-break and a flag)
            inside = []
            for t in jin:
                s, e = map(int, t.split(":")[0].split("-"))
                if any(a < s and e < b for a, b in ex):
                    inside.append(t)
            mc = G.model_class(classes)
            # the same class without the published-cDNA source (= the expression team's sources: RNA-seq + EST)
            cls_x = [("RNA_supported" if (r["supported_by_rnaseq"] or r["supported_by_est"]) and not r["contradicted"]
                      else ("contradicted_by_RNA" if r["contradicted"] else "no_RNA_evidence")) for r in irows[-len(ins):]] if ins else []
            mc_x = G.model_class(cls_x)
            own = irows[-len(ins):] if ins else []
            n_sup = sum(c == "RNA_supported" for c in classes)
            n_marg = sum(1 for r in own if r["support_marginal"])
            mrows.append(dict(unit_id=u.unit_id, row_type=u.row_type, gene_id=u.gene_id, locus_ids=u.loci,
                              model_id=mid, model_source=m.model_source,
                              model_construction=G.model_construction(mid, m.model_source),
                              model_evidence_sources=G.evidence_sources(own),
                              model_support_strength=G.support_strength(len(ins), n_sup, n_marg),
                              n_supported_nonmarginal=n_sup - n_marg,
                              contig=m.contig, strand=m.strand,
                              cds_exons=m.cds_exons, n_exons=int(m.n_exons), n_introns=len(ins),
                              n_supported=sum(c == "RNA_supported" for c in classes),
                              n_supported_marginal=sum(1 for r in irows[-len(ins):] if r["support_marginal"]) if ins else 0,
                              n_supported_by_rnaseq=sum(1 for r in irows[-len(ins):] if r["supported_by_rnaseq"]) if ins else 0,
                              n_supported_by_est=sum(1 for r in irows[-len(ins):] if r["supported_by_est"]) if ins else 0,
                              n_supported_by_published_cdna=sum(1 for r in irows[-len(ins):] if r["supported_by_published_cDNA"]) if ins else 0,
                              n_contradicted=sum(c == "contradicted_by_RNA" for c in classes),
                              n_no_evidence=sum(c == "no_RNA_evidence" for c in classes),
                              model_evidence_class=mc, model_evidence_class_rnaseq_est_only=mc_x,
                              protein_length=int(m.protein_length),
                              has_start_met=bool(m.has_start_met), has_stop=bool(m.has_stop),
                              internal_stops=int(m.internal_stops), frame_ok=bool(m.frame_ok),
                              complete_orf=bool(m.has_start_met and m.has_stop and m.internal_stops == 0 and m.frame_ok),
                              start_vs_reads=start_flag, stop_vs_reads=stop_flag,
                              utr_junctions_5p=";".join(j5), utr_junctions_3p=";".join(j3),
                              nonmodel_junctions_within_cds_span=";".join(jin),
                              n_junctions_inside_coding_exons=len(inside),
                              n_read_conflicts=(sum(c == "contradicted_by_RNA" for c in classes) + len(inside)
                                                + int(start_flag.startswith("inconsistent")) + int(stop_flag.startswith("inconsistent"))),
                              junctions_inside_coding_exons=";".join(inside)))
    I = pd.DataFrame(irows)
    MDL = pd.DataFrame(mrows)
    # support_marginal is only set on supported introns; a marginal flag on a non-supported intron cannot occur
    assert (MDL.n_supported_marginal <= MDL.n_supported).all()
    G.write_tsv(I, "model_intron_evidence.tsv", sort=["row_type", "unit_id", "model_source", "model_id", "intron_index_5p"])
    G.write_tsv(MDL, "model_evidence.tsv", sort=["row_type", "unit_id", "model_source", "model_id"])
    G.write_tsv(pd.DataFrame(jrows), "intermediate/junction_context.tsv",
                sort=["unit_id", "model_id", "junction"])

    # ---- check: recount vs the expression team's tables (every intron they tested)
    chk = []
    for r in C.drop_duplicates(["contig", "intron_start", "intron_end"]).itertuples():
        ev = JE.intron(r.contig, int(r.intron_start), int(r.intron_end))
        chk.append(dict(contig=r.contig, intron_start=r.intron_start, intron_end=r.intron_end,
                        pooled_unique_theirs=r.pooled_p1_unique, pooled_unique_ours=ev["pooled_unique"],
                        egg_full_theirs=r.p1u__egg_fulldepth,
                        egg_full_ours=ev["egg_full_rep1_unique"] + ev["egg_full_rep2_unique"],
                        nlib_ge2_theirs=r.nlib_p1u_ge2__all, nlib_ge2_ours_incl_full_egg_excl_10M_egg=ev["n_libraries_ge2_unique"],
                        competitor_theirs=r.best_competitor_pooled_p1_unique, competitor_ours=ev["best_competitor_pooled_unique"],
                        contradicted_theirs=bool(r.contradicted), contradicted_ours=ev["contradicted"],
                        est_theirs=r.est_exact, est_ours=ev["est_exact_all"],
                        est_excl_theirs=r.est_exact_excl_caveat_libs, est_excl_ours=ev["est_exact_excl_caveat"]))
    K = pd.DataFrame(chk)
    for a in ("pooled_unique", "egg_full", "competitor", "contradicted", "est", "est_excl"):
        K[f"{a}_equal"] = K[f"{a}_theirs"].astype(float).fillna(0) == K[f"{a}_ours"].astype(float).fillna(0)
    G.write_tsv(K, "checks/check_intron_recount_vs_expression_team.tsv", sort=["contig", "intron_start", "intron_end"])
    eq = {c: int(K[c].sum()) for c in K.columns if c.endswith("_equal")}
    print("recount check (equal / n):", eq, len(K))
    print(MDL.groupby(["model_source", "model_evidence_class"]).size().to_string())


if __name__ == "__main__":
    main()
