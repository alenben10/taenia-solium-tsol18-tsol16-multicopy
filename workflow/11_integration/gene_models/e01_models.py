#!/usr/bin/env python3
"""E1 step 1: catalogue of every T. solium (WBPS assembly) antigen-family / oncA-like gene model.

Units ("rows" of the later tables):
  * gene  : every tsol_wbps gene of results/antigen_family/family_union_genes.tsv (60);
  * locus : every final-family module-10 locus of the WBPS assembly (locus_membership_r1.tsv, classes OAF_member,
            OAF_oncA_mixed, oncA_like, family_associated_noFnIII) that has a curated model (tsol_curated.gff3) or a
            locus model tested by the expression team (splice_evidence/model_exons.tsv, locus_model:*).
Models: WBPS19 (selected transcript, CDS from the GFF3), module-10 curated (CDS), locus model (miniprot exons of an
r1-addition locus). Every model is translated from the genome and compared with its stored protein.
Gene -> locus links: module 10's own self-mapping (members_without_locus.tsv: overlapping_loci,
supplementary_locus) plus same-strand coordinate overlap with the model of a final-family locus.

Writes intermediate/models.tsv, intermediate/gene_locus_links.tsv, intermediate/units.tsv.
"""
import re
import sys
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
import gmlib as G  # noqa: E402

FAMILY_CLASSES = ["OAF_member", "OAF_oncA_mixed", "oncA_like", "family_associated_noFnIII"]


def overlap(a, b):
    return max(0, min(a[1], b[1]) - max(a[0], b[0]) + 1)


def cds_overlap(ex1, ex2):
    return sum(overlap(x, y) for x in ex1 for y in ex2)


def main():
    (G.OUT / "intermediate").mkdir(parents=True, exist_ok=True)
    genome = G.Genome()
    U = G.read_tsv(G.AF / "family_union_genes.tsv")
    U = U[U.tag == "tsol_wbps"].copy()
    genes = sorted(U.gene_id)
    prot = G.read_fasta(G.PROTEOME, key=lambda h: h.split()[0].split("|")[1])

    rows = []
    # ---- WBPS models
    W = G.wbps_cds_models(genes)
    for g in genes:
        m = W[g]
        oc = G.orf_check(genome, m["contig"], m["strand"], m["cds"])
        stored = prot.get(g, "")
        rows.append(dict(model_id=f"WBPS:{g}", model_source="WBPS", unit_hint=g, contig=m["contig"], strand=m["strand"],
                         cds_exons=G.exons_to_str(m["cds"]), n_exons=len(m["cds"]), transcript_id=m["transcript_id"],
                         stored_protein=stored, **oc))
    # ---- curated models (module 10, round 0)
    C = G.curated_models()
    cfa = G.read_fasta(G.AF / "tsol_curated.faa")
    for loc in sorted(C):
        m = C[loc]
        oc = G.orf_check(genome, m["contig"], m["strand"], m["cds"])
        rows.append(dict(model_id=f"curated:{loc}", model_source="curated", unit_hint=loc, contig=m["contig"],
                         strand=m["strand"], cds_exons=G.exons_to_str(m["cds"]), n_exons=len(m["cds"]),
                         transcript_id="", stored_protein=cfa.get(loc, "").rstrip("*"), **oc))
    # ---- locus models (r1 additions; expression team's model_exons.tsv)
    ME = G.read_tsv(G.SE / "model_exons.tsv")
    lm = ME[ME.model_source.str.startswith("locus_model:")]
    lpf = G.read_fasta(G.ROOT / "data/antigen_family/loci/locus_proteins.faa")
    for ms, g in lm.groupby("model_source"):
        loc = ms.split(":", 1)[1]
        ex = sorted(zip(g.exon_start, g.exon_end))
        st = g.model_strand.iloc[0]
        oc = G.orf_check(genome, g.contig.iloc[0], st, ex)
        rows.append(dict(model_id=f"locus_model:{loc}", model_source="locus_model", unit_hint=loc,
                         contig=g.contig.iloc[0], strand=st, cds_exons=G.exons_to_str(ex), n_exons=len(ex),
                         transcript_id="", stored_protein=lpf.get(loc, "").rstrip("*"), **oc))
    M = pd.DataFrame(rows)
    M["span_start"] = M.cds_exons.map(lambda s: G.exons_from_str(s)[0][0])
    M["span_end"] = M.cds_exons.map(lambda s: G.exons_from_str(s)[-1][1])
    M["protein_length"] = M.protein.str.len()
    M["translation_equals_stored"] = M.protein == M.stored_protein
    M["stored_protein_length"] = M.stored_protein.str.len()
    M["introns"] = M.cds_exons.map(lambda s: G.exons_to_str(G.introns_of(G.exons_from_str(s))))
    M["intron_dinucleotides"] = [
        ";".join(G.intron_dinuc(genome, r.contig, r.strand, a, b) for a, b in G.introns_of(G.exons_from_str(r.cds_exons)))
        for r in M.itertuples()]
    M["contig_length"] = M.contig.map(genome.length)
    M = M.drop(columns=["stored_protein"])
    G.write_tsv(M, "intermediate/models.tsv", sort=["model_source", "model_id"])

    # ---- loci (final family classes, WBPS assembly)
    LM = G.read_tsv(G.AF / "locus_membership_r1.tsv")
    LM = LM[(LM.tag == "tsol_wbps")]
    SUP = G.read_tsv(G.AF / "locus_membership_r1_supplement.tsv")
    SUP = SUP[SUP.tag == "tsol_wbps"]
    loci = pd.concat([LM[["locus", "source", "contig", "start", "end", "strand", "family_class", "contig_edge"]],
                      SUP.assign(contig_edge=False)[["locus", "source", "contig", "start", "end", "strand", "family_class",
                                                     "contig_edge"]]])
    loci["start"] = loci.start.astype(int); loci["end"] = loci.end.astype(int)
    FL = G.read_tsv(G.AF / "family_loci.tsv")
    FL = FL[FL.assembly_tag == "tsol_wbps"].set_index("locus")
    model_of = {r.unit_hint: r for r in M.itertuples() if r.model_source in ("curated", "locus_model")}

    # ---- gene -> locus links
    MW = G.read_tsv(G.AF / "members_without_locus.tsv")
    MW = MW[(MW.proteome_tag == "tsol_wbps") & (MW.assembly == "tsol_wbps")].set_index("gene_id")
    links = []
    for g in genes:
        wm = W[g]
        gspan = (wm["cds"][0][0], wm["cds"][-1][1])
        via = {}
        if g in MW.index:
            r = MW.loc[g]
            for l in str(r.overlapping_loci).split(";"):
                if l and l != "nan":
                    via.setdefault(l, set()).add("module10_selfmap_overlapping_loci")
            if isinstance(r.supplementary_locus, str) and r.supplementary_locus:
                via.setdefault(r.supplementary_locus, set()).add("module10_supplementary_locus")
        for lr in loci.itertuples():
            if lr.contig != wm["contig"]:
                continue
            ov = overlap(gspan, (lr.start, lr.end))
            if ov > 0 and lr.strand == wm["strand"]:
                via.setdefault(lr.locus, set()).add("coordinate_overlap_same_strand")
        for l, srcs in sorted(via.items()):
            lr = loci[loci.locus == l]
            lclass = lr.family_class.iloc[0] if len(lr) else "NA"
            mm = model_of.get(l)
            cov = ""
            if mm is not None:
                lex = G.exons_from_str(mm.cds_exons)
                cov = cds_overlap(wm["cds"], lex) / max(1, sum(b - a + 1 for a, b in lex))
            links.append(dict(gene_id=g, locus=l, link_source=";".join(sorted(srcs)), locus_family_class=lclass,
                              locus_source=(lr.source.iloc[0] if len(lr) else "NA"),
                              locus_has_curated_model=f"curated:{l}" in set(M.model_id),
                              locus_has_locus_model=f"locus_model:{l}" in set(M.model_id),
                              locus_model_cds_covered_by_wbps_cds=cov,
                              family_loci_existing_model_class=(FL.existing_model_class.get(l) if l in FL.index else "NA")))
    LK = pd.DataFrame(links)
    G.write_tsv(LK, "intermediate/gene_locus_links.tsv", sort=["gene_id", "locus"])

    # ---- units
    # A linked locus gets its own row (and is not a candidate model of the gene) when its family class differs
    # from the gene's, less than half of its model CDS is covered by the gene's WBPS CDS, and the gene is not a
    # family_associated_noFnIII gene (module 10 places those inside OAF loci, noFnIII_genomic_context.tsv).
    fcls = U.set_index("gene_id").family_class
    own_row = set()
    for r in LK.itertuples():
        cov = r.locus_model_cds_covered_by_wbps_cds
        if (r.locus_has_curated_model or r.locus_has_locus_model) and r.locus_family_class != fcls[r.gene_id] \
                and fcls[r.gene_id] != "family_associated_noFnIII" and cov != "" and float(cov) < 0.5:
            own_row.add(r.locus)
    UU = []
    for g in genes:
        wm = W[g]
        gspan = (wm["cds"][0][0], wm["cds"][-1][1])
        lk = LK[LK.gene_id == g]
        cands = [f"WBPS:{g}"]
        for r in lk.itertuples():
            for pref in ("curated", "locus_model"):
                mid = f"{pref}:{r.locus}"
                if mid in set(M.model_id):
                    mm = M[M.model_id == mid].iloc[0]
                    # a candidate model must lie on the same strand and overlap the gene span
                    if mm.strand == wm["strand"] and overlap(gspan, (mm.span_start, mm.span_end)) > 0 \
                            and r.locus not in own_row:
                        cands.append(mid)
        UU.append(dict(unit_id=g, row_type="gene", gene_id=g, loci=";".join(sorted(lk.locus)) if len(lk) else "",
                       contig=wm["contig"], strand=wm["strand"], start=wm["cds"][0][0], end=wm["cds"][-1][1],
                       family_class=fcls[g], candidate_models=";".join(cands), note=""))
    # loci with a curated / locus model, not linked to any family gene, in the final family classes
    linked = set(LK.locus) - own_row
    fam = loci[loci.family_class.isin(FAMILY_CLASSES)]
    for lr in fam.sort_values("locus").itertuples():
        cands = [m for m in (f"curated:{lr.locus}", f"locus_model:{lr.locus}") if m in set(M.model_id)]
        if not cands:
            continue
        if lr.locus in linked:
            continue
        mm = M[M.model_id == cands[0]].iloc[0]
        note = ("WBPS model of " + ";".join(sorted(LK[LK.locus == lr.locus].gene_id)) + " spans this locus but is a "
                "different family class and covers < 50 % of the locus model CDS") if lr.locus in own_row else ""
        UU.append(dict(unit_id=lr.locus, row_type="locus_without_gene_model", gene_id="", loci=lr.locus, note=note,
                       contig=lr.contig, strand=lr.strand, start=int(mm.span_start), end=int(mm.span_end),
                       family_class=lr.family_class, candidate_models=";".join(cands)))
    UD = pd.DataFrame(UU)
    G.write_tsv(UD, "intermediate/units.tsv", sort=["row_type", "unit_id"])
    # loci not given a row (for the summary): final-family loci of the WBPS assembly by reason
    rest = []
    for lr in fam.sort_values("locus").itertuples():
        has = any(m in set(M.model_id) for m in (f"curated:{lr.locus}", f"locus_model:{lr.locus}"))
        if lr.locus in linked:
            why = "linked_to_family_gene_row"
        elif has:
            why = "own_row"
        elif lr.source == "orf_only" or lr.locus.split(":")[1].startswith("O"):
            why = "ORF_only_fragment_no_gene_model"
        else:
            why = "no_curated_or_locus_model_and_no_family_gene"
        rest.append(dict(locus=lr.locus, source=lr.source, family_class=lr.family_class, contig=lr.contig,
                         start=lr.start, end=lr.end, strand=lr.strand, status=why))
    G.write_tsv(pd.DataFrame(rest), "intermediate/final_family_loci_status.tsv", sort=["locus"])
    print(UD.row_type.value_counts().to_string())
    print("translation == stored:", M.groupby("model_source").translation_equals_stored.agg(["sum", "size"]).to_string())


if __name__ == "__main__":
    main()
