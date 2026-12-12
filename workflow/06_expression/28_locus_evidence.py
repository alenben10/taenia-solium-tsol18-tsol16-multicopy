#!/usr/bin/env python3
"""Brief B, step 28: per-locus evidence tables for the gene-model team (RNA-seq pass 1 / pass 2 and ESTs).

Candidate introns per merged locus (loci.tsv):
  * every intron of every tested model (model_introns.tsv: WBPS:<gene> and curated:<locus>), one row per
    (intron, model); `shared_wbps_curated` = the identical intron is in both a WBPS and a curated model;
  * `novel`: every other junction whose intron lies inside [window_start - 2 kb, window_end + 2 kb] and that has
    >= 2 unique fragments (NH:i:1) in at least one library in pass 1 or pass 2, or is spliced exactly by >= 1
    EST (primary alignment, anchors >= 8); `novel_shares_start_with` / `novel_shares_end_with` name the model
    introns (if any) with the same intron start / end (genomic left / right splice site).
Counts per library come from the 22_junctions.py tables (convention there; identical for all libraries).
Contradiction (per model intron): a competing junction = observed junction sharing exactly one of the two
  splice sites; pooled pass-1 unique fragments over the 31 non-egg 10 M libraries + the 2 full-depth egg BAMs (the
  10 M egg BAMs are left out of every pool because their reads are a subset of the full-depth ones); contradicted
  if the best competitor has >= max(2, 10 x the intron's own pooled unique fragments).
Exon coverage per locus x model x library (pass-1 BAMs and the two full-depth egg BAMs; primary alignments of
  mapped reads only; a fragment (read pair) counted once): fragments with an aligned block overlapping >= 1 base
  of a model exon (all; MAPQ >= 10 = at least one such read with MAPQ >= 10); the same split by transcript
  strand for the stranded (ISR, dUTP: read 1 antisense) libraries (sense / antisense relative to the model);
  fragments with an aligned block in a model intron; in the 500-bp 5' and 3' flanks (model strand);
  RPM = per million primary-mapped fragments of the library (fragstats).
ESTs: est_locus_hits.tsv (every EST alignment, primary and secondary, overlapping a locus window) and the EST
  columns of the intron tables (primary alignments, exact intron, anchors >= 8).
Per-stage-group contradiction (fix-back B): the same rule applied within each stage group (10 M libraries summed;
  egg = the 2 full-depth egg BAMs, `egg_fulldepth`): contradicted_stage_groups, competitor_dominant_stage_groups
  (competitor >= 2 unique and > own), competitor_by_stage_group (group:own vs competitor:count).
EST stage caveat (fix-back B): est_stage_caveat of the EST library (27_est_align.py) carried into est_locus_hits.tsv and
  est_intron_support.tsv (est_exact_caveat_libs / est_exact_excl_caveat_libs = ESTs from flagged / unflagged libraries).
  est_support_by_library.tsv: locus x EST library (primary alignments overlapping the locus window): ESTs, ESTs on
  exons of a family model (curated / locus_model / ORF / WBPS family_member), ESTs with an anchored intron within the
  window +- 2 kb, distinct model introns spliced exactly (by model set), other introns spliced.
  est_library_locus_share.tsv: per EST library, aligned ESTs (primary) and how many / what share fall on exons of family
  models at current OAF loci, at current oncA-like loci and at TSOL18 (tsol_wbps:L050).
Outputs (results/expression/splice_evidence/): candidate_introns.tsv, intron_support_by_library.tsv,
  intron_support_by_stage.tsv, exon_coverage.tsv, est_locus_hits.tsv, est_intron_support.tsv,
  est_support_by_library.tsv, est_library_locus_share.tsv
Usage: python3 -I 28_locus_evidence.py [REPO_ROOT]       (run under slots.py 1)
"""
import collections, sys
from pathlib import Path
import numpy as np
import pandas as pd
import pysam

ROOT = Path(sys.argv[1]).resolve() if len(sys.argv) > 1 else Path(__file__).resolve().parents[2]
SE = ROOT / "results/expression/splice_evidence"
J1 = ROOT / "data/rnaseq/hisat2/junctions"; P2 = ROOT / "data/rnaseq/hisat2/pass2"
NOVEL_WIN = 2000; FLANK = 500


def load_junctions(path, lab, contigs):
    d = pd.read_csv(path, sep="\t", usecols=["contig", "intron_start", "intron_end", "strand", "xs_plus", "xs_minus",
                                              "dinuc_fwd", "fragments", "fragments_unique", "max_anchor"])
    d = d[d.contig.isin(contigs)].copy(); d["library"] = lab
    return d


def main():
    L = pd.read_csv(SE / "loci.tsv", sep="\t")
    MI = pd.read_csv(SE / "model_introns.tsv", sep="\t")
    ME = pd.read_csv(SE / "model_exons.tsv", sep="\t")
    LIB = pd.read_csv(SE / "libraries.tsv", sep="\t"); LIB = LIB[LIB.status == "ok"]
    contigs = set(L.contig)
    j1, j2 = [], []
    for lab in LIB.library:
        j1.append(load_junctions(J1 / f"{lab}.junctions.tsv.gz", lab, contigs))
        p = P2 / f"{lab}.junctions.tsv.gz"
        if (P2 / f"{lab}.done").exists():
            j2.append(load_junctions(p, lab, contigs))
    J1d = pd.concat(j1); J2d = pd.concat(j2) if j2 else J1d.iloc[0:0].copy()
    have_p2 = set(J2d.library)
    # EST
    EA = pd.read_csv(SE / "est_alignments.tsv.gz", sep="\t")
    EJ = pd.read_csv(SE / "est_junctions.tsv.gz", sep="\t")
    ER = pd.read_csv(ROOT / "manifests/rnaseq_est_records.tsv", sep="\t", dtype=str).set_index("accession")
    EJ = EJ[EJ.anchor_ok & EJ.contig.isin(contigs)].copy()
    EJ["stage_group_est"] = EJ.accession.map(ER.stage_group_est); EJ["clone_lib"] = EJ.accession.map(ER.clone_lib)
    ER["est_stage_caveat"] = ER.est_stage_caveat.fillna("")
    EJ["est_stage_caveat"] = EJ.accession.map(ER.est_stage_caveat).fillna("")

    # ---------------- candidate introns
    cand = []
    for r in MI.itertuples():
        cand.append(dict(locus_id=r.locus_id, contig=r.contig, intron_start=r.intron_start, intron_end=r.intron_end,
                         strand=r.model_strand, model_source=r.model_source, model_id=r.model_id, model_note=r.model_note,
                         intron_index_genomic=r.intron_index_genomic, intron_index_5p=r.intron_index_5p,
                         n_introns_model=r.n_introns_model, dinuc_fwd=r.dinuc_fwd, dinuc_strand=r.dinuc_model_strand,
                         shared_wbps_curated=r.shared_wbps_curated, intron_in_sets=r.intron_in_sets,
                         model_biotype=r.model_biotype))
    gu1 = J1d.groupby(["contig", "intron_start", "intron_end"]).fragments_unique.max()
    gu2 = J2d.groupby(["contig", "intron_start", "intron_end"]).fragments_unique.max() if len(J2d) else pd.Series(dtype=int)
    xs = J1d.groupby(["contig", "intron_start", "intron_end"])[["xs_plus", "xs_minus"]].sum()
    dn = J1d.groupby(["contig", "intron_start", "intron_end"]).dinuc_fwd.first()
    est_set = EJ.groupby(["contig", "intron_start", "intron_end"]).accession.nunique()
    est_str = EJ.groupby(["contig", "intron_start", "intron_end"]).strand.agg(lambda s: s.mode().iloc[0])
    estdn = EJ.groupby(["contig", "intron_start", "intron_end"]).dinuc_fwd.first()
    keys = set(gu1[gu1 >= 2].index) | set(gu2[gu2 >= 2].index) | set(est_set.index)
    RCm = {"CT-AC": "GT-AG", "CT-GC": "GC-AG", "GT-AT": "AT-AC"}
    for loc in L.itertuples():
        mi = MI[MI.locus_id == loc.locus_id]
        mset = set(zip(mi.intron_start, mi.intron_end))
        lo, hi = loc.window_start - NOVEL_WIN, loc.window_end + NOVEL_WIN
        for (c, s, e) in sorted(k for k in keys if k[0] == loc.contig and k[1] >= lo and k[2] <= hi):
            if (s, e) in mset:
                continue
            if (c, s, e) in xs.index:
                xp, xm = xs.loc[(c, s, e)]; st = "+" if xp > xm else "-" if xm > xp else "."
            else:
                st = est_str.get((c, s, e), ".")
            fwd = dn.get((c, s, e), estdn.get((c, s, e), ""))
            ds = fwd if st != "-" else RCm.get(fwd, "rc:" + fwd)
            cand.append(dict(locus_id=loc.locus_id, contig=c, intron_start=s, intron_end=e, strand=st,
                             model_source="novel", model_id="", model_note="", intron_index_genomic=np.nan,
                             intron_index_5p=np.nan, n_introns_model=np.nan, dinuc_fwd=fwd, dinuc_strand=ds,
                             shared_wbps_curated=False, intron_in_sets="novel", model_biotype="",
                             novel_shares_start_with=";".join(f"{m.model_source}#{m.intron_index_5p}" for m in mi.itertuples() if m.intron_start == s),
                             novel_shares_end_with=";".join(f"{m.model_source}#{m.intron_index_5p}" for m in mi.itertuples() if m.intron_end == e)))
    C = pd.DataFrame(cand)
    for col in ("novel_shares_start_with", "novel_shares_end_with"):
        C[col] = C[col].fillna("")
    C = C.merge(L[["locus_id", "locus_key", "start", "end", "window_start", "window_end", "oaf_loci", "wbps_oaf_genes",
                   "wbps_oncA_like_genes", "wbps_models_tested", "r1_addition_loci", "current_OAF_locus",
                   "current_oncA_like_locus", "prerevision_only"]].rename(columns={"start": "locus_start", "end": "locus_end"}),
                on="locus_id")
    C["length"] = C.intron_end - C.intron_start + 1

    # ---------------- competition / contradiction (pooled pass-1 unique over all libraries)
    # pooled = all 10 M libraries + the 2 full-depth egg BAMs, but NOT the 10 M egg BAMs (their reads are a subset of
    # the full-depth egg BAMs; counting both would double-count)
    full_runs = set(LIB[LIB.depth == "full_depth_existing_bam"].run)
    excl = set(LIB[(LIB.depth == "first_10M_pairs") & LIB.run.isin(full_runs)].library)
    Jp = J1d[~J1d.library.isin(excl)]
    pool = Jp.groupby(["contig", "intron_start", "intron_end"]).fragments_unique.sum()
    pool_all = Jp.groupby(["contig", "intron_start", "intron_end"]).fragments.sum()
    pdf = pool.reset_index()
    by_s = {k: g for k, g in pdf.groupby(["contig", "intron_start"])}
    by_e = {k: g for k, g in pdf.groupby(["contig", "intron_end"])}
    comp = []
    for r in C.itertuples():
        own = int(pool.get((r.contig, r.intron_start, r.intron_end), 0))
        cs = []
        for g in (by_s.get((r.contig, r.intron_start)), by_e.get((r.contig, r.intron_end))):
            if g is not None:
                cs += [(int(u), s, e) for s, e, u in zip(g.intron_start, g.intron_end, g.fragments_unique)
                       if not (s == r.intron_start and e == r.intron_end)]
        best = max(cs) if cs else (0, None, None)
        comp.append(dict(pooled_p1_unique=own, pooled_p1_all=int(pool_all.get((r.contig, r.intron_start, r.intron_end), 0)),
                         best_competitor=(f"{best[1]}-{best[2]}" if best[1] else ""), best_competitor_pooled_p1_unique=best[0],
                         contradicted=bool(best[0] >= max(2, 10 * own))))
    C = pd.concat([C.reset_index(drop=True), pd.DataFrame(comp)], axis=1)
    # per stage group (fix-back B, item 4): the same rule within each stage group = the 10 M libraries of the group
    # summed (egg: the 2 full-depth egg BAMs, label egg_fulldepth, instead of the 10 M egg BAMs). A competitor is
    # "dominant" in a group if it has >= 2 unique fragments there and more than the model intron; the intron is
    # "contradicted" in a group if the competitor has >= max(2, 10 x own) there.
    grp_of = {lb.library: (lb.stage_group + "_fulldepth" if lb.depth == "full_depth_existing_bam" else lb.stage_group)
              for lb in LIB.itertuples() if lb.library not in excl}
    Js = Jp.assign(grp=Jp.library.map(grp_of)).groupby(["grp", "contig", "intron_start", "intron_end"]).fragments_unique.sum()
    sg_s, sg_e, sg_own = {}, {}, {}
    for (gname, c, s, e), u in Js.items():
        sg_own[(gname, c, s, e)] = int(u)
        sg_s.setdefault((gname, c, s), []).append((int(u), s, e))
        sg_e.setdefault((gname, c, e), []).append((int(u), s, e))
    groups = sorted(set(grp_of.values()))
    cdom, ccon, cdet = [], [], []
    for r in C.itertuples():
        dom, con, det = [], [], []
        for gname in groups:
            own = sg_own.get((gname, r.contig, r.intron_start, r.intron_end), 0)
            cs = [x for x in sg_s.get((gname, r.contig, r.intron_start), []) + sg_e.get((gname, r.contig, r.intron_end), [])
                  if not (x[1] == r.intron_start and x[2] == r.intron_end)]
            b = max(cs) if cs else (0, None, None)
            if b[0] >= 2 and b[0] > own:
                dom.append(gname); det.append(f"{gname}:{own}vs{b[1]}-{b[2]}:{b[0]}")
            if b[0] >= max(2, 10 * own):
                con.append(gname)
        cdom.append(",".join(dom)); ccon.append(",".join(con)); cdet.append(";".join(det))
    C["competitor_dominant_stage_groups"] = cdom
    C["contradicted_stage_groups"] = ccon
    C["contradicted_any_stage_group"] = [bool(x) for x in ccon]
    C["competitor_by_stage_group"] = cdet
    C["intron_row"] = [f"{a}|{c}:{s}-{e}|{m}|{t}" for a, c, s, e, m, t in zip(C.locus_id, C.contig, C.intron_start,
                                                                             C.intron_end, C.model_source, C.model_id)]
    assert C.intron_row.is_unique
    C.to_csv(SE / "candidate_introns.tsv", sep="\t", index=False)

    # ---------------- long table per library
    k = ["contig", "intron_start", "intron_end"]
    a1 = J1d[k + ["library", "fragments", "fragments_unique"]].rename(columns={"fragments": "p1_fragments", "fragments_unique": "p1_unique"})
    a2 = J2d[k + ["library", "fragments", "fragments_unique"]].rename(columns={"fragments": "p2_fragments", "fragments_unique": "p2_unique"})
    base = C[["intron_row", "locus_id", "locus_key", "oaf_loci", "contig", "intron_start", "intron_end", "strand", "length",
              "model_source", "model_id", "intron_index_genomic", "intron_index_5p", "dinuc_strand", "shared_wbps_curated",
              "novel_shares_start_with", "novel_shares_end_with", "intron_in_sets"]]
    lm = LIB[["library", "run", "study", "stage_group", "depth", "primary_mapped_fragments"]]
    LONG = base.merge(lm, how="cross").merge(a1, on=k + ["library"], how="left").merge(a2, on=k + ["library"], how="left")
    for c in ("p1_fragments", "p1_unique"):
        LONG[c] = LONG[c].fillna(0).astype(int)
    for c in ("p2_fragments", "p2_unique"):
        LONG[c] = np.where(LONG.library.isin(have_p2), LONG[c].fillna(0), np.nan)
    LONG["pass2_available"] = LONG.library.isin(have_p2)
    LONG.to_csv(SE / "intron_support_by_library.tsv", sep="\t", index=False)

    # ---------------- EST intron support
    est_rows = []
    for r in C.itertuples():
        e = EJ[(EJ.contig == r.contig) & (EJ.intron_start == r.intron_start) & (EJ.intron_end == r.intron_end)]
        d = dict(intron_row=r.intron_row, est_exact=e.accession.nunique(), est_exact_mapq10=e[e.mapq >= 10].accession.nunique())
        for sg, g in e.groupby("stage_group_est"):
            d[f"est__{sg}"] = g.accession.nunique()
        d["est_by_library"] = ";".join(f"{lb}:{g.accession.nunique()}" for lb, g in e.groupby("clone_lib"))
        d["est_accessions"] = ",".join(sorted(e.accession.unique()))
        cv = e[e.est_stage_caveat != ""]
        d["est_exact_caveat_libs"] = cv.accession.nunique()
        d["est_exact_excl_caveat_libs"] = e[e.est_stage_caveat == ""].accession.nunique()
        d["est_stage_caveat"] = ",".join(sorted(set(cv.est_stage_caveat)))
        est_rows.append(d)
    EST = pd.DataFrame(est_rows)
    estc = [c for c in EST.columns if c.startswith("est__")]
    EST[estc] = EST[estc].fillna(0).astype(int)
    for c in ("est_by_library", "est_accessions", "est_stage_caveat"):
        EST[c] = EST[c].fillna("")
    # column order: original columns first, caveat columns appended
    EST = EST[["intron_row", "est_exact", "est_exact_mapq10"] + sorted(estc) +
              ["est_by_library", "est_accessions", "est_exact_caveat_libs", "est_exact_excl_caveat_libs", "est_stage_caveat"]]
    EST = C[["intron_row", "locus_id", "locus_key", "oaf_loci", "contig", "intron_start", "intron_end", "strand",
             "model_source", "model_id", "intron_index_5p", "shared_wbps_curated"]].merge(EST, on="intron_row")
    EST.to_csv(SE / "est_intron_support.tsv", sep="\t", index=False)

    # ---------------- wide by stage
    t10 = LONG[LONG.depth == "first_10M_pairs"]
    W = C.drop(columns=["window_start", "window_end"]).copy().set_index("intron_row")
    n_by_stage = LIB[LIB.depth == "first_10M_pairs"].stage_group.value_counts()
    for sg in sorted(n_by_stage.index):
        g = t10[t10.stage_group == sg].groupby("intron_row")
        W[f"p1u__{sg}"] = g.p1_unique.sum(); W[f"p1a__{sg}"] = g.p1_fragments.sum()
        W[f"p2u__{sg}"] = g.p2_unique.sum(min_count=1)
        W[f"nlib_p1u_ge2__{sg}"] = g.p1_unique.apply(lambda x: int((x >= 2).sum()))
        W[f"nlib__{sg}"] = int(n_by_stage[sg])
    for st, g in t10.groupby("study"):
        W[f"p1u_study__{st}"] = g.groupby("intron_row").p1_unique.sum()
    ef = LONG[LONG.depth == "full_depth_existing_bam"].groupby("intron_row")
    W["p1u__egg_fulldepth"] = ef.p1_unique.sum(); W["p1a__egg_fulldepth"] = ef.p1_fragments.sum()
    W["p2u__egg_fulldepth"] = ef.p2_unique.sum(min_count=1)
    W["p1u__all_10M"] = t10.groupby("intron_row").p1_unique.sum()
    W["p2u__all_10M"] = t10.groupby("intron_row").p2_unique.sum(min_count=1)
    W["nlib_p1u_ge2__all"] = LONG.groupby("intron_row").p1_unique.apply(lambda x: int((x >= 2).sum()))
    W["nlib_p2u_ge2__all"] = LONG.groupby("intron_row").p2_unique.apply(lambda x: int((x >= 2).sum()))
    bl = LONG.sort_values(["p1_unique", "p1_fragments"], ascending=False).drop_duplicates("intron_row").set_index("intron_row")
    W["best_library_p1u"] = bl.library; W["best_library_stage"] = bl.stage_group; W["best_library_p1u_count"] = bl.p1_unique
    W = W.join(EST.set_index("intron_row")[["est_exact", "est_exact_mapq10"] + sorted(estc) + ["est_by_library",
               "est_exact_caveat_libs", "est_exact_excl_caveat_libs", "est_stage_caveat"]])
    W.reset_index().to_csv(SE / "intron_support_by_stage.tsv", sep="\t", index=False)

    # ---------------- EST locus hits
    eh = []
    for loc in L.itertuples():
        a = EA[(EA.contig == loc.contig) & (EA.start <= loc.window_end) & (EA.end >= loc.window_start)]
        if not len(a):
            continue
        mi = MI[MI.locus_id == loc.locus_id]
        mex = ME[ME.locus_id == loc.locus_id]
        for r in a.itertuples():
            ints = set()
            if isinstance(r.introns, str) and r.introns:
                ints = {tuple(map(int, x.split("-"))) for x in r.introns.split(",")}
            hit = sorted({f"{m.model_source}#{m.intron_index_5p}" for m in mi.itertuples() if (m.intron_start, m.intron_end) in ints})
            ov = sorted({m.model_source for m in mex.itertuples() if m.exon_start <= r.end and m.exon_end >= r.start})
            eh.append(dict(locus_id=loc.locus_id, locus_key=loc.locus_key, oaf_loci=loc.oaf_loci,
                           wbps_models_tested=loc.wbps_models_tested, accession=r.accession,
                           clone_lib=ER.clone_lib.get(r.accession, ""), stage_stated=ER.stage_stated.get(r.accession, ""),
                           stage_group_est=ER.stage_group_est.get(r.accession, ""), primary=r.primary, contig=r.contig,
                           start=r.start, end=r.end, transcript_strand_genomic=r.transcript_strand_genomic, mapq=r.mapq,
                           identity=r.identity, query_coverage=r.query_coverage, n_introns=r.n_introns, introns=r.introns,
                           model_introns_spliced_exactly=";".join(hit), overlaps_exons_of=";".join(ov),
                           est_stage_caveat=ER.est_stage_caveat.get(r.accession, ""),
                           overlaps_family_model_exons=bool(sorted({m.model_source for m in mex.itertuples() if m.exon_start <= r.end
                                                                    and m.exon_end >= r.start and m.model_note not in
                                                                    ("overlapping_non_member", "prerevision_member_only")})),
                           introns_in_window=sum(1 for a_, b_ in ints if a_ >= loc.window_start - NOVEL_WIN
                                                 and b_ <= loc.window_end + NOVEL_WIN)))
    EH = pd.DataFrame(eh)
    EH.to_csv(SE / "est_locus_hits.tsv", sep="\t", index=False)

    # ---------------- EST support by locus x EST library (fix-back B, item 2a/2d) and per-library locus share
    ELIB = pd.read_csv(SE / "est_libraries.tsv", sep="\t", dtype=str).fillna("")
    cav = dict(zip(ELIB.clone_lib, ELIB.est_stage_caveat))
    ehp = EH[EH.primary] if len(EH) else EH
    mint = C[C.model_source != "novel"]
    esl = []
    for (lid, lib), g in ehp.groupby(["locus_id", "clone_lib"]):
        loc = L.set_index("locus_id").loc[lid]
        lo, hi = loc.window_start - NOVEL_WIN, loc.window_end + NOVEL_WIN
        acc = set(g.accession)
        e = EJ[EJ.accession.isin(acc) & (EJ.contig == loc.contig) & (EJ.intron_start >= lo) & (EJ.intron_end <= hi)]
        ecoord = set(zip(e.intron_start, e.intron_end))
        mi = mint[mint.locus_id == lid]
        sup = mi[[(s, t) in ecoord for s, t in zip(mi.intron_start, mi.intron_end)]]
        by_set = sup.assign(st=sup.model_source.str.split(":").str[0]).groupby("st").apply(
            lambda x: len(set(zip(x.intron_start, x.intron_end))), include_groups=False)
        esl.append(dict(locus_id=lid, locus_key=loc.locus_key, oaf_loci=loc.oaf_loci, r1_addition_loci=loc.r1_addition_loci,
                        wbps_models_tested=loc.wbps_models_tested, current_OAF_locus=loc.current_OAF_locus,
                        current_oncA_like_locus=loc.current_oncA_like_locus, clone_lib=lib,
                        est_stage_caveat=cav.get(lib, ""), ests=len(acc),
                        ests_on_family_model_exons=g[g.overlaps_family_model_exons].accession.nunique(),
                        ests_spliced_in_window=e[e.anchor_ok].accession.nunique(),
                        model_introns_supported=len(set(zip(sup.intron_start, sup.intron_end))),
                        model_introns_supported_by_set=";".join(f"{k}:{v}" for k, v in by_set.items()),
                        model_introns_supported_list=";".join(sorted({f"{m}#{int(i)}" for m, i in zip(sup.model_source, sup.intron_index_5p)})),
                        other_introns_spliced=len(ecoord - set(zip(mi.intron_start, mi.intron_end)))))
    ESL = pd.DataFrame(esl)
    ESL.to_csv(SE / "est_support_by_library.tsv", sep="\t", index=False)
    # share of each EST library's aligned ESTs (primary alignment) on OAF / oncA-like loci (current membership)
    EAp = EA[EA.primary]
    lsh = []
    Lk = L.set_index("locus_id")
    tsol18 = set(L[L.oaf_loci.fillna("").str.split(",").apply(lambda x: "tsol_wbps:L050" in x)].locus_id)
    for lib, g in ER.reset_index().groupby("clone_lib"):
        acc = set(g.accession); al = set(EAp[EAp.accession.isin(acc)].accession)
        h = ehp[ehp.accession.isin(acc)]
        hx = h[h.overlaps_family_model_exons]
        isO = hx.locus_id.map(Lk.current_OAF_locus).astype(bool); isA = hx.locus_id.map(Lk.current_oncA_like_locus).astype(bool)
        row = dict(clone_lib=lib, est_stage_caveat=cav.get(lib, ""), stage_stated=";".join(sorted(set(g.stage_stated.fillna("")))),
                   n_est=len(acc), aligned_primary=len(al),
                   at_any_locus_window=h.accession.nunique(), at_family_model_exons=hx.accession.nunique(),
                   at_current_OAF_locus_exons=hx[isO].accession.nunique(),
                   at_current_oncA_like_locus_exons=hx[isA].accession.nunique(),
                   at_TSOL18_L050_exons=hx[hx.locus_id.isin(tsol18)].accession.nunique(),
                   loci_hit_family_exons=hx.locus_id.nunique())
        for k in ("at_family_model_exons", "at_current_OAF_locus_exons", "at_current_oncA_like_locus_exons", "at_TSOL18_L050_exons"):
            row[f"pct_aligned_{k.replace('at_', '')}"] = round(100 * row[k] / row["aligned_primary"], 3) if row["aligned_primary"] else np.nan
        lsh.append(row)
    pd.DataFrame(lsh).to_csv(SE / "est_library_locus_share.tsv", sep="\t", index=False)

    # ---------------- exon coverage
    cov = []
    for lb in LIB.itertuples():
        bam = ROOT / ("data/rnaseq/hisat2/pass1/" + f"{lb.run}.bam" if lb.depth == "first_10M_pairs"
                      else f"data/antigen_family/rnaseq/{lb.run}.tsol_wbps.bam")
        stranded = lb.strandness == "RF"
        with pysam.AlignmentFile(str(bam), "rb") as bf:
            for loc in L.itertuples():
                frs = collections.defaultdict(list)  # qname -> [(blocks, mapq, tx_strand)]
                for rd in bf.fetch(loc.contig, max(0, loc.window_start - 1 - FLANK - 10), loc.window_end + FLANK + 10):
                    if rd.is_unmapped or rd.is_secondary or rd.is_supplementary:
                        continue
                    ts = None
                    if stranded:
                        ts = "+" if (rd.is_read1 == rd.is_reverse) else "-"
                    qn = rd.query_name; qn = qn[:-2] if qn.endswith(("/1", "/2")) else qn
                    frs[qn].append(([(a + 1, b) for a, b in rd.get_blocks()], rd.mapping_quality, ts))
                for (src, mid), ex in ME[ME.locus_id == loc.locus_id].groupby(["model_source", "model_id"]):
                    exs = list(zip(ex.exon_start, ex.exon_end)); st = ex.model_strand.iloc[0]
                    ints = [] if src.startswith("ORF:") else [(exs[i][1] + 1, exs[i + 1][0] - 1) for i in range(len(exs) - 1)
                                                              if exs[i + 1][0] - exs[i][1] > 1]
                    lo, hi = exs[0][0], exs[-1][1]
                    up = (lo - FLANK, lo - 1); dn_ = (hi + 1, hi + FLANK)
                    f5, f3 = (up, dn_) if st == "+" else (dn_, up)
                    c = collections.Counter()
                    for q, rr in frs.items():
                        def ovl(iv):
                            return [(m, t) for bl, m, t in rr if any(a <= iv_e and b >= iv_s for a, b in bl for iv_s, iv_e in iv)]
                        x = ovl(exs)
                        if x:
                            c["exon"] += 1; q10 = any(m >= 10 for m, _ in x); c["exon_mapq10"] += q10
                            if stranded:
                                ts = x[0][1]; k2 = "sense" if ts == st else "antisense"
                                c[f"exon_{k2}"] += 1; c[f"exon_{k2}_mapq10"] += q10
                        if ints and ovl(ints):
                            c["intron"] += 1
                        if ovl([f5]):
                            c["flank5"] += 1
                        if ovl([f3]):
                            c["flank3"] += 1
                    den = lb.primary_mapped_fragments / 1e6
                    row = dict(locus_id=loc.locus_id, locus_key=loc.locus_key, oaf_loci=loc.oaf_loci, model_source=src,
                               model_id=mid, model_strand=st, model_start=lo, model_end=hi,
                               exon_bp=int(sum(b - a + 1 for a, b in exs)), intron_bp=int(sum(b - a + 1 for a, b in ints)),
                               library=lb.library, run=lb.run, study=lb.study, stage_group=lb.stage_group, depth=lb.depth,
                               stranded=stranded, primary_mapped_fragments=lb.primary_mapped_fragments,
                               exon_fragments=c["exon"], exon_fragments_mapq10=c["exon_mapq10"],
                               exon_sense=c["exon_sense"] if stranded else np.nan,
                               exon_antisense=c["exon_antisense"] if stranded else np.nan,
                               exon_sense_mapq10=c["exon_sense_mapq10"] if stranded else np.nan,
                               exon_antisense_mapq10=c["exon_antisense_mapq10"] if stranded else np.nan,
                               intron_fragments=c["intron"], flank5_500bp_fragments=c["flank5"],
                               flank3_500bp_fragments=c["flank3"])
                    for kk in ("exon_fragments", "exon_fragments_mapq10", "exon_sense", "exon_antisense", "intron_fragments",
                               "flank5_500bp_fragments", "flank3_500bp_fragments"):
                        row[kk.replace("fragments", "rpm") if "fragments" in kk else kk + "_rpm"] = (
                            round(row[kk] / den, 4) if pd.notna(row[kk]) else np.nan)
                    cov.append(row)
        print(f"coverage {lb.library} done", flush=True)
    pd.DataFrame(cov).to_csv(SE / "exon_coverage.tsv", sep="\t", index=False)
    print(f"candidate intron rows: {len(C)} ({C.model_source.str.split(':').str[0].value_counts().to_dict()}); "
          f"long rows {len(LONG)}; EST hits {len(eh)}; coverage rows {len(cov)}")


if __name__ == "__main__":
    main()
