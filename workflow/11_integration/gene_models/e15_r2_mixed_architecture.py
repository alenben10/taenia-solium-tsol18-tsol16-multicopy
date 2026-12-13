#!/usr/bin/env python3
"""Round 2, grading layer, step 15 (triage S1-14): are the 24 gene models that combine an OAF unit with oncA-like units
single transcripts, or adjacent array genes fused by the annotation?

Pure Python, deterministic, no BAM, no network. Reads the frozen bundle written by r2a_06_mixed_architecture.py
(inputs_round2/mixed_*.tsv, mixed_uniprot_A0ACN2YQD6.json, mixed_ena_tsag_tasi_rnaseq.tsv), the bundle colinearity table,
the frozen membership tables of results/antigen_family/ (mixed table, phylogeny tips / stable bipartitions) and the
tsol_gb -> tsol_wbps crosswalk (data/proteomes/). The rule is in DEFS (written to r2_mixed_architecture_definitions.tsv).
Outputs (results/integrated/gene_models/): r2_mixed_architecture_definitions.tsv, r2_mixed_architecture_evidence.tsv
(24 rows), r2_mixed_architecture_introns.tsv (model intron x library), r2_mixed_architecture_summary.tsv,
r2_mixed_architecture_clades.tsv (one row per verified model), and the rows `mixed_*` of r2_key_numbers.tsv (replaced in
place; every other row is kept byte-identical). Runs after e14 (run_all.sh).
"""
import json
import sys
from collections import defaultdict
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
import gmlib as G  # noqa: E402
import r2lib as L  # noqa: E402

B = L.BUNDLE
SUPPORT_MIN = 2            # unique spliced fragments in >= 1 library (expression-team rule), or >= 1 exact EST / cDNA
SIDE_MIN_SPLICED = 10      # a side is expressed in a library: >= 10 unique spliced fragments on its intra-side introns
SIDE_MIN_DEPTH = 10.0      # ... or, for a side without intra-side intron, mean unique depth >= 10 over its exons (non-gDNA library)
DOMINANT_FOLD = 10         # competitor >= max(2, 10 x bridge intron) unique fragments in the same library (round-1 rule, per library)
RATIO_MIN = 0.25           # comparable depth: min / max of the junction counts compared in one library
COLIN_SPAN_MIN = 0.98     # one contig of another assembly carries >= 98 % of the model span (hua / pun contigs overlap ~56 bp)
BREADTH_MIN = 0.9          # continuous coverage: >= 90 % of the bases of every bridge-internal exon at depth >= 1
CLASSES = ("verified_single_transcript", "contradicted_fused_models", "partly_supported", "untested_no_expression",
           "untested_no_transcript_data")
WORD_UNVERIFIED = ("gene models that combine both unit types (unverified; adjacent genes in arrays may be fused by "
                   "annotation)")

DEFS = [
    ("scope", "the 24 rows of results/antigen_family/oaf_oncA_mixed_architecture.tsv (tsol_wbps 3, tsol_gb 3, tsag 6, tasi 6, "
              "tmul 5, emul 1); tsol_gb models (tsol_mex coordinates) are lifted to tsol_wbps through the frozen whole-contig "
              "alignment and counted on the tsol_wbps BAMs"),
    ("exon carrying a unit", "unit protein coordinates mapped onto the CDS exons of the model phase-aware (residue r = CDS nt "
                             "p0+3(r-1)+1..p0+3r, p0 = phase of the 5'-most CDS segment); an exon carries a unit if >= 3 nt "
                             "of the unit lie in it; translation of every model checked against its proteome sequence"),
    ("bridge", "the chain of introns between the LAST exon carrying OAF-unit residues and the FIRST exon carrying oncA-unit "
               "residues (transcript order); a generic FnIII exon may lie between, every intron of the chain counts. "
               "OAF side = exons up to the last OAF exon; oncA side = exons from the first oncA exon on; bridge-internal "
               "exons = exons strictly between"),
    ("spliced fragment", "convention of workflow/06_expression/22_junctions.py: primary alignments, CIGAR N = intron (first/last "
                         "intronic base), both anchors >= 8 aligned bases, a fragment (read pair) counts once per intron; "
                         "UNIQUE = every supporting mate NH:i:1 (the NH rule of the expression team; MAPQ >= 10 counts "
                         "reported alongside); T. solium recount compared with junctions_genomewide.tsv.gz"),
    ("bridge intron supported", f"unique spliced fragments >= {SUPPORT_MIN} in >= 1 library, or >= 1 EST / cDNA spliced "
                                "exactly at it (T. solium only)"),
    ("A1 bridge intron re-routed (amendment)", "AMENDMENT A1, added after the bundle tables were first inspected and before any "
     "class was assigned (prompted by tmul Tm4G010476): a bridge intron with no spliced read of its own counts as supported "
     f"'via an unannotated exon' if, in ONE library, a junction sharing its donor-side end and a junction sharing its "
     f"acceptor-side end each have >= {SUPPORT_MIN} unique fragments, enclose a non-empty unannotated exon between them, and "
     f"their counts are comparable (min / max >= {RATIO_MIN}). Such a model is reported with model_correction_needed"),
    ("direct tie", "at least one of: (a) a fragment (all primary alignments of the read name NH:i:1) whose aligned blocks touch "
                   "an OAF-side exon AND an oncA-side exon and that carries >= 1 N equal to a bridge intron with every N a "
                   "model intron (spliced_tie_model_introns), or an EST / cDNA alignment doing the same; (b) for a bridge re-"
                   "routed by A1: a fragment touching both sides through another splice path (spliced_tie_other_path or "
                   "spliced_tie_with_nonmodel_junction); (c) same-library continuity: in one library every bridge intron has "
                   f">= {SUPPORT_MIN} unique fragments, every bridge-internal exon has >= {int(BREADTH_MIN * 100)} % of its "
                   f"bases at depth >= 1, min / max of the bridge-intron counts >= {RATIO_MIN}, and no dominant competitor "
                   "(C2) in that library. A one-intron bridge is tied by any spliced fragment of that intron (it has anchors "
                   "in the OAF and the oncA exon). Unspliced pairs touching both sides are NOT ties (genomic DNA / pre-mRNA)"),
    ("side expressed", f"in a library: >= {SIDE_MIN_SPLICED} unique spliced fragments summed over the introns within that side; "
                       f"a side without intra-side intron: mean unique depth >= {SIDE_MIN_DEPTH:g} over its exons in a "
                       "library not dominated by genomic DNA (T. solium egg libraries are excluded for depth)"),
    ("C1 bridge silent", "contradiction: in a library where both sides are expressed, a bridge intron has 0 unique spliced "
                         "fragments (and is not re-routed by A1 in that library)"),
    ("C2 dominant competitor", f"contradiction: a junction sharing exactly one end with a bridge intron has >= max(2, "
                               f"{DOMINANT_FOLD} x the bridge intron) unique fragments in the same library, its other end is "
                               "not a splice site of the model (exon skipping within the model is alternative splicing) and it "
                               "is not part of an A1 re-routing path (a transcript leaves the bridge exon to elsewhere)"),
    ("C3 transcript end / start in the bridge", "contradiction: a soft-clip group (>= 3 primary NH:i:1 reads, clip >= 10 nt) "
     "between the start of the last OAF exon and the end of the first oncA exon whose consensus is polyA on the transcript "
     "3' side (>= 80 % A), or a leader_candidate (transcript-5' clip at an AG acceptor whose 12 clipped nt next to the clip "
     "point recur at >= 2 such sites of the species: spliced-leader trans-splicing test without a reference leader "
     "sequence)"),
    ("C4 different stage profiles", "contradiction: in a non-gDNA library one side is expressed and the other side has 0 "
                                    "unique reads on all its exons"),
    ("class verified_single_transcript", "every bridge intron supported (directly or A1) AND a direct tie. Contradiction "
                                         "signals, if any, are listed but do not override an observed single molecule "
                                         "(an alternative transcript can coexist)"),
    ("class contradicted_fused_models", "not verified and >= 1 of C1-C4"),
    ("class partly_supported", ">= 1 bridge intron supported, no direct tie, no contradiction"),
    ("class untested_no_expression", "no bridge intron supported and no contradiction: neither side (or only one side, see "
                                     "reason) is expressed enough to see a junction"),
    ("class untested_no_transcript_data", "no RNA-seq or EST of the species on disk (T. saginata, T. asiatica); public "
                                          "RNA-seq availability recorded from one ENA portal query, reads not downloaded"),
    ("wording rule (triage S1-14)", f"until verified in >= 2 species: '{WORD_UNVERIFIED}'. 'Linked by architecture' is a "
                                    "finding only if verified models exist in >= 2 species; reported under two readings: "
                                    "(i) >= 1 verified model in each of >= 2 species, (ii) a reciprocal-best-hit pair of "
                                    "mixed models (best_hit_<species> columns of the mixed table) verified in both species"),
    ("other annotation", "T. solium: the GenBank annotation of tsol_mex (tsol_gb) vs WBPS (crosswalk validated relation and "
                         "same lifted exons); other species: only one annotation of the assembly on disk"),
    ("colinearity", "T. solium: is the model span (first to last CDS exon, tsol_wbps) carried by ONE contig of tsol_mex, "
                    "tsol_hua and tsol_pun (>= 99 % identity over >= 98 % of the span, bundle contig_colinearity.tsv)? Otherwise the pieces "
                    "are listed (split_across_n_contigs: an assembly break, not by itself evidence of two genes). "
                    "Comparators: one assembly each; the model lies on one scaffold by construction"),
    ("no p-values", "all thresholds descriptive"),
]


def tsv(name):
    return G.read_tsv(B / name)


def colinearity_note(contig, lo, hi):
    C = tsv("contig_colinearity.tsv")
    Lw = tsv("contig_lengths.tsv").set_index("contig").length.to_dict()
    col = L.Colinearity(C, Lw)
    g = col.fw.get(contig)
    out = []
    for asm in L.ARBITER_ORDER:
        pieces = []
        if g is not None:
            for r in g[g.target_assembly == asm].itertuples():
                w = col.window(r, lo, hi)
                if w["covered"]:
                    pieces.append((w["covered"], r.target, w["t_lo"], w["t_hi"], w["ident"]))
        pieces.sort(key=lambda x: (-x[0], x[1]))
        span = hi - lo + 1
        if pieces and pieces[0][0] >= COLIN_SPAN_MIN * span and pieces[0][4] >= L.COLIN_ID:
            p = pieces[0]
            out.append(f"{asm}:one_contig({p[1]}:{p[2]}-{p[3]},id={p[4]},cov={p[0] / span:.2f})")
        elif pieces:
            out.append(f"{asm}:split_across_{len(pieces)}_contigs(" + ",".join(
                f"{p[1]}:{p[2]}-{p[3]}[{p[0]}bp,id={p[4]}]" for p in pieces) + ")")
        else:
            out.append(f"{asm}:not_aligned")
    return ";".join(out)


def main():
    O = G.OUT
    M = G.read_tsv(G.AF / "oaf_oncA_mixed_architecture.tsv", dtype=str)
    EX = tsv("mixed_models_exons.tsv")
    IC = tsv("mixed_intron_counts.tsv")
    CV = tsv("mixed_exon_coverage.tsv")
    LK = tsv("mixed_bridge_links.tsv")
    SC = tsv("mixed_softclips.tsv")
    LB = tsv("mixed_libraries.tsv")
    ENA = tsv("mixed_ena_tsag_tasi_rnaseq.tsv")
    UP = json.loads((B / "mixed_uniprot_A0ACN2YQD6.json").read_text())
    XW = G.read_tsv(G.ROOT / "data/proteomes/tsol_gb__tsol_wbps.crosswalk.validated.tsv", dtype=str).set_index("tsol_gb_gene")
    lib_stage = dict(zip(LB.library, LB.stage))
    lib_gdna = dict(zip(LB.library, LB.gDNA_dominated.astype(str) == "True"))
    G.write_tsv(pd.DataFrame(DEFS, columns=["term", "definition"]), "r2_mixed_architecture_definitions.tsv")

    rows, irows = [], []
    for mr in M.itertuples():
        key = f"{mr.tag}|{mr.gene_id}"
        E = EX[EX.model_key == key]
        ex = E[E.feature == "exon"].sort_values("index")
        it = E[E.feature == "intron"].sort_values("index")
        iO, iA = int(ex.last_OAF_exon.iloc[0]), int(ex.first_oncA_exon.iloc[0])
        contig, strand = ex.contig.iloc[0], ex.strand.iloc[0]
        bam_set = ex.bam_set.iloc[0]
        bri = [(int(r.index), int(r.start), int(r.end), r.splice_dinucleotides) for r in it[it.is_bridge_intron.astype(str) == "True"].itertuples()]
        mi = {(int(r.start), int(r.end)): int(r.index) for r in it.itertuples()}
        sites = {s for s, _ in mi} | {e for _, e in mi}
        base = dict(model_key=key, species=ex.species.iloc[0], tag=mr.tag, gene_id=mr.gene_id, protein_id=mr.protein,
                    length_aa=int(mr.length), unit_order=mr.unit_order, units=mr.units, integrity_flags=mr.integrity_flags,
                    assembly_counted=ex.assembly.iloc[0], contig=contig, strand=strand, n_exons=len(ex), n_introns=len(it),
                    translation_matches_proteome=ex.translation_matches_proteome.iloc[0], lift=ex.lift.iloc[0],
                    last_OAF_exon=iO, first_oncA_exon=iA,
                    exon_units=" | ".join(f"e{int(r.index)}:{int(r.start)}-{int(r.end)}:{r.units_on_feature}" for r in ex.itertuples()),
                    bridge_introns=";".join(f"i{k}:{contig}:{s}-{e}({d})" for k, s, e, d in bri) or "none",
                    n_bridge_introns=len(bri))
        # other annotation / colinearity
        if mr.tag in ("tsol_wbps", "tsol_gb"):
            if mr.tag == "tsol_gb":
                x = XW.loc[mr.gene_id]
                partner = x.validated_wbps_gene
                other = (f"same gene as WBPS {partner} (crosswalk {x.validated_relation}, {x.validated_pident} % identity, "
                         f"locus tag link {x.locus_tag_link_correct}); GenBank transcript id {G.read_tsv(G.ROOT / 'data/proteomes/tsol_gb.gene_map.tsv', dtype=str).set_index('gene_id').transcript_id[mr.gene_id]} "
                         "= a lift of the WBPS model, not an independent annotation; does not split the locus")
            else:
                g = XW[XW.validated_wbps_gene == mr.gene_id]
                partner = ";".join(g.index)
                other = (f"GenBank tsol_mex annotation: {partner} (relation {';'.join(g.validated_relation)}); same exons after "
                         "lift; does not split the locus (not an independent annotation)")
            lo, hi = int(ex.start.min()), int(ex.end.max())
            colin = colinearity_note(contig, lo, hi)
            bl = ex[(ex["index"] >= iO) & (ex["index"] <= iA)]
            colin_bridge = colinearity_note(contig, int(bl.start.min()), int(bl.end.max()))
        else:
            other = ("second T. asiatica annotation (PRJEB532) GFF3 on disk but its assembly is not: not compared"
                     if mr.tag == "tasi" else "only one annotation of this assembly on disk (WBPS19)")
            colin = "single assembly on disk: model on one scaffold by construction"
            colin_bridge = colin
        base.update(other_annotation_same_locus=other, colinearity_model_span=colin, colinearity_bridge=colin_bridge)
        if bam_set == "none":
            n_ena = int((ENA.scientific_name == base["species"]).sum())
            acc = ",".join(sorted(ENA[ENA.scientific_name == base["species"]].run_accession))
            base.update(bam_set="none", n_libraries=0, mixed_class="untested_no_transcript_data",
                        reason=(f"no RNA-seq / EST of {base['species']} on disk; public RNA-seq exists ({n_ena} ENA run(s): "
                                f"{acc}; not downloaded, brief: no read downloads)" if n_ena else
                                f"no RNA-seq / EST of {base['species']} on disk; no public RNA-seq found in ENA"))
            rows.append(base)
            continue
        I = IC[(IC.model_key == key)]
        R = I[(I.row_type == "model_intron") & (I.library != "EST_or_cDNA")]
        Es = I[(I.row_type == "model_intron") & (I.library == "EST_or_cDNA")]
        Cp = I[(I.row_type == "competitor")]
        libs = sorted(set(LB[LB.bam_set == bam_set].library))
        cnt = {(int(r.intron_start), int(r.intron_end), r.library): int(r.fragments_unique) for r in R.itertuples()}
        est = {(int(r.intron_start), int(r.intron_end)): int(r.fragments_unique) for r in Es.itertuples()}
        # per-intron x library table
        for r in R.itertuples():
            cl = Cp[(Cp.library == r.library) & (Cp.competes_with == f"{int(r.intron_start)}-{int(r.intron_end)}")]
            bc = cl.sort_values(["fragments_unique", "intron_start"], ascending=[False, True]).head(1)
            irows.append(dict(model_key=key, species=base["species"], gene_id=mr.gene_id, intron_index=int(r.intron_index),
                              contig=r.contig, intron_start=int(r.intron_start), intron_end=int(r.intron_end),
                              is_bridge_intron=str(r.is_bridge_intron) == "True", library=r.library,
                              stage=lib_stage.get(r.library), bam=LB.set_index("library").bam.get(r.library),
                              fragments_unique=int(r.fragments_unique), fragments_mapq10=r.fragments_mapq10,
                              fragments_all=int(r.fragments_all), jgw_fragments_unique=getattr(r, "jgw_fragments_unique", pd.NA),
                              best_competitor=(f"{int(bc.intron_start.iloc[0])}-{int(bc.intron_end.iloc[0])}({bc.shares.iloc[0]})"
                                               if len(bc) else "none"),
                              best_competitor_unique=int(bc.fragments_unique.iloc[0]) if len(bc) else 0))
        for r in Es.itertuples():
            irows.append(dict(model_key=key, species=base["species"], gene_id=mr.gene_id, intron_index=int(r.intron_index),
                              contig=r.contig, intron_start=int(r.intron_start), intron_end=int(r.intron_end),
                              is_bridge_intron=str(r.is_bridge_intron) == "True", library="EST_or_cDNA",
                              stage="EST/cDNA (" + str(r.est_accessions_exact) + ")", bam=pd.NA,
                              fragments_unique=int(r.fragments_unique), fragments_mapq10=pd.NA, fragments_all=int(r.fragments_all),
                              jgw_fragments_unique=pd.NA, best_competitor="none", best_competitor_unique=0))
        # A1 re-routing per bridge intron and library
        rer = defaultdict(dict)   # (s,e) -> lib -> description
        for k, s, e, d in bri:
            for lib in libs:
                c = Cp[(Cp.library == lib) & (Cp.competes_with == f"{s}-{e}") & (Cp.fragments_unique >= SUPPORT_MIN)]
                cs = c[c.shares == "start"]   # same intron_start (low coordinate), other end lower than e
                ce = c[c.shares == "end"]
                best = None
                for a in cs.itertuples():
                    for b in ce.itertuples():
                        if int(a.intron_end) + 1 <= int(b.intron_start) - 1:
                            n1, n2 = int(a.fragments_unique), int(b.fragments_unique)
                            if min(n1, n2) / max(n1, n2) >= RATIO_MIN:
                                cand = (min(n1, n2), int(a.intron_end) + 1, int(b.intron_start) - 1, n1, n2,
                                        f"{int(a.intron_start)}-{int(a.intron_end)}", f"{int(b.intron_start)}-{int(b.intron_end)}")
                                if best is None or cand > best:
                                    best = cand
                if best:
                    rer[(s, e)][lib] = best
        # bridge intron support
        bdesc, bsupp, reroute_desc, n_supp = [], {}, [], 0
        for k, s, e, d in bri:
            per = sorted(((cnt.get((s, e, lib), 0), lib) for lib in libs), key=lambda x: (-x[0], x[1]))
            bestn, bestlib = per[0]
            ne = est.get((s, e), 0)
            direct = bestn >= SUPPORT_MIN or ne >= 1
            a1 = bool(rer.get((s, e)))
            bsupp[(s, e)] = direct or a1
            n_supp += bsupp[(s, e)]
            nlib2 = sum(n >= SUPPORT_MIN for n, _ in per)
            bdesc.append(f"i{k}:{s}-{e}: best {bestn} unique in {bestlib} ({lib_stage.get(bestlib)}); libraries >= 2: {nlib2}; "
                         f"pooled-all-libraries {sum(n for n, _ in per)}; EST/cDNA exact {ne}")
            if a1:
                lib, v = sorted(rer[(s, e)].items(), key=lambda kv: (-kv[1][0], kv[0]))[0]
                reroute_desc.append(f"i{k}:{s}-{e} re-routed in {len(rer[(s, e)])} libraries; best {lib}: {v[5]} ({v[3]}) + "
                                    f"{v[6]} ({v[4]}) around unannotated exon {contig}:{v[1]}-{v[2]} ({v[2] - v[1] + 1} bp, multiple of 3: "
                                    f"{(v[2] - v[1] + 1) % 3 == 0})")
        # ties
        RL = LK[(LK.model_key == key) & (LK.source == "RNAseq")]
        EL = LK[(LK.model_key == key) & (LK.source != "RNAseq")]
        tie_model = int(RL.spliced_tie_model_introns.sum())
        tie_other = int(RL.spliced_tie_other_path.sum() + RL.spliced_tie_with_nonmodel_junction.sum())
        tie_est = sorted(set(EL[EL.spliced_tie_model_introns > 0].accession))
        unspliced = int(RL.unspliced_both_sides.sum())
        tie_by_lib = ";".join(f"{r.library}:{int(r.spliced_tie_model_introns)}" for r in RL.itertuples() if r.spliced_tie_model_introns > 0)
        other_by_lib = ";".join(f"{r.library}:{int(r.spliced_tie_other_path + r.spliced_tie_with_nonmodel_junction)}"
                                for r in RL.itertuples() if r.spliced_tie_other_path + r.spliced_tie_with_nonmodel_junction > 0)
        # continuity (c)
        internal = ex[(ex["index"] > iO) & (ex["index"] < iA)]
        cont_lib = []
        dom_libs = set()
        # C2: dominant competitors (bridge introns)
        c2 = []
        rer_juncs = {(lib, j) for (s, e), d in rer.items() for lib, v in d.items() for j in (v[5], v[6])}
        for k, s, e, d in bri:
            c = Cp[Cp.competes_with == f"{s}-{e}"]
            for r in c.itertuples():
                own = cnt.get((s, e, r.library), 0)
                other_end = int(r.intron_end) if r.shares == "start" else int(r.intron_start)
                if (r.fragments_unique >= max(2, DOMINANT_FOLD * own) and other_end not in sites
                        and (r.library, f"{int(r.intron_start)}-{int(r.intron_end)}") not in rer_juncs):
                    c2.append(f"i{k}:{s}-{e} competitor {int(r.intron_start)}-{int(r.intron_end)} ({r.shares} shared) "
                              f"{int(r.fragments_unique)} vs {own} in {r.library}")
                    dom_libs.add(r.library)
        for lib in libs:
            ns = [cnt.get((s, e, lib), 0) for _, s, e, _ in bri]
            if not ns or min(ns) < SUPPORT_MIN or min(ns) / max(ns) < RATIO_MIN or lib in dom_libs:
                continue
            cv = CV[(CV.model_key == key) & (CV.library == lib)].set_index("exon_index")
            if all(cv.frac_bases_depth_ge1.get(int(x), 0) >= BREADTH_MIN for x in internal["index"]):
                cont_lib.append(f"{lib}({'/'.join(map(str, ns))})")
        # sides
        oaf_int = [(int(r.start), int(r.end)) for r in it.itertuples() if int(r.index) < iO]
        onc_int = [(int(r.start), int(r.end)) for r in it.itertuples() if int(r.index) >= iA]
        oaf_ex = ex[ex["index"] <= iO]
        onc_ex = ex[ex["index"] >= iA]

        def side(lib, ints, exs):
            if ints:
                v = sum(cnt.get((s, e, lib), 0) for s, e in ints)
                return v >= SIDE_MIN_SPLICED, v, "spliced"
            cv = CV[(CV.model_key == key) & (CV.library == lib) & CV.exon_index.isin(exs["index"])]
            ln = exs.set_index("index").length
            dep = float((cv.set_index("exon_index").mean_depth_unique * ln).sum() / ln.sum()) if len(cv) else 0.0
            return (dep >= SIDE_MIN_DEPTH and not lib_gdna.get(lib, False)), round(dep, 2), "depth"

        def reads(lib, exs):
            cv = CV[(CV.model_key == key) & (CV.library == lib) & CV.exon_index.isin(exs["index"])]
            return int(cv.reads_unique.sum())
        c1, c4, side_max = [], [], {"OAF": (0, None, ""), "oncA": (0, None, "")}
        for lib in libs:
            eo, vo, ko = side(lib, oaf_int, oaf_ex)
            ea, va, ka = side(lib, onc_int, onc_ex)
            if vo > side_max["OAF"][0]:
                side_max["OAF"] = (vo, lib, ko)
            if va > side_max["oncA"][0]:
                side_max["oncA"] = (va, lib, ka)
            if eo and ea:
                for k, s, e, d in bri:
                    if cnt.get((s, e, lib), 0) == 0 and lib not in rer.get((s, e), {}):
                        c1.append(f"i{k}:{s}-{e} 0 unique in {lib} (OAF side {vo} {ko}, oncA side {va} {ka})")
            if not lib_gdna.get(lib, False):
                if eo and reads(lib, onc_ex) == 0:
                    c4.append(f"{lib}: OAF side {vo} {ko}, oncA side 0 reads")
                if ea and reads(lib, oaf_ex) == 0:
                    c4.append(f"{lib}: oncA side {va} {ka}, OAF side 0 reads")
        S = SC[SC.model_key == key]
        c3 = [f"{r.clip_class}{'/leader_candidate' if str(r.leader_candidate) == 'True' else ''} at {r.contig}:{r.clip_pos} "
              f"({r.clip_side}, {r.n_reads} reads, {r.consensus})"
              for r in S.itertuples() if str(r.in_bridge_region) == "True"
              and (r.clip_class == "polyA" or str(r.leader_candidate) == "True")]
        clip_note = ";".join(f"{r.clip_class}@{r.clip_pos}({r.clip_side},{r.n_reads}r,{r.location}"
                             f"{',bridge_region' if str(r.in_bridge_region) == 'True' else ''})" for r in S.itertuples()) or "none"
        # non-bridge model problems (reported, not graded)
        nb = []
        for (s, e), k in sorted(mi.items(), key=lambda kv: kv[1]):
            if (s, e) in {(x[1], x[2]) for x in bri}:
                continue
            c = Cp[Cp.competes_with == f"{s}-{e}"]
            for r in c.itertuples():
                own = cnt.get((s, e, r.library), 0)
                if r.fragments_unique >= max(2, DOMINANT_FOLD * own) and r.fragments_unique >= SIDE_MIN_SPLICED:
                    nb.append(f"i{k}:{s}-{e} {own} vs competitor {int(r.intron_start)}-{int(r.intron_end)} "
                              f"{int(r.fragments_unique)} in {r.library}")
        ret = sorted({a for r in Es.itertuples() for a in str(r.est_accessions_retained).split(";") if a != "none"})
        # class
        all_supp = all(bsupp.values()) and len(bri) > 0
        rerouted_any = any(rer.get((s, e)) and not (max(cnt.get((s, e, lib), 0) for lib in libs) >= SUPPORT_MIN or est.get((s, e), 0))
                           for _, s, e, _ in bri)
        tie = (tie_model > 0) or bool(tie_est) or bool(cont_lib) or (rerouted_any and tie_other > 0)
        contra = bool(c1 or c2 or c3 or c4)
        if all_supp and tie:
            cls = "verified_single_transcript"
            how = []
            if tie_model:
                how.append(f"{tie_model} spliced fragments tie an OAF-side exon to an oncA-side exon through the bridge "
                           f"intron(s) ({tie_by_lib})")
            if tie_est:
                how.append(f"EST/cDNA tie {','.join(tie_est)}")
            if cont_lib:
                how.append(f"same-library continuity {','.join(cont_lib)}")
            if rerouted_any and tie_other:
                how.append(f"A1: {tie_other} fragments join the two sides through the re-routed path ({other_by_lib})")
            reason = f"all {len(bri)} bridge intron(s) supported; " + "; ".join(how)
            if contra:
                reason += "; contradiction signals listed but a single molecule is observed"
        elif contra:
            cls = "contradicted_fused_models"
            reason = "; ".join(x for x in (("C1 " + " | ".join(c1[:3])) if c1 else "", ("C2 " + " | ".join(c2[:3])) if c2 else "",
                                           ("C3 " + " | ".join(c3[:3])) if c3 else "", ("C4 " + " | ".join(c4[:3])) if c4 else "") if x)
        elif n_supp > 0:
            cls = "partly_supported"
            reason = (f"{n_supp} of {len(bri)} bridge intron(s) supported; no fragment / EST ties the two sides "
                      f"and no library has every bridge intron >= {SUPPORT_MIN} with comparable depth; no contradiction")
        else:
            cls = "untested_no_expression"
            o, a = side_max["OAF"], side_max["oncA"]
            reason = (f"no bridge intron supported; maximum OAF-side signal {o[0]} ({o[2]}, {o[1]}), oncA-side {a[0]} "
                      f"({a[2]}, {a[1]}): below the side-expression minimum ({SIDE_MIN_SPLICED} spliced / depth "
                      f"{SIDE_MIN_DEPTH:g}) in every library, so a silent bridge is not informative")
        base.update(bam_set=bam_set, n_libraries=len(libs),
                    bridge_intron_evidence=" | ".join(bdesc) or "none",
                    n_bridge_introns_supported=n_supp, bridge_rerouted_A1=" | ".join(reroute_desc) or "none",
                    model_correction_needed=("bridge intron(s) spliced via an unannotated exon: " + " | ".join(reroute_desc))
                    if rerouted_any else "none",
                    tie_fragments_model_introns=tie_model, tie_fragments_by_library=tie_by_lib or "none",
                    tie_fragments_other_path=tie_other, tie_other_path_by_library=other_by_lib or "none",
                    tie_est_cdna=",".join(tie_est) or "none", unspliced_pairs_both_sides=unspliced,
                    same_library_continuity=",".join(cont_lib) or "none",
                    oaf_side_max=f"{side_max['OAF'][0]} ({side_max['OAF'][2]}, {side_max['OAF'][1]})",
                    oncA_side_max=f"{side_max['oncA'][0]} ({side_max['oncA'][2]}, {side_max['oncA'][1]})",
                    C1_bridge_silent=" | ".join(c1) or "none", C2_dominant_competitor=" | ".join(c2) or "none",
                    C3_end_start_in_bridge=" | ".join(c3) or "none", C4_stage_profile=" | ".join(c4) or "none",
                    softclip_groups=clip_note, nonbridge_model_issues=" | ".join(nb) or "none",
                    est_retaining_model_intron=",".join(ret) or "none", mixed_class=cls, reason=reason)
        rows.append(base)
    EV = pd.DataFrame(rows)
    assert len(EV) == 24 and set(EV.mixed_class) <= set(CLASSES)
    G.write_tsv(EV, "r2_mixed_architecture_evidence.tsv", sort=["tag", "gene_id"])
    IT = pd.DataFrame(irows)
    G.write_tsv(IT, "r2_mixed_architecture_introns.tsv", sort=["model_key", "intron_index", "library"])
    # recount agreement (T. solium)
    ts = IT[IT.jgw_fragments_unique.notna() & (IT.library != "EST_or_cDNA")]
    agree = int((ts.fragments_unique.astype(int) == ts.jgw_fragments_unique.astype(int)).sum())

    # ---------------- summary
    srows = []

    def count_row(part, label, sub):
        d = dict(table_part=part, group=label, n_models=len(sub))
        for c in CLASSES:
            d[f"n_{c}"] = int((sub.mixed_class == c).sum())
        d["models_verified"] = ";".join(sub[sub.mixed_class == "verified_single_transcript"].gene_id) or "none"
        d["statement"] = ""
        return d
    for tag in ("tsol_wbps", "tsol_gb", "tsag", "tasi", "tmul", "emul"):
        srows.append(count_row("per_gene_set", tag, EV[EV.tag == tag]))
    for sp in ("Taenia solium", "Taenia saginata", "Taenia asiatica", "Taenia multiceps", "Echinococcus multilocularis"):
        srows.append(count_row("per_species", sp, EV[EV.species == sp]))
    srows.append(count_row("overall", "all 24 models", EV))
    loci = EV[EV.tag != "tsol_gb"]
    r = count_row("overall_distinct_loci", "21 distinct loci (tsol_gb models = the 3 tsol_wbps loci)", loci)
    srows.append(r)
    ver = EV[EV.mixed_class == "verified_single_transcript"]
    ver_species = sorted(set(ver.species))
    # reading (ii): reciprocal best hits verified in both species
    tagcol = {"tsol_wbps": "best_hit_tsol_wbps", "tsag": "best_hit_tsag", "tasi": "best_hit_tasi", "tmul": "best_hit_tmul",
              "emul": "best_hit_emul"}
    bh = {}
    for mr in M.itertuples():
        for t2, col in tagcol.items():
            v = getattr(mr, col)
            if t2 != mr.tag and isinstance(v, str) and v not in ("self species", "none"):
                bh[(mr.tag, mr.gene_id, t2)] = v.split()[0]
    vk = {(r.tag, r.gene_id) for r in ver.itertuples()}
    rbh = sorted({tuple(sorted([f"{a}|{g}", f"{t2}|{h}"])) for (a, g, t2), h in bh.items()
                  if (a, g) in vk and (t2, h) in vk and bh.get((t2, h, a)) == g})
    reading_i = len(ver_species) >= 2
    reading_ii = len(rbh) > 0
    if reading_i:
        word = ("'Linked by architecture' is allowed as a finding for " + " and ".join(ver_species) + ": "
                f"{len(ver)} gene model(s) that combine both unit types are verified as single transcripts "
                f"({', '.join(ver.gene_id)}); reading (ii) reciprocal-best-hit pair verified in both species: "
                f"{'yes (' + '; '.join(' = '.join(p) for p in rbh) + ')' if reading_ii else 'no'}. For the other species "
                f"keep '{WORD_UNVERIFIED}' (T. solium: {', '.join(EV[EV.species == 'Taenia solium'].mixed_class.unique())}; "
                "T. saginata / T. asiatica: no transcript data on disk). 'Predicted' before any topology term. Suggested "
                f"sentence: 'In {' and '.join(ver_species)}, spliced RNA-seq reads join an OAF-unit exon to an oncA-unit "
                f"exon in {len(ver)} gene models that combine both unit types, so these are single transcripts; in "
                "T. solium the three such loci are not verified (partly supported or not expressed), and the T. saginata and "
                "T. asiatica models are untested (no transcript data).'")
    else:
        word = (f"Write '{WORD_UNVERIFIED}'. 'Linked by architecture' is NOT allowed: verified models in "
                f"{len(ver_species)} species ({', '.join(ver_species) or 'none'}).")
    srows.append(dict(table_part="wording", group="allowed wording", n_models=len(EV), statement=word,
                      models_verified=";".join(ver.gene_id) or "none"))
    srows.append(dict(table_part="wording", group="reading_i_verified_in_ge2_species", statement=str(reading_i),
                      models_verified=";".join(ver_species)))
    srows.append(dict(table_part="wording", group="reading_ii_rbh_pair_verified_in_both", statement=str(reading_ii),
                      models_verified=";".join(" = ".join(p) for p in rbh) or "none"))
    # UniProt
    seq = UP.get("sequence", {}).get("value", "")
    prot = G.read_fasta(G.ROOT / "data/proteomes/tsol_gb.longest_isoform.faa")
    gb_ids = {k.split("|")[2]: k for k in prot}
    embl = [x for x in UP.get("uniProtKBCrossReferences", []) if x.get("database") == "EMBL"]
    pid = next((p["value"] for x in embl for p in x.get("properties", []) if p["key"] == "ProteinId"), "NA")
    mol = next((p["value"] for x in embl for p in x.get("properties", []) if p["key"] == "MoleculeType"), "NA")
    orf = ";".join(o["value"] for gq in UP.get("genes", []) for o in gq.get("orfNames", []))
    same = pid in gb_ids and prot[gb_ids[pid]].rstrip("*") == seq
    ev_gb = EV[EV.gene_id == orf]
    feats = ";".join(f"{f['type']} {f['location']['start']['value']}-{f['location']['end']['value']} "
                     f"({f.get('description', '')}; {','.join(e.get('source', '') + ':' + e.get('id', '') for e in f.get('evidences', []))})"
                     for f in UP.get("features", []))
    up = (f"UniProtKB {UP.get('primaryAccession')} ({UP.get('entryType')}): '{UP['proteinDescription']['submissionNames'][0]['fullName']['value']}', "
          f"{UP['organism']['scientificName']} (taxon {UP['organism']['taxonId']}), {UP['sequence']['length']} aa, protein existence "
          f"{UP.get('proteinExistence')}, ORF name {orf}, source EMBL {pid} on WGS {';'.join(x['id'] for x in embl)} ({mol}); "
          f"automatic features: {feats}; annotation score {UP.get('annotationScore')}; first public {UP['entryAudit']['firstPublicDate']}. "
          f"Sequence identical to tsol_gb {pid}: {same}; = mixed model {orf} = WBPS {XW.loc[orf].validated_wbps_gene if orf in XW.index else 'NA'} "
          f"(class here: {ev_gb.mixed_class.iloc[0] if len(ev_gb) else 'NA'}). The entry carries no transcript or protein evidence: "
          "it is the translation of a gene prediction on genomic DNA (PE 4 'Predicted').")
    srows.append(dict(table_part="uniprot", group="A0ACN2YQD6", statement=up, models_verified="none"))
    ena_note = ("ENA portal (read_run, library_source TRANSCRIPTOMIC, tax_tree 6206 / 60517), retrieved "
                f"{ENA.retrieved_utc.iloc[0] if len(ENA) else 'NA'}: " +
                "; ".join(f"{r.run_accession} {r.scientific_name} {r.library_strategy} {r.study_accession}" for r in ENA.itertuples())
                + ". Not downloaded (brief); the 12 T. saginata / T. asiatica models stay untested_no_transcript_data.")
    srows.append(dict(table_part="note", group="tsag_tasi_public_rnaseq", statement=ena_note, models_verified="none"))
    srows.append(dict(table_part="note", group="tsol_recount_agreement",
                      statement=f"pysam recount vs junctions_genomewide.tsv.gz (unique fragments, model introns x 35 libraries): "
                                f"{agree} of {len(ts)} equal", models_verified="none"))
    SU = pd.DataFrame(srows)
    cols = ["table_part", "group", "n_models"] + [f"n_{c}" for c in CLASSES] + ["models_verified", "statement"]
    G.write_tsv(SU[cols], "r2_mixed_architecture_summary.tsv")

    # ---------------- clades of the OAF units of verified models
    TP = G.read_tsv(G.AF / "phylogeny_r1_tips.tsv", dtype=str)
    SB = G.read_tsv(G.AF / "r2_phylogeny_stable_bipartitions.tsv", dtype=str)
    pref = {"tmul": "Tmul", "emul": "Emul", "tsag": "Tsag", "tasi": "Tasi", "tsol_wbps": "Tsol", "tsol_gb": "Tsol"}
    crow = []
    for r in ver.itertuples():
        oaf = [u for u in str(r.units).split(";") if u.split(":")[1] == "OAF"]
        for u in oaf:
            uid = f"{pref[r.tag]}__{r.gene_id}_{u.split(':')[0]}"
            t = TP[TP.member_units.str.split(";").apply(lambda x: uid in x)]
            tip = t.tip_id.iloc[0] if len(t) else "NA"
            hits = SB[SB.tips.str.split(",").apply(lambda x: tip in x)].copy()
            hits["n"] = hits.n_tips.astype(int)
            hits = hits.sort_values(["n", "split_id"])
            sm = hits.iloc[0] if len(hits) else None
            crow.append(dict(model_key=r.model_key, species=r.species, gene_id=r.gene_id, oaf_unit=u, unit_id=uid, tip_id=tip,
                             tip_named_types=t.named_types.iloc[0] if len(t) else "NA",
                             tip_members=t.member_units.iloc[0] if len(t) else "NA",
                             n_stable_bipartitions_containing=len(hits),
                             smallest_stable_bipartition=(f"{sm.split_id} ({sm.n_tips} tips; {sm.species_tip_counts}; "
                                                          f"{sm.composition_class}; {sm.named_types_tips})") if sm is not None else "none",
                             all_stable_bipartitions=";".join(f"{x.split_id}({x.n_tips})" for x in hits.itertuples()) or "none"))
    G.write_tsv(pd.DataFrame(crow, columns=["model_key", "species", "gene_id", "oaf_unit", "unit_id", "tip_id", "tip_named_types",
                                            "tip_members", "n_stable_bipartitions_containing", "smallest_stable_bipartition",
                                            "all_stable_bipartitions"]), "r2_mixed_architecture_clades.tsv")

    # ---------------- key numbers: replace own rows (prefix mixed_) after e13/e14
    K = G.read_tsv(O / "r2_key_numbers.tsv", dtype=str)
    K = K[~K.name.str.startswith("mixed_")]
    src = "r2_mixed_architecture_summary.tsv"
    new = []
    ov = SU[SU.table_part == "overall"].iloc[0]
    for c in CLASSES:
        new.append(dict(name=f"mixed_n_{c}", value=str(int(ov[f"n_{c}"])), definition="of the 24 mixed-architecture gene models (S1-14)", source_file=src))
    for x in SU[SU.table_part == "per_species"].itertuples():
        new.append(dict(name=f"mixed_by_species[{x.group}]",
                        value=f"{int(x.n_models)} models: verified {int(x.n_verified_single_transcript)}, contradicted "
                              f"{int(x.n_contradicted_fused_models)}, partly {int(x.n_partly_supported)}, untested_no_expression "
                              f"{int(x.n_untested_no_expression)}, untested_no_transcript_data {int(x.n_untested_no_transcript_data)}",
                        definition="class counts per species", source_file=src))
    new.append(dict(name="mixed_verified_models", value=";".join(ver.model_key) or "none", definition="class verified_single_transcript", source_file="r2_mixed_architecture_evidence.tsv"))
    new.append(dict(name="mixed_linked_by_architecture_allowed", value=f"reading_i={reading_i};reading_ii={reading_ii}",
                    definition="triage S1-14 wording rule", source_file=src))
    new.append(dict(name="mixed_uniprot_A0ACN2YQD6", value=f"{UP.get('proteinExistence')}; {orf}; {pid}; identical={same}",
                    definition="UniProt entry named by the referee", source_file=src))
    new.append(dict(name="mixed_tsol_recount_agreement", value=f"{agree}/{len(ts)}", definition="pysam recount = junctions_genomewide", source_file=src))
    G.write_tsv(pd.concat([K, pd.DataFrame(new)], ignore_index=True), "r2_key_numbers.tsv")
    print(EV.groupby(["species", "mixed_class"]).size().to_string(), file=sys.stderr)


if __name__ == "__main__":
    main()
