#!/usr/bin/env python3
"""Fig5: gene models. (A) TSOL18: curated, WBPS19 and GenBank models with spliced-read arcs per stage group;
(B) the L084 / L060 pair: the 3' half on contig_02710 joined by transcripts to exons on contig_01079 and
contig_08084, and the single-domain transcript at L060; (C) one tile per annotated gene model / gene-less locus,
fill = round-2 gene-model evidence class, marks = fragment flags and contig edges.

Inputs (registry names): tsol_curated_gff, wbps19_gff_tsol, gb_cds_alignments, tsol_gb_crosswalk, junctions_genomewide,
splice_libraries, model_intron_evidence, joined_models, cross_contig_evidence, l084_decisions, est_alignments,
model_selection, model_evidence_classes_r2, family_member_table, family_membership, key_numbers_r2_gene_models,
nomenclature_synonyms. Writes Fig5.* via figstyle.
"""
import sys
from pathlib import Path  # noqa: E402
HERE = Path(__file__).resolve().parent  # workflow/18_figures (CONTRIBUTING 6.1: no machine path)
sys.path.insert(0, str(HERE))
import os
import re

import numpy as np
import pandas as pd
from matplotlib.lines import Line2D
from matplotlib.patches import Rectangle

import figio
import figstyle as fs
from figstyle import semantics as S
import gene_model_draw as gm

FIG = "Fig5"
HEIGHT_MM = 180
HEIGHTS = [0.405, 0.30, 0.295]          # panel rows A, B, C (fractions of the height)

# ------------------------------------------------------------------------------------------- what is drawn
TSOL18_GENE = "TsM_000390400"
TSOL18_CURATED = "tsol_wbps_L050"
GB_QUERY = "KAL5965070.1"              # the GenBank TSOL18 model TSMEX_007196 (protein accession)
GB_GENE = "TSMEX_007196"
# panel B: the units of the L084 / L060 pair and the round-2 model ids that represent them (r2_joined_models.tsv)
L084_UNIT, L028_UNIT, L060_UNIT = "TsM_000120000", "TsM_000085200", "TsM_000334200"
R2_L084_FRAGMENT = "r2:TsM_000120000:3prime_fragment_FnIII_tail"
R2_C08084_PARTIAL = "r2:partial:contig_08084+TsM_000120000:GT892185_type"
R2_JOINED = "r2:joined:TsM_000085200+TsM_000120000:GU338867_type"
B_TRANSCRIPTS = ["GU338867.1", "GT892870.1", "GT892185.1"]   # cross-contig transcripts of l084_decisions
L060_EST = "GT892284.1"
# panel C: named members labelled (gene models italic, the cDNA protein roman; nomenclature_synonyms.tsv)
TILE_LABELS = {"TsM_000390400": ("TSOL18", "gene"), "TsM_000130200": ("TSOL16A", "gene"),
               "TsM_000203200": ("Tso31", "gene"), "TsM_001089500": ("TSO45-4", "gene"),
               "tsol_wbps:L119": ("TSO45-1", "gene"), "GG002": ("Tsol15", "protein")}
TYPE_ORDER = {"18K": 0, "16K": 1, "45W_d1": 2, "45W_d2": 2, "Tso31_d1": 3, "Tso31_d2": 3, "divergent_unnamed": 6,
              "not_applicable_no_OAF_unit": 8}
ROWS_C = [("OAF_only", "OAF units only"), ("mixed", "OAF and oncA-like"),
          ("oncA_only", "oncA-like only"), ("loci", "OAF loci without\na gene model")]


def wrap(label: str, width: int = 14) -> str:
    """break a label after its commas into lines of about `width` characters"""
    parts = label.split(", ")
    lines, cur = [], ""
    for i, p in enumerate(parts):
        piece = p + ("," if i < len(parts) - 1 else "")
        if cur and len(cur) + 1 + len(piece) > width:
            lines.append(cur)
            cur = piece
        else:
            cur = f"{cur} {piece}" if cur else piece
    lines.append(cur)
    return "\n".join(lines)


PAGE_LEFT_MM, AXES_LEFT_MM = 2.0, 27.0     # row labels start at the page margin; tracks and tiles at AXES_LEFT_MM


def row_label(ax, y, text, *, va="center"):
    """row label left-aligned at the page margin (all panels share one left edge, so the letters align)"""
    return ax.annotate(text, xy=(0, y), xycoords=gm.ytr(ax, x_data=False),
                       xytext=(-(AXES_LEFT_MM - PAGE_LEFT_MM) * gm.MM_PT, 0), textcoords="offset points",
                       ha="left", va=va)


# ================================================================================================ panel A
def data_a(cur_gff, wbps_gff, sam, xwalk, jgw, libs, mie):
    cur = gm.curated_gff_cds(cur_gff, TSOL18_CURATED)
    wb = gm.gff_models(wbps_gff, [TSOL18_GENE])[TSOL18_GENE]
    gb = gm.sam_model(sam, GB_QUERY)
    contig = wb["contig"]
    assert cur["contig"] == contig == gb["contig"] and cur["strand"] == wb["strand"] == gb["strand"] == "+"
    # the WBPS gene that the GenBank model runs into (crosswalk relation gb_spans_multiple_wbps_genes)
    xr = xwalk[xwalk.tsol_gb_gene == GB_GENE].iloc[0]
    partners = [g for g in re.findall(r"TsM_\d+", str(xr.validated_partners) + ";" + str(xr.validated_wbps_gene))
                if g != TSOL18_GENE]
    assert xr.validated_relation == "gb_spans_multiple_wbps_genes" and partners, xr.to_dict()
    gb_partner = partners[0]
    models = [("curated", cur, "curated"), ("WBPS19", wb, TSOL18_GENE), ("GenBank", gb, GB_GENE)]
    long, nlib = gm.stage_junction_counts(jgw, libs, [contig])
    gene_lo = min(a for _, m, _ in models for a, _ in m["exons"])
    gene_hi = max(b for a, b in wb["exons"])
    # junctions: every model intron + every observed junction with both splice sites inside the WBPS19 gene span
    J = {}
    for lab, m, mid in models:
        for a, b in gm.introns_of(m["exons"]):
            J.setdefault((a, b), []).append(lab)
    obs = long[(long.contig == contig) & (long.intron_start >= gene_lo) & (long.intron_end <= gene_hi)]
    for a, b in set(zip(obs.intron_start, obs.intron_end)):
        J.setdefault((int(a), int(b)), [])
    stages = [s for s in S.stages("tsol")]
    rows = []
    for (a, b), labs in sorted(J.items()):
        c = gm.counts_for(long, contig, a, b)
        for sg in stages:
            rows.append(dict(panel="A", element="junction", contig=contig.replace("pathogen_TSM_", ""),
                             intron_start=a, intron_end=b, models_with_intron=";".join(labs) or "no model",
                             stage_group=sg.value, stage_label=sg.label,
                             unique_spliced_fragments=int(c.get(sg.value, 0))))
    A = pd.DataFrame(rows)
    # cross-check against the gene-model team's per-intron pools (egg full depth + 10 M libraries of other groups)
    mi = mie[(mie.gene_id == TSOL18_GENE)]
    for r in mi.itertuples():
        tot = A[(A.intron_start == r.intron_start) & (A.intron_end == r.intron_end)].unique_spliced_fragments.sum()
        assert tot == r.pooled_unique, (r.intron_start, r.intron_end, tot, r.pooled_unique)
    A = A.merge(nlib[["stage_group", "n_libraries", "depth"]], on="stage_group", how="left")
    ex_rows = []
    for lab, m, mid in models:
        aa = gm.cds_length_aa(m["cds"]) if lab != "GenBank" else m["query_nt"] // 3 - 1
        m["aa"] = aa
        for a, b in m["exons"]:
            ex_rows.append(dict(panel="A", element="exon", model=lab, model_id=mid,
                                contig=contig.replace("pathogen_TSM_", ""), start_bp=a, end_bp=b,
                                cds=True, protein_length_aa=aa))
    E = pd.DataFrame(ex_rows)
    assert int(cur["aa"]) == int(fs.numbers.value("tsol18_curated_length")), "curated TSOL18 length differs"
    stop = max(b for _, b in cur["cds"])
    marks = pd.DataFrame([dict(panel="A", element="true stop (end of the curated CDS)", start_bp=stop - 2,
                               end_bp=stop)])
    return dict(A=A, E=E, marks=marks, models=models, contig=contig, gene_lo=gene_lo, gene_hi=gene_hi,
                gb_partner=gb_partner, nlib=nlib, stop=stop)


def draw_a(ax, d):
    ax._gm_frac = 0.0
    models, A = d["models"], d["A"]
    gb = models[2][1]
    lo = d["gene_lo"] - 45
    hi = d["gene_hi"] + 40
    gb_after = [e for e in gb["exons"] if e[0] > hi]
    g0 = gb_after[0][0]
    segs = gm.Segments([gm.Seg("main", lo, hi), gm.Seg("gb", g0 - 60, g0 + 140)], gap=60)
    ax.set_xlim(0, segs.total)
    xspan = segs.total

    def xs_any(bp):
        return segs.x("gb", bp) if bp > hi else segs.x("main", bp)

    # junctions drawn: those with >= 1 fragment in a drawn stage group, and every model junction
    js = A.groupby(["intron_start", "intron_end", "models_with_intron"], as_index=False).unique_spliced_fragments.sum()
    inside = lambda bp: (lo <= bp <= hi) or (segs.s["gb"].lo <= bp <= segs.s["gb"].hi)
    js = js[[inside(a) and inside(b + 1) for a, b in zip(js.intron_start, js.intron_end)]].reset_index(drop=True)
    stage_tot = A.groupby("stage_group").unique_spliced_fragments.sum()
    drawn_stages = [s for s in S.stages("tsol") if stage_tot.get(s.value, 0) > 0]
    spans = [(float(xs_any(a)), float(xs_any(b + 1))) for a, b in zip(js.intron_start, js.intron_end)]
    bp_per_pt = xspan / 392.0          # the axes is about 392 pt wide (layout estimate; only for label spacing)
    maxlab = A.groupby(["intron_start", "intron_end"]).unique_spliced_fragments.max()
    halfw = [(len(fs.num(maxlab[(a, b)])) * 4.6 / 2 + 2) * bp_per_pt for a, b in zip(js.intron_start, js.intron_end)]
    heights = gm.arc_heights(spans, halfw, h0=5.0)
    lxs = gm.label_xs(spans, halfw, heights, pad=1.5 * bp_per_pt)
    # Fig 5 page budget: nested labels are moved (and lowered by 1 pt), the arcs are not raised
    heights, lxs = gm.clear_nested(spans, heights, lxs, [w - 2 * bp_per_pt for w in halfw], x_per_pt=bp_per_pt,
                                   allow_raise=False)
    nested = [any(j != i and heights[j] > heights[i] and min(spans[j]) <= min(spans[i])
                  and max(spans[j]) >= max(spans[i]) for j in range(len(spans))) for i in range(len(spans))]
    row_h = max(heights) + 10.0 + 1.5
    # vertical layout (pt from the bottom of the axes)
    y_m1 = 9.0
    y_gb, y_wb, y_cur = 20.5, 32.0, 43.5
    y_arc0 = y_cur + 12.0
    yb = {s.value: y_arc0 + row_h * (len(drawn_stages) - 1 - i) for i, s in enumerate(drawn_stages)}
    top_needed = y_arc0 + row_h * len(drawn_stages) + 4
    ax._gm_top_needed = top_needed
    # arc rows: hairline baseline per row, label at the left
    mlo, mhi = segs.span("main")
    glo, ghi = segs.span("gb")
    for s in drawn_stages:
        y = yb[s.value]
        gm.hline(ax, mlo, mhi, y, lw=fs.LW_HAIR, colour=fs.N300, zorder=1)
        gm.hline(ax, glo, ghi, y, lw=fs.LW_HAIR, colour=fs.N300, zorder=1)
        row_label(ax, y + 1, wrap(s.label), va="bottom")
        sub = A[A.stage_group == s.value].set_index(["intron_start", "intron_end"]).unique_spliced_fragments
        for (a, b), (x0, x1), h, lx, nst in zip(zip(js.intron_start, js.intron_end), spans, heights, lxs, nested):
            gm.arc(ax, x0, x1, y + 0.6, h, int(sub[(a, b)]), label_x=lx, label_dy=0.5 if nst else 1.5)
    # models: curated filled in the 18K colour, rivals open
    for (lab, m, mid), y in zip(models, (y_cur, y_wb, y_gb)):
        for key, (s0, s1) in (("main", (lo, hi)), ("gb", (segs.s["gb"].lo, segs.s["gb"].hi))):
            ex = [(max(a, s0), min(b, s1)) for a, b in m["exons"] if b >= s0 and a <= s1]
            if not ex:
                continue
            gm.model(ax, lambda bp, k=key: segs.x(k, bp), ex, [(max(a, s0), min(b, s1)) for a, b in m["cds"]
                                                              if b >= s0 and a <= s1],
                     y, kind="family", cls="18k", open_style=(lab != "curated"), xspan=xspan)
        if lab == "GenBank":                        # the intron line runs on across the break
            last_main = max(b for a, b in m["exons"] if b <= hi)
            gm.hline(ax, float(segs.x("main", last_main + 1)), mhi, y)
            gm.hline(ax, glo, float(segs.x("gb", g0)), y)
            gm.hline(ax, float(segs.x("gb", gb_after[0][1] + 1)), ghi, y)
            gm.chevrons(ax, float(segs.x("main", last_main + 1)), mhi, y, 1, xspan=xspan)
        row_label(ax, y, f"{lab}, {fs.num(m['aa'])} aa")
    # structural marks below the models: true stop, 3'-UTR introns, continuation of the GenBank model
    xs_stop = float(segs.x("main", d["stop"] + 1))
    ax.plot([xs_stop], [y_m1], transform=gm.ytr(ax), linestyle="none", marker="^", markersize=fs.MS,
            markerfacecolor=fs.INK, markeredgecolor=fs.INK, markeredgewidth=0.5, zorder=4)
    gm.text_pt(ax, xs_stop - 5 * bp_per_pt, y_m1, "true stop", ha="right")
    utr = sorted({(a, b) for a, b, labs in zip(js.intron_start, js.intron_end, js.models_with_intron)
                  if a > d["stop"] and b <= d["gene_hi"]})
    u0, u1 = float(segs.x("main", min(a for a, _ in utr))), float(segs.x("main", max(b for _, b in utr) + 1))
    tr = gm.ytr(ax)
    ax.plot([u0, u0, u1, u1], [y_m1 + 3, y_m1, y_m1, y_m1 + 3], transform=tr, color=fs.INK,
            linewidth=fs.LW_HAIR, zorder=3)
    gm.text_pt(ax, u1 + 4 * bp_per_pt, y_m1, "3′-UTR introns", ha="left")
    # axis: kb ticks on both segments, break marks at the gap
    ticks, labels = [], []
    step_bp = 500
    for t in np.arange(np.ceil(lo / step_bp) * step_bp, hi + 1, step_bp):
        ticks.append(float(segs.x("main", t)))
        labels.append(fs.num(t / 1e3, 1))
    tg = round((segs.s["gb"].lo + segs.s["gb"].hi) / 2 / 100) * 100
    ticks.append(float(segs.x("gb", tg)))
    labels.append(fs.num(tg / 1e3, 1))
    ax.set_xticks(ticks)
    ax.set_xticklabels(labels)
    ax.set_xlabel(f"{fs.gene('TSOL18')} locus: position on {d['contig'].replace('pathogen_TSM_', '')} (kb)")
    ax.set_yticks([])
    ax.spines["left"].set_visible(False)
    ax.spines["bottom"].set_bounds(0, segs.total)
    gap_c = (mhi + glo) / 2
    ax.plot([mhi + 0.25 * (glo - mhi), glo - 0.25 * (glo - mhi)], [0, 0], transform=gm.ytr(ax), color=fs.WHITE,
            linewidth=fs.LW_EMPH, zorder=6, clip_on=False, solid_capstyle="butt")
    gm.break_marks(ax, gap_c, 0, dx=0.12 * (glo - mhi))
    return dict(drawn_stages=[s.value for s in drawn_stages], drawn_junctions=set(zip(js.intron_start, js.intron_end)))


# ================================================================================================ panel B
def block_list(s: str):
    """'pathogen_TSM_contig_02710:2223-2537;1695-2004(-)' -> (contig, [(a, b)...], strand)"""
    m = re.match(r"^(.*?):([\d\-;,]+)\(([+-])\)$", str(s))
    if not m:
        raise ValueError(f"unparsed alignment block {s!r}")
    return m.group(1), gm.parse_ranges(m.group(2)), m.group(3)


def b_inputs_complete(jm, xc, dec):
    """the explicit check behind the plan's fallback (FIGURE_PLAN 8.1): every round-2 element of panel B on disk"""
    need_models = {R2_L084_FRAGMENT, R2_C08084_PARTIAL, R2_JOINED}
    missing = sorted(need_models - set(jm.model_id))
    ok_x = xc[(xc.verdict == "supports_cross_contig_transcript") & xc["query"].isin(B_TRANSCRIPTS)]
    missing += [q for q in B_TRANSCRIPTS if q not in set(ok_x["query"])]
    if not (dec.status == "not decided").any():
        missing.append("l084_decisions: open statements")
    return (not missing), missing


def data_b(jm, xc, dec, ests, sel, r2, wbps_gff, long):
    jm = jm.copy()
    frag = jm[jm.model_id == R2_L084_FRAGMENT].sort_values("exon_order")
    part = jm[(jm.model_id == R2_C08084_PARTIAL) & ~jm.contig.str.endswith("02710")]
    joined = jm[jm.model_id == R2_JOINED]
    up_contig = joined[~joined.contig.str.endswith("02710")].contig.iloc[0]
    wb = gm.gff_models(wbps_gff, [L028_UNIT])[L028_UNIT]
    assert wb["contig"] == up_contig, (wb["contig"], up_contig)
    sel_l060 = sel[sel.unit_id == L060_UNIT].iloc[0]
    r2_l060 = r2[r2.unit_id == L060_UNIT].iloc[0]
    assert sel_l060.model_selected == r2_l060.r2_model, "L060: round-2 model differs from the selected model"
    l060_exons = gm.parse_ranges(sel_l060.cds_exons)
    rows = []

    def exon_rows(model, contig, exons, cds, unit, cls):
        for a, b in exons:
            rows.append(dict(panel="B", element="exon", model=model, unit_id=unit,
                             contig=contig.replace("pathogen_TSM_", ""), start_bp=a, end_bp=b,
                             r2_evidence_class=cls))
    cls = r2.set_index("unit_id").r2_evidence_class
    f_ex = list(zip(frag.start, frag.end))
    f_cds = [tuple(map(int, s.split("-"))) for s in frag.cds_part]
    exon_rows(R2_L084_FRAGMENT, frag.contig.iloc[0], f_ex, f_cds, L084_UNIT, cls[L084_UNIT])
    exon_rows("WBPS:" + L028_UNIT, wb["contig"], wb["exons"], wb["cds"], L028_UNIT, cls[L028_UNIT])
    p_ex = list(zip(part.start, part.end))
    p_cds = [tuple(map(int, s.split("-"))) for s in part.cds_part]
    exon_rows(R2_C08084_PARTIAL, part.contig.iloc[0], p_ex, p_cds, "exon on " + part.contig.iloc[0], "")
    exon_rows(sel_l060.model_selected, sel_l060.contig, l060_exons, l060_exons, L060_UNIT, cls[L060_UNIT])
    # transcripts: split alignments from the cross-contig table (both blocks), the L060 EST from est_alignments
    T = []
    ok_x = xc[(xc.verdict == "supports_cross_contig_transcript") & xc["query"].isin(B_TRANSCRIPTS)]
    for q in B_TRANSCRIPTS:
        r = ok_x[ok_x["query"] == q].iloc[0]
        ca, ba, sa = block_list(r.block_a)
        cb, bb, sb = block_list(r.block_b)
        # the matching junction-spanning RNA-seq row (same breakpoint)
        rs = xc[(xc.evidence_type == "rnaseq_junction_spanning_reads") & (xc.block_b.str.split(":").str[0] == cb)
                & (xc.block_a.str.split(":").str[0] == ca)]
        n_sp = int(rs.n_reads_total.iloc[0]) if len(rs) else None
        n_could = int(rs.n_could_show_total.iloc[0]) if len(rs) else None
        T.append(dict(query=q, query_type=r.query_type, evidence_id=r.evidence_id, contig_a=ca, blocks_a=ba,
                      contig_b=cb, blocks_b=bb, rnaseq_spanning=n_sp, rnaseq_could_show=n_could))
        for c, bl in ((ca, ba), (cb, bb)):
            for a, b in bl:
                rows.append(dict(panel="B", element=f"{r.query_type} alignment block", model=q, unit_id=r.evidence_id,
                                 contig=c.replace("pathogen_TSM_", ""), start_bp=a, end_bp=b,
                                 rnaseq_spanning_fragments=n_sp, rnaseq_fragments_could_show=n_could))
    e = ests[(ests.accession == L060_EST) & ests.primary.astype(bool)].iloc[0]
    est_introns = gm.parse_ranges(e.introns)
    est_ex, s0 = [], int(e.start)
    for a, b in est_introns:
        est_ex.append((s0, a - 1))
        s0 = b + 1
    est_ex.append((s0, int(e.end)))
    for a, b in est_ex:
        rows.append(dict(panel="B", element="EST alignment block", model=L060_EST, unit_id="",
                         contig=e.contig.replace("pathogen_TSM_", ""), start_bp=a, end_bp=b))
    # spliced-read arcs: unique spliced fragments pooled over the stage groups (egg full depth + 10 M libraries)
    arcs = []
    for unit, contig, exons in ((L028_UNIT, wb["contig"], wb["exons"]), (L084_UNIT, frag.contig.iloc[0], f_ex),
                                (L060_UNIT, sel_l060.contig, l060_exons)):
        for a, b in gm.introns_of(exons):
            n = sum(gm.counts_for(long, contig, a, b).values())
            arcs.append(dict(panel="B", element="junction", unit_id=unit, contig=contig.replace("pathogen_TSM_", ""),
                             intron_start=a, intron_end=b, unique_spliced_fragments=int(n)))
    rows += arcs
    B = pd.DataFrame(rows)
    return dict(B=B, T=T, frag=(frag.contig.iloc[0], f_ex, f_cds), wb=wb,
                part=(part.contig.iloc[0], p_ex, p_cds), l060=(sel_l060.contig, l060_exons), est060=est_ex,
                arcs=pd.DataFrame(arcs), cls=cls)


def draw_b(ax1, ax2, d):
    for ax in (ax1, ax2):
        gm.bare_axes(ax)
        ax._gm_frac = 1.0
    c02710, f_ex, f_cds = d["frag"]
    c08084, p_ex, p_cds = d["part"]
    wb = d["wb"]
    c01079 = wb["contig"]
    T = {t["query"]: t for t in d["T"]}
    # x windows: one bp scale for the three contigs of the L084 join; donor ends of the two upstream exons aligned
    don01079 = max(b for t in T.values() for b in [x[1] for x in t["blocks_a"]] if t["contig_a"] == c01079)
    don08084 = min(a for t in T.values() for a in [x[0] for x in t["blocks_a"]] if t["contig_a"] == c08084)
    lo1 = min(a for a, _ in wb["exons"]) - 60
    w1 = don01079 - lo1
    hi8 = don08084 + w1                 # flipped: x = off + (hi8 - bp) puts the contig_08084 donor under contig_01079's
    width1 = max(max(b for _, b in wb["exons"]) + 40 - lo1, hi8 - (min(a for a, _ in p_ex) - 300))
    acc = max(b for t in T.values() for b in [x[1] for x in t["blocks_b"]])
    lo2 = min(a for a, _ in f_ex) - 40
    hi2 = acc + 40
    segs = gm.Segments([[gm.Seg("c01079", lo1, lo1 + width1), gm.Seg("c08084", hi8 - width1, hi8, flip=True)],
                        gm.Seg("c02710", lo2, hi2, flip=True)], gap=640)
    ax1.set_xlim(0, segs.total)
    span1 = segs.total
    lvl = {k: S.level("MODEL_EVIDENCE", v) for k, v in d["cls"].items()}
    frag_level = S.level("MODEL_EVIDENCE", "fragment_of_gene_split_across_contigs")
    arcs = d["arcs"].set_index(["unit_id", "intron_start", "intron_end"]).unique_spliced_fragments
    Y = dict(head=-5, bracket=-15, model=-40, r1=-59, r2=-71, scale1=-74, head8=-86, r3=-97, r4=-109,
             scale=-120)
    xk = lambda k: (lambda bp: segs.x(k, bp))
    bp_pt = span1 / (0.665 * 164 * gm.MM_PT)      # pseudo-bp per pt at the planned axes width
    for k, c, y in (("c01079", c01079, Y["head"]), ("c02710", c02710, Y["head"]), ("c08084", c08084, Y["head8"])):
        lab = c.replace("pathogen_TSM_", "") + (" (− strand)" if segs.s[k].flip else "")
        gm.text_pt(ax1, segs.span(k)[0], y, lab, bold=True, va="center")
    m1 = gm.model(ax1, xk("c01079"), wb["exons"], wb["cds"], Y["model"], kind="level", level=lvl[L028_UNIT],
                  xspan=span1)
    m2 = gm.model(ax1, xk("c02710"), f_ex, f_cds, Y["model"], kind="level", level=lvl[L084_UNIT], xspan=span1)
    m3 = gm.model(ax1, xk("c08084"), p_ex, p_cds, Y["r3"], kind="level", level=frag_level, xspan=span1)
    for unit, key, ex in ((L028_UNIT, "c01079", wb["exons"]), (L084_UNIT, "c02710", f_ex)):
        for a, b in gm.introns_of(ex):
            x0, x1 = float(segs.x(key, a)), float(segs.x(key, b + 1))
            gm.arc(ax1, x0, x1, Y["model"] + gm.EXON_H / 2 + 0.5, 6.0, int(arcs[(unit, a, b)]))
    gm.text_pt(ax1, m1[0], Y["model"] - 6, L028_UNIT, va="top")
    gm.text_pt(ax1, m2[0], Y["model"] - 6, L084_UNIT, va="top")
    gm.text_pt(ax1, m3[0] - 3 * bp_pt, Y["r3"], "no gene model", ha="right", secondary=True)
    # bracket over the two annotated models flagged as fragments of one gene
    tr = gm.ytr(ax1)
    bx0, bx1 = m1[0], m2[1]
    yb = Y["bracket"]
    btxt = "probable fragments of the same gene"
    half = (len(btxt) * 4.3 / 2 + 3) * bp_pt
    xm = (bx0 + bx1) / 2
    ax1.plot([bx0, bx0, xm - half], [yb - 3.5, yb, yb], transform=tr, color=fs.INK, linewidth=fs.LW_HAIR)
    ax1.plot([xm + half, bx1, bx1], [yb, yb, yb - 3.5], transform=tr, color=fs.INK, linewidth=fs.LW_HAIR)
    gm.text_pt(ax1, xm, yb, btxt, ha="center", va="center")
    gap0, gap1 = segs.span("c01079")[1], segs.span("c02710")[0]
    for q, y in (("GU338867.1", Y["r1"]), ("GT892870.1", Y["r2"]), ("GT892185.1", Y["r4"])):
        t = T[q]
        ka = "c01079" if t["contig_a"] == c01079 else "c08084"
        xa = [(float(segs.x(ka, a)), float(segs.x(ka, b + 1))) for a, b in t["blocks_a"]]
        xb = [(float(segs.x("c02710", a)), float(segs.x("c02710", b + 1))) for a, b in t["blocks_b"]]
        for blocks in (xa, xb):
            pts = sorted((min(p), max(p)) for p in blocks)
            for p0, p1 in pts:
                gm.box(ax1, p0, p1, y, gm.EXON_H / 2, kind="ink")
            for (p0, p1), (q0, q1) in zip(pts[:-1], pts[1:]):
                gm.hline(ax1, p1, q0, y, lw=fs.LW_HAIR)
        x_from = max(max(p) for p in xa)
        x_to = min(min(p) for p in xb)
        gm.connector(ax1, x_from, x_to, y)
        gm.text_pt(ax1, (gap0 + gap1) / 2, y + 2.0, q, ha="center", va="bottom")
    done = set()
    for q, y in (("GT892870.1", Y["r2"]), ("GT892185.1", Y["r4"])):
        t = T[q]
        key = (t["contig_a"], t["contig_b"])
        if key in done or t["rnaseq_spanning"] is None:
            continue
        done.add(key)
        if t["rnaseq_spanning"] == 0:
            gm.text_pt(ax1, (gap0 + gap1) / 2, y - 2.5, "no RNA-seq read spans the join", ha="center", va="top",
                       secondary=True)
    sb = 200
    fs.declare_number(sb, source="scale-bar length (bp)")
    gm.bar_scale(ax1, segs.span("c01079")[0], sb, Y["scale1"], f"{fs.num(sb)} bp")
    gm.bar_scale(ax1, segs.span("c08084")[0], sb, Y["scale"], f"{fs.num(sb)} bp")
    gm.bar_scale(ax1, segs.span("c02710")[1] - sb, sb, Y["scale"], f"{fs.num(sb)} bp", ha="right")
    ax1._gm_bottom = Y["scale"] - 3
    # ------------------------------------------------------------------ L060 on its contig
    c060, ex060 = d["l060"]
    dyc = (Y["scale"] - Y["r1"]) / 2 - 2.0       # centre the L060 block against the stacked left blocks
    Y = {k: (v + dyc if k in ("head", "model", "r1") else v) for k, v in Y.items()}
    lo3 = min(a for a, _ in ex060 + d["est060"]) - 50
    hi3 = max(b for _, b in ex060 + d["est060"]) + 50
    s3 = gm.Segments([gm.Seg("c01878", lo3, hi3)], gap=0)
    ax2.set_xlim(0, s3.total)
    xk2 = lambda bp: s3.x("c01878", bp)
    gm.text_pt(ax2, 0, Y["head"], c060.replace("pathogen_TSM_", ""), bold=True, va="center")
    m4 = gm.model(ax2, xk2, ex060, ex060, Y["model"], kind="level", level=lvl[L060_UNIT], xspan=s3.total)
    for a, b in gm.introns_of(ex060):
        gm.arc(ax2, float(xk2(a)), float(xk2(b + 1)), Y["model"] + gm.EXON_H / 2 + 0.5, 6.0,
               int(arcs[(L060_UNIT, a, b)]))
    gm.text_pt(ax2, m4[0], Y["model"] - 6, L060_UNIT, va="top")
    pts = [(float(xk2(a)), float(xk2(b + 1))) for a, b in d["est060"]]
    for p0, p1 in pts:
        gm.box(ax2, p0, p1, Y["r1"], gm.EXON_H / 2, kind="ink")
    for (p0, p1), (q0, q1) in zip(pts[:-1], pts[1:]):
        gm.hline(ax2, p1, q0, Y["r1"], lw=fs.LW_HAIR)
    gm.text_pt(ax2, pts[0][0], Y["r1"] - 4, f"EST {L060_EST}", va="top")
    fs.declare_number(500, source="scale-bar length (bp)")
    gm.bar_scale(ax2, 0, 500, Y["scale"], f"{fs.num(500)} bp")
    ax2._gm_bottom = Y["scale"] - 3


# ================================================================================================ panel C
def data_c(r2, fmt, mem, keyn):
    t = r2[r2.family_class != "family_associated_noFnIII"].copy()
    nt = fmt.copy()
    nt["unit_id"] = np.where(nt.row_type == "gene", nt.gene_id, nt.module10_loci)
    t = t.merge(nt[["unit_id", "named_type"]], on="unit_id", how="left")

    def grp(r):
        if r.row_type != "gene":
            return "loci"
        return {"OAF_member": "OAF_only", "OAF_oncA_mixed": "mixed", "oncA_like": "oncA_only"}[r.family_class]
    t["row_group"] = t.apply(grp, axis=1)
    # frozen membership: the counts are asserted, never assumed
    fm = mem[mem.tag == "tsol_wbps"]
    n_frozen = fm.count_class.value_counts()
    n_rows = t.row_group.value_counts()
    assert n_rows["OAF_only"] == n_frozen["OAF_only"] == 39, (n_rows, n_frozen)
    assert n_rows["mixed"] == n_frozen["OAF_oncA_mixed"] == 3
    assert n_rows["oncA_only"] == n_frozen["oncA_like_only"] == 15
    for g, c in (("OAF_only", "OAF_member"), ("mixed", "OAF_oncA_mixed"), ("oncA_only", "oncA_like")):
        assert set(t[t.row_group == g].gene_id) == set(fm[fm.family_class == c].gene_id), g
    kn = dict(zip(keyn.name, keyn.value))
    n_oaf = n_rows["OAF_only"] + n_rows["mixed"]
    assert n_oaf == int(kn["n_OAF_annotated_gene_models"]) == 42
    oaf = t[t.row_group.isin(["OAF_only", "mixed"])]
    ff = oaf.fragment_flag.value_counts()
    assert ff.get("proven_by_transcript", 0) == int(kn["n_OAF_annotated_gene_models_with_fragment_flag_proven"])
    assert ff.get("probable", 0) == int(kn["n_OAF_annotated_gene_models_with_fragment_flag_probable"])
    assert ff.get("possible_contig_edge_only", 0) == int(kn["n_OAF_annotated_gene_models_with_fragment_flag_possible"])
    t["display_level"] = t.r2_evidence_class.map(lambda v: S.level("MODEL_EVIDENCE", v).key)
    t["display_class"] = t.r2_evidence_class.map(lambda v: S.level("MODEL_EVIDENCE", v).label)
    t["class_order"] = t.r2_evidence_class.map(lambda v: S.level("MODEL_EVIDENCE", v).order)
    t["type_order"] = t.named_type.map(lambda v: TYPE_ORDER.get(v, 7))
    t["contig_edge"] = t.contig_edge_truncated.astype(str).str.lower().eq("true")
    t["joined_by_transcript"] = t.fragment_flag.eq("proven_by_transcript")
    # gene groups with more than one tile are kept adjacent (sorted on the group's first member)
    gsize = t.groupby("gene_group_id").unit_id.transform("size")
    t["group_key"] = np.where(gsize > 1, t.gene_group_id, t.unit_id)
    t = t.sort_values(["row_group", "type_order", "class_order", "group_key", "unit_id"])
    t["n_row"] = t.groupby("row_group").unit_id.transform("size")
    t["n_class"] = t.groupby("display_level").unit_id.transform("size")
    t["n_OAF_annotated_gene_models"] = n_oaf
    t["n_probable_fragments_among_OAF_models"] = int(ff.get("proven_by_transcript", 0) + ff.get("probable", 0))
    t["n_joined_by_transcript_among_OAF_models"] = int(ff.get("proven_by_transcript", 0))
    t["n_possible_contig_edge_only_among_OAF_models"] = int(ff.get("possible_contig_edge_only", 0))
    labs = []
    for r in t.itertuples():
        lab = TILE_LABELS.get(r.unit_id)
        labs.append(lab[0] if lab else "")
    t["label"] = labs
    t["panel"] = "C"
    t["element"] = "tile"
    return t


def draw_c(ax, t, *, width_pt: float):
    """tiles in rows; x = slot (one per tile, a gap between named-type groups); y = pt from the top"""
    gm.bare_axes(ax)
    ax._gm_frac = 1.0
    gap_type = 0.6
    tile_h, tier = 8.0, 10.0
    rows, pos = [], {}
    slots = {}
    xmax = 0.0
    for g, title in ROWS_C:
        tt = t[t.row_group == g]
        x, prev, xs_ = 0.0, None, []
        for r in tt.itertuples():
            if prev is not None and r.type_order != prev:
                x += gap_type
            xs_.append(x)
            prev = r.type_order
            x += 1.0
        slots[g] = xs_
        xmax = max(xmax, x)
    ax.set_xlim(-0.15, xmax)
    x_per_pt = (xmax + 0.15) / width_pt
    w = 0.8
    tr = gm.ytr(ax)
    y = 0.0
    for g, title in ROWS_C:
        tt = t[t.row_group == g]
        xs_ = slots[g]
        # direct labels of this row: named tiles and joined fragment pairs, two tiers above the row
        labelled = [(x + w / 2, r.label, r.unit_id) for r, x in zip(tt.itertuples(), xs_) if r.label]
        for gid, sub in tt.groupby("gene_group_id"):
            if len(sub) > 1 and gid in TILE_LABELS:
                xx = sorted(x for r, x in zip(tt.itertuples(), xs_) if r.gene_group_id == gid)
                labelled.append(((xx[0] + xx[-1] + w) / 2, TILE_LABELS[gid][0], gid))
        labelled.sort()
        placed, end = [], -1e9
        for xc, lab, uid in labelled:
            wid = (len(lab) * 4.6 + 5) * x_per_pt
            xl = max(xc - w / 2, end)
            end = xl + wid
            placed.append((xc, xl, lab, uid))
        yt = y - (tier + 2.0 if placed else 0.0) - tile_h / 2
        for xc, xl, lab, uid in placed:
            kind = TILE_LABELS[uid][1]
            txt = fs.gene(lab) if kind == "gene" else fs.protein(lab)
            yl = yt + tile_h / 2 + 3.0
            if xl > xc - w / 2 + 1e-9:            # moved away from its tile: a leader to the label's left end
                ax.plot([xc, xl + 0.5 * x_per_pt * 4], [yt + tile_h / 2 + 0.6, yl + 1.5], transform=tr,
                        color=fs.N500, linewidth=fs.LW_HAIR, zorder=2)
            ax.text(xl, yl, txt, transform=tr, ha="left", va="bottom", zorder=4)
        for r, x in zip(tt.itertuples(), xs_):
            lv = S.level("MODEL_EVIDENCE", r.r2_evidence_class)
            ax.add_patch(Rectangle((x, yt - tile_h / 2), w, tile_h, **lv.patch_kw(), transform=tr, zorder=3))
            if r.joined_by_transcript:
                ax.plot([x + w / 2], [yt], transform=tr, linestyle="none", marker="o", markersize=fs.MS - 1,
                        markerfacecolor=fs.INK, markeredgecolor=fs.INK, markeredgewidth=0.5, zorder=4)
            if r.contig_edge:
                ax.plot([x + w / 2], [yt - tile_h / 2 - 3.0], transform=tr, linestyle="none", marker="^",
                        markersize=fs.MS - 1, markerfacecolor=fs.INK, markeredgecolor=fs.INK, markeredgewidth=0.5,
                        zorder=4)
            pos[r.unit_id] = (x, yt)
        for gid, sub in tt.groupby("gene_group_id"):
            if len(sub) > 1:
                xx = sorted(pos[u][0] for u in sub.unit_id)
                ax.plot([xx[0] + w, xx[-1]], [yt, yt], transform=tr, color=fs.INK, linewidth=fs.LW_DATA, zorder=4,
                        solid_capstyle="butt")
        sep = " " if title.endswith(",") else "\n"
        row_label(ax, yt, f"{title}{sep}{fs.n_label(int(tt.n_row.iloc[0]))}")
        n_lines = title.count("\n") + (1 if sep == " " else 2)
        # next row: below the contig-edge marks and at least one two-line label (19.5 pt) further down
        y = yt - 9.2 * n_lines + tile_h / 2
        rows.append((g, yt))
    ax._gm_bottom = y + 2.0
    return rows


def key_c(fig, t):
    hs = []
    nc = t.groupby("display_level").unit_id.size()
    for k, lv in S.MODEL_EVIDENCE.items():
        hs.append(Rectangle((0, 0), 1, 1, **lv.patch_kw(), label=f"{lv.label} ({fs.n_label(int(nc.get(k, 0)))})"))
    fr = S.MODEL_FRAGMENT
    hs.append(Rectangle((0, 0), 1, 1, **fr.patch_kw(), label=f"{fr.label} ({fs.n_label(int(nc.get(fr.key, 0)))})"))
    nj = int(t.joined_by_transcript.sum())
    ne = int(t.contig_edge.sum())
    hs.append(Line2D([], [], linestyle="none", marker="o", markersize=fs.MS - 1, markerfacecolor=fs.INK,
                     markeredgecolor=fs.INK, markeredgewidth=0.5,
                     label=f"fragment proven by a transcript ({fs.n_label(nj)})"))
    hs.append(Line2D([], [], linestyle="none", marker="^", markersize=fs.MS - 1, markerfacecolor=fs.INK,
                     markeredgecolor=fs.INK, markeredgewidth=0.5, label=f"model ends at a contig edge ({fs.n_label(ne)})"))
    hs.append(Line2D([], [], color=fs.INK, linewidth=fs.LW_DATA, label="tiles of one gene, joined"))
    t["n_joined_by_transcript"] = nj
    t["n_contig_edge"] = ne
    return fs.legend(fig, hs, where="lower center", ncol=3)


# ================================================================================================== main
def place(ax, left_mm, top_mm, width_mm, height_mm):
    W, H = fs.W2 * 25.4, HEIGHT_MM
    ax.set_position([left_mm / W, 1 - (top_mm + height_mm) / H, width_mm / W, height_mm / H])


def main():
    fs.use()
    cur_gff = figio.path("tsol_curated_gff")
    wbps_gff = figio.path("wbps19_gff_tsol")
    sam = figio.path("gb_cds_alignments")
    xwalk = figio.load("tsol_gb_crosswalk")
    jgw = figio.load("junctions_genomewide", usecols=["library", "contig", "intron_start", "intron_end", "strand",
                                                      "fragments", "fragments_unique", "max_anchor"])
    libs = figio.load("splice_libraries")
    mie = figio.load("model_intron_evidence")
    jm = figio.load("joined_models")
    xc = figio.load("cross_contig_evidence", low_memory=False)
    dec = figio.load("l084_decisions")
    ests = figio.load("est_alignments")
    sel = figio.load("model_selection")
    r2 = figio.load("model_evidence_classes_r2")
    fmt = figio.load("family_member_table")
    mem = figio.load("family_membership")
    keyn = figio.load("key_numbers_r2_gene_models")
    figio.load("nomenclature_synonyms")
    out = figio.outdir()

    da = data_a(cur_gff, wbps_gff, sam, xwalk, jgw, libs, mie)
    ok_b, missing_b = b_inputs_complete(jm, xc, dec)
    long_all, _nl = gm.stage_junction_counts(jgw, libs, ["pathogen_TSM_contig_02710", "pathogen_TSM_contig_01079",
                                                         "pathogen_TSM_contig_08084", "pathogen_TSM_contig_01878"])
    dc = data_c(r2, fmt, mem, keyn)

    fig, _ = fs.figure(fs.W2, HEIGHT_MM, rows=0)
    fig.set_layout_engine("none")          # content is placed in physical units (pt); axes are placed in mm
    W = fs.W2 * 25.4
    L, R, LETTER = AXES_LEFT_MM, 1.0, 5.0          # left margin for row labels; right margin; room for a panel letter
    ax_a = fig.add_axes([0.1, 0.1, 0.8, 0.1])
    ia = draw_a(ax_a, da)
    hA = ax_a._gm_top_needed / gm.MM_PT
    top = LETTER
    place(ax_a, L, top, W - L - R, hA)
    top += hA + 8.0
    panels = [ax_a]
    plotted = [da["A"].assign(drawn=lambda x: x.stage_group.isin(ia["drawn_stages"]) & pd.Series(
        [(a, b) in ia["drawn_junctions"] for a, b in zip(x.intron_start, x.intron_end)], index=x.index)),
        da["E"], da["marks"]]
    if ok_b:
        db = data_b(jm, xc, dec, ests, sel, r2, wbps_gff, long_all)
        ax_b1 = fig.add_axes([0.1, 0.1, 0.5, 0.1])
        ax_b2 = fig.add_axes([0.7, 0.1, 0.2, 0.1])
        draw_b(ax_b1, ax_b2, db)
        hB = -ax_b1._gm_bottom / gm.MM_PT
        top += LETTER
        wb1 = (W - 2 * R - 6.0) * 0.665
        place(ax_b1, PAGE_LEFT_MM, top, wb1, hB)
        place(ax_b2, PAGE_LEFT_MM + wb1 + 6.0, top, W - R - (PAGE_LEFT_MM + wb1 + 6.0), hB)
        top += hB
        panels.append(ax_b1)
        plotted.append(db["B"])
    else:
        # FIGURE_PLAN 8.1 fallback (R2-33): TSOL18 alone in panel A and the tiles in panel B; the L084 drawing
        # goes to Fig S14. Logged, never silent.
        print(f"FALLBACK {FIG}: panel B inputs incomplete ({'; '.join(missing_b)}): panel B moves to Fig S14",
              file=sys.stderr)
    ax_c = fig.add_axes([0.1, 0.1, 0.8, 0.1])
    wc = W - L - R
    draw_c(ax_c, dc, width_pt=wc * gm.MM_PT)
    hC = -ax_c._gm_bottom / gm.MM_PT
    top += LETTER
    place(ax_c, L, top, wc, hC)
    top += hC
    key_c(fig, dc)
    print(f"layout: A {hA:.1f} mm, C {hC:.1f} mm, content ends at {top:.1f} mm of {HEIGHT_MM}", file=sys.stderr)
    panels.append(ax_c)
    plotted.append(dc[["panel", "element", "row_group", "unit_id", "gene_id", "locus_ids", "named_type", "r2_evidence_class",
                       "display_class", "fragment_flag", "fragment_partners", "contig_edge", "joined_by_transcript",
                       "gene_group_id", "label", "n_row", "n_class", "n_OAF_annotated_gene_models",
                       "n_probable_fragments_among_OAF_models", "n_joined_by_transcript_among_OAF_models",
                       "n_possible_contig_edge_only_among_OAF_models", "n_joined_by_transcript", "n_contig_edge"]])
    plotted.append(da["nlib"].assign(panel="A", element="libraries per stage group"))
    fs.panel_letters(panels)
    data = pd.concat(plotted, ignore_index=True)
    data.insert(0, "figure", FIG)
    if os.environ.get("FIG_PREVIEW"):              # development only: look at the page before the lint runs
        fig.savefig(os.environ["FIG_PREVIEW"], dpi=200)
    fs.save(fig, FIG, data=data, outdir=out, colour_scale="FAMILY")
    figio.report(FIG)


if __name__ == "__main__":
    figio.main_guard(main, FIG)
