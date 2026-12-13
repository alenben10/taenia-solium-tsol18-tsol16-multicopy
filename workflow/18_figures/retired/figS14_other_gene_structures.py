#!/usr/bin/env python3
"""FigS14: (A) gene structures with spliced-read arcs per stage group for the other loci of the plan whose exons carry
spliced reads (TSOL16A, L014, TsM_001033600; the grammar of Fig 5A); (B) the spliced-read check of the 24
mixed-architecture gene models (OAF and oncA-like units in one model; S1-14) as a matrix of printed counts.

Panel B is conditional: it is drawn only when the S1-14 table (`mixed_architecture_check_r2`) is on disk with its
expected schema; otherwise the figure is rendered with panel A alone and reported as "in part" (explicit branch).
Inputs: wbps19_gff_tsol, tsol_curated_gff, junctions_genomewide, splice_libraries, model_selection,
model_evidence_classes_r2, model_intron_evidence, family_member_table, joined_models, mixed_architecture_check_r2,
mixed_architecture_introns_r2, nomenclature_synonyms.
"""
import sys
from pathlib import Path  # noqa: E402
HERE = Path(__file__).resolve().parent  # workflow/18_figures (CONTRIBUTING 6.1: no machine path)
sys.path.insert(0, str(HERE))
import os

import numpy as np
import pandas as pd
from matplotlib.patches import Rectangle

import figio
import figstyle as fs
from figstyle import semantics as S
import gene_model_draw as gm

FIG = "FigS14"
HEIGHT_MM = 215
# plan row FigS14: "TSOL16A, Tso31 (cDNA support only), L014, L047 and the cyst-expressed TsM_001033600"; the
# figure keeps those with RNA-seq spliced-read support at a model intron (supported_by_rnaseq in
# model_intron_evidence); the others are named in the legend
PLAN_LOCI = [("TsM_000130200", "tsol_wbps_L079", "L079"), ("TsM_000203200", "tsol_wbps_L012", "L012"),
             ("TsM_000794200", "tsol_wbps_L014", "L014"), ("TsM_001089600", "tsol_wbps_L047", "L047"),
             ("TsM_001033600", "tsol_wbps_L077", "L077")]
GENE_NAMES = {"TsM_000130200": "TSOL16A", "TsM_000203200": "Tso31"}
MIXED_CLASS = {"verified_single_transcript": "single transcript, verified",
               "partly_supported": "partly supported",
               "untested_no_expression": "untested: not expressed",
               "untested_no_transcript_data": "untested: no transcript data",
               "contradicted_fused_model": "contradicted: fused models"}
PAGE_LEFT_MM = 2.0


def wrap(label: str, width: int = 14) -> str:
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


def row_label(ax, y, text, *, axes_left_mm, col_left_mm, va="center"):
    return ax.annotate(text, xy=(0, y), xycoords=gm.ytr(ax, x_data=False),
                       xytext=(-(axes_left_mm - col_left_mm) * gm.MM_PT, 0), textcoords="offset points",
                       ha="left", va=va)


# ================================================================================================ panel A
def data_a(gff, cur_gff, jgw, libs, sel, r2, mie, fmt, jm):
    keep, dropped = [], []
    sup = mie[mie.supported_by_rnaseq.astype(str).str.lower() == "true"].groupby("gene_id").size()
    for gid, cur_id, locus in PLAN_LOCI:
        (keep if sup.get(gid, 0) > 0 else dropped).append((gid, cur_id, locus))
    wb = gm.gff_models(gff, [g for g, _, _ in keep])
    contigs = sorted({m["contig"] for m in wb.values()})
    long, nlib = gm.stage_junction_counts(jgw, libs, contigs)
    fm = fmt.set_index("gene_id")
    rr = r2.set_index("unit_id")
    sl = sel.set_index("unit_id")
    blocks, rows = [], []
    for gid, cur_id, locus in keep:
        w = wb[gid]
        cur = gm.curated_gff_cds(cur_gff, cur_id)
        r2m = rr.loc[gid, "r2_model"]
        # the round-2 model is drawn filled; on this contig it is the WBPS19 model (a completed model keeps the
        # WBPS19 exons on this contig and continues on another assembly: r2_joined_models)
        cont = jm[(jm.model_id == r2m) & (jm.contig != w["contig"])]
        if r2m.startswith("WBPS:"):
            assert r2m == "WBPS:" + gid
        else:
            on = jm[(jm.model_id == r2m) & (jm.contig == w["contig"])]
            assert sorted(zip(on.start, on.end)) == w["exons"], (gid, r2m)
        models = [("WBPS19", w, "filled")]
        if gm.introns_of(cur["exons"]) != gm.introns_of(w["exons"]) or cur["cds"] != w["cds"]:
            models.append(("curated", cur, "open"))
        utr = [tuple(map(int, u.split(":")[0].split("-"))) for u in str(sl.loc[gid, "utr_junctions_3p"]).split(";")
               if u and u != "nan"]
        lo = min(a for _, m, _ in models for a, _ in m["exons"])
        hi = max([b for _, m, _ in models for _, b in m["exons"]] + [b for _, b in utr])
        J = {}
        for lab, m, _ in models:
            for a, b in gm.introns_of(m["exons"]):
                J.setdefault((a, b), []).append(lab)
        obs = long[(long.contig == w["contig"]) & (long.intron_start >= lo) & (long.intron_end <= hi)]
        for a, b in set(zip(obs.intron_start, obs.intron_end)):
            J.setdefault((int(a), int(b)), [])
        for (a, b), labs in sorted(J.items()):
            c = gm.counts_for(long, w["contig"], a, b)
            for sg in S.stages("tsol"):
                rows.append(dict(panel="A", element="junction", gene_id=gid, locus=locus,
                                 contig=w["contig"].replace("pathogen_TSM_", ""), intron_start=a, intron_end=b,
                                 models_with_intron=";".join(labs) or "no model", stage_group=sg.value,
                                 stage_label=sg.label, unique_spliced_fragments=int(c.get(sg.value, 0))))
        for lab, m, _ in models:
            for a, b in m["exons"]:
                rows.append(dict(panel="A", element="exon", gene_id=gid, locus=locus, model=lab,
                                 contig=w["contig"].replace("pathogen_TSM_", ""), start_bp=a, end_bp=b))
        # cross-check: pooled counts of the WBPS19 introns equal the gene-model team's
        mi = mie[(mie.gene_id == gid) & (mie.model_source == "WBPS")]
        for r in mi.itertuples():
            tot = sum(gm.counts_for(long, w["contig"], r.intron_start, r.intron_end).values())
            assert tot == r.pooled_unique, (gid, r.intron_start, tot, r.pooled_unique)
        nt = fm.loc[gid, "named_type"]
        # lead ruling (QA_LOG, Fig 6 review): a Taenia model without a rule-based named type is "OAF, unnamed";
        # a nearest-type tint only for types of Taenia (18K, 16K, 45W, Tso31), never EG95 / oncB
        if nt != "divergent_unnamed":
            fam = S.family_of(nt)
        else:
            near = S.family_of(fm.loc[gid, "nearest_named_type"]).key
            fam = S.divergent(near) if near in ("18k", "16k", "45w", "tso31") else S.family_of("oaf")
        stop = max(b for _, b in w["cds"]) if (utr and w["strand"] == "+") else None
        clen = int(rr.loc[gid, "contig_length"])
        edge = clen if (len(cont) and hi + 60 >= clen) else None
        blocks.append(dict(gene_id=gid, locus=locus, contig=w["contig"], strand=w["strand"], models=models,
                           lo=lo, hi=hi, fam=fam, stop=stop, utr=utr, contig_end=edge,
                           continues_on=cont.contig.iloc[0] if len(cont) else None,
                           r2_class=rr.loc[gid, "r2_evidence_class"]))
        if edge:
            rows.append(dict(panel="A", element="contig end", gene_id=gid, locus=locus,
                             contig=w["contig"].replace("pathogen_TSM_", ""), start_bp=edge, end_bp=edge,
                             model=f"continues on {cont.contig.iloc[0]}"))
    A = pd.DataFrame(rows)
    return dict(A=A, blocks=blocks, nlib=nlib, dropped=dropped)


def draw_block(ax, b, A, *, axes_left_mm, col_left_mm, width_pt):
    """one locus: arc rows (stage groups with spliced reads at a drawn junction) above the models; y from bottom"""
    ax._gm_frac = 0.0
    gid = b["gene_id"]
    pad = 60
    lo, hi = b["lo"] - pad, b["hi"] + pad
    if b["contig_end"]:
        hi = b["contig_end"] + pad
    segs = gm.Segments([gm.Seg("w", lo, hi, flip=(b["strand"] == "-"))], gap=0)
    ax.set_xlim(0, segs.total)
    xs = lambda bp: segs.x("w", bp)
    sub = A[(A.gene_id == gid) & (A.element == "junction")]
    js = sub.groupby(["intron_start", "intron_end"], as_index=False).unique_spliced_fragments.sum()
    js = js[(js.intron_start >= lo) & (js.intron_end <= hi)].reset_index(drop=True)
    tot = sub.groupby("stage_group").unique_spliced_fragments.sum()
    stages = [s for s in S.stages("tsol") if tot.get(s.value, 0) > 0]
    spans = [tuple(sorted((float(xs(a)), float(xs(e + 1))))) for a, e in zip(js.intron_start, js.intron_end)]
    bp_per_pt = segs.total / width_pt
    mx = sub.groupby(["intron_start", "intron_end"]).unique_spliced_fragments.max()
    halfw = [(len(fs.num(mx[(a, e)])) * 4.6 / 2 + 2) * bp_per_pt for a, e in zip(js.intron_start, js.intron_end)]
    heights = gm.arc_heights(spans, halfw, h0=5.0)
    lxs = gm.label_xs(spans, halfw, heights, pad=2.0 * bp_per_pt)
    heights, lxs = gm.clear_nested(spans, heights, lxs, [w - 2 * bp_per_pt for w in halfw], x_per_pt=bp_per_pt)
    arc_need = max(heights) + 11.5
    row_hs = {s.value: max(arc_need, wrap(s.label).count("\n") * 9.4 + 10.0) for s in stages}
    models = b["models"]
    y_m2 = 7.0 if b["stop"] else 0.0
    y_m1 = y_m2 + 9.0 if (b["stop"] or b["contig_end"]) else 0.0
    ys = [y_m1 + 12.0 + 11.5 * (len(models) - 1 - i) for i in range(len(models))]
    y_arc0 = ys[0] + 12.0
    yb, yy = {}, y_arc0
    for s in reversed(stages):
        yb[s.value] = yy
        yy += row_hs[s.value]
    for s in stages:
        y = yb[s.value]
        gm.hline(ax, 0, segs.total, y, lw=fs.LW_HAIR, colour=fs.N300, zorder=1)
        row_label(ax, y + 1, wrap(s.label), axes_left_mm=axes_left_mm, col_left_mm=col_left_mm, va="bottom")
        c = sub[sub.stage_group == s.value].set_index(["intron_start", "intron_end"]).unique_spliced_fragments
        for (a, e), (x0, x1), h, lx in zip(zip(js.intron_start, js.intron_end), spans, heights, lxs):
            gm.arc(ax, x0, x1, y + 0.6, h, int(c[(a, e)]), label_x=lx)
    for (lab, m, style), y in zip(models, ys):
        gm.model(ax, xs, m["exons"], m["cds"], y, kind="family", cls=b["fam"], open_style=(style == "open"),
                 direction=1, xspan=segs.total)
        row_label(ax, y, lab, axes_left_mm=axes_left_mm, col_left_mm=col_left_mm)
    tr = gm.ytr(ax)
    if b["stop"]:
        xst = float(xs(b["stop"] + 1))
        ax.plot([xst], [y_m1], transform=tr, linestyle="none", marker="^", markersize=fs.MS, markerfacecolor=fs.INK,
                markeredgecolor=fs.INK, markeredgewidth=0.5, zorder=4)
        gm.text_pt(ax, xst - 5 * bp_per_pt, y_m1, "true stop", ha="right")
        u0 = float(xs(min(a for a, _ in b["utr"])))
        u1 = float(xs(max(e for _, e in b["utr"]) + 1))
        ax.plot([u0, u0, u1, u1], [y_m1 + 3, y_m1, y_m1, y_m1 + 3], transform=tr, color=fs.INK,
                linewidth=fs.LW_HAIR, zorder=3)
        gm.text_pt(ax, u1, y_m2, "3′-UTR intron" + ("s" if len(b["utr"]) > 1 else ""), ha="right")
    if b["contig_end"]:
        xe = float(xs(b["contig_end"]))
        ax.plot([xe, xe], [ys[-1] - 6, ys[0] + 6], transform=tr, color=fs.INK, linewidth=fs.LW_AXIS, zorder=3)
        gm.text_pt(ax, xe - 3 * bp_per_pt, y_m1, f"contig end; continues on {b['continues_on']}", ha="right",
                   secondary=True)
    # axis
    div = 1e3
    step = 500 if (hi - lo) > 1500 else 200
    ticks = np.arange(np.ceil(lo / step) * step, hi + 1, step)
    ax.set_xticks([float(xs(t)) for t in ticks])
    ax.set_xticklabels([fs.num(t / div, 1) for t in ticks])
    ax.set_xlabel(f"Position on {b['contig'].replace('pathogen_TSM_', '')} (kb)")
    ax.set_yticks([])
    ax.spines["left"].set_visible(False)
    top = yy + 2
    name = GENE_NAMES.get(gid)
    head = (f"{fs.gene(name)}, " if name else "") + f"{gid}, {b['locus']}; {b['fam'].label}"
    t = ax.annotate(head, xy=(0, top + 3), xycoords=gm.ytr(ax, x_data=False),
                    xytext=(-(axes_left_mm - col_left_mm) * gm.MM_PT, 0), textcoords="offset points",
                    ha="left", va="bottom", fontweight="bold")
    ax._gm_top_needed = top + 14
    return [s.value for s in stages]


# ================================================================================================ panel B
EXPECTED_B = ["model_key", "species", "tag", "gene_id", "unit_order", "n_bridge_introns", "mixed_class",
              "tie_fragments_model_introns", "tie_fragments_other_path", "bridge_rerouted_A1"]


def data_b(ev, iv):
    order = {k: i for i, k in enumerate(S.SPECIES_ORDER)}
    ev = ev.copy()
    ev["sp_key"] = ev.tag.map(lambda t: S.species_entry(t).key)
    ev["annot"] = ev.tag.map(lambda t: {"tsol_wbps": "WBPS19", "tsol_gb": "GenBank annotation"}.get(t, ""))
    ev["sort"] = ev.sp_key.map(order) * 10 + ev.tag.map(lambda t: 1 if t == "tsol_gb" else 0)
    ev = ev.sort_values(["sort", "gene_id"]).reset_index(drop=True)
    # bridge introns: unique spliced fragments summed over the RNA-seq libraries of the species (T. solium: the two
    # full-depth egg BAMs instead of their 10 M subsets; EST / cDNA rows are not RNA-seq)
    br = iv[iv.is_bridge_intron.astype(str).str.lower() == "true"].copy()
    tsol10 = br.library.isin(["SRR14668032", "SRR14668033"]) & br.species.eq("Taenia solium")
    br = br[~tsol10 & ~br.library.eq("EST_or_cDNA")]
    nl = br.groupby("model_key").library.nunique()
    bsum = br.groupby(["model_key", "intron_index", "intron_start", "intron_end"],
                      as_index=False).fragments_unique.sum()
    rows = []
    for r in ev.itertuples():
        tested = r.mixed_class != "untested_no_transcript_data"
        bb = bsum[bsum.model_key == r.model_key].sort_values("intron_index")
        vals = list(bb.fragments_unique.astype(int)) if tested else []
        tie = (int(r.tie_fragments_model_introns) + int(r.tie_fragments_other_path)) if tested else None
        cls = MIXED_CLASS[r.mixed_class]
        if r.mixed_class == "verified_single_transcript" and str(r.bridge_rerouted_A1) not in ("none", "nan"):
            cls = "verified via an unannotated exon"
        rows.append(dict(panel="B", element="mixed-architecture model", model_key=r.model_key, species=r.species,
                         tag=r.tag, annotation=r.annot, gene_id=r.gene_id, unit_order=r.unit_order,
                         n_bridge_introns=int(r.n_bridge_introns),
                         bridge_1=vals[0] if len(vals) > 0 else None, bridge_2=vals[1] if len(vals) > 1 else None,
                         bridge_3=vals[2] if len(vals) > 2 else None, joining_fragments=tie,
                         n_libraries_summed=int(nl.get(r.model_key, 0)) if tested else 0,
                         mixed_class=r.mixed_class, result=cls))
    B = pd.DataFrame(rows)
    assert len(B) == 24, len(B)
    return B


def draw_b(ax, B, *, width_mm):
    """a drawn table: rows = models grouped by species (registry order), columns = printed counts; a species whose
    models could not be tested (no transcript data on disk) is one hatched row (not assessed) naming the number of
    models; a measured zero prints 0 in n700"""
    gm.bare_axes(ax)
    ax._gm_frac = 1.0
    ax.set_xlim(0, width_mm)
    tr = gm.ytr(ax)
    na = S.CELL_STATES["not_assessed"]
    X = dict(gene=4.0, b1=50.0, b2=62.0, b3=74.0, tie=91.0, nlib=106.0, res=116.0)
    rh = 9.2
    y = -5.0
    gm.text_pt(ax, X["b2"], y, "bridge introns", ha="center", va="center")
    ax.plot([X["b1"] - 5, X["b3"] + 5], [y - 5.5, y - 5.5], transform=tr, color=fs.INK, linewidth=fs.LW_HAIR)
    gm.text_pt(ax, X["tie"], y, "joining", ha="center", va="center")
    y -= 10.5
    for k, h in (("b1", "1"), ("b2", "2"), ("b3", "3"), ("tie", "fragments"), ("nlib", "libraries")):
        gm.text_pt(ax, X[k], y, h, ha="center", va="center")
    gm.text_pt(ax, X["res"], y, "result of the check", ha="left", va="center")
    gm.text_pt(ax, X["gene"], y, "gene model", ha="left", va="center")
    y -= 6.5
    ax.plot([0, width_mm], [y, y], transform=tr, color=fs.INK, linewidth=fs.LW_HAIR)
    y -= 7.0

    def hatch(k, yy):
        ax.add_patch(Rectangle((X[k] - 4.5, yy - 3.4), 9, 6.8, **na.patch_kw(), transform=tr, zorder=2))

    for (sp, annot), grp in B.groupby(["species", "annotation"], sort=False):
        r0 = grp.iloc[0]
        q = annot or None
        gm.text_pt(ax, 0, y, fs.species(r0.tag, short=False, qualifier=q, bold=S.species_entry(r0.tag).focal),
                   ha="left", va="center")
        y -= rh
        if (grp.mixed_class == "untested_no_transcript_data").all():
            gm.text_pt(ax, X["gene"], y, f"{fs.num(len(grp))} models", ha="left", va="center")
            for k in ("b1", "tie"):
                hatch(k, y)
            gm.text_pt(ax, X["nlib"], y, fs.num(0), ha="center", va="center", secondary=True)
            gm.text_pt(ax, X["res"], y, MIXED_CLASS["untested_no_transcript_data"], ha="left", va="center")
            y -= rh
            continue
        for r in grp.itertuples():
            gm.text_pt(ax, X["gene"], y, r.gene_id, ha="left", va="center")
            for k, v in (("b1", r.bridge_1), ("b2", r.bridge_2), ("b3", r.bridge_3)):
                if int(k[1]) > r.n_bridge_introns:
                    continue
                gm.text_pt(ax, X[k], y, fs.num(int(v)), ha="center", va="center", secondary=(int(v) == 0))
            gm.text_pt(ax, X["tie"], y, fs.num(int(r.joining_fragments)), ha="center", va="center",
                       secondary=(int(r.joining_fragments) == 0))
            gm.text_pt(ax, X["nlib"], y, fs.num(int(r.n_libraries_summed)), ha="center", va="center")
            gm.text_pt(ax, X["res"], y, r.result, ha="left", va="center")
            y -= rh
    # the key of the hatch, directly under the table
    y -= 1.0
    ax.add_patch(Rectangle((X["gene"], y - 3.4), 6, 6.8, **na.patch_kw(), transform=tr, zorder=2))
    gm.text_pt(ax, X["gene"] + 8, y, na.label, ha="left", va="center")
    ax._gm_bottom = y - 6


# ================================================================================================== main
def place(ax, left_mm, top_mm, width_mm, height_mm):
    W, H = fs.W2 * 25.4, HEIGHT_MM
    ax.set_position([left_mm / W, 1 - (top_mm + height_mm) / H, width_mm / W, height_mm / H])


def main():
    fs.use()
    gff = figio.path("wbps19_gff_tsol")
    cur_gff = figio.path("tsol_curated_gff")
    jgw = figio.load("junctions_genomewide", usecols=["library", "contig", "intron_start", "intron_end", "strand",
                                                      "fragments", "fragments_unique", "max_anchor"])
    libs = figio.load("splice_libraries")
    sel = figio.load("model_selection")
    r2 = figio.load("model_evidence_classes_r2")
    mie = figio.load("model_intron_evidence")
    fmt = figio.load("family_member_table")
    jm = figio.load("joined_models")
    figio.load("nomenclature_synonyms")
    # panel B is conditional on the S1-14 table (FIGURE_PLAN: "pending in part")
    try:
        ev = figio.load("mixed_architecture_check_r2")
        iv = figio.load("mixed_architecture_introns_r2")
        have_b = all(c in ev.columns for c in EXPECTED_B)
        why_b = "" if have_b else "schema differs from the expected one"
    except figio.PendingInput as e:
        ev = iv = None
        have_b, why_b = False, str(e)
    out = figio.outdir()
    da = data_a(gff, cur_gff, jgw, libs, sel, r2, mie, fmt, jm)

    fig, _ = fs.figure(fs.W2, HEIGHT_MM, rows=0)
    fig.set_layout_engine("none")
    W = fs.W2 * 25.4
    LETTER, R = 5.0, 1.0
    colw = (W - PAGE_LEFT_MM - R - 6.0) / 2
    cols = [(PAGE_LEFT_MM, PAGE_LEFT_MM + 22.0, colw - 22.0),
            (PAGE_LEFT_MM + colw + 6.0, PAGE_LEFT_MM + colw + 6.0 + 22.0, colw - 22.0)]
    # column 1: the first two loci stacked; column 2: the third
    assign = [0, 0, 1] if len(da["blocks"]) == 3 else [i % 2 for i in range(len(da["blocks"]))]
    tops = [LETTER, LETTER]
    axes, drawn = [], {}
    for b, c in zip(da["blocks"], assign):
        cl, al, aw = cols[c]
        ax = fig.add_axes([0.1, 0.1, 0.3, 0.1])
        drawn[b["gene_id"]] = draw_block(ax, b, da["A"], axes_left_mm=al, col_left_mm=cl, width_pt=aw * gm.MM_PT)
        h = ax._gm_top_needed / gm.MM_PT
        place(ax, al, tops[c] + 4.5, aw, h - 4.5)
        tops[c] += h + 9.5
        axes.append(ax)
    top = max(tops)
    A = da["A"].copy()
    A["drawn"] = [(r.element != "junction") or (r.stage_group in drawn.get(r.gene_id, [])) for r in A.itertuples()]
    plotted = [A, da["nlib"].assign(panel="A", element="libraries per stage group")]
    for gid, cur_id, locus in da["dropped"]:
        plotted.append(pd.DataFrame([dict(panel="A", element="plan locus not drawn: no RNA-seq spliced read at a "
                                                             "model intron", gene_id=gid, locus=locus)]))
    panels = [axes[0]]
    if have_b:
        B = data_b(ev, iv)
        ax_b = fig.add_axes([0.1, 0.1, 0.8, 0.1])
        wbw = W - PAGE_LEFT_MM - R
        draw_b(ax_b, B, width_mm=wbw)
        hb = -ax_b._gm_bottom / gm.MM_PT
        top += LETTER - 3.0
        place(ax_b, PAGE_LEFT_MM, top, wbw, hb)
        top += hb
        panels.append(ax_b)
        plotted.append(B)
    else:
        print(f"IN PART {FIG}: panel B (mixed-architecture check) not drawn: {why_b}", file=sys.stderr)
    print(f"layout: content ends at {top:.1f} mm of {HEIGHT_MM}", file=sys.stderr)
    fs.panel_letters(panels)
    data = pd.concat(plotted, ignore_index=True)
    data.insert(0, "figure", FIG)
    if os.environ.get("FIG_PREVIEW"):
        fig.savefig(os.environ["FIG_PREVIEW"], dpi=200)
    fs.save(fig, FIG, data=data, outdir=out, colour_scale="FAMILY")
    figio.report(FIG)


if __name__ == "__main__":
    figio.main_guard(main, FIG)
