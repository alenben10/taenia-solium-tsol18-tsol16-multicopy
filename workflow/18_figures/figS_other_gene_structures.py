#!/usr/bin/env python3
"""`s_other_gene_structures`: spliced-read support of the other family gene models with covered exons
(170 x 125 mm, FAMILY scale).

One block per gene model (TSOL16A, the 45W-type model TsM_000794200, the unnamed OAF model TsM_001033600): the selected
model (model_selection) filled in the colour of its type, the curated model open with a 0.75-pt ink edge where it
differs; one arc row per stage group with spliced reads (unique spliced fragments; egg: two libraries at full depth,
other groups: subsampled libraries); a junction of the selected model without a read in a row is a flat dashed
bracket with "0"; junctions of the other model only hang under it; the true stop and the 3'-UTR intron where the
reads place them; the contig end where the model continues on another assembly. Same convention as Fig 6
(gene_model_draw.py). The spliced-read check of the mixed-architecture models is a supplementary table
(ts_mixed_architecture), not drawn here.

Inputs (registry): wbps19_gff_tsol, tsol_curated_gff, junctions_genomewide, splice_libraries, model_selection,
model_evidence_classes_r2, model_intron_evidence, family_member_table, joined_models, nomenclature_synonyms.
Run from workflow/18_figures:  FIG_DRAFT=1 nice -n 10 python -B figS_other_gene_structures.py
"""
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent          # workflow/18_figures (CONTRIBUTING 6.1: no machine path)
sys.path.insert(0, str(HERE))

import math                                     # noqa: E402
import os                                       # noqa: E402
import re                                       # noqa: E402

import numpy as np                              # noqa: E402
import pandas as pd                             # noqa: E402

import figio                                    # noqa: E402
import figstyle as fs                           # noqa: E402
from figstyle import semantics as S             # noqa: E402
import gene_model_draw as gm                    # noqa: E402

FIG_KEY = "s_other_gene_structures"
FIG_ID = figio.product_id(FIG_KEY)
FIG = FIG_ID
HEIGHT_MM = 145
W_MM = 170.0
MM = gm.MM_PT
PAGE_L = 2.0
PAGE_R = 168.2
# the gene models of the figure plan with RNA-seq spliced reads at a model intron (gene id, curated locus model)
GENES = [("TsM_000130200", "tsol_wbps_L079"), ("TsM_000794200", "tsol_wbps_L014"), ("TsM_001033600", "tsol_wbps_L077")]
GENE_NAMES = {"TsM_000130200": "TSOL16A"}          # nomenclature_synonyms (gene names italic)
CYST_PREFIX = "cysticercus, "
ROW_GAP = 4.0                                      # pt between stage rows


def short(c):
    return str(c).replace("pathogen_TSM_", "")


def place(ax, left_mm, top_mm, width_mm, height_mm):
    ax.set_position([left_mm / W_MM, 1 - (top_mm + height_mm) / HEIGHT_MM, width_mm / W_MM, height_mm / HEIGHT_MM])


def stage_text(label: str, grouped: bool) -> str:
    """two-line stage label; inside the 'cysticercus' bracket the word is not repeated (A-084)"""
    if grouped and label.startswith(CYST_PREFIX):
        rest = label[len(CYST_PREFIX):].split(", ")
        return rest[0] if len(rest) == 1 else rest[0] + ",\n" + ", ".join(rest[1:])
    parts = label.split(", ")
    if len(parts) == 1:
        return label
    if len(parts) == 2:
        return parts[0] + ",\n" + parts[1]
    return ", ".join(parts[:2]) + ",\n" + ", ".join(parts[2:])


# ===================================================================================================== data
def data_blocks(gff, cur_gff, jgw, libs, sel, r2, mie, fmt, jm):
    wb_all = gm.gff_models(gff, [g for g, _ in GENES])
    contigs = sorted({m["contig"] for m in wb_all.values()})
    long, nlib = gm.stage_junction_counts(jgw, libs, contigs)
    fm = fmt.set_index("gene_id")
    rr = r2.set_index("unit_id")
    sl = sel.set_index("unit_id")
    blocks, rows = [], []
    for gid, cur_id in GENES:
        w = wb_all[gid]
        contig = w["contig"]
        assert w["strand"] == "+", gid
        s = sl.loc[gid]
        # the selected model on this contig: WBPS19, or the part of a round-2 model on this contig (joined_models)
        if str(s.model_selected).startswith("WBPS:"):
            selm = dict(exons=w["exons"], cds=w["cds"])
            cont = None
        else:
            part = jm[(jm.model_id == s.model_selected) & (jm.contig == contig)].sort_values("exon_order")
            assert len(part), (gid, s.model_selected)
            selm = dict(exons=list(zip(part.start.astype(int), part.end.astype(int))),
                        cds=[tuple(map(int, c.split("-"))) for c in part.cds_part])
            other = jm[(jm.model_id == s.model_selected) & (jm.contig != contig)]
            cont = str(other.contig.iloc[0]) if len(other) else None
        cur = gm.curated_gff_cds(cur_gff, cur_id)
        rival = None
        if gm.introns_of(cur["exons"]) != gm.introns_of(selm["exons"]) or cur["cds"] != selm["cds"]:
            rival = dict(exons=cur["exons"], cds=cur["cds"], name="curated")
        # 3'-UTR junctions and the true stop (model_selection)
        utr = [(int(m_.group(1)), int(m_.group(2)), int(m_.group(3)))
               for m_ in re.finditer(r"(\d+)-(\d+):(\d+)", str(s.utr_junctions_3p))]
        stop = max(b for _, b in selm["cds"]) if utr else None
        pooled = gm.pooled_by_intron(long, contig)
        calls = gm.intron_calls(mie, contig)
        # HANDOVER: splice counts on the selected models (model_intron_evidence); asserted equal to the stage sums
        for k, (n, _sup) in calls.items():
            assert pooled.get(k, 0) == n, (gid, k, pooled.get(k, 0), n)
        for a, b, n in utr:
            assert pooled.get((a, b), 0) == n, (gid, a, b, n)
        models = [selm] + ([rival] if rival else [])
        lo = min(a for m in models for a, _ in m["exons"])
        hi = max([b for m in models for _, b in m["exons"]] + [b for _, b, _ in utr])
        clen = int(rr.loc[gid, "contig_length"])
        edge = clen if (cont and hi + 80 >= clen) else None
        obs = {k for k, n in pooled.items() if n > 0 and k[0] >= lo and k[1] <= hi
               and gm.library_max(jgw, libs, contig, *k) >= 2}
        row_set = sorted(obs | set(gm.introns_of(selm["exons"])))
        rival_only = [k for k in (gm.introns_of(rival["exons"]) if rival else []) if k not in row_set]
        stages = [sg for sg in S.stages("tsol")
                  if sum(gm.counts_for(long, contig, a, b).get(sg.value, 0) for a, b in row_set) > 0]
        for a, b in row_set:
            c = gm.counts_for(long, contig, a, b)
            has = (["selected"] if (a, b) in gm.introns_of(selm["exons"]) else []) + \
                (["curated"] if rival and (a, b) in gm.introns_of(rival["exons"]) else [])
            for sg in stages:
                rows.append(dict(panel="A", element="junction, stage row", gene_id=gid, contig=short(contig),
                                 intron_start=a, intron_end=b, models_with_intron=";".join(has) or "no model",
                                 stage_group=sg.value, stage_label=sg.label,
                                 unique_spliced_fragments=int(c.get(sg.value, 0))))
        for a, b in rival_only:
            rows.append(dict(panel="A", element="junction of the curated model only (all libraries)", gene_id=gid,
                             contig=short(contig), intron_start=a, intron_end=b,
                             unique_spliced_fragments=pooled.get((a, b), 0)))
        for name, m, style in (("selected", selm, "supported"), ("curated", rival, "rival")):
            if m is None:
                continue
            for a, b in m["exons"]:
                rows.append(dict(panel="A", element="exon", gene_id=gid, model=name, style=style,
                                 contig=short(contig), start_bp=a, end_bp=b))
        if stop:
            rows.append(dict(panel="A", element="true stop (end of the selected CDS)", gene_id=gid,
                             contig=short(contig), start_bp=stop - 2, end_bp=stop))
        if edge:
            rows.append(dict(panel="A", element="contig end", gene_id=gid, contig=short(contig), start_bp=edge,
                             end_bp=edge, continues_on=cont))
        cls = gm.type_class(fm.loc[gid, "named_type"], fm.loc[gid, "nearest_named_type"])
        blocks.append(dict(gid=gid, contig=contig, selm=selm, wbps_exons=w["exons"], rival=rival, utr=utr, stop=stop, lo=lo, hi=hi,
                           edge=edge, cont=cont, stages=stages, rival_only=rival_only, pooled=pooled, cls=cls,
                           name=GENE_NAMES.get(gid)))
    A = pd.DataFrame(rows)
    nl = nlib.assign(panel="A", element="libraries per stage group")
    return blocks, A, nl


# ================================================================================================== drawing
def draw_block(ax, b, A, *, width_mm, label_w_mm):
    """one gene model: head, arc rows, models, marks, axis; y in pt from the axes top; returns the height (pt)"""
    pad = 60
    lo, hi = b["lo"] - pad, (b["edge"] + pad if b["edge"] else b["hi"] + pad)
    ax.set_xlim(lo, hi)
    xpp = 1 / gm.pt_per_x(ax, width_mm * MM)
    left = -label_w_mm / width_mm
    sub = A[(A.gene_id == b["gid"]) & (A.element == "junction, stage row")]
    y = 0.0
    head = (f"{fs.gene(b['name'])}, " if b["name"] else "") + f"{b['gid']}; {b['cls'].label}"
    gm.text_pt(ax, left, 3.0, head, x_data=False, ha="left", va="bottom", bold=True)
    # stage rows; the consecutive cysticercus rows under one bracket head
    cyst = [sg for sg in b["stages"] if sg.label.startswith(CYST_PREFIX) and "second study" not in sg.label]
    group = len(cyst) >= 2
    first_cyst = True
    bracket_y = []
    # one row pitch per block: every stage row as high as the highest (QA editor: equal row pitches)
    need = []
    for sg in b["stages"]:
        ss = sub[sub.stage_group == sg.value]
        js = [gm.Junction(r.intron_start, r.intron_end + 1, int(r.unique_spliced_fragments)) for r in ss.itertuples()]
        gm.layout_junctions(js, xpp)
        need.append(max(gm.row_top(js), (stage_text(sg.label, group and sg in cyst).count("\n") + 1) * gm.TEXT_H
                        + 1.0))
    pitch = max(need)
    for sg in b["stages"]:
        grouped = group and sg in cyst
        if grouped and first_cyst:
            y -= gm.TEXT_H + 1.0
            gm.text_pt(ax, left, y + gm.TEXT_H / 2, "cysticercus", x_data=False, ha="left", va="center")
            first_cyst = False
        ss = sub[sub.stage_group == sg.value]
        js = [gm.Junction(r.intron_start, r.intron_end + 1, int(r.unique_spliced_fragments)) for r in ss.itertuples()]
        gm.layout_junctions(js, xpp)
        txt = stage_text(sg.label, grouped)
        lab_h = (txt.count("\n") + 1) * gm.TEXT_H
        base = y - pitch
        gm.hline(ax, lo, hi, base, lw=fs.LW_HAIR, colour=fs.N300, zorder=1)
        gm.draw_junctions(ax, js, base)
        x_lab = left + (2.5 / width_mm if grouped else 0)
        gm.text_pt(ax, x_lab, base + 1.0, txt, x_data=False, ha="left", va="bottom")
        if grouped:
            bracket_y.append((base + 1.0, base + 1.0 + lab_h))
        y = base - ROW_GAP
    if bracket_y:
        tr = gm.G.y_points_from_axes(ax, 1.0, x_data=False)
        xb = left + 1.0 / width_mm
        ax.plot([xb, xb], [min(a for a, _ in bracket_y), max(c for _, c in bracket_y)], transform=tr,
                color=fs.INK, linewidth=fs.LW_HAIR, clip_on=False)
    # models
    y -= 2.0 + gm.EXON_H / 2
    xspan = hi - lo
    sel_y = y
    gm.model(ax, lambda bp: bp, b["selm"]["exons"], b["selm"]["cds"], y, style="supported", cls=b["cls"],
             xspan=xspan)
    sel_name = "WBPS19" if b["selm"]["exons"] == b["wbps_exons"] else "selected"
    if not b["rival"]:
        sel_name += " (= curated)"
    gm.text_pt(ax, left, y, sel_name, x_data=False, ha="left", va="center")
    if b["rival"]:
        y -= gm.EXON_H + 1.5
        r = b["rival"]
        gm.model(ax, lambda bp: bp, r["exons"], r["cds"], y, style="rival", xspan=xspan)
        gm.text_pt(ax, left, y, "curated", x_data=False, ha="left", va="center")
        if b["rival_only"]:
            js = [gm.Junction(a, e + 1, b["pooled"].get((a, e), 0)) for a, e in b["rival_only"]]
            gm.layout_junctions(js, xpp)
            gm.draw_junctions(ax, js, y - gm.EXON_H / 2, sign=-1)
            y -= gm.ZERO_PT + gm.LABEL_DY + gm.TEXT_H
    tr = gm.ytr(ax)
    marks_y = y - gm.EXON_H / 2 - 6.0
    used = False
    if b["stop"]:
        xs_ = b["stop"] + 1
        gm.marker(ax, xs_, marks_y, "^", size=fs.MS_DENSE)
        gm.text_pt(ax, xs_ - 3.0 * xpp, marks_y, "true stop", ha="right", va="center")
        u0, u1 = min(a for a, _, _ in b["utr"]), max(e for _, e, _ in b["utr"]) + 1
        ax.plot([u0, u0, u1, u1], [marks_y + 2.0, marks_y, marks_y, marks_y + 2.0], transform=tr, color=fs.INK,
                linewidth=fs.LW_HAIR, zorder=3)
        marks_y2 = marks_y - gm.TEXT_H - 0.5
        word = "3′-UTR intron" + ("s" if len(b["utr"]) > 1 else "")
        gm.text_pt(ax, u1, marks_y2, word, ha="right", va="center")
        used = True
        marks_y = marks_y2
    if b["edge"]:
        xe = b["edge"]
        ax.plot([xe, xe], [y - gm.EXON_H / 2 - 1.0, sel_y + gm.EXON_H / 2 + 2.0], transform=tr, color=fs.INK,
                linewidth=fs.LW_AXIS, zorder=3)
        marks_y -= gm.TEXT_H / 2
        gm.text_pt(ax, xe - 2.0 * xpp, marks_y, f"contig end; continues\non {b['cont']}", ha="right",
                   va="center", secondary=True)
        marks_y -= gm.TEXT_H / 2
        used = True
    bottom = (marks_y - gm.TEXT_H / 2 - 1.0) if used else (y - gm.EXON_H / 2 - 1.0)
    ax.set_yticks([])
    ax.spines["left"].set_visible(False)
    span = hi - lo
    step = 500 if span > 1500 else 200
    ticks = [float(t) for t in np.arange(math.ceil(lo / step) * step, hi + 1, step)]
    ax.set_xticks(ticks)
    labs = [fs.num(t / 1e3, 1) for t in ticks]
    labs[-1] += " kb"
    ax.set_xticklabels(labs)
    ax.set_xlabel(f"Position on {short(b['contig'])}")
    return -bottom


def key(ax, blocks, n_stage_groups, nl):
    """key of the figure (QA editor: the reader must not need the legend for the marks), hand-set in a bare axes
    whose x is mm and y pt from its top; the same fills and junction marks as Fig 6"""
    gm.bare_axes(ax)
    ax.set_xticks([])
    ax.set_xlim(0, 1)
    w_mm = ax.get_position().width * W_MM
    ax.set_xlim(0, w_mm)
    sw = 6.0
    dy = 3.35 * MM
    classes = list(dict.fromkeys(b["cls"].key for b in blocks))
    y = -dy / 2
    for i, c in enumerate(classes):                    # the selected model, one swatch per type colour drawn
        gm.box(ax, i * (sw / len(classes)) + 0.15, (i + 1) * (sw / len(classes)) - 0.15, y, gm.EXON_H,
               style="supported", cls=S.family_of(c), clip_on=False)
    gm.text_pt(ax, sw + 1.6, y, "selected model, filled in the colour of its type", ha="left", va="center")
    y -= dy
    gm.box(ax, 0, sw, y, gm.EXON_H, style="rival", clip_on=False)
    gm.text_pt(ax, sw + 1.6, y, "other model (curated), open", ha="left", va="center")
    y -= dy
    j = gm.Junction(0.4, sw - 0.4, 1)
    j.height = gm.ARC_LEVELS_PT[0] * 0.8
    gm.draw_junctions(ax, [j], y - 4.0, label=False)
    gm.text_pt(ax, sw + 1.6, y, "junction: unique spliced fragments in the stage group", ha="left", va="center")
    y -= dy
    j = gm.Junction(0.4, sw - 0.4, 0)
    j.height = gm.ZERO_PT
    gm.draw_junctions(ax, [j], y - 2.5, label=False)
    gm.text_pt(ax, sw + 1.6, y, "junction of the selected model, no spliced read", ha="left", va="center")
    y -= dy
    gm.marker(ax, sw / 2, y, "^", size=fs.MS_DENSE)
    gm.text_pt(ax, sw + 1.6, y, "true stop", ha="left", va="center")
    y -= dy
    fs.declare_number(n_stage_groups, source="T. solium stage groups of the RNA-seq libraries (stage registry)")
    gm.text_pt(ax, 0, y, f"stage groups (of {n_stage_groups}) without a spliced fragment at the", ha="left",
               va="center", secondary=True)
    y -= dy
    egg = nl[nl.full_depth.astype(bool)]
    sub = nl[~nl.full_depth.astype(bool)].depth_million_pairs.dropna().astype(int).unique()
    if len(egg) != 1 or len(sub) != 1:
        raise AssertionError("one full-depth stage group and one subsampling depth expected")
    gm.text_pt(ax, 0, y, f"model are not drawn; egg: {fs.num(int(egg.n_libraries.iloc[0]))} libraries at full depth,",
               ha="left", va="center", secondary=True)
    y -= dy
    gm.text_pt(ax, 0, y, f"other groups: {fs.num(int(sub[0]))} million pairs per library", ha="left", va="center",
               secondary=True)
    return -(y - dy / 2)


# ===================================================================================================== main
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
    out = figio.outdir()
    blocks, A, nl = data_blocks(gff, cur_gff, jgw, libs, sel, r2, mie, fmt, jm)

    fig, _ = fs.figure(fs.W2, HEIGHT_MM, rows=0)
    fig.set_layout_engine("none")
    lab_w = 27.0
    col_w = (PAGE_R - PAGE_L - 6.0) / 2
    cols = [PAGE_L, PAGE_L + col_w + 6.0]
    assign = [0, 0, 1]
    tops = [5.5, 5.5]
    axes = []
    for b, c in zip(blocks, assign):
        ax = fig.add_axes([0.1, 0.1, 0.3, 0.1])
        x_ax, w_ax = cols[c] + lab_w, col_w - lab_w
        place(ax, x_ax, tops[c], w_ax, 40)
        h = draw_block(ax, b, A, width_mm=w_ax, label_w_mm=lab_w) / MM
        place(ax, x_ax, tops[c], w_ax, h)
        tops[c] += h + 10.5 + 6.0
        axes.append(ax)
    # the key in the free space at the foot of the left column
    kax = fig.add_axes([0.1, 0.1, 0.1, 0.1])
    place(kax, cols[0], tops[0] - 4.0, col_w, 30.0)
    hk = key(kax, blocks, len(S.stages("tsol")), nl) / MM
    place(kax, cols[0], tops[0] - 4.0, col_w, hk)
    tops[0] += hk - 4.0
    print(f"layout: columns end at {tops[0] - 6.0:.1f} / {tops[1] - 6.0:.1f} mm of {HEIGHT_MM}", file=sys.stderr)
    for ax in axes[1:] + [kax]:
        fs.subpanel(ax, of=axes[0])
    drawn = {(b["gid"], sg.value) for b in blocks for sg in b["stages"]}
    A["drawn"] = [(r.element != "junction, stage row") or ((r.gene_id, r.stage_group) in drawn)
                  for r in A.itertuples()]
    data = pd.concat([A, nl], ignore_index=True)
    data.insert(0, "figure", FIG)
    if os.environ.get("FIG_PREVIEW"):
        fig.savefig(os.environ["FIG_PREVIEW"], dpi=200)
    fs.save(fig, FIG, data=data, outdir=out, colour_scale="FAMILY")
    figio.report(FIG)


if __name__ == "__main__":
    figio.main_guard(main, FIG)
