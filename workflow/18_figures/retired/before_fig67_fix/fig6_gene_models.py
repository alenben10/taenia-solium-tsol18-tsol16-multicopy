#!/usr/bin/env python3
"""`gene_models`: gene models of the FnIII-like oncosphere-antigen family (170 mm wide, FAMILY scale).

A  TSOL18 on contig_01408: the selected (curated) model filled in the 18K colour, the WBPS19 and GenBank models open;
   one arc row per stage group with spliced reads (unique spliced fragments; egg: two libraries at full depth, other
   groups: subsampled libraries), junctions of the rival models without a read in any library as flat brackets under
   that model; one score per model at the right (introns supported by spliced RNA-seq reads / introns of the model;
   fragments on the other introns). Inset (joined to A by two connectors): the window around the corrected acceptor
   with both acceptors, the true stop and the 3'-UTR junctions, every junction labelled with the model that has it.
B  the gene split across contigs (TsM_000085200 + TsM_000120000, joined by the mRNA GU338867.1 (Tsol15) and an EST),
   the second transcript type (contig_08084 + contig_02710) and the single-domain model TsM_000334200 on one bp
   scale with one scale bar; selected models filled in their type colour; transcripts as ink blocks, dashed
   connectors across the contig break.
C  one tile per annotated gene model or locus, rows by unit class; tile fill = evidence class of the model on its
   contig, ink outline = probable fragment of the same gene, open dot = joined to its partner by a transcript,
   triangle = model ends at a contig edge; named genes first, names at 45 degrees.

Inputs (registry): tsol_curated_gff, wbps19_gff_tsol, gb_cds_alignments, tsol_gb_crosswalk, junctions_genomewide,
splice_libraries, model_intron_evidence, joined_models, cross_contig_evidence, l084_decisions, est_alignments,
model_selection, model_evidence_classes_r2, family_member_table, family_membership, key_numbers_r2_gene_models,
nomenclature_synonyms. Drawing: gene_model_draw.py (the module's gene-model convention, reproduced).
Run from workflow/18_figures:  FIG_DRAFT=1 nice -n 10 python -B fig6_gene_models.py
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
from matplotlib.patches import ConnectionPatch, Rectangle   # noqa: E402

import figio                                    # noqa: E402
import figstyle as fs                           # noqa: E402
from figstyle import semantics as S             # noqa: E402
import gene_model_draw as gm                    # noqa: E402

FIG_KEY = "gene_models"
FIG_ID = figio.product_id(FIG_KEY)
FIG = FIG_ID
KEY = "gene_models"
HEIGHT_MM = 195
W_MM = 170.0
MM = gm.MM_PT
PAGE_L = 2.0                 # row labels start here (mm); every panel shares this left edge
PAGE_R = 168.2              # right end of text (mm; page pad 1.3 mm + 0.5)
GUTTER_MM = 7.0             # extra white between the panels (gutters >= 8 mm with the head bands)

# ------------------------------------------------------------------------------------------- what is drawn
TSOL18_GENE = "TsM_000390400"
TSOL18_CURATED = "tsol_wbps_L050"
TSOL18_CURATED_MODEL = "curated:tsol_wbps:L050"
GB_QUERY = "KAL5965070.1"              # GenBank TSOL18 model TSMEX_007196 (protein accession of its CDS)
GB_GENE = "TSMEX_007196"
# panel B: units of the split gene and the round-2 models that represent them (joined_models / model_selection)
UP_UNIT, DOWN_UNIT, SINGLE_UNIT = "TsM_000085200", "TsM_000120000", "TsM_000334200"
R2_PARTIAL = "r2:partial:contig_08084+TsM_000120000:GT892185_type"
B_TRANSCRIPTS = ["GU338867.1", "GT892870.1", "GT892185.1"]   # cross-contig transcripts of l084_decisions
SINGLE_EST = "GT892284.1"
TRANSCRIPT_NAME = {"GU338867.1": "Tsol15"}                   # nomenclature_synonyms: the published cDNA of the locus
QUERY_WORD = {"cDNA_mRNA": "mRNA", "EST": "EST"}
# panel C: named tiles (gene / locus names, italic; nomenclature_synonyms), group label for a joined pair
TILE_NAMES = {"TsM_000390400": "TSOL18", "TsM_000130200": "TSOL16A", "TsM_001089500": "TSO45-4",
              "TsM_000203200": "Tso31", "tsol_wbps:L119": "TSO45-1", "GG002": "Tsol15"}
TYPE_ORDER = {"18K": 0, "16K": 1, "45W_d1": 2, "45W_d2": 2, "Tso31_d1": 3, "Tso31_d2": 3, "divergent_unnamed": 6,
              "not_applicable_no_OAF_unit": 8}
ROWS_C = [("OAF_only", "OAF units only,\n"), ("mixed", "OAF and oncA-like,\n"),
          ("oncA_only", "oncA-like only,\n"), ("loci", "OAF loci without a\ngene model, ")]
FRAGMENT_OUTLINE = ("proven_by_transcript", "probable")


def short(c):
    return str(c).replace("pathogen_TSM_", "")


type_class, marker = gm.type_class, gm.marker
pooled_by_intron, intron_calls = gm.pooled_by_intron, gm.intron_calls


def place(ax, left_mm, top_mm, width_mm, height_mm):
    ax.set_position([left_mm / W_MM, 1 - (top_mm + height_mm) / HEIGHT_MM, width_mm / W_MM, height_mm / HEIGHT_MM])


def wrap_stage(label: str) -> str:
    """two-line stage label: 'cysticercus,' / 'evaginated, 24–48 h' (vocabulary of consistency_rules 5)"""
    parts = label.split(", ")
    if len(parts) == 1:
        return label
    return parts[0] + ",\n" + ", ".join(parts[1:])


# ================================================================================================ panel A
def data_a(cur_gff, wbps_gff, sam, xwalk, jgw, libs, mie, sel, ts21):
    cur = gm.curated_gff_cds(cur_gff, TSOL18_CURATED)
    wb = gm.gff_models(wbps_gff, [TSOL18_GENE])[TSOL18_GENE]
    gb = gm.sam_model(sam, GB_QUERY)
    contig = wb["contig"]
    assert cur["contig"] == contig == gb["contig"] and cur["strand"] == wb["strand"] == gb["strand"] == "+"
    xr = xwalk[xwalk.tsol_gb_gene == GB_GENE].iloc[0]
    assert xr.validated_relation == "gb_spans_multiple_wbps_genes", xr.to_dict()
    gb_partner = [g for g in re.findall(r"TsM_\d+", str(xr.validated_partners)) if g != TSOL18_GENE][0]
    s = sel[sel.unit_id == TSOL18_GENE].iloc[0]
    # the selected model is the curated one: it is drawn filled (the supported model), the others open
    assert s.model_selected == TSOL18_CURATED_MODEL, s.model_selected
    assert gm.parse_ranges(s.cds_exons) == cur["cds"], (s.cds_exons, cur["cds"])
    models = [dict(name="curated", m=cur, style="supported", model_id=TSOL18_CURATED_MODEL),
              dict(name="WBPS19", m=wb, style="rival", model_id="WBPS:" + TSOL18_GENE),
              dict(name="GenBank", m=gb, style="rival", model_id=GB_GENE)]
    for d in models:
        d["aa"] = gm.cds_length_aa(d["m"]["cds"]) if d["name"] != "GenBank" else d["m"]["query_nt"] // 3 - 1
        d["introns"] = gm.introns_of(d["m"]["exons"])
    assert models[0]["aa"] == int(s.protein_length_selected) == int(fs.numbers.value("tsol18_curated_length"))
    long, nlib = gm.stage_junction_counts(jgw, libs, [contig])
    pooled = pooled_by_intron(long, contig)
    calls = intron_calls(mie, contig)
    # HANDOVER: splice counts on the selected models -- the pooled counts and the per-intron support calls are the
    # gene-model team's (model_intron_evidence); the stage rows split the same fragments by stage group (asserted)
    for k, (n, _sup) in calls.items():
        assert pooled.get(k, 0) == n, (k, pooled.get(k, 0), n)
    score_rows = []
    for d in models:
        sup, other = [], []
        for i, (a, b) in enumerate(d["introns"], start=1):
            n = pooled.get((a, b), 0)
            if (a, b) in calls:
                ok = calls[(a, b)][1]
            else:                      # not an intron of any model of the team: no read in any library (asserted)
                assert n == 0 and gm.library_max(jgw, libs, contig, a, b) == 0, (a, b, n)
                ok = False
            (sup if ok else other).append((i, a, b, n))
            score_rows.append(dict(panel="A", element="model intron", model=d["name"], model_id=d["model_id"],
                                   intron_index=i, intron_start=a, intron_end=b, pooled_unique_spliced_fragments=n,
                                   supported_by_spliced_reads=ok))
        d["sup"], d["other"] = sup, other
        d["k"], d["n_introns"] = len(sup), len(d["introns"])
        d["n_other"] = sum(x[3] for x in other)
    # the selected model's intron counts equal the gene-model table (TableS21 'introns': supported, contradicted, total)
    t = ts21[ts21.gene == TSOL18_GENE]
    if len(t):
        tv = [int(x) for x in re.findall(r"\d+", str(t.introns.iloc[0]))]
        assert tv[0] == models[0]["k"] and tv[-1] == models[0]["n_introns"], (tv, models[0]["k"])
    # junctions of the stage rows: the selected model's introns + every junction inside the drawn window that meets
    # the support rule (>= 2 unique spliced fragments in one library; the gene-model team's rule)
    gene_lo = min(a for d in models[:2] for a, _ in d["m"]["exons"])
    gene_hi = max(b for d in models[:2] for _, b in d["m"]["exons"])
    lo, hi = gene_lo - 50, gene_hi + 50
    obs = {k for k, n in pooled.items() if n > 0 and k[0] >= lo and k[1] <= hi
           and gm.library_max(jgw, libs, contig, *k) >= 2}
    row_set = sorted(obs | set(models[0]["introns"]))
    stage_rows = []
    for sg in S.stages("tsol"):
        tot = sum(gm.counts_for(long, contig, a, b).get(sg.value, 0) for a, b in row_set)
        if tot > 0:
            stage_rows.append(sg)
    A = []
    for a, b in row_set:
        c = gm.counts_for(long, contig, a, b)
        has = [d["name"] for d in models if (a, b) in d["introns"]]
        for sg in stage_rows:
            A.append(dict(panel="A", element="junction, stage row", contig=short(contig), intron_start=a,
                          intron_end=b, models_with_intron=";".join(has) or "no model", stage_group=sg.value,
                          stage_label=sg.label, unique_spliced_fragments=int(c.get(sg.value, 0))))
    A = pd.DataFrame(A)
    # rival-only junctions without a read in any library: drawn once, under their model
    rival_zero = []
    for d in models[1:]:
        for i, a, b, n in d["other"]:
            if (a, b) not in row_set and n == 0 and lo <= a <= hi:     # drawn where its donor is in the window
                rival_zero.append(dict(model=d["name"], intron_index=i, intron_start=a, intron_end=b))
    nl = nlib[nlib.stage_group.isin([s_.value for s_ in stage_rows])].copy()
    nl["panel"], nl["element"] = "A", "libraries per stage group"
    exons = []
    for d in models:
        for a, b in d["m"]["exons"]:
            exons.append(dict(panel="A", element="exon", model=d["name"], model_id=d["model_id"], contig=short(contig),
                              start_bp=a, end_bp=b, protein_length_aa=d["aa"], style=d["style"]))
    scores = pd.DataFrame([dict(panel="A", element="model score", model=d["name"], model_id=d["model_id"],
                                introns_supported=d["k"], introns_of_model=d["n_introns"],
                                fragments_on_unsupported_introns=d["n_other"],
                                unsupported_introns=",".join(str(x[0]) for x in d["other"]),
                                protein_length_aa=d["aa"]) for d in models])
    # inset: acceptors of the corrected intron, the true stop and the 3'-UTR junctions (model_selection)
    stop = max(b for _, b in cur["cds"])
    utr = [(int(m_.group(1)), int(m_.group(2)), int(m_.group(3)))
           for m_ in re.finditer(r"(\d+)-(\d+):(\d+)", str(s.utr_junctions_3p))]
    for a, b, n in utr:
        assert pooled.get((a, b), 0) == n, ((a, b), n)
    acc = sorted({b for d in models[:2] for a, b in d["introns"] if a < stop < b + 200 and b < stop})
    ilo = int(math.floor((min(acc) - 5) / 10) * 10)
    ihi = int(math.ceil((max(b for _, b, _ in utr) + 6) / 10) * 10)
    inset = []
    for d in models[:2]:
        for a, b in d["introns"]:
            if ilo <= b <= ihi or ilo <= a <= ihi:
                inset.append(dict(panel="A inset", element="junction", model=d["name"], intron_start=a, intron_end=b,
                                  pooled_unique_spliced_fragments=pooled.get((a, b), 0)))
    for a, b, n in utr:
        if not any(x["intron_start"] == a and x["intron_end"] == b for x in inset):
            has = [d["name"] for d in models if (a, b) in d["introns"]]
            inset.append(dict(panel="A inset", element="junction", model=";".join(has) or "no model",
                              intron_start=a, intron_end=b, pooled_unique_spliced_fragments=n))
    inset = pd.DataFrame(inset)
    inset["window_start"], inset["window_end"] = ilo, ihi
    inset["acceptor"] = inset.intron_end
    marks = pd.DataFrame([dict(panel="A inset", element="true stop (end of the selected CDS)", start_bp=stop - 2,
                               end_bp=stop),
                          dict(panel="A inset", element="3'-UTR introns", start_bp=min(a for a, _, _ in utr),
                               end_bp=max(b for _, b, _ in utr))])
    return dict(A=A, models=models, contig=contig, lo=lo, hi=hi, stage_rows=stage_rows, nlib=nl,
                rival_zero=rival_zero, exons=pd.DataFrame(exons), scores=scores, introns=pd.DataFrame(score_rows),
                inset=inset, ilo=ilo, ihi=ihi, stop=stop, utr=utr, marks=marks, gb_partner=gb_partner,
                gb_rest=[(a, b) for a, b in gb["exons"] if a > hi])


def draw_a(ax, d, *, width_mm, right_mm):
    """stage rows, models, rival-only brackets, x axis; y in pt from the top (0 = axes top); returns the height (pt)"""
    ax.set_xlim(d["lo"], d["hi"])
    xpp = 1 / gm.pt_per_x(ax, width_mm * MM)              # bp per pt
    left = -(d["left_mm"] - PAGE_L) / width_mm             # axes fraction of the label column
    right = 1 + (right_mm - d["left_mm"] - width_mm) / width_mm
    A = d["A"]
    y = 0.0
    for sg in d["stage_rows"]:
        sub = A[A.stage_group == sg.value]
        js = [gm.Junction(r.intron_start, r.intron_end + 1, int(r.unique_spliced_fragments))
              for r in sub.itertuples()]
        gm.layout_junctions(js, xpp)
        top = gm.row_top(js)
        base = y - max(top, 2 * gm.TEXT_H + 1.0)
        gm.hline(ax, d["lo"], d["hi"], base, lw=fs.LW_HAIR, colour=fs.N300, zorder=1)
        gm.draw_junctions(ax, js, base)
        gm.text_pt(ax, left, base + 1.0, wrap_stage(sg.label), x_data=False, ha="left", va="bottom")
        n = d["nlib"][d["nlib"].stage_group == sg.value].iloc[0]
        nt = fs.n_label(int(n.n_libraries))          # libraries of the group; depths in the legend (light pass)
        gm.text_pt(ax, right, base + 1.0, nt, x_data=False, ha="left", va="bottom", secondary=True)
        y = base - 1.5
    # models: score column head, then one row per model
    # the score counts RNA-seq reads only (an EST-supported intron does not count): said in the head (QA editor)
    gm.text_pt(ax, right, y - 1.0, "Introns with RNA-seq support", x_data=False, ha="left", va="top", bold=True)
    y -= 1.0 + gm.TEXT_H + 1.0 + gm.EXON_H / 2
    xspan = d["hi"] - d["lo"]
    d["model_y"] = {}
    for md in d["models"]:
        m = md["m"]
        ex = [(max(a, d["lo"]), min(b, d["hi"])) for a, b in m["exons"] if b >= d["lo"] and a <= d["hi"]]
        cds = [(max(a, d["lo"]), min(b, d["hi"])) for a, b in m["cds"] if b >= d["lo"] and a <= d["hi"]]
        gm.model(ax, lambda bp: bp, ex, cds, y, style=md["style"], cls="18k", xspan=xspan)
        if any(a > d["hi"] for a, _ in m["exons"]):            # the model runs on beyond the window
            last = max(b for _, b in ex)
            gm.hline(ax, last + 1, d["hi"], y)
        d["model_y"][md["name"]] = y
        lab = f"{md['name']}, {fs.num(md['aa'])} aa"
        # the GenBank model's further exons beyond the window: in the legend (light pass)
        gm.text_pt(ax, left, y, lab, x_data=False, ha="left", va="center")
        sc = fs.frac(md["k"], md["n_introns"])        # the fragments on the unsupported introns: legend
        gm.text_pt(ax, right, y, sc, x_data=False, ha="left", va="center")
        # junctions of this rival model only, without a read in any library: flat brackets under the model
        rz = [r for r in d["rival_zero"] if r["model"] == md["name"]]
        step = gm.EXON_H / 2
        if rz:
            js = [gm.Junction(r["intron_start"], min(r["intron_end"] + 1, d["hi"]), 0) for r in rz]
            gm.layout_junctions(js, xpp)
            gm.draw_junctions(ax, js, y - gm.EXON_H / 2, sign=-1)
            step = gm.EXON_H / 2 + gm.ZERO_PT + gm.BASE_DY + gm.LABEL_DY + gm.TEXT_H
        y -= step + 2.5 + gm.EXON_H / 2
    bottom = y + gm.EXON_H / 2
    ax.set_yticks([])
    ax.spines["left"].set_visible(False)
    ticks = [float(t) for t in np.arange(math.ceil(d["lo"] / 500) * 500, d["hi"] + 1, 500)]
    ax.set_xticks(ticks)
    labs = [fs.num(t / 1e3, 1) for t in ticks]
    labs[-1] += " kb"
    ax.set_xticklabels(labs)
    return -bottom


def draw_inset(ax, d, *, width_mm):
    """the window around the corrected acceptor at base scale; y in pt from the top; returns the height (pt)"""
    lo, hi = d["ilo"], d["ihi"]
    gm.bare_axes(ax)
    ax.set_xlim(lo, hi)
    xpp = 1 / gm.pt_per_x(ax, width_mm * MM)
    left = -(d["left_mm"] - PAGE_L) / width_mm
    ins = d["inset"]
    cur, wb = d["models"][0], d["models"][1]
    tr = gm.ytr(ax)
    # junction row: the 3'-UTR junctions inside the window, labelled with the model that has them
    loc = ins[ins.intron_start >= lo]
    js = [gm.Junction(r.intron_start, r.intron_end + 1, int(r.pooled_unique_spliced_fragments),
                      text=f"{r.model}: {fs.num(int(r.pooled_unique_spliced_fragments))}") for r in loc.itertuples()]
    gm.layout_junctions(js, xpp)
    inc = ins[(ins.intron_start < lo) & ins.model.isin(["curated", "WBPS19"])].sort_values(
        "pooled_unique_spliced_fragments", ascending=False)
    top = max(gm.row_top(js), gm.ARC_LEVELS_PT[0] + gm.BASE_DY + gm.LABEL_DY + gm.TEXT_H)
    base = -top
    gm.draw_junctions(ax, js, base)
    b = base + gm.BASE_DY
    # junctions entering from the donor left of the window: the curated one (an arc's leg), the WBPS19 one (flat, 0)
    for r in inc.itertuples():
        x1 = r.intron_end + 1
        n = int(r.pooled_unique_spliced_fragments)
        txt = f"{r.model}, acceptor {fs.num(r.intron_end)}: {fs.num(n)}"
        if n > 0:
            h = gm.ARC_LEVELS_PT[0]
            k = 3.0
            t_ = np.linspace(0, np.pi / 2, 24)
            xs = np.concatenate([[lo], x1 - k + k * np.sin(t_)])
            ys = np.concatenate([[b + h], b + h * np.cos(t_)])
            ax.plot(xs, ys, transform=tr, color=fs.INK, linewidth=fs.LW_CTX, zorder=3, solid_capstyle="butt")
            gm.text_pt(ax, lo + 0.3, b + h + gm.LABEL_DY, txt, ha="left", va="bottom")
        else:
            h = gm.ZERO_PT
            ax.plot([lo, x1, x1], [b + h, b + h, b], transform=tr, color=fs.INK, linewidth=fs.LW_CTX,
                    linestyle=gm.DASH0, zorder=3)
            gm.text_pt(ax, lo - 2.0 * xpp, b + h, txt, ha="right", va="center")
    # the true stop of the selected model: a marker over the end of its CDS, labelled at its left
    xs_ = d["stop"] + 1
    ys_ = b + 4.0
    marker(ax, xs_, ys_, "v", size=fs.MS_DENSE)
    gm.text_pt(ax, xs_ - 3.0 * xpp, ys_, "true stop", ha="right", va="center")
    # models
    y = base - 2.0 - gm.EXON_H / 2
    for md in (cur, wb):
        m = md["m"]
        ex = [(max(a, lo), min(b_, hi)) for a, b_ in m["exons"] if b_ >= lo and a <= hi]
        cds = [(max(a, lo), min(b_, hi)) for a, b_ in m["cds"] if b_ >= lo and a <= hi]
        gm.hline(ax, lo, min(a for a, _ in ex), y)
        if max(b_ for _, b_ in m["exons"]) > hi:
            gm.hline(ax, max(b_ for _, b_ in ex) + 1, hi, y)
        gm.model(ax, lambda bp: bp, ex, cds, y, style=md["style"], cls="18k", xspan=hi - lo, clip_on=False)
        gm.text_pt(ax, left, y, md["name"], x_data=False, ha="left", va="center")
        y -= gm.EXON_H + 1.5
    # the 3'-UTR introns of the selected model's transcript: a bracket under the models, labelled at its left
    u0, u1 = min(a for a, _, _ in d["utr"]), max(b_ for _, b_, _ in d["utr"]) + 1
    ym = y + gm.EXON_H / 2 + 1.5 - 5.0                     # 5 pt under the lowest model row
    ax.plot([u0, u0, u1, u1], [ym + 2.0, ym, ym, ym + 2.0], transform=tr, color=fs.INK, linewidth=fs.LW_HAIR,
            zorder=3)
    gm.text_pt(ax, u0 - 2.0 * xpp, ym, "3′-UTR introns", ha="right", va="center")
    return -(ym - gm.TEXT_H / 2 - 0.5)


# ================================================================================================ panel B
def block_list(s: str):
    """'pathogen_TSM_contig_02710:2223-2537;1695-2004(-)' -> (contig, [(a, b)...], strand)"""
    m = re.match(r"^(.*?):([\d\-;,]+)\(([+-])\)$", str(s))
    if not m:
        raise ValueError(f"unparsed alignment block {s!r}")
    return m.group(1), gm.parse_ranges(m.group(2)), m.group(3)


def model_parts(jm, sel, unit_or_model):
    """{contig: dict(exons, cds, strand)} of a round-2 model (joined_models), by unit (selected model) or model id"""
    mid = unit_or_model
    if mid in set(sel.unit_id):
        mid = sel[sel.unit_id == mid].model_selected.iloc[0]
    rows = jm[jm.model_id == mid]
    out = {}
    for r in rows.itertuples():
        p = out.setdefault(r.contig, dict(exons=[], cds=[], strand=r.strand, model_id=mid))
        p["exons"].append((int(r.start), int(r.end)))
        if isinstance(r.cds_part, str) and "-" in r.cds_part:
            a, b = map(int, r.cds_part.split("-"))
            p["cds"].append((a, b))
    for p in out.values():
        p["exons"].sort()
        p["cds"].sort()
    return out


def data_b(jm, xc, dec, ests, sel, r2, fmt, long, mie, jgw, libs):
    if not (dec.status == "not decided").any():
        raise figio.PendingInput("l084_decisions: no open statement (expected the one-or-two-genes question)")
    up = model_parts(jm, sel, UP_UNIT)
    down = model_parts(jm, sel, DOWN_UNIT)
    part = model_parts(jm, sel, R2_PARTIAL)
    c_up = [c for c in up if c.endswith("01079")][0]
    c_down = [c for c in down][0]
    c_part = [c for c in part if not c.endswith("02710")][0]
    assert set(up) == {c_up, c_down}, up.keys()          # the selected joined model of UP_UNIT spans both contigs
    assert up[c_down]["exons"] == down[c_down]["exons"] == part[c_down]["exons"]
    s1 = sel[sel.unit_id == SINGLE_UNIT].iloc[0]
    single = dict(exons=gm.parse_ranges(s1.cds_exons), strand=s1.strand)
    single["cds"] = list(single["exons"])
    c_single = s1.contig
    fm = fmt.set_index("gene_id")
    cls = {u: type_class(fm.loc[u, "named_type"], fm.loc[u, "nearest_named_type"])
           for u in (UP_UNIT, DOWN_UNIT, SINGLE_UNIT)}
    assert len({c.colour for c in cls.values()}) == 1, cls      # one type colour in the panel
    rr = r2.set_index("unit_id")
    for u in (UP_UNIT, DOWN_UNIT):
        assert rr.loc[u, "fragment_flag"] == "proven_by_transcript" and rr.loc[u, "gene_group_id"] == \
            rr.loc[UP_UNIT, "gene_group_id"], u
    T = {}
    ok_x = xc[(xc.verdict == "supports_cross_contig_transcript") & xc["query"].isin(B_TRANSCRIPTS)]
    for q in B_TRANSCRIPTS:
        r = ok_x[ok_x["query"] == q].iloc[0]
        ca, ba, _ = block_list(r.block_a)
        cb, bb, _ = block_list(r.block_b)
        rs = xc[(xc.evidence_type == "rnaseq_junction_spanning_reads") & (xc.block_b.str.split(":").str[0] == cb)
                & (xc.block_a.str.split(":").str[0] == ca)]
        T[q] = dict(query=q, word=QUERY_WORD[r.query_type], contig_a=ca, blocks_a=ba, contig_b=cb, blocks_b=bb,
                    rnaseq_spanning=int(rs.n_reads_total.iloc[0]) if len(rs) else None,
                    rnaseq_covering=int(rs.n_could_show_total.iloc[0]) if len(rs) else None,
                    evidence_id=r.evidence_id)
    assert T["GU338867.1"]["contig_a"] == c_up and T["GT892185.1"]["contig_a"] == c_part
    e = ests[(ests.accession == SINGLE_EST) & ests.primary.astype(bool)].iloc[0]
    assert e.contig == c_single
    est_ex, s0 = [], int(e.start)
    for a, b in gm.parse_ranges(e.introns):
        est_ex.append((s0, a - 1))
        s0 = b + 1
    est_ex.append((s0, int(e.end)))
    # the aligned block that joins the two fragments (S-024): the transcripts' block on the upstream contig
    join_blocks = sorted({tuple(b) for q in ("GU338867.1", "GT892870.1") for b in T[q]["blocks_a"]})
    assert len(join_blocks) == 1, join_blocks
    jb = join_blocks[0]
    calls = {}
    for c in (c_up, c_down, c_single):
        calls.update({(c,) + k: v for k, v in intron_calls(mie, c).items()})
    rows = []

    def add_model(model_id, unit, contig, p, style):
        for a, b in p["exons"]:
            rows.append(dict(panel="B", element="exon", model=model_id, unit_id=unit, contig=short(contig),
                             start_bp=a, end_bp=b, style=style, type_class=cls.get(unit, cls[DOWN_UNIT]).label))
    add_model(up[c_up]["model_id"], UP_UNIT, c_up, up[c_up], "supported")
    add_model(down[c_down]["model_id"], DOWN_UNIT, c_down, down[c_down], "supported")
    add_model(R2_PARTIAL, "", c_part, part[c_part], "supported")
    add_model(s1.model_selected, SINGLE_UNIT, c_single, single, "supported")
    for q, t in T.items():
        for c, bl in ((t["contig_a"], t["blocks_a"]), (t["contig_b"], t["blocks_b"])):
            for a, b in bl:
                rows.append(dict(panel="B", element=f"{t['word']} alignment block", model=q, contig=short(c),
                                 start_bp=a, end_bp=b, rnaseq_fragments_spanning_join=t["rnaseq_spanning"],
                                 rnaseq_fragments_covering=t["rnaseq_covering"]))
    for a, b in est_ex:
        rows.append(dict(panel="B", element="EST alignment block", model=SINGLE_EST, contig=short(c_single),
                         start_bp=a, end_bp=b))
    rows.append(dict(panel="B", element="aligned block joining the two fragments", contig=short(c_up),
                     start_bp=jb[0], end_bp=jb[1], block_length_bp=jb[1] - jb[0] + 1))
    # junctions above the selected models: their introns (pooled over all libraries; gene-model team's counts)
    arcs = {}
    for c, p in ((c_up, up[c_up]), (c_down, down[c_down]), (c_part, part[c_part]), (c_single, single)):
        pooled = pooled_by_intron(long, c)
        lo_, hi_ = min(a for a, _ in p["exons"]), max(b for _, b in p["exons"])
        js = set(gm.introns_of(p["exons"])) | {k for k, n in pooled.items() if n > 0 and k[0] >= lo_ and k[1] <= hi_
                                               and gm.library_max(jgw, libs, c, *k) >= 2}
        arcs[c] = []
        for a, b in sorted(js):
            n = pooled.get((a, b), 0)
            if (c, a, b) in calls:
                assert calls[(c, a, b)][0] == n, (c, a, b, n)
            arcs[c].append((a, b, n))
            rows.append(dict(panel="B", element="junction", contig=short(c), intron_start=a, intron_end=b,
                             pooled_unique_spliced_fragments=n))
    return dict(B=pd.DataFrame(rows), T=T, up=up[c_up], down=down[c_down], part=part[c_part], single=single,
                c_up=c_up, c_down=c_down, c_part=c_part, c_single=c_single, est=est_ex, jb=jb, arcs=arcs, cls=cls)


def draw_b(ax, d, *, width_mm, left_mm):
    """two rows on ONE bp scale (pseudo-bp windows); y in pt from the axes top (heads stand above it, in the band of
    the panel letter); returns the height needed below the axes top (pt)"""
    gm.bare_axes(ax)
    T = d["T"]
    pad = 40
    up, down, part, single = d["up"], d["down"], d["part"], d["single"]
    w_up = (min(a for a, _ in up["exons"]) - pad, max(b for _, b in up["exons"]) + pad)
    w_down = (min(a for a, _ in down["exons"]) - pad, max(b for _, b in down["exons"]) + pad)
    w_part = (min(a for a, _ in part["exons"] + T["GT892185.1"]["blocks_a"]) - pad,
              max(b for _, b in part["exons"] + T["GT892185.1"]["blocks_a"]) + pad)
    w_single = (min(a for a, _ in single["exons"] + d["est"]) - pad, max(b for _, b in single["exons"] + d["est"]) + pad)
    sum_bp = (w_up[1] - w_up[0]) + 2 * (w_down[1] - w_down[0]) + (w_part[1] - w_part[0])
    gap_in_mm, col_mid_mm = 15.0, 24.0
    avail = width_mm - 2 * gap_in_mm - col_mid_mm
    bp_mm = sum_bp / avail                                  # ONE scale for the whole panel
    g_in, g_mid = gap_in_mm * bp_mm, col_mid_mm * bp_mm
    segs = gm.Segments([gm.Seg("up", *w_up), gm.Seg("down1", *w_down, flip=True),
                        gm.Seg("part", *w_part, flip=True), gm.Seg("down2", *w_down, flip=True)],
                       [g_in, g_mid, g_in])
    s2 = gm.Segments([gm.Seg("single", *w_single, flip=(single["strand"] == "-"))], [])
    ax.set_xlim(0, segs.total)
    xpp = 1 / gm.pt_per_x(ax, width_mm * MM)
    xspan = segs.total
    left = -(left_mm - PAGE_L) * MM * xpp                   # x of the page's label column, in data units
    tr = gm.ytr(ax)
    X = lambda k: (lambda bp: segs.x(k, bp))
    cname = short
    # heads: gene model and contig, two lines, on one baseline (they stand in the band of the panel letter)
    head_top = 2 * gm.TEXT_H + 1.0
    for k, lines in (("up", f"{UP_UNIT},\n{cname(d['c_up'])}"),
                     ("down1", f"{DOWN_UNIT} ({fs.gene('Tsol15')}),\n{cname(d['c_down'])}"),
                     ("part", f"No gene model,\n{cname(d['c_part'])}"),
                     ("down2", f"{DOWN_UNIT},\n{cname(d['c_down'])}")):
        gm.text_pt(ax, segs.span(k)[0], head_top, lines, ha="left", va="top", bold=True)
    keymap = [("up", d["c_up"], up), ("down1", d["c_down"], down), ("part", d["c_part"], part),
              ("down2", d["c_down"], down)]
    all_js = []
    for k, c, p in keymap:
        js = []
        for a, b, n in d["arcs"][c]:
            x0, x1 = sorted((float(segs.x(k, a)), float(segs.x(k, b + 1))))
            js.append(gm.Junction(x0, x1, n))
        gm.layout_junctions(js, xpp)
        all_js.append(js)
    top = max([gm.row_top(js) for js in all_js] + [0.0])
    arc_base = head_top - 2 * gm.TEXT_H - 2.0 - top
    y_model = arc_base - gm.BASE_DY - gm.EXON_H / 2
    for (k, c, p), js in zip(keymap, all_js):
        gm.draw_junctions(ax, js, y_model + gm.EXON_H / 2)
        gm.model(ax, X(k), p["exons"], p["cds"], y_model, style="supported", cls=d["cls"][DOWN_UNIT],
                 direction=1, xspan=xspan)                  # every window reads 5' -> 3' left to right

    def transcript(q, ka, kb, y_):
        t = T[q]
        xa = sorted(tuple(sorted((float(segs.x(ka, a)), float(segs.x(ka, b + 1))))) for a, b in t["blocks_a"])
        xb = sorted(tuple(sorted((float(segs.x(kb, a)), float(segs.x(kb, b + 1))))) for a, b in t["blocks_b"])
        for blocks in (xa, xb):
            for p0, p1 in blocks:
                gm.box(ax, p0, p1, y_, gm.EXON_H / 2, style="ink")
            for (p0, p1), (q0, q1) in zip(blocks[:-1], blocks[1:]):
                gm.hline(ax, p1, q0, y_, lw=fs.LW_HAIR)
        gm.connector(ax, xa[-1][1], xb[0][0], y_)

    def tlabel(q):
        t = T[q]
        nm = TRANSCRIPT_NAME.get(q)
        return f"{t['word']} {q}" + (f" ({fs.gene(nm)})" if nm else "")

    # the bracket over the aligned block that joins the two fragments (S-024), label to its right
    xb0, xb1 = float(segs.x("up", d["jb"][0])), float(segs.x("up", d["jb"][1] + 1))
    yb = y_model - gm.EXON_H / 2 - 4.5 - gm.TEXT_H / 2
    ax.plot([xb0, xb0, xb1, xb1], [yb - 2.5, yb, yb, yb - 2.5], transform=tr, color=fs.INK, linewidth=fs.LW_HAIR,
            zorder=3)
    gm.text_pt(ax, xb1 + 2.0 * xpp, yb, "probable fragments of the same gene", ha="left", va="center")
    # 'no RNA-seq read spans the join' on the same line: left of the bracket (pair 1), at the start of pair 2
    for ka, qs in (("up", ("GU338867.1", "GT892870.1")), ("part", ("GT892185.1",))):
        if all(T[q_]["rnaseq_spanning"] == 0 for q_ in qs):
            if ka == "up":
                gm.text_pt(ax, xb0 - 2.0 * xpp, yb, "no spanning RNA-seq read", ha="right", va="center",
                           secondary=True)
            else:
                gm.text_pt(ax, segs.span(ka)[0], yb, "no spanning RNA-seq read", ha="left", va="center",
                           secondary=True)
    y = yb - gm.TEXT_H / 2 - 4.0
    rows_up = []
    for q in ("GU338867.1", "GT892870.1"):
        transcript(q, "up", "down1", y)
        gm.text_pt(ax, left, y, tlabel(q), ha="left", va="center")
        rows_up.append(y)
        y -= gm.TEXT_H + 1.5
    q = "GT892185.1"
    transcript(q, "part", "down2", rows_up[0])
    gm.text_pt(ax, segs.span("part")[0] - 2.0 * xpp, rows_up[0], tlabel(q), ha="right", va="center")
    # row 2: the single-domain model (label column holds the model and the transcript)
    y_end1 = rows_up[-1] - gm.EXON_H / 4 - 1.0
    xs2 = lambda bp: s2.x("single", bp)
    js = [gm.Junction(*sorted((float(xs2(a)), float(xs2(b + 1)))), n) for a, b, n in d["arcs"][d["c_single"]]]
    gm.layout_junctions(js, xpp)
    ym2 = y_end1 - 3.0 - gm.row_top(js) - gm.BASE_DY - gm.EXON_H / 2
    gm.draw_junctions(ax, js, ym2 + gm.EXON_H / 2)
    gm.model(ax, xs2, single["exons"], single["cds"], ym2, style="supported", cls=d["cls"][SINGLE_UNIT],
             direction=1, xspan=xspan)
    gm.text_pt(ax, left, ym2 - 2.0, f"{SINGLE_UNIT},\n{cname(d['c_single'])}", ha="left", va="bottom", bold=True)
    ye = ym2 - gm.EXON_H / 2 - 5.5
    pts = sorted(tuple(sorted((float(xs2(a)), float(xs2(b + 1))))) for a, b in d["est"])
    for p0, p1 in pts:
        gm.box(ax, p0, p1, ye, gm.EXON_H / 2, style="ink")
    for (p0, p1), (q0, q1) in zip(pts[:-1], pts[1:]):
        gm.hline(ax, p1, q0, ye, lw=fs.LW_HAIR)
    gm.text_pt(ax, left, ye, f"EST {SINGLE_EST}", ha="left", va="center")
    d["bp_per_mm"] = bp_mm
    d["row2"] = dict(x_end=s2.total, y_top=y_end1, y_model=ym2, y_est=ye)
    d["xpp"] = xpp
    return -(ye - gm.EXON_H / 4 - 1.0)


def key_b(ax, d, x0, y_top):
    """the key of panel B in the free space right of its second row: type colour, transcripts, ONE scale bar"""
    tr = gm.ytr(ax)
    xpp = d["xpp"]
    sw = 4.0 * MM * xpp
    c = d["cls"][DOWN_UNIT]
    lab = f"divergent,\nnearest {fs.names.key_label('45w')}"     # one colour for 45W and Tso31 (asserted)
    ent = [("sup", f"selected model, {lab}"), ("ink", "transcript alignment (mRNA, EST)"),
           ("con", "one transcript on two contigs")]
    dy = 3.35 * MM
    y = y_top
    for i, (kind, txt) in enumerate(ent):
        nl = txt.count("\n") + 1
        y -= dy * nl / 2
        if kind == "sup":
            fs.family_cell(ax, x0, y - gm.EXON_H / 2, sw, gm.EXON_H, c, transform=tr, zorder=3)
        elif kind == "ink":
            gm.box(ax, x0, x0 + sw * 0.45, y, gm.EXON_H / 2, style="ink")
            gm.hline(ax, x0 + sw * 0.45, x0 + sw * 0.7, y, lw=fs.LW_HAIR)
            gm.box(ax, x0 + sw * 0.7, x0 + sw, y, gm.EXON_H / 2, style="ink")
        else:
            gm.connector(ax, x0, x0 + sw, y)
        gm.text_pt(ax, x0 + sw + 1.5 * MM * xpp, y, txt, ha="left", va="center")
        y -= dy * nl / 2
    sb = 200
    fs.declare_number(sb, source="scale-bar length (bp)")
    y -= dy / 2
    ax.plot([x0, x0 + sb], [y, y], transform=tr, color=fs.INK, linewidth=fs.LW_DATA, solid_capstyle="butt",
            zorder=3, clip_on=False)
    gm.text_pt(ax, x0 + sb + 1.5 * MM * xpp, y, f"{fs.num(sb)} bp", ha="left", va="center")
    return y - dy / 2


# ================================================================================================ panel C
def data_c(r2, fmt, mem, keyn, ts21):
    t = r2[r2.family_class != "family_associated_noFnIII"].copy()
    nt = fmt.copy()
    nt["unit_id"] = np.where(nt.row_type == "gene", nt.gene_id, nt.module10_loci)
    t = t.merge(nt[["unit_id", "named_type"]], on="unit_id", how="left")

    def grp(r):
        if r.row_type != "gene":
            return "loci"
        return {"OAF_member": "OAF_only", "OAF_oncA_mixed": "mixed", "oncA_like": "oncA_only"}[r.family_class]
    t["row_group"] = t.apply(grp, axis=1)
    # frozen membership (freeze 2): the counts and the fragment flags are asserted, never assumed
    fm = mem[mem.tag == "tsol_wbps"]
    assert set(fm.freeze_id) == {figio.current_freeze()["id"]}, set(fm.freeze_id)
    n_frozen = fm.count_class.value_counts()
    n_rows = t.row_group.value_counts()
    for g, c in (("OAF_only", "OAF_only"), ("mixed", "OAF_oncA_mixed"), ("oncA_only", "oncA_like_only")):
        assert n_rows[g] == n_frozen[c], (g, n_rows[g], n_frozen[c])
    for g, c in (("OAF_only", "OAF_member"), ("mixed", "OAF_oncA_mixed"), ("oncA_only", "oncA_like")):
        assert set(t[t.row_group == g].gene_id) == set(fm[fm.family_class == c].gene_id), g
    # HANDOVER: freeze-2 fragment flags -- the outline is the frozen annotation; equal to the gene-model table
    ff = fm.set_index("gene_id").fragment_flag
    genes = t[t.row_type == "gene"]
    bad = genes[genes.gene_id.map(ff) != genes.fragment_flag]
    assert bad.empty, bad[["gene_id", "fragment_flag"]]
    kn = dict(zip(keyn.name, keyn.value))
    oaf = t[t.row_group.isin(["OAF_only", "mixed"])]
    n_oaf = len(oaf)
    assert n_oaf == int(kn["n_OAF_annotated_gene_models"]) == int(fm.in_OAF.astype(str).eq("True").sum())
    f_oaf = oaf.fragment_flag.value_counts()
    assert f_oaf.get("proven_by_transcript", 0) == int(kn["n_OAF_annotated_gene_models_with_fragment_flag_proven"])
    assert f_oaf.get("probable", 0) == int(kn["n_OAF_annotated_gene_models_with_fragment_flag_probable"])
    # HANDOVER: model-evidence composition -- fill = the evidence class of the model on its contig
    # (r2_within_contig_class, the five classes of the wording rules); the fragment override is the outline
    t["display_level"] = t.r2_within_contig_class.map(lambda v: S.level("MODEL_EVIDENCE", v).key)
    t["display_class"] = t.r2_within_contig_class.map(lambda v: S.level("MODEL_EVIDENCE", v).label)
    t["class_order"] = t.r2_within_contig_class.map(lambda v: S.level("MODEL_EVIDENCE", v).order)
    over = t[t.r2_evidence_class != t.r2_within_contig_class]
    assert set(over.r2_evidence_class) <= {"fragment_of_gene_split_across_contigs"}, set(over.r2_evidence_class)
    t["fragment_outline"] = t.fragment_flag.isin(FRAGMENT_OUTLINE)
    t["joined_by_transcript"] = t.fragment_flag.eq("proven_by_transcript")
    t["contig_edge"] = t.contig_edge_truncated.astype(str).str.lower().eq("true")
    # the same values as the gene-model table (ts_gene_models): evidence and fragment columns, row by row
    disagree = []
    if ts21 is not None:
        tt = ts21.set_index("gene")
        for r in t.itertuples():
            key = r.gene_id if r.row_type == "gene" else str(r.unit_id).replace("tsol_wbps:", "")
            if key not in tt.index:
                continue
            row = tt.loc[key]
            row = row.iloc[0] if isinstance(row, pd.DataFrame) else row
            if row.evidence != r.display_class:
                disagree.append((r.unit_id, "evidence", row.evidence, r.display_class))
            if (row.fragment.startswith("probable fragment")) != bool(r.fragment_outline):
                disagree.append((r.unit_id, "fragment", row.fragment, r.fragment_flag))
    t["type_order"] = t.named_type.map(lambda v: TYPE_ORDER.get(v, 7))
    gsize = t.groupby("gene_group_id").unit_id.transform("size")
    t["group_key"] = np.where(gsize > 1, t.gene_group_id, t.unit_id)
    lab = []
    for r in t.itertuples():
        lab.append(TILE_NAMES.get(r.unit_id) or (TILE_NAMES.get(r.gene_group_id) if gsize[r.Index] > 1 else "") or "")
    t["name"] = lab
    first = t.groupby("group_key").unit_id.transform("first")
    t["named"] = t.name.ne("")
    t["name_shown"] = t.named & (t.unit_id == first)
    t = t.sort_values(["row_group", "named", "type_order", "class_order", "group_key", "unit_id"],
                      ascending=[True, False, True, True, True, True])
    # named genes first in the order of TILE_NAMES
    name_rank = {v: i for i, v in enumerate(TILE_NAMES.values())}
    t["name_rank"] = t.name.map(lambda v: name_rank.get(v, 99))
    t = t.sort_values(["row_group", "name_rank", "type_order", "class_order", "group_key", "unit_id"])
    t["n_row"] = t.groupby("row_group").unit_id.transform("size")
    t["n_class_tiles"] = t.groupby("display_level").unit_id.transform("size")
    oaf = t[t.row_group.isin(["OAF_only", "mixed"])]
    # HANDOVER (S-025): the canonical composition of the 42 OAF models is the round-2 evidence class, in which a
    # fragment of a gene split across contigs is its own class (keys oaf_models_evidence_class_r2__<class>): the
    # count column 'OAF models' counts every model once -- fragments under the outline, the others under their fill
    frag = oaf.r2_evidence_class.eq("fragment_of_gene_split_across_contigs")
    n42 = oaf[~frag].display_level.value_counts()
    canon = oaf.r2_evidence_class.value_counts()
    for cls, n in canon.items():
        k = int(float(fs.numbers.value(f"oaf_models_evidence_class_r2__{cls}")))
        assert int(n) == k, (cls, int(n), k)
    assert int(n42.sum()) + int(frag.sum()) == n_oaf, (int(n42.sum()), int(frag.sum()), n_oaf)
    assert int(frag.sum()) == int(oaf.fragment_flag.isin(FRAGMENT_OUTLINE).sum()), "fragment class vs outline"
    t["n_class_oaf_models"] = t.display_level.map(lambda k: int(n42.get(k, 0)))
    t["n_OAF_annotated_gene_models"] = n_oaf
    t["n_fragment_outline_tiles"] = int(t.fragment_outline.sum())
    t["n_fragment_outline_oaf_models"] = int(oaf.fragment_outline.sum())
    t["n_joined_by_transcript_tiles"] = int(t.joined_by_transcript.sum())
    t["n_contig_edge_tiles"] = int(t.contig_edge.sum())
    t["panel"], t["element"] = "C", "tile"
    return t, disagree


TILE_W, TILE_H_MM, PITCH, PITCH_NAMED = 2.4, 3.2, 3.0, 5.1      # mm; named tiles at the 45-degree minimum pitch
OUTLINE_PT = 0.9                                             # pt between a tile and its fragment outline


def tile(ax, x0, yc, r_level, *, outline=False):
    """one tile (x0 in mm, yc in pt from the top): fill = evidence class, ink outline = probable fragment"""
    tr = gm.ytr(ax)
    h = TILE_H_MM * MM
    ax.add_patch(Rectangle((x0, yc - h / 2), TILE_W, h, **r_level.patch_kw(), transform=tr, zorder=3))
    if outline:
        o = OUTLINE_PT
        ax.add_patch(Rectangle((x0 - o / MM, yc - h / 2 - o), TILE_W + 2 * o / MM, h + 2 * o, facecolor="none",
                               edgecolor=fs.INK, linewidth=fs.LW_DATA, transform=tr, zorder=4))


def draw_c(ax, t, *, width_mm, left_mm):
    """tiles in rows; x in mm from the axes' left edge; y in pt from the axes top (names of the first row stand
    above it); returns (height pt, rise of the first row's names pt, row y, row end x)"""
    gm.bare_axes(ax)
    ax.set_xlim(0, width_mm)
    tr = gm.ytr(ax)
    left = -(left_mm - PAGE_L)
    h = TILE_H_MM * MM
    rise = max(gm.text_width_pt(n) for n in TILE_NAMES.values()) * math.sqrt(0.5) + 4.0
    y = 0.0
    pos, rows_y, row_end = {}, {}, {}
    names = []
    first = True
    for g, title in ROWS_C:
        tt = t[t.row_group == g]
        if tt.name_shown.any() and not first:
            y -= rise
        yc = y - h / 2 - 1.0
        x = 0.0
        prev = None
        for r in tt.itertuples():
            if prev is not None:
                x += PITCH_NAMED if (prev.name_shown and not _pair_next(tt, prev)) else PITCH
            pos[r.unit_id] = x
            if r.name_shown:
                names.append((x, yc + h / 2 + 1.5, r.name))
            prev = r
        row_end[g] = x + TILE_W
        for r in tt.itertuples():
            x0 = pos[r.unit_id]
            tile(ax, x0, yc, S.level("MODEL_EVIDENCE", r.r2_within_contig_class), outline=bool(r.fragment_outline))
            if r.joined_by_transcript:
                marker(ax, x0 + TILE_W / 2, yc, "o", filled=False, size=fs.MS_DENSE)
            if r.contig_edge:
                marker(ax, x0 + TILE_W / 2, yc - h / 2 - 3.3, "^", size=fs.MS_DENSE)
        gm.text_pt(ax, left, yc, f"{title}{fs.n_label(int(tt.n_row.iloc[0]))}", ha="left", va="center")
        rows_y[g] = yc
        y = yc - max(h / 2 + (6.5 if tt.contig_edge.any() else 2.5), 2 * gm.TEXT_H + 2.0 - h / 2 - 1.0)
        first = False
    for x0, y0, nm in names:
        ax.text(x0, y0, fs.gene(nm), transform=tr, rotation=45, rotation_mode="anchor", ha="left",
                va="baseline", zorder=5)
    first_names = [x0 + gm.text_width_pt(nm) * math.sqrt(0.5) / MM for x0, y0, nm in names
                   if abs(y0 - (rows_y["OAF_only"] + h / 2 + 1.5)) < 1e-6]
    return -y, rise, rows_y, row_end, max(first_names) + 6.0


def _pair_next(tt, r):
    """True when the next tile belongs to the same named group (a joined pair stays at the regular pitch)"""
    sub = tt[tt.group_key == r.group_key]
    return len(sub) > 1 and r.unit_id != sub.unit_id.iloc[-1]


def key_c(ax, t, x0, y_top, width):
    """hand-set key of panel C in the free space right of its short rows: a block of the evidence classes with two
    count columns (tiles; of the 42 gene models with OAF units) and a block of the marks"""
    n42 = int(t.n_OAF_annotated_gene_models.iloc[0])
    tr = gm.ytr(ax)
    dy = 3.2 * MM
    lv = [(k, v) for k, v in S.MODEL_EVIDENCE.items() if (t.display_level == k).any()]
    name_w = max(gm.text_width_pt(v.label) for _, v in lv) / MM
    xn = x0 + TILE_W + 1.6
    c1 = xn + name_w + 2.0 + gm.text_width_pt("38") / MM          # right edge of the tile counts
    c2 = c1 + 2.5 + gm.text_width_pt(f"{n42}/{n42}") / MM        # right edge of the 42-model counts
    y = y_top - gm.TEXT_H / 2
    # two count columns with two-line heads on one baseline: 'all tiles' and 'OAF models' (of the 42)
    gm.text_pt(ax, c2, y + gm.TEXT_H / 2, "OAF\nmodels", ha="right", va="center", secondary=True)
    gm.text_pt(ax, c1, y + gm.TEXT_H / 2, "all\ntiles", ha="right", va="center", secondary=True)
    for k, v in lv:
        y -= dy
        sub = t[t.display_level == k]
        tile(ax, x0, y, v)
        gm.text_pt(ax, xn, y, v.label, ha="left", va="center")
        gm.text_pt(ax, c1, y, fs.num(len(sub)), ha="right", va="center")
        gm.text_pt(ax, c2, y, fs.frac(int(sub.n_class_oaf_models.iloc[0]), n42), ha="right", va="center")
    return y - dy / 2


def key_marks(ax, t, x0, y_top):
    """the marks of panel C on one line under its last row (QA editor: not among the names over the first row)"""
    n42 = int(t.n_OAF_annotated_gene_models.iloc[0])
    tr = gm.ytr(ax)
    dy = 3.2 * MM
    lines = [[("outline", f"probable fragment of the same gene ({fs.num(int(t.fragment_outline.sum()))}; "
                          f"{fs.frac(int(t.n_fragment_outline_oaf_models.iloc[0]), n42)})"),
              ("dot", f"parts joined by a transcript ({fs.num(int(t.joined_by_transcript.sum()))})"),
              ("tri", f"model ends at a contig edge ({fs.num(int(t.contig_edge.sum()))})")]]
    y = y_top - dy / 2
    for line in lines:
        x = x0
        for kind, txt in line:
            if kind == "outline":
                ax.add_patch(Rectangle((x - OUTLINE_PT / MM, y - TILE_H_MM * MM / 2 - OUTLINE_PT),
                                       TILE_W + 2 * OUTLINE_PT / MM, TILE_H_MM * MM + 2 * OUTLINE_PT,
                                       facecolor="none", edgecolor=fs.INK, linewidth=fs.LW_DATA, transform=tr,
                                       zorder=4, clip_on=False))
            elif kind == "dot":
                marker(ax, x + TILE_W / 2, y, "o", filled=False, size=fs.MS_DENSE)
            else:
                marker(ax, x + TILE_W / 2, y, "^", size=fs.MS_DENSE)
            gm.text_pt(ax, x + TILE_W + 1.6, y, txt, ha="left", va="center")
            x += TILE_W + 1.6 + gm.text_width_pt(txt) / MM + 5.0
        y -= dy
    return y + dy / 2


def key_a(ax, x0, y_top, xpp_mm):
    """key of panel A (hand-set, right of the inset): model fills, arcs, brackets, the inset's counts"""
    tr = gm.ytr(ax)
    ent = [("sup", f"selected model, {S.family_of('18k').key_label}"), ("riv", "other model"),
           ("arc", "junction, spliced fragments"), ("zero", "junction, no spliced read")]
    sw = 4.0 * xpp_mm
    dy = 3.35 * MM
    for i, (kind, txt) in enumerate(ent):
        y = y_top - dy / 2 - i * dy
        if kind == "sup":
            fs.family_cell(ax, x0, y - gm.EXON_H / 2, sw, gm.EXON_H, "18k", transform=tr, zorder=3)
        elif kind == "riv":
            gm.box(ax, x0, x0 + sw, y, gm.EXON_H, style="rival")
        elif kind == "arc":
            j = gm.Junction(x0, x0 + sw, 1)
            j.height = gm.ARC_LEVELS_PT[0] * 0.8
            gm.draw_junctions(ax, [j], y - 4.0, label=False)
        else:
            j = gm.Junction(x0, x0 + sw, 0)
            j.height = gm.ZERO_PT
            gm.draw_junctions(ax, [j], y - 2.5, label=False)
        gm.text_pt(ax, x0 + sw + 1.5 * xpp_mm, y, txt, ha="left", va="center")
    y = y_top - dy / 2 - len(ent) * dy
    return y + dy / 2                                 # 'inset: all libraries pooled' is in the legend


# ================================================================================================== main
def table_tsv(stem):
    """a rendered table (final first, then draft) - read only to assert that the figure shows its values"""
    for dd in (figio.REPO / "tables", figio.REPO / "tables" / "draft"):
        p = dd / f"{stem}.tsv"
        if p.exists():
            return pd.read_csv(p, sep="\t", dtype=str)
    return None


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
    ts21 = table_tsv("TableS21")          # ts_gene_models (WP-TABLES): same values asserted / disagreements reported

    da = data_a(cur_gff, wbps_gff, sam, xwalk, jgw, libs, mie, sel,
                ts21 if ts21 is not None else pd.DataFrame(columns=["gene", "introns"]))
    contigs_b = ["pathogen_TSM_contig_02710", "pathogen_TSM_contig_01079", "pathogen_TSM_contig_08084",
                 sel[sel.unit_id == SINGLE_UNIT].contig.iloc[0]]
    long_b, _ = gm.stage_junction_counts(jgw, libs, contigs_b)
    db = data_b(jm, xc, dec, ests, sel, r2, fmt, long_b, mie, jgw, libs)
    dc, disagree = data_c(r2, fmt, mem, keyn, ts21)
    for x in disagree:
        print(f"DISAGREE ts_gene_models vs {FIG}: {x}", file=sys.stderr)

    fig, _ = fs.figure(fs.W2, HEIGHT_MM, rows=0)
    fig.set_layout_engine("none")
    BAND = 5.0                                     # mm above a panel's axes for its letter (12 pt, 4 pt above)
    # ---- A: tracks 35-125 mm, label column at the left, scores at the right
    a_left, a_w = 35.0, 90.0
    right_col = a_left + a_w + 2.5
    da["left_mm"] = a_left
    ax_a = fig.add_axes([0.1, 0.5, 0.5, 0.3])
    top = BAND + 0.5
    place(ax_a, a_left, top, a_w, 50)
    hA = draw_a(ax_a, da, width_mm=a_w, right_mm=right_col) / MM
    place(ax_a, a_left, top, a_w, hA)
    gm.text_pt(ax_a, 0, 4.0, f"{fs.gene('TSOL18')}, {short(da['contig'])}", x_data=False, ha="left", va="bottom",
               bold=True)
    top += hA + 4.6                                # tick labels
    # ---- inset of A (same width as the tracks), joined by two connectors; key of A at its right
    ax_i = fig.add_axes([0.1, 0.1, 0.3, 0.1])
    i_top = top + 2.5
    i_left = 42.0
    i_w = a_left + a_w - i_left
    da["left_mm"] = i_left
    place(ax_i, i_left, i_top, i_w, 20)
    hI = draw_inset(ax_i, da, width_mm=i_w) / MM
    place(ax_i, i_left, i_top, i_w, hI)
    fs.subpanel(ax_i, of=ax_a)
    for xa_, xi_ in ((da["ilo"], 0.0), (da["ihi"], 1.0)):
        cp = ConnectionPatch(xyA=(xa_, -4.6 / hA), coordsA=ax_a.get_xaxis_transform(), xyB=(xi_, 1),
                             coordsB="axes fraction",
                             axesA=ax_a, axesB=ax_i, color=fs.N500, linewidth=fs.LW_HAIR, zorder=0)
        fig.add_artist(cp)
    ax_k = fig.add_axes([0.1, 0.1, 0.1, 0.1])
    place(ax_k, right_col, i_top, PAGE_R - right_col, hI)
    gm.bare_axes(ax_k)
    ax_k.set_xlim(0, PAGE_R - right_col)
    fs.subpanel(ax_k, of=ax_a)
    key_a(ax_k, 0.0, 0.0, 1.0)
    top = i_top + hI + 1.5 + GUTTER_MM                 # light pass: a clear band of white between panels
    # ---- B (heads stand in the band of the letter)
    b_left = 32.0
    b_w = PAGE_R - b_left
    ax_b = fig.add_axes([0.1, 0.1, 0.5, 0.1])
    top += BAND + 2 * gm.TEXT_H / MM - 4.0
    place(ax_b, b_left, top, b_w, 40)
    hB = draw_b(ax_b, db, width_mm=b_w, left_mm=b_left) / MM
    r2b = db["row2"]
    key_b(ax_b, db, r2b["x_end"] + 10.0 * MM * db["xpp"], r2b["y_top"] - 1.0)
    place(ax_b, b_left, top, b_w, hB)
    top += hB + 1.5 + GUTTER_MM + 3.0                  # C's names rise into the band above it
    # ---- C (the first row's names stand above the axes)
    c_left = 28.0
    c_w = PAGE_R - c_left
    ax_c = fig.add_axes([0.1, 0.1, 0.5, 0.1])
    place(ax_c, c_left, top + 20, c_w, 30)
    hC, rise, rows_c, row_end, names_end = draw_c(ax_c, dc, width_mm=c_w, left_mm=c_left)
    top += max(BAND, rise / MM + 1.0)
    kx = max(row_end["mixed"], row_end["oncA_only"]) + 8.0
    key_c(ax_c, dc, kx, rows_c["mixed"] + TILE_H_MM * MM / 2 + 1.0, c_w - kx)
    y_marks = rows_c["loci"] - TILE_H_MM * MM / 2 - 6.5 - 1.0
    y_end = key_marks(ax_c, dc, -(c_left - PAGE_L), y_marks)
    hC = max(hC, -(y_end - 3.2 * MM / 2))
    place(ax_c, c_left, top, c_w, hC / MM)
    top += hC / MM
    print(f"layout: A {hA:.1f} mm, inset {hI:.1f} mm, B {hB:.1f} mm, C {hC / MM:.1f} mm; content ends at "
          f"{top:.1f} mm of {HEIGHT_MM}", file=sys.stderr)
    fs.panel_letters([ax_a, ax_b, ax_c])

    plotted = [da["A"], da["exons"], da["scores"], da["introns"], da["inset"], da["marks"], da["nlib"], db["B"],
               dc[["panel", "element", "row_group", "unit_id", "gene_id", "locus_ids", "named_type",
                   "r2_within_contig_class", "r2_evidence_class", "display_class", "fragment_flag",
                   "fragment_outline", "joined_by_transcript", "contig_edge", "gene_group_id", "name", "n_row",
                   "n_class_tiles", "n_class_oaf_models", "n_OAF_annotated_gene_models", "n_fragment_outline_tiles",
                   "n_fragment_outline_oaf_models", "n_joined_by_transcript_tiles", "n_contig_edge_tiles"]]]
    data = pd.concat(plotted, ignore_index=True)
    data.insert(0, "figure", FIG)
    if os.environ.get("FIG_PREVIEW"):
        fig.savefig(os.environ["FIG_PREVIEW"], dpi=200)
    fs.save(fig, FIG, data=data, outdir=out, colour_scale="FAMILY")
    figio.report(FIG)


if __name__ == "__main__":
    figio.main_guard(main, FIG)
