#!/usr/bin/env python3
"""`s_contigs`: contigs carrying TSOL16 (A) and Tso31 with the TSO45 genes (B) in the four T. solium
assemblies (132 x 85 mm, FAMILY). Assembled loci, not copy numbers.

One row per assembly in registry order (registry display names). The contig that carries the locus with the
rule-based named type (16K; Tso31) in the membership table is drawn as an ink line with its ends marked and its length at
the right, turned so that the named locus is on the forward strand and placed so that it starts at 0 (kb). Every family
locus on the contig is an arrow in its FAMILY colour (one key entry per colour: '45W/Tso31 type'); loci without a
rule-based named type take the tint of their nearest type where that type applies to Taenia ('divergent, nearest type
Tso31'); loci that are not canonical small antigens are hatched. Arrows are at least 1.5 mm long. Loci of the four
assemblies that share an orthogroup stand in one column and are named once, above the WBPS19 row (teal loci of
the two types are told apart by these names).

Run from workflow/18_figures:  FIG_DRAFT=1 nice -n 10 python -B figS_contigs.py
"""
import re
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent          # workflow/18_figures (no machine path)
sys.path.insert(0, str(HERE))

import numpy as np                              # noqa: E402
import pandas as pd                             # noqa: E402
from matplotlib.lines import Line2D             # noqa: E402
from matplotlib.patches import Polygon, Rectangle   # noqa: E402

import figio                                    # noqa: E402
import figstyle as fs                           # noqa: E402
from figstyle import geometry as G              # noqa: E402

FIG_KEY = "s_contigs"
FIG_ID = figio.product_id(FIG_KEY)
FIG = FIG_ID
SCALE = "FAMILY"
MM_PT = 72 / 25.4
TSOL = list(fs.ASSEMBLY)
# panels: the rule-based named type that defines the contig, the gene the x axis starts at, the head (genes italic)
PANELS = (("16K", "TSOL16", r"$\mathbfit{TSOL16}$"),
          ("Tso31_d2", "Tso31", r"$\mathbfit{Tso31}$ and $\mathbfit{TSO45}$"))
ARROW_H_MM, HEAD_MM, MIN_LEN_MM = 2.6, 1.0, 1.5
END_MARK = dict(marker="|", markersize=2 * fs.MS, markeredgewidth=fs.LW_DATA, color=fs.INK)
HATCH = "////"


def short_contig(c):
    return str(c).replace("pathogen_TSM_", "")


def family_key(call, nearest):
    """rule-based named type, else the tint of the nearest type (where the type applies to Taenia), else OAF unnamed"""
    if isinstance(call, str) and call not in ("", "divergent_unnamed"):
        return fs.family_of(call).key
    if isinstance(nearest, str) and nearest:
        base = fs.family_of(nearest).key
        if base in ("18k", "16k", "45w", "tso31"):       # Taenia types (genus rule)
            return f"divergent_{base}"
    return fs.family_of("divergent_unnamed").key


def display_name(member_name):
    """the name of a column of loci: the member table's corrected name of the WBPS19 gene; parenthesised
    qualifiers and locus IDs are dropped (they are in the supplementary table). Loci without a WBPS19 member stay
    unnamed (a teal one is named by its type in the figure)."""
    if isinstance(member_name, str) and member_name.strip() and member_name.strip() != "unnamed":
        return re.split(r" \(| locus| two-FnIII", member_name.strip())[0].strip()
    return ""


# ============================================================================================ inputs
def load_inputs():
    return dict(loci=figio.load("family_loci_membership"), tracks=figio.load("locus_map_tracks"),
                copies=figio.load("type18_16_copies"), members=figio.load("family_member_table"))


def data(d):
    loci, tracks, copies, members = d["loci"], d["tracks"], d["copies"], d["members"]
    mem = loci[loci.tag.isin(TSOL) & loci.in_union.astype(str).eq("True")]
    og_of = dict(zip(tracks.locus, tracks.orthogroup))
    mname = {}
    for r in members[members.row_type == "gene"].itertuples():
        for lid in str(r.module10_loci).split(";"):
            mname[lid] = r.corrected_name
    cp = copies[copies.assembly_tag.isin(TSOL)].set_index(["assembly_tag", "type"])
    for tag in TSOL:
        if int(cp.loc[(tag, "16K"), "n_genome_loci"]) != 1:
            raise ValueError(f"{tag}: {cp.loc[(tag, '16K'), 'n_genome_loci']} assembled 16K loci (one expected)")
    rows = []
    for p, (call, gname, _) in enumerate(PANELS):
        for tag in TSOL:
            hit = mem[(mem.tag == tag) & (mem.named_type_call.astype(str) == call)]
            if len(hit) != 1:
                raise ValueError(f"{tag}: {len(hit)} loci with named type {call} (one expected)")
            h = hit.iloc[0]
            clen = int(h.contig_len)
            flip = h.strand == "-"

            def X(x, flip=flip, h=h, clen=clen):
                return ((clen - x + 1) - (clen - int(h.end) + 1)) / 1e3 if flip else (x - int(h.start)) / 1e3
            panel = "AB"[p]
            x0, x1 = sorted((X(1), X(clen)))
            rows.append(dict(panel=panel, kind="contig", assembly_tag=tag, assembly=fs.ASSEMBLY[tag].label,
                             contig=short_contig(h.contig), contig_length_bp=clen, x_start_kb=x0, x_end_kb=x1,
                             drawn_reversed=flip, named_locus_gene=gname))
            for r in mem[(mem.tag == tag) & (mem.contig == h.contig)].itertuples():
                fk = family_key(r.named_type_call, r.nearest_named_type)
                a, b = sorted((X(int(r.start)), X(int(r.end))))
                canon = str(r.canonical_small_antigen) == "True"
                rows.append(dict(panel=panel, kind="locus", assembly_tag=tag, assembly=fs.ASSEMBLY[tag].label,
                                 contig=short_contig(r.contig), locus=r.locus, start=int(r.start), end=int(r.end),
                                 strand=r.strand, forward=(r.strand == "+") != flip, x_start_kb=a, x_end_kb=b,
                                 named_type_call=r.named_type_call, nearest_named_type=r.nearest_named_type,
                                 family=fs.family_of(fk).label, family_key=fk, canonical_small_antigen=canon,
                                 completeness=r.completeness, contig_edge=str(r.contig_edge) == "True",
                                 orthogroup=og_of.get(r.locus, ""),
                                 name=display_name(mname.get(r.locus))))
    return pd.DataFrame(rows)


# ============================================================================================ drawing
def per_mm(ax):
    w_mm = fs.axes_size_mm(ax)[0]
    lo, hi = ax.get_xlim()
    return abs(hi - lo) / w_mm


def draw_panel(sf, dp, head, gname, note):
    ax = sf.subplots()
    n = len(TSOL)
    named = (dp.family_key == "tso31").any()
    ax.set_ylim(n - 0.5, -1.15 if named else -0.6)        # room above the WBPS19 row for the column names
    ax.set_yticks(range(n))
    ax.set_yticklabels([fs.ASSEMBLY[t].label for t in TSOL])
    ax.tick_params(axis="y", length=0)
    for s_ in ("left", "top", "right"):
        ax.spines[s_].set_visible(False)
    cont = dp[dp.kind == "contig"]
    lo, hi = float(cont.x_start_kb.min()), float(cont.x_end_kb.max())
    ax.set_xlim(lo - 0.02 * (hi - lo), hi + 0.02 * (hi - lo))
    fs.text.position_axis(ax, int(1e3 * ax.get_xlim()[0]), int(1e3 * ax.get_xlim()[1]), unit_on_last_tick=False)
    ax.set_xlabel(f"Position from the start of {fs.gene(gname)} (kb)")
    for i, tag in enumerate(TSOL):
        c = cont[cont.assembly_tag == tag].iloc[0]
        ax.plot([c.x_start_kb, c.x_end_kb], [i, i], color=fs.INK, linewidth=fs.LW_AXIS, solid_capstyle="butt",
                zorder=1)
        ax.plot([c.x_start_kb, c.x_end_kb], [i, i], linestyle="none", zorder=4, **END_MARK)
        # lengths in one column right of the axes (clear of every glyph and name)
        ax.annotate(fs.kb(int(c.contig_length_bp), 1), (1.0, i), xycoords=("axes fraction", "data"), xytext=(4, 0),
                    textcoords="offset points", ha="left", va="center", color=fs.N700)
    hd = fs.row_heading(ax, head, dy_pt=1.0)
    if note:
        ax.annotate(note, (1, 0), xycoords=hd, xytext=(4, 0), textcoords="offset points", ha="left", va="bottom",
                    color=fs.N700)
    return ax


def glyphs(ax, dp):
    pm = per_mm(ax)
    tr_rows = {}
    for i, tag in enumerate(TSOL):
        tr_rows[tag] = (i, G.y_points(ax, i))
    hh = ARROW_H_MM * MM_PT / 2
    for r in dp[dp.kind == "locus"].itertuples():
        i, tr = tr_rows[r.assembly_tag]
        a, b = r.x_start_kb, r.x_end_kb
        if (b - a) < MIN_LEN_MM * pm:                       # A-067: no glyph shorter than 1.5 mm
            m = (a + b) / 2
            a, b = m - MIN_LEN_MM * pm / 2, m + MIN_LEN_MM * pm / 2
        head = min(HEAD_MM * pm, 0.6 * (b - a))
        if r.forward:
            pts = [(a, -hh), (b - head, -hh), (b, 0), (b - head, hh), (a, hh)]
        else:
            pts = [(b, -hh), (a + head, -hh), (a, 0), (a + head, hh), (b, hh)]
        kw = fs.family_of(r.family_key).patch_kw()
        if not r.canonical_small_antigen:
            kw.update(hatch=HATCH, edgecolor=fs.family_of(r.family_key).colour, linewidth=fs.LW_AXIS)
        ax.add_patch(Polygon(pts, closed=True, transform=tr, zorder=3, joinstyle="miter", **kw))
    # column names once, above the WBPS19 row (loci sharing an orthogroup are aligned): only where two types share
    # a colour (45W and Tso31), so that the teal loci are told apart; a teal locus without a WBPS19 orthologue is
    # named by its type under its own glyph
    if not (dp.family_key == "tso31").any():
        return
    teal = dp[(dp.kind == "locus") & dp.family_key.isin(["45w", "tso31"])]
    wb = teal[teal.assembly_tag == TSOL[0]]
    for r in wb.itertuples():
        name = r.name or fs.family_of(r.family_key).label
        lab = name
        if not re.search(r"-(type|like)$", name):          # descriptive labels of this study stay roman
            try:
                lab = fs.gene(name)
            except KeyError:
                lab = name
        ax.annotate(lab, ((r.x_start_kb + r.x_end_kb) / 2, 0), xytext=(0, ARROW_H_MM * MM_PT / 2 + 1.5),
                    textcoords="offset points", ha="center", va="bottom")
    rest = teal[(teal.assembly_tag != TSOL[0]) & ~teal.orthogroup.isin(set(wb.orthogroup))]
    for r in rest.drop_duplicates("orthogroup").itertuples():
        i = TSOL.index(r.assembly_tag)
        ax.annotate(fs.family_of(r.family_key).label, ((r.x_start_kb + r.x_end_kb) / 2, i),
                    xytext=(0, -ARROW_H_MM * MM_PT / 2 - 1.5), textcoords="offset points", ha="center", va="top")


def key_handles(df):
    loci = df[df.kind == "locus"]
    hs = []
    for k in fs.FAMILY_ORDER:
        if (loci.family_key == k).any() and k not in ("45w",):
            hs.append(fs.family_handle(k))
    if (loci.family_key == "45w").any() and not (loci.family_key == "tso31").any():
        hs.append(fs.family_handle("45w"))
    for k in sorted(set(loci.family_key)):
        if k.startswith("divergent_"):
            hs.append(fs.family_handle(k))
    for k in sorted(set(loci[loci.canonical_small_antigen.eq(False)].family_key)):
        kw = fs.family_of(k).patch_kw()
        kw.update(hatch=HATCH, edgecolor=fs.family_of(k).colour, linewidth=fs.LW_AXIS)
        hs.append(Rectangle((0, 0), 1, 1, label=f"{fs.family_of(k).label}, not a canonical small antigen", **kw))
    hs.append(Line2D([], [], linestyle="none", label="contig end", **END_MARK))
    return hs


def build(d):
    df = data(d)
    fig, _ = fs.figure(fs.W15, 85, rows=0)
    sf_a, sf_b = fs.subfigures(fig, 2, 1, height_ratios=[31, 54])
    axes = []
    for sf, (call, gname, head), p in zip((sf_a, sf_b), PANELS, "AB"):
        note = "(assembled loci, not copy numbers)" if p == "A" else None
        axes.append(draw_panel(sf, df[df.panel == p], head, gname, note))
    fs.legend(sf_b, key_handles(df), where="lower center", ncol=2)
    fig.draw_without_rendering()
    fig.set_layout_engine("none")
    for ax, p in zip(axes, "AB"):
        glyphs(ax, df[df.panel == p])
    letters = fs.panel_letters(axes)
    x_left = min(t.get_position()[0] for t in letters)
    for t in letters:
        t.set_x(x_left)
    return fig, df, dict(ax_a=axes[0], ax_b=axes[1])


def main():
    fs.use()
    d = load_inputs()
    out = figio.outdir()
    fig, plotted, _ = build(d)
    fs.save(fig, FIG, data=plotted, outdir=out, colour_scale=SCALE)
    figio.report(FIG)


if __name__ == "__main__":
    figio.main_guard(main, FIG)
