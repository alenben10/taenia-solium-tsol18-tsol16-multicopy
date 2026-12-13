#!/usr/bin/env python3
"""FigS7: contigs carrying TSOL18, TSOL16 and the Tso31/TSO45 array in the four T. solium assemblies.

Assembled loci, not copy numbers. One block per locus (18K, 16K, Tso31 locus; the contig of each assembly that
carries the locus with that rule-based named type in the FROZEN locus table `family_loci_membership`), rows = the four
assemblies in registry order with registry display names. Each contig is an n500 line with its length at the right
and ink marks at both ends; it is oriented so that the named locus lies on the forward strand and positioned so that
the named locus starts at 0 (one kb scale for the three blocks). Family loci (members of the OAF or the oncA-like
group in the frozen table) are arrows in FAMILY colours (rule-based named type), hatched when the locus is not a
canonical small antigen (light tint of the type colour, outlined, hairline hatch). Names (genes italic) are written once per block, above the WBPS19 row; loci of the other
assemblies are named by the orthogroup they share with the WBPS19 locus (module 10, `locus_map_tracks`).
TSO45-4 on contig_00794 is the TSO45-4-type two-FnIII product (contig-edge model), shortened in the figure.
The per-assembly locus table of results/loci_next (genome-wide adhesion search) covers two of the four assemblies
and does not carry the family rule's named types: the frozen locus table is used (see the report).

Run: cd workflow/18_figures && FIG_DRAFT=1 nice -n 10 python -B figS7_assembly_contigs.py
"""
import re
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))

import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402
from matplotlib.patches import Polygon, Rectangle  # noqa: E402

import figio  # noqa: E402
import figstyle as fs  # noqa: E402
from figstyle import geometry as G  # noqa: E402

FIG = "FigS7"
MM_PT = 72 / 25.4
# blocks: the rule-based named type of the frozen table that defines the contig, in type order
BLOCKS = (("18K", "TSOL18"), ("16K", "TSOL16"), ("Tso31_d2", "Tso31"))
# synonym-table rows whose WBPS19 locus names a locus (display name in the figure)
NAME_ROWS = {"TSOL18": "TSOL18", "TSOL16A": "TSOL16", "Tso31a": "Tso31", "TSO45-4 gene": "TSO45-4"}
BOX_MM, ARROW_MM = 2.6, 0.9


def wbps_names(syn: pd.DataFrame) -> dict:
    """WBPS19 locus -> display name, from the first (best) alignment of the synonym table"""
    out = {}
    for row, name in NAME_ROWS.items():
        v = str(syn.set_index("name").loc[row, "wbps_gene_or_module10_locus"])
        m = re.search(r"\((tsol_wbps:L\d+)\)", v)
        if not m:
            raise ValueError(f"no WBPS19 locus for {row!r} in nomenclature_synonyms")
        fs.gene(name)
        out[m.group(1)] = name
    return out


def arrow(ax, x0, x1, y, fam, hatched, forward):
    """a locus as an arrow (pointing along its strand on the drawn orientation), height BOX_MM"""
    h = BOX_MM * MM_PT / 2
    tr = G.y_points(ax, y)
    L = x1 - x0
    # arrow head length in data units: ARROW_MM converted with the current x scale (layout already done)
    bb = ax.get_window_extent()
    x_lo, x_hi = ax.get_xlim()
    per_mm = (x_hi - x_lo) / (bb.width / ax.figure.dpi * 25.4)
    head = min(ARROW_MM * per_mm, L * 0.6)
    if forward:
        pts = [(x0, -h), (x1 - head, -h), (x1, 0), (x1 - head, h), (x0, h)]
    else:
        pts = [(x1, -h), (x0 + head, -h), (x0, 0), (x0 + head, h), (x1, h)]
    kw = fs.FAMILY[fam].patch_kw() if fam in fs.FAMILY else fs.family_of(fam).patch_kw()
    if hatched:
        # not a canonical small antigen: a light tint of the type colour, outlined in the type colour, n700
        # hairline hatch (on the full colour the hatch of a 2-mm arrow cannot be seen)
        c = kw["facecolor"]
        kw.update(facecolor=fs.tint(c, 0.25), edgecolor=c, linewidth=fs.LW_AXIS, hatch="///", hatchcolor=fs.N700)
    ax.add_patch(Polygon(pts, closed=True, transform=tr, zorder=3, joinstyle="miter", **kw))


def main():
    fs.use()
    loci = figio.load("family_loci_membership")
    tracks = figio.load("locus_map_tracks")
    copies = figio.load("type18_16_copies")
    syn = figio.load("nomenclature_synonyms")
    out = figio.outdir()

    names = wbps_names(syn)
    og_of = dict(zip(tracks.locus, tracks.orthogroup))
    name_of_og = {og_of[k]: v for k, v in names.items() if isinstance(og_of.get(k), str)}
    tsol = list(fs.ASSEMBLY)                      # registry order: tsol_wbps, tsol_mex, tsol_hua, tsol_pun
    mem = loci[loci.tag.isin(tsol) & loci.in_union.astype(bool)].copy()

    rows = []
    for b, (call, gname) in enumerate(BLOCKS):
        for tag in tsol:
            hit = mem[(mem.tag == tag) & (mem.named_type_call == call)]
            if len(hit) != 1:
                raise ValueError(f"{tag}: {len(hit)} loci with named type {call} in the frozen table (expected 1)")
            h = hit.iloc[0]
            clen = float(h.contig_len) if not np.isnan(h.contig_len) else float(
                tracks[(tracks.assembly == tag) & (tracks.contig == h.contig)].contig_len.iloc[0])
            flip = h.strand == "-"

            def pos(x, flip=flip, h=h, clen=clen):
                """kb from the start of the named locus, on the orientation with that locus forward"""
                return ((clen - x + 1) - (clen - h.end + 1)) / 1e3 if flip else (x - h.start) / 1e3
            on = mem[(mem.tag == tag) & (mem.contig == h.contig)]
            rows.append(dict(block=b, kind="contig", tag=tag, assembly=fs.ASSEMBLY[tag].label, contig=h.contig,
                             contig_len_bp=int(clen), contig_len_kb=round(clen / 1e3, 1), reversed=flip,
                             x_start_kb=pos(1 if not flip else clen), x_end_kb=pos(clen if not flip else 1),
                             named_locus=h.locus, named_type_call=call))
            for r in on.itertuples():
                fam = fs.family_of(r.named_type_call if isinstance(r.named_type_call, str) else "divergent_unnamed")
                if bool(r.in_oncA_like) and bool(r.in_OAF):
                    fam = fs.FAMILY["mixed"]
                elif bool(r.in_oncA_like):
                    fam = fs.FAMILY["onca"]
                a, z = sorted((pos(r.start), pos(r.end)))
                og = og_of.get(r.locus)
                rows.append(dict(block=b, kind="locus", tag=tag, assembly=fs.ASSEMBLY[tag].label, contig=r.contig,
                                 locus=r.locus, start=int(r.start), end=int(r.end), strand=r.strand,
                                 x_start_kb=a, x_end_kb=z, forward=(r.strand == "+") != flip,
                                 named_type_call=r.named_type_call, family=fam.key, type=fam.label,
                                 canonical_small_antigen=bool(r.canonical_small_antigen) if
                                 isinstance(r.canonical_small_antigen, (bool, np.bool_)) else
                                 str(r.canonical_small_antigen) == "True",
                                 completeness=r.completeness, contig_edge=bool(r.contig_edge),
                                 orthogroup=og if isinstance(og, str) else "",
                                 name=name_of_og.get(og, "") if isinstance(og, str) else "",
                                 member_genes=r.member_genes, freeze_id=r.freeze_id))
    d = pd.DataFrame(rows)
    # one 18K and one 16K locus per assembly, as module 10 counts them (assembled loci, not copy numbers)
    cp = copies[copies.assembly_tag.isin(tsol)].set_index(["assembly_tag", "type"])
    for tag in tsol:
        for ty in ("18K", "16K"):
            if int(cp.loc[(tag, ty), "n_genome_loci"]) != 1:
                raise ValueError(f"{tag} {ty}: module 10 counts {cp.loc[(tag, ty), 'n_genome_loci']} loci")

    xmin = float(d.x_start_kb.min()) - 1.0
    xmax = float(d.x_end_kb.max())
    fig, axs = fs.figure(fs.W15, 120, rows=len(BLOCKS), sharex=True)
    for b, ax in enumerate(axs):
        db = d[d.block == b]
        for i, tag in enumerate(tsol):
            c = db[(db.kind == "contig") & (db.tag == tag)].iloc[0]
            ax.plot([c.x_start_kb, c.x_end_kb], [i, i], color=fs.N500, linewidth=fs.LW_AXIS, solid_capstyle="butt",
                    zorder=1)
            tr = G.y_points(ax, i)
            for xe in (c.x_start_kb, c.x_end_kb):
                ax.plot([xe, xe], [-1.6 * MM_PT, 1.6 * MM_PT], transform=tr, color=fs.INK, linewidth=fs.LW_DATA,
                        solid_capstyle="butt", zorder=2)
            ax.annotate(fs.kb(c.contig_len_bp, 1), (c.x_end_kb, i), xytext=(4, 0), textcoords="offset points",
                        ha="left", va="center", color=fs.N700)
        ax.set_yticks(range(len(tsol)))
        ax.set_yticklabels([fs.ASSEMBLY[t].label for t in tsol])
        ax.set_ylim(len(tsol) - 0.5, -1.0)
        ax.set_xlim(xmin, xmax + 0.14 * (xmax - xmin))
        ax.tick_params(axis="y", length=0)
        for s in ("left", "top", "right"):
            ax.spines[s].set_visible(False)
        if b < len(axs) - 1:
            ax.spines["bottom"].set_visible(False)
            ax.tick_params(axis="x", length=0, labelbottom=False)
        call, gname = BLOCKS[b]
        head = fs.species("tsol", bold=True) + " contigs carrying " + (r"$\mathbfit{Tso31}$ and the $\mathbfit{TSO45}$ genes" if gname == "Tso31"
                                      else r"$\mathbfit{%s}$" % gname)
        fs.row_heading(ax, head)
    axs[-1].set_xlabel("Position from the start of the named locus (kb)")
    handles = [fs.family_handle(f) for f in fs.FAMILY_ORDER if f in set(d.family.dropna())]
    handles.append(Rectangle((0, 0), 1, 1, facecolor=fs.tint(fs.BLUE, 0.25), edgecolor=fs.BLUE,
                             linewidth=fs.LW_AXIS, hatch="///", hatchcolor=fs.N700,
                             label="not a canonical small antigen"))
    handles.append(Line2D([], [], linestyle="none", marker="|", markersize=7, markeredgecolor=fs.INK,
                          markeredgewidth=fs.LW_DATA, label="contig end"))
    fs.legend(fig, handles, ncol=3, where="lower center")
    # names above the WBPS19 row are laid out before the arrows are sized
    fig.draw_without_rendering()
    for b, ax in enumerate(axs):
        db = d[d.block == b]
        for i, tag in enumerate(tsol):
            for r in db[(db.kind == "locus") & (db.tag == tag)].itertuples():
                arrow(ax, r.x_start_kb, r.x_end_kb, i, r.family, not r.canonical_small_antigen, r.forward)
        # names once per block, above the WBPS19 row (the edge model of TSO45-4 is said so)
        top = db[(db.kind == "locus") & (db.tag == tsol[0]) & (db.name != "")]
        for r in top.itertuples():
            lab = fs.gene(r.name) + (" (edge model)" if r.contig_edge else "")
            # a long label starts at its locus (centred, it would also stand over the neighbouring locus)
            x, ha = ((r.x_start_kb, "left") if r.contig_edge else ((r.x_start_kb + r.x_end_kb) / 2, "center"))
            ax.annotate(lab, (x, 0), xytext=(0, BOX_MM * MM_PT / 2 + 1.5), textcoords="offset points", ha=ha,
                        va="bottom")
    fig.set_layout_engine("none")              # the arrow heads were sized on this layout
    plotted = d.assign(panel="A")
    fs.save(fig, FIG, data=plotted, outdir=out, colour_scale="FAMILY")
    figio.report(FIG)


if __name__ == "__main__":
    figio.main_guard(main, FIG)
