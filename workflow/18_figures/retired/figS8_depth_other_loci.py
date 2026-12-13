#!/usr/bin/env python3
"""FigS8: depth along the TSOL16 contig (contig_02541) and the 45W/Tso31 contig (contig_00794).

Same track grammar as Fig 3A: one depth row per interpretable library (registry order, one shared y range,
reference line at 1), a GC row, a gene row in FAMILY colours. On contig_00794 the zero-coverage block of the
Tso31-like locus in Peruvian genotype 1 is a band behind the two rows of that genotype only.
Depth: round-1 binned depth relative to single-copy depth (GC-corrected), 200-bp windows (Illumina) and 500-bp
windows (454); drawn as a step function of the windows.

Run from workflow/18_figures:  FIG_DRAFT=1 nice -n 10 python -B figS8_depth_other_loci.py
"""
import os
import re
import sys

from pathlib import Path  # noqa: E402
HERE = Path(__file__).resolve().parent  # workflow/18_figures (CONTRIBUTING 6.1: no machine path)
sys.path.insert(0, str(HERE))

import numpy as np                                    # noqa: E402
import pandas as pd                                   # noqa: E402

import figio                                          # noqa: E402
import figstyle as fs                                 # noqa: E402

FIG = "FigS8"
C16, C794 = "pathogen_TSM_contig_02541", "pathogen_TSM_contig_00794"
DELETION_LOCUS = "tsol_wbps:L013"
PERU1 = [a for a in fs.semantics.FIVE_INTERPRETABLE if fs.LIBRARY[a].genotype == "peru_1"]


def short_contig(c):
    return str(c).replace("pathogen_TSM_", "")


def family_key(named, nearest):
    """file values of the member table -> FAMILY key ('divergent_unnamed' + nearest type -> divergent, nearest X)"""
    if str(named) == "divergent_unnamed" and isinstance(nearest, str) and nearest not in ("", "NA"):
        return "divergent_" + re.sub(r"_d\d+$", "", nearest).lower()
    return named


def display_name(corrected, loci):
    """gene names of the synonym table stay italic gene names; descriptive labels are roman with the locus ID of the
    supplementary tables (supplementary figure)"""
    base = re.split(r" \(| locus| two-FnIII", str(corrected))[0].strip()
    lid = str(loci).split(";")[0].split(":")[-1]
    if re.search(r"-(type|like)$", base):          # descriptive label of this study: roman (IDs in the legend)
        return base, base
    try:
        fs.gene(base)
        return base, None
    except KeyError:
        return base, f"{base} ({lid})"


def _labels_inside_axis(fig, ax):
    """gene names placed right of the glyph that would leave the axis are moved to the left of the glyph"""
    fig.canvas.draw()
    r = fig.canvas.get_renderer()
    ax_bb = ax.get_window_extent(r)
    for t in list(ax.texts):
        bb = t.get_window_extent(r)
        if bb.x1 > ax_bb.x1 and getattr(t, "_fs_glyph_start", None) is not None:
            t.xy = (t._fs_glyph_start, t.xy[1])
            t.set_position((-3, 0))
            t.set_horizontalalignment("right")


def locus_panel(sf, contig, depth, members, genome_gc, ymax, rows, *, deletion=None):
    libs = list(fs.semantics.FIVE_INTERPRETABLE)
    dep = depth[(depth.contig == contig) & depth.sample_id.isin(libs)]
    end = int(dep.bin_end.max())
    loc = fs.LocusFigure(sf, 0, end, contig_label=short_contig(contig))
    loc._heights.update(depth=14.0, gc=9.0, genes=8.0)
    axes = {}
    for acc in libs:
        g = dep[dep.sample_id == acc].sort_values("bin_start0")
        mid = (g.bin_start0.to_numpy() + g.bin_end.to_numpy()) / 2.0
        y = g.ratio_all_gc.to_numpy()
        x = np.r_[g.bin_start0.iloc[0], mid, g.bin_end.iloc[-1]]
        yy = np.r_[y[0], y, y[-1]]
        axes[acc] = loc.depth(acc, x, yy, ymax=ymax, window_bp=int(g.bin_bp.iloc[0]))
        # the contig is above single copy along its whole length on contig_02541: the row label goes to the right
        # margin (same place in both panels) instead of on the data
        for t in axes[acc].texts:
            if t.get_text() == fs.library_label(acc, two_lines=True):
                t.set_position((1.008, 0.5))
                t.set_horizontalalignment("left")
                t.set_verticalalignment("center")
        rows += [dict(panel=short_contig(contig), track="depth", library=acc, library_label=fs.library_label(acc),
                      bin_start1=int(r.bin_start0) + 1, bin_end=int(r.bin_end), window_bp=int(r.bin_bp),
                      depth_relative_to_single_copy=r.ratio_all_gc) for r in g.itertuples()]
    # GC (1-kb context of each 200-bp window, from an Illumina library's windows)
    ill = [a for a in libs if fs.LIBRARY[a].in_three_illumina][0]
    g0 = dep[dep.sample_id == ill].sort_values("bin_start0")
    mid = (g0.bin_start0.to_numpy() + g0.bin_end.to_numpy()) / 2.0
    gc = g0.gc_1kb_context.to_numpy()
    loc.gc(np.r_[g0.bin_start0.iloc[0], mid, g0.bin_end.iloc[-1]], np.r_[gc[0], gc, gc[-1]], genome_mean=genome_gc)
    rows += [dict(panel=short_contig(contig), track="gc", bin_start1=int(r.bin_start0) + 1, bin_end=int(r.bin_end),
                  gc_fraction=r.gc_1kb_context) for r in g0.itertuples()]
    # genes of the frozen member table on this contig
    mem = members[(members.row_type == "gene") & (members.contig == contig)].sort_values("start")
    models = []
    for r in mem.itertuples():
        fam = family_key(r.named_type, r.nearest_named_type)
        name, label = display_name(r.corrected_name, r.module10_loci)
        models.append(fs.GeneModel(name, fam, r.strand, ((int(r.start), int(r.end)),), label=label))
        rows.append(dict(panel=short_contig(contig), track="gene", feature=label or name, gene_id=r.gene_id,
                         start1=int(r.start), end=int(r.end), strand=r.strand, family=fs.family_of(fam).label))
    gax = loc.genes(models)
    for t, m in zip([t for t in gax.texts], models):
        t._fs_glyph_start = m.exons[0][0] / 1e3
    if deletion is not None:
        s0, e, blen = deletion
        for acc in PERU1:
            axes[acc].axvspan(s0 / 1e3, e / 1e3, facecolor=fs.N100, edgecolor="none", linewidth=0, zorder=1)
        top = axes[PERU1[0]]
        top.annotate(f"{fs.num(blen)}-bp deletion in " + fs.LIBRARY[PERU1[0]].genotype_label, ((s0 + e) / 2e3, 0.93),
                     xycoords=("data", "axes fraction"), ha="center", va="top", zorder=5)
        rows.append(dict(panel=short_contig(contig), track="deletion", feature="zero-coverage block (Peruvian genotype 1)",
                         start1=s0 + 1, end=e, length_bp=blen))
    return loc, axes, gax


def main():
    figio.require_report("reads_locus")   # reads results/read_based/ (CONTRIBUTING 6.6)
    fs.use()
    depth = figio.load("locus_depth_tracks_r1")
    members = figio.load("family_member_table")
    asm = figio.load("assembly_completeness_tsol")
    struct = figio.load("structural_family_loci")
    zero = figio.load("zero_coverage_blocks", usecols=["sample_id", "contig", "start0", "end", "length"],
                      low_memory=False)
    out = figio.outdir()
    rows = []
    libs = list(fs.semantics.FIVE_INTERPRETABLE)
    d = depth[depth.contig.isin([C16, C794]) & depth.sample_id.isin(libs)]
    ymax = float(np.ceil(d.ratio_all_gc.max()))
    genome_gc = float(asm[asm.genome == "tsol_wbps"].gc_pct.iloc[0]) / 100.0
    rows.append(dict(panel="both", track="gc_reference", feature="genome mean GC (WBPS19)", gc_fraction=genome_gc))
    dl = struct[(struct.contig == C794) & (struct.locus == DELETION_LOCUS)].iloc[0]
    deletion = (int(dl.s0), int(dl.e), int(dl.block_len))
    z = zero[(zero.contig == C794) & zero.sample_id.isin(PERU1) & (zero.end > deletion[0]) & (zero.start0 < deletion[1])]
    rows += [dict(panel="contig_00794", track="zero-coverage run", library=r.sample_id, start1=int(r.start0) + 1,
                  end=int(r.end), length_bp=int(r.length)) for r in z.itertuples()]

    fig, _ = fs.figure(fs.W2, 200, rows=0)
    sf_a, sf_b = fs.subfigures(fig, 2, 1)
    loc_a, ax_a, g_a = locus_panel(sf_a, C16, depth, members, genome_gc, ymax, rows)
    loc_b, ax_b, g_b = locus_panel(sf_b, C794, depth, members, genome_gc, ymax, rows, deletion=deletion)
    axes_a = loc_a.finish()
    axes_b = loc_b.finish()
    _labels_inside_axis(fig, g_a)
    _labels_inside_axis(fig, g_b)
    letters = fs.panel_letters([axes_a[0], axes_b[0]])
    x_left = min(t.get_position()[0] for t in letters)
    for t in letters:
        t.set_x(x_left)
    plotted = pd.DataFrame(rows)
    if os.environ.get("FIG_PREVIEW_DIR"):
        for ax_ in axes_a[:1] + axes_b[:1]:
            print("depth row mm", [round(v, 1) for v in fs.axes_size_mm(ax_)], file=sys.stderr)
        fs.save(fig, FIG, data=plotted, outdir=os.environ["FIG_PREVIEW_DIR"], colour_scale="FAMILY", strict=False)
        return
    fs.save(fig, FIG, data=plotted, outdir=out, colour_scale="FAMILY")
    figio.report(FIG)


if __name__ == "__main__":
    figio.main_guard(main, FIG)
