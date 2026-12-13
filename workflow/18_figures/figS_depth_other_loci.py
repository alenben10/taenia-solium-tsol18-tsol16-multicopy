#!/usr/bin/env python3
"""`s_depth_other_loci`: read depth along the TSOL16 contig (contig_02541, A) and the contig of Tso31 and the
TSO45 genes (contig_00794, B) in the five interpretable libraries (170 x 200 mm, FAMILY).

The same depth-track form as the locus figure: one 12-mm row per library (registry order), labels outside right,
one y range for all rows with the tick rule of the module, the single-copy line over the fill; GC row; gene row with
the exon-intron glyphs of the selected gene models (FAMILY colours; 'divergent, nearest type' tint keyed), labels
right of each glyph except the last of a row. In B, the zero-coverage block of the Tso31-like locus in Peruvian
genotype 1 is a band behind the two rows of that genotype, bracketed and labelled above the top row.
Depth: GC-corrected depth relative to single-copy depth per window (200 bp Illumina, 500 bp 454), drawn as a step
function of the windows.

Run from workflow/18_figures:  FIG_DRAFT=1 nice -n 10 python -B figS_depth_other_loci.py
"""
import re
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent          # workflow/18_figures (no machine path)
sys.path.insert(0, str(HERE))

import numpy as np                              # noqa: E402
import pandas as pd                             # noqa: E402

import figio                                    # noqa: E402
import figstyle as fs                           # noqa: E402

FIG_KEY = "s_depth_other_loci"
FIG_ID = figio.product_id(FIG_KEY)
FIG = FIG_ID
SCALE = "FAMILY"
S = fs.semantics
C16, C794 = "pathogen_TSM_contig_02541", "pathogen_TSM_contig_00794"
DELETION_LOCUS = "tsol_wbps:L013"                # data key of the Tso31-like locus (never printed)
LIBS = list(S.FIVE_INTERPRETABLE)
PERU1 = [a for a in LIBS if S.LIBRARY[a].genotype == "peru_1"]
ROW_GAP_MM = 1.5                                 # between 12-mm depth rows (tick labels 0 and 6 clear)


def short_contig(c):
    return str(c).replace("pathogen_TSM_", "")


def family_key(named, nearest):
    """file values of the member table -> FAMILY key ('divergent_unnamed' + a Taenia nearest type -> its tint)"""
    if str(named) == "divergent_unnamed" and isinstance(nearest, str) and nearest not in ("", "NA"):
        base = fs.family_of(nearest).key
        return f"divergent_{base}" if base in ("18k", "16k", "45w", "tso31") else fs.family_of(named).key
    return fs.family_of(named).key


def display_name(corrected):
    """corrected name of the member table -> label (gene names italic, descriptive labels of this study roman)"""
    base = re.split(r" \(| locus| two-FnIII", str(corrected))[0].strip()
    if re.search(r"-(type|like)$", base):
        return base, base
    fs.gene(base)                                    # a gene name must be in the synonym table (KeyError otherwise)
    return base, None


def exons_on(cds_exons, contig):
    """exons of a selected model on this contig ('a-b,c-d' or 'contig:a-b(+);...' for models completed elsewhere)"""
    out = []
    for part in str(cds_exons).replace(";", ",").split(","):
        m = re.match(r"^(?:(\S+?):)?(\d+)-(\d+)", part.strip())
        if not m:
            raise ValueError(f"exon {part!r}")
        if m.group(1) and m.group(1) != contig:
            continue
        out.append((int(m.group(2)), int(m.group(3))))
    return tuple(sorted(out))


# ============================================================================================ inputs
def load_inputs():
    return dict(depth=figio.load("locus_depth_tracks_r1"), members=figio.load("family_member_table"),
                models=figio.load("model_selection"), asm=figio.load("assembly_completeness_tsol"),
                struct=figio.load("structural_family_loci"))


# ============================================================================================ panels
def locus_panel(sf, contig, d, ymax, genome_gc, rows, *, deletion=None):
    depth, members, models = d["depth"], d["members"], d["models"]
    dep = depth[(depth.contig == contig) & depth.sample_id.isin(LIBS)]
    end = int(dep.bin_end.max())
    panel = "A" if contig == C16 else "B"
    loc = fs.LocusFigure(sf, 0, end)
    loc._heights.update(depth=12.0, gc=8.0, genes=7.0)
    axes = {}
    for acc in LIBS:
        g = dep[dep.sample_id == acc].sort_values("bin_start0")
        mid = (g.bin_start0.to_numpy() + g.bin_end.to_numpy()) / 2.0
        y = g.ratio_all_gc.to_numpy()
        x = np.r_[g.bin_start0.iloc[0], mid, g.bin_end.iloc[-1]]
        axes[acc] = loc.depth(acc, x, np.r_[y[0], y, y[-1]], ymax=ymax, window_bp=int(g.bin_bp.iloc[0]))
        rows += [dict(panel=panel, contig=short_contig(contig), track="depth", library=acc,
                      library_label=fs.library_label(acc), start=int(r.bin_start0) + 1, end=int(r.bin_end),
                      window_bp=int(r.bin_bp), depth_relative_to_single_copy=float(r.ratio_all_gc))
                 for r in g.itertuples()]
    ill = [a for a in LIBS if S.LIBRARY[a].in_three_illumina][0]
    g0 = dep[dep.sample_id == ill].sort_values("bin_start0")
    mid = (g0.bin_start0.to_numpy() + g0.bin_end.to_numpy()) / 2.0
    gc = g0.gc_1kb_context.to_numpy()
    loc.gc(np.r_[g0.bin_start0.iloc[0], mid, g0.bin_end.iloc[-1]], np.r_[gc[0], gc, gc[-1]], genome_mean=genome_gc)
    rows += [dict(panel=panel, contig=short_contig(contig), track="gc", start=int(r.bin_start0) + 1,
                  end=int(r.bin_end), gc_fraction=float(r.gc_1kb_context)) for r in g0.itertuples()]
    # genes: the selected models of the member table on this contig (exon-intron glyphs)
    mem = members[(members.row_type == "gene") & (members.contig == contig)].set_index("gene_id")
    ms = models[(models.contig == contig) & (models.row_type == "gene")]
    gms = []
    for r in ms.itertuples():
        m = mem.loc[r.gene_id]
        fk = family_key(m.named_type, m.nearest_named_type)
        name, label = display_name(m.corrected_name)
        ex = exons_on(r.cds_exons, contig)
        gms.append(fs.GeneModel(name, fk, r.strand, ex, label=label))
        for a, b in ex:
            rows.append(dict(panel=panel, contig=short_contig(contig), track="gene", feature=name, gene_id=r.gene_id,
                             start=a, end=b, strand=r.strand, family=fs.family_of(fk).label, model=r.model_selected))
    gms.sort(key=lambda g: g.exons[0][0])
    loc.genes(gms)
    if deletion is not None:
        s0, e, blen = deletion
        for acc in PERU1:
            axes[acc].axvspan(s0 / 1e3, e / 1e3, facecolor=fs.N100, edgecolor="none", linewidth=0, zorder=1)
        loc.bracket(s0, e, f"{fs.num(blen)}-bp deletion in {S.LIBRARY[PERU1[0]].genotype_label}")
        rows.append(dict(panel=panel, contig=short_contig(contig), track="deletion",
                         feature="zero-coverage block, Peruvian genotype 1", start=s0 + 1, end=e, length_bp=blen))
    axes_list = loc.finish()
    # the contig as the panel head, on the line of the panel letter (10 pt right of the axes edge, clear of it)
    axes_list[0].annotate(short_contig(contig), (0.0, 1.0), xycoords="axes fraction", xytext=(10.0, 2.0),
                          textcoords="offset points", ha="left", va="bottom", fontweight="bold")
    return loc, axes_list


def stack(sf, axes, heights, gaps, *, top_mm):
    """place `axes` top to bottom in sub-figure sf (heights and following gaps in mm), x as laid out"""
    if not (len(axes) == len(heights) == len(gaps)):
        raise ValueError("stack(): one height and one gap per axes")
    fig = sf.get_figure(root=True)
    H = sf.bbox.height / fig.dpi * 25.4
    y = H - top_mm
    for ax, h, g in zip(axes, heights, gaps):
        pos = ax.get_position()
        y0 = y - h
        ax.set_position([pos.x0, y0 / H, pos.width, h / H])
        y = y0 - g
    return y + gaps[-1]


def build(d):
    rows = []
    depth = d["depth"]
    dd = depth[depth.contig.isin([C16, C794]) & depth.sample_id.isin(LIBS)]
    ymax = float(np.ceil(dd.ratio_all_gc.max()))
    asm = d["asm"]
    genome_gc = float(asm[asm.genome == "tsol_wbps"].gc_pct.iloc[0]) / 100.0
    rows.append(dict(panel="A,B", track="genome mean GC (WBPS19)", gc_fraction=genome_gc))
    st = d["struct"]
    dl = st[(st.contig == C794) & (st.locus == DELETION_LOCUS)].iloc[0]
    deletion = (int(dl.s0), int(dl.e), int(dl.block_len))
    fig, _ = fs.figure(fs.W2, 200, rows=0)
    sf_a, sf_b = fs.subfigures(fig, 2, 1, height_ratios=[98, 102])
    loc_a, axes_a = locus_panel(sf_a, C16, d, ymax, genome_gc, rows)
    loc_b, axes_b = locus_panel(sf_b, C794, d, ymax, genome_gc, rows, deletion=deletion)
    handles, seen = [], set()
    for h in loc_a.gene_handles + loc_b.gene_handles:
        if h.get_label() not in seen:
            seen.add(h.get_label())
            handles.append(h)
    fs.legend(sf_b, handles, where="lower center", ncol=len(handles))
    fig.draw_without_rendering()
    fig.set_layout_engine("none")
    heights = [12.0] * 5 + [8.0, 6.5]
    gaps = [ROW_GAP_MM] * 4 + [3.1, 0.8, 0.0]
    bottom_a = stack(sf_a, axes_a, heights, gaps, top_mm=5.5)
    if bottom_a < 5.0:
        raise RuntimeError(f"panel A bottom {bottom_a:.1f} mm: no room for its x tick labels")
    bottom = stack(sf_b, axes_b, heights, gaps, top_mm=5.5)
    key_top = (sf_b.legends[0].get_window_extent().y1 - sf_b.bbox.y0) / fig.dpi * 25.4
    if bottom < key_top + 5.2:                       # x tick labels of B between its gene row and the key
        raise RuntimeError(f"panel B bottom {bottom:.1f} mm too close to its key (top {key_top:.1f} mm)")
    letters = fs.panel_letters([axes_a[0], axes_b[0]])
    x_left = min(t.get_position()[0] for t in letters)
    for t in letters:
        t.set_x(x_left)
    return fig, pd.DataFrame(rows), dict(axes_a=axes_a, axes_b=axes_b)


def main():
    figio.require_report("reads_locus")      # read-based inputs (results/read_based/)
    fs.use()
    d = load_inputs()
    out = figio.outdir()
    fig, plotted, _ = build(d)
    fs.save(fig, FIG, data=plotted, outdir=out, colour_scale=SCALE)
    figio.report(FIG)


if __name__ == "__main__":
    figio.main_guard(main, FIG)
