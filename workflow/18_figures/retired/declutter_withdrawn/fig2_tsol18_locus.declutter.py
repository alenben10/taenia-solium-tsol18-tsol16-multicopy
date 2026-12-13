#!/usr/bin/env python3
"""`locus`: the TSOL18 locus in T. solium, decluttered (DECLUTTER.md; 170 mm wide, FAMILY). Three panels:

A  depth per 200-bp window relative to single-copy depth along contig_01408 in TWO representative libraries
   (Mexican reference genotype 454 Titanium; Peruvian genotype 1 HiSeq paired-end), 20-mm rows, labels outside right,
   the unit band ('5.36-kb unit', length from the locus features), the flank bracket ('flank'), the TSOL18
   exon-intron glyph, the position axis.
B  the junction classes of the split-read census as clean arcs under the same axis: ONE junction per class (where the
   census has several of a class, the one with the most reads in that library), no numbers; line styles keyed once
   (five registry classes). Copies per junction with intervals are in `s_locus_detail` and the junction table.
C  the compatible arrangement as one schematic (two inverted arms of head-to-tail units, a flank at each outer end,
   break marks for the unresolved number of units), from the read team's model table; three short labels.
Everything else of the former Fig 2 (four-assembly strip, the other three libraries, GC row, N positions, the full
junction census with intervals, the excluded arrangement) is in `s_locus_detail` (figS_locus_detail.py, whose helpers
this script uses).

Data only through figio (read-based inputs: the reads_locus report gate); drawing through figstyle.
Run from workflow/18_figures:  FIG_DRAFT=1 nice -n 10 python -B fig2_tsol18_locus.py
"""
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent          # workflow/18_figures (no machine path)
sys.path.insert(0, str(HERE))

import numpy as np                              # noqa: E402
import pandas as pd                             # noqa: E402

import figio                                    # noqa: E402
import figstyle as fs                           # noqa: E402
from figstyle import budget as FB               # noqa: E402
from figstyle import geometry as G              # noqa: E402
import figS_locus_detail as D                   # noqa: E402  (helpers of the full locus figure)

FIG_KEY = "locus"
FIG_ID = figio.product_id(FIG_KEY)
S = fs.semantics
CONTIG = D.CONTIG
LIBS = ("SRR522869", "SRR646564")            # Mexican reference genotype 454 Titanium; Peruvian genotype 1 HiSeq PE
JUNCTION_LIBRARY = D.REF_LIBRARY             # the library of the census shown (named in the legend)
CLASS_OF = {"HT": "head_to_tail", "EF": "unit_to_flank", "INV": "inverted", "SPACER": "unassembled",
            "CONTIG_END": "other_contig"}
W_MM, H_MM = 170, 130
NEAR_BP = 200                                # ~1.4 mm at the drawn scale
STUB_MM = 9.0                                # one length for both stubs (below the 6-mm head-to-tail level)
ROWS_MM = dict(depth=20.0, genes=7.0, junctions=17.0)


def depth_rows(loc, d, rows):
    dep = d["depth"]
    dep = dep[(dep.contig == CONTIG) & dep.library.isin(LIBS)]
    ymax = float(np.ceil(dep.ratio_gc_corrected.max())) + 1.0
    axes = []
    for acc in LIBS:
        g = dep[dep.library == acc].sort_values("bin_start1")
        mid = (g.bin_start1.to_numpy() + g.bin_end.to_numpy()) / 2.0
        y = g.ratio_gc_corrected.to_numpy()
        x = np.r_[g.bin_start1.iloc[0] - 1, mid, g.bin_end.iloc[-1]]
        yy = np.r_[y[0], y, y[-1]]
        win = int(g.bin_end.iloc[1] - g.bin_start1.iloc[1] + 1)
        axes.append(loc.depth(acc, x, yy, ymax=ymax, window_bp=win))
        rows += [dict(panel="A", track="depth", library=acc, library_label=fs.library_label(acc), start=int(r.bin_start1),
                      end=int(r.bin_end), window_bp=win, depth_relative_to_single_copy=float(r.ratio_gc_corrected))
                 for r in g.itertuples()]
    return axes


def principal_junctions(d, rows):
    """one junction per class in the census library: the one with the most split reads"""
    arcs = d["arcs"]
    a = arcs[(arcs.evidence == "split_reads") & (arcs.library == JUNCTION_LIBRARY)].copy()
    a["cls"] = a.junction_class.astype(str).map(
        lambda c: next((v for k, v in CLASS_OF.items() if c == k or c.startswith(k + "_")), None))
    if a.cls.isna().any():
        raise ValueError(f"junction classes without a registry level: {sorted(set(a[a.cls.isna()].junction_class))}")
    pairs = []
    for cls in ("head_to_tail", "unit_to_flank", "inverted", "unassembled", "other_contig"):
        g = a[a.cls == cls].sort_values(["reads", "junction_id"], ascending=[False, True])
        if g.empty:
            raise ValueError(f"no junction of class {cls} in {JUNCTION_LIBRARY}")
        # the one with the most reads, unless it starts within NEAR_BP of an end already drawn (two lines would merge
        # into one); then the next of its class (recorded in the plotted data)
        ends = [e for p in pairs for e in (p[0], p[1]) if e is not None]
        ok = g[[min([abs(int(x) - e) for e in ends] or [10 ** 9]) > NEAR_BP for x in g.from_pos]]
        r = (ok if len(ok) else g).iloc[0]
        to = None if cls in ("unassembled", "other_contig") or pd.isna(r.to_pos) else int(r.to_pos)
        pairs.append((int(r.from_pos), to, "", cls))
        rows.append(dict(panel="B", junction_id=r.junction_id, junction_class=S.level("JUNCTION", cls).label,
                         library=JUNCTION_LIBRARY, library_label=fs.library_label(JUNCTION_LIBRARY),
                         start=int(r.from_pos), to_pos=to, templates=int(r.reads), n_of_class=len(g),
                         copies=float(r.copies), copies_lo95=float(r.copies_lo95), copies_hi95=float(r.copies_hi95),
                         printed=False, chosen_by="most reads" if r.junction_id == g.iloc[0].junction_id
                         else f"next by reads ({g.iloc[0].junction_id} lies within {NEAR_BP} bp of a drawn end)"))
    return pairs


def draw_c(sf, d, rows):
    """the compatible arrangement (family 'compatible, not resolved' of the model table), one schematic"""
    models = [(f, g) for f, g in D.data_d(d) if g.label.iloc[0] == "compatible, not resolved"]
    if len(models) != 1:
        raise ValueError(f"{len(models)} compatible model families (one expected)")
    ax = sf.subplots()
    ax.axis("off")
    f, g = models[0]
    items, w = D.layout_model(g)
    ax.set_xlim(-0.5, w + 0.5)
    ax.set_ylim(0.6, -0.6)
    t = ax.text(-6.0, 0, "compatible arrangement", transform=G.x_points_from_axes(ax, 0.0), ha="right", va="center")
    t.set_x(-6.0)
    FB.category_label(t)
    for kind, x0, x1, strand in items:
        rows.append(dict(panel="C", model=g.model.iloc[0], glyph=kind, strand=strand, x0_schematic=round(x0, 2),
                         x1_schematic=round(x1, 2)))
    return ax, [(f, g, items, w)]


def label_c(ax, lays):
    """three short labels: the two outer flanks and one arm of head-to-tail units"""
    f, g, items, w = lays[0]
    flanks = [(x0, x1) for k, x0, x1, s in items if k == "flank"]
    units = [(x0, x1) for k, x0, x1, s in items if k == "units"]
    if len(flanks) != 2 or len(units) < 2:
        raise ValueError("compatible model: two outer flanks and two arms of units expected")
    tr = G.y_points(ax, 0)
    for x0, x1 in (flanks[0], flanks[-1]):
        ax.text((x0 + x1) / 2, -D.UNIT_H * D.MM_PT / 2 - 2.0, "flank", transform=tr, ha="center", va="top")
    x0, x1 = units[-1]
    ax.text((x0 + x1) / 2, D.UNIT_H * D.MM_PT / 2 + 2.0, "units head to tail", transform=tr, ha="center",
            va="bottom")


def build(d):
    rows = []
    fig, _ = fs.figure(fs.W2, H_MM, rows=0)
    sf_ab, sf_c = fs.subfigures(fig, 2, 1, height_ratios=[H_MM - 26, 26])
    feat = d["feat"]
    end = int(d["depth"][d["depth"].contig == CONTIG].bin_end.max())
    loc = fs.LocusFigure(sf_ab, 0, end)
    loc._heights.update(depth=ROWS_MM["depth"], genes=ROWS_MM["genes"])
    dax = depth_rows(loc, d, rows)
    unit = feat[feat.feature_type == "unit"].iloc[0]
    ulen = int(unit.end) - int(unit.start1) + 1
    loc.band(int(unit.start1) - 1, int(unit.end), fs.text.kb(ulen, 2).replace(" kb", "-kb") + " unit", colour=fs.N100)
    fl = feat[feat.feature_type == "flank_segment"]
    f0, f1 = int(fl.start1.min()), int(fl.end.max())
    loc.bracket(f0 - 1, f1, "flank")
    rows += [dict(panel="A", track="unit band", start=int(unit.start1), end=int(unit.end), length_bp=ulen),
             dict(panel="A", track="flank bracket", start=f0, end=f1)]
    cds = feat[feat.feature_type == "CDS_exon"].sort_values("start1")
    exons = tuple(zip(cds.start1.astype(int), cds.end.astype(int)))
    gax = loc.genes([fs.GeneModel("TSOL18", "18k", "+", exons)])
    rows += [dict(panel="A", track="gene", feature="TSOL18", start=a, end=b) for a, b in exons]
    pairs = principal_junctions(d, rows)
    # arcs by the module (fixed depth per class); the two classes that leave the contig as stubs of one length drawn
    # here, so that the unassembled stub 30 bp from the inverted arc's end shows its own line style below that end
    jax = loc.junctions([p for p in pairs if p[1] is not None], heading="Split-read junctions")
    loc._heights["junctions"] = ROWS_MM["junctions"]
    axes = loc.finish()
    D.lift_bracket_label(axes[0], "flank")
    tr = G.y_points_from_axes(jax, 1.0)
    for a_, b_, _lab, cls in pairs:
        if b_ is None:
            D._stub(jax, a_ / 1e3, STUB_MM, tr, kind=cls)
    fs.key(sf_ab, "JUNCTION", present=[p[3] for p in pairs], where="lower center", ncol=len(pairs))
    for ax in axes:
        fs.compact(ax, "track")
    ax_c, lays = draw_c(sf_c, d, rows)
    fs.compact(ax_c, "schematic")
    fig.draw_without_rendering()
    fig.set_layout_engine("none")
    D.glyphs_d(ax_c, lays)
    label_c(ax_c, lays)
    FB.small_panel(jax, shares_axis_with=dax[0])            # B hangs under A's position axis
    letters = fs.panel_letters([dax[0], jax, ax_c])
    x_left = min(t.get_position()[0] for t in letters)
    for t in letters:
        t.set_x(x_left)
    return fig, pd.DataFrame(rows)


def main():
    figio.require_report("reads_locus")      # read-based inputs (results/read_based/)
    fs.use()
    d = D.load_inputs()
    out = figio.outdir()
    fig, plotted = build(d)
    fs.save(fig, FIG_ID, data=plotted, outdir=out, colour_scale="FAMILY")
    figio.report(FIG_ID)


if __name__ == "__main__":
    figio.main_guard(main, FIG_ID)
