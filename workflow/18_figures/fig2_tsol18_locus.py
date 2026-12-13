#!/usr/bin/env python3
"""`locus`: the TSOL18 locus in T. solium (170 x 175 mm, FAMILY).

A  the contig that carries TSOL18 in each of the four T. solium assemblies (registry order): unit, partial unit and
   flank hits of the T. solium unit / flank probes on that contig, the TSOL18 model (exons in FAMILY colour), contig
   ends, contig length at the right; every contig turned so that TSOL18 is on the forward strand and aligned on its
   start. Assembled loci, not copy numbers.
B  depth per 200-bp window relative to single-copy depth along contig_01408 for the five interpretable libraries
   (one 12-mm row each, labels outside right), the unit band, the flank bracket with the range of the four
   libraries other than GA IIx, the GC row, the N positions of the assembly and the H69Y site in a row of their own,
   and the gene row (exon-intron glyphs of TSOL18 and TsM_000955400).
C  junctions of the split-read census below the same position axis, copies per haploid genome (95% interval) in one
   library (Peruvian genotype 1, HiSeq paired-end): arcs for junctions inside the contig at fixed depths of 6, 10 and
   14 mm, vertical stubs with the label directly below for junctions that leave the contig.
D  the arrangement compatible with every observable (two inverted arms of head-to-tail units, a flank at each outer
   end) and the alternative that fits the junction counts but is excluded by read linkage; outline and hatch only,
   not to scale; a block of complete units is two arrows around a break mark (no unit count).

Data only through figio (read-based inputs: the reads_locus report gate); drawing through figstyle.
Run from workflow/18_figures:  FIG_DRAFT=1 nice -n 10 python -B fig2_tsol18_locus.py
"""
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

FIG_KEY = "locus"
FIG_ID = figio.product_id(FIG_KEY)
FIG = FIG_ID
S = fs.semantics
CONTIG = "pathogen_TSM_contig_01408"
REF_LIBRARY = "SRR646564"            # the library whose junction copies are printed (named on the panel)
TSOL = list(fs.ASSEMBLY)             # registry order: tsol_wbps, tsol_mex, tsol_hua, tsol_pun
MM_PT = 72 / 25.4
UNIT_PROBE, FLANK_PROBE = "tsol_unit", "tsol_flank"
STATUS_WORDS = {"compatible, not resolved": "compatible",       # 'arm sizes and order not resolved': legend
                "census-compatible, excluded by linkage": "excluded by\nread linkage"}
JUNCTION_HEADING = "Junction copies per haploid genome (95% interval)"
# arc depths (mm below the contig baseline in panel C) and stub heights (mm above the baseline)
ARC_DEPTH_MM = (5.5, 14.5)
STUB_HEIGHT_MM = (4.3, 8.8)
C_BASE_MM = 13.8                     # contig baseline (mm below top of panel C axes)
# heights of the sub-figures (mm): strip, locus (depth ... junctions + key), arrangement
H_TOTAL = 210
H_A, H_D = 22, 32


def short_contig(c):
    return str(c).replace("pathogen_TSM_", "")


def cp_text(v, lo, hi):
    """copies per haploid genome with the 95% interval, two decimals (values of the plotted data)"""
    return f"{fs.num(float(v), 2)} ({fs.num(float(lo), 2)}–{fs.num(float(hi), 2)})"


def exons_of(s):
    """'1843-1894,2088-2393' -> ((1843, 1894), (2088, 2393))"""
    out = []
    for part in str(s).split(","):
        a, b = part.split("-")
        out.append((int(a), int(b)))
    return tuple(sorted(out))


# ============================================================================================ inputs
def load_inputs():
    d = dict(
        depth=figio.load("tsol18_locus_depth"),
        feat=figio.load("tsol18_locus_features"),
        arcs=figio.load("tsol18_junction_arcs"),
        census=figio.load("tsol18_junction_census"),
        schem=figio.load("tsol18_models_schematic"),
        members=figio.load("family_member_table"),
        models=figio.load("model_selection"),
        asm=figio.load("assembly_completeness_tsol"),
        loci=figio.load("family_loci_membership"),
        hits=figio.load("xsp18k_unit_hits"),
        copies=figio.load("type18_16_copies"),
        cn=figio.load("copy_number_named_loci"),
    )
    return d


# ============================================================================================ geometry helpers
def per_mm(ax):
    """data units of x per mm of the axes (after a layout pass)"""
    w_mm = fs.axes_size_mm(ax)[0]
    lo, hi = ax.get_xlim()
    return abs(hi - lo) / w_mm


def arrow(ax, x0, x1, row, strand, *, h_mm, face, edge=fs.INK, hatch=None, head_mm=1.2, body=0.62, zorder=3):
    """outline arrow from x0 to x1 (data), pointing along `strand` ('+' right, '-' left), physical height h_mm"""
    tr = G.y_points(ax, row)
    hh = h_mm * MM_PT / 2
    bb = hh * body
    hl = min(head_mm * per_mm(ax), (x1 - x0))
    if strand == "+":
        pts = [(x0, -bb), (x1 - hl, -bb), (x1 - hl, -hh), (x1, 0), (x1 - hl, hh), (x1 - hl, bb), (x0, bb)]
    else:
        pts = [(x1, -bb), (x0 + hl, -bb), (x0 + hl, -hh), (x0, 0), (x0 + hl, hh), (x0 + hl, bb), (x1, bb)]
    p = Polygon(pts, closed=True, facecolor=face, edgecolor=edge, linewidth=fs.LW_HAIR, hatch=hatch,
                transform=tr, zorder=zorder, joinstyle="miter")
    ax.add_patch(p)
    return p


def box(ax, x0, x1, row, *, h_mm, face=fs.WHITE, edge=fs.INK, hatch=None, zorder=3):
    tr = G.y_points(ax, row)
    h = h_mm * MM_PT
    p = Rectangle((x0, -h / 2), x1 - x0, h, facecolor=face, edgecolor=edge, linewidth=fs.LW_HAIR, hatch=hatch,
                  transform=tr, zorder=zorder)
    ax.add_patch(p)
    return p


def glyph_handles():
    """key handles of the unit / flank glyphs (the same in A and D)"""
    return dict(
        unit=Rectangle((0, 0), 1, 1, facecolor=fs.N300, edgecolor=fs.INK, linewidth=fs.LW_HAIR,
                       label="complete unit (arrow: orientation)"),
        partial=Rectangle((0, 0), 1, 1, facecolor=fs.WHITE, edgecolor=fs.INK, linewidth=fs.LW_HAIR,
                          label="partial unit"),
        flank=Rectangle((0, 0), 1, 1, facecolor=fs.WHITE, edgecolor=fs.INK, linewidth=fs.LW_HAIR, hatch="////",
                        label="flank"),
    )


UNIT_H, PARTIAL_H, FLANK_H = 2.6, 2.6, 2.0      # glyph heights (mm)
END_MARK = dict(marker="|", markersize=2 * fs.MS, markeredgewidth=fs.LW_DATA, color=fs.INK)
SPACER_HATCH = "...."
BREAK_MARK = dict(marker=r"$//$", markersize=2 * fs.MS, markeredgewidth=0, color=fs.INK)


# ============================================================================================ panel A
def data_a(d):
    """the contig carrying the one 18K locus of each assembly, oriented with TSOL18 forward, x = kb from TSOL18 start"""
    loci, hits, copies = d["loci"], d["hits"], d["copies"]
    cp = copies[copies.assembly_tag.isin(TSOL)].set_index(["assembly_tag", "type"])
    mem = loci[loci.tag.isin(TSOL) & loci.in_union.astype(str).eq("True")]
    h = hits[hits.method.str.startswith("minimap2") & hits.probe.isin([UNIT_PROBE, FLANK_PROBE])]
    rows = []
    for tag in TSOL:
        if int(cp.loc[(tag, "18K"), "n_genome_loci"]) != 1:
            raise ValueError(f"{tag}: {cp.loc[(tag, '18K'), 'n_genome_loci']} assembled 18K loci (one expected)")
        loc = mem[(mem.tag == tag) & (mem.named_type_call.astype(str) == "18K")]
        if len(loc) != 1:
            raise ValueError(f"{tag}: {len(loc)} 18K loci in the membership table")
        L = loc.iloc[0]
        clen = int(L.contig_len)
        flip = L.strand == "-"

        def X(p, flip=flip, L=L, clen=clen):
            """kb from the start of TSOL18 on the orientation with TSOL18 forward"""
            return ((clen - p + 1) - (clen - int(L.end) + 1)) / 1e3 if flip else (p - int(L.start)) / 1e3

        def S_(s, flip=flip):
            return s if not flip else ("-" if s == "+" else "+")
        x0, x1 = sorted((X(1), X(clen)))
        rows.append(dict(panel="A", assembly_tag=tag, assembly=fs.ASSEMBLY[tag].label, element="contig",
                         contig=short_contig(L.contig), contig_length_bp=clen, x_start_kb=x0, x_end_kb=x1,
                         drawn_reversed=flip))
        hh = h[(h.genome == tag) & (h.contig == L.contig)]
        for r in hh.itertuples():
            kind = ("flank" if r.probe == FLANK_PROBE else
                    "unit" if str(r.unit_class).startswith("unit-length") else "partial unit")
            a, b = sorted((X(int(r.t_start)), X(int(r.t_end))))
            rows.append(dict(panel="A", assembly_tag=tag, assembly=fs.ASSEMBLY[tag].label, element=kind,
                             contig=short_contig(L.contig), start=int(r.t_start), end=int(r.t_end),
                             strand_drawn=S_(r.strand), x_start_kb=a, x_end_kb=b, probe=r.probe,
                             probe_start=int(r.q_start), probe_end=int(r.q_end), identity=float(r.identity),
                             hit_class=r.unit_class))
        for a_, b_ in exons_of(L.model_exons):
            a, b = sorted((X(a_), X(b_)))
            rows.append(dict(panel="A", assembly_tag=tag, assembly=fs.ASSEMBLY[tag].label, element="TSOL18 exon",
                             contig=short_contig(L.contig), start=a_, end=b_, strand_drawn="+", x_start_kb=a,
                             x_end_kb=b, family=fs.family_of("18K").label))
    return pd.DataFrame(rows)


def draw_a(sf, da):
    ax = sf.subplots()
    n = len(TSOL)
    ax.set_ylim(n - 0.45, -0.55)
    ax.set_yticks(range(n))
    ax.set_yticklabels([fs.ASSEMBLY[t].label for t in TSOL])
    ax.tick_params(axis="y", length=0)
    ax.set_xticks([])
    for s_ in ax.spines.values():
        s_.set_visible(False)
    cont = da[da.element == "contig"]
    lo, hi = float(cont.x_start_kb.min()), float(cont.x_end_kb.max())
    ax.set_xlim(lo - 0.3, hi + 0.3)
    for i, tag in enumerate(TSOL):
        c = cont[cont.assembly_tag == tag].iloc[0]
        ax.plot([c.x_start_kb, c.x_end_kb], [i, i], color=fs.INK, linewidth=fs.LW_AXIS, solid_capstyle="butt",
                zorder=1)
        tr = G.y_points(ax, i)
        ax.plot([c.x_start_kb, c.x_end_kb], [i, i], linestyle="none", **END_MARK, zorder=4)
        ax.annotate(fs.kb(int(c.contig_length_bp), 1), (c.x_end_kb, i), xytext=(5, 0), textcoords="offset points",
                    ha="left", va="center", color=fs.N700)
    head = fs.row_heading(ax, r"Contigs with $\mathbfit{TSOL18}$", dy_pt=3.0)
    ax.annotate("(assembled loci, not copy numbers)", (1, 0), xycoords=head, xytext=(4, 0),
                textcoords="offset points", ha="left", va="bottom", color=fs.N700)
    return ax


def glyphs_a(ax, da):
    """arrows and exons after the layout (arrow heads in mm)"""
    for i, tag in enumerate(TSOL):
        g = da[da.assembly_tag == tag]
        for r in g[g.element == "flank"].itertuples():
            arrow(ax, r.x_start_kb, r.x_end_kb, i, r.strand_drawn, h_mm=FLANK_H, face=fs.WHITE, hatch="////",
                  zorder=2.5)
        for r in g[g.element.isin(["unit", "partial unit"])].itertuples():
            arrow(ax, r.x_start_kb, r.x_end_kb, i, r.strand_drawn, h_mm=UNIT_H,
                  face=fs.N300 if r.element == "unit" else fs.WHITE, zorder=3)
        ex = g[g.element == "TSOL18 exon"].sort_values("x_start_kb")
        tr = G.y_points(ax, i)
        ax.plot([ex.x_start_kb.min(), ex.x_end_kb.max()], [0, 0], transform=tr, color=fs.INK, linewidth=fs.LW_HAIR,
                zorder=3.5)
        wmin = 0.3 * per_mm(ax)                 # no exon narrower than 0.3 mm
        for r in ex.itertuples():
            a, b = r.x_start_kb, max(r.x_end_kb, r.x_start_kb + wmin)
            fs.family_cell(ax, a, -0.7 * MM_PT, b - a, 1.4 * MM_PT, "18K", transform=tr, zorder=4)


def key_a(sf):
    h = glyph_handles()
    hs = [h["unit"], h["partial"], h["flank"], fs.family_handle("18K"),
          Line2D([], [], linestyle="none", label="contig end", **END_MARK)]
    hs[3].set_label(fs.gene("TSOL18") + " coding exons (18K type)")
    return fs.legend(sf, hs, where="right center", ncol=1)


# ============================================================================================ panel B
def depth_rows(loc, d, rows):
    dep = d["depth"]
    libs = list(S.FIVE_INTERPRETABLE)
    dep = dep[(dep.contig == CONTIG) & dep.library.isin(libs)].copy()
    # one y range for every depth row, one unit above the highest window (room for the GA IIx note; the tick rule
    # of the module gives 0, 4, 8 either way)
    ymax = float(np.ceil(dep.ratio_gc_corrected.max())) + 1.0
    axes = {}
    for acc in libs:
        g = dep[dep.library == acc].sort_values("bin_start1")
        mid = (g.bin_start1.to_numpy() + g.bin_end.to_numpy()) / 2.0
        y = g.ratio_gc_corrected.to_numpy()
        x = np.r_[g.bin_start1.iloc[0] - 1, mid, g.bin_end.iloc[-1]]
        yy = np.r_[y[0], y, y[-1]]
        win = int(g.bin_end.iloc[1] - g.bin_start1.iloc[1] + 1)
        axes[acc] = loc.depth(acc, x, yy, ymax=ymax, window_bp=win)
        rows += [dict(panel="B", track="depth", library=acc, library_label=fs.library_label(acc),
                      start=int(r.bin_start1), end=int(r.bin_end), window_bp=win,
                      depth_relative_to_single_copy=float(r.ratio_gc_corrected), gc_fraction=float(r.gc_bin))
                 for r in g.itertuples()]
    return dep, axes, ymax


def flank_range(d, rows):
    """copies per haploid genome of the flank 5,364-18,098 in the four libraries other than GA IIx (the values of
    the copy-number table; # HANDOVER: flank range key -- read from copy_number_named_loci until the canonical key
    exists); the GA IIx value is recorded, never the end of the range"""
    # HANDOVER: flank range key (canonical key of the integration lead); until then the flank row of the copy-number
    # table that Table 2 reads
    cn = d["cn"]
    r = cn[cn.target_id.astype(str).str.startswith("UNIT|TSOL18_downstream|")]
    if len(r) != 1:
        raise ValueError(f"{len(r)} flank rows in copy_number_named_loci")
    r = r.iloc[0]
    vals = {}
    for acc in S.FIVE_INTERPRETABLE:
        v = float(r[f"ratio_{acc}"])
        gaiix = S.LIBRARY[acc].note.startswith("GC-linked")
        vals[acc] = v
        rows.append(dict(panel="B", track="flank copies (bracket)", library=acc, library_label=fs.library_label(acc),
                         start=int(r.start0) + 1, end=int(r.end), copies_per_haploid_genome=v,
                         in_bracket_range=not gaiix))
    four = [v for a, v in vals.items() if not S.LIBRARY[a].note.startswith("GC-linked")]
    if len(four) != 4:
        raise ValueError("flank range: four libraries other than GA IIx expected")
    return min(four), max(four)


def site_row(loc, d, rows):
    """N positions of the assembly and the H69Y site in a row of their own above the gene row (A-034)"""
    feat = d["feat"]
    loc._heights["sites"] = 2.6
    ax = loc._new("sites")
    ax.set_ylim(0, 1)
    ax.set_yticks([])
    ax.spines["left"].set_visible(False)
    tr = G.y_points_from_axes(ax, 0.0)
    ns = feat[feat.feature_type == "N_in_assembly"].sort_values("start1")
    for p in ns.start1:
        ax.plot([p / 1e3, p / 1e3], [1.2, 1.2 + 2.0 * MM_PT], transform=tr, color=fs.INK, linewidth=fs.LW_AXIS,
                solid_capstyle="butt", zorder=4)
    rows += [dict(panel="B", track="N in the assembled contig", start=int(r.start1), end=int(r.end), note=r.note)
             for r in ns.itertuples()]
    t = ax.text(4.0, 0.5, "N in the assembly", transform=G.x_points_from_axes(ax, 1.0, y_data=False), ha="left",
                va="center", clip_on=False)
    t._fs_row_label = True
    h = feat[feat.feature_type == "variant_site"].iloc[0]
    hx = int(h.start1) / 1e3
    fs.dots(ax, hx, 0.45, marker="v", colour=fs.INK, size=fs.MS)
    fs.direct_label(ax, hx, 0.45, str(h.label), dx_pt=-4)
    rows.append(dict(panel="B", track="variant site", feature=str(h.label), start=int(h.start1), end=int(h.end)))
    return ax


def gene_row(loc, d, rows):
    feat, members, models = d["feat"], d["members"], d["models"]
    ms = models[(models.contig == CONTIG) & (models.row_type == "gene")]
    mem = members[(members.row_type == "gene") & (members.contig == CONTIG)].set_index("gene_id")
    gms = []
    for r in ms.sort_values("cds_exons").itertuples():
        m = mem.loc[r.gene_id]
        fam = m.named_type
        if str(fam) == "divergent_unnamed":
            fam = "divergent_" + str(m.nearest_named_type).split("_")[0].lower()
        ex = exons_of(r.cds_exons)
        name = m.corrected_name if str(m.corrected_name) == "TSOL18" else r.gene_id
        gms.append(fs.GeneModel(name, fam, r.strand, ex))
        for a, b in ex:
            rows.append(dict(panel="B", track="gene", feature=name, gene_id=r.gene_id, start=a, end=b,
                             strand=r.strand, family=fs.family_of(fam).label, model=r.model_selected))
    # the curated TSOL18 exons of the selected model equal the CDS exons of the locus features
    cds = feat[feat.feature_type == "CDS_exon"].sort_values("start1")
    t18 = [g for g in gms if g.name == "TSOL18"][0]
    if tuple(zip(cds.start1.astype(int), cds.end.astype(int))) != t18.exons:
        raise ValueError("TSOL18 exons differ between model_selection and the locus features")
    gax = loc.genes(gms)
    for t in gax.texts:                                # class of the divergent model as a direct label (A-034)
        if t.get_text().startswith("TsM_"):
            g = [m for m in gms if m.name == t.get_text()][0]
            t.set_text(t.get_text() + "\n" + fs.family_of(g.family).label)
            t.set_linespacing(1.05)
    return gax


def bc_panels(sf, d, rows):
    feat = d["feat"]
    dep = d["depth"]
    end = int(dep[dep.contig == CONTIG].bin_end.max())
    loc = fs.LocusFigure(sf, 0, end)
    loc._heights.update(depth=12.0, gc=8.0, genes=7.5)
    dep5, depth_axes, ymax = depth_rows(loc, d, rows)
    unit = feat[feat.feature_type == "unit"].iloc[0]
    ulen = int(unit.end) - int(unit.start1) + 1
    loc.band(int(unit.start1) - 1, int(unit.end), fs.text.kb(ulen, 2).replace(" kb", "-kb") + " unit",
             colour=fs.N100)
    rows.append(dict(panel="B", track="unit band", start=int(unit.start1), end=int(unit.end), length_bp=ulen))
    lo, hi = flank_range(d, rows)
    fl = feat[feat.feature_type == "flank_segment"]
    f0, f1 = int(fl.start1.min()), int(fl.end.max())
    # short label (light pass): the library set of the range is named in the legend
    loc.bracket(f0 - 1, f1, f"flank, {fs.num(lo, 1)}–{fs.num(hi, 1)}× depth")
    rows.append(dict(panel="B", track="flank bracket", start=f0, end=f1, range_lo=lo, range_hi=hi))
    # GC row: GC of each window (a property of the sequence; one library's windows)
    g0 = dep5[dep5.library == S.FIVE_INTERPRETABLE[0]].sort_values("bin_start1")
    mid = (g0.bin_start1.to_numpy() + g0.bin_end.to_numpy()) / 2.0
    gcv = g0.gc_bin.to_numpy()
    asm = d["asm"]
    genome_gc = float(asm[asm.genome == "tsol_wbps"].gc_pct.iloc[0]) / 100.0
    loc.gc(np.r_[g0.bin_start1.iloc[0] - 1, mid, g0.bin_end.iloc[-1]], np.r_[gcv[0], gcv, gcv[-1]],
           genome_mean=genome_gc)
    rows.append(dict(panel="B", track="genome mean GC (WBPS19)", gc_fraction=genome_gc))
    site_row(loc, d, rows)
    gene_row(loc, d, rows)
    # GA IIx: the GC-linked excess, in its row over the flank
    ga = [a for a in S.FIVE_INTERPRETABLE if S.LIBRARY[a].note.startswith("GC-linked")][0]
    xa = (f0 + (f1 - f0) * 0.5) / 1e3
    # "GC-linked excess at this locus" (GA IIx row): legend text (light pass)
    del xa
    jax = loc.junctions([])
    return loc, jax, depth_axes, ymax


def lift_bracket_label(ax, label_start):
    """the bracket label of LocusFigure.bracket stands 1 pt above its line, which the raster test counts as
    touching (descenders of '(' and ')'): 1 pt higher"""
    for t in ax.texts:
        if t.get_text().startswith(label_start):
            x, y = t.get_position()
            t.set_position((x, y + 1.0))


# ============================================================================================ panel C
def junction_values(d, rows):
    arcs = d["arcs"]
    a = arcs[(arcs.evidence == "split_reads") & arcs.library.isin(list(S.FIVE_INTERPRETABLE))]
    for r in a.itertuples():
        rows.append(dict(panel="C", junction_id=r.junction_id, junction_class=r.junction_class, library=r.library,
                         library_label=fs.library_label(r.library), start=int(r.from_pos),
                         to_contig=short_contig(r.to_contig), to_pos=(None if pd.isna(r.to_pos) else int(r.to_pos)),
                         orientation=r.orientation, evidence="split reads", templates=int(r.reads),
                         copies=float(r.copies), copies_lo95=float(r.copies_lo95), copies_hi95=float(r.copies_hi95),
                         kmer_copies=r.kmer_copies, printed=(r.library == REF_LIBRARY)))
    # the read-pair value of the head-to-tail junction in the printed library (legend)
    c = d["census"]
    rp = c[(c.junction_id == "HT") & (c.library == REF_LIBRARY) & (c.evidence_type == "read_pairs")]
    for r in rp.itertuples():
        rows.append(dict(panel="C", junction_id="HT", junction_class="HT", library=r.library,
                         library_label=fs.library_label(r.library), evidence="read pairs", templates=int(r.n),
                         copies=float(r.copies), copies_lo95=float(r.copies_lo95), copies_hi95=float(r.copies_hi95),
                         printed=False))
    # HANDOVER: junction copies canonical (tsol18_junction_arcs until the canonical keys exist)
    return a[a.library == REF_LIBRARY].set_index("junction_id")


def _arc_path(ax, x0, x1, depth_mm, kind, tr):
    from matplotlib.patches import PathPatch
    from matplotlib.path import Path as MPath
    lv = S.level("JUNCTION", kind)
    dpt = depth_mm * MM_PT
    path = MPath([(x0, -0.5), (x0, -dpt * 1.33), (x1, -dpt * 1.33), (x1, -0.5)],
                 [MPath.MOVETO, MPath.CURVE4, MPath.CURVE4, MPath.CURVE4])
    ax.add_patch(PathPatch(path, facecolor="none", edgecolor=lv.colour, linewidth=fs.LW_CTX, linestyle=lv.linestyle,
                           transform=tr, zorder=3, clip_on=False))


def _stub_up(ax, x, height_mm, tr, kind="other_contig"):
    lv = S.level("JUNCTION", kind)
    ax.plot([x, x], [0.5, height_mm * MM_PT], transform=tr, color=lv.colour, linewidth=fs.LW_CTX,
            linestyle=lv.linestyle, clip_on=False, zorder=3, solid_capstyle="butt")


def draw_c(jax, ref, axis_ax):
    """Split-read junctions on the exact x-axis of panel B.

    A thin contig baseline runs across 0..end kb (with unlabelled ticks matching panel B).
    - Internal arcs (head-to-tail, inverted flank-unit) hang BELOW the baseline at two fixed depths
      (5.5 and 14.5 mm), each value centred directly under its apex on two aligned baselines.
    - Point/exit junctions (unit-to-flank, to unassembled sequence, to another contig) stand ABOVE
      the baseline as vertical stubs at two fixed heights (4.5 and 9.8 mm), with labels on two
      aligned baselines (zero line crossings, zero collisions).
    - The panel heading and library name sit left-aligned on the title line above the panel.
    """
    from matplotlib.transforms import ScaledTranslation
    fig = jax.get_figure(root=True)
    # Transform: x in data kb, y in points measured from the contig baseline (C_BASE_MM below top of jax)
    tr = G.y_points_from_axes(jax, 1.0) + ScaledTranslation(0, -C_BASE_MM / 25.4, fig.dpi_scale_trans)
    k = 1e3
    lo, hi = jax.get_xlim()
    # Contig baseline and matching tick marks at panel B's major x ticks
    jax.plot([lo, hi], [0.0, 0.0], transform=tr, color=fs.N500, linewidth=fs.LW_AXIS,
             solid_capstyle="butt", clip_on=False, zorder=2)
    for tk in axis_ax.get_xticks():
        if lo - 1e-6 <= tk <= hi + 1e-6:
            jax.plot([tk, tk], [-1.5, 1.5], transform=tr, color=fs.N500, linewidth=fs.LW_AXIS,
                     solid_capstyle="butt", clip_on=False, zorder=2)

    # --- BELOW baseline: internal arcs on 2 aligned baselines ---
    # Row B1 (depth 5.5 mm): HT and inner inverted junction INV_5061
    r_ht = ref.loc["HT"]
    x0, x1 = sorted((r_ht.to_pos / k, r_ht.from_pos / k))
    _arc_path(jax, x0, x1, ARC_DEPTH_MM[0], "head_to_tail", tr)
    jax.text((x0 + x1) / 2, -ARC_DEPTH_MM[0] * MM_PT - 1.5,
             cp_text(r_ht.copies, r_ht.copies_lo95, r_ht.copies_hi95),
             transform=tr, ha="center", va="top", clip_on=False, zorder=4)

    r5 = ref.loc["INV_5061"]
    a5, b5 = sorted((r5.from_pos / k, r5.to_pos / k))
    _arc_path(jax, a5, b5, ARC_DEPTH_MM[0], "inverted", tr)
    jax.text((a5 + b5) / 2, -ARC_DEPTH_MM[0] * MM_PT - 1.5,
             cp_text(r5.copies, r5.copies_lo95, r5.copies_hi95),
             transform=tr, ha="center", va="top", clip_on=False, zorder=4)

    # Row B2 (depth 14.5 mm): outer inverted junction INV_4610
    r4 = ref.loc["INV_4610"]
    a4, b4 = sorted((r4.from_pos / k, r4.to_pos / k))
    _arc_path(jax, a4, b4, ARC_DEPTH_MM[1], "inverted", tr)
    jax.text((a4 + b4) / 2, -ARC_DEPTH_MM[1] * MM_PT - 1.5,
             cp_text(r4.copies, r4.copies_lo95, r4.copies_hi95),
             transform=tr, ha="center", va="top", clip_on=False, zorder=4)

    # --- ABOVE baseline: point and exit junctions on 2 aligned baselines ---
    # Unit-to-flank (5.364 kb): short stub to Upper Row 2 (STUB_HEIGHT_MM[0])
    r_ef = ref.loc["EF"]
    xm = (r_ef.from_pos + r_ef.to_pos) / 2 / k
    _stub_up(jax, xm, STUB_HEIGHT_MM[0], tr, kind="unit_to_flank")
    jax.text(xm, STUB_HEIGHT_MM[0] * MM_PT + 1.5,
             cp_text(r_ef.copies, r_ef.copies_lo95, r_ef.copies_hi95),
             transform=tr, ha="center", va="bottom", clip_on=False, zorder=4)

    # Unassembled at 9,235 bp: tall stub to Upper Row 1 (STUB_HEIGHT_MM[1])
    s9 = ref.loc["SPACER_9235"]
    x9 = s9.from_pos / k
    _stub_up(jax, x9, STUB_HEIGHT_MM[1], tr, kind="unassembled")
    jax.text(x9, STUB_HEIGHT_MM[1] * MM_PT + 1.5,
             "unassembled " + cp_text(s9.copies, s9.copies_lo95, s9.copies_hi95),
             transform=tr, ha="center", va="bottom", clip_on=False, zorder=4)

    # Unassembled at 10,859 bp: short stub to Upper Row 2 (STUB_HEIGHT_MM[0]), left-aligned from stub
    s10 = ref.loc["SPACER_10859"]
    x10 = s10.from_pos / k
    _stub_up(jax, x10, STUB_HEIGHT_MM[0], tr, kind="unassembled")
    jax.text(x10, STUB_HEIGHT_MM[0] * MM_PT + 1.5,
             "unassembled " + cp_text(s10.copies, s10.copies_lo95, s10.copies_hi95),
             transform=tr, ha="left", va="bottom", clip_on=False, zorder=4)

    # Contig-end junctions at 18,098 bp: dotted stub up to Upper Row 1, paired labels in the right margin
    e97, e89 = ref.loc["END_05397"], ref.loc["END_05389"]
    xe = e97.from_pos / k
    _stub_up(jax, xe, STUB_HEIGHT_MM[1], tr, kind="other_contig")
    tr_end = (G.pt_transform(fig)
              + ScaledTranslation(1.0, 1.0, jax.transAxes)
              + ScaledTranslation(0, -C_BASE_MM / 25.4, fig.dpi_scale_trans))
    lines = [short_contig(e97.to_contig), cp_text(e97.copies, e97.copies_lo95, e97.copies_hi95),
             short_contig(e89.to_contig) + (", reversed" if e89.orientation == "inverted" else ""),
             cp_text(e89.copies, e89.copies_lo95, e89.copies_hi95)]
    # Top pair aligned near top of stub; second pair below it (one text per line so '_' never touches digits)
    y_end = STUB_HEIGHT_MM[1] * MM_PT + 1.5
    for k_, ln in enumerate(lines):
        jax.text(4.0, y_end, ln, transform=tr_end, ha="left", va="top", clip_on=False, zorder=4)
        y_end -= 9.8 + (1.0 if "_" in ln else 0.0) + (4.0 if k_ == 1 else 0.0)

    # Heading (left-aligned with panel) + library name on the same title line (baseline aligned with panel letter C)
    hd = fs.row_heading(jax, JUNCTION_HEADING, dy_pt=4.0)
    lib = jax.annotate("— " + S.library_label(REF_LIBRARY, two_lines=False), (1, 0), xycoords=hd, xytext=(4, 0),
                       textcoords="offset points", ha="left", va="bottom", color=fs.N700, annotation_clip=False)
    lib._fs_row_label = True
    # Everything inside the junction row is positioned in physical points; exclude from layout engine
    for a in list(jax.patches) + list(jax.lines) + [t for t in jax.texts if t not in (hd, lib)]:
        a.set_in_layout(False)
    return hd


# ============================================================================================ panel D
W_UNIT, W_BREAK, W_FLANK, W_CONTIG, W_UNK, W_PIECE, W_GAP, W_PART = 7.5, 2.6, 8.5, 9.5, 2.8, 1.4, 4.0, 2.6


def layout_model(g):
    """piece sequence of one model -> drawable items (not to scale; a block of units = arrow, break, arrow)"""
    items, x = [], 0.0
    pieces = list(g.itertuples())
    i = 0
    while i < len(pieces):
        p = pieces[i]
        if p.piece == "U":
            j = i
            while j < len(pieces) and pieces[j].piece == "U" and pieces[j].strand == p.strand:
                j += 1
            items.append(("units", x, x + 2 * W_UNIT + W_BREAK, p.strand))
            x += 2 * W_UNIT + W_BREAK
            i = j
            continue
        if p.piece == "UNK":
            if items and items[-1][0] == "unknown":
                x += W_GAP
            items.append(("unknown", x, x + W_UNK, p.strand))
            x += W_UNK
        elif str(p.piece).startswith("Ue"):
            items.append(("partial unit end", x, x + W_PART, p.strand))
            x += W_PART
        elif p.piece == "F":
            items.append(("flank", x, x + W_FLANK, p.strand))
            x += W_FLANK
        elif str(p.piece).startswith("Fp"):
            items.append(("flank piece", x, x + W_PIECE, p.strand))
            x += W_PIECE
        elif p.piece == "SP":
            items.append(("spacer", x, x + W_PIECE, p.strand))
            x += W_PIECE
        elif str(p.piece).startswith("X"):
            items.append(("continuing contig", x, x + W_CONTIG, p.strand))
            x += W_CONTIG
        else:
            raise ValueError(f"unknown schematic piece {p.piece!r}")
        i += 1
    return items, x


def data_d(d):
    schem = d["schem"]
    shown = schem[schem.label.isin(list(STATUS_WORDS))]
    keep = []
    for fam, g in shown.groupby("family", sort=False):        # one drawing per family; N is never drawn
        ns = sorted(g.complete_units_N.unique())
        keep.append(g[g.complete_units_N == ns[len(ns) // 2]])
    shown = pd.concat(keep)
    order = list(STATUS_WORDS)
    fams = sorted(shown.family.unique(), key=lambda f: order.index(shown[shown.family == f].label.iloc[0]))
    return [(f, shown[shown.family == f].sort_values("element")) for f in fams]


def draw_d(sf, models, rows):
    ax = sf.subplots()
    ax.axis("off")
    lays = []
    for f, g in models:
        items, w = layout_model(g)
        lays.append((f, g, items, w))
    total = max(w for *_, w in lays)
    ax.set_xlim(-0.5, total + 0.5)
    ax.set_ylim(len(lays) - 0.5, -0.5)
    for k, (f, g, items, w) in enumerate(lays):
        status = STATUS_WORDS[g.label.iloc[0]]
        t = ax.text(0.0, k, status, transform=G.x_points_from_axes(ax, 0.0), ha="left", va="center",
                    linespacing=1.05)
        t._fs_row_label = True
        for kind, x0, x1, strand in items:
            rows.append(dict(panel="D", model=g.model.iloc[0], status=status.replace("\n", " "), glyph=kind,
                             strand=strand, x0_schematic=round(x0, 2), x1_schematic=round(x1, 2)))
    return ax, lays


def glyphs_d(ax, lays):
    for k, (f, g, items, w) in enumerate(lays):
        row = k
        for kind, x0, x1, strand in items:
            if kind == "units":
                arrow(ax, x0, x0 + W_UNIT, row, strand, h_mm=UNIT_H, face=fs.N300)
                tr = G.y_points(ax, row)
                xa, xb = x0 + W_UNIT, x0 + W_UNIT + W_BREAK
                ax.plot([xa, xb], [0, 0], transform=tr, color=fs.INK, linewidth=fs.LW_AXIS, zorder=2,
                        solid_capstyle="butt")
                ax.plot([(xa + xb) / 2], [row], linestyle="none", zorder=4, **BREAK_MARK)
                arrow(ax, x1 - W_UNIT, x1, row, strand, h_mm=UNIT_H, face=fs.N300)
            elif kind == "partial unit end":
                arrow(ax, x0, x1, row, strand, h_mm=PARTIAL_H, face=fs.WHITE, head_mm=0.9)
            elif kind == "flank":
                arrow(ax, x0, x1, row, strand, h_mm=FLANK_H, face=fs.WHITE, hatch="////", zorder=2.5)
            elif kind == "flank piece":
                box(ax, x0, x1, row, h_mm=1.3, hatch="////")
            elif kind == "spacer":
                box(ax, x0, x1, row, h_mm=1.3, hatch=SPACER_HATCH)
            elif kind == "continuing contig":
                box(ax, x0, x1, row, h_mm=1.5, face=fs.N100)
            elif kind == "unknown":
                tr = G.y_points(ax, row)
                ax.plot([x0, x1], [0, 0], transform=tr, color=fs.INK, linewidth=fs.LW_AXIS, linestyle=(0, (1, 1.5)),
                        zorder=2)


def key_d(sf):
    h = glyph_handles()
    brk = Line2D([], [], linestyle="none", label="more complete units (number not drawn)", **BREAK_MARK)
    # the unit, partial-unit and flank glyphs are keyed once, beside A (light pass: no repeated entries)
    hs = [brk,
          Rectangle((0, 0), 1, 1, facecolor=fs.WHITE, edgecolor=fs.INK, linewidth=fs.LW_HAIR, hatch=SPACER_HATCH,
                    label="spacer"),
          Rectangle((0, 0), 1, 1, facecolor=fs.N100, edgecolor=fs.INK, linewidth=fs.LW_HAIR,
                    label="continuing contig"),
          Line2D([], [], color=fs.INK, linewidth=fs.LW_AXIS, linestyle=(0, (1, 1.5)), label="sequence not known")]
    return fs.legend(sf, hs, where="lower center", ncol=4)


# ============================================================================================ layout
JUNCTION_MM = 32.0
ROW_GAP_MM = 0.8


def mm_of(sf, y_px):
    """display y (px) -> mm above the bottom of sub-figure sf"""
    fig = sf.get_figure(root=True)
    return (y_px - sf.bbox.y0) / fig.dpi * 25.4


def stack(sf, axes, heights, gaps, *, top_mm):
    """place `axes` top to bottom in sub-figure sf: heights and following gaps in mm, the first axes top_mm below
    the sub-figure top; x as laid out. Returns the bottom of the last axes (mm above the sub-figure bottom)."""
    fig = sf.get_figure(root=True)
    H = sf.bbox.height / fig.dpi * 25.4
    y = H - top_mm
    if not (len(axes) == len(heights) == len(gaps)):
        raise ValueError("stack(): one height and one gap per axes")
    for ax, h, g in zip(axes, heights, gaps):
        pos = ax.get_position()
        y0 = y - h
        ax.set_position([pos.x0, y0 / H, pos.width, h / H])
        y = y0 - g
    return y + gaps[-1]


# ============================================================================================ build
def build(d):
    rows = []
    fig, _ = fs.figure(fs.W2, H_TOTAL, rows=0)
    sf_a, sf_bc, sf_d = fs.subfigures(fig, 3, 1, height_ratios=[H_A, H_TOTAL - H_A - H_D, H_D])
    # A
    da = data_a(d)
    ax_a = draw_a(sf_a, da)
    key_a(sf_a)
    # B, C
    loc, jax, depth_axes, ymax = bc_panels(sf_bc, d, rows)
    ref = junction_values(d, rows)
    loc._heights["junctions"] = JUNCTION_MM
    axes_bc = loc.finish()
    lift_bracket_label(axes_bc[0], "flank,")
    fs.key(sf_bc, "JUNCTION", present=["head_to_tail", "unit_to_flank", "inverted", "other_contig", "unassembled"],
           where="lower center", ncol=5)
    # D
    models = data_d(d)
    ax_d, lays = draw_d(sf_d, models, rows)
    key_d(sf_d)
    # one constrained-layout pass fixes widths and margins; then the rows are stacked with explicit gaps (the
    # engine's per-axes pad would put ~4.6 mm between 12-mm depth rows) and the layout is frozen
    fig.draw_without_rendering()
    fig.set_layout_engine("none")
    heights = [12.0] * 5 + [8.0, 2.6, 7.2, JUNCTION_MM]
    # 17.5 mm from bottom of genes spine to top of panel C axes: ~4.5 mm for B x-ticks + ~9.0 mm clean gutter +
    # ~4.0 mm for C letter / heading
    gaps = [ROW_GAP_MM] * 4 + [3.1, 0.6, 0.2, 17.5, 0.0]
    bottom = stack(sf_bc, axes_bc, heights, gaps, top_mm=9.2)   # >= 8-mm gutter under A (light pass)
    # Verify numerically that panel C shares panel B's exact x-axis position and limits
    gene_ax = axes_bc[-2]
    for b_ax in (axes_bc[0], gene_ax):
        pb, pc = b_ax.get_position(), jax.get_position()
        if abs(pb.x0 - pc.x0) > 1e-9 or abs(pb.width - pc.width) > 1e-9:
            raise AssertionError(f"panel C x-box {pc} != panel B x-box {pb}")
        if any(abs(a - b) > 1e-9 for a, b in zip(b_ax.get_xlim(), jax.get_xlim())):
            raise AssertionError(f"panel C xlim {jax.get_xlim()} != panel B xlim {b_ax.get_xlim()}")
    fig.canvas.draw()
    for x_chk in (5.363, 18.098):
        xb = gene_ax.transData.transform((x_chk, 0.0))[0]
        xc = jax.transData.transform((x_chk, 0.0))[0]
        if abs(xb - xc) > 1e-6:
            raise AssertionError(f"panel C x={x_chk} kb ({xc:.4f} px) != panel B ({xb:.4f} px)")
    key_top = mm_of(sf_bc, sf_bc.legends[0].get_window_extent().y1)
    if bottom < key_top + 1.5:
        raise RuntimeError(f"panel C bottom {bottom:.1f} mm overlaps its key (top {key_top:.1f} mm)")
    # Panel D: left-align labels at the left margin and start both schematics cleanly at the same x0
    rend = fig.canvas.get_renderer()
    d_lab_w_mm = max(t.get_window_extent(rend).width for t in ax_d.texts) / fig.dpi * 25.4
    # Place ax_d starting cleanly after the left-aligned label column (1.8 mm left margin + label width + 3.0 mm gap)
    d_x0_mm = 1.8 + d_lab_w_mm + 3.0
    d_w_mm = 170.0 - d_x0_mm - 2.0
    ax_d.set_position([d_x0_mm / 170.0, ax_d.get_position().y0, d_w_mm / 170.0, ax_d.get_position().height])
    for t in ax_d.texts:
        t.set_x(-(d_lab_w_mm + 3.0) * MM_PT)
    # Verify both schematic rows start at exact same x0 = 0
    if len({it[0][1] for *_, it, _w in lays}) != 1:
        raise AssertionError("panel D rows do not share the same starting x coordinate")
    bottom_d = stack(sf_d, [ax_d], [16.5], [0.0], top_mm=5.5)
    key_top = mm_of(sf_d, sf_d.legends[0].get_window_extent().y1)
    if bottom_d < key_top + 0.8:
        raise RuntimeError(f"panel D bottom {bottom_d:.1f} mm overlaps its key (top {key_top:.1f} mm)")
    glyphs_a(ax_a, da)
    draw_c(jax, ref, gene_ax)
    glyphs_d(ax_d, lays)
    letters = fs.panel_letters([ax_a, axes_bc[0], jax, ax_d])
    x_left = min(t.get_position()[0] for t in letters)
    for t in letters:
        t.set_x(x_left)
    # C was lifted over hd before moving to x_left; at x_left it is ~9 mm left of hd, so restore its standard baseline
    # (aligned with the panel C heading, matching panel A)
    y_c = (jax.get_window_extent(fig.canvas.get_renderer()).y1 + 4.0 / 72 * fig.dpi) / fig.bbox.height
    letters[2].set_y(y_c)
    # Align panel D's left-aligned row labels exactly with x_left of the panel letters
    x_left_mm = x_left * 170.0
    for t in ax_d.texts:
        t.set_x(-(d_x0_mm - x_left_mm) * MM_PT)
    plotted = pd.concat([da, pd.DataFrame(rows)], ignore_index=True)
    return fig, plotted, dict(depth_axes=depth_axes, jax=jax, ax_a=ax_a, ax_d=ax_d, axes_bc=axes_bc)


def main():
    figio.require_report("reads_locus")      # read-based inputs (results/read_based/)
    fs.use()
    d = load_inputs()
    out = figio.outdir()
    fig, plotted, _ = build(d)
    fs.save(fig, FIG, data=plotted, outdir=out, colour_scale="FAMILY")
    figio.report(FIG)


if __name__ == "__main__":
    figio.main_guard(main, FIG)
