#!/usr/bin/env python3
"""Fig3: the TSOL18 locus.

A  depth per 200-bp window along contig_01408 for the five interpretable libraries (one row each), GC row, gene row
   (curated TSOL18 model, TsM_000955400, H69Y site, N bases of the assembly)
B  junction arcs below the same position axis: one arc (or one-sided stub) per junction of the read census, line style
   by junction class; at each arc, copies per haploid genome in the reference library (split reads, 95 % NB interval)
C  block schematic of the arrangements in the read team's schematic table (outline and hatching only), each row with
   its status in plain words; complete units are drawn as two arrows around a break mark (no unit count)
D  dot plot of contig_01408 against the T. multiceps To18 region (equal scales, shares x with E)
E  (conditional, FIGURE_PLAN 8.1) the T. multiceps array as assembled, reads per J type and spanning long reads;
   omitted through an explicit branch when the long-read inputs or the read team's verdict are missing

Data only through figio; drawing through figstyle. Run from workflow/18_figures:
    FIG_DRAFT=1 nice -n 10 python -B fig3_tsol18_locus.py
"""
import os
import re
import sys

from pathlib import Path  # noqa: E402
HERE = Path(__file__).resolve().parent  # workflow/18_figures (CONTRIBUTING 6.1: no machine path)
sys.path.insert(0, str(HERE))

import numpy as np                                    # noqa: E402
import pandas as pd                                   # noqa: E402
from matplotlib.lines import Line2D                   # noqa: E402
from matplotlib.patches import PathPatch, Polygon, Rectangle   # noqa: E402
from matplotlib.path import Path as MPath             # noqa: E402
from matplotlib.transforms import ScaledTranslation   # noqa: E402

import figio                                          # noqa: E402
import figstyle as fs                                 # noqa: E402
from figstyle import geometry as G                    # noqa: E402

FIG = "Fig3"
CONTIG = "pathogen_TSM_contig_01408"
TMUL_TARGET = "tmul_LG5:18090001-18280000"
TSOL_QUERY = "tsol_contig01408"
PLAN_WINDOW_BP = (18_170_000, 18_270_000)        # FIGURE_PLAN Fig 3D/E: T. multiceps LG5 18.17-18.27 Mb
REF_LIBRARY = "SRR646564"
NOT_SUPPORTED = "assembled, not supported by reads"   # the read team's words (r2_xspecies_reconcile_thyd_headlines s.2)                        # the read team's reference library for copy number
ARC_CLASSES = {"HT": "head_to_tail", "EF": "unit_to_flank", "INV_4610": "inverted", "INV_5061": "inverted",
               "SPACER": "other_contig", "CONTIG_END": "other_contig"}
STATUS_WORDS = {"compatible, not resolved": "compatible, not resolved",
                "census-compatible, excluded by linkage": "fits the junction counts; excluded by read linkage"}
MM_PT = 72 / 25.4


def short_contig(c):
    return str(c).replace("pathogen_TSM_", "")


def cp(v):
    """copies per haploid genome as printed: two decimals, as in the read team's census table"""
    return fs.num(float(v), 2)


# ============================================================================================ inputs
def load_inputs():
    d = dict(
        depth=figio.load("tsol18_locus_depth"),
        feat=figio.load("tsol18_locus_features"),
        arcs=figio.load("tsol18_junction_arcs"),
        clips=figio.load("tsol18_clip_clusters"),
        schem=figio.load("tsol18_models_schematic"),
        models=figio.load("tsol18_arrangement_models"),
        xfig=figio.load("xsp18k_locus_figure_data", comment="#"),
        members=figio.load("family_member_table"),
        asm=figio.load("assembly_completeness_tsol"),
    )
    d["E"] = load_panel_e()
    return d


def load_panel_e():
    """Panel E is conditional (FIGURE_PLAN 8.1, plan row Fig3 E): drawn only when the read team's long-read statement of
    the T. multiceps structure exists (architecture table with per-segment evidence and adjacency spanning counts, and
    the J-typing rows of the PacBio summary); otherwise the panel is omitted (text: '3 to 12' from the assembly)."""
    try:
        e = dict(arch=figio.load("xsp18k_architecture", comment="#"), keys=figio.load("key_numbers_tmul_pacbio"))
        head = figio.path("xsp_reconcile_headlines").read_text(encoding="utf-8")
    except figio.PendingInput as exc:
        msg = f"Fig3: panel E omitted (FIGURE_PLAN 8.1: long-read input pending: {exc})"
        print(msg, file=sys.stderr)
        figio.note(msg)
        return None
    a = e["arch"]
    tm = a[a.species == "T. multiceps"]
    keys = e["keys"].set_index("key")["value"]
    sec2 = head.split("## 2.", 1)[-1].split("## 3.", 1)[0] if "## 2." in head else ""
    stated = "Read-supported T. multiceps structure" in sec2 and NOT_SUPPORTED in sec2
    if not stated or not tm.evidence_level.str.startswith("long reads").any() or "jtype_reads_J_arm1" not in keys.index:
        msg = ("Fig3: panel E omitted (the read team has not stated the read-supported T. multiceps structure, or the "
               "architecture table / J typing is missing)")
        print(msg, file=sys.stderr)
        figio.note(msg)
        return None
    return e


# ============================================================================================ panel A
def panel_a(sf, d, rows):
    depth, feat, members, asm = d["depth"], d["feat"], d["members"], d["asm"]
    libs = [a for a in fs.semantics.FIVE_INTERPRETABLE]
    dep = depth[(depth.contig == CONTIG) & depth.library.isin(libs)].copy()
    start, end = 1, int(dep.bin_end.max())
    loc = fs.LocusFigure(sf, start - 1, end)
    loc._heights.update(depth=15.0, gc=10.5, genes=9.0, junctions=20.0)
    ymax = float(np.ceil(dep.ratio_gc_corrected.max()))
    depth_axes = {}
    for acc in libs:
        g = dep[dep.library == acc].sort_values("bin_start1")
        mid = (g.bin_start1.to_numpy() + g.bin_end.to_numpy()) / 2.0
        y = g.ratio_gc_corrected.to_numpy()
        # outer half-windows: repeat the first/last value at the window edges (a step function of the windows)
        x = np.r_[g.bin_start1.iloc[0] - 1, mid, g.bin_end.iloc[-1]]
        y = np.r_[y[0], y, y[-1]]
        depth_axes[acc] = loc.depth(acc, x, y, ymax=ymax, window_bp=int(g.bin_end.iloc[1] - g.bin_start1.iloc[1] + 1))
        depth_axes[acc].set_yticks([t for t in (0, 4, 8) if t <= ymax])   # 12-mm rows hold three tick labels
        rows += [dict(panel="A", track="depth", library=acc, library_label=fs.library_label(acc),
                      bin_start1=int(r.bin_start1), bin_end=int(r.bin_end), depth_relative_to_single_copy=r.ratio_gc_corrected,
                      gc_fraction=r.gc_bin) for r in g.itertuples()]
    unit = feat[feat.feature_type == "unit"].iloc[0]
    ulen = int(unit.end) - int(unit.start1) + 1
    loc.band(int(unit.start1) - 1, int(unit.end), fs.text.kb(ulen, 2).replace(" kb", "-kb") + " unit",
             colour=fs.tint(fs.ORANGE))
    rows.append(dict(panel="A", track="feature", feature="unit", start1=int(unit.start1), end=int(unit.end),
                     length_bp=ulen))
    # GC row (one library's windows: the window GC is a property of the sequence)
    g0 = dep[dep.library == libs[0]].sort_values("bin_start1")
    mid = (g0.bin_start1.to_numpy() + g0.bin_end.to_numpy()) / 2.0
    gcv = g0.gc_bin.to_numpy()
    genome_gc = float(asm[asm.genome == "tsol_wbps"].gc_pct.iloc[0]) / 100.0
    loc.gc(np.r_[g0.bin_start1.iloc[0] - 1, mid, g0.bin_end.iloc[-1]], np.r_[gcv[0], gcv, gcv[-1]],
           genome_mean=genome_gc)
    rows.append(dict(panel="A", track="gc_reference", feature="genome mean GC (WBPS19)", gc_fraction=genome_gc))
    # gene row: curated TSOL18 exons + TsM_000955400 (OAF member, divergent, nearest type 18K) from the member table
    cds = feat[feat.feature_type == "CDS_exon"].sort_values("start1")
    tsol18 = fs.GeneModel("TSOL18", "18K", "+", tuple((int(a), int(b)) for a, b in zip(cds.start1, cds.end)))
    other = members[(members.row_type == "gene") & (members.contig == CONTIG) &
                    (members.gene_id != "TsM_000390400")]
    models = [tsol18]
    for r in other.itertuples():
        fam = r.named_type
        if str(fam) == "divergent_unnamed" and isinstance(r.nearest_named_type, str):
            fam = "divergent_" + re.sub(r"_d\d+$", "", r.nearest_named_type).lower()
        models.append(fs.GeneModel(r.gene_id, fam, r.strand, ((int(r.start), int(r.end)),)))
        rows.append(dict(panel="A", track="gene", feature=r.gene_id, start1=int(r.start), end=int(r.end),
                         strand=r.strand, family=fs.family_of(fam).label))
    for a, b in tsol18.exons:
        rows.append(dict(panel="A", track="gene", feature="TSOL18 curated CDS exon", start1=a, end=b, strand="+",
                         family=fs.family_of("18K").label))
    gax = loc.genes(models, show_exons=True)
    # H69Y site: ink triangle pointing at the exon
    h = feat[feat.feature_type == "variant_site"].iloc[0]
    hx = int(h.start1) / 1e3
    fs.dots(gax, hx, 0.86, marker="v", colour=fs.INK, size=fs.MS)
    fs.direct_label(gax, hx, 0.86, str(h.label), dx_pt=-4)
    rows.append(dict(panel="A", track="gene", feature=str(h.label), start1=int(h.start1), end=int(h.end)))
    # N bases of the assembled contig: short ink ticks at the top of the gene row
    ns = feat[feat.feature_type == "N_in_assembly"].sort_values("start1")
    for p in ns.start1:
        gax.plot([p / 1e3, p / 1e3], [0.80, 1.0], color=fs.INK, linewidth=fs.LW_AXIS, solid_capstyle="butt",
                 zorder=4)
    mosaic = ns[ns.note.fillna("").str.contains("mosaic")]
    fs.direct_label(gax, float(mosaic.start1.max()) / 1e3, 0.90, "N positions", dx_pt=4)
    rows += [dict(panel="A", track="N_in_assembly", feature="N", start1=int(r.start1), note=r.note)
             for r in ns.itertuples()]
    # GA IIx: the library with a GC-linked excess at this locus
    ax_ga = depth_axes["SRR524725"]
    ax_ga.text(0.50, 0.95, "GC-linked excess at this locus", transform=ax_ga.transAxes, ha="center", va="top",
               color=fs.N700, zorder=5)
    jax = loc.junctions([])
    return loc, jax, depth_axes


# ============================================================================================ panel B
def _arc(ax, x0, x1, depth, kind):
    lv = fs.semantics.level("JUNCTION", kind)
    path = MPath([(x0, 1.0), (x0, depth), (x1, depth), (x1, 1.0)],
                 [MPath.MOVETO, MPath.CURVE4, MPath.CURVE4, MPath.CURVE4])
    ax.add_patch(PathPatch(path, facecolor="none", edgecolor=lv.colour, linewidth=fs.LW_CTX, linestyle=lv.linestyle,
                           zorder=3, clip_on=False))
    return 1.0 - 0.75 * (1.0 - depth)       # y of the apex of the cubic


def _stub(ax, x0, x1, y1, kind):
    lv = fs.semantics.level("JUNCTION", kind)
    ax.plot([x0, x1], [1.0, y1], color=lv.colour, linewidth=fs.LW_CTX, linestyle=lv.linestyle, zorder=3,
            clip_on=False, solid_capstyle="butt")


def panel_b(jax, d, rows):
    arcs = d["arcs"]
    five = list(fs.semantics.FIVE_INTERPRETABLE)
    a = arcs[(arcs.evidence == "split_reads") & arcs.library.isin(five) &
             arcs.junction_class.isin(list(ARC_CLASSES))].copy()
    # every junction, every library: plotted data (the arc label shows the reference library)
    for r in a.itertuples():
        rows.append(dict(panel="B", junction_id=r.junction_id, junction_class=r.junction_class,
                         line_style_class=fs.semantics.level("JUNCTION", ARC_CLASSES[r.junction_class]).label,
                         from_pos=int(r.from_pos), to_contig=short_contig(r.to_contig),
                         to_pos=(None if pd.isna(r.to_pos) else int(r.to_pos)), orientation=r.orientation,
                         insert_nt=int(r.insert_nt), library=r.library, library_label=fs.library_label(r.library),
                         split_read_templates=int(r.reads), copies=r.copies, copies_lo95=r.copies_lo95,
                         copies_hi95=r.copies_hi95, kmer_copies=r.kmer_copies, kmer_copies_lo95=r.kmer_copies_lo95,
                         kmer_copies_hi95=r.kmer_copies_hi95, kmer_usable=r.kmer_usable,
                         printed_at_arc=(r.library == REF_LIBRARY)))
    ref = a[a.library == REF_LIBRARY].set_index("junction_id")

    def lab(jid, two=None):
        r = ref.loc[jid]
        s = f"{cp(r.copies)} ({cp(r.copies_lo95)}–{cp(r.copies_hi95)})"
        return f"{two}\n{s}" if two else s

    k = 1e3
    # head to tail: unit end -> unit start
    r = ref.loc["HT"]
    ya = _arc(jax, r.to_pos / k, r.from_pos / k, 0.44, "head_to_tail")
    jax.annotate(lab("HT"), ((r.to_pos + r.from_pos) / 2 / k, ya), xytext=(0, -2), textcoords="offset points",
                 ha="center", va="top")
    # unit end -> flank start (adjacent positions on the contig: a short arc of minimum visible width)
    r = ref.loc["EF"]
    xm = (r.from_pos + r.to_pos) / 2 / k
    ya = _arc(jax, xm - 0.13, xm + 0.13, 0.74, "unit_to_flank")
    # label directly right of the small arc, above the inner inverted arc: no leader, crosses no arc
    jax.annotate(lab("EF"), (xm + 0.13, 0.90), xytext=(3, 0), textcoords="offset points", ha="left",
                 va="center")
    # inverted joins (partial unit ends to flank pieces)
    for jid, dep_, dy in (("INV_5061", 0.56, -2), ("INV_4610", 0.0, -2)):
        r = ref.loc[jid]
        x0, x1 = sorted([r.from_pos / k, r.to_pos / k])
        ya = _arc(jax, x0, x1, dep_, "inverted")
        jax.annotate(lab(jid), ((x0 + x1) / 2, ya), xytext=(0, dy), textcoords="offset points", ha="center",
                     va="top")
    # one-sided junctions into unassembled spacer sequence
    r = ref.loc["SPACER_9235"]
    _stub(jax, r.from_pos / k, r.from_pos / k + 0.9, 0.16, "other_contig")
    jax.annotate(lab("SPACER_9235", "unassembled"), (r.from_pos / k + 0.9, 0.16), xytext=(2, 0),
                 textcoords="offset points", ha="left", va="center", linespacing=1.05)
    r = ref.loc["SPACER_10859"]
    _stub(jax, r.from_pos / k, r.from_pos / k + 1.0, 0.86, "other_contig")
    jax.annotate(lab("SPACER_10859", "unassembled"), (r.from_pos / k + 1.0, 0.86), xytext=(2, 0),
                 textcoords="offset points", ha="left", va="center", linespacing=1.05)
    # flank end -> two other contigs
    for jid, y1 in (("END_05397", 0.60), ("END_05389", 0.13)):
        r = ref.loc[jid]
        name = short_contig(r.to_contig) + (", reversed" if r.orientation == "inverted" else "")
        _stub(jax, r.from_pos / k, r.from_pos / k - 0.9, y1, "other_contig")
        jax.annotate(lab(jid, name), (r.from_pos / k - 0.9, y1), xytext=(-2, 0), textcoords="offset points",
                     ha="right", va="center", linespacing=1.05)
    jax.set_ylim(0, 1)
    # noise clusters are not drawn: count them for the legend
    n_noise = int((d["clips"].verdict == "noise").sum())
    rows.append(dict(panel="B", junction_id="clip clusters judged noise (not drawn)", n_clusters=n_noise))


# ============================================================================================ panel C
def _arrow(ax, x0, x1, row, strand, h_pt=7.0, head=1.6):
    """outline arrow (white face, ink edge) from x0 to x1, pointing right for + and left for -"""
    tr = G.y_points(ax, row)
    hh = h_pt / 2
    body = h_pt * 0.32
    hl = min(head, (x1 - x0))
    if strand == "+":
        pts = [(x0, -body), (x1 - hl, -body), (x1 - hl, -hh), (x1, 0), (x1 - hl, hh), (x1 - hl, body), (x0, body)]
    else:
        pts = [(x1, -body), (x0 + hl, -body), (x0 + hl, -hh), (x0, 0), (x0 + hl, hh), (x0 + hl, body), (x1, body)]
    ax.add_patch(Polygon(pts, closed=True, facecolor=fs.WHITE, edgecolor=fs.INK, linewidth=fs.LW_CTX,
                         transform=tr, zorder=3))


def _box(ax, x0, x1, row, *, hatch=None, h_pt=5.0):
    tr = G.y_points(ax, row)
    ax.add_patch(Rectangle((x0, -h_pt / 2), x1 - x0, h_pt, facecolor=fs.WHITE, edgecolor=fs.INK,
                           linewidth=fs.LW_CTX, hatch=hatch, transform=tr, zorder=3))


def _break(ax, x0, x1, row):
    tr = G.y_points(ax, row)
    xm = (x0 + x1) / 2
    ax.plot([x0, x1], [0, 0], transform=tr, color=fs.INK, linewidth=fs.LW_AXIS, zorder=2, solid_capstyle="butt")
    for dx in (-0.35, 0.35):
        ax.plot([xm + dx - 0.3, xm + dx + 0.3], [-3.2, 3.2], transform=tr, color=fs.INK, linewidth=fs.LW_AXIS,
                zorder=4, solid_capstyle="butt")


def _unk(ax, x0, x1, row):
    tr = G.y_points(ax, row)
    ax.plot([x0, x1], [0, 0], transform=tr, color=fs.N500, linewidth=fs.LW_CTX, linestyle=(0, (1, 1.5)), zorder=2)


W_UNIT, W_BREAK, W_FLANK, W_CONTIG, W_UNK, W_PIECE, W_GAP = 7.5, 2.4, 8.5, 9.5, 2.6, 1.3, 4.0


def _layout_model(g):
    """piece sequence of one model -> drawable items with x extents (not to scale; one arrow per unit glyph)"""
    items, x = [], 0.0
    pieces = list(g.itertuples())
    i = 0
    while i < len(pieces):
        p = pieces[i]
        if p.piece == "U":                       # a block of complete units: arrow, break, arrow (no count)
            j = i
            while j < len(pieces) and pieces[j].piece == "U" and pieces[j].strand == p.strand:
                j += 1
            items.append(("units", x, x + 2 * W_UNIT + W_BREAK, p.strand, j - i))
            x += 2 * W_UNIT + W_BREAK
            i = j
            continue
        if p.piece == "UNK":
            if items and items[-1][0] == "unk":   # two unknown ends in a row = two separate places
                x += W_GAP
            items.append(("unk", x, x + W_UNK, p.strand, 1))
            x += W_UNK
        elif p.piece.startswith("Ue"):
            w = max(0.6, W_UNIT * float(p.length) / 5363.0 * 1.6)
            items.append(("partial", x, x + w, p.strand, 1))
            x += w
        elif p.piece == "F":
            items.append(("flank", x, x + W_FLANK, p.strand, 1))
            x += W_FLANK
        elif p.piece.startswith("Fp"):
            items.append(("flank_piece", x, x + W_PIECE, p.strand, 1))
            x += W_PIECE
        elif p.piece == "SP":
            items.append(("spacer", x, x + W_PIECE, p.strand, 1))
            x += W_PIECE
        elif p.piece.startswith("X"):
            items.append(("contig:" + str(p.source), x, x + W_CONTIG, p.strand, 1))
            x += W_CONTIG
        else:
            raise ValueError(f"unknown schematic piece {p.piece!r}")
        i += 1
    return items, x


def panel_c(sf, d, rows):
    schem = d["schem"]
    shown = schem[schem.label.isin(list(STATUS_WORDS))].copy()
    # one N per family for drawing (N is a model parameter and is never drawn or printed): the median N
    keep = []
    for fam, g in shown.groupby("family", sort=False):
        ns = sorted(g.complete_units_N.unique())
        keep.append(g[g.complete_units_N == ns[len(ns) // 2]])
    shown = pd.concat(keep)
    order = [k for k in STATUS_WORDS]
    fams = sorted(shown.family.unique(), key=lambda f: order.index(shown[shown.family == f].label.iloc[0]))
    ax = sf.subplots()
    ax.axis("off")
    layouts = []
    for f in fams:
        g = shown[shown.family == f].sort_values("element")
        items, w = _layout_model(g)
        layouts.append((f, g, items, w))
    total = max(w for *_, w in layouts)
    lab_w = 0.30 * total                       # left column for the status words
    ax.set_xlim(-lab_w, total + 0.5)
    nrow = len(layouts)
    ax.set_ylim(-1.3 * (nrow - 1) - 0.55, 0.95)
    for k, (f, g, items, w) in enumerate(layouts):
        row = -1.3 * k
        status = STATUS_WORDS[g.label.iloc[0]]
        ax.annotate(status.replace("; ", ";\n"), (-lab_w, row),
                    xycoords="data", ha="left", va="center", linespacing=1.05)
        for kind, x0, x1, strand, n in items:
            if kind == "units":
                if strand == "+":
                    _arrow(ax, x0, x0 + W_UNIT, row, strand)
                    _break(ax, x0 + W_UNIT, x0 + W_UNIT + W_BREAK, row)
                    _arrow(ax, x1 - W_UNIT, x1, row, strand)
                else:
                    _arrow(ax, x0, x0 + W_UNIT, row, strand)
                    _break(ax, x0 + W_UNIT, x0 + W_UNIT + W_BREAK, row)
                    _arrow(ax, x1 - W_UNIT, x1, row, strand)
            elif kind == "partial":
                _arrow(ax, x0, x1, row, strand, head=min(0.9, x1 - x0))
            elif kind == "flank":
                _box(ax, x0, x1, row, hatch="////" if strand == "+" else "\\\\\\\\")
            elif kind == "flank_piece":
                _box(ax, x0, x1, row, hatch="////" if strand == "+" else "\\\\\\\\", h_pt=3.4)
            elif kind == "spacer":
                _box(ax, x0, x1, row, h_pt=3.4)
            elif kind.startswith("contig:"):
                _box(ax, x0, x1, row)
            elif kind == "unk":
                _unk(ax, x0, x1, row)
            rows.append(dict(panel="C", model=g.model.iloc[0], status=status, glyph=kind, strand=strand,
                             x0_schematic=round(x0, 2), x1_schematic=round(x1, 2)))
        if k == 0:                                  # piece labels above the first row only
            done_units = 0
            sp = [it for it in items if it[0] == "spacer"]
            for kind, x0, x1, strand, n in items:
                lab = None
                if kind.startswith("contig:"):
                    lab = kind.split(":", 1)[1]
                elif kind == "flank":
                    lab = "flank"
                elif kind == "units":
                    lab = "units"
                    done_units += 1
                if lab:
                    ax.annotate(lab, ((x0 + x1) / 2, row), xytext=(0, 4.5), textcoords="offset points",
                                ha="center", va="bottom", color=fs.N700)
            if sp:
                xm = (sp[0][1] + sp[0][2]) / 2
                ax.annotate("spacer", (xm, row), xytext=(0, 4.5), textcoords="offset points", ha="center",
                            va="bottom", color=fs.N700)
    return ax


# ============================================================================================ panels D, E
def _window(d):
    """the read team's alignment window (whole 10 kb around every segment of its figure data)"""
    x = d["xfig"]
    x = x[x.tmul_contig == "LG5"]
    w0 = int(np.floor(x.tmul_start.min() / 1e4) * 1e4)
    w1 = int(np.ceil(x.tmul_end.max() / 1e4) * 1e4)
    al = x[x.track == "alignment"]
    feats = x[x.track == "tmul_feature"]
    return al, feats, w0, w1


def _mb_ticks(ax, w0, w1):
    t = np.arange(np.ceil(w0 / 2e4) * 2e4, w1 + 1, 2e4)
    ax.set_xticks((t - w0) / 1e3)
    ax.set_xticklabels([f"{v / 1e6:.2f}" for v in t])


def panel_d(ax, d, rows, w0, w1, *, last):
    feat = d["feat"]
    al, feats, _, _ = _window(d)
    matches = []
    for r in al.itertuples():
        ts, te, qs, qe = int(r.tmul_start), int(r.tmul_end), int(r.tsol_start), int(r.tsol_end)
        if r.strand == "+":
            m = (ts - w0, qs, te - w0, qe, False)
        else:
            m = (ts - w0, qe, te - w0, qs, True)
        matches.append(m)
        rows.append(dict(panel="D", segment="alignment", t_start=ts, t_end=te, q_start=qs, q_end=qe,
                         strand=r.strand, identity=r.identity, aln_len=int(r.aln_columns),
                         read_support=r.read_support))
    unit = feat[feat.feature_type == "unit"].iloc[0]
    cds = feat[feat.feature_type == "CDS_exon"]
    flank = feat[feat.feature_type == "flank_segment"]
    ylen = int(d["depth"].bin_end.max())
    is_unit = feats.tmul_feature.str.contains(r"\bunit\b")
    units_f = feats[is_unit]
    flank_f = feats[feats.tmul_feature.str.startswith("flank homolog")]
    weak_units = units_f.read_support.str.startswith("assembled")
    xf = [(int(r.tmul_start) - w0, int(r.tmul_end) - w0, "unit") for r in units_f[~weak_units].itertuples()]
    xf += [(int(r.tmul_start) - w0, int(r.tmul_end) - w0, "flank") for r in flank_f.itertuples()]
    yf = [(int(unit.start1) - 1, int(unit.end), "unit"), (int(flank.start1.min()) - 1, int(flank.end.max()), "flank"),
          (int(cds.start1.min()) - 1, int(cds.end.max()), "18k")]
    fs.dot_plot(ax, matches, x_label="", y_label=fs.species("tsol") + "\ncontig_01408 (kb)", x_features=xf,
                y_features=yf, x_len_bp=w1 - w0, y_len_bp=ylen)
    ax.set_aspect("auto")      # equal scales kept through the panel heights (checked in main: mm per kb on x and y)
    trx = G.y_points_from_axes(ax, 0.0)
    for r in units_f[weak_units].itertuples():
        a_, b_ = (int(r.tmul_start) - w0) / 1e3, (int(r.tmul_end) - w0) / 1e3
        ax.add_patch(Rectangle((a_, 1), b_ - a_, 1.5 * MM_PT, facecolor=fs.N100, edgecolor=fs.N500,
                               linewidth=fs.LW_HAIR, transform=trx, zorder=4))
        rows.append(dict(panel="D", segment="x feature: unit, " + NOT_SUPPORTED, t_start=int(r.tmul_start),
                         t_end=int(r.tmul_end)))
    # unit boundaries as hair grid lines on both axes
    for r in units_f.itertuples():
        for p in (r.tmul_start, r.tmul_end):
            if w0 < p < w1:
                ax.axvline((p - w0) / 1e3, color=fs.N200, linewidth=fs.LW_HAIR, zorder=1)
    ax.axhline(int(unit.end) / 1e3, color=fs.N200, linewidth=fs.LW_HAIR, zorder=1)
    # scaffold gaps of the T. multiceps region
    for r in feats[feats.tmul_feature == "gap"].itertuples():
        ax.axvline((r.tmul_start - w0) / 1e3, color=fs.N500, linewidth=fs.LW_AXIS, zorder=1.5)
        ax.annotate("gap", ((r.tmul_start - w0) / 1e3, ylen / 1e3), xytext=(2, -1), textcoords="offset points",
                    ha="left", va="top", color=fs.N700)
        rows.append(dict(panel="D", segment="gap", t_start=int(r.tmul_start), t_end=int(r.tmul_end)))
    ax.set_yticks([0, 5, 10, 15])
    _mb_ticks(ax, w0, w1)
    if last:
        ax.set_xlabel("Position on " + fs.species("tmul") + " LG5 (Mb)")
    else:
        ax.tick_params(axis="x", labelbottom=False)
    # direct labels for the two orientations
    sup_al = al.read_support.str.startswith("supported").to_list()
    fwd = [m for m, ok in zip(matches, sup_al) if ok and not m[4] and m[3] - m[1] > 4000]
    rev = [m for m, ok in zip(matches, sup_al) if not ok and m[4] and abs(m[3] - m[1]) > 4000]
    if fwd:
        m = sorted(fwd)[len(fwd) // 2]
        fs.direct_label(ax, m[2] / 1e3, m[3] / 1e3, "direct", dx_pt=-1, dy_pt=4, ha="center", va="bottom")
    if rev:
        m = sorted(rev)[len(rev) // 2]
        fs.direct_label(ax, m[0] / 1e3, m[1] / 1e3, "arm 2 as assembled", dx_pt=1, dy_pt=4, ha="center", va="bottom")
    # numbers for the legend (unit lengths and identity, from the data)
    sup = feats.read_support.str.startswith("supported")
    whole = feats[sup & feats.tmul_feature.str.match(r"^unit A")]
    al_whole = al[(al.tsol_part == "unit") & al.read_support.str.startswith("supported") & (al.strand == "+")
                  & (al.tmul_start > whole.tmul_start.min() - 100)]
    rows += [dict(panel="D", segment="T. solium unit length (bp)", value=int(unit.end) - int(unit.start1) + 1),
             dict(panel="D", segment="T. multiceps unit length (bp, median of read-supported complete units)",
                  value=float((whole.tmul_end - whole.tmul_start + 1).median())),
             dict(panel="D", segment="identity to the T. solium unit (median of read-supported unit alignments)",
                  value=float(al_whole.identity.median()))]
    for a, b, kind in xf:
        rows.append(dict(panel="D", segment=f"x feature: {kind}", t_start=a + w0, t_end=b + w0))
    for a, b, kind in yf:
        rows.append(dict(panel="D", segment=f"y feature: {kind}", q_start=a + 1, q_end=b))
    return ax


def _arrow_e(ax, x0, x1, tr, strand, *, face, edge, ls="-", h_pt=6.0):
    hh, body = h_pt / 2, h_pt * 0.34
    hl = min(1.3, x1 - x0)
    if strand == "+":
        pts = [(x0, -body), (x1 - hl, -body), (x1 - hl, -hh), (x1, 0), (x1 - hl, hh), (x1 - hl, body), (x0, body)]
    else:
        pts = [(x1, -body), (x0 + hl, -body), (x0 + hl, -hh), (x0, 0), (x0 + hl, hh), (x0 + hl, body), (x1, body)]
    ax.add_patch(Polygon(pts, closed=True, facecolor=face, edgecolor=edge, linewidth=fs.LW_HAIR if ls == "-" else
                         fs.LW_CTX, linestyle=ls, transform=tr, zorder=3))


# rows of panel E, in points below the top of its axes (physical, independent of the axes height)
E_ASSEMBLY_PT, E_COUNT_PT, E_J_PT, E_BOTTOM_PT = -25.0, -41.0, -55.0, -65.0
E_MIN_HEIGHT_MM = -E_BOTTOM_PT / MM_PT
SPAN_RE = re.compile(r"spanned by (\d+) reads \((\d+) at MAPQ >= 20\)")


def _row_tr(ax, y_pt):
    """(x data, y points) with y = 0 at y_pt points below the top of the axes"""
    fig = ax.get_figure(root=True)
    return G.y_points_from_axes(ax, 1.0) + ScaledTranslation(0, y_pt / 72, fig.dpi_scale_trans)


def _spread(xs, min_gap):
    """1-D label positions: as close to xs as possible, at least min_gap apart (order kept)"""
    pos = list(xs)
    for _ in range(200):
        moved = False
        for i in range(1, len(pos)):
            d_ = pos[i] - pos[i - 1]
            if d_ < min_gap:
                sh = (min_gap - d_) / 2
                pos[i - 1] -= sh
                pos[i] += sh
                moved = True
        if not moved:
            break
    return pos


def panel_e(ax, d, rows, w0, w1):
    """the T. multiceps To18 region as the read team states it: read-supported segments solid, the assembled arm 2
    ('assembled, not supported by reads') dashed and open; below, the reads spanning each junction between consecutive
    segments (one alignment, MAPQ >= 20), each count joined to its junction by a hair leader"""
    e = d["E"]
    _, feats, _, _ = _window(d)
    arch = e["arch"]
    tm = arch[(arch.species == "T. multiceps") & (arch.contig == "LG5")].sort_values("segment_order")
    keys = e["keys"].set_index("key")["value"]
    k = 1e3
    X = lambda p: (float(p) - w0) / k                       # noqa: E731
    ax.set_xlim(0, (w1 - w0) / k)
    ax.set_ylim(0, 1)
    ax.set_yticks([])
    ax.spines["left"].set_visible(False)
    tr0 = _row_tr(ax, E_ASSEMBLY_PT)
    gaps = feats[feats.tmul_feature == "gap"].sort_values("tmul_start")
    cuts = [w0] + [v for r in gaps.itertuples() for v in (r.tmul_start, r.tmul_end)] + [w1]
    for a, b in zip(cuts[0::2], cuts[1::2]):
        ax.plot([X(a), X(b)], [0, 0], transform=tr0, color=fs.INK, linewidth=fs.LW_AXIS, zorder=2,
                solid_capstyle="butt")
    for r in gaps.itertuples():
        xm = X((r.tmul_start + r.tmul_end) / 2)
        for dx in (-0.45, 0.45):
            ax.plot([xm + dx - 0.35, xm + dx + 0.35], [-3.6, 3.6], transform=tr0, color=fs.INK,
                    linewidth=fs.LW_AXIS, zorder=4, solid_capstyle="butt")
    for r in feats[feats.tmul_feature != "gap"].itertuples():
        name, a, b = str(r.tmul_feature), int(r.tmul_start), int(r.tmul_end)
        weak = str(r.read_support).startswith("assembled")
        edge = fs.N500 if weak else fs.INK
        if re.search(r"\bunit\b", name):
            face = fs.N100 if weak else (fs.WHITE if name.startswith("partial") else fs.N300)
            _arrow_e(ax, X(a), X(b), tr0, r.strand, face=face, edge=edge)
        elif name.startswith("flank homolog"):
            ax.add_patch(Rectangle((X(a), -2.0), X(b) - X(a), 4.0, facecolor=fs.WHITE, edgecolor=edge,
                                   linewidth=fs.LW_HAIR, hatch="////" if r.strand == "+" else "\\\\\\\\",
                                   transform=tr0, zorder=3))
        elif name.startswith("J"):
            ax.add_patch(Rectangle((X(a), -2.0), X(b) - X(a), 4.0, facecolor=fs.N100 if weak else fs.WHITE,
                                   edgecolor=edge, linewidth=fs.LW_HAIR, hatch="....", transform=tr0, zorder=3))
        elif name.startswith("other") or name.startswith("spacer"):
            ax.add_patch(Rectangle((X(a), -1.2), X(b) - X(a), 2.4, facecolor=fs.WHITE, edgecolor=edge,
                                   linewidth=fs.LW_HAIR, transform=tr0, zorder=3))
        rows.append(dict(panel="E", track="assembly", feature=name, start=a, end=b, length_bp=b - a + 1,
                         strand=r.strand, read_support=r.read_support))
    # labels above the row (read team's segment names, in words)
    sup = feats[feats.read_support.str.startswith("supported")]
    arm2 = feats[feats.read_support.str.startswith("assembled")]
    outer = sup[sup.tmul_feature.str.startswith("flank homolog") & (sup.strand == "-")].iloc[0]
    inner = sup[sup.tmul_feature.str.startswith("flank homolog") & (sup.strand == "+")].iloc[0]
    spacer_end = sup[sup.tmul_feature.str.startswith("spacer")].tmul_end.max()
    direct = sup[sup.tmul_feature.str.match(r"^(partial )?unit A")]
    flank_words = "homolog of the\n" + fs.species("tsol") + " flank"
    labels = [(flank_words, outer.tmul_start, outer.tmul_end),
              ("direct units", direct.tmul_start.min(), direct.tmul_end.max()),
              (flank_words, inner.tmul_start, spacer_end),
              ("arm 2 as assembled,\n" + NOT_SUPPORTED.split(", ")[1], arm2.tmul_start.min(), arm2.tmul_end.max())]
    for txt, a, b in labels:
        ax.annotate(txt, (X((a + b) / 2), 0), xycoords=tr0, xytext=(0, 4.5), textcoords="offset points",
                    ha="center", va="bottom", linespacing=1.05)
    # reads typed to each J sequence, at the position where the read team places the reads
    jl = sup[sup.tmul_feature.str.startswith("J (J_left)")].iloc[0]
    ji = sup[sup.tmul_feature.str.startswith("J (inner")].iloc[0]
    n_left, n_a1, n_a2 = (int(float(keys[k_])) for k_ in ("jtype_reads_J_left", "jtype_reads_J_arm1",
                                                           "jtype_reads_J_arm2"))
    trj = _row_tr(ax, E_J_PT)
    ax.annotate(fs.num(n_left), (X((jl.tmul_start + jl.tmul_end) / 2), 0), xycoords=trj, ha="center", va="center")
    xi = X((ji.tmul_start + ji.tmul_end) / 2)
    ax.annotate(f"{fs.num(n_a2)} reads carry the J sequence assembled at arm 2;", (xi, 0), xycoords=trj,
                ha="center", va="center")
    ax.annotate(f"{fs.num(n_a1)} carry the one assembled here", (xi, 0), xycoords=_row_tr(ax, E_J_PT - 9.5),
                ha="center", va="center")
    # reads spanning each junction (adjacency to the previous segment), MAPQ >= 20
    juncs = []
    for r in tm.itertuples():
        m = SPAN_RE.search(str(r.note))
        if m is None or not (w0 < r.start < w1):
            continue
        juncs.append((int(r.start), int(m.group(1)), int(m.group(2)), str(r.segment_type), str(r.evidence_level)))
        rows.append(dict(panel="E", track="reads spanning the junction to the previous segment",
                         feature=str(r.segment_type), start=int(r.start), reads=int(m.group(1)),
                         reads_mapq20=int(m.group(2)), read_support=str(r.evidence_level)))
    juncs.sort()
    fig = ax.get_figure(root=True)
    for txt, y in (("assembly", E_ASSEMBLY_PT), ("reads per junction", E_COUNT_PT),
                   ("reads per J sequence", E_J_PT)):
        ax.text(0, 1, txt, transform=ax.transAxes + ScaledTranslation(-4 / 72, y / 72, fig.dpi_scale_trans),
                ha="right", va="center")
    fig.canvas.draw()
    mm_per_kb = fs.axes_size_mm(ax)[0] / ((w1 - w0) / k)
    pos = _spread([X(j[0]) for j in juncs], 4.3 / mm_per_kb)
    trc = _row_tr(ax, E_COUNT_PT)
    for (x_bp, n_all, n20, seg, ev), xl in zip(juncs, pos):
        ax.annotate(fs.num(n20), (xl, 0), xycoords=trc, ha="center", va="center")
        ax.annotate("", xy=(X(x_bp), E_ASSEMBLY_PT - 3.5), xycoords=_row_tr(ax, 0),
                    xytext=(xl, E_COUNT_PT + 5.0), textcoords=_row_tr(ax, 0),
                    arrowprops=dict(arrowstyle="-", linewidth=fs.LW_HAIR, color=fs.N500, shrinkA=0, shrinkB=0))
    # read team's statement (legend values; not drawn)
    rows.append(dict(panel="E", track="legend value", feature="most head-to-tail units on one read",
                     reads=int(float(keys["max_head_to_tail_units_one_read"]))))
    rows.append(dict(panel="E", track="legend value", feature="assembled units in the two arms",
                     reads=int(feats.tmul_feature.str.match(r"^(partial )?unit A").sum())))
    # J typing of the read team (legend values; not drawn)
    for kk in ("jtype_reads_J_left", "jtype_reads_J_arm1", "jtype_reads_J_arm2", "jtype_reads_J_ambiguous"):
        rows.append(dict(panel="E", track="reads typed to a J allele (legend)", feature=kk.replace("jtype_reads_", ""),
                         reads=int(float(keys[kk]))))
    _mb_ticks(ax, w0, w1)
    ax.set_xlabel("Position on " + fs.species("tmul") + " LG5 (Mb)")
    return ax


# ============================================================================================ main
def main():
    figio.require_report("reads_locus")   # reads results/read_based/ (CONTRIBUTING 6.6)
    fs.use()
    d = load_inputs()
    out = figio.outdir()
    rows = []
    has_e = d["E"] is not None
    _, _, w0, w1 = _window(d)
    h_de = 74 if has_e else 40
    h_c = 17
    H = 210 if has_e else 185
    fig, _ = fs.figure(fs.W2, H, rows=0)
    sf_ab, sf_c, sf_de = fs.subfigures(fig, 3, 1, height_ratios=[H - h_c - h_de, h_c, h_de])
    loc, jax, depth_axes = panel_a(sf_ab, d, rows)
    panel_b(jax, d, rows)
    axes_ab = loc.finish()
    fs.key(sf_ab, "JUNCTION", where="lower center", ncol=4)
    ax_c = panel_c(sf_c, d, rows)
    if has_e:
        ax_d, ax_e = sf_de.subplots(2, 1, sharex=True, gridspec_kw=dict(height_ratios=[20.6, E_MIN_HEIGHT_MM + 0.6]))
        panel_d(ax_d, d, rows, w0, w1, last=False)
        panel_e(ax_e, d, rows, w0, w1)
        targets = [axes_ab[0], jax, ax_c, ax_d, ax_e]
    else:
        ax_d = sf_de.subplots()
        panel_d(ax_d, d, rows, w0, w1, last=True)
        targets = [axes_ab[0], jax, ax_c, ax_d]
        rows.append(dict(panel="E", track="omitted", feature="FIGURE_PLAN 8.1: long-read verdict not available"))
    letters = fs.panel_letters(targets)
    # all letters on one left page margin (the leftmost letter position), each at the top of its panel
    x_left = min(t.get_position()[0] for t in letters)
    for t in letters:
        t.set_x(x_left)
    xe, he = fs.axes_size_mm(ax_e) if has_e else (0, E_MIN_HEIGHT_MM)
    if he + 0.05 < E_MIN_HEIGHT_MM:
        raise RuntimeError(f"panel E axes {he:.1f} mm < {E_MIN_HEIGHT_MM:.1f} mm needed by its rows")
    if os.environ.get("FIG_PREVIEW_DIR"):
        for ax_ in fig.get_axes():
            print("axes mm", [round(v, 1) for v in fs.axes_size_mm(ax_)], file=sys.stderr)
    xw, yh = fs.axes_size_mm(ax_d)
    print(f"Fig3 D scale: x {xw / ((w1 - w0) / 1e3):.3f} mm/kb, y {yh / (int(d['depth'].bin_end.max()) / 1e3):.3f} mm/kb",
          file=sys.stderr)
    plotted = pd.DataFrame(rows)
    if os.environ.get("FIG_PREVIEW_DIR"):          # coder's look during iteration only: never a product
        fs.save(fig, FIG, data=plotted, outdir=os.environ["FIG_PREVIEW_DIR"], colour_scale="FAMILY", strict=False)
        return
    fs.save(fig, FIG, data=plotted, outdir=out, colour_scale="FAMILY")
    figio.report(FIG)


if __name__ == "__main__":
    figio.main_guard(main, FIG)
