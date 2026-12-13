"""Locus tracks, gene structures, splice arcs, lollipops, enlargement (module_spec.md section 7; STYLE_GUIDE 7.2-7.3).

Positions are given in bp; the axes are in kb (or Mb above 1,000 kb). Heights of boxes are physical (mm), drawn with
point-based transforms, so a 2.5-mm gene box stays 2.5 mm whatever the row height.
"""
from __future__ import annotations

import math
import re
from dataclasses import dataclass, field
from typing import Mapping, Sequence

import numpy as np
from matplotlib.patches import ConnectionPatch, PathPatch, Rectangle
from matplotlib.path import Path as MPath
from matplotlib.transforms import ScaledTranslation, blended_transform_factory

from . import _state
from . import geometry as G
from . import marks as M
from . import palette as P
from . import semantics as S
from . import text as T
from ._state import LW_AXIS, LW_CTX, LW_EMPH, LW_HAIR, MS, MS_OPEN, refuse

INK, N700, N500, N300, N200, N100, WHITE = P.INK, P.N700, P.N500, P.N300, P.N200, P.N100, P.WHITE
MM_PT = 72 / 25.4


@dataclass(frozen=True)
class GeneModel:
    name: str
    family: str | None
    strand: str
    exons: tuple
    cds: tuple | None = None
    source: str = ""
    label: str | None = None      # display text; default: checked italic gene name, or the roman ID


@dataclass(frozen=True)
class VariantSite:
    position_bp: int
    label: str
    counts: Mapping[str, tuple]   # accession -> (k, n)


_ID_RE = re.compile(r"^(?:TsM_\d+|[A-Z]{2,4}\d{4,}|[A-Za-z]+_\d+|[A-Z][A-Za-z]*\d+[A-Za-z0-9._-]*)$")


def gene_label(m: GeneModel) -> tuple[str, bool]:
    """(text, italic?) for a gene model: names from the synonym table are italic genes, database IDs are roman"""
    if m.label is not None:
        return m.label, False
    try:
        T.gene(m.name)
        return m.name, True
    except KeyError:
        if _ID_RE.match(m.name):
            return m.name, False
        raise


def _box(ax, x0, x1, row, h_pt, cls, *, open_style=False, zorder=3):
    tr = G.y_points(ax, row)
    if open_style:
        r = Rectangle((x0, -h_pt / 2), x1 - x0, h_pt, facecolor=WHITE, edgecolor=INK, linewidth=LW_CTX,
                      transform=tr, zorder=zorder)
        ax.add_patch(r)
        return [r]
    if cls is None:
        r = Rectangle((x0, -h_pt / 2), x1 - x0, h_pt, facecolor=INK, edgecolor="none", linewidth=0, transform=tr,
                      zorder=zorder)
        ax.add_patch(r)
        return [r]
    return M.family_cell(ax, x0, -h_pt / 2, x1 - x0, h_pt, cls, transform=tr, zorder=zorder)


def _chevrons(ax, x0, x1, row, strand):
    """strand chevrons on an intron line (0.35-pt ink), about one per 8 % of the axis width, at most six"""
    if x1 <= x0:
        return
    tr = G.y_points(ax, row)
    lo, hi = sorted(ax.get_xlim())
    k = max(1, min(6, int((x1 - x0) / (hi - lo) / 0.08)))
    d = (hi - lo) * 0.006
    if (x1 - x0) < 4 * d:
        return
    for x in np.linspace(x0, x1, k + 2)[1:-1]:
        s = d if strand == "+" else -d
        ax.plot([x - s, x + s, x - s], [-1.6, 0, 1.6], transform=tr, color=INK, linewidth=LW_HAIR, zorder=3,
                solid_joinstyle="miter")


def _evidence_tr(ax, row):
    """points measured from (right edge of the axes, data row `row` minus 1 mm): the 2-mm evidence mark"""
    fig = ax.get_figure(root=True)
    base = blended_transform_factory(ax.transAxes, ax.transData)
    return G.pt_transform(fig) + ScaledTranslation(1.0, row, base) + ScaledTranslation(0, -1.0 / 25.4,
                                                                                       fig.dpi_scale_trans)


class GeneStructure:
    """Gene models at gene scale (5' at the left; minus strand flipped when flip_minus) with splice arcs."""

    def __init__(self, ax, start_bp: int, end_bp: int, *, flip_minus: bool = True, axis: bool = True):
        _state.require_use()
        self.ax, self.start, self.end, self.flip = ax, start_bp, end_bp, flip_minus
        self.div = T.position_axis(ax, start_bp, end_bp, unit_on_last_tick=False) if axis else 1e3
        if not axis:
            ax.set_xlim(start_bp / 1e3, end_bp / 1e3)
        ax.set_yticks([])
        ax.spines["left"].set_visible(False)
        self._rows = []
        self._flipped = False

    def x(self, bp):
        return np.asarray(bp, float) / self.div

    STYLES = {"supported": "supported", "filled": "supported", "rival": "rival", "open": "rival"}

    def model(self, m: GeneModel, row: float, *, style: str = "supported", row_label: str | None = None,
              colour_by_family: bool = True, name: bool = True, evidence: str | None = None) -> None:
        """ONE gene-model convention for main and supplementary figures (STYLE_AMENDMENTS 7): style 'supported' = the
        model supported by the spliced reads, exons filled in its FAMILY colour (ink in a GENOTYPE figure); style
        'rival' = every other model, white boxes with a 0.75-pt ink edge ('filled' / 'open' are the old names).
        CDS full height (3 mm), UTR half height, introns 0.5-pt ink with chevrons. Evidence class is never the box
        fill: `evidence` (a MODEL_EVIDENCE file value) adds a separate 2-mm evidence mark right of the row.
        row_label: words at the left ('curated', 'WBPS19', 'GenBank')."""
        if style not in self.STYLES:
            raise ValueError(f"gene-model style {style!r}: 'supported' or 'rival'")
        style = "open" if self.STYLES[style] == "rival" else "filled"
        ax = self.ax
        if self.flip and m.strand == "-" and not self._flipped:
            ax.invert_xaxis()
            self._flipped = True
        cls = (S.family_of(m.family) if (m.family and colour_by_family) else None)
        ex = sorted(m.exons)
        tr = G.y_points(ax, row)
        ax.plot(self.x([ex[0][0], ex[-1][1]]), [0, 0], transform=tr, color=INK, linewidth=LW_AXIS, zorder=2)
        for (a, b), (c, d) in zip(ex[:-1], ex[1:]):
            _chevrons(ax, *self.x([b, c]), row, "+" if m.strand == "+" else "-")
        h = 3.0 * MM_PT
        for a, b in ex:
            if m.cds:
                ca, cb = max(a, m.cds[0]), min(b, m.cds[1])
                if ca < cb:
                    _box(ax, *self.x([ca, cb]), row, h, cls, open_style=(style == "open"))
                for ua, ub in ((a, min(b, m.cds[0])), (max(a, m.cds[1]), b)):
                    if ua < ub:
                        _box(ax, *self.x([ua, ub]), row, h / 2, cls, open_style=(style == "open"))
            else:
                _box(ax, *self.x([a, b]), row, h, cls, open_style=(style == "open"))
        if row_label:
            trl = blended_transform_factory(ax.transAxes, ax.transData)
            ax.annotate(row_label, (0, row), xycoords=trl, xytext=(-4, 0), textcoords="offset points", ha="right",
                        va="center")
        if name:
            txt, it = gene_label(m)
            if m.strand == "-" and self.flip:
                txt = f"{txt} (− strand)"
            xe = self.x(ex[-1][1]) if not self._flipped else self.x(ex[0][0])
            t = ax.annotate(txt, (float(self.x(ex[-1][1] if m.strand == "+" or not self.flip else ex[0][0])), row),
                            xytext=(4, 0), textcoords="offset points", ha="left", va="center")
            if it:
                t.set_fontstyle("italic")
        if evidence is not None:
            lv = S.level("MODEL_EVIDENCE", evidence)
            ax.add_patch(Rectangle((3.0, 0), 2.0 * MM_PT, 2.0 * MM_PT, transform=_evidence_tr(ax, row),
                                   clip_on=False, zorder=3, **lv.patch_kw()))
        self._rows.append(row)

    ARC_MAX_MM = 9.0     # A-045: an arc never grows beyond 9 mm, whatever its span
    ARC_LEVEL_MM = (3.0, 6.2, 9.0)

    def splice_arcs(self, junctions: Sequence[tuple[int, int, int]], row: float, *, side: str = "above",
                    library_label: str | None = None, height_pt: float | None = None) -> None:
        """one arc per junction (donor, acceptor, unique spliced fragments), 0.75-pt ink, count at the apex with
        thousands separator. Height by nesting level (an arc that contains another is one level higher): 3, 6.2 and
        9 mm, never more than 9 mm (A-045). A junction with 0 reads is a FLAT dashed bracket 1.5 mm from the model
        with '0' -- never the tallest mark. Library 1 above the model, library 2 below. The counts must be columns of
        the plotted data. height_pt (old fixed height) is refused above 9 mm."""
        ax = self.ax
        sgn = 1 if side == "above" else -1
        tr = G.y_points(ax, row)
        base = sgn * 3.0 * MM_PT / 2 + sgn * 0.5
        if height_pt is not None and height_pt > self.ARC_MAX_MM * MM_PT + 1e-6:
            refuse(ax, "13 min-size", "splice_arcs()", f"arc height {height_pt / MM_PT:.1f} mm > 9 mm")
        js = [(min(d, a), max(d, a), n) for d, a, n in junctions]
        level = {}
        for i, (d, a, n) in sorted(enumerate(js), key=lambda t: t[1][1] - t[1][0]):
            inner = [level[j] for j, (d2, a2, n2) in enumerate(js) if j in level and d <= d2 and a2 <= a and j != i
                     and n2 != 0]
            level[i] = (max(inner) + 1) if inner else 0
        top = 0.0
        for i, (d, a, n) in enumerate(js):
            x0, x1 = self.x([d, a])
            if n == 0:
                h = base + sgn * 1.5 * MM_PT
                ax.plot([x0, x0, x1, x1], [base, h, h, base], transform=tr, color=INK, linewidth=LW_CTX,
                        linestyle=(0, (2, 1.5)), zorder=3, solid_joinstyle="miter")
                ax.text((x0 + x1) / 2, h + sgn * 1.0, "0", transform=tr, ha="center",
                        va="bottom" if sgn > 0 else "top", zorder=4)
                top = max(top, 1.5 * MM_PT + 10)
                continue
            hmm = self.ARC_LEVEL_MM[min(level[i], len(self.ARC_LEVEL_MM) - 1)]
            if height_pt is not None:
                hmm = min(height_pt / MM_PT, self.ARC_MAX_MM)
            hgt = base + sgn * hmm * MM_PT
            path = MPath([(x0, base), (x0, hgt * 1.33 - base * 0.33), (x1, hgt * 1.33 - base * 0.33), (x1, base)],
                         [MPath.MOVETO, MPath.CURVE4, MPath.CURVE4, MPath.CURVE4])
            ax.add_patch(PathPatch(path, facecolor="none", edgecolor=INK, linewidth=LW_CTX, transform=tr, zorder=3))
            ax.text((x0 + x1) / 2, hgt + sgn * 1.0, T.num(n), transform=tr, ha="center",
                    va="bottom" if sgn > 0 else "top", zorder=4)
            top = max(top, hmm * MM_PT + 10)
        if library_label:
            trl = blended_transform_factory(ax.transAxes, ax.transData)
            # at the height of the arc apex (clear of the row label, which sits at the model's centre line)
            ax.annotate(library_label, (0, row), xycoords=trl, xytext=(-4, sgn * (abs(base) + top - 8)),
                        textcoords="offset points", ha="right", va="bottom" if sgn > 0 else "top", color=N700)

    def coverage(self, positions_bp, fragments, *, row: float, ymax: float, height_mm: float = 8.0,
                 label: str = "Fragments") -> object:
        """n300 filled step above the arcs with its own y axis (a child axes of `ax`, same x)"""
        ax = self.ax
        fig = ax.get_figure(root=True)
        tr = fig.dpi_scale_trans + ScaledTranslation(0, 1, ax.transAxes)
        cax = ax.inset_axes([0, 0.06, ax.get_position().width * fig.get_figwidth(), height_mm / 25.4],
                            transform=tr)
        cax.sharex(ax)
        x = self.x(positions_bp)
        cax.fill_between(x, 0, fragments, step="mid", color=N300, linewidth=0)
        cax.step(x, fragments, where="mid", color=INK, linewidth=LW_AXIS)
        cax.set_ylim(0, ymax)
        cax.tick_params(labelbottom=False, bottom=False)
        cax.spines["bottom"].set_visible(False)
        cax.set_ylabel(label)
        return cax

    def scale_bar(self, length_bp: int, *, row: float | None = None) -> None:
        """1-pt ink bar at the bottom left with its length ('500 bp')"""
        ax = self.ax
        _state.declare_number(length_bp, source="scale-bar length (bp)")
        x0 = ax.get_xlim()[0] if not self._flipped else ax.get_xlim()[1]
        L = length_bp / self.div
        y = ax.get_ylim()[0] if row is None else row
        tr = blended_transform_factory(ax.transData, ax.transAxes)
        ax.plot([x0, x0 + L], [0.04, 0.04], transform=tr, color=INK, linewidth=1.0, solid_capstyle="butt",
                clip_on=False)
        ax.annotate(f"{T.num(length_bp)} bp", (x0, 0.04), xycoords=tr, xytext=(0, 2), textcoords="offset points",
                    ha="left", va="bottom")


def protein_row(ax, row: float, length_aa: int, domains: Sequence[tuple], *, signal_peptide: tuple | None = None,
                tm: Sequence[tuple] = (), gpi: tuple | None = None, label: str | None = None,
                scale_bar_aa: int | None = 100) -> None:
    """protein architecture on an amino-acid axis: 0.5-pt ink backbone, domains (start, end, family label) 3 mm high
    in FAMILY colours, predicted signal peptide / TM / GPI signal as 1.5-mm ink / n700 / n500 blocks"""
    _state.require_use()
    tr = G.y_points(ax, row)
    ax.plot([0, length_aa], [0, 0], transform=tr, color=INK, linewidth=LW_AXIS, zorder=2)
    h = 3.0 * MM_PT
    for a, b, fam in domains:
        M.family_cell(ax, a, -h / 2, b - a, h, fam, transform=tr, zorder=3)
    for blk, c in ((signal_peptide, INK), (gpi, N500)):
        if blk:
            ax.add_patch(Rectangle((blk[0], -h / 4), blk[1] - blk[0], h / 2, facecolor=c, edgecolor="none",
                                   linewidth=0, transform=tr, zorder=3))
    for a, b in tm:
        ax.add_patch(Rectangle((a, -h / 4), b - a, h / 2, facecolor=N700, edgecolor="none", linewidth=0,
                               transform=tr, zorder=3))
    if label:
        trl = blended_transform_factory(ax.transAxes, ax.transData)
        ax.annotate(label, (0, row), xycoords=trl, xytext=(-4, 0), textcoords="offset points", ha="right",
                    va="center")
    ax.set_yticks([])
    ax.spines["left"].set_visible(False)


# ===================================================================================== locus figure
class LocusFigure:
    """A locus panel: a stack of rows over one shared position axis (kb, or Mb above 1,000 kb).

    Rows are created in call order (depth, gc, genes, junctions, lollipops, enlarge); call finish() last, then
    fs.panel_letters. finish() fixes row heights in mm, hides inner x axes, writes the single y title of the depth
    stack and the feature-band labels, and returns the axes top to bottom."""

    HEIGHTS_MM = {"depth": 13.0, "gc": 8.0, "genes": 7.0, "junctions": 9.0, "lollipops": 16.0, "gap": 6.0,
                  "enlarge": 16.0}

    def __init__(self, parent, start_bp: int, end_bp: int, *, contig_label: str | None = None):
        _state.require_use()
        self.parent, self.start, self.end, self.contig = parent, start_bp, end_bp, contig_label
        self.div = 1e6 if (end_bp - start_bp) > 1e6 else 1e3
        self.rows: list[tuple[str, object]] = []
        self.bands: list[tuple] = []
        self._gs = parent.add_gridspec(1, 1)
        self._axis_row = None
        self._enlarged = None
        self._depth_ylim = None
        self._heights = dict(self.HEIGHTS_MM)
        self._gene_classes: dict = {}
        self.brackets: list = []
        self.gene_handles: list = []

    def _x(self, bp):
        return np.asarray(bp, float) / self.div

    def _new(self, kind):
        share = self.rows[0][1] if self.rows and kind != "enlarge" else None
        ax = self.parent.add_subplot(self._gs[0, 0], sharex=share)
        ax.set_xlim(self.start / self.div, self.end / self.div)
        self.rows.append((kind, ax))
        return ax

    MIN_DEPTH_ROW_MM = 12.0

    @staticmethod
    def depth_ticks(ymax: float) -> list:
        """the one tick rule of every depth row: 0, 2, 4, 6 up to ymax 7; 0, 4, 8 (12 ...) above"""
        return [0, 2, 4, 6] if ymax <= 7 + 1e-9 else [t for t in range(0, int(ymax) + 1, 4)]

    def depth(self, accession: str, positions_bp, ratio, *, ymax: float = 7.0, window_bp: int | None = None):
        """depth relative to single-copy depth of one library: n300 filled step, 0.5-pt ink outline, reference line
        at 1; the two-line library label stands OUTSIDE the row at the right, centred on it (never on the trace);
        ticks 0, 2, 4, 6 up to ymax 7, 0, 4, 8 above; one ymax for all rows; row height >= 12 mm (lint 13 min-size).
        Only libraries usable for depth."""
        lib = S.LIBRARY[accession]
        if not lib.usable_for_depth:
            raise ValueError(f"{accession} is not usable for depth (never drawn as a depth row)")
        if self._depth_ylim is None:
            self._depth_ylim = ymax
        elif abs(self._depth_ylim - ymax) > 1e-9:
            refuse(self.parent, "13 depth-rows", f"depth row {accession}", "all depth rows of a locus figure share "
                   f"one y range (ymax {self._depth_ylim:g} and {ymax:g})")
        ax = self._new("depth")
        x = self._x(positions_bp)
        y = np.asarray(ratio, float)
        ax.fill_between(x, 0, y, step="mid", color=N300, linewidth=0, zorder=2)
        ax.step(x, y, where="mid", color=INK, linewidth=LW_AXIS, zorder=3)
        ax.axhline(1, color=N500, linewidth=LW_AXIS, linestyle=M.DASH_REF, zorder=3.5)
        ax.set_ylim(0, ymax)
        ax.set_yticks(self.depth_ticks(ymax))
        t = ax.text(4.0, 0.5, S.library_label(accession, two_lines=True), transform=G.x_points_from_axes(
            ax, 1.0, y_data=False), ha="left", va="center", linespacing=1.05, zorder=5, clip_on=False)
        t._fs_row_label = True
        ax._fs_min_height_mm = self.MIN_DEPTH_ROW_MM
        return ax

    def gc(self, positions_bp, gc_fraction, *, genome_mean: float):
        ax = self._new("gc")
        x = self._x(positions_bp)
        y = 100 * np.asarray(gc_fraction, float)
        ax.fill_between(x, 0, y, step="mid", color=N300, linewidth=0, zorder=2)
        ax.step(x, y, where="mid", color=INK, linewidth=LW_AXIS, zorder=3)
        ax.axhline(100 * genome_mean, color=N500, linewidth=LW_AXIS, linestyle=M.DOT_REF, zorder=3.5)
        ax.set_ylim(20, 60)
        ax.set_yticks([20, 40, 60])
        ax.set_ylabel("GC (%)")
        return ax

    def band(self, start_bp: int, end_bp: int, label: str, *, colour: str) -> None:
        """tint band behind all depth rows, labelled once above the top row ('5.36-kb unit')"""
        if not P.is_allowed(colour):
            raise KeyError(f"band colour {colour!r} not in the palette (use fs.tint)")
        self.bands.append((start_bp, end_bp, label, colour))

    BRACKET_LABEL_PT = 5.5   # label box 2 pt above the bracket line: descenders keep > 1 pt (the raster test's distance)

    def bracket(self, start_bp: int, end_bp: int, label: str, *, label_pt: float | None = None) -> None:
        """a feature bracket (flank, deletion) above the top depth row: 0.5-pt ink bracket 1-3 pt above the row with its
        label centred above it, the label box BRACKET_LABEL_PT above the row (WP-STYLE request 9)"""
        self.brackets.append((start_bp, end_bp, label, self.BRACKET_LABEL_PT if label_pt is None else label_pt))

    def genes(self, models: Sequence[GeneModel], *, colour_by_family: bool = True, show_exons: bool = True):
        """gene row on the position axis: every gene as its exon-intron glyph (exons 2.5 mm high in the FAMILY
        colour, or ink when colour_by_family is False; introns 0.5-pt ink) -- never a solid span box for a gene whose
        exons are known (A-034, A-068; show_exons is kept for compatibility and ignored). Name in italics right of
        the glyph (left of the last glyph when it would leave the row). A 'divergent, nearest type' tint needs its key
        entry: the handles of every class drawn are in `self.gene_handles` (lint 8 key-missing)."""
        ax = self._new("genes")
        self._axis_row = ax
        h = 2.5 * MM_PT
        tr = G.y_points(ax, 0.5)
        span = max(self.end - self.start, 1)
        last_end = max(max(b for a, b in m.exons) for m in models) if models else None
        for m in models:
            cls = S.family_of(m.family) if (m.family and colour_by_family) else None
            ex = sorted(m.exons)
            if len(ex) > 1:
                ax.plot(self._x([ex[0][0], ex[-1][1]]), [0, 0], transform=tr, color=INK, linewidth=LW_AXIS, zorder=2)
            for a, b in ex:
                _box(ax, *self._x([a, b]), 0.5, h, cls)
            if cls is not None and cls.key not in self._gene_classes:
                self._gene_classes[cls.key] = cls
            txt, it = gene_label(m)
            end = ex[-1][1]
            left = (end == last_end and (end - self.start) / span > 0.85)
            t = ax.annotate(txt, (float(self._x(ex[0][0] if left else end)), 0.5), xytext=(-3 if left else 3, 0),
                            textcoords="offset points", ha="right" if left else "left", va="center")
            if it:
                t.set_fontstyle("italic")
        self.gene_handles = [M.family_handle(c) for c in self._gene_classes.values()]
        divs = [c.label for c in self._gene_classes.values() if c.divergent_of]
        if divs:
            fig = ax.get_figure(root=True)
            fig._fs_needs_key = list(getattr(fig, "_fs_needs_key", [])) + divs
        ax.set_ylim(0, 1)
        ax.set_yticks([])
        ax.spines["left"].set_visible(False)
        return ax

    JUNCTION_DEPTH_MM = {"head_to_tail": 6.0, "unit_to_flank": 10.0, "inverted": 14.0}
    STUB_MM = 3.0

    def junctions(self, pairs: Sequence[tuple], *, heading: str | None = None):
        """The junction panel (A-031): structural junctions BELOW the position axis.
        pairs: (from_bp, to_bp, value, kind) -- value a count (printed with thousands comma) or a label string such as
        '1.91 (1.18-3.18)' taken from the plotted data; kind a JUNCTION level. Arcs hang at FIXED depths per class
        (head-to-tail 6 mm, unit-to-flank 10 mm, inverted 14 mm), so no label lies between two arcs; the value sits
        under the apex. A junction that leaves the contig (kind 'other_contig', or to_bp None) is a short vertical stub
        under the axis at from_bp with its label DIRECTLY below the stub (no diagonal leaders), in position order.
        `heading`: the row heading at the left that names the quantity ('Junction copies per haploid genome (95%
        interval)'); required when a value is drawn (lint 10 junction-heading)."""
        ax = self._new("junctions")
        fig = ax.get_figure(root=True)
        tr = G.y_points_from_axes(ax, 1.0)
        deepest = 0.0
        stubs = []
        for item in pairs:
            a, b, n, kind = item
            lv = S.level("JUNCTION", kind)
            lab = T.num(n) if isinstance(n, (int, float, np.integer, np.floating)) else str(n)
            if b is None or lv.key in ("other_contig", "unassembled") or a == b:
                stubs.append((a, lab, lv))
                continue
            x0, x1 = self._x([a, b])
            d = self.JUNCTION_DEPTH_MM.get(lv.key, 14.0) * MM_PT
            path = MPath([(x0, -1.0), (x0, -d * 1.33), (x1, -d * 1.33), (x1, -1.0)],
                         [MPath.MOVETO, MPath.CURVE4, MPath.CURVE4, MPath.CURVE4])
            ax.add_patch(PathPatch(path, facecolor="none", edgecolor=lv.colour, linewidth=LW_CTX,
                                   linestyle=lv.linestyle, transform=tr, zorder=3, clip_on=False))
            ax.text((x0 + x1) / 2, -d - 1.5, lab, transform=tr, ha="center", va="top", clip_on=False, zorder=4)
            deepest = max(deepest, d + 12)
        for a, lab, lv in sorted(stubs, key=lambda t: t[0]):
            x = float(self._x(a))
            ax.plot([x, x], [-1.0, -self.STUB_MM * MM_PT], transform=tr, color=lv.colour, linewidth=LW_CTX,
                    linestyle=lv.linestyle if lv.linestyle != "-" else "-", clip_on=False, zorder=3)
            ax.text(x, -self.STUB_MM * MM_PT - 1.5, lab, transform=tr, ha="center", va="top", clip_on=False,
                    linespacing=1.05, zorder=4)
            deepest = max(deepest, self.STUB_MM * MM_PT + 4 + 9.5 * (lab.count("\n") + 1))
        if pairs and not heading:
            refuse(ax, "10 junction-heading", "LocusFigure.junctions()", "the junction row names its quantity "
                   "(heading='Junction copies per haploid genome (95% interval)')")
        if heading:
            hd = ax.text(-4.0, 1.0, heading, transform=G.x_points_from_axes(ax, 0.0, y_data=False), ha="right",
                         va="top", linespacing=1.05, clip_on=False)
            hd._fs_category = True              # a row heading that names the quantity (not counted by the budget)
        if pairs:
            self._heights["junctions"] = max(self.HEIGHTS_MM["junctions"], deepest / MM_PT + 2.0)
        ax.set_ylim(0, 1)
        ax.axis("off")
        return ax

    def lollipops(self, sites: Sequence[VariantSite], *, dodge_bp: float | None = None):
        """allele-fraction lollipops: per site one 0.5-pt ink stem per library (registry order) from 0 to k/n, head =
        the library's GENOTYPE marker; 0/n drawn open on the baseline; site label above, horizontal. y 0-100 %."""
        ax = self._new("lollipops")
        span = (self.end - self.start)
        d = dodge_bp if dodge_bp is not None else span * 0.008
        for s in sites:
            accs = [a for a in S.LIBRARY_ORDER if a in s.counts]
            n = len(accs)
            for i, a in enumerate(accs):
                k, tot = s.counts[a]
                frac = 100.0 * k / tot if tot else 0.0
                x = float(self._x(s.position_bp + (i - (n - 1) / 2) * d))
                ax.plot([x, x], [0, frac], color=INK, linewidth=LW_AXIS, zorder=2, solid_capstyle="butt")
                st = S.library_style(a, filled=False) if k == 0 else S.library_style(a)
                ax.plot([x], [frac], zorder=3, clip_on=False, **st)
            ax.annotate(s.label, (float(self._x(s.position_bp)), 100), xytext=(0, 5), textcoords="offset points",
                        ha="center", va="bottom")
        ax.set_ylim(0, 100)
        ax.set_yticks([0, 50, 100])
        ax.set_ylabel("Reads (%)")
        return ax

    def enlarge(self, start_bp: int, end_bp: int, *, height_mm: float | None = None) -> GeneStructure:
        """second axis below, joined to the position axis by two 0.35-pt n500 connectors leaving below its tick
        labels; both axes in kb of the same contig. height_mm: relative height of the enlargement row (default 16)
        - give it room when arcs, counts and a heading sit inside it"""
        self.rows.append(("gap", None))
        ax = self.parent.add_subplot(self._gs[0, 0])
        self.rows.append(("enlarge", ax))
        if height_mm is not None:
            self._heights["enlarge"] = height_mm
        gs = GeneStructure(ax, start_bp, end_bp, flip_minus=False)
        ax._fs_part_of = self.rows[0][1] if self.rows and self.rows[0][1] is not None else None
        ax.set_xlabel("Position on contig (kb)" if self.div == 1e3 else "Position on contig (Mb)")
        self._enlarged = (start_bp, end_bp, ax)
        return gs

    def finish(self) -> list:
        kinds = [k for k, _ in self.rows]
        hs = [self._heights[k] for k in kinds]
        gs = self.parent.add_gridspec(len(kinds), 1, height_ratios=hs, hspace=0.0)
        axes = []
        for i, (k, ax) in enumerate(self.rows):
            if ax is None:
                continue
            ax.set_subplotspec(gs[i, 0])
            axes.append(ax)
        # position axis: the gene row, else the last non-enlargement row
        main = [ax for k, ax in self.rows if ax is not None and k != "enlarge"]
        axis_ax = self._axis_row or main[-1]
        for ax in main:
            if ax is not axis_ax:
                ax.tick_params(axis="x", labelbottom=False, bottom=False)
                ax.spines["bottom"].set_visible(False)
        T.position_axis(axis_ax, self.start, self.end)
        for ax in main[1:]:
            ax.set_xlim(main[0].get_xlim())
        # bands behind depth rows, label above the top depth row
        depth_axes = [ax for k, ax in self.rows if k == "depth"]
        for a, b, label, colour in self.bands:
            for ax in depth_axes:
                ax.axvspan(*self._x([a, b]), facecolor=colour, edgecolor="none", linewidth=0, zorder=1)
            if depth_axes:
                tr = blended_transform_factory(depth_axes[0].transData, depth_axes[0].transAxes)
                depth_axes[0].annotate(label, (float(np.mean(self._x([a, b]))), 1.0), xycoords=tr, xytext=(0, 2),
                                       textcoords="offset points", ha="center", va="bottom")
        if depth_axes:
            tr = G.y_points_from_axes(depth_axes[0], 1.0)
            for a, b, label, lpt in self.brackets:
                x0, x1 = (float(v) for v in self._x([a, b]))
                depth_axes[0].plot([x0, x0, x1, x1], [1.0, 3.0, 3.0, 1.0], transform=tr, color=INK,
                                   linewidth=LW_AXIS, clip_on=False, solid_joinstyle="miter")
                depth_axes[0].text((x0 + x1) / 2, lpt, label, transform=tr, ha="center", va="bottom",
                                   clip_on=False)
        if depth_axes:
            mid = depth_axes[len(depth_axes) // 2]
            total = sum(self.HEIGHTS_MM["depth"] for _ in depth_axes)
            mid.set_ylabel("Depth relative to\nsingle-copy depth" if total < 50 else
                           "Depth relative to single-copy depth")
        if self._enlarged:
            s, e, zax = self._enlarged
            fig = axis_ax.get_figure(root=True)
            for xa, xb in ((s, 0.0), (e, 1.0)):
                xd = float(self._x(xa))
                t0 = blended_transform_factory(axis_ax.transData, axis_ax.transAxes)
                start_pt = G.pt_transform(fig) + ScaledTranslation(xd, 0, t0)
                axis_ax.plot([0, 0], [0, -15], transform=start_pt, color=N500, linewidth=LW_HAIR, clip_on=False,
                             zorder=1)
                fig.add_artist(ConnectionPatch(xyA=(0, -15), coordsA=start_pt, xyB=(xb, 1), coordsB=zax.transAxes,
                                               color=N500, linewidth=LW_HAIR))
        for ax in axes[1:]:
            if getattr(ax, "_fs_part_of", None) is None:
                ax._fs_part_of = axes[0]
        if self.contig:
            G.row_heading(axes[0], self.contig)
        return axes
