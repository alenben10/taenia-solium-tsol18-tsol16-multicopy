"""Array / synteny rows (module_spec.md section 9; STYLE_GUIDE 7.4)."""
from __future__ import annotations

from dataclasses import dataclass, field
from typing import Sequence

import numpy as np
from matplotlib.collections import LineCollection
from matplotlib.patches import Rectangle
from matplotlib.transforms import blended_transform_factory

from . import _state
from . import geometry as G
from . import marks as M
from . import palette as P
from . import semantics as S
from . import text as T
from ._state import LW_AXIS, LW_HAIR

INK, N700, N500, N300, N200, WHITE = P.INK, P.N700, P.N500, P.N300, P.N200, P.WHITE
MM_PT = 72 / 25.4


@dataclass(frozen=True)
class ArrayRow:
    species: str                      # tag
    sequence: str                     # chromosome / scaffold / contig name (roman)
    start_bp: int
    end_bp: int
    reversed: bool = False
    anchors: Sequence[float] = ()     # bp
    loci: Sequence[tuple] = ()        # (start_bp, end_bp, family label)
    other_genes: Sequence[tuple] = ()  # (start_bp, end_bp)


LOCUS_MIN_PT = 0.75
REVERSED_SLOT_PT = 10.0


def reversed_handle(label: str = "row drawn reversed"):
    """key entry for the '←' of reversed rows (A-027)"""
    return _ArrowHandle(label)


class _ArrowHandle:
    def __init__(self, label):
        self._label = label

    def get_label(self):
        return self._label


def _arrow_handler():
    from matplotlib.legend_handler import HandlerBase
    from matplotlib.text import Text

    class _H(HandlerBase):
        def create_artists(self, legend, orig, x0, y0, w, h, fs, trans):
            return [Text(x0 + w / 2, y0 + h / 2, "←", ha="center", va="center", transform=trans)]
    return _H()


def array_plot(ax, rows: Sequence[ArrayRow], links: Sequence[tuple[int, float, int, float]], *, scale_bar_bp: int,
               interval: tuple[int, float, float, str] | None = None, max_links: int = 40) -> None:
    """Rows top to bottom (tree order), italic species name at the left with the sequence in roman, T. solium bold,
    '←' after the label of a reversed row. Chromosome 0.5-pt n500; anchors = 2.5-mm ink ticks; family loci 3-mm
    FAMILY boxes; other genes n300 boxes; links (row_i, bp_i, row_j, bp_j) 0.35-pt n300 under the marks (more than
    `max_links` per pair of rows -> one n200 band); interval (row, start_bp, end_bp, label) = tint(blue) band with a
    direct label. x = bp from each row's window start, in kb; a scale bar replaces the axis."""
    _state.require_use()
    if len(rows) > 6:
        raise ValueError("at most six rows per panel")
    span = max(r.end_bp - r.start_bp for r in rows)

    def xr(i, bp):
        r = rows[i]
        return ((r.end_bp - bp) if r.reversed else (bp - r.start_bp)) / 1e3
    # links first (under the marks)
    by_pair = {}
    for i, bi, j, bj in links:
        by_pair.setdefault((i, j), []).append((bi, bj))
    for (i, j), lst in by_pair.items():
        if len(lst) > max_links:
            xs_i = [xr(i, b) for b, _ in lst]
            xs_j = [xr(j, b) for _, b in lst]
            from matplotlib.patches import Polygon
            ax.add_patch(Polygon([(min(xs_i), i + 0.18), (max(xs_i), i + 0.18), (max(xs_j), j - 0.18),
                                  (min(xs_j), j - 0.18)], closed=True, facecolor=N200, edgecolor="none",
                                 linewidth=0, zorder=1))
        else:
            segs = [[(xr(i, a), i + (0.18 if j > i else -0.18)), (xr(j, b), j - (0.18 if j > i else -0.18))]
                    for a, b in lst]
            ax.add_collection(LineCollection(segs, colors=N300, linewidths=LW_HAIR, zorder=1))
    for i, r in enumerate(rows):
        tr = G.y_points(ax, i)
        ax.plot([0, (r.end_bp - r.start_bp) / 1e3], [i, i], color=N500, linewidth=LW_AXIS, zorder=2,
                solid_capstyle="butt")
        for a, b in r.other_genes:
            x0, x1 = sorted((xr(i, a), xr(i, b)))
            ax.add_patch(Rectangle((x0, -1.5 * MM_PT / 2 * 1.4), x1 - x0, 1.5 * MM_PT * 1.4, facecolor=N300,
                                   edgecolor="none", linewidth=0, transform=tr, zorder=3))
        for a in r.anchors:
            ax.plot([xr(i, a)] * 2, [-1.25 * MM_PT, 1.25 * MM_PT], transform=tr, color=INK, linewidth=LW_AXIS,
                    zorder=5, solid_capstyle="butt")
        for a, b, fam in r.loci:
            # family loci: 3-mm boxes ABOVE the anchors, never narrower than 0.75 pt (A-026, A-065): a box whose
            # span is narrower than that on the page is drawn as a 0.75-pt bar of the same colour and height
            x0, x1 = sorted((xr(i, a), xr(i, b)))
            cls = S.family_of(fam) if isinstance(fam, str) else fam
            M.family_cell(ax, x0, -1.5 * MM_PT, x1 - x0, 3.0 * MM_PT, cls, transform=tr, zorder=6)
            (bar,) = ax.plot([(x0 + x1) / 2] * 2, [-1.5 * MM_PT, 1.5 * MM_PT], transform=tr, color=cls.colour,
                             linewidth=LOCUS_MIN_PT, solid_capstyle="butt", zorder=6.1)
            bar._fs_locus_bar = True
        # row label at the left: species (italic, T. solium bold) + sequence (roman) + arrow when reversed
        sp = S.species_entry(r.species)
        trl = blended_transform_factory(ax.transAxes, ax.transData)
        lab = T.species(r.species, bold=sp.focal) + f" {r.sequence}"
        # 'reversed': ONE fixed place in every panel -- a small arrow directly left of the track; the row label stands
        # left of the arrow slot whether or not the row is reversed (A-027); key entry: reversed_handle()
        ax.annotate(lab, (0, i), xycoords=trl, xytext=(-4 - REVERSED_SLOT_PT, 0), textcoords="offset points",
                    ha="right", va="center")
        if r.reversed:
            ax.annotate("←", (0, i), xycoords=trl, xytext=(-3, 0), textcoords="offset points", ha="right",
                        va="center")
    if interval is not None:
        i, a, b, label = interval
        x0, x1 = sorted((xr(i, a), xr(i, b)))
        tr = G.y_points(ax, i)
        ax.add_patch(Rectangle((x0, -2.4 * MM_PT), x1 - x0, 4.8 * MM_PT, facecolor=P.tint(P.BLUE, 0.25),
                               edgecolor="none", linewidth=0, transform=tr, zorder=0))
        ax.annotate(label, ((x0 + x1) / 2, i), xytext=(0, -2.4 * MM_PT - 1), textcoords="offset points",
                    ha="center", va="top", color=N700)
    # scale bar instead of an axis
    _state.declare_number(scale_bar_bp, source="scale-bar length (bp)")
    yb = len(rows) - 0.35
    ax.plot([0, scale_bar_bp / 1e3], [yb, yb], color=INK, linewidth=1.0, solid_capstyle="butt")
    ax.annotate(T.kb(scale_bar_bp, 0) if scale_bar_bp >= 1000 else f"{T.num(scale_bar_bp)} bp", (0, yb),
                xytext=(0, -2), textcoords="offset points", ha="left", va="top")
    ax.set_xlim(-0.01 * span / 1e3, span / 1e3 * 1.01)
    ax.set_ylim(len(rows) - 0.1, -0.6)
    ax.axis("off")
