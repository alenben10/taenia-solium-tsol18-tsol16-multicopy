"""Study-design flow diagram (module_spec.md section 9; STYLE_GUIDE 7.10).

Boxes: white, 0.5-pt ink edge, square corners, 8-pt text, at most three lines; sources n100 fill at the left,
analyses in the middle, claims bold at the right. Arrows: 0.75-pt ink, small filled heads, orthogonal connectors only
(left to right, top to bottom). Optional 2-mm colour block (FAMILY class or genotype) at the left edge of a box.
"""
from __future__ import annotations

from dataclasses import dataclass
from typing import Sequence

from matplotlib.patches import FancyArrowPatch, Rectangle
from matplotlib.path import Path as MPath

from . import _state
from . import palette as P
from . import semantics as S
from ._state import LW_AXIS, LW_CTX

INK, N100, WHITE = P.INK, P.N100, P.WHITE
MM_PT = 72 / 25.4


@dataclass(frozen=True)
class Box:
    key: str
    column: int
    row: float
    lines: tuple
    kind: str                      # "source" | "analysis" | "claim"
    colour: str | None = None      # FAMILY class key/label or genotype key: 2-mm block at the left edge


def flow(ax, boxes: Sequence[Box], arrows: Sequence[tuple[str, str]], *, col_gap: float = 0.35,
         row_height: float = 1.0) -> dict:
    """Lay out boxes on a column/row grid in an axes without spines. Box widths per column follow the longest text
    of the column (measured). Returns {key: (x0, y0, x1, y1)} in data units."""
    _state.require_use()
    for b in boxes:
        if len(b.lines) > 3:
            raise ValueError(f"box {b.key}: at most three lines")
        if b.kind not in ("source", "analysis", "claim"):
            raise ValueError(f"box {b.key}: kind must be source, analysis or claim")
    fig = ax.get_figure(root=True)
    ax.axis("off")
    ncol = max(b.column for b in boxes) + 1
    nrow = max(b.row for b in boxes) + 1
    ax.set_xlim(0, ncol)
    ax.set_ylim(nrow, 0)
    fig.draw_without_rendering()
    r = fig.canvas.get_renderer()
    texts = {}
    for b in boxes:
        t = ax.text(b.column + 0.5, b.row + 0.5, "\n".join(b.lines), ha="center", va="center", linespacing=1.05,
                    fontweight="bold" if b.kind == "claim" else "normal", zorder=4)
        texts[b.key] = t
    # measure in data units
    inv = ax.transData.inverted()
    widths = {}
    heights = {}
    for b in boxes:
        bb = texts[b.key].get_window_extent(r)
        (x0, y0), (x1, y1) = inv.transform([(bb.x0, bb.y0), (bb.x1, bb.y1)])
        widths.setdefault(b.column, 0)
        widths[b.column] = max(widths[b.column], abs(x1 - x0))
        heights[b.key] = abs(y1 - y0)
    pad_x = 0.04
    pad_y = 0.12
    geo = {}
    for b in boxes:
        w = min(widths[b.column] + 2 * pad_x + (0.06 if b.colour else 0), 1 - col_gap / 2)
        h = max(heights[b.key] + 2 * pad_y, 0.5 * row_height)
        cx, cy = b.column + 0.5, b.row + 0.5
        x0, y0 = cx - w / 2, cy - h / 2
        fc = N100 if b.kind == "source" else WHITE
        ax.add_patch(Rectangle((x0, y0), w, h, facecolor=fc, edgecolor=INK, linewidth=LW_AXIS, joinstyle="miter",
                               zorder=2))
        if b.colour:
            try:
                cls = S.family_of(b.colour)
                kw = cls.patch_kw()
            except KeyError:
                kw = dict(facecolor=S.GENOTYPE[b.colour], edgecolor="none", linewidth=0)
            ax.add_patch(Rectangle((x0, y0), 0.05, h, zorder=3, **kw))
            texts[b.key].set_x(cx + 0.025)
        geo[b.key] = (x0, y0, x0 + w, y0 + h)
    for a, c in arrows:
        ax0, ay0, ax1, ay1 = geo[a]
        bx0, by0, bx1, by1 = geo[c]
        A = next(b for b in boxes if b.key == a)
        B = next(b for b in boxes if b.key == c)
        if B.column > A.column:
            p0 = (ax1, (ay0 + ay1) / 2)
            p1 = (bx0, (by0 + by1) / 2)
            if abs(p0[1] - p1[1]) < 1e-9:
                verts = [p0, p1]
            else:
                xm = (ax1 + bx0) / 2
                verts = [p0, (xm, p0[1]), (xm, p1[1]), p1]
        elif B.column == A.column and B.row > A.row:
            verts = [((ax0 + ax1) / 2, ay1), ((bx0 + bx1) / 2, by0)]
        else:
            raise ValueError(f"arrow {a} -> {c}: only left to right or top to bottom")
        path = MPath(verts, [MPath.MOVETO] + [MPath.LINETO] * (len(verts) - 1))
        ax.add_patch(FancyArrowPatch(path=path, arrowstyle="-|>,head_length=3.5,head_width=1.8", color=INK,
                                     linewidth=LW_CTX, shrinkA=0, shrinkB=0, joinstyle="miter", zorder=1,
                                     mutation_scale=1))
    return geo
