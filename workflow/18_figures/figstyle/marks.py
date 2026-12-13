"""Plot primitives (module_spec.md section 6): dots, ranges, intervals, strips, bars, heat map, colour bar, references,
keys. Every function draws with the registry's colours and the guide's line weights; scripts pass data, not style."""
from __future__ import annotations

import math
from typing import Mapping, Sequence

import numpy as np
from matplotlib.legend_handler import HandlerBase
from matplotlib.lines import Line2D
from matplotlib.patches import Rectangle
from matplotlib.transforms import ScaledTranslation, blended_transform_factory

from . import _state
from . import names as NM
from . import geometry as G
from . import palette as P
from . import semantics as S
from . import text as T
from ._state import LW_AXIS, LW_CTX, LW_DATA, LW_EMPH, LW_HAIR, MS, MS_DENSE, MS_OPEN, refuse, shape_size

INK, N700, N500, N300, N200, N100, WHITE = P.INK, P.N700, P.N500, P.N300, P.N200, P.N100, P.WHITE
DASH_REF = (0, (4, 2))
DOT_REF = (0, (1, 1.5))


def _req():
    _state.require_use()


# ================================================================================================ points
def dots(ax, x, y, *, colour: str = INK, marker: str = "o", filled: bool = True, size: float | None = None,
         zorder: float = 3, clip_on: bool = True, label: str | None = None):
    """filled: colour with a white 0.5-pt edge; open: white face and a 0.75-pt edge in `colour`. `size` is nominal
    (a circle's); the shape factor for equal ink is applied (A-001)."""
    _req()
    if filled:
        kw = dict(markerfacecolor=colour, markeredgecolor=WHITE, markeredgewidth=0.5,
                  markersize=shape_size(marker, size or MS))
    else:
        kw = dict(markerfacecolor=WHITE, markeredgecolor=colour, markeredgewidth=0.75,
                  markersize=shape_size(marker, size or MS_OPEN, False))
    (ln,) = ax.plot(np.atleast_1d(x), np.atleast_1d(y), linestyle="none", marker=marker, zorder=zorder,
                    clip_on=clip_on, label=label, **kw)
    return ln


def class_dots(ax, x, y, cls, *, size: float | None = None, zorder: float = 3, clip_on: bool = True):
    """points of a FamilyClass or Level (family colour, undecided open diamond, mixed split marker ...)"""
    _req()
    if isinstance(cls, str):
        cls = S.family_of(cls)
    (ln,) = ax.plot(np.atleast_1d(x), np.atleast_1d(y), zorder=zorder, clip_on=clip_on, **cls.marker_kw(size))
    return ln


def range_bar(ax, pos: float, lo: float, hi: float, *, width: float, orient: str = "v", colour: str = N300,
              median: float | None = None, zorder: float = 2):
    """filled rectangle from lo to hi (a range, never caps); optional 1.5-pt ink median tick"""
    _req()
    if orient == "v":
        r = Rectangle((pos - width / 2, lo), width, hi - lo, facecolor=colour, edgecolor="none", linewidth=0,
                      zorder=zorder)
    else:
        r = Rectangle((lo, pos - width / 2), hi - lo, width, facecolor=colour, edgecolor="none", linewidth=0,
                      zorder=zorder)
    ax.add_patch(r)
    if median is not None:
        xs, ys = ([pos - width / 2, pos + width / 2], [median] * 2) if orient == "v" else \
            ([median] * 2, [pos - width / 2, pos + width / 2])
        ax.plot(xs, ys, color=INK, linewidth=LW_EMPH, solid_capstyle="butt", zorder=zorder + 0.5)
    return r


def library_points(ax, pos: float, values: Mapping[str, float], *, dodge: float = 0.14, orient: str = "v",
                   draw_range: bool = True, depth: bool = True, filled: bool | None = None) -> None:
    """one marker per library from the registry, dodged in registry order, on top of the range across them.
    depth=True refuses libraries that are not usable for depth."""
    _req()
    accs = [a for a in S.LIBRARY_ORDER if a in values]
    unknown = set(values) - set(accs)
    if unknown:
        raise KeyError(f"libraries not in the registry: {sorted(unknown)}")
    if depth:
        bad = [a for a in accs if not S.LIBRARY[a].usable_for_depth]
        if bad:
            raise ValueError(f"libraries not usable for depth cannot be drawn as depth points: {bad}")
    n = len(accs)
    vals = [values[a] for a in accs if values[a] is not None and not (isinstance(values[a], float)
                                                                       and math.isnan(values[a]))]
    if draw_range and vals:
        range_bar(ax, pos, min(vals), max(vals), width=(n - 1) * dodge + 0.12, orient=orient)
    for k, a in enumerate(accs):
        v = values[a]
        if v is None or (isinstance(v, float) and math.isnan(v)):
            continue
        off = pos + (k - (n - 1) / 2) * dodge
        xy = (off, v) if orient == "v" else (v, off)
        ax.plot([xy[0]], [xy[1]], zorder=3, **S.library_style(a, filled=filled))


def library_handles(accessions: Sequence[str] | None = None, *, range_label: str | None = None,
                    filled: bool | None = None, short: bool = False) -> list:
    """legend handles: one per library (registry order) plus an optional range swatch; `filled` overrides the
    registry default fill (identity is shape + colour)"""
    accs = [a for a in S.LIBRARY_ORDER if accessions is None or a in accessions]
    # short=True: the platform label ('GA IIx', '454 GS20'; <= 3 words, DECLUTTER key budget); the genotype is the
    # colour and is named in the legend
    hs = [Line2D([], [], label=S.LIBRARY[a].platform_label if short else S.library_label(a),
                 **S.library_style(a, filled=filled)) for a in accs]
    if range_label:
        hs.append(Rectangle((0, 0), 1, 1, facecolor=N300, edgecolor="none", linewidth=0, label=range_label))
    return hs


def interval(ax, x, y, lo, hi, *, orient: str = "h", zorder: float = 2) -> None:
    """computed interval (binomial, bootstrap): 0.75-pt ink line with 2-pt caps"""
    _req()
    x, y, lo, hi = map(np.atleast_1d, (x, y, lo, hi))
    if orient == "h":
        ax.errorbar(x, y, xerr=[x - lo, hi - x], fmt="none", ecolor=INK, elinewidth=LW_CTX, capsize=2,
                    capthick=LW_CTX, zorder=zorder)
    else:
        ax.errorbar(x, y, yerr=[y - lo, hi - y], fmt="none", ecolor=INK, elinewidth=LW_CTX, capsize=2,
                    capthick=LW_CTX, zorder=zorder)


def wilson(k: int, n: int, level: float = 0.95) -> tuple[float, float]:
    from statistics import NormalDist
    if n <= 0:
        raise ValueError("n must be positive")
    z = NormalDist().inv_cdf(0.5 + level / 2)
    p = k / n
    den = 1 + z * z / n
    mid = (p + z * z / (2 * n)) / den
    half = z * math.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / den
    return max(0.0, mid - half), min(1.0, mid + half)


def binomial_row(ax, row: float, k: int, n: int, *, accession: str | None = None, level: float = 0.95,
                 scale: float = 1.0, text_x: float = 1.03, filled: bool | None = None, show_counts: bool = True
                 ) -> None:
    """point at k/n with its Wilson interval; 'k/n' at the right (axes fraction text_x); k == 0 -> open marker
    on zero and 'not seen'. k and n must be columns of the plotted data. scale=100 for a per-cent axis."""
    _req()
    lo, hi = wilson(k, n, level)
    p = k / n
    interval(ax, p * scale, row, lo * scale, hi * scale)
    if accession:
        st = S.library_style(accession, size=MS_OPEN, filled=False if k == 0 else filled)
    else:
        st = dict(marker="o", markersize=MS_OPEN, markerfacecolor=WHITE if k == 0 else INK,
                  markeredgecolor=INK if k == 0 else WHITE, markeredgewidth=0.75 if k == 0 else 0.5, linestyle="none")
    ax.plot([p * scale], [row], zorder=3, clip_on=False, **st)
    if k == 0:   # an open marker on the zero line: keep the category labels clear of it
        ax.tick_params(axis="y", pad=2 + MS_OPEN / 2 + 2)
    if not show_counts:          # main figures (DECLUTTER rule 4): the point and its interval only
        return
    tr = blended_transform_factory(ax.transAxes, ax.transData)
    ax.text(text_x, row, NM.frac(k, n) + ("\nnot seen" if k == 0 else ""), transform=tr, ha="left",
            va="center", linespacing=1.05)


def strip(ax, pos: float, values, *, colour=INK, marker: str = "o", open_marker: bool = False, jitter: float = 0.2,
          show_n: bool = True, median: bool = True, orient: str = "v", median_width: float = 0.6) -> None:
    """every point (jitter on the category axis only, fixed seed) with an optional 1.5-pt ink median bar and
    'n = k' above the group. colour: hex, FamilyClass or a family label."""
    _req()
    v = np.asarray(values, float)
    v = v[~np.isnan(v)]
    size = MS_DENSE if len(v) > 20 else MS
    if len(v) >= 50:
        # n >= 50 (STYLE_GUIDE 5.3, A-080): an open 0.5-pt box (quartiles, whiskers to 1.5 IQR) with the outliers as
        # 3-pt points; the median bar is drawn below as usual
        q1, q3 = np.percentile(v, [25, 75])
        iqr = q3 - q1
        lo_w = v[v >= q1 - 1.5 * iqr].min()
        hi_w = v[v <= q3 + 1.5 * iqr].max()
        w = median_width / 2
        if orient == "v":
            ax.add_patch(Rectangle((pos - w, q1), 2 * w, q3 - q1, facecolor="none", edgecolor=INK,
                                   linewidth=LW_AXIS, zorder=3))
            ax.plot([pos, pos], [lo_w, q1], color=INK, linewidth=LW_AXIS, zorder=3)
            ax.plot([pos, pos], [q3, hi_w], color=INK, linewidth=LW_AXIS, zorder=3)
        else:
            ax.add_patch(Rectangle((q1, pos - w), q3 - q1, 2 * w, facecolor="none", edgecolor=INK,
                                   linewidth=LW_AXIS, zorder=3))
            ax.plot([lo_w, q1], [pos, pos], color=INK, linewidth=LW_AXIS, zorder=3)
            ax.plot([q3, hi_w], [pos, pos], color=INK, linewidth=LW_AXIS, zorder=3)
        out = v[(v < lo_w) | (v > hi_w)]
        v_draw = out
        size = MS_DENSE
    else:
        v_draw = v
    if 0 < len(v_draw) <= 20:
        # small groups: values in rank order spread evenly over the jitter width, so that coincident values stand
        # side by side (A-060) -- deterministic, no vertical jitter
        order = np.argsort(np.argsort(v_draw, kind="stable"), kind="stable")
        k = len(v_draw)
        off = pos + ((order - (k - 1) / 2) / max(k - 1, 1) * 2 * jitter if k > 1 else np.zeros(1))
    else:
        off = pos + _state.RNG.uniform(-jitter, jitter, len(v_draw)) if len(v_draw) else np.array([])
    v_all, v = v, v_draw
    xs, ys = (off, v) if orient == "v" else (v, off)
    if isinstance(colour, (S.FamilyClass, S.Level)) or (isinstance(colour, str) and not colour.startswith("#")):
        cls = colour if not isinstance(colour, str) else S.family_of(colour)
        kw = cls.marker_kw(size if cls.filled else MS_OPEN)
        ax.plot(xs, ys, zorder=3, **kw)
    else:
        dots(ax, xs, ys, colour=colour, marker=marker, filled=not open_marker, size=None if open_marker else size)
    v = v_all
    if median and len(v):
        m = float(np.median(v))
        if orient == "v":
            ax.plot([pos - median_width / 2, pos + median_width / 2], [m, m], color=INK, linewidth=LW_EMPH,
                    solid_capstyle="butt", zorder=4)
        else:
            ax.plot([m, m], [pos - median_width / 2, pos + median_width / 2], color=INK, linewidth=LW_EMPH,
                    solid_capstyle="butt", zorder=4)
    if show_n:
        _state.declare_number(len(v), source="number of points drawn by strip()")
        if orient == "v":
            tr = G.y_points_from_axes(ax, 1.0)
            ax.text(pos, 2, T.n_label(len(v)), transform=tr, ha="center", va="bottom")
        else:
            tr = G.x_points_from_axes(ax, 1.0)
            ax.text(3, pos, T.n_label(len(v)), transform=tr, ha="left", va="center")


# ================================================================================================== bars
def nested_bars(ax, labels, outer, inner, *, orient: str = "h", values: bool = True, decimals: int = 0) -> None:
    """narrow ink bar (inner set) inside a wide n300 bar (outer set); category axis without ticks; values at the
    bar ends when there are eight bars or fewer (they must be columns of the plotted data)"""
    _req()
    pos = np.arange(len(labels))
    outer, inner = np.asarray(outer, float), np.asarray(inner, float)
    # bar thickness <= 4 mm (STYLE_GUIDE 5.3) and gap >= 40 % of the slot, measured on the current layout
    fig = ax.get_figure(root=True)
    fig.draw_without_rendering()
    w_mm, h_mm = G.axes_size_mm(ax)
    slot_mm = (h_mm if orient == "h" else w_mm) / max(len(labels), 1)
    th = min(0.6, 4.0 / slot_mm) if slot_mm > 0 else 0.6
    if orient == "h":
        ax.barh(pos, outer, height=th, color=N300, linewidth=0, zorder=2)
        ax.barh(pos, inner, height=th * 0.4, color=INK, linewidth=0, zorder=3)
        ax.set_yticks(pos)
        ax.set_yticklabels(list(labels))
        ax.tick_params(axis="y", length=0)
        ax.set_ylim(len(labels) - 0.5, -0.5)
        ax.spines["left"].set_visible(False)
        ax.set_xlim(0, max(outer.max(), 1e-9) * 1.18)
    else:
        ax.bar(pos, outer, width=th, color=N300, linewidth=0, zorder=2)
        ax.bar(pos, inner, width=th * 0.4, color=INK, linewidth=0, zorder=3)
        ax.set_xticks(pos)
        ax.set_xticklabels(list(labels))
        ax.tick_params(axis="x", length=0)
        ax.set_ylim(0, max(outer.max(), 1e-9) * 1.18)
    if values and len(labels) <= 8:
        for i, (o, n_) in enumerate(zip(outer, inner)):
            s = NM.frac(n_, o) if decimals == 0 else f"{T.num(n_, decimals)}/{T.num(o, decimals)}"
            if orient == "h":
                ax.annotate(s, (o, i), xytext=(3, 0), textcoords="offset points", ha="left", va="center")
            else:
                ax.annotate(s, (i, o), xytext=(0, 2), textcoords="offset points", ha="center", va="bottom")


def nested_handles(outer_label: str, inner_label: str) -> list:
    return [Rectangle((0, 0), 1, 1, facecolor=N300, linewidth=0, edgecolor="none", label=outer_label),
            Rectangle((0, 0), 1, 1, facecolor=INK, linewidth=0, edgecolor="none", label=inner_label)]


def ranked_dots(ax, labels, values, *, colour=INK, open_mask=None, max_rows: int = 15) -> list[int]:
    """ranked horizontal dots, top `max_rows` (the rest belongs in a table); 0.35-pt n200 row guides.
    Returns the indices drawn, top first."""
    _req()
    v = np.asarray(values, float)
    order = list(np.argsort(-v, kind="stable"))[:max_rows]
    om = np.zeros(len(v), bool) if open_mask is None else np.asarray(open_mask, bool)
    for r, i in enumerate(order):
        ax.axhline(r, color=N200, linewidth=LW_HAIR, zorder=1)
        dots(ax, v[i], r, colour=colour, filled=not om[i])
    ax.set_yticks(range(len(order)))
    ax.set_yticklabels([labels[i] for i in order])
    ax.tick_params(axis="y", length=0)
    ax.spines["left"].set_visible(False)
    ax.set_ylim(len(order) - 0.5, -0.5)
    return order


def dumbbell(ax, pos, a, b, *, labels: tuple[str, str] = ("observed", "expected"), orient: str = "h") -> list:
    """per item: a (filled ink) and b (open ink) joined by a 0.75-pt n300 line. Returns the two legend handles."""
    _req()
    pos, a, b = map(np.atleast_1d, (pos, a, b))
    for p, x1, x2 in zip(pos, a, b):
        xs, ys = ([x1, x2], [p, p]) if orient == "h" else ([p, p], [x1, x2])
        ax.plot(xs, ys, color=N300, linewidth=LW_CTX, zorder=2, solid_capstyle="butt")
    if orient == "h":
        dots(ax, a, pos, colour=INK)
        dots(ax, b, pos, colour=INK, filled=False)
    else:
        dots(ax, pos, a, colour=INK)
        dots(ax, pos, b, colour=INK, filled=False)
    return [Line2D([], [], linestyle="none", marker="o", markersize=MS, markerfacecolor=INK, markeredgecolor=WHITE,
                   markeredgewidth=0.5, label=labels[0]),
            Line2D([], [], linestyle="none", marker="o", markersize=MS_OPEN, markerfacecolor=WHITE,
                   markeredgecolor=INK, markeredgewidth=0.75, label=labels[1])]


def step_hist(ax, values, bins, *, colour: str = N300, fill: bool = True, overflow: float | None = None,
              overflow_label: str | None = None):
    """step histogram (n >= 50). fill=True: colour fill with a 0.5-pt ink outline; fill=False: 0.75-pt outline in
    colour. overflow: values >= overflow go to a separate, labelled last bin after a one-bin gap ('≥ 40').
    Returns (counts, edges, overflow_count)."""
    _req()
    v = np.asarray(values, float)
    v = v[~np.isnan(v)]
    edges = np.asarray(bins, float) if np.ndim(bins) else np.linspace(v.min(), v.max(), int(bins) + 1)
    n_over = 0
    if overflow is not None:
        n_over = int((v >= overflow).sum())
        v = v[v < overflow]
        edges = edges[edges <= overflow]
    counts, edges = np.histogram(v, edges)
    xs = np.repeat(edges, 2)[1:-1]
    ys = np.repeat(counts, 2)
    if fill:
        ax.fill_between(np.r_[edges[0], xs, edges[-1]], np.r_[0, ys, 0], 0, color=colour, linewidth=0, zorder=2)
        ax.plot(np.r_[edges[0], xs, edges[-1]], np.r_[0, ys, 0], color=INK, linewidth=LW_AXIS, zorder=3)
    else:
        ax.plot(np.r_[edges[0], xs, edges[-1]], np.r_[0, ys, 0], color=colour, linewidth=LW_CTX, zorder=3)
    if overflow is not None:
        w = edges[-1] - edges[-2]
        x0 = edges[-1] + w
        ax.add_patch(Rectangle((x0, 0), w, n_over, facecolor=colour if fill else WHITE,
                               edgecolor=INK if fill else colour, linewidth=LW_AXIS if fill else LW_CTX, zorder=3))
        span = edges[-1] - edges[0]
        ticks = [t for t in ax.get_xticks() if edges[0] <= t <= edges[-1] - 0.25 * span / max(len(edges) - 1, 1) * 2]
        ax.set_xlim(edges[0], x0 + w)
        ax.set_xticks(list(ticks) + [x0 + w / 2])
        ax.set_xticklabels([T._plain(t) for t in ticks] + [overflow_label or f"≥ {T._plain(overflow)}"])
        # the gap is marked on the axis
        axis_break(ax, edges[-1] + w / 2, axis="x")
    ax.set_ylim(0, None)
    return counts, edges, n_over


HEX_MM = 2.2          # ONE hexagon size for every 2-D density of the paper (A-087; STYLE_AMENDMENTS 9)


def density(ax, x, y, *, gridsize: int | None = None, log: bool = True, extent=None, xscale: str = "linear",
            yscale: str = "linear", hex_mm: float = HEX_MM):
    """2-D binning of a background class (hexbin on seq_grey, vector polygons); highlight classes go on top as
    points. The hexagon is HEX_MM (2.2 mm) wide in every figure: the grid size is computed from the axes width after
    a layout pass (`gridsize` is refused by the lint: one hexagon size for all figures). Returns the PolyCollection
    (for colourbar(..., cmap=pc.get_cmap(), norm=pc.norm)).
    xscale / yscale = 'log' bin in log10 space and set the axis to log (hexagons regular on a log axis; values must be
    > 0, e.g. zeros already moved to a zero_position coordinate)."""
    _req()
    from matplotlib.colors import ListedColormap
    fig = ax.get_figure(root=True)
    fig.draw_without_rendering()
    w_mm = G.axes_size_mm(ax)[0]
    if gridsize is not None:
        refuse(ax, "14 hexagon", "density()", f"gridsize={gridsize} set by the script: the hexagon is {hex_mm} mm "
               "in every figure (drop gridsize=)")
        gs = int(gridsize)
    else:
        gs = max(2, int(round(w_mm / hex_mm)))
    # the seq_grey map from its 12 % step on: a bin with one gene is a visible light grey, not white on white
    cm = ListedColormap(P.SEQ_GREY(np.linspace(0.12, 1.0, 226)), name="seq_grey")
    pc = ax.hexbin(x, y, gridsize=gs, cmap=cm, bins="log" if log else None, mincnt=1,
                   linewidths=0, edgecolors="face", extent=extent, zorder=1, xscale=xscale, yscale=yscale)
    pc._fs_density = (gs, hex_mm)
    return pc


# ============================================================================================== heat map
def heatmap(ax, values, *, cmap=None, norm=None, annotate: bool | None = None, fmt: str = "{:.0f}",
            missing=None, not_detected=None, not_applicable=None, gap_pt: float = 1.0, row_labels=None, col_labels=None,
            col_labels_top: bool = True, rotate_cols: float = 45, row_kind: str = "plain",
            cell_mm: tuple[float, float] | None = None, quantity: str | None = None,
            wrap: int | None = None) -> list:
    """Vector cells with white gaps. Three distinct marks: value 0 -> anchor 0 (with '0' in n700 if annotated);
    not_detected (bool mask) -> white cell, n300 edge, small open circle; missing (bool mask, default NaN) ->
    white with n500 hatch ('not assessed'). annotate=None decides by the 6.5 x 3.6 mm rule and <= 4 characters.
    cell_mm=(w, h) fixes the cell shape (the axes shrinks to it; equal cell size across panels). Values printed in
    cells must be columns of the plotted data. Text in a cell: white only where WCAG contrast >= 4.2 (text_on).
    quantity: the colour-bar title of this scale (or pass a `scale(...)` object as norm): two norms for one quantity
    in one figure are refused by the lint. Minimum sizes (lint 13 min-size, measured on the final layout): cells
    >= 2 mm wide, labelled rows >= 3.6 mm apart. wrap=k: the columns are drawn as blocks of at most k columns stacked
    below each other (one empty row between blocks; row labels repeated), so that a long block keeps 2-mm cells."""
    _req()
    if isinstance(norm, Scale):
        quantity = quantity or norm.quantity
        cmap = cmap or norm.cmap
        norm = norm.norm
    cm = P.SEQ_BLUE if cmap is None else (P.CMAPS[cmap] if isinstance(cmap, str) else cmap)
    if norm is None:
        raise ValueError("heatmap needs norm= (fs.seq_norm / fs.div_norm / fs.scale): the scale starts at a stated "
                         "value")
    if quantity:
        _register_norm(ax, quantity, norm, "heatmap()")
    if wrap is not None and wrap < np.asarray(values).shape[1]:
        return _heatmap_wrapped(ax, np.asarray(values, float), wrap, cmap=cm, norm=norm, annotate=annotate, fmt=fmt,
                                missing=missing, not_detected=not_detected, gap_pt=gap_pt, row_labels=row_labels,
                                col_labels=col_labels, row_kind=row_kind)
    V = np.asarray(values, float)
    nr, nc = V.shape
    miss = np.isnan(V) if missing is None else np.asarray(missing, bool) | np.isnan(V)
    nd = np.zeros_like(miss) if not_detected is None else np.asarray(not_detected, bool)
    na = np.zeros_like(miss) if not_applicable is None else np.asarray(not_applicable, bool)
    miss = miss & ~na
    ax.set_xlim(0, nc)
    ax.set_ylim(nr, 0)
    if cell_mm is not None:
        ax.set_aspect(cell_mm[1] / cell_mm[0], adjustable="box")
    if annotate is None:
        fig = ax.get_figure(root=True)
        fig.draw_without_rendering()
        w, h = G.axes_size_mm(ax)
        strs = [fmt.format(v) for v in V[~miss & ~nd & ~na].ravel()]
        annotate = (w / nc >= 6.5 and h / nr >= 3.6 and all(len(s) <= 4 for s in strs))
    cells = []
    for r in range(nr):
        for c in range(nc):
            v = V[r, c]
            if na[r, c]:
                p = Rectangle((c, r), 1, 1, facecolor=WHITE, edgecolor="none", linewidth=0, zorder=1)
                ax.add_patch(p)
                ax.plot([c + 0.35, c + 0.65], [r + 0.5, r + 0.5], color=N500, linewidth=LW_AXIS, zorder=3,
                        solid_capstyle="butt")
            elif miss[r, c]:
                p = Rectangle((c, r), 1, 1, **S.CELL_STATES["not_assessed"].patch_kw(), zorder=1)
                ax.add_patch(p)
                p.set_edgecolor("none")
                p.set_linewidth(0)
            elif nd[r, c]:
                p = Rectangle((c + 0.04, r + 0.06), 0.92, 0.88, facecolor=WHITE, edgecolor=N300, linewidth=LW_HAIR,
                              zorder=1)
                ax.add_patch(p)
                ax.plot([c + 0.5], [r + 0.5], marker="o", markersize=3, markerfacecolor=WHITE, markeredgecolor=N500,
                        markeredgewidth=0.75, linestyle="none", zorder=3)
            else:
                fc = P.SEQ_ANCHORS[0] if (v == 0 and cm is P.SEQ_BLUE) else P.map_colour(cm, norm, v)
                p = Rectangle((c, r), 1, 1, facecolor=fc, edgecolor="none", linewidth=0, zorder=1)
                ax.add_patch(p)
                if annotate:
                    s = "0" if v == 0 else fmt.format(v).replace("-", T.MINUS)
                    tc = ax.text(c + 0.5, r + 0.5, s, ha="center", va="center_baseline",
                                 color=N700 if v == 0 else P.text_on(fc), zorder=4)
                    tc._fs_in_cell = True
            cells.append(p)
    for k in range(nc + 1):
        ax.plot([k, k], [0, nr], color=WHITE, linewidth=gap_pt, zorder=2, solid_capstyle="butt")
    for k in range(nr + 1):
        ax.plot([0, nc], [k, k], color=WHITE, linewidth=gap_pt, zorder=2, solid_capstyle="butt")
    for s in ax.spines.values():
        s.set_visible(False)
    ax.tick_params(length=0)
    if col_labels is not None:
        ax.set_xticks(np.arange(nc) + 0.5)
        if col_labels_top:
            ax.xaxis.tick_top()
            ax.xaxis.set_label_position("top")
        if rotate_cols:
            ax.set_xticklabels(list(col_labels), rotation=rotate_cols, ha="left" if col_labels_top else "right",
                               va="bottom" if col_labels_top else "top", rotation_mode="anchor")
        else:
            ax.set_xticklabels(list(col_labels))
    else:
        ax.set_xticks([])
    if row_labels is not None:
        ax.set_yticks(np.arange(nr) + 0.5)
        if row_kind == "species":
            T.set_species_labels(ax.yaxis, list(row_labels))
        elif row_kind == "gene":
            T.set_tick_labels(ax.yaxis, list(row_labels), kind="gene")
        else:
            ax.set_yticklabels(list(row_labels))
    else:
        ax.set_yticks([])
    ax._fs_cells = dict(nr=nr, nc=nc, labelled_rows=row_labels is not None)
    return cells


def _heatmap_wrapped(ax, V, k, *, cmap, norm, annotate, fmt, missing, not_detected, gap_pt, row_labels, col_labels,
                     row_kind):
    """blocks of at most k columns stacked vertically in one axes (one empty row between blocks)"""
    nr, nc = V.shape
    nb = int(math.ceil(nc / k))
    tot = nb * nr + (nb - 1)
    big = np.full((tot, k), np.nan)
    miss = np.ones((tot, k), bool)
    nd = np.zeros((tot, k), bool)
    m0 = np.isnan(V) if missing is None else (np.asarray(missing, bool) | np.isnan(V))
    nd0 = np.zeros_like(m0) if not_detected is None else np.asarray(not_detected, bool)
    for b in range(nb):
        cols = slice(b * k, min(nc, (b + 1) * k))
        w = cols.stop - cols.start
        r0 = b * (nr + 1)
        big[r0:r0 + nr, :w] = V[:, cols]
        miss[r0:r0 + nr, :w] = m0[:, cols]
        nd[r0:r0 + nr, :w] = nd0[:, cols]
    cells = heatmap(ax, big, cmap=cmap, norm=norm, annotate=annotate, fmt=fmt, missing=miss, not_detected=nd,
                    gap_pt=gap_pt, row_labels=None, col_labels=None)
    # padding cells (between blocks and after the last column) are not cells: remove them
    pad = np.zeros((tot, k), bool)
    for b in range(nb):
        r0 = b * (nr + 1)
        w = min(nc, (b + 1) * k) - b * k
        pad[r0:r0 + nr, w:] = True
        if b < nb - 1:
            pad[r0 + nr, :] = True
    for p in list(ax.patches):
        x, y = int(round(p.get_x())), int(round(p.get_y()))
        if 0 <= y < tot and 0 <= x < k and pad[y, x]:
            p.remove()
    if row_labels is not None:
        ys = [b * (nr + 1) + r + 0.5 for b in range(nb) for r in range(nr)]
        ax.set_yticks(ys)
        labs = list(row_labels) * nb
        if row_kind == "species":
            T.set_species_labels(ax.yaxis, labs)
        elif row_kind == "gene":
            T.set_tick_labels(ax.yaxis, labs, kind="gene")
        else:
            ax.set_yticklabels(labs)
    if col_labels is not None:
        col_labels = list(col_labels)
        for b in range(nb):
            r0 = b * (nr + 1)
            labs = col_labels[b * k:(b + 1) * k]
            tr = G.y_points(ax, r0)
            for c, lab in enumerate(labs):
                ax.text(c + 0.5, 2.0, lab, transform=tr, rotation=45, ha="left", va="bottom", rotation_mode="anchor",
                        clip_on=False)
    ax._fs_cells = dict(nr=tot, nc=k, labelled_rows=row_labels is not None)
    return cells


def cell_handles(*, zero: bool = True, not_detected: bool = True, not_assessed: bool = True,
                 not_applicable: bool = False, labels: Mapping[str, str] | None = None) -> list:
    """key entries for the cell states (zero, not detected, not assessed; not applicable on request)"""
    labels = dict(labels or {})
    out = []
    if zero:
        out.append(Rectangle((0, 0), 1, 1, facecolor=P.SEQ_ANCHORS[0], edgecolor=N300, linewidth=LW_HAIR,
                             label=labels.get("zero", "0 = measured zero")))
    if not_detected:
        out.append(_NotDetected(labels.get("not_detected", "not detected")))
    if not_assessed:
        lv = S.CELL_STATES["not_assessed"]
        out.append(Rectangle((0, 0), 1, 1, **lv.patch_kw(), label=labels.get("not_assessed", "not assessed")))
    if not_applicable:
        out.append(Line2D([], [], color=N500, linewidth=LW_AXIS, label=labels.get("not_applicable",
                                                                               S.CELL_STATES["not_applicable"].label)))
    return out


class _NotDetected:
    def __init__(self, label):
        self._label = label

    def get_label(self):
        return self._label


class _HandlerNotDetected(HandlerBase):
    def create_artists(self, legend, orig, x0, y0, w, h, fs, trans):
        r = Rectangle((x0, y0), w, h, facecolor=WHITE, edgecolor=N300, linewidth=LW_HAIR, transform=trans)
        m = Line2D([x0 + w / 2], [y0 + h / 2], marker="o", markersize=3, markerfacecolor=WHITE,
                   markeredgecolor=N500, markeredgewidth=0.75, linestyle="none", transform=trans)
        return [r, m]


class SplitSwatch:
    """legend handle of the 'mixed' class: left half OAF blue, right half oncA-like lavender"""

    def __init__(self, left, right, label):
        self.left, self.right, self._label = left, right, label

    def get_label(self):
        return self._label


class _HandlerSplit(HandlerBase):
    def create_artists(self, legend, orig, x0, y0, w, h, fs, trans):
        g = 0.06 * w
        return [Rectangle((x0, y0), w / 2 - g / 2, h, facecolor=orig.left, edgecolor="none", linewidth=0,
                          transform=trans),
                Rectangle((x0 + w / 2 + g / 2, y0), w / 2 - g / 2, h, facecolor=orig.right, edgecolor="none",
                          linewidth=0, transform=trans)]


HANDLER_MAP = {SplitSwatch: _HandlerSplit(), _NotDetected: _HandlerNotDetected()}


def _register_arrow_handler():
    from .synteny import _ArrowHandle, _arrow_handler
    HANDLER_MAP[_ArrowHandle] = _arrow_handler()


def family_cell(ax, x, y, w, h, cls, *, zorder: float = 1, transform=None, clip_on: bool = True) -> list:
    """one cell / swatch / gene box of a family class; 'mixed' is drawn as a split cell"""
    if isinstance(cls, str):
        cls = S.family_of(cls)
    kw = dict(zorder=zorder, clip_on=clip_on)
    if transform is not None:
        kw["transform"] = transform
    if cls.colour2:
        g = 0.04 * w
        a = Rectangle((x, y), w / 2 - g / 2, h, facecolor=cls.colour, edgecolor="none", linewidth=0, **kw)
        b = Rectangle((x + w / 2 + g / 2, y), w / 2 - g / 2, h, facecolor=cls.colour2, edgecolor="none",
                      linewidth=0, **kw)
        ax.add_patch(a)
        ax.add_patch(b)
        return [a, b]
    r = Rectangle((x, y), w, h, **cls.patch_kw(), **kw)
    ax.add_patch(r)
    return [r]


def family_handle(cls):
    if isinstance(cls, str):
        cls = S.family_of(cls)
    lab = cls.key_label or cls.label        # the key form: "45W/Tso31 type", "oncA-like FnIII group"
    if cls.colour2:
        return SplitSwatch(cls.colour, cls.colour2, lab)
    return Rectangle((0, 0), 1, 1, **cls.patch_kw(), label=lab)


def family_marker_handle(cls, size=None):
    if isinstance(cls, str):
        cls = S.family_of(cls)
    return Line2D([], [], label=cls.key_label or cls.label, **cls.marker_kw(size))


# ============================================================================================ colour bar
def colourbar(fig_or_subfig, ax, *, cmap=None, norm=None, label: str | None = None, ticks, orient: str = "v",
              length_mm: float = 30, width_mm: float = 2.5, pad_mm: float = 2.0, steps: int = 64, tick_labels=None,
              at_mm: tuple[float, float] | None = None, at_from: tuple[float, float] = (0.0, 1.0)):
    """64 vector steps, 2.5 mm wide, at most 30 mm long, beside (v) or below (h) `ax`; part of the layout.
    at_mm=(dx, dy): instead, the bar's centre (h: its top edge's centre) sits dx, dy mm from the point `at_from` of
    `ax` in axes fractions (default (0, 1), the top-left corner; (1, 1) = top-right), e.g. in an empty corner of the
    label column above row labels, or beside the upper half of the axes. Returns the colour-bar Axes.
    ONE rule (STYLE_AMENDMENTS 8): vertical, at the right of the panel group, with its title HORIZONTAL above the bar
    (two lines at most); one colour bar per quantity per figure (a second bar with the same title, or a horizontal
    bar, is refused by the lint). `norm` may be a `scale(...)` object, which also supplies cmap and the title."""
    _req()
    if isinstance(norm, Scale):
        sc = norm
        cmap, norm, label = cmap or sc.cmap, sc.norm, label or sc.quantity
    if cmap is None or norm is None or not label:
        raise ValueError("colourbar needs cmap, norm and label (or norm=fs.scale(...))")
    if orient != "v":
        refuse(ax, "8 colour-scale", f"colourbar {label!r}", "colour bars are vertical at the right of the panel "
               "group with a horizontal title above (orient='h' is refused)")
    if length_mm > 30:
        raise ValueError("a colour bar is at most 30 mm long")
    if len(ticks) > 6:
        raise ValueError("at most six ticks on a colour bar")
    cm = P.CMAPS[cmap] if isinstance(cmap, str) else cmap
    fig = ax.get_figure(root=True)
    L, W, pad = length_mm / 25.4, width_mm / 25.4, pad_mm / 25.4
    if at_mm is not None:
        dx, dy = at_mm[0] / 25.4, at_mm[1] / 25.4
        tr = fig.dpi_scale_trans + ScaledTranslation(at_from[0], at_from[1], ax.transAxes)
        cax = ax.inset_axes([dx - W / 2, dy - L / 2, W, L] if orient == "v" else [dx - L / 2, dy - W, L, W],
                            transform=tr)
    elif orient == "v":
        tr = fig.dpi_scale_trans + ScaledTranslation(1, 0.5, ax.transAxes)
        cax = ax.inset_axes([pad, -L / 2, W, L], transform=tr)
    else:
        tr = fig.dpi_scale_trans + ScaledTranslation(0.5, 0, ax.transAxes)
        cax = ax.inset_axes([-L / 2, -pad - W, L, W], transform=tr)
    from matplotlib.colors import LogNorm
    vmin, vmax = norm.vmin, norm.vmax
    if isinstance(norm, LogNorm):
        edges = np.geomspace(vmin, vmax, steps + 1)
    else:
        edges = np.linspace(vmin, vmax, steps + 1)
    for a, b in zip(edges[:-1], edges[1:]):
        fc = P.map_colour(cm, norm, (a * b) ** 0.5 if isinstance(norm, LogNorm) else (a + b) / 2)
        if orient == "v":
            cax.add_patch(Rectangle((0, a), 1, b - a, facecolor=fc, edgecolor="none", linewidth=0))
        else:
            cax.add_patch(Rectangle((a, 0), b - a, 1, facecolor=fc, edgecolor="none", linewidth=0))
    for s in cax.spines.values():
        s.set_visible(True)
        s.set_linewidth(LW_AXIS)
    keep = [i for i, t in enumerate(ticks) if min(vmin, vmax) - 1e-12 <= t <= max(vmin, vmax) + 1e-12]
    if tick_labels is not None:
        tick_labels = [tick_labels[i] for i in keep]
    ticks = [ticks[i] for i in keep]
    labs = tick_labels if tick_labels is not None else [T._plain(t) for t in ticks]
    if orient == "v":
        cax.set_xlim(0, 1)
        if isinstance(norm, LogNorm):
            cax.set_yscale("log")
        cax.set_ylim(vmin, vmax)
        cax.set_xticks([])
        cax.yaxis.tick_right()
        cax.yaxis.set_label_position("right")
        cax.set_yticks(list(ticks))
        cax.set_yticklabels(labs)
        cax.set_ylim(vmin, vmax)
        cax.yaxis.set_minor_locator(__import__("matplotlib.ticker", fromlist=["NullLocator"]).NullLocator())
        fig_ = cax.get_figure(root=True)
        ttr = cax.transAxes + ScaledTranslation(0, 3 / 72, fig_.dpi_scale_trans)
        tt = cax.text(0, 1, _two_lines(label), transform=ttr, ha="left", va="bottom", clip_on=False)
        tt._fs_cb_title = True
    else:
        cax.set_ylim(0, 1)
        if isinstance(norm, LogNorm):
            cax.set_xscale("log")
        cax.set_xlim(vmin, vmax)
        cax.set_yticks([])
        cax.set_xticks(list(ticks))
        cax.set_xticklabels(labs)
        cax.set_xlim(vmin, vmax)
        cax.xaxis.set_minor_locator(__import__("matplotlib.ticker", fromlist=["NullLocator"]).NullLocator())
        cax.set_xlabel(label)
    cax._fs_colourbar = True
    cax._fs_cb = dict(label=label, orient=orient, norm=_norm_sig(norm))
    _register_norm(ax, label, norm, f"colourbar {label!r}")
    return cax


def _two_lines(label: str, width: int = 18) -> str:
    """a colour-bar title on at most two balanced lines (it stands horizontally above a 2.5-mm bar)"""
    if "\n" in label or len(label) <= width:
        return label
    words = label.split(" ")
    if len(words) < 2:
        return label
    k = min(range(1, len(words)), key=lambda i: abs(len(" ".join(words[:i])) - len(" ".join(words[i:]))))
    return " ".join(words[:k]) + "\n" + " ".join(words[k:])


# ================================================================================ one scale per quantity
def _qkey(q: str) -> str:
    return " ".join(str(q).replace("\n", " ").split()).lower()


def _norm_sig(norm) -> tuple:
    return (type(norm).__name__, round(float(norm.vmin), 9), round(float(norm.vmax), 9),
            round(float(getattr(norm, "vcenter", 0) or 0), 9))


def _register_norm(obj, quantity: str, norm, where: str) -> None:
    """record the norm drawn for a quantity on the root figure; a second, different norm is a lint error"""
    fig = obj.get_figure(root=True)
    reg = getattr(fig, "_fs_norms", None)
    if reg is None:
        reg = fig._fs_norms = {}
    reg.setdefault(_qkey(quantity), []).append((_norm_sig(norm), where, quantity))


class Scale:
    """ONE colour scale for one quantity in one figure: the same norm for every panel and one colour bar."""

    def __init__(self, fig, quantity, norm, cmap):
        self.fig, self.quantity, self.norm, self.cmap = fig, quantity, norm, cmap
        self.bar = None

    def colour(self, value) -> str:
        return P.map_colour(self.cmap, self.norm, value)

    def colourbar(self, parent, ax, *, ticks, tick_labels=None, length_mm: float = 30, **kw):
        """the one colour bar of this quantity (vertical, right of `ax`, title above); a second call raises"""
        if self.bar is not None:
            raise _state.FigstyleError(f"the colour bar of {self.quantity!r} exists already (one bar per quantity)")
        self.bar = colourbar(parent, ax, cmap=self.cmap, norm=self.norm, label=self.quantity, ticks=ticks,
                             tick_labels=tick_labels, length_mm=length_mm, **kw)
        return self.bar


def scale(fig_or_ax, quantity: str, vmin: float, vmax: float, *, cmap: str = "seq_blue", log: bool = False,
          diverging_reference: float | None = None) -> Scale:
    """The figure-level registry of colour scales: returns THE Scale of `quantity` in this figure (created on the
    first call). A second call with other limits raises: compute the common limits (0 to the largest block maximum)
    first. Pass the Scale as norm= to heatmap() / colourbar(); draw its one bar with Scale.colourbar()."""
    _req()
    from matplotlib.colors import LogNorm
    fig = fig_or_ax.get_figure(root=True) if hasattr(fig_or_ax, "get_figure") else fig_or_ax
    fig = fig or fig_or_ax
    reg = getattr(fig, "_fs_scales", None)
    if reg is None:
        reg = fig._fs_scales = {}
    if diverging_reference is not None:
        norm = P.div_norm(max(abs(vmin - diverging_reference), abs(vmax - diverging_reference)),
                          diverging_reference)
        cmap = "div_blue_orange"
    elif log:
        norm = LogNorm(vmin=vmin, vmax=vmax, clip=True)
    else:
        norm = P.seq_norm(vmin, vmax)
    k = _qkey(quantity)
    if k in reg:
        old = reg[k]
        if _norm_sig(old.norm) != _norm_sig(norm) or old.cmap != cmap:
            raise _state.FigstyleError(f"quantity {quantity!r} already has the scale {_norm_sig(old.norm)} in this "
                                       "figure: one colour scale per quantity (use the common limits)")
        return old
    reg[k] = Scale(fig, quantity, norm, cmap)
    return reg[k]


def strip_cells(ax, positions, classes, *, orient: str = "v", width_mm: float = 2.5, heading: str | None = None,
                gap_mm: float = 1.5, side: str = "left") -> None:
    """a column (orient 'v', beside rows) or row ('h', above columns) of FAMILY cells next to an axes, separated from
    the axes by a 1.5-mm white gap; tick labels are moved clear of the strip."""
    _req()
    cls = [c if isinstance(c, S.FamilyClass) else S.family_of(c) for c in classes]
    w_pt, g_pt = width_mm / 25.4 * 72, gap_mm / 25.4 * 72
    if orient == "v":
        frac = 0.0 if side == "left" else 1.0
        x0 = -(g_pt + w_pt) if side == "left" else g_pt
        tr = G.x_points_from_axes(ax, frac)
        for p, c in zip(positions, cls):
            family_cell(ax, x0, p - 0.42, w_pt, 0.84, c, transform=tr, clip_on=False)
        if side == "left":
            ax.tick_params(axis="y", pad=2 + g_pt + w_pt + 1.5)
        if heading:
            ax.text(x0 + w_pt / 2, -0.6, heading, transform=tr, rotation=90, ha="center", va="bottom")
    else:
        frac = 1.0 if side == "top" else 0.0
        y0 = g_pt if side == "top" else -(g_pt + w_pt)
        tr = G.y_points_from_axes(ax, frac)
        for p, c in zip(positions, cls):
            family_cell(ax, p - 0.42, y0, 0.84, w_pt, c, transform=tr, clip_on=False)
        if side == "top":
            ax.tick_params(axis="x", pad=2 + g_pt + w_pt + 1.5)
        if heading:
            ax.text(-0.6, y0 + w_pt / 2, heading, transform=tr, ha="right", va="center")


# ========================================================================================= references
def ref_line(ax, value: float, label: str | None, *, orient: str = "h", second: bool = False, label_at: str = "end",
             ha: str | None = None):
    """reference line (n500, 0.5 pt, dashed 4-2; a second one dotted 1-1.5), labelled in words at its end, outside
    the data, in n700. orient 'h' = horizontal line at y=value; 'v' = vertical line at x=value (label above)."""
    _req()
    ls = DOT_REF if second else DASH_REF
    if orient == "h":
        ln = ax.axhline(value, color=N500, linewidth=LW_AXIS, linestyle=ls, zorder=1.5)
        if label:
            tr = G.x_points_from_axes(ax, 1.0)
            ax.text(3, value, label, transform=tr, ha="left", va="center", color=N700, linespacing=1.05)
    else:
        ln = ax.axvline(value, color=N500, linewidth=LW_AXIS, linestyle=ls, zorder=1.5)
        if label:
            tr = G.y_points_from_axes(ax, 1.0)
            ax.text(value, 2, label, transform=tr, ha=ha or "center", va="bottom", color=N700)
    return ln


def zero_line(ax, *, orient: str = "h"):
    """solid n500 0.5-pt line at zero where zero has meaning"""
    _req()
    return (ax.axhline if orient == "h" else ax.axvline)(0, color=N500, linewidth=LW_AXIS, zorder=1.5)


def band(ax, lo: float, hi: float, label: str | None = None, *, orient: str = "h", colour: str = N100,
         label_loc: str = "lower right"):
    """reference band (n100, or tint(colour) of a FAMILY class), labelled directly inside the band in n700"""
    _req()
    if not P.is_allowed(colour):
        raise KeyError(f"band colour {colour!r} is not in the palette")
    sp = (ax.axhspan if orient == "h" else ax.axvspan)(lo, hi, facecolor=colour, edgecolor="none", linewidth=0,
                                                         zorder=0)
    if label:
        if orient == "h":
            right = "right" in label_loc
            tr = blended_transform_factory(ax.transAxes, ax.transData)
            y = lo if "lower" in label_loc else hi
            ax.annotate(label, (0.99 if right else 0.01, y), xycoords=tr, xytext=(0, 2 if "lower" in label_loc else -2),
                        textcoords="offset points", ha="right" if right else "left",
                        va="bottom" if "lower" in label_loc else "top", color=N700)
        else:
            tr = blended_transform_factory(ax.transData, ax.transAxes)
            ax.annotate(label, ((lo + hi) / 2, 1.0), xycoords=tr, xytext=(0, 2), textcoords="offset points",
                        ha="center", va="bottom", color=N700)
    return sp


def axis_break(ax, at: float, *, axis: str = "y") -> None:
    """break mark on a spine: a white gap and two short 0.5-pt oblique strokes at data value `at`"""
    _req()
    fig = ax.get_figure(root=True)
    if axis == "y":
        base = blended_transform_factory(ax.transAxes, ax.transData)
        tr = G.pt_transform(fig) + ScaledTranslation(0, at, base)
        ax.plot([0, 0], [-1.6, 1.6], transform=tr, color=WHITE, linewidth=LW_EMPH, clip_on=False, zorder=5,
                solid_capstyle="butt")
        for dy in (-1.6, 1.6):
            ax.plot([-2.5, 2.5], [dy - 1.0, dy + 1.0], transform=tr, color=INK, linewidth=LW_AXIS, clip_on=False,
                    zorder=6)
    else:
        base = blended_transform_factory(ax.transData, ax.transAxes)
        tr = G.pt_transform(fig) + ScaledTranslation(at, 0, base)
        ax.plot([-1.6, 1.6], [0, 0], transform=tr, color=WHITE, linewidth=LW_EMPH, clip_on=False, zorder=5,
                solid_capstyle="butt")
        for dx in (-1.6, 1.6):
            ax.plot([dx - 1.0, dx + 1.0], [-2.5, 2.5], transform=tr, color=INK, linewidth=LW_AXIS, clip_on=False,
                    zorder=6)


def zero_position(ax, *, axis: str = "x", ticks: Sequence[float] | None = None) -> float:
    """On a log axis: a separate '0' position left of (below) the lowest value, after a marked break. Call after the
    limits are final; returns the coordinate at which zeros are drawn."""
    _req()
    a = ax.xaxis if axis == "x" else ax.yaxis
    if a.get_scale() != "log":
        raise ValueError("zero_position is for log axes; on a linear axis zero is a value")
    lo, hi = (ax.get_xlim() if axis == "x" else ax.get_ylim())
    span = math.log10(hi / lo)
    z = lo / 10 ** (0.16 * span)
    new_lo = z / 10 ** (0.06 * span)
    brk = (z * lo) ** 0.5
    (ax.set_xlim if axis == "x" else ax.set_ylim)(new_lo, hi)
    T.plain_log_axis(a, ticks=ticks)
    from matplotlib.ticker import FixedLocator, FuncFormatter
    tk = [t for t in (ticks if ticks is not None else a.get_major_locator().tick_values(lo, hi)) if lo <= t <= hi]
    a.set_major_locator(FixedLocator([z] + list(tk)))
    a.set_major_formatter(FuncFormatter(lambda v, _p: "0" if abs(math.log10(v / z)) < 1e-6 else T._plain(v)))
    from matplotlib.ticker import NullLocator
    a.set_minor_locator(NullLocator())
    axis_break(ax, brk, axis=axis)
    return z


# ================================================================================================== keys
def _scale_handles(scale: str, present=None, *, range_label: str | None = None, short: bool = False
                   ) -> tuple[list, list]:
    """(handles, italic labels) of one scale, registry order, filtered to `present` keys"""
    def keep(k):
        return present is None or k in present
    italic = []
    sc = scale.upper()
    if sc == "FAMILY":
        hs, seen = [], set()
        for k, f in S.FAMILY.items():
            if (keep(k) or keep(f.label)) and f.key_label not in seen:      # one entry per colour (A-007)
                seen.add(f.key_label)
                hs.append(family_handle(f))
        if present is not None:
            for p in present:
                if isinstance(p, str) and p.startswith("divergent_"):
                    hs.append(family_handle(S.divergent(p.split("_", 1)[1])))
        return hs, italic
    if sc == "FAMILY_POINTS":
        hs, seen = [], set()
        for k, f in S.FAMILY.items():
            if keep(k) and f.key_label not in seen:
                seen.add(f.key_label)
                hs.append(family_marker_handle(f))
        return hs, italic
    if sc in ("GENOTYPE", "LIBRARY"):
        return library_handles([a for a in S.LIBRARY_ORDER if keep(a)], range_label=range_label, short=short), italic
    if sc == "GROUP":
        hs = []
        for k, g in S.GROUP.items():
            if keep(k):
                hs.append(Rectangle((0, 0), 1, 1, facecolor=g.colour, edgecolor=g.edge, linewidth=g.edge_lw,
                                    label=g.label))
                if g.italic:
                    italic.append(g.label)
        return hs, italic
    if sc == "STAGE":
        return [Line2D([], [], linestyle="none", marker=s.marker, markersize=shape_size(s.marker, MS_OPEN),
                       markerfacecolor=s.colour,
                       markeredgecolor=INK, markeredgewidth=0.5, label=s.label)
                for k, s in S.STAGE_LEVELS.items() if keep(k)], italic
    if sc == "EVIDENCE":
        hs = [Rectangle((0, 0), 1, 1, facecolor=c, edgecolor="none", linewidth=0, label=lab)
              for lab, c in S.EVIDENCE if keep(lab)]
        if keep("no support"):
            hs.append(Rectangle((0, 0), 1, 1, **S.NO_SUPPORT.patch_kw(), label=S.NO_SUPPORT.label))
        if keep("not assessable"):
            hs.append(Rectangle((0, 0), 1, 1, **S.NOT_ASSESSABLE.patch_kw(), label=S.NOT_ASSESSABLE.label))
        return hs, italic
    if sc in ("EGG_EVIDENCE", "MODEL_EVIDENCE"):
        return [Rectangle((0, 0), 1, 1, **lv.patch_kw(), label=lv.label)
                for k, lv in S.SCALES[sc].items() if keep(k)], italic
    if sc in ("JUNCTION",):
        return [Line2D([], [], **lv.line_kw(), label=lv.label) for k, lv in S.JUNCTION.items() if keep(k)], italic
    if sc in ("READ_TYPE", "METHOD", "STAGE_CALL"):
        return [Line2D([], [], **lv.marker_kw(), label=lv.label) for k, lv in S.SCALES[sc].items() if keep(k)], italic
    if sc == "CELL":
        return cell_handles(zero=keep("zero"), not_detected=keep("not_detected"),
                            not_assessed=keep("not_assessed"),
                            not_applicable=present is not None and "not_applicable" in present), italic
    raise KeyError(f"unknown scale {scale!r}")


def key_handles(scale: str, *, present=None, range_label: str | None = None, short: bool = False) -> list:
    return _scale_handles(scale, present, range_label=range_label, short=short)[0]


def key(fig_or_subfig, scale: str, *, present: Sequence[str] | None = None, where: str = "lower center",
        ncol: int | None = None, title: str | None = None, extra: Sequence = (), range_label: str | None = None,
        short: bool = False):
    """One key per figure for a scale, outside the axes, entries in registry order, only those `present`.
    scale: FAMILY, FAMILY_POINTS, GENOTYPE (= LIBRARY), GROUP, STAGE, EVIDENCE, EGG_EVIDENCE, MODEL_EVIDENCE,
    JUNCTION, READ_TYPE, METHOD, STAGE_CALL, CELL. `extra` handles are appended (e.g. a range swatch)."""
    _req()
    hs, italic = _scale_handles(scale, present, range_label=range_label, short=short)
    hs = list(hs) + list(extra)
    if not hs:
        raise ValueError(f"no entries for scale {scale}")
    return G.legend_outside(fig_or_subfig, hs, where=where, ncol=ncol or 1, title=title, italic_labels=italic,
                            handler_map=HANDLER_MAP, _module=True)


def legend(fig_or_subfig, handles, *, where: str = "lower center", ncol: int = 1, title: str | None = None,
           italic_labels: Sequence[str] = ()):
    """a key from handles made by the module (outside the axes, attached to the sub-figure of the panel when an Axes
    is passed); its entries must show marks that are drawn (lint 8 key-handles)"""
    return G.legend_outside(fig_or_subfig, handles, where=where, ncol=ncol, title=title, italic_labels=italic_labels,
                            handler_map=HANDLER_MAP, _module=True)


def direct_label(ax, x, y, text: str, *, dx_pt: float = 4, dy_pt: float = 0, leader: bool = False,
                 ha: str | None = None, va: str = "center", secondary: bool = False, italic: bool = False):
    """label beside its mark (offset in points); leader=True draws a 0.35-pt n500 leader line"""
    _req()
    kw = {}
    if leader:
        kw["arrowprops"] = dict(arrowstyle="-", linewidth=LW_HAIR, color=N500, shrinkA=1, shrinkB=2)
    return ax.annotate(text, (x, y), xytext=(dx_pt, dy_pt), textcoords="offset points",
                       ha=ha or ("left" if dx_pt >= 0 else "right"), va=va, color=N700 if secondary else INK,
                       fontstyle="italic" if italic else "normal", **kw)


def leader(ax, x, y, dx_pt: float, dy_pt: float, *, shrink_pt: float = 3.0):
    """a 0.35-pt n500 leader line from the mark at data (x, y) to a label placed dx_pt, dy_pt away, as a separate
    artist (a direct_label(leader=True) counts its whole arrow box as text in the overlap lint, which fails for
    long leaders through a cloud of points); the end at the mark is shortened by shrink_pt"""
    _req()
    L = math.hypot(dx_pt, dy_pt)
    if L <= shrink_pt:
        return None
    f = shrink_pt / L
    fig = ax.get_figure(root=True)
    tr = G.pt_transform(fig) + ScaledTranslation(x, y, ax.transData)
    (ln,) = ax.plot([dx_pt * f, dx_pt], [dy_pt * f, dy_pt], transform=tr, color=N500, linewidth=LW_HAIR,
                    solid_capstyle="butt", zorder=2.5, clip_on=False)
    return ln


def emphasis_lines(ax, x, series: Mapping[str, Sequence[float]], *, focal: str, tier2: Sequence[str] = (),
                   labels: bool = True) -> None:
    """focal series ink 1.5 pt, tier 2 n500 0.75 pt, the rest n300 0.75 pt; each labelled at its right end
    (species keys print as italic species names)"""
    _req()
    for name, ys in series.items():
        if name == focal:
            c, lw, z = INK, LW_EMPH, 4
        elif name in tier2:
            c, lw, z = N500, LW_CTX, 3
        else:
            c, lw, z = N300, LW_CTX, 2
        ax.plot(x, ys, color=c, linewidth=lw, zorder=z)
        if labels:
            try:
                sp = S.species_entry(name)
                lab = sp.short
                it, bold = True, sp.focal
            except KeyError:
                lab, it, bold = name, False, False
            t = direct_label(ax, x[-1], ys[-1], lab, dx_pt=3, italic=it)
            if bold:
                t.set_fontweight("bold")


# ======================================================================================= column heads
HEAD_PITCH_MM = 5.1     # minimum column pitch for +45-degree heads (A-002; STYLE_AMENDMENTS 5)


def _pitch_mm(ax, positions, axis="x") -> float:
    fig = ax.get_figure(root=True)
    fig.draw_without_rendering()
    pos = sorted(float(p) for p in positions)
    if len(pos) < 2:
        return float("inf")
    pts = ax.transData.transform([(p, 0) if axis == "x" else (0, p) for p in pos])
    d = np.diff(pts[:, 0] if axis == "x" else pts[:, 1])
    return float(np.min(np.abs(d))) / fig.dpi * 25.4


def column_heads(ax, positions, labels, *, top: bool = True, gap_pt: float = 2.0, italic=(), rotate: bool | None = None
                 ) -> list:
    """Column heads of a matrix: horizontal when every head fits its column (width <= pitch - 1 mm), else +45 deg
    anchored at the start of the label (ha left, rotation_mode anchor) -- only at a pitch of at least 5.1 mm. Below
    that pitch it raises FigstyleError: group the columns under bracket_heads(), or turn the matrix. Measured on the
    current layout (call after the panel's size is fixed). Returns the head Text artists."""
    _req()
    fig = ax.get_figure(root=True)
    pitch = _pitch_mm(ax, positions)
    r = fig.canvas.get_renderer()
    widths = []
    for lab in labels:
        t_ = ax.text(0, 0, lab)
        widths.append(t_.get_window_extent(r).width / fig.dpi * 25.4)
        t_.remove()
    horizontal = (max(widths) <= pitch - 1.0) if rotate is None else not rotate
    if not horizontal and pitch < HEAD_PITCH_MM - 1e-6:
        raise _state.FigstyleError(f"column pitch {pitch:.1f} mm < {HEAD_PITCH_MM} mm: 45-degree heads collide; "
                                   "group the columns under bracket_heads(...) or turn the matrix")
    tr = G.y_points_from_axes(ax, 1.0 if top else 0.0)
    out = []
    for p, lab in zip(positions, labels):
        if horizontal:
            t = ax.text(p, gap_pt if top else -gap_pt, lab, transform=tr, ha="center", va="bottom" if top else "top",
                        clip_on=False)
        else:
            t = ax.text(p, gap_pt if top else -gap_pt, lab, transform=tr, rotation=45, ha="left" if top else "right",
                        va="bottom" if top else "top", rotation_mode="anchor", clip_on=False)
        if lab in italic:
            t.set_fontstyle("italic")
        t._fs_column_head = True
        out.append(t)
    return out


def bracket_heads(ax, groups, *, top: bool = True, offset_pt: float = 2.0, italic=()) -> list:
    """Group brackets with ONE horizontal head each over runs of columns: groups = [(first, last, label)] in data
    units of the column axis (cells at first-0.5 .. last+0.5 for unit cells, or pass edges). The bracket is a
    0.5-pt ink line with 1.5-pt end ticks; the head is centred above it. Use when the pitch is below 5.1 mm."""
    _req()
    tr = G.y_points_from_axes(ax, 1.0 if top else 0.0)
    sg = 1 if top else -1
    out = []
    for a, b, lab in groups:
        x0, x1 = float(a) + 0.08, float(b) - 0.08
        y = sg * offset_pt
        ax.plot([x0, x0, x1, x1], [y, y + sg * 1.5, y + sg * 1.5, y], transform=tr, color=INK, linewidth=LW_AXIS,
                solid_joinstyle="miter", clip_on=False, zorder=3)
        t = ax.text((x0 + x1) / 2, y + sg * 3.0, lab, transform=tr, ha="center", va="bottom" if top else "top",
                    clip_on=False)
        t._fs_category = True
        if lab in italic:
            t.set_fontstyle("italic")
        out.append(t)
    return out


# ======================================================================================= direct labels
def direct_line_labels(ax, x_end, ends: Mapping[str, float], *, dx_pt: float = 3.0, min_gap_mm: float = 3.4,
                       italic=(), secondary=()) -> list:
    """Direct labels at the right end of up to five lines (instead of a key; A-039, A-075): `ends` = {label: y at
    x_end}. Labels are spread vertically to at least `min_gap_mm` apart (one 8-pt line), keeping their order; a label
    moved by more than 1 pt gets a 0.35-pt n500 leader to its line end. Returns the Text artists."""
    _req()
    if len(ends) > 5:
        raise ValueError("direct labels for at most five lines; more lines need small multiples")
    fig = ax.get_figure(root=True)
    fig.draw_without_rendering()
    items = sorted(ends.items(), key=lambda kv: kv[1])
    ys = np.array([ax.transData.transform((x_end, v))[1] for _, v in items]) / fig.dpi * 72      # in points
    want = ys.copy()
    gap = min_gap_mm / 25.4 * 72
    for i in range(1, len(ys)):                       # push up
        ys[i] = max(ys[i], ys[i - 1] + gap)
    shift = (np.mean(want) - np.mean(ys))             # recentre on the mean of the line ends
    ys = ys + shift
    for i in range(len(ys) - 2, -1, -1):              # keep the order after recentring
        ys[i] = min(ys[i], ys[i + 1] - gap)
    out = []
    for (lab, v), y, w in zip(items, ys, want):
        dy = y - w
        t = direct_label(ax, x_end, v, lab, dx_pt=dx_pt, dy_pt=dy, italic=lab in italic, secondary=lab in secondary)
        if abs(dy) > 1.0:
            leader(ax, x_end, v, dx_pt - 1.0, dy, shrink_pt=1.0)
        out.append(t)
    return out


def ref_label(key: str) -> str:
    """the one registered wording of a reference line (figstyle.names.REFERENCE_LINES: collapse threshold, 1 in 5,
    1 in 4, chosen k, rule floor, single-copy depth, range of single-copy controls)"""
    return NM.REFERENCE_LINES[key]
