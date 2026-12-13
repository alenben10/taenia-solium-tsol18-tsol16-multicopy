"""Widths, figure(), sub-figures, panel letters, row headings, outside legends (module_spec.md section 3)."""
from __future__ import annotations

from typing import Sequence

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.axes import Axes
from matplotlib.figure import Figure, SubFigure
from matplotlib.transforms import Affine2D, Bbox, ScaledTranslation, blended_transform_factory

from . import _state
from . import palette as P
from . import profiles

LETTER_DY_PT = 4.0
PAGE_PAD_IN = 1.3 / 25.4      # constrained-layout pad at the page edge (glyphs >= 1 mm inside)
LETTER_MIN_MM = 1.3          # a panel letter never nearer the page edge
KEY_PAD_PT = 3.6             # key border pad (>= 1 mm to a page edge)
_LOCS = {"upper right", "upper left", "lower left", "lower right", "right", "center left", "center right",
         "lower center", "upper center", "center"}


def _check_size(width: float, height_mm: float) -> None:
    wmm = width * 25.4
    if not any(abs(wmm - w) <= 0.1 for w in _state.WIDTHS_MM.values()):
        raise ValueError(f"figure width {wmm:.1f} mm is not W1 (85), W15 (132) or W2 (170 mm)")
    if (abs(height_mm - round(height_mm / 5) * 5) > 1e-6 or not _state.HMIN_MM <= height_mm <= _state.HMAX_MM):
        raise ValueError(f"figure height {height_mm} mm is not a multiple of 5 mm in {_state.HMIN_MM}-{_state.HMAX_MM}")


def _gutter_spaces(gutter_mm, width_mm, height_mm, rows, cols):
    """constrained-layout wspace / hspace that leave about gutter_mm between neighbouring panels' tight boxes"""
    pad = 2 * PAGE_PAD_IN * 25.4
    # wspace is a fraction of the mean AXES width (about 0.7 of a cell once labels take their room)
    ws = max(0.05, (gutter_mm + 0.8 - pad) / max(0.7 * width_mm / max(cols, 1), 1)) if cols > 1 else 0.05
    hs = max(0.05, (gutter_mm + 0.8 - pad) / max(height_mm / max(rows, 1), 1)) if rows > 1 else 0.05
    return ws, hs


def figure(width: float, height_mm: float, *, rows: int = 1, cols: int = 1, width_ratios=None, height_ratios=None,
           independent_rows: bool = False, sharex=False, sharey=False, gutter_mm: float | None = None):
    """Figure of exactly width x height_mm with the constrained layout engine.

    Returns (fig, axes): axes is an ndarray of shape (rows, cols) squeezed to 1-D when rows or cols is 1 (a 1x1 figure
    gives an array of one Axes). rows=0 returns an empty array (build sub-figures with `subfigures`).
    independent_rows=True puts every row into its own sub-figure, so tick-label lengths of one row do not constrain
    another."""
    _state.require_use()
    _check_size(width, height_mm)
    fig = plt.figure(figsize=(width, height_mm * _state.MM), layout="constrained")
    # 1.2-mm pad: text glyphs stay >= 1 mm and other ink >= 0.5 mm inside the page (STYLE_AMENDMENTS 14b)
    ws, hs = _gutter_spaces(gutter_mm, width * 25.4, height_mm, rows, cols) if gutter_mm else (0.05, 0.05)
    fig.get_layout_engine().set(w_pad=PAGE_PAD_IN, h_pad=PAGE_PAD_IN, wspace=ws, hspace=hs)
    fig._fs_figure = True
    fig._fs_letters = []
    if rows == 0:
        return fig, np.array([], dtype=object)
    if independent_rows:
        sfs = np.atleast_1d(fig.subfigures(rows, 1, height_ratios=height_ratios, wspace=0.05, hspace=0.05))
        axes = np.array([sf.subplots(1, cols, width_ratios=width_ratios, squeeze=False)[0] for sf in sfs])
    else:
        axes = fig.subplots(rows, cols, width_ratios=width_ratios, height_ratios=height_ratios, squeeze=False,
                            sharex=sharex, sharey=sharey)
    axes = np.asarray(axes, dtype=object).reshape(rows, cols)
    if rows == 1 or cols == 1:
        axes = axes.ravel()
    return fig, axes


def subfigures(fig, rows: int, cols: int, *, width_ratios=None, height_ratios=None,
               gutter_mm: float | None = None) -> np.ndarray:
    """sub-figures of a figure or sub-figure, always as a 2-D -> squeezed ndarray (1-D if rows or cols is 1);
    gutter_mm: room between them (the budget lint asks >= 8 mm between lettered panels)"""
    _state.require_use()
    ws, hs = 0.05, 0.05
    if gutter_mm:
        bb = fig.bbox if hasattr(fig, "bbox") else None
        dpi = fig.get_figure(root=True).dpi
        wmm = (bb.width / dpi * 25.4) if bb is not None else 170.0
        hmm = (bb.height / dpi * 25.4) if bb is not None else 100.0
        ws, hs = _gutter_spaces(gutter_mm, wmm, hmm, rows, cols)
    sf = fig.subfigures(rows, cols, width_ratios=width_ratios, height_ratios=height_ratios, wspace=ws, hspace=hs)
    arr = np.asarray(sf, dtype=object).reshape(rows, cols)
    return arr.ravel() if (rows == 1 or cols == 1) else arr


def root_of(obj) -> Figure:
    if isinstance(obj, Axes):
        return obj.get_figure(root=True)
    if isinstance(obj, SubFigure):
        return obj.get_figure(root=True)
    return obj


def _axes_of(target) -> list[Axes]:
    if isinstance(target, Axes):
        return [target]
    out = list(target.axes) if hasattr(target, "axes") else []
    for sf in getattr(target, "subfigs", []):
        out += _axes_of(sf)
    return [a for a in out if a.get_visible()]


def panel_letters(targets: Sequence, start: str = "A", *, letters: Sequence[str] | None = None) -> list:
    """Bold 12-pt panel letters, case by profile, placed once and for all.

    Call it ONCE per figure, after every panel, key and colour bar exists. Each target is an Axes or a SubFigure
    (the panel). The function (1) reserves room above each panel with an in-layout spacer of the letter's size,
    (2) lets the layout engine run, (3) measures the left edge of the panel's tight bounding box (tick labels and axis
    title included) and the top of its axes, (4) freezes the layout and (5) writes each letter in figure coordinates,
    baseline 4 pt above the top of the axes. Nothing moves after the letters are placed; content added later is not
    laid out (the lint reports overlaps)."""
    _state.require_use()
    targets = list(targets)
    if not targets:
        return []
    fig = root_of(targets[0])
    if getattr(fig, "_fs_letters_placed", False):
        raise _state.FigstyleError("panel letters are placed once per figure (call panel_letters with all panels)")
    prof = profiles.get(_state.STATE["profile"])
    if letters is None:
        s0 = ord(start.upper())
        letters = [chr(s0 + i) for i in range(len(targets))]
    letters = [L.upper() if prof.upper_letters else L.lower() for L in letters]
    if len(letters) != len(targets):
        raise ValueError("one letter per target")
    fig.draw_without_rendering()
    refs, spacers = [], []
    for t in targets:
        axs = _axes_of(t)
        if not axs:
            raise ValueError(f"panel {t!r} has no visible axes")
        ref = max(axs, key=lambda a: (a.get_position().y1, -a.get_position().x0))
        refs.append((axs, ref))
    for (axs, ref), L in zip(refs, letters):
        tr = ref.transAxes + ScaledTranslation(0, LETTER_DY_PT / 72, fig.dpi_scale_trans)
        sp = ref.text(0, 1, L, transform=tr, fontsize=_state.FS_PANEL, fontweight="bold", ha="left", va="baseline",
                      color=P.WHITE, zorder=-10)
        sp._fs_spacer = True
        spacers.append(sp)
    lw = 10 / 72 * fig.dpi              # width of a 12-pt bold capital, generously
    lh = 9 / 72 * fig.dpi               # its cap height
    desc = 3 / 72 * fig.dpi             # descent of the 12-pt line box below the baseline
    gap = 1 / 72 * fig.dpi

    def measure():
        fig.draw_without_rendering()
        r = fig.canvas.get_renderer()
        out_ = []
        for (axs, ref), sp in zip(refs, spacers):
            sp.set_visible(False)
            x0 = max(min(a.get_tightbbox(r).x0 for a in axs), LETTER_MIN_MM / 25.4 * fig.dpi)
            top = ref.get_window_extent(r).y1
            base = top + LETTER_DY_PT / 72 * fig.dpi
            # never on a text of the panel (a tick label at the top of the y axis, a heading above the axes):
            # raise the baseline until the letter's line box clears every text that reaches into it
            boxes = []
            for a in axs:
                for t in [*a.texts, a.yaxis.label, *a.get_yticklabels(), *a.get_xticklabels()]:
                    if t.get_visible() and t.get_text().strip() and not getattr(t, "_fs_spacer", False):
                        boxes.append(t.get_window_extent(r))
            for bb in sorted(boxes, key=lambda b_: b_.y1):
                if bb.x1 > x0 and bb.x0 < x0 + lw and bb.y1 > base - desc - gap and bb.y0 < base + lh:
                    base = bb.y1 + desc + gap
            out_.append((x0, base, top))
            sp.set_visible(True)
        return out_
    # two passes: if a letter had to move up, its in-layout spacer moves with it and the layout makes room
    places = measure()
    moved = False
    for ((axs, ref), sp), (x0, base, top) in zip(zip(refs, spacers), places):
        dy = (base - top) / fig.dpi * 72
        if dy > LETTER_DY_PT + 0.01:
            sp.set_transform(ref.transAxes + ScaledTranslation(0, dy / 72, fig.dpi_scale_trans))
            moved = True
    if moved:
        places = measure()
    places = [(x0, base) for x0, base, _top in places]
    for sp in spacers:
        sp.remove()
    if fig.get_layout_engine() is not None:
        fig.set_layout_engine("none")
    out = []
    W, H = fig.bbox.width, fig.bbox.height
    for (x0, base), L in zip(places, letters):
        x = x0 / W
        y = min(base, H - lh - LETTER_MIN_MM / 25.4 * fig.dpi) / H
        t = fig.text(x, y, L, fontsize=_state.FS_PANEL, fontweight="bold", ha="left", va="baseline", color=P.INK)
        t._fs_panel_letter = True
        out.append(t)
        fig._fs_letters = getattr(fig, "_fs_letters", []) + [L]
    fig._fs_letters_placed = True
    fig._fs_letter_axes = [list(axs) for axs, _ref in refs]
    return out


def panel_letter(ax, letter: str):
    """one panel letter (a figure with a single panel); for several panels use panel_letters()"""
    return panel_letters([ax], letters=[letter])[0]


def row_heading(ax, text: str, *, italic: bool = False, dy_pt: float = 2.0):
    """bold 8-pt heading above the left end of an axes (species block, contig name)"""
    _state.require_use()
    fig = ax.get_figure(root=True)
    tr = ax.transAxes + ScaledTranslation(0, dy_pt / 72, fig.dpi_scale_trans)
    return ax.text(0, 1, text, transform=tr, fontweight="bold", fontstyle="italic" if italic else "normal",
                   ha="left", va="bottom")


def legend_outside(fig_or_subfig, handles, *, where: str = "lower center", ncol: int = 1, title: str | None = None,
                   italic_labels: Sequence[str] = (), _module: bool = True, **kw):
    """legend(loc='outside ' + where) on a figure or sub-figure; the layout engine reserves its space.
    bbox_to_anchor is refused. Passing an Axes (the panel) attaches the key to the sub-figure that holds that panel
    (below or right of it; STYLE_AMENDMENTS 10): put each panel that has a key of its own into its own sub-figure."""
    _state.require_use()
    if isinstance(fig_or_subfig, Axes):
        fig_or_subfig = fig_or_subfig.get_figure(root=False)
    if not (where.startswith("lower") or where.startswith("right")):
        _state.refuse(fig_or_subfig, "8 key-position", f"key at 'outside {where}'",
                      "a key stands below or right of the panel it explains (STYLE_AMENDMENTS 10)")
    if "bbox_to_anchor" in kw or "loc" in kw:
        raise _state.FigstyleError("legend_outside places the key with loc='outside …'; bbox_to_anchor/loc are refused")
    taken = [lg for lg in getattr(fig_or_subfig, "legends", []) if getattr(lg, "_fs_where", None) == where]
    if taken:
        raise _state.FigstyleError(f"this figure / sub-figure already has a key at 'outside {where}' (matplotlib "
                                   "would draw the two on top of each other): merge them into one key with "
                                   "key(..., extra=key_handles(...)) or use another location or sub-figure")
    if _axes_of(fig_or_subfig):
        # 2-pt border pad: a key at the edge of a sub-figure would otherwise touch the page edge (STYLE_GUIDE 2.2)
        leg = fig_or_subfig.legend(handles=handles, loc="outside " + where, ncol=ncol, title=title,
                                   borderaxespad=KEY_PAD_PT / 8, **kw)
    else:
        # a (sub-)figure that holds only a key: no layout engine margin applies, so keep the 0.5-mm page margin
        # (STYLE_GUIDE 2.2) with a 2-pt border pad
        w = where.split()
        loc = where if where in _LOCS else (f"{w[1]} {w[0]}" if len(w) == 2 and f"{w[1]} {w[0]}" in _LOCS else where)
        leg = fig_or_subfig.legend(handles=handles, loc=loc, ncol=ncol, title=title, borderaxespad=KEY_PAD_PT / 8, **kw)
    leg._fs_where = where
    leg._fs_module = bool(_module)
    if title:
        leg.get_title().set_fontweight("bold")
    for t in leg.get_texts():
        if t.get_text() in italic_labels:
            t.set_fontstyle("italic")
    return leg


def synthetic_note(fig, text: str = _state.SYNTHETIC_NOTE):
    """the 'synthetic values' note at the bottom right, inside the laid-out area (a supxlabel)"""
    _state.require_use()
    t = fig.supxlabel(text, x=1 - 1.6 / (fig.get_figwidth() * 25.4), ha="right", color=P.N700, fontsize=_state.FS)
    t._fs_category = True           # demos only: not part of the word budget
    return t


# ----------------------------------------------------------------------------------- transforms in points
def pt_transform(fig):
    """points -> display pixels for this figure (follows the dpi at save time)"""
    return Affine2D().scale(1 / 72) + fig.dpi_scale_trans


def y_points(ax, row: float):
    """transform for (x data, y in points measured from data row `row`)"""
    fig = ax.get_figure(root=True)
    ytr = pt_transform(fig) + ScaledTranslation(0, row, ax.transData)
    return blended_transform_factory(ax.transData, ytr)


def x_points_from_axes(ax, frac: float = 0.0, *, y_data: bool = True):
    """transform for (x in points from the axes-fraction position `frac`, y in data units or axes fraction)"""
    fig = ax.get_figure(root=True)
    xtr = pt_transform(fig) + ScaledTranslation(frac, 0, ax.transAxes)
    return blended_transform_factory(xtr, ax.transData if y_data else ax.transAxes)


def y_points_from_axes(ax, frac: float = 0.0, *, x_data: bool = True):
    """transform for (x in data units or axes fraction, y in points from the axes-fraction position `frac`)"""
    fig = ax.get_figure(root=True)
    ytr = pt_transform(fig) + ScaledTranslation(0, frac, ax.transAxes)
    return blended_transform_factory(ax.transData if x_data else ax.transAxes, ytr)


def axes_size_mm(ax) -> tuple[float, float]:
    """current width and height of an axes in mm (after a layout pass)"""
    fig = ax.get_figure(root=True)
    bb = ax.get_window_extent(fig.canvas.get_renderer())
    return bb.width / fig.dpi * 25.4, bb.height / fig.dpi * 25.4


def compact(ax, reason: str):
    """declare an x-y plot smaller than the 35-mm minimum data area (small multiples, an inset) with the reason,
    which goes into <id>.lint.json; without it the lint refuses an x-y data area under 35 mm"""
    if not reason or not str(reason).strip():
        raise _state.FigstyleError("compact() needs a reason")
    ax._fs_compact = str(reason)
    return ax


def subpanel(ax, of):
    """declare `ax` part of the panel of `of` (an enlargement row, a coverage strip): it needs no letter of its own.
    A plot with axes of its own (an inset with tick labels) is a panel and gets a letter instead."""
    ax._fs_part_of = of
    return ax


def small_panel(ax, *, shares_axis_with):
    """declare the 4th panel of a main figure small: it shares an axis with its neighbour `shares_axis_with`"""
    ax._fs_small_panel = shares_axis_with
    return ax


def category_label(text_artist):
    """declare a text a category / row / column name (not counted by the word budget)"""
    text_artist._fs_category = True
    return text_artist
