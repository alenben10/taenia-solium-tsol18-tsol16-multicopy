"""Alignment dot plot and k-mer spectrum rows (module_spec.md section 9; STYLE_GUIDE 7.6, 7.7)."""
from __future__ import annotations

from typing import Mapping, Sequence

import numpy as np
from matplotlib.patches import Rectangle

from . import _state
from . import geometry as G
from . import marks as M
from . import palette as P
from . import semantics as S
from . import text as T
from ._state import LW_AXIS, LW_CTX, LW_EMPH, LW_HAIR

INK, N700, N500, N300, N200, WHITE = P.INK, P.N700, P.N500, P.N300, P.N200, P.WHITE
MM_PT = 72 / 25.4


def dotplot(ax, matches: Sequence[tuple[float, float, float, float, bool]], *, x_label: str, y_label: str,
            x_features=(), y_features=(), x_len_bp: float | None = None, y_len_bp: float | None = None) -> None:
    """Equal scales (square only when the two sequences are of similar length; STYLE_AMENDMENTS 3.13), both axes in
    kb from the start of each sequence. Forward matches ink 0.75 pt; reverse n500 0.75 pt dashed. Features
    (start_bp, end_bp, kind) as 0.8-mm strips OUTSIDE the axes (under x, left of y); kind = a family label (FAMILY
    colour) or 'flank' / 'unit' (n300)."""
    _state.require_use()
    for x0, y0, x1, y1, rev in matches:
        ax.plot([x0 / 1e3, x1 / 1e3], [y0 / 1e3, y1 / 1e3], color=N500 if rev else INK, linewidth=LW_CTX,
                linestyle=(0, (3, 1.5)) if rev else "-", solid_capstyle="butt", zorder=3)
    xl = (x_len_bp or max(max(m[0], m[2]) for m in matches)) / 1e3
    yl = (y_len_bp or max(max(m[1], m[3]) for m in matches)) / 1e3
    ax.set_xlim(0, xl)
    ax.set_ylim(0, yl)
    ax.set_aspect("equal", adjustable="box")
    ax.set_xlabel(x_label)
    ax.set_ylabel(y_label)
    # feature strips 0.8 mm thick OUTSIDE the axes, beyond the tick marks (A-035): under the x axis, left of the y axis;
    # unit and flank n300, the gene in its FAMILY colour; the tick labels move out by the strip
    h = 0.8 * MM_PT
    off = 2.5 + 1.0                       # tick length + gap (pt)

    def fc(kind):
        if kind in ("flank", "unit"):
            return dict(facecolor=N300, edgecolor="none", linewidth=0)
        return S.family_of(kind).patch_kw()
    trx = G.y_points_from_axes(ax, 0.0)
    for a, b, kind in x_features:
        ax.add_patch(Rectangle((a / 1e3, -off - h), (b - a) / 1e3, h, transform=trx, zorder=4, clip_on=False,
                               **fc(kind)))
    try_ = G.x_points_from_axes(ax, 0.0)
    for a, b, kind in y_features:
        ax.add_patch(Rectangle((-off - h, a / 1e3), h, (b - a) / 1e3, transform=try_, zorder=4, clip_on=False,
                               **fc(kind)))
    if x_features:
        ax.tick_params(axis="x", pad=2 + h + 1.0)
    if y_features:
        ax.tick_params(axis="y", pad=2 + h + 1.0)


def _gap_mm(ax, x0, x1, xmax) -> float:
    fig = ax.get_figure(root=True)
    fig.draw_without_rendering()
    w_mm = ax.get_window_extent().width / fig.dpi * 25.4
    return abs(x1 - x0) / max(xmax, 1e-9) * w_mm


def kmer_rows(parent, spectra: Mapping[str, tuple], unit_multiplicities: Mapping[str, np.ndarray],
              single_copy: Mapping[str, float], *, copies=(1, 2, 4, 5), ymax_millions: float | None = None,
              row_labels: Mapping[str, str] | None = None) -> list:
    """One row per library (never overlaid): genome-wide spectrum as an n300 filled step (distinct k-mers in
    millions), the unit's k-mers as an ink rug along the top with their median as a 1.5-pt tick, reference lines at
    copies x the single-copy multiplicity labelled '1 copy', '2', '4', '5' above the top row. The y limit cuts the
    error k-mers; the cut is marked by a break. x from 0 to about 3x (or 5.5x) the single-copy peak."""
    _state.require_use()
    libs = list(spectra)
    axes = parent.subplots(len(libs), 1, sharex=True, squeeze=False)[:, 0]
    xmax = max(single_copy[l] for l in libs) * max(3.0, max(copies) + 0.6)
    for c in copies:
        _state.declare_number(c, source="reference multiples of the single-copy k-mer multiplicity")
    for i, (lib, ax) in enumerate(zip(libs, axes)):
        mult, cnt = spectra[lib]
        mult = np.asarray(mult, float)
        y = np.asarray(cnt, float) / 1e6
        sel = mult <= xmax
        ax.fill_between(mult[sel], 0, y[sel], step="mid", color=N300, linewidth=0, zorder=2)
        ax.step(mult[sel], y[sel], where="mid", color=INK, linewidth=LW_AXIS, zorder=3)
        sc = single_copy[lib]
        top = ymax_millions or float(np.max(y[(mult > 0.5 * sc) & sel]) * 1.35)
        ax.set_ylim(0, top)
        if np.max(y[sel]) > top:
            M.axis_break(ax, top * 0.9, axis="y")
        lifted = False
        for k, c in enumerate(copies):
            ax.axvline(c * sc, color=N500, linewidth=LW_AXIS, linestyle=M.DASH_REF, zorder=1.5)
            if i == 0:
                tr = G.y_points_from_axes(ax, 1.0)
                # the labels alternate between two heights: 1 and 2 copies (4 and 5) are a few mm apart and the
                # final width of the row is not known yet
                lifted = bool(k % 2)
                ax.text(c * sc, 2 + (9.5 if lifted else 0), "1 copy" if c == 1 else T.num(c), transform=tr,
                        ha="center", va="bottom", color=N700)
        um = np.asarray(unit_multiplicities[lib], float)
        tr = G.y_points_from_axes(ax, 1.0)
        for m_ in um[um <= xmax]:
            ax.plot([m_, m_], [-4, -1], transform=tr, color=INK, linewidth=LW_HAIR, zorder=4,
                    solid_capstyle="butt")
        med = float(np.median(um))
        ax.plot([med, med], [-6, 0], transform=tr, color=INK, linewidth=LW_EMPH, zorder=5, solid_capstyle="butt")
        lab = (row_labels or {}).get(lib) or S.library_label(lib, two_lines=True)
        # the library label stands outside the row at the right, centred (as LocusFigure.depth; A-010)
        t_ = ax.text(4.0, 0.5, lab, transform=G.x_points_from_axes(ax, 1.0, y_data=False), ha="left", va="center",
                     linespacing=1.05, zorder=6, clip_on=False)
        t_._fs_row_label = True
        if i < len(libs) - 1:
            ax.tick_params(axis="x", labelbottom=False)
    axes[-1].set_xlim(0, xmax)
    axes[-1].set_xlabel("k-mer multiplicity")
    axes[len(axes) // 2].set_ylabel("Distinct k-mers (millions)")
    return list(axes)
