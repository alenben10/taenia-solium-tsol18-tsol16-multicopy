"""Species x family matrix and expression blocks (module_spec.md section 9; STYLE_GUIDE 7.5, 7.8)."""
from __future__ import annotations

from typing import Mapping

import numpy as np
import pandas as pd
from matplotlib.patches import Rectangle
from matplotlib.transforms import blended_transform_factory

from . import _state
from . import geometry as G
from . import marks as M
from . import palette as P
from . import semantics as S
from . import text as T
from ._state import LW_HAIR

INK, N700, N500, N300, N200, WHITE = P.INK, P.N700, P.N500, P.N300, P.N200, P.WHITE
MM_PT = 72 / 25.4


def _group_runs(tags):
    runs, cur, start = [], None, 0
    for i, t in enumerate(tags):
        g = S.species_entry(t).group
        if g != cur:
            if cur is not None:
                runs.append((cur, start, i))
            cur, start = g, i
    runs.append((cur, start, len(tags)))
    return runs


def _wrap(label: str, max_lines: int = 2) -> list[str]:
    """candidate line breaks of a group label: one line, then two balanced lines at a space"""
    out = [label]
    words = label.split(" ")
    if len(words) > 1 and max_lines >= 2:
        best = min(range(1, len(words)), key=lambda k: abs(len(" ".join(words[:k])) - len(" ".join(words[k:]))))
        out.append(" ".join(words[:best]) + "\n" + " ".join(words[best:]))
    return out


def group_brackets(ax, tags, *, orient: str = "columns", offset_pt: float = 0.0, strip: bool = True,
                   strip_mm: float = 1.6, gap_mm: float = 1.5) -> list:
    """Species-group strip (neutral ramp, 0.35-pt n700 edges) and one bracket per run of a group with the group name
    (fixed wording; 'Taenia' italic) beside the categorical axis of `ax`. tags: species in drawing order (one per
    column at x = 0.5, 1.5 ... or per row at y = 0.5, 1.5 ...). orient 'columns': strip and brackets below the axes;
    'rows': at the right. Brackets tell 'Taenia' from 'other Taeniidae' (both ink). Names that do not fit their run
    are broken over two lines; if one name still does not fit its run (columns), the names are NOT turned: they are
    left to a key of the strip (`group_key_handles(tags)`, required by the lint). Returns the label Text artists.""" 
    _state.require_use()
    fig = ax.get_figure(root=True)
    runs = _group_runs(tags)
    texts = []
    sh = strip_mm * MM_PT if strip else 0.0
    gp = gap_mm * MM_PT
    if orient == "columns":
        tr = G.y_points_from_axes(ax, 0.0)
        y_strip = -offset_pt - gp - sh
        if strip:
            for i, t in enumerate(tags):
                g = S.GROUP[S.species_entry(t).group]
                ax.add_patch(Rectangle((i + 0.05, y_strip), 0.9, sh, facecolor=g.colour, edgecolor=g.edge,
                                       linewidth=g.edge_lw, transform=tr, clip_on=False, zorder=3))
        yb = y_strip - 2.0
        fig.draw_without_rendering()
        ax.apply_aspect()
        x0d, x1d = ax.get_xlim()
        col_pt = ax.get_window_extent().width / fig.dpi * 72 / max(abs(x1d - x0d), 1e-9)
        renderer = fig.canvas.get_renderer()

        def width_pt(txt):
            t_ = ax.text(0, 0, txt, linespacing=1.05)
            w = t_.get_window_extent(renderer).width / fig.dpi * 72
            t_.remove()
            return w
        # horizontal names (broken over two lines where needed) if every name fits its run with 6 pt to spare,
        # else every name turned 45 deg (parallel to the column heads), ending under the middle of its bracket
        choice = []
        for g, a_, b_ in runs:
            lab = S.GROUP[g].label
            fits = [c for c in _wrap(lab) if width_pt(c) <= (b_ - a_) * col_pt - 6]
            choice.append(fits[0] if fits else None)
        rotated = any(c is None for c in choice)
        for (g, a_, b_), cand in zip(runs, choice):
            gg = S.GROUP[g]
            ax.plot([a_ + 0.08, a_ + 0.08, b_ - 0.08, b_ - 0.08], [yb + 1.5, yb, yb, yb + 1.5], transform=tr,
                    color=INK, linewidth=0.5, solid_joinstyle="miter", clip_on=False, zorder=3)
            cx = (a_ + b_) / 2
            if rotated:
                # names that do not fit their run are not turned (A-092): they go into a key of the strip
                # (group_key_handles), which the lint requires (8 key-missing)
                fig._fs_needs_key = list(getattr(fig, "_fs_needs_key", [])) + [gg.label]
                continue
            else:
                t_ = ax.text(cx, yb - 2.0, cand, transform=tr, ha="center", va="top", linespacing=1.05,
                             clip_on=False)
            if gg.italic:
                t_.set_fontstyle("italic")
            t_._fs_category = True
            texts.append(t_)
    else:
        tr = G.x_points_from_axes(ax, 1.0)
        x_strip = offset_pt + gp
        if strip:
            for i, t in enumerate(tags):
                g = S.GROUP[S.species_entry(t).group]
                ax.add_patch(Rectangle((x_strip, i + 0.07), sh, 0.86, facecolor=g.colour, edgecolor=g.edge,
                                       linewidth=g.edge_lw, transform=tr, clip_on=False, zorder=3))
        xb = x_strip + sh + 2.0
        for g, a, b in runs:
            gg = S.GROUP[g]
            ax.plot([xb - 1.5, xb, xb, xb - 1.5], [a + 0.1, a + 0.1, b - 0.1, b - 0.1], transform=tr, color=INK,
                    linewidth=0.5, solid_joinstyle="miter", clip_on=False, zorder=3)
            t_ = ax.text(xb + 3, (a + b) / 2, gg.label, transform=tr, ha="left", va="center", clip_on=False)
            t_._fs_category = True
            if gg.italic:
                t_.set_fontstyle("italic")
            texts.append(t_)
    return texts


def group_strip_top(ax, tags, *, strip_mm: float = 1.6, gap_mm: float = 1.5) -> list:
    """species-group strip ABOVE the cells of a matrix with species as columns (between the column heads and the
    cells): one neutral-ramp cell per column at x = 0.5, 1.5 ..., 0.35-pt n700 edges; the top tick labels (the
    species heads) move up by the strip. The names belong in a key (group_key_handles). Returns the patches."""
    _state.require_use()
    tr = G.y_points_from_axes(ax, 1.0)
    sh, gp = strip_mm * MM_PT, gap_mm * MM_PT
    out = []
    for i, t in enumerate(tags):
        g = S.GROUP[S.species_entry(t).group]
        p = Rectangle((i + 0.05, gp), 0.9, sh, facecolor=g.colour, edgecolor=g.edge, linewidth=g.edge_lw,
                      transform=tr, clip_on=False, zorder=3)
        p._fs_group_strip = True
        ax.add_patch(p)
        out.append(p)
    pad = ax.xaxis.get_major_ticks()[0].get_pad() if ax.xaxis.get_major_ticks() else 2.0
    ax.tick_params(axis="x", which="major", pad=pad + gp + sh + 1.0)
    return out


def group_key_handles(tags) -> list:
    """key entries of the species-group strip: one swatch per group present, registry order (A-092)"""
    from matplotlib.patches import Rectangle as _R
    present = []
    for t in tags:
        g = S.species_entry(t).group
        if g not in present:
            present.append(g)
    return [_R((0, 0), 1, 1, facecolor=S.GROUP[g].colour, edgecolor=S.GROUP[g].edge, linewidth=S.GROUP[g].edge_lw,
               label=S.GROUP[g].label) for g in S.GROUP_ORDER if g in present]


def species_matrix(parent, counts: pd.DataFrame, *, species_as: str = "columns", value: str = "count",
                   denominators: Mapping[str, int] | None = None, tree=None, annotate: bool | None = None,
                   family_blocks: bool = True, completeness: Mapping[str, float] | None = None,
                   vmax: float | None = None, colourbar_label: str | None = None, cb_ticks=None,
                   labels: Mapping[str, str] | None = None, note: str | None = None, ax=None,
                   cell_mm: tuple[float, float] | None = None) -> dict:
    """Species x family matrix (STYLE_GUIDE 7.5). counts: index = species tags (any order; drawn in SPECIES_ORDER),
    columns = family keys or labels; NaN = not assessed (hatch). Cells: seq_blue on the count (or per 10,000 gene
    models with `denominators`); a zero count is a white cell with an n300 edge and '0' in n700 (= not detected).
    Values are printed when every cell is >= 6.5 x 3.6 mm (annotate=None) - they must be in the plotted data.
    Species-group strip with brackets and group names (group_brackets), FAMILY block per family (labels: display
    names per family key, default the registry label), colour bar. species_as 'columns' (heads turned 45 deg) or
    'rows'. ax: draw into this Axes instead of a new one in `parent`. note: a line under the matrix ('Annotated gene
    models per gene set; 0 = not detected'). Returns {'matrix', 'colourbar', 'norm', 'group_labels'}."""
    _state.require_use()
    if tree is not None:
        raise NotImplementedError("species cladogram beside the matrix is not implemented; the group order is used")
    if completeness is not None:
        raise NotImplementedError("BUSCO completeness belongs in the species table (STYLE_GUIDE 7.5)")
    tags = [t for t in S.SPECIES_ORDER if any(S.species_entry(i).key == t for i in counts.index)]
    idx = {S.species_entry(i).key: i for i in counts.index}
    C = counts.loc[[idx[t] for t in tags]]
    fams = [S.family_of(c) for c in C.columns]
    V = C.to_numpy(float)
    if denominators is not None:
        den = np.array([denominators[idx[t]] for t in tags], float)
        V = V / den[:, None] * 1e4
    Vt = V if species_as == "rows" else V.T
    miss = np.isnan(Vt)
    zero = (Vt == 0) & ~miss
    vmax = vmax or float(np.nanmax(Vt)) or 1.0
    norm = P.seq_norm(0, vmax)
    if ax is None:
        ax = parent.subplots()
    nr, nc = Vt.shape
    ax.set_xlim(0, nc)
    ax.set_ylim(nr, 0)
    if cell_mm is not None:
        ax.set_aspect(cell_mm[1] / cell_mm[0], adjustable="box")
    if annotate is None:
        parent.get_figure(root=True).draw_without_rendering()
        w, h = G.axes_size_mm(ax)
        annotate = w / nc >= 6.5 and h / nr >= 3.6
    dec = 0 if denominators is None else 1
    for r in range(nr):
        for c in range(nc):
            v = Vt[r, c]
            if miss[r, c]:
                ax.add_patch(Rectangle((c + 0.05, r + 0.07), 0.9, 0.86, **S.CELL_STATES["not_assessed"].patch_kw()))
            elif zero[r, c]:
                ax.add_patch(Rectangle((c + 0.05, r + 0.07), 0.9, 0.86, facecolor=WHITE, edgecolor=N300,
                                       linewidth=LW_HAIR))
                if annotate:
                    tc = ax.text(c + 0.5, r + 0.5, "0", ha="center", va="center_baseline", color=N700)
                    tc._fs_in_cell = True
            else:
                fc = P.map_colour(P.SEQ_BLUE, norm, v)
                ax.add_patch(Rectangle((c + 0.05, r + 0.07), 0.9, 0.86, facecolor=fc, edgecolor="none", linewidth=0))
                if annotate:
                    tc = ax.text(c + 0.5, r + 0.5, T.num(v, dec), ha="center", va="center_baseline",
                                 color=P.text_on(fc))
                    tc._fs_in_cell = True
    for s_ in ax.spines.values():
        s_.set_visible(False)
    ax.tick_params(length=0)
    sp_axis, fam_axis = (ax.yaxis, ax.xaxis) if species_as == "rows" else (ax.xaxis, ax.yaxis)
    sp_axis.set_ticks(np.arange(len(tags)) + 0.5)
    T.set_species_labels(sp_axis, tags)
    fam_axis.set_ticks(np.arange(len(fams)) + 0.5)
    names = [(labels or {}).get(f.key, f.label) for f in fams]
    fam_axis.set_ticklabels(names)
    if species_as == "columns":
        ax.xaxis.tick_top()
        for lab in ax.get_xticklabels():
            lab.set_rotation(45)
            lab.set_ha("left")
            lab.set_va("bottom")
            lab.set_rotation_mode("anchor")
        if family_blocks:
            M.strip_cells(ax, np.arange(len(fams)) + 0.5, fams, orient="v", width_mm=2.0)
    else:
        ax.xaxis.tick_top()
        for lab in ax.get_xticklabels():
            lab.set_rotation(45)
            lab.set_ha("left")
            lab.set_va("bottom")
            lab.set_rotation_mode("anchor")
        if family_blocks:
            M.strip_cells(ax, np.arange(len(fams)) + 0.5, fams, orient="h", side="top", width_mm=2.0)
    label = colourbar_label or ("Annotated gene models per 10,000 gene models" if denominators is not None
                                else "Annotated gene models")
    ticks = cb_ticks if cb_ticks is not None else [t for t in np.linspace(0, vmax, 5)]
    if species_as == "columns":
        # STYLE_AMENDMENTS 14: the group strip stands BETWEEN the column heads and the cells, the group names go into
        # a key of the strip (never turned 45 deg, never under the matrix)
        group_strip_top(ax, tags)
        fig_ = parent.get_figure(root=True)
        fig_._fs_needs_key = list(getattr(fig_, "_fs_needs_key", [])) + [S.GROUP[g].label
                                                                         for g, _a, _b in _group_runs(tags)]
        glabels = []
    else:
        glabels = group_brackets(ax, tags, orient=species_as)
    pad = 2.0
    if species_as == "rows":
        # the colour bar stands right of the group names (the brackets and names are at the right of the matrix)
        fig_ = parent.get_figure(root=True)
        fig_.draw_without_rendering()
        r_ = fig_.canvas.get_renderer()
        x1 = max([t.get_window_extent(r_).x1 for t in glabels] + [ax.get_window_extent(r_).x1])
        pad = (x1 - ax.get_window_extent(r_).x1) / fig_.dpi * 25.4 + 3.0
    # one colour-bar rule (STYLE_AMENDMENTS 8): vertical, right of the matrix, title horizontal above it
    cax = M.colourbar(parent, ax, cmap=P.SEQ_BLUE, norm=norm, label=label, ticks=ticks, orient="v",
                      length_mm=min(25.0, max(12.0, G.axes_size_mm(ax)[1] * 0.6)), pad_mm=pad)
    needs = [S.GROUP[g].label for g, _a, _b in _group_runs(tags) if S.GROUP[g].label in
             getattr(parent.get_figure(root=True), "_fs_needs_key", [])]
    if needs and not any(getattr(lg, "_fs_where", None) == "right lower" for lg in getattr(parent, "legends", [])):
        G.legend_outside(parent, group_key_handles(tags), where="right lower", ncol=1,
                         italic_labels=[S.GROUP[g].label for g in S.GROUP if S.GROUP[g].italic])
    if note:
        parent.supxlabel(note, x=0.5, ha="center", color=N700, fontsize=_state.FS)
    return {"matrix": ax, "colourbar": cax, "completeness": None, "norm": norm, "group_labels": glabels}


def expression_blocks(parent, blocks: Mapping[str, pd.DataFrame], *, row_family: Mapping[str, str],
                      row_names: Mapping[str, str], n_libraries: Mapping[tuple[str, str], int], vmax: float,
                      cb_ticks=None, label: str = "log2(TPM + 1)", row_kind: str = "plain",
                      excluded: Mapping[tuple[str, str], bool] | None = None,
                      cell_mm: tuple[float, float] = (7.0, 5.0)) -> dict:
    """One block per species tag (side by side, equal cell size): rows = genes (index of each DataFrame), columns =
    stage file values, drawn in the registry's life-cycle order: the stage label turned 45 deg and 'n = k' under it
    (n_libraries[(tag, stage)] - a column of the plotted data); every cell is cell_mm (w, h) in every block;
    a stage without a library (NaN) or an excluded library -> hatch. FAMILY strip at the left of the first block;
    one shared colour bar. Returns {tag: Axes, 'colourbar': Axes}."""
    _state.require_use()
    tags = list(blocks)
    ncols = []
    stage_lists = {}
    for t in tags:
        order = [s.value for s in S.stages(t)]
        cols = [c for c in order if c in blocks[t].columns]
        extra = [c for c in blocks[t].columns if c not in order]
        if extra:
            raise KeyError(f"stages {extra} of {t} are not in the stage registry")
        stage_lists[t] = cols
        ncols.append(len(cols))
    nrows = max(len(b) for b in blocks.values())
    gs = parent.add_gridspec(1, len(tags), width_ratios=ncols, wspace=0.08)
    norm = P.seq_norm(0, vmax)
    out = {}
    head_texts = {}
    for j, t in enumerate(tags):
        ax = parent.add_subplot(gs[0, j])
        df = blocks[t]
        cols = stage_lists[t]
        V = df[cols].to_numpy(float)
        miss = np.isnan(V)
        if excluded:
            for ci, c in enumerate(cols):
                if excluded.get((t, c)):
                    miss[:, ci] = True
        pad = np.full((nrows - len(df), len(cols)), np.nan)
        M.heatmap(ax, np.vstack([V, pad]) if len(pad) else V, cmap=P.SEQ_BLUE, norm=norm, annotate=False,
                  missing=np.vstack([miss, np.ones_like(pad, bool)]) if len(pad) else miss, cell_mm=cell_mm)
        # blank the padding rows (they are not cells)
        for p in list(ax.patches):
            if p.get_y() >= len(df):
                p.remove()
        # column heads: the stage label turned 45 deg, and under it, horizontal just above the cells, 'n = k'.
        # The heads are texts outside the layout (as tick labels the layout engine would keep each block's heads
        # inside its own column of the grid and squeeze the cells); _reserve_above() reserves their height.
        tr_n = G.y_points_from_axes(ax, 1.0)
        heads = []
        for ci, c in enumerate(cols):
            ax.text(ci + 0.5, 2.0, T.n_label(n_libraries[(t, c)]), transform=tr_n, ha="center", va="bottom")
            h = ax.text(ci + 0.5, 2.0 + 8 * 1.2 + 2.0, S.stage_label(c, t), transform=tr_n, ha="left",
                        va="bottom", rotation=45, rotation_mode="anchor", clip_on=False)
            h.set_in_layout(False)
            h._fs_category = True
            heads.append(h)
        ax.set_xticks([])
        head_texts[t] = heads
        ax.set_yticks(np.arange(len(df)) + 0.5)
        names = [row_names.get(g, g) for g in df.index]
        if row_kind in ("gene", "protein"):
            T.set_tick_labels(ax.yaxis, names, kind=row_kind)
        else:
            ax.set_yticklabels(names)
        M.strip_cells(ax, np.arange(len(df)) + 0.5, [row_family[g] for g in df.index], orient="v")
        sp = S.species_entry(t)
        ax.set_xlabel(sp.short, fontweight="bold", fontstyle="italic", loc="left")
        out[t] = ax
    out["colourbar"] = M.colourbar(parent, out[tags[-1]], cmap=P.SEQ_BLUE, norm=norm, label=label,
                                   ticks=cb_ticks if cb_ticks is not None else list(np.linspace(0, vmax, 5)),
                                   length_mm=min(25.0, max(10.0, nrows * cell_mm[1] * 0.85)))
    out["norm"] = norm
    _reserve_above(parent, [(out[t], head_texts[t], t == tags[-1]) for t in tags])
    return out


def _reserve_above(parent, items) -> None:
    """For each (axes, out-of-layout texts, last): an invisible, non-drawing rectangle (no fill, no edge) above the
    axes that covers the texts' height - and, for the last axes, their extent to the right - so that the layout
    engine reserves that room. Measured on the current layout and refined once."""
    from matplotlib.transforms import ScaledTranslation
    fig = parent.get_figure(root=True)
    spacers = {}
    for _ in range(3):
        fig.draw_without_rendering()
        r = fig.canvas.get_renderer()
        for ax, texts, last in items:
            if not texts:
                continue
            bb = ax.get_window_extent(r)
            tb = [t.get_window_extent(r) for t in texts]
            h_pt = max(0.0, (max(b.y1 for b in tb) - bb.y1) / fig.dpi * 72)
            w_pt = (max(b.x1 for b in tb) - bb.x0) / fig.dpi * 72 if last else bb.width / fig.dpi * 72
            if id(ax) in spacers:
                sp = spacers[id(ax)]
                sp.set_width(w_pt)
                sp.set_height(h_pt)
            else:
                tr = G.pt_transform(fig) + ScaledTranslation(0, 1, ax.transAxes)
                sp = Rectangle((0, 0), w_pt, h_pt, fill=False, linewidth=0, edgecolor="none", transform=tr,
                               clip_on=False)
                sp._fs_spacer = True
                ax.add_patch(sp)
                spacers[id(ax)] = sp
