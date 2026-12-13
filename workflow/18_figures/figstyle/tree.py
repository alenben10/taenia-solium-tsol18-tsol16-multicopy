"""Collapsed gene tree with strips (module_spec.md section 8; STYLE_GUIDE 7.1). Bio.Phylo input, matplotlib primitives.

Only stable bipartitions may be collapsed: a CladeSpec whose tip set is not one side of a split in `stable_splits`
raises, so the figure cannot collapse what the analysis did not support.
"""
from __future__ import annotations

import csv
import math
from dataclasses import dataclass
from typing import Callable, Mapping, Sequence

import numpy as np
from matplotlib.collections import LineCollection
from matplotlib.patches import Polygon, Rectangle

from . import _state
from . import geometry as G
from . import marks as M
from . import palette as P
from . import semantics as S
from . import text as T
from ._state import LW_AXIS, LW_HAIR

INK, N700, N500, N300, N200, WHITE = P.INK, P.N700, P.N500, P.N300, P.N200, P.WHITE
MM_PT = 72 / 25.4
ROOTING_NOTE = "drawn with midpoint rooting; the tree is unrooted"
STABLE_KEY = "split stable in all runs"


@dataclass(frozen=True)
class CladeSpec:
    label: str
    family: str
    tips: frozenset


def read_tree(tree):
    from Bio import Phylo
    if isinstance(tree, str) or hasattr(tree, "__fspath__"):
        return Phylo.read(str(tree), "newick")
    return tree


def stable_splits_from_table(path: str, *, column: str = "tips", sep: str = ",") -> set:
    """set of frozensets of tip names from the analysis team's stable-bipartition table"""
    with open(path, newline="") as fh:
        return {frozenset(t.strip() for t in r[column].split(sep) if t.strip())
                for r in csv.DictReader(fh, delimiter="\t")}


def clades_from_table(path: str) -> list[CladeSpec]:
    """CladeSpecs from a table with columns label, family, tips (comma-separated). Clade names come from the
    analysis team; this function does not invent them."""
    with open(path, newline="") as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))
    if not rows or not {"label", "family", "tips"} <= set(rows[0]):
        raise ValueError(f"{path}: needs columns label, family, tips (names are the analysis team's)")
    return [CladeSpec(r["label"], r["family"], frozenset(t for t in r["tips"].split(",") if t)) for r in rows]


def _check_stable(clades, all_tips, stable_splits):
    norm = set()
    for s in stable_splits:
        s = frozenset(s)
        norm.add(s)
        norm.add(frozenset(all_tips) - s)
    for c in clades:
        if c.tips not in norm:
            raise ValueError(f"clade {c.label!r} is not a stable bipartition; it cannot be collapsed")
    return norm


def _wedge_height_mm(n):
    """2 mm (n <= 5) to 7 mm (n >= 1,000), log scale"""
    if n <= 5:
        return 2.0
    if n >= 1000:
        return 7.0
    return 2.0 + 5.0 * (math.log10(n) - math.log10(5)) / (3 - math.log10(5))


def collapsed_tree(ax, tree, *, clades: Sequence[CladeSpec], stable_splits: set,
                   strips: Sequence[str] = ("family", "groups"), focal_column: bool = True, scale: float = 0.5,
                   rooting_note: bool = True, tip_group: Mapping[str, str] | Callable | None = None,
                   tip_species: Mapping[str, str] | Callable | None = None, label_room: float = 0.9,
                   slot_mm: float | Callable = 8.0, rotate: bool = True, midpoint: bool = True,
                   tip_slot_mm: float | Callable = 1.0, wedge_dots: bool = False, xlim: tuple | None = None,
                   y_total: float | None = None, scale_bar: bool = True, tip_strips: bool = False,
                   tip_family: Mapping[str, str] | Callable | None = None,
                   tip_genus: Mapping[str, Sequence[str]] | Callable | None = None,
                   genera: Sequence[tuple[str, str, bool]] = (), strip_headings: bool = True,
                   genus_pitch_mm: float | None = None, cell_mm: float | None = None,
                   tip_cell_mm: float | None = None) -> dict:
    """Rectangular collapsed tree: 0.5-pt ink branches, n200 wedges with a 0.5-pt ink edge (apex at the clade stem,
    length = median root-to-tip length in the clade, height 2-7 mm by n), name over 'n = k', 3-pt ink dots on stable
    splits, strips at the right (family colour 2.5 mm; species groups 1.5-mm cells; T. solium column), scale bar.

    tip_group / tip_species map a tip name to a group key / species tag (dict or function). rotate=True turns the
    children of every node (the topology is unchanged; the tree object is modified, as midpoint rooting does) so that
    the clades appear in the order of `clades`. The x range is fitted so that clade labels end 6 pt before the strips
    and the y range so that the strip headings lie inside the axes. Returns
    {'y': {label or tip: y}, 'legend_note': ROOTING_NOTE, 'n': {label: tips}}.

    Options for a tree already collapsed to its stable splits (Fig S5; defaults keep the behaviour above):
    midpoint=False draws the tree with the root it has (the caller rooted it and states how); slot_mm may be a
    function (CladeSpec, n_tips) -> mm; tip_slot_mm = slot of a tip outside the clades; a CladeSpec with label ''
    prints only 'n = k' (an unnamed stable clade); wedge_dots=True puts the stable-split dot at the stem of every
    wedge (each wedge is a stable split); xlim fixes the x range (several axes on one scale; no x fitting);
    y_total fixes the y extent in slot units (columns of equal height); scale_bar=False omits the bar;
    strips may hold 'genera': one ink cell per entry of `genera` ((key, heading, italic)) present in the clade, from
    tip_genus (tip -> keys), one cell every genus_pitch_mm (default: 1.5-mm cells 0.6 pt apart; turned headings
    need about 3.3 mm); tip_strips=True draws the strips also for tips outside the clades (runs of equal cells
    merged), with tip_family (tip -> FAMILY key); strip_headings=False omits the turned headings; cell_mm caps
    the height of a clade's strip cells (equal cells when the slots differ); tip_slot_mm may be a function
    (tip name) -> mm or (space before, mm, space after) (room for a label beside a tip), and tip_cell_mm then keeps the tip's strip cells at the
    ordinary tip height.
    The result also holds 'leaves' (kind, name, y, slot) top to bottom and 'strip_right_pt' (end of the strips, in
    points from the axes' right edge)."""
    _state.require_use()
    t = read_tree(tree)
    if midpoint:
        t.root_at_midpoint()
    all_tips = [x.name for x in t.get_terminals()]
    stable = _check_stable(clades, all_tips, stable_splits)
    tipset_to_clade = {}
    for c in clades:
        node = t.common_ancestor(*c.tips) if len(c.tips) > 1 else next(x for x in t.get_terminals() if x.name in c.tips)
        if frozenset(x.name for x in node.get_terminals()) != c.tips:
            raise ValueError(f"clade {c.label!r} is not a node of the midpoint-rooted tree")
        tipset_to_clade[id(node)] = (c, node)
    depths = t.depths()

    def _fn(m):
        return (lambda tip: m(tip)) if callable(m) else (lambda tip: (m or {}).get(tip))
    gmap, smap, fmap, genmap = _fn(tip_group), _fn(tip_species), _fn(tip_family), _fn(tip_genus)

    # rotate children (topology unchanged) so that the clades come in the caller's order, top to bottom
    rank = {id(node): i for i, (_c, node) in enumerate(tipset_to_clade.values())}
    memo = {}

    def first(node):
        if id(node) not in memo:
            memo[id(node)] = rank[id(node)] if id(node) in rank else (
                len(rank) if node.is_terminal() else min(first(ch) for ch in node.clades))
        return memo[id(node)]
    if rotate:
        for node in t.find_clades(order="postorder"):
            if node.clades and id(node) not in rank:
                node.clades.sort(key=first)
    # leaves of the collapsed tree, top to bottom
    leaves = []

    def walk(node):
        if id(node) in tipset_to_clade:
            leaves.append(("clade", tipset_to_clade[id(node)]))
            return
        if node.is_terminal():
            leaves.append(("tip", node))
            return
        for ch in node.clades:
            walk(ch)
    walk(t.root)
    # slots: wedges get slot_mm, loose tips tip_slot_mm (data units are mm)
    y = 0.0
    ypos, slot = {}, {}
    for kind, obj in leaves:
        before = after = 0.0
        if kind == "clade":
            h = slot_mm(obj[0], len(obj[1].get_terminals())) if callable(slot_mm) else slot_mm
        else:
            h = tip_slot_mm(obj.name) if callable(tip_slot_mm) else tip_slot_mm
            if isinstance(h, tuple):
                before, h, after = h
        key = id(obj[1]) if kind == "clade" else id(obj)
        ypos[key] = y + before + h / 2
        slot[key] = h
        y += before + h + after
    total = y
    segs, dots = [], []

    def place(node):
        if id(node) in tipset_to_clade or node.is_terminal():
            return ypos[id(node)]
        ys = [place(ch) for ch in node.clades]
        x = depths[node]
        segs.append([(x, min(ys)), (x, max(ys))])
        for ch, yc in zip(node.clades, ys):
            segs.append([(x, yc), (depths[ch], yc)])
        ymid = (min(ys) + max(ys)) / 2
        ypos[id(node)] = ymid
        tips = frozenset(x_.name for x_ in node.get_terminals())
        if node is not t.root and tips in stable:
            dots.append((x, ymid))
        return ymid
    place(t.root)
    if wedge_dots:
        dots += [(depths[node], ypos[id(node)]) for _c, node in tipset_to_clade.values()]
    ax.add_collection(LineCollection(segs, colors=INK, linewidths=LW_AXIS, capstyle="projecting", zorder=2))
    if dots:
        xs, ys = zip(*dots)
        ax.plot(xs, ys, linestyle="none", marker="o", markersize=3, markerfacecolor=INK, markeredgecolor=INK,
                markeredgewidth=0.5, zorder=4)
    xmax = max(depths.values()) if depths else 1.0
    out = {"y": {}, "n": {}, "legend_note": ROOTING_NOTE if rooting_note else None, "leaves": []}
    labels_x = []
    label_texts, head_texts = [], []
    for kind, obj in leaves:
        if kind != "clade":
            continue
        c, node = obj
        yc = ypos[id(node)]
        x0 = depths[node]
        tips = node.get_terminals()
        L = float(np.median([depths[x_] - x0 for x_ in tips])) if len(tips) > 1 else 0.0
        h_pt = _wedge_height_mm(len(tips)) * MM_PT
        tr = G.y_points(ax, yc)
        ax.add_patch(Polygon([(x0, 0), (x0 + L, -h_pt / 2), (x0 + L, h_pt / 2)], closed=True, facecolor=N200,
                             edgecolor=INK, linewidth=LW_AXIS, joinstyle="miter", transform=tr, zorder=3))
        _state.declare_number(len(tips), source=f"tip count of clade {c.label or 'unnamed'} in the tree")
        if c.label:
            label_texts.append(ax.annotate(c.label, (x0 + L, yc), xytext=(3, 0.5), textcoords="offset points",
                                           ha="left", va="bottom"))
            label_texts.append(ax.annotate(T.n_label(len(tips)), (x0 + L, yc), xytext=(3, -0.5),
                                           textcoords="offset points", ha="left", va="top", color=N700))
        else:
            label_texts.append(ax.annotate(T.n_label(len(tips)), (x0 + L, yc), xytext=(3, 0),
                                           textcoords="offset points", ha="left", va="center", color=N700))
        labels_x.append(x0 + L)
        out["y"][c.label or ",".join(sorted(c.tips))] = yc
        out["n"][c.label or ",".join(sorted(c.tips))] = len(tips)
    for kind, obj in leaves:
        if kind == "tip":
            out["y"][obj.name] = ypos[id(obj)]
            out["leaves"].append(("tip", obj.name, ypos[id(obj)], slot[id(obj)]))
        else:
            out["leaves"].append(("clade", obj[0], ypos[id(obj[1])], slot[id(obj[1])]))

    # strips at the right of the axes (points from the axes' right edge)
    trs = G.x_points_from_axes(ax, 1.0)
    xcur = 2.0
    heads = []

    def rows_of(fn_clade, fn_tip):
        """[(y0, h, value)] per leaf (clades: 0.84 of the slot; tips: the full slot, equal neighbours merged)"""
        res = []
        for kind, obj in leaves:
            if kind == "clade":
                c, node = obj
                yc, h = ypos[id(node)], slot[id(node)]
                hc = h * 0.84 if cell_mm is None else min(h * 0.84, cell_mm)
                res.append([yc - hc / 2, hc, fn_clade(c, node), True])
            elif tip_strips:
                yc, h = ypos[id(obj)], slot[id(obj)]
                if tip_cell_mm is not None and h > tip_cell_mm:
                    h = tip_cell_mm
                v = fn_tip(obj.name)
                if res and not res[-1][3] and res[-1][2] == v and abs(res[-1][0] + res[-1][1] - (yc - h / 2)) < 1e-9:
                    res[-1][1] += h
                else:
                    res.append([yc - h / 2, h, v, False])
        return [r for r in res if r[2] not in (None, False)]
    if "family" in strips:
        w = 2.5 * MM_PT
        for y0, h, fam, _cl in rows_of(lambda c, node: c.family, lambda tip: fmap(tip)):
            M.family_cell(ax, xcur, y0, w, h, fam, transform=trs, clip_on=False)
        heads.append((xcur + w / 2, "type", False, False))
        xcur += w + 1.5 * MM_PT
    if "groups" in strips:
        w = 1.5 * MM_PT
        for kind, obj in leaves:
            if kind != "clade":
                continue
            c, node = obj
            yc = ypos[id(node)]
            present = {gmap(x_.name) for x_ in node.get_terminals()} - {None}
            for gi, gk in enumerate(S.GROUP_ORDER):
                if gk in present:
                    g = S.GROUP[gk]
                    ax.add_patch(Rectangle((xcur + gi * (w + 0.6), yc - slot[id(node)] * 0.42), w,
                                           slot[id(node)] * 0.84, facecolor=g.colour, edgecolor=g.edge,
                                           linewidth=g.edge_lw, transform=trs, clip_on=False, zorder=3))
        heads.append((xcur + len(S.GROUP_ORDER) * (w + 0.6) / 2, "species groups", False, False))
        xcur += len(S.GROUP_ORDER) * (w + 0.6) + 1.5 * MM_PT
    if "genera" in strips:
        w = 1.5 * MM_PT
        pitch = genus_pitch_mm * MM_PT if genus_pitch_mm else w + 0.6
        for gi, (gk, head, italic) in enumerate(genera):
            def has(tips_, gk=gk):
                return any(gk in (genmap(x_) or ()) for x_ in tips_)
            for y0, h, _v, _cl in rows_of(lambda c, node: has([x_.name for x_ in node.get_terminals()]),
                                          lambda tip: has([tip])):
                ax.add_patch(Rectangle((xcur + gi * pitch, y0), w, h, facecolor=INK, edgecolor="none",
                                       linewidth=0, transform=trs, clip_on=False, zorder=3))
            heads.append((xcur + gi * pitch + w / 2, head, italic, False))
        xcur += (len(genera) - 1) * pitch + max(w + 1.5 * MM_PT, pitch)
    if focal_column and tip_species is not None:
        w = 1.5 * MM_PT

        def focal(tips_):
            return any(s is not None and S.species_entry(s).focal for x_ in tips_
                       for s in (smap(x_) if isinstance(smap(x_), (list, tuple, set, frozenset)) else [smap(x_)]))
        for y0, h, _v, _cl in rows_of(lambda c, node: focal([x_.name for x_ in node.get_terminals()]),
                                      lambda tip: focal([tip])):
            ax.add_patch(Rectangle((xcur, y0), w, h, facecolor=INK, edgecolor="none", linewidth=0, transform=trs,
                                   clip_on=False, zorder=3))
        heads.append((xcur + w / 2, "T. solium", True, True))
        xcur += w
    out["strip_right_pt"] = xcur
    if strip_headings:
        for xh, txt, italic, bold in heads:
            h = ax.text(xh, -1.0, txt, transform=trs, rotation=90, ha="center", va="bottom")
            head_texts.append(h)
            if italic:
                h.set_fontstyle("italic")
            if bold:
                h.set_fontweight("bold")
    span = total if y_total is None else max(total, y_total)
    if scale_bar:
        _state.declare_number(scale, source="tree scale-bar length")
        ysb = span + 2.0
        ax.plot([0, scale], [ysb, ysb], color=INK, linewidth=1.0, solid_capstyle="butt", zorder=2)
        unit = "substitution" if scale == 1 else "substitutions"
        ax.annotate(f"{T._plain(scale)} {unit} per site", (0, ysb), xytext=(0, -2),
                    textcoords="offset points", ha="left", va="top")
    if xlim is None:
        ax.set_xlim(-0.02 * xmax, (max(labels_x) if labels_x else xmax) * (1 + label_room))
    else:
        ax.set_xlim(*xlim)
    ax.set_ylim(span + 6.0, -2.0)
    ax.axis("off")
    _fit_tree_axes(ax, label_texts if xlim is None else [], head_texts)
    return out


def _fit_tree_axes(ax, label_texts, head_texts, margin_pt: float = 6.0) -> None:
    """widen the x range until every clade label ends margin_pt before the axes' right edge (where the strips begin),
    and raise the top of the y range until the strip headings lie inside the axes (so the panel letter sits above
    them). Measured on the current layout, twice (the layout engine reacts to the change)."""
    fig = ax.get_figure(root=True)
    for _ in range(3):
        fig.draw_without_rendering()
        r = fig.canvas.get_renderer()
        bb = ax.get_window_extent(r)
        m = margin_pt / 72 * fig.dpi
        x0, x1 = ax.get_xlim()
        need = x1 - x0
        for t in label_texts:
            tb = t.get_window_extent(r)
            xa = t.xy[0]
            w = tb.x1 - (bb.x0 + (xa - x0) / (x1 - x0) * bb.width)
            if bb.width - m - w > 1:
                need = max(need, (xa - x0) * bb.width / (bb.width - m - w))
        y0, y1 = ax.get_ylim()            # inverted: y1 is the top
        top = max((t.get_window_extent(r).y1 for t in head_texts), default=bb.y1)
        dy = 0.0
        if top > bb.y1 - 1:
            dy = (top - bb.y1 + m / 2) / bb.height * abs(y0 - y1)
        if need <= (x1 - x0) * 1.001 and dy == 0:
            break
        ax.set_xlim(x0, x0 + need * 1.01)
        ax.set_ylim(y0, y1 - dy)


def tree_key_handles() -> list:
    from matplotlib.lines import Line2D
    return [Line2D([], [], linestyle="none", marker="o", markersize=3, markerfacecolor=INK, markeredgecolor=INK,
                   markeredgewidth=0.5, label=STABLE_KEY)]


def tip_pages(tree, *, clades: Sequence[CladeSpec], out_prefix: str, tips_per_page: int = 60,
              stable_splits: set | None = None) -> list[str]:
    """Supplementary PDF pages (W2, 8-pt tip labels at 3.6-mm pitch, at most 60 tips per page, one named clade per
    page or more pages for big clades). Returns the written paths."""
    _state.require_use()
    from matplotlib.backends.backend_pdf import PdfPages
    t = read_tree(tree)
    t.root_at_midpoint()
    paths = []
    for c in clades:
        node = t.common_ancestor(*c.tips) if len(c.tips) > 1 else next(x for x in t.get_terminals()
                                                                         if x.name in c.tips)
        tips = node.get_terminals()
        for p0 in range(0, len(tips), tips_per_page):
            chunk = tips[p0:p0 + tips_per_page]
            h_mm = min(_state.HMAX_MM, max(40, int(math.ceil((len(chunk) * 3.6 + 20) / 5) * 5)))
            fig, axs = G.figure(_state.W2, h_mm)
            ax = axs[0]
            d = node.depths() if hasattr(node, "depths") else {}
            from Bio.Phylo.BaseTree import Tree
            sub = Tree(root=node)
            dd = sub.depths()
            for i, tip in enumerate(chunk):
                ax.plot([0, dd[tip]], [i, i], color=INK, linewidth=LW_AXIS)
                ax.annotate(tip.name, (dd[tip], i), xytext=(3, 0), textcoords="offset points", va="center")
            ax.set_ylim(len(chunk) - 0.5, -1.5)
            ax.axis("off")
            G.row_heading(ax, f"{c.label}")
            path = f"{out_prefix}_{len(paths) + 1:02d}.pdf"
            fig.savefig(path, metadata={"CreationDate": None})
            import matplotlib.pyplot as plt
            plt.close(fig)
            paths.append(path)
    return paths
