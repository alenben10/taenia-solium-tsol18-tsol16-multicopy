#!/usr/bin/env python3
"""FigS5: the family tree collapsed to its stable bipartitions (replaces the 518-tip tree of module 10).

The reference-run consensus tree (MAFFT, gappyout, ModelFinder), midpoint-rooted for drawing only, with every split
that is not stable collapsed (derive/figS5_collapsed_tree.py). A stable bipartition is recovered in every run with
SH-aLRT and UFBoot at or above the analysis team's thresholds (criterion read from the key-number definitions and
checked against both tables; not changed here; fs.collapsed_tree refuses to collapse anything else). What remains
is one polytomy at the root: the maximal stable bipartitions (wedges, n printed, a dot at the stem) and the single
units outside every stable bipartition (lines). The polytomy is drawn in three columns on one x scale.
Strips: rule-based named type (FAMILY scale, genus rule), genera present (Taenia, Hydatigera, Echinococcus; ink
cells), T. solium units. Type names and the published antigens are written at their clade (column 1). The 18K
group (recovered in every run, below the UFBoot threshold in one) is bracketed with its numbers and is not drawn as
a clade. No support values on the figure (Table S8). The plan asks for no tip-level pages: the Newick file is the
supplement (fs.tip_pages draws flat tip lines, not the topology).

Run: cd workflow/18_figures && FIG_DRAFT=1 nice -n 10 python -B figS5_collapsed_tree.py
"""
import copy
import re
import warnings
import sys
import textwrap
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))

import pandas as pd  # noqa: E402
from Bio import Phylo  # noqa: E402
from Bio.Phylo.BaseTree import Clade, Tree  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402

import figio  # noqa: E402
import figstyle as fs  # noqa: E402
from figstyle import geometry as G  # noqa: E402
from figstyle import tree as FT  # noqa: E402

FIG = "FigS5"
# the tree axes are placed by hand (three columns on one x scale); the layout engine only places the key
warnings.filterwarnings("ignore", message="There are no gridspecs with layoutgrids")
NAMED = ("18k", "16k", "45w", "tso31", "eg95", "oncb")
BLOCK_ORDER = NAMED + ("oaf", "onca", "generic")
GENERA = ("Taenia", "Hydatigera", "Echinococcus")         # consistency_rules section 4, variable 2
ANTIGEN_ORDER = ("TSOL18", "TSOL16A", "TSOL16B", "TSOL45-1A", "TSO45-4 product", "Tso31a", "EG95", "EM95", "oncB")
# geometry (mm)
WIDTH_MM = 170.0
N_COLUMNS = 3
TIP_SLOT = 0.55            # one unit outside every stable bipartition
LINE = 3.5                 # one 8-pt text line
WEDGE_GAP = 1.0
STRIP_MM = 17.0            # strips right of each tree axes (type, three genera, T. solium)
ANNOT_MM = 41.0            # names at the clades (column 1)
GAP_MM = 2.0
EDGE_MM = 1.0
HEAD_MM = 19.0             # turned strip headings (inside the axes, above the rows)
TOP_MM = 1.0
BOTTOM_MM = 2.0
KEY_MM = 46.0              # key: bottom of the annotation column of column 1
WRAP = 27                  # characters per annotation line
SCALE = 1.0                # scale bar (substitutions per site)


def _criterion(key_numbers: pd.DataFrame) -> dict:
    """SH-aLRT and UFBoot thresholds of the stable-split rule, as written by the analysis team"""
    d = key_numbers.set_index("name").loc["refclade_18K_runs_meeting_threshold", "definition"]
    m = re.search(r"SH-aLRT\s*>=\s*([\d.]+)\s+and\s+UFBoot\s*>=\s*([\d.]+)", str(d))
    if not m:
        raise ValueError(f"stability criterion not found in the key-number definition: {d!r}")
    return {"sh": float(m.group(1)), "ufb": float(m.group(2))}


def _genus_order(genera: str) -> tuple:
    gs = [g for g in str(genera).split(";") if g]
    return (-len(gs), min((GENERA.index(g) if g in GENERA else len(GENERA)) for g in gs) if gs else 9)


def _antigen_key(a: str):
    """T. solium antigens first (type order), then the other species' antigens alphabetically"""
    return (0, ANTIGEN_ORDER.index(a)) if a in ANTIGEN_ORDER else (1, a)


def _names(antigens: str, units: str) -> str:
    s = ", ".join(sorted((a for a in antigens.split(";") if a), key=_antigen_key))
    if s and units:
        s += f" ({units.replace(';', ', ')})"
    return s


def build_items(nodes: pd.DataFrame) -> list[dict]:
    """root children in drawing order: named types (canonical order), unnamed OAF, oncA-like, generic FnIII;
    stable bipartitions before single units within a type, cross-genus first, larger first"""
    rc = nodes[nodes.root_child].copy()
    items = []
    for fam in BLOCK_ORDER:
        b = rc[rc.family == fam].copy()
        b["_g"] = b.genera.map(_genus_order)
        b["_a"] = b.antigens.fillna("").ne("")
        w = b[b.node_kind == "stable_split"].sort_values(["_g", "n_tips", "node_id"], ascending=[True, False, True])
        t = b[b.node_kind == "tip"].sort_values(["_a", "_g", "depth"], ascending=[False, True, True])
        for r in list(w.itertuples()) + list(t.itertuples()):
            items.append(dict(node_id=r.node_id, kind="clade" if r.node_kind == "stable_split" else "tip",
                              family=fam, n_tips=int(r.n_tips), named=fam in NAMED,
                              antigens=r.antigens if isinstance(r.antigens, str) else "",
                              units=r.antigen_units if isinstance(r.antigen_units, str) else "",
                              genera=r.genera, has_tsol=bool(r.has_tsol), depth=float(r.depth),
                              median_tip_depth=float(r.median_tip_depth), composition=r.composition_class,
                              min_sh=r.min_sh, min_ufb=r.min_ufb))
    return items


def label_lines(item) -> list[str]:
    """the text written at a named stable clade: type name, then its published antigens"""
    lab = fs.FAMILY[item["family"]].label
    names = _names(item["antigens"], item["units"])
    return textwrap.wrap(f"{lab}: {names}" if names else lab, WRAP, break_on_hyphens=False)


def assign_slots(items: list[dict], ref18_lines: int) -> None:
    g18 = [i for i in items if i["family"] == "18k"]
    for i in items:
        if i["kind"] == "tip":
            i["slot"] = TIP_SLOT
        elif i["named"] and i["family"] != "18k":
            i["slot"] = max(LINE, len(label_lines(i)) * LINE) + 0.4
        else:
            i["slot"] = max(LINE, FT._wedge_height_mm(i["n_tips"]) + WEDGE_GAP)
    if g18:                                              # the 18K bracket holds its text: room after the last unit
        need = ref18_lines * LINE + 0.6 - sum(i["slot"] for i in g18)
        if need > 0:
            g18[-1]["pad_after"] = need
    # single units with a named antigen: room for their label line (adjacent units of one type share it)
    runs, prev = [], None
    for k, i in enumerate(items):
        if i["kind"] == "tip" and i["antigens"] and i["family"] != "18k":
            if prev is not None and prev == k - 1 and runs[-1][-1]["family"] == i["family"]:
                runs[-1].append(i)
            else:
                runs.append([i])
            prev = k
    for run in runs:
        lines = len(textwrap.wrap(_names(";".join(i["antigens"] for i in run),
                                         ";".join(sorted({u for i in run for u in i["units"].split(";") if u}))),
                                  WRAP, break_on_hyphens=False))
        need = lines * LINE + 0.4 - TIP_SLOT * len(run)
        if need > 0:
            run[0]["pad_before"] = need / 2
            run[-1]["pad_after"] = need / 2
        run[0]["run"] = run


def height_of(i) -> float:
    return i["slot"] + i.get("pad_before", 0.0) + i.get("pad_after", 0.0)


def split_columns(items: list[dict]) -> list[list[dict]]:
    """the named block stays in column 1; the rest fills the columns to about equal height in drawing order"""
    h_of = [height_of(i) for i in items]
    target = sum(h_of) / N_COLUMNS
    cols, cur, h = [], [], 0.0
    for it, hh in zip(items, h_of):
        if len(cols) < N_COLUMNS - 1 and h + hh / 2 > target and not it["named"]:
            cols.append(cur)
            cur, h = [], 0.0
        cur.append(it)
        h += hh
    cols.append(cur)
    return cols


def column_tree(full: Tree, col: list[dict]) -> Tree:
    """the root polytomy restricted to the children of one column (same root, same branch lengths)"""
    by_name = {c.name: c for c in full.root.clades}
    root = Clade(branch_length=0.0, clades=[copy.deepcopy(by_name[i["node_id"]]) for i in col])
    return Tree(root=root, rooted=True)


def annotate(ax, res, col, x_pt, ref18):
    """type names and protein names at their clade (column 1); the 18K group bracketed with its numbers"""
    rows = []
    tr = G.x_points_from_axes(ax, 1.0)
    pos = {}
    for kind, obj, y, slot in res["leaves"]:
        name = obj if kind == "tip" else next(i["node_id"] for i in col if i.get("_spec") is obj)
        pos[name] = (y, slot)

    def bracket(y0, y1):
        ax.plot([x_pt, x_pt + 2, x_pt + 2, x_pt], [y0, y0, y1, y1], transform=tr, color=fs.N500,
                linewidth=fs.LW_HAIR, solid_capstyle="butt", clip_on=False)

    def write(y, lines, va="center", secondary=False):
        t = ax.text(x_pt + 5, y, "\n".join(lines), transform=tr, ha="left", va=va,
                    color=fs.N700 if secondary else fs.INK)
        t.set_linespacing(1.05)
        return t

    g18 = [i for i in col if i["family"] == "18k"]
    if g18:
        y0 = pos[g18[0]["node_id"]][0] - pos[g18[0]["node_id"]][1] / 2 + 0.3
        y1 = pos[g18[-1]["node_id"]][0] + pos[g18[-1]["node_id"]][1] / 2 + g18[-1].get("pad_after", 0.0)
        bracket(y0, y1)
        names = _names(";".join(i["antigens"] for i in g18), "")
        head = textwrap.wrap(f"{fs.FAMILY['18k'].label}: {names}", WRAP, break_on_hyphens=False)
        write(y0 - 0.3, head, va="top")
        write(y0 - 0.3 + len(head) * LINE, ref18["lines"], va="top", secondary=True)
        rows.append(dict(panel="A", feature="18K group (bracket; not a stable bipartition)",
                         node_ids=";".join(i["node_id"] for i in g18), antigens=names,
                         runs_recovered=ref18["recovered"], n_runs=ref18["runs"],
                         runs_meeting_threshold=ref18["meeting"], min_ufb=ref18["min_ufb"], min_sh=ref18["min_sh"]))
    for i in col:
        if i["family"] == "18k":
            continue
        if i["kind"] == "clade" and i["named"]:
            lines = label_lines(i)
            write(pos[i["node_id"]][0], lines)
            rows.append(dict(panel="A", feature="type and named antigens at a stable bipartition",
                             node_ids=i["node_id"], label=" ".join(lines)))
        elif i.get("run"):
            run = i["run"]
            ya = pos[run[0]["node_id"]][0] - TIP_SLOT / 2
            yb = pos[run[-1]["node_id"]][0] + TIP_SLOT / 2
            ym = (ya + yb) / 2
            bracket(ya, yb)
            units = ";".join(sorted({u for r in run for u in r["units"].split(";") if u}))
            lines = textwrap.wrap(_names(";".join(r["antigens"] for r in run), units), WRAP,
                                  break_on_hyphens=False)
            write(ym, lines)
            rows.append(dict(panel="A", feature="named antigens of single units",
                             node_ids=";".join(r["node_id"] for r in run), label=" ".join(lines)))
    return rows


def main():
    fs.use()
    nodes = figio.load("fig_s5_collapsed_nodes")
    tree = Phylo.read(str(figio.path("fig_s5_collapsed_tree")), "newick")
    stab = figio.load("stable_bipartitions")
    ref = figio.load("reference_clade_checks")
    keys = figio.load("key_numbers_r2_antigen")
    out = figio.outdir()

    crit = _criterion(keys)
    # the stable table and the reference-clade checks follow the criterion (checked, not changed)
    if not ((stab.min_sh >= crit["sh"]) & (stab.min_ufb >= crit["ufb"])).all():
        raise ValueError("a stable split misses the stability criterion")
    if not (ref.meets_threshold == (ref.recovered & (ref.sh >= crit["sh"]) & (ref.ufb >= crit["ufb"]))).all():
        raise ValueError("reference_clade_checks disagree with the stability criterion")
    r18 = ref[ref.clade == "18K"]
    ref18 = dict(recovered=int(r18.recovered.sum()), runs=int(r18.run.nunique()),
                 meeting=int(r18.meets_threshold.sum()), min_ufb=float(r18.ufb.min()), min_sh=float(r18.sh.min()))
    if ref18["meeting"] == ref18["runs"]:
        raise ValueError("the 18K group meets the criterion in every run: it would be a stable clade")
    ref18["lines"] = ["not stable: recovered in", f"{ref18['recovered']} of {ref18['runs']} runs, "
                      f"minimum UFBoot {fs.num(ref18['min_ufb'])}"]
    stable_sets = {frozenset(x for x in str(t).split(",") if x) for t in stab.tips}

    tips_tab = nodes[nodes.node_kind == "tip"].set_index("node_id")
    tip_family = tips_tab.family.to_dict()
    tip_genus = {k: tuple(str(v).split(";")) for k, v in tips_tab.genera.items()}
    tip_species = {k: [s for s in str(v).split(";") if s] for k, v in tips_tab.species.items()}

    items = build_items(nodes)
    head18 = textwrap.wrap(f"{fs.FAMILY['18k'].label}: "
                           + _names(";".join(i["antigens"] for i in items if i["family"] == "18k"), ""),
                           WRAP, break_on_hyphens=False)
    assign_slots(items, len(head18) + len(ref18["lines"]))
    cols = split_columns(items)
    tip_slot = {i["node_id"]: (i.get("pad_before", 0.0), i["slot"], i.get("pad_after", 0.0))
                for c in cols for i in c if i["kind"] == "tip"}
    heights = [sum(height_of(i) for i in c) for c in cols]
    y_total = max(heights)
    xmax = float(nodes.max_tip_depth.max())

    height = int(5 * -(-(y_total + 8 + HEAD_MM + TOP_MM + BOTTOM_MM) // 5))
    fig, _ = fs.figure(fs.W2, height, rows=0)
    A = (WIDTH_MM - 2 * EDGE_MM - N_COLUMNS * STRIP_MM - ANNOT_MM - (N_COLUMNS - 1) * GAP_MM) / N_COLUMNS
    axes, x = [], EDGE_MM
    for c in range(N_COLUMNS):
        rect = [x / WIDTH_MM, BOTTOM_MM / height, A / WIDTH_MM, (height - TOP_MM - BOTTOM_MM) / height]
        axes.append(fig.add_axes(rect))
        x += A + STRIP_MM + (ANNOT_MM if c == 0 else 0) + GAP_MM
    xlim = [-0.03 * xmax, xmax * 1.45]
    plotted, results = [], []
    for c, (ax, col) in enumerate(zip(axes, cols)):
        t = column_tree(tree, col)
        specs = []
        for i in col:
            if i["kind"] != "clade":
                continue
            tips = frozenset(x_.name for x_ in t.find_any(name=i["node_id"]).get_terminals())
            spec = FT.CladeSpec("", i["family"], tips)   # names are written in column 1, beside the strips
            i["_spec"] = spec
            specs.append(spec)
        res = fs.collapsed_tree(
            ax, t, clades=specs, stable_splits=stable_sets, strips=("family", "genera"), focal_column=True,
            tip_species=tip_species.get, tip_family=tip_family.get, tip_genus=tip_genus.get,
            genera=[(g, g, True) for g in GENERA], genus_pitch_mm=3.3, tip_strips=True, midpoint=False,
            rotate=False, slot_mm=lambda spec, n, col=col: next(i for i in col if i.get("_spec") is spec)["slot"],
            tip_slot_mm=tip_slot.get, tip_cell_mm=TIP_SLOT, wedge_dots=True, xlim=tuple(xlim), y_total=y_total, scale_bar=(c == 0),
            scale=SCALE, cell_mm=LINE * 0.84)
        results.append(res)
        for k, i in enumerate(col):
            plotted.append(dict(panel="A", feature="stable bipartition (collapsed)" if i["kind"] == "clade"
                                else "single unit outside every stable bipartition", column=c + 1, order=k + 1,
                                node_ids=i["node_id"], n_tips=i["n_tips"], type=fs.FAMILY[i["family"]].label,
                                genera=i["genera"], has_tsol=i["has_tsol"], antigens=i["antigens"],
                                antigen_units=i["units"], stem_depth_subs_per_site=round(i["depth"], 4),
                                median_tip_depth_subs_per_site=round(i["median_tip_depth"], 4),
                                composition_class=i["composition"] if i["kind"] == "clade" else "",
                                min_sh=i["min_sh"], min_ufb=i["min_ufb"]))
    plotted += annotate(axes[0], results[0], cols[0], results[0]["strip_right_pt"] + 4, ref18)
    _fit_common_scale(fig, axes, xlim)

    present = [f for f in fs.FAMILY_ORDER if any(i["family"] == f for i in items)]
    wedge = Line2D([], [], linestyle="none", marker="<", markersize=6, markerfacecolor=fs.N200,
                   markeredgecolor=fs.INK, markeredgewidth=fs.LW_AXIS, label="units of a stable bipartition")
    dot = FT.tree_key_handles()[0]
    dot.set_label("stable bipartition")
    line = Line2D([], [], color=fs.INK, linewidth=fs.LW_AXIS, label="single unit")
    # the key sits in the empty lower part of column 1's annotation area (outside the tree axes)
    # (an empty axes holds it: the layout engine cannot place a key inside a hand-placed column)
    fig.set_layout_engine("none")
    x0 = EDGE_MM + A + STRIP_MM + 1.0
    ax_key = fig.add_axes([x0 / WIDTH_MM, BOTTOM_MM / height, (ANNOT_MM - 1.0) / WIDTH_MM, KEY_MM / height])
    ax_key.axis("off")
    ax_key.legend(handles=fs.key_handles("FAMILY", present=present) + [dot, wedge, line], loc="lower left",
                  ncol=1, borderaxespad=0)

    plotted.append(dict(panel="A", feature="stability criterion", criterion_min_sh=crit["sh"],
                        criterion_min_ufb=crit["ufb"], n_runs=ref18["runs"]))
    plotted.append(dict(panel="A", feature="scale bar", length_subs_per_site=SCALE))
    plotted.append(dict(panel="A", feature="tree summary", n_root_children=len(items),
                        n_stable_maximal=sum(i["kind"] == "clade" for i in items),
                        n_single_units=sum(i["kind"] == "tip" for i in items),
                        n_tips_total=int((nodes.node_kind == "tip").sum()), n_stable_splits=int(len(stab))))
    fs.save(fig, FIG, data=pd.DataFrame(plotted), outdir=out, colour_scale="FAMILY")
    figio.report(FIG)


def _fit_common_scale(fig, axes, xlim, margin_pt=3.0):
    """one x range for the three columns (equal widths, so one scale): the largest scale at which every 'n = k'
    label ends margin_pt inside its axes (the strips begin there)"""
    for _ in range(6):
        fig.draw_without_rendering()
        r = fig.canvas.get_renderer()
        x0, x1 = axes[0].get_xlim()
        worst = x1
        for ax in axes:
            bb = ax.get_window_extent(r)
            ppu = bb.width / (x1 - x0)
            for t in ax.texts:
                # the 'n = k' labels: annotations anchored at a wedge end (the scale-bar text is anchored at 0)
                if not hasattr(t, "xyann") or t.get_rotation() != 0 or t.xy[0] <= 0:
                    continue
                tb = t.get_window_extent(r)
                if tb.x0 > bb.x1:                        # annotations right of the strips (column 1)
                    continue
                lab = tb.x1 - (bb.x0 + (t.xy[0] - x0) * ppu)
                # x range at which the label ends margin_pt inside the axes
                need = x0 + (t.xy[0] - x0) * bb.width / (bb.width - margin_pt / 72 * fig.dpi - lab)
                worst = max(worst, need)
        if worst <= x1 * 1.0005:
            break
        for ax in axes:
            ax.set_xlim(x0, worst * 1.002)


if __name__ == "__main__":
    figio.main_guard(main, FIG)
