#!/usr/bin/env python3
"""FigS1: embedding of all FnIII-like units; join levels between the named types.

A  t-SNE of all FnIII-like units as computed by module 10 (23_unit_clustering.py; not recomputed). Points by unit
   class: proteome units by the rule (OAF, oncA-like, generic FnIII, unassigned), the reference units by their
   reference class; the six M. corti candidate units as the undecided state (open diamonds); the 16 prototype units
   of the named OAF types ringed. Overview only: no axis, a 10-mm corner key.
B  single-linkage join levels between the named types and towards the oncA-like group and generic FnIII units, drawn
   as the dendrogram they define (the bottleneck matrix of single linkage is ultrametric; checked), on a bit-score
   axis with the boundary band and the rule floor as in Fig 2A.

Reads only registry inputs (figio). Run: cd workflow/18_figures && nice -n 10 python -B figS1_unit_embedding.py
"""
import re
import sys

from pathlib import Path  # noqa: E402
HERE = Path(__file__).resolve().parent  # workflow/18_figures (CONTRIBUTING 6.1: no machine path)
sys.path.insert(0, str(HERE))
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402
from matplotlib.patches import Rectangle  # noqa: E402
from matplotlib.transforms import ScaledTranslation  # noqa: E402

import figio  # noqa: E402
import figstyle as fs  # noqa: E402

FIG = "FigS1"
NAMED = ("18K", "16K", "45W_d1", "45W_d2", "Tso31_d1", "Tso31_d2", "EG95", "oncB")
DRAW_ORDER = ("generic", "unassigned", "onca", "oaf")          # background first; undecided and prototypes on top
MS_CLOUD = 2.5                                                    # > 300 points per class: small markers (>= 2.5 pt)


# ============================================================================================== panel A data
def data_a():
    e = figio.load("unit_embedding")
    rule = figio.load("unit_rule_classes")
    ref = figio.load("reference_unit_classes").set_index("unit_id")
    mc = figio.load("mcorti_candidates")
    src = figio.path("unit_embedding_method").read_text()
    # t-SNE parameters as used by module 10 (the legend states them; nothing is typed here)
    perplexity = int(re.search(r"TSNE\([^)]*perplexity=(\d+)", src).group(1))
    seed = int(re.search(r"embed\(D, seed=(\d+)\)", src).group(1))

    rows = []
    for r in rule.itertuples():
        for u in str(r.units).split(";"):
            if ":" not in u:
                continue
            se, cls, _margin = u.split(":")
            rows.append((f"{r.protein}/{se}", cls))
    rc = dict(rows)
    assert len(rc) == len(rows), "duplicate unit ids in the rule table"
    prot = e.source == "proteome"
    missing = set(e.unit_id[prot]) - set(rc)
    assert not missing, f"{len(missing)} proteome units without a rule call"
    cls_raw = [rc[u] if p else ref.loc[u, "ref_class"] for u, p in zip(e.unit_id, prot)]
    e = e.assign(class_source=np.where(prot, "rule unit class", "reference class"), class_label=cls_raw)
    # the rule and the reference classes agree wherever the rule assigns a class (checked, not assumed)
    called = prot & (e.class_label != "unassigned")
    assert (e.loc[called, "class_label"] == e.loc[called, "unit_id"].map(ref.ref_class)).all()
    e["fam"] = [fs.family_of(c).key for c in e.class_label]
    # the six M. corti candidate units: the undecided state (the other units of the same genes keep their class)
    cand = mc[mc.frozen_unit_class == "unassigned"]
    assert cand.gene_id.nunique() == len(cand) == 6, cand
    assert set(cand.unit_id) <= set(e.unit_id)
    is_c = e.unit_id.isin(cand.unit_id)
    assert (e.loc[is_c, "fam"] == "unassigned").all()
    e.loc[is_c, "fam"] = "undecided"
    e["gene_id_candidate"] = e.unit_id.map(cand.set_index("unit_id").gene_id)
    # prototype units of the named OAF types (the generic and oncA prototypes are not ringed)
    e["prototype_named_type"] = e.named_type.where(e.named_type.isin(NAMED))
    assert e.prototype_named_type.notna().sum() == 16
    assert (e.loc[e.prototype_named_type.notna(), "fam"] == "oaf").all()
    e["class_display"] = [("OAF" if f == "oaf" else fs.FAMILY[f].label) for f in e.fam]
    return e, perplexity, seed


def corner_key(ax):
    """10-mm 't-SNE 1 / t-SNE 2' key in the lower-left corner (no axis, no ticks)"""
    fig = ax.get_figure(root=True)
    L = 10 / 25.4 * 72
    tr = fs.geometry.pt_transform(fig) + ScaledTranslation(0, 0, ax.transAxes)
    ax.plot([0, L], [0, 0], transform=tr, color=fs.INK, linewidth=fs.LW_AXIS, clip_on=False, solid_capstyle="butt")
    ax.plot([0, 0], [0, L], transform=tr, color=fs.INK, linewidth=fs.LW_AXIS, clip_on=False, solid_capstyle="butt")
    fs.declare_number(1, source="index of the first t-SNE dimension in the corner key")
    fs.declare_number(2, source="index of the second t-SNE dimension in the corner key")
    ax.text(0, -2, "t-SNE 1", transform=tr, ha="left", va="top")
    ax.text(-2, 0, "t-SNE 2", transform=tr, ha="right", va="bottom", rotation=90)


def draw_a(ax, e):
    for f in DRAW_ORDER:
        d = e[e.fam == f]
        if f == "unassigned":
            fs.class_dots(ax, d.x, d.y, "unassigned", size=MS_CLOUD, zorder=2)
        else:
            fs.dots(ax, d.x, d.y, colour=fs.FAMILY[f].colour, size=MS_CLOUD, zorder=1 if f == "generic" else 2)
    p = e[e.prototype_named_type.notna()]
    ax.plot(p.x, p.y, linestyle="none", marker="o", markersize=fs.MS_OPEN, markerfacecolor=fs.FAMILY["oaf"].colour,
            markeredgecolor=fs.INK, markeredgewidth=fs.LW_CTX, zorder=4)
    c = e[e.fam == "undecided"]
    fs.class_dots(ax, c.x, c.y, "undecided", size=fs.MS_OPEN, zorder=5)
    # the six candidate units lie at one position of the embedding: say so beside the mark
    fs.direct_label(ax, float(c.x.mean()), float(c.y.mean()), fs.n_label(len(c)), dx_pt=5, secondary=True)
    # direct class labels (colour is not the only cue): under the OAF cloud, above the oncA-like cloud
    o = e[e.fam == "oaf"]
    fs.direct_label(ax, float(o.x.median()), float(o.y.min()), "OAF", dx_pt=0, dy_pt=-5, ha="center", va="top")
    a = e[e.fam == "onca"]
    fs.direct_label(ax, float(a.x.median()), float(a.y.max()), "oncA-like", dx_pt=0, dy_pt=5, ha="center",
                    va="bottom")
    ax.set_aspect("equal", adjustable="datalim")
    pad = 4
    ax.set_xlim(e.x.min() - pad, e.x.max() + pad)
    ax.set_ylim(e.y.min() - pad, e.y.max() + pad)
    ax.set_xticks([])
    ax.set_yticks([])
    for s in ax.spines.values():
        s.set_visible(False)
    corner_key(ax)


def handles_a(e):
    n = e.fam.value_counts()
    hs = [Line2D([], [], linestyle="none", marker="o", markersize=MS_CLOUD, markerfacecolor=fs.FAMILY["oaf"].colour,
                 markeredgecolor=fs.WHITE, markeredgewidth=0.5, label="OAF"),
          Line2D([], [], linestyle="none", marker="o", markersize=fs.MS_OPEN, markerfacecolor=fs.FAMILY["oaf"].colour,
                 markeredgecolor=fs.INK, markeredgewidth=fs.LW_CTX, label="prototype unit of a named type"),
          Line2D([], [], linestyle="none", marker="o", markersize=MS_CLOUD, markerfacecolor=fs.FAMILY["onca"].colour,
                 markeredgecolor=fs.WHITE, markeredgewidth=0.5, label=fs.FAMILY["onca"].long),
          Line2D([], [], linestyle="none", marker="o", markersize=MS_CLOUD, markerfacecolor=fs.FAMILY["generic"].colour,
                 markeredgecolor=fs.WHITE, markeredgewidth=0.5, label=fs.FAMILY["generic"].label),
          Line2D([], [], label=fs.FAMILY["unassigned"].label, **fs.FAMILY["unassigned"].marker_kw(MS_CLOUD)),
          Line2D([], [], label=f"{fs.species('mcor')} units, undecided", **fs.FAMILY["undecided"].marker_kw())]
    assert all(n.get(k, 0) > 0 for k in ("oaf", "onca", "generic", "unassigned", "undecided"))
    return hs


# ============================================================================================== panel B data
def data_b():
    tj = figio.load("type_join_levels")
    grid = figio.load("boundary_grid")
    fp = grid[grid.frozen_point.astype(str) == "True"]
    floor = float(fp.floor_bits.unique()[0])
    core = grid[grid.core_band.astype(str) == "True"]
    band_lo = float(core.floor_bits.min())                 # lower edge of the boundary band (as in Fig 2A)
    types = list(dict.fromkeys(tj.type_a))
    tj = tj[tj.type_b.isin(types)]
    M = tj.pivot(index="type_a", columns="type_b", values="bottleneck_bits").reindex(index=types, columns=types)
    M = M.astype(float)
    assert np.allclose(M.values, M.values.T, equal_nan=True), "join-level matrix not symmetric"
    # single-linkage agglomeration on the bottleneck (minimax) similarities
    clusters = {i: [t] for i, t in enumerate(types)}
    nodes = []                                               # (id, children ids, level)
    nid = len(types)
    while len(clusters) > 1:
        best = None
        for a in clusters:
            for b in clusters:
                if a < b:
                    v = max(M.loc[x, y] for x in clusters[a] for y in clusters[b])
                    if best is None or v > best[0]:
                        best = (v, a, b)
        v, a, b = best
        nodes.append((nid, (a, b), v))
        clusters[nid] = clusters.pop(a) + clusters.pop(b)
        nid += 1
    members = {i: [t] for i, t in enumerate(types)}
    level = {}
    for i, (a, b), v in nodes:
        members[i] = members[a] + members[b]
        level[i] = v
    # ultrametric check: every pair's join level equals the level of the node where the two first meet
    for i, (a, b), v in nodes:
        for x in members[a]:
            for y in members[b]:
                assert abs(M.loc[x, y] - v) < 0.05, (x, y, M.loc[x, y], v)
    kids = {i: c for i, c, _ in nodes}

    def rank(t):
        f = fs.family_of(t)
        return (f.order, t)

    def order(i):                                          # rotate each node: the child holding the earlier type first
        if i not in kids:
            return [i]
        a, b = kids[i]
        oa, ob = order(a), order(b)
        if min(rank(types[k]) for k in ob) < min(rank(types[k]) for k in oa):
            oa, ob = ob, oa
        return oa + ob
    root = nodes[-1][0]
    leaves = order(root)
    ypos = {k: j for j, k in enumerate(leaves)}
    recs = []
    for i, (a, b), v in nodes:
        recs.append(dict(panel="B", feature="join", node=i, child_a=a, child_b=b, join_bits=v,
                         types_a="; ".join(members[a]), types_b="; ".join(members[b])))
    leaf_rows = [dict(panel="B", feature="leaf", node=k, type_code=types[k], type_display=display_type(types[k]).replace("\n", " "),
                      row=ypos[k]) for k in leaves]
    pairs = []
    for x in types:
        for y in types:
            if types.index(x) < types.index(y):
                pairs.append(dict(panel="B", feature="pair join level", type_a=display_type(x).replace("\n", " "),
                                  type_b=display_type(y).replace("\n", " "), join_bits=float(M.loc[x, y])))
    return dict(types=types, kids=kids, level=level, leaves=leaves, ypos=ypos, floor=floor, band_lo=band_lo,
                table=pd.DataFrame(recs + leaf_rows + pairs))


def display_type(code):
    f = fs.family_of(code)
    if code in ("generic_FN1", "generic_TTN"):
        return "generic FnIII,\n" + ("fibronectin" if code.endswith("FN1") else "titin")
    if f.key == "onca":
        return "oncA-like"
    m = re.match(r"^(45W|Tso31)_(d[12])$", code)
    return f"{m.group(1)} {m.group(2)}" if m else f.label       # registry display name ("18K type", "EG95 type")


X_LEAF = 88.0          # leaves sit beyond the end of the bit axis (a unit's own level is not a join)
X_AXIS = (24.0, 84.0)


def draw_b(ax, B):
    kids, level, ypos, types = B["kids"], B["level"], B["ypos"], B["types"]

    def y_of(i):
        if i not in kids:
            return float(ypos[i])
        return (y_of(kids[i][0]) + y_of(kids[i][1])) / 2

    def x_of(i):
        return level[i] if i in kids else X_LEAF
    for i, (a, b) in kids.items():
        x = level[i]
        ys = [y_of(a), y_of(b)]
        ax.plot([x, x], ys, color=fs.INK, linewidth=fs.LW_AXIS, solid_capstyle="butt", zorder=3)
        for c, yc in zip((a, b), ys):
            ax.plot([x, x_of(c)], [yc, yc], color=fs.INK, linewidth=fs.LW_AXIS, solid_capstyle="butt", zorder=3,
                    clip_on=False)
    root = max(kids)
    ax.plot([X_AXIS[0], level[root]], [y_of(root)] * 2, color=fs.INK, linewidth=fs.LW_AXIS, solid_capstyle="butt",
            zorder=3)
    for k in B["leaves"]:
        f = fs.family_of(types[k])
        fs.class_dots(ax, [X_LEAF], [ypos[k]], f, size=fs.MS, zorder=4, clip_on=False)
    fs.band(ax, B["band_lo"], B["floor"], None, orient="v")
    fs.ref_line(ax, B["floor"], None, orient="v")
    n = len(B["leaves"])
    ax.set_ylim(n - 0.5, -0.5)
    ax.set_xlim(X_AXIS[0], X_LEAF)
    ax.spines["bottom"].set_bounds(*X_AXIS)
    ax.set_xticks([30, 40, 50, 60, 70, 80])
    ax.set_xlabel("Single-linkage join level,\nbit score (bits)")
    ax.yaxis.tick_right()
    ax.set_yticks(range(n))
    ax.set_yticklabels([display_type(types[k]) for k in B["leaves"]])
    ax.tick_params(axis="y", length=0, pad=fs.MS + 2)
    for side in ("top", "right", "left"):
        ax.spines[side].set_visible(False)


def handles_b():
    return [Rectangle((0, 0), 1, 1, facecolor=fs.N100, edgecolor="none", linewidth=0, label="boundary band"),
            Line2D([], [], color=fs.N500, linewidth=fs.LW_AXIS, linestyle=(0, (4, 2)), label="rule floor")]


# ===================================================================================================== main
def main():
    fs.use()
    e, perplexity, seed = data_a()
    B = data_b()
    out = figio.outdir()

    fig, _ = fs.figure(fs.W2, 115, rows=0)
    sa, sb = fs.subfigures(fig, 1, 2, width_ratios=[2, 1])
    ax_a = sa.subplots()
    draw_a(ax_a, e)
    fs.legend(sa, handles_a(e), ncol=2)
    ax_b = sb.subplots()
    draw_b(ax_b, B)
    fs.legend(sb, handles_b(), ncol=1)
    fs.panel_letters([ax_a, ax_b])

    pa = e[["unit_id", "rep_unit", "tag", "source", "class_source", "class_label", "class_display",
            "prototype_named_type", "gene_id_candidate", "x", "y"]].assign(panel="A")
    pa["prototype_named_type"] = pa.prototype_named_type.map(lambda t: display_type(t) if isinstance(t, str) else t)
    counts = e.groupby("class_display").size().rename("n_units").reset_index().assign(panel="A",
                                                                                         feature="units per class")
    meta = pd.DataFrame([dict(panel="A", feature="t-SNE (module 10, 23_unit_clustering.py)",
                              tsne_perplexity=perplexity, tsne_seed=seed, n_units=len(e),
                              n_positions=int(e.groupby(["x", "y"]).ngroups)),
                         dict(panel="B", feature="rule floor", join_bits=B["floor"]),
                         dict(panel="B", feature="boundary band", band_lo_bits=B["band_lo"], band_hi_bits=B["floor"])])
    plotted = pd.concat([pa, counts, meta, B["table"]], ignore_index=True)
    fs.save(fig, FIG, data=plotted, outdir=out, colour_scale="FAMILY")
    figio.report(FIG)


if __name__ == "__main__":
    figio.main_guard(main, FIG)
