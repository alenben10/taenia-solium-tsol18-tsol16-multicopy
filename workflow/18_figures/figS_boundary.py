#!/usr/bin/env python3
"""`s_boundary`: the family's edge is a band between join levels, not a cliff.

A  units in the single-linkage component that holds the 16 prototype units of the named OAF types against the
   threshold (bits): taeniid and non-taeniid units, with all units and without the one bridging unit, at every join
   level from ONE table (the join level of every distinct unit sequence to the prototypes; 20-55 bits, where the
   prototypes form one component); the oncA-like FnIII group on its 5-bit grid (module-10 threshold series). Boundary
   band 28-32 bits, rule floor, the three join levels of the first outside units as numbered ticks.
B  join level of the first outside unit after successive removal of the unit through which it joins.
C  join levels between the named types (single linkage; 16K drawn at the top), with band and rule floor.

Reads only registry inputs (figio). Run: cd workflow/18_figures && FIG_DRAFT=1 nice -n 10 python -B figS_boundary.py
"""
import sys

from pathlib import Path  # noqa: E402
HERE = Path(__file__).resolve().parent  # workflow/18_figures (CONTRIBUTING 6.1: no machine path)
sys.path.insert(0, str(HERE))
import re  # noqa: E402

import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from matplotlib.legend_handler import HandlerBase  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402
from matplotlib.patches import Rectangle  # noqa: E402
from matplotlib.text import Text  # noqa: E402
from matplotlib.ticker import FixedLocator, NullLocator  # noqa: E402

import figio  # noqa: E402
import figstyle as fs  # noqa: E402
from figstyle import marks as FM  # noqa: E402
from figstyle import semantics as S  # noqa: E402

FIG_KEY = "s_boundary"
FIG_ID = figio.product_id(FIG_KEY)
FIG = FIG_ID
KEY = "s_boundary"
MM_PT = 72 / 25.4
TAENIID = ["tsol_wbps", "tsol_gb", "tsag", "tasi", "tmul", "htae", "emul", "egra"]   # module-10 taeniid gene sets
X_MIN, X_MAX = 20.0, 55.0          # the minimax table is exact from 20 bits (graph edges >= 20 bits) up to the level
#                                    at which the 16 prototypes form one component (checked below)
NONTAENIID_DASH = (0, (5, 2))
NAMED = ("18K", "16K", "45W_d1", "45W_d2", "Tso31_d1", "Tso31_d2", "EG95", "oncB")


# ============================================================================================== panel A data
def data_a():
    nm = figio.load("boundary_node_minimax")
    units = figio.load("fn3_unit_clusters", usecols=["unit_id", "rep_unit", "tag", "named_type"])
    e = figio.load("unit_linkage_components")
    bl = figio.load("boundary_linkage")
    lo = figio.load("boundary_leave_one_out").set_index("analysis")
    grid = figio.load("boundary_grid")
    u = units.merge(nm, on="rep_unit", how="left", validate="many_to_one")
    assert u.rep_unit.isin(nm.rep_unit).all()
    u["taeniid"] = u.tag.isin(TAENIID)
    u["reference"] = u.tag.str.startswith("ref_")
    # exact range: the 16 prototypes are one single-linkage component up to this level
    allp = bl[(bl.method == "single_linkage")].all_16_prototypes_in_one_cluster_at_bits.astype(float)
    x_top = float(allp.iloc[0])
    assert x_top >= X_MAX, x_top
    rows = []
    levels = {"all units": "minimax_from_prototypes_bits", "without the bridging unit": "minimax_without_htae_bridge_bits"}
    for variant, col in levels.items():
        v = u[col].to_numpy(float)
        steps = np.unique(np.concatenate([[X_MIN], v[(v >= X_MIN) & (v <= X_MAX)], [X_MAX]]))
        for t in steps:
            inside = v >= t - 1e-9
            rows.append(dict(panel="A", source="join level of every unit to the prototypes", variant=variant,
                             group="OAF", threshold_bits=float(t),
                             taeniid_units=int((inside & u.taeniid).sum()),
                             nontaeniid_units=int((inside & ~u.taeniid & ~u.reference).sum())))
    a = pd.DataFrame(rows).sort_values(["variant", "threshold_bits"]).reset_index(drop=True)
    # a threshold t holds every unit whose join level is >= t: the count on (step k-1, step k] is that of step k
    # ONE table at the module's grid points: the threshold series of module 10 is reproduced exactly
    eo = e[e.group == "OAF types"]
    for r in eo[(eo.threshold_bits >= X_MIN) & (eo.threshold_bits <= X_MAX)].itertuples():
        t = float(r.threshold_bits)
        m = a[(a.variant == "all units") & (a.threshold_bits >= t - 1e-9)].iloc[0]
        assert (m.taeniid_units, m.nontaeniid_units) == (int(r.n_taeniid_units), int(r.n_nontaeniid_units)), (t, m)
    # the dense points named by the review, read off the same table
    dense = []
    for t in (28, 29, 29.6, 29.8, 30, 31, 31.8, 32):
        for variant in levels:
            m = a[(a.variant == variant) & (a.threshold_bits >= t - 1e-9)].iloc[0]
            dense.append(dict(panel="A", feature="grid point read off the join-level table", variant=variant,
                              threshold_bits=float(t), taeniid_units=int(m.taeniid_units),
                              nontaeniid_units=int(m.nontaeniid_units)))
    dense = pd.DataFrame(dense)
    # oncA-like FnIII group: module-10 threshold series (5-bit grid)
    on = e[(e.group == "oncA") & (e.threshold_bits >= X_MIN) & (e.threshold_bits <= X_MAX)]
    onca = pd.DataFrame([dict(panel="A", source="threshold series of the unit clustering (5-bit grid)", variant="grid",
                              group="oncA-like FnIII group", threshold_bits=float(r.threshold_bits),
                              taeniid_units=int(r.n_taeniid_units), nontaeniid_units=int(r.n_nontaeniid_units))
                         for r in on.itertuples()])
    # join levels of the first outside units (rug) and the rule
    marks = dict(first_outside=float(fs.numbers.value("r2_L_OAF_all_units")),
                 mcorti=float(fs.numbers.value("r2_L_mcorti_without_bridge")),
                 noncestode=float(fs.numbers.value("r2_L_noncestode_without_bridge")))
    assert marks["first_outside"] == float(lo.loc["baseline_all_units", "L_noncestode_bits"])
    assert marks["mcorti"] == float(lo.loc["successive_removal_step1", "L_nontaeniid_cestode_bits"])
    assert marks["noncestode"] == float(lo.loc["successive_removal_step1", "L_noncestode_bits"])
    # the drawn lines end where the join levels say: non-taeniid units leave the component above those levels
    nt = u[~u.taeniid & ~u.reference]
    assert float(nt.minimax_from_prototypes_bits.max()) == marks["first_outside"]
    assert float(nt.minimax_without_htae_bridge_bits.max()) == max(marks["mcorti"], marks["noncestode"])
    fp = grid[grid.frozen_point.astype(str) == "True"]
    floor, margin = float(fp.floor_bits.unique()[0]), float(fp.margin_bits.unique()[0])
    core = grid[grid.core_band.astype(str) == "True"]
    band_lo = float(core.floor_bits.min())
    return a, dense, onca, marks, floor, margin, band_lo, x_top


RUG = [("noncestode", "first non-cestode unit, bridging unit removed"),
       ("mcorti", r"first $\mathit{Mesocestoides\ corti}$ unit, bridging unit removed"),
       ("first_outside", "first outside unit, through one bridging unit")]


def draw_a(ax, a, onca, marks, floor, band_lo):
    ax.set_yscale("log")
    ax.set_xlim(X_MIN - 0.4, X_MAX + 0.4)
    ax.set_ylim(1, 6000)
    yt = [1, 10, 100, 1000]
    z = fs.zero_position(ax, axis="y", ticks=yt)

    def zy(v):
        v = np.asarray(v, float)
        return np.where(v == 0, z, v)
    fs.band(ax, band_lo, floor, None, orient="v")
    fs.ref_line(ax, floor, None, orient="v")
    # oncA-like (grid points, thin lines between them)
    c = fs.FAMILY["onca"].colour
    ax.plot(onca.threshold_bits, zy(onca.taeniid_units), color=c, linewidth=fs.LW_CTX, zorder=2.5)
    ax.plot(onca.threshold_bits, zy(onca.nontaeniid_units), color=c, linewidth=fs.LW_CTX, linestyle=NONTAENIID_DASH,
            zorder=2.5)
    fs.dots(ax, onca.threshold_bits, zy(onca.taeniid_units), colour=c, size=fs.MS_DENSE, zorder=4)
    fs.dots(ax, onca.threshold_bits, zy(onca.nontaeniid_units), colour=c, filled=False, size=fs.MS_DENSE, zorder=4)
    # OAF: step lines at every join level (exact)
    for variant, col, lw, z_ in (("without the bridging unit", fs.INK, fs.LW_CTX, 3.2), ("all units", fs.BLUE,
                                                                                         fs.LW_DATA, 3.4)):
        d = a[a.variant == variant].sort_values("threshold_bits")
        ax.step(d.threshold_bits, zy(d.taeniid_units), where="pre", color=col, linewidth=lw, zorder=z_)
        ax.step(d.threshold_bits, zy(d.nontaeniid_units), where="pre", color=col, linewidth=lw,
                linestyle=NONTAENIID_DASH, zorder=z_)
    ax.xaxis.set_major_locator(FixedLocator([20, 25, band_lo, floor, 35, 40, 45, 50, 55]))
    ax.xaxis.set_minor_locator(NullLocator())
    ax.set_xticklabels([fs.num(v) for v in (20, 25, band_lo, floor, 35, 40, 45, 50, 55)])
    ax.set_xlabel("Single-linkage threshold, bit score (bits)")
    ax.set_ylabel("Units in the component\nholding the prototypes")
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)
    # rule floor: one label inside the axes, at the top right of its line
    tr = fs.geometry.y_points_from_axes(ax, 1.0)
    ax.annotate(fs.ref_label("rule_floor"), (floor, 1.0), xycoords=("data", "axes fraction"), xytext=(3, -3),
                textcoords="offset points", ha="left", va="top", color=fs.N700)
    # numbered ticks of the three join levels above the axes (numbers spread, short leaders)
    spread = {"noncestode": -0.55, "mcorti": 0.45, "first_outside": 0.0}
    for i, (k, _lab) in enumerate(RUG, start=1):
        x = marks[k]
        ax.plot([x, x], [0.5, 3.5], transform=tr, color=fs.INK, linewidth=fs.LW_AXIS, clip_on=False,
                solid_capstyle="butt")
        xn = x + spread[k]
        if abs(spread[k]) > 1e-9:
            ax.plot([x, xn], [3.5, 5.5], transform=tr, color=fs.N500, linewidth=fs.LW_HAIR, clip_on=False)
        fs.declare_number(i, source="number of a join level in the key of panel A")
        ax.text(xn, 6.0, str(i), transform=tr, ha="center", va="bottom")
    return z


class NumberHandle:
    def __init__(self, n, label):
        self.n, self._label = n, label

    def get_label(self):
        return self._label


class _HandlerNumber(HandlerBase):
    def create_artists(self, legend, orig, x0, y0, w, h, fs_, trans):
        return [Text(x0 + w / 2, y0 + h / 2, str(orig.n), ha="center", va="center", transform=trans)]


FM.HANDLER_MAP.setdefault(NumberHandle, _HandlerNumber())


def handles_a(marks, band_lo, floor):
    """factorised key: line style = taeniid / non-taeniid units; colour = which set of units; numbered join levels"""
    c = fs.FAMILY["onca"].colour
    hs = [Line2D([], [], color=fs.N500, linewidth=fs.LW_DATA, label="taeniid units"),
          Line2D([], [], color=fs.N500, linewidth=fs.LW_DATA, linestyle=NONTAENIID_DASH, label="non-taeniid units"),
          Line2D([], [], color=fs.BLUE, linewidth=fs.LW_DATA, label="component of the OAF prototypes"),
          Line2D([], [], color=fs.INK, linewidth=fs.LW_CTX, label="the same, without the bridging unit"),
          Line2D([], [], color=c, linewidth=fs.LW_CTX, marker="o", markersize=fs.shape_size("o", fs.MS_DENSE),
                 markerfacecolor=c, markeredgecolor=fs.WHITE, markeredgewidth=0.5,
                 label="oncA-like FnIII group, taeniid units (5-bit grid)"),
          # the non-taeniid oncA-like points are drawn open (draw_a): the key shows that mark too (QA editor pass)
          Line2D([], [], color=c, linewidth=fs.LW_CTX, linestyle=NONTAENIID_DASH, marker="o",
                 markersize=fs.shape_size("o", fs.MS_DENSE, filled=False), markerfacecolor=fs.WHITE,
                 markeredgecolor=c, markeredgewidth=0.75, label="the same, non-taeniid units"),
          Rectangle((0, 0), 1, 1, facecolor=fs.N100, edgecolor="none", linewidth=0,
                    label=f"boundary band, {fs.rng_text(band_lo, floor)} bits")]
    for i, (k, lab) in enumerate(RUG, start=1):
        hs.append(NumberHandle(i, f"{fs.num(marks[k], 1)} bits: {lab}"))
    return hs


# ============================================================================================== panel B data
def data_b():
    lo = figio.load("boundary_leave_one_out")
    s = lo[lo.analysis.str.match(r"^successive_removal_step\d+$")].copy()
    s["step"] = s.analysis.str.extract(r"(\d+)$")[0].astype(int)
    s = s.sort_values("step")
    s["noncestode_species"] = [S.species_entry(u.split("|")[0]).full for u in s.first_noncestode_unit]
    s["nontaeniid_cestode_species"] = [S.species_entry(u.split("|")[0]).full for u in s.first_nontaeniid_cestode_unit]
    return s


def draw_b(ax, s, floor, band_lo):
    fs.band(ax, band_lo, floor, None)
    fs.ref_line(ax, floor, None)
    dx = 0.13
    x = s.step.to_numpy(float)
    fs.class_dots(ax, x - dx, s.L_noncestode_bits.to_numpy(float), "generic", size=fs.MS_OPEN, zorder=4)
    for r in s.itertuples():
        y = float(r.L_nontaeniid_cestode_bits)
        if S.species_entry(r.nontaeniid_cestode_species).key == "mcor":
            fs.class_dots(ax, [r.step + dx], [y], "undecided", zorder=4)
        else:
            fs.dots(ax, [r.step + dx], [y], colour=fs.INK, marker="^", zorder=4)
    ax.set_xlim(-0.5, float(s.step.max()) + 0.5)
    ax.set_ylim(27.4, 32.4)
    ax.set_xticks(list(range(int(s.step.max()) + 1)))
    ax.set_yticks([28, 29, 30, 31, 32])
    ax.set_xlabel("Bridging units removed\n(successive steps)")
    ax.set_ylabel("Join level of the first\noutside unit (bits)")
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)


def handles_b(floor, margin, band_lo):
    return [Line2D([], [], label="first non-cestode unit", **fs.FAMILY["generic"].marker_kw(fs.MS_OPEN)),
            Line2D([], [], linestyle="none", marker="^", markersize=fs.shape_size("^", fs.MS), markerfacecolor=fs.INK,
                   markeredgecolor=fs.WHITE, markeredgewidth=0.5, label=fs.species("hmic") + " unit"),
            Line2D([], [], label=fs.species("mcor") + " unit\n(undecided group)", **fs.FAMILY["undecided"].marker_kw()),
            Rectangle((0, 0), 1, 1, facecolor=fs.N100, edgecolor="none", linewidth=0,
                      label=f"boundary band, {fs.rng_text(band_lo, floor)} bits"),
            Line2D([], [], color=fs.N500, linewidth=fs.LW_AXIS, linestyle=FM.DASH_REF,
                   label=f"rule used in this study:\nfloor {fs.num(floor)} bits, margin {fs.num(margin)} bits")]


# ============================================================================================== panel C data
def display_type(code):
    f = fs.family_of(code)
    if code in ("generic_FN1", "generic_TTN"):
        return "generic FnIII, " + ("fibronectin" if code.endswith("FN1") else "titin")
    if f.key == "onca":
        return f.short
    m = re.match(r"^(45W|Tso31)_(d[12])$", code)
    return f"{m.group(1)} {m.group(2)}" if m else f.label


def data_c():
    tj = figio.load("type_join_levels")
    types = list(dict.fromkeys(tj.type_a))
    tj = tj[tj.type_b.isin(types)]
    M = tj.pivot(index="type_a", columns="type_b", values="bottleneck_bits").reindex(index=types, columns=types)
    M = M.astype(float)
    assert np.allclose(M.values, M.values.T, equal_nan=True), "join-level matrix not symmetric"
    clusters = {i: [t] for i, t in enumerate(types)}
    nodes = []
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
    for i, (a, b), v in nodes:      # single-linkage join levels are ultrametric: checked, not assumed
        for x in members[a]:
            for y in members[b]:
                assert abs(M.loc[x, y] - v) < 0.05, (x, y, M.loc[x, y], v)
    kids = {i: c for i, c, _ in nodes}
    # leaf order: registry type order, except that the 16K branch is rotated to the top of the named cluster
    # (16K joins the whole named cluster at one level, so the rotation changes no join; A-054)

    def rank(t):
        f = fs.family_of(t)
        return (-1 if f.key == "16k" else f.order, t)

    def order(i):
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
    recs = [dict(panel="C", feature="join", node=i, join_bits=v, types_a="; ".join(display_type(t) for t in members[a]),
                 types_b="; ".join(display_type(t) for t in members[b])) for i, (a, b), v in nodes]
    recs += [dict(panel="C", feature="leaf", node=k, type_display=display_type(types[k]), row=ypos[k]) for k in leaves]
    for x in types:
        for y in types:
            if types.index(x) < types.index(y):
                recs.append(dict(panel="C", feature="pair join level", type_a=display_type(x),
                                 type_b=display_type(y), join_bits=float(M.loc[x, y])))
    return dict(types=types, kids=kids, level=level, leaves=leaves, ypos=ypos, table=pd.DataFrame(recs))


X_LEAF_PAD = 3.0
C_AXIS = (24.0, 84.0)


def draw_c(ax, B, floor, band_lo):
    kids, level, ypos, types = B["kids"], B["level"], B["ypos"], B["types"]
    x_leaf = C_AXIS[1] + X_LEAF_PAD

    def y_of(i):
        if i not in kids:
            return float(ypos[i])
        return (y_of(kids[i][0]) + y_of(kids[i][1])) / 2

    def x_of(i):
        return level[i] if i in kids else x_leaf
    for i, (a, b) in kids.items():
        x = level[i]
        ys = [y_of(a), y_of(b)]
        ax.plot([x, x], ys, color=fs.INK, linewidth=fs.LW_AXIS, solid_capstyle="butt", zorder=3)
        for c, yc in zip((a, b), ys):
            ax.plot([x, x_of(c)], [yc, yc], color=fs.INK, linewidth=fs.LW_AXIS, solid_capstyle="butt", zorder=3,
                    clip_on=False)
    root = max(kids)
    # the root stub starts at the axis start (clipped there, A-054)
    ax.plot([C_AXIS[0], level[root]], [y_of(root)] * 2, color=fs.INK, linewidth=fs.LW_AXIS, solid_capstyle="butt",
            zorder=3)
    for k in B["leaves"]:
        fs.class_dots(ax, [x_leaf], [ypos[k]], fs.family_of(types[k]), size=fs.MS, zorder=4, clip_on=False)
    fs.band(ax, band_lo, floor, None, orient="v")
    fs.ref_line(ax, floor, None, orient="v")
    n = len(B["leaves"])
    ax.set_ylim(n - 0.5, -0.5)
    ax.set_xlim(C_AXIS[0], x_leaf)
    ax.spines["bottom"].set_bounds(*C_AXIS)
    ax.set_xticks([30, 40, 50, 60, 70, 80])
    ax.set_xlabel("Single-linkage join level, bit score (bits)")
    ax.yaxis.tick_right()
    ax.set_yticks(range(n))
    ax.set_yticklabels([display_type(types[k]) for k in B["leaves"]])
    ax.tick_params(axis="y", length=0, pad=fs.MS + 2)
    for side in ("top", "right", "left"):
        ax.spines[side].set_visible(False)
    # the disclaimer in the panel (S-045), under the tree at its left, clear of every branch
    ax.annotate("join levels under single linkage, not a phylogeny", (C_AXIS[0], 1.0),
                xycoords=("data", "axes fraction"), xytext=(2, 6), textcoords="offset points", ha="left",
                va="bottom", color=fs.N700)


def handles_c(band_lo, floor):
    return [Rectangle((0, 0), 1, 1, facecolor=fs.N100, edgecolor="none", linewidth=0,
                      label=f"boundary band, {fs.rng_text(band_lo, floor)} bits"),
            Line2D([], [], color=fs.N500, linewidth=fs.LW_AXIS, linestyle=FM.DASH_REF, label=fs.ref_label("rule_floor"))]


# ===================================================================================================== main
def main():
    fs.use()
    a, dense, onca, marks, floor, margin, band_lo, x_top = data_a()
    s = data_b()
    C = data_c()
    out = figio.outdir()

    fig, _ = fs.figure(fs.W2, 170, rows=0)
    top, bot = fs.subfigures(fig, 2, 1, height_ratios=[88, 82])
    ax_a = top.subplots()
    draw_a(ax_a, a, onca, marks, floor, band_lo)
    fs.legend(top, handles_a(marks, band_lo, floor), where="lower center", ncol=2)
    sb, sc = fs.subfigures(bot, 1, 2, width_ratios=[62, 108])
    ax_b = sb.subplots()
    draw_b(ax_b, s, floor, band_lo)
    fs.legend(sb, handles_b(floor, margin, band_lo), where="lower center", ncol=1)
    ax_c = sc.subplots()
    draw_c(ax_c, C, floor, band_lo)
    fs.legend(sc, handles_c(band_lo, floor), where="lower center", ncol=2)
    fs.panel_letters([ax_a, ax_b, ax_c])
    for nm, ax in (("A", ax_a), ("B", ax_b), ("C", ax_c)):
        w, h = fs.axes_size_mm(ax)
        print(f"axes {nm}: {w:.1f} x {h:.1f} mm", file=sys.stderr)

    pb = s[["step", "removed_units", "L_noncestode_bits", "L_nontaeniid_cestode_bits", "first_outside_kind",
            "noncestode_species", "nontaeniid_cestode_species"]].assign(panel="B")
    pm = pd.DataFrame([dict(panel="A", feature=f"join level {i}: {lab}", join_bits=marks[k])
                       for i, (k, lab) in enumerate(RUG, start=1)]
                      + [dict(panel="A,B,C", feature="rule used in this study", floor_bits=floor, margin_bits=margin),
                         dict(panel="A,B,C", feature="boundary band", band_lo_bits=band_lo, band_hi_bits=floor),
                         dict(panel="A", feature="prototypes in one component up to", join_bits=x_top)])
    plotted = pd.concat([a, dense, onca, pm, pb, C["table"]], ignore_index=True)
    fs.save(fig, FIG, data=plotted, outdir=out, colour_scale="FAMILY")
    figio.report(FIG)


if __name__ == "__main__":
    figio.main_guard(main, FIG)
