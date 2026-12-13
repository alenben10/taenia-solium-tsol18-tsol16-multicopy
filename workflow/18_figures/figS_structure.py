#!/usr/bin/env python3
"""`s_structure`: the predicted-structure test (decision rule fixed before any model existed).

A  TM-score difference (OAF minus generic FnIII references; mean of the five best TM-scores each) per unit set, every
   confident unit a point, 1.5-pt median bars, n above each group; the two thresholds of the rule (fixed before
   prediction) as dashed lines, the undecided band between them; the M. corti candidate units as open diamonds.
B  the two similarities behind A: OAF references against generic FnIII references, equal axes, dotted diagonal.
C  the model-confidence filter: mean pLDDT over the unit per set, confidence threshold, confident / all models.

Marks (A-060, A-061, S-046): every filled class 3.5 pt with a white edge (generic FnIII n300 with a 0.35-pt n700 edge,
same size); open markers (the M. corti group) at least one marker width apart; median bars behind the markers.
Reads only registry inputs (figio). Run: cd workflow/18_figures && FIG_DRAFT=1 nice -n 10 python -B figS_structure.py
"""
import sys

from pathlib import Path  # noqa: E402
HERE = Path(__file__).resolve().parent  # workflow/18_figures (CONTRIBUTING 6.1: no machine path)
sys.path.insert(0, str(HERE))
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402
from matplotlib.patches import Rectangle  # noqa: E402

import figio  # noqa: E402
import figstyle as fs  # noqa: E402

FIG_KEY = "s_structure"
FIG_ID = figio.product_id(FIG_KEY)
FIG = FIG_ID
KEY = "s_structure"
MS_CLASS = 3.5                   # one marker size for every filled class (A-061)
# panel A: data group -> (family class, sub-label, x position); classes in registry order, a gap between classes
A_GROUPS = {"OAF\nheld-out": ("oaf", "held out", 0.0),
            "OAF, own\ntype left out": ("oaf", "own type\nleft out", 1.0),
            "oncA-like": ("onca", "oncA-like", 2.35),
            "generic\ntaeniid": ("generic", "taeniid", 3.7),
            "generic\nnon-taeniid\ncestodes": ("generic", "non-taeniid\ncestodes", 4.7),
            "generic\nother\nflatworms": ("generic", "other\nflatworms", 5.7),
            "generic\nhuman,\npig": ("generic", "hosts", 6.7),
            "M. corti\ncandidates": ("undecided", None, 8.05)}
B_GROUPS = {"held-out OAF": "oaf", "oncA-like": "onca", "held-out generic FnIII": "generic",
            "M. corti candidates": "undecided"}
C_GROUPS = {"OAF": ("oaf", "OAF", 0), "oncA-like": ("onca", "oncA-like", 1), "generic\nFnIII": ("generic",
            "generic\nFnIII", 2), "M. corti\ncandidates": ("undecided", None, 3.2), "context": (None, "context\nunits", 4.4)}
C_SETS = {"oaf": ["OAF"], "onca": ["oncA_like"], "generic": ["generic_FnIII"], "undecided": ["candidate_primary"],
          None: ["context_TsM_000955400", "context_candidate_gene_units", "context_hmic_interval",
                 "context_mixed_architecture", "context_nontaeniid_rows"]}


def mcor_label():
    return r"$\mathit{Mesocestoides}$" + "\n" + r"$\mathit{corti}$ group"


def load():
    d = figio.load("structure_delta")
    cand = figio.load("structure_candidates")
    cal = figio.load("structure_calibration").set_index("name").value
    ver = figio.load("structure_verdict").set_index("question")
    pc = figio.load("structure_plddt_counts")
    t_hi, t_lo = float(cal["t_hi"]), float(cal["t_lo"])
    assert abs(t_hi - float(fs.numbers.value("r2_struct_t_hi"))) < 1e-3
    assert abs(t_lo - float(fs.numbers.value("r2_struct_t_lo"))) < 1e-3
    assert set(d[d.panel == "A"].group) == set(A_GROUPS), sorted(d[d.panel == "A"].group.unique())
    assert set(d[d.panel == "B"].group) == set(B_GROUPS)
    assert set(d[d.panel == "C"].group) == set(C_GROUPS)
    # the candidate points of A are the confident primary candidates of the verdict table, value for value
    pa = d[(d.panel == "A") & (d.group == "M. corti\ncandidates")].set_index("model_id").y
    cc = cand[(cand.set == "candidate_primary") & (cand.confident.astype(str) == "True")].set_index("model_id").Delta
    assert set(pa.index) == set(cc.index) and np.allclose(pa.sort_index(), cc.sort_index(), atol=1e-4)
    v = ver.loc["M_corti_candidates_primary"]
    assert "undecided" in str(v.verdict) and int(v.n_OAF_like) == 0 and int(v.n_generic_like) == 0
    assert int(v.n_confident) == len(pa)
    # every candidate lies inside the decision band (what the figure shows; the verdict is the rule's)
    assert ((pa > t_lo) & (pa < t_hi)).all()
    return d, cand, t_hi, t_lo, pc, ver


# ============================================================================================== strips
def marker_width_data(ax, size_pt):
    """width of a marker of `size_pt` points in data units of the x axis (after a layout pass)"""
    fig = ax.get_figure(root=True)
    fig.draw_without_rendering()
    x0, x1 = ax.get_xlim()
    w_pt = ax.get_window_extent().width / fig.dpi * 72
    return size_pt * (x1 - x0) / w_pt


def class_strip(ax, pos, values, fam, *, jitter=0.18, median_width=0.55, show_n=True):
    """every point of a group (n < 50; from 50 the module's open box), median bar BEHIND the markers; filled classes
    3.5 pt (white edge; generic FnIII n300 with n700 edge), open markers at least one marker width apart"""
    v = np.asarray(values, float)
    v = v[~np.isnan(v)]
    if fam is None:
        kw = dict(marker="o", markersize=fs.shape_size("o", MS_CLASS), markerfacecolor=fs.N500,
                  markeredgecolor=fs.WHITE, markeredgewidth=0.5, linestyle="none")
    else:
        cls = fs.family_of(fam)
        kw = cls.marker_kw(MS_CLASS if cls.filled else fs.MS_OPEN)
        if not cls.filled:                      # open markers: at least one marker width apart (A-060, S-046)
            need = (len(v) - 1) * marker_width_data(ax, kw["markersize"] + kw["markeredgewidth"] + 0.4) / 2
            jitter = max(jitter, need)
    w = median_width / 2
    if len(v) >= 50:
        # n >= 50 (STYLE_AMENDMENTS 43): open 0.5-pt box (quartiles, whiskers to 1.5 IQR), outliers as points of
        # the class at the one marker size of the figure
        q1, q3 = np.percentile(v, [25, 75])
        iqr = q3 - q1
        lo_w, hi_w = v[v >= q1 - 1.5 * iqr].min(), v[v <= q3 + 1.5 * iqr].max()
        ax.add_patch(Rectangle((pos - w, q1), 2 * w, q3 - q1, facecolor="none", edgecolor=fs.INK,
                               linewidth=fs.LW_AXIS, zorder=3))
        ax.plot([pos, pos], [lo_w, q1], color=fs.INK, linewidth=fs.LW_AXIS, zorder=3)
        ax.plot([pos, pos], [q3, hi_w], color=fs.INK, linewidth=fs.LW_AXIS, zorder=3)
        pts = v[(v < lo_w) | (v > hi_w)]
        off = pos + (np.linspace(-jitter, jitter, len(pts)) if len(pts) > 1 else np.zeros(len(pts)))
        if len(pts):
            ax.plot(off, pts, zorder=3.2, **kw)
    else:
        order = np.argsort(np.argsort(v, kind="stable"), kind="stable")
        k = len(v)
        off = pos + ((order - (k - 1) / 2) / max(k - 1, 1) * 2 * jitter if k > 1 else np.zeros(1))
        ax.plot(off, v, zorder=3, **kw)
    m = float(np.median(v))
    ax.plot([pos - w, pos + w], [m, m], color=fs.INK, linewidth=fs.LW_EMPH, solid_capstyle="butt",
            zorder=3.1 if len(v) >= 50 else 2.5)
    if show_n:
        fs.declare_number(len(v), source="number of points of a group")
        ax.text(pos, 2, fs.n_label(len(v)), transform=fs.geometry.y_points_from_axes(ax, 1.0), ha="center",
                va="bottom")


# ============================================================================================== panel A
def draw_a(ax, d, t_hi, t_lo):
    fs.band(ax, t_lo, t_hi, "undecided", label_loc="lower left")
    fs.ref_line(ax, t_hi, "upper\nthreshold")
    fs.ref_line(ax, t_lo, "lower\nthreshold")
    a = d[d.panel == "A"]
    ax.set_xlim(-0.6, 8.75)
    for g, (fam, _lab, x) in A_GROUPS.items():
        v = a[a.group == g].y.to_numpy(float)
        class_strip(ax, x, v, fam, jitter=0.18, median_width=0.55)
    pos = [x for _f, _l, x in A_GROUPS.values()]
    labs = [lab if lab is not None else mcor_label() for _f, lab, _x in A_GROUPS.values()]
    ax.set_xticks(pos)
    ax.set_xticklabels(labs)
    for t in ax.get_xticklabels():
        t.set_linespacing(1.05)
    ax.tick_params(axis="x", length=0)
    ax.set_xlim(-0.6, 8.75)
    ax.set_ylim(-0.28, 0.2)
    ax.set_yticks([-0.2, -0.1, 0, 0.1, 0.2])
    ax.set_ylabel("TM-score difference,\nOAF − generic references")
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)
    # class headings under the sub-labels of the two classes with several unit sets
    tr = fs.geometry.y_points_from_axes(ax, 0.0)
    for name, xs in (("OAF", (0.0, 1.0)), ("generic FnIII, held out", (3.7, 6.7))):
        y = -27
        ax.plot([xs[0] - 0.3, xs[1] + 0.3], [y, y], transform=tr, color=fs.INK, linewidth=fs.LW_HAIR,
                clip_on=False, solid_capstyle="butt")
        ax.text((xs[0] + xs[1]) / 2, y - 2, name, transform=tr, ha="center", va="top")


# ============================================================================================== panel B
def draw_b(ax, d):
    b = d[d.panel == "B"]
    lo, hi = 0.5, 0.9
    ax.plot([lo, hi], [lo, hi], color=fs.N500, linewidth=fs.LW_AXIS, linestyle=(0, (1, 1.5)), zorder=1)
    for g, fam in B_GROUPS.items():
        p = b[b.group == g]
        size = fs.MS_OPEN if fam == "undecided" else MS_CLASS
        fs.class_dots(ax, p.x, p.y, fam, size=size, zorder=5 if fam == "undecided" else 3)
    ax.set_xlim(lo, hi)
    ax.set_ylim(lo, hi)
    ax.set_aspect("equal")
    t = [0.5, 0.6, 0.7, 0.8, 0.9]
    ax.set_xticks(t)
    ax.set_yticks(t)
    ax.set_xlabel("Similarity to generic FnIII\nreferences (TM-score)")
    ax.set_ylabel("Similarity to OAF\nreferences (TM-score)")
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)


# ============================================================================================== panel C
def data_c(d, pc):
    c = d[d.panel == "C"]
    rows = []
    for g, (fam, _lab, _x) in C_GROUPS.items():
        sets = C_SETS[fam]
        sub = pc[pc.set.isin(sets)]
        n, k = int(sub.n.sum()), int(sub.n_confident.sum())
        v = c[c.group == g].y.to_numpy(float)
        assert len(v) == n and int((v >= THRESH_PLDDT).sum()) == k, (g, len(v), n, k)
        rows.append(dict(panel="C", group=g.replace("\n", " "), n_models=n, n_confident=k,
                         confident_of_all=f"{k}/{n}"))
    return pd.DataFrame(rows)


THRESH_PLDDT = 70


def draw_c(ax, d, cc):
    c = d[d.panel == "C"]
    fs.declare_number(THRESH_PLDDT, source="confidence threshold of the structure decision rule "
                                           "(workflow/15_structure/DECISION_RULE.md: mean pLDDT over the unit >= 70)")
    fs.ref_line(ax, THRESH_PLDDT, "confidence\nthreshold")
    ax.set_xlim(-0.6, 5.0)
    for g, (fam, _lab, x) in C_GROUPS.items():
        v = c[c.group == g].y.to_numpy(float)
        class_strip(ax, x, v, fam, jitter=0.2, show_n=False, median_width=0.55)
        r = cc[cc.group == g.replace("\n", " ")].iloc[0]
        ax.text(x, 2, r.confident_of_all, transform=fs.geometry.y_points_from_axes(ax, 1.0), ha="center",
                va="bottom")
    # what the k/n row counts, on the figure (QA editor pass: it was in the legend only)
    ax.text(0.5, 13, "confident models of all models", transform=fs.geometry.y_points_from_axes(ax, 1.0, x_data=False),
            ha="center", va="bottom", color=fs.N700)
    ax.set_xticks([x for _f, _l, x in C_GROUPS.values()])
    ax.set_xticklabels([lab if lab is not None else mcor_label() for _f, lab, _x in C_GROUPS.values()])
    for t in ax.get_xticklabels():
        t.set_linespacing(1.05)
    ax.tick_params(axis="x", length=0)
    ax.set_xlim(-0.6, 5.0)
    ax.set_ylim(0, 100)
    ax.set_yticks([0, 25, 50, 75, 100])
    ax.set_ylabel("Mean pLDDT over the unit")
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)


def handles():
    fs.declare_number(50, source="group size from which a group is drawn as a box (STYLE_AMENDMENTS 43)")
    fs.declare_number(1.5, source="whisker length of the box in inter-quartile ranges (Tukey)")
    return [Line2D([], [], label="OAF", **fs.FAMILY["oaf"].marker_kw(MS_CLASS)),
            Line2D([], [], label=fs.FAMILY["onca"].long, **fs.FAMILY["onca"].marker_kw(MS_CLASS)),
            Line2D([], [], label=fs.FAMILY["generic"].label, **fs.FAMILY["generic"].marker_kw(MS_CLASS)),
            Line2D([], [], label=f"{fs.species('mcor')} group, undecided", **fs.FAMILY["undecided"].marker_kw()),
            Rectangle((0, 0), 1, 1, facecolor="none", edgecolor=fs.INK, linewidth=fs.LW_AXIS,
                      label="box (n ≥ 50): quartiles, whiskers to 1.5 × IQR"),
            Line2D([], [], color=fs.INK, linewidth=fs.LW_EMPH, label="median"),
            Line2D([], [], color=fs.N500, linewidth=fs.LW_AXIS, linestyle=(0, (4, 2)),
                   label="threshold fixed before prediction"),
            Rectangle((0, 0), 1, 1, facecolor=fs.N100, edgecolor="none", linewidth=0, label="undecided band"),
            Line2D([], [], color=fs.N500, linewidth=fs.LW_AXIS, linestyle=(0, (1, 1.5)), label="equal similarity")]


# ===================================================================================================== main
def main():
    fs.use()
    d, cand, t_hi, t_lo, pc, ver = load()
    cc = data_c(d, pc)
    out = figio.outdir()

    fig, _ = fs.figure(fs.W2, 140, rows=0)
    top, mid, key = fs.subfigures(fig, 3, 1, height_ratios=[67, 60, 13])
    ax_a = top.subplots()
    draw_a(ax_a, d, t_hi, t_lo)
    sb, sc = fs.subfigures(mid, 1, 2, width_ratios=[1, 1.6])
    ax_b = sb.subplots()
    draw_b(ax_b, d)
    ax_c = sc.subplots()
    draw_c(ax_c, d, cc)
    fs.legend(key, handles(), ncol=3, where="lower center")
    fs.panel_letters([ax_a, ax_b, ax_c])

    p = d.copy()
    p["class"] = None
    p.loc[p.panel == "A", "class"] = [fs.FAMILY[A_GROUPS[g][0]].label for g in p[p.panel == "A"].group]
    p.loc[p.panel == "B", "class"] = [fs.FAMILY[B_GROUPS[g]].label for g in p[p.panel == "B"].group]
    p["group"] = p.group.str.replace("\n", " ", regex=False).str.replace("M. corti", "Mesocestoides corti",
                                                                           regex=False)
    p = p.rename(columns={"x": "x_S_GEN", "y": "y_value"})
    p["quantity"] = p.panel.map({"A": "Delta = S_OAF - S_GEN (TM-score)", "A_margin": "not plotted (no confident model)",
                                 "B": "S_OAF (y) against S_GEN (x), TM-score", "C": "mean pLDDT over the unit"})
    thr = pd.DataFrame([dict(panel="A", feature="upper threshold t_hi", y_value=t_hi),
                        dict(panel="A", feature="lower threshold t_lo", y_value=t_lo),
                        dict(panel="C", feature="confidence threshold (pLDDT)", y_value=THRESH_PLDDT)])
    v = ver.reset_index()[["question", "n_units", "n_confident", "n_OAF_like", "n_generic_like", "n_undecided",
                           "verdict"]].assign(panel="verdict (not drawn)")
    plotted = pd.concat([p, thr, cc, v], ignore_index=True)
    plotted["group"] = plotted.group.str.replace("M. corti", "Mesocestoides corti", regex=False)
    fs.save(fig, FIG, data=plotted, outdir=out, colour_scale="FAMILY")
    figio.report(FIG)


if __name__ == "__main__":
    figio.main_guard(main, FIG)
