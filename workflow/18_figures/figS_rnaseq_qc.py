#!/usr/bin/env python3
"""(s_rnaseq_qc): RNA-seq quality control of the T. solium RNA-seq runs (data logic of the retired
figS16_rnaseq_qc.py; A-088: labels at least 6 pt from their cluster; A-089: lower triangle of the correlation matrix,
colour bar in the freed corner).

A-C  principal components of log2(TPM + 1) of the 2,000 most variable genes (module 06): A all runs of the four studies,
     B the runs of the activation study, C the runs of the cyst-type study (small multiples per study; the style has no
     study hues). Marker = STAGE registry level (egg ink circle; metacestode grey square). Points of one stage group (one
     study in A) that lie together are labelled once at the group; a group split into two places is labelled at each.
     Axis titles carry the share of variance of each component (rnaseq_pca_variance).
D    Spearman correlation between runs, lower triangle (each pair once, the diagonal included) as a vector heat map on
     seq_blue from 0 to 1; rows and columns in the canonical stage order (consistency_rules section 5; within a stage
     group by taurocholate condition and replicate); stage groups as brackets with n; white gaps between studies; the
     colour bar in the empty upper-right corner.

Inputs (figio): rnaseq_pca, rnaseq_pca_variance, rnaseq_correlation, rnaseq_samples.
"""
from __future__ import annotations

import os
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

import figio  # noqa: E402
import figstyle as fs  # noqa: E402
from figstyle import geometry as G  # noqa: E402
from figstyle import semantics as S  # noqa: E402

FIG_KEY = "s_rnaseq_qc"
FIG_ID = figio.product_id(FIG_KEY)
FIG = FIG_ID
HEIGHT_MM = 190
INK, N700, N500, N300, N200, WHITE = fs.INK, fs.N700, fs.N500, fs.N300, fs.N200, fs.WHITE
SCOPE_ALL = "all_runs_top2000var_log2TPM"
TA_WORDS = {"TA+": "with taurocholate", "TA-": "without taurocholate"}
CLUSTER_FRAC = 0.18
PENDING: list = []          # points of one group closer than this share of the larger axis span are one place


def stage_short(stage_group: str) -> str:
    """registry stage label without the leading 'cysticercus, ' (every run of the within-study panel B is a
    cysticercus; the panel heading says which study)"""
    return S.stage_label(stage_group, "tsol").replace("cysticercus, ", "")


def wrap(label: str) -> str:
    """two lines at the first comma for a label longer than 18 characters"""
    if len(label) > 18 and ", " in label:
        a, b = label.split(", ", 1)
        return f"{a},\n{b}"
    return label


def join_labels(labels: list[str]) -> str:
    """one label for groups at one place: 'racemose cyst, bladder wall' + 'vesicular cyst, bladder wall' ->
    'racemose cyst and vesicular cyst,\nbladder wall' (shared remainder after the first comma written once)"""
    heads = [x.split(", ", 1) for x in labels]
    if len(labels) > 1 and all(len(h) == 2 for h in heads) and len({h[1] for h in heads}) == 1:
        return " and\n".join(h[0] for h in heads) + ",\n" + heads[0][1]
    return "\n".join(labels)


def clusters(xy: np.ndarray, thresh: float) -> list[np.ndarray]:
    """single-linkage groups of points (indices) closer than thresh"""
    n = len(xy)
    lab = list(range(n))

    def find(i):
        while lab[i] != i:
            lab[i] = lab[lab[i]]
            i = lab[i]
        return i
    for i in range(n):
        for j in range(i + 1, n):
            if np.hypot(*(xy[i] - xy[j])) < thresh:
                lab[find(i)] = find(j)
    roots = sorted({find(i) for i in range(n)}, key=lambda r: min(k for k in range(n) if find(k) == r))
    return [np.array([k for k in range(n) if find(k) == r]) for r in roots]


def place_labels(ax, items) -> list:
    """items: (x array, y array, text). Each label goes beside the centroid of its points, at the first of a ring of
    offsets where it touches no marker of the axes, no label placed before and stays inside the axes."""
    fig = ax.get_figure(root=True)
    fig.draw_without_rendering()
    r = fig.canvas.get_renderer()
    pts = np.vstack([ax.transData.transform(np.column_stack([ln.get_xdata(), ln.get_ydata()]))
                     for ln in ax.lines if ln.get_marker() not in (None, "None", "", " ")])
    rad = 4.0 / 72 * fig.dpi          # a label keeps clear of every marker (A-088)
    box = ax.get_window_extent(r)
    placed, out = [], []
    angles = [0, 180, 90, 270, 45, 135, 315, 225, 30, 150, 210, 330, 60, 120, 240, 300]
    for xs, ys, text in items:
        cx, cy = float(np.mean(xs)), float(np.mean(ys))
        best, best_score = None, None
        for dist in (6, 9, 14, 20, 28, 36, 44, 52):
            for a in angles:
                dx, dy = dist * np.cos(np.radians(a)), dist * np.sin(np.radians(a))
                ha = "left" if dx > 1 else ("right" if dx < -1 else "center")
                va = "bottom" if dy > 1 else ("top" if dy < -1 else "center")
                t = ax.annotate(text, (cx, cy), xytext=(dx, dy), textcoords="offset points", ha=ha, va=va,
                                linespacing=1.05)
                bb = t.get_window_extent(r)
                outside = max(0.0, box.x0 + 2 - bb.x0) + max(0.0, bb.x1 - box.x1 + 2) + \
                    max(0.0, box.y0 + 2 - bb.y0) + max(0.0, bb.y1 - box.y1 + 2)
                hits = sum(1 for px, py in pts if bb.x0 - rad < px < bb.x1 + rad and bb.y0 - rad < py < bb.y1 + rad)
                over = sum(1 for p in placed if bb.overlaps(p.expanded(1.08, 2.2)))
                score = (outside > 0) * 1000 + outside + 100 * (hits + over) + dist * 0.01
                if best_score is None or score < best_score:
                    if best is not None:
                        best.remove()
                    best, best_score = t, score
                else:
                    t.remove()
                if score < 1:
                    break
            if best_score is not None and best_score < 1:
                break
        if best_score >= 1:
            print(f"{FIG_ID}: label {text!r} placed with conflicts (score {best_score:.0f})", file=sys.stderr)
        dx, dy = best.xyann
        if np.hypot(dx, dy) >= 9:                        # away from its points: a hairline leader to the centroid
            fs.marks.leader(ax, cx, cy, dx, dy)
        placed.append(best.get_window_extent(r))
        out.append(best)
    return out


def scatter_panel(ax, d: pd.DataFrame, var: pd.Series, group_col: str, label_of) -> list:
    """one PCA panel: STAGE markers (registry), labels per group and place; returns plotted rows"""
    for lev in ("metacestode", "egg"):                     # egg drawn last (on top)
        sub = d[d.stage_level == lev]
        if sub.empty:
            continue
        lv = S.STAGE_LEVELS[lev]
        fs.dots(ax, sub.PC1, sub.PC2, colour=lv.colour, marker=lv.marker)
    xr = d.PC1.max() - d.PC1.min()
    yr = d.PC2.max() - d.PC2.min()
    ax.set_xlim(d.PC1.min() - 0.25 * xr, d.PC1.max() + 0.3 * xr)
    ax.set_ylim(d.PC2.min() - 0.16 * yr, d.PC2.max() + 0.16 * yr)
    ax.set_xlabel(f"PC1 ({fs.num(100 * var['PC1'])}% of variance)")
    ax.set_ylabel(f"PC2 ({fs.num(100 * var['PC2'])}% of variance)")
    ax.xaxis.set_major_locator(__import__("matplotlib.ticker", fromlist=["MaxNLocator"]).MaxNLocator(4))
    ax.yaxis.set_major_locator(__import__("matplotlib.ticker", fromlist=["MaxNLocator"]).MaxNLocator(4))
    thresh = CLUSTER_FRAC * max(xr, yr)
    places = []
    for g, sub in d.groupby(group_col, sort=False):
        xy = sub[["PC1", "PC2"]].to_numpy()
        for idx in clusters(xy, thresh):
            places.append(dict(group=g, rows=sub.index[idx], x=xy[idx, 0].mean(), y=xy[idx, 1].mean()))
    # places of different groups at one spot share one label
    merged = []
    for p in places:
        for m in merged:
            if np.hypot(p["x"] - m["x"], p["y"] - m["y"]) < thresh / 2:
                m["groups"].append(p["group"])
                m["rows"] = m["rows"].append(p["rows"])
                break
        else:
            merged.append(dict(groups=[p["group"]], rows=p["rows"], x=p["x"], y=p["y"]))
    items = []
    for m in merged:
        texts = [label_of(g, d.loc[m["rows"]]) for g in m["groups"]]
        text = join_labels(texts) if len(texts) > 1 else texts[0]
        items.append((d.loc[m["rows"], "PC1"].to_numpy(), d.loc[m["rows"], "PC2"].to_numpy(), text))
    PENDING.append((ax, items))                 # placed after the layout of the whole figure exists
    rows = []
    for (xs, ys, text), m in zip(items, merged):
        for i in m["rows"]:
            rows.append(dict(run=d.loc[i, "run"], label=text.replace("\n", "; ")))
    return rows


def main():
    fs.use()
    pca = figio.load("rnaseq_pca")
    var = figio.load("rnaseq_pca_variance", index_col=0)
    corr = figio.load("rnaseq_correlation").set_index("run")
    rna = figio.load("rnaseq_samples")
    out = figio.outdir()

    inc = rna[rna.included == "yes"].set_index("run")
    stage_order = [s.value for s in S.stages("tsol")]
    if set(inc.index) != set(corr.index) or set(corr.index) != set(corr.columns):
        raise ValueError("correlation matrix runs differ from the included RNA-seq runs")
    pca = pca.copy()
    pca["stage_level"] = pca.stage_group.map(lambda v: S.stage_group(v, "tsol").level)
    pca["stage_label"] = pca.stage_group.map(lambda v: S.stage_label(v, "tsol"))
    pca["study_label"] = pca.study.map(fs.names.study)          # registry form ("Sadlowski et al. 2021")
    pca["taurocholate"] = pca.run.map(inc.taurocholate)
    allp = pca[pca.scope == SCOPE_ALL]
    if len(allp) != len(inc):
        raise ValueError("PCA of all runs does not hold every included run")
    within = {s: g for s, g in pca[pca.scope != SCOPE_ALL].groupby("study", sort=False)}
    order_studies = list(dict.fromkeys(allp.sort_values("stage_group", key=lambda c: c.map(stage_order.index)).study))
    within_studies = [s for s in order_studies if s in within]
    if len(within_studies) != 2:
        raise ValueError(f"expected two within-study PCAs, found {list(within)}")
    n_study = allp.groupby("study").size()

    fig, _ = fs.figure(fs.W2, HEIGHT_MM, rows=0)
    top, bottom = fs.subfigures(fig, 2, 1, height_ratios=[0.5, 0.5])
    axes = top.subplots(1, 3, width_ratios=[0.9, 1.35, 1.1])
    plotted = []

    # A: all runs, one label per study and place
    d = allp.reset_index(drop=True)

    def lab_study(g, sub):
        lab = sub.study_label.iloc[0]
        if len(lab) > 18:
            a, y = lab.rsplit(" ", 1)
            return f"{a}\n{y}, {fs.n_label(int(n_study[g]))}"
        one = f"{lab}, {fs.n_label(int(n_study[g]))}"
        return one if len(one) <= 18 else f"{lab}\n{fs.n_label(int(n_study[g]))}"
    rows = scatter_panel(axes[0], d, var["all"], "study", lab_study)
    fs.row_heading(axes[0], f"All runs, {fs.n_label(len(d))}")
    plotted += [dict(panel="A", **r) for r in rows]
    plotted += [dict(panel="A", run=r.run, PC1=r.PC1, PC2=r.PC2, study=r.study, study_label=r.study_label,
                     stage_group=r.stage_group, stage_level=r.stage_level, n_study=int(n_study[r.study]), n_runs=len(d),
                     varPC1=var.loc["PC1", "all"], varPC2=var.loc["PC2", "all"]) for r in d.itertuples()]

    # B, C: within one study, one label per stage group and place (taurocholate named where a place holds one)
    for ax, letter, st in zip(axes[1:], "BC", within_studies):
        d = within[st].reset_index(drop=True)

        def lab_stage(g, sub):
            t = stage_short(g)
            ta = sorted(set(sub.taurocholate.dropna()))
            if len(ta) == 1 and sub.stage_group.nunique() == 1:
                return t + ",\n" + TA_WORDS[ta[0]]
            return t if sub.stage_group.nunique() > 1 else wrap(t)
        rows = scatter_panel(ax, d, var[st], "stage_group", lab_stage)
        fs.row_heading(ax, f"{d.study_label.iloc[0]}, {fs.n_label(len(d))}")
        plotted += [dict(panel=letter, **r) for r in rows]
        plotted += [dict(panel=letter, run=r.run, PC1=r.PC1, PC2=r.PC2, study=r.study, study_label=r.study_label,
                         stage_group=r.stage_group, stage_level=r.stage_level, condition=r.condition,
                         replicate=r.replicate, n_study=len(d), varPC1=var.loc["PC1", st],
                         varPC2=var.loc["PC2", st]) for r in d.itertuples()]

    # D: correlation heat map in the canonical stage order
    inc2 = inc.assign(_s=inc.stage_group.map(stage_order.index),
                      _t=inc.taurocholate.fillna(""), _r=inc.replicate.fillna(0))
    order = list(inc2.sort_values(["_s", "_t", "_r"]).index)
    M = corr.loc[order, order].to_numpy(float)
    gs = bottom.add_gridspec(1, 1)
    axd = bottom.add_subplot(gs[0, 0])
    norm = fs.seq_norm(0, 1)
    fs.heatmap(axd, M, norm=norm, annotate=False, cell_mm=(2.3, 2.3))
    for p in list(axd.patches):                      # lower triangle only (A-089): each pair once
        if int(round(p.get_x())) > int(round(p.get_y())):
            p.remove()
    # white gaps between studies (wider than between cells)
    st_of = [inc.loc[r, "study"] for r in order]
    for k in range(1, len(order)):
        if st_of[k] != st_of[k - 1]:
            axd.plot([k, k], [0, len(order)], color=WHITE, linewidth=fs.LW_EMPH, zorder=2.5)
            axd.plot([0, len(order)], [k, k], color=WHITE, linewidth=fs.LW_EMPH, zorder=2.5)
    # stage-group brackets with labels and n at the left
    sg_of = [inc.loc[r, "stage_group"] for r in order]
    tr = G.x_points_from_axes(axd, 0.0)
    runs_sg = []
    i = 0
    while i < len(order):
        j = i
        while j < len(order) and sg_of[j] == sg_of[i]:
            j += 1
        runs_sg.append((sg_of[i], i, j))
        i = j
    for sg, a, b in runs_sg:
        axd.plot([-2.5, -4.0, -4.0, -2.5], [a + 0.12, a + 0.12, b - 0.12, b - 0.12], transform=tr, color=INK,
                 linewidth=fs.LW_AXIS, solid_joinstyle="miter", clip_on=False)
        axd.text(-6.0, (a + b) / 2, f"{S.stage_label(sg, 'tsol')}, {fs.n_label(b - a)}", transform=tr, ha="right",
                 va="center")
    axd.set_xlabel("Runs in the order of the rows")
    fs.colourbar(bottom, axd, cmap=fs.SEQ_BLUE, norm=norm, label="Spearman correlation\nof log2(TPM + 1)",
                 ticks=[0, 0.5, 1], length_mm=25, at_mm=(-22.0, -24.0), at_from=(1.0, 1.0))
    plotted += [dict(panel="D", run=r, row=i, stage_group=sg_of[i], study=st_of[i],
                     n_stage_group=sum(1 for s_ in sg_of if s_ == sg_of[i])) for i, r in enumerate(order)]
    cm = pd.DataFrame(M, index=order, columns=order).stack().rename("spearman").reset_index()
    cm.columns = ["run", "run_column", "spearman"]
    pos = {r: i for i, r in enumerate(order)}
    cm = cm[[pos[a_] >= pos[b_] for a_, b_ in zip(cm.run, cm.run_column)]]
    plotted = pd.concat([pd.DataFrame(plotted), cm.assign(panel="D")],
                        ignore_index=True)

    from matplotlib.lines import Line2D
    key_h = [Line2D([], [], linestyle="none", marker=S.STAGE_LEVELS[k].marker, label=S.STAGE_LEVELS[k].label,
                    markersize=fs.shape_size(S.STAGE_LEVELS[k].marker, fs.MS), markerfacecolor=S.STAGE_LEVELS[k].colour,
                    markeredgecolor=fs.WHITE, markeredgewidth=0.5) for k in ("egg", "metacestode")]
    fs.legend(top, key_h, where="lower center", ncol=2)
    fs.panel_letters([axes[0], axes[1], axes[2], axd])
    for ax_, items in PENDING:              # inside the axes, after the layout is frozen
        place_labels(ax_, items)
    if os.environ.get("FIG_PREVIEW"):
        fig.savefig(os.environ["FIG_PREVIEW"], dpi=300)
    fs.save(fig, FIG, data=plotted, outdir=out, colour_scale=None)
    figio.report(FIG)


if __name__ == "__main__":
    figio.main_guard(main, FIG)
