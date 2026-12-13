#!/usr/bin/env python3
"""`s_family_screen` (family-agnostic screen): where the OAF and oncA-like orthogroups fall among all multi-copy
orthogroups found only in taeniid gene sets, at the three levels of the screen.

Revision (WP-7; A-094, S-047, LEAD_RULINGS 2): rows are labelled by their screen rank; an identifier is printed only for
the focal (mostly OAF) unit, which the screen table {ref:ts_screen} keys (orthogroup ids of OrthoFinder, never the node
prefix 'N7.' or the 'SF:' prefix); the key shows every mark exactly as drawn (filled / open, circle / diamond, from the
plotted rows) and says what 'open' means: most gene models without a Pfam domain (the screen's strict filter; asserted
to be the only reason a drawn unit is open).

A  orthogroups (all species), B linked orthogroups (strict linkage), C hierarchical orthogroups at the Taeniidae node.
   Each panel: the 15 largest units of the screen class 'multi-copy, found only in taeniid gene sets' (screen column
   taeniid_restricted_multicopy) as ranked dots, x = gene models in the seven taeniid gene sets (screen ordering a,
   total_taeniid; ties in screen order, then by identifier); units with mostly OAF gene models in the FAMILY colour of
   the OAF and named in the row label, mostly oncA-like in the oncA-like colour, every other unit n500 (diamond when
   most taeniid gene models carry a predicted signal peptide); open = excluded by the screen's strict
   transposable-element filter (clean_strict False). Below the 15 rows: the units with mostly OAF and mostly oncA-like
   gene models that are not among the 15 (every one a mark), and the inter-quartile range with the median of every
   unit of the class (range bar, n200).
The old figure's panel C (raw counts 'expanded in Taenia') is not drawn (a comparison of family size between species);
the size-matched comparison of the family share per species stays in Table S22 (plan: fig_large_family_share dropped,
'a figure of species lines invites the comparison of family size between species').

Inputs (figio): expansion_screen_units, expansion_screen_summary (Table S21 ranks; asserted equal), expansion_screen_fig
(the old plotted rows of panels A and B; asserted equal); key numbers screen_taeniid_restricted_multicopy_root_ogs,
screen_oaf_superfamily_rank.
"""
import re
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent  # workflow/18_figures (CONTRIBUTING 6.1: no machine path)
sys.path.insert(0, str(HERE))
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from matplotlib.legend_handler import HandlerTuple  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402
from matplotlib.patches import Rectangle  # noqa: E402

import figio  # noqa: E402
import figstyle as fs  # noqa: E402
from figstyle import semantics as S  # noqa: E402

FIG_KEY = "s_family_screen"
FIG_ID = figio.product_id(FIG_KEY)
FIG = FIG_ID
KEY = "s_family_screen"
HEIGHT_MM = 165
AX_W, AX_H = 36.0, 62.0                     # mm, every data axes (one x scale)
ROW1_TOP, ROW2_TOP = 8.0, 92.0              # mm from the top of the page to the top of the axes
MARGIN, GUTTER, HEAD_DX = 1.0, 3.0, 6.0     # mm: page margin, gap between columns, heading start after the letter
TOP = 15                                    # ranked rows per panel (STYLE_GUIDE: at most 15; the rest in Table S21)
CLASS = "taeniid_restricted_multicopy"
RANK = "rank_taeniid_restricted_multicopy_all_a"
LEVELS = [("root_OG", "Orthogroups (all species)"),
          ("SF_strict", "Linked orthogroups (strict linkage)"),
          ("N7_HOG", "Hierarchical orthogroups at the Taeniidae node")]
OAF_C = S.FAMILY["oaf"].colour
ONCA_C = S.FAMILY["onca"].colour


def unit_label(unit: str) -> str:
    """identifier as the screen table prints it, without the 'SF:' prefix of linked orthogroups (named by their first
    orthogroup; the panel head says the level) and without the node prefix of hierarchical orthogroups ('N7.'); the full
    identifier stays in the data column `unit`"""
    if unit.startswith("SF:"):
        return unit[3:]
    return re.sub(r"^N\d+\.", "", unit)


def row_label(unit: str, category: str, rank: float) -> str:
    """the screen rank; the focal unit also by its name (lead's decision, QA editor pass: no orthogroup identifier on
    the figure, the identifier stays in the plotted data, column `unit` / `unit_label`, and in the screen table)"""
    r = f"{int(rank)}"
    if category == "mostly OAF":
        return f"OAF orthogroup   {r}"
    if category == "mostly oncA-like":
        return f"oncA-like orthogroup   {r}"
    return r


def category(d: pd.DataFrame) -> pd.Series:
    """the old figure's categories (>= half of the unit's gene models OAF / oncA-like; else secretory majority)"""
    fo, fa = d.n_oaf_members / d.total_all, d.n_oncA_like_members / d.total_all
    return pd.Series(np.where(fo >= 0.5, "mostly OAF", np.where(fa >= 0.5, "mostly oncA-like",
                     np.where(d.secretory_majority.astype(bool), "other, secretory majority", "other"))),
                     index=d.index)


def level_data(U: pd.DataFrame, level: str) -> tuple[pd.DataFrame, pd.DataFrame, dict]:
    d = U[(U.level == level) & (U[CLASS].astype(bool))].copy()
    d["category"] = category(d)
    d = d.sort_values([RANK, "unit"]).reset_index(drop=True)
    if d[RANK].isna().any():
        raise ValueError(f"{level}: unit of the class without a screen rank")
    top = d.head(TOP).copy()
    if len(d) > TOP and d[RANK].iloc[TOP] == d[RANK].iloc[TOP - 1]:
        raise ValueError(f"{level}: a tie crosses the top-{TOP} boundary")
    rest = d.iloc[TOP:]
    extra = rest[rest.category.isin(["mostly OAF", "mostly oncA-like"])].copy()
    q1, med, q3 = np.percentile(d.total_taeniid.to_numpy(float), [25, 50, 75])
    ref = dict(n_units_class=len(d), q1=q1, median=med, q3=q3)
    return top, extra, ref


def check_tables(U, summ, old, refs, tops):
    """the figure shows the values of Table S21 (expansion_screen_summary) and of the old plotted data"""
    s = summ[summ.focal_family == "OAF"].set_index("level")
    for level, _h in LEVELS:
        r = s.loc[level]
        u = U[(U.level == level) & (U.unit == r.unit)].iloc[0]
        cls = str(r.ranking_class)
        if cls == CLASS:
            k, n = map(int, str(r.rank_all_a).split("/"))
            if int(u[RANK]) != k or refs[level]["n_units_class"] != n:
                raise AssertionError(f"{level}: Table S21 rank {r.rank_all_a} != screen units "
                                     f"{u[RANK]}/{refs[level]['n_units_class']}")
        elif bool(u[CLASS]):
            raise AssertionError(f"{level}: Table S21 puts {r.unit} in class {cls}, the units table in {CLASS}")
    n_root = int(float(fs.numbers.value("screen_taeniid_restricted_multicopy_root_ogs")))
    if n_root != refs["root_OG"]["n_units_class"]:
        raise AssertionError(f"key number {n_root} root orthogroups != {refs['root_OG']['n_units_class']}")
    sf_key = str(fs.numbers.value("screen_oaf_superfamily_rank")).split()[0]
    sf_unit = s.loc["SF_strict"].unit                       # the OAF's linked orthogroup in Table S21
    sf_row = tops["SF_strict"][tops["SF_strict"].unit == sf_unit]
    if not len(sf_row) or f"{int(sf_row[RANK].iloc[0])}/{refs['SF_strict']['n_units_class']}" != sf_key:
        raise AssertionError(f"key number screen_oaf_superfamily_rank {sf_key} not reproduced")
    for panel, level in (("A", "root_OG"), ("B", "SF_strict")):
        o = old[old.panel == panel].head(TOP).reset_index(drop=True)
        t = tops[level].reset_index(drop=True)
        flag = (t.te_derived.astype(bool) | t.te_suspect_no_domain.astype(bool) | t.artefact_flag.astype(bool))
        same = ((o.unit == t.unit).all() and (o.total_taeniid == t.total_taeniid).all()
                and (o.category == t.category).all() and (o.flagged.astype(bool) == flag).all())
        if not same:
            raise AssertionError(f"old plotted data panel {panel} differs from the screen units table")


def draw_panel(ax, top, extra, ref, heading):
    n = len(top)
    fs.ranked_dots(ax, [unit_label(u) for u in top.unit], top.total_taeniid.to_numpy(float), max_rows=TOP)
    # ranked_dots draws one colour; the dots are redrawn per row in the class colours (row guides and labels kept)
    for ln in list(ax.lines):
        if ln.get_marker() not in (None, "None", "", " ") and ln.get_linestyle() in ("None", "none", ""):
            ln.remove()
    for r, row in enumerate(top.itertuples()):
        open_ = not bool(row.clean_strict)
        if row.category == "mostly OAF":
            fs.dots(ax, row.total_taeniid, r, colour=OAF_C, filled=not open_)
        elif row.category == "mostly oncA-like":
            fs.dots(ax, row.total_taeniid, r, colour=ONCA_C, filled=not open_)
        else:
            mk = "D" if row.category == "other, secretory majority" else "o"
            fs.dots(ax, row.total_taeniid, r, colour=fs.N500, marker=mk, filled=not open_)
    labels = [row_label(u, c, k) for u, c, k in zip(top.unit, top.category, top[RANK])]
    ax.set_yticklabels(labels)
    for t, c in zip(ax.get_yticklabels(), top.category):
        if c in ("mostly OAF", "mostly oncA-like"):
            t.set_fontweight("bold")
    # below the ranked rows: further focal units, then the class distribution
    y_oaf, y_onc, y_all = n + 0.6, n + 1.6, n + 2.6
    rows_extra = []
    for y, cat, col in ((y_oaf, "mostly OAF", OAF_C), (y_onc, "mostly oncA-like", ONCA_C)):
        v = extra[extra.category == cat]
        if len(v):
            fs.strip(ax, y, v.total_taeniid.to_numpy(float), colour=col, jitter=0.25, show_n=False, median=False,
                     orient="h")
        rows_extra.append((y, cat, len(v)))
    fs.range_bar(ax, y_all, ref["q1"], ref["q3"], width=0.42, orient="h", colour=fs.N200, median=ref["median"])
    ax.set_ylim(y_all + 0.6, -0.6)
    ax.set_yticks(list(range(n)) + [y_oaf, y_onc, y_all])
    ax.set_yticklabels(labels + ["further units, mostly OAF", "units, mostly oncA-like", "all units of the class"])
    cats = list(top.category) + ["", "", ""]
    for t, c in zip(ax.get_yticklabels(), cats):          # new ticks copy the first tick's weight: set every one
        t.set_fontweight("bold" if c in ("mostly OAF", "mostly oncA-like") else "normal")
    trn = fs.geometry.x_points_from_axes(ax, 1.0)
    for y, _cat, k in rows_extra:
        ax.text(3.0, y, fs.n_label(k), transform=trn, ha="left", va="center")
    ax.text(3.0, y_all, fs.n_label(ref["n_units_class"]), transform=trn, ha="left", va="center")
    return rows_extra, fs.row_heading(ax, heading)


def place(fig, axes, kax, heads):
    """axes placed in mm (layout engine off): two columns, A over C on the left, B and the key on the right; every
    data axes AX_W wide on one x scale; label columns as wide as their longest row label; headings start right of the
    panel letter, at the left of the label column"""
    W, H = fig.get_size_inches() * 25.4
    r = fig.canvas.get_renderer()

    def lab_w(ax):
        x0 = min([t.get_window_extent(r).x0 for t in ax.get_yticklabels()] + [ax.yaxis.label.get_window_extent(r).x0])
        return (ax.get_window_extent(r).x0 - x0) / fig.dpi * 25.4 - 1.6

    def right_w(ax):
        xs = [t.get_window_extent(r).x1 for t in ax.texts if t not in heads]      # the 'n = k' column
        return (max(xs) - ax.get_window_extent(r).x1) / fig.dpi * 25.4 if xs else 0.0
    pad = 1.6                                  # tick pad and tick length (mm)
    c1 = max(lab_w(axes[0]), lab_w(axes[2]))
    x1 = MARGIN + c1 + pad
    n1 = max(right_w(axes[0]), right_w(axes[2]))
    c2 = lab_w(axes[1])
    x2 = W - MARGIN - max(right_w(axes[1]), 0.0) - AX_W - 0.5
    if x2 - c2 - pad < x1 + AX_W + n1 + GUTTER:
        raise RuntimeError(f"the two columns do not fit in the page width ({c1:.1f}, {n1:.1f}, {c2:.1f} mm)")
    rects = {0: (x1, ROW1_TOP), 1: (x2, ROW1_TOP), 2: (x1, ROW2_TOP)}
    for i, ax in enumerate(axes):
        x, top = rects[i]
        ax.set_position([x / W, 1 - (top + AX_H) / H, AX_W / W, AX_H / H])
    kax.set_position([(x2 - c2 - pad) / W, 1 - (ROW2_TOP + AX_H) / H, (W - MARGIN - (x2 - c2 - pad)) / W, AX_H / H])
    for i, t in enumerate(heads):
        col_left = (MARGIN if i != 1 else x2 - c2 - pad) + HEAD_DX
        ax = axes[i]
        x_ax = (col_left - rects[i][0]) / AX_W            # in axes fraction
        t.set_x(x_ax)


def main():
    fs.use()
    U = figio.load("expansion_screen_units", low_memory=False)
    summ = figio.load("expansion_screen_summary")
    old = figio.load("expansion_screen_fig")
    out = figio.outdir()

    if set(summ.membership) != {"round1_frozen"}:
        figio.note(f"{FIG}: expansion_screen_summary membership {sorted(set(summ.membership))}")
    tops, extras, refs = {}, {}, {}
    for level, _h in LEVELS:
        tops[level], extras[level], refs[level] = level_data(U, level)
    check_tables(U, summ, old, refs, tops)

    xmax = max(t.total_taeniid.max() for t in tops.values())
    xmin = min(min(r["q1"] for r in refs.values()),
               min(e.total_taeniid.min() for e in extras.values() if len(e)))
    fig, _ = fs.figure(fs.W2, HEIGHT_MM, rows=0)
    fig.set_layout_engine("none")              # axes placed in mm (place())
    axes = [fig.add_axes([0.1, 0.1, 0.3, 0.3]) for _ in range(3)]
    kax = fig.add_axes([0.6, 0.1, 0.3, 0.3])
    kax.set_axis_off()
    heads = []
    rows = []
    for ax, (level, heading), letter in zip(axes, LEVELS, "ABC"):
        ax.set_xscale("log")
        ax.set_xlim(xmin / 1.4, xmax * 1.4)
        ex, head = draw_panel(ax, tops[level], extras[level], refs[level], heading)
        heads.append(head)
        fs.text.plain_log_axis(ax.xaxis)
        ax.set_xlim(xmin / 1.4, xmax * 1.4)
        ax.set_xlabel("Gene models in taeniid gene sets")
        ax.set_ylabel("Rank in the class")
        y0, y1 = ax.get_ylim()                   # the title centred on the ranked rows only (not on the rows below)
        ax.yaxis.label.set_y((y0 - (len(tops[level]) - 1) / 2) / (y0 - y1))
        t = tops[level]
        for i, r in enumerate(t.itertuples()):
            rows.append(dict(panel=letter, level=level, level_label=heading, mark="ranked unit", row=i,
                             unit=r.unit, unit_label=unit_label(r.unit), total_taeniid=int(r.total_taeniid),
                             total_all=int(r.total_all), n_oaf_members=int(r.n_oaf_members),
                             n_oncA_like_members=int(r.n_oncA_like_members), category=r.category,
                             secretory_majority=bool(r.secretory_majority), te_derived=bool(r.te_derived),
                             te_suspect_no_domain=bool(r.te_suspect_no_domain), artefact_flag=bool(r.artefact_flag),
                             clean_strict=bool(r.clean_strict), screen_rank_a=int(getattr(r, RANK)),
                             n_units_class=refs[level]["n_units_class"]))
        for r in extras[level].itertuples():
            rows.append(dict(panel=letter, level=level, level_label=heading,
                             mark="focal unit outside the ranked rows", row=np.nan, unit=r.unit,
                             unit_label=unit_label(r.unit), total_taeniid=int(r.total_taeniid),
                             total_all=int(r.total_all), n_oaf_members=int(r.n_oaf_members),
                             n_oncA_like_members=int(r.n_oncA_like_members), category=r.category,
                             secretory_majority=bool(r.secretory_majority), te_derived=bool(r.te_derived),
                             te_suspect_no_domain=bool(r.te_suspect_no_domain), artefact_flag=bool(r.artefact_flag),
                             clean_strict=bool(r.clean_strict), screen_rank_a=int(getattr(r, RANK)),
                             n_units_class=refs[level]["n_units_class"]))
        for _y, cat, k in ex:
            rows.append(dict(panel=letter, level=level, level_label=heading, mark=f"count of further units, {cat}",
                             n_units=k, n_units_class=refs[level]["n_units_class"]))
        rows.append(dict(panel=letter, level=level, level_label=heading,
                         mark="all units of the class: inter-quartile range and median",
                         q1_total_taeniid=refs[level]["q1"], median_total_taeniid=refs[level]["median"],
                         q3_total_taeniid=refs[level]["q3"], n_units_class=refs[level]["n_units_class"]))

    # one key for the figure: every mark exactly as drawn (A-094)
    def mk(colour, marker="o", filled=True, label=""):
        if filled:
            return Line2D([], [], linestyle="none", marker=marker, markersize=fs.shape_size(marker, fs.MS),
                          markerfacecolor=colour, markeredgecolor=fs.WHITE, markeredgewidth=0.5, label=label)
        return Line2D([], [], linestyle="none", marker=marker, markersize=fs.shape_size(marker, fs.MS_OPEN, False),
                      markerfacecolor=fs.WHITE, markeredgecolor=colour, markeredgewidth=0.75, label=label)
    pl = pd.DataFrame(rows)
    drawn = pl[pl.mark.isin(["ranked unit", "focal unit outside the ranked rows"])].copy()
    drawn["open"] = (drawn.mark == "ranked unit") & ~drawn.clean_strict.astype(bool)
    # 'open' means ONE thing in this figure: most gene models without a Pfam domain (the strict filter's suspicion);
    # a unit open for another reason (transposable-element or artefact flag) would need its own key entry
    op = drawn[drawn.open]
    if (op.te_derived.astype(bool) | op.artefact_flag.astype(bool) | ~op.te_suspect_no_domain.astype(bool)).any():
        raise ValueError("a drawn unit is open for a reason other than 'most gene models without a Pfam domain'")
    spec = [("mostly OAF", OAF_C, "o", "mostly OAF gene models"),
            ("mostly oncA-like", ONCA_C, "o", "mostly oncA-like gene models"),
            ("other", fs.N500, "o", "other unit"),
            ("other, secretory majority", fs.N500, "D", "other unit, most gene models with\npredicted signal peptide")]
    hs = []
    for cat, col, m_, lab in spec:
        x = drawn[drawn.category == cat]
        if len(x):
            hs.append(mk(col, m_, filled=bool((~x.open).any()), label=lab))
    if len(op):
        hs.append(mk(fs.N500, filled=False, label="open: most gene models without a Pfam\ndomain (the screen's strict filter)"))
    rng_h = (Rectangle((0, 0), 1, 1, facecolor=fs.N200, edgecolor="none", linewidth=0),
             Line2D([0.5, 0.5], [0, 1], color=fs.INK, linewidth=fs.LW_EMPH))
    hs.append(rng_h)
    labs = [h.get_label() for h in hs[:-1]] + ["inter-quartile range and median,\nall units of the class"]
    leg = kax.legend(handles=hs, labels=labs, loc="center left", title="Units found only in taeniid gene sets",
                     handler_map={**fs.marks.HANDLER_MAP, tuple: HandlerTuple(ndivide=1, pad=0)})
    leg.get_title().set_fontweight("bold")
    leg._legend_box.align = "left"
    leg.set_in_layout(False)           # placed in the empty fourth cell; must not squeeze the panels
    fig.draw_without_rendering()
    place(fig, axes, kax, heads)
    fs.panel_letters(axes)
    plotted = pd.DataFrame(rows)
    fs.save(fig, FIG, data=plotted, outdir=out, colour_scale="FAMILY", allow_raster=False)
    figio.report(FIG)


if __name__ == "__main__":
    figio.main_guard(main, FIG)
