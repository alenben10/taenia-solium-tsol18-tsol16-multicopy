#!/usr/bin/env python3
"""FigS3: recall of the family rule.

A  frozen rule, held-out units: leave one named type out (units called OAF), leave one genus out (units called in
   their own class), and the oncA-like group left out as a control (units called OAF). Dot = k/n, Wilson 95 %
   interval, k/n printed at the right; ink only.
B  expected divergence of an orthologue at the Taeniidae-Hymenolepididae and Taeniidae-Mesocestoididae splits under
   every rate basis (median rate, inter-quartile range of the pair rates as a range, not a confidence interval), and
   the recall predicted there (point and 95 % species-pair cluster bootstrap interval).
C  recall of simulated units against simulated divergence, one small multiple per named type (and the pooled curve of
   all named types, the oncA-like group and the human generic FnIII control), Clopper-Pearson 95 % intervals; in
   every panel the expected divergence under the pooled within-genus rate basis exactly as in Fig 2B.

Reads only registry inputs (figio). Run: cd workflow/18_figures && nice -n 10 python -B figS3_recall.py
"""
import sys

from pathlib import Path  # noqa: E402
HERE = Path(__file__).resolve().parent  # workflow/18_figures (CONTRIBUTING 6.1: no machine path)
sys.path.insert(0, str(HERE))
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402
from matplotlib.patches import Rectangle  # noqa: E402
from matplotlib.transforms import blended_transform_factory  # noqa: E402

import figio  # noqa: E402
import figstyle as fs  # noqa: E402
from figstyle.marks import wilson  # noqa: E402

FIG = "FigS3"
SPLITS = ("Taeniidae-Hymenolepididae", "Taeniidae-Mesocestoididae")
POOLED = "all_types:within_genus_orthologues"
BOOT = ("bootstrap interval, median rate (species-pair cluster bootstrap); sources: all; "
        "simulation error: binomial parametric")


def unit_type_label(code):
    """panel A row label: registry display name of each held-out unit type ("18K type", "45W d1", "Tso31 type");
    two types share one "types" ("EG95 and oncB types", as the headings of panel C)"""
    parts = code.split("+")
    if all(p not in ("45W_d1", "45W_d2", "Tso31_d1", "Tso31_d2") for p in parts) and len(parts) > 1:
        return " and ".join(fs.family_of(p).short for p in parts) + " types"
    out = [p.replace("_", " ") if p in ("45W_d1", "45W_d2", "Tso31_d1", "Tso31_d2") else fs.family_of(p).label
           for p in parts]
    return " and ".join(out)


def type_label(code):
    """display name of a series / held-out type code (registry names via family_of)"""
    parts = code.split("+")
    out = []
    for p in parts:
        f = fs.family_of(p)
        if p in ("45W_d1", "45W_d2", "Tso31_d1", "Tso31_d2"):
            out.append(p.replace("_", " "))
        else:
            out.append(f.short)
    return " and ".join(out)


# ============================================================================================== panel A
def data_a():
    dl = figio.load("detection_limit")
    old = figio.load("recall_calibration_r1")
    fz = dl[(dl.rule == "frozen_rule_r1_family_rule") & dl.type.str.endswith(":all")
            & dl.source.isin(["frozen_rule_leave_one_type_out", "frozen_rule_leave_one_genus_out"])].copy()
    fz["held_out"] = fz.type.str.replace(r"^(LOTO|LOGO)_", "", regex=True).str.replace(":all", "", regex=False)
    rows = []
    for r in fz.itertuples():
        n = int(r.n)
        if r.held_out == "oncA_like":           # control: removed-class units are never called OAF
            k = int(round(float(r.frac_OAF) * n))
            group, label, outcome = "control", "oncA-like group", "called OAF"
        elif r.source.endswith("genus_out"):
            k = int(r.n_detected)
            group, label, outcome = "genus", r.held_out, "called in their own class"
        else:
            k = int(r.n_detected)
            group, label, outcome = "type", unit_type_label(r.held_out), "called OAF"
        lo, hi = wilson(k, n)
        lo, hi = min(lo, k / n), max(hi, k / n)                 # rounding at k = 0 and k = n
        rows.append(dict(panel="A", group=group, held_out=r.held_out, label=label, outcome=outcome, k=k, n=n,
                         pct=100 * k / n, wilson95_lo_pct=100 * lo, wilson95_hi_pct=100 * hi,
                         frac_OAF=float(r.frac_OAF), frac_generic_FnIII=float(r.frac_generic_FnIII),
                         frac_unassigned=float(r.frac_unassigned)))
    a = pd.DataFrame(rows)
    # the old figure's plotted data and the round-2 key numbers must agree with the table used here
    pa = old[old.panel == "A"].copy()
    pa["held_out"] = pa.series.str.replace(r"^(LOTO|LOGO)_", "", regex=True).str.replace(":all", "", regex=False)
    chk = a.merge(pa, on="held_out")
    assert len(chk) == len(a) and (chk.n_x == chk.n_y).all()
    assert np.allclose(chk[chk.group != "control"].k / chk[chk.group != "control"].n_x,
                       chk[chk.group != "control"].x, atol=1e-4)
    for g in ("Taenia", "Echinococcus", "Hydatigera"):
        k, n = (int(v) for v in fs.numbers.value(f"r2_recall_logo_{g.lower()}").split("/"))
        r = a[a.held_out == g].iloc[0]
        assert (r.k, r.n) == (k, n), (g, r.k, r.n, k, n)
    # order: named types in registry order, then genera in species order, then the control
    tord = {"18K": 0, "16K": 1, "45W_d1": 2, "45W_d2+Tso31": 3, "EG95+oncB": 4}
    for t in a[a.group == "type"].held_out:
        assert t in tord, t                                  # a new held-out set would need its place
    gord = {g: i for i, g in enumerate(["Taenia", "Hydatigera", "Echinococcus"])}
    a["order"] = [tord.get(h, 0) if g == "type" else (10 + gord[h] if g == "genus" else 20)
                  for h, g in zip(a.held_out, a.group)]
    return a.sort_values("order").reset_index(drop=True)


GROUP_HEAD = {"type": "Named type left out", "genus": "Genus left out",
              "control": "oncA-like group left out\n(control)"}


def draw_a(axes, a):
    for ax, g in zip(axes, ("type", "genus", "control")):
        d = a[a.group == g].reset_index(drop=True)
        ys = np.arange(len(d))
        fs.interval(ax, d.pct, ys, d.wilson95_lo_pct, d.wilson95_hi_pct, orient="h")
        for y, r in zip(ys, d.itertuples()):
            fs.dots(ax, [r.pct], [y], colour=fs.INK, filled=r.k > 0, size=fs.MS if r.k > 0 else fs.MS_OPEN,
                    zorder=3, clip_on=False)
        tr = blended_transform_factory(ax.transAxes, ax.transData)
        for y, r in zip(ys, d.itertuples()):
            ax.text(1.04, y, f"{fs.num(r.k)}/{fs.num(r.n)}", transform=tr, ha="left", va="center")
        ax.set_ylim(len(d) - 0.5, -0.5)
        ax.set_yticks(ys)
        labels = list(d.label) if g != "control" else ["units called OAF"]
        if g == "genus":
            fs.set_tick_labels(ax.yaxis, [r"$\mathit{" + x + "}$" for x in labels])
        else:
            ax.set_yticklabels(labels)
        ax.tick_params(axis="y", length=0, pad=fs.MS_OPEN / 2 + 3)
        ax.set_xlim(0, 100)
        ax.set_xticks([0, 25, 50, 75, 100])
        fs.row_heading(ax, GROUP_HEAD[g])
        for side in ("top", "right"):
            ax.spines[side].set_visible(False)
        if g != "control":
            ax.tick_params(axis="x", labelbottom=False)
    axes[-1].set_xlabel("Held-out units recovered (%)")


# ============================================================================================== panel B
BASIS_ORDER = [POOLED, "all_types:cross_genus_EG95_rbh", "18K:named_orthologue_set", "16K:named_orthologue_set",
               "Tso31:named_orthologue_set", "EG95:within_Echinococcus_rbh", "EG95:cross_genus_rbh"]


def basis_label(b):
    who, how = b.split(":")
    who = "all named types" if who == "all_types" else fs.family_of(who).label
    how = {"within_genus_orthologues": "within-genus orthologues",
           "cross_genus_EG95_rbh": "EG95 type across genera",
           "named_orthologue_set": "named orthologues",
           "within_Echinococcus_rbh": r"within $\mathit{Echinococcus}$",
           "cross_genus_rbh": "across genera"}[how]
    return f"{who},\n{how}"


def data_b():
    st = figio.load("recall_statement")
    st = st[st.level == "fnIII_unit"]
    bases = list(st.rate_basis.unique())
    assert set(bases) == set(BASIS_ORDER), bases
    iqr = st[st.interval_kind.str.startswith("IQR_of_pair_rates")]
    boot = st[st.interval_kind == BOOT]
    rows = []
    for b in BASIS_ORDER:
        for sp in SPLITS:
            ri = iqr[(iqr.rate_basis == b) & (iqr.split == sp)].iloc[0]
            rb = boot[(boot.rate_basis == b) & (boot.split == sp)].iloc[0]
            lo, hi = (float(x) for x in str(ri.expected_subs_per_site_interval).split("-"))
            assert float(ri.expected_subs_per_site) == float(rb.expected_subs_per_site)
            rows.append(dict(panel="B", rate_basis=b, rate_basis_display=basis_label(b).replace("\n", " "),
                             split=sp, n_pairs=int(ri.n_pairs), n_species_pairs=int(ri.n_species_pairs),
                             rate_ratio_median=float(ri.rate_ratio_median),
                             expected_subs_per_site=float(ri.expected_subs_per_site),
                             iqr_rates_subs_per_site_lo=lo, iqr_rates_subs_per_site_hi=hi,
                             predicted_recall_pct=100 * float(rb.predicted_recall_point_isotonic),
                             boot95_recall_lo_pct=100 * float(rb.lo), boot95_recall_hi_pct=100 * float(rb.hi),
                             recall_curve=str(rb.recall_curve)))
    b = pd.DataFrame(rows)
    # the pooled Taeniidae-Hymenolepididae row is the main-text statement: it must equal the key numbers
    m = b[(b.rate_basis == POOLED) & (b.split == SPLITS[0])].iloc[0]
    assert abs(m.expected_subs_per_site - float(fs.numbers.value("r2_recall_TaeHym_expected_subs_per_site"))) < 1e-9
    assert round(m.predicted_recall_pct) == int(fs.numbers.value("r2_recall_TaeHym_point_pct"))
    lo_k, hi_k = (int(x) for x in fs.numbers.value("r2_recall_TaeHym_boot95_pct").split("-"))
    assert (round(m.boot95_recall_lo_pct), round(m.boot95_recall_hi_pct)) == (lo_k, hi_k)
    assert m.n_pairs == int(fs.numbers.value("r2_recall_rate_n_pairs"))
    return b


DODGE = 0.17


def draw_b(ax_d, ax_r, b, sim_max):
    n = len(BASIS_ORDER)
    for ax in (ax_d, ax_r):
        ax.set_ylim(n - 0.5, -0.5)
        for side in ("top", "right"):
            ax.spines[side].set_visible(False)
    fs.band(ax_d, sim_max, 12.5, None, orient="v")
    for i, bs in enumerate(BASIS_ORDER):
        for sp, dy, filled in ((SPLITS[0], -DODGE, True), (SPLITS[1], DODGE, False)):
            r = b[(b.rate_basis == bs) & (b.split == sp)].iloc[0]
            y = i + dy
            fs.range_bar(ax_d, y, r.iqr_rates_subs_per_site_lo, r.iqr_rates_subs_per_site_hi, width=0.22,
                         orient="h", colour=fs.N200)
            fs.dots(ax_d, [r.expected_subs_per_site], [y], colour=fs.INK, filled=filled,
                    size=fs.MS if filled else fs.MS_OPEN, zorder=3)
            fs.interval(ax_r, r.predicted_recall_pct, y, r.boot95_recall_lo_pct, r.boot95_recall_hi_pct, orient="h")
            fs.dots(ax_r, [r.predicted_recall_pct], [y], colour=fs.INK, filled=filled,
                    size=fs.MS if filled else fs.MS_OPEN, zorder=3, clip_on=False)
    tr = blended_transform_factory(ax_r.transAxes, ax_r.transData)
    for i, bs in enumerate(BASIS_ORDER):
        r = b[(b.rate_basis == bs)].iloc[0]
        ax_r.text(1.04, i, fs.n_label(r.n_pairs), transform=tr, ha="left", va="center", color=fs.N700)
    ax_d.set_yticks(range(n))
    fs.set_tick_labels(ax_d.yaxis, [basis_label(x) for x in BASIS_ORDER])
    for t in ax_d.get_yticklabels():
        t.set_linespacing(1.05)
    ax_d.tick_params(axis="y", length=0)
    ax_r.set_yticks(range(n))
    ax_r.tick_params(axis="y", length=0, labelleft=False)
    ax_d.set_xlim(0, 12.5)
    ax_d.set_xticks([0, 3, 6, 9, 12])
    ax_d.set_xlabel("Expected divergence\n(substitutions per site)")
    ax_r.set_xlim(0, 60)
    ax_r.set_xticks([0, 20, 40, 60])
    ax_r.set_xlabel("Predicted\nrecall (%)")
    # the shaded part of the divergence axis lies beyond the simulated range (recall curves end there)
    fs.direct_label(ax_d, (sim_max + 12.5) / 2, 0, "beyond the\nsimulated\nrange", dx_pt=0, dy_pt=0, ha="center",
                    va="center", secondary=True).set_linespacing(1.05)


def handles_b():
    return [Line2D([], [], linestyle="none", marker="o", markersize=fs.MS, markerfacecolor=fs.INK,
                   markeredgecolor=fs.WHITE, markeredgewidth=0.5, label="Taeniidae–Hymenolepididae split"),
            Line2D([], [], linestyle="none", marker="o", markersize=fs.MS_OPEN, markerfacecolor=fs.WHITE,
                   markeredgecolor=fs.INK, markeredgewidth=0.75, label="Taeniidae–Mesocestoididae split"),
            Rectangle((0, 0), 1, 1, facecolor=fs.N200, edgecolor="none", linewidth=0,
                      label="inter-quartile range of rates"),
            Line2D([], [], color=fs.INK, linewidth=fs.LW_CTX, marker="|", markersize=4,
                   markeredgewidth=fs.LW_CTX, label="95% bootstrap interval")]


# ============================================================================================== panel C
SERIES_ORDER = ["18K", "16K", "45W_d1", "45W_d2+Tso31", "EG95+oncB", "all_OAF_core", "oncA_like",
                "generic_FnIII_human"]


def series_heading(s):
    if s == "all_OAF_core":
        return "All named types, pooled"
    if s == "oncA_like":
        return "oncA-like, called oncA-like"
    if s == "generic_FnIII_human":
        return "Human generic FnIII (control)"
    lab = type_label(s)
    return lab + (" types" if "and" in lab else (" type" if " d" not in lab else ""))


def data_c():
    rc = figio.load("recall_curve")
    assert set(rc.type) == set(SERIES_ORDER), sorted(rc.type.unique())
    rc = rc.assign(panel="C", series_display=[series_heading(t) for t in rc.type],
                   recall_pct=100 * rc.recall, recall_cp95_lo_pct=100 * rc.recall_cp95_lo,
                   recall_cp95_hi_pct=100 * rc.recall_cp95_hi)
    return rc


def draw_c(axes, rc, ref):
    for ax, s in zip(axes.ravel(), SERIES_ORDER):
        d = rc[rc.type == s].sort_values("subs_per_site")
        f = fs.family_of(s) if s != "generic_FnIII_human" else fs.FAMILY["generic"]
        fs.band(ax, ref["iqr_lo"], ref["iqr_hi"], None, orient="v")
        fs.ref_line(ax, ref["hym"], None, orient="v")
        fs.ref_line(ax, ref["mes"], None, orient="v", second=True)
        x, y = d.subs_per_site.to_numpy(float), d.recall_pct.to_numpy(float)
        fs.interval(ax, x, y, d.recall_cp95_lo_pct.to_numpy(float), d.recall_cp95_hi_pct.to_numpy(float),
                    orient="v")
        line_c = f.colour if f.key != "generic" else fs.N500
        ax.plot(x, y, color=line_c, linewidth=fs.LW_DATA, zorder=3, clip_on=False)
        fs.class_dots(ax, x, y, f, size=fs.MS_DENSE, zorder=4, clip_on=False)
        fs.row_heading(ax, series_heading(s))
        ax.set_xlim(-0.2, 5.2)                  # points at 0 and 5 clear of the spine
        ax.set_ylim(-4, 104)
        ax.spines["bottom"].set_bounds(0, 5)
        ax.spines["left"].set_bounds(0, 100)
        ax.set_xticks([0, 1, 2, 3, 4, 5])
        ax.set_yticks([0, 50, 100])
        for side in ("top", "right"):
            ax.spines[side].set_visible(False)


def handles_c():
    return [Line2D([], [], color=fs.INK, linewidth=fs.LW_CTX, marker="_", markersize=4, markeredgewidth=fs.LW_CTX,
                   label="Clopper–Pearson 95% interval"),
            Rectangle((0, 0), 1, 1, facecolor=fs.N100, edgecolor="none", linewidth=0,
                      label="inter-quartile range of rates"),
            Line2D([], [], color=fs.N500, linewidth=fs.LW_AXIS, linestyle=(0, (4, 2)),
                   label="Taeniidae–Hymenolepididae split"),
            Line2D([], [], color=fs.N500, linewidth=fs.LW_AXIS, linestyle=(0, (1, 1.5)),
                   label="Taeniidae–Mesocestoididae split")]


# ===================================================================================================== main
def main():
    fs.use()
    a = data_a()
    b = data_b()
    rc = data_c()
    out = figio.outdir()
    sim_max = float(rc.subs_per_site.max())
    pooled = b[b.rate_basis == POOLED].set_index("split")
    ref = dict(hym=float(pooled.loc[SPLITS[0], "expected_subs_per_site"]),
               mes=float(pooled.loc[SPLITS[1], "expected_subs_per_site"]),
               iqr_lo=float(pooled.loc[SPLITS[0], "iqr_rates_subs_per_site_lo"]),
               iqr_hi=float(pooled.loc[SPLITS[0], "iqr_rates_subs_per_site_hi"]))

    fig, _ = fs.figure(fs.W2, 180, rows=0)
    top, bot = fs.subfigures(fig, 2, 1, height_ratios=[95, 85])
    sa, sb = fs.subfigures(top, 1, 2, width_ratios=[1, 1.3])
    nrows = [int((a.group == g).sum()) for g in ("type", "genus", "control")]
    axes_a = sa.subplots(3, 1, sharex=True, height_ratios=[r + 0.6 for r in nrows])
    draw_a(axes_a, a)
    ax_d, ax_r = sb.subplots(1, 2, sharey=True, width_ratios=[1.35, 1])
    draw_b(ax_d, ax_r, b, sim_max)
    fs.legend(sb, handles_b(), ncol=2)
    botg, botk = fs.subfigures(bot, 2, 1, height_ratios=[77, 8])
    axes_c = botg.subplots(2, 4, sharex=True, sharey=True)
    draw_c(axes_c, rc, ref)
    botg.supxlabel("Simulated divergence (substitutions per site)")
    botg.supylabel("Simulated units recovered (%)")
    fs.legend(botk, handles_c(), ncol=2, where="upper center")
    fs.panel_letters([sa, sb, botg])

    pc_ref = pd.DataFrame([dict(panel="C", feature="expected divergence, pooled within-genus rate basis",
                                split=SPLITS[0], expected_subs_per_site=ref["hym"],
                                iqr_rates_subs_per_site_lo=ref["iqr_lo"], iqr_rates_subs_per_site_hi=ref["iqr_hi"]),
                           dict(panel="C", feature="expected divergence, pooled within-genus rate basis",
                                split=SPLITS[1], expected_subs_per_site=ref["mes"]),
                           dict(panel="B", feature="end of the simulated divergence range", subs_per_site=sim_max)])
    plotted = pd.concat([a, b, rc, pc_ref], ignore_index=True)
    fs.save(fig, FIG, data=plotted, outdir=out, colour_scale="FAMILY")
    figio.report(FIG)


if __name__ == "__main__":
    figio.main_guard(main, FIG)
