#!/usr/bin/env python3
"""FigS6: gene order around the named arrays of module 10's figure G, in taeniid assemblies.

Panels A-C: the three synteny groups with positional evidence (SG001, SG023, SG129: the groups of Fig 2D), at most
six rows (assemblies in the canonical species order): array rows with positional evidence, the Echinococcus
intervals and the bracketed H. microstoma interval. Panels D-G (lead's ruling 2026-12-12: no group of figure G is
left out): the To18 array (SG133), the 16K arrays (SG138-SG140), the EG95 genes (SG014, SG015) and SG078, with rows
only for the assemblies that carry an array of the group; the interval rows of module 10 are named in the legend.
Drawn with fs.array_plot: anchor genes as ink ticks, family loci of the frozen locus table as boxes in FAMILY colours
(rule-based named type, genus rule), genes inside the H. microstoma interval in n300, links between neighbouring rows
for anchor genes of one orthogroup (n300 hairlines; > 40 per pair merged into a band), reversed rows marked with an
arrow, the bracketed H. microstoma interval as a tint band labelled "no candidate in N kb". The evidence class of
each row (module 10) is written at the right with the number of anchor genes in brackets (column heading once).
Headings: named-type content, group IDs (Table S9 uses them) and what the data say about sharing (Fig 2D wording for
A-C). Rows left out are in the plotted data with the reason.

Run: cd workflow/18_figures && FIG_DRAFT=1 nice -n 10 python -B figS6_synteny_arrays.py
"""
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))

import pandas as pd  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402
from matplotlib.patches import Rectangle  # noqa: E402
from matplotlib.transforms import ScaledTranslation, blended_transform_factory  # noqa: E402

import figio  # noqa: E402
import figstyle as fs  # noqa: E402

FIG = "FigS6"
SCALE_BARS_KB = (50, 100, 200, 250, 500)
EVIDENCE_WORD = {"reference": "reference", "strong": "strong", "moderate": "moderate",
                 "bracketed interval": "interval", "projection_only": "projection only"}
ROW_MM = 5.0               # row pitch
PANEL_EXTRA_MM = 11.0      # heading, scale bar and gap per panel
KEY_MM = 12.0


def _types(group_types: str) -> list[str]:
    fams = []
    for x in str(group_types).split("+"):
        f = fs.family_of(x)
        if f.key != "unassigned" and f.key not in fams:
            fams.append(f.key)
    return fams


def heading(panel: str, groups: list[str], rule: str, pos: pd.DataFrame, rows: pd.DataFrame) -> tuple[str, str]:
    """one-line bold heading: named-type content, group IDs, sharing as the data say it"""
    p = pos.set_index("synteny_group").loc[groups]
    fams = []
    for gt in p.group_types:
        fams += [f for f in _types(gt) if f not in fams]
    named = [f for f in fs.FAMILY_ORDER if f in fams and f != "oaf"]
    genera = sorted({g for v in p.genera_positional_OAF for g in str(v).split(";") if g and g != "none"})
    if rule == "positional":                              # panels A-C: worded as Fig 2D
        if named and set(named) <= {"45w", "tso31"}:
            content = "/".join(fs.FAMILY[f].short for f in named) + " array"
        elif named:
            content = "unnamed OAF and " + "/".join(fs.FAMILY[f].short for f in named) + " type loci"
        else:
            content = "array of unnamed OAF loci"
        if genera == ["Taenia"]:
            where = r"shared among $\mathbfit{Taenia}$ species"
        elif set(genera) == {"Echinococcus", "Taenia"}:
            where = r"shared by $\mathbfit{Taenia}$ and $\mathbfit{Echinococcus}$"
        else:
            raise ValueError(f"{panel}: unexpected genera {genera}")
        return f"{content} ({panel}), {where}", ";".join(genera)
    # panels D-G
    parts = [fs.FAMILY[f].label for f in named] + (["unnamed OAF"] if "oaf" in fams else [])
    content = ", ".join(parts) + " loci" if len(parts) > 1 else (
        f"{parts[0]} loci" if parts[0] != "unnamed OAF" else "unnamed OAF loci")
    if any(f in ("eg95", "oncb") for f in named) and set(rows.tag) - {"egra", "emul", "htae"}:
        raise ValueError(f"{panel}: EG95 / oncB type outside its genus")
    sp = sorted({s for v in p.taenia_species_positional_OAF for s in str(v).split(";") if s and s != "none"})
    if sp and len(sp) == 1:
        tag = next(t for t in rows.tag if fs.species_entry(t).short == sp[0])
        where = "positional evidence in " + fs.species(tag, bold=True) + " only"
    elif not genera and set(rows.evidence) == {"projection_only"}:
        where = "projection only, no positional evidence"
    else:
        raise ValueError(f"{panel}: sharing not covered by the heading rule ({sp}, {genera})")
    return f"{content} ({panel}); {where}", ";".join(genera) if genera else "none"


def draw_panel(ax, d: pd.DataFrame) -> list[dict]:
    rows_d = d[d.feature == "row"].sort_values("row")
    rows, recs = [], []
    for r in rows_d.itertuples():
        f = d[(d.row == r.row) & (d.feature != "row")]
        anc = f[f.feature == "anchor gene"]
        loc = f[f.feature == "family locus"]
        gen = f[f.feature == "gene in the interval"]
        seq = fs.ASSEMBLY[r.tag].label if r.tag in fs.ASSEMBLY else r.sequence   # T. solium: the assembly
        rows.append(fs.ArrayRow(r.tag, seq, int(r.win_start), int(r.win_end), reversed=bool(r.reversed),
                                anchors=[(a.start + a.end) / 2 for a in anc.itertuples()],
                                loci=[(int(x.start), int(x.end), x.family) for x in loc.itertuples()],
                                other_genes=[(int(x.start), int(x.end)) for x in gen.itertuples()]))
    links = []
    for i in range(len(rows) - 1):
        a = d[(d.row == i) & (d.feature == "anchor gene")]
        b = d[(d.row == i + 1) & (d.feature == "anchor gene")]
        for og, x in a.groupby("orthogroup"):
            for p in x.itertuples():
                for q in b[b.orthogroup == og].itertuples():
                    links.append((i, (p.start + p.end) / 2, i + 1, (q.start + q.end) / 2))
                    recs.append(dict(feature="link", orthogroup=og, row=i, row_to=i + 1))
    iv = d[d.feature == "bracketed interval"]
    interval = None
    if len(iv):
        v = iv.iloc[0]
        interval = (int(v.row), int(v.start), int(v.end), f"no candidate in {fs.kb(v.interval_len_bp, 0)}")
        if int(v.n_candidates) != 0:
            raise ValueError("the bracketed interval holds a candidate: the label would be wrong")
    span_kb = max(r.end_bp - r.start_bp for r in rows) / 1e3
    bar = max(b for b in SCALE_BARS_KB if b <= span_kb / 4)
    fs.array_plot(ax, rows, links, scale_bar_bp=int(bar * 1000), interval=interval)
    # scale bar to the right end of the panel (the interval label lies under the band, at the left)
    lab = fs.kb(int(bar * 1000), 0)
    for ln in ax.lines:
        xs = ln.get_xdata()
        if len(xs) == 2 and ln.get_linewidth() == 1.0 and abs((xs[1] - xs[0]) - bar) < 1e-9:
            ln.set_xdata([span_kb - bar, span_kb])
    for t in ax.texts:
        if t.get_text() == lab and hasattr(t, "xy"):
            t.xy = (span_kb, t.xy[1])
            t.set_ha("right")
    # evidence class at the right of every row (number of anchor genes in brackets; heading once, panel A)
    trl = blended_transform_factory(ax.transAxes, ax.transData)
    for r in rows_d.itertuples():
        word = EVIDENCE_WORD[r.evidence]
        n = int(r.shared_anchors)
        txt = f"{word} ({n})" if r.evidence not in ("reference", "projection_only") else word
        ax.annotate(txt, (1, r.row), xycoords=trl, xytext=(4, 0), textcoords="offset points", ha="left",
                    va="center", color=fs.N700)
    recs.append(dict(feature="scale bar", scale_bar_kb=bar))
    return recs


def main():
    fs.use()
    d = figio.load("fig_s6_synteny_rows")
    pos = figio.load("synteny_groups_positional")
    out = figio.outdir()
    panels = list(dict.fromkeys(d.panel))
    n_rows = [int((d[d.panel == p].feature == "row").sum()) for p in panels]
    height = int(5 * -(-(sum(n * ROW_MM for n in n_rows) + len(panels) * PANEL_EXTRA_MM + KEY_MM) // 5))
    fig, axs = fs.figure(fs.W2, height, rows=len(panels), height_ratios=[n + 0.5 for n in n_rows])
    recs = []
    for k, (ax, p) in enumerate(zip(axs, panels)):
        dp = d[d.panel == p]
        groups = str(dp.groups.iloc[0]).split(";")
        rule = dp.row_rule.iloc[0]
        head, genera = heading(p, groups, rule, pos, dp[dp.feature == "row"])
        r = draw_panel(ax, dp)
        fs.row_heading(ax, head)
        if k == 0:
            tr = ax.transAxes + ScaledTranslation(4 / 72, 2 / 72, fig.dpi_scale_trans)
            ax.text(1, 1, "evidence (anchor genes)", transform=tr, ha="left", va="bottom", color=fs.N700)
        recs += [dict(x, panel=p) for x in r]
        recs.append(dict(panel=p, feature="heading", heading=head, genera_positional=genera))
    fams = [f for f in fs.FAMILY_ORDER if f in set(d.family.dropna())]
    handles = [Line2D([], [], linestyle="none", marker="|", markersize=7, markeredgecolor=fs.INK,
                      markeredgewidth=fs.LW_AXIS, label="anchor gene"),
               Line2D([], [], color=fs.N300, linewidth=fs.LW_HAIR, label="same orthogroup"),
               Rectangle((0, 0), 1, 1, facecolor=fs.N300, edgecolor="none", linewidth=0, label="gene in the interval"),
               Rectangle((0, 0), 1, 1, facecolor=fs.tint(fs.BLUE, 0.25), edgecolor="none", linewidth=0,
                         label="bracketed interval")]
    for f in fams:
        if f == "tso31" and "45w" in fams:
            continue
        if f == "45w" and "tso31" in fams:
            handles.append(Rectangle((0, 0), 1, 1, **fs.FAMILY["45w"].patch_kw(), label="45W/Tso31 type"))
        else:
            handles.append(fs.family_handle(f))
    fs.legend(fig, handles, ncol=5, where="lower center")
    letters = fs.panel_letters(list(axs))
    x0 = min(t.get_position()[0] for t in letters)            # one left edge for all letters
    for t in letters:
        t.set_x(x0)
    plotted = pd.concat([d.assign(panel_letter=d.panel.map({p: "ABCDEFG"[i] for i, p in enumerate(panels)})),
                         pd.DataFrame(recs)], ignore_index=True)
    fs.save(fig, FIG, data=plotted, outdir=out, colour_scale="FAMILY")
    figio.report(FIG)


if __name__ == "__main__":
    figio.main_guard(main, FIG)
