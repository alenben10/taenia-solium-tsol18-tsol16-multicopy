#!/usr/bin/env python3
"""(stage_taeniids): stage of transcription of the OAF types in three other taeniids.

A  TPM summed over the gene models of each type, per stage library of T. multiceps, E. multilocularis and
   E. granulosus (rows: 18K, 16K, 45W, Tso31 for Taenia; EG95 for Echinococcus; 'divergent, nearest type', 'OAF,
   unnamed' and 'mixed' pooled; S-028). Columns: the stage libraries in the word-exact vocabulary of consistency_rules
   section 5 (45-degree heads at 7-mm pitch), 'n = k' libraries under each column, libraries containing eggs and
   libraries with a low mapping rate marked, species brackets below. Log colour on one bar; cell numerals of at most
   four characters; 0 = measured zero; the excluded E. multilocularis run hatched; a type outside its genus (or a
   class without a gene model in the species) marked not applicable. Right: split or disrupted gene models per row
   (k/n of the models summed), the caveat of the per-gene view.
Inputs (figio): fig8_type_sums.
"""
import os
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from matplotlib.patches import Rectangle  # noqa: E402
from matplotlib.transforms import ScaledTranslation  # noqa: E402

import figio  # noqa: E402
import figstyle as fs  # noqa: E402
from figstyle import geometry as G  # noqa: E402
from figstyle import semantics as S  # noqa: E402
import stage_draw as SD  # noqa: E402

FIG_KEY = "stage_taeniids"
FIG_ID = figio.product_id(FIG_KEY)
FIG = FIG_ID
HEIGHT_MM = 105
COMP = ["tmul", "emul", "egra"]
ROWS = ["18k", "16k", "45w", "tso31", "eg95", "divergent", "oaf", "mixed"]
CELL_W, CELL_H = 7.5, 4.5
QUANTITY = "Summed\nTPM"


def row_label(rc):
    if rc == "divergent":
        return "divergent, nearest type"
    return fs.names.FAMILY[rc].label


def main():
    fs.use()
    d = figio.load("fig8_type_sums")
    out = figio.outdir()

    cols = d.drop_duplicates(["species_tag", "stage"])[["species_tag", "stage", "stage_label", "n_libraries",
                                                       "contains_eggs", "low_mapping", "excluded_run"]]
    cols = pd.concat([cols[cols.species_tag == t].assign(
        _o=cols[cols.species_tag == t].stage.map([s.value for s in S.stages(t)].index)).sort_values("_o")
        for t in COMP], ignore_index=True)
    cols["column_order"] = range(len(cols))
    d = d.merge(cols[["species_tag", "stage", "column_order"]], on=["species_tag", "stage"])
    d["row_order"] = d.row_class.map(ROWS.index)
    V = d.pivot_table(index="row_order", columns="column_order", values="log10_summed_tpm_plus_1",
                      dropna=False).reindex(index=range(len(ROWS)), columns=range(len(cols))).to_numpy(float)
    state = d.pivot_table(index="row_order", columns="column_order", values="state", aggfunc="first").reindex(
        index=range(len(ROWS)), columns=range(len(cols)))
    raw = d.pivot_table(index="row_order", columns="column_order", values="summed_tpm", dropna=False).reindex(
        index=range(len(ROWS)), columns=range(len(cols))).to_numpy(float)
    na = (state.isin(["not applicable", "no gene model"])).to_numpy()
    excl = (state == "excluded run").to_numpy()

    fig, _ = fs.figure(fs.W2, HEIGHT_MM, rows=0)
    pg = SD.Page(fig, HEIGHT_MM)
    left, top = 41.0, 45.5
    ax = pg.axes(left, top, CELL_W * len(cols), CELL_H * len(ROWS))
    vmax = float(np.nanmax(V))
    sc = fs.scale(fig, QUANTITY, 0.0, vmax)
    V2 = np.where(excl, np.nan, V)
    fs.heatmap(ax, V2, norm=sc, annotate=False, missing=excl, not_applicable=na)
    d["cell_text"] = ""
    for r in range(V.shape[0]):
        for c in range(V.shape[1]):
            if np.isfinite(V[r, c]) and not na[r, c] and not excl[r, c]:
                txt = fs.text.compact_num(raw[r, c]) if (raw[r, c] == 0 or raw[r, c] >= 0.05) else "<0.1"
                fc = fs.palette.SEQ_ANCHORS[0] if raw[r, c] == 0 else sc.colour(V[r, c])
                t = ax.text(c + 0.5, r + 0.5, txt, ha="center", va="center_baseline",
                            color=fs.N700 if raw[r, c] == 0 else fs.text_on(fc), zorder=4)
                t._fs_in_cell = True
                d.loc[(d.row_order == r) & (d.column_order == c), "cell_text"] = txt
    ax.set_yticks(np.arange(len(ROWS)) + 0.5)
    ax.set_yticklabels([row_label(r) for r in ROWS])
    # type strip: the type colour; the pooled divergent row as stacked tints of the types that contribute
    tr = G.x_points_from_axes(ax, 0.0)
    w_pt, g_pt = 2.5 / 25.4 * 72, 1.5 / 25.4 * 72
    for i, rc in enumerate(ROWS):
        if rc == "divergent":
            contrib = sorted({c for s in d[d.row_class == rc].contributing_classes.dropna() for c in str(s).split(";")
                              if c}, key=SD.strip_rank)
            seen, tints = set(), []
            for c in contrib:
                if S.family_of(c).colour not in seen:
                    seen.add(S.family_of(c).colour)
                    tints.append(c)
            h = 0.84 / len(tints)
            for j, c in enumerate(tints):
                fs.family_cell(ax, -(g_pt + w_pt), i + 0.08 + j * h, w_pt, h * 0.9, c, transform=tr, clip_on=False)
        else:
            fs.family_cell(ax, -(g_pt + w_pt), i + 0.08, w_pt, 0.84, rc, transform=tr, clip_on=False)
    ax.tick_params(axis="y", pad=2 + g_pt + w_pt + 1.5)
    # column heads, n, marks, species brackets
    fs.column_heads(ax, np.arange(len(cols)) + 0.5, cols.stage_label.tolist(), top=True, rotate=True)
    trb = G.y_points_from_axes(ax, 0.0)
    line = SD.LINE_MM / 25.4 * 72
    y_n, y_egg, y_low = -0.5 * line - 1.0, -1.5 * line - 1.0, -2.5 * line - 1.0
    for c, r in cols.iterrows():
        ax.text(c + 0.5, y_n, fs.n_label(int(r.n_libraries)), transform=trb, ha="center", va="center")
        if r.contains_eggs:
            ax.plot([c + 0.5], [y_egg], transform=trb, marker="o", markersize=3.2, color=fs.INK, linestyle="none",
                    clip_on=False)
        if r.low_mapping:
            ax.plot([c + 0.5], [y_low], transform=trb, marker="o", markersize=3.6, markerfacecolor=fs.WHITE,
                    markeredgecolor=fs.INK, markeredgewidth=0.75, linestyle="none", clip_on=False)
    for y, txt in ((y_egg, "library contains eggs"), (y_low, "low mapping rate")):
        ax.text(-(g_pt + w_pt) - 2.0, y, txt, transform=G.pt_transform(fig) + ScaledTranslation(
            0, 0, ax.transAxes), ha="right", va="center")
    y_sp = -3.0 * line - 3.5
    for a, b, tag in SD.runs(cols.species_tag.tolist()):
        x0, x1 = a + 0.08, b + 1 - 0.08
        ax.plot([x0, x0, x1, x1], [y_sp + 1.5, y_sp, y_sp, y_sp + 1.5], transform=trb, color=fs.INK,
                linewidth=fs.LW_AXIS, solid_joinstyle="miter", clip_on=False)
        t = ax.text((x0 + x1) / 2, y_sp - 1.5 - 7.0, S.species_entry(tag).short, transform=trb, ha="center",
                    va="baseline")                     # one baseline for the three names (QA editor)
        fs.text.italic_text(t, bold=True)
    # split or disrupted gene models per row (k/n over the models summed)
    agg = d[d.state == "value"].groupby(["row_class", "species_tag"]).agg(
        n=("n_models_in_tpm_matrix", "max"), k=("n_models_split_or_disrupted", "max")).groupby("row_class").sum()
    trr = G.x_points_from_axes(ax, 1.0)
    xs = 2.5 / 25.4 * 72
    ax.text(xs, 2.0, "split or\ndisrupted", transform=G.pt_transform(fig) + ScaledTranslation(
        1.0, 1.0, ax.transAxes), ha="left", va="bottom")
    d["split_k"] = d.row_class.map(agg.k).fillna(0).astype(int)
    d["split_n"] = d.row_class.map(agg.n).fillna(0).astype(int)
    for i, rc in enumerate(ROWS):
        if rc in agg.index:
            ax.text(xs, i + 0.5, fs.frac(int(agg.k[rc]), int(agg.n[rc])), transform=trr, ha="left", va="center")
    ticks, labs = SD.log_ticks(vmax, ticks=(0, 10, 100, 1000, 10000))
    sc.colourbar(fig, ax, ticks=ticks, tick_labels=labs, length_mm=28.0, at_mm=(17.0, -16.0),
                 at_from=(1.0, 1.0))
    # key of the cell states, below the species brackets
    kax = pg.key_axes(2.0, HEIGHT_MM - 5.5, 166.0, 4.5, of=ax)
    xs_ = [0.0, 40.0, 88.0]
    yc = SD.LINE_MM / 2
    kax.add_patch(Rectangle((xs_[0], yc - 1.4), 4.0, 2.8, facecolor=fs.palette.SEQ_ANCHORS[0], edgecolor=fs.N300,
                     linewidth=fs.LW_HAIR))
    kax.text(xs_[0] + 2.0, yc, "0", ha="center", va="center_baseline", color=fs.N700)
    kax.text(xs_[0] + 5.6, yc, "measured zero (TPM 0)", ha="left", va="center")
    kax.add_patch(Rectangle((xs_[1], yc - 1.4), 4.0, 2.8, **S.CELL_STATES["not_assessed"].patch_kw()))
    kax.text(xs_[1] + 5.6, yc, "excluded run: not assessed", ha="left", va="center")
    kax.plot([xs_[2] + 1.4, xs_[2] + 2.6], [yc, yc], color=fs.N500, linewidth=fs.LW_AXIS, solid_capstyle="butt")
    kax.text(xs_[2] + 5.6, yc, "not applicable", ha="left", va="center")          # reason: legend
    if (d.summed_tpm.between(0, 0.05, inclusive="neither")).any():
        fs.declare_number(0.1, source="display floor of the cell numerals: a summed TPM above 0 and below 0.05 is "
                          "printed '<0.1' (value in the plotted data)")
    # one panel: no panel letter (a letter names a panel; single-panel figures carry none in this set)

    plotted = d.assign(panel="A")
    if os.environ.get("FIG_PREVIEW"):
        fig.savefig(os.environ["FIG_PREVIEW"], dpi=300)
    fs.save(fig, FIG, data=plotted, outdir=out, colour_scale="FAMILY")
    figio.report(FIG)


if __name__ == "__main__":
    figio.main_guard(main, FIG)
