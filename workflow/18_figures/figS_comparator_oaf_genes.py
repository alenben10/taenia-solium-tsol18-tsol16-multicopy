#!/usr/bin/env python3
"""(s_comparator_oaf_genes): per-gene TPM of the OAF and mixed gene models of three comparator taeniids per stage
library (the per-gene view of the old stage figure, panel C; S-028, A-047, A-048, A-052, S-048).

Blocks: T. multiceps in two rows (named types and 'nearest type' models; unnamed and mixed models) so that every column
is 2.2 mm wide; E. multilocularis; E. granulosus; 8 mm between species. Rows: stage libraries in the word-exact
vocabulary (consistency_rules 5), 'n = k' at the right, the excluded run hatched. Columns: gene models ordered by type
(frozen membership, genus rule), then by the stage of their maximum. Type strip with bracket heads; published names
(EM95, EG95-1 ...) roman, 2 pt above their own strip; split or disrupted models (T. multiceps; the flag was not
assessed in the other species) marked in a row under the block. ONE colour scale (log10(mean TPM + 1), 0 to the largest
value of the figure) and one bar.
Inputs (figio): xsp_family_stage, xsp_family_calls, family_membership, tree_tips.
"""
import os
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from matplotlib.patches import Rectangle  # noqa: E402

import figio  # noqa: E402
import figstyle as fs  # noqa: E402
from figstyle import semantics as S  # noqa: E402
import stage_draw as SD  # noqa: E402

FIG_KEY = "s_comparator_oaf_genes"
FIG_ID = figio.product_id(FIG_KEY)
FIG = FIG_ID
HEIGHT_MM = 175
CELL_W = 2.2
CELL_W_ECHINO = 4.0                 # fewer models: wider columns, so that the type heads fit
LEFT = 58.5
QUANTITY = "Mean TPM"
SETS = ["OAF", "OAF_oncA_mixed"]


def blocks_of(x):
    """(tag, gene subset predicate, heading) in drawing order"""
    out = []
    for tag in SD.COMP:
        d = x[x.species_tag == tag]
        if tag == "tmul":
            first = d[d.strip_class.map(lambda c: c in SD.NAMED_ORDER or c.startswith("divergent_"))]
            second = d[~d.gene_id.isin(first.gene_id)]
            out += [(tag, first, "named types and nearest type"), (tag, second, "unnamed and mixed")]
        else:
            out.append((tag, d, None))
    return out


def main():
    fs.use()
    xs = figio.load("xsp_family_stage")
    calls = figio.load("xsp_family_calls")
    mem = figio.load("family_membership", dtype=str, keep_default_na=False)
    tips = figio.load("tree_tips")
    out = figio.outdir()

    x = SD.comparator_data(xs, mem, calls, SETS)
    names = SD.comparator_names(tips, set(map(tuple, x[["species_tag", "gene_id"]].drop_duplicates().to_numpy())))
    x["published_name_label"] = [names.get((t, g), "") for t, g in zip(x.species_tag, x.gene_id)]
    x["displayed_class"] = x.strip_class.map(lambda c: S.family_of(c).label)
    vmax = float(np.nanmax(x.log10_tpm_plus_1))
    fig, _ = fs.figure(fs.W2, HEIGHT_MM, rows=0)
    pg = SD.Page(fig, HEIGHT_MM)
    sc = fs.scale(fig, QUANTITY, 0.0, vmax)
    top, rows, axes, prev_tag = 1.5, [], [], None
    for tag, d, part in blocks_of(x):
        if prev_tag is not None:
            top += 8.0 if tag != prev_tag else 3.0
        stages = [s.value for s in S.stages(tag) if s.value in set(d.stage)]
        genes, P = SD.order_genes(d, stages)
        sp = S.species_entry(tag).short
        heading = fs.text.species(tag, bold=True) + (f", {part}" if part else "")
        ax, bottom, ht = SD.comparator_block(pg, d, tag, genes, P, sc, names, LEFT, top,
                                             CELL_W if tag == "tmul" else CELL_W_ECHINO, heading=heading)
        ht.set_fontweight("bold")
        axes.append(ax)
        sub = d.copy()
        sub["block"] = f"{sp}" + (f", {part}" if part else "")
        sub["column_order"] = sub.gene_id.map({g: i for i, g in enumerate(genes)})
        sub["row_order"] = sub.stage.map({s: i for i, s in enumerate(stages)})
        rows.append(sub)
        top = bottom
        prev_tag = tag
    for ax in axes[1:]:
        fs.subpanel(ax, of=axes[0])
    ticks, labs = SD.log_ticks(vmax, ticks=(0, 10, 100, 1000, 10000))
    sc.colourbar(fig, axes[1], ticks=ticks, tick_labels=labs, length_mm=24.0, at_mm=(13.0, -14.0),
                 at_from=(1.0, 1.0))
    # key of the cell states under the last block
    kax = pg.key_axes(2.0, top + 3.0, 166.0, 4.0, of=axes[0])
    yc = SD.LINE_MM / 2
    kax.add_patch(Rectangle((0.0, yc - 1.4), 3.2, 2.8, facecolor=fs.palette.SEQ_ANCHORS[0], edgecolor=fs.N300,
                            linewidth=fs.LW_HAIR))
    kax.text(4.8, yc, "0 TPM", ha="left", va="center")
    kax.add_patch(Rectangle((22.0, yc - 1.4), 3.2, 2.8, **S.CELL_STATES["not_assessed"].patch_kw()))
    kax.text(26.8, yc, "excluded run: not assessed", ha="left", va="center")
    kax.plot([62.0 + 1.6], [yc], marker="x", markersize=fs.MS_DENSE, markeredgewidth=fs.LW_AXIS, color=fs.INK,
             linestyle="none")
    kax.text(66.8, yc, "split or disrupted gene model: TPM not a reliable per-gene value",
             ha="left", va="center")
    # one panel: no panel letter (a letter names a panel; there is only one)
    plotted = pd.concat(rows, ignore_index=True)[
        ["block", "species_tag", "gene_id", "member_set", "family_class", "named_type_call", "nearest_named_type",
         "strip_class", "displayed_class", "published_name_label", "stage", "stage_label", "n", "stage_flag",
         "excluded", "mean_tpm", "log10_tpm_plus_1", "model_unreliable", "split_or_disrupted", "column_order",
         "row_order", "n_drawn_class", "n_members_frozen_class"]].assign(panel="A")
    if os.environ.get("FIG_PREVIEW"):
        fig.savefig(os.environ["FIG_PREVIEW"], dpi=300)
    fs.save(fig, FIG, data=plotted, outdir=out, colour_scale="FAMILY")
    figio.report(FIG)


if __name__ == "__main__":
    figio.main_guard(main, FIG)
