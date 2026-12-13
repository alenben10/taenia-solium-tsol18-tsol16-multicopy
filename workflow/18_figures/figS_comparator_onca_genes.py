#!/usr/bin/env python3
"""(s_comparator_onca_genes): per-gene TPM of the oncA-like FnIII group models (oncA-like units only) of three
comparator taeniids per stage library (the oncA-like blocks of the old comparator supplement; A-090).

Blocks: T. multiceps in two rows of equal length (columns 2.2 mm); E. multilocularis; E. granulosus; 8 mm between
species; every block headed 'oncA-like FnIII group' with the species (A-090). The mixed models are in s_comparator_oaf_genes. Rows: stage libraries in the word-exact
vocabulary (consistency_rules 5), 'n = k' at the right, the excluded run hatched. Columns: gene models ordered by type
(frozen membership, genus rule), then by the stage of their maximum. The type strip (one class) is kept for the
common grammar; no bracket heads. ONE colour scale (log10(mean TPM + 1), 0 to the largest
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

FIG_KEY = "s_comparator_onca_genes"
FIG_ID = figio.product_id(FIG_KEY)
FIG = FIG_ID
HEIGHT_MM = 140
CELL_W = 2.2
CELL_W_ECHINO = 4.0                 # fewer models: wider columns, so that the type heads fit
LEFT = 58.5
QUANTITY = "Mean TPM"
SETS = ["oncA_like"]


def blocks_of(x):
    """(tag, genes of the block, part) in drawing order; T. multiceps in two rows of equal length"""
    out = []
    for tag in SD.COMP:
        d = x[x.species_tag == tag]
        if tag == "tmul":
            stages = [s.value for s in S.stages(tag) if s.value in set(d.stage)]
            genes, _P = SD.order_genes(d, stages)
            h = (len(genes) + 1) // 2
            out += [(tag, d[d.gene_id.isin(genes[:h])], "first row"), (tag, d[d.gene_id.isin(genes[h:])], "second row")]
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
        heading = "oncA-like FnIII group, " + fs.text.species(tag, bold=True) + (
            " (continued)" if part == "second row" else "")
        ax, bottom, ht = SD.comparator_block(pg, d, tag, genes, P, sc, names, LEFT, top,
                                             CELL_W if tag == "tmul" else CELL_W_ECHINO, heading=heading,
                                             brackets=False)
        ht.set_fontweight("bold")
        axes.append(ax)
        sub = d.copy()
        sub["block"] = f"oncA-like FnIII group, {sp}" + (f", {part}" if part else "")
        sub["column_order"] = sub.gene_id.map({g: i for i, g in enumerate(genes)})
        sub["row_order"] = sub.stage.map({s: i for i, s in enumerate(stages)})
        rows.append(sub)
        top = bottom
        prev_tag = tag
    for ax in axes[1:]:
        fs.subpanel(ax, of=axes[0])
    ticks, labs = SD.log_ticks(vmax, ticks=(0, 10, 100, 1000, 10000))
    sc.colourbar(fig, axes[2], ticks=ticks, tick_labels=labs, length_mm=24.0, at_mm=(30.0, -8.0),
                 at_from=(1.0, 1.0))
    # key of the cell states under the last block
    kax = pg.key_axes(2.0, top + 3.0, 166.0, 4.0, of=axes[0])
    yc = SD.LINE_MM / 2
    kax.add_patch(Rectangle((0.0, yc - 1.4), 3.2, 2.8, facecolor=fs.palette.SEQ_ANCHORS[0], edgecolor=fs.N300,
                            linewidth=fs.LW_HAIR))
    kax.text(4.8, yc, "0 TPM", ha="left", va="center")
    kax.add_patch(Rectangle((22.0, yc - 1.4), 3.2, 2.8, **S.CELL_STATES["not_assessed"].patch_kw()))
    kax.text(26.8, yc, "excluded run", ha="left", va="center")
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
