#!/usr/bin/env python3
"""`s_embedding`: embedding of all FnIII-like units (illustration only).

t-SNE of all FnIII-like units as computed by the unit clustering of the family search (not recomputed). Points by
unit class: proteome units by the rule (OAF, oncA-like, generic FnIII, unassigned), the reference units by their
reference class; the six M. corti candidate units as the undecided state (open diamonds); the 16 prototype units of
the named OAF types ringed. Key handles are the plotted artists themselves (A-055); the long class name in the key,
the short one on the plot.

Reads only registry inputs (figio). Run: cd workflow/18_figures && FIG_DRAFT=1 nice -n 10 python -B figS_embedding.py
"""
import re
import sys

from pathlib import Path  # noqa: E402
HERE = Path(__file__).resolve().parent  # workflow/18_figures (CONTRIBUTING 6.1: no machine path)
sys.path.insert(0, str(HERE))
import copy  # noqa: E402

import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from matplotlib.transforms import ScaledTranslation  # noqa: E402

import figio  # noqa: E402
import figstyle as fs  # noqa: E402

FIG_KEY = "s_embedding"
FIG_ID = figio.product_id(FIG_KEY)
FIG = FIG_ID
KEY = "s_embedding"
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
    e.loc[e.prototype_named_type.notna(), "prototype_named_type"] = [
        display_type(t) for t in e.loc[e.prototype_named_type.notna(), "prototype_named_type"]]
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
    art = {}
    for f in DRAW_ORDER:
        d = e[e.fam == f]
        if f == "unassigned":
            art[f] = fs.class_dots(ax, d.x, d.y, "unassigned", size=MS_CLOUD, zorder=2)
        else:
            art[f] = fs.dots(ax, d.x, d.y, colour=fs.FAMILY[f].colour, size=MS_CLOUD,
                             zorder=1 if f == "generic" else 2)
    p = e[e.prototype_named_type.notna()]
    (art["prototype"],) = ax.plot(p.x, p.y, linestyle="none", marker="o", markersize=fs.MS_OPEN,
                                  markerfacecolor=fs.FAMILY["oaf"].colour, markeredgecolor=fs.INK,
                                  markeredgewidth=fs.LW_CTX, zorder=4)
    c = e[e.fam == "undecided"]
    art["undecided"] = fs.class_dots(ax, c.x, c.y, "undecided", size=fs.MS_OPEN, zorder=5)
    # the six candidate units lie at one position of the embedding: say so beside the mark
    fs.direct_label(ax, float(c.x.mean()), float(c.y.mean()), fs.n_label(len(c)), dx_pt=5, secondary=True)
    # direct class labels (colour is not the only cue): under the OAF cloud, above the oncA-like cloud
    o = e[e.fam == "oaf"]
    fs.direct_label(ax, float(o.x.median()), float(o.y.min()), "OAF", dx_pt=0, dy_pt=-5, ha="center", va="top")
    a = e[e.fam == "onca"]
    fs.direct_label(ax, float(a.x.median()), float(a.y.max()), "oncA-like", dx_pt=0, dy_pt=5, ha="center",
                    va="bottom")
    ax.set_aspect("equal", adjustable="box")
    pad = 4
    ax.set_xlim(e.x.min() - pad, e.x.max() + pad)
    ax.set_ylim(e.y.min() - pad, e.y.max() + pad)
    ax.set_xticks([])
    ax.set_yticks([])
    for s in ax.spines.values():
        s.set_visible(False)
    corner_key(ax)
    return art


def handles_a(e, art):
    """key handles = copies of the plotted artists (same marker, size, fill and edge as drawn; A-055)"""
    n = e.fam.value_counts()
    assert all(n.get(k, 0) > 0 for k in ("oaf", "onca", "generic", "unassigned", "undecided"))
    labels = [("oaf", "OAF unit"), ("prototype", "prototype unit of a named type"),
              ("onca", fs.FAMILY["onca"].long), ("generic", fs.FAMILY["generic"].label),
              ("unassigned", fs.FAMILY["unassigned"].label),
              ("undecided", f"{fs.species('mcor')} units, undecided")]
    hs = []
    for k, lab in labels:
        h = copy.copy(art[k])
        h.set_data([], [])
        h.set_label(lab)
        hs.append(h)
    return hs


def display_type(code):
    f = fs.family_of(code)
    m = re.match(r"^(45W|Tso31)_(d[12])$", code)
    return f"{m.group(1)} {m.group(2)}" if m else f.label


def main():
    fs.use()
    e, perplexity, seed = data_a()
    out = figio.outdir()
    fig, _ = fs.figure(fs.W2, 125, rows=0)
    ax = fig.subplots()
    art = draw_a(ax, e)
    fs.legend(fig, handles_a(e, art), where="right", ncol=1)
    w, h = fs.axes_size_mm(ax)
    print(f"embedding: {w:.1f} x {h:.1f} mm", file=sys.stderr)
    pa = e[["unit_id", "rep_unit", "tag", "source", "class_source", "class_label", "class_display",
            "prototype_named_type", "gene_id_candidate", "x", "y"]].assign(panel="A")
    counts = e.groupby("class_display").size().rename("n_units").reset_index().assign(panel="A",
                                                                                         feature="units per class")
    meta = pd.DataFrame([dict(panel="A", feature="t-SNE of the unit clustering", tsne_perplexity=perplexity,
                              tsne_seed=seed, n_units=len(e), n_positions=int(e.groupby(["x", "y"]).ngroups))])
    plotted = pd.concat([pa, counts, meta], ignore_index=True)
    fs.save(fig, FIG, data=plotted, outdir=out, colour_scale="FAMILY")
    figio.report(FIG)


if __name__ == "__main__":
    figio.main_guard(main, FIG)
