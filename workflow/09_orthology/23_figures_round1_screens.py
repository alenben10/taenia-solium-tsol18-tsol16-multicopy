#!/usr/bin/env python3
"""Figures for the round-1 screens (from the tables of 21_ and 22_ only; tidy .data.tsv written beside each).

fig_large_family_share.{png,pdf,data.tsv}
  A  pooled share of copies per taeniid species by size bin of Taeniidae-level (N7) HOGs, TE-derived HOGs excluded
  B  OAF and C oncA-like group: observed share per species (filled) vs the pooled share in the 50 size-matched
     N7 HOGs (open; whisker = IQR of the matched per-HOG shares)
fig_expansion_screen.{png,pdf,data.tsv}
  A  root OGs, B superfamilies (SF_strict): the 40 largest Taeniidae-restricted multi-copy units by total taeniid
     copies; C root OGs: the 30 largest units expanded in Taenia (raw counts). Colour = mostly (>= 50 % of members)
     OAF / mostly oncA-like, other secretory-majority unit, other; label = n OAF / n oncA-like members; hatched = TE-derived / te_suspect_no_domain / artefact-flagged.
Palette: categorical slots of the dataviz reference palette (validated: CVD adjacent dE >= 11.8; low-contrast
slots are relieved by direct labels and the .data.tsv tables).
"""
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

sys.path.insert(0, str(Path(__file__).resolve().parent))
import screenlib as sl  # noqa: E402

FIG = sl.RES / "figures"
SER = ["#257de0", "#f47230", "#00b894", "#f2a600", "#ee7fac", "#008a17", "#6a4ce2"]
SP_COL = dict(zip(sl.TAENIIDAE, SER))
INK, INK2, GRID, BASE, GRAY = "#191919", "#666666", "#e7e7e7", "#c2c2c2", "#b4b4b4"
BINS = [sl.BASELINE_BIN] + [b for b, _, _ in sl.SIZE_BINS]
plt.rcParams.update({"font.size": 8, "axes.edgecolor": BASE, "axes.labelcolor": INK2, "xtick.color": INK2,
                     "ytick.color": INK2, "axes.spines.top": False, "axes.spines.right": False,
                     "pdf.fonttype": 42, "svg.hashsalt": "screens", "font.family": "DejaVu Sans"})


def save(fig, name, data):
    FIG.mkdir(parents=True, exist_ok=True)
    fig.savefig(FIG / f"{name}.png", dpi=300, bbox_inches="tight", metadata={"Software": None})
    fig.savefig(FIG / f"{name}.pdf", bbox_inches="tight", metadata={"CreationDate": None, "Producer": None,
                                                                    "Creator": None})
    sl.write_tsv(data, FIG / f"{name}.data.tsv", float_format="%.5g")
    plt.close(fig)


def fig_share():
    b = pd.read_csv(sl.RES / "large_family_share_by_bin.tsv", sep="\t")
    b = b[(b.level == "N7_Taeniidae_HOG") & (b.te_filter == "excl_TE")]
    f = pd.read_csv(sl.RES / "large_family_share_focal_families.tsv", sep="\t")
    f = f[(f.unit == "whole_family(gene set)") & (f.reference == "N7_excl_TE_excl_focal") &
          f.focal_family.isin(["OAF", "oncA_like"])]
    fig = plt.figure(figsize=(7.2, 6.4))
    gs = fig.add_gridspec(2, 2, height_ratios=[1.15, 1], hspace=0.55, wspace=0.08)
    ax = fig.add_subplot(gs[0, :])
    x = np.arange(len(BINS))
    ax.axhline(1 / 7, color=GRAY, lw=1, ls=(0, (3, 3)), zorder=1)
    ax.text(len(BINS) - 0.95, 1 / 7, "parity 1/7", color=INK2, va="bottom", ha="right", fontsize=6.5)
    ends = []
    for s in sl.TAENIIDAE:
        y = b[b.species == s].set_index("size_bin").pooled_share.reindex(BINS).values
        ax.plot(x, y, color=SP_COL[s], lw=2, marker="o", ms=4, zorder=3, mec="white", mew=0.8)
        ends.append((y[-1], s))
    ends.sort()
    last = -1
    for y, s in ends:        # direct labels, nudged apart
        yy = max(y, last + 0.016)
        ax.text(x[-1] + 0.15, yy, sl.LABEL[s], color=INK, fontsize=6.5, va="center")
        last = yy
    nunits = b.drop_duplicates("size_bin").set_index("size_bin").n_units.reindex(BINS)
    ax.set_xticks(x, [f"{'1 in each species' if k == sl.BASELINE_BIN else k + ' copies'}\n(n = {n} HOGs)"
                      for k, n in zip(BINS, nunits)], fontsize=6.5)
    ax.set_xlim(-0.3, len(BINS) + 0.3)
    ax.set_ylabel("pooled share of copies")
    ax.set_xlabel("total taeniid copies per N7 (Taeniidae) HOG, TE-derived excluded")
    ax.grid(axis="y", color=GRID, lw=0.5)
    ax.set_title("A  genome-wide profile", loc="left", fontsize=8, color=INK)
    for k, (fam, ttl) in enumerate((("OAF", "B  OAF"), ("oncA_like", "C  oncA-like group"))):
        a2 = fig.add_subplot(gs[1, k])
        d = f[f.focal_family == fam].set_index("species").reindex(sl.TAENIIDAE)
        yy = np.arange(len(sl.TAENIIDAE))[::-1]
        a2.hlines(yy, d.matched_q1_share, d.matched_q3_share, color=GRAY, lw=2)
        a2.scatter(d.matched_pooled_share, yy, s=28, facecolor="white", edgecolor=SER[1], lw=1.5, zorder=3,
                   label="size-matched expectation")
        a2.scatter(d.observed_share, yy, s=28, color=SER[0], zorder=4, label="observed", edgecolor="white", lw=0.6)
        a2.set_yticks(yy, [sl.LABEL[s] for s in sl.TAENIIDAE] if k == 0 else [], fontsize=6.5)
        a2.set_xlabel("share of family copies")
        a2.grid(axis="x", color=GRID, lw=0.5)
        a2.set_xlim(0, 0.45)
        a2.set_title(f"{ttl}: {int(d.observed_total.iloc[0])} taeniid genes\nvs 50 size-matched N7 HOGs "
                     f"({int(d.matched_total_min.iloc[0])}-{int(d.matched_total_max.iloc[0])} copies)",
                     loc="left", fontsize=7, color=INK)
        if k == 1:
            a2.legend(frameon=False, fontsize=6.5, loc="lower right", title="whisker: IQR of matched HOGs",
                      title_fontsize=6)
    data = pd.concat([b.assign(panel="A"), f.assign(panel="B/C")], ignore_index=True)
    save(fig, "fig_large_family_share", data)


def fig_screen():
    U = pd.read_csv(sl.RES / "taeniid_expansion_screen_units.tsv", sep="\t", low_memory=False)
    panels = [("A  root OGs: Taeniidae-restricted multi-copy (top 40)", "root_OG", "taeniid_restricted_multicopy", 40),
              ("B  superfamilies (SF_strict): Taeniidae-restricted multi-copy (top 40)", "SF_strict",
               "taeniid_restricted_multicopy", 40),
              ("C  root OGs: expanded in Taenia, raw counts (top 30)", "root_OG", "expanded_Taenia_raw", 30)]
    fig, axes = plt.subplots(3, 1, figsize=(7.2, 7.6))
    rows = []
    for ax, (ttl, lvl, cl, k) in zip(axes, panels):
        d = U[(U.level == lvl) & (U[cl] == True)].sort_values(["total_taeniid", "unit"],  # noqa: E712
                                                                ascending=[False, True]).head(k)
        fo, fa = d.n_oaf_members / d.total_all, d.n_oncA_like_members / d.total_all
        cat = np.where(fo >= 0.5, "mostly OAF", np.where(fa >= 0.5, "mostly oncA-like",
                       np.where(d.secretory_majority, "other, secretory majority", "other")))
        colmap = {"mostly OAF": SER[1], "mostly oncA-like": SER[4], "other, secretory majority": SER[0],
                  "other": GRAY}
        flag = d.te_derived.astype(bool) | d.te_suspect_no_domain.astype(bool) | d.artefact_flag.astype(bool)
        x = np.arange(len(d))
        bars = ax.bar(x, d.total_taeniid, width=0.8, color=[colmap[c] for c in cat], edgecolor="white", lw=0.6)
        for bb, fl in zip(bars, flag):
            if fl:
                bb.set_hatch("////")
                bb.set_edgecolor("white")
        ax.set_xticks(x, d.unit.str.replace("SF:", ""), rotation=90, fontsize=5.5)
        ax.set_ylabel("total taeniid copies")
        ax.grid(axis="y", color=GRID, lw=0.5)
        ax.set_axisbelow(True)
        ax.set_title(ttl, loc="left", fontsize=8, color=INK)
        for i, r in enumerate(d.itertuples(index=False)):
            if r.n_oaf_members > 0 or r.n_oncA_like_members > 0:
                ax.text(i, r.total_taeniid, f"{int(r.n_oaf_members)}/{int(r.n_oncA_like_members)}", ha="center", va="bottom", fontsize=5.5, color=INK)
        handles = [plt.Rectangle((0, 0), 1, 1, color=c) for c in colmap.values()] + \
                  [plt.Rectangle((0, 0), 1, 1, facecolor=GRAY, hatch="////", edgecolor="white")]
        ax.legend(handles, list(colmap) + ["TE / TE-suspect / artefact flag"], frameon=False, fontsize=6,
                  ncol=5, loc="upper right")
        for r, c, fl in zip(d.itertuples(index=False), cat, flag):
            rows.append(dict(panel=ttl[:1], level=lvl, screen_class=cl, unit=r.unit, total_taeniid=r.total_taeniid,
                             n_tsol_wbps=r.n_tsol_wbps, category=c, flagged=bool(fl),
                             frac_taeniid_secretory_sp=r.frac_taeniid_secretory_sp, n_oaf_members=r.n_oaf_members,
                             n_oncA_like_members=r.n_oncA_like_members))
    axes[0].text(0.0, -0.62, "numbers above bars: OAF / oncA-like members in the unit (all species); 'mostly' = >= 50 % of members", transform=axes[0].transAxes,
                 fontsize=6, color=INK2)
    fig.tight_layout()
    save(fig, "fig_expansion_screen", pd.DataFrame(rows))


if __name__ == "__main__":
    fig_share()
    fig_screen()
