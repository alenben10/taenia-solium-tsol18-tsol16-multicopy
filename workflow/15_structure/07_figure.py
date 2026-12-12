"""Figure: Delta by group (A), S_OAF vs S_GEN (B), envelope pLDDT by class (C).

Writes the tidy data first (results/structure/fig_structure_delta_data.tsv), then draws only from that table.
Style: workflow/10_antigen_family/figstyle.py (palette subset validated with the dataviz validator: OAF blue,
candidates orange, oncA-like purple; generic FnIII = neutral grey, strata by marker shape; groups are also named on
the axis, so colour is never the only cue).
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "10_antigen_family"))
from common import RES, SEED  # noqa: E402
import figstyle as fs  # noqa: E402
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402

U = pd.read_csv(RES / "unit_structure_scores.tsv", sep="\t")
C = pd.read_csv(RES / "calibration.tsv", sep="\t").set_index("name").value
t_hi, t_lo = float(C["t_hi"]), float(C["t_lo"])
rng = np.random.default_rng(SEED)
GEN_LAB = {"taeniid": "taeniid", "nontaeniid_cestode": "non-taeniid\ncestodes", "other_flatworm": "other\nflatworms",
           "host": "human,\npig"}
GEN_MK = {"taeniid": "o", "nontaeniid_cestode": "s", "other_flatworm": "^", "host": "D"}

# ------------------------------------------------------------------ tidy data
rows = []
conf = U[U.confident == True]  # noqa: E712
for r in conf[(conf.set == "OAF") & (conf.split == "heldout")].itertuples():
    rows.append(("A", "OAF\nheld-out", r.model_id, np.nan, r.Delta, ""))
for r in conf[conf.Delta_LOTO.notna()].itertuples():
    rows.append(("A", "OAF, own\ntype left out", r.model_id, np.nan, r.Delta_LOTO, r.named_type))
for st in GEN_LAB:
    for r in conf[(conf.set == "generic_FnIII") & (conf.split == "heldout") & (conf.stratum == st)].itertuples():
        rows.append(("A", "generic\n" + GEN_LAB[st], r.model_id, np.nan, r.Delta, st))
for r in conf[conf.set == "oncA_like"].itertuples():
    rows.append(("A", "oncA-like", r.model_id, np.nan, r.Delta, r.stratum))
for r in conf[conf.set == "candidate_primary"].itertuples():
    rows.append(("A", "M. corti\ncandidates", r.model_id, np.nan, r.Delta, r.model_id.split("__")[1]))
for r in U[(U.set == "candidate_primary") & (U.confident == False)].itertuples():  # noqa: E712
    rows.append(("A_margin", "M. corti\ncandidates", r.model_id, np.nan, np.nan,
                 f"{r.model_id.split('__')[1]}: pLDDT {r.mean_plddt_envelope:.0f} < 70, no Delta"))
grpB = {("OAF", "heldout"): "held-out OAF", ("generic_FnIII", "heldout"): "held-out generic FnIII",
        ("oncA_like", np.nan): "oncA-like", ("candidate_primary", np.nan): "M. corti candidates"}
for r in conf.itertuples():
    key = (r.set, r.split if isinstance(r.split, str) else np.nan)
    for (s, sp), lab in grpB.items():
        if r.set == s and ((isinstance(sp, str) and r.split == sp) or (not isinstance(sp, str) and not isinstance(r.split, str))):
            rows.append(("B", lab, r.model_id, r.S_GEN, r.S_OAF,
                         r.model_id.split("__")[1] if s == "candidate_primary" else ""))
setC = {"OAF": "OAF", "generic_FnIII": "generic\nFnIII", "oncA_like": "oncA-like", "candidate_primary": "M. corti\ncandidates",
        "context_candidate_gene_units": "context", "context_nontaeniid_rows": "context",
        "context_mixed_architecture": "context", "context_TsM_000955400": "context", "context_hmic_interval": "context"}
for r in U.itertuples():
    rows.append(("C", setC[r.set], r.model_id, np.nan, r.mean_plddt_envelope, r.set))
D = pd.DataFrame(rows, columns=["panel", "group", "model_id", "x", "y", "label"])
D.to_csv(RES / "fig_structure_delta_data.tsv", sep="\t", index=False, na_rep="NA")

# ------------------------------------------------------------------ draw
fs.setup()
COL = {"OAF": fs.COL["OAF18"], "cand": fs.COL["OAF16"], "onc": fs.COL["oncA-like"], "gen": fs.COL["generic"]}
fig = plt.figure(figsize=(7.2, 6.4))
gsp = fig.add_gridspec(2, 2, height_ratios=[1.15, 1], hspace=0.55, wspace=0.3)
ax = fig.add_subplot(gsp[0, :])
A = D[D.panel == "A"]
groups = list(dict.fromkeys(A.group))
for i, g in enumerate(groups):
    d = A[A.group == g]
    x = i + rng.uniform(-0.18, 0.18, len(d))
    if g.startswith("OAF\nheld-out"):
        ax.scatter(x, d.y, s=14, color=COL["OAF"], lw=0, alpha=0.85)
    elif g.startswith("OAF, own"):
        ax.scatter(x, d.y, s=14, facecolor="white", edgecolor=COL["OAF"], lw=0.9)
    elif g.startswith("generic\n"):
        ax.scatter(x, d.y, s=14, color=COL["gen"], marker=GEN_MK[d.label.iloc[0]], lw=0)
    elif g == "oncA-like":
        ax.scatter(x, d.y, s=14, color=COL["onc"], lw=0, alpha=0.85)
    else:
        xs = i + np.linspace(-0.2, 0.2, len(d))
        order = np.argsort(d.y.values)
        ax.scatter(xs, d.y.values[order], s=30, color=COL["cand"], edgecolor=fs.TEXT, lw=0.6, zorder=3)
        ys = d.y.values[order]
        ty = np.mean(ys) + (np.arange(len(ys)) - (len(ys) - 1) / 2) * 0.028   # evenly spaced label rows
        for xx, yy, lab, tyy in zip(xs, ys, d.label.values[order], ty):
            ax.annotate(lab, (xx, yy), xytext=(i + 0.42, tyy), textcoords="data", fontsize=6, va="center",
                        color=fs.TEXT, arrowprops=dict(arrowstyle="-", color=fs.TEXT2, lw=0.5))
    ax.plot([i - 0.28, i + 0.28], [np.median(d.y)] * 2, color=fs.TEXT, lw=1.2)
for t, lab in [(t_hi, f"t_hi = {t_hi:.3f}"), (t_lo, f"t_lo = {t_lo:.3f}")]:
    ax.axhline(t, color=fs.TEXT2, lw=0.8, ls="--", zorder=0)
    ax.text(-0.45, t, lab, fontsize=6.5, color=fs.TEXT2, va="bottom", ha="left")
ax.axhline(0, color=fs.GRID, lw=0.8, zorder=0)
ax.set_xticks(range(len(groups))); ax.set_xticklabels(groups, fontsize=6.8)
ax.set_xlim(-0.5, len(groups) + 0.35)
ax.set_ylabel("Delta = S_OAF - S_GEN (TM-score)")
marg = D[D.panel == "A_margin"]
if len(marg):
    ax.text(1.0, 1.02, "not plotted: " + "; ".join(marg.label), transform=ax.transAxes, fontsize=6.3,
            color=fs.TEXT2, ha="right", va="bottom")
ax.text(-0.06, 1.04, "A", transform=ax.transAxes, fontsize=10, fontweight="bold", va="bottom")

axb = fig.add_subplot(gsp[1, 0])
B = D[D.panel == "B"]
sty = {"held-out OAF": dict(color=COL["OAF"], s=12, lw=0), "held-out generic FnIII": dict(color=COL["gen"], s=12, lw=0),
       "oncA-like": dict(color=COL["onc"], s=12, lw=0),
       "M. corti candidates": dict(color=COL["cand"], s=26, edgecolor=fs.TEXT, lw=0.6, zorder=3)}
for g, st in sty.items():
    d = B[B.group == g]
    axb.scatter(d.x, d.y, label=g, **st)
lo_, hi_ = 0.45, 1.08   # headroom above the data for the legend
axb.plot([lo_, hi_], [lo_, hi_], color=fs.TEXT2, lw=0.8, ls=":")
axb.set_xlim(lo_, hi_); axb.set_ylim(lo_, hi_); axb.set_aspect("equal")
axb.set_xlabel("S_GEN (top-5 TM, generic ref.)"); axb.set_ylabel("S_OAF (top-5 TM, OAF ref.)")
axb.legend(fontsize=6.0, loc="upper right", handletextpad=0.2, borderaxespad=0.1, labelspacing=0.3)
axb.set_xticks([0.5, 0.6, 0.7, 0.8, 0.9, 1.0]); axb.set_yticks([0.5, 0.6, 0.7, 0.8, 0.9, 1.0])
axb.text(-0.2, 1.04, "B", transform=axb.transAxes, fontsize=10, fontweight="bold", va="bottom")

axc = fig.add_subplot(gsp[1, 1])
Cd = D[D.panel == "C"]
cg = ["OAF", "generic\nFnIII", "oncA-like", "M. corti\ncandidates", "context"]
cc = [COL["OAF"], COL["gen"], COL["onc"], COL["cand"], fs.COL["other"]]
for i, (g, col) in enumerate(zip(cg, cc)):
    d = Cd[Cd.group == g]
    x = i + rng.uniform(-0.2, 0.2, len(d))
    kw = dict(edgecolor=fs.TEXT, lw=0.6) if g.startswith("M. corti") else dict(lw=0)
    axc.scatter(x, d.y, s=10 if not g.startswith("M.") else 22, color=col, **kw)
    axc.plot([i - 0.28, i + 0.28], [np.median(d.y)] * 2, color=fs.TEXT, lw=1.2)
    nconf = (d.y >= 70).sum()
    axc.text(i, 101, f"{nconf}/{len(d)}", ha="center", fontsize=6.3, color=fs.TEXT2)
axc.axhline(70, color=fs.TEXT2, lw=0.8, ls="--", zorder=0)
axc.set_xticks(range(len(cg))); axc.set_xticklabels(cg, fontsize=6.8)
axc.set_ylim(20, 106); axc.set_ylabel("mean pLDDT over envelope")
axc.text(-0.2, 1.04, "C", transform=axc.transAxes, fontsize=10, fontweight="bold", va="bottom")
fs.save(fig, str(RES / "fig_structure_delta"))
print("figure written")
