#!/usr/bin/env python3
"""Figure S (thresholds): (A) best bit score to core-family seeds vs best bit score to generic
FnIII background, every proteome protein with a profile hit (E <= 1); (B) best subfamily-HMM
score by category; (C) jackhmmer drift. Plotted data: results/antigen_family/fig_specificity_data.tsv"""
import sys
from pathlib import Path
import numpy as np, pandas as pd
sys.path.insert(0, str(Path(__file__).parent))
import figstyle as fs
import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parents[2]; RES = ROOT / "results/antigen_family"
fs.setup()
d = pd.read_csv(RES / "profile_specificity.tsv", sep="\t", index_col=0)
d = d[(d.best_subfamily_E <= 1) | (d.fn3dom_seq_E <= 1)].copy()
cat_col = {"OAF core family": "#257de0", "oncA-like (separate group)": fs.COL["oncA-like"],
           "profile hit, closer to generic FnIII": "#f47230", "generic FnIII (Pfam fn3 GA)": fs.COL["generic"],
           "other": fs.COL["other"]}
d[["tag", "length", "best_subfamily_hmm", "best_subfamily_bits", "best_subfamily_E", "best_core_bits", "best_oncA_bits",
   "best_background_bits", "category"]].to_csv(RES / "fig_specificity_data.tsv", sep="\t")
fig, ax = plt.subplots(1, 3, figsize=(11, 4.2), gridspec_kw=dict(width_ratios=[1.2, 1, 1]))
a = ax[0]
for c in ["other", "generic FnIII (Pfam fn3 GA)", "profile hit, closer to generic FnIII", "oncA-like (separate group)", "OAF core family"]:
    x = d[d.category == c]
    a.scatter(x.best_background_bits.clip(lower=1), x.best_core_bits.clip(lower=1), s=9, c=cat_col[c],
              edgecolors="white", linewidths=0.3, label=f"{c} (n={len(x)})", zorder=3)
m = 600
a.plot([1, m], [1, m], color=fs.TEXT2, lw=0.8, ls="--", zorder=1)
a.set_xscale("log"); a.set_yscale("log"); a.set_xlim(1, m); a.set_ylim(1, m)
a.set_xlabel("best bits vs generic FnIII background\n(human, pig, S. mansoni, planarians)")
a.set_ylabel("best bits vs core OAF seeds")
a.text(1.3, 300, "closer to\nOAF seeds", color=fs.TEXT2, fontsize=7); a.text(60, 1.6, "closer to generic FnIII", color=fs.TEXT2, fontsize=7)
a.legend(loc="upper left", bbox_to_anchor=(0, -0.32), fontsize=6.5, ncol=2)
a.set_title("A  reciprocal-best-hit test", loc="left", fontsize=9)
b = ax[1]
bins = np.arange(-60, 200, 5)
x1 = d[d.category == "OAF core family"]
x2 = d[d.category == "oncA-like (separate group)"]
x3 = d[d.category == "profile hit, closer to generic FnIII"]
b.hist((x3.best_core_bits - x3.best_background_bits).clip(-59, 199), bins=bins, color=cat_col["profile hit, closer to generic FnIII"], label="profile hit, closer to generic FnIII", edgecolor="white", lw=0.4)
b.hist((x2.best_core_bits - x2.best_background_bits).clip(-59, 199), bins=bins, color=cat_col["oncA-like (separate group)"], label="oncA-like: core seeds vs background", edgecolor="white", lw=0.4, alpha=0.85)
b.hist((x1.best_core_bits - x1.best_background_bits).clip(-59, 199), bins=bins, color=cat_col["OAF core family"], label="OAF core family", edgecolor="white", lw=0.4, alpha=0.9)
b.axvline(0, color=fs.TEXT, lw=0.8, ls=":"); b.axvline(20, color=fs.TEXT2, lw=0.8, ls="--")
b.text(105, b.get_ylim()[1] * 0.6, "dashed: high-confidence\nmargin >= 20 bits\ndotted: 0", fontsize=6.5, color=fs.TEXT2)
b.set_xlabel("bits(core seeds) - bits(generic FnIII)\n(values beyond axis clipped)"); b.set_ylabel("proteins (E <= 1e-5 profile hits)")
b.legend(fontsize=6.5, loc="upper left", bbox_to_anchor=(0, -0.32))
b.set_title("B  margin over generic FnIII", loc="left", fontsize=9)
c = ax[2]
j = pd.read_csv(RES / "jackhmmer_drift.tsv", sep="\t")
for q, col in [("TSOL18 (O96346)", "#257de0"), ("To45W (P19617)", "#00b894")]:
    x = j[j["query"] == q]
    c.plot(x["round"], x.n_core_family_seeds, "-o", color=col, ms=4, lw=1.5, label=f"{q}: core seeds")
    c.plot(x["round"], x.n_noncestode, "--s", color=col, ms=4, lw=1.5, label=f"{q}: non-cestode proteins")
c.set_xlabel("jackhmmer iteration"); c.set_ylabel("sequences above inclusion (E<1e-5)")
c.set_xticks([1, 2, 3, 4, 5]); c.legend(fontsize=6.5, loc="upper left", bbox_to_anchor=(0, -0.32))
c.set_title("C  iterative search drifts into generic FnIII", loc="left", fontsize=9)
fig.tight_layout()
fs.save(fig, RES / "figS_family_specificity")
print("ok")
