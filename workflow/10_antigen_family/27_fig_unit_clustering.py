#!/usr/bin/env python3
"""Figure E: family-agnostic clustering of FnIII-like units (R1-02).
A  t-SNE embedding (23_unit_clustering.py, seed 1) of all 6,068 units; colour =
   final reference class (24_*: outgroup-free single-linkage components; receptor-type generic units marked); named prototypes marked.
B  bottleneck (single-linkage join) bit score between named unit types and generic FnIII.
C  single-linkage threshold series: units in the component(s) containing OAF-type prototypes and
   oncA, split taeniid / non-taeniid.
Inputs: figE_fn3_unit_clustering_data.tsv, fn3_type_bottlenecks.tsv, fn3_unit_clusters.tsv,
        data/antigen_family/r1/reference/cluster_derived_classes.tsv
Output: results/antigen_family/figE_fn3_unit_clustering.{pdf,png} (+ figE_panelC_data.tsv)
Run: nice -n 10 python3 -I workflow/10_antigen_family/27_fig_unit_clustering.py
"""
import sys
import os
from pathlib import Path
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
# working roots (override for a clean re-run: R1_WORKDIR, R1_RESULTS)
R1 = Path(os.environ.get("R1_WORKDIR", ROOT / "data/antigen_family/r1"))
RESDIR = Path(os.environ.get("R1_RESULTS", ROOT / "results/antigen_family"))
sys.path.insert(0, str(ROOT / "workflow/10_antigen_family"))
import figstyle as fs  # noqa: E402
import matplotlib.pyplot as plt  # noqa: E402

RES = RESDIR
TAENIID = ["tsol_wbps", "tsol_gb", "tsag", "tasi", "tmul", "htae", "emul", "egra"]
COL = {"OAF": "#257de0", "oncA_like": "#f47230", "receptor_type_oncA_related": "#f2a600", "generic_FnIII": "#c4c4c4"}
LAB = {"OAF": "OAF (outgroup-free component, L = 31.8 bits)", "oncA_like": "oncA-like (outgroup-free components)",
       "receptor_type_oncA_related": "generic, receptor-type (MCL cluster shared with oncA)", "generic_FnIII": "other generic FnIII units"}
TYPES = ["18K", "16K", "45W_d1", "45W_d2", "Tso31_d1", "Tso31_d2", "EG95", "oncB", "oncA", "generic_FN1", "generic_TTN"]


def main():
    fs.setup()
    D = pd.read_csv(RES / "figE_fn3_unit_clustering_data.tsv", sep="\t")
    G = pd.read_csv(R1 / "reference/catalogue_unit_classes.tsv", sep="\t").set_index("unit_id")
    D["cls"] = D.unit_id.map(G.ref_class)
    D.loc[D.unit_id.map(G.generic_subtype) == "receptor_type_oncA_related", "cls"] = "receptor_type_oncA_related"
    fig = plt.figure(figsize=(7.2, 7.4))
    ax = fig.add_axes([0.02, 0.42, 0.56, 0.56])
    for c in ["generic_FnIII", "receptor_type_oncA_related", "oncA_like", "OAF"]:
        h = D[D.cls == c]
        ax.scatter(h.x, h.y, s=3 if c == "generic_FnIII" else 5, c=COL[c], lw=0, label=f"{LAB[c]} (n={len(h)})",
                   rasterized=True, zorder=1 if c == "generic_FnIII" else 2)
    nm = D[D.named_type.notna() & ~D.named_type.fillna("").str.startswith("generic")]
    ax.scatter(nm.x, nm.y, s=16, facecolor="none", edgecolor=fs.TEXT, lw=0.8, zorder=3, label="named prototype unit")
    lab = nm.groupby("named_type")[["x", "y"]].mean()
    for t, r in lab.iterrows():
        ax.annotate(t, (r.x, r.y), xytext=(4, 3), textcoords="offset points", fontsize=6, color=fs.TEXT)
    gen = D[D.named_type.isin(["generic_FN1", "generic_TTN"])]
    ax.scatter(gen.x, gen.y, s=8, marker="x", c=fs.TEXT2, lw=0.6, zorder=3, label="human FN1 / titin units")
    ax.set_xticks([]); ax.set_yticks([])
    for s in ax.spines.values():
        s.set_visible(False)
    ax.legend(loc="lower left", fontsize=6, markerscale=2, bbox_to_anchor=(0, -0.02))
    ax.set_title("A  t-SNE embedding of unit-unit distances (1 - bits/min self-bits), all FnIII-like units", loc="left", fontsize=8)
    # B heatmap
    B = pd.read_csv(RES / "fn3_type_bottlenecks.tsv", sep="\t")
    M = B.pivot(index="type_a", columns="type_b", values="bottleneck_bits").reindex(index=TYPES, columns=TYPES).astype(float)
    axb = fig.add_axes([0.66, 0.52, 0.32, 0.38])
    im = axb.imshow(M.values, cmap="Blues", vmin=20, vmax=90)
    axb.set_xticks(range(len(TYPES))); axb.set_xticklabels(TYPES, rotation=90, fontsize=6)
    axb.set_yticks(range(len(TYPES))); axb.set_yticklabels(TYPES, fontsize=6)
    for i in range(len(TYPES)):
        for j in range(len(TYPES)):
            v = M.values[i, j]
            if np.isfinite(v):
                axb.text(j, i, f"{v:.0f}", ha="center", va="center", fontsize=5, color="white" if v > 65 else fs.TEXT)
    cb = fig.colorbar(im, ax=axb, fraction=0.04, pad=0.02); cb.set_label("bottleneck bits", fontsize=6); cb.ax.tick_params(labelsize=6)
    axb.set_title("B  single-linkage join level (bits)", loc="left", fontsize=8)
    # C threshold series
    A = pd.read_csv(RES / "fn3_unit_clusters.tsv", sep="\t")
    rows = []
    for col in [c for c in A.columns if c.startswith("single_linkage_")]:
        th = int(col.split("_")[2].replace("bits", ""))
        for grp, types in [("OAF types", ["18K", "16K", "45W_d1", "45W_d2", "Tso31_d1", "Tso31_d2", "EG95", "oncB"]), ("oncA", ["oncA"])]:
            ids = set(A[A.named_type.isin(types)][col])
            h = A[A[col].isin(ids)]
            rows.append(dict(threshold_bits=th, group=grp, n_taeniid_units=int(h.tag.isin(TAENIID).sum()),
                             n_nontaeniid_units=int((~h.tag.isin(TAENIID) & ~h.tag.str.startswith("ref_")).sum()),
                             n_components=len(ids)))
    P = pd.DataFrame(rows)
    P.to_csv(RES / "figE_panelC_data.tsv", sep="\t", index=False)
    axc = fig.add_axes([0.09, 0.06, 0.86, 0.27])
    for grp, c in [("OAF types", COL["OAF"]), ("oncA", COL["oncA_like"])]:
        h = P[P.group == grp]
        axc.plot(h.threshold_bits, h.n_taeniid_units, "-o", c=c, lw=2, ms=4, label=f"{grp}: taeniid units")
        axc.plot(h.threshold_bits, h.n_nontaeniid_units, "--o", c=c, lw=2, ms=4, mfc="white", label=f"{grp}: non-taeniid units")
    axc.set_yscale("symlog", linthresh=10); axc.set_xlabel("single-linkage threshold (phmmer bits, fixed Z)")
    axc.set_ylabel("units in component(s)\ncontaining the prototypes")
    axc.legend(fontsize=6, ncol=2); axc.grid(axis="y", color=fs.GRID, lw=0.5)
    axc.set_title("C  component content vs threshold", loc="left", fontsize=8)
    fs.save(fig, RES / "figE_fn3_unit_clustering")


if __name__ == "__main__":
    main()
