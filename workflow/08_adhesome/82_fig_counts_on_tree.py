#!/usr/bin/env python
"""Figure: counts on the species tree (R1-26 / R3-12): 14-taxon host-rooted OrthoFinder topology, per-species
absolute counts (strict / permissive; M. lignano = 95 % clusters) for the OAF, the oncA-like group and every family
that ever received a legacy depleted/expanded call, a completeness strip (metazoa_odb12 BUSCO C; flatworm-core
complete, leave-one-out), and the Dollo-inferred gains (+) and losses (-) of the OAF and the oncA-like group.
Inputs: results/adhesome/family_counts_by_species_v2.tsv, tree_count_reconstruction.tsv,
flatworm_core_completeness.tsv, call_stability.tsv. Outputs: results/adhesome/figures/fig_counts_on_tree.{png,pdf}
+ .data.tsv (tidy). Cell shading = permissive count per 10k gene models, scaled to the column maximum (one blue
ramp); the numbers are the data. Deterministic (PDF CreationDate fixed).
"""
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from matplotlib.colors import LinearSegmentedColormap  # noqa: E402

sys.path.insert(0, str(Path(__file__).resolve().parent))
import comparative_lib as cl  # noqa: E402

R = cl.R
O = R / "results/adhesome"; F = O / "figures"
LABEL = {"tsol_wbps": "T. solium", "tsag": "T. saginata", "tasi": "T. asiatica", "tmul": "T. multiceps",
         "htae": "H. taeniaeformis", "emul": "E. multilocularis", "egra": "E. granulosus", "hmic": "H. microstoma",
         "mcor": "M. corti", "sman": "S. mansoni", "smed": "S. mediterranea", "mlig": "M. lignano (95% clusters)",
         "hsap": "H. sapiens", "sscr": "S. scrofa"}
FAMS = [("taeniid_onco_antigen", "OAF"), ("oncA_like_FnIII_group", "oncA-like"), ("claudin", "claudin"),
        ("lectin_ctype", "C-type lectin"), ("adhesion_gpcr", "adhesion GPCR"), ("tsp1", "TSP1"), ("cub", "CUB"),
        ("ldla", "LDLa"), ("vwa", "VWA")]
INK, MUTED, GRID = "#1f1f1f", "#6b6b6b", "#d9d9d9"
RAMP = LinearSegmentedColormap.from_list("blue", ["#f4f8fd", "#cce3fd", "#84b9f3", "#338ced", "#1b64be", "#0e3d7e"])


def layout(tree):
    """y = tip order (top to bottom), x = depth (cladogram)."""
    tips = tree.tips()
    y = {t: i for i, t in enumerate(tips)}
    x = {}

    def depth(n, d):
        x[n.name] = d
        for c in n.children:
            depth(c, d + 1)
    depth(tree, 0)
    maxd = max(x.values())
    for n in tree.postorder():
        if n.is_tip():
            x[n.name] = maxd
        else:
            y[n.name] = np.mean([y[c.name] for c in n.children])
    return x, y, tips


def main():
    tree = cl.parse_newick(open(R / "results/orthology/species_tree_inferred.nwk").read())
    cnt = pd.read_csv(O / "family_counts_by_species_v2.tsv", sep="\t")
    cnt = cnt[cnt.count_mode.isin(["multilabel", "genes"])]
    rec = pd.read_csv(O / "tree_count_reconstruction.tsv", sep="\t")
    core = pd.read_csv(O / "flatworm_core_completeness.tsv", sep="\t")
    stab = pd.read_csv(O / "call_stability.tsv", sep="\t")
    comp = pd.read_csv(O / "proteome_completeness.tsv", sep="\t").set_index("species_tag").busco_C
    corec = {r.species_tag: r.frac_complete_SD for r in core.itertuples()
             if r.core_definition.startswith("loo") or r.species_tag == "mlig_c95"}
    x, y, tips = layout(tree)
    rows = []
    for t in tips:
        tag = "mlig_c95" if t == "mlig" else t
        for f, lab in FAMS:
            s = cnt[(cnt.family_id == f) & (cnt.species_tag == tag)].set_index("definition")
            rows.append(dict(tip=t, count_tag=tag, species=LABEL[t], family_id=f, family_label=lab,
                             n_strict=int(s.n_genes["strict"]), n_permissive=int(s.n_genes["permissive"]),
                             per_10k_permissive=float(s.per_10k_genes["permissive"]),
                             busco_C=float(comp[t]), flatworm_core_complete_SD=corec.get(tag, np.nan)))
    D = pd.DataFrame(rows)
    D["shade"] = D.per_10k_permissive / D.groupby("family_id").per_10k_permissive.transform(lambda v: max(v.max(), 1e-9))
    st = stab.groupby("family_id").call_stable.first().to_dict()
    D["call_stable"] = D.family_id.map(st)
    ev = rec[(rec.definition == "permissive") & rec.family_id.isin(["taeniid_onco_antigen", "oncA_like_FnIII_group"])
             & rec.dollo_event.fillna("").ne("")][["family_id", "node", "parent", "dollo_event"]]
    D.to_csv(F / "fig_counts_on_tree.data.tsv", sep="\t", index=False)
    ev.to_csv(F / "fig_counts_on_tree.events.data.tsv", sep="\t", index=False)

    nf = len(FAMS)
    fig = plt.figure(figsize=(13.5, 6.4))
    ax = fig.add_axes([0.02, 0.10, 0.25, 0.78])
    gx = fig.add_axes([0.40, 0.10, 0.47, 0.78])
    cx = fig.add_axes([0.875, 0.10, 0.11, 0.78])
    # tree
    nodes = {n.name: n for n in tree.preorder()}
    for n in tree.preorder():
        for c in n.children:
            ax.plot([x[n.name], x[n.name]], [y[n.name], y[c.name]], color=INK, lw=1.2, solid_capstyle="butt")
            ax.plot([x[n.name], x[c.name]], [y[c.name], y[c.name]], color=INK, lw=1.2, solid_capstyle="butt")
        if not n.is_tip() and n.name.startswith("N"):
            ax.text(x[n.name] - 0.08, y[n.name] - 0.18, n.name, fontsize=6.5, color=MUTED, ha="right", va="bottom")
    for t in tips:
        ax.text(x[t] + 0.15, y[t], LABEL[t], fontsize=8.5, va="center", style="italic", color=INK)
    short = {"taeniid_onco_antigen": "OAF", "oncA_like_FnIII_group": "oncA"}
    off = {}
    for r in ev.itertuples():
        n = nodes[r.node]
        px = x[r.parent] if r.parent == r.parent and r.parent else x[n.name] - 0.6
        k = off.get(r.node, 0); off[r.node] = k + 1
        sym = "+" if "gain" in r.dollo_event or "root" in r.dollo_event else "−"
        ax.text((px + x[n.name]) / 2, y[n.name] - 0.22 - 0.32 * k, f"{sym}{short[r.family_id]}", fontsize=7,
                ha="center", va="bottom", color=INK, fontweight="bold",
                bbox=dict(boxstyle="round,pad=0.12", fc="white", ec=GRID, lw=0.6))
    ax.set_xlim(-0.3, max(x.values()) + 4.2); ax.set_ylim(len(tips) - 0.5, -0.5); ax.axis("off")
    ax.set_title("Species tree (OrthoFinder, host-rooted); Dollo gains (+) / losses (−)", fontsize=8.5, loc="left", color=INK)
    # grid
    for j, (f, lab) in enumerate(FAMS):
        for i, t in enumerate(tips):
            r = D[(D.tip == t) & (D.family_id == f)].iloc[0]
            v = r.shade
            gx.add_patch(plt.Rectangle((j - 0.48, i - 0.46), 0.96, 0.92, color=RAMP(v), lw=0))
            txt = f"{r.n_strict}/{r.n_permissive}" if r.n_strict != r.n_permissive else f"{r.n_permissive}"
            gx.text(j, i, txt, ha="center", va="center", fontsize=7.5, color="white" if v > 0.55 else INK)
    gx.set_xlim(-0.5, nf - 0.5); gx.set_ylim(len(tips) - 0.5, -0.5)
    gx.set_xticks(range(nf))
    gx.set_xticklabels([lab for _, lab in FAMS], rotation=35, ha="left", fontsize=8)
    gx.xaxis.tick_top(); gx.set_yticks([])
    for s in gx.spines.values():
        s.set_visible(False)
    gx.tick_params(length=0)
    for j, (f, _) in enumerate(FAMS):
        c = st.get(f, "")
        tag = {"expanded_in_taeniids_stable": "stable: expanded", "depleted_vs_freeliving_and_hosts_stable": "stable: depleted",
               "call_not_stable": "not stable", "no_call": "no call"}.get(c, c)
        gx.text(j, len(tips) - 0.5 + 0.35, tag, ha="center", va="top", fontsize=6.5, color=MUTED, rotation=0, wrap=True)
    for i in (6.5, 8.5, 9.5, 11.5):
        gx.axhline(i, color="white", lw=2)
    # completeness strip
    for i, t in enumerate(tips):
        tag = "mlig_c95" if t == "mlig" else t
        b = comp[t]; c = corec.get(tag, np.nan)
        cx.text(0, i, f"{b:.0f}", ha="center", va="center", fontsize=7.5, color=INK)
        cx.text(1, i, "NA" if c != c else f"{100 * c:.0f}", ha="center", va="center", fontsize=7.5, color=INK if c == c else MUTED)
    cx.set_xlim(-0.5, 1.5); cx.set_ylim(len(tips) - 0.5, -0.5); cx.axis("off")
    cx.text(0, -0.75, "BUSCO\nC %", ha="center", va="bottom", fontsize=7.5, color=INK)
    cx.text(1, -0.75, "flatworm\ncore C %", ha="center", va="bottom", fontsize=7.5, color=INK)
    fig.text(0.02, 0.012, "Cells: absolute gene counts, strict/permissive (one number when equal); M. lignano = 95 % identity clusters. "
             "Shading: permissive count per 10k gene models, scaled to the column maximum.\nStability (bottom) = legacy call "
             "under all denominators, M. lignano collapsed/excluded, leave-one-out and both definitions "
             "(results/adhesome/call_stability.tsv).\nDollo/Wagner parsimony on 14 tips places gains and losses on branches; it cannot date them or polarise the root without outgroups.",
             fontsize=6.8, color=MUTED, ha="left", va="bottom")
    F.mkdir(parents=True, exist_ok=True)
    fig.savefig(F / "fig_counts_on_tree.png", dpi=200)
    fig.savefig(F / "fig_counts_on_tree.pdf", metadata={"CreationDate": None})
    print("written", F / "fig_counts_on_tree.png")


if __name__ == "__main__":
    main()
