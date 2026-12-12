#!/usr/bin/env python3
"""Round-1 FnIII-unit tree figure (R1-16): one run of 40_phylogeny_r1.py drawn with
  * tips coloured by SPECIES (dot), named type as a second annotation (square), dot size = number of genes/loci
    the tip represents (phylogeny_r1_tips.tsv);
  * stable reference clades / stable bipartitions (phylogeny_r1_clade_stability.tsv / _splits.tsv: recovered in
    all runs with SH-aLRT >= 80 and UFBoot >= 95) drawn in black; every other internal branch is grey (unresolved
    backbone);
  * vaccine antigens / prototypes labelled (tip label column 'labels').
Display rooting only: on the generic-FnIII context tips if they form a split side, else midpoint.  The tree is
unrooted; rooting is uncertain.
Usage: nice -n 10 python3 -I workflow/10_antigen_family/fig_tree_r1.py <run_dir> <run_name> [results_prefix]
  e.g. data/antigen_family/phylogeny_r1/test_current mafft_gappyout.mfp
Outputs: <results_prefix>tree_figure.{pdf,png}, <results_prefix>tree_figure_data.tsv
"""
import sys
from pathlib import Path
import pandas as pd

sys.path.insert(0, str(Path(__file__).parent))
import figstyle as FS  # noqa: E402
import matplotlib.pyplot as plt  # noqa: E402
from Bio import Phylo  # noqa: E402

ROOT = Path(__file__).resolve().parents[2]
SPCOL = {"tsol": "#257de0", "tsag": "#f47230", "tasi": "#f2a600", "tmul": "#00b894", "tovi": "#008a17",
         "tpis": "#008a17", "htae": "#6a4ce2", "egra": "#ee7fac", "emul": "#c2185b", "mcor": "#666666",
         "hsap": "#191919", "sscr": "#191919", "smed": "#191919", "mlig": "#191919", "sman": "#191919", "mixed": "#9c9c9c"}
SPLAB = {"tsol": "T. solium", "tsag": "T. saginata", "tasi": "T. asiatica", "tmul": "T. multiceps",
         "tovi": "T. ovis / T. pisiformis (published)", "htae": "H. taeniaeformis", "egra": "E. granulosus",
         "emul": "E. multilocularis", "mcor": "M. corti", "hsap": "generic FnIII (human, pig, flatworms)",
         "mixed": "context cluster, >1 species"}
TYCOL = {"18K": FS.COL["OAF18"], "16K": FS.COL["OAF16"], "45W": FS.COL["OAF45W"], "Tso31": FS.COL["OAF31"],
         "EG95": FS.COL["OAF95"], "oncB": FS.COL["OAFhtB"], "oncA_like": FS.COL["oncA-like"]}


def main():
    rd, run = Path(sys.argv[1]), sys.argv[2]
    P = sys.argv[3] if len(sys.argv) > 3 else str(ROOT / "results/antigen_family/phylogeny_r1_")
    FS.setup()
    tips = pd.read_csv(f"{P}tips.tsv", sep="\t", keep_default_na=False).set_index("tip_id")
    splits = pd.read_csv(f"{P}splits.tsv", sep="\t", keep_default_na=False)
    stable = [frozenset(s.split(",")) for s in splits[splits.stable.astype(str) == "True"].tips]
    t = Phylo.read(rd / "iqtree" / f"{run}.treefile", "newick")
    gen = [x for x in t.get_terminals() if tips.loc[x.name, "role"] == "context_generic"]
    rooting = "midpoint"
    try:
        t.root_with_outgroup(gen)          # only if the generic units form one side of a split
        anc = t.common_ancestor(gen)
        if set(x.name for x in anc.get_terminals()) == set(x.name for x in gen):
            rooting = "generic FnIII context"
        else:
            t.root_at_midpoint()
    except Exception:
        t.root_at_midpoint()
    t.ladderize()
    allt = frozenset(x.name for x in t.get_terminals())
    depths = t.depths(); term = t.get_terminals()
    ys = {x: i for i, x in enumerate(term)}

    def y(c):
        if c in ys:
            return ys[c]
        ys[c] = sum(y(k) for k in c.clades) / len(c.clades)
        return ys[c]
    y(t.root)
    n = len(term)
    fig, ax = plt.subplots(figsize=(7.2, max(8, n * 0.055)))
    rows = []
    for c in t.find_clades():
        x0 = depths[c]
        side = frozenset(k.name for k in c.get_terminals())
        st = (side in stable) or ((allt - side) in stable)
        col = FS.TEXT if (st or c.is_terminal()) else "#c4c4c4"
        for k in c.clades:
            ax.plot([x0, depths[k]], [y(k), y(k)], color=FS.TEXT if (k.is_terminal() or frozenset(z.name for z in k.get_terminals()) in stable
                                                                    or (allt - frozenset(z.name for z in k.get_terminals())) in stable) else "#c4c4c4",
                    lw=0.6, solid_capstyle="butt")
        if c.clades:
            ax.plot([x0, x0], [y(c.clades[0]), y(c.clades[-1])], color=col, lw=0.6)
    xmax = max(depths.values())
    for k in term:
        r = tips.loc[k.name]
        sp = r.species if ";" not in r.species else "mixed"
        sp = "tovi" if sp == "tpis" else ("hsap" if r.role == "context_generic" else sp)
        types = [x.split(":")[0] for x in r.named_types.split(";")]
        types = ["oncA_like" if x.startswith("oncA_") else x for x in types]
        ty = next((x for x in ["18K", "16K", "45W", "Tso31", "EG95", "oncB", "oncA_like"] if x in types), None)
        ng = int(r.n_genes_or_loci)
        ax.scatter([depths[k]], [ys[k]], s=6 + 6 * min(ng, 12), color=SPCOL.get(sp, "#9c9c9c"), edgecolor="white",
                   lw=0.3, zorder=3)
        if ty:
            ax.scatter([xmax * 1.03], [ys[k]], marker="s", s=7, color=TYCOL[ty], lw=0, zorder=3)
        lab = r.labels if (r.labels != "NA" and r.role != "context_generic") else ""
        if ng > 1:
            lab = (lab + " " if lab else "") + f"x{ng}"
        if "multi_domain_protein" in str(r["flags"]):
            lab = (lab + " " if lab else "") + "[multi-domain]"
        if lab:
            ax.text(xmax * 1.06, ys[k], lab, fontsize=4.5, va="center", color=FS.TEXT)
        rows.append(dict(tip_id=k.name, y=ys[k], x=depths[k], species=sp, named_type=ty or "NA", n_genes_or_loci=ng,
                         label=lab or "NA"))
    ax.set_yticks([]); ax.spines["left"].set_visible(False)
    ax.set_xlabel(f"substitutions / site (display rooting: {rooting}; the tree is unrooted)", fontsize=6)
    ax.set_ylim(n, -1)
    from matplotlib.lines import Line2D
    hs = [Line2D([], [], marker="o", ls="", color=SPCOL[s], label=SPLAB[s], ms=4) for s in SPLAB]
    hs += [Line2D([], [], marker="s", ls="", color=c, label=f"named type {k}" if k != "oncA_like" else "oncA-like context",
                  ms=4) for k, c in TYCOL.items()]
    hs += [Line2D([], [], color=FS.TEXT, lw=1, label="stable split (all runs, SH>=80, UFB>=95)"),
           Line2D([], [], color="#c4c4c4", lw=1, label="not stable (unresolved)")]
    ax.legend(handles=hs, loc="lower left", fontsize=5, ncol=1, framealpha=0.9)
    ax.set_title(f"FnIII units, round 1 ({run}); dot size / 'xN' = genes or loci per tip", fontsize=7, loc="left")
    FS.save(fig, f"{P}tree_figure")
    pd.DataFrame(rows).to_csv(f"{P}tree_figure_data.tsv", sep="\t", index=False)


if __name__ == "__main__":
    main()
