#!/usr/bin/env python3
"""Re-creates figures/style/samples/sample_3_specialised_170mm.png through the public figstyle API only.
ALL VALUES ARE SYNTHETIC (random tree, depth, counts); gene and species names only show the typographic rules.

    python demo_sample3.py            -> tests/out/FigS903.*   (collapsed tree, locus tracks with an enlarged gene
                                         structure and splice arcs, species x family matrix; FAMILY scale)
"""
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))

import numpy as np            # noqa: E402
import pandas as pd           # noqa: E402
from Bio.Phylo.BaseTree import Clade, Tree  # noqa: E402

import figstyle as fs         # noqa: E402

OUT = HERE / "out"
# clade label, family key, tips, species groups present, T. solium units present
CLADES = [("18K type", "18k", 29, ["taenia"], True), ("16K type", "16k", 12, ["taenia"], True),
          ("45W type, domain 1", "45w", 46, ["taenia"], True), ("45W type, domain 2", "45w", 125, ["taenia"], True),
          ("EG95 type", "eg95", 243, ["taeniidae_other"], False),
          ("OAF, no named type", "oaf", 301, ["taenia", "taeniidae_other"], True),
          ("oncA-like FnIII group", "onca", 388, ["taenia", "taeniidae_other", "cestode_other"], True),
          ("undecided", "undecided", 5, ["cestode_other"], False),
          ("generic FnIII", "generic", 2194, ["taenia", "taeniidae_other", "cestode_other", "trematode", "freeliving",
                                              "host"], True)]
DEPTH_LIBS = [("SRR524725", 5.0), ("SRR522869", 4.2), ("SRR646564", 4.6)]
UNIT = (2000, 7360)
TSOL18 = fs.GeneModel("TSOL18", "18k", "+", ((3840, 3900), (4100, 4390), (4970, 5000)), cds=(3840, 5000))
JUNCTIONS = [(3900, 4100, 1165), (4390, 4970, 3114)]
MATRIX_SPECIES = ["tsol_wbps", "tsag", "tmul", "htae", "egra", "hmic", "mcor", "sman", "mlig", "hsap"]
MATRIX = {"oaf": [42, 59, 86, 36, 23, 0, 0, 0, 0, 0], "onca": [18, 70, 89, 19, 13, 0, 5, 0, 0, 0]}


# ------------------------------------------------------------------------------------------ synthetic tree
def _subtree(rng, names, depth):
    """random binary subtree over `names` whose tips lie about `depth` below its root"""
    if len(names) == 1:
        return Clade(branch_length=depth * rng.uniform(0.6, 1.0), name=names[0])
    k = int(rng.integers(1, len(names)))
    bl = depth * rng.uniform(0.05, 0.25)
    return Clade(branch_length=bl, clades=[_subtree(rng, names[:k], depth - bl), _subtree(rng, names[k:], depth - bl)])


def synthetic_tree(rng):
    clades, tips_of, group_of_tip, species_of_tip = [], {}, {}, {}
    for i, (label, fam, n, groups, tsol) in enumerate(CLADES):
        names = [f"c{i}_t{j}" for j in range(n)]
        tips_of[label] = names
        for j, nm in enumerate(names):
            group_of_tip[nm] = groups[j % len(groups)]
            species_of_tip[nm] = "tsol" if (tsol and j == 0) else None
        sub = _subtree(rng, names, depth=0.25 + 0.1 * rng.uniform())
        sub.branch_length = 0.08
        clades.append(sub)
    c = clades

    def join(a, b, bl=0.06):
        return Clade(branch_length=bl, clades=[a, b])
    a01, a23 = join(c[0], c[1]), join(c[2], c[3])
    rest = join(join(join(join(join(join(a01, a23), c[4]), c[5]), c[6]), c[7]), Clade(branch_length=0.0))
    rest.clades = rest.clades[:1]
    left = join(join(join(join(join(a01, a23), c[4]), c[5]), c[6]), c[7], bl=0.2)
    root = Clade(clades=[left, c[8]])
    tree = Tree(root=root, rooted=True)
    # equal maximal depth on both sides of the root, so that midpoint rooting keeps this root
    d = tree.depths()
    dl = max(d[t] for t in left.get_terminals())
    dr = max(d[t] for t in c[8].get_terminals())
    if dl > dr:
        c[8].branch_length += dl - dr
    else:
        left.branch_length += dr - dl
    stable = {frozenset(v) for v in tips_of.values()}
    for node in (a01, a23, left.clades[0].clades[0].clades[0] if False else None):
        if node is not None:
            stable.add(frozenset(t.name for t in node.get_terminals()))
    oaf_node = left.clades[0].clades[0]          # (((a01, a23), EG95), OAF)
    stable.add(frozenset(t.name for t in oaf_node.get_terminals()))
    specs = [fs.CladeSpec(label, fam, frozenset(tips_of[label])) for label, fam, *_ in CLADES]
    return tree, specs, stable, group_of_tip, species_of_tip


# ------------------------------------------------------------------------------------------ panels
def panel_tree(sf, rng):
    tree, specs, stable, gmap, smap = synthetic_tree(rng)
    ax = sf.subplots()
    res = fs.collapsed_tree(ax, tree, clades=specs, stable_splits=stable, tip_group=gmap, tip_species=smap,
                            focal_column=False, scale=0.5)
    fs.legend(sf, fs.tree_key_handles(), where="lower center")
    rows = [dict(panel="tree", clade=k, n_tips=v, y=res["y"][k]) for k, v in res["n"].items()]
    return ax, pd.DataFrame(rows)


def panel_locus(sf, rng):
    loc = fs.LocusFigure(sf, 0, 12000)
    x = np.arange(0, 12000, 100) + 50
    rows = []
    for acc, cn in DEPTH_LIBS:
        unit = (x >= UNIT[0]) & (x < UNIT[1])
        dep = np.round(np.where(unit, cn, 2.1) * np.exp(rng.normal(0, 0.10, x.size)), 2)
        loc.depth(acc, x, dep, window_bp=100)
        rows += [dict(panel="locus_depth", library=acc, position_bp=int(p), depth_ratio=v) for p, v in zip(x, dep)]
    loc.band(*UNIT, fs.text.kb(UNIT[1] - UNIT[0], 2).replace(" kb", "-kb") + " unit", colour=fs.tint(fs.ORANGE))
    fs.declare_number(UNIT[1] - UNIT[0], source="unit length (bp) of the synthetic locus")
    loc.genes([TSOL18])
    gs = loc.enlarge(3700, 5150, height_mm=22)
    gs.model(TSOL18, 0.0, name=False)
    gs.splice_arcs(JUNCTIONS, 0.0)
    gs.ax.set_ylim(-0.3, 1.0)
    gs.ax.set_ylabel("Unique spliced\nfragments")
    axes = loc.finish()
    rows += [dict(panel="splice_arcs", donor_bp=a, acceptor_bp=b, unique_spliced_fragments=n) for a, b, n in JUNCTIONS]
    return axes[0], pd.DataFrame(rows)


def panel_matrix(sf):
    counts = pd.DataFrame(MATRIX, index=MATRIX_SPECIES)
    res = fs.species_matrix(sf, counts, species_as="columns", labels={"oaf": "OAF", "onca": "oncA-like\ngroup"},
                            vmax=100, cb_ticks=[0, 50, 100], colourbar_label="Annotated\ngene models",
                            note="Annotated gene models per gene set; 0 = not detected", cell_mm=(7.2, 7.2))
    rows = [dict(panel="matrix", species=s, family=f, annotated_gene_models=v)
            for f, vals in MATRIX.items() for s, v in zip(MATRIX_SPECIES, vals)]
    return res["matrix"], pd.DataFrame(rows)


def build():
    fs.use()
    rng = fs.RNG()
    fig, _ = fs.figure(fs.W2, 215, rows=0)
    upper, sf_c = fs.subfigures(fig, 2, 1, height_ratios=[1.25, 1])
    left, sf_b = fs.subfigures(upper, 1, 2, width_ratios=[0.8, 1.2])
    a, d1 = panel_tree(left, rng)
    b, d2 = panel_locus(sf_b, rng)
    c, d3 = panel_matrix(sf_c)
    fs.synthetic_note(fig)
    fs.panel_letters([a, b, c])
    return fig, pd.concat([d1, d2, d3], ignore_index=True)


def main(strict=True):
    OUT.mkdir(exist_ok=True)
    fig, df = build()
    return fs.save(fig, "FigS903", data=df, outdir=OUT, colour_scale="FAMILY", strict=strict, inputs=[])


if __name__ == "__main__":
    main(strict="--draft" not in sys.argv)
