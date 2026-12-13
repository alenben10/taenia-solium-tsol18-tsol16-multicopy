#!/usr/bin/env python3
"""Derived tables of Fig S5: the family tree collapsed to the stable bipartitions.

Recipe (inventory/FigS5.md; figure_plan FigS5: "unsupported backbone drawn as a polytomy"):
1. read the IQ-TREE consensus tree of the reference run (`tree_consensus`) and root it at its midpoint (a drawing
   convention only; the tree is unrooted);
2. every internal node whose tip set (or its complement) is not one of the stable splits of `stable_bipartitions`
   (recovered in every run with SH-aLRT >= 80 and UFBoot >= 95; the analysis team's criterion, not changed here)
   is collapsed into its parent (Bio.Phylo `collapse`: the length of the removed edge is added to its children, so
   every root-to-tip distance is unchanged);
3. write the collapsed tree (internal nodes named by split id) and one row per node with what the strips and labels
   need: the rule-based named type of the node (from the tip table, never a best-profile label; genus rule: EG95 type
   for Echinococcus, oncB type for Hydatigera only), genera, T. solium units, and the published antigens whose units
   are tips of the node (names checked against `nomenclature_synonyms`).

Outputs (registered in inputs.tsv):
  figures/derived/figS5_collapsed_tree.nwk     figS5_collapsed_tree
  figures/derived/figS5_collapsed_nodes.tsv    figS5_collapsed_nodes
Run: cd workflow/18_figures && nice -n 10 python -B derive/figS5_collapsed_tree.py
"""
import sys
from collections import Counter
from pathlib import Path

HERE = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(HERE))

import numpy as np   # noqa: E402
import pandas as pd  # noqa: E402
from Bio import Phylo  # noqa: E402

import figio          # noqa: E402
import figstyle as fs  # noqa: E402

OUT_TREE = figio.REPO / "figures/derived/figS5_collapsed_tree.nwk"
OUT_NODES = figio.REPO / "figures/derived/figS5_collapsed_nodes.tsv"

# rule-based type labels of the tip table -> FAMILY key (tip_table 'named_types' = 'TYPE:n_units;...')
TIP_TYPE = {"18K": "18k", "16K": "16k", "45W": "45w", "Tso31": "tso31", "EG95": "eg95", "oncB": "oncb",
            "OAF_divergent": "oaf"}
NAMED = ("18k", "16k", "45w", "tso31", "eg95", "oncb")
GENUS_RULE = {"eg95": "Echinococcus", "oncb": "Hydatigera"}     # consistency_rules section 3; CONTRIBUTING 6.5
TAENIID_GENERA = ("Taenia", "Hydatigera", "Echinococcus")
# published-antigen labels of the tip table (column 'labels', first word) -> display name in the figure.
# 'TSO45-4 (AF267124 CDS)' in the tip table labels the TSO45-4 gene record AF267124.1 (PUB tip) and the WBPS model
# TsM_001089500 (tsol_wbps:L011); both are the 252-aa two-FnIII product of gene TSO45-4, not the 152-aa TSO45-4B
# transcript (nomenclature_synonyms rows 'TSO45-4 gene', 'TSO45-4B', 'TSO45-4-type two-FnIII product (contig-edge
# model)'). Module 10 renamed this label from 'TSO45-4B' on 2026-12-13 (47_phylogeny_r1_units_final.py); a tip label
# 'TSO45-4B' is no longer mapped: it would name the 152-aa transcript and must stop the derivation.
ANTIGEN = {"TSOL18": "TSOL18", "TSOL16A": "TSOL16A", "TSOL16B": "TSOL16B", "TSO45-1A": "TSOL45-1A",
           "TSO45-4 (AF267124 CDS)": "TSO45-4 product", "Tso31a": "Tso31a", "EG95": "EG95", "EM95": "EM95", "oncB": "oncB",
           "To18": "To18", "To16": "To16", "To45W": "To45W", "TSA-18": "TSA-18", "TSA-9": "TSA-9",
           "T. pisiformis 18 kDa": "TPO18"}
# the synonym-table row that licenses each display name (checked below)
ANTIGEN_ROW = {"TSO45-4 product": "TSO45-4-type two-FnIII product (contig-edge model)"}


def genus_of(tag: str) -> str:
    return fs.species_entry(tag).full.split()[0]


def tip_family(role: str, named_types: str, genera: set) -> tuple[str, str]:
    """(FAMILY key, unit counts) of one tip; a tip of de-replicated units carries every unit's rule-based type"""
    if role == "context_oncA":
        return "onca", named_types
    if role == "context_generic":
        return "generic", named_types
    keys = set()
    for part in str(named_types).split(";"):
        k = TIP_TYPE[part.split(":")[0]]
        if k in GENUS_RULE and genera != {GENUS_RULE[k]}:
            k = "oaf"                                   # genus rule: the type does not apply to this genus
        keys.add(k)
    named = keys & set(NAMED)
    if len(named) == 1:
        return next(iter(named)), named_types           # units of one named type (with or without unnamed units)
    if len(named) > 1:
        raise SystemExit(f"tip with two named types: {named_types}")
    return "oaf", named_types


def antigen_of(label) -> str:
    if not isinstance(label, str) or label.startswith("generic "):
        return ""
    for k in sorted(ANTIGEN, key=len, reverse=True):
        if label == k or label.startswith(k + " "):
            return ANTIGEN[k]
    raise SystemExit(f"published label {label!r} has no display name (add it to ANTIGEN after checking the "
                     "synonym table)")


def main():
    fs.use()
    tree = Phylo.read(str(figio.path("tree_consensus")), "newick")
    stab = figio.load("stable_bipartitions")
    tips = figio.load("tree_tips").set_index("tip_id")
    syn = figio.load("nomenclature_synonyms")
    for name in set(ANTIGEN.values()):
        row = ANTIGEN_ROW.get(name)
        if row is not None:
            if row not in set(syn.name):
                raise SystemExit(f"{row!r} is not a row of nomenclature_synonyms")
        else:
            fs.protein(name)                            # KeyError if the name is not a protein of the table
    names = [t.name for t in tree.get_terminals()]
    all_tips = frozenset(names)
    if all_tips != frozenset(tips.index):
        raise SystemExit("tree tips and tree_tips disagree")
    split_tips = {}
    for r in stab.itertuples():
        s = frozenset(x for x in str(r.tips).replace(";", ",").split(",") if x)
        if not s <= all_tips or len(s) != int(r.n_tips):
            raise SystemExit(f"{r.split_id}: tip set does not match the tree ({len(s)} vs n_tips {r.n_tips})")
        split_tips[s] = r.split_id
        split_tips.setdefault(all_tips - s, r.split_id)

    tree.root_at_midpoint()
    n_internal_before = len(tree.get_nonterminals())
    for node in list(tree.get_nonterminals(order="postorder")):
        if node is tree.root:
            continue
        ts = frozenset(t.name for t in node.get_terminals())
        if ts in split_tips:
            node.name = split_tips[ts]
            node.confidence = None
        else:
            tree.collapse(node)
    tree.root.name = None
    tree.root.confidence = None
    kept = {n.name for n in tree.get_nonterminals() if n is not tree.root}
    if kept != set(stab.split_id):
        raise SystemExit(f"stable splits missing from the collapsed tree: {sorted(set(stab.split_id) - kept)}")
    for n in tree.get_nonterminals():                   # every kept node is the listed side of its split
        if n is not tree.root:
            listed = frozenset(x for x in str(stab.set_index("split_id").loc[n.name, "tips"]).split(",") if x)
            if frozenset(t.name for t in n.get_terminals()) != listed:
                raise SystemExit(f"{n.name}: the node holds the complement of the listed tips")

    tip_gen = {t: {genus_of(s) for s in str(tips.loc[t, "species"]).split(";")} for t in tips.index}
    tip_fam = {t: tip_family(tips.loc[t, "role"], tips.loc[t, "named_types"], tip_gen[t])[0] for t in tips.index}
    depths = tree.depths()
    parent = {}
    for n in tree.find_clades(order="preorder"):
        for ch in n.clades:
            parent[id(ch)] = n
    sinfo = stab.set_index("split_id")
    rows = []
    for n in tree.find_clades(order="preorder"):
        terms = n.get_terminals()
        tn = [t.name for t in terms]
        sub = tips.loc[tn]
        species = sorted({s for v in sub.species for s in str(v).split(";")})
        genera = sorted({g for t in tn for g in tip_gen[t]})
        fams = Counter(tip_fam[t] for t in tn)
        named = [k for k in NAMED if fams.get(k)]
        if n is tree.root:
            node_family = ""
        elif len(fams) == 1:
            node_family = next(iter(fams))
        elif set(fams) <= set(NAMED) | {"oaf"} and len(named) == 1 and not fams.get("oaf"):
            node_family = named[0]
        elif set(fams) <= set(NAMED) | {"oaf"}:
            node_family = "oaf"
        else:
            node_family = "mixed_roles"
        unit_counts = Counter()
        for v in sub.named_types:
            for part in str(v).split(";"):
                k, c = part.split(":")
                unit_counts[k] += int(c)
        tdep = np.array([depths[t] for t in terms])
        kind = "root" if n is tree.root else ("tip" if n.is_terminal() else "stable_split")
        antigens = sorted({a for a in (antigen_of(x) for x in sub["labels"]) if a})
        # FnIII-like unit of a two-unit published protein ('d1' / 'd2' at the end of the tip label)
        antigen_units = sorted({str(x).split()[-1] for x in sub["labels"].dropna()
                                if antigen_of(x) and str(x).split()[-1] in ("d1", "d2")})
        pr = parent.get(id(n))
        rows.append(dict(
            node_id=n.name if n.name else "root", parent_id=(pr.name or "root") if pr is not None else "",
            node_kind=kind, root_child=pr is tree.root,
            split_id=n.name if kind == "stable_split" else "",
            depth=round(float(depths[n]) if n is not tree.root else 0.0, 6),
            branch_length=round(float(n.branch_length or 0.0), 6),
            n_tips=len(tn), median_tip_depth=round(float(np.median(tdep)), 6), max_tip_depth=round(float(tdep.max()), 6),
            roles=";".join(sorted(set(sub.role))), family=node_family,
            family_label=fs.FAMILY[node_family].label if node_family in fs.FAMILY else node_family,
            tip_families=";".join(f"{k}:{v}" for k, v in sorted(fams.items())),
            unit_named_types=";".join(f"{k}:{v}" for k, v in sorted(unit_counts.items())),
            species=";".join(species), genera=";".join(genera),
            genus_Taenia="Taenia" in genera, genus_Hydatigera="Hydatigera" in genera,
            genus_Echinococcus="Echinococcus" in genera,
            non_taeniid=any(g not in TAENIID_GENERA for g in genera),
            has_tsol=any(s == "tsol" for s in species), antigens=";".join(antigens),
            antigen_units=";".join(antigen_units),
            min_sh=sinfo.loc[n.name, "min_sh"] if kind == "stable_split" else np.nan,
            min_ufb=sinfo.loc[n.name, "min_ufb"] if kind == "stable_split" else np.nan,
            maximal=bool(sinfo.loc[n.name, "maximal"]) if kind == "stable_split" else False,
            composition_class=sinfo.loc[n.name, "composition_class"] if kind == "stable_split" else "",
            tips=",".join(tn)))
    nodes = pd.DataFrame(rows)
    OUT_TREE.parent.mkdir(parents=True, exist_ok=True)
    Phylo.write(tree, str(OUT_TREE), "newick")
    nodes.to_csv(OUT_NODES, sep="\t", index=False)
    rc = nodes[nodes.root_child]
    print(f"internal nodes {n_internal_before} -> {len(kept)} stable splits + root; root children {len(rc)} "
          f"({(rc.node_kind == 'stable_split').sum()} stable groups, {(rc.node_kind == 'tip').sum()} single tips)")


if __name__ == "__main__":
    try:
        main()
    except figio.PendingInput as e:          # a source is missing: the build reports this table as PENDING
        print(f"PENDING figS5_collapsed_tree: {e.name}: {e.reason}")
        sys.exit(3)
