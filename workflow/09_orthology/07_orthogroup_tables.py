#!/usr/bin/env python3
"""OrthoFinder QC, species-tree check, HOG copy-number table and phyletic classes (tasks 1-2).

Outputs (results/orthology/):
  orthofinder_qc_per_species.tsv, orthofinder_qc_overall.tsv
  species_tree_check.tsv, species_tree_inferred.nwk
  hog_counts.tsv            N0 HOG x 14 species copy numbers + phyletic class from tsol's view
  (data/orthology/) tsol_orthology_core.tsv  per-gene intermediate used by 09_*.py
Phyletic-class rules: see PHYLETIC_RULES below (also written into SUMMARY.md).
"""
import sys
from collections import defaultdict

import pandas as pd
from ete4 import Tree

sys.path.insert(0, str(__import__("pathlib").Path(__file__).resolve().parent))
from orthlib import (CLADES, HOSTS, LABEL, OF_DIR, PLATYHELMINTHES, REPO, RES, SETTLED_CLADES,
                     SPECIES, TAENIA, TAENIIDAE, CESTODA, NEODERMATA)

PHYLETIC_RULES = """
phyletic_class of a T. solium gene = deepest clade, counted from T. solium, that contains every
species with >= 1 gene in the gene's N0 hierarchical orthogroup (HOG); unassigned genes are
treated as single-gene HOGs.
  Tsolium_specific     only tsol_wbps genes
  Taenia_specific      only Taenia (tsol, tsag, tasi, tmul)
  taeniid_specific     only Taeniidae (+ htae, emul, egra)
  cestode_specific     only Cestoda (+ hmic, mcor)
  Neodermata_specific  only Neodermata (+ sman)
  flatworm_specific    only Platyhelminthes (+ smed, mlig); no host gene
  shared_with_hosts_patchy  >= 1 host gene, but among flatworms only in Cestoda (absent from
                       sman, smed and mlig: loss / HGT / contamination candidates)
  widespread           >= 1 host gene and present outside Cestoda among flatworms
phyletic_support: the 'expected' species are all flatworm species of the assigned clade other
than T. solium (for host classes: all 13 other flatworm+host species).
  complete     present in all expected species
  one_missing  absent from exactly one expected species (tolerated; flagged - a
               gene-prediction miss is the commonest cause)
  patchy       absent from >= 2 expected species (class is an upper bound on age; treat with care)
"""


def find_of_file(*cands):
    for c in cands:
        p = OF_DIR / c
        if p.exists():
            return p
    raise FileNotFoundError(cands)


def split_genes(x):
    if not isinstance(x, str) or not x.strip():
        return []
    return [g.strip() for g in x.split(",") if g.strip()]


def sp_of(of_id):
    return of_id.split("|", 1)[0]


def load_n0():
    """Root-level orthogroups. OrthoFinder 3 writes the root (N0) hierarchical orthogroups as
    Orthogroups/Orthogroups.tsv (no N0.tsv); their ids are the OG ids."""
    p = find_of_file("Phylogenetic_Hierarchical_Orthogroups/N0.tsv", "Orthogroups/Orthogroups.tsv")
    d = pd.read_csv(p, sep="\t", dtype=str)
    d = d.rename(columns={c: c.replace(".fa", "") for c in d.columns})
    if "HOG" not in d.columns:
        d.insert(0, "HOG", d["Orthogroup"])
        d = d.rename(columns={"Orthogroup": "OG"})
    return d


def tree_clade_nodes(t):
    """map frozenset(leaf names) -> node name for the OrthoFinder rooted labelled tree"""
    out = {}
    for n in t.traverse():
        leaves = frozenset(x.name.replace(".fa", "") for x in n.leaves())
        out[leaves] = n.name
    return out


def classify(present):
    """present: set of species tags with >=1 gene in the HOG (must include tsol_wbps)"""
    fl = present - set(HOSTS)
    if present & set(HOSTS):
        cls = "widespread" if fl - set(CESTODA) else "shared_with_hosts_patchy"
        expected = set(SPECIES) - {"tsol_wbps"}
    else:
        cls, expected = None, None
        for name, clade in CLADES:
            if fl <= set(clade):
                cls, expected = name, set(clade) - {"tsol_wbps"}
                break
    missing = sorted(expected - present)
    if cls in ("widespread", "shared_with_hosts_patchy"):
        # hosts: at least one host required; support judged on the 12 other flatworms
        missing = sorted((set(PLATYHELMINTHES) - {"tsol_wbps"}) - present)
    n_miss = len(missing)
    support = "complete" if n_miss == 0 else ("one_missing" if n_miss == 1 else "patchy")
    if cls == "Tsolium_specific":
        support = "complete"
    return cls, support, ";".join(missing)


def main():
    RES.mkdir(parents=True, exist_ok=True)
    # ---------- QC ----------
    ps = find_of_file("Comparative_Genomics_Statistics/Statistics_PerSpecies.tsv")
    raw = open(ps).read().split("\n\n")[0]
    st = pd.read_csv(pd.io.common.StringIO(raw), sep="\t", index_col=0).T
    st.index = [i.replace(".fa", "") for i in st.index]
    st.index.name = "species_tag"
    st.insert(0, "species", [LABEL.get(i, i) for i in st.index])
    st.to_csv(RES / "orthofinder_qc_per_species.tsv", sep="\t")
    ov = find_of_file("Comparative_Genomics_Statistics/Statistics_Overall.tsv")
    raw = open(ov).read().split("\n\n")[0]
    pd.read_csv(pd.io.common.StringIO(raw), sep="\t", header=None,
                names=["statistic", "value"]).to_csv(RES / "orthofinder_qc_overall.tsv",
                                                    sep="\t", index=False)
    # ---------- species tree ----------
    # First pass: species tree inferred by OrthoFinder (concatenated alignment of 1,124
    # orthogroups, FastTree) and rooted by STRIDE -> archived in
    # data/orthology/orthofinder/stride_rooted_first_pass/. All results use the SAME topology
    # re-rooted on the hosts (OrthoFinder restarted with -fgt -s; see README).
    stride = REPO / "data/orthology/orthofinder/stride_rooted_first_pass/Species_Tree/SpeciesTree_rooted_node_labels.txt"
    ts = Tree(open(stride).read().strip(), parser=1)
    for lf in ts.leaves():
        lf.name = lf.name.replace(".fa", "")
    open(RES / "species_tree_stride_rooted.nwk", "w").write(ts.write(parser=1) + "\n")
    stride_root = [",".join(sorted(x.name for x in c.leaves())) for c in ts.root.children]
    t = ts.copy()
    t.set_outgroup(t.common_ancestor(["hsap", "sscr"]))
    tp = find_of_file("Species_Tree/SpeciesTree_rooted_node_labels.txt")
    tof = Tree(open(tp).read().strip(), parser=1)   # host-rooted, OrthoFinder node names
    names_of = {frozenset(x.name for x in n.leaves()): n.name for n in tof.traverse() if not n.is_leaf}
    for n in t.traverse():
        if not n.is_leaf:
            n.name = names_of.get(frozenset(x.name for x in n.leaves()), "")
    open(RES / "species_tree_inferred.nwk", "w").write(t.write(parser=1) + "\n")
    clades = tree_clade_nodes(tof)
    unrooted_splits = set()
    for n in ts.traverse():
        lv = frozenset(x.name for x in n.leaves())
        unrooted_splits |= {lv, frozenset(set(SPECIES) - lv)}
    rows = []
    for name, sset in SETTLED_CLADES.items():
        ok = frozenset(sset) in unrooted_splits
        rows.append((name, ",".join(sorted(sset)), "yes" if ok else "no",
                     clades.get(frozenset(sset), "") if ok else ""))
    rows.append(("STRIDE root (first pass)", " | ".join(stride_root),
                 "no (hosts not separated: M. lignano grouped with hosts; long-branch artefact)"
                 if frozenset(HOSTS) not in [frozenset(r.split(",")) for r in stride_root] else "yes",
                 "re-rooted on hosts for all analyses"))
    pd.DataFrame(rows, columns=["clade", "species", "split_present_in_inferred_tree",
                                "orthofinder_node"]).to_csv(RES / "species_tree_check.tsv", sep="\t", index=False)
    # node names for the clades of interest (if monophyletic)
    node_of = {}
    for cname, sset in [("Taenia", TAENIA), ("Taeniidae", TAENIIDAE), ("Cestoda", CESTODA),
                        ("Neodermata", NEODERMATA), ("Platyhelminthes", PLATYHELMINTHES)]:
        node_of[cname] = clades.get(frozenset(sset))
    print("clade nodes", node_of, file=sys.stderr)
    # ---------- N0 HOGs ----------
    n0 = load_n0()
    gene2hog = {}
    recs = []
    for _, r in n0.iterrows():
        cnt = {}
        for s in SPECIES:
            gs = split_genes(r.get(s))
            cnt[s] = len(gs)
            for g in gs:
                gene2hog[g] = r["HOG"]
        recs.append({"HOG": r["HOG"], "OG": r["OG"], **{f"n_{s}": cnt[s] for s in SPECIES}})
    hog = pd.DataFrame(recs)
    # unassigned tsol genes -> singleton pseudo-HOGs
    idmap = pd.read_csv(REPO / "data/orthology/id_map.tsv", sep="\t", dtype=str)
    tsol_ids = idmap.loc[idmap.species_tag == "tsol_wbps", "of_id"].tolist()
    extra = []
    for g in tsol_ids:
        if g not in gene2hog:
            h = "unassigned:" + g.split("|", 1)[1]
            gene2hog[g] = h
            extra.append({"HOG": h, "OG": "", **{f"n_{s}": int(s == "tsol_wbps") for s in SPECIES}})
    hog = pd.concat([hog, pd.DataFrame(extra)], ignore_index=True)
    pd.DataFrame({"of_id": list(gene2hog), "hog_N0": list(gene2hog.values())}).to_csv(
        REPO / "data/orthology/gene2hog.tsv", sep="\t", index=False)
    # classes for HOGs containing T. solium
    cls = []
    for _, r in hog.iterrows():
        present = {s for s in SPECIES if r[f"n_{s}"] > 0}
        if "tsol_wbps" in present:
            cls.append(classify(present))
        else:
            cls.append(("", "", ""))
    hog["phyletic_class"] = [c[0] for c in cls]
    hog["phyletic_support"] = [c[1] for c in cls]
    hog["missing_expected_species"] = [c[2] for c in cls]
    hog["n_species"] = (hog[[f"n_{s}" for s in SPECIES]] > 0).sum(axis=1)
    hog.to_csv(RES / "hog_counts.tsv", sep="\t", index=False)
    # ---------- HOGs at internal nodes ----------
    node_hog = defaultdict(dict)
    for cname, node in node_of.items():
        if not node:
            continue
        p = OF_DIR / f"Phylogenetic_Hierarchical_Orthogroups/{node}.tsv"
        if not p.exists():
            continue
        d = pd.read_csv(p, sep="\t", dtype=str)
        col = next((c for c in d.columns if c.replace(".fa", "") == "tsol_wbps"), None)
        for h, gs in zip(d["HOG"], d[col]):
            for g in split_genes(gs):
                node_hog[g][cname] = h
    # ---------- per-gene core ----------
    hog_i = hog.set_index("HOG")
    rows = []
    for g in tsol_ids:
        h = gene2hog[g]
        r = hog_i.loc[h]
        row = {"gene_id": g.split("|", 1)[1], "hog_N0": h, "og": r["OG"]}
        for cname in ("Platyhelminthes", "Neodermata", "Cestoda", "Taeniidae", "Taenia"):
            row[f"hog_{cname}"] = node_hog[g].get(cname, "")
        for s in SPECIES:
            row[f"n_{s}"] = int(r[f"n_{s}"])
        row["n_species"] = int(r["n_species"])
        row["phyletic_class"] = r["phyletic_class"]
        row["phyletic_support"] = r["phyletic_support"]
        row["missing_expected_species"] = r["missing_expected_species"]
        rows.append(row)
    core = pd.DataFrame(rows)
    core.to_csv(REPO / "data/orthology/tsol_orthology_core.tsv", sep="\t", index=False)
    print(core.phyletic_class.value_counts(), file=sys.stderr)
    open(REPO / "data/orthology/phyletic_rules.txt", "w").write(PHYLETIC_RULES)


if __name__ == "__main__":
    main()
