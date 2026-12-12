#!/usr/bin/env python
"""Summarise the M. lignano 95 % clustering (species policy, R1-24) -- run after 05_cluster_mlig.sh.

Reports (data/orthology/mlig_clusters/):
  mlig_cluster_size_distribution.tsv   cluster size -> number of clusters, number of genes
  mlig_policy_summary.json             n genes, n clusters, singletons, and the single-copy test:
     root-level orthogroups (results/orthology/hog_counts.tsv) that have exactly one gene in EACH of the 13
     other species of the OrthoFinder run; for these, the M. lignano copy number before and after collapsing
     (number of distinct 95 % clusters among its member genes).
Residual multi-copy after collapsing = paralogues < 95 % identical (or < 80 % mutual coverage); with the
published whole-genome duplication of M. lignano these are expected to be partly biological, so collapsing
at 95 % removes allelic / near-identical redundancy but deliberately does NOT remove WGD paralogues.
"""
import json
from pathlib import Path
import pandas as pd

R = Path(__file__).resolve().parents[2]
D = R / "data/orthology/mlig_clusters"
OTHERS = ["tsol_wbps", "tsag", "tasi", "tmul", "htae", "emul", "egra", "hmic", "mcor", "sman", "smed", "hsap", "sscr"]


def collapse_counts(genes_by_og, cmap):
    """genes_by_og: dict og -> list of mlig gene ids; returns og -> number of distinct 95 % clusters."""
    return {og: len({cmap.get(g, g) for g in gs}) for og, gs in genes_by_og.items()}


def main():
    cm = pd.read_csv(D / "mlig_cluster_map.tsv", sep="\t", dtype=str)
    cmap = dict(zip(cm.gene_id, cm.representative_gene_id))
    sizes = cm.groupby("representative_gene_id").size()
    dist = sizes.value_counts().sort_index()
    bins = pd.DataFrame(dict(cluster_size=dist.index, n_clusters=dist.values, n_genes=dist.index * dist.values))
    bins.to_csv(D / "mlig_cluster_size_distribution.tsv", sep="\t", index=False)
    hc = pd.read_csv(R / "results/orthology/hog_counts.tsv", sep="\t")
    sc = hc[(hc[[f"n_{t}" for t in OTHERS]] == 1).all(axis=1)]
    g2h = pd.read_csv(R / "data/orthology/gene2hog.tsv", sep="\t", dtype=str)
    g2h = g2h[g2h.of_id.str.startswith("mlig|")]
    g2h["gene_id"] = g2h.of_id.str.split("|").str[1]
    by = g2h[g2h.hog_N0.isin(set(sc.HOG))].groupby("hog_N0").gene_id.apply(list).to_dict()
    col = collapse_counts(by, cmap)
    raw = sc.set_index("HOG").n_mlig
    after = pd.Series({h: col.get(h, 0) for h in sc.HOG})
    out = dict(n_genes=int(len(cm)), n_clusters=int(sizes.size), n_singleton_clusters=int((sizes == 1).sum()),
               n_genes_in_multi_member_clusters=int(sizes[sizes > 1].sum()), max_cluster_size=int(sizes.max()),
               clusters_by_size={str(k): int(v) for k, v in dist.items() if k <= 10},
               clusters_size_gt10=int((sizes > 10).sum()),
               n_root_og_single_copy_in_13_other_species=int(len(sc)),
               mlig_raw_copy_number={"0": int((raw == 0).sum()), "1": int((raw == 1).sum()), "2": int((raw == 2).sum()),
                                     ">=3": int((raw >= 3).sum())},
               mlig_collapsed_copy_number={"0": int((after == 0).sum()), "1": int((after == 1).sum()),
                                           "2": int((after == 2).sum()), ">=3": int((after >= 3).sum())},
               became_single_copy_by_collapsing=int(((raw > 1) & (after == 1)).sum()),
               still_multi_copy_after_collapsing=int((after > 1).sum()),
               note=("residual multi-copy = paralogues < 95 % identity / < 80 % coverage; expected to be partly the "
                     "published whole-genome duplication of M. lignano (biological), not removed by design"))
    json.dump(out, open(D / "mlig_policy_summary.json", "w"), indent=1)
    print(json.dumps(out, indent=1))


if __name__ == "__main__":
    main()
