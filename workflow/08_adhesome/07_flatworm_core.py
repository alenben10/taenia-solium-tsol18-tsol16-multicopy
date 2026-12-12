#!/usr/bin/env python
"""Flatworm core set as an annotation-completeness yardstick and denominator (R1-25, R1-27).

Source: OrthoFinder 3.2 Platyhelminthes-level hierarchical orthogroups
(data/orthology/orthofinder/run/Results_ultrasens/Phylogenetic_Hierarchical_Orthogroups/N2.tsv), protein
lengths from data/orthology/id_map.tsv, M. lignano 95 % clusters from data/orthology/mlig_clusters/.

Reference sets: the 11 flatworm gene sets WITHOUT M. lignano (its residual duplication would remove most
HOGs from a single-copy core):  tsol_wbps tsag tasi tmul htae emul egra hmic mcor sman smed.

Core definitions
  loo   (primary; removes the circularity of judging a gene set against a core it helped define):
        for focal set X, core_X = N2 HOGs with exactly one gene in >= 9 of the OTHER 10 reference sets.
  all11 (reference only): HOGs with exactly one gene in >= 10 of the 11 reference sets (X included).
  M. lignano is scored against all11 (= single-copy in >= 10 of its 11 'other' sets, i.e. also leave-one-out
  for mlig), raw (genes) and cluster-collapsed (distinct 95 % clusters; length = longest member of the cluster).
Status of X in a core HOG
  missing     no gene of X in the HOG (a gene of X placed in another HOG also counts as missing here)
  duplicated  >= 2 genes (clusters for mlig_c95)
  fragmented  one gene shorter than FRAG = 0.6 x the median length of the other reference sets' members
  complete    one gene, length ratio >= 0.6           (complete_SD = complete + duplicated, BUSCO-style 'C')
Caveats (stated in README/SUMMARY): the same annotations define and are judged by the set (loo removes only
the focal set from the definition; systematic errors shared by related annotations, e.g. the 4 Taenia sets
from one pipeline, remain); fragmentation is inferred from length ratios only; a HOG split by OrthoFinder looks
like 'missing'.

Outputs
  results/adhesome/flatworm_core_completeness.tsv  one row per set x core definition, with BUSCO columns
  data/orthology/flatworm_core/core_hogs_<tag>.tsv per-HOG status for the loo core (mlig, mlig_c95: all11)
"""
import argparse
from pathlib import Path
import numpy as np
import pandas as pd

R = Path(__file__).resolve().parents[2]
REF = ["tsol_wbps", "tsag", "tasi", "tmul", "htae", "emul", "egra", "hmic", "mcor", "sman", "smed"]
FRAG = 0.6


def parse_hogs(path, species):
    """N2.tsv -> dict hog -> {species: [gene ids]}."""
    h = pd.read_csv(path, sep="\t", dtype=str).fillna("")
    out = {}
    for r in h.itertuples(index=False):
        d = {}
        rr = r._asdict()
        for s in species:
            v = rr.get(s, "")
            d[s] = [x.strip().split("|", 1)[1] for x in v.split(",") if x.strip()] if v else []
        out[rr["HOG"]] = d
    return out


def core_hogs(hogs, ref_sets, min_single):
    """HOGs with exactly one gene in >= min_single of ref_sets."""
    return [h for h, d in hogs.items() if sum(len(d[s]) == 1 for s in ref_sets) >= min_single]


def classify(n_copies, length, other_lengths, frag=FRAG):
    """Status of one gene set in one core HOG (pure function; tested)."""
    if n_copies == 0:
        return "missing", np.nan
    if n_copies >= 2:
        return "duplicated", np.nan
    med = float(np.median(other_lengths)) if len(other_lengths) else np.nan
    ratio = length / med if med and med == med else np.nan
    if ratio == ratio and ratio < frag:
        return "fragmented", ratio
    return "complete", ratio


def score(hogs, core, focal, others, L, collapse=None):
    rows = []
    for h in core:
        d = hogs[h]
        genes = d[focal]
        if collapse is not None:   # mlig collapsed: one unit per 95 % cluster, length = longest member
            cl = {}
            for g in genes:
                rep = collapse.get(g, g)
                cl[rep] = max(cl.get(rep, 0), L.get(f"mlig|{g}", 0))
            n, length = len(cl), (next(iter(cl.values())) if len(cl) == 1 else np.nan)
        else:
            n = len(genes)
            length = L.get(f"{focal}|{genes[0]}", np.nan) if n == 1 else np.nan
        ol = [L[f"{s}|{g}"] for s in others for g in d[s] if f"{s}|{g}" in L]
        st, ratio = classify(n, length, ol)
        rows.append(dict(HOG=h, n_ref_sets_single_copy=sum(len(d[s]) == 1 for s in others), n_copies=n,
                         genes=",".join(genes), length=length, median_length_others=float(np.median(ol)) if ol else np.nan,
                         length_ratio=round(ratio, 3) if ratio == ratio else np.nan, status=st))
    return pd.DataFrame(rows)


def summarise(df, tag, definition):
    c = df.status.value_counts().to_dict()
    n = len(df)
    r = dict(species_tag=tag, core_definition=definition, n_core=n,
             complete=c.get("complete", 0), duplicated=c.get("duplicated", 0),
             fragmented=c.get("fragmented", 0), missing=c.get("missing", 0))
    r["complete_SD"] = r["complete"] + r["duplicated"]
    for k in ("complete", "duplicated", "fragmented", "missing", "complete_SD"):
        r[f"frac_{k}"] = round(r[k] / n, 4) if n else np.nan
    return r


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--n2", default=str(R / "data/orthology/orthofinder/run/Results_ultrasens/"
                                           "Phylogenetic_Hierarchical_Orthogroups/N2.tsv"))
    a = ap.parse_args()
    od = R / "data/orthology/flatworm_core"; od.mkdir(parents=True, exist_ok=True)
    hogs = parse_hogs(a.n2, REF + ["mlig"])
    idm = pd.read_csv(R / "data/orthology/id_map.tsv", sep="\t", usecols=["of_id", "length"], dtype={"length": float})
    L = dict(zip(idm.of_id, idm.length))
    cm = pd.read_csv(R / "data/orthology/mlig_clusters/mlig_cluster_map.tsv", sep="\t", dtype=str)
    cmap = dict(zip(cm.gene_id, cm.representative_gene_id))
    rows = []
    core_all = core_hogs(hogs, REF, 10)
    for x in REF:
        others = [s for s in REF if s != x]
        core = core_hogs(hogs, others, 9)
        df = score(hogs, core, x, others, L)
        df.to_csv(od / f"core_hogs_{x}.tsv", sep="\t", index=False)
        rows.append(summarise(df, x, "loo_single_copy_ge9_of_other10"))
        rows.append(summarise(score(hogs, core_all, x, others, L), x, "all11_single_copy_ge10_of_11"))
    for tag, coll in (("mlig", None), ("mlig_c95", cmap)):
        df = score(hogs, core_all, "mlig", REF, L, collapse=coll)
        df.to_csv(od / f"core_hogs_{tag}.tsv", sep="\t", index=False)
        rows.append(summarise(df, tag, "all11_single_copy_ge10_of_11"))
    out = pd.DataFrame(rows)
    comp = pd.read_csv(R / "results/adhesome/proteome_completeness.tsv", sep="\t")
    comp = comp.set_index("species_tag")
    for k in ("busco_S", "busco_D", "busco_F", "busco_M", "busco_C"):
        out[k] = out.species_tag.str.replace("_c95", "", regex=False).map(comp[k]).round(2)
    out["frag_threshold"] = FRAG
    out.to_csv(R / "results/adhesome/flatworm_core_completeness.tsv", sep="\t", index=False)
    print(out.to_string())


if __name__ == "__main__":
    main()
