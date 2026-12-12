#!/usr/bin/env python
"""Outgroup polarity of the depletion pattern (R1-22 analysis part; R3-14). WRITTEN in round 1, to be RUN when
agent A's outgroup layer exists (the lead triggers it). Fails with exit code 2 if an input is missing.

Question per family (Pfam-only definition, the only layer that exists for the outgroups): are the
lophotrochozoan outgroups (molluscs mgig, lgig; annelid ctel) closer to the free-living flatworms (=> the
parasites LOST the family on the neodermatan stem) or to the parasitic flatworms (=> the free-living flatworms
or the vertebrates GAINED/expanded it)?

Inputs (layouts documented by agent A):
  results/adhesome/outgroups/pfam_only_family_counts.tsv  family_id, family_label, row_type, species_tag, clade,
      definition (= pfam_ga), count_mode, n_genes, proteome_genes, per_10k_genes, busco_C, per_10k_complete_adj,
      pfam_accessions_used   (20 gene sets: the 15 + mgig lgig ctel gsal + fhep or csin)
  results/adhesome/outgroups/outgroup_completeness.tsv    proteome_completeness.tsv columns + set
  results/adhesome/outgroups/species_tree_20taxa.nwk
Rule (stated before any data existed; thresholds = the legacy 2-fold):
  rates = BUSCO-adjusted AND raw per 10k gene models; group means: LOPH (mgig lgig ctel), FREE (smed + M. lignano
  as 95 % clusters [mlig_c95, recomputed from the gene-level domain table]; and smed alone), NEOD (every neodermatan
  set: 7 Taeniidae, hmic, mcor, sman, gsal, fhep/csin), VERT (hsap sscr); pseudo-count 0.5 per 10k; the verdict
  must be the same in all four variants (2 rates x 2 free-living sets), otherwise 'ambiguous'.
  d_free = |log2(LOPH/FREE)|, d_neod = |log2(LOPH/NEOD)|.
  loss_on_neodermatan_stem            NEOD/FREE <= -1, LOPH closer to FREE (d_neod - d_free >= 1), under BOTH
                                       free-living variants (with and without mlig)
  gain_in_freeliving_or_vertebrates    LOPH closer to NEOD (d_free - d_neod >= 1) under both variants, and FREE or
                                       VERT >= 2 x LOPH (vertebrate gain reported in vert_vs_outgroup_log2)
  ambiguous                            otherwise (incl. the two variants disagreeing, or < 2-fold separation)
  not_testable_pfam_only               the family has no Pfam-only definition (no Pfam accession: e.g. selectin,
                                       catenin, alpha-catulin, OAF, oncA-like) or no outgroup row
Also: Dollo / Wagner reconstruction (comparative_lib) on the 20-taxon tree with absolute counts; the Wagner
change and Dollo event on the neodermatan stem branch (MRCA of the neodermatan tips) are reported.
Outputs: results/adhesome/outgroup_polarity.tsv (+ .run.json), tree_count_reconstruction_20taxa.tsv (main tree) and
_20taxa_alt.tsv (Cercomeromorphae alternative), pfam_only_family_counts_mlig_c95.tsv (agent A's counts + M. lignano
95 %-cluster rows, input of `51_comparative_effects.py --extra-only --extra-counts ... --out-prefix pfam_only`)
"""
import argparse
import json
import math
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
import comparative_lib as cl  # noqa: E402

R = cl.R
OG = R / "results/adhesome/outgroups"
LOPH = ["mgig", "lgig", "ctel"]
FREE = ["smed", "mlig_c95"]          # M. lignano as 95 % clusters (species policy); the raw set is never used here
NEOD = ["tsol_wbps", "tsag", "tasi", "tmul", "htae", "emul", "egra", "hmic", "mcor", "sman", "gsal", "fhep", "csin"]
VARIANTS = [("per_10k_complete_adj", FREE), ("per_10k_complete_adj", ["smed"]), ("per_10k_genes", FREE),
            ("per_10k_genes", ["smed"])]
KEY_NODES = ["Platyhelminthes", "smed_Neodermata", "Neodermata", "Trematoda_Cestoda", "Monogenea_Cestoda", "Trematoda",
             "Cestoda", "Taeniidae", "Mammalia", "Mollusca_Annelida", "Spiralia"]
COMMON_NODES = ["Platyhelminthes", "smed_Neodermata", "Neodermata", "Trematoda", "Cestoda", "Taeniidae", "Mammalia"]
VERT = ["hsap", "sscr"]
PS = 0.5


def lr(a, b):
    return math.log2((np.mean(a) + PS) / (np.mean(b) + PS))


def polarity(rate, free=FREE):
    """rate: tag -> BUSCO-adjusted per-10k rate. Returns (verdict, details) for one free-living variant."""
    L = [rate[t] for t in LOPH if t in rate]
    F = [rate[t] for t in free if t in rate]
    N = [rate[t] for t in NEOD if t in rate]
    V = [rate[t] for t in VERT if t in rate]
    if not (L and F and N):
        return "not_testable_pfam_only", {}
    d = dict(neod_vs_free_log2=lr(N, F), loph_vs_free_log2=lr(L, F), loph_vs_neod_log2=lr(L, N),
             vert_vs_outgroup_log2=lr(V, L) if V else np.nan, free_vs_outgroup_log2=lr(F, L))
    d_free, d_neod = abs(d["loph_vs_free_log2"]), abs(d["loph_vs_neod_log2"])
    if d["neod_vs_free_log2"] <= -1 and d_neod - d_free >= 1:
        v = "loss_on_neodermatan_stem"
    elif d_free - d_neod >= 1 and (d["free_vs_outgroup_log2"] >= 1 or (V and d["vert_vs_outgroup_log2"] >= 1)):
        v = "gain_in_freeliving_or_vertebrates"
    else:
        v = "ambiguous"
    return v, d


def combine(v1, v2):
    """Both free-living variants (with / without mlig) must agree."""
    if "not_testable_pfam_only" in (v1, v2):
        return "not_testable_pfam_only"
    return v1 if v1 == v2 else "ambiguous"


def stem_node(tree, tips):
    """MRCA of the neodermatan tips present in the tree."""
    want = set(tips) & set(tree.tips())
    best = None
    for n in tree.preorder():
        if want <= set(n.tips()):
            best = n
    return best


def mlig_collapsed(x, cmap):
    """Pfam-only rows for M. lignano as 95 % clusters (gene-level domain table + cluster map; same expression rule
    as agent A via workflow/14_host_interface/hilib.py). Checks that the raw gene count reproduces A's row."""
    sys.dont_write_bytecode = True
    sys.path.insert(0, str(R / "workflow/14_host_interface"))
    import hilib  # noqa: E402
    doms = hilib.load_domains("mlig")
    ncl = len(set(cmap.values()))
    rows = []
    for _, r in x[x.species_tag == "mlig"].iterrows():
        expr = str(r.pfam_accessions_used)
        if expr in ("", "nan"):
            continue
        mem = hilib.members(doms, hilib.parse_expression(expr))
        if len(mem) != int(r.n_genes):
            raise SystemExit(f"mlig {r.family_id}: {len(mem)} genes recomputed vs {r.n_genes} in the counts table")
        n = len({cmap.get(g, g) for g in mem})
        rr = r.copy()
        rr["species_tag"], rr["n_genes"], rr["proteome_genes"] = "mlig_c95", n, ncl
        rr["per_10k_genes"] = round(1e4 * n / ncl, 3)
        rr["per_10k_complete_adj"] = round(1e4 * n / ncl / (float(r.busco_C) / 100), 3)
        rows.append(rr)
    return pd.DataFrame(rows)


def neod_wide(rate, free_mean):
    """Which neodermatan sets are 'low' (<= 0.5 x the free-living mean)?"""
    got = {t: rate[t] for t in NEOD if t in rate}
    low = [t for t, v in got.items() if v <= 0.5 * free_mean]
    return len(low), len(got), [t for t in got if t not in low]


def tree_summary(rec, f, tr_name):
    r = rec[rec.family_id == f].set_index("node")
    out = {}
    for nd in KEY_NODES:
        if nd in r.index:
            out[f"{tr_name}_wagner_{nd}"] = f"{r.wagner_branch_change[nd]:+.0f} (MPR {r.wagner_mpr_min[nd]}-{r.wagner_mpr_max[nd]})" \
                if r.wagner_branch_change[nd] == r.wagner_branch_change[nd] else ""
    ev = r[r.dollo_event.fillna("") != ""]
    out[f"{tr_name}_dollo_events"] = ";".join(sorted(f"{e}@{n}" for n, e in zip(ev.index, ev.dollo_event)))
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--counts", default=str(OG / "pfam_only_family_counts.tsv"))
    ap.add_argument("--completeness", default=str(OG / "outgroup_completeness.tsv"))
    ap.add_argument("--tree", default=str(OG / "species_tree_20taxa.nwk"))
    ap.add_argument("--alt-tree", default=str(OG / "species_tree_20taxa_alt_cercomeromorphae.nwk"))
    ap.add_argument("--mlig-cluster-map", default=str(R / "data/orthology/mlig_clusters/mlig_cluster_map.tsv"))
    ap.add_argument("--out-dir", default=str(R / "results/adhesome"))
    a = ap.parse_args()
    od = Path(a.out_dir)
    miss = [p for p in (a.counts, a.completeness, a.tree) if not Path(p).exists()]
    if miss:
        print("ERROR: missing input(s) (agent A's outgroup layer not delivered yet): " + ", ".join(miss), file=sys.stderr)
        sys.exit(2)
    x = pd.read_csv(a.counts, sep="\t")
    x = x[(x.definition == "pfam_ga") & (x.count_mode == "multilabel")] if "count_mode" in x.columns else x
    comp = pd.read_csv(a.completeness, sep="\t")
    bc = {t: v / 100.0 for t, v in zip(comp.species_tag, comp.busco_C)}
    if "per_10k_complete_adj" not in x.columns or x.per_10k_complete_adj.isna().all():
        x["per_10k_complete_adj"] = [1e4 * n / pg / bc.get(t, np.nan) for n, pg, t in zip(x.n_genes, x.proteome_genes, x.species_tag)]
    if "per_10k_genes" not in x.columns:
        x["per_10k_genes"] = 1e4 * x.n_genes / x.proteome_genes
    mc = None
    if "mlig" in set(x.species_tag) and Path(a.mlig_cluster_map).exists() and "pfam_accessions_used" in x.columns:
        cm = pd.read_csv(a.mlig_cluster_map, sep="\t", dtype=str)
        mc = mlig_collapsed(x, dict(zip(cm.gene_id, cm.representative_gene_id)))
        x = pd.concat([x, mc], ignore_index=True)
        # the same counts with the M. lignano cluster rows, for 51_comparative_effects.py --extra-counts
        x.to_csv(od / "pfam_only_family_counts_mlig_c95.tsv", sep="\t", index=False)
    recs = {}
    for tn, tp in (("main", a.tree), ("alt", a.alt_tree)):
        if not Path(tp).exists():
            continue
        tree = cl.parse_newick(open(tp).read())
        present = set(x.species_tag) | {"mlig"}
        tr = cl.prune(tree, present & set(tree.tips()))
        if mc is None:   # no cluster map: the raw M. lignano set is the tip (stated in the run json)
            xx, tm = x[x.species_tag != "tsol_gb"].copy(), {}
        else:
            xx, tm = x[~x.species_tag.isin(["mlig", "tsol_gb"])].copy(), {"mlig_c95": "mlig"}
        rec, _ = cl.reconstruct(xx.assign(definition="pfam_ga"), tr, tm)
        rec.insert(0, "tree", Path(tp).name)
        rec.to_csv(od / ("tree_count_reconstruction_20taxa.tsv" if tn == "main" else "tree_count_reconstruction_20taxa_alt.tsv"),
                   sep="\t", index=False)
        recs[tn] = rec
    rows = []
    for f, s in x.groupby("family_id", sort=False):
        acc = str(s.pfam_accessions_used.iloc[0]) if "pfam_accessions_used" in s.columns else "x"
        rates = {m: dict(zip(s.species_tag, s[m])) for m in ("per_10k_complete_adj", "per_10k_genes")}
        r = dict(family_id=f, family_label=s.family_label.iloc[0] if "family_label" in s.columns else "",
                 row_type=s.row_type.iloc[0] if "row_type" in s.columns else "", pfam_accessions_used=acc)
        n = dict(zip(s.species_tag, s.n_genes))
        r["counts"] = " ".join(f"{t}={int(n[t])}" for t in ["tsol_wbps", "tsag", "tasi", "tmul", "htae", "emul", "egra", "hmic",
                                                          "mcor", "sman", "fhep", "gsal", "smed", "mlig_c95", "mlig",
                                                          "mgig", "lgig", "ctel", "hsap", "sscr"] if t in n)
        if acc in ("", "nan") or not any(t in rates["per_10k_complete_adj"] for t in LOPH):
            r["polarity"] = "not_testable_pfam_only"
            rows.append(r); continue
        verdicts = []
        for m, free in VARIANTS:
            v, d = polarity(rates[m], free)
            tag_ = ("adj" if m == "per_10k_complete_adj" else "raw") + ("_smed_mligc95" if len(free) == 2 else "_smed_only")
            r[f"verdict_{tag_}"] = v
            for k in ("neod_vs_free_log2", "loph_vs_free_log2", "loph_vs_neod_log2", "vert_vs_outgroup_log2"):
                r[f"{k}__{tag_}"] = round(d.get(k, np.nan), 3)
            verdicts.append(v)
        r["polarity"] = verdicts[0] if len(set(verdicts)) == 1 else "ambiguous"
        r["n_variants_agreeing_with_first"] = sum(v == verdicts[0] for v in verdicts)
        ra = rates["per_10k_complete_adj"]
        for lab, ts in (("outgroups", LOPH), ("freeliving", FREE), ("neodermata", NEOD), ("vertebrates", VERT)):
            vals = [ra[t] for t in ts if t in ra]
            r[f"mean_adj_rate_{lab}"] = round(float(np.mean(vals)), 2) if vals else np.nan
        fm = float(np.mean([ra[t] for t in FREE if t in ra]))
        nl, nt, notlow = neod_wide(ra, fm)
        r["neodermata_low_vs_freeliving"] = f"{nl}/{nt} neodermatan sets <= 0.5 x free-living (BUSCO-adjusted)"
        r["neodermatan_sets_not_low"] = ",".join(notlow)
        r["gsal_adj_rate"], r["fhep_adj_rate"] = ra.get("gsal", np.nan), ra.get("fhep", np.nan)
        for tn, rec in recs.items():
            r.update(tree_summary(rec, f, tn))
        if "main" in recs and "alt" in recs:
            # compare the chosen Wagner change on nodes present in both topologies and the Dollo events
            diffs = []
            m1, m2 = recs["main"], recs["alt"]
            for nd in COMMON_NODES:
                c1 = m1[(m1.family_id == f) & (m1.node == nd)].wagner_branch_change
                c2 = m2[(m2.family_id == f) & (m2.node == nd)].wagner_branch_change
                if len(c1) and len(c2) and c1.iloc[0] != c2.iloc[0]:
                    diffs.append(f"{nd} {c1.iloc[0]:+.0f}->{c2.iloc[0]:+.0f}")
            e1 = r.get("main_dollo_events", ""); e2 = tree_summary(m2, f, "alt").get("alt_dollo_events", "")
            if e1 != e2:
                diffs.append(f"Dollo {e1} -> {e2}")
            r["alt_topology_changes_reconstruction"] = "; ".join(diffs) if diffs else "no"
        rows.append(r)
    out = pd.DataFrame(rows)
    out.to_csv(od / "outgroup_polarity.tsv", sep="\t", index=False)
    json.dump(dict(inputs={str(Path(p).relative_to(R)) if str(p).startswith(str(R)) else str(p): cl.md5(p)
                           for p in (a.counts, a.completeness, a.tree, a.alt_tree, a.mlig_cluster_map) if Path(p).exists()},
                   pseudo_count_per_10k=PS, groups=dict(LOPH=LOPH, FREE=FREE, NEOD=NEOD, VERT=VERT),
                   variants=[f"{m} / free = {'+'.join(fr)}" for m, fr in VARIANTS],
                   mlig_collapsed_rows=0 if mc is None else len(mc),
                   rule="polarity = verdict if all four variants agree, else ambiguous"),
              open(od / "outgroup_polarity.run.json", "w"), indent=1)
    print(out[["family_id", "polarity"]].to_string(), file=sys.stderr)


if __name__ == "__main__":
    main()
