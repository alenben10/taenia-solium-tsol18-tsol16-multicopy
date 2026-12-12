#!/usr/bin/env python
"""Per-gene adhesion-family assignment for all 15 gene sets (config/adhesion_families.tsv).

Evidence sources (each per gene x family):
  pfam_ga      Pfam 39.0 domain passing gathering thresholds, clan-resolved (results/domains/<tag>.pfam.tsv)
  ipr_other    InterProScan 5.78-109.0 match from a NON-Pfam member database (SMART, PROSITE profiles,
               CDD, Gene3D, SUPERFAMILY, PANTHER) whose integrated InterPro entry is one of the family's
               InterPro accessions (data/interpro/<tag>.ips.tsv.gz)
  antigen_hom  phmmer homology to the curated FnIII-like oncosphere-antigen controls
               (results/adhesome/onco_antigen_homology.tsv; strong = full E<=1e-5, best-domain E<=1e-3,
               >=40 % of control covered; weak = same E-values, <40 % coverage)  [family taeniid_onco_antigen]
  pfam_subga   Pfam hit of a family Pfam with i-Evalue<=0.01 that fails GA and does not overlap a GA domain
               of the same clan (results/domains/<tag>.pfam.subGA_adhesion.tsv)
Evidence levels are ranked pfam_ga > ipr_other > antigen_hom_strong > antigen_hom_weak > pfam_subga.
Families of tier legacy_not_adhesion are recorded but never make a gene part of the adhesome.
Name-only families (cam_named, lectin_other: no Pfam/InterPro) cannot be assigned to genome-derived
gene models and are absent by construction.

Outputs (data/interpro/adhesome_work/):
  <tag>.gene_families.tsv   one row per gene with >=1 adhesion-family hit at any evidence level
  <tag>.domains.tsv         ordered domain list per protein used for architecture strings
"""
import csv, gzip, sys, re, json
from pathlib import Path
from collections import defaultdict
import pandas as pd

R = Path(__file__).resolve().parents[2]
TAGS = "tsol_wbps tsol_gb tsag tasi tmul htae emul egra hmic mcor sman smed mlig hsap sscr".split()
W = R / "data/interpro/adhesome_work"; W.mkdir(parents=True, exist_ok=True)
EVRANK = {"pfam_ga": 0, "ipr_other": 1, "antigen_hom_strong": 2, "antigen_hom_weak": 3, "pfam_subga": 4}

fam = pd.read_csv(R / "config/adhesion_families.tsv", sep="\t", dtype=str).fillna("")
fam["precedence"] = fam["precedence"].astype(int)
pf2fam, ipr2fam = defaultdict(set), defaultdict(set)
for _, r in fam.iterrows():
    for a in filter(None, r.pfam_accessions.split(";")): pf2fam[a].add(r.family_id)
    for a in filter(None, r.interpro_accessions.split(";")): ipr2fam[a].add(r.family_id)
TIER = dict(zip(fam.family_id, fam.tier)); PREC = dict(zip(fam.family_id, fam.precedence))
# documented supplement to the config (workflow/08_adhesome/family_definition_supplement.tsv; the config file
# itself is owned by workflow/02_library and is not edited here)
sup = pd.read_csv(Path(__file__).with_name("family_definition_supplement.tsv"), sep="\t", dtype=str).fillna("")
for _, r in sup.iterrows():
    for a_ in filter(None, r.add_pfam_accessions.split(";")): pf2fam[a_].add(r.family_id)
    for a_ in filter(None, r.add_interpro_accessions.split(";")): ipr2fam[a_].add(r.family_id)

# short labels for InterPro-only domain tokens in architecture strings
IPR_TOKEN = {"IPR003961": "FN3", "IPR003599": "IG", "IPR007110": "IG", "IPR013098": "I-set",
             "IPR013106": "V-set", "IPR013151": "IG", "IPR013162": "C2-set", "IPR002126": "CA",
             "IPR001304": "CTLD", "IPR001079": "GLECT", "IPR000742": "EGF", "IPR049883": "EGF-CA",
             "IPR002049": "LamEGF", "IPR002035": "VWA", "IPR000884": "TSP1", "IPR000859": "CUB",
             "IPR002172": "LDLa", "IPR008160": "Collagen", "IPR000203": "GPS", "IPR046338": "GAIN",
             "IPR000538": "Link", "IPR008211": "LamNT"}

antig = pd.read_csv(R / "results/adhesome/onco_antigen_homology.tsv", sep="\t")

def ips_rows(tag):
    p = R / f"data/interpro/{tag}.ips.tsv.gz"
    if not p.exists():
        return None
    cols = ["seq_id", "md5", "length", "analysis", "sig_acc", "sig_desc", "start", "end", "score",
            "status", "date", "ipr_acc", "ipr_desc", "go", "pathways"]
    d = pd.read_csv(p, sep="\t", header=None, names=cols, dtype=str, quoting=csv.QUOTE_NONE,
                    on_bad_lines="warn", usecols=range(13))
    d["start"] = d["start"].astype(int); d["end"] = d["end"].astype(int)
    return d

summary = {}
for tag in TAGS:
    ev = defaultdict(dict)   # gene -> family -> best evidence
    plen, gid_of = {}, {}
    doms = []                # protein domain tokens
    pf = pd.read_csv(R / f"results/domains/{tag}.pfam.tsv", sep="\t", dtype={"gene_id": str})
    for r in pf.itertuples():
        plen[r.gene_id] = r.protein_length
        doms.append((r.gene_id, r.env_from, r.env_to, r.pfam_name, "pfam_ga", r.pfam_acc))
        for f in pf2fam.get(r.pfam_acc, ()):
            ev[r.gene_id].setdefault(f, "pfam_ga")
    sub = pd.read_csv(R / f"results/domains/{tag}.pfam.subGA_adhesion.tsv", sep="\t", dtype=str).fillna("")
    sub = sub[(sub.passes_ga == "0") & (sub.overlaps_ga_domain_same_clan == "") & sub.pfam_acc.isin(pf2fam)]
    for r in sub.itertuples():
        plen[r.gene_id] = int(r.protein_length)
        doms.append((r.gene_id, int(r.env_from), int(r.env_to), r.pfam_name.lower() + "?", "pfam_subga", r.pfam_acc))
        for f in pf2fam[r.pfam_acc]:
            cur = ev[r.gene_id].get(f)
            if cur is None or EVRANK["pfam_subga"] < EVRANK[cur]:
                ev[r.gene_id][f] = "pfam_subga"
    ips = ips_rows(tag)
    have_ips = ips is not None
    if have_ips:
        ips["gene_id"] = ips.seq_id.str.split("|").str[1]
        o = ips[(ips.analysis != "Pfam") & ips.ipr_acc.isin(ipr2fam)]
        for r in o.itertuples():
            plen[r.gene_id] = int(r.length)
            for f in ipr2fam[r.ipr_acc]:
                cur = ev[r.gene_id].get(f)
                if cur is None or EVRANK["ipr_other"] < EVRANK[cur]:
                    ev[r.gene_id][f] = "ipr_other"
            doms.append((r.gene_id, r.start, r.end, IPR_TOKEN.get(r.ipr_acc, r.ipr_acc), "ipr_other:" + r.analysis, r.ipr_acc))
    if not have_ips and tag in ("hsap", "sscr"):
        # FALLBACK (stated asymmetry): InterPro annotations of the UniProt entries (InterPro 111, all member
        # DBs incl. Pfam, no coordinates) when InterProScan output for a host is not available
        up = pd.read_csv(R / f"data/topology/uniprot/{tag}.{'UP000005640' if tag == 'hsap' else 'UP000008227'}.tsv",
                         sep="\t", dtype=str).fillna("").set_index("Entry")
        gm = pd.read_csv(R / f"data/proteomes/{tag}.gene_map.tsv", sep="\t", dtype=str)
        gm = gm[gm.selected == "1"]
        for gid, acc in zip(gm.gene_id, gm.protein_id):
            if acc not in up.index: continue
            iprs = up.loc[acc, "InterPro"]
            iprs = iprs.iloc[0] if isinstance(iprs, pd.Series) else iprs
            for ipr in filter(None, iprs.split(";")):
                for f in ipr2fam.get(ipr, ()):
                    if f not in ev[gid] or EVRANK["ipr_other"] < EVRANK[ev[gid][f]]:
                        # only label as InterPro evidence when Pfam did not already give it
                        ev[gid].setdefault(f, "ipr_other")
        have_ips = "uniprot_fallback"
    a = antig[antig.species_tag == tag]
    for r in a.itertuples():
        if r.full_evalue <= 1e-5 and r.dom_evalue <= 1e-3:
            lvl = "antigen_hom_strong" if r.control_cov >= 0.40 else "antigen_hom_weak"
            cur = ev[r.gene_id].get("taeniid_onco_antigen")
            if cur is None or EVRANK[lvl] < EVRANK[cur]:
                ev[r.gene_id]["taeniid_onco_antigen"] = lvl
            doms.append((r.gene_id, int(r.ali_from), int(r.ali_to), "OncoAg", lvl, r.best_control))
    # lengths for genes without Pfam rows
    if any(g not in plen for g in ev):
        from itertools import groupby
        for line in open(R / f"data/proteomes/{tag}.gene_map.tsv"):
            f_ = line.rstrip("\n").split("\t")
            if f_[5] == "1" and f_[1] in ev and f_[1] not in plen:
                plen[f_[1]] = int(f_[4])
    rows = []
    for g, fe in ev.items():
        adh = {f: e for f, e in fe.items() if TIER[f] != "legacy_not_adhesion"}
        legacy = sorted(f for f in fe if TIER[f] == "legacy_not_adhesion")
        if not adh:
            continue
        best = min(adh.values(), key=EVRANK.get)
        hi = [f for f, e in adh.items() if EVRANK[e] <= EVRANK["antigen_hom_strong"]]
        pool = hi if hi else list(adh)
        prim = min(pool, key=PREC.get)
        rows.append(dict(species_tag=tag, gene_id=g, protein_length=plen.get(g, ""),
                         families=";".join(sorted(adh, key=PREC.get)),
                         family_evidence=";".join(f"{f}:{adh[f]}" for f in sorted(adh, key=PREC.get)),
                         n_families=len(adh), primary_family=prim, primary_tier=TIER[prim],
                         primary_evidence=adh[prim], best_evidence=best,
                         high_conf_families=";".join(sorted(hi, key=PREC.get)),
                         legacy_families=";".join(legacy), ips_available=(have_ips if isinstance(have_ips, str) else int(have_ips))))
    out = pd.DataFrame(rows).sort_values("gene_id")
    out.to_csv(W / f"{tag}.gene_families.tsv", sep="\t", index=False)
    keep = set(out.gene_id)
    dd = pd.DataFrame([d for d in doms if d[0] in keep], columns=["gene_id", "start", "end", "token", "source", "acc"])
    dd.sort_values(["gene_id", "start"]).to_csv(W / f"{tag}.domains.tsv", sep="\t", index=False)
    summary[tag] = dict(n_genes_any=len(out), ips=have_ips,
                        by_best_evidence=out.best_evidence.value_counts().to_dict())
    print(tag, summary[tag], file=sys.stderr)
json.dump(summary, open(W / "assign_summary.json", "w"), indent=1)
