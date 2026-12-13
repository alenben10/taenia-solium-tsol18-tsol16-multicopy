#!/usr/bin/env python
"""Comparative analysis of adhesion-family gene counts across the 15 gene sets.

Strict membership here uses the UNIFORM comparative topology (DeepSig SP + Kyte-Doolittle TM for every
gene set; columns *_uniform of all_species_adhesome_genes.tsv), so that TMbed / UniProt availability does not
differ between species; the T. solium master table uses the best available topology (TMbed).
Counting: a gene counts once in EACH family it carries (multi-label; 'multilabel') and once in its
primary family ('primary'; additive, sums to the adhesome size). Definitions: permissive / strict
(see 40_topology_classify.py). Rates are genes per 10,000 genes of the one-protein-per-gene set.

Groups (tsol_gb is a second annotation of the same genome and is used only for the artefact check):
  Taeniidae  tsol_wbps tsag tasi tmul htae emul egra      (n = 7)
  other cestodes  hmic mcor; trematode sman; free-living  smed mlig; hosts hsap sscr.
Descriptive columns (the Mann-Whitney U / BH q, the z-score of T. solium against the other flatworm sets,
Cliff's delta and the tsol_outlier flag were WITHDRAWN in revision round 1 (R1-26, R3-12, R1-15, R3-13): with
7 vs 5 gene sets the smallest attainable exact two-sided p is 2/792 and the BH q cannot fall below ~0.05, and a
pattern present in all Taeniidae is one gain on one branch; see results/adhesome/withdrawn_statistics.tsv for
the arithmetic, and 51_comparative_effects.py for what replaces them):
  * log2_taeniid_vs_otherflat: log2 of mean Taeniidae rate / mean rate of the 5 non-taeniid flatworms
    (pseudo-count 0.5 per 10k); log2_taeniid_vs_otherflat_excl_mlig: same without M. lignano (raw gene set).
  * per_10k_complete_adj (family_counts_by_species.tsv) = rate / (compleasm metazoa_odb12 complete fraction).
`call` = LEGACY fixed-threshold rule, kept for continuity (workflow/11_integration reads it); it is SUPERSEDED by
the stability analysis of 51_comparative_effects.py (results/adhesome/call_stability.tsv), which applies the same
rule under four denominators, two M. lignano policies (95 %-cluster-collapsed / excluded), leave-one-out
variants and both definitions, and retains a call only if it holds under all of them. Legacy rule (per family,
strict and permissive; per 10k gene models; M. lignano raw):
  expanded_in_taeniids  : min Taeniidae rate > max non-taeniid-flatworm rate AND log2 ratio >= 1
  depleted_vs_freeliving_and_hosts : log2(Taeniidae / free-living) <= -1 AND log2(Taeniidae / hosts) <= -1;
                          depletion_shared_by_other_parasitic_flatworms says whether H. microstoma, M. corti and
                          S. mansoni are equally low (<= 0.5 x free-living mean), i.e. not taeniid-specific
                          (one Neodermata-wide pattern = one event on one branch, not n species)
  unremarkable          : otherwise; absent_everywhere: no gene in any gene set
T. solium genes found only via the T. solium-only secretome InterProScan route are excluded here
(uniform_pipeline = 0 in the master table).
Artefact checks (results/adhesome/artefact_checks.tsv): tsol_wbps vs tsol_gb counts per family;
tandem same-family neighbours on the same contig (consecutive genes, <= 20 kb apart) where >= 1 member
lacks an initiator Met or both are shorter than 60 % of the family's median length in the other
Taeniidae -> 'possible split gene model'; counts are also given after collapsing such pairs.
"""
import gzip, re, sys, json
from pathlib import Path
from collections import defaultdict
import numpy as np, pandas as pd

R = Path(__file__).resolve().parents[2]
W = R / "data/interpro/adhesome_work"; O = R / "results/adhesome"
TAGS = "tsol_wbps tsol_gb tsag tasi tmul htae emul egra hmic mcor sman smed mlig hsap sscr".split()
TAEN = "tsol_wbps tsag tasi tmul htae emul egra".split()
OTHERFLAT = "hmic mcor sman smed mlig".split()
FLAT = TAEN + OTHERFLAT
HOSTS = ["hsap", "sscr"]
GROUP = {**{t: "Taeniidae" for t in TAEN}, "tsol_gb": "Taeniidae (GenBank annot.)", "hmic": "other cestode",
         "mcor": "other cestode", "sman": "trematode", "smed": "free-living", "mlig": "free-living",
         "hsap": "host", "sscr": "host"}

fam = pd.read_csv(R / "config/adhesion_families.tsv", sep="\t", dtype=str).fillna("")
fam = fam[fam.tier != "legacy_not_adhesion"]
FAMS = list(fam.family_id); TIER = dict(zip(fam.family_id, fam.tier))
g = pd.read_csv(W / "all_species_adhesome_genes.tsv", sep="\t", dtype={"gene_id": str})
# uniformity: genes that reached InterProScan ONLY through the T. solium-only secretome route and whose
# adhesion family rests on InterPro evidence alone are excluded from the cross-species counts
cand = pd.read_csv(R / "data/interpro/candidates/candidates.tsv", sep="\t")
cand["gene_id"] = cand.seq_id.str.split("|").str[1]
g = g.merge(cand[["species_tag", "gene_id", "reasons"]], on=["species_tag", "gene_id"], how="left")
nonuni = (g.reasons == "deepsig_sp") & (g.best_evidence == "ipr_other")
N_NONUNI = int(nonuni.sum()); g = g[~nonuni]
psum = pd.read_csv(R / "manifests/data_proteome_summary.tsv", sep="\t").set_index("species_tag")
NG = psum.n_longest_isoform.to_dict()

# ---- completeness
comp = {}
for t in TAGS:
    p = R / f"data/interpro/compleasm/{t}/summary.txt"
    if p.exists():
        txt = open(p).read()
        d = dict(re.findall(r"^([SDFIM]):([\d.]+)%", txt, re.M))
        comp[t] = {k: float(v) for k, v in d.items()}
compl = pd.DataFrame([dict(species_tag=t, busco_S=comp.get(t, {}).get("S"), busco_D=comp.get(t, {}).get("D"),
                           busco_F=comp.get(t, {}).get("F"), busco_M=comp.get(t, {}).get("M"))
                      for t in TAGS])
compl["busco_C"] = compl.busco_S + compl.busco_D
compl["n_genes"] = compl.species_tag.map(NG); compl["group"] = compl.species_tag.map(GROUP)
compl.to_csv(O / "proteome_completeness.tsv", sep="\t", index=False)
CF = dict(zip(compl.species_tag, compl.busco_C / 100))

# ---- counts
rows = []
for d in ("permissive", "strict"):
    sub = g if d == "permissive" else g[g.in_strict_uniform == 1]   # uniform topology for every gene set
    for t in TAGS:
        s = sub[sub.species_tag == t]
        ml = defaultdict(int)
        for fs in s.families: 
            for f in fs.split(";"): ml[f] += 1
        if d == "strict":   # in strict, count only high-confidence families
            ml = defaultdict(int)
            for fs in s.high_conf_families.fillna(""):
                for f in filter(None, fs.split(";")): ml[f] += 1
        pr = s.primary_family.value_counts().to_dict()
        for f in FAMS:
            for mode, n in (("multilabel", ml.get(f, 0)), ("primary", pr.get(f, 0))):
                rows.append(dict(family_id=f, tier=TIER[f], species_tag=t, group=GROUP[t], definition=d,
                                 count_mode=mode, n_genes=n, proteome_genes=NG[t],
                                 per_10k_genes=round(1e4 * n / NG[t], 3),
                                 per_10k_complete_adj=(round(1e4 * n / NG[t] / CF[t], 3) if CF.get(t) == CF.get(t) and CF.get(t) else "")))
        col = s.families if d == "permissive" else s.high_conf_families.fillna("")
        fs_ = col.str.split(";")
        nfx = int(fs_.apply(lambda x: "fn3" in x and "taeniid_onco_antigen" not in x).sum())
        rows.append(dict(family_id="fn3_excl_onco_antigen", tier="derived", species_tag=t, group=GROUP[t], definition=d,
                         count_mode="multilabel", n_genes=nfx, proteome_genes=NG[t], per_10k_genes=round(1e4 * nfx / NG[t], 3),
                         per_10k_complete_adj=(round(1e4 * nfx / NG[t] / CF[t], 3) if CF.get(t) else "")))
        rows.append(dict(family_id="ALL_ADHESOME", tier="all", species_tag=t, group=GROUP[t], definition=d,
                         count_mode="genes", n_genes=len(s), proteome_genes=NG[t],
                         per_10k_genes=round(1e4 * len(s) / NG[t], 3),
                         per_10k_complete_adj=(round(1e4 * len(s) / NG[t] / CF[t], 3) if CF.get(t) else "")))
# oncA-like UNIT-BEARING genes per gene set (oncA_like_only + OAF_oncA_mixed of the frozen membership; S3-04): not an
# adhesome family (no family label), a membership-table count; overlaps the OAF row by the mixed genes (never added).
# Same row as workflow/11_integration/03_recompute_adhesome.py (family_counts_by_species_canonical.tsv).
sys.path.insert(0, str(R / "workflow" / "lib"))
import family_membership as fm  # noqa: E402
for t in TAGS:
    n = len(fm.gene_sets(t)["oncA_like"])
    for d in ("permissive", "strict"):
        rows.append(dict(family_id="oncA_like_FnIII_group", tier="derived", species_tag=t, group=GROUP[t], definition=d,
                         count_mode="multilabel", n_genes=n, proteome_genes=NG[t], per_10k_genes=round(1e4 * n / NG[t], 3),
                         per_10k_complete_adj=(round(1e4 * n / NG[t] / CF[t], 3) if CF.get(t) else "")))
cnt = pd.DataFrame(rows)
cnt.to_csv(O / "family_counts_by_species.tsv", sep="\t", index=False)

# ---- descriptive statistics (no tests; see docstring)
st = []
for d in ("permissive", "strict"):
    c = cnt[(cnt.definition == d) & (cnt.count_mode.isin(["multilabel", "genes"]))]
    for f in FAMS + ["fn3_excl_onco_antigen", "oncA_like_FnIII_group", "ALL_ADHESOME"]:
        x = c[c.family_id == f].set_index("species_tag")
        rate = x.per_10k_genes.astype(float).to_dict(); n = x.n_genes.to_dict()
        tv = [rate[t] for t in TAEN]; ov = [rate[t] for t in OTHERFLAT]
        lr = np.log2((np.mean(tv) + 0.5) / (np.mean(ov) + 0.5))
        ov_nm = [rate[t] for t in OTHERFLAT if t != "mlig"]
        lr_nm = np.log2((np.mean(tv) + 0.5) / (np.mean(ov_nm) + 0.5))
        lr_host = np.log2((np.mean(tv) + 0.5) / (np.mean([rate[h] for h in HOSTS]) + 0.5))
        lr_free = np.log2((np.mean(tv) + 0.5) / (np.mean([rate[h] for h in ("smed", "mlig")]) + 0.5))
        st.append(dict(definition=d, family_id=f, tier=TIER.get(f, "all" if f == "ALL_ADHESOME" else "derived"),
                       n_tsol_wbps=n["tsol_wbps"], n_tsol_gb=n["tsol_gb"],
                       **{f"n_{t}": n[t] for t in TAGS if t not in ("tsol_wbps", "tsol_gb")},
                       rate_tsol=rate["tsol_wbps"], mean_rate_taeniidae=round(np.mean(tv), 3),
                       min_rate_taeniidae=min(tv), max_rate_otherflat=max(ov),
                       mean_rate_otherflat=round(np.mean(ov), 3),
                       mean_rate_freeliving=round(np.mean([rate["smed"], rate["mlig"]]), 3),
                       mean_rate_hosts=round(np.mean([rate[h] for h in HOSTS]), 3),
                       log2_taeniid_vs_otherflat=round(lr, 2), log2_taeniid_vs_otherflat_excl_mlig=round(lr_nm, 2),
                       taeniid_rate_range=f"{min(tv):.1f}-{max(tv):.1f}", otherflat_rate_range=f"{min(ov):.1f}-{max(ov):.1f}", log2_taeniid_vs_freeliving=round(lr_free, 2),
                       log2_taeniid_vs_hosts=round(lr_host, 2)))
S = pd.DataFrame(st)

def call(r):
    tot = sum(r[c] for c in r.index if c.startswith("n_") and c != "n_tsol_gb")
    if tot == 0: return "absent_everywhere"
    if r.min_rate_taeniidae > r.max_rate_otherflat and r.log2_taeniid_vs_otherflat >= 1: return "expanded_in_taeniids"
    if r.log2_taeniid_vs_freeliving <= -1 and r.log2_taeniid_vs_hosts <= -1:
        return "depleted_vs_freeliving_and_hosts"
    return "unremarkable"
S["call"] = S.apply(call, axis=1)
def _pp(r):
    x = cnt[(cnt.definition == r.definition) & (cnt.family_id == r.family_id) & (cnt.count_mode.isin(["multilabel", "genes"]))].set_index("species_tag").per_10k_genes
    pp = np.mean([x[t] for t in ("hmic", "mcor", "sman")])
    return round(pp, 3)
S["mean_rate_other_parasitic_flatworms"] = S.apply(_pp, axis=1)
S["depletion_shared_by_other_parasitic_flatworms"] = np.where(
    S.call.eq("depleted_vs_freeliving_and_hosts"),
    np.where(S.mean_rate_other_parasitic_flatworms <= 0.5 * S.mean_rate_freeliving, "yes (parasitic-flatworm-wide)", "no (taeniid-specific)"), "")

# ---- artefact checks: tandem neighbours & tsol_gb comparison
def gff_genes(tag):
    plan = pd.read_csv(R / "workflow/01_data/proteomes.tsv", sep="\t").set_index("species_tag")
    p = R / plan.loc[tag, "gff3"]
    rec = []
    with gzip.open(p, "rt") as fh:
        for line in fh:
            if line.startswith("#"): continue
            f = line.split("\t")
            if len(f) < 9 or f[2] != "gene": continue
            m = re.search(r"ID=(?:gene:|gene-)?([^;]+)", f[8])
            lt = re.search(r"locus_tag=([^;\n]+)", f[8])
            gid = lt.group(1) if (tag == "tsol_gb" and lt) else m.group(1)
            rec.append((gid, f[0], int(f[3]), int(f[4]), f[6]))
    return pd.DataFrame(rec, columns=["gene_id", "contig", "start", "end", "strand"])

medlen = {}
for f in FAMS:
    L = g[(g.species_tag.isin(TAEN[1:])) & g.families.str.split(";").apply(lambda s: f in s)].protein_length
    medlen[f] = L.median() if len(L) else np.nan
art = []
for t in [x for x in TAGS if x not in HOSTS]:
    gg = gff_genes(t).sort_values(["contig", "start"]).reset_index(drop=True)
    gg["rank"] = gg.groupby("contig").cumcount()
    pos = gg.set_index("gene_id")
    s = g[g.species_tag == t].set_index("gene_id")
    for f in FAMS:
        mem = [x for x in s.index if f in s.loc[x, "families"].split(";") and x in pos.index]
        if not mem: continue
        P = pos.loc[mem].sort_values(["contig", "start"])
        pairs, split = 0, 0
        prev = None
        for gid, r in P.iterrows():
            if prev is not None and prev[1].contig == r.contig and r["rank"] - prev[1]["rank"] == 1 and r.start - prev[1].end <= 20000:
                pairs += 1
                a, b = s.loc[prev[0]], s.loc[gid]
                short = (a.protein_length < 0.6 * medlen[f]) and (b.protein_length < 0.6 * medlen[f])
                if (not a.starts_with_met) or (not b.starts_with_met) or short:
                    split += 1
            prev = (gid, r)
        nperm = len(mem)
        art.append(dict(species_tag=t, family_id=f, n_permissive=nperm, n_adjacent_same_family_pairs=pairs,
                        n_possible_split_models=split, n_after_collapsing_splits=nperm - split,
                        n_lacking_met=int((~s.loc[mem, "starts_with_met"].astype(bool)).sum())))
A = pd.DataFrame(art)
A.to_csv(O / "artefact_checks.tsv", sep="\t", index=False)
a = A[A.species_tag == "tsol_wbps"].set_index("family_id")
S["tsol_adjacent_pairs"] = S.family_id.map(a.n_adjacent_same_family_pairs).fillna(0).astype(int)
S["tsol_possible_split_models"] = S.family_id.map(a.n_possible_split_models).fillna(0).astype(int)
S.to_csv(O / "comparative_stats.tsv", sep="\t", index=False)
print(S[S.definition == "strict"][["family_id", "n_tsol_wbps", "n_tsol_gb", "mean_rate_taeniidae", "mean_rate_otherflat",
      "mean_rate_hosts", "log2_taeniid_vs_otherflat", "call"]].to_string(), file=sys.stderr)
