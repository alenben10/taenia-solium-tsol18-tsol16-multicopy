#!/usr/bin/env python3
"""C3 / R1-06: family-agnostic screen of ALL gene families for Taeniidae-restricted multi-copy families and
Taeniidae-expanded families; where do the OAF, the oncA-like group and the host-interface families rank?

UNIT LEVELS (column `level`):
  L1 root_OG     root-level hierarchical orthogroups (Orthogroups.tsv + Orthogroups_UnassignedGenes.tsv)
  L1 N7_HOG      Taeniidae-level hierarchical orthogroups (N7.tsv); lineage restriction and copy numbers outside
                 Taeniidae are taken from the parent root OG (an N7 HOG holds taeniid genes only), so class
                 (iii) 'expanded' is not computed at this level
  L2 SF_primary / SF_strict / SF_lenient   'superfamilies' = connected components of root OGs merged
                 family-agnostically by OrthoFinder's own all-vs-all DIAMOND hits (WorkingDirectory/Blast*.txt.gz)
                 among CESTODE members only (9 gene sets; avoids chaining through host / free-living multidomain
                 proteins). Rules fixed before looking at where the OAF lands (see SF_RULES):
     gene link   E <= 1e-5 (strict: 1e-10); alignment covers >= 50 % of the shorter protein and >= 30 % of the
                 longer (strict: >= 50 %; lenient: no condition on the longer) -- a short protein matching one
                 domain of a long multidomain protein does not link
     OG pair     merged if >= 50 % of the smaller OG's cestode members have a link to the other OG
                 (lenient: >= 25 %; strict: additionally >= 10 % of the larger OG's members) and >= 2 linked
                 gene pairs (1 if the smaller OG has a single cestode member)
     guard       components with > 50 OGs or > 2,000 cestode genes are flagged giant_component
CLASSES (per unit, on copy numbers per gene set; screenlib.expansion_calls):
  (i)   taeniid_restricted_multicopy: members only in the 7 Taeniidae (orthogroup membership) AND >= 2 taeniid
        species with >= 2 copies AND (where the unit has T. solium members) >= 50 % of them have a DIAMOND-robust
        phyletic class (phyletic_class_robust, module 09) of taeniid_specific or younger
  (ii)  Taenia_restricted_multicopy (only Taenia; >= 2 Taenia species with >= 2 copies; robust class Taenia or
        younger), Tsolium_restricted_multicopy (only T. solium; >= 2 copies; robust class Tsolium_specific)
  (iii) expanded_taeniid / expanded_Taenia: present in >= 1 non-taeniid gene set, every taeniid (every Taenia)
        count > the maximum of H. microstoma, M. corti, S. mansoni, S. mediterranea AND (mean + 0.5) /
        (reference mean + 0.5) >= 2 -- the module-08 rule shape applied to every unit; computed on raw counts
        and on counts divided by each species' relative yield in size-matched root OGs (C2,
        large_family_share_by_bin.tsv, level root_OG_flatworms11, excl_TE) so that genome-wide species effects
        neither create nor hide calls.
FILTERS for ranking: all | secretory_majority (>= 50 % of all taeniid members carry a DeepSig SP: secreted, GPI
or SP+TM by the module-08 uniform rule) | clean (not TE-derived by the Pfam rule and not artefact-flagged, as
specified in the brief) | secretory_clean | clean_strict (clean AND not te_suspect_no_domain; the suspect rule is a
crude heuristic that also hits divergent, Pfam-invisible families) | secretory_clean_strict. artefact_flag: the module-09 artefact verdict of a constituent OG is
likely_split_gene_model_artefact / partly_fragmented_models / mostly_short_models_check, OR >= 50 % of the taeniid
members are < 100 aa, OR >= 50 % lack an initiator Met.
RANK KEYS: a = total taeniid copies, b = T. solium copies, c = fold over the reference flatworms (Taenia fold for
Taenia classes). Ranks are 'min' ranks, descending.
Caveats: 14-species sampling defines 'restricted'; orthogroup inference splits / merges families; TE-derived and
fragmented models dominate lineage-restricted multi-copy groups; copy numbers are assembled, annotated copies.
"""
import argparse
import gzip
import io
import sys
import time
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
import screenlib as sl  # noqa: E402

WD = sl.OF_DIR / "WorkingDirectory"
LINKS = sl.SCREEN_DATA / "cestode_crossOG_links.tsv.gz"
FLAT11 = sl.TAENIIDAE + sl.REF_FLATWORMS
GIANT_OGS, GIANT_GENES = 50, 2000
SF_RULES = {
    "SF_primary": dict(max_evalue=1e-5, min_cov_short=0.5, min_cov_long=0.3,
                       pair=dict(min_frac_smaller=0.5, min_frac_larger=0.0, min_pairs=2)),
    "SF_strict": dict(max_evalue=1e-10, min_cov_short=0.5, min_cov_long=0.5,
                      pair=dict(min_frac_smaller=0.5, min_frac_larger=0.1, min_pairs=2)),
    "SF_lenient": dict(max_evalue=1e-5, min_cov_short=0.5, min_cov_long=0.0,
                       pair=dict(min_frac_smaller=0.25, min_frac_larger=0.0, min_pairs=1)),
}
CLASSES = ["taeniid_restricted_multicopy", "Taenia_restricted_multicopy", "Tsolium_restricted_multicopy",
           "expanded_taeniid_raw", "expanded_Taenia_raw", "expanded_taeniid_norm", "expanded_Taenia_norm",
           "any_class"]
FILTERS = ["all", "secretory_majority", "clean", "secretory_clean", "clean_strict", "secretory_clean_strict"]
YOUNG = {"taeniid": {"Tsolium_specific", "Taenia_specific", "taeniid_specific"},
         "Taenia": {"Tsolium_specific", "Taenia_specific"}, "Tsolium": {"Tsolium_specific"}}
ARTEFACT_VERDICTS = {"likely_split_gene_model_artefact", "partly_fragmented_models", "mostly_short_models_check"}
REVIEWER_OGS = ["OG0000080", "OG0000084", "OG0000050"]
GP50_GENES = ["TsM_001046700", "TsM_000277700"]


# ------------------------------------------------------------------ root OG membership
def root_membership():
    """of_id -> root OG (assigned + unassigned); OG -> list of (tag, gene)"""
    og_of, members = {}, defaultdict(list)
    for f in ("Orthogroups.tsv", "Orthogroups_UnassignedGenes.tsv"):
        d = pd.read_csv(sl.OF_DIR / "Orthogroups" / f, sep="\t", dtype=str)
        d = d.rename(columns={c: c.replace(".fa", "") for c in d.columns})
        for r in d.itertuples(index=False):
            rr = r._asdict()
            for s in sl.SPECIES:
                for x in sl.split_ids(rr.get(s)):
                    og_of[x] = rr["Orthogroup"]
                    members[rr["Orthogroup"]].append((s, x.split("|", 1)[1]))
    return og_of, members


# ------------------------------------------------------------------ DIAMOND links (heavy step, cached)
def build_links(og_of, force=False):
    """gene pairs among cestode members in DIFFERENT root OGs with E <= 1e-5 and coverage of the shorter
    protein >= 0.5 (the loosest gene-level filter of all SF variants), from OrthoFinder's DIAMOND results.
    Cached (deterministic, gzip mtime 0) in data/orthology/screens/cestode_crossOG_links.tsv.gz."""
    if LINKS.exists() and not force:
        return pd.read_csv(LINKS, sep="\t")
    sp_ids = {}
    for line in open(WD / "SpeciesIDs.txt"):
        i, f = line.strip().split(": ")
        sp_ids[f.replace(".fa", "")] = i
    seq = {}
    for line in open(WD / "SequenceIDs.txt"):
        k, v = line.rstrip("\n").split(": ", 1)
        seq[k] = v.split()[0]
    idmap = pd.read_csv(sl.REPO / "data/orthology/id_map.tsv", sep="\t", dtype=str)
    length = dict(zip(idmap.of_id, idmap.length.astype(int)))
    best = {}
    ces = [sp_ids[s] for s in sl.CESTODA]
    n_lines = 0
    for i in ces:
        for j in ces:
            with gzip.open(WD / f"Blast{i}_{j}.txt.gz", "rt") as fh:
                for line in fh:
                    n_lines += 1
                    f = line.split("\t")
                    ev = float(f[10])
                    if ev > 1e-5 or f[0] == f[1]:
                        continue
                    qa, sa = seq[f[0]], seq[f[1]]
                    oq, os_ = og_of.get(qa), og_of.get(sa)
                    if oq is None or os_ is None or oq == os_:
                        continue
                    lq, ls = length[qa], length[sa]
                    cq = (int(f[7]) - int(f[6]) + 1) / lq
                    cs = (int(f[9]) - int(f[8]) + 1) / ls
                    cshort, clong = (cq, cs) if lq <= ls else (cs, cq)
                    if cshort < 0.5:
                        continue
                    key = (qa, sa) if qa < sa else (sa, qa)
                    old = best.get(key)
                    rec = (ev, -float(f[11]), -min(cshort, 1.0), -min(clong, 1.0))
                    if old is None or rec < old:
                        best[key] = rec
    rows = [(a, b, v[0], -v[1], -v[2], -v[3]) for (a, b), v in best.items()]
    d = pd.DataFrame(rows, columns=["gene_a", "gene_b", "evalue", "bitscore", "cov_short", "cov_long"])
    d = d.sort_values(["gene_a", "gene_b"]).reset_index(drop=True)
    sl.SCREEN_DATA.mkdir(parents=True, exist_ok=True)
    tmp = LINKS.with_name(LINKS.name + ".tmp")
    with open(tmp, "wb") as raw, gzip.GzipFile(fileobj=raw, mode="wb", mtime=0, filename="") as gz:
        buf = io.StringIO()
        d.to_csv(buf, sep="\t", index=False, float_format="%.4g", lineterminator="\n")
        gz.write(buf.getvalue().encode())
    tmp.replace(LINKS)
    print(f"links: {n_lines} DIAMOND lines read, {len(d)} cross-OG gene pairs kept", file=sys.stderr)
    return pd.read_csv(LINKS, sep="\t")


def superfamilies(og_of, members, links):
    ces_n = {og: sum(1 for t, _ in ms if t in sl.CESTODA) for og, ms in members.items()}
    ogs = sorted(members)
    maps, pair_tabs = {}, {}
    for name, r in SF_RULES.items():
        L = links[(links.evalue <= r["max_evalue"]) & (links.cov_short >= r["min_cov_short"]) &
                  (links.cov_long >= r["min_cov_long"])]
        pt = sl.og_pair_support(L, og_of, ces_n)
        maps[name] = sl.superfamily_components(ogs, pt, **r["pair"])
        pair_tabs[name] = pt
    return maps, pair_tabs, ces_n


# ------------------------------------------------------------------ unit annotation
def build_units(level, unit_members, unit_root, ctx):
    """unit_members: unit -> list of (tag, gene). unit_root: unit -> list of root OGs (for restriction and
    artefact verdicts)."""
    rows = []
    T = ctx
    for u, ms in unit_members.items():
        tae = [m for m in ms if m[0] in sl.TAENIIDAE]
        if not tae:
            continue
        cnt = Counter(t for t, _ in ms)
        roots = unit_root[u]
        # restriction from the root OG(s) when the unit is an N7 HOG
        rc = Counter()
        if level == "N7_HOG":
            for og in roots:
                rc.update(t for t, _ in T["root_members"][og])
            counts_for_class = {s: rc.get(s, 0) for s in sl.SPECIES}
            for s in sl.TAENIIDAE:              # copy numbers of the HOG itself inside Taeniidae
                counts_for_class[s] = cnt.get(s, 0)
            restr_counts = {s: rc.get(s, 0) for s in sl.SPECIES}
        else:
            counts_for_class = {s: cnt.get(s, 0) for s in sl.SPECIES}
            restr_counts = counts_for_class
        cls = sl.expansion_calls(counts_for_class)
        cls["restriction_level"] = sl.restriction_level(restr_counts)
        lvl = cls["restriction_level"]
        # recompute restricted classes with the root-based restriction level
        cls["taeniid_restricted_multicopy"] = lvl in ("Tsolium", "Taenia", "Taeniidae") and \
            sl.multicopy(counts_for_class, sl.TAENIIDAE)
        cls["Taenia_restricted_multicopy"] = lvl in ("Tsolium", "Taenia") and sl.multicopy(counts_for_class, sl.TAENIA)
        cls["Tsolium_restricted_multicopy"] = lvl == "Tsolium" and counts_for_class["tsol_wbps"] >= 2
        if level == "N7_HOG":
            cls["expanded_taeniid"] = cls["expanded_Taenia"] = False
        ts = [g for t, g in ms if t == "tsol_wbps"]
        rob = [T["robust"].get(g, "") for g in ts]
        supp = {}
        for k, young in YOUNG.items():
            supp[k] = "NA" if not rob else ("yes" if np.mean([x in young for x in rob]) >= 0.5 else "no")
        row = dict(level=level, unit=u, root_ogs=";".join(sorted(roots)[:20]) + (";..." if len(roots) > 20 else ""),
                   n_root_ogs=len(roots), **{f"n_{s}": cnt.get(s, 0) for s in sl.SPECIES})
        row["total_taeniid"] = sum(cnt.get(s, 0) for s in sl.TAENIIDAE)
        row["total_all"] = len(ms)
        row["restriction_level"] = lvl
        row["robust_support_taeniid"], row["robust_support_Taenia"], row["robust_support_Tsolium"] = \
            supp["taeniid"], supp["Taenia"], supp["Tsolium"]
        row["taeniid_restricted_multicopy_og"] = bool(cls["taeniid_restricted_multicopy"])
        row["taeniid_restricted_multicopy"] = bool(cls["taeniid_restricted_multicopy"]) and supp["taeniid"] != "no"
        row["Taenia_restricted_multicopy"] = bool(cls["Taenia_restricted_multicopy"]) and supp["Taenia"] != "no"
        row["Tsolium_restricted_multicopy"] = bool(cls["Tsolium_restricted_multicopy"]) and supp["Tsolium"] != "no"
        row["expanded_taeniid_raw"] = bool(cls["expanded_taeniid"])
        row["expanded_Taenia_raw"] = bool(cls["expanded_Taenia"])
        row["fold_taeniid_vs_ref"] = cls["fold_taeniid_vs_ref"]
        row["fold_Taenia_vs_ref"] = cls["fold_Taenia_vs_ref"]
        # normalised counts (C2 relative yields of the unit's size bin over the 11 flatworm sets)
        if level != "N7_HOG":
            tot11 = sum(cnt.get(s, 0) for s in FLAT11)
            single = all(cnt.get(s, 0) == 1 for s in FLAT11)
            b = sl.BASELINE_BIN if single else sl.size_bin(tot11)
            fac = T["factors"].get(b, {})
            nc = sl.normalise_counts({s: cnt.get(s, 0) for s in sl.SPECIES}, fac)
            cn = sl.expansion_calls(nc)
            row["norm_size_bin"] = b
            row["expanded_taeniid_norm"] = bool(cn["expanded_taeniid"])
            row["expanded_Taenia_norm"] = bool(cn["expanded_Taenia"])
            row["fold_taeniid_vs_ref_norm"] = cn["fold_taeniid_vs_ref"]
            row["fold_Taenia_vs_ref_norm"] = cn["fold_Taenia_vs_ref"]
            for s in ("tsol_wbps", "emul", "egra"):
                row[f"norm_n_{s}"] = round(nc[s], 2)
        else:
            row.update(norm_size_bin="", expanded_taeniid_norm=False, expanded_Taenia_norm=False,
                       fold_taeniid_vs_ref_norm=np.nan, fold_Taenia_vs_ref_norm=np.nan,
                       norm_n_tsol_wbps=np.nan, norm_n_emul=np.nan, norm_n_egra=np.nan)
        # topology / secretion
        topo = [T["topo"].get(m) for m in tae]
        topo = [x for x in topo if x is not None]
        n = len(topo) or 1
        sec = [x[2] for x in topo]
        row["frac_taeniid_secretory_sp"] = sum(s in sl.SECRETORY for s in sec) / n
        row["frac_taeniid_secreted"] = sec.count("secreted") / n
        row["frac_taeniid_gpi"] = sec.count("gpi") / n
        row["frac_taeniid_sp_tm"] = sec.count("sp_tm") / n
        row["frac_taeniid_tm_no_sp"] = sec.count("tm_no_sp") / n
        tsec = [T["topo"][("tsol_wbps", g)][2] for g in ts if ("tsol_wbps", g) in T["topo"]]
        row["frac_tsol_secretory_sp"] = (sum(s in sl.SECRETORY for s in tsec) / len(tsec)) if tsec else np.nan
        row["secretory_majority"] = row["frac_taeniid_secretory_sp"] >= 0.5
        # model quality
        lens = [x[0] for x in topo]
        row["median_len_taeniid"] = float(np.median(lens)) if lens else np.nan
        row["median_len_tsol"] = float(np.median([T["topo"][("tsol_wbps", g)][0] for g in ts])) if ts else np.nan
        row["frac_taeniid_lt100aa"] = float(np.mean([L < 100 for L in lens])) if lens else np.nan
        row["frac_taeniid_no_met"] = float(np.mean([x[1] == 0 for x in topo])) if topo else np.nan
        verd = sorted({T["verdict"][og] for og in roots if og in T["verdict"]})
        row["module09_artefact_verdicts"] = ";".join(verd)
        row["artefact_flag"] = bool(set(verd) & ARTEFACT_VERDICTS) or row["frac_taeniid_lt100aa"] >= 0.5 or \
            row["frac_taeniid_no_met"] >= 0.5
        # domains / TE
        nm = Counter(x for m in tae for x in set(T["pfam_names"].get(m, ())))
        row["pfam_domains_taeniid_top"] = ";".join(f"{k}({v})" for k, v in
                                                   sorted(nm.items(), key=lambda kv: (-kv[1], kv[0]))[:5])
        row["frac_taeniid_no_pfam"] = float(np.mean([not T["pfam"].get(m) for m in tae]))
        n_te = sum(sl.te_flag_gene(T["pfam"].get(m, ()), T["te_flag"]) for m in ms)
        row["n_te_members"] = n_te
        row["te_derived"] = sl.te_flag_unit([n_te > 0])
        n_nodom = sum(1 for m in ms if not T["pfam"].get(m))
        row["te_suspect_no_domain"] = sl.te_suspect_no_domain(len(ms), n_nodom, row["total_taeniid"])
        row["clean"] = not (row["te_derived"] or row["artefact_flag"])
        row["clean_strict"] = row["clean"] and not row["te_suspect_no_domain"]
        # T. solium: tandem, host similarity, expression, labels
        if ts:
            gg = T["tsol"].loc[ts, ["contig", "start", "end", "contig_gene_rank"]].reset_index()
            gg = gg.rename(columns={"contig_gene_rank": "rank"})
            nt, ncl, big = sl.tandem_clusters(gg)
        else:
            nt = ncl = big = 0
        row["n_tsol_in_tandem"], row["n_tsol_tandem_clusters"], row["largest_tsol_tandem_cluster"] = nt, ncl, big
        tt = T["tsol"].loc[ts] if ts else T["tsol"].iloc[:0]
        hc = Counter(tt.host_similarity_class)
        row["tsol_host_similarity"] = ";".join(f"{k}:{v}" for k, v in sorted(hc.items()))
        row["frac_tsol_repeatmasker_ge50pct"] = float((tt.repeatmasker_exon_overlap_frac >= 0.5).mean()) if ts else np.nan
        row["n_tsol_egg_tpm10_both_cyst_lt2"] = int(tt.reviewer_egg_specific.sum()) if ts else 0
        row["max_tsol_egg_mean_TPM"] = float(tt.egg_mean_TPM.max()) if ts else np.nan
        row["max_tsol_cyst_max_TPM"] = float(tt.cyst_max_TPM.max()) if ts else np.nan
        row["n_tsol_cyst_median_ge1"] = int((tt.cyst_median_TPM >= 1).sum()) if ts else 0
        row["n_oaf_members"] = sum(1 for m in ms if m in T["oaf"])
        row["n_oaf_tsol"] = sum(1 for g in ts if ("tsol_wbps", g) in T["oaf"])
        row["n_oncA_like_members"] = sum(1 for m in ms if m in T["onc"])
        row["n_oncA_like_tsol"] = sum(1 for g in ts if ("tsol_wbps", g) in T["onc"])
        af = Counter(x for x in tt.adhesome_primary_family if x) if ts else Counter()
        row["tsol_adhesome_families"] = ";".join(f"{k}({v})" for k, v in sorted(af.items()))
        row["panel_families"] = ";".join(sorted({f for m in ms for f in T["panel"].get(m, ())}))
        hint = Counter(v for m in ms for k, v in sl.PFAM_HOST_INTERFACE_HINT.items() if k in T["pfam"].get(m, ()))
        row["pfam_host_interface_hint"] = ";".join(f"{k}({v})" for k, v in sorted(hint.items()))
        row["tsol_genes"] = ";".join(sorted(ts)[:60]) + (";..." if len(ts) > 60 else "")
        rows.append(row)
    d = pd.DataFrame(rows)
    d["any_class"] = d[["taeniid_restricted_multicopy", "Taenia_restricted_multicopy",
                        "Tsolium_restricted_multicopy", "expanded_taeniid_raw", "expanded_Taenia_raw",
                        "expanded_taeniid_norm", "expanded_Taenia_norm"]].any(axis=1)
    d["all_units"] = True
    d["screen_class"] = [
        "Tsolium_restricted_multicopy" if r.Tsolium_restricted_multicopy else
        "Taenia_restricted_multicopy" if r.Taenia_restricted_multicopy else
        "taeniid_restricted_multicopy" if r.taeniid_restricted_multicopy else
        "expanded_Taenia" if (r.expanded_Taenia_raw or r.expanded_Taenia_norm) else
        "expanded_taeniid" if (r.expanded_taeniid_raw or r.expanded_taeniid_norm) else ""
        for r in d.itertuples(index=False)]
    return d


def rank_units(U):
    """long table of ranks: level x class x filter x key (ranked WITHIN each level)"""
    return pd.concat([_rank_level(d) for _, d in U.groupby("level")], ignore_index=True)


def _rank_level(d):
    out = []
    fmask = {"all": np.ones(len(d), bool), "secretory_majority": d.secretory_majority.values,
             "clean": d.clean.values, "secretory_clean": (d.secretory_majority & d.clean).values,
             "clean_strict": d.clean_strict.values,
             "secretory_clean_strict": (d.secretory_majority & d.clean_strict).values}
    for c in CLASSES:
        cm = d[c].values.astype(bool)
        fold = "fold_Taenia_vs_ref" if "Taenia" in c else "fold_taeniid_vs_ref"
        if c.endswith("_norm"):
            fold += "_norm"
        keys = {"a_total_taeniid": "total_taeniid", "b_tsol_copies": "n_tsol_wbps", "c_fold_vs_ref": fold}
        for f in FILTERS:
            sub = d[cm & fmask[f]]
            if sub.empty:
                continue
            for kname, col in keys.items():
                v = sub[col]
                ok = v.notna()
                r = v[ok].rank(method="min", ascending=False).astype(int)
                out.append(pd.DataFrame({"level": sub.level[ok].values, "unit": sub.unit[ok].values, "class": c,
                                         "filter": f, "key": kname, "rank": r.values,
                                         "n_units_in_ranking": int(ok.sum())}))
    return pd.concat(out, ignore_index=True)


RANK_FILTERS = ["all", "clean", "clean_strict", "secretory_majority", "secretory_clean", "secretory_clean_strict"]


def ranking_class(screen_class, raw):
    if screen_class in ("taeniid_restricted_multicopy", "Taenia_restricted_multicopy", "Tsolium_restricted_multicopy"):
        return "taeniid_restricted_multicopy"
    if screen_class in ("expanded_Taenia", "expanded_taeniid"):
        return f"{screen_class}_{'raw' if raw else 'norm'}"
    return ""


def bin_of(c):
    tot11 = sum(c.get(s, 0) for s in FLAT11)
    return sl.BASELINE_BIN if all(c.get(s, 0) == 1 for s in FLAT11) else sl.size_bin(tot11)


def focal_summary(focal, gene_unit, Ui, R, factors):
    """one row per focal family x level: the family as a gene set (classified by the same rule on its own
    per-species counts, raw and normalised) and the unit holding most of its members at root_OG / SF_strict /
    N7_HOG, with the reason for (non-)membership in each class and ranks under the six filters side by side"""
    rk = R.set_index(["level", "unit", "class", "filter", "key"])["rank"].to_dict()
    nr = R.groupby(["level", "class", "filter", "key"]).n_units_in_ranking.first().to_dict()
    rows = []
    for fname, genes in focal.items():
        cnt = Counter(t for t, _ in genes if t in sl.SPECIES)
        c = {s: cnt.get(s, 0) for s in sl.SPECIES}
        if sum(c[s] for s in sl.TAENIIDAE) == 0:
            continue
        nc = sl.normalise_counts(c, factors.get(bin_of(c), {}))
        k1, k2 = sl.expansion_calls(c), sl.expansion_calls(nc)
        cls_raw = [x for x in ("Tsolium_restricted_multicopy", "Taenia_restricted_multicopy",
                               "taeniid_restricted_multicopy", "expanded_Taenia", "expanded_taeniid") if k1[x]]
        rows.append(dict(focal_family=fname, level="gene_set", unit="(all member genes)", n_units_holding=np.nan,
                         n_members_in_unit=sum(c.values()), frac_family_in_unit=1.0,
                         **{f"n_{s}": c[s] for s in sl.SPECIES},
                         restriction_level=k1["restriction_level"], classes_raw=";".join(cls_raw),
                         expanded_Taenia_norm=k2["expanded_Taenia"], expanded_taeniid_norm=k2["expanded_taeniid"],
                         fold_Taenia_raw=k1["fold_Taenia_vs_ref"], fold_Taenia_norm=k2["fold_Taenia_vs_ref"],
                         why_raw=sl.explain_calls(c), why_norm=sl.explain_calls(nc),
                         note="gene-set view: copy numbers of the family's member genes, any orthogroup"))
        for lvl in ("root_OG", "SF_strict", "N7_HOG"):
            gu = gene_unit[lvl]
            cu = Counter(gu[m] for m in genes if m in gu)
            if not cu:
                continue
            unit, nm = sorted(cu.items(), key=lambda kv: (-kv[1], kv[0]))[0]
            if (lvl, unit) not in Ui.index:
                continue
            ur = Ui.loc[(lvl, unit)]
            uc = {s: int(ur[f"n_{s}"]) for s in sl.SPECIES}
            sc = ur.screen_class if isinstance(ur.screen_class, str) else ""
            raw = bool(ur.get("expanded_Taenia_raw", False) or ur.get("expanded_taeniid_raw", False))
            rc = ranking_class(sc, raw)
            row = dict(focal_family=fname, level=lvl, unit=unit, n_units_holding=len(cu), n_members_in_unit=nm,
                       frac_family_in_unit=nm / sum(cu.values()), **{f"n_{s}": uc[s] for s in sl.SPECIES},
                       restriction_level=ur.restriction_level, classes_raw=sc,
                       expanded_Taenia_norm=bool(ur.get("expanded_Taenia_norm", False)),
                       expanded_taeniid_norm=bool(ur.get("expanded_taeniid_norm", False)),
                       fold_Taenia_raw=ur.fold_Taenia_vs_ref, fold_Taenia_norm=ur.get("fold_Taenia_vs_ref_norm", np.nan),
                       why_raw=(sl.explain_calls(uc) if lvl != "N7_HOG" else
                                f"N7 HOG: restriction judged on parent root OG {ur.root_ogs} -> {ur.restriction_level}; "
                                "class (iii) not computed at N7"),
                       why_norm="", secretory_majority=ur.secretory_majority, te_derived=ur.te_derived,
                       te_suspect_no_domain=ur.te_suspect_no_domain, artefact_flag=ur.artefact_flag,
                       frac_tsol_repeatmasker_ge50pct=ur.frac_tsol_repeatmasker_ge50pct,
                       giant_component=ur.get("giant_component", ""), ranking_class=rc,
                       rank_all_units_a=f"{int(ur.rank_all_units_a_total_taeniid)}/{int(ur.n_units_in_level)}")
            for f in RANK_FILTERS:
                for key in ("a_total_taeniid", "b_tsol_copies"):
                    if not rc:
                        v = "no class"
                    else:
                        r_ = rk.get((lvl, unit, rc, f, key))
                        v = f"{int(r_)}/{int(nr[(lvl, rc, f, key)])}" if r_ is not None else "excluded by filter"
                    row[f"rank_{f}_{key[0]}"] = v
            rows.append(row)
    return pd.DataFrame(rows)


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--membership", default=sl.DEFAULT_MEMBERSHIP, choices=sl.MEMBERSHIP_VERSIONS,
                    help="family membership version (frozen loader; round0 = named baseline)")
    ap.add_argument("--panel-membership", default=str(sl.DEFAULT_PANEL))
    ap.add_argument("--rebuild-links", action="store_true", help="re-read the DIAMOND files (heavy step)")
    ap.add_argument("--links-only", action="store_true", help="only build the cached DIAMOND link table")
    ap.add_argument("--outdir", default=str(sl.RES))
    ap.add_argument("--focal-only-suffix", default="",
                    help="membership sensitivity run (e.g. .membership_round0): write only the focal tables and the "
                         "run.json with this suffix (units, ranks, superfamilies do not depend on membership)")
    a = ap.parse_args()
    t0 = time.time()
    out = Path(a.outdir)
    sfx = a.focal_only_suffix

    og_of, root_members = root_membership()
    links = build_links(og_of, force=a.rebuild_links)
    if a.links_only:
        return
    sf_maps, pair_tabs, ces_n = superfamilies(og_of, root_members, links)

    # ---------------- shared context
    te_flag, _, _ = sl.load_te_accessions()
    ctx = dict(te_flag=te_flag, root_members=root_members)
    ctx["pfam"] = sl.gene_pfam_sets()
    ctx["pfam_names"] = sl.gene_pfam_names(sl.TAENIIDAE)
    rules = sl.load_module08_rules()
    topo = {}
    for t in sl.TAENIIDAE:
        st = sl.species_topology(t, rules)
        for r in st.itertuples(index=False):
            topo[(t, r.gene_id)] = (r.length, r.met, r.secreted_or_surface_pred)
    ctx["topo"] = topo
    ann = pd.read_csv(sl.RES / "tsol_gene_annotation_genomewide.tsv", sep="\t", keep_default_na=False,
                      na_values=[""], dtype={"adhesome_primary_family": str})
    ann["adhesome_primary_family"] = ann.adhesome_primary_family.fillna("")
    ann["reviewer_egg_specific"] = ((ann[[f"egg_TPM_{x}" for x in sl.EGG_LIBS]] >= 10).all(axis=1) &
                                    (ann.cyst_max_TPM < 2)).astype(int)
    ctx["tsol"] = ann.set_index("gene_id")
    go = pd.read_csv(sl.RES / "tsol_gene_orthology.tsv", sep="\t", dtype=str, keep_default_na=False)
    ctx["robust"] = dict(zip(go.gene_id, go.phyletic_class_robust))
    ex = pd.read_csv(sl.RES / "expansions.tsv", sep="\t", dtype=str, keep_default_na=False)
    ctx["verdict"] = {h: v for h, v in zip(ex.HOG, ex.artefact_verdict) if v}
    ctx["oaf"] = sl.load_membership(a.membership, "OAF")
    ctx["onc"] = sl.load_membership(a.membership, "oncA_like")
    panel = sl.load_panel(a.panel_membership)
    pg = defaultdict(set)
    if panel is not None:
        for t, g, f in panel.itertuples(index=False):
            pg[(t, g)].add(f)
    ctx["panel"] = pg
    byb = pd.read_csv(sl.RES / "large_family_share_by_bin.tsv", sep="\t")
    byb = byb[(byb.level == "root_OG_flatworms11") & (byb.te_filter == "excl_TE")]
    ctx["factors"] = {b: dict(zip(s.species, s.relative_yield)) for b, s in byb.groupby("size_bin")}

    # ---------------- units
    units = []
    units.append(build_units("root_OG", dict(root_members), {og: [og] for og in root_members}, ctx))
    n7 = pd.read_csv(sl.OF_DIR / "Phylogenetic_Hierarchical_Orthogroups/N7.tsv", sep="\t", dtype=str)
    n7 = n7.rename(columns={c: c.replace(".fa", "") for c in n7.columns})
    n7m, n7r = {}, {}
    for r in n7.itertuples(index=False):
        rr = r._asdict()
        ms = [(s, x.split("|", 1)[1]) for s in sl.TAENIIDAE for x in sl.split_ids(rr.get(s))]
        n7m[rr["HOG"]] = ms
        n7r[rr["HOG"]] = [rr["OG"]]
    units.append(build_units("N7_HOG", n7m, n7r, ctx))
    comp_sizes = []
    for name, mp in sf_maps.items():
        cm, cr = defaultdict(list), defaultdict(list)
        for og, c in mp.items():
            cm[c].extend(root_members[og])
            cr[c].append(og)
        u = build_units(name, cm, cr, ctx)
        ncg = {c: sum(ces_n[og] for og in ogs) for c, ogs in cr.items()}
        u["n_cestode_genes"] = u.unit.map(ncg)
        u["giant_component"] = (u.n_root_ogs > GIANT_OGS) | (u.n_cestode_genes > GIANT_GENES)
        units.append(u)
        sz = pd.Series({c: len(v) for c, v in cr.items()})
        for lo, hi in ((1, 1), (2, 2), (3, 5), (6, 10), (11, 50), (51, 200), (201, 10 ** 9)):
            m = (sz >= lo) & (sz <= hi)
            comp_sizes.append(dict(variant=name, n_root_ogs_in_component=f"{lo}-{hi}" if hi < 10 ** 9 else f">={lo}",
                                   n_components=int(m.sum()),
                                   n_cestode_genes=int(sum(ncg[c] for c in sz.index[m]))))
        comp_sizes.append(dict(variant=name, n_root_ogs_in_component="largest", n_components=int(sz.max()),
                               n_cestode_genes=int(max(ncg.values()))))
    U = pd.concat(units, ignore_index=True)
    for c in ("n_cestode_genes", "giant_component"):
        if c in U:
            U[c] = U[c].astype("object").where(U[c].notna(), "")
    R = rank_units(U)
    for lvl, idx in U.groupby("level").groups.items():
        U.loc[idx, "rank_all_units_a_total_taeniid"] = U.loc[idx, "total_taeniid"].rank(method="min", ascending=False)
        U.loc[idx, "rank_all_units_b_tsol"] = U.loc[idx, "n_tsol_wbps"].rank(method="min", ascending=False)
        U.loc[idx, "n_units_in_level"] = len(idx)
    Rg = {k: g for k, g in R.groupby(["level", "unit"])}
    empty = R.iloc[:0]

    # wide ranks for the 'any_class' and 'all_units' rankings
    w = R[R["class"].isin(["any_class", "taeniid_restricted_multicopy", "expanded_Taenia_raw"]) &
          (R.key != "c_fold_vs_ref")]
    w = w.assign(col="rank_" + w["class"] + "_" + w["filter"] + "_" + w.key.str[:1]).pivot_table(
        index=["level", "unit"], columns="col", values="rank", aggfunc="first")
    U = U.merge(w.reset_index(), on=["level", "unit"], how="left")
    U = U.sort_values(["level", "total_taeniid", "unit"], ascending=[True, False, True])
    if not sfx:
        sl.write_tsv(U, out / "taeniid_expansion_screen_units.tsv", float_format="%.4g")
        sl.write_tsv(R.sort_values(["level", "class", "filter", "key", "rank", "unit"]),
                     out / "taeniid_expansion_screen_ranks_long.tsv")
        sl.write_tsv(pd.DataFrame(comp_sizes), out / "taeniid_expansion_screen_superfamily_sizes.tsv")

    # ---------------- superfamily map
    sfm = pd.DataFrame({"root_og": sorted(root_members)})
    sfm["n_cestode_members"] = sfm.root_og.map(ces_n)
    for name, mp in sf_maps.items():
        sfm[name] = sfm.root_og.map(mp)
        sz = sfm.groupby(name).root_og.transform("size")
        sfm[f"{name}_n_ogs"] = sz
    sfm = sfm[(sfm.n_cestode_members > 0)]
    if not sfx:
        sl.write_tsv(sfm, out / "superfamily_components.tsv")

    # ---------------- top tables
    top = []
    for (lvl, c, f, k), sub in R.groupby(["level", "class", "filter", "key"]):
        s = sub.sort_values(["rank", "unit"]).head(30)
        top.append(s)
    top = pd.concat(top, ignore_index=True)
    cols = ["level", "unit", "screen_class", "total_taeniid", "n_tsol_wbps", "n_tsag", "n_tasi", "n_tmul", "n_htae",
            "n_emul", "n_egra", "n_hmic", "n_mcor", "n_sman", "n_smed", "n_mlig", "n_hsap", "n_sscr",
            "fold_taeniid_vs_ref", "fold_Taenia_vs_ref", "frac_taeniid_secretory_sp", "frac_taeniid_gpi",
            "te_derived", "te_suspect_no_domain", "frac_tsol_repeatmasker_ge50pct", "artefact_flag",
            "module09_artefact_verdicts",
            "median_len_taeniid", "frac_taeniid_lt100aa", "n_tsol_in_tandem", "pfam_domains_taeniid_top",
            "tsol_host_similarity", "n_tsol_egg_tpm10_both_cyst_lt2", "max_tsol_egg_mean_TPM", "n_oaf_members",
            "n_oncA_like_members", "tsol_adhesome_families", "panel_families", "pfam_host_interface_hint",
            "tsol_genes", "root_ogs"]
    top = top.merge(U[cols], on=["level", "unit"], how="left")
    if not sfx:
        sl.write_tsv(top, out / "taeniid_expansion_screen_top.tsv", float_format="%.4g")

    # ---------------- focal ranks
    focal = {"OAF": ctx["oaf"], "oncA_like": ctx["onc"]}
    if panel is not None:
        for f, sub in panel.groupby("panel_family"):
            focal[f"panel:{f}"] = set(zip(sub.tag, sub.gene_id))
    else:   # fallback only (before agent A's panel existed): reviewer-named Pfam families and GP50 genes
        for acc, nm in sl.PFAM_HOST_INTERFACE_HINT.items():
            focal[f"pfam_hint:{nm}({acc})"] = {k for k, v in ctx["pfam"].items() if acc in v}
        focal["GP50_like(" + ",".join(GP50_GENES) + ")"] = {("tsol_wbps", g) for g in GP50_GENES}
    gene_unit = {}
    for lvl, mp in [("root_OG", {m: og for og, ms in root_members.items() for m in ms})]:
        gene_unit[lvl] = mp
    gene_unit["N7_HOG"] = {m: h for h, ms in n7m.items() for m in ms}
    for name, mp in sf_maps.items():
        gene_unit[name] = {m: mp[og] for og, ms in root_members.items() for m in ms}
    Ui = U.set_index(["level", "unit"])
    frows = []
    for fname, genes in focal.items():
        for lvl, gu in gene_unit.items():
            cu = Counter(gu[m] for m in genes if m in gu)
            n_unassigned = sum(1 for m in genes if m not in gu)
            for unit, nmem in sorted(cu.items(), key=lambda kv: (-kv[1], kv[0])):
                if (lvl, unit) not in Ui.index:
                    continue
                ur = Ui.loc[(lvl, unit)]
                base = dict(focal_family=fname, level=lvl, unit=unit, n_focal_members_in_unit=nmem,
                            n_focal_members_not_in_level=n_unassigned, unit_total_taeniid=ur.total_taeniid,
                            unit_n_tsol=ur.n_tsol_wbps, unit_screen_class=ur.screen_class,
                            unit_secretory_majority=ur.secretory_majority, unit_clean=ur.clean,
                            unit_te_suspect_no_domain=ur.te_suspect_no_domain, unit_te_derived=ur.te_derived, unit_artefact_flag=ur.artefact_flag,
                            unit_giant_component=ur.get("giant_component", ""),
                            unit_n_oaf=ur.n_oaf_members, unit_n_oncA_like=ur.n_oncA_like_members)
                base.update(rank_all_units_a_total_taeniid=ur.rank_all_units_a_total_taeniid,
                            rank_all_units_b_tsol=ur.rank_all_units_b_tsol, n_units_in_level=ur.n_units_in_level)
                rr = Rg.get((lvl, unit), empty)
                if rr.empty:
                    frows.append(dict(base, **{"class": "none", "filter": "", "key": "", "rank": np.nan,
                                               "n_units_in_ranking": np.nan}))
                for x in rr.itertuples(index=False):
                    frows.append(dict(base, **{"class": x[2], "filter": x[3], "key": x[4], "rank": x[5],
                                               "n_units_in_ranking": x[6]}))
    for name in REVIEWER_OGS:
        for lvl in ["root_OG"] + list(sf_maps):
            unit = name if lvl == "root_OG" else sf_maps[lvl][name]
            ur = Ui.loc[(lvl, unit)]
            base = dict(focal_family=f"reviewer_named:{name}", level=lvl, unit=unit,
                        n_focal_members_in_unit=int(ur.total_all), n_focal_members_not_in_level=0,
                        unit_total_taeniid=ur.total_taeniid, unit_n_tsol=ur.n_tsol_wbps,
                        unit_screen_class=ur.screen_class, unit_secretory_majority=ur.secretory_majority,
                        unit_clean=ur.clean, unit_te_suspect_no_domain=ur.te_suspect_no_domain,
                        unit_te_derived=ur.te_derived, unit_artefact_flag=ur.artefact_flag,
                        unit_giant_component=ur.get("giant_component", ""),
                        unit_n_oaf=ur.n_oaf_members, unit_n_oncA_like=ur.n_oncA_like_members)
            base.update(rank_all_units_a_total_taeniid=ur.rank_all_units_a_total_taeniid,
                        rank_all_units_b_tsol=ur.rank_all_units_b_tsol, n_units_in_level=ur.n_units_in_level)
            rr = Rg.get((lvl, unit), empty)
            if rr.empty:
                frows.append(dict(base, **{"class": "none", "filter": "", "key": "", "rank": np.nan,
                                           "n_units_in_ranking": np.nan}))
            for x in rr.itertuples(index=False):
                frows.append(dict(base, **{"class": x[2], "filter": x[3], "key": x[4], "rank": x[5],
                                           "n_units_in_ranking": x[6]}))
    F = pd.DataFrame(frows)
    memb = "round0" if "round0" in sfx else ("custom" + sfx if sfx else "round1_frozen")
    F.insert(0, "membership", memb)
    if sfx:   # compact sensitivity table: only the membership-dependent rows
        F = F[F.focal_family.isin(["OAF", "oncA_like"])]
    sl.write_tsv(F, out / f"taeniid_expansion_screen_focal_ranks{sfx}.tsv")
    FS = focal_summary(focal, gene_unit, Ui, R, ctx["factors"])
    FS.insert(0, "membership", memb)
    if sfx:
        FS = FS[FS.focal_family.isin(["OAF", "oncA_like"])]
    sl.write_tsv(FS, out / f"taeniid_expansion_screen_focal_summary{sfx}.tsv", float_format="%.4g")

    run = dict(script="workflow/09_orthology/22_family_agnostic_screen.py", sf_rules=SF_RULES,
               giant_component=dict(max_ogs=GIANT_OGS, max_cestode_genes=GIANT_GENES),
               classes=CLASSES, filters=FILTERS, n_links=int(len(links)),
               n_units={k: int(v) for k, v in U.level.value_counts().items()},
               versions=sl.tool_versions(),
               inputs=sl.membership_inputs_record(membership=a.membership,
                                                  panel_membership=a.panel_membership,
                                                  te_pfam_accessions=sl.TE_TABLE, links_cache=LINKS,
                                                  annotation=sl.RES / "tsol_gene_annotation_genomewide.tsv",
                                                  share_by_bin=sl.RES / "large_family_share_by_bin.tsv"))
    run["n_multilabel_oaf_and_oncA_like"] = len(ctx["oaf"] & ctx["onc"])
    sl.write_json(run, out / f"taeniid_expansion_screen{sfx}.run.json")
    print(f"done in {time.time() - t0:.0f} s; units: " + ", ".join(f"{k} {v}" for k, v in run["n_units"].items()),
          file=sys.stderr)


if __name__ == "__main__":
    main()
