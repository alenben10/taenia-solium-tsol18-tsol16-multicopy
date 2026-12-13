#!/usr/bin/env python
"""Re-derive the adhesome of all 15 gene sets on the FINAL round-1 oncosphere-antigen family (OAF) membership.

Change applied (everything else is module 08 unchanged):
  * family `taeniid_onco_antigen` = OAF UNIT-BEARING genes of the module-10 round-1 unit-level rule
    (results/antigen_family/family_union_genes.tsv, family_class OAF_member or OAF_oncA_mixed; per gene set).
    Module-08 homology labels (antigen_hom_strong/_weak) on genes that are NOT members are removed; members get the
    label with evidence `oaf_canonical` (passed to the module-08 class rule as antigen_hom_strong). Members missing
    from module 08 are added (topology computed with the module-08 code; no TMbed -> KD fallback).
  * oncA-like-only genes (family_class oncA_like) get NO family label from this module: like every other FnIII
    protein they enter the adhesome only through their own domain evidence (e.g. Pfam fn3 GA), exactly as module 08
    does; `oncA_like_FnIII_group` is reported as a separate count row (= oncA-like UNIT-BEARING genes, i.e. incl. the
    OAF_oncA_mixed genes, which are therefore ALSO in the OAF row: the two rows overlap and are never added).
  * T. solium (WBPS) UniProt SignalP cross-check (used only by the conservative SP rule) comes through the
    sequence-validated crosswalk (1:1 relations only; not through GenBank fusion models).
Rules (architecture class, topology, strict/permissive, surface, uniform comparative topology) are the module-08
functions, imported verbatim from workflow/08_adhesome/40_topology_classify.py (intlib.load_module08_rules).
As a regression check, every gene whose family evidence did not change is re-classified and compared with the
stored module-08 call (results/integrated/work/recompute_regression.tsv; must be 100 % identical). Since S3-04 (round
2) module 08 itself assigns the OAF family from the frozen membership (evidence oaf_canonical; its per-gene table has
the column family_count_class): then the OAF members are regression-checked too and the recount must be an IDENTITY
(no gene added or removed, no label changed, every checked gene identical); otherwise this step stops (exit 1).

Definitions (R3-31): two topologies exist and every count says which one it uses.
  in_strict          T. solium gene-level topology of module 08 (TMbed + DeepSig + PredGPI; WBPS19 models)
  in_strict_uniform  uniform cross-species topology (DeepSig + Kyte-Doolittle, same for every gene set)
  cross-species tables (family_counts_by_species_canonical.tsv, comparative_stats_canonical.tsv): definition
  'permissive' = permissive set minus the T. solium secretome-only InterPro genes (uniformity exclusion of module 08),
  'strict' = in_strict_uniform on that set. Column definition_label spells this out.

Withdrawn in round 1 (team scope/stats, results/adhesome/withdrawn_statistics.tsv): the exploratory rank tests,
their multiple-testing correction, the standardised T. solium scores, the effect-size statistic and the (withdrawn) outlier flag
that this script used to compute. Descriptive counts, rates, ranges and log2 ratios remain; inference about
cross-species differences is replaced by module 08's stability tables (call_stability.tsv) and by
51_comparative_effects.py (run on this table by 03b_comparative_effects.py).

Outputs
  results/integrated/work/all_species_adhesome_canonical.tsv   (all gene sets, permissive, canonical)
  results/integrated/adhesome_counts_canonical.tsv             per gene set: sizes module 08 -> round 1
  results/integrated/family_counts_by_species_canonical.tsv    module-08 layout, canonical definition
  results/integrated/comparative_stats_canonical.tsv           descriptive cross-species summary (no tests)
"""
import re
import sys
from collections import defaultdict
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
from intlib import (ADH, ADHW, CROSSWALK_VALID, DOM, HOSTS, OTHERFLAT, OUT, REPO, TAEN, TAGS, TOPO,  # noqa: E402
                    WORK, families_config, load_family_union, load_module08_rules, parse_segments, proteome,
                    proteome_seqids, tsv, write_tsv)

M8 = load_module08_rules()
HIGH_EV = {"pfam_ga", "ipr_other", "antigen_hom_strong", "oaf_canonical"}
EVRANK = {"pfam_ga": 0, "ipr_other": 1, "oaf_canonical": 2, "antigen_hom_strong": 2, "antigen_hom_weak": 3,
          "pfam_subga": 4}
FAM = families_config()
PREC = dict(zip(FAM.family_id, FAM.precedence))
TIER = dict(zip(FAM.family_id, FAM.tier))
ONCO = "taeniid_onco_antigen"
GROUP = {**{t: "Taeniidae" for t in TAEN}, "tsol_gb": "Taeniidae (GenBank annot.)", "hmic": "other cestode",
         "mcor": "other cestode", "sman": "trematode", "smed": "free-living", "mlig": "free-living",
         "hsap": "host", "sscr": "host"}


def gff_feats(p, feat):
    d = {}
    if not Path(p).exists():
        return d
    for line in open(p):
        f = line.rstrip("\n").split("\t")
        if len(f) > 5 and f[2] == feat:
            d[f[0]] = (int(f[3]), int(f[4]), float(f[5]))
    return d


def uniprot_tsol():
    """WBPS gene -> UniProt (UP001732900) acc + SignalP flag, through the validated crosswalk (1:1 relations)."""
    up = tsv(TOPO / "uniprot/UP001732900.tsv", dtype=str).fillna("")
    up = up.set_index("Gene Names (ORF)")
    cw = tsv(CROSSWALK_VALID, dtype=str).fillna("")
    ok = cw[cw.validated_relation.isin(["identical", "confirmed_variant", "relinked", "new_link"])]
    out = {}
    for r in ok.itertuples():
        if r.tsol_gb_gene in up.index and r.validated_wbps_gene:
            u = up.loc[r.tsol_gb_gene]
            if isinstance(u, pd.DataFrame):
                u = u.iloc[0]
            out.setdefault(r.validated_wbps_gene, dict(uniprot_acc=u["Entry"], up_sp="yes" if u["Signal peptide"] else "no"))
    return out


def classify(tag, g, seq, sid, fe, P, ds, gpi, tmb, dom_rows, stored=None, up=None):
    """Module-08 classification of one gene. fe: family -> evidence (canonical evidence names)."""
    L = len(seq); met = seq[:1] == "M"
    adh = {f: e for f, e in fe.items() if TIER.get(f) != "legacy_not_adhesion"}
    hi = {f for f, e in adh.items() if e in HIGH_EV}
    fe_rule = {f: ("antigen_hom_strong" if e == "oaf_canonical" else e) for f, e in adh.items()}
    cat = sorted(M8["CATALYTIC"][a] for a in P if a in M8["CATALYTIC"])
    intr = bool(P & M8["INTRACELLULAR"])
    if stored is not None:   # topology is independent of family labels: reuse module-08 values
        sp_call = stored["sp_call"]; segs = parse_segments(stored["tm_segments"])
        gpi_call = stored["gpi_call"] == "yes"; n_sp = int(stored["n_sp_tools"])
        tm_source = stored["tm_source"]
        sp_ds = stored["sp_deepsig"] == "yes"
        sp_end_u = int(float(stored["sp_deepsig_end"])) if sp_ds and str(stored["sp_deepsig_end"]) not in ("", "nan") else 0
        gp = gpi.get(sid)
    else:
        sp_ds = sid in ds
        lab = tmb.get(sid)
        sp_tmb = None if lab is None else lab.startswith("S")
        sp_end = ds[sid][1] if sp_ds else 0
        if sp_tmb:
            sp_end = max(sp_end, len(lab) - len(lab.lstrip("S")))
        n_sp = int(sp_ds) + int(bool(sp_tmb))
        sp_call = "yes" if n_sp > 0 else ("unknown" if not met else "no")
        if lab is not None:
            segs = [s for s in M8["tm_segments"](lab) if s[0] > sp_end]; tm_source = "TMbed"
        else:
            segs = M8["kd_segments"](seq, sp_end); tm_source = "KD_hydropathy_fallback"
        gp = gpi.get(sid)
        gpi_call = bool(gp and gp[2] >= 0.70 and sp_call == "yes")
        if gpi_call and segs and segs[-1][0] >= L - 40:
            segs = segs[:-1]
        sp_end_u = ds[sid][1] if sp_ds else 0
    ntm = len(segs)
    tclass, side = M8["topo"](sp_call, gpi_call, segs, L)
    # adhesion-domain midpoints (high-confidence sources only), antigen region only for canonical members
    adh_mid = []
    adh_pf = M8_ADH_PFAMS
    for x in dom_rows:
        src = x["source"]
        if src.startswith("antigen_hom"):
            if fe.get(ONCO) != "oaf_canonical":
                continue
            adh_mid.append((x["start"] + x["end"]) // 2); continue
        high_src = src == "pfam_ga" or src.startswith("ipr_other")
        if high_src and (src != "pfam_ga" or x["acc"] in adh_pf):
            adh_mid.append((x["start"] + x["end"]) // 2)
    if fe.get(ONCO) == "oaf_canonical" and not any(x["source"].startswith("antigen_hom") for x in dom_rows):
        adh_mid.append(L // 2 + 1)   # no antigen-homology coordinates: use the protein midpoint
    surface = M8["surf"](adh_mid, side, tclass, L)
    if up is not None:
        upsp = up.get("up_sp", "")
    else:
        upsp = stored.get("up_sp", "") if stored is not None else ""
    cons_sp = "yes" if (n_sp == 2 or (n_sp == 1 and upsp == "yes")) else ("unknown" if not met else "no")
    if cons_sp == sp_call:
        tclass_c, surface_c = tclass, surface
    else:
        gpi_c = bool(gp and gp[2] >= 0.70 and cons_sp == "yes")
        tclass_c, side_c = M8["topo"](cons_sp, gpi_c, segs, L)
        surface_c = M8["surf"](adh_mid, side_c, tclass_c, L)
    ac = M8["arch_class"](fe_rule, hi, P, cat, intr, ntm, sp_call, gpi_call, tclass, L)
    sp_u = "yes" if sp_ds else ("unknown" if not met else "no")
    segs_u = M8["kd_segments"](seq, sp_end_u)
    gpi_u = bool(gp and gp[2] >= 0.70 and sp_u == "yes")
    if gpi_u and segs_u and segs_u[-1][0] >= L - 40:
        segs_u = segs_u[:-1]
    tclass_u, _ = M8["topo"](sp_u, gpi_u, segs_u, L)
    ac_u = M8["arch_class"](fe_rule, hi, P, cat, intr, len(segs_u), sp_u, gpi_u, tclass_u, L)
    pool = hi if hi else set(adh)
    prim = min(pool, key=PREC.get)
    best = min(adh.values(), key=EVRANK.get)
    if ac != "uncertain": ureason = ""
    elif not hi: ureason = "low_confidence_evidence_only"
    elif tclass == "unknown_nterm_incomplete": ureason = "nterm_incomplete_no_tm"
    elif tclass == "no_sp_no_tm": ureason = "no_sp_no_tm_without_intracellular_evidence"
    else: ureason = "other"
    return dict(species_tag=tag, gene_id=g, seq_id=sid, protein_length=L, starts_with_met=int(met),
                families=";".join(sorted(adh, key=PREC.get)),
                family_evidence=";".join(f"{f}:{adh[f]}" for f in sorted(adh, key=PREC.get)),
                n_families=len(adh), primary_family=prim, primary_tier=TIER[prim], primary_evidence=adh[prim],
                best_evidence=best, high_conf_families=";".join(sorted(hi, key=PREC.get)),
                architecture_class=ac, uncertain_reason=ureason, catalytic_domains=";".join(cat),
                sp_call=sp_call, n_sp_tools=n_sp, tm_source=tm_source, n_tm=ntm,
                tm_segments=";".join(f"{a}-{b}{o}" for a, b, o in segs), gpi_call="yes" if gpi_call else "no",
                predgpi_score=(gp[2] if gp else ""), topology_class=tclass, surface_candidate=surface,
                sp_call_conservative=cons_sp, topology_class_conservative=tclass_c,
                surface_candidate_conservative=surface_c,
                in_strict=int(bool(hi) and ac in M8["STRICT_CLASSES"]),
                topology_class_uniform=tclass_u, architecture_class_uniform=ac_u,
                in_strict_uniform=int(bool(hi) and ac_u in M8["STRICT_CLASSES"]))


def adh_pfams():
    s = {a for _, r in FAM.iterrows() if r.tier != "legacy_not_adhesion" for a in r.pfam_accessions.split(";") if a}
    sup = REPO / "workflow/08_adhesome/family_definition_supplement.tsv"
    if sup.exists():   # (now merged into the config; kept for idempotence)
        for x in tsv(sup, dtype=str).fillna("").add_pfam_accessions:
            s |= {a for a in x.split(";") if a}
    return s


M8_ADH_PFAMS = adh_pfams()


def main():
    old = tsv(ADHW / "all_species_adhesome_genes.tsv", dtype={"gene_id": str}, keep_default_na=False)
    U = load_family_union()
    pf = U[U.count_class.isin(["OAF_only", "OAF_oncA_mixed"])]          # OAF unit-bearing genes
    canon = {t: set(x.gene_id) for t, x in pf.groupby("tag")}
    upw = uniprot_tsol()
    out, regress = [], []
    for tag in TAGS:
        o = old[old.species_tag == tag].set_index("gene_id")
        F = canon.get(tag, set())
        seqs = proteome(tag); sids = proteome_seqids(tag)
        ds = gff_feats(TOPO / f"deepsig/{tag}.deepsig.gff3", "Signal peptide")
        gpi = gff_feats(TOPO / f"predgpi_out/{tag}.predgpi.gff3", "GPI-anchor")
        tmb = {}
        tp = TOPO / f"tmbed/{tag}.tmbed.tsv"
        if tp.exists():
            for line in open(tp):
                f = line.rstrip("\n").split("\t")
                if f[0] != "seq_id": tmb[f[0]] = f[2]
        pfam = tsv(DOM / f"{tag}.pfam.tsv", usecols=["gene_id", "pfam_acc"], dtype={"gene_id": str})
        pfset = pfam.groupby("gene_id").pfam_acc.apply(set).to_dict()
        doms = tsv(ADHW / f"{tag}.domains.tsv", dtype={"gene_id": str})
        drows = defaultdict(list)
        for x in doms.itertuples():
            drows[x.gene_id].append(dict(start=int(x.start), end=int(x.end), source=x.source, acc=x.acc))
        genes = sorted(set(o.index) | F)
        for g in genes:
            st = o.loc[g].to_dict() if g in o.index else None
            fe = dict(x.split(":") for x in st["family_evidence"].split(";")) if st else {}
            fe_old = dict(fe)
            if g in F:
                fe[ONCO] = "oaf_canonical"
            else:
                fe.pop(ONCO, None)
            adh = {f: e for f, e in fe.items() if TIER.get(f) != "legacy_not_adhesion"}
            if not adh:
                out.append(dict(species_tag=tag, gene_id=g, removed_from_permissive=1, families_old=st["families"],
                                architecture_class_old=st["architecture_class"], in_strict_old=int(st["in_strict"]),
                                in_strict_uniform_old=int(st["in_strict_uniform"]),
                                surface_candidate_old=st["surface_candidate"]))
                continue
            up = upw.get(g, {}) if tag == "tsol_wbps" else None
            r = classify(tag, g, seqs[g], sids[g], fe, pfset.get(g, set()), ds, gpi, tmb, drows.get(g, []),
                         stored=st, up=up)
            r["removed_from_permissive"] = 0
            r["added_canonical_member"] = int(st is None)
            r["onco_label_changed"] = int(fe_old.get(ONCO) != fe.get(ONCO))
            if st is not None:
                r.update(families_old=st["families"], architecture_class_old=st["architecture_class"],
                         in_strict_old=int(st["in_strict"]), in_strict_uniform_old=int(st["in_strict_uniform"]),
                         surface_candidate_old=st["surface_candidate"],
                         surface_candidate_conservative_old=st["surface_candidate_conservative"],
                         architecture_class_uniform_old=st["architecture_class_uniform"],
                         primary_family_old=st["primary_family"])
                if fe_old.get(ONCO) == fe.get(ONCO):   # unchanged label (incl. members of a post-S3-04 table): check
                    same = {k: str(r[k]) == str(st[k]) for k in ("architecture_class", "in_strict", "surface_candidate",
                                                                  "topology_class", "architecture_class_uniform",
                                                                  "in_strict_uniform", "primary_family")}
                    if tag != "tsol_wbps":
                        same["surface_candidate_conservative"] = str(r["surface_candidate_conservative"]) == str(st["surface_candidate_conservative"])
                    regress.append(dict(species_tag=tag, gene_id=g, **same))
            if up:
                r.update(uniprot_acc=up["uniprot_acc"], up_sp=up["up_sp"])
            out.append(r)
        print(tag, len(genes), file=sys.stderr)
    A = pd.DataFrame(out)
    write_tsv(A, WORK / "all_species_adhesome_canonical.tsv")
    Rg = pd.DataFrame(regress)
    write_tsv(Rg, WORK / "recompute_regression.tsv")
    chk = Rg.drop(columns=["species_tag", "gene_id"]).all(axis=1)
    print(f"regression: {int(chk.sum())}/{len(chk)} unchanged genes reproduce module 08 exactly", file=sys.stderr)
    if not chk.all():
        print(Rg[~chk].head(20).to_string(), file=sys.stderr)
    if "family_count_class" in old.columns:   # module 08 already on the frozen membership (S3-04): identity check
        kept = A[A.removed_from_permissive == 0]
        n_chg = dict(removed=int(A.removed_from_permissive.sum()), added=int(kept.added_canonical_member.sum()),
                     label_changed=int(kept.onco_label_changed.sum()), not_identical=int((~chk).sum()),
                     not_checked=len(kept) - len(Rg))
        print(f"identity check (module 08 on the frozen membership): {n_chg}", file=sys.stderr)
        if any(n_chg.values()):
            raise SystemExit("module 08's per-gene table does not equal the canonical recount: re-run "
                             "workflow/08_adhesome/regenerate_from_cache.sh with the current freeze")

    # ---- per-gene-set sizes old -> new
    psum = tsv(REPO / "manifests/data_proteome_summary.tsv").set_index("species_tag")
    NG = psum.n_longest_isoform.to_dict()
    rows = []
    for tag in TAGS:
        o = old[old.species_tag == tag]; n = A[(A.species_tag == tag) & (A.removed_from_permissive == 0)]
        rows.append(dict(species_tag=tag, n_genes=NG[tag],
                         permissive_old=len(o), permissive_new=len(n),
                         strict_old=int(o.in_strict.astype(int).sum()), strict_new=int(n.in_strict.sum()),
                         strict_uniform_old=int(o.in_strict_uniform.astype(int).sum()), strict_uniform_new=int(n.in_strict_uniform.sum()),
                         surface_old=int((o.surface_candidate == "yes").sum()), surface_new=int((n.surface_candidate == "yes").sum()),
                         surface_strict_old=int(((o.surface_candidate == "yes") & (o.in_strict.astype(int) == 1)).sum()),
                         surface_strict_new=int(((n.surface_candidate == "yes") & (n.in_strict == 1)).sum()),
                         onco_class_old=int((o.architecture_class == ONCO).sum()), onco_class_new=int((n.architecture_class == ONCO).sum()),
                         onco_label_old=int(o.families.str.contains(ONCO).sum()), onco_label_new=int(n.families.str.contains(ONCO).sum()),
                         removed=int(A[(A.species_tag == tag)].removed_from_permissive.sum()),
                         added=int(n.added_canonical_member.sum())))
    write_tsv(pd.DataFrame(rows), OUT / "adhesome_counts_canonical.tsv")
    comparative(A[A.removed_from_permissive == 0].copy(), NG)


DEF_LABEL = {
    "permissive": ("permissive, cross-species set: >= 1 adhesion family (any evidence); T. solium secretome-only "
                   "InterPro genes excluded (module-08 uniformity exclusion)"),
    "strict": ("strict, uniform cross-species topology (DeepSig + Kyte-Doolittle; in_strict_uniform) on the "
               "cross-species set; T. solium secretome-only InterPro genes excluded"),
}


def comparative(g, NG):
    """Module-08 50_comparative.py counting (same rules) on the canonical table; descriptive summary only."""
    fam = FAM[FAM.tier != "legacy_not_adhesion"]
    FAMS = list(fam.family_id)
    # uniformity exclusion as in module 08 (T. solium secretome-only InterPro genes)
    cand = tsv(REPO / "data/interpro/candidates/candidates.tsv")
    cand["gene_id"] = cand.seq_id.str.split("|").str[1]
    g = g.merge(cand[["species_tag", "gene_id", "reasons"]], on=["species_tag", "gene_id"], how="left")
    g = g[~((g.reasons == "deepsig_sp") & (g.best_evidence == "ipr_other"))]
    rows = []
    for d in ("permissive", "strict"):
        sub = g if d == "permissive" else g[g.in_strict_uniform == 1]
        for t in TAGS:
            s = sub[sub.species_tag == t]
            col = s.families if d == "permissive" else s.high_conf_families.fillna("")
            ml = defaultdict(int)
            for fs in col:
                for f in filter(None, str(fs).split(";")): ml[f] += 1
            pr = s.primary_family.value_counts().to_dict()
            for f in FAMS:
                for mode, n in (("multilabel", ml.get(f, 0)), ("primary", pr.get(f, 0))):
                    rows.append(dict(family_id=f, tier=TIER[f], species_tag=t, group=GROUP[t], definition=d,
                                     count_mode=mode, n_genes=n, proteome_genes=NG[t], per_10k_genes=round(1e4 * n / NG[t], 3)))
            fs_ = col.astype(str).str.split(";")
            nfx = int(fs_.apply(lambda x: "fn3" in x and ONCO not in x).sum())
            rows.append(dict(family_id="fn3_excl_onco_antigen", tier="derived", species_tag=t, group=GROUP[t], definition=d,
                             count_mode="multilabel", n_genes=nfx, proteome_genes=NG[t], per_10k_genes=round(1e4 * nfx / NG[t], 3)))
            rows.append(dict(family_id="ALL_ADHESOME", tier="all", species_tag=t, group=GROUP[t], definition=d,
                             count_mode="genes", n_genes=len(s), proteome_genes=NG[t], per_10k_genes=round(1e4 * len(s) / NG[t], 3)))
    # oncA-like UNIT-BEARING genes per gene set (= oncA_like_only + OAF_oncA_mixed; not an adhesome family; overlaps
    # the OAF row by the mixed genes) -- same definition as module 08 (membership-table count)
    U = load_family_union()
    oa = U[U.count_class.isin(["oncA_like_only", "OAF_oncA_mixed"])]
    for t in TAGS:
        n = int((oa.tag == t).sum())
        for d in ("permissive", "strict"):
            rows.append(dict(family_id="oncA_like_FnIII_group", tier="derived", species_tag=t, group=GROUP[t], definition=d,
                             count_mode="multilabel", n_genes=n, proteome_genes=NG[t], per_10k_genes=round(1e4 * n / NG[t], 3)))
    cnt = pd.DataFrame(rows)
    cnt["definition_label"] = cnt.definition.map(DEF_LABEL)
    write_tsv(cnt, OUT / "family_counts_by_species_canonical.tsv")

    st = []
    for d in ("permissive", "strict"):
        c = cnt[(cnt.definition == d) & (cnt.count_mode.isin(["multilabel", "genes"]))]
        for f in FAMS + ["fn3_excl_onco_antigen", "oncA_like_FnIII_group", "ALL_ADHESOME"]:
            x = c[c.family_id == f].set_index("species_tag")
            rate = x.per_10k_genes.astype(float).to_dict(); n = x.n_genes.to_dict()
            tv = [rate[t] for t in TAEN]; ov = [rate[t] for t in OTHERFLAT]
            lr = np.log2((np.mean(tv) + 0.5) / (np.mean(ov) + 0.5))
            lr_nm = np.log2((np.mean(tv) + 0.5) / (np.mean([rate[t] for t in OTHERFLAT if t != "mlig"]) + 0.5))
            lr_host = np.log2((np.mean(tv) + 0.5) / (np.mean([rate[h] for h in HOSTS]) + 0.5))
            lr_free = np.log2((np.mean(tv) + 0.5) / (np.mean([rate[h] for h in ("smed", "mlig")]) + 0.5))
            tsr = rate["tsol_wbps"]
            st.append(dict(definition=d, definition_label=DEF_LABEL[d], family_id=f, n_tsol_wbps=n["tsol_wbps"],
                           n_tsol_gb=n["tsol_gb"],
                           **{f"n_{t}": n[t] for t in TAGS if t not in ("tsol_wbps", "tsol_gb")},
                           rate_tsol=tsr, tsol_rank_among_taeniidae=f"{1 + sum(r > tsr for r in tv)}/{len(tv)}",
                           mean_rate_taeniidae=round(np.mean(tv), 3),
                           min_rate_taeniidae=min(tv), max_rate_otherflat=max(ov), mean_rate_otherflat=round(np.mean(ov), 3),
                           mean_rate_freeliving=round(np.mean([rate["smed"], rate["mlig"]]), 3),
                           mean_rate_hosts=round(np.mean([rate[h] for h in HOSTS]), 3),
                           log2_taeniid_vs_otherflat=round(lr, 2), log2_taeniid_vs_otherflat_excl_mlig=round(lr_nm, 2),
                           taeniid_rate_range=f"{min(tv):.1f}-{max(tv):.1f}", otherflat_rate_range=f"{min(ov):.1f}-{max(ov):.1f}",
                           log2_taeniid_vs_freeliving=round(lr_free, 2), log2_taeniid_vs_hosts=round(lr_host, 2)))
    S = pd.DataFrame(st)

    def call(r):
        tot = sum(r[c] for c in r.index if c.startswith("n_") and c != "n_tsol_gb")
        if tot == 0: return "absent_everywhere"
        if r.min_rate_taeniidae > r.max_rate_otherflat and r.log2_taeniid_vs_otherflat >= 1: return "expanded_in_taeniids"
        if r.log2_taeniid_vs_freeliving <= -1 and r.log2_taeniid_vs_hosts <= -1: return "depleted_vs_freeliving_and_hosts"
        return "unremarkable"
    S["call_legacy_rule"] = S.apply(call, axis=1)
    S["call_note"] = ("legacy threshold rule of module 08 on one denominator; NOT a finding: use "
                      "results/adhesome/call_stability.tsv (call_stable) and depletion_statements_decision.tsv")
    old = tsv(ADH / "comparative_stats.tsv").set_index(["definition", "family_id"])
    S["call_module08"] = [old.call.get((d, f), "") if (d, f) in old.index else "" for d, f in zip(S.definition, S.family_id)]
    S["n_tsol_wbps_module08"] = [old.n_tsol_wbps.get((d, f), np.nan) if (d, f) in old.index else np.nan
                                 for d, f in zip(S.definition, S.family_id)]
    write_tsv(S, OUT / "comparative_stats_canonical.tsv")


if __name__ == "__main__":
    main()
