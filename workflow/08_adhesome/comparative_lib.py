"""Descriptive cross-species comparison of adhesion-family counts (module 08, revision round 1).

Replaces the withdrawn Mann-Whitney p/q, z-scores and Cliff's delta (R1-26, R3-12, R1-15, R3-13) by
  * absolute counts and four denominators (R1-27): per 10k gene models; per 10k / BUSCO complete fraction;
    per 1,000 complete BUSCOs; per 1,000 complete flatworm-core HOGs (leave-one-out core, 07_flatworm_core.py)
  * ranges / medians per clade, log2 ratios of clade means, T. solium's rank among Taeniidae / Taenia
  * count reconstruction on the species tree: Dollo parsimony (presence/absence) and Wagner (linear) parsimony
    (copy number), pure Python
  * a stability analysis of the legacy fixed-threshold calls (R3-14).
No p, q, z or Cliff's delta is computed here.

Everything is generic in the set of `definition` values and of species present, so the same rules apply to the
canonical adhesome counts, the host-interface panel and the Pfam-only outgroup counts (--extra-counts).
Species roles come from workflow/08_adhesome/species_policy.tsv.
"""
from __future__ import annotations

import hashlib
import itertools
import math
from collections import defaultdict
from pathlib import Path

import numpy as np
import pandas as pd

R = Path(__file__).resolve().parents[2]
ONCO = "taeniid_onco_antigen"
ONCA = "oncA_like_FnIII_group"
N_BUSCO_METAZOA_ODB12 = 672           # compleasm summary: "number of BUSCOs: 672"
PSEUDO_PER_10K = 0.5                  # legacy pseudo-count (per 10k gene models), converted per denominator
MEASURES = ["n_genes", "per_10k_genes", "per_10k_complete_adj", "per_1k_busco_complete", "per_1k_core_complete"]
RATE_MEASURES = MEASURES[1:]
CLADE_ORDER = ["Taenia", "Taeniidae", "other_cestodes", "trematode", "free_living", "hosts"]


def md5(p):
    h = hashlib.md5()
    with open(p, "rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


# ----------------------------------------------------------------------------------------------- species policy
def load_policy(path=None):
    p = pd.read_csv(path or (R / "workflow/08_adhesome/species_policy.tsv"), sep="\t", dtype=str).fillna("")
    return p.set_index("tag")


class Sets:
    """Species sets of one comparison, derived from the policy and from the species actually present.
    mlig policy: 'collapsed' -> tag mlig_c95 represents M. lignano; 'excluded' -> no M. lignano;
    'raw' -> tag mlig (record only)."""

    def __init__(self, policy, present, mlig="collapsed", drop=()):
        pol = policy
        present = set(present)
        mtag = {"collapsed": "mlig_c95", "raw": "mlig", "excluded": None}[mlig]

        def keep(t):
            if t == "mlig":
                t = mtag
            return t if (t is not None and t in present and t not in drop
                         and not (t == "mlig_c95" and "mlig" in drop)) else None

        def pick(col, val):
            return [x for x in (keep(t) for t in pol.index[pol[col] == val]) if x]
        self.taen = pick("taeniidae_vs_other_flatworms", "taeniidae")
        self.otherflat = pick("taeniidae_vs_other_flatworms", "other_flatworm")
        self.free = pick("parasitic_vs_freeliving", "freeliving")
        self.parasitic = pick("parasitic_vs_freeliving", "parasitic")
        self.hosts = pick("host_control", "yes")
        clade = pol["clade"].to_dict()
        cl_ = lambda t: clade[t.replace("_c95", "")]
        self.taenia = [t for t in self.taen if cl_(t) == "Taenia"]
        self.othercest = [t for t in self.otherflat if cl_(t) == "other_cestode"]
        self.trem = [t for t in self.otherflat if cl_(t) == "trematode"]

    def clades(self):
        return {"Taenia": self.taenia, "Taeniidae": self.taen, "other_cestodes": self.othercest,
                "trematode": self.trem, "free_living": self.free, "hosts": self.hosts}


# ----------------------------------------------------------------------------------------------- counting
def _split(x):
    return [f for f in str(x).split(";") if f and f != "nan"]


def load_membership(version, group):
    """set of (tag, gene_id) of "OAF" or "oncA_like" from the frozen-membership loader
    (workflow/lib/family_membership.py, S3-04); version "current" (config/frozen) or "round0" (named baseline)"""
    import sys
    sys.path.insert(0, str(R / "workflow" / "lib"))
    import family_membership as fm
    return fm.pairs(group, None, version)


def membership_provenance(version):
    import sys
    sys.path.insert(0, str(R / "workflow" / "lib"))
    import family_membership as fm
    return fm.provenance(version)


def apply_membership(g, oaf, onca=frozenset(), prec=None):
    """Make the OAF row follow the membership table (an INPUT that can be swapped).

    Rules (documented in README; the per-gene table may have been built from an older membership):
      * members (in the table): carry the OAF label (families and high-confidence families), architecture class
        `taeniid_onco_antigen`, strict, primary family OAF -- the module-08/11 class rule, under which every
        round-0 member of the canonical table is strict with this class (294/294);
      * members MISSING from the per-gene table: added as OAF-only genes with the same attributes (they enter
        ALL_ADHESOME permissive and strict); their other domain families are unknown until the per-gene table
        is rebuilt;
      * former members (OAF label in the table, not in the membership): lose the label; with no other family left
        they leave the adhesome; otherwise they stay with their other families, non-strict (their strict status
        rested on the OAF class), primary = lowest-precedence remaining family;
      * genes in both the OAF and the oncA-like table (OAF_oncA_mixed) are counted in both rows (multi-label).
    Returns (table, list of missing member keys, change report DataFrame)."""
    g = g.copy()
    prec = prec or {}
    key = list(zip(g.species_tag, g.gene_id))
    inm = np.array([k in oaf for k in key])
    had = np.array([ONCO in _split(v) for v in g.families])
    rep = []
    for col in ("families", "high_conf_families"):
        g[col] = [";".join([f for f in _split(v) if f != ONCO] + ([ONCO] if m else [])) for v, m in zip(g[col], inm)]
    newly = inm & ~had
    for i in np.where(newly)[0]:
        rep.append(dict(species_tag=key[i][0], gene_id=key[i][1], change="new_member_in_per_gene_table",
                        other_families=";".join(f for f in _split(g.families.iloc[i]) if f != ONCO),
                        strict_before=int(g.in_strict_uniform.iloc[i]) if "in_strict_uniform" in g else "",
                        in_oncA_like_table=int(key[i] in onca),
                        treatment="OAF label + class taeniid_onco_antigen: strict, primary OAF"))
    if "in_strict_uniform" in g.columns:
        g.loc[inm, "in_strict_uniform"] = 1
    if "architecture_class_uniform" in g.columns:
        g.loc[inm, "architecture_class_uniform"] = "taeniid_onco_antigen"
    g.loc[inm, "primary_family"] = ONCO
    lost = had & ~inm
    drop = np.zeros(len(g), dtype=bool)
    for i in np.where(lost)[0]:
        rest = _split(g.families.iloc[i])
        if not rest:
            drop[i] = True
            tr = "no other family: leaves the adhesome"
        else:
            g.iat[i, g.columns.get_loc("in_strict_uniform")] = 0
            g.iat[i, g.columns.get_loc("primary_family")] = min(rest, key=lambda f: prec.get(f, 99))
            tr = "stays with its other families; non-strict"
        rep.append(dict(species_tag=key[i][0], gene_id=key[i][1], change="former_member", other_families=";".join(rest),
                        strict_before="", in_oncA_like_table=int(key[i] in onca), treatment=tr))
    g = g[~drop]
    present = set(key)
    missing = sorted(k for k in oaf if k not in present)
    if missing:
        add = pd.DataFrame([dict(species_tag=t, gene_id=gid, families=ONCO, high_conf_families=ONCO, primary_family=ONCO,
                                 in_strict_uniform=1, architecture_class_uniform="taeniid_onco_antigen",
                                 added_from_membership=1) for t, gid in missing])
        g = pd.concat([g, add], ignore_index=True)
        for t, gid in missing:
            rep.append(dict(species_tag=t, gene_id=gid, change="new_member_missing_from_per_gene_table", other_families="unknown",
                            strict_before="", in_oncA_like_table=int((t, gid) in onca),
                            treatment="added as OAF-only gene: strict, primary OAF; other families await the rebuild"))
    for k in sorted(set(oaf) & set(onca)):
        rep.append(dict(species_tag=k[0], gene_id=k[1], change="OAF_oncA_mixed (in both tables)", other_families="",
                        strict_before="", in_oncA_like_table=1,
                        treatment="counted in the OAF row and in the oncA-like row; excluded from both fn3_excl_* rows"))
    for k in sorted(set(onca) - present - set(oaf)):
        rep.append(dict(species_tag=k[0], gene_id=k[1], change="oncA_like_member_missing_from_per_gene_table",
                        other_families="unknown", strict_before="", in_oncA_like_table=1,
                        treatment="counted in the oncA-like row (membership-table count); not added to the adhesome"))
    return g, missing, pd.DataFrame(rep, columns=["species_tag", "gene_id", "change", "other_families", "strict_before",
                                                  "in_oncA_like_table", "treatment"])


def collapse_mlig(g, cmap):
    """Collapse M. lignano genes to 95 % clusters: a cluster carries a family if ANY member does; for the strict
    definition only strict members count; the primary family is the lowest-precedence primary among members
    (precedence = order of config/adhesion_families.tsv). Returns rows with species_tag 'mlig_c95'."""
    m = g[g.species_tag == "mlig"].copy()
    m["cluster"] = m.gene_id.map(lambda x: cmap.get(x, x))
    rows = []
    for cl, s in m.groupby("cluster", sort=True):
        st = s[s.in_strict_uniform == 1]
        rows.append(dict(species_tag="mlig_c95", gene_id=cl,
                         families=";".join(sorted({f for v in s.families for f in _split(v)})),
                         high_conf_families=";".join(sorted({f for v in s.high_conf_families for f in _split(v)})),
                         primary_family=s.primary_family.iloc[0], _prims=list(s.primary_family),
                         in_strict_uniform=int(len(st) > 0),
                         _strict_hc=";".join(sorted({f for v in st.high_conf_families for f in _split(v)})),
                         _strict_prims=list(st.primary_family),
                         architecture_class_uniform=("uncertain" if (s.architecture_class_uniform == "uncertain").all()
                                                     else "resolved"),
                         _unc_hc=";".join(sorted({f for v in s[s.architecture_class_uniform == "uncertain"].high_conf_families
                                                  for f in _split(v)}))))
    return pd.DataFrame(rows)


def count_long(g, ng, fams, tier, group, onca, prec, defs=("permissive", "strict"), mlig_c=None):
    """Long count table in the module-08 layout (family_id, tier, species_tag, group, definition, count_mode,
    n_genes, proteome_genes) + the strict range columns (R1-37).
    multilabel: a gene counts once in each family it carries (strict: high-confidence families of strict genes);
    primary: once in its primary family; ALL_ADHESOME (count_mode genes); derived rows fn3_excl_onco_antigen,
    fn3_excl_oaf_and_oncA_like, oncA_like_FnIII_group (= membership-table count, same for every definition)."""
    rows = []
    tags = list(dict.fromkeys(list(g.species_tag.unique())))
    for d in defs:
        for t in tags:
            s = g[g.species_tag == t]
            if d == "strict":
                s = s[s.in_strict_uniform == 1]
            col = s.families if d == "permissive" else s.high_conf_families
            lab = [set(_split(v)) for v in col]
            ml = defaultdict(int)
            for L in lab:
                for f in L:
                    ml[f] += 1
            if t == "mlig_c95" and d == "strict":
                lab = [set(_split(v)) for v in s._strict_hc]
                ml = defaultdict(int)
                for L in lab:
                    for f in L:
                        ml[f] += 1
                prs = [min(p_, key=lambda f: prec.get(f, 99)) for p_ in s._strict_prims if p_]
                pr = pd.Series(prs).value_counts().to_dict() if prs else {}
            elif t == "mlig_c95":
                prs = [min(p_, key=lambda f: prec.get(f, 99)) for p_ in s._prims]
                pr = pd.Series(prs).value_counts().to_dict() if prs else {}
            else:
                pr = s.primary_family.value_counts().to_dict()
            okeys = set(onca)
            ids = list(s.gene_id)
            for f in fams:
                for mode, n in (("multilabel", ml.get(f, 0)), ("primary", pr.get(f, 0))):
                    rows.append(dict(family_id=f, tier=tier[f], species_tag=t, group=group.get(t, ""), definition=d,
                                     count_mode=mode, n_genes=int(n), proteome_genes=ng[t]))
            nfx = sum(1 for L in lab if "fn3" in L and ONCO not in L)
            if t == "mlig_c95":
                nfx2 = nfx            # no oncA-like members in M. lignano
            else:
                nfx2 = sum(1 for L, gid in zip(lab, ids) if "fn3" in L and ONCO not in L and (t, gid) not in okeys)
            for fid, n in (("fn3_excl_onco_antigen", nfx), ("fn3_excl_oaf_and_oncA_like", nfx2)):
                rows.append(dict(family_id=fid, tier="derived", species_tag=t, group=group.get(t, ""), definition=d,
                                 count_mode="multilabel", n_genes=int(n), proteome_genes=ng[t]))
            rows.append(dict(family_id="ALL_ADHESOME", tier="all", species_tag=t, group=group.get(t, ""), definition=d,
                             count_mode="genes", n_genes=int(len(s)), proteome_genes=ng[t]))
            n_oa = sum(1 for (tt, _) in onca if tt == t)
            rows.append(dict(family_id=ONCA, tier="derived", species_tag=t, group=group.get(t, ""), definition=d,
                             count_mode="multilabel", n_genes=int(n_oa), proteome_genes=ng[t]))
    cnt = pd.DataFrame(rows)
    # R1-37: strict count as a range: lower = strict; upper = strict + architecture-'uncertain' genes (uniform
    # topology) that carry the family as a HIGH-CONFIDENCE family (multilabel rows only)
    up = {}
    for t in tags:
        s = g[(g.species_tag == t)]
        if t == "mlig_c95":
            add = [set(_split(v)) for v in s._unc_hc]
            # clusters that are already strict for f are not added twice
            strict_sets = [set(_split(v)) for v in s._strict_hc]
            for A, S in zip(add, strict_sets):
                for f in A - S:
                    up[(t, f)] = up.get((t, f), 0) + 1
            continue
        u = s[(s.in_strict_uniform != 1) & (s.architecture_class_uniform == "uncertain")]
        for v in u.high_conf_families:
            for f in _split(v):
                up[(t, f)] = up.get((t, f), 0) + 1
    st = cnt[(cnt.definition == "strict") & (cnt.count_mode == "multilabel")].set_index(["species_tag", "family_id"]).n_genes
    lo, hi = [], []
    for r in cnt.itertuples():
        if r.count_mode == "multilabel" and r.family_id in tier and tier[r.family_id] not in ("derived", "all") \
                and (r.species_tag, r.family_id) in st.index:
            L_ = int(st[(r.species_tag, r.family_id)])
            lo.append(L_); hi.append(L_ + up.get((r.species_tag, r.family_id), 0))
        else:
            lo.append(np.nan); hi.append(np.nan)
    cnt["n_genes_strict_lower"] = lo
    cnt["n_genes_strict_upper"] = hi
    return cnt


# ----------------------------------------------------------------------------------------------- denominators
def unit_factors(proteome_genes, busco_c, core_complete):
    """Rate per measure for ONE gene (n = 1) in a gene set: used for rates and pseudo-counts."""
    f = {"n_genes": 1.0, "per_10k_genes": 1e4 / proteome_genes}
    f["per_10k_complete_adj"] = f["per_10k_genes"] / busco_c if busco_c and busco_c == busco_c else np.nan
    f["per_1k_busco_complete"] = 1e3 / (busco_c * N_BUSCO_METAZOA_ODB12) if busco_c and busco_c == busco_c else np.nan
    f["per_1k_core_complete"] = 1e3 / core_complete if core_complete and core_complete == core_complete else np.nan
    return f


def add_denominators(cnt, busco_c, core_complete):
    """busco_c: tag -> complete fraction (0-1); core_complete: tag -> n complete (S+D) flatworm-core HOGs."""
    cnt = cnt.copy()
    U = {t: unit_factors(pg, busco_c.get(t.replace("_c95", ""), np.nan), core_complete.get(t, np.nan))
         for t, pg in zip(cnt.species_tag, cnt.proteome_genes)}
    for m in RATE_MEASURES:
        cnt[m] = [round(n * U[t][m], 4) if U[t][m] == U[t][m] else np.nan for n, t in zip(cnt.n_genes, cnt.species_tag)]
    cnt["busco_C"] = cnt.species_tag.map(lambda t: busco_c.get(t.replace("_c95", ""), np.nan))
    cnt["n_core_complete"] = cnt.species_tag.map(lambda t: core_complete.get(t, np.nan))
    return cnt, U


def pseudo_counts(U, tags):
    """Legacy pseudo-count 0.5 per 10k converted into each measure: 0.5 x median over gene sets of
    (unit rate in the measure / unit rate per 10k)."""
    ps = {}
    for m in MEASURES:
        r = [U[t][m] / U[t]["per_10k_genes"] for t in tags if t in U and U[t][m] == U[t][m]]
        ps[m] = PSEUDO_PER_10K * float(np.median(r)) if r else np.nan
    return ps


# ----------------------------------------------------------------------------------------------- the legacy rule
def _lr(a, b, ps):
    return math.log2((np.mean(a) + ps) / (np.mean(b) + ps))


def legacy_rule(v, taen, otherflat, free, hosts, ps, host_v=None, host_ps=None):
    """Legacy fixed-threshold rule on one measure.
    v: tag -> value. host_v/host_ps: values for the host arm if it uses another measure (core denominator).
    expanded : min Taeniidae > max other flatworms AND log2(mean T / mean other flatworms) >= 1
    depleted : log2(mean T / mean free-living) <= -1 AND log2(mean T / mean hosts) <= -1
    Returns dict(call, log2_T_vs_otherflat, log2_T_vs_free, log2_T_vs_hosts, exp_eval, dep_eval)."""
    tv = [v[t] for t in taen]
    out = dict(log2_T_vs_otherflat=np.nan, log2_T_vs_free=np.nan, log2_T_vs_hosts=np.nan)
    exp_ok = bool(tv) and bool(otherflat)
    dep_ok = bool(tv) and bool(free) and bool(hosts)
    expanded = depleted = False
    if exp_ok:
        ov = [v[t] for t in otherflat]
        out["log2_T_vs_otherflat"] = _lr(tv, ov, ps)
        expanded = min(tv) > max(ov) and out["log2_T_vs_otherflat"] >= 1
    if dep_ok:
        out["log2_T_vs_free"] = _lr(tv, [v[t] for t in free], ps)
        hv = host_v if host_v is not None else v
        hps = host_ps if host_ps is not None else ps
        tvh = [hv[t] for t in taen]
        out["log2_T_vs_hosts"] = _lr(tvh, [hv[t] for t in hosts], hps)
        depleted = out["log2_T_vs_free"] <= -1 and out["log2_T_vs_hosts"] <= -1
    out["call"] = "expanded" if expanded else ("depleted" if depleted else "none")
    out["exp_eval"], out["dep_eval"] = exp_ok, dep_ok
    return out


def condition_grid(policy, present, measures=RATE_MEASURES, mlig_policies=("collapsed", "excluded", "raw")):
    """All conditions: measure x mlig policy x leave-one-out (none, each taeniid, each comparator)."""
    base = Sets(policy, present, "collapsed")
    drops = ["none"] + base.taen + [t if t != "mlig_c95" else "mlig" for t in base.otherflat] + base.hosts
    for m, mp, d in itertools.product(measures, mlig_policies, drops):
        if d == "mlig" and mp == "excluded":
            continue
        yield m, mp, d


def stability_table(cnt, policy, ps, decision_mlig=("collapsed", "excluded"), core_measure="per_1k_core_complete",
                    core_host_measure="per_1k_busco_complete", count_modes=("multilabel", "genes")):
    """Evaluate the legacy rule under every condition, for every family x definition.
    Returns (long conditions table, wide stability table)."""
    c = cnt[cnt.count_mode.isin(count_modes)]
    present = set(c.species_tag)
    long = []
    for (f, d), x in c.groupby(["family_id", "definition"], sort=False):
        V = {m: dict(zip(x.species_tag, x[m])) for m in MEASURES}
        for m, mp, drop in condition_grid(policy, present):
            S = Sets(policy, present, mp, drop=(() if drop == "none" else (drop,)))
            if m == core_measure:
                r = legacy_rule(V[m], S.taen, S.otherflat, S.free, S.hosts, ps[m],
                                host_v=V[core_host_measure], host_ps=ps[core_host_measure])
            else:
                r = legacy_rule(V[m], S.taen, S.otherflat, S.free, S.hosts, ps[m])
            long.append(dict(family_id=f, definition=d, measure=m, mlig_policy=mp, left_out=drop,
                             call=r["call"], exp_evaluable=r["exp_eval"], dep_evaluable=r["dep_eval"],
                             log2_T_vs_otherflat=round(r["log2_T_vs_otherflat"], 3),
                             log2_T_vs_free=round(r["log2_T_vs_free"], 3),
                             log2_T_vs_hosts=round(r["log2_T_vs_hosts"], 3)))
    L = pd.DataFrame(long)
    return L, decide(L, c, policy, decision_mlig)


def decide(L, c, policy, decision_mlig=("collapsed", "excluded")):
    """Stability rule (team lead): a call is retained only if it holds under ALL denominators, BOTH mlig policies
    (collapsed, excluded), ALL leave-one-out variants AND every definition present (strict and permissive).
    Conditions where the arm of the candidate call is not evaluable (e.g. no free-living set left) are not counted.
    mlig 'raw' conditions are recorded but do not enter the decision."""
    rows = []
    defs = list(dict.fromkeys(L.definition))
    tot = c.groupby(["family_id", "definition"]).n_genes.sum()
    for f, Lf in L.groupby("family_id", sort=False):
        dec = Lf[Lf.mlig_policy.isin(decision_mlig)]
        fired = set(dec.call) - {"none"}
        fired_any = set(Lf.call) - {"none"}
        absent = all(tot.get((f, d), 0) == 0 for d in defs)
        for d in defs:
            Ld = Lf[Lf.definition == d]
            base = Ld[(Ld.measure == "per_10k_genes") & (Ld.mlig_policy == "collapsed") & (Ld.left_out == "none")]
            base_raw = Ld[(Ld.measure == "per_10k_genes") & (Ld.mlig_policy == "raw") & (Ld.left_out == "none")]
            r = dict(family_id=f, definition=d,
                     call_legacy_base_raw_mlig=(base_raw.call.iloc[0] if len(base_raw) else ""),
                     call_base_collapsed=(base.call.iloc[0] if len(base) else ""))
            for m in RATE_MEASURES:
                b = Ld[(Ld.measure == m) & (Ld.mlig_policy == "collapsed") & (Ld.left_out == "none")]
                if len(b):
                    r[f"call_{m}"] = b.call.iloc[0]
                    for k in ("log2_T_vs_otherflat", "log2_T_vs_free", "log2_T_vs_hosts"):
                        r[f"{k}__{m}"] = b[k].iloc[0]
            for mp in ("collapsed", "excluded", "raw"):
                b = Ld[(Ld.measure == "per_10k_genes") & (Ld.mlig_policy == mp) & (Ld.left_out == "none")]
                r[f"call_mlig_{mp}"] = b.call.iloc[0] if len(b) else ""
            for drop in [x for x in dict.fromkeys(Ld["left_out"]) if x != "none"]:
                b = Ld[(Ld.measure == "per_10k_genes") & (Ld.mlig_policy == "collapsed") & (Ld.left_out == drop)]
                r[f"call_drop_{drop}"] = b.call.iloc[0] if len(b) else ""
            if absent or (tot.get((f, d), 0) == 0 and not fired):
                final, fails, npass, ncond = ("absent_everywhere" if absent else "no_call"), "", 0, 0
            elif not fired:
                final, fails, npass, ncond = "no_call", "", 0, int(len(dec))
            elif len(fired) > 1:
                final, fails, npass, ncond = "call_not_stable", "conditions disagree on direction (expanded and depleted)", 0, len(dec)
            else:
                want = next(iter(fired))
                arm = "exp_evaluable" if want == "expanded" else "dep_evaluable"
                ev = dec[dec[arm]]
                ok = ev.call == want
                npass, ncond = int(ok.sum()), int(len(ev))
                bad = ev[~ok]
                if len(bad) == 0:
                    final = "expanded_in_taeniids_stable" if want == "expanded" else "depleted_vs_freeliving_and_hosts_stable"
                    fails = ""
                else:
                    final = "call_not_stable"
                    fails = summarise_failures(bad)
            # information only (NOT the decision): does the candidate call hold under every condition of THIS
            # definition alone?
            if fired and len(fired) == 1:
                want1 = next(iter(fired))
                arm1 = "exp_evaluable" if want1 == "expanded" else "dep_evaluable"
                e1 = dec[(dec.definition == d) & dec[arm1]]
                r["n_conditions_this_definition"] = int(len(e1))
                r["n_pass_this_definition"] = int((e1.call == want1).sum())
                r["stable_within_this_definition"] = "yes" if len(e1) and (e1.call == want1).all() else "no"
            else:
                r["n_conditions_this_definition"], r["n_pass_this_definition"] = np.nan, np.nan
                r["stable_within_this_definition"] = ""
            r.update(n_conditions=ncond, n_pass=npass, n_conditions_not_evaluable=int(len(dec) - ncond) if ncond else 0,
                     candidate_call=(";".join(sorted(fired_any)) if fired_any else "none"),
                     call_stable=final, failing_conditions=fails)
            rows.append(r)
    return pd.DataFrame(rows)


def summarise_failures(bad):
    """Compact list of failing conditions: per factor level, number failing; then up to 12 explicit conditions."""
    parts = []
    for col in ("definition", "measure", "mlig_policy", "left_out"):
        vc = bad[col].value_counts()
        parts.append(f"{col}: " + ", ".join(f"{k}={v}" for k, v in vc.items()))
    ex = [f"{r.definition}/{r.measure}/{r.mlig_policy}/drop={r.left_out}" for r in bad.head(12).itertuples()]
    return f"n_fail={len(bad)} | " + " | ".join(parts) + " | e.g. " + "; ".join(ex)


# ----------------------------------------------------------------------------------------------- descriptive effects
def rank_desc(values, focal):
    """Rank of focal among values (1 = highest); ties share the best rank. Returns (rank, n, n_tied)."""
    v = values[focal]
    higher = sum(1 for k, x in values.items() if k != focal and x > v)
    tied = sum(1 for k, x in values.items() if k != focal and x == v)
    return higher + 1, len(values), tied


def presence_pattern(n, S):
    def k(ts):
        return sum(1 for t in ts if n.get(t, 0) > 0)
    return (f"present in {k(S.taen)}/{len(S.taen)} Taeniidae, {k(S.othercest)}/{len(S.othercest)} other cestodes, "
            f"{k(S.trem)}/{len(S.trem)} trematode, {k(S.free)}/{len(S.free)} free-living, {k(S.hosts)}/{len(S.hosts)} hosts")


def effects_table(cnt, policy, ps, tree_summary=None, count_modes=("multilabel", "genes")):
    c = cnt[cnt.count_mode.isin(count_modes)]
    present = set(c.species_tag)
    S = Sets(policy, present, "collapsed")
    rows = []
    for (f, d), x in c.groupby(["family_id", "definition"], sort=False):
        V = {m: dict(zip(x.species_tag, x[m])) for m in MEASURES}
        n = V["n_genes"]
        r = dict(family_id=f, definition=d, tier=x.tier.iloc[0])
        for t in [t for t in policy.index if t in present and t != "tsol_gb"] + (["mlig_c95"] if "mlig_c95" in present else []):
            r[f"n_{t}"] = int(n[t]) if t in n and n[t] == n[t] else np.nan
        r["presence_pattern"] = presence_pattern(n, S)
        for cl, ts in S.clades().items():
            for m in MEASURES:
                vals = [V[m][t] for t in ts if V[m].get(t) == V[m].get(t)]
                if not vals:
                    r[f"{cl}__{m}__range"], r[f"{cl}__{m}__median"] = "", np.nan
                    continue
                fmt = (lambda z: f"{z:g}") if m == "n_genes" else (lambda z: f"{z:.2f}")
                r[f"{cl}__{m}__range"] = f"{fmt(min(vals))}-{fmt(max(vals))}"
                r[f"{cl}__{m}__median"] = round(float(np.median(vals)), 3)
        for m in MEASURES:
            pm = ps[m]

            def vals_of(ts, m=m):
                return [V[m][t] for t in ts if V[m].get(t) == V[m].get(t)]
            for mp in ("collapsed", "excluded", "raw"):
                Sm = Sets(policy, present, mp)
                T, O, F, N = vals_of(Sm.taen), vals_of(Sm.otherflat), vals_of(Sm.free), vals_of(Sm.parasitic)
                r[f"log2_taeniidae_vs_otherflat__{m}__mlig_{mp}"] = round(_lr(T, O, pm), 3) if T and O else np.nan
                r[f"log2_taeniidae_vs_freeliving__{m}__mlig_{mp}"] = round(_lr(T, F, pm), 3) if T and F else np.nan
                r[f"log2_neodermata_vs_freeliving__{m}__mlig_{mp}"] = round(_lr(N, F, pm), 3) if N and F else np.nan
            T, H = vals_of(S.taen), vals_of(S.hosts)
            r[f"log2_taeniidae_vs_hosts__{m}"] = round(_lr(T, H, pm), 3) if T and H else np.nan
        if "tsol_wbps" in present:
            for m in ("n_genes", "per_10k_genes", "per_1k_core_complete"):
                for lab, ts in (("taeniidae", S.taen), ("taenia", S.taenia)):
                    vals = {t: V[m][t] for t in ts if V[m].get(t) == V[m].get(t)}
                    if "tsol_wbps" not in vals:
                        continue
                    rk, nn, tied = rank_desc(vals, "tsol_wbps")
                    oth = [v for k, v in vals.items() if k != "tsol_wbps"]
                    fmt = (lambda z: f"{z:g}") if m == "n_genes" else (lambda z: f"{z:.2f}")
                    r[f"tsol_rank_among_{lab}__{m}"] = f"{rk}/{nn}" + (f" (tied with {tied})" if tied else "")
                    r[f"tsol_value__{m}"] = V[m]["tsol_wbps"]
                    r[f"others_range_{lab}__{m}"] = f"{fmt(min(oth))}-{fmt(max(oth))}" if oth else ""
        if tree_summary is not None and (f, d) in tree_summary:
            r.update(tree_summary[(f, d)])
        rows.append(r)
    return pd.DataFrame(rows)


# ----------------------------------------------------------------------------------------------- trees
class Node:
    __slots__ = ("name", "children", "parent", "length")

    def __init__(self, name="", parent=None):
        self.name, self.children, self.parent, self.length = name, [], parent, None

    def is_tip(self):
        return not self.children

    def tips(self):
        return [self.name] if self.is_tip() else [t for c in self.children for t in c.tips()]

    def postorder(self):
        for c in self.children:
            yield from c.postorder()
        yield self

    def preorder(self):
        yield self
        for c in self.children:
            yield from c.preorder()


def parse_newick(s):
    """Minimal Newick parser (names, internal labels, branch lengths; no quoting/comments).
    Unlabelled internal nodes get the name 'n<k>' in preorder."""
    s = s.strip().rstrip(";")
    pos = 0

    def parse(parent):
        nonlocal pos
        node = Node(parent=parent)
        if s[pos] == "(":
            pos += 1
            while True:
                node.children.append(parse(node))
                if s[pos] == ",":
                    pos += 1
                    continue
                if s[pos] == ")":
                    pos += 1
                    break
                raise ValueError(f"newick: unexpected {s[pos]!r} at {pos}")
        j = pos
        while pos < len(s) and s[pos] not in ",();":
            pos += 1
        lab = s[j:pos]
        if ":" in lab:
            lab, bl = lab.split(":", 1)
            node.length = float(bl) if bl else None
        node.name = lab.strip()
        return node
    root = parse(None)
    if pos != len(s):
        raise ValueError(f"newick: unparsed trailing text at {pos}: {s[pos:pos + 20]!r} (unbalanced parentheses?)")
    if not root.name:
        root.name = "root"
    k = 0
    for n in root.preorder():
        if not n.is_tip() and not n.name:
            n.name = f"n{k}"; k += 1
    return root


def prune(root, keep):
    """Copy of the tree restricted to tips in keep; unary nodes are suppressed (name of the lower node kept)."""
    def rec(n, parent):
        if n.is_tip():
            if n.name not in keep:
                return None
            m = Node(n.name, parent); m.length = n.length
            return m
        m = Node(n.name, parent); m.length = n.length
        for c in n.children:
            cc = rec(c, m)
            if cc is not None:
                m.children.append(cc)
        if not m.children:
            return None
        if len(m.children) == 1:
            ch = m.children[0]; ch.parent = parent
            return ch
        return m
    return rec(root, None)


def dollo(root, present):
    """Dollo parsimony for presence/absence: a single gain at the MRCA of the present tips; losses on the minimal
    set of branches below it that lead to clades without any present tip.
    present: set of tip names. Returns (state dict node->0/1, gain node name or None, list of loss node names).
    If the MRCA is the root, the gain is 'at or before the root' (not polarisable without outgroups)."""
    state = {n.name: 0 for n in root.preorder()}
    if not present:
        return state, None, []
    below = {}
    for n in root.postorder():
        below[n.name] = (n.name in present) if n.is_tip() else any(below[c.name] for c in n.children)
    g = root
    while True:
        nxt = [c for c in g.children if below[c.name]]
        if len(nxt) == 1 and sum(below[c.name] for c in g.children) == 1 and not g.is_tip():
            g = nxt[0]
            continue
        break
    losses = []

    def mark(n):
        state[n.name] = 1
        for c in n.children:
            if below[c.name]:
                mark(c)
            else:
                losses.append(c.name)
    mark(g)
    return state, g.name, losses


def wagner(root, counts):
    """Wagner (linear, cost |i-j|) parsimony on integer counts by Sankoff dynamic programming.
    Returns dict with: cost (minimum total change), mpr_set node->(min,max) of states occurring in ANY most
    parsimonious reconstruction, state node->chosen reconstruction, change node->state - parent state.
    Chosen reconstruction: root = smallest optimal state; each child = optimal state closest to its parent's
    (ties -> lower). The root state is NOT polarised without outgroups; mpr_set shows the ambiguity."""
    tips = root.tips()
    K = int(max(counts[t] for t in tips))
    S = np.arange(K + 1)
    D = np.abs(S[:, None] - S[None, :]).astype(float)
    down = {}
    for n in root.postorder():
        if n.is_tip():
            v = np.full(K + 1, np.inf); v[int(counts[n.name])] = 0
            down[n.name] = v
        else:
            v = np.zeros(K + 1)
            for c in n.children:
                v += np.min(down[c.name][None, :] + D, axis=1)
            down[n.name] = v
    opt = float(down[root.name].min())
    up = {root.name: np.zeros(K + 1)}
    for n in root.preorder():
        for c in n.children:
            excl = up[n.name] + down[n.name] - np.min(down[c.name][None, :] + D, axis=1)
            up[c.name] = np.min(excl[:, None] + D, axis=0)
    mpr = {}
    for n in root.preorder():
        tot = down[n.name] + up[n.name]
        ok = np.where(np.isclose(tot, opt))[0]
        mpr[n.name] = (int(ok.min()), int(ok.max()))
    state = {root.name: int(np.where(np.isclose(down[root.name], opt))[0].min())}
    change = {root.name: np.nan}
    for n in root.preorder():
        p = state[n.name]
        for c in n.children:
            cost = down[c.name] + D[p]
            best = np.where(np.isclose(cost, cost.min()))[0]
            s = int(min(best, key=lambda x: (abs(x - p), x)))
            state[c.name] = s
            change[c.name] = s - p
    return dict(cost=opt, mpr_set=mpr, state=state, change=change)


def _clade_label(tree, name):
    """For auto-named internal nodes (n<k>) add the tip set, e.g. ' [hmic+htae+...]'."""
    import re as _re
    if not _re.fullmatch(r"n\d+", name):
        return ""
    nd = next(n for n in tree.preorder() if n.name == name)
    return " [" + "+".join(sorted(nd.tips())) + "]"


def reconstruct(cnt, tree, tagmap=None, count_modes=("multilabel", "genes")):
    """Dollo + Wagner per family x definition on absolute counts. tagmap maps count-table tags to tree tips
    (e.g. mlig_c95 -> mlig). Returns (long table, per-family summary dict)."""
    tagmap = tagmap or {}
    c = cnt[cnt.count_mode.isin(count_modes)].copy()
    c["tip"] = c.species_tag.map(lambda t: tagmap.get(t, t))
    tips = set(tree.tips())
    c = c[c.tip.isin(tips) & ~c.species_tag.isin([k for k, v in tagmap.items() if v is None])]
    rows, summ = [], {}
    c = c[c.n_genes.notna()]
    for (f, d), x in c.groupby(["family_id", "definition"], sort=False):
        n = dict(zip(x.tip, x.n_genes.astype(int)))
        tr = tree
        if set(n) != tips:          # e.g. a definition not available for the outgroups: use the tips with data
            if len(n) < 3:
                continue
            tr = prune(tree, set(n))
        st, gain, losses = dollo(tr, {t for t, v in n.items() if v > 0})
        w = wagner(tr, n)
        for nd in tr.preorder():
            par = nd.parent.name if nd.parent else ""
            ev = ""
            if gain == nd.name:
                ev = "gain" if nd.parent is not None else "present_at_root(gain_at_or_before_root)"
            elif nd.name in losses:
                ev = "loss"
            rows.append(dict(family_id=f, definition=d, node=nd.name, node_type="tip" if nd.is_tip() else "internal",
                             parent=par, tips_below=",".join(sorted(nd.tips())) if not nd.is_tip() else nd.name,
                             observed_count=n.get(nd.name, np.nan) if nd.is_tip() else np.nan,
                             dollo_state=st[nd.name], dollo_event=ev,
                             wagner_count=w["state"][nd.name], wagner_mpr_min=w["mpr_set"][nd.name][0],
                             wagner_mpr_max=w["mpr_set"][nd.name][1], wagner_branch_change=w["change"][nd.name]))
        big = sorted(((nd, ch) for nd, ch in w["change"].items() if ch == ch and ch != 0), key=lambda z: -abs(z[1]))
        summ[(f, d)] = dict(
            tips_used=len(n),
            dollo_n_gains=(0 if gain is None else 1),
            dollo_gain_node=("" if gain is None else (gain + (" (root: not polarised)" if gain == tr.name else
                                                             _clade_label(tr, gain)))),
            dollo_n_losses=len(losses), dollo_loss_branches=",".join(losses),
            wagner_total_change=w["cost"],
            wagner_largest_branch_changes=";".join(f"{nd}:{ch:+d}" for nd, ch in big[:5]))
    return pd.DataFrame(rows), summ
