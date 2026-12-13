#!/usr/bin/env python3
"""Round-2 revision (referee point S1-12): the stable bipartitions of the 7-run tree matrix by taxonomic
composition, named type and synteny group.  Tabulation of EXISTING trees and tables only (no new alignment, no
new tree); nothing existing is modified.  Method, column definitions and results: docs/r2_synteny_phylogeny.md.

Stable split (pre-set rule of 40_phylogeny_r1.py, NOT changed here): present in all 7 runs with SH-aLRT >= 80
and UFBoot >= 95 in every run.  The splits are re-derived from the seven .treefile files (Bio.Phylo) and compared
with results/antigen_family/phylogeny_r1_splits.tsv.  The smaller side of an unrooted split is treated as the
clade.  Species of a tip = every species of the units it stands for (phylogeny_r1_tips.tsv `species`; published
reference sequences PUB_* carry their own species).  Genus: tsol, tsag, tasi, tmul, tovi, tpis -> Taenia; htae ->
Hydatigera; egra, emul -> Echinococcus; hsap (generic human FnIII context) -> non-taeniid.
Composition class (exactly one per split, evaluated in this order):
  other_with_non_taeniid      any human (generic context) unit on the smaller side;
  species_specific            exactly one taeniid species;
  within_Taenia_ge2_species   only Taenia, >= 2 species;
  Echinococcus_ge2_species    only Echinococcus, 2 species;
  Taenia+Echinococcus, Taenia+Hydatigera, Echinococcus+Hydatigera, Taenia+Echinococcus+Hydatigera  (exact genus sets).
Role set of a split: OAF (all tips role ingroup), oncA-like (all context_oncA), generic (all context_generic),
mixed (more than one role; flagged).
Synteny: member gene/locus of a tip -> genome loci of synteny/array_loci.tsv (T. solium loci directly; proteome
genes by coordinate overlap with the locus, annotation_genes cache of 42) -> array -> synteny group (SGnnn =
placed on T. multiceps; Unnn = unplaced) -> evidence_strength of that (group, assembly) row of synteny_groups.tsv.
Outputs (results/antigen_family/): r2_phylogeny_stable_bipartitions.tsv, r2_phylogeny_stable_bipartition_counts.tsv,
  r2_phylogeny_reference_clade_checks.tsv, r2_phylogeny_key_numbers.tsv;
  intermediates data/antigen_family/r2/phylogeny/ (tip_synteny.tsv, tree_splits_rederived.tsv).
Run (repository root, env adhesome): nice -n 10 python3 -I workflow/10_antigen_family/56_r2_stable_bipartitions.py
"""
import collections
from pathlib import Path
import pandas as pd
from Bio import Phylo

ROOT = Path(__file__).resolve().parents[2]
RES = ROOT / "results/antigen_family"
AF = ROOT / "data/antigen_family"
OUT = AF / "r2/phylogeny"
RUNS = ["famsa_gappyout.mfp", "famsa_gt50.mfp", "mafft_gappyout.mfp", "mafft_gappyout.pmsf_C20", "mafft_gt50.mfp",
        "muscle_gappyout.mfp", "muscle_gt50.mfp"]
GENUS = {"tsol": "Taenia", "tsag": "Taenia", "tasi": "Taenia", "tmul": "Taenia", "tovi": "Taenia", "tpis": "Taenia",
         "htae": "Hydatigera", "egra": "Echinococcus", "emul": "Echinococcus", "hsap": "non_taeniid"}
TAG2SP = {"tsol_wbps": "tsol", "tsol_mex": "tsol", "tsol_hua": "tsol", "tsol_pun": "tsol"}
ROLE = {"ingroup": "OAF", "context_oncA": "oncA-like", "context_generic": "generic"}
POSITIONAL = {"reference", "strong", "moderate"}
SH, UFB = 80.0, 95.0
NAMED = ["18K", "16K", "45W", "Tso31", "EG95", "oncB"]


def tsv(p, **k):
    return pd.read_csv(p, sep="\t", **k)


def read_tree(p):
    t = Phylo.read(p, "newick")
    allt = frozenset(x.name for x in t.get_terminals())
    out = {}
    for c in t.find_clades(order="preorder"):
        if c.is_terminal() or c == t.root:
            continue
        side = frozenset(x.name for x in c.get_terminals())
        if len(side) < 2 or len(allt) - len(side) < 2:
            continue
        small = side if len(side) < len(allt) - len(side) else (allt - side if len(side) > len(allt) - len(side)
                                                                 else min(side, allt - side, key=lambda s: sorted(s)[0]))
        lab = c.name or ""
        sh_, uf = (float(lab.split("/")[0]), float(lab.split("/")[1])) if "/" in lab else (float("nan"), float("nan"))
        out[small] = (sh_, uf, side)
    return allt, out


def composition(species):
    tax = {s for s in species if GENUS.get(s) != "non_taeniid"}
    if any(GENUS.get(s) == "non_taeniid" for s in species):
        return "other_with_non_taeniid"
    gen = {GENUS[s] for s in tax}
    if len(tax) == 1:
        return "species_specific"
    if gen == {"Taenia"}:
        return "within_Taenia_ge2_species"
    if gen == {"Echinococcus"}:
        return "Echinococcus_ge2_species"
    order = ["Taenia", "Echinococcus", "Hydatigera"]
    return "+".join(g for g in order if g in gen)


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    tips = tsv(RES / "phylogeny_r1_tips.tsv").set_index("tip_id")
    splits = tsv(RES / "phylogeny_r1_splits.tsv")
    groups = tsv(RES / "synteny_groups.tsv", keep_default_na=False, na_values=[""])
    alo = tsv(AF / "synteny/array_loci.tsv", dtype={"contig": str})
    arr = tsv(RES / "synteny_arrays.tsv", keep_default_na=False, na_values=[""])
    a2g = dict(zip(arr.array_id, arr.synteny_group))
    ev = {(r.synteny_group, r.tag): (r.evidence_strength, r.max_shared_anchors_with_ref_array) for r in groups.itertuples()}
    loc2arr = dict(zip(alo.locus, alo.array_id))
    loc_tag = dict(zip(alo.locus, alo.tag))
    # proteome gene -> array loci (coordinate overlap; annotation cache written by 42_synteny.py)
    gene2loci = {}
    for tag in ["tsag", "tasi", "tmul", "htae", "egra", "emul", "tsol_wbps", "tsol_mex"]:
        g = tsv(AF / f"synteny/annotation_genes/{tag}.genes.tsv", dtype={"contig": str})
        ll = alo[alo.tag == tag]
        byc = {c: d for c, d in ll.groupby("contig")}
        for r in g.itertuples():
            d = byc.get(r.contig)
            if d is None:
                continue
            h = d[(d.start <= r.end) & (d.end >= r.start)]
            if len(h):
                gene2loci[f"{tag}|{r.gene_id}"] = list(h.locus)

    # ---------------- tip -> species, role, types, synteny
    tinfo, trows = {}, []
    for t, r in tips.iterrows():
        sp = set(str(r.species).split(";"))
        ty = collections.Counter()
        for x in str(r.named_types).split(";"):
            if ":" in x:
                ty[x.split(":")[0]] += int(x.split(":")[1])
        mem = str(r.member_genes_or_loci).split(";")
        loci, unm = [], []
        for m in mem:
            if m.startswith("published|"):
                continue
            if "|" in m:
                ls = gene2loci.get(m)
                if ls:
                    loci += ls
                else:
                    unm.append(m)
            else:
                (loci if m in loc2arr else unm).append(m)
        loci = list(dict.fromkeys(loci))
        sgs = collections.OrderedDict()
        for l_ in loci:
            if l_ in loc2arr:
                sg = a2g[loc2arr[l_]]; tag = loc_tag[l_]
                e = ev.get((sg, tag), ("NA", "NA"))
                sgs.setdefault(sg, set()).add((tag, e[0], e[1]))
        tinfo[t] = dict(species=sp, role=ROLE.get(r.role, r.role), types=ty, n_loci=int(r.n_genes_or_loci), sgs=sgs)
        trows.append(dict(tip_id=t, role=r.role, species=r.species, named_types=r.named_types,
                          n_members=len(mem), n_members_published=sum(m.startswith("published|") for m in mem),
                          array_loci=";".join(loci) or "none", members_without_array_locus=";".join(unm) or "none",
                          synteny_groups=";".join(f"{sg}[{','.join(sorted(f'{a}:{b}:{c}' for a, b, c in v))}]" for sg, v in sgs.items()) or "none"))
    pd.DataFrame(trows).to_csv(OUT / "tip_synteny.tsv", sep="\t", index=False)

    # ---------------- re-derive splits from the seven trees
    trees, allsp = {}, collections.defaultdict(dict)
    for rn in RUNS:
        allt, sp = read_tree(RES / f"phylogeny_r1_{rn}.treefile")
        trees[rn] = (allt, sp)
        for s, v in sp.items():
            allsp[s][rn] = v[:2]
    rows = []
    for s, d in allsp.items():
        st = len(d) == len(RUNS) and all(v[0] >= SH and v[1] >= UFB for v in d.values())
        rows.append(dict(tips=",".join(sorted(s)), n_tips=len(s), n_runs=len(d), stable=st,
                         min_sh=min(v[0] for v in d.values()), min_ufb=min(v[1] for v in d.values())))
    rd = pd.DataFrame(rows)
    rd.to_csv(OUT / "tree_splits_rederived.tsv", sep="\t", index=False)
    tab_set = set(splits.tips); tab_stable = set(splits[splits.stable].tips)
    rd_stable = set(rd[rd.stable].tips)
    key = []

    def K(n, v, d, s="results/antigen_family/r2_phylogeny_stable_bipartitions.tsv"):
        key.append(dict(name=n, value=v, definition=d, source_file=s))
    K("splits_distinct_rederived", f"{len(rd)} (table {len(splits)}; identical sets: {set(rd.tips) == tab_set})",
      "distinct non-trivial splits of the 7 treefiles, re-derived with Bio.Phylo", "data/antigen_family/r2/phylogeny/tree_splits_rederived.tsv")
    K("splits_stable_rederived", f"{len(rd_stable)} (table {len(tab_stable)}; identical sets: {rd_stable == tab_stable})",
      "stable = in all 7 runs, SH-aLRT >= 80 and UFBoot >= 95 in every run", "data/antigen_family/r2/phylogeny/tree_splits_rederived.tsv")

    # ---------------- stable split table
    stab = splits[splits.stable & (splits.n_tips_smaller_side >= 2)].copy()
    sets = {i: frozenset(r.tips.split(",")) for i, r in stab.iterrows()}
    order = sorted(sets, key=lambda i: (-len(sets[i]), stab.loc[i, "tips"]))
    sid = {i: f"S{k:03d}" for k, i in enumerate(order, 1)}
    out = []
    for i in order:
        S = sets[i]; r = stab.loc[i]
        spc = collections.Counter(x for t in S for x in tinfo[t]["species"])
        gen = sorted({GENUS[x] for x in spc})
        roles = collections.Counter(tinfo[t]["role"] for t in S)
        roleset = list(roles)[0] if len(roles) == 1 else "mixed"
        ty = collections.Counter(); tytips = collections.Counter()
        for t in S:
            for k, v in tinfo[t]["types"].items():
                ty[k] += v; tytips[k] += 1
        # synteny per genus
        sg_by_genus = collections.defaultdict(lambda: collections.defaultdict(set))
        sgall = collections.defaultdict(set)
        for t in S:
            for sg, v in tinfo[t]["sgs"].items():
                for tag, e, nsh in v:
                    g_ = GENUS[TAG2SP.get(tag, tag)]
                    sg_by_genus[g_][sg].add(e)
                    sgall[sg].add(f"{tag}:{e}:{nsh}")
        placed = {g_: {sg for sg in d_ if sg.startswith("SG")} for g_, d_ in sg_by_genus.items()}
        posd = {g_: {sg for sg, es in d_.items() if sg.startswith("SG") and es & POSITIONAL} for g_, d_ in sg_by_genus.items()}
        tax_gen = [g_ for g_ in gen if g_ != "non_taeniid"]
        # pairwise between genera: same placed synteny group (positional in both genera / not) or different groups
        if len(tax_gen) < 2:
            xs = "single_genus"
        else:
            parts = []
            for a_, b_ in [(x, y) for k_, x in enumerate(tax_gen) for y in tax_gen[k_ + 1:]]:
                if not placed.get(a_) or not placed.get(b_):
                    miss = ",".join(g_ for g_ in (a_, b_) if not placed.get(g_))
                    parts.append(f"{a_}-{b_}:not_testable(no placed member in {miss})"); continue
                common = placed[a_] & placed[b_]
                common_pos = posd.get(a_, set()) & posd.get(b_, set())
                parts.append(f"{a_}-{b_}:" + ("same_group_positional(" + ",".join(sorted(common_pos)) + ")" if common_pos else
                                             "same_group_non_positional(" + ",".join(sorted(common)) + ")" if common else
                                             "different_groups"))
            xs = "; ".join(parts)
        # nesting: smallest stable split strictly containing this one
        par = [j for j in order if j != i and S < sets[j]]
        parent = min(par, key=lambda j: len(sets[j])) if par else None
        par_same = [j for j in par if (lambda rr: (list(rr)[0] if len(rr) == 1 else "mixed"))(collections.Counter(tinfo[t]["role"] for t in sets[j])) == roleset]
        parent_same = min(par_same, key=lambda j: len(sets[j])) if par_same else None
        out.append(dict(split_id=sid[i], n_tips=len(S), ge4_tips=len(S) >= 4,
                        n_genes_or_loci=int(r.n_genes_or_loci_represented),
                        species_tip_counts=";".join(f"{k}:{v}" for k, v in sorted(spc.items())),
                        n_species=len(spc), genera=";".join(gen), composition_class=composition(set(spc)),
                        role_set=roleset, roles=";".join(f"{k}:{v}" for k, v in sorted(roles.items())), mixed_roles=roleset == "mixed",
                        has_multispecies_tip=any(len(tinfo[t]["species"]) > 1 for t in S),
                        has_published_tip=any(t.startswith("PUB_") for t in S),
                        named_types_units=";".join(f"{k}:{v}" for k, v in sorted(ty.items())),
                        named_types_tips=";".join(f"{k}:{v}" for k, v in sorted(tytips.items())),
                        named_types_present=";".join(k for k in NAMED if ty.get(k)) or "none",
                        synteny_groups=" | ".join(f"{sg}[{','.join(sorted(v))}]" for sg, v in sorted(sgall.items())) or "none",
                        n_placed_groups=len({sg for sg in sgall if sg.startswith("SG")}),
                        placed_groups_by_genus=" | ".join(f"{g_}:{','.join(sorted(v))}" for g_, v in sorted(placed.items()) if v) or "none",
                        positional_groups_by_genus=" | ".join(f"{g_}:{','.join(sorted(v))}" for g_, v in sorted(posd.items()) if v) or "none",
                        cross_genus_synteny=xs,
                        min_sh=r.min_sh, min_ufb=r.min_ufb,
                        parent_split=sid[parent] if parent is not None else "none",
                        maximal=parent is None,
                        parent_split_same_roleset=sid[parent_same] if parent_same is not None else "none",
                        maximal_within_roleset=parent_same is None,
                        tips=r.tips))
    ST = pd.DataFrame(out)
    ST.to_csv(RES / "r2_phylogeny_stable_bipartitions.tsv", sep="\t", index=False)

    # ---------------- counts
    classes = ["species_specific", "within_Taenia_ge2_species", "Taenia+Hydatigera", "Taenia+Echinococcus",
               "Taenia+Echinococcus+Hydatigera", "Echinococcus_ge2_species", "Echinococcus+Hydatigera",
               "other_with_non_taeniid"]
    crow = []
    subsets = [("all_stable_ge2_tips", ST, "maximal"), ("stable_ge4_tips", ST[ST.ge4_tips], "maximal"),
               ("maximal_any_role", ST[ST.maximal], "maximal"),
               ("maximal_within_roleset", ST[ST.maximal_within_roleset], "maximal_within_roleset")]
    for sname, d, _ in subsets:
        for rs in ["all", "OAF", "oncA-like", "generic", "mixed"]:
            x = d if rs == "all" else d[d.role_set == rs]
            for c in classes:
                crow.append(dict(subset=sname, role_set=rs, composition_class=c, n_splits=int((x.composition_class == c).sum())))
            crow.append(dict(subset=sname, role_set=rs, composition_class="total", n_splits=len(x)))
    CN = pd.DataFrame(crow)
    CN.to_csv(RES / "r2_phylogeny_stable_bipartition_counts.tsv", sep="\t", index=False)

    # ---------------- reference-clade checks from the trees
    ttypes = {t: set(tinfo[t]["types"]) for t in tips.index}
    reft = {t: set(str(tips.loc[t, "ref_tags"]).split(";")) for t in tips.index}
    ref = tsv(AF / "phylogeny_r1/input_final/reference_clades.tsv")
    chk = []
    for c in ref.itertuples():
        anc = frozenset(t for t in tips.index if c.clade in reft[t])
        allowed = set(c.allowed_types.split(";"))
        excl = set(str(c.exclude_tags).split(";")) - {"NA", "nan", ""}
        for rn in RUNS:
            allt, sp = trees[rn]
            best = None
            for s, (sh_, uf, side) in sp.items():
                for sd in (side, allt - side):
                    if anc <= sd and (best is None or len(sd) < len(best[0])):
                        best = (sd, sh_, uf)
            sd, sh_, uf = best
            foreign = sorted(t for t in sd - anc if not (ttypes[t] & allowed) or (excl & reft[t]))
            chk.append(dict(clade=c.clade, run=rn, n_anchor_tips=len(anc), n_side=len(sd), recovered=not foreign,
                            sh=sh_, ufb=uf, meets_threshold=(not foreign) and sh_ >= SH and uf >= UFB,
                            n_foreign=len(foreign),
                            foreign_roles=";".join(f"{k}:{v}" for k, v in sorted(collections.Counter(tinfo[t]["role"] for t in foreign).items())) or "none",
                            foreign_tips=",".join(foreign) or "none"))
    CK = pd.DataFrame(chk)
    CK.to_csv(RES / "r2_phylogeny_reference_clade_checks.tsv", sep="\t", index=False)

    # ---------------- key numbers
    def n(cls, d=ST):
        return int((d.composition_class == cls).sum())
    K("stable_splits_ge2_tips", len(ST), "stable splits with >= 2 tips on the smaller side")
    K("stable_splits_ge4_tips", int(ST.ge4_tips.sum()), "of which >= 4 tips")
    K("stable_splits_maximal", int(ST.maximal.sum()), "stable splits not nested in another stable split (any role)")
    for sub, d in [("all", ST), ("ge4", ST[ST.ge4_tips]), ("maximal", ST[ST.maximal])]:
        for rs in ["OAF", "oncA-like", "mixed", "generic"]:
            x = d[d.role_set == rs]
            K(f"stable_{sub}_{rs}", len(x), f"{sub} stable splits whose tips are all {rs}: " +
              "; ".join(f"{c} {n(c, x)}" for c in classes if n(c, x)))
    oaf = ST[ST.role_set == "OAF"]
    K("stable_OAF_ge2_Taenia_species", int(oaf.species_tip_counts.apply(lambda s: sum(GENUS[x.split(':')[0]] == "Taenia" for x in s.split(';')) >= 2).sum()),
      "OAF-only stable splits containing >= 2 Taenia species (any composition)")
    K("stable_OAF_cross_genus", int(oaf.composition_class.isin(["Taenia+Echinococcus", "Taenia+Hydatigera", "Taenia+Echinococcus+Hydatigera", "Echinococcus+Hydatigera"]).sum()),
      "OAF-only stable splits containing units of >= 2 genera: " + ";".join(f"{r.split_id}({r.composition_class},{r.n_tips} tips,{r.cross_genus_synteny})" for r in oaf[oaf.composition_class.isin(["Taenia+Echinococcus", "Taenia+Hydatigera", "Taenia+Echinococcus+Hydatigera", "Echinococcus+Hydatigera"])].itertuples()))
    for c in ["18K", "OAF_all", "EG95_type_r0", "EG95_vaccine_genes", "16K", "45W_Tso31", "oncB"]:
        x = CK[CK.clade == c]
        K(f"refclade_{c}", f"recovered {int(x.recovered.sum())}/7; meets threshold {int(x.meets_threshold.sum())}/7; "
          f"min SH {x[x.recovered].sh.min()} / min UFB {x[x.recovered].ufb.min()}; foreign tips per run: " +
          ";".join(f"{r.run}:{r.n_foreign}({r.foreign_roles})" for r in x.itertuples() if r.n_foreign),
          "re-derived from the seven treefiles with the rule of 40_phylogeny_r1.py", "results/antigen_family/r2_phylogeny_reference_clade_checks.tsv")
    pd.DataFrame(key).to_csv(RES / "r2_phylogeny_key_numbers.tsv", sep="\t", index=False)
    print(pd.DataFrame(key).to_string())
    print(CN[(CN.n_splits > 0)].to_string())


if __name__ == "__main__":
    main()
