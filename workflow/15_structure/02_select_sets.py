"""Select the structure set exactly as in DECISION_RULE.md ("Sets"); deterministic (seed 20261212).

Outputs
  results/structure/structure_set.tsv          one row per model to predict
  results/structure/structure_set_summary.tsv  counts per set / split / stratum
  results/structure/structure_set_checks.tsv   the pre-registered checks (prototypes, halves, candidate leakage)
  data/structure/sets/                          FASTA + MMseqs2 70 % clusters used for de-replication
"""
from __future__ import annotations

import math
import subprocess
import sys
from collections import Counter

import numpy as np
import pandas as pd

sys.path.insert(0, str(__import__("pathlib").Path(__file__).resolve().parent))
from common import (DAT, GEN_STRATUM, MMSEQS, PRIMARY_GENES, R, RES, SEED, TAENIID, read_fasta,  # noqa: E402
                    safe_id, write_fasta)

OUTD = DAT / "sets"; OUTD.mkdir(parents=True, exist_ok=True); RES.mkdir(parents=True, exist_ok=True)
FLANK, MAXLEN = 10, 250
N_OAF, N_GEN_PER_STRATUM, N_ONCA, N_MIXED, N_HMIC_INTERVAL = 100, 25, 50, 20, 60
NAMED_TYPES = ["18K", "16K", "45W_d1", "45W_d2", "Tso31_d1", "Tso31_d2", "EG95", "oncB"]
rng = np.random.default_rng(SEED)
log = open(OUTD / "02_select_sets.log", "w")


def say(*a):
    msg = " ".join(str(x) for x in a)
    print(msg); log.write(msg + "\n")


# ------------------------------------------------------------------ inputs
fn3 = pd.read_csv(R / "results/antigen_family/fn3_units.tsv", sep="\t")
cls = pd.read_csv(R / "data/antigen_family/r1/reference/catalogue_unit_classes.tsv", sep="\t")
cat = fn3.merge(cls[["unit_id", "ref_class", "ref_subclass"]], on="unit_id", how="left", validate="1:1")
cat["gene"] = cat.protein.str.split("|").str[1]
nt = pd.read_csv(R / "results/antigen_family/oaf_unit_named_types.tsv", sep="\t")
nt = nt[~nt.input.str.startswith("loci_")][["unit_id", "named_type_call"]]
cat = cat.merge(nt, on="unit_id", how="left", validate="1:1")
cand = pd.read_csv(R / "results/antigen_family/nontaeniid_OAF_like_candidates.tsv", sep="\t")
sys.path.insert(0, str(R / "workflow" / "lib"))
import family_membership as fm  # noqa: E402  (frozen family membership, S3-04)
mixed = fm.load()                 # the OAF_oncA_mixed genes of the freeze (same rows/order as oaf_oncA_mixed_architecture.tsv)
mixed = mixed[mixed.count_class == "OAF_oncA_mixed"][["protein", "tag", "gene_id", "units"]].reset_index(drop=True)
syn = pd.read_csv(R / "results/antigen_family/synteny_outgroup_intervals.tsv", sep="\t")
pfam_h = pd.read_csv(R / "results/domains/hmic.pfam.tsv", sep="\t", usecols=["gene_id", "seq_id"])

unit_seq = read_fasta(R / "data/antigen_family/r1/units/fn3_units.faa")
need_prot = set(cat.protein)
prot_seq = read_fasta(R / "data/antigen_family/r1/units/targets.faa", keep=need_prot)
hmic_prot = read_fasta(R / "data/proteomes/hmic.longest_isoform.faa")
say(f"catalogue units {len(cat)}; protein sequences loaded {len(prot_seq)}/{len(need_prot)}")
assert len(prot_seq) == len(need_prot), "missing protein sequences"

# sanity: catalogue envelope == protein substring
bad = [u for u, p, s, e in zip(cat.unit_id, cat.protein, cat.unit_start, cat.unit_end)
       if prot_seq[p][s - 1:e] != unit_seq[u]]
assert not bad, f"{len(bad)} unit sequences differ from protein substrings, e.g. {bad[:3]}"

# ------------------------------------------------------------------ exclusions from every reference / oncA pool
cand_mh = cand[cand.tag.isin(["mcor", "hmic"])].copy()
hm_int = syn[(syn.target == "hmic") & syn["query"].isin(["SG001", "SG023", "SG129"]) & (syn.interval_status == "bracketed")]
assert len(hm_int) == 3, hm_int
interval_genes = sorted({g for gs in hm_int.genes for g in str(gs).split(";") if g and g != "none"})
excluded_genes = set(cand_mh.gene_id) | set(interval_genes) | {"TsM_000955400"}
excluded_proteins = set(mixed.protein)
cat["excluded_from_pools"] = cat.gene.isin(excluded_genes) | cat.protein.isin(excluded_proteins)
say(f"excluded from reference/oncA pools: {cat.excluded_from_pools.sum()} units "
    f"({len(excluded_genes)} candidate/context genes, {len(excluded_proteins)} mixed-architecture models)")


def segment(protein, s, e):
    L = len(prot_seq[protein])
    ss, ee = max(1, s - FLANK), min(L, e + FLANK)
    return ss, ee, prot_seq[protein][ss - 1:ee]


seg = [segment(p, s, e) for p, s, e in zip(cat.protein, cat.unit_start, cat.unit_end)]
cat["seg_start"] = [x[0] for x in seg]; cat["seg_end"] = [x[1] for x in seg]; cat["segseq"] = [x[2] for x in seg]
cat["seg_len"] = cat.segseq.str.len()
cat = cat[cat.unit_len <= MAXLEN].copy()          # rule: units longer than 250 aa are not used
cat["rand"] = rng.random(len(cat))                # one fixed random key per unit (seeded)


def mmseqs_cluster(df, name):
    """MMseqs2 easy-cluster at 70 % identity (80 % coverage, greedy) on the catalogue envelope sequences."""
    fa = OUTD / f"{name}.faa"; pre = OUTD / f"{name}_c70"
    write_fasta(fa, [(u, unit_seq[u]) for u in sorted(df.unit_id)])
    tsv = OUTD / f"{name}_c70_cluster.tsv"
    if not tsv.exists() or tsv.stat().st_mtime < fa.stat().st_mtime:
        subprocess.run([MMSEQS, "easy-cluster", str(fa), str(pre), str(OUTD / f"tmp_{name}"), "--min-seq-id", "0.7",
                        "-c", "0.8", "--cov-mode", "0", "--cluster-mode", "2", "--threads", "1", "-v", "1"],
                       check=True)
    cl = pd.read_csv(tsv, sep="\t", header=None, names=["rep", "member"])
    return dict(zip(cl.member, cl.rep))


def largest_remainder(weights: dict, total: int) -> dict:
    tot = sum(weights.values())
    raw = {k: total * w / tot for k, w in weights.items()}
    base = {k: int(math.floor(v)) for k, v in raw.items()}
    rest = total - sum(base.values())
    for k in sorted(raw, key=lambda k: (-(raw[k] - base[k]), k))[:rest]:
        base[k] += 1
    return base


def split_halves(df, stratum_col):
    """Random split within strata: per stratum, half (rounded by a seeded coin) to reference, rest held-out."""
    split = pd.Series("NA", index=df.index)
    for s, g in df.groupby(stratum_col, sort=True):
        idx = list(g.sort_values("rand").index)
        n_ref = len(idx) // 2 + (int(rng.integers(0, 2)) if len(idx) % 2 else 0)
        split[idx[:n_ref]] = "reference"; split[idx[n_ref:]] = "heldout"
    return split


rows = []


def add(df, set_name, stratum, named_type, split, priority):
    for i, r in df.iterrows():
        rows.append(dict(unit_id=r.unit_id, protein=r.protein, tag=r.tag, species=r.species, set=set_name,
                         stratum=stratum if isinstance(stratum, str) else stratum[i],
                         named_type=named_type if isinstance(named_type, str) else named_type[i],
                         split=split if isinstance(split, str) else split[i],
                         env_start=r.unit_start, env_end=r.unit_end, seg_start=r.seg_start, seg_end=r.seg_end,
                         seg_len=r.seg_len, sequence=r.segseq,
                         priority=priority if isinstance(priority, int) else priority[i],
                         ref_class=r.ref_class, ref_subclass=r.ref_subclass, unit_len=r.unit_len,
                         is_prototype=isinstance(r.named_prototype, str), named_prototype=r.named_prototype))


# ------------------------------------------------------------------ candidates (primary) + other units of their genes
cand_primary = cand_mh[cand_mh.gene_id.isin(PRIMARY_GENES)]
assert sorted(cand_primary.gene_id) == sorted(PRIMARY_GENES) and (cand_primary.top_class == "OAF").all()
prim_ids = [f"{p}/{u}" for p, u in zip(cand_primary.protein, cand_primary.unit)]
assert set(prim_ids) <= set(cat.unit_id), set(prim_ids) - set(cat.unit_id)
cp = cat[cat.unit_id.isin(prim_ids)]
add(cp, "candidate_primary", "Mesocestoides corti", "NA", "NA", 1)
co = cat[cat.gene.isin(PRIMARY_GENES) & ~cat.unit_id.isin(prim_ids)]
add(co, "context_candidate_gene_units", "Mesocestoides corti", "NA", "NA", 7)
say(f"candidate_primary {len(cp)}; other units of the candidate genes {len(co)}")

# ------------------------------------------------------------------ OAF set
oaf_pool = cat[(cat.ref_class == "OAF") & ~cat.excluded_from_pools &
               (cat.named_prototype.notna() | cat.tag.isin(TAENIID))].copy()
oaf_pool["named_type_set"] = np.where(oaf_pool.named_prototype.notna(), oaf_pool.named_type,
                                      oaf_pool.named_type_call.fillna("unlabelled"))
n_pub_dropped = ((cat.ref_class == "OAF") & cat.tag.isin(["ref_uniprot", "ref_genbank"]) & cat.named_prototype.isna()).sum()
say(f"OAF pool {len(oaf_pool)} (16 prototypes + taeniid proteome OAF units); "
    f"{n_pub_dropped} published non-prototype OAF units not used (no unit-level named-type label)")
assert oaf_pool.named_prototype.notna().sum() == 16
cl = mmseqs_cluster(oaf_pool, "oaf_pool")
oaf_pool["cluster"] = oaf_pool.unit_id.map(cl)
oaf_pool["k_proto"] = oaf_pool.named_prototype.isna().astype(int)
oaf_pool["k_named"] = (~oaf_pool.named_type_set.isin(NAMED_TYPES)).astype(int)
reps = []
for c, g in oaf_pool.groupby("cluster", sort=True):
    pro = g[g.k_proto == 0]
    reps.extend(pro.index if len(pro) else [g.sort_values(["k_named", "rand"]).index[0]])
oaf_rep = oaf_pool.loc[reps]
say(f"OAF 70 % clusters {oaf_pool.cluster.nunique()}; representatives {len(oaf_rep)}")
if len(oaf_rep) > N_OAF:
    keep = oaf_rep[(oaf_rep.k_proto == 0) | (oaf_rep.k_named == 0)]
    rest = oaf_rep.drop(keep.index)
    rest = rest.assign(stratum=rest.named_type_set + "|" + rest.tag)
    alloc = largest_remainder(rest.stratum.value_counts().to_dict(), N_OAF - len(keep))
    pick = [i for s, g in rest.groupby("stratum", sort=True) for i in g.sort_values("rand").index[:alloc.get(s, 0)]]
    oaf_sel = pd.concat([keep, rest.loc[pick]])
else:
    oaf_sel = oaf_rep
oaf_sel = oaf_sel.copy()
oaf_sel["split"] = split_halves(oaf_sel, "named_type_set")
add(oaf_sel, "OAF", oaf_sel.named_type_set, oaf_sel.named_type_set, oaf_sel.split,
    pd.Series(np.where(oaf_sel.named_prototype.notna(), 2, np.where(oaf_sel.split == "reference", 3, 5)),
              index=oaf_sel.index))
say(f"OAF selected {len(oaf_sel)}: " + str(Counter(zip(oaf_sel.named_type_set, oaf_sel.split))))

# ------------------------------------------------------------------ generic FnIII set (length-matched to the OAF set)
q = np.quantile(oaf_sel.unit_len, [0, .25, .5, .75, 1.0])
edges = sorted(set(q.tolist()))
bins = [(edges[0], edges[1])] + [(edges[i], edges[i + 1]) for i in range(1, len(edges) - 1)]


def lbin(L):
    if L < edges[0] or L > edges[-1]:
        return -1
    if L <= edges[1]:
        return 0
    for i in range(1, len(edges) - 1):
        if edges[i] < L <= edges[i + 1]:
            return i
    return -1


oaf_bin_frac = pd.Series([lbin(x) for x in oaf_sel.unit_len]).value_counts(normalize=True).sort_index()
say(f"OAF unit-length quartile edges {q.tolist()} -> bins {bins}; OAF fraction per bin {oaf_bin_frac.round(3).to_dict()}")
gen_pool = cat[(cat.ref_class == "generic_FnIII") & cat.tag.isin(list(GEN_STRATUM)) & ~cat.excluded_from_pools].copy()
assert not gen_pool.gene.isin(PRIMARY_GENES).any()
cl = mmseqs_cluster(gen_pool, "generic_pool")
gen_pool["cluster"] = gen_pool.unit_id.map(cl)
gen_rep = gen_pool.loc[[g.sort_values("rand").index[0] for _, g in gen_pool.groupby("cluster", sort=True)]].copy()
gen_rep["gstratum"] = gen_rep.tag.map(GEN_STRATUM)
gen_rep["lbin"] = [lbin(x) for x in gen_rep.unit_len]
say(f"generic pool {len(gen_pool)} units, {len(gen_rep)} 70 % representatives; "
    f"in OAF length range {int((gen_rep.lbin >= 0).sum())}")
alloc_bin = largest_remainder(oaf_bin_frac.to_dict(), N_GEN_PER_STRATUM)
pick = []
for st in ["taeniid", "nontaeniid_cestode", "other_flatworm", "host"]:
    short = []
    for b, n in sorted(alloc_bin.items()):
        g = gen_rep[(gen_rep.gstratum == st) & (gen_rep.lbin == b)].sort_values("rand")
        pick.extend(g.index[:n])
        if len(g) < n:
            short.append((b, n - len(g), len(g), n))
    for b, k, have, n in short:
        # shortfall (a bin can be a single length, e.g. exactly 97 aa): fill from the same stratum with the
        # in-range representatives closest in length to that bin, ties by the seeded random key
        lo, hi = bins[b]
        alt = gen_rep[(gen_rep.gstratum == st) & (gen_rep.lbin >= 0) & ~gen_rep.index.isin(pick)].copy()
        alt["dist"] = [max(lo - L, L - hi, 0) for L in alt.unit_len]
        fill = list(alt.sort_values(["dist", "rand"]).index[:k])
        say(f"NOTE generic stratum {st} bin {b} {bins[b]}: only {have} < {n}; filled {len(fill)} "
            f"from nearest lengths {sorted(alt.loc[fill, 'unit_len'].tolist())}")
        pick.extend(fill)
gen_sel = gen_rep.loc[pick].copy()
gen_sel["split"] = split_halves(gen_sel, "gstratum")
add(gen_sel, "generic_FnIII", gen_sel.gstratum, "NA", gen_sel.split,
    pd.Series(np.where(gen_sel.split == "reference", 4, 6), index=gen_sel.index))
say(f"generic selected {len(gen_sel)}: " + str(Counter(zip(gen_sel.gstratum, gen_sel.split))))

# ------------------------------------------------------------------ oncA-like set
onc_pool = cat[(cat.ref_class == "oncA_like") & ~cat.excluded_from_pools].copy()
cl = mmseqs_cluster(onc_pool, "onca_pool")
onc_pool["cluster"] = onc_pool.unit_id.map(cl)
onc_pool["k_onca"] = (~onc_pool.protein.str.contains(r"\|P22080\|")).astype(int)   # published oncA preferred as rep
onc_rep = onc_pool.loc[[g.sort_values(["k_onca", "rand"]).index[0] for _, g in onc_pool.groupby("cluster", sort=True)]]
alloc = largest_remainder(onc_rep.ref_subclass.value_counts().to_dict(), N_ONCA)
pick = []
for s, g in onc_rep.groupby("ref_subclass", sort=True):
    pick.extend(g.sort_values(["k_onca", "rand"]).index[:alloc[s]])
onc_sel = onc_rep.loc[pick]
add(onc_sel, "oncA_like", onc_sel.ref_subclass, "NA", "NA", 8)
say(f"oncA-like pool {len(onc_pool)}, reps {len(onc_rep)}, selected {len(onc_sel)}: {Counter(onc_sel.ref_subclass)}")

# ------------------------------------------------------------------ context
oth = cand_mh[~cand_mh.gene_id.isin(PRIMARY_GENES)]
ids = [f"{p}/{u}" for p, u in zip(oth.protein, oth.unit)]
ctx = cat[cat.unit_id.isin(ids)]
assert len(ctx) == len(ids), set(ids) - set(cat.unit_id)
add(ctx, "context_nontaeniid_rows", ctx.tag, "NA", "NA", 10)
tsm = cat[(cat.gene == "TsM_000955400") & (cat.ref_class == "OAF")]
add(tsm, "context_TsM_000955400", "tsol_wbps", "NA", "NA", 9)
mix_ids = []
for p, units in zip(mixed.protein, mixed.units):
    for u in units.split(";"):
        rng_, klass, _ = u.split(":")
        if klass == "OAF":
            mix_ids.append(f"{p}/{rng_}")
mx = cat[cat.unit_id.isin(mix_ids)].sort_values("rand").drop_duplicates("segseq")
say(f"mixed-architecture OAF units {len(mix_ids)} (in catalogue {cat.unit_id.isin(mix_ids).sum()}), "
    f"distinct segments {len(mx)}")
mx = mx.iloc[:N_MIXED]
add(mx, "context_mixed_architecture", mx.tag, "NA", "NA", 11)
# H. microstoma interval genes without a Pfam domain (GA-filtered table results/domains/hmic.pfam.tsv), <= 250 aa
gene2prot = {k.split("|")[1]: k for k in hmic_prot}
with_pfam = set(pfam_h.gene_id)
hrows = []
for g in interval_genes:
    p = gene2prot.get(g)
    if p is None:
        say(f"WARNING interval gene {g} not in hmic proteome"); continue
    s = hmic_prot[p]
    if g in with_pfam or len(s) > MAXLEN:
        continue
    hrows.append(dict(unit_id="NA", protein=p, tag="hmic", species="Hymenolepis microstoma", unit_start=1,
                      unit_end=len(s), seg_start=1, seg_end=len(s), seg_len=len(s), segseq=s, ref_class="NA",
                      ref_subclass="NA", unit_len=len(s), named_prototype=np.nan, gene=g))
hdf = pd.DataFrame(hrows)
hdf["rand"] = rng.random(len(hdf))
say(f"H. microstoma interval genes {len(interval_genes)}; without Pfam and <= {MAXLEN} aa: {len(hdf)}")
hdf = hdf.sort_values("rand").iloc[:N_HMIC_INTERVAL]
qmap = {g: q_ for q_, gs in zip(hm_int["query"], hm_int.genes) for g in str(gs).split(";")}
add(hdf, "context_hmic_interval", pd.Series([qmap[g] for g in hdf.gene], index=hdf.index), "NA", "NA", 12)

# ------------------------------------------------------------------ assemble
S = pd.DataFrame(rows)
gene = S.protein.str.split("|").str[1]
S["model_id"] = [safe_id(f"{t}__{g}__{'full' if u == 'NA' else u.split('/')[-1]}")
                 for t, g, u in zip(S.tag, gene, S.unit_id)]
assert S.model_id.is_unique and (S.seg_len <= MAXLEN).all()
S = S.sort_values(["priority", "seg_len", "model_id"]).reset_index(drop=True)
cols = ["model_id", "unit_id", "protein", "tag", "species", "set", "stratum", "named_type", "split", "env_start",
        "env_end", "seg_start", "seg_end", "seg_len", "sequence", "priority", "ref_class", "ref_subclass", "unit_len",
        "is_prototype", "named_prototype"]
S[cols].to_csv(RES / "structure_set.tsv", sep="\t", index=False, na_rep="NA")
summ = S.groupby(["set", "split", "stratum"]).size().rename("n").reset_index()
summ.to_csv(RES / "structure_set_summary.tsv", sep="\t", index=False)

# ------------------------------------------------------------------ checks
checks = []
o = S[S.set == "OAF"]
checks.append(("all_16_prototypes_included", int(o.is_prototype.sum()), "PASS" if o.is_prototype.sum() == 16 else "FAIL"))
for t in NAMED_TYPES:
    n = (o.named_type == t).sum(); nr = ((o.named_type == t) & (o.split == "reference")).sum()
    nh = ((o.named_type == t) & (o.split == "heldout")).sum()
    status = ("PASS" if nr > 0 and nh > 0 else "FAIL") if n >= 4 else "NA (<4 units; not required)"
    checks.append((f"named_type_{t}_in_both_halves", f"n={n};reference={nr};heldout={nh}", status))
refsets = S[S.set.isin(["OAF", "generic_FnIII", "oncA_like"])]
leak = refsets.protein.str.split("|").str[1].isin(PRIMARY_GENES + list(cand_mh.gene_id)).sum()
checks.append(("no_candidate_gene_in_reference_or_oncA_sets", int(leak), "PASS" if leak == 0 else "FAIL"))
checks.append(("max_seg_len", int(S.seg_len.max()), "PASS" if S.seg_len.max() <= MAXLEN else "FAIL"))
checks.append(("n_total", len(S), "target ~300-330"))
C = pd.DataFrame(checks, columns=["check", "value", "status"])
C.to_csv(RES / "structure_set_checks.tsv", sep="\t", index=False)
say(C.to_string(index=False))
say(S.groupby(["set", "split"]).size().to_string())
