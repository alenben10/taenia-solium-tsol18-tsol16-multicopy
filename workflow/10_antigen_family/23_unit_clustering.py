#!/usr/bin/env python3
"""R1 step 2: FAMILY-AGNOSTIC clustering of all FnIII-like units (R1-02) + bottleneck analysis (R1-01).

No seed, profile or class label is used to build the graph: only unit-vs-unit phmmer bit scores.
(Units themselves were detected partly with OAF-derived HMMs, see 21_*; seed independence holds for
this clustering step, not for unit detection.)

1. Identical unit sequences are collapsed (representative = named prototype if any, else first id).
2. All-vs-all phmmer (fixed -Z/--domZ 250000, report >= 10 bits, 2 CPU); undirected edge weight =
   max of the two directed full-sequence bit scores.
3. (a) MCL (mcl 22-282, -I 1.4 / 2 / 4) on edges >= mcl_min_bits, weight = bits;
   (b) single-linkage components at bit thresholds 15..150;
   (c) average-linkage (UPGMA) on d = 1 - S_ab / min(S_aa, S_bb) (self scores from phmmer), cut at 0.5..0.95;
   (d) 2-D embedding of the same distances (t-SNE, precomputed, perplexity 30, seed 1; substitutes the
       CLANS force-directed layout, which collapsed - see docs).
4. Bottlenecks: maximum spanning tree of the bit-score graph; for every pair of unit sets
   (named types, generic FN1/TTN, all non-taeniid units ...) the minimax-path (bottleneck) bit score =
   the single-linkage join level; the same on the round-0 whole-protein seed graph (ava.tbl, E-values).
Outputs (results/antigen_family/): fn3_unit_clusters.tsv, fn3_cluster_summary.tsv, fn3_type_bottlenecks.tsv,
  seed_graph_bottlenecks.tsv, figE_fn3_unit_clustering.{pdf,png}, figE_fn3_unit_clustering_data.tsv
Run: nice -n 10 python3 -I workflow/10_antigen_family/23_unit_clustering.py
"""
import collections, subprocess, sys
import os
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.sparse import csr_matrix, coo_matrix
from scipy.sparse.csgraph import minimum_spanning_tree, connected_components
from scipy.cluster.hierarchy import linkage, fcluster
from scipy.spatial.distance import squareform

ROOT = Path(__file__).resolve().parents[2]
# working roots (override for a clean re-run: R1_WORKDIR, R1_RESULTS)
R1 = Path(os.environ.get("R1_WORKDIR", ROOT / "data/antigen_family/r1"))
RESDIR = Path(os.environ.get("R1_RESULTS", ROOT / "results/antigen_family"))
sys.path.insert(0, str(ROOT / "workflow/10_antigen_family"))
W = R1 / "cluster"; W.mkdir(parents=True, exist_ok=True)
RES = RESDIR
CPU = "2"
import importlib.util as _ilu
_spec = _ilu.spec_from_file_location("r1c23", ROOT / "workflow/10_antigen_family/22_classify_units.py")
K22 = _ilu.module_from_spec(_spec); _spec.loader.exec_module(K22)
Z = 250000
REPORT_BITS = 10
MCL_MIN_BITS = 15
INFLATIONS = [1.4, 2.0, 4.0]
SL_THRESH = [15, 20, 25, 30, 35, 40, 50, 60, 80, 100, 150]
AVG_CUTS = [0.5, 0.6, 0.7, 0.8, 0.9, 0.95]
TAENIID = ["tsol_wbps", "tsol_gb", "tsag", "tasi", "tmul", "htae", "emul", "egra"]
TAGS = TAENIID + ["hmic", "mcor", "sman", "smed", "mlig", "hsap", "sscr"]
OAF_TYPES = ["18K", "16K", "45W_d1", "45W_d2", "Tso31_d1", "Tso31_d2", "EG95", "oncB"]
ALL_TYPES = OAF_TYPES + ["oncA", "generic_FN1", "generic_TTN"]


def sh(c):
    subprocess.run(c, shell=True, check=True, executable="/bin/bash")


def read_fasta(p):
    d, n = {}, None
    for l in open(p):
        l = l.rstrip()
        if l.startswith(">"):
            n = l[1:].split()[0]; d[n] = []
        elif n:
            d[n].append(l)
    return {k: "".join(v) for k, v in d.items()}


def mst_adj(n, i, j, bits):
    """Maximum spanning forest (via MST on max+1-bits) -> adjacency list with bit weights."""
    w = (bits.max() + 1.0) - bits
    M = coo_matrix((w, (i, j)), shape=(n, n)).tocsr()
    T = minimum_spanning_tree(M).tocoo()
    adj = collections.defaultdict(list)
    for a, b, v in zip(T.row, T.col, T.data):
        bb = bits.max() + 1.0 - v
        adj[a].append((b, bb)); adj[b].append((a, bb))
    return adj


def path_min_from(adj, srcs):
    """bottleneck (max over paths of min edge) from a set of sources to every node of the forest;
    also returns the bottleneck edge on the tree path."""
    best, edge = {}, {}
    for s in srcs:
        best[s] = np.inf; edge[s] = None
    st = list(srcs)
    while st:
        u = st.pop()
        for v, w in adj[u]:
            if v not in best:
                if w < best[u]:
                    best[v], edge[v] = w, (u, v, w)
                else:
                    best[v], edge[v] = best[u], edge[u]
                st.append(v)
    return best, edge


def seed_graph_bottlenecks():
    """Round-0 whole-protein seed graph (03_build_profiles.py ava.tbl; phmmer, Z = 215 sequences)."""
    E = {}
    for l in open(ROOT / "data/antigen_family/profiles/ava.tbl"):
        if l.startswith("#"):
            continue
        x = l.split()
        t, q, e, b = x[0], x[2], float(x[4]), float(x[5])
        if t == q:
            continue
        k = tuple(sorted((t, q)))
        if k not in E or e < E[k][0]:
            E[k] = (e, max(b, E.get(k, (1, 0))[1]))
    seeds = pd.read_csv(ROOT / "data/antigen_family/profiles/family_uniprot_seed_table.tsv", sep="\t")
    nodes = sorted({a for k in E for a in k}); ix = {n: i for i, n in enumerate(nodes)}
    i = np.array([ix[k[0]] for k in E]); j = np.array([ix[k[1]] for k in E])
    ev = np.array([v[0] for v in E.values()]); bv = np.array([v[1] for v in E.values()])
    sets = {"18K": ["O96346", "O01361", "O76992"], "16K": ["Q867R3", "Q868Z5"], "45W": ["P19617", "Q9BH49", "O76993"],
            "Tso31": ["Q08EV8"], "EG95": ["Q24797", "Q8MLX6"], "oncB": ["P22081"], "oncA": ["P22080"]}
    sub_of = {"18K": "OAF18", "16K": "OAF16", "45W": "OAF45W", "Tso31": "OAF31", "EG95": "OAF95", "oncB": "OAFhtB", "oncA": "OAFhtA"}
    rows = []
    for metric, vals in [("evalue", -np.log10(np.maximum(ev, 1e-300))), ("bits", bv)]:
        adj = mst_adj(len(nodes), i, j, vals)
        for setdef in ["literature_anchors", "all_labelled_seeds"]:
            S = {k: [ix[a] for a in (v if setdef == "literature_anchors" else
                                     seeds[seeds.seed_subfamily == sub_of[k]].accession) if a in ix] for k, v in sets.items()}
            for a in S:
                best, edge = path_min_from(adj, S[a])
                rest = []
                for b in S:
                    if a == b:
                        continue
                    m = max(best.get(t, -np.inf) for t in S[b])
                    rest.append(m)
                    rows.append(dict(graph="round0_whole_protein_seed_graph", metric=metric, set_definition=setdef,
                                     type_a=a, type_b=b, bottleneck=(10 ** -m if metric == "evalue" else m)))
                restset = [t for b in S if b != a for t in S[b]]
                m = max(best.get(t, -np.inf) for t in restset)
                rows.append(dict(graph="round0_whole_protein_seed_graph", metric=metric, set_definition=setdef,
                                 type_a=a, type_b="any_other_type", bottleneck=(10 ** -m if metric == "evalue" else m)))
                oafrest = [t for b in S if b not in (a, "oncA") for t in S[b]]
                if a != "oncA":
                    m = max(best.get(t, -np.inf) for t in oafrest)
                    rows.append(dict(graph="round0_whole_protein_seed_graph", metric=metric, set_definition=setdef,
                                     type_a=a, type_b="other_OAF_types", bottleneck=(10 ** -m if metric == "evalue" else m)))
    df = pd.DataFrame(rows)
    df["bottleneck"] = [f"{v:.2g}" if m == "evalue" else f"{v:.1f}" for v, m in zip(df.bottleneck, df.metric)]
    df.to_csv(RES / "seed_graph_bottlenecks.tsv", sep="\t", index=False)
    print(df[(df.metric == "evalue") & (df.set_definition == "literature_anchors") & (df.type_b.isin(["any_other_type", "other_OAF_types"]))].to_string())


def embed(D, seed=1):
    """2-D neighbour embedding of the normalised unit distance matrix (t-SNE, precomputed metric,
    perplexity 30, PCA-free random init, fixed seed; 1 thread).  A Fruchterman-Reingold layout was tried
    first and collapsed into one blob (1.1 M edges), so it was replaced (docs/r1_membership.md)."""
    from sklearn.manifold import TSNE
    return TSNE(n_components=2, metric="precomputed", perplexity=30, init="random", random_state=seed,
                n_jobs=1).fit_transform(D.astype(np.float64))


def main():
    seed_graph_bottlenecks()
    U = pd.read_csv(RES / "fn3_units.tsv", sep="\t")
    seqs = read_fasta(R1 / "units/fn3_units.faa")
    # representatives of identical sequences (named prototypes preferred)
    U["_named"] = U.named_prototype.notna()
    U = U.sort_values(["unit_md5", "_named", "unit_id"], ascending=[True, False, True])
    rep = U.drop_duplicates("unit_md5").set_index("unit_md5").unit_id
    U["rep_unit"] = U.unit_md5.map(rep)
    reps = list(rep.values)
    with open(W / "reps.faa", "w") as f:
        for r in reps:
            f.write(f">{r}\n{seqs[r]}\n")
    print("units:", len(U), "unique sequences:", len(reps))
    tbl = W / "ava_units.tbl"
    if not K22.cache_ok(tbl, [W / "reps.faa"]):
        sh(f"phmmer --cpu {CPU} -Z {Z} --domZ {Z} -T {REPORT_BITS} --domT {REPORT_BITS} --noali -o /dev/null "
           f"--tblout {tbl}.tmp {W}/reps.faa {W}/reps.faa && mv {tbl}.tmp {tbl}")
        K22.cache_mark(tbl, [W / "reps.faa"])
    ix = {r: k for k, r in enumerate(reps)}
    E = {}
    selfb = np.zeros(len(reps))
    for l in open(tbl):
        if l.startswith("#"):
            continue
        x = l.split()
        t, q, e, b = x[0], x[2], float(x[4]), float(x[5])
        a, c = ix[t], ix[q]
        if a == c:
            selfb[a] = b; continue
        key = (min(a, c), max(a, c))
        if key not in E or b > E[key][0]:
            E[key] = (b, e)
    keys = np.array(list(E.keys())); i, j = keys[:, 0], keys[:, 1]
    bits = np.array([v[0] for v in E.values()]); ev = np.array([v[1] for v in E.values()])
    n = len(reps)
    pd.DataFrame({"unit_a": [reps[a] for a in i], "unit_b": [reps[b] for b in j], "bits": bits, "evalue_fixedZ": ev}) \
        .to_csv(W / "unit_edges.tsv.gz", sep="\t", index=False, compression="gzip")
    print("edges:", len(bits))
    clus = pd.DataFrame(index=reps)
    # (a) MCL
    with open(W / "mcl_in.abc", "w") as f:
        for a, b, s in zip(i, j, bits):
            if s >= MCL_MIN_BITS:
                f.write(f"{reps[a]}\t{reps[b]}\t{s:.1f}\n")
    for I in INFLATIONS:
        out = W / f"mcl_I{I}.txt"
        if not K22.cache_ok(out, [W / "mcl_in.abc"]):
            sh(f"mcl {W}/mcl_in.abc --abc -I {I} -te {CPU} -o {out} 2> {W}/mcl_I{I}.log")
            K22.cache_mark(out, [W / "mcl_in.abc"])
        lab = {}
        for k, l in enumerate(open(out)):
            for u in l.split():
                lab[u] = k + 1
        nxt = len(lab) + 1
        col = []
        for r in reps:
            if r not in lab:
                lab[r] = 100000 + ix[r]  # singletons (no edge >= MCL_MIN_BITS)
            col.append(lab[r])
        clus[f"mcl_I{I}"] = col
    # (b) single linkage
    for th in SL_THRESH:
        m = bits >= th
        G = csr_matrix((np.ones(m.sum()), (i[m], j[m])), shape=(n, n))
        _, lab = connected_components(G, directed=False)
        clus[f"single_linkage_{th}bits"] = lab + 1
    # (c) average linkage on normalised distance
    S = np.zeros((n, n), dtype=np.float32)
    S[i, j] = bits; S[j, i] = bits
    sb = np.where(selfb > 0, selfb, np.maximum(S.max(1), 1))
    D = 1 - S / np.minimum.outer(sb, sb)
    np.fill_diagonal(D, 0); D = np.clip(D, 0, 1)
    Lk = linkage(squareform(D, checks=False), method="average")
    del S
    for c in AVG_CUTS:
        clus[f"average_linkage_d{c}"] = fcluster(Lk, t=c, criterion="distance")
    lay = W / "tsne_layout.npy"
    if not K22.cache_ok(lay, [tbl, W / "reps.faa"]):
        np.save(lay, embed(D, seed=1))
        K22.cache_mark(lay, [tbl, W / "reps.faa"])
    pos = np.load(lay)
    del D
    clus.index.name = "rep_unit"
    gran = list(clus.columns)
    # map to all units; renumber cluster ids by size within each granularity
    A = U[["unit_id", "rep_unit", "protein", "tag", "source", "species", "named_prototype", "named_type"]].join(clus, on="rep_unit")
    for g in gran:  # renumber by size, ties by smallest unit id (deterministic)
        st = A.groupby(g).unit_id.agg(["size", "min"]).reset_index().sort_values(["size", "min"], ascending=[False, True])
        ren = {old: k + 1 for k, old in enumerate(st[g])}
        A[g] = A[g].map(ren)
    A.sort_values("unit_id").to_csv(RES / "fn3_unit_clusters.tsv", sep="\t", index=False, na_rep="NA")
    # cluster summary for prototype-containing clusters + every cluster >= 5 units
    rows = []
    for g in gran:
        for cid, h in A.groupby(g):
            named = h[h.named_prototype.notna()]
            if len(h) < 5 and named.empty:
                continue
            r = dict(granularity=g, cluster_id=cid, n_units=len(h), n_unique_sequences=h.rep_unit.nunique(),
                     n_proteome_units=(h.source == "proteome").sum(), n_reference_units=(h.source != "proteome").sum())
            for t in TAGS:
                r[f"n_{t}"] = (h.tag == t).sum()
            r["n_taeniid_proteome_units"] = h.tag.isin(TAENIID).sum()
            r["n_nontaeniid_cestode_units"] = h.tag.isin(["hmic", "mcor"]).sum()
            r["n_noncestode_units"] = h.tag.isin(["sman", "smed", "mlig", "hsap", "sscr"]).sum()
            r["named_types"] = ";".join(sorted(set(named.named_type))) or "NA"
            r["named_prototypes"] = ";".join(sorted(set(named.named_prototype))) or "NA"
            rows.append(r)
    CS = pd.DataFrame(rows)
    CS.to_csv(RES / "fn3_cluster_summary.tsv", sep="\t", index=False, na_rep="NA")
    # 4. bottlenecks on the unit graph
    adj = mst_adj(n, i, j, bits)
    evd = {(a, b): e for a, b, e in zip(i, j, ev)}
    sets = {}
    for t in ALL_TYPES:
        sets[t] = sorted({ix[r] for r in A[A.named_type == t].rep_unit})
    sets["all_nontaeniid_cestode_units"] = sorted({ix[r] for r in A[A.tag.isin(["hmic", "mcor"])].rep_unit})
    sets["all_noncestode_units"] = sorted({ix[r] for r in A[A.tag.isin(["sman", "smed", "mlig", "hsap", "sscr"])].rep_unit})
    rows = []
    for a in ALL_TYPES:
        if not sets[a]:
            continue
        best, edge = path_min_from(adj, sets[a])
        targets = {b: sets[b] for b in sets if b != a}
        targets["other_OAF_types"] = sorted({x for b in OAF_TYPES if b != a for x in sets[b]})
        for b, tgt in targets.items():
            if not tgt or (a in ("generic_FN1", "generic_TTN") and b == "other_OAF_types"):
                continue
            k = max(tgt, key=lambda t: best.get(t, -np.inf))
            v = best.get(k, -np.inf)
            e = edge.get(k)
            if e is None or not np.isfinite(v):
                rows.append(dict(type_a=a, type_b=b, bottleneck_bits="NA", bottleneck_edge="NA", bottleneck_edge_evalue_fixedZ="NA",
                                 connected_for_thresholds="never (different components)", nearest_unit_in_b="NA"))
                continue
            u1, u2, _ = e
            rows.append(dict(type_a=a, type_b=b, bottleneck_bits=round(v, 1),
                             bottleneck_edge=f"{reps[u1]} -- {reps[u2]}",
                             bottleneck_edge_evalue_fixedZ=f"{evd.get((min(u1, u2), max(u1, u2)), np.nan):.2g}",
                             connected_for_thresholds=f"single-linkage threshold <= {v:.1f} bits",
                             nearest_unit_in_b=reps[k]))
    BT = pd.DataFrame(rows)
    BT.to_csv(RES / "fn3_type_bottlenecks.tsv", sep="\t", index=False, na_rep="NA")
    piv = BT.pivot(index="type_a", columns="type_b", values="bottleneck_bits")
    print(piv.to_string())
    # 5. layout (deterministic)
    L = pd.DataFrame({"rep_unit": reps, "x": pos[:, 0].round(4), "y": pos[:, 1].round(4)})
    A2 = A.merge(L, on="rep_unit")
    A2[["unit_id", "rep_unit", "tag", "species", "source", "named_prototype", "named_type", "mcl_I2.0", "x", "y"]] \
        .to_csv(RES / "figE_fn3_unit_clustering_data.tsv", sep="\t", index=False, na_rep="NA")
    print("layout written")


if __name__ == "__main__":
    main()
