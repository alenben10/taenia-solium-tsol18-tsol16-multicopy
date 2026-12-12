#!/usr/bin/env python3
"""Round 2 (S1-08, S1-19): the OAF family boundary on the unit graph as a sensitivity band.  The frozen rule is
NOT changed; nothing existing is rewritten.  Also a helper library for 51/52 (imported by path).

Graph = data/antigen_family/r1/cluster/unit_edges.tsv.gz (all-vs-all phmmer of the 4,846 distinct unit
sequences, weight = max of the two directed full-sequence bit scores; 23_unit_clustering.py).  Node attributes as
in 24_build_reference_classes.py: a node (distinct sequence) is NON-CESTODE if any catalogue unit with that
sequence comes from hsap/sscr/sman/smed/mlig, NON-TAENIID CESTODE if any comes from hmic/mcor; prototypes = the 16
nodes of the named OAF-type units.  Join level L_T(P) = max over paths from a prototype to a node of the target set
T of the weakest edge (single-linkage join level = minimax path), found exactly by bisection over the distinct
edge weights with connected components (scipy) on the edges >= v.  Component(L) = nodes joined to a prototype by
edges > L (strict, as in 24_*).

(a) reproduction of the referee's numbers (L_OAF 31.8 via the H. taeniaeformis bridge; 29.8 / 29.6 without it);
(b) leave-one-unit-out for every node whose removal can change a join level: (i) every endpoint of an edge
    >= 25 bits between the frozen 468-node / 756-unit OAF component and the rest, (ii) every node that separates
    the prototypes from the target set in the graph of edges >= L_T (exhaustive test of every node of that
    connected component; removal can only lower a join level, so a node that is not such a separator cannot change
    it - proof by construction); + the fixed-point variants (units the frozen rule does not call OAF are not
    allowed as bridges) + the referee's successive removal (6 steps);
(c) single / average (UPGMA) / complete linkage on the bit-score similarity (missing pair = 0 bits) and the MCL
    partitions of 23_* (I = 1.4 / 2.0 / 4.0).
Outputs: results/antigen_family/r2_boundary_leave_one_unit_out.tsv, r2_boundary_linkage.tsv;
         data/antigen_family/r2/boundary/{unit_calls_all.tsv, node_minimax.tsv, linkage_membership.tsv, 50.log}
Run (repository root, env adhesome):  nice -n 10 python3 -I workflow/10_antigen_family/50_r2_boundary_graph.py
"""
import sys; sys.dont_write_bytecode = True  # never write __pycache__ into the module directory
import importlib.util, math, sys, time
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import connected_components

ROOT = Path(__file__).resolve().parents[2]
RES = ROOT / "results/antigen_family"
R1 = ROOT / "data/antigen_family/r1"
OUT = ROOT / "data/antigen_family/r2/boundary"
SEED = 20261212
OAF_TYPES = ["18K", "16K", "45W_d1", "45W_d2", "Tso31_d1", "Tso31_d2", "EG95", "oncB"]
NONC = ["sman", "smed", "mlig", "hsap", "sscr"]
NTC = ["hmic", "mcor"]
TAENIID = ["tsol_wbps", "tsol_gb", "tsag", "tasi", "tmul", "htae", "emul", "egra"]
PROTEOMES = TAENIID + NTC + NONC
BAND_MIN = 20.0  # join levels are searched down to 20 bits ("< 20" otherwise)


def k22():
    spec = importlib.util.spec_from_file_location("r1c22", ROOT / "workflow/10_antigen_family/22_classify_units.py")
    K = importlib.util.module_from_spec(spec); spec.loader.exec_module(K)
    return K


# ------------------------------------------------------------------ graph
class Graph:
    def __init__(self, min_bits=None):
        A = pd.read_csv(RES / "fn3_unit_clusters.tsv", sep="\t")
        self.A = A
        self.reps = sorted(set(A.rep_unit))
        self.ix = {r: k for k, r in enumerate(self.reps)}
        self.n = len(self.reps)
        E = pd.read_csv(R1 / "cluster/unit_edges.tsv.gz", sep="\t")
        if min_bits is not None:
            E = E[E.bits >= min_bits]
        self.i = E.unit_a.map(self.ix).to_numpy(np.int32)
        self.j = E.unit_b.map(self.ix).to_numpy(np.int32)
        self.w = E.bits.to_numpy(np.float64)
        self.ev = E.evalue_fixedZ.to_numpy()
        tags = A.groupby("rep_unit").tag.agg(lambda s: set(s)).reindex(self.reps)
        self.tags = tags.values
        self.nonc = np.array([bool(t & set(NONC)) for t in self.tags])
        self.ntc = np.array([bool(t & set(NTC)) for t in self.tags])
        self.taen_or_ref = ~(self.nonc | self.ntc)
        self.proto = np.zeros(self.n, bool)
        for r in A[A.named_type.isin(OAF_TYPES)].rep_unit:
            self.proto[self.ix[r]] = True
        self.units_of = A.groupby("rep_unit").unit_id.agg(list).reindex(self.reps).values
        self.vals = np.unique(self.w)

    # -- connectivity on edges with weight >= v (or > v); ok = allowed intermediate nodes; tgt = endpoint-only nodes
    def emask(self, v, ok, tgt=None, strict=False):
        m = (self.w > v) if strict else (self.w >= v)
        oi, oj = ok[self.i], ok[self.j]
        if tgt is None:
            return m & oi & oj
        ti, tj = tgt[self.i], tgt[self.j]
        return m & ((oi & oj) | (oi & tj) | (ti & oj))

    def labels(self, m):
        G = csr_matrix((np.ones(int(m.sum()), np.int8), (self.i[m], self.j[m])), shape=(self.n, self.n))
        return connected_components(G, directed=False)[1]

    def connected(self, v, P, T, ok, endpoint_only=False):
        lab = self.labels(self.emask(v, ok, T if endpoint_only else None))
        pl = list(set(lab[P & ok]))
        tl = lab[T] if endpoint_only else lab[T & ok]
        return bool(np.isin(tl, pl).any()) if pl else False

    def join_level(self, P, T, ok, endpoint_only=False, vmax=None, vmin=BAND_MIN):
        """exact minimax (single-linkage join) level from P to T; NaN if below vmin."""
        if endpoint_only:
            ok = ok & ~T
        vals = self.vals[(self.vals >= vmin) & ((self.vals <= vmax) if vmax is not None else True)]
        if not len(vals) or not self.connected(vals[0], P, T, ok, endpoint_only):
            return np.nan
        lo, hi = 0, len(vals) - 1  # connected at vals[lo]; find largest index connected
        if self.connected(vals[hi], P, T, ok, endpoint_only):
            return float(vals[hi])
        while hi - lo > 1:
            mid = (lo + hi) // 2
            if self.connected(vals[mid], P, T, ok, endpoint_only):
                lo = mid
            else:
                hi = mid
        return float(vals[lo])

    def component(self, L, P, ok, tgt=None):
        """nodes joined to a prototype by edges > L"""
        lab = self.labels(self.emask(L, ok, tgt, strict=True))
        pl = set(lab[P & ok])
        return np.isin(lab, list(pl)) & ok

    def join_detail(self, L, P, T, ok, endpoint_only=False):
        """edge by which the prototype component (edges > L) is joined at level L towards T: BFS over components of
        the > L graph connected by edges of weight exactly L.  Returns (unit_in, unit_out, target_node, n_steps)."""
        if not np.isfinite(L):
            return None
        if endpoint_only:
            ok = ok & ~T
        tgt = T if endpoint_only else None
        lab = self.labels(self.emask(L, ok, tgt, strict=True))
        allowed = ok | (T if endpoint_only else False)
        mL = (self.w == L) & allowed[self.i] & allowed[self.j]
        if endpoint_only:
            mL &= ~(T[self.i] & T[self.j])
        ei, ej = self.i[mL], self.j[mL]
        start = set(lab[P & ok])
        tlab = {}
        for t in np.where(T & allowed)[0]:
            tlab.setdefault(lab[t], []).append(t)
        par, frontier = {c: None for c in start}, list(start)
        while frontier:
            nxt = []
            for c in frontier:
                if c in tlab and c not in start:
                    # walk back to the first edge leaving the prototype component
                    path, cc = [], c
                    while par[cc] is not None:
                        path.append(par[cc]); cc = lab[par[cc][0]]
                    a, b = path[-1]
                    bl = path[0][1]
                    tnode = bl if T[bl] else sorted(tlab[c])[0]
                    return a, b, tnode, len(path)
                sel = (lab[ei] == c)
                for a, b in list(zip(ei[sel], ej[sel])) + list(zip(ej[lab[ej] == c], ei[lab[ej] == c])):
                    cb = lab[b]
                    if cb not in par:
                        par[cb] = (a, b); nxt.append(cb)
            frontier = nxt
        return None


def node_kind(G, k):
    return "non_cestode" if G.nonc[k] else "nontaeniid_cestode" if G.ntc[k] else "taeniid_or_reference"


# ------------------------------------------------------------------ frozen unit calls for every catalogue unit
def unit_calls_all(K=None):
    """frozen-rule call of every catalogue unit: proteome units = production classifier tables
    (r1/classify/<tag>.units.tsv, same-species exclusion); reference-sequence units of the OAF/oncA reference
    classes = the same decision logic on the cached phmmer table of 34b (r1_recall/frozen/family_units_vs_ref.tbl,
    production exclusions), as 34b's 'unit_class_full_reference'; other reference-sequence units: not classified."""
    p = OUT / "unit_calls_all.tsv"
    K = K or k22()
    R = K.rule()
    cat = pd.read_csv(RES / "fn3_units.tsv", sep="\t")
    rows = []
    for t in PROTEOMES:
        U = pd.read_csv(R1 / f"classify/{t}.units.tsv", sep="\t")
        U = U[["unit_id", "unit_class", "top_class", "class_OAF_bits", "class_oncA_like_bits", "class_generic_FnIII_bits",
               "margin", "best_OAF_ref", "best_generic_FnIII_ref"]].assign(call_source="production_classifier")
        rows.append(U)
    lab = K.load_reference()
    fam = lab[lab.ref_class.isin(["OAF", "oncA_like"])]
    hits = K.phmmer_units(None, None, ROOT / "data/antigen_family/r1_recall/frozen/family_units_vs_ref.tbl", "0", R)
    Uh = pd.DataFrame({"unit_id": fam.ref_unit.values, "unit_md5": fam.ref_seq_md5.values})
    B, H = K.class_scores(hits, Uh, lab, True, dict(zip(fam.ref_unit, fam.ref_species)))
    cls, top, best, marg, _ = K.call_units(B, R)
    Gs, _ = K.group_scores(B)
    F = pd.DataFrame({"unit_id": Uh.unit_id.values, "unit_class": cls.values, "top_class": top.values,
                      "class_OAF_bits": Gs["OAF"].values, "class_oncA_like_bits": Gs["oncA_like"].values,
                      "class_generic_FnIII_bits": Gs["generic_FnIII"].values, "margin": marg.round(1).values,
                      "best_OAF_ref": H["OAF"].astype(object).fillna("NA").values,
                      "best_generic_FnIII_ref": H["generic_FnIII"].astype(object).fillna("NA").values,
                      "call_source": "frozen_reference_unit_call_34b_table"})
    F = F[F.unit_id.str.startswith("ref_")]
    C_ = pd.concat(rows + [F], ignore_index=True)
    C_ = cat[["unit_id", "tag", "species", "protein", "protein_len", "unit_start", "unit_end", "unit_len", "hmm_coverage",
              "detected_by", "named_type", "unit_md5"]].merge(C_, on="unit_id", how="left")
    C_["call_source"] = C_.call_source.fillna("not_classified_reference_sequence")
    C_["unit_class"] = C_.unit_class.fillna("NA")
    OUT.mkdir(parents=True, exist_ok=True)
    C_.to_csv(p, sep="\t", index=False, na_rep="NA")
    return C_


def rep_annotation(G, calls):
    """per node: units, tags, frozen calls, integrity (protein length, truncated, fragment)."""
    rep_of = dict(zip(G.A.unit_id, G.A.rep_unit))
    c = calls.assign(rep_unit=calls.unit_id.map(rep_of))
    out = {}
    for r, g in c.groupby("rep_unit"):
        out[r] = dict(
            n_units=len(g), unit_tags=";".join(sorted(set(g.tag))),
            frozen_calls=";".join(f"{u}:{k}" for u, k in zip(g.unit_id, g.unit_class)),
            called_OAF_any=bool((g.unit_class == "OAF").any()),
            frozen_call_summary="/".join(sorted(set(g.unit_class))),
            best_OAF_bits=";".join(f"{x:.1f}" for x in g.class_OAF_bits.dropna()) or "NA",
            margin=";".join(f"{x:.1f}" for x in g.margin.dropna()) or "NA",
            protein_len=";".join(str(int(x)) for x in g.protein_len),
            hmm_coverage=";".join(f"{x:.2f}" for x in g.hmm_coverage),
            unit_truncated=bool((g.hmm_coverage < 0.7).any()),
            fragment_protein_lt100=bool((g.protein_len < 100).any()),
            possible_merged_model_gt480=bool((g.protein_len > 480).any()),
            detected_by=";".join(sorted(set(g.detected_by))))
    return out


def minimax_from(G, P, ok):
    """minimax (bottleneck) score from the prototypes to every node (maximum spanning forest, as 23_/24_)."""
    m = (ok[G.i] & ok[G.j])
    # local re-implementation of 23_*.mst_adj / path_min_from (importing 23_* would import its module-level paths only)
    from scipy.sparse import coo_matrix
    from scipy.sparse.csgraph import minimum_spanning_tree
    import collections
    w = (G.w.max() + 1.0) - G.w[m]
    T = minimum_spanning_tree(coo_matrix((w, (G.i[m], G.j[m])), shape=(G.n, G.n)).tocsr()).tocoo()
    adj = collections.defaultdict(list)
    for a, b, v in zip(T.row, T.col, T.data):
        bb = G.w.max() + 1.0 - v
        adj[a].append((b, bb)); adj[b].append((a, bb))
    best = {s: np.inf for s in np.where(P & ok)[0]}
    st = list(best)
    while st:
        u = st.pop()
        for v, x in adj[u]:
            if v not in best:
                best[v] = min(best[u], x); st.append(v)
    out = np.full(G.n, np.nan)
    for k, v in best.items():
        out[k] = v
    return out


# ------------------------------------------------------------------ analyses
def levels_row(G, ok, P=None, endpoint_only=False, vmax_nonc=None, vmax_ntc=None):
    P = G.proto if P is None else P
    r = {}
    for nm, T, vm in (("noncestode", G.nonc, vmax_nonc), ("nontaeniid_cestode", G.ntc, vmax_ntc)):
        L = G.join_level(P, T, ok, endpoint_only, vmax=vm)
        d = G.join_detail(L, P, T, ok, endpoint_only) if np.isfinite(L) else None
        r[f"L_{nm}_bits"] = L
        r[f"join_edge_{nm}"] = f"{G.reps[d[0]]} -- {G.reps[d[1]]}" if d else "NA"
        r[f"first_{nm}_unit"] = G.reps[d[2]] if d else "NA"
        r[f"join_path_L_edges_{nm}"] = d[3] if d else np.nan
    r["first_outside_kind"] = first_kind(r["L_noncestode_bits"], r["L_nontaeniid_cestode_bits"])
    st, comp = comp_stats(G, r["L_noncestode_bits"], P, ok)
    r.update(st)
    return r, comp


def first_kind(a, b):
    if not (np.isfinite(a) or np.isfinite(b)):
        return "NA"
    if a == b:
        return "tie_same_level"
    return "non_cestode" if np.nan_to_num(a, nan=-1) > np.nan_to_num(b, nan=-1) else "nontaeniid_cestode"


def comp_stats(G, L, P, ok, tgt=None):
    """the would-be reference component (nodes joined to a prototype by edges > L) and its composition"""
    L = L if np.isfinite(L) else BAND_MIN
    comp = G.component(L, P, ok, tgt)
    ks = np.where(comp)[0]
    us = [u for k in ks for u in G.units_of[k]]
    return dict(floor_ceil_L_noncestode=math.ceil(round(L, 1)), component_nodes=int(comp.sum()), component_units=len(us),
                component_taeniid_or_reference_units=sum(1 for u in us if u.split("|")[0] not in NTC + NONC),
                component_nontaeniid_cestode_units=sum(1 for u in us if u.split("|")[0] in NTC),
                component_noncestode_units=sum(1 for u in us if u.split("|")[0] in NONC)), comp


def task_a_b(G, calls, log):
    ann = rep_annotation(G, calls)
    ok = np.ones(G.n, bool)
    base, comp0 = levels_row(G, ok)
    log(f"baseline: {base}")
    frozen_ref = pd.read_csv(R1 / "reference/catalogue_unit_classes.tsv", sep="\t")
    froz_nodes = set(G.A[G.A.unit_id.isin(frozen_ref[frozen_ref.ref_class == "OAF"].unit_id)].rep_unit)
    assert froz_nodes == {G.reps[k] for k in np.where(comp0)[0]}, "baseline component != frozen OAF reference class"
    log(f"baseline component = frozen OAF reference class: {len(froz_nodes)} nodes, {base['component_units']} units")
    rows = []

    def add(analysis, removed, r, note=""):
        rr = dict(analysis=analysis, removed_units=";".join(removed) if removed else "none", n_removed_nodes=len(removed))
        if len(removed) == 1:
            a = ann.get(removed[0], {})
            k = G.ix[removed[0]]
            rr.update(removed_node_kind=node_kind(G, k), removed_in_frozen_OAF_component=removed[0] in froz_nodes,
                      removed_is_prototype=bool(G.proto[k]), removed_unit_tags=a.get("unit_tags", "NA"),
                      removed_frozen_call=a.get("frozen_call_summary", "NA"), removed_frozen_calls_detail=a.get("frozen_calls", "NA"),
                      removed_best_OAF_bits=a.get("best_OAF_bits", "NA"), removed_margin=a.get("margin", "NA"),
                      removed_protein_len=a.get("protein_len", "NA"), removed_hmm_coverage=a.get("hmm_coverage", "NA"),
                      removed_unit_truncated=a.get("unit_truncated", "NA"), removed_fragment_lt100aa=a.get("fragment_protein_lt100", "NA"),
                      removed_detected_by=a.get("detected_by", "NA"))
        rr.update(r)
        rr["changes_L_noncestode"] = bool(r["L_noncestode_bits"] != base["L_noncestode_bits"])
        rr["changes_L_nontaeniid_cestode"] = bool(r["L_nontaeniid_cestode_bits"] != base["L_nontaeniid_cestode_bits"])
        rr["note"] = note
        rows.append(rr)

    add("baseline_all_units", [], base, "frozen graph; reproduces L_OAF of fn3_group_discreteness.tsv")
    # ---- (b) candidates
    inside = comp0
    m = (G.w >= 25) & (inside[G.i] != inside[G.j])
    boundary = set(G.i[m]) | set(G.j[m])
    log(f"boundary endpoints (edges >= 25 bits across the frozen component): {len(boundary)} nodes ({int(m.sum())} edges)")
    seps = {}
    for nm, T, L in (("noncestode", G.nonc, base["L_noncestode_bits"]), ("nontaeniid_cestode", G.ntc, base["L_nontaeniid_cestode_bits"])):
        lab = G.labels(G.emask(L, ok))
        H = np.isin(lab, list(set(lab[G.proto])))
        cand = np.where(H)[0]
        log(f"separator test for {nm}: {len(cand)} nodes in the prototype component of the >= {L} graph")
        for k in cand:
            ok2 = ok.copy(); ok2[k] = False
            if not G.connected(L, G.proto, T, ok2):
                seps.setdefault(k, []).append(nm)
    log(f"separators: {[(G.reps[k], v) for k, v in seps.items()]}")
    cands = sorted(boundary | set(seps), key=lambda k: G.reps[k])
    t0 = time.time()
    for k in cands:
        ok2 = ok.copy(); ok2[k] = False
        if k in seps:
            r, _ = levels_row(G, ok2, vmax_nonc=base["L_noncestode_bits"], vmax_ntc=base["L_nontaeniid_cestode_bits"])
        else:  # not a separator: removal cannot change either join level (proved by the separator test)
            r = dict(base)
            r.update(comp_stats(G, base["L_noncestode_bits"], G.proto, ok2)[0])
        add("leave_one_unit_out", [G.reps[k]], r,
            ("separator for " + "+".join(seps[k])) if k in seps else "boundary endpoint (edge >= 25 bits across the component); not a separator: join levels unchanged")
    log(f"leave-one-out: {len(cands)} nodes in {time.time() - t0:.0f} s")
    # ---- successive removal (referee's 6 steps): remove the cestode-side unit of the non-cestode join edge
    removed = []
    for step in range(6):
        ok2 = ok.copy()
        for x in removed:
            ok2[G.ix[x]] = False
        r, _ = levels_row(G, ok2)
        add(f"successive_removal_step{step}", list(removed), r,
            "referee procedure (08_bottleneck_sensitivity.py): at each step the cestode-side unit of the non-cestode join edge is removed")
        if step == 5:
            break
        a, b = [G.ix[x] for x in r["join_edge_noncestode"].split(" -- ")]
        c = [x for x in (a, b) if not G.nonc[x]]
        if not c:
            break
        removed.append(G.reps[c[0]])
    # ---- fixed-point variants
    called = np.array([ann.get(r_, {}).get("called_OAF_any", False) for r_ in G.reps])
    # V1 literal: nodes of the frozen component that the frozen rule does not call OAF are not bridges
    bad = inside & ~called & ~G.proto
    ok2 = ok & ~bad
    r, comp = levels_row(G, ok2)
    add("fixed_point_V1_remove_component_units_not_called_OAF", [G.reps[k] for k in np.where(bad)[0]], r,
        f"{int(bad.sum())} nodes of the frozen component with no unit called OAF by the frozen rule removed once")
    # V1 iterated: repeat while the new component contains nodes not called OAF
    it, okI = 0, ok2.copy()
    while True:
        it += 1
        r, comp = levels_row(G, okI)
        new_bad = comp & ~called & ~G.proto & ~G.nonc & ~G.ntc  # targets (non-taeniid units) stay as path endpoints
        if not new_bad.any() or it > 50:
            break
        okI &= ~new_bad
    add("fixed_point_V1_iterated", [G.reps[k] for k in np.where(~okI)[0]], r,
        f"V1 repeated until every taeniid/reference node of the component is called OAF ({it} rounds; {int((~okI).sum())} nodes removed; "
        "non-taeniid nodes are never removed: they are the join targets)")
    # V2 strict: only nodes called OAF (and prototypes) may be intermediate; targets are endpoints only
    okS = called | G.proto
    r = {}
    for nm, T in (("noncestode", G.nonc), ("nontaeniid_cestode", G.ntc)):
        L = G.join_level(G.proto, T, okS, endpoint_only=True)
        d = G.join_detail(L, G.proto, T, okS, endpoint_only=True) if np.isfinite(L) else None
        r[f"L_{nm}_bits"] = L
        r[f"join_edge_{nm}"] = f"{G.reps[d[0]]} -- {G.reps[d[1]]}" if d else "NA"
        r[f"first_{nm}_unit"] = G.reps[d[2]] if d else "NA"
        r[f"join_path_L_edges_{nm}"] = d[3] if d else np.nan
    r["first_outside_kind"] = first_kind(r["L_noncestode_bits"], r["L_nontaeniid_cestode_bits"])
    r.update(comp_stats(G, r["L_noncestode_bits"], G.proto, okS & ~G.nonc & ~G.ntc)[0])
    add("fixed_point_V2_only_OAF_called_units_as_bridges", [], r,
        f"intermediate nodes restricted to the {int(okS.sum())} nodes with >= 1 unit called OAF by the frozen rule (+ prototypes); "
        "non-cestode / non-taeniid cestode nodes are path endpoints only")
    T = pd.DataFrame(rows)
    for c in ["L_noncestode_bits", "L_nontaeniid_cestode_bits"]:
        T[c] = T[c].round(1)
    return T, base, comp0, ann, seps


def linkage_analysis(G, comp0, log):
    """average / complete linkage on S (bits; missing pair = 0), single linkage, MCL partitions."""
    from scipy.cluster.hierarchy import linkage
    from scipy.spatial.distance import squareform
    A = G.A
    units_by_node = G.units_of
    frozen_units = set(u for k in np.where(comp0)[0] for u in units_by_node[k])
    tag_of = dict(zip(A.unit_id, A.tag))
    rows, memb = [], []

    def comp_desc(nodes):
        us = [u for k in nodes for u in units_by_node[k]]
        tg = pd.Series([tag_of[u] for u in us]).value_counts()
        return us, ";".join(f"{t}:{n}" for t, n in tg.items())

    def summarise(method, level_desc, groups, first_nonc, first_ntc, note, cluster_set="outgroup_free_prototype_clusters",
                  all_joined=np.nan):
        """groups: list of node arrays (clusters with >= 1 prototype; outgroup-free unless cluster_set says otherwise)"""
        method_key = method if cluster_set == "outgroup_free_prototype_clusters" else method + ":all_prototype_clusters"
        allu = set(u for g in groups for k in g for u in units_by_node[k])
        big = max(groups, key=len) if groups else []
        bu, bcomp = comp_desc(big)
        enter, leave = sorted(allu - frozen_units), sorted(frozen_units - allu)
        n_proto_in = [int(G.proto[g].sum()) for g in groups]
        rows.append(dict(method=method, cluster_set=cluster_set, level_or_partition=level_desc, first_noncestode_join_bits=first_nonc,
                         first_nontaeniid_cestode_join_bits=first_ntc, all_16_prototypes_in_one_cluster_at_bits=all_joined,
                         n_clusters_with_prototype=len(groups),
                         prototypes_per_cluster=";".join(map(str, sorted(n_proto_in, reverse=True))),
                         largest_cluster_nodes=len(big), largest_cluster_units=len(bu), largest_cluster_composition=bcomp,
                         largest_cluster_n_prototypes=int(G.proto[list(big)].sum()) if len(big) else 0,
                         union_units=len(allu), n_frozen_756_in_union=len(allu & frozen_units),
                         n_entering_vs_frozen=len(enter), n_leaving_vs_frozen=len(leave),
                         entering_by_tag=";".join(f"{t}:{n}" for t, n in pd.Series([tag_of[u] for u in enter], dtype=object).value_counts().items()) or "none",
                         leaving_by_tag=";".join(f"{t}:{n}" for t, n in pd.Series([tag_of[u] for u in leave], dtype=object).value_counts().items()) or "none",
                         union_nontaeniid_cestode_units=sum(1 for u in allu if tag_of[u] in NTC),
                         union_noncestode_units=sum(1 for u in allu if tag_of[u] in NONC),
                         union_noncestode_unit_ids=";".join(sorted(u for u in allu if tag_of[u] in NONC)) or "none", note=note))
        for u in enter:
            memb.append(dict(method=method_key, unit_id=u, tag=tag_of[u], status="entering_vs_frozen"))
        for u in leave:
            memb.append(dict(method=method_key, unit_id=u, tag=tag_of[u], status="leaving_vs_frozen"))

    # single linkage (frozen definition) and fixed thresholds
    ok = np.ones(G.n, bool)
    Lnc = G.join_level(G.proto, G.nonc, ok); Ltc = G.join_level(G.proto, G.ntc, ok)
    nt = G.nonc | G.ntc
    Lnt = G.join_level(G.proto, nt, ok)
    # all prototypes in one component: highest threshold at which they are connected
    lo_all = None
    for v in sorted(G.vals[G.vals >= 30], reverse=True):
        lab = G.labels(G.emask(v, ok))
        if len(set(lab[G.proto])) == 1:
            lo_all = v; break
    summarise("single_linkage", f"component at > {Lnc} bits (frozen reference class)", [np.where(comp0)[0]], Lnc, Ltc,
              all_joined=lo_all, note=
              f"all 16 prototype nodes in one single-linkage component for thresholds <= {lo_all} bits; first non-taeniid "
              f"node (any kind) joins at {Lnt} bits: the prototype component is free of non-taeniid units for thresholds in "
              f"({Lnt}, {lo_all}] bits")
    for th in (30, 32, 35, 40, 50, 55):
        lab = G.labels(G.emask(th, ok))
        pl = set(lab[G.proto])
        groups = [np.where(lab == c)[0] for c in pl]
        clean = [g for g in groups if not G.nonc[g].any()]
        nt_ = f"{len(pl)} component(s) contain prototypes; {len(groups) - len(clean)} of them contain a non-cestode unit"
        summarise(f"single_linkage_threshold_{th}", f">= {th} bits", clean, Lnc, Ltc, nt_, all_joined=lo_all)
        summarise(f"single_linkage_threshold_{th}", f">= {th} bits", groups, Lnc, Ltc, nt_, "all_prototype_clusters", lo_all)
    # average / complete linkage
    n = G.n
    S = np.zeros((n, n), dtype=np.float64)
    S[G.i, G.j] = G.w; S[G.j, G.i] = G.w
    Cst = float(G.w.max()) + 1.0
    D = Cst - S
    np.fill_diagonal(D, 0.0)
    del S
    cond = squareform(D, checks=False); del D
    for method in ("average", "complete"):
        t0 = time.time()
        Z = linkage(cond, method=method)
        log(f"{method} linkage: {time.time() - t0:.0f} s")
        N2 = 2 * n - 1
        fp = np.zeros(N2, bool); fn = np.zeros(N2, bool); ft = np.zeros(N2, bool)
        fp[:n], fn[:n], ft[:n] = G.proto, G.nonc, G.ntc
        parent = np.full(N2, -1)
        first_nc = first_tc = np.nan
        ch = {}
        for k, (a, b, d, _) in enumerate(Z):
            a, b, c = int(a), int(b), n + k
            lev = round(Cst - d, 2)
            if np.isnan(first_nc) and ((fp[a] and fn[b]) or (fp[b] and fn[a])):
                first_nc = lev
            if np.isnan(first_tc) and ((fp[a] and ft[b]) or (fp[b] and ft[a])):
                first_tc = lev
            fp[c], fn[c], ft[c] = fp[a] | fp[b], fn[a] | fn[b], ft[a] | ft[b]
            parent[a] = parent[b] = c; ch[c] = (a, b)
        heights = {n + k: Cst - Z[k, 2] for k in range(len(Z))}
        allj = np.nan
        cntp = np.zeros(N2, int); cntp[:n] = G.proto
        for k, (a, b, d, _) in enumerate(Z):
            cntp[n + k] = cntp[int(a)] + cntp[int(b)]
            if cntp[n + k] == int(G.proto.sum()):
                allj = round(Cst - d, 2); break
        tops = set()
        for p in np.where(G.proto)[0]:
            x = p
            while parent[x] >= 0 and not fn[parent[x]]:
                x = parent[x]
            tops.add(x)
        groups = []
        for x in sorted(tops):
            st, leaves = [x], []
            while st:
                y = st.pop()
                if y < n:
                    leaves.append(y)
                else:
                    st += list(ch[y])
            groups.append(np.array(leaves))
        tl = sorted(tops)
        order = sorted(range(len(tl)), key=lambda q: -len(groups[q]))
        lvls = ";".join((f"{heights[tl[q]]:.1f}" if tl[q] >= n else "singleton") + f"(n={len(groups[q])})" for q in order)
        summarise(f"{method}_linkage", "maximal clusters with >= 1 prototype and no non-cestode unit "
                  f"(merge levels of these clusters, bits: {lvls})", groups, first_nc, first_tc, all_joined=allj, note=
                  f"similarity = phmmer bits (max of both directions), missing pair = 0 bits; {method} linkage on "
                  f"{n} distinct unit sequences (unweighted by copy number)")
    # MCL and the UPGMA partitions of 23_* (normalised distance d = 1 - S_ab / min(S_aa, S_bb))
    parts = [(f"mcl_I{I}", f"mcl_I{I}", f"MCL inflation {I} (edges >= 15 bits; 23_unit_clustering.py partition)") for I in ("1.4", "2.0", "4.0")] + \
            [(f"average_linkage_normalised_d{c}", f"average_linkage_d{c}", f"UPGMA on d = 1 - S_ab/min(S_aa,S_bb) cut at d = {c} (23_unit_clustering.py partition)")
             for c in ("0.5", "0.6", "0.7", "0.8", "0.9", "0.95")]
    for meth, col, desc in parts:
        pc = sorted(set(A[A.named_type.isin(OAF_TYPES)][col]))
        groups_all, clean = [], []
        for c in pc:
            nodes = np.array(sorted({G.ix[r] for r in A[A[col] == c].rep_unit}))
            groups_all.append(nodes)
            if not G.nonc[nodes].any():
                clean.append(nodes)
        nn = [int(sum(sum(1 for u in units_by_node[k] if tag_of[u] in NONC) for k in g)) for g in groups_all]
        nt_ = [int(sum(sum(1 for u in units_by_node[k] if tag_of[u] in NTC) for k in g)) for g in groups_all]
        note = f"{len(pc)} cluster(s) contain prototypes; non-cestode units per prototype cluster: {nn}; non-taeniid cestode units: {nt_}"
        summarise(meth, desc, clean, np.nan, np.nan, note)
        summarise(meth, desc, groups_all, np.nan, np.nan, note, "all_prototype_clusters")
    return pd.DataFrame(rows), pd.DataFrame(memb)


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    logf = open(OUT / "50.log", "w")

    def log(s):
        print(s, flush=True); logf.write(str(s) + "\n"); logf.flush()
    t0 = time.time()
    K = k22()
    calls = unit_calls_all(K)
    log(f"unit calls: {calls.call_source.value_counts().to_dict()}")
    G = Graph(min_bits=BAND_MIN)  # join levels / leave-one-out: edges >= 20 bits suffice (levels searched >= 20)
    log(f"graph (edges >= {BAND_MIN} bits): {G.n} nodes, {len(G.w)} edges; prototypes {int(G.proto.sum())}; "
        f"non-cestode nodes {int(G.nonc.sum())}; non-taeniid cestode nodes {int(G.ntc.sum())}")
    T, base, comp0, ann, seps = task_a_b(G, calls, log)
    # (a) referee reproduction checks
    br = "htae|TTAC_0001142401|TTAC_0001142401-mRNA-1/3-93"
    r = T[(T.analysis == "leave_one_unit_out") & (T.removed_units == br)]
    log(f"(a) without {br}: {r[['L_noncestode_bits', 'join_edge_noncestode', 'L_nontaeniid_cestode_bits', 'join_edge_nontaeniid_cestode']].to_dict('records')}")
    T.to_csv(RES / "r2_boundary_leave_one_unit_out.tsv", sep="\t", index=False, na_rep="NA")
    # minimax from the prototypes for every node (used by 51 for the M. corti table)
    mm = minimax_from(G, G.proto, np.ones(G.n, bool))
    mm_wo = minimax_from(G, G.proto, np.array([r_ != br for r_ in G.reps]))
    pd.DataFrame({"rep_unit": G.reps, "minimax_from_prototypes_bits": np.round(mm, 1),
                  "minimax_without_htae_bridge_bits": np.round(mm_wo, 1), "kind": [node_kind(G, k) for k in range(G.n)],
                  "in_frozen_OAF_component": comp0}).to_csv(OUT / "node_minimax.tsv", sep="\t", index=False, na_rep="NA")
    del G
    GF = Graph()  # all edges (average / complete linkage need every pair; missing pair = 0 bits)
    log(f"full graph: {GF.n} nodes, {len(GF.w)} edges")
    L, M = linkage_analysis(GF, comp0, log)
    L.to_csv(RES / "r2_boundary_linkage.tsv", sep="\t", index=False, na_rep="NA")
    M.to_csv(OUT / "linkage_membership.tsv", sep="\t", index=False)
    log(L[["method", "cluster_set", "first_noncestode_join_bits", "first_nontaeniid_cestode_join_bits", "n_clusters_with_prototype",
           "largest_cluster_units", "n_frozen_756_in_union", "n_entering_vs_frozen", "n_leaving_vs_frozen"]].to_string())
    log(f"total runtime {time.time() - t0:.0f} s")


if __name__ == "__main__":
    main()
