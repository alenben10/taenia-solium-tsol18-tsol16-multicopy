#!/usr/bin/env python3
"""Round 2 (S1-09): specificity estimates of the OAF rule that are NOT true by construction.

The frozen "0 of 2,194 generic FnIII units called OAF" is circular (those non-cestode units define the floor).
Here every negative set is HELD OUT of the floor derivation (i, ii) or was never used by the module (iii); (iv) is
an observation under the frozen rule.  Result per set: n OAF calls / n units with a one-sided 95 % Clopper-Pearson
upper bound (and 3/n for 0/n).  The frozen rule and every existing file are unchanged.

Scores: the production phmmer tables of every proteome unit against ALL reference units
(data/antigen_family/r1/classify/<tag>.work/units_vs_ref.tbl; fixed Z, bit scores; written by 22_classify_units.py).
A rebuilt reference is a re-labelling of those same reference units (+ removal of the held-out ones), so the
held-out units' scores against it are read from these tables exactly - no edge-derived approximation and no new
search is needed.  Exclusions as in production (self, identical sequence, same species) + every held-out reference
unit.  Decision = 22_classify_units.call_units (imported, unchanged) with min_bits_OAF = ceil(L_OAF re-derived),
margin 10, oncA floors 54/40 and generic floor 25 unchanged.  Check: with the frozen reference and floor the
re-implementation reproduces every production unit call of the 7 non-taeniid proteomes (stops otherwise).
Re-derivation (as 24_build_reference_classes.py): graph = r1/cluster/unit_edges.tsv.gz without the held-out nodes;
L_OAF = single-linkage join level of the 16 prototype nodes to the nearest remaining non-cestode node (exact
bisection, 50_r2_boundary_graph.Graph); OAF class = nodes joined to a prototype by edges > L_OAF; every other node
keeps its frozen class (oncA_like or generic_FnIII).

(i)   leave-one-non-cestode-species-out (hsap, sscr, sman, smed, mlig): all nodes whose units all come from species
      X are removed; units of X classified.
(ii)  random half hold-out, 200 seeded splits (split 0 = numpy default_rng(20261212), split k = default_rng(20261212 + k)):
      half of the non-cestode nodes and half of the generic hmic/mcor nodes held out; their units classified.
      Splits overlap and are NOT independent.
(iii) five outgroup gene sets never used in module 10 (53_r2_outgroup_classify.py outputs): frozen rule, frozen floor.
(iv)  cestode FnIII units outside Taeniidae under the FROZEN rule and reference (calls outside Taeniidae, not provably
      false): H. microstoma, M. corti (catalogue proteomes; their units were allowed inside the reference component,
      so this count is an observation, not by construction), H. diminuta (2 annotations), H. nana (31c proteome
      tables; never in the graph), and genome-locus candidate units of hmic, mcor, S. solidus, D. caninum (contaminant
      contigs excluded), H. diminuta, H. nana, M. expansa.
Outputs: results/antigen_family/r2_heldout_specificity.tsv, r2_heldout_specificity_units.tsv;
         data/antigen_family/r2/specificity/{random_half_splits.tsv, loso_runs.tsv, 52.log}
Run (repository root, env adhesome; after 53):  nice -n 10 python3 -I workflow/10_antigen_family/52_r2_heldout_specificity.py
"""
import sys; sys.dont_write_bytecode = True  # never write __pycache__ into the module directory
import importlib.util, math, time
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import beta

ROOT = Path(__file__).resolve().parents[2]
RES = ROOT / "results/antigen_family"
R1 = ROOT / "data/antigen_family/r1"
PH = ROOT / "data/antigen_family/genome_search_r1/phase2b/classified"
OG = ROOT / "data/antigen_family/r2/outgroups"
OUT = ROOT / "data/antigen_family/r2/specificity"
SEED = 20261212
N_SPLITS = 200


def load_mod(name, file):
    spec = importlib.util.spec_from_file_location(name, ROOT / "workflow/10_antigen_family" / file)
    m = importlib.util.module_from_spec(spec); spec.loader.exec_module(m)
    return m


K = load_mod("r1c22", "22_classify_units.py")
B50 = load_mod("r2b50", "50_r2_boundary_graph.py")
NONC, NTC = B50.NONC, B50.NTC


def cp_upper(k, n, conf=0.95):
    if n == 0:
        return np.nan
    return 1.0 if k >= n else float(beta.ppf(conf, k + 1, n - k))


class Scorer:
    """node-level score table of the held-out-candidate units (7 non-taeniid proteomes) vs the reference nodes."""

    def __init__(self, G, R):
        self.G, self.R = G, R
        lab = K.load_reference()
        cat = pd.read_csv(RES / "fn3_units.tsv", sep="\t", usecols=["unit_id", "unit_md5"])
        rep = pd.read_csv(RES / "fn3_unit_clusters.tsv", sep="\t", usecols=["unit_id", "rep_unit"])
        node_of_unit = dict(zip(rep.unit_id, rep.rep_unit.map(G.ix)))
        self.node_of_md5 = dict(zip(cat.unit_md5, cat.unit_id.map(node_of_unit)))
        lab["node"] = lab.ref_unit.map(node_of_unit)
        assert lab.node.notna().all()
        g = lab.groupby("node").ref_subclass.agg(lambda s: set(s))
        assert (g.map(len) == 1).all(), "reference subclass not constant within a node"
        self.subs = sorted(lab.ref_subclass.unique())
        self.sub0 = np.full(G.n, -1)
        for nd, s in g.items():
            self.sub0[int(nd)] = self.subs.index(next(iter(s)))
        self.lab = lab
        units, rows = [], []
        for t in NONC + NTC:
            U = pd.read_csv(R1 / f"classify/{t}.units.tsv", sep="\t")
            sp = K.SPECIES[t]
            h = K.phmmer_units(None, None, R1 / f"classify/{t}.work/units_vs_ref.tbl", "0", R)
            h = h.join(lab.set_index("ref_unit")[["node", "ref_species", "ref_seq_md5"]], on="ref_unit", how="inner")
            md5 = dict(zip(U.unit_id, U.unit_md5))
            h = h[(h.ref_unit != h.unit_id) & (h.ref_seq_md5 != h.unit_id.map(md5)) & (h.ref_species != sp)]
            h = h.groupby(["unit_id", "node"], sort=False).bits.max().reset_index()
            off = sum(len(u) for u in units)
            loc = {u: off + k for k, u in enumerate(U.unit_id)}
            rows.append(np.column_stack([h.unit_id.map(loc).to_numpy(), h.node.to_numpy(np.int64), (h.bits.to_numpy() * 10).round().astype(np.int64)]))
            units.append(U.assign(input=t, species=sp))
        self.U = pd.concat(units, ignore_index=True)
        self.U["node"] = self.U.unit_md5.map(self.node_of_md5)
        assert self.U.node.notna().all()
        self.U["node"] = self.U.node.astype(int)
        H = np.vstack(rows)
        self.hu, self.hn, self.hb = H[:, 0], H[:, 1], H[:, 2] / 10.0

    def classify(self, sub, floor, removed, unit_mask):
        """frozen decision on the units in unit_mask with node subclasses `sub`, OAF floor, removed nodes."""
        sel = unit_mask[self.hu] & ~removed[self.hn]
        idx = np.where(unit_mask)[0]
        pos = -np.ones(len(self.U), np.int64); pos[idx] = np.arange(len(idx))
        B = np.zeros((len(idx), len(self.subs)))
        np.maximum.at(B, (pos[self.hu[sel]], sub[self.hn[sel]]), self.hb[sel])
        Bd = pd.DataFrame(B, columns=self.subs, index=self.U.unit_id.values[idx])
        R2 = dict(self.R); R2["min_bits_OAF"] = float(floor)
        cls, top, best, marg, _ = K.call_units(Bd, R2)
        G_, _ = K.group_scores(Bd)
        other = G_[["oncA_like", "generic_FnIII"]].max(axis=1)
        oc = np.where(G_["oncA_like"] > G_["generic_FnIII"], "oncA_like", "generic_FnIII")
        return pd.DataFrame({"row": idx, "unit_id": Bd.index, "call": cls.values, "top_class": top.values,
                             "OAF_bits": G_["OAF"].values, "best_other_class": oc, "best_other_bits": other.values,
                             "OAF_minus_other": (G_["OAF"] - other).values, "margin": marg.values})


def rederive(G, S, removed, nonc):
    ok = ~removed
    L = G.join_level(G.proto, nonc & ok, ok)
    comp = G.component(L, G.proto, ok)
    sub = S.sub0.copy()
    n_onca = int(np.isin(sub[comp], [i for i, s in enumerate(S.subs) if s.startswith("oncA")]).sum())
    sub[comp] = S.subs.index("OAF")
    sub[(S.sub0 == S.subs.index("OAF")) & ~comp] = S.subs.index("generic_FnIII")
    st = B50.comp_stats(G, L, G.proto, ok)[0]
    return L, math.ceil(round(L, 1)), sub, comp, n_onca, st


def summary_row(analysis, held, D, U, floor, L, note, extra=None):
    n = len(D); k = int((D.call == "OAF").sum())
    prot = U.loc[D.row, "protein"]
    r = dict(analysis=analysis, held_out_set=held, n_units=n, n_proteins=int(prot.nunique()), n_OAF_calls=k,
             n_OAF_genes=int(prot[(D.call == "OAF").values].nunique()), call_rate=round(k / n, 6) if n else np.nan,
             upper95=round(cp_upper(k, n), 6) if n else np.nan, upper95_rule_of_three=round(3 / n, 6) if (n and k == 0) else np.nan,
             floor_used=floor, L_OAF_rederived=L, max_best_OAF_bits=round(float(D.OAF_bits.max()), 1) if n else np.nan,
             max_margin=round(float(D.OAF_minus_other.max()), 1) if n else np.nan,
             n_top_class_OAF_below_floor=int(((D.top_class == "OAF") & (D.call != "OAF")).sum()),
             n_units_best_OAF_ge20=int((D.OAF_bits >= 20).sum()), note=note)
    if extra:
        r.update(extra)
    return r


def detail(analysis, held, D, U, floor):
    d = D[D.OAF_bits >= 20]
    u = U.loc[d.row]
    return pd.DataFrame({"analysis": analysis, "held_out_set": held, "unit_id": d.unit_id.values, "tag": u.input.values,
                         "protein": u.protein.values, "protein_len": u.protein_len.values, "best_OAF_bits": d.OAF_bits.round(1).values,
                         "best_other_class": d.best_other_class.values, "best_other_bits": d.best_other_bits.round(1).values,
                         "OAF_minus_other": d.OAF_minus_other.round(1).values, "top_class": d.top_class.values, "call": d.call.values,
                         "floor_used": floor})


def frozen_table_units(path, tag_label, keep=None):
    U = pd.read_csv(path, sep="\t")
    if keep is not None:
        U = U[keep(U)]
    D = pd.DataFrame({"row": np.arange(len(U)), "unit_id": U.unit_id.values, "call": U.unit_class.values,
                      "top_class": U.top_class.values, "OAF_bits": U.class_OAF_bits.values})
    oth = U[["class_oncA_like_bits", "class_generic_FnIII_bits"]].max(axis=1)
    D["best_other_bits"] = oth.values
    D["best_other_class"] = np.where(U.class_oncA_like_bits > U.class_generic_FnIII_bits, "oncA_like", "generic_FnIII")
    D["OAF_minus_other"] = (U.class_OAF_bits - oth).values
    D["margin"] = U.margin.values
    U = U.reset_index(drop=True).assign(input=tag_label)
    return D, U


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    logf = open(OUT / "52.log", "w")

    def log(s):
        print(s, flush=True); logf.write(str(s) + "\n"); logf.flush()
    t0 = time.time()
    R = K.rule()
    G = B50.Graph(min_bits=B50.BAND_MIN)
    S = Scorer(G, R)
    U = S.U
    log(f"held-out-candidate units (7 non-taeniid proteomes): {len(U)}; score rows {len(S.hb)}")
    # ---- verification against production
    none = np.zeros(G.n, bool)
    V = S.classify(S.sub0, R["min_bits_OAF"], none, np.ones(len(U), bool))
    same = (V.call.values == U.unit_class.values[V.row])
    log(f"verification: {int(same.sum())}/{len(V)} production unit calls reproduced")
    assert same.all(), "re-implementation does not reproduce production calls"
    rows, det = [], []
    # ---- (i) leave one non-cestode species out
    node_tags = G.tags
    loso = []
    for X in NONC:
        removed = np.array([bool(t) and t <= {X} for t in node_tags])
        nonc = np.array([bool((t - {X}) & set(NONC)) for t in node_tags])
        L, floor, sub, comp, n_onca, st = rederive(G, S, removed, nonc)
        um = (U.input == X).values
        D = S.classify(sub, floor, removed, um)
        loso.append(dict(held_out_species=X, removed_nodes=int(removed.sum()), L_OAF=L, floor=floor, **st,
                         n_oncA_nodes_absorbed=n_onca))
        rows.append(summary_row("i_leave_one_noncestode_species_out", f"{X} ({K.SPECIES[X]})", D, U, floor, L,
                                f"species removed from the graph and the reference; L re-derived (component {st['component_units']} units, "
                                f"{st['component_nontaeniid_cestode_units']} non-taeniid cestode units inside)"))
        det.append(detail("i_leave_one_noncestode_species_out", X, D, U, floor))
    # pooled over the 5 runs
    Di = [r for r in rows if r["analysis"].startswith("i_")]
    nU, nK = sum(r["n_units"] for r in Di), sum(r["n_OAF_calls"] for r in Di)
    rows.append(dict(analysis="i_leave_one_noncestode_species_out", held_out_set="pooled over the 5 runs", n_units=nU,
                     n_proteins=sum(r["n_proteins"] for r in Di), n_OAF_calls=nK, n_OAF_genes=sum(r["n_OAF_genes"] for r in Di),
                     call_rate=nK / nU, upper95=round(cp_upper(nK, nU), 6), upper95_rule_of_three=round(3 / nU, 6) if nK == 0 else np.nan,
                     floor_used=";".join(str(r["floor_used"]) for r in Di), L_OAF_rederived=";".join(str(r["L_OAF_rederived"]) for r in Di),
                     max_best_OAF_bits=max(r["max_best_OAF_bits"] for r in Di), max_margin=max(r["max_margin"] for r in Di),
                     n_top_class_OAF_below_floor=sum(r["n_top_class_OAF_below_floor"] for r in Di),
                     n_units_best_OAF_ge20=sum(r["n_units_best_OAF_ge20"] for r in Di), note="each unit held out exactly once"))
    pd.DataFrame(loso).to_csv(OUT / "loso_runs.tsv", sep="\t", index=False)
    log(pd.DataFrame(loso).to_string())
    # ---- (ii) random half hold-out
    pure_nonc = np.array([bool(t) and t <= set(NONC) for t in node_tags])
    pure_ntc_gen = np.array([bool(t) and t <= set(NTC) for t in node_tags]) & (S.sub0 == S.subs.index("generic_FnIII"))
    pool_a, pool_b = np.where(pure_nonc)[0], np.where(pure_ntc_gen)[0]
    log(f"(ii) pools: {len(pool_a)} non-cestode nodes, {len(pool_b)} generic hmic/mcor nodes")
    sp_rows, ever, held_count, called_count, bits_rng = [], set(), {}, {}, {}
    canon = None
    for k in range(N_SPLITS):
        rng = np.random.default_rng(SEED + k)
        ha = rng.choice(pool_a, len(pool_a) // 2, replace=False)
        hb = rng.choice(pool_b, len(pool_b) // 2, replace=False)
        removed = np.zeros(G.n, bool); removed[ha] = True; removed[hb] = True
        L, floor, sub, comp, n_onca, st = rederive(G, S, removed, G.nonc & ~removed)
        um = removed[U.node.values]
        D = S.classify(sub, floor, removed, um)
        isnt = U.input.values[D.row].astype(str)
        ntc_m = np.isin(isnt, NTC)
        calls = D.call.values == "OAF"
        sp_rows.append(dict(split=k, seed=SEED + k, L_OAF=L, floor=floor, component_units=st["component_units"],
                            component_nontaeniid_cestode_units=st["component_nontaeniid_cestode_units"],
                            n_units_noncestode=int((~ntc_m).sum()), n_OAF_calls_noncestode=int((calls & ~ntc_m).sum()),
                            n_units_nontaeniid_cestode=int(ntc_m.sum()), n_OAF_calls_nontaeniid_cestode=int((calls & ntc_m).sum()),
                            max_OAF_bits=round(float(D.OAF_bits.max()), 1)))
        for u, c, b in zip(D.unit_id, calls, D.OAF_bits):
            held_count[u] = held_count.get(u, 0) + 1
            called_count[u] = called_count.get(u, 0) + int(c)
            lo_, hi_ = bits_rng.get(u, (b, b)); bits_rng[u] = (min(lo_, b), max(hi_, b))
            if c:
                ever.add(u)
        if k == 0:
            canon = (D, floor, L, st)
    SP = pd.DataFrame(sp_rows); SP.to_csv(OUT / "random_half_splits.tsv", sep="\t", index=False)
    log(SP.describe().T.to_string())
    D, floor, L, st = canon
    isnt = U.input.values[D.row].astype(str)
    for lab_, m in (("non-cestode half (canonical split 0, seed 20261212)", ~np.isin(isnt, NTC)),
                    ("hmic/mcor generic half (canonical split 0, seed 20261212)", np.isin(isnt, NTC))):
        rows.append(summary_row("ii_random_half_holdout_canonical_split", lab_, D[m], U, floor, L,
                                "one split; see the all-splits rows for the distribution"))
        det.append(detail("ii_random_half_holdout_canonical_split", lab_, D[m], U, floor))
    tot_u = SP.n_units_noncestode + SP.n_units_nontaeniid_cestode
    tot_c = SP.n_OAF_calls_noncestode + SP.n_OAF_calls_nontaeniid_cestode
    rows.append(dict(analysis="ii_random_half_holdout_200_splits", held_out_set="both halves, distribution over 200 splits",
                     n_units=f"median {int(tot_u.median())} per split", n_proteins=np.nan,
                     n_OAF_calls=f"median {tot_c.median():.0f}, max {tot_c.max()} per split; {len(ever)} distinct units ever called",
                     n_OAF_genes=np.nan, call_rate=round(tot_c.sum() / tot_u.sum(), 6), upper95=np.nan, upper95_rule_of_three=np.nan,
                     floor_used=f"{SP.floor.min()}-{SP.floor.max()} (median {SP.floor.median():.0f}; " +
                     ";".join(f"{f}:{n}" for f, n in SP.floor.value_counts().sort_index().items()) + ")",
                     L_OAF_rederived=f"{SP.L_OAF.min()}-{SP.L_OAF.max()} (median {SP.L_OAF.median()})",
                     max_best_OAF_bits=SP.max_OAF_bits.max(), max_margin=np.nan, n_top_class_OAF_below_floor=np.nan,
                     n_units_best_OAF_ge20=np.nan,
                     note=f"splits share units and are not independent; {len(held_count)} distinct units held out at least once"))
    agg = pd.DataFrame({"unit_id": list(held_count), "n_splits_held_out": list(held_count.values()),
                        "n_splits_called_OAF": [called_count[u] for u in held_count],
                        "best_OAF_bits_min": [round(bits_rng[u][0], 1) for u in held_count],
                        "best_OAF_bits_max": [round(bits_rng[u][1], 1) for u in held_count]})
    agg = agg[agg.best_OAF_bits_max >= 20].merge(U[["unit_id", "input", "protein", "protein_len"]], on="unit_id", how="left")
    det.append(agg.rename(columns={"input": "tag"}).assign(analysis="ii_random_half_holdout_200_splits",
                                                           held_out_set="aggregated over splits"))
    # ---- (iii) outgroup gene sets
    OGN = {"ctel": "Capitella teleta", "lgig": "Lottia gigantea", "mgig": "Magallana gigas", "gsal": "Gyrodactylus salaris",
           "fhep": "Fasciola hepatica"}
    og_all = []
    for t, nm in OGN.items():
        Dg, Ug = frozen_table_units(OG / f"{t}.units.tsv", t)
        Pg = pd.read_csv(OG / f"{t}.proteins.tsv", sep="\t")
        q = Dg.OAF_minus_other.quantile([0.5, 0.95]).values if len(Dg) else [np.nan, np.nan]
        rows.append(summary_row("iii_outgroup_gene_sets_never_used", f"{t} ({nm}; {int(Pg.n_proteins_in_input.iloc[0])} proteins)",
                                Dg, Ug, 32, "frozen 31.8", f"frozen rule and reference; OAF minus best other class: median {q[0]:.1f}, "
                                f"95th percentile {q[1]:.1f}; best OAF bits median {Dg.OAF_bits.median():.1f}"))
        det.append(detail("iii_outgroup_gene_sets_never_used", t, Dg, Ug, 32))
        og_all.append((Dg, Ug))
    Dg = pd.concat([d for d, _ in og_all], ignore_index=True); Dg["row"] = np.arange(len(Dg))
    Ug = pd.concat([u for _, u in og_all], ignore_index=True)
    rows.append(summary_row("iii_outgroup_gene_sets_never_used", "pooled 5 outgroup gene sets", Dg, Ug, 32, "frozen 31.8",
                            "3 lophotrochozoans, 1 monogenean, 1 trematode"))
    # ---- (iv) cestode units outside Taeniidae, frozen rule
    iv = []
    for t, path, lab_ in (("hmic", R1 / "classify/hmic.units.tsv", "H. microstoma proteome (catalogue; in graph)"),
                          ("mcor", R1 / "classify/mcor.units.tsv", "M. corti proteome (catalogue; in graph)"),
                          ("hdim", PH / "hdim.proteome.units.tsv", "H. diminuta GCA proteome (not in graph)"),
                          ("hdim_wbps", PH / "hdim_wbps.proteome.units.tsv", "H. diminuta WBPS proteome (not in graph)"),
                          ("hnan", PH / "hnan.proteome.units.tsv", "H. nana proteome (not in graph)")):
        Dc, Uc = frozen_table_units(path, t)
        rows.append(summary_row("iv_cestode_outside_Taeniidae_frozen", lab_, Dc, Uc, 32, "frozen 31.8",
                                "calls outside Taeniidae (not provably false)"))
        det.append(detail("iv_cestode_outside_Taeniidae_frozen", t, Dc, Uc, 32))
        iv.append((Dc, Uc, t))
    contam = set()
    lt = pd.read_csv(PH / "loci_dcan.loci.tsv", sep="\t")
    contam = set(lt[lt.on_contaminant_contig.astype(str) == "True"].locus)
    for t, path in (("hmic", R1 / "classify/loci_hmic.units.tsv"), ("mcor", R1 / "classify/loci_mcor.units.tsv"),
                    ("ssol", R1 / "classify/loci_ssol.units.tsv"), ("dcan", PH / "loci_dcan.units.tsv"),
                    ("hdim", PH / "loci_hdim.units.tsv"), ("hnan", PH / "loci_hnan.units.tsv"), ("mexp", PH / "loci_mexp.units.tsv")):
        if not path.exists() or path.stat().st_size == 0:
            continue
        Dc, Uc = frozen_table_units(path, f"loci_{t}", keep=(lambda U: ~U.protein.isin(contam)) if t == "dcan" else None)
        iv.append((Dc, Uc, f"loci_{t}"))
    Dl = [x for x in iv if x[2].startswith("loci_")]
    if Dl:
        Dc = pd.concat([d for d, _, _ in Dl], ignore_index=True); Dc["row"] = np.arange(len(Dc))
        Uc = pd.concat([u for _, u, _ in Dl], ignore_index=True)
        rows.append(summary_row("iv_cestode_outside_Taeniidae_frozen", "genome-locus candidate units: " +
                                ", ".join(f"{t[5:]} {len(d)}" for d, _, t in Dl), Dc, Uc, 32, "frozen 31.8",
                                "locus proteins of family-candidate loci (miniprot/ORF), D. caninum T. multiceps-derived contigs excluded; "
                                "candidate loci, not a random FnIII sample"))
        det.append(detail("iv_cestode_outside_Taeniidae_frozen", "genome loci", Dc, Uc, 32))
    Dp = [x for x in iv if not x[2].startswith("loci_")]
    Dc = pd.concat([d for d, _, _ in Dp], ignore_index=True); Dc["row"] = np.arange(len(Dc))
    Uc = pd.concat([u for _, u, _ in Dp], ignore_index=True)
    rows.append(summary_row("iv_cestode_outside_Taeniidae_frozen", "pooled 5 non-taeniid cestode proteomes", Dc, Uc, 32, "frozen 31.8",
                            "calls outside Taeniidae (not provably false); observation, not by construction"))
    T = pd.DataFrame(rows)
    T.to_csv(RES / "r2_heldout_specificity.tsv", sep="\t", index=False, na_rep="NA")
    DT = pd.concat(det, ignore_index=True)
    DT.to_csv(RES / "r2_heldout_specificity_units.tsv", sep="\t", index=False, na_rep="NA")
    pd.set_option("display.width", 250)
    log(T[["analysis", "held_out_set", "n_units", "n_OAF_calls", "upper95", "upper95_rule_of_three", "floor_used", "L_OAF_rederived",
           "max_best_OAF_bits", "max_margin", "n_top_class_OAF_below_floor"]].to_string())
    log(f"runtime {time.time() - t0:.0f} s")


if __name__ == "__main__":
    main()
