#!/usr/bin/env python3
"""Round 2 (S1-10, S3-15): the recall statement with its uncertainty.  Nothing existing is rewritten.

(a) Pooled-row check: recompute every orthologue rate basis of divergence_reference_points.tsv (35_*) from the
    pair-level table data/antigen_family/r1_recall/divergence/orthologue_pair_distances.tsv (used_in_summary rows:
    genome-wide median >= 0.02) and print the 20 pooled and 10 Tso31 unit-level ratios with their medians.
(b) Uncertainty of the predicted recall of an OAF orthologue at the Taeniidae-Hymenolepididae (tsol-hmic) and
    Taeniidae-Mesocestoididae (tsol-mcor) splits, frozen rule, FnIII-unit level:
    expected distance D = rate ratio x genome-wide median ML distance (tsol-hmic / tsol-mcor, 9-species single-copy
    set, data/antigen_family/r1_recall/divergence/sco9_pairs.tsv); recall = simulated frozen-rule recall curve
    (data/antigen_family/r1_recall/frozen/sim_calls.tsv, 34b; per type and pooled 'all_OAF_core') at D.
    Sources of uncertainty, combined by Monte Carlo (20,000 draws, numpy default_rng(20261212)):
      rate: (A) MEDIAN rate - cluster bootstrap over species pairs (the pairs of a resampled species pair enter
            together; 7 species pairs for the pooled basis); (B) SINGLE-PAIR rate - one pair drawn uniformly from
            the pairs of the basis (prediction interval: "a homologue evolving like a randomly drawn within-genus pair");
      genome-wide distances: bootstrap over orthogroups of the median of (i) the split pair (tsol-hmic / tsol-mcor)
            and (ii) the species pair in the denominator of every ratio;
      simulation: parametric bootstrap of the binomial counts at each simulated distance (n per point as simulated),
            curve = isotonic (non-increasing) regression of recall on distance, linearly interpolated; an
            ancestor-cluster bootstrap (10 ancestors per type, 4 replicates per ancestor and distance) is given as
            a sensitivity row because replicates of one ancestor are not independent.
    The family distance of each pair is taken as measured (its own estimation error is not propagated).
    Point values: 'point_linear_raw' = linear interpolation of the raw simulated recall (34b's method),
    'point_isotonic' = the isotonic curve.
Outputs: results/antigen_family/r2_recall_statement.tsv, r2_recall_pairs.tsv, r2_recall_curve.tsv;
         data/antigen_family/r2/recall/{54.log, mc_draws_summary.tsv}
Run (repository root, env adhesome):  nice -n 10 python3 -I workflow/10_antigen_family/54_r2_recall_statement.py
"""
import sys; sys.dont_write_bytecode = True  # never write __pycache__ into the module directory
import time
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import beta
from scipy.optimize import minimize

ROOT = Path(__file__).resolve().parents[2]
RES = ROOT / "results/antigen_family"
DV = ROOT / "data/antigen_family/r1_recall/divergence"
SIM = ROOT / "data/antigen_family/r1_recall/frozen/sim_calls.tsv"
OUT = ROOT / "data/antigen_family/r2/recall"
SEED = 20261212
NDRAW = 20000
NBOOT_GW = 4000
SPLITS = {"Taeniidae-Hymenolepididae": "hmic-tsol_wbps", "Taeniidae-Mesocestoididae": "mcor-tsol_wbps"}
CURVE = {"all_types:within_genus_orthologues": "all_OAF_core", "16K:named_orthologue_set": "16K",
         "18K:named_orthologue_set": "18K", "Tso31:named_orthologue_set": "45W_d2+Tso31",
         "EG95:within_Echinococcus_rbh": "EG95+oncB", "EG95:cross_genus_rbh": "EG95+oncB",
         "all_types:cross_genus_EG95_rbh": "all_OAF_core"}
CORE = ["18K", "16K", "45W_d1", "45W_d2+Tso31", "EG95+oncB"]


def iso_dec(y, w):
    """pool-adjacent-violators for a non-increasing fit"""
    y = list(-np.asarray(y, float)); w = list(np.asarray(w, float))
    blocks = [[y[i], w[i], 1] for i in range(len(y))]
    out = []
    for b in blocks:
        out.append(b)
        while len(out) > 1 and out[-2][0] > out[-1][0]:
            v2, w2, n2 = out.pop(); v1, w1, n1 = out.pop()
            out.append([(v1 * w1 + v2 * w2) / (w1 + w2), w1 + w2, n1 + n2])
    fit = []
    for v, _, n in out:
        fit += [-v] * n
    return np.array(fit)


def logistic_fit(t, k, n):
    def nll(p):
        z = p[0] + p[1] * t
        return -np.sum(k * z - n * np.logaddexp(0, z))
    r = minimize(nll, [3.0, -1.5], method="Nelder-Mead", options=dict(xatol=1e-8, fatol=1e-10, maxiter=10000))
    a, b = r.x
    return lambda x: 1 / (1 + np.exp(-(a + b * np.asarray(x))))


def cp(k, n, a=0.05):
    lo = 0.0 if k == 0 else beta.ppf(a / 2, k, n - k + 1)
    hi = 1.0 if k == n else beta.ppf(1 - a / 2, k + 1, n - k)
    return lo, hi


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    logf = open(OUT / "54.log", "w")

    def log(s):
        print(s, flush=True); logf.write(str(s) + "\n"); logf.flush()
    t0 = time.time()
    rng = np.random.default_rng(SEED)
    D = pd.read_csv(DV / "orthologue_pair_distances.tsv", sep="\t")
    D = D[D.used_in_summary.astype(str) == "True"].copy()
    D["setclass"] = np.where(D.set == "cross_genus_rbh", "cross_genus_EG95_rbh", "within_genus_orthologues")
    gw = pd.read_csv(DV / "sco9_pairs.tsv", sep="\t")
    gmed = gw.groupby("pair").ml.median()
    # ---------------- (a) recompute every rate basis + pooled-row check
    V = pd.read_csv(RES / "divergence_reference_points.tsv", sep="\t")
    VR = V[V.kind == "orthologue_rate_ratio"].set_index(["type", "level"])
    bases = {}
    for lev in ("fnIII_unit", "mature_protein"):
        x = D[D.level == lev]
        for (ty, st), g in x.groupby(["type", "set"]):
            bases[(f"{ty}:{st}", lev)] = g
        for sc, g in x.groupby("setclass"):
            bases[(f"all_types:{sc}", lev)] = g
    chk = []
    for (b, lev), g in sorted(bases.items()):
        q = np.percentile(g.ratio, [0, 25, 50, 75, 100])
        old = VR.loc[(b, lev)] if (b, lev) in VR.index else None
        ok = old is not None and abs(old.ratio - q[2]) < 5e-4 and old.ratio_iqr == f"{q[1]:.3f}-{q[3]:.3f}" and int(old.n) == len(g)
        chk.append(dict(rate_basis=b, level=lev, n=len(g), median=round(q[2], 4), iqr=f"{q[1]:.3f}-{q[3]:.3f}",
                        table_median=old.ratio if old is not None else np.nan, table_iqr=old.ratio_iqr if old is not None else "NA",
                        identical_to_divergence_reference_points=ok))
    CHK = pd.DataFrame(chk)
    log(CHK.to_string())
    pu = D[(D.level == "fnIII_unit") & (D.setclass == "within_genus_orthologues")].sort_values("ratio")
    tu = pu[pu.type == "Tso31"]
    log("pooled unit-level ratios (n=%d): %s; median %.4f" % (len(pu), ", ".join(f"{v:.3f}" for v in pu.ratio), pu.ratio.median()))
    log("Tso31 unit-level ratios (n=%d): %s; median %.4f" % (len(tu), ", ".join(f"{v:.3f}" for v in tu.ratio), tu.ratio.median()))
    log("pooled ranks 10/11: " + " | ".join(f"{r.type} {r.seq_a} - {r.seq_b} {r.unit} {r.ratio:.4f}" for r in pu.iloc[9:11].itertuples()))
    pp = D[(D.level == "mature_protein") & (D.setclass == "within_genus_orthologues")].sort_values("ratio")
    tp = pp[pp.type == "Tso31"]
    log("pooled protein-level (n=%d) median %.4f (rank 8: %s %s); Tso31 protein-level (n=%d): %s median %.4f" % (
        len(pp), pp.ratio.median(), pp.iloc[7].type, pp.iloc[7].seq_a, len(tp), ", ".join(f"{v:.3f}" for v in tp.ratio), tp.ratio.median()))
    # ---------------- pairs table
    P = D.copy()
    P["genome_wide_n_orthogroups"] = P.genome_pair.map(gw.groupby("pair").size())
    P["genome_median_ml_recomputed"] = P.genome_pair.map(gmed)
    P["ratio_recomputed"] = P.ml_distance / P.genome_median_ml_recomputed
    P["in_bases"] = [";".join(sorted(b for (b, lev), g in bases.items() if lev == r.level and i in g.index)) for i, r in P.iterrows()]
    P.to_csv(RES / "r2_recall_pairs.tsv", sep="\t", index=False, na_rep="NA")
    # ml_distance is stored rounded to 4 decimals; the stored ratio used the unrounded distance (|diff| <= 0.002)
    assert np.allclose(P.ratio, P.ratio_recomputed, atol=5e-3), "pair ratios do not recompute"
    log(f"pair ratios recomputed from rounded ml_distance: max |diff| {np.abs(P.ratio - P.ratio_recomputed).max():.4f}")
    # ---------------- genome-wide bootstrap distributions of medians
    gwb = {}
    for pr, g in gw.groupby("pair"):
        v = g.ml.to_numpy()
        gwb[pr] = np.median(v[rng.integers(0, len(v), (NBOOT_GW, len(v)))], axis=1)
    # ---------------- recall curves (frozen rule simulation)
    S = pd.read_csv(SIM, sep="\t")
    S["hit"] = S.hit.astype(str) == "True"
    S = pd.concat([S, S[S.type.isin(CORE)].assign(type="all_OAF_core")])
    curves, crow = {}, []
    for ty, g in S.groupby("type"):
        c = g.groupby("t").agg(n=("hit", "size"), k=("hit", "sum"), ident=("identity_to_ancestor", "mean")).reset_index()
        t, n, k = c.t.to_numpy(float), c.n.to_numpy(float), c.k.to_numpy(float)
        iso = iso_dec(k / n, n)
        lg = logistic_fit(t, k, n)
        curves[ty] = dict(t=t, n=n, k=k, iso=iso, raw=k / n, g=g)
        for i in range(len(t)):
            lo, hi = cp(int(k[i]), int(n[i]))
            crow.append(dict(type=ty, subs_per_site=t[i], n=int(n[i]), n_called=int(k[i]), recall=round(k[i] / n[i], 4),
                             recall_cp95_lo=round(lo, 4), recall_cp95_hi=round(hi, 4), isotonic_fit=round(iso[i], 4),
                             logistic_fit=round(float(lg(t[i])), 4), mean_identity_to_ancestor=round(c.ident[i], 2),
                             n_ancestors=g.ancestor.nunique()))
    pd.DataFrame(crow).to_csv(RES / "r2_recall_curve.tsv", sep="\t", index=False)

    def curve_draws(ty, mode, m):
        """m bootstrap curves (isotonic) on the simulated grid"""
        c = curves[ty]
        if mode == "binomial":
            K_ = rng.binomial(c["n"].astype(int), c["raw"], size=(m, len(c["t"])))
            return np.array([iso_dec(K_[i] / c["n"], c["n"]) for i in range(m)])
        g = c["g"]  # ancestor cluster bootstrap
        anc = sorted(g.ancestor.unique())
        tab = g.groupby(["ancestor", "t"]).hit.agg(["sum", "size"]).unstack(fill_value=0)
        ks, ns = tab["sum"].reindex(anc).to_numpy(float), tab["size"].reindex(anc).to_numpy(float)
        out = []
        for _ in range(m):
            ii = rng.integers(0, len(anc), len(anc))
            kk, nn = ks[ii].sum(0), ns[ii].sum(0)
            out.append(iso_dec(kk / nn, nn))
        return np.array(out)

    def evaluate(tgrid, Cs, d):
        """recall of curve draw i at distance d_i (linear interpolation, clamped)"""
        idx = np.clip(np.searchsorted(tgrid, d) - 1, 0, len(tgrid) - 2)
        t0_, t1_ = tgrid[idx], tgrid[idx + 1]
        fr = np.clip((d - t0_) / (t1_ - t0_), 0, 1)
        r0 = Cs[np.arange(len(d)), idx]; r1 = Cs[np.arange(len(d)), idx + 1]
        return np.where(d >= tgrid[-1], Cs[:, -1], r0 + fr * (r1 - r0))

    # ---------------- Monte Carlo per basis x split
    rows, mcs = [], []
    MCB = 2000
    cache = {}
    for (b, lev), g in sorted(bases.items()):
        ty = CURVE.get(b)
        if ty is None:
            continue
        c = curves[ty]
        q = np.percentile(g.ratio, [0, 25, 50, 75, 100])
        sp = g.genome_pair.to_numpy(); usp = sorted(set(sp))
        d_fam = (g.ratio * g.genome_median_ml).to_numpy()  # unrounded family distance (ml_distance column is rounded)
        for mode in ("binomial", "ancestor_cluster"):
            if (ty, mode) not in cache:
                cache[(ty, mode)] = curve_draws(ty, mode, MCB)
        for split, gp in SPLITS.items():
            gm_split = gmed[gp]
            d_med = q[2] * gm_split
            pt_raw = float(np.interp(d_med, c["t"], c["raw"])); pt_iso = float(np.interp(d_med, c["t"], c["iso"]))
            iqr_rec = (float(np.interp(q[3] * gm_split, c["t"], c["raw"])), float(np.interp(q[1] * gm_split, c["t"], c["raw"])))
            base = dict(split=split, rate_basis=b, level=lev, recall_curve=f"frozen-rule simulation, type {ty}, FnIII units",
                        n_pairs=len(g), n_species_pairs=len(usp), rate_ratio_median=round(q[2], 3),
                        rate_ratio_iqr=f"{q[1]:.2f}-{q[3]:.2f}", rate_ratio_range=f"{q[0]:.2f}-{q[4]:.2f}",
                        genome_wide_distance=round(gm_split, 4),
                        genome_wide_distance_boot95=f"{np.percentile(gwb[gp], 2.5):.4f}-{np.percentile(gwb[gp], 97.5):.4f}",
                        expected_subs_per_site=round(d_med, 3), predicted_recall_point_linear_raw=round(pt_raw, 4),
                        predicted_recall_point_isotonic=round(pt_iso, 4))
            rows.append(dict(base, interval_kind="IQR_of_pair_rates_through_curve (not a confidence interval)",
                             expected_subs_per_site_interval=f"{q[1] * gm_split:.2f}-{q[3] * gm_split:.2f}",
                             mc_median=np.nan, lo=round(iqr_rec[0], 4), hi=round(iqr_rec[1], 4), lo90=np.nan, hi90=np.nan,
                             p_recall_ge_0_30=np.nan))
            for kind in ("A_median_rate_bootstrap", "B_single_pair_rate_prediction"):
                for mode in ("binomial", "ancestor_cluster"):
                    for comp in (("all",) if mode == "ancestor_cluster" else ("all", "rate_only", "rate+genome_wide")):
                        # rate draws
                        gwden = {s_: gwb[s_][rng.integers(0, NBOOT_GW, NDRAW)] for s_ in usp} if comp != "rate_only" else {s_: np.full(NDRAW, gmed[s_]) for s_ in usp}
                        if kind.startswith("A"):
                            rr = np.empty(NDRAW)
                            grp = {s_: np.where(sp == s_)[0] for s_ in usp}
                            pick = rng.integers(0, len(usp), (NDRAW, len(usp)))
                            for i in range(NDRAW):
                                ii = np.concatenate([grp[usp[j]] for j in pick[i]])
                                rr[i] = np.median(d_fam[ii] / np.array([gwden[sp[x]][i] for x in ii]))
                        else:
                            j = rng.integers(0, len(g), NDRAW)
                            rr = d_fam[j] / np.array([gwden[sp[x]][i] for i, x in enumerate(j)])
                        gs = gwb[gp][rng.integers(0, NBOOT_GW, NDRAW)] if comp != "rate_only" else np.full(NDRAW, gm_split)
                        dd = rr * gs
                        if comp == "all":
                            Cs = cache[(ty, mode)][rng.integers(0, MCB, NDRAW)]
                        else:
                            Cs = np.tile(c["iso"], (NDRAW, 1))
                        rec = evaluate(c["t"], Cs, dd)
                        pc = np.percentile(rec, [2.5, 5, 50, 95, 97.5]); pdd = np.percentile(dd, [2.5, 50, 97.5])
                        lab = {"A_median_rate_bootstrap": "bootstrap interval, median rate (species-pair cluster bootstrap)",
                               "B_single_pair_rate_prediction": "prediction interval, single-pair rate"}[kind]
                        rows.append(dict(base, interval_kind=f"{lab}; sources: {comp}; simulation error: "
                                                             f"{'binomial parametric' if mode == 'binomial' else 'ancestor-cluster'}"
                                                             f"{'' if comp == 'all' else ' (not included)'}",
                                         expected_subs_per_site_interval=f"{pdd[0]:.2f}-{pdd[2]:.2f}", mc_median=round(pc[2], 4),
                                         lo=round(pc[0], 4), hi=round(pc[4], 4), lo90=round(pc[1], 4), hi90=round(pc[3], 4),
                                         p_recall_ge_0_30=round(float((rec >= 0.30).mean()), 4)))
                        mcs.append(dict(split=split, rate_basis=b, level=lev, kind=kind, sim_mode=mode, sources=comp,
                                        rate_q025=np.percentile(rr, 2.5), rate_q50=np.median(rr), rate_q975=np.percentile(rr, 97.5),
                                        dist_q50=pdd[1], recall_q50=pc[2], recall_q975=pc[4]))
        log(f"{b} {lev} done ({time.time() - t0:.0f} s)")
    T = pd.DataFrame(rows)
    T.to_csv(RES / "r2_recall_statement.tsv", sep="\t", index=False, na_rep="NA")
    pd.DataFrame(mcs).to_csv(OUT / "mc_draws_summary.tsv", sep="\t", index=False)
    CHK.to_csv(OUT / "rate_basis_check.tsv", sep="\t", index=False)
    pd.set_option("display.width", 300); pd.set_option("display.max_colwidth", 70)
    m = (T.level == "fnIII_unit") & T.interval_kind.str.contains("sources: all|IQR")
    log(T[m][["split", "rate_basis", "n_pairs", "rate_ratio_median", "expected_subs_per_site", "predicted_recall_point_linear_raw",
              "interval_kind", "mc_median", "lo", "hi", "lo90", "hi90"]].to_string())
    log(f"runtime {time.time() - t0:.0f} s")


if __name__ == "__main__":
    main()
