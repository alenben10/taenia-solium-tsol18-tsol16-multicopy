#!/usr/bin/env python3
"""R1-03 (c, d, e combined): detection limits per type and search mode + Fig. F.

Empirical (leave-out): for every held-out unit / protein (results/antigen_family/recall_vs_identity.tsv)
  detection (score >= threshold) is regressed on % identity to the nearest training sequence by a
  2-parameter logistic fit (maximum likelihood); identity at fitted recall 0.9 and 0.5 is reported only
  inside the observed identity range (otherwise NA and extrapolated = True); recall within the lowest
  identity quartile is given as the model-free alternative. Pooled over types and per type. Background
  FPR = fraction of the 2,194 generic FnIII units >= threshold, averaged over the same design's models.
  Genome level (six-frame ORF HMM, miniprot): the known loci of the leave-one-genus-out genome runs
  (data/antigen_family/r1_recall/genome_logo_locus_scores.tsv), identity of the locus protein
  (family_loci.tsv) to the nearest miniprot query of the other genera.
Simulation: recall_simulated_divergence.tsv; substitutions/site (and mean identity) where recall first
  falls below 0.9 and 0.5 (linear interpolation between grid points).
Specificity: fraction of generic FnIII background units (scenario full) scoring >= threshold.
Outputs: results/antigen_family/detection_limit.tsv, figF_recall_calibration.{pdf,png},
         figF_recall_calibration_data.tsv
Run:  nice -n 10 python3 -I workflow/10_antigen_family/36_detection_limit.py
"""
import importlib, sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.optimize import minimize

sys.path.insert(0, str(Path(__file__).resolve().parent))
C = importlib.import_module("39_r1_common")
F = importlib.import_module("figstyle")
ROOT, RES, RW = C.ROOT, C.RES, C.RW
UNIT_MODES = [("domain_hmm", "domain_hmm_bits"), ("pertype_hmm_dom", "pertype_dom_bits"), ("any_hmm_dom", "any_hmm_dom_bits"),
              ("phmmer_single", "phmmer_family_bits"), ("blastp_single", "blastp_family_bits"),
              ("domain_hmm+unit_rbh", "domain_rbh_bits")]


def logit_fit(x, y):
    x, y = np.asarray(x, float), np.asarray(y, float)
    ok = np.isfinite(x)
    x, y = x[ok], y[ok]
    if len(x) < 8 or y.min() == y.max():
        return np.nan, np.nan
    xm = x.mean()

    def nll(p):
        z = p[0] + p[1] * (x - xm)
        return np.sum(np.logaddexp(0, z) - y * z)
    r = minimize(nll, [0.0, 0.1], method="Nelder-Mead", options=dict(xatol=1e-6, fatol=1e-8, maxiter=4000))
    a, b = r.x
    return a - b * xm, b


def at(a, b, p):
    if not np.isfinite(b) or b <= 0:
        return np.nan
    return (np.log(p / (1 - p)) - a) / b


def crossing(t, r, level):
    t, r = np.asarray(t, float), np.asarray(r, float)
    for i in range(1, len(t)):
        if r[i] < level <= r[i - 1]:
            return t[i - 1] + (r[i - 1] - level) / (r[i - 1] - r[i]) * (t[i] - t[i - 1])
    return 0.0 if r[0] < level else np.inf  # 0: below the level even without simulated divergence


def main():
    H = pd.read_csv(RES / "recall_vs_identity.tsv", sep="\t")
    H["domain_rbh_bits"] = H.domain_hmm_bits.where(H.phmmer_family_bits > H.phmmer_background_bits)
    bgu = H[H.target_set == "background_unit"]
    ho = H[H.target_set != "background_unit"]
    rows = []
    for design, g0 in (("empirical_leave_one_type_out", ho[ho.scenario.str.startswith("LOTO")]),
                       ("empirical_leave_one_genus_out", ho[ho.scenario.str.startswith("LOGO")])):
        for level, ts in (("unit", ["seed_unit", "member_unit"]), ("protein", ["seed_protein", "member_protein"])):
            g1 = g0[g0.target_set.isin(ts)]
            groups = [("all_core", g1[g1.type != "oncA"]), ("oncA", g1[g1.type == "oncA"])] + \
                     [(t, g) for t, g in g1.groupby("type") if t != "oncA"]
            modes = UNIT_MODES + ([("production_rule", "production_rule_pass")] if level == "protein" else [])
            for ty, g in groups:
                for mode, col in modes:
                    ths = [np.nan] if mode == "production_rule" else C.BIT_GRID
                    for th in ths:
                        y = g[col].astype(float).fillna(0) > 0 if mode == "production_rule" else (g[col].fillna(-np.inf) >= th)
                        a, b = logit_fit(g.nearest_identity, y.astype(float))
                        i90, i50 = at(a, b, 0.9), at(a, b, 0.5)
                        lo, hi = g.nearest_identity.min(), g.nearest_identity.max()
                        bgd = bgu[bgu.scenario.str.startswith("LOTO" if "type" in design else "LOGO")]
                        fpr = (bgd[col].fillna(-np.inf) >= th).mean() if (level == "unit" and mode != "production_rule") else np.nan
                        q25 = g.nearest_identity.quantile(0.25)
                        low = y[g.nearest_identity <= q25]
                        ex = (np.isfinite(i90) and not lo <= i90 <= hi) or (np.isfinite(i50) and not lo <= i50 <= hi)
                        if ex:  # outside the observed identity range: not reported (see recall_lowest_identity_quartile)
                            i90 = i90 if lo <= i90 <= hi else np.nan; i50 = i50 if lo <= i50 <= hi else np.nan
                        rows.append(dict(source=design, level=level, type=ty, search_mode=mode,
                                         threshold_kind="production_rule" if mode == "production_rule" else "bits",
                                         threshold=C.PROD_E if mode == "production_rule" else th, n=len(g), n_detected=int(y.sum()),
                                         recall=round(y.mean(), 4) if len(g) else np.nan,
                                         observed_identity_min=lo, observed_identity_max=hi,
                                         identity_at_recall90=round(i90, 1) if np.isfinite(i90) else np.nan,
                                         identity_at_recall50=round(i50, 1) if np.isfinite(i50) else np.nan,
                                         extrapolated=bool(ex),
                                         logistic_slope_per_pct=round(b, 4) if np.isfinite(b) else np.nan,
                                         identity_lowest_quartile_max=round(q25, 2) if q25 == q25 else np.nan,
                                         recall_lowest_identity_quartile=round(low.mean(), 4) if len(low) else np.nan,
                                         subs_per_site_at_recall90=np.nan, subs_per_site_at_recall50=np.nan,
                                         background_unit_fpr=round(fpr, 4) if fpr == fpr else np.nan))
    # genome level (leave-one-genus-out loci)
    gl = RW / "genome_logo_locus_scores.tsv"
    if gl.exists():
        D = pd.read_csv(gl, sep="\t")
        idf = RW / "genome_logo_locus_identity.tsv"
        if not idf.exists():
            L = pd.read_csv(C.LOCI, sep="\t").set_index("locus")
            ident = []
            for G_, g in D.groupby("held_out"):
                Q = C.read_fasta(RW / "genome_logo" / G_ / "queries.fa")
                qs = list(Q.values())
                for loc in g.locus:
                    p = str(L.at[loc, "protein"]) if loc in L.index else ""
                    if len(p) < 30:
                        ident.append((loc, np.nan)); continue
                    cand = sorted(((C.aln_score(p, q), i) for i, q in enumerate(qs)), reverse=True)[:5]
                    best = np.nan
                    for _, i in cand:
                        _, _, pid, n, cov = C.pair_aln(p, qs[i])
                        if cov >= 0.5 and not best >= 100 * pid:
                            best = 100 * pid
                    ident.append((loc, best))
            pd.DataFrame(ident, columns=["locus", "nearest_query_identity"]).to_csv(idf, sep="\t", index=False)
        D = D.merge(pd.read_csv(idf, sep="\t"), on="locus", how="left")
        D["miniprot_hit"] = (D.miniprot_n > 0).astype(float)
        for ty, g in [("all_core", D[D.type != "oncA"])] + list(D.groupby("type")):
            for mode, col, ths in (("miniprot", "miniprot_hit", [np.nan]), ("orf_domain_hmm", "orf_domain_bits", C.BIT_GRID),
                                   ("orf_any_hmm", "orf_any_bits", C.BIT_GRID)):
                for th in ths:
                    y = g[col] > 0 if mode == "miniprot" else g[col].fillna(-np.inf) >= th
                    a, b = logit_fit(g.nearest_query_identity, y.astype(float))
                    i90, i50 = at(a, b, 0.9), at(a, b, 0.5)
                    lo, hi = g.nearest_query_identity.min(), g.nearest_query_identity.max()
                    q25 = g.nearest_query_identity.quantile(0.25); low = y[g.nearest_query_identity <= q25]
                    ex = (np.isfinite(i90) and not lo <= i90 <= hi) or (np.isfinite(i50) and not lo <= i50 <= hi)
                    if ex:
                        i90 = i90 if lo <= i90 <= hi else np.nan; i50 = i50 if lo <= i50 <= hi else np.nan
                    rows.append(dict(source="empirical_leave_one_genus_out", level="genome_locus", type=ty, search_mode=mode,
                                     threshold_kind="qcov>=0.3" if mode == "miniprot" else "bits", threshold=0.3 if mode == "miniprot" else th,
                                     n=len(g), n_detected=int(y.sum()), recall=round(y.mean(), 4),
                                     observed_identity_min=lo, observed_identity_max=hi,
                                     identity_at_recall90=round(i90, 1) if np.isfinite(i90) else np.nan,
                                     identity_at_recall50=round(i50, 1) if np.isfinite(i50) else np.nan,
                                     extrapolated=bool(ex), logistic_slope_per_pct=round(b, 4) if np.isfinite(b) else np.nan,
                                     identity_lowest_quartile_max=round(q25, 2) if q25 == q25 else np.nan,
                                     recall_lowest_identity_quartile=round(low.mean(), 4) if len(low) else np.nan,
                                     subs_per_site_at_recall90=np.nan, subs_per_site_at_recall50=np.nan, background_unit_fpr=np.nan))
    # simulation
    S = pd.read_csv(RES / "recall_simulated_divergence.tsv", sep="\t")
    for (kind, ty, mode, ms, tk, th), g in S.groupby(["sequence_kind", "type", "search_mode", "model_set", "threshold_kind", "threshold"]):
        g = g.sort_values("subs_per_site")
        t90, t50 = crossing(g.subs_per_site, g.recall, 0.9), crossing(g.subs_per_site, g.recall, 0.5)
        idt = lambda t: np.interp(t, g.subs_per_site, g.mean_identity) if np.isfinite(t) else np.nan
        rows.append(dict(source=f"simulation_{ms}_profiles", level=kind, type=ty, search_mode=mode, threshold_kind=tk, threshold=th,
                         n=int(g.n.sum()), n_detected=int(g.n_detected.sum()), recall=np.nan,
                         observed_identity_min=g.mean_identity.min(), observed_identity_max=g.mean_identity.max(),
                         identity_at_recall90=round(float(idt(t90)), 1) if np.isfinite(t90) else np.nan,
                         identity_at_recall50=round(float(idt(t50)), 1) if np.isfinite(t50) else np.nan,
                         extrapolated=bool(np.isinf(t90) or np.isinf(t50)), logistic_slope_per_pct=np.nan,
                         subs_per_site_at_recall90=round(t90, 3) if np.isfinite(t90) else (">3" if np.isinf(t90) else np.nan),
                         subs_per_site_at_recall50=round(t50, 3) if np.isfinite(t50) else (">3" if np.isinf(t50) else np.nan),
                         background_unit_fpr=np.nan))
    # predicted recall at the expected distance of an OAF orthologue (35_divergence_reference.py), interpolated on
    # the simulated recall curves (distance from a known member; grid 0-5 substitutions/site)
    dvp = RES / "divergence_reference_points.tsv"
    if dvp.exists():
        V = pd.read_csv(dvp, sep="\t")
        TMAP = {"16K": "16K", "18K": "18K", "Tso31": "45W_Tso31", "EG95": "EG95", "all_types": "all_OAF_core"}
        MODES = {"protein": [("pertype_hmm_seq", "E_fixedZ12000", C.PROD_E), ("any_hmm_dom", "bits", 30)],
                 "unit": [("any_hmm_dom", "bits", 30), ("domain_hmm", "bits", 30)]}
        ex = V[V.kind.isin(["expected_oaf_orthologue_distance_orthologue_rate", "expected_distance_paralogue_upper_bound"])]
        for r in ex.itertuples():
            ty0 = str(r.type).split(":")[0]
            st = TMAP.get(ty0)
            if st is None:
                continue
            lev = "unit" if getattr(r, "level", "") == "fnIII_unit" or r.kind.startswith("expected_distance_paralogue") else "protein"
            d_med = float(r.expected_ml_distance)
            if r.kind.startswith("expected_distance_paralogue"):
                lo, hi = [float(v) for v in str(r.expected_ml_distance_ci95).split("-")]
                basis = "paralogue_nearest_unit_upper_bound"
            else:
                lo, hi = [float(v) for v in str(r.expected_ml_distance_iqr).split("-")]
                basis = f"orthologue_rate:{r.type}"
            for mode, tk, th in MODES[lev]:
                g = S[(S.sequence_kind == lev) & (S.type == st) & (S.search_mode == mode) & (S.threshold_kind == tk) & (S.threshold == th)].sort_values("subs_per_site")
                if not len(g):
                    continue
                f = lambda d: float(np.interp(d, g.subs_per_site, g.recall))
                rows.append(dict(source="expected_orthologue_recall", level=lev, type=st, search_mode=mode, threshold_kind=tk, threshold=th,
                                 n=int(r.n), n_detected=np.nan, recall=round(f(d_med), 4),
                                 observed_identity_min=np.nan, observed_identity_max=np.nan, identity_at_recall90=np.nan,
                                 identity_at_recall50=np.nan, extrapolated=bool(hi > g.subs_per_site.max()), logistic_slope_per_pct=np.nan,
                                 identity_lowest_quartile_max=np.nan, recall_lowest_identity_quartile=np.nan,
                                 subs_per_site_at_recall90=np.nan, subs_per_site_at_recall50=np.nan, background_unit_fpr=np.nan,
                                 split=r.split, rate_basis=basis, expected_subs_per_site=d_med, expected_interval=f"{lo:.2f}-{hi:.2f}",
                                 predicted_recall_interval=f"{f(hi):.3f}-{f(lo):.3f}"))
    R = pd.DataFrame(rows)
    R.insert(0, "rule", "raw_HMM_thresholds_round1_calibration")
    fz = RW / "frozen/frozen_rule_rows.tsv"
    FZ = pd.read_csv(fz, sep="\t") if fz.exists() else pd.DataFrame()
    if len(FZ):
        FZ.insert(0, "rule", "frozen_rule_r1_family_rule")
        R = pd.concat([FZ, R], ignore_index=True)
    R.to_csv(RES / "detection_limit.tsv", sep="\t", index=False, na_rep="NA")

    # ---------------- figure (frozen rule) ----------------
    F.setup()
    import matplotlib.pyplot as plt
    fig, ax = plt.subplots(1, 3, figsize=(7.4, 2.9), gridspec_kw=dict(wspace=0.55))
    figdata = []
    TCOL = {"18K": F.COL["OAF18"], "16K": F.COL["OAF16"], "45W_d1": F.COL["OAF45W"], "45W_d2+Tso31": F.COL["OAF31"],
            "EG95+oncB": F.COL["OAF95"], "45W_Tso31": F.COL["OAF45W"], "EG95": F.COL["OAF95"], "oncB": F.COL["OAFhtB"],
            "oncA_like": F.COL["oncA-like"], "oncA": F.COL["oncA-like"]}
    # A: frozen rule, leave-one-type-out and leave-one-genus-out recall (unit called OAF / oncA_like)
    if len(FZ):
        lt = FZ[(FZ.source == "frozen_rule_leave_one_type_out") & FZ.type.str.endswith(":all")].copy()
        lg = FZ[(FZ.source == "frozen_rule_leave_one_genus_out") & FZ.type.str.endswith(":all")].copy()
        lt["lab"] = lt.type.str.replace("LOTO_", "").str.replace(":all", "").str.replace("oncA_like", "oncA-like (class removed)")
        lg["lab"] = "w/o " + lg.type.str.replace("LOGO_", "").str.replace(":all", "")
        bars = pd.concat([lt, lg])
        ys = np.arange(len(bars))[::-1]
        for y, r in zip(ys, bars.itertuples()):
            col = TCOL.get(r.lab, F.COL["generic"])
            ax[0].barh(y, r.recall, color=col, height=0.7)
            ax[0].text(min(r.recall, 0.98) + 0.02, y, f"{int(r.n_detected)}/{int(r.n)}", va="center", fontsize=5, color=F.TEXT)
            figdata.append(dict(panel="A", series=r.type, x=r.recall, y=y, n=int(r.n)))
        ax[0].set_yticks(ys); ax[0].set_yticklabels(bars.lab, fontsize=5.5)
        ax[0].set_xlim(0, 1.25); ax[0].set_xlabel("recall of held-out units\n(frozen rule)")
        ax[0].set_title("a  leave-one-type/genus-out", loc="left", fontsize=8)
    # B: frozen rule on simulated diverged units, per type; expected orthologue distance band
    if len(FZ):
        sm = FZ[FZ.source == "frozen_rule_simulation"]
        for ty in ("18K", "16K", "45W_d1", "45W_d2+Tso31", "EG95+oncB", "oncA_like"):
            g = sm[sm.type == ty].sort_values("subs_per_site")
            ax[1].plot(g.subs_per_site, g.recall, "-" if ty != "oncA_like" else "--", color=TCOL[ty], lw=2,
                       label=ty if ty != "oncA_like" else "oncA-like (called oncA)")
            figdata += [dict(panel="B", series=f"{ty} frozen rule", x=x, y=y, n=n) for x, y, n in zip(g.subs_per_site, g.recall, g.n)]
        hm = S[(S.sequence_kind == "unit") & (S.type == "all_OAF_core") & (S.search_mode == "any_hmm_dom") & (S.threshold == 30)].sort_values("subs_per_site")
        ax[1].plot(hm.subs_per_site, hm.recall, ":", color=F.COL["generic"], lw=1.5, label="raw HMM >= 30 bits\n(all types)")
        figdata += [dict(panel="B", series="raw HMM any >=30 bits, all core types", x=x, y=y, n=n) for x, y, n in zip(hm.subs_per_site, hm.recall, hm.n)]
    dv = RES / "divergence_reference_points.tsv"
    if dv.exists():
        V = pd.read_csv(dv, sep="\t")
        gw = V[V.kind == "genome_wide_sco9_pair"].set_index("comparison")
        for cmp_, lab in (("hmic-tsol_wbps", "Hym"), ("mcor-tsol_wbps", "Mes")):
            if cmp_ in gw.index:
                x = gw.at[cmp_, "ml_distance_lg_g4_q50"]
                ax[1].axvline(x, color=F.TEXT2, lw=0.6, ls=":")
                if lab == "Hym":
                    ax[1].text(x, 1.05, "genome-wide Tae\u2013Mes / Tae\u2013Hym", fontsize=5, color=F.TEXT2, ha="left", va="bottom", clip_on=False)
        ex = V[(V.kind == "expected_oaf_orthologue_distance_orthologue_rate") & (V.split == "Taeniidae-Hymenolepididae")
               & (V.type == "all_types:within_genus_orthologues") & (V.level == "fnIII_unit")]
        pu = V[(V.kind == "expected_distance_paralogue_upper_bound") & (V.split == "Taeniidae-Hymenolepididae")]
        if len(ex):
            lo, hi = [float(v) for v in ex.expected_ml_distance_iqr.iloc[0].split("-")]
            med = float(ex.expected_ml_distance.iloc[0])
            ax[1].axvspan(lo, min(hi, 5.2), color=F.COL["OAF95"], alpha=0.15, lw=0)
            ax[1].axvline(med, color=F.COL["OAF95"], lw=1.2, ls="--")
            ax[1].text(5.15, 0.97, "expected OAF orthologue\nat Tae\u2013Hym (orthologue rate):\n%.1f (IQR %.1f\u2013%.1f)\nparalogue upper bound:\n%.1f\u2013%.1f" %
                       (med, lo, hi, pu.expected_ml_distance.min(), pu.expected_ml_distance.max()), fontsize=5, color=F.TEXT, ha="right", va="top")
            figdata += [dict(panel="B", series=n_, x=v_, y=np.nan, n=int(ex.n.iloc[0])) for n_, v_ in
                        (("expected Tae-Hym orthologue distance (median)", med), ("expected IQR low", lo), ("expected IQR high", hi))]
    ax[1].set_xlim(0, 5.2); ax[1].set_ylim(-0.03, 1.03)
    ax[1].set_xlabel("simulated divergence\n(LG+\u0393 substitutions/site)"); ax[1].set_ylabel("recall (unit called OAF, frozen rule)")
    ax[1].legend(fontsize=5, loc="center left", bbox_to_anchor=(0.0, 0.32)); ax[1].set_title("b  simulated divergence", loc="left", fontsize=8, pad=11)
    # C: frozen-rule specificity: best OAF reference score of held-out (LOTO) OAF units vs generic FnIII units
    lo_f, fp_f = RW / "frozen/leave_out_calls.tsv", RW / "frozen/fp_calls.tsv"
    if lo_f.exists() and fp_f.exists():
        LO = pd.read_csv(lo_f, sep="\t"); FP = pd.read_csv(fp_f, sep="\t")
        held = LO[LO.scenario.str.startswith("LOTO") & (LO.unit_type != "oncA_like")].OAF_bits
        gen = FP[FP.set == "bg"].OAF_bits
        hb = np.arange(0, 302, 6)
        ax[2].hist(gen.clip(upper=300), bins=hb, density=True, histtype="step", lw=2, color=F.COL["generic"], label="generic FnIII units\n(n=%d)" % len(gen))
        ax[2].hist(held.clip(upper=300), bins=hb, density=True, histtype="step", lw=2, color=F.COL["OAF18"], label="held-out OAF units,\nLOTO (n=%d)" % len(held))
        ax[2].axvline(32, color=F.TEXT2, lw=0.6, ls=":")
        ax[2].text(36, ax[2].get_ylim()[1] * 0.45, "min_bits_OAF\n= 32 bits", fontsize=5, color=F.TEXT2, va="top")
        for lab, v in (("generic_units_bestOAF_bits", gen), ("heldout_LOTO_units_bestOAF_bits", held)):
            h, e = np.histogram(v.clip(upper=300), bins=hb, density=True)
            figdata += [dict(panel="C", series=lab, x=(e[i] + e[i + 1]) / 2, y=h[i], n=len(v)) for i in range(len(h))]
        ax[2].set_xlabel("best score to an OAF reference\nunit (bits)"); ax[2].set_ylabel("density")
        ax[2].legend(fontsize=5.5, loc="upper right"); ax[2].set_title("c  specificity", loc="left", fontsize=8)
    F.save(fig, str(RES / "figF_recall_calibration"))
    pd.DataFrame(figdata).to_csv(RES / "figF_recall_calibration_data.tsv", sep="\t", index=False, na_rep="NA")
    pd.set_option("display.width", 250)
    print(R[(R.threshold.isin([20, 30, C.PROD_E, 0.3])) & (R.type.isin(["all_core", "all_OAF_core"]))].to_string())


if __name__ == "__main__":
    main()
