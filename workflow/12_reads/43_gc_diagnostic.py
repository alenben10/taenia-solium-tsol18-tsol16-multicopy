#!/usr/bin/env python
"""43: GC diagnostic of between-library depth differences at TSOL18 and the loci where the GA IIx library is
the high outlier (round 2, S1-02).  Reproduces and extends reviews/round2/reviewer1/verification/09_gc_diagnostic.py.

For each locus (whole contig in 500-bp windows; last partial window kept if >= 250 bp):
  TSOL18  pathogen_TSM_contig_01408 (unit 1-5363 / flank 5364-18098)
  TSOL16  pathogen_TSM_contig_02541
  L047    pathogen_TSM_contig_01377 (TSO45-type; CDS union 3283-5224)
  L014    pathogen_TSM_contig_00794 (TSO45-type; CDS union 35248-36640; the contig also holds L011-L013)
  L111    pathogen_TSM_contig_03884 (Tso31-like; CDS union 1977-2940)
depth = mean per-base depth from the module's mosdepth arrays data/reads/depth/<RUN>/q0.depth.npy (all MAPQ,
duplicates excluded; the referee used pysam on family BAMs: same filter) and q20 (MAPQ >= 20); ratio = depth /
the library's BUSCO baseline (sample_baselines.tsv baseline_all / baseline_unique); module GC correction = the
window-scale curve of gc_bias_curves.tsv at the window's 1-kb-context GC.  Ratio to Peru PE = ratio_lib /
ratio_SRR646564 per window.
Effect sizes only (no p-values): Spearman rho of window GC against the ratio to Peru PE (all windows,
unit-only, flank-only for TSOL18), OLS slope of log2(ratio to Peru PE) per +0.1 GC.
Steps: the single best change point of each library's log2 ratio profile (and of the GA IIx / Peru PE profile):
position maximising |mean_left - mean_right| * sqrt(nL*nR/n); its size in ratio units; and whether a clip
cluster (>= 4 non-duplicate reads with >= 15-nt clips, same library or Peru PE) lies within 500 bp of it.  A
copy-number step that is real needs a breakpoint (clip cluster / junction); a difference between libraries that
follows GC without a breakpoint is read as technical.
GC-adjusted GA IIx value for the TSOL18 unit and CDS: log2(GA IIx / Peru PE) regressed on GC over the FLANK
windows only (copy number of the flank assumed equal in the two genotypes: both carry two unit->flank
junctions and two flank-end continuations, r2_tsol18_junction_census.tsv); the fitted excess at the unit / CDS
GC is divided out.  Labelled 'GC-adjusted (flank regression)'; reported only with the fit residual SD and
the GC range check.
Outputs: results/read_based/r2_gc_diagnostic_windows.tsv, r2_gc_diagnostic_summary.tsv
Command (repo root): nice -n 10 python workflow/12_reads/43_gc_diagnostic.py
"""
from __future__ import annotations

import importlib.util
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import spearmanr

_s = importlib.util.spec_from_file_location("lc", Path(__file__).with_name("49_r2_locus_common.py"))
lc = importlib.util.module_from_spec(_s)
_s.loader.exec_module(lc)

W = 500
REFLIB = "SRR646564"
GA = "SRR524725"
LIBS = ["SRR524725", "SRR646564", "SRR650708", "SRR522869", "SRR522868", "SRR644531", "SRR14668031"]
LOCI = [
    dict(locus="TSOL18 (L050)", contig=lc.C18, cds=[(1843, 2986)],
         regions=[("unit", 1, 5363), ("flank", 5364, 18098)]),
    dict(locus="TSOL16 (L079)", contig=lc.C16, cds=[(3245, 5749)], regions=[]),
    dict(locus="L047 (TSO45-type)", contig="pathogen_TSM_contig_01377", cds=[(3283, 5224)], regions=[]),
    dict(locus="L014 (TSO45-type)", contig="pathogen_TSM_contig_00794", cds=[(35248, 36640)], regions=[]),
    dict(locus="L111 (Tso31-like)", contig="pathogen_TSM_contig_03884", cds=[(1977, 2940)], regions=[]),
]


def windows(L):
    out = [(a, min(a + W, L)) for a in range(0, L, W)]
    if len(out) > 1 and out[-1][1] - out[-1][0] < W // 2:
        out = out[:-1]
    return out


def best_step(v):
    """Best single change point over the finite windows; returns (window index, score, mean left, mean right)."""
    v = np.asarray(v, float)
    idx = np.where(np.isfinite(v))[0]
    x = v[idx]
    n = len(x)
    best = (None, 0.0, np.nan, np.nan)
    for k in range(2, n - 1):
        a, b = x[:k], x[k:]
        sc = abs(a.mean() - b.mean()) * np.sqrt(len(a) * len(b) / n)
        if sc > best[1]:
            best = (int(idx[k]), sc, a.mean(), b.mean())
    return best


def main():
    base = pd.read_csv(lc.BASELINES, sep="\t").set_index("sample_id")
    wrows, srows = [], []
    for loc in LOCI:
        c = loc["contig"]
        L = len(lc.seq(c))
        ws = windows(L)
        st = np.array([a for a, _ in ws])
        en = np.array([e for _, e in ws])
        s = lc.seq(c)
        gc = np.array([lc.gc_frac(s[a:e]) for a, e in ws])
        gctx = lc.context_gc(c, st, en)
        prof, prof20 = {}, {}
        for run in LIBS:
            d0 = lc.contig_depth(run, c, "q0")
            d20 = lc.contig_depth(run, c, "q20")
            prof[run] = np.array([d0[a:e].mean() for a, e in ws]) / base.loc[run, "baseline_all"]
            prof20[run] = np.array([d20[a:e].mean() for a, e in ws]) / base.loc[run, "baseline_unique"]
            fac = lc.module_gc_factor(run, gctx)
            for i, (a, e) in enumerate(ws):
                reg = next((r for r, x, y in loc["regions"] if x - 1 <= a and e <= y), "mixed" if loc["regions"] else "contig")
                wrows.append(dict(locus=loc["locus"], contig=c, start1=a + 1, end=e, gc=gc[i], gc_ctx1kb=gctx[i],
                                  region=reg, overlaps_cds=any(a < y and e >= x for x, y in loc["cds"]),
                                  library=run, platform=lc.LIB[run]["platform"],
                                  mean_depth=float(d0[a:e].mean()), ratio_own_baseline=prof[run][i],
                                  ratio_module_gc_corrected=prof[run][i] / fac[i], ratio_mapq20=prof20[run][i]))
        clus = {run: lc.clip_clusters_simple(run, c) for run in (GA, REFLIB, "SRR522869")}
        for run in LIBS:
            if run == REFLIB:
                continue
            with np.errstate(divide="ignore", invalid="ignore"):
                r2p = prof[run] / prof[REFLIB]
            sets = [("all windows", np.ones(len(ws), bool))]
            for rname, x, y in loc["regions"]:
                sets.append((f"{rname} only", (st >= x - 1) & (en <= y)))
            for sname, msk in sets:
                ok = msk & np.isfinite(r2p) & (r2p > 0)
                if ok.sum() < 4:
                    continue
                rho = spearmanr(gc[ok], r2p[ok]).statistic
                slope = np.polyfit(gc[ok] * 10, np.log2(r2p[ok]), 1)[0]
                srows.append(dict(locus=loc["locus"], contig=c, library=run, comparison=f"{run} / {REFLIB}",
                                  window_set=sname, n_windows=int(ok.sum()), spearman_rho_gc=rho,
                                  log2_slope_per_0p1gc=slope, median_ratio_to_peru=float(np.median(r2p[ok])),
                                  min_ratio_to_peru=float(np.min(r2p[ok])), max_ratio_to_peru=float(np.max(r2p[ok])),
                                  gc_min=float(gc[ok].min()), gc_max=float(gc[ok].max()), row_type="gc_effect"))
        # steps
        for run in LIBS + [f"{GA}/{REFLIB}"]:
            with np.errstate(divide="ignore", invalid="ignore"):
                v = prof[run] if "/" not in run else prof[GA] / prof[REFLIB]
                lv = np.log2(np.where(v > 0, v, np.nan))
            k, sc, ml, mr = best_step(lv)
            if k is None:
                continue
            pos = int(st[k]) + 1
            near = []
            for cr in ((GA, REFLIB) if "/" in run else ((run, REFLIB) if run in clus else (REFLIB,))):
                near += [f"{cr}:{sd}{p}(n={n})" for sd, p, n in clus.get(cr, []) if abs(p - pos) <= 500
                         and 5 < p < L - 5]
            srows.append(dict(locus=loc["locus"], contig=c, library=run, comparison="own BUSCO baseline" if "/" not in run else "GA IIx / Peru PE",
                              window_set="best single change point", n_windows=len(ws), step_pos=pos,
                              step_left=2 ** ml, step_right=2 ** mr, step_fold=2 ** abs(mr - ml),
                              clip_clusters_within_500bp=";".join(near) or "none",
                              row_type="step"))
        allc = []
        for cr, cl in clus.items():
            allc += [f"{cr}:{sd}{p}(n={n})" for sd, p, n in cl]
        srows.append(dict(locus=loc["locus"], contig=c, library="(GA IIx, Peru PE, 454 Ti)", row_type="clip_clusters",
                          window_set="whole contig", clip_clusters_within_500bp=";".join(allc) or "none"))
        if loc["locus"].startswith("TSOL18"):
            srows += gc_adjusted(loc, ws, gc, prof)
    W_ = pd.DataFrame(wrows)
    lc.write_tsv(W_, lc.RES / "r2_gc_diagnostic_windows.tsv")
    S = pd.DataFrame(srows)
    S["verdict"] = S.apply(verdict, axis=1, S=S)
    lc.write_tsv(S, lc.RES / "r2_gc_diagnostic_summary.tsv")


def gc_adjusted(loc, ws, gc, prof):
    st = np.array([a for a, _ in ws])
    en = np.array([e for _, e in ws])
    fl = st >= 5500
    r2p = np.log2(prof[GA] / prof[REFLIB])
    b, a = np.polyfit(gc[fl], r2p[fl], 1)
    resid = r2p[fl] - (a + b * gc[fl])
    rows = []
    cn = pd.read_csv(lc.RES / "copy_number_cross_library.tsv", sep="\t").set_index("target_id")
    unit_id = [i for i in cn.index if i.startswith("UNIT|TSOL18_unit|")][0]   # renamed from UNIT|TSOL18_tandem_unit| (S-050)
    for name, raw, peru, g in [
        ("TSOL18 unit 1-5363", cn.loc[unit_id, f"ratio_{GA}"], cn.loc[unit_id, f"ratio_{REFLIB}"], cn.loc[unit_id, "gc"]),
        ("TSOL18 CDS union 1843-2986", cn.loc["OAF|tsol_wbps:L050|CDS_union", f"ratio_{GA}"],
         cn.loc["OAF|tsol_wbps:L050|CDS_union", f"ratio_{REFLIB}"], cn.loc["OAF|tsol_wbps:L050|CDS_union", "gc"])]:
        exc = 2 ** (a + b * g)
        rows.append(dict(locus=loc["locus"], contig=loc["contig"], library=GA, row_type="gc_adjusted_estimate",
                         window_set=name, comparison="GC-adjusted (flank regression)",
                         n_windows=int(fl.sum()), gc_min=float(gc[fl].min()), gc_max=float(gc[fl].max()),
                         target_gc=float(g), raw_ratio=float(raw), peru_pe_ratio=float(peru),
                         fitted_excess_at_gc=float(exc), gc_adjusted_ratio=float(raw) / exc,
                         flank_fit_intercept=a, flank_fit_slope_per_gc=b,
                         flank_fit_resid_sd_log2=float(resid.std(ddof=2)),
                         gc_adjusted_lo=float(raw) / exc / 2 ** (1.96 * resid.std(ddof=2)),
                         gc_adjusted_hi=float(raw) / exc * 2 ** (1.96 * resid.std(ddof=2)),
                         note=("raw ratios from copy_number_cross_library.tsv (module GC correction); the flank-window "
                               "regression of log2(GA IIx/Peru PE) on window GC is extrapolated to the target GC "
                               "(inside the flank GC range); interval = +-1.96 x residual SD of the flank fit; "
                               "assumes equal flank copy number in the two genotypes")))
    return rows


def verdict(r, S):
    if r.row_type == "gc_effect" and r.library == GA and r.window_set in ("all windows", "flank only"):
        st = S[(S.locus == r.locus) & (S.row_type == "step") & (S.library == f"{GA}/{REFLIB}")]
        brk = (len(st) > 0) and st.iloc[0].clip_clusters_within_500bp != "none" and st.iloc[0].step_fold >= 1.3
        if abs(r.spearman_rho_gc) >= 0.4 and not brk:
            return "GA IIx / Peru PE difference follows window GC; its best change point has no clip cluster: smooth, GC-linked (technical)"
        if brk:
            return "GA IIx / Peru PE change point coincides with a clip cluster: a copy-number difference cannot be excluded"
        return "weak GC dependence (|rho| < 0.4) and no breakpoint at the GA IIx / Peru PE change point: undecided"
    if r.row_type == "step":
        if r.clip_clusters_within_500bp != "none" and r.step_fold >= 1.3:
            return "step accompanied by clip cluster(s): breakpoint present"
        if r.step_fold >= 1.3:
            return "step without any clip cluster within 500 bp: no breakpoint"
        return "no step (fold < 1.3)"
    return ""


if __name__ == "__main__":
    main()
