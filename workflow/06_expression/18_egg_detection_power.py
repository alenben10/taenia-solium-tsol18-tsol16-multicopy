#!/usr/bin/env python3
"""Brief A, step 18 (R2-07 item 7): detection power of the egg libraries and what "not detected" means.

"TPM" here means mRNA abundance on the usual scale (as measured in a clean library), not the salmon TPM of the egg
libraries, which is dominated by non-mRNA background (step 13: < 1 % of egg CDS-exon fragments are spliced against
33-51 % in cyst libraries).

Effective egg mRNA depth, two definitions (both reported):
  upper_bound_all_exon_fragments  N = unique fragments on CDS exons (step 13), as if all were mRNA;
  spliced_matched                 N = egg unique spliced CDS-exon fragments / spliced fraction of CDS-exon fragments in a
                                  clean cyst library (median over the three cyst libraries; the range is in the note).
(i) Analytic. Expected unique exon fragments of a gene: mu = TPM * (L + f - 1) * N / (1e6 * Lbar), with L = exonic
    length, f = egg mean fragment length (salmon), Lbar = TPM-weighted mean of (L + f - 1) in the clean cyst library
    SRR32203151 (non-cultured cyst). Seen = count >= t_joint of the length class (step 13; local enrichment is
    assumed, i.e. a clean local background, so this is an upper bound on power). Poisson, and negative binomial with
    the between-library dispersion phi (method of moments on size-factor-normalised unique counts, genes with mean
    >= 20, median). Second criterion: >= S unique spliced fragments, assuming the spliced fraction of exon fragments of
    the clean cyst libraries (median). TPM at P(seen) = 0.50 / 0.80 / 0.95 for L = 300 / 500 / 1,000 / 2,000 nt, per library and both
    (product). Zero reads: TPM upper 95 % bound (Poisson mu = -ln 0.05; NB).
(ii) Empirical. Fragments of the three clean cyst libraries (HISAT2, first 8 M pairs) are thinned binomially
    (seed 20261211) to N of each egg library under both definitions, and the complete step-17 rules
    (evidence_for_models + combine) are applied to the two thinned copies (rep1 and rep2 depth). Reported per cyst
    library, depth definition, TPM bin (salmon TPM of that cyst run, full depth) and length class: n genes and the
    fraction re-detected. The thinned copies carry no egg background (clean local background): upper bounds.
Output: results/expression/egg_detection_power.tsv
Usage: python3 -I 18_egg_detection_power.py
"""
import importlib.util, json
from pathlib import Path
import numpy as np
import pandas as pd
from scipy import stats

HERE = Path(__file__).resolve().parent
spec = importlib.util.spec_from_file_location("eggref", HERE / "12_egg_reference.py")
E = importlib.util.module_from_spec(spec); spec.loader.exec_module(E)
spec2 = importlib.util.spec_from_file_location("eggcls", HERE / "17_egg_evidence_classes.py")
C = importlib.util.module_from_spec(spec2); spec2.loader.exec_module(C)
ROOT, CAL, RES = E.ROOT, E.CAL, E.ROOT / "results/expression"
EGG = {"egg_rep1": "SRR14668032", "egg_rep2": "SRR14668033"}
CYST = {"cyst_noncultured_rep1": "SRR32203151", "scolex_rep3": "SRR28956998", "vesicular_bladderwall_rep1": "SRR28957002"}
SEED = 20261211
LENGTHS = [300, 500, 1000, 2000]
LEVELS = [0.5, 0.8, 0.95]
TPM_BINS = [0, 1, 2, 5, 10, 20, 50, 100, 200, 500, 1000, 1e9]


def p_ge(mu, t, phi=None):
    """P(X >= t); Poisson or NB with mean mu and dispersion phi (var = mu + phi mu^2)."""
    if phi is None:
        return stats.poisson.sf(t - 1, mu)
    n = 1.0 / phi
    return stats.nbinom.sf(t - 1, n, n / (n + mu))


def main():
    g = pd.read_csv(RES / "egg_evidence_genes.tsv", sep="\t")
    thr = pd.read_csv(RES / "egg_null_thresholds.tsv", sep="\t"); thr = thr[thr.null_variant == "primary_2kb"]
    comp = pd.read_csv(RES / "egg_background_composition.tsv", sep="\t").set_index(["library", "fragment_class"])
    S = int(pd.read_csv(RES / "egg_spliced_threshold.tsv", sep="\t").S_chosen.max())
    fl = {lab: float(json.load(open(ROOT / f"data/rnaseq/salmon/{run}/aux_info/meta_info.json"))["frag_length_mean"]) for lab, run in {**EGG, **CYST}.items()}
    rows = []
    # depths
    spl_frac = {c: comp.loc[(c, "CDS_exon")].spliced_fragments / comp.loc[(c, "CDS_exon")].fragments for c in CYST}
    sf_med = float(np.median(list(spl_frac.values())))
    N = {}
    for lab in EGG:
        ex = comp.loc[(lab, "CDS_exon")]
        N[("upper_bound_all_exon_fragments", lab)] = float(ex.unique_fragments)
        N[("spliced_matched", lab)] = float(ex.spliced_fragments) / sf_med
    # Lbar from the clean non-cultured cyst library
    q = pd.read_csv(ROOT / "data/rnaseq/salmon/SRR32203151/quant.sf", sep="\t")
    Lbar = float((q.TPM * (q.Length + fl["egg_rep1"] - 1)).sum() / 1e6)
    # dispersion between the egg libraries
    ok = g.assessable == "assessable"
    x1, x2 = g.exon_frag_unique_rep1[ok].values.astype(float), g.exon_frag_unique_rep2[ok].values.astype(float)
    sf = np.array([x1.sum(), x2.sum()]); sf = sf / np.exp(np.mean(np.log(sf)))
    y1, y2 = x1 / sf[0], x2 / sf[1]; mu = (y1 + y2) / 2; v = (y1 - y2) ** 2 / 2
    k = mu >= 20
    phi_g = (v[k] - mu[k] * np.mean(1 / sf)) / mu[k] ** 2
    phi = float(np.median(phi_g))
    rows.append(dict(approach="parameters", library="both", note=(
        "N (mRNA-equivalent unique CDS-exon fragments): " + "; ".join(f"{d} {l}={N[(d, l)]:.0f}" for d, l in N) +
        f"; cyst spliced fraction of CDS-exon fragments " + ", ".join(f"{c}={v_:.3f}" for c, v_ in spl_frac.items()) +
        f" (median {sf_med:.3f}); Lbar={Lbar:.1f}; f_rep1={fl['egg_rep1']:.1f} f_rep2={fl['egg_rep2']:.1f}; "
        f"NB dispersion phi={phi:.3f} (median over {int(k.sum())} genes with mean >= 20; IQR {np.percentile(phi_g, 25):.3f}-{np.percentile(phi_g, 75):.3f}); S={S}")))
    tgrid = np.logspace(-2, 7, 4501)
    for depth_def in ("upper_bound_all_exon_fragments", "spliced_matched"):
        for model, ph in (("poisson", None), ("negative_binomial", phi)):
            for L in LENGTHS:
                lc = E.length_class([L])[0]
                P = {}
                for lab in EGG:
                    t = int(thr[(thr.library == lab) & (thr.length_class == lc)].t_joint_fpr01.iloc[0])
                    P[lab] = p_ge(tgrid * (L + fl[lab] - 1) * N[(depth_def, lab)] / (1e6 * Lbar), t, ph)
                P["both"] = P["egg_rep1"] * P["egg_rep2"]
                for lab, pv in P.items():
                    for lev in LEVELS:
                        i = int(np.argmax(pv >= lev))
                        rows.append(dict(approach=f"analytic_{model}", depth_definition=depth_def, library=lab,
                                         criterion="unique exon count >= t_joint (local enrichment assumed)", exonic_length=L, length_class=lc,
                                         probability=lev, tpm_required=round(float(tgrid[i]), 2) if pv[i] >= lev else np.nan))
                # spliced criterion (>= S unique spliced fragments on annotated introns; multi-exon gene whose spliced
                # fraction of exon fragments equals the median of the clean cyst libraries)
                Ps = {lab: p_ge(sf_med * tgrid * (L + fl[lab] - 1) * N[(depth_def, lab)] / (1e6 * Lbar), S, ph) for lab in EGG}
                Ps["both"] = Ps["egg_rep1"] * Ps["egg_rep2"]
                for lab, pv in Ps.items():
                    for lev in LEVELS:
                        i = int(np.argmax(pv >= lev))
                        rows.append(dict(approach=f"analytic_{model}", depth_definition=depth_def, library=lab,
                                         criterion=f">= {S} unique spliced fragment(s) (multi-exon gene, spliced fraction {sf_med:.3f})", exonic_length=L,
                                         length_class=lc, probability=lev, tpm_required=round(float(tgrid[i]), 2) if pv[i] >= lev else np.nan))
                for lab in EGG:
                    mu0 = -np.log(0.05) if ph is None else (0.05 ** (-ph) - 1) / ph
                    rows.append(dict(approach=f"zero_read_upper95_{model}", depth_definition=depth_def, library=lab,
                                     criterion="0 unique exon fragments", exonic_length=L, length_class=lc, probability=0.95,
                                     tpm_required=round(mu0 * 1e6 * Lbar / ((L + fl[lab] - 1) * N[(depth_def, lab)]), 3)))
    # ---------------------------------------------------------------- empirical thinning (full egg rules via step 17)
    ref = E.load_reference(); gg = ref["genes"].copy(); gg["model_id"] = gg.gene_id
    thr_e = thr[thr.library.isin(list(EGG))]
    nullq = {(r.library, r.length_class): {"q99": r.q99, "q99.9": r["q99.9"], "t_joint": int(r.t_joint_fpr01)} for _, r in thr_e.iterrows()}
    nc = pd.read_csv(CAL / "null_counts_primary_2kb.tsv.gz", sep="\t")
    nullcounts = {(lab, lc): d.unique.values for (lab, lc), d in nc.groupby(["library", "length_class"])}
    tpm = pd.read_csv(RES / "salmon_gene_tpm.tsv", sep="\t").set_index("gene_id")
    rng = np.random.default_rng(SEED)
    assess = gg.gene_id.map(g.set_index("gene_id").assessable).values == "assessable"
    lclass = E.length_class(gg.exonic_length.values)
    multi = gg.n_exons.values > 1
    for cl, run in CYST.items():
        F = E.load_fragments(cl, ref); J = pd.read_csv(CAL / f"{cl}.junction_fragments.tsv.gz", sep="\t")
        cyst_N = float(comp.loc[(cl, "CDS_exon")].unique_fragments)
        ctpm = gg.gene_id.map(tpm[run]).values
        tb = pd.cut(ctpm, TPM_BINS, right=False)
        for depth_def in ("upper_bound_all_exon_fragments", "spliced_matched"):
            res = gg[["gene_id", "n_exons"]].copy(); ps = {}
            for lab in EGG:
                p = min(1.0, N[(depth_def, lab)] / cyst_N); ps[lab] = p
                keep = rng.random(F["n_frag"]) < p
                sm = keep[F["f"]]
                F2 = dict(F)
                for kk in ("gs", "ge", "f", "mq", "nh"):
                    F2[kk] = F[kk][sm]
                J2 = J[keep[J.frag.values]]
                ev = C.evidence_for_models(gg[["model_id", "contig", "strand", "exons"]], ref, F2, J2, nullq, nullcounts, S, fl[lab], lab)
                for c in ("spliced", "above_background", "coverage_not_local", "exon_frag_unique"):
                    res[f"{c}_{C.SUF[lab]}"] = ev[c].values
            res["cls"] = C.combine(res)
            crit = {"above_background_rep1_depth": res.above_background_rep1.values, "above_background_rep2_depth": res.above_background_rep2.values,
                    "spliced_S_rep1_depth": res.spliced_rep1.values, "spliced_S_rep2_depth": res.spliced_rep2.values,
                    "class_a_spliced_replicated": (res.cls == "a_spliced_replicated").values,
                    "class_a_or_b_spliced": res.cls.isin(C.EVIDENCE_ORDER[1:4]).values,
                    "any_class_a_to_d": res.cls.isin(C.EVIDENCE_ORDER[1:7]).values}
            for lcl in E.LENGTH_LABELS + ["all"]:
                lm = np.ones(len(gg), bool) if lcl == "all" else (lclass == lcl)
                for b in tb.categories:
                    bm = np.asarray(tb == b) & lm & assess & ~pd.isna(ctpm)
                    for cn, v_ in crit.items():
                        only_multi = cn.startswith("spliced") or cn.startswith("class_a")
                        mm = bm & multi if only_multi else bm
                        if mm.sum() == 0:
                            continue
                        lib = "both" if not cn.endswith("_depth") else ("egg_rep1" if "rep1" in cn else "egg_rep2")
                        rows.append(dict(approach="empirical_thinning", depth_definition=depth_def, library=lib, source_library=cl, criterion=cn,
                                         length_class=lcl, tpm_bin=str(b), n_genes=int(mm.sum()), fraction_detected=round(float(np.asarray(v_)[mm].mean()), 4),
                                         note=(f"thinning p rep1={ps['egg_rep1']:.5f} rep2={ps['egg_rep2']:.5f}; cyst unique CDS-exon fragments={cyst_N:.0f}"
                                               + ("; multi-exon genes only" if only_multi else ""))))
        del F, J
    out = pd.DataFrame(rows)
    out.to_csv(RES / "egg_detection_power.tsv", sep="\t", index=False)
    a = out[out.approach.str.startswith("analytic")]
    print(a.pivot_table(index=["depth_definition", "approach", "criterion", "library", "exonic_length"], columns="probability", values="tpm_required").to_string())


if __name__ == "__main__":
    main()
