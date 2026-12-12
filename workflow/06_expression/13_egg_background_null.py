#!/usr/bin/env python3
"""Brief A, step 13 (R2-07 / R3-17): what is the non-genic egg signal, and an empirical null for exon counts.

Inputs: step-10 fragment tables (egg_rep1/2 = SRR14668032/3 full depth; three cyst libraries, first 8 M pairs;
gdna_control = SRR14668031 genomic DNA, step 11) and the step-12 reference.

1. Partition (egg_background_composition.tsv): every parasite-mapped fragment is assigned to ONE class by
   precedence rDNA > mtDNA_like > CDS_exon > intron > intergenic (any aligned segment overlapping the class);
   fragments, unique (NH:i:1) fragments, spliced fragments, genomic bp, fragments per kb, enrichment over the
   genomic share. Extra rows: exon vs intron density restricted to genes WITHOUT any spliced fragment on an
   annotated intron in that library (a genomic-DNA background predicts exon density = intron density there).
2. Evenness (egg_background_evenness.tsv): fragment anchors (leftmost aligned base) counted in 1-kb windows that
   lie entirely in eligible intergenic space (primary rule, step 12); mean, variance, dispersion index, observed vs
   Poisson zero fraction, share of fragments in the top 1 % of windows, Gini coefficient.
3. Null (egg_null_thresholds.tsv; placements in data/rnaseq/egg_calibration/null_placements_<variant>.npz;
   per-placement counts in null_counts_<variant>.tsv.gz). Seed 20261211. For each WBPS19 gene, K = 20 copies of
   its exon structure (exon lengths in order; introns capped at 1,000 bp) are placed at random in eligible
   intergenic space (whole span inside one eligible run, start uniform over valid starts). Variants:
     primary_2kb        >= 2 kb from genes / OAF loci (rule in step 12)          <- PRIMARY
     far_10kb           >= 10 kb from genes / OAF loci
     primary_2kb_contig single contiguous window of the gene's exonic length (no exon structure)
     primary_2kb_trim1  primary, top 1 % of placements by count (per library) removed ("trimmed null")
   Statistic: unique (NH:i:1) fragments with >= 1 aligned base on the placement's exons (= gene exon statistic).
   Thresholds per library and exonic-length class at the 95th / 99th / 99.9th percentile; a gene is "above the
   null" at level q when its count is > the q-quantile of its class.
4. False-positive rates of the old flag (salmon TPM >= 1, converted to the equivalent salmon count for the
   placement's length; overlap counting makes this an upper bound) and of fixed thresholds >= 5 / 10 / 20 unique
   fragments, per library and in both libraries (same placements in both): egg_null_fpr.tsv.
6. Joint null (egg_null_joint_fpr.tsv; columns t_joint_* of egg_null_thresholds.tsv): every primary placement also
   gets the local-background test used for genes (exon vs own capped introns + 2-kb flanks, one-sided binomial
   p < 0.01 and higher exon density); t_joint_fpr01 = smallest count t with P_null(count >= t AND locally enriched)
   <= 1 % in the length class. Hotspots (egg_background_hotspots.tsv): are the top-1 % intergenic windows shared
   between libraries and are their fragments spliced?
5. Spliced background (egg_spliced_background.tsv): (a) spliced fragments per million in the genomic-DNA control
   and how many hit annotated introns exactly; (b) 200,000 random GT..AG (or CT..AC) pairs in eligible
   intergenic space with lengths drawn from the annotated intron-length distribution: fraction supported by
   >= 1 / >= 2 unique fragments in each library; (c) junction density in eligible intergenic space.
Usage: python3 -I 13_egg_background_null.py   (run through slots.py 1; ~3 GB RAM)
"""
import gzip, importlib.util, json, sys
from pathlib import Path
import numpy as np
import pandas as pd
from scipy import stats

HERE = Path(__file__).resolve().parent
spec = importlib.util.spec_from_file_location("eggref", HERE / "12_egg_reference.py")
E = importlib.util.module_from_spec(spec); spec.loader.exec_module(E)
ROOT, CAL, RES = E.ROOT, E.CAL, E.ROOT / "results/expression"
SEED = 20261211; K = 20; INTRON_CAP = 1000
LIBS = {"egg_rep1": "SRR14668032", "egg_rep2": "SRR14668033", "cyst_noncultured_rep1": "SRR32203151",
        "scolex_rep3": "SRR28956998", "vesicular_bladderwall_rep1": "SRR28957002", "gdna_control": "SRR14668031"}
EGG = ["egg_rep1", "egg_rep2"]
PCTS = [95, 99, 99.9]


def place(ref, variant, rng):
    g = ref["genes"]; m = ref["masks"]
    lab = "far_10kb" if variant == "far_10kb" else "primary_2kb"
    rs, re_ = m[f"elig_{lab}_s"], m[f"elig_{lab}_e"]; rl = re_ - rs
    ex_s, ex_e, ex_p, tmpl = [], [], [], []
    pid = 0
    for gi, row in enumerate(g.itertuples()):
        exons = [tuple(map(int, x.split("-"))) for x in row.exons.split(",")]
        lens = np.array([b - a + 1 for a, b in exons])
        if variant == "primary_2kb_contig":
            offs = np.array([0]); lens = np.array([lens.sum()])
        else:
            gaps = np.minimum(np.array([exons[i + 1][0] - exons[i][1] - 1 for i in range(len(exons) - 1)]), INTRON_CAP)
            offs = np.concatenate([[0], np.cumsum(lens[:-1] + gaps)])
        W = int(offs[-1] + lens[-1])
        w = np.clip(rl - W + 1, 0, None).astype(float)
        if w.sum() == 0:
            continue
        runs = rng.choice(len(rs), size=K, p=w / w.sum())
        starts = rs[runs] + (rng.random(K) * w[runs]).astype(np.int64)
        for st in starts:
            ex_s.append(st + offs); ex_e.append(st + offs + lens); ex_p.append(np.full(len(offs), pid)); tmpl.append(gi); pid += 1
    return dict(ex_s=np.concatenate(ex_s), ex_e=np.concatenate(ex_e), ex_p=np.concatenate(ex_p), template=np.array(tmpl))


def salmon_scale(run):
    """sum_j NumReads_j / EffectiveLength_j over parasite transcripts (TPM = 1e6 * (c/l) / scale)."""
    q = pd.read_csv(ROOT / f"data/rnaseq/salmon/{run}/quant.sf", sep="\t")
    q = q[q.EffectiveLength > 0]
    return float((q.NumReads / q.EffectiveLength).sum()), float(json.load(open(ROOT / f"data/rnaseq/salmon/{run}/aux_info/meta_info.json"))["frag_length_mean"])


FRAGLEN_RUN = {"egg_rep1": "SRR14668032", "egg_rep2": "SRR14668033"}


def frag_len(run):
    return float(json.load(open(ROOT / f"data/rnaseq/salmon/{run}/aux_info/meta_info.json"))["frag_length_mean"])


def joint_threshold(x, en, alpha):
    """smallest t >= 1 with P_null(count >= t AND locally enriched) <= alpha."""
    allowed = int(np.floor(alpha * len(x)))
    v = np.sort(x[en])[::-1]
    return 1 if len(v) <= allowed else int(v[allowed] + 1)


def placement_local_background(F, pl, npl, fl, flank=2000, p_cut=0.01):
    """local test for null placements, same rule as for genes (step 17): own (capped) introns + 2-kb flanks."""
    s, e, p = pl["ex_s"], pl["ex_e"], pl["ex_p"]
    st = np.flatnonzero(np.r_[True, p[1:] != p[:-1]])
    sp_s = s[st]; sp_e = np.maximum.reduceat(e, st)
    same = p[:-1] == p[1:]
    gs, ge, gp = e[:-1][same], s[1:][same], p[:-1][same]
    k = ge > gs; gs, ge, gp = gs[k], ge[k], gp[k]
    bs = np.concatenate([gs, sp_s - flank, sp_e]); be = np.concatenate([ge, sp_s, sp_e + flank]); bp = np.concatenate([gp, p[st], p[st]])
    ce, pf_e, pg_e = E.count_fragments(F, s, e, p, npl, return_pairs=True)
    cb, pf_b, pg_b = E.count_fragments(F, bs, be, bp, npl, return_pairs=True)
    ke = pf_e * F["n_frag"] + pg_e; kb = pf_b * F["n_frag"] + pg_b
    keep = ~np.isin(kb, ke)
    nb = np.bincount(pf_b[keep], weights=F["f_unique"][pg_b[keep]], minlength=npl).astype(np.int64)
    le = np.bincount(p, weights=(e - s) + fl - 1, minlength=npl); lb = np.bincount(bp, weights=np.maximum(be - bs, 0) + fl - 1, minlength=npl)
    nu = ce["unique"]
    p0 = le / (le + lb); n = nu + nb
    pv = np.where(nu > 0, stats.binom.sf(nu - 1, n, p0), 1.0)
    enr = (pv < p_cut) & (nu / le > nb / lb)
    return dict(bg_unique=nb, local_p=pv, enriched=enr)


def main():
    ref = E.load_reference(); g = ref["genes"]; m = ref["masks"]; it = ref["introns"]
    rng = np.random.default_rng(SEED)
    libs = [l for l in LIBS if (CAL / f"{l}.fragments.npz").exists()]
    print("libraries:", libs)
    off = ref["offset"]
    # ---------------------------------------------------------------- null placements
    variants = ["primary_2kb", "far_10kb", "primary_2kb_contig"]
    P = {}
    for v in variants:
        f = CAL / f"null_placements_{v}.npz"
        if not f.exists():
            np.savez_compressed(f, **place(ref, v, rng))
        P[v] = dict(np.load(f))
    # random GT..AG pairs (intron-length distribution of the annotation), primary eligible space
    names, lens, offs, seq = E.load_genome_arrays()
    il = it.length.values
    rs, re_ = m["elig_primary_2kb_s"], m["elig_primary_2kb_e"]
    cand_s, cand_e, cand_str = [], [], []
    tries = 0
    while sum(len(x) for x in cand_s) < 200000 and tries < 100:
        tries += 1
        n = 400000
        L = rng.choice(il, n)
        w = (re_ - rs).astype(float); r = rng.choice(len(rs), n, p=w / w.sum())
        s = rs[r] + (rng.random(n) * (re_[r] - rs[r])).astype(np.int64)   # 0-based first intronic base
        e = s + L                                                         # exclusive
        ok = e <= re_[r]
        s, e = s[ok], e[ok]
        d1, d2 = seq[s], seq[s + 1]; a1, a2 = seq[e - 2], seq[e - 1]
        plus = (d1 == ord("G")) & (d2 == ord("T")) & (a1 == ord("A")) & (a2 == ord("G"))
        minus = (d1 == ord("C")) & (d2 == ord("T")) & (a1 == ord("A")) & (a2 == ord("C"))
        k = plus | minus
        cand_s.append(s[k]); cand_e.append(e[k]); cand_str.append(np.where(plus[k], "+", "-"))
    rgs = np.concatenate(cand_s)[:200000]; rge = np.concatenate(cand_e)[:200000]
    ctg_idx = np.searchsorted(offs, rgs, side="right") - 1
    rand_keys = set(zip(ctg_idx.tolist(), (rgs - offs[ctg_idx] + 1).tolist(), (rge - offs[ctg_idx]).tolist()))
    name_to_idx = {n: i for i, n in enumerate(names)}
    ann_keys = set((name_to_idx[c], s, e) for c, s, e in zip(it.contig, it.intron_start, it.intron_end))
    comp, even, thr, fpr, sbg, nullcounts = [], [], [], [], [], {v: {} for v in variants}
    wincnt, winspl = {}, {}
    exon_iv = (m["exon_s"], m["exon_e"]); span_iv = (m["genespan_s"], m["genespan_e"])
    rd_iv = (m["rdna_s"], m["rdna_e"]); mt_iv = (m["mt_s"], m["mt_e"])
    total_bp = int(lens.sum())
    bp = {"rDNA": int((rd_iv[1] - rd_iv[0]).sum()), "mtDNA_like": int((mt_iv[1] - mt_iv[0]).sum())}
    # class bp (precedence) via a byte mask
    cm = np.full(total_bp, 4, np.int8)  # 4 intergenic
    for (s_, e_), k in ((span_iv, 3), (exon_iv, 2), (mt_iv, 1), (rd_iv, 0)):
        for a, b in zip(s_, e_):
            cm[a:b] = k
    nmask = seq == ord("N")
    cls_names = ["rDNA", "mtDNA_like", "CDS_exon", "intron", "intergenic"]
    cls_bp = {c: int(((cm == k) & ~nmask).sum()) for k, c in enumerate(cls_names)}
    del cm
    for lab in libs:
        F = E.load_fragments(lab, ref)
        nF = F["n_frag"]
        # ------------------------------------------------ 1. partition
        seg_cls = np.full(len(F["gs"]), 4, np.int8)
        for (s_, e_), k in ((span_iv, 3), (exon_iv, 2), (mt_iv, 1), (rd_iv, 0)):
            hit = E.overlaps_any(F["gs"], F["ge"], s_, e_)
            seg_cls[hit] = np.minimum(seg_cls[hit], k)
        fcls = np.full(nF, 4, np.int8); np.minimum.at(fcls, F["f"], seg_cls)
        for k, c in enumerate(cls_names):
            sel = fcls == k
            n = int(sel.sum())
            comp.append(dict(library=lab, run=LIBS[lab], fragment_class=c, fragments=n, fraction_of_mapped=round(n / nF, 5),
                             unique_fragments=int((sel & F["f_unique"]).sum()), spliced_fragments=int((sel & F["f_spliced"]).sum()),
                             spliced_fraction=round(float((sel & F["f_spliced"]).sum()) / max(1, n), 5),
                             genomic_bp_non_N=cls_bp[c], genomic_share=round(cls_bp[c] / sum(cls_bp.values()), 5),
                             fragments_per_kb=round(1000 * n / max(1, cls_bp[c]), 4),
                             enrichment_over_genomic_share=round((n / nF) / max(1e-12, cls_bp[c] / sum(cls_bp.values())), 3),
                             mapped_fragments_total=nF))
        # exon vs intron density in genes without spliced support (this library)
        J = pd.read_csv(CAL / f"{lab}.junction_fragments.tsv.gz", sep="\t")
        Ju = J[J.unique == 1]
        jk = set(zip(Ju.contig.map(name_to_idx), Ju.intron_start, Ju.intron_end))
        it_sup = np.array([(name_to_idx[c], s, e) in jk for c, s, e in zip(it.contig, it.intron_start, it.intron_end)])
        spliced_genes = set(it.gene_id[it_sup])
        nos = g[(~g.gene_id.isin(spliced_genes)) & (g.n_exons > 1) & (g.contig_class == "nuclear")]
        es, ee = [], []
        is_, ie = [], []
        for row in nos.itertuples():
            o = off[row.contig]
            ex = [tuple(map(int, x.split("-"))) for x in row.exons.split(",")]
            for a, b in ex:
                es.append(o + a - 1); ee.append(o + b)
            for i in range(len(ex) - 1):
                is_.append(o + ex[i][1]); ie.append(o + ex[i + 1][0] - 1)
        es, ee = E.merge(es, ee); is_, ie = E.merge(is_, ie)
        segE = E.overlaps_any(F["gs"], F["ge"], es, ee); segI = E.overlaps_any(F["gs"], F["ge"], is_, ie)
        fE = np.zeros(nF, bool); fE[F["f"][segE]] = True
        fI = np.zeros(nF, bool); fI[F["f"][segI]] = True; fI &= ~fE
        for c, sel, L in (("exon_of_genes_without_spliced_support", fE, int((ee - es).sum())),
                          ("intron_of_genes_without_spliced_support", fI, int((ie - is_).sum()))):
            n = int((sel & F["f_unique"]).sum())
            comp.append(dict(library=lab, run=LIBS[lab], fragment_class=c, fragments=int(sel.sum()), fraction_of_mapped=round(sel.sum() / nF, 5),
                             unique_fragments=n, spliced_fragments=int((sel & F["f_spliced"]).sum()),
                             spliced_fraction=round(float((sel & F["f_spliced"]).sum()) / max(1, sel.sum()), 5),
                             genomic_bp_non_N=L, genomic_share=np.nan, fragments_per_kb=round(1000 * sel.sum() / max(1, L), 4),
                             enrichment_over_genomic_share=np.nan, mapped_fragments_total=nF,
                             note=f"{len(nos)} multi-exon genes with no unique spliced fragment on any annotated intron in this library"))
        # ------------------------------------------------ 2. evenness (1-kb windows in eligible space)
        ws, we = [], []
        for a, b in zip(m["elig_primary_2kb_s"], m["elig_primary_2kb_e"]):
            n = (b - a) // 1000
            if n:
                st = a + 1000 * np.arange(n); ws.append(st); we.append(st + 1000)
        ws = np.concatenate(ws); we = np.concatenate(we)
        anc = np.sort(F["f_anchor"])
        cnt = np.searchsorted(anc, we) - np.searchsorted(anc, ws)
        ancs = np.sort(F["f_anchor"][F["f_spliced"]])
        wincnt[lab] = cnt; winspl[lab] = np.searchsorted(ancs, we) - np.searchsorted(ancs, ws)
        mu, var = cnt.mean(), cnt.var()
        srt = np.sort(cnt)[::-1]; top = max(1, len(srt) // 100)
        cs = np.cumsum(np.sort(cnt)); gini = 1 - 2 * np.sum(cs) / (len(cs) * cs[-1]) + 1 / len(cs) if cs[-1] else np.nan
        even.append(dict(library=lab, run=LIBS[lab], windows_1kb=len(cnt), fragments_in_windows=int(cnt.sum()), mean=round(mu, 4),
                         variance=round(var, 4), dispersion_index=round(var / mu, 3) if mu else np.nan,
                         zero_fraction_observed=round(float((cnt == 0).mean()), 4), zero_fraction_poisson=round(float(np.exp(-mu)), 4),
                         share_in_top1pct_windows=round(float(srt[:top].sum() / max(1, cnt.sum())), 4), gini=round(float(gini), 4),
                         p50=float(np.percentile(cnt, 50)), p99=float(np.percentile(cnt, 99)), max=int(cnt.max())))
        # ------------------------------------------------ 3. null counts
        for v in variants:
            pl = P[v]; npl = len(pl["template"])
            c = E.count_fragments(F, pl["ex_s"], pl["ex_e"], pl["ex_p"], npl)
            if v == "primary_2kb" and lab in FRAGLEN_RUN:
                c.update(placement_local_background(F, pl, npl, frag_len(FRAGLEN_RUN[lab])))
            nullcounts[v][lab] = c
        # ------------------------------------------------ 5. spliced background
        jall = set(zip(J.contig.map(name_to_idx), J.intron_start, J.intron_end))
        Jc = Ju.groupby(["contig", "intron_start", "intron_end"]).size()
        jc = {(name_to_idx[c], s, e): n for (c, s, e), n in Jc.items()}
        hits = np.array([jc.get(k, 0) for k in rand_keys])
        ann_hit = sum(1 for k in jk if k in ann_keys)
        jg = np.array([off[c] + s - 1 for c, s in zip(Ju.contig, Ju.intron_start)])
        in_el = E.overlaps_any(jg, jg + 1, m["elig_primary_2kb_s"], m["elig_primary_2kb_e"])
        el_bp = int((m["elig_primary_2kb_e"] - m["elig_primary_2kb_s"]).sum())
        sbg.append(dict(library=lab, run=LIBS[lab], mapped_fragments=nF, spliced_fragments=int(F["f_spliced"].sum()),
                        spliced_per_million=round(1e6 * F["f_spliced"].sum() / nF, 1),
                        distinct_junctions_unique=len(jk), distinct_junctions_on_annotated_introns=ann_hit,
                        unique_spliced_fragments_on_annotated_introns=int(sum(n for k, n in jc.items() if k in ann_keys)),
                        random_GTAG_pairs=len(hits), random_GTAG_with_ge1_unique=int((hits >= 1).sum()),
                        random_GTAG_with_ge2_unique=int((hits >= 2).sum()),
                        random_GTAG_rate_ge1=float((hits >= 1).mean()), random_GTAG_rate_ge2=float((hits >= 2).mean()),
                        junction_fragments_unique_in_eligible_intergenic=int(in_el.sum()),
                        distinct_junctions_in_eligible_intergenic=int(len(set(zip(Ju.contig[in_el], Ju.intron_start[in_el], Ju.intron_end[in_el])))),
                        eligible_intergenic_Mb=round(el_bp / 1e6, 2)))
        print(lab, "done", flush=True)
    # ---------------------------------------------------------------- thresholds and FPR
    for v in variants:
        pl = P[v]; L = g.exonic_length.values[pl["template"]]
        lc = E.length_class(L)
        rows = []
        for lab in libs:
            rows.append(pd.DataFrame({"placement": np.arange(len(L)), "template_gene": g.gene_id.values[pl["template"]],
                                      "exonic_length": L, "length_class": lc, "library": lab,
                                      "unique": nullcounts[v][lab]["unique"], "all": nullcounts[v][lab]["all"],
                                      "local_bg_unique": nullcounts[v][lab].get("bg_unique", np.full(len(L), -1)),
                                      "local_p": nullcounts[v][lab].get("local_p", np.full(len(L), np.nan)),
                                      "locally_enriched": nullcounts[v][lab].get("enriched", np.zeros(len(L), bool))}))
        nc = pd.concat(rows)
        nc.to_csv(CAL / f"null_counts_{v}.tsv.gz", sep="\t", index=False)
        sets = [(v, nc)]
        if v == "primary_2kb":   # trimmed variant: drop the top 1 % placements (per library)
            tr = nc[nc.groupby("library")["unique"].rank(method="first", pct=True) <= 0.99]
            sets.append(("primary_2kb_trim1", tr))
        for vv, d in sets:
            for lab in libs:
                dl = d[d.library == lab]
                for cl in E.LENGTH_LABELS + ["all"]:
                    x = dl.unique.values if cl == "all" else dl.unique.values[dl.length_class.values == cl]
                    if len(x) == 0:
                        continue
                    r = dict(null_variant=vv, library=lab, run=LIBS[lab], length_class=cl, n_placements=len(x),
                             mean=round(x.mean(), 3), median=float(np.median(x)), frac_zero=round(float((x == 0).mean()), 4))
                    for p in PCTS:
                        r[f"q{p}"] = float(np.percentile(x, p, method="higher"))
                    for t in (5, 10, 20):
                        r[f"fpr_ge{t}"] = round(float((x >= t).mean()), 5)
                    if vv == "primary_2kb" and lab in FRAGLEN_RUN:
                        en = dl.locally_enriched.values.astype(bool) if cl == "all" else dl.locally_enriched.values.astype(bool)[dl.length_class.values == cl]
                        r["locally_enriched_frac"] = round(float(en.mean()), 5)
                        r["t_joint_fpr01"] = joint_threshold(x, en, 0.01)
                        r["t_joint_fpr001"] = joint_threshold(x, en, 0.001)
                        r["fpr_joint_at_t01"] = round(float(((x >= r["t_joint_fpr01"]) & en).mean()), 5)
                    thr.append(r)
    # FPR of the old flag and fixed thresholds in single / both libraries (primary null)
    nc = pd.read_csv(CAL / "null_counts_primary_2kb.tsv.gz", sep="\t")
    eggs = [l for l in EGG if l in libs]
    if len(eggs) == 2:
        w = nc[nc.library.isin(eggs)].pivot(index="placement", columns="library", values="unique")
        wa = nc[nc.library.isin(eggs)].pivot(index="placement", columns="library", values="all")
        meta = nc[nc.library == eggs[0]].set_index("placement")[["exonic_length", "length_class"]]
        old = {}
        for lab in eggs:
            sc, fl = salmon_scale(LIBS[lab])
            leff = np.maximum(meta.exonic_length.values - fl + 1, 1)   # salmon-like effective length (approx.)
            c1 = 1e-6 * leff * sc       # salmon count at TPM = 1
            old[lab] = wa[lab].values >= c1
        for cl in E.LENGTH_LABELS + ["all"]:
            k = np.ones(len(w), bool) if cl == "all" else (meta.length_class.values == cl)
            r = dict(null_variant="primary_2kb", length_class=cl, n_placements=int(k.sum()))
            r["old_flag_tpm1_rep1"] = round(float(old[eggs[0]][k].mean()), 4); r["old_flag_tpm1_rep2"] = round(float(old[eggs[1]][k].mean()), 4)
            r["old_flag_tpm1_either"] = round(float((old[eggs[0]] | old[eggs[1]])[k].mean()), 4)
            r["old_flag_tpm1_both"] = round(float((old[eggs[0]] & old[eggs[1]])[k].mean()), 4)
            for t in (5, 10, 20):
                a, b = w[eggs[0]].values[k] >= t, w[eggs[1]].values[k] >= t
                r[f"ge{t}_rep1"] = round(float(a.mean()), 4); r[f"ge{t}_rep2"] = round(float(b.mean()), 4)
                r[f"ge{t}_either"] = round(float((a | b).mean()), 4); r[f"ge{t}_both"] = round(float((a & b).mean()), 4)
            fpr.append(r)
    # FPR of the joint rule (count >= t_joint AND locally enriched) in one / both libraries, and joint FPR grid
    if len(eggs) == 2:
        T = pd.DataFrame(thr); T = T[T.null_variant == "primary_2kb"]
        tj = {(r.library, r.length_class): r.t_joint_fpr01 for r in T.itertuples()}
        d = nc[nc.library.isin(eggs)].copy()
        d["pass_joint"] = (d.unique >= [tj[(a, b)] for a, b in zip(d.library, d.length_class)]) & d.locally_enriched.astype(bool)
        tq = {(r.library, r.length_class): r.q99 for r in T.itertuples()}
        d["pass_q99"] = d.unique > [tq[(a, b)] for a, b in zip(d.library, d.length_class)]
        pj = d.pivot(index="placement", columns="library", values="pass_joint"); pq = d.pivot(index="placement", columns="library", values="pass_q99")
        for cl in E.LENGTH_LABELS + ["all"]:
            k = np.ones(len(pj), bool) if cl == "all" else (meta.length_class.values == cl)
            r = [x for x in fpr if x["length_class"] == cl][0]
            for nm_, M_ in (("joint_rule", pj), ("q99_rule", pq)):
                a, b = M_[eggs[0]].values[k].astype(bool), M_[eggs[1]].values[k].astype(bool)
                r[f"{nm_}_rep1"] = round(float(a.mean()), 5); r[f"{nm_}_rep2"] = round(float(b.mean()), 5)
                r[f"{nm_}_either"] = round(float((a | b).mean()), 5); r[f"{nm_}_both"] = round(float((a & b).mean()), 5)
        grid = []
        for lab in eggs:
            dl = d[d.library == lab]
            for cl in E.LENGTH_LABELS + ["all"]:
                x = dl if cl == "all" else dl[dl.length_class == cl]
                en = x.locally_enriched.astype(bool).values
                for t in (1, 2, 3, 5, 10, 20, 50, 100, 200, 500, 1000, 2000, 5000):
                    grid.append(dict(library=lab, length_class=cl, count_ge=t, fpr_count_only=round(float((x.unique.values >= t).mean()), 5),
                                     fpr_count_and_locally_enriched=round(float(((x.unique.values >= t) & en).mean()), 5)))
        pd.DataFrame(grid).to_csv(RES / "egg_null_joint_fpr.tsv", sep="\t", index=False)
    # hotspots: are the intergenic hotspots shared between libraries, and are they spliced?
    hot = []
    labs_w = list(wincnt)
    for i, a in enumerate(labs_w):
        x = wincnt[a]; top = x >= np.percentile(x, 99, method="higher"); top &= x > 0
        hot.append(dict(library_a=a, library_b="", metric="top1pct_windows_spliced_fraction",
                        value=round(float(winspl[a][top].sum() / max(1, x[top].sum())), 5),
                        note=f"{int(top.sum())} windows; all-window spliced fraction {winspl[a].sum() / max(1, x.sum()):.5f}"))
        for b in labs_w[i + 1:]:
            y = wincnt[b]; topb = (y >= np.percentile(y, 99, method="higher")) & (y > 0)
            k = (x > 0) | (y > 0)
            hot.append(dict(library_a=a, library_b=b, metric="spearman_window_counts_nonzero_either",
                            value=round(float(stats.spearmanr(x[k], y[k]).statistic), 4), note=f"{int(k.sum())} windows"))
            hot.append(dict(library_a=a, library_b=b, metric="jaccard_top1pct_windows", value=round(float((top & topb).sum() / max(1, (top | topb).sum())), 4),
                            note=f"expected if independent ~{(top.mean() * topb.mean()) / max(1e-12, top.mean() + topb.mean() - top.mean() * topb.mean()):.4f}"))
            hot.append(dict(library_a=a, library_b=b, metric="share_of_a_top1pct_fragments_in_windows_nonzero_in_b",
                            value=round(float(x[top & (y > 0)].sum() / max(1, x[top].sum())), 4), note=""))
    pd.DataFrame(hot).to_csv(RES / "egg_background_hotspots.tsv", sep="\t", index=False)
    pd.DataFrame(comp).to_csv(RES / "egg_background_composition.tsv", sep="\t", index=False)
    pd.DataFrame(even).to_csv(RES / "egg_background_evenness.tsv", sep="\t", index=False)
    pd.DataFrame(thr).to_csv(RES / "egg_null_thresholds.tsv", sep="\t", index=False)
    pd.DataFrame(fpr).to_csv(RES / "egg_null_fpr.tsv", sep="\t", index=False)
    pd.DataFrame(sbg).to_csv(RES / "egg_spliced_background.tsv", sep="\t", index=False)
    print(pd.DataFrame(comp).to_string()); print(pd.DataFrame(even).to_string())


if __name__ == "__main__":
    main()
