#!/usr/bin/env python
"""72: per-species single-copy null, QC and 25-mer copy number of the family loci and the 18K unit (round 2;
S1-16, S2-06, S1-17 T. multiceps part).  Reads the outputs of 70 (targets, assembly counts) and 71 (read counts).

QC RULES, FIXED BEFORE ANY READ COUNT WAS SEEN (2026-12-12; also in README_r2_xspecies_copy_number.md):
  Q1 streamed reads = 2 x spots and streamed bases = bases of manifests/reads_xspecies_runs.tsv;
  Q2 baseline (median read count of assembly-unique BUSCO-CDS 25-mers) >= 10;
  Q3 per-gene null (median ratio of each BUSCO gene with >= 100 unique 25-mers): 2.5 % quantile >= 0.5 and
     97.5 % quantile <= 2.0;
  Q4 GC: log2(ratio) of the random 2-kb windows regressed on window GC (least squares); the fitted fold change between
     the 5 % and 95 % GC quantiles of the species' family-locus spans must lie in 0.67-1.5.
  A run failing any of Q1-Q4 is reported and dropped from every call.  Random-window spread, the k-mer spectrum and the
  fraction of zero-count baseline k-mers are reported but not used to drop a run.

ESTIMATORS (per run; g_k = read count of 25-mer k / baseline; c_k = count of k in the assembly):
  baseline        median read count of BUSCO-CDS 25-mers with c = 1 (both strands canonical; both mates counted).
  ratio_unique    median g over the target's 25-mers with c = 1; reported when >= 100 such k-mers (else NA).
  ratio_per_asm_copy  median over ALL ACGT 25-mers of the target of g_k / c_k  (= read copies per assembled copy; equals
                  ratio_unique for a unique target; for a family of near-identical assembled copies it divides the
                  genome copies of each shared k-mer equally among the assembled copies).
  copies_all_kmers    median g over all 25-mers of the target (= genome copies of sequence identical to the target at
                  the 25-mer level, whatever the assembly holds; used for the 18K unit).
  estimate        ratio_unique if >= 100 unique 25-mers AND >= 50 % of the target's 25-mers are unique, else
                  ratio_per_asm_copy (column 'estimator' says which; the 50 % condition was added after the first
                  T. multiceps run showed zero-read 'unique' 25-mers in mostly multi-copy targets).
  null            per-gene BUSCO null 2.5-97.5 % (Q3 set).  interval of an estimate = estimate / [q97.5, q2.5].
  call (run)      above (estimate > q97.5), below (< q2.5), within.  Species call 'multi-copy' only if 'above' in every
                  usable run; 'fewer copies than assembled' if 'below' in every usable run; 'within null' if within in
                  every usable run; else 'discordant between runs'.
  GC-corrected    estimate / (window-median ratio at the target's GC, binned 0.02, >= 10 windows per bin, linear
                  interpolation): sensitivity only.
  family dosage   overlapping spans of one class (OAF_member / oncA_like) are merged; dosage = sum(len_i x
                  ratio_per_asm_copy_i) / sum(len_i) over the merged intervals ('sequence dosage relative to the
                  assembly'); null = the same length-weighted mean with each interval given the ratio of a random BUSCO
                  gene (10,000 draws, seed 20261212), 2.5-97.5 %.
  spectrum        fractions of baseline k-mers at g in [0.35, 0.65) (half coverage) and [1.35, 1.65) (mirror);
                  half_coverage_excess = difference; rough heterozygous-site rate = excess / 25 (a 25-mer covers 25
                  sites).  A clear half-coverage peak = two haplotypes in the sample (heterozygosity or a pool).
Inputs : data/reads_xspecies/<sp>/kmer/{targets.tsv, kmers.tsv.gz, asm.counts, <RUN>.counts.gz, <RUN>.stream_stats.tsv};
         manifests/reads_xspecies_runs.tsv; results/read_based/family_dosage.tsv (T. solium reference values)
Outputs (results/read_based/): r2_xsp_kmer_qc.tsv, r2_xsp_kmer_copy_number_loci.tsv, r2_xsp_named_type_copy_number.tsv,
         r2_xsp_family_dosage.tsv, r2_fig_xsp_copy_number.tsv, r2_xsp_18K_unit_kmer_profile.tsv
         (per run the per-target table is also kept: data/reads_xspecies/<sp>/kmer/<RUN>.per_target.tsv.gz)
Command (repo root): nice -n 10 python workflow/12_reads/72_xsp_kmer_copy_number.py [tmul tsag tasi]   (~1-3 min/species)
         nice -n 10 python workflow/12_reads/72_xsp_kmer_copy_number.py --tsol-reference-only   (seconds; rewrites only the
         tsol_reference_dosage column of r2_xsp_family_dosage.tsv and of its copy in r2_family_dosage_kmer_all_species.tsv)
Change 2026-12-13 (B-integration): tsol_reference() reads the final-loci groups all_OAF_88 / oncA_like_38 of
         family_dosage.tsv (repeat set 'all loci', three Illumina libraries); it had read the round-0 group keys, so the
         column quoted round-0 values (OAF 3.34 / 2.89 / 3.16; oncA-like 3.76 / 2.65 / 3.37).
"""
from __future__ import annotations

import argparse
import importlib.util
import sys
from pathlib import Path

import numpy as np
import pandas as pd

_s = importlib.util.spec_from_file_location("cn", Path(__file__).with_name("79_xsp_cn_common.py"))
cn = importlib.util.module_from_spec(_s)
_s.loader.exec_module(cn)

MIN_UNIQUE = 100
MIN_FRAC_UNIQUE = 0.5   # added after the first T. multiceps run (see README): in a target that is mostly multi-copy in
                        # the assembly, its few 'unique' 25-mers sit at assembly-specific (often erroneous) positions and
                        # can have no reads at all; such targets use ratio_per_asm_copy
QTL = [2.5, 5, 50, 95, 97.5]
OUT_QC = cn.RES / "r2_xsp_kmer_qc.tsv"
OUT_LOCI = cn.RES / "r2_xsp_kmer_copy_number_loci.tsv"
OUT_NAMED = cn.RES / "r2_xsp_named_type_copy_number.tsv"
OUT_DOS = cn.RES / "r2_xsp_family_dosage.tsv"
OUT_FIG = cn.RES / "r2_fig_xsp_copy_number.tsv"
OUT_PROF = cn.RES / "r2_xsp_18K_unit_kmer_profile.tsv"


def log(*a):
    print("[72]", *a, file=sys.stderr, flush=True)


def load_counts(path):
    d = pd.read_csv(path, sep=" ", header=None, names=["kmer", "n"], dtype={"kmer": str, "n": np.int64})
    return pd.Series(d.n.values, index=d.kmer.values)


def q(x, p):
    x = np.asarray(x, float)
    x = x[np.isfinite(x)]
    return float(np.percentile(x, p)) if len(x) else np.nan


def fmt(x, d=2):
    return "NA" if x is None or not np.isfinite(x) else f"{x:.{d}f}"


def prepare(sp):
    K = cn.kdir(sp)
    T = pd.read_csv(K / "targets.tsv", sep="\t", keep_default_na=False, na_values=["", "NA", "<NA>"])
    KM = pd.read_csv(K / "kmers.tsv.gz", sep="\t", dtype={"target_id": str, "offset0": np.int64, "kmer": str})
    asm = load_counts(K / "asm.counts")
    KM["c_asm"] = KM.kmer.map(asm).fillna(0).astype(np.int64)
    # categorical code per distinct k-mer, used to map read counts fast
    KM["kid"], uniq = pd.factorize(KM.kmer)
    KM = KM.drop(columns="kmer")
    return T, KM, pd.Index(uniq)


def per_run(sp, run, T, KM, uniq, manifest, fam_gc):
    K = cn.kdir(sp)
    cnt = load_counts(K / f"{run}.counts.gz")
    nk = cnt.reindex(uniq).fillna(0).to_numpy(np.int64)
    KM = KM.copy()
    KM["n"] = nk[KM.kid.to_numpy()]
    bus = KM[KM.target_id.str.startswith("BUSCO|") & (KM.c_asm == 1)].drop_duplicates("kid")
    base = float(np.median(bus.n))
    KM["g"] = KM.n / base
    KM["g_per_c"] = KM.g / KM.c_asm.clip(lower=1)
    # ---------------- per target
    grp = KM.groupby("target_id", sort=False)
    uniqk = KM[KM.c_asm == 1].groupby("target_id", sort=False)
    P = pd.DataFrame({
        "n_kmers": grp.size(),
        "c_asm_median": grp.c_asm.median(),
        "c_asm_max": grp.c_asm.max(),
        "ratio_per_asm_copy": grp.g_per_c.median(),
        "copies_all_kmers": grp.g.median(),
        "frac_kmers_zero_reads": grp.n.apply(lambda x: float((x == 0).mean())),
    })
    U = pd.DataFrame({"n_unique": uniqk.size(), "ratio_unique_raw": uniqk.g.median(),
                      "iqr_lo": uniqk.g.quantile(0.25), "iqr_hi": uniqk.g.quantile(0.75)})
    P = P.join(U, how="left")
    P["n_unique"] = P.n_unique.fillna(0).astype(int)
    P["frac_unique"] = P.n_unique / P.n_kmers
    P["ratio_unique"] = np.where(P.n_unique >= MIN_UNIQUE, P.ratio_unique_raw, np.nan)
    mult = KM[KM.c_asm >= 2].groupby("target_id", sort=False)
    P = P.join(pd.DataFrame({"n_shared": mult.size(), "shared_read_copies_median": mult.g.median(),
                             "shared_c_asm_median": mult.c_asm.median()}), how="left")
    P = T.set_index("target_id").join(P, how="left").reset_index()
    use_u = P.ratio_unique.notna() & (P.frac_unique >= MIN_FRAC_UNIQUE)
    P["estimate"] = np.where(use_u, P.ratio_unique, P.ratio_per_asm_copy)
    P["estimator"] = np.where(use_u, "median of assembly-unique 25-mers",
                              "median of read copies per assembled copy (all 25-mers)")
    # ---------------- nulls
    gb = P[(P.target_class == "busco_cds") & (P.n_unique >= MIN_UNIQUE)]
    gnull = gb.ratio_unique.to_numpy()
    win = P[(P.target_class == "random_window")].copy()
    win["frac_unique"] = win.n_unique / win.n_kmers
    win = win[win.frac_unique >= 0.9].copy()
    win["order"] = win.note.str.extract(r"random order (\d+)").astype(int)
    win = win.sort_values("order").head(500)
    wnull = win.ratio_unique.to_numpy()
    lo, hi = q(gnull, 2.5), q(gnull, 97.5)
    # GC
    wv = win[np.isfinite(win.ratio_unique) & (win.ratio_unique > 0)]
    slope, icpt = np.polyfit(wv.gc, np.log2(wv.ratio_unique), 1) if len(wv) > 20 else (np.nan, np.nan)
    g5, g95 = fam_gc
    gc_fold = 2 ** (slope * (g95 - g5)) if np.isfinite(slope) else np.nan
    bins = np.arange(0.20, 0.70, 0.02)
    bmed = []
    for b in bins:
        x = wv[(wv.gc >= b) & (wv.gc < b + 0.02)].ratio_unique
        bmed.append(float(np.median(x)) if len(x) >= 10 else np.nan)
    bmed = np.array(bmed)
    ok = np.isfinite(bmed)

    def gccurve(gc):
        if ok.sum() < 2 or not np.isfinite(gc):
            return np.nan
        return float(np.interp(gc, bins[ok] + 0.01, bmed[ok]))

    bslope = np.polyfit(gb.gc, np.log2(gb.ratio_unique.clip(lower=1e-3)), 1)[0] if len(gb) > 20 else np.nan
    # spectrum of baseline k-mers
    gbk = bus.n.to_numpy() / base
    half = float(((gbk >= 0.35) & (gbk < 0.65)).mean())
    mirror = float(((gbk >= 1.35) & (gbk < 1.65)).mean())
    hist, edges = np.histogram(gbk, bins=np.arange(0, 2.05, 0.05))
    # half peak: on the INTEGER count spectrum of the baseline k-mers (3-count moving average), a local maximum at
    # 0.3-0.7 x baseline (a 0.05-bin histogram of integer counts has empty bins at low baselines, so it is not used)
    ih = np.bincount(bus.n.to_numpy().astype(int), minlength=int(2 * base) + 3)[: int(2 * base) + 3].astype(float)
    sm = np.convolve(ih, np.ones(3) / 3, mode="same")
    lo_c, hi_c = max(2, int(np.floor(0.3 * base))), int(np.ceil(0.7 * base))
    half_peak = any(sm[c] > sm[c - 1] and sm[c] > sm[c + 1] for c in range(lo_c, min(hi_c + 1, len(sm) - 1)))
    mf = manifest[run]
    st = pd.read_csv(K / f"{run}.stream_stats.tsv", sep="\t").iloc[0]
    exp_reads, exp_bases = 2 * int(mf["spots"]), int(mf["bases"])
    Q1 = (int(st.reads) == exp_reads) and (int(st.bases) == exp_bases)
    Q2 = base >= 10
    Q3 = (lo >= 0.5) and (hi <= 2.0)
    Q4 = np.isfinite(gc_fold) and (0.67 <= gc_fold <= 1.5)
    usable = Q1 and Q2 and Q3 and Q4
    fails = [n for n, v in (("Q1 reads/bases", Q1), ("Q2 baseline", Q2), ("Q3 null width", Q3), ("Q4 GC", Q4)) if not v]
    qc = dict(species=sp, species_name=cn.SPECIES[sp]["name"], run=run, platform=mf["platform"],
              reads_streamed=int(st.reads), reads_expected=exp_reads, bases_streamed=int(st.bases),
              bases_expected=exp_bases, stream_seconds=int(st.seconds), Q1_reads_bases_match=Q1,
              baseline_kmer_count=base, baseline_n_kmers=len(bus), baseline_mean=float(bus.n.mean()),
              baseline_sd=float(bus.n.std()), baseline_var_over_mean=float(bus.n.var() / bus.n.mean()),
              baseline_frac_zero=float((bus.n == 0).mean()), Q2_baseline_ge10=Q2,
              n_busco_genes=len(gnull),
              **{f"gene_null_q{str(p).replace('.', '_')}": q(gnull, p) for p in QTL},
              Q3_gene_null_within_0_5_2=Q3,
              n_windows=len(wnull), **{f"window_null_q{str(p).replace('.', '_')}": q(wnull, p) for p in QTL},
              window_frac_ge1_5=float((wnull >= 1.5).mean()) if len(wnull) else np.nan,
              window_frac_le0_65=float((wnull <= 0.65).mean()) if len(wnull) else np.nan,
              gc_log2_slope_per_0_1=slope * 0.1 if np.isfinite(slope) else np.nan,
              busco_gc_log2_slope_per_0_1=bslope * 0.1 if np.isfinite(bslope) else np.nan,
              family_gc_q5=g5, family_gc_q95=g95, gc_fold_change_over_family_gc_range=gc_fold, Q4_gc_fold_0_67_1_5=Q4,
              spectrum_frac_half=half, spectrum_frac_mirror=mirror, half_coverage_excess=half - mirror,
              het_site_rate_rough=(half - mirror) / 25, half_peak_present=half_peak,
              spectrum_integer_counts_0_to_2x=",".join(str(int(v)) for v in ih), usable=usable, qc_fail=";".join(fails) if fails else "none")
    P["species"] = sp
    P["run"] = run
    P["baseline"] = base
    P["null_lo"], P["null_hi"] = lo, hi
    P["interval_lo"] = P.estimate / hi
    P["interval_hi"] = P.estimate / lo
    P["gc_expected_ratio"] = P.gc.map(gccurve)
    P["estimate_gc_corrected"] = P.estimate / P.gc_expected_ratio
    P["call_run"] = np.where(P.estimate > hi, "above", np.where(P.estimate < lo, "below", "within"))
    P["run_usable"] = usable
    P.loc[~np.isfinite(P.estimate), "call_run"] = "NA"
    P.drop(columns=["ratio_unique_raw"]).to_csv(K / f"{run}.per_target.tsv.gz", sep="\t", index=False,
                                                 compression="gzip")
    nulls = dict(gene=gnull, window=wnull, wingc=win[["gc", "ratio_unique", "target_id"]])
    return qc, P, KM, nulls


def unit_profile(sp, run, P, KM):
    rows = []
    ref = P[(P.target_class == "18K_unit_copy") & (P.ref_unit.astype(str) == "True")]
    for _, r in ref.iterrows():
        x = KM[KM.target_id == r.target_id]
        qs, qe = int(r.unit_q_start), int(r.unit_q_end)
        upos = qs + x.offset0 if r.strand == "+" else qe - x.offset0 - (cn.K - 1)
        b = (upos // 100) * 100
        for bb, y in x.groupby(b):
            rows.append(dict(species=sp, run=run, unit_target=r.target_id, unit_bin_start=int(bb) + 1,
                             unit_bin_end=int(bb) + 100, n_kmers=len(y), read_copies_median=float(y.g.median()),
                             c_asm_median=float(y.c_asm.median()), frac_unique_in_asm=float((y.c_asm == 1).mean())))
    return rows


def species_calls(Lr, usable_runs):
    """Lr: per-run locus rows of one species. Adds call_species per target."""
    u = Lr[Lr.run.isin(usable_runs)]
    calls = {}
    for tid, x in u.groupby("target_id"):
        c = set(x.call_run)
        if len(x) < len(usable_runs) or "NA" in c:
            calls[tid] = "NA"
        elif c == {"above"}:
            calls[tid] = "multi-copy (above null in every usable run)"
        elif c == {"below"}:
            calls[tid] = "fewer copies than assembled (below null in every usable run)"
        elif c == {"within"}:
            calls[tid] = "within null"
        else:
            calls[tid] = "discordant between runs"
    return calls


def merged_intervals(T, KM, cls, exclude_edge=False):
    S = T[(T.target_class == cls) & (T.feature == "span")]
    if exclude_edge:
        S = S[S.at_scaffold_end.astype(str) != "True"]
    iv = []
    for c, x in S.groupby("contig"):
        bl = sorted(cn.parse_blocks(b)[0] for b in x.blocks)
        cur = None
        for a, e in bl:
            if cur and a <= cur[1]:
                cur = (cur[0], max(cur[1], e))
            else:
                if cur:
                    iv.append((c,) + cur)
                cur = (a, e)
        if cur:
            iv.append((c,) + cur)
    return S, iv


def dosage(sp, run, T, KM, P, cls, exclude_edge, gnull, rng):
    S, iv = merged_intervals(T, KM, cls, exclude_edge)
    if not iv:
        return None
    x = KM[KM.target_id.isin(S.target_id)].merge(S[["target_id", "contig", "blocks"]], on="target_id")
    x["start"] = x.blocks.str.split("-").str[0].astype(int)
    x["pos"] = x.start + x.offset0
    x = x.drop_duplicates(["contig", "pos"])
    ivd = pd.DataFrame(iv, columns=["contig", "s", "e"])
    ivd["iid"] = np.arange(len(ivd))
    lens, meds, means = [], [], []
    for c, y in x.groupby("contig"):
        sub = ivd[ivd.contig == c]
        idx = np.searchsorted(sub.s.to_numpy(), y.pos.to_numpy(), side="right") - 1
        y = y.assign(iid=sub.iid.to_numpy()[idx])
        for iid, z in y.groupby("iid"):
            r = ivd.loc[iid]
            lens.append(r.e - r.s + 1)
            meds.append(float(z.g_per_c.median()))
            means.append(float(z.g_per_c.mean()))
    lens, meds, means = map(np.asarray, (lens, meds, means))
    d = float((lens * meds).sum() / lens.sum())
    dm = float((lens * means).sum() / lens.sum())
    draws = np.array([(lens * rng.choice(gnull, len(lens))).sum() / lens.sum() for _ in range(10000)])
    loci = P[(P.target_class == cls) & (P.feature == "span")]
    if exclude_edge:
        loci = loci[loci.at_scaffold_end.astype(str) != "True"]
    return dict(species=sp, run=run, family_class=cls,
                subset="excluding loci within 2 kb of a scaffold end or flagged contig_edge" if exclude_edge else "all loci",
                n_loci=len(S), n_merged_intervals=len(lens), assembled_bp=int(lens.sum()),
                sequence_dosage_rel_assembly=d, sequence_dosage_mean_based=dm,
                read_based_bp_equivalent=float((lens * meds).sum()),
                dosage_null_q2_5=float(np.percentile(draws, 2.5)), dosage_null_q97_5=float(np.percentile(draws, 97.5)),
                frac_assembled_bp_at_ge1_5=float(lens[meds >= 1.5].sum() / lens.sum()),
                n_loci_above_null_run=int((loci.call_run == "above").sum()),
                n_loci_below_null_run=int((loci.call_run == "below").sum()))


TSOL_REF_GROUPS = (("all_OAF_88", "OAF_member"), ("oncA_like_38", "oncA_like"))   # final frozen loci (55); until
# 2026-12-13 this read the round-0 groups 'OAF_all_loci (modelled + ORF-only)' / 'oncA_like', which 55 renamed


def tsol_reference():
    """T. solium reference values for the cross-species dosage table: family_dosage.tsv (written by 55), groups
    all_OAF_88 / oncA_like_38, repeat set 'all loci', the three Illumina libraries (one value per library)."""
    d = pd.read_csv(cn.RES / "family_dosage.tsv", sep="\t")
    out = {}
    for grp, key in TSOL_REF_GROUPS:
        x = d[(d.group == grp) & (d.repeat_set == "all loci") & (d.usable_for_depth.astype(str) == "True")
              & d.platform.astype(str).str.startswith("Illumina")]
        if len(x) != 3:
            raise SystemExit(f"72 tsol_reference: expected 3 Illumina rows of group {grp} in family_dosage.tsv, found {len(x)}")
        out[key] = (f"T. solium final loci (family_dosage.tsv group {grp}, repeat set 'all loci', three Illumina libraries; "
                    "mapping depth over the CDS union, calibrated; a different estimator): "
                    + "; ".join(f"{r.sample_id} ({r.platform}) {r.dosage_ratio_calibrated:.2f}" for _, r in x.iterrows()))
    return out


def named_rows(sp, run, P, KM, T, gnull, rng, qc):
    rows = []
    lo, hi = qc["gene_null_q2_5"], qc["gene_null_q97_5"]
    nm = cn.SPECIES[sp]["name"]
    for nt in cn.NAMED:
        L = P[(P.named_type == nt) & (P.feature == "span") & P.target_class.isin(["OAF_member", "oncA_like"])]
        if len(L) == 0:
            rows.append(dict(species=sp, run=run, named_type=nt, measure="assembled loci", n_assembled_loci=0,
                             statement=f"{nm}: no {nt} locus in the assembly (locus_membership_r1)"))
            continue
        S, iv = merged_intervals(T[T.target_id.isin(L.target_id)].assign(target_class="x"), KM, "x")
        est = L.estimate.to_numpy()
        lens = L.length.to_numpy()
        dos = float((lens * est).sum() / lens.sum())
        sums = np.array([rng.choice(gnull, len(L)).sum() for _ in range(10000)])
        tot = float(est.sum())
        tlo, thi = np.percentile(sums, [2.5, 97.5])
        nab = int((L.call_run == "above").sum())
        nbe = int((L.call_run == "below").sum())
        ests = ", ".join(f"{r.locus} {r.estimate:.2f}{'*' if r.at_scaffold_end else ''}" for _, r in L.iterrows())
        rows.append(dict(species=sp, run=run, named_type=nt, measure="sum over assembled loci of read copies per assembled copy",
                         n_assembled_loci=len(L), n_merged_intervals=len(iv), estimate=tot,
                         null_lo=float(tlo), null_hi=float(thi), null_lo_if_copies_correlated=len(L) * lo,
                         null_hi_if_copies_correlated=len(L) * hi, per_locus=ests, n_above=nab, n_below=nbe,
                         sequence_dosage_rel_assembly=dos, run_usable=qc["usable"],
                         statement=(f"{nm} {run}: {len(L)} assembled {nt} loci carry {tot:.1f} gene-equivalents of "
                                    f"read-based sequence (sum of per-locus ratios; a single-copy sum of {len(L)} "
                                    f"independent loci would fall in {tlo:.1f}-{thi:.1f}, of {len(L)} identical copies "
                                    f"in {len(L) * lo:.1f}-{len(L) * hi:.1f}); {nab} loci above and {nbe} below the "
                                    f"per-gene null {lo:.2f}-{hi:.2f}" + ("" if qc["usable"] else
                                                                          " [run failed QC: no statement]"))))
    # 18K unit
    U = P[(P.target_class == "18K_unit_copy") & (P.ref_unit.astype(str) == "True")]
    for _, r in U.iterrows():
        e = r.copies_all_kmers
        rows.append(dict(species=sp, run=run, named_type="18K", measure=f"unit copies per haploid genome ({r.target_id})",
                         n_assembled_loci=np.nan, estimate=e, null_lo=e / hi, null_hi=e / lo,
                         c_asm_median=r.c_asm_median, run_usable=qc["usable"],
                         per_locus=f"assembly holds a median of {r.c_asm_median:.0f} copies of these 25-mers",
                         statement=(f"{nm} {run}: {e:.1f} copies of the 18K unit per haploid genome (interval from the "
                                    f"per-gene null {e / hi:.1f}-{e / lo:.1f}; median over the {int(r.n_kmers)} 25-mers "
                                    f"of the reference unit {r.target_id.split('|')[1]}); the assembly holds a median of "
                                    f"{r.c_asm_median:.0f} copies of the same 25-mers" +
                                    ("" if qc["usable"] else " [run failed QC: no statement]"))))
    A = P[P.target_class == "18K_array_only"]
    for _, r in A.iterrows():
        e = r.copies_all_kmers
        rows.append(dict(species=sp, run=run, named_type="18K", measure="array units (unit positions 173-1253)",
                         estimate=e, null_lo=e / hi, null_hi=e / lo, c_asm_median=r.c_asm_median, run_usable=qc["usable"],
                         statement=(f"{nm} {run}: {e:.1f} array units per haploid genome (unit positions 173-1253, "
                                    f"carried only by array units in the assembly; interval {e / hi:.1f}-{e / lo:.1f}); "
                                    f"assembly {r.c_asm_median:.0f}")))
    return rows


def refresh_tsol_reference():
    """Stage --tsol-reference-only (2026-12-13): rewrite ONLY the text column tsol_reference_dosage of the existing
    r2_xsp_family_dosage.tsv, and of the rows that 57_tsol_kmer_loci.py copied from it into
    r2_family_dosage_kmer_all_species.tsv (rows with species != tsol), from tsol_reference().  Text-level edit: every
    other byte of both files is kept; the k-mer counts are not re-read and nothing else is recomputed.  (Re-running 57
    analyse would give the same column but also rewrite its gzip per-target files and three unaffected tables.)"""
    tsol = tsol_reference()
    for path, only_copied in ((OUT_DOS, False), (cn.RES / "r2_family_dosage_kmer_all_species.tsv", True)):
        lines = path.read_text().split("\n")
        head = lines[0].split("\t")
        ci, sc, fc = head.index("tsol_reference_dosage"), head.index("species"), head.index("family_class")
        n = 0
        for i, ln in enumerate(lines[1:], start=1):
            if not ln:
                continue
            f = ln.split("\t")
            if len(f) != len(head):
                raise SystemExit(f"72: unexpected field count in {path.name} line {i + 1}")
            if only_copied and f[sc] == "tsol":
                continue
            f[ci] = tsol[f[fc]]
            lines[i] = "\t".join(f)
            n += 1
        tmp = path.with_suffix(".tsv.tmp")
        tmp.write_text("\n".join(lines))
        tmp.replace(path)
        log(f"tsol_reference_dosage rewritten in {n} rows of {path.name}")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("species", nargs="*", default=["tmul", "tsag", "tasi"])
    ap.add_argument("--tsol-reference-only", action="store_true",
                    help="only rewrite the tsol_reference_dosage column (see refresh_tsol_reference)")
    a = ap.parse_args()
    if a.tsol_reference_only:
        refresh_tsol_reference()
        return
    man = cn.manifest()
    tsol = tsol_reference()
    QC, LOC, NAMED, DOS, FIG, PROF = [], [], [], [], [], []
    for sp in a.species:
        K = cn.kdir(sp)
        runs = [r for r in cn.SPECIES[sp]["runs"] if (K / f"{r}.counts.gz").exists()]
        if not runs:
            log(f"{sp}: no read counts yet, skipped")
            continue
        T, KM, uniq = prepare(sp)
        fam = T[T.target_class.isin(["OAF_member", "oncA_like"]) & (T.feature == "span")]
        fam_gc = (float(np.percentile(fam.gc, 5)), float(np.percentile(fam.gc, 95)))
        rng = np.random.default_rng(cn.SEED)
        sp_loc = []
        for run in runs:
            qc, P, KMr, nulls = per_run(sp, run, T, KM, uniq, man, fam_gc)
            QC.append(qc)
            log(f"{sp} {run}: baseline {qc['baseline_kmer_count']}, gene null {qc['gene_null_q2_5']:.2f}-"
                f"{qc['gene_null_q97_5']:.2f}, window null {qc['window_null_q2_5']:.2f}-{qc['window_null_q97_5']:.2f}, "
                f"GC fold {qc['gc_fold_change_over_family_gc_range']:.2f}, usable {qc['usable']} ({qc['qc_fail']})")
            sp_loc.append(P)
            PROF += unit_profile(sp, run, P, KMr)
            NAMED += named_rows(sp, run, P, KMr, T, nulls["gene"], rng, qc)
            for cls in ("OAF_member", "oncA_like"):
                for ex in (False, True):
                    d = dosage(sp, run, T, KMr, P, cls, ex, nulls["gene"], rng)
                    if d:
                        d["run_usable"] = qc["usable"]
                        d["tsol_reference_dosage"] = tsol[cls]
                        DOS.append(d)
            for kind, arr in (("null_busco_gene", nulls["gene"]), ("null_random_window", nulls["window"])):
                for v in arr:
                    FIG.append(dict(species=sp, run=run, panel=kind, item="", value=v))
            for _, r in nulls["wingc"].iterrows():
                FIG.append(dict(species=sp, run=run, panel="window_gc", item=r.target_id, value=r.ratio_unique, x=r.gc))
        Lr = pd.concat(sp_loc)
        usable_runs = [q_["run"] for q_ in QC if q_["species"] == sp and q_["usable"]]
        calls = species_calls(Lr, usable_runs)
        Lr["call_species"] = Lr.target_id.map(calls).fillna("NA")
        Lr["usable_runs"] = ",".join(usable_runs) if usable_runs else "none"
        LOC.append(Lr)
        for _, r in Lr[Lr.target_class.isin(["OAF_member", "oncA_like", "18K_unit_copy", "18K_array_only",
                                              "18K_J_segment", "18K_spacer", "18K_flank", "mito", "rDNA"])].iterrows():
            FIG.append(dict(species=sp, run=r.run, panel="target", item=r.target_id, value=r.estimate,
                            x=r.length, target_class=r.target_class, named_type=r.named_type, feature=r.feature,
                            null_lo=r.null_lo, null_hi=r.null_hi, call=r.call_run))
    if not QC:
        return
    done = sorted({q_["species"] for q_ in QC})

    def upsert(df, path):
        """Replace the rows of the species recomputed now; keep rows of other species already in the file."""
        if path.exists():
            old = pd.read_csv(path, sep="\t", low_memory=False)
            old = old[~old.species.isin(done)]
            df = pd.concat([old, df], ignore_index=True)
        order = {"tmul": 0, "tsag": 1, "tasi": 2}
        df = df.sort_values("species", key=lambda s: s.map(order), kind="stable")
        df.to_csv(path, sep="\t", index=False, float_format="%.4g", na_rep="NA")

    upsert(pd.DataFrame(QC), OUT_QC)
    cols = ["species", "run", "run_usable", "usable_runs", "target_id", "target_class", "feature", "named_type",
            "locus", "contig", "strand", "blocks", "length", "gc", "dist_to_contig_end", "at_scaffold_end", "n_kmers",
            "n_unique", "frac_unique", "c_asm_median", "c_asm_max", "baseline", "ratio_unique", "iqr_lo", "iqr_hi",
            "ratio_per_asm_copy", "copies_all_kmers", "n_shared", "shared_read_copies_median", "shared_c_asm_median",
            "frac_kmers_zero_reads", "estimate", "estimator", "interval_lo", "interval_hi", "null_lo", "null_hi",
            "estimate_gc_corrected", "call_run", "call_species", "note"]
    L = pd.concat(LOC)
    L = L[~L.target_class.isin(["random_window", "busco_cds"])]
    upsert(L[cols], OUT_LOCI)
    upsert(pd.DataFrame(NAMED), OUT_NAMED)
    upsert(pd.DataFrame(DOS), OUT_DOS)
    upsert(pd.DataFrame(FIG), OUT_FIG)
    upsert(pd.DataFrame(PROF), OUT_PROF)
    log("written", OUT_QC.name, OUT_LOCI.name, OUT_NAMED.name, OUT_DOS.name, OUT_FIG.name, OUT_PROF.name)


if __name__ == "__main__":
    main()
