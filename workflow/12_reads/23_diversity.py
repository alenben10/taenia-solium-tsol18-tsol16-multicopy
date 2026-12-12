"""23_diversity.py (agent C1) -- callable genome, filter cascade, within-sample diversity, between-run divergence.

usage: python workflow/12_reads/23_diversity.py            # everything (needs 21_extract + 22_masks outputs)
       python workflow/12_reads/23_diversity.py --cs2-sites   # only write the CS2 site list for 26_call_454.sh

Inputs: data/reads/variants/genomewide/tables/{dp_cs1.npy, chunk_*.variants.tsv.gz, chunk_*.rawalt.tsv.gz},
        data/reads/variants/genomewide/masks/*.npy (22_masks.py), results/read_based/targets.tsv (BUSCO CDS).
Outputs (results/read_based/):
  variant_filter_cascade.tsv   bp masks and SNV-site counts at every filter step, per sample
  callable_genome.tsv          per-sample and joint callable bp (+ depth window used)
  diversity_genomewide.tsv     per-sample and pairwise statistics with 100-kb block-bootstrap 95 % CI
  fig_allele_balance_data.tsv  allele-fraction histograms (observed; binomial expectation for one diploid;
                               sequencing-error expectation)
  fig_het_vs_depth_data.tsv    het-looking SNV density per window depth-ratio bin, per sample
  allele_fraction_replication.tsv  do low/intermediate-fraction alleles of one run recur in the other runs?
and data/reads/variants/genomewide/callable_{SRR524725,SRR646564,SRR650708,joint_all3,static_mask}.bed.gz
and data/reads/variants/genomewide/tables/:
  genotypes_snv_callable.tsv.gz  every SNV record passing the site filters, with per-sample class
                                 (hom_ref / het / hom_alt / fail / not_callable), allele counts and flags
  indels_callable.tsv.gz         indel records QUAL >= 30 inside the static mask, per-sample class

Definitions (all positions are reference positions in data/reads/ref/tsol_wbps_mt.fa):
  sample depth DP = FORMAT/DP of bcftools mpileup (MAPQ >= 20, BQ >= 20 after partial BAQ, dup/secondary/QC-fail
    excluded, anomalous pairs counted).
  mpileup single-copy baseline b = median DP over the CDS union of the 678 complete single-copy BUSCO odb10 genes
    (agent B's targets.tsv), positions in nuclear_acgt.
  per-sample depth window: max(8, ceil(0.5 b)) <= DP <= floor(1.5 b).
  static mask (22_masks.py): nuclear A/C/G/T, not host-like contig, not NUMT interval, 1-kb window GC-corrected
    depth ratio < 1.5 in all three Illumina runs, k=74 mappability 100 %.
  indel proximity: positions within 5 bp of any indel record with QUAL >= 20 (any sample; span of REF +- 5).
  SNV site filters: QUAL >= 30; MQBZ >= -4 (alt-supporting reads not of lower mapping quality: paralogue signal).
    Read-position / base-quality / soft-clip bias z-scores are NOT used as site filters: they are pooled over
    samples with different read lengths and instruments (74 vs 100 bp), so a true fixed difference between Mexico
    and Peru produces large |RPBZ|/|BQBZ|.
  per-sample genotype classes at a site passing the site filters, sample inside its depth window:
    hom_ref : GT 0/0
    het     : GT with two different alleles, GQ >= 20, minor-of-the-two allele fraction >= 0.2 (allele balance
              0.2-0.8), each of the two alleles on >= 1 forward and >= 1 reverse read, FORMAT/SP <= 30
    hom_alt : GT a/a with a != 0, GQ >= 20, reference allele fraction <= 0.1
    fail    : anything else (removed from that sample's denominator)
  Sites failing a site filter (QUAL < 30, MQBZ): samples called 0/0 count as hom_ref; samples with a non-reference
    genotype are removed from their denominator (exact denominators, conservative numerators).
  callable_i = static & depth window_i & ~indel proximity & ~(removed positions of i)
  allele-count statistics (pooled-sample aware), at SNV sites passing the site filters, from FORMAT/AD:
    pi_i  = sum_sites n/(n-1) (1 - sum_a p_ia^2) / callable_i
    dxy_ij = sum_sites (1 - sum_a p_ia p_ja) / (callable_i & callable_j)
    da_ij  = dxy_ij - (pi_i + pi_j)/2 (both pi on the joint callable set)
  block bootstrap: 100-kb blocks (contig, floor(pos/1e5)); 1000 resamples of blocks with replacement; 95 % CI =
    2.5/97.5 percentiles of the ratio of summed numerators to summed denominators.
"""
from __future__ import annotations

import glob
import importlib.util
import subprocess
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import binom

REPO = Path(__file__).resolve().parents[2]
_es = importlib.util.spec_from_file_location("_env", Path(__file__).with_name("_env.py"))
_env = importlib.util.module_from_spec(_es)
_es.loader.exec_module(_env)  # ENVBIN; override: ADHESOME_READS_BIN
E = Path(_env.ENVBIN)
GW = REPO / "data/reads/variants/genomewide"
TAB = GW / "tables"
MSK = GW / "masks"
RES = REPO / "results/read_based"
S = ["SRR524725", "SRR646564", "SRR650708"]
LAB = {"SRR524725": "Mexico_TsM_GAIIx", "SRR646564": "Peru_HiSeq_PE", "SRR650708": "Peru_HiSeq_MP"}
PAIRS = [(0, 1), (0, 2), (1, 2)]
QUAL_MIN, MQBZ_MIN, GQ_MIN, AB_MIN, SP_MAX, HOMALT_REF_MAX = 30, -4.0, 20, 0.2, 30, 0.1
INDEL_DIST, INDEL_QUAL = 5, 20
MIN_DP_ABS = 8
NBOOT, SEED = 1000, 20261212
RATIO_LABELS = {1: "<0.5", 2: "0.5-0.8", 3: "0.8-1.2", 4: "1.2-1.5", 5: "1.5-2", 6: "2-3", 7: "3-5", 8: ">=5"}
CLASSES = {1: "CDS", 2: "UTR_noncoding_exon", 3: "intron", 0: "intergenic"}


def fai_offsets():
    fai = pd.read_csv(str(REPO / "data/reads/ref/tsol_wbps_mt.fa.fai"), sep="\t", header=None, usecols=[0, 1],
                      names=["contig", "length"])
    fai["offset"] = np.concatenate([[0], np.cumsum(fai["length"].values + 1)[:-1]])
    return fai


def load_tables(kind):
    parts = []
    for f in sorted(glob.glob(str(TAB / f"chunk_*.{kind}.tsv.gz"))):
        parts.append(pd.read_csv(f, sep="\t", dtype=str, na_filter=False))
    return pd.concat(parts, ignore_index=True)


def parse_fmt(col, nall):
    """'GT|DP|AD|ADF|ADR|SP|GQ' -> dict of arrays."""
    sp = col.str.split("|", expand=True)
    gt = sp[0].str.replace("|", "/", regex=False)
    a = gt.str.split("/", expand=True)
    g1 = pd.to_numeric(a[0], errors="coerce").values
    g2 = pd.to_numeric(a[1], errors="coerce").values if a.shape[1] > 1 else g1
    dp = pd.to_numeric(sp[1], errors="coerce").fillna(0).values
    out = dict(g1=g1, g2=g2, dp=dp)
    for k, j in (("ad", 2), ("adf", 3), ("adr", 4)):
        m = np.zeros((len(col), nall), dtype=np.int64)
        lst = sp[j].str.split(",")
        for r, v in enumerate(lst.values):
            for q, x in enumerate(v[:nall]):
                if x not in (".", ""):
                    m[r, q] = int(x)
        out[k] = m
    if sp.shape[1] > 5:
        out["sp"] = pd.to_numeric(sp[5], errors="coerce").fillna(0).values
        out["gq"] = pd.to_numeric(sp[6], errors="coerce").fillna(0).values
    return out


def boot_ci(num_blocks, den_blocks, rng_draws):
    """num/den arrays per block; rng_draws: (NBOOT, nblocks) counts. Returns (lo, hi)."""
    n = rng_draws @ num_blocks
    d = rng_draws @ den_blocks
    with np.errstate(invalid="ignore", divide="ignore"):
        r = n / d
    r = r[np.isfinite(r)]
    return (float(np.percentile(r, 2.5)), float(np.percentile(r, 97.5))) if len(r) else (np.nan, np.nan)


def main(cs2_only=False):
    fai = fai_offsets()
    off = dict(zip(fai.contig, fai.offset))
    G = int(fai.length.sum() + len(fai))
    V = load_tables("variants")
    V["g"] = V.chrom.map(off).astype(np.int64) + V.pos.astype(np.int64) - 1
    V["qual"] = pd.to_numeric(V.qual, errors="coerce")
    nuclear = np.load(MSK / "nuclear_acgt.npy")
    if cs2_only:
        sn = V[(V["type"] == "SNP") & (V.qual >= 20)]
        static = np.load(MSK / "static_callable.npy")
        sn = sn[nuclear[sn.g.values] & static[sn.g.values]]  # single-copy, unique-k-mer positions only
        (GW / "cs2").mkdir(exist_ok=True)
        f = GW / "cs2/sites.tsv"
        sn.assign(al=sn.ref + "," + sn.alt)[["chrom", "pos", "al"]].to_csv(f, sep="\t", index=False, header=False)
        subprocess.run(f"{E}/bgzip -f {f} && {E}/tabix -f -s1 -b2 -e2 {f}.gz", shell=True, check=True)
        print("CS2 sites", len(sn))
        return

    dp = np.load(TAB / "dp_cs1.npy", mmap_mode="r")
    host = np.load(MSK / "host_like.npy")
    numt = np.load(MSK / "numt.npy")
    wsingle = np.load(MSK / "window_single.npy")
    mapp = np.load(MSK / "mapp74_100.npy")
    static = np.load(MSK / "static_callable.npy")
    sclass = np.load(MSK / "siteclass.npy")
    ff = np.load(MSK / "fourfold.npy")

    # ---- mpileup-DP single-copy baseline ----
    T = pd.read_csv(RES / "targets.tsv", sep="\t", usecols=["class", "feature_type", "contig", "blocks"],
                    low_memory=False)
    B = T[(T["class"] == "busco10_single") & (T.feature_type == "CDS_union")]
    bmask = np.zeros(G, bool)
    for c, bl in zip(B.contig, B.blocks):
        for p in str(bl).split(";"):
            a, b = (int(x) for x in p.split("-"))
            bmask[off[c] + a:off[c] + b] = True
    bmask &= nuclear
    base = {}
    win = {}
    for i, s in enumerate(S):
        d = np.asarray(dp[i][bmask])
        base[s] = float(np.median(d))
        lo, hi = max(MIN_DP_ABS, int(np.ceil(0.5 * base[s]))), int(np.floor(1.5 * base[s]))
        win[s] = (lo, hi)
        print(s, "mpileup baseline", base[s], "window", lo, hi, flush=True)

    # ---- indel proximity ----
    I = V[(V["type"] == "INDEL") & (V.qual >= INDEL_QUAL)]
    near = np.zeros(G + 10, bool)
    st = (I.g.values - INDEL_DIST).clip(0)
    en = I.g.values + I.ref.str.len().values + INDEL_DIST
    dd = np.zeros(G + 12, np.int32)
    np.add.at(dd, st, 1)
    np.add.at(dd, en, -1)
    near = np.cumsum(dd)[:G] > 0

    # ---- SNV parsing ----
    SNV = V[V["type"] == "SNP"].copy().reset_index(drop=True)
    SNV["nall"] = SNV.alt.str.count(",") + 2
    nmax = int(SNV.nall.max())
    F = {s: parse_fmt(SNV[s], nmax) for s in S}
    SNV["MQBZ"] = pd.to_numeric(SNV.MQBZ.replace(".", np.nan), errors="coerce")
    g = SNV.g.values
    site_q = SNV.qual.values >= QUAL_MIN
    site_mq = ~(SNV.MQBZ.values < MQBZ_MIN)  # NaN passes (no alt-vs-ref MQ contrast computable)
    site_pass = site_q & site_mq

    def in_win(i, pos):
        lo, hi = win[S[i]]
        d = np.asarray(dp[i][pos])
        return (d >= lo) & (d <= hi)

    # per-sample classes at SNV records
    cls = {}
    for i, s in enumerate(S):
        f = F[s]
        g1, g2 = f["g1"], f["g2"]
        nonref = (np.nan_to_num(g1, nan=0) > 0) | (np.nan_to_num(g2, nan=0) > 0)
        miss = np.isnan(g1) | np.isnan(g2)
        ad, adf, adr = f["ad"], f["adf"], f["adr"]
        tot = ad.sum(1).clip(1)
        rows = np.arange(len(SNV))
        a1 = np.nan_to_num(g1, nan=0).astype(int).clip(0, nmax - 1)
        a2 = np.nan_to_num(g2, nan=0).astype(int).clip(0, nmax - 1)
        c1, c2 = ad[rows, a1], ad[rows, a2]
        het_gt = (~miss) & (a1 != a2)
        minor = np.minimum(c1, c2) / tot
        strands = (adf[rows, a1] >= 1) & (adr[rows, a1] >= 1) & (adf[rows, a2] >= 1) & (adr[rows, a2] >= 1)
        het = het_gt & (f["gq"] >= GQ_MIN) & (minor >= AB_MIN) & strands & (f["sp"] <= SP_MAX)
        homalt = (~miss) & (a1 == a2) & (a1 > 0) & (f["gq"] >= GQ_MIN) & (ad[:, 0] / tot <= HOMALT_REF_MAX)
        homref = (~miss) & (a1 == 0) & (a2 == 0)
        c = np.full(len(SNV), "fail", dtype=object)
        c[homref] = "hom_ref"
        c[het & site_pass] = "het"
        c[homalt & site_pass] = "hom_alt"
        # sites failing site filters: non-ref genotypes -> fail (removed), 0/0 stays hom_ref
        c[(~site_pass) & nonref] = "fail"
        cls[s] = dict(c=c, het_gt=het_gt, nonref=nonref, minor=minor, strands=strands, ad=ad, tot=tot)

    # ---- callable masks ----
    base_mask = static & ~near
    callable_ = {}
    removed = {}
    for i, s in enumerate(S):
        lo, hi = win[s]
        d = np.asarray(dp[i])
        m = base_mask & (d >= lo) & (d <= hi)
        rem = g[(cls[s]["c"] == "fail")]
        removed[s] = int(m[rem].sum())
        m[rem] = False
        callable_[s] = m
        print(s, "callable", int(m.sum()), "removed fail", removed[s], flush=True)
    joint = callable_[S[0]] & callable_[S[1]] & callable_[S[2]]
    # callable masks as BED (0-based, half-open) for independent re-derivation
    for lab, m in list(callable_.items()) + [("joint_all3", joint), ("static_mask", static)]:
        write_bed(m, fai, GW / f"callable_{lab}.bed.gz")

    # ---- filter cascade table ----
    casc = []
    steps = [("nuclear_ACGT", nuclear), ("not_host_like_contig", nuclear & ~host),
             ("not_NUMT", nuclear & ~host & ~numt),
             ("window_ratio_lt1.5_all3", nuclear & ~host & ~numt & wsingle),
             ("kmer74_unique", nuclear & ~host & ~numt & wsingle & mapp),
             ("gt5bp_from_indel", base_mask)]
    for lab, m in steps:
        snv_in = m[g]
        casc.append(dict(level="bp_mask", step=lab, sample="all", bp=int(m.sum()),
                         snv_records_any_qual=int(snv_in.sum()),
                         snv_records_qual30=int((snv_in & site_q).sum()),
                         snv_records_site_pass=int((snv_in & site_pass).sum())))
    for i, s in enumerate(S):
        lo, hi = win[s]
        d = np.asarray(dp[i])
        m = base_mask & (d >= lo) & (d <= hi)
        casc.append(dict(level="bp_mask", step=f"depth_window_{lo}-{hi}", sample=s, bp=int(m.sum()),
                         snv_records_any_qual=int(m[g].sum()), snv_records_qual30=int((m[g] & site_q).sum()),
                         snv_records_site_pass=int((m[g] & site_pass).sum())))
        casc.append(dict(level="bp_mask", step="minus_positions_with_failed_nonref_genotype", sample=s,
                         bp=int(callable_[s].sum()), snv_records_any_qual=np.nan, snv_records_qual30=np.nan,
                         snv_records_site_pass=np.nan))
        inm = m[g]
        c = cls[s]
        for lab, sel in [("nonref_GT_any_qual", c["nonref"]), ("nonref_GT_qual30", c["nonref"] & site_q),
                         ("nonref_GT_qual30_MQBZ", c["nonref"] & site_pass),
                         ("het_GT_site_pass", c["het_gt"] & site_pass),
                         ("het_GT_GQ20", c["het_gt"] & site_pass & (F[s]["gq"] >= GQ_MIN)),
                         ("het_GT_GQ20_AB0.2-0.8", c["het_gt"] & site_pass & (F[s]["gq"] >= GQ_MIN) & (c["minor"] >= AB_MIN)),
                         ("het_GT_GQ20_AB_both_strands", c["het_gt"] & site_pass & (F[s]["gq"] >= GQ_MIN) & (c["minor"] >= AB_MIN) & c["strands"]),
                         ("het_final_SP<=30", c["c"] == "het"),
                         ("homalt_GT_site_pass", site_pass & c["nonref"] & ~c["het_gt"]),
                         ("homalt_final", c["c"] == "hom_alt")]:
            casc.append(dict(level="sample_genotypes_in_depth_window", step=lab, sample=s, bp=np.nan,
                             snv_records_any_qual=int((inm & sel).sum()), snv_records_qual30=np.nan,
                             snv_records_site_pass=np.nan))
        casc.append(dict(level="sample_genotypes_in_callable", step="het_final", sample=s, bp=int(callable_[s].sum()),
                         snv_records_any_qual=int((callable_[s][g] & (c["c"] == "het")).sum()),
                         snv_records_qual30=np.nan, snv_records_site_pass=np.nan))
        casc.append(dict(level="sample_genotypes_in_callable", step="hom_alt_final", sample=s,
                         bp=int(callable_[s].sum()),
                         snv_records_any_qual=int((callable_[s][g] & (c["c"] == "hom_alt")).sum()),
                         snv_records_qual30=np.nan, snv_records_site_pass=np.nan))
    casc.append(dict(level="bp_mask", step="joint_callable_all3", sample="joint", bp=int(joint.sum()),
                     snv_records_any_qual=int(joint[g].sum()), snv_records_qual30=int((joint[g] & site_q).sum()),
                     snv_records_site_pass=int((joint[g] & site_pass).sum())))
    pd.DataFrame(casc).to_csv(RES / "variant_filter_cascade.tsv", sep="\t", index=False)

    cg = [dict(sample=s, isolate=LAB[s], mpileup_baseline_DP=base[s], depth_window=f"{win[s][0]}-{win[s][1]}",
               callable_bp=int(callable_[s].sum()), static_mask_bp=int(static.sum()),
               frac_of_nuclear_assembly=float(callable_[s].sum() / nuclear.sum())) for s in S]
    for i, j in PAIRS:
        m = callable_[S[i]] & callable_[S[j]]
        cg.append(dict(sample=f"{S[i]}&{S[j]}", isolate="joint pair", callable_bp=int(m.sum()),
                       static_mask_bp=int(static.sum()), frac_of_nuclear_assembly=float(m.sum() / nuclear.sum())))
    cg.append(dict(sample="joint_all3", isolate="joint", callable_bp=int(joint.sum()), static_mask_bp=int(static.sum()),
                   frac_of_nuclear_assembly=float(joint.sum() / nuclear.sum())))
    pd.DataFrame(cg).to_csv(RES / "callable_genome.tsv", sep="\t", index=False)

    # ---- blocks ----
    contig_idx = np.zeros(G, np.int32)
    for k, (o, L) in enumerate(zip(fai.offset.values, fai.length.values)):
        contig_idx[o:o + L + 1] = k
    pos_in = np.arange(G, dtype=np.int64) - fai.offset.values[contig_idx]
    blk = (contig_idx.astype(np.int64) * 100000 + pos_in // 100000)
    ub, blk = np.unique(blk, return_inverse=True)
    blk = blk.astype(np.int32)
    del pos_in
    nb = len(ub)
    rng = np.random.default_rng(SEED)
    draws = np.stack([np.bincount(rng.integers(0, nb, nb), minlength=nb) for _ in range(NBOOT)]).astype(np.float64)
    print("blocks", nb, flush=True)

    rows = []

    def add(stat, sample, cls_, num_sites_pos, num_w, den_mask, note=""):
        den_b = np.bincount(blk[den_mask], minlength=nb).astype(float)
        num_b = np.bincount(blk[num_sites_pos], weights=num_w, minlength=nb)
        den = den_b.sum()
        val = num_b.sum() / den if den else np.nan
        lo, hi = boot_ci(num_b, den_b, draws)
        rows.append(dict(statistic=stat, sample=sample, site_class=cls_, numerator=float(num_b.sum()),
                         callable_bp=int(den), per_kb=val * 1e3, ci95_lo_per_kb=lo * 1e3, ci95_hi_per_kb=hi * 1e3,
                         per_bp=val, note=note))

    classmasks = {"all": None}
    for k, lab in CLASSES.items():
        classmasks[lab] = sclass == k
    classmasks["fourfold_degenerate"] = ff

    # per-sample
    for i, s in enumerate(S):
        c = cls[s]["c"]
        m = callable_[s]
        inm = m[g]
        for clab, cm in classmasks.items():
            mm = m if cm is None else (m & cm)
            sel_c = inm if cm is None else (inm & cm[g])
            for stat, sel in (("het_SNV", c == "het"), ("hom_alt_SNV", c == "hom_alt")):
                ss = sel_c & sel
                add(stat, s, clab, g[ss], np.ones(ss.sum()), mm,
                    "hom_alt in SRR524725 (same isolate as the reference) = reference consensus errors or "
                    "minority-haplotype consensus" if (stat == "hom_alt_SNV" and i == 0) else "")
        # allele-count pi
        ad, tot = cls[s]["ad"], cls[s]["tot"]
        p = ad / tot[:, None]
        n = tot.astype(float)
        pis = np.where(n > 1, n / (n - 1) * (1 - (p ** 2).sum(1)), 0.0)
        ss = inm & site_pass
        add("pi_allele_counts", s, "all", g[ss], pis[ss], m, "sites passing site filters; from FORMAT/AD")
        # het sensitivity (binomial, k>=3 of the non-ref allele, AB>=0.2 on both sides)
        lo, hi = win[s]
        d = np.asarray(dp[i][m])
        dh = np.bincount(d, minlength=hi + 1)[lo:hi + 1].astype(float)
        sens = 0.0
        for dv, w in zip(range(lo, hi + 1), dh):
            k = np.arange(dv + 1)
            pk = binom.pmf(k, dv, 0.5)
            ok = (k >= 3) & (np.minimum(k, dv - k) / dv >= AB_MIN)
            sens += w * pk[ok].sum()
        sens /= dh.sum()
        rows.append(dict(statistic="het_detection_sensitivity_binomial", sample=s, site_class="all",
                         per_bp=sens, note="P(true diploid het passes alt>=3 and AB 0.2-0.8) averaged over the "
                                           "sample's callable depth distribution; strand/SP/QUAL not modelled"))
    # indels per sample (QUAL>=30, static & window; counted, not used for denominators beyond proximity masking)
    IND = V[(V["type"] == "INDEL") & (V.qual >= QUAL_MIN)].copy().reset_index(drop=True)
    IND["nall"] = IND.alt.str.count(",") + 2
    gI = IND.g.values
    indrows = []
    for i, s in enumerate(S):
        f = parse_fmt(IND[s], int(IND.nall.max()))
        g1, g2 = np.nan_to_num(f["g1"], nan=-1), np.nan_to_num(f["g2"], nan=-1)
        lo, hi = win[s]
        dI = np.asarray(dp[i][gI])  # depth at the anchor base
        inm = static[gI] & (dI >= lo) & (dI <= hi)
        het = inm & (g1 != g2) & (g1 >= 0) & (f["gq"] >= GQ_MIN)
        hom = inm & (g1 == g2) & (g1 > 0) & (f["gq"] >= GQ_MIN)
        den = int((static & (np.asarray(dp[i]) >= lo) & (np.asarray(dp[i]) <= hi)).sum())
        for stat, sel in (("het_indel", het), ("hom_alt_indel", hom)):
            add(stat, s, "all", gI[sel], np.ones(sel.sum()), static & (np.asarray(dp[i]) >= lo) & (np.asarray(dp[i]) <= hi),
                "indels QUAL>=30, GQ>=20, anchor base in static mask & depth window; denominator = static & depth "
                "window (no indel-proximity mask); homopolymer-length errors not removed")
        IND[s + "_class"] = np.where(het, "het", np.where(hom, "hom_alt", np.where(inm, "other_or_ref", "not_callable")))
    IND[IND[[s + "_class" for s in S]].ne("not_callable").any(axis=1)].drop(columns=["g"]).to_csv(
        TAB / "indels_callable.tsv.gz", sep="\t", index=False)

    # pairwise
    pair_rows = []
    for i, j in PAIRS:
        si, sj = S[i], S[j]
        m = callable_[si] & callable_[sj]
        inm = m[g]
        ci, cj = cls[si]["c"], cls[sj]["c"]
        a1i, a2i = np.nan_to_num(F[si]["g1"], nan=-1), np.nan_to_num(F[si]["g2"], nan=-1)
        a1j, a2j = np.nan_to_num(F[sj]["g1"], nan=-1), np.nan_to_num(F[sj]["g2"], nan=-1)
        homi = (ci == "hom_ref") | (ci == "hom_alt")
        homj = (cj == "hom_ref") | (cj == "hom_alt")
        fixed = inm & homi & homj & (a1i != a1j)
        lab = f"{si}|{sj}"
        add("fixed_difference_opposite_homozygotes", lab, "all", g[fixed], np.ones(fixed.sum()), m)
        for clab in ("CDS", "intron", "intergenic", "fourfold_degenerate"):
            cm = classmasks[clab]
            ss = fixed & cm[g]
            add("fixed_difference_opposite_homozygotes", lab, clab, g[ss], np.ones(ss.sum()), m & cm)
        hi_ = inm & (ci == "het")
        hj_ = inm & (cj == "het")
        shared = hi_ & hj_ & (a1i == a1j) & (a2i == a2j)
        add("het_shared_same_alleles", lab, "all", g[shared], np.ones(shared.sum()), m)
        add(f"het_private_{si}", lab, "all", g[hi_ & ~hj_], np.ones((hi_ & ~hj_).sum()), m)
        add(f"het_private_{sj}", lab, "all", g[hj_ & ~hi_], np.ones((hj_ & ~hi_).sum()), m)
        # het in one, hom in the other (discordant het/hom)
        d1 = inm & (ci == "het") & homj
        d2 = inm & (cj == "het") & homi
        add("het_vs_hom_discordant", lab, "all", g[d1 | d2], np.ones((d1 | d2).sum()), m)
        # allele-count dxy / pi on joint set
        adi, adj = cls[si]["ad"], cls[sj]["ad"]
        pi_ = adi / cls[si]["tot"][:, None]
        pj_ = adj / cls[sj]["tot"][:, None]
        dxy = 1 - (pi_ * pj_).sum(1)
        ss = inm & site_pass
        add("dxy_allele_counts", lab, "all", g[ss], dxy[ss], m)
        for sk, adk in ((si, adi), (sj, adj)):
            n = adk.sum(1).astype(float)
            pk = adk / n.clip(1)[:, None]
            pis = np.where(n > 1, n / (n - 1) * (1 - (pk ** 2).sum(1)), 0.0)
            add(f"pi_allele_counts_on_joint_{sk}", lab, "all", g[ss], pis[ss], m)
        # allele-fraction correlation at shared het-looking sites (alt fraction of the first ALT)
        both = inm & site_pass & (cls[si]["nonref"] | cls[sj]["nonref"]) & ((ci == "het") | (cj == "het"))
        fi = adi[both, 1] / cls[si]["tot"][both]
        fj = adj[both, 1] / cls[sj]["tot"][both]
        r = float(np.corrcoef(fi, fj)[0, 1]) if both.sum() > 2 else np.nan
        pair_rows.append(dict(pair=lab, n_sites_het_in_either=int(both.sum()), pearson_r_alt_fraction=r,
                              mean_abs_diff_alt_fraction=float(np.mean(np.abs(fi - fj))) if both.sum() else np.nan))
    D = pd.DataFrame(rows)
    for pr in pair_rows:
        D = pd.concat([D, pd.DataFrame([dict(statistic="alt_fraction_correlation_at_het_sites", sample=pr["pair"],
                                             site_class="all", numerator=pr["n_sites_het_in_either"],
                                             per_bp=pr["pearson_r_alt_fraction"],
                                             note=f"Pearson r of first-ALT allele fraction at sites het in either "
                                                  f"sample (both callable); mean |diff| = {pr['mean_abs_diff_alt_fraction']:.3f}")])])
    # da
    for i, j in PAIRS:
        lab = f"{S[i]}|{S[j]}"
        dx = D[(D.statistic == "dxy_allele_counts") & (D["sample"] == lab)].per_bp.values[0]
        pa = D[(D.statistic == f"pi_allele_counts_on_joint_{S[i]}") & (D["sample"] == lab)].per_bp.values[0]
        pb = D[(D.statistic == f"pi_allele_counts_on_joint_{S[j]}") & (D["sample"] == lab)].per_bp.values[0]
        D = pd.concat([D, pd.DataFrame([dict(statistic="da_net_divergence", sample=lab, site_class="all",
                                             per_bp=dx - (pa + pb) / 2, per_kb=(dx - (pa + pb) / 2) * 1e3,
                                             note="dxy - mean within-sample pi (joint callable set); no CI")])])
    D.insert(1, "isolate", D["sample"].map(lambda x: " vs ".join(LAB.get(t, t) for t in str(x).split("|"))))
    D.to_csv(RES / "diversity_genomewide.tsv", sep="\t", index=False, float_format="%.6g")
    print(D[D.site_class == "all"][["statistic", "sample", "numerator", "callable_bp", "per_kb", "ci95_lo_per_kb",
                                    "ci95_hi_per_kb", "per_bp"]].to_string(), flush=True)

    # ---- genotype table ----
    out = SNV[["chrom", "pos", "ref", "alt", "qual", "MQBZ", "RPBZ", "SCBZ", "BQBZ"]].copy()
    out["site_pass"] = site_pass
    out["static_mask"] = static[g]
    out["indel_proximal"] = near[g]
    for i, s in enumerate(S):
        out[f"{s}_DP"] = np.asarray(dp[i][g])
        out[f"{s}_GT"] = SNV[s].str.split("|").str[0]
        out[f"{s}_AD"] = SNV[s].str.split("|").str[2]
        out[f"{s}_class"] = np.where(callable_[s][g], cls[s]["c"], np.where(cls[s]["c"] == "fail", "fail", "not_callable"))
        out[f"{s}_window_ratio_bin"] = np.load(MSK / f"winratio_{s}.npy", mmap_mode="r")[g]
    out["site_class"] = pd.Series(sclass[g]).map(CLASSES).values
    out["fourfold"] = ff[g]
    out.to_csv(TAB / "genotypes_snv_all.tsv.gz", sep="\t", index=False)
    keep = out[[f"{s}_class" for s in S]].isin(["het", "hom_alt", "hom_ref"]).any(axis=1) & out.site_pass & out.static_mask & ~out.indel_proximal
    out[keep].to_csv(TAB / "genotypes_snv_callable.tsv.gz", sep="\t", index=False)

    # ---- het density vs window depth ratio ----
    hv = []
    relaxed = nuclear & ~host & ~numt & ~near
    for i, s in enumerate(S):
        wr = np.load(MSK / f"winratio_{s}.npy")
        d = np.asarray(dp[i])
        c = cls[s]
        het_any = c["het_gt"] & site_q
        het_ab = het_any & (c["minor"] >= AB_MIN) & c["strands"]
        for mlab, mm in (("kmer74_unique", relaxed & mapp), ("no_mappability_filter", relaxed)):
            base_m = mm & (d >= MIN_DP_ABS)
            cnt_bp = np.bincount(wr[base_m], minlength=9)
            for slab, sel in (("het_GT_QUAL30_any_AB", het_any), ("het_GT_QUAL30_AB0.2-0.8_both_strands", het_ab)):
                pos = g[sel & base_m[g]]
                cnt = np.bincount(wr[pos], minlength=9)
                for k in range(1, 9):
                    hv.append(dict(sample=s, isolate=LAB[s], mappability_filter=mlab, het_definition=slab,
                                   window_ratio_bin=RATIO_LABELS[k], bp=int(cnt_bp[k]), het_sites=int(cnt[k]),
                                   het_per_kb=cnt[k] / cnt_bp[k] * 1e3 if cnt_bp[k] else np.nan))
        # coarse classes asked for
        for mlab, mm in (("kmer74_unique", relaxed & mapp),):
            base_m = mm & (d >= MIN_DP_ABS)
            for glab, codes in (("single_copy_0.5-1.5", [2, 3, 4]), ("ge1.5", [5, 6, 7, 8]), ("ge2", [6, 7, 8])):
                sel_bp = base_m & np.isin(wr, codes)
                pos = g[het_any & sel_bp[g]]
                hv.append(dict(sample=s, isolate=LAB[s], mappability_filter=mlab, het_definition="het_GT_QUAL30_any_AB",
                               window_ratio_bin=f"group:{glab}", bp=int(sel_bp.sum()), het_sites=len(pos),
                               het_per_kb=len(pos) / sel_bp.sum() * 1e3 if sel_bp.sum() else np.nan))
    pd.DataFrame(hv).to_csv(RES / "fig_het_vs_depth_data.tsv", sep="\t", index=False, float_format="%.5g")

    # ---- allele balance ----
    R = load_tables("rawalt")
    R["g"] = R.chrom.map(off).astype(np.int64) + R.pos.astype(np.int64) - 1
    R["nall"] = R.alt.str.count(",") + 2
    nm = int(R.nall.max())
    edges = np.round(np.arange(0, 1.0001, 0.05), 2)
    ab = []
    err = estimate_error_rates()
    gr = R.g.values
    for i, s in enumerate(S):
        f = parse_fmt("." + "|" + R[s], nm)  # prepend dummy GT so that fields line up: GT|DP|AD|ADF|ADR
        ad, adf, adr = f["ad"], f["adf"], f["adr"]
        # drop <*> (last allele) - its count is 0 by construction
        tot = ad.sum(1)
        nonref = ad[:, 1:]
        k = nonref.argmax(1) + 1
        rows_ = np.arange(len(R))
        alt = ad[rows_, k]
        bothstr = (adf[rows_, k] >= 1) & (adr[rows_, k] >= 1)
        m = callable_[s]
        inm = m[gr]
        frac = alt / np.maximum(tot, 1)
        lo, hi = win[s]
        d = np.asarray(dp[i][m])
        dh = np.bincount(d, minlength=hi + 1)[lo:hi + 1].astype(float)
        dvals = np.arange(lo, hi + 1)
        for minalt in (2, 3):
            sel = inm & (alt >= minalt) & bothstr
            h, _ = np.histogram(frac[sel], bins=edges)
            # expectation 1: true diploid hets, binomial(d, 0.5) over the sample's callable depth distribution,
            # scaled to the observed number of sites with allele fraction 0.3-0.7
            # expectation 2: sequencing errors with per-base rate e (one specific alt base: e/3, x3 bases)
            exp_het = np.zeros(len(edges) - 1)
            exp_err = np.zeros(len(edges) - 1)
            e = err.get(s, np.nan)
            for dv, w in zip(dvals, dh):
                kk = np.arange(minalt, dv + 1)
                fr = kk / dv
                bi = np.clip(np.digitize(fr, edges) - 1, 0, len(edges) - 2)
                np.add.at(exp_het, bi, w * binom.pmf(kk, dv, 0.5))
                if np.isfinite(e):
                    np.add.at(exp_err, bi, w * 3 * binom.pmf(kk, dv, e / 3))
            # scale het expectation (probability per het site) to the observed number at fraction 0.3-0.7
            pk = (edges[:-1] >= 0.3) & (edges[1:] <= 0.7)
            obs_peak = h[pk].sum()
            exp_het_scaled = exp_het / max(exp_het[pk].sum(), 1e-12) * obs_peak
            for b in range(len(edges) - 1):
                ab.append(dict(sample=s, isolate=LAB[s], site_set=f"raw_counts_callable_minalt{minalt}_both_strands",
                               bin_lo=edges[b], bin_hi=edges[b + 1], n_sites=int(h[b]),
                               expected_single_diploid_scaled=float(exp_het_scaled[b]),
                               expected_seq_errors=float(exp_err[b]), error_rate_used=e,
                               callable_bp=int(m.sum())))
        # called hets (diploid caller, after filters, and before the AB filter)
        for lab_, sel in (("called_het_final", cls[s]["c"] == "het"),
                          ("called_het_GT_QUAL30_noABfilter", cls[s]["het_gt"] & site_q)):
            ss = (callable_[s][g] & sel) if lab_ == "called_het_final" else (base_mask[g] & sel & in_win(i, g))
            adx = cls[s]["ad"][ss]
            fr = np.sort(adx, axis=1)[:, -2] / cls[s]["tot"][ss]  # second-largest allele fraction
            h, _ = np.histogram(fr, bins=edges)
            for b in range(len(edges) - 1):
                ab.append(dict(sample=s, isolate=LAB[s], site_set=lab_ + "_minor_allele_fraction", bin_lo=edges[b],
                               bin_hi=edges[b + 1], n_sites=int(h[b]), expected_single_diploid_scaled=np.nan,
                               expected_seq_errors=np.nan, error_rate_used=np.nan, callable_bp=int(callable_[s].sum())))
    pd.DataFrame(ab).to_csv(RES / "fig_allele_balance_data.tsv", sep="\t", index=False, float_format="%.5g")

    # ---- replication of allele-fraction classes between runs (pool vs artefact test) ----
    # allele = the most frequent non-reference allele summed over the three runs; a site of run s in class X
    # (alt reads >= 3 on both strands, fraction in X, s callable) is 'replicated' in run t when t is callable and
    # has >= 2 reads of the same allele. Alleles private to one pooled sample (true within-sample variation)
    # are expected to replicate only in a library of the same material; PSVs/systematic errors replicate in all.
    cnt = {}
    for s in S:
        f = parse_fmt("." + "|" + R[s], nm)
        cnt[s] = f
    tot_alt = sum(cnt[s]["ad"][:, 1:] for s in S)
    kk = tot_alt.argmax(1) + 1
    rr = np.arange(len(R))
    info = {}
    for i, s in enumerate(S):
        ad = cnt[s]["ad"]
        n = ad.sum(1)
        a = ad[rr, kk]
        info[s] = dict(a=a, fr=a / np.maximum(n, 1), both=(cnt[s]["adf"][rr, kk] >= 1) & (cnt[s]["adr"][rr, kk] >= 1),
                       call=callable_[s][gr])
    rep = []
    for s in S:
        x = info[s]
        for lab, (flo, fhi) in {"0.05-0.25": (0.05, 0.25), "0.25-0.75": (0.25, 0.75), ">=0.9": (0.9, 1.01)}.items():
            sel = x["call"] & (x["a"] >= 3) & x["both"] & (x["fr"] >= flo) & (x["fr"] < fhi)
            for t in S:
                if t == s:
                    continue
                y = info[t]
                c = sel & y["call"]
                pres = c & (y["a"] >= 2)
                rep.append(dict(sample=s, isolate=LAB[s], allele_fraction_class=lab, n_sites=int(sel.sum()),
                                other_run=t, other_isolate=LAB[t], n_callable_in_other=int(c.sum()),
                                n_other_ge2_reads_same_allele=int(pres.sum()),
                                frac_replicated=pres.sum() / max(c.sum(), 1),
                                median_fraction_in_other=float(np.median(y["fr"][pres])) if pres.sum() else np.nan))
    pd.DataFrame(rep).to_csv(RES / "allele_fraction_replication.tsv", sep="\t", index=False, float_format="%.4g")
    print(pd.DataFrame(rep).to_string(), flush=True)
    print("done", flush=True)


def write_bed(mask, fai, path):
    d = np.diff(np.concatenate([[0], mask.view(np.int8), [0]]))
    st, en = np.where(d == 1)[0], np.where(d == -1)[0]
    ci = np.searchsorted(fai.offset.values, st, side="right") - 1
    o = fai.offset.values[ci]
    df = pd.DataFrame(dict(c=fai.contig.values[ci], s=st - o, e=en - o))
    df.to_csv(path, sep="\t", header=False, index=False, compression="gzip")


def estimate_error_rates():
    """Per-sample high-quality mismatch rate at callable positions without any ALT record, from a raw mpileup of
    three contigs (no calling). Written to tables/error_rate_estimate.tsv."""
    f = TAB / "error_rate_estimate.tsv"
    if f.exists():
        d = pd.read_csv(f, sep="\t")
        return dict(zip(d["sample"], d.error_rate))
    fai = fai_offsets()
    off = dict(zip(fai.contig, fai.offset))
    static = np.load(MSK / "static_callable.npy", mmap_mode="r")
    V = load_tables("variants")
    vg = set((V.chrom.map(off).astype(np.int64) + V.pos.astype(np.int64) - 1).tolist())
    regs = ["pathogen_TSM_contig_00010", "pathogen_TSM_contig_00100", "pathogen_TSM_contig_01000"]
    cmd = [str(E / "bcftools"), "mpileup", "-f", str(REPO / "data/reads/ref/tsol_wbps_mt.fa"), "-r", ",".join(regs),
           "-A", "-q", "20", "-Q", "20", "-d", "1000", "-I", "-a", "FORMAT/AD", "-Ou"] + \
          [str(REPO / f"data/reads/bam/{s}.bam") for s in S]
    p1 = subprocess.Popen(cmd, stdout=subprocess.PIPE, stderr=subprocess.DEVNULL)
    p2 = subprocess.run([str(E / "bcftools"), "query", "-f", "%CHROM\t%POS[\t%AD]\n"], stdin=p1.stdout,
                        capture_output=True, text=True)
    tot = np.zeros(3)
    mis = np.zeros(3)
    nsite = 0
    for line in p2.stdout.splitlines():
        x = line.split("\t")
        gg = off[x[0]] + int(x[1]) - 1
        if not static[gg] or gg in vg:
            continue
        nsite += 1
        for k in range(3):
            a = [int(v) for v in x[2 + k].split(",") if v != "."]
            tot[k] += sum(a)
            mis[k] += sum(a[1:])
    d = pd.DataFrame(dict(sample=S, error_rate=mis / tot, bases=tot, mismatches=mis, sites=nsite,
                          contigs=",".join(regs)))
    d.to_csv(f, sep="\t", index=False)
    print(d, flush=True)
    return dict(zip(d["sample"], d.error_rate))


if __name__ == "__main__":
    main(cs2_only="--cs2-sites" in sys.argv)
