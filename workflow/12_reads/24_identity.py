"""24_identity.py (agent C1) -- sample identity / provenance tests from the genome-wide call sets.

Inputs: data/reads/variants/genomewide/tables/genotypes_snv_all.tsv.gz (23_diversity.py; CS1 per-sample classes),
        data/reads/variants/genomewide/cs2/cs2.bcf (26_call_454.sh; allele counts of 6 runs at CS1 sites),
        data/reads/variants/identity/<asm>.vs_wbps.paf.gz (24_align_assemblies.sh).
Outputs: results/read_based/sample_identity.tsv (long table: test, comparison, site_set, metric, value, n, note)
         data/reads/variants/identity/identity_sites.tsv.gz (every site used, with run alleles and assembly bases)

(a) Illumina pairs: genotype concordance at jointly callable sites (both runs callable, site filters passed).
    454 runs (allele presence only): at site sets defined by the Illumina genotypes, count reads carrying each of
    the two alleles; a site is scored when the 454 run has >= MIN454 reads of the two alleles together.
(b) Assemblies: base of tsol_mex / tsol_hua / tsol_pun at each site, from minimap2 asm5 alignments to WBPS, used
    only where exactly ONE alignment covers the reference position and that alignment has MAPQ >= 20
    (1-to-1 on the reference side; with --secondary=no each query segment has one placement).
"""
from __future__ import annotations

import gzip
import re
import importlib.util
import subprocess
from collections import defaultdict
from pathlib import Path

import numpy as np
import pandas as pd

REPO = Path(__file__).resolve().parents[2]
_es = importlib.util.spec_from_file_location("_env", Path(__file__).with_name("_env.py"))
_env = importlib.util.module_from_spec(_es)
_es.loader.exec_module(_env)  # ENVBIN; override: ADHESOME_READS_BIN
E = Path(_env.ENVBIN)
GW = REPO / "data/reads/variants/genomewide"
IDD = REPO / "data/reads/variants/identity"
RES = REPO / "results/read_based"
S = ["SRR524725", "SRR646564", "SRR650708"]
S454 = ["SRR522868", "SRR522869", "SRR644531"]
LAB = {"SRR524725": "Mexico TsM Illumina", "SRR646564": "Peru HiSeq PE ('Huancayo')",
       "SRR650708": "Peru HiSeq mate-pair ('Puno' title)", "SRR522868": "Mexico TsM 454 GS20",
       "SRR522869": "Mexico TsM 454 Titanium", "SRR644531": "Peru 454 ('Huancayo' title; human DNA only)"}
ASM = {"tsol_mex": "GCA_001870725.1 Mexico TsM", "tsol_hua": "GCA_002082475.1 'Huancayo' SAMN01840458",
       "tsol_pun": "GCA_002221735.1 'Puno/Huancayo' SAMN03144737"}
MIN454 = 2
MAPQ_MIN = 20


def load_cs2():
    fmt = "%CHROM\t%POS\t%REF\t%ALT[\t%AD]\n"
    out = subprocess.run([str(E / "bcftools"), "query", "-f", fmt, str(GW / "cs2/cs2.bcf")], capture_output=True,
                         text=True, check=True).stdout
    rows = [l.split("\t") for l in out.splitlines()]
    names = subprocess.run([str(E / "bcftools"), "query", "-l", str(GW / "cs2/cs2.bcf")], capture_output=True,
                           text=True, check=True).stdout.split()
    D = pd.DataFrame(rows, columns=["chrom", "pos", "ref", "alt"] + names)
    D["pos"] = D.pos.astype(int)
    return D, names


def ad_of(col, allele_idx):
    """count of allele index in 'a,b,c' strings (missing -> 0)."""
    out = np.zeros(len(col), dtype=int)
    for i, (v, k) in enumerate(zip(col.values, allele_idx)):
        p = v.split(",")
        if k < len(p) and p[k] not in (".", ""):
            out[i] = int(p[k])
    return out


def assembly_bases(sites: pd.DataFrame, asm: str):
    """sites: chrom,pos (1-based). Returns array of query bases ('A','C','G','T','-' deletion,'N') or '' when the
    position is not covered by exactly one alignment with MAPQ >= MAPQ_MIN; plus coverage count."""
    by = defaultdict(list)
    for i, (c, p) in enumerate(zip(sites.chrom.values, sites.pos.values)):
        by[c].append((p - 1, i))
    for c in by:
        by[c].sort()
    alns = defaultdict(list)
    with gzip.open(IDD / f"{asm}.vs_wbps.paf.gz", "rt") as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            t, ts, te, mq = f[5], int(f[7]), int(f[8]), int(f[11])
            if t not in by:
                continue
            cs = next((x[5:] for x in f[12:] if x.startswith("cs:Z:")), None)
            alns[t].append((ts, te, mq, cs))
    base = np.array([""] * len(sites), dtype=object)
    cov = np.zeros(len(sites), dtype=int)
    tok = re.compile(r"(:[0-9]+|\*[a-z][a-z]|[=][A-Za-z]+|\+[a-z]+|\-[a-z]+|\~[a-z]{2}[0-9]+[a-z]{2})")
    for c, lst in by.items():
        pos = np.array([p for p, _ in lst])
        idx = np.array([i for _, i in lst])
        for ts, te, mq, cs in alns.get(c, []):
            a, b = np.searchsorted(pos, ts), np.searchsorted(pos, te)
            if a == b:
                continue
            cov[idx[a:b]] += 1
            if mq < MAPQ_MIN or cs is None:
                continue
            want = dict(zip(pos[a:b].tolist(), idx[a:b].tolist()))
            r = ts
            for op in tok.findall(cs):
                if op[0] == ":":
                    n = int(op[1:])
                    for p in [q for q in want if r <= q < r + n]:
                        base[want.pop(p)] = "REF"
                    r += n
                elif op[0] == "*":
                    if r in want:
                        base[want.pop(r)] = op[2].upper()
                    r += 1
                elif op[0] == "-":
                    n = len(op) - 1
                    for p in [q for q in want if r <= q < r + n]:
                        base[want.pop(p)] = "-"
                    r += n
                elif op[0] == "+":
                    pass
                if not want:
                    break
    base[cov != 1] = ""
    return base, cov


def main():
    G = pd.read_csv(GW / "tables/genotypes_snv_all.tsv.gz", sep="\t", low_memory=False)
    G = G[G.site_pass & G.static_mask & ~G.indel_proximal].copy()
    G = G[~G.alt.str.contains(",")].copy()  # biallelic only for identity tests
    C2, names = load_cs2()
    C2 = C2.rename(columns={"alt": "alt_cs2", "ref": "ref_cs2"})
    G = G.merge(C2[["chrom", "pos", "ref_cs2", "alt_cs2"] + S454].rename(columns={k: k + "_AD" for k in S454}),
                on=["chrom", "pos"], how="left")
    # CS2 records whose ALT was dropped by the constrained caller ('.') carry only the REF count: alt reads unknown
    # -> such sites are excluded from the 454 tests (AD set to '0,0').
    bad = (G.alt_cs2 != G.alt) | (G.ref_cs2 != G.ref)
    print("CS2 sites without the CS1 ALT allele (excluded from 454 tests):", int(bad.sum()), "of", len(G))
    for s in S454:
        G.loc[bad, s + "_AD"] = "0,0"
        G[s + "_AD"] = G[s + "_AD"].fillna("0,0")
        G[s + "_ref"] = ad_of(G[s + "_AD"], [0] * len(G))
        G[s + "_alt"] = ad_of(G[s + "_AD"], [1] * len(G))
    cl = {s: G[s + "_class"].values for s in S}
    call = {s: np.isin(cl[s], ["hom_ref", "het", "hom_alt"]) for s in S}
    rows = []

    def rec(test, comp, site_set, metric, value, n=np.nan, note=""):
        rows.append(dict(test=test, comparison=comp, site_set=site_set, metric=metric, value=value, n_sites=n,
                         note=note))

    # ---- (a1) Illumina pairwise concordance ----
    div = pd.read_csv(RES / "diversity_genomewide.tsv", sep="\t")
    for i, j in [(0, 1), (0, 2), (1, 2)]:
        a, b = S[i], S[j]
        comp = f"{a} vs {b}"
        both = call[a] & call[b]
        nonref = both & ((cl[a] != "hom_ref") | (cl[b] != "hom_ref"))
        same = nonref & (cl[a] == cl[b])
        opp = both & (((cl[a] == "hom_ref") & (cl[b] == "hom_alt")) | ((cl[a] == "hom_alt") & (cl[b] == "hom_ref")))
        hh = both & (((cl[a] == "het") & (cl[b] != "het")) | ((cl[b] == "het") & (cl[a] != "het")))
        jb = div[(div.statistic == "fixed_difference_opposite_homozygotes") & (div["sample"] == f"{a}|{b}") &
                 (div.site_class == "all")].iloc[0]
        rec("a_illumina_pairs", comp, "jointly callable", "joint_callable_bp", jb.callable_bp)
        rec("a_illumina_pairs", comp, "jointly callable", "opposite_homozygotes_per_kb", jb.per_kb, jb.numerator,
            f"95% block-bootstrap CI {jb.ci95_lo_per_kb:.4f}-{jb.ci95_hi_per_kb:.4f}")
        rec("a_illumina_pairs", comp, "sites non-ref in either run", "genotype_concordance", same.sum() / max(nonref.sum(), 1),
            int(nonref.sum()), "identical class (het/het or hom_alt/hom_alt) / sites non-ref in either")
        rec("a_illumina_pairs", comp, "sites non-ref in either run", "opposite_homozygotes", int(opp.sum()), int(nonref.sum()))
        rec("a_illumina_pairs", comp, "sites non-ref in either run", "het_vs_hom_discordant", int(hh.sum()), int(nonref.sum()))
        hetA = both & (cl[a] == "het")
        hetB = both & (cl[b] == "het")
        rec("a_illumina_pairs", comp, f"hets of {a}", f"fraction_also_het_in_{b}", (hetA & hetB).sum() / max(hetA.sum(), 1), int(hetA.sum()))
        rec("a_illumina_pairs", comp, f"hets of {b}", f"fraction_also_het_in_{a}", (hetA & hetB).sum() / max(hetB.sum(), 1), int(hetB.sum()))
        homaltA = both & (cl[a] == "hom_alt")
        rec("a_illumina_pairs", comp, f"hom_alt of {a}", f"fraction_hom_alt_in_{b}", (homaltA & (cl[b] == "hom_alt")).sum() / max(homaltA.sum(), 1), int(homaltA.sum()))
        for k in ("alt_fraction_correlation_at_het_sites", "dxy_allele_counts", "da_net_divergence"):
            x = div[(div.statistic == k) & (div["sample"] == f"{a}|{b}")]
            if len(x):
                x = x.iloc[0]
                rec("a_illumina_pairs", comp, "jointly callable", k, x.per_bp, x.numerator,
                    (f"per kb {x.per_kb:.4f}; CI {x.ci95_lo_per_kb:.4f}-{x.ci95_hi_per_kb:.4f}" if k == "dxy_allele_counts" else str(x.note)))

    # ---- (a2) 454 allele presence ----
    all3 = call["SRR524725"] & call["SRR646564"] & call["SRR650708"]
    mx, p1, p2 = cl["SRR524725"], cl["SRR646564"], cl["SRR650708"]
    sets = {
        "MX_homref__PE_homalt_both (fixed; ref = Mexico allele)": all3 & (mx == "hom_ref") & (p1 == "hom_alt") & (p2 == "hom_alt"),
        "MX_homalt__PE_homref_both (fixed; ref = Peru allele)": all3 & (mx == "hom_alt") & (p1 == "hom_ref") & (p2 == "hom_ref"),
        "all3_homalt (reference differs from all Illumina runs)": all3 & (mx == "hom_alt") & (p1 == "hom_alt") & (p2 == "hom_alt"),
        "MX_het_only (het in Mexico, hom_ref in both Peru)": all3 & (mx == "het") & (p1 == "hom_ref") & (p2 == "hom_ref"),
        "PE_het_both__MX_homref": all3 & (mx == "hom_ref") & (p1 == "het") & (p2 == "het"),
    }
    G["site_set"] = ""
    for k, m in sets.items():
        G.loc[m, "site_set"] = G.loc[m, "site_set"] + ";" + k
    for k, m in sets.items():
        rec("a_454_allele_presence", "Illumina defines the set", k, "n_sites", int(m.sum()), int(m.sum()))
        for s in S454:
            r, a = G[s + "_ref"].values[m], G[s + "_alt"].values[m]
            ok = (r + a) >= MIN454
            rec("a_454_allele_presence", s, k, f"sites_with_>={MIN454}_reads", int(ok.sum()), int(m.sum()))
            if ok.sum() == 0:
                continue
            rec("a_454_allele_presence", s, k, "frac_sites_only_ALT_reads", float(((a > 0) & (r == 0))[ok].mean()), int(ok.sum()))
            rec("a_454_allele_presence", s, k, "frac_sites_only_REF_reads", float(((r > 0) & (a == 0))[ok].mean()), int(ok.sum()))
            rec("a_454_allele_presence", s, k, "frac_sites_both_alleles", float(((r > 0) & (a > 0))[ok].mean()), int(ok.sum()))
            rec("a_454_allele_presence", s, k, "ALT_read_fraction_pooled", float(a[ok].sum() / (a[ok].sum() + r[ok].sum())), int(ok.sum()))
    # ---- (a3) admixture test: minor-allele reads at sites where two genotypes are known to differ ----
    # If a library were a pool containing the other genotype (Mexico Illumina / Peru Illumina / WBPS reference
    # genotype) at fraction f, a fraction ~f of its reads at these sites would carry the other allele.
    # Upper 95 % bound from the Poisson count of minor reads (expected background = sequencing error).
    from scipy.stats import chi2
    for k in ("MX_homref__PE_homalt_both (fixed; ref = Mexico allele)",
              "MX_homalt__PE_homref_both (fixed; ref = Peru allele)",
              "all3_homalt (reference differs from all Illumina runs)"):
        m = sets[k]
        for s in S + S454:
            if s in S:
                rr = G[s + "_AD"].str.split(",", expand=True).iloc[:, :2].fillna("0").astype(int).values
                r_, a_ = rr[m, 0], rr[m, 1]
                own_alt = (cl[s][m] == "hom_alt")
                maj = np.where(own_alt, a_, r_)
                mino = np.where(own_alt, r_, a_)
                tot, mn = maj.sum() + mino.sum(), mino.sum()
                rec("a_admixture_minor_reads", s, k, "minor_allele_read_fraction", mn / max(tot, 1), int(m.sum()),
                    f"minor reads {mn} of {tot}; Poisson upper 95% {chi2.ppf(0.975, 2 * (mn + 1)) / 2 / max(tot, 1):.2e}")
            else:
                r_, a_ = G[s + "_ref"].values[m], G[s + "_alt"].values[m]
                ok = (r_ + a_) >= MIN454
                both = ((r_ > 0) & (a_ > 0))[ok]
                rec("a_admixture_minor_reads", s, k, "frac_sites_with_both_alleles_(>=2_reads)", float(both.mean()) if ok.sum() else np.nan,
                    int(ok.sum()), f"mean reads per scored site {(r_ + a_)[ok].mean():.1f}; single homozygous genotype -> ~error rate only")
                rec("a_admixture_minor_reads", s, k, "ALT_read_fraction_pooled", float(a_[ok].sum() / max((a_ + r_)[ok].sum(), 1)), int(ok.sum()))

    # Peru Illumina libraries at sites where SRR644531 shows only the opposite allele (admixture with an
    # SRR644531-like genotype?)
    a644r, a644a = G["SRR644531_ref"].values, G["SRR644531_alt"].values
    m644 = (cl["SRR646564"] == "hom_alt") & (cl["SRR650708"] == "hom_alt") & ((a644r + a644a) >= MIN454) & (a644a == 0)
    for s in ("SRR646564", "SRR650708"):
        rr = G[s + "_AD"].str.split(",", expand=True).iloc[:, :2].fillna("0").astype(int).values
        mn, tot = rr[m644, 0].sum(), rr[m644].sum()
        rec("a_admixture_minor_reads", s, "PE_both_hom_alt & SRR644531 >=2 reads all REF", "minor_allele_read_fraction",
            mn / max(tot, 1), int(m644.sum()),
            f"minor (REF = SRR644531 allele) reads {mn} of {tot}; Poisson upper 95% {chi2.ppf(0.975, 2 * (mn + 1)) / 2 / max(tot, 1):.2e}")

    # SRR644531 vs the Peruvian Illumina material: sites where both Peru Illumina runs are homozygous and agree
    pe_hom = call["SRR646564"] & call["SRR650708"] & (p1 == p2) & np.isin(p1, ["hom_ref", "hom_alt"])
    for s in S454:
        r, a = G[s + "_ref"].values, G[s + "_alt"].values
        for lab, m in (("PE_both_hom_alt", pe_hom & (p1 == "hom_alt")), ("PE_both_hom_ref (non-ref elsewhere)", pe_hom & (p1 == "hom_ref"))):
            ok = m & ((r + a) >= MIN454)
            if lab.startswith("PE_both_hom_alt"):
                disc = ok & (a == 0)
            else:
                disc = ok & (r == 0)
            rec("a_454_vs_Peru_Illumina", s, lab, f"sites_>={MIN454}_reads_all_opposite_allele", int(disc.sum()), int(ok.sum()),
                "a 454 read set from the same material should show ~0 such sites (errors only)")
            rec("a_454_vs_Peru_Illumina", s, lab, "fraction_opposite", float(disc.sum() / max(ok.sum(), 1)), int(ok.sum()))
        mxh = call["SRR524725"] & np.isin(mx, ["hom_ref", "hom_alt"])
        for lab, m in (("MX_hom_alt", mxh & (mx == "hom_alt")), ("MX_hom_ref (non-ref elsewhere)", mxh & (mx == "hom_ref"))):
            ok = m & ((r + a) >= MIN454)
            disc = ok & (a == 0) if lab.startswith("MX_hom_alt") else ok & (r == 0)
            rec("a_454_vs_Mexico_Illumina", s, lab, f"sites_>={MIN454}_reads_all_opposite_allele", int(disc.sum()), int(ok.sum()))
            rec("a_454_vs_Mexico_Illumina", s, lab, "fraction_opposite", float(disc.sum() / max(ok.sum(), 1)), int(ok.sum()))

    # ---- (b) assemblies ----
    for asm in ASM:
        b, cov = assembly_bases(G[["chrom", "pos"]], asm)
        G[asm + "_base"] = b
        G[asm + "_cov"] = cov
    bsets = dict(sets)
    for s in S:
        bsets[f"{s}_hom_alt (all)"] = call[s] & (cl[s] == "hom_alt")
    bsets["PE_both_hom_alt, SRR644531 >=2 reads all REF"] = pe_hom & (p1 == "hom_alt") & ((G.SRR644531_ref.values + G.SRR644531_alt.values) >= MIN454) & (G.SRR644531_alt.values == 0)
    bsets["PE_both_hom_alt, SRR644531 >=2 reads all ALT"] = pe_hom & (p1 == "hom_alt") & ((G.SRR644531_ref.values + G.SRR644531_alt.values) >= MIN454) & (G.SRR644531_ref.values == 0)
    bsets["Peru runs het-vs-hom discordant"] = call["SRR646564"] & call["SRR650708"] & (((p1 == "het") & (p2 != "het")) | ((p2 == "het") & (p1 != "het")))
    for k, m in bsets.items():
        for asm in ASM:
            bb = G[asm + "_base"].values[m]
            alt = G.alt.values[m]
            n = int(m.sum())
            uniq = bb != ""
            n_ref = int((bb == "REF").sum())
            n_alt = int((bb == alt).sum())
            n_del = int((bb == "-").sum())
            n_oth = int(uniq.sum()) - n_ref - n_alt - n_del
            for met, v in (("n_sites", n), ("unique_1to1_aligned", int(uniq.sum())), ("assembly_has_ALT_read_allele", n_alt),
                           ("assembly_has_REF_WBPS_allele", n_ref), ("assembly_other_base", n_oth), ("assembly_deletion", n_del)):
                rec("b_assembly_bases", f"{asm} ({ASM[asm]})", k, met, v, n)
            if uniq.sum():
                rec("b_assembly_bases", f"{asm} ({ASM[asm]})", k, "frac_ALT_among_unique", n_alt / uniq.sum(), int(uniq.sum()))
    # alignment summary
    for asm in ASM:
        tot = 0
        alnbp = 0
        with gzip.open(IDD / f"{asm}.vs_wbps.paf.gz", "rt") as fh:
            for line in fh:
                f = line.split("\t")
                tot += 1
                alnbp += int(f[8]) - int(f[7])
        rec("b_alignment_summary", asm, "all", "n_alignments", tot)
        rec("b_alignment_summary", asm, "all", "reference_bp_aligned_sum", alnbp)
        cc = G[asm + "_cov"].values
        rec("b_alignment_summary", asm, "identity-test sites", "frac_sites_cov1", float((cc == 1).mean()), len(G))
        rec("b_alignment_summary", asm, "identity-test sites", "frac_sites_cov0", float((cc == 0).mean()), len(G))
        rec("b_alignment_summary", asm, "identity-test sites", "frac_sites_cov_ge2", float((cc >= 2).mean()), len(G))
    out = pd.DataFrame(rows)
    out.insert(2, "comparison_label", out.comparison.map(lambda x: LAB.get(x, "")))
    out.to_csv(RES / "sample_identity.tsv", sep="\t", index=False, float_format="%.6g")
    keep = ["chrom", "pos", "ref", "alt", "qual", "site_set"] + [f"{s}_{k}" for s in S for k in ("DP", "GT", "AD", "class")] + \
           [f"{s}_AD" for s in S454] + [f"{a}_{k}" for a in ASM for k in ("base", "cov")]
    G[keep].to_csv(IDD / "identity_sites.tsv.gz", sep="\t", index=False)
    pd.set_option("display.width", 250)
    pd.set_option("display.max_colwidth", 70)
    print(out.to_string())


if __name__ == "__main__":
    main()
